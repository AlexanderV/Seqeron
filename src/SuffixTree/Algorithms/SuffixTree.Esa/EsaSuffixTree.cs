using System.Runtime.CompilerServices;
using SuffixTree.Indexing;

namespace SuffixTree.Esa;

/// <summary>
/// The enhanced suffix array as an <see cref="ISuffixTree"/> (work package 1b.6, ADR-001 section 7): a facade with the <see cref="int"/> surface of the existing trees over the in-memory
/// <see cref="EsaIndex"/>, and with the <c>long</c> navigation and suffix-array surfaces of the index contract (<see cref="ISuffixTreeNavigation"/>, <see cref="ISuffixArrayAccess"/>) over the same
/// object. The tree is node for node the terminated suffix tree of the text: node counts, the <see cref="ISuffixTreeDiagnostics.Traverse"/> event stream and the logical hash equal those of the
/// Ukkonen tree and of the persistent v6 tree. Search, the native analysis operations (longest repeat, distinct substrings, suffixes) and <c>Traverse</c> need only the suffix array, the LCP array and the
/// child table; the operations that need suffix links (the longest common substring family, anchors, maximal exact and unique matches, <see cref="PrintTree"/>) and the navigation members that
/// need the inverse suffix array build the navigation pack once, on first use (<see cref="IndexSupport"/> reports <see cref="IndexSupport.Degraded"/> until then).
/// </summary>
/// <remarks>
/// Lifetime: <see cref="Dispose"/> is idempotent; every member of a disposed tree throws <see cref="ObjectDisposedException"/> (before any argument check). Reads are safe for concurrent readers, and so is
/// a <see cref="Dispose"/> that arrives while another thread is inside a call. For a tree over a container (work package 1b.8) every public member registers itself as a reader for the length of the call: since work package 1b.9g
/// by a plain store of the tree's id into the cell of the calling thread (<see cref="ReaderCell"/>, no atomic operation and no fence on the path of a call), and <see cref="Dispose"/> raises a flag, runs a process-wide barrier
/// and reads the cells (<see cref="ReaderGate{TSeams}"/>; the proof is in ADR-004 section 5a, "1b.9g"). The pins of the navigation pack and the mapped container are released by whoever finds the tree disposed and no reader inside, so a call that was in flight when <see cref="Dispose"/> ran
/// completes with its answer, and a call that starts afterwards throws <see cref="ObjectDisposedException"/>; nothing reads the mapping after it was unmapped. For an in-memory tree (work package 1b.9b) there is nothing to wait for:
/// <see cref="Dispose"/> only raises the flag and releases nothing that a reader uses (the arrays are managed memory, the pins of the navigation pack are released by the finalizer of the pack's pinned array when the tree is
/// unreachable), so its members check the flag and take no count, and the same two statements hold. <see cref="Dispose"/> does not wait for the readers (a
/// <see cref="Dispose"/> from inside a visitor of <see cref="Traverse"/> cannot deadlock). The results that read the mapping later (<see cref="Text"/>, <c>ISuffixIndex.Text</c>, the sequence of
/// <see cref="EnumerateSuffixes"/>) of a file-backed tree count themselves as readers at every access. The
/// results the contract leaves open are those of the other backends' contract: the order of <see cref="FindAllOccurrences(string)"/> is suffix-array order, the representative of
/// <see cref="LongestRepeatedSubstring"/> on a tie is the lexicographically smallest tied substring, the text position of <see cref="LongestCommonSubstringInfo(string)"/> and of the anchors is the first
/// occurrence the navigator offers.
/// </remarks>
public sealed partial class EsaSuffixTree : ISuffixTree, ISuffixTreeNavigation, ISuffixArrayAccess, ISuffixIndexSearch, IDisposable
{
    private readonly EsaIndex _index;
    private readonly EsaSuffixIndex _contract;
    private readonly ITextSource _text;
    private readonly EsaStatistics _statistics;
    private int _disposed;
    private readonly ReaderGate<ReaderGateSeams>? _gate;
    private string? _longestRepeat;
    private readonly External.SesaFile? _file;
    private readonly ITextSource? _guardedText;
    private readonly IIndexText? _guardedIndexText;

    /// <summary>True for a tree whose text is longer than the 32-bit surface carries (<see cref="IndexLimits.MaxFacadeText"/>): only <see cref="SuffixIndexFactory.OpenIndex"/> makes one, and its 32-bit members take the checked route.</summary>
    private readonly bool _beyond32;

    /// <summary>Wraps an index. <paramref name="statistics"/> replaces the header statistics of the index (the tests use it to feed a synthetic node count to the guard).</summary>
    /// <exception cref="ArgumentNullException"><paramref name="index"/> is null.</exception>
    /// <exception cref="NotSupportedException">The text is beyond the 32-bit surface (<see cref="EnsureTextLength"/>).</exception>
    internal EsaSuffixTree(EsaIndex index, EsaStatistics? statistics = null)
        : this(index, statistics, allowBeyond32: false, checkedInt32Members: false)
    {
    }

    /// <summary>
    /// <paramref name="allowBeyond32"/> accepts a text above <see cref="IndexLimits.MaxFacadeText"/> (the long entry); <paramref name="checkedInt32Members"/> makes the 32-bit members take the route of a tree beyond the 32-bit surface whatever the length (the
    /// tests run that route over small texts and compare it with the ordinary one: a tree that long cannot be made in memory).
    /// </summary>
    private EsaSuffixTree(EsaIndex index, EsaStatistics? statistics, bool allowBeyond32, bool checkedInt32Members)
    {
        ArgumentNullException.ThrowIfNull(index);
        if (!allowBeyond32) EnsureTextLength(index.TextLength);
        _beyond32 = checkedInt32Members || IsBeyond32Surface(index.TextLength);
        _index = index;
        _statistics = statistics ?? index.Statistics;
        _text = index.TextView.AsTextSource();
        _contract = new EsaSuffixIndex(index);
        _file = index.File;
        if (_file is not null || index.HoldsPackedText)
        {
            _guardedText = new GuardedTextSource(this, _text);
            _guardedIndexText = new GuardedIndexText(this, _contract.Text);
            _gate = new ReaderGate<ReaderGateSeams>(this, ReleaseResources);
        }
    }

    /// <summary>Builds the tree of <paramref name="text"/> with the default child-table layout.</summary>
    /// <param name="text">The text; the tree shares the string, it is not copied.</param>
    /// <returns>The tree.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    public static EsaSuffixTree Build(string text) => Build(text, null);

    internal static EsaSuffixTree Build(string text, ChildLayoutKind? layout)
    {
        ArgumentNullException.ThrowIfNull(text);
        return new EsaSuffixTree(EsaIndex.Build(text, layout));
    }

    /// <summary>
    /// Builds the tree of a packed text (work package S2.9) in memory, with no managed string and no copy of one byte per symbol: 9.25 bytes per symbol. The tree holds a share of the packed memory that it releases with its last reader at <see cref="Dispose"/>, so the caller may dispose
    /// <paramref name="text"/> at once. A tree over a packed text registers its calls as a tree over a container does (the memory it reads is native).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxInMemoryText"/> symbols.</exception>
    internal static EsaSuffixTree Build(PackedDnaText text, ChildLayoutKind? layout = null)
    {
        EsaIndex index = EsaIndex.Build(text, layout);
        try
        {
            return new EsaSuffixTree(index);
        }
        catch
        {
            index.ReleasePackedText();
            throw;
        }
    }

    /// <summary>The tree of a text whose 32-bit members take the checked route of a tree beyond the 32-bit surface (see the constructor); the answers are those of <see cref="Build(string)"/>.</summary>
    internal static EsaSuffixTree BuildWithCheckedInt32Members(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return new EsaSuffixTree(EsaIndex.Build(text), null, allowBeyond32: false, checkedInt32Members: true);
    }

    /// <summary>The same over a container (the tests that compare the two routes over the mapped sections).</summary>
    internal static EsaSuffixTree FromFileWithCheckedInt32Members(External.SesaFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32: false, checkedInt32Members: true);
    }

    /// <summary>Whether a text of <paramref name="textLength"/> symbols is beyond the 32-bit surface (<see cref="IndexLimits.MaxFacadeText"/>).</summary>
    internal static bool IsBeyond32Surface(long textLength) => textLength > IndexLimits.MaxFacadeText;

    /// <summary>
    /// The guard of ADR-001 sections 7 and 8 for a text of <paramref name="textLength"/> symbols (a container-opened text can be longer than a managed string): a text beyond <see cref="IndexLimits.MaxFacadeText"/> is refused with a clear
    /// exception that quotes the table of limits and names the long entry, instead of an overflow or an <see cref="OutOfMemoryException"/> at the first call that builds an array of n numbers (review row R10).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The length is negative.</exception>
    /// <exception cref="NotSupportedException">The length is above <see cref="IndexLimits.MaxFacadeText"/>.</exception>
    internal static void EnsureTextLength(long textLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        if (IsBeyond32Surface(textLength))
            throw new NotSupportedException(IndexLimits.TooLong(textLength, nameof(IndexLimits.MaxFacadeText), IndexLimits.MaxFacadeText, "the 32-bit ISuffixTree surface", "use the long API: SuffixIndexFactory.OpenIndex opens the container and the members of ISuffixIndex and ISuffixIndexSearch answer at 64 bits"));
    }

    /// <summary>The node count as an <see cref="int"/>, or a clear exception when it does not fit: never a wrapped value.</summary>
    /// <exception cref="NotSupportedException"><paramref name="nodeCount"/> is above <see cref="int.MaxValue"/>.</exception>
    internal static int CheckedNodeCount(long nodeCount)
    {
        if (nodeCount > int.MaxValue)
            throw new NotSupportedException($"The suffix tree has {nodeCount} nodes, more than the 32-bit ISuffixTree surface can report ({int.MaxValue}); use the 64-bit ISuffixIndex surface.");
        return (int)nodeCount;
    }

    /// <summary>The wrapped index (tests inspect the navigation pack through it); not guarded by the disposal check.</summary>
    internal EsaIndex Index => _index;

    /// <summary>
    /// The tree over an opened container, which it owns: <see cref="Dispose"/> releases the mapping. When the tree cannot be made (a text beyond the 32-bit surface and <paramref name="allowBeyond32"/> false) the file is disposed here and the
    /// exception propagates.
    /// </summary>
    /// <param name="file">The container.</param>
    /// <param name="allowBeyond32">True for the long entry (<see cref="SuffixIndexFactory.OpenIndex"/>): a text beyond <see cref="IndexLimits.MaxFacadeText"/> is opened, and the 32-bit members of the tree answer what fits.</param>
    /// <exception cref="NotSupportedException">The text is beyond the 32-bit surface (<see cref="EnsureTextLength"/>) and the entry is the 32-bit one.</exception>
    internal static EsaSuffixTree FromFile(External.SesaFile file, bool allowBeyond32 = false)
    {
        ArgumentNullException.ThrowIfNull(file);
        try
        {
            if (!allowBeyond32) EnsureTextLength(file.Header.TextLength);
            return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32, checkedInt32Members: false);
        }
        catch
        {
            file.Dispose();
            throw;
        }
    }

    /// <summary>The container this tree reads in place, or null for a tree built in memory (1b.7f).</summary>
    internal External.SesaFile? File => _file;

    /// <summary>The id that the calls of this tree carry in the reader cells of their threads (work package 1b.9g), or 0 for a tree built in memory, whose calls are not registered.</summary>
    internal long ReaderId => _gate?.Id ?? 0;

    // ------------------------------------------------------------------ lifetime

    /// <summary>
    /// Ends the life of the tree: new calls throw <see cref="ObjectDisposedException"/>, the calls in flight complete, and for a tree over a container the pins of the navigation pack (if it was built; the disposal never builds
    /// it) and the mapped container are released when the last of them has returned; an in-memory tree releases nothing here (its pins go with the finalizer of the pack's pinned array). Idempotent; does not wait.
    /// </summary>
    public void Dispose()
    {
        if (_gate is not null)
        {
            _gate.Dispose();
            return;
        }

        // an in-memory tree releases nothing here: what a reader of it uses (the arrays, and the pins of the navigation pack, which go with the finalizer of the pack's pinned array) stays valid until the tree is unreachable
        Interlocked.CompareExchange(ref _disposed, 1, 0);
    }

    /// <summary>
    /// Registers a call as a reader, or throws <see cref="ObjectDisposedException"/> when the tree is disposed. A tree over a container goes through its <see cref="ReaderGate{TSeams}"/>: the id of the tree is stored in the cell of the
    /// calling thread and the flag is read after it, and <see cref="Dispose"/> raises the flag, runs a process-wide barrier and reads the cells, so a call is either seen by the releaser or sees the flag and goes away before it has touched
    /// anything (ADR-004 section 5a, "1b.9g"); the path of a call has no atomic operation and no fence. An in-memory tree takes no entry: <see cref="Dispose"/> releases nothing that a call in flight uses (work package 1b.9b), so the call needs the
    /// flag and nothing else; the scope still holds the tree, which keeps it reachable for the length of the call.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private ReadScope Enter()
    {
        ReaderGate<ReaderGateSeams>? gate = _gate;
        if (gate is not null) return new ReadScope(gate, gate.Enter());
        ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0, this);
        return new ReadScope(this, null);
    }

    /// <summary>What the last reader out (or <see cref="Dispose"/>) runs once, for a tree over a container or over a packed text: the pins of the navigation pack, the mapping, and the share of the packed text.</summary>
    private void ReleaseResources()
    {
        if (_index.NavigationBuilt) _index.Navigation.Dispose();
        _file?.Dispose();
        _index.ReleasePackedText();
    }

    /// <summary>
    /// The registration of one call (a using declaration at the top of every public member). It holds the object that keeps the tree reachable for the length of the call: the gate of a tree over a container (which holds the tree)
    /// together with the cell of the thread, or the in-memory tree itself (and no cell): the collector must not finalize the pins of the navigation pack under a reader that reads through pointers while the compiler already
    /// regards <c>this</c> as dead.
    /// </summary>
    private readonly struct ReadScope(object holder, ReaderCell? cell) : IDisposable
    {
        public void Dispose()
        {
            if (cell is not null) Unsafe.As<ReaderGate<ReaderGateSeams>>(holder).Leave(cell);
        }
    }

    // ------------------------------------------------------------------ ISuffixTreeSearch

    /// <inheritdoc />
    public ITextSource Text
    {
        get
        {
            using ReadScope scope = Enter();
            return _guardedText ?? _text;
        }
    }

    /// <inheritdoc />
    /// <exception cref="NotSupportedException">The node count does not fit an <see cref="int"/> (<see cref="CheckedNodeCount"/>).</exception>
    public int NodeCount
    {
        get
        {
            using ReadScope scope = Enter();
            return CheckedNodeCount(_statistics.NodeCount);
        }
    }

    /// <summary>
    /// The number of nodes of the tree (the root, the internal nodes and the leaves, the terminator-only leaf included) as a 64-bit number: the counterpart of <see cref="NodeCount"/> for a tree whose count does not fit an <see cref="int"/>
    /// (a text of more than 1,073,741,823 symbols can have up to 2n + 1 nodes). It is the <c>NODE_COUNT</c> of the header of a container, read once at the open; it never throws for its size. Where <see cref="NodeCount"/> answers the two are equal.
    /// </summary>
    public long NodeCountLong
    {
        get
        {
            using ReadScope scope = Enter();
            return _statistics.NodeCount;
        }
    }

    /// <inheritdoc />
    public int LeafCount
    {
        get
        {
            using ReadScope scope = Enter();
            return IntBridge.Length(_statistics.LeafCount, "EsaSuffixTree.LeafCount (the 64-bit member is ISuffixIndex.TextLength)");
        }
    }

    /// <inheritdoc />
    public int MaxDepth
    {
        get
        {
            using ReadScope scope = Enter();
            return IntBridge.Length(_statistics.MaxDepth, "EsaSuffixTree.MaxDepth (the 64-bit member is ISuffixIndex.TextLength)");
        }
    }

    /// <inheritdoc />
    public bool IsEmpty
    {
        get
        {
            using ReadScope scope = Enter();
            return _index.TextLength == 0;
        }
    }

    /// <inheritdoc />
    public bool Contains(string value)
    {
        using ReadScope scope = Enter();
        SuffixTreeSearchContracts.EnsureNotNull(value, nameof(value));
        return _index.Contains(value.AsSpan());
    }

    /// <inheritdoc />
    public bool Contains(ReadOnlySpan<char> value)
    {
        using ReadScope scope = Enter();
        return _index.Contains(value);
    }

    /// <inheritdoc />
    /// <exception cref="NotSupportedException">The tree is beyond the 32-bit surface and the list does not fit an array of <see cref="int"/> positions: <see cref="Locate(ReadOnlySpan{char}, long, Span{long})"/> and <see cref="EnumerateOccurrences"/> go through it.</exception>
    public IReadOnlyList<int> FindAllOccurrences(string pattern)
    {
        using ReadScope scope = Enter();
        SuffixTreeSearchContracts.EnsureNotNull(pattern, nameof(pattern));
        return _beyond32 ? FindAllBeyond32(pattern) : _index.FindAllOccurrences(pattern.AsSpan());
    }

    /// <inheritdoc />
    /// <exception cref="NotSupportedException">The tree is beyond the 32-bit surface and the list does not fit an array of <see cref="int"/> positions: <see cref="Locate(ReadOnlySpan{char}, long, Span{long})"/> and <see cref="EnumerateOccurrences"/> go through it.</exception>
    public IReadOnlyList<int> FindAllOccurrences(ReadOnlySpan<char> pattern)
    {
        using ReadScope scope = Enter();
        return _beyond32 ? FindAllBeyond32(pattern) : _index.FindAllOccurrences(pattern);
    }

    /// <inheritdoc />
    /// <exception cref="NotSupportedException">The tree is beyond the 32-bit surface and the count does not fit an <see cref="int"/>: <see cref="LongCount"/> is the 64-bit member.</exception>
    public int CountOccurrences(string pattern)
    {
        using ReadScope scope = Enter();
        SuffixTreeSearchContracts.EnsureNotNull(pattern, nameof(pattern));
        return _beyond32 ? CountBeyond32(pattern) : _index.CountOccurrences(pattern.AsSpan());
    }

    /// <inheritdoc />
    /// <exception cref="NotSupportedException">The tree is beyond the 32-bit surface and the count does not fit an <see cref="int"/>: <see cref="LongCount"/> is the 64-bit member.</exception>
    public int CountOccurrences(ReadOnlySpan<char> pattern)
    {
        using ReadScope scope = Enter();
        return _beyond32 ? CountBeyond32(pattern) : _index.CountOccurrences(pattern);
    }

    /// <summary>The count of a tree beyond the 32-bit surface: the 64-bit count, and a refusal that names <see cref="LongCount"/> when it is not an <see cref="int"/> (the 32-bit descent would refuse a rank above <see cref="int.MaxValue"/> whatever the count).</summary>
    private int CountBeyond32(ReadOnlySpan<char> pattern) => IntBridge.Length(_index.LongCount(pattern), "EsaSuffixTree.CountOccurrences (the count of the pattern; the 64-bit member is LongCount)");

    // ------------------------------------------------------------------ ISuffixTreeAnalysis and the members of ISuffixTree

    /// <inheritdoc />
    /// <remarks>The string is computed once and kept, as the other backends do (repeated calls return the same instance); concurrent first calls may both compute it, the result is the same string.</remarks>
    public string LongestRepeatedSubstring()
    {
        using ReadScope scope = Enter();
        return Volatile.Read(ref _longestRepeat) ?? PublishLongestRepeat();
    }

    private string PublishLongestRepeat()
    {
        string computed = _index.LongestRepeatedSubstring();
        return Interlocked.CompareExchange(ref _longestRepeat, computed, null) ?? computed;
    }

    /// <inheritdoc />
    public ReadOnlyMemory<char> LongestRepeatedSubstringMemory()
    {
        using ReadScope scope = Enter();
        return _index.LongestRepeatedSubstringMemory();
    }

    /// <inheritdoc />
    public IReadOnlyList<string> GetAllSuffixes()
    {
        using ReadScope scope = Enter();
        return _index.GetAllSuffixes();
    }

    /// <inheritdoc />
    /// <remarks>The disposal check is eager, the sequence itself is lazy (as for the persistent tree).</remarks>
    public IEnumerable<string> EnumerateSuffixes()
    {
        using ReadScope scope = Enter();
        IEnumerable<string> sequence = _index.EnumerateSuffixes();
        return _gate is null ? sequence : new GuardedSequence<string>(this, sequence);
    }

    /// <inheritdoc />
    public string LongestCommonSubstring(string other)
    {
        using ReadScope scope = Enter();
        return _index.LongestCommonSubstring(other);
    }

    /// <inheritdoc />
    public string LongestCommonSubstring(ReadOnlySpan<char> other)
    {
        using ReadScope scope = Enter();
        return _index.LongestCommonSubstring(other);
    }

    /// <inheritdoc />
    public (string Substring, int PositionInText, int PositionInOther) LongestCommonSubstringInfo(string other)
    {
        using ReadScope scope = Enter();
        return _index.LongestCommonSubstringInfo(other);
    }

    /// <summary>The same for a character span (a member of the class, not of the interface, as for the persistent tree).</summary>
    /// <param name="other">The other string.</param>
    /// <returns>The longest common substring with one position in the text and its first position in <paramref name="other"/>; <c>("", -1, -1)</c> when there is none.</returns>
    public (string Substring, int PositionInText, int PositionInOther) LongestCommonSubstringInfo(ReadOnlySpan<char> other)
    {
        using ReadScope scope = Enter();
        return _index.LongestCommonSubstringInfo(other);
    }

    /// <inheritdoc />
    public (string Substring, IReadOnlyList<int> PositionsInText, IReadOnlyList<int> PositionsInOther) FindAllLongestCommonSubstrings(string other)
    {
        using ReadScope scope = Enter();
        return _index.FindAllLongestCommonSubstrings(other);
    }

    /// <inheritdoc />
    public IReadOnlyList<(string Substring, IReadOnlyList<int> PositionsInText, IReadOnlyList<int> PositionsInOther)> FindAllDistinctLongestCommonSubstrings(string other)
    {
        using ReadScope scope = Enter();
        return _index.FindAllDistinctLongestCommonSubstrings(other);
    }

    /// <inheritdoc />
    public IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> FindExactMatchAnchors(string query, int minLength)
    {
        using ReadScope scope = Enter();
        return _index.FindExactMatchAnchors(query, minLength);
    }

    /// <inheritdoc />
    public IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> FindMaximalExactMatches(string query, int minLength)
    {
        using ReadScope scope = Enter();
        return _index.FindMaximalExactMatches(query, minLength);
    }

    /// <inheritdoc />
    public IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> FindMaximalUniqueMatches(string query, int minLength, MumUniqueness uniqueness = MumUniqueness.Both)
    {
        using ReadScope scope = Enter();
        return _index.FindMaximalUniqueMatches(query, minLength, uniqueness);
    }

    /// <inheritdoc />
    public long[] CountDistinctSubstringsByLength(int maxLength)
    {
        using ReadScope scope = Enter();
        return _index.CountDistinctSubstringsByLength(maxLength);
    }

    /// <inheritdoc />
    public long CountDistinctSubstrings()
    {
        using ReadScope scope = Enter();
        return _index.CountDistinctSubstrings();
    }

    /// <inheritdoc />
    public IReadOnlyList<(string Substring, IReadOnlyList<int> Positions)> FindAllLongestRepeatedSubstrings()
    {
        using ReadScope scope = Enter();
        return _index.FindAllLongestRepeatedSubstrings();
    }

    /// <inheritdoc />
    public IReadOnlyList<(int FirstPosition, int SecondPosition, int Length)> FindMaximalRepeatedPairs(int minLength, Func<char, bool>? isUniqueSymbol = null)
    {
        using ReadScope scope = Enter();
        return SuffixTreeAlgorithms.FindMaximalRepeatedPairs(this, minLength, isUniqueSymbol);
    }

    // ------------------------------------------------------------------ results that read the mapping after the call has returned

    /// <summary>The text of a file-backed tree: every access is a call of the tree and counts as a reader (a stored copy of the text must not read the mapping after <see cref="Dispose"/>).</summary>
    private sealed class GuardedTextSource(EsaSuffixTree owner, ITextSource inner) : ITextSource
    {
        public int Length => inner.Length;

        public char this[int index]
        {
            get
            {
                using ReadScope scope = owner.Enter();
                return inner[index];
            }
        }

        public string Substring(int start, int length)
        {
            using ReadScope scope = owner.Enter();
            return inner.Substring(start, length);
        }

        public ReadOnlySpan<char> Slice(int start, int length)
        {
            using ReadScope scope = owner.Enter();
            return inner.Slice(start, length);
        }

        public IEnumerator<char> GetEnumerator() => new GuardedEnumerator<char>(owner, inner.GetEnumerator());

        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();

        public override string ToString()
        {
            using ReadScope scope = owner.Enter();
            return inner.ToString() ?? string.Empty;
        }
    }

    /// <summary>The <see cref="IIndexText"/> of a file-backed tree, guarded as <see cref="GuardedTextSource"/>.</summary>
    private sealed class GuardedIndexText(EsaSuffixTree owner, IIndexText inner) : IIndexText
    {
        public long Length => inner.Length;

        public int SymbolAt(long position)
        {
            using ReadScope scope = owner.Enter();
            return inner.SymbolAt(position);
        }

        public int CopyTo(long start, Span<char> destination)
        {
            using ReadScope scope = owner.Enter();
            return inner.CopyTo(start, destination);
        }
    }

    private sealed class GuardedSequence<T>(EsaSuffixTree owner, IEnumerable<T> inner) : IEnumerable<T>
    {
        public IEnumerator<T> GetEnumerator() => new GuardedEnumerator<T>(owner, inner.GetEnumerator());

        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();
    }

    /// <summary>An enumerator whose every step is a call of the tree (the lazy walk reads the mapping at each <c>MoveNext</c>).</summary>
    private sealed class GuardedEnumerator<T>(EsaSuffixTree owner, IEnumerator<T> inner) : IEnumerator<T>
    {
        public T Current => inner.Current;

        object? System.Collections.IEnumerator.Current => Current;

        public bool MoveNext()
        {
            using ReadScope scope = owner.Enter();
            return inner.MoveNext();
        }

        public void Reset() => inner.Reset();

        public void Dispose() => inner.Dispose();
    }
}
