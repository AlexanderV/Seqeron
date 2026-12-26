using System.Buffers;
using System.Globalization;
using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Indexing;

namespace SuffixTree.Esa;

/// <summary>
/// The query layer over a collection (work package S3.7, ADR-006 section 6, decision O-S3-7): a container built from FASTA with a record table (<c>DOCMAP</c>) that holds many documents in one text, either <b>separated</b> (built with <see cref="FastaOptions.Separator"/>: one
/// separator letter between two consecutive documents, the section <c>COLLECTION</c>) or <b>legacy</b> (every container of S2 that has a record table: the documents follow each other with nothing between them). One instance serves one open tree and is safe for concurrent
/// readers; every method registers with the reader gate of the tree for the length of the call (as <see cref="DocumentMap"/>), so a disposed tree gives <see cref="ObjectDisposedException"/> and nothing reads an unmapped page.
/// <para><b>A hit</b> is a <see cref="CollectionHit"/>: (document, offset in the document, strand). <b>Count and locate</b> are the strand layer (<see cref="StrandSearch"/>: the pattern is searched as itself and as its reverse complement against the one index, a palindrome is
/// counted twice, <see cref="StrandMode.Both"/> is every forward hit and then every reverse hit) with the position mapped to its document. In a separated collection every occurrence of a pattern lies inside one document, because the pattern cannot hold the separator
/// (<b>a pattern that holds it is refused by name</b>, as is <b>the empty pattern</b>: the oracles of S3.1 say so; <b>the reverse strand of a pattern whose reverse complement holds the separator letter has no hit and is not refused</b>, because the separator may be a letter of
/// the complement table, R or Y, K or M, S, W, N, and no document holds it: such a strand contributes nothing to the count, the locate, the listing and the count of the documents, which agree with the oracle that scans each document alone); in a legacy collection the answers are exact through the <b>border filter</b>: an occurrence is a hit only when it lies inside its document, the slice of the suffix array is
/// read and each position is checked against the starts (<c>LongCount</c> costs O(min(count, m x r)) reads, m the pattern length, r the number of documents).</para>
/// <para><b>The walks per document</b> (matching statistics, MEM, MUM, SMEM seeds: the walks of S3.3 - S3.5 over the whole text, which are exact with no filter because <b>a query that holds the separator letter on a strand that is searched is refused by name</b>: the query itself in
/// <see cref="StrandMode.Forward"/> and <see cref="StrandMode.Both"/>, its reverse complement, that is a query letter whose complement is the separator, in <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>; the message names the letter, its index in the query and the strand) give every match its document and offset; <b>they are refused by name in a
/// legacy collection</b> (<see cref="NotSupportedException"/> that says that the container has no separator between its documents and that it is rebuilt with <see cref="FastaOptions.Separator"/>), and so are the k-common substrings and the counting pass.</para>
/// <para><b>Documents of a pattern.</b> <see cref="ListDocuments"/> lists them by the slice of the suffix array through the starts and a stamp array of r entries (O(occurrences)); <see cref="CountDocuments"/> counts them by the colour-counting pass of ADR-006 section 6 (Hui 1992), built on demand
/// and kept for the life of the instance, and reads a count in O(1); the count equals the listing on every pattern.</para>
/// <para><b>Memory (the gate A1: RssAnon at most 320 MB beyond the open index).</b> Count, locate and the walks keep O(1) beyond what the caller gives them, and the lookup of a document keeps the starts and a bucket table, at most 16 bytes a document (up to 4,194,304 documents; above it the map's own binary search, no array).
/// A listing keeps a stamp array of 4 bytes a document for each call in flight (<b>refused by name above <see cref="MaxListedDocuments"/> documents</b>). The counting pass keeps <see cref="CountingBytes"/>: the stored counts at <c>ceil(log2(r + 1))</c> bits a rank, the bit vector of the
/// starts (0.133 bytes a letter, dropped after the pass) and 8 bytes a document, and a stack of 32 bytes a level of nested repeats; <b>a collection whose pass would need more than the budget of the instance, or whose repeats nest deeper than the budget leaves room for, is refused by name</b>
/// (<see cref="MaxCountingDocuments"/> states the largest number of documents at a length; <see cref="DefaultCountingBudgetBytes"/> is 280,000,000 bytes).</para>
/// </summary>
public sealed partial class CollectionIndex
{
    /// <summary>The default budget of the on-demand structures of an instance, in bytes: 280,000,000 (40 MB under the gate of 320 MB of RssAnon, for the runtime's own arena and the buffers).</summary>
    public const long DefaultCountingBudgetBytes = 280_000_000;

    /// <summary>The largest number of documents for which <see cref="ListDocuments"/> allocates its stamp array (4 bytes a document for each call in flight): 8,388,608 (2^23, 32 MB).</summary>
    public const long MaxListedDocuments = 1L << 23;

    private const long StartsCacheLimit = 1L << 22;
    private const int StackLetters = 256;
    private const int Chunk = 512;
    private const int ChunkHits = 1 << 20;

    private readonly EsaSuffixTree _tree;
    private readonly DocumentMap _map;
    private readonly char? _separator;
    private readonly long _budget;
    private readonly long _documentCount;
    private readonly long _textLength;
    private readonly long _separatorWidth;
    private readonly Lock _gate = new();
    private readonly Stack<StampState> _stamps = new();
    private readonly DerivedViews? _derived;
    private DocumentLocator? _locator;
    private PackedCounts? _counts;

    /// <summary>The index over <paramref name="documents"/>, the map of <paramref name="tree"/> (what <see cref="Open"/> calls; the tests of the package call it with the in-memory record table of S3.6); <paramref name="derived"/> are the derived sections that the container holds (work package S3.8), or null.</summary>
    internal CollectionIndex(EsaSuffixTree tree, DocumentMap documents, long countingBudgetBytes, DerivedViews? derived = null)
    {
        _tree = tree;
        _map = documents;
        _derived = derived;
        _separator = documents.Separator;
        _separatorWidth = _separator is null ? 0 : 1;
        _budget = countingBudgetBytes;
        _documentCount = documents.Count;
        _textLength = documents.TextLength;
    }

    /// <summary>Opens the collection of a tree over a container that has a record table.</summary>
    /// <param name="tree">The tree.</param>
    /// <param name="countingBudgetBytes">The bytes that the on-demand structures of this instance may take (the counting pass and the k-common pass); the default is <see cref="DefaultCountingBudgetBytes"/>. A pass that needs more is refused by name.</param>
    /// <returns>The index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="countingBudgetBytes"/> is not positive.</exception>
    /// <exception cref="ArgumentException">The tree has no record table (<c>DOCMAP</c>): an in-memory tree, or a container built from plain text or without <see cref="FastaOptions.RecordTable"/>; the message says how to build one.</exception>
    /// <exception cref="InvalidDataException">The record table or the <c>COLLECTION</c> section of the container does not describe a collection.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public static CollectionIndex Open(EsaSuffixTree tree, long countingBudgetBytes = DefaultCountingBudgetBytes)
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(countingBudgetBytes);
        DocumentMap map = DocumentMap.Of(tree) ?? throw new ArgumentException("The tree has no record table (the DOCMAP section), so it is not a collection of documents: an in-memory tree and a container built from plain text have none. Build the container from FASTA with the record table (FastaOptions.RecordTable = true, the default), and with FastaOptions.Separator for a collection whose documents are separated.", nameof(tree));
        return new CollectionIndex(tree, map, countingBudgetBytes, tree.File is { } file ? DerivedViews.Open(file) : null);
    }

    /// <summary>True for a container whose documents follow each other with nothing between them (a container of S2 with a record table): count, locate and the documents of a pattern are exact through the border filter, the walks are refused.</summary>
    public bool IsLegacy => _separator is null;

    /// <summary>The separator letter between two consecutive documents, or null for a legacy container.</summary>
    public char? Separator => _separator;

    /// <summary>
    /// Which derived document sections the container holds (work package S3.8): <see cref="CollectionSections.DocArray"/> (<see cref="ListDocuments"/> reads it), <see cref="CollectionSections.DocCount"/> (<see cref="CountDocuments"/> reads it and runs no pass) and <see cref="CollectionSections.DocBits"/>
    /// (<see cref="DocumentMap.DocumentOf(long)"/> reads it). The answers are the same with and without them; a legacy container has none. A field: it does not throw.
    /// </summary>
    public CollectionSections Sections => _derived?.Sections ?? CollectionSections.None;

    /// <summary>The document map of the container: the number, the names, the starts and the lengths of the documents, and the map between a text position and its document.</summary>
    public DocumentMap Documents => _map;

    // ------------------------------------------------------------------------------------------------------------------------ count and locate

    /// <summary>The number of hits of <paramref name="pattern"/> on the strands of <paramref name="mode"/>: the occurrences that lie inside one document, forward, of the reverse complement, or both (a palindrome counts twice).</summary>
    /// <param name="pattern">The pattern: not empty, and without the separator letter of a separated collection (refused by name). <b>The reverse strand of a pattern whose reverse complement holds the separator letter has no hit</b> (the separator may be a letter of the complement table: the pattern holds the letter whose complement it is, Y for the separator R): it adds nothing and is not refused.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (not read in <see cref="StrandMode.Forward"/>).</param>
    /// <returns>The count, at 64 bits.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The pattern is empty, holds the separator letter, or (in a mode that needs the complement) holds a letter that has none; the message names the letter and its index.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long LongCount(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        CheckPattern(pattern, mode, alphabet);
        if (mode == StrandMode.Forward) return CountStrand(pattern);
        char[]? rented = null;
        try
        {
            Span<char> stack = stackalloc char[pattern.Length <= StackLetters ? pattern.Length : 0];
            ReadOnlySpan<char> reverse = ReverseOf(pattern, stack, ref rented, alphabet);
            long count = mode == StrandMode.Reverse ? 0 : CountStrand(pattern);
            if (!HoldsSeparator(reverse)) count += CountStrand(reverse);
            return count;
        }
        finally
        {
            Return(rented);
        }
    }

    /// <summary>
    /// Lazy, paged locate of <paramref name="pattern"/> on the strands of <paramref name="mode"/>: writes up to <paramref name="hits"/>.Length hits after skipping the first <paramref name="skip"/> of them, and returns the number written. The hits are the forward hits, then the
    /// reverse hits; the order within a strand is the engine's (suffix-array order), so paging with a growing <paramref name="skip"/> enumerates every hit once. In a legacy collection a hit that crosses a border is not one and is not counted by <paramref name="skip"/>; a page costs
    /// O(<paramref name="skip"/> + page + the occurrences that cross a border). Allocates nothing.
    /// </summary>
    /// <param name="pattern">The pattern: not empty, and without the separator letter of a separated collection (refused by name). The reverse strand of a pattern whose reverse complement holds the separator letter has no hit (see <see cref="LongCount"/>): nothing is written for it and it is not refused.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="skip">How many hits to skip, over the concatenation of the strands (forward first).</param>
    /// <param name="hits">Receives the hits.</param>
    /// <returns>The number of hits written, at most <paramref name="hits"/>.Length.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value, or <paramref name="skip"/> is negative.</exception>
    /// <exception cref="ArgumentException">The pattern is empty, holds the separator letter, or holds a letter without a complement in a mode that needs it.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public int Locate(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet, long skip, Span<CollectionHit> hits)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        CheckPattern(pattern, mode, alphabet);
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        if (hits.IsEmpty) return 0;
        char[]? rented = null;
        try
        {
            Span<char> stack = stackalloc char[mode != StrandMode.Forward && pattern.Length <= StackLetters ? pattern.Length : 0];
            ReadOnlySpan<char> reverse = mode == StrandMode.Forward ? default : ReverseOf(pattern, stack, ref rented, alphabet);
            int written = 0;
            long reverseSkip = skip;
            if (mode != StrandMode.Reverse)
            {
                long keptSeen;
                if (_separator is null)
                {
                    written = LocateFiltered(pattern, Strand.Forward, skip, hits, out keptSeen);
                }
                else
                {
                    written = LocateStrand(pattern, Strand.Forward, skip, hits);
                    keptSeen = written > 0 || skip == 0 ? skip + written : _tree.Index.LongCount(pattern);
                }

                if (mode == StrandMode.Forward || written == hits.Length) return written;
                reverseSkip = Math.Max(0, skip - keptSeen);
            }

            if (HoldsSeparator(reverse)) return written;
            Span<CollectionHit> rest = hits[written..];
            int more = _separator is null ? LocateFiltered(reverse, Strand.Reverse, reverseSkip, rest, out _) : LocateStrand(reverse, Strand.Reverse, reverseSkip, rest);
            return written + more;
        }
        finally
        {
            Return(rented);
        }
    }

    // ------------------------------------------------------------------------------------------------------------------------ the checks shared by the members

    internal static void CheckCall(StrandMode mode, StrandAlphabet alphabet)
    {
        ArgumentNullException.ThrowIfNull(alphabet);
        MatchingStatistics.ValidateMode(mode);
    }

    /// <summary>True when the collection is separated and <paramref name="letters"/> holds its separator letter: a strand that holds it has no hit, because no document holds the separator (a legacy collection has none).</summary>
    private bool HoldsSeparator(ReadOnlySpan<char> letters) => _separator is { } separator && letters.Contains(separator);

    /// <summary>The number of occurrences of one strand that are hits: the whole slice of a separated collection (an occurrence cannot cross a border), the occurrences inside one document of a legacy one.</summary>
    private long CountStrand(ReadOnlySpan<char> searched) => _separator is null ? CountFiltered(searched) : _tree.Index.LongCount(searched);

    /// <summary>
    /// Refuses by name a query of a separated collection that holds the separator letter on a strand that a walk searches: the query itself on the forward strand (<see cref="StrandMode.Forward"/>, <see cref="StrandMode.Both"/>), its reverse complement on the reverse strand
    /// (<see cref="StrandMode.Reverse"/>, <see cref="StrandMode.Both"/>), that is a query letter whose complement is the separator. A legacy collection has no separator: nothing is refused here. Called after the checks of the arguments and of the complement, before the legacy refusal of the walk.
    /// </summary>
    internal void CheckQuery(ReadOnlySpan<char> query, StrandMode mode, StrandAlphabet alphabet)
    {
        if (mode != StrandMode.Reverse) CheckForwardQuery(query);
        if (mode == StrandMode.Forward || _separator is not { } separator) return;
        for (int i = 0; i < query.Length; i++)
        {
            if (alphabet.TryComplement(query[i], out char complement) && complement == separator) throw new ArgumentException(string.Create(CultureInfo.InvariantCulture, $"The query holds the letter '{query[i]}' at index {i}, whose complement is the separator letter '{separator}': its reverse complement holds the separator on the reverse strand, no document holds it, a match that crosses a border is no match of a collection."), nameof(query));
        }
    }

    /// <summary>Refuses by name a query of a separated collection that holds the separator letter on the forward strand (the check of the forward-only members).</summary>
    internal void CheckForwardQuery(ReadOnlySpan<char> query)
    {
        if (_separator is not { } separator) return;
        int at = query.IndexOf(separator);
        if (at >= 0) throw new ArgumentException(string.Create(CultureInfo.InvariantCulture, $"The query holds the separator letter '{separator}' at index {at} of the forward strand: no document holds it, a match that crosses a border is no match of a collection."), nameof(query));
    }

    private void CheckPattern(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        if (pattern.IsEmpty) throw new ArgumentException("The pattern is empty: a hit of a collection is a letter of a document, and the empty pattern has none.", nameof(pattern));
        if (_separator is { } separator)
        {
            int at = pattern.IndexOf(separator);
            if (at >= 0) throw new ArgumentException(string.Create(CultureInfo.InvariantCulture, $"The pattern holds the separator letter '{separator}' at index {at}: no document holds it, a pattern that crosses a border is no pattern of a collection."), nameof(pattern));
        }

        if (mode == StrandMode.Forward) return;
        for (int i = 0; i < pattern.Length; i++)
        {
            if (!alphabet.TryComplement(pattern[i], out _)) throw new ArgumentException(string.Create(CultureInfo.InvariantCulture, $"The letter '{pattern[i]}' (U+{(int)pattern[i]:X4}) at index {i} has no complement in the {alphabet.Name} alphabet."), nameof(pattern));
        }
    }

    private void RequireSeparated(string operation)
    {
        if (_separator is not null) return;
        throw new NotSupportedException($"{operation} needs documents that are separated: this container has no separator between its documents, so a match could run across the border of two of them. Rebuild the container from FASTA with FastaOptions.Separator to use it (count, locate, ListDocuments and CountDocuments are exact in this container).");
    }

    private static ReadOnlySpan<char> ReverseOf(ReadOnlySpan<char> pattern, Span<char> stack, ref char[]? rented, StrandAlphabet alphabet)
    {
        if (pattern.Length > stack.Length) rented = ArrayPool<char>.Shared.Rent(pattern.Length);
        Span<char> destination = (rented is null ? stack : rented)[..pattern.Length];
        alphabet.ReverseComplement(pattern, destination);
        return destination;
    }

    private static void Return(char[]? rented)
    {
        if (rented is not null) ArrayPool<char>.Shared.Return(rented);
    }

    // ------------------------------------------------------------------------------------------------------------------------ the map from a position to its document

    /// <summary>The locator of positions, or null for a collection of more than <see cref="StartsCacheLimit"/> documents (the lookups then go through the map).</summary>
    private DocumentLocator? Locator()
    {
        DocumentLocator? locator = Volatile.Read(ref _locator);
        if (locator is not null || _documentCount > StartsCacheLimit || _map.HasDocBits) return locator; // with the section DOCBITS the map answers by a rank and the cache of the starts is not built
        var built = new DocumentLocator(_map, _textLength, _separatorWidth);
        return Interlocked.CompareExchange(ref _locator, built, null) ?? built;
    }

    /// <summary>The document that owns the letter at <paramref name="position"/>, the offset in it and its length; the position is one that the index produced, so it is a letter of a document.</summary>
    private long DocumentOf(long position, DocumentLocator? locator, out long offset, out long length)
    {
        if (locator is not null) return locator.DocumentOf(position, out offset, out length);
        long document = _map.DocumentOf(position, out offset);
        length = document < 0 ? 0 : _map.Length(document);
        if ((ulong)offset >= (ulong)length) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the text position {position} is not a letter of a document of this collection (document {document}, offset {offset}, length {length}): the file is damaged"));
        return document;
    }

    private CollectionHit HitOf(long position, DocumentLocator? locator, Strand strand, long length)
    {
        long document = DocumentOf(position, locator, out long offset, out long documentLength);
        return new CollectionHit(document, offset, strand, strand == Strand.Forward ? offset : documentLength - (offset + length), length);
    }

    /// <summary>Widens a page of positions (the first longs of the memory of <paramref name="hits"/>) to hits, from the last to the first: hit <c>i</c> lies at the bytes <c>S i .. S i + S - 1</c> with <c>S</c> at least 8, a position still to be read, <c>j &lt; i</c>, at <c>8 j .. 8 j + 7</c> below it.</summary>
    private void Widen(Span<long> positions, Span<CollectionHit> hits, Strand strand, long length)
    {
        DocumentLocator? locator = Locator();
        for (int i = hits.Length - 1; i >= 0; i--)
        {
            long p = positions[i];
            hits[i] = HitOf(p, locator, strand, length);
        }
    }

    /// <summary>Fills <paramref name="hits"/> with the hits of <paramref name="searched"/> in a separated collection from the hit number <paramref name="skip"/> of that strand on (a page of any length: taken in chunks above 2^20 hits).</summary>
    private int LocateStrand(ReadOnlySpan<char> searched, Strand strand, long skip, Span<CollectionHit> hits)
    {
        EsaIndex index = _tree.Index;
        bool interval = index.TryMatch(searched, out long lo, out long hi);
        int total = 0;
        while (total < hits.Length)
        {
            Span<CollectionHit> rest = hits[total..];
            int take = Math.Min(rest.Length, ChunkHits);
            Span<long> positions = MemoryMarshal.Cast<CollectionHit, long>(rest[..take])[..take];
            int got = interval ? index.Locate(lo, hi, skip + total, positions) : 0;
            if (got > 0) Widen(positions[..got], rest[..got], strand, searched.Length);
            total += got;
            if (got < take) break;
        }

        return total;
    }

    /// <summary>The hits of the pattern or of its reverse complement in a legacy collection: the occurrences that lie inside one document, after <paramref name="skip"/> of them; <paramref name="keptSeen"/> is the number of them seen (skipped and written).</summary>
    private int LocateFiltered(ReadOnlySpan<char> searched, Strand strand, long skip, Span<CollectionHit> hits, out long keptSeen)
    {
        keptSeen = 0;
        EsaIndex index = _tree.Index;
        if (!index.TryMatch(searched, out long lo, out long hi)) return 0;
        DocumentLocator? locator = Locator();
        Span<long> chunk = stackalloc long[(int)Math.Min(Chunk, hi - lo + 1)];
        int written = 0;
        long seen = 0;
        for (long rank = lo; rank <= hi;)
        {
            int got = index.Locate(rank, hi, 0, chunk);
            if (got == 0) break;
            rank += got;
            for (int i = 0; i < got; i++)
            {
                long document = DocumentOf(chunk[i], locator, out long offset, out long length);
                if (offset + searched.Length > length) continue;
                if (seen++ < skip) continue;
                hits[written++] = new CollectionHit(document, offset, strand, strand == Strand.Forward ? offset : length - (offset + searched.Length), searched.Length);
                if (written == hits.Length)
                {
                    keptSeen = seen;
                    return written;
                }
            }
        }

        keptSeen = seen;
        return written;
    }

    /// <summary>The number of occurrences of <paramref name="searched"/> that lie inside one document of a legacy collection: the size of the slice when it is not larger than the border zones is read and filtered, else it is the size of the slice less the occurrences that cross a border, found by reading the letters before each border.</summary>
    private long CountFiltered(ReadOnlySpan<char> searched)
    {
        EsaIndex index = _tree.Index;
        if (!index.TryMatch(searched, out long lo, out long hi)) return 0;
        long total = hi - lo + 1;
        long m = searched.Length;
        if (m <= 1) return total;
        long borders = Math.Max(_documentCount - 1, 0);
        long zone = borders > long.MaxValue / (m - 1) ? long.MaxValue : (m - 1) * borders;
        if (total > zone) return total - CrossingOccurrences(searched);
        DocumentLocator? locator = Locator();
        Span<long> chunk = stackalloc long[(int)Math.Min(Chunk, hi - lo + 1)];
        long kept = 0;
        for (long rank = lo; rank <= hi;)
        {
            int got = index.Locate(rank, hi, 0, chunk);
            if (got == 0) break;
            rank += got;
            for (int i = 0; i < got; i++)
            {
                _ = DocumentOf(chunk[i], locator, out long offset, out long length);
                if (offset + m <= length) kept++;
            }
        }

        return kept;
    }

    /// <summary>The occurrences of <paramref name="searched"/> that start in the last <c>m - 1</c> letters of a document and run on into the next one: each position of those zones is compared with the pattern, a read of the text that stops at the first letter that differs.</summary>
    private long CrossingOccurrences(ReadOnlySpan<char> searched)
    {
        IIndexText text = ((ISuffixIndex)_tree).Text;
        long m = searched.Length;
        long crossing = 0;
        long previousStart = _map.Start(0);
        for (long k = 1; k <= _documentCount; k++)
        {
            long end = k < _documentCount ? _map.Start(k) : _textLength;
            if (end > previousStart && k < _documentCount)
            {
                for (long p = Math.Max(previousStart, end - m + 1); p < end; p++)
                {
                    if (p + m > _textLength) break;
                    int j = 0;
                    while (j < m && text.SymbolAt(p + j) == searched[j]) j++;
                    if (j == m) crossing++;
                }
            }

            previousStart = end;
        }

        return crossing;
    }
}
