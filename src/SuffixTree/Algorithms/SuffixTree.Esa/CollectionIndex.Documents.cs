using System.Globalization;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

public sealed partial class CollectionIndex
{
    private const long FrameBytes = 32;
    private const long MinimumFrames = 1024;

    /// <summary>The stamp array of one listing in flight: a document is listed when its mark differs from the epoch of the call.</summary>
    private sealed class StampState(long documents)
    {
        internal readonly uint[] Marks = new uint[documents];
        private uint _epoch;

        internal uint NextEpoch()
        {
            if (++_epoch != 0) return _epoch;
            Array.Clear(Marks);
            _epoch = 1;
            return 1;
        }
    }

    /// <summary>
    /// Lists the distinct documents that hold <paramref name="pattern"/> on the strands of <paramref name="mode"/>: the slice of the suffix array of each strand is read through the starts and a stamp array (O(occurrences)), and a document is written the first time the slice meets it
    /// (the forward strand first, then the reverse strand: the order of the engine, not ascending). <paramref name="skip"/> of the documents are passed over first, so that a list of any length is read by pages; a page costs the occurrences scanned up to its end. In a legacy collection an
    /// occurrence that crosses a border is not counted. Allocates nothing after the first call (the stamp array is pooled: 4 bytes a document for each call in flight).
    /// </summary>
    /// <param name="pattern">The pattern: not empty, and without the separator letter of a separated collection (refused by name). The reverse strand of a pattern whose reverse complement holds the separator letter has no hit (see <see cref="LongCount"/>): it lists nothing and is not refused.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="skip">How many documents to pass over (in the order of the listing).</param>
    /// <param name="documents">Receives the documents.</param>
    /// <returns>The number of documents written, at most <paramref name="documents"/>.Length.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value, or <paramref name="skip"/> is negative.</exception>
    /// <exception cref="ArgumentException">The pattern is empty, holds the separator letter, or holds a letter without a complement in a mode that needs it.</exception>
    /// <exception cref="NotSupportedException">The collection has more than <see cref="MaxListedDocuments"/> documents (the message says what to do instead).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public int ListDocuments(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet, long skip, Span<long> documents)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        CheckPattern(pattern, mode, alphabet);
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        RequireListable();
        if (documents.IsEmpty) return 0;
        _ = Distinct(pattern, mode, alphabet, skip, documents, out int written);
        return written;
    }

    /// <summary>
    /// The number of distinct documents that hold <paramref name="pattern"/> on the strands of <paramref name="mode"/>: in a separated collection the stored count of the interval of the pattern (the colour-counting pass of ADR-006 section 6, built on the first call, see
    /// <see cref="PrepareCounting"/>; a read is O(1)), the union of the two strands costing a listing when both have an occurrence and the intervals differ; in a legacy collection the number of documents in the listing of the hits that lie inside one document. It equals the number of
    /// documents of <see cref="ListDocuments"/> on every pattern.
    /// </summary>
    /// <param name="pattern">The pattern: not empty, and without the separator letter of a separated collection (refused by name). The reverse strand of a pattern whose reverse complement holds the separator letter has no hit (see <see cref="LongCount"/>): it counts nothing and is not refused.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <returns>The number of documents.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The pattern is empty, holds the separator letter, or holds a letter without a complement in a mode that needs it.</exception>
    /// <exception cref="NotSupportedException">The pass would need more than the budget of the instance (see <see cref="PrepareCounting"/>), or a legacy collection has more than <see cref="MaxListedDocuments"/> documents.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long CountDocuments(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckCall(mode, alphabet);
        CheckPattern(pattern, mode, alphabet);
        if (_separator is null)
        {
            RequireListable();
            return Distinct(pattern, mode, alphabet, 0, default, out _);
        }

        DocCountView? stored = _derived?.Count;
        PackedCounts? counts = stored is null ? Counts() : null; // with the section DOCCOUNT the pass is not run and its budget does not apply
        char[]? rented = null;
        try
        {
            Span<char> stack = stackalloc char[mode != StrandMode.Forward && pattern.Length <= StackLetters ? pattern.Length : 0];
            ReadOnlySpan<char> reverse = mode == StrandMode.Forward ? default : ReverseOf(pattern, stack, ref rented, alphabet);
            EsaIndex index = _tree.Index;
            long forwardLo = 0, forwardHi = 0, backwardLo = 0, backwardHi = 0;
            bool hasForward = mode != StrandMode.Reverse && index.TryMatch(pattern, out forwardLo, out forwardHi);
            bool hasBackward = mode != StrandMode.Forward && !HoldsSeparator(reverse) && index.TryMatch(reverse, out backwardLo, out backwardHi);
            if (hasForward && hasBackward && (forwardLo != backwardLo || forwardHi != backwardHi))
            {
                RequireListable();
                return Distinct(pattern, mode, alphabet, 0, default, out _);
            }

            if (hasForward) return StoredCount(counts, stored, forwardLo, forwardHi);
            return hasBackward ? StoredCount(counts, stored, backwardLo, backwardHi) : 0;
        }
        finally
        {
            Return(rented);
        }
    }

    /// <summary>
    /// Builds the colour-counting pass now (<see cref="CountDocuments"/> does it on its first call): one pass over the ranks of the suffix array with a stack of the open lcp-intervals and the last rank of every document, the count of each interval stored at its first l-index at
    /// <c>ceil(log2(r + 1))</c> bits. It is idempotent, safe for concurrent callers (the pass runs once) and lives for the life of the instance. <b>It refuses by name</b> a collection that needs more than the budget of the instance (<see cref="CountingBytes"/>, <see cref="MaxCountingDocuments"/>)
    /// and a text whose open repeats nest deeper than the stack that the budget leaves.
    /// </summary>
    /// <exception cref="NotSupportedException">The container is legacy (the pass needs the separators), or the pass needs more than the budget; the message names the numbers and the way out.</exception>
    /// <exception cref="InvalidDataException">The container is damaged where the pass reads it.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public void PrepareCounting()
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        RequireSeparated("Counting the documents of a pattern by the colour-counting pass");
        if (_derived?.Count is null) _ = Counts(); // the section DOCCOUNT holds the counts: there is no pass to run
    }

    /// <summary>
    /// The bytes that the colour-counting pass needs for a text of <paramref name="textLength"/> letters in <paramref name="documents"/> documents, the stack of open repeats excepted (32 bytes a level, up to what the budget leaves): the stored counts at <c>ceil(log2(documents + 1))</c> bits a
    /// rank, the bit vector of the starts (0.133 bytes a letter, dropped after the pass) and 8 bytes a document. The peak of RssAnon of the pass is this number and the process's own, which the measurement of the package reads by a peak sampler.
    /// </summary>
    /// <param name="textLength">The length of the text, separators included.</param>
    /// <param name="documents">The number of documents, at least 1.</param>
    /// <returns>The bytes (saturated at <see cref="long.MaxValue"/>).</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="textLength"/> is negative or <paramref name="documents"/> is below 1.</exception>
    public static long CountingBytes(long textLength, long documents)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(documents, 1);
        int bits = PackedCounts.BitsFor(documents);
        UInt128 counts = ((((UInt128)(textLength + 2) * (UInt128)bits) + 63) / 64 * 8) + 8;
        UInt128 total = counts + (UInt128)StartsBitVector.BytesFor(textLength) + (((UInt128)documents + 1) * 8);
        return total > long.MaxValue ? long.MaxValue : (long)total;
    }

    /// <summary>The largest number of documents for which <see cref="CountingBytes"/> over a text of <paramref name="textLength"/> letters fits <paramref name="budgetBytes"/>: the number that the pass states, and refuses a collection beyond by name (0 when not even one document fits).</summary>
    /// <param name="textLength">The length of the text, separators included.</param>
    /// <param name="budgetBytes">The budget; the default is <see cref="DefaultCountingBudgetBytes"/>.</param>
    /// <returns>The number of documents.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="textLength"/> is negative or <paramref name="budgetBytes"/> is not positive.</exception>
    public static long MaxCountingDocuments(long textLength, long budgetBytes = DefaultCountingBudgetBytes)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(budgetBytes);
        if (CountingBytes(textLength, 1) > budgetBytes) return 0;
        long low = 1, high = 1L << 40;
        while (low < high)
        {
            long middle = low + ((high - low + 1) >> 1);
            if (CountingBytes(textLength, middle) <= budgetBytes) low = middle;
            else high = middle - 1;
        }

        return low;
    }

    // ------------------------------------------------------------------------------------------------------------------------ the scan of a slice

    private void RequireListable()
    {
        if (_documentCount <= MaxListedDocuments) return;
        throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"listing the documents of a pattern keeps a stamp array of 4 bytes a document for each call in flight, and this collection has {_documentCount} documents, more than the {MaxListedDocuments} that CollectionIndex lists: count the documents with CountDocuments (a separated collection), or page the hits with Locate and map them with Documents"));
    }

    private StampState Rent()
    {
        lock (_gate)
        {
            if (_stamps.Count > 0) return _stamps.Pop();
        }

        return new StampState(_documentCount);
    }

    private void Release(StampState state)
    {
        lock (_gate) _stamps.Push(state);
    }

    /// <summary>The distinct documents of the hits on the strands of <paramref name="mode"/>, in the order of the first meeting; the ones after <paramref name="skip"/> go to <paramref name="output"/> (nothing is written when it is empty: the call only counts). Returns the number of distinct documents met.</summary>
    private long Distinct(ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet, long skip, Span<long> output, out int written)
    {
        written = 0;
        StampState state = Rent();
        try
        {
            uint epoch = state.NextEpoch();
            char[]? rented = null;
            try
            {
                Span<char> stack = stackalloc char[mode != StrandMode.Forward && pattern.Length <= StackLetters ? pattern.Length : 0];
                ReadOnlySpan<char> reverse = mode == StrandMode.Forward ? default : ReverseOf(pattern, stack, ref rented, alphabet);
                long distinct = 0;
                bool more = true;
                if (mode != StrandMode.Reverse) more = ScanSlice(pattern, state.Marks, epoch, skip, output, ref distinct, ref written);
                if (more && mode != StrandMode.Forward && !HoldsSeparator(reverse)) _ = ScanSlice(reverse, state.Marks, epoch, skip, output, ref distinct, ref written);
                return distinct;
            }
            finally
            {
                Return(rented);
            }
        }
        finally
        {
            Release(state);
        }
    }

    /// <summary>Reads the slice of <paramref name="searched"/> through the starts; false when <paramref name="output"/> is full.</summary>
    private bool ScanSlice(ReadOnlySpan<char> searched, uint[] marks, uint epoch, long skip, Span<long> output, ref long distinct, ref int written)
    {
        EsaIndex index = _tree.Index;
        if (!index.TryMatch(searched, out long lo, out long hi)) return true;
        if (_derived?.Array is { } array) return ScanArray(array, lo, hi, marks, epoch, skip, output, ref distinct, ref written);
        DocumentLocator? locator = Locator();
        bool filter = _separator is null;
        long m = searched.Length;
        Span<long> chunk = stackalloc long[(int)Math.Min(Chunk, hi - lo + 1)];
        for (long rank = lo; rank <= hi;)
        {
            int got = index.Locate(rank, hi, 0, chunk);
            if (got == 0) break;
            rank += got;
            for (int i = 0; i < got; i++)
            {
                long document = DocumentOf(chunk[i], locator, out long offset, out long length);
                if (filter && offset + m > length) continue;
                if (marks[document] == epoch) continue;
                marks[document] = epoch;
                if (distinct++ < skip || output.IsEmpty) continue;
                output[written++] = document;
                if (written == output.Length) return false;
            }
        }

        return true;
    }

    /// <summary>Reads the slice <c>[lo, hi]</c> of the section <c>DOCARRAY</c>: the documents of the ranks, in the order of the slice, which is the order in which <see cref="ScanSlice"/> meets them; false when <paramref name="output"/> is full.</summary>
    private static bool ScanArray(DocArrayView array, long lo, long hi, uint[] marks, uint epoch, long skip, Span<long> output, ref long distinct, ref int written)
    {
        Span<uint> chunk = stackalloc uint[(int)Math.Min(Chunk, hi - lo + 1)];
        for (long rank = lo; rank <= hi;)
        {
            Span<uint> part = chunk[..(int)Math.Min(chunk.Length, hi - rank + 1)];
            array.CopyTo(rank, part);
            rank += part.Length;
            foreach (uint document in part)
            {
                if (marks[document] == epoch) continue;
                marks[document] = epoch;
                if (distinct++ < skip || output.IsEmpty) continue;
                output[written++] = document;
                if (written == output.Length) return false;
            }
        }

        return true;
    }

    // ------------------------------------------------------------------------------------------------------------------------ the stored counts

    private PackedCounts Counts()
    {
        PackedCounts? counts = Volatile.Read(ref _counts);
        if (counts is not null) return counts;
        lock (_gate)
        {
            if (_counts is null)
            {
                long n = _textLength, r = _documentCount;
                long bytes = CountingBytes(n, r);
                if (bytes > _budget) throw CountingRefused(n, r, bytes);
                long maxFrames = Math.Max(MinimumFrames, (_budget - bytes) / FrameBytes);
                var built = new PackedCounts(n + 2, PackedCounts.BitsFor(r));
                var lookup = new StartsBitVector(_map, n);
                var sink = new StoreCounts(built);
                ColourPass.Run(_tree.Index, r, lookup, maxFrames, ref sink);
                Volatile.Write(ref _counts, built);
            }

            return _counts;
        }
    }

    private NotSupportedException CountingRefused(long n, long r, long bytes)
        => new(string.Create(CultureInfo.InvariantCulture, $"counting the documents of a pattern for {r} documents over {n} letters needs {bytes} bytes (the counts take {PackedCounts.BitsFor(r)} bits a rank, the pass 0.133 bytes a letter and 8 bytes a document), more than the {_budget} bytes that this CollectionIndex may use; the largest number of documents at this length is {MaxCountingDocuments(n, _budget)}: list the documents with ListDocuments, or split the collection"));

    private long StoredCount(PackedCounts? counts, DocCountView? stored, long lo, long hi)
    {
        if (lo == hi) return 1;
        EsaIndex index = _tree.Index;
        long after = hi + 1 <= _textLength ? index.Lcp[hi + 1] : -1;
        bool lastChild = after < index.Lcp[lo];
        long first = index.Child.FirstLIndex(lo, hi, lastChild);
        if (first <= lo || first > hi) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the first l-index {first} of the interval [{lo}, {hi}] is not inside it: the child table is damaged"));
        return stored is not null ? stored.Get(first) : counts!.Get(first);
    }

    private readonly struct StoreCounts(PackedCounts counts) : IColourSink
    {
        public void Interval(long first, long lb, long ell, long parentEll, long count) => counts.Set(first, count);
    }
}
