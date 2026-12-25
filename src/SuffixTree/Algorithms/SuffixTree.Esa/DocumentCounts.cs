using System.Globalization;
using System.Numerics;

namespace SuffixTree.Esa;

/// <summary>
/// A bit vector over the positions <c>0 .. n</c> of a separated text with a bit set at the start of every document, and the rank of a position in it (work package S3.7, the colour of a suffix for the counting pass): a block of 8 words (one cache line) is
/// summed from a count that is kept for the block, so a lookup is one random read of the block and one of its count (0.133 bytes per symbol). It is <b>built for one pass and dropped after it</b>; it is not the <c>DOCBITS</c> section of S3.8.
/// <para>In a separated text the starts are strictly increasing, and a position is a separator position exactly when the position after it is a start (the separator before a document stands at <c>start - 1</c>), so <see cref="Colour"/> needs the one structure.</para>
/// </summary>
internal sealed class StartsBitVector
{
    private const int BlockWords = 8;

    private readonly ulong[] _words;
    private readonly uint[] _blocks;

    /// <summary>The bit vector of the starts of <paramref name="map"/> over a text of <paramref name="textLength"/> symbols.</summary>
    /// <exception cref="InvalidDataException">The starts are not strictly increasing, or one lies past the end of the text: the table is damaged.</exception>
    /// <exception cref="NotSupportedException">More than 2^32 - 1 documents.</exception>
    internal StartsBitVector(DocumentMap map, long textLength)
    {
        long documents = map.Count;
        if (documents >= uint.MaxValue) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the collection has {documents} documents; the counting pass numbers them with 32 bits"));
        long bits = textLength + 1;
        long words = ((bits + 63) / 64) + 1;
        words = (words + BlockWords - 1) / BlockWords * BlockWords;
        _words = new ulong[words];
        _blocks = new uint[(words / BlockWords) + 1];
        long previous = -1;
        for (long k = 0; k < documents; k++)
        {
            long start = map.Start(k);
            if (start <= previous || start > textLength) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"document {k} starts at {start} after one that starts at {previous} in a text of {textLength} symbols: the starts of a separated collection increase strictly: the file is damaged"));
            _words[start >> 6] |= 1UL << (int)(start & 63);
            previous = start;
        }

        uint ones = 0;
        for (long b = 0; b < _blocks.Length - 1; b++)
        {
            _blocks[b] = ones;
            for (int i = 0; i < BlockWords; i++) ones += (uint)BitOperations.PopCount(_words[(b * BlockWords) + i]);
        }

        _blocks[^1] = ones;
    }

    /// <summary>The bytes that the structure takes for a text of <paramref name="textLength"/> symbols.</summary>
    internal static long BytesFor(long textLength)
    {
        long words = ((textLength + 1 + 63) / 64) + 1;
        words = (words + BlockWords - 1) / BlockWords * BlockWords;
        return (words * 8) + (((words / BlockWords) + 1) * 4);
    }

    /// <summary>The document that owns the letter at <paramref name="position"/>, or -1 for a separator position.</summary>
    internal long Colour(long position)
    {
        long next = position + 1;
        if (((_words[next >> 6] >> (int)(next & 63)) & 1) != 0) return -1;
        return Rank(position) - 1;
    }

    /// <summary>The number of starts at or before <paramref name="position"/>: the count of the block, the words of the block before the word of the position (one cache line, summed without a loop that mispredicts) and the bits of that word up to the position.</summary>
    internal long Rank(long position)
    {
        long w = position >> 6;
        long block = w >> 3;
        ReadOnlySpan<ulong> line = _words.AsSpan((int)(block << 3), BlockWords);
        int k = (int)(w & 7);
        long ones = _blocks[block];
        for (int i = 0; i < 7; i++) ones += BitOperations.PopCount(line[i]) & Full(i, k);
        return ones + BitOperations.PopCount(line[k] & (ulong.MaxValue >> (63 - (int)(position & 63))));
    }

    /// <summary>All ones (-1) when word <paramref name="i"/> lies before word <paramref name="k"/> of the block, else 0: a mask, so that the sum has no branch.</summary>
    private static int Full(int i, int k) => ((k - i - 1) >> 31) ^ -1;
}

/// <summary>Unsigned numbers of a fixed width of bits in a packed array of words (the stored counts of the counting pass: <c>ceil(log2(r + 1))</c> bits per rank).</summary>
internal sealed class PackedCounts
{
    private readonly ulong[] _words;
    private readonly int _bits;
    private readonly ulong _mask;

    /// <summary>An array of <paramref name="entries"/> numbers of <paramref name="bits"/> bits each, all zero.</summary>
    internal PackedCounts(long entries, int bits)
    {
        _bits = bits;
        _mask = bits >= 64 ? ulong.MaxValue : (1UL << bits) - 1;
        _words = new ulong[(((entries * bits) + 63) / 64) + 1];
    }

    /// <summary>The number of bits that holds every number up to <paramref name="maximum"/>.</summary>
    internal static int BitsFor(long maximum) => 64 - BitOperations.LeadingZeroCount((ulong)maximum);

    /// <summary>Stores <paramref name="value"/> at <paramref name="index"/>, once: the entry is zero before.</summary>
    internal void Set(long index, long value)
    {
        long bit = index * _bits;
        long w = bit >> 6;
        int shift = (int)(bit & 63);
        _words[w] |= (ulong)value << shift;
        if (shift + _bits > 64) _words[w + 1] |= (ulong)value >> (64 - shift);
    }

    /// <summary>The number at <paramref name="index"/>.</summary>
    internal long Get(long index)
    {
        long bit = index * _bits;
        long w = bit >> 6;
        int shift = (int)(bit & 63);
        ulong value = _words[w] >> shift;
        if (shift + _bits > 64) value |= _words[w + 1] << (64 - shift);
        return (long)(value & _mask);
    }
}

/// <summary>Receives the closed lcp-intervals of the colour-counting pass.</summary>
internal interface IColourSink
{
    /// <summary>
    /// The internal interval with first l-index <paramref name="first"/>, left border <paramref name="lb"/> and value <paramref name="ell"/> (the length of its label) is closed; <paramref name="parentEll"/> is the value of its parent; <paramref name="count"/> is the
    /// number of distinct documents among its leaves. The root is not reported.
    /// </summary>
    void Interval(long first, long lb, long ell, long parentEll, long count);
}

/// <summary>One block of the ranks of the pass: for each rank the LCP value and the rank at which the document of its suffix last occurred (-1: never); the block that holds the last rank also holds the sentinel of rank n + 1, whose LCP value is -1.</summary>
internal sealed class ColourBlock
{
    internal const int Ranks = 512;

    internal readonly long[] Values = new long[Ranks + 1];
    internal readonly long[] Previous = new long[Ranks + 1];

    /// <summary>The rank of the first entry.</summary>
    internal long Start;

    /// <summary>The number of ranks of the text in the block (the sentinel is not counted).</summary>
    internal int Real;

    /// <summary>True for the last block, which carries the sentinel after its <see cref="Real"/> ranks.</summary>
    internal bool Final;
}

/// <summary>
/// Reads the ranks of the suffix array in order and makes the blocks of the pass: the suffix positions of a block (one bulk read), their LCP values, the document of each position (the bit vector of the starts: the random reads of a block are independent of each other and
/// overlap) and the last rank of that document, which the block then updates. It keeps the last ranks (8 bytes a document); the state is its own, so that a thread of its own can run it ahead of the stack.
/// </summary>
internal sealed class ColourReader
{
    private readonly long _n;
    private readonly SaView _sa;
    private readonly StartsBitVector _lookup;
    private readonly long[] _last;
    private readonly long[] _positions = new long[ColourBlock.Ranks];
    private readonly long[] _colours = new long[ColourBlock.Ranks];
    private readonly long _none;
    private CompactLcp.LongCursor _lcp;
    private long _next = 1;

    internal ColourReader(EsaIndex index, long documents, StartsBitVector lookup)
    {
        _n = index.TextLength;
        _sa = index.Sa;
        _lcp = index.Lcp.CreateLongCursor();
        _lookup = lookup;
        _none = documents;
        _last = new long[documents + 1];
        Array.Fill(_last, -1);
    }

    /// <summary>The refusal of a suffix array that holds a number that is no position of the text.</summary>
    internal static InvalidDataException DamagedPosition(long rank, long position, long n)
        => new(string.Create(CultureInfo.InvariantCulture, $"the suffix array holds {position} at rank {rank}, which is no position of a text of {n} symbols: the file is damaged"));

    /// <summary>Fills <paramref name="block"/> with the next ranks; false when there are none left.</summary>
    internal bool Fill(ColourBlock block)
    {
        if (_next > _n) return false;
        long start = _next;
        int real = (int)Math.Min(ColourBlock.Ranks, _n - start + 1);
        _sa.CopyTo(start, _positions.AsSpan(0, real));
        for (int j = 0; j < real; j++) block.Values[j] = _lcp.Get(start + j);
        for (int j = 0; j < real; j++)
        {
            long position = _positions[j];
            if ((ulong)position >= (ulong)_n) throw DamagedPosition(start + j, position, _n);
            long colour = _lookup.Colour(position);
            _colours[j] = colour < 0 ? _none : colour;
        }

        for (int j = 0; j < real; j++)
        {
            long document = _colours[j];
            block.Previous[j] = _last[document];
            _last[document] = start + j;
        }

        block.Start = start;
        block.Real = real;
        block.Final = start + real > _n;
        if (block.Final)
        {
            block.Values[real] = -1;
            block.Previous[real] = -1;
        }

        _next = start + real;
        return true;
    }
}

/// <summary>
/// The blocks of a <see cref="ColourReader"/> made on a thread of their own, a few blocks ahead of the pass that takes them (a ring of four): the reads of the suffix array, the LCP array and the bit vector, 20 of the 40 nanoseconds a rank costs, run beside the stack instead of
/// before it. The pass waits for a block that is not ready and the reader for a slot that is not free, so the answer does not depend on the speed of either; <see cref="Dispose"/> stops the reader and waits for it (the calling thread holds the tree's reader gate until then). A
/// failure of the reader is rethrown by <see cref="Take"/>.
/// </summary>
internal sealed class ColourPipeline : IDisposable
{
    private const int Slots = 4;

    private readonly ColourReader _reader;
    private readonly ColourBlock[] _ring = new ColourBlock[Slots];
    private readonly SemaphoreSlim _filled = new(0);
    private readonly SemaphoreSlim _free = new(Slots);
    private readonly Thread _thread;
    private volatile bool _stop;
    private Exception? _failure;
    private int _taken;

    internal ColourPipeline(ColourReader reader)
    {
        _reader = reader;
        for (int i = 0; i < Slots; i++) _ring[i] = new ColourBlock();
        _thread = new Thread(Read) { IsBackground = true, Name = "collection-colour-reader" };
        _thread.Start();
    }

    private void Read()
    {
#pragma warning disable CA1031 // a failure of any kind in the reader thread is recorded and rethrown, with its own type and stack, on the thread of the pass (an unhandled exception would end the process)
        try
        {
            int slot = 0;
            while (!_stop)
            {
                _free.Wait();
                if (_stop) return;
                bool more = _reader.Fill(_ring[slot]);
                if (!more) _ring[slot].Real = -1;
                _filled.Release();
                if (!more) return;
                slot = (slot + 1) % Slots;
            }
        }
        catch (Exception e)
        {
            _failure = e;
            _filled.Release();
        }
#pragma warning restore CA1031
    }

    /// <summary>The next block, or null after the last one.</summary>
    internal ColourBlock? Take()
    {
        _filled.Wait();
        if (_failure is not null) System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(_failure).Throw();
        ColourBlock block = _ring[_taken % Slots];
        if (block.Real < 0) return null;
        _taken++;
        return block;
    }

    /// <summary>Gives a block back to the reader.</summary>
    internal void Release() => _free.Release();

    public void Dispose()
    {
        _stop = true;
        _free.Release(Slots);
        _thread.Join();
        _filled.Dispose();
        _free.Dispose();
    }
}

/// <summary>
/// The colour-counting pass of ADR-006 section 6 (Hui 1992, the leaf-count approach): one pass over the ranks of the suffix array with a stack of the open lcp-intervals and the last rank of every document. The count of an interval is its leaves minus
/// the duplicates charged to it: the leaf of rank <c>i</c> whose document last occurred at rank <c>p</c> is charged to the deepest open interval that holds both (a binary search over the stack by left border), and the duplicates of an interval are the
/// charges of its subtree, which a closing interval hands to its parent. The leaves of the separator positions have one colour of their own, which only the intervals whose label starts with the separator hold (they are never asked for).
/// <para>The state is O(r) (the last rank of every document) and the stack, 32 bytes a frame, of at most <c>maxFrames</c> frames: a text whose open repeats nest deeper is refused by name. The ranks are read in blocks of 512, by a thread of their own for a text of at least 2^16 symbols
/// when the machine has a second processor (<see cref="ColourPipeline"/>), so that the random reads overlap the stack; the result does not depend on it.</para>
/// </summary>
internal static class ColourPass
{
    private const long PipelineFrom = 1L << 16;

    internal static void Run<TSink>(EsaIndex index, long documents, StartsBitVector lookup, long maxFrames, ref TSink sink)
        where TSink : struct, IColourSink
    {
        long n = index.TextLength;
        if (n < 1) return;
        var reader = new ColourReader(index, documents, lookup);
        using ColourPipeline? pipeline = n >= PipelineFrom && Environment.ProcessorCount > 1 ? new ColourPipeline(reader) : null;
        ColourBlock? own = pipeline is null ? new ColourBlock() : null;
        int capacity = (int)Math.Max(1, Math.Min(maxFrames, 64));
        long[] ell = new long[capacity], lb = new long[capacity], dup = new long[capacity], first = new long[capacity];
        int top = 0;
        while (true)
        {
            ColourBlock? block = own;
            if (pipeline is not null) block = pipeline.Take();
            else if (!reader.Fill(own!)) block = null;
            if (block is null) break;
            long start = block.Start;
            int total = block.Final ? block.Real + 1 : block.Real;
            long[] values = block.Values, previous = block.Previous;
            for (int j = 0; j < total; j++)
            {
                long i = start + j;
                long cur = values[j];
                long left = i - 1;
                long carry = 0;
                while (cur < ell[top])
                {
                    long childLb = lb[top];
                    long childDup = dup[top];
                    long leaves = (i - 1) - Math.Max(childLb, 1) + 1;
                    int popped = top;
                    top--;
                    if (popped > 0)
                    {
                        long parent = Math.Max(cur, ell[top]);
                        sink.Interval(first[popped], childLb, ell[popped], parent, leaves - childDup);
                    }

                    left = childLb;
                    if (top >= 0 && cur <= ell[top])
                    {
                        dup[top] += childDup;
                        carry = 0;
                    }
                    else
                    {
                        carry = childDup;
                    }

                    if (top < 0) break;
                }

                if (i > n) break;
                if (cur > ell[top])
                {
                    top++;
                    if (top == capacity) Grow(ref capacity, maxFrames, ref ell, ref lb, ref dup, ref first, n, documents);
                    ell[top] = cur;
                    lb[top] = left;
                    dup[top] = carry;
                    first[top] = i;
                }

                long p = previous[j];
                if (p >= 0)
                {
                    int lo = 0, size = top + 1;                           // the last frame whose left border is at or before p: a search without a branch on the comparison
                    while (size > 1)
                    {
                        int half = size >> 1;
                        lo = lb[lo + half] <= p ? lo + half : lo;
                        size -= half;
                    }

                    dup[lo]++;
                }
            }

            pipeline?.Release();
        }
    }

    private static void Grow(ref int capacity, long maxFrames, ref long[] ell, ref long[] lb, ref long[] dup, ref long[] first, long n, long documents)
    {
        if (capacity >= maxFrames) throw Nested(maxFrames, n, documents);
        capacity = (int)Math.Min(maxFrames, Math.Min((long)capacity * 2, Array.MaxLength));
        Array.Resize(ref ell, capacity);
        Array.Resize(ref lb, capacity);
        Array.Resize(ref dup, capacity);
        Array.Resize(ref first, capacity);
    }

    /// <summary>The refusal of a text whose open repeats nest deeper than the stack the budget leaves.</summary>
    internal static NotSupportedException Nested(long maxFrames, long n, long documents)
        => new(string.Create(CultureInfo.InvariantCulture, $"the repeats of this text of {n} letters in {documents} documents nest more than {maxFrames} levels deep (a long run of one letter, a long tandem repeat): the pass keeps one frame of 32 bytes per level and the budget leaves room for {maxFrames}; count the documents with ListDocuments, or index the collection without the run"));
}
