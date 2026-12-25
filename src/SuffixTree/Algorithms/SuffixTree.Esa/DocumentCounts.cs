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

    /// <summary>The number of starts at or before <paramref name="position"/>.</summary>
    internal long Rank(long position)
    {
        long w = position >> 6;
        long block = w >> 3;
        long ones = _blocks[block];
        for (long i = block << 3; i < w; i++) ones += BitOperations.PopCount(_words[i]);
        return ones + BitOperations.PopCount(_words[w] & (ulong.MaxValue >> (63 - (int)(position & 63))));
    }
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

/// <summary>
/// The colour-counting pass of ADR-006 section 6 (Hui 1992, the leaf-count approach): one pass over the ranks of the suffix array with a stack of the open lcp-intervals and the last rank of every document. The count of an interval is its leaves minus
/// the duplicates charged to it: the leaf of rank <c>i</c> whose document last occurred at rank <c>p</c> is charged to the deepest open interval that holds both (a binary search over the stack by left border), and the duplicates of an interval are the
/// charges of its subtree, which a closing interval hands to its parent. The leaves of the separator positions have one colour of their own, which only the intervals whose label starts with the separator hold (they are never asked for).
/// <para>The state is O(r) (the last rank of every document) and the stack, 32 bytes a frame, of at most <c>maxFrames</c> frames: a text whose open repeats nest deeper is refused by name. The ranks are read in blocks of 512 so that the random reads of the colours overlap.</para>
/// </summary>
internal static class ColourPass
{
    private const int Block = 512;

    internal static void Run<TSink>(EsaIndex index, long documents, StartsBitVector lookup, long maxFrames, ref TSink sink)
        where TSink : struct, IColourSink
    {
        long n = index.TextLength;
        if (n < 1) return;
        SaView sa = index.Sa;
        CompactLcp.LongCursor lcp = index.Lcp.CreateLongCursor();
        long none = documents;
        var last = new long[documents + 1];
        Array.Fill(last, -1);
        int capacity = (int)Math.Max(1, Math.Min(maxFrames, 64));
        long[] ell = new long[capacity], lb = new long[capacity], dup = new long[capacity], first = new long[capacity];
        int top = 0;
        var positions = new long[Block];
        var values = new long[Block + 1];
        var colours = new long[Block];
        for (long start = 1; start <= n; start += Block)
        {
            int real = (int)Math.Min(Block, n - start + 1);
            bool final = start + real > n;                                // the last block also carries the sentinel of rank n + 1, which closes every open interval
            sa.CopyTo(start, positions.AsSpan(0, real));
            for (int j = 0; j < real; j++) values[j] = lcp.Get(start + j);
            for (int j = 0; j < real; j++)
            {
                long colour = lookup.Colour(positions[j]);
                colours[j] = colour < 0 ? none : colour;
            }

            int total = real;
            if (final)
            {
                values[real] = -1;
                total = real + 1;
            }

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

                long doc = colours[j];
                long p = last[doc];
                if (p >= 0)
                {
                    if (lb[top] <= p)
                    {
                        dup[top]++;
                    }
                    else
                    {
                        int lo = 0, hi = top;
                        while (lo < hi)
                        {
                            int mid = (lo + hi + 1) >> 1;
                            if (lb[mid] <= p) lo = mid;
                            else hi = mid - 1;
                        }

                        dup[lo]++;
                    }
                }

                last[doc] = i;
            }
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
