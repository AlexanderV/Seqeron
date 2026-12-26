using System.Buffers.Binary;
using System.Globalization;
using System.Numerics;

namespace SuffixTree.Esa.External;

/// <summary>The rank of a position in a bit vector of the starts that lives on the heap (the vector of the colour-counting pass of S3.7).</summary>
internal readonly struct HeapRank(StartsBitVector vector) : IRankSource
{
    public long Rank(long position) => vector.Rank(position);
}

/// <summary>
/// The passes that make the payloads of the derived sections (work package S3.8) into memory that the caller owns and has zeroed (a mapped staging file, or a pinned array in the tests); they hold nothing else of the size of the output. <b>DocBits</b> streams the starts of the
/// record table into the blocks and counts them; <b>DocArray</b> reads the suffix array in blocks of 512 ranks and writes <c>Rank(SA[rank]) - 1</c> at <c>ceil(log2 r)</c> bits, the rank of a position coming from the heap bit vector of the starts (0.133 bytes a letter) or from a
/// <c>DOCBITS</c> section that is already there; <b>DocCount</b> runs the colour-counting pass of S3.7 (<see cref="ColourPass"/>) with its stored counts written to the payload instead of the heap, so that the state is the bit vector, 8 bytes a document and the stack.
/// </summary>
internal static unsafe class DerivedPasses
{
    private const int BlockRanks = 512;
    private const int CancelEvery = 1 << 16;

    /// <summary>Writes the payload of <c>DOCBITS</c> of a text of <paramref name="textLength"/> letters whose documents <paramref name="map"/> lists (<paramref name="payload"/> has <see cref="DerivedLayout.BitsLength"/> zero bytes).</summary>
    /// <exception cref="InvalidDataException">The starts are not strictly increasing or lie past the end of the text.</exception>
    internal static void DocBits(DocumentMap map, long textLength, byte* payload)
    {
        long documents = map.Count;
        long blocks = DerivedLayout.BitsBlocks(textLength);
        long previous = -1;
        for (long k = 0; k < documents; k++)
        {
            long start = map.Start(k);
            if (start <= previous || start > textLength) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"document {k} starts at {start} after one that starts at {previous} in a text of {textLength} symbols: the starts of a separated collection increase strictly: the file is damaged"));
            payload[start >> 3] |= (byte)(1 << (int)(start & 7));
            previous = start;
        }

        byte* counts = payload + (DerivedLayout.BlockBytes * blocks);
        uint ones = 0;
        for (long b = 0; b < blocks; b++)
        {
            BinaryPrimitives.WriteUInt32LittleEndian(new Span<byte>(counts + (4 * b), 4), ones);
            for (int i = 0; i < DerivedLayout.BlockBytes / 8; i++) ones += (uint)BitOperations.PopCount(BinaryPrimitives.ReadUInt64LittleEndian(new ReadOnlySpan<byte>(payload + (DerivedLayout.BlockBytes * b) + (8 * i), 8)));
        }

        BinaryPrimitives.WriteUInt32LittleEndian(new Span<byte>(counts + (4 * blocks), 4), ones);
    }

    /// <summary>Writes the payload of <c>DOCARRAY</c> (<paramref name="payload"/> has <see cref="DerivedLayout.ArrayLength"/> zero bytes) with the heap bit vector of the starts.</summary>
    internal static void DocArray(EsaSuffixTree tree, DocumentMap map, byte* payload, CancellationToken cancellation)
        => DocArray(tree, map, new HeapRank(new StartsBitVector(map, map.TextLength)), payload, cancellation);

    /// <summary>Writes the payload of <c>DOCARRAY</c> with the rank of a position given by <paramref name="rank"/>.</summary>
    /// <exception cref="InvalidDataException">The suffix array holds a number that is no position of the text.</exception>
    /// <exception cref="OperationCanceledException">The token is cancelled (looked at once a block of 65,536 ranks).</exception>
    internal static void DocArray<TRank>(EsaSuffixTree tree, DocumentMap map, TRank rank, byte* payload, CancellationToken cancellation)
        where TRank : struct, IRankSource
    {
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        long n = map.TextLength;
        long documents = map.Count;
        int width = DerivedLayout.ArrayWidth(documents);
        SaView sa = tree.Index.Sa;
        var positions = new long[BlockRanks];
        var writer = new PackedWriter(payload, width);
        long next = 0;
        long untilCheck = 0;
        while (next <= n)
        {
            if (untilCheck <= 0)
            {
                cancellation.ThrowIfCancellationRequested();
                untilCheck = CancelEvery;
            }

            int take = (int)Math.Min(BlockRanks, n + 1 - next);
            sa.CopyTo(next, positions.AsSpan(0, take));
            for (int j = 0; j < take; j++)
            {
                long position = positions[j];
                if ((ulong)position > (ulong)n) throw ColourReader.DamagedPosition(next + j, position, n);
                writer.Add((ulong)(rank.Rank(position) - 1));
            }

            next += take;
            untilCheck -= take;
        }

        writer.Finish();
    }

    /// <summary>Writes the payload of <c>DOCCOUNT</c> (<paramref name="payload"/> has <see cref="DerivedLayout.CountLength"/> zero bytes): the stored counts of the colour-counting pass.</summary>
    /// <exception cref="NotSupportedException">The text nests its open repeats deeper than <paramref name="maxFrames"/> levels.</exception>
    /// <exception cref="OperationCanceledException">The token is cancelled (looked at once in 65,536 intervals).</exception>
    internal static void DocCount(EsaSuffixTree tree, DocumentMap map, byte* payload, long maxFrames, CancellationToken cancellation)
    {
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        long n = map.TextLength;
        long documents = map.Count;
        var sink = new StoreInPayload(payload, DerivedLayout.CountWidth(documents), cancellation);
        ColourPass.Run(tree.Index, documents, new StartsBitVector(map, n), maxFrames, ref sink);
    }

    /// <summary>The numbers of a packed payload in the order of their index, a word at a time.</summary>
    private struct PackedWriter(byte* payload, int width)
    {
        private ulong _accumulator;
        private int _bits;
        private long _word;

        internal void Add(ulong value)
        {
            _accumulator |= value << _bits;
            _bits += width;
            if (_bits < 64) return;
            BinaryPrimitives.WriteUInt64LittleEndian(new Span<byte>(payload + (8 * _word), 8), _accumulator);
            _word++;
            _bits -= 64;
            _accumulator = _bits == 0 ? 0 : value >> (width - _bits);
        }

        internal readonly void Finish()
        {
            if (_bits > 0) BinaryPrimitives.WriteUInt64LittleEndian(new Span<byte>(payload + (8 * _word), 8), _accumulator);
        }
    }

    /// <summary>The stored count of an interval at its first l-index, written into the packed payload (the entry is zero before).</summary>
    private struct StoreInPayload(byte* payload, int width, CancellationToken cancellation) : IColourSink
    {
        private long _calls;

        public void Interval(long first, long lb, long ell, long parentEll, long count)
        {
            if ((++_calls & (CancelEvery - 1)) == 0) cancellation.ThrowIfCancellationRequested();
            long bit = first * width;
            byte* at = payload + (8 * (bit >> 6));
            int shift = (int)(bit & 63);
            ulong value = (ulong)count;
            Or(at, value << shift);
            if (shift + width > 64) Or(at + 8, value >> (64 - shift));
        }

        private static void Or(byte* at, ulong bits)
        {
            var span = new Span<byte>(at, 8);
            BinaryPrimitives.WriteUInt64LittleEndian(span, BinaryPrimitives.ReadUInt64LittleEndian(span) | bits);
        }
    }
}
