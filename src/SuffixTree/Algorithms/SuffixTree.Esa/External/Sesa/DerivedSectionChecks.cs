using System.Buffers.Binary;
using System.Globalization;
using System.Numerics;

namespace SuffixTree.Esa.External;

/// <summary>
/// The checks of the Structure level for the derived sections (work package S3.8): what can be checked cheaply and by name, in one sequential pass over each payload and O(documents) reads of the record table: <c>DOCARRAY</c> every value is below r, the bits past the last
/// entry and the spare word are zero, and a sample of ranks (4,096 spread over the array, or all of them) holds <c>Rank(SA[rank]) - 1</c>; <c>DOCCOUNT</c> every count is at most r and the padding is zero; <c>DOCBITS</c> no bit past position n + 1, the popcount of the blocks is r
/// and equals the last count, every count is the running sum, and the bit of every start of <c>DOCMAP</c> is set (so the vector is exactly the starts). A section that is consistent with itself and wrong in a way that only a full pass can see is not found here (the CRC of the
/// Sections level is what sees accidental damage).
/// </summary>
internal static unsafe class DerivedSectionChecks
{
    private const int SampleRanks = 4096;
    private const int ChunkEntries = 4096;

    /// <summary>Checks the derived sections of <paramref name="file"/> against the record table <paramref name="docs"/>; a container without them passes.</summary>
    /// <exception cref="InvalidDataException">A section is damaged.</exception>
    internal static void Verify(SesaFile file, DocMapReader docs)
    {
        ArgumentNullException.ThrowIfNull(file);
        ArgumentNullException.ThrowIfNull(docs);
        DerivedEntries? found = DerivedEntries.Open(file);
        if (found is null) return;
        long n = found.TextLength, r = found.Documents;
        if (docs.Count != r) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP section lists {docs.Count} documents, the COLLECTION section {r}: the file is damaged"));
        if (found.Bits is { } bits) VerifyBits(file, bits, n, r, docs);
        if (found.Count is { } count) VerifyCount(file, count, n, r);
        if (found.Array is { } array) VerifyArray(file, array, n, r, docs);
    }

    private static void VerifyArray(SesaFile file, SesaSection s, long n, long r, DocMapReader docs)
    {
        byte* payload = file.Data + s.Offset;
        long ranks = n + 1;
        var view = new DocArrayView(payload, ranks, r);
        Span<uint> chunk = stackalloc uint[ChunkEntries];
        for (long first = 0; first < ranks;)
        {
            int take = (int)Math.Min(ChunkEntries, ranks - first);
            view.CopyTo(first, chunk[..take]); // a value that is not below r is refused by name
            first += take;
        }

        CheckPadding(payload, s.Length, ranks * view.Width, "DOCARRAY");
        SaView sa = file.Sa;
        Span<long> one = stackalloc long[1];
        long samples = Math.Min(ranks, SampleRanks);
        for (long i = 0; i < samples; i++)
        {
            long rank = samples == 1 ? 0 : i * (ranks - 1) / (samples - 1);
            sa.CopyTo(rank, one);
            long position = one[0];
            if ((ulong)position > (ulong)n) throw ColourReader.DamagedPosition(rank, position, n);
            long expected = StartsAtOrBefore(docs, r, position) - 1;
            long stored = view.Get(rank);
            if (stored != expected) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCARRAY section holds the document {stored} at rank {rank}, the suffix at position {position} belongs to the document {expected}: the file is damaged"));
        }
    }

    private static void VerifyCount(SesaFile file, SesaSection s, long n, long r)
    {
        byte* payload = file.Data + s.Offset;
        var view = new DocCountView(payload, n + 1, r);
        for (long i = 0; i <= n; i++) _ = view.Get(i); // a count above r is refused by name
        CheckPadding(payload, s.Length, (n + 1) * DerivedLayout.CountWidth(r), "DOCCOUNT");
    }

    private static void VerifyBits(SesaFile file, SesaSection s, long n, long r, DocMapReader docs)
    {
        byte* payload = file.Data + s.Offset;
        long blocks = DerivedLayout.BitsBlocks(n);
        long total = 0;
        long lastBit = n + 1;
        long used = DerivedLayout.BlockBytes * blocks;
        long firstPast = lastBit + 1; // no bit past the position n + 1
        if (firstPast < 8 * used)
        {
            long byteAt = firstPast >> 3;
            int bitInByte = (int)(firstPast & 7);
            if (bitInByte != 0)
            {
                if ((payload[byteAt] >> bitInByte) != 0) throw PastTheEnd(n, lastBit);
                byteAt++;
            }

            for (; byteAt < used; byteAt++)
            {
                if (payload[byteAt] != 0) throw PastTheEnd(n, lastBit);
            }
        }

        long[] before = new long[blocks];
        for (long b = 0; b < blocks; b++)
        {
            before[b] = total;
            for (int i = 0; i < DerivedLayout.BlockBytes / 8; i++) total += BitOperations.PopCount(BinaryPrimitives.ReadUInt64LittleEndian(new ReadOnlySpan<byte>(payload + (DerivedLayout.BlockBytes * b) + (8 * i), 8)));
        }

        byte* counts = payload + used;
        long last = BinaryPrimitives.ReadUInt32LittleEndian(new ReadOnlySpan<byte>(counts + (4 * blocks), 4));
        if (total != r || last != r) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section has {total} bits set (popcount) and its last count says {last}, the collection has {r} documents: the file is damaged"));
        for (long b = 0; b < blocks; b++)
        {
            long stored = BinaryPrimitives.ReadUInt32LittleEndian(new ReadOnlySpan<byte>(counts + (4 * b), 4));
            if (stored != before[b]) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section says {stored} ones before block {b}, the blocks before it hold {before[b]} (the running count): the file is damaged"));
        }

        var view = new DocBitsView(payload, n, r);
        for (long k = 0; k < r; k++)
        {
            long start = docs.Start(k);
            if ((ulong)start > (ulong)(n + 1) || !view.IsStart(start)) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section has no bit at the start {start} of document {k} (the record table): the file is damaged"));
        }

    }

    private static InvalidDataException PastTheEnd(long n, long lastBit)
        => new(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section has a bit set past the last position {lastBit} of a text of {n} symbols: the file is damaged"));

    /// <summary>The number of starts of the table at or before <paramref name="position"/> (a binary search: the starts do not decrease).</summary>
    private static long StartsAtOrBefore(DocMapReader docs, long r, long position)
    {
        long low = 0, high = r; // the answer is in [low, high]
        while (low < high)
        {
            long middle = low + ((high - low) >> 1);
            if (docs.Start(middle) <= position) low = middle + 1;
            else high = middle;
        }

        return low;
    }

    /// <summary>The bits past the last entry (<paramref name="usedBits"/> bits are entries) and the spare word that ends the payload are zero.</summary>
    private static void CheckPadding(byte* payload, long length, long usedBits, string name)
    {
        long usedBytes = (usedBits + 7) >> 3;
        int partial = (int)(usedBits & 7);
        if (partial != 0 && (payload[usedBytes - 1] >> partial) != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the bits past the last entry of the {name} section are not zero: the file is damaged"));
        long usedWords = (usedBits + 63) / 64;
        for (long at = usedBytes; at < 8 * usedWords; at++)
        {
            if (payload[at] != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the bits past the last entry of the {name} section are not zero: the file is damaged"));
        }

        if (new ReadOnlySpan<byte>(payload + (8 * usedWords), (int)(length - (8 * usedWords))).IndexOfAnyExcept((byte)0) >= 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the spare word that ends the {name} section is not zero: the file is damaged"));
    }
}
