using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>Column layout stored in a tabix index (or in the auxiliary block of a CSI index of a text file).</summary>
/// <param name="Preset">0 generic, 1 SAM, 2 VCF; bit 0x10000: coordinates are 0-based half-open (BED).</param>
/// <param name="SequenceColumn">1-based column of the sequence name.</param>
/// <param name="BeginColumn">1-based column of the start.</param>
/// <param name="EndColumn">1-based column of the end (0 when the format has none).</param>
/// <param name="MetaChar">Lines starting with this character are header/comment lines.</param>
/// <param name="SkipLines">Number of leading lines that are not data.</param>
public readonly record struct TabixConfig(
    int Preset, int SequenceColumn, int BeginColumn, int EndColumn, char MetaChar, int SkipLines)
{
    /// <summary>True for BED-like 0-based half-open coordinates.</summary>
    public bool IsZeroBased => (Preset & 0x10000) != 0;

    /// <summary>The <c>tabix -p vcf</c> layout.</summary>
    public static TabixConfig Vcf { get; } = new(2, 1, 2, 0, '#', 0);

    /// <summary>The <c>tabix -p bed</c> layout (0-based half-open).</summary>
    public static TabixConfig Bed { get; } = new(0x10000, 1, 2, 3, '#', 0);

    /// <summary>The <c>tabix -p gff</c> layout.</summary>
    public static TabixConfig Gff { get; } = new(0, 1, 4, 5, '#', 0);

    /// <summary>The <c>tabix -p sam</c> layout.</summary>
    public static TabixConfig Sam { get; } = new(1, 3, 4, 0, '@', 0);
}

/// <summary>
/// A tabix (<c>.tbi</c>) or coordinate-sorted (<c>.csi</c>) index (hts-specs <c>tabix.tex</c>, <c>CSIv1.tex</c>):
/// for each sequence a binning index of chunks of virtual file offsets, with a linear index (tabix) or per-bin
/// minimal offsets (CSI).
/// </summary>
public sealed class TabixIndex
{
    private const long MaxEntries = 1 << 28;

    private sealed record Bin(ulong LowestOffset, (ulong Begin, ulong End)[] Chunks);
    private sealed record Sequence(Dictionary<uint, Bin> Bins, ulong[] Linear);

    private readonly Sequence[] _sequences;
    private readonly Dictionary<string, int> _ids = new(StringComparer.Ordinal);

    /// <summary>True for a CSI index, false for a tabix index.</summary>
    public bool IsCsi { get; }

    /// <summary>log2 of the smallest bin width (14 for tabix).</summary>
    public int MinShift { get; }

    /// <summary>Number of binning levels below the root (5 for tabix).</summary>
    public int Depth { get; }

    /// <summary>Column layout; null for a CSI index without it (BCF).</summary>
    public TabixConfig? Config { get; }

    /// <summary>Sequence names by index; empty for a BCF CSI index, whose numbers are the BCF contig indexes.</summary>
    public IReadOnlyList<string> SequenceNames { get; }

    /// <summary>Number of sequences in the index.</summary>
    public int SequenceCount => _sequences.Length;

    /// <summary>Reads a <c>.tbi</c> or <c>.csi</c> file (BGZF-compressed or not).</summary>
    public static TabixIndex Load(string filePath)
    {
        using var file = File.OpenRead(filePath);
        return Load(file);
    }

    /// <summary>Reads an index from a stream positioned at its start.</summary>
    public static TabixIndex Load(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        var raw = new MemoryStream();
        stream.CopyTo(raw);
        var bytes = raw.ToArray();
        if (bytes.Length > 2 && bytes[0] == 0x1f && bytes[1] == 0x8b)
        {
            var inflated = new MemoryStream();
            using (var gzip = new GZipStream(new MemoryStream(bytes), CompressionMode.Decompress))
                gzip.CopyTo(inflated);
            bytes = inflated.ToArray();
        }

        return new TabixIndex(bytes);
    }

    private TabixIndex(byte[] data)
    {
        int offset = 0;
        var magic = Take(data, ref offset, 4);
        IsCsi = magic.SequenceEqual("CSI\u0001"u8);
        if (!IsCsi && !magic.SequenceEqual("TBI\u0001"u8))
            throw new InvalidDataException("Not a tabix or CSI index (wrong magic).");

        var names = new List<string>();
        int sequenceCount;
        if (IsCsi)
        {
            MinShift = Int(data, ref offset);
            Depth = Int(data, ref offset);
            if (MinShift < 1 || Depth < 0 || Depth > 10 || MinShift + 3L * Depth > 62)
                throw new InvalidDataException("CSI min_shift/depth out of range.");
            var aux = Take(data, ref offset, Count(Int(data, ref offset)));
            if (aux.Length >= 28)
            {
                int auxOffset = 0;
                Config = ReadConfig(aux, ref auxOffset, names);
            }

            sequenceCount = Count(Int(data, ref offset));
        }
        else
        {
            MinShift = 14;
            Depth = 5;
            sequenceCount = Count(Int(data, ref offset));
            Config = ReadConfig(data, ref offset, names);
        }

        if (sequenceCount > (data.Length - offset) / 4)
            throw new InvalidDataException("Truncated index.");

        // The metadata pseudo-bin holds counts, not chunks of records.
        uint pseudoBin = (uint)(((1L << (3 * (Depth + 1))) - 1) / 7 + 1);
        _sequences = new Sequence[sequenceCount];
        for (int i = 0; i < sequenceCount; i++)
        {
            int binCount = Count(Int(data, ref offset));
            var bins = new Dictionary<uint, Bin>();
            for (int b = 0; b < binCount; b++)
            {
                uint number = (uint)Int(data, ref offset);
                ulong lowest = IsCsi ? Long(data, ref offset) : 0;
                int chunkCount = Count(Int(data, ref offset));
                if (chunkCount > (data.Length - offset) / 16)
                    throw new InvalidDataException("Truncated index.");
                var chunks = new (ulong, ulong)[chunkCount];
                for (int c = 0; c < chunkCount; c++)
                    chunks[c] = (Long(data, ref offset), Long(data, ref offset));
                if (number != pseudoBin)
                    bins[number] = new Bin(lowest, chunks);
            }

            ulong[] linear = [];
            if (!IsCsi)
            {
                int intervals = Count(Int(data, ref offset));
                if (intervals > (data.Length - offset) / 8)
                    throw new InvalidDataException("Truncated index.");
                linear = new ulong[intervals];
                for (int k = 0; k < intervals; k++)
                    linear[k] = Long(data, ref offset);
            }

            _sequences[i] = new Sequence(bins, linear);
        }

        SequenceNames = names;
        for (int i = 0; i < names.Count; i++)
            _ids.TryAdd(names[i], i);
    }

    /// <summary>Index of a sequence name, or -1. A BCF CSI index has no names.</summary>
    public int GetSequenceId(string name) => _ids.TryGetValue(name, out var id) ? id : -1;

    /// <summary>
    /// The chunks [begin, end) of virtual file offsets that can hold records of a sequence overlapping the
    /// 0-based half-open interval [<paramref name="start"/>, <paramref name="end"/>), sorted and merged.
    /// </summary>
    public IReadOnlyList<(long Begin, long End)> GetChunks(int sequenceId, long start, long end)
    {
        long limit = 1L << (MinShift + 3 * Depth);
        start = Math.Max(start, 0);
        end = Math.Min(end, limit);
        if (sequenceId < 0 || sequenceId >= _sequences.Length || start >= end)
            return [];

        var sequence = _sequences[sequenceId];
        ulong lowest = LowestOffset(sequence, start);

        var chunks = new List<(long Begin, long End)>();
        foreach (var (number, bin) in sequence.Bins)
        {
            // Level l starts at bin (8^l - 1)/7 and its bins are 2^(MinShift + 3 (Depth - l)) wide.
            long first = 0;
            int level = 0;
            while (level < Depth && number >= first + (1L << (3 * level)))
                first += 1L << (3 * level++);
            int shift = MinShift + 3 * (Depth - level);
            long index = number - first;
            if (index >= 1L << (3 * level) || index > (end - 1) >> shift || index < start >> shift)
                continue;

            foreach (var (begin, chunkEnd) in bin.Chunks)
            {
                if (chunkEnd > lowest)
                    chunks.Add(((long)Math.Max(begin, lowest), (long)chunkEnd));
            }
        }

        chunks.Sort();
        var merged = new List<(long Begin, long End)>(chunks.Count);
        foreach (var chunk in chunks)
        {
            if (merged.Count > 0 && chunk.Begin <= merged[^1].End)
                merged[^1] = (merged[^1].Begin, Math.Max(merged[^1].End, chunk.End));
            else
                merged.Add(chunk);
        }

        return merged;
    }

    // A virtual offset before which no record overlaps [start, ...).
    private ulong LowestOffset(Sequence sequence, long start)
    {
        if (!IsCsi)
        {
            return sequence.Linear.Length == 0
                ? 0
                : sequence.Linear[Math.Min(start >> MinShift, sequence.Linear.Length - 1)];
        }

        // loffset of the smallest existing bin that contains start.
        long number = ((1L << (3 * Depth)) - 1) / 7 + (start >> MinShift);
        while (true)
        {
            if (sequence.Bins.TryGetValue((uint)number, out var bin))
                return bin.LowestOffset;
            if (number == 0)
                return 0;
            number = (number - 1) >> 3;
        }
    }

    private static TabixConfig ReadConfig(ReadOnlySpan<byte> data, ref int offset, List<string> names)
    {
        int preset = Int(data, ref offset);
        int sequence = Int(data, ref offset);
        int begin = Int(data, ref offset);
        int end = Int(data, ref offset);
        int meta = Int(data, ref offset);
        int skip = Int(data, ref offset);
        var block = Take(data, ref offset, Count(Int(data, ref offset)));
        while (block.Length > 0)
        {
            int nul = block.IndexOf((byte)0);
            names.Add(Encoding.UTF8.GetString(nul < 0 ? block : block[..nul]));
            block = nul < 0 ? default : block[(nul + 1)..];
        }

        return new TabixConfig(preset, sequence, begin, end, (char)meta, skip);
    }

    private static ReadOnlySpan<byte> Take(ReadOnlySpan<byte> data, ref int offset, int count)
    {
        if (count > data.Length - offset)
            throw new InvalidDataException("Truncated index.");
        var slice = data.Slice(offset, count);
        offset += count;
        return slice;
    }

    private static int Count(int value) =>
        value is >= 0 and <= (int)MaxEntries ? value : throw new InvalidDataException("Invalid count in index.");

    private static int Int(ReadOnlySpan<byte> data, ref int offset) =>
        BinaryPrimitives.ReadInt32LittleEndian(Take(data, ref offset, 4));

    private static ulong Long(ReadOnlySpan<byte> data, ref int offset) =>
        BinaryPrimitives.ReadUInt64LittleEndian(Take(data, ref offset, 8));
}
