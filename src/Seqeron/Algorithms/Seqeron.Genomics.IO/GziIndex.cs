using System.Buffers.Binary;

namespace Seqeron.Genomics.IO;

/// <summary>Offsets of one BGZF block: its start in the compressed file and the position of its first byte in the data.</summary>
/// <param name="CompressedOffset">Byte offset of the block in the BGZF file.</param>
/// <param name="UncompressedOffset">Byte offset of the block's first byte in the uncompressed data.</param>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public readonly record struct GziEntry(long CompressedOffset, long UncompressedOffset);

/// <summary>
/// The <c>.gzi</c> index of a BGZF file (htslib <c>bgzf.c</c>), which maps a position in the uncompressed data to the
/// block that holds it. File format: the number of entries, then the compressed and the uncompressed offset of each, all
/// unsigned 64-bit little-endian. The first block, at (0, 0), is implied; empty blocks are not listed.
/// </summary>
/// <remarks>
/// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
/// <para>Source: <see href="https://raw.githubusercontent.com/samtools/htslib/1.19/bgzf.c">htslib bgzf.c</see>
/// (<c>bgzf_index_dump_hfile</c>, <c>bgzf_index_load_hfile</c>, <c>bgzf_useek</c>, <c>bgzf_read_block</c>).</para>
/// </remarks>
public sealed class GziIndex
{
    private const int WordSize = sizeof(ulong);

    // A BGZF virtual offset keeps the compressed offset in 48 bits.
    private const long MaxCompressedOffset = (1L << 48) - 1;

    private readonly GziEntry[] _entries;

    /// <summary>Creates an index from its entries, in file order and without the implied first block.</summary>
    /// <param name="entries">Block offsets; the uncompressed offsets must not decrease.</param>
    /// <exception cref="ArgumentNullException"><paramref name="entries"/> is null.</exception>
    /// <exception cref="ArgumentException">An offset is negative, too large or out of order.</exception>
    public GziIndex(IEnumerable<GziEntry> entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        _entries = entries.ToArray();
        long previous = 0;
        foreach (GziEntry entry in _entries)
        {
            if (entry.CompressedOffset is < 0 or > MaxCompressedOffset || entry.UncompressedOffset < previous)
                throw new ArgumentException("The .gzi offsets are negative, too large or out of order.", nameof(entries));
            previous = entry.UncompressedOffset;
        }
    }

    /// <summary>The listed blocks, in file order.</summary>
    public IReadOnlyList<GziEntry> Entries => _entries;

    /// <summary>
    /// Builds the index by reading every block of a BGZF file, as <c>bgzip -r</c>. Offsets count from the current
    /// position of <paramref name="bgzf"/>, which is read to the end and not disposed.
    /// </summary>
    /// <param name="bgzf">BGZF bytes.</param>
    /// <returns>The index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="bgzf"/> is null.</exception>
    /// <exception cref="InvalidDataException">The input is not BGZF, or a block is truncated or corrupt.</exception>
    public static GziIndex Build(Stream bgzf)
    {
        ArgumentNullException.ThrowIfNull(bgzf);
        using var reader = new BgzfReader(bgzf, leaveOpen: true) { AllowMissingEofMarker = true };
        var entries = new List<GziEntry>();
        long uncompressed = 0;
        while (reader.TryReadBlock(out long compressed, out int length))
        {
            if (length == 0)
                continue;
            if (uncompressed > 0)
                entries.Add(new GziEntry(compressed, uncompressed));
            uncompressed += length;
        }

        return new GziIndex(entries);
    }

    /// <summary>Reads a <c>.gzi</c> file from the current position of <paramref name="gzi"/>.</summary>
    /// <param name="gzi">The <c>.gzi</c> bytes.</param>
    /// <returns>The index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="gzi"/> is null.</exception>
    /// <exception cref="InvalidDataException">The data is shorter than its entry count or the offsets are impossible.</exception>
    public static GziIndex Read(Stream gzi)
    {
        ArgumentNullException.ThrowIfNull(gzi);
        ulong count = ReadWord(gzi);
        var entries = new List<GziEntry>();
        for (ulong i = 0; i < count; i++)
        {
            ulong compressed = ReadWord(gzi);
            ulong uncompressed = ReadWord(gzi);
            if (compressed > MaxCompressedOffset || uncompressed > long.MaxValue)
                throw new InvalidDataException("A .gzi offset is out of range.");
            entries.Add(new GziEntry((long)compressed, (long)uncompressed));
        }

        try
        {
            return new GziIndex(entries);
        }
        catch (ArgumentException e)
        {
            throw new InvalidDataException(e.Message, e);
        }
    }

    /// <summary>Writes the index in the <c>.gzi</c> format of htslib.</summary>
    /// <param name="gzi">Destination.</param>
    /// <exception cref="ArgumentNullException"><paramref name="gzi"/> is null.</exception>
    public void Write(Stream gzi)
    {
        ArgumentNullException.ThrowIfNull(gzi);
        Span<byte> word = stackalloc byte[WordSize];
        BinaryPrimitives.WriteUInt64LittleEndian(word, (ulong)_entries.Length);
        gzi.Write(word);
        foreach (GziEntry entry in _entries)
        {
            BinaryPrimitives.WriteUInt64LittleEndian(word, (ulong)entry.CompressedOffset);
            gzi.Write(word);
            BinaryPrimitives.WriteUInt64LittleEndian(word, (ulong)entry.UncompressedOffset);
            gzi.Write(word);
        }
    }

    /// <summary>
    /// The last listed block that starts at or before <paramref name="uncompressedOffset"/> (the binary search of
    /// <c>bgzf_useek</c>); the implied first block when none does.
    /// </summary>
    internal GziEntry Locate(long uncompressedOffset)
    {
        int low = 0;
        int high = _entries.Length - 1;
        while (low <= high)
        {
            int middle = low + (high - low) / 2;
            if (_entries[middle].UncompressedOffset <= uncompressedOffset)
                low = middle + 1;
            else
                high = middle - 1;
        }

        return high < 0 ? default : _entries[high];
    }

    private static ulong ReadWord(Stream stream)
    {
        Span<byte> word = stackalloc byte[WordSize];
        if (stream.ReadAtLeast(word, WordSize, throwOnEndOfStream: false) < WordSize)
            throw new InvalidDataException("Truncated .gzi index.");
        return BinaryPrimitives.ReadUInt64LittleEndian(word);
    }
}
