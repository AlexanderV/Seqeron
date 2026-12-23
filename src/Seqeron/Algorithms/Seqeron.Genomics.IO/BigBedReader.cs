using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>A chromosome of a bigBed file's chromosome B+ tree: name, internal id and length.</summary>
public readonly record struct BigBedChromosome(string Name, uint Id, long Size);

/// <summary>
/// One stored bigBed item: the interval and, verbatim, the remaining tab-separated BED columns
/// (<see cref="Rest"/>, empty for BED3), which hold both the standard BED fields after chromEnd and any
/// custom (autoSql) fields.
/// </summary>
public readonly record struct BigBedItem(string Chrom, long Start, long End, string Rest)
{
    /// <summary>The columns after chromEnd (empty list for BED3).</summary>
    public IReadOnlyList<string> RestFields => Rest.Length == 0 && !HasEmptyName ? Array.Empty<string>() : Rest.Split('\t');

    /// <summary>
    /// True for a BED4 item with an empty name, whose <see cref="Rest"/> is empty like that of a BED3 item.
    /// </summary>
    public bool HasEmptyName { get; init; }
}

/// <summary>
/// Reader for bigBed files (Kent et al. 2010, Bioinformatics 26:2204; the layout of kent <c>bbiFile.h</c>,
/// <c>bPlusTree.c</c>, <c>cirTree.c</c>, <c>bigBed.c</c>): header, chromosome B+ tree, R-tree index, zlib data
/// blocks and the embedded autoSql definition, in either byte order. Region queries return what
/// <c>bigBedToBed -chrom -start -end</c> returns (kent <c>bigBedIntervalQuery</c>). The total summary, the zoom
/// levels, coverage summaries (<c>bigBedSummary</c>), the extra name indexes (<c>bigBedNamedItems</c>) and the
/// autoSql field names are read too.
/// </summary>
/// <remarks>Not thread-safe: all queries share one seekable stream. Malformed or truncated input raises
/// <see cref="InvalidDataException"/>.</remarks>
public sealed partial class BigBedReader : IDisposable
{
    private const uint BigBedSignature = 0x8789F2EB;
    private const uint ChromTreeSignature = 0x78CA8C91;
    private const uint IndexSignature = 0x2468ACE0;
    private const int MaxTreeDepth = 64;

    private readonly Stream _stream;
    private readonly bool _leaveOpen;
    private readonly bool _bigEndian;
    private readonly long _indexRootOffset;
    private readonly uint _uncompressBufSize;
    private readonly Dictionary<string, BigBedChromosome> _chromosomesByName = new(StringComparer.Ordinal);

    /// <summary>bbi format version (bedToBigBed writes 4).</summary>
    public int Version { get; }

    /// <summary>Number of columns of each item.</summary>
    public int FieldCount { get; }

    /// <summary>Number of leading columns that are standard BED fields (the <c>n</c> of BEDn+m).</summary>
    public int DefinedFieldCount { get; }

    /// <summary>Number of items stored in the file.</summary>
    public long ItemCount { get; }

    /// <summary>The embedded autoSql table definition, or null when the file has none.</summary>
    public string? AutoSql { get; }

    /// <summary>Chromosomes in B+ tree (ordinal name) order.</summary>
    public IReadOnlyList<BigBedChromosome> Chromosomes { get; }

    /// <summary>Opens a bigBed file.</summary>
    public static BigBedReader Open(string filePath)
    {
        var stream = new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.Read);
        try
        {
            return new BigBedReader(stream);
        }
        catch
        {
            stream.Dispose();
            throw;
        }
    }

    /// <summary>Reads a bigBed from a seekable stream whose first byte is the start of the file.</summary>
    public BigBedReader(Stream stream, bool leaveOpen = false)
    {
        ArgumentNullException.ThrowIfNull(stream);
        if (!stream.CanRead || !stream.CanSeek)
            throw new ArgumentException("A bigBed stream must be readable and seekable.", nameof(stream));
        _stream = stream;
        _leaveOpen = leaveOpen;

        var header = ReadAt(0, 64);
        if (BinaryPrimitives.ReadUInt32LittleEndian(header) == BigBedSignature)
            _bigEndian = false;
        else if (BinaryPrimitives.ReadUInt32BigEndian(header) == BigBedSignature)
            _bigEndian = true;
        else
            throw new InvalidDataException("Not a bigBed file (wrong magic number).");

        Version = U16(header, 4);
        long chromTreeOffset = Offset(header, 8);
        long dataOffset = Offset(header, 16);
        long indexOffset = Offset(header, 24);
        FieldCount = U16(header, 32);
        DefinedFieldCount = U16(header, 34);
        long autoSqlOffset = Offset(header, 36);
        _uncompressBufSize = U32(header, 52);

        ItemCount = Offset(ReadAt(dataOffset, 8), 0);
        AutoSql = autoSqlOffset == 0 ? null : ReadZeroTerminated(autoSqlOffset);

        var chromosomes = new List<BigBedChromosome>();
        ReadChromosomeTree(chromTreeOffset, chromosomes);
        Chromosomes = chromosomes;
        foreach (var chromosome in chromosomes)
            _chromosomesByName[chromosome.Name] = chromosome;

        var index = ReadAt(indexOffset, 48);
        if (U32(index, 0) != IndexSignature)
            throw new InvalidDataException("bigBed R-tree index has a wrong magic number.");
        _indexRootOffset = indexOffset + 48;

        ReadSummaryHeaders(header);
    }

    /// <summary>All items, chromosome by chromosome in <see cref="Chromosomes"/> order (as <c>bigBedToBed</c>).</summary>
    public IEnumerable<BigBedItem> ReadItems()
    {
        foreach (var chromosome in Chromosomes)
        {
            foreach (var item in QueryChromosome(chromosome, 0, uint.MaxValue))
                yield return item;
        }
    }

    /// <summary>
    /// Items overlapping the half-open region [<paramref name="start"/>, <paramref name="end"/>), including
    /// zero-length items touching either end, in file (start) order. An unknown chromosome gives no items; as
    /// kent does, a name starting with <c>chr</c> that is not found is retried without the prefix.
    /// </summary>
    public IEnumerable<BigBedItem> Query(string chrom, long start, long end)
    {
        ArgumentNullException.ThrowIfNull(chrom);
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        ArgumentOutOfRangeException.ThrowIfLessThan(end, start);

        if (!TryGetChromosome(chrom, out var chromosome))
            return Array.Empty<BigBedItem>();

        // bigBed coordinates are unsigned 32-bit.
        return QueryChromosome(chromosome, Clamp32(start), Clamp32(end));
    }

    // As kent: a name starting with "chr" that is not found is retried without the prefix.
    private bool TryGetChromosome(string chrom, out BigBedChromosome chromosome) =>
        _chromosomesByName.TryGetValue(chrom, out chromosome) ||
        (chrom.StartsWith("chr", StringComparison.Ordinal) && _chromosomesByName.TryGetValue(chrom[3..], out chromosome));

    private static uint Clamp32(long value) => (uint)Math.Min(value, uint.MaxValue);

    /// <summary><see cref="ReadItems"/> as BED records; see <see cref="ToBedRecord"/>.</summary>
    public IEnumerable<BedParser.BedRecord> ReadRecords() => ReadItems().Select(ToBedRecord);

    /// <summary><see cref="Query"/> as BED records; see <see cref="ToBedRecord"/>.</summary>
    public IEnumerable<BedParser.BedRecord> QueryRecords(string chrom, long start, long end) =>
        Query(chrom, start, end).Select(ToBedRecord);

    /// <summary>
    /// The item's standard BED fields (the first <see cref="DefinedFieldCount"/> columns, at most BED9 or BED12) as
    /// a record, read by the <see cref="BedParser"/> field rules; custom columns stay in <see cref="BigBedItem.Rest"/>.
    /// </summary>
    /// <exception cref="InvalidDataException">The stored columns break a BED rule.</exception>
    public BedParser.BedRecord ToBedRecord(BigBedItem item)
    {
        var rest = item.RestFields;
        var fields = new string[3 + rest.Count];
        fields[0] = item.Chrom;
        fields[1] = item.Start.ToString(System.Globalization.CultureInfo.InvariantCulture);
        fields[2] = item.End.ToString(System.Globalization.CultureInfo.InvariantCulture);
        for (int i = 0; i < rest.Count; i++)
            fields[3 + i] = rest[i];

        // BED10 and BED11 are prohibited layouts: their 10th/11th columns are treated as custom.
        int bedFields = DefinedFieldCount >= 12 ? 12 : Math.Clamp(DefinedFieldCount, 3, 9);
        // Blocks may overlap by one base: bedToBigBed -allow1bpOverlap stores such items, and the file does not say so.
        return BedParser.ParseFields(fields, (BedParser.BedFormat)bedFields, BedParser.BedScoreRule.Lenient,
                allowOneBaseOverlap: true)
            ?? throw new InvalidDataException(
                $"bigBed item {item.Chrom}:{item.Start}-{item.End} is not a valid BED{bedFields} record.");
    }

    public void Dispose()
    {
        if (!_leaveOpen)
            _stream.Dispose();
    }

    // ── Data ──────────────────────────────────────────────────────────────────────────────

    private BigBedItem Item(string chrom, long start, long end, string rest) =>
        new(chrom, start, end, rest) { HasEmptyName = FieldCount == 4 && rest.Length == 0 };

    private IEnumerable<BigBedItem> QueryChromosome(BigBedChromosome chromosome, uint start, uint end)
    {
        // As kent: search the index with the region padded by one base so zero-length items at the ends are found.
        uint paddedStart = start > 0 ? start - 1 : start;
        uint paddedEnd = end < uint.MaxValue ? end + 1 : end;

        var blocks = new List<(long Offset, long Size)>();
        FindBlocks(_indexRootOffset, chromosome.Id, paddedStart, paddedEnd, blocks, new HashSet<long>(), 0);

        foreach (var (offset, size) in blocks)
        {
            foreach (var (id, itemStart, itemEnd, rest) in BlockItems(ReadBlock(offset, size)))
            {
                if (id == chromosome.Id &&
                    ((itemStart < end && itemEnd > start) ||
                     (itemStart == itemEnd && (itemStart == end || itemEnd == start))))
                {
                    yield return Item(chromosome.Name, itemStart, itemEnd, rest);
                }
            }
        }
    }

    private IEnumerable<(uint ChromId, uint Start, uint End, string Columns)> BlockItems(byte[] data)
    {
        int position = 0;
        while (position < data.Length)
        {
            if (data.Length - position < 13)
                throw new InvalidDataException("Truncated bigBed data block.");
            uint id = U32(data, position);
            uint itemStart = U32(data, position + 4);
            uint itemEnd = U32(data, position + 8);
            position += 12;
            int terminator = Array.IndexOf(data, (byte)0, position);
            if (terminator < 0)
                throw new InvalidDataException("Unterminated item in a bigBed data block.");

            yield return (id, itemStart, itemEnd, BigBedText.GetString(data.AsSpan(position, terminator - position)));
            position = terminator + 1;
        }
    }

    private byte[] ReadBlock(long offset, long size)
    {
        var raw = ReadAt(offset, size);
        if (_uncompressBufSize == 0)
            return raw;

        using var zlib = new ZLibStream(new MemoryStream(raw), CompressionMode.Decompress);
        using var output = new MemoryStream();
        var chunk = new byte[8192];
        int read;
        while ((read = zlib.Read(chunk, 0, chunk.Length)) > 0)
        {
            if (output.Length + read > _uncompressBufSize)
                throw new InvalidDataException("A bigBed data block is larger than the header's uncompressBufSize.");
            output.Write(chunk, 0, read);
        }

        // ZLibStream returns a truncated stream as if it were whole, so the trailer is required (RFC 1950 §2.2).
        var content = output.ToArray();
        if (raw.Length < 6 || BinaryPrimitives.ReadUInt32BigEndian(raw.AsSpan(raw.Length - 4)) != Adler32(content))
            throw new InvalidDataException("A bigBed data block is truncated or corrupt (wrong Adler-32).");
        return content;
    }

    // RFC 1950 §8.2.
    private static uint Adler32(ReadOnlySpan<byte> data)
    {
        const uint modulus = 65521;
        uint a = 1, b = 0;
        while (!data.IsEmpty)
        {
            // 5552 bytes is the longest run without overflow of 32 bits (zlib adler32.c, NMAX).
            var run = data[..Math.Min(5552, data.Length)];
            foreach (byte value in run)
            {
                a += value;
                b += a;
            }
            a %= modulus;
            b %= modulus;
            data = data[run.Length..];
        }

        return b << 16 | a;
    }

    // ── Indexes ───────────────────────────────────────────────────────────────────────────

    // Root node of the R-tree whose 48-byte header starts at indexOffset.
    private long IndexRoot(long indexOffset)
    {
        if (U32(ReadAt(indexOffset, 48), 0) != IndexSignature)
            throw new InvalidDataException("bigBed R-tree index has a wrong magic number.");
        return indexOffset + 48;
    }

    private void FindBlocks(
        long nodeOffset, uint chromId, uint start, uint end, List<(long Offset, long Size)> blocks,
        HashSet<long> visited, int depth)
    {
        if (depth > MaxTreeDepth)
            throw new InvalidDataException("bigBed R-tree is too deep (corrupt index).");
        // A tree has one path to each node; a node met twice (cycle or shared child) would be read again and again.
        if (!visited.Add(nodeOffset))
            throw new InvalidDataException("bigBed R-tree refers to a node twice (corrupt index).");

        var nodeHeader = ReadAt(nodeOffset, 4);
        bool isLeaf = nodeHeader[0] != 0;
        int count = U16(nodeHeader, 2);
        int slot = isLeaf ? 32 : 24;
        var node = ReadAt(nodeOffset + 4, (long)count * slot);

        for (int i = 0; i < count; i++)
        {
            int p = i * slot;
            uint startChrom = U32(node, p), startBase = U32(node, p + 4);
            uint endChrom = U32(node, p + 8), endBase = U32(node, p + 12);

            // kent cirTreeOverlaps: (chrom, start) before the slot's end and (chrom, end) after its start.
            bool overlaps = (chromId, start).CompareTo((endChrom, endBase)) < 0 &&
                            (chromId, end).CompareTo((startChrom, startBase)) > 0;
            if (!overlaps)
                continue;

            if (isLeaf)
                blocks.Add((Offset(node, p + 16), Offset(node, p + 24)));
            else
                FindBlocks(Offset(node, p + 16), chromId, start, end, blocks, visited, depth + 1);
        }
    }

    private void ReadChromosomeTree(long treeOffset, List<BigBedChromosome> chromosomes)
    {
        var header = ReadAt(treeOffset, 32);
        if (U32(header, 0) != ChromTreeSignature)
            throw new InvalidDataException("bigBed chromosome tree has a wrong magic number.");
        uint keySize = U32(header, 8);
        uint valueSize = U32(header, 12);
        if (keySize == 0 || keySize > ushort.MaxValue || valueSize != 8)
            throw new InvalidDataException("Unsupported bigBed chromosome tree key/value size.");

        ReadChromosomeNode(treeOffset + 32, (int)keySize, chromosomes, new HashSet<long>(), 0);
    }

    private void ReadChromosomeNode(
        long nodeOffset, int keySize, List<BigBedChromosome> chromosomes, HashSet<long> visited, int depth)
    {
        if (depth > MaxTreeDepth)
            throw new InvalidDataException("bigBed chromosome tree is too deep (corrupt index).");
        if (!visited.Add(nodeOffset))
            throw new InvalidDataException("bigBed chromosome tree refers to a node twice (corrupt index).");

        var nodeHeader = ReadAt(nodeOffset, 4);
        bool isLeaf = nodeHeader[0] != 0;
        int count = U16(nodeHeader, 2);
        // Leaf slot: key + (chromId, chromSize); inner slot: key + child offset. Both are keySize + 8.
        int slot = keySize + 8;
        var node = ReadAt(nodeOffset + 4, (long)count * slot);

        for (int i = 0; i < count; i++)
        {
            int p = i * slot;
            if (isLeaf)
            {
                int length = Array.IndexOf(node, (byte)0, p, keySize) is var zero and >= 0 ? zero - p : keySize;
                chromosomes.Add(new BigBedChromosome(
                    BigBedText.GetString(node.AsSpan(p, length)), U32(node, p + keySize), U32(node, p + keySize + 4)));
            }
            else
            {
                ReadChromosomeNode(Offset(node, p + keySize), keySize, chromosomes, visited, depth + 1);
            }
        }
    }

    // ── Primitives ────────────────────────────────────────────────────────────────────────

    private byte[] ReadAt(long offset, long count)
    {
        if (offset < 0 || count < 0 || count > Array.MaxLength || offset > _stream.Length - count)
            throw new InvalidDataException("Truncated or corrupt bigBed file (read past the end).");
        var buffer = new byte[count];
        _stream.Position = offset;
        _stream.ReadExactly(buffer);
        return buffer;
    }

    private string ReadZeroTerminated(long offset)
    {
        if (offset < 0 || offset >= _stream.Length)
            throw new InvalidDataException("Truncated or corrupt bigBed file (read past the end).");
        _stream.Position = offset;
        var bytes = new MemoryStream();
        int b;
        while ((b = _stream.ReadByte()) > 0)
            bytes.WriteByte((byte)b);
        if (b < 0)
            throw new InvalidDataException("Unterminated autoSql text in a bigBed file.");
        return BigBedText.GetString(bytes.ToArray());
    }

    private ushort U16(byte[] data, int at) => _bigEndian
        ? BinaryPrimitives.ReadUInt16BigEndian(data.AsSpan(at))
        : BinaryPrimitives.ReadUInt16LittleEndian(data.AsSpan(at));

    private uint U32(byte[] data, int at) => _bigEndian
        ? BinaryPrimitives.ReadUInt32BigEndian(data.AsSpan(at))
        : BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(at));

    /// <summary>An unsigned 64-bit file offset or count.</summary>
    private long Offset(byte[] data, int at)
    {
        ulong value = _bigEndian
            ? BinaryPrimitives.ReadUInt64BigEndian(data.AsSpan(at))
            : BinaryPrimitives.ReadUInt64LittleEndian(data.AsSpan(at));
        return value <= long.MaxValue
            ? (long)value
            : throw new InvalidDataException("Corrupt bigBed file (offset out of range).");
    }
}
