using System.Buffers.Binary;
using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>Options of <see cref="BigBedWriter"/>; the defaults are those of <c>bedToBigBed</c>.</summary>
public sealed record BigBedWriteOptions
{
    /// <summary>
    /// The autoSql (<c>.as</c>) text describing every column (<c>-as</c>); it is stored verbatim. Without it the
    /// standard BED definition of the column count is stored.
    /// </summary>
    public string? AutoSql { get; init; }

    /// <summary>
    /// The number of leading standard BED columns (the <c>n</c> of <c>-type=bedN+m</c>), 3 to 15; by default
    /// min(columns, 15). Required with <see cref="AutoSql"/>, as <c>-type</c> is with <c>-as</c>.
    /// </summary>
    public int? DefinedFieldCount { get; init; }

    /// <summary>zlib-compress the data and zoom blocks (false = <c>-unc</c>).</summary>
    public bool Compress { get; init; } = true;

    /// <summary>Children per node of the B+ tree and R-tree (<c>-blockSize</c>).</summary>
    public int BlockSize { get; init; } = 256;

    /// <summary>Items per data block (<c>-itemsPerSlot</c>).</summary>
    public int ItemsPerSlot { get; init; } = 512;

    /// <summary>String columns to build a name index for (<c>-extraIndex</c>).</summary>
    public IReadOnlyList<string> ExtraIndexFields { get; init; } = Array.Empty<string>();
}

/// <summary>
/// Writer for bigBed files (version 4), a port of kent <c>bedToBigBed</c>: header, autoSql, total summary,
/// chromosome B+ tree, data blocks, R-tree index, coverage-depth zoom levels and extra name indexes. With
/// <see cref="BigBedWriteOptions.Compress"/> false the file is byte-identical to <c>bedToBigBed -unc</c>, except
/// where kent loses data: BED15 expScores are stored whole (kent keeps only the first value), and no zoom level
/// above 2^32 bases is written (kent's <c>int</c> reduction wraps).
/// </summary>
/// <remarks>As <c>bedToBigBed</c>, the items of a chromosome must be contiguous and sorted by start, lie within
/// the chromosome size, and satisfy the BED rules of their standard columns and the autoSql types of the others.
/// Unless <see cref="BigBedWriteOptions.DefinedFieldCount"/> says otherwise, the first min(columns, 15) columns
/// are standard BED.</remarks>
public static class BigBedWriter
{
    private const uint BigBedSignature = 0x8789F2EB;
    private const uint ChromTreeSignature = 0x78CA8C91;
    private const uint IndexSignature = 0x2468ACE0;
    private const int MaxZoomLevels = 10;
    private const int ZoomIncrement = 4;
    private const int ZoomRecordSize = 32;
    private const int MaxChromNameBytes = 254;

    /// <summary>Writes <paramref name="items"/> to a bigBed file.</summary>
    /// <param name="filePath">Output file.</param>
    /// <param name="items">Items, grouped by chromosome and sorted by start within it.</param>
    /// <param name="chromosomeSizes">Length of every chromosome used (<c>chrom.sizes</c>).</param>
    /// <param name="options">See <see cref="BigBedWriteOptions"/>.</param>
    /// <exception cref="InvalidDataException">The items cannot be stored (see remarks of the class).</exception>
    public static void Write(string filePath, IEnumerable<BigBedItem> items,
        IReadOnlyDictionary<string, long> chromosomeSizes, BigBedWriteOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        var plan = new Plan(items, chromosomeSizes, options ?? new BigBedWriteOptions());
        using var stream = new FileStream(filePath, FileMode.Create, FileAccess.Write, FileShare.None);
        plan.Write(stream);
    }

    /// <summary>Writes a bigBed to a seekable stream positioned at its start.</summary>
    public static void Write(Stream output, IEnumerable<BigBedItem> items,
        IReadOnlyDictionary<string, long> chromosomeSizes, BigBedWriteOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(output);
        if (!output.CanWrite || !output.CanSeek || output.Position != 0)
            throw new ArgumentException("A bigBed stream must be writable, seekable and at position 0.", nameof(output));
        new Plan(items, chromosomeSizes, options ?? new BigBedWriteOptions()).Write(output);
    }

    /// <summary>
    /// The items of a BED file as <c>bedToBigBed</c> reads it: empty lines, comments and leading
    /// <c>track</c> / <c>browser</c> lines are skipped; columns are split at tabs (or, in a line without one, at
    /// white space); every line must have as many columns as the first. A BED4 line with an empty name is
    /// rejected: a <see cref="BigBedItem"/> cannot tell it from a BED3 item.
    /// </summary>
    public static IEnumerable<BigBedItem> ReadBedItems(string bedPath)
    {
        ArgumentNullException.ThrowIfNull(bedPath);
        return Items(bedPath);

        static IEnumerable<BigBedItem> Items(string path)
        {
            using var reader = new StreamReader(path);
            foreach (var item in ReadBedItems(reader))
                yield return item;
        }
    }

    /// <summary><see cref="ReadBedItems(string)"/> over BED text.</summary>
    public static IEnumerable<BigBedItem> ReadBedItems(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return Items(reader);

        static IEnumerable<BigBedItem> Items(TextReader text)
        {
            int number = 0, columns = 0;
            bool header = true;
            while (text.ReadLine() is { } line)
            {
                number++;
                var trimmed = line.TrimStart();
                if (trimmed.Length == 0 || trimmed[0] == '#')
                    continue;
                if (header && (IsDirective(trimmed, "track") || IsDirective(trimmed, "browser")))
                    continue;
                header = false;

                var fields = line.Contains('\t')
                    ? line.Split('\t')
                    : line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (fields.Length < 3
                    || !long.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out long start)
                    || !long.TryParse(fields[2], NumberStyles.None, CultureInfo.InvariantCulture, out long end))
                    throw new InvalidDataException($"Line {number} is not a BED line.");
                if (fields.Length == 4 && fields[3].Length == 0)
                    throw new InvalidDataException($"Line {number} has an empty name.");
                if (columns == 0)
                    columns = fields.Length;
                if (fields.Length != columns)
                    throw new InvalidDataException($"Line {number} has {fields.Length} columns, the first one {columns}.");
                yield return new BigBedItem(fields[0], start, end, string.Join('\t', fields.Skip(3)));
            }
        }

        static bool IsDirective(string line, string word) =>
            line.StartsWith(word, StringComparison.Ordinal)
            && (line.Length == word.Length || char.IsWhiteSpace(line[word.Length]));
    }

    /// <summary>Reads a <c>chrom.sizes</c> file (name and length per line).</summary>
    public static IReadOnlyDictionary<string, long> ReadChromosomeSizes(string filePath)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        using var reader = new StreamReader(filePath);
        return ReadChromosomeSizes(reader);
    }

    /// <summary><see cref="ReadChromosomeSizes(string)"/> over <c>chrom.sizes</c> text.</summary>
    public static IReadOnlyDictionary<string, long> ReadChromosomeSizes(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var sizes = new Dictionary<string, long>(StringComparer.Ordinal);
        while (reader.ReadLine() is { } line)
        {
            var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (fields.Length == 0 || fields[0][0] == '#')
                continue;
            if (fields.Length < 2 || !long.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out long size))
                throw new InvalidDataException($"Not a chrom.sizes line: {line}");
            sizes[fields[0]] = size;
        }

        return sizes;
    }

    // ------------------------------------------------------------------ input pass

    private sealed class Chromosome
    {
        public required string Name;
        public required byte[] NameBytes;
        public uint Id;
        public uint Size;
        public readonly List<(uint Start, uint End, string Tail, string[] Fields)> Items = [];
    }

    private readonly record struct Section(uint ChromId, uint Start, uint End, long Offset);

    private sealed class Summary
    {
        public uint ChromId, Start, End, ValidCount;
        public float Min, Max, Sum, SumSquares; // kent struct bbiSummary keeps these in single precision
        public long Offset;

        public Summary Copy() => (Summary)MemberwiseClone();

        public void Add(Summary other)
        {
            End = other.End;
            ValidCount += other.ValidCount;
            Min = Math.Min(Min, other.Min);
            Max = Math.Max(Max, other.Max);
            Sum += other.Sum;
            SumSquares += other.SumSquares;
        }
    }

    // The file-wide summary, in double precision (kent struct bbiSummaryElement).
    private sealed class TotalSummary
    {
        public ulong ValidCount;
        public double Min, Max, Sum, SumSquares;
    }

    private sealed class Plan
    {
        private readonly BigBedWriteOptions _options;
        private readonly List<Chromosome> _chromosomes = []; // in input order
        private readonly int _fieldCount;
        private readonly int _definedFieldCount;
        private readonly string _autoSql;
        private readonly int[] _indexColumns;
        private readonly long _itemCount;
        private readonly long _totalBases;

        public Plan(IEnumerable<BigBedItem> items, IReadOnlyDictionary<string, long> sizes, BigBedWriteOptions options)
        {
            ArgumentNullException.ThrowIfNull(items);
            ArgumentNullException.ThrowIfNull(sizes);
            _options = options;
            if (options.BlockSize is < 2 or > ushort.MaxValue)
                throw new ArgumentOutOfRangeException(nameof(options), "BlockSize must be between 2 and 65535.");
            if (options.ItemsPerSlot is < 1 or > 1 << 20)
                throw new ArgumentOutOfRangeException(nameof(options), "ItemsPerSlot must be between 1 and 1048576.");

            AutoSqlDefinition? definition = null;
            if (options.AutoSql != null)
            {
                if (options.AutoSql.Contains('\0'))
                    throw new ArgumentException("The autoSql text contains a NUL character.", nameof(options));
                definition = AutoSqlDefinition.Parse(options.AutoSql);
                if (definition.Columns.Count < 3)
                    throw new InvalidDataException("The autoSql definition needs at least chrom, chromStart and chromEnd.");
            }

            int fieldCount = definition?.Columns.Count ?? 0;
            var closed = new HashSet<string>(StringComparer.Ordinal);
            Chromosome? current = null;
            foreach (var item in items)
            {
                var rest = item.Rest ?? "";
                if (string.IsNullOrEmpty(item.Chrom))
                    throw new InvalidDataException("An item has no chromosome name.");
                if (fieldCount == 0)
                    fieldCount = rest.Length == 0 ? 3 : 4 + rest.AsSpan().Count('\t');

                if (current == null || current.Name != item.Chrom)
                {
                    if (current != null)
                        closed.Add(current.Name);
                    if (closed.Contains(item.Chrom))
                        throw new InvalidDataException(
                            $"The items of '{item.Chrom}' are not contiguous; sort by chromosome and start.");
                    current = NewChromosome(item.Chrom, sizes);
                    _chromosomes.Add(current);
                }

                if (item.Start < 0 || item.End < item.Start)
                    throw new InvalidDataException($"Invalid interval {item.Chrom}:{item.Start}-{item.End}.");
                if (item.End > current.Size)
                    throw new InvalidDataException(
                        $"End {item.End} is beyond the size {current.Size} of '{item.Chrom}'.");
                if (current.Items.Count > 0 && item.Start < current.Items[^1].Start)
                    throw new InvalidDataException($"'{item.Chrom}' is not sorted by start at {item.Start}.");

                bool restMatches = fieldCount == 3 ? rest.Length == 0 : rest.AsSpan().Count('\t') == fieldCount - 4;
                if (!restMatches || rest.AsSpan().IndexOfAny('\0', '\n', '\r') >= 0)
                    throw new InvalidDataException(
                        $"Item {item.Chrom}:{item.Start}-{item.End} does not have {fieldCount} columns.");

                string[] fields = fieldCount == 3 ? [] : rest.Split('\t');
                current.Items.Add(((uint)item.Start, (uint)item.End, rest, fields));
                _itemCount++;
                _totalBases += item.End - item.Start;
            }

            _fieldCount = fieldCount == 0 ? 3 : fieldCount;
            if (options.AutoSql != null && options.DefinedFieldCount == null)
                throw new ArgumentException(
                    "With autoSql, DefinedFieldCount (the number of standard BED columns) is required.", nameof(options));
            _definedFieldCount = options.DefinedFieldCount ?? Math.Min(_fieldCount, 15);
            if (_definedFieldCount < 3 || _definedFieldCount > Math.Min(_fieldCount, 15))
                throw new ArgumentException(
                    $"DefinedFieldCount {_definedFieldCount} does not fit {_fieldCount} columns.", nameof(options));
            if (_fieldCount > ushort.MaxValue)
                throw new InvalidDataException("Too many columns.");

            _autoSql = options.AutoSql ?? AutoSqlDefinition.BedText(_definedFieldCount, _fieldCount);
            definition ??= AutoSqlDefinition.Parse(_autoSql);
            CheckStandardColumns(definition);
            ValidateItems(definition);
            _indexColumns = options.ExtraIndexFields.Select(name => IndexColumn(definition, name)).ToArray();

            // Chromosome ids are the ranks of the names in byte order (the order of the B+ tree).
            var ranked = _chromosomes.OrderBy(c => c.NameBytes, ByteOrder.Instance).ToList();
            for (int i = 0; i < ranked.Count; i++)
                ranked[i].Id = (uint)i;
        }

        private static Chromosome NewChromosome(string name, IReadOnlyDictionary<string, long> sizes)
        {
            var bytes = Encoding.UTF8.GetBytes(name);
            if (bytes.Length > MaxChromNameBytes || name.Contains('\0'))
                throw new InvalidDataException($"Chromosome name '{name}' is too long (254 bytes at most).");
            if (!sizes.TryGetValue(name, out long size) || size == 0)
                throw new InvalidDataException($"'{name}' is not found in the chromosome sizes.");
            if (size < 0 || size > uint.MaxValue)
                throw new InvalidDataException($"The size {size} of '{name}' does not fit a bigBed.");
            return new Chromosome { Name = name, NameBytes = bytes, Size = (uint)size };
        }

        // kent asCompareObjAgainstStandardBed.
        private void CheckStandardColumns(AutoSqlDefinition definition)
        {
            var standard = AutoSqlDefinition.ForBed(_definedFieldCount, _definedFieldCount).Columns;
            for (int i = 0; i < _definedFieldCount; i++)
            {
                var (ours, theirs) = (definition.Columns[i], standard[i]);
                if ((ours.Name != theirs.Name && ours.Name != "reserved" && theirs.Name != "reserved")
                    || ours.Type != theirs.Type || ours.IsList != theirs.IsList || ours.FixedSize != theirs.FixedSize)
                    throw new InvalidDataException(
                        $"autoSql column {i + 1} ({ours.Type} {ours.Name}) is not the standard BED column " +
                        $"{theirs.Type} {theirs.Name}.");
            }
        }

        // The rules of kent loadAndValidateBed: standard columns by BedParser, the others by their autoSql types.
        private void ValidateItems(AutoSqlDefinition definition)
        {
            // BED10 and BED11 are prohibited record layouts: their 10th/11th columns are checked by type.
            int bedColumns = _definedFieldCount >= 12 ? 12 : Math.Min(_definedFieldCount, 9);
            var all = new string[_fieldCount];
            foreach (var chromosome in _chromosomes)
            {
                all[0] = chromosome.Name;
                foreach (var (start, end, _, fields) in chromosome.Items)
                {
                    all[1] = start.ToString(CultureInfo.InvariantCulture);
                    all[2] = end.ToString(CultureInfo.InvariantCulture);
                    fields.CopyTo(all, 3);
                    string? error = null;
                    if (bedColumns > 3 && Encoding.UTF8.GetByteCount(all[3]) > 255)
                        error = "the name is longer than 255 characters";
                    else if (BedParser.ParseFields(all, (BedParser.BedFormat)bedColumns, BedParser.BedScoreRule.Strict) == null)
                        error = $"not a valid BED{bedColumns} record";
                    else if (ExperimentColumnError(all) is { } experiments)
                        error = experiments;
                    else if (definition.Validate(all, _definedFieldCount >= 13 ? _definedFieldCount : bedColumns)
                             is [var first, ..])
                        error = first;
                    if (error != null)
                        throw new InvalidDataException($"Item {chromosome.Name}:{start}-{end}: {error}.");
                }
            }
        }

        // BED13-15 (kent loadAndValidateBed): expCount, then expIds and expScores with that many values.
        private string? ExperimentColumnError(string[] fields)
        {
            if (_definedFieldCount < 13)
                return null;
            if (!int.TryParse(fields[12], NumberStyles.None, CultureInfo.InvariantCulture, out int expected))
                return "expCount is not a number";
            for (int i = 13; i < _definedFieldCount; i++)
            {
                var values = fields[i].Length == 0 ? [] : fields[i].TrimEnd(',').Split(',');
                var style = i == 13 ? NumberStyles.AllowLeadingSign : NumberStyles.Float;
                if (values.Length != expected
                    || !values.All(v => double.TryParse(v, style, CultureInfo.InvariantCulture, out _)))
                    return $"column {i + 1} does not hold {expected} numbers";
            }

            return null;
        }

        private static int IndexColumn(AutoSqlDefinition definition, string name)
        {
            for (int i = 0; i < definition.Columns.Count; i++)
            {
                if (definition.Columns[i].Name != name)
                    continue;
                if (i < 3 || definition.Columns[i].Type != "string" || definition.Columns[i].IsList)
                    throw new InvalidDataException($"Only string columns can be indexed, not '{name}'.");
                return i;
            }

            throw new InvalidDataException($"The extra index field '{name}' is not a column of the definition.");
        }

        // -------------------------------------------------------------- output (kent bbFileCreate)

        public void Write(Stream stream)
        {
            var output = new Output(stream);
            output.Zeros(64 + MaxZoomLevels * 24);
            long autoSqlOffset = output.Position;
            output.Bytes(Encoding.UTF8.GetBytes(_autoSql));
            output.Zeros(1);
            long totalSummaryOffset = output.Position;
            output.Zeros(40);
            long extensionOffset = output.Position;
            output.Zeros(64);
            long indexListOffset = 0;
            if (_indexColumns.Length > 0)
            {
                indexListOffset = output.Position;
                output.Zeros(20 * _indexColumns.Length);
            }

            long chromTreeOffset = output.Position;
            WriteChromosomeTree(output);

            var scales = ZoomScales();
            var sizes = new long[scales.Count];
            long dataOffset = output.Position;
            output.U64((ulong)_itemCount);
            var sections = new List<Section>();
            var itemBlocks = new List<(long Offset, long Size)>(); // one per item, for the name indexes
            int maxBlock = WriteData(output, sections, itemBlocks, scales, sizes);

            long indexOffset = output.Position;
            WriteRTree(output, sections.Select(s => (s.ChromId, s.Start, s.End, s.Offset)).ToList(), _options.BlockSize, 1, indexOffset);

            var zooms = new List<(uint Reduction, long Data, long Index)>();
            var total = new TotalSummary();
            if (_itemCount > 0)
                WriteZoomLevels(output, indexOffset - dataOffset, scales, sizes, zooms, total);

            var indexOffsets = new long[_indexColumns.Length];
            for (int i = 0; i < _indexColumns.Length; i++)
            {
                indexOffsets[i] = output.Position;
                WriteNameIndex(output, _indexColumns[i], itemBlocks);
            }

            output.U32(BigBedSignature);
            long end = output.Position;

            // Header.
            output.Seek(0);
            output.U32(BigBedSignature);
            output.U16(4);
            output.U16((ushort)zooms.Count);
            output.U64((ulong)chromTreeOffset);
            output.U64((ulong)dataOffset);
            output.U64((ulong)indexOffset);
            output.U16((ushort)_fieldCount);
            output.U16((ushort)_definedFieldCount);
            output.U64((ulong)autoSqlOffset);
            output.U64((ulong)totalSummaryOffset);
            output.U32(_options.Compress ? (uint)Math.Max(maxBlock, _options.ItemsPerSlot * ZoomRecordSize) : 0);
            output.U64((ulong)extensionOffset);
            foreach (var (reduction, data, index) in zooms)
            {
                output.U32(reduction);
                output.U32(0);
                output.U64((ulong)data);
                output.U64((ulong)index);
            }

            output.Seek(totalSummaryOffset);
            output.U64(total.ValidCount);
            output.F64(total.Min);
            output.F64(total.Max);
            output.F64(total.Sum);
            output.F64(total.SumSquares);

            output.Seek(extensionOffset);
            output.U16(64);
            output.U16((ushort)_indexColumns.Length);
            output.U64((ulong)indexListOffset);
            if (_indexColumns.Length > 0)
            {
                output.Seek(indexListOffset);
                for (int i = 0; i < _indexColumns.Length; i++)
                {
                    output.U16(0); // B+ tree
                    output.U16(1); // one field
                    output.U64((ulong)indexOffsets[i]);
                    output.U32(0);
                    output.U16((ushort)_indexColumns[i]);
                    output.U16(0);
                }
            }

            output.Seek(end);
            stream.Flush();
        }

        private void WriteChromosomeTree(Output output)
        {
            var sorted = _chromosomes.OrderBy(c => c.Id).ToList();
            int keySize = sorted.Count == 0 ? 0 : sorted.Max(c => c.NameBytes.Length);
            var values = sorted.Select(c =>
            {
                var value = new byte[8];
                BinaryPrimitives.WriteUInt32LittleEndian(value, c.Id);
                BinaryPrimitives.WriteUInt32LittleEndian(value.AsSpan(4), c.Size);
                return value;
            }).ToList();
            WriteBPlusTree(output, sorted.Select(c => c.NameBytes).ToList(), values,
                Math.Min(_options.BlockSize, sorted.Count), keySize, 8);
        }

        private void WriteNameIndex(Output output, int column, List<(long Offset, long Size)> itemBlocks)
        {
            var entries = new List<(byte[] Key, byte[] Value)>();
            int ordinal = 0;
            foreach (var chromosome in _chromosomes)
            {
                foreach (var item in chromosome.Items)
                {
                    var value = new byte[16];
                    BinaryPrimitives.WriteInt64LittleEndian(value, itemBlocks[ordinal].Offset);
                    BinaryPrimitives.WriteInt64LittleEndian(value.AsSpan(8), itemBlocks[ordinal].Size);
                    entries.Add((Encoding.UTF8.GetBytes(item.Fields[column - 3]), value));
                    ordinal++;
                }
            }

            var sorted = entries.OrderBy(e => e.Key, ByteOrder.Instance).ToList(); // stable
            int keySize = sorted.Count == 0 ? 0 : sorted.Max(e => e.Key.Length);
            WriteBPlusTree(output, sorted.Select(e => e.Key).ToList(), sorted.Select(e => e.Value).ToList(),
                _options.BlockSize, keySize, 16);
        }

        private List<int> ZoomScales()
        {
            // bbiCalcResScalesAndSizes
            double average = _itemCount > 0 ? (double)_totalBases / _itemCount : 0;
            int resolution = (int)Math.Min(average, int.MaxValue);
            resolution = Math.Max(resolution, 10);
            var scales = new List<int>();
            for (int i = 0; i < MaxZoomLevels; i++)
            {
                scales.Add(resolution);
                if (resolution > int.MaxValue / ZoomIncrement)
                    break;
                resolution *= ZoomIncrement;
            }

            return scales;
        }

        private int WriteData(Output output, List<Section> sections, List<(long Offset, long Size)> itemBlocks,
            List<int> scales, long[] sizes)
        {
            int maxBlock = 0;
            var block = new MemoryStream();
            Span<byte> numbers = stackalloc byte[12];
            var ends = new long[scales.Count];
            foreach (var chromosome in _chromosomes)
            {
                Array.Clear(ends);
                for (int first = 0; first < chromosome.Items.Count; first += _options.ItemsPerSlot)
                {
                    int count = Math.Min(_options.ItemsPerSlot, chromosome.Items.Count - first);
                    block.SetLength(0);
                    uint blockEnd = 0;
                    for (int i = first; i < first + count; i++)
                    {
                        var (start, end, rest, _) = chromosome.Items[i];
                        BinaryPrimitives.WriteUInt32LittleEndian(numbers, chromosome.Id);
                        BinaryPrimitives.WriteUInt32LittleEndian(numbers[4..], start);
                        BinaryPrimitives.WriteUInt32LittleEndian(numbers[8..], end);
                        block.Write(numbers);
                        block.Write(Encoding.UTF8.GetBytes(rest));
                        block.WriteByte(0);
                        blockEnd = Math.Max(blockEnd, end);

                        // Count the records each zoom resolution would need.
                        for (int r = 0; r < scales.Count; r++)
                        {
                            long resolutionEnd = ends[r];
                            if (start >= resolutionEnd && resolutionEnd < chromosome.Size)
                            {
                                sizes[r]++;
                                ends[r] = resolutionEnd = (long)start + scales[r];
                            }

                            while (end > resolutionEnd)
                            {
                                sizes[r]++;
                                ends[r] = resolutionEnd += scales[r];
                            }
                        }
                    }

                    maxBlock = Math.Max(maxBlock, checked((int)block.Length));
                    long offset = output.Position;
                    output.Block(block.GetBuffer().AsSpan(0, (int)block.Length), _options.Compress);
                    sections.Add(new Section(chromosome.Id, chromosome.Items[first].Start, blockEnd, offset));
                    for (int i = 0; i < count; i++)
                        itemBlocks.Add((offset, output.Position - offset));
                }
            }

            return maxBlock;
        }

        private void WriteZoomLevels(Output output, long dataSize, List<int> scales, long[] sizes,
            List<(uint Reduction, long Data, long Index)> zooms, TotalSummary total)
        {
            long reduction = 0, initialCount = 0;
            for (int i = 0; i < scales.Count; i++)
            {
                long size = sizes[i] * ZoomRecordSize;
                if (_options.Compress)
                    size /= 2;
                if (size <= dataSize / 2)
                {
                    reduction = scales[i];
                    initialCount = sizes[i];
                    break;
                }
            }

            if (reduction == 0)
            {
                reduction = scales[0];
                initialCount = sizes[0];
            }

            var (data, index, list) = WriteFirstZoom(output, reduction, total);
            zooms.Add(((uint)reduction, data, index));

            long previousCount = initialCount;
            long next = reduction * ZoomIncrement;
            // kent multiplies an int here and writes a wrapped value beyond 2^32; such levels are not written.
            while (zooms.Count < MaxZoomLevels && next <= uint.MaxValue)
            {
                if (list.Count >= previousCount)
                    break;
                previousCount = list.Count;
                long levelData = output.Position;
                long levelIndex = WriteSummaries(output, list);
                zooms.Add(((uint)next, levelData, levelIndex));
                next *= ZoomIncrement;
                list = Reduce(list, next);
            }
        }

        // bedWriteReducedOnceReturnReducedTwice: summarise the coverage depth.
        private (long Data, long Index, List<Summary> Twice) WriteFirstZoom(Output output, long reduction, TotalSummary total)
        {
            var records = new List<Summary>();
            var twice = new List<Summary>();
            long doubled = reduction * ZoomIncrement;
            bool first = true;

            void Emit(Summary sum)
            {
                records.Add(sum);
                var last = twice.Count > 0 ? twice[^1] : null;
                if (last == null || last.ChromId != sum.ChromId || last.Start + doubled < sum.End)
                    twice.Add(sum.Copy());
                else
                    last.Add(sum);
            }

            foreach (var chromosome in _chromosomes)
            {
                Summary? sum = null;
                foreach (var (rangeStart, end, depth) in Coverage(chromosome))
                {
                    double value = depth;
                    uint start = rangeStart;
                    uint size = end - start;
                    if (size == 0)
                        size = 1;

                    if (first)
                    {
                        total.Min = total.Max = value;
                        first = false;
                    }

                    total.ValidCount += size;
                    total.Min = Math.Min(total.Min, value);
                    total.Max = Math.Max(total.Max, value);
                    total.Sum += value * size;
                    total.SumSquares += value * value * size;

                    if (sum != null && sum.End <= start && sum.End < chromosome.Size)
                    {
                        Emit(sum);
                        sum = null;
                    }

                    sum ??= NewSummary(chromosome, start, value, reduction);
                    while (end > sum.End)
                    {
                        uint overlap = Math.Min(end, sum.End) - Math.Max(start, sum.Start);
                        Accumulate(sum, value, overlap);
                        Emit(sum);
                        size -= overlap;
                        start = sum.End;
                        sum = NewSummary(chromosome, start, value, reduction);
                    }

                    Accumulate(sum, value, size);
                }

                if (sum != null)
                    Emit(sum);
            }

            long data = output.Position;
            output.U32((uint)records.Count);
            var buffer = new byte[_options.ItemsPerSlot * ZoomRecordSize];
            for (int at = 0; at < records.Count; at += _options.ItemsPerSlot)
            {
                int count = Math.Min(_options.ItemsPerSlot, records.Count - at);
                long offset = output.Position;
                for (int i = 0; i < count; i++)
                {
                    records[at + i].Offset = offset;
                    Encode(records[at + i], buffer.AsSpan(i * ZoomRecordSize));
                }

                output.Block(buffer.AsSpan(0, count * ZoomRecordSize), _options.Compress);
            }

            long index = output.Position;
            WriteRTree(output, records.Select(Key).ToList(), _options.BlockSize, _options.ItemsPerSlot, index);
            return (data, index, twice);
        }

        // bbiWriteSummaryAndIndex: a further zoom level; returns the offset of its index.
        private long WriteSummaries(Output output, List<Summary> list)
        {
            output.U32((uint)list.Count);
            var buffer = new byte[_options.ItemsPerSlot * ZoomRecordSize];
            int slot = _options.Compress ? _options.ItemsPerSlot : 1;
            for (int at = 0; at < list.Count; at += slot)
            {
                int count = Math.Min(slot, list.Count - at);
                long offset = output.Position;
                for (int i = 0; i < count; i++)
                {
                    list[at + i].Offset = offset;
                    Encode(list[at + i], buffer.AsSpan(i * ZoomRecordSize));
                }

                output.Block(buffer.AsSpan(0, count * ZoomRecordSize), _options.Compress);
            }

            long index = output.Position;
            WriteRTree(output, list.Select(Key).ToList(), _options.BlockSize, _options.ItemsPerSlot, index);
            return index;
        }

        private static (uint ChromId, uint Start, uint End, long Offset) Key(Summary s) =>
            (s.ChromId, s.Start, s.End, s.Offset);

        private static Summary NewSummary(Chromosome chromosome, uint start, double value, long reduction) => new()
        {
            ChromId = chromosome.Id,
            Start = start,
            End = (uint)Math.Min(start + reduction, chromosome.Size),
            Min = (float)value,
            Max = (float)value
        };

        private static void Accumulate(Summary sum, double value, uint bases)
        {
            sum.ValidCount += bases;
            sum.Min = Math.Min(sum.Min, (float)value);
            sum.Max = Math.Max(sum.Max, (float)value);
            sum.Sum = (float)(sum.Sum + value * bases);
            sum.SumSquares = (float)(sum.SumSquares + value * value * bases);
        }

        // bbiSummarySimpleReduce
        private static List<Summary> Reduce(List<Summary> list, long reduction)
        {
            var reduced = new List<Summary>();
            foreach (var sum in list)
            {
                var last = reduced.Count > 0 ? reduced[^1] : null;
                if (last == null || last.ChromId != sum.ChromId || sum.End > last.Start + reduction)
                    reduced.Add(sum.Copy());
                else
                    last.Add(sum);
            }

            return reduced;
        }

        private static void Encode(Summary sum, Span<byte> record)
        {
            BinaryPrimitives.WriteUInt32LittleEndian(record, sum.ChromId);
            BinaryPrimitives.WriteUInt32LittleEndian(record[4..], sum.Start);
            BinaryPrimitives.WriteUInt32LittleEndian(record[8..], sum.End);
            BinaryPrimitives.WriteUInt32LittleEndian(record[12..], sum.ValidCount);
            BinaryPrimitives.WriteSingleLittleEndian(record[16..], sum.Min);
            BinaryPrimitives.WriteSingleLittleEndian(record[20..], sum.Max);
            BinaryPrimitives.WriteSingleLittleEndian(record[24..], sum.Sum);
            BinaryPrimitives.WriteSingleLittleEndian(record[28..], sum.SumSquares);
        }

        // kent rangeTreeAddToCoverageDepth: disjoint ranges with the number of items over them.
        private static List<(uint Start, uint End, int Depth)> Coverage(Chromosome chromosome)
        {
            var ranges = new List<(uint Start, uint End, int Depth)>();
            foreach (var (start, end, _, _) in chromosome.Items)
            {
                // Items come sorted by start: only the ranges ending after it can be affected.
                int low = 0, high = ranges.Count;
                while (low < high)
                {
                    int middle = (low + high) / 2;
                    if (ranges[middle].End > start)
                        high = middle;
                    else
                        low = middle + 1;
                }

                int i = low;
                uint covered = start;
                bool overlapped = false;
                while (i < ranges.Count && ranges[i].End > start && end > ranges[i].Start)
                {
                    overlapped = true;
                    var existing = ranges[i];
                    if (covered < existing.Start)
                    {
                        ranges.Insert(i++, (covered, existing.Start, 1));
                    }
                    else if (covered > existing.Start)
                    {
                        ranges.Insert(i++, (existing.Start, covered, existing.Depth));
                        existing.Start = covered;
                    }

                    if (existing.End > end) // a zero-length item inside a range also splits it
                    {
                        ranges.Insert(i + 1, (end, existing.End, existing.Depth));
                        existing.End = end;
                    }

                    existing.Depth++;
                    ranges[i++] = existing;
                    covered = existing.End;
                }

                if (!overlapped)
                {
                    // As kent's tree orders them, a zero-length range goes before an equal one.
                    while (start == end && i > 0 && ranges[i - 1].Start == start && ranges[i - 1].End == start)
                        i--;
                    ranges.Insert(i, (start, end, 1));
                }
                else if (covered < end)
                {
                    ranges.Insert(i, (covered, end, 1));
                }
            }

            return ranges;
        }

        // ------------------------------------------------------------------ indexes

        // kent bptFileBulkIndexToOpenFile.
        private static void WriteBPlusTree(Output output, List<byte[]> keys, List<byte[]> values, int blockSize,
            int keySize, int valueSize)
        {
            output.U32(ChromTreeSignature);
            output.U32((uint)blockSize);
            output.U32((uint)keySize);
            output.U32((uint)valueSize);
            output.U64((ulong)keys.Count);
            output.U64(0);

            int levels = 1;
            for (int n = keys.Count; n > blockSize; n = (n + blockSize - 1) / blockSize)
                levels++;

            var padded = new byte[keySize];
            void Key(byte[] key)
            {
                Array.Clear(padded);
                key.CopyTo(padded, 0);
                output.Bytes(padded);
            }

            long offset = output.Position;
            for (int level = levels - 1; level > 0; level--)
            {
                long perSlot = 1;
                for (int i = 0; i < level; i++)
                    perSlot *= blockSize;
                long perNode = perSlot * blockSize;
                long nodes = (keys.Count + perNode - 1) / perNode;
                long indexNode = 4 + (long)blockSize * (keySize + 8);
                long nextNode = level == 1 ? 4 + (long)blockSize * (keySize + valueSize) : indexNode;
                long child = offset + nodes * indexNode;
                for (long i = 0; i < keys.Count; i += perNode)
                {
                    int count = (int)Math.Min((keys.Count - i + perSlot - 1) / perSlot, blockSize);
                    output.U8(0);
                    output.U8(0);
                    output.U16((ushort)count);
                    long stop = Math.Min(i + perNode, keys.Count);
                    for (long j = i; j < stop; j += perSlot)
                    {
                        Key(keys[(int)j]);
                        output.U64((ulong)child);
                        child += nextNode;
                    }

                    output.Zeros((blockSize - count) * (keySize + 8));
                }

                offset = output.Position;
            }

            for (int i = 0; i < keys.Count; i += blockSize)
            {
                int count = Math.Min(blockSize, keys.Count - i);
                output.U8(1);
                output.U8(0);
                output.U16((ushort)count);
                for (int j = 0; j < count; j++)
                {
                    Key(keys[i + j]);
                    output.Bytes(values[i + j]);
                }

                output.Zeros((blockSize - count) * (keySize + valueSize));
            }
        }

        private sealed class Node
        {
            public uint StartChrom, StartBase, EndChrom, EndBase;
            public long StartOffset, EndOffset;
            public List<Node> Children = [];

            public void Include(uint startChrom, uint startBase, uint endChrom, uint endBase)
            {
                if (startChrom < StartChrom)
                    (StartChrom, StartBase) = (startChrom, startBase);
                else if (startChrom == StartChrom)
                    StartBase = Math.Min(StartBase, startBase);
                if (endChrom > EndChrom)
                    (EndChrom, EndBase) = (endChrom, endBase);
                else if (endChrom == EndChrom)
                    EndBase = Math.Max(EndBase, endBase);
            }
        }

        private static void WriteRTreeNodes(Output output, Node root, int levelCount, int blockSize)
        {
            var levels = new List<List<Node>> { new() { root } };
            for (int i = 1; i < levelCount - 1; i++)
                levels.Add(levels[i - 1].SelectMany(n => n.Children).ToList());

            long innerSize = 4 + 24L * blockSize;
            long leafSize = 4 + 32L * blockSize;
            long offset = output.Position;
            for (int level = 0; level <= levelCount - 3; level++)
            {
                long child = offset + levels[level].Count * innerSize;
                long childSize = level == levelCount - 3 ? leafSize : innerSize;
                foreach (var node in levels[level])
                {
                    output.U8(0);
                    output.U8(0);
                    output.U16((ushort)node.Children.Count);
                    foreach (var entry in node.Children)
                    {
                        output.U32(entry.StartChrom);
                        output.U32(entry.StartBase);
                        output.U32(entry.EndChrom);
                        output.U32(entry.EndBase);
                        output.U64((ulong)child);
                        child += childSize;
                    }

                    output.Zeros((blockSize - node.Children.Count) * 24);
                }

                offset = output.Position;
            }

            foreach (var node in levels[^1])
            {
                output.U8(1);
                output.U8(0);
                output.U16((ushort)node.Children.Count);
                foreach (var entry in node.Children)
                {
                    output.U32(entry.StartChrom);
                    output.U32(entry.StartBase);
                    output.U32(entry.EndChrom);
                    output.U32(entry.EndBase);
                    output.U64((ulong)entry.StartOffset);
                    output.U64((ulong)(entry.EndOffset - entry.StartOffset));
                }

                // kent rWriteLeaves pads the empty leaf slots with the 24 bytes of an index slot, not 32; only the
                // last leaf is partial, so no child offset moves.
                output.Zeros((blockSize - node.Children.Count) * 24);
            }
        }

        // kent cirTreeFileBulkIndexToOpenFile: entries that share a file offset form one leaf slot.
        private static void WriteRTree(Output output, List<(uint ChromId, uint Start, uint End, long Offset)> items,
            int blockSize, int itemsPerSlot, long endOffset)
        {
            var nodes = new List<Node>();
            for (int i = 0; i < items.Count;)
            {
                var node = new Node
                {
                    StartChrom = items[i].ChromId,
                    EndChrom = items[i].ChromId,
                    StartBase = items[i].Start,
                    EndBase = items[i].End,
                    StartOffset = items[i].Offset
                };
                int j = i + 1;
                for (; j < items.Count && items[j].Offset == node.StartOffset; j++)
                    node.Include(items[j].ChromId, items[j].Start, items[j].ChromId, items[j].End);
                node.EndOffset = j < items.Count ? items[j].Offset : endOffset;
                nodes.Add(node);
                i = j;
            }

            int levelCount = 1;
            while (nodes.Count > 1 || (nodes.Count == 1 && levelCount < 2))
            {
                var parents = new List<Node>();
                for (int i = 0; i < nodes.Count; i += blockSize)
                {
                    var first = nodes[i];
                    var parent = new Node
                    {
                        StartChrom = first.StartChrom,
                        StartBase = first.StartBase,
                        EndChrom = first.EndChrom,
                        EndBase = first.EndBase,
                        Children = nodes.GetRange(i, Math.Min(blockSize, nodes.Count - i))
                    };
                    foreach (var child in parent.Children)
                        parent.Include(child.StartChrom, child.StartBase, child.EndChrom, child.EndBase);
                    parents.Add(parent);
                }

                nodes = parents;
                levelCount++;
            }

            var root = nodes.Count > 0 ? nodes[0] : null;
            output.U32(IndexSignature);
            output.U32((uint)blockSize);
            output.U64((ulong)items.Count);
            output.U32(root?.StartChrom ?? 0);
            output.U32(root?.StartBase ?? 0);
            output.U32(root?.EndChrom ?? 0);
            output.U32(root?.EndBase ?? 0);
            output.U64((ulong)endOffset);
            output.U32((uint)itemsPerSlot);
            output.U32(0);
            if (root != null)
                WriteRTreeNodes(output, root, levelCount, blockSize);
        }
    }

    private sealed class ByteOrder : IComparer<byte[]>
    {
        public static readonly ByteOrder Instance = new();

        public int Compare(byte[]? x, byte[]? y) => x.AsSpan().SequenceCompareTo(y);
    }

    private sealed class Output(Stream stream)
    {
        private static readonly byte[] Padding = new byte[4096];
        private readonly byte[] _number = new byte[8];

        public long Position => stream.Position;

        public void Seek(long offset) => stream.Position = offset;

        public void Bytes(ReadOnlySpan<byte> bytes) => stream.Write(bytes);

        public void Zeros(long count)
        {
            for (; count > 0; count -= Padding.Length)
                stream.Write(Padding, 0, (int)Math.Min(count, Padding.Length));
        }

        public void U8(byte value) => stream.WriteByte(value);

        public void U16(ushort value)
        {
            BinaryPrimitives.WriteUInt16LittleEndian(_number, value);
            stream.Write(_number, 0, 2);
        }

        public void U32(uint value)
        {
            BinaryPrimitives.WriteUInt32LittleEndian(_number, value);
            stream.Write(_number, 0, 4);
        }

        public void U64(ulong value)
        {
            BinaryPrimitives.WriteUInt64LittleEndian(_number, value);
            stream.Write(_number, 0, 8);
        }

        public void F64(double value) => U64(BitConverter.DoubleToUInt64Bits(value));

        public void Block(ReadOnlySpan<byte> data, bool compress)
        {
            if (!compress)
            {
                stream.Write(data);
                return;
            }

            using var zlib = new ZLibStream(stream, CompressionLevel.Optimal, leaveOpen: true);
            zlib.Write(data);
        }
    }
}
