using System.Buffers.Binary;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>A zoom level of a bigBed file: <paramref name="ReductionLevel"/> is the number of bases per summary record.</summary>
public readonly record struct BigBedZoomLevel(long ReductionLevel, long DataOffset, long IndexOffset);

/// <summary>One stored zoom record: the depth-of-coverage summary of a stretch of a chromosome.</summary>
/// <param name="ValidCount">Bases with at least one item.</param>
/// <param name="Min">Lowest depth.</param>
/// <param name="Max">Highest depth.</param>
/// <param name="Sum">Sum of the depth over the covered bases.</param>
/// <param name="SumSquares">Sum of the squared depth.</param>
public readonly record struct BigBedZoomRecord(
    string Chrom, long Start, long End, long ValidCount, float Min, float Max, float Sum, float SumSquares);

/// <summary>The file-wide summary of the coverage depth (see <see cref="BigBedZoomRecord"/> for the fields).</summary>
public readonly record struct BigBedTotalSummary(long ValidCount, double Min, double Max, double Sum, double SumSquares);

/// <summary>Value reported per bin by <see cref="BigBedReader.Summarize"/> (<c>bigBedSummary -type</c>).</summary>
public enum BigBedSummaryType
{
    /// <summary>Fraction of the bin that has data (kent's scaled base count).</summary>
    Coverage,

    /// <summary>Mean depth over the covered bases.</summary>
    Mean,

    /// <summary>Lowest depth.</summary>
    Min,

    /// <summary>Highest depth.</summary>
    Max,

    /// <summary>Sample standard deviation of the depth over the covered bases.</summary>
    Std
}

public sealed partial class BigBedReader
{
    private const int ZoomRecordSize = 32;

    private long _totalSummaryOffset;
    private readonly List<BigBedZoomLevel> _zoomLevels = new();
    private readonly List<(int[] Fields, long Offset)> _extraIndexes = new();
    private AutoSqlDefinition? _definition;

    /// <summary>The zoom levels in header order (kent writes them by increasing reduction).</summary>
    public IReadOnlyList<BigBedZoomLevel> ZoomLevels => _zoomLevels;

    private void ReadSummaryHeaders(byte[] header)
    {
        int zoomCount = U16(header, 6);
        _totalSummaryOffset = Offset(header, 44);
        long extensionOffset = Offset(header, 56);

        var zooms = ReadAt(64, (long)zoomCount * 24);
        for (int i = 0; i < zoomCount; i++)
        {
            int p = i * 24;
            _zoomLevels.Add(new BigBedZoomLevel(U32(zooms, p), Offset(zooms, p + 8), Offset(zooms, p + 16)));
        }

        if (extensionOffset == 0)
            return;

        var extension = ReadAt(extensionOffset, 12);
        int indexCount = U16(extension, 2);
        long list = Offset(extension, 4);
        for (int i = 0; i < indexCount; i++)
        {
            var entry = ReadAt(list, 16);
            int type = U16(entry, 0);
            int fieldCount = U16(entry, 2);
            if (type != 0)
                throw new InvalidDataException($"bigBed extra index of unknown type {type}.");
            var fields = ReadAt(list + 16, (long)fieldCount * 4);
            var ids = new int[fieldCount];
            for (int f = 0; f < fieldCount; f++)
                ids[f] = U16(fields, f * 4);
            _extraIndexes.Add((ids, Offset(entry, 4)));
            list += 16 + (long)fieldCount * 4;
        }
    }

    // ── Field names ───────────────────────────────────────────────────────────────────────

    /// <summary>
    /// The table definition that names the columns: the embedded autoSql, or, without one, the standard BED
    /// definition for <see cref="DefinedFieldCount"/> / <see cref="FieldCount"/> (kent <c>bigBedAsOrDefault</c>).
    /// </summary>
    /// <exception cref="InvalidDataException">The embedded autoSql cannot be parsed.</exception>
    public AutoSqlDefinition GetDefinition()
    {
        if (_definition is not null)
            return _definition;
        try
        {
            return _definition = AutoSql is null
                ? AutoSqlDefinition.ForBed(DefinedFieldCount, FieldCount)
                : AutoSqlDefinition.Parse(AutoSql);
        }
        catch (Exception e) when (e is FormatException or ArgumentException)
        {
            throw new InvalidDataException($"The bigBed column definition is invalid: {e.Message}", e);
        }
    }

    /// <summary>Column names of <see cref="GetDefinition"/>, in column order (chrom, chromStart, chromEnd, …).</summary>
    public IReadOnlyList<string> GetFieldNames() => GetDefinition().Columns.Select(c => c.Name).ToList();

    /// <summary>The item's columns paired with their <see cref="GetFieldNames"/>.</summary>
    /// <exception cref="InvalidDataException">The item has another number of columns than the definition.</exception>
    public IReadOnlyList<KeyValuePair<string, string>> GetNamedFields(BigBedItem item)
    {
        var columns = GetDefinition().Columns;
        var values = AllFields(item);
        if (values.Count != columns.Count)
            throw new InvalidDataException(
                $"bigBed item {item.Chrom}:{item.Start}-{item.End} has {values.Count} columns, its definition {columns.Count}.");
        return columns.Select((c, i) => new KeyValuePair<string, string>(c.Name, values[i])).ToList();
    }

    /// <summary>
    /// Checks an item against the file's column definition: the standard fields by the BED rules of
    /// <see cref="ToBedRecord"/>, the custom fields by <see cref="AutoSqlDefinition.Validate"/>. Returns the
    /// problems found (empty when the item is valid).
    /// </summary>
    public IReadOnlyList<string> ValidateItem(BigBedItem item)
    {
        var errors = new List<string>();
        try
        {
            ToBedRecord(item);
        }
        catch (InvalidDataException e)
        {
            errors.Add(e.Message);
        }

        errors.AddRange(GetDefinition().Validate(AllFields(item), DefinedFieldCount));
        return errors;
    }

    private static List<string> AllFields(BigBedItem item)
    {
        var invariant = System.Globalization.CultureInfo.InvariantCulture;
        var values = new List<string> { item.Chrom, item.Start.ToString(invariant), item.End.ToString(invariant) };
        values.AddRange(item.RestFields);
        return values;
    }

    // ── Name indexes ──────────────────────────────────────────────────────────────────────

    /// <summary>Names of the fields that have their own index (<c>bedToBigBed -extraIndex</c>).</summary>
    public IReadOnlyList<string> GetIndexedFields()
    {
        var columns = GetDefinition().Columns;
        return _extraIndexes.Where(i => i.Fields.Length == 1 && i.Fields[0] < columns.Count)
            .Select(i => columns[i.Fields[0]].Name).ToList();
    }

    /// <summary>
    /// The items whose <paramref name="field"/> equals one of <paramref name="names"/> exactly, found through the
    /// field's extra index, as <c>bigBedNamedItems</c>; in file order.
    /// </summary>
    /// <exception cref="ArgumentException">The file has no such field, or no index on it.</exception>
    /// <exception cref="InvalidDataException">The file is corrupt (e.g. a repeated chromosome id).</exception>
    public IReadOnlyList<BigBedItem> QueryByName(IEnumerable<string> names, string field = "name")
    {
        ArgumentNullException.ThrowIfNull(names);
        ArgumentNullException.ThrowIfNull(field);

        var columns = GetDefinition().Columns;
        int column = 0;
        while (column < columns.Count && columns[column].Name != field)
            column++;
        if (column == columns.Count)
            throw new ArgumentException($"The bigBed file has no field '{field}'.", nameof(field));
        var index = _extraIndexes.FirstOrDefault(i => i.Fields.Length == 1 && i.Fields[0] == column);
        if (index.Fields is null || column < 3)
            throw new ArgumentException($"Field '{field}' is not indexed in this bigBed file.", nameof(field));

        var wanted = new HashSet<string>(names, StringComparer.Ordinal);
        var blocks = new SortedSet<(long Offset, long Size)>();
        foreach (var name in wanted)
            FindNameBlocks(index.Offset, name, blocks);

        var chromosomes = new Dictionary<uint, string>();
        foreach (var chromosome in Chromosomes)
        {
            if (!chromosomes.TryAdd(chromosome.Id, chromosome.Name))
                throw new InvalidDataException($"bigBed chromosome tree repeats the chromosome id {chromosome.Id}.");
        }

        var items = new List<BigBedItem>();
        foreach (var (offset, size) in blocks)
        {
            foreach (var (id, start, end, rest) in BlockItems(ReadBlock(offset, size)))
            {
                var values = rest.Split('\t');
                if (column - 3 < values.Length && wanted.Contains(values[column - 3]) &&
                    chromosomes.TryGetValue(id, out var chrom))
                    items.Add(Item(chrom, start, end, rest));
            }
        }

        return items;
    }

    /// <summary><see cref="QueryByName(IEnumerable{string}, string)"/> for one name.</summary>
    public IReadOnlyList<BigBedItem> QueryByName(string name, string field = "name")
    {
        ArgumentNullException.ThrowIfNull(name);
        return QueryByName(new[] { name }, field);
    }

    // B+ tree with values (block offset, block size); a name can occur in many leaves (bptFileFindMultiple).
    private void FindNameBlocks(long treeOffset, string name, SortedSet<(long Offset, long Size)> blocks)
    {
        var header = ReadAt(treeOffset, 32);
        if (U32(header, 0) != ChromTreeSignature)
            throw new InvalidDataException("bigBed name index has a wrong magic number.");
        uint keySize = U32(header, 8);
        if (keySize == 0 || keySize > ushort.MaxValue || U32(header, 12) != 16)
            throw new InvalidDataException("Unsupported bigBed name index key/value size.");

        var bytes = Encoding.UTF8.GetBytes(name);
        if (bytes.Length > keySize)
            return;
        var key = new byte[keySize];
        bytes.CopyTo(key, 0);
        FindNameNode(treeOffset + 32, key, blocks, new HashSet<long>(), 0);
    }

    private void FindNameNode(
        long nodeOffset, byte[] key, SortedSet<(long Offset, long Size)> blocks, HashSet<long> visited, int depth)
    {
        if (depth > MaxTreeDepth || !visited.Add(nodeOffset))
            throw new InvalidDataException("bigBed name index is corrupt (too deep or a node referred to twice).");

        var nodeHeader = ReadAt(nodeOffset, 4);
        bool isLeaf = nodeHeader[0] != 0;
        int count = U16(nodeHeader, 2);
        int slot = key.Length + (isLeaf ? 16 : 8);
        var node = ReadAt(nodeOffset + 4, (long)count * slot);

        for (int i = 0; i < count; i++)
        {
            int p = i * slot;
            int compare = node.AsSpan(p, key.Length).SequenceCompareTo(key);
            if (compare > 0)
                break; // keys ascend
            if (isLeaf)
            {
                if (compare == 0)
                    blocks.Add((Offset(node, p + key.Length), Offset(node, p + key.Length + 8)));
            }
            // A child holds the keys from its own first key to the next child's (equal keys can straddle).
            else if (i + 1 == count || node.AsSpan(p + slot, key.Length).SequenceCompareTo(key) >= 0)
            {
                FindNameNode(Offset(node, p + key.Length), key, blocks, visited, depth + 1);
            }
        }
    }

    // ── Summaries ─────────────────────────────────────────────────────────────────────────

    /// <summary>
    /// The file-wide coverage summary (kent <c>bbiTotalSummary</c>): the stored one, for a version 1 file without
    /// it the sum of the coarsest zoom level, otherwise null.
    /// </summary>
    public BigBedTotalSummary? ReadTotalSummary()
    {
        if (_totalSummaryOffset != 0)
        {
            var data = ReadAt(_totalSummaryOffset, 40);
            return new BigBedTotalSummary(Offset(data, 0), F64(data, 8), F64(data, 16), F64(data, 24), F64(data, 32));
        }

        if (Version != 1 || _zoomLevels.Count == 0)
            return null;

        var coarsest = _zoomLevels.MaxBy(z => z.ReductionLevel);
        uint count = U32(ReadAt(coarsest.DataOffset, 4), 0);
        var records = ReadAt(coarsest.DataOffset + 4, (long)count * ZoomRecordSize);
        long valid = 0;
        double min = 0, max = 0, sum = 0, squares = 0;
        for (int i = 0; i < count; i++)
        {
            int p = i * ZoomRecordSize;
            valid += U32(records, p + 12);
            min = i == 0 ? F32(records, p + 16) : Math.Min(min, F32(records, p + 16));
            max = i == 0 ? F32(records, p + 20) : Math.Max(max, F32(records, p + 20));
            sum += F32(records, p + 24);
            squares += F32(records, p + 28);
        }

        return new BigBedTotalSummary(valid, min, max, sum, squares);
    }

    /// <summary>
    /// The stored records of one zoom level that overlap [<paramref name="start"/>, <paramref name="end"/>)
    /// (kent <c>bbiSummariesInRegion</c>).
    /// </summary>
    /// <param name="level">Index into <see cref="ZoomLevels"/>.</param>
    public IReadOnlyList<BigBedZoomRecord> ReadZoomRecords(int level, string chrom, long start, long end)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(level);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(level, _zoomLevels.Count);
        ArgumentNullException.ThrowIfNull(chrom);
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        ArgumentOutOfRangeException.ThrowIfLessThan(end, start);

        return TryGetChromosome(chrom, out var chromosome)
            ? ZoomRecords(_zoomLevels[level], chromosome, Clamp32(start), Clamp32(end))
            : Array.Empty<BigBedZoomRecord>();
    }

    private List<BigBedZoomRecord> ZoomRecords(BigBedZoomLevel zoom, BigBedChromosome chromosome, uint start, uint end)
    {
        var blocks = new List<(long Offset, long Size)>();
        FindBlocks(IndexRoot(zoom.IndexOffset), chromosome.Id, start, end, blocks, new HashSet<long>(), 0);

        var records = new List<BigBedZoomRecord>();
        foreach (var (offset, size) in blocks)
        {
            // Old bedToBigBed versions wrote a too large size for the last block before the index (kent caps it).
            long length = offset < zoom.IndexOffset ? Math.Min(size, zoom.IndexOffset - offset) : size;
            var data = ReadBlock(offset, length);
            if (data.Length % ZoomRecordSize != 0)
                throw new InvalidDataException("Truncated bigBed zoom block.");
            for (int p = 0; p < data.Length; p += ZoomRecordSize)
            {
                uint s = U32(data, p + 4), e = U32(data, p + 8);
                if (U32(data, p) == chromosome.Id && Math.Max(s, start) < Math.Min(e, end))
                    records.Add(new BigBedZoomRecord(chromosome.Name, s, e, U32(data, p + 12),
                        F32(data, p + 16), F32(data, p + 20), F32(data, p + 24), F32(data, p + 28)));
            }
        }

        return records;
    }

    /// <summary>
    /// Coverage-depth summary of a region in <paramref name="bins"/> equal parts, the values
    /// <c>bigBedSummary file chrom start end bins -type=…</c> prints (kent <c>bbiSummaryArray</c>): computed from
    /// the zoom level closest below half a bin, else from the items. A bin without data is null; the result is
    /// null when the region has no data at all.
    /// </summary>
    public double?[]? Summarize(
        string chrom, long start, long end, int bins = 1, BigBedSummaryType type = BigBedSummaryType.Coverage)
    {
        ArgumentNullException.ThrowIfNull(chrom);
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        ArgumentOutOfRangeException.ThrowIfLessThan(end, start);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(end, uint.MaxValue);
        ArgumentOutOfRangeException.ThrowIfLessThan(bins, 1);

        if (start == end || !TryGetChromosome(chrom, out var chromosome))
            return null;

        long length = end - start;
        long desired = length / bins / 2;
        BigBedZoomLevel? zoom = null;
        foreach (var level in _zoomLevels)
        {
            if (desired > 1 && desired > level.ReductionLevel &&
                (zoom is null || level.ReductionLevel > zoom.Value.ReductionLevel))
                zoom = level;
        }

        var elements = new SummaryElement[bins];
        bool any = zoom is { } z
            ? SummarizeZoom(ZoomRecords(z, chromosome, (uint)start, (uint)end), start, length, elements)
            : SummarizeItems(CoverageDepth(chromosome, (uint)start, (uint)end), start, end, elements);
        if (!any)
            return null;

        double coverageFactor = (double)bins / length;
        var values = new double?[bins];
        for (int i = 0; i < bins; i++)
        {
            var e = elements[i];
            if (e.ValidCount == 0)
                continue;
            double value = type switch
            {
                BigBedSummaryType.Coverage => coverageFactor * e.ValidCount,
                BigBedSummaryType.Mean => e.Sum / e.ValidCount,
                BigBedSummaryType.Min => e.Min,
                BigBedSummaryType.Max => e.Max,
                BigBedSummaryType.Std => StandardDeviation(e),
                _ => throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown summary type.")
            };
            values[i] = double.IsNaN(value) ? null : value;
        }

        return values;
    }

    private struct SummaryElement
    {
        public long ValidCount;
        public double Min, Max, Sum, SumSquares;
    }

    // kent calcStdFromSums.
    private static double StandardDeviation(SummaryElement e)
    {
        double variance = e.SumSquares - e.Sum * e.Sum / e.ValidCount;
        if (e.ValidCount > 1)
            variance /= e.ValidCount - 1;
        return Math.Sqrt(variance);
    }

    // kent normalizeCount: statistics based on a whole number of valid bases.
    private static bool Normalize(ref SummaryElement element, double count, double min, double max, double sum, double squares)
    {
        if (count <= 0)
            return false;
        long valid = (long)Math.Ceiling(count);
        double factor = valid / count;
        element = new SummaryElement { ValidCount = valid, Min = min, Max = max, Sum = sum * factor, SumSquares = squares * factor };
        return true;
    }

    // kent bbiSummaryArrayFromZoom / bbiSummarySlice.
    private static bool SummarizeZoom(List<BigBedZoomRecord> records, long start, long length, SummaryElement[] elements)
    {
        bool any = false;
        long baseStart = start;
        int first = 0;
        for (int i = 0; i < elements.Length; i++)
        {
            long baseEnd = start + (long)((ulong)length * (ulong)(i + 1) / (ulong)elements.Length);
            while (first < records.Count && records[first].End <= baseStart)
                first++;

            if (first < records.Count)
            {
                double min = records[first].Min, max = records[first].Max, sum = 0, squares = 0, count = 0;
                for (int r = first; r < records.Count && records[r].Start < baseEnd; r++)
                {
                    var record = records[r];
                    long overlap = Math.Min(baseEnd, record.End) - Math.Max(baseStart, record.Start);
                    if (overlap <= 0)
                        continue;
                    double fraction = (double)overlap / (record.End - record.Start);
                    count += record.ValidCount * fraction;
                    sum += record.Sum * fraction;
                    squares += record.SumSquares * fraction;
                    max = Math.Max(max, record.Max);
                    min = Math.Min(min, record.Min);
                }

                any |= Normalize(ref elements[i], count, min, max, sum, squares);
            }

            baseStart = baseEnd;
        }

        return any;
    }

    // Depth of coverage as intervals clipped to the region (kent bigBedCoverageIntervals).
    private List<(long Start, long End, int Depth)> CoverageDepth(BigBedChromosome chromosome, uint start, uint end)
    {
        var ranges = new List<(long Start, long End, int Depth)>();
        foreach (var item in QueryChromosome(chromosome, start, end))
            AddCoverage(ranges, item.Start, item.End);

        for (int i = 0; i < ranges.Count; i++)
            ranges[i] = (Math.Max(ranges[i].Start, start), Math.Min(ranges[i].End, end), ranges[i].Depth);
        return ranges;
    }

    // kent rangeTreeAddToCoverageDepth on a sorted list of disjoint ranges: ranges are split at every item
    // boundary and never joined; a zero-length item leaves an empty range, whose depth kent's summaries take
    // into the minimum and maximum of the bin that starts before it.
    private static void AddCoverage(List<(long Start, long End, int Depth)> ranges, long start, long end)
    {
        // First range that does not end at or before the new one (ranges are disjoint, so ends ascend too).
        int low = 0, high = ranges.Count;
        while (low < high)
        {
            int middle = (low + high) >>> 1;
            if (ranges[middle].End <= start)
                low = middle + 1;
            else
                high = middle;
        }

        int i = low;
        long position = start;
        while (i < ranges.Count && end > ranges[i].Start && ranges[i].End > start)
        {
            var (s, e, depth) = ranges[i];
            if (position < s)
            {
                ranges.Insert(i++, (position, s, 1));
            }
            else if (position > s)
            {
                ranges.Insert(i++, (s, position, depth));
                s = position;
            }

            if (e > end && (s < end || start == end))
            {
                ranges.Insert(i + 1, (end, e, depth));
                e = end;
            }

            ranges[i++] = (s, e, depth + 1);
            position = e;
        }

        if (i == low || position < end)
            ranges.Insert(i, (position, end, 1));
    }

    // kent bbiSummaryArrayFromFull / bbiIntervalSlice.
    private static bool SummarizeItems(
        List<(long Start, long End, int Depth)> intervals, long start, long end, SummaryElement[] elements)
    {
        long length = end - start;
        bool any = false;
        if (length > elements.Length)
        {
            long baseStart = start;
            int first = 0;
            for (int i = 0; i < elements.Length; i++)
            {
                long baseEnd = start + (long)((ulong)length * (ulong)(i + 1) / (ulong)elements.Length);
                long sliceEnd = baseEnd == baseStart ? baseStart + 1 : baseEnd;
                while (first < intervals.Count && intervals[first].End <= baseStart)
                    first++;

                if (first < intervals.Count)
                    any |= SliceIntervals(intervals, first, baseStart, sliceEnd, ref elements[i]);

                baseStart = baseEnd;
            }

            return any;
        }

        // More bins than bases: every bin of a covered base takes that base's depth.
        double binsPerBase = (double)elements.Length / length;
        for (int k = 0; k < intervals.Count; k++)
        {
            for (long position = intervals[k].Start; position < intervals[k].End; position++)
            {
                long offset = position - start;
                long from = (long)Math.Round(offset * binsPerBase, MidpointRounding.AwayFromZero);
                long to = (long)Math.Round((offset + 1) * binsPerBase, MidpointRounding.AwayFromZero);
                var element = default(SummaryElement);
                any |= SliceIntervals(intervals, k, position, position + 1, ref element);
                for (long bin = from; bin < to && bin < elements.Length; bin++)
                    elements[bin] = element;
            }
        }

        return any;
    }

    // kent bbiIntervalSlice, including its floating-point order (interval size * overlap fraction).
    private static bool SliceIntervals(
        List<(long Start, long End, int Depth)> intervals, int first, long sliceStart, long sliceEnd,
        ref SummaryElement element)
    {
        double min = intervals[first].Depth, max = min, sum = 0, squares = 0, count = 0;
        for (int k = first; k < intervals.Count && intervals[k].Start < sliceEnd; k++)
        {
            var (start, end, depth) = intervals[k];
            long overlap = Math.Min(sliceEnd, end) - Math.Max(sliceStart, start);
            if (overlap <= 0)
                continue;
            long size = end - start;
            double weight = size * ((double)overlap / size);
            count += weight;
            sum += depth * weight;
            squares += (double)depth * depth * weight;
            max = Math.Max(max, depth);
            min = Math.Min(min, depth);
        }

        return Normalize(ref element, count, min, max, sum, squares);
    }

    private float F32(byte[] data, int at) => BitConverter.Int32BitsToSingle(unchecked((int)U32(data, at)));

    private double F64(byte[] data, int at) => _bigEndian
        ? BinaryPrimitives.ReadDoubleBigEndian(data.AsSpan(at))
        : BinaryPrimitives.ReadDoubleLittleEndian(data.AsSpan(at));
}
