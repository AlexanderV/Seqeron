using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Parsers.Tools;

// SAM, PHYLIP and Clustal text formats, and the binary / indexed file readers (bigBed, BCF, tabix).
public partial class ParsersTools
{
    private const int DefaultMaxRecords = 1000;

    private static void RequireText(string value, string name)
    {
        if (string.IsNullOrEmpty(value))
            throw new ArgumentException($"{name} cannot be null or empty", name);
    }

    private static void RequireFile(string filePath, string name)
    {
        RequireText(filePath, name);
        if (!File.Exists(filePath))
            throw new ArgumentException($"File not found: '{filePath}'", name);
    }

    private static void RequireMaxRecords(int maxRecords)
    {
        if (maxRecords < 1)
            throw new ArgumentException("maxRecords must be at least 1", nameof(maxRecords));
    }

    // Takes at most maxRecords items and tells whether more remain.
    private static (List<T> Items, bool Truncated) Take<T>(IEnumerable<T> source, int maxRecords)
    {
        var items = new List<T>();
        foreach (var item in source)
        {
            if (items.Count == maxRecords)
                return (items, true);
            items.Add(item);
        }

        return (items, false);
    }

    // Reports the library's format errors as argument errors of the tool.
    private static T Read<T>(string parameterName, Func<T> read)
    {
        try
        {
            return read();
        }
        catch (Exception ex) when (ex is FormatException or InvalidDataException or NotSupportedException or FileNotFoundException)
        {
            throw new ArgumentException(ex.Message, parameterName, ex);
        }
    }

    // ========================
    // SAM Tools
    // ========================

    [McpServerTool(Name = "sam_parse", Title = "SAM — Parse", ReadOnly = true)]
    [Description("Parse SAM text (SAMv1): header lines, @SQ reference dictionary, and alignment records with all 11 mandatory fields and optional TAG:TYPE:VALUE fields. Every line is validated; a violation is an error naming the line. BAM is not read.")]
    public static SamParseResult SamParse(
        [Description("SAM format content to parse")] string content,
        [Description("Maximum number of alignment records returned (default 1000); lines after the cut are not validated")] int maxRecords = DefaultMaxRecords)
    {
        RequireText(content, nameof(content));
        RequireMaxRecords(maxRecords);

        return Read(nameof(content), () =>
        {
            using var reader = new StringReader(content);
            var (header, records) = SequenceIO.ReadSam(reader);
            var (items, truncated) = Take(records, maxRecords);

            return new SamParseResult(
                header.Lines.Select(l => new SamHeaderLineResult(
                    l.RecordType, l.Fields.ToDictionary(f => f.Key, f => f.Value), l.Comment)).ToList(),
                header.GetReferenceSequences().Select(r => new SamReferenceResult(r.Name, r.Length)).ToList(),
                items.Select(r => new SamRecordResult(
                    r.ReadName, r.Flag, r.ReferenceName, r.Position, r.MappingQuality, r.Cigar,
                    r.MateReferenceName, r.MatePosition, r.TemplateLength, r.Sequence, r.Quality,
                    r.Tags.Select(t => new SamTagResult(t.Name, t.Type.ToString(), t.Value)).ToList())).ToList(),
                items.Count,
                truncated);
        });
    }

    [McpServerTool(Name = "sam_write", Title = "SAM — Write to File", ReadOnly = false)]
    [Description("Validate SAM text (SAMv1) and write header and alignment records to a file (LF line ends). Creates or overwrites the file; nothing is written when a line is invalid.")]
    public static SamWriteResult SamWrite(
        [Description("File path to write SAM output")] string filePath,
        [Description("SAM format content to write")] string content)
    {
        RequireText(filePath, nameof(filePath));
        RequireText(content, nameof(content));

        var (header, records) = Read(nameof(content), () =>
        {
            using var reader = new StringReader(content);
            var sam = SequenceIO.ReadSam(reader);
            return (sam.Header, sam.Records.ToList());
        });

        // Format completely first: WriteSam enforces the cross-line rules too.
        var text = Read(nameof(content), () => SequenceIO.ToSam(records, header));
        File.WriteAllText(filePath, text);

        return new SamWriteResult(filePath, header.Lines.Count, records.Count);
    }

    // ========================
    // PHYLIP / Clustal Tools
    // ========================

    private static SequenceIO.PhylipFormat ParsePhylipFormat(string format) => format?.ToLowerInvariant() switch
    {
        "interleaved" => SequenceIO.PhylipFormat.Interleaved,
        "sequential" => SequenceIO.PhylipFormat.Sequential,
        "relaxed" => SequenceIO.PhylipFormat.Relaxed,
        _ => throw new ArgumentException($"Invalid format: {format}. Use 'interleaved', 'sequential', or 'relaxed'", nameof(format))
    };

    private static AlignmentParseResult ToAlignmentResult(IEnumerable<(string Name, string Sequence)> entries)
    {
        var results = entries.Select(e => new AlignmentEntryResult(e.Name, e.Sequence, e.Sequence.Length)).ToList();
        return new AlignmentParseResult(results, results.Count);
    }

    [McpServerTool(Name = "phylip_parse", Title = "PHYLIP — Parse", ReadOnly = true)]
    [Description("Parse a PHYLIP alignment (Biopython 'phylip', 'phylip-sequential', 'phylip-relaxed' layouts). The header's sequence and site counts are enforced.")]
    public static AlignmentParseResult PhylipParse(
        [Description("PHYLIP format content to parse")] string content,
        [Description("Layout: 'interleaved' (default; 10-character names, also one line per sequence), 'sequential' (10-character names, wrapped sequences), or 'relaxed' (name = first word)")] string format = "interleaved")
    {
        RequireText(content, nameof(content));
        var layout = ParsePhylipFormat(format);

        return Read(nameof(content), () =>
        {
            using var reader = new StringReader(content);
            return ToAlignmentResult(SequenceIO.ParsePhylip(reader, layout));
        });
    }

    [McpServerTool(Name = "phylip_write", Title = "PHYLIP — Write to File", ReadOnly = false)]
    [Description("Write aligned sequences to a PHYLIP file as Biopython's writers do. Sequences must have one length; names that coincide after cleaning and 10-character truncation are an error. Creates or overwrites the file.")]
    public static PhylipWriteResult PhylipWrite(
        [Description("File path to write PHYLIP output")] string filePath,
        [Description("Aligned sequences {name, sequence}, all of the same length")] List<AlignmentEntryInput> sequences,
        [Description("Layout: 'interleaved' (default), 'sequential' (one line per sequence), or 'relaxed' (full names)")] string format = "interleaved")
    {
        RequireText(filePath, nameof(filePath));
        if (sequences is null || sequences.Count == 0)
            throw new ArgumentException("Sequences cannot be null or empty", nameof(sequences));
        if (sequences.Any(s => s?.Name is null || s.Sequence is null))
            throw new ArgumentException("Every entry needs a name and a sequence", nameof(sequences));

        var text = SequenceIO.ToPhylip(sequences.Select(s => (s.Name, s.Sequence)), ParsePhylipFormat(format));
        File.WriteAllText(filePath, text);

        return new PhylipWriteResult(filePath, sequences.Count, sequences[0].Sequence.Length);
    }

    [McpServerTool(Name = "clustal_parse", Title = "Clustal — Parse", ReadOnly = true)]
    [Description("Parse a Clustal alignment (Biopython 'clustal'): CLUSTAL-compatible header, blocks of 'name sequence [count]' lines; residues are kept as written.")]
    public static AlignmentParseResult ClustalParse(
        [Description("Clustal format content to parse")] string content)
    {
        RequireText(content, nameof(content));

        return Read(nameof(content), () =>
        {
            using var reader = new StringReader(content);
            return ToAlignmentResult(SequenceIO.ParseClustal(reader));
        });
    }

    // ========================
    // bigBed / BCF / Indexed Files
    // ========================

    [McpServerTool(Name = "bigbed_read", Title = "bigBed — Read", ReadOnly = true)]
    [Description("Read a bigBed file: header, chromosomes, autoSql and items (0-based, half-open), either all or those overlapping a region, as bigBedToBed -chrom -start -end. Also returns the autoSql field names, name indexes, total summary and zoom levels; can look items up by name (as bigBedNamedItems), summarise a region (as bigBedSummary) and validate items against the autoSql.")]
    public static BigBedReadResult BigBedRead(
        [Description("Path of the bigBed file")] string filePath,
        [Description("Chromosome to query; omit to read all items")] string? chrom = null,
        [Description("Region start, 0-based (needs chrom; default 0)")] long? start = null,
        [Description("Region end, exclusive (needs chrom; default: end of the chromosome)")] long? end = null,
        [Description("Maximum number of items returned (default 1000)")] int maxRecords = DefaultMaxRecords,
        [Description("Comma-separated names: return the items whose indexed field nameField equals one of them (instead of a region)")] string? names = null,
        [Description("Indexed field that names refers to (default 'name')")] string nameField = "name",
        [Description("Summarise the region (needs chrom) in this many bins, as bigBedSummary")] int? summaryBins = null,
        [Description("Summary value: 'coverage' (default), 'mean', 'min', 'max' or 'std'")] string summaryType = "coverage",
        [Description("Check the returned items against the column definition, as bedToBigBed -as")] bool validate = false)
    {
        RequireFile(filePath, nameof(filePath));
        RequireMaxRecords(maxRecords);
        if (summaryBins is < 1 or > MaxSummaryBins)
            throw new ArgumentException($"summaryBins must be between 1 and {MaxSummaryBins}", nameof(summaryBins));
        if (summaryBins.HasValue && chrom is null)
            throw new ArgumentException("A summary needs chrom", nameof(chrom));
        var summaryKind = summaryType.ToLowerInvariant() switch
        {
            "coverage" => BigBedSummaryType.Coverage,
            "mean" => BigBedSummaryType.Mean,
            "min" => BigBedSummaryType.Min,
            "max" => BigBedSummaryType.Max,
            "std" => BigBedSummaryType.Std,
            _ => throw new ArgumentException($"Invalid summaryType: {summaryType}. Use 'coverage', 'mean', 'min', 'max' or 'std'", nameof(summaryType))
        };
        if (chrom is null && (start.HasValue || end.HasValue))
            throw new ArgumentException("A region needs chrom", nameof(chrom));
        if (start is < 0)
            throw new ArgumentException("start must not be negative", nameof(start));
        if (end.HasValue && end.Value < (start ?? 0))
            throw new ArgumentException("end must not be before start", nameof(end));

        return Read(nameof(filePath), () =>
        {
            using var reader = BigBedReader.Open(filePath);
            IEnumerable<BigBedItem> source;
            if (names is not null)
                source = reader.QueryByName(names.Split(',', StringSplitOptions.RemoveEmptyEntries), nameField);
            else if (chrom is null)
                source = reader.ReadItems();
            else
                source = reader.Query(chrom, start ?? 0, end ?? long.MaxValue);
            var (items, truncated) = Take(source, maxRecords);

            List<double?>? summary = null;
            if (summaryBins is { } bins)
            {
                long size = reader.Chromosomes.FirstOrDefault(c => c.Name == chrom || chrom == "chr" + c.Name).Size;
                long to = Math.Min(end ?? size, uint.MaxValue);
                if (to >= (start ?? 0))
                    summary = reader.Summarize(chrom!, start ?? 0, to, bins, summaryKind)?.ToList();
            }

            return new BigBedReadResult(
                reader.Version,
                reader.FieldCount,
                reader.DefinedFieldCount,
                reader.ItemCount,
                reader.AutoSql,
                reader.Chromosomes.Select(c => new BigBedChromosomeResult(c.Name, c.Size)).ToList(),
                items.Select(i => new BigBedItemResult(i.Chrom, i.Start, i.End, i.RestFields.ToList())).ToList(),
                items.Count,
                truncated)
            {
                FieldNames = reader.GetFieldNames().ToList(),
                IndexedFields = reader.GetIndexedFields().ToList(),
                TotalSummary = reader.ReadTotalSummary() is { } t
                    ? new BigBedTotalSummaryResult(t.ValidCount, t.Min, t.Max, t.Sum, t.SumSquares)
                    : null,
                ZoomReductionLevels = reader.ZoomLevels.Select(z => z.ReductionLevel).ToList(),
                Summary = summary,
                ValidationErrors = validate
                    ? items.SelectMany(i => reader.ValidateItem(i).Select(e => $"{i.Chrom}:{i.Start}-{i.End}: {e}")).ToList()
                    : null
            };
        });
    }

    private const int MaxSummaryBins = 100_000;

    private static VcfFileResult ToVcfFileResult(
        VcfParser.VcfHeader header, IEnumerable<VcfParser.VcfRecord> records, int maxRecords)
    {
        var (items, truncated) = Take(records, maxRecords);
        var results = items.Select(r => ToVcfRecordResult(r) with
        {
            // JSON has no NaN or infinity, which BCF floats can hold.
            Qual = r.Qual is { } q && double.IsFinite(q) ? q : null,
            Format = r.Format?.ToList(),
            Samples = r.Samples?.Select(s => s.ToDictionary(kv => kv.Key, kv => kv.Value)).ToList()
        }).ToList();

        return new VcfFileResult(header.FileFormat, header.SampleNames.ToList(), results, results.Count, truncated);
    }

    [McpServerTool(Name = "bcf_read", Title = "BCF — Read", ReadOnly = true)]
    [Description("Read a BCF 2.2 file (BGZF, gzip or uncompressed) into the records vcf_parse would give for its VCF text, with FORMAT and sample values. A non-finite QUAL is returned as null.")]
    public static VcfFileResult BcfRead(
        [Description("Path of the BCF file")] string filePath,
        [Description("Maximum number of records returned (default 1000)")] int maxRecords = DefaultMaxRecords)
    {
        RequireFile(filePath, nameof(filePath));
        RequireMaxRecords(maxRecords);

        return Read(nameof(filePath), () =>
        {
            using var reader = BcfReader.Open(filePath);
            return ToVcfFileResult(reader.Header, reader.ReadRecords(), maxRecords);
        });
    }

    private static void ValidateRegion(long start, long end)
    {
        if (start < 1)
            throw new ArgumentException("start must be at least 1", nameof(start));
        if (end < start)
            throw new ArgumentException("end must not be before start", nameof(end));
    }

    [McpServerTool(Name = "vcf_query_region", Title = "VCF / BCF — Indexed Region Query", ReadOnly = true)]
    [Description("Records of a BGZF-compressed VCF (.tbi/.csi) or BCF (.csi) file that overlap a region, as bcftools view -r chrom:start-end (1-based, inclusive). A non-finite QUAL is returned as null.")]
    public static VcfFileResult VcfQueryRegion(
        [Description("Path of the .vcf.gz or .bcf file")] string filePath,
        [Description("Contig name; an unknown contig gives no records")] string chrom,
        [Description("Region start, 1-based, inclusive (default 1)")] long start = 1,
        [Description("Region end, inclusive (default: end of the contig)")] long? end = null,
        [Description("Index path; default: the .csi or .tbi file next to filePath")] string? indexPath = null,
        [Description("Maximum number of records returned (default 1000)")] int maxRecords = DefaultMaxRecords)
    {
        RequireFile(filePath, nameof(filePath));
        RequireText(chrom, nameof(chrom));
        ValidateRegion(start, end ?? long.MaxValue);
        if (indexPath is not null)
            RequireFile(indexPath, nameof(indexPath));
        RequireMaxRecords(maxRecords);

        return Read(nameof(filePath), () =>
        {
            using var reader = IndexedVcfReader.Open(filePath, indexPath);
            return ToVcfFileResult(reader.Header, reader.Query(chrom, start, end ?? long.MaxValue), maxRecords);
        });
    }

    [McpServerTool(Name = "tabix_query", Title = "Tabix — Region Query", ReadOnly = true)]
    [Description("Lines of a BGZF-compressed, tabix/CSI-indexed tab-delimited file (BED, GFF, SAM, VCF or generic) that overlap a region, as tabix file seq:start-end (1-based, inclusive, whatever the file's own convention), with the header lines and indexed sequence names.")]
    public static TabixQueryResult TabixQuery(
        [Description("Path of the BGZF-compressed file")] string filePath,
        [Description("Sequence name; an unknown name gives no lines")] string sequence,
        [Description("Region start, 1-based, inclusive (default 1)")] long start = 1,
        [Description("Region end, inclusive (default: end of the sequence)")] long? end = null,
        [Description("Index path; default: the .csi or .tbi file next to filePath")] string? indexPath = null,
        [Description("Maximum number of lines returned (default 1000)")] int maxRecords = DefaultMaxRecords)
    {
        RequireFile(filePath, nameof(filePath));
        RequireText(sequence, nameof(sequence));
        ValidateRegion(start, end ?? long.MaxValue);
        if (indexPath is not null)
            RequireFile(indexPath, nameof(indexPath));
        RequireMaxRecords(maxRecords);

        return Read(nameof(filePath), () =>
        {
            using var reader = TabixReader.Open(filePath, indexPath);
            var headerLines = reader.ReadHeaderLines().ToList();
            var (lines, truncated) = Take(reader.Query(sequence, start, end ?? long.MaxValue), maxRecords);
            return new TabixQueryResult(reader.SequenceNames.ToList(), headerLines, lines, lines.Count, truncated);
        });
    }
}
