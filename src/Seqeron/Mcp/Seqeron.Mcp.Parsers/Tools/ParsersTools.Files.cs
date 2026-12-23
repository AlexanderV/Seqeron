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

    // ========================
    // Binary / Index Writers
    // ========================

    private static void RequireOtherPath(string source, string destination, string name)
    {
        RequireText(destination, name);
        if (string.Equals(Path.GetFullPath(source), Path.GetFullPath(destination), StringComparison.Ordinal))
            throw new ArgumentException($"{name} must differ from the input file", name);
    }

    [McpServerTool(Name = "bgzf_compress", Title = "BGZF — Compress File", ReadOnly = false)]
    [Description("Compress a file in BGZF, the block gzip format of bgzip (65280-byte blocks and the EOF marker), so that it can be indexed with tabix_index. Creates or overwrites the output file.")]
    public static BgzfCompressResult BgzfCompress(
        [Description("Path of the file to compress")] string inputPath,
        [Description("Path of the BGZF file to write, e.g. input.vcf.gz")] string outputPath)
    {
        RequireFile(inputPath, nameof(inputPath));
        RequireOtherPath(inputPath, outputPath, nameof(outputPath));
        BgzfWriter.CompressFile(inputPath, outputPath);
        return new BgzfCompressResult(outputPath, new FileInfo(inputPath).Length, new FileInfo(outputPath).Length);
    }

    [McpServerTool(Name = "tabix_index", Title = "Tabix / CSI — Build Index", ReadOnly = false)]
    [Description("Build the tabix (.tbi) or CSI (.csi) index of a coordinate-sorted BGZF file, as tabix (or, for BCF, bcftools index) does. Creates or overwrites the index file.")]
    public static TabixIndexResult TabixIndexBuild(
        [Description("Path of the BGZF-compressed file")] string filePath,
        [Description("'vcf' (default), 'bed', 'gff', 'sam', 'bcf' (always CSI) or 'generic' (columns given below)")] string preset = "vcf",
        [Description("Write a CSI index instead of TBI (needed for sequences longer than 2^29)")] bool csi = false,
        [Description("CSI minimal interval size in bits (default 14)")] int minShift = 14,
        [Description("Index path; default: filePath + .tbi or .csi")] string? indexPath = null,
        [Description("generic: 1-based sequence name column")] int sequenceColumn = 1,
        [Description("generic: 1-based start column")] int beginColumn = 2,
        [Description("generic: 1-based end column; 0 = no end column")] int endColumn = 0,
        [Description("generic: coordinates are 0-based half-open, as in BED")] bool zeroBased = false,
        [Description("generic: lines starting with this character are headers")] string commentChar = "#",
        [Description("generic: number of leading lines to skip")] int skipLines = 0)
    {
        RequireFile(filePath, nameof(filePath));
        if (indexPath is not null)
            RequireOtherPath(filePath, indexPath, nameof(indexPath));
        if (minShift is < 1 or > 30)
            throw new ArgumentException("minShift must be between 1 and 30", nameof(minShift));

        var kind = preset?.ToLowerInvariant();
        if (kind == "bcf")
        {
            var written = Read(nameof(filePath), () => TabixIndexWriter.BuildBcf(filePath, minShift, indexPath));
            return new TabixIndexResult(written, "csi");
        }

        if (commentChar is not { Length: 1 } || !char.IsAscii(commentChar[0]))
            throw new ArgumentException("commentChar must be one ASCII character", nameof(commentChar));
        if (sequenceColumn < 1 || beginColumn < 1 || endColumn < 0 || skipLines < 0)
            throw new ArgumentException("Columns are 1-based (endColumn 0 = none) and skipLines is not negative", nameof(sequenceColumn));
        var config = kind switch
        {
            "vcf" => TabixConfig.Vcf,
            "bed" => TabixConfig.Bed,
            "gff" => TabixConfig.Gff,
            "sam" => TabixConfig.Sam,
            "generic" => new TabixConfig(zeroBased ? 0x10000 : 0, sequenceColumn, beginColumn, endColumn, commentChar[0], skipLines),
            _ => throw new ArgumentException($"Invalid preset: {preset}. Use 'vcf', 'bed', 'gff', 'sam', 'bcf' or 'generic'", nameof(preset))
        };

        var path = Read(nameof(filePath), () => TabixIndexWriter.Build(filePath, config, csi, minShift, indexPath));
        return new TabixIndexResult(path, csi ? "csi" : "tbi");
    }

    [McpServerTool(Name = "bcf_write", Title = "BCF — Write to File", ReadOnly = false)]
    [Description("Encode VCF text as a BCF 2.2 file, as bcftools view -Ob (or -Ou). Every contig, FILTER, INFO and FORMAT used must be declared in the header. Creates or overwrites the file; nothing is written when a record is invalid.")]
    public static BcfWriteResult BcfWrite(
        [Description("File path to write BCF output")] string filePath,
        [Description("VCF format content to write (header and records)")] string content,
        [Description("BGZF-compress the output (default true)")] bool compressed = true)
    {
        RequireText(filePath, nameof(filePath));
        RequireText(content, nameof(content));

        using var bytes = new MemoryStream();
        int count = Read(nameof(content), () =>
        {
            var (header, _) = VcfParser.ParseWithHeader(content);
            using Stream output = compressed ? new BgzfWriter(bytes, leaveOpen: true) : bytes;
            using var writer = new BcfWriter(output, header, leaveOpen: true);
            int written = 0;
            using var lines = new StringReader(content);
            while (lines.ReadLine() is { } line)
            {
                if (line.Length == 0 || line[0] == '#')
                    continue;
                writer.WriteVcfLine(line);
                written++;
            }

            return written;
        });
        File.WriteAllBytes(filePath, bytes.ToArray());

        return new BcfWriteResult(filePath, count, compressed);
    }

    [McpServerTool(Name = "bigbed_write", Title = "bigBed — Write to File", ReadOnly = false)]
    [Description("Convert BED text to a bigBed file as bedToBigBed does (index, zoom levels, optional autoSql and name indexes). Columns are split at white space unless tabSeparated; items of a chromosome must be together and sorted by start unless sort. Track and browser lines are rejected. Creates or overwrites the file; nothing is written when an item is invalid.")]
    public static BigBedWriteResult BigBedWrite(
        [Description("File path to write bigBed output")] string filePath,
        [Description("BED content, sorted by chromosome and start (or set sort)")] string content,
        [Description("chrom.sizes content: chromosome name and length per line; with sizesIs2Bit or sizesIsChromAliasBb, the path of the .2bit or chromAlias bigBed file")] string chromSizes,
        [Description("autoSql (.as) text naming every column; needs bedFields")] string? autoSql = null,
        [Description("Number of standard BED columns, 3-15 (the n of bedToBigBed -type=bedN+m); default min(columns, 15)")] int? bedFields = null,
        [Description("Comma-separated string columns to index by name (-extraIndex)")] string? extraIndex = null,
        [Description("zlib-compress the data blocks (default true)")] bool compress = true,
        [Description("Columns are separated by single tabs, so they may be empty or hold spaces (-tab)")] bool tabSeparated = false,
        [Description("Sort the lines by chromosome and start first, as LC_ALL=C sort -k1,1 -k2,2n (-sort)")] bool sort = false,
        [Description("Let BED12 blocks overlap by one base (-allow1bpOverlap)")] bool allow1bpOverlap = false,
        [Description("chromSizes is the path of a UCSC .2bit file (-sizesIs2Bit)")] bool sizesIs2Bit = false,
        [Description("chromSizes is the path of a chromAlias bigBed; BED names may be any indexed alias (-sizesIsChromAliasBb)")] bool sizesIsChromAliasBb = false,
        [Description("Set a non-integer score (column 5, a standard BED column) to 0 and one above 1000 to 1000 (-fixScores)")] bool fixScores = false)
    {
        RequireText(filePath, nameof(filePath));
        RequireText(content, nameof(content));
        RequireText(chromSizes, nameof(chromSizes));
        if (sizesIs2Bit && sizesIsChromAliasBb)
            throw new ArgumentException("sizesIs2Bit and sizesIsChromAliasBb cannot both be set", nameof(sizesIsChromAliasBb));
        if (sizesIs2Bit || sizesIsChromAliasBb)
            RequireFile(chromSizes, nameof(chromSizes));

        var input = new BigBedInputOptions { TabSeparated = tabSeparated, Sort = sort };
        var options = new Seqeron.Genomics.IO.BigBedWriteOptions
        {
            AutoSql = autoSql,
            DefinedFieldCount = bedFields,
            Compress = compress,
            AllowOneBaseOverlap = allow1bpOverlap,
            FixScores = fixScores,
            ExtraIndexFields = extraIndex?.Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries) ?? []
        };
        var sizes = Read(nameof(chromSizes), () =>
        {
            if (sizesIs2Bit)
                return BigBedWriter.ReadTwoBitSizes(chromSizes);
            if (sizesIsChromAliasBb)
                return BigBedChromosomeAliases.Open(chromSizes);
            using var text = new StringReader(chromSizes);
            return BigBedWriter.ReadChromosomeSizes(text);
        });
        Read(nameof(content), () =>
        {
            using var bed = new StringReader(content);
            BigBedWriter.Write(filePath, BigBedWriter.ReadBedItems(bed, input), sizes, options);
            return true;
        });

        using var reader = BigBedReader.Open(filePath);
        return new BigBedWriteResult(filePath, reader.ItemCount, reader.Chromosomes.Count, reader.FieldCount,
            reader.DefinedFieldCount, reader.ZoomLevels.Count);
    }
}
