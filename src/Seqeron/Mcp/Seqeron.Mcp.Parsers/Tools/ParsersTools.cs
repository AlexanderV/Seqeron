using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Parsers.Tools;

[McpServerToolType]
public partial class ParsersTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private ParsersTools() { }

    // ========================
    // FASTA Tools
    // ========================

    [McpServerTool(Name = "fasta_parse", Title = "FASTA — Parse", ReadOnly = true)]
    [Description("Parse FASTA format string into sequence entries. Returns list of sequences with their IDs and descriptions. A title line without sequence lines is returned with an empty sequence (as Biopython). Default: DNA (A/C/G/T) only, upper-cased, ';' lines are comments.")]
    public static FastaParseResult FastaParse(
        [Description("FASTA format content to parse")] string content,
        [Description("Alphabet the sequences are validated against: 'dna' (A/C/G/T, default), 'rna' (A/C/G/U), 'nucleotide' (IUPAC codes, U and '-'), 'protein', or 'any' (no check)")] string alphabet = "dna",
        [Description("Keep sequence letters as written (soft-masking survives); default false: upper-cased")] bool preserveCase = false,
        [Description("Also accept a ';' title line for the first record (legacy Pearson FASTA, fasta36); default false")] bool legacySemicolonTitle = false)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var options = new FastaReadOptions
        {
            Alphabet = alphabet?.ToLowerInvariant() switch
            {
                "dna" => SequenceAlphabet.StrictDna,
                "rna" => SequenceAlphabet.Rna,
                "nucleotide" => SequenceAlphabet.IupacNucleotide,
                "protein" => SequenceAlphabet.Protein,
                "any" => SequenceAlphabet.Any,
                _ => throw new ArgumentException($"Invalid alphabet: {alphabet}. Use 'dna', 'rna', 'nucleotide', 'protein', or 'any'", nameof(alphabet))
            },
            PreserveCase = preserveCase,
            LegacySemicolonTitle = legacySemicolonTitle
        };

        var results = FastaParser.Parse(content, options)
            .Select(e => new FastaEntryResult(e.Id, e.Description, e.Sequence, e.Sequence.Length))
            .ToList();

        return new FastaParseResult(results, results.Count);
    }

    [McpServerTool(Name = "fasta_format", Title = "FASTA — Format", ReadOnly = true)]
    [Description("Format sequence(s) to FASTA string. Accepts ID, optional description, and sequence.")]
    public static FastaFormatResult FastaFormat(
        [Description("Sequence identifier")] string id,
        [Description("DNA sequence")] string sequence,
        [Description("Optional sequence description")] string? description = null,
        [Description("Line width for sequence wrapping (default: 80)")] int lineWidth = 80)
    {
        if (string.IsNullOrEmpty(id))
            throw new ArgumentException("ID cannot be null or empty", nameof(id));
        if (sequence is null)
            throw new ArgumentException("Sequence cannot be null", nameof(sequence));
        if (lineWidth < 1)
            throw new ArgumentException("Line width must be at least 1", nameof(lineWidth));

        var dnaSeq = new DnaSequence(sequence);
        var entry = new FastaEntry(id, description, dnaSeq);
        var fasta = FastaParser.ToFasta(new[] { entry }, lineWidth);

        return new FastaFormatResult(fasta.TrimEnd());
    }

    [McpServerTool(Name = "fasta_write", Title = "FASTA — Write to File", ReadOnly = false)]
    [Description("Write sequence(s) to a FASTA file. Creates or overwrites the file at specified path.")]
    public static FastaWriteResult FastaWrite(
        [Description("File path to write FASTA output")] string filePath,
        [Description("Sequence identifier")] string id,
        [Description("DNA sequence")] string sequence,
        [Description("Optional sequence description")] string? description = null,
        [Description("Line width for sequence wrapping (default: 80)")] int lineWidth = 80)
    {
        if (string.IsNullOrEmpty(filePath))
            throw new ArgumentException("File path cannot be null or empty", nameof(filePath));
        if (string.IsNullOrEmpty(id))
            throw new ArgumentException("ID cannot be null or empty", nameof(id));
        if (sequence is null)
            throw new ArgumentException("Sequence cannot be null", nameof(sequence));
        if (lineWidth < 1)
            throw new ArgumentException("Line width must be at least 1", nameof(lineWidth));

        var dnaSeq = new DnaSequence(sequence);
        var entry = new FastaEntry(id, description, dnaSeq);
        FastaParser.WriteFile(filePath, new[] { entry }, lineWidth);

        return new FastaWriteResult(filePath, 1, sequence.Length);
    }

    // ========================
    // FASTQ Tools
    // ========================

    private static QualityEncoding ParseQualityEncoding(string encoding, bool allowAuto = true)
        => encoding.ToLowerInvariant() switch
        {
            "phred33" => QualityEncoding.Phred33,
            "phred64" => QualityEncoding.Phred64,
            "solexa" => QualityEncoding.Solexa64,
            "auto" when allowAuto => QualityEncoding.Auto,
            _ => throw new ArgumentException(
                $"Invalid encoding: {encoding}. Use {(allowAuto ? "'phred33', 'phred64', 'solexa', or 'auto'" : "'phred33', 'phred64', or 'solexa'")}",
                nameof(encoding))
        };

    [McpServerTool(Name = "fastq_parse", Title = "FASTQ — Parse", ReadOnly = true)]
    [Description("Parse FASTQ format string into sequence entries with quality scores. Supports Phred+33, Phred+64 and Solexa+64 encodings.")]
    public static FastqParseResult FastqParse(
        [Description("FASTQ format content to parse")] string content,
        [Description("Quality encoding: 'phred33' (Sanger/Illumina 1.8+), 'phred64' (Illumina 1.3-1.7), 'solexa' (Solexa+64, pre-1.3; scores returned as Phred), or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        var results = records.Select(r => new FastqRecordResult(
            r.Id,
            r.Description,
            r.Sequence,
            r.QualityString,
            r.QualityScores.ToList(),
            r.Sequence.Length
        )).ToList();

        return new FastqParseResult(results, results.Count);
    }

    [McpServerTool(Name = "fastq_statistics", Title = "FASTQ — Statistics", ReadOnly = true)]
    [Description("Calculate quality statistics for FASTQ data. Returns read counts, quality metrics, and GC content (fraction of A/C/G/T/U bases; N excluded, as FastQC).")]
    public static FastqStatisticsResult FastqStatistics(
        [Description("FASTQ format content to analyze")] string content,
        [Description("Quality encoding: 'phred33' (Sanger/Illumina 1.8+), 'phred64' (Illumina 1.3-1.7), 'solexa' (Solexa+64, pre-1.3; scores returned as Phred), or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        var stats = FastqParser.CalculateStatistics(records);

        return new FastqStatisticsResult(
            stats.TotalReads,
            stats.TotalBases,
            stats.MeanReadLength,
            stats.MeanQuality,
            stats.MinReadLength,
            stats.MaxReadLength,
            stats.Q20Percentage,
            stats.Q30Percentage,
            stats.GcContent);
    }

    [McpServerTool(Name = "fastq_position_quality", Title = "FASTQ — Per-Position Quality", ReadOnly = true)]
    [Description("Per-position Phred quality distribution of the reads (mean, median, quartiles, 10th/90th percentile), as FastQC 'Per base sequence quality' with --nogroup.")]
    public static FastqPositionQualityResult FastqPositionQuality(
        [Description("FASTQ format content to analyze")] string content,
        [Description("Quality encoding: 'phred33', 'phred64', 'solexa', or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = FastqParser.Parse(content, ParseQualityEncoding(encoding)).ToList();
        // The parser already decoded to Phred (Solexa converted); hand the analyzer Phred+33 text.
        var positions = QualityScoreAnalyzer
            .CalculatePerPositionQualityDistribution(records.Select(r => FastqParser.EncodeQualityScores(r.QualityScores)))
            .Select(p => new FastqPositionResult(
                p.Position, p.Count, p.Mean, p.Median, p.LowerQuartile, p.UpperQuartile, p.Percentile10, p.Percentile90))
            .ToList();

        return new FastqPositionQualityResult(positions, records.Count);
    }

    [McpServerTool(Name = "fastq_combine_overlap", Title = "FASTQ — Combine Overlap", ReadOnly = true)]
    [Description("Combine two aligned, equally long overlap segments of a read pair (read 2 already reverse-complemented) into consensus bases and qualities with the FLASH rule.")]
    public static FastqCombineOverlapResult FastqCombineOverlap(
        [Description("Overlap bases of read 1")] string sequence1,
        [Description("Quality string of sequence1")] string quality1,
        [Description("Overlap bases of read 2, in read-1 orientation")] string sequence2,
        [Description("Quality string of sequence2")] string quality2,
        [Description("Quality encoding: 'phred33' (default), 'phred64', 'solexa', or 'auto'")] string encoding = "phred33")
    {
        if (string.IsNullOrEmpty(sequence1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence1));
        ArgumentNullException.ThrowIfNull(quality1);
        ArgumentNullException.ThrowIfNull(sequence2);
        ArgumentNullException.ThrowIfNull(quality2);

        var (sequence, quality) = QualityScoreAnalyzer.CombineOverlap(
            sequence1, quality1, sequence2, quality2, ParseQualityEncoding(encoding));

        return new FastqCombineOverlapResult(sequence, quality, sequence.Length);
    }

    [McpServerTool(Name = "fastq_filter", Title = "FASTQ — Filter by Quality", ReadOnly = true)]
    [Description("Filter FASTQ reads by minimum average quality score. Returns reads meeting the quality threshold.")]
    public static FastqFilterResult FastqFilter(
        [Description("FASTQ format content to filter")] string content,
        [Description("Minimum average quality score threshold (e.g., 20 or 30)")] double minQuality,
        [Description("Quality encoding: 'phred33' (Sanger/Illumina 1.8+), 'phred64' (Illumina 1.3-1.7), 'solexa' (Solexa+64, pre-1.3; scores returned as Phred), or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (minQuality < 0)
            throw new ArgumentException("Minimum quality must be non-negative", nameof(minQuality));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        var filtered = FastqParser.FilterByQuality(records, minQuality).ToList();

        var results = filtered.Select(r => new FastqRecordResult(
            r.Id,
            r.Description,
            r.Sequence,
            r.QualityString,
            r.QualityScores.ToList(),
            r.Sequence.Length
        )).ToList();

        return new FastqFilterResult(
            results,
            results.Count,
            records.Count,
            records.Count > 0 ? (double)results.Count / records.Count * 100 : 0);
    }

    [McpServerTool(Name = "fastq_detect_encoding", Title = "FASTQ — Detect Encoding", ReadOnly = true)]
    [Description("Detect quality score encoding from FASTQ quality string. Returns 'Phred33' (Sanger/Illumina 1.8+) or 'Phred64' (Illumina 1.3-1.7).")]
    public static FastqDetectEncodingResult FastqDetectEncoding(
        [Description("Quality string from FASTQ record")] string qualityString)
    {
        if (string.IsNullOrEmpty(qualityString))
            throw new ArgumentException("Quality string cannot be null or empty", nameof(qualityString));

        var encoding = FastqParser.DetectEncoding(qualityString);
        return new FastqDetectEncodingResult(
            encoding.ToString(),
            encoding == QualityEncoding.Phred33 ? 33 : 64);
    }

    [McpServerTool(Name = "fastq_encode_quality", Title = "FASTQ — Encode Quality", ReadOnly = true)]
    [Description("Encode Phred quality scores to a quality string.")]
    public static FastqEncodeQualityResult FastqEncodeQuality(
        [Description("List of Phred quality scores (clamped to 0-93 for phred33, 0-62 for phred64/solexa)")] List<int> scores,
        [Description("Quality encoding: 'phred33' (default), 'phred64', or 'solexa'")] string encoding = "phred33")
    {
        if (scores == null || scores.Count == 0)
            throw new ArgumentException("Scores cannot be null or empty", nameof(scores));

        var qualityEncoding = ParseQualityEncoding(encoding, allowAuto: false);

        var qualityString = FastqParser.EncodeQualityScores(scores, qualityEncoding);
        return new FastqEncodeQualityResult(qualityString, scores.Count);
    }

    [McpServerTool(Name = "fastq_phred_to_error", Title = "FASTQ — Phred to Error Rate", ReadOnly = true)]
    [Description("Convert Phred quality score to error probability. Formula: P = 10^(-Q/10).")]
    public static FastqPhredToErrorResult FastqPhredToError(
        [Description("Phred quality score")] int phredScore)
    {
        if (phredScore < 0)
            throw new ArgumentException("Phred score cannot be negative", nameof(phredScore));

        var errorProbability = FastqParser.PhredToErrorProbability(phredScore);
        return new FastqPhredToErrorResult(phredScore, errorProbability);
    }

    [McpServerTool(Name = "fastq_error_to_phred", Title = "FASTQ — Error to Phred Score", ReadOnly = true)]
    [Description("Convert error probability to Phred quality score. Formula: Q = -10 * log10(P).")]
    public static FastqErrorToPhredResult FastqErrorToPhred(
        [Description("Error probability (0-1)")] double errorProbability)
    {
        if (errorProbability < 0 || errorProbability > 1)
            throw new ArgumentException("Error probability must be between 0 and 1", nameof(errorProbability));

        var phredScore = FastqParser.ErrorProbabilityToPhred(errorProbability);
        return new FastqErrorToPhredResult(errorProbability, phredScore);
    }

    [McpServerTool(Name = "fastq_trim_quality", Title = "FASTQ — Trim by Quality", ReadOnly = true)]
    [Description("Trim low-quality bases from both ends of FASTQ reads (Trimmomatic LEADING + TRAILING). Removes end bases below the quality threshold; an N base counts as quality 0.")]
    public static FastqTrimQualityResult FastqTrimQuality(
        [Description("FASTQ format content to trim")] string content,
        [Description("Minimum quality score threshold (default: 20)")] int minQuality = 20,
        [Description("Quality encoding: 'phred33', 'phred64', 'solexa', or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (minQuality < 0)
            throw new ArgumentException("Minimum quality must be non-negative", nameof(minQuality));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        var trimmed = records.Select(r => FastqParser.TrimByQuality(r, minQuality)).ToList();

        var results = trimmed.Select(r => new FastqRecordResult(
            r.Id,
            r.Description,
            r.Sequence,
            r.QualityString,
            r.QualityScores.ToList(),
            r.Sequence.Length
        )).ToList();

        var originalBases = records.Sum(r => r.Sequence.Length);
        var trimmedBases = trimmed.Sum(r => r.Sequence.Length);

        return new FastqTrimQualityResult(
            results,
            results.Count,
            originalBases,
            trimmedBases,
            originalBases > 0 ? (double)(originalBases - trimmedBases) / originalBases * 100 : 0);
    }

    [McpServerTool(Name = "fastq_trim_adapter", Title = "FASTQ — Trim Adapter", ReadOnly = true)]
    [Description("Remove a 3' adapter and everything after it from FASTQ reads, as cutadapt -a ADAPTER -e errorRate -O minOverlap (error-tolerant; IUPAC wildcards in the adapter).")]
    public static FastqTrimAdapterResult FastqTrimAdapter(
        [Description("FASTQ format content to trim")] string content,
        [Description("Adapter sequence to remove")] string adapter,
        [Description("Minimum overlap length to consider a match (default: 5)")] int minOverlap = 5,
        [Description("Quality encoding: 'phred33', 'phred64', 'solexa', or 'auto' (default; never picks solexa)")] string encoding = "auto",
        [Description("Maximum error rate (cutadapt -e, default: 0.1); a value >= 1 is a number of errors; 0 = exact")] double errorRate = 0.1,
        [Description("Allow insertions and deletions (default: true; false = cutadapt --no-indels)")] bool indels = true)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (string.IsNullOrEmpty(adapter))
            throw new ArgumentException("Adapter cannot be null or empty", nameof(adapter));
        if (minOverlap < 1)
            throw new ArgumentException("Minimum overlap must be at least 1", nameof(minOverlap));
        if (!(errorRate >= 0))
            throw new ArgumentException("Error rate must not be negative", nameof(errorRate));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        var trimmed = records.Select(r => FastqParser.TrimAdapter(r, adapter, minOverlap, errorRate, indels)).ToList();

        var results = trimmed.Select(r => new FastqRecordResult(
            r.Id,
            r.Description,
            r.Sequence,
            r.QualityString,
            r.QualityScores.ToList(),
            r.Sequence.Length
        )).ToList();

        var readsWithAdapter = records.Zip(trimmed, (original, trim) => original.Sequence.Length != trim.Sequence.Length).Count(x => x);
        var originalBases = records.Sum(r => r.Sequence.Length);
        var trimmedBases = trimmed.Sum(r => r.Sequence.Length);

        return new FastqTrimAdapterResult(
            results,
            results.Count,
            readsWithAdapter,
            originalBases,
            trimmedBases);
    }

    [McpServerTool(Name = "fastq_format", Title = "FASTQ — Format", ReadOnly = true)]
    [Description("Format a single FASTQ record to string format.")]
    public static FastqFormatResult FastqFormat(
        [Description("Sequence identifier")] string id,
        [Description("DNA sequence")] string sequence,
        [Description("Quality string (same length as sequence)")] string qualityString,
        [Description("Optional sequence description")] string? description = null)
    {
        if (string.IsNullOrEmpty(id))
            throw new ArgumentException("ID cannot be null or empty", nameof(id));
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (string.IsNullOrEmpty(qualityString))
            throw new ArgumentException("Quality string cannot be null or empty", nameof(qualityString));
        if (sequence.Length != qualityString.Length)
            throw new ArgumentException("Sequence and quality string must have the same length");

        var record = new FastqRecord(
            id,
            description ?? "",
            sequence,
            qualityString,
            FastqParser.DecodeQualityScores(qualityString));

        var fastq = FastqParser.ToFastqString(record);
        return new FastqFormatResult(fastq.TrimEnd());
    }

    [McpServerTool(Name = "fastq_write", Title = "FASTQ — Write to File", ReadOnly = false)]
    [Description("Write FASTQ records to a file. Creates or overwrites the file at specified path.")]
    public static FastqWriteResult FastqWrite(
        [Description("File path to write FASTQ output")] string filePath,
        [Description("FASTQ format content to write")] string content,
        [Description("Quality encoding for parsing: 'phred33', 'phred64', 'solexa', or 'auto' (default; never picks solexa)")] string encoding = "auto")
    {
        if (string.IsNullOrEmpty(filePath))
            throw new ArgumentException("File path cannot be null or empty", nameof(filePath));
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var qualityEncoding = ParseQualityEncoding(encoding);

        var records = FastqParser.Parse(content, qualityEncoding).ToList();
        FastqParser.WriteToFile(filePath, records);

        var totalBases = records.Sum(r => r.Sequence.Length);
        return new FastqWriteResult(filePath, records.Count, totalBases);
    }

    // ========================
    // BED Tools
    // ========================

    [McpServerTool(Name = "bed_parse", Title = "BED — Parse", ReadOnly = true)]
    [Description("Parse BED format content into genomic region records (0-based, half-open). 'auto' takes the layout from the first data line's field count; 'bed3'..'bed6'/'bed12' read exactly that many BED fields and ignore further custom fields (e.g. 'bed6' for BED6+4 narrowPeak). Lines that break the BED spec (negative or non-integer coordinates, start > end, bad strand/thick/itemRgb/blocks) are skipped.")]
    public static BedParseResult BedParse(
        [Description("BED format content to parse")] string content,
        [Description("BED format: 'bed3', 'bed4', 'bed5', 'bed6', 'bed12', or 'auto' (default)")] string format = "auto",
        [Description("Apply the bedToBigBed score rule: skip lines whose score is not an integer 0-1000 (default: clamp integers, read other text as no score)")] bool strictScore = false)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var scoreRule = strictScore ? BedParser.BedScoreRule.Strict : BedParser.BedScoreRule.Lenient;
        var records = BedParser.Parse(content, ParseBedFormat(format), scoreRule).ToList();
        var results = records.Select(ToBedRecordResult).ToList();

        return new BedParseResult(results, results.Count);
    }

    [McpServerTool(Name = "bed_filter", Title = "BED — Filter", ReadOnly = true)]
    [Description("Filter BED records by chromosome, region, strand, length, or score. All filters are optional and can be combined. Chromosome names match exactly (case-sensitive).")]
    public static BedFilterResult BedFilter(
        [Description("BED format content to filter")] string content,
        [Description("Filter by chromosome name (e.g., 'chr1')")] string? chrom = null,
        [Description("Filter by region start position (requires chrom and regionEnd)")] long? regionStart = null,
        [Description("Filter by region end position (requires chrom and regionStart)")] long? regionEnd = null,
        [Description("Filter by strand: '+' or '-'")] string? strand = null,
        [Description("Filter by minimum feature length")] long? minLength = null,
        [Description("Filter by maximum feature length")] long? maxLength = null,
        [Description("Filter by minimum score")] int? minScore = null,
        [Description("Filter by maximum score")] int? maxScore = null,
        [Description("BED format of the content: 'bed3', 'bed4', 'bed5', 'bed6', 'bed12', or 'auto' (default)")] string format = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = BedParser.Parse(content, ParseBedFormat(format)).ToList();
        IEnumerable<BedParser.BedRecord> filtered = records;

        // Apply chromosome filter
        if (!string.IsNullOrEmpty(chrom))
        {
            filtered = BedParser.FilterByChrom(filtered, chrom);
        }

        // Apply region filter (requires both start and end)
        if (regionStart.HasValue && regionEnd.HasValue && !string.IsNullOrEmpty(chrom))
        {
            filtered = BedParser.FilterByRegion(filtered, chrom, regionStart.Value, regionEnd.Value);
        }

        // Apply strand filter
        if (!string.IsNullOrEmpty(strand))
        {
            if (strand != "+" && strand != "-")
                throw new ArgumentException("Strand must be '+' or '-'", nameof(strand));
            filtered = BedParser.FilterByStrand(filtered, strand[0]);
        }

        // Apply length filter
        if (minLength.HasValue || maxLength.HasValue)
        {
            filtered = BedParser.FilterByLength(filtered, minLength ?? 0, maxLength);
        }

        // Apply score filter
        if (minScore.HasValue || maxScore.HasValue)
        {
            filtered = BedParser.FilterByScore(filtered, minScore ?? 0, maxScore);
        }

        var results = filtered.Select(ToBedRecordResult).ToList();

        return new BedFilterResult(
            results,
            results.Count,
            records.Count,
            records.Count > 0 ? (double)results.Count / records.Count * 100 : 0);
    }

    [McpServerTool(Name = "bed_merge", Title = "BED — Merge Overlapping", ReadOnly = true)]
    [Description("Merge overlapping BED records into single intervals, like bedtools merge. Overlapping and book-ended (adjacent) features on the same chromosome are combined; results are BED3 intervals sorted by chromosome (ordinal) and start.")]
    public static BedMergeResult BedMerge(
        [Description("BED format content to merge")] string content,
        [Description("bedtools -d: merge features whose gap is at most this many bases (0 = overlapping or book-ended; -1 = only features that overlap)")] int maxDistance = 0,
        [Description("bedtools -s: merge only features on the same strand ('+' or '-'); features without a strand are left out")] bool strandSpecific = false,
        [Description("BED format of the content: 'bed3', 'bed4', 'bed5', 'bed6', 'bed12', or 'auto' (default)")] string format = "auto",
        [Description("Treat zero-length features as bedtools does (one base on each side)")] bool widenZeroLength = false)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = BedParser.Parse(content, ParseBedFormat(format)).ToList();
        var results = BedParser.MergeOverlapping(records, maxDistance, strandSpecific, widenZeroLength).Select(ToBedRecordResult).ToList();

        return new BedMergeResult(results, results.Count, records.Count);
    }

    [McpServerTool(Name = "bed_intersect", Title = "BED — Intersect", ReadOnly = true)]
    [Description("Find intersecting regions between two BED datasets, like bedtools intersect: one record per overlapping (A, B) pair with the overlapping part as coordinates and A's name, score and strand.")]
    public static BedIntersectResult BedIntersect(
        [Description("First BED format content (features to intersect)")] string contentA,
        [Description("Second BED format content (reference features)")] string contentB,
        [Description("bedtools -s: report overlaps only between features on the same strand ('+' or '-')")] bool sameStrand = false,
        [Description("BED format of both contents: 'bed3', 'bed4', 'bed5', 'bed6', 'bed12', or 'auto' (default)")] string format = "auto",
        [Description("Treat zero-length features as bedtools does (one base on each side)")] bool widenZeroLength = false)
    {
        if (string.IsNullOrEmpty(contentA))
            throw new ArgumentException("Content A cannot be null or empty", nameof(contentA));
        if (string.IsNullOrEmpty(contentB))
            throw new ArgumentException("Content B cannot be null or empty", nameof(contentB));

        var bedFormat = ParseBedFormat(format);
        var recordsA = BedParser.Parse(contentA, bedFormat).ToList();
        var recordsB = BedParser.Parse(contentB, bedFormat).ToList();
        var results = BedParser.Intersect(recordsA, recordsB, sameStrand, widenZeroLength).Select(ToBedRecordResult).ToList();

        return new BedIntersectResult(results, results.Count, recordsA.Count, recordsB.Count);
    }

    private static BedParser.BedFormat ParseBedFormat(string format) => format.ToLowerInvariant() switch
    {
        "bed3" => BedParser.BedFormat.BED3,
        "bed4" => BedParser.BedFormat.BED4,
        "bed5" => BedParser.BedFormat.BED5,
        "bed6" => BedParser.BedFormat.BED6,
        "bed12" => BedParser.BedFormat.BED12,
        "auto" => BedParser.BedFormat.Auto,
        _ => throw new ArgumentException($"Invalid format: {format}. Use 'bed3', 'bed4', 'bed5', 'bed6', 'bed12', or 'auto'", nameof(format))
    };

    private static BedRecordResult ToBedRecordResult(BedParser.BedRecord r) => new(
        r.Chrom,
        r.ChromStart,
        r.ChromEnd,
        r.Length,
        r.Name,
        r.Score,
        r.Strand?.ToString(),
        r.ThickStart,
        r.ThickEnd,
        r.ItemRgb,
        r.BlockCount,
        r.BlockSizes?.ToList(),
        r.BlockStarts?.ToList());

    // ========================
    // VCF Tools
    // ========================

    private static VcfRecordResult ToVcfRecordResult(VcfParser.VcfRecord r) => new(
        r.Chrom,
        r.Pos,
        r.Id,
        r.Ref,
        r.Alt.ToList(),
        r.Qual,
        r.Filter.ToList(),
        r.Info.ToDictionary(kv => kv.Key, kv => kv.Value),
        VcfParser.ClassifyVariant(r).ToString());

    [McpServerTool(Name = "vcf_parse", Title = "VCF — Parse", ReadOnly = true)]
    [Description("Parse VCF (Variant Call Format) content into variant records. Returns chromosome, position, reference/alternate alleles, quality, and filter status.")]
    public static VcfParseResult VcfParse(
        [Description("VCF format content to parse")] string content,
        [Description("Also return infoValues: each INFO value list split at ',' and percent-decoded, '.' as null (VCF 4.3; default: false)")] bool decodeValues = false)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = VcfParser.Parse(content).ToList();
        var results = records.Select(r => ToVcfRecordResult(r) with
        {
            InfoValues = decodeValues
                ? r.Info.Keys.ToDictionary(k => k, k => VcfParser.GetInfoValues(r, k)!.ToList())
                : null
        }).ToList();

        return new VcfParseResult(results, results.Count);
    }

    [McpServerTool(Name = "vcf_validate", Title = "VCF — Validate", ReadOnly = true)]
    [Description("Check VCF content against VCF 4.3 and the version rules of 4.1-4.5: file (not empty, no byte order mark, final line separator), header (##fileformat, meta-information lines, required attributes, unique IDs, reserved key definitions of the declared version, assembly/pedigreeDB URLs, META/SAMPLE/PEDIGREE, ALT SV type prefixes, #CHROM line) and data lines (columns, sorted contiguous CHROM/POS, REF/ALT, INFO/FORMAT/FILTER declarations, Number and Type, genotypes, GP/CNP in 0..1), plus EBI vcf-validator record rules (no repeated or ALT=REF allele, no repeated variant, AF in 0..1, INFO CIGAR syntax) SVTYPE values, SVLEN length and sign before 4.4, AA characters, END (IMPRECISE=0; in 4.5 the longest allele), VCF 4.5 reserved definitions and local alleles, and, from VCFv4.4, the SVLEN, SVCLAIM, confidence-interval, tandem-repeat and PSL/PSO/PSQ rules. Reports each violation and whether htslib rejects the line.")]
    public static VcfValidateResult VcfValidate(
        [Description("VCF format content to validate")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var diagnostics = VcfParser.Validate(content)
            .Select(d => new VcfDiagnosticResult(d.Line, d.Kind.ToString(), d.Field, d.SampleIndex, d.RejectedByHtslib, d.Message))
            .ToList();

        return new VcfValidateResult(diagnostics.Count == 0, diagnostics.Count, diagnostics);
    }

    [McpServerTool(Name = "vcf_statistics", Title = "VCF — Statistics", ReadOnly = true)]
    [Description("Calculate statistics for VCF variants. Returns counts by variant type, chromosome distribution, and quality metrics.")]
    public static VcfStatisticsResult VcfStatistics(
        [Description("VCF format content to analyze")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = VcfParser.Parse(content).ToList();
        var stats = VcfParser.CalculateStatistics(records);

        return new VcfStatisticsResult(
            stats.TotalVariants,
            stats.SnpCount,
            stats.IndelCount,
            stats.ComplexCount,
            stats.PassingCount,
            stats.ChromosomeCounts.ToDictionary(kv => kv.Key, kv => kv.Value),
            stats.MeanQuality);
    }

    [McpServerTool(Name = "vcf_filter", Title = "VCF — Filter", ReadOnly = true)]
    [Description("Filter VCF variants by type, quality, chromosome or region, or PASS status.")]
    public static VcfFilterResult VcfFilter(
        [Description("VCF format content to filter")] string content,
        [Description("Filter by variant type (any ALT allele): 'snp', 'mnp', 'indel', 'insertion', 'deletion', 'complex', 'symbolic'")] string? variantType = null,
        [Description("Filter by chromosome name")] string? chrom = null,
        [Description("Minimum quality score")] double? minQuality = null,
        [Description("Only include PASS variants")] bool passOnly = false,
        [Description("Region start (1-based, inclusive); requires chrom")] int? start = null,
        [Description("Region end (1-based, inclusive); requires chrom")] int? end = null,
        [Description("How start/end select records, as bcftools --regions-overlap: 'record' (default, the record's span overlaps), 'pos' (POS inside), 'variant' (overlap after the bases shared by REF and all ALTs)")] string regionsOverlap = "record")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = VcfParser.Parse(content).ToList();
        IEnumerable<VcfParser.VcfRecord> filtered = records;

        // Filter by region
        if (start.HasValue || end.HasValue)
        {
            if (string.IsNullOrEmpty(chrom))
                throw new ArgumentException("start and end require chrom", nameof(chrom));

            var overlap = regionsOverlap?.ToLowerInvariant() switch
            {
                "pos" or "0" => VcfParser.VcfRegionOverlap.Position,
                null or "record" or "1" => VcfParser.VcfRegionOverlap.Record,
                "variant" or "2" => VcfParser.VcfRegionOverlap.Variant,
                _ => throw new ArgumentException($"Invalid regionsOverlap: {regionsOverlap}. Use 'pos', 'record' or 'variant'", nameof(regionsOverlap))
            };
            filtered = VcfParser.FilterByRegion(filtered, chrom, start ?? 0, end ?? int.MaxValue, overlap);
        }

        // Filter by variant type
        if (!string.IsNullOrEmpty(variantType))
        {
            filtered = variantType.ToLowerInvariant() switch
            {
                "snp" => VcfParser.FilterSNPs(filtered),
                "indel" => VcfParser.FilterIndels(filtered),
                "mnp" => VcfParser.FilterByType(filtered, VcfParser.VariantType.MNP),
                "symbolic" => VcfParser.FilterByType(filtered, VcfParser.VariantType.Symbolic),
                "insertion" => VcfParser.FilterByType(filtered, VcfParser.VariantType.Insertion),
                "deletion" => VcfParser.FilterByType(filtered, VcfParser.VariantType.Deletion),
                "complex" => VcfParser.FilterByType(filtered, VcfParser.VariantType.Complex),
                _ => throw new ArgumentException($"Invalid variant type: {variantType}. Use 'snp', 'mnp', 'indel', 'insertion', 'deletion', 'complex', or 'symbolic'", nameof(variantType))
            };
        }

        // Filter by chromosome
        if (!string.IsNullOrEmpty(chrom))
        {
            filtered = VcfParser.FilterByChrom(filtered, chrom);
        }

        // Filter by quality
        if (minQuality.HasValue)
        {
            filtered = VcfParser.FilterByQuality(filtered, minQuality.Value);
        }

        // Filter PASS only
        if (passOnly)
        {
            filtered = VcfParser.FilterPassing(filtered);
        }

        var filteredList = filtered.ToList();
        var results = filteredList.Select(ToVcfRecordResult).ToList();

        return new VcfFilterResult(
            results,
            results.Count,
            records.Count,
            records.Count > 0 ? (double)results.Count / records.Count * 100 : 0);
    }

    [McpServerTool(Name = "vcf_classify", Title = "VCF — Classify Variant Type", ReadOnly = true)]
    [Description("Classify a REF/ALT allele pair as htslib does (shared leading/trailing bases ignored). Returns SNP, MNP, Insertion, Deletion, Complex, Symbolic, Reference (no variation), or Unknown.")]
    public static VcfClassifyResult VcfClassify(
        [Description("Reference allele")] string refAllele,
        [Description("Alternate allele")] string altAllele)
    {
        if (string.IsNullOrEmpty(refAllele))
            throw new ArgumentException("Reference allele cannot be null or empty", nameof(refAllele));
        if (string.IsNullOrEmpty(altAllele))
            throw new ArgumentException("Alternate allele cannot be null or empty", nameof(altAllele));

        // Create a minimal record for classification
        var record = new VcfParser.VcfRecord(
            "chr1", 1, ".", refAllele, new[] { altAllele }, null, Array.Empty<string>(),
            new Dictionary<string, string>());

        var variantType = VcfParser.ClassifyVariant(record);
        var length = VcfParser.GetVariantLength(record);

        return new VcfClassifyResult(variantType.ToString(), refAllele.Length, altAllele.Length, length);
    }

    [McpServerTool(Name = "vcf_is_snp", Title = "VCF — Is SNP", ReadOnly = true)]
    [Description("Check if a variant is a SNP (Single Nucleotide Polymorphism).")]
    public static VcfIsSNPResult VcfIsSNP(
        [Description("Reference allele")] string refAllele,
        [Description("Alternate allele")] string altAllele)
    {
        if (string.IsNullOrEmpty(refAllele))
            throw new ArgumentException("Reference allele cannot be null or empty", nameof(refAllele));
        if (string.IsNullOrEmpty(altAllele))
            throw new ArgumentException("Alternate allele cannot be null or empty", nameof(altAllele));

        var record = new VcfParser.VcfRecord(
            "chr1", 1, ".", refAllele, new[] { altAllele }, null, Array.Empty<string>(),
            new Dictionary<string, string>());

        var isSNP = VcfParser.IsSNP(record);
        return new VcfIsSNPResult(isSNP, refAllele, altAllele);
    }

    [McpServerTool(Name = "vcf_is_indel", Title = "VCF — Is Indel", ReadOnly = true)]
    [Description("Check if a variant is an indel (insertion or deletion).")]
    public static VcfIsIndelResult VcfIsIndel(
        [Description("Reference allele")] string refAllele,
        [Description("Alternate allele")] string altAllele)
    {
        if (string.IsNullOrEmpty(refAllele))
            throw new ArgumentException("Reference allele cannot be null or empty", nameof(refAllele));
        if (string.IsNullOrEmpty(altAllele))
            throw new ArgumentException("Alternate allele cannot be null or empty", nameof(altAllele));

        var record = new VcfParser.VcfRecord(
            "chr1", 1, ".", refAllele, new[] { altAllele }, null, Array.Empty<string>(),
            new Dictionary<string, string>());

        var isIndel = VcfParser.IsIndel(record);
        var variantType = VcfParser.ClassifyVariant(record);
        var isInsertion = variantType == VcfParser.VariantType.Insertion;
        var isDeletion = variantType == VcfParser.VariantType.Deletion;

        return new VcfIsIndelResult(isIndel, isInsertion, isDeletion, refAllele, altAllele);
    }

    [McpServerTool(Name = "vcf_variant_length", Title = "VCF — Variant Length", ReadOnly = true)]
    [Description("Get the length difference of a variant (absolute difference between ref and alt lengths).")]
    public static VcfVariantLengthResult VcfVariantLength(
        [Description("Reference allele")] string refAllele,
        [Description("Alternate allele")] string altAllele)
    {
        if (string.IsNullOrEmpty(refAllele))
            throw new ArgumentException("Reference allele cannot be null or empty", nameof(refAllele));
        if (string.IsNullOrEmpty(altAllele))
            throw new ArgumentException("Alternate allele cannot be null or empty", nameof(altAllele));

        var record = new VcfParser.VcfRecord(
            "chr1", 1, ".", refAllele, new[] { altAllele }, null, Array.Empty<string>(),
            new Dictionary<string, string>());

        var length = VcfParser.GetVariantLength(record);
        return new VcfVariantLengthResult(length, refAllele.Length, altAllele.Length);
    }

    [McpServerTool(Name = "vcf_is_hom_ref", Title = "VCF — Is Homozygous Reference", ReadOnly = true)]
    [Description("Check if a genotype is homozygous reference: every allele called and 0, any ploidy (0, 0/0, 0|0, 0/0/0).")]
    public static VcfGenotypeCheckResult VcfIsHomRef(
        [Description("Genotype string (e.g., '0/0', '0/1', '1/1')")] string genotype)
    {
        if (string.IsNullOrEmpty(genotype))
            throw new ArgumentException("Genotype cannot be null or empty", nameof(genotype));

        var isHomRef = VcfParser.IsHomRefGenotype(genotype);
        return new VcfGenotypeCheckResult(isHomRef, genotype, "HomozygousReference");
    }

    [McpServerTool(Name = "vcf_is_hom_alt", Title = "VCF — Is Homozygous Alternate", ReadOnly = true)]
    [Description("Check if a genotype is homozygous alternate: every allele called and the same ALT, any ploidy (1, 1/1, 2|2).")]
    public static VcfGenotypeCheckResult VcfIsHomAlt(
        [Description("Genotype string (e.g., '0/0', '0/1', '1/1')")] string genotype)
    {
        if (string.IsNullOrEmpty(genotype))
            throw new ArgumentException("Genotype cannot be null or empty", nameof(genotype));

        var isHomAlt = VcfParser.IsHomAltGenotype(genotype);

        return new VcfGenotypeCheckResult(isHomAlt, genotype, "HomozygousAlternate");
    }

    [McpServerTool(Name = "vcf_is_het", Title = "VCF — Is Heterozygous", ReadOnly = true)]
    [Description("Check if a genotype is heterozygous: at least two different alleles; false if any allele is missing (.).")]
    public static VcfGenotypeCheckResult VcfIsHet(
        [Description("Genotype string (e.g., '0/0', '0/1', '1/1')")] string genotype)
    {
        if (string.IsNullOrEmpty(genotype))
            throw new ArgumentException("Genotype cannot be null or empty", nameof(genotype));

        var isHet = VcfParser.IsHetGenotype(genotype);

        return new VcfGenotypeCheckResult(isHet, genotype, "Heterozygous");
    }

    [McpServerTool(Name = "vcf_has_flag", Title = "VCF — Has Info Flag", ReadOnly = true)]
    [Description("Check if a VCF INFO field flag is present.")]
    public static VcfHasFlagResult VcfHasFlag(
        [Description("VCF format content")] string content,
        [Description("INFO field flag name to check")] string flag)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (string.IsNullOrEmpty(flag))
            throw new ArgumentException("Flag cannot be null or empty", nameof(flag));

        var records = VcfParser.Parse(content).ToList();
        var recordsWithFlag = records.Where(r => VcfParser.HasInfoFlag(r, flag)).ToList();

        return new VcfHasFlagResult(
            flag,
            recordsWithFlag.Count,
            records.Count,
            records.Count > 0 ? (double)recordsWithFlag.Count / records.Count * 100 : 0);
    }

    [McpServerTool(Name = "vcf_write", Title = "VCF — Write to File", ReadOnly = false)]
    [Description("Write VCF records to a file. Creates or overwrites the file at specified path.")]
    public static VcfWriteResult VcfWrite(
        [Description("File path to write VCF output")] string filePath,
        [Description("VCF format content to write")] string content)
    {
        if (string.IsNullOrEmpty(filePath))
            throw new ArgumentException("File path cannot be null or empty", nameof(filePath));
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var (header, records) = VcfParser.ParseWithHeader(content);
        var recordsList = records.ToList();
        VcfParser.WriteToFile(filePath, recordsList, header);

        return new VcfWriteResult(filePath, recordsList.Count);
    }

    // ========================
    // GFF/GTF Tools
    // ========================

    private static GffParser.GffFormat ParseGffFormat(string format) => format.ToLowerInvariant() switch
    {
        "gff3" => GffParser.GffFormat.GFF3,
        "gtf" => GffParser.GffFormat.GTF,
        "gff2" => GffParser.GffFormat.GFF2,
        "auto" => GffParser.GffFormat.Auto,
        _ => throw new ArgumentException($"Invalid format: {format}. Use 'gff3', 'gtf', 'gff2', or 'auto'", nameof(format))
    };

    private static GffRecordResult ToGffRecordResult(GffParser.GffRecord r)
    {
        var target = GffParser.GetTarget(r);
        return new GffRecordResult(
            r.Seqid,
            r.Source,
            r.Type,
            r.Start,
            r.End,
            r.End - r.Start + 1,
            r.Score,
            r.Strand.ToString(),
            r.Phase,
            r.Attributes.ToDictionary(kv => kv.Key, kv => kv.Value),
            GffParser.GetGeneName(r))
        {
            Target = target is { } t
                ? new GffTargetResult(t.TargetId, t.Start, t.End, t.Strand?.ToString())
                : null,
            Gap = GffParser.GetGap(r)?.Select(o => new GffGapOperationResult(o.Code.ToString(), o.Length)).ToList(),
            GapBlocks = GffParser.GetGapBlocks(r)?.Select(b => new GffGapBlockResult(
                b.Code.ToString(), b.Length, b.ReferenceStart, b.ReferenceEnd, b.TargetStart, b.TargetEnd)).ToList()
        };
    }

    private static SequenceAlphabet ParseSequenceAlphabet(string alphabet) => alphabet.ToLowerInvariant() switch
    {
        "nucleotide" => SequenceAlphabet.IupacNucleotide,
        "protein" => SequenceAlphabet.Protein,
        "any" => SequenceAlphabet.Any,
        _ => throw new ArgumentException($"Invalid sequenceAlphabet: {alphabet}. Use 'nucleotide', 'protein', or 'any'", nameof(alphabet))
    };

    [McpServerTool(Name = "gff_document", Title = "GFF — Parse Document", ReadOnly = true)]
    [Description("Parse a whole GFF3 document: version, ##sequence-region lines, other ## directives, feature records (with Target/Gap), comment and ### lines with their positions, and the ##FASTA sequences.")]
    public static GffDocumentResult GffDocumentParse(
        [Description("GFF document content")] string content,
        [Description("Format: 'gff3', 'gtf', 'gff2', or 'auto' (default)")] string format = "auto",
        [Description("Alphabet of the ##FASTA sequences: 'nucleotide' (IUPAC, default), 'protein', or 'any'")] string sequenceAlphabet = "nucleotide")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var document = GffParser.ParseDocument(content, ParseGffFormat(format), ParseSequenceAlphabet(sequenceAlphabet));

        return new GffDocumentResult(
            document.Version,
            document.SequenceRegions.Select(r => new GffSequenceRegionResult(r.Seqid, r.Start, r.End)).ToList(),
            document.Directives.ToList(),
            document.Records.Select(ToGffRecordResult).ToList(),
            document.Comments.Select(c => new GffCommentResult(c.RecordIndex, c.Text)).ToList(),
            document.Sequences.Select(f => new GffSequenceResult(f.Id, f.Description, f.Sequence, f.Sequence.Length)).ToList(),
            document.Records.Count)
        {
            DirectivePositions = document.DirectivePositions
                .Select(d => new GffDirectiveResult(d.RecordIndex, d.CommentIndex, d.Text)).ToList()
        };
    }

    [McpServerTool(Name = "gff_convert", Title = "GFF — Convert / Rewrite", ReadOnly = true)]
    [Description("Rewrite GFF/GTF content as GFF3, GTF or GFF2 text. GTF gene_id/transcript_id are derived from the GFF3 ID/Parent hierarchy as gffread -T does. GFF3 output keeps comments, ## directives (at their positions) and ##FASTA; GTF and GFF2 output holds the records only, unless keepDocumentLines is set.")]
    public static GffConvertResult GffConvert(
        [Description("GFF/GTF content to convert")] string content,
        [Description("Output format: 'gff3', 'gtf', or 'gff2'")] string outputFormat,
        [Description("Input format: 'gff3', 'gtf', 'gff2', or 'auto' (default)")] string format = "auto",
        [Description("Alphabet of the ##FASTA sequences: 'nucleotide' (IUPAC, default), 'protein', or 'any'")] string sequenceAlphabet = "nucleotide",
        [Description("GTF/GFF2 output: also keep comment and ## lines (and, for GFF2, the sequences as ##DNA/##Protein blocks). Default false, as gffread.")] bool keepDocumentLines = false)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var output = outputFormat?.ToLowerInvariant() switch
        {
            "gff3" => GffParser.GffFormat.GFF3,
            "gtf" => GffParser.GffFormat.GTF,
            "gff2" => GffParser.GffFormat.GFF2,
            _ => throw new ArgumentException($"Invalid outputFormat: {outputFormat}. Use 'gff3', 'gtf', or 'gff2'", nameof(outputFormat))
        };

        var document = GffParser.ParseDocument(content, ParseGffFormat(format), ParseSequenceAlphabet(sequenceAlphabet));
        using var writer = new StringWriter { NewLine = "\n" };
        if (output == GffParser.GffFormat.GFF3)
        {
            GffParser.WriteDocument(writer, document);
        }
        else if (keepDocumentLines)
        {
            // GTF has no sequence section, so the ##FASTA sequences are left out of GTF output.
            GffParser.WriteDocument(writer, output == GffParser.GffFormat.GTF
                ? document with { Sequences = Array.Empty<FastaRecord>() }
                : document, output);
        }
        else
        {
            GffParser.WriteToStream(writer, document.Records, output);
        }

        // FASTA lines come from the FASTA writer, which uses the platform newline.
        string text = writer.ToString().Replace("\r\n", "\n", StringComparison.Ordinal);
        int lines = text.Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .TakeWhile(l => l != "##FASTA")
            .Count(l => !l.StartsWith('#'));

        return new GffConvertResult(text, output.ToString().ToLowerInvariant(), lines);
    }

    [McpServerTool(Name = "gff_parse", Title = "GFF — Parse", ReadOnly = true)]
    [Description("Parse GFF3/GTF format content into feature records. Supports GFF3, GTF, and GFF2 formats for gene annotations. Target and Gap attributes are also returned parsed, and Gap also as reference/target coordinate blocks (gapBlocks).")]
    public static GffParseResult GffParse(
        [Description("GFF/GTF format content to parse")] string content,
        [Description("Format: 'gff3', 'gtf', 'gff2', or 'auto' (default)")] string format = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var gffFormat = ParseGffFormat(format);

        var records = GffParser.Parse(content, gffFormat).ToList();
        var results = records.Select(ToGffRecordResult).ToList();

        return new GffParseResult(results, results.Count);
    }

    [McpServerTool(Name = "gff_statistics", Title = "GFF — Statistics", ReadOnly = true)]
    [Description("Calculate statistics for GFF/GTF annotations. Returns feature type counts, sequence IDs, and gene/exon counts.")]
    public static GffStatisticsResult GffStatistics(
        [Description("GFF/GTF format content to analyze")] string content,
        [Description("Format: 'gff3', 'gtf', 'gff2', or 'auto' (default)")] string format = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var gffFormat = ParseGffFormat(format);

        var records = GffParser.Parse(content, gffFormat).ToList();
        var stats = GffParser.CalculateStatistics(records);

        return new GffStatisticsResult(
            stats.TotalFeatures,
            stats.FeatureTypeCounts.ToDictionary(kv => kv.Key, kv => kv.Value),
            stats.SequenceIds.ToList(),
            stats.Sources.ToList(),
            stats.GeneCount,
            stats.ExonCount);
    }

    [McpServerTool(Name = "gff_filter", Title = "GFF — Filter", ReadOnly = true)]
    [Description("Filter GFF/GTF records by feature type, sequence ID, or genomic region.")]
    public static GffFilterResult GffFilter(
        [Description("GFF/GTF format content to filter")] string content,
        [Description("Filter by feature type (e.g., 'gene', 'exon', 'CDS')")] string? featureType = null,
        [Description("Filter by sequence ID (chromosome/contig name)")] string? seqid = null,
        [Description("Filter by region start position (requires seqid and regionEnd)")] int? regionStart = null,
        [Description("Filter by region end position (requires seqid and regionStart)")] int? regionEnd = null,
        [Description("Format: 'gff3', 'gtf', 'gff2', or 'auto' (default)")] string format = "auto")
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var gffFormat = ParseGffFormat(format);

        if (regionStart.HasValue != regionEnd.HasValue || (regionStart.HasValue && string.IsNullOrEmpty(seqid)))
            throw new ArgumentException("A region filter needs seqid, regionStart and regionEnd together", nameof(regionStart));

        var records = GffParser.Parse(content, gffFormat).ToList();
        IEnumerable<GffParser.GffRecord> filtered = records;

        // Filter by feature type
        if (!string.IsNullOrEmpty(featureType))
        {
            filtered = GffParser.FilterByType(filtered, featureType);
        }

        // Filter by sequence ID
        if (!string.IsNullOrEmpty(seqid))
        {
            filtered = GffParser.FilterBySeqid(filtered, seqid);
        }

        // Filter by region (seqid and both start/end, checked above)
        if (regionStart.HasValue && regionEnd.HasValue)
        {
            filtered = GffParser.FilterByRegion(filtered, seqid!, regionStart.Value, regionEnd.Value);
        }

        var filteredList = filtered.ToList();
        var results = filteredList.Select(ToGffRecordResult).ToList();

        return new GffFilterResult(
            results,
            results.Count,
            records.Count,
            records.Count > 0 ? (double)results.Count / records.Count * 100 : 0);
    }

    // ========================
    // GenBank Tools
    // ========================

    [McpServerTool(Name = "genbank_parse", Title = "GenBank — Parse", ReadOnly = true)]
    [Description("Parse GenBank flat file format into structured records. Returns locus info, definition, accession, features, and sequence.")]
    public static GenBankParseResult GenBankParse(
        [Description("GenBank format content to parse")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = GenBankParser.Parse(content).ToList();
        var results = records.Select(r => new GenBankRecordResult(
            r.Locus,
            r.SequenceLength,
            r.MoleculeType,
            r.Topology,
            r.Division,
            r.Date?.ToString("yyyy-MM-dd"),
            r.Definition,
            r.Accession,
            r.Version,
            r.Keywords.ToList(),
            r.Organism,
            r.Taxonomy,
            r.Features.Select(ToFeatureResult).ToList(),
            r.Sequence.Length,
            r.Sequence
        )
        {
            Accessions = r.Accessions.ToList(),
            DbLinks = r.DbLinks.ToList(),
            Comment = r.Comment,
            LengthUnit = r.LengthUnit,
            Contig = r.Contig,
            Diagnostics = r.Diagnostics.Select(d => d.Message).ToList()
        }).ToList();

        return new GenBankParseResult(results, results.Count);
    }

    [McpServerTool(Name = "genbank_features", Title = "GenBank — Extract Features", ReadOnly = true)]
    [Description("Extract features from GenBank records by feature type (gene, CDS, mRNA, etc.).")]
    public static GenBankFeaturesResult GenBankFeatures(
        [Description("GenBank format content to parse")] string content,
        [Description("Feature type to extract (e.g., 'gene', 'CDS', 'mRNA', 'exon')")] string? featureType = null)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = GenBankParser.Parse(content).ToList();
        var allFeatures = new List<GenBankFeatureResult>();

        foreach (var record in records)
        {
            IEnumerable<GenBankParser.Feature> features = record.Features;

            if (!string.IsNullOrEmpty(featureType))
            {
                features = GenBankParser.GetFeatures(record, featureType);
            }

            allFeatures.AddRange(features.Select(ToFeatureResult));
        }

        // Count by feature type
        var featureTypeCounts = allFeatures
            .GroupBy(f => f.Key)
            .ToDictionary(g => g.Key, g => g.Count());

        return new GenBankFeaturesResult(allFeatures, allFeatures.Count, featureTypeCounts);
    }

    private static GenBankFeatureResult ToFeatureResult(GenBankParser.Feature f) => new(
        f.Key,
        f.Location.Start,
        f.Location.End,
        f.Location.IsComplement,
        f.Location.IsJoin,
        f.Location.RawLocation,
        f.Qualifiers.ToDictionary(kv => kv.Key, kv => kv.Value))
    {
        QualifierValues = f.QualifierValues.ToDictionary(kv => kv.Key, kv => kv.Value.ToList())
    };

    [McpServerTool(Name = "genbank_statistics", Title = "GenBank — Statistics", ReadOnly = true)]
    [Description("Calculate statistics for GenBank records. Returns counts of records, features, and sequence lengths.")]
    public static GenBankStatisticsResult GenBankStatistics(
        [Description("GenBank format content to analyze")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = GenBankParser.Parse(content).ToList();

        var featureTypeCounts = records
            .SelectMany(r => r.Features)
            .GroupBy(f => f.Key)
            .ToDictionary(g => g.Key, g => g.Count());

        var moleculeTypes = records
            .Select(r => r.MoleculeType)
            .Where(m => !string.IsNullOrEmpty(m))
            .Distinct()
            .ToList();

        var divisions = records
            .Select(r => r.Division)
            .Where(d => !string.IsNullOrEmpty(d))
            .Distinct()
            .ToList();

        var totalSequenceLength = records.Sum(r => r.SequenceLength);
        var totalFeatures = records.Sum(r => r.Features.Count);
        var geneCount = records.Sum(r => GenBankParser.GetGenes(r).Count());
        var cdsCount = records.Sum(r => GenBankParser.GetCDS(r).Count());

        return new GenBankStatisticsResult(
            records.Count,
            totalFeatures,
            totalSequenceLength,
            featureTypeCounts,
            moleculeTypes,
            divisions,
            geneCount,
            cdsCount);
    }

    [McpServerTool(Name = "genbank_parse_location", Title = "GenBank — Parse Location", ReadOnly = true)]
    [Description("Parse a GenBank feature location string into its components. Handles simple ranges, complement, join, and complex locations.")]
    public static GenBankLocationResult GenBankParseLocation(
        [Description("Feature location string (e.g., '100..200', 'complement(100..200)', 'join(100..200,300..400)')")] string locationString)
    {
        if (string.IsNullOrEmpty(locationString))
            throw new ArgumentException("Location string cannot be null or empty", nameof(locationString));

        var location = GenBankParser.ParseLocation(locationString);

        // A between-site ("n^m") covers no base; a malformed location has no parts at all.
        bool isBetween = location.Segments.Count > 0 && location.Segments.All(s => s.IsBetween);
        var parts = location.Parts.Select(p => new LocationPartResult(p.Start, p.End,
            location.Segments.Any(s => s.IsBetween && s.Start == p.Start && s.End == p.End) ? 0 : p.End - p.Start + 1)).ToList();

        return new GenBankLocationResult(
            location.Start,
            location.End,
            isBetween || location.Parts.Count == 0 ? 0 : location.End - location.Start + 1,
            location.IsComplement,
            location.IsJoin,
            parts,
            location.RawLocation)
        {
            IsOrder = location.IsOrder,
            Is5PrimePartial = location.Is5PrimePartial,
            Is3PrimePartial = location.Is3PrimePartial,
            Segments = location.Segments.Select(s => new LocationSegmentResult(
                s.Start, s.End, s.IsComplement, s.Accession, s.Version, s.IsBetween)).ToList()
        };
    }

    [McpServerTool(Name = "genbank_extract_sequence", Title = "GenBank — Extract Sequence", ReadOnly = true)]
    [Description("Extract a subsequence from a GenBank record based on a feature location string. Handles complement and join locations.")]
    public static GenBankExtractSequenceResult GenBankExtractSequence(
        [Description("GenBank format content")] string content,
        [Description("Feature location string (e.g., '100..200', 'complement(100..200)', 'join(100..200,300..400)')")] string locationString)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (string.IsNullOrEmpty(locationString))
            throw new ArgumentException("Location string cannot be null or empty", nameof(locationString));

        var records = GenBankParser.Parse(content).ToList();
        if (records.Count == 0)
            throw new ArgumentException("No GenBank records found in content", nameof(content));

        var record = records[0];
        var location = GenBankParser.ParseLocation(locationString);
        if (location.Segments.Count == 0)
            throw new ArgumentException($"Invalid feature location '{locationString}'", nameof(locationString));
        if (location.Segments.Any(s => s.Accession is not null))
            throw new ArgumentException(
                $"Location '{locationString}' refers to another entry, which this tool cannot fetch",
                nameof(locationString));
        var sequence = GenBankParser.ExtractSequence(record, location);

        return new GenBankExtractSequenceResult(
            sequence,
            sequence.Length,
            location.IsComplement,
            location.IsJoin,
            locationString);
    }

    [McpServerTool(Name = "contig_assemble", Title = "GenBank / EMBL — Assemble CON Record", ReadOnly = true)]
    [Description("Build the sequence of GenBank CONTIG / EMBL CO records (join of accession.version spans, complement, gaps) from the referenced sequences supplied as FASTA. No network access; a missing or short entry is an error.")]
    public static ContigAssembleResult ContigAssemble(
        [Description("GenBank or EMBL flat file content holding CON records")] string content,
        [Description("FASTA of the referenced entries; each ID is the name used in CONTIG/CO, e.g. 'AB000001.1'")] string referencesFasta,
        [Description("Flat file format: 'genbank', 'embl', or 'auto' (default)")] string format = "auto",
        [Description("Number of N written for gap(), which states no length (required only then)")] int? unknownGapLength = null)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));
        if (string.IsNullOrEmpty(referencesFasta))
            throw new ArgumentException("Referenced sequences cannot be null or empty", nameof(referencesFasta));
        if (unknownGapLength is < 0)
            throw new ArgumentException("unknownGapLength must not be negative", nameof(unknownGapLength));

        var references = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var entry in FastaParser.Parse(referencesFasta, SequenceAlphabet.IupacNucleotide))
        {
            if (!references.TryAdd(entry.Id, entry.Sequence))
                throw new ArgumentException($"Referenced sequence {entry.Id} is given twice.", nameof(referencesFasta));
        }

        string? Resolve(string accession, int? version) =>
            references.GetValueOrDefault(version is { } v ? $"{accession}.{v}" : accession);

        bool embl = format.ToLowerInvariant() switch
        {
            "genbank" => false,
            "embl" => true,
            "auto" => content.TrimStart().StartsWith("ID ", StringComparison.Ordinal),
            _ => throw new ArgumentException($"Invalid format: {format}. Use 'genbank', 'embl', or 'auto'", nameof(format))
        };

        List<ContigRecordResult> results;
        try
        {
            results = embl
                ? EmblParser.Parse(content).Where(r => r.Construct is not null)
                    .Select(r => EmblParser.AssembleContig(r, Resolve, unknownGapLength))
                    .Select(r => ToContigResult(r.Accession, r.Sequence, r.Diagnostics))
                    .ToList()
                : GenBankParser.Parse(content).Where(r => r.Contig is not null)
                    .Select(r => GenBankParser.AssembleContig(r, Resolve, unknownGapLength))
                    .Select(r => ToContigResult(r.Accession, r.Sequence, r.Diagnostics))
                    .ToList();
        }
        catch (Exception ex) when (ex is InvalidOperationException or FormatException)
        {
            throw new ArgumentException(ex.Message, nameof(content), ex);
        }

        if (results.Count == 0)
            throw new ArgumentException("No record with a CONTIG / CO line was found.", nameof(content));

        return new ContigAssembleResult(results, results.Count);
    }

    private static ContigRecordResult ToContigResult(
        string accession, string sequence, IReadOnlyList<FlatFileDiagnostic> diagnostics) =>
        new(accession, sequence.Length, sequence, diagnostics.Select(d => d.Message).ToList());

    // ========================
    // EMBL Tools
    // ========================

    [McpServerTool(Name = "embl_parse", Title = "EMBL — Parse", ReadOnly = true)]
    [Description("Parse EMBL flat file format into structured records. Returns accession, description, features, and sequence.")]
    public static EmblParseResult EmblParse(
        [Description("EMBL format content to parse")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = EmblParser.Parse(content).ToList();
        var results = records.Select(r => new EmblRecordResult(
            r.Accession,
            r.SequenceVersion,
            r.DataClass,
            r.MoleculeType,
            r.Topology,
            r.TaxonomicDivision,
            r.SequenceLength,
            r.Description,
            r.Keywords.ToList(),
            r.Organism,
            r.OrganismClassification.ToList(),
            r.Features.Select(ToFeatureResult).ToList(),
            r.Sequence.Length,
            r.Sequence
        )
        {
            Accessions = r.Accessions.ToList(),
            Construct = r.Construct,
            Diagnostics = r.Diagnostics.Select(d => d.Message).ToList()
        }).ToList();

        return new EmblParseResult(results, results.Count);
    }

    [McpServerTool(Name = "embl_features", Title = "EMBL — Extract Features", ReadOnly = true)]
    [Description("Extract features from EMBL records by feature type (gene, CDS, mRNA, etc.).")]
    public static EmblFeaturesResult EmblFeatures(
        [Description("EMBL format content to parse")] string content,
        [Description("Feature type to extract (e.g., 'gene', 'CDS', 'mRNA', 'exon')")] string? featureType = null)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = EmblParser.Parse(content).ToList();
        var allFeatures = new List<EmblFeatureResult>();

        foreach (var record in records)
        {
            IEnumerable<EmblParser.Feature> features = record.Features;

            if (!string.IsNullOrEmpty(featureType))
            {
                features = EmblParser.GetFeatures(record, featureType);
            }

            allFeatures.AddRange(features.Select(ToFeatureResult));
        }

        var featureTypeCounts = allFeatures
            .GroupBy(f => f.Key)
            .ToDictionary(g => g.Key, g => g.Count());

        return new EmblFeaturesResult(allFeatures, allFeatures.Count, featureTypeCounts);
    }

    private static EmblFeatureResult ToFeatureResult(EmblParser.Feature f) => new(
        f.Key,
        f.Location.Start,
        f.Location.End,
        f.Location.IsComplement,
        f.Location.IsJoin,
        f.Location.RawLocation,
        f.Qualifiers.ToDictionary(kv => kv.Key, kv => kv.Value))
    {
        QualifierValues = f.QualifierValues.ToDictionary(kv => kv.Key, kv => kv.Value.ToList())
    };

    [McpServerTool(Name = "embl_statistics", Title = "EMBL — Statistics", ReadOnly = true)]
    [Description("Calculate statistics for EMBL records. Returns counts of records, features, and sequence lengths.")]
    public static EmblStatisticsResult EmblStatistics(
        [Description("EMBL format content to analyze")] string content)
    {
        if (string.IsNullOrEmpty(content))
            throw new ArgumentException("Content cannot be null or empty", nameof(content));

        var records = EmblParser.Parse(content).ToList();

        var featureTypeCounts = records
            .SelectMany(r => r.Features)
            .GroupBy(f => f.Key)
            .ToDictionary(g => g.Key, g => g.Count());

        var moleculeTypes = records
            .Select(r => r.MoleculeType)
            .Where(m => !string.IsNullOrEmpty(m))
            .Distinct()
            .ToList();

        var divisions = records
            .Select(r => r.TaxonomicDivision)
            .Where(d => !string.IsNullOrEmpty(d))
            .Distinct()
            .ToList();

        var totalSequenceLength = records.Sum(r => r.SequenceLength);
        var totalFeatures = records.Sum(r => r.Features.Count);
        var geneCount = records.Sum(r => EmblParser.GetGenes(r).Count());
        var cdsCount = records.Sum(r => EmblParser.GetCDS(r).Count());

        return new EmblStatisticsResult(
            records.Count,
            totalFeatures,
            totalSequenceLength,
            featureTypeCounts,
            moleculeTypes,
            divisions,
            geneCount,
            cdsCount);
    }
}
