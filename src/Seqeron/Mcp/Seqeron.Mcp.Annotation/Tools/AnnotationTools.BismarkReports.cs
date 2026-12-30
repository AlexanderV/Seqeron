using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>A single-end alignment for deduplicate_bisulfite_alignments (SAM POS is 1-based).</summary>
public record BismarkAlignedReadDto(string Name, string Chromosome, string Strand, int Position, string Cigar);

/// <summary>A paired-end alignment for deduplicate_bisulfite_alignments (mate 1 / mate 2 SAM POS, 1-based).</summary>
public record BismarkAlignedPairDto(string Name, string Chromosome, string Strand, int Position1, string Cigar1, int Position2, string Cigar2);

/// <summary>Result of deduplicate_bisulfite_alignments.</summary>
public record DeduplicateBisulfiteAlignmentsResult(
    IReadOnlyList<bool> Kept, int Analysed, int Removed, int DuplicatePositions, int Leftover, string Report);

/// <summary>Methylation-call strings (XM:Z) of a read pair.</summary>
public record MethylationCallPairDto(string Mate1, string Mate2);

/// <summary>Result of filter_non_converted_reads.</summary>
public record FilterNonConvertedReadsResult(IReadOnlyList<bool> Removed, int Analysed, int RemovedCount, string Report);

/// <summary>A methylation-extractor context file (name starts with CpG / CHG / CHH) as its text lines.</summary>
public record BismarkContextFileDto(string Name, IReadOnlyList<string> Lines);

/// <summary>A coverage line of bismark_bedgraph.</summary>
public record BismarkCoverageDto(string Chromosome, int Start, int End, double Percentage, int Methylated, int Unmethylated);

/// <summary>Result of bismark_bedgraph.</summary>
public record BismarkBedGraphToolResult(
    string BedGraph, string Coverage, string ZeroBasedCoverage, IReadOnlyList<BismarkCoverageDto> Records);

/// <summary>Result of bismark_cytosine_report; files that the options do not request are empty.</summary>
public record BismarkCytosineReportResult(
    string Report, string ContextSummary, string NomeCoverage, string GpCReport, string GpCCoverage, string MergedCpGCoverage, string DiscordantCpGCoverage,
    string DrachReport, string DrachCoverage, IReadOnlyList<BismarkOutputFileDto>? Files = null);

/// <summary>An output file of coverage2cytosine with the name the script gives it (<c>.gz</c> with --gzip: <c>GzipBase64</c> holds the gzip bytes, <c>Text</c> the uncompressed text).</summary>
public record BismarkOutputFileDto(string Name, string Text, string? GzipBase64 = null);

/// <summary>MCP tools for the Bismark stages after the aligner; every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static EpigeneticsAnalyzer.BisulfiteStrand ParseBismarkStrand(string strand)
    {
        if (!Enum.TryParse<EpigeneticsAnalyzer.BisulfiteStrand>(strand, ignoreCase: true, out var parsed) || !Enum.IsDefined(parsed) || int.TryParse(strand, out _))
            throw new ArgumentException($"Unknown Bismark strand '{strand}': use OT, OB, CTOT or CTOB", nameof(strand));
        return parsed;
    }

    /// <summary>deduplicate_bismark.</summary>
    [McpServerTool(Name = "deduplicate_bisulfite_alignments", Title = "Epigenetics — Bismark deduplicate_bismark (remove duplicate alignments)", ReadOnly = true)]
    [Description("Bismark deduplicate_bismark -s/-p: remove duplicate bisulfite alignments, keeping the first of every group. Single-end key = Bismark strand + chromosome + start (OT, CTOB) or end (CTOT, OB; start-1 plus the M, D and N lengths of the CIGAR); paired-end key = strand + chromosome + start of mate 1 / end of mate 2 (OT, CTOB) or the reverse for CTOT / OB. barcode = true appends the :BARCODE at the end of the read name (--barcode). Give either reads (single-end) or pairs (paired-end), in SAM-file order, with 1-based SAM POS. Returns the kept flag per alignment, the counts and the script's report text.")]
    public static DeduplicateBisulfiteAlignmentsResult DeduplicateBisulfiteAlignments(
        [Description("Single-end alignments (Strand = OT, OB, CTOT or CTOB; Position = SAM POS, 1-based)")] IReadOnlyList<BismarkAlignedReadDto>? reads = null,
        [Description("Paired-end alignments (Position1 / Position2 = SAM POS of mate 1 / mate 2)")] IReadOnlyList<BismarkAlignedPairDto>? pairs = null,
        [Description("The last :word of the read name is a barcode (UMI) that joins the key (--barcode)")] bool barcode = false,
        [Description("Input file name printed in the report")] string inputName = "alignments.sam")
    {
        if ((reads is null) == (pairs is null))
            throw new ArgumentException("Give either reads (single-end) or pairs (paired-end)", nameof(reads));
        var result = reads is not null
            ? EpigeneticsAnalyzer.DeduplicateBismark(
                reads.Select(r => new EpigeneticsAnalyzer.BismarkAlignedRead(r.Name, r.Chromosome, ParseBismarkStrand(r.Strand), r.Position - 1, r.Cigar)), barcode)
            : EpigeneticsAnalyzer.DeduplicateBismarkPairs(
                pairs!.Select(p => new EpigeneticsAnalyzer.BismarkAlignedPair(p.Name, p.Chromosome, ParseBismarkStrand(p.Strand), p.Position1 - 1, p.Cigar1, p.Position2 - 1, p.Cigar2)), barcode);
        return new DeduplicateBisulfiteAlignmentsResult(result.Kept, result.Analysed, result.Removed, result.DuplicatePositions, result.Leftover, result.FormatReport(inputName, barcode));
    }

    /// <summary>filter_non_conversion.</summary>
    [McpServerTool(Name = "filter_non_converted_reads", Title = "Epigenetics — Bismark filter_non_conversion (incompletely converted reads)", ReadOnly = true)]
    [Description("Bismark filter_non_conversion: flag reads (or pairs) with apparent non-bisulfite conversion from their XM:Z methylation-call strings. Default: remove a read with >= threshold (3) methylated non-CG calls (H or X) anywhere in the read; consecutive = true counts only uninterrupted runs (any z, h or x resets); percentageCutoff (1..100, mutually exclusive with consecutive) removes reads with at least minimumCount (5) non-CG calls whose methylated percentage, rounded to one decimal as the script does, reaches the cutoff. For pairs either mate failing removes the pair. Give either methylationCalls (single-end) or pairs (paired-end). Returns the removed flag per read, counts and the script's report text.")]
    public static FilterNonConvertedReadsResult FilterNonConvertedReads(
        [Description("XM:Z strings of single-end reads")] IReadOnlyList<string>? methylationCalls = null,
        [Description("XM:Z strings of paired-end reads (mate 1 and mate 2)")] IReadOnlyList<MethylationCallPairDto>? pairs = null,
        [Description("Minimum number of methylated non-CG calls (>= 1)")] int threshold = 3,
        [Description("Count only consecutive methylated non-CG calls")] bool consecutive = false,
        [Description("Percentage cutoff 1..100 (percentage mode)")] int? percentageCutoff = null,
        [Description("Minimum number of non-CG calls in percentage mode (>= 1)")] int minimumCount = 5,
        [Description("Input file name printed in the report")] string inputName = "alignments.bam")
    {
        if ((methylationCalls is null) == (pairs is null))
            throw new ArgumentException("Give either methylationCalls (single-end) or pairs (paired-end)", nameof(methylationCalls));
        var options = new EpigeneticsAnalyzer.NonConversionFilterOptions { Threshold = threshold, Consecutive = consecutive, PercentageCutoff = percentageCutoff, MinimumCount = minimumCount };
        var result = methylationCalls is not null
            ? EpigeneticsAnalyzer.FilterNonConversion(methylationCalls, options)
            : EpigeneticsAnalyzer.FilterNonConversionPairs(pairs!.Select(p => (p.Mate1, p.Mate2)), options);
        return new FilterNonConvertedReadsResult(result.Removed, result.Analysed, result.RemovedCount, result.FormatReport(inputName, options, pairs is not null));
    }

    /// <summary>bismark2bedGraph.</summary>
    [McpServerTool(Name = "bismark_bedgraph", Title = "Epigenetics — Bismark bismark2bedGraph (methylation extractor output to bedGraph / coverage)", ReadOnly = true)]
    [Description("Bismark bismark2bedGraph: aggregate the calls of bismark_methylation_extractor context files (read name, strand + / -, chromosome, 1-based position, call letter Z/z (CpG), X/x (CHG), H/h (CHH); a first 'Bismark methylation extractor version' line is skipped) per position and write the bedGraph (track line + chromosome, start, end, percent methylation), the .bismark.cov coverage (1-based, + methylated and unmethylated counts) and the zero-based coverage. Only positions with at least cutoff calls are kept. Without cxContext only files whose name starts with CpG are read; chromosomes are written in the script's order (the sorted names of its temporary files, so the order of the files matters). The aggregated files of bismark_methylation_extractor_files can be passed as callFiles (appended after files).")]
    public static BismarkBedGraphToolResult BismarkBedGraph(
        [Description("Context files (name, text lines), in command-line order; may be empty when callFiles is given")] IReadOnlyList<BismarkContextFileDto> files,
        [Description("Minimum number of calls at a position (>= 1)")] int cutoff = 1,
        [Description("Also use the CHG and CHH context files (--CX)")] bool cxContext = false,
        [Description("Already aggregated context files (the files of bismark_methylation_extractor_files), appended after files in this order")] IReadOnlyList<BismarkCallFileDto>? callFiles = null)
    {
        ArgumentNullException.ThrowIfNull(files);
        var parsed = files.Select(f => EpigeneticsAnalyzer.ParseMethylationExtractorOutput(f.Name, f.Lines)).ToList();
        if (callFiles is not null)
            parsed.AddRange(callFiles.Select(f => new EpigeneticsAnalyzer.BismarkCallFile(
                f.Name, f.Calls.Select(k => new EpigeneticsAnalyzer.BismarkCytosineCalls(k.Chromosome, k.Position, k.Methylated, k.Unmethylated)).ToList())));
        var result = EpigeneticsAnalyzer.ConvertBismarkToBedGraph(parsed, cutoff, cxContext);
        return new BismarkBedGraphToolResult(
            result.FormatBedGraph(), result.FormatCoverage(), result.FormatZeroBasedCoverage(),
            result.Coverage.Select(c => new BismarkCoverageDto(c.Chromosome, c.Start, c.End, c.Percentage, c.Methylated, c.Unmethylated)).ToList());
    }

    /// <summary>coverage2cytosine.</summary>
    [McpServerTool(Name = "bismark_cytosine_report", Title = "Epigenetics — Bismark coverage2cytosine (genome-wide cytosine report, NOMe-seq, merge CpG)", ReadOnly = true)]
    [Description("Bismark coverage2cytosine: from a Bismark coverage file (chromosome, start, end, percent, methylated, unmethylated; 1-based) and the reference genome write the genome-wide cytosine report (chromosome, position, strand, methylated, unmethylated, C-context CG/CHG/CHH, trinucleotide; both strands, covered or not) and the context summary. Options as the script: cxContext (--CX), zeroBased, coverageThreshold, tetraContext (--ff), nomeSeq (--nome-seq: GpC report, NOMe CpG report with upstream A/T only, coverage threshold >= 1), gcContext (--gc), mergeCpG (--merge_CpG) with discordance 1..100 (--discordance), drach (--drach: m6A DRACH motifs, covered chromosomes). Genome sequence is case-insensitive. Combinations the script rejects raise an error.")]
    public static BismarkCytosineReportResult BismarkCytosineReport(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Lines of the coverage file (.bismark.cov)")] IReadOnlyList<string> coverage,
        [Description("Report all three contexts (--CX) instead of CpG only")] bool cxContext = false,
        [Description("0-based positions in the report (--zero_based)")] bool zeroBased = false,
        [Description("Report only cytosines with at least this many calls (--coverage_threshold)")] int coverageThreshold = 0,
        [Description("Add the tetra- and penta-nucleotide columns (--ff)")] bool tetraContext = false,
        [Description("NOMe-seq (--nome-seq)")] bool nomeSeq = false,
        [Description("Also write the GpC report (--gc)")] bool gcContext = false,
        [Description("Merge the two strands of every CpG (--merge_CpG)")] bool mergeCpG = false,
        [Description("With mergeCpG: write CpGs whose strands differ by more than this percentage (1..100) to the discordant file")] int? discordance = null,
        [Description("m6A DRACH report instead of the cytosine report (--drach)")] bool drach = false,
        [Description("One report per chromosome (--split_by_chromosome); with it, or with gzip, the result lists the script's output files in 'files'")] bool splitByChromosome = false,
        [Description("gzip compressed output files (--gzip): names end in .gz and carry the gzip bytes as base64")] bool gzip = false,
        [Description("The -o/--output name the file names derive from (files)")] string outputName = "x")
    {
        ArgumentNullException.ThrowIfNull(coverage);
        var genome = chromosomes is { Count: > 0 }
            ? chromosomes.Select(c => new KeyValuePair<string, string>(c.Name, c.Sequence)).ToList()
            : throw new ArgumentException("Give at least one reference chromosome", nameof(chromosomes));
        var records = EpigeneticsAnalyzer.ParseBismarkCoverage(coverage);
        bool layout = splitByChromosome || gzip;
        if (drach)
        {
            var d = EpigeneticsAnalyzer.GenerateDrachReport(genome, records, coverageThreshold);
            var drachFiles = layout ? ToBismarkFileDtos(EpigeneticsAnalyzer.GenerateDrachReportFiles(genome, records, coverageThreshold, splitByChromosome, gzip, outputName)) : null;
            return new BismarkCytosineReportResult(string.Empty, string.Empty, string.Empty, string.Empty, string.Empty, string.Empty, string.Empty, d.FormatReport(), d.FormatCoverage(), drachFiles);
        }

        var options = new EpigeneticsAnalyzer.CytosineReportOptions
        {
            CxContext = cxContext, ZeroBased = zeroBased, Threshold = coverageThreshold, TetraContext = tetraContext, NomeSeq = nomeSeq,
            GcContext = gcContext, MergeCpG = mergeCpG, Discordance = discordance, SplitByChromosome = splitByChromosome, Gzip = gzip,
        };
        var report = EpigeneticsAnalyzer.GenerateCytosineReport(genome, records, options);
        var files = layout ? ToBismarkFileDtos(EpigeneticsAnalyzer.GenerateCytosineReportFiles(genome, records, options, outputName)) : null;
        return new BismarkCytosineReportResult(
            report.FormatReport(), report.FormatContextSummary(), EpigeneticsAnalyzer.FormatSixDecimalCoverage(report.NomeCoverage),
            EpigeneticsAnalyzer.FormatCytosineRows(report.GpCRows), EpigeneticsAnalyzer.FormatSixDecimalCoverage(report.GpCCoverage),
            EpigeneticsAnalyzer.FormatSixDecimalCoverage(report.MergedCpG), EpigeneticsAnalyzer.FormatSixDecimalCoverage(report.DiscordantCpG), string.Empty, string.Empty, files);
    }

    private static List<BismarkOutputFileDto> ToBismarkFileDtos(IEnumerable<EpigeneticsAnalyzer.CytosineReportFile> files) =>
        files.Select(f => new BismarkOutputFileDto(f.Name, f.Text, f.IsGzip ? Convert.ToBase64String(f.ToBytes()) : null)).ToList();
}
