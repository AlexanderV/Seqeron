using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>Result of format_bismark_sam: the SAM lines (header first) of the unique alignments and, with <c>bam</c>, the BAM file <c>bismark --bam</c> writes as base64.</summary>
public record FormatBismarkSamResult(IReadOnlyList<string> Lines, string? BamBase64 = null);

/// <summary>Result of bismark_alignment_report: the text of the _SE_report.txt / _PE_report.txt file.</summary>
public record BismarkAlignmentReportResult(string Text);

/// <summary>A row of bam2nuc's nucleotide_stats table.</summary>
public record NucleotideCoverageRowDto(string Word, long SampleCount, double SamplePercent, long GenomicCount, double GenomicPercent, double Coverage);

/// <summary>Result of bismark_nucleotide_coverage: the rows, the text of *.nucleotide_stats.txt and of genomic_nucleotide_frequencies.txt.</summary>
public record BismarkNucleotideCoverageResult(IReadOnlyList<NucleotideCoverageRowDto> Rows, string NucleotideStats, string GenomicNucleotideFrequencies);

/// <summary>A FASTA file of the genome folder.</summary>
public record GenomeFastaFileDto(string Name, string Text);

/// <summary>A per-chromosome count of the genome conversion.</summary>
public record GenomeConversionCountDto(string Chromosome, long CtConversions, long GaConversions);

/// <summary>Result of convert_bismark_genome.</summary>
public record ConvertBismarkGenomeResult(IReadOnlyList<BismarkOutputFileDto> Files, long TotalCtConversions, long TotalGaConversions, IReadOnlyList<GenomeConversionCountDto> PerChromosome);

/// <summary>A sample of bismark_summary_report.</summary>
public record BismarkSummarySampleDto(string BamFile, string AlignmentReport, string? DeduplicationReport = null, string? SplittingReport = null);

/// <summary>Result of bismark_summary_report: the text of bismark_summary_report.txt.</summary>
public record BismarkSummaryReportResult(string Text);

/// <summary>MCP tools for the main outputs of the Bismark scripts (SAM, alignment report, extractor files, bam2nuc, genome conversion, bismark2summary); every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static BismarkOutputFileDto ToDto(EpigeneticsAnalyzer.BismarkOutputFile file) =>
        new(file.Name, file.Text, file.Gzip ? Convert.ToBase64String(file.Bytes()) : null);

    private static void RequireOneOf(object? reads, object? pairs)
    {
        if ((reads is null) == (pairs is null))
            throw new ArgumentException("Give exactly one of reads or pairs", nameof(reads));
    }

    /// <summary>The SAM output of bismark.</summary>
    [McpServerTool(Name = "format_bismark_sam", Title = "Epigenetics — Bismark SAM output (NM/MD/XM/XR/XG tags)", ReadOnly = true)]
    [Description("The SAM text bismark --bowtie2 --sam (v0.24.2) writes: the reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs and every uniquely aligned one becomes a record — FLAG 0/16 (single-end) or 99/147, 163/83, 147/99, 83/163 for OT, CTOB, CTOT, OB pairs (67/131, 115/179 with oldFlag, which needs no dovetail), the bismark MAPQ, CIGAR, RNEXT '=', PNEXT, TLEN, the read in forward orientation with its qualities (I for FASTA), and the tags NM:i (Hamming distance plus deleted bases), MD:Z, XM:Z (methylation calls with U/u for an unknown context), XR:Z, XG:Z, then XA:Z/XB:Z (nonBisulfiteMismatchTags, --non_bs_mm), RG:Z (readGroup, --rg_tag), YS:Z (strandId, --strandID). Header: @HD VN:1.0 SO:unsorted, @SQ per chromosome, optional @RG, @PG ID:Bismark VN:v0.24.2 CL with the caller-supplied commandLine (noHeader = --sam-no-hd). With bam (bismark --bam, which pipes the SAM through samtools view -bSh) the same records are also returned as a binary BAM file in bamBase64; its uncompressed content equals samtools view -b of the SAM text (the compressed bytes depend on the deflate level), and it needs the header (noHeader is refused). Give exactly one of reads or pairs.")]
    public static FormatBismarkSamResult FormatBismarkSam(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Unaligned single-end reads (name, sequence, optional Phred+33 qualities)")] IReadOnlyList<BisulfiteReadInputDto>? reads = null,
        [Description("Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities)")] IReadOnlyList<BisulfitePairInputDto>? pairs = null,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark -I / --minins (pairs); default 0")] int minFragmentLength = 0,
        [Description("Bismark -X / --maxins (pairs); default 500")] int maxFragmentLength = 500,
        [Description("Bismark --no_dovetail turns this off (pairs); default true")] bool dovetail = true,
        [Description("Bismark -L; default 22 / 20 local")] int? seedLength = null,
        [Description("Bismark -N; default 0")] int seedMismatches = 0,
        [Description("Bismark -D; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Text of the @PG CL field after 'bismark ' (the command line of the run; Bismark prints the user's arguments)")] string commandLine = "",
        [Description("Bismark --sam-no-hd: no header lines")] bool noHeader = false,
        [Description("Bismark --non_bs_mm: XA:Z (single-end) / XA:Z + XB:Z (pairs) mismatch counts; needs end-to-end alignments")] bool nonBisulfiteMismatchTags = false,
        [Description("Bismark --rg_tag: RG:Z tag and @RG header line")] bool readGroup = false,
        [Description("Bismark --rg_id")] string? readGroupId = null,
        [Description("Bismark --rg_sample")] string? readGroupSample = null,
        [Description("Bismark --strandID: YS:Z strand tag on pairs")] bool strandId = false,
        [Description("Bismark --old_flag: FLAG 67/131/115/179 and /1 /2 name suffixes (pairs, needs dovetail off)")] bool oldFlag = false,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false,
        [Description("Bismark --bam: also return the alignments as a binary BAM file (bamBase64); not with noHeader")] bool bam = false)
    {
        RequireOneOf(reads, pairs);
        var genome = ToGenome(chromosomes, slam);
        var options = ToAlignmentOptions(library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds,
            readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend, minFragmentLength, maxFragmentLength, dovetail, icpc: icpc);
        var sam = new EpigeneticsAnalyzer.BismarkSamOptions
        {
            CommandLine = commandLine,
            NoHeader = noHeader,
            NonBisulfiteMismatchTags = nonBisulfiteMismatchTags,
            ReadGroup = readGroup,
            ReadGroupId = readGroupId,
            ReadGroupSample = readGroupSample,
            StrandId = strandId,
            OldFlag = oldFlag,
            Alignment = options,
        };
        if (reads is not null)
        {
            var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), options);
            return new FormatBismarkSamResult(EpigeneticsAnalyzer.FormatBismarkSam(genome, alignments, sam),
                bam ? Convert.ToBase64String(EpigeneticsAnalyzer.FormatBismarkBam(genome, alignments, sam)) : null);
        }

        var pairAlignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs!), options);
        return new FormatBismarkSamResult(EpigeneticsAnalyzer.FormatBismarkSam(genome, pairAlignments, sam),
            bam ? Convert.ToBase64String(EpigeneticsAnalyzer.FormatBismarkBam(genome, pairAlignments, sam)) : null);
    }

    /// <summary>The alignment report of bismark.</summary>
    [McpServerTool(Name = "bismark_alignment_report", Title = "Epigenetics — Bismark alignment report (_SE_report.txt / _PE_report.txt)", ReadOnly = true)]
    [Description("The Final Alignment report text of bismark --bowtie2 (v0.24.2), <input>_bismark_bt2_SE_report.txt or _PE_report.txt: header with the strand option and the aligner option string, sequences analysed, unique best hits and mapping efficiency (%.1f), no alignments, not unique, genomic sequence not extractable, the per-strand counts, and the Final Cytosine Methylation Report (counts per context and unknown context, percentages) over the methylation calls of the unique alignments. The reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs. The aligner option string is derived from the options (an option equal to its default cannot be told from an unset one: pass alignerOptions to print another string); the run time is the caller's. Give exactly one of reads or pairs.")]
    public static BismarkAlignmentReportResult BismarkAlignmentReport(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Unaligned single-end reads (name, sequence, optional Phred+33 qualities)")] IReadOnlyList<BisulfiteReadInputDto>? reads = null,
        [Description("Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities)")] IReadOnlyList<BisulfitePairInputDto>? pairs = null,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark -I / --minins (pairs); default 0")] int minFragmentLength = 0,
        [Description("Bismark -X / --maxins (pairs); default 500")] int maxFragmentLength = 500,
        [Description("Bismark --no_dovetail turns this off (pairs); default true")] bool dovetail = true,
        [Description("Bismark -L; default 22 / 20 local")] int? seedLength = null,
        [Description("Bismark -N; default 0")] int seedMismatches = 0,
        [Description("Bismark -D; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Name of the input file (mate 1 file for pairs) in the 'Bismark report for:' line")] string inputFile = "reads.fq",
        [Description("Name of the mate 2 file (pairs)")] string inputFile2 = "reads_2.fq",
        [Description("Genome folder in the 'against the bisulfite genome of' line")] string genomeFolder = "genome/",
        [Description("The reads are FASTA (-f instead of -q in the option string)")] bool fastA = false,
        [Description("Print this aligner option string instead of the derived one")] string? alignerOptions = null,
        [Description("Run time in seconds for the 'Bismark completed in' line")] long elapsedSeconds = 0,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        RequireOneOf(reads, pairs);
        var genome = ToGenome(chromosomes, slam);
        var options = ToAlignmentOptions(library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds,
            readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend, minFragmentLength, maxFragmentLength, dovetail, icpc: icpc);
        var report = new EpigeneticsAnalyzer.BismarkReportOptions
        {
            InputFile = inputFile,
            InputFile2 = inputFile2,
            GenomeFolder = genomeFolder,
            Alignment = options,
            AlignerOptions = alignerOptions,
            FastA = fastA,
            ElapsedSeconds = elapsedSeconds,
        };
        return new BismarkAlignmentReportResult(reads is not null
            ? EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), options), report)
            : EpigeneticsAnalyzer.FormatBismarkAlignmentReport(genome, EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs!), options), report));
    }

    /// <summary>bam2nuc.</summary>
    [McpServerTool(Name = "bismark_nucleotide_coverage", Title = "Epigenetics — Bismark bam2nuc nucleotide coverage", ReadOnly = true)]
    [Description("bam2nuc (v0.24.2): the mono- and di-nucleotide composition of the genomic sequence under the uniquely aligned reads (gapped, soft-clipped alignments are skipped; bottom-strand reads reverse-complemented) against the whole genome: 4 + 16 rows with sample count, percent (%.2f), genome count, percent, coverage (%.3f), the text of *.nucleotide_stats.txt and of genomic_nucleotide_frequencies.txt (characters other than N and words without N, per chromosome, sorted). The reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs. Give exactly one of reads or pairs. An empty sample is an error (the script divides by zero).")]
    public static BismarkNucleotideCoverageResult BismarkNucleotideCoverage(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Unaligned single-end reads (name, sequence, optional Phred+33 qualities)")] IReadOnlyList<BisulfiteReadInputDto>? reads = null,
        [Description("Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities)")] IReadOnlyList<BisulfitePairInputDto>? pairs = null,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        RequireOneOf(reads, pairs);
        var genome = ToGenome(chromosomes, slam);
        var options = ToAlignmentOptions(library, scoreMinIntercept, scoreMinSlope, local, phred64, null, 0, 15, 2, 5, 3, 5, 3, icpc: icpc);
        var rows = reads is not null
            ? EpigeneticsAnalyzer.NucleotideCoverage(genome, EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), options))
            : EpigeneticsAnalyzer.NucleotideCoverage(genome, EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs!), options));
        return new BismarkNucleotideCoverageResult(
            rows.Select(r => new NucleotideCoverageRowDto(r.Word, r.SampleCount, r.SamplePercent, r.GenomicCount, r.GenomicPercent, r.Coverage)).ToList(),
            EpigeneticsAnalyzer.FormatNucleotideCoverage(rows),
            EpigeneticsAnalyzer.FormatGenomicNucleotideFrequencies(genome));
    }

    /// <summary>bismark_genome_preparation, step II.</summary>
    [McpServerTool(Name = "convert_bismark_genome", Title = "Epigenetics — Bismark genome preparation: C->T / G->A converted FASTA", ReadOnly = true)]
    [Description("bismark_genome_preparation (v0.24.2) step II: the C->T and G->A bisulfite-converted genome FASTA files. Header '>name_CT_converted' / '>name_GA_converted' (name = first word of the original header), the sequence lines upper-cased with every character other than A, C, G, T, N (and line ends) turned into N, then all C into T (CT) or all G into A (GA); the input line structure is kept (no re-wrapping, so a last line without newline joins the next header, as in the script). One multi-FASTA per conversion (CT_conversion/genome_mfa.CT_conversion.fa, GA_conversion/genome_mfa.GA_conversion.fa) or with singleFasta one file per chromosome; slam applies T->C and A->G instead. Returns the files and the conversion totals. The bowtie2-build indexing step is not part of it.")]
    public static ConvertBismarkGenomeResult ConvertBismarkGenome(
        [Description("The FASTA files of the genome folder in the order the script reads them (its sorted glob): name and text")] IReadOnlyList<GenomeFastaFileDto> files,
        [Description("Bismark --single_fasta: one converted file per chromosome")] bool singleFasta = false,
        [Description("Bismark --slam: T->C and A->G conversions")] bool slam = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        var inputs = new List<EpigeneticsAnalyzer.GenomeFastaFile>(files.Count);
        foreach (var f in files)
        {
            if (f is null)
                throw new ArgumentException("A file must not be null", nameof(files));
            inputs.Add(new EpigeneticsAnalyzer.GenomeFastaFile(f.Name, f.Text));
        }

        var result = EpigeneticsAnalyzer.ConvertGenomeFiles(inputs, singleFasta, slam);
        return new ConvertBismarkGenomeResult(
            result.Files.Select(ToDto).ToList(), result.TotalCT, result.TotalGA,
            result.PerChromosome.Select(c => new GenomeConversionCountDto(c.Chromosome, c.CT, c.GA)).ToList());
    }

    /// <summary>bismark2summary text table.</summary>
    [McpServerTool(Name = "bismark_summary_report", Title = "Epigenetics — bismark2summary text table", ReadOnly = true)]
    [Description("The tab-delimited summary table (bismark_summary_report.txt) of bismark2summary (v0.24.2): one row per sample with the read counts (total, aligned, unaligned, ambiguous, no genomic sequence, duplicates removed, unique remaining) and cytosine counts (total, methylated / unmethylated CpG, CHG, CHH) read from the texts of its alignment report, deduplication report and splitting report (the last matching line of a report wins; the deduplication report replaces the aligned count, the splitting report the methylation counts; values absent from every report stay empty). The HTML page of the script is a presentation of this table and is not produced. A BAM file name ending in _pe.bam selects the paired-end report wording.")]
    public static BismarkSummaryReportResult BismarkSummaryReport(
        [Description("Samples: BAM file name as given to bismark2summary, text of the alignment report, optional text of the deduplication report and of the splitting report")] IReadOnlyList<BismarkSummarySampleDto> samples)
    {
        ArgumentNullException.ThrowIfNull(samples);
        var inputs = new List<EpigeneticsAnalyzer.BismarkSummarySample>(samples.Count);
        foreach (var s in samples)
        {
            if (s is null)
                throw new ArgumentException("A sample must not be null", nameof(samples));
            inputs.Add(new EpigeneticsAnalyzer.BismarkSummarySample(s.BamFile, s.AlignmentReport, s.DeduplicationReport, s.SplittingReport));
        }

        return new BismarkSummaryReportResult(EpigeneticsAnalyzer.FormatBismarkSummaryReport(inputs));
    }
}
