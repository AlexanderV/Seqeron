using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>sga_rmdup</c>: the kept reads, the counts and the two files of <c>sga rmdup</c>.</summary>
public record SgaRmdupToolResult(string[] ReadIds, string[] Reads, int[] NumDuplicates, int SubstringRemoved, int IdenticalRemoved, string Fasta, string DuplicateFasta);

/// <summary>Result of <c>sga_fm_merge</c>.</summary>
public record SgaFmMergeToolResult(string[] Sequences, string Fasta, int ReadCount);

/// <summary>Result of <c>sga_correct</c>.</summary>
public record SgaCorrectToolResult(
    string[] ReadIds, string[] Reads, bool[] KmerPassed, bool[] OverlapPassed, int KmerPassedCount, int OverlapPassedCount, int FailedCount, int KmerThreshold, string Output, string DiscardOutput, string? Metrics);

/// <summary>Result of <c>sga_scaffold</c>.</summary>
public record SgaScaffoldToolResult(string Scaffolds, int ScaffoldCount, int ContigCount, int SingletonCount, string[] CycleContigs);

/// <summary>Result of <c>sga_scaffold2fasta</c>.</summary>
public record SgaScaffoldFastaToolResult(string Fasta, int ScaffoldCount, int GapsAttempted, int GapsResolved);

/// <summary>Result of <c>sga_gapfill</c>.</summary>
public record SgaGapFillToolResult(
    string Output, int GapsAttempted, int GapsFilled, int FailedNoAnchor, int FailedNoPath, int FailedSearchAborted, int FailedWalk, int FailedSize);

/// <summary>Result of <c>sga_astat</c>: the <c>.astat</c> text and the estimates used.</summary>
public record SgaAStatToolResult(string AStat, double ArrivalRate, long GenomeSize);

/// <summary>Result of <c>sga_bam2de</c>: the <c>.de</c> and <c>.hist</c> files.</summary>
public record SgaBamToDeToolResult(string De, string Histogram);

/// <summary>Result of <c>sga_filter_bam</c>: the kept records as SAM and the counters of the program.</summary>
public record SgaFilterBamToolResult(
    string[] SamLines, int TotalPairs, int PairsWritten, int Unmapped, int ByDistance, int ByErrorRate, int ByQuality, int ByDepth, int ByOrientation, int CloseToEnd);

/// <summary>Result of <c>sga_preqc</c>: the JSON report the program prints.</summary>
public record SgaPreqcToolResult(string Json);

public partial class AlignmentTools
{
    private static List<SgaRead> SgaNamedReads(string[] reads, string[]? readIds, string[]? qualities, string readsName)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", readsName);
        if (reads.Any(r => r is null))
            throw new ArgumentException("A read is null", readsName);
        return ToSgaReads(reads, qualities, readIds, nameof(qualities), nameof(readIds));
    }

    private static T SgaRun<T>(Func<T> run)
    {
        try
        {
            return run();
        }
        catch (InvalidOperationException e)
        {
            throw new ArgumentException(e.Message, e);
        }
        catch (KeyNotFoundException e)
        {
            throw new ArgumentException(e.Message, e);
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, e);
        }
    }

    [McpServerTool(Name = "sga_rmdup", Title = "Assembly — sga rmdup (remove duplicate and contained reads)", ReadOnly = true)]
    [Description("sga rmdup of SGA 0.10.15: every read is aligned over its full length to the FM-index of the read set (both strands, errorRate mismatches). A read inside a longer read is removed; of identical (or reverse-complement) reads one is kept, the one whose decimal input index sorts first as a string (read 10 before read 2), as the program does. fasta and duplicateFasta are the program's .rmdup.fa and .rmdup.dups.fa byte for byte. Reads are A/C/G/T only (run sga_preprocess first).")]
    public static SgaRmdupToolResult SgaRmdup(
        [Description("Reads in file order (A, C, G, T).")] string[] reads,
        [Description("Read ids (default r0, r1, ...).")] string[]? readIds = null,
        [Description("-e: mismatch fraction allowed between duplicates (default 0 = exact).")] double errorRate = 0.0)
    {
        RequireItems(reads);
        RequireItems(readIds);
        var input = SgaNamedReads(reads, readIds, null, nameof(reads));
        var r = SgaRun(() => SequenceAssembler.SgaRmdup(input, errorRate));
        return new SgaRmdupToolResult(r.Reads.Select(x => x.Id).ToArray(), r.Reads.Select(x => x.Sequence).ToArray(), r.Reads.Select(x => x.NumDuplicates).ToArray(),
            r.SubstringRemoved, r.IdenticalRemoved, r.Fasta, r.DuplicateFasta);
    }

    [McpServerTool(Name = "sga_fm_merge", Title = "Assembly — sga fm-merge (merge unambiguously overlapping reads)", ReadOnly = true)]
    [Description("sga fm-merge of SGA 0.10.15: reads joined by a single irreducible exact overlap in the direction of the join are merged into longer sequences, found with the FM-index and simplified in a small string graph; the output (merged-0, merged-1, ...) equals the program's .merged.fa. As the program states, run sga_filter_reads before it and sga_rmdup after it; a contained read stops the search (error).")]
    public static SgaFmMergeToolResult SgaFmMerge(
        [Description("Reads in file order (A, C, G, T).")] string[] reads,
        [Description("-m: minimum overlap (default 45).")] int minOverlap = 45)
    {
        RequireItems(reads);
        var input = SgaNamedReads(reads, null, null, nameof(reads));
        var r = SgaRun(() => SequenceAssembler.SgaFmMerge(input, minOverlap));
        return new SgaFmMergeToolResult(r.Sequences.ToArray(), r.Fasta, r.ReadCount);
    }

    [McpServerTool(Name = "sga_correct", Title = "Assembly — sga correct (FM-index read error correction)", ReadOnly = true)]
    [Description("sga correct of SGA 0.10.15 on the FM-index of the read set. algorithm kmer (default): a base covered by no k-mer seen often enough (-x, one more below Phred 20; no quality = Phred 15) is changed when exactly one other base gives a k-mer seen at least countOffset times more, up to kmerRounds rounds; a read that stays unsolid is returned unchanged. overlap: the consensus of the reads that share a k-mer with the read and overlap it (minOverlap, errorRate), after dropping reads of the other allele of conflicted columns (conflictCutoff). hybrid: kmer, then overlap for the reads that failed. output (FASTA, or FASTQ with qualities), discardOutput (with discard) and metrics are the program's files byte for byte. learn (--learn) chooses -x from 10000 random reads; the program seeds it with the time, here learnSeed fixes it. Reads are A/C/G/T only.")]
    public static SgaCorrectToolResult SgaCorrect(
        [Description("Reads in file order (A, C, G, T).")] string[] reads,
        [Description("Read ids (default r0, r1, ...).")] string[]? readIds = null,
        [Description("Phred+33 qualities, one string per read (omit for FASTA).")] string[]? qualities = null,
        [Description("-a: kmer (default), hybrid or overlap.")] string algorithm = "kmer",
        [Description("-k k-mer length (default 31).")] int kmerLength = 31,
        [Description("-x k-mer support threshold (default 3).")] int kmerThreshold = 3,
        [Description("-i k-mer correction rounds (default 10).")] int kmerRounds = 10,
        [Description("-O count offset (default 1).")] int countOffset = 1,
        [Description("--discard: reads failing QC go to discardOutput instead of output (default false).")] bool discard = false,
        [Description("-e overlap error rate (default 0.04).")] double errorRate = 0.04,
        [Description("-m minimum overlap of the overlap corrector (default 45).")] int minOverlap = 45,
        [Description("-M minimum count of the most frequent base (default 4).")] int minCountMaxBase = 4,
        [Description("-X only bases seen fewer times than this are changed (default 2).")] int baseThreshold = 2,
        [Description("-c conflict cutoff (default 5).")] int conflictCutoff = 5,
        [Description("-r rounds of the overlap corrector (default 1).")] int overlapRounds = 1,
        [Description("--learn: learn the k-mer threshold (default false).")] bool learn = false,
        [Description("srand seed for learn (0 = current time, as the program).")] int learnSeed = 0,
        [Description("--metrics: also return the metrics text (default false).")] bool metrics = false,
        [Description("Reads to build the index from when they differ from the corrected reads (-p).")] string[]? indexReads = null)
    {
        RequireItems(reads);
        RequireItems(readIds);
        RequireItems(qualities);
        RequireItems(indexReads);
        var input = SgaNamedReads(reads, readIds, qualities, nameof(reads));
        var index = indexReads is null ? null : SgaNamedReads(indexReads, null, null, nameof(indexReads));
        if (!Enum.TryParse(algorithm, ignoreCase: true, out SgaCorrectionAlgorithm parsed) || !Enum.IsDefined(parsed))
            throw new ArgumentException("algorithm must be \"kmer\", \"hybrid\" or \"overlap\".", nameof(algorithm));
        ArgumentOutOfRangeException.ThrowIfNegative(learnSeed);
        var options = new SgaCorrectOptions
        {
            Algorithm = parsed, KmerLength = kmerLength, KmerThreshold = kmerThreshold, KmerRounds = kmerRounds, CountOffset = countOffset, Discard = discard, ErrorRate = errorRate,
            MinOverlap = minOverlap, MinCountMaxBase = minCountMaxBase, BaseThreshold = baseThreshold, ConflictCutoff = conflictCutoff, OverlapRounds = overlapRounds,
            Learn = learn, LearnSeed = (uint)learnSeed, Metrics = metrics,
        };
        var r = SgaRun(() => SequenceAssembler.SgaCorrect(input, options, index));
        return new SgaCorrectToolResult(r.Reads.Select(x => x.Id).ToArray(), r.Reads.Select(x => x.Sequence).ToArray(), r.Reads.Select(x => x.KmerPassed).ToArray(),
            r.Reads.Select(x => x.OverlapPassed).ToArray(), r.KmerPassed, r.OverlapPassed, r.Failed, r.KmerThreshold, r.Output, r.DiscardOutput, metrics ? r.Metrics : null);
    }

    [McpServerTool(Name = "sga_scaffold", Title = "Assembly — sga scaffold (order and orient contigs from distance estimates)", ReadOnly = true)]
    [Description("sga scaffold of SGA 0.10.15: builds the scaffold graph from paired-end / mate-pair distance estimates (ABySS DistanceEst .de text, e.g. from abyss_distance_est or sga-bam2de), removes repeats by the A-statistic file of sga-astat, polymorphic contigs, inconsistent links and cycles, and writes the .scaf text (first contig, then id,distance,sd,direction,orientation,type links), equal to the program's including line order and strand. minCopyNumber defaults to the 0.3 of the code (the help text says 0.5). With strict or maxSvSize, when several graph walks qualify the program's choice depends on heap addresses; here the walks are taken in creation order.")]
    public static SgaScaffoldToolResult SgaScaffold(
        [Description("Contig sequences.")] string[] contigs,
        [Description("Contig ids, as named in the estimate files.")] string[] contigIds,
        [Description("Texts of the --pe distance estimate files.")] string[]? pairedEndEstimates = null,
        [Description("Texts of the --mate-pair distance estimate files.")] string[]? matePairEstimates = null,
        [Description("Text of the -a A-statistic file (6 tab-separated columns).")] string? aStatistic = null,
        [Description("-m minimum contig length (default 0).")] int minContigLength = 0,
        [Description("-u A-statistic above which a contig is unique (default 20).")] double uniqueAStatistic = 20.0,
        [Description("-c minimum estimated copy number (default 0.3).")] double minCopyNumber = 0.3,
        [Description("-s collapse structural variation smaller than this (default 0 = off).")] int maxSvSize = 0,
        [Description("--remove-conflicting (default false).")] bool removeConflicting = false,
        [Description("--strict (default false).")] bool strict = false)
    {
        RequireItems(contigs);
        RequireItems(contigIds);
        RequireItems(pairedEndEstimates);
        RequireItems(matePairEstimates);
        ArgumentNullException.ThrowIfNull(contigIds);
        var input = SgaNamedReads(contigs, contigIds, null, nameof(contigs));
        if ((pairedEndEstimates?.Length ?? 0) + (matePairEstimates?.Length ?? 0) == 0)
            throw new ArgumentException("At least one distance estimate file must be given (--pe / --mate-pair).", nameof(pairedEndEstimates));
        var options = new SgaScaffoldOptions
        {
            MinContigLength = minContigLength, UniqueAStatistic = uniqueAStatistic, MinCopyNumber = minCopyNumber == 0.3 ? 0.3f : minCopyNumber,
            MaxSvSize = maxSvSize, RemoveConflicting = removeConflicting, Strict = strict,
        };
        var r = SgaRun(() => SequenceAssembler.SgaScaffold(input, pairedEndEstimates, matePairEstimates, aStatistic, options));
        return new SgaScaffoldToolResult(r.Scaffolds, r.ScaffoldCount, r.ContigCount, r.SingletonCount, r.CycleVertices.ToArray());
    }

    [McpServerTool(Name = "sga_scaffold2fasta", Title = "Assembly — sga scaffold2fasta (sequences of a .scaf file)", ReadOnly = true)]
    [Description("sga scaffold2fasta of SGA 0.10.15: FASTA of the scaffolds of a .scaf file. Give contigs and contigIds (-f) or asqg (-a, the contig graph of sga assemble); only with the graph are gaps filled by walks (graphResolve unique, best-unique, best-any or none). useOverlap joins contigs with a negative estimate by their overlap (≥ 20 bases, error rate < 0.05); other gaps become at least minGapLength N.")]
    public static SgaScaffoldFastaToolResult SgaScaffold2Fasta(
        [Description("Text of the .scaf file.")] string scaffolds,
        [Description("Contig sequences (-f).")] string[]? contigs = null,
        [Description("Contig ids (-f).")] string[]? contigIds = null,
        [Description("ASQG contig graph text (-a).")] string? asqg = null,
        [Description("-g: unique (default), best-unique, best-any or none.")] string graphResolve = "unique",
        [Description("-d accepted distance in standard deviations (default 3).")] double distanceFactor = 3.0,
        [Description("--use-overlap (default false).")] bool useOverlap = false,
        [Description("--min-gap-length (default 25).")] int minGapLength = 25,
        [Description("--no-singleton (default false).")] bool noSingletons = false,
        [Description("--write-unplaced (default false).")] bool writeUnplaced = false,
        [Description("--write-names (default false).")] bool writeNames = false,
        [Description("-m shortest unplaced contig written (default 200).")] int minLength = 200)
    {
        RequireItems(contigs);
        RequireItems(contigIds);
        ArgumentNullException.ThrowIfNull(scaffolds);
        if ((contigs is null) != (contigIds is null))
            throw new ArgumentException("contigs and contigIds go together.", nameof(contigIds));
        var input = contigs is null ? null : SgaNamedReads(contigs, contigIds, null, nameof(contigs));
        if (!Enum.TryParse(graphResolve?.Replace("-", "", StringComparison.Ordinal), ignoreCase: true, out SgaGraphResolveMode mode) || !Enum.IsDefined(mode))
            throw new ArgumentException("graphResolve must be \"unique\", \"best-unique\", \"best-any\" or \"none\".", nameof(graphResolve));
        var options = new SgaScaffold2FastaOptions
        {
            GraphResolve = mode, DistanceFactor = (float)distanceFactor, UseOverlap = useOverlap, MinGapLength = minGapLength, NoSingletons = noSingletons,
            WriteUnplaced = writeUnplaced, WriteNames = writeNames, MinLength = minLength,
        };
        var r = SgaRun(() => SequenceAssembler.SgaScaffoldToFasta(scaffolds, input, asqg, options));
        return new SgaScaffoldFastaToolResult(r.Fasta, r.ScaffoldCount, r.GapsAttempted, r.GapsResolved);
    }

    [McpServerTool(Name = "sga_gapfill", Title = "Assembly — sga gapfill (close scaffold gaps with read de Bruijn walks)", ReadOnly = true)]
    [Description("sga gapfill of SGA 0.10.15: closes the runs of N in scaffolds (e.g. the output of sga_scaffold2fasta) with walks through the de Bruijn graph of the reads. For k = startKmer, startKmer - 10, ... down to endKmer, the nearest k-mer (within 50 bases) seen more than 3 times on each side of a gap anchors the search over k-mers seen at least 3 times; the walk closest to the gap estimate is used when within 100 bases. Returns the output file (FASTA, or FASTQ for FASTQ input) and the program's counters. Fails where the program crashes (a gap still open and the next k below zero).")]
    public static SgaGapFillToolResult SgaGapFill(
        [Description("Text of the scaffold file (FASTA or FASTQ); gaps are upper-case N runs; the file must end with a newline.")] string scaffolds,
        [Description("Reads of the FM-index (A, C, G, T).")] string[] reads,
        [Description("-s first k-mer size (default 91).")] int startKmer = 91,
        [Description("-e last k-mer size (default 51).")] int endKmer = 51)
    {
        RequireItems(reads);
        ArgumentNullException.ThrowIfNull(scaffolds);
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Any(r => r is null))
            throw new ArgumentException("A read is null", nameof(reads));
        var r = SgaRun(() => SequenceAssembler.SgaGapFill(scaffolds, reads, new SgaGapFillOptions { StartKmer = startKmer, EndKmer = endKmer }));
        return new SgaGapFillToolResult(
            r.Output, r.GapsAttempted, r.GapsFilled, r.FailedNoAnchor, r.FailedNoPath, r.FailedSearchAborted, r.FailedWalk, r.FailedSize);
    }

    [McpServerTool(Name = "sga_astat", Title = "Assembly — sga-astat (Myers A-statistic of contigs)", ReadOnly = true)]
    [Description("sga-astat.py of SGA 0.10.15: Myers' A-statistic and copy number of every contig from the reads aligned to it (SAM; the script reads the same from BAM). The arrival rate comes from the longest contigs and is re-estimated from contigs with an A-statistic above 30. Returns the .astat text sga_scaffold reads. Fails where the script divides by zero.")]
    public static SgaAStatToolResult SgaAStat(
        [Description("SAM lines: @SQ header lines and alignment records in file order.")] string[] samLines,
        [Description("-m: only contigs at least this long are written and re-estimate the rate (default 0).")] int minLength = 0,
        [Description("-b: longest contigs of the initial estimate (default 20).")] int bootstrapContigs = 20,
        [Description("-n: bootstrap iterations (default 3).")] int iterations = 3,
        [Description("-g: genome size; 0 (default) estimates it.")] long genomeSize = 0,
        [Description("--no-duplicates: count consecutive alignments at one position once.")] bool noDuplicates = false)
    {
        RequireItems(samLines);
        ArgumentNullException.ThrowIfNull(samLines);
        var options = new SgaAStatOptions
        {
            MinLength = minLength, BootstrapContigs = bootstrapContigs, Iterations = iterations, GenomeSize = genomeSize, NoDuplicates = noDuplicates,
        };
        var r = SgaRun(() => SequenceAssembler.SgaAStat(samLines, options));
        return new SgaAStatToolResult(r.AStat, r.ArrivalRate, r.GenomeSize);
    }

    [McpServerTool(Name = "sga_bam2de", Title = "Assembly — sga-bam2de (distance estimates from read pairs on contigs)", ReadOnly = true)]
    [Description("sga-bam2de.pl of SGA 0.10.15: distance estimates between contigs for sga_scaffold from read pairs aligned to the contigs (SAM, e.g. bwa_aln with reads2, maxGapOpens 0 and noSmithWaterman, as sga-align does). It runs abyss-fixmate, drops fragment sizes seen fewer than 3 times and runs DistanceEst. Returns the .de and .hist texts. Alignments shorter than minAlign (100) are ignored: lower it for short reads.")]
    public static SgaBamToDeToolResult SgaBamToDe(
        [Description("SAM lines: @SQ header lines and alignment records.")] string[] samLines,
        [Description("-n: minimum pairs linking two contigs (default 5).")] int minPairs = 5,
        [Description("-m: minimum contig length (default 200).")] int minContigLength = 200,
        [Description("--mind: smallest distance tested (default -99).")] int minDistance = -99,
        [Description("--mina: minimum alignment length (default 100).")] int minAlign = 100,
        [Description("-k passed to DistanceEst (default 99).")] int kmer = 99)
    {
        RequireItems(samLines);
        ArgumentNullException.ThrowIfNull(samLines);
        var options = new SgaBamToDeOptions
        {
            MinPairs = minPairs, MinContigLength = minContigLength, MinDistance = minDistance, MinAlign = minAlign, Kmer = kmer,
        };
        var r = SgaRun(() => SequenceAssembler.SgaBamToDe(samLines, options));
        return new SgaBamToDeToolResult(r.De, r.Histogram);
    }

    [McpServerTool(Name = "sga_filter_bam", Title = "Assembly — sga filterBAM (remove erroneous mate pairs before scaffolding)", ReadOnly = true)]
    [Description("sga filterBAM of SGA 0.10.15: removes mate-pair alignments before scaffolding. Consecutive primary records form a pair; dropped are pairs with an unmapped read, mapping quality below minQuality, forward-reverse orientation on one contig, or a read within 500 bases of a contig end when on two contigs; optionally a too-deep 31-mer (indexReads with maxKmerDepth). With asqg only pairs joined by a fragment shorter than maxDistance are kept (as the program does, although its help says discarded). maxErrorRate works only on BAM NM tags of signed types, never on samtools BAM. Give samLines or bamFile; returns the kept records as SAM and the counters (totalPairs is the pair count plus 1, as printed).")]
    public static SgaFilterBamToolResult SgaFilterBam(
        [Description("SAM lines (header and records, mates adjacent); converted to BAM as samtools view -b does.")] string[]? samLines = null,
        [Description("BAM file on the server (instead of samLines).")] string? bamFile = null,
        [Description("-a: text of the ASQG contig graph.")] string? asqg = null,
        [Description("-d: longest short fragment (default 700).")] int maxDistance = 700,
        [Description("-e: largest NM / read length (default 1).")] double maxErrorRate = 1.0,
        [Description("-q: smallest mapping quality (default 10).")] int minQuality = 10,
        [Description("-p: reads of the FM-index for the depth filter.")] string[]? indexReads = null,
        [Description("-x: largest 31-mer depth (default -1 = off).")] int maxKmerDepth = -1)
    {
        RequireItems(samLines);
        RequireItems(indexReads);
        if ((samLines is null) == string.IsNullOrEmpty(bamFile))
            throw new ArgumentException("Give exactly one of samLines and bamFile.", nameof(samLines));
        if (indexReads is not null && indexReads.Any(r => r is null))
            throw new ArgumentException("A read is null", nameof(indexReads));
        var options = new SgaFilterBamOptions
        {
            Asqg = asqg, MaxDistance = maxDistance, MaxErrorRate = maxErrorRate, MinQuality = minQuality, IndexReads = indexReads, MaxKmerDepth = maxKmerDepth,
        };
        var (result, lines) = SgaRun(() =>
        {
            try
            {
                var bam = samLines is null ? File.ReadAllBytes(bamFile!) : global::Seqeron.Genomics.IO.BamWriter.FromSamLines(samLines);
                var filtered = SequenceAssembler.SgaFilterBam(bam, options);
                return (filtered, global::Seqeron.Genomics.IO.BamReader.Read(filtered.Bam).ToSamLines());
            }
            catch (Exception e) when (e is IOException or InvalidDataException or UnauthorizedAccessException)
            {
                throw new ArgumentException(e.Message, e);
            }
        });
        return new SgaFilterBamToolResult(
            [.. lines], result.TotalPairs, result.PairsWritten, result.Unmapped, result.ByDistance, result.ByErrorRate, result.ByQuality, result.ByDepth,
            result.ByOrientation, result.CloseToEnd);
    }

    [McpServerTool(Name = "sga_preqc", Title = "Assembly — sga preqc (pre-assembly quality report)", ReadOnly = true)]
    [Description("sga preqc of SGA 0.10.15: the JSON report on a read set (QualityScores, GenomeSize, BranchClassification, SimulateAssembly, GCDistribution, FragmentSize, KmerDistribution, FirstErrorPosition, ErrorsPerBase, UnipathLength, PCRDuplicates), with the program's unseeded rand() sampling, equal to its standard output. Pairs are adjacent reads. It draws millions of samples: expect seconds to minutes. diploidReferenceMode reports only the branch classification of a reference sequence set; simple only the quality scores.")]
    public static SgaPreqcToolResult SgaPreqc(
        [Description("Reads in file order (A, C, G, T; any sequence with simple); pairs adjacent.")] string[] reads,
        [Description("Phred+33 qualities, one string per read (omit for FASTA: empty quality arrays).")] string[]? qualities = null,
        [Description("--simple (default false).")] bool simple = false,
        [Description("--diploid-reference-mode (default false).")] bool diploidReferenceMode = false,
        [Description("--force-EM (default false).")] bool forceEm = false,
        [Description("--max-contig-length (default 50000).")] int maxContigLength = 50000,
        [Description("--reference: sequences for the reference GC proportions.")] string[]? reference = null)
    {
        RequireItems(reads);
        RequireItems(qualities);
        RequireItems(reference);
        var input = SgaNamedReads(reads, null, qualities, nameof(reads));
        var options = new SgaPreqcOptions { Simple = simple, DiploidReferenceMode = diploidReferenceMode, ForceEm = forceEm, MaxContigLength = maxContigLength, Reference = reference };
        return new SgaPreqcToolResult(SgaRun(() => SequenceAssembler.SgaPreqc(input, options)));
    }
}
