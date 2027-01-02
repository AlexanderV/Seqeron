using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>abyss_sealer</c>: the files the binary writes.</summary>
public record AbyssSealerResultDto(string Scaffolds, string Merged, string Log, string Flanks1, string Flanks2, string Gaps, string Trace, int GapsFound, int GapsClosed);

/// <summary><c>SEALER_OPTIONS</c> and <c>sealer_ks</c> of the <c>seal-scaffolds</c> goal of <c>abyss_pe</c>.</summary>
public record AbyssPeSealerDto(string BloomSize, int[]? KmerSizes = null, int FlankLength = 100, int MaxGapLength = 800, int MaxPaths = 2, int? MaxCost = 100000,
    int? MaxBranches = null, int? MaxMismatches = null, int? MaxFlankMismatches = null, bool FixErrors = false, bool Mask = false, int TrimQuality = 0);

public partial class AlignmentTools
{
    [McpServerTool(Name = "abyss_sealer", Title = "Assembly — ABySS abyss-sealer (Close Scaffold Gaps)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-sealer: closes the gaps (runs of N) of scaffolds with reads. The scaftig ends on both sides of a gap are connected by Konnector's constrained bidirectional search on the de Bruijn graph of a Bloom filter of the reads (k-mers seen at least twice); several paths are replaced by their consensus; each k closes what the earlier ones left. Returns the _scaffold.fa, _merged.fa, _log.txt, flank, gap and search-trace files. Compared byte for byte with the real binary (-j1) on 900 generated runs. The binary's -P nolimit / -n (std::bad_alloc) are not offered.")]
    public static AbyssSealerResultDto AbyssSealer(
        [Description("-S: scaffolds in FASTA format.")] string scaffoldFasta,
        [Description("The reads of all read files (empty when bloomFiltersBase64 covers every k).")] string[] reads,
        [Description("-b: Bloom filter size in bytes such as 500M (k, M, G = powers of 1024; at least 2000 bytes). Needed unless bloomFiltersBase64 covers every k.")] string? bloomSize = null,
        [Description("-k: k-mer sizes (1-192), tried in this order (default 90,80,70,60,50,40,30 as abyss-pe passes).")] int[]? kmerSizes = null,
        [Description("FASTQ quality strings of the reads (omit for FASTA).")] string[]? quality = null,
        [Description("-L: flank length (default 100).")] int flankLength = 100,
        [Description("-G: maximum gap size (default 800).")] int maxGapLength = 800,
        [Description("-P: maximum number of alternate paths merged (0-100000, default 2).")] int maxPaths = 2,
        [Description("-C: maximum search cost (default 100000; null = nolimit).")] int? maxCost = 100000,
        [Description("-B: maximum branches (default nolimit).")] int? maxBranches = null,
        [Description("-M: maximum mismatches between alternate paths (default nolimit).")] int? maxMismatches = null,
        [Description("-m: maximum mismatches between path and flanks (default nolimit); as in the binary it only changes the log counters.")] int? maxFlankMismatches = null,
        [Description("-e: correct single-base errors of flanks with no k-mer in the filter.")] bool fixErrors = false,
        [Description("--mask: lower-case the bases not in the flanks.")] bool mask = false,
        [Description("--lower: lower-case IUPAC letters are gaps too.")] bool lower = false,
        [Description("--trim-masked (default, as the binary behaves): remove lower-case ends of reads and scaffolds.")] bool trimMasked = true,
        [Description("-q: trim read ends below this quality (default 0 = off).")] int trimQuality = 0,
        [Description("--illumina-quality: quality offset 64.")] bool illuminaQuality = false,
        [Description("-f: minimum merged length.")] int minFrag = 0,
        [Description("-s: memory limit of one search such as 500M (default).")] string searchMemory = "500M",
        [Description("-i: prebuilt Bloom filter files of abyss-bloom build (-t konnector), base64, for the first k-mer sizes in order.")] string[]? bloomFiltersBase64 = null)
    {
        RequireItems(reads);
        RequireItems(quality);
        RequireItems(bloomFiltersBase64);
        if (scaffoldFasta is null) throw new ArgumentException("scaffoldFasta cannot be null", nameof(scaffoldFasta));
        if (reads is null) throw new ArgumentException("reads cannot be null", nameof(reads));
        if (quality != null && quality.Length != reads.Length) throw new ArgumentException("quality must hold one string per read.", nameof(quality));
        var options = new AbyssSealerOptions(kmerSizes ?? AbyssSealerOptions.AbyssPeKmerSizes)
        {
            BloomSize = bloomSize is null ? null : SequenceAssembler.ParseAbyssByteSize(bloomSize),
            BloomFilters = bloomFiltersBase64?.Select(Convert.FromBase64String).ToList(),
            FlankLength = flankLength, MaxGapLength = maxGapLength, MaxPaths = maxPaths, MaxCost = maxCost, MaxBranches = maxBranches,
            MaxMismatches = maxMismatches, MaxFlankMismatches = maxFlankMismatches, FixErrors = fixErrors, Mask = mask, Lower = lower, TrimMasked = trimMasked,
            TrimQuality = trimQuality, QualityOffset = illuminaQuality ? 64 : 33, MinFrag = minFrag,
            SearchMemory = searchMemory == "0" ? 0 : SequenceAssembler.ParseAbyssByteSize(searchMemory),
        };
        var r = SequenceAssembler.AbyssSealer(scaffoldFasta, reads.Select((s, i) => new AbyssPeRead(s, quality?[i])).ToList(), options);
        return new AbyssSealerResultDto(r.Scaffolds, r.Merged, r.Log, r.Flanks1, r.Flanks2, r.Gaps, r.Trace, r.GapsFound, r.GapsClosed);
    }

    [McpServerTool(Name = "abyss_fatoagp", Title = "Assembly — ABySS abyss-fatoagp (Scaftigs and AGP from Scaffolds)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-fatoagp (abyss-pe goal scaftigs): splits scaffolds at their runs of N into scaftigs (contigSCAFFOLD_n) and describes them in AGP (objects scaffoldSCAFFOLD, gaps N scaffold yes paired-ends). Scaftigs shorter than minScaftigLength are turned into N, terminal N are removed, scaffolds with fewer than minScaffoldLength A, C, G, T are left out. Equal to the real script on 400 generated files. To write AGP from your own parts use format_agp (Chromosome server).")]
    public static AbyssFatoAgpResult AbyssFatoAgp(
        [Description("Scaffolds in FASTA format, one sequence line per record.")] string fasta,
        [Description("-s: minimum scaffold length in A, C, G, T (default 200).")] int minScaffoldLength = 200,
        [Description("-S: minimum scaftig length (default 50).")] int minScaftigLength = 50)
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        return SequenceAssembler.AbyssFatoAgp(fasta, new AbyssFatoAgpOptions { MinScaffoldLength = minScaffoldLength, MinScaftigLength = minScaftigLength });
    }

    [McpServerTool(Name = "abyss_long_seq_dist", Title = "Assembly — ABySS abyss-longseqdist (Contig Links from Long Sequences)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-longseqdist (abyss-pe long= stage): from SAM alignments of long sequences to contigs (the records of one query adjacent), every pair of alignments to two different contigs gives an edge of the contig graph, counted over the sequences; returns the dot graph. Unmapped and mapping-quality-0 records are skipped.")]
    public static string AbyssLongSeqDist(
        [Description("SAM lines, header first (@SQ lines define the contigs).")] string[] samLines,
        [Description("-k k-mer size.")] int k,
        [Description("--min-gap: distance and standard deviation of every estimate (default 200).")] int minGap = 200)
    {
        RequireItems(samLines);
        if (samLines is null || samLines.Any(l => l is null)) throw new ArgumentException("samLines cannot be null", nameof(samLines));
        return SequenceAssembler.AbyssLongSeqDist(samLines, k, minGap);
    }
}
