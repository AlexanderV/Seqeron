using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>One output file of <c>abyss_pe</c>.</summary>
public record AbyssPeFileDto(string Name, string Content);

/// <summary>Result of <c>abyss_pe</c>.</summary>
public record AbyssPeResultDto(string Unitigs, string Contigs, string Scaffolds, string ScaffoldGraph, string Stats, AbyssPeFileDto[]? Files, string? LongScaffolds = null, AbyssPeDbRowDto[]? Database = null,
    string? Scaftigs = null, string? ScaftigsAgp = null, string? SealedScaffolds = null);

/// <summary>One row of the <c>db=</c> statistics: the table and its counter columns that are not NULL.</summary>
public record AbyssPeDbRowDto(string Table, Dictionary<string, int> Counters);

/// <summary>A further paired-end or mate-pair library of <c>abyss_pe</c>.</summary>
public record AbyssPeLibraryDto(string Name, string[] Reads1, string[] Reads2, string[]? Quality1 = null, string[]? Quality2 = null, bool PairedEnd = true, bool MatePair = false, int? S = null, int? N = null, int? L = null, AbyssPeDistanceEstStageOptions? DistanceEst = null);

/// <summary>A <c>long=</c> library of <c>abyss_pe</c>.</summary>
public record AbyssPeLongLibraryDto(string Name, string[] Sequences);

/// <summary>Result of <c>abyss_merge_contigs</c>.</summary>
public record AbyssMergeContigsResultDto(string Fasta, string Graph, string[] Warnings);

/// <summary>Result of <c>abyss_overlap</c>.</summary>
public record AbyssOverlapResultDto(string Fasta, string Graph, string Stdout);

/// <summary>Result of <c>abyss_simple_graph</c>.</summary>
public record AbyssSimpleGraphResultDto(AbyssPathDto[] Paths, string Stdout);

public partial class AlignmentTools
{
    private static AbyssGraphFormat ParseAbyssGraphFormat(string value, string name) => value?.ToLowerInvariant() switch
    {
        "adj" => AbyssGraphFormat.Adj,
        "dot" or "gv" => AbyssGraphFormat.Dot,
        "dot-meancov" => AbyssGraphFormat.DotMeanCov,
        "gfa" or "gfa1" => AbyssGraphFormat.Gfa1,
        "gfa2" => AbyssGraphFormat.Gfa2,
        "asqg" => AbyssGraphFormat.Asqg,
        "sam" => AbyssGraphFormat.Sam,
        _ => throw new ArgumentException("the graph format must be adj, dot, dot-meancov, gfa1, gfa2, asqg or sam.", name),
    };

    [McpServerTool(Name = "abyss_pe", Title = "Assembly — ABySS abyss-pe (Unitigs, Contigs, Scaffolds)", ReadOnly = true)]
    [Description("The abyss-pe pipeline of ABySS 2.3.7 for paired-end libraries, mate-pair libraries (mp=), single-end reads only (se=: reads1 and reads2 empty; the default goals are then unitigs and stats, and goal names the others) and long sequences (long=), with the single-process ABYSS, with np1 mpirun -np 1 ABYSS-P, or with bloomSize (B=) abyss-bloom-dbg and abyss-rresolver-short: ABYSS (FASTQ reads are trimmed with q), AdjList, abyss-filtergraph, MergeContigs, PopBubbles (unitigs), abyss-map, abyss-fixmate, DistanceEst, abyss-todot, Overlap, SimpleGraph, MergePaths, PathOverlap, PathConsensus (contigs), abyss-scaffold (scaffolds), bwa mem and abyss-longseqdist (long scaffolds), abyss-fac and the .md/.html statistics. reads1/reads2 are the first paired-end library; libraries adds further ones. Returns unitigs, contigs, scaffolds, the scaffold graph, the stats table and, with longLibraries, long scaffolds; allFiles also returns every output file. K= without bloomSize assembles with the paired de Bruijn graph (abyss-paired-dbg, abyss-filtergraph --assemble). aligner=kaligner (KAligner, ParseAligns), bwamem, bwa, bowtie or bowtie2 replace abyss-map (aligner=dida is not offered); db=true returns the counters of the SQLite database (11 tables); cs=1 replaces PathConsensus by KAligner and Consensus (use contigsOnly: real abyss-pe cs=1 stops at scaffolding when Consensus writes contigs out of id order). scaftigs=true adds the goal scaftigs (abyss-fatoagp), sealScaffolds the goal seal-scaffolds (abyss-sealer on the scaffolds with the paired-end and single-end reads). Output files were compared byte for byte with real abyss-pe on generated runs; stageOptions are the *_OPTIONS variables, typed per stage. Where real abyss-pe stops with an error (empty histogram, forward-forward library, range N for a mate-pair library, no contigs) the tool fails. Intended for small genomes (the k-mer table, the FM-index and all files are held in memory).")]
    public static AbyssPeResultDto AbyssPe(
        [Description("Read 1 of every pair of the first paired-end library (empty for single-end reads only).")] string[] reads1,
        [Description("Read 2 of every pair, same order.")] string[] reads2,
        [Description("k: the k-mer size (5-192).")] int k,
        [Description("se: unpaired reads, used by the k-mer assembly only; with empty reads1 and reads2 they are the whole input.")] string[]? singleReads = null,
        [Description("s: minimum seed contig length (default 1000).")] int s = 1000,
        [Description("n: minimum number of pairs (default 10).")] int n = 10,
        [Description("l: minimum alignment length (default 40).")] int l = 40,
        [Description("S: scaffolding seed length or range min-max (default 100-5000).")] string scaffoldS = "100-5000",
        [Description("N: scaffolding number of pairs or range (default 15-20).")] string scaffoldN = "15-20",
        [Description("graph: adj, dot (default), gfa1 or gfa2.")] string graph = "dot",
        [Description("m: minimum AdjList overlap (default k-1 for k <= 50, else 50).")] int? m = null,
        [Description("p: minimum identity of bubble branches (default 0.9).")] double p = 0.9,
        [Description("a: maximum branches of a bubble (default: the binaries' 2 / 4).")] int? a = null,
        [Description("b: bubble length of ABYSS and PopBubbles (default 3k / 10000).")] int? b = null,
        [Description("d: SimpleGraph distance error (default 6).")] int d = 6,
        [Description("G: expected genome size for statistics and scaffolding (0 = not given).")] long genomeSize = 0,
        [Description("ss=1: strand-specific library.")] bool strandSpecific = false,
        [Description("e: ABYSS erosion coverage (default from the k-mer histogram).")] int? erode = null,
        [Description("E: ABYSS per-strand erosion coverage.")] int? erodeStrand = null,
        [Description("t: ABYSS tip length (default k).")] int? trimLength = null,
        [Description("c: ABYSS minimum contig k-mer coverage.")] int? coverage = null,
        [Description("kc: ABYSS minimum k-mer multiplicity.")] int kmerCoverage = 0,
        [Description("name: prefix of the output files (default abyss).")] string name = "abyss",
        [Description("Also return every file the pipeline writes.")] bool allFiles = false,
        [Description("FASTQ quality strings of reads1 (omit for FASTA).")] string[]? quality1 = null,
        [Description("FASTQ quality strings of reads2.")] string[]? quality2 = null,
        [Description("q: quality threshold for trimming the ends of FASTQ reads before the assembly (default 3).")] int trimQuality = 3,
        [Description("Q: mask FASTQ bases below this quality as N in the assembly reads (0 = off).")] int maskQuality = 0,
        [Description("The quality offset is 64 (ABYSS_OPTIONS=--illumina-quality).")] bool illuminaQuality = false,
        [Description("Further libraries: name, reads1, reads2, quality1, quality2, pairedEnd (in lib), matePair (in mp), s, n, l, distanceEst (NAME_de: minMapQuality, minDistance, maxDistance, reverseForward, method). A mate-pair library needs a single number scaffoldN or scaffoldDeN.")] AbyssPeLibraryDto[]? libraries = null,
        [Description("long= libraries (name, sequences): long reads or transcripts used to join the scaffolds.")] AbyssPeLongLibraryDto[]? longLibraries = null,
        [Description("L: minimum alignment length of mate-pair-only libraries (default l).")] int? matePairL = null,
        [Description("np=1: assemble unitigs as mpirun -np 1 ABYSS-P does.")] bool np1 = false,
        [Description("B: Bloom filter size such as 100M (k, M, G = powers of 1024). Switches to abyss-bloom-dbg and abyss-rresolver-short; e, E and c are then not accepted.")] string? bloomSize = null,
        [Description("H: hash functions of abyss-bloom-dbg (with bloomSize, default 4).")] int? bloomHashes = null,
        [Description("x: spaced seed of abyss-bloom-dbg (with bloomSize), a symmetric 0/1 string of length k.")] string? spacedSeed = null,
        [Description("K: with bloomSize the half length of a paired spaced seed of abyss-bloom-dbg; without it the paired de Bruijn assembler abyss-paired-dbg (np1: abyss-paired-dbg-mpi and AdjList -K) with pairs of K-mers spanning k >= 2K bases.")] int singleKmer = 0,
        [Description("aligner: map (default), map-ssq, kaligner, bwamem, bwa (bwa aln / samse), bowtie (bowtie -S, Bowtie 1 -n 2 mode; FASTQ reads), bowtie2 (bowtie2 --local; FASTQ reads) or bwasw (bwa bwasw; the wrapper normally drops every second read, so the run fails as the real one does); ss=1 always uses map.")] string aligner = "map",
        [Description("cs=1: contigs are the Consensus of KAligner alignments instead of PathConsensus.")] bool cs = false,
        [Description("Stop after the goals contigs contigs-graph (no scaffolds and statistics).")] bool contigsOnly = false,
        [Description("db=: also return the counters each tool writes to the SQLite database (without run id, time, path, command line and library names), in execution order. Fails, as the real pipeline does, with aligner=kaligner, bwa, bwamem, bwasw, bowtie or bowtie2 and when DistanceEst has a single contig.")] bool db = false,
        [Description("xtip=1: abyss-filtergraph -t 2k removes tips shorter than 2k.")] bool xtip = false,
        [Description("SIMPLEGRAPH_OPTIONS=--max-cost=: search limit of SimpleGraph (0 to 4294967295; default 100000).")] long? simpleGraphMaxCost = null,
        [Description("Goal scaftigs: also return the scaftigs and their AGP.")] bool scaftigs = false,
        [Description("FATOAGP_OPTIONS -s: minimum scaffold length of the scaftigs goal (default 200).")] int scaftigsMinScaffoldLength = 200,
        [Description("FATOAGP_OPTIONS -S: minimum scaftig length (default 50).")] int scaftigsMinLength = 50,
        [Description("Goal seal-scaffolds: SEALER_OPTIONS (bloomSize is required, abyss-pe passes no -b) and sealer_ks (kmerSizes, default 90,80,70,60,50,40,30).")] AbyssPeSealerDto? sealScaffolds = null,
        [Description("Goals: default (scaffolds and stats; single-end reads only: unitigs and stats), unitigs (unitigs unitigs-graph), contigs (contigs contigs-graph, as contigsOnly) or scaffolds (scaffolds and stats, also for single-end reads only). scaffoldGraph holds the graph of the last level built.")] string goal = "default",
        [Description("The *_OPTIONS variables, one object per stage; each value replaces what the pipeline passes: abyss (ABYSS_OPTIONS: chastity, trimMasked), rResolver, filterGraph, popBubbles, map (minAlign), fixMate (minAlign, printAll), distanceEst, scaffoldDistanceEst (SCAFFOLD_DE_OPTIONS, default distanceEst), overlap, simpleGraph, mergePaths, pathConsensus, scaffold (n, s, minGap, maxGap, complex, lineSearch), longSeqDist (minGap), fac (minLength, genomeSize, countAmbiguous, trimMasked).")] AbyssPeStageOptions? stageOptions = null,
        [Description("SCAFFOLD_DE_S: minimum seed length of DistanceEst for mate-pair-only libraries (default: the start of scaffoldS).")] int? scaffoldDeS = null,
        [Description("SCAFFOLD_DE_N: minimum number of pairs of DistanceEst for mate-pair-only libraries (default scaffoldN).")] int? scaffoldDeN = null)
    {
        RequireItems(reads1);
        RequireItems(reads2);
        RequireItems(singleReads);
        RequireItems(quality1);
        RequireItems(quality2);
        RequireItems(libraries);
        RequireItems(longLibraries);
        if (reads1 is null) throw new ArgumentException("reads1 cannot be null", nameof(reads1));
        if (reads2 is null || reads2.Length != reads1.Length) throw new ArgumentException("reads2 must hold one read per read1.", nameof(reads2));
        var options = new AbyssPeOptions(k)
        {
            Name = name, S = s, N = n, L = l, ScaffoldS = scaffoldS, ScaffoldN = scaffoldN, Graph = ParseAbyssGraphFormat(graph, nameof(graph)), M = m, P = p, A = a, B = b, D = d,
            GenomeSize = genomeSize, StrandSpecific = strandSpecific, Assembly = new AbyssAssemblyOptions(erode, erodeStrand, trimLength, coverage, kmerCoverage),
            TrimQuality = trimQuality, MaskQuality = maskQuality, QualityOffset = illuminaQuality ? 64 : 33, MatePairL = matePairL, Np1 = np1,
            BloomSize = bloomSize is null ? null : SequenceAssembler.ParseAbyssByteSize(bloomSize), BloomHashes = bloomHashes, SpacedSeed = spacedSeed, SingleKmer = singleKmer,
            Aligner = aligner?.ToLowerInvariant() switch
            {
                "map" => AbyssPeAligner.Map,
                "kaligner" => AbyssPeAligner.KAligner,
                "bwamem" => AbyssPeAligner.BwaMem,
                "map-ssq" => AbyssPeAligner.MapSsq,
                "bwa" => AbyssPeAligner.Bwa,
                "bwasw" => AbyssPeAligner.BwaSw,
                "bowtie2" => AbyssPeAligner.Bowtie2,
                "bowtie" => AbyssPeAligner.Bowtie,
                _ => throw new ArgumentException("aligner must be map, map-ssq, kaligner, bwamem, bwa, bwasw, bowtie or bowtie2.", nameof(aligner)),
            },
            Goal = goal?.ToLowerInvariant() switch
            {
                "default" => AbyssPeGoal.Default,
                "unitigs" => AbyssPeGoal.Unitigs,
                "contigs" => AbyssPeGoal.Contigs,
                "scaffolds" => AbyssPeGoal.Scaffolds,
                _ => throw new ArgumentException("goal must be default, unitigs, contigs or scaffolds.", nameof(goal)),
            },
            Stages = stageOptions, ScaffoldDeS = scaffoldDeS, ScaffoldDeN = scaffoldDeN,
            Cs = cs, ContigsOnly = contigsOnly, Db = db, XTip = xtip, SimpleGraphMaxCost = ToMaxCost(simpleGraphMaxCost, nameof(simpleGraphMaxCost)),
            Scaftigs = scaftigs ? new AbyssFatoAgpOptions { MinScaffoldLength = scaftigsMinScaffoldLength, MinScaftigLength = scaftigsMinLength } : null,
            Sealer = sealScaffolds is null ? null : ToAbyssSealerOptions(sealScaffolds, illuminaQuality),
        };
        var all = new List<AbyssPeLibrary>();
        if (reads1.Length > 0) all.Add(ToAbyssPeLibrary(new AbyssPeLibraryDto(options.Library, reads1, reads2, quality1, quality2), "q"));
        foreach (var library in libraries ?? [])
        {
            if (library is null) throw new ArgumentException("libraries cannot hold null", nameof(libraries));
            all.Add(ToAbyssPeLibrary(library, library.Name + "q"));
        }

        if (longLibraries?.Any(l => l?.Sequences is null) == true) throw new ArgumentException("every long library needs sequences", nameof(longLibraries));
        var longs = longLibraries?.Select(l => new AbyssPeLongLibrary(l.Name,
            l.Sequences.Select((q, i) => (l.Name + "_" + i.ToString(System.Globalization.CultureInfo.InvariantCulture), q)).ToList())).ToList();
        var r = SequenceAssembler.AbyssPeWithLibraries(all, options, singleReads?.Select(x => new AbyssPeRead(x)).ToList(), longs);
        return new AbyssPeResultDto(r.Unitigs, r.Contigs, r.Scaffolds, r.ScaffoldGraph, r.Stats,
            allFiles ? r.Files.Select(f => new AbyssPeFileDto(f.Key, f.Value)).ToArray() : null, r.LongScaffolds,
            db ? r.Database.Select(row => new AbyssPeDbRowDto(row.Table, row.Counters.ToDictionary(c => c.Key, c => c.Value))).ToArray() : null,
            r.Scaftigs, r.ScaftigsAgp, r.SealedScaffolds);
    }

    private static AbyssSealerOptions ToAbyssSealerOptions(AbyssPeSealerDto sealer, bool illuminaQuality) => new(sealer.KmerSizes ?? AbyssSealerOptions.AbyssPeKmerSizes)
    {
        BloomSize = SequenceAssembler.ParseAbyssByteSize(sealer.BloomSize ?? throw new ArgumentException("sealScaffolds.bloomSize is required.", nameof(sealer))),
        FlankLength = sealer.FlankLength, MaxGapLength = sealer.MaxGapLength, MaxPaths = sealer.MaxPaths, MaxCost = sealer.MaxCost, MaxBranches = sealer.MaxBranches,
        MaxMismatches = sealer.MaxMismatches, MaxFlankMismatches = sealer.MaxFlankMismatches, FixErrors = sealer.FixErrors, Mask = sealer.Mask,
        TrimQuality = sealer.TrimQuality, QualityOffset = illuminaQuality ? 64 : 33,
    };

    private static uint? ToMaxCost(long? value, string name) => value switch
    {
        null => null,
        >= 0 and <= uint.MaxValue => (uint)value.Value,
        _ => throw new ArgumentOutOfRangeException(name, value, "--max-cost is an unsigned 32-bit number."),
    };

    private static AbyssPeLibrary ToAbyssPeLibrary(AbyssPeLibraryDto library, string pairPrefix)
    {
        if (library.Reads1 is null || library.Reads2 is null || library.Reads2.Length != library.Reads1.Length)
            throw new ArgumentException($"library '{library.Name}': reads2 must hold one read per read1.");
        if (library.Quality1 is { } q1 && q1.Length != library.Reads1.Length || library.Quality2 is { } q2 && q2.Length != library.Reads2.Length)
            throw new ArgumentException($"library '{library.Name}': one quality string per read.");
        var pairs = library.Reads1.Select((r, i) => (new AbyssPeRead(r, library.Quality1?[i]), new AbyssPeRead(library.Reads2[i], library.Quality2?[i]))).ToList();
        return new AbyssPeLibrary(library.Name, pairs)
        {
            PairedEnd = library.PairedEnd, MatePair = library.MatePair, S = library.S, N = library.N, L = library.L, DistanceEst = library.DistanceEst,
            PairNames = Enumerable.Range(0, pairs.Count).Select(i => pairPrefix + i.ToString(System.Globalization.CultureInfo.InvariantCulture)).ToList(),
        };
    }

    [McpServerTool(Name = "abyss_adj_list", Title = "Assembly — ABySS AdjList (Contig Overlap Graph)", ReadOnly = true)]
    [Description("ABySS 2.3.7 AdjList: the contig overlap graph of a contig FASTA (overlaps of k-1 bases; with minOverlap < k-1 also shorter ones between blunt ends), written as adj, dot, gfa1, gfa2, asqg or sam. Equal to the real binary on 181 generated runs; inputs the binary aborts on fail.")]
    public static string AbyssAdjList(
        [Description("Contigs in FASTA format (comment: length coverage).")] string fasta,
        [Description("-k k-mer size.")] int k,
        [Description("-m minimum overlap (default 50, 0 = k-1).")] int minOverlap = 50,
        [Description("--SS strand-specific.")] bool strandSpecific = false,
        [Description("Output format: adj (default), dot, gfa1, gfa2, asqg or sam.")] string format = "adj")
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        return SequenceAssembler.AbyssAdjList(fasta, new AbyssAdjListOptions(k, minOverlap, strandSpecific, ParseAbyssGraphFormat(format, nameof(format))));
    }

    [McpServerTool(Name = "abyss_convert_graph", Title = "Assembly — ABySS Graph Format Conversion", ReadOnly = true)]
    [Description("Converts a contig graph between the ABySS formats as abyss-todot does: the input (adj, GraphViz dot, GFA 1 / 2, ASQG or a contig FASTA) is detected from its first character, the output is adj, dot, dot-meancov, gfa1, gfa2, asqg or sam. Equal to the real abyss-todot on 238 generated runs; like the binary it cannot read back a SAM graph.")]
    public static string AbyssConvertGraph(
        [Description("The input graph.")] string graph,
        [Description("-k k-mer size (default edge distance -(k-1)).")] int k,
        [Description("Output format: adj, dot (default), dot-meancov, gfa1, gfa2, asqg or sam.")] string format = "dot")
    {
        if (graph is null) throw new ArgumentException("graph cannot be null", nameof(graph));
        return SequenceAssembler.ConvertAbyssGraph(graph, k, ParseAbyssGraphFormat(format, nameof(format)), "abyss-todot", "abyss-todot");
    }

    [McpServerTool(Name = "abyss_merge_contigs", Title = "Assembly — ABySS MergeContigs (Spell Paths of a Contig Graph)", ReadOnly = true)]
    [Description("ABySS 2.3.7 MergeContigs: writes the contigs in no path and spells every path (consensus over the edge overlap, overlap alignment fallback, else a single n); writeGraph also returns the updated graph. Equal to the real binary on 204 generated runs; inputs the binary aborts on fail.")]
    public static AbyssMergeContigsResultDto AbyssMergeContigs(
        [Description("Contigs in FASTA format.")] string fasta,
        [Description("Paths: id TAB node node ... (name+, name-, nN).")] string paths,
        [Description("-k k-mer size.")] int k,
        [Description("Contig overlap graph (any ABySS format); omit for overlaps of k-1.")] string? graph = null,
        [Description("--merged: only the merged contigs.")] bool onlyMerged = false,
        [Description("-g: also return the updated graph.")] bool writeGraph = false,
        [Description("Format of the returned graph (default dot).")] string graphFormat = "dot")
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        if (paths is null) throw new ArgumentException("paths cannot be null", nameof(paths));
        var r = SequenceAssembler.AbyssMergeContigs(fasta, string.IsNullOrEmpty(graph) ? null : graph, paths,
            new AbyssMergeContigsOptions(k, onlyMerged, writeGraph, ParseAbyssGraphFormat(graphFormat, nameof(graphFormat))));
        return new AbyssMergeContigsResultDto(r.Fasta, r.Graph, r.Warnings.ToArray());
    }

    [McpServerTool(Name = "abyss_map", Title = "Assembly — ABySS abyss-map (Exact-Match Read Alignment)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-map: aligns each read (or its reverse complement) to its longest exact match on the target FASTA and returns the SAM lines; several equally good matches give mapping quality 0. Equal to the real binary on 160 generated runs.")]
    public static string[] AbyssMap(
        [Description("Read names.")] string[] readNames,
        [Description("Read sequences, same order.")] string[] reads,
        [Description("Target sequences as a FASTA file with one sequence line per record.")] string targetFasta,
        [Description("-l minimum match length (default 1).")] int minAlign = 1,
        [Description("--SS: strand from the read name (/1 reverse).")] bool strandSpecific = false)
    {
        RequireItems(readNames);
        RequireItems(reads);
        if (reads is null) throw new ArgumentException("reads cannot be null", nameof(reads));
        if (readNames is null || readNames.Length != reads.Length) throw new ArgumentException("readNames must hold one name per read.", nameof(readNames));
        if (targetFasta is null) throw new ArgumentException("targetFasta cannot be null", nameof(targetFasta));
        return SequenceAssembler.AbyssMap(readNames.Zip(reads).ToList(), targetFasta, new AbyssMapOptions(minAlign, strandSpecific)).ToArray();
    }

    [McpServerTool(Name = "abyss_overlap", Title = "Assembly — ABySS Overlap (Join Estimated Neighbours)", ReadOnly = true)]
    [Description("ABySS 2.3.7 Overlap: for distance estimates between blunt contig ends, finds the sequence overlap, adds the edge to the contig graph or joins the pair through a new gap contig. Equal to the real binary on 240 generated runs.")]
    public static AbyssOverlapResultDto AbyssOverlap(
        [Description("Contigs in FASTA format, in graph order.")] string fasta,
        [Description("Contig overlap graph (any ABySS format).")] string graph,
        [Description("Distance estimates (.dist or DistanceEst dot).")] string estimates,
        [Description("-k k-mer size.")] int k,
        [Description("-m minimum overlap (default 5).")] int minOverlap = 5,
        [Description("--scaffold (default true).")] bool scaffold = true,
        [Description("--mask-repeat (default true).")] bool maskRepeat = true,
        [Description("--SS.")] bool strandSpecific = false,
        [Description("Format of the returned graph (default adj).")] string graphFormat = "adj")
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        if (graph is null) throw new ArgumentException("graph cannot be null", nameof(graph));
        if (estimates is null) throw new ArgumentException("estimates cannot be null", nameof(estimates));
        var r = SequenceAssembler.AbyssOverlap(fasta, graph, estimates,
            new AbyssOverlapOptions(k, minOverlap, scaffold, maskRepeat, strandSpecific, ParseAbyssGraphFormat(graphFormat, nameof(graphFormat))));
        return new AbyssOverlapResultDto(r.Fasta, r.Graph, r.Stdout);
    }

    [McpServerTool(Name = "abyss_simple_graph", Title = "Assembly — ABySS SimpleGraph (Paths Satisfying Distance Estimates)", ReadOnly = true)]
    [Description("ABySS 2.3.7 SimpleGraph: for every seed contig searches the contig graph for paths that satisfy its distance estimates and returns the unique path, or the common prefix and suffix around an N node. Equal to the real binary on 233 generated runs.")]
    public static AbyssSimpleGraphResultDto AbyssSimpleGraph(
        [Description("Contig graph (any ABySS format).")] string graph,
        [Description("Distance estimates (.dist).")] string dist,
        [Description("-k k-mer size.")] int k,
        [Description("-n minimum pairs (default 0).")] int minPairs = 0,
        [Description("-s minimum seed length (default 0).")] int seedLength = 0,
        [Description("-d distance error (default 6).")] int distanceError = 6,
        [Description("--scaffold (default true).")] bool scaffold = true,
        [Description("--extend (default false).")] bool extend = false,
        [Description("--max-cost: vertices the search of one seed may visit (0 to 4294967295; default 100000).")] long? maxCost = null)
    {
        if (graph is null) throw new ArgumentException("graph cannot be null", nameof(graph));
        if (dist is null) throw new ArgumentException("dist cannot be null", nameof(dist));
        var r = SequenceAssembler.AbyssSimpleGraph(graph, dist, new AbyssSimpleGraphOptions(k, minPairs, seedLength, distanceError, scaffold, extend,
            ToMaxCost(maxCost, nameof(maxCost)) ?? new AbyssSimpleGraphOptions(k).MaxCost));
        return new AbyssSimpleGraphResultDto(r.Paths.Select(p => new AbyssPathDto(p.Id, p.Path)).ToArray(), r.Stdout);
    }
}
