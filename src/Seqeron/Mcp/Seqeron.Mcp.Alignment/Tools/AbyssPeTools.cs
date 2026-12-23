using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>One output file of <c>abyss_pe</c>.</summary>
public record AbyssPeFileDto(string Name, string Content);

/// <summary>Result of <c>abyss_pe</c>.</summary>
public record AbyssPeResultDto(string Unitigs, string Contigs, string Scaffolds, string ScaffoldGraph, string Stats, AbyssPeFileDto[]? Files);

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

    [McpServerTool(Name = "abyss_pe", Title = "Assembly — ABySS abyss-pe (Paired-End Unitigs, Contigs, Scaffolds)", ReadOnly = true)]
    [Description("The abyss-pe pipeline of ABySS 2.3.7 for one forward-reverse paired-end library, with the single-process ABYSS (neither np nor B): ABYSS, AdjList, abyss-filtergraph, MergeContigs, PopBubbles (unitigs), abyss-map, abyss-fixmate, DistanceEst, Overlap, SimpleGraph, MergePaths, PathOverlap, PathConsensus (contigs), abyss-scaffold (scaffolds) and abyss-fac. Returns unitigs, contigs, scaffolds, the scaffold graph and the stats table; allFiles also returns every intermediate file. Every output file was compared byte for byte with real abyss-pe on 184 generated libraries (graph formats dot/adj/gfa1/gfa2, strand-specific, unpaired reads, diploid genomes, k 21-64); where real abyss-pe stops with an error (empty histogram, not forward-reverse, no contigs) the tool fails. FASTA reads only (no quality trimming). Intended for small genomes (the k-mer table, the FM-index and all files are held in memory).")]
    public static AbyssPeResultDto AbyssPe(
        [Description("Read 1 of every pair (FASTA sequences).")] string[] reads1,
        [Description("Read 2 of every pair, same order.")] string[] reads2,
        [Description("k: the k-mer size (5-192).")] int k,
        [Description("se: unpaired reads, used by the k-mer assembly only.")] string[]? singleReads = null,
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
        [Description("Also return every file the pipeline writes.")] bool allFiles = false)
    {
        if (reads1 is null) throw new ArgumentException("reads1 cannot be null", nameof(reads1));
        if (reads2 is null || reads2.Length != reads1.Length) throw new ArgumentException("reads2 must hold one read per read1.", nameof(reads2));
        var options = new AbyssPeOptions(k)
        {
            Name = name, S = s, N = n, L = l, ScaffoldS = scaffoldS, ScaffoldN = scaffoldN, Graph = ParseAbyssGraphFormat(graph, nameof(graph)), M = m, P = p, A = a, B = b, D = d,
            GenomeSize = genomeSize, StrandSpecific = strandSpecific, Assembly = new AbyssAssemblyOptions(erode, erodeStrand, trimLength, coverage, kmerCoverage),
        };
        var r = SequenceAssembler.AbyssPe(reads1.Zip(reads2).ToList(), options, singleReads);
        return new AbyssPeResultDto(r.Unitigs, r.Contigs, r.Scaffolds, r.ScaffoldGraph, r.Stats,
            allFiles ? r.Files.Select(f => new AbyssPeFileDto(f.Key, f.Value)).ToArray() : null);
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
        [Description("--extend (default false).")] bool extend = false)
    {
        if (graph is null) throw new ArgumentException("graph cannot be null", nameof(graph));
        if (dist is null) throw new ArgumentException("dist cannot be null", nameof(dist));
        var r = SequenceAssembler.AbyssSimpleGraph(graph, dist, new AbyssSimpleGraphOptions(k, minPairs, seedLength, distanceError, scaffold, extend));
        return new AbyssSimpleGraphResultDto(r.Paths.Select(p => new AbyssPathDto(p.Id, p.Path)).ToArray(), r.Stdout);
    }
}
