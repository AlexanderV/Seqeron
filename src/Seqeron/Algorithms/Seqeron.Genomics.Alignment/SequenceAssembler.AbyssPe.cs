using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: the abyss-pe pipeline of ABySS 2.3.7 (the recipes of the abyss-pe make file for one paired-end library with the
// single-process ABYSS: neither np= nor B=), composed from the ports of every stage; verified byte for byte against real abyss-pe runs.

/// <summary>Parameters of <see cref="SequenceAssembler.AbyssPe"/>: the <c>abyss-pe</c> variables with their defaults.</summary>
/// <param name="K"><c>k</c>.</param>
public sealed record AbyssPeOptions(int K)
{
    /// <summary><c>name</c>: the prefix of the output files.</summary>
    public string Name { get; init; } = "abyss";
    /// <summary>The library name (<c>lib</c>), the prefix of the alignment files.</summary>
    public string Library { get; init; } = "pe";
    /// <summary>The command-line file names of the paired reads (only printed in SAM headers).</summary>
    public string ReadFiles { get; init; } = "p1.fa p2.fa";
    /// <summary><c>graph</c>: the format of the graph files (default dot).</summary>
    public AbyssGraphFormat Graph { get; init; } = AbyssGraphFormat.Dot;
    /// <summary><c>s</c>: minimum seed contig length of DistanceEst, SimpleGraph and MergePaths.</summary>
    public int S { get; init; } = 1000;
    /// <summary><c>n</c>: minimum number of pairs of DistanceEst and SimpleGraph.</summary>
    public int N { get; init; } = 10;
    /// <summary><c>l</c>: minimum alignment length of abyss-map, abyss-fixmate and DistanceEst.</summary>
    public int L { get; init; } = 40;
    /// <summary><c>S</c>: seed length (or range) of abyss-scaffold, as <c>min-max</c>.</summary>
    public string ScaffoldS { get; init; } = "100-5000";
    /// <summary><c>N</c>: number of pairs (or range) of abyss-scaffold.</summary>
    public string ScaffoldN { get; init; } = "15-20";
    /// <summary><c>m</c>: minimum overlap of AdjList (default: 0 = k−1 for k ≤ 50, else 50).</summary>
    public int? M { get; init; }
    /// <summary><c>p</c>: minimum identity of PopBubbles and PathConsensus.</summary>
    public double P { get; init; } = 0.9;
    /// <summary><c>a</c>: maximum number of branches of a bubble (PopBubbles and PathConsensus); null = the binaries' defaults.</summary>
    public int? A { get; init; }
    /// <summary><c>b</c>: bubble length (ABYSS <c>-b</c> and PopBubbles <c>-b</c>); null = the binaries' defaults.</summary>
    public int? B { get; init; }
    /// <summary><c>d</c>: distance error of SimpleGraph.</summary>
    public int D { get; init; } = 6;
    /// <summary><c>G</c>: expected genome size (statistics and abyss-scaffold), 0 = not given.</summary>
    public long GenomeSize { get; init; }
    /// <summary><c>ss=1</c>: strand-specific library.</summary>
    public bool StrandSpecific { get; init; }
    /// <summary>The <c>ABYSS</c> parameters <c>e E t c kc b</c> (contig order and strand specificity are set by the pipeline).</summary>
    public AbyssAssemblyOptions? Assembly { get; init; }
}

/// <summary>Result of <see cref="SequenceAssembler.AbyssPe"/>.</summary>
/// <param name="Files">Every file the pipeline writes, by file name (the <c>unitigs</c>, <c>contigs</c> and <c>scaffolds</c> names are links to <c>-3</c>, <c>-6</c> and <c>-8</c>).</param>
/// <param name="Unitigs"><c>name-unitigs.fa</c>.</param>
/// <param name="Contigs"><c>name-contigs.fa</c>.</param>
/// <param name="Scaffolds"><c>name-scaffolds.fa</c>.</param>
/// <param name="ScaffoldGraph"><c>name-scaffolds.dot</c> (or the chosen graph format).</param>
/// <param name="Stats"><c>name-stats.tab</c>.</param>
public sealed record AbyssPeResult(IReadOnlyDictionary<string, string> Files, string Unitigs, string Contigs, string Scaffolds, string ScaffoldGraph, string Stats);

public static partial class SequenceAssembler
{
    /// <summary><c>abyss-todot --dist -e CONTIGS DIST</c> for one library: the lines of the contigs that have an estimate, in contig order.</summary>
    private static string AbyssMergeDist(string distText, IReadOnlyList<string> contigNames)
    {
        var index = contigNames.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);
        var records = ParseAbyssDist(distText);
        var outgoing = new List<(string Node, AbyssEstimate Est)>?[2 * contigNames.Count];
        foreach (var r in records)
        {
            int u = 2 * index[r.Name];
            for (int s = 0; s < 2; s++)
                if (r.Strands[s].Count > 0) (outgoing[u + s] ??= []).AddRange(r.Strands[s]);
        }

        var sb = new StringBuilder();
        for (int c = 0; c < contigNames.Count; c++)
        {
            if (outgoing[2 * c] == null && outgoing[2 * c + 1] == null) continue;
            sb.Append(contigNames[c]);
            for (int s = 0; s < 2; s++)
            {
                if (s == 1) sb.Append(" ;");
                foreach (var (node, e) in outgoing[2 * c + s] ?? [])
                    sb.Append(' ').Append(node).Append(',').Append(e.Distance).Append(',').Append(e.Pairs).Append(',').Append(e.StdDev.ToString("F1", CultureInfo.InvariantCulture));
            }

            sb.Append('\n');
        }

        return sb.ToString();
    }

    /// <summary><c>DistanceEst --dot</c>: the estimates as edges <c>"u" -&gt; "v" [d=.. e=.. n=..]</c>.</summary>
    private static string FormatAbyssDistancesDot(IEnumerable<AbyssDistanceRecord> records, IReadOnlyList<string> names, int k, int s, int n)
    {
        var sb = new StringBuilder("digraph dist {\ngraph [");
        sb.Append(CultureInfo.InvariantCulture, $"k={k} s={s} n={n}]\n");
        foreach (var r in records)
            for (int sense = 0; sense < 2; sense++)
                foreach (var e in sense == 0 ? r.ForwardStrand : r.ReverseStrand)
                {
                    sb.Append('"').Append(names[r.Contig]).Append(sense == 0 ? '+' : '-').Append("\" -> \"").Append(names[e.Contig])
                      .Append(e.Reverse ^ (sense == 1) ? '-' : '+').Append("\" [d=").Append(e.Distance);
                    if (e.StdDev > 0 || e.Pairs > 0) sb.Append(" e=").Append(e.StdDev.ToString("F1", CultureInfo.InvariantCulture)).Append(" n=").Append(e.Pairs);
                    sb.Append("]\n");
                }

        return sb.Append("}\n").ToString();
    }

    /// <summary><c>abyss-index --fai</c> of a FASTA with one sequence line per record.</summary>
    private static string AbyssFai(string fasta)
    {
        var sb = new StringBuilder();
        foreach (var (id, offset, size) in IndexAbyssFasta(fasta))
            sb.Append(CultureInfo.InvariantCulture, $"{id}\t{size}\t{offset}\t{size}\t{size + 1}\n");
        return sb.ToString();
    }

    /// <summary><c>abyss-map | abyss-fixmate -h | sort -snk3 -k4 | DistanceEst</c>.</summary>
    private static (string Histogram, IReadOnlyList<AbyssDistanceRecord> Records, List<string> Names, int Contigs) AbyssAlignAndEstimate(
        IReadOnlyList<(string Id, string Sequence)> reads, string targetFasta, AbyssPeOptions o, AbyssDistanceOptions distance)
    {
        var targets = IndexAbyssFasta(targetFasta);
        var names = targets.Select(t => t.Id).ToList();
        var sam = AbyssMap(reads, targetFasta, new AbyssMapOptions(o.L, o.StrandSpecific));
        var fix = AbyssFixMate(sam, new AbyssFixMateOptions(MinAlign: o.L));
        if (fix.Error != null) throw new InvalidOperationException(fix.Error);
        if (fix.Histogram.Count == 0) throw new InvalidOperationException("error: the fragment-size histogram is empty");
        string histogram = FormatAbyssFixMateHistogram(fix.Histogram);
        if (names.Count == 1) return (histogram, [], names, 1); // DistanceEst exits before reading the alignments

        var index = names.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);
        var alignments = new List<AbyssAlignedRead>();
        foreach (string line in fix.Output)
        {
            if (line.StartsWith('@')) continue;
            var f = line.Split('\t');
            if (f[2] == "*") continue;
            int contig = index[f[2]];
            int mate = f[6] switch { "=" => contig, "*" => -1, var m => index[m] };
            alignments.Add(new AbyssAlignedRead(contig, int.Parse(f[3], CultureInfo.InvariantCulture) - 1, int.Parse(f[1], CultureInfo.InvariantCulture),
                int.Parse(f[4], CultureInfo.InvariantCulture), f[5], mate, int.Parse(f[8], CultureInfo.InvariantCulture)));
        }

        if (fix.Output.All(l => l.StartsWith('@'))) throw new InvalidOperationException("DistanceEst: Assertion `in' failed (no alignments).");
        var records = EstimateAbyssDistances(targets.Select(t => t.Size).ToList(), fix.Histogram, alignments, distance);
        return (histogram, records, names, names.Count);
    }

    private static (int Start, int End) ParseAbyssRange(string text, string what)
    {
        var parts = text.Split('-');
        if (parts.Length is 1 or 2 && int.TryParse(parts[0], NumberStyles.None, CultureInfo.InvariantCulture, out int a))
        {
            if (parts.Length == 1) return (a, -1);
            if (int.TryParse(parts[1], NumberStyles.None, CultureInfo.InvariantCulture, out int b)) return (a, b);
        }

        throw new ArgumentException($"{what} must be a number or a range min-max.", what);
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-pe name=N k=K lib=L L="p1 p2" [se=S] scaffolds scaffolds-graph stats</c> for one forward-reverse paired-end library, with the single-process <c>ABYSS</c>
    /// (neither <c>np</c> nor <c>B</c>): ABYSS, AdjList, abyss-filtergraph, MergeContigs, PopBubbles, MergeContigs (unitigs); abyss-map, abyss-fixmate, DistanceEst, abyss-todot, Overlap,
    /// SimpleGraph, MergePaths, PathOverlap, PathConsensus, MergeContigs, PathOverlap (contigs); abyss-map, abyss-fixmate, DistanceEst, abyss-scaffold, PathConsensus, MergeContigs,
    /// PathOverlap (scaffolds); abyss-fac. Where the real pipeline stops with an error (an empty fragment-size histogram, a library that is not forward-reverse, ...) this method throws.
    /// </summary>
    /// <param name="pairs">The read pairs (FASTA input: no quality trimming); <c>/1</c> and <c>/2</c> are appended to <paramref name="pairNames"/>.</param>
    /// <param name="options">The pipeline variables.</param>
    /// <param name="singleReads">Unpaired reads (<c>se</c>): used by the k-mer assembly only.</param>
    /// <param name="pairNames">The read names without <c>/1</c> / <c>/2</c> (default <c>q0</c>, <c>q1</c>, ...).</param>
    public static AbyssPeResult AbyssPe(
        IReadOnlyList<(string Read1, string Read2)> pairs, AbyssPeOptions options,
        IReadOnlyList<string>? singleReads = null, IReadOnlyList<string>? pairNames = null)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 5);
        ArgumentOutOfRangeException.ThrowIfNegative(options.S);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.N, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.L, 1);
        if (options.Graph is not (AbyssGraphFormat.Adj or AbyssGraphFormat.Dot or AbyssGraphFormat.Gfa1 or AbyssGraphFormat.Gfa2))
            throw new ArgumentException("options: the graph format must be adj, dot, gfa1 or gfa2 (MergeContigs has no --asqg).", nameof(options));
        if (pairs.Count == 0) throw new ArgumentException("pairs: at least one read pair is required.", nameof(pairs));
        if (pairNames != null && pairNames.Count != pairs.Count) throw new ArgumentException("pairNames: one name per pair.", nameof(pairNames));
        int k = options.K;
        var o = options;
        var (scaffoldS, scaffoldSEnd) = ParseAbyssRange(o.ScaffoldS, nameof(o.ScaffoldS));
        var (scaffoldN, scaffoldNEnd) = ParseAbyssRange(o.ScaffoldN, nameof(o.ScaffoldN));
        string x = o.Name, lib = o.Library;
        string ext = o.Graph switch { AbyssGraphFormat.Gfa1 => "gfa1", AbyssGraphFormat.Gfa2 => "gfa2", AbyssGraphFormat.Adj => "adj", _ => "dot" };
        string graphOption = "--" + ext;
        var files = new Dictionary<string, string>(StringComparer.Ordinal);
        string Graph(string adj) => ConvertAbyssGraph(adj, k, o.Graph, "abyss-pe", "abyss-pe " + graphOption);
        static string Paths(IEnumerable<(string Id, string Path)> paths) => string.Concat(paths.Select(p => p.Id + "\t" + p.Path + "\n"));

        // the reads: the FASTA reader trims lower-case (masked) ends before the assembly
        var reads = new List<(string Id, string Sequence)>(2 * pairs.Count);
        for (int i = 0; i < pairs.Count; i++)
        {
            var (r1, r2) = pairs[i];
            if (string.IsNullOrEmpty(r1) || string.IsNullOrEmpty(r2)) throw new ArgumentException("pairs: empty read.", nameof(pairs));
            string name = pairNames?[i] ?? "q" + i.ToString(CultureInfo.InvariantCulture);
            reads.Add((name + "/1", r1));
            reads.Add((name + "/2", r2));
        }

        // the interleaved order of abyss-map; ABYSS reads the first file, then the second, then the single-end reads
        var assemblyReads = reads.Where((_, i) => i % 2 == 0).Concat(reads.Where((_, i) => i % 2 == 1)).ToList();
        assemblyReads.AddRange((singleReads ?? []).Select((s, i) => ("s" + i.ToString(CultureInfo.InvariantCulture), s)));
        var trimmed = assemblyReads.Select(r => TrimAbyssMasked(r.Sequence)).ToList();

        // unitigs
        var assemblyOptions = (o.Assembly ?? new AbyssAssemblyOptions()) with { BinaryContigOrder = true, StrandSpecific = o.StrandSpecific };
        if (o.B != null) assemblyOptions = assemblyOptions with { BubbleLength = o.B };
        var assembly = AssembleAbyss(trimmed, k, assemblyOptions,
            assemblyReads.Select(r => r.Id).ToList());
        if (assembly.Contigs.Count == 0) throw new InvalidOperationException("error: no contigs assembled");
        string f1 = string.Concat(assembly.Contigs.Select((c, i) => $">{i} {c.Sequence.Length} {c.KmerCoverage}\n{c.Sequence}\n"));
        files[$"{x}-1.fa"] = f1;
        files[$"{x}-bubbles.fa"] = assembly.Bubbles;
        files["coverage.hist"] = string.Concat(assembly.CoverageHistogram.Select(h => $"{h.Key}\t{h.Value}\n"));
        int m = o.M ?? (k <= 50 ? 0 : 50);
        // every tool reads the graph file of the previous one (GFA lists one edge of each pair, so re-reading it changes the edge order)
        string g1 = Graph(AbyssAdjList(f1, new AbyssAdjListOptions(k, m, o.StrandSpecific)));
        files[$"{x}-1.{ext}"] = g1;
        var filtered = AbyssFilterGraph(g1, new AbyssFilterGraphOptions(k), fastaText: f1);
        files[$"{x}-1-rr.path"] = filtered.Stdout;
        string g21 = Graph(filtered.GraphAdj);
        files[$"{x}-2.{ext}1"] = g21;
        var merged2 = AbyssMergeContigs(f1, g21, filtered.Stdout, new AbyssMergeContigsOptions(k, WriteGraph: true, GraphFormat: AbyssGraphFormat.Adj));
        files[$"{x}-2.fa"] = merged2.Fasta;
        string g2 = Graph(merged2.Graph);
        files[$"{x}-2.{ext}"] = g2;
        var popped = AbyssPopBubbles(merged2.Fasta, g2, new AbyssPopBubblesOptions(k, Identity: (float)o.P, StrandSpecific: o.StrandSpecific, WriteGraph: true) { MaxBranches = o.A ?? 2, BubbleLength = o.B ?? 10000 });
        files[$"{x}-2.path"] = popped.Stdout;
        string g3 = Graph(popped.GraphAdj);
        files[$"{x}-3.{ext}"] = g3;
        string unitigs = AbyssMergeContigs(merged2.Fasta, g2, popped.Stdout, new AbyssMergeContigsOptions(k)).Fasta;
        files[$"{x}-3.fa"] = unitigs;
        files[$"{x}-indel.fa"] = AbyssIndelContigs(popped.Stdout, f1);

        // contigs
        var peDistance = new AbyssDistanceOptions { Kmer = k, SeedLength = Math.Max(1, o.S), MinPairs = o.N, MinAlign = o.L };
        var (hist3, records3, names3, _) = AbyssAlignAndEstimate(reads, unitigs, o, peDistance);
        files[$"{lib}-3.hist"] = hist3;
        string libDist = FormatAbyssDistances(records3, names3);
        files[$"{lib}-3.dist"] = libDist;
        string dist3 = AbyssMergeDist(libDist, names3);
        files[$"{x}-3.dist"] = dist3;
        var overlap = AbyssOverlap(unitigs, g3, dist3, new AbyssOverlapOptions(k, StrandSpecific: o.StrandSpecific));
        files[$"{x}-4.fa"] = overlap.Fasta;
        string g4 = Graph(overlap.Graph);
        files[$"{x}-4.{ext}"] = g4;
        var simple = AbyssSimpleGraph(g4, dist3, new AbyssSimpleGraphOptions(k, o.N, o.S, o.D));
        string path1 = Paths(simple.Paths);
        files[$"{x}-4.path1"] = path1;
        files[$"{x}-3.fa.fai"] = AbyssFai(unitigs);
        files[$"{x}-4.fa.fai"] = overlap.Fasta.Length == 0 ? "" : AbyssFai(overlap.Fasta);
        var mergePaths = AbyssMergePaths(files[$"{x}-3.fa.fai"] + files[$"{x}-4.fa.fai"], path1, new AbyssMergePathsOptions(k, o.S, o.GenomeSize, OutName: $"{x}-4.path2"));
        string path2 = Paths(mergePaths.Paths);
        files[$"{x}-4.path2"] = path2;
        string path3 = Paths(AbyssPathOverlap(g4, path2, new AbyssPathOverlapOptions(AbyssPathOverlapMode.Assemble, o.StrandSpecific, k)).Paths);
        files[$"{x}-4.path3"] = path3;
        var consensus5 = AbyssPathConsensus(unitigs + overlap.Fasta, g4, path3, new AbyssPathConsensusOptions(k, Identity: (float)o.P, WriteGraph: true) { Branches = o.A ?? 4 });
        files[$"{x}-5.path"] = consensus5.OutPath;
        files[$"{x}-5.fa"] = consensus5.ConsensusFasta;
        string g5 = Graph(consensus5.GraphAdj);
        files[$"{x}-5.{ext}"] = g5;
        string contigs = AbyssMergeContigs(unitigs + overlap.Fasta + consensus5.ConsensusFasta, g5, consensus5.OutPath, new AbyssMergeContigsOptions(k)).Fasta;
        files[$"{x}-6.fa"] = contigs;
        string graph6 = Graph(AbyssPathOverlap(g5, consensus5.OutPath, new AbyssPathOverlapOptions(AbyssPathOverlapMode.Overlap, false, k)).GraphAdj);
        files[$"{x}-6.{ext}"] = graph6;

        // scaffolds
        var (hist6, records6, names6, n6) = AbyssAlignAndEstimate(reads, contigs, o, peDistance with { Method = AbyssDistanceMethod.Median });
        files[$"{lib}-6.hist"] = hist6;
        string dot = FormatAbyssDistancesDot(records6, names6, k, o.S, o.N);
        if (n6 == 1) dot = ""; // DistanceEst calls exit() before its header is flushed
        files[$"{lib}-6.dist.dot"] = dot;
        var scaffold = AbyssScaffold([graph6, dot], new AbyssScaffoldOptions(k, MinPairs: scaffoldN, MinPairsEnd: scaffoldNEnd, SeedLength: scaffoldS, SeedLengthEnd: scaffoldSEnd,
            GenomeSize: o.GenomeSize, StrandSpecific: o.StrandSpecific, WriteGraph: true));
        string path6 = Paths(scaffold.Paths);
        files[$"{x}-6.path"] = path6;
        files[$"{x}-6.path.dot"] = scaffold.GraphDot;
        var consensus7 = AbyssPathConsensus(contigs, graph6, path6, new AbyssPathConsensusOptions(k, Identity: (float)o.P, WriteGraph: true) { Branches = o.A ?? 4 });
        files[$"{x}-7.path"] = consensus7.OutPath;
        files[$"{x}-7.fa"] = consensus7.ConsensusFasta;
        string g7 = Graph(consensus7.GraphAdj);
        files[$"{x}-7.{ext}"] = g7;
        string scaffolds = AbyssMergeContigs(contigs + consensus7.ConsensusFasta, g7, consensus7.OutPath, new AbyssMergeContigsOptions(k)).Fasta;
        files[$"{x}-8.fa"] = scaffolds;
        string graph8 = Graph(AbyssPathOverlap(g7, consensus7.OutPath, new AbyssPathOverlapOptions(AbyssPathOverlapMode.Overlap, false, k)).GraphAdj);
        files[$"{x}-8.{ext}"] = graph8;

        // stats
        var stats = new StringBuilder();
        foreach (var (name, fasta) in new[] { ($"{x}-unitigs.fa", unitigs), ($"{x}-contigs.fa", contigs), ($"{x}-scaffolds.fa", scaffolds) })
        {
            var contiguity = CalculateAbyssContiguity(ReadAbyssFasta(fasta).Select(r => r.Sequence), genomeSize: o.GenomeSize);
            stats.Append(FormatAbyssContiguity(contiguity, name: name, header: stats.Length == 0));
        }

        files[$"{x}-stats.tab"] = stats.ToString();
        files[$"{x}-stats.csv"] = stats.ToString().Replace('\t', ',');
        return new AbyssPeResult(files, unitigs, contigs, scaffolds, graph8, stats.ToString());
    }

    /// <summary>The <c>awk</c> recipe that writes <c>-indel.fa</c>: the records of <c>-1.fa</c> whose id is named in the popped-bubble file.</summary>
    private static string AbyssIndelContigs(string poppedText, string fasta)
    {
        var ids = poppedText.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries)[0]).ToHashSet(StringComparer.Ordinal);
        var sb = new StringBuilder();
        var lines = fasta.Split('\n');
        for (int i = 0; i + 1 < lines.Length; i++)
        {
            if (!lines[i].StartsWith('>')) continue;
            string id = lines[i][1..].Split(' ')[0];
            if (ids.Contains(id)) sb.Append(lines[i]).Append('\n').Append(lines[i + 1]).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary><c>trimMasked</c> of the ABySS FASTA reader: lower-case bases are removed from both ends.</summary>
    private static string TrimAbyssMasked(string s)
    {
        int start = 0, end = s.Length;
        while (start < end && char.IsAsciiLetterLower(s[start])) start++;
        while (end > start && char.IsAsciiLetterLower(s[end - 1])) end--;
        return s[start..end];
    }
}
