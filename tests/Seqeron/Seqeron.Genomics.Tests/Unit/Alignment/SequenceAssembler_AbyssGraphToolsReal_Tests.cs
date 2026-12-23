// B10 R23a (F2143-F2147): ABySS PathConsensus, PopBubbles, abyss-scaffold (branching graphs, --complex, --SS, -n A-B:S, -s A-B, --line), abyss-filtergraph and the abyss-pe pipeline stage by stage against the REAL
// ABySS 2.3.7 binaries (apt package abyss 2.3.7-2ubuntu3, /usr/lib/abyss/*). Oracles: tools/review/oracles/B10/abyss_{pathconsensus,popbubbles,scaffold,filtergraph,pipeline}_real_oracle.py
// (frozen rows: *.jsonl.gz through OracleData); every output file, the standard output and the statistics (standard error) are compared byte for byte.

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

internal static class AbyssRealRows
{
    internal static (int Rows, int Diffs, List<string> First) Run(string corpus, Func<JsonElement, bool> select, Func<JsonElement, string?> compare)
    {
        int n = 0, diffs = 0;
        var first = new List<string>();
        foreach (var row in OracleData.ReadRows(corpus))
        {
            if (!select(row)) continue;
            n++;
            string? msg;
            try { msg = compare(row); }
            catch (Exception e) { msg = $"threw {e.GetType().Name}: {e.Message}"; }
            if (msg != null)
            {
                diffs++;
                if (first.Count < 3) first.Add($"case {row.GetProperty("case")}: {msg}");
            }
        }

        return (n, diffs, first);
    }

    internal static void Check(string corpus, Func<JsonElement, bool> select, Func<JsonElement, string?> compare, int minRows, string tool)
    {
        var (n, diffs, first) = Run(corpus, select, compare);
        Assert.That(n, Is.GreaterThanOrEqualTo(minRows), "corpus rows");
        Assert.That(diffs, Is.EqualTo(0), $"{diffs}/{n} rows differ from the real {tool} 2.3.7\n" + string.Join("\n", first));
    }

    internal static string S(JsonElement row, string name) => row.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString()! : "";

    internal static string Lines(IEnumerable<(string Id, string Path)> paths) => string.Concat(paths.Select(p => p.Id + "\t" + p.Path + "\n"));

    internal static float F(string s) => float.Parse(s, CultureInfo.InvariantCulture);
}

[TestFixture]
public class SequenceAssembler_AbyssPathConsensusReal_Tests
{
    private const string Corpus = "abyss_pathconsensus_real_oracle.jsonl";

    private static string? Compare(JsonElement row)
    {
        var opt = new SequenceAssembler.AbyssPathConsensusOptions(row.GetProperty("k").GetInt32(), row.GetProperty("d").GetInt32(), row.GetProperty("a").GetInt32(), AbyssRealRows.F(AbyssRealRows.S(row, "p")), row.GetProperty("graph").GetBoolean());
        var got = SequenceAssembler.AbyssPathConsensus(AbyssRealRows.S(row, "fasta"), AbyssRealRows.S(row, "adj"), AbyssRealRows.S(row, "paths"), opt);
        if (got.OutPath != AbyssRealRows.S(row, "out")) return $"-o file\n{AbyssRealRows.S(row, "paths")}got\n{got.OutPath}real\n{AbyssRealRows.S(row, "out")}";
        if (got.ConsensusFasta != AbyssRealRows.S(row, "cons")) return $"-s file\ngot\n{got.ConsensusFasta}real\n{AbyssRealRows.S(row, "cons")}";
        if (got.Stderr != AbyssRealRows.S(row, "stderr")) return $"stderr\ngot\n{got.Stderr}real\n{AbyssRealRows.S(row, "stderr")}";
        if (got.GraphAdj != AbyssRealRows.S(row, "graph_adj")) return $"-g graph\ngot\n{got.GraphAdj}real\n{AbyssRealRows.S(row, "graph_adj")}";
        return null;
    }

    [Test] public void AllRows_EqualRealBinary() => AbyssRealRows.Check(Corpus, _ => true, Compare, 600, "PathConsensus");

    [Test] public void DefaultIdentity_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => AbyssRealRows.S(r, "p") == "0.9", Compare, 100, "PathConsensus");

    [Test] public void MoreThanTwoBranches_ProgressiveAlignment_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("a").GetInt32() >= 3, Compare, 100, "PathConsensus");

    [Test] public void GraphOutput_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("graph").GetBoolean(), Compare, 100, "PathConsensus");

    [Test]
    public void Corpus_ExercisesMergedGapsConsensusContigsAndWarnings()
    {
        int consensus = 0, warnings = 0, multi = 0, fewerGaps = 0;
        foreach (var row in OracleData.ReadRows(Corpus))
        {
            string cons = AbyssRealRows.S(row, "cons");
            if (cons.Contains('>')) consensus++;
            if (cons.Split('\n').Any(l => l.StartsWith('>') && l.Count(c => c == ';') >= 2)) multi++;
            if (AbyssRealRows.S(row, "stderr").Contains("warning")) warnings++;
            if (AbyssRealRows.S(row, "out").Count(c => c == 'N') < AbyssRealRows.S(row, "paths").Count(c => c == 'N')) fewerGaps++;
        }

        Assert.That(consensus, Is.GreaterThanOrEqualTo(200));
        Assert.That(multi, Is.GreaterThanOrEqualTo(20));
        Assert.That(warnings, Is.GreaterThanOrEqualTo(10));
        Assert.That(fewerGaps, Is.GreaterThanOrEqualTo(200));
    }

    [Test]
    public void KnownBubble_IsFilledWithTheConsensus()
    {
        // real: PathConsensus -k5 -p0.5 -s cons.fa -o out.path c.fa g.adj p.path (two one-base-different branches between flanks A and B)
        string a = "ACGTACGTAC", b = "TTGACCAGTA", m1 = a[^4..] + "G" + b[..4], m2 = a[^4..] + "T" + b[..4];
        string fasta = $">0\n{a}\n>1\n{b}\n>2\n{m1}\n>3\n{m2}\n";
        string adj = $"0 {a.Length} 10\t; 2+ 3+\t;\n1 {b.Length} 10\t;\t; 2- 3-\n2 {m1.Length} 5\t; 1+\t; 0-\n3 {m2.Length} 5\t; 1+\t; 0-\n";
        var r = SequenceAssembler.AbyssPathConsensus(fasta, adj, "7\t0+ 1N 1+\n", new SequenceAssembler.AbyssPathConsensusOptions(5, Identity: 0.5f));
        Assert.That(r.OutPath, Is.EqualTo("2\n3\n7\t0+ 8+ 1+\n"));
        Assert.That(r.ConsensusFasta, Is.EqualTo(">8 9 10 2+;3+\nGTACKTTGA\n"));
        Assert.That(r.Stderr, Is.EqualTo("Ambiguous paths: 1\nMerged:          1\nNo paths:        0\nToo many paths:  0\nToo complex:     0\nDissimilar:      0\n"));
    }

    [Test]
    public void InvalidInput_IsRejected()
    {
        var o = new SequenceAssembler.AbyssPathConsensusOptions(5);
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.AbyssPathConsensus(null!, "", "", o));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPathConsensus(">0\nACGTACGT\n", "0 8 1\t;\t;\n", "1\t0+ 9+\n", o)); // the binary: "error: unexpected ID: `9'" and abort
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPathConsensus(">0\nACGT\n", "0 4 1\t;\t;\n", "1\t0+ 0+\n", new SequenceAssembler.AbyssPathConsensusOptions(0)));
    }
}

[TestFixture]
public class SequenceAssembler_AbyssPopBubblesReal_Tests
{
    private const string Corpus = "abyss_popbubbles_real_oracle.jsonl";

    private static string? Compare(JsonElement row)
    {
        var opt = new SequenceAssembler.AbyssPopBubblesOptions(row.GetProperty("k").GetInt32(), row.GetProperty("a").GetInt32(), row.GetProperty("b").GetInt32(), AbyssRealRows.F(AbyssRealRows.S(row, "p")),
            AbyssRealRows.F(AbyssRealRows.S(row, "c")), row.GetProperty("scaffold").GetBoolean(), row.GetProperty("ss").GetBoolean(), row.GetProperty("graph").GetBoolean(), row.GetProperty("bubble_graph").GetBoolean());
        var got = SequenceAssembler.AbyssPopBubbles(AbyssRealRows.S(row, "fasta"), AbyssRealRows.S(row, "adj"), opt);
        if (got.Stdout != AbyssRealRows.S(row, "stdout")) return $"stdout\n{AbyssRealRows.S(row, "adj")}got\n{got.Stdout}real\n{AbyssRealRows.S(row, "stdout")}";
        if (got.GraphAdj != AbyssRealRows.S(row, "graph_adj")) return $"-g graph\ngot\n{got.GraphAdj}real\n{AbyssRealRows.S(row, "graph_adj")}";
        var b = got.Bubbles;
        string sum = $"Bubbles: {b.Bubbles} Popped: {b.Popped} Scaffolds: {b.Scaffolds} Complex: {b.Complex} Too long: {b.TooLong} Too many: {b.TooMany} Dissimilar: {b.Dissimilar}";
        string real = AbyssRealRows.S(row, "summary");
        if (real != "" && sum != real) return $"summary got [{sum}] real [{real}]";
        return null;
    }

    [Test] public void AllRows_EqualRealBinary() => AbyssRealRows.Check(Corpus, _ => true, Compare, 700, "PopBubbles");

    [Test] public void Scaffold_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("scaffold").GetBoolean(), Compare, 100, "PopBubbles");

    /// <summary>F2280: bubbles of 17-120 branches with equal coverages: std::sort (introsort) order, not a stable sort (--bubble-graph, popped list and -g graph).</summary>
    [Test] public void MoreThan16Branches_TieOrder_EqualsRealBinary() => AbyssRealRows.Check("abyss_popbubbles_many_real_oracle.jsonl", _ => true, Compare, 80, "PopBubbles");

    [Test] public void StrandSpecific_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("ss").GetBoolean(), Compare, 100, "PopBubbles");

    [Test] public void MinimumCoverage_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => AbyssRealRows.S(r, "c") != "0", Compare, 100, "PopBubbles");

    [Test] public void BubbleGraph_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("bubble_graph").GetBoolean(), Compare, 50, "PopBubbles");

    [Test]
    public void Corpus_PopsBubblesAndScaffoldsOverTheRest()
    {
        int popped = 0, scaffolded = 0, dissimilar = 0, tooMany = 0, tooLong = 0;
        foreach (var row in OracleData.ReadRows(Corpus))
        {
            string s = AbyssRealRows.S(row, "summary");
            popped += s.Contains("Popped: 0") ? 0 : 1;
            scaffolded += s.Contains("Scaffolds: 0") ? 0 : 1;
            dissimilar += s.Contains("Dissimilar: 0") ? 0 : 1;
            tooMany += s.Contains("Too many: 0") ? 0 : 1;
            tooLong += s.Contains("Too long: 0") ? 0 : 1;
        }

        Assert.That(popped, Is.GreaterThanOrEqualTo(100));
        Assert.That(scaffolded, Is.GreaterThanOrEqualTo(100));
        Assert.That(dissimilar, Is.GreaterThanOrEqualTo(100));
        Assert.That(tooMany, Is.GreaterThanOrEqualTo(100));
        Assert.That(tooLong, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void InvalidInput_IsRejected()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.AbyssPopBubbles(null!, "", new SequenceAssembler.AbyssPopBubblesOptions(25)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPopBubbles("", "0 30 1\t;\t;\n", new SequenceAssembler.AbyssPopBubblesOptions(0)));
    }
}

[TestFixture]
public class SequenceAssembler_AbyssScaffoldReal_Tests
{
    private const string Corpus = "abyss_scaffold_real_oracle.jsonl";

    private static SequenceAssembler.AbyssScaffoldOptions Options(JsonElement row)
    {
        var a = new Queue<string>(row.GetProperty("args").EnumerateArray().Select(x => x.GetString()!));
        int n = 0, nEnd = -1, nStep = 1, s = 1000, sEnd = -1, minGap = 50, maxGap = -1;
        long genome = 0;
        bool line = false, complex = false, ss = false;
        while (a.Count > 0)
        {
            switch (a.Dequeue())
            {
                case "-n":
                    string t = a.Dequeue(), main = t;
                    int step = 1;
                    if (t.Contains(':')) { var p = t.Split(':'); main = p[0]; step = int.Parse(p[1], CultureInfo.InvariantCulture); }
                    if (main.Contains('-')) { var p = main.Split('-'); n = int.Parse(p[0], CultureInfo.InvariantCulture); nEnd = int.Parse(p[1], CultureInfo.InvariantCulture); }
                    else { n = int.Parse(main, CultureInfo.InvariantCulture); nEnd = n; }
                    nStep = step;
                    break;
                case "-s":
                    string u = a.Dequeue();
                    if (u.Contains('-')) { var p = u.Split('-'); s = int.Parse(p[0], CultureInfo.InvariantCulture); sEnd = int.Parse(p[1], CultureInfo.InvariantCulture); }
                    else { s = int.Parse(u, CultureInfo.InvariantCulture); sEnd = s; }
                    break;
                case "--line": line = true; break;
                case "--complex": complex = true; break;
                case "--SS": ss = true; break;
                case "--min-gap": minGap = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "--max-gap": maxGap = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-G": genome = long.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
            }
        }

        return new SequenceAssembler.AbyssScaffoldOptions(row.GetProperty("k").GetInt32(), n, nEnd, nStep, s, sEnd, line, genome, minGap, maxGap, complex, ss, row.GetProperty("graph").GetBoolean());
    }

    private static string? Compare(JsonElement row)
    {
        var inputs = new List<string> { AbyssRealRows.S(row, "fai") };
        inputs.AddRange(row.GetProperty("dists").EnumerateArray().Select(x => x.GetString()!));
        var got = SequenceAssembler.AbyssScaffold(inputs, Options(row));
        if (AbyssRealRows.Lines(got.Paths) != AbyssRealRows.S(row, "out")) return $"paths\ngot\n{AbyssRealRows.Lines(got.Paths)}real\n{AbyssRealRows.S(row, "out")}";
        if (got.Stderr != AbyssRealRows.S(row, "stderr")) return $"stderr\ngot\n{got.Stderr}real\n{AbyssRealRows.S(row, "stderr")}";
        if (got.GraphDot != AbyssRealRows.S(row, "dot")) return $"-g graph\ngot\n{got.GraphDot}real\n{AbyssRealRows.S(row, "dot")}";
        return null;
    }

    private static bool Has(JsonElement r, string opt) => r.GetProperty("args").EnumerateArray().Any(x => x.GetString() == opt);

    [Test] public void AllRows_EqualRealBinary() => AbyssRealRows.Check(Corpus, _ => true, Compare, 700, "abyss-scaffold");

    [Test] public void Complex_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => Has(r, "--complex"), Compare, 100, "abyss-scaffold");

    [Test] public void StrandSpecific_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => Has(r, "--SS"), Compare, 100, "abyss-scaffold");

    [Test] public void LineSearch_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => Has(r, "--line"), Compare, 100, "abyss-scaffold");

    [Test] public void DotInput_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => r.GetProperty("dot_form").GetBoolean(), Compare, 100, "abyss-scaffold");

    [Test] public void MaxGap_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => Has(r, "--max-gap"), Compare, 100, "abyss-scaffold");

    [Test]
    public void ParameterSearch_EqualsRealBinary() => AbyssRealRows.Check(Corpus,
        r => r.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).Any(x => x.Length > 1 && char.IsDigit(x[0]) && x.Contains('-')), Compare, 200, "abyss-scaffold");

    [Test]
    public void Corpus_ExercisesInvalidEdgesGapsAndSearches()
    {
        int warn = 0, gaps = 0, best = 0;
        foreach (var row in OracleData.ReadRows(Corpus))
        {
            if (AbyssRealRows.S(row, "stderr").Contains("warning: Removed")) warn++;
            if (AbyssRealRows.S(row, "out").Contains('N')) gaps++;
            if (AbyssRealRows.S(row, "stderr").Contains("Best scaffold N50")) best++;
        }

        Assert.That(warn, Is.GreaterThanOrEqualTo(50));
        Assert.That(gaps, Is.GreaterThanOrEqualTo(500));
        Assert.That(best, Is.GreaterThanOrEqualTo(200));
    }

    [Test]
    public void KnownChain_IsScaffoldedWithAGap()
    {
        // real: abyss-scaffold -k25 -s100 -n1 x.fai x.dist -> "3\t0+ 148N 1+" (new name = largest numeric name + 1; gap = max(d, 50) + k - 1)
        string fai = "0\t500\t0\t60\t61\n1\t400\t1000\t60\t61\n2\t300\t2000\t60\t61\n";
        string dist = "0 1+,124,10,12.0 ;\n1  ; 0+,124,10,12.0\n"; // the second list holds the out edges of the reverse vertex, written as v ^ 1
        var r = SequenceAssembler.AbyssScaffold([fai, dist], new SequenceAssembler.AbyssScaffoldOptions(25, 1, SeedLength: 100));
        Assert.That(r.Paths, Is.EqualTo(new[] { ("3", "0+ 148N 1+") }));
    }

    [Test]
    public void InvalidInput_IsRejected()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.AbyssScaffold(null!, new SequenceAssembler.AbyssScaffoldOptions(25)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssScaffold([], new SequenceAssembler.AbyssScaffoldOptions(25)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssScaffold(["0 100\n"], new SequenceAssembler.AbyssScaffoldOptions(0)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssScaffold(["0 100\n", "0 9+,5,3,1.0 ;\n"], new SequenceAssembler.AbyssScaffoldOptions(25)));
    }
}

[TestFixture]
public class SequenceAssembler_AbyssFilterGraphReal_Tests
{
    private const string Corpus = "abyss_filtergraph_real_oracle.jsonl";

    private static string? Compare(JsonElement row)
    {
        var args = row.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList();
        var a = new Queue<string>(args);
        float c = 0, cMax = 0;
        int l = 0, lMax = 0, m = 10, island = 0, tip = 0, degree = 1;
        bool shim = true, assemble = false, ss = false;
        while (a.Count > 0)
        {
            switch (a.Dequeue())
            {
                case "-c": c = AbyssRealRows.F(a.Dequeue()); break;
                case "-C": cMax = AbyssRealRows.F(a.Dequeue()); break;
                case "-l": l = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-L": lMax = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-m": m = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-T": island = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-t": tip = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "--no-shim": shim = false; break;
                case "--shim-max-degree": degree = int.Parse(a.Dequeue(), CultureInfo.InvariantCulture); break;
                case "--assemble": assemble = true; break;
                case "--SS": ss = true; break;
            }
        }

        string ignore = AbyssRealRows.S(row, "ignore"), remove = AbyssRealRows.S(row, "remove"), fasta = AbyssRealRows.S(row, "fasta");
        var got = SequenceAssembler.AbyssFilterGraph(AbyssRealRows.S(row, "adj"), new SequenceAssembler.AbyssFilterGraphOptions(row.GetProperty("k").GetInt32(), c, cMax, l, lMax, m, island, tip, shim, degree, assemble, ss),
            ignore == "" ? null : ignore, remove == "" ? null : remove, fasta == "" ? null : fasta);
        if (got.GraphAdj != AbyssRealRows.S(row, "graph")) return $"-g graph {string.Join(' ', args)}\n{AbyssRealRows.S(row, "adj")}got\n{got.GraphAdj}real\n{AbyssRealRows.S(row, "graph")}";
        if (got.Stdout != AbyssRealRows.S(row, "stdout")) return $"stdout {string.Join(' ', args)}\ngot\n{got.Stdout}real\n{AbyssRealRows.S(row, "stdout")}";
        return null;
    }

    private static bool Has(JsonElement r, string opt) => r.GetProperty("args").EnumerateArray().Any(x => x.GetString() == opt);

    [Test] public void AllRows_EqualRealBinary() => AbyssRealRows.Check(Corpus, _ => true, Compare, 700, "abyss-filtergraph");

    [Test] public void ShimRemoval_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => !Has(r, "--no-shim"), Compare, 200, "abyss-filtergraph");

    [Test] public void InconsistentEdgeFilter_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => AbyssRealRows.S(r, "fasta") != "", Compare, 200, "abyss-filtergraph");

    [Test] public void IgnoreAndRemoveLists_EqualRealBinary() => AbyssRealRows.Check(Corpus, r => AbyssRealRows.S(r, "ignore") != "" || AbyssRealRows.S(r, "remove") != "", Compare, 200, "abyss-filtergraph");

    [Test] public void Assemble_EqualsRealBinary() => AbyssRealRows.Check(Corpus, r => Has(r, "--assemble"), Compare, 200, "abyss-filtergraph");

    [Test]
    public void InvalidInput_IsRejected()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.AbyssFilterGraph(null!, new SequenceAssembler.AbyssFilterGraphOptions(25)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssFilterGraph("0 30 1\t;\t;\n", new SequenceAssembler.AbyssFilterGraphOptions(0)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssFilterGraph("0 30 1\t;\t;\n", new SequenceAssembler.AbyssFilterGraphOptions(25, MinOverlap: -1)));
    }
}

[TestFixture]
public class SequenceAssembler_AbyssPipelineStagesReal_Tests
{
    private const string Corpus = "abyss_pipeline_real_oracle.jsonl";

    private static string? CompareStages(JsonElement row)
    {
        int k = row.GetProperty("k").GetInt32();
        string S(string key) => AbyssRealRows.S(row, key);
        var errs = new List<string>();
        var fg = SequenceAssembler.AbyssFilterGraph(S("x-1.adj"), new SequenceAssembler.AbyssFilterGraphOptions(k), null, null, S("x-1.fa"));
        if (fg.GraphAdj != S("x-2.adj1") || fg.Stdout != S("x-1-rr.path")) errs.Add("abyss-filtergraph");
        var pb = SequenceAssembler.AbyssPopBubbles(S("x-2.fa"), S("x-2.adj"), new SequenceAssembler.AbyssPopBubblesOptions(k, WriteGraph: true));
        if (pb.Stdout != S("x-2.path") || pb.GraphAdj != S("x-3.adj")) errs.Add("PopBubbles");
        if (row.GetProperty("paired").GetBoolean())
        {
            var mp = SequenceAssembler.AbyssMergePaths(S("x-3.fa.fai") + S("x-4.fa.fai"), S("x-4.path1"), new SequenceAssembler.AbyssMergePathsOptions(k, 1000));
            if (AbyssRealRows.Lines(mp.Paths) != S("x-4.path2")) errs.Add("MergePaths");
            var po = SequenceAssembler.AbyssPathOverlap(S("x-4.adj"), S("x-4.path2"), new SequenceAssembler.AbyssPathOverlapOptions(SequenceAssembler.AbyssPathOverlapMode.Assemble, false, k));
            if (AbyssRealRows.Lines(po.Paths) != S("x-4.path3")) errs.Add("PathOverlap --assemble");
            var pc1 = SequenceAssembler.AbyssPathConsensus(S("x-3.fa") + S("x-4.fa"), S("x-4.adj"), S("x-4.path3"), new SequenceAssembler.AbyssPathConsensusOptions(k, WriteGraph: true));
            if (pc1.OutPath != S("x-5.path") || pc1.ConsensusFasta != S("x-5.fa") || pc1.GraphAdj != S("x-5.adj")) errs.Add("PathConsensus (x-5)");
            var po2 = SequenceAssembler.AbyssPathOverlap(S("x-5.adj"), S("x-5.path"), new SequenceAssembler.AbyssPathOverlapOptions(SequenceAssembler.AbyssPathOverlapMode.Overlap, false, k));
            if (po2.GraphAdj != S("x-6.adj")) errs.Add("PathOverlap --overlap");
            var sc = SequenceAssembler.AbyssScaffold([S("x-6.adj"), S("pe1-6.dist.dot")], new SequenceAssembler.AbyssScaffoldOptions(k, 15, 20, 1, 100, 5000, WriteGraph: true));
            if (AbyssRealRows.Lines(sc.Paths) != S("x-6.path") || sc.GraphDot != S("x-6.path.dot")) errs.Add("abyss-scaffold");
            var pc2 = SequenceAssembler.AbyssPathConsensus(S("x-6.fa"), S("x-6.adj"), S("x-6.path"), new SequenceAssembler.AbyssPathConsensusOptions(k, WriteGraph: true));
            if (pc2.OutPath != S("x-7.path") || pc2.ConsensusFasta != S("x-7.fa") || pc2.GraphAdj != S("x-7.adj")) errs.Add("PathConsensus (x-7)");
        }

        return errs.Count == 0 ? null : "stages differ: " + string.Join(", ", errs);
    }

    [Test] public void AllLibraries_EveryPortedStageEqualsTheRealFiles() => AbyssRealRows.Check(Corpus, _ => true, CompareStages, 80, "abyss-pe pipeline");

    [Test] public void GeneratedPairedLibraries_EqualRealFiles() => AbyssRealRows.Check(Corpus, r => r.GetProperty("kind").GetString() == "pipe", CompareStages, 40, "abyss-pe pipeline");

    [Test] public void ReplayedLibraries_EqualRealFiles() => AbyssRealRows.Check(Corpus, r => r.GetProperty("kind").GetString() == "pipe_replay", CompareStages, 36, "abyss-pe pipeline");

    [Test]
    public void Corpus_HasNonTrivialStages_AndTheFourLibrariesWhoseUnitigsDifferFromStage1AreFiltergraphShims()
    {
        int path1 = 0, scaffolds = 0, filtered = 0, differ = 0;
        foreach (var row in OracleData.ReadRows(Corpus))
        {
            if (AbyssRealRows.S(row, "x-4.path1") != "") path1++;
            if (AbyssRealRows.S(row, "x-6.path") != "") scaffolds++;
            if (AbyssRealRows.S(row, "x-2.adj1") != AbyssRealRows.S(row, "x-1.adj")) filtered++;
            if (row.TryGetProperty("unitigs_differ", out var d) && d.GetBoolean())
            {
                differ++;
                // the unitigs differ from stage 1 because abyss-filtergraph removes shim contigs (x-1 -> x-2); PopBubbles pops nothing in any library
                Assert.That(AbyssRealRows.S(row, "x-1.fa"), Is.Not.EqualTo(AbyssRealRows.S(row, "x-2.fa")));
                Assert.That(AbyssRealRows.S(row, "x-2.path"), Is.Empty);
            }
        }

        Assert.That(path1, Is.GreaterThanOrEqualTo(25));
        Assert.That(scaffolds, Is.GreaterThanOrEqualTo(15));
        Assert.That(filtered, Is.GreaterThanOrEqualTo(40));
        Assert.That(differ, Is.EqualTo(4));
    }
}
