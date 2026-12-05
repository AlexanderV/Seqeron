// ASSEMBLY-DBG-001 R4-WP9b — IDBA-UD ContigGraph stages + LocalAssembler (AssembleDeBruijnMultiK with IdbaContigGraphOptions)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP9b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: loneknightpy/idba master (read as text): release/idba_ud.cpp (Assemble, LocalAssembly, Iterate), graph/contig_graph.cpp/.h (+ contig_graph_vertex.h,
//         contig_graph_path.h, contig_graph_branch_group.cpp, contig_builder.h, contig_info.h), assembly/local_assembler.cpp/.h, graph/hash_graph.cpp (Assemble),
//         basic/histgram.h, assembly/assembly_utility.cpp; libstdc++ stl_algo.h (std::sort).
// Oracle: tools/review/oracles/B10/idba_contig_graph_oracle.py — independent transcription (single thread, vertex-order loops); 80 stage-level cases
//         (idba_contig_graph_ops_oracle.jsonl: hash-graph unitigs → listed ContigGraph operations → vertices with counts and edge masks) and 80 pipeline cases
//         (idba_contig_graph_pipeline_oracle.jsonl: paired reads, 2–4 k sizes, every iteration's contig graph, corrected contigs, insert-size validity, local contigs, final contigs).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_IdbaContigGraph_Tests
{
    internal static List<JsonElement> ResourceRows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string[] Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();

    private static void ApplyOp(IdbaContigGraph g, JsonElement op)
    {
        string name = op[0].GetString()!;
        double D(int i) => op[i].GetDouble();
        int I(int i) => op[i].GetInt32();
        switch (name)
        {
            case "RemoveDeadEnd": g.RemoveDeadEnd(I(1)); break;
            case "RemoveBubble": g.RemoveBubble(); break;
            case "MergeSimilarPath": g.MergeSimilarPath(); break;
            case "RemoveLocalLowCoverage": g.RemoveLocalLowCoverage(D(1), I(2), D(3)); break;
            case "IterateLocalCoverage": g.IterateLocalCoverage(I(1), D(2), D(3), D(4), D(5)); break;
            case "RemoveLowCoverage": g.RemoveLowCoverage(D(1), I(2)); break;
            case "IterateCoverage": g.IterateCoverage(I(1), D(2), D(3)); break;
            case "SortVertices": g.SortVertices(); break;
            case "Trim": g.Trim(I(1)); break;
            case "MergeSimplePaths": g.MergeSimplePaths(); break;
            default: throw new InvalidOperationException(name);
        }
    }

    [Test]
    public void ContigGraphOperations_MatchOracle_80Cases()
    {
        int cases = 0, bubbles = 0, shrunk = 0;
        foreach (var c in ResourceRows("idba_contig_graph_ops_oracle.jsonl"))
        {
            var reads = Strings(c.GetProperty("reads"));
            var g = IdbaFirstContigGraph(reads, c.GetProperty("k").GetInt32(), c.GetProperty("minCount").GetInt32());
            int before = g.Vertices.Count;
            foreach (var op in c.GetProperty("ops").EnumerateArray())
                ApplyOp(g, op);
            var exp = c.GetProperty("exp").EnumerateArray().ToList();
            Assert.That(g.Vertices, Has.Count.EqualTo(exp.Count), $"case {cases}");
            for (int i = 0; i < exp.Count; i++)
            {
                var v = g.Vertices[i];
                Assert.That(v.Contig, Is.EqualTo(exp[i][0].GetString()), $"case {cases} vertex {i}");
                Assert.That(v.Info.KmerCount, Is.EqualTo(exp[i][1].GetInt64()), $"case {cases} vertex {i} count");
                Assert.That(v.Info.In, Is.EqualTo(exp[i][2].GetInt32()), $"case {cases} vertex {i} in");
                Assert.That(v.Info.Out, Is.EqualTo(exp[i][3].GetInt32()), $"case {cases} vertex {i} out");
                Assert.That(v.Info.Counts, Is.EqualTo(exp[i][4].EnumerateArray().Select(x => x.GetInt32())), $"case {cases} vertex {i} counts");
                Assert.That(v.Info.KmerSize, Is.EqualTo(exp[i][5].GetInt32()), $"case {cases} vertex {i} k");
            }

            if (c.GetProperty("ops").EnumerateArray().Any(o => o[0].GetString() == "RemoveBubble") && g.Vertices.Count < before) bubbles++;
            if (g.Vertices.Count < before) shrunk++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(80));
        Assert.That(shrunk, Is.GreaterThan(50), "the stages remove vertices in most oracle cases");
        Assert.That(bubbles, Is.GreaterThan(5));
    }

    [Test]
    public void AssembleDeBruijnMultiK_ContigGraph_MatchesOracleTraceAndResult_80Cases()
    {
        int cases = 0, withLocal = 0, graphDiffers = 0, invalid = 0;
        foreach (var c in ResourceRows("idba_contig_graph_pipeline_oracle.jsonl"))
        {
            var reads = Strings(c.GetProperty("reads"));
            var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var cg = new IdbaContigGraphOptions(c.GetProperty("bubble").GetBoolean(), c.GetProperty("coverage").GetBoolean(), c.GetProperty("local").GetBoolean(),
                c.GetProperty("innerMinK").GetInt32(), c.GetProperty("innerStep").GetInt32());
            var opts = new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), c.GetProperty("maxMismatch").GetInt32(), c.GetProperty("seed").GetInt32());
            var (contigs, trace) = AssembleIdbaContigGraphMultiK(
                reads, ks, c.GetProperty("minLen").GetInt32(), c.GetProperty("minSupport").GetInt32(), c.GetProperty("minCount").GetInt32(),
                c.GetProperty("correct").GetBoolean(), opts, cg);

            var expTrace = c.GetProperty("trace").EnumerateArray().ToList();
            Assert.That(trace, Has.Count.EqualTo(expTrace.Count), $"case {cases}");
            for (int i = 0; i < expTrace.Count; i++)
            {
                var e = expTrace[i];
                Assert.That(trace[i].Graph, Is.EqualTo(Strings(e.GetProperty("graph"))), $"case {cases} k-step {i} graph");
                Assert.That(trace[i].Contigs, Is.EqualTo(Strings(e.GetProperty("contigs"))), $"case {cases} k-step {i} contigs");
                Assert.That(trace[i].Counts, Is.EqualTo(e.GetProperty("counts").EnumerateArray().Select(x => x.GetInt64())), $"case {cases} k-step {i} counts");
                if (e.TryGetProperty("contigsCorrected", out var cc))
                {
                    Assert.That(trace[i].CorrectedContigs, Is.EqualTo(Strings(cc)), $"case {cases} k-step {i} corrected");
                    Assert.That(trace[i].Valid, Is.EqualTo(e.GetProperty("valid").GetBoolean()), $"case {cases} k-step {i} valid");
                    var local = e.GetProperty("local").EnumerateArray().Select(Strings).ToList();
                    Assert.That(trace[i].Local, Has.Count.EqualTo(local.Count), $"case {cases} k-step {i} local count");
                    for (int j = 0; j < local.Count; j++)
                        Assert.That(trace[i].Local[j], Is.EqualTo(local[j]), $"case {cases} k-step {i} local {j}");
                    if (local.Any(l => l.Length > 0)) withLocal++;
                    if (!e.GetProperty("valid").GetBoolean()) invalid++;
                }

                if (!trace[i].Graph.SequenceEqual(trace[i].Contigs)) graphDiffers++;
            }

            string[] canon = contigs.Select(x => string.CompareOrdinal(x, Rc(x)) <= 0 ? x : Rc(x)).Distinct().OrderBy(x => x, StringComparer.Ordinal).ToArray();
            Assert.That(canon, Is.EqualTo(Strings(c.GetProperty("exp"))), $"case {cases} final contigs");

            var viaPublic = AssembleDeBruijnMultiK(reads, ks, c.GetProperty("minLen").GetInt32(), c.GetProperty("minSupport").GetInt32(), true,
                correctReads: c.GetProperty("correct").GetBoolean(), correctionOptions: opts, minCount: c.GetProperty("minCount").GetInt32(), contigGraph: cg);
            Assert.That(viaPublic.Contigs.Select(x => string.CompareOrdinal(x, Rc(x)) <= 0 ? x : Rc(x)).Distinct().OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(canon), $"case {cases} public API");
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(80));
        Assert.That(withLocal, Is.GreaterThan(20), "the local assembler produces contigs in many iterations");
        Assert.That(graphDiffers, Is.GreaterThan(10), "the coverage iteration changes graph-k into contig-k");
    }

    [Test]
    public void IdbaStdSort_MatchesGccStdSort_OnRecordedOutputs()
    {
        // idba_std_sort_gcc.jsonl: g++ std::sort(pair<key,id>, key descending) recorded by tools/review/oracles/B10/idba_std_sort_ref.cpp (48 inputs, 5-1500 elements, many ties)
        int cases = 0;
        foreach (var c in ResourceRows("idba_std_sort_gcc.jsonl"))
        {
            var items = c.GetProperty("keys").EnumerateArray().Select((k, i) => (Key: k.GetInt32(), Id: i)).ToList();
            IdbaStdSort(items, (a, b) => a.Key > b.Key);
            Assert.That(items.Select(x => x.Id), Is.EqualTo(c.GetProperty("exp").EnumerateArray().Select(x => x.GetInt32())), $"case {cases}");
            cases++;
        }

        Assert.That(cases, Is.EqualTo(48));
    }

    [Test]
    public void ContigGraph_Percentile_NegativeProbabilityWrapsToZero()
    {
        // idba_ud: `unsigned half = size() * p`; gcc x86-64 wraps a p below -1/size to a huge value, so nothing exceeds it and 0 is returned
        var counts = new[] { 3, 3, 5, 9, 9, 9 };
        Assert.That(IdbaPercentile(counts, 0.5), Is.EqualTo(9));    // half = 3: running sums 2, 3, 6 -> the first value whose sum exceeds 3 is 9
        Assert.That(IdbaPercentile(counts, 0.0), Is.EqualTo(3));
        Assert.That(IdbaPercentile(counts, -0.1), Is.EqualTo(3));   // -0.6 truncates to 0
        Assert.That(IdbaPercentile(counts, -1.0), Is.EqualTo(0));   // -6 wraps
        Assert.That(IdbaPercentile(counts, double.NaN), Is.EqualTo(3));
    }

    [Test]
    public void ContigGraph_RemoveBubble_KeepsHigherCountBranch_AndMergesIntoOneContig()
    {
        // a SNP bubble in a 120 bp backbone: the branch with the larger k-mer count survives (ContigGraphBranchGroup::Merge), tips and bubbles vanish
        var rng = new Random(11);
        string Rnd(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string left = Rnd(60), right = Rnd(60);
        var reads = new List<string>();
        for (int i = 0; i < 12; i++) reads.Add(left + "A" + right);
        for (int i = 0; i < 3; i++) reads.Add(left + "C" + right);
        var g = IdbaFirstContigGraph(reads, 15, 1);
        Assert.That(g.Vertices.Count, Is.GreaterThan(1));
        int removed = g.RemoveBubble();
        Assert.That(removed, Is.GreaterThanOrEqualTo(1));
        var contig = g.Vertices.Single().Contig;
        Assert.That(contig == left + "A" + right || contig == Rc(left + "A" + right));
    }

    [Test]
    public void IdbaContigGraph_Disabled_LeavesTheDefaultPipelineUnchanged()
    {
        var rng = new Random(5);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 120).Select(_ => genome.Substring(rng.Next(0, 340), 60)).ToList();
        var plain = AssembleDeBruijnMultiK(reads, new[] { 15, 21 }, 50, correctReads: false);
        var withNull = AssembleDeBruijnMultiK(reads, new[] { 15, 21 }, 50, correctReads: false, contigGraph: null);
        Assert.That(withNull.Contigs, Is.EqualTo(plain.Contigs));
    }

    [Test]
    public void IdbaContigGraphOptions_Validate_RejectsBadInnerK()
    {
        var reads = new List<string> { new('A', 50), new('C', 50) };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(reads, new[] { 15, 21 }, 10, contigGraph: new IdbaContigGraphOptions(InnerMinK: 1)));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(reads, new[] { 15, 21 }, 10, contigGraph: new IdbaContigGraphOptions(InnerStep: 0)));
    }
}
