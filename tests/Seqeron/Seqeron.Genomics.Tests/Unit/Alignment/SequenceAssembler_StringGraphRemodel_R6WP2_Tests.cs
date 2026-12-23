// ASSEMBLY-STRINGGRAPH-001 R6-WP2 — SGA SGContainRemoveVisitor remodel branch (remodelVertexForExcision, RemovalAlgorithm, inferTransitiveOverlap,
// isOverlapTransitive) and SGIdenticalRemoveVisitor (SequenceAssembler.ProcessSgaStringGraph)
// Evidence: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md (R6-WP2 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-STRINGGRAPH-001.md
// Source: jts/sga master (read as text): StringGraph/SGUtil.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp, SGVisitors.cpp, Bigraph/{Bigraph,Vertex,Edge,EdgeDesc}.cpp,
//         Util/{Match,SeqCoord,Util}.cpp.
// Oracle: tools/review/oracles/B10/sga_remodel_oracle.py — independent transcription; sga_remodel_oracle.jsonl: 150 graphs (14-31 reads of a mutated genome, both strands,
//         brute-force overlaps at ER 0-0.1, transitively reduced dovetail edges + containments, duplicates, identical reads, SS-flagged reads, exact / transitive / max-edges variants).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_StringGraphRemodel_R6WP2_Tests
{
    private static (IReadOnlyList<SgaVertexInput>, IReadOnlyList<SgaOverlapInput>, SgaGraphOptions) Load(System.Text.Json.JsonElement c)
    {
        var vs = c.GetProperty("vertices").EnumerateArray().Select(v => new SgaVertexInput(v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean())).ToList();
        var os = c.GetProperty("overlaps").EnumerateArray().Select(o => new SgaOverlapInput(
            o[0].GetString()!, o[1].GetString()!, o[2].GetInt32(), o[3].GetInt32(), o[4].GetInt32(), o[5].GetInt32(), o[6].GetInt32(), o[7].GetInt32(), o[8].GetBoolean(), o[9].GetInt32())).ToList();
        var opt = new SgaGraphOptions(c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), c.GetProperty("hasTransitive").GetBoolean(),
            c.GetProperty("exact").GetBoolean(), c.GetProperty("loadMinOverlap").GetInt32(), c.GetProperty("maxEdges").GetInt32(), FullAssemble: false, SmoothingRounds: 0, Simplify: false, HashOrder: false);
        return (vs, os, opt);
    }

    [Test]
    public void ProcessSgaStringGraph_MatchesOracle_150Graphs()
    {
        int cases = 0, containedRemoved = 0, identicalRemoved = 0, withEdges = 0, transitiveOrExact = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_remodel_oracle.jsonl"))
        {
            var (vs, os, opt) = Load(c);
            var got = ProcessSgaStringGraph(vs, os, opt, c.GetProperty("removeIdentical").GetBoolean(), c.GetProperty("removeContained").GetBoolean());
            var exp = c.GetProperty("exp");
            var ev = exp.GetProperty("vertices").EnumerateArray().ToList();
            Assert.That(got.Vertices, Has.Count.EqualTo(ev.Count), $"case {cases} vertices");
            for (int i = 0; i < ev.Count; i++)
            {
                var v = got.Vertices[i];
                Assert.That(v.Id, Is.EqualTo(ev[i][0].GetString()), $"case {cases} vertex {i}");
                Assert.That(v.Contained, Is.EqualTo(ev[i][1].GetBoolean()), $"case {cases} vertex {v.Id} contained");
                var ee = ev[i][2].EnumerateArray().ToList();
                Assert.That(v.Edges, Has.Count.EqualTo(ee.Count), $"case {cases} vertex {v.Id} edge count");
                for (int j = 0; j < ee.Count; j++)
                {
                    var e = v.Edges[j];
                    Assert.That((e.To, e.Antisense, e.ReverseComplement, e.MatchStart, e.MatchEnd, e.SeqLength), Is.EqualTo(
                        (ee[j][0].GetString(), ee[j][1].GetBoolean(), ee[j][2].GetBoolean(), ee[j][3].GetInt32(), ee[j][4].GetInt32(), ee[j][5].GetInt32())),
                        $"case {cases} vertex {v.Id} edge {j}");
                }

                if (ee.Count > 0) withEdges++;
            }

            Assert.That(got.HasContainment, Is.EqualTo(exp.GetProperty("hasContainment").GetBoolean()), $"case {cases}");
            Assert.That(got.ContainRounds, Is.EqualTo(exp.GetProperty("rounds").GetInt32()), $"case {cases} rounds");
            Assert.That(got.IdenticalRemoved, Is.EqualTo(exp.GetProperty("identical").GetInt32()), $"case {cases} identical");
            Assert.That(got.ContainedRemoved, Is.EqualTo(exp.GetProperty("contained").GetInt32()), $"case {cases} contained");
            Assert.That(got.DuplicateEdgesRemoved, Is.EqualTo(exp.GetProperty("dups").GetInt32()), $"case {cases} duplicates");
            if (got.ContainedRemoved > 0) containedRemoved++;
            if (got.IdenticalRemoved > 0) identicalRemoved++;
            if (opt.HasTransitive || opt.ExactMode) transitiveOrExact++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(150));
        Assert.That(containedRemoved, Is.GreaterThan(100));
        Assert.That(identicalRemoved, Is.GreaterThan(15));
        Assert.That(transitiveOrExact, Is.GreaterThan(10));
        Assert.That(withEdges, Is.GreaterThan(500));
    }

    [Test]
    public void ProcessSgaStringGraph_Remodel_ReconnectsNeighboursOfARemovedContainedRead()
    {
        // genome 0..59; A = [0,30), B = [10,40) (flagged substring-contained, SS:i:1), C = [25,55). A-C overlap by 5 bases only: in the transitively reduced graph the edge
        // A-C is absent (it is transitive through B); when B is removed, SGA's remodelVertexForExcision adds it (overlap 5 >= minOverlap 5, error rate 0).
        string g = "ACGTTGCAAGGCTTACCGATAGCGCATTAGGCCTAATCGGATCCAGTCAGGTTCAAGCTA"; // 60
        var vs = new List<SgaVertexInput> { new("A", g[0..30]), new("B", g[10..40], true), new("C", g[25..55]) };
        var os = new List<SgaOverlapInput>
        {
            new("A", "B", 10, 29, 30, 0, 19, 30, false),
            new("B", "C", 15, 29, 30, 0, 14, 30, false),
        };
        var remodelled = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HashOrder = false }, removeContained: true);
        Assert.That(remodelled.Vertices.Select(v => v.Id), Is.EqualTo(new[] { "A", "C" }));
        Assert.That(remodelled.ContainedRemoved, Is.EqualTo(1));
        var a = remodelled.Vertices[0];
        Assert.That(a.Edges.Select(e => (e.To, e.Antisense, e.ReverseComplement, e.MatchStart, e.MatchEnd, e.SeqLength)), Is.EqualTo(new[] { ("C", false, false, 25, 29, 30) }),
            "A gains the 5-base overlap with C (A suffix, C prefix)");
        var c = remodelled.Vertices[1];
        Assert.That(c.Edges.Select(e => (e.To, e.Antisense, e.MatchStart, e.MatchEnd)), Is.EqualTo(new[] { ("A", true, 0, 4) }));
        // without remodelling (exact mode, or an overlap set that still has transitive edges) the edges of B are just dropped
        var exact = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, ExactMode = true, HashOrder = false }, removeContained: true);
        var trans = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HasTransitive = true, HashOrder = false }, removeContained: true);
        Assert.That(exact.Vertices.Select(v => v.Edges.Count), Is.EqualTo(new[] { 0, 0 }));
        Assert.That(trans.Vertices.Select(v => v.Edges.Count), Is.EqualTo(new[] { 0, 0 }));
        // a minimum overlap above 5 keeps the 5-base overlap out
        var strict = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 6, HashOrder = false }, removeContained: true);
        Assert.That(strict.Vertices.Select(v => v.Edges.Count), Is.EqualTo(new[] { 0, 0 }));
    }

    [Test]
    public void ProcessSgaStringGraph_IdenticalVisitor_RemovesOneOfTwoIdenticalReads()
    {
        string s = "ACGTACGGATTCAGGCATCGATCGGA";
        var vs = new List<SgaVertexInput> { new("a", s), new("b", s), new("c", s[8..] + "TTGACCA") };
        var os = new List<SgaOverlapInput>
        {
            new("a", "b", 0, 25, 26, 0, 25, 26, false), // identical: mutual containment
            new("a", "c", 8, 25, 26, 0, 17, 25, false),
        };
        var res = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HashOrder = false }, removeIdentical: true, removeContained: false);
        Assert.That(res.IdenticalRemoved, Is.EqualTo(1));
        Assert.That(res.Vertices.Select(v => v.Id).ToArray(), Has.Length.EqualTo(2));
        // mutual containment: SGA keeps the lexicographically lower id's counterpart... the contained one is the higher-index per getContainedIdx
        Assert.That(res.Vertices.Select(v => v.Id), Does.Contain("c"));
    }

    [Test]
    public void ProcessSgaStringGraph_ArgumentAndDefaults()
    {
        Assert.Throws<ArgumentNullException>(() => ProcessSgaStringGraph(null!, new List<SgaOverlapInput>()));
        Assert.Throws<ArgumentNullException>(() => ProcessSgaStringGraph(new List<SgaVertexInput>(), null!));
        Assert.Throws<ArgumentException>(() => ProcessSgaStringGraph(new[] { new SgaVertexInput("x", "ACGT"), new SgaVertexInput("x", "ACGT") }, Array.Empty<SgaOverlapInput>()));
        var empty = ProcessSgaStringGraph(Array.Empty<SgaVertexInput>(), Array.Empty<SgaOverlapInput>());
        Assert.That(empty.Vertices, Is.Empty);
        Assert.That(new SgaGraphOptions().MaxEdges, Is.EqualTo(128));
        // an overlap naming an unknown read is skipped
        var r = ProcessSgaStringGraph(new[] { new SgaVertexInput("x", "ACGT") }, new[] { new SgaOverlapInput("x", "nope", 0, 3, 4, 0, 3, 4, false) }, SgaGraphOptions.GraphPrimitives);
        Assert.That(r.Vertices.Single().Edges, Is.Empty);
        // invalid coordinate = SGA assert
        Assert.Throws<InvalidOperationException>(() => ProcessSgaStringGraph(new[] { new SgaVertexInput("x", "ACGT") }, new[] { new SgaOverlapInput("x", "x", 3, 1, 4, 0, 3, 4, false) }));
    }

    [Test]
    public void SgaCoordinateAlgebra_InferTransitiveOverlap_ThroughTheGraph()
    {
        // X = 0..29, Y = 10..39 (substring-contained, removed), Z = 20..49, W = 8..41. Overlaps X-Y (20), Y-Z (20), X-W (22), W-Z (22).
        // After Y is removed the X-Z overlap (10 bases) is a candidate edge of X but transitive through W (isOverlapTransitive of inferTransitiveOverlap(W-X, W-Z)):
        // the remodel must not add it.
        string g = "TGCATCGGATCCAGTTCAGGCTAAGCTTGACCGATAGGCATTCAGCGTATGCCAGTAG";
        var vs = new List<SgaVertexInput> { new("X", g[0..30]), new("Y", g[10..40], true), new("Z", g[20..50]), new("W", g[8..42]) };
        var os = new List<SgaOverlapInput>
        {
            new("X", "Y", 10, 29, 30, 0, 19, 30, false), new("Y", "Z", 10, 29, 30, 0, 19, 30, false),
            new("X", "W", 8, 29, 30, 0, 21, 34, false), new("W", "Z", 12, 33, 34, 0, 21, 30, false),
        };
        var res = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HashOrder = false }, removeContained: true);
        Assert.That(res.Vertices.Select(v => v.Id), Is.EqualTo(new[] { "W", "X", "Z" }));
        Assert.That(res.Vertices.Single(v => v.Id == "X").Edges.Select(e => e.To), Is.EqualTo(new[] { "W" }), "X keeps only its edge to W (X-Z is transitive through W)");
        Assert.That(res.Vertices.Single(v => v.Id == "Z").Edges.Select(e => e.To), Is.EqualTo(new[] { "W" }));
        // with an error rate the identical sequences still give error rate 0: same result; a read with a mismatch inside the X-Z overlap makes X-Z a real, non-transitive edge only
        // when its error rate exceeds the threshold -> with ER 0 and a mutated Z the candidate is rejected by calcErrorRate and its neighbours are explored instead
        var mutated = vs.ToList();
        char[] z = g[20..50].ToCharArray();
        z[3] = z[3] == 'A' ? 'C' : 'A'; // inside the 10-base X-Z overlap (Z positions 0..9)
        mutated[2] = new SgaVertexInput("Z", new string(z));
        var res2 = ProcessSgaStringGraph(mutated, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HashOrder = false }, removeContained: true);
        Assert.That(res2.Vertices.Single(v => v.Id == "X").Edges.Select(e => e.To), Is.EqualTo(new[] { "W" }));
    }
}
