// ASSEMBLY-STRINGGRAPH-001 R8-WP2 (F744) — SGA Bigraph::simplify (merge of unbranched chains: Bigraph::merge, Vertex::merge, Edge::join / extend / getLabel,
// Match::inverseTranslate) on the ProcessSgaStringGraph model.
// Source: jts/sga master (read as text): Bigraph/Bigraph.cpp (simplify, merge), Bigraph/Vertex.cpp (merge), Bigraph/Edge.cpp (join, extend, getLabel, extendMatch,
//         extendMatchFullLength, updateSeqLen, offsetMatch), Util/Match.cpp (inverseTranslate), Bigraph/Vertex.h (uint16_t coverage, 1).
// Oracle: tools/review/oracles/B10/sga_simplify_oracle.py — independent transcription; sga_simplify_oracle.jsonl: 140 graphs of the remodel generator (14-31 reads of a mutated
//         genome, both strands, ER 0-0.1, containments removed first), 447 merges in 131 graphs.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaSimplify_R8WP2_Tests
{
    [Test]
    public void ProcessSgaStringGraph_Simplify_MatchesOracle_140Graphs()
    {
        int cases = 0, changed = 0, merges = 0, withEdges = 0, coveragePositive = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_simplify_oracle.jsonl"))
        {
            var vs = c.GetProperty("vertices").EnumerateArray().Select(v => new SgaVertexInput(v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean())).ToList();
            var os = c.GetProperty("overlaps").EnumerateArray().Select(o => new SgaOverlapInput(
                o[0].GetString()!, o[1].GetString()!, o[2].GetInt32(), o[3].GetInt32(), o[4].GetInt32(), o[5].GetInt32(), o[6].GetInt32(), o[7].GetInt32(), o[8].GetBoolean(), o[9].GetInt32())).ToList();
            var opt = new SgaGraphOptions(c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), c.GetProperty("hasTransitive").GetBoolean(),
                c.GetProperty("exact").GetBoolean(), c.GetProperty("loadMinOverlap").GetInt32(), c.GetProperty("maxEdges").GetInt32(), Simplify: true, SmoothingRounds: 0, FullAssemble: false, HashOrder: false);
            var got = ProcessSgaStringGraph(vs, os, opt, false, true);
            var exp = c.GetProperty("exp");
            var ev = exp.GetProperty("vertices").EnumerateArray().ToList();
            Assert.That(got.Vertices, Has.Count.EqualTo(ev.Count), $"case {cases} vertices");
            int before = exp.GetProperty("before").GetInt32();
            if (before > ev.Count) changed++;
            merges += before - ev.Count;
            for (int i = 0; i < ev.Count; i++)
            {
                var v = got.Vertices[i];
                Assert.That(v.Id, Is.EqualTo(ev[i][0].GetString()), $"case {cases} vertex {i}");
                Assert.That(v.Contained, Is.EqualTo(ev[i][1].GetBoolean()), $"case {cases} vertex {v.Id} contained");
                Assert.That(v.Sequence, Is.EqualTo(ev[i][3].GetString()), $"case {cases} vertex {v.Id} sequence");
                Assert.That(v.Coverage, Is.EqualTo(ev[i][4].GetInt32()), $"case {cases} vertex {v.Id} coverage");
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
                if (v.Coverage > 1) coveragePositive++;
            }

            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(changed, Is.GreaterThan(100));
        Assert.That(merges, Is.GreaterThan(300));
        Assert.That(withEdges, Is.GreaterThan(100));
        Assert.That(coveragePositive, Is.GreaterThan(100));
    }

    [Test]
    public void ProcessSgaStringGraph_Smoothing_MatchesOracle_140BubbleGraphs()
    {
        // sga_smooth_oracle.jsonl: 140 graphs of 2-3 haplotypes (SNP / 1-3 base indel / double SNP variants between shared flanks, reads of both strands, ER 0); sga assemble order:
        // simplify, `rounds` x SGSmoothingVisitor (sweep of the red vertices), simplify. 82 graphs lose a bubble (67 simple, 15 complex walks).
        int cases = 0, withBubble = 0, simple = 0, complex = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_smooth_oracle.jsonl"))
        {
            var vs = c.GetProperty("vertices").EnumerateArray().Select(v => new SgaVertexInput(v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean())).ToList();
            var os = c.GetProperty("overlaps").EnumerateArray().Select(o => new SgaOverlapInput(
                o[0].GetString()!, o[1].GetString()!, o[2].GetInt32(), o[3].GetInt32(), o[4].GetInt32(), o[5].GetInt32(), o[6].GetInt32(), o[7].GetInt32(), o[8].GetBoolean(), o[9].GetInt32())).ToList();
            var opt = new SgaGraphOptions(c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), false, false, 0, 128, SmoothingRounds: c.GetProperty("rounds").GetInt32(), Simplify: false, FullAssemble: false, HashOrder: false);
            var got = ProcessSgaStringGraph(vs, os, opt, false, true);
            var exp = c.GetProperty("exp");
            var ev = exp.GetProperty("vertices").EnumerateArray().ToList();
            Assert.That(got.Vertices, Has.Count.EqualTo(ev.Count), $"case {cases} vertices");
            Assert.That(got.SimpleBubblesRemoved, Is.EqualTo(exp.GetProperty("simple").GetInt32()), $"case {cases} simple bubbles");
            Assert.That(got.ComplexBubblesRemoved, Is.EqualTo(exp.GetProperty("complex").GetInt32()), $"case {cases} complex bubbles");
            for (int i = 0; i < ev.Count; i++)
            {
                var v = got.Vertices[i];
                Assert.That(v.Id, Is.EqualTo(ev[i][0].GetString()), $"case {cases} vertex {i}");
                Assert.That(v.Sequence, Is.EqualTo(ev[i][3].GetString()), $"case {cases} vertex {v.Id} sequence");
                Assert.That(v.Coverage, Is.EqualTo(ev[i][4].GetInt32()), $"case {cases} vertex {v.Id} coverage");
                var ee = ev[i][2].EnumerateArray().ToList();
                Assert.That(v.Edges, Has.Count.EqualTo(ee.Count), $"case {cases} vertex {v.Id} edge count");
                for (int j = 0; j < ee.Count; j++)
                {
                    var e = v.Edges[j];
                    Assert.That((e.To, e.Antisense, e.ReverseComplement, e.MatchStart, e.MatchEnd, e.SeqLength), Is.EqualTo(
                        (ee[j][0].GetString(), ee[j][1].GetBoolean(), ee[j][2].GetBoolean(), ee[j][3].GetInt32(), ee[j][4].GetInt32(), ee[j][5].GetInt32())),
                        $"case {cases} vertex {v.Id} edge {j}");
                }
            }

            if (got.SimpleBubblesRemoved + got.ComplexBubblesRemoved > 0) withBubble++;
            simple += got.SimpleBubblesRemoved;
            complex += got.ComplexBubblesRemoved;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(withBubble, Is.GreaterThan(60));
        Assert.That(simple, Is.GreaterThan(50));
        Assert.That(complex, Is.GreaterThan(5));
    }

    [Test]
    public void BubbleDivergenceDefaults_AreTheDoublesOfSgaFloatLiterals()
    {
        // assemble.cpp: `static double maxBubbleDivergence = 0.05f; static double maxBubbleGapDivergence = 0.01f;` -> 0.0500000007 and 0.00999999978: one gap column in exactly 100
        // alignment columns (gap fraction 0.01) is rejected by SGA (0.01 > 0.00999999978), the former double default 0.01 accepted it.
        var o = new StringGraphOptions();
        Assert.That(o.MaxBubbleDivergence, Is.EqualTo((double)0.05f));
        Assert.That(o.MaxBubbleGapDivergence, Is.EqualTo((double)0.01f));
        var rng = new Random(3);
        string kept = new(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string other = kept.Remove(50, 1);
        Assert.That(BubbleBranchWithinLimits(kept, other, o), Is.False, "1 gap column of 100: 0.01 > (double)0.01f");
        Assert.That(BubbleBranchWithinLimits(kept, other, new StringGraphOptions { MaxBubbleGapDivergence = 0.01 }), Is.True, "the exact double 0.01 would accept it");
    }

    [Test]
    public void ProcessSgaStringGraph_Simplify_JoinsALinearChainIntoOneContig()
    {
        // genome 0..59 tiled by A = [0,30), B = [10,40), C = [25,55): A-B overlap 20, B-C overlap 15; A-C overlap by 5 is transitive (not an edge here).
        string g = "ACGTTGCAAGGCTTACCGATAGCGCATTAGGCCTAATCGGATCCAGTCAGGTTCAAGCTA";
        var vs = new List<SgaVertexInput> { new("A", g[0..30]), new("B", g[10..40]), new("C", g[25..55]) };
        var os = new List<SgaOverlapInput>
        {
            new("A", "B", 10, 29, 30, 0, 19, 30, false),
            new("B", "C", 15, 29, 30, 0, 14, 30, false),
        };
        var plain = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, HashOrder = false }, removeContained: true);
        Assert.That(plain.Vertices, Has.Count.EqualTo(3));
        var res = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, Simplify = true, HashOrder = false }, removeContained: true);
        Assert.That(res.Vertices, Has.Count.EqualTo(1));
        Assert.That(res.Vertices[0].Id, Is.EqualTo("A"));
        Assert.That(res.Vertices[0].Sequence, Is.EqualTo(g[0..55]));
        Assert.That(res.Vertices[0].Coverage, Is.EqualTo(3));
        Assert.That(res.Vertices[0].Edges, Is.Empty);
    }

    [Test]
    public void ProcessSgaStringGraph_Simplify_KeepsBranchPointsAndRequiresNoContainment()
    {
        // A overlaps both B and C at its end (two sense edges): A is not merged with either.
        string g = "ACGTTGCAAGGCTTACCGATAGCGCATTAGGCCTAATCGGATCCAGTCAGGTTCAAGCTA";
        string alt = g[10..40].Remove(25, 1).Insert(25, g[35] == 'A' ? "C" : "A");
        var vs = new List<SgaVertexInput> { new("A", g[0..30]), new("B", g[10..40]), new("C", alt) };
        var os = new List<SgaOverlapInput>
        {
            new("A", "B", 10, 29, 30, 0, 19, 30, false),
            new("A", "C", 10, 29, 30, 0, 19, 30, false),
        };
        var res = ProcessSgaStringGraph(vs, os, SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, Simplify = true, HashOrder = false }, removeContained: true);
        Assert.That(res.Vertices.Select(v => v.Id), Is.EqualTo(new[] { "A", "B", "C" }));
        Assert.That(res.Vertices.All(v => v.Coverage == 1));
        // simplify asserts !hasContainment: with the containment rounds off and a contained read flagged, SGA aborts.
        var flagged = new List<SgaVertexInput> { new("A", g[0..30]), new("B", g[10..40], true) };
        Assert.Throws<InvalidOperationException>(() => ProcessSgaStringGraph(flagged, [], SgaGraphOptions.GraphPrimitives with { MinOverlap = 5, Simplify = true, HashOrder = false }, removeContained: false));
    }
}
