// ASSEMBLY-STRINGGRAPH-001 — SGA assemble clean-up: breadth-first complex-bubble search (SGSmoothingVisitor + SGSearch::findVariantWalks),
// cumulative indel length, SGSmallRepeatResolveVisitor (--resolve-small), edge cap / super repeats (--max-edges).
// Evidence: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md (F280-F283)
// TestSpec: tests/TestSpecs/ASSEMBLY-STRINGGRAPH-001.md
// Source: SGA src/StringGraph/SGVisitors.cpp, SGSearch.cpp, GraphSearchTree.h, SGAlgorithms.cpp, src/SGA/assemble.cpp.
// Oracle: tools/review/oracles/B10/string_graph_oracle.py `cleanup` (independent Python transcription).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_StringGraphCleanup_Tests
{
    private static IEnumerable<string> ResourceLines(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) yield return line;
    }

    private static StringGraphOptions OptionsFrom(JsonElement o) => new()
    {
        MinTipLength = o.GetProperty("mintip").GetInt32(),
        TipRounds = o.GetProperty("tiprounds").GetInt32(),
        SmallRepeatResolveLength = o.GetProperty("small").GetInt32(),
        MaxEdges = o.GetProperty("maxedges").GetInt32(),
        BubbleRounds = o.GetProperty("rounds").GetInt32(),
        MaxBubbleDivergence = o.GetProperty("maxdiv").GetDouble(),
        MaxBubbleGapDivergence = o.GetProperty("maxgapdiv").GetDouble(),
        MaxBubbleIndelLength = o.GetProperty("maxindel").GetInt32(),
        CumulativeIndelLength = o.GetProperty("cumulative").GetBoolean(),
        MaxBubbleWalks = o.GetProperty("maxwalks").GetInt32(),
        MaxBubbleDistance = o.GetProperty("maxdist").GetInt32(),
        // the oracle (R2-WP3) transcribes the visitors that run after SGUtil::loadASQG; its random graphs contain duplicate edges that the
        // SGDuplicateVisitor (R4-WP9d, tested by its own oracle) would delete on load, so that step is off here
        RemoveDuplicateEdges = false,
    };

    [Test]
    public void CleanStringGraph_MatchesPythonOracle_600Cases()
    {
        int cases = 0, withBubble = 0, withComplex = 0, withSmall = 0, withTip = 0, withSuper = 0;
        foreach (string line in ResourceLines("string_graph_cleanup_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            var nodes = c.GetProperty("nodes").EnumerateArray().Select(x => x.GetString()!).ToList();
            var cov = c.GetProperty("cov").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var edges = c.GetProperty("edges").EnumerateArray().Select(e => e.EnumerateArray().Select(x => x.GetInt32()).ToArray())
                .Select(a => new StringGraphEdge(a[0], a[1], a[2], a[3])).ToList();
            var r = CleanStringGraph(nodes, edges, cov, c.GetProperty("ds").GetBoolean(), OptionsFrom(c.GetProperty("opt")));

            var removed = Enumerable.Range(0, r.RemovedReads.Count).Where(i => r.RemovedReads[i]).ToList();
            var expectedRemoved = c.GetProperty("removed").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var keep = r.Edges.Select(e => (e.From, e.To)).OrderBy(x => x).ToList();
            var expectedKeep = c.GetProperty("keep").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32())).ToList();
            var s = c.GetProperty("stats").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            Assert.Multiple(() =>
            {
                Assert.That(removed, Is.EqualTo(expectedRemoved), $"case {cases} removed reads");
                Assert.That(keep, Is.EqualTo(expectedKeep), $"case {cases} edges");
                Assert.That(new[] { r.SuperRepeatReads, r.TipReads, r.SmallRepeatEdges, r.Bubbles, r.ComplexBubbles, r.BubbleReads }, Is.EqualTo(s), $"case {cases} stats");
            });
            if (s[3] > 0) withBubble++;
            if (s[4] > 0) withComplex++;
            if (s[2] > 0) withSmall++;
            if (s[1] > 0) withTip++;
            if (s[0] > 0) withSuper++;
            cases++;
        }

        Assert.That(cases, Is.EqualTo(600));
        // the corpus exercises every visitor (guards against a corpus that silently stops covering a feature)
        Assert.That(withBubble, Is.GreaterThan(100));
        Assert.That(withComplex, Is.GreaterThan(10));
        Assert.That(withSmall, Is.GreaterThan(20));
        Assert.That(withTip, Is.GreaterThan(30));
        Assert.That(withSuper, Is.GreaterThan(3));
    }

    // ---- BubbleBranchWithinLimits: SGA gapLength / maxGapLength (cumulative) ----------------------------------------

    // kept ... interior with two separate 1-base deletions: alignment has 2 gap columns (each its own run).
    private const string Kept = "ACGTTGCAAGGCTTACCGATTGCAGGCATCCGGATTACGCATGCCTAGGATC";

    [Test]
    public void IndelLimit_SgaCumulativeGapLength_SumsAllGapColumns()
    {
        // delete bases at two distant positions: two single-base gaps => longest run 1, cumulative 2.
        string other = Kept.Remove(10, 1).Remove(30, 1);
        var cumulative = new StringGraphOptions { MinTipLength = 0, MaxBubbleIndelLength = 1, MaxBubbleDivergence = 1, MaxBubbleGapDivergence = 1 };
        Assert.That(BubbleBranchWithinLimits(Kept, other, cumulative), Is.False, "SGA: gapLength accumulates, 2 > --max-indel 1");
        Assert.That(BubbleBranchWithinLimits(Kept, other, cumulative with { MaxBubbleIndelLength = 2 }), Is.True);
        Assert.That(BubbleBranchWithinLimits(Kept, other, cumulative with { CumulativeIndelLength = false }), Is.True,
            "longest single indel = 1 <= 1");
    }

    [Test]
    public void IndelLimit_DegenerateEmptyInterior_NeverFailsTheIndelCheck_ButFailsDivergence()
    {
        var o = new StringGraphOptions { MinTipLength = 0, MaxBubbleIndelLength = 0 };
        Assert.That(BubbleBranchWithinLimits("", "ACGT", o), Is.False); // percentDiff = 1 > 0.05
        Assert.That(BubbleBranchWithinLimits("", "ACGT", o with { MaxBubbleDivergence = 1, MaxBubbleGapDivergence = 1 }), Is.True);
        Assert.That(BubbleBranchWithinLimits("", "", o), Is.True);
    }

    // ---- hand-built graphs ---------------------------------------------------------------------------------------------

    // Single-strand graph helper: node i has sequence seqs[i]; edge list as given.
    private static StringGraphCleanupResult Clean(string[] seqs, StringGraphEdge[] edges, StringGraphOptions? o = null, int[]? cov = null)
        => CleanStringGraph(seqs, edges, cov ?? Enumerable.Repeat(1, seqs.Length).ToArray(), false, o ?? new StringGraphOptions { MinTipLength = 0 });

    private static bool[] Removed(StringGraphCleanupResult r) => r.RemovedReads.ToArray();

    [Test]
    public void ComplexBubble_ThreeBranches_IsCollapsedToTheBestCoveredBranch()
    {
        // X -> {A1->A2, B1->B2, C1->C2} -> Y; the A branch has the highest coverage (SGSearch BFS converges on Y, 3 walks).
        // Overlap 10 of the 20-base reads; X, Y 20 bases. Branch interiors differ by one SNP each (divergence 1/column well < limit with 0.2).
        string x = "ACGTACGTTCAGGCTAAGCT";
        string a1 = "AAGCTGGATCCATTGCAGTC", a2 = "ATTGCAGTCGATTCAGGACT";
        string b1 = "AAGCTGGATCCATTGCAGTC".Replace("GGA", "GCA"), b2 = a2;
        string c1 = "AAGCTGGATCCATTGCAGTC".Replace("TTG", "TAG"), c2 = a2;
        string y = "TCAGGACTTACGCATGCCTA";
        var seqs = new[] { x, a1, a2, b1, b2, c1, c2, y };
        int[] ov = { 5, 5, 8 };
        StringGraphEdge E(int f, int t, int overlap) => new(f, t, seqs[t].Length - overlap, overlap);
        var edges = new[]
        {
            E(0, 1, 5), E(0, 3, 5), E(0, 5, 5), E(1, 2, 9), E(3, 4, 9), E(5, 6, 9), E(2, 7, 8), E(4, 7, 8), E(6, 7, 8),
        };
        var cov = new[] { 1, 5, 5, 1, 1, 1, 1, 1 };
        var o = new StringGraphOptions { MinTipLength = 0, MaxBubbleDivergence = 0.2, MaxBubbleGapDivergence = 0.2 };
        var r = Clean(seqs, edges, o, cov);
        Assert.That(r.Bubbles, Is.EqualTo(1));
        Assert.That(r.ComplexBubbles, Is.EqualTo(1));
        Assert.That(Removed(r), Is.EqualTo(new[] { false, false, false, true, true, true, true, false }));
        Assert.That(r.BubbleReads, Is.EqualTo(4));
        Assert.That(ov.Length, Is.EqualTo(3));
    }

    [Test]
    public void ComplexBubble_BranchesOfDifferentLength_ConvergeAtTheJoin()
    {
        // X -> P1 -> P2 -> Y and X -> Q1 -> Y (a longer and a shorter route): BFS convergence on Y, not a chain-only simple bubble search.
        string x = "ACGTACGTTCAGGCTAAGCT";
        string p1 = "AAGCTGGATCCATTGCAGTC", p2 = "ATTGCAGTCGATTCAGGACT";
        string q1 = "AAGCTGGATCCATTGCAGTCGATTCAGGACT"; // direct read spanning both
        string y = "TCAGGACTTACGCATGCCTA";
        var seqs = new[] { x, p1, p2, q1, y };
        StringGraphEdge E(int f, int t, int overlap) => new(f, t, seqs[t].Length - overlap, overlap);
        var edges = new[] { E(0, 1, 5), E(0, 3, 5), E(1, 2, 9), E(2, 4, 8), E(3, 4, 8) };
        var o = new StringGraphOptions { MinTipLength = 0, MaxBubbleDivergence = 0.5, MaxBubbleGapDivergence = 1.0, MaxBubbleIndelLength = 50 };
        var r = Clean(seqs, edges, o, new[] { 1, 3, 3, 1, 1 });
        Assert.That(r.Bubbles, Is.EqualTo(1));
        Assert.That(Removed(r), Is.EqualTo(new[] { false, false, false, true, false }));
    }

    [Test]
    public void ComplexBubble_MoreBranchesThanMaxWalks_IsNotCollapsed()
    {
        string x = "ACGTACGTTCAGGCTAAGCT", y = "TCAGGACTTACGCATGCCTA";
        var seqs = new List<string> { x };
        var edges = new List<StringGraphEdge>();
        for (int i = 0; i < 4; i++)
        {
            seqs.Add("AAGCTGGATCCA" + "ACGT"[i] + "TGCAGTCG");
            seqs.Add("TGCAGTCGATTCAGGACT");
        }

        seqs.Add(y);
        int yIdx = seqs.Count - 1;
        for (int i = 0; i < 4; i++)
        {
            int a = 1 + 2 * i, b = a + 1;
            edges.Add(new StringGraphEdge(0, a, seqs[a].Length - 5, 5));
            edges.Add(new StringGraphEdge(a, b, seqs[b].Length - 9, 9));
            edges.Add(new StringGraphEdge(b, yIdx, seqs[yIdx].Length - 8, 8));
        }

        var loose = new StringGraphOptions { MinTipLength = 0, MaxBubbleDivergence = 0.5, MaxBubbleGapDivergence = 1.0 };
        Assert.That(Clean(seqs.ToArray(), edges.ToArray(), loose).Bubbles, Is.EqualTo(1));
        Assert.That(Clean(seqs.ToArray(), edges.ToArray(), loose with { MaxBubbleWalks = 3 }).Bubbles, Is.EqualTo(0));
    }

    [Test]
    public void SmallRepeat_ShortestEdgeWithLongerCompetitorAtTheOtherEnd_IsRemovedOnlyAboveTheLength()
    {
        // X: edges X->Y (overlap 6), X->Z (overlap 20): shortest X->Y; Y has another edge W->Y... via twin: Y's other in-edge overlap 20.
        // single-strand: back edges of Y = in-edges: W->Y overlap(To side) 20 > X->Y 6.
        var seqs = Enumerable.Repeat(new string('A', 30), 4).ToArray(); // X=0 Y=1 Z=2 W=3
        var edges = new[]
        {
            new StringGraphEdge(0, 2, 10, 20), new StringGraphEdge(0, 1, 24, 6),
            new StringGraphEdge(3, 1, 10, 20),
        };
        // edge overlaps on From side: X->Z 20, X->Y 6, W->Y 20; To-side overlap = 30 - overhang.
        var off = Clean(seqs, edges, new StringGraphOptions { MinTipLength = 0, BubbleRounds = 0 });
        Assert.That(off.SmallRepeatEdges, Is.EqualTo(0));
        Assert.That(off.Edges, Has.Count.EqualTo(3));

        // xDiff = 20-6 = 14; yDiff = (W->Y To-side 20) - (X->Y To-side 6) = 14
        var on13 = Clean(seqs, edges, new StringGraphOptions { MinTipLength = 0, BubbleRounds = 0, SmallRepeatResolveLength = 13 });
        Assert.That(on13.SmallRepeatEdges, Is.EqualTo(1));
        Assert.That(on13.Edges.Select(e => (e.From, e.To)), Is.EquivalentTo(new[] { (0, 2), (3, 1) }));

        var on14 = Clean(seqs, edges, new StringGraphOptions { MinTipLength = 0, BubbleRounds = 0, SmallRepeatResolveLength = 14 });
        Assert.That(on14.SmallRepeatEdges, Is.EqualTo(0), "SGA requires the differences to be strictly greater than LEN");
    }

    [Test]
    public void EdgeCap_ReadsAboveTheLimitBecomeSuperRepeats_AndLoseAllEdges()
    {
        // hub read 0 with 6 neighbours, cap 3: edges are admitted while count <= 3 (so 4 edges), the 5th marks 0 and its neighbour as super.
        var seqs = Enumerable.Repeat(new string('C', 20), 7).ToArray();
        var edges = Enumerable.Range(1, 6).Select(i => new StringGraphEdge(0, i, 5, 15)).ToList();
        edges.Add(new StringGraphEdge(1, 2, 5, 15));
        var r = Clean(seqs, edges.ToArray(), new StringGraphOptions { MinTipLength = 0, MaxEdges = 3, BubbleRounds = 0 });
        Assert.That(r.SuperRepeatReads, Is.EqualTo(3)); // read 0 and the first two refused neighbours (5, 6)
        Assert.That(r.Edges.Any(e => e.From == 0 || e.To == 0 || e.From >= 5 || e.To >= 5), Is.False);
        var big = Clean(seqs, edges.ToArray(), new StringGraphOptions { MinTipLength = 0, BubbleRounds = 0 });
        Assert.That(big.SuperRepeatReads, Is.EqualTo(0));
        Assert.That(big.Edges, Has.Count.EqualTo(7));
    }

    [Test]
    public void CleanStringGraph_InvalidArguments_Throw()
    {
        var seqs = new[] { "ACGT", "CGTA" };
        Assert.Throws<ArgumentNullException>(() => CleanStringGraph(null!, new List<StringGraphEdge>(), new[] { 1 }, false));
        Assert.Throws<ArgumentException>(() => CleanStringGraph(seqs, new List<StringGraphEdge>(), new[] { 1, 1 }, true), "2 nodes = 1 read when double-stranded");
        Assert.Throws<ArgumentOutOfRangeException>(() => CleanStringGraph(seqs, new[] { new StringGraphEdge(0, 5, 1, 1) }, new[] { 1, 1 }, false));
    }

    [Test]
    public void AssembleStringGraph_NewOptions_AreValidated()
    {
        var reads = new[] { "ACGTACGTAC", "GTACGTACGG" };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(reads, null, true, false, null, new StringGraphOptions { MinTipLength = 0, MaxEdges = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(reads, null, true, false, null, new StringGraphOptions { MinTipLength = 0, MaxBubbleWalks = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleStringGraph(reads, null, true, false, null, new StringGraphOptions { MinTipLength = 0, MaxBubbleDistance = -1 }));
    }
}
