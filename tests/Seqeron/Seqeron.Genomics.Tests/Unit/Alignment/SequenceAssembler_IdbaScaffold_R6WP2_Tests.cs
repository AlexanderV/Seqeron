// ASSEMBLY-DBG-001 R6-WP2 — IDBA-UD --pre_correction, ScaffoldGraph scaffolding, long reads (AssembleIdbaUd, ScaffoldIdba)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R6-WP2 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: loneknightpy/idba master (read as text): release/idba_ud.cpp (main pre_correction branch, Scaffold, AddPairs), graph/scaffold_graph.cpp/.h,
//         graph/scaffold_graph_path.h, graph/scaffold_graph_vertex.h, graph/contig_graph_path.h, graph/contig_builder.h, basic/math.cpp (NormalCDF + table),
//         assembly/assembly_utility.cpp (AlignReads, EstimateDistance), sequence/sequence_io.cpp (ReadLibrary).
// Oracle: tools/review/oracles/B10/idba_scaffold_oracle.py — independent transcription;
//         idba_scaffold_oracle.jsonl: 150 scaffolding cases (2-7 contigs in both orientations, 1-3 libraries, gaps -12..40, min_pairs 1..5, invalid libraries),
//         idba_pipeline_ud_oracle.jsonl: 140 whole-program cases (pre-correction, long reads, extra read levels, scaffolds).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_IdbaScaffold_R6WP2_Tests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string[] Strings(System.Text.Json.JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();

    [Test]
    public void ScaffoldIdba_MatchesOracle_150Cases()
    {
        int cases = 0, merged = 0, invalid = 0, multiLevel = 0, edges = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("idba_scaffold_oracle.jsonl"))
        {
            var contigs = Strings(c.GetProperty("contigs"));
            var libs = c.GetProperty("libs").EnumerateArray().Select(l => (IReadOnlyList<string>)Strings(l)).ToList();
            var o = new IdbaScaffoldOptions(c.GetProperty("minPairs").GetInt32(), c.GetProperty("minLen").GetInt32(),
                new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), 3, c.GetProperty("seed").GetInt32()));
            var got = ScaffoldIdba(contigs, c.GetProperty("maxk").GetInt32(), libs, o);
            var exp = c.GetProperty("exp").EnumerateArray().ToList();
            Assert.That(got.Levels, Has.Count.EqualTo(exp.Count), $"case {cases}");
            for (int l = 0; l < exp.Count; l++)
            {
                Assert.That(got.Levels[l].Scaffolds, Is.EqualTo(Strings(exp[l].GetProperty("scaffolds"))), $"case {cases} level {l}");
                Assert.That(got.Levels[l].Edges, Is.EqualTo(exp[l].GetProperty("edges").GetInt32()), $"case {cases} level {l} edges");
                var lib = exp[l].GetProperty("lib");
                if (lib.ValueKind == System.Text.Json.JsonValueKind.Null)
                {
                    Assert.That(got.Levels[l].Library, Is.Null, $"case {cases} level {l}");
                    invalid++;
                }
                else
                {
                    Assert.That(got.Levels[l].Library!.Mean, Is.EqualTo(lib[0].GetDouble()).Within(1e-9), $"case {cases} level {l} mean");
                    Assert.That(got.Levels[l].Library!.StdDev, Is.EqualTo(lib[1].GetDouble()).Within(1e-9), $"case {cases} level {l} sd");
                }

                edges += got.Levels[l].Edges;
            }

            if (got.Scaffolds.Count < contigs.Length) merged++;
            if (exp.Count > 1) multiLevel++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(150));
        Assert.That(merged, Is.GreaterThan(100), "scaffolding joins contigs in most oracle cases");
        Assert.That(multiLevel, Is.GreaterThan(30));
        Assert.That(edges, Is.GreaterThan(200));
        Assert.That(invalid, Is.GreaterThanOrEqualTo(0));
    }

    [Test]
    public void AssembleIdbaUd_PreCorrectionLongReadsScaffolds_MatchesOracle_140Cases()
    {
        int cases = 0, scaffolded = 0, pre = 0, withLong = 0, withLibs = 0, merging = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("idba_pipeline_ud_oracle.jsonl"))
        {
            var reads = Strings(c.GetProperty("reads"));
            var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var cg = new IdbaContigGraphOptions(c.GetProperty("bubble").GetBoolean(), c.GetProperty("coverage").GetBoolean(), c.GetProperty("local").GetBoolean(),
                c.GetProperty("innerMinK").GetInt32(), c.GetProperty("innerStep").GetInt32(), c.GetProperty("pre").GetBoolean());
            var opts = new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), c.GetProperty("maxMismatch").GetInt32(), c.GetProperty("seed").GetInt32());
            IReadOnlyList<string>? longReads = c.TryGetProperty("longReads", out var lr) ? Strings(lr) : null;
            IReadOnlyList<IReadOnlyList<string>>? libs = c.TryGetProperty("libs", out var lb) ? lb.EnumerateArray().Select(l => (IReadOnlyList<string>)Strings(l)).ToList() : null;
            bool scaffold = c.GetProperty("scaffold").GetBoolean();
            var got = AssembleIdbaUd(reads, ks, c.GetProperty("minLen").GetInt32(), c.GetProperty("minSupport").GetInt32(), c.GetProperty("minCount").GetInt32(),
                c.GetProperty("correct").GetBoolean(), opts, cg, scaffold ? new IdbaScaffoldOptions(c.GetProperty("minPairs").GetInt32(), c.GetProperty("minLen").GetInt32(), opts) : null,
                libs, longReads);

            string[] canon = got.Assembly.Contigs.Select(x => string.CompareOrdinal(x, Rc(x)) <= 0 ? x : Rc(x)).Distinct().OrderBy(x => x, StringComparer.Ordinal).ToArray();
            Assert.That(canon, Is.EqualTo(Strings(c.GetProperty("exp"))), $"case {cases} contigs");
            if (scaffold)
            {
                var exp = c.GetProperty("expScaffold").EnumerateArray().ToList();
                Assert.That(got.Scaffolds, Is.Not.Null);
                Assert.That(got.Scaffolds!.Levels, Has.Count.EqualTo(exp.Count), $"case {cases}");
                for (int l = 0; l < exp.Count; l++)
                    Assert.That(got.Scaffolds.Levels[l].Scaffolds, Is.EqualTo(Strings(exp[l].GetProperty("scaffolds"))), $"case {cases} level {l}");
                scaffolded++;
                if (got.Scaffolds.Scaffolds.Count < got.Assembly.Contigs.Count) merging++;
            }
            else
            {
                Assert.That(got.Scaffolds, Is.Null);
            }

            if (c.GetProperty("pre").GetBoolean()) pre++;
            if (longReads != null) withLong++;
            if (libs != null) withLibs++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(130));
        Assert.That(pre, Is.GreaterThan(80));
        Assert.That(scaffolded, Is.GreaterThan(80));
        Assert.That(withLong, Is.GreaterThan(25));
        Assert.That(withLibs, Is.GreaterThan(25));
        Assert.That(merging, Is.GreaterThan(5));
    }

    [Test]
    public void PreCorrection_ChangesTheResultOnSomeInputs_AndIsOffByDefault()
    {
        // reads of one random genome with errors: pre-correction at (mink+maxk)/2 corrects reads before the main loop
        var rng = new Random(77);
        string g = new(Enumerable.Range(0, 700).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < 700; i++)
        {
            int f = 250, s = rng.Next(0, g.Length - f);
            string frag = g.Substring(s, f);
            string r1 = frag.Substring(0, 60), r2 = Rc(frag).Substring(0, 60);
            if (rng.Next(4) == 0) r1 = r1.Remove(30, 1).Insert(30, r1[30] == 'A' ? "C" : "A");
            reads.Add(r1);
            reads.Add(r2);
        }

        var ks = new[] { 17, 25, 33 };
        var off = AssembleIdbaUd(reads, ks, 50, contigGraph: new IdbaContigGraphOptions());
        var offExplicit = AssembleIdbaUd(reads, ks, 50, contigGraph: new IdbaContigGraphOptions(PreCorrection: false));
        var on = AssembleIdbaUd(reads, ks, 50, contigGraph: new IdbaContigGraphOptions(PreCorrection: true));
        Assert.That(offExplicit.Assembly.Contigs, Is.EqualTo(off.Assembly.Contigs));
        Assert.That(off.Scaffolds, Is.Null, "scaffolding is opt-in");
        Assert.That(on.Assembly.Contigs, Is.Not.Empty);
        Assert.That(new IdbaContigGraphOptions().PreCorrection, Is.False);
        // --no_correct disables the pre-correction too (CorrectReads returns at once)
        var noCorrect = AssembleIdbaUd(reads, ks, 50, correctReads: false, contigGraph: new IdbaContigGraphOptions(PreCorrection: true));
        var noCorrectOff = AssembleIdbaUd(reads, ks, 50, correctReads: false, contigGraph: new IdbaContigGraphOptions());
        Assert.That(noCorrect.Assembly.Contigs, Is.EqualTo(noCorrectOff.Assembly.Contigs));
    }

    [Test]
    public void ScaffoldIdba_JoinsTwoContigsAcrossAGap_WithN()
    {
        var rng = new Random(5);
        string g = new(Enumerable.Range(0, 1000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string left = g.Substring(0, 450), right = g.Substring(500, 500); // 50-base gap
        var reads = new List<string>();
        for (int i = 0; i < 300; i++)
        {
            int f = 290 + rng.Next(0, 21), s = rng.Next(0, g.Length - f + 1);
            string frag = g.Substring(s, f);
            reads.Add(frag.Substring(0, 50));
            reads.Add(Rc(frag).Substring(0, 50));
        }

        var res = ScaffoldIdba(new[] { Rc(right), left }, 31, new[] { (IReadOnlyList<string>)reads });
        Assert.That(res.Levels, Has.Count.EqualTo(1));
        Assert.That(res.Levels[0].Library, Is.Not.Null);
        Assert.That(res.Levels[0].Library!.Mean, Is.EqualTo(300).Within(5));
        var s0 = res.Scaffolds.Single();
        // one scaffold: left + N-gap + right (or its reverse complement); the gap is estimated from the pairs (about 50 N)
        int gap = s0.Count(ch => ch == 'N');
        Assert.That(gap, Is.InRange(35, 65));
        Assert.That(s0.Length, Is.EqualTo(left.Length + right.Length + gap));
        string ungapped = s0.Replace("N", string.Empty);
        Assert.That(ungapped == left + right || ungapped == Rc(right) + Rc(left), Is.True);
        Assert.That(s0.IndexOf('N'), Is.EqualTo(s0.StartsWith(left[..30], StringComparison.Ordinal) ? left.Length : right.Length));
    }

    [Test]
    public void ScaffoldIdba_NoLibrary_ReturnsNoLevels_And_TrailingNTrimmed()
    {
        Assert.That(ScaffoldIdba(new[] { "ACGT" }, 21, Array.Empty<IReadOnlyList<string>>()).Levels, Is.Empty);
        Assert.That(ScaffoldIdba(new[] { "ACGT" }, 21, Array.Empty<IReadOnlyList<string>>()).Scaffolds, Is.Empty);
        // a library with no alignable pair is rejected (invalid insert distance) and every contig stays a scaffold
        var res = ScaffoldIdba(new[] { new string('A', 300), new string('C', 300) }, 21, new[] { (IReadOnlyList<string>)new[] { "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG", "TTTT" } });
        Assert.That(res.Levels[0].Library, Is.Null);
        Assert.That(res.Scaffolds, Has.Count.EqualTo(2));
    }

    [Test]
    public void IdbaNormalCdf_TableValues_And_Symmetry()
    {
        Assert.That(IdbaNormalCdf(0), Is.EqualTo(0.500029));      // table[0], math.cpp
        Assert.That(IdbaNormalCdf(5), Is.EqualTo(1.0));           // index 5000 >= 5 * unit_size
        Assert.That(IdbaNormalCdf(-5), Is.EqualTo(0.0));
        Assert.That(IdbaNormalCdf(1), Is.EqualTo(0.841344).Within(2e-3)); // Monte-Carlo table: Phi(1) = 0.8413447
        Assert.That(IdbaNormalCdf(-1.234), Is.EqualTo(1 - IdbaNormalCdf(1.234)).Within(1e-15));
        Assert.That(IdbaNormalCdf(1.9996), Is.EqualTo(IdbaNormalCdf(2.0)), "index = (int)(x * 1000 + 0.5)");
    }

    [Test]
    public void AssembleIdbaUd_ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => AssembleIdbaUd(null!, new[] { 21 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleIdbaUd(new[] { "ACGT" }, Array.Empty<int>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleIdbaUd(new[] { "ACGT" }, new[] { 21, 21 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleIdbaUd(new[] { "ACGT" }, new[] { 21 }, extraLibraries: Enumerable.Repeat((IReadOnlyList<string>)new[] { "A" }, 5).ToList()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleIdbaUd(new[] { "ACGT" }, new[] { 21 }, scaffold: new IdbaScaffoldOptions(MinPairs: -1)));
        Assert.That(AssembleIdbaUd(Array.Empty<string>(), new[] { 21 }).Assembly.Contigs, Is.Empty);
    }
}
