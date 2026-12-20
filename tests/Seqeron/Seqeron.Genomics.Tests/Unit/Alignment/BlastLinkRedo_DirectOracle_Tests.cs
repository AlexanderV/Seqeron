using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R13, A22-10): direct oracle tests of <see cref="BlastSumStatistics.LinkUnevenGap"/> and
/// <see cref="BlastCompositionRedo.RedoOneMatch"/>. Reference values come from independent python restatements of the NCBI C text
/// (<c>tools/review/oracles/B10/link_uneven_oracle.py</c>: link_hsps.c; <c>redo_one_match_oracle.py</c>: redo_alignment.c, blast_kappa.c,
/// blast_gapalign.c with the installed segmasker and the Sinkhorn composition matrices of cbs_matrix_oracle.py).
/// </summary>
[TestFixture]
public class BlastLinkRedo_DirectOracle_Tests
{
    private static void AssertRel(double actual, double expected, double rel, string what)
    {
        double tol = Math.Max(Math.Abs(expected) * rel, 1e-300);
        Assert.That(actual, Is.EqualTo(expected).Within(tol), what);
    }

    [Test]
    public void LinkUnevenGap_EqualsTheLinkHspsTranscription_OnPlantedAndRandomHspSets()
    {
        int cases = 0, linked = 0, hsps = 0;
        var sizes = new HashSet<int>();
        foreach (var row in OracleData.ReadRows("link_uneven_oracle.jsonl"))
        {
            var input = row.GetProperty("hsps").EnumerateArray().Select(h =>
            {
                var a = h.EnumerateArray().ToArray();
                return new BlastSumStatistics.LinkableHsp(a[0].GetInt32(), a[1].GetInt32(), a[2].GetInt32(), a[3].GetInt32(), a[4].GetInt32(),
                    a[5].GetInt32(), a[6].GetDouble());
            }).ToList();
            var expected = row.GetProperty("expected").EnumerateArray().Select(e => (E: e[0].GetDouble(), N: e[1].GetInt32())).ToList();
            var got = BlastSumStatistics.LinkUnevenGap(input, row.GetProperty("lambda_").GetDouble(), row.GetProperty("logK").GetDouble(),
                row.GetProperty("queryLength").GetInt32(), row.GetProperty("subjectLength").GetInt32(), row.GetProperty("lengthAdjustment").GetInt32(),
                row.GetProperty("searchSpaceEff").GetInt64());
            string id = $"case {row.GetProperty("id").GetInt32()}";
            Assert.That(got, Has.Length.EqualTo(expected.Count), id);
            for (int i = 0; i < got.Length; i++)
            {
                Assert.That(got[i].Count, Is.EqualTo(expected[i].N), $"{id} hsp {i} set size");
                AssertRel(got[i].EValue, expected[i].E, 1e-6, $"{id} hsp {i} E-value");
                if (got[i].Count > 1) { linked++; sizes.Add(got[i].Count); }
            }
            cases++; hsps += got.Length;
        }
        Assert.That(cases, Is.EqualTo(150));
        Assert.That(linked, Is.GreaterThan(500), "the corpus must exercise linked sets");
        Assert.That(sizes, Does.Contain(2).And.Contain(3).And.Contain(4), "sets of several sizes");
        Assert.That(hsps, Is.GreaterThan(1000));
    }

    [Test]
    public void LinkUnevenGap_SingleOrNoHsp_KeepsTheIndividualEValue()
    {
        Assert.That(BlastSumStatistics.LinkUnevenGap([], 0.267, Math.Log(0.041), 100, 3000, 10, 1_000_000), Is.Empty);
        var one = new[] { new BlastSumStatistics.LinkableHsp(0, 30, 5, 35, 60, 1, 0.0123) };
        var r = BlastSumStatistics.LinkUnevenGap(one, 0.267, Math.Log(0.041), 100, 3000, 10, 1_000_000);
        Assert.That(r, Has.Length.EqualTo(1));
        Assert.That(r[0].EValue, Is.EqualTo(0.0123));
        Assert.That(r[0].Count, Is.EqualTo(1));
    }

    private sealed record Expected(int Frame, int QS, int QE, int SS, int SE, int Score, int Rule, (byte Op, int Count)[] Script);

    [Test]
    public void RedoOneMatch_EqualsTheRedoAlignmentTranscription_WindowsContainmentDistinctEndsNearIdenticalSeg()
    {
        int cases = 0, aligned = 0, multi = 0, gapped = 0;
        var modes = new HashSet<int>();
        var rules = new HashSet<int>();
        foreach (var row in OracleData.ReadRows("redo_one_match_oracle.jsonl"))
        {
            string id = $"case {row.GetProperty("id").GetInt32()}";
            string query = row.GetProperty("query").GetString()!;
            var frames = row.GetProperty("frames").EnumerateObject().ToDictionary(p => int.Parse(p.Name), p => p.Value.GetString()!);
            var prelim = row.GetProperty("prelim").EnumerateArray().Select(h =>
            {
                var a = h.EnumerateArray().Select(x => x.GetInt32()).ToArray();
                return new BlastProteinExtension.Hsp { QStart = a[0], QEnd = a[1], SStart = a[2], SEnd = a[3], Score = a[4], Frame = a[5], QSeed = a[6], SSeed = a[7] };
            }).ToList();
            int mode = row.GetProperty("mode").GetInt32();
            var settings = new BlastCompositionRedo.Settings((BlastCompositionAdjustment.Mode)mode, row.GetProperty("gappedLambda").GetDouble(),
                row.GetProperty("cutoffScoreMin").GetInt32(), row.GetProperty("sumStats").GetBoolean());
            var expected = row.GetProperty("expected").EnumerateArray().Select(e => new Expected(
                e.GetProperty("frame").GetInt32(), e.GetProperty("qs").GetInt32(), e.GetProperty("qe").GetInt32(), e.GetProperty("ss").GetInt32(),
                e.GetProperty("se").GetInt32(), e.GetProperty("score").GetInt32(), e.GetProperty("rule").GetInt32(),
                [.. e.GetProperty("script").EnumerateArray().Select(s => ((byte)s[0].GetInt32(), s[1].GetInt32()))])).ToList();

            var got = BlastCompositionRedo.RedoOneMatch(query, prelim, frames, settings);
            Assert.That(got, Has.Count.EqualTo(expected.Count), id + " number of alignments");
            for (int i = 0; i < got.Count; i++)
            {
                var g = got[i]; var e = expected[i];
                string at = $"{id} alignment {i}";
                Assert.That(g.Frame, Is.EqualTo(e.Frame), at + " frame");
                Assert.That((g.Hsp.QStart, g.Hsp.QEnd, g.Hsp.SStart, g.Hsp.SEnd), Is.EqualTo((e.QS, e.QE, e.SS, e.SE)), at + " coordinates");
                Assert.That(g.ScaledScore, Is.EqualTo(e.Score), at + " scaled score");
                Assert.That((int)g.Rule, Is.EqualTo(e.Rule), at + " matrix adjust rule");
                Assert.That(g.Hsp.Script!.Select(s => (s.Op, s.Count)).ToArray(), Is.EqualTo(e.Script), at + " edit script");
                if (e.Script.Length > 1) gapped++;
                rules.Add(e.Rule);
            }
            modes.Add(mode);
            aligned += got.Count; if (got.Count > 1) multi++;
            cases++;
        }
        Assert.That(cases, Is.EqualTo(120));
        Assert.That(aligned, Is.GreaterThan(300));
        Assert.That(multi, Is.GreaterThan(50), "windows with several alignments (containment / distinct ends)");
        Assert.That(gapped, Is.GreaterThan(20), "alignments with gaps");
        Assert.That(modes, Is.EquivalentTo(new[] { 1, 2, 3 }));
        Assert.That(rules, Is.EquivalentTo(new[] { 0, 4 }));
    }

    [Test]
    public void RedoOneMatch_NoPreliminaryHsps_ReturnsNothing()
    {
        var settings = new BlastCompositionRedo.Settings(BlastCompositionAdjustment.Mode.Conditional, 0.267, 30, true);
        Assert.That(BlastCompositionRedo.RedoOneMatch("MKVLAAGIVGLLLAQP", [], new Dictionary<int, string>(), settings), Is.Empty);
    }
}

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R13, A22-10): raw score to E-value table of linked HSP sets measured with the installed NCBI BLAST+ tblastn 2.12.0
/// (<c>tools/review/oracles/B10/tblastn_gapsume_real_oracle.py</c>, XML output, 6 significant digits). A gapped <c>-sum_stats true</c> search links with
/// <c>BLAST_UnevenGapSumE</c> (gap decay rate 0.1); an <c>-ungapped</c> search (max intron length 0) links with the better of
/// <c>BLAST_SmallGapSumE</c> / gap_prob and <c>BLAST_LargeGapSumE</c> / (1 - gap_prob), gap_prob = gap decay rate = 0.5 (blast_parameters.h, link_hsps.c).
/// </summary>
[TestFixture]
public class BlastGapSumE_RealTblastn_Tests
{
    private const double Tolerance = 2e-5; // the XML prints 6 significant digits

    private static double Divisor(double rate, int num) => BlastSumStatistics.GapDecayDivisor(rate, num);

    [Test]
    public void LinkedSetEValues_OfTheInstalledTblastn_EqualTheSumStatisticsFunctions()
    {
        const int window = BlastSumStatistics.OverlapSize + BlastSumStatistics.GapSize + 1;
        int uneven = 0, small = 0, large = 0, rows = 0;
        var sizes = new HashSet<int>();
        foreach (var row in OracleData.ReadRows("tblastn_gapsume_real_oracle.jsonl"))
        {
            rows++;
            bool gapped = row.GetProperty("mode").GetString() == "gapped";
            double lambda = row.GetProperty("lambda_").GetDouble();
            double logK = Math.Log(row.GetProperty("kappa").GetDouble());
            int ladj = row.GetProperty("lengthAdjustment").GetInt32();
            int qEff = Math.Max(row.GetProperty("queryLength").GetInt32() - ladj, 1);
            long space = (long)row.GetProperty("effSpace").GetDouble();
            foreach (var hit in row.GetProperty("hits").EnumerateArray())
            {
                int hitLen = hit.GetProperty("len").GetInt32();
                var groups = hit.GetProperty("hsps").EnumerateArray()
                    .GroupBy(h => h.GetProperty("evalue").GetDouble())
                    .Select(g => (E: g.Key, Scores: g.Select(h => h.GetProperty("score").GetInt32()).ToArray()))
                    .Where(g => g.E > 0 && g.Scores.Length >= 2 && g.Scores.Distinct().Count() > 1); // E = 0: the XML underflow; equal scores share an individual E-value
                foreach (var (e, scores) in groups)
                {
                    int num = scores.Length;
                    double xsum = scores.Sum(s => lambda * s - logK);
                    var matches = new List<string>();
                    if (gapped)
                    {
                        // BLAST_LinkHsps receives the translated frame length of the last traceback HSP (stat_length), divided by 3 once more
                        foreach (int frame in new[] { 1, 2, 3 })
                        {
                            int sEff = Math.Max(((hitLen - (frame - 1)) / 3) / 3 - ladj, 1);
                            double v = BlastSumStatistics.UnevenGapSumE(window, window, num, xsum, qEff, sEff, space,
                                Divisor(BlastSumStatistics.GapDecayRateGapped, num));
                            if (Math.Abs(v - e) <= Tolerance * e) { matches.Add("uneven"); break; }
                        }
                    }
                    else
                    {
                        int sEff = Math.Max(hitLen / 3 - ladj / 3, 1);
                        double decay = Divisor(0.5, num);
                        double s = BlastSumStatistics.SmallGapSumE(window, num, xsum, qEff, sEff, space, decay) / 0.5;
                        double l = BlastSumStatistics.LargeGapSumE(num, xsum, qEff, sEff, space, decay) / 0.5;
                        if (Math.Abs(s - e) <= Tolerance * e) matches.Add("small");
                        if (Math.Abs(l - e) <= Tolerance * e) matches.Add("large");
                    }
                    Assert.That(matches, Is.Not.Empty, $"row {row.GetProperty("id").GetInt32()} {row.GetProperty("mode").GetString()} scores [{string.Join(",", scores)}] E={e}");
                    sizes.Add(num);
                    if (matches.Contains("uneven")) uneven++;
                    if (matches.Contains("small")) small++;
                    if (matches.Contains("large")) large++;
                }
            }
        }
        Assert.That(rows, Is.EqualTo(100));
        Assert.That(uneven, Is.GreaterThanOrEqualTo(8), "UnevenGapSumE sets");
        Assert.That(small, Is.GreaterThanOrEqualTo(10), "SmallGapSumE sets");
        Assert.That(large, Is.GreaterThanOrEqualTo(20), "LargeGapSumE sets");
        Assert.That(sizes, Does.Contain(2).And.Contain(3).And.Contain(4));
    }
}
