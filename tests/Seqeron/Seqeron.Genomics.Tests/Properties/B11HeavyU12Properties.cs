using System.Text;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier properties of the B11 F63 U12-vs-U2 typing model (U12DonorLogOdds, U12BranchLogOdds, U12SiteScore,
/// U12TypingThresholds, U12 typing in PredictIntrons). Every invariant follows from the model definition (a sum of
/// per-position log2 ratios; the branch score is a maximum of such sums; strict thresholds; the 2^b/(1+2^b) map) and
/// never from observed output. Inputs are seeded.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Annotation")]
public class B11HeavyU12Properties
{
    private const string Acgu = "ACGT";

    /// <summary>Intron-bearing sequence: 30 nt exon, planted U12-like intron (random donor/branch variants), 30 nt exon.</summary>
    internal static string PlantedIntron(Random r, string donorStart, string terminus, int mutations)
    {
        string donor = donorStart + "ATCCTTTTGA";
        string branch = "TTCCTTAAC";
        var d = donor.ToCharArray(); var b = branch.ToCharArray();
        for (int m = 0; m < mutations; m++)
        {
            if (r.Next(2) == 0) d[r.Next(2, d.Length)] = Acgu[r.Next(4)];
            else b[r.Next(b.Length)] = Acgu[r.Next(4)];
        }
        return B11HeavyData.Dna(r, 30, 30, "CAGT") + new string(d) + B11HeavyData.Dna(r, 10, 24, "GCT")
             + new string(b) + B11HeavyData.Dna(r, 10, 14, "GCT") + terminus + B11HeavyData.Dna(r, 30, 30, "CAGT");
    }

    // ── LLR additivity ────────────────────────────────────────────────────────────────────────────────────
    [Test, CancelAfter(60_000)]
    public void U12DonorLogOdds_IsAdditive_PerPositionDeltaIndependentOfContext()
    {
        var r = new Random(6301);
        for (int iter = 0; iter < 300; iter++)
        {
            string w1 = B11HeavyData.Dna(r, 12, 12), w2 = B11HeavyData.Dna(r, 12, 12);
            int k = r.Next(12);
            char x = Acgu[r.Next(4)], y = Acgu[r.Next(4)];
            double d1 = U12DonorLogOdds(With(w1, k, x)) - U12DonorLogOdds(With(w1, k, y));
            double d2 = U12DonorLogOdds(With(w2, k, x)) - U12DonorLogOdds(With(w2, k, y));
            Assert.That(d1, Is.EqualTo(d2).Within(1e-9), $"iter {iter}: effect of position {k} {y}->{x} must not depend on the other positions");
        }
    }

    [Test, CancelAfter(60_000)]
    public void U12BranchLogOdds_SingleCandidateWindow_IsAdditive_AndIgnoresTheTail()
    {
        // A 16-nt window has exactly one placement (d = 8): the motif is window[0..8]; window[9..15] is never read.
        var r = new Random(6302);
        for (int iter = 0; iter < 300; iter++)
        {
            string w1 = B11HeavyData.Dna(r, 16, 16), w2 = B11HeavyData.Dna(r, 16, 16);
            int k = r.Next(9);
            char x = Acgu[r.Next(4)], y = Acgu[r.Next(4)];
            double d1 = U12BranchLogOdds(With(w1, k, x)) - U12BranchLogOdds(With(w1, k, y));
            double d2 = U12BranchLogOdds(With(w2, k, x)) - U12BranchLogOdds(With(w2, k, y));
            Assert.That(d1, Is.EqualTo(d2).Within(1e-9), $"iter {iter}");
            string tailChanged = w1[..9] + B11HeavyData.Dna(r, 7, 7);
            Assert.That(U12BranchLogOdds(tailChanged), Is.EqualTo(U12BranchLogOdds(w1[..9] + "AAAAAAA")), "positions 9..15 are outside the motif");
        }
    }

    [Test, CancelAfter(60_000)]
    public void U12BranchLogOdds_IsMaxOverPlacements_AtLeastEverySingleWindow()
    {
        var r = new Random(6303);
        for (int iter = 0; iter < 150; iter++)
        {
            string w = B11HeavyData.Dna(r, 16, 40);
            double full = U12BranchLogOdds(w);
            // Each suffix cut to d positions upstream is a window with a subset of the placements -> never larger.
            for (int cut = 0; cut < w.Length - 16; cut += 3)
                Assert.That(U12BranchLogOdds(w[cut..]), Is.LessThanOrEqualTo(full + 1e-12), $"iter {iter} cut {cut}");
        }
    }

    [Test, CancelAfter(60_000)]
    public void Sites_ReportTheLogOddsAsSiteScore_AndIntronScoreIsTheirMean()
    {
        var r = new Random(6304);
        int seen = 0;
        for (int iter = 0; iter < 60; iter++)
        {
            string s = PlantedIntron(r, "AT", "AC", r.Next(0, 3));
            foreach (var d in FindDonorSites(s, 0.0, includeNonCanonical: true).Where(x => x.Type == SpliceSiteType.U12Donor))
            {
                Assert.That(d.Score, Is.EqualTo(U12SiteScore(U12DonorLogOdds(s.Substring(d.Position, 12)))).Within(1e-12));
                Assert.That(d.Confidence, Is.EqualTo(d.Score));
                seen++;
            }
            foreach (var a in FindAcceptorSites(s, 0.0, includeNonCanonical: true).Where(x => x.Type == SpliceSiteType.U12Acceptor))
            {
                Assert.That(a.Score, Is.EqualTo(U12SiteScore(U12BranchLogOdds(s[..(a.Position + 1)]))).Within(1e-12));
                seen++;
            }
        }
        Assert.That(seen, Is.GreaterThan(100), "non-vacuous");
    }

    // ── case / U-T invariance ─────────────────────────────────────────────────────────────────────────────
    [Test, CancelAfter(60_000)]
    public void LogOdds_AreInvariantUnderCase_AndUracilForThymine()
    {
        var r = new Random(6305);
        for (int iter = 0; iter < 300; iter++)
        {
            string d = B11HeavyData.Dna(r, 12, 12), b = B11HeavyData.Dna(r, 16, 45);
            Assert.That(U12DonorLogOdds(d.ToLowerInvariant()), Is.EqualTo(U12DonorLogOdds(d)));
            Assert.That(U12DonorLogOdds(B11HeavyData.ToRna(d)), Is.EqualTo(U12DonorLogOdds(d)));
            Assert.That(U12DonorLogOdds(B11HeavyData.MixCase(r, B11HeavyData.ToRna(d))), Is.EqualTo(U12DonorLogOdds(d)));
            Assert.That(U12BranchLogOdds(b.ToLowerInvariant()), Is.EqualTo(U12BranchLogOdds(b)));
            Assert.That(U12BranchLogOdds(B11HeavyData.ToRna(b)), Is.EqualTo(U12BranchLogOdds(b)));
            Assert.That(U12BranchLogOdds(B11HeavyData.MixCase(r, B11HeavyData.ToRna(b))), Is.EqualTo(U12BranchLogOdds(b)));
        }
    }

    // ── window-shift invariance of positions ─────────────────────────────────────────────────────────────
    [Test, CancelAfter(60_000)]
    public void U12Sites_ShiftWithThePrefix_WithIdenticalScores()
    {
        var r = new Random(6306);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = PlantedIntron(r, r.Next(2) == 0 ? "AT" : "GT", r.Next(2) == 0 ? "AC" : "AG", r.Next(0, 3));
            int k = r.Next(1, 50);
            string shifted = B11HeavyData.Dna(r, k, k, "ACGT") + s;
            var d0 = FindDonorSites(s, 0.0, true).Where(x => x.Type == SpliceSiteType.U12Donor).ToDictionary(x => x.Position + k, x => x.Score);
            var d1 = FindDonorSites(shifted, 0.0, true).Where(x => x.Type == SpliceSiteType.U12Donor && x.Position >= k).ToDictionary(x => x.Position, x => x.Score);
            Assert.That(d1, Is.EqualTo(d0), $"donors iter {iter}");
            // acceptors with a full 28-nt look-back in the original are unaffected by a longer prefix
            var a0 = FindAcceptorSites(s, 0.0, true).Where(x => x.Type == SpliceSiteType.U12Acceptor && x.Position >= 28).ToDictionary(x => x.Position + k, x => x.Score);
            var a1 = FindAcceptorSites(shifted, 0.0, true).Where(x => x.Type == SpliceSiteType.U12Acceptor && x.Position >= k + 28).ToDictionary(x => x.Position, x => x.Score);
            Assert.That(a1, Is.EqualTo(a0), $"acceptors iter {iter}");
            seen += d0.Count + a0.Count;
        }
        Assert.That(seen, Is.GreaterThan(100), "non-vacuous");
    }

    // ── U12SiteScore: monotone, bounded, symmetric ───────────────────────────────────────────────────────
    [Test]
    public void U12SiteScore_IsStrictlyIncreasingInBits_InZeroOne_AndAntisymmetric()
    {
        double prev = U12SiteScore(-30);
        for (double b = -29.5; b <= 30; b += 0.5)
        {
            double s = U12SiteScore(b);
            Assert.That(s, Is.GreaterThan(prev), $"b={b}");
            Assert.That(s, Is.InRange(0.0, 1.0).And.GreaterThan(0.0).And.LessThan(1.0));
            Assert.That(s + U12SiteScore(-b), Is.EqualTo(1.0).Within(1e-15), $"b={b}");
            prev = s;
        }
        // non-decreasing everywhere, including the saturated tails
        double last = 0;
        foreach (double b in new[] { double.NegativeInfinity, -2000, -100, -1, 0, 1, 100, 2000, double.PositiveInfinity })
        {
            Assert.That(U12SiteScore(b), Is.GreaterThanOrEqualTo(last));
            last = U12SiteScore(b);
        }
        Assert.That(U12SiteScore(0), Is.EqualTo(0.5));
    }

    [Test]
    public void FromSiteScore_IsTheInverseOfU12SiteScore()
    {
        for (double p = 0.001; p < 1; p += 0.0137)
        {
            var t = U12TypingThresholds.FromSiteScore(p);
            Assert.That(t.DonorBits, Is.EqualTo(t.BranchBits));
            Assert.That(U12SiteScore(t.DonorBits), Is.EqualTo(p).Within(1e-12), $"p={p}");
        }
    }

    // ── threshold boundary: equality is not U12 ──────────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void Threshold_Equality_IsNotU12_JustBelowIs()
    {
        var r = new Random(6307);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string term = r.Next(2) == 0 ? "AC" : "AG";
            string s = PlantedIntron(r, term == "AC" ? "AT" : "GT", term, r.Next(0, 2));
            int start = 30, end = s.Length - 31;
            double dBits = U12DonorLogOdds(s.Substring(start, 12));
            double bBits = U12BranchLogOdds(s[..(end + 1)]);
            IntronType? Type(U12TypingThresholds t) =>
                PredictIntrons(s, 30, 100000, 0.0, t).Where(i => i.Start == start && i.End == end).Select(i => (IntronType?)i.Type).SingleOrDefault();
            double eps = 1e-9;
            Assert.That(Type(new U12TypingThresholds(dBits - eps, bBits - eps)), Is.EqualTo(IntronType.U12), $"just below, iter {iter}");
            Assert.That(Type(new U12TypingThresholds(dBits, bBits - eps)), Is.Not.EqualTo(IntronType.U12), $"donor equal, iter {iter}");
            Assert.That(Type(new U12TypingThresholds(dBits - eps, bBits)), Is.Not.EqualTo(IntronType.U12), $"branch equal, iter {iter}");
            Assert.That(Type(new U12TypingThresholds(dBits + eps, bBits - eps)), Is.Not.EqualTo(IntronType.U12));
            seen++;
        }
        Assert.That(seen, Is.EqualTo(40));
    }

    // ── PredictIntrons: U12 introns satisfy the full decision rule ───────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void PredictIntrons_U12Introns_SatisfyDonorBranchAndTerminusRule_NoDuplicates()
    {
        var r = new Random(6308);
        var th = U12TypingThresholds.Default;
        int u12 = 0;
        for (int iter = 0; iter < 80; iter++)
        {
            var sb = new StringBuilder();
            int n = r.Next(1, 4);
            for (int j = 0; j < n; j++)
            {
                string term = r.Next(2) == 0 ? "AC" : "AG";
                sb.Append(PlantedIntron(r, term == "AC" ? "AT" : "GT", term, r.Next(0, 3)));
            }
            string s = sb.ToString();
            var introns = PredictIntrons(s, 30, 5000, 0.3).ToList();
            Assert.That(introns.Select(i => (i.Start, i.End)).Distinct().Count(), Is.EqualTo(introns.Count), "no duplicate (Start, End)");
            foreach (var i in introns.Where(x => x.Type == IntronType.U12))
            {
                u12++;
                string seq = i.Sequence.Replace('U', 'T');
                Assert.That(U12DonorLogOdds(seq[..12]), Is.GreaterThan(th.DonorBits));
                Assert.That(U12BranchLogOdds(seq), Is.GreaterThan(th.BranchBits));
                Assert.That(seq.StartsWith("AT") && seq.EndsWith("AC") || seq.StartsWith("GT") && seq.EndsWith("AG"), Is.True, "terminus rule");
                Assert.That(i.DonorSite.Type, Is.EqualTo(SpliceSiteType.U12Donor));
                Assert.That(i.AcceptorSite.Type, Is.EqualTo(SpliceSiteType.U12Acceptor));
                Assert.That(i.BranchPoint, Is.Null);
                Assert.That(i.Score, Is.EqualTo((i.DonorSite.Score + i.AcceptorSite.Score) / 2).Within(1e-12));
            }
        }
        Assert.That(u12, Is.GreaterThan(30), "non-vacuous: the planted consensus introns are typed U12");
    }

    [Test, CancelAfter(120_000)]
    public void PredictIntrons_RelaxedTerminusRule_OnlyAddsU12Calls()
    {
        var r = new Random(6309);
        int extra = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            // AU donor with an AG terminus: incompatible under the default rule
            string s = PlantedIntron(r, "AT", "AG", 0);
            var strict = PredictIntrons(s, 30, 5000, 0.3, U12TypingThresholds.Default).Where(i => i.Type == IntronType.U12 && i.Start == 30 && i.End == s.Length - 31).Select(i => (i.Start, i.End)).ToHashSet();
            var relaxed = PredictIntrons(s, 30, 5000, 0.3, U12TypingThresholds.Default with { RequireCompatibleTermini = false }).Where(i => i.Type == IntronType.U12 && i.Start == 30 && i.End == s.Length - 31).Select(i => (i.Start, i.End)).ToHashSet();
            Assert.That(strict.IsSubsetOf(relaxed));
            Assert.That(strict, Is.Empty, "the planted AU..AG intron (Start 30) is not a compatible U12 terminus pair");
            extra += relaxed.Count;
        }
        Assert.That(extra, Is.GreaterThan(0), "the relaxed rule accepts AU-AG");
    }

    // ── legacy u12MinSiteScore semantics ─────────────────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void LegacySiteScore_ZeroAcceptsAnySite_OneAcceptsNone_AndEqualsExplicitBits()
    {
        var r = new Random(6310);
        for (int iter = 0; iter < 30; iter++)
        {
            string s = PlantedIntron(r, r.Next(2) == 0 ? "AT" : "GT", r.Next(2) == 0 ? "AC" : "AG", r.Next(0, 4));
            var none = PredictIntrons(s, 30, 5000, 0.0, 1.0).ToList();
            Assert.That(none.Any(i => i.Type == IntronType.U12), Is.False, "1 = no U12 call");
            Assert.That(none, Is.EqualTo(PredictIntrons(s, 30, 5000, 0.0, new U12TypingThresholds(double.PositiveInfinity, double.PositiveInfinity)).ToList()));

            var any = PredictIntrons(s, 30, 5000, 0.0, 0.0).ToList();
            // every compatible AU..AC / GU..AG pair passes -inf thresholds and takes precedence over U2 for the same Start/End
            Assert.That(any.Any(i => i.Type == IntronType.U2), Is.False, "0 = any site: GT..AG is typed U12 by precedence");
            foreach (var i in any)
            {
                string t = i.Sequence.Replace('U', 'T');
                if (t.StartsWith("AT") && t.EndsWith("AC") || t.StartsWith("GT") && t.EndsWith("AG"))
                    Assert.That(i.Type, Is.EqualTo(IntronType.U12));
            }

            double p = 0.2 + 0.6 * r.NextDouble(), bits = Math.Log2(p / (1 - p));
            Assert.That(PredictIntrons(s, 30, 5000, 0.0, p).ToList(),
                Is.EqualTo(PredictIntrons(s, 30, 5000, 0.0, new U12TypingThresholds(bits, bits)).ToList()));
        }
    }

    [Test]
    public void Resolve_ComposesOverridesOverDefaultOrLegacy()
    {
        Assert.Multiple(() =>
        {
            Assert.That(U12TypingThresholds.Resolve(), Is.EqualTo(U12TypingThresholds.Default));
            Assert.That(U12TypingThresholds.Resolve(0.75), Is.EqualTo(U12TypingThresholds.FromSiteScore(0.75)));
            var t = U12TypingThresholds.Resolve(0.75, donorBits: 3, requireCompatibleTermini: false);
            Assert.That(t.DonorBits, Is.EqualTo(3));
            Assert.That(t.BranchBits, Is.EqualTo(U12TypingThresholds.FromSiteScore(0.75).BranchBits));
            Assert.That(t.RequireCompatibleTermini, Is.False);
            Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.Resolve(donorBits: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.Resolve(branchBits: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.Resolve(minSiteScore: double.NaN));
        });
    }

    private static string With(string w, int k, char c) { var a = w.ToCharArray(); a[k] = c; return new string(a); }
}
