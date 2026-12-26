using Seqeron.Genomics.Phylogenetics;
using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier property tests for the behaviour introduced by batch B13 (rounds 2-4). Every invariant is derived from the
/// cited definition (paper / reference script), not from observed output.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Annotation")]
public class B13HeavyProperties
{
    private static Arbitrary<string> SeqArb(int min, int max, string alphabet = "ACGU") =>
        (from len in Gen.Choose(min, max)
         from ch in Gen.Elements(alphabet.ToCharArray()).ArrayOf(len)
         select new string(ch)).ToArbitrary();

    private static Dictionary<(char, char), int> Dinucleotides(string s)
    {
        var d = new Dictionary<(char, char), int>();
        for (int i = 0; i + 1 < s.Length; i++) d[(s[i], s[i + 1])] = d.GetValueOrDefault((s[i], s[i + 1])) + 1;
        return d;
    }

    private static MiRna Let7 => CreateMiRna("let-7a", B13HeavyData.Let7a);

    // ── ClassifyPreMiRnaMiPred (Jiang 2007) ────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void MiPred_VotesInRange_DecisionRule_SeedDeterministic()
    {
        string[] inputs = { B13HeavyData.PreMir21, "GGGGGGGGGGGGGGGGAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCCCCCCCCCCCCC", "ACGUACGUACGUACGUACGUACGUACGU", "" };
        foreach (string s in inputs)
        {
            var a = ClassifyPreMiRnaMiPred(s, new Random(7), shuffleCount: 12);
            var b = ClassifyPreMiRnaMiPred(s, new Random(7), shuffleCount: 12);
            if (a is null) { Assert.That(b, Is.Null); continue; }
            var x = a.Value;
            Assert.That(x.RealVotes, Is.InRange(0, 1000));
            Assert.That(x.TreeCount, Is.EqualTo(1000));
            Assert.That(x.IsPreMiRna, Is.EqualTo(x.Check.IsHairpinLike && x.RealVotes > x.TreeCount / 2.0), "class P probability > 0.5");
            if (x.RealProbability is double p) Assert.That(p, Is.EqualTo(x.RealVotes / 1000.0).Within(1e-12));
            Assert.That(x.PValue is null || (x.PValue > 0 && x.PValue <= 1));
            Assert.That(b!.Value, Is.EqualTo(x).Using<MiPredResult>((u, v) => u.Sequence == v.Sequence && u.DotBracket == v.DotBracket
                && u.FreeEnergy == v.FreeEnergy && u.RealVotes == v.RealVotes && u.PValue == v.PValue && u.IsPreMiRna == v.IsPreMiRna),
                "fixed Random seed ⇒ identical result");
        }
    }

    [Test, CancelAfter(120_000)]
    public void MiPred_RealPreMiRna_IsHairpinLike_FeaturesWellDefined()
    {
        var m = ClassifyPreMiRnaMiPred(B13HeavyData.PreMir21, new Random(3), shuffleCount: 20)!.Value;
        Assert.That(m.Check.IsHairpinLike, Is.True, "package pre-judgement: MFE ≤ −15, ≥ 18 pairs, no multiloop, 51..137 nt");
        Assert.That(m.Features!.Length, Is.EqualTo(MiPredFeatureCount));
        Assert.That(m.Features.Take(32).Sum(), Is.LessThanOrEqualTo(1.0 + 1e-12), "triplet frequencies are counts / length (positions 2..n−1 only)");
        Assert.That(m.Features[32], Is.EqualTo(m.FreeEnergy).Within(1e-12), "V33 = MFE");
        Assert.That(m.Features[33], Is.EqualTo(m.PValue!.Value).Within(1e-12), "V34 = shuffle p-value");
        Assert.That(m.FreeEnergy, Is.LessThanOrEqualTo(-15.0));
    }

    // ── ClassifyPreMiRnaTripletSvm / ComputeTripletFeatures (Xue 2005) ─────────────────────
    [Test, CancelAfter(120_000)]
    public void TripletSvm_FeaturesSumToOne_Deterministic_DecisionRule()
    {
        // Package step 3: counts normalised by their total ⇒ the 32 frequencies sum to 1.
        var a = ClassifyPreMiRnaTripletSvm(B13HeavyData.PreMir21, minBasePairs: 10);
        var b = ClassifyPreMiRnaTripletSvm(B13HeavyData.PreMir21, minBasePairs: 10);
        Assert.That(a, Is.Not.Empty);
        Assert.That(b.Select(r => (r.Start, r.End, r.DecisionValue)), Is.EqualTo(a.Select(r => (r.Start, r.End, r.DecisionValue))));
        foreach (var r in a)
        {
            Assert.That(r.Features.Sum(), Is.EqualTo(1.0).Within(1e-9));
            Assert.That(r.IsPreMiRna, Is.EqualTo(r.DecisionValue > 0));
            Assert.That(TripletSvmDecisionValue(r.Features), Is.EqualTo(r.DecisionValue).Within(1e-12));
            Assert.That(r.Sequence.Length, Is.EqualTo(r.End - r.Start + 1));
            Assert.That(r.DotBracket.Count(c => c == '('), Is.EqualTo(r.DotBracket.Count(c => c == ')')));
        }
    }

    [Test]
    public void ComputeTripletFeatures_SingleStemLoop_SumsToOne_NullOtherwise()
    {
        var r = new Random(1401);
        int coded = 0;
        for (int k = 0; k < 60; k++)
        {
            int stem = r.Next(3, 12), loop = r.Next(3, 8);
            string left = B13HeavyData.Rna(r, stem, stem);
            string seq = left + B13HeavyData.Rna(r, loop, loop) + new string(B13HeavyData.Complement(left).Reverse().ToArray());
            string db = new string('(', stem) + new string('.', loop) + new string(')', stem);
            var f = ComputeTripletFeatures(seq, db);
            Assert.That(f, Is.Not.Null);
            Assert.That(f!.Length, Is.EqualTo(TripletSvmFeatureCount));
            Assert.That(f.Sum(), Is.EqualTo(1.0).Within(1e-9));
            coded++;
        }
        Assert.That(coded, Is.EqualTo(60));
        Assert.That(ComputeTripletFeatures("GGGAAACCC", "(((...)))"), Is.Not.Null);
        Assert.That(ComputeTripletFeatures("GGGAAACCCGGGAAACCC", "(((...)))(((...)))"), Is.Null, "two arm pairs are not coded (get_main_struct)");
        Assert.That(ComputeTripletFeatures("GGGAAACCC", "........."), Is.Null);
        Assert.That(ComputeTripletFeatures("GGGAAANCC", "(((...)))"), Is.Null, "non-ACGU");
    }

    // ── FoldMiRnaDuplex (Turner 2004) ──────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void FoldMiRnaDuplex_BalancedStructure_OnlyCanonicalAndWobblePairs_Deterministic()
    {
        var r = new Random(1402);
        int found = 0;
        for (int k = 0; k < 25; k++)
        {
            string m = B13HeavyData.Rna(r, 18, 24);
            string t = B13HeavyData.Rna(r, 20, 50);
            var d = FoldMiRnaDuplex(m, t);
            if (d is null) continue;
            found++;
            var v = d.Value;
            Assert.That(FoldMiRnaDuplex(m, t)!.Value.FreeEnergy, Is.EqualTo(v.FreeEnergy));
            Assert.That(double.IsFinite(v.FreeEnergy));
            string[] halves = v.Structure.Split('&');
            Assert.That(halves[0].Count(c => c == '('), Is.EqualTo(halves[1].Count(c => c == ')')), "balanced");
            Assert.That(v.BasePairs.Count, Is.EqualTo(halves[0].Count(c => c == '(')));
            Assert.That(v.BasePairs.Select(p => p.MiRnaIndex).Distinct().Count(), Is.EqualTo(v.BasePairs.Count));
            Assert.That(v.BasePairs.Select(p => p.TargetIndex).Distinct().Count(), Is.EqualTo(v.BasePairs.Count));
            // antiparallel nesting: miRNA index increases while the target index decreases
            for (int i = 1; i < v.BasePairs.Count; i++)
            {
                Assert.That(v.BasePairs[i].MiRnaIndex, Is.GreaterThan(v.BasePairs[i - 1].MiRnaIndex));
                Assert.That(v.BasePairs[i].TargetIndex, Is.LessThan(v.BasePairs[i - 1].TargetIndex));
            }
            foreach (var (i, j) in v.BasePairs) Assert.That(B13HeavyData.CanonicalOrWobble(v.MiRnaSequence[i], v.TargetSequence[j]));
            Assert.That(v.MiRnaStart, Is.EqualTo(v.BasePairs[0].MiRnaIndex));
            Assert.That(v.TargetEnd, Is.EqualTo(v.BasePairs[0].TargetIndex));
        }
        Assert.That(found, Is.GreaterThan(15));
    }

    // ── FindCenteredSites (Shin 2010) ──────────────────────────────────────────────────────
    [Test]
    public void FindCenteredSites_EverySite_HasElevenContiguousWatsonCrickPairs_NotCanonicalSeed()
    {
        var r = new Random(1403);
        int sitesSeen = 0;
        for (int k = 0; k < 150; k++)
        {
            string mirna = B13HeavyData.Rna(r, 20, 24);
            string plant = k % 2 == 0 ? new string(B13HeavyData.Complement(mirna[3..15]).Reverse().ToArray()) : "";
            string mrna = B13HeavyData.Rna(r, 0, 25) + plant + B13HeavyData.Rna(r, 0, 25);
            foreach (var s in FindCenteredSites(mrna, CreateMiRna("m", mirna)))
            {
                sitesSeen++;
                Assert.That(s.Type, Is.EqualTo(TargetSiteType.Centered));
                Assert.That(s.Start >= 0 && s.End < mrna.Length && s.End - s.Start + 1 == s.SeedMatchLength);
                Assert.That(s.SeedMatchLength is 11 or 12);
                Assert.That(CenteredWindowAgrees(mirna, mrna, s), $"{mirna} / {mrna} @ {s.Start}-{s.End}");
            }
        }
        Assert.That(sitesSeen, Is.GreaterThan(30), "planted centered sites are found");
    }

    // The site must be the contiguous Watson-Crick run of miRNA nt [from..to] (4-14, 5-15 or 4-15, 1-based) and must
    // not be a canonical seed site (miRNA nt 2-7 all paired) in the same register.
    private static bool CenteredWindowAgrees(string mirna, string mrna, TargetSite s)
    {
        (int from, int to)[] candidates = s.SeedMatchLength == 12 ? new[] { (4, 15) } : new[] { (4, 14), (5, 15) };
        foreach (var (from, to) in candidates)
        {
            if (to - from + 1 != s.SeedMatchLength) continue;
            int i = s.Start - (15 - to);                    // register: miRNA nt k pairs mrna[i + 15 − k]
            bool run = true;
            for (int nt = from; nt <= to; nt++)
                run &= i + 15 - nt >= 0 && i + 15 - nt < mrna.Length && B13HeavyData.WatsonCrick(mirna[nt - 1], mrna[i + 15 - nt]);
            if (!run) continue;
            bool seed = true;
            for (int nt = 2; nt <= 7; nt++)
                seed &= i + 15 - nt < mrna.Length && B13HeavyData.WatsonCrick(mirna[nt - 1], mrna[i + 15 - nt]);
            if (!seed) return true;
        }
        return false;
    }

    // ── FindThreePrimeCompensatorySites (Friedman 2009) ─────────────────────────────────────
    [Test]
    public void FindThreePrimeCompensatorySites_EverySite_HasExactlyOneSeedImperfection_AndShapeOf7merOr8mer()
    {
        var r = new Random(6104);
        int seen = 0;
        for (int k = 0; k < 200; k++)
        {
            string mirna = B13HeavyData.Rna(r, 22, 24);
            // plant: complement of nt 1..22 with one random substitution at nt 2..7
            char[] t = new string(B13HeavyData.Complement(mirna[..22]).Reverse().ToArray()).ToCharArray();
            if (k % 2 == 0) { int nt = r.Next(2, 8); t[22 - nt] = "ACGU"[r.Next(4)]; }
            string mrna = B13HeavyData.Rna(r, 0, 25) + new string(t) + B13HeavyData.Rna(r, 0, 25);
            foreach (var s in FindThreePrimeCompensatorySites(mrna, CreateMiRna("m", mirna)))
            {
                seen++;
                Assert.That(s.Type, Is.EqualTo(TargetSiteType.ThreePrimeCompensatory));
                Assert.That(s.End - s.Start + 1 is 7 or 8);
                // index opposite miRNA nt 1: End when the site includes the A1, else End + 1 (7mer-m8)
                bool ok = false;
                foreach (int n1 in new[] { s.End, s.End + 1 })
                {
                    if (n1 == s.End && mrna[n1] != 'A') continue;
                    int imperfect = 0;
                    for (int nt = 2; nt <= 7; nt++)
                        if (!B13HeavyData.WatsonCrick(mirna[nt - 1], mrna[n1 - (nt - 1)])) imperfect++;
                    ok |= imperfect == 1;
                }
                Assert.That(ok, $"{mirna} / {mrna} @ {s.Start}-{s.End}");
            }
        }
        Assert.That(seen, Is.GreaterThan(10), "planted compensatory sites are found");
    }

    // ── TargetScan 7 conservation ──────────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void BranchLengthScore_NonNegative_MonotoneInSpecies_UnknownSpeciesIgnored()
    {
        var tree = GetTargetScanGenericTree();
        var leaves = B13HeavyData.TreeSpecies().ToList();
        var r = new Random(1404);
        for (int k = 0; k < 150; k++)
        {
            var order = leaves.OrderBy(_ => r.Next()).Take(r.Next(0, 12)).ToList();
            double prev = 0.0;
            for (int n = 0; n <= order.Count; n++)
            {
                double bl = ComputeBranchLengthScore(tree, order.Take(n).ToList());
                Assert.That(bl, Is.GreaterThanOrEqualTo(prev), "adding a species never shortens the connecting subtree");
                if (n <= 1) Assert.That(bl, Is.EqualTo(0.0));
                prev = bl;
            }
            double with = ComputeBranchLengthScore(tree, order.Concat(new[] { "not-a-species", "0" }).ToList());
            Assert.That(with, Is.EqualTo(prev), "species not in the tree are ignored (F21)");
            Assert.That(ComputeBranchLengthScore(tree, order.Concat(order).ToList()), Is.EqualTo(prev), "duplicates count once");
        }
    }

    [Test, CancelAfter(180_000)]
    public void ScoreTargetScanConservation_PctInUnitInterval_ZeroForBl0And6mer_GroupsPartitionSites()
    {
        Assert.That(IsTargetScanPctSeedFamily(B13HeavyData.Let7aSeed), Is.True, "let-7 seed is a TargetScan PCT family");
        var r = new Random(1405);
        int sites = 0, nonZeroPct = 0;
        for (int k = 0; k < 8; k++)
        {
            var aln = B13HeavyData.Alignment(r, B13HeavyData.Let7aSeed, r.Next(6, 24));
            var res = ScoreTargetScanConservation(B13HeavyData.Let7a, aln);
            Assert.That(res.UtrBin.Bin, Is.InRange(1, 10));
            Assert.That(res.Sites.Count, Is.EqualTo(res.Groups.Sum(g => g.Sites.Count)));
            foreach (var s in res.Sites)
            {
                sites++;
                Assert.That(s.BranchLength, Is.GreaterThanOrEqualTo(0.0));
                if (s.SpeciesWithSite.Count < 2) Assert.That(s.BranchLength, Is.EqualTo(0.0));
                if (s.Pct is double p)
                {
                    Assert.That(p, Is.InRange(0.0, 1.0));
                    if (s.BranchLength == 0.0 || s.Site.SiteType == TargetSiteType.Seed6mer) Assert.That(p, Is.EqualTo(0.0), "getPCT rule");
                    if (p > 0) nonZeroPct++;
                }
                else Assert.That(s.Site.OrfOverlap, Is.True, "PCT is NA only for ORF overlap here (let-7 is a PCT family)");
            }
            // Partition: the grouped sites are exactly the union of the sites of every species searched alone.
            var grouped = res.Groups.SelectMany(g => g.Sites).OrderBy(s => (s.Species, s.MsaStart, s.MsaEnd, s.SiteType)).ToList();
            var alone = aln.SelectMany(kv => FindTargetScanSiteGroups(B13HeavyData.Let7a, new Dictionary<string, string> { [kv.Key] = kv.Value })
                .SelectMany(g => g.Sites)).OrderBy(s => (s.Species, s.MsaStart, s.MsaEnd, s.SiteType)).ToList();
            Assert.That(grouped, Is.EqualTo(alone), "no site lost or duplicated by the grouping");
            Assert.That(res.Groups.Select(g => g.GroupNumber), Is.EqualTo(Enumerable.Range(1, res.Groups.Count)));
        }
        Assert.That(sites, Is.GreaterThan(20));
        Assert.That(nonZeroPct, Is.GreaterThan(0), "conserved sites receive PCT > 0");
    }

    // ── Grimson / TA / SPS ─────────────────────────────────────────────────────────────────
    [Test]
    public void ScoreTargetSiteGrimson_LocalAuFractionInUnitInterval_ForEveryFoundSite()
    {
        var r = new Random(1406);
        int scored = 0;
        for (int k = 0; k < 600; k++)
        {
            string mrna = B13HeavyData.Rna(r, 40, 160);
            foreach (var s in FindTargetSites(mrna, Let7))
            {
                var g = ScoreTargetSiteGrimson(mrna, Let7, s);
                if (g is null) { Assert.That(s.Type, Is.AnyOf(TargetSiteType.Seed6mer, TargetSiteType.Offset6mer)); continue; }
                scored++;
                Assert.That(g.Value.LocalAuFraction, Is.InRange(0.0, 1.0));
                Assert.That(g.Value.ContextScore is null, Is.EqualTo(s.Start + 1 < 15), "too_close when the 1-based start < 15");
            }
        }
        Assert.That(scored, Is.GreaterThan(10));
    }

    [Test]
    public void TaSps_LookupFinite_SharedColumns_RowPerSeed()
    {
        var r = new Random(1407);
        for (int k = 0; k < 400; k++)
        {
            string seed = B13HeavyData.Rna(r, 7, 7);
            Assert.That(TryGetTargetScanTaSps(seed, TargetSiteType.Seed8mer, out double ta8, out double sps8), Is.True);
            Assert.That(TryGetTargetScanTaSps(seed, TargetSiteType.Seed7merM8, out double ta7, out double sps7), Is.True);
            Assert.That(TryGetTargetScanTaSps(seed, TargetSiteType.Seed7merA1, out double taA, out double spsA), Is.True);
            Assert.That(TryGetTargetScanTaSps(seed, TargetSiteType.Seed6mer, out double ta6, out double sps6), Is.True);
            Assert.That(new[] { ta8, ta7, taA, ta6, sps8, sps7, spsA, sps6 }.All(double.IsFinite));
            Assert.That(ta7, Is.EqualTo(ta8)); Assert.That(taA, Is.EqualTo(ta8)); Assert.That(ta6, Is.EqualTo(ta8), "TA is one value per seed");
            Assert.That(sps7, Is.EqualTo(sps8), "column 2 serves 8mer and 7mer-m8");
            Assert.That(sps6, Is.EqualTo(spsA), "column 3 serves 7mer-A1 and 6mer");
            Assert.That(TryGetTargetScanTaSps(seed, TargetSiteType.Offset6mer, out _, out _), Is.False);
        }
        Assert.That(TryGetTargetScanTaSps("GAGGUA", TargetSiteType.Seed8mer, out double t, out double sp), Is.False);
        Assert.That((t, sp), Is.EqualTo((0.0, 0.0)));
        Assert.That(TryGetTargetScanTaSps("GAGGUAN", TargetSiteType.Seed8mer, out _, out _), Is.False);
    }

    [Test]
    public void ComputeTa3Utr_IsLog10OfSiteCount_AdditiveOverUtrs()
    {
        var r = new Random(1408);
        string site8 = "CUACCUCA", site7 = "CUACCUC";
        for (int k = 0; k < 40; k++)
        {
            var utrs = Enumerable.Range(0, r.Next(1, 6))
                .Select(_ => B13HeavyData.Rna(r, 20, 60) + site8 + B13HeavyData.Rna(r, 0, 30) + (r.Next(2) == 0 ? site7 : "") + B13HeavyData.Rna(r, 0, 30)).ToList();
            long n = CountSeedSites3Utr(Let7, utrs);
            Assert.That(n, Is.GreaterThanOrEqualTo(utrs.Count), "every UTR carries a planted 8mer");
            Assert.That(ComputeTa3Utr(Let7, utrs), Is.EqualTo(Math.Log10(n)).Within(1e-12));
            long sum = utrs.Sum(u => CountSeedSites3Utr(Let7, new[] { u }));
            Assert.That(n, Is.EqualTo(sum), "counting is per UTR");
        }
        Assert.That(ComputeTa3Utr(Let7, Array.Empty<string>()), Is.EqualTo(0.0));
    }

    // ── CalculateRandfoldPValue (Bonnet 2004) ──────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void Randfold_PValueInRange_TimesNPlus1Integer_SeedDeterministic()
    {
        var r = new Random(1409);
        for (int k = 0; k < 6; k++)
        {
            string s = k == 0 ? B13HeavyData.PreMir21 : B13HeavyData.Rna(r, 30, 70);
            int n = r.Next(1, 9);
            var a = CalculateRandfoldPValue(s, n, new Random(k))!.Value;
            var b = CalculateRandfoldPValue(s, n, new Random(k))!.Value;
            Assert.That(a, Is.EqualTo(b));
            Assert.That(a.PValue, Is.GreaterThan(0).And.LessThanOrEqualTo(1.0));
            double scaled = a.PValue * (n + 1);
            Assert.That(scaled, Is.EqualTo(Math.Round(scaled)).Within(1e-9), "p·(N+1) = 1 + #{ΔG shuffle ≤ ΔG}");
            Assert.That(a.LowerOrEqualCount, Is.EqualTo((int)Math.Round(scaled) - 1));
            Assert.That(a.Iterations, Is.EqualTo(n));
            Assert.That(a.PValue, Is.GreaterThanOrEqualTo(1.0 / (n + 1)));
        }
        Assert.That(CalculateRandfoldPValue("GGGAAACCC", 0, new Random(1))!.Value.PValue, Is.EqualTo(1.0));
    }

    // ── DinucleotideShuffle (Altschul–Erickson / uShuffle) ─────────────────────────────────
    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property DinucleotideShuffle_PreservesDinucleotideMultiset_FirstLastBase_Length()
    {
        var arb = (from s in SeqArb(0, 60, "ACGU").Generator
                   from seed in Gen.Choose(0, 10_000)
                   select (s, seed)).ToArbitrary();
        return Prop.ForAll(arb, t =>
        {
            var (s, seed) = t;
            string sh = DinucleotideShuffle(s, new Random(seed));
            bool ok = sh.Length == s.Length;
            if (s.Length >= 1) ok &= sh[0] == s[0] && sh[^1] == s[^1];
            var da = Dinucleotides(s); var db = Dinucleotides(sh);
            ok &= da.Count == db.Count && da.All(kv => db.GetValueOrDefault(kv.Key) == kv.Value);
            ok &= sh == DinucleotideShuffle(s, new Random(seed));                          // deterministic with a seed
            ok &= DinucleotideShuffle(B13HeavyData.ToDna(s), new Random(seed)) == sh;      // T ≡ U
            ok &= DinucleotideShuffle(s.ToLowerInvariant(), new Random(seed)) == sh;       // case
            return ok.Label($"{s} -> {sh}");
        });
    }

    // ── StatisticsHelper.Sigmoid / Cholesky, ReverseSequence ───────────────────────────────
    [FsCheck.NUnit.Property(MaxTest = 500)]
    public Property Sigmoid_Symmetry_Monotone_Bounded()
    {
        var arb = Gen.Choose(-4000, 4000).Select(i => i / 100.0).ToArbitrary();
        return Prop.ForAll(arb, x =>
        {
            double s = StatisticsHelper.Sigmoid(x), m = StatisticsHelper.Sigmoid(-x);
            bool ok = !double.IsNaN(s) && s is >= 0 and <= 1 && Math.Abs(s + m - 1.0) < 1e-12
                      && StatisticsHelper.Sigmoid(x + 0.01) >= s;
            return ok.Label($"x={x}");
        });
    }

    [Test]
    public void Sigmoid_ZeroIsHalf_NoNaNAtExtremes()
    {
        Assert.That(StatisticsHelper.Sigmoid(0), Is.EqualTo(0.5));
        foreach (double x in new[] { 1e3, 1e6, 1e300, double.MaxValue, double.PositiveInfinity })
        {
            Assert.That(StatisticsHelper.Sigmoid(x), Is.EqualTo(1.0));
            Assert.That(StatisticsHelper.Sigmoid(-x), Is.EqualTo(0.0));
        }
        Assert.That(double.IsNaN(StatisticsHelper.Sigmoid(double.NaN)), Is.True, "NaN in, NaN out (no silent value)");
    }

    private static double[,] RandomSpd(Random r, int n, double scale = 1.0)
    {
        var m = new double[n, n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i, j] = r.NextDouble() * 2 - 1;
        var a = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                double s = i == j ? n : 0.0;                                   // + n·I ⇒ strictly positive definite
                for (int k = 0; k < n; k++) s += m[k, i] * m[k, j];
                a[i, j] = s * scale;
            }
        return a;
    }

    private static double[] Mul(double[,] a, double[] x) =>
        Enumerable.Range(0, x.Length).Select(i => Enumerable.Range(0, x.Length).Sum(j => a[i, j] * x[j])).ToArray();

    [Test]
    public void Cholesky_ResidualSmall_LinearInB_ScalesInverselyWithA()
    {
        var r = new Random(1410);
        for (int k = 0; k < 200; k++)
        {
            int n = r.Next(1, 9);
            var a = RandomSpd(r, n);
            double[] b1 = Enumerable.Range(0, n).Select(_ => r.NextDouble() * 20 - 10).ToArray();
            double[] b2 = Enumerable.Range(0, n).Select(_ => r.NextDouble() * 20 - 10).ToArray();
            var x1 = StatisticsHelper.SolveSymmetricPositiveDefinite(a, b1);
            var x2 = StatisticsHelper.SolveSymmetricPositiveDefinite(a, b2);
            var ax = Mul(a, x1);
            for (int i = 0; i < n; i++) Assert.That(ax[i], Is.EqualTo(b1[i]).Within(1e-8));
            double c = 0.5 + r.NextDouble() * 4, alpha = r.NextDouble() * 3 - 1.5;
            var xs = StatisticsHelper.SolveSymmetricPositiveDefinite(a, b1.Zip(b2, (u, v) => alpha * u + v).ToArray());
            for (int i = 0; i < n; i++) Assert.That(xs[i], Is.EqualTo(alpha * x1[i] + x2[i]).Within(1e-8), "linear in b");
            var ac = new double[n, n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) ac[i, j] = c * a[i, j];
            var xc = StatisticsHelper.SolveSymmetricPositiveDefinite(ac, b1);
            for (int i = 0; i < n; i++) Assert.That(xc[i], Is.EqualTo(x1[i] / c).Within(1e-8), "A → cA gives x / c");
            Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, b1, 1e-12, out _), Is.True);
        }
    }

    [Test]
    public void Cholesky_NotPositiveDefinite_NoException_NonFiniteResult_AsDocumented()
    {
        var singular = new double[,] { { 1, 1 }, { 1, 1 } };
        double[]? x = null;
        Assert.DoesNotThrow(() => x = StatisticsHelper.SolveSymmetricPositiveDefinite(singular, new[] { 1.0, 1.0 }));
        Assert.That(x!.Any(double.IsNaN), "a non-positive pivot yields NaN");
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(singular, new[] { 1.0, 1.0 }, 1e-12, out _), Is.False);
        var negative = new double[,] { { -1, 0 }, { 0, -1 } };
        Assert.That(StatisticsHelper.SolveSymmetricPositiveDefinite(negative, new[] { 1.0, 1.0 }).Any(double.IsNaN));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SolveSymmetricPositiveDefinite(new double[2, 3], new[] { 1.0, 1.0 }));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.SolveSymmetricPositiveDefinite(null!, new[] { 1.0 }));
    }

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property ReverseSequence_Involution_MultisetPreserved_AntiHomomorphism()
    {
        var arb = (from a in SeqArb(0, 40, "ACGTUNacgt-").Generator
                   from b in SeqArb(0, 40, "ACGTUNacgt-").Generator
                   select (a, b)).ToArbitrary();
        return Prop.ForAll(arb, t =>
        {
            var (a, b) = t;
            string ra = SequenceExtensions.ReverseSequence(a);
            bool ok = SequenceExtensions.ReverseSequence(ra) == a
                      && ra.Length == a.Length
                      && ra.OrderBy(c => c).SequenceEqual(a.OrderBy(c => c))
                      && SequenceExtensions.ReverseSequence(a + b) == SequenceExtensions.ReverseSequence(b) + ra
                      && ra == new string(a.Reverse().ToArray());
            return ok.Label($"{a} | {b}");
        });
    }

    // ── CalculateMfeIndex (Zhang 2006) ─────────────────────────────────────────────────────
    [FsCheck.NUnit.Property(MaxTest = 400)]
    public Property MfeIndex_LinearInAbsMfe_InverselyProportionalToGc_AndLength()
    {
        var arb = (from e in Gen.Choose(1, 8000).Select(i => i / 100.0)
                   from n in Gen.Choose(1, 300)
                   from gc in Gen.Choose(1, 5000).Select(i => i / 100.0)
                   from k in Gen.Choose(1, 500).Select(i => i / 100.0)
                   select (e, n, gc, k)).ToArbitrary();
        return Prop.ForAll(arb, t =>
        {
            var (e, n, gc, k) = t;
            double v = CalculateMfeIndex(-e, n, gc);
            bool ok = Math.Abs(v - 100.0 * e / n / gc) < 1e-9 * Math.Max(1, v)                        // MFEI = AMFE / GC%, AMFE = 100·|ΔG|/L
                      && Math.Abs(CalculateMfeIndex(-e * k, n, gc) - k * v) < 1e-9 * Math.Max(1, k * v)   // linear in |MFE|
                      && Math.Abs(CalculateMfeIndex(e, n, gc) - v) < 1e-12                                // magnitude only
                      && Math.Abs(CalculateMfeIndex(-e, n, 2 * gc) * 2 - v) < 1e-9 * Math.Max(1, v)       // ∝ 1/GC% (2·gc ≤ 100)
                      && Math.Abs(CalculateMfeIndex(-e, 2 * n, gc) * 2 - v) < 1e-9 * Math.Max(1, v);      // ∝ 1/length
            return ok.Label($"e={e} n={n} gc={gc} k={k} v={v}");
        });
    }

    // ── FindPreMiRnaHairpins (MFE default, F40) ────────────────────────────────────────────
    private static double GcPercent(string rna) => 100.0 * rna.Count(c => c is 'G' or 'C') / rna.Length;

    [Test, CancelAfter(180_000)]
    public void FindPreMiRnaHairpins_Default_WindowFoldsToCanonicalStructure_MfeiAtLeastMin_RaisingMinMfeiNeverAdds()
    {
        string seq = "GCA" + B13HeavyData.PreMir21 + "CGU";
        var all = FindPreMiRnaHairpins(seq, 66, 78).ToList();
        Assert.That(all, Is.Not.Empty, "hsa-mir-21 is detected by the MFE-fold default (F40)");
        Assert.That(all.Select(h => (h.Start, h.End)), Is.Ordered, "order stable: ascending start, then length");
        foreach (var h in all)
        {
            string window = seq.Substring(h.Start, h.End - h.Start + 1);
            Assert.That(h.Sequence, Is.EqualTo(window));
            var mfe = RnaSecondaryStructure.CalculateMfeStructure(window);
            Assert.That(h.Structure, Is.EqualTo(mfe.DotBracket), "same dot-bracket as the canonical fold of the window");
            Assert.That(h.FreeEnergy, Is.EqualTo(mfe.FreeEnergy).Within(1e-9));
            Assert.That(h.FreeEnergy, Is.LessThanOrEqualTo(0.0));
            Assert.That(CalculateMfeIndex(h.FreeEnergy, window.Length, GcPercent(window)), Is.GreaterThanOrEqualTo(0.85 - 1e-12), "MFEI ≥ minMfei (Zhang 2006: 0.85)");
            Assert.That(h.Structure.Count(c => c == '('), Is.EqualTo(h.Structure.Count(c => c == ')')));
            Assert.That(h.Structure.Count(c => c == '('), Is.GreaterThanOrEqualTo(16), "≥ 16 bp (Ambros 2003)");
            Assert.That(window, Does.Contain(h.MatureSequence));
        }
        var stricter = FindPreMiRnaHairpins(seq, 66, 78, minMfei: 1.0).Select(h => (h.Start, h.End)).ToList();
        Assert.That(stricter.Except(all.Select(h => (h.Start, h.End))), Is.Empty, "raising minMfei never adds hairpins");
        Assert.That(stricter.Count, Is.LessThanOrEqualTo(all.Count));
        var looser = FindPreMiRnaHairpins(seq, 66, 78, minMfei: 0.5).Select(h => (h.Start, h.End)).ToList();
        Assert.That(all.Select(h => (h.Start, h.End)).Except(looser), Is.Empty, "lowering minMfei never removes hairpins");
    }

    // ── CalculateSiteAccessibility / context++ SA: windowed RNAplfold -W 80 -L 40 -u (F50) ──
    [Test, CancelAfter(180_000)]
    public void SiteAccessibility_IsProbability_AndEqualsWholeUtrWindowedProfile()
    {
        var r = new Random(1601);
        int compared = 0;
        for (int k = 0; k < 8; k++)
        {
            string utr = k == 0 ? B13HeavyData.PriMir21 + B13HeavyData.PreMir21 : B13HeavyData.Rna(r, 30, 260);
            int u = k < 2 ? 14 : r.Next(1, Math.Min(80, utr.Length) + 1);
            var whole = RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(utr, 80, 40, u);
            var ends = new[] { u - 1, utr.Length - 1 }.Concat(Enumerable.Range(0, 10).Select(_ => r.Next(u - 1, utr.Length)));
            foreach (int end in ends)
            {
                double p = CalculateSiteAccessibility(utr, end - u + 1, end);
                Assert.That(p, Is.GreaterThan(0.0).And.LessThanOrEqualTo(1.0), $"len {utr.Length} u {u} end {end}");
                Assert.That(p, Is.EqualTo(whole[end][u - 1]).Within(1e-9), $"len {utr.Length} u {u} end {end}");
                compared++;
            }
        }
        Assert.That(compared, Is.EqualTo(96));
    }

    [Test, CancelAfter(180_000)]
    public void SiteAccessibility_SiteLongerThanWindow_IsWholeSequenceRegionProbability()
    {
        var r = new Random(1602);
        for (int k = 0; k < 8; k++)
        {
            string utr = B13HeavyData.Rna(r, 90, 160);
            int length = r.Next(81, utr.Length + 1), start = r.Next(0, utr.Length - length + 1), end = start + length - 1;
            double p = CalculateSiteAccessibility(utr, start, end);
            Assert.That(p, Is.InRange(0.0, 1.0));
            Assert.That(p, Is.EqualTo(RnaSecondaryStructure.CalculateRegionUnpairedProbability(utr, end, length)));
        }
        foreach (var (s, start, end) in new[] { ("", 0, 0), ("ACGU", -1, 2), ("ACGU", 0, 4), ("ACGU", 3, 2) })
            Assert.That(CalculateSiteAccessibility(s, start, end), Is.EqualTo(0.0), $"{s} {start}-{end}");
    }

    [Test, CancelAfter(180_000)]
    public void ContextPlusPlus_SuppliedPlfold_ReplacesLibraryValue_OnlyInSaTerm()
    {
        var r = new Random(1603);
        // getAgarwalContribution: coeff × (log10 p − min) / (max − min); Agarwal 2015 8mer SA row.
        const double coeff = -0.115, min = -4.356, max = -0.661;
        for (int k = 0; k < 10; k++)
        {
            string mrna = B13HeavyData.Rna(r, 20, 90) + "CUACCUCA" + B13HeavyData.Rna(r, 20, 90);
            var site = FindTargetSites(mrna, Let7).First(s => s.Type == TargetSiteType.Seed8mer);
            var own = ScoreTargetSiteContextPlusPlus(mrna, Let7, site);

            // The library's own value is the l = 14 cell of row utrStart + 7 (1-based) of the whole-UTR profile.
            int row = Math.Min(site.Start + 1 + 7, mrna.Length);
            double cell = RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(mrna, 80, 40, 14)[row - 1][13];
            var same = ScoreTargetSiteContextPlusPlus(mrna, Let7, site, new ContextPlusPlusInputs(PlfoldUnpairedProbability: cell));
            Assert.That(same.SaContribution, Is.EqualTo(own.SaContribution).Within(1e-9));

            double supplied = Math.Pow(10, -5 * r.NextDouble());
            var forced = ScoreTargetSiteContextPlusPlus(mrna, Let7, site, new ContextPlusPlusInputs(PlfoldUnpairedProbability: supplied));
            Assert.That(forced.SaContribution, Is.EqualTo(coeff * (Math.Log10(supplied) - min) / (max - min)).Within(1e-12));
            Assert.That(forced.ContextScorePartial - forced.SaContribution,
                Is.EqualTo(own.ContextScorePartial - own.SaContribution).Within(1e-12), "no other term depends on it");

            var zero = ScoreTargetSiteContextPlusPlus(mrna, Let7, site, new ContextPlusPlusInputs(PlfoldUnpairedProbability: 0.0));
            Assert.That(zero.SaContribution, Is.EqualTo(0.0), "perl: ! $plfold → 0");
        }
    }

    // ── Window scan = per-window fold (F51) ────────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void WindowScan_EveryRecord_EqualsPerWindowAssessment_AndNoWindowIsMissed()
    {
        var r = new Random(1604);
        int records = 0;
        for (int k = 0; k < 8; k++)
        {
            string seq = k == 0 ? B13HeavyData.PriMir21[20..110] : B13HeavyData.HairpinWithFlanks(r);
            if (k % 3 == 1) seq = B13HeavyData.MixCase(r, B13HeavyData.ToDna(seq));
            int minLen = r.Next(40, 56), maxLen = minLen + r.Next(8, 25), minLoop = k % 4 == 3 ? 4 : 3;
            double minMfei = k % 2 == 0 ? 0.3 : 0.85;

            var expected = new List<PreMiRnaMfe>();
            for (int i = 0; i + minLen <= seq.Length; i++)
                for (int len = minLen; len <= Math.Min(maxLen, seq.Length - i); len++)
                    if (AssessHairpinByMfe(seq.Substring(i, len), minMfei, minLoop) is { } h)
                        expected.Add(h with { Start = i, End = i + len - 1 });

            var actual = FindPreMiRnaHairpinsByMfe(seq, minLen, maxLen, minMfei, minLoop).ToList();
            Assert.That(actual, Is.EqualTo(expected), $"{seq} [{minLen},{maxLen}] mfei {minMfei} loop {minLoop}");
            records += actual.Count;
        }
        Assert.That(records, Is.GreaterThan(100));
    }

    // ── FoldMiRnaDuplex ΔG° = hand sum over its own pair list (F51) ─────────────────────────
    // NNDB Turner 2004 duplex: initiation 4.09 + symmetry 0.43 + one loop term per pair of consecutive pairs (stack,
    // bulge, internal loop: canonical CalculateLoopEnergy on miRNA+target) + terminal AU/GU 0.45 and dangling end /
    // terminal mismatch on the two exterior ends.
    private static double HandDuplexEnergy(string m, string t, IReadOnlyList<(int MiRnaIndex, int TargetIndex)> pairs)
    {
        string s = m + t;
        int lm = m.Length;
        var set = pairs.ToHashSet();
        double e = 4.09 + (m == t && pairs.All(p => set.Contains((p.TargetIndex, p.MiRnaIndex))) ? 0.43 : 0.0);
        for (int k = 1; k < pairs.Count; k++)
            e += RnaSecondaryStructure.CalculateLoopEnergy(s, pairs[k - 1].MiRnaIndex, lm + pairs[k - 1].TargetIndex,
                pairs[k].MiRnaIndex, lm + pairs[k].TargetIndex);

        static double End(char x, char y, char? five, char? three) =>
            (B13HeavyData.WatsonCrick(x, y) && x is 'G' or 'C' ? 0.0 : 0.45)
            + (five, three) switch
            {
                ({ } f, { } h) => RnaSecondaryStructure.GetTerminalMismatchEnergy(x, y, h, f),
                (null, { } h) => RnaSecondaryStructure.GetDanglingEndEnergy(x, y, h, is3Prime: true),
                ({ } f, null) => RnaSecondaryStructure.GetDanglingEndEnergy(x, y, f, is3Prime: false),
                _ => 0.0
            };
        var (m0, t0) = pairs[0];
        var (ml, tl) = pairs[^1];
        e += End(t[t0], m[m0], m0 > 0 ? m[m0 - 1] : null, t0 + 1 < t.Length ? t[t0 + 1] : null);
        e += End(m[ml], t[tl], tl > 0 ? t[tl - 1] : null, ml + 1 < m.Length ? m[ml + 1] : null);
        return e;
    }

    [Test, CancelAfter(180_000)]
    public void FoldMiRnaDuplex_FreeEnergy_EqualsHandSumWithCalculateLoopEnergy()
    {
        var r = new Random(1605);
        int checkedDuplexes = 0, withLoops = 0;
        for (int k = 0; k < 120; k++)
        {
            string m = B13HeavyData.Rna(r, 8, 24);
            string t = B13HeavyData.Rna(r, 0, 12) + (k % 2 == 0 ? B13HeavyData.ReverseComplement(m[..(m.Length / 2)]) : "") + B13HeavyData.Rna(r, 8, 30);
            if (m.Contains("GGUC") && t.Contains("GGUC")) continue; // the GGUC/CUGG 3-stack is not a sum of loop terms
            if (FoldMiRnaDuplex(m, t) is not { } d) continue;
            Assert.That(d.FreeEnergy, Is.EqualTo(HandDuplexEnergy(m, t, d.BasePairs)).Within(0.005 + 1e-9), $"{m} / {t} {d.Structure}");
            checkedDuplexes++;
            if (d.Structure.Trim('.').Split('&').Any(h => h.Trim('.').Contains('.'))) withLoops++;
        }
        Assert.That(checkedDuplexes, Is.GreaterThan(100));
        Assert.That(withLoops, Is.GreaterThan(20), "bulges / internal loops are exercised");
    }

    // ── ParseNewick quoted labels and raw multi-line trees (F52) ───────────────────────────
    [Test]
    public void ParseNewick_QuotedLabel_RoundTripsAnyContent()
    {
        var r = new Random(1606);
        const string alphabet = "aB1_ (),:;[]'\t\n.-";
        for (int k = 0; k < 400; k++)
        {
            string leaf = B13HeavyData.Rna(r, 0, 12, alphabet), other = B13HeavyData.Rna(r, 0, 12, alphabet),
                inner = B13HeavyData.Rna(r, 0, 12, alphabet);
            var root = PhylogeneticAnalyzer.ParseNewick(B13HeavyData.SpaceTokens(r, new[]
                { "(", B13HeavyData.Quote(leaf), ":", "1", ",", B13HeavyData.Quote(other), ")", B13HeavyData.Quote(inner), ":", "2", ";" }));
            Assert.That(B13HeavyData.TreeSignature(root),
                Is.EqualTo(new[] { (0, inner, 2.0, 2), (1, leaf, 1.0, 0), (1, other, 0.0, 0) }), $"[{leaf}] [{other}] [{inner}]");
        }
    }

    [Test]
    public void ParseNewick_RawMultiLineTargetScanTrees_EqualBundledForm()
    {
        var bundled = new[] { TargetScanGenericTreeNewick }.Concat(Enumerable.Range(1, 10).Select(GetTargetScanBinTreeNewick));
        foreach (string compact in bundled)
        {
            var expected = B13HeavyData.TreeSignature(PhylogeneticAnalyzer.ParseNewick(compact));
            Assert.That(expected.Count(n => n.Children == 0), Is.EqualTo(84));
            foreach (string newline in new[] { "\n", "\r\n" })
            {
                string raw = compact.Replace(",", "," + newline) + newline; // kit layout: line break after every comma
                Assert.That(B13HeavyData.TreeSignature(PhylogeneticAnalyzer.ParseNewick(raw)), Is.EqualTo(expected));
            }
        }
    }

    // ── Ridge-penalised logistic regression (F53; ESL §4.4.4) ──────────────────────────────
    [Test, CancelAfter(120_000)]
    public void RidgeLogistic_SatisfiesPenalisedScoreEquation_NormNonIncreasingInLambda()
    {
        var r = new Random(1607);
        for (int k = 0; k < 40; k++)
        {
            int p = r.Next(1, 6), n = r.Next(12, 80);
            int intercept = k % 4 == 3 ? -1 : r.Next(p);
            var (x, y) = B13HeavyData.LogisticData(r, n, p, intercept);
            double previous = double.PositiveInfinity;
            foreach (double lambda in new[] { 1e-3, 1e-2, 0.1, 1.0, 10.0, 1e3 })
            {
                var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y, lambda, intercept);
                var beta = fit.Coefficients;
                Assert.That(fit.Converged, Is.True);

                double deviance = 0;
                var score = new double[p];
                for (int i = 0; i < n; i++)
                {
                    double mu = StatisticsHelper.Sigmoid(Enumerable.Range(0, p).Sum(j => beta[j] * x[i, j]));
                    deviance -= 2 * Math.Log(y[i] > 0.5 ? mu : 1 - mu);
                    for (int j = 0; j < p; j++) score[j] += (y[i] - mu) * x[i, j] / n;
                }
                for (int j = 0; j < p; j++)
                    Assert.That(score[j] - (j == intercept ? 0.0 : lambda * beta[j]), Is.EqualTo(0.0).Within(1e-9),
                        $"case {k} lambda {lambda} column {j}");
                Assert.That(fit.Deviance, Is.EqualTo(deviance).Within(1e-8), "deviance = -2 log-likelihood, penalty excluded");

                double norm = Math.Sqrt(beta.Where((_, j) => j != intercept).Sum(b => b * b));
                Assert.That(norm, Is.LessThanOrEqualTo(previous + 1e-9), $"case {k} lambda {lambda}");
                previous = norm;
            }
        }
    }

    [Test, CancelAfter(120_000)]
    public void RidgeLogistic_LambdaToZero_ApproachesUnpenalisedFit()
    {
        var r = new Random(1608);
        for (int k = 0; k < 30; k++)
        {
            int p = r.Next(1, 4);
            var (x, y) = B13HeavyData.LogisticData(r, 200, p + 1);
            var glm = StatisticsHelper.FitLogisticRegressionIrls(x, y, 100, 1e-14);
            var zero = StatisticsHelper.FitLogisticRegressionIrls(x, y, 0.0);
            var tiny = StatisticsHelper.FitLogisticRegressionIrls(x, y, 1e-10);
            var same = StatisticsHelper.FitLogisticRegressionIrls(x, y);
            Assert.That(zero.Coefficients, Is.EqualTo(same.Coefficients), "lambda = 0 is exactly the glm.fit port");
            for (int j = 0; j <= p; j++)
                Assert.That(tiny.Coefficients[j], Is.EqualTo(glm.Coefficients[j]).Within(1e-6), $"case {k} column {j}");
        }
    }
    // ── PredictDroshaDicerCleavage (F54) ───────────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void Cleavage_DefaultFold_EqualsExplicitMfeDotBracket_AndItsOwnStructureRoundTrips()
    {
        var r = new Random(1901);
        int predicted = 0;
        for (int k = 0; k < 80; k++)
        {
            string s = k == 0 ? B13HeavyData.PriMir21 : B13HeavyData.HairpinWithFlanks(r);
            string fold = RnaSecondaryStructure.CalculateMfeStructure(s).DotBracket;
            var pairs = RnaSecondaryStructure.ParseDotBracket(fold).ToDictionary(p => p.Item1, p => p.Item2);
            int junction = k % 2 == 0 ? Math.Max(0, fold.IndexOf('(')) : r.Next(20);
            var dicer = (DicerCountingRule)r.Next(2);
            var drosha = (DroshaCountingRule)r.Next(2);

            var byDefault = PredictDroshaDicerCleavage(s, junction, null, dicer, drosha);
            Assert.That(PredictDroshaDicerCleavage(s, junction, fold, dicer, drosha), Is.EqualTo(byDefault), s);
            if (byDefault is not { } c) continue;
            predicted++;
            Assert.That(c.Structure, Is.EqualTo(fold));
            Assert.That(PredictDroshaDicerCleavage(c.Sequence, c.BasalJunction, c.Structure, c.DicerRule, c.DroshaRule),
                Is.EqualTo(c), "round trip through the reported sequence and structure");
            // 2-nt 3' overhang at the Drosha end and the 22-nt product measured from the anchored end (Han 2006; Park 2011)
            Assert.That(c.DroshaCut3Prime, Is.EqualTo(pairs[c.DroshaCut5Prime] + 2));
            Assert.That(c.MatureStart, Is.EqualTo(c.DroshaCut5Prime));
            Assert.That(c.StarEnd, Is.EqualTo(c.DroshaCut3Prime));
            Assert.That(dicer == DicerCountingRule.FivePrimeCounting ? c.MatureSequence.Length : c.StarSequence.Length, Is.EqualTo(22));
        }
        Assert.That(predicted, Is.GreaterThan(20));
    }
}
