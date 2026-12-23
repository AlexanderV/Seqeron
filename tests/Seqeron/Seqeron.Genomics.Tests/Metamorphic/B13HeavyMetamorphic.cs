using Seqeron.Genomics.Phylogenetics;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Heavy-tier metamorphic relations for the B13 (MiRNA) behaviour of review rounds 2-4. Each relation follows from the
/// algorithm definition (case / T≡U normalisation, flank-window size, strand symmetry), with no hard-coded oracle.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Annotation")]
public class B13HeavyMetamorphic
{
    private static MiRna Let7 => CreateMiRna("let-7a", B13HeavyData.Let7a);

    [Test, CancelAfter(120_000)]
    public void MiPred_UandT_AndCase_Equivariant()
    {
        string s = B13HeavyData.PreMir21;
        var rna = ClassifyPreMiRnaMiPred(s, new Random(11), shuffleCount: 10)!.Value;
        var variants = new[] { B13HeavyData.ToDna(s), s.ToLowerInvariant(), B13HeavyData.ToDna(s).ToLowerInvariant(), B13HeavyData.MixCase(new Random(2), s) };
        foreach (var v in variants)
        {
            var o = ClassifyPreMiRnaMiPred(v, new Random(11), shuffleCount: 10)!.Value;
            Assert.That((o.Sequence, o.DotBracket, o.FreeEnergy, o.PValue, o.RealVotes, o.IsPreMiRna),
                Is.EqualTo((rna.Sequence, rna.DotBracket, rna.FreeEnergy, rna.PValue, rna.RealVotes, rna.IsPreMiRna)), v);
        }
    }

    [Test, CancelAfter(120_000)]
    public void TripletSvm_UandT_AndCase_Invariant()
    {
        string s = B13HeavyData.PreMir21;
        var rna = ClassifyPreMiRnaTripletSvm(s, minBasePairs: 10);
        Assert.That(rna, Is.Not.Empty);
        foreach (var v in new[] { B13HeavyData.ToDna(s), s.ToLowerInvariant(), B13HeavyData.MixCase(new Random(3), B13HeavyData.ToDna(s)) })
        {
            var o = ClassifyPreMiRnaTripletSvm(v, minBasePairs: 10);
            Assert.That(o.Select(r => (r.Start, r.End, r.Sequence, r.DotBracket, r.DecisionValue)),
                Is.EqualTo(rna.Select(r => (r.Start, r.End, r.Sequence, r.DotBracket, r.DecisionValue))), v);
        }
    }

    [Test, CancelAfter(120_000)]
    public void FoldMiRnaDuplex_SwappingStrandRoles_KeepsEnergyAndPairs_CaseAndTInvariant()
    {
        var r = new Random(1501);
        int checkedPairs = 0, identical = 0;
        for (int k = 0; k < 20; k++)
        {
            string m = B13HeavyData.Rna(r, 18, 24), t = B13HeavyData.Rna(r, 20, 45);
            var ab = FoldMiRnaDuplex(m, t);
            var ba = FoldMiRnaDuplex(t, m);
            Assert.That(ab is null, Is.EqualTo(ba is null));
            if (ab is null) continue;
            Assert.That(ba!.Value.FreeEnergy, Is.EqualTo(ab.Value.FreeEnergy).Within(1e-9), $"{m} / {t}");
            // The MFE duplex is unique only up to energy ties (a different register / bulge placement of equal ΔG°), so the
            // sourced relation is: the swapped fold is a valid antiparallel duplex of the same energy.
            var swapped = ba.Value.BasePairs.Select(p => (Mi: p.TargetIndex, Tg: p.MiRnaIndex)).OrderBy(p => p.Mi).ToList();
            foreach (var (mi, tg) in swapped) Assert.That(B13HeavyData.CanonicalOrWobble(ab.Value.MiRnaSequence[mi], ab.Value.TargetSequence[tg]));
            for (int i = 1; i < swapped.Count; i++) Assert.That(swapped[i].Tg, Is.LessThan(swapped[i - 1].Tg));
            var direct = ab.Value.BasePairs.OrderBy(p => p.MiRnaIndex).ToList();
            if (swapped.SequenceEqual(direct.Select(p => (p.MiRnaIndex, p.TargetIndex)))) identical++;
            checkedPairs += direct.Count;
            var dna = FoldMiRnaDuplex(B13HeavyData.MixCase(r, B13HeavyData.ToDna(m)), B13HeavyData.ToDna(t).ToLowerInvariant())!.Value;
            Assert.That((dna.FreeEnergy, dna.Structure), Is.EqualTo((ab.Value.FreeEnergy, ab.Value.Structure)));
        }
        Assert.That(checkedPairs, Is.GreaterThan(0));
        Assert.That(identical, Is.GreaterThanOrEqualTo(10), "in the absence of energy ties the swapped fold keeps exactly the same pairs");
    }

    [Test]
    public void FindCenteredSites_UandT_Case_Invariant_OrderStable()
    {
        var r = new Random(1502);
        int seen = 0;
        for (int k = 0; k < 60; k++)
        {
            string mirna = B13HeavyData.Rna(r, 20, 24);
            string plant = new string(B13HeavyData.Complement(mirna[3..15]).Reverse().ToArray());
            string mrna = B13HeavyData.Rna(r, 0, 25) + plant + B13HeavyData.Rna(r, 0, 25) + plant;
            var a = FindCenteredSites(mrna, CreateMiRna("m", mirna)).ToList();
            var b = FindCenteredSites(B13HeavyData.MixCase(r, B13HeavyData.ToDna(mrna)), CreateMiRna("m", B13HeavyData.ToDna(mirna).ToLowerInvariant())).ToList();
            Assert.That(b, Is.EqualTo(a));
            Assert.That(a.Select(s => s.Start), Is.Ordered, "scan order is stable (ascending)");
            seen += a.Count;
        }
        Assert.That(seen, Is.GreaterThan(60));
    }

    [Test, CancelAfter(120_000)]
    public void TargetScanConservation_RowOrderCaseOfReference_And_UnknownSpecies_DoNotChangeBranchLength()
    {
        var r = new Random(1503);
        for (int k = 0; k < 6; k++)
        {
            var aln = B13HeavyData.Alignment(r, B13HeavyData.Let7aSeed, r.Next(3, 9));
            var shuffledOrder = aln.OrderBy(_ => r.Next()).ToDictionary(kv => kv.Key, kv => kv.Value);
            var a = FindTargetScanSiteGroups(B13HeavyData.Let7a, aln);
            var b = FindTargetScanSiteGroups(B13HeavyData.Let7a, shuffledOrder);
            Assert.That(b.Select(g => (g.GroupNumber, g.GroupType, g.Species, g.Sites)).Select(g => (g.GroupNumber, g.GroupType, string.Join(",", g.Species), string.Join(";", g.Sites))),
                Is.EqualTo(a.Select(g => (g.GroupNumber, g.GroupType, string.Join(",", g.Species), string.Join(";", g.Sites)))), "row order of the alignment does not change the groups");

            // DNA alphabet / lower-case aligned rows (T→U; lower case only flags ORF overlap, so keep it upper case here).
            var dna = aln.ToDictionary(kv => kv.Key, kv => B13HeavyData.ToDna(kv.Value));
            Assert.That(FindTargetScanSiteGroups(B13HeavyData.Let7a, dna).SelectMany(g => g.Sites), Is.EqualTo(a.SelectMany(g => g.Sites)));
            Assert.That(FindTargetScanSiteGroups(B13HeavyData.ToDna(B13HeavyData.Let7a).ToLowerInvariant(), aln).SelectMany(g => g.Sites), Is.EqualTo(a.SelectMany(g => g.Sites)),
                "miRNA given as lower-case DNA");

            // F21: an extra species that is not a leaf of the tree changes neither the bin nor any site's branch length.
            var withUnknown = new Dictionary<string, string>(aln) { ["unknown-species"] = aln["9606"] };
            var ra = ScoreTargetScanConservation(B13HeavyData.Let7a, aln, speciesWithMiRna: aln.Keys.ToList());
            var rb = ScoreTargetScanConservation(B13HeavyData.Let7a, withUnknown, speciesWithMiRna: aln.Keys.ToList());
            Assert.That(rb.UtrBin.Bin, Is.EqualTo(ra.UtrBin.Bin));
            Assert.That(rb.Sites.Select(s => (s.Site, s.BranchLength, s.Pct)), Is.EqualTo(ra.Sites.Select(s => (s.Site, s.BranchLength, s.Pct))));
        }
    }

    [Test]
    public void BranchLengthScore_AddingSpecies_NeverDecreases_PermutationInvariant()
    {
        var tree = GetTargetScanGenericTree();
        var leaves = B13HeavyData.TreeSpecies().ToList();
        var r = new Random(1504);
        for (int k = 0; k < 100; k++)
        {
            var set = leaves.OrderBy(_ => r.Next()).Take(r.Next(2, 15)).ToList();
            double full = ComputeBranchLengthScore(tree, set);
            Assert.That(ComputeBranchLengthScore(tree, set.OrderBy(_ => r.Next()).ToList()), Is.EqualTo(full));
            Assert.That(ComputeBranchLengthScore(tree, set.Skip(1).ToList()), Is.LessThanOrEqualTo(full));
            Assert.That(ComputeBranchLengthScore(tree, set.Concat(leaves.Take(3)).ToList()), Is.GreaterThanOrEqualTo(full));
        }
    }

    [Test]
    public void ScoreTargetSiteGrimson_UandT_Case_Invariant_FlankBeyond30nt_DoesNotChangeLocalAu()
    {
        var r = new Random(1505);
        int checkedSites = 0;
        for (int k = 0; k < 40; k++)
        {
            string left = B13HeavyData.Rna(r, 40, 40), right = B13HeavyData.Rna(r, 40, 40);
            string mrna = left + "CUACCUCA" + right;                                     // 8mer for let-7a at 40..47
            var site = FindTargetSites(mrna, Let7).FirstOrDefault(s => s.Start == 40 && s.Type == TargetSiteType.Seed8mer);
            if (site.Type != TargetSiteType.Seed8mer) continue;
            var g = ScoreTargetSiteGrimson(mrna, Let7, site)!.Value;
            checkedSites++;

            var mixed = ScoreTargetSiteGrimson(B13HeavyData.MixCase(r, B13HeavyData.ToDna(mrna)), B13HeavyData.ToDna(B13HeavyData.Let7a).ToLowerInvariant(), site.Start, site.End, site.Type)!.Value;
            Assert.That(mixed, Is.EqualTo(g), "T/U and case invariance");

            // More mRNA on both sides: local-AU window is 30 nt each side, so the AU fraction (and the contributions that
            // depend only on it and on the 3' pairing) is unchanged. The position term uses the distance to the UTR end.
            int addL = r.Next(1, 40), addR = r.Next(1, 40);
            string longer = B13HeavyData.Rna(r, addL, addL) + mrna + B13HeavyData.Rna(r, addR, addR);
            var g2 = ScoreTargetSiteGrimson(longer, B13HeavyData.Let7a, site.Start + addL, site.End + addL, site.Type)!.Value;
            Assert.That(g2.LocalAuFraction, Is.EqualTo(g.LocalAuFraction).Within(1e-12));
            Assert.That(g2.LocalAuContribution, Is.EqualTo(g.LocalAuContribution));
            Assert.That(g2.ThreePrimePairingScore, Is.EqualTo(g.ThreePrimePairingScore));
            Assert.That(g2.SiteTypeContribution, Is.EqualTo(g.SiteTypeContribution));
            Assert.That(g2.LocalAuFraction, Is.InRange(0.0, 1.0));
        }
        Assert.That(checkedSites, Is.GreaterThan(20));
    }

    [Test]
    public void ComputeTa3Utr_UandT_Case_UtrOrder_Invariant_AndTaSpsLookupCaseInsensitive()
    {
        var r = new Random(1506);
        for (int k = 0; k < 30; k++)
        {
            var utrs = Enumerable.Range(0, 4).Select(_ => B13HeavyData.Rna(r, 20, 60) + "CUACCUCA" + B13HeavyData.Rna(r, 10, 40)).ToList();
            double ta = ComputeTa3Utr(Let7, utrs);
            Assert.That(ComputeTa3Utr(Let7, utrs.Select(u => B13HeavyData.MixCase(r, B13HeavyData.ToDna(u))).ToList()), Is.EqualTo(ta));
            Assert.That(ComputeTa3Utr(Let7, utrs.AsEnumerable().Reverse().ToList()), Is.EqualTo(ta));
            Assert.That(ComputeTa3Utr(CreateMiRna("x", B13HeavyData.ToDna(B13HeavyData.Let7a)), utrs), Is.EqualTo(ta));

            string seed = B13HeavyData.Rna(r, 7, 7);
            foreach (var type in new[] { TargetSiteType.Seed8mer, TargetSiteType.Seed7merM8, TargetSiteType.Seed7merA1, TargetSiteType.Seed6mer })
            {
                Assert.That(TryGetTargetScanTaSps(seed, type, out double t1, out double s1), Is.True);
                foreach (string v in new[] { seed.ToLowerInvariant(), B13HeavyData.ToDna(seed), B13HeavyData.MixCase(r, B13HeavyData.ToDna(seed)) })
                {
                    Assert.That(TryGetTargetScanTaSps(v, type, out double t2, out double s2), Is.True);
                    Assert.That((t2, s2), Is.EqualTo((t1, s1)));
                }
            }
        }
    }

    [Test, CancelAfter(120_000)]
    public void Randfold_UandT_AndCase_Invariant_ForFixedSeed()
    {
        string s = B13HeavyData.PreMir21;
        var rna = CalculateRandfoldPValue(s, 6, new Random(4))!.Value;
        foreach (var v in new[] { B13HeavyData.ToDna(s), s.ToLowerInvariant(), B13HeavyData.MixCase(new Random(9), B13HeavyData.ToDna(s)) })
            Assert.That(CalculateRandfoldPValue(v, 6, new Random(4))!.Value, Is.EqualTo(rna), v);
    }

    [Test, CancelAfter(180_000)]
    public void FindPreMiRnaHairpins_Default_UandT_Case_Invariant_Deterministic()
    {
        string seq = "GCA" + B13HeavyData.PreMir21 + "CGU";
        var a = FindPreMiRnaHairpins(seq, 66, 78).ToList();
        Assert.That(a, Is.Not.Empty);
        var b = FindPreMiRnaHairpins(seq, 66, 78).ToList();
        Assert.That(b, Is.EqualTo(a), "deterministic, order stable (parallel scan keeps the sequential order)");
        var c = FindPreMiRnaHairpins(B13HeavyData.MixCase(new Random(5), B13HeavyData.ToDna(seq)), 66, 78).ToList();
        Assert.That(c, Is.EqualTo(a), "T≡U and case invariance");
    }

    // ── Windowed site accessibility (F50) ──────────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void SiteAccessibility_FlanksBeyondWindowPlusMargin2_DoNotMatter_UandT_Case_Invariant()
    {
        var r = new Random(1701);
        for (int k = 0; k < 16; k++)
        {
            string utr = B13HeavyData.Rna(r, 200, 320);
            int u = k % 2 == 0 ? 14 : r.Next(1, 81), end = r.Next(u - 1, utr.Length), start = end - u + 1;
            double p = CalculateSiteAccessibility(utr, start, end);

            // Every window of 80 nt holding the region lies in [end-79, end+80-u]; 2 nt outside a window are still read.
            int first = Math.Max(0, end - 79 - 2), last = Math.Min(utr.Length - 1, end + 80 - u + 2);
            // A 3' tail may only replace existing sequence: after a region near the 3' end it would add windows.
            string tail = end + 80 - u + 2 <= utr.Length - 1 ? B13HeavyData.Rna(r, 0, 120) : "";
            string other = B13HeavyData.Rna(r, first, first) + utr[first..(last + 1)] + tail;
            Assert.That(CalculateSiteAccessibility(other, start, end), Is.EqualTo(p).Within(1e-12), $"u {u} end {end} mutated flanks");
            Assert.That(CalculateSiteAccessibility(utr[first..(last + 1)], start - first, end - first), Is.EqualTo(p).Within(1e-12),
                $"u {u} end {end} cut flanks");

            foreach (var v in new[] { B13HeavyData.ToDna(utr), utr.ToLowerInvariant(), B13HeavyData.MixCase(r, B13HeavyData.ToDna(utr)) })
                Assert.That(CalculateSiteAccessibility(v, start, end), Is.EqualTo(p));
        }
    }

    // ── Window scan flank independence (F51) ───────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void WindowScan_RecordsOfAWindow_DoNotDependOnSequenceOutsideIt()
    {
        var r = new Random(1702);
        int records = 0;
        for (int k = 0; k < 8; k++)
        {
            string s = B13HeavyData.HairpinWithFlanks(r, 0, 8);
            string left = B13HeavyData.Rna(r, 1, 60), right = B13HeavyData.Rna(r, 1, 60);
            var alone = FindPreMiRnaHairpinsByMfe(s, 45, 70, 0.4).ToList();
            var inside = FindPreMiRnaHairpinsByMfe(left + s + right, 45, 70, 0.4)
                .Where(h => h.Start >= left.Length && h.End < left.Length + s.Length)
                .Select(h => h with { Start = h.Start - left.Length, End = h.End - left.Length })
                .ToList();
            Assert.That(inside, Is.EqualTo(alone), $"{left} | {s} | {right}");
            records += alone.Count;
        }
        Assert.That(records, Is.GreaterThan(50));
    }

    // ── ParseNewick whitespace insertion (F52) ─────────────────────────────────────────────
    [Test]
    public void ParseNewick_WhitespaceBetweenTokens_DoesNotChangeTheTree()
    {
        var r = new Random(1703);
        for (int k = 0; k < 400; k++)
        {
            var tokens = B13HeavyData.NewickTokens(r);
            string compact = string.Concat(tokens), spaced = B13HeavyData.SpaceTokens(r, tokens);
            Assert.That(B13HeavyData.TreeSignature(PhylogeneticAnalyzer.ParseNewick(spaced)),
                Is.EqualTo(B13HeavyData.TreeSignature(PhylogeneticAnalyzer.ParseNewick(compact))), spaced);
        }
    }

    // ── Ridge logistic regression (F53): relations of the penalised optimum ────────────────
    [Test, CancelAfter(120_000)]
    public void RidgeLogistic_RowPermutation_Duplication_Invariant_LabelFlipNegates()
    {
        var r = new Random(1704);
        for (int k = 0; k < 40; k++)
        {
            int p = r.Next(1, 5), n = r.Next(10, 50), copies = r.Next(2, 5);
            double lambda = Math.Pow(10, -3 + 3 * r.NextDouble());
            var (x, y) = B13HeavyData.LogisticData(r, n, p + 1);
            var beta = StatisticsHelper.FitLogisticRegressionIrls(x, y, lambda).Coefficients;

            var order = Enumerable.Range(0, n).OrderBy(_ => r.Next()).ToArray();
            Assert.That(Refit(order, lambda), Is.EqualTo(beta).Within(1e-9), $"case {k}: row permutation");
            // the objective uses the MEAN log-likelihood, so replicating every row keeps the optimum
            var replicated = Enumerable.Range(0, n * copies).Select(i => i % n).ToArray();
            Assert.That(Refit(replicated, lambda), Is.EqualTo(beta).Within(1e-9), $"case {k}: duplication x{copies}");
            var flipped = StatisticsHelper.FitLogisticRegressionIrls(x, y.Select(v => 1 - v).ToArray(), lambda).Coefficients;
            Assert.That(flipped, Is.EqualTo(beta.Select(b => -b).ToArray()).Within(1e-9), $"case {k}: label flip");

            double[] Refit(int[] rows, double l)
            {
                var xx = new double[rows.Length, p + 1];
                for (int i = 0; i < rows.Length; i++)
                    for (int j = 0; j <= p; j++) xx[i, j] = x[rows[i], j];
                return StatisticsHelper.FitLogisticRegressionIrls(xx, rows.Select(i => y[i]).ToArray(), l).Coefficients;
            }
        }
    }
    // ── PredictDroshaDicerCleavage (F54) ───────────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void Cleavage_UandT_AndCase_Invariant()
    {
        var r = new Random(1705);
        int predicted = 0;
        for (int k = 0; k < 50; k++)
        {
            string s = k == 0 ? B13HeavyData.PriMir21 : B13HeavyData.HairpinWithFlanks(r);
            // half on the basal junction of the fold, half anywhere (mostly unpaired -> null on every spelling)
            int junction = k % 2 == 0
                ? Math.Max(0, Seqeron.Genomics.Analysis.RnaSecondaryStructure.CalculateMfeStructure(s).DotBracket.IndexOf('('))
                : r.Next(20);
            var dicer = (DicerCountingRule)r.Next(2);
            var drosha = (DroshaCountingRule)r.Next(2);
            var rna = PredictDroshaDicerCleavage(s, junction, null, dicer, drosha);
            if (rna is not null) predicted++;
            foreach (string variant in new[] { B13HeavyData.ToDna(s), B13HeavyData.MixCase(r, s), B13HeavyData.MixCase(r, B13HeavyData.ToDna(s)) })
                Assert.That(PredictDroshaDicerCleavage(variant, junction, null, dicer, drosha), Is.EqualTo(rna), variant);
        }
        Assert.That(predicted, Is.GreaterThan(10));
    }
}
