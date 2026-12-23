// EPIGEN-CHROM-001 / DISORDER-REGION-001 / DISORDER-MORF-001 — audit A14 + A15: sourced replacements of unsourced policy values.
// A14.1 imprinting: Court et al. 2014 Genome Res 24:554 (>= 3 consecutive probes, mean |Δβ| > 0.3; normal tissue between the parental
//        values and within 0.25-0.75; PMC3975056 Methods) and Akbari et al. 2022 eLife 11:e77898 (|Δ| > 0.20).
// A14.2 accessibility: MACS bdgpeakcall emits narrowPeak; NearbyGenes uses the AnnotateDMRs overlap rule.
// A15   chromatin state: Roadmap 18-/15-state ChromHMM models; oracle = independent numpy decode of the model files
//        (stationary prior = leading left eigenvector of the transition matrix, Bernoulli emissions), collapsed by the documented rules.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using ChromatinState = EpigeneticsAnalyzer.ChromatinState;

[TestFixture]
public class EpigeneticsAnalyzer_PolicyValues_Tests
{
    #region A14.1 imprinting criteria

    [Test]
    public void Akbari2022Delta_ReportsDeltaAboveTwentyPercent_ScoreIsAbsDelta_HasDmrTrue()
    {
        var genes = new[]
        {
            ("UP", 0, 10, 0.75, 0.5),       // Δ = +0.25 > 0.20 → maternal
            ("DOWN", 0, 10, 0.125, 0.5),    // Δ = -0.375 → paternal
            ("SMALL", 0, 10, 0.625, 0.5),   // Δ = 0.125 ≤ 0.20 → not imprinted
            ("FLAT", 0, 10, 0.5, 0.5)
        };
        var r = EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(genes, EpigeneticsAnalyzer.ImprintingCriterion.Akbari2022Delta).ToList();
        Assert.That(r.Select(g => g.GeneId), Is.EqualTo(new[] { "UP", "DOWN" }));
        Assert.That(r[0].ImprintingScore, Is.EqualTo(0.25));
        Assert.That(r[0].ParentalOrigin, Is.EqualTo("Maternal"));
        Assert.That(r[1].ImprintingScore, Is.EqualTo(0.375));
        Assert.That(r[1].ParentalOrigin, Is.EqualTo("Paternal"));
        Assert.That(r.All(g => g.HasDMR), Is.True);
    }

    [Test]
    public void Court2014_RequiresThreeProbesAndDeltaAboveThirtyPercent()
    {
        var genes = new[]
        {
            ("OK3", 0, 10, 0.875, 0.5, 3),     // Δ 0.375 > 0.3, 3 probes → reported
            ("TWO", 0, 10, 0.875, 0.5, 2),     // only 2 probes
            ("LOW", 0, 10, 0.75, 0.5, 9),      // Δ 0.25 ≤ 0.3
            ("PAT", 0, 10, 0.25, 0.75, 4),     // Δ 0.5, paternal-methylated
        };
        var r = EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(genes).ToList();      // default Court2014
        Assert.That(r.Select(g => g.GeneId), Is.EqualTo(new[] { "OK3", "PAT" }));
        Assert.That(r.Select(g => g.ImprintingScore), Is.EqualTo(new[] { 0.375, 0.5 }));
        Assert.That(r[1].ParentalOrigin, Is.EqualTo("Paternal"));
        Assert.That(EpigeneticsAnalyzer.CourtMinProbes, Is.EqualTo(3));
    }

    [Test]
    public void Court2014_NormalTissueConditions_BetweenParentalValuesAndWithinIntermediateRange()
    {
        var genes = new[]
        {
            ("INSIDE", 0, 10, 0.875, 0.25, 3),
            ("ABOVEPAR", 0, 10, 0.875, 0.25, 3),      // normal 0.9 above both parental values
            ("TOOHIGH", 0, 10, 0.875, 0.25, 3),       // normal 0.8 between, but outside 0.25-0.75
            ("NONORMAL", 0, 10, 0.875, 0.25, 3),      // no normal supplied → condition not applied
        };
        var normal = new Dictionary<string, double> { ["INSIDE"] = 0.5, ["ABOVEPAR"] = 0.9, ["TOOHIGH"] = 0.8 };
        var r = EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(genes, EpigeneticsAnalyzer.ImprintingCriterion.Court2014, normal);
        Assert.That(r.Select(g => g.GeneId), Is.EqualTo(new[] { "INSIDE", "NONORMAL" }));
    }

    [Test]
    public void SourcedImprinting_Validation()
    {
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(
            new[] { ("G", 0, 1, 0.9, 0.1) }, EpigeneticsAnalyzer.ImprintingCriterion.Court2014));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(
            new[] { ("G", 0, 1, 1.5, 0.1) }, EpigeneticsAnalyzer.ImprintingCriterion.Akbari2022Delta).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(
            new[] { ("G", 0, 1, 0.9, 0.1, -1) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesByCriterion(
            new[] { ("G", 0, 1, 0.9, 0.1, 3) }, (EpigeneticsAnalyzer.ImprintingCriterion)99));
    }

    [Test]
    public void LegacyOverload_KeepsDeclaredPolicyFormulas()
    {
        var g = EpigeneticsAnalyzer.PredictImprintedGenes(new[] { ("G", 0, 10, 0.9, 0.1) }).Single();
        Assert.That(g.ImprintingScore, Is.EqualTo(0.8 / 1.01).Within(1e-12));   // legacy relative score
        Assert.That(g.HasDMR, Is.True);
    }

    #endregion

    #region A14.2 accessibility

    private static IEnumerable<(int, double)> Plateau(int from, int to, double v) => Enumerable.Range(from, to - from).Select(p => (p, v));

    [Test]
    public void PeakType_IsNarrowPeakForEveryScore_NotAScoreTier()
    {
        var signal = Plateau(1000, 1200, 0.9).Concat(Plateau(5000, 5200, 0.55));
        var regions = EpigeneticsAnalyzer.FindAccessibleRegions(signal, 0.5, 100, 50).ToList();
        Assert.That(regions, Has.Count.EqualTo(2));
        Assert.That(regions.Select(r => r.PeakType), Is.All.EqualTo("narrowPeak"));
        Assert.That(regions.Select(r => r.AccessibilityScore), Is.EqualTo(new[] { 0.9, 0.55 }));
    }

    [Test]
    public void NearbyGenes_ListsOverlappingFeaturesInInputOrder_WithAnnotateDmrsRule()
    {
        var signal = Plateau(1000, 1200, 0.9).ToList();          // peak [1000, 1199]
        var genes = new[]
        {
            new EpigeneticsAnalyzer.GeneAnnotation("A", 900, 1001),   // overlaps (feature end 1001 > 1000)
            new EpigeneticsAnalyzer.GeneAnnotation("B", 1000, 1100),
            new EpigeneticsAnalyzer.GeneAnnotation("C", 1199, 1300),  // feature start == peak end → overlaps
            new EpigeneticsAnalyzer.GeneAnnotation("D", 900, 1000),   // half-open end == peak start → no overlap
            new EpigeneticsAnalyzer.GeneAnnotation("E", 1200, 1300),  // starts after the last base → no overlap
        };
        var r = EpigeneticsAnalyzer.FindAccessibleRegions(signal, 0.5, 100, 50, 1, genes).Single();
        Assert.That(r.NearbyGenes, Is.EqualTo(new[] { "A", "B", "C" }));
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(signal, 0.5, 100, 50).Single().NearbyGenes, Is.Empty);
    }

    #endregion

    #region A15 chromatin state: Roadmap models

    private static readonly string[] Roadmap18Oracle =
        ("LS AP WE AP AE AP AE AP TX AE AE AP AE AP AE AE RP BP BE BP RP AP BE BP RP BP BE BP AE AP AE BP " +
         "ZN ZN WE AP ZN AP AE AP ZN ZN AE AE ZN AE AE AE RP BP BE BP BE BP BE BP ZN ZN BE BP ZN BP AE BP").Split(' ');

    private static readonly string[] Roadmap15Oracle =
        "LS AP WE AP TX TX WE TX RP BP BE BP RP BP BE BP HC ZN WE AP ZN ZN ZN ZN RP BP BE BP ZN ZN ZN BP".Split(' ');

    private static ChromatinState Abbr(string a) => a switch
    {
        "AP" => ChromatinState.ActivePromoter, "TX" => ChromatinState.Transcribed, "AE" => ChromatinState.ActiveEnhancer,
        "WE" => ChromatinState.WeakEnhancer, "ZN" => ChromatinState.ZnfRepeats, "HC" => ChromatinState.Heterochromatin,
        "BP" => ChromatinState.BivalentPromoter, "BE" => ChromatinState.BivalentEnhancer, "RP" => ChromatinState.Repressed,
        "LS" => ChromatinState.LowSignal, _ => throw new ArgumentException(a)
    };

    // Bit order (low → high): H3K4me3, H3K4me1, H3K27ac, H3K36me3, H3K27me3, H3K9me3.
    [Test]
    public void Roadmap18_AllSixtyFourPatterns_MatchIndependentNumpyDecode()
    {
        for (int mask = 0; mask < 64; mask++)
        {
            double V(int bit) => (mask >> bit & 1) == 1 ? 0.9 : 0.0;
            var state = EpigeneticsAnalyzer.PredictChromatinState(V(0), V(1), V(2), V(3), V(4), V(5), method: EpigeneticsAnalyzer.ChromatinStateMethod.Roadmap18);
            Assert.That(state, Is.EqualTo(Abbr(Roadmap18Oracle[mask])), $"mask {mask}");
        }
    }

    // Bit order (low → high): H3K4me3, H3K4me1, H3K36me3, H3K27me3, H3K9me3 (H3K27ac must be ignored by the 15-state model).
    [Test]
    public void Roadmap15_AllThirtyTwoPatterns_MatchIndependentNumpyDecode_AndIgnoreH3K27ac()
    {
        for (int mask = 0; mask < 32; mask++)
        {
            double V(int bit) => (mask >> bit & 1) == 1 ? 0.9 : 0.0;
            var m15 = EpigeneticsAnalyzer.ChromatinStateMethod.Roadmap15;
            var without = EpigeneticsAnalyzer.PredictChromatinState(V(0), V(1), 0.0, V(2), V(3), V(4), method: m15);
            var with = EpigeneticsAnalyzer.PredictChromatinState(V(0), V(1), 0.9, V(2), V(3), V(4), method: m15);
            Assert.That(without, Is.EqualTo(Abbr(Roadmap15Oracle[mask])), $"mask {mask}");
            Assert.That(with, Is.EqualTo(without), $"H3K27ac must not matter, mask {mask}");
        }
    }

    [Test]
    public void SignatureTable_RemainsAvailable_AndAgreesWithRoadmap18On39Of64Patterns()
    {
        int agree = 0;
        for (int mask = 0; mask < 64; mask++)
        {
            double V(int bit) => (mask >> bit & 1) == 1 ? 0.9 : 0.0;
            var table = EpigeneticsAnalyzer.PredictChromatinState(V(0), V(1), V(2), V(3), V(4), V(5), method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable);
            if (table == Abbr(Roadmap18Oracle[mask])) agree++;
        }

        Assert.That(agree, Is.EqualTo(39));
    }

    [Test]
    public void DefaultMethod_IsRoadmap18()
    {
        Assert.That(EpigeneticsAnalyzer.PredictChromatinState(0, 0, 0, 0, 0, 0.9), Is.EqualTo(ChromatinState.ZnfRepeats));
        Assert.That(EpigeneticsAnalyzer.PredictChromatinState(0, 0, 0, 0, 0, 0.9, method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable), Is.EqualTo(ChromatinState.Heterochromatin));
    }

    [Test]
    public void Roadmap15_SingleLocusPosteriors_MatchNumpy()
    {
        var het = EpigeneticsAnalyzer.PredictRoadmap15ChromatinState(0, 0, 0, 0, 1);
        Assert.That(het.Mnemonic, Is.EqualTo("Het"));
        Assert.That(het.Posterior, Is.EqualTo(0.742221).Within(1e-6));
        var quies = EpigeneticsAnalyzer.PredictRoadmap15ChromatinState(0, 0, 0, 0, 0);
        Assert.That(quies.Mnemonic, Is.EqualTo("Quies"));
        Assert.That(quies.Posterior, Is.EqualTo(0.7264289318774744).Within(1e-9));
    }

    [TestCase("H3K4me3", ChromatinState.ActivePromoter, ChromatinState.ActivePromoter, ChromatinState.ActivePromoter)]
    [TestCase("H3K4me1", ChromatinState.WeakEnhancer, ChromatinState.WeakEnhancer, ChromatinState.WeakEnhancer)]
    [TestCase("H3K27ac", ChromatinState.ActiveEnhancer, ChromatinState.ActiveEnhancer, ChromatinState.LowSignal)]
    [TestCase("H3K36me3", ChromatinState.Transcribed, ChromatinState.Transcribed, ChromatinState.Transcribed)]
    [TestCase("H3K27me3", ChromatinState.Repressed, ChromatinState.Repressed, ChromatinState.Repressed)]
    [TestCase("H3K9me3", ChromatinState.Heterochromatin, ChromatinState.ZnfRepeats, ChromatinState.Heterochromatin)]
    [TestCase("H3K9ac", ChromatinState.ActivePromoter, ChromatinState.LowSignal, ChromatinState.LowSignal)]
    public void AnnotateHistoneModifications_SingleMark_ByMethod(string mark, ChromatinState table, ChromatinState r18, ChromatinState r15)
    {
        // numpy: single H3K27ac → EnhA2, H3K27me3 → ReprPC, H3K36me3 → Tx, H3K4me1 → EnhWk, H3K4me3 → TssFlnk, H3K9me3 → ZNF/Rpts (18);
        //        15-state: ReprPC, Tx, Enh, TssA, Het; H3K27ac / H3K9ac are not marks of the 15-state model, H3K9ac not of the 18-state one.
        var input = new[] { (0, 100, mark, 0.9) };
        Assert.That(Annotate(input, EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable), Is.EqualTo(table));
        Assert.That(Annotate(input, EpigeneticsAnalyzer.ChromatinStateMethod.Roadmap18), Is.EqualTo(r18));
        Assert.That(Annotate(input, EpigeneticsAnalyzer.ChromatinStateMethod.Roadmap15), Is.EqualTo(r15));
        // Default = Roadmap18; a signal below the presence threshold is an absent mark → Quies/LowSignal under every method.
        Assert.That(EpigeneticsAnalyzer.AnnotateHistoneModifications(input).Single().PredictedState, Is.EqualTo(r18));
        var weak = new[] { (0, 100, mark, 0.1) };
        foreach (var m in Enum.GetValues<EpigeneticsAnalyzer.ChromatinStateMethod>())
            Assert.That(Annotate(weak, m), Is.EqualTo(ChromatinState.LowSignal), m.ToString());
    }

    private static ChromatinState Annotate((int, int, string, double)[] input, EpigeneticsAnalyzer.ChromatinStateMethod method) =>
        EpigeneticsAnalyzer.AnnotateHistoneModifications(input, method: method).Single().PredictedState;

    [Test]
    public void CollapseRoadmap15Mnemonic_CoversEveryModelState_AndRejectsOthers()
    {
        foreach (string name in EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks.StateNames)
            Assert.DoesNotThrow(() => EpigeneticsAnalyzer.CollapseRoadmap15Mnemonic(name), name);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CollapseRoadmap15Mnemonic("TssFlnk"));   // 18-state-only mnemonic
    }

    [Test]
    public void UnknownMethod_IsRejected()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            EpigeneticsAnalyzer.PredictChromatinState(0, 0, 0, 0, 0, 0, method: (EpigeneticsAnalyzer.ChromatinStateMethod)42));
    }

    #endregion
}
