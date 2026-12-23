// ONCO-IMMUNOGEN-001 — threshold constants and the combined feature record
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Sources: Richman 2019 Cell Syst 9:375 (CDN < 50 nM, ADN DAI > 10, IEDB > 0.9, dissimilarity > 0.75, binders < 500 nM);
//          Wells 2020 Cell 183:818 (agretopicity < 0.1 or foreignness > 1e-16); Luksza 2017; Bjerregaard 2017.

using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_Evaluate_Tests
{
    private static readonly string[] SingleEpitope = { "GILGFVFTL" };
    private const string Mutant = "GILGFVFTL";   // identical to the epitope: foreignness 1 (R of a score of 45 >> a = 26)
    private const string WildType = "GALGFVFTL"; // mutation at position 2, hydrophobic WT residue A

    // M19 — every threshold constant equals its published value.
    [Test]
    public void ThresholdConstants_MatchPublishedValues()
    {
        Assert.That(NeoantigenImmunogenicity.LukszaA, Is.EqualTo(26.0), "Luksza 2017 / Wells 2020");
        Assert.That(NeoantigenImmunogenicity.LukszaK, Is.EqualTo(4.86936), "NeoPredPipe / antigen.garnish code default");
        Assert.That(NeoantigenImmunogenicity.SelfDissimilarityA, Is.EqualTo(32.0), "Richman 2019");
        Assert.That(NeoantigenImmunogenicity.MinSelfAlignmentLength, Is.EqualTo(6), "Richman 2019");
        Assert.That(NeoantigenImmunogenicity.AmplitudePseudocount, Is.EqualTo(0.0003), "Luksza 2017");
        Assert.That(NeoantigenImmunogenicity.HydrophobicResidues, Is.EqualTo("AILMFWYV"), "NeoPredPipe");
        Assert.That(NeoantigenImmunogenicity.ShenPeptideBeta, Is.EqualTo(0.11387), "Shen 2012 eq. 10");
        Assert.That(NeoantigenImmunogenicity.ClassicalNeoantigenAffinityNm, Is.EqualTo(50.0), "Richman 2019 CDN");
        Assert.That(NeoantigenImmunogenicity.NeoantigenBinderAffinityNm, Is.EqualTo(500.0), "Luksza 2017, Richman 2019");
        Assert.That(NeoantigenImmunogenicity.AlternativelyDefinedDai, Is.EqualTo(10.0), "Richman 2019 ADN");
        Assert.That(NeoantigenImmunogenicity.IedbHighScore, Is.EqualTo(0.9), "Richman 2019");
        Assert.That(NeoantigenImmunogenicity.HighDissimilarity, Is.EqualTo(0.75), "Richman 2019");
        Assert.That(NeoantigenImmunogenicity.RecognizedAgretopicityBelow, Is.EqualTo(0.1), "Wells 2020");
        Assert.That(NeoantigenImmunogenicity.RecognizedForeignnessAbove, Is.EqualTo(1e-16), "Wells 2020");
        Assert.That(NeoantigenImmunogenicity.ImprovedBindingRankRatio, Is.EqualTo(1.2), "Bjerregaard 2017");
    }

    // M20 — worked example: mutant 50 nM, wild type 5000 nM, epitope-like, no self-proteome.
    [Test]
    public void Evaluate_WorkedExample_FlagsAndFeatures()
    {
        var f = NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 50, 5000, SingleEpitope);

        Assert.That(f.MutantPeptide, Is.EqualTo(Mutant));
        Assert.That(f.WildTypePeptide, Is.EqualTo(WildType));
        Assert.That(f.MutantAffinityNm, Is.EqualTo(50.0));
        Assert.That(f.WildTypeAffinityNm, Is.EqualTo(5000.0));
        Assert.That(f.Agretopicity, Is.EqualTo(0.01).Within(1e-15), "50/5000 (Wells 2020)");
        Assert.That(f.MhcAmplitude, Is.EqualTo(40.0).Within(1e-12), "100/2.5 (Evidence hand computation)");
        Assert.That(f.DifferentialAgretopicityLog, Is.EqualTo(Math.Log(100.0)).Within(1e-12), "ln(Kd_wt/Kd_mut)");
        Assert.That(f.Foreignness, Is.EqualTo(1.0).Within(1e-12), "score 45 > a");
        Assert.That(f.DissimilarityToSelf, Is.Null, "no self sequences supplied");
        Assert.That(f.KernelSimilarityToWildType, Is.EqualTo(0.9736218317867922).Within(1e-9), "oracle shen_kernel GILGFVFTL/GALGFVFTL");
        Assert.That(f.AnchorExcluded, Is.False, "WT A at position 2 is hydrophobic");
        Assert.That(f.IsClassicalNeoantigen, Is.False, "50 nM is not < 50 (Richman 2019 CDN)");
        Assert.That(f.IsAlternativelyDefinedNeoantigen, Is.True, "A = 40 > 10 and 50 < 500");
        Assert.That(f.IsIedbHigh, Is.True, "foreignness 1 > 0.9");
        Assert.That(f.IsHighDissimilarity, Is.False, "no self-proteome -> no call");
        Assert.That(f.IsTeslaRecognized, Is.True, "agretopicity 0.01 < 0.1 (Wells 2020)");
    }

    [Test]
    public void Evaluate_MutantBelow50nM_IsClassicalNeoantigen()
    {
        Assert.That(NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 49.99, 5000, SingleEpitope).IsClassicalNeoantigen, Is.True, "CDN: affinity < 50 nM");
    }

    // M21 — TESLA recognition is an inclusive OR with strict inequalities. Foreignness is controlled with single epitopes:
    // "CC" (BLOSUM62 C-C 9 + 9 = 18) gives R = e^(-4.86936 x 8) = 1.2e-17; "WH" (11 + 8 = 19) gives e^(-4.86936 x 7) = 1.5e-15.
    [Test]
    public void Evaluate_TeslaRecognition_IsOrOfAgretopicityAndForeignness()
    {
        var low = NeoantigenImmunogenicity.Evaluate("CCAAAAAAA", "CCAAAAAAL", 250, 500, new[] { "CC" });
        Assert.That(low.Foreignness, Is.EqualTo(Math.Exp(-4.86936 * 8)).Within(1e-17), "R = e^(-k x 8)/(1 + e^(-k x 8)) ~ 1.2e-17");
        Assert.That(low.Agretopicity, Is.EqualTo(0.5).Within(1e-15));
        Assert.That(low.IsTeslaRecognized, Is.False, "agretopicity 0.5 >= 0.1 and foreignness 1.2e-17 <= 1e-16 (Wells 2020)");

        var agre = NeoantigenImmunogenicity.Evaluate("CCAAAAAAA", "CCAAAAAAL", 25, 500, new[] { "CC" });
        Assert.That(agre.Agretopicity, Is.EqualTo(0.05).Within(1e-15));
        Assert.That(agre.IsTeslaRecognized, Is.True, "agretopicity 0.05 < 0.1");

        var foreign = NeoantigenImmunogenicity.Evaluate("WHAAAAAAA", "WHAAAAAAL", 250, 500, new[] { "WH" });
        Assert.That(foreign.Foreignness, Is.EqualTo(Math.Exp(-4.86936 * 7)).Within(1e-16), "~1.5e-15");
        Assert.That(foreign.IsTeslaRecognized, Is.True, "foreignness 1.5e-15 > 1e-16");

        var boundary = NeoantigenImmunogenicity.Evaluate("CCAAAAAAA", "CCAAAAAAL", 50, 500, new[] { "CC" });
        Assert.That(boundary.Agretopicity, Is.EqualTo(0.1).Within(1e-15));
        Assert.That(boundary.IsTeslaRecognized, Is.False, "agretopicity must be strictly below 0.1");
    }

    // M22 — binder gate: mutant 600 nM.
    [Test]
    public void Evaluate_MutantAbove500nM_BinderGatedFlagsFalse_TeslaUnaffected()
    {
        var f = NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 600, 60000, SingleEpitope, selfSequences: Array.Empty<string>());
        Assert.That(f.Foreignness, Is.EqualTo(1.0).Within(1e-12));
        Assert.That(f.DissimilarityToSelf, Is.EqualTo(1.0), "empty self set -> 1 > 0.75");
        Assert.That(f.IsIedbHigh, Is.False, "600 nM is not a binder (500 nM for all except CDNs, Richman 2019)");
        Assert.That(f.IsHighDissimilarity, Is.False, "binder gate");
        Assert.That(f.IsAlternativelyDefinedNeoantigen, Is.False, "binder gate; also A <= 1/(0.0003 x 600) = 5.6 < 10");
        Assert.That(f.IsClassicalNeoantigen, Is.False);
        Assert.That(f.IsTeslaRecognized, Is.True, "agretopicity 0.01 < 0.1: a property of the peptide, no binder gate (Wells 2020)");
    }

    [Test]
    public void Evaluate_BinderBoundary_499Passes_500Fails()
    {
        Assert.That(NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 499, 499000, SingleEpitope).IsIedbHigh, Is.True, "binders are below 500 nM");
        Assert.That(NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 500, 500000, SingleEpitope).IsIedbHigh, Is.False);
    }

    [Test]
    public void Evaluate_WithSelfSequences_HighDissimilarityFlag()
    {
        var far = NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 100, 5000, SingleEpitope, new[] { "HHHHHHHHHH" });
        Assert.That(far.DissimilarityToSelf, Is.EqualTo(1.0));
        Assert.That(far.IsHighDissimilarity, Is.True, "1 > 0.75 and binder");
        var near = NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 100, 5000, SingleEpitope, new[] { "AAGILGFVFTLAA" });
        Assert.That(near.DissimilarityToSelf, Is.LessThan(1e-6), "best self score 45 >> a = 32");
        Assert.That(near.IsHighDissimilarity, Is.False);
    }

    // S11 — null handling.
    [Test]
    public void Evaluate_NullArguments()
    {
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 50, 5000, null!));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.Evaluate(null!, WildType, 50, 5000, SingleEpitope));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.Evaluate(Mutant, null!, 50, 5000, SingleEpitope));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 0, 5000, SingleEpitope));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Evaluate(Mutant, WildType, 50, double.NaN, SingleEpitope));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Evaluate(Mutant, Mutant, 50, 5000, SingleEpitope), "identical peptides carry no mutation (anchor rule input contract)");
    }

    [Test]
    public void Evaluate_AnchorExcludedFlag_FollowsAnchorRule()
    {
        var f = NeoantigenImmunogenicity.Evaluate("GALGFVFTL", "GDLGFVFTL", 50, 5000, SingleEpitope);
        Assert.That(f.AnchorExcluded, Is.True, "WT D at position 2 (Luksza 2017)");
    }
}
