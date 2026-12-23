// ONCO-MHC-001 — MHC-Peptide Binding (classification + matrix-based prediction)
// Evidence: docs/Evidence/ONCO-MHC-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-MHC-001.md
// Source: Reynisson B et al. (2020). NetMHCpan-4.1. Nucleic Acids Res 48(W1):W449-W454.
//         https://doi.org/10.1093/nar/gkaa379  (class I %Rank SB<0.5/WB<2; class II SB<2/WB<10; class I len 8-14)
//         Sette A et al. (1994). J Immunol 153(12):5586-92. PMID 7527444  (IC50 ~500 nM, preferably 50 nM)
//         IEDB threshold help: <50 nM high, <500 nM intermediate. IEDB class II tool desc: length 13-25.
//         Parker KC, Bednarek MA, Coligan JE (1994). J Immunol 152(1):163-175. PMID 8254189 + BIMAS scoring docs
//           (BIMAS: T1/2 = finalConstant * product-of-coefficients; unlisted residue coefficient = 1.0).
//         Peters B, Sette A (2005). BMC Bioinformatics 6:132. https://doi.org/10.1186/1471-2105-6-132
//           (SMM = additive position-specific sum + offset, fitted to log(IC50)) and the IEDB mhc_i reference
//           implementation (IEDB_MHC_I-3.1.7 src/seqpredictor.py, class SMMMatrix: score = offset + sum(mat[aa][pos]);
//           IC50 = math.pow(10, score), unit "IC50 (nM)"; matrix text file: "NumCols: L", 20 residue rows, offset).
//
// Expected categories below are derived from the cited cutoffs (strict "<"), NOT from running the code:
//   IC50 (nM): Strong < 50, Weak < 500, else NonBinder.
//   %Rank class I: Strong < 0.5, Weak < 2.  class II: Strong < 2, Weak < 10.
//   Length: class I 8-14 inclusive (NetMHCpan-4.1 window); class II 13-25 inclusive.
// Prediction expected values are computed independently from the published rules:
//   SMM: IC50 = 10^(offset + sum) (IEDB SMM)  =>  score 0 -> 1 nM, 1 -> 10, 2 -> 100, 2.5 -> sqrt(1e5) = 316.2277660168.
//        Real HLA-A*02:01 9-mer IEDB matrix (not redistributed) scores SLYNTVATL 1.70711, SYFPEITHI 3.46711,
//        GILGFVFTL 1.68711 -> IEDB web API (method=smm) reports 50.95 / 2931.64 / 48.65 nM (2026-12-23).
//        tools/review/oracles/B26/mhc_smm_oracle.py reproduces the IEDB code verbatim for the synthetic matrix below.
//   BIMAS: T1/2 = finalConstant * product of per-position coefficients (missing residue = 1.0).

using MhcClass = Seqeron.Genomics.Oncology.OncologyAnalyzer.MhcClass;
using BindingStrength = Seqeron.Genomics.Oncology.OncologyAnalyzer.BindingStrength;
using PmhcScoringMatrix = Seqeron.Genomics.Oncology.OncologyAnalyzer.PmhcScoringMatrix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ClassifyMhcBinding_Tests
{
    #region ClassifyBindingAffinity

    // M1 — IC50 10 nM < 50 ⇒ Strong (IEDB <50 high affinity; Sette 1994).
    [Test]
    public void ClassifyBindingAffinity_TenNm_ReturnsStrong()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(10.0), Is.EqualTo(BindingStrength.Strong),
            "IC50 10 nM is below the 50 nM high-affinity cutoff ⇒ Strong (IEDB; Sette 1994).");
    }

    // M2 — IC50 exactly 50 nM: strict "<" ⇒ NOT strong ⇒ Weak (50 < 500).
    [Test]
    public void ClassifyBindingAffinity_FiftyNmBoundary_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(50.0), Is.EqualTo(BindingStrength.Weak),
            "IEDB states '<50 nM' (strict): 50 nM is not strong; 50 < 500 ⇒ Weak.");
    }

    // M3 — IC50 200 nM < 500 ⇒ Weak (intermediate affinity, IEDB).
    [Test]
    public void ClassifyBindingAffinity_TwoHundredNm_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(200.0), Is.EqualTo(BindingStrength.Weak),
            "IC50 200 nM is in [50,500) ⇒ Weak (IEDB '<500 nM intermediate affinity').");
    }

    // M4 — IC50 exactly 500 nM: strict "<" ⇒ NOT weak ⇒ NonBinder (Roomp 2010 demarcation).
    [Test]
    public void ClassifyBindingAffinity_FiveHundredNmBoundary_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(500.0), Is.EqualTo(BindingStrength.NonBinder),
            "IEDB '<500 nM' (strict): 500 nM is not a binder ⇒ NonBinder (Roomp 2010 binder demarcation).");
    }

    // M5 — IC50 1000 nM ≥ 500 ⇒ NonBinder.
    [Test]
    public void ClassifyBindingAffinity_ThousandNm_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(1000.0), Is.EqualTo(BindingStrength.NonBinder),
            "IC50 1000 nM is above the 500 nM weak cutoff ⇒ NonBinder.");
    }

    // S1 — IC50 must be > 0 (positive concentration; Registry invariant IC50 > 0).
    [Test]
    public void ClassifyBindingAffinity_ZeroOrNegative_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBindingAffinity(0.0),
                "IC50 = 0 is not a positive concentration (invariant IC50 > 0).");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBindingAffinity(-1.0),
                "IC50 < 0 is not a positive concentration.");
        });
    }

    // S2 — IC50 must be finite.
    [Test]
    public void ClassifyBindingAffinity_NonFinite_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBindingAffinity(double.NaN),
                "NaN IC50 is invalid.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.ClassifyBindingAffinity(double.PositiveInfinity),
                "Infinite IC50 is invalid.");
        });
    }

    #endregion

    #region ClassifyBindingRank

    // M6 — class I %Rank 0.4 < 0.5 ⇒ Strong (Reynisson 2020).
    [Test]
    public void ClassifyBindingRank_ClassIPointFour_ReturnsStrong()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(0.4, MhcClass.ClassI), Is.EqualTo(BindingStrength.Strong),
            "Class I %Rank 0.4 < 0.5 ⇒ Strong (Reynisson 2020 '%Rank < 0.5% ... for SBs').");
    }

    // M7 — class I %Rank exactly 0.5: strict "<" ⇒ Weak (0.5 < 2).
    [Test]
    public void ClassifyBindingRank_ClassIHalfBoundary_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(0.5, MhcClass.ClassI), Is.EqualTo(BindingStrength.Weak),
            "Reynisson '%Rank < 0.5%' (strict): 0.5 is not strong; 0.5 < 2 ⇒ Weak.");
    }

    // M8 — class I %Rank 1.0 < 2 ⇒ Weak.
    [Test]
    public void ClassifyBindingRank_ClassIOne_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(1.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.Weak),
            "Class I %Rank 1.0 is in [0.5,2) ⇒ Weak (Reynisson 2020 '%Rank < 2% ... for WBs').");
    }

    // M9 — class I %Rank exactly 2.0: strict "<" ⇒ NonBinder.
    [Test]
    public void ClassifyBindingRank_ClassITwoBoundary_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(2.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.NonBinder),
            "Reynisson '%Rank < 2%' (strict): 2.0 is not a weak binder ⇒ NonBinder.");
    }

    // M10 — class I %Rank 5.0 ⇒ NonBinder.
    [Test]
    public void ClassifyBindingRank_ClassIFive_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(5.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.NonBinder),
            "Class I %Rank 5.0 ≥ 2 ⇒ NonBinder.");
    }

    // M11 — class II %Rank 1.5 < 2 ⇒ Strong (Reynisson 2020 class II SB < 2).
    [Test]
    public void ClassifyBindingRank_ClassIIOnePointFive_ReturnsStrong()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(1.5, MhcClass.ClassII), Is.EqualTo(BindingStrength.Strong),
            "Class II %Rank 1.5 < 2 ⇒ Strong (Reynisson 2020 '%Rank < 2% ... for SBs ... class II').");
    }

    // M11b — class II %Rank exactly 2.0 (strong-cutoff boundary): strict "<" ⇒ NOT strong ⇒ Weak (2.0 < 10).
    [Test]
    public void ClassifyBindingRank_ClassIITwoBoundary_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(2.0, MhcClass.ClassII), Is.EqualTo(BindingStrength.Weak),
            "Reynisson 2020 class II '%Rank < 2%' (strict): 2.0 is not strong; 2.0 < 10 ⇒ Weak.");
    }

    // M12 — class II %Rank exactly 10.0: strict "<" ⇒ NonBinder.
    [Test]
    public void ClassifyBindingRank_ClassIITenBoundary_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(10.0, MhcClass.ClassII), Is.EqualTo(BindingStrength.NonBinder),
            "Reynisson '%Rank < 10%' (strict): 10.0 is not a class II weak binder ⇒ NonBinder.");
    }

    // M13 — class II %Rank 5.0 in [2,10) ⇒ Weak.
    [Test]
    public void ClassifyBindingRank_ClassIIFive_ReturnsWeak()
    {
        Assert.That(OncologyAnalyzer.ClassifyBindingRank(5.0, MhcClass.ClassII), Is.EqualTo(BindingStrength.Weak),
            "Class II %Rank 5.0 is in [2,10) ⇒ Weak (Reynisson 2020 class II WB < 10).");
    }

    // S3 — %Rank must lie in [0,100].
    [Test]
    public void ClassifyBindingRank_OutOfPercentileRange_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.ClassifyBindingRank(-0.1, MhcClass.ClassI),
                "%Rank < 0 is not a valid percentile.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.ClassifyBindingRank(100.1, MhcClass.ClassI),
                "%Rank > 100 is not a valid percentile.");
        });
    }

    // S4 — %Rank NaN rejected.
    [Test]
    public void ClassifyBindingRank_NaN_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.ClassifyBindingRank(double.NaN, MhcClass.ClassII),
            "NaN %Rank is invalid.");
    }

    // C1 — monotonicity of class I %Rank classification (INV-3): strength is non-increasing as %Rank rises.
    [Test]
    public void ClassifyBindingRank_ClassI_IsMonotoneInRank()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(0.1, MhcClass.ClassI), Is.EqualTo(BindingStrength.Strong),
                "0.1 < 0.5 ⇒ Strong.");
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(0.5, MhcClass.ClassI), Is.EqualTo(BindingStrength.Weak),
                "0.5 boundary ⇒ Weak (strict <).");
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(1.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.Weak),
                "1.0 ⇒ Weak.");
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(2.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.NonBinder),
                "2.0 boundary ⇒ NonBinder (strict <).");
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(3.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.NonBinder),
                "3.0 ⇒ NonBinder.");
        });
    }

    #endregion

    #region IsValidPeptideLength

    // M14/M15/M16 — class I length: 8/9/14 valid; 7 too short; 15 above the NetMHCpan-4.1 class I window 8-14.
    [Test]
    public void IsValidPeptideLength_ClassI_RespectsEightToFourteen()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(8, MhcClass.ClassI), Is.True, "8 is the class I min.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(9, MhcClass.ClassI), Is.True, "9 is a valid class I length.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(11, MhcClass.ClassI), Is.True, "11 is a valid class I length.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(14, MhcClass.ClassI), Is.True, "14 is the class I max (NetMHCpan-4.1 window).");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(7, MhcClass.ClassI), Is.False, "7 < 8 ⇒ too short.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(15, MhcClass.ClassI), Is.False,
                "15 > 14 ⇒ above the NetMHCpan-4.1 class I peptide window 8-14.");
        });
    }

    // M17/M18/M19 — class II length: 15 valid; 12 too short; 26 too long (IEDB 13-25).
    [Test]
    public void IsValidPeptideLength_ClassII_RespectsThirteenToTwentyFive()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(13, MhcClass.ClassII), Is.True, "13 is the class II min.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(15, MhcClass.ClassII), Is.True, "15 is a valid class II length.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(25, MhcClass.ClassII), Is.True, "25 is the class II max.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(12, MhcClass.ClassII), Is.False, "12 < 13 ⇒ too short.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(26, MhcClass.ClassII), Is.False, "26 > 25 ⇒ too long.");
        });
    }

    // S5 — non-positive length is never valid.
    [Test]
    public void IsValidPeptideLength_NonPositive_ReturnsFalse()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(0, MhcClass.ClassI), Is.False, "0 is not a valid length.");
            Assert.That(OncologyAnalyzer.IsValidPeptideLength(-1, MhcClass.ClassII), Is.False, "negative length is invalid.");
        });
    }

    #endregion

    #region ClassifyMhcBinding

    // M20 — invalid length gates out: a 7-mer (class I) is not a candidate even with strong IC50.
    [Test]
    public void ClassifyMhcBinding_InvalidLength_ReturnsNonBinder()
    {
        Assert.That(OncologyAnalyzer.ClassifyMhcBinding(7, 10.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.NonBinder),
            "Length 7 is invalid for class I ⇒ NonBinder regardless of the strong 10 nM affinity.");
    }

    // M21 — valid length + strong affinity ⇒ Strong (delegates to ClassifyBindingAffinity).
    [Test]
    public void ClassifyMhcBinding_ValidLengthStrongAffinity_ReturnsStrong()
    {
        Assert.That(OncologyAnalyzer.ClassifyMhcBinding(9, 10.0, MhcClass.ClassI), Is.EqualTo(BindingStrength.Strong),
            "Length 9 valid (class I 8-11) and IC50 10 nM < 50 ⇒ Strong.");
    }

    // M21b — valid length but invalid IC50 (≤ 0) propagates ClassifyBindingAffinity's validation (INV-01).
    [Test]
    public void ClassifyMhcBinding_ValidLengthInvalidIc50_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.ClassifyMhcBinding(9, 0.0, MhcClass.ClassI),
            "Valid length passes the length gate, so the IC50 = 0 invariant (IC50 > 0) is enforced ⇒ throws.");
    }

    #endregion

    #region Strict-inequality neighbours of every cutoff (IEDB "<50 / <500 nM"; NetMHCpan "%Rank < x")

    // S6 — the cutoffs are strict "<": the largest double below a cutoff is in the stronger class, the cutoff itself
    // and the next double above are in the weaker class. Independent oracle: tools/review/oracles/B26/mhc_smm_oracle.py
    // classify_ic50 / classify_rank (v < s → Strong; v < w → Weak; else NonBinder).
    [Test]
    public void ClassifyBindingAffinity_DoubleNeighboursOfCutoffs_FollowStrictLessThan()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(Math.BitDecrement(50.0)), Is.EqualTo(BindingStrength.Strong));
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(50.0), Is.EqualTo(BindingStrength.Weak));
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(Math.BitIncrement(50.0)), Is.EqualTo(BindingStrength.Weak));
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(Math.BitDecrement(500.0)), Is.EqualTo(BindingStrength.Weak));
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(500.0), Is.EqualTo(BindingStrength.NonBinder));
            Assert.That(OncologyAnalyzer.ClassifyBindingAffinity(double.Epsilon), Is.EqualTo(BindingStrength.Strong),
                "Any positive IC50 below 50 nM is strong, including the smallest positive double.");
        });
    }

    [TestCase(MhcClass.ClassI, 0.5, 2.0)]
    [TestCase(MhcClass.ClassII, 2.0, 10.0)]
    public void ClassifyBindingRank_DoubleNeighboursOfCutoffs_FollowStrictLessThan(MhcClass mhcClass, double strong, double weak)
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(0.0, mhcClass), Is.EqualTo(BindingStrength.Strong), "%Rank 0 is the best possible rank.");
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(Math.BitDecrement(strong), mhcClass), Is.EqualTo(BindingStrength.Strong));
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(strong, mhcClass), Is.EqualTo(BindingStrength.Weak));
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(Math.BitDecrement(weak), mhcClass), Is.EqualTo(BindingStrength.Weak));
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(weak, mhcClass), Is.EqualTo(BindingStrength.NonBinder));
            Assert.That(OncologyAnalyzer.ClassifyBindingRank(100.0, mhcClass), Is.EqualTo(BindingStrength.NonBinder), "%Rank 100 is the worst possible rank.");
        });
    }

    #endregion

    #region PredictIc50Smm (IEDB SMM transform: IC50 = 10^(offset + sum))

    // Builds a single-position SMM matrix whose only residue 'A' contributes `contribution`, with
    // the given intercept (FinalConstant). A 1-mer 'A' then has score = intercept + contribution.
    private static PmhcScoringMatrix SingleSmmPosition(double contribution, double intercept)
        => new(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['A'] = contribution },
            },
            intercept);

    // P1 — score 0 (intercept 0, contribution 0) ⇒ IC50 = 10^0 = 1 nM (IEDB SMM: IC50 = math.pow(10, score)).
    [Test]
    public void PredictIc50Smm_ScoreZero_ReturnsOneNm()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("A", SingleSmmPosition(0.0, 0.0));
        Assert.That(ic50, Is.EqualTo(1.0).Within(1e-12),
            "IC50 = 10^0 = 1 nM (IEDB mhc_i SMMMatrix: score is log10(IC50 nM)).");
    }

    // P2 — score 1 (contribution 1, intercept 0) ⇒ IC50 = 10^1 = 10 nM (NOT the NN log50k value 50000^0 = 1 nM).
    [Test]
    public void PredictIc50Smm_ScoreOne_ReturnsTenNm()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("A", SingleSmmPosition(1.0, 0.0));
        Assert.That(ic50, Is.EqualTo(10.0).Within(1e-12),
            "IC50 = 10^1 = 10 nM; the log50k form 50000^(1-1) = 1 nM is the NN convention, not SMM.");
    }

    // P3 — score 2.5 ⇒ IC50 = 10^2.5 = sqrt(1e5) = 316.22776601683796 nM (exact, independent of code).
    [Test]
    public void PredictIc50Smm_ScoreTwoPointFive_ReturnsSqrtOneE5()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("A", SingleSmmPosition(2.5, 0.0));
        Assert.That(ic50, Is.EqualTo(316.22776601683796).Within(1e-9),
            "IC50 = 10^2.5 = sqrt(100000) = 316.22776601683796 nM.");
    }

    // P4 — the intercept (FinalConstant) is part of the score: intercept 0.3 + contribution 2.2 = 2.5
    // ⇒ same 316.2277…, proving the intercept is added (not ignored).
    [Test]
    public void PredictIc50Smm_InterceptAddedToScore_Returns316()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("A", SingleSmmPosition(2.2, 0.3));
        Assert.That(ic50, Is.EqualTo(316.22776601683796).Within(1e-9),
            "score = intercept 0.3 + contribution 2.2 = 2.5 ⇒ IC50 = 10^2.5; the intercept must be summed in.");
    }

    // P5 — an unlisted residue contributes 0 (additive identity): peptide 'C' (not in the row) ⇒ score =
    // intercept 2.0 ⇒ IC50 = 100 nM. A wrong default (e.g. treating missing as the listed value 1.0 ⇒ 1000 nM) fails.
    [Test]
    public void PredictIc50Smm_UnlistedResidue_ContributesZero()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("C", SingleSmmPosition(1.0, 2.0));
        Assert.That(ic50, Is.EqualTo(100.0).Within(1e-9),
            "Residue 'C' is absent from the row ⇒ contributes 0 (SMM additive identity) ⇒ score 2.0 ⇒ IC50 = 100 nM.");
    }

    // P5a — IEDB reference values. The real IEDB HLA-A*02:01 9-mer SMM matrix (offset 5.08211) gives the additive
    // scores below (computed with IEDB's own seqpredictor.py logic from the IEDB_MHC_I-3.1.7 package); the live
    // IEDB web API (tools_api/mhci, method=smm, HLA-A*02:01, length 9, 2026-12-23) reports the IC50s in the last
    // column. The matrix itself is not embedded (IEDB package licence: NPOSL 3.0, copyleft; owner decision), so only the scores are used here;
    // the opt-in OncologyAnalyzer_IedbSmmDump_Tests reproduce the same values from a user's own copy of the package.
    // The competing log50k form 50000^(1-score) would give 4.8e-4 / 2.6e-12 / 5.9e-4 nM — absurd for these binders.
    [TestCase("SLYNTVATL", 1.707110, 50.95)]
    [TestCase("SYFPEITHI", 3.467110, 2931.64)]
    [TestCase("GILGFVFTL", 1.687110, 48.65)]
    public void PredictIc50Smm_IedbReferenceScores_ReproduceIedbWebApiIc50(string peptide, double score, double iedbIc50)
    {
        // One-position-per-residue matrix carrying the whole score in the intercept.
        var rows = new IReadOnlyDictionary<char, double>[peptide.Length];
        for (int i = 0; i < rows.Length; i++)
        {
            rows[i] = new Dictionary<char, double>();
        }

        double ic50 = OncologyAnalyzer.PredictIc50Smm(peptide, new PmhcScoringMatrix(rows, score));
        Assert.That(ic50, Is.EqualTo(iedbIc50).Within(0.005),
            $"{peptide}: IEDB SMM score {score} ⇒ 10^score nM must equal the IEDB web API value {iedbIc50} nM.");
    }

    // P5b — multi-position additive sum + intercept + a missing residue, hand-computed end-to-end.
    // 3-position matrix: intercept 2.05; pos0 K=0.30; pos1 lists only V (peptide's 'A' is unlisted ⇒ 0);
    // pos2 Y=0.25. Peptide "KAY" ⇒ score = 2.05 + 0.30 + 0 + 0.25 = 2.60 ⇒ IC50 = 10^2.6 = 398.1071705534973 nM.
    // Exercises the SMM additive position-specific sum (not just a single position), the intercept being summed
    // in, AND the missing-residue additive identity together.
    [Test]
    public void PredictIc50Smm_MultiPositionAdditiveSumWithMissingResidue_HandComputed()
    {
        var matrix = new PmhcScoringMatrix(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['K'] = 0.30 },
                new Dictionary<char, double> { ['V'] = 0.20 }, // peptide has 'A' here ⇒ contributes 0
                new Dictionary<char, double> { ['Y'] = 0.25 },
            },
            2.05);
        double ic50 = OncologyAnalyzer.PredictIc50Smm("KAY", matrix);
        Assert.That(ic50, Is.EqualTo(398.1071705534973).Within(1e-9),
            "score = intercept 2.05 + K 0.30 + (A unlisted ⇒ 0) + Y 0.25 = 2.60 ⇒ IC50 = 10^2.6 = 398.1071705534973 nM.");
    }

    // P5c — a non-amino-acid character in the peptide is simply unlisted at its position ⇒ contributes 0
    // (the SMM additive identity), exactly like any residue absent from the row. Single position lists only
    // 'A'; peptide "1" (a digit) ⇒ score = intercept 3.0 ⇒ IC50 = 1000 nM. No throw — non-AA is treated as neutral.
    [Test]
    public void PredictIc50Smm_NonAminoAcidCharacter_ContributesZero()
    {
        double ic50 = OncologyAnalyzer.PredictIc50Smm("1", SingleSmmPosition(1.0, 3.0));
        Assert.That(ic50, Is.EqualTo(1000.0).Within(1e-9),
            "Non-AA char '1' is absent from the row ⇒ contributes 0 (additive identity) ⇒ score 3 ⇒ IC50 = 1000 nM.");
    }

    // P5d — IC50 is strictly increasing in the score (SMM log10 scale: a more positive score is a weaker binder),
    // spanning the IEDB bands: scores 1.0 / 2.0 / 3.0 ⇒ 10 / 100 / 1000 nM.
    [TestCase(1.0, 10.0)]
    [TestCase(2.0, 100.0)]
    [TestCase(3.0, 1000.0)]
    [TestCase(-1.0, 0.1)]
    public void PredictIc50Smm_ScoreToIc50_IsPowerOfTen(double score, double expected)
    {
        Assert.That(OncologyAnalyzer.PredictIc50Smm("A", SingleSmmPosition(0.0, score)),
            Is.EqualTo(expected).Within(expected * 1e-12));
    }

    // P6 — null peptide ⇒ ArgumentNullException.
    [Test]
    public void PredictIc50Smm_NullPeptide_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => OncologyAnalyzer.PredictIc50Smm(null!, SingleSmmPosition(1.0, 0.0)),
            "A null peptide is invalid input.");
    }

    // P7 — peptide length ≠ matrix row count ⇒ ArgumentException (one row, 2-residue peptide).
    [Test]
    public void PredictIc50Smm_LengthMismatch_Throws()
    {
        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.PredictIc50Smm("AA", SingleSmmPosition(1.0, 0.0)),
            "Peptide length 2 ≠ matrix position count 1 ⇒ ArgumentException.");
    }

    // P8 — empty matrix (no rows) ⇒ ArgumentException.
    [Test]
    public void PredictIc50Smm_EmptyMatrix_Throws()
    {
        var empty = new PmhcScoringMatrix(Array.Empty<IReadOnlyDictionary<char, double>>(), 0.0);
        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.PredictIc50Smm("", empty),
            "A matrix with no position rows cannot score any peptide ⇒ ArgumentException.");
    }

    #endregion

    #region PredictAndClassifySmm (predict → classify chain)

    // The 9-mer SMM matrix for GILGFVFTL (influenza M1 58-66, the paradigm HLA-A*02:01 binder) on the IEDB
    // log10 scale: intercept 3.0 and per-position contributions −0.40,−0.20,−0.30,−0.10,−0.20,−0.20,−0.20,−0.10,−0.30
    // summing to exactly −2.0 ⇒ GILGFVFTL score 1.0 ⇒ IC50 = 10 nM. Every other residue at each position contributes 0,
    // so a poly-residue peptide that hits none of the listed residues scores the intercept 3.0 ⇒ IC50 = 1000 nM.
    private static PmhcScoringMatrix StrongBinderSmmMatrix()
    {
        const string peptide = "GILGFVFTL";
        double[] contrib = { -0.40, -0.20, -0.30, -0.10, -0.20, -0.20, -0.20, -0.10, -0.30 };
        var rows = new IReadOnlyDictionary<char, double>[peptide.Length];
        for (int i = 0; i < peptide.Length; i++)
        {
            rows[i] = new Dictionary<char, double> { [peptide[i]] = contrib[i] };
        }

        return new PmhcScoringMatrix(rows, 3.0);
    }

    // P9 — known strong binder GILGFVFTL: score 1.0 ⇒ IC50 = 10 nM ⇒ Strong (end-to-end predict→classify).
    [Test]
    public void PredictAndClassifySmm_KnownStrongBinder_ReturnsStrong()
    {
        var (ic50, strength) = OncologyAnalyzer.PredictAndClassifySmm("GILGFVFTL", StrongBinderSmmMatrix());
        Assert.Multiple(() =>
        {
            Assert.That(ic50, Is.EqualTo(10.0).Within(1e-9),
                "GILGFVFTL: 3.0 − 2.0 = 1.0 ⇒ IC50 = 10^1 = 10 nM.");
            Assert.That(strength, Is.EqualTo(BindingStrength.Strong),
                "IC50 = 10 nM < 50 nM ⇒ Strong (chains into ClassifyBindingAffinity).");
        });
    }

    // P10 — non-binder (no listed residues matched): poly-'W' 9-mer ⇒ score = intercept 3.0 ⇒ IC50 = 1000 nM ⇒
    // NonBinder, and the strong binder's IC50 (10 nM) is far below the non-binder's (1000 nM) — the required ranking.
    [Test]
    public void PredictAndClassifySmm_NonBinderRankedAboveStrong()
    {
        var matrix = StrongBinderSmmMatrix();
        var (strongIc50, strongStrength) = OncologyAnalyzer.PredictAndClassifySmm("GILGFVFTL", matrix);
        var (nonIc50, nonStrength) = OncologyAnalyzer.PredictAndClassifySmm("WWWWWWWWW", matrix);
        Assert.Multiple(() =>
        {
            Assert.That(nonIc50, Is.EqualTo(1000.0).Within(1e-9),
                "Poly-W matches no listed residue ⇒ score = intercept 3.0 ⇒ IC50 = 10^3 = 1000 nM.");
            Assert.That(nonStrength, Is.EqualTo(BindingStrength.NonBinder),
                "IC50 = 1000 nM ≥ 500 nM ⇒ NonBinder.");
            Assert.That(strongIc50, Is.LessThan(nonIc50),
                "The strong binder's predicted IC50 (10 nM) must be far below the non-binder's (1000 nM).");
            Assert.That(strongStrength, Is.EqualTo(BindingStrength.Strong),
                "Sanity: the binder is Strong while the non-binder is NonBinder (ranking holds).");
        });
    }

    // P10b — Weak band of the predict→classify chain: a 2-position matrix with intercept 2.5, pos0 L=−0.3,
    // pos1 V=−0.2 ⇒ score 2.0 ⇒ IC50 = 10^2 = 100 nM, which is in [50,500) ⇒ Weak.
    // Covers the middle classification band that P9 (Strong) and P10 (NonBinder) leave untested.
    [Test]
    public void PredictAndClassifySmm_WeakBand_ReturnsWeak()
    {
        var matrix = new PmhcScoringMatrix(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['L'] = -0.3 },
                new Dictionary<char, double> { ['V'] = -0.2 },
            },
            2.5);
        var (ic50, strength) = OncologyAnalyzer.PredictAndClassifySmm("LV", matrix);
        Assert.Multiple(() =>
        {
            Assert.That(ic50, Is.EqualTo(100.0).Within(1e-9),
                "score = 2.5 − 0.3 − 0.2 = 2.0 ⇒ IC50 = 10^2 = 100 nM (hand-computed).");
            Assert.That(strength, Is.EqualTo(BindingStrength.Weak),
                "IC50 100 nM ∈ [50,500) ⇒ Weak (chains into ClassifyBindingAffinity's middle band).");
        });
    }

    #endregion

    #region PredictBindingHalfLifeBimas (BIMAS product rule)

    // P11 — BIMAS product: T1/2 = finalConstant * (2.0 * 3.0 * 1.5) = 10 * 9 = 90.0 (exact, hand-computed).
    [Test]
    public void PredictBindingHalfLifeBimas_ProductTimesConstant_Returns90()
    {
        var matrix = new PmhcScoringMatrix(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['L'] = 2.0 },
                new Dictionary<char, double> { ['M'] = 3.0 },
                new Dictionary<char, double> { ['V'] = 1.5 },
            },
            10.0);
        double t12 = OncologyAnalyzer.PredictBindingHalfLifeBimas("LMV", matrix);
        Assert.That(t12, Is.EqualTo(90.0).Within(1e-9),
            "BIMAS: T1/2 = finalConstant 10 * (2.0*3.0*1.5) = 10*9 = 90.0 (running score starts at 1.0).");
    }

    // P12 — unlisted residues contribute the neutral coefficient 1.0: 'AAA' on the same matrix ⇒
    // T1/2 = 10 * (1*1*1) = 10.0. A wrong default (e.g. 0) would give 0 and fail.
    [Test]
    public void PredictBindingHalfLifeBimas_UnlistedResidues_NeutralOne()
    {
        var matrix = new PmhcScoringMatrix(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['L'] = 2.0 },
                new Dictionary<char, double> { ['M'] = 3.0 },
                new Dictionary<char, double> { ['V'] = 1.5 },
            },
            10.0);
        double t12 = OncologyAnalyzer.PredictBindingHalfLifeBimas("AAA", matrix);
        Assert.That(t12, Is.EqualTo(10.0).Within(1e-9),
            "Unlisted residues use coefficient 1.0 (BIMAS) ⇒ T1/2 = 10 * 1 * 1 * 1 = 10.0.");
    }

    // P13 — a strong-anchor peptide outscores a weak one (product rule preserves ranking).
    [Test]
    public void PredictBindingHalfLifeBimas_StrongAnchorOutscoresWeak()
    {
        var matrix = new PmhcScoringMatrix(
            new IReadOnlyDictionary<char, double>[]
            {
                new Dictionary<char, double> { ['L'] = 5.0, ['A'] = 0.1 },
                new Dictionary<char, double> { ['V'] = 4.0, ['A'] = 0.2 },
            },
            1.0);
        double strong = OncologyAnalyzer.PredictBindingHalfLifeBimas("LV", matrix); // 1*5*4 = 20
        double weak = OncologyAnalyzer.PredictBindingHalfLifeBimas("AA", matrix);   // 1*0.1*0.2 = 0.02
        Assert.Multiple(() =>
        {
            Assert.That(strong, Is.EqualTo(20.0).Within(1e-9), "Favorable anchors: 1*5*4 = 20.0.");
            Assert.That(weak, Is.EqualTo(0.02).Within(1e-9), "Unfavorable anchors: 1*0.1*0.2 = 0.02.");
            Assert.That(strong, Is.GreaterThan(weak), "Higher BIMAS T1/2 ⇒ stronger predicted binder.");
        });
    }

    #endregion

    #region LoadScoringMatrix (caller-supplied matrix loader)

    // P14 — loader parses CONST + per-position RESIDUE=VALUE rows, handles comments/blanks, upper-cases
    // residues, and round-trips into a correct BIMAS prediction (10 * 2.0 * 3.0 = 60.0).
    [Test]
    public void LoadScoringMatrix_ParsesConstAndRows_RoundTripsBimas()
    {
        string[] lines =
        {
            "# example BIMAS-style matrix (caller-supplied values)",
            "CONST=10.0",
            "l=2.0 M=1.0",     // lowercase 'l' must upper-case to 'L'
            "",                 // blank line skipped
            "M=3.0, A=0.5",     // comma-separated tokens
        };
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadScoringMatrix(lines);
        Assert.Multiple(() =>
        {
            Assert.That(matrix.Rows, Has.Count.EqualTo(2), "Two position rows (CONST line is not a position).");
            Assert.That(matrix.FinalConstant, Is.EqualTo(10.0).Within(1e-12), "CONST=10.0 sets the final constant.");
            double t12 = OncologyAnalyzer.PredictBindingHalfLifeBimas("LM", matrix);
            Assert.That(t12, Is.EqualTo(60.0).Within(1e-9),
                "'L' at pos0 = 2.0 (lower-cased input), 'M' at pos1 = 3.0 ⇒ 10*2*3 = 60.0.");
        });
    }

    // P14b — when no CONST line is given, FinalConstant defaults to the multiplicative/additive identity 1.0,
    // so a BIMAS product round-trips unchanged: "LM" on rows L=2.0 / M=3.0 ⇒ 1.0 * 2.0 * 3.0 = 6.0.
    [Test]
    public void LoadScoringMatrix_NoConst_DefaultsToIdentityOne()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadScoringMatrix(new[] { "L=2.0", "M=3.0" });
        Assert.Multiple(() =>
        {
            Assert.That(matrix.FinalConstant, Is.EqualTo(1.0).Within(1e-12),
                "No CONST line ⇒ FinalConstant defaults to the identity 1.0.");
            Assert.That(matrix.Rows, Has.Count.EqualTo(2), "Two position rows.");
            double t12 = OncologyAnalyzer.PredictBindingHalfLifeBimas("LM", matrix);
            Assert.That(t12, Is.EqualTo(6.0).Within(1e-9),
                "Identity constant ⇒ T1/2 = 1.0 * 2.0 * 3.0 = 6.0 (constant does not perturb the product).");
        });
    }

    // P15 — malformed token (no '=') ⇒ FormatException.
    [Test]
    public void LoadScoringMatrix_MalformedToken_Throws()
    {
        Assert.Throws<FormatException>(
            () => OncologyAnalyzer.LoadScoringMatrix(new[] { "L 2.0" }),
            "A token without '=' is malformed ⇒ FormatException.");
    }

    // P16 — non-numeric value ⇒ FormatException.
    [Test]
    public void LoadScoringMatrix_NonNumericValue_Throws()
    {
        Assert.Throws<FormatException>(
            () => OncologyAnalyzer.LoadScoringMatrix(new[] { "L=abc" }),
            "A non-numeric value ⇒ FormatException.");
    }

    // P17 — multi-character residue key ⇒ FormatException.
    [Test]
    public void LoadScoringMatrix_MultiCharResidue_Throws()
    {
        Assert.Throws<FormatException>(
            () => OncologyAnalyzer.LoadScoringMatrix(new[] { "LM=2.0" }),
            "A residue key must be a single amino-acid letter ⇒ FormatException.");
    }

    // P18 — null input ⇒ ArgumentNullException.
    [Test]
    public void LoadScoringMatrix_NullInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => OncologyAnalyzer.LoadScoringMatrix(null!),
            "Null line enumerable is invalid input.");
    }

    // P19 — without a CONST line the default constant is the identity of the chosen CONVENTION: the SMM sum has
    // additive identity 0.0 (a default of 1.0 would multiply every predicted IC50 by 10): "A=0.5" ⇒ score 0.5 ⇒
    // IC50 = 10^0.5 = 3.1622776601683795 nM.
    [Test]
    public void LoadScoringMatrix_SmmMethodNoConst_DefaultsToAdditiveIdentityZero()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadScoringMatrix(
            new[] { "A=0.5" }, OncologyAnalyzer.PmhcScoringMethod.SmmIc50);
        Assert.Multiple(() =>
        {
            Assert.That(matrix.FinalConstant, Is.EqualTo(0.0), "SMM (sum) default constant is the additive identity 0.0.");
            Assert.That(OncologyAnalyzer.PredictIc50Smm("A", matrix), Is.EqualTo(3.1622776601683795).Within(1e-12),
                "No intercept ⇒ score = 0.5 ⇒ IC50 = 10^0.5 nM.");
        });
    }

    // P19b — the BIMAS convention keeps the multiplicative identity 1.0 for both overloads.
    [Test]
    public void LoadScoringMatrix_BimasMethodNoConst_DefaultsToMultiplicativeIdentityOne()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadScoringMatrix(
            new[] { "L=2.0" }, OncologyAnalyzer.PmhcScoringMethod.BimasHalfLife);
        Assert.That(matrix.FinalConstant, Is.EqualTo(1.0), "BIMAS (product) default constant is 1.0.");
    }

    // P19c — an explicit CONST wins over the convention default, also when it shares a line with a residue token.
    [Test]
    public void LoadScoringMatrix_ConstOnResidueLine_SetsConstantAndRow()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadScoringMatrix(
            new[] { "CONST=2.5 A=0.5" }, OncologyAnalyzer.PmhcScoringMethod.SmmIc50);
        Assert.Multiple(() =>
        {
            Assert.That(matrix.FinalConstant, Is.EqualTo(2.5));
            Assert.That(matrix.Rows, Has.Count.EqualTo(1), "The line also holds a residue token ⇒ it is a position row.");
            Assert.That(OncologyAnalyzer.PredictIc50Smm("A", matrix), Is.EqualTo(1000.0).Within(1e-9),
                "score = 2.5 + 0.5 = 3.0 ⇒ IC50 = 1000 nM.");
        });
    }

    // P19d — the documented grammar has no bare "CONST VALUE" form (only CONST=VALUE) ⇒ FormatException.
    [Test]
    public void LoadScoringMatrix_BareConstLine_Throws()
    {
        Assert.Throws<FormatException>(
            () => OncologyAnalyzer.LoadScoringMatrix(new[] { "CONST 10.0", "L=2.0" }),
            "'CONST 10.0' (no '=') is a malformed token — only CONST=VALUE is accepted.");
    }

    // P19e — an undefined convention value is rejected, not silently treated as BIMAS.
    [Test]
    public void LoadScoringMatrix_UndefinedMethod_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.LoadScoringMatrix(new[] { "L=2.0" }, (OncologyAnalyzer.PmhcScoringMethod)99));
    }

    #endregion

    #region LoadIedbSmmMatrix (IEDB SMM matrix file format) — parity with the IEDB mhc_i reference logic

    // Deterministic synthetic 9-mer matrix in the IEDB SMM text layout (header "NumCols:\t9", 20 residue rows, offset).
    // Cell (residue index i in "ACDEFGHIKLMNPQRSTVWY", position j) = (((7*i + 3*j) mod 11) − 5) / 20, formatted %.2f —
    // the same closed form as tools/review/oracles/B26/mhc_smm_oracle.py, whose verbatim port of IEDB's
    // SMMMatrix.load_text_file / predict_peptide_list produced the expected IC50s below.
    private static string[] SyntheticIedbSmmLines(double offset, string offsetPrefix = "")
    {
        const string residues = "ACDEFGHIKLMNPQRSTVWY";
        var lines = new List<string> { "NumCols:\t9" };
        for (int i = 0; i < residues.Length; i++)
        {
            var cells = new List<string>();
            for (int j = 0; j < 9; j++)
            {
                double v = (((7 * i + 3 * j) % 11) - 5) / 20.0;
                cells.Add(v.ToString("F2", System.Globalization.CultureInfo.InvariantCulture));
            }

            lines.Add(residues[i] + "\t" + string.Join("\t", cells));
        }

        lines.Add(offsetPrefix + offset.ToString("F2", System.Globalization.CultureInfo.InvariantCulture));
        return lines.ToArray();
    }

    // I1 — shape and cells of the parsed matrix: 9 positions × 20 residues, intercept = offset line.
    [Test]
    public void LoadIedbSmmMatrix_ParsesHeaderResidueRowsAndOffset()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadIedbSmmMatrix(SyntheticIedbSmmLines(2.5));
        Assert.Multiple(() =>
        {
            Assert.That(matrix.Rows, Has.Count.EqualTo(9), "NumCols: 9 ⇒ 9 position rows.");
            Assert.That(matrix.FinalConstant, Is.EqualTo(2.5), "The last line is the intercept (offset).");
            Assert.That(matrix.Rows.All(r => r.Count == 20), Is.True, "Every position lists the 20 standard residues.");
            // Cells from the oracle closed form: A@0 = (0−5)/20, C@0 = (7%11−5)/20, Y@8 = ((133+24)%11−5)/20, W@4 = ((126+12)%11−5)/20.
            Assert.That(matrix.Rows[0]['A'], Is.EqualTo(-0.25));
            Assert.That(matrix.Rows[0]['C'], Is.EqualTo(0.10));
            Assert.That(matrix.Rows[8]['Y'], Is.EqualTo(-0.10));
            Assert.That(matrix.Rows[4]['W'], Is.EqualTo(0.05));
        });
    }

    // I2 — IC50 parity with the IEDB reference logic (offset + Σ ⇒ 10^score) on the synthetic matrix; expected values
    // from tools/review/oracles/B26/mhc_smm_oracle.py (verbatim port of IEDB seqpredictor.py), printed with %.17g.
    [TestCase("GILGFVFTL", 100.0, BindingStrength.Weak)]
    [TestCase("SLYNTVATL", 316.22776601683796, BindingStrength.Weak)]
    [TestCase("SYFPEITHI", 501.18723362727246, BindingStrength.NonBinder)]
    [TestCase("AAAAAAAAA", 223.87211385683401, BindingStrength.Weak)]
    [TestCase("WWWWWWWWW", 251.18864315095797, BindingStrength.Weak)]
    public void LoadIedbSmmMatrix_PredictIc50_MatchesIedbReferenceOracle(string peptide, double expectedIc50, BindingStrength expected)
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadIedbSmmMatrix(SyntheticIedbSmmLines(2.5));
        var (ic50, strength) = OncologyAnalyzer.PredictAndClassifySmm(peptide, matrix);
        Assert.Multiple(() =>
        {
            Assert.That(ic50, Is.EqualTo(expectedIc50).Within(expectedIc50 * 1e-12), $"{peptide}: 10^(offset + Σ).");
            Assert.That(strength, Is.EqualTo(expected), $"{peptide}: IEDB strict-< tiers on {expectedIc50} nM.");
        });
    }

    // I3 — a smaller offset shifts every IC50 by the same decade factor: GILGFVFTL with offset 1.2 ⇒ score 0.7 ⇒
    // IC50 = 10^0.7 = 5.0118723362727193 nM ⇒ Strong (oracle value).
    [Test]
    public void LoadIedbSmmMatrix_OffsetShiftsScore_StrongBinder()
    {
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadIedbSmmMatrix(SyntheticIedbSmmLines(1.2));
        var (ic50, strength) = OncologyAnalyzer.PredictAndClassifySmm("GILGFVFTL", matrix);
        Assert.Multiple(() =>
        {
            Assert.That(ic50, Is.EqualTo(5.0118723362727193).Within(5.0118723362727193 * 1e-12));
            Assert.That(strength, Is.EqualTo(BindingStrength.Strong));
        });
    }

    // I4 — the 'Intercept <v>' row form of IEDB's matrix source tables, blank lines and CRLF/space separators.
    [Test]
    public void LoadIedbSmmMatrix_InterceptRowAndBlankLines_Accepted()
    {
        string[] lines = SyntheticIedbSmmLines(2.5, "Intercept ");
        var padded = new List<string> { "", lines[0] + "\r" };
        padded.AddRange(lines.Skip(1).Select(l => l.Replace('\t', ' ') + "  "));
        padded.Add("");
        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadIedbSmmMatrix(padded);
        Assert.Multiple(() =>
        {
            Assert.That(matrix.FinalConstant, Is.EqualTo(2.5));
            Assert.That(OncologyAnalyzer.PredictIc50Smm("GILGFVFTL", matrix), Is.EqualTo(100.0).Within(1e-9));
        });
    }

    // I5 — strict format validation (each is a FormatException; null is an ArgumentNullException).
    [Test]
    public void LoadIedbSmmMatrix_MalformedInput_Throws()
    {
        string[] good = SyntheticIedbSmmLines(2.5);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(null!));
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(Array.Empty<string>()), "empty");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(good.Skip(1)), "no header");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(good.Take(good.Length - 1)), "no intercept");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Where((_, i) => i != 5)), "19 residue rows");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 3 ? "A" + l[1..] : l)), "duplicate residue A");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 2 ? "X" + l[1..] : l)), "non-standard residue X");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 4 ? l[..l.LastIndexOf('\t')] : l)), "8 values instead of 9");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 4 ? l + "\t0.10" : l)), "10 values instead of 9");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 6 ? l.Replace("0.05", "abc") : l)), "non-numeric value");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == 6 ? l.Replace("0.05", "NaN") : l)), "NaN value");
            Assert.Throws<FormatException>(() => OncologyAnalyzer.LoadIedbSmmMatrix(
                good.Select((l, i) => i == good.Length - 1 ? "2.5 3.5" : l)), "two tokens in the intercept line");
        });
    }

    #endregion
}
