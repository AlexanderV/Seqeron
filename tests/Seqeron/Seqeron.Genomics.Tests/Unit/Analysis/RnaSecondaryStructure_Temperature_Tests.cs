// RNA-ENERGY-001 / RNA-STRUCT-001 / RNA-STEMLOOP-001 / RNA-HAIRPIN-001 — `temperature` (Kelvin) on the scalar energy functions,
// FindStemLoops and PredictStructure (audit A6).
// Evidence: docs/Evidence/RNA-ENERGY-001-Evidence.md (section "Temperature of the scalar energy functions"),
//           docs/Evidence/RNA-STEMLOOP-001-Evidence.md, docs/Evidence/RNA-STRUCT-001-Evidence.md.
// TestSpec: tests/TestSpecs/RNA-ENERGY-001.md, RNA-STEMLOOP-001.md, RNA-STRUCT-001.md.
//
// Every expected number was produced by ViennaRNA 2.7.2 (Python `RNA`, md.dangles = 2, md.temperature = T) loaded with the
// NNDB-precision Turner 2004 parameter file of the Evidence (fc.eval_hp_loop / eval_int_loop / eval_structure and the
// rescaled parameter set RNA.param(md)). ViennaRNA rounds every rescaled term to 0.01 kcal/mol (integer dcal) while the
// engine keeps the rescaled value (documented int-truncation), hence the 0.03 tolerance per scalar term. At 310.15 K the
// functions are the unchanged NNDB values (covered by the other RnaSecondaryStructure_* fixtures).

using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_Temperature_Tests
{
    private const double Tol = 0.03;
    // Whole structures sum 4-6 loop terms, each truncated to 0.01 kcal/mol by ViennaRNA.
    private const double StructTol = 0.05;

    #region Hairpin loops (eval_hp_loop)

    [TestCase("GAAAAC", 273.15, 3.92)]
    [TestCase("GAAAAC", 298.15, 4.31)]
    [TestCase("GAAAAC", 333.15, 4.86)]
    [TestCase("GAAAAC", 363.15, 5.34)]
    [TestCase("GAAAC", 273.15, 4.91)]
    [TestCase("GAAAC", 298.15, 5.24)]
    [TestCase("GAAAC", 333.15, 5.70)]
    [TestCase("GAAAC", 363.15, 6.10)]
    [TestCase("GAAAAAC", 273.15, 3.86)]
    [TestCase("GAAAAAC", 298.15, 4.36)]
    [TestCase("GAAAAAC", 333.15, 5.06)]
    [TestCase("GAAAAAC", 363.15, 5.66)]
    [TestCase("GCUUCGC", 273.15, 3.62)]
    [TestCase("GCUUCGC", 298.15, 4.28)]
    [TestCase("GCUUCGC", 333.15, 5.21)]
    [TestCase("GCUUCGC", 363.15, 6.00)]
    [TestCase("CGAAAGG", 273.15, 2.23)]
    [TestCase("CGAAAGG", 298.15, 2.95)]
    [TestCase("CGAAAGG", 333.15, 3.96)]
    [TestCase("CGAAAGG", 363.15, 4.82)]
    [TestCase("GAAAAAAAAC", 273.15, 2.91)]
    [TestCase("GAAAAAAAAC", 298.15, 3.92)]
    [TestCase("GAAAAAAAAC", 333.15, 5.33)]
    [TestCase("GAAAAAAAAC", 363.15, 6.54)]
    // A-U / G-U closed loops: ViennaRNA folds the terminal AU penalty into mismatchH, the NNDB model (this class) counts it
    // in the helix, so the expected value is eval_hp_loop minus the rescaled TerminalAU of the parameter set.
    [TestCase("AAAAAU", 273.15, 4.34)]
    [TestCase("AAAAAU", 298.15, 4.65)]
    [TestCase("AAAAAU", 333.15, 5.09)]
    [TestCase("AAAAAU", 363.15, 5.46)]
    [TestCase("AGAAAAU", 273.15, 2.89)]
    [TestCase("AGAAAAU", 298.15, 3.64)]
    [TestCase("AGAAAAU", 333.15, 4.70)]
    [TestCase("AGAAAAU", 363.15, 5.58)]
    [TestCase("GAAAAU", 273.15, 4.83)]
    [TestCase("GAAAAU", 298.15, 5.14)]
    [TestCase("GAAAAU", 333.15, 5.58)]
    [TestCase("GAAAAU", 363.15, 5.95)]
    public void HairpinLoop_AtTemperature_MatchesViennaRna(string closedLoop, double temperatureK, double expected)
    {
        double e = CalculateHairpinLoopEnergy(closedLoop[1..^1], closedLoop[0], closedLoop[^1], temperature: temperatureK);
        Assert.That(e, Is.EqualTo(expected).Within(Tol), $"{closedLoop} at {temperatureK} K");
    }

    [Test]
    public void HairpinLoop_DefaultTemperature_IsNndb37()
    {
        Assert.That(CalculateHairpinLoopEnergy("AAAA", 'G', 'C'), Is.EqualTo(4.5).Within(1e-9));
        Assert.That(CalculateHairpinLoopEnergy("AAAA", 'G', 'C', false, 310.15), Is.EqualTo(4.5).Within(1e-9));
    }

    #endregion

    #region Internal and bulge loops (eval_int_loop)

    [TestCase(1, 1, 'G', 'C', 'G', 'C', 273.15, -0.45)]   // GAGAAAACAC
    [TestCase(1, 1, 'G', 'C', 'G', 'C', 298.15, 0.45)]   // GAGAAAACAC
    [TestCase(1, 1, 'G', 'C', 'G', 'C', 333.15, 1.74)]   // GAGAAAACAC
    [TestCase(1, 1, 'G', 'C', 'G', 'C', 363.15, 2.84)]   // GAGAAAACAC
    [TestCase(1, 2, 'G', 'C', 'C', 'G', 273.15, 2.44)]   // GACAAAAGAAC
    [TestCase(1, 2, 'G', 'C', 'C', 'G', 298.15, 2.34)]   // GACAAAAGAAC
    [TestCase(1, 2, 'G', 'C', 'C', 'G', 333.15, 2.21)]   // GACAAAAGAAC
    [TestCase(1, 2, 'G', 'C', 'C', 'G', 363.15, 2.09)]   // GACAAAAGAAC
    [TestCase(2, 2, 'G', 'C', 'G', 'C', 273.15, 0.45)]   // GAAGAAAACAAC
    [TestCase(2, 2, 'G', 'C', 'G', 'C', 298.15, 1.02)]   // GAAGAAAACAAC
    [TestCase(2, 2, 'G', 'C', 'G', 'C', 333.15, 1.82)]   // GAAGAAAACAAC
    [TestCase(2, 2, 'G', 'C', 'G', 'C', 363.15, 2.51)]   // GAAGAAAACAAC
    [TestCase(2, 3, 'G', 'C', 'C', 'G', 273.15, 1.86)]   // GAACAAAAGAAAC
    [TestCase(2, 3, 'G', 'C', 'C', 'G', 298.15, 2.35)]   // GAACAAAAGAAAC
    [TestCase(2, 3, 'G', 'C', 'C', 'G', 333.15, 3.05)]   // GAACAAAAGAAAC
    [TestCase(2, 3, 'G', 'C', 'C', 'G', 363.15, 3.65)]   // GAACAAAAGAAAC
    [TestCase(3, 3, 'C', 'G', 'G', 'C', 273.15, 1.60)]   // CAAAGAAAACAAAG
    [TestCase(3, 3, 'C', 'G', 'G', 'C', 298.15, 1.87)]   // CAAAGAAAACAAAG
    [TestCase(3, 3, 'C', 'G', 'G', 'C', 333.15, 2.24)]   // CAAAGAAAACAAAG
    [TestCase(3, 3, 'C', 'G', 'G', 'C', 363.15, 2.56)]   // CAAAGAAAACAAAG
    [TestCase(1, 4, 'G', 'C', 'G', 'C', 273.15, 3.68)]   // GAGAAAACAAAAC
    [TestCase(1, 4, 'G', 'C', 'G', 'C', 298.15, 3.75)]   // GAGAAAACAAAAC
    [TestCase(1, 4, 'G', 'C', 'G', 'C', 333.15, 3.85)]   // GAGAAAACAAAAC
    [TestCase(1, 4, 'G', 'C', 'G', 'C', 363.15, 3.95)]   // GAGAAAACAAAAC
    [TestCase(0, 3, 'G', 'C', 'G', 'C', 273.15, 3.66)]   // GGAAAACAAAC
    [TestCase(0, 3, 'G', 'C', 'G', 'C', 298.15, 3.35)]   // GGAAAACAAAC
    [TestCase(0, 3, 'G', 'C', 'G', 'C', 333.15, 2.91)]   // GGAAAACAAAC
    [TestCase(0, 3, 'G', 'C', 'G', 'C', 363.15, 2.53)]   // GGAAAACAAAC
    [TestCase(2, 0, 'G', 'C', 'C', 'G', 273.15, 3.31)]   // GAACAAAAGC
    [TestCase(2, 0, 'G', 'C', 'C', 'G', 298.15, 2.96)]   // GAACAAAAGC
    [TestCase(2, 0, 'G', 'C', 'C', 'G', 333.15, 2.48)]   // GAACAAAAGC
    [TestCase(2, 0, 'G', 'C', 'C', 'G', 363.15, 2.06)]   // GAACAAAAGC
    [TestCase(1, 0, 'C', 'G', 'G', 'C', 273.15, 1.27)]   // CAGAAAACG
    [TestCase(1, 0, 'C', 'G', 'G', 'C', 298.15, 1.39)]   // CAGAAAACG
    [TestCase(1, 0, 'C', 'G', 'G', 'C', 333.15, 1.55)]   // CAGAAAACG
    [TestCase(1, 0, 'C', 'G', 'G', 'C', 363.15, 1.68)]   // CAGAAAACG
    [TestCase(0, 1, 'G', 'C', 'G', 'C', 273.15, 0.15)]   // GGAAAACAC
    [TestCase(0, 1, 'G', 'C', 'G', 'C', 298.15, 0.41)]   // GGAAAACAC
    [TestCase(0, 1, 'G', 'C', 'G', 'C', 333.15, 0.79)]   // GGAAAACAC
    [TestCase(0, 1, 'G', 'C', 'G', 'C', 363.15, 1.11)]   // GGAAAACAC
    [TestCase(4, 5, 'G', 'C', 'G', 'C', 273.15, 2.86)]   // GAAAAGAAAACAAAAAC
    [TestCase(4, 5, 'G', 'C', 'G', 'C', 298.15, 2.95)]   // GAAAAGAAAACAAAAAC
    [TestCase(4, 5, 'G', 'C', 'G', 'C', 333.15, 3.07)]   // GAAAAGAAAACAAAAAC
    [TestCase(4, 5, 'G', 'C', 'G', 'C', 363.15, 3.18)]   // GAAAAGAAAACAAAAAC
    public void InternalOrBulgeLoop_AtTemperature_MatchesViennaRna(
        int n1, int n2, char o5, char o3, char i5, char i3, double temperatureK, double expected)
    {
        // Unpaired bases are all A, the probe hairpin AAAA closes the inner pair.
        double e = CalculateInternalLoopEnergy(n1, n2, o5, o3, i5, i3, 'A', 'A', 'A', 'A', temperatureK);
        Assert.That(e, Is.EqualTo(expected).Within(Tol));
    }

    // (Vienna truncates the per-nt asymmetry term ninio(T) to 0.01 before multiplying by n_large - n_small, so very
    // asymmetric loops differ from the unrounded engine by up to 0.075 at 363 K; the probes here are symmetric.)
    // Direct bulge entry point: 3-nt bulge on the 3' strand between G-C and G-C (probe GCAAAAC... see above).
    [TestCase(273.15, 3.66)]   // GGAAAACAAAC
    [TestCase(298.15, 3.35)]   // GGAAAACAAAC
    [TestCase(333.15, 2.91)]   // GGAAAACAAAC
    [TestCase(363.15, 2.53)]   // GGAAAACAAAC
    public void BulgeLoop_ThreeNt_AtTemperature_MatchesViennaRna(double temperatureK, double expected)
        => Assert.That(CalculateBulgeLoopEnergy(3, 'A', 'G', 'C', 'G', 'C', 1, false, temperatureK), Is.EqualTo(expected).Within(Tol));

    // 1-nt bulge on the 5' strand: stack C-G / G-C plus bulge initiation; bulged A (no special-C bonus), one state.
    [TestCase(273.15, 1.27)]   // CAGAAAACG
    [TestCase(298.15, 1.39)]   // CAGAAAACG
    [TestCase(333.15, 1.55)]   // CAGAAAACG
    [TestCase(363.15, 1.68)]   // CAGAAAACG
    public void BulgeLoop_OneNt_AtTemperature_MatchesViennaRna(double temperatureK, double expected)
        => Assert.That(CalculateBulgeLoopEnergy(1, 'A', 'C', 'G', 'G', 'C', 1, true, temperatureK), Is.EqualTo(expected).Within(Tol));

    // The 1-nt bulge degeneracy term is −RT·ln(states) (NNDB bulge Example 1), so it scales with T.
    [TestCase(273.15)]
    [TestCase(333.15)]
    [TestCase(363.15)]
    public void BulgeLoop_Degeneracy_ScalesWithRT(double temperatureK)
    {
        double single = CalculateBulgeLoopEnergy(1, 'A', 'G', 'C', 'G', 'C', 1, true, temperatureK);
        double triple = CalculateBulgeLoopEnergy(1, 'A', 'G', 'C', 'G', 'C', 3, true, temperatureK);
        double rt = 1.98717 * temperatureK / 1000.0;
        Assert.That(single - triple, Is.EqualTo(rt * Math.Log(3)).Within(0.01));
    }

    #endregion

    #region Multibranch loop (linear model: a, b, c rescaled)

    [TestCase(3, 5, 273.15, 8.61)]
    [TestCase(4, 5, 273.15, 7.56)]
    [TestCase(3, 5, 298.15, 7.25)]
    [TestCase(4, 5, 298.15, 6.30)]
    [TestCase(3, 5, 333.15, 5.36)]
    [TestCase(4, 5, 333.15, 4.56)]
    [TestCase(3, 5, 363.15, 3.75)]
    [TestCase(4, 5, 363.15, 3.08)]
    public void MultibranchLoop_Linear_AtTemperature_MatchesViennaRnaParameters(
        int helices, int unpaired, double temperatureK, double expected)
        => Assert.That(CalculateMultibranchLoopEnergy(helices, unpaired, false, 0.0, temperatureK),
            Is.EqualTo(expected).Within(Tol));

    [Test]
    public void MultibranchLoop_Linear_DefaultTemperature_Is66()
    {
        Assert.That(CalculateMultibranchLoopEnergy(3, 5), Is.EqualTo(6.6).Within(1e-9));
        Assert.That(CalculateMultibranchLoopEnergy(3, 5, false, 0.0, 310.15), Is.EqualTo(6.6).Within(1e-9));
    }

    #endregion

    #region Helix energy (CalculateStemEnergy)

    // Helix energy = Σ stacks + terminal AU/GU at both ends. Expected: Σ eval_int_loop(stack) + n_AU/GU-ends · TerminalAU(T)
    // of the rescaled ViennaRNA parameter set; the probe is stem5' + AAAA + stem3'.
    [TestCase("GGGC", "GCCC", 273.15, -13.70)]
    [TestCase("GGGC", "GCCC", 298.15, -11.16)]
    [TestCase("GGGC", "GCCC", 333.15, -7.56)]
    [TestCase("GGGC", "GCCC", 363.15, -4.49)]
    [TestCase("AGCG", "CGCU", 273.15, -10.37)]
    [TestCase("AGCG", "CGCU", 298.15, -8.36)]
    [TestCase("AGCG", "CGCU", 333.15, -5.55)]
    [TestCase("AGCG", "CGCU", 363.15, -3.14)]
    [TestCase("GCGA", "UCGC", 273.15, -10.83)]
    [TestCase("GCGA", "UCGC", 298.15, -8.69)]
    [TestCase("GCGA", "UCGC", 333.15, -5.70)]
    [TestCase("GCGA", "UCGC", 363.15, -3.13)]
    [TestCase("GAGC", "GCUC", 273.15, -11.40)]
    [TestCase("GAGC", "GCUC", 298.15, -8.99)]
    [TestCase("GAGC", "GCUC", 333.15, -5.61)]
    [TestCase("GAGC", "GCUC", 363.15, -2.72)]
    public void StemEnergy_AtTemperature_MatchesViennaRnaParameters(string stem5, string stem3, double temperatureK, double expected)
    {
        string seq = stem5 + "AAAA" + stem3;
        var pairs = new List<BasePair>();
        for (int k = 0; k < stem5.Length; k++)
        {
            int j = seq.Length - 1 - k;
            pairs.Add(new BasePair(k, j, seq[k], seq[j], GetBasePairType(seq[k], seq[j])!.Value));
        }
        Assert.That(CalculateStemEnergy(seq, pairs, temperatureK), Is.EqualTo(expected).Within(Tol));
    }

    // The 5'GGUC/3'CUGG three-stack is rescaled with its NNDB enthalpy (dG37 -4.12, dH -30.80; Lu 2006 / NNDB GU pairs note b):
    // dG(T) = dH - (dH - dG37)*T/310.15 (A5). Full coverage: RnaSecondaryStructure_NnndbTermsTemperature_Tests.
    [TestCase(273.15, -7.3028)]
    [TestCase(333.15, -2.1415)]
    [TestCase(363.15, 0.4392)]
    public void StemEnergy_SpecialGgucStack_IsRescaledWithNndbEnthalpy(double temperatureK, double expected)
    {
        const string seq = "GGUCAAAAGGUC";
        var pairs = new List<BasePair>();
        for (int k = 0; k < 4; k++)
        {
            int j = seq.Length - 1 - k;
            pairs.Add(new BasePair(k, j, seq[k], seq[j], GetBasePairType(seq[k], seq[j])!.Value));
        }
        Assert.That(CalculateStemEnergy(seq, pairs, temperatureK), Is.EqualTo(expected).Within(1e-4));
    }

    [Test]
    public void StemEnergy_DefaultTemperature_IsNndb37()
    {
        // GGGC/GCCC, no AU/GU end: 5'GG/3'CC -3.26 twice and 5'GC/3'CG -3.42 (NNDB 37 °C stacks).
        const string seq = "GGGCAAAAGCCC";
        var pairs = new List<BasePair>();
        for (int k = 0; k < 4; k++)
        {
            int j = seq.Length - 1 - k;
            pairs.Add(new BasePair(k, j, seq[k], seq[j], GetBasePairType(seq[k], seq[j])!.Value));
        }
        Assert.That(CalculateStemEnergy(seq, pairs), Is.EqualTo(CalculateStemEnergy(seq, pairs, 310.15)));
        Assert.That(CalculateStemEnergy(seq, pairs), Is.EqualTo(-9.94).Within(1e-9));
    }

    #endregion

    #region Dangling ends and terminal mismatches (exterior-loop evaluation, d2)

    // Expected = eval_structure(with neighbour bases) − eval_structure(bare stem-loop): the exterior-loop term
    // dangle3 / dangle5 / mismatchExt of the helix end at that temperature.
    [TestCase('G', 'C', 'A', true, 273.15, -1.85)]
    [TestCase('G', 'C', 'A', false, 273.15, -0.72)]
    [TestCase('G', 'C', 'A', true, 298.15, -1.34)]
    [TestCase('G', 'C', 'A', false, 298.15, -0.57)]
    [TestCase('G', 'C', 'A', true, 333.15, -0.63)]
    [TestCase('G', 'C', 'A', false, 333.15, -0.35)]
    [TestCase('G', 'C', 'A', true, 363.15, -0.02)]
    [TestCase('G', 'C', 'A', false, 363.15, -0.17)]
    [TestCase('G', 'C', 'G', true, 273.15, -1.90)]
    [TestCase('G', 'C', 'G', false, 273.15, -0.08)]
    [TestCase('G', 'C', 'G', true, 298.15, -1.49)]
    [TestCase('G', 'C', 'G', false, 298.15, -0.16)]
    [TestCase('G', 'C', 'G', true, 333.15, -0.92)]
    [TestCase('G', 'C', 'G', false, 333.15, -0.27)]
    [TestCase('G', 'C', 'G', true, 363.15, -0.42)]
    [TestCase('G', 'C', 'G', false, 363.15, -0.37)]
    [TestCase('C', 'G', 'A', true, 273.15, -2.57)]
    [TestCase('C', 'G', 'A', false, 273.15, -0.36)]
    [TestCase('C', 'G', 'A', true, 298.15, -1.98)]
    [TestCase('C', 'G', 'A', false, 298.15, -0.25)]
    [TestCase('C', 'G', 'A', true, 333.15, -1.15)]
    [TestCase('C', 'G', 'A', false, 333.15, -0.09)]
    [TestCase('C', 'G', 'A', true, 363.15, -0.45)]
    [TestCase('C', 'G', 'A', false, 363.15, 0.00)]
    [TestCase('C', 'G', 'G', true, 273.15, -2.52)]
    [TestCase('C', 'G', 'G', false, 273.15, -0.54)]
    [TestCase('C', 'G', 'G', true, 298.15, -1.96)]
    [TestCase('C', 'G', 'G', false, 298.15, -0.17)]
    [TestCase('C', 'G', 'G', true, 333.15, -1.18)]
    [TestCase('C', 'G', 'G', false, 333.15, 0.00)]
    [TestCase('C', 'G', 'G', true, 363.15, -0.52)]
    [TestCase('C', 'G', 'G', false, 363.15, 0.00)]
    [TestCase('A', 'U', 'A', true, 273.15, -1.28)]
    [TestCase('A', 'U', 'A', false, 273.15, -0.32)]
    [TestCase('A', 'U', 'A', true, 298.15, -0.95)]
    [TestCase('A', 'U', 'A', false, 298.15, -0.30)]
    [TestCase('A', 'U', 'A', true, 333.15, -0.49)]
    [TestCase('A', 'U', 'A', false, 333.15, -0.28)]
    [TestCase('A', 'U', 'A', true, 363.15, -0.09)]
    [TestCase('A', 'U', 'A', false, 363.15, -0.26)]
    [TestCase('A', 'U', 'G', true, 273.15, -1.36)]
    [TestCase('A', 'U', 'G', false, 273.15, -0.10)]
    [TestCase('A', 'U', 'G', true, 298.15, -0.98)]
    [TestCase('A', 'U', 'G', false, 298.15, -0.16)]
    [TestCase('A', 'U', 'G', true, 333.15, -0.45)]
    [TestCase('A', 'U', 'G', false, 333.15, -0.25)]
    [TestCase('A', 'U', 'G', true, 363.15, 0.00)]
    [TestCase('A', 'U', 'G', false, 363.15, -0.33)]
    [TestCase('U', 'G', 'A', true, 273.15, -1.29)]
    [TestCase('U', 'G', 'A', false, 273.15, -0.07)]
    [TestCase('U', 'G', 'A', true, 298.15, -0.89)]
    [TestCase('U', 'G', 'A', false, 298.15, -0.22)]
    [TestCase('U', 'G', 'A', true, 333.15, -0.32)]
    [TestCase('U', 'G', 'A', false, 333.15, -0.44)]
    [TestCase('U', 'G', 'A', true, 363.15, 0.00)]
    [TestCase('U', 'G', 'A', false, 363.15, -0.62)]
    [TestCase('U', 'G', 'G', true, 273.15, -1.30)]
    [TestCase('U', 'G', 'G', false, 273.15, -0.26)]
    [TestCase('U', 'G', 'G', true, 298.15, -0.89)]
    [TestCase('U', 'G', 'G', false, 298.15, -0.35)]
    [TestCase('U', 'G', 'G', true, 333.15, -0.32)]
    [TestCase('U', 'G', 'G', false, 333.15, -0.48)]
    [TestCase('U', 'G', 'G', true, 363.15, 0.00)]
    [TestCase('U', 'G', 'G', false, 363.15, -0.58)]
    public void DanglingEnd_AtTemperature_MatchesViennaRna(char closing5, char closing3, char dangling, bool is3Prime,
        double temperatureK, double expected)
        => Assert.That(GetDanglingEndEnergy(closing5, closing3, dangling, is3Prime, temperatureK), Is.EqualTo(expected).Within(Tol));

    [TestCase('G', 'C', 'A', 'A', 273.15, -1.58)]
    [TestCase('G', 'C', 'A', 'A', 298.15, -1.25)]
    [TestCase('G', 'C', 'A', 'A', 333.15, -0.79)]
    [TestCase('G', 'C', 'A', 'A', 363.15, -0.39)]
    [TestCase('G', 'C', 'G', 'A', 273.15, -2.25)]
    [TestCase('G', 'C', 'G', 'A', 298.15, -1.81)]
    [TestCase('G', 'C', 'G', 'A', 333.15, -1.19)]
    [TestCase('G', 'C', 'G', 'A', 363.15, -0.66)]
    [TestCase('G', 'C', 'A', 'G', 273.15, -1.81)]
    [TestCase('G', 'C', 'A', 'G', 298.15, -1.46)]
    [TestCase('G', 'C', 'A', 'G', 333.15, -0.98)]
    [TestCase('G', 'C', 'A', 'G', 363.15, -0.56)]
    [TestCase('G', 'C', 'C', 'U', 273.15, -0.94)]
    [TestCase('G', 'C', 'C', 'U', 298.15, -0.64)]
    [TestCase('G', 'C', 'C', 'U', 333.15, -0.22)]
    [TestCase('G', 'C', 'C', 'U', 363.15, 0.00)]
    [TestCase('C', 'G', 'A', 'A', 273.15, -2.40)]
    [TestCase('C', 'G', 'A', 'A', 298.15, -1.79)]
    [TestCase('C', 'G', 'A', 'A', 333.15, -0.93)]
    [TestCase('C', 'G', 'A', 'A', 363.15, -0.20)]
    [TestCase('C', 'G', 'G', 'A', 273.15, -2.21)]
    [TestCase('C', 'G', 'G', 'A', 298.15, -1.66)]
    [TestCase('C', 'G', 'G', 'A', 333.15, -0.89)]
    [TestCase('C', 'G', 'G', 'A', 363.15, -0.23)]
    [TestCase('C', 'G', 'A', 'G', 273.15, -1.90)]
    [TestCase('C', 'G', 'A', 'G', 298.15, -1.56)]
    [TestCase('C', 'G', 'A', 'G', 333.15, -1.08)]
    [TestCase('C', 'G', 'A', 'G', 363.15, -0.68)]
    [TestCase('C', 'G', 'C', 'U', 273.15, -1.02)]
    [TestCase('C', 'G', 'C', 'U', 298.15, -0.87)]
    [TestCase('C', 'G', 'C', 'U', 333.15, -0.65)]
    [TestCase('C', 'G', 'C', 'U', 363.15, -0.47)]
    [TestCase('A', 'U', 'A', 'A', 273.15, -1.16)]
    [TestCase('A', 'U', 'A', 'A', 298.15, -0.91)]
    [TestCase('A', 'U', 'A', 'A', 333.15, -0.57)]
    [TestCase('A', 'U', 'A', 'A', 363.15, -0.27)]
    [TestCase('A', 'U', 'G', 'A', 273.15, -1.07)]
    [TestCase('A', 'U', 'G', 'A', 298.15, -0.88)]
    [TestCase('A', 'U', 'G', 'A', 333.15, -0.62)]
    [TestCase('A', 'U', 'G', 'A', 363.15, -0.40)]
    [TestCase('A', 'U', 'A', 'G', 273.15, -1.12)]
    [TestCase('A', 'U', 'A', 'G', 298.15, -0.90)]
    [TestCase('A', 'U', 'A', 'G', 333.15, -0.59)]
    [TestCase('A', 'U', 'A', 'G', 363.15, -0.33)]
    [TestCase('A', 'U', 'C', 'U', 273.15, -0.65)]
    [TestCase('A', 'U', 'C', 'U', 298.15, -0.68)]
    [TestCase('A', 'U', 'C', 'U', 333.15, -0.72)]
    [TestCase('A', 'U', 'C', 'U', 363.15, -0.76)]
    [TestCase('U', 'G', 'A', 'A', 273.15, -1.45)]
    [TestCase('U', 'G', 'A', 'A', 298.15, -1.14)]
    [TestCase('U', 'G', 'A', 'A', 333.15, -0.71)]
    [TestCase('U', 'G', 'A', 'A', 363.15, -0.35)]
    [TestCase('U', 'G', 'G', 'A', 273.15, -0.07)]
    [TestCase('U', 'G', 'G', 'A', 298.15, -0.36)]
    [TestCase('U', 'G', 'G', 'A', 333.15, -0.76)]
    [TestCase('U', 'G', 'G', 'A', 363.15, -1.11)]
    [TestCase('U', 'G', 'A', 'G', 273.15, -2.03)]
    [TestCase('U', 'G', 'A', 'G', 298.15, -1.40)]
    [TestCase('U', 'G', 'A', 'G', 333.15, -0.52)]
    [TestCase('U', 'G', 'A', 'G', 363.15, 0.00)]
    [TestCase('U', 'G', 'C', 'U', 273.15, -0.65)]
    [TestCase('U', 'G', 'C', 'U', 298.15, -0.55)]
    [TestCase('U', 'G', 'C', 'U', 333.15, -0.40)]
    [TestCase('U', 'G', 'C', 'U', 363.15, -0.27)]
    public void TerminalMismatch_AtTemperature_MatchesViennaRna(char closing5, char closing3, char mismatch5, char mismatch3,
        double temperatureK, double expected)
        => Assert.That(GetTerminalMismatchEnergy(closing5, closing3, mismatch5, mismatch3, temperatureK),
            Is.EqualTo(expected).Within(Tol));

    #endregion

    #region Validation

    [TestCase(0.0)]
    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void InvalidTemperature_Throws(double temperatureK)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateHairpinLoopEnergy("AAAA", 'G', 'C', false, temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateInternalLoopEnergy(1, 1, 'G', 'C', 'G', 'C', 'A', 'A', 'A', 'A', temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateBulgeLoopEnergy(1, 'A', 'G', 'C', 'G', 'C', 1, null, temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMultibranchLoopEnergy(3, 0, false, 0.0, temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateStemEnergy("GGGAAAACCC", new List<BasePair>(), temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetDanglingEndEnergy('G', 'C', 'A', true, temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetTerminalMismatchEnergy('G', 'C', 'A', 'A', temperatureK));
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictStructure("GGGAAAACCC", temperature: temperatureK));
        // FindStemLoops validates eagerly (before the first MoveNext).
        Assert.Throws<ArgumentOutOfRangeException>(() => FindStemLoops("GGGAAAACCC", temperature: temperatureK));
    }

    #endregion

    #region FindStemLoops / PredictStructure at temperature

    // GGGAAAACCC (((....))): eval_structure at 273.15 / 298.15 / 310.15 / 333.15 / 363.15 K.
    [TestCase("GGGAAAACCC", "(((....)))", 273.15, -5.00)]
    [TestCase("GGGAAAACCC", "(((....)))", 298.15, -2.99)]
    [TestCase("GGGAAAACCC", "(((....)))", 310.15, -2.02)]
    [TestCase("GGGAAAACCC", "(((....)))", 333.15, -0.14)]
    [TestCase("GGGAAAACCC", "(((....)))", 363.15, 2.30)]
    [TestCase("GGGGAAAACCCC", "((((....))))", 273.15, -9.46)]
    [TestCase("GGGGAAAACCCC", "((((....))))", 333.15, -2.64)]
    [TestCase("GGGGAAAACCCC", "((((....))))", 363.15, 0.78)]
    [TestCase("AUGCAAAAGCAU", "((((....))))", 273.15, -6.03)]
    [TestCase("AUGCAAAAGCAU", "((((....))))", 333.15, 0.39)]
    [TestCase("AUGCAAAAGCAU", "((((....))))", 363.15, 3.60)]
    [TestCase("GCGGAAAACCGC", "((((....))))", 273.15, -8.66)]
    [TestCase("GCGGAAAACCGC", "((((....))))", 333.15, -1.94)]
    [TestCase("GCGGAAAACCGC", "((((....))))", 363.15, 1.42)]
    public void FindStemLoops_PerfectStem_TotalEnergy_MatchesViennaEvalStructure(
        string seq, string expectedDotBracket, double temperatureK, double expected)
    {
        var loops = FindStemLoops(seq, minStemLength: 3, temperature: temperatureK).ToList();
        var loop = loops.Single(sl => sl.Start == 0 && sl.End == seq.Length - 1 && sl.DotBracketNotation == expectedDotBracket);
        Assert.That(loop.TotalFreeEnergy, Is.EqualTo(expected).Within(StructTol));
        // Same free energy as the canonical structure evaluator at that temperature.
        Assert.That(loop.TotalFreeEnergy, Is.EqualTo(CalculateFreeEnergy(seq, expectedDotBracket, temperatureK)).Within(1e-9));
        // Stem + hairpin loop = total (no A-U closed special hexaloop here).
        double hairpin = CalculateHairpinLoopEnergy(loop.Loop.Sequence, seq[loop.Stem.End5Prime], seq[loop.Stem.Start3Prime],
            temperature: temperatureK);
        Assert.That(loop.Stem.FreeEnergy + hairpin, Is.EqualTo(loop.TotalFreeEnergy).Within(0.02));
    }

    [Test]
    public void FindStemLoops_DefaultTemperature_EqualsExplicit310_15()
    {
        var a = FindStemLoops("GGGGAAAACCCC").ToList();
        var b = FindStemLoops("GGGGAAAACCCC", temperature: 310.15).ToList();
        Assert.That(b.Select(x => (x.Start, x.End, x.TotalFreeEnergy)), Is.EqualTo(a.Select(x => (x.Start, x.End, x.TotalFreeEnergy))));
    }

    [TestCase("GCGGGGCGUGACGAGCGGGGGGC", 273.15, 0, 15, "((..(......)..))", -6.00)]
    [TestCase("GCGGGGCGUGACGAGCGGGGGGC", 310.15, 0, 22, "((....(((.....)))....))", -3.64)]
    public void FindStemLoops_WithInternalLoops_StemDependsOnTemperature(
        string seq, double temperatureK, int start, int end, string expectedDotBracketOfSubsequence, double expectedEnergy)
    {
        var loops = FindStemLoops(seq, maxInternalLoopSize: 30, temperature: temperatureK).ToList();
        // Several hairpin loops (sizes) can share the outer pair; the minimum-free-energy candidate of this extent is ViennaRNA's fold.
        var best = loops.Where(sl => sl.Start == start && sl.End == end).OrderBy(sl => sl.TotalFreeEnergy).First();
        Assert.That(best.DotBracketNotation.Substring(start, end - start + 1), Is.EqualTo(expectedDotBracketOfSubsequence));
        Assert.That(best.TotalFreeEnergy, Is.EqualTo(expectedEnergy).Within(StructTol));
    }

    [Test]
    public void PredictStructure_DefaultTemperature_EqualsExplicit310_15_And_MinusTwoPointZeroTwo()
    {
        var a = PredictStructure("GGGAAAACCC");
        var b = PredictStructure("GGGAAAACCC", temperature: 310.15);
        Assert.That(a.DotBracket, Is.EqualTo("(((....)))"));
        Assert.That(a.MinimumFreeEnergy, Is.EqualTo(-2.02).Within(1e-9));
        Assert.That(b.MinimumFreeEnergy, Is.EqualTo(a.MinimumFreeEnergy));
    }

    // PredictStructure picks the stem-loop set of minimum energy at the temperature: the structure energy equals the
    // canonical evaluator and ViennaRNA's eval_structure; at 90 °C the hairpin is no longer stable (ΔG = +2.30) and the
    // open chain (ΔG = 0) is returned.
    [TestCase(273.15, -5.00)]
    [TestCase(298.15, -2.99)]
    [TestCase(333.15, -0.14)]
    public void PredictStructure_AtTemperature_EnergyMatchesVienna(double temperatureK, double expected)
    {
        var s = PredictStructure("GGGAAAACCC", temperature: temperatureK);
        Assert.That(s.DotBracket, Is.EqualTo("(((....)))"));
        Assert.That(s.MinimumFreeEnergy, Is.EqualTo(expected).Within(StructTol));
        Assert.That(s.MinimumFreeEnergy, Is.EqualTo(CalculateFreeEnergy("GGGAAAACCC", s.DotBracket, temperatureK)).Within(1e-9));
    }

    [Test]
    public void PredictStructure_HotTemperature_ReturnsOpenChain()
    {
        var s = PredictStructure("GGGAAAACCC", temperature: 363.15);
        Assert.That(s.BasePairs, Is.Empty);
        Assert.That(s.DotBracket, Is.EqualTo(".........."));
        Assert.That(s.MinimumFreeEnergy, Is.EqualTo(0.0));
        // The candidate itself is still enumerated, with the (positive) ViennaRNA energy.
        var candidate = FindStemLoops("GGGAAAACCC", temperature: 363.15).Single();
        Assert.That(candidate.TotalFreeEnergy, Is.EqualTo(2.30).Within(StructTol));
    }

    #endregion
}
