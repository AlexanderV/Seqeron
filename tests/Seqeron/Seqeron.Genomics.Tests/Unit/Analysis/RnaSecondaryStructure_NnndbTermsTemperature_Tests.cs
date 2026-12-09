// RNA-ENERGY-001 / RNA-HAIRPIN-001 / RNA-STRUCT-001 — NNDB-only Turner 2004 terms at T != 37 C (audit A5).
// Evidence: docs/Evidence/RNA-ENERGY-001-Evidence.md and RNA-STRUCT-001-Evidence.md (section "NNDB-only terms: enthalpies").
// TestSpec: tests/TestSpecs/RNA-ENERGY-001.md.
//
// ViennaRNA has none of these terms, so there is no ViennaRNA oracle; every expected number is the NNDB published pair
// (dG37, dH) pushed through ViennaRNA's rescaling dG(T) = dH - (dH - dG37) * T / 310.15 (RESCALE_dG), computed outside C#:
//   special GU closure   -2.2  / -14.8     NNDB parameter_tables/turner_2004_rnastructure/turner_2004_hairpin_mismatch.htm
//   all-C loop A, B, C3  0.3 / 3.4, 1.6 / 7.6, 1.5 / 18.6                        (same page; RNAstructure rna.miscloop.dh)
//   special C bulge      -0.9  / 0         turner_2004_bulge_loop.html
//   5'GGUC/3'CUGG        -4.12 / -30.80    turner_2004_gu_pair.htm, note b
//   efn2 multibranch     a 9.25/38.9, b 0.91/12.9, c -0.63/-11.9, strain 3.14/27.1   turner_2004_multi_branch.htm
//   coaxial              discontinuous stack -2.1/-8.46; WC -0.4/-0.4; GU -0.2/-0.2   turner_2004_coax.html
//                        flush = helical stack, mismatch-mediated = terminal mismatch dG/dH (turner_2004_terminal_mismatch_dg/dh.txt)
// Worked NNDB examples fix the T -> 0 limit (dG(T->0) = dH): multibranch dH initiation 17.1 (NNDB 9.3), flush AU/CG -11.40,
// AU/GG mismatch coaxial stack -3.5 - 8.46 = -11.96 (NNDB 8.4). At 310.15 K every value is the unchanged 37 C NNDB number.

using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_NnndbTermsTemperature_Tests
{
    private const double Tol = 1e-9;
    private const double NearZeroKelvin = 1e-7; // dG(T -> 0) = dH

    private static double Rescale(double dG37, double dH, double kelvin) => dH - (dH - dG37) * kelvin / 310.15;

    #region Special GU closure (hairpin)

    [TestCase(273.15, -3.7031)]
    [TestCase(298.15, -2.6875)]
    [TestCase(333.15, -1.2656)]
    [TestCase(363.15, -0.0468)]
    [TestCase(310.15, -2.2)]
    public void SpecialGuClosure_IsRescaledWithNndbEnthalpy(double kelvin, double expected)
    {
        double with = CalculateHairpinLoopEnergy("AAAA", 'G', 'U', true, kelvin);
        double without = CalculateHairpinLoopEnergy("AAAA", 'G', 'U', false, kelvin);
        Assert.That(with - without, Is.EqualTo(expected).Within(1e-4));
        Assert.That(with - without, Is.EqualTo(Rescale(-2.2, -14.8, kelvin)).Within(Tol));
    }

    [Test]
    public void SpecialGuClosure_NearZeroKelvin_IsNndbEnthalpy()
        => Assert.That(CalculateHairpinLoopEnergy("AAAA", 'G', 'U', true, NearZeroKelvin)
                       - CalculateHairpinLoopEnergy("AAAA", 'G', 'U', false, NearZeroKelvin), Is.EqualTo(-14.8).Within(1e-5));

    #endregion

    #region All-C hairpin loops (A*n + B for n > 3, C3 for n = 3)

    // E(all-C loop) - E(same-size loop with the same first mismatch, not all C) isolates the penalty exactly.
    [TestCase(273.15, 4.9951)]
    [TestCase(298.15, 3.5119)]
    [TestCase(333.15, 1.4355)]
    [TestCase(363.15, -0.3443)]
    [TestCase(310.15, 2.8)]
    public void AllC_Loop4_IsRescaledWithNndbEnthalpies(double kelvin, double expected)
    {
        double penalty = CalculateHairpinLoopEnergy("CCCC", 'G', 'C', false, kelvin)
                       - CalculateHairpinLoopEnergy("CAAC", 'G', 'C', false, kelvin);
        Assert.That(penalty, Is.EqualTo(expected).Within(1e-4));
        Assert.That(penalty, Is.EqualTo(4 * Rescale(0.3, 3.4, kelvin) + Rescale(1.6, 7.6, kelvin)).Within(Tol));
    }

    [TestCase(273.15, 6.3347)]
    [TestCase(333.15, 1.5757)]
    [TestCase(363.15, -0.8038)]
    [TestCase(310.15, 3.4)]
    public void AllC_Loop6_IsRescaledWithNndbEnthalpies(double kelvin, double expected)
    {
        double penalty = CalculateHairpinLoopEnergy("CCCCCC", 'G', 'C', false, kelvin)
                       - CalculateHairpinLoopEnergy("CAAAAC", 'G', 'C', false, kelvin);
        Assert.That(penalty, Is.EqualTo(expected).Within(1e-4));
    }

    [TestCase(273.15, 3.54)]
    [TestCase(298.15, 2.1616)]
    [TestCase(333.15, 0.2319)]
    [TestCase(363.15, -1.4221)]
    [TestCase(310.15, 1.5)]
    public void AllC_Loop3_IsRescaledWithNndbEnthalpy(double kelvin, double expected)
    {
        double penalty = CalculateHairpinLoopEnergy("CCC", 'G', 'C', false, kelvin)
                       - CalculateHairpinLoopEnergy("CAC", 'G', 'C', false, kelvin);
        Assert.That(penalty, Is.EqualTo(expected).Within(1e-4));
    }

    [Test]
    public void AllC_NearZeroKelvin_IsNndbEnthalpy()
    {
        double p4 = CalculateHairpinLoopEnergy("CCCC", 'G', 'C', false, NearZeroKelvin) - CalculateHairpinLoopEnergy("CAAC", 'G', 'C', false, NearZeroKelvin);
        double p3 = CalculateHairpinLoopEnergy("CCC", 'G', 'C', false, NearZeroKelvin) - CalculateHairpinLoopEnergy("CAC", 'G', 'C', false, NearZeroKelvin);
        Assert.That(p4, Is.EqualTo(4 * 3.4 + 7.6).Within(1e-5));
        Assert.That(p3, Is.EqualTo(18.6).Within(1e-5));
    }

    #endregion

    #region Special C bulge

    // Bulged C next to a paired C vs bulged A in the same closing context: only the special-C bonus differs (dG -0.9, dH 0).
    [TestCase(273.15, -0.7926)]
    [TestCase(298.15, -0.8652)]
    [TestCase(333.15, -0.9667)]
    [TestCase(363.15, -1.0538)]
    [TestCase(310.15, -0.9)]
    public void SpecialCBulge_IsRescaledWithNndbEnthalpy(double kelvin, double expected)
    {
        double bonus = CalculateBulgeLoopEnergy(1, 'C', 'C', 'G', 'G', 'C', 1, true, kelvin)
                     - CalculateBulgeLoopEnergy(1, 'A', 'C', 'G', 'G', 'C', 1, true, kelvin);
        Assert.That(bonus, Is.EqualTo(expected).Within(1e-4));
        Assert.That(bonus, Is.EqualTo(Rescale(-0.9, 0.0, kelvin)).Within(Tol));
    }

    [Test]
    public void SpecialCBulge_NoAdjacentC_HasNoBonusAtAnyTemperature()
    {
        double c = CalculateBulgeLoopEnergy(1, 'C', 'G', 'C', 'G', 'C', 1, true, 333.15);
        double a = CalculateBulgeLoopEnergy(1, 'A', 'G', 'C', 'G', 'C', 1, true, 333.15);
        Assert.That(c, Is.EqualTo(a).Within(Tol));
    }

    #endregion

    #region 5'GGUC/3'CUGG three-stack

    [TestCase(273.15, -7.3028)]
    [TestCase(298.15, -5.1523)]
    [TestCase(333.15, -2.1415)]
    [TestCase(363.15, 0.4392)]
    [TestCase(310.15, -4.12)]
    public void GgucCuggStack_IsRescaledWithNndbEnthalpy(double kelvin, double expected)
    {
        Assert.That(CalculateStemEnergy("GGUCAAAAGGUC", Stem("GGUCAAAAGGUC", 4), kelvin), Is.EqualTo(expected).Within(1e-4));
        Assert.That(expected, Is.EqualTo(Rescale(-4.12, -30.80, kelvin)).Within(1e-4));
    }

    [Test]
    public void GgucCuggStack_NearZeroKelvin_IsNndbEnthalpy()
        => Assert.That(CalculateStemEnergy("GGUCAAAAGGUC", Stem("GGUCAAAAGGUC", 4), NearZeroKelvin), Is.EqualTo(-30.80).Within(1e-5));

    // The folding engine and the structure evaluator use the same rescaled three-stack: the hairpin-closed GGUC helix evaluates
    // to stem + loop at every temperature, and the MFE equals the evaluator's energy of its own structure.
    [TestCase(273.15)]
    [TestCase(333.15)]
    public void GgucCuggStack_EngineAndEvaluatorAgree(double kelvin)
    {
        const string seq = "GGUCAAAAGGUC";
        var mfe = CalculateMfeStructure(seq, 3, kelvin);
        Assert.That(mfe.FreeEnergy, Is.EqualTo(CalculateFreeEnergy(seq, mfe.DotBracket, kelvin)).Within(1e-9));
    }

    private static List<BasePair> Stem(string seq, int length)
    {
        var pairs = new List<BasePair>();
        for (int k = 0; k < length; k++)
        {
            int j = seq.Length - 1 - k;
            pairs.Add(new BasePair(k, j, seq[k], seq[j], GetBasePairType(seq[k], seq[j])!.Value));
        }
        return pairs;
    }

    #endregion

    #region NNDB efn2 multibranch (a, b, c, strain)

    // Four helices, asymmetry capped at 2.0: dG37 = 9.25 + 0.91*2 - 0.63*4 = 8.55, dH = 38.9 + 12.9*2 - 11.9*4 = 17.1 (NNDB 9.3).
    [TestCase(273.15, 9.5700)]
    [TestCase(298.15, 8.8808)]
    [TestCase(333.15, 7.9160)]
    [TestCase(363.15, 7.0889)]
    [TestCase(310.15, 8.55)]
    public void Efn2Multibranch_FourWay_IsRescaledWithNndbEnthalpies(double kelvin, double expected)
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, 0.0, kelvin), Is.EqualTo(expected).Within(1e-4));

    [Test]
    public void Efn2Multibranch_NearZeroKelvin_IsNndbEnthalpyInitiation()
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, 0.0, NearZeroKelvin), Is.EqualTo(17.1).Within(1e-5)); // NNDB 9.3 example

    // Strained three-way junction, gaps (1,0,0): asymmetry 2/3, dG37 = 9.25 + 0.91*2/3 - 0.63*3 + 3.14, dH = 38.9 + 12.9*2/3 - 11.9*3 + 27.1.
    [TestCase(273.15, 14.4223)]
    [TestCase(298.15, 12.1820)]
    [TestCase(333.15, 9.0456)]
    [TestCase(363.15, 6.3572)]
    public void Efn2Multibranch_StrainedThreeWay_IsRescaled(double kelvin, double expected)
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { 1, 0, 0 }, 0.0, kelvin), Is.EqualTo(expected).Within(1e-4));

    [Test]
    public void Efn2Multibranch_StackingEnergy_IsAddedAsGiven()
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, -5.9, 333.15), Is.EqualTo(7.9160 - 5.9).Within(1e-4));

    [Test]
    public void Efn2Multibranch_DefaultTemperature_IsUnchangedNndb37()
    {
        Assert.That(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }), Is.EqualTo(8.55));
        Assert.That(CalculateMultibranchLoopEnergy(new[] { 1, 0, 0 }), Is.EqualTo(11.11)); // 11.1067 rounded to 0.01 as tabulated
        Assert.That(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, 0.0, 310.15), Is.EqualTo(CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 })));
    }

    [Test]
    public void Efn2Multibranch_InvalidTemperature_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, 0.0, 0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMultibranchLoopEnergy(new[] { 0, 6, 0, 6 }, 0.0, double.NaN));
    }

    #endregion

    #region Coaxial stacking

    // Flush coaxial stack = helical stack for dG and dH: A.U followed by C.G, dG37 -2.24, dH -11.40 (NNDB 8.4).
    [TestCase(273.15, -3.3328)]
    [TestCase(298.15, -2.5944)]
    [TestCase(333.15, -1.5607)]
    [TestCase(363.15, -0.6747)]
    [TestCase(310.15, -2.24)]
    public void FlushCoaxial_IsRescaledWithHelicalStackEnthalpy(double kelvin, double expected)
        => Assert.That(CalculateFlushCoaxialStacking('A', 'U', 'C', 'G', kelvin), Is.EqualTo(expected).Within(1e-4));

    [Test]
    public void FlushCoaxial_NearZeroKelvin_IsNndbEnthalpy()
        => Assert.That(CalculateFlushCoaxialStacking('A', 'U', 'C', 'G', NearZeroKelvin), Is.EqualTo(-11.40).Within(1e-5));

    // Mismatch-mediated: A.U followed by a GG mismatch: dG37 -0.8 - 2.1 = -2.9, dH -3.5 - 8.46 = -11.96 (NNDB 8.4).
    [TestCase(273.15, -3.9808)]
    [TestCase(298.15, -3.2505)]
    [TestCase(333.15, -2.2281)]
    [TestCase(363.15, -1.3518)]
    [TestCase(310.15, -2.9)]
    public void MismatchCoaxial_IsRescaledWithTerminalMismatchAndDiscontinuousStackEnthalpies(double kelvin, double expected)
    {
        Assert.That(CalculateMismatchCoaxialStacking('A', 'U', 'G', 'G', kelvin), Is.EqualTo(expected).Within(1e-4));
        Assert.That(expected, Is.EqualTo(Rescale(-0.8, -3.5, kelvin) + Rescale(-2.1, -8.46, kelvin)).Within(1e-4));
    }

    [Test]
    public void MismatchCoaxial_NearZeroKelvin_IsNndbEnthalpy()
        => Assert.That(CalculateMismatchCoaxialStacking('A', 'U', 'G', 'G', NearZeroKelvin), Is.EqualTo(-11.96).Within(1e-5)); // -3.5 - 8.46

    // A mismatch that could pair (here G.C, bonus -0.4 for dG and dH) keeps the bonus constant while the rest rescales:
    // terminal mismatch A.U / GC dG37 -1.0, dH +2.0 (NNDB terminal mismatch tables).
    [TestCase(273.15)]
    [TestCase(333.15)]
    [TestCase(363.15)]
    public void MismatchCoaxial_WatsonCrickBonus_IsTemperatureIndependent(double kelvin)
    {
        double expected = Rescale(-1.0, 2.0, kelvin) + Rescale(-2.1, -8.46, kelvin) - 0.4;
        Assert.That(CalculateMismatchCoaxialStacking('A', 'U', 'G', 'C', kelvin), Is.EqualTo(expected).Within(1e-9));
    }

    [Test]
    public void MismatchCoaxial_DefaultTemperature_IsUnchangedNndb37()
    {
        Assert.That(CalculateMismatchCoaxialStacking('A', 'U', 'G', 'G'), Is.EqualTo(-2.9));
        Assert.That(CalculateMismatchCoaxialStacking('A', 'U', 'G', 'C'), Is.EqualTo(-3.5));
        Assert.That(CalculateFlushCoaxialStacking('A', 'U', 'C', 'G'), Is.EqualTo(-2.24));
    }

    [Test]
    public void Coaxial_InvalidTemperature_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateFlushCoaxialStacking('A', 'U', 'C', 'G', -1.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMismatchCoaxialStacking('A', 'U', 'G', 'G', 0.0));
    }

    #endregion
}
