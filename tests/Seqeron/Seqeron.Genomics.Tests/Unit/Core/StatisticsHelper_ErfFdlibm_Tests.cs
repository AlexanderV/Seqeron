// StatisticsHelper.ErfFdlibm -- B10 R4-WP3 (A21-15, F490): the private Alignment/FdlibmErf.cs (Sun fdlibm s_erf.c, the erf behind CPython math.erf,
// used by the BESST log-normal gap estimator) was moved here next to Erf (A&S 7.1.26, 1.5e-7) and ErfAccurate. Reference values: CPython
// math.erf (repr, last digit), oracle tools/review/oracles/B10/statshelper_erf_fdlibm_oracle.py. The BESST bit-parity tests stay green unchanged.

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_ErfFdlibm_Tests
{
    private static readonly (double X, double Erf)[] Reference =
    {
        (0.0, 0.0),
        (1e-10, 1.1283791670955126e-10),
        (1e-300, 1.1283791670955126e-300),
        (0.1, 0.1124629160182849),
        (0.3, 0.3286267594591274),
        (0.5, 0.5204998778130465),
        (0.84375, 0.7672256612323416),
        (0.9, 0.7969082124228322),
        (1.0, 0.8427007929497149),
        (1.1, 0.8802050695740817),
        (1.25, 0.9229001282564582),
        (1.5, 0.9661051464753108),
        (2.0, 0.9953222650189527),
        (2.5, 0.999593047982555),
        (2.857, 0.9999466417399131),
        (3.0, 0.9999779095030014),
        (4.0, 0.9999999845827421),
        (5.0, 0.9999999999984626),
        (5.9, 0.9999999999999999),
        (6.0, 1.0),
        (-0.5, -0.5204998778130465),
        (-1.0, -0.8427007929497149),
        (-2.0, -0.9953222650189527),
        (-3.5, -0.9999992569016276),
        (7.0, 1.0)
    };

    [Test]
    public void ErfFdlibm_MatchesCPythonMathErf()
    {
        foreach (var (x, expected) in Reference)
            Assert.That(StatisticsHelper.ErfFdlibm(x), Is.EqualTo(expected).Within(4e-16).Or.EqualTo(expected).Within(1e-15).Percent, $"erf({x:R})");
    }

    [Test]
    public void ErfFdlibm_SpecialValues()
    {
        Assert.Multiple(() =>
        {
            Assert.That(double.IsNaN(StatisticsHelper.ErfFdlibm(double.NaN)));
            Assert.That(StatisticsHelper.ErfFdlibm(double.PositiveInfinity), Is.EqualTo(1.0));
            Assert.That(StatisticsHelper.ErfFdlibm(double.NegativeInfinity), Is.EqualTo(-1.0));
            Assert.That(StatisticsHelper.ErfFdlibm(-0.5), Is.EqualTo(-StatisticsHelper.ErfFdlibm(0.5)), "odd function");
        });
    }

    [Test]
    public void ErfFdlibm_AgreesWithErfAccurate_WhileA_AndS_Erf_IsOnly1e7()
    {
        foreach (var (x, expected) in Reference)
        {
            Assert.That(StatisticsHelper.ErfAccurate(x), Is.EqualTo(expected).Within(1e-14), $"ErfAccurate({x:R})");
            Assert.That(StatisticsHelper.Erf(x), Is.EqualTo(expected).Within(2e-7), $"Erf({x:R})");
        }
    }
}
