// R5-A9.1: signed Fixed / Exp of PerlNumberFormat (the MobiDB-lite members read back "%.Nf" / "%e" of values that can be negative).
// Oracle: CPython '%.6f' / '%.6e' / '%.0f' / '%.0e' % x (C-library printf, as in Perl): a one-off experiment over 100 016 doubles
// (random uniform, random exponents -30..30, random bit patterns, exact ties k/2^m, +/-0, subnormals, DBL_MAX) agreed with
// FixedSigned and Exp in every cell (0 differences); the table below is a sample of it, ties and signed zeros included.

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class PerlNumberFormat_R5A9_Tests
{
    private static readonly (double Value, string F6, string E6, string F0, string E0)[] Printf =
    [
        (0.0, "0.000000", "0.000000e+00", "0", "0e+00"),
        (-0.0, "-0.000000", "-0.000000e+00", "-0", "-0e+00"),
        (0.125, "0.125000", "1.250000e-01", "0", "1e-01"),
        (-0.125, "-0.125000", "-1.250000e-01", "-0", "-1e-01"),
        (0.375, "0.375000", "3.750000e-01", "0", "4e-01"),
        (-0.375, "-0.375000", "-3.750000e-01", "-0", "-4e-01"),
        (2.5, "2.500000", "2.500000e+00", "2", "2e+00"),
        (-2.5, "-2.500000", "-2.500000e+00", "-2", "-2e+00"),
        (-0.0001, "-0.000100", "-1.000000e-04", "-0", "-1e-04"),
        (9.9999995, "9.999999", "9.999999e+00", "10", "1e+01"),
        (-9.9999995, "-9.999999", "-9.999999e+00", "-10", "-1e+01"),
        (999999.5, "999999.500000", "9.999995e+05", "1000000", "1e+06"),
        (1234.5, "1234.500000", "1.234500e+03", "1234", "1e+03"),
        (-1234.5678, "-1234.567800", "-1.234568e+03", "-1235", "-1e+03"),
        (1e-300, "0.000000", "1.000000e-300", "0", "1e-300"),
        (5e-324, "0.000000", "4.940656e-324", "0", "5e-324"),
        (-5e-324, "-0.000000", "-4.940656e-324", "-0", "-5e-324"),
        (1.7976931348623157e+308, "179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368.000000", "1.797693e+308", "179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368", "2e+308"),
        (9.5, "9.500000", "9.500000e+00", "10", "1e+01"),
        (0.95, "0.950000", "9.500000e-01", "1", "9e-01"),
        (0.03125, "0.031250", "3.125000e-02", "0", "3e-02"),
        (-0.03125, "-0.031250", "-3.125000e-02", "-0", "-3e-02"),
        (0.045, "0.045000", "4.500000e-02", "0", "4e-02"),
        (1.005, "1.005000", "1.005000e+00", "1", "1e+00"),
        (-2.675, "-2.675000", "-2.675000e+00", "-3", "-3e+00"),
        (1.23456789e-07, "0.000000", "1.234568e-07", "0", "1e-07"),
    ];

    [Test]
    public void FixedSigned_And_Exp_Match_GlibcPrintf()
    {
        foreach (var (v, f6, e6, f0, e0) in Printf)
        {
            Assert.That(PerlNumberFormat.FixedSigned(v, 6), Is.EqualTo(f6), $"%.6f of {v:R}");
            Assert.That(PerlNumberFormat.Exp(v, 6), Is.EqualTo(e6), $"%.6e of {v:R}");
            Assert.That(PerlNumberFormat.FixedSigned(v, 0), Is.EqualTo(f0), $"%.0f of {v:R}");
            Assert.That(PerlNumberFormat.Exp(v, 0), Is.EqualTo(e0), $"%.0e of {v:R}");
        }
    }

    [Test]
    public void FixedSigned_NonNegative_EqualsFixed()
    {
        foreach (var (v, _, _, _, _) in Printf.Where(p => !double.IsNegative(p.Value)))
            Assert.That(PerlNumberFormat.FixedSigned(v, 4), Is.EqualTo(PerlNumberFormat.Fixed(v, 4)));
    }

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    public void FixedSigned_And_Exp_Reject_NonFinite(double v)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.FixedSigned(v, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.Exp(v, 2));
    }

    [Test]
    public void NegativeDigits_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.FixedSigned(1.0, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.Exp(1.0, -1));
    }
}
