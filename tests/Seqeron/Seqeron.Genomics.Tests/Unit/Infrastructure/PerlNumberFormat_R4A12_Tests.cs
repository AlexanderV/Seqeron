// R4-A12 (D1-D4): the duplicated formatting / reverse-complement / logistic helpers of the B15 code are the shared ones.
// Oracle for PerlNumberFormat: CPython's '%.Nf' % x and '%.15g' % x (the C library's correctly rounded printf, the same
// conversion Perl's sprintf performs): 100 038 doubles (random, exact ties 0.125 / 0.375 / 2.5e-k, subnormals) agreed in the
// one-off experiment (the table below is a sample of it, ties included). The legacy helpers that were removed are kept verbatim
// and compared cell by cell with the canonical implementations.

using System.Globalization;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class PerlNumberFormat_R4A12_Tests
{
    private static readonly (double Value, string F2, string F4, string F6, string G15)[] Printf =
    [
        (0.125, "0.12", "0.1250", "0.125000", "0.125"),
        (0.375, "0.38", "0.3750", "0.375000", "0.375"),
        (0.5, "0.50", "0.5000", "0.500000", "0.5"),
        (2.5, "2.50", "2.5000", "2.500000", "2.5"),
        (0.0625, "0.06", "0.0625", "0.062500", "0.0625"),
        (0.03125, "0.03", "0.0312", "0.031250", "0.03125"),
        (0.0025, "0.00", "0.0025", "0.002500", "0.0025"),
        (0.045, "0.04", "0.0450", "0.045000", "0.045"),
        (1.005, "1.00", "1.0050", "1.005000", "1.005"),
        (2.675, "2.67", "2.6750", "2.675000", "2.675"),
        (12345.675, "12345.67", "12345.6750", "12345.675000", "12345.675"),
        (0.3333333333333333, "0.33", "0.3333", "0.333333", "0.333333333333333"),
        (0.6666666666666666, "0.67", "0.6667", "0.666667", "0.666666666666667"),
        (100.0, "100.00", "100.0000", "100.000000", "100"),
        (0.0, "0.00", "0.0000", "0.000000", "0"),
        (66.66666666666667, "66.67", "66.6667", "66.666667", "66.6666666666667"),
        (5e-07, "0.00", "0.0000", "0.000000", "5e-07"),
        (1.2345678901234568e+17, "123456789012345680.00", "123456789012345680.0000", "123456789012345680.000000", "1.23456789012346e+17"),
        (1000000000000000.0, "1000000000000000.00", "1000000000000000.0000", "1000000000000000.000000", "1e+15"),
        (1e-05, "0.00", "0.0000", "0.000010", "1e-05"),
        (0.0001, "0.00", "0.0001", "0.000100", "0.0001"),
        (1.23456789e-07, "0.00", "0.0000", "0.000000", "1.23456789e-07"),
        (1e+22, "10000000000000000000000.00", "10000000000000000000000.0000", "10000000000000000000000.000000", "1e+22"),
        (5e-324, "0.00", "0.0000", "0.000000", "4.94065645841247e-324"),
        (32.38327648331624, "32.38", "32.3833", "32.383276", "32.3832764833162"),
        (65.09344730398537, "65.09", "65.0934", "65.093447", "65.0934473039854"),
        (7.243628666754276, "7.24", "7.2436", "7.243629", "7.24362866675428"),
        (5.799892477470681, "5.80", "5.7999", "5.799892", "5.79989247747068"),
        (50.743573318942026, "50.74", "50.7436", "50.743573", "50.743573318942"),
    ];

    [Test]
    public void Fixed_And_G15_Match_GlibcPrintf()
    {
        foreach (var (v, f2, f4, f6, g15) in Printf)
        {
            Assert.That(PerlNumberFormat.Fixed(v, 2), Is.EqualTo(f2), $"%.2f of {v:R}");
            Assert.That(PerlNumberFormat.Fixed(v, 4), Is.EqualTo(f4), $"%.4f of {v:R}");
            Assert.That(PerlNumberFormat.Fixed(v, 6), Is.EqualTo(f6), $"%.6f of {v:R}");
            Assert.That(PerlNumberFormat.G15(v), Is.EqualTo(g15), $"%.15g of {v:R}");
        }
    }

    [Test]
    public void Fixed_ZeroDigits_RoundsTiesToEven()
    {
        Assert.That(PerlNumberFormat.Fixed(0.5, 0), Is.EqualTo("0"));
        Assert.That(PerlNumberFormat.Fixed(1.5, 0), Is.EqualTo("2"));
        Assert.That(PerlNumberFormat.Fixed(2.5, 0), Is.EqualTo("2"));
    }

    // D1: this runtime's double.ToString("F<d>") (what the Oncology code uses) rounds the exact value and ties to even like printf, so the two
    // implementations agree on the sampled cases; the Oncology comment "ties to even" was the true one and the Bismark comment ("away from zero") was wrong.
    [Test]
    public void Fixed_Equals_DotNetF_OnThisRuntime()
    {
        foreach (var (v, _, _, _, _) in Printf)
            foreach (int d in new[] { 1, 2, 4, 6 })
                Assert.That(PerlNumberFormat.Fixed(v, d), Is.EqualTo(v.ToString("F" + d, CultureInfo.InvariantCulture)), $"F{d} of {v:R}");
    }

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(-1.0)]
    public void Fixed_And_G15_Reject_NonFiniteAndNegative(double v)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.Fixed(v, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.G15(v));
    }

    // D2: BismarkReports.PerlReverseComplement, verbatim.
    private static string LegacyPerlReverseComplement(string text)
    {
        var chars = new char[text.Length];
        for (int i = 0; i < text.Length; i++)
            chars[text.Length - 1 - i] = text[i] switch { 'A' => 'T', 'C' => 'G', 'T' => 'A', 'G' => 'C', var other => other };
        return new string(chars);
    }

    // D4: CallVariants.Fermi ReverseComplementUnitig, verbatim.
    private static byte[] LegacyReverseComplementUnitig(byte[] u)
    {
        var r = new byte[u.Length];
        for (int i = 0; i < u.Length; ++i)
        {
            byte c = u[u.Length - 1 - i];
            r[i] = c switch { (byte)'A' => (byte)'T', (byte)'T' => (byte)'A', (byte)'C' => (byte)'G', (byte)'G' => (byte)'C', _ => c };
        }

        return r;
    }

    [Test]
    public void ReverseComplementAcgt_Char_EqualsRemovedPerlReverseComplement()
    {
        var all = new string(Enumerable.Range(0, 0x250).Select(i => (char)i).ToArray());
        Assert.That(SequenceExtensions.ReverseComplementAcgt(all), Is.EqualTo(LegacyPerlReverseComplement(all)));
        foreach (string s in new[] { "", "A", "ACGTNacgtn-*", "GATTACA", "ACGU" })
            Assert.That(SequenceExtensions.ReverseComplementAcgt(s), Is.EqualTo(LegacyPerlReverseComplement(s)), s);
    }

    [Test]
    public void ReverseComplementAcgt_Bytes_EqualsRemovedReverseComplementUnitig()
    {
        byte[] all = Enumerable.Range(0, 256).Select(i => (byte)i).ToArray();
        Assert.That(SequenceExtensions.ReverseComplementAcgt(all), Is.EqualTo(LegacyReverseComplementUnitig(all)));
        byte[] seq = "ACGTNacgtn"u8.ToArray();
        Assert.That(SequenceExtensions.ReverseComplementAcgt(seq), Is.EqualTo(LegacyReverseComplementUnitig(seq)));
        Assert.That(SequenceExtensions.ReverseComplementAcgt([]), Is.Empty);
        Assert.That(System.Text.Encoding.ASCII.GetString(SequenceExtensions.ReverseComplementAcgt("GATTACA"u8)), Is.EqualTo("TGTAATC"));
    }

    // D3: the removed inline logistic (Metapredict.Sigmoid, AimerLogisticModel, DisEmblSigmoid) and max-shifted log-sum-exp (AIMER EM), verbatim.
    [Test]
    public void Sigmoid_And_LogAddExp_EqualRemovedInlineForms()
    {
        var rng = new Random(12);
        for (int i = 0; i < 20000; i++)
        {
            double z = (rng.NextDouble() - 0.5) * 80;
            Assert.That(StatisticsHelper.Sigmoid(z), Is.EqualTo(1.0 / (1.0 + Math.Exp(-z))));
            double l1 = -rng.NextDouble() * 60, l2 = -rng.NextDouble() * 60;
            double mx = Math.Max(l1, l2);
            Assert.That(StatisticsHelper.LogAddExp(l1, l2), Is.EqualTo(mx + Math.Log(Math.Exp(l1 - mx) + Math.Exp(l2 - mx))).Within(1e-13));
            Assert.That(StatisticsHelper.Sigmoid(l1 - l2), Is.EqualTo(1.0 / (1.0 + Math.Exp(l2 - l1))));
        }

        for (int k = 0; k < 256; k++)
            Assert.That(Math.Round(StatisticsHelper.Sigmoid((k - 128) / 8.0), 6), Is.EqualTo(Math.Round(1.0 / (1.0 + Math.Exp(-(k - 128) / 8.0)), 6)));
    }
}
