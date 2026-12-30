// R5-A5: PerlNumberFormat.General ('%.Ng' of C / Perl / Python) and PythonNumberFormat (repr of float / str / list / bytes) for the text files of `macs3 callpeak`
// (the narrowPeak / xls columns are '%.6g'; _model.r prints numpy float64 with str(); the xls header prints Python lists; the bedGraph track line prints b'x').
// Oracle: CPython 3.13 `'%.6g' % x`, `'%.1g'`, `'%.3g'`, `'%.17g'` and `repr(x)` over 5 617 doubles (ties at 7 significant digits, 1e-5 / 1e16 switch points,
// subnormals, DBL_MAX, random uniform / random exponent / random bit patterns / float32 widened) in TestData/Infrastructure/number_format_python_oracle.tsv.gz
// (generator number_format_python_simulate.py): 0 differences.

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class PerlNumberFormat_R5A5_Tests
{
    [TestCase(1234.125, 6, "1234.12")]      // exact tie at the 7th significant digit goes to even (a G6 of .NET gives 1234.13)
    [TestCase(1234.375, 6, "1234.38")]
    [TestCase(100000.0, 6, "100000")]
    [TestCase(1000000.0, 6, "1e+06")]
    [TestCase(999999.5, 6, "1e+06")]
    [TestCase(0.0001, 6, "0.0001")]
    [TestCase(0.00001, 6, "1e-05")]
    [TestCase(0.0001234565, 6, "0.000123457")]
    [TestCase(5.0, 6, "5")]
    [TestCase(12.345, 3, "12.3")]
    [TestCase(2.5, 1, "2")]
    [TestCase(0.35, 1, "0.3")]
    [TestCase(-0.5, 6, "-0.5")]
    [TestCase(0.0, 6, "0")]
    [TestCase(123456.0, 0, "1e+05")]
    public void General_MatchesPrintfG(double value, int precision, string expected) =>
        Assert.That(PerlNumberFormat.General(value, precision), Is.EqualTo(expected));

    [Test]
    public void General_SpecialValues()
    {
        Assert.That(PerlNumberFormat.General(double.NaN, 6), Is.EqualTo("nan"));
        Assert.That(PerlNumberFormat.General(double.PositiveInfinity, 6), Is.EqualTo("inf"));
        Assert.That(PerlNumberFormat.General(double.NegativeInfinity, 6), Is.EqualTo("-inf"));
        Assert.That(PerlNumberFormat.General(-0.0, 6), Is.EqualTo("-0"));
        Assert.Throws<ArgumentOutOfRangeException>(() => PerlNumberFormat.General(1.0, -1));
    }

    [TestCase(5.0, "5.0")]
    [TestCase(0.1, "0.1")]
    [TestCase(1e16, "1e+16")]
    [TestCase(1e15, "1000000000000000.0")]
    [TestCase(123456789012345678.0, "1.2345678901234568e+17")]
    [TestCase(0.0001, "0.0001")]
    [TestCase(0.00001, "1e-05")]
    [TestCase(0.00001234, "1.234e-05")]
    [TestCase(-300.0, "-300.0")]
    [TestCase(0.0, "0.0")]
    [TestCase(-0.0, "-0.0")]
    [TestCase(1.7976931348623157e308, "1.7976931348623157e+308")]
    [TestCase(5e-324, "5e-324")]
    [TestCase(0.30000000000000004, "0.30000000000000004")]
    [TestCase(2.148214131858555e-07, "2.148214131858555e-07")]
    public void Repr_Double_MatchesPython(double value, string expected) =>
        Assert.That(PythonNumberFormat.Repr(value), Is.EqualTo(expected));

    [Test]
    public void Repr_StringsListsAndBytes()
    {
        Assert.That(PythonNumberFormat.Repr("o/t.bed"), Is.EqualTo("'o/t.bed'"));
        Assert.That(PythonNumberFormat.Repr("it's"), Is.EqualTo("\"it's\""));
        Assert.That(PythonNumberFormat.Repr("a'b\"c"), Is.EqualTo("'a\\'b\"c'"));
        Assert.That(PythonNumberFormat.Repr("a\\b\tc\nd\u0001"), Is.EqualTo("'a\\\\b\\tc\\nd\\x01'"));
        Assert.That(PythonNumberFormat.Repr(new[] { "a.bed", "b.bed" }), Is.EqualTo("['a.bed', 'b.bed']"));
        Assert.That(PythonNumberFormat.Repr(Array.Empty<string>()), Is.EqualTo("[]"));
        Assert.That(PythonNumberFormat.BytesRepr("x"), Is.EqualTo("b'x'"));
        Assert.That(PythonNumberFormat.BytesRepr("it's"), Is.EqualTo("b\"it's\""));
        Assert.That(PythonNumberFormat.BytesRepr("é"), Is.EqualTo("b'\\xc3\\xa9'"));
    }

    [Test]
    public void General_And_Repr_Match_CPython_On_5617_Doubles()
    {
        using var stream = typeof(PerlNumberFormat_R5A5_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Infrastructure.number_format_python_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        int rows = 0;
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#'))
                continue;
            var f = line.Split('\t');
            double value = BitConverter.Int64BitsToDouble((long)ulong.Parse(f[0], NumberStyles.HexNumber, CultureInfo.InvariantCulture));
            Assert.That(PythonNumberFormat.Repr(value), Is.EqualTo(f[1]), $"repr {f[0]}");
            Assert.That(PerlNumberFormat.General(value, 6), Is.EqualTo(f[2]), $"%.6g of {f[1]}");
            Assert.That(PerlNumberFormat.General(value, 1), Is.EqualTo(f[3]), $"%.1g of {f[1]}");
            Assert.That(PerlNumberFormat.General(value, 3), Is.EqualTo(f[4]), $"%.3g of {f[1]}");
            Assert.That(PerlNumberFormat.General(value, 17), Is.EqualTo(f[5]), $"%.17g of {f[1]}");
            rows++;
        }
        Assert.That(rows, Is.EqualTo(5617));
    }
}
