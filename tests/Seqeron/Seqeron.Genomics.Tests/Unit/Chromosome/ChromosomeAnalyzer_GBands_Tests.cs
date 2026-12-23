using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// In silico Giemsa staining (Niimura &amp; Gojobori 2002, PNAS 99:797): dark where the GC content of the local window is lower
/// than that of the regional window.
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_GBands_Tests
{
    /// <summary>
    /// GRCh38 chr18 at 1:100: 100 bases with the real GC content of every 10-kb step. Written by
    /// tools/review/oracles/B19/gband_profile.py.
    /// </summary>
    private static string Chromosome18()
    {
        using var stream = typeof(ChromosomeAnalyzer_GBands_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Cytobands.grch38_chr18_gc.txt")!;
        using var reader = new StreamReader(stream);
        return string.Concat(reader.ReadToEnd().Select(c =>
            c == '~' ? new string('N', 100) : new string('G', c - 40) + new string('A', 140 - c)));
    }

    // Expected bands from the independent implementation gband_profile.py.
    [Test]
    public void PredictGBands_HumanChromosome18_EqualsReference()
    {
        var bands = PredictGBands("18", Chromosome18(), 154_000, 215_000, 25_000, 93_000, 100);

        string[] expected =
        [
            "0-8100 18p10 gneg 0.4224", "8100-61600 18p9 gpos75 0.3910", "61600-68600 18p8 gneg 0.3971",
            "68600-71800 18p7 gpos25 0.4288", "71800-72100 18p6 gneg 0.4367", "72100-72700 18p5 gpos25 0.4333",
            "72700-99900 18p4 gneg 0.4162", "99900-105300 18p3 gpos25 0.4411", "105300-139000 18p2 gneg 0.4306",
            "139000-154000 18p1 gpos50 0.3991",
            "215000-217200 18q1 gneg 0.4250", "217200-218200 18q2 gpos75 0.3910", "218200-271600 18q3 gneg 0.4099",
            "271600-271900 18q4 gpos75 0.3733", "271900-272000 18q5 gneg 0.3600", "272000-310300 18q6 gpos100 0.3581",
            "310300-327600 18q7 gneg 0.3921", "327600-350400 18q8 gpos100 0.3636", "350400-387000 18q9 gneg 0.4121",
            "387000-450600 18q10 gpos100 0.3692", "450600-512300 18q11 gneg 0.4380", "512300-563400 18q12 gpos75 0.3820",
            "563400-597400 18q13 gneg 0.4215", "597400-618600 18q14 gpos75 0.3807", "618600-644700 18q15 gneg 0.3996",
            "644700-689800 18q16 gpos100 0.3500", "689800-707000 18q17 gneg 0.3731", "707000-740300 18q18 gpos100 0.3674",
            "740300-767700 18q19 gneg 0.4232", "767700-772500 18q20 gpos25 0.4512", "772500-780500 18q21 gneg 0.4104",
            "780500-781200 18q22 gpos25 0.4186", "781200-803800 18q23 gneg 0.4755"
        ];
        Assert.Multiple(() =>
        {
            Assert.That(bands.Where(b => b.Stain != "acen").Select(b =>
                string.Create(System.Globalization.CultureInfo.InvariantCulture,
                    $"{b.Start}-{b.End} {b.Name} {b.Stain} {b.GcContent:F4}")), Is.EqualTo(expected));
            Assert.That(bands.Single(b => b.Stain == "acen"), Has.Property("Name").EqualTo("18cen")
                .And.Property("Start").EqualTo(154_000).And.Property("End").EqualTo(215_000));
            Assert.That(bands, Is.Ordered.By("Start"));
        });
    }

    // UCSC cytoBand (GRCh38) of chr18 without the centromere, in Mb: G-positive bands.
    [Test]
    public void PredictGBands_HumanChromosome18_AgreesWithCytoBand()
    {
        (double Start, double End)[] dark =
            [(2.9, 7.2), (8.5, 10.9), (27.5, 35.1), (39.5, 45.9), (50.7, 56.2), (58.6, 61.3), (63.9, 69.1), (71.0, 75.4)];

        int same = 0, total = 0;
        foreach (var band in PredictGBands("18", Chromosome18(), 154_000, 215_000, 25_000, 93_000, 100).Where(b => b.Stain != "acen"))
        {
            for (int position = band.Start; position < band.End; position += 100)
            {
                double mb = position / 10_000.0;
                total++;
                same += dark.Any(d => mb >= d.Start && mb < d.End) == band.Stain.StartsWith("gpos", StringComparison.Ordinal) ? 1 : 0;
            }
        }

        Assert.That(same / (double)total, Is.EqualTo(5891 / 7428.0).Within(1e-12)); // 79.3 %, printed by gband_profile.py
    }

    private static string Gc(int percent, int length) =>
        SyntheticSatellite.Tile(new string('G', percent) + new string('A', 100 - percent), length);

    // The same GC content is dark beside GC-rich and light beside GC-poor sequence.
    [Test]
    public void PredictGBands_StainIsRelativeToTheFlanks()
    {
        string sequence = Gc(60, 6000) + Gc(45, 2000) + Gc(60, 6000) + Gc(30, 6000) + Gc(45, 2000) + Gc(30, 6000);

        var bands = PredictGBands("1", sequence, localWindow: 1000, regionalWindow: 6000, step: 100);

        string StainAt(int position) => bands.Single(b => b.Start <= position && position < b.End).Stain;
        Assert.Multiple(() =>
        {
            Assert.That(StainAt(7000), Is.EqualTo("gpos25"));
            Assert.That(StainAt(21000), Is.EqualTo("gneg"));
        });
    }

    // Mean GC contents of the four intensities: 36.5, 38.0, 40.3, 41.8 %. Limits half-way: 37.25, 39.15, 41.05 %.
    [TestCase(20, "gpos100")]
    [TestCase(37, "gpos100")]
    [TestCase(38, "gpos75")]
    [TestCase(39, "gpos75")]
    [TestCase(40, "gpos50")]
    [TestCase(41, "gpos50")]
    [TestCase(42, "gpos25")]
    [TestCase(55, "gpos25")]
    public void PredictGBands_Intensity_IsTheNearestPublishedMean(int percent, string stain)
    {
        // Between GC-rich flanks separated by gaps, the dark band is exactly the middle part.
        string sequence = Gc(80, 1000) + new string('N', 1000) + Gc(percent, 1000) + new string('N', 1000) + Gc(80, 1000);

        var dark = PredictGBands("1", sequence, localWindow: 1000, regionalWindow: 8000, step: 100)
            .Single(b => b.Stain != "gneg");

        Assert.That((dark.Stain, dark.GcContent), Is.EqualTo((stain, percent / 100.0)));
    }

    [Test]
    public void PredictGBands_NamesCountFromTheCentromere()
    {
        string arm = Gc(60, 5000) + Gc(30, 5000) + Gc(60, 5000);

        var bands = PredictGBands("7", arm + arm, 15_000, null, 1000, 4000, 100);
        var shortArm = bands.Where(b => b.End <= 15_000).ToList();
        var longArm = bands.Where(b => b.Start >= 15_000).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(bands, Has.Count.EqualTo(shortArm.Count + longArm.Count), "no band spans the centromere, no acen for a point");
            Assert.That(shortArm.Select(b => b.Name), Is.EqualTo(Enumerable.Range(1, shortArm.Count).Reverse().Select(i => $"7p{i}")));
            Assert.That(longArm.Select(b => b.Name), Is.EqualTo(Enumerable.Range(1, longArm.Count).Select(i => $"7q{i}")));
            Assert.That(longArm.Select(b => (b.Start - 15_000, b.Stain)), Is.EqualTo(shortArm.Select(b => (b.Start, b.Stain))));
        });
    }

    [Test]
    public void PredictGBands_CentromereUnknownOrTerminal()
    {
        string sequence = Gc(60, 5000) + Gc(30, 5000);

        var unknown = PredictGBands("7", sequence, localWindow: 1000, regionalWindow: 4000, step: 100);
        var telocentric = PredictGBands("7", sequence, 0, 0, 1000, 4000, 100);

        Assert.Multiple(() =>
        {
            Assert.That(unknown.Select(b => b.Name), Is.All.Empty);
            Assert.That(telocentric[0].Name, Is.EqualTo("7q1"));
            Assert.That(telocentric.Select(b => b with { Name = "" }), Is.EqualTo(unknown));
        });
    }

    // Local window 1000: positions more than 500 bases inside the gap have no bases in it.
    [Test]
    public void PredictGBands_LargeGap_IsNotCalled()
    {
        string sequence = Gc(50, 3000) + new string('N', 3000) + Gc(40, 3000);

        var bands = PredictGBands("1", sequence, localWindow: 1000, regionalWindow: 8000, step: 100);
        var left = bands.Where(b => b.Start < 3500).ToList();
        var right = bands.Where(b => b.Start >= 3500).ToList();

        Assert.That((left[0].Start, left[^1].End, right[0].Start, right[^1].End), Is.EqualTo((0, 3500, 5500, 9000)));
    }

    [Test]
    public void PredictGBands_NothingToCompare_NoBands()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PredictGBands("1", null!), Is.Empty);
            Assert.That(PredictGBands("1", ""), Is.Empty);
            Assert.That(PredictGBands("1", new string('N', 5000), localWindow: 100, regionalWindow: 400, step: 10), Is.Empty);
            Assert.That(PredictGBands("1", Gc(30, 50) + Gc(60, 50)), Is.Empty, "both windows hold the whole sequence");
            Assert.That(PredictGBands("1", new string('N', 100), 0, 100).Single().GcContent, Is.NaN);
        });
    }

    [Test]
    public void PredictGBands_InvalidArguments_Throw()
    {
        string s = Gc(50, 1000);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, step: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, localWindow: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, localWindow: 100, regionalWindow: 100, step: 10));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, localWindow: 100, regionalWindow: 400, step: 101));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, 1001));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, 500, 499));
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictGBands("1", s, 500, 1001));
            Assert.Throws<ArgumentException>(() => PredictGBands("1", s, null, 500));
        });
    }
}
