// EPIGEN-CHROM-001 — FindAccessibleRegions = MACS3 bdgpeakcall (cutoff / min-length / max-gap narrow peaks)
// Oracle: macs3 3.1.0 (PyPI) `bdgpeakcall -c -l -g` over a 900-sample track, 10 parameter sets
//         (TestData/Epigenetics/macs3_bdgpeakcall_oracle.tsv); source: MACS3 BedGraph.call_peaks / __close_peak.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_AccessibleRegions_Tests
{
    private static (List<(int Position, double Signal)> Track, List<(double C, int L, int G, List<(int Start, int End, int Summit)> Peaks)> Cases) Load()
    {
        using var stream = typeof(EpigeneticsAnalyzer_AccessibleRegions_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_bdgpeakcall_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var track = new List<(int, double)>();
        var cases = new List<(double, int, int, List<(int, int, int)>)>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            if (f[0] == "track")
                track = f[1].Split(',').Select(t => t.Split(':')).Select(t => (int.Parse(t[0], CultureInfo.InvariantCulture), double.Parse(t[1], CultureInfo.InvariantCulture))).ToList();
            else
                cases.Add((double.Parse(f[1], CultureInfo.InvariantCulture), int.Parse(f[2], CultureInfo.InvariantCulture), int.Parse(f[3], CultureInfo.InvariantCulture),
                    f[4].Split(';', StringSplitOptions.RemoveEmptyEntries).Select(p => p.Split('-')).Select(p => (int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture), int.Parse(p[2], CultureInfo.InvariantCulture))).ToList()));
        }

        return (track, cases);
    }

    [Test]
    public void FindAccessibleRegions_MatchesMacs3BdgPeakCall_AllParameterSets()
    {
        var (track, cases) = Load();
        Assert.That(cases, Has.Count.EqualTo(10));
        Assert.That(track, Has.Count.EqualTo(900));
        foreach (var (c, l, g, peaks) in cases)
        {
            var actual = EpigeneticsAnalyzer.FindAccessibleRegions(track.AsEnumerable().Reverse(), c, l, g).ToList();   // order-independent
            // MACS bed end is exclusive; the region End is the last covered base.
            Assert.That(actual.Select(r => (r.Start, End: r.End + 1, Summit: r.SummitPosition)).ToList(), Is.EqualTo(peaks), $"-c {c} -l {l} -g {g}");
        }
    }

    // Audit R3-A7.1: the default arguments are `macs3 bdgpeakcall`'s own (-c 5 -l 200 -g 30; the former 0.5/100/50 had no source).
    // Oracle: macs3 3.1.0 run WITHOUT -c/-l/-g on a 12,382-sample track (TestData/Epigenetics/macs3_bdgpeakcall_defaults_simulate.py).
    [Test]
    public void FindAccessibleRegions_DefaultArguments_EqualMacs3BdgPeakCallDefaults()
    {
        using var stream = typeof(EpigeneticsAnalyzer_AccessibleRegions_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_bdgpeakcall_defaults_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var lines = reader.ReadToEnd().Split('\n').Where(l => l.Length > 0 && !l.StartsWith('#')).Select(l => l.Split('\t')).ToDictionary(f => f[0], f => f[1]);
        var track = lines["track"].Split(',').Select(t => t.Split(':'))
            .Select(t => (int.Parse(t[0], CultureInfo.InvariantCulture), double.Parse(t[1], CultureInfo.InvariantCulture))).ToList();
        Assert.That(track, Has.Count.EqualTo(12382));

        var actual = EpigeneticsAnalyzer.FindAccessibleRegions(track).Select(r => $"{r.Start}-{r.End + 1}-{r.SummitPosition}");

        Assert.Multiple(() =>
        {
            Assert.That((EpigeneticsAnalyzer.MacsBdgPeakCallCutoff, EpigeneticsAnalyzer.MacsBdgPeakCallMinLength, EpigeneticsAnalyzer.MacsBdgPeakCallMaxGap),
                Is.EqualTo((5.0, 200, 30)));
            Assert.That(string.Join(';', actual), Is.EqualTo(lines["peaks"]), "20 peaks, as `macs3 bdgpeakcall -i track.bdg` with no options");
            Assert.That(string.Join(';', EpigeneticsAnalyzer.FindAccessibleRegions(track, 0.5, 100, 50).Select(r => $"{r.Start}-{r.End + 1}-{r.SummitPosition}")),
                Is.Not.EqualTo(lines["peaks"]), "the former defaults give a different (non-MACS) result on this track");
        });
    }

    [Test]
    public void FindAccessibleRegions_OracleScoreIsMaximumSignalOfPeak()
    {
        var (track, cases) = Load();
        var (c, l, g, peaks) = cases[3];
        var byPos = track.ToDictionary(t => t.Position, t => t.Signal);
        foreach (var r in EpigeneticsAnalyzer.FindAccessibleRegions(track, c, l, g))
            Assert.That(r.AccessibilityScore, Is.EqualTo(Enumerable.Range(r.Start, r.End - r.Start + 1).Max(p => byPos.GetValueOrDefault(p, 0.0))));
    }

    // MACS3 stores track values and the cut-off as float32: values within a float32 unit of the cut-off (or of the peak
    // maximum) compare as MACS compares them (audit A26).
    [Test]
    public void FindAccessibleRegions_Float32Boundaries_MatchMacs3()
    {
        using var stream = typeof(EpigeneticsAnalyzer_AccessibleRegions_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_bdgpeakcall_float32_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        int cases = 0;
        static double D(string x) => double.Parse(x, CultureInfo.InvariantCulture);
        static int I(string x) => int.Parse(x, CultureInfo.InvariantCulture);
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            var track = f[4].Split(',').Select(t => t.Split(':')).Select(t => (I(t[0]), D(t[1]))).ToList();

            var actual = EpigeneticsAnalyzer.FindAccessibleRegions(track, D(f[1]), I(f[2]), I(f[3]))
                .Select(r => $"{r.Start}-{r.End + 1}-{r.SummitPosition}");

            Assert.That(string.Join(';', actual), Is.EqualTo(f[5]), $"-c {f[1]} -l {f[2]} -g {f[3]}");
            cases++;
        }
        Assert.That(cases, Is.EqualTo(10));
    }

    // (float)0.69999999 == (float)0.7: MACS counts it as reaching the 0.7 cut-off.
    [Test]
    public void FindAccessibleRegions_CutoffComparisonIsSinglePrecision()
    {
        var region = EpigeneticsAnalyzer.FindAccessibleRegions(new[] { (10, 0.69999999) }, 0.7, 1, 0).Single();
        Assert.That((region.Start, region.End, region.AccessibilityScore), Is.EqualTo((10, 10, 0.69999999)));
    }

    // MACS boundaries: gap = next start - previous end <= maxgap merges; length = last end - first start >= minlen keeps.
    [Test]
    public void FindAccessibleRegions_GapAndLengthBoundariesAreInclusive()
    {
        // above-cutoff bins 0..4 and 10..14: gap = 10 - 5 = 5 bp; each peak is 5 bp long.
        var track = Enumerable.Range(0, 5).Concat(Enumerable.Range(10, 5)).Select(p => (p, 1.0)).ToList();
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 1, 5).Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 14) }));
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 1, 4).Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 4), (10, 14) }));
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 5, 4).ToList(), Has.Count.EqualTo(2));
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 6, 4), Is.Empty);
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 15, 5).ToList(), Has.Count.EqualTo(1));
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 1.0, 16, 5), Is.Empty);
    }

    // The cutoff is inclusive (MACS `v >= cutoff`).
    [Test]
    public void FindAccessibleRegions_CutoffIsInclusive()
    {
        var track = new List<(int, double)> { (10, 0.5), (11, 0.5), (12, 0.4999) };
        var r = EpigeneticsAnalyzer.FindAccessibleRegions(track, 0.5, 1, 0).Single();
        Assert.That((r.Start, r.End, r.AccessibilityScore), Is.EqualTo((10, 11, 0.5)));
        Assert.That(r.SummitPosition, Is.EqualTo(11), "bins 10,11 are one equal-valued run [10,12): midpoint 11");
    }

    // MACS summit: runs tied for the maximum -> the lower middle one (tsummit[int((k+1)/2)-1]); here k isolated maxima (0.9)
    // separated by 0.6 bins at 5, 7, 9, ...
    [TestCase(1, 5)]
    [TestCase(2, 5)]
    [TestCase(3, 7)]
    [TestCase(4, 7)]
    [TestCase(5, 9)]
    public void FindAccessibleRegions_SummitIsMiddleOfTiedMaxima(int tied, int expectedSummit)
    {
        var track = new List<(int, double)> { (4, 0.6) };
        for (int i = 0; i < tied; i++) { track.Add((5 + 2 * i, 0.9)); track.Add((6 + 2 * i, 0.6)); }
        var r = EpigeneticsAnalyzer.FindAccessibleRegions(track, 0.5, 1, 0).Single();
        Assert.That(r.SummitPosition, Is.EqualTo(expectedSummit));
        Assert.That(r.AccessibilityScore, Is.EqualTo(0.9));
    }

    // MACS merges adjacent equal-valued bedGraph rows, so a plateau of w bins [s, s+w) has the single summit (s + s + w) / 2
    // (integer division): 5..8 -> 7; 5..7 -> 6; 5..6 -> 6; 5 -> 5 (verified with MACS3 bedGraphTrackI.add_loc + call_peaks).
    [TestCase(4, 7)]
    [TestCase(3, 6)]
    [TestCase(2, 6)]
    [TestCase(1, 5)]
    public void FindAccessibleRegions_PlateauSummitIsRunMidpoint(int width, int expectedSummit)
    {
        var track = Enumerable.Range(5, width).Select(p => (p, 0.9)).ToList();
        Assert.That(EpigeneticsAnalyzer.FindAccessibleRegions(track, 0.5, 1, 0).Single().SummitPosition, Is.EqualTo(expectedSummit));
    }

    // Wider bins: a sample at p with binWidth w covers [p, p + w); identical to the 1-bp expansion.
    [Test]
    public void FindAccessibleRegions_BinWidth_EqualsOneBpExpansion()
    {
        var (track, _) = Load();
        const int w = 4;
        var binned = track.Select(t => (t.Position * w, t.Signal)).ToList();
        var expanded = binned.SelectMany(t => Enumerable.Range(0, w).Select(k => (t.Item1 + k, t.Signal))).ToList();
        foreach (var (c, l, g) in new[] { (0.5, 5, 3), (0.8, 3, 4), (0.3, 20, 9) })
        {
            var a = EpigeneticsAnalyzer.FindAccessibleRegions(binned, c, l, g, binWidth: w).Select(r => (r.Start, r.End, r.AccessibilityScore)).ToList();
            var b = EpigeneticsAnalyzer.FindAccessibleRegions(expanded, c, l, g).Select(r => (r.Start, r.End, r.AccessibilityScore)).ToList();
            Assert.That(a, Is.EqualTo(b), $"-c {c} -l {l} -g {g}");
        }
    }

    [Test]
    public void FindAccessibleRegions_ValidatesEagerly()
    {
        var ok = new List<(int, double)> { (0, 1.0) };
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(ok, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(ok, 0.5, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(ok, 0.5, 1, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(ok, 0.5, 1, 1, 0));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(new List<(int, double)> { (0, double.NaN) }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FindAccessibleRegions(new List<(int, double)> { (3, 1.0), (3, 2.0) }));
    }
}
