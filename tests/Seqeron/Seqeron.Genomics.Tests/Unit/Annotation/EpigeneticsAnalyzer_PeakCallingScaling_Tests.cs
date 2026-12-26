// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R3-A1) — `macs3 callpeak --ratio` (PeakCallingOptions.ScalingRatio) and
// `--SPMR` (PeakCallingOptions.Spmr).
// Oracle: TestData/Epigenetics/macs3_callpeak_scaling_oracle.tsv.gz (generator macs3_callpeak_scaling_simulate.py) — macs3 3.1.0 (PyPI)
// `callpeak -B` on simulated reads: narrowPeak, treat_pileup.bdg and control_lambda.bdg compared field by field.
// Sources: MACS3 3.1.0 PeakDetect.py (__call_peaks_w_control: `if self.opt.ratio != 1.0: self.ratio_treat2control = self.opt.ratio`),
// CallPeakUnit.py (__write_bedGraph_for_a_chromosome: SPMR denominator = treat.total/1e6 if treat_scaling_factor == 1 else ctrl.total/1e6).

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using PeakCallingOptions = EpigeneticsAnalyzer.PeakCallingOptions;
using PeakCallingResult = EpigeneticsAnalyzer.PeakCallingResult;
using ReadInterval = EpigeneticsAnalyzer.ReadInterval;

[TestFixture]
public class EpigeneticsAnalyzer_PeakCallingScaling_Tests
{
    private static string F(double v) => v.ToString("G6", CultureInfo.InvariantCulture);
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static List<string[]> Rows()
    {
        using var stream = typeof(EpigeneticsAnalyzer_PeakCallingScaling_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_callpeak_scaling_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (!line.StartsWith('#')) rows.Add(line.Split('\t'));
        }
        return rows;
    }

    private static List<ReadInterval>? Reads(string field) =>
        field == "-" ? null : field.Split(';').Select(r => r.Split(',')).Select(f => new ReadInterval(f[0], I(f[1]), I(f[2]), f[3] == "1")).ToList();

    private static PeakCallingOptions Options(string args, bool paired)
    {
        var o = new PeakCallingOptions { PairedEnd = paired, IncludeTrack = true };
        var tokens = new Queue<string>(args.Split(' ', StringSplitOptions.RemoveEmptyEntries));
        while (tokens.TryDequeue(out var token))
        {
            switch (token)
            {
                case "-g": o = o with { EffectiveGenomeSize = D(tokens.Dequeue()) }; break;
                case "--nomodel": o = o with { NoModel = true }; break;
                case "--extsize": o = o with { ExtensionSize = I(tokens.Dequeue()) }; break;
                case "--shift": o = o with { Shift = I(tokens.Dequeue()) }; break;
                case "--nolambda": o = o with { NoLambda = true }; break;
                case "-p": o = o with { PValueCutoff = D(tokens.Dequeue()) }; break;
                case "--slocal": o = o with { SmallLocal = I(tokens.Dequeue()) }; break;
                case "--llocal": o = o with { LargeLocal = I(tokens.Dequeue()) }; break;
                case "--scale-to": o = o with { ScaleToLarge = tokens.Dequeue() == "large" }; break;
                case "--down-sample": o = o with { DownSample = true }; break;
                case "--seed": o = o with { Seed = I(tokens.Dequeue()) }; break;
                case "--ratio": o = o with { ScalingRatio = D(tokens.Dequeue()) }; break;
                case "--SPMR": o = o with { Spmr = true }; break;
                default: throw new InvalidOperationException(token);
            }
        }
        return o;
    }

    // MACS -B bedGraph: adjacent segments whose values differ by <= 1e-5 are written as one row, "%.5f".
    private static string BedGraph(PeakCallingResult result, Func<EpigeneticsAnalyzer.PeakTrackSegment, float> value)
    {
        var rows = new List<string>();
        foreach (var chromosome in result.Track.GroupBy(s => s.Chromosome))
        {
            int start = 0, end = 0;
            float previous = value(chromosome.First());
            foreach (var s in chromosome)
            {
                if (Math.Abs(value(s) - previous) > 1e-5f)
                {
                    rows.Add($"{chromosome.Key},{start},{end},{previous.ToString("F5", CultureInfo.InvariantCulture)}");
                    start = end;
                    previous = value(s);
                }
                end = s.End;
            }
            rows.Add($"{chromosome.Key},{start},{end},{previous.ToString("F5", CultureInfo.InvariantCulture)}");
        }
        return string.Join(';', rows);
    }

    private static string NarrowPeaks(PeakCallingResult result, PeakCallingOptions options) =>
        string.Join(';', result.Peaks.Select(p => string.Join(',',
            p.Chromosome, p.Start, p.End, p.Summit,
            (int)(10 * (double)(options.PValueCutoff is null ? p.QValueScore : p.PValueScore)),
            F(p.FoldEnrichment), F(p.PValueScore), F(p.QValueScore))));

    private static string[] Row(string name) => Rows().Single(r => r[0] == name);

    private static PeakCallingResult Run(string[] row, Func<PeakCallingOptions, PeakCallingOptions>? change = null)
    {
        var options = Options(row[1], row[2] == "1");
        return EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), change is null ? options : change(options));
    }

    [Test]
    public void CallPeaks_RatioAndSpmr_MatchMacs3CallPeak_AllCases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.EqualTo(32));
        Assert.That(rows.Count(r => r[1].Contains("--ratio")), Is.EqualTo(19));
        Assert.That(rows.Count(r => r[1].Contains("--SPMR")), Is.EqualTo(16));

        int peaks = 0;
        foreach (var row in rows)
        {
            var options = Options(row[1], row[2] == "1");
            var result = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options);
            var info = row[5].Split(';').Select(x => x.Split('=')).ToDictionary(x => x[0], x => x[1]);

            Assert.Multiple(() =>
            {
                Assert.That(NarrowPeaks(result, options), Is.EqualTo(row[6]), $"{row[0]}: peaks");
                Assert.That((int)result.FragmentSize, Is.EqualTo(I(info["d"])), $"{row[0]}: d");
                Assert.That(result.TreatmentTotal, Is.EqualTo(I(info["t"])), $"{row[0]}: treatment tags");
                Assert.That(result.ControlTotal, Is.EqualTo(I(info["c"])), $"{row[0]}: control tags");
                Assert.That(BedGraph(result, s => s.Treatment), Is.EqualTo(row[7]), $"{row[0]}: treatment pileup");
                Assert.That(BedGraph(result, s => s.Lambda), Is.EqualTo(row[8]), $"{row[0]}: control lambda");
            });
            peaks += result.Peaks.Count;
        }

        Assert.That(peaks, Is.GreaterThan(300));
    }

    // MACS3 sets "not set" as ratio == 1.0: the library-size ratio is used.
    [Test]
    public void ScalingRatio_One_EqualsNull()
    {
        var row = Row("ratio_se_baseline_1");
        var one = Run(row);
        var unset = Run(row, o => o with { ScalingRatio = null });
        Assert.That(one.Track, Is.EqualTo(unset.Track));
        Assert.That(one.Peaks, Is.EqualTo(unset.Peaks));
    }

    // A custom ratio changes the called peaks and the scaled track (treatment 1759 > control 695: the treatment is scaled by 1 / ratio).
    [Test]
    public void ScalingRatio_ScalesTreatmentByInverseRatio_WhenTreatmentIsLarger()
    {
        var row = Row("ratio_se_treat_larger_2");
        var custom = Run(row);
        var library = Run(row, o => o with { ScalingRatio = null });

        Assert.That(custom.Track, Has.Count.GreaterThan(0));
        Assert.That(custom.Peaks.Select(p => (p.Chromosome, p.Start, p.End)), Is.Not.EqualTo(library.Peaks.Select(p => (p.Chromosome, p.Start, p.End))));
        // The same integer pile is scaled by 1 / ratio versus 1 / (library-size ratio): pile = value * ratio in both runs.
        double libraryRatio = (double)library.UsedTreatmentTotal / library.UsedControlTotal;
        var first = custom.Track.First(s => s.Treatment > 0);
        var match = library.Track.First(s => s.Chromosome == first.Chromosome && s.Start == first.Start);
        Assert.That(first.Treatment * 2.0, Is.EqualTo(match.Treatment * libraryRatio).Within(1e-4 * first.Treatment * 2.0));
    }

    [Test]
    public void ScalingRatio_WithoutControl_HasNoEffect()
    {
        var row = Row("ratio_se_no_control");
        var custom = Run(row);
        var without = Run(row, o => o with { ScalingRatio = null });
        Assert.That(custom.Peaks, Is.EqualTo(without.Peaks));
        Assert.That(custom.Track, Is.EqualTo(without.Track));
    }

    [Test]
    public void ScalingRatio_NotPositiveOrNotFinite_Throws()
    {
        var row = Row("ratio_se_treat_larger_2");
        foreach (double bad in new[] { 0.0, -1.0, double.NaN, double.PositiveInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(row, o => o with { ScalingRatio = bad }), $"ratio {bad}");
    }

    // --SPMR changes only the track values: peaks and p/q scores are those of the raw pileup.
    [Test]
    public void Spmr_ChangesTrackValuesOnly()
    {
        var row = Row("spmr_se_treat_larger");
        var spmr = Run(row);
        var raw = Run(row, o => o with { Spmr = false });

        Assert.That(spmr.Peaks, Is.EqualTo(raw.Peaks));
        Assert.That(spmr.Track.Select(s => (s.Chromosome, s.Start, s.End, s.PValueScore, s.QValueScore)),
            Is.EqualTo(raw.Track.Select(s => (s.Chromosome, s.Start, s.End, s.PValueScore, s.QValueScore))));
        Assert.That(spmr.Track.Select(s => s.Treatment), Is.Not.EqualTo(raw.Track.Select(s => s.Treatment)));
    }

    // Treatment (1716 fragments) larger than control (686): the treatment was scaled down to the control, so the depth is the control's.
    [Test]
    public void Spmr_DividesByControlDepth_WhenTreatmentWasScaledToControl()
    {
        var row = Row("spmr_se_treat_larger");
        var spmr = Run(row);
        var raw = Run(row, o => o with { Spmr = false });
        float depth = (float)(raw.UsedControlTotal / 1e6);
        for (int i = 0; i < raw.Track.Count; i += 7)
        {
            Assert.That(spmr.Track[i].Treatment, Is.EqualTo(raw.Track[i].Treatment / depth));
            Assert.That(spmr.Track[i].Lambda, Is.EqualTo(raw.Track[i].Lambda / depth));
        }
    }

    // Control larger: the control was scaled to the treatment (treat_scaling_factor == 1), so the depth is the treatment's.
    [Test]
    public void Spmr_DividesByTreatmentDepth_WhenControlWasScaledToTreatment()
    {
        var row = Row("spmr_se_control_larger");
        var spmr = Run(row);
        var raw = Run(row, o => o with { Spmr = false });
        float depth = (float)(raw.UsedTreatmentTotal / 1e6);
        for (int i = 0; i < raw.Track.Count; i += 7)
            Assert.That(spmr.Track[i].Treatment, Is.EqualTo(raw.Track[i].Treatment / depth));
    }

    // MACS3 compares the float32 treat_scaling_factor with 1: a ratio so close to 1 that 1/ratio rounds to 1.0f selects the treatment depth.
    [Test]
    public void Spmr_UsesFloat32ScaleFactorTest()
    {
        var row = Row("spmr_se_ratio_float32_one");
        var spmr = Run(row);
        float depth = (float)(spmr.UsedTreatmentTotal / 1e6);
        var raw = Run(row, o => o with { Spmr = false });
        Assert.That(spmr.Track[3].Treatment, Is.EqualTo(raw.Track[3].Treatment / depth));
    }

    // macs3 bdgcmp -S: the documented way to undo --SPMR. The SPMR bedGraphs of callpeak (as text, "%.5f") fed to CompareBedGraphs with the depth
    // in millions reproduce the ppois track of `macs3 bdgcmp -m ppois -S depth` on the same files, row by row.
    [Test]
    public void Spmr_BedGraphs_RoundTripThroughBdgcmpScalingFactor_MatchMacs3()
    {
        static IReadOnlyList<EpigeneticsAnalyzer.BedGraphRecord> Bdg(string field) =>
            EpigeneticsAnalyzer.ParseBedGraph(field.Replace(',', '\t').Replace(';', '\n'));

        var rows = Rows().Where(r => r[9] != "-").ToList();
        Assert.That(rows, Has.Count.EqualTo(12));
        foreach (var row in rows)
        {
            var scored = EpigeneticsAnalyzer.CompareBedGraphs(
                Bdg(row[7]), Bdg(row[8]), EpigeneticsAnalyzer.BedGraphComparison.PoissonPValue, 0.0, D(row[9]));
            string actual = string.Join(';', scored.Select(r => $"{r.Chromosome},{r.Start},{r.End},{r.Value.ToString("F5", CultureInfo.InvariantCulture)}"));
            Assert.That(actual, Is.EqualTo(row[10]), $"{row[0]}: bdgcmp -S round trip");
        }
    }

    [Test]
    public void Spmr_WithoutIncludeTrack_HasNoEffect()
    {
        var row = Row("spmr_se_treat_larger");
        var spmr = Run(row, o => o with { IncludeTrack = false });
        var raw = Run(row, o => o with { IncludeTrack = false, Spmr = false });
        Assert.That(spmr.Track, Is.Empty);
        Assert.That(spmr.Peaks, Is.EqualTo(raw.Peaks));
    }
}
