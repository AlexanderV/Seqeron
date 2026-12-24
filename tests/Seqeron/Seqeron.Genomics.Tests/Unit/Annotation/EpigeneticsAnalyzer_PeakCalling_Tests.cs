// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit A26) — CallPeaks = macs3 callpeak from read intervals.
// Oracle: TestData/Epigenetics/macs3_callpeak_oracle.tsv.gz — macs3 3.1.0 (PyPI) `callpeak -f BED|BEDPE -B` on simulated
// reads (21 parameter sets: with/without control, nomodel and paired-peak model, fix-bimodal, shift, nolambda, -p, keep-dup,
// windows, paired-end). Source: MACS3 PeakDetect.py, CallPeakUnit.py, PileupV2.py, PeakModel.py; Zhang et al. (2008) Genome Biol 9:R137.

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using PeakCallingOptions = EpigeneticsAnalyzer.PeakCallingOptions;
using PeakCallingResult = EpigeneticsAnalyzer.PeakCallingResult;
using ReadInterval = EpigeneticsAnalyzer.ReadInterval;

[TestFixture]
public class EpigeneticsAnalyzer_PeakCalling_Tests
{
    private static string F(double v) => v.ToString("G6", CultureInfo.InvariantCulture);
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static IEnumerable<string[]> Rows()
    {
        using var stream = typeof(EpigeneticsAnalyzer_PeakCalling_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_callpeak_oracle.tsv.gz")!;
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

    // The callpeak command line of the oracle case as options.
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
                case "--fix-bimodal": o = o with { FixBimodal = true }; break;
                case "--nolambda": o = o with { NoLambda = true }; break;
                case "-p": o = o with { PValueCutoff = D(tokens.Dequeue()) }; break;
                case "-q": o = o with { QValueCutoff = D(tokens.Dequeue()) }; break;
                case "-s": o = o with { TagSize = I(tokens.Dequeue()) }; break;
                case "--keep-dup":
                    string k = tokens.Dequeue();
                    o = k == "all" ? o with { KeepDuplicates = null } : o with { AutoKeepDuplicates = k == "auto" };
                    break;
                case "--slocal": o = o with { SmallLocal = I(tokens.Dequeue()) }; break;
                case "--llocal": o = o with { LargeLocal = I(tokens.Dequeue()) }; break;
                case "--min-length": o = o with { MinLength = I(tokens.Dequeue()) }; break;
                case "--max-gap": o = o with { MaxGap = I(tokens.Dequeue()) }; break;
                case "--fe-cutoff": o = o with { FoldEnrichmentCutoff = D(tokens.Dequeue()) }; break;
                case "--scale-to": o = o with { ScaleToLarge = tokens.Dequeue() == "large" }; break;
                case "-m": o = o with { ModelFoldLower = I(tokens.Dequeue()), ModelFoldUpper = I(tokens.Dequeue()) }; break;
                case "--bw": o = o with { BandWidth = I(tokens.Dequeue()) }; break;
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

    [Test]
    public void CallPeaks_MatchesMacs3CallPeak_AllParameterSets()
    {
        var rows = Rows().ToList();
        Assert.That(rows, Has.Count.EqualTo(21));

        int peaks = 0;
        foreach (var row in rows)
        {
            bool paired = row[2] == "1";
            var options = Options(row[1], paired);
            var result = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options);

            var info = row[5].Split(';').Select(x => x.Split('=')).ToDictionary(x => x[0], x => x[1]);
            var actual = string.Join(';', result.Peaks.Select(p => string.Join(',',
                p.Chromosome, p.Start, p.End, p.Summit,
                (int)(10 * (double)(options.PValueCutoff is null ? p.QValueScore : p.PValueScore)),
                F(p.FoldEnrichment), F(p.PValueScore), F(p.QValueScore))));

            Assert.Multiple(() =>
            {
                Assert.That(actual, Is.EqualTo(row[6]), $"{row[0]}: peaks");
                Assert.That((int)result.FragmentSize, Is.EqualTo(I(info["d"])), $"{row[0]}: d");
                Assert.That(result.TreatmentTotal, Is.EqualTo(I(info["t"])), $"{row[0]}: treatment tags");
                Assert.That(result.ControlTotal, Is.EqualTo(I(info["c"])), $"{row[0]}: control tags");
                Assert.That(string.Join(',', result.AlternativeFragmentSizes), Is.EqualTo(info["alt"]), $"{row[0]}: alternative d");
                if (row[7] != "-")
                {
                    Assert.That(BedGraph(result, s => s.Treatment), Is.EqualTo(row[7]), $"{row[0]}: treatment pileup");
                    Assert.That(BedGraph(result, s => s.Lambda), Is.EqualTo(row[8]), $"{row[0]}: control lambda");
                }
            });
            peaks += result.Peaks.Count;
        }

        Assert.That(peaks, Is.GreaterThan(400));
    }

    // Poisson upper tail at a lone pile: background lambda only, 3 identical-position reads kept by keep-dup all.
    [Test]
    public void CallPeaks_PValueScore_IsPoissonUpperTail()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadInterval("chr1", 1000, 1036)).ToList();
        var result = EpigeneticsAnalyzer.CallPeaks(reads, null,
            new PeakCallingOptions { NoModel = true, NoLambda = true, KeepDuplicates = null, ExtensionSize = 100, EffectiveGenomeSize = 3000 });

        var peak = result.Peaks.Single();
        Assert.That((peak.Start, peak.End, peak.Summit, peak.Pileup), Is.EqualTo((1000, 1100, 1050, 3f)));
        // lambda = d * total / gsize = 0.1; -log10 P(X > 3 | 0.1) = -log10(scipy.stats.poisson.sf(3, 0.1)) = 5.414897
        Assert.That(peak.PValueScore, Is.EqualTo(5.4149f).Within(1e-4f));
        Assert.That(peak.FoldEnrichment, Is.EqualTo((float)(4 / ((double)0.1f + 1))));
    }

    [Test]
    public void CallPeaks_DuplicatesFiltered_ByDefault()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadInterval("chr1", 1000, 1036)).ToList();
        var result = EpigeneticsAnalyzer.CallPeaks(reads, null,
            new PeakCallingOptions { NoModel = true, NoLambda = true, ExtensionSize = 100, EffectiveGenomeSize = 3000 });
        Assert.That(result.TreatmentTotal, Is.EqualTo(1));
    }

    [Test]
    public void CallPeaks_InvalidInput_Throws()
    {
        var one = new[] { new ReadInterval("chr1", 0, 36) };
        var nomodel = new PeakCallingOptions { NoModel = true };
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.CallPeaks((IEnumerable<ReadInterval>)null!));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(Array.Empty<ReadInterval>()));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(one, Array.Empty<ReadInterval>(), nomodel));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(new[] { new ReadInterval("chr1", 10, 10) }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(one, one, nomodel with { ExtensionSize = 2000 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, nomodel with { LargeLocal = 0 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, new PeakCallingOptions { PairedEnd = true, Shift = 1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, nomodel with { QValueCutoff = 0 }));
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.CallPeaks(one));
    }
}
