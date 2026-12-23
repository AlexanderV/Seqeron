// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R2-A3.6) — `macs3 hmmratac` (HMMRATAC, Tarbell & Liu 2019, NAR 47:e91).
// Oracle: TestData/Epigenetics/macs3_hmmratac_oracle.tsv.gz (generator macs3_hmmratac_simulate.py) — macs3 3.1.0 (PyPI) with hmmlearn 0.3.3,
// scikit-learn 1.10 and numpy; every file macs3 writes (narrowPeak, states, likelihood and digested bedGraphs, training regions, model JSON,
// cutoff analysis) is compared with the analyzer's output of the same command, value by value (bedGraph values at the "%.5f" MACS3 writes).
// Sources: MACS3 hmmratac_cmd.py, HMMR_EM.py, HMMR_Signal_Processing.py, HMMR_HMM.py, BedGraph.py, Region.py, PeakIO.py, PairedEndTrack.py
// (PETrackI / PETrackII), PileupV2.py, Parser.py (FragParser).

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BedGraphRecord = EpigeneticsAnalyzer.BedGraphRecord;
using GenomicInterval = EpigeneticsAnalyzer.GenomicInterval;
using HmmRatacEmission = EpigeneticsAnalyzer.HmmRatacEmission;
using HmmRatacModel = EpigeneticsAnalyzer.HmmRatacModel;
using HmmRatacOptions = EpigeneticsAnalyzer.HmmRatacOptions;
using HmmRatacResult = EpigeneticsAnalyzer.HmmRatacResult;

[TestFixture]
public class EpigeneticsAnalyzer_HmmRatac_Tests
{
    private sealed record Case(string Id, string Data, string Args, Dictionary<string, string> Files);

    private static readonly Lazy<(Dictionary<string, string> Data, List<Case> Cases)> Oracle = new(Load);

    private static (Dictionary<string, string>, List<Case>) Load()
    {
        using var stream = typeof(EpigeneticsAnalyzer_HmmRatac_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_hmmratac_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var data = new Dictionary<string, string>();
        var cases = new List<Case>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            string[] f = line.Split('\t', 4);
            switch (f[0])
            {
                case "DATA": data[f[1]] = line.Split('\t', 3)[2]; break;
                case "CASE": cases.Add(new Case(f[1], f[2], f[3], new Dictionary<string, string>())); break;
                case "FILE": cases.Single(c => c.Id == f[1]).Files[f[2]] = f[3]; break;
            }
        }
        return (data, cases);
    }

    private static Case Get(string id) => Oracle.Value.Cases.Single(c => c.Id == id);

    private static string[] Lines(string payload) => payload.Split('|');

    private static List<GenomicInterval> Intervals(string payload) => Lines(payload).Select(l => l.Split('\t')).Select(f => new GenomicInterval(f[0], int.Parse(f[1], CultureInfo.InvariantCulture), int.Parse(f[2], CultureInfo.InvariantCulture))).ToList();

    private static string BedGraph(IEnumerable<BedGraphRecord> records) => string.Join('|', records.Select(b => string.Create(CultureInfo.InvariantCulture, $"{b.Chromosome}\t{b.Start}\t{b.End}\t{(double)b.Value:F5}")));

    // the options of one macs3 command line
    private static HmmRatacOptions Options(Case c)
    {
        var o = new HmmRatacOptions();
        var t = new Queue<string>(c.Args.Split(' ', StringSplitOptions.RemoveEmptyEntries));
        while (t.TryDequeue(out string? token))
        {
            switch (token)
            {
                case "-l": o = o with { LowerCutoff = double.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-u": o = o with { UpperCutoff = double.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--no-fragem": o = o with { SkipFragmentEm = true }; break;
                case "--pileup-short": o = o with { PileupShort = true }; break;
                case "--remove-dup": o = o with { RemoveDuplicates = true }; break;
                case "-e": t.Dequeue(); o = o with { Blacklist = Intervals(Oracle.Value.Data["BL"]) }; break;
                case "--binsize": o = o with { BinSize = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--minlen": o = o with { OpenRegionMinLength = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--decoding-steps": o = o with { DecodingSteps = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--hmm-type": o = o with { Emission = t.Dequeue() == "poisson" ? HmmRatacEmission.Poisson : HmmRatacEmission.Gaussian }; break;
                case "--randomSeed": o = o with { RandomSeed = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-t": o = o with { TrainingRegions = Intervals(t.Dequeue()) }; break;
                case "--model": o = o with { Model = HmmRatacModel.FromJson(t.Dequeue()) }; break;
                case "--barcodes": o = o with { Barcodes = t.Dequeue().Split(',').ToHashSet() }; break;
                case "--max-count": o = o with { MaxCount = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--cutoff-analysis-only": break;
                case "--cutoff-analysis-max": o = o with { CutoffAnalysisMax = double.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "--cutoff-analysis-steps": o = o with { CutoffAnalysisSteps = int.Parse(t.Dequeue(), CultureInfo.InvariantCulture) }; break;
                default: throw new InvalidOperationException(token);
            }
        }
        return o with { IncludeDigestedSignals = true };
    }

    private static HmmRatacResult Run(Case c)
    {
        string data = Oracle.Value.Data[c.Data].Replace('|', '\n');
        HmmRatacOptions o = Options(c);
        return c.Data == "F"
            ? EpigeneticsAnalyzer.CallHmmRatac(EpigeneticsAnalyzer.ParseFragFragments(data), o)
            : EpigeneticsAnalyzer.CallHmmRatac(EpigeneticsAnalyzer.ParseBedpeFragments(data), o);
    }

    private static string Cutoff(Case c)
    {
        string data = Oracle.Value.Data[c.Data].Replace('|', '\n');
        HmmRatacOptions o = Options(c);
        return c.Data == "F"
            ? EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(EpigeneticsAnalyzer.ParseFragFragments(data), o)
            : EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(EpigeneticsAnalyzer.ParseBedpeFragments(data), o);
    }

    private static void AssertSameJson(JsonElement expected, JsonElement actual, string path)
    {
        Assert.That(actual.ValueKind, Is.EqualTo(expected.ValueKind), path);
        switch (expected.ValueKind)
        {
            case JsonValueKind.Array:
                Assert.That(actual.GetArrayLength(), Is.EqualTo(expected.GetArrayLength()), path);
                for (int i = 0; i < expected.GetArrayLength(); i++) AssertSameJson(expected[i], actual[i], $"{path}[{i}]");
                break;
            case JsonValueKind.Number:
                double e = expected.GetDouble(), a = actual.GetDouble();
                Assert.That(a, Is.EqualTo(e).Within(1e-8 * Math.Abs(e) + 1e-30), path);
                break;
            case JsonValueKind.String:
                Assert.That(actual.GetString(), Is.EqualTo(expected.GetString()), path);
                break;
            case JsonValueKind.Object:
                foreach (var p in expected.EnumerateObject()) AssertSameJson(p.Value, actual.GetProperty(p.Name), $"{path}.{p.Name}");
                break;
        }
    }

    private static void AssertMatchesOracle(Case c, HmmRatacResult r)
    {
        var f = c.Files;
        Assert.That(r.ToNarrowPeak().TrimEnd('\n').Replace('\n', '|'), Is.EqualTo(f["accessible_regions.narrowPeak"]), $"{c.Id}: narrowPeak");
        Assert.That(string.Join('|', r.States.Where(s => s.State != "bg").Select(s => $"{s.Chromosome}\t{s.Start}\t{s.End}\t{s.State}")), Is.EqualTo(f["states.bed"]), $"{c.Id}: states.bed");
        Assert.That(BedGraph(r.OpenLikelihood), Is.EqualTo(f["open.bdg"]), $"{c.Id}: open.bdg");
        Assert.That(BedGraph(r.NucleosomalLikelihood), Is.EqualTo(f["nuc.bdg"]), $"{c.Id}: nuc.bdg");
        Assert.That(BedGraph(r.BackgroundLikelihood), Is.EqualTo(f["bg.bdg"]), $"{c.Id}: bg.bdg");
        if (f.TryGetValue("training_regions.bed", out string? tr))
            Assert.That(string.Join('|', r.TrainingRegions.Select(t => $"{t.Chromosome}\t{t.Start}\t{t.End}")), Is.EqualTo(tr), $"{c.Id}: training regions");
        if (f.TryGetValue("cutoff_analysis.tsv", out string? ca))
            Assert.That(r.CutoffAnalysis.TrimEnd('\n').Replace('\n', '|'), Is.EqualTo(ca), $"{c.Id}: cutoff analysis");
        string[] names = ["short", "mono", "di", "tri"];
        for (int i = 0; i < 4; i++)
        {
            if (f.TryGetValue($"digested_{names[i]}.bdg", out string? d))
                Assert.That(BedGraph(r.DigestedSignals![i]), Is.EqualTo(string.Join('|', Lines(d).Skip(1))), $"{c.Id}: digested {names[i]}");
        }
        if (f.TryGetValue("model.json", out string? modelJson))   // a run with --model writes no model
        {
            using var expected = JsonDocument.Parse(modelJson);
            using var actual = JsonDocument.Parse(r.Model.ToJson());
            AssertSameJson(expected.RootElement, actual.RootElement, $"{c.Id}: model");
        }
    }

    [Test]
    public void OracleHasTheExpectedCases()
    {
        Assert.That(Oracle.Value.Cases.Select(c => c.Id), Is.EqualTo(new[] { "a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8", "a9", "a10", "a11", "a12", "f1", "f2", "f3", "f4" }));
    }

    [TestCase("a1")]   // defaults (-l 3 -u 30): EM, training regions, Gaussian HMM, accessible regions
    [TestCase("a2")]   // --no-fragem
    [TestCase("a3")]   // --pileup-short (the short signal is divided by the mean pileup in place before it feeds the HMM)
    [TestCase("a4")]   // --remove-dup
    [TestCase("a5")]   // -e blacklist (PETrackI.exclude: never tests the last fragment of a chromosome)
    [TestCase("a6")]   // --binsize 20 --minlen 150
    [TestCase("a7")]   // --decoding-steps 3: chunks of candidate regions, decoded from the last chromosome of a chunk
    [TestCase("a8")]   // --hmm-type poisson
    [TestCase("a9")]   // --randomSeed 7
    [TestCase("a10")]  // -t training regions as given (no flanking)
    [TestCase("a11")]  // --model of case a1: no training
    [TestCase("f1")]   // -f FRAG (count-weighted PETrackII, RandomState sampling for the EM)
    [TestCase("f2")]   // FRAG --barcodes --max-count -e
    [TestCase("f3")]   // FRAG --pileup-short --no-fragem
    public void CallHmmRatac_MatchesMacs3_EveryOutputFile(string id)
    {
        Case c = Get(id);
        HmmRatacResult r = Run(c);
        AssertMatchesOracle(c, r);
        Assert.That(r.AccessibleRegions, Is.Not.Empty);
    }

    [TestCase("a12")]
    [TestCase("f4")]
    public void CutoffAnalysisOnly_MatchesMacs3(string id)
    {
        Case c = Get(id);
        Assert.That(Cutoff(c).TrimEnd('\n').Replace('\n', '|'), Is.EqualTo(c.Files["cutoff_analysis.tsv"]));
    }

    [Test]
    public void Defaults_TheFourFragmentLengthMeansAreEmEstimatesRoundedToOneDecimal()
    {
        HmmRatacResult r = Run(Get("a1"));
        Assert.That(r.FragmentMeans[0], Is.EqualTo(50));
        Assert.That(r.FragmentStandardDeviations[0], Is.EqualTo(20));
        Assert.That(r.FragmentMeans.Skip(1).Select(m => Math.Round(m, 1)), Is.EqualTo(r.FragmentMeans.Skip(1).Select(m => Math.Round((float)m, 1))).Within(0.0001));
        Assert.That(r.FragmentMeans[1], Is.InRange(150, 250));
        Assert.That(r.FragmentMeans[2], Is.InRange(300, 450));
        Assert.That(r.ModelConverged, Is.True);
        Assert.That(r.TrainingLogLikelihood, Has.Count.GreaterThan(1));
        Assert.That(r.Model.OpenState, Is.Not.EqualTo(r.Model.BackgroundState));
    }

    [Test]
    public void ModelJson_RoundTrips_AndModelRunEqualsTrainedRun()
    {
        HmmRatacResult trained = Run(Get("a1"));
        HmmRatacModel parsed = HmmRatacModel.FromJson(trained.Model.ToJson());
        Assert.That(parsed.ToJson(), Is.EqualTo(trained.Model.ToJson()));
        Assert.That(parsed.OpenState, Is.EqualTo(trained.Model.OpenState));
        Assert.That(parsed.BinSize, Is.EqualTo(10));
        Assert.That(Run(Get("a11")).ToNarrowPeak(), Is.EqualTo(trained.ToNarrowPeak()));
    }

    [Test]
    public void FormatNarrowPeak_NumbersPeaksAcrossChromosomes_ScoreIsIntOfTenTimesFoldChange()
    {
        string text = EpigeneticsAnalyzer.FormatHmmRatacNarrowPeak(
        [
            new EpigeneticsAnalyzer.HmmRatacAccessibleRegion("chr1", 100, 400, 250, 4.78f),
            new EpigeneticsAnalyzer.HmmRatacAccessibleRegion("chr2", 10, 90, 50, 0.99f),
        ]);
        Assert.That(text, Is.EqualTo("chr1\t100\t400\tMACS_peak_1\t47\t.\t0\t0\t0\t150\nchr2\t10\t90\tMACS_peak_2\t9\t.\t0\t0\t0\t40\n"));
    }

    [Test]
    public void FragParser_ReadsFiveColumns_CapsCountAndSkipsHeader()
    {
        var records = EpigeneticsAnalyzer.ParseFragFragments("# header\ntrack x\nchr1\t10\t50\tAAAC\t3\nchr2\t5\t90\tTTTG\t99999\nchr3\t-4\t9\tX\t1\n");
        Assert.That(records, Is.EqualTo(new[]
        {
            new EpigeneticsAnalyzer.FragmentRecord("chr1", 10, 50, "AAAC", 3),
            new EpigeneticsAnalyzer.FragmentRecord("chr2", 5, 90, "TTTG", 65535),
        }));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseFragFragments("chr1\t10\t50\tAAAC\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseFragFragments("chr1\t50\t10\tAAAC\t1\n"));
    }

    [Test]
    public void RemoveDuplicates_OnFrag_IsRejected_AsMacs3HasNoFilterDupOnPETrackII()
    {
        var records = EpigeneticsAnalyzer.ParseFragFragments(Oracle.Value.Data["F"].Replace('|', '\n'));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(records, new HmmRatacOptions { RemoveDuplicates = true, LowerCutoff = 3, UpperCutoff = 30 }));
    }

    [Test]
    public void InvalidOptions_Throw()
    {
        var fragments = EpigeneticsAnalyzer.ParseBedpeFragments(Oracle.Value.Data["A"].Replace('|', '\n'));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.CallHmmRatac((IEnumerable<EpigeneticsAnalyzer.ReadInterval>)null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { PrescanCutoff = 1 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { LowerCutoff = 30, UpperCutoff = 3 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { FragmentMeans = [50, 200, 400] }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { BinSize = 0 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { MinFragmentProbability = 1 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallHmmRatac(fragments, new HmmRatacOptions { LowerCutoff = 1000, UpperCutoff = 2000 }));
            Assert.Throws<FormatException>(() => HmmRatacModel.FromJson("{\"hmm_type\":\"lstm\"}"));
            Assert.Throws<FormatException>(() => HmmRatacModel.FromJson("{\"startprob\":[1]}"));
        });
    }
}
