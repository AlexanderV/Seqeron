// ASSEMBLY-COMPLETE-001 (B10 R4-WP11b, A21-37): BUSCO 6.1.0 odb12 / odb12.2 length rules of hmmer.py _sort_matches and the hmmsearch
// filter cascade inside AssessProfileCompleteness. Oracle: tools/review/oracles/B10/busco_odb12_oracle.py.
// Sources: gitlab.com/ezlab/busco src/busco/busco_tools/hmmer.py (_sort_matches, _load_length), CHANGELOG 6.1.0.

using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_ProfileCompletenessOdb12_Tests
{
    private static IEnumerable<JsonElement> Lines(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var s = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        foreach (string l in new StreamReader(s).ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries))
            yield return JsonDocument.Parse(l).RootElement;
    }

    [Test]
    public void ClassifyProfileDomainRows_Odb12Rules_MatchTranscription_180Scenarios()
    {
        int n = 0, legacy = 0, v2 = 0;
        foreach (var c in Lines("busco_odb12_oracle.jsonl"))
        {
            var version = c.GetProperty("version").GetString() == "odb12" ? BuscoDatasetVersion.Odb12 : BuscoDatasetVersion.Odb12_2;
            var profs = c.GetProperty("profiles").EnumerateArray().ToList();
            var cutoffs = profs.ToDictionary(
                p => p.GetProperty("id").GetString()!,
                p => new BuscoProfileCutoff(p.GetProperty("score").GetDouble(), p.GetProperty("length").GetDouble(), p.GetProperty("sigma").GetDouble()));
            var rows = profs.Select(p => (Id: p.GetProperty("id").GetString()!, Rows: (IReadOnlyList<HmmerDomainRow>)p.GetProperty("rows").EnumerateArray()
                .Select(r => new HmmerDomainRow(r.GetProperty("target").GetString()!, r.GetProperty("tlen").GetInt32(), r.GetProperty("qlen").GetInt32(),
                    r.GetProperty("score").GetDouble(), r.GetProperty("hf").GetInt32(), r.GetProperty("ht").GetInt32(),
                    r.GetProperty("ef").GetInt32(), r.GetProperty("et").GetInt32())).ToList())).ToList();
            var report = ClassifyProfileDomainRows(rows, cutoffs, profs.Select(p => p.GetProperty("id").GetString()!).ToList(),
                c.GetProperty("proteins").GetBoolean(), version);
            var expect = c.GetProperty("expect");
            foreach (var (cls, name) in new[] { (BuscoProfileClass.Single, "single"), (BuscoProfileClass.Duplicated, "duplicated"),
                         (BuscoProfileClass.Fragmented, "fragmented"), (BuscoProfileClass.Missing, "missing") })
            {
                var got = report.Calls.Where(x => x.Class == cls).Select(x => x.ProfileId).Order(StringComparer.Ordinal).ToList();
                var exp = expect.GetProperty(name).EnumerateArray().Select(e => e.GetString()!).ToList();
                Assert.That(got, Is.EqualTo(exp), $"scenario {n} {version} {name}");
            }

            if (version == BuscoDatasetVersion.Odb12) legacy++; else v2++;
            n++;
        }

        Assert.That((n, legacy, v2), Is.EqualTo((180, 60, 120)));
    }

    [Test]
    public void Odb12_Legacy_CompleteIffMatchedLengthAtLeast80PercentOfProfile_NoVeryLarge()
    {
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["a"] = new(50, 999, 1) }; // lengths unused by the legacy rule
        HmmerDomainRow Row(int to) => new("x|c:1-300|+", 500, 100, 60, 1, to, 1, 100);
        foreach (var (to, expected) in new[] { (80, BuscoProfileClass.Single), (79, BuscoProfileClass.Fragmented), (100, BuscoProfileClass.Single) })
        {
            IReadOnlyList<HmmerDomainRow> r = [Row(to)];
            Assert.That(ClassifyProfileDomainRows([("a", r)], cut, ["a"], false, BuscoDatasetVersion.Odb12).Calls[0].Class, Is.EqualTo(expected), $"matched {to}");
        }
    }

    [Test]
    public void Odb12_2_UsesTargetLength_WithMarginMinAndUpperBound()
    {
        // median 200, smad 10: margin = min(25, 20) = 20; qlen 150 -> lower = min(180, 180, 120) = 120; upper = 300.
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["a"] = new(50, 200, 10) };
        HmmerDomainRow Row(int tlen) => new("x|c:1-300|+", tlen, 150, 60, 1, 150, 1, 150);
        foreach (var (tlen, expected) in new[] { (120, BuscoProfileClass.Single), (119, BuscoProfileClass.Fragmented), (300, BuscoProfileClass.Single), (301, BuscoProfileClass.Single) })
        {
            IReadOnlyList<HmmerDomainRow> r = [Row(tlen)];
            Assert.That(ClassifyProfileDomainRows([("a", r)], cut, ["a"], false, BuscoDatasetVersion.Odb12_2).Calls[0].Class, Is.EqualTo(expected), $"tlen {tlen}");
        }

        // The matched HMM length no longer matters (only 10 of 150 profile nodes matched, target length inside the window).
        IReadOnlyList<HmmerDomainRow> few = [new("x|c:1-300|+", 210, 150, 60, 1, 10, 1, 10)];
        Assert.That(ClassifyProfileDomainRows([("a", few)], cut, ["a"], false, BuscoDatasetVersion.Odb12_2).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
        // large smad: margin capped at 25 (not 2*smad = 200): median 200, smad 100, qlen 300 -> lower = min(180, 175, 240) = 175.
        var wide = new Dictionary<string, BuscoProfileCutoff> { ["a"] = new(50, 200, 100) };
        HmmerDomainRow W(int tlen) => new("x|c:1-300|+", tlen, 300, 60, 1, 300, 1, 300);
        IReadOnlyList<HmmerDomainRow> w1 = [W(175)], w2 = [W(174)];
        Assert.That(ClassifyProfileDomainRows([("a", w1)], wide, ["a"], false, BuscoDatasetVersion.Odb12_2).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
        Assert.That(ClassifyProfileDomainRows([("a", w2)], wide, ["a"], false, BuscoDatasetVersion.Odb12_2).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Fragmented));
    }

    [Test]
    public void ParseBuscoLengthCutoffsOdb12_2_MedianAndScaledMad_NoZeroReplacement()
    {
        var d = ParseBuscoLengthCutoffsOdb12_2("1at1 250.5 12.3\n\n2at1\t100\t0\n");
        Assert.That(d["1at1"], Is.EqualTo((250.5, 12.3)));
        Assert.That(d["2at1"], Is.EqualTo((100.0, 0.0)));
        Assert.Throws<FormatException>(() => ParseBuscoLengthCutoffsOdb12_2("a 1\n"));
    }

    [Test]
    public void AssessProfileCompleteness_TextOverload_Odb12Versions()
    {
        string sh3;
        using (var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!)
            sh3 = new StreamReader(s).ReadToEnd();
        var planted = Lines("profile_hmm_planted.jsonl").First(x => x.GetProperty("expect").GetString() == "single").GetProperty("genome").GetString()!;
        // legacy odb12: no lengths file at all
        var legacy = AssessProfileCompleteness([("g", planted)], [("SH3_1", sh3)], "SH3_1 15\n", null, datasetVersion: BuscoDatasetVersion.Odb12);
        Assert.That(legacy.TotalGenes, Is.EqualTo(1));
        Assert.That(legacy.CompleteSingleCopy + legacy.Fragmented, Is.EqualTo(1));
        var v2 = AssessProfileCompleteness([("g", planted)], [("SH3_1", sh3)], "SH3_1 15\n", "SH3_1 48 4\n", datasetVersion: BuscoDatasetVersion.Odb12_2);
        Assert.That(v2.TotalGenes, Is.EqualTo(1));
        Assert.Throws<ArgumentNullException>(() => AssessProfileCompleteness([("g", planted)], [("SH3_1", sh3)], "SH3_1 15\n", null, datasetVersion: BuscoDatasetVersion.Odb12_2));
    }

    [Test]
    public void AssessProfileCompleteness_Filters_MaxIsASupersetOfDefaultCascade()
    {
        string sh3;
        using (var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!)
            sh3 = new StreamReader(s).ReadToEnd();
        var hmm = Plan7ProfileHmm.Parse(sh3);
        var profile = new BuscoProfile("sh3at1", hmm, new BuscoProfileCutoff(15, 48, 4));
        foreach (var c in Lines("profile_hmm_planted.jsonl"))
        {
            string genome = c.GetProperty("genome").GetString()!;
            var def = AssessProfileCompleteness([("g", genome)], [profile]);
            var max = AssessProfileCompleteness([("g", genome)], [profile], 1, null, BuscoDatasetVersion.Odb10, Plan7ProfileHmm.Plan7SearchOptions.Max);
            // every profile found with the filters is found without them
            Assert.That(max.Summary.Missing, Is.LessThanOrEqualTo(def.Summary.Missing));
        }
    }
}
