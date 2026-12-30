// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R3-A3.9) — `macs3 callvar --fermi auto|on` and the fermi-lite assembler it uses.
// Oracles:
//   TestData/Epigenetics/macs3_callvar_fermi_oracle.jsonl.gz (generator macs3_callvar_fermi_simulate.py): the VCF rows `macs3 callvar --fermi auto|on` 3.1.0 (PyPI) wrote
//     for simulated treatment / control alignments (18 dataset profiles, option sweeps, reads that cannot be aligned to the peak reference);
//   TestData/Epigenetics/fermi_lite_oracle.jsonl.gz (generator fermi_lite_simulate.py): the unitigs of the original fermi-lite C code (example.c built from the public source
//     of the macs3 3.1.0 sdist, -O = MAG_F_NO_SIMPL) for simulated read sets;
//   TestData/Epigenetics/fermi_lite_aggressive_oracle.jsonl.gz (generator fermi_lite_aggressive_simulate.py + fermi_lite_aggressive_driver.c): the same C code with the
//     graph-cleaning flags MAG_F_AGGRESSIVE 0x20 / MAG_F_POPOPEN 0x40 / (no) MAG_F_NO_SIMPL 0x80, max_bvtx, max_bdist, max_bdiff, trim_len, trim_depth (R4-A10).
// Sources: MACS3 3.1.0 Commands/callvar_cmd.py, Signal/{RACollection,UnitigRACollection}.py, Signal/swalign.c, fermi-lite (misc.c, bfc.c, htab.c, rld0.c, mrope.c, unitig.c, mag.c, bubble.c, ksw.c).

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_CallVariantsFermi_Tests
{
    private sealed record Case(string Id, string[] Args, string Peaks, string Treatment, string? Control, string Status, string Vcf);

    private static readonly Lazy<(Dictionary<string, string> Files, List<Case> Cases)> Data = new(Load);

    private static StreamReader Open(string name) => new(new GZipStream(
        typeof(EpigeneticsAnalyzer_CallVariantsFermi_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!, CompressionMode.Decompress));

    private static (Dictionary<string, string>, List<Case>) Load()
    {
        using var reader = Open("macs3_callvar_fermi_oracle.jsonl.gz");
        var files = new Dictionary<string, string>();
        var cases = new List<Case>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var root = doc.RootElement;
            if (root.TryGetProperty("file", out var file))
            {
                files[file.GetString()!] = root.GetProperty("text").GetString()!;
                continue;
            }

            string? Str(string name) => root.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;
            cases.Add(new Case(Str("id")!, root.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToArray(), Str("peaks")!, Str("treatment")!, Str("control"),
                Str("status")!, Str("vcf")!));
        }

        return (files, cases);
    }

    private static EpigeneticsAnalyzer.CallVariantsOptions Options(string[] args)
    {
        var o = new EpigeneticsAnalyzer.CallVariantsOptions();
        for (int i = 0; i < args.Length; i += 2)
        {
            string value = args[i + 1];
            double Number() => double.Parse(value, CultureInfo.InvariantCulture);
            o = args[i] switch
            {
                "--fermi" => o with { Fermi = value switch { "on" => EpigeneticsAnalyzer.CallVariantsFermiMode.On, "auto" => EpigeneticsAnalyzer.CallVariantsFermiMode.Auto, _ => EpigeneticsAnalyzer.CallVariantsFermiMode.Off } },
                "--fermi-overlap" => o with { FermiMinimumOverlap = (int)Number() },
                "-Q" => o with { MinBaseQuality = (int)Number() },
                "-D" => o with { MaxDuplicates = (int)Number() },
                "-g" => o with { MinHeterozygousGenotypeQuality = Number() },
                "-G" => o with { MinHomozygousGenotypeQuality = Number() },
                "--top2alleles-mratio" => o with { Top2AllelesMinRatio = Number() },
                "--altallele-count" => o with { MinAlternativeAlleleCount = (int)Number() },
                "--max-ar" => o with { MaxAlleleRatio = Number() },
                _ => throw new InvalidOperationException(args[i]),
            };
        }

        return o;
    }

    private static string Run(Case c)
    {
        var files = Data.Value.Files;
        var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(files[c.Peaks], files[c.Treatment], c.Control == null ? null : files[c.Control], Options(c.Args));
        return EpigeneticsAnalyzer.FormatVariantsAsVcf(variants, includeHeader: false).TrimEnd('\n');
    }

    private static void AssertMatches(IEnumerable<Case> cases, int expectedCount)
    {
        var list = cases.ToList();
        Assert.That(list, Has.Count.EqualTo(expectedCount));
        foreach (var c in list)
        {
            if (c.Status == "error")
            {
                // macs3 stops with a TypeError (the whole-peak call on a missing unitig collection)
                Assert.Throws<InvalidOperationException>(() => Run(c), c.Id);
                continue;
            }

            Assert.That(Run(c), Is.EqualTo(c.Vcf), c.Id);
        }
    }

    private static IEnumerable<Case> Cases(Func<string, bool> filter) => Data.Value.Cases.Where(c => filter(c.Id));

    [Test]
    public void OracleSet_HasTheExpectedShape()
    {
        Assert.That(Data.Value.Cases, Has.Count.EqualTo(130));
        Assert.That(Data.Value.Cases.Count(c => c.Status == "error"), Is.EqualTo(6));
        Assert.That(Data.Value.Cases.Count(c => c.Status == "ok" && c.Vcf.Length == 0), Is.EqualTo(10));
        Assert.That(Data.Value.Cases.Count(c => c.Args.Contains("auto")), Is.EqualTo(Data.Value.Cases.Count(c => c.Args.Contains("on"))));
    }

    [Test]
    public void FermiAuto_MatchesMacs3_EveryDatasetProfile()
    {
        AssertMatches(Cases(id => id.EndsWith("_auto", StringComparison.Ordinal)), 20);
    }

    [Test]
    public void FermiOn_MatchesMacs3_EveryDatasetProfile()
    {
        // f06, f13, f14, f17, g01: macs3 fails (no unitig collection of a peak) and so does the method
        AssertMatches(Cases(id => id.EndsWith("_on", StringComparison.Ordinal)), 20);
    }

    [Test]
    public void FermiAuto_WithOptionSweeps_MatchesMacs3()
    {
        // --fermi-overlap 3/20/25/31/33/40 (an odd overlap halves to a float handed to a Cython int), -Q, -D, --altallele-count, --max-ar, --top2alleles-mratio, -g/-G on three datasets
        AssertMatches(Cases(id => id.Contains("_auto_", StringComparison.Ordinal)), 45);
    }

    [Test]
    public void FermiOn_WithOptionSweeps_MatchesMacs3()
    {
        AssertMatches(Cases(id => id.Contains("_on_", StringComparison.Ordinal)), 45);
    }

    [Test]
    public void FermiOff_IsTheFirstPass()
    {
        // the default of the options is auto, off is the first pass of macs3 (locked by the --fermi off oracle of EpigeneticsAnalyzer_CallVariants_Tests)
        Assert.That(new EpigeneticsAnalyzer.CallVariantsOptions().Fermi, Is.EqualTo(EpigeneticsAnalyzer.CallVariantsFermiMode.Auto));
        Assert.That(new EpigeneticsAnalyzer.CallVariantsOptions().FermiMinimumOverlap, Is.EqualTo(30));
        var c = Cases(id => id == "f01_auto").Single();
        var off = EpigeneticsAnalyzer.CallVariantsInPeaks(
            Data.Value.Files[c.Peaks], Data.Value.Files[c.Treatment], Data.Value.Files[c.Control!], new EpigeneticsAnalyzer.CallVariantsOptions { Fermi = EpigeneticsAnalyzer.CallVariantsFermiMode.Off });
        var auto = EpigeneticsAnalyzer.CallVariantsInPeaks(Data.Value.Files[c.Peaks], Data.Value.Files[c.Treatment], Data.Value.Files[c.Control!], Options(c.Args));
        Assert.That(off, Is.Not.EqualTo(auto), "the dataset has an indel / reference-biased call that the assembly changes");
    }

    // ------------------------------------------------------------ fermi-lite

    private sealed record Assembly(string Id, int ErrorK, int Overlap, List<(string Seq, string? Qual)> Reads, List<(string Seq, int Nsr, string Cov)> Unitigs);

    private static List<Assembly> LoadAssemblies()
    {
        using var reader = Open("fermi_lite_oracle.jsonl.gz");
        var list = new List<Assembly>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Assembly(r.GetProperty("id").GetString()!, r.GetProperty("e").GetInt32(), r.GetProperty("l").GetInt32(),
                r.GetProperty("reads").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString())).ToList(),
                r.GetProperty("unitigs").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetInt32(), x[2].GetString()!)).ToList()));
        }

        return list;
    }

    [Test]
    public void FermiLite_MatchesTheCLibrary_UnitigsReadCountsAndCoverage()
    {
        var all = LoadAssemblies();
        Assert.That(all, Has.Count.EqualTo(28));
        foreach (var a in all)
        {
            var got = FermiLiteAssembler.Assemble(a.Reads, new FermiLiteOptions { ErrorCorrectionK = a.ErrorK, MinAssemblyOverlap = a.Overlap });
            Assert.That(got.Select(u => (u.Sequence, u.ReadCount, u.Coverage)), Is.EqualTo(a.Unitigs), a.Id);
        }
    }

    [Test]
    public void FermiLite_AggressivePasses_MatchTheCLibrary()
    {
        // 40 read sets x 14 option combinations (flags 0x80 / 0xC0 / 0xA0 / 0xE0 / 0x00 / 0x40 / 0x20 / 0x60, bubble limits, mag_g_trim_open): 560 assemblies
        using var reader = Open("fermi_lite_aggressive_oracle.jsonl.gz");
        int sets = 0, runs = 0, differing = 0;
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            string id = r.GetProperty("id").GetString()!;
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString())).ToList();
            List<(string, int, string)>? baseline = null;
            foreach (var run in r.GetProperty("runs").EnumerateArray())
            {
                int flag = run.GetProperty("flag").GetInt32();
                var options = new FermiLiteOptions
                {
                    ErrorCorrectionK = r.GetProperty("e").GetInt32(),
                    MinAssemblyOverlap = r.GetProperty("l").GetInt32(),
                    AggressiveTipTrimming = (flag & 0x20) != 0,
                    OpenBubblePopping = (flag & 0x40) != 0,
                    SimplifyBubbles = (flag & 0x80) == 0,
                    TrimLength = run.GetProperty("trim").GetInt32(),
                    TrimDepth = run.GetProperty("depth").GetInt32(),
                    MaxBubbleVertices = run.GetProperty("bvtx").GetInt32(),
                    MaxBubbleDistance = run.GetProperty("bdist").GetInt32(),
                    MaxBubbleLengthDifference = run.GetProperty("bdiff").GetInt32(),
                };
                var expected = run.GetProperty("unitigs").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetInt32(), x[2].GetString()!)).ToList();
                var got = FermiLiteAssembler.Assemble(reads, options).Select(u => (u.Sequence, u.ReadCount, u.Coverage)).ToList();
                Assert.That(got, Is.EqualTo(expected), $"{id} flag 0x{flag:x2} trim {options.TrimLength}/{options.TrimDepth} bubble {options.MaxBubbleVertices}/{options.MaxBubbleDistance}/{options.MaxBubbleLengthDifference}");
                ++runs;
                if (flag == 0x80 && options.TrimLength == 0 && options.MaxBubbleLengthDifference == 50)
                    baseline = expected;
                else if (baseline != null && !expected.SequenceEqual(baseline))
                    ++differing;
            }

            ++sets;
        }

        Assert.That(sets, Is.EqualTo(40));
        Assert.That(runs, Is.EqualTo(560));
        Assert.That(differing, Is.GreaterThan(100), "the oracle must exercise the passes (the C library's output differs from the MACS3 flags in these runs)");
    }

    [Test]
    public void FermiLite_AggressiveOptions_AreOffByDefault()
    {
        var o = new FermiLiteOptions();
        Assert.That((o.AggressiveTipTrimming, o.OpenBubblePopping, o.SimplifyBubbles, o.TrimLength, o.TrimDepth, o.MaxBubbleVertices, o.MaxBubbleDistance), Is.EqualTo((false, false, false, 0, 6, 64, 512)));
    }

    [Test]
    public void FermiLite_NoReads_NoUnitigs()
    {
        Assert.That(FermiLiteAssembler.Assemble([]), Is.Empty);
    }

    [Test]
    public void FermiLite_QualityLengthMismatch_Throws()
    {
        Assert.Throws<ArgumentException>(() => FermiLiteAssembler.Assemble([("ACGT", "II")]));
    }
}
