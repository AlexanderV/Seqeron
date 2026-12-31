// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R6-A3.3) — `bismark2bedGraph --ucsc`, `--remove_spaces`, `--scaffolds` / `--gazillion` (and the options that must not change the text:
// `--ample_memory`, `--buffer_size`).
// Oracle (TestData/Epigenetics/bismark_bedgraph_extras_oracle.tsv.gz, tools/review/oracles/B15/bismark_bedgraph_extras_oracle.py): the unmodified bismark2bedGraph v0.24.2 perl script with GNU sort 9.4 (C locale)
// on three synthetic extractor inputs (chromosome names of every ordering kind: 1/2/10, chr1/chr10/chr2, chrMT/MT, GL000191.1, contig~2, ...; ids with spaces) in 29 runs, plus the order that
// `LC_ALL=C sort -k3,3V -k4,4n` gives a list of 70 names (`versort` rows). Every output file must be equal line by line.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); GNU coreutils version sort (gnulib filevercmp).

using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkBedGraphExtras_Tests
{
    // kind -> name -> sub -> lines
    private static readonly Lazy<Dictionary<(string Kind, string Name, string Sub), List<string>>> _oracle = new(Build, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

    private static Dictionary<(string, string, string), List<string>> Build()
    {
        var map = new Dictionary<(string, string, string), List<string>>();
        foreach (var line in Main.GzipResource("bismark_bedgraph_extras_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 5);
            if (!map.TryGetValue((f[0], f[1], f[2]), out var lines)) map[(f[0], f[1], f[2])] = lines = [];
            lines.Add(f[4]);
        }

        return map;
    }

    private static IEnumerable<string> Input(string caseName, string file) => _oracle.Value[("in", caseName, file)];

    private static Dictionary<string, List<string>> Outputs(string run) =>
        _oracle.Value.Where(kv => kv.Key.Kind == "out" && kv.Key.Name == run).ToDictionary(kv => kv.Key.Sub, kv => kv.Value, StringComparer.Ordinal);

    // run -> (case, files, cutoff, cx, scaffolds, ucsc, zero, removeSpaces)
    private static readonly Dictionary<string, (string Case, string[] Files, int Cutoff, bool Cx, bool Scaffolds, bool Ucsc, bool Zero, bool Remove)> Runs = new()
    {
        ["a/default"] = ("a", ["CpG_context_a.txt"], 1, false, false, false, false, false),
        ["a/ucsc"] = ("a", ["CpG_context_a.txt"], 1, false, false, true, false, false),
        ["a/scaffolds"] = ("a", ["CpG_context_a.txt"], 1, false, true, false, false, false),
        ["a/gazillion_ucsc"] = ("a", ["CpG_context_a.txt"], 1, false, true, true, false, false),
        ["a/ample"] = ("a", ["CpG_context_a.txt"], 1, false, false, false, false, false),
        ["a/ample_ucsc"] = ("a", ["CpG_context_a.txt"], 1, false, false, true, false, false),
        ["a/buffer"] = ("a", ["CpG_context_a.txt"], 1, false, false, false, false, false),
        ["a/buffer_pct"] = ("a", ["CpG_context_a.txt"], 1, false, false, false, false, false),
        ["a/cutoff2"] = ("a", ["CpG_context_a.txt"], 2, false, false, false, false, false),
        ["a/zero"] = ("a", ["CpG_context_a.txt"], 1, false, false, true, true, false),
        ["b/cx"] = ("b", ["CpG_context_b.txt", "CHG_context_b.txt", "CHH_context_b.txt"], 1, true, false, false, false, false),
        ["b/cx_scaffolds"] = ("b", ["CpG_context_b.txt", "CHG_context_b.txt", "CHH_context_b.txt"], 1, true, true, false, false, false),
        ["b/cx_ucsc"] = ("b", ["CpG_context_b.txt", "CHG_context_b.txt", "CHH_context_b.txt"], 1, true, false, true, false, false),
        ["b/cx_ample"] = ("b", ["CpG_context_b.txt", "CHG_context_b.txt", "CHH_context_b.txt"], 1, true, false, false, false, false),
        ["b/cx_scaffolds_cutoff3_ucsc"] = ("b", ["CpG_context_b.txt", "CHG_context_b.txt", "CHH_context_b.txt"], 3, true, true, true, false, false),
        ["c/remove"] = ("c", ["CpG_context_c.txt"], 1, false, false, false, false, true),
        ["c/remove_ucsc"] = ("c", ["CpG_context_c.txt"], 1, false, false, true, false, true),
        ["c/remove_scaffolds"] = ("c", ["CpG_context_c.txt"], 1, false, true, false, false, true),
        ["c/remove_ample"] = ("c", ["CpG_context_c.txt"], 1, false, false, false, false, true),
    };

    public static IEnumerable<string> AllRuns() => Runs.Keys;

    private static Dictionary<string, string> Produce(string run)
    {
        var (caseName, files, cutoff, cx, scaffolds, ucsc, zero, remove) = Runs[run];
        var result = new Dictionary<string, string>(StringComparer.Ordinal);
        var parsed = new List<EpigeneticsAnalyzer.BismarkCallFile>();
        foreach (var file in files)
        {
            var lines = Input(caseName, file).ToList();
            if (remove)
            {
                var spaces = EpigeneticsAnalyzer.RemoveSpacesFromExtractorOutput(file, string.Join('\n', lines) + "\n");
                result[spaces.Name] = spaces.Text;
                lines = spaces.Text.Split('\n').SkipLast(1).ToList();
            }

            parsed.Add(EpigeneticsAnalyzer.ParseMethylationExtractorOutput(file, lines, removeSpaces: remove));
        }

        foreach (var f in EpigeneticsAnalyzer.ConvertBismarkToBedGraph(parsed, cutoff, cx, scaffolds).ToFiles("x.bedGraph", zero, ucsc))
            result[f.Name] = f.Text;
        return result;
    }

    [TestCaseSource(nameof(AllRuns))]
    public void Files_EqualBismark2BedGraph_LineByLine(string run)
    {
        var expected = Outputs(run);
        var actual = Produce(run);
        Assert.That(actual.Keys.Order(StringComparer.Ordinal), Is.EqualTo(expected.Keys.Order(StringComparer.Ordinal)), "the set of files");
        var diffs = new List<string>();
        foreach (var (name, lines) in expected)
        {
            var got = actual[name].Split('\n').SkipLast(1).ToList();
            for (int i = 0; i < Math.Max(got.Count, lines.Count); i++)
            {
                string a = i < got.Count ? got[i] : "<missing>", e = i < lines.Count ? lines[i] : "<missing>";
                if (a != e) diffs.Add($"{name} line {i + 1}:\n  expected {e}\n  actual   {a}");
            }
        }

        Assert.That(diffs, Is.Empty, $"{run}: {diffs.Count} lines differ\n" + string.Join("\n", diffs.Take(5)));
    }

    [Test]
    public void AmpleMemoryAndBufferSize_GiveTheTextOfTheDefaultRun()
    {
        // the source check of the three memory options, confirmed by the oracle: only --scaffolds changes the text (the order of the chromosomes)
        var def = Outputs("a/default");
        Assert.Multiple(() =>
        {
            Assert.That(Outputs("a/ample")["x.bedGraph.gz"], Is.EqualTo(def["x.bedGraph.gz"]));
            Assert.That(Outputs("a/buffer")["x.bedGraph.gz"], Is.EqualTo(def["x.bedGraph.gz"]));
            Assert.That(Outputs("a/buffer_pct")["x.bismark.cov.gz"], Is.EqualTo(def["x.bismark.cov.gz"]));
            Assert.That(Outputs("a/scaffolds")["x.bedGraph.gz"], Is.Not.EqualTo(def["x.bedGraph.gz"]), "--scaffolds reorders the chromosomes");
            Assert.That(Outputs("a/scaffolds")["x.bedGraph.gz"].Order(), Is.EqualTo(def["x.bedGraph.gz"].Order()), "... and nothing else");
        });
    }

    [Test]
    public void SpacesInIds_WithoutRemoveSpaces_AreRejected_BecauseTheScriptsOutputIsGarbled()
    {
        // oracle c/no_remove: the script sorts by blank separated fields, so a space in an id shifts the position field and its coverage file is not sorted by position at all
        var rows = Outputs("c/no_remove")["x.bismark.cov.gz"].Select(l => l.Split('\t')).ToList();
        Assert.That(rows.Zip(rows.Skip(1)).Any(pair => pair.First[0] == pair.Second[0] && int.Parse(pair.First[1]) > int.Parse(pair.Second[1])), Is.True, "the oracle shows the garbling: positions of a chromosome out of order");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_c.txt", Input("c", "CpG_context_c.txt").ToList()));
    }

    [Test]
    public void RemoveSpaces_KeepsFiveColumnsAndTheHeader_UnlessNoHeader()
    {
        var withHeader = EpigeneticsAnalyzer.RemoveSpacesFromExtractorOutput("CpG_context_x.txt", "Bismark methylation extractor version v0.24.2\nr 1\t+\tc\t5\tZ\t3\t9\t+\n");
        var noHeader = EpigeneticsAnalyzer.RemoveSpacesFromExtractorOutput("CpG_context_x.txt", "r 1\t+\tc\t5\tZ\n", noHeader: true);
        Assert.Multiple(() =>
        {
            Assert.That(withHeader.Name, Is.EqualTo("CpG_context_x.txt.spaces_removed.txt"));
            Assert.That(withHeader.Text, Is.EqualTo("Bismark methylation extractor version v0.24.2\nr_1\t+\tc\t5\tZ\n"));
            Assert.That(noHeader.Text, Is.EqualTo("r_1\t+\tc\t5\tZ\n"));
        });
    }

    [Test]
    public void GnuVersionCompare_OrdersNamesLikeSort_k3_3V()
    {
        // order of `LC_ALL=C sort -k3,3V` on the key with its leading tab (the field of the script's lines)
        var names = _oracle.Value[("versort", "names", "-")];
        var shuffled = names.OrderBy(n => n, StringComparer.Ordinal).ToList();
        var sorted = shuffled.Order(Comparer<string>.Create((x, y) => EpigeneticsAnalyzer.GnuVersionCompare("\t" + x, "\t" + y))).ToList();
        Assert.That(sorted, Is.EqualTo(names));
        Assert.That(names.Count, Is.GreaterThan(60));
    }

    [Test]
    public void Scaffolds_RejectChromosomeNamesEqualUnderVersionOrder()
    {
        // chr01 and chr1 compare equal, the script then orders their lines by the whole line (the read id), which the aggregated calls no longer know
        var file = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_t.txt", ["a\t+\tchr01\t5\tZ", "b\t+\tchr1\t6\tZ"], noHeader: true);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([file], scaffolds: true));
        Assert.DoesNotThrow(() => EpigeneticsAnalyzer.ConvertBismarkToBedGraph([file]));
    }

    [Test]
    public void Ucsc_NamesGetThePrefixChr_AndMtBecomesChrM()
    {
        var file = EpigeneticsAnalyzer.ParseMethylationExtractorOutput("CpG_context_t.txt", ["a\t+\t1\t5\tZ", "b\t+\tMT\t6\tZ", "c\t-\tchrMT\t7\tz", "d\t+\tchrX\t8\tZ"], noHeader: true);
        var result = EpigeneticsAnalyzer.ConvertBismarkToBedGraph([file]);
        var lines = result.FormatUcscBedGraph().Split('\n');
        Assert.Multiple(() =>
        {
            Assert.That(lines[0], Is.EqualTo(result.FormatBedGraph().Split('\n')[0]), "the track line is copied");
            Assert.That(lines.Skip(1).Select(l => l.Split('\t')[0]).Where(c => c.Length > 0), Is.EquivalentTo(new[] { "chr1", "chrM", "chrMT", "chrX" }));
            Assert.That(result.ToFiles("my.bedGraph.gz", ucsc: true).Select(f => f.Name), Is.EqualTo(new[] { "my.bedGraph.gz", "my.bismark.cov.gz", "my.bedGraph_UCSC.bedGraph.gz" }));
        });
    }
}
