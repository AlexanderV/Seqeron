// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;
using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP61 (F280): the EMBOSS 6.6.0 sequence programs run from their command line (<see cref="EmbossProgramRunner"/>) equal the installed programs byte for byte: the standard output, the error stream, the exit status and
/// every file the program writes (with the clock of the recorded run: <see cref="EmbossRunEnvironment"/>), on the rows of TestData/Alignment/emboss_prog_&lt;program&gt;_oracle.jsonl.gz (scripts/alignment/emboss_prog_oracle_lib.py and the generate_emboss_prog_*_oracle.py scripts of the programs:
/// every row is one run of <c>&lt;program&gt; -auto ARGS</c> in a work directory that holds the input files). A row on which the reference program dies by a signal or never ends must be refused by the port
/// (<see cref="InvalidOperationException"/>: the result is not defined).
/// </summary>
[TestFixture]
public class EmbossPrograms_Oracle_Tests
{
    private const string Prefix = "emboss_prog_";
    private const string Suffix = "_oracle.jsonl.gz";

    // a name "<program>.<set>" (emboss_prog_wordmatch.formats_oracle.jsonl.gz) is a further set of rows of the program <program> (the input formats of wordmatch: B09 WP110e, F435)
    public static IEnumerable<string> Programs()
    {
        foreach (string name in Assembly.GetExecutingAssembly().GetManifestResourceNames().OrderBy(n => n, StringComparer.Ordinal))
        {
            int i = name.IndexOf(Prefix, StringComparison.Ordinal);
            if (i >= 0 && name.EndsWith(Suffix, StringComparison.Ordinal))
                yield return name[(i + Prefix.Length)..^Suffix.Length];
        }
    }

    // the server of a recorded run (B09 WP113e): the port must ask for the addresses the installed program asked for, and gets what the server answered
    private sealed class RecordedServer : IReadOnlyDictionary<string, string?>
    {
        private readonly Dictionary<string, string?> _replies;
        private readonly HashSet<string> _refused;
        private readonly HashSet<string> _asked = new(StringComparer.Ordinal);

        public RecordedServer(JsonElement row)
        {
            _replies = row.GetProperty("replies").EnumerateObject().ToDictionary(v => v.Name, v => v.Value.GetString(), StringComparer.Ordinal);
            _refused = row.TryGetProperty("refused", out var refused) ? [.. refused.EnumerateArray().Select(x => x.GetString()!)] : [];
        }

        public bool TryGetValue(string key, out string? value)
        {
            if (_replies.TryGetValue(key, out value))
            {
                _asked.Add(key);
                return true;
            }

            value = null;
            return _refused.Contains(key.Split('/') is [_, _, var authority, ..] ? authority : "");
        }

        public string Difference()
        {
            var missed = _replies.Keys.Where(k => !_asked.Contains(k)).ToList();
            return missed.Count == 0 ? "" : $"the installed program also asked for {string.Join(" ", missed)}; the port asked for {string.Join(" ", _asked)}";
        }

        public string? this[string key] => _replies[key];
        public IEnumerable<string> Keys => _replies.Keys;
        public IEnumerable<string?> Values => _replies.Values;
        public int Count => _replies.Count;
        public bool ContainsKey(string key) => _replies.ContainsKey(key);
        public IEnumerator<KeyValuePair<string, string?>> GetEnumerator() => _replies.GetEnumerator();
        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();
    }

    // where two texts first differ (the index and a few characters of each)
    private static string FirstDifference(string actual, string expected)
    {
        int k = 0;
        while (k < actual.Length && k < expected.Length && actual[k] == expected[k])
            k++;
        string Around(string t) => t.Substring(Math.Max(0, k - 90), Math.Min(t.Length, k + 60) - Math.Max(0, k - 90)).Replace("\n", "|");
        return $"{k}: '{Around(actual)}' expected '{Around(expected)}'";
    }

    private static string FilesDifference(IReadOnlyDictionary<string, string> actual, IReadOnlyDictionary<string, string> expected)
    {
        foreach (var (name, text) in expected)
            if (actual.TryGetValue(name, out string? got) && got != text)
                return $": {name} differs at {FirstDifference(got, text)}";
        return "";
    }

    // the groups of rows of the leftovers of WP112l (B09 WP112n): the minimal reading -squick (acdsquick_<family>) and the variable references of the values (acdvar_<family>); the values of items and the functions @(...) of the ACD expressions (acdfun_<family>, B09 WP112r, R15-12t)
    private static readonly string[] Groups = ["acdsquick", "acdvar", "acdfun"];

    // the groups of B09 WP112u (F478 - F480): -help (acdhelp_<family>.u), the prompts (acdprompt_<family>.u) and the attribute values of the ACD files (acdattr_<family>.u); every row holds a synthetic ACD directory (owner decision O-15)
    // B09 WP112w (R15-12n2): acdhelpexpr_<family>.u, -help of synthetic ACD files whose printed attributes hold $(...) / @(...) expressions (a few rows are prompted runs: the documentation line)
    private static readonly string[] Wp112uGroups = ["acdhelp", "acdprompt", "acdattr", "acdreal", "acdhelpexpr"];

    private static bool IsGroupSet(string program) => Groups.Concat(["acdrun"]).Concat(Wp112uGroups).Any(g => program.StartsWith(g + "_", StringComparison.Ordinal));

    // the rows of a group of B09 WP112u over the sets .u of all families: at least 200 and at least five of every program of every family
    [TestCaseSource(nameof(Wp112uGroups))]
    public void Wp112uGroup_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = RowsPerProgram(group, ".u");
        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string family in new[] { "sequenceformats", "featuretools", "repeats", "orf", "motifs", "pairwise", "regexp" })
        {
            foreach (string name in EmbossAnyProgramRunner.ProgramNames(family))
                Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
        }
    }

    // the prompts, remainder (B09 WP112y, R15-12o2): the sets .y of the groups acdprompt (synthetic ACD directories) and acdreal (the installed ACD files), at least 200 rows each and at least five of every program of every family
    [TestCase("acdprompt")]
    [TestCase("acdreal")]
    public void Wp112yGroup_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = RowsPerProgram(group, ".y");
        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string family in new[] { "sequenceformats", "featuretools", "repeats", "orf", "motifs", "pairwise", "regexp" })
        {
            foreach (string name in EmbossAnyProgramRunner.ProgramNames(family))
                Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
        }
    }

    // the groups of B09 WP112y2 (the sets .y2; every row names its program): the data inputs of edited ACD files read by acdSet... (acddata) and through a query (acdquery),
    // unknown, ambiguous and application attributes (acdquals), and runs that name one file for two outputs or for an input and an output (acdfiles)
    [TestCase("acddata")]
    [TestCase("acdquery")]
    [TestCase("acdquals")]
    [TestCase("acdfiles")]
    public void Wp112y2Group_HasAtLeast200Rows(string group)
        => Assert.That(RowsPerProgram(group, ".y2").Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");

    // the groups of B09 WP112z (the sets .z; every row names its program): what a $(...) reference of an edited ACD file gives (acdvalues: R15-12t3), a directory as the value of a data input (acddir: WP112y2 L2)
    // and a program that reads back its own alignment, report, text, feature, log or error output, with FASTA headers that the NCBI parser refuses (acdback: WP112y2 L1)
    [TestCase("acdvalues")]
    [TestCase("acddir")]
    [TestCase("acdback")]
    public void Wp112zGroup_HasAtLeast200Rows(string group)
        => Assert.That(RowsPerProgram(group, ".z").Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");

    // the groups of B09 WP112z2 (the sets .z2; every row names its program): sequence and data inputs named by wildcards, lists and directories (wildin, datain: R15-12u), the files that a run leaves when it stops
    // (outfail), edited ACD files without an item the program reads or with one of another type, a bad attribute value or syntax faults (acdmissing, acdparse: R15-12v), a regexp item (acdregexp: R15-12t4)
    // and a graph output with the name of an input (graphin: R15-12v)
    [TestCase("wildin")]
    [TestCase("datain")]
    [TestCase("outfail")]
    [TestCase("acdregexp")]
    [TestCase("acdmissing")]
    [TestCase("acdparse")]
    [TestCase("graphin")]
    public void Wp112z2Group_HasAtLeast200Rows(string group)
        => Assert.That(RowsPerProgram(group, ".z2").Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");

    // the rows of a group of the families run in this test project; the family emma (ProgressiveAlignment.Tests) is run by EmbossEmma_Oracle_Tests
    [TestCaseSource(nameof(Groups))]
    public void Group_HasAtLeast200Rows(string group)
    {
        int rows = 0;
        foreach (string program in Programs().Where(p => p.StartsWith(group + "_", StringComparison.Ordinal)))
        {
            string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}{Suffix}";
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource)!;
            using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
            while (reader.ReadLine() is not null)
                rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
    }

    // the programs of the 29 that had a library API and no command-line runner before B09 WP112r (R15-12r) and got one in it: their sets are named <group>_<family>.r; the others are the rows R15-12r-* of the plan
    private static readonly string[] CommandLineProgramsOfWp112r =
    [
        "coderet", "descseq", "entret", "equicktandem", "etandem", "extractfeat", "featreport", "maskfeat", "seqret", "seqretsplit", "showfeat", "twofeat", "union",
    ];

    private static readonly string[] AllGroups = ["acdcmd", "acdsquick", "acdvar", "acdfun"];

    // the programs that got a command-line runner in B09 WP112r2 (R15-12r3: the six aligners; R15-12r2: the three pattern programs): their sets are named <group>_<family>.r2, with the ordinary runs of the group acdrun
    private static readonly string[] CommandLineProgramsOfWp112r2 = ["fuzznuc", "fuzzpro", "fuzztran", "matcher", "needle", "needleall", "stretcher", "supermatcher", "water"];

    // the rows of a group over the sets .r2 (B09 WP112r2): at least 200, at least five of every program; the ordinary runs (acdrun, no change of the command line) at least 100 of every program
    [TestCaseSource(nameof(AllGroups))]
    public void Wp112r2Group_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = RowsPerProgram(group, ".r2");
        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string name in CommandLineProgramsOfWp112r2)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
    }

    [Test]
    public void Wp112r2OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram()
    {
        var perProgram = RowsPerProgram("acdrun", ".r2");
        foreach (string name in CommandLineProgramsOfWp112r2)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(100), $"ordinary runs of {name}");
    }

    // the programs that got a command-line runner in B09 WP112r4 (R15-12r4): their sets are named <group>_<family>.r4, with the ordinary runs of the group acdrun
    private static readonly string[] CommandLineProgramsOfWp112r4 = ["diffseq", "distmat", "dotmatcher", "est2genome", "megamerger"];

    // the rows of a group over the sets .r4 (B09 WP112r4): at least 200, at least five of every program; the ordinary runs (acdrun, no change of the command line) at least 100 of every program
    [TestCaseSource(nameof(AllGroups))]
    public void Wp112r4Group_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = RowsPerProgram(group, ".r4");
        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string name in CommandLineProgramsOfWp112r4)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
    }

    [Test]
    public void Wp112r4OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram()
    {
        var perProgram = RowsPerProgram("acdrun", ".r4");
        foreach (string name in CommandLineProgramsOfWp112r4)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(100), $"ordinary runs of {name}");
    }

    // the programs that got a command-line runner in B09 WP113 (R15-12r5): their sets are named <group>_regexp.r5, with the ordinary runs of the group acdrun
    private static readonly string[] CommandLineProgramsOfWp112r5 = ["dreg", "preg"];

    // the rows of a group over the sets .r5 (B09 WP113): at least 200, at least five of every program; the ordinary runs (acdrun, no change of the command line) at least 100 of every program
    [TestCaseSource(nameof(AllGroups))]
    public void Wp112r5Group_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = RowsPerProgram(group, ".r5");
        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string name in CommandLineProgramsOfWp112r5)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
    }

    [Test]
    public void Wp112r5OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram()
    {
        var perProgram = RowsPerProgram("acdrun", ".r5");
        foreach (string name in CommandLineProgramsOfWp112r5)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(100), $"ordinary runs of {name}");
    }

    // at least 300 regular expressions through preg and dreg (R15-13): the distinct patterns of the command lines (and of the pattern files) of the ordinary runs
    [Test]
    public void Wp112r5OrdinaryRuns_UseAtLeast300RegularExpressions()
    {
        var patterns = new HashSet<string>(StringComparer.Ordinal);
        foreach (string program in Programs().Where(p => p.StartsWith("acdrun_", StringComparison.Ordinal) && p.EndsWith(".r5", StringComparison.Ordinal)))
        {
            string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}{Suffix}";
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource)!;
            using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
            string? line;
            while ((line = reader.ReadLine()) is not null)
            {
                var j = JsonDocument.Parse(line).RootElement;
                var args = j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList();
                int at = args.IndexOf("-pattern");
                if (at < 0 || at + 1 >= args.Count)
                    continue;
                string spec = args[at + 1];
                if (spec.StartsWith('@') && j.GetProperty("files").TryGetProperty(spec[1..], out var file))
                    foreach (string l in file.GetString()!.Split('\n').Where(l => l.Length > 0 && !l.StartsWith('>')))
                        patterns.Add(l);
                else
                    patterns.Add(spec);
            }
        }

        Assert.That(patterns.Count, Is.GreaterThanOrEqualTo(300), "distinct regular expressions of the ordinary runs of preg and dreg");
    }

    private static Dictionary<string, int> RowsPerProgram(string group, string suffix)
    {
        var perProgram = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string program in Programs().Where(p => p.StartsWith(group + "_", StringComparison.Ordinal) && p.EndsWith(suffix, StringComparison.Ordinal)))
        {
            string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}{Suffix}";
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource)!;
            using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
            while (reader.ReadLine() is { } line)
            {
                string name = JsonDocument.Parse(line).RootElement.GetProperty("prog").GetString()!;
                perProgram[name] = perProgram.GetValueOrDefault(name) + 1;
            }
        }

        return perProgram;
    }

    // the rows of a group over the families of the 29 programs: at least 200 (B09 WP112r, R15-12r) and at least five of every program
    [TestCaseSource(nameof(AllGroups))]
    public void Wp112rGroup_HasAtLeast200RowsAndFiveOfEveryProgram(string group)
    {
        var perProgram = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string program in Programs().Where(p => p.StartsWith(group + "_", StringComparison.Ordinal) && p.EndsWith(".r", StringComparison.Ordinal)))
        {
            string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}{Suffix}";
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource)!;
            using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
            while (reader.ReadLine() is { } line)
            {
                string name = JsonDocument.Parse(line).RootElement.GetProperty("prog").GetString()!;
                perProgram[name] = perProgram.GetValueOrDefault(name) + 1;
            }
        }

        Assert.That(perProgram.Values.Sum(), Is.GreaterThanOrEqualTo(200), $"the rows of the group {group}");
        foreach (string name in CommandLineProgramsOfWp112r)
            Assert.That(perProgram.GetValueOrDefault(name), Is.GreaterThanOrEqualTo(5), $"rows of {name} in the group {group}");
    }

    // B09 WP112c (F482 - F486, R15-12c): the plplot output devices of the graph programs (-graph / -xygraph / -plot), the sets <program>.plot: every row names one device; the canonical device of a spelling (the aliases of the table graphType of ajgraph.c)
    private static readonly Dictionary<string, string> PlotDevices = new(StringComparer.OrdinalIgnoreCase)
    {
        ["ps"] = "ps", ["postscript"] = "ps", ["cps"] = "cps", ["colourps"] = "cps", ["hpgl"] = "hpgl", ["hp7470"] = "hp7470", ["hp7580"] = "hp7580", ["meta"] = "meta", ["x11"] = "x11", ["xwindows"] = "x11",
        ["tek"] = "tek", ["tek4107t"] = "tek", ["tekt"] = "tekt", ["tektronics"] = "tekt", ["xterm"] = "xterm", ["png"] = "png", ["gif"] = "gif", ["pdf"] = "pdf", ["svg"] = "svg",
    };

    private static readonly string[] PlotPrograms = ["tcode", "plotorf", "prettyplot", "dottup", "dotpath", "polydot", "dotmatcher", "plotcon"];

    // the families of the programs of the sets .plot (the assemblies of the programs)
    private static readonly Dictionary<string, string[]> PlotFamilies = new()
    {
        ["repeats"] = ["dottup", "dotpath", "polydot"], ["orf"] = ["tcode", "plotorf"], ["pairwise"] = ["prettyplot", "dotmatcher", "plotcon"],
    };

    // the rows of the sets .plot per canonical device: [program][device] = number of rows
    private static Dictionary<string, Dictionary<string, int>> PlotRowsPerDevice()
    {
        var result = new Dictionary<string, Dictionary<string, int>>(StringComparer.Ordinal);
        foreach (string program in PlotPrograms)
        {
            var perDevice = new Dictionary<string, int>(StringComparer.Ordinal);
            string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}.plot{Suffix}";
            using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
            using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
            while (reader.ReadLine() is { } line)
            {
                var args = JsonDocument.Parse(line).RootElement.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList();
                int at = args.FindIndex(a => a == "-graph" || a == "-xygraph");
                if (at >= 0 && at + 1 < args.Count && PlotDevices.TryGetValue(args[at + 1], out string? device))
                    perDevice[device] = perDevice.GetValueOrDefault(device) + 1;
            }

            result[program] = perDevice;
        }

        return result;
    }

    // every program of the plot sets has at least five rows of every device the installed library lists, and every family at least 200 rows
    [Test]
    public void PlotSets_HaveFiveRowsOfEveryDeviceAndTwoHundredPerFamily()
    {
        var rows = PlotRowsPerDevice();
        foreach (string program in PlotPrograms)
        {
            foreach (string device in PlotDevices.Values.Distinct())
                Assert.That(rows[program].GetValueOrDefault(device), Is.GreaterThanOrEqualTo(5), $"rows of {program} with the device {device}");
        }

        foreach (var (family, members) in PlotFamilies)
            Assert.That(members.Sum(m => rows[m].Values.Sum()), Is.GreaterThanOrEqualTo(200), $"the rows of the family {family}");
    }

    // the Hershey font files of the installed plplot library (owner decision O-16: they are third-party data and are not part of the repository); the rows of the plot sets draw text with them
    private const string InstalledFontDirectory = "/usr/share/EMBOSS";

    private static void AddInstalledFontFiles(Dictionary<string, string> files)
    {
        foreach (string name in new[] { "plxtnd5.fnt", "plstnd5.fnt" })
        {
            string path = Path.Combine(InstalledFontDirectory, name);
            if (!File.Exists(path))
                Assert.Ignore($"The installation of the reference programs ({InstalledFontDirectory}) is not on this machine: the Hershey font files of the plplot library are third-party data that is not part of the repository (owner decision O-16), the rows of this set need them.");
            files[name] = System.Text.Encoding.Latin1.GetString(File.ReadAllBytes(path));
        }
    }

    // the family of a set name: acdcmd_<family> or acdcmd_<family>.r
    private static string FamilyOf(string program) => program[(program.IndexOf('_', StringComparison.Ordinal) + 1)..].Split('.')[0];

    [TestCaseSource(nameof(Programs))]
    public void Program_EqualsTheInstalledProgram_AllRows(string program)
    {
        string resource = $"Seqeron.Genomics.Tests.TestData.Alignment.{Prefix}{program}{Suffix}";
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        bool group = IsGroupSet(program);
        bool wp112r = program.EndsWith(".r", StringComparison.Ordinal);
        bool wp112r2 = program.EndsWith(".r2", StringComparison.Ordinal);
        bool wp112r4 = program.EndsWith(".r4", StringComparison.Ordinal);
        bool wp112r5 = program.EndsWith(".r5", StringComparison.Ordinal);
        // the sets .u (B09 WP112u) and .y (B09 WP112y) hold few rows of every program of a family
        bool wp112u = program.EndsWith(".u", StringComparison.Ordinal) || program.EndsWith(".y", StringComparison.Ordinal);
        bool wp112y2 = program.EndsWith(".y2", StringComparison.Ordinal) || program.EndsWith(".z", StringComparison.Ordinal) || program.EndsWith(".z2", StringComparison.Ordinal);       // B09 WP112y2 / WP112z / WP112z2: the rows name their programs
        // the sets of B09 WP113e: databases read from a server or through an OBDA index, the lists of files of an indexed database and server:database queries; the rows name their programs.
        // B09 WP113f: the same for GCG and BLAST databases (.gcg, .dbxgcg, .blast) for inputs that are addresses (.uri), for biomart databases (.mart), DAS databases (.das), SQL databases (.sql), feature databases (.featdb) and Ensembl databases (.ensembl)
        bool servers = program.EndsWith(".servers", StringComparison.Ordinal) || program.EndsWith(".dataservers", StringComparison.Ordinal) || program.EndsWith(".obda", StringComparison.Ordinal) || program.EndsWith(".lists", StringComparison.Ordinal) || program.EndsWith(".svr", StringComparison.Ordinal)
            || program.EndsWith(".gcg", StringComparison.Ordinal) || program.EndsWith(".dbxgcg", StringComparison.Ordinal) || program.EndsWith(".blast", StringComparison.Ordinal) || program.EndsWith(".uri", StringComparison.Ordinal) || program.EndsWith(".mart", StringComparison.Ordinal) || program.EndsWith(".das", StringComparison.Ordinal) || program.EndsWith(".sql", StringComparison.Ordinal) || program.EndsWith(".featdb", StringComparison.Ordinal) || program.EndsWith(".ensembl", StringComparison.Ordinal);
        bool plot = program.Contains(".plot", StringComparison.Ordinal) || program.StartsWith("graphin_", StringComparison.Ordinal);       // the sets whose rows draw graphs
        bool acdcmd = program.StartsWith("acdcmd_", StringComparison.Ordinal) || group;
        var failures = new List<string>();
        int rows = 0, nonEmpty = 0, died = 0, refused = 0;
        var programs = new Dictionary<string, int>(StringComparer.Ordinal);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var j = JsonDocument.Parse(line).RootElement;
            rows++;
            var args = j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList();
            var files = new Dictionary<string, string>();
            foreach (var p in j.GetProperty("files").EnumerateObject())
                files[p.Name] = p.Value.GetString()!;
            if (plot)
                AddInstalledFontFiles(files);
            bool real = j.TryGetProperty("real", out var realFlag) && realFlag.ValueKind == JsonValueKind.True;
            if (real)
                EmbossInstalledAcd.AddFiles(files, program.StartsWith("acdreal_", StringComparison.Ordinal) ? j.GetProperty("prog").GetString()! : program.Split('.')[0]);
            int rc = j.GetProperty("rc").GetInt32();
            bool refusal = j.GetProperty("hang").GetBoolean() || rc < 0;
            string id = $"row {j.GetProperty("id")} [{string.Join(' ', args)}]";
            // the clock of the recorded run: the date the writers print ('epoch', UTC) and, for the random programs, the microseconds of gettimeofday ('usec') or the variable timetoday
            // the replies of the server of the recorded run, by the address asked for; the addresses whose connection is refused; the hosts that do not resolve
            var server = j.TryGetProperty("replies", out _) ? new RecordedServer(j) : null;
            var clock = new EmbossRunEnvironment(
                j.TryGetProperty("epoch", out var epoch) ? DateTimeOffset.FromUnixTimeSeconds(epoch.GetInt64()).UtcDateTime : null,
                j.TryGetProperty("usec", out var usec) && usec.ValueKind == JsonValueKind.Number ? usec.GetInt32() : null,
                j.TryGetProperty("timetoday", out var timetoday) && timetoday.ValueKind == JsonValueKind.String ? timetoday.GetString() : null)
            {
                // the run had its data directory WORK/edata/ (EMBOSS_DATA; the PROSITE programs: scripts/alignment/emboss_prog_oracle_lib.py, run(edata=True))
                DataDirectory = j.TryGetProperty("edata", out var edata) && edata.ValueKind == JsonValueKind.True ? "edata/" : null,
                // the sets of B09 WP112u run the program without -auto in front (the arguments are the whole command line) and may give it a standard input
                AutoByDefault = !(j.TryGetProperty("auto", out var auto) && auto.ValueKind == JsonValueKind.False),
                Stdin = j.TryGetProperty("stdin", out var stdin) && stdin.ValueKind == JsonValueKind.String ? stdin.GetString() : null,
                // programs that the PATH of the recorded run does not have (the attribute external: of an edited ACD file)
                MissingPrograms = j.TryGetProperty("missing", out var missing) ? [.. missing.EnumerateArray().Select(x => x.GetString()!)] : null,
                // the x11 device opens a window of the display of the run (B09 WP112c: the rows with a display ran on a virtual X display)
                Display = j.TryGetProperty("display", out var display) && display.ValueKind == JsonValueKind.True ? ":99" : null,
                // the environment variables of the run that the function @(value:name) of an ACD file reads (B09 WP112z)
                Variables = j.TryGetProperty("env", out var env) ? env.EnumerateObject().ToDictionary(v => v.Name, v => v.Value.GetString()!, StringComparer.Ordinal) : null,
                // the files the generator put into the installation directory of the run (B09 WP113c: server cache files of its own; scripts/alignment/generate_emboss_prog_wp113c_oracle.py)
                InstallationFiles = j.TryGetProperty("install", out var install) ? install.EnumerateObject().ToDictionary(v => v.Name, v => v.Value.GetString()!, StringComparer.Ordinal) : null,
                ServerReplies = server,
                UnknownHosts = j.TryGetProperty("unknown_hosts", out var unknown) ? unknown.EnumerateObject().ToDictionary(v => v.Name, v => v.Value.GetString()!, StringComparer.Ordinal) : null,
                // the directory of EMBOSSRC (a subdirectory of the work directory) and EMBOSS_RCHOME
                RcDirectory = j.TryGetProperty("rc_dir", out var rcDir) ? rcDir.GetString() : null,
                RcHome = j.TryGetProperty("rchome_env", out var rcHome) ? rcHome.GetString() : null,
            };
            try
            {
                // the sets acdcmd_<family> (B09 WP112l, F458) hold the command-line errors of several programs: the program is named by the row
                string name = acdcmd || wp112y2 || servers ? j.GetProperty("prog").GetString()! : program.Split('.')[0];
                programs[name] = programs.GetValueOrDefault(name) + 1;
                var r = EmbossAnyProgramRunner.Run(name, args, files, clock);
                if (refusal)
                {
                    failures.Add($"{id}: the reference dies by a signal or never ends (status {rc}), the port returned");
                    continue;
                }

                var expectedFiles = new SortedDictionary<string, string>(StringComparer.Ordinal);
                foreach (var p in j.GetProperty("outfiles").EnumerateObject())
                    expectedFiles[p.Name] = p.Value.GetString()!;
                // the recorded files are those the run changed: an output that names an input and writes the text the input held is none of them (B09 WP112y2, the sets .y2)
                if (wp112y2)
                    foreach (var same in r.Files.Where(f => !expectedFiles.ContainsKey(f.Key) && files.TryGetValue(f.Key, out var held) && held == f.Value).Select(f => f.Key).ToList())
                        expectedFiles[same] = files[same];
                string why = "";
                if (r.ExitCode != rc)
                    why = $"exit status {r.ExitCode} expected {rc}" + (r.ExitCode != 0 ? $" (error stream: {r.Stderr.Replace('\n', '|')})" : "");
                else if (r.Stdout != j.GetProperty("out").GetString())
                    why = "standard output differs at " + FirstDifference(r.Stdout, j.GetProperty("out").GetString()!);
                else if (!real && r.Stderr != j.GetProperty("err").GetString())
                    why = $"error stream '{r.Stderr.Replace("\n", "|")}' expected '{j.GetProperty("err").GetString()!.Replace("\n", "|")}'";
                else if (!expectedFiles.SequenceEqual(new SortedDictionary<string, string>(r.Files.ToDictionary(k => k.Key, k => k.Value), StringComparer.Ordinal)))
                    why = $"files {string.Join(",", r.Files.Keys)} expected {string.Join(",", expectedFiles.Keys)} (or their text differs{FilesDifference(r.Files, expectedFiles)})";
                if (why.Length == 0 && real)
                    why = EmbossInstalledAcd.StreamDifference(r.Stderr, j);
                if (why.Length == 0 && server is not null)
                    why = server.Difference();
                if (why.Length > 0)
                    failures.Add($"{id}: {why}");
                else
                {
                    if (r.Stdout.Length > 0 || r.Files.Count > 0 || ((acdcmd || wp112y2) && r.Stderr.Length > 0))
                        nonEmpty++;
                    if (rc != 0)
                        died++;
                }
            }
            catch (InvalidOperationException) when (refusal)
            {
                refused++;
            }
            catch (Exception e)
            {
                failures.Add($"{id}: {e.GetType().Name}: {e.Message}{(e is InvalidOperationException ? "" : e.StackTrace?.Split('\n')[0])}");
            }
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows}:\n" + string.Join("\n", failures.Take(40)));
        // the sets of a group (B09 WP112n, F460 / F461) hold few rows per family: the group as a whole has at least 200 (Group_HasAtLeast200Rows)
        if (!wp112y2)                                                           // the groups of the sets .y2 and .z are counted by Wp112y2Group_HasAtLeast200Rows and Wp112zGroup_HasAtLeast200Rows
            Assert.That(rows, Is.GreaterThanOrEqualTo(wp112r || wp112r2 || wp112r4 || wp112r5 || wp112u ? 5 * programs.Count : plot ? 100 : group ? 30 : program.Contains('.') ? 300 : 200), "at least 200 runs of every program (300 for a further set such as the input formats of wordmatch)");
        Assert.That(nonEmpty, Is.GreaterThan(rows / 4), "runs that wrote output");
        if (acdcmd)
        {
            if (!group && !wp112r && !wp112r2 && !wp112r4 && !wp112r5 && !wp112u)
                Assert.That(died, Is.GreaterThan(rows / 2), "runs that stop at the command line");
            // every ported program of the family has at least three rows (the runners of the assemblies: EmbossProgramRunner.Programs)
            // the sets of B09 WP112r (.r) hold the 29 programs that got a runner then, those of WP112r2 (.r2) and WP112r4 (.r4) the programs that got one then; the earlier sets the programs that had one
            var expected = EmbossAnyProgramRunner.ProgramNames(FamilyOf(program)).Where(n => wp112u || (CommandLineProgramsOfWp112r.Contains(n) == wp112r && CommandLineProgramsOfWp112r2.Contains(n) == wp112r2 && CommandLineProgramsOfWp112r4.Contains(n) == wp112r4));
            Assert.That(programs.Keys.OrderBy(n => n, StringComparer.Ordinal), Is.EqualTo(expected.OrderBy(n => n, StringComparer.Ordinal)), "the programs of the family");
            Assert.That(programs.Values.Min(), Is.GreaterThanOrEqualTo(wp112r || wp112r2 || wp112r4 || wp112r5 || wp112u ? 5 : 3), "at least three rows of every program: " + string.Join(", ", programs.Where(p => p.Value < 3).Select(p => p.Key)));
        }

        _ = refused;
    }
}
