// SPDX-License-Identifier: GPL-3.0-or-later
// Tests of the port of EMBOSS 6.6.0 (emma; the GNU General Public License, version 2 or later) on the port of ClustalW 2.1 (LGPL-3.0-or-later).
// Part of Seqeron.Genomics.Emboss.ProgressiveAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.IO.Compression;
using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP110 (F417, R15-9b): the EMBOSS 6.6.0 program <c>emma</c> (the wrapper that writes the sequences to a temporary file named by the process id, runs <c>clustalw</c>, reads its MSF file back and copies its dendrogram) run from its command line
/// (<see cref="EmbossProgressiveAlignmentProgramRunner"/>) equals the installed program byte for byte: the standard output (which holds the whole transcript of clustalw), the error stream, the exit status and every file left in the work directory, with the clock
/// and the process id of the recorded run (<see cref="EmbossRunEnvironment"/>: FAKE_EPOCH / FAKE_PID of scripts/alignment/faketime.c), on the rows of TestData/Alignment/emboss_prog_emma_oracle.jsonl.gz
/// (scripts/alignment/generate_emboss_prog_wp110_oracle.py: every row is one run of <c>emma -auto ARGS</c>, done twice and byte-compared; <c>without</c> = clustalw: the run had a PATH without clustalw). A row on which the reference program dies by a signal or
/// never ends must be refused by the port (<see cref="InvalidOperationException"/>: the result is not defined).
/// </summary>
[TestFixture]
public class EmbossEmma_Oracle_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma_oracle.jsonl.gz";
    private const string EnvResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma_clustalw_env_oracle.jsonl.gz";
    private const string OutseqResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma.outseq_oracle.jsonl.gz";
    private const string AcdResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdcmd_emma_oracle.jsonl.gz";
    private const string SquickResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdsquick_emma_oracle.jsonl.gz";
    private const string VarResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdvar_emma_oracle.jsonl.gz";
    private const string HelpExpressionResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdhelpexpr_emma_oracle.jsonl.gz";
    private const string HelpResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdhelp_emma_oracle.jsonl.gz";
    private const string PromptResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdprompt_emma_oracle.jsonl.gz";
    private const string AttrResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdattr_emma_oracle.jsonl.gz";
    private const string RealResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_acdreal_emma_oracle.jsonl.gz";
    private const string OutnameResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma.outname_oracle.jsonl.gz";
    private const string RcResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma_clustalw_rc_oracle.jsonl.gz";
    private const string WrittenInputResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma.z2_oracle.jsonl.gz";
    private const string AcdItemsResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma.z2acd_oracle.jsonl.gz";
    private const string RegexpItemResource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma.z2regexp_oracle.jsonl.gz";

    private sealed record Row(JsonElement Json, int Id, List<string> Args, Dictionary<string, string> Files, int Rc, bool Refusal, EmbossRunEnvironment Environment);

    private static IEnumerable<Row> Rows(string resource = Resource)
    {
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var j = JsonDocument.Parse(line).RootElement;
            var files = new Dictionary<string, string>();
            foreach (var p in j.GetProperty("files").EnumerateObject())
                files[p.Name] = p.Value.GetString()!;
            int rc = j.GetProperty("rc").GetInt32();
            bool real = j.TryGetProperty("real", out var realFlag) && realFlag.ValueKind == JsonValueKind.True;
            if (real)
                EmbossInstalledAcd.AddFiles(files, "emma");
            var env = new EmbossRunEnvironment(DateTimeOffset.FromUnixTimeSeconds(j.GetProperty("epoch").GetInt64()).UtcDateTime)
            {
                ProcessId = j.TryGetProperty("pid", out var pid) ? pid.GetInt32() : null,
                MissingPrograms = j.TryGetProperty("without", out var without) && without.ValueKind == JsonValueKind.String ? [without.GetString()!] : null,
                ProgramCommands = j.TryGetProperty("emboss_clustalw", out var command) ? new Dictionary<string, string> { ["clustalw"] = command.GetString()! } : null,
                ExecutablePrograms = j.TryGetProperty("executable", out var executable) ? executable.EnumerateArray().Select(x => x.GetString()!).ToList() : null,
                RcDirectory = j.TryGetProperty("rc_dir", out var rcDir) ? rcDir.GetString() : null,
                RcHome = j.TryGetProperty("rchome_env", out var rcHome) ? rcHome.GetString() : null,
                // a row whose arguments are the whole command line (no -auto in front)
                AutoByDefault = !(j.TryGetProperty("auto", out var auto) && auto.ValueKind == JsonValueKind.False),
                Stdin = j.TryGetProperty("stdin", out var stdin) && stdin.ValueKind == JsonValueKind.String ? stdin.GetString() : null,
            };
            yield return new Row(j, j.GetProperty("id").GetInt32(), j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList(), files, rc, j.GetProperty("hang").GetBoolean() || rc < 0, env);
        }
    }

    private static string FirstDifference(IReadOnlyDictionary<string, string> actual, IReadOnlyDictionary<string, string> expected)
    {
        foreach (var (name, text) in expected)
        {
            if (!actual.TryGetValue(name, out string? got))
                return $"'{name}' is missing";
            if (got == text)
                continue;
            int i = 0;
            while (i < got.Length && i < text.Length && got[i] == text[i])
                i++;
            return $"'{name}' differs at {i}: got '{got[Math.Max(0, i - 20)..Math.Min(got.Length, i + 40)].Replace("\n", "|")}' expected '{text[Math.Max(0, i - 20)..Math.Min(text.Length, i + 40)].Replace("\n", "|")}'";
        }

        return "an extra file";
    }

    [Test]
    public void Emma_EqualsTheInstalledProgram_AllRows()
    {
        var (rows, aligned, died, withoutClustalw) = Compare(Resource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(aligned, Is.GreaterThan(rows / 2), "runs that aligned");
        Assert.That(died, Is.GreaterThan(5), "runs the program refuses (bad values, one sequence, no clustalw)");
        Assert.That(withoutClustalw, Is.GreaterThan(0), "runs without clustalw in the PATH");
    }

    /// <summary>
    /// B09 WP110b (F423): the variable <c>EMBOSS_CLUSTALW</c> names the command <c>emma</c> runs instead of <c>clustalw</c> (ajNamGetValueS in <c>ajSysFileWhich</c>, called by <c>acdSetAppl</c> for the <c>external:</c> program):
    /// a second name of the program in the PATH, its absolute path, its own name, or a name that does not exist (the program dies although <c>clustalw</c> is in the PATH); with and without <c>clustalw</c> in the PATH. The rows of
    /// TestData/Alignment/emboss_prog_emma_clustalw_env_oracle.jsonl.gz (EMMA_CLUSTALW_ENV=1 scripts/alignment/generate_emboss_prog_wp110_oracle.py), each run twice by the installed program, are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_WithTheVariableEmbossClustalw_EqualsTheInstalledProgram()
    {
        var (rows, aligned, died, withoutClustalw) = Compare(EnvResource);
        var all = Rows(EnvResource).ToList();
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(all.Count(r => r.Environment.ProgramCommands is not null), Is.EqualTo(rows), "every row sets EMBOSS_CLUSTALW");
        Assert.That(all.Count(r => r.Environment.ExecutablePrograms is { Count: > 0 } && r.Rc == 0), Is.GreaterThan(30), "runs that use a second name or the path of clustalw");
        Assert.That(all.Count(r => r.Environment.ExecutablePrograms is { Count: 0 } && r.Rc == 1 && r.Json.GetProperty("err").GetString()!.Contains("defined as EMBOSS_CLUSTALW")), Is.GreaterThan(30), "runs on a command that does not exist");
        Assert.That(withoutClustalw, Is.GreaterThan(10), "runs without clustalw in the PATH");
        Assert.That(aligned, Is.GreaterThan(30));
        Assert.That(died, Is.GreaterThan(30));
    }

    /// <summary>
    /// B09 WP110d (F434): the command of <c>clustalw</c> given by the configuration files the library reads (<c>ajNamInit</c>): <c>SET emboss_clustalw cwalt</c> (also <c>ENV</c> / <c>SETENV</c>, the variable without the prefix, quotes, <c>$name</c> values, comments,
    /// <c>IF</c> / <c>IFDEF</c> blocks, wrong definitions that stop the program with <c>Died: Error(s) in configuration files</c>) in <c>$HOME/.embossrc</c> (the work directory), in <c>$EMBOSSRC/.embossrc</c> or in both, with <c>EMBOSS_RCHOME</c> switching the home
    /// file off and with the environment variable <c>EMBOSS_CLUSTALW</c> set as well (it wins). Rows of TestData/Alignment/emboss_prog_emma_clustalw_rc_oracle.jsonl.gz (EMMA_CLUSTALW_RC=1 scripts/alignment/generate_emboss_prog_wp110_oracle.py), every run
    /// twice with valgrind, reproduced byte for byte (the work directory is <c>&lt;WORK&gt;</c> in the messages).
    /// </summary>
    [Test]
    public void Emma_WithTheCommandInTheConfigurationFiles_EqualsTheInstalledProgram()
    {
        var (rows, aligned, died, withoutClustalw) = Compare(RcResource);
        var all = Rows(RcResource).ToList();
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "at least 100 real runs");
        Assert.That(all.Count(r => r.Files.ContainsKey(".embossrc") || r.Files.ContainsKey("rcdir/.embossrc")), Is.EqualTo(rows), "every row has a configuration file");
        Assert.That(all.Count(r => r.Environment.RcDirectory is not null), Is.GreaterThan(20), "runs with EMBOSSRC");
        Assert.That(all.Count(r => r.Environment.RcHome is not null), Is.GreaterThan(10), "runs with EMBOSS_RCHOME");
        Assert.That(all.Count(r => r.Environment.ExecutablePrograms is { Count: > 0 } && r.Rc == 0), Is.GreaterThan(20), "runs that use the command of the file");
        Assert.That(all.Count(r => r.Json.GetProperty("err").GetString()!.Contains("Error(s) in configuration files")), Is.GreaterThan(3), "runs the configuration files stop");
        Assert.That(all.Count(r => r.Json.GetProperty("err").GetString()!.Contains("defined as EMBOSS_CLUSTALW")), Is.GreaterThan(20), "runs on a command that does not exist");
        Assert.That(withoutClustalw, Is.GreaterThan(5), "runs without clustalw in the PATH");
        Assert.That(aligned, Is.GreaterThan(20));
        Assert.That(died, Is.GreaterThan(20));
    }

    /// <summary>
    /// B09 WP112l (F458, R15-12l): the errors of the command line that the ACD library reports before the program starts (unknown and ambiguous qualifiers with the warnings of the abbreviations, a missing value, the <c>no</c> prefix with a value or on a
    /// qualifier that has none, too many parameters, bad values of the types, <c>-version</c>, the flags <c>-nowarning -noerror -nodie</c>, <c>-stdout</c> and <c>-filter</c>): the rows of TestData/Alignment/emboss_prog_acdcmd_emma_oracle.jsonl.gz
    /// (scripts/alignment/generate_emboss_prog_wp112l_oracle.py acdcmd_emma, every run twice and byte-compared) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_CommandLineErrors_EqualTheInstalledProgram()
    {
        var (rows, aligned, died, _) = Compare(AcdResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(died, Is.GreaterThan(rows / 3), "runs that stop at the command line");
        Assert.That(aligned, Is.GreaterThan(20), "runs that align");
    }

    /// <summary>
    /// B09 WP112n (F460, R15-12p): <c>-squick</c> (the minimal reading of the input, <c>seqin->Minimal</c>: spelled <c>-squick</c>, <c>-sq</c>, <c>-squick2</c> ...) on the Swiss-Prot, EMBL, GenBank and FASTA inputs of <c>emma</c>:
    /// the rows of TestData/Alignment/emboss_prog_acdsquick_emma_oracle.jsonl.gz (scripts/alignment/generate_emboss_prog_wp112n_oracle.py acdsquick_emma, every run twice and byte-compared) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_MinimalReading_EqualsTheInstalledProgram()
    {
        var (rows, aligned, _, _) = Compare(SquickResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(30), "the rows of the family (the group has at least 200 over all families: EmbossPrograms_Oracle_Tests.Group_HasAtLeast200Rows)");
        Assert.That(aligned, Is.GreaterThan(rows / 2), "runs that align");
    }

    /// <summary>
    /// B09 WP112n (F461, R15-12q): the variable references <c>$(name)</c> in the values of the command line (the library resolves them when it processes the item: an unknown name, an item that is not yet defined,
    /// an ambiguous abbreviation with its warning): the rows of TestData/Alignment/emboss_prog_acdvar_emma_oracle.jsonl.gz (scripts/alignment/generate_emboss_prog_wp112n_oracle.py acdvar_emma) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_VariableReferences_EqualTheInstalledProgram()
    {
        var (rows, _, died, _) = Compare(VarResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(30), "the rows of the family (the group has at least 200 over all families: EmbossPrograms_Oracle_Tests.Group_HasAtLeast200Rows)");
        Assert.That(died, Is.GreaterThan(rows / 2), "runs that stop at the variable");
    }

    /// <summary>
    /// B09 WP112m (F459): the sequence output of <c>emma</c> (<c>-outseq</c>: file names with a directory, <c>-osdirectory</c> that does not exist (error 2), a file in the way (error 20), a directory (error 21), <c>stdout</c> / <c>stderr</c> / <c>/dev/*</c>, <c>-osformat</c>,
    /// <c>-osextension</c>, <c>-osname</c>, <c>-ossingle</c>): every row is a real run of the installed program (clustalw 2.1 behind it), stdout / stderr / status / written files equal.
    /// </summary>
    [Test]
    public void Emma_OutseqNames_EqualTheInstalledProgram()
    {
        var (rows, _, _, _) = Compare(OutseqResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(300), "at least 300 real runs");
    }

    /// <summary>
    /// B09 WP112w (R15-12n2): <c>-help</c> of synthetic ACD files of <c>emma</c> whose printed attributes hold <c>$(...)</c> / <c>@(...)</c> expressions: the rows of
    /// TestData/Alignment/emboss_prog_acdhelpexpr_emma_oracle.jsonl.gz (scripts/alignment/generate_emboss_prog_wp112w_oracle.py emma) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_HelpOfExpressions_EqualsTheInstalledProgram()
    {
        var (rows, _, died, _) = Compare(HelpExpressionResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(5), "the rows of the family (the group has at least 200 over all families: EmbossPrograms_Oracle_Tests)");
        Assert.That(died, Is.GreaterThan(0), "runs that a reference stops");
    }

    /// <summary>
    /// B09 WP112x (R15-12n3): <c>-help</c> of synthetic ACD files of <c>emma</c> (owner decision O-15), also behind values of its many optional items, without <c>clustalw</c>, with <c>EMBOSS_CLUSTALW</c> and with configuration files: the rows
    /// of TestData/Alignment/emboss_prog_acdhelp_emma_oracle.jsonl.gz (scripts/alignment/generate_emboss_prog_wp112x_oracle.py acdhelp) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_Help_EqualsTheInstalledProgram()
    {
        var (rows, aligned, died, withoutClustalw) = Compare(HelpResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "real runs");
        Assert.That(aligned, Is.GreaterThan(rows / 2), "runs that print the help");
        Assert.That(withoutClustalw, Is.GreaterThan(0), "-help does not need clustalw");
        Assert.That(died, Is.GreaterThan(0), "runs that the configuration files stop");
    }

    /// <summary>
    /// B09 WP112x (R15-12n3): the runs of <c>emma</c> without <c>-auto</c> (the documentation line, the check of <c>clustalw</c>, the prompts of its items in the order of the ACD file up to the end of the standard input, or a complete run):
    /// the rows of TestData/Alignment/emboss_prog_acdprompt_emma_oracle.jsonl.gz (generate_emboss_prog_wp112x_oracle.py acdprompt) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_Prompts_EqualTheInstalledProgram()
    {
        var (rows, aligned, died, withoutClustalw) = Compare(PromptResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(aligned, Is.GreaterThan(10), "complete runs");
        Assert.That(died, Is.GreaterThan(rows / 2), "runs that end at a prompt");
        Assert.That(withoutClustalw, Is.GreaterThan(0), "runs without clustalw in the PATH");
    }

    /// <summary>
    /// B09 WP112x (R15-12n3): the references of the ACD file (<c>$(item)</c>, <c>$(item.attribute)</c>, the <c>variable:</c> items of <c>emma</c>, <c>acdprotein</c>) in the message or default of a prompted item: the rows of
    /// TestData/Alignment/emboss_prog_acdattr_emma_oracle.jsonl.gz (generate_emboss_prog_wp112x_oracle.py acdattr) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_AttributeValues_EqualTheInstalledProgram()
    {
        var (rows, _, died, _) = Compare(AttrResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(died, Is.GreaterThan(rows / 2), "runs that end at a prompt or at a reference");
    }

    /// <summary>
    /// B09 WP112x (R15-12n3, owner decision O-15): <c>-help</c> and the prompts with the INSTALLED ACD file of <c>emma</c>: the rows of TestData/Alignment/emboss_prog_acdreal_emma_oracle.jsonl.gz hold the hash and the length of the error
    /// stream (not its text); skipped when the installation of the reference program is not on the machine.
    /// </summary>
    [Test]
    public void Emma_WithTheInstalledAcdFile_EqualsTheInstalledProgram()
    {
        var (rows, aligned, died, _) = Compare(RealResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(100), "real runs");
        Assert.That(aligned, Is.GreaterThan(10), "-help and complete runs");
        Assert.That(died, Is.GreaterThan(rows / 2), "runs that end at a prompt");
    }

    /// <summary>
    /// B09 WP112x (R15-12n3, F569 / F570 for <c>emma</c>): the names of the files of <c>-outseq</c> and <c>-dendoutfile</c>: complete runs under <c>-auto</c> without them, and runs that end at a prompt behind them (the files the library opened):
    /// the rows of TestData/Alignment/emboss_prog_emma.outname_oracle.jsonl.gz (generate_emboss_prog_wp112x_oracle.py outname) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_DefaultOutputNames_EqualTheInstalledProgram()
    {
        var (rows, aligned, died, _) = Compare(OutnameResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(aligned, Is.GreaterThan(30), "complete runs");
        Assert.That(died, Is.GreaterThan(rows / 3), "runs that end at a prompt");
    }

    /// <summary>
    /// B09 WP112z2 (R15-12u): the sequences of <c>emma</c> named by a wildcard, "./", a subdirectory, a directory, a list file, a format prefix, an entry name or a range: the rows of
    /// TestData/Alignment/emboss_prog_emma.z2_oracle.jsonl.gz (generate_emboss_prog_wp112z2_oracle.py emma) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_InputsAsTheyAreWritten_EqualTheInstalledProgram()
    {
        var (rows, aligned, died, _) = Compare(WrittenInputResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(aligned, Is.GreaterThan(rows / 2), "complete runs");
        Assert.That(died, Is.GreaterThan(30), "runs that cannot read the input");
    }

    /// <summary>
    /// B09 WP112z2 (R15-12v): edited ACD files of <c>emma</c> without an item the program reads, with one of another type or with a variable in its place: the rows of
    /// TestData/Alignment/emboss_prog_emma.z2acd_oracle.jsonl.gz (generate_emboss_prog_wp112z2_oracle.py missingemma) are reproduced byte for byte.
    /// </summary>
    [Test]
    public void Emma_AcdFilesWithoutAnItem_EqualTheInstalledProgram()
    {
        var (rows, _, died, _) = Compare(AcdItemsResource);
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(died, Is.GreaterThan(rows / 2), "runs that end at an item");
    }

    /// <summary>
    /// B09 WP112z2 (R15-12t4): a <c>regexp</c> item in an edited ACD file of <c>emma</c>: the rows of <c>emma</c> of the group acdregexp (generate_emboss_prog_wp112z2_oracle.py regexp: every program has its share, the others are in
    /// the set acdregexp_all.z2 of the SequenceFormats tests).
    /// </summary>
    [Test]
    public void Emma_RegexpItemOfAnAcdFile_EqualsTheInstalledProgram()
    {
        var (rows, _, died, _) = Compare(RegexpItemResource);
        Assert.That(rows, Is.EqualTo(5), "the share of emma of the 420 runs");
        Assert.That(died, Is.EqualTo(4), "runs that end at a prompt; the fifth is refused");
    }

    private static (int Rows, int Aligned, int Died, int WithoutClustalw) Compare(string resource)
    {
        var failures = new List<string>();
        int rows = 0, aligned = 0, died = 0, refused = 0, withoutClustalw = 0;
        foreach (var row in Rows(resource))
        {
            rows++;
            string id = $"row {row.Id} [{string.Join(' ', row.Args)}]";
            try
            {
                var r = EmbossProgressiveAlignmentProgramRunner.Run("emma", row.Args, row.Files, row.Environment);
                if (row.Refusal)
                {
                    failures.Add($"{id}: the reference dies by a signal or never ends (status {row.Rc}), the port returned");
                    continue;
                }

                var expectedFiles = new SortedDictionary<string, string>(StringComparer.Ordinal);
                foreach (var p in row.Json.GetProperty("outfiles").EnumerateObject())
                    expectedFiles[p.Name] = p.Value.GetString()!;
                bool real = row.Json.TryGetProperty("real", out var realFlag) && realFlag.ValueKind == JsonValueKind.True;
                string why = "";
                if (r.ExitCode != row.Rc)
                    why = $"exit status {r.ExitCode} expected {row.Rc} (error stream '{r.Stderr.Replace("\n", "|")}')";
                else if (r.Stdout != row.Json.GetProperty("out").GetString())
                    why = "standard output differs";
                else if (!real && r.Stderr != row.Json.GetProperty("err").GetString())
                    why = $"error stream '{r.Stderr.Replace("\n", "|")}' expected '{row.Json.GetProperty("err").GetString()!.Replace("\n", "|")}'";
                else if (!expectedFiles.SequenceEqual(new SortedDictionary<string, string>(r.Files.ToDictionary(k => k.Key, k => k.Value), StringComparer.Ordinal)))
                    why = $"files {string.Join(",", r.Files.Keys)} expected {string.Join(",", expectedFiles.Keys)} (or their text differs: {FirstDifference(r.Files, expectedFiles)})";
                if (why.Length == 0 && real)
                    why = EmbossInstalledAcd.StreamDifference(r.Stderr, row.Json);
                if (why.Length > 0)
                {
                    failures.Add($"{id}: {why}");
                    continue;
                }

                if (row.Rc != 0)
                    died++;
                else
                    aligned++;
                if (row.Environment.MissingPrograms is not null)
                    withoutClustalw++;
            }
            catch (InvalidOperationException) when (row.Refusal)
            {
                refused++;
            }
            catch (Exception e)
            {
                failures.Add($"{id}: {e.GetType().Name}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows}:\n" + string.Join("\n", failures.Take(12)));
        _ = refused;
        return (rows, aligned, died, withoutClustalw);
    }
}
