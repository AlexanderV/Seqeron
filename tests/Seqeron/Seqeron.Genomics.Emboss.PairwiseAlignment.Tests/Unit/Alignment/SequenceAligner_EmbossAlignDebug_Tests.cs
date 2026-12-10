// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.IO.Compression;
using System.Reflection;
using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP110b, F418, R15-9a): <c>-aformat debug</c> (<c>alignWriteTrace</c> of <c>ajalign.c</c>: the internal data of the alignment object, the matrices, the penalties, the header strings, the statistics before and after
/// <c>alignConsStats</c>, one block per sequence) of the alignment programs of EMBOSS 6.6.0 against the installed programs: TestData/Alignment/emboss_aformat_debug_oracle.jsonl.gz
/// (scripts/alignment/generate_emboss_aformat_debug_oracle.py: every row is one run of <c>PROGRAM -auto ARGS -aformat debug</c>, done twice and byte-compared, the standard output, the error stream, the exit status and every written file kept).
/// The alignments are those of the library functions of the programs (<see cref="EmbossPairwisePrograms.NeedleProgram"/> ...), written by the one trace writer of <see cref="EmbossAlignmentWriter"/> (the writer of <c>aligncopy</c>); <c>wordfinder</c> runs as a program.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_EmbossAlignDebug_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_aformat_debug_oracle.jsonl.gz";

    private sealed record Row(int Id, string Prog, List<string> Args, Dictionary<string, string> Files, int Rc, string Out, string Err, SortedDictionary<string, string> OutFiles, DateTime Date);

    private static readonly Lazy<List<Row>> Oracle = new(() =>
    {
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(Resource) ?? throw new InvalidOperationException($"Embedded oracle '{Resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var j = JsonDocument.Parse(line).RootElement;
            var files = new Dictionary<string, string>();
            foreach (var p in j.GetProperty("files").EnumerateObject())
                files[p.Name] = p.Value.GetString()!;
            var outFiles = new SortedDictionary<string, string>(StringComparer.Ordinal);
            foreach (var p in j.GetProperty("outfiles").EnumerateObject())
                outFiles[p.Name] = p.Value.GetString()!;
            rows.Add(new Row(j.GetProperty("id").GetInt32(), j.GetProperty("prog").GetString()!, [.. j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!)], files, j.GetProperty("rc").GetInt32(),
                j.GetProperty("out").GetString()!, j.GetProperty("err").GetString()!, outFiles, DateTimeOffset.FromUnixTimeSeconds(j.GetProperty("epoch").GetInt64()).UtcDateTime));
        }

        return rows;
    });

    private static readonly HashSet<string> Flags = ["-endweight", "-nobrief", "-brief", "-aaccshow", "-adesshow", "-ausashow", "-aglobal", "-noaglobal", "-sreverse1", "-sreverse2", "-slower1", "-slower2", "-supper1", "-supper2"];

    // option -> value ("" for a flag); the value may start with '-' (a negative number)
    private static Dictionary<string, string> Options(IReadOnlyList<string> args)
    {
        var o = new Dictionary<string, string>();
        int i = 0;
        while (i < args.Count)
        {
            if (Flags.Contains(args[i]))
            {
                o[args[i]] = "";
                i++;
            }
            else
            {
                o[args[i]] = args[i + 1];
                i += 2;
            }
        }

        return o;
    }

    private static List<EmbossSequence> ParseFasta(string fasta, EmbossSequenceQualifiers? qualifiers)
    {
        var list = new List<EmbossSequence>();
        foreach (string block in fasta.Split('>', StringSplitOptions.RemoveEmptyEntries))
        {
            var lines = block.TrimEnd('\n').Split('\n');
            string h = lines[0];
            int sp = h.IndexOf(' ', StringComparison.Ordinal);
            list.Add(new EmbossSequence(sp < 0 ? h : h[..sp], string.Concat(lines.Skip(1)), sp < 0 ? "" : h[(sp + 1)..], qualifiers));
        }

        return list;
    }

    private static string Qualifiers(Dictionary<string, string> o) =>
        string.Join(' ', o.Where(p => p.Key.StartsWith("-s", StringComparison.Ordinal)).Select(p => p.Value.Length > 0 ? $"{p.Key} {p.Value}" : p.Key));

    private static string Usa(string name) => name;

    private static double D(Dictionary<string, string> o, string name, double dflt) => o.TryGetValue(name, out string? v) ? double.Parse(v, CultureInfo.InvariantCulture) : dflt;

    private static bool IsNucleotide(IEnumerable<EmbossSequence> seqs) => seqs.All(s => s.Residues.ToUpperInvariant().All(c => "ACGTUBDHKMNRSVWXY".Contains(c)));

    // the output the program shows: standard output or the files, the error file of the programs that have one
    private static (string Stdout, SortedDictionary<string, string> Files) Produce(Row r)
    {
        var o = Options(r.Args);
        var env = new EmbossRunEnvironment(r.Date);
        if (r.Prog == "wordfinder")
        {
            var run = EmbossPairwiseProgramRunner.Run("wordfinder", r.Args, r.Files, env);
            Assert.That(run.Stderr, Is.EqualTo(r.Err), "stderr");
            Assert.That(run.ExitCode, Is.EqualTo(r.Rc), "exit status");
            return (run.Stdout, new SortedDictionary<string, string>(run.Files.ToDictionary(k => k.Key, k => k.Value), StringComparer.Ordinal));
        }

        var inputs = EmbossSequenceQualifiers.ParseInputs(r.Prog, Qualifiers(o));
        var a = ParseFasta(r.Files["a.fa"], inputs[0]);
        var b = ParseFasta(r.Files["b.fa"], inputs[1]);
        string? matrixName = o.GetValueOrDefault("-datafile");
        double gapOpen = D(o, "-gapopen", 10), gapExtend = D(o, "-gapextend", 0.5);
        var writerOptions = (SubstitutionMatrix? matrix, double? go, double? ge) => EmbossPairwisePrograms.AlignOptions(r.Prog, matrix, go, ge);
        var pairs = new List<(IReadOnlyList<EmbossPairAlignment> Alignments, SubstitutionMatrix? Matrix, double? Open, double? Extend)>();
        string errorText = "";
        bool nuc = IsNucleotide(a);
        switch (r.Prog)
        {
            case "needle":
            case "water":
                foreach (var second in b)
                {
                    var res = r.Prog == "needle"
                        ? EmbossPairwisePrograms.NeedleProgram(a[0], second, matrixName is null ? null : SubstitutionMatrix.Get(matrixName), gapOpen, gapExtend, o.ContainsKey("-endweight"), D(o, "-endopen", 10), D(o, "-endextend", 0.5), !o.ContainsKey("-nobrief"))
                        : EmbossPairwisePrograms.WaterProgram(a[0], second, matrixName is null ? null : SubstitutionMatrix.Get(matrixName), gapOpen, gapExtend, !o.ContainsKey("-nobrief"));
                    pairs.Add((res.Alignments, SubstitutionMatrix.Get(res.MatrixName), gapOpen, gapExtend));
                }

                break;
            case "stretcher":
            {
                bool protein = !IsNucleotide([a[0]]) || matrixName is not null && !matrixName.StartsWith("EDNA", StringComparison.Ordinal);
                var res = EmbossPairwisePrograms.StretcherProgram(a[0], b[0], matrixName is null ? null : SubstitutionMatrix.Get(matrixName), o.TryGetValue("-gapopen", out string? go) ? int.Parse(go, CultureInfo.InvariantCulture) : null, o.TryGetValue("-gapextend", out string? ge) ? int.Parse(ge, CultureInfo.InvariantCulture) : null);
                pairs.Add((res.Alignments, SubstitutionMatrix.Get(res.MatrixName), o.ContainsKey("-gapopen") ? gapOpen : protein ? 12 : 16, o.ContainsKey("-gapextend") ? gapExtend : protein ? 2 : 4));
                break;
            }

            case "matcher":
            {
                bool protein = !IsNucleotide([a[0]]) || matrixName is not null && !matrixName.StartsWith("EDNA", StringComparison.Ordinal);
                double go = D(o, "-gapopen", protein ? 14 : 16), ge = D(o, "-gapextend", 4);
                var res = EmbossPairwisePrograms.MatcherProgram(a[0], b[0], matrixName is null ? null : SubstitutionMatrix.Get(matrixName), o.ContainsKey("-gapopen") ? go : null, ge, (int)D(o, "-alternatives", 1));
                pairs.Add((res.Alignments, SubstitutionMatrix.Get(res.MatrixName), go, ge));
                break;
            }

            case "supermatcher":
            case "needleall":
            {
                string name = matrixName ?? (nuc ? "EDNAFULL" : "EBLOSUM62");
                var matrix = SubstitutionMatrix.Get(name);
                var res = r.Prog == "supermatcher"
                    ? EmbossPairwisePrograms.Supermatcher(a, b, matrix, gapOpen, gapExtend, (int)D(o, "-wordlen", 6), (int)D(o, "-width", 16), D(o, "-minscore", 0), EmbossAlignFormat.Debug)
                    : EmbossPairwisePrograms.NeedleAll(a, b, matrix, gapOpen, gapExtend, o.ContainsKey("-endweight"), D(o, "-endopen", 10), D(o, "-endextend", 0.5), D(o, "-minscore", 0), !o.ContainsKey("-nobrief"));
                errorText = res.ErrorText;
                pairs.AddRange(res.Alignments.Select(x => ((IReadOnlyList<EmbossPairAlignment>)[x], (SubstitutionMatrix?)matrix, (double?)gapOpen, (double?)gapExtend)));
                break;
            }

            default:
                throw new InvalidOperationException(r.Prog);
        }

        string file = o.GetValueOrDefault("-outfile") ?? $"{(r.Prog is "needleall" ? "a" : a[0].Name)}.{r.Prog}";
        var options = writerOptions(pairs.Count > 0 ? pairs[0].Matrix : null, pairs.Count > 0 ? pairs[0].Open : null, pairs.Count > 0 ? pairs[0].Extend : null) with
        {
            RunDate = r.Date,
            ReportFile = file,
            FormatString = "debug",
            Width = o.TryGetValue("-awidth", out string? w) ? int.Parse(w, CultureInfo.InvariantCulture) : 0,
            ShowAccession = o.ContainsKey("-aaccshow"),
            ShowDescription = o.ContainsKey("-adesshow"),
            ShowUsa = o.ContainsKey("-ausashow"),
        };
        if (o.ContainsKey("-aglobal"))
            options = options with { Global = true };
        if (o.ContainsKey("-noaglobal"))
            options = options with { Global = false };
        var writer = new EmbossAlignmentWriter(EmbossAlignFormat.Debug, options);
        foreach (var (alignments, _, _, _) in pairs)
            writer.Write(alignments);
        string text = writer.Close();
        var files = new SortedDictionary<string, string>(StringComparer.Ordinal);
        string stdout = "";
        if (file == "stdout")
            stdout = text;
        else
            files[file] = text;
        if (r.Prog is "supermatcher" or "needleall")
            files[r.Prog + ".error"] = errorText;
        return (stdout, files);
    }

    private static string FirstDifference(string got, string expected)
    {
        var g = got.Split('\n');
        var e = expected.Split('\n');
        for (int i = 0; i < Math.Max(g.Length, e.Length); i++)
        {
            string x = i < g.Length ? g[i] : "<end>";
            string y = i < e.Length ? e[i] : "<end>";
            if (x != y)
                return $"line {i + 1}: got '{x}' expected '{y}'";
        }

        return "";
    }

    private static void Check(string program, int minimum)
    {
        var failures = new List<string>();
        var rows = Oracle.Value.Where(r => r.Prog == program && r.Rc == 0).ToList();
        foreach (var row in rows)
        {
            string id = $"row {row.Id} [{string.Join(' ', row.Args)}]";
            try
            {
                var (stdout, files) = Produce(row);
                if (stdout != row.Out)
                    failures.Add($"{id}: standard output {FirstDifference(stdout, row.Out)}");
                else if (!files.Keys.SequenceEqual(row.OutFiles.Keys))
                    failures.Add($"{id}: files {string.Join(",", files.Keys)} expected {string.Join(",", row.OutFiles.Keys)}");
                else if (files.FirstOrDefault(f => f.Value != row.OutFiles[f.Key]) is { Key: not null } bad)
                    failures.Add($"{id}: file {bad.Key} {FirstDifference(bad.Value, row.OutFiles[bad.Key])}");
            }
            catch (Exception e) when (e is not AssertionException)
            {
                failures.Add($"{id}: {e.GetType().Name}: {e.Message}");
            }
        }

        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(minimum), "rows that ran");
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count}:\n" + string.Join("\n", failures.Take(15)));
    }

    [Test]
    public void Needle_DebugTrace_EqualsTheInstalledProgram() => Check("needle", 200);

    [Test]
    public void Water_DebugTrace_EqualsTheInstalledProgram() => Check("water", 200);

    [Test]
    public void Stretcher_DebugTrace_EqualsTheInstalledProgram() => Check("stretcher", 200);

    [Test]
    public void Matcher_DebugTrace_EqualsTheInstalledProgram() => Check("matcher", 200);

    [Test]
    public void Supermatcher_DebugTrace_EqualsTheInstalledProgram() => Check("supermatcher", 200);

    [Test]
    public void NeedleAll_DebugTrace_EqualsTheInstalledProgram() => Check("needleall", 200);

    [Test]
    public void Wordfinder_DebugTrace_EqualsTheInstalledProgram() => Check("wordfinder", 200);
}
