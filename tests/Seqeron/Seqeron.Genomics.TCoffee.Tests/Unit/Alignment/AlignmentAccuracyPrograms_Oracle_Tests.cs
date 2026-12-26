// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.TCoffee;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP116, R15-16): <see cref="TCoffeeAligner.TCoffeeAlnCompare"/> against the installed <c>t_coffee -other_pg aln_compare</c> (13.41) and
/// <see cref="ProbConsProgram.RunCompare"/>, <see cref="ProbConsProgram.RunProject"/>, <see cref="ProbConsProgram.RunMakeGnuPlot"/> against <c>pc-compare</c>, <c>pc-project</c>,
/// <c>pc-makegnuplot</c> of probcons-extra 1.12 (scripts/alignment/generate_msa_accuracy_oracle.py).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public partial class AlignmentAccuracyPrograms_Oracle_Tests
{
    private sealed record Row(string Id, string Tool, string[] Args, Dictionary<string, string> Files, int Rc, string Stdout, string Stderr, Dictionary<string, string> OutFiles);

    private static Dictionary<string, string> Files(string field)
    {
        var d = new Dictionary<string, string>();
        string text = OracleEscapes.Unescape(field);
        if (text.Length == 0) return d;
        foreach (var part in text.Split('\x1f'))
        {
            int eq = part.IndexOf('=');
            d[part[..eq]] = part[(eq + 1)..];
        }

        return d;
    }

    private static List<Row> Load(string file)
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment." + file)
            ?? throw new InvalidOperationException($"Embedded oracle '{file}' not found.");
        using var reader = new StreamReader(stream);
        var list = new List<Row>();
        for (string? line = reader.ReadLine(); line is not null; line = reader.ReadLine())
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("id\t", StringComparison.Ordinal)) continue;
            var f = line.Split('\t');
            string args = OracleEscapes.Unescape(f[2]);
            list.Add(new Row(f[0], f[1], args.Length == 0 ? [] : args.Split('\x1f'), Files(f[3]), int.Parse(f[4]), OracleEscapes.Unescape(f[5]), OracleEscapes.Unescape(f[6]), Files(f[7])));
        }

        return list;
    }

    [GeneratedRegex(@"CPU=\d+\.\d\d sec")]
    private static partial Regex CpuTime();

    [GeneratedRegex(@"(DIFFERENCES found between:\n)\t[^\n]*\n\t[^\n]*\n")]
    private static partial Regex ComparedFiles();

    // the CPU time and the names of the program's temporary files are not reproducible
    private static string Normalize(string s) => ComparedFiles().Replace(CpuTime().Replace(s, "CPU=0.00 sec"), "$1\t<1>\n\t<2>\n");

    private static string Difference(Row row, ProbConsProgramResultView result)
    {
        if ((row.Rc == 0) != (result.ExitCode == 0)) return $"exit {result.ExitCode} instead of {row.Rc}: {result.Stderr}";
        if (row.Rc != 0)
            return row.Rc == 1 && row.Tool != "aln_compare" && result.Stderr != row.Stderr ? "stderr " + result.Stderr : "";
        if (Normalize(result.Stdout) != row.Stdout) return "stdout\n" + result.Stdout + "\ninstead of\n" + row.Stdout;
        string stderr = row.Tool == "aln_compare" ? string.Concat(result.Stderr.Split('\n').Where(l => l.StartsWith("HERE:", StringComparison.Ordinal)).Select(l => l + "\n")) : result.Stderr;
        if (stderr != row.Stderr) return "stderr " + result.Stderr;
        if (!result.Files.Keys.Order(StringComparer.Ordinal).SequenceEqual(row.OutFiles.Keys.Order(StringComparer.Ordinal)))
            return "files " + string.Join(",", result.Files.Keys) + " instead of " + string.Join(",", row.OutFiles.Keys);
        foreach (var (name, text) in row.OutFiles)
            if (Normalize(result.Files[name]) != text)
                return "file " + name + "\n" + result.Files[name] + "\ninstead of\n" + text;
        return "";
    }

    private sealed record ProbConsProgramResultView(int ExitCode, string Stdout, string Stderr, IReadOnlyDictionary<string, string> Files);

    private static ProbConsProgramResultView Run(Row row)
    {
        if (row.Tool == "aln_compare")
        {
            var a = TCoffeeAligner.TCoffeeAlnCompare(row.Args, row.Files);
            return new(a.ExitCode, a.Stdout, a.Stderr, a.Files);
        }

        var r = row.Tool switch
        {
            "pc-compare" => ProbConsProgram.RunCompare(row.Args, row.Files),
            "pc-project" => ProbConsProgram.RunProject(row.Args, row.Files),
            "pc-makegnuplot" => ProbConsProgram.RunMakeGnuPlot(row.Args, row.Files),
            _ => throw new InvalidOperationException(row.Tool),
        };
        return new(r.ExitCode, r.Stdout, r.Stderr, r.Files);
    }

    private static void Check(string file, int expectedRuns)
    {
        var rows = Load(file);
        var failures = rows.Select(r => (r.Id, r.Args, Text: Difference(r, Run(r)))).Where(f => f.Text.Length > 0).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(expectedRuns));
            Assert.That(failures.Count, Is.Zero, () => string.Join("\n----\n", failures.Take(5).Select(f => f.Id + " " + string.Join(' ', f.Args) + "\n" + f.Text)));
        });
    }

    // 800 random runs and 103 hand-made ones on the readers' corners
    [Test]
    public void AlnCompare_EveryRun_EqualsTCoffee() => Check("aln_compare_oracle.tsv", 903);

    [Test]
    public void ProbConsExtra_EveryRun_EqualsTheInstalledProgram() => Check("probcons_extra_oracle.tsv", 500);

    // Inputs on which t_coffee reads memory outside its arrays (its result then depends on what lies there, or it crashes): the port stops with a message instead.
    private const string TwoB = ">b\nACGTACGTGCAT\n";

    [TestCase(">a\nACGTAC1TGCAT\n" + TwoB, ">a\nACGTACGTGCAT\n" + TwoB, "outside its scoring matrix", TestName = "Digit_InASequenceThatHasToBeReconciled")]
    [TestCase(">a\nACGTAC?TGCAT\n" + TwoB, ">a\nACGTAC?TG---\n" + TwoB, "outside its scoring matrix", TestName = "QuestionMark_InAPrefixOfTheOtherForm")]
    [TestCase(">a\nACG>x\nTAC\n", ">a\nACGTAC\n", "made room for", TestName = "GreaterThan_InsideASequenceLine")]
    public void AlnCompare_ReadingForeignMemory_IsRefused(string reference, string test, string message)
    {
        var files = new Dictionary<string, string> { ["r.fa"] = reference, ["t.fa"] = test };
        var r = TCoffeeAligner.TCoffeeAlnCompare(["-al1", "r.fa", "-al2", "t.fa"], files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Not.Zero);
            Assert.That(r.Stderr, Does.Contain(message));
        });
    }

    // "G" in one file and "B" in the other are merged into a two-letter sequence, longer than the one-column alignment
    [Test]
    public void AlnCompareColumnMode_ResidueBeyondTheTable_IsRefused()
    {
        var files = new Dictionary<string, string> { ["r.fa"] = ">a\nG\n>b\nA\n", ["t.fa"] = ">a\nB\n>b\nA\n" };
        var r = TCoffeeAligner.TCoffeeAlnCompare(["-al1", "r.fa", "-al2", "t.fa", "-compare_mode", "column"], files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Not.Zero);
            Assert.That(r.Stderr, Does.Contain("outside its table"));
        });
    }

    [TestCase("#1 2\n 4 4 50 1 0\n", ">s1\nACDEFA\n>s2\nACDE-A\n", "more residues", TestName = "Alignment_LongerThanTheLibrarySequence")]
    [TestCase("#1 2\n -1 4 50 1 0\n", ">s1\nACDE\n>s2\nACDE\n", "negative residue number", TestName = "Library_NegativeResidueNumber")]
    public void AlnCompareLibrary_ReadingForeignMemory_IsRefused(string body, string alignment, string message)
    {
        var files = new Dictionary<string, string> { ["x.tc_lib"] = "! TC_LIB_FORMAT_01\n2\ns1 4 ACDE\ns2 4 ACDE\n" + body + "! SEQ_1_TO_N\n", ["t.fa"] = alignment };
        var r = TCoffeeAligner.TCoffeeAlnCompare(["-lib", "x.tc_lib", "-al2", "t.fa"], files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Not.Zero);
            Assert.That(r.Stderr, Does.Contain(message));
        });
    }
}
