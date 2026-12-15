// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-14g, B09 WP110 / F416, R15-9b and R15-6b): the alignment commands of ClustalW 2.1 as a process (<see cref="ClustalWProgram.Execute"/>): the progress text of the pairwise stage
/// (<c>Sequences (i:j) Aligned. Score:</c>, the fast stage's <c>%lg</c> scores), the guide-tree messages, the groups of the multiple alignment, <c>Alignment Score</c> (<c>Alignment::alignScore</c>, <c>countGaps</c>),
/// the iteration text, the profile reading and the profile alignment text, the "file created" lines, the empty output files left after a refusal and the texts of the tree-file refusals, compared with the installed
/// <c>clustalw</c> byte for byte (standard output, standard error, exit status, files). Oracle: TestData/Alignment/clustalw_align_run_oracle.jsonl.gz, 300 runs per group, every run done twice by the program
/// with identical results (scripts/alignment/generate_clustalw_align_run_oracle.py).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_ClustalWAlignRun_Tests
{
    private static readonly Lazy<List<ClustalWProgramOracleRow>> Oracle = new(() => ClustalWProgramOracle.Load("clustalw_align_run_oracle.jsonl"));

    [TestCase("align")]
    [TestCase("newtree")]
    [TestCase("usetree")]
    [TestCase("quick")]
    [TestCase("iteration")]
    [TestCase("gaps")]
    [TestCase("profile")]
    [TestCase("sequences")]
    [TestCase("proftype")]
    public void AlignmentCommand_ReproducesTheProcess_ByteForByte(string group)
    {
        var rows = Oracle.Value.Where(r => r.Group == group).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(290), "about 300 runs per group");
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} runs differ; first:\n{string.Join("\n\n", failures.Take(3))}");
    }

    /// <summary>
    /// B09 WP110b (F421): <see cref="ClustalWProgram.Run"/> (the MCP tool <c>clustalw_command</c>) is the same run as <see cref="ClustalWProgram.Execute"/> and returns the standard output of the alignment commands: every third run of the oracle
    /// (the same nine groups) gives the program's standard output, its error stream as messages and its files; a run the program refuses (exit status other than 0, or a tree file it rejects) is an exception.
    /// </summary>
    [Test]
    public void Run_ReturnsTheStandardOutputOfTheAlignmentCommands()
    {
        var time = new DateTime(2026, 12, 9, 15, 8, 28, DateTimeKind.Local);
        var tempTree = new System.Text.RegularExpressions.Regex(@"/tmp/file[A-Za-z0-9]{6}\.dnd");
        var failures = new List<string>();
        int compared = 0, refused = 0;
        foreach (var group in new[] { "align", "newtree", "usetree", "quick", "iteration", "gaps", "profile", "sequences", "proftype" })
        {
            foreach (var row in Oracle.Value.Where(r => r.Group == group).Where((_, i) => i % 3 == 0))
            {
                ClustalWProgramResult run;
                try
                {
                    run = ClustalWProgram.Run(row.Args, row.Files, time);
                }
                catch (Exception e) when (e is ArgumentException or ClustalWTreeFileException or ClustalWAbortedException)
                {
                    refused++;
                    if (row.ExitCode == 0 && row.Stderr.Length == 0)
                        failures.Add($"{row.Id}: refused, but the program ran without an error");
                    continue;
                }

                compared++;
                if (row.ExitCode != 0)
                    failures.Add($"{row.Id}: exit status {row.ExitCode} but Run returned");
                else if (tempTree.Replace(run.Stdout, "/tmp/file<TMP>.dnd") != row.Stdout)
                    failures.Add($"{row.Id} [{string.Join(' ', row.Args)}]: stdout differs");
                else if (string.Join('\n', run.Messages) != string.Join('\n', row.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)))
                    failures.Add($"{row.Id}: messages differ");
                else
                    foreach (var kv in row.Out)
                        if (!run.Files.TryGetValue(kv.Key, out var text) || System.Text.RegularExpressions.Regex.Replace(text, @"( on )\w{3} \w{3} [ \d]\d \d\d:\d\d:\d\d \d{4}", "$1<TIME>") != kv.Value)
                            failures.Add($"{row.Id}: file {kv.Key} differs");
            }
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} differ; first:\n{string.Join("\n", failures.Take(5))}");
        Assert.That(compared, Is.GreaterThan(600), "most runs of the program succeed");
        Assert.That(refused, Is.GreaterThan(0), "some runs are refused by the program");
    }

    private static readonly Lazy<List<ClustalWProgramOracleRow>> UpgmaOracle = new(() => ClustalWProgramOracle.Load("clustalw_upgma_align_oracle.jsonl"));

    /// <summary>
    /// B09 WP110e (F437, R15-6d): the alignment commands with <c>-CLUSTERING=UPGMA</c>. The installed (-O2) program segfaults on every UPGMA run, so the oracle is the -O0 build of the same Debian source (hand-off package
    /// A2-14f-clustalw-upgma-tree, run by the user, every set twice, identical): 7 groups x 300 sets (<c>upgmaalign</c>, <c>upgmanewtree</c>, <c>upgmaquick</c>, <c>upgmaiteration</c>, <c>upgmagaps</c>, <c>upgmaprofile</c>,
    /// <c>upgmasequences</c>), stdout / stderr / exit status / every file written (the progress text, the alignment, the rooted <c>.dnd</c> tree) compared byte for byte.
    /// </summary>
    [TestCase("upgmaalign")]
    [TestCase("upgmanewtree")]
    [TestCase("upgmaquick")]
    [TestCase("upgmaiteration")]
    [TestCase("upgmagaps")]
    [TestCase("upgmaprofile")]
    [TestCase("upgmasequences")]
    public void UpgmaAlignmentCommand_ReproducesTheO0BuildOfTheProgram_ByteForByte(string group)
    {
        var rows = UpgmaOracle.Value.Where(r => r.Group == group).ToList();
        Assert.That(rows, Has.Count.EqualTo(300), "300 sets per group");
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} sets differ; first:\n{string.Join("\n\n", failures.Take(3))}");
    }

    /// <summary>
    /// The 53 rows with exit status 255 (the harness counted every status above 128 as a "crash" row) are ordinary refusals: <c>exit(-1)</c> after an <c>ERROR:</c> text (empty sequences, no sequences, a PIR end marker);
    /// the -O0 build never died from a signal (the -O2 probe of 20 sets exits -11 on all of them), so no row asks the port to crash.
    /// </summary>
    [Test]
    public void UpgmaAlignOracle_RowsWithAnExitStatusAbove128_AreRefusalsNotCrashes()
    {
        var rows = UpgmaOracle.Value;
        var status255 = rows.Where(r => r.ExitCode == 255).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(2100));
            Assert.That(rows.Select(r => r.Group).Distinct().Count(), Is.EqualTo(7));
            Assert.That(rows.All(r => r.Mode == "full" && r.Args.Count(a => a.Equals("-CLUSTERING=UPGMA", StringComparison.OrdinalIgnoreCase)) == 1), Is.True);
            Assert.That(status255, Has.Count.EqualTo(53));
            Assert.That(status255.All(r => (r.Stdout + r.Stderr).Contains("ERROR:", StringComparison.Ordinal)), Is.True, "every exit status 255 follows an ERROR text");
            Assert.That(rows.All(r => r.ExitCode is 0 or 1 or 2 or 255), Is.True, "no row of the -O0 build died from a signal (exit status 139 / -11)");
            Assert.That(rows.Count(r => r.ExitCode == 0), Is.EqualTo(1860));
            Assert.That(rows.Count(r => r.ExitCode == 0 && r.Out.Keys.Any(k => k.EndsWith(".dnd", StringComparison.Ordinal))), Is.GreaterThan(1500), "rooted guide trees written");
            Assert.That(rows.Count(r => r.Out.Keys.Any(k => k.EndsWith(".aln", StringComparison.Ordinal))), Is.GreaterThan(800), "CLUSTAL alignments written");
            Assert.That(rows.Count(r => r.Stdout.Contains("Alignment Score", StringComparison.Ordinal)), Is.GreaterThan(1100), "runs that reach the multiple alignment");
        });
    }

    [Test]
    public void Run_AlignmentCommand_StdoutHasTheProgressText()
    {
        const string fasta = ">a\nACGTACGTTTGACCAGTAGG\n>b\nACGTACGATTGACCAGTAGC\n>c\nACGTAGGATTGACCGTAGCC\n";
        var r = ClustalWProgram.Run(["-INFILE=x.fa", "-TYPE=DNA", "-ALIGN"], new Dictionary<string, string> { ["x.fa"] = fasta });
        Assert.Multiple(() =>
        {
            Assert.That(r.Stdout, Does.Contain("CLUSTAL 2.1 Multiple Sequence Alignments"));
            Assert.That(r.Stdout, Does.Contain("Start of Pairwise alignments"));
            Assert.That(r.Stdout, Does.Contain("Start of Multiple Alignment"));
            Assert.That(r.Stdout, Does.Contain("CLUSTAL-Alignment file created  [x.aln]"));
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "x.aln", "x.dnd" }));
        });
    }
}
