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
}
