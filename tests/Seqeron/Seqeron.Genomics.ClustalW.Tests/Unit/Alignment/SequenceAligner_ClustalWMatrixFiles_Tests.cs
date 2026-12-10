// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP110b, F420; the WP110 leftover "malformed matrix files"): damaged comparison-matrix files of <c>-MATRIX</c>, <c>-PWMATRIX</c>, <c>-DNAMATRIX</c>, <c>-PWDNAMATRIX</c> and matrix series, as a process
/// (<see cref="ClustalWProgram.Execute"/>): <c>WARNING: residue x in matrix f not recognised</c> (and the run that goes on with the shifted values), <c>ERROR: wrong format in matrix f</c>, <c>too many entries</c>, <c>single matrix expected</c>,
/// the errors of a series file and of its member files, compared with the installed <c>clustalw</c> 2.1 byte for byte (standard output, standard error, exit status, files).
/// Oracle: TestData/Alignment/clustalw_matrix_files_oracle.jsonl.gz, 300 runs per group, every run done twice by the program with identical results (scripts/alignment/generate_clustalw_matrix_files_oracle.py).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_ClustalWMatrixFiles_Tests
{
    private static readonly Lazy<List<ClustalWProgramOracleRow>> Oracle = new(() => ClustalWProgramOracle.Load("clustalw_matrix_files_oracle.jsonl"));

    [TestCase("warn")]
    [TestCase("error")]
    [TestCase("series")]
    public void MatrixFile_ReproducesTheProcess_ByteForByte(string group)
    {
        var rows = Oracle.Value.Where(r => r.Group == group).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300), "300 runs per group");
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} runs differ; first:\n{string.Join("\n\n", failures.Take(3).Select(f => f!.Length > 700 ? f[..700] : f))}");
    }

    [Test]
    public void Oracle_HoldsEveryKindOfMessage()
    {
        string all = string.Concat(Oracle.Value.Select(r => r.Stderr));
        Assert.Multiple(() =>
        {
            foreach (string kind in new[] { "not recognised", "wrong format in matrix", "too many entries in matrix", "single matrix expected", "Bad format in file", "lower limit is greater than upper", "cannot open", "Bad format in matrix file", "more entries than allowed" })
                Assert.That(all, Does.Contain(kind), kind);
        });
    }

    [Test]
    public void Run_RefusedMatrixFile_IsAnArgumentError_AndWarningsAreMessages()
    {
        var files = new Dictionary<string, string>
        {
            ["in.fa"] = ">a\nMKVLAAGIVGLLLAQPSFA\n>b\nMKVLAAGIVGLLLAQPSFC\n>c\nMKVLTAGIVGLLLAQPSAA\n",
            ["warn.mat"] = "A R J N\nA 1 0 0 0 0\nR 0 1 0 0 0\nJ 0 0 1 0 0\nN 0 0 0 1 0\n* 0 0 0 0 0\n",
            ["bad.mat"] = "# empty\n",
        };
        var warned = ClustalWProgram.Run(["-infile=in.fa", "-align", "-type=protein", "-matrix=warn.mat"], files);
        Assert.That(warned.Messages, Does.Contain("WARNING: residue J in matrix warn.mat not recognised"));
        Assert.That(warned.Files.Keys, Does.Contain("in.aln"));
        var ex = Assert.Throws<ArgumentException>(() => ClustalWProgram.Run(["-infile=in.fa", "-align", "-type=protein", "-matrix=bad.mat"], files));
        Assert.That(ex!.Message, Does.Contain("ERROR: wrong format in matrix bad.mat"));
    }
}
