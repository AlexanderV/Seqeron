// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP110 / F416, R15-9b): a matrix name that is no built-in matrix names a file; ClustalW 2.1 looks for it when it sets the options (after the input file is read, before the profiles are read) and, when it is not there, prints
/// <c>\n\nERROR: Cannot find matrix file [NAME]\n\n</c> to the error stream and stops with status 1 whatever the command (-ALIGN, -TREE, -BOOTSTRAP, -CONVERT, the profile commands) and whichever of the four matrix options (-MATRIX, -DNAMATRIX,
/// -PWMATRIX, -PWDNAMATRIX) names it. The text of every case was recorded from the installed clustalw 2.1 (the case that makes <c>emma -dnamatrix own</c> without a matrix file reach it).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class ClustalWProgram_MatrixFileNotFound_Tests
{
    private const string Dna = ">a\nACGTACGTAGCTAGCTAGCTACGATCGATCGATCGA\n>b\nACGTACGAAGCTAGCTAGCTACGTTCGATCGATCGA\n>c\nACGTACGTAGCAAGCTAGCTACGATCGATCGTTCGA\n";
    private const string Protein = ">a\nMKVLAAGIVGLLLAQPSFA\n>b\nMKVLAAGIVGLLLAQPSFC\n>c\nMKVLTAGIVGLLLAQPSAA\n";
    private const string Banner = "\n\n\n CLUSTAL 2.1 Multiple Sequence Alignments\n\n\n";

    [TestCase("-tree", "-type=dna", "-dnamatrix=own")]
    [TestCase("-align", "-type=dna", "-pwdnamatrix=own")]
    [TestCase("-align", "-type=dna", "-dnamatrix=own", "-pwdnamatrix=iub")]
    [TestCase("-align", "-type=dna", "-quicktree", "-dnamatrix=own", "-newtree=x.dnd")]
    [TestCase("-align", "-type=dna", "-pwmatrix=own")]
    [TestCase("-align", "-type=dna", "-pwmatrix=id", "-pwdnamatrix=iub", "-matrix=own")]
    [TestCase("-bootstrap=3", "-type=dna", "-dnamatrix=own")]
    [TestCase("-convert", "-type=dna", "-dnamatrix=own", "-output=gcg")]
    public void MissingMatrixFile_OfASequenceCommand_StopsAfterTheInputIsRead(params string[] options)
    {
        var args = new List<string> { "-infile=in.fa" };
        args.AddRange(options);
        var r = ClustalWProgram.Execute(args, new Dictionary<string, string> { ["in.fa"] = Dna });
        string name = options.First(o => o.StartsWith("-dnamatrix=own") || o.StartsWith("-pwdnamatrix=own") || o.StartsWith("-pwmatrix=own") || o.StartsWith("-matrix=own")).Split('=')[1];
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stdout, Is.EqualTo(Banner + "Sequence type explicitly set to DNA\nSequence format is Pearson\nSequence 1: a             36 bp\nSequence 2: b             36 bp\nSequence 3: c             36 bp\n"));
        Assert.That(r.Stderr, Is.EqualTo($"\n\nERROR: Cannot find matrix file [{name}]\n\n"));
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void MissingMatrixFile_OfAProteinRun_IsReported()
    {
        var r = ClustalWProgram.Execute(["-infile=in.fa", "-align", "-type=protein", "-pwmatrix=own"], new Dictionary<string, string> { ["in.fa"] = Protein });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stdout, Is.EqualTo(Banner + "Sequence type explicitly set to Protein\nSequence format is Pearson\nSequence 1: a             19 aa\nSequence 2: b             19 aa\nSequence 3: c             19 aa\n"));
        Assert.That(r.Stderr, Is.EqualTo("\n\nERROR: Cannot find matrix file [own]\n\n"));
    }

    // B09 WP112x: the k-tuple warning of the sequence type in force precedes the refusal; recorded from clustalw 2.1 (no warning for -ktuple=3 of DNA, whose limit is 4)
    [TestCase("dna", "-dnamatrix=own", 3, "")]
    [TestCase("dna", "-dnamatrix=own", 5, "WARNING: Ignoring invalid ktuple of 5 (must be <=4)\n")]
    [TestCase("protein", "-matrix=own", 3, "WARNING: Ignoring invalid ktuple of 3 (must be <=2)\n")]
    [TestCase("protein", "-matrix=own", 5, "WARNING: Ignoring invalid ktuple of 5 (must be <=2)\n")]
    public void MissingMatrixFile_AfterAnInvalidKTuple_PrintsTheWarningOfTheSequenceTypeOnly(string type, string matrix, int ktuple, string warning)
    {
        var r = ClustalWProgram.Execute(["-infile=in.fa", "-align", "-type=" + type, "-quicktree", "-ktuple=" + ktuple, matrix], new Dictionary<string, string> { ["in.fa"] = type == "dna" ? Dna : Protein });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo(warning + "\n\nERROR: Cannot find matrix file [own]\n\n"));
    }

    [Test]
    public void MissingMatrixFile_OfAProfileCommand_StopsBeforeTheProfilesAreRead()
    {
        var r = ClustalWProgram.Execute(["-profile1=in.fa", "-profile2=in.fa", "-type=dna", "-dnamatrix=own"], new Dictionary<string, string> { ["in.fa"] = Dna });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stdout, Is.EqualTo(Banner + "Sequence type explicitly set to DNA\n"));
        Assert.That(r.Stderr, Is.EqualTo("\n\nERROR: Cannot find matrix file [own]\n\n"));
    }

    [Test]
    public void MissingMatrixFile_OfTheStrictParser_IsAnArgumentError()
    {
        Assert.That(() => ClustalWCommandLine.Parse(["-infile=in.fa", "-align", "-dnamatrix=own"], new Dictionary<string, string> { ["in.fa"] = Dna }),
            Throws.ArgumentException.With.Message.Contains("Cannot find matrix file [own]"));
    }
}
