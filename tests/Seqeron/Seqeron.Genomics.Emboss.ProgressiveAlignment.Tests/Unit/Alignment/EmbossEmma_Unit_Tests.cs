// SPDX-License-Identifier: GPL-3.0-or-later
// Tests of the port of EMBOSS 6.6.0 (emma; the GNU General Public License, version 2 or later) on the port of ClustalW 2.1 (LGPL-3.0-or-later).
// Part of Seqeron.Genomics.Emboss.ProgressiveAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP110 (F417): focused checks of <c>emma</c> beyond the recorded runs of <see cref="EmbossEmma_Oracle_Tests"/>: the command-line splitting of ajSysArglistBuildC, the temporary file names
/// (process id, <c>%08d</c>, letters A / B / C) in the transcript, and the refusals / messages whose text the program fixes (sources: emboss/emma.c of EMBOSS 6.6.0, recorded outputs of the installed program).
/// </summary>
[TestFixture]
public class EmbossEmma_Unit_Tests
{
    private const string Protein = ">a first\nMKVLAAGIVGLLLAA\n>b second\nMKVALAAGIVGLLAA\n>c third\nMRVLSAGILGLLLSA\n";

    private static EmbossRunResult Run(string[] args, EmbossRunEnvironment? env = null, string sequences = Protein) =>
        EmbossProgressiveAlignmentProgramRunner.Run("emma", args, new Dictionary<string, string> { ["s.fa"] = sequences }, env ?? new EmbossRunEnvironment());

    [TestCase("a b", new[] { "a", "b" })]
    [TestCase("  a   \"b c\"  'd e' f", new[] { "a", "b c", "d e", "f" })]
    [TestCase("x \"\" y", new[] { "x", "", "y" })]
    [TestCase("", new string[0])]
    public void SplitCommandLine_FollowsTheArglistRegex(string line, string[] expected)
    {
        Assert.That(EmbossProgressiveAlignmentPrograms.SplitCommandLine(line), Is.EqualTo(expected));
    }

    [Test]
    public void TemporaryFiles_AreNamedByTheProcessId()
    {
        var r = Run(["-sequence", "s.fa", "-outseq", "o.aln", "-dendoutfile", "o.dnd"], new EmbossRunEnvironment { ProcessId = 4711 });
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Does.Contain("00004711"));
        Assert.That(r.Files.Keys, Is.SupersetOf(new[] { "o.aln", "o.dnd" }));
        Assert.That(r.Files.Keys.Where(k => k.StartsWith("00004711", StringComparison.Ordinal)), Is.Empty, "the temporary files are removed");
    }

    [Test]
    public void MissingClustalw_DiesWithTheMessageOfTheProgram()
    {
        var r = Run(["-sequence", "s.fa", "-outseq", "o.aln", "-dendoutfile", "o.dnd"], new EmbossRunEnvironment { MissingPrograms = ["clustalw"] });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Died: emma uses external program 'clustalw' which is not in the PATH or defined as EMBOSS_CLUSTALW\n     \n"));
    }

    [Test]
    public void OneSequence_DiesWithTheMessageOfEmma()
    {
        var r = Run(["-sequence", "s.fa", "-outseq", "o.aln", "-dendoutfile", "o.dnd"], sequences: ">only\nMKVLAAGIVG\n");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("\n   EMBOSS An error in emma.c at line 233:\nMultiple alignments need at least two sequences\n"));
    }

    // B09 WP112y2: one name for -outseq and -dendoutfile is two streams on one file, both written from its start; the installed program closes the dendrogram last (measured on the installed emma)
    [Test]
    public void OneNameForAlignmentAndDendrogram_TheDendrogramIsWrittenOverTheAlignment()
    {
        var env = new EmbossRunEnvironment { ProcessId = 4711 };
        var apart = Run(["-sequence", "s.fa", "-outseq", "o.aln", "-dendoutfile", "o.dnd"], env);
        var shared = Run(["-sequence", "s.fa", "-outseq", "one", "-dendoutfile", "one"], env);

        string alignment = apart.Files["o.aln"], dendrogram = apart.Files["o.dnd"];
        Assert.That(shared.ExitCode, Is.EqualTo(0));
        Assert.That(alignment.Length, Is.GreaterThan(dendrogram.Length));
        Assert.That(shared.Files["one"], Is.EqualTo(dendrogram + alignment[dendrogram.Length..]));
    }

    [Test]
    public void DendrogramReuse_WithoutTheFileIsRefused()
    {
        var r = Run(["-sequence", "s.fa", "-outseq", "o.aln", "-dendoutfile", "o.dnd", "-dendreuse"]);
        Assert.That(r.ExitCode, Is.Not.EqualTo(0));
        Assert.That(r.Stderr, Does.Contain("dendfile"));
    }
}
