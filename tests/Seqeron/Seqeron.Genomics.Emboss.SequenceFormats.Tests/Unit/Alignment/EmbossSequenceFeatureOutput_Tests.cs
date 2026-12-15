// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The <c>-feature</c> option of <c>skipseq</c>, <c>splitter</c>, <c>maskambignuc</c> and <c>maskambigprot</c> (B09 WP112d, F452): the feature table of every sequence is written by the feature output of the sequence output
/// (<c>-offormat</c>, <c>-ofname</c>, <c>-ofdirectory</c>, <c>-ufo</c>). The texts are the output of the installed EMBOSS 6.6.0 programs on the small GenBank file below (the date of the GFF header is masked: it is the clock of the run);
/// the sets <c>skipseq.features</c>, <c>splitter.features</c>, <c>maskambignuc.features</c> and <c>maskambigprot.features</c> (EmbossPrograms_Oracle_Tests) compare 1560 runs byte for byte.
/// </summary>
[TestFixture]
public class EmbossSequenceFeatureOutput_Tests
{
    private const string Input =
        "LOCUS       SEQA                      24 bp    DNA     linear   UNC 01-JAN-2000\n" +
        "DEFINITION  first.\n" +
        "FEATURES             Location/Qualifiers\n" +
        "     gene            3..10\n" +
        "                     /gene=\"g1\"\n" +
        "     CDS             join(2..5,12..20)\n" +
        "                     /note=\"n1\"\n" +
        "ORIGIN\n" +
        "        1 acgtacgtac gtacgtacgt acgt\n" +
        "//\n" +
        "LOCUS       SEQB                      12 bp    DNA     linear   UNC 01-JAN-2000\n" +
        "DEFINITION  second.\n" +
        "FEATURES             Location/Qualifiers\n" +
        "     misc_feature    4..9\n" +
        "                     /note=\"x\"\n" +
        "ORIGIN\n" +
        "        1 aaccggttaa cc\n" +
        "//\n";

    private static EmbossRunResult Run(string program, params string[] args)
    {
        var files = new Dictionary<string, string> { ["in.gb"] = Input };
        var clock = new EmbossRunEnvironment(new DateTime(2001, 7, 20, 9, 30, 34, DateTimeKind.Utc), null, null);
        var r = EmbossProgramRunner.Run(program, ["-sequence", "in.gb", .. args], files, clock);
        return r;
    }

    private static string Masked(string text) => Regex.Replace(text, "#!Date [0-9-]+", "#!Date X");

    [Test]
    public void Skipseq_Feature_WritesTheFeatureTableOfTheSequencesWritten()
    {
        var r = Run("skipseq", "-skip", "1", "-feature", "-outseq", "fasta::q");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Files["q"], Is.EqualTo(">SEQB second.\naaccggttaacc\n"));
        Assert.That(Masked(r.Files["q.gff"]), Is.EqualTo(
            "##gff-version 3\n##sequence-region SEQB 1 12\n#!Date X\n#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\n" +
            "SEQB\tEMBL\tsequence_feature\t4\t9\t.\t+\t.\tID=SEQB.1;note=x\n"));
    }

    [Test]
    public void Skipseq_FeatureInEmblFormat_NamesTheFileAfterTheSequenceOutput()
    {
        var r = Run("skipseq", "-skip", "1", "-feature", "-offormat", "embl", "-outseq", "fasta::q");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "q", "q.embl" }));
    }

    [Test]
    public void Skipseq_WithoutFeature_WritesNoFeatureFile()
    {
        var r = Run("skipseq", "-skip", "1", "-outseq", "fasta::q");
        Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "q" }));
    }

    [Test]
    public void Skipseq_UnknownFeatureFormat_IsWrittenAsGffAfterTheTwoMessages()
    {
        var r = Run("skipseq", "-skip", "1", "-feature", "-offormat", "zzz", "-outseq", "fasta::q");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stderr, Is.EqualTo(
            "Error: unknown output feature format 'zzz' will write as gff3 instead\n\nError: unknown output feature format 'zzz' will write as gff instead\n\n"));
        Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "q", "q.zzz" }));              // the file is named with the format as typed
        Assert.That(Masked(r.Files["q.zzz"]), Does.StartWith("##gff-version 3\n"));
    }

    [Test]
    public void Skipseq_SequenceOutputIsADirectory_Dies()
    {
        var files = new Dictionary<string, string> { ["in.gb"] = Input, ["sub/keep"] = "x" };
        var r = EmbossProgramRunner.Run("skipseq", ["-sequence", "in.gb", "-skip", "1", "-feature", "-outseq", "fasta::sub/"], files, new EmbossRunEnvironment());
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo(
            "Warning: Failed to open output file 'sub/' in directory '' error:21 'Is a directory'\nError: failed to open filename 'sub/'\nError: Unable to write sequence to 'fasta::sub/'\nDied: skipseq terminated: Bad value for '-outseq' with -auto defined\n"));
    }

    [Test]
    public void Splitter_Feature_MovesTheFeaturesToTheStartOfEveryPieceWithUnsignedPositions()
    {
        var r = Run("splitter", "-feature", "-size", "10", "-overlap", "2", "-outseq", "fasta::q");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        const string head = "#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\n";
        Assert.That(Masked(r.Files["q.gff"]), Is.EqualTo(
            "##gff-version 3\n##sequence-region SEQA_1-10 1 10\n#!Date X\n" + head +
            "SEQA_1-10\tEMBL\tgene\t3\t10\t.\t+\t.\tID=SEQA_1-10.1;gene=g1\n" +
            "SEQA_1-10\tEMBL\tbiological_region\t2\t10\t.\t+\t0\tID=SEQA_1-10.2;featflags=type:CDS,end_after:true;note=n1\n" +
            "SEQA_1-10\tEMBL\tCDS\t2\t5\t.\t+\t0\tParent=SEQA_1-10.2\n" +
            "SEQA_1-10\tEMBL\tCDS\t12\t20\t.\t+\t0\tParent=SEQA_1-10.2\n" +
            "##gff-version 3\n##sequence-region SEQA_9-18 1 4294967291\n#!Date X\n" + head +
            "SEQA_9-18\tEMBL\tgene\t-5\t2\t.\t+\t.\tID=SEQA_9-18.1;gene=g1\n" +
            "SEQA_9-18\tEMBL\tbiological_region\t-6\t12\t.\t+\t0\tID=SEQA_9-18.2;featflags=type:CDS;note=n1\n" +
            "SEQA_9-18\tEMBL\tCDS\t2\t5\t.\t+\t0\tParent=SEQA_9-18.2\n" +
            "SEQA_9-18\tEMBL\tCDS\t12\t20\t.\t+\t0\tParent=SEQA_9-18.2\n" +
            "##gff-version 3\n##sequence-region SEQA_17-24 1 4294967282\n#!Date X\n" + head +
            "SEQA_17-24\tEMBL\tbiological_region\t-14\t4\t.\t+\t0\tID=SEQA_17-24.2;featflags=type:CDS;note=n1\n" +
            "SEQA_17-24\tEMBL\tCDS\t2\t5\t.\t+\t0\tParent=SEQA_17-24.2\n" +
            "SEQA_17-24\tEMBL\tCDS\t12\t20\t.\t+\t0\tParent=SEQA_17-24.2\n" +
            "##gff-version 3\n##sequence-region SEQB_1-10 1 9\n#!Date X\n" + head +
            "SEQB_1-10\tEMBL\tsequence_feature\t4\t9\t.\t+\t.\tID=SEQB_1-10.1;note=x\n" +
            "##gff-version 3\n##sequence-region SEQB_9-12 1 4294967292\n#!Date X\n" + head +
            "SEQB_9-12\tEMBL\tsequence_feature\t-4\t1\t.\t+\t.\tID=SEQB_9-12.1;note=x\n"));
    }

    [Test]
    public void MaskambigNuc_FeatureInEmblSequenceFormat_KeepsTheFeaturesInTheSequenceFile()
    {
        var r = Run("maskambignuc", "-feature", "-osformat", "embl", "-outseq", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Files, Is.Empty);
        Assert.That(r.Stdout, Does.Contain("FT   gene            3..10\nFT                   /gene=\"g1\"\nFT   CDS             join(2..5,12..20)\nFT                   /note=\"n1\"\n"));
        Assert.That(r.Stdout, Does.Contain("FT   misc_feature    4..9\nFT                   /note=\"x\"\n"));
    }
}
