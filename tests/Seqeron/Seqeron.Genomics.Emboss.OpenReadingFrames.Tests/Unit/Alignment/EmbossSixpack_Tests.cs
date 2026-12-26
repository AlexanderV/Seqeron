// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.OpenReadingFrames, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.OpenReadingFrames;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP112, F441, R15-12): <c>sixpack</c> of EMBOSS 6.6.0. The byte-for-byte equality with the installed program on 400 runs is tested by <c>EmbossPrograms_Oracle_Tests</c> (SequenceFormats.Tests,
/// emboss_prog_sixpack oracle); these tests lock values that can be checked by hand on the sequence ATGAAATAGCCC (12 bases, standard code):
/// frame 1 reads ATG AAA TAG CCC = M K * P, frame 2 TGA AAT AGC CC. = * N S P (the incomplete last codon CCN is P), frame 3 GAA ATA GCC C.. = E I A X,
/// the reverse complement GGGCTATTTCAT gives frames 4 (GGG CTA TTT CAT = G L F H), 5 (GGC TAT TTC AT. = G Y F X) and 6 (GCT ATT TCA T.. = A I S X).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class EmbossSixpack_Tests
{
    private static readonly EmbossRunEnvironment Env = new(new DateTime(2002, 11, 15, 3, 26, 53, DateTimeKind.Utc));
    private const string Sequence = ">s1 demo\nATGAAATAGCCC\n";

    private static EmbossRunResult Run(params string[] args) =>
        EmbossOrfProgramRunner.Run("sixpack", ["-sequence", "in.fa", .. args], new Dictionary<string, string> { ["in.fa"] = Sequence }, Env);

    [Test]
    public void Report_ShowsTheThreeForwardFramesAboveTheSequenceAndTheReverseFramesBelowIt()
    {
        var r = Run("-outfile", "stdout", "-outseq", "orfs.out");
        string[] lines = r.Stdout.Split('\n');
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(lines[0], Is.EqualTo("s1"));
            Assert.That(lines[1], Is.EqualTo("demo"));
            Assert.That(lines[4], Is.EqualTo("          M  K  *  P                                                     F1"));
            Assert.That(lines[5], Is.EqualTo("           *  N  S  P                                                    F2"));
            Assert.That(lines[6], Is.EqualTo("            E  I  A  X                                                   F3"));
            Assert.That(lines[7], Is.EqualTo("        1 ATGAAATAGCCC 12"));
            Assert.That(lines[9], Is.EqualTo("        1 TACTTTATCGGG 12"));
            Assert.That(lines[10], Is.EqualTo("           X  F  Y  G                                                    F6"));
            Assert.That(lines[11], Is.EqualTo("          X  S  I  A                                                     F5"));
            Assert.That(lines[12], Is.EqualTo("            H  F  L  G                                                   F4"));
        });
    }

    [Test]
    public void Report_CountsTheOrfsOfEveryFrame_AndTheOrfsAreInTheFileOfOutseq()
    {
        var r = Run("-outfile", "stdout", "-outseq", "orfs.out");
        string orfs = r.Files["orfs.out"];
        Assert.Multiple(() =>
        {
            Assert.That(r.Stdout, Does.Contain("Minimum size of ORFs : 1\n"));
            Assert.That(r.Stdout, Does.Contain("Total ORFs :     7\n"));
            // frame 1: MK before the stop, then P (the last codon); the ORFs of the other frames are one each
            Assert.That(orfs, Does.Contain(">s1_1_ORF1  Translation of s1 in frame 1, ORF 1, threshold 1, 2aa\nMK\n"));
            Assert.That(orfs, Does.Contain(">s1_1_ORF2  Translation of s1 in frame 1, ORF 2, threshold 1, 1aa\nP\n"));
            Assert.That(orfs, Does.Contain(">s1_2_ORF1  Translation of s1 in frame 2, ORF 1, threshold 1, 3aa\nNSP\n"));
            Assert.That(orfs, Does.Contain(">s1_6_ORF1  Translation of s1 in frame 6, ORF 1, threshold 1, 4aa\nGYFX\n"));
        });
    }

    [Test]
    public void OrfMinSize_KeepsTheFirstAndTheLastOrfWhenShort_AndDropsEveryShortOrfWithoutThem()
    {
        var kept = Run("-orfminsize", "3", "-outfile", "stdout", "-outseq", "orfs.out");
        var dropped = Run("-orfminsize", "3", "-nofirstorf", "-nolastorf", "-outfile", "stdout", "-outseq", "orfs.out");
        Assert.Multiple(() =>
        {
            Assert.That(kept.Stdout, Does.Contain("Minimum size of ORFs : 3\n").And.Contain("Total ORFs :     7\n"));
            Assert.That(kept.Files["orfs.out"], Does.Contain("threshold 3, 2aa\nMK\n"), "MK is the first ORF of frame 1: kept although shorter than 3");
            // no ORF of the sequence is both at least 3 residues long and closed by a stop (frame 1: MK stop P; the other frames end without a stop)
            Assert.That(dropped.Stdout, Does.Contain("Total ORFs :     0\n"));
            Assert.That(dropped.Files["orfs.out"], Is.Empty);
        });
    }

    [Test]
    public void NoReverse_ShowsOnlyTheForwardFrames()
    {
        var r = Run("-noreverse", "-outfile", "stdout", "-outseq", "orfs.out");
        Assert.Multiple(() =>
        {
            Assert.That(r.Stdout, Does.Contain("F1\n").And.Contain("F3\n"));
            Assert.That(r.Stdout, Does.Not.Contain("F4").And.Not.Contain("TACTTTATCGGG"));
        });
    }

    [Test]
    public void Uppercase_RangeOfALowerCaseSequence_IsPutInUpperCase()
    {
        var r = EmbossOrfProgramRunner.Run("sixpack", ["-sequence", "in.fa", "-uppercase", "2-4", "-noreverse", "-outfile", "stdout", "-outseq", "orfs.out"],
            new Dictionary<string, string> { ["in.fa"] = ">s1 demo\natgaaatagccc\n" }, Env);
        Assert.That(r.Stdout, Does.Contain("1 aTGAaatagccc 12\n"));
    }

    [Test]
    public void BadRange_IsRefusedWithTheMessageOfTheLibrary()
    {
        var r = Run("-uppercase", "5-3", "-outfile", "stdout", "-outseq", "orfs.out");
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(1));
            Assert.That(r.Stderr, Does.Contain("Bad range specification '5-3'"));
            Assert.That(r.Stderr, Does.Contain("Died: sixpack terminated: Bad value for '-uppercase' with -auto defined"));
        });
    }

    [Test]
    public void MitochondrialCode_ChangesTheStop()
    {
        // AGA is a stop of the vertebrate mitochondrial code (table 2) and R of the standard code
        var standard = EmbossOrfProgramRunner.Run("sixpack", ["-sequence", "in.fa", "-noreverse", "-outfile", "stdout", "-outseq", "orfs.out"], new Dictionary<string, string> { ["in.fa"] = ">a\nAGAAGA\n" }, Env);
        var mito = EmbossOrfProgramRunner.Run("sixpack", ["-sequence", "in.fa", "-table", "2", "-noreverse", "-outfile", "stdout", "-outseq", "orfs.out"], new Dictionary<string, string> { ["in.fa"] = ">a\nAGAAGA\n" }, Env);
        Assert.Multiple(() =>
        {
            Assert.That(standard.Stdout, Does.Contain("R  R"));
            Assert.That(mito.Stdout, Does.Contain("*  *"));
        });
    }
}
