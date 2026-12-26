// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP111, F440, R15-11): <c>prettyplot</c> of EMBOSS 6.6.0. The byte-for-byte equality with the installed program on 320 runs is tested by <c>EmbossPrograms_Oracle_Tests</c> (SequenceFormats.Tests,
/// emboss_prog_prettyplot oracle); these tests lock values that can be checked by hand.
/// Alignment ACDE / ACDF / WCDE (protein, matrix EBLOSUM62), 4 residues per line, names cut to 5 characters, no numbers, no options text, consensus on:
/// the window is x from -(5 + 2) to 4 + 11 + 4 / 4 = 16; the data device is 960 wide, so the characters are scaled by 960 / ((4 + 5 + 1) * 1.5) = 64; a row is (64 + 3) * 0.3 = 20.1 high and the page 75 - 7 = 68,
/// so one row and the consensus fit a page: three files. Every row weighs 1, the plurality is 0.5 * 3 = 1.5:
/// a residue is in the consensus when the weights of the rows that score above 0 against it add to 1.5 or more.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class EmbossPrettyplot_Tests
{
    private static readonly EmbossRunEnvironment Env = new(new DateTime(2002, 11, 15, 3, 26, 53, DateTimeKind.Utc));
    private const string Alignment = ">a\nACDE\n>b\nACDF\n>c\nWCDE\n";

    private static EmbossRunResult Run(IEnumerable<string> args, string alignment = Alignment) =>
        EmbossPairwiseProgramRunner.Run("prettyplot", [.. args], new Dictionary<string, string> { ["in.fa"] = alignment }, Env);

    private static EmbossRunResult Plot(params string[] more) =>
        Run(["-sequences", "in.fa", "-residuesperline", "4", "-nolistoptions", "-nonumber", "-maxnamelen", "5", "-consensus", "-gsubtitle", "SUB", "-graph", "data", .. more]);

    [Test]
    public void DataDevice_OneFilePerRowThatFitsAPage_AndTheNamesOfTheFiles()
    {
        var r = Plot();
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Stdout, Is.EqualTo("Created prettyplot1.dat\nCreated prettyplot2.dat\nCreated prettyplot3.dat\n"));
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "prettyplot1.dat", "prettyplot2.dat", "prettyplot3.dat" }));
        });
    }

    [Test]
    public void DataDevice_FirstFile_HoldsTheTitleTheWindowAndTheSizeOfTheCharacters()
    {
        string[] lines = Plot().Files["prettyplot1.dat"].Split('\n');
        Assert.Multiple(() =>
        {
            Assert.That(lines[0], Is.EqualTo("##Maintitle Pretty plot of in.fa"));
            Assert.That(lines[1], Is.EqualTo("##Subtitle SUB"));
            Assert.That(lines[2], Is.EqualTo("##Graphic"));
            Assert.That(lines[3], Is.EqualTo("##Screen x1 -7.000000 y1 0.000000 x2 16.000000 y2 76.000000"));
            Assert.That(lines[4], Is.EqualTo("Text1 x1 -5.000000 y1 69.000000 colour 0 size 64.000000 a"));
        });
    }

    [Test]
    public void ConsensusColours_IdenticalToTheConsensusIsRed_NotSimilarIsBlack()
    {
        // column 1: A A W, the consensus is A (two of three, 2 >= 1.5); W scores -3 against A: black (0), the others red (1)
        // column 4: E F E: the consensus is E; F scores -3 against E: black
        var r = Plot();
        string second = r.Files["prettyplot2.dat"], third = r.Files["prettyplot3.dat"];
        Assert.Multiple(() =>
        {
            Assert.That(r.Files["prettyplot1.dat"], Does.Contain("Text2 x1 1.500000 y1 69.000000 colour 1 size 64.000000 A\n"));
            Assert.That(second, Does.Contain("Text2 x1 4.500000 y1 69.000000 colour 0 size 64.000000 F\n"));
            Assert.That(second, Does.Contain("Text2 x1 2.500000 y1 69.000000 colour 1 size 64.000000 C\n"));
            Assert.That(third, Does.Contain("Text2 x1 1.500000 y1 69.000000 colour 0 size 64.000000 W\n"));
            Assert.That(third, Does.Contain("Text2 x1 4.500000 y1 69.000000 colour 1 size 64.000000 E\n"));
        });
    }

    [Test]
    public void Consensus_IsWrittenUnderTheLastRow()
    {
        string third = Plot().Files["prettyplot3.dat"];
        Assert.Multiple(() =>
        {
            Assert.That(third, Does.Contain("Text1 x1 -5.000000 y1 28.799999 colour 0 size 64.000000 Conse\n"));
            foreach (var (x, residue) in new[] { ("1.500000", "A"), ("2.500000", "C"), ("3.500000", "D"), ("4.500000", "E") })
                Assert.That(third, Does.Contain($"Text2 x1 {x} y1 28.799999 colour 0 size 64.000000 {residue}\n"));
        });
    }

    [Test]
    public void Boxes_AreDrawnAroundTheResiduesThatMatchTheConsensus()
    {
        // row b: the box is open at the left of A (1.0), closed by the line under the F at 4.0 -> 5.0 (the top line of the next state)
        string second = Plot().Files["prettyplot2.dat"];
        Assert.Multiple(() =>
        {
            Assert.That(second, Does.Contain("Line x1 1.000000 y1 58.950001 x2 1.000000 y2 79.050003 colour 0\n"));
            Assert.That(second, Does.Contain("Line x1 4.000000 y1 79.050003 x2 5.000000 y2 79.050003 colour 0\n"));
        });
    }

    [Test]
    public void NullDevice_DrawsNothingButTheFillWarning()
    {
        var r = Run(["-sequences", "in.fa", "-boxcol", "-graph", "none"]);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Stdout, Is.Empty);
            Assert.That(r.Files, Is.Empty);
            Assert.That(r.Stderr, Does.Contain("Driver does not support hardware solid fills"));
        });
    }

    [Test]
    public void BadValues_AreReportedAsTheProgramReportsThem()
    {
        var alt = Run(["-sequences", "in.fa", "-alternative", "4", "-graph", "data"]);
        var pair = Run(["-sequences", "in.fa", "-pair", "1.5,1.0", "-graph", "data"]);
        var shade = Run(["-sequences", "in.fa", "-shade", "BPL", "-graph", "data"]);
        Assert.Multiple(() =>
        {
            Assert.That(alt.ExitCode, Is.EqualTo(1));
            Assert.That(alt.Stderr, Does.Contain("Error: '4' is not a valid menu option\nAccepted short codes are: 0,1,2,3\nError: Bad menu option '4'\nDied: prettyplot terminated: Bad value for '-alternative' with -auto defined"));
            Assert.That(pair.Stderr, Does.Contain("Error: Bad array value, expected 3 values, found 2\nError: Invalid array value '1.5,1.0', please try again"));
            Assert.That(shade.Stderr, Does.Contain("Error: String does not match pattern '^([BPLW]{4})?$'"));
        });
    }

    [Test]
    public void ZeroResiduesPerLine_IsRefused_TheProgramDividesByZero()
    {
        Assert.Throws<InvalidOperationException>(() => Run(["-sequences", "in.fa", "-residuesperline", "0", "-graph", "data"]));
    }

    [Test]
    public void PlplotDevice_WithoutTheHersheyFontFiles_NamesTheOwnerDecision()
    {
        // B09 WP112c: the plplot devices are ported; the Hershey font files are third-party data (owner decision O-16) that the files of the run must hold
        var e = Assert.Throws<NotSupportedException>(() => Run(["-sequences", "in.fa", "-graph", "png"]));
        Assert.That(e!.Message, Does.Contain("O-16"));
    }
}
