// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tests;

/// <summary>B09 WP112r2 (F466 - F467): the command-line tool of the pairwise aligners; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
[TestFixture]
public class EmbossCommandToolTests
{
    [Test]
    public void Needle_FastaAlignment_IsWhatTheInstalledProgramWrites()
    {
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("needle", ["asis::ACGTACGTACGTACGGT", "asis::ACGTTCGTACGGT", "-aformat", "fasta", "-outfile", "stdout"]);
        Assert.That(r.Text, Is.EqualTo(">asis\nACGTACGTACGTACGGT\n>asis\n----ACGTTCGTACGGT\n"));
    }

    [Test]
    public void Stretcher_FastaAlignment_IsWhatTheInstalledProgramWrites()
    {
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("stretcher", ["asis::ACGTACGTAC", "asis::ACGTTCGTAC", "-aformat", "fasta", "-outfile", "stdout"]);
        Assert.That(r.Text, Is.EqualTo(">asis\nACGTACGTAC\n>asis\nACGTTCGTAC\n"));
    }

    [Test]
    public void Needleall_ScoreBelowMinimum_GoesToTheErrorFile()
    {
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("needleall", ["asis::ACGTACGTACGTACGGT", "asis::ACGTTCGTACGGT", "-minscore", "99", "-aformat", "score", "-outfile", "stdout", "-errfile", "err.txt"]);
        Assert.That(r.Files["err.txt"], Is.EqualTo("Alignment score (56.0) is less than minimum score(99.0) for sequences asis vs asis\n"));
    }

    [Test]
    public void Command_UnknownQualifier_FailsWithTheMessageOfTheInstalledProgram()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("water", ["asis::ACGT", "asis::ACGT", "-nosuchqualifier"]));
        Assert.That(e!.Message, Does.Contain("Unknown qualifier -nosuchqualifier"));
    }

    [Test]
    public void Command_ProgramOutsideTheList_IsRefused()
    {
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("etandem", ["-auto"]));
    }
}
