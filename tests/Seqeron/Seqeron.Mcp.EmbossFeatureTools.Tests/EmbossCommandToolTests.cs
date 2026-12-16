// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossFeatureTools, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossFeatureTools.Tools;

namespace Seqeron.Mcp.EmbossFeatureTools.Tests;

/// <summary>B09 WP112r (F462 - F464): the command-line tool of the EMBOSS programs that had only a library API; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
[TestFixture]
public class EmbossCommandToolTests
{
    [Test]
    public void Command_RunsTheProgram_WritesWhatTheInstalledProgramWrites()
    {
        var r = EmbossFeatureToolsTools.EmbossFeatureCommand("maskfeat", ["-sequence", "e.embl", "-type", "gene", "-outseq", "stdout"], new Dictionary<string, string> { ["e.embl"] = "ID   X1; SV 1; linear; genomic DNA; STD; UNC; 20 BP.\nXX\nAC   X1;\nXX\nFH   Key             Location/Qualifiers\nFH\nFT   gene            3..10\nFT                   /gene=\"abc\"\nXX\nSQ   Sequence 20 BP; 6 A; 5 C; 5 G; 4 T; 0 other;\n     acgtacgtac gtacgtacgt                                              20\n//\n" });
        Assert.That(r.Text, Is.EqualTo(">X1 X1.1\nacNNNNNNNNgtacgtacgt\n"));
    }

    [Test]
    public void Command_UnknownQualifier_FailsWithTheMessageOfTheInstalledProgram()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossFeatureToolsTools.EmbossFeatureCommand("maskfeat", ["-sequence", "asis::ACGT", "-nosuchqualifier"]));
        Assert.That(e!.Message, Does.Contain("Unknown qualifier -nosuchqualifier"));
    }

    [Test]
    public void Command_ProgramOutsideTheList_IsRefused()
    {
        Assert.Throws<ArgumentException>(() => EmbossFeatureToolsTools.EmbossFeatureCommand("needle", ["-auto"]));
    }
}
