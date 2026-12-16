// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossRepeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossRepeats.Tools;

namespace Seqeron.Mcp.EmbossRepeats.Tests;

/// <summary>B09 WP112r (F462 - F464): the command-line tool of the EMBOSS programs that had only a library API; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
[TestFixture]
public class EmbossCommandToolTests
{
    [Test]
    public void Command_RunsTheProgram_WritesWhatTheInstalledProgramWrites()
    {
        var r = EmbossRepeatsTools.EmbossTandemCommand("etandem", ["-sequence", "asis::ACGTACGTACGTACGTACGTACGTACGTACGTACGT", "-minrepeat", "4", "-maxrepeat", "4", "-rformat", "excel", "-outfile", "stdout"]);
        Assert.That(r.Text, Is.EqualTo("SeqName\tStart\tEnd\tScore\tStrand\tSize\tCount\tIdentity\tConsensus\nasis\t1\t36\t32\t+\t4\t9\t100.0\tacgt\n"));
    }

    [Test]
    public void Command_UnknownQualifier_FailsWithTheMessageOfTheInstalledProgram()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossRepeatsTools.EmbossTandemCommand("etandem", ["-sequence", "asis::ACGT", "-nosuchqualifier"]));
        Assert.That(e!.Message, Does.Contain("Unknown qualifier -nosuchqualifier"));
    }

    [Test]
    public void Command_ProgramOutsideTheList_IsRefused()
    {
        Assert.Throws<ArgumentException>(() => EmbossRepeatsTools.EmbossTandemCommand("needle", ["-auto"]));
    }
}
