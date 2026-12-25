// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossMotifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossMotifs.Tools;

namespace Seqeron.Mcp.EmbossMotifs.Tests;

/// <summary>B09 WP112r2 (F468): the command-line tool of the pattern programs; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
[TestFixture]
public class EmbossPatternCommandToolTests
{
    private const string Dna = ">s1 desc\nACGTGAATTCACGTACGTGAATTCAA\n";

    [Test]
    public void Fuzznuc_ExcelReport_IsWhatTheInstalledProgramWrites()
    {
        var r = EmbossMotifsTools.EmbossPatternCommand("fuzznuc", ["a.fa", "-pattern", "GAATTC", "-rformat", "excel", "-outfile", "stdout"], new Dictionary<string, string> { ["a.fa"] = Dna });
        Assert.That(r.Text, Is.EqualTo("SeqName\tStart\tEnd\tScore\tStrand\tPattern\tMismatch\ns1\t5\t10\t6\t+\tpattern:GAATTC\t.\ns1\t19\t24\t6\t+\tpattern:GAATTC\t.\n"));
    }

    [Test]
    public void Fuzzpro_FoundSite_IsInTheReport()
    {
        var r = EmbossMotifsTools.EmbossPatternCommand("fuzzpro", ["asis::MKVLAAGIVGLLLAQ", "-pattern", "L-L-x-Q", "-rformat", "excel", "-outfile", "stdout"]);
        Assert.That(r.Text, Is.EqualTo("SeqName\tStart\tEnd\tScore\tStrand\tPattern\tMismatch\nasis\t12\t15\t4\t+\tpattern:L-L-x-Q\t.\n"));
    }

    [Test]
    public void Command_UnknownQualifier_FailsWithTheMessageOfTheInstalledProgram()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossMotifsTools.EmbossPatternCommand("fuzztran", ["asis::ACGT", "-pattern", "M", "-nosuchqualifier"]));
        Assert.That(e!.Message, Does.Contain("Unknown qualifier -nosuchqualifier"));
    }

    [Test]
    public void Command_ProgramOutsideTheList_IsRefused()
    {
        Assert.Throws<ArgumentException>(() => EmbossMotifsTools.EmbossPatternCommand("etandem", ["-auto"]));
    }

    // B09 WP113e: a database of a server in .embossrc; the reply for the address the program asks for is the caller's
    private static readonly Dictionary<string, string> ServerDatabase = new() { [".embossrc"] = "DBNAME mydb [\n  type: \"N\"\n  format: \"fasta\"\n  method: \"url\"\n  url: \"http://db.example.test/entry?id=%s\"\n]\n" };

    private static readonly Dictionary<string, string?> ServerReply = new() { ["http://db.example.test:80/entry?id=x1"] = "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\n\r\n>x1 one\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n" };

    [Test]
    public void Command_DatabaseOfAServer_IsReadFromTheReplyOfTheCaller()
    {
        var r = EmbossMotifsTools.EmbossPatternCommand("fuzznuc", ["mydb:x1", "-pattern", "GTACGTACGTACGTACGTACGTACGTACGTACGT", "-rformat", "excel", "-outfile", "stdout"], ServerDatabase, ServerReply);
        Assert.That(r.Text, Is.EqualTo("SeqName\tStart\tEnd\tScore\tStrand\tPattern\tMismatch\nx1\t3\t36\t34\t+\tpattern:GTACGTACGTACGTACGTACGTACGTACGTACGT\t.\n"));
        var e = Assert.Throws<ArgumentException>(() => EmbossMotifsTools.EmbossPatternCommand("fuzznuc", ["mydb:x1", "-pattern", "GTACGTACGTACGTACGTACGTACGTACGTACGT", "-rformat", "excel", "-outfile", "stdout"], ServerDatabase));
        Assert.That(e!.Message, Does.Contain("http://db.example.test:80/entry?id=x1"));
    }
}
