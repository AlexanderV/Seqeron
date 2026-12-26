// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossSequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossSequenceFormats.Tools;

namespace Seqeron.Mcp.EmbossSequenceFormats.Tests;

/// <summary>B09 WP112r (F462 - F464): the command-line tool of the EMBOSS programs that had only a library API; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
[TestFixture]
public class EmbossCommandToolTests
{
    [Test]
    public void Command_RunsTheProgram_WritesWhatTheInstalledProgramWrites()
    {
        var r = EmbossSequenceFormatsTools.EmbossRetrievalCommand("seqret", ["-sequence", "asis::ACGTACGTAC", "-outseq", "stdout"]);
        Assert.That(r.Text, Is.EqualTo(">asis\nACGTACGTAC\n"));
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void Command_UnknownQualifier_FailsWithTheMessageOfTheInstalledProgram()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossSequenceFormatsTools.EmbossRetrievalCommand("seqret", ["-sequence", "asis::ACGT", "-nosuchqualifier"]));
        Assert.That(e!.Message, Does.Contain("Unknown qualifier -nosuchqualifier"));
    }

    // B09 WP113e: the server of a database is the caller's: the tool gets the reply for the address the program asks for
    private const string UrlDatabase = "DBNAME mydb [\n  type: \"N\"\n  format: \"fasta\"\n  method: \"url\"\n  url: \"http://db.example.test/entry?id=%s\"\n]\n";

    [Test]
    public void Command_DatabaseOfAServer_IsReadFromTheReplyOfTheCaller()
    {
        var files = new Dictionary<string, string> { [".embossrc"] = UrlDatabase };
        var replies = new Dictionary<string, string?> { ["http://db.example.test:80/entry?id=x1"] = "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\n\r\n>x1 one\nACGTACGTAC\n" };
        var r = EmbossSequenceFormatsTools.EmbossRetrievalCommand("seqret", ["-sequence", "mydb:x1", "-outseq", "stdout"], files, replies);
        Assert.That(r.Text, Is.EqualTo(">x1 one\nACGTACGTAC\n"));
    }

    [Test]
    public void Command_DatabaseOfAServerWithoutAReply_NamesTheAddress()
    {
        var files = new Dictionary<string, string> { [".embossrc"] = UrlDatabase };
        var e = Assert.Throws<ArgumentException>(() => EmbossSequenceFormatsTools.EmbossRetrievalCommand("seqret", ["-sequence", "mydb:x1", "-outseq", "stdout"], files));
        Assert.That(e!.Message, Does.Contain("http://db.example.test:80/entry?id=x1"));
    }

    // B09 WP113e (F636): server:database in the typed tool: the server and its cache file are the caller's; the expected text is what the installed seqret writes
    [Test]
    public void Seqret_ServerAndDatabase_ReadsTheCacheFileOfTheServer()
    {
        var files = new Dictionary<string, string>
        {
            [".embossdata/server.mysrv"] = "# server.mysrv 2026-01-01 10:00:00\nDBNAME genes [ type: \"N\" method: \"direct\" format: \"fasta\" directory: \".\" filename: \"n.fa\" ]\n",
            ["n.fa"] = ">x1 one\nACGTACGTAC\n",
        };
        var r = EmbossSequenceFormatsTools.Seqret("x", sequenceValue: "mysrv:genes:x1", files: files, definitions: "SERVER mysrv [ type: \"N\" method: \"direct\" format: \"fasta\" ]\n");
        Assert.That(r.Sequences, Is.EqualTo(1));
        Assert.That(r.SequenceText, Is.EqualTo(">x1 one\nACGTACGTAC\n"));
    }

    [Test]
    public void Command_ProgramOutsideTheList_IsRefused()
    {
        Assert.Throws<ArgumentException>(() => EmbossSequenceFormatsTools.EmbossRetrievalCommand("needle", ["-auto"]));
    }
}
