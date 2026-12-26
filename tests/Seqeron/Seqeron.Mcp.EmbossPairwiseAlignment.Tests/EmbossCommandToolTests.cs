// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tests;

/// <summary>B09 WP112r2 (F466 - F467), WP112r4 (F471 - F475): the command-line tool of the pairwise aligners and of diffseq, distmat, dotmatcher, est2genome and megamerger; the expected texts are what the installed EMBOSS 6.6.0 programs print.</summary>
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

    private const string FirstDna = ">s1 first\nACGTTGCATGCCGATATCGGCTAGCTAGGCTTACGATCGGATTAGCCATGCAAGTC\n";
    private const string SecondDna = ">s2 second\nCCGATATCGGCTAGCTAGGCTTACGATCGGATTAGCCATGCAAGTCGGGATTTACCA\n";

    [Test]
    public void Megamerger_ReportAndMergedSequence_AreWhatTheInstalledProgramWrites()
    {
        var files = new Dictionary<string, string> { ["a.fa"] = FirstDna, ["b.fa"] = SecondDna };
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("megamerger", ["a.fa", "b.fa", "-wordsize", "10", "-outseq", "m.fa", "-outfile", "stdout"], files);
        Assert.That(r.Text, Is.EqualTo("# Report of megamerger of: s1 and s2\n\ns1 overlap starts at 11\ns2 overlap starts at 1\n\nUsing s1 1-10 as the initial sequence\n\nMatching region s1 11-56 : s2 1-46\nLength of match: 46\n\ns1 overlap ends at 56\ns2 overlap ends at 46\n\nUsing s2 47-57 as the final sequence\n\n"));
        Assert.That(r.Files["m.fa"], Is.EqualTo(">s1 first\nacgttgcatgccgatatcggctagctaggcttacgatcggattagccatgcaagtcggga\ntttacca\n"));
    }

    [Test]
    public void Diffseq_FeatureOutputs_AreWhatTheInstalledProgramWrites()
    {
        var files = new Dictionary<string, string> { ["a.fa"] = FirstDna, ["c.fa"] = ">s2 second\nACGTTGCATGCAGATATCGGCTAGCTAGG\n" };
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("diffseq", ["a.fa", "c.fa", "-wordsize", "8", "-rformat3", "excel", "-outfile", "stdout", "-aoutfeat", "o1.gff", "-boutfeat", "o2.gff"], files);
        Assert.That(r.Text, Is.EqualTo("SeqName\tStart\tEnd\tScore\tStrand\tstart\tend\tlength\tname\tsequence\tfirst_feature\tsecond_feature\ns1\t12\t12\t0.000\t+\t12\t12\t1\ts2\tA\t.\t.\n"));
        Assert.That(r.Files["o1.gff"], Does.EndWith("s1\tdiffseq\tsequence_conflict\t12\t12\t1\t+\t.\tID=s1.1;note=SNP in s2;replace=A\n"));
        Assert.That(r.Files["o2.gff"], Does.EndWith("s2\tdiffseq\tsequence_conflict\t12\t12\t1\t+\t.\tID=s2.1;note=SNP in s1;replace=C\n"));
    }

    [Test]
    public void Distmat_JukesCantorMatrix_IsWhatTheInstalledProgramWrites()
    {
        var files = new Dictionary<string, string> { ["al.fa"] = ">x1\nACGTACGTACGTACGTAAC\n>x2\nACGTACGTACCTACGTAAC\n>x3\nACGAACGTACGTACGTATC\n" };
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("distmat", ["al.fa", "-nucmethod", "1", "-outfile", "stdout"], files);
        Assert.That(r.Text, Is.EqualTo("Distance Matrix\n---------------\n\nUsing the Jukes-Cantor correction method\nUsing base positions 123 in the codon\nGap weighting is 0.000000\n\n\t    1\t    2\t    3\n\t  0.00\t  5.46\t 11.34\t\tx1 1\n\t\t  0.00\t 17.73\t\tx2 2\n\t\t\t  0.00\t\tx3 3\n"));
    }

    [Test]
    public void Distmat_PositionOutsideTheMenu_FailsWithTheFatalOfTheProgram()
    {
        var files = new Dictionary<string, string> { ["al.fa"] = ">x1\nACGTACGT\n>x2\nACGTACCT\n" };
        var e = Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("distmat", ["al.fa", "-position", "7", "-outfile", "stdout"], files));
        Assert.That(e!.Message, Does.Contain("Choose base positions 1, 2, 3, 12, or 123"));
    }

    [Test]
    public void Distmat_UndefinedBehaviourOfTheReference_IsRefused()
    {
        // Tajima-Nei with a codon position reads beyond the buffers of the program: no defined result
        var files = new Dictionary<string, string> { ["al.fa"] = ">x1\nACGTACGTACGT\n>x2\nACGTACCTACGT\n" };
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("distmat", ["al.fa", "-nucmethod", "4", "-position", "12", "-outfile", "stdout"], files));
    }

    [Test]
    public void Dotmatcher_DataGraph_IsWhatTheInstalledProgramWrites()
    {
        var files = new Dictionary<string, string> { ["a.fa"] = FirstDna, ["c.fa"] = ">s2 second\nACGTTGCATGCAGATATCGGCTAGCTAGG\n" };
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("dotmatcher", ["a.fa", "c.fa", "-windowsize", "8", "-threshold", "12", "-graph", "data"], files);
        Assert.That(r.Text, Is.EqualTo("Created dotmatcher1.dat\n"));
        string dat = r.Files["dotmatcher1.dat"];
        Assert.That(dat, Does.StartWith("##Maintitle Dotmatcher: fasta::a.fa:s1 vs fasta::c.fa:s2\n##Subtitle (windowsize = 8, threshold = 12.00  "));
        Assert.That(dat, Does.Contain("##Screen x1 -8.400001 y1 -8.400001 x2 84.000000 y2 64.400002\nText2 x1 14.500000 y1 -4.200000 colour 0 size 1.000000 s1\n"));
        Assert.That(dat, Does.Contain("Line x1 1.000000 y1 1.000000 x2 29.000000 y2 29.000000 colour 0\nLine x1 16.000000 y1 20.000000 x2 27.000000 y2 31.000000 colour 0\n"));
        Assert.That(dat, Does.Contain("Rectangle x1 0.000000 y1 0.000000 x2 29.000000 y2 56.000000 colour 0\n"));
    }

    [Test]
    public void Dotmatcher_PlplotDevice_IsRefused()
    {
        var files = new Dictionary<string, string> { ["a.fa"] = FirstDna, ["c.fa"] = ">s2 second\nACGTTGCATGCAGATATCGGCTAGCTAGG\n" };
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("dotmatcher", ["a.fa", "c.fa", "-graph", "png"], files));
    }

    [Test]
    public void Est2genome_ExonSpanAndSegments_AreWhatTheInstalledProgramWrites()
    {
        var files = new Dictionary<string, string>
        {
            ["g.fa"] = ">gen\nACGTACGTAGCTAGCTAGGATCCGATCGATCGGGTTTAAACCCGGGATATATCGCGCGATTAGCGATCGATCCCGATAGGGGATATTTAGGCTAGCTAGCTGATCGATCGTAGCTAGCTAG\n",
            ["e.fa"] = ">est1\nGCTAGCTAGGATCCGATCGATCGGGTTTAAACCCGGGATATATAGCGATCGATCCCGATAGGGGATATTT\n",
        };
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("est2genome", ["e.fa", "g.fa", "-outfile", "stdout"], files);
        Assert.That(r.Text, Is.EqualTo("Note Best alignment is between forward est and forward genome, and splice sites imply forward gene\nExon        52  88.6    10    88 gen              1    70 est1          \n\nSpan        52  88.6    10    88 gen              1    70 est1          \n\nSegment     37 100.0    10    46 gen              1    37 est1          \nSegment      4 100.0    49    52 gen             38    41 est1          \nSegment      1 100.0    59    59 gen             42    42 est1          \nSegment     28 100.0    61    88 gen             43    70 est1          \n"));
    }

    [Test]
    public void Est2genome_AlignWithAWidthOfZero_IsRefused()
    {
        // the alignment loop of the original adds the width: it never ends, there is no result to reproduce
        var files = new Dictionary<string, string>
        {
            ["g.fa"] = ">gen\nACGTACGTAGCTAGCTAGGATCCGATCGATCGGGTTTAAACCCGGGATATATCGCGCGATTAGCGATCGATCCCGATAGGGGATATTTAGGCTAGCTAGCTGATCGATCGTAGCTAGCTAG\n",
            ["e.fa"] = ">est1\nGCTAGCTAGGATCCGATCGATCGGGTTTAAACCCGGGATATATAGCGATCGATCCCGATAGGGGATATTT\n",
        };
        Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("est2genome", ["e.fa", "g.fa", "-align", "-width", "0", "-outfile", "stdout"], files));
    }

    // B09 WP113e: a database of a server in .embossrc; the reply for the address the program asks for is the caller's
    private static readonly Dictionary<string, string> ServerDatabase = new() { [".embossrc"] = "DBNAME mydb [\n  type: \"N\"\n  format: \"fasta\"\n  method: \"url\"\n  url: \"http://db.example.test/entry?id=%s\"\n]\n" };

    private static readonly Dictionary<string, string?> ServerReply = new() { ["http://db.example.test:80/entry?id=x1"] = "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\n\r\n>x1 one\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n" };

    [Test]
    public void Command_DatabaseOfAServer_IsReadFromTheReplyOfTheCaller()
    {
        var r = EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("needle", ["mydb:x1", "asis::ACGTACGTACGTACGTACGTACGTACGTACGTACGT", "-aformat", "fasta", "-outfile", "stdout"], ServerDatabase, ServerReply);
        Assert.That(r.Text, Is.EqualTo(">x1 one\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>asis\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n"));
        var e = Assert.Throws<ArgumentException>(() => EmbossPairwiseAlignmentTools.EmbossPairwiseCommand("needle", ["mydb:x1", "asis::ACGTACGTACGTACGTACGTACGTACGTACGTACGT", "-aformat", "fasta", "-outfile", "stdout"], ServerDatabase));
        Assert.That(e!.Message, Does.Contain("http://db.example.test:80/entry?id=x1"));
    }
}
