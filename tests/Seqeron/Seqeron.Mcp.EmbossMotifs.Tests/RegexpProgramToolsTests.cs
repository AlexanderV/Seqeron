// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE of the assembly (GPL-2.0-or-later).
using NUnit.Framework;
using Seqeron.Mcp.EmbossMotifs.Tools;

namespace Seqeron.Mcp.EmbossMotifs.Tests;

/// <summary>B09 WP113 (F489): the MCP tools preg and dreg; the expected text is what the installed EMBOSS 6.6.0 program writes for the same input (the date of the run is masked).</summary>
[TestFixture]
public class RegexpProgramToolsTests
{
    private static string Norm(string s) => System.Text.RegularExpressions.Regex.Replace(s, "# Rundate: .*", "# Rundate: X");

    [Test]
    public void Dreg_RegularExpressionInTwoSequences_WritesWhatTheInstalledProgramWrites()
    {
        var r = EmbossMotifsTools.Dreg(">p1 promoter\nGGATAAGTTTGACTCAGGATAAGCCC\n>p2 none\nCCCCCCCCCCCC\n", "GAT[AC]A+");
        Assert.That(Norm(r.Text), Is.EqualTo("########################################\n# Program: dreg\n# Rundate: X\n# Commandline: dreg\n#    -auto\n#    -sequence sequence.dat\n#    -pattern \"GAT[AC]A+\"\n#    -outfile out.txt\n# Report_format: seqtable\n# Report_file: out.txt\n########################################\n\n#=======================================\n#\n# Sequence: p1     from: 1   to: 26\n# HitCount: 2\n#\n# Pattern: GAT[AC]A+\n#\n#=======================================\n\n  Start     End  Strand Pattern         Sequence\n      2       6       + regex:GAT[AC]A+ GATAA\n     18      22       + regex:GAT[AC]A+ GATAA\n\n#---------------------------------------\n#---------------------------------------\n\n#---------------------------------------\n# Total_sequences: 2\n# Total_length: 38\n# Reported_sequences: 1\n# Reported_hitcount: 2\n#---------------------------------------\n"));
    }

    [Test]
    public void Preg_LongestMatchFirstAtEveryStart_WritesWhatTheInstalledProgramWrites()
    {
        var r = EmbossMotifsTools.Preg(">pr1 protein\nMKVLAAGIVGKKRLLLAQPSTEQ\n", "K[KR]+");
        Assert.That(Norm(r.Text), Is.EqualTo("########################################\n# Program: preg\n# Rundate: X\n# Commandline: preg\n#    -auto\n#    -sequence sequence.dat\n#    -pattern \"K[KR]+\"\n#    -outfile out.txt\n# Report_format: seqtable\n# Report_file: out.txt\n########################################\n\n#=======================================\n#\n# Sequence: pr1     from: 1   to: 23\n# HitCount: 3\n#\n# Pattern: K[KR]+\n#\n#=======================================\n\n  Start     End Pattern      Sequence\n     11      13 regex:K[KR]+ KKR\n     11      12 regex:K[KR]+ KK\n     12      13 regex:K[KR]+ KR\n\n#---------------------------------------\n#---------------------------------------\n\n#---------------------------------------\n# Total_sequences: 1\n# Total_length: 23\n# Reported_sequences: 1\n# Reported_hitcount: 3\n#---------------------------------------\n"));
    }

    [Test]
    public void Preg_FileOfExpressions_NamesTheExpressions()
    {
        var r = EmbossMotifsTools.Preg(">pr1 protein\nMKVLAAGIVGKKRLLLAQPSTEQ\n", null, ">basic\nK[KR]\n>acid\nQ+\n", "fasta");
        Assert.That(r.Text, Does.Contain("basic:K[KR]").And.Contain("acid:Q+"));
    }

    [Test]
    public void RegexpTools_NoSequenceOrNoExpression_Refused()
    {
        Assert.Throws<ArgumentException>(() => EmbossMotifsTools.Dreg("", "A+"));
        Assert.Throws<ArgumentException>(() => EmbossMotifsTools.Preg(">a\nMKV\n", null));
    }
}
