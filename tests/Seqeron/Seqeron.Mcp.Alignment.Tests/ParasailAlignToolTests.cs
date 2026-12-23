using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R15-15 (B09): the <c>parasail_align</c> and <c>parasail_aligner_command</c> tools. Expected values: the library of the parasail 1.3.4 Python package (<c>matrix_create("ACGT", 2, -3)</c>, open 5, extend 2) and the
/// Ubuntu program parasail_aligner 2.6.2.
/// </summary>
[TestFixture]
public class ParasailAlignToolTests
{
    private const string Query = "ACGTTGCAAC";
    private const string Reference = "TTACGTGCAACGG";

    [Test]
    public void Trace_CigarAndRows_EqualParasail()
    {
        var r = AlignmentTools.ParasailAlign(Query, [Reference], "sw_trace_striped_16", 5, 2, text: true);
        var a = r.Results[0];
        Assert.That(r.Function, Is.EqualTo("parasail_sw_trace_striped_16"));
        Assert.That((a.Scores.Score, a.Scores.EndQuery, a.Scores.EndReference, a.Saturated), Is.EqualTo((13, 9, 10, false)));
        Assert.That((a.Cigar, a.BeginQuery, a.BeginReference), Is.EqualTo(("2D3=1I6=", 0, 0)));
        Assert.That((a.AlignedQuery, a.Comparison, a.AlignedReference), Is.EqualTo(("ACGTTGCAAC", "||| ||||||", "ACG-TGCAAC")));
        Assert.That(a.Text, Does.Contain("Score: 13"));

        var nw = AlignmentTools.ParasailAlign(Query, [Reference], "nw_trace", 5, 2).Results[0];
        Assert.That((nw.Scores.Score, nw.Cigar), Is.EqualTo((-1, "2D3=1I6=2D")));
        Assert.That((nw.AlignedQuery, nw.AlignedReference), Is.EqualTo(("--ACGTTGCAAC--", "TTACG-TGCAACGG")));
    }

    [Test]
    public void Saturation_Banded_AndSemiGlobalFlags()
    {
        string a = new('A', 200);
        var s8 = AlignmentTools.ParasailAlign(a, [a], "sw_striped_8", 5, 2).Results[0];
        Assert.That(s8.Saturated, Is.True);
        var sat = AlignmentTools.ParasailAlign(a, [a], "sw_striped_sat", 5, 2).Results[0];
        Assert.That((sat.Scores.Score, sat.Saturated), Is.EqualTo((400, false)));
        var banded = AlignmentTools.ParasailAlign(Query, [Reference], "nw_banded", 5, 2, bandWidth: 2).Results[0];
        Assert.That((banded.Scores.Score, banded.Scores.EndQuery, banded.Scores.EndReference), Is.EqualTo((-1, 9, 12)));
        var flags = AlignmentTools.ParasailAlign(Query, [Reference], "sg_flags_stats", 5, 2, endGaps: "sg_dx").Results[0];
        var named = AlignmentTools.ParasailAlign(Query, [Reference], "sg_dx_stats", 5, 2).Results[0];
        Assert.That((flags.Scores.Score, flags.Scores.Matches, flags.Scores.Length), Is.EqualTo((named.Scores.Score, named.Scores.Matches, named.Scores.Length)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ParasailAlign(Query, [Reference], "sg_flags"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ParasailAlign(Query, [Reference], "nw_fast"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ParasailAlign(Query, [Reference], "nw", bandWidth: 2));
    }

    [Test]
    public void MatrixText_And_AlignerCommand()
    {
        var m = AlignmentTools.ParasailAlign("AC", ["AC"], "nw", matrix: "  A C\nA 3 -1\nC -1 4\n").Results[0];
        Assert.That(m.Scores.Score, Is.EqualTo(7));
        var run = AlignmentTools.ParasailAlignerCommand(
            ["-f", "t.fa", "-x", "-d", "-M", "2", "-X", "3", "-o", "5", "-e", "2", "-a", "sw_trace_striped_16", "-O", "SAMH", "-g", "o.txt"],
            new() { ["t.fa"] = $">a\n{Query}\n>b\n{Reference}\n" });
        Assert.That(run.ExitCode, Is.EqualTo(0));
        Assert.That(run.Files["o.txt"], Is.EqualTo($"a\t0\tb\t1\t255\t2D3=1I6=\t*\t0\t0\t{Query}\t*\tAS:i:13\tNM:i:3\t\n"));
    }
}
