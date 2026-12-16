using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B09 WP114 (F491, R15-14): <c>blastp_significance</c> and <c>tblastn_sum_statistics</c>. Truth: NCBI BLAST+ 2.12.0 (<c>blastp -db -seg no -soft_masking false -comp_based_stats 0|1|2|3</c>) on a
/// composition-biased generated pair (219 x 230 residues, gap 11 / 1): the oracle row of the library test (TestData/Alignment/blastp_cbs_oracle.tsv.gz, 1 280 pair-mode cases byte for byte).
/// </summary>
[TestFixture]
public class BlastCompositionStatisticsToolsTests
{
    private const string Query = "VDIRMMVVMMMGMVYMKYMVHVMYVCDVKVGGGVVVVDGVMYVSVPYVGVVGGMVMGVPLMMGLMGVVVDVVMDADMMGGPYVMMMVVYVYVKVMMVYGGMVMMYMMVVMMVGVVYVVYRGHMMHMMMVGMRMMGMYMVVVGGVYGLYYVTVYMVVMAYYMMMYVGNGQVYVNLVMYMVNVYLYGRGWVYVGGVVVNMVYMLYMDMDNVMYMVVMVFVV";
    private const string Subject = "s1:DTTEDEDEEEAEGTAGITTTGIAIIIDSDSQDITSGIETTETKIIDTITDTAEYIDTTHGDITQADDAQPAIGEDDTNVGIEATTPTTATCHIIEAIIGAIIDGDTTAIIEEAGWTAMMGLMGVVVDVVMDADMMGGAVVCMMVVYVYVKVMMVYGMWMMYMVVMFVNGVEPVNYREMGHMMMVGMRMTRTAETIDGTIEESEEDTFITIEETTTEIDIEDYETTDG";

    [TestCase(0, 57, 133, 114, 188, 250, 100.908, 5.87524e-31)]
    [TestCase(1, 57, 133, 114, 188, 90, 39.2762, 1.20095e-08)]
    [TestCase(2, 57, 151, 114, 206, 72, 32.3426, 2.6644e-06)]
    [TestCase(3, 57, 151, 114, 206, 72, 32.3426, 2.6644e-06)]
    public void BlastpSignificance_EqualsBlastp_ForEveryCompositionMode(int mode, int q0, int q1, int s0, int s1, int score, double bits, double e)
    {
        var r = AlignmentTools.BlastpSignificance(Query, [Subject], mode);
        var h = r.Hsps.First();
        Assert.That((h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score), Is.EqualTo((q0, q1, s0, s1, score)));
        Assert.That(h.BitScore, Is.EqualTo(bits).Within(5e-4));
        Assert.That(h.EValue, Is.EqualTo(e).Within(e * 1e-4));
        Assert.That((r.CompositionBasedStatistics, r.DatabaseLength), Is.EqualTo((mode, 227L)));
    }

    [Test]
    public void BlastpSignificance_RejectsBadInput()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, []));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, ["no-colon"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], 7));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], 2, 10, 4, 4));
    }

    [Test]
    public void TblastnSumStatistics_SingleHsp_IsTheGapDecayDividedSpougeEValue()
    {
        var r = AlignmentTools.TblastnSumStatistics(["0,100,0,100,548,1"], 200, 684);
        Assert.That(r.Hsps, Has.Length.EqualTo(1));
        Assert.That(r.Hsps[0].SetSize, Is.EqualTo(1));
        Assert.That(r.Hsps[0].EValue, Is.GreaterThan(0).And.LessThan(1e-50));
        Assert.That(r.LinkedSets, Is.EqualTo(0));
    }

    [Test]
    public void TblastnSumStatistics_WeakHsp_IsDroppedByThePreLinkFilter_AndBadInputIsRefused()
    {
        var r = AlignmentTools.TblastnSumStatistics(["0,5,0,5,12,1"], 200, 3000);
        Assert.That(r.Hsps[0], Is.EqualTo(new LinkedHspDto(-1, 0)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TblastnSumStatistics(["1,2,3"], 10, 100));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TblastnSumStatistics(["0,5,0,5,12,0"], 10, 100));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.TblastnSumStatistics([], 0, 100));
    }
}
