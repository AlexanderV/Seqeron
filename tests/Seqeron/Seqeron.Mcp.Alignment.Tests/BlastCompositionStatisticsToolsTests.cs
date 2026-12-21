using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B09 WP114 (F491, R15-14): <c>blastp_significance</c> and <c>tblastn_sum_statistics</c>. Truth: NCBI BLAST+ 2.12.0 (<c>blastp -db -seg no -soft_masking false -comp_based_stats 0|1|2|3</c>) on a
/// composition-biased generated pair (219 x 230 residues, gap 11 / 1): the oracle row of the library test (TestData/Alignment/blastp_cbs_oracle.tsv.gz, 1 280 pair-mode cases byte for byte);
/// B09 WP114c (F498): the matrix and option parameters against rows of blastp_matrix_oracle / blastp_options_oracle (7 680 cases).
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

    // B09 WP114c (F496 ff., R15-14b / R15-14c): rows of the blastp_matrix_oracle / blastp_options_oracle corpora (BLAST+ 2.12.0, printed precision)
    [Test]
    public void BlastpSignificance_Pam30_UnconditionalAdjustment_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("TKAYNVRKGIVCGREWFHMSREEVPGQQIAKHTMLIEKSSFAFEGMGFTDLVCSFHMSREEVPGQQIAGNKHTMTIEKSSFIFAIGMPWLEYGNKVSWMFLLIGVALTMFPLFLDNVH",
            ["s1:WWTRSAGILVDMWYHMSCQEVPGQQIAKNTMLIESSSVREGGLVHIETALMGVDNQIDLYMYFHMSREEVPGQQIRGCAKTMLIEKSSFRGSEFFIFPSAITMKWYEQYC"], compBasedStats: 3, eValue: 1, gapOpen: 14, gapExtend: 2, matrix: "PAM30");
        var h = r.Hsps.Single();
        Assert.That((h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, h.Identities, h.Positives, h.Columns), Is.EqualTo((16, 81, 13, 89, 165, 45, 48, 77)));
        Assert.That(h.BitScore, Is.EqualTo(82.11).Within(5e-3));
        Assert.That(h.EValue, Is.EqualTo(1.21223e-21).Within(1.21223e-21 * 1e-4));
        Assert.That((r.Matrix, r.Ungapped), Is.EqualTo(("PAM30", false)));
    }

    [Test]
    public void BlastpSignificance_Ungapped_ReportsThePlainKarlinAltschulEValue()
    {
        var r = AlignmentTools.BlastpSignificance("EYFATWHNCKSTIAARQGQKRAFFMEQRGIISRIAGLHRMIWDQDDLQFKHYRWWYQKWMHLVWYNVRYSADYMWGMTHTQNPGRTMPQDY",
            ["s1:AAQVYNQAGSFPMLHDMSRQREYDNCDFANGRFCQTEDPHEMFSGAMWGTMRTYEEARYNMSSAWWQVCKRYIGLDFFNCHATNRVEDT"], compBasedStats: 0, eValue: 100, ungapped: true);
        var h = r.Hsps.First();
        Assert.That((h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, h.Identities, h.Positives, h.Columns), Is.EqualTo((4, 13, 64, 73, 25, 5, 5, 10)));
        Assert.That(h.BitScore, Is.EqualTo(14.6925).Within(5e-4));
        Assert.That(h.EValue, Is.EqualTo(0.229733).Within(0.229733 * 1e-4));
        Assert.That(r.Ungapped, Is.True);
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], compBasedStats: 2, ungapped: true), "the program refuses -ungapped with composition-based statistics");
    }

    [Test]
    public void BlastpSignificance_SearchSpace_ReplacesTheFiniteSizeCorrection()
    {
        var r = AlignmentTools.BlastpSignificance("QMVWRQFAGVKALFHNAQKLKCFSLLQGTVQNDWPKYKDAGAPCRSESMSYQINIYQEITLWMSGFHHTVQNDWPKYKDAGAPCRVSQIGNRCTYYHQYK",
            ["s1:FPNSFYYDAKSELEEWIKMDFSAWLIRPMNPQLTVQNDWPKYKDAGAPCRSWLVPLMTSQFYWPKYKDAGAPCRSKQPHPPWMWEIDCCLQPQMNIATSLY"],
            compBasedStats: 1, eValue: 1, gapOpen: 12, gapExtend: 1, searchSpace: 12345678);
        var h = r.Hsps.Single();
        Assert.That((h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score), Is.EqualTo((27, 88, 32, 77, 139)));
        Assert.That(h.BitScore, Is.EqualTo(60.8344).Within(5e-4));
        Assert.That(h.EValue, Is.EqualTo(5.54572e-12).Within(5.54572e-12 * 1e-4));
    }

    [Test]
    public void BlastpSignificance_LowercaseMasking_MasksTheLowercaseQueryResidues()
    {
        const string q = "SNHPSADCRPLTRIAFNQNKQIKGCDCQVAMWKEKDMCYDDFIWGPGHIPRIARNQNKQkgcdcqvamwkekmcyndfktanydvcvemnkicTTWHRGY";
        const string s = "s1:IFNCEDHIAGDGRRIAINQNKQISGCWCQVAMWWEKNMCYDDFGKYRCEIAFLQNKQIWGCCCWLAQVAEWKENKCYDDFFAKADMMFARDGMPMINLHIE";
        var masked = AlignmentTools.BlastpSignificance(q, [s], compBasedStats: 3, softMasking: true, lcaseMasking: true).Hsps.Single();
        Assert.That((masked.QueryStart, masked.QueryEnd, masked.SubjectStart, masked.SubjectEnd, masked.Score, masked.Identities, masked.Positives, masked.Columns), Is.EqualTo((1, 78, 5, 80, 172, 47, 52, 82)));
        Assert.That(masked.BitScore, Is.EqualTo(70.8626).Within(5e-4));
        Assert.That(masked.EValue, Is.EqualTo(1.39625e-22).Within(1.39625e-22 * 1e-4));
        var plain = AlignmentTools.BlastpSignificance(q, [s], compBasedStats: 3).Hsps;
        Assert.That(plain.Select(x => (x.QueryStart, x.QueryEnd, x.Score)).ToArray(), Is.Not.EqualTo(new[] { (masked.QueryStart, masked.QueryEnd, masked.Score) }), "without -lcase_masking the lowercase residues are read as upper case and seed other words");
    }

    [Test]
    public void BlastpSignificance_RefusesWhatTheProgramRefuses()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], matrix: "PAM120"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], seg: "12 2.2"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], matrix: "BLOSUM45", gapOpen: 11, gapExtend: 1), "no BLOSUM45 statistics row for 11/1");
        Assert.Throws<NotSupportedException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], wordSize: 9));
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
