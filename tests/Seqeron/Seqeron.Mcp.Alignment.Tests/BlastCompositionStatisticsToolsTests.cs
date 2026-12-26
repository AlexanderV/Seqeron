using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B09 WP114 (F491, R15-14): <c>blastp_significance</c> and <c>tblastn_sum_statistics</c>. Truth: NCBI BLAST+ 2.12.0 (<c>blastp -db -seg no -soft_masking false -comp_based_stats 0|1|2|3</c>) on a
/// composition-biased generated pair (219 x 230 residues, gap 11 / 1): the oracle row of the library test (TestData/Alignment/blastp_cbs_oracle.tsv.gz, 1 280 pair-mode cases byte for byte);
/// B09 WP114c (F498): the matrix and option parameters against rows of blastp_matrix_oracle / blastp_options_oracle (7 680 cases);
/// B09 WP114h (F504): the task, coverage, culling, best-hit, Smith-Waterman, query-range, subject-FASTA and defline parameters against rows of blastp_more_oracle (4 480 cases);
/// B09 WP114i (F505 - F512): <c>-comp_based_stats 2u</c> (unified p-values; the last query of a run is undefined) and the typed identifiers / bare accessions of <c>-parse_deflines</c> against rows of
/// blastp_unified_oracle (2 560 cases) and blastp_identifier_oracle (6 400 cases).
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

    // B09 WP114h (F499 ff., R15-14g): rows of blastp_more_oracle (BLAST+ 2.12.0, printed precision) for the options of the tool added by WP114h
    private static void AssertHsp(BlastpHspDto h, (int, int, int, int, int, int, int, int) position, double bits, double e)
    {
        Assert.That((h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, h.Identities, h.Positives, h.Columns), Is.EqualTo(position));
        Assert.That(h.BitScore, Is.EqualTo(bits).Within(Math.Abs(bits) * 1e-5 + 1e-4));
        Assert.That(h.EValue, Is.EqualTo(e).Within(e * 1e-5));
    }

    [Test]
    public void BlastpSignificance_TaskBlastpShort_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("DRGKAKQHGESDLVLENLWV",
            ["s1:ANALECQAPVGPFQQKERKVTFWAQCDYSPKHCKSPEIKIPLFTSISSRKWTNKWVEMDRGKAKQHGESDQVLENLWGTDMILESWPKYRDYHMGTPQNNIQTMVTQLWASPNKFIKIMFDHHENNFLDHTYQHVSDAVYVVHGIEKNKENTFMHLEDWYDMPRTIHVFCKHWTWWWTDGFIVPANQSIFFYIYWQWTWPEGLQITDLRPPHCLKMHIDDYCYKKTGRWGQRNEQWWLGNWDRLSSAHQERVSTPKGPKVEESWCCIFFIGPAAGFTLMCHEEWKPDRCIRNGEVLGLWHAAPTVDMCIENRMPGDSNNFIDFLYKDKNHAC"], task: "blastp-short", matrix: "BLOSUM62", gapOpen: 11, gapExtend: 1, wordSize: 2, seg: "yes");
        Assert.That(r.Hsps, Has.Length.EqualTo(1));
        AssertHsp(r.Hsps[0], (1, 19, 59, 77, 91, 18, 18, 19), 39.6614, 6.81314e-11);
    }

    [Test]
    public void BlastpSignificance_QcovHspPerc_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("SFWDQDMWIKDPCKCMEWFRYGIPMCAMAKFVIDCGNQFPCEQIDKSGYPNLNDQNPPPNTKNWEGKEKQGTNICSFQVKDCSYHVEHGWTLQSVPREDVDVHMELCHPAGYCRYGRQIYEPQMHQMIYKMKHWDCVAHTWPVSFNHCDSNGMQWIPCWNTEDSGMQMQCMCPWHFTCKTVGLYNTTTDYCVGWISCKTEVIVRSVWQTMYLFDIMAIHFAYRDNMLGGHWVQPTMCDN",
            ["s1:KQHCCHCSYQDIPTDTSLYRYERRMRADCWHHENHMRPPKRFVKEYQSGYPNNDQNMPPNTPLDNWEGKRCGTGICSFQVLDLSYHVYHHMTLFSGPRDMMNFFFVRTACDNYNSDPCKMFCWARDCMWWICKNEMDQGMQMQIMCHWPRTCKTSGYLTTTDYEVGDKWIACKVEVIVPSWWQLEYVFFDPNFFDIWIDR"], compBasedStats: 0, maxHsps: 2, qcovHspPerc: 60);
        Assert.That(r.Hsps, Has.Length.EqualTo(1));
        AssertHsp(r.Hsps[0], (46, 213, 47, 188, 299, 79, 89, 172), 119.783, 2.63093e-38);
    }

    [Test]
    public void BlastpSignificance_CullingLimit_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("MANPNSWTNGVYRLIHIWGRMDNCGFRRNSRWCRENKERPEGKINCPPVHGPDNRNQPNAANPYFVKFSTCAPGQPPLNNAHIMEEVGNDRDMPWTFKERPEGPINCPPVHLPDNRNQPMYFNAANPFVKFSTCAPGYNNNGWLQHYHWQWIHVLWCFQWICRRT",
            ["s1:CSRTCPLLMALDTRNKIKEWGYYWIYKHPERPEGKSNCPPVHGPDNRNQPAANPYFVKFSDATGLWLNRHVNMDDYFIRCDNYEMGFTWLWGAQKERPEGKNCPPVHGPDPRNYPNAANPYPVTFSTCAPGILTQHACDSK"], gapOpen: 8, gapExtend: 2, eValue: 100, maxHsps: 1, cullingLimit: 2);
        Assert.That(r.Hsps, Has.Length.EqualTo(1));
        AssertHsp(r.Hsps[0], (32, 137, 24, 131, 235, 68, 79, 116), 93.9787, 1.94586e-30);
    }

    [Test]
    public void BlastpSignificance_BestHitScoreEdge_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("TDICHHPDHTTTTATTIPFHDATSFTPDFFDDYHTTDHFLHDHSRPMDPDHDTDISNTDPTPSTMTDDFCHDDHHDITTTDPPTDIPDHTTITMNDDDPTDNFNRFDTSTDDPPDTTDHDDSSTPDHSDISDLTFSLTTTITSHFDDHDPFPNMITDH",
            ["s1:SDWPMHPTPSSSTHPDFISHRTTTTFPHHHHRTGDFFPTPTFAFTDFDPTVFFSYHPTTIHHFFITMHAYHDTWHFLHDHSRPMDPGHDTHTDISNTDCTPSTMTDDFCHDDHHAITTTDSPDATDTIPDHTTIDMTDPDPTDSPDNFNRFDTSHTSDNPDCYHPHSTYPTDPGTLTSPSSHTDTPTTTTDTIIDTHQFIQQPDPDFHSSDDFIDSKCTSDTTDIHSDHTSLIPSDSPIIHHHITFPNDDTPDPHFPTQDHPDTSTSSTIHTIPTSSWYSTPDDDPCFS"], compBasedStats: 1, eValue: 100, bestHitScoreEdge: 0.05);
        Assert.That(r.Hsps, Has.Length.EqualTo(2));
        AssertHsp(r.Hsps[0], (33, 125, 70, 170, 157, 69, 70, 101), 65.0846, 8.32066e-18);
        AssertHsp(r.Hsps[1], (113, 152, 247, 286, 19, 12, 15, 40), 11.927, 12.1772);
    }

    [Test]
    public void BlastpSignificance_UseSwTback_EqualsBlastp()
    {
        var r = AlignmentTools.BlastpSignificance("NWLANADELPPVSICYPLKQTNEMIYAWDVHFQNRCQEYMMLGLHYKECWANVAASAQKNFELWYFKDDSQQFKLLSYSEQVASMSHKECVYYPLYQPKKHTFNNTHTPGNQGFVSGTWRWHGLIYIIGHPQEGFTCMHITTWEMASFRIQLDQWDIDSTFNVIEIWIVWCCEGEDRCFNYMMSIFCEGDTWYRIIDSVTFEMHADNSKTCAASCSAKLNNQPMTEPIE",
            ["s1:SEVDEAFSGTIDFYLGPNWCKSCPRGSRPEHAPRDAREQFMLNHWEGYTSNIADMGKGDSRNWKSRLMFAQFMVDQNYEDFAHLPARYHETGMWEQPAVCDEMKKVRHSGIWEHELIYIICHQSEWWTGFFFGWENQLKTWWMAGFEQLWPWDIPSTSNVIWSWEDLIRECEGQDRIRNQMMSIQDCYYMMSLWNQIEMYMCMGWIEHGCMKRPCPIGYMSSPDQYYKVWGAVEPCEWIREICHYNMEVTKEPHDTYGKCDLDFIFAKYGPEANVGKYPAAKGGLCFPHYLFFMPVGIQQRFQRDVQCNFEQWSG"], compBasedStats: 1, eValue: 1, searchSpace: 12345678, maxHsps: 2, useSwTback: true);
        Assert.That(r.Hsps, Has.Length.EqualTo(1));
        AssertHsp(r.Hsps[0], (116, 185, 109, 184, 116, 38, 43, 78), 49.2914, 1.96422e-08);
    }

    [Test]
    public void BlastpSignificance_QueryLoc_EqualsBlastp_AndKeepsTheWholeQueryCoordinates()
    {
        var r = AlignmentTools.BlastpSignificance("EYWAHVTFMQAMADAGLPMNRCLDAMRHPRVDDTAWHVTIPTEMKHKEWPWLEQEAFTRLQTCKGEHWVISSITSFMKMHKWAECDAMCWAIQNKEGEAHAYARWWFQELYYHPDIWIIPIGFWGCNDWWSFHYILDDQCHGQMSSTDRLQADRTHNYKDSNSNMCDGEGWYIKCCGFMTTMTCLHCLPMRMKVMCAVMLEKEVSLDVDASNMSWYWQKRNAEFPQRKCGLPHYIQQYPRYAMMPIAKHIAQEALWS",
            ["s1:VQCVTWHFLNFPHGIVRWLNLNGGVVHFFRGICARWWRVQQHGWSPWEYYYDTRHGRLLYAGLPMNRCLHAMRHPRVDDTAWHVTIPTEMKHKEWPWLEQEAFTRLQTCKGEHWVISSITSFMKIHYWAECDAMCWAIQNKEGEAHAYAVVGSCDWSKTKKETFTCFGVNENPQSECADSDCRRITGRKHTLEFYIIVKPDHVCYIVYCTNYLYQNSEMCDGEGWYIKCCGFMTTMTCLHCLPMRMKVMCAVMLEKLHPAQRIHMIYTRMLYLEHLHWAGDPYEYFVLKRG"], queryLoc: "93-108");
        Assert.That(r.Iterations!.Single().QueryLength, Is.EqualTo(16));
        AssertHsp(r.Hsps.Single(), (93, 103, 139, 149, 48, 11, 11, 11), 23.0978, 3.73548e-05);
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance("EYWAHVTFMQAMADAGLPMNRCLDAMRHPRVDDTAWHVTI", ["s1:VQCVTWHFLNFPHGIVRWLNLNGGVVHFFRGICARWWRVQ"], queryLoc: "5-5"));
    }

    [Test]
    public void BlastpSignificance_SubjectFasta_EqualsBlastp_WithTheProgramsIdentifiers()
    {
        var r = AlignmentTools.BlastpSignificance("HYQQFQHQPQPFQFRPQQQWFQEQFQDYPQQQPKQKQFQQQQLFDPQQQLEHMQQFFFQIWFQQVCFPQDRQQQQKPNQQQQQKQQQQPQFRFQFQQNYNQSFGPFSNFKQPPFNRPKQGAFNPLFQFLFQGEQQGPYRCKPHFFFSAFQQFQQQTP", [], gapOpen: 10, gapExtend: 1, eValue: 0.001, subjectMode: true,
            fastaSubjects: ">s1\nYQMFQQQQQNQFFLQEPQQPFFVRYQQQFPPKQQDPSMPQPFQQHPDQFQGQQWGQQQWQCAFQLQHMQQFFFPPQIWFQQTCFPQLRGQQQKPNQQFQQKFQIGPQFQDLMFCYQFQFQFQQQVFQRQAFPYQPQPFQQQTQCQQFIPFPPQPFQQPFDPSKQPFQQPP\n");
        var it = r.Iterations!.Single();
        Assert.That((it.QueryId, it.QueryLength), Is.EqualTo(("Query_1", 157)));
        var hit = it.Hits.Single();
        Assert.That((hit.HitId, hit.HitAccession), Is.EqualTo(("s1", "Subject_1")));
        AssertHsp(hit.Hsp, (49, 71, 64, 88, 83, 20, 21, 25), 34.4785, 7.83519e-08);
    }

    [Test]
    public void BlastpSignificance_ParseDeflines_EqualsBlastp_WithTheSequenceIdentifiers()
    {
        var r = AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true,
            fastaQueries: ">pdb|5FH6|C putative protein\nPNPTGMLTPVPFWLRPANPPPPMMTMPSKHTMTMEQSHTNDCWMYIMYMSCTMMMMQYATKPEDDNCRQCPLMPNVTMLPLTPPNESDDEFADMWPTTVPEPPNMMYNIMYYEPNLTPPHWNMNPEMMWPPPLMMMTKGPTMMPPMRLIPMTDTMLTMCGVTTMMTPVHTVTTTMTPNMDGAFP\n", fastaSubjects: ">id1|extra transporter\nYITFELHYLSQQIGQVFTKSQEGWLPRVQELHDFQLEMDDPIQLQIALVWAEHIVILSVVEYTMVRCNDKKSHKSKHTMPNQSHTDCSMYPMYSTMMMTKNNTDPEDSICQRDQWMMNDPNMMDPETPPCPQSSEFATMWFGTTENPPNAMYPIHMHHINIHHLCCCADWNV\n>dbj|BAA91216.1| hypothetical\nQWMMRIMMDEKTMMRAWNKMCMCKCINWRMMWMKMRRKWIWPSMIWYKMNMTIKQKRCSMWKWWMVAMIGNRKMMTKCRKRRQKKQDMRRWDMWRRQQQWFMQIHRWKRWRSRCPTWWCMRRMRAIIFRKNQCKLMMKRVKNIMKWCIWIWRKQNWQFRAWQCLKWINIRMMIYRMNWQMRCNQQCKRMKEQCCKMCRRKNNW\n");
        var it = r.Iterations!.Single();
        Assert.That((it.QueryId, it.QueryDef, it.QueryLength), Is.EqualTo(("5FH6_C", "putative protein", 184)));
        var hit = it.Hits.Single();
        Assert.That((hit.HitId, hit.HitDef, hit.HitAccession), Is.EqualTo(("gnl|id1|extra", "transporter", "extra")));
        AssertHsp(hit.Hsp, (25, 107, 72, 152, 115, 42, 46, 85), 48.9062, 4.46187e-12);
    }

    [Test]
    public void BlastpSignificance_RefusesTheNewOptionsTheProgramRefuses()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], task: "blastp-medium"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], qcovHspPerc: 101));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], cullingLimit: 2, bestHitOverhang: 0.1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], eValue: 0));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], compBasedStats: 0, ungapped: true, useSwTback: true));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], fastaSubjects: "no defline"));
    }

    private const string UnifiedQuery1 = "VDIRMMVVMMMGMVYMKYMVHVMYVCDVKVGGGVVVVDGVMYVSVPYVGVVGGMVMGVPLMMGLMGVVVDVVMDADMMGGPYVMMMVVYVYVKVMMVYGGMVMMYMMVVMMVGVVYVVYRGHMMHMMMVGMRMMGMYMVVVGGVYGLYYVTVYMVVMAYYMMMYVGNGQVYVNLVMYMVNVYLYGRGWVYVGGVVVNMVYMLYMDMDNVMYMVVMVFVV";
    private const string UnifiedQuery2 = "VDIRMMVVMMMGMVYMKYMVHVMYVCDVKVGGGVVVVDGVMYVSVPYVGVVGGMVMGVPLMMGLMGVVVDVVMDADMMGGPYVMMMVVYVYVKVMMVYGGMVMMYMMVVMMVGVVYVVYRGH";
    private const string UnifiedSubject = "DTTEDEDEEEAEGTAGITTTGIAIIIDSDSQDITSGIETTETKIIDTITDTAEYIDTTHGDITQADDAQPAIGEDDTNVGIEATTPTTATCHIIEAIIGAIIDGDTTAIIEEAGWTAMMGLMGVVVDVVMDADMMGGAVVCMMVVYVYVKVMMVYGMWMMYMVVMFVNGVEPVNYREMGHMMMVGMRMTRTAETIDGTIEESEEDTFITIEETTTEIDIEDYETTDG";

    [Test]
    public void BlastpSignificance_UnifiedPValues_EqualsBlastp_AndTheLastQueryIsUndefined()
    {
        // blastp -comp_based_stats 2u -parse_deflines -subject: q1 gets the unified E-value 1.5211e-06 (2.66e-06 without u); the E-values of q1 use the context of q2, q2 has no next context (valgrind: invalid read) = undefined
        var r = AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true, compBasedStatsText: "2u",
            fastaQueries: $">q1 first\n{UnifiedQuery1}\n>q2 second\n{UnifiedQuery2}\n", fastaSubjects: $">s1 subject one\n{UnifiedSubject}\n");
        Assert.That(r.UnifiedPValues, Is.True);
        Assert.That(r.CompositionBasedStatistics, Is.EqualTo(2));
        var first = r.Iterations![0];
        Assert.That((first.QueryId, first.QueryDef, first.QueryLength, first.Undefined), Is.EqualTo(("q1", "first", 219, false)));
        AssertHsp(first.Hits[0].Hsp, (57, 151, 114, 206, 72, 60, 65, 95), 32.3426, 1.5211e-06);
        var last = r.Iterations![1];
        Assert.That((last.QueryId, last.Undefined, last.Hits), Is.EqualTo(("q2", true, Array.Empty<BlastpHitDto>())));
        Assert.That(r.Hsps.All(h => h.EValue < 10), Is.True);

        // without the second character the same run is defined and uses the plain composition E-value
        var plain = AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true, compBasedStatsText: "2",
            fastaQueries: $">q1 first\n{UnifiedQuery1}\n>q2 second\n{UnifiedQuery2}\n", fastaSubjects: $">s1 subject one\n{UnifiedSubject}\n");
        Assert.That(plain.UnifiedPValues, Is.False);
        Assert.That(plain.Iterations!.Select(i => i.Undefined), Is.All.False);
        Assert.That(plain.Iterations![0].Hits[0].Hsp.EValue, Is.EqualTo(2.6644e-06).Within(2.6644e-06 * 1e-4));
    }

    [Test]
    public void BlastpSignificance_TypedIdentifiers_EqualBlastp()
    {
        // patent, third-party and numeric identifier types of -parse_deflines (blastp 2.12.0): label, Hit_id (all identifiers of the best-ranked one, gi first), accession, TPA marker in the title
        var r = AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true, compBasedStats: 0,
            fastaQueries: $">pat|US|123|4 patent query\n{UnifiedQuery1}\n", fastaSubjects: $">gi|7|tpg|BK000001.1|NAME third party\n{UnifiedSubject}\n>bbs|9 numeric\n{UnifiedSubject}\n");
        var it = r.Iterations!.Single();
        Assert.That((it.QueryId, it.QueryDef), Is.EqualTo(("US123_4", "patent query")));
        Assert.That((it.Hits[0].HitId, it.Hits[0].HitDef, it.Hits[0].HitAccession, it.Hits[0].Hsp.Score), Is.EqualTo(("bbs|9", "numeric", "9", 250)));
        var tpa = it.Hits.First(h => h.HitId.StartsWith("gi|7", StringComparison.Ordinal));
        Assert.That((tpa.HitId, tpa.HitDef, tpa.HitAccession, tpa.Hsp.Score), Is.EqualTo(("gi|7|tpg|BK000001.1|NAME", "TPA: third party", "BK000001", 221)), "tpg is a nucleotide accession: the subject letters that are no nucleotide code are dropped");
    }

    [Test]
    public void BlastpSignificance_RefusesTheIdentifiersTheProgramRefuses()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true, fastaQueries: $">bbs|-5 x\n{UnifiedQuery1}\n", fastaSubjects: $">s1\n{UnifiedSubject}\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(string.Empty, [], subjectMode: true, parseDeflines: true, fastaQueries: $">gim|5 x\n{UnifiedQuery1}\n", fastaSubjects: $">s1\n{UnifiedSubject}\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BlastpSignificance(Query, [Subject], compBasedStatsText: ""));
    }
}
