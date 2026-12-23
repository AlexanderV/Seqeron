// ONCO-FUSION-003 / ONCO-FUSION-001 — Arriba reading-frame oracle (review campaign 2026-09, B23, WP5 / A1-12).
// The vectors were produced by EXECUTING the original Arriba code (suhrig/arriba master, source/): the real
// annotation.cpp GTF loader, output_fusions.cpp (get_sequence_from_pileup, get_fusion_transcript_sequence tail, get_transcripts,
// get_fusion_site), annotate_protein_domains.cpp (get_reading_frame, translate_reference_protein, get_fusion_peptide_sequence,
// is_in_frame), compiled with g++ against a stub of htslib's sam.h, on synthetic genes (24 genes, both strands, 4-7 exons, UTRs,
// introns) fused at random breakpoints (CDS / 5'UTR / 3'UTR / intron / intergenic on either partner, both transcript
// orientations).  Non-coding bases contain no T so that no stop codon arises outside the CDS (the site-level API cannot see
// non-coding sequence).  Per seed 2 500-4 000 fusions; the closed form below reproduces 98.6 % of Arriba's calls; every
// remaining call is sequence dependent (junction-spanning stop codon, 5' breakpoint inside the stop codon, stop codon split by
// the retained intron, < 1 retained 3' codon at the transcript end) and is covered by the peptide path
// (ClassifyFusionPeptide, which reproduces 100 % of the vectors).
using Frame = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionReadingFrame;
using BFrame = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointFrameStatus;
using Site = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointSite;
using Break = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionBreakpoint;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public partial class OncologyAnalyzer_ArribaFrameOracle_Tests
{
    private static Break ToBreak((int Id, Site S5, Site S3, int C5, int P, bool Stop, int R3, Frame PepFrame, BFrame Arriba, BFrame SiteLevel, string Peptide) v) =>
        new("G5", "G3", v.S5, v.S3, v.C5, v.P, v.Stop, v.R3);

    [Test]
    public void AnalyzeBreakpoint_Matches_ExecutedArriba_OnSiteDeterminedFusions()
    {
        foreach (var v in Agreeing)
        {
            Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(ToBreak(v)).FrameStatus, Is.EqualTo(v.Arriba), $"vector {v.Id}");
        }
    }

    [Test]
    public void ClassifyFusionPeptide_Matches_ExecutedArriba_OnAllVectors()
    {
        foreach (var v in Agreeing.Concat(SequenceDependent))
        {
            Assert.That(OncologyAnalyzer.ClassifyFusionPeptide(v.Peptide), Is.EqualTo(v.PepFrame), $"vector {v.Id}");
        }
    }

    [Test]
    public void AnalyzeBreakpoint_SequenceDependentFusions_FollowSiteRule_ArribaNeedsThePeptide()
    {
        // Junction-spanning stop codon etc.: the site-level call is the documented rule, Arriba's differs and is
        // recovered only from the peptide (previous test).
        foreach (var v in SequenceDependent)
        {
            Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(ToBreak(v)).FrameStatus, Is.EqualTo(v.SiteLevel), $"vector {v.Id}");
            Assert.That(v.SiteLevel, Is.Not.EqualTo(v.Arriba), $"vector {v.Id} should be a documented deviation");
        }
    }


    // Named cases taken from the executed Arriba runs (peptides in the comments are Arriba's own output).
    [Test]
    public void AnalyzeBreakpoint_FewerThanOneCompleteFivePrimeCodon_OutOfFrame()
    {
        // Arriba peptide "i|GLSEPVVTEQKSWGVRNFTGNAEKLESRPAYSLSNKP*": 2 coding bases upstream, phase matches (2 == 2) but no upper-case 5' residue.
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Cds, 2, 2)).FrameStatus, Is.EqualTo(BFrame.OutOfFrame));
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Cds, 3, 0)).FrameStatus, Is.EqualTo(BFrame.InFrame));
    }

    [Test]
    public void AnalyzeBreakpoint_FivePrimeIntron_PastCdsEnd_IsStopCodon_WithoutCoding_IsNotPredicted()
    {
        // Arriba: 5' intron after the CDS end -> "...K*..|" stop-codon; 5' intron inside the 5'UTR (no coding base) -> ".".
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Intron, Site.Cds, 246, 1, FivePrimeStopCodonRetained: true)).FrameStatus, Is.EqualTo(BFrame.StopCodon));
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Intron, Site.Cds, 0, 1)).FrameStatus, Is.EqualTo(BFrame.NotPredicted));
        // Intergenic 5' breakpoint downstream of the 5' gene (read-through into the intergenic region): stop-codon; upstream of it: no transcript.
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Intergenic, Site.Cds, 300, 0, true)).FrameStatus, Is.EqualTo(BFrame.StopCodon));
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Intergenic, Site.Cds, 0, 0)).FrameStatus, Is.EqualTo(BFrame.NotPredicted));
    }

    [Test]
    public void AnalyzeBreakpoint_ThreePrimeWithoutCompleteCodon_OutOfFrame_AndIntergenicThreePrimeGeneCanBeInFrame()
    {
        // Arriba peptide "MVGCS|*": phase matches but only the stop codon is left downstream (retained 3' coding bases < 3).
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Cds, 16, 1, ThreePrimeCodingBases: 2)).FrameStatus, Is.EqualTo(BFrame.OutOfFrame));
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Cds, 16, 1, ThreePrimeCodingBases: 90)).FrameStatus, Is.EqualTo(BFrame.InFrame));
        // 3' breakpoint upstream of the 3' gene (intergenic) with the whole gene retained: frame follows the phase rule (Arriba executed); unknown retained gene stays out-of-frame.
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Intergenic, 15, 0, ThreePrimeCodingBases: 300)).FrameStatus, Is.EqualTo(BFrame.InFrame));
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("A", "B", Site.Cds, Site.Intergenic, 15, 0)).FrameStatus, Is.EqualTo(BFrame.OutOfFrame));
    }

    // WP11 / F55: pinned FsCheck counterexamples (replay seeds in the comments) of the frame-oracle properties.

    [Test]
    public void DetectFusions_UnreportedSite_ZeroUpstreamCodingBases_IsOutOfFrame_NotNotPredicted()
    {
        // Counterexample of DetectFusions_ReadingFrame_FollowsCodonPhaseOracle (RET/KIF5B, coding=0, phase=2, no site info).
        // An unreported site (null) is unknown, not "outside the CDS": the Arriba "no coding base upstream -> '.'" rule needs a
        // reported non-CDS site; with fewer than 3 upstream bases Arriba has no complete upper-case 5' codon -> out-of-frame.
        var cand = new OncologyAnalyzer.FusionCandidate("RET", "KIF5B", 8, 0, 16, 0, 2);
        var call = OncologyAnalyzer.DetectFusions(new[] { cand }).Single();
        Assert.That(call.ReadingFrame, Is.EqualTo(Frame.OutOfFrame));
        // The same candidate with a reported non-CDS 5' site keeps the Arriba '.' call.
        var intron = cand with { Site5Prime = Site.Intron, Site3Prime = Site.Cds };
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { intron }).Single().ReadingFrame, Is.EqualTo(Frame.Unknown));
    }

    [TestCase(Site.Exon, Site.Cds, 2, 2)]            // seed (10018159783009269501,5281972774635506545,82)
    [TestCase(Site.Cds, Site.FivePrimeUtr, 2, 2)]    // seed (10390371909093880033,1430574971592737213,74)
    [TestCase(Site.Utr, Site.Cds, 1, 1)]             // seed (8604967780709519543,8716614165506888699,43)
    public void AnalyzeBreakpoint_FewerThanThreeUpstreamCodingBases_IsOutOfFrame_EvenWhenPhaseMatches(Site s5, Site s3, int coding, int phase)
    {
        // Stale property oracle (plain (coding - phase) mod 3 == 0 called these in-frame); executed Arriba: < 3 coding bases = no
        // complete upper-case 5' codon -> out-of-frame (see AnalyzeBreakpoint_FewerThanOneCompleteFivePrimeCodon_OutOfFrame).
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(new Break("GENE5", "GENE3", s5, s3, coding, phase)).FrameStatus, Is.EqualTo(BFrame.OutOfFrame));
    }

    [Test]
    public void ReadThrough_UsesHgncHyphenDesignation_Bruford2021()
    {
        Assert.That(OncologyAnalyzer.GetFusionAnnotation("INS", "IGF2", isReadThrough: true), Is.EqualTo("INS-IGF2"));
        Assert.That(OncologyAnalyzer.GetFusionAnnotation("BCR", "ABL1"), Is.EqualTo("BCR::ABL1"));
        var known = new Dictionary<string, string> { ["INS-IGF2"] = "readthrough", ["INS::IGF2"] = "fusion" };
        var rt = new OncologyAnalyzer.FusionCall("INS", "IGF2", 5, 0, 5, Frame.Unknown, IsReadThrough: true);
        var fg = rt with { IsReadThrough = false };
        Assert.That(OncologyAnalyzer.MatchKnownFusions(rt, known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("INS-IGF2", true, "readthrough")));
        Assert.That(OncologyAnalyzer.MatchKnownFusions(fg, known).Annotation, Is.EqualTo("fusion"));
        Assert.That(OncologyAnalyzer.MatchKnownFusions(rt, new Dictionary<string, string> { ["INS::IGF2"] = "x" }).IsKnown, Is.False);
    }

    [Test]
    public void DetectFusions_ReadingFrame_UsesSameSiteRule()
    {
        foreach (var v in Agreeing.Take(60))
        {
            var cand = new OncologyAnalyzer.FusionCandidate("G5", "G3", 5, 0, 0, v.C5, v.P, v.S5, v.S3,
                FivePrimeStopCodonRetained: v.Stop, ThreePrimeCodingBases: v.R3);
            var call = OncologyAnalyzer.DetectFusions(new[] { cand }, null,
                new OncologyAnalyzer.FusionFilterOptions(ApplyAnnotationFilter: false)).SingleOrDefault();
            if (call.Gene5Prime is null) continue;
            Frame expected = v.Arriba switch
            {
                BFrame.InFrame => Frame.InFrame,
                BFrame.OutOfFrame => Frame.OutOfFrame,
                BFrame.StopCodon => Frame.StopCodon,
                _ => Frame.Unknown,
            };
            Assert.That(call.ReadingFrame, Is.EqualTo(expected), $"vector {v.Id}");
        }
    }

    private static readonly (int Id, Site S5, Site S3, int C5, int P, bool Stop, int R3, Frame PepFrame, BFrame Arriba, BFrame SiteLevel, string Peptide)[] Agreeing =
    {
        (500403, Site.ThreePrimeUtr, Site.ThreePrimeUtr, 129, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MARKMSINMSPRGLRYERIRRFVAGAPKLVTGPRKNNSPWPRL*sttkrtqsttktsd|krhrarsgtaprarrpttgsqapg"),
        (403656, Site.ThreePrimeUtr, Site.ThreePrimeUtr, 189, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQVFCSVRSTGNTPQVQSHLAIVRVLPVSTNETRPDVERTIGGRGNHYLRTDGREFGSAPCAI*ptdqkge|p"),
        (300011, Site.ThreePrimeUtr, Site.ThreePrimeUtr, 309, 0, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MEPEYQVFEPGSLIAVQLQARDMSCWYWIRTWRWRGLGVLMDQAPMRDLVAAHVRSVYTQCIAIMMKICSNTYFECVSISVRQGAPQASRICRVSFSFRFAGP*eppaqrqrtp|rgeagtrartgrpaaqrppahrprdehsgsrqr"),
        (503007, Site.ThreePrimeUtr, Site.ThreePrimeUtr, 360, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMGHYICHGTMRDTPKRHYVMWPPGNRSSTHVWHFFCAVTAFSNCLPLS*sqsaqkq|tqetrepagknqktrakakpkq"),
        (403542, Site.ThreePrimeUtr, Site.FivePrimeUtr, 123, 0, true, 303, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MGQRDLDTHERRRYIRRITTSANQRYLPDSRLVVQSAPGCF*sttraegrehp|attrpMAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLS*"),
        (501540, Site.ThreePrimeUtr, Site.FivePrimeUtr, 345, 1, true, 348, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLDALPRAEPIFLTNVRVRASIGHTGLPLQTDKSRPSHLTHDL*naqphgqrdrgregprthagktnrdrtsaa|pgptqhqppkrteatMILPLLALSPSGHRCPRQWLYLQGLLHSLHHDSSCCSGPVTRSITFPAAQINRSSGAETVVVYVFWPQSSIRLYCPYAARHKILSPLAHLRYLNNIHSCSIRGNPSKLPGYMATRY*"),
        (303678, Site.ThreePrimeUtr, Site.FivePrimeUtr, 138, 2, true, 129, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MDRRRRMSHVVMGTTHFQKSGQNLPDFFIWPRGHESNHSTDERLIG*ppea|qrtredpMNRKLSSMYHRIIRYHQGLIKWQCWRSHRLGHNKAYTLESPNF*"),
        (300512, Site.ThreePrimeUtr, Site.FivePrimeUtr, 273, 1, true, 210, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MRVSRAVAPSQPWDWQLQRRLFSKLCILDFPTAIHLSLSTKHSKSPRHEIHTRPPQTVGQALIAPLRDRLKIPGHYSPWHHQAYGPNWVTL*sr|gqthvagtsvacpaeysvleskp*"),
        (402059, Site.ThreePrimeUtr, Site.Cds, 258, 1, true, 152, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MTFCKRTAVRLGSSSLNCVDDARRAPYNADLRPNLQRTSTIAARFRSLEHNWRNTTCRCRCLASMRIYIRKMVLGNWPSVAFYSLC*rrgart|rf*"),
        (303042, Site.ThreePrimeUtr, Site.Cds, 348, 1, true, 236, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCHRESRAPEARAMLPGFLNCHAGVRVWPELAATVGI*prggrdprthgkargaetagtppk|dKVRPPYSDPDLAGKRELLIHRCSPFLFYSYKIRLPRVLSGCKRASNFVILYGGYAVFHQYARLGDIRSNSPGNLCLSQ*"),
        (303943, Site.ThreePrimeUtr, Site.Cds, 129, 2, true, 265, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MNRKLSSMYHRIIRYHQGLIKWQCWRSHRLGHNKAYTLESPNF*dhr|AAVDPVIDSHRWSVSHRDQKSFGRDSHWGSYLHASLNRCPILNTCRHNCAGKPRRNIFIGVARGAFLVYVMWKIQVRRTSITQHGKTW*"),
        (500941, Site.ThreePrimeUtr, Site.Cds, 360, 2, true, 31, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMGHYICHGTMRDTPKRHYVMWPPGNRSSTHVWHFFCAVTAFSNCLPLS*sqsaqk|pkvvrqhmgeyntdaarqatnekrtgrtgapqekqhg"),
        (400940, Site.ThreePrimeUtr, Site.Intergenic, 303, 0, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLS*pqqtrgk|rkgrra"),
        (503589, Site.ThreePrimeUtr, Site.Intergenic, 252, 0, true, 279, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQTKSKWFRTANRCIWTIPQPRHRPLLERHKVRGAQPGKSGRRILAASYSVTTSAGYVSQAYVPSESRMHCYTRHRTLDESSLV*qtrrketqgpqrdg|htkgqedkgphrntarahspkntetaqtkqrMFKLTQPMVARLRALLHETPLQGCCLQDAPAMLAVGCATRGPTNNPSYKGMGGRETYLAQIATYTTPDQYNRNYSHSWVIRVREACKLAPRII*"),
        (503979, Site.ThreePrimeUtr, Site.Intergenic, 312, 2, true, 135, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MRSRIAHIVDLLWFRNCVSVPERTVPNTSPLNAMVQAVAVFSFLAFQKFSPRSKADAIGTSPSAHDPNSWTSVSQGIQTASLTSCGSFPAQRTPMYSSDHLKPL*nrdh|rdhepatsetrprtnpeakrtarngrqkedhMWVNASLLRQSLWIILAVLHYVTRRAPRLLETPFSLRRSFGFLTS*"),
        (300688, Site.ThreePrimeUtr, Site.Intergenic, 129, 0, true, 210, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MVGCSSTRSLPYHLCKAYVNPYSAPIFPLARTPFRNQVYPLRR*pnrrptrptgphaek|tgtgtderrtrktptarergqthvagtsvacpaeysvleskp*"),
        (503127, Site.ThreePrimeUtr, Site.Intron, 231, 0, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSNRGRSDLSKVSCPEWNSIGSKHHISILTRSAASPRPLFLRAHSTSTQAKICSAGTRVASVPNVIGALRGLNPIWR*trasptrrp|prttggaetrqkgaprrgphgeqkagnghtkhggkrhrarsgtaprarrpttgsqapg"),
        (400431, Site.ThreePrimeUtr, Site.Intron, 303, 2, true, 99, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLS*p|drdptTPQRDYALSRPPAPLCTLGWKYSELGLPCHTSD*"),
        (400312, Site.ThreePrimeUtr, Site.Intron, 189, 0, true, 172, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQVFCSVRSTGNTPQVQSHLAIVRVLPVSTNETRPDVERTIGGRGNHYLRTDGREFGSAPCAI*ptdqkgeareehsdgesdarrkgp|gegnqpgrkseptlrvpmrmcrcrfklyslksrrspkrlfpyigvgvca*"),
        (303755, Site.ThreePrimeUtr, Site.Intron, 138, 0, true, 170, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MDRRRRMSHVVMGTTHFQKSGQNLPDFFIWPRGHESNHSTDERLIG*pp|ggakrkkreptkSSRVNRKDQSLWSPRELVTLLKFRLRTLSVSLLKSHDHERALLPSCVIADDQLLRN*"),
        (500499, Site.FivePrimeUtr, Site.ThreePrimeUtr, 0, 1, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301481, Site.FivePrimeUtr, Site.ThreePrimeUtr, 0, 2, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (303462, Site.FivePrimeUtr, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501463, Site.FivePrimeUtr, Site.ThreePrimeUtr, 0, 2, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (502265, Site.FivePrimeUtr, Site.FivePrimeUtr, 0, 2, false, 138, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (502523, Site.FivePrimeUtr, Site.FivePrimeUtr, 0, 2, false, 267, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503713, Site.FivePrimeUtr, Site.FivePrimeUtr, 0, 0, false, 249, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (502671, Site.FivePrimeUtr, Site.FivePrimeUtr, 0, 2, false, 279, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400370, Site.FivePrimeUtr, Site.Cds, 0, 0, false, 15, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501749, Site.FivePrimeUtr, Site.Cds, 0, 1, false, 38, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503857, Site.FivePrimeUtr, Site.Cds, 0, 2, false, 40, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (401455, Site.FivePrimeUtr, Site.Cds, 0, 1, false, 20, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400674, Site.FivePrimeUtr, Site.Intergenic, 0, 0, false, 249, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (401709, Site.FivePrimeUtr, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301347, Site.FivePrimeUtr, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301424, Site.FivePrimeUtr, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300129, Site.FivePrimeUtr, Site.Intron, 0, 1, false, 91, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501001, Site.FivePrimeUtr, Site.Intron, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (402314, Site.FivePrimeUtr, Site.Intron, 0, 1, false, 195, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400960, Site.FivePrimeUtr, Site.Intron, 0, 0, false, 64, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400231, Site.Cds, Site.ThreePrimeUtr, 31, 2, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MNRPADPASF|gprrpsdanatprrpaadrdgeaqsn"),
        (400929, Site.Cds, Site.ThreePrimeUtr, 23, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MKSPYTRt|qqaqtgregrrqggetprrnsgagt"),
        (402996, Site.Cds, Site.ThreePrimeUtr, 129, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MDMIANVVEALKRDSASERGRSNQLSREVSGQSYLPPFIYTSI|aegrehpqarepkqthdsrpagra"),
        (500509, Site.Cds, Site.ThreePrimeUtr, 133, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MIRSYGMRWDCSSCIRTLGQRLDAPFNRELDCPCRLTLSSSPMS|hrrpdrdrgnggkaknded"),
        (402216, Site.Cds, Site.FivePrimeUtr, 111, 0, false, 144, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MGQRDLDTHERRRYIRRITTSANQRYLPDSRLVVQSA|pqttaprrrMDMIANVVEALKRDSASERGRSNQLSREVSGQSYLPPFIYTSILSNYL*"),
        (403599, Site.Cds, Site.FivePrimeUtr, 31, 1, false, 249, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MAATATGPRI|rtghMRLVTCGEGFLAMCPSFPSGCGNIDPHAKSAHADVPMPVQVIQSEIETLAKETISLHRRRSLCLIGDRVVPNIPGALSSGSSR*"),
        (503090, Site.Cds, Site.FivePrimeUtr, 199, 1, false, 150, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLI|sahgkrrprMIRSYGMRWDCSSCIRTLGQRLDAPFNRELDCPCRLTLSSSPMSQCLFNL*"),
        (400799, Site.Cds, Site.FivePrimeUtr, 33, 0, false, 312, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MGQRDLDTHER|krharMAYDPIYAILGHGKIATTLLENMKRLKLQDVSSVRPILPSVAVIGVQRYDIRPSLLGQPTRTGSSMRHYGCPPNACAECSSSFRQVQMDGICTWHPHNDEFASS*"),
        (501551, Site.Cds, Site.FivePrimeUtr, 140, 1, false, 258, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MVTRSTLTVISHIPTPDRSVEPIPPDQRRASLDRHVPCERPVQGQId|rtasptekprqatnvsifcwlgqlslfywqfkdssvdsrdgn*"),
        (501512, Site.Cds, Site.FivePrimeUtr, 41, 0, false, 249, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MVTVHPKGGSAERp|tc*"),
        (500650, Site.Cds, Site.FivePrimeUtr, 102, 2, false, 150, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MKERVRALPLICVRRSFSEPRSPVNANNCCAKRG|nagtnstrektpaddpilrnamgl*"),
        (302669, Site.Cds, Site.FivePrimeUtr, 193, 2, false, 186, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MEPEYQVFEPGSLIAVQLQARDMSCWYWIRTWRWRGLGVLMDQAPMRDLVAAHVRSVYTQCIAI|ttpaptrrkatwrevq*"),
        (303666, Site.Cds, Site.Cds, 62, 2, false, 88, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MHGCRTWWVHRNTKDAKYNHk|YHQGLIKWQCWRSHRLGHNKAYTLESPNF*"),
        (403286, Site.Cds, Site.Cds, 4, 1, false, 65, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "M|iRYFVQDERNQQTKYSQSVLRL*"),
        (301754, Site.Cds, Site.Cds, 37, 1, false, 212, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MSSGLSSCTAHS|yILSVLEIRGAGHIAGSPMGNRCTKKKPRNLEVLEPDSAQQNEALPLALVSPYFYRYCTTNNPLSVGQNQL*"),
        (300571, Site.Cds, Site.Cds, 262, 1, false, 158, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MHGCRTWWVHRNTKDAKYNHNLMVRDENFQFSSILAVYNKKIDVGHGAGHFSFPLFSCRRVGSRTPGCAMQLWATAPRSCVSLSALC|gALEAFACLHTGCPARRIRFLFVYHAQLEPLRKNTIPDVARSNEIRIGYTMSC*"),
        (301824, Site.Cds, Site.Cds, 142, 2, false, 79, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHY|sitivvppgeanfrki*"),
        (403958, Site.Cds, Site.Cds, 43, 0, false, 207, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MQVFCSVRSTGNTP|rfpvlqygrasl*"),
        (400848, Site.Cds, Site.Cds, 272, 1, false, 71, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MGKSRCSDPASSCLDSIGACVNSTEWVILSGHFRTEGHNNAGKEYTEDWQCACAGKLSKGPKACLQCKAHRIQAENKVEVEGRKNGKHDPt|nrwtw*"),
        (400268, Site.Cds, Site.Cds, 301, 0, false, 231, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPL|s*"),
        (503836, Site.Cds, Site.Intergenic, 23, 2, false, 339, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MRSRIAHi|neeqqrettktsgadapqaMNIKPEFRSRMLLFLLSYKLLSSRQLSAPPEAFSTTLRRAGGNGEFCSIHPAHSITPSLKVRLVIPVISCLITGKLRSNALTMSLYRRKNDNKGANVNPSARRVTAAVAVRVC*"),
        (300823, Site.Cds, Site.Intergenic, 32, 2, false, 198, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MDRRRRMSHVv|prrnrtntdrqrkhttarrgnrtqetrpsrerthapqtprgMRRVGPLGELFPPTNNRYFPHLYYLTGMSLSFAASADAGPSKTSYMFAGGQATQMLAWYMPVSDYG*"),
        (400250, Site.Cds, Site.Intergenic, 156, 0, false, 267, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MGKSRCSDPASSCLDSIGACVNSTEWVILSGHFRTEGHNNAGKEYTEDWQCA|gqgrkghaatqanstegrrpeksMLAHLHMVSSAQLRNKTFSDLTISSNIRSIMLRRVTTTLTLAASNGYDRYNATNTGEYADCSPMSFDSLYRTYGSAFYRFALCHTDVLA*"),
        (402320, Site.Cds, Site.Intergenic, 252, 0, false, 144, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MSPVIFSSCPACCRIFDSINPGLSSVEAILQVLALLVSRTFAHRGRQRVYTCSTLGARENIGYIIKSAIARMHALSRIISLTSY|sqqgqrrrpgrqngrkhghpqttaprrrMDMIANVVEALKRDSASERGRSNQLSREVSGQSYLPPFIYTSILSNYL*"),
        (303316, Site.Cds, Site.Intergenic, 205, 2, false, 129, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MLSRPTDAHKVRPPYSDPDLAGKRELLIHRCSPFLFYSYKIRLPRVLSGCKRASNFVILYGGYAVFHQ|sperpretaratrrarprdsghgktr*"),
        (502632, Site.Cds, Site.Intergenic, 67, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MWVNASLLRQSLWIILAVLHYV|takekad"),
        (400453, Site.Cds, Site.Intergenic, 217, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MSLVLRLHGHRRRNRALAPEKLETASVYVTKDHYADTTRPNGTKYCLSQFKGTRLPISQPTVPDAYHPSIRI|rkqtrgd"),
        (301812, Site.Cds, Site.Intergenic, 129, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MDRRRRMSHVVMGTTHFQKSGQNLPDFFIWPRGHESNHSTDER|rgphtq"),
        (402704, Site.Cds, Site.Intron, 74, 2, false, 324, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MSLVLRLHGHRRRNRALAPEKLETa|trasadernegdrgggkhnpkettekapdprgrrgaapttdgpqegasptspnrkngseasqgMPRAYMSPPTEIVSEKGPSSPSSVISVSEARGTGRGLFRQHRHCCCRDGLCLTQSAGLRIPASVKPANGTVILHHGKRRCGGKGGALSVITIRVLVDYNELSERISVS*"),
        (501464, Site.Cds, Site.Intron, 49, 1, false, 74, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MGYSAGLIVTRSKITT|erqnptredSKFLNPLGFPRLLQDDKVRRSPKR*"),
        (503215, Site.Cds, Site.Intron, 304, 1, false, 58, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MILPLLALSPSGHRCPRQWLYLQGLLHSLHHDSSCCSGPVTRSITFPAAQINRSSGAETVVVYVFWPQSSIRLYCPYAARHKILSPLAHLRYLNNIHSCSI|rtarahargGSFPAQRTPMYSSDHLKPL*"),
        (302158, Site.Cds, Site.Intron, 245, 2, false, 133, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCh|gkgtaprgrprrppkpttqpaenYYLTGMSLSFAASADAGPSKTSYMFAGGQATQMLAWYMPVSDYG*"),
        (503087, Site.Cds, Site.Intron, 81, 2, false, 51, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MVTRSTLTVISHIPTPDRSVEPIPPDQ|prrtepanpkktaggprnakeqaaqhrakgperggreeaqrpkrnqnttrggtrgprkgrapngsrregpkaqtrqktptagnrtarqqsprprrstrpaagggrpsakppkdvfivkvppndrtsalkaapptpgqradttpagegqtr"),
        (500739, Site.Cds, Site.Intron, 130, 0, false, 80, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MVTVHPKGGSAERPSDTHPKNVLMECAFNCLVFVVPESGRLAV|gggprrrhgaqaeegrrdgerhaagrghpgqqqt*"),
        (300540, Site.Cds, Site.Intron, 160, 2, false, 189, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MARGSVNKLCTSTLRISNSRVLGVIRPRVCRADGVALHKFHHPIRFLLPVVLP|krntkrpaerrkpnepeqrarpeqrrtphtgpasdqqhptnqegsc*"),
        (301743, Site.Cds, Site.Intron, 33, 2, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MLSRPTDAHKV|rkhgtrqttkgggtgsrptarhraattteandargrskhgeashdgtakrghrqtrqgsaqnnhtdanrrknhapqpkrtdd"),
        (500397, Site.Intergenic, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (302039, Site.Intergenic, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400206, Site.Intergenic, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (402731, Site.Intergenic, Site.ThreePrimeUtr, 0, 1, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301007, Site.Intergenic, Site.ThreePrimeUtr, 186, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MARGSVNKLCTSTLRISNSRVLGVIRPRVCRADGVALHKFHHPIRFLLPVVLPMSRYPPRNR*rderetttrprrqkgrs|rtqt"),
        (300108, Site.Intergenic, Site.ThreePrimeUtr, 309, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MEPEYQVFEPGSLIAVQLQARDMSCWYWIRTWRWRGLGVLMDQAPMRDLVAAHVRSVYTQCIAIMMKICSNTYFECVSISVRQGAPQASRICRVSFSFRFAGP*eppaqrqrtprtprrkqtgtghngrnaarrrgrrerpkgppengg|epr"),
        (503662, Site.Intergenic, Site.ThreePrimeUtr, 231, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSNRGRSDLSKVSCPEWNSIGSKHHISILTRSAASPRPLFLRAHSTSTQAKICSAGTRVASVPNVIGALRGLNPIWR*trasptrrpgatheagktpttaatpsagtrgskkgkrn|krpegraedpprrpeg"),
        (401582, Site.Intergenic, Site.ThreePrimeUtr, 249, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MRLVTCGEGFLAMCPSFPSGCGNIDPHAKSAHADVPMPVQVIQSEIETLAKETISLHRRRSLCLIGDRVVPNIPGALSSGSSR*reaaqdkpsqarreeghkgggngrrtreahapdsgarrptkprtqhkkepsege|nrtg"),
        (300566, Site.Intergenic, Site.FivePrimeUtr, 0, 0, false, 147, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (303917, Site.Intergenic, Site.FivePrimeUtr, 0, 0, false, 129, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (500757, Site.Intergenic, Site.FivePrimeUtr, 0, 2, false, 345, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300591, Site.Intergenic, Site.FivePrimeUtr, 0, 2, false, 210, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501649, Site.Intergenic, Site.FivePrimeUtr, 258, 0, true, 156, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSVFSVGLDNSLYFIGNLRTPLWIRETAIKVIRHSFWYRRYSTRAALRRKWKIYIRWRQPIECGGISFVILRHNPRRLSQTPHSAA*rhrtprgqkarparprsnqpragpptsqpgtgpgpeetpepsgaatrtptpra|tgkppetqrrdngyqvdthgd*"),
        (301063, Site.Intergenic, Site.FivePrimeUtr, 354, 0, true, 138, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSPCVRLTKRPLKFISRPCFLWLNEAYSRKAAVDPVIDSHRWSVSHRDQKSFGRDSHWGSYLHASLNRCPILNTCRHNCAGKPRRNIFIGVARGAFLVYVMWKIQVRRTSITQHGKTW*ptegetrnqtregdtnapdtdkhp|gaarathqthpkethgqttenvscchgndsfsekrsefarlfylaawa*"),
        (300215, Site.Intergenic, Site.FivePrimeUtr, 276, 1, true, 225, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MGNSSVRGFTLEWNSVQHIGQSLPAPSGGLACYVESNRLRALEAFACLHTGCPARRIRFLFVYHAQLEPLRKNTIPDVARSNEIRIGYTMSC*teshaqttgttaaprtparphaaphnqhdtqdaddrkrttrttahhtdr|atpnrwt*"),
        (401217, Site.Intergenic, Site.FivePrimeUtr, 324, 2, true, 267, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MNRPADPASFDRRLHQPLRFVLTSPLPVHAIAHPPQVLTWYISRGAAGVEAYVPLPPRRILLLGLISHGSIRVRVRGWDRGVTDANTLRYTTNSPWLRHYLHTSASVC*tadarpgpkkgaqdgrpegananrkqntprtpdrakqt|hrgkktrekhvgppsygvecatqeqnllrpndfvqypkhhvtqsndhphpssvqwi*"),
        (302660, Site.Intergenic, Site.Cds, 0, 0, false, 181, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301784, Site.Intergenic, Site.Cds, 0, 0, false, 43, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501156, Site.Intergenic, Site.Cds, 0, 0, false, 215, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (402290, Site.Intergenic, Site.Cds, 0, 0, false, 51, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503028, Site.Intergenic, Site.Cds, 246, 2, true, 50, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MRVRTPKEVDARPGLRPMHCPLSGARLLVNPYAPYVRDWRTLLSTATWGAWISFISSSEATCSVQPGAYLIHLAIFPSDKLY*rgrrrpaattpatrrkkpasqpgrtrkpapkrsrssrtkqtkrptprrrqpengd|evgdrt*"),
        (400177, Site.Intergenic, Site.Cds, 324, 0, true, 123, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MPRAYMSPPTEIVSEKGPSSPSSVISVSEARGTGRGLFRQHRHCCCRDGLCLTQSAGLRIPASVKPANGTVILHHGKRRCGGKGGALSVITIRVLVDYNELSERISVS*eetrpantrprgtrakrktggprdrgshpsprpqqnrprgpnkqgsqrgtkrahtp|SRCCDQTPRLGYGFLRVSITRMRYVQSHYTNPLWGKNSPYL*"),
        (500300, Site.Intergenic, Site.Cds, 345, 0, true, 87, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLDALPRAEPIFLTNVRVRASIGHTGLPLQTDKSRPSHLTHDL*naqphgqrdrgregprthagktnrdrtsaargaearkrkappqktrpptaapprttqs|kirkdppfrgrctevgdrt*"),
        (403607, Site.Intergenic, Site.Cds, 297, 0, true, 67, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MYWWPPPTHPPHVQALDLHGLCLNCVTSECQVHEDGLQYRGGGPRMHCKEISVHLIHRRYAELDKRLTSTDLLGVLGIRYFVQDERNQQTKYSQSVLRL*ertgattspdrkrgtppggrdteakqrrrnatpktkphgkgadkdeqtpp|rwtw*"),
        (403537, Site.Intergenic, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400784, Site.Intergenic, Site.Intergenic, 0, 0, false, 267, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400920, Site.Intergenic, Site.Intergenic, 0, 2, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (403821, Site.Intergenic, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503574, Site.Intergenic, Site.Intergenic, 234, 2, true, 138, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MLRSSRTSSTLHAVCSINLTNFKSVVRASVLNQAARDETKAYSVNIRDNSHFSVRCGMGNVGFRVVGGKSVPRCRSYP*qaagddgdgqktdpgkntrepgterkrprrq|kragtgrprtaktgsMGYSAGLIVTRSKITTGRRNHAAEPIVALLTVASRSEGCTSAHGRI*"),
        (403775, Site.Intergenic, Site.Intergenic, 270, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSPVIFSSCPACCRIFDSINPGLSSVEAILQVLALLVSRTFAHRGRQRVYTCSTLGARENIGYIIKSAIARMHALSRIISLTSYTNITRG*ptkdaaeadgrggeanergpsegast|rrqpad"),
        (403381, Site.Intergenic, Site.Intergenic, 138, 1, true, 312, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MNRDISTCLKLTVTPQRDYALSRPPAPLCTLGWKYSELGLPCHTSD*rdrtrnaahrhekrttrreagppratrrrpeggtrdg|eahtaqprrqgesattprktrrgktgeadgngtpgwlttrytqysdmgrlprhc*"),
        (502733, Site.Intergenic, Site.Intergenic, 138, 2, true, 135, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MGYSAGLIVTRSKITTGRRNHAAEPIVALLTVASRSEGCTSAHGRI*hrrgttsnerkahrknggaprkttrkgdaetr|ekrptrttkddtqpgpkrkkerarrrkrtpdqrdthrgggqMKERVRALPLICVRRSFSEPRSPVNANNCCAKRGHSSKASLHGVP*"),
        (301636, Site.Intergenic, Site.Intron, 0, 2, false, 357, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503510, Site.Intergenic, Site.Intron, 0, 1, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (403946, Site.Intergenic, Site.Intron, 0, 0, false, 106, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503541, Site.Intergenic, Site.Intron, 0, 2, false, 153, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501443, Site.Intergenic, Site.Intron, 156, 0, true, 129, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MVTRSTLTVISHIPTPDRSVEPIPPDQRRASLDRHVPCERPVQGQIEGPTPL*qktskkkpnntedhatgddrptkrrpagtqtrtqdp|qtkergrprtgrrrsgrsprnetnratttetpkrpadraghspgparhqktgetqeeqerktspersg*"),
        (401186, Site.Intergenic, Site.Intron, 249, 2, true, 189, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MRLVTCGEGFLAMCPSFPSGCGNIDPHAKSAHADVPMPVQVIQSEIETLAKETISLHRRRSLCLIGDRVVPNIPGALSSGSSR*reaaqdkpsqarreeghkgggngrrtreahapdsgarrptkprt|etstdtaqkppagatrpnrprnprrahqrgqetgraparqagkdtqrrpgrekrqttpaaggtpagqsatqhprgrtrrqeehnsdasvlfcavyg*"),
        (402276, Site.Intergenic, Site.Intron, 267, 2, true, 203, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MWYAPERWQDCVLESPAFWGSLSQRTIISNRDSSPLRIVLCQASKRYGISCERPTFAKRGTKWCTFVCQGARFALLLSRPRLGKLLRGF*kpkrepaqrsgrgqrkraerepagkagtngegnqqeragah|gkgqrraqILSGHFRTEGHNNAGKEYTEDWQCACAGKLSKGPKACLQCKAHRIQAENKVEVEGRKNGKHDPTAASR*"),
        (401987, Site.Intergenic, Site.Intron, 264, 0, true, 279, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQWDHKVQLLRSLDASIGHCPRTVPTLMVRLCGLRTLASTTALLTFEFHLPERRAYLLCQGRILDGKSSICDMPPSRSKILGTSRSND*tannagtrrggggspqetpaenaqgrgpqekqrsnatkeanpgrps|qkherrnndeeqtprgetrsanrpktgkgaghgtpepttnqgqgqsartaprMRSRYSNQIELRAGCESCRITPSCSAPGALGRGLFHQGMDTNREESLVLFASLPVKCDLGECSILSHRNVNEEHNVTRPATGLPHGNGVLDSC*"),
        (303171, Site.Intron, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301105, Site.Intron, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (401071, Site.Intron, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (403356, Site.Intron, Site.ThreePrimeUtr, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400299, Site.Intron, Site.ThreePrimeUtr, 58, 1, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MLAHLHMVSSAQLRNKTFSgraerqrpsepgthpkkqpqggkrtghrrgherppkrrpnrssetertnpqaqrkprgapprrsgeat|rnq"),
        (500247, Site.Intron, Site.ThreePrimeUtr, 105, 1, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MKERVRALPLICVRRSFSEPRSPVNANNCCAKRGHaegharrhpdssthrrnkpgaetghkqntrttrsnprterereshttsptgaar|rtetnptqgpraapakpa"),
        (503518, Site.Intron, Site.ThreePrimeUtr, 161, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MNIKPEFRSRMLLFLLSYKLLSSRQLSAPPEAFSTTLRRAGGNGEFCSIHPAHspahp|kaqrkratgtgtarag"),
        (403683, Site.Intron, Site.ThreePrimeUtr, 82, 2, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MAYDPIYAILGHGKIATTLLENMKRLKhrraqktrtdpea|erprgrreqradrtrperqkrsprd"),
        (502375, Site.Intron, Site.ThreePrimeUtr, 156, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MVTRSTLTVISHIPTPDRSVEPIPPDQRRASLDRHVPCERPVQGQIEGPTPL*qktskkkpkgpreggtaqap|rrrntaepkpkaaq"),
        (503746, Site.Intron, Site.ThreePrimeUtr, 132, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MVTVHPKGGSAERPSDTHPKNVLMECAFNCLVFVVPESGRLAVG*qaqpqrrpretqaaeptrptgpdqdtagsr|rqrrdrpgrk"),
        (302081, Site.Intron, Site.ThreePrimeUtr, 210, 2, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MWPVRASHAPPNIQSSRVNRKDQSLWSPRELVTLLKFRLRTLSVSLLKSHDHERALLPSCVIADDQLLRN*aeparkgaassedktaarrragrkprggrkrrprgggdadngrkpttraaterrrregqapaergkqatdgreqtetpqprpetrhhkgtprgpggr|peprd"),
        (400614, Site.Intron, Site.ThreePrimeUtr, 258, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MTFCKRTAVRLGSSSLNCVDDARRAPYNADLRPNLQRTSTIAARFRSLEHNWRNTTCRCRCLASMRIYIRKMVLGNWPSVAFYSLC*rrgartkrpkatatqkagerqepgthegketpprptkrggtreaqgsskkgpsgea|rgphnrkhh"),
        (400022, Site.Intron, Site.FivePrimeUtr, 0, 0, false, 264, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300833, Site.Intron, Site.FivePrimeUtr, 0, 2, false, 153, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400129, Site.Intron, Site.FivePrimeUtr, 0, 2, false, 138, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501490, Site.Intron, Site.FivePrimeUtr, 0, 1, false, 312, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (500625, Site.Intron, Site.FivePrimeUtr, 46, 1, false, 252, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MIRSYGMRWDCSSCIreppnetrarqpedesqqrarekqapqnarerhdatrpenntpnkqhaprnarep|rkrgegkheheaqddMQTKSKWFRTANRCIWTIPQPRHRPLLERHKVRGAQPGKSGRRILAASYSVTTSAGYVSQAYVPSESRMHCYTRHRTLDESSLV*"),
        (301725, Site.Intron, Site.FivePrimeUtr, 133, 1, false, 354, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MHGCRTWWVHRNTKDAKYNHNLMVRDENFQFSSILAVYNKKIDVgaqsnqnrgsptqpqpaasrtererrskqnedegqgkktaaaraqkaggntdqggtradagnarapgkpterarpaaeaktqpddqqqptgtagtqtrqkahpdqg|knpgtrtaraksatrqrnMSPCVRLTKRPLKFISRPCFLWLNEAYSRKAAVDPVIDSHRWSVSHRDQKSFGRDSHWGSYLHASLNRCPILNTCRHNCAGKPRRNIFIGVARGAFLVYVMWKIQVRRTSITQHGKTW*"),
        (303256, Site.Intron, Site.FivePrimeUtr, 180, 0, false, 354, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MCVRTIYITPGSARLLTLTRTALPHVHISVCPSCLPNDYGASDRPQMKSVPVGAFLTLVPataapqqkeetqktkqeherrrprrrarrgqrgppprrntepreedptntrrtkrrtattageasneqpqqttrsrregtrdkpgknadrhakprgparnstetak|nMSPCVRLTKRPLKFISRPCFLWLNEAYSRKAAVDPVIDSHRWSVSHRDQKSFGRDSHWGSYLHASLNRCPILNTCRHNCAGKPRRNIFIGVARGAFLVYVMWKIQVRRTSITQHGKTW*"),
        (502277, Site.Intron, Site.FivePrimeUtr, 204, 0, false, 360, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MRVRTPKEVDARPGLRPMHCPLSGARLLVNPYAPYVRDWRTLLSTATWGAWISFISSSEATCSVQPGAqqpkehdrnegtqrpprhaherpeaeerqgpaeetgaaepeggqhtentegqks|tgsarMLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMGHYICHGTMRDTPKRHYVMWPPGNRSSTHVWHFFCAVTAFSNCLPLS*"),
        (301019, Site.Intron, Site.FivePrimeUtr, 40, 0, false, 354, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MWPVRASHAPPNIqnqatqqdhtkkg|qrkkpgnadskgkkrhpptqhvsmcspykaaakihlqtlflma*"),
        (301268, Site.Intron, Site.FivePrimeUtr, 36, 1, false, 357, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MERPFALGATAKprksekdqtpgtpkpttepparqagkkdkaprpahsaagaptprgpktgtg|adntatclavqrssavetd*"),
        (503265, Site.Intron, Site.FivePrimeUtr, 119, 1, false, 339, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MWVNASLLRQSLWIILAVLHYVTRRAPRLLETPFSLRRSlrrrrtgrkrrderreedgkaragrkrhperrgkapdagrketgaatrnpnkgarettrqgn|gddenerrrrppgdey*"),
        (502609, Site.Intron, Site.FivePrimeUtr, 64, 0, false, 279, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MGYSAGLIVTRSKITTGRRNHggsrkrrqptkdgpkrttkaqqgtqrpptrqagggseedtaqkqpr|qgatqehskgtqpeehrngadqakdvqahathgsspsctaa*"),
        (501588, Site.Intron, Site.FivePrimeUtr, 345, 0, true, 135, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLDALPRAEPIFLTNVRVRASIGHTGLPLQTDKSRPSHLTHDL*naqphgp|hrgggqMKERVRALPLICVRRSFSEPRSPVNANNCCAKRGHSSKASLHGVP*"),
        (401500, Site.Intron, Site.FivePrimeUtr, 303, 2, true, 249, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLS*pqratrtarqrgraqnsrpqtrttgeerpngapspgrgkphtrtpqgrtprrpkggpra|entnnntnpegtghMRLVTCGEGFLAMCPSFPSGCGNIDPHAKSAHADVPMPVQVIQSEIETLAKETISLHRRRSLCLIGDRVVPNIPGALSSGSSR*"),
        (402267, Site.Intron, Site.FivePrimeUtr, 123, 0, true, 279, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MGQRDLDTHERRRYIRRITTSANQRYLPDSRLVVQSAPGCF*sttraegrehpgtesretprtqdttrgkarstspahqrgeptrprapqgkndggqgkrprpgtadreatghppkkrng|haredkapgqppgcgvgiqiklncapavshaglhqvvrrpgrsagdyfikvwtpigrnrsscshlyp*"),
        (303417, Site.Intron, Site.FivePrimeUtr, 138, 1, true, 285, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MDRRRRMSHVVMGTTHFQKSGQNLPDFFIWPRGHESNHSTDERLIG*ppeataekpneegprrhktahgkgkgt|arreagdatgqtattptrakeewvgyfsa*"),
        (501666, Site.Intron, Site.Cds, 0, 1, false, 174, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301608, Site.Intron, Site.Cds, 0, 1, false, 174, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300866, Site.Intron, Site.Cds, 0, 2, false, 258, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (303303, Site.Intron, Site.Cds, 0, 2, false, 8, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (502835, Site.Intron, Site.Cds, 128, 2, false, 112, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MFKLTQPMVARLRALLHETPLQGCCLQDAPAMLAVGCATRGPtkktqertgtkretpdqkhrrtqarprqatrpqtgr|NSWTSVSQGIQTASLTSCGSFPAQRTPMYSSDHLKPL*"),
        (302875, Site.Intron, Site.Cds, 92, 2, false, 181, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MNICKQRFFAGMQNSPRRDRIWAGLSEQPGlghrpgapnapqrtnpnrnhkdprprpqstttpttrpeqtgatgtapgt|RPQMKSVPVGAFLTLVPRPLICEKLSAPVKPCTSDLSSAKIASDRYQLVVNTLVAARPNR*"),
        (300915, Site.Intron, Site.Cds, 23, 2, false, 105, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MVGCSSTrepgdragrrattaqrtrkkratgragpqearhetr|KHNIGLRWLEIREPPSIEPRERYSAEDLIHRLWYL*"),
        (500622, Site.Intron, Site.Cds, 222, 0, false, 49, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLpqqtaqhkpgtenaarkarsptatgsrkktrtrhqenapaatpkhartgratrrtq|TVASRSEGCTSAHGRI*"),
        (503220, Site.Intron, Site.Cds, 177, 2, false, 39, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MQTKSKWFRTANRCIWTIPQPRHRPLLERHKVRGAQPGKSGRRILAASYSVTTSAGYVSaankegsrqqgaqateqrargqtprrptetegrpgsqetaka|dqangrsncpvtsvsrkgtrppgpapkstdpqqgaqehrraeaksrt"),
        (403114, Site.Intron, Site.Cds, 3, 1, false, 7, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "Meeqrrase|vfvedaerapsgprqqppkkpasapqrergqetk"),
        (502073, Site.Intron, Site.Cds, 147, 2, false, 83, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MSVFSVGLDNSLYFIGNLRTPLWIRETAIKVIRHSFWYRRYSTRAALRRaqrntangtsprqteqrktgteaspdggprsrgsattgas|tskgkywahrtavadrqvtp*"),
        (303997, Site.Intron, Site.Cds, 65, 0, false, 117, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MRRVGPLGELFPPTNNRYFPHlrkrqergttge|c*"),
        (503495, Site.Intron, Site.Cds, 360, 2, true, 79, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMGHYICHGTMRDTPKRHYVMWPPGNRSSTHVWHFFCAVTAFSNCLPLS*rkdktkrahdsgeerdkttrpagkt|ICSAGTRVASVPNVIGALRGLNPIWR*"),
        (502303, Site.Intron, Site.Cds, 135, 0, true, 108, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MKERVRALPLICVRRSFSEPRSPVNANNCCAKRGHSSKASLHGVP*aaqhdqkhngt|SVNIRDNSHFSVRCGMGNVGFRVVGGKSVPRCRSYP*"),
        (302595, Site.Intron, Site.Cds, 150, 1, true, 262, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MCQVTKIPQLPGTHDKHNIGLRWLEIREPPSIEPRERYSAEDLIHRLWYL*kattrgrteprttkrhhrkdrnrrrtdent|pinqsl*"),
        (503462, Site.Intron, Site.Cds, 345, 0, true, 20, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLDALPRAEPIFLTNVRVRASIGHTGLPLQTDKSRPSHLTHDL*naqphgqrdrgregprthagktnrdrtrdrreprratesareearregagpkkkgtgrseqg|aiayhyreakaprstdrtte"),
        (503351, Site.Intron, Site.Intergenic, 0, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300771, Site.Intron, Site.Intergenic, 0, 1, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400396, Site.Intron, Site.Intergenic, 0, 1, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (400739, Site.Intron, Site.Intergenic, 0, 2, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (503531, Site.Intron, Site.Intergenic, 71, 2, false, 234, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MIRSYGMRWDCSSCIRTLGQRLDagtgqtrtastpapqngrerkattstpeeknrtqgakaattrhkrpkskgatarrraperptpptrrenhgakksaepkqtgse|tkpkgaprekagrkrangearatkgtqqarkrggaqMLRSSRTSSTLHAVCSINLTNFKSVVRASVLNQAARDETKAYSVNIRDNSHFSVRCGMGNVGFRVVGGKSVPRCRSYP*"),
        (503827, Site.Intron, Site.Intergenic, 27, 0, false, 156, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MSNRGRSDLeknppaehpskrahpkgeqrktagdpqagretkqaaagprehkgk|tkqenpqrpseetMVTRSTLTVISHIPTPDRSVEPIPPDQRRASLDRHVPCERPVQGQIEGPTPL*"),
        (300085, Site.Intron, Site.Intergenic, 246, 0, false, 129, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCHtnktpkhnaasgagqpadtkdeetaarpgpargrpkertppranrq|hsardkeskttgqrtredpMNRKLSSMYHRIIRYHQGLIKWQCWRSHRLGHNKAYTLESPNF*"),
        (500459, Site.Intron, Site.Intergenic, 42, 0, false, 345, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MYPTPSRVESEPLSrgrkktgkqdeht|rpnsrgetptrrrerarrrregpkqktrarapMIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLDALPRAEPIFLTNVRVRASIGHTGLPLQTDKSRPSHLTHDL*"),
        (503424, Site.Intron, Site.Intergenic, 337, 0, false, 267, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMGHYICHGTMRDTPKRHYVMWPPGNRSSTHVWHFFCAVTAsrprptkqpdraakregrraprkpreattqqghapppeksrahsndpktaeeatpqnhperpddtrsrsrnraggrganaqqqk|etkgrrneaktanpdtspanvsyafqs*"),
        (503929, Site.Intron, Site.Intergenic, 222, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MIALRLPVRGGRSTTKSQNVGCAVRYRPDLVAVSIPCKGYRTISPPVSSCTYQTTSFEFLYSPPLILRSGNQGLpqqtaqhkpgtenaarkarsptatgsrkktrtrhqenapaatpkhartgratrrthterngpepgthagaak|hqrhpk"),
        (402368, Site.Intron, Site.Intergenic, 3, 2, false, 249, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "Mkrtartrraqdgrrepqhenpqqarghprrarenhrrqakpdnqtktggrap|qkggrrtqhrrtdhrdnakrarsshrphgkhqqqhkprghrphatsylrgrllgyvpvvsiwlrqhrppr*"),
        (502732, Site.Intron, Site.Intergenic, 183, 2, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MILPLLALSPSGHRCPRQWLYLQGLLHSLHHDSSCCSGPVTRSITFPAAQINRSSGAETVVpeggdkaqrkarredtrqarqdtrarpenknpeatahrettsdgddrpqrqkakggsrptatperaggtpkasg|erkapnr"),
        (502719, Site.Intron, Site.Intergenic, 252, 1, true, 129, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQTKSKWFRTANRCIWTIPQPRHRPLLERHKVRGAQPGKSGRRILAASYSVTTSAGYVSQAYVPSESRMHCYTRHRTLDESSLV*rrdqgtpeaa|apqageaerrskqsngtshagengnqpgpgrarrgpgrwpgk*"),
        (303380, Site.Intron, Site.Intergenic, 210, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MWPVRASHAPPNIQSSRVNRKDQSLWSPRELVTLLKFRLRTLSVSLLKSHDHERALLPSCVIADDQLLRN*aeparkgaassedktaarrragrkprggrkrrprgggdadngrk|rrkttg"),
        (300658, Site.Intron, Site.Intergenic, 348, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCHRESRAPEARAMLPGFLNCHAGVRVWPELAATVGI*prggrdprtrraqgtqperdskeekrpgsrggrg|hgkrqhs"),
        (303405, Site.Intron, Site.Intergenic, 186, 1, true, 198, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MSSGLSSCTAHSLGCLLQTSGMAGICWVSYQASPLPVHGKSTTMTIVHTSISKRAPPIQTPG*gghteqtppkeaaepnghdk|rtdrgntppraeatgprrrgpagsertrrkhpgacdglghwesysppritvtflisitsrvcpyplqhrqtrvprrqaicsqavrphkcspgicq*"),
        (500065, Site.Intron, Site.Intron, 0, 1, false, 194, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (303138, Site.Intron, Site.Intron, 0, 1, false, 28, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (300575, Site.Intron, Site.Intron, 0, 0, false, 153, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (301126, Site.Intron, Site.Intron, 0, 0, false, 4, Frame.Unknown, BFrame.NotPredicted, BFrame.NotPredicted, "."),
        (501934, Site.Intron, Site.Intron, 219, 0, false, 231, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MLDNSHIKIGPYLPRIFPPEVNVPYVPMSIEVLEAMTTLTSEVHRCWREVFHSTSTPVVPSEIAVRLNEPNGMrpsgrgrapanpa|ghtdhqtqttggqrrgqesegeppeaqptqtnapkraqrMSNRGRSDLSKVSCPEWNSIGSKHHISILTRSAASPRPLFLRAHSTSTQAKICSAGTRVASVPNVIGALRGLNPIWR*"),
        (501720, Site.Intron, Site.Intron, 44, 2, false, 74, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MVTVHPKGGSAERPrpgengepkktqggahspaaatgqgrshgtteprtehgrqrngsppqptgktepgdagqgtqrphdrqqarerppaggeprragekhrggr|agqptgprkgganVQLVRNWWVNPITVQTWRVWVVQP*"),
        (402804, Site.Intron, Site.Intron, 77, 2, false, 287, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MRLVTCGEGFLAMCPSFPSGCGNIDprpqqhaespaptaqrqrskarrpptnpnqkgaaarresqqkrtterrqtkrergegn|hkrekarperadsaaspegrsepqgrgrpqsgnataragadraGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLS*"),
        (400390, Site.Intron, Site.Intron, 159, 0, false, 79, Frame.InFrame, BFrame.InFrame, BFrame.InFrame, "MRLVTCGEGFLAMCPSFPSGCGNIDPHAKSAHADVPMPVQVIQSEIETLAKETgrrrrqadkgprrrgt|strghkkRVSITRMRYVQSHYTNPLWGKNSPYL*"),
        (400451, Site.Intron, Site.Intron, 246, 2, false, 25, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MLHRYLPAPRHCLQANRERIYQTTAVVRRLSAHYRSQLHKGCHGRGSRQVHSRICKVSSPSEHRGKLASFSRQEYVPYVMGNgepdprrhadgaaptrgqngerppdkdetehrrqgkrqgpngrrgg|grrantetggppeqetttsrqdtrtqgrrtsrprpqrergrprannqprtrreegtpqkktrdpgrqtnrhtrkpprpepkppkttqerrgshpdtertrtrptkehtfatvvtttnagkgaeprepkpphaaarna"),
        (503135, Site.Intron, Site.Intron, 3, 2, false, 66, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "Mhtgpaqedegsetgsgnqhrgrtgapahtqehkggtqedgkptktrp|rrrehetqegtgaskrqgeaeraakaadkaaqsrrrrsttppprrece*"),
        (302555, Site.Intron, Site.Intron, 93, 0, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MARGSVNKLCTSTLRISNSRVLGVIRPRVCRrkkaqakararr|tpkkgdhseprgrerraet"),
        (302644, Site.Intron, Site.Intron, 71, 0, false, 186, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.OutOfFrame, "MNRKLSSMYHRIIRYHQGLIKWQcprqregrrgsarspgkrardrpntrrrdhdrapgrsrtrrkpsqkhttgtgktrsgd|apapdrndprrqrpeggdacrpayplarrtlwdvcfkllvwlvfagyhtklapclsmgrvll*"),
        (302249, Site.Intron, Site.Intron, 129, 2, true, 29, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MVGCSSTRSLPYHLCKAYVNPYSAPIFPLARTPFRNQVYPLRR*pnrrptrptgphaektpregrdphaehrtqaprrrggrepaagrsrtahgppqgahgdhgeprgnrarqretaagsahrkpgrpktqqr|ntkkhparkteannqgaprekaknttggrppsrdtrrthaggqrrapksrqrkatlIADDQLLRN*"),
        (400526, Site.Intron, Site.Intron, 189, 1, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MQVFCSVRSTGNTPQVQSHLAIVRVLPVSTNETRPDVERTIGGRGNHYLRTDGREFGSAPCAI*ptdqnrr|aaergerptgrqrpqpknerstkgdprrhngkapeqtpgdepqtprrtrs"),
        (301630, Site.Intron, Site.Intron, 348, 0, true, 309, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCHRESRAPEARAMLPGFLNCHAGVRVWPELAATVGI*prggrdprtrraqgtqperdskeekrp|tkgqahhqtprerteptpaternpeeggparapqrrpptggekppdneaashnrcv*"),
        (401049, Site.Intron, Site.Intron, 324, 0, true, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.StopCodon, "MPRAYMSPPTEIVSEKGPSSPSSVISVSEARGTGRGLFRQHRHCCCRDGLCLTQSAGLRIPASVKPANGTVILHHGKRRCGGKGGALSVITIRVLVDYNELSERISVS*eetrpantrprgtrakrktggprdreerkdrrgtrkkpkadkppa|apgrgtqnqrqperrpprppapsrggperkraqarkgqkpnrqtstqtrktnntergrtparn"),
    };

    private static readonly (int Id, Site S5, Site S3, int C5, int P, bool Stop, int R3, Frame PepFrame, BFrame Arriba, BFrame SiteLevel, string Peptide)[] SequenceDependent =
    {
        (500978, Site.Intron, Site.FivePrimeUtr, 112, 2, false, 138, Frame.StopCodon, BFrame.StopCodon, BFrame.OutOfFrame, "MVTVHPKGGSAERPSDTHPKNVLMECAFNCLVFVVPE*dqptsnakraaagrqarqprrgpqtnn|paawatqld*"),
        (400829, Site.Intron, Site.ThreePrimeUtr, 123, 2, true, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.StopCodon, "MGQRDLDTHERRRYIRRITTSANQRYLPDSRLVVQSAPGCF*sttraegrehpgtesretprtqdttrgkarstspahqrgeptrprapqgkndggqgkrprpgtadreatghppkkrngaprraqqaddaadtaht|"),
        (303227, Site.Cds, Site.ThreePrimeUtr, 40, 0, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.OutOfFrame, "MDRRRRMSHVVMG|"),
        (501208, Site.Cds, Site.FivePrimeUtr, 34, 1, false, 150, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.InFrame, "MRQTDGLRCRL|*"),
        (302069, Site.ThreePrimeUtr, Site.Cds, 345, 1, false, 131, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.StopCodon, "MLTFGETAAFVPNSVLGIPLMVFWPIVSLLQYQRPGYKYVIKPVFLGQTYSPVVSQSLCLTPKVKVFVSYPFSSRMAIQEFSRARPLSLLTKRRRGQEVRLNFAISCSLHEPISGy|egpgrdpptgvpc*"),
        (403425, Site.ThreePrimeUtr, Site.Intergenic, 267, 1, false, 279, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.StopCodon, "MLAHLHMVSSAQLRNKTFSDLTISSNIRSIMLRRVTTTLTLAASNGYDRYNATNTGEYADCSPMSFDSLYRTYGSAFYRFALCHTDVLAw|grkegtatatgnssktrqphgkkttpgrtkrqdsppdae*"),
        (503464, Site.Cds, Site.Cds, 59, 2, false, 112, Frame.StopCodon, BFrame.StopCodon, BFrame.InFrame, "MRVRTPKEVDARPGLRPMH*|LVDNDCGLPLSGYVQLVRNWWVNPITVQTWRVWVVQP*"),
        (301816, Site.Cds, Site.Intron, 143, 0, false, 225, Frame.StopCodon, BFrame.StopCodon, BFrame.OutOfFrame, "MCQVTKIPQLPGTHDKHNIGLRWLEIREPPSIEPRERYSAEDLIHRL*|kerdetpggneprepdrqtrqqrntaesrpgnrkrtandggpndreksredqgpatpghnpshtpfdrats*"),
        (401285, Site.Cds, Site.FivePrimeUtr, 251, 2, false, 264, Frame.StopCodon, BFrame.StopCodon, BFrame.InFrame, "MSPVIFSSCPACCRIFDSINPGLSSVEAILQVLALLVSRTFAHRGRQRVYTCSTLGARENIGYIIKSAIARMHALSRIISLTS*|qnsrtarrpMQWDHKVQLLRSLDASIGHCPRTVPTLMVRLCGLRTLASTTALLTFEFHLPERRAYLLCQGRILDGKSSICDMPPSRSKILGTSRSND*"),
        (301079, Site.Cds, Site.Cds, 169, 1, false, 11, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.InFrame, "MARGSVNKLCTSTLRISNSRVLGVIRPRVCRADGVALHKFHHPIRFLLPVVLPMSR|*"),
        (502334, Site.Intron, Site.Intron, 112, 2, false, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.OutOfFrame, "MVTVHPKGGSAERPSDTHPKNVLMECAFNCLVFVVPE*dqptsnakraaagrqarqprrgpqtnnrreahepn|tagrpqgqhnptaphntgdqrqtkrgettrgqpqrepatrradrkqgtkqedtearkrretrrtaqtardaarsshgaetaeqtpkaepdrgrhtggggsrdrgrgadndsarqakqrnpanaatkpprrentatarrgtp"),
        (303688, Site.ThreePrimeUtr, Site.Cds, 348, 0, false, 90, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.StopCodon, "MERPFALGATAKFSLQDMIVLESDLRGWSMGSWLDRVKGYTRYAKHYNSWHLAVFCRVSFRRVSALLRCPTKRLIQGRYGCHRESRAPEARAMLPGFLNCHAGVRVWPELAATVGIc|lvvrcsygqlpharv*"),
        (503641, Site.Cds, Site.ThreePrimeUtr, 87, 2, false, 0, Frame.Unknown, BFrame.NotPredicted, BFrame.OutOfFrame, "MVTVHPKGGSAERPSDTHPKNVLMECAFN|"),
        (402784, Site.ThreePrimeUtr, Site.ThreePrimeUtr, 303, 1, false, 0, Frame.OutOfFrame, BFrame.OutOfFrame, BFrame.StopCodon, "MAATATGPRIQAREIIRSPQAVTRVSAVFTGDAYSDVHSTYVGTLNTGDKSAFKERAAILLYNKPYGRNVPLPKSQTLCPHLFTLLGWRTSIRKSTRSPLSw|rrgprtppgartktdtrqpaggpr"),
        (302103, Site.Intron, Site.Intergenic, 220, 2, false, 0, Frame.StopCodon, BFrame.StopCodon, BFrame.OutOfFrame, "MEPEYQVFEPGSLIAVQLQARDMSCWYWIRTWRWRGLGVLMDQAPMRDLVAAHVRSVYTQCIAIMMKICSNTY*agkgppraknrqrktptqkrrrttheahakqp|qgrdga"),
        (502602, Site.Cds, Site.Cds, 191, 1, false, 86, Frame.StopCodon, BFrame.StopCodon, BFrame.OutOfFrame, "MFKLTQPMVARLRALLHETPLQGCCLQDAPAMLAVGCATRGPTNNPSYKGMGGRETYLAQIAT*|dpncksdilrlfscatysyvfqrspqttieqrptrprdraqrppsr"),
    };
}
