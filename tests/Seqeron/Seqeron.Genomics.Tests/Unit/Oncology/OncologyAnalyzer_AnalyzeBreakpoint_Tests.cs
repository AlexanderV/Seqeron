// ONCO-FUSION-003 — Fusion Breakpoint Analysis
// Evidence: docs/Evidence/ONCO-FUSION-003-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-FUSION-003.md
// Source: Uhrig et al. (2021). Genome Research 31(3):448-460 (Arriba output spec:
//         https://github.com/suhrig/arriba/wiki/05-Output-files — reading_frame, site).
//         Murphy & Elemento (2016). AGFusion (model.py: cds_5prime + cds_3prime; translate;
//         protein[0:find("*")]; out-of-frame trims to whole codons).
//         Badger & Olsen (1999). Mol Biol Evol 16(4):512-524 (reading frame in triplets).

using Site = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointSite;
using Frame = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointFrameStatus;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_AnalyzeBreakpoint_Tests
{
    private static OncologyAnalyzer.FusionBreakpoint Bp(
        Site site5, Site site3, int fivePrimeCodingBases, int threePrimeStartPhase) =>
        new("EML4", "ALK", site5, site3, fivePrimeCodingBases, threePrimeStartPhase);

    #region AnalyzeBreakpoint — reading-frame consequence

    // M1 — (9 - 0) % 3 == 0, both CDS → in-frame (AGFusion frame rule; triplet reading).
    [Test]
    public void AnalyzeBreakpoint_InFramePhase0_InFrame()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 9, 0));

        Assert.Multiple(() =>
        {
            Assert.That(result.FrameStatus, Is.EqualTo(Frame.InFrame),
                "(9 - 0) mod 3 == 0: the 3' partner stays in phase, so the junction is in-frame.");
            Assert.That(result.BreakpointInCoding, Is.True, "Both breakpoints are CDS → coding-to-coding junction.");
        });
    }

    // M2 — (10 - 1) % 3 == 0 → in-frame.
    [Test]
    public void AnalyzeBreakpoint_InFramePhase1_InFrame()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 10, 1));

        Assert.That(result.FrameStatus, Is.EqualTo(Frame.InFrame),
            "(10 - 1) mod 3 == 0 keeps the 3' partner in phase (AGFusion frame rule).");
    }

    // M3 — (11 - 2) % 3 == 0 → in-frame.
    [Test]
    public void AnalyzeBreakpoint_InFramePhase2_InFrame()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 11, 2));

        Assert.That(result.FrameStatus, Is.EqualTo(Frame.InFrame),
            "(11 - 2) mod 3 == 0 keeps the 3' partner in phase (AGFusion frame rule).");
    }

    // M4 — (10 - 0) % 3 == 1 != 0 → out-of-frame.
    [Test]
    public void AnalyzeBreakpoint_OutOfFrame_OutOfFrame()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 10, 0));

        Assert.That(result.FrameStatus, Is.EqualTo(Frame.OutOfFrame),
            "(10 - 0) mod 3 == 1 != 0: the reading frame is shifted, so the junction is out-of-frame.");
    }

    // M5 — (9 - 1) % 3 == 2 != 0 → out-of-frame.
    [Test]
    public void AnalyzeBreakpoint_OutOfFramePhase1_OutOfFrame()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 9, 1));

        Assert.That(result.FrameStatus, Is.EqualTo(Frame.OutOfFrame),
            "(9 - 1) mod 3 == 2 != 0: out-of-frame (AGFusion frame rule).");
    }

    // M6 — 3' breakpoint in the 3' gene's 5'UTR with a coding 5' partner: Arriba still predicts the peptide
    // (reading_frame '.' only when the 5' breakpoint does not overlap a coding region) → codon-phase rule.
    [Test]
    public void AnalyzeBreakpoint_ThreePrimeFivePrimeUtr_FrameFromPhaseRule()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.FivePrimeUtr, 9, 0));

        Assert.Multiple(() =>
        {
            Assert.That(result.FrameStatus, Is.EqualTo(Frame.InFrame), "(9 - 0) mod 3 == 0.");
            Assert.That(result.BreakpointInCoding, Is.False, "Only one breakpoint is CDS.");
        });
    }

    // M7 — 5' breakpoint in the 5' gene's 3'UTR: the whole 5' CDS incl. its stop precedes the junction →
    // Arriba reading_frame "stop-codon" (annotate_protein_domains.cpp is_in_frame; consistent with DetectFusions).
    [Test]
    public void AnalyzeBreakpoint_FivePrimeThreePrimeUtr_StopCodon()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.ThreePrimeUtr, Site.Cds, 9, 0));

        Assert.That(result.FrameStatus, Is.EqualTo(Frame.StopCodon));
    }

    // M7b — 5' breakpoint in the 5'UTR / intergenic: no coding region in the 5' part → '.' (NotPredicted).
    [TestCase(Site.FivePrimeUtr)]
    [TestCase(Site.Intergenic)]
    public void AnalyzeBreakpoint_FivePrimeNoCodingRegion_NotPredicted(Site site5)
    {
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(Bp(site5, Site.Cds, 9, 0)).FrameStatus, Is.EqualTo(Frame.NotPredicted));
    }

    // M7c — 3' breakpoint in the 3'UTR / intergenic: no 3' residue in its own frame → out-of-frame.
    [TestCase(Site.ThreePrimeUtr)]
    [TestCase(Site.Intergenic)]
    public void AnalyzeBreakpoint_ThreePrimeNoCodingRegion_OutOfFrame(Site site3)
    {
        Assert.That(OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, site3, 9, 0)).FrameStatus, Is.EqualTo(Frame.OutOfFrame));
    }

    // M7d — AnalyzeBreakpoint and DetectFusions share the site rules (same Arriba reading_frame value).
    [Test]
    public void AnalyzeBreakpoint_AgreesWithDetectFusionsFrameForEverySitePair()
    {
        foreach (Site s5 in Enum.GetValues<Site>())
        foreach (Site s3 in Enum.GetValues<Site>())
        foreach ((int b, int ph) in new[] { (9, 0), (10, 0), (11, 2) })
        {
            var analysis = OncologyAnalyzer.AnalyzeBreakpoint(Bp(s5, s3, b, ph)).FrameStatus;
            var candidate = new OncologyAnalyzer.FusionCandidate("A", "B", 5, 0, 3, FivePrimeCodingBases: b,
                ThreePrimeStartPhase: ph, Site5Prime: s5, Site3Prime: s3);
            var calls = OncologyAnalyzer.DetectFusions(new[] { candidate });
            Assert.That(calls, Has.Count.EqualTo(1), $"{s5}/{s3}");
            var expected = analysis switch
            {
                Frame.InFrame => OncologyAnalyzer.FusionReadingFrame.InFrame,
                Frame.OutOfFrame => OncologyAnalyzer.FusionReadingFrame.OutOfFrame,
                Frame.StopCodon => OncologyAnalyzer.FusionReadingFrame.StopCodon,
                _ => OncologyAnalyzer.FusionReadingFrame.Unknown,
            };
            Assert.That(calls[0].ReadingFrame, Is.EqualTo(expected), $"{s5}/{s3}/{b}/{ph}");
        }
    }

    // C1 — the analysis carries the partner symbols through unchanged.
    [Test]
    public void AnalyzeBreakpoint_PreservesPartners()
    {
        var result = OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 9, 0));

        Assert.Multiple(() =>
        {
            Assert.That(result.Gene5Prime, Is.EqualTo("EML4"), "5' partner is carried through.");
            Assert.That(result.Gene3Prime, Is.EqualTo("ALK"), "3' partner is carried through.");
            Assert.That(result.Site5Prime, Is.EqualTo(Site.Cds), "5' site is carried through.");
            Assert.That(result.Site3Prime, Is.EqualTo(Site.Cds), "3' site is carried through.");
        });
    }

    // S2 — phase outside {0,1,2} for a CDS-CDS junction is invalid (delegates to IsInFrame validation).
    [Test]
    public void AnalyzeBreakpoint_InvalidPhase_Throws()
    {
        Assert.That(() => OncologyAnalyzer.AnalyzeBreakpoint(Bp(Site.Cds, Site.Cds, 9, 3)),
            NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(),
            "A coding-start phase must be 0, 1, or 2 (a codon offset).");
    }

    // A3-5: a value that is no site (InFrame before)
    [TestCase(99, 0)]
    [TestCase(0, 77)]
    [TestCase(0, -1)]
    public void AnalyzeBreakpoint_UndefinedSite_Throws(int site5, int site3) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.AnalyzeBreakpoint(Bp((Site)site5, (Site)site3, 9, 0)));

    #endregion

    #region PredictFusionProtein — chimeric CDS, translation, first-stop truncation

    // M8 — chimeric ATGAAA|GATGGT → ATG AAA GAT GGT → MKDG; in-frame, no stop.
    [Test]
    public void PredictFusionProtein_InFrameNoStop_TranslatesFullPeptide()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 6, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(p.Peptide, Is.EqualTo("MKDG"),
                "ATG=M, AAA=K, GAT=D, GGT=G (NCBI Table 1); AGFusion translate of the chimeric CDS.");
            Assert.That(p.Effect, Is.EqualTo(Frame.InFrame), "6 - 0 mod 3 == 0 → in-frame.");
            Assert.That(p.HasPrematureStop, Is.False, "No stop codon before the end of the ORF.");
        });
    }

    // M9 — chimeric ATGAAA|GATTAAGGT → ATG AAA GAT TAA(stop) → MKD; premature stop.
    [Test]
    public void PredictFusionProtein_PrematureStop_TruncatesAtStop()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 6, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATTAAGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(p.Peptide, Is.EqualTo("MKD"),
                "TAA is a stop codon; AGFusion truncates at the first stop: protein[0:find('*')].");
            Assert.That(p.HasPrematureStop, Is.True, "A stop codon was reached before the ORF end.");
        });
    }

    // S1 — the premature-stop case also flips HasPrematureStop. That is not the stop-codon of Arriba, which is about a stop codon before the junction: here the stop codon lies behind it and the frame is in-frame.
    [Test]
    public void PredictFusionProtein_PrematureStop_FlagsStopCodon()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 6, threePrimeStartPhase: 0);

        var noStop = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT"));
        var withStop = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATTAAGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(noStop.HasPrematureStop, Is.False, "No stop → flag false.");
            Assert.That(withStop.HasPrematureStop, Is.True, "The peptide ends one codon before the end of the chimeric CDS.");
            Assert.That(withStop.Effect, Is.EqualTo(Frame.InFrame), "Arriba is_in_frame: no stop codon before the junction.");
        });
    }

    // M10 — 5' prefix off the codon boundary, 3' starts at native phase 0: ATGA(4 ≡ phase 1) + AAGGT(phase 0).
    // The 3' partner is read shifted relative to its native frame, so this is OUT-OF-FRAME under the Arriba
    // reading_frame model ("whether the 3' gene is fused in-frame or out-of-frame"): (4 - 0) mod 3 == 1 ≠ 0.
    // (AGFusion would label the *contiguous ORF* "in-frame (with mutation)" because len(chimeric) is a multiple
    // of 3, but the repo models Arriba's two-way 3'-gene-frame call, not AGFusion's three-way ORF-continuity call.)
    [Test]
    public void PredictFusionProtein_MidCodonJunctionPhaseMismatch_OutOfFrame()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 4, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGA", "AAGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(p.ChimericCds, Is.EqualTo("ATGAAAGGT"),
                "5' prefix [0:4]='ATGA' joined to 3' suffix [0:]='AAGGT' (AGFusion concat).");
            Assert.That(p.Effect, Is.EqualTo(Frame.OutOfFrame),
                "(4 - 0) mod 3 == 1 ≠ 0: the 3' partner is read frameshifted → out-of-frame (Arriba reading_frame).");
            Assert.That(p.Peptide, Is.EqualTo("MKG"),
                "ATG=M, AAA=K, GGT=G: the 9-base chimeric CDS still translates cleanly even though the 3' gene is frameshifted.");
        });
    }

    // M10b — genuinely in-frame mid-codon junction: 5' contributes 4 bases (phase 1) and the 3' suffix begins at
    // its native phase 1, so the frames are compatible: (4 - 1) mod 3 == 0 → in-frame. 3' CDS 'TAAGGT' sliced at
    // offset 1 gives the suffix 'AAGGT'; chimeric ATGA + AAGGT = ATGAAAGGT → ATG AAA GGT → MKG. (AGFusion frame
    // rule: len(cds5)=4 (1/3 frac) and len(cds3)=5 (2/3 frac) complement → in-frame.)
    [Test]
    public void PredictFusionProtein_MidCodonJunctionPhaseMatch_InFrame()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 4, threePrimeStartPhase: 1);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGA", "TAAGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(p.ChimericCds, Is.EqualTo("ATGAAAGGT"),
                "5' prefix [0:4]='ATGA' joined to 3' suffix [1:]='AAGGT' (AGFusion concat).");
            Assert.That(p.Effect, Is.EqualTo(Frame.InFrame),
                "(4 - 1) mod 3 == 0: the 3' partner is read in its native frame → in-frame.");
            Assert.That(p.Peptide, Is.EqualTo("MKG"),
                "ATG=M, AAA=K, GGT=G: the junction completes a codon across the breakpoint.");
        });
    }

    // AGFusion model.py oracle (executed with Biopython 1.8x translate; see F20): for whole-codon 3' CDS the effect is
    // in-frame iff len(cds5)+len(cds3) is a multiple of 3, and a 3' offset j3 >= 3 is a legal CDS position.
    // 5' CDS ATGAAAGGGCCC, 3' CDS AAAGATTGGTAA:
    //   (j5=6, j3=3)  → ATGAAA+GATTGGTAA   in-frame                    protein MKDW*  → MKDW
    //   (j5=6, j3=6)  → ATGAAA+TGGTAA      in-frame                    protein MKW*   → MKW
    //   (j5=7, j3=4)  → ATGAAAG+ATTGGTAA   in-frame (with mutation)    protein MKDW*  → MKDW
    //   (j5=7, j3=3)  → ATGAAAG+GATTGGTAA  out-of-frame                protein MKGLV  (trim 15) → MKGL (no stop: AGFusion [0:-1])
    // The stop codon of the first three is the last codon: the regular end of the protein, not a premature stop (WP28, A3-3; the flag was true for every stop codon before).
    [TestCase(6, 3, "ATGAAAGATTGGTAA", Frame.InFrame, "MKDW", false, false)]
    [TestCase(6, 6, "ATGAAATGGTAA", Frame.InFrame, "MKW", false, false)]
    [TestCase(7, 4, "ATGAAAGATTGGTAA", Frame.InFrame, "MKDW", false, true)]
    [TestCase(7, 3, "ATGAAAGGATTGGTAA", Frame.OutOfFrame, "MKGLV", false, false)]
    public void PredictFusionProtein_ThreePrimeOffsetBeyondPhase_MatchesAgFusionOracle(
        int j5, int j3, string chimeric, Frame effect, string peptide, bool stop, bool withMutation)
    {
        var p = OncologyAnalyzer.PredictFusionProtein(Bp(Site.Cds, Site.Cds, j5, j3), ("ATGAAAGGGCCC", "AAAGATTGGTAA"));

        Assert.Multiple(() =>
        {
            Assert.That(p.ChimericCds, Is.EqualTo(chimeric));
            Assert.That(p.Effect, Is.EqualTo(effect));
            Assert.That(p.Peptide, Is.EqualTo(peptide),
                "AGFusion drops the last residue when no stop exists ([0:find('*')] = [0:-1]); this implementation keeps it.");
            Assert.That(p.HasPrematureStop, Is.EqualTo(stop));
            Assert.That(p.InFrameWithMutation, Is.EqualTo(withMutation));
        });
    }

    // HasPrematureStop: the first stop codon is not the last whole codon of the chimeric CDS (WP28, A3-3). The 5' part is ATGAAA. Before, the flag was true for every stop codon.
    [TestCase("GATTAA", "MKD", false)]       // natural stop codon
    [TestCase("GATTAAG", "MKD", false)]      // one or two bases behind it are no codon
    [TestCase("GATTAAGT", "MKD", false)]
    [TestCase("GATTAATAA", "MKD", true)]     // a second stop codon: the first one is premature
    [TestCase("TAAGAT", "MK", true)]
    [TestCase("TAA", "MK", false)]
    [TestCase("GATG", "MKD", false)]         // no stop codon
    public void PredictFusionProtein_StopCodon_IsPrematureOnlyBeforeTheLastCodon(string suffix, string peptide, bool premature)
    {
        var p = OncologyAnalyzer.PredictFusionProtein(Bp(Site.Cds, Site.Cds, 6, 0), ("ATGAAA", suffix));
        Assert.That((p.Peptide, p.HasPrematureStop, p.Effect), Is.EqualTo((peptide, premature, Frame.InFrame)));
    }

    // Arriba is_in_frame "stop-codon": a stop codon with >= 2 bases from the 5' partner precedes the junction.
    // 5' CDS ATGAAAGGGTAA, 3' CDS AAAGATTGGTAA (AGFusion oracle protein MKG*...):
    //   j5=12 → TAA entirely in the 5' part → StopCodon;  j5=11 → TAA has 2 bases from 5' → StopCodon;
    //   j5=10 (j3=1) → T from 5' + AA from 3' → stop is in the 3' part → in-frame (with mutation), peptide MKG, stop flagged.
    [TestCase(12, 0, Frame.StopCodon)]
    [TestCase(11, 0, Frame.StopCodon)]
    [TestCase(10, 1, Frame.InFrame)]
    public void PredictFusionProtein_StopBeforeJunction_StopCodon(int j5, int j3, Frame effect)
    {
        var p = OncologyAnalyzer.PredictFusionProtein(Bp(Site.Cds, Site.Cds, j5, j3), ("ATGAAAGGGTAA", "AAAGATTGGTAA"));

        Assert.Multiple(() =>
        {
            Assert.That(p.Peptide, Is.EqualTo("MKG"));
            Assert.That(p.HasPrematureStop, Is.True);
            Assert.That(p.Effect, Is.EqualTo(effect));
        });
    }

    // M11 — out-of-frame: ATGAA(5) + GATGGT(6) → ATGAAGATGGT(11), trim to 9 → ATG AAG ATG → MKM.
    [Test]
    public void PredictFusionProtein_OutOfFrame_TrimsAndShifts()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 5, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAA", "GATGGT"));

        Assert.Multiple(() =>
        {
            Assert.That(p.Effect, Is.EqualTo(Frame.OutOfFrame), "5 - 0 mod 3 == 2 != 0 → out-of-frame.");
            Assert.That(p.ChimericCds, Is.EqualTo("ATGAAGATGGT"), "5' prefix 'ATGAA' ++ 3' suffix 'GATGGT'.");
            Assert.That(p.Peptide, Is.EqualTo("MKM"),
                "AGFusion trims to whole codons (9): ATG=M, AAG=K, ATG=M; trailing 'GT' is dropped.");
        });
    }

    // M12 — chimeric CDS composition is the 5' prefix concatenated with the 3' suffix.
    [Test]
    public void PredictFusionProtein_ChimericCds_ConcatenatesPrefixSuffix()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 6, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT"));

        Assert.That(p.ChimericCds, Is.EqualTo("ATGAAAGATGGT"),
            "ChimericCds = transcript1[0:6] + transcript2[0:] = 'ATGAAA' + 'GATGGT' (AGFusion).");
    }

    // S3 — empty 3' suffix (junction3 == 3' CDS length): peptide is the translation of the 5' prefix only.
    [Test]
    public void PredictFusionProtein_EmptyThreePrimeSuffix_PeptideFromFivePrime()
    {
        // junction3 = 0 here but the 3' CDS is empty, so the suffix is empty.
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 6, threePrimeStartPhase: 0);

        var p = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", ""));

        Assert.Multiple(() =>
        {
            Assert.That(p.ChimericCds, Is.EqualTo("ATGAAA"), "Empty 3' suffix → chimeric CDS is the 5' prefix.");
            Assert.That(p.Peptide, Is.EqualTo("MK"), "ATG=M, AAA=K from the 5' prefix alone.");
        });
    }

    // Validation — null 3' CDS is invalid input.
    [Test]
    public void PredictFusionProtein_NullCds_Throws()
    {
        var bp = Bp(Site.Cds, Site.Cds, 6, 0);

        Assert.That(() => OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", null!)),
            NUnit.Framework.Throws.ArgumentNullException, "A CDS sequence must be supplied.");
    }

    // Validation — a 5' prefix length beyond the 5' CDS is out of range.
    [Test]
    public void PredictFusionProtein_OffsetOutOfRange_Throws()
    {
        var bp = Bp(Site.Cds, Site.Cds, fivePrimeCodingBases: 99, threePrimeStartPhase: 0);

        Assert.That(() => OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT")),
            NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(),
            "The 5' prefix length cannot exceed the 5' CDS length.");
    }

    #endregion
}
