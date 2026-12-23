// ONCO-NEO-001 — Neoantigen Candidate Peptide Window Generation
// Evidence: docs/Evidence/ONCO-NEO-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-NEO-001.md
// Source: Hundal J et al. (2020). pVACtools. Cancer Immunol Res 8(3):409-420.
//         https://doi.org/10.1158/2326-6066.CIR-19-0401
//         Li Y et al. (2020). ProGeo-neo. BMC Med Genomics 13:52.
//         https://doi.org/10.1186/s12920-020-0683-4
//         Wells DK et al. (2020). TESLA. Cell 183(3):818-834.
//         https://doi.org/10.1016/j.cell.2020.09.015
//
// Expected windows below are derived BY HAND from the windowing definition (every length-k window
// of the mutant protein that spans the mutated residue; k in 8..14 for class I (NetMHCpan-4.1 window);
// wild-type agretope at
// the same coordinates) — NOT copied from the implementation output.
// Reference protein (1-based): M1 K2 T3 A4 Y5 I6 A7 K8 Q9 R10 S11 T12 V13 W14 L15 N16 D17 E18 F19 G20 H21.
//
// pVACseq rules (audit A1-7): the per-length variant drop, the supported-residue trimming and the mutantResidue
// validation are locked by expected sets produced by tools/review/oracles/B26/pvacseq_windows.py, a line-by-line copy of
// pVACtools pvactools/lib/fasta_generator.py (l.70-96, 184-209, 254-298), run_utils.py (l.172-179) and output_parser.py
// (l.564-583, 1031), version pvactools 7.1.7 (= GitHub master, fetched 2026-12-23). Regenerate the [TestCase] lines with
//   python3 -I tools/review/oracles/B26/pvacseq_windows.py --testcases
// and run the randomised 6 000-case equivalence ([Explicit], below) with
//   python3 -I tools/review/oracles/B26/pvacseq_windows.py --dump 6000 20261223 > cases.tsv
//   SEQERON_PVACSEQ_CASES=cases.tsv dotnet test ... --filter "FullyQualifiedName~OncologyAnalyzer_GenerateNeoantigenPeptides_Tests"

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_GenerateNeoantigenPeptides_Tests
{
    private const string WildType = "MKTAYIAKQRSTVWLNDEFGH"; // length 21

    #region GenerateNeoantigenPeptides

    // M1 — Y5C, single length k=9. p=5 is < k-1 from the N-terminus, so starts s=1..5 → 5 windows. Li (2020).
    [Test]
    public void GenerateNeoantigenPeptides_SingleLengthNearNTerminus_FiveWindows()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 9, maxLength: 9);

        int[] expectedStarts = { 1, 2, 3, 4, 5 };
        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(5),
                "p=5 with k=9: starts s in [max(1,5-8)=1, min(5,21-9+1=13)=5] → 5 windows (Li 2020)");
            Assert.That(peptides.Select(p => p.StartPosition), Is.EqualTo(expectedStarts),
                "windows start at positions 1..5, each spanning position 5");
            Assert.That(peptides.All(p => p.Length == 9), Is.True, "all windows are 9-mers");
        });
    }

    // M2 — Y5C, default range k=8..14 (NetMHCpan-4.1 class I window). Each of the 7 lengths yields 5 windows
    // (p=5 near N-terminus; for every k≤14 the right clamp min(5,21-k+1) is still 5) → 35 total. Reynisson (2020).
    [Test]
    public void GenerateNeoantigenPeptides_DefaultClassIRange_ThirtyFivePeptides()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(35),
                "k=8..14, 5 windows each (p=5) → 35 candidate peptides (Reynisson 2020 NetMHCpan-4.1 8-14mer; Li 2020 windowing)");
            for (int k = 8; k <= 14; k++)
            {
                int len = k;
                Assert.That(peptides.Count(p => p.Length == len), Is.EqualTo(5), $"5 {len}-mers");
            }
            // Ordered by length ascending then start ascending (INV-06).
            Assert.That(peptides[0].Length, Is.EqualTo(8), "ordered length-ascending: first is an 8-mer");
            Assert.That(peptides[peptides.Count - 1].Length, Is.EqualTo(14), "ordered length-ascending: last is a 14-mer");
        });
    }

    // M3 — Y5C, first 8-mer window: mutant MKTACIAK vs WT MKTAYIAK, offset 4 (C replaces Y). Wells (2020) agretope.
    [Test]
    public void GenerateNeoantigenPeptides_FirstEightMer_ExactMutantAndWildTypePair()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 8, maxLength: 8);

        OncologyAnalyzer.NeoantigenPeptide first = peptides[0];
        Assert.Multiple(() =>
        {
            Assert.That(first.StartPosition, Is.EqualTo(1), "first 8-mer starts at position 1");
            Assert.That(first.MutantPeptide, Is.EqualTo("MKTACIAK"),
                "mutant 8-mer at positions 1-8 with Y5→C (derived from WT MKTAYIAK)");
            Assert.That(first.WildTypePeptide, Is.EqualTo("MKTAYIAK"),
                "wild-type agretope at the same coordinates (Wells 2020)");
            Assert.That(first.MutationOffset, Is.EqualTo(4), "mutated residue (position 5) is at 0-based offset 4");
            Assert.That(first.MutantPeptide[first.MutationOffset], Is.EqualTo('C'), "mutant residue at the offset");
            Assert.That(first.WildTypePeptide[first.MutationOffset], Is.EqualTo('Y'), "original residue at the offset");
        });
    }

    // M3b — Y5C, last 8-mer window: start 5 → mutant CIAKQRST vs WT YIAKQRST, offset 0. Li (2020).
    [Test]
    public void GenerateNeoantigenPeptides_LastEightMer_MutationAtWindowStart()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 8, maxLength: 8);

        OncologyAnalyzer.NeoantigenPeptide last = peptides[^1];
        Assert.Multiple(() =>
        {
            Assert.That(last.StartPosition, Is.EqualTo(5), "last 8-mer starts at position 5 (mutation at window start)");
            Assert.That(last.MutantPeptide, Is.EqualTo("CIAKQRST"), "positions 5-12 with Y5→C");
            Assert.That(last.WildTypePeptide, Is.EqualTo("YIAKQRST"), "wild-type agretope");
            Assert.That(last.MutationOffset, Is.EqualTo(0), "mutation is the first residue of this window");
        });
    }

    // M4 — every default peptide spans the mutation and differs from WT only at the offset. Li/Wells (2020).
    [Test]
    public void GenerateNeoantigenPeptides_AllPeptides_SpanMutationAndDifferOnlyAtOffset()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5);

        Assert.Multiple(() =>
        {
            foreach (OncologyAnalyzer.NeoantigenPeptide p in peptides)
            {
                // INV-02: window spans the mutation at protein position 5.
                Assert.That(p.StartPosition + p.MutationOffset, Is.EqualTo(5),
                    $"window starting at {p.StartPosition} must place the mutation at protein position 5");
                Assert.That(p.MutationOffset, Is.InRange(0, p.Length - 1),
                    "mutation offset lies within the peptide");
                // INV-03/04: mutant and WT equal length, differ only at the offset.
                Assert.That(p.MutantPeptide.Length, Is.EqualTo(p.WildTypePeptide.Length),
                    "mutant and wild-type peptides have equal length");
                int diffCount = 0;
                for (int i = 0; i < p.Length; i++)
                {
                    if (p.MutantPeptide[i] != p.WildTypePeptide[i])
                    {
                        diffCount++;
                    }
                }
                Assert.That(diffCount, Is.EqualTo(1),
                    "mutant and wild-type differ at exactly one residue (the substitution)");
                Assert.That(p.MutantPeptide[p.MutationOffset], Is.EqualTo('C'), "mutant residue C at the offset");
                Assert.That(p.WildTypePeptide[p.MutationOffset], Is.EqualTo('Y'), "wild-type residue Y at the offset");
            }
        });
    }

    // M5 — fully interior mutation V13A at p=13 with k=9: starts s in [5,13] → exactly 9 windows. INV-05.
    [Test]
    public void GenerateNeoantigenPeptides_InteriorMutation_ExactlyKWindows()
    {
        // p=13 is >= k-1 (=8) from both ends (13>=9 and 21-13=8>=8), so a full k=9 windows exist.
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'A', 13, minLength: 9, maxLength: 9);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(9),
                "interior mutation (>= k-1 from both ends) yields exactly k=9 windows (INV-05)");
            Assert.That(peptides[0].StartPosition, Is.EqualTo(5),
                "first start = p-k+1 = 13-9+1 = 5");
            Assert.That(peptides[peptides.Count - 1].StartPosition, Is.EqualTo(13),
                "last start = p = 13");
            Assert.That(peptides.All(p => p.StartPosition + p.MutationOffset == 13), Is.True,
                "all windows span position 13");
        });
    }

    // M6 — N-terminal mutation M1V, k=9: only one window fits (start 1). ProGeo-neo "if possible".
    [Test]
    public void GenerateNeoantigenPeptides_NTerminalMutation_SingleWindow()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'V', 1, minLength: 9, maxLength: 9);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(1),
                "mutation at position 1: only the window starting at 1 spans it (ProGeo-neo 'if possible')");
            Assert.That(peptides[0].StartPosition, Is.EqualTo(1), "single window starts at position 1");
            Assert.That(peptides[0].MutantPeptide, Is.EqualTo("VKTAYIAKQ"), "M1→V over positions 1-9");
            Assert.That(peptides[0].WildTypePeptide, Is.EqualTo("MKTAYIAKQ"), "wild-type agretope");
            Assert.That(peptides[0].MutationOffset, Is.EqualTo(0), "mutation at the first residue");
        });
    }

    // M7 — C-terminal mutation H21R, k=8: only one window fits, ending at position 21 (start 14). ProGeo-neo.
    [Test]
    public void GenerateNeoantigenPeptides_CTerminalMutation_SingleWindow()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'R', 21, minLength: 8, maxLength: 8);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(1),
                "mutation at position 21 (last): only the window starting at 14 fits and spans it");
            Assert.That(peptides[0].StartPosition, Is.EqualTo(14), "single 8-mer window starts at position 14");
            Assert.That(peptides[0].MutantPeptide, Is.EqualTo("WLNDEFGR"), "positions 14-21 with H21→R");
            Assert.That(peptides[0].WildTypePeptide, Is.EqualTo("WLNDEFGH"), "wild-type agretope");
            Assert.That(peptides[0].MutationOffset, Is.EqualTo(7), "mutation at the last residue of the 8-mer");
        });
    }

    // R1 — reference cross-check vs pVACseq (griffithlab/pVACtools master: pipeline.py flank = k-1,
    // fasta_generator.get_wildtype_subsequence, run_utils.determine_neoepitopes, output_parser keeps
    // MT != WT). Re-executing that logic for E18K, k=9 gives exactly these four (start, MT, WT) rows —
    // C-terminal clamp: starts [max(1,18-8)=10, min(18,21-9+1=13)=13].
    [Test]
    public void GenerateNeoantigenPeptides_NearCTerminus_MatchesPvacseqWindows()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'K', 18, minLength: 9, maxLength: 9);

        var expected = new[]
        {
            (10, "RSTVWLNDK", "RSTVWLNDE"),
            (11, "STVWLNDKF", "STVWLNDEF"),
            (12, "TVWLNDKFG", "TVWLNDEFG"),
            (13, "VWLNDKFGH", "VWLNDEFGH"),
        };
        Assert.That(
            peptides.Select(p => (p.StartPosition, p.MutantPeptide, p.WildTypePeptide)),
            Is.EqualTo(expected),
            "pVACseq E18K 9-mers (Sub-peptide Position, MT Epitope Seq, WT Epitope Seq)");
    }

    // R2 — pVACseq default class I lengths (--class-i-epitope-length 8,9,10,11) for Y5C: pVACseq reports
    // 5 epitopes per length → 20 (reference re-execution); reachable here with maxLength: 11.
    [Test]
    public void GenerateNeoantigenPeptides_PvacseqDefaultLengths_TwentyPeptides()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, maxLength: 11);

        Assert.That(peptides.Count, Is.EqualTo(20), "pVACseq default lengths 8-11, Y5C → 4 × 5 = 20 epitopes");
    }

    // R3 — stop-gain (nonsense) substitution: translation ends at the mutated codon, so no mutant residue
    // exists at the position and no novel peptide spans it. pVACseq fasta_generator.py truncates the mutant
    // subsequence at '*' ("stop_codon_added") and skips the variant ("does not result in any novel epitopes")
    // → zero epitopes for Y5*, V13*, H21*.
    [Test]
    public void GenerateNeoantigenPeptides_StopGain_NoPeptides()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, '*', 5), Is.Empty,
                "Y5* stop-gain: protein truncated before position 5 → no spanning peptide (pVACseq: 0)");
            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, '*', 13, 9, 9), Is.Empty,
                "V13* interior stop-gain → no peptide carries a stop (pVACseq: 0)");
            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, '*', 21, 8, 8), Is.Empty,
                "H21* C-terminal stop-gain → 0 (pVACseq: 0)");
        });
    }

    #endregion

    #region pVACseq fasta_generator rules (A1-7)

    private static string Describe(IEnumerable<OncologyAnalyzer.NeoantigenPeptide> peptides) =>
        peptides.Any()
            ? string.Join(' ', peptides.Select(p => $"{p.Length}:{p.StartPosition}:{p.MutantPeptide}/{p.WildTypePeptide}@{p.MutationOffset}"))
            : "-";

    // The expected strings are the oracle's `fmt(expected_csharp(...))` ("-" = nothing), k:start:mutant/wildtype@offset.
    // Each case is pVACseq's own answer for that variant and length range (fasta_generator.py + output_parser.py):
    //   * RepeatDropsOnlyKEight / Period2Repeat...: l.288-292 drops a length when every mutant k-mer of the window already
    //     occurs in the wild-type window (A10G in AGGGGGGGGAGGG: k = 8 only; the period-2 reversion G2C: k = 8..15);
    //   * X / U / lower case inside the window: l.277-286 skips the length; at a window end one residue is trimmed (l.273-276);
    //     two at one end leave one inside; a trimmed window shorter than k yields nothing (l.297-298);
    //   * a wild-type X at the mutated end residue leaves no scorable agretope (documented divergence, see the method doc).
    // Every row here is also cross-checked against the 6 000-case run recorded in docs/Evidence/ONCO-NEO-001-Evidence.md.
        [TestCase("AGGGGGGGGAGGG", 10, 'G', 8, 13, "9:2:GGGGGGGGG/GGGGGGGGA@8 9:3:GGGGGGGGG/GGGGGGGAG@7 9:4:GGGGGGGGG/GGGGGGAGG@6 9:5:GGGGGGGGG/GGGGGAGGG@5 10:1:AGGGGGGGGG/AGGGGGGGGA@9 10:2:GGGGGGGGGG/GGGGGGGGAG@8 10:3:GGGGGGGGGG/GGGGGGGAGG@7 10:4:GGGGGGGGGG/GGGGGGAGGG@6 11:1:AGGGGGGGGGG/AGGGGGGGGAG@9 11:2:GGGGGGGGGGG/GGGGGGGGAGG@8 11:3:GGGGGGGGGGG/GGGGGGGAGGG@7 12:1:AGGGGGGGGGGG/AGGGGGGGGAGG@9 12:2:GGGGGGGGGGGG/GGGGGGGGAGGG@8 13:1:AGGGGGGGGGGGG/AGGGGGGGGAGGG@9", TestName = "RepeatDropsOnlyKEight")]
        [TestCase("AGACACACACACACACAC", 2, 'C', 8, 16, "16:1:ACACACACACACACAC/AGACACACACACACAC@1 16:2:CACACACACACACACA/GACACACACACACACA@0", TestName = "Period2RepeatDropsKEightToFifteen")]
        [TestCase("AAAAAAAAGAAAAAAAA", 9, 'A', 6, 7, "6:4:AAAAAA/AAAAAG@5 6:5:AAAAAA/AAAAGA@4 6:6:AAAAAA/AAAGAA@3 6:7:AAAAAA/AAGAAA@2 6:8:AAAAAA/AGAAAA@1 6:9:AAAAAA/GAAAAA@0 7:3:AAAAAAA/AAAAAAG@6 7:4:AAAAAAA/AAAAAGA@5 7:5:AAAAAAA/AAAAGAA@4 7:6:AAAAAAA/AAAGAAA@3 7:7:AAAAAAA/AAGAAAA@2 7:8:AAAAAAA/AGAAAAA@1 7:9:AAAAAAA/GAAAAAA@0", TestName = "SingleReversionInARunIsNotDropped")]
        [TestCase("MKTAYXAKQRSTVWLNDEFGH", 5, 'C', 8, 10, "-", TestName = "XInsideWindowDropsLength")]
        [TestCase("MKTAYIAKQRSTVWLNDEFGHXKA", 5, 'C', 8, 14, "8:1:MKTACIAK/MKTAYIAK@4 8:2:KTACIAKQ/KTAYIAKQ@3 8:3:TACIAKQR/TAYIAKQR@2 8:4:ACIAKQRS/AYIAKQRS@1 8:5:CIAKQRST/YIAKQRST@0 9:1:MKTACIAKQ/MKTAYIAKQ@4 9:2:KTACIAKQR/KTAYIAKQR@3 9:3:TACIAKQRS/TAYIAKQRS@2 9:4:ACIAKQRST/AYIAKQRST@1 9:5:CIAKQRSTV/YIAKQRSTV@0 10:1:MKTACIAKQR/MKTAYIAKQR@4 10:2:KTACIAKQRS/KTAYIAKQRS@3 10:3:TACIAKQRST/TAYIAKQRST@2 10:4:ACIAKQRSTV/AYIAKQRSTV@1 10:5:CIAKQRSTVW/YIAKQRSTVW@0 11:1:MKTACIAKQRS/MKTAYIAKQRS@4 11:2:KTACIAKQRST/KTAYIAKQRST@3 11:3:TACIAKQRSTV/TAYIAKQRSTV@2 11:4:ACIAKQRSTVW/AYIAKQRSTVW@1 11:5:CIAKQRSTVWL/YIAKQRSTVWL@0", TestName = "XInsideOnlyTheLongerWindows")]
        [TestCase("MKTAYIAKQRSTUWLNDEFGH", 12, 'C', 8, 9, "-", TestName = "UInsideWindowDropsLength")]
        [TestCase("UKTAYIAKQRSTVWLNDEFGH", 5, 'C', 8, 8, "8:2:KTACIAKQ/KTAYIAKQ@3 8:3:TACIAKQR/TAYIAKQR@2 8:4:ACIAKQRS/AYIAKQRS@1 8:5:CIAKQRST/YIAKQRST@0", TestName = "UAtProteinStartIsTrimmed")]
        [TestCase("MKTAYIAKQRSTVWLNDEFGX", 17, 'C', 8, 9, "8:10:RSTVWLNC/RSTVWLND@7 8:11:STVWLNCE/STVWLNDE@6 8:12:TVWLNCEF/TVWLNDEF@5 8:13:VWLNCEFG/VWLNDEFG@4 9:9:QRSTVWLNC/QRSTVWLND@8 9:10:RSTVWLNCE/RSTVWLNDE@7 9:11:STVWLNCEF/STVWLNDEF@6 9:12:TVWLNCEFG/TVWLNDEFG@5", TestName = "XAtProteinEndIsTrimmed")]
        [TestCase("MKTAYIAKQRSTVWLNDEFGH*", 20, 'C', 8, 8, "8:13:VWLNDEFC/VWLNDEFG@7 8:14:WLNDEFCH/WLNDEFGH@6", TestName = "TrailingStopIsTrimmed")]
        [TestCase("MKTAYIAKQRSTVWLNDEFGH*", 21, 'W', 8, 8, "8:14:WLNDEFGW/WLNDEFGH@7", TestName = "TrailingStopMutationAtLastResidue")]
        [TestCase("UUKTAYIAKQRSTVWLNDEFGH", 6, 'C', 8, 8, "-", TestName = "TwoUnsupportedAtOneEndDropsLength")]
        [TestCase("MKTAYIAKQRSTVwLNDEFGH", 5, 'C', 8, 8, "-", TestName = "LowerCaseInsideDropsLength")]
        [TestCase("mKTAYIAKQRSTVWLNDEFGH", 5, 'C', 8, 8, "8:2:KTACIAKQ/KTAYIAKQ@3 8:3:TACIAKQR/TAYIAKQR@2 8:4:ACIAKQRS/AYIAKQRS@1 8:5:CIAKQRST/YIAKQRST@0", TestName = "LowerCaseAtStartIsTrimmed")]
        [TestCase("UMKTAYIAKU", 6, 'C', 8, 8, "8:2:MKTACIAK/MKTAYIAK@4", TestName = "UnsupportedAtBothEndsOfShortProtein")]
        [TestCase("UKTAYIAK", 5, 'C', 8, 8, "-", TestName = "TrimmedWindowShorterThanK")]
        [TestCase("MKTAYIAKU", 5, 'C', 8, 8, "8:1:MKTACIAK/MKTAYIAK@4", TestName = "SupportedMutantAtEdgeNextToUnsupported")]
        [TestCase("XKTAYIAKQRSTVWLNDEFGH", 1, 'C', 8, 8, "-", TestName = "WildTypeXAtMutatedFirstResidue")]
        [TestCase("MKTAYIAKQRSTVWLNDEFGX", 21, 'C', 8, 8, "-", TestName = "WildTypeXAtMutatedLastResidue")]
    public void GenerateNeoantigenPeptides_PvacseqFastaGeneratorRules_MatchTheOracle(
        string protein, int position, char mutant, int minLength, int maxLength, string expected)
    {
        Assert.That(Describe(OncologyAnalyzer.GenerateNeoantigenPeptides(protein, mutant, position, minLength, maxLength)),
            Is.EqualTo(expected));
    }

    // The per-length drop never removes only some windows of a length: it is all or nothing (l.288-292), and it is
    // decided per length. A10G in AGGGGGGGGAGGG: the 8-mer window set is empty although 5 spanning windows exist.
    [Test]
    public void GenerateNeoantigenPeptides_NoNovelMutantKmer_DropsTheWholeLengthNotTheOtherLengths()
    {
        var peptides = OncologyAnalyzer.GenerateNeoantigenPeptides("AGGGGGGGGAGGG", 'G', 10, 8, 13);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Any(p => p.Length == 8), Is.False, "k=8: every mutant 8-mer (AGGGGGGG, GGGGGGGG) occurs in the wild type");
            Assert.That(peptides.Select(p => p.Length).Distinct(), Is.EqualTo(new[] { 9, 10, 11, 12, 13 }),
                "k=9..13 contain GGGGGGGGG..., which the wild type lacks");
            Assert.That(peptides.Count(p => p.Length == 9), Is.EqualTo(4),
                "the 9-mer window is the whole 13-mer protein: starts 2..5 span position 10");
        });
    }

    // A window pair whose mutant and wild-type residues differ only by the substitution but whose k-mers all recur
    // elsewhere in the wild type is reachable with a plain repeat (period 2) too; k = 16 is the first length whose
    // window (the whole 18-mer) no longer repeats it.
    [Test]
    public void GenerateNeoantigenPeptides_Period2RepeatReversion_IsDroppedUntilTheWindowOutgrowsTheRepeat()
    {
        const string protein = "AGACACACACACACACAC";
        for (int k = 8; k <= 15; k++)
        {
            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(protein, 'C', 2, k, k), Is.Empty, $"k={k}");
        }

        var k16 = OncologyAnalyzer.GenerateNeoantigenPeptides(protein, 'C', 2, 16, 16);
        Assert.That(k16.Select(p => (p.StartPosition, p.MutantPeptide)),
            Is.EqualTo(new[] { (1, "ACACACACACACACAC"), (2, "CACACACACACACACA") }));
    }

    // A random protein over the 20 amino acids essentially never repeats a spanning k-mer: the drop must not fire on the
    // documented worked example (Y5C, 35 peptides) nor on any default-length variant of it.
    [Test]
    public void GenerateNeoantigenPeptides_WorkedExampleEveryPosition_NeverDropsALength()
    {
        for (int position = 1; position <= WildType.Length; position++)
        {
            char mutant = WildType[position - 1] == 'W' ? 'A' : 'W';
            var peptides = OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, mutant, position);
            int expected = 0;
            for (int k = 8; k <= 14; k++)
            {
                expected += Math.Max(0, Math.Min(position, WildType.Length - k + 1) - Math.Max(1, position - k + 1) + 1);
            }
            Assert.That(peptides, Has.Count.EqualTo(expected), $"position {position}");
        }
    }

    // mutantResidue: the 20 upper-case standard residues and '*' only (run_utils.supported_amino_acids(),
    // fasta_generator.py l.192-199); everything else is an ArgumentException on the parameter, before any window work.
    [Test]
    public void GenerateNeoantigenPeptides_MutantResidue_AcceptsOnlyTheTwentyStandardResiduesAndStop()
    {
        const string standard = "ACDEFGHIKLMNPQRSTVWY";
        const string nonStandard = "XUBZJO*acdefghiklmnpqrstvwyxubzjo0123456789 -_.?\t\n\0";
        const string proteinStartingWithAlanine = "AKTAYIAKQRSTVWLNDEFGH"; // position 1 = 'A'

        Assert.Multiple(() =>
        {
            foreach (char residue in standard.Where(c => c != 'A'))
            {
                Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(proteinStartingWithAlanine, residue, 1, 8, 8), Has.Count.EqualTo(1),
                    $"standard residue {residue}");
            }
            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides("MKTAYIAKQRSTVWLNDEFGH", 'A', 1, 8, 8), Has.Count.EqualTo(1), "A over M");

            foreach (char residue in nonStandard.Where(c => c != '*'))
            {
                var exception = Assert.Throws<ArgumentException>(
                    () => OncologyAnalyzer.GenerateNeoantigenPeptides(proteinStartingWithAlanine, residue, 1, 8, 8),
                    $"U+{(int)residue:X4}");
                Assert.That(exception!.ParamName, Is.EqualTo("mutantResidue"), $"U+{(int)residue:X4}");
            }

            Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(proteinStartingWithAlanine, '*', 1, 8, 8), Is.Empty,
                "the stop symbol is a valid (stop-gain) substitution");
        });
    }

    // The mutant residue is validated even when no window of the requested lengths fits the protein.
    [Test]
    public void GenerateNeoantigenPeptides_InvalidMutantResidue_ThrowsEvenForAProteinShorterThanEveryLength()
    {
        Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides("MKT", 'X', 2), NUnit.Framework.Throws.TypeOf<ArgumentException>());
        Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides("MKT", 'x', 2), NUnit.Framework.Throws.TypeOf<ArgumentException>());
        Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides("MKT", 'A', 2), Is.Empty);
    }

    // The alphabet is the canonical ProteinSequence.StandardAminoAcids (no private copy): 20 residues, upper case.
    [Test]
    public void GenerateNeoantigenPeptides_Alphabet_IsTheCanonicalTwentyStandardResidues()
    {
        Assert.That(string.Concat(ProteinSequence.StandardAminoAcids.OrderBy(c => c)), Is.EqualTo("ACDEFGHIKLMNPQRSTVWY"));
    }

    // A stop-gain at residue 1: pVACseq raises IndexError (empty mutant sub-sequence, fasta_generator.py l.280); here the
    // documented stop-gain result is an empty list at every position, the first included.
    [Test]
    public void GenerateNeoantigenPeptides_StopGainAtFirstResidue_IsEmptyNotACrash()
    {
        Assert.That(OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, '*', 1), Is.Empty);
    }

    // maxLength above the protein length is skipped (pVACseq: the sub-sequence is shorter than k); int.MaxValue used to
    // loop forever (k++ overflowed past maxLength).
    [Test]
    [CancelAfter(20_000)]
    public void GenerateNeoantigenPeptides_MaxLengthIntMaxValue_ReturnsTheSameAsTheProteinLength()
    {
        var unbounded = OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, 8, int.MaxValue);
        var bounded = OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, 8, WildType.Length);

        Assert.Multiple(() =>
        {
            Assert.That(Describe(unbounded), Is.EqualTo(Describe(bounded)));
            Assert.That(unbounded.Max(p => p.Length), Is.EqualTo(WildType.Length), "the longest peptide is the whole protein");
        });
    }

    // Peptides never carry a residue outside the 20 standard amino acids, whatever the protein holds at its ends or inside.
    [Test]
    public void GenerateNeoantigenPeptides_ReturnedPeptides_AreMadeOfStandardResiduesOnly()
    {
        string[] proteins =
        {
            "UKTAYIAKQRSTVWLNDEFGH", "MKTAYIAKQRSTVWLNDEFGX", "MKTAYIAKQRSTVWLNDEFGH*", "mKTAYIAKQRSTVWLNDEFGH",
            "XMKTAYIAKQRSTVWLNDEFGHX", "MKTAYIAKQRSTVWLNDEFGHXKA",
        };
        Assert.Multiple(() =>
        {
            foreach (string protein in proteins)
            {
                for (int position = 1; position <= protein.Length; position++)
                {
                    char wildType = protein[position - 1];
                    char mutant = wildType == 'W' ? 'A' : 'W';
                    foreach (var p in OncologyAnalyzer.GenerateNeoantigenPeptides(protein, mutant, position, 8, 14))
                    {
                        Assert.That(p.MutantPeptide.All(ProteinSequence.StandardAminoAcids.Contains), Is.True, $"{protein} {position} {p.MutantPeptide}");
                        Assert.That(p.WildTypePeptide.All(ProteinSequence.StandardAminoAcids.Contains), Is.True, $"{protein} {position} {p.WildTypePeptide}");
                        Assert.That(p.WildTypePeptide, Is.EqualTo(protein.Substring(p.StartPosition - 1, p.Length)));
                    }
                }
            }
        });
    }

    // Opt-in randomised equivalence with the oracle (low-complexity repeats, non-standard residues at the ends and inside,
    // stop-gains, length ranges from 1): every case of the TSV written by `pvacseq_windows.py --dump N SEED`.
    // Review run (2026-12-23): 6 000 requested cases, 0 differences (see the Evidence).
    [Test]
    [Explicit("Needs a case file written by tools/review/oracles/B26/pvacseq_windows.py --dump: set SEQERON_PVACSEQ_CASES to it.")]
    public void GenerateNeoantigenPeptides_RandomCasesFile_MatchesTheOracle()
    {
        string? path = Environment.GetEnvironmentVariable("SEQERON_PVACSEQ_CASES");
        Assert.That(path, Is.Not.Null.And.Not.Empty, "SEQERON_PVACSEQ_CASES is not set");

        int cases = 0;
        var mismatches = new List<string>();
        foreach (string line in File.ReadLines(path!))
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] f = line.Split('\t');
            string actual = Describe(OncologyAnalyzer.GenerateNeoantigenPeptides(
                f[0], f[2][0], int.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture),
                int.Parse(f[3], System.Globalization.CultureInfo.InvariantCulture), int.Parse(f[4], System.Globalization.CultureInfo.InvariantCulture)));
            cases++;
            if (actual != f[5])
            {
                mismatches.Add($"{f[0]} pos={f[1]} mut={f[2]} k={f[3]}..{f[4]}");
            }
        }

        Assert.That(cases, Is.GreaterThan(0));
        Assert.That(mismatches, Is.Empty, $"{mismatches.Count} of {cases} cases differ, first: {mismatches.FirstOrDefault()}");
    }

    #endregion

    #region Validation and edge cases

    // S1 — null protein → ArgumentNullException.
    [Test]
    public void GenerateNeoantigenPeptides_NullProtein_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(null!, 'C', 5),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "a null protein sequence is invalid input");
    }

    // S2 — empty protein → ArgumentException.
    [Test]
    public void GenerateNeoantigenPeptides_EmptyProtein_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(string.Empty, 'C', 1),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(), "an empty protein sequence cannot yield peptides");
    }

    // S3 — mutant residue equals the wild-type residue → not a substitution → ArgumentException.
    [Test]
    public void GenerateNeoantigenPeptides_NonSubstitution_Throws()
    {
        // Wild-type residue at position 5 is 'Y'; passing 'Y' is not a missense mutation.
        Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'Y', 5),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(), "a missense mutation requires a different amino acid (Hundal 2020)");
    }

    // S4 — mutation position out of range → ArgumentOutOfRangeException.
    [Test]
    public void GenerateNeoantigenPeptides_PositionOutOfRange_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "position 0 is below the 1-based range");
            Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 22),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "position 22 exceeds the protein length 21");
        });
    }

    // S5 — invalid length range → ArgumentException.
    [Test]
    public void GenerateNeoantigenPeptides_InvalidLengthRange_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 0, maxLength: 8),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "minimum peptide length below 1 is invalid");
            Assert.That(() => OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 11, maxLength: 8),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "maxLength < minLength is invalid");
        });
    }

    // C1 — protein shorter than every requested length → empty result (no window fits).
    [Test]
    public void GenerateNeoantigenPeptides_ProteinShorterThanAllLengths_Empty()
    {
        // Protein length 5; default request k=8..14 — none fit.
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides("MKTAY", 'C', 5);

        Assert.That(peptides, Is.Empty, "no class I window (8-14mer) fits a 5-residue protein");
    }

    // C2 — single length subset (min==max==10) returns only 10-mers.
    [Test]
    public void GenerateNeoantigenPeptides_SingleLengthSubset_OnlyThatLength()
    {
        IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> peptides =
            OncologyAnalyzer.GenerateNeoantigenPeptides(WildType, 'C', 5, minLength: 10, maxLength: 10);

        Assert.Multiple(() =>
        {
            Assert.That(peptides.Count, Is.EqualTo(5), "p=5 with k=10: starts 1..5 → 5 windows");
            Assert.That(peptides.All(p => p.Length == 10), Is.True, "only 10-mers requested and returned");
        });
    }

    #endregion
}
