// EPIGEN-CPG-001 — CpG Site Detection
// Evidence: docs/Evidence/EPIGEN-CPG-001-Evidence.md
// TestSpec: tests/TestSpecs/EPIGEN-CPG-001.md
// Source: Gardiner-Garden M, Frommer M (1987). J Mol Biol. 196(2):261–282.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_CpGDetection_Tests
{
    #region FindCpGSites Tests

    // M1 — FindCpGSites exact positions
    // Evidence: CpG = C immediately followed by G in 5'→3' direction
    [Test]
    public void FindCpGSites_SimpleCpG_ReturnsExactPositions()
    {
        // "ACGTCGACG" → CpG at positions 1, 4, 7
        //  A C G T C G A C G
        //  0 1 2 3 4 5 6 7 8
        string sequence = "ACGTCGACG";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(3), "Expected exactly 3 CpG sites in ACGTCGACG");
        Assert.That(sites[0], Is.EqualTo(1), "First CpG at position 1 (CG at 1-2)");
        Assert.That(sites[1], Is.EqualTo(4), "Second CpG at position 4 (CG at 4-5)");
        Assert.That(sites[2], Is.EqualTo(7), "Third CpG at position 7 (CG at 7-8)");
    }

    // M2 — Adjacent CpG dinucleotides
    // Evidence: "CGCGCG" contains 3 CpG sites at positions 0, 2, 4
    [Test]
    public void FindCpGSites_AdjacentCpG_ReturnsAllPositions()
    {
        // C G C G C G
        // 0 1 2 3 4 5
        string sequence = "CGCGCG";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(3), "Expected 3 CpG sites in CGCGCG");
        Assert.That(sites[0], Is.EqualTo(0), "CpG at position 0");
        Assert.That(sites[1], Is.EqualTo(2), "CpG at position 2");
        Assert.That(sites[2], Is.EqualTo(4), "CpG at position 4");
    }

    // M3 — No CpG in sequence
    [Test]
    public void FindCpGSites_NoCpG_ReturnsEmpty()
    {
        string sequence = "AATTAATT";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Is.Empty, "AT-only sequence should have no CpG sites");
    }

    // M4 — Null and empty input
    [Test]
    public void FindCpGSites_NullSequence_ReturnsEmpty()
    {
        var sites = EpigeneticsAnalyzer.FindCpGSites(null!).ToList();

        Assert.That(sites, Is.Empty, "Null sequence should return empty");
    }

    [Test]
    public void FindCpGSites_EmptySequence_ReturnsEmpty()
    {
        var sites = EpigeneticsAnalyzer.FindCpGSites("").ToList();

        Assert.That(sites, Is.Empty, "Empty sequence should return empty");
    }

    // M5 — Case insensitive
    // Evidence: Standard convention — sequences may be lowercase
    [Test]
    public void FindCpGSites_LowercaseSequence_ReturnsExactPositions()
    {
        // "acgtcg" → CpG at positions 1, 4
        string sequence = "acgtcg";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(2), "Expected 2 CpG sites in lowercase acgtcg");
        Assert.That(sites[0], Is.EqualTo(1), "First CpG at position 1");
        Assert.That(sites[1], Is.EqualTo(4), "Second CpG at position 4");
    }

    // M6 — CpG at start of sequence
    [Test]
    public void FindCpGSites_CpGAtStart_Detected()
    {
        string sequence = "CGAAA";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(1), "Expected 1 CpG site");
        Assert.That(sites[0], Is.EqualTo(0), "CpG at position 0 (start of sequence)");
    }

    // M7 — CpG at end of sequence
    [Test]
    public void FindCpGSites_CpGAtEnd_Detected()
    {
        string sequence = "AACG";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(1), "Expected 1 CpG site");
        Assert.That(sites[0], Is.EqualTo(2), "CpG at position 2 (end of sequence)");
    }

    // M8 — Single nucleotide
    [Test]
    public void FindCpGSites_SingleNucleotide_ReturnsEmpty()
    {
        var sites = EpigeneticsAnalyzer.FindCpGSites("C").ToList();

        Assert.That(sites, Is.Empty, "Single nucleotide cannot form a dinucleotide");
    }

    // M18 — GpC is NOT CpG
    // Evidence: CpG is 5'→3' C then G; GC is NOT a CpG site
    [Test]
    public void FindCpGSites_GpCNotCountedAsCpG()
    {
        // G C G C G C → GpC at 0, CpG at 1, GpC at 2, CpG at 3, GpC at 4
        string sequence = "GCGCGC";

        var sites = EpigeneticsAnalyzer.FindCpGSites(sequence).ToList();

        Assert.That(sites, Has.Count.EqualTo(2), "Only CpG (not GpC) should be counted");
        Assert.That(sites[0], Is.EqualTo(1), "CpG at position 1");
        Assert.That(sites[1], Is.EqualTo(3), "CpG at position 3");
    }

    // S1 — Minimal CG dinucleotide
    [Test]
    public void FindCpGSites_MinimalCG_ReturnsOnePosition()
    {
        var sites = EpigeneticsAnalyzer.FindCpGSites("CG").ToList();

        Assert.That(sites, Has.Count.EqualTo(1), "Minimal CG should yield 1 site");
        Assert.That(sites[0], Is.EqualTo(0), "CpG at position 0");
    }

    #endregion

    #region CalculateCpGObservedExpected Tests

    // M9 — O/E for pure CG repeat
    // Evidence: Gardiner-Garden & Frommer (1987) formula:
    //   O/E = CpG_count / (C_count × G_count / Length)
    //   "CGCGCGCGCGCGCGCGCGCG" (20 bp): CpG=10, C=10, G=10
    //   expected = 10*10/20 = 5.0 → O/E = 10/5 = 2.0
    [Test]
    public void CalculateCpGObservedExpected_PureCGRepeat_ReturnsExact2()
    {
        string sequence = "CGCGCGCGCGCGCGCGCGCG";

        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected(sequence);

        Assert.That(ratio, Is.EqualTo(2.0).Within(1e-10),
            "O/E for pure CG repeat: CpG=10, exp=10×10/20=5, O/E=10/5=2.0");
    }

    // M10 — O/E for AT-only
    // Evidence: No CpG, no C or G → O/E = 0
    [Test]
    public void CalculateCpGObservedExpected_ATOnly_ReturnsZero()
    {
        string sequence = "AATTAATTAATTAATTAATT";

        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected(sequence);

        Assert.That(ratio, Is.EqualTo(0.0), "AT-only sequence: no CpG, O/E = 0");
    }

    // M11 — O/E exact calculation for mixed sequence
    // Evidence: "ACGTCGACG" (9 bp): CpG=3, C=3, G=3
    //   expected = 3*3/9 = 1.0 → O/E = 3/1 = 3.0
    [Test]
    public void CalculateCpGObservedExpected_MixedSequence_ReturnsExact3()
    {
        string sequence = "ACGTCGACG";

        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected(sequence);

        Assert.That(ratio, Is.EqualTo(3.0).Within(1e-10),
            "O/E for ACGTCGACG: CpG=3, exp=3×3/9=1.0, O/E=3/1=3.0");
    }

    // M12 — O/E minimal sequence
    // Evidence: "ACGT" (4 bp): CpG=1, C=1, G=1
    //   expected = 1*1/4 = 0.25 → O/E = 1/0.25 = 4.0
    [Test]
    public void CalculateCpGObservedExpected_MinimalSequence_ReturnsExact4()
    {
        string sequence = "ACGT";

        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected(sequence);

        Assert.That(ratio, Is.EqualTo(4.0).Within(1e-10),
            "O/E for ACGT: CpG=1, exp=1×1/4=0.25, O/E=1/0.25=4.0");
    }

    // M13 — Null input
    [Test]
    public void CalculateCpGObservedExpected_NullSequence_ReturnsZero()
    {
        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected(null!);

        Assert.That(ratio, Is.EqualTo(0.0), "Null sequence should return 0");
    }

    // M14 — Single character
    [Test]
    public void CalculateCpGObservedExpected_SingleChar_ReturnsZero()
    {
        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected("A");

        Assert.That(ratio, Is.EqualTo(0.0), "Single character: length < 2, O/E = 0");
    }

    // S2 — O/E case insensitive
    [Test]
    public void CalculateCpGObservedExpected_Lowercase_ReturnsSameAsUppercase()
    {
        string lower = "cgcgcgcgcgcgcgcgcgcg";
        string upper = "CGCGCGCGCGCGCGCGCGCG";

        double ratioLower = EpigeneticsAnalyzer.CalculateCpGObservedExpected(lower);
        double ratioUpper = EpigeneticsAnalyzer.CalculateCpGObservedExpected(upper);

        Assert.That(ratioLower, Is.EqualTo(ratioUpper).Within(1e-10),
            "Case should not affect O/E calculation");
        Assert.That(ratioLower, Is.EqualTo(2.0).Within(1e-10));
    }

    // C1 — Only C, no G → expected = 0, O/E = 0
    [Test]
    public void CalculateCpGObservedExpected_OnlyCNoG_ReturnsZero()
    {
        double ratio = EpigeneticsAnalyzer.CalculateCpGObservedExpected("CCCC");

        Assert.That(ratio, Is.EqualTo(0.0),
            "No G nucleotides → expected=0 → guarded → O/E=0");
    }

    #endregion

    #region FindCpGIslands Tests

    // M15 — Positive CpG island detection
    // Evidence: Gardiner-Garden & Frommer (1987) criteria: ≥200 bp, GC% ≥ 50%, O/E ≥ 0.6
    // Hand-derived: 400 bp "CGCG" repeat → C=200, G=200, CpG=200
    //   Sliding window (100 bp step=1): every window is pure CG → one merged island (0,400)
    //   GC = 400/400 = 1.0; expected = 200×200/400 = 100; O/E = 200/100 = 2.0
    [Test]
    public void FindCpGIslands_CpGRichRegion_DetectsIsland()
    {
        string cpgIsland = string.Concat(Enumerable.Repeat("CGCG", 100)); // 400 bp

        var islands = EpigeneticsAnalyzer.FindCpGIslands(
            cpgIsland,
            minLength: 100,
            minGc: 0.5,
            minCpGRatio: 0.6).ToList();

        Assert.That(islands, Has.Count.EqualTo(1),
            "400 bp CGCG repeat: all windows pass → exactly 1 merged island");
        Assert.That(islands[0].Start, Is.EqualTo(0), "Island starts at position 0");
        Assert.That(islands[0].End, Is.EqualTo(400), "Island ends at position 400");
        Assert.That(islands[0].GcContent, Is.EqualTo(1.0).Within(1e-10),
            "GC content of pure CG sequence = 400/400 = 1.0");
        Assert.That(islands[0].CpGRatio, Is.EqualTo(2.0).Within(1e-10),
            "O/E = 200 / (200×200/400) = 200/100 = 2.0");
    }

    // M16 — No CpG island in AT-rich sequence
    [Test]
    public void FindCpGIslands_ATRichSequence_ReturnsEmpty()
    {
        string atRich = string.Concat(Enumerable.Repeat("AATT", 100));

        var islands = EpigeneticsAnalyzer.FindCpGIslands(atRich).ToList();

        Assert.That(islands, Is.Empty, "AT-rich sequence should not contain CpG islands");
    }

    // M17 — Sequence shorter than minimum island length
    [Test]
    public void FindCpGIslands_ShortSequence_ReturnsEmpty()
    {
        string shortSeq = "CGCGCG";

        var islands = EpigeneticsAnalyzer.FindCpGIslands(shortSeq, minLength: 200).ToList();

        Assert.That(islands, Is.Empty,
            "Sequence shorter than minLength should yield no islands");
    }

    // S3 — REMOVED: duplicate of M15 (same input, weaker range assertions)
    // All structural checks (Start, End, GcContent, CpGRatio) now covered by M15 with exact values

    // S4 — Custom parameters are respected
    [Test]
    public void FindCpGIslands_CustomParameters_Respected()
    {
        // 200 bp CG repeat
        string cpgIsland = string.Concat(Enumerable.Repeat("CGCG", 50));

        // With default minLength=200 and minGc=0.5 → should find island
        var islandsDefault = EpigeneticsAnalyzer.FindCpGIslands(
            cpgIsland, minLength: 200, minGc: 0.5, minCpGRatio: 0.6).ToList();

        // With impossible minGc=1.1 → should find nothing (unreachable threshold)
        var islandsImpossible = EpigeneticsAnalyzer.FindCpGIslands(
            cpgIsland, minLength: 200, minGc: 1.1, minCpGRatio: 0.6).ToList();

        Assert.That(islandsDefault, Is.Not.Empty,
            "Default criteria should detect island in CG repeat");
        Assert.That(islandsImpossible, Is.Empty,
            "Impossible GC threshold should filter out all windows");
    }

    // C2 — Null input
    [Test]
    public void FindCpGIslands_NullSequence_ReturnsEmpty()
    {
        var islands = EpigeneticsAnalyzer.FindCpGIslands(null!).ToList();

        Assert.That(islands, Is.Empty, "Null sequence should return empty");
    }

    #endregion

    #region Takai & Jones (2002) Fig. 1 island search — reference-locked values

    // Procedure: Takai & Jones 2002 PNAS 99:3740, Fig. 1 legend (PMC122594): A shift 1 bp to the first qualifying
    // 200-bp window; B-D 200-bp jumps while windows qualify; E back-off 1 bp toward 5'; G/H total %GC + O/E, trim
    // 1 bp per side until it passes; I join islands < 100 bp apart; J re-trim. Also "at least seven CpGs in these
    // 200 bp" (optional here). Reference values come from a brute-force transcription of that legend (no shared
    // code with the implementation: no prefix sums, string-based counts), cross-read against the independent
    // TaJoCGI (lucasnell/TaJoCGI pyFuns.py) and cpgisle-core (window.rs) implementations; the C# result equals the
    // transcription on 1600 random cases (window 50-200, min length up to 500, minWindowCpG 0/3/7, thresholds
    // 0.45-0.55 / 0.5-0.65). GC fraction = (C+G)/(A+C+G+T+U); O/E = CpG*N/(C*G), N = region length.
    // The generator is an LCG mirrored in the transcription (seed, then per base v = (x >> 8) % 100).

    private static string Lcg(int seed, params (char Kind, int Len)[] segments)
    {
        long x = seed;
        var sb = new System.Text.StringBuilder();
        foreach (var (kind, len) in segments)
        {
            for (int k = 0; k < len; k++)
            {
                x = (x * 1103515245L + 12345L) & 0x7fffffffL;
                int v = (int)((x >> 8) % 100);
                if (kind == 'I') sb.Append(v < 30 ? 'C' : v < 60 ? 'G' : v < 80 ? 'A' : 'T');
                else if (kind == 'R') sb.Append(v < 45 ? "CG" : v < 75 ? "A" : "T");
                else sb.Append(v < 45 ? 'A' : v < 90 ? 'T' : v < 95 ? 'C' : 'G');
            }
        }
        return sb.ToString();
    }

    private static void AssertIslands(string seq, (int S, int E, double Gc, double Oe)[] expected,
        int minLength = 200, double minGc = 0.5, double minOe = 0.6, int joinGap = 100,
        int? windowLength = null, int minWindowCpG = 0)
    {
        var got = EpigeneticsAnalyzer.FindCpGIslands(seq, minLength, minGc, minOe, joinGap, windowLength, minWindowCpG).ToList();
        Assert.That(got, Has.Count.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
        {
            Assert.That(got[i].Start, Is.EqualTo(expected[i].S));
            Assert.That(got[i].End, Is.EqualTo(expected[i].E));
            Assert.That(got[i].GcContent, Is.EqualTo(expected[i].Gc).Within(1e-6));
            Assert.That(got[i].CpGRatio, Is.EqualTo(expected[i].Oe).Within(1e-6));
        }
    }

    [Test]
    public void FindCpGIslands_TakaiJones_RandomIslandInAtFlanks_MatchesReference() =>
        AssertIslands(Lcg(7, ('T', 300), ('R', 450), ('T', 400)), [(243, 1051, 0.565594, 3.389495)]);

    [Test]
    public void FindCpGIslands_TakaiJones_TrimsOneBpPerSideUntilCriteriaMet_Fig1H() =>
        // Before trimming the extended region is (319, 624); the reference trims 12 bp per side.
        AssertIslands(Lcg(1, ('T', 100), ('I', 150), ('T', 120), ('R', 150), ('T', 100)), [(331, 612, 0.501779, 3.788129)]);

    [Test]
    public void FindCpGIslands_TakaiJones_TwoIslandsSeparatedByLowGc_MatchesReference() =>
        AssertIslands(Lcg(11, ('T', 150), ('I', 260), ('T', 60), ('I', 300), ('T', 500)), [(87, 819, 0.527322, 1.159472)]);

    [Test]
    public void FindCpGIslands_TakaiJones_CloseCandidates_JoinedOnlyWhenGapBelowJoinGap()
    {
        // 300-bp CG repeat + 95 A + 300-bp CG repeat at minGc 0.6: two candidates (0,380),(380,695) touch; reference joins
        // them (union passes) -> (0,695); with joinGap 0 they stay separate.
        string seq = string.Concat(Enumerable.Repeat("CG", 150)) + new string('A', 95) + string.Concat(Enumerable.Repeat("CG", 150));
        AssertIslands(seq, [(0, 695, 0.863309, 2.316667)], minGc: 0.6);
        AssertIslands(seq, [(0, 380, 0.789474, 2.533333), (380, 695, 0.952381, 2.1)], minGc: 0.6, joinGap: 0);
    }

    [Test]
    public void FindCpGIslands_TakaiJones_JoinThatCannotBeTrimmedIntoCriteria_KeepsIslandsApart_Fig1J() =>
        // Two candidates 36 bp apart; the union fails %GC 0.6 / O/E 0.7 even after trimming -> kept separate.
        AssertIslands(Lcg(1, ('I', 200), ('T', 60), ('I', 200)),
            [(0, 205, 0.6, 0.761273), (241, 456, 0.604651, 0.868377)], minGc: 0.6, minOe: 0.7);

    [Test]
    public void FindCpGIslands_TakaiJones_Strict_500bp_55pct_065_FilterAppliedLast() =>
        // Thresholds 0.55 / 0.65 at every step, 200-bp window, length >= 500 filter after joining (TaJoCGI convention).
        AssertIslands(Lcg(5, ('T', 200), ('R', 700), ('T', 300), ('R', 800), ('T', 200)),
            [(172, 1269, 0.605287, 3.264525), (1478, 2736, 0.5938, 3.336583)],
            minLength: 500, minGc: 0.55, minOe: 0.65);

    [Test]
    public void FindCpGIslands_TakaiJones_ShortCandidates_JoinedBeforeLengthFilter()
    {
        // 300 + 50 A + 300: each CG-repeat part alone is < 500 bp, the joined island (0,650) passes the 500-bp filter.
        string seq = string.Concat(Enumerable.Repeat("CG", 150)) + new string('A', 50) + string.Concat(Enumerable.Repeat("CG", 150));
        AssertIslands(seq, [(0, 650, 0.923077, 2.166667)], minLength: 500, minGc: 0.55, minOe: 0.65);
        // Same input but 300 bp alone is < 500
        AssertIslands(string.Concat(Enumerable.Repeat("CG", 150)), [], minLength: 500, minGc: 0.55, minOe: 0.65);
    }

    [Test]
    public void FindCpGIslands_ExplicitWindow_ChangesSearchWindow() =>
        // Same sequence as the first test with a 100-bp window: the extended island differs from the 200-bp one.
        AssertIslands(Lcg(7, ('T', 300), ('R', 450), ('T', 400)), [(276, 1012, 0.607337, 3.212429)],
            windowLength: 100);

    [Test]
    public void FindCpGIslands_MathematicalCpGIsland_ExcludedByMinWindowCpGCount()
    {
        // Takai & Jones 2002 Materials and Methods: "a 300-bp sequence containing one G, 150 Cs, and only one CpG,
        // which would meet the criteria of a CpG island" -> excluded by "at least seven CpGs in these 200 bp".
        string seq = new string('A', 149) + new string('C', 150) + "G";
        AssertIslands(seq, [(100, 300, 0.755, 1.333333)]);
        AssertIslands(seq, [], minWindowCpG: 7);
    }

    [Test]
    public void FindCpGIslands_MinWindowCpGCount_IsPerWindow_NotPerIsland()
    {
        // 400-bp CG repeat: every 200-bp window has 100 CpGs; threshold 100 passes, 101 fails.
        string seq = string.Concat(Enumerable.Repeat("CG", 200));
        AssertIslands(seq, [(0, 400, 1.0, 2.0)], minWindowCpG: 100);
        AssertIslands(seq, [], minWindowCpG: 101);
    }

    [TestCase(0)]
    [TestCase(-5)]
    public void FindCpGIslands_NonPositiveWindow_YieldsNoIslands(int window)
    {
        string seq = string.Concat(Enumerable.Repeat("CG", 200));
        Assert.That(EpigeneticsAnalyzer.FindCpGIslands(seq, windowLength: window), Is.Empty);
    }

    // R13 — O/E denominator uses the full length including N (Gardiner-Garden & Frommer: N = window length).
    // pycoMeth CGI_Finder: obs_exp = cg_count / (c_count * g_count / win_len).
    [Test]
    public void CalculateCpGObservedExpected_LengthIncludesN()
    {
        // CpG=1, C=1, G=1, N=4 -> expected 0.25 -> 4.0
        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected("CGNN"), Is.EqualTo(4.0).Within(1e-12));
    }

    // R13 — differs from SequenceStatistics rho_CG (Karlin / seqinr): normalised by counted dinucleotides, not N.
    // "ACGT": O/E = 1*4/(1*1) = 4.0, rho_CG = f_CG / (f_C f_G) = (1/3) / (1/4 * 1/4) = 5.3333.
    [Test]
    public void CalculateCpGObservedExpected_IsNotKarlinRho()
    {
        var rho = SequenceStatistics.CalculateDinucleotideRatios("ACGT", strandSymmetric: false);
        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected("ACGT"), Is.EqualTo(4.0).Within(1e-12));
        Assert.That(rho["CG"], Is.EqualTo(16.0 / 3.0).Within(1e-12));
    }

    #endregion
}
