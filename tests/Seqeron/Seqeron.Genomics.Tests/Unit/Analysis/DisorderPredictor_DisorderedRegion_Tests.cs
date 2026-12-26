// DISORDER-REGION-001 region detection (boundaries, minimum length, MeanScore) and the sourced default attributes. The retired unsourced
// 0.25-cut-off RegionType labels and rescaled-margin Confidence were deleted (R3-A8.2): their tests are removed, boundaries unchanged.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// DISORDER-REGION-001: Disordered Region Detection
///
/// Tests for <c>IdentifyDisorderedRegions</c> (canonical) and
/// <c>ClassifyDisorderedRegion</c> (classification) from
/// <see cref="DisorderPredictor"/>. Both methods are private static —
/// tested indirectly through the public <c>PredictDisorder()</c> method.
///
/// Sources:
///   Campen et al. (2008) TOP-IDP Scale — PMC2676888, Table 2
///   van der Lee et al. (2014) IDR classification — PMC4095912
///   Ward et al. (2004) Long IDR significance — doi:10.1016/j.jmb.2004.02.002
///   Dunker et al. (2001) disorder/order classification — PMID 11381529
/// </summary>
[TestFixture]
public class DisorderPredictor_DisorderedRegion_Tests
{
    #region DISORDER-REGION-001 — M1–M6: Region Detection

    /// <summary>
    /// M1 — All ordered residues produce no disordered regions.
    /// 30×W has the lowest TOP-IDP propensity (−0.884) → normalized score = 0.0.
    /// Source: Campen et al. (2008) Table 2.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_AllOrdered_NoRegions()
    {
        // W: propensity −0.884, normalized 0.0 — most order-promoting
        string allOrdered = new string('W', 30);

        var result = DisorderPredictor.PredictDisorder(allOrdered, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Is.Empty,
            "30×W (normalized score 0.0) must produce zero disordered regions");
    }

    /// <summary>
    /// M2 — All disordered residues produce exactly one region spanning the full sequence.
    /// 30×P has the highest TOP-IDP propensity (0.987) → normalized score = 1.0.
    /// Source: Campen et al. (2008) Table 2.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_AllDisordered_OneRegion()
    {
        // P: propensity 0.987, normalized 1.0 — most disorder-promoting
        string allDisordered = new string('P', 30);

        var result = DisorderPredictor.PredictDisorder(allDisordered, minRegionLength: 5);

        Assert.Multiple(() =>
        {
            Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
                "30×P (normalized score 1.0) must produce exactly one region");
            Assert.That(result.DisorderedRegions[0].Start, Is.EqualTo(0));
            Assert.That(result.DisorderedRegions[0].End, Is.EqualTo(29));
        });
    }

    /// <summary>
    /// M3 — Region boundaries are exact for a homopolymeric disordered sequence.
    /// 30×E: normalized score ≈ 0.866 → all positions disordered → one region [0, 29].
    /// Source: Campen et al. (2008) Table 2, E propensity = 0.736.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_BoundariesCorrect()
    {
        // E: propensity 0.736, normalized = (0.736+0.884)/1.871 ≈ 0.866 → all disordered
        string sequence = new string('E', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "30×E (normalized ≈ 0.866) must produce exactly one region");
        Assert.Multiple(() =>
        {
            Assert.That(result.DisorderedRegions[0].Start, Is.EqualTo(0),
                "Homopolymeric E: region must start at position 0");
            Assert.That(result.DisorderedRegions[0].End, Is.EqualTo(29),
                "Homopolymeric E: region must end at position 29");
        });
    }

    /// <summary>
    /// M5 — Regions shorter than minRegionLength are excluded.
    /// 30×P with minRegionLength=31 → region length (30) &lt; 31 → no regions.
    /// Source: algorithm definition.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_MinLengthFiltering()
    {
        string sequence = new string('P', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 31);

        Assert.That(result.DisorderedRegions, Is.Empty,
            "Region of 30 residues must be excluded when minRegionLength=31");
    }

    /// <summary>
    /// M6 — Trailing disordered region (at end of sequence) is captured.
    /// W(10)+P(20): P block at positions 10–29. With window=21 (halfWindow=10),
    /// position 11 is the first where ≥12 of 21 window residues are P → score ≈ 0.571 &gt; 0.542.
    /// Region = [11, 29].
    /// Source: algorithm definition — handles "region at end" via end-of-loop check.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_TrailingRegionCaptured()
    {
        // W×10 (ordered) + P×20 (disordered) = 30 residues
        string sequence = new string('W', 10) + new string('P', 20);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "W10+P20 must produce exactly one trailing region");
        Assert.Multiple(() =>
        {
            Assert.That(result.DisorderedRegions[0].Start, Is.EqualTo(11),
                "Window boundary: position 11 has 12P/21 → score 0.571 > 0.542");
            Assert.That(result.DisorderedRegions[0].End, Is.EqualTo(29),
                "Trailing region must extend to the final residue");
        });
    }

    #endregion

    #region DISORDER-REGION-001 — M7–M10: Region flavor (MobiDB-lite 3.0)

    /// <summary>
    /// M7 — Proline-rich classification.
    /// 30×P → MobiDB-lite 3.0 flavor ProlineRich (P fraction 1.0 ≥ 0.32, FCR 0).
    /// </summary>
    [Test]
    public void RegionFlavor_ProlineRich()
    {
        string sequence = new string('P', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Is.Not.Empty);
        Assert.That(result.DisorderedRegions[0].RegionType, Is.EqualTo("ProlineRich"),
            "30×P must carry the MobiDB-lite ProlineRich flavor");
    }

    /// <summary>
    /// M8 — Acidic classification.
    /// 30×E → MobiDB-lite 3.0 flavor NegativePolyelectrolyte (FCR 1 &gt; 0.35, f− = 1).
    /// </summary>
    [Test]
    public void RegionFlavor_NegativePolyelectrolyte()
    {
        // E: propensity 0.736, normalized ≈ 0.866, all disordered
        string sequence = new string('E', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "30×E (normalized ≈ 0.866) must produce exactly one region");
        Assert.That(result.DisorderedRegions[0].RegionType, Is.EqualTo("NegativePolyelectrolyte"),
            "30×E must carry the MobiDB-lite NegativePolyelectrolyte flavor");
    }

    /// <summary>
    /// M9 — Basic classification.
    /// 30×K → MobiDB-lite 3.0 flavor PositivePolyelectrolyte (f+ = 1).
    /// K: propensity 0.586, normalized ≈ 0.786 → all disordered.
    /// </summary>
    [Test]
    public void RegionFlavor_PositivePolyelectrolyte()
    {
        string sequence = new string('K', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "30×K (normalized ≈ 0.786) must produce exactly one region");
        Assert.That(result.DisorderedRegions[0].RegionType, Is.EqualTo("PositivePolyelectrolyte"),
            "30×K must carry the MobiDB-lite PositivePolyelectrolyte flavor");
    }

    /// <summary>
    /// M10 — Ser/Thr-rich classification.
    /// 30×S → MobiDB-lite 3.0 flavor Polar (S in the polar{S,T,N,Q} class, fraction 1.0 ≥ 0.32).
    /// S: propensity 0.341, normalized ≈ 0.655 → all disordered.
    /// </summary>
    [Test]
    public void RegionFlavor_Polar()
    {
        string sequence = new string('S', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "30×S (normalized ≈ 0.655) must produce exactly one region");
        Assert.That(result.DisorderedRegions[0].RegionType, Is.EqualTo("Polar"),
            "30×S must carry the MobiDB-lite Polar flavor");
    }

    #endregion

    #region DISORDER-REGION-001 — M14: Structural Invariants

    /// <summary>
    /// M14 — Regions are non-overlapping and sorted by Start.
    /// W(15)+P(20)+W(15)+P(20)+W(15) → two separated disordered regions.
    /// No region's Start may be ≤ a previous region's End.
    /// Source: single-pass scan guarantees non-overlapping.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_NonOverlapping()
    {
        // Two disordered blocks separated by ordered blocks
        string sequence = new string('W', 15) + new string('P', 20)
                        + new string('W', 15) + new string('P', 20)
                        + new string('W', 15);
        Assert.That(sequence.Length, Is.EqualTo(85), "Precondition: sequence length");

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions.Count, Is.EqualTo(2),
            "Two separated P blocks must produce exactly two regions");

        for (int i = 1; i < result.DisorderedRegions.Count; i++)
        {
            Assert.Multiple(() =>
            {
                Assert.That(result.DisorderedRegions[i].Start,
                    Is.GreaterThan(result.DisorderedRegions[i - 1].End),
                    $"Region {i} Start must be > Region {i - 1} End (non-overlapping)");
                Assert.That(result.DisorderedRegions[i].Start,
                    Is.GreaterThanOrEqualTo(result.DisorderedRegions[i - 1].Start),
                    $"Regions must be sorted by Start");
            });
        }
    }

    #endregion

    #region DISORDER-REGION-001 — S1–S5: SHOULD Tests

    /// <summary>
    /// S2 — Region at the start of the sequence.
    /// P(20)+W(30) = 50 residues. P block at positions 0–19.
    /// Window=21 (halfWindow=10): position 18 has 12P+9W → score 12/21 ≈ 0.571 &gt; 0.542.
    /// Position 19 has 11P+10W → score 11/21 ≈ 0.524 &lt; 0.542.
    /// Region = [0, 18].
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_RegionAtStart()
    {
        string sequence = new string('P', 20) + new string('W', 30);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "Leading P block must produce exactly one region");
        Assert.Multiple(() =>
        {
            Assert.That(result.DisorderedRegions[0].Start, Is.EqualTo(0),
                "Region must start at position 0");
            Assert.That(result.DisorderedRegions[0].End, Is.EqualTo(18),
                "Position 18: 12P in 21-window → score 0.571 > 0.542; position 19: 11P → 0.524 < 0.542");
        });
    }

    /// <summary>
    /// S3 — Region of exactly minRegionLength is included.
    /// 5×P with minRegionLength=5 → region of 5 ≥ 5 → included.
    /// Source: algorithm definition (≥ not >).
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_ExactMinLength_Included()
    {
        string sequence = new string('P', 5);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "Region of exactly minRegionLength=5 must be included");
    }

    /// <summary>
    /// S4 — Region just below minRegionLength is excluded.
    /// 4×P with minRegionLength=5 → region length (4) &lt; 5 → excluded.
    /// Source: algorithm definition.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_BelowMinLength_Excluded()
    {
        string sequence = new string('P', 4);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Is.Empty,
            "Region of 4 residues must be excluded when minRegionLength=5");
    }

    /// <summary>
    /// S5 — Mixed ordered-disordered-ordered sequence: exact central region boundaries.
    /// W(15)+P(20)+W(15) = 50 residues. P block at positions 15–34.
    /// Window=21 (halfWindow=10): position 16 is the first where 12 of 21 residues are P
    /// → score = 12/21 ≈ 0.571 &gt; 0.542. Position 33 is the last disordered.
    /// Region = [16, 33], length = 18.
    /// Source: Campen et al. (2008), window boundary analysis.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_CentralRegion()
    {
        string sequence = new string('W', 15) + new string('P', 20) + new string('W', 15);
        Assert.That(sequence.Length, Is.EqualTo(50), "Precondition: sequence length");

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: 5);

        Assert.That(result.DisorderedRegions, Has.Count.EqualTo(1),
            "Central P block flanked by W must produce exactly one region");
        Assert.Multiple(() =>
        {
            Assert.That(result.DisorderedRegions[0].Start, Is.EqualTo(16),
                "Position 16: 12P in 21-window → score 0.571 > 0.542");
            Assert.That(result.DisorderedRegions[0].End, Is.EqualTo(33),
                "Position 33: 12P in 21-window → last disordered position");
        });
    }

    #endregion

    #region DISORDER-REGION-001 — C1–C3: COULD Tests

    /// <summary>
    /// C2 — Empty sequence produces no disordered regions.
    /// Source: trivial boundary condition.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_EmptySequence_NoRegions()
    {
        var result = DisorderPredictor.PredictDisorder("");

        Assert.That(result.DisorderedRegions, Is.Empty,
            "Empty sequence must produce zero disordered regions");
    }

    #endregion

    #region DISORDER-REGION-001 — Additional Invariant Tests

    /// <summary>
    /// INV-5 — MeanScore for homopolymeric sequences equals the exact normalized TOP-IDP value.
    /// Normalized = (propensity − (−0.884)) / 1.871.
    /// P: 1.0, E: (0.736+0.884)/1.871 ≈ 0.866, K: (0.586+0.884)/1.871 ≈ 0.786, S: (0.341+0.884)/1.871 ≈ 0.655.
    /// Source: Campen et al. (2008) Table 2.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_MeanScoreExactValues()
    {
        // P: propensity 0.987 → normalized 1.0
        var pResult = DisorderPredictor.PredictDisorder(new string('P', 30), minRegionLength: 5);
        Assert.That(pResult.DisorderedRegions[0].MeanScore, Is.EqualTo(1.0).Within(0.001),
            "30×P MeanScore must equal 1.0");

        // E: propensity 0.736 → normalized (0.736+0.884)/1.871 ≈ 0.866
        var eResult = DisorderPredictor.PredictDisorder(new string('E', 30), minRegionLength: 5);
        Assert.That(eResult.DisorderedRegions[0].MeanScore, Is.EqualTo(0.866).Within(0.01),
            "30×E MeanScore must equal (0.736+0.884)/1.871");

        // K: propensity 0.586 → normalized (0.586+0.884)/1.871 ≈ 0.786
        var kResult = DisorderPredictor.PredictDisorder(new string('K', 30), minRegionLength: 5);
        Assert.That(kResult.DisorderedRegions[0].MeanScore, Is.EqualTo(0.786).Within(0.01),
            "30×K MeanScore must equal (0.586+0.884)/1.871");

        // S: propensity 0.341 → normalized (0.341+0.884)/1.871 ≈ 0.655
        var sResult = DisorderPredictor.PredictDisorder(new string('S', 30), minRegionLength: 5);
        Assert.That(sResult.DisorderedRegions[0].MeanScore, Is.EqualTo(0.655).Within(0.01),
            "30×S MeanScore must equal (0.341+0.884)/1.871");
    }

    /// <summary>
    /// INV-1/INV-2 — Region bounds invariant: Start ≥ 0, End &lt; sequence.Length, End ≥ Start.
    /// Tested across diverse inputs to catch off-by-one errors.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_BoundsInvariant()
    {
        var inputs = new[]
        {
            new string('P', 30),                                 // full span
            new string('P', 5),                                  // minimal region
            new string('W', 10) + new string('P', 20),           // trailing
            new string('P', 20) + new string('W', 30),           // leading
            new string('W', 15) + new string('P', 20) + new string('W', 15), // central
            new string('W', 15) + new string('P', 20)
                + new string('W', 15) + new string('P', 20)
                + new string('W', 15),                           // multi-region
        };

        foreach (string seq in inputs)
        {
            var result = DisorderPredictor.PredictDisorder(seq, minRegionLength: 5);
            foreach (var region in result.DisorderedRegions)
            {
                Assert.Multiple(() =>
                {
                    Assert.That(region.Start, Is.GreaterThanOrEqualTo(0),
                        $"Start must be ≥ 0 for seq[0]='{seq[0]}' len={seq.Length}");
                    Assert.That(region.End, Is.LessThan(seq.Length),
                        $"End must be < {seq.Length} for seq[0]='{seq[0]}'");
                    Assert.That(region.End, Is.GreaterThanOrEqualTo(region.Start),
                        $"End must be ≥ Start for seq[0]='{seq[0]}'");
                });
            }
        }
    }

    /// <summary>
    /// INV-3 — Every region length ≥ minRegionLength.
    /// Source: algorithm definition.
    /// </summary>
    [Test]
    public void IdentifyDisorderedRegions_AllRegionsAboveMinLength()
    {
        const int minLen = 5;
        string sequence = new string('W', 15) + new string('P', 20)
                        + new string('W', 15) + new string('P', 20)
                        + new string('W', 15);

        var result = DisorderPredictor.PredictDisorder(sequence, minRegionLength: minLen);

        foreach (var region in result.DisorderedRegions)
        {
            int length = region.End - region.Start + 1;
            Assert.That(length, Is.GreaterThanOrEqualTo(minLen),
                $"Region [{region.Start}–{region.End}] length {length} must be ≥ {minLen}");
        }
    }

    #endregion

    #region PredictDisorder (default) — sourced attributes only (R2-A7.1)

    private const string AlphaSynuclein =
        "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA";

    /// <summary>
    /// α-synuclein (UniProt P37840). Region boundaries and mean scores recomputed by an independent
    /// Python implementation of Campen et al. (2008) (Table 2 scale normalised by (x+0.884)/1.871,
    /// centred window 21 truncated at termini, cutoff ≥ 0.542; no minimum run length, Campen defines none (R3-A7.3): the 2-residue run 87-88 `IA` is a region of the default call, MobiDB-lite's IDR minimum of 20 removes it). RegionType is the MobiDB-lite flavor name
    /// (MobiDB-lite consensus.py/states.py rule, recomputed independently in Python).
    /// </summary>
    [Test]
    public void PredictDisorder_AlphaSynuclein_BoundariesAndFlavorNames_MatchIndependentReference()
    {
        var all = DisorderPredictor.PredictDisorder(AlphaSynuclein).DisorderedRegions;
        var regions = DisorderPredictor.PredictDisorder(AlphaSynuclein, minRegionLength: DisorderPredictor.MobiDbLiteMinRegionLength).DisorderedRegions;

        Assert.Multiple(() =>
        {
            Assert.That(all.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (10, 43), (47, 66), (87, 88), (94, 139) }), "default: every maximal run");
            Assert.That(all[2].MeanScore, Is.EqualTo(0.5479371866330711).Within(1e-12));
            Assert.That(all[2].RegionType, Is.EqualTo("WeaklyCharged"), "IA: no charge, C, P, G, polar or low-complexity class");
            Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (10, 43), (47, 66), (94, 139) }));
            Assert.That(regions.Select(r => r.RegionType), Is.EqualTo(new[] { "WeaklyCharged", "WeaklyCharged", "Polyampholyte" }));
            Assert.That(regions.Select(r => r.RegionType), Is.EqualTo(regions.Select(r => r.Flavor.ToString())));
            Assert.That(regions[0].MeanScore, Is.EqualTo(0.5851639426481442).Within(1e-12));
            Assert.That(regions[1].MeanScore, Is.EqualTo(0.5699485887353337).Within(1e-12));
            Assert.That(regions[2].MeanScore, Is.EqualTo(0.6185213382503114).Within(1e-12));
        });
    }

    /// <summary>The default result is identical to PredictDisorderRegions and is valid under Strict (no limitation guard).</summary>
    [Test]
    public void PredictDisorder_Default_NeverThrowsUnderStrict_AndEqualsPredictDisorderRegions()
    {
        DisorderPredictor.DisorderPredictionResult strict;
        using (LimitationPolicy.UseStrict())
            strict = DisorderPredictor.PredictDisorder(AlphaSynuclein);
        var regionsApi = DisorderPredictor.PredictDisorderRegions(AlphaSynuclein);
        Assert.That(strict.DisorderedRegions, Is.EqualTo(regionsApi.DisorderedRegions));
    }

    #endregion

    #region DISORDER-REGION-001 — default minimum region length (audit R3-A7.3)

    // Campen 2008 classifies single residues (index I < 0 => disordered) and defines no minimum region length: the default is 1
    // (every maximal run); MobiDB-lite's 20 is passed explicitly. Oracle: independent Python evaluation of the TOP-IDP scale
    // (Table 2 values, window 3, normalised (v + 0.884) / 1.871, cut-off 0.542) over the sequence below.
    private const string ShortRuns = "NNNNNNNNPNNNNNNPPENNNNNNNNPNNNNN";

    [Test]
    public void PredictDisorder_DefaultMinRegionLength_IsOne_EveryMaximalRunIsARegion()
    {
        Assert.That(DisorderPredictor.CampenMinRegionLength, Is.EqualTo(1));
        var regions = DisorderPredictor.PredictDisorder(ShortRuns, windowSize: 3).DisorderedRegions;

        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (7, 9), (14, 18), (25, 27) }));
        Assert.That(regions.Select(r => r.MeanScore), Is.EqualTo(new[] { 0.650810618207732, 0.7636557990379476, 0.650810618207732 }).Within(1e-12));
    }

    [Test]
    public void PredictDisorder_ExplicitMinRegionLength_FiltersTheRuns()
    {
        Assert.Multiple(() =>
        {
            Assert.That(DisorderPredictor.PredictDisorder(ShortRuns, 3, minRegionLength: 5).DisorderedRegions.Select(r => (r.Start, r.End)),
                Is.EqualTo(new[] { (14, 18) }), "the former default 5");
            Assert.That(DisorderPredictor.PredictDisorder(ShortRuns, 3, minRegionLength: DisorderPredictor.MobiDbLiteMinRegionLength).DisorderedRegions,
                Is.Empty, "MobiDB-lite: IDRs of at least 20 residues");
            Assert.That(DisorderPredictor.PredictDisorderRegions(ShortRuns, 3).DisorderedRegions, Has.Count.EqualTo(3));
        });
    }

    #endregion
}
