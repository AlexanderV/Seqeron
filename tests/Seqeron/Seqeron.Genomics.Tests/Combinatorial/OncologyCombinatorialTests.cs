namespace Seqeron.Genomics.Tests.Combinatorial;

/// <summary>
/// Combinatorial (pairwise / full-grid) tests for the Oncology area.
///
/// See <see cref="CompositionCombinatorialTests"/> for the rationale of
/// combinatorial testing. Each grid cell carries a real business assertion;
/// small grids (3³ = 27) use the exhaustive <c>[Combinatorial]</c> product,
/// a strict superset of pairwise.
/// — docs/checklists/09_COMBINATORIAL_TESTING.md §Description.
/// </summary>
[TestFixture]
[Category("Combinatorial")]
[Category("Oncology")]
public class OncologyCombinatorialTests
{
    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-IMMUNE-001 — Immune infiltration estimation (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 86.
    // Spec: tests/TestSpecs/ONCO-IMMUNE-001.md (ImmuneAnalyzer.EstimateInfiltration / DeconvoluteImmuneCells).
    // ADVANCED_TESTING_CHECKLIST.md §10 (Combinatorial / Pairwise).
    //
    // Sources:
    //   Yoshihara et al. (2013), Nat. Commun. 4:2612 — ESTIMATE immune/stromal scoring + purity.
    //   Barbie et al. (2009), Nature 462:108-112 — ssGSEA enrichment (rank-weighted, τ=0.25).
    //   Hänzelmann et al. (2013), BMC Bioinformatics 14:7 — GSVA ssGSEA integral form.
    //   Lawson & Hanson (1995), SIAM, Ch.23 — NNLS. Abbas et al. (2009), PLoS One 4:e6098 — deconvolution.
    //   Newman et al. (2015), Nat. Methods 12:453-457 — LM22 cell-type framework.
    //
    // Checklist axes for this row are geneSetSize(3) × normalization(3) × nPermutations(3).
    // Both ImmuneAnalyzer methods are CLOSED-FORM and DETERMINISTIC: there is no permutation
    // resampling step and no tunable normalization "mode" knob in the API. Per the campaign
    // convention we map the nominal axes onto the real, implemented knobs and document it here:
    //
    //   • geneSetSize  → realised in BOTH grids: ssGSEA grid varies the number of signature
    //                    (hit) genes nHits ∈ {1,2,3}; NNLS grid varies the cell-type signatures
    //                    that compose the mixture.
    //   • normalization→ the two normalization regimes that genuinely exist: the ssGSEA
    //                    rank-weight normalization (Σ rank^τ; grid 1) and the NNLS Σf = 1
    //                    simplex normalization (grid 2, asserted in every cell, INV-2).
    //   • nPermutations→ no permutation step exists; replaced by the structural axes that DO
    //                    drive the output — profile size N and hit placement (grid 1, ssGSEA)
    //                    and the mixture weight (grid 2, NNLS).
    //
    // Each grid is 3 × 3 × 3 = 27 cells = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the enrichment / deconvolution output is a JOINT function of all
    // three axes at once — no single axis explains a cell, and flipping one axis (hit placement,
    // or mixture weight) flips the result. The interaction-witness tests prove the suite genuinely
    // needs the combination.
    // ═══════════════════════════════════════════════════════════════════════

    private const double SsGseaTau = 0.25; // Barbie et al. (2009); GSVA default.

    /// <summary>Where the signature (hit) genes sit in the descending-expression ranking.</summary>
    public enum HitPlacement
    {
        /// <summary>Hits occupy the highest-expression ranks → positive enrichment.</summary>
        Top,

        /// <summary>Hits occupy the lowest-expression ranks → negative enrichment.</summary>
        Bottom,

        /// <summary>Hits spread evenly across the ranking.</summary>
        Spread,
    }

    // ───────────────────────────────────────────────────────────────────────
    // Grid 1 — ssGSEA enrichment (EstimateInfiltration)
    // Axes: profileSize N(3) × geneSetSize nHits(3) × hitPlacement(3) = 27.
    // ───────────────────────────────────────────────────────────────────────

    /// <summary>
    /// For every (N, nHits, placement) the production ssGSEA immune score must equal the
    /// rank-based enrichment integral computed independently from its mathematical definition —
    /// ES = Σ_p RS(p) over the descending-ranked walk, hits weighted by rank^τ / Σrank^τ and
    /// misses by 1/N_miss (Barbie et al. 2009; Hänzelmann et al. 2013). Stromal genes are empty,
    /// so EstimateScore collapses to the immune score (definition cross-check).
    /// </summary>
    [Test, Combinatorial]
    public void EstimateInfiltration_SsGseaGrid_MatchesRankBasedIntegral(
        [Values(4, 6, 8)] int profileSize,
        [Values(1, 2, 3)] int geneSetSize,
        [Values] HitPlacement placement)
    {
        var (profile, hitGenes, values, hitIdx) = BuildEnrichmentProfile(profileSize, geneSetSize, placement);

        double expected = GroundTruthSsGseaIntegral(values, hitIdx);

        var result = ImmuneAnalyzer.EstimateInfiltration(profile, hitGenes, Array.Empty<string>());

        result.ImmuneScore.Should().BeApproximately(expected, 1e-9,
            "production ssGSEA must equal the rank-based integral defined by Barbie/Hänzelmann");
        result.StromalScore.Should().Be(0.0, "no stromal genes overlap the profile");
        result.EstimateScore.Should().BeApproximately(expected, 1e-9,
            "ESTIMATE score = immune + stromal collapses to the immune score when stromal = 0");
        result.OverlappingImmuneGenes.Should().Be(geneSetSize, "all hit genes are present in the profile");
    }

    /// <summary>
    /// Interaction witness (placement axis): for a fixed profile and gene-set size, concentrating
    /// the signature among the highest-expression genes yields positive enrichment, among the
    /// lowest-expression genes yields negative enrichment. This is the biological meaning of
    /// ssGSEA — a result that flips purely on the placement axis, proving the grid needs it.
    /// </summary>
    [Test]
    public void EstimateInfiltration_HitPlacement_FlipsEnrichmentSign()
    {
        var top = BuildEnrichmentProfile(8, 2, HitPlacement.Top);
        var bottom = BuildEnrichmentProfile(8, 2, HitPlacement.Bottom);

        double topScore = ImmuneAnalyzer.EstimateInfiltration(top.profile, top.hitGenes, Array.Empty<string>()).ImmuneScore;
        double bottomScore = ImmuneAnalyzer.EstimateInfiltration(bottom.profile, bottom.hitGenes, Array.Empty<string>()).ImmuneScore;

        topScore.Should().BeGreaterThan(0.0, "a set concentrated in highly-expressed genes is positively enriched");
        bottomScore.Should().BeLessThan(0.0, "a set concentrated in lowly-expressed genes is negatively enriched");
        topScore.Should().BeGreaterThan(bottomScore, "enrichment is monotone in the hit ranks");
    }

    // ───────────────────────────────────────────────────────────────────────
    // Grid 2 — NNLS deconvolution (DeconvoluteImmuneCells)
    // Axes: cellTypeA(3) × cellTypeB(3) × mixtureWeight(3) = 27.
    // ───────────────────────────────────────────────────────────────────────

    /// <summary>
    /// For every two-component mixture m = wₐ·Sₐ + w_b·S_b (a point inside the column space of the
    /// signature matrix), NNLS must satisfy its defining guarantees across the whole grid:
    /// non-negativity (f ≥ 0, INV-1), simplex normalization (Σf = 1, INV-2), and a zero-residual
    /// reconstruction (RMSE → 0, correlation → 1) because the global least-squares minimum is 0.
    /// Source: Lawson & Hanson (1995); Abbas et al. (2009).
    /// </summary>
    [Test, Combinatorial]
    public void DeconvoluteImmuneCells_TwoComponentMixtureGrid_SatisfiesNnlsInvariants(
        [Values("T_cells_CD8", "Monocytes", "Plasma_cells")] string cellTypeA,
        [Values("B_cells_naive", "Neutrophils", "Mast_cells_resting")] string cellTypeB,
        [Values(0.25, 0.5, 0.75)] double weightA)
    {
        var profile = BuildMixtureProfile(cellTypeA, weightA, cellTypeB, 1.0 - weightA);

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(profile);

        result.CellFractions.Values.Should().OnlyContain(f => f >= -1e-9,
            "[INV-1] NNLS enforces non-negative fractions");
        result.CellFractions.Values.Sum().Should().BeApproximately(1.0, 1e-6,
            "[INV-2] fractions are normalized onto the simplex Σf = 1");
        result.Rmse.Should().BeLessThan(1e-6,
            "the mixture lies in the column space, so the least-squares residual is 0");
        result.Correlation.Should().BeApproximately(1.0, 1e-6,
            "zero-residual reconstruction means observed and reconstructed profiles are identical");
        result.OverlappingGenes.Should().BeGreaterThan(0, "the mixture genes overlap the signature matrix");
    }

    /// <summary>
    /// Interaction witness (cell-type × weight): when both components carry marker genes unique to
    /// their column, NNLS recovers the exact mixing weights, and flipping the weight axis flips the
    /// recovered fractions. CD8A/CD8B are unique to T_cells_CD8; CD79A/PAX5/BANK1 are unique to
    /// B_cells_naive — so the zero-residual solution is unique. Source: Abbas et al. (2009) linearity.
    /// </summary>
    [Test]
    public void DeconvoluteImmuneCells_UniqueMarkerMixture_RecoversWeights_FlipsOnWeightAxis()
    {
        var mix25 = BuildMixtureProfile("T_cells_CD8", 0.25, "B_cells_naive", 0.75);
        var mix75 = BuildMixtureProfile("T_cells_CD8", 0.75, "B_cells_naive", 0.25);

        var r25 = ImmuneAnalyzer.DeconvoluteImmuneCells(mix25);
        var r75 = ImmuneAnalyzer.DeconvoluteImmuneCells(mix75);

        r25.CellFractions["T_cells_CD8"].Should().BeApproximately(0.25, 1e-6);
        r25.CellFractions["B_cells_naive"].Should().BeApproximately(0.75, 1e-6);
        r75.CellFractions["T_cells_CD8"].Should().BeApproximately(0.75, 1e-6);
        r75.CellFractions["B_cells_naive"].Should().BeApproximately(0.25, 1e-6);

        foreach (var (cellType, fraction) in r25.CellFractions)
        {
            if (cellType is not ("T_cells_CD8" or "B_cells_naive"))
                fraction.Should().BeApproximately(0.0, 1e-6, "non-mixture components are absent");
        }
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-SOMATIC-001 — Somatic mutation calling (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 87.
    // Spec: tests/TestSpecs/ONCO-SOMATIC-001.md (OncologyAnalyzer.CallSomaticMutations / Classify).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Saunders et al. (2012) Strelka; Kim et al. (2018) Strelka2; Benjamin et al. (2019)
    // Mutect2; Yan et al. (2021) Sci. Rep. 11:11640 (5% WES limit of detection).
    //
    // The caller is a deterministic two-threshold rule over (f_t, f_n):
    //   f_t < tumorThreshold              → NotDetected   (below the tumor LoD; Yan 2021)
    //   f_t ≥ tumorThreshold, f_n ≤ 0.01  → Somatic       (present in tumor, ref/ref normal; Saunders 2012)
    //   f_t ≥ tumorThreshold, f_n > 0.01  → Germline      (present in matched normal; Benjamin 2019)
    //   score = max(0, f_t − f_n) for somatic, else 0.
    //
    // Checklist axes minVaf(3) × minDepth(3) × strandBias(2) — the caller has no depth or strand
    // parameter (those belong to artifact filtering, ONCO-ARTIFACT-001 row 90). Per the campaign
    // convention we map the nominal axes onto the real knobs and document it:
    //   • minVaf      → tumorVafThreshold ∈ {0.02, 0.05, 0.10} (the real parameter).
    //   • minDepth    → tumor sequencing depth ∈ {50, 100, 200}. With the alt-supporting count held
    //                   FIXED (6 reads), depth genuinely drives f_t = 6/depth, so depth × threshold
    //                   jointly decide presence — the real "depth matters for low-count calls" effect.
    //   • strandBias  → the binary normal-channel artifact axis the somatic rule actually responds to:
    //                   {Clean normal (f_n = 0, ref/ref) → somatic, Contaminated normal (f_n = 0.20,
    //                   CHIP/germline leakage) → germline}.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: status is a JOINT function of all three axes — no single axis fixes
    // the outcome (each one appears in at least one status flip). Every cell asserts the full
    // SomaticCall against the rule re-derived independently from the realized read counts.
    // ═══════════════════════════════════════════════════════════════════════

    private const int SomaticFixedAltReads = 6;        // alt-supporting reads held constant across depths
    private const double NormalNoiseCeiling = 0.01;    // DefaultNormalVafThreshold
    private const double ContaminatedNormalVaf = 0.20; // CHIP/germline leakage well above the noise ceiling

    /// <summary>Matched-normal channel state — the binary "artifact" axis the somatic rule responds to.</summary>
    public enum NormalState
    {
        /// <summary>Homozygous-reference normal (f_n = 0): a true somatic site.</summary>
        Clean,

        /// <summary>Normal carries the allele above the noise ceiling (f_n = 0.20): germline/CHIP leakage.</summary>
        Contaminated,
    }

    /// <summary>
    /// For every (tumorThreshold, depth, normalState) the production classification, VAFs and somatic
    /// score must equal the two-threshold rule re-derived from the realized read counts. With the alt
    /// count fixed at 6, depth changes f_t = 6/depth so the depth and threshold axes jointly decide
    /// presence; the normal axis decides somatic-vs-germline once present.
    /// </summary>
    [Test, Combinatorial]
    public void CallSomaticMutations_VafDepthNormalGrid_MatchesTwoThresholdRule(
        [Values(0.02, 0.05, 0.10)] double tumorThreshold,
        [Values(50, 100, 200)] int depth,
        [Values] NormalState normalState)
    {
        int normalAlt = normalState == NormalState.Clean ? 0 : (int)Math.Round(ContaminatedNormalVaf * depth);
        var variant = new OncologyAnalyzer.VariantObservation(
            "chr1", 1000, "C", "T",
            TumorAltReads: SomaticFixedAltReads, TumorTotalReads: depth,
            NormalAltReads: normalAlt, NormalTotalReads: depth);

        // Independent ground truth from the realized read counts.
        double tumorVaf = (double)SomaticFixedAltReads / depth;
        double normalVaf = (double)normalAlt / depth;
        OncologyAnalyzer.SomaticStatus expectedStatus;
        if (tumorVaf < tumorThreshold)
            expectedStatus = OncologyAnalyzer.SomaticStatus.NotDetected;
        else if (normalVaf <= NormalNoiseCeiling)
            expectedStatus = OncologyAnalyzer.SomaticStatus.Somatic;
        else
            expectedStatus = OncologyAnalyzer.SomaticStatus.Germline;
        double expectedScore = expectedStatus == OncologyAnalyzer.SomaticStatus.Somatic ? tumorVaf - normalVaf : 0.0;

        var call = OncologyAnalyzer.Classify(variant, tumorThreshold);

        call.Status.Should().Be(expectedStatus, "the two-threshold rule decides status jointly from f_t and f_n");
        call.TumorVaf.Should().BeApproximately(tumorVaf, 1e-12);
        call.NormalVaf.Should().BeApproximately(normalVaf, 1e-12);
        call.SomaticScore.Should().BeApproximately(expectedScore, 1e-12, "somatic score = max(0, f_t − f_n)");
    }

    /// <summary>
    /// Interaction witness (depth × threshold): with the alt count fixed at 6 and a strict 10% tumor
    /// threshold, the very same allele is called Somatic at 50× (f_t = 0.12) but drops to NotDetected
    /// at 200× (f_t = 0.03). The status flips purely on the depth axis — the grid genuinely needs it.
    /// </summary>
    [Test]
    public void CallSomaticMutations_DepthAxis_FlipsPresence()
    {
        var shallow = new OncologyAnalyzer.VariantObservation("chr1", 1, "C", "T", 6, 50, 0, 50);
        var deep = new OncologyAnalyzer.VariantObservation("chr1", 1, "C", "T", 6, 200, 0, 200);

        OncologyAnalyzer.Classify(deep, tumorVafThreshold: 0.10).Status
            .Should().Be(OncologyAnalyzer.SomaticStatus.NotDetected, "6/200 = 3% is below the 10% LoD");
        OncologyAnalyzer.Classify(shallow, tumorVafThreshold: 0.10).Status
            .Should().Be(OncologyAnalyzer.SomaticStatus.Somatic, "6/50 = 12% clears the 10% LoD with a clean normal");
    }

    /// <summary>
    /// Interaction witness (normal axis): a present tumor allele is Somatic against a clean normal but
    /// Germline once the matched normal carries the allele above the noise ceiling. Source: Mutect2
    /// germline filtering (Benjamin et al. 2019).
    /// </summary>
    [Test]
    public void CallSomaticMutations_NormalAxis_FlipsSomaticVsGermline()
    {
        var clean = new OncologyAnalyzer.VariantObservation("chr1", 1, "C", "T", 30, 100, 0, 100);
        var contaminated = new OncologyAnalyzer.VariantObservation("chr1", 1, "C", "T", 30, 100, 20, 100);

        OncologyAnalyzer.Classify(clean).Status
            .Should().Be(OncologyAnalyzer.SomaticStatus.Somatic, "ref/ref normal → somatic");
        OncologyAnalyzer.Classify(contaminated).Status
            .Should().Be(OncologyAnalyzer.SomaticStatus.Germline, "normal carries the allele at 20% → germline");
    }

    /// <summary>
    /// Worked example (spec M1): a clear somatic SNV, tumor 25/100 against a clean normal 0/100, is
    /// classified Somatic with score = f_t − f_n = 0.25. Source: Saunders et al. (2012).
    /// </summary>
    [Test]
    public void CallSomaticMutations_ClearSomatic_WorkedExample()
    {
        var variant = new OncologyAnalyzer.VariantObservation("chr7", 140_453_136, "A", "T", 25, 100, 0, 100);

        var call = OncologyAnalyzer.Classify(variant);

        call.Status.Should().Be(OncologyAnalyzer.SomaticStatus.Somatic);
        call.TumorVaf.Should().BeApproximately(0.25, 1e-12);
        call.SomaticScore.Should().BeApproximately(0.25, 1e-12);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-DRIVER-001 — Driver mutation detection, Vogelstein 20/20 rule (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 89.
    // Spec: tests/TestSpecs/ONCO-DRIVER-001.md (OncologyAnalyzer.IdentifyDriverMutations / ClassifyGene).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Vogelstein et al. (2013) Science 339:1546-1558 (20/20 rule, strict ">20%"); Tokheim &
    // Karchin (2020); Schroeder et al. (2014) (truncating categories); Miller et al. (2017) (a recurrent
    // position needs ≥2 mutations at the same codon).
    //
    // Gene role: recurrent fraction > 0.20 → Oncogene if truncating fraction ≤ 0.05 else TumorSuppressor;
    // otherwise truncating > 0.20 → TumorSuppressor. A mutation is reported iff it makes up its gene's score
    // (recurrent in an oncogene; truncating in a TSG, plus recurrent when both criteria pass) OR its
    // (gene, position) is in the caller-supplied hotspot set.
    //
    // Checklist axes recurrence(3) × hotspot(2) × geneList(2) map onto the real predicate inputs:
    //   • recurrence → copies of the query missense at the SAME codon, k ∈ {1, 2, 4}: 1 = not recurrent
    //     (needs ≥2); 2 = recurrent but fraction exactly 0.20 (NOT > 0.20, strict); 4 = fraction 0.40 →
    //     Oncogene. Exercises the strict-inequality OG criterion (INV-2, INV-5).
    //   • geneList → whether the SAME gene also carries a truncating block making it a TumorSuppressor
    //     independent of recurrence (the data-derived "driver gene list"): {Absent, Present}.
    //   • hotspot → whether the query (gene, position) is in the caller hotspot set: {Absent, Present}
    //     — the rescue path that reports a mutation even when its gene is Ambiguous.
    // Grid = 3 × 2 × 2 = 12 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: each axis independently can turn a non-driver into a reported driver —
    // recurrence (k=4), the TSG background, and the hotspot rescue are three separate routes. The role
    // and the reported-membership are checked against the 20/20 rule re-derived from the construction.
    // ═══════════════════════════════════════════════════════════════════════

    private const string FocalGene = "GENEX";
    private const int FocalPosition = 100;
    private const int DriverSpectrumTotal = 10; // fixed denominator → predictable 20/20 fractions

    /// <summary>Recurrence of the query missense codon — drives the oncogene (recurrent-missense) criterion.</summary>
    public enum Recurrence
    {
        /// <summary>k = 1 copy: a singleton, not a recurrent position (Miller 2017 needs ≥2).</summary>
        NotRecurrent,

        /// <summary>k = 2 copies: recurrent, fraction exactly 0.20 — NOT &gt; 0.20 (strict threshold).</summary>
        AtThreshold,

        /// <summary>k = 4 copies: fraction 0.40 &gt; 0.20 → Oncogene.</summary>
        AboveThreshold,
    }

    private static int RecurrenceCopies(Recurrence r) => r switch
    {
        Recurrence.NotRecurrent => 1,
        Recurrence.AtThreshold => 2,
        Recurrence.AboveThreshold => 4,
        _ => throw new ArgumentOutOfRangeException(nameof(r)),
    };

    /// <summary>
    /// For every (recurrence, TSG background, hotspot) the gene's 20/20 role and whether the query
    /// missense is reported as a driver must match the rule re-derived from the construction. The query
    /// is reported iff it is recurrent in a gene passing the recurrent criterion OR it is at a known hotspot; the result is always a
    /// subset of the input.
    /// </summary>
    [Test, Combinatorial]
    public void IdentifyDriverMutations_RecurrenceTsgHotspotGrid_MatchesTwentyTwentyRule(
        [Values] Recurrence recurrence,
        [Values(false, true)] bool tsgBackground,
        [Values(false, true)] bool hotspot)
    {
        int k = RecurrenceCopies(recurrence);
        var spectrum = BuildDriverGeneSpectrum(k, tsgBackground);
        var query = new OncologyAnalyzer.GeneMutation(FocalGene, FocalPosition, OncologyAnalyzer.MutationConsequence.Missense);
        var hotspots = hotspot
            ? new HashSet<(string, int)> { (FocalGene, FocalPosition) }
            : null;

        // Independent ground truth (20/20 rule applied to the known construction; fixed denominator 10).
        double recurrentMissenseFraction = (k >= 2 ? k : 0) / (double)DriverSpectrumTotal;
        double truncatingFraction = (tsgBackground ? 5 : 0) / (double)DriverSpectrumTotal;
        bool isOg = recurrentMissenseFraction > 0.20;
        bool isTsg = truncatingFraction > 0.20;
        OncologyAnalyzer.DriverGeneRole expectedRole =
            isOg ? (truncatingFraction <= 0.05 ? OncologyAnalyzer.DriverGeneRole.Oncogene
                                               : OncologyAnalyzer.DriverGeneRole.TumorSuppressor)
            : isTsg ? OncologyAnalyzer.DriverGeneRole.TumorSuppressor
            : OncologyAnalyzer.DriverGeneRole.Ambiguous;
        // A singleton missense inside a driver gene is a passenger.
        bool expectedReported = isOg || hotspot;

        var classification = OncologyAnalyzer.ClassifyGene(spectrum);
        var drivers = OncologyAnalyzer.IdentifyDriverMutations(spectrum, hotspots);

        classification.Role.Should().Be(expectedRole, "the 20/20 rule decides the gene role");
        classification.RecurrentMissenseFraction.Should().BeApproximately(recurrentMissenseFraction, 1e-12);
        classification.TruncatingFraction.Should().BeApproximately(truncatingFraction, 1e-12);
        drivers.Contains(query).Should().Be(expectedReported,
            "a mutation is reported iff it makes up its gene's score or its position is a hotspot");
        drivers.Should().OnlyContain(m => spectrum.Contains(m), "[INV-1] drivers ⊆ input");
    }

    /// <summary>
    /// Interaction witness: an otherwise-Ambiguous gene (a singleton missense, no truncating block) is
    /// NOT reported on its own. Recurrence (k=4, Oncogene) and a caller hotspot rescue it; a truncating
    /// block makes the gene a TumorSuppressor but leaves this singleton missense a passenger.
    /// </summary>
    [Test]
    public void IdentifyDriverMutations_AxesActIndependently()
    {
        var query = new OncologyAnalyzer.GeneMutation(FocalGene, FocalPosition, OncologyAnalyzer.MutationConsequence.Missense);

        var ambiguous = BuildDriverGeneSpectrum(1, tsgBackground: false);
        OncologyAnalyzer.IdentifyDriverMutations(ambiguous).Should().NotContain(query,
            "a singleton missense in an Ambiguous gene is not a driver");

        OncologyAnalyzer.IdentifyDriverMutations(BuildDriverGeneSpectrum(4, tsgBackground: false))
            .Should().Contain(query, "recurrence axis: k=4 → Oncogene");
        OncologyAnalyzer.IdentifyDriverMutations(BuildDriverGeneSpectrum(1, tsgBackground: true))
            .Should().HaveCount(5).And.NotContain(query,
                "geneList axis: truncating block → TumorSuppressor; the singleton missense stays a passenger");
        OncologyAnalyzer.IdentifyDriverMutations(ambiguous, new HashSet<(string, int)> { (FocalGene, FocalPosition) })
            .Should().Contain(query, "hotspot axis: caller hotspot rescues the Ambiguous gene");
    }

    /// <summary>
    /// Worked example (spec M1): IDH1-like gene, all 10 mutations missense at codon 132 → recurrent-
    /// missense fraction 1.00, Oncogene. Source: Vogelstein et al. (2013); Miller et al. (2017).
    /// </summary>
    [Test]
    public void ClassifyGene_AllRecurrentMissense_OncogeneWorkedExample()
    {
        var mutations = Enumerable.Range(0, 10)
            .Select(_ => new OncologyAnalyzer.GeneMutation("IDH1", 132, OncologyAnalyzer.MutationConsequence.Missense))
            .ToList();

        var c = OncologyAnalyzer.ClassifyGene(mutations);

        c.Role.Should().Be(OncologyAnalyzer.DriverGeneRole.Oncogene);
        c.RecurrentMissenseFraction.Should().BeApproximately(1.0, 1e-12);
        c.TruncatingFraction.Should().BeApproximately(0.0, 1e-12);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-ARTIFACT-001 — Sequencing artifact detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 90.
    // Spec: tests/TestSpecs/ONCO-ARTIFACT-001.md (OncologyAnalyzer.ClassifyArtifact / FilterArtifacts).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Chen et al. (2017) Science 355:752-756 (OxoG G>T excess, GIV); Nature Methods (2017)
    // (GIV=1 undamaged, >1.5 damaged); Do & Dobrovic (2015) (FFPE C>T/G>A deamination, disjoint from
    // OxoG); GATK FisherStrand (FS = −10·log10 two-sided Fisher p).
    //
    // IsArtifact rule:  FFPE (C>T/G>A) → always artifact;  OxoG (G>T/C>A) → artifact iff GIV > 1.5;
    // any other substitution → not an artifact. The Fisher strand-bias FS is computed and reported as a
    // separate output (it is monotone in strand segregation; it does NOT gate IsArtifact here).
    //
    // Checklist axes strandBias(3) × baseQual(3) × position(2) — the model has no base-quality or read-
    // position field. Per the campaign convention we map them onto the real knobs and document it:
    //   • strandBias → the 2×2 strand contingency table {Balanced [20,20,20,20] → FS=0, Mild [20,20,16,4],
    //     Strong [30,0,0,30]}: the real FisherStrand input; drives FS monotonically (INV-3, INV-5).
    //   • baseQual   → the GIV read-orientation imbalance {Undamaged 100/100=1.0, Boundary 150/100=1.5,
    //     Damaged 200/100=2.0}: the per-read-pair evidence that gates the OxoG call (strict > 1.5).
    //   • position   → the artifact substitution FAMILY {FFPE deamination C>T, OxoG oxidation G>T}: the two
    //     disjoint artifact classes (INV-4). The non-artifact class (e.g. A>G) is covered by a witness.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: IsArtifact is a JOINT function of family and GIV — FFPE ignores GIV while
    // OxoG flips on the GIV axis at the strict 1.5 boundary — while FS depends only on the strand table.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Artifact substitution family — the two disjoint artifact classes (Do & Dobrovic; Chen).</summary>
    public enum ArtifactFamily
    {
        /// <summary>FFPE cytosine-deamination C&gt;T: always an artifact by substitution class.</summary>
        FfpeDeamination,

        /// <summary>OxoG oxidation G&gt;T: an artifact only when the GIV imbalance exceeds 1.5.</summary>
        OxoG,
    }

    /// <summary>GIV read-orientation imbalance level (the OxoG-gating evidence).</summary>
    public enum GivLevel
    {
        /// <summary>R1 = R2 → GIV 1.0 (balanced, undamaged).</summary>
        Undamaged,

        /// <summary>150/100 → GIV exactly 1.5: NOT &gt; 1.5 (strict damaged threshold).</summary>
        Boundary,

        /// <summary>200/100 → GIV 2.0 &gt; 1.5 (damaged).</summary>
        Damaged,
    }

    /// <summary>Strand contingency-table segregation level (drives the FisherStrand FS).</summary>
    public enum StrandSegregation
    {
        /// <summary>[20,20,20,20]: perfectly balanced, Fisher p = 1 → FS = 0.</summary>
        Balanced,

        /// <summary>[20,20,16,4]: moderate strand skew → FS &gt; 0.</summary>
        Mild,

        /// <summary>[30,0,0,30]: complete strand segregation → large FS.</summary>
        Strong,
    }

    /// <summary>
    /// For every (family, GIV level, strand segregation) the artifact classification must match the rule:
    /// FFPE is always an artifact, OxoG is an artifact only at GIV &gt; 1.5, and the GIV score / FS are the
    /// expected values. The grid checks that FFPE ignores GIV while OxoG flips on it, and that FS = 0 only
    /// for the balanced strand table; FilterArtifacts keeps a variant iff it is not flagged (INV-1 subset).
    /// </summary>
    // Opt-in substitution-class screen (the non-default rule these tests lock).
    private static readonly OncologyAnalyzer.ArtifactFilterOptions ArtifactScreen =
        new() { Mode = OncologyAnalyzer.ArtifactDetectionMode.SubstitutionClassScreen };

    private static OncologyAnalyzer.ArtifactCall ClassifyByScreen(OncologyAnalyzer.ArtifactObservation v) =>
        OncologyAnalyzer.ClassifyArtifact(v, ArtifactScreen);

    private static IReadOnlyList<OncologyAnalyzer.ArtifactObservation> FilterByScreen(
        IEnumerable<OncologyAnalyzer.ArtifactObservation> v) => OncologyAnalyzer.FilterArtifacts(v, ArtifactScreen);

    [Test, Combinatorial]
    public void ClassifyArtifact_StrandGivFamilyGrid_MatchesArtifactRule(
        [Values] StrandSegregation strand,
        [Values] GivLevel giv,
        [Values] ArtifactFamily family)
    {
        var obs = BuildArtifactObservation(family, giv, strand);

        double expectedGiv = giv switch { GivLevel.Undamaged => 1.0, GivLevel.Boundary => 1.5, GivLevel.Damaged => 2.0, _ => double.NaN };
        var expectedType = family == ArtifactFamily.FfpeDeamination
            ? OncologyAnalyzer.ArtifactType.FfpeDeamination
            : OncologyAnalyzer.ArtifactType.OxoG;
        bool expectedIsArtifact = family == ArtifactFamily.FfpeDeamination || expectedGiv > 1.5;

        var call = ClassifyByScreen(obs);

        call.Type.Should().Be(expectedType, "substitution maps to its disjoint artifact class (INV-4)");
        call.GivScore.Should().BeApproximately(expectedGiv, 1e-12);
        call.IsArtifact.Should().Be(expectedIsArtifact,
            "FFPE is always an artifact; OxoG only when GIV > 1.5 (strict)");
        call.StrandBiasPhred.Should().BeGreaterThanOrEqualTo(0.0, "[INV-3] FS ≥ 0");
        if (strand == StrandSegregation.Balanced)
            call.StrandBiasPhred.Should().Be(0.0, "[INV-3] a balanced table has Fisher p = 1 → FS = 0");

        var kept = FilterByScreen(new[] { obs });
        kept.Should().BeSubsetOf(new[] { obs }, "[INV-1] FilterArtifacts ⊆ input");
        kept.Should().HaveCount(expectedIsArtifact ? 0 : 1, "a variant is kept iff it is not flagged");
    }

    /// <summary>
    /// Interaction witness (GIV axis flips OxoG, but not FFPE): the same OxoG G>T variant is kept at the
    /// strict 1.5 boundary (GIV = 1.5 is NOT damaged) yet removed at GIV = 2.0, whereas an FFPE C>T variant
    /// is removed at both — proving the GIV axis only matters in combination with the OxoG family.
    /// </summary>
    [Test]
    public void FilterArtifacts_GivAxis_FlipsOxoGButNotFfpe()
    {
        var oxoBoundary = BuildArtifactObservation(ArtifactFamily.OxoG, GivLevel.Boundary, StrandSegregation.Balanced);
        var oxoDamaged = BuildArtifactObservation(ArtifactFamily.OxoG, GivLevel.Damaged, StrandSegregation.Balanced);
        var ffpeBoundary = BuildArtifactObservation(ArtifactFamily.FfpeDeamination, GivLevel.Boundary, StrandSegregation.Balanced);

        FilterByScreen(new[] { oxoBoundary }).Should().ContainSingle("GIV 1.5 is not > 1.5 → OxoG kept");
        FilterByScreen(new[] { oxoDamaged }).Should().BeEmpty("GIV 2.0 > 1.5 → OxoG removed");
        FilterByScreen(new[] { ffpeBoundary }).Should().BeEmpty("FFPE is removed regardless of GIV");
    }

    /// <summary>
    /// Interaction witness (INV-5 monotonicity): the Fisher strand-bias FS is non-decreasing as the strand
    /// table segregates — 0 for a balanced table, larger for moderate skew, largest for complete
    /// segregation. Source: GATK FisherStrand (the Fisher p decreases as alleles segregate by strand).
    /// </summary>
    [Test]
    public void CalculateStrandBias_IncreasingSegregation_FsMonotone()
    {
        double balanced = OncologyAnalyzer.CalculateStrandBias(20, 20, 20, 20);
        double mild = OncologyAnalyzer.CalculateStrandBias(20, 20, 16, 4);
        double strong = OncologyAnalyzer.CalculateStrandBias(30, 0, 0, 30);

        balanced.Should().Be(0.0, "balanced table → p = 1 → FS = 0");
        mild.Should().BeGreaterThan(balanced);
        strong.Should().BeGreaterThan(mild);
    }

    /// <summary>
    /// Witness (non-artifact class): a transition substitution outside the artifact classes (A>G) is never
    /// flagged and is always kept, regardless of strand/GIV evidence. Source: artifact classes are specific
    /// (Do & Dobrovic 2015; Chen et al. 2017).
    /// </summary>
    [Test]
    public void FilterArtifacts_NonArtifactSubstitution_AlwaysKept()
    {
        var realVariant = new OncologyAnalyzer.ArtifactObservation('A', 'G', 30, 0, 0, 30, 200, 100);

        ClassifyByScreen(realVariant).Type.Should().Be(OncologyAnalyzer.ArtifactType.None);
        FilterByScreen(new[] { realVariant }).Should().ContainSingle("A>G is a candidate true variant");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-TMB-001 — Tumor mutational burden (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 92.
    // Spec: tests/TestSpecs/ONCO-TMB-001.md (OncologyAnalyzer.CalculateTMB / ClassifyTMB).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Chalmers et al. (2017) Genome Medicine 9:34 (TMB = somatic coding mutations / Mb;
    // FoundationOne 315-gene panel = 1.1 Mb); Marcus et al. (2021) FDA pembrolizumab approval
    // (TMB-High ⟺ TMB ≥ 10 mut/Mb, inclusive).
    //
    // TMB = somaticCount / targetRegionMb;  ClassifyTMB → High ⟺ TMB ≥ 10. The SomaticCall overload
    // counts ONLY Somatic-status calls (Germline / NotDetected are excluded).
    //
    // Checklist axes panelSize(3) × mutationCount(3) × includeSilent(2) map onto the real knobs:
    //   • panelSize     → targetRegionMb ∈ {1.1 (FoundationOne 315-gene panel), 10, 30 (≈WES)} — the
    //     real denominator.
    //   • mutationCount → number of somatic calls ∈ {3, 11, 150} — the real numerator.
    //   • includeSilent → whether non-counted "silent" calls (Germline + NotDetected) pad the call set.
    //     There is no includeSilent parameter; the business property is that such calls must NOT inflate
    //     TMB — so TMB is INVARIANT to this axis (the silent calls are correctly excluded).
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: TMB and the High/Low call are a JOINT function of numerator and
    // denominator (a small panel with the same count flips Low→High), while the includeSilent axis must
    // leave the result unchanged — a genuine three-way interaction with a built-in invariance.
    // ═══════════════════════════════════════════════════════════════════════

    private const int SilentPadGermline = 7;     // non-somatic calls that must not be counted
    private const int SilentPadNotDetected = 5;

    /// <summary>
    /// For every (panelSize, somatic count, includeSilent) the TMB equals somaticCount / targetRegionMb
    /// and the High/Low classification matches the FDA ≥10 cutoff — and both are invariant to padding the
    /// call set with non-somatic "silent" calls, which must be excluded from the count.
    /// </summary>
    [Test, Combinatorial]
    public void CalculateTMB_PanelCountSilentGrid_CountsOnlySomaticPerMegabase(
        [Values(1.1, 10.0, 30.0)] double targetRegionMb,
        [Values(3, 11, 150)] int somaticCount,
        [Values(false, true)] bool includeSilent)
    {
        var calls = new List<OncologyAnalyzer.SomaticCall>();
        for (int i = 0; i < somaticCount; i++)
            calls.Add(MakeSomaticCall(OncologyAnalyzer.SomaticStatus.Somatic));
        if (includeSilent)
        {
            for (int i = 0; i < SilentPadGermline; i++)
                calls.Add(MakeSomaticCall(OncologyAnalyzer.SomaticStatus.Germline));
            for (int i = 0; i < SilentPadNotDetected; i++)
                calls.Add(MakeSomaticCall(OncologyAnalyzer.SomaticStatus.NotDetected));
        }

        // Independent ground truth (counts only somatic, divides by Mb).
        double expectedTmb = somaticCount / targetRegionMb;
        var expectedStatus = expectedTmb >= 10.0 ? OncologyAnalyzer.TmbStatus.High : OncologyAnalyzer.TmbStatus.Low;

        double tmb = OncologyAnalyzer.CalculateTMB(calls, targetRegionMb);

        tmb.Should().BeApproximately(expectedTmb, 1e-12, "TMB = somatic count / Mb, silent calls excluded");
        OncologyAnalyzer.ClassifyTMB(tmb).Should().Be(expectedStatus, "High ⟺ TMB ≥ 10 mut/Mb (FDA, inclusive)");
    }

    /// <summary>
    /// Interaction witness (panel × count flips the call): 11 somatic mutations are TMB-High on the 1.1 Mb
    /// FoundationOne panel (exactly 10.0 mut/Mb) but TMB-Low across a 30 Mb exome (≈0.37 mut/Mb). The
    /// classification flips purely on the panel-size axis at fixed count — the grid needs the combination.
    /// </summary>
    [Test]
    public void CalculateTMB_PanelSizeAxis_FlipsHighLowAtFixedCount()
    {
        OncologyAnalyzer.ClassifyTMB(OncologyAnalyzer.CalculateTMB(11, 1.1))
            .Should().Be(OncologyAnalyzer.TmbStatus.High, "11 / 1.1 = 10.0 ≥ 10 → High");
        OncologyAnalyzer.ClassifyTMB(OncologyAnalyzer.CalculateTMB(11, 30.0))
            .Should().Be(OncologyAnalyzer.TmbStatus.Low, "11 / 30 ≈ 0.37 < 10 → Low");
    }

    /// <summary>
    /// Interaction witness (includeSilent invariance): adding germline / not-detected calls to a fixed
    /// somatic set leaves TMB unchanged — silent variants do not inflate the burden (Chalmers et al. 2017
    /// count only somatic mutations).
    /// </summary>
    [Test]
    public void CalculateTMB_SilentCalls_DoNotInflateBurden()
    {
        var somaticOnly = Enumerable.Range(0, 11)
            .Select(_ => MakeSomaticCall(OncologyAnalyzer.SomaticStatus.Somatic)).ToList();
        var padded = new List<OncologyAnalyzer.SomaticCall>(somaticOnly);
        padded.AddRange(Enumerable.Range(0, 50).Select(_ => MakeSomaticCall(OncologyAnalyzer.SomaticStatus.Germline)));
        padded.AddRange(Enumerable.Range(0, 50).Select(_ => MakeSomaticCall(OncologyAnalyzer.SomaticStatus.NotDetected)));

        OncologyAnalyzer.CalculateTMB(padded, 1.1)
            .Should().Be(OncologyAnalyzer.CalculateTMB(somaticOnly, 1.1), "only somatic calls count toward TMB");
    }

    /// <summary>
    /// Boundary witness (FDA inclusive cutoff): classification flips only at exactly 10 mut/Mb — 9.9 is
    /// Low, 10.0 is High. Source: Marcus et al. (2021).
    /// </summary>
    [Test]
    public void ClassifyTMB_FdaCutoff_IsInclusiveAtTen()
    {
        OncologyAnalyzer.ClassifyTMB(9.9).Should().Be(OncologyAnalyzer.TmbStatus.Low);
        OncologyAnalyzer.ClassifyTMB(10.0).Should().Be(OncologyAnalyzer.TmbStatus.High);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-MSI-001 — Microsatellite instability detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 93.
    // Spec: tests/TestSpecs/ONCO-MSI-001.md (OncologyAnalyzer.DetectMSI / CalculateMSIScore / ClassifyMSIStatus).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Niu et al. (2014) MSIsensor, Bioinformatics 30(7):1015 (MSI score = unstable sites / valid
    // sites); niu-lab/msisensor2 README (MSI-High ⟺ score ≥ 20%, inclusive); Boland et al. (1998).
    //
    // MSI score = unstableLoci / totalLoci;  ClassifyMSIStatus → MSI-High ⟺ score ≥ 0.20.
    //
    // Checklist axes nLoci(3) × instabilityThreshold(3) map onto the real knobs:
    //   • nLoci → totalLoci (panel size) ∈ {10, 20, 50} valid evaluated loci.
    //   • instabilityThreshold → the UNSTABLE FRACTION relative to the fixed 20% MSIsensor2 cutoff:
    //     {BelowCutoff 0.10, AtCutoff 0.20 (inclusive boundary), AboveCutoff 0.40}. The 20% cutoff is a
    //     fixed constant, so this axis is realised as where the sample's unstable fraction sits w.r.t. it.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the MSI-High call is a function of the FRACTION (it flips MSS↔MSI-High at
    // exactly 0.20) and is INVARIANT to the panel size — the same fraction gives the same status whether
    // measured over 10 or 50 loci. The grid exercises both the flip and the invariance jointly.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Where the sample's unstable fraction sits relative to the fixed 20% MSI-High cutoff.</summary>
    public enum InstabilityLevel
    {
        /// <summary>Unstable fraction 0.10 &lt; 0.20 → MSS.</summary>
        BelowCutoff,

        /// <summary>Unstable fraction exactly 0.20 ≥ 0.20 → MSI-High (inclusive boundary).</summary>
        AtCutoff,

        /// <summary>Unstable fraction 0.40 &gt; 0.20 → MSI-High.</summary>
        AboveCutoff,
    }

    private static double InstabilityFraction(InstabilityLevel level) => level switch
    {
        InstabilityLevel.BelowCutoff => 0.10,
        InstabilityLevel.AtCutoff => 0.20,
        InstabilityLevel.AboveCutoff => 0.40,
        _ => throw new ArgumentOutOfRangeException(nameof(level)),
    };

    /// <summary>
    /// For every (panel size, instability level) the MSI score equals unstable/total and the MSI status
    /// matches the 20% cutoff — and the status depends only on the fraction, not the panel size (the same
    /// fraction yields the same MSI-High/MSS call at 10, 20 or 50 loci).
    /// </summary>
    [Test, Combinatorial]
    public void DetectMSI_LociFractionGrid_MatchesFractionAndCutoff(
        [Values(10, 20, 50)] int totalLoci,
        [Values] InstabilityLevel instability)
    {
        int unstable = (int)Math.Round(InstabilityFraction(instability) * totalLoci);
        var flags = BuildLocusFlags(totalLoci, unstable);

        // Independent ground truth.
        double expectedScore = (double)unstable / totalLoci;
        var expectedStatus = expectedScore >= 0.20 ? OncologyAnalyzer.MsiStatus.MSI_High : OncologyAnalyzer.MsiStatus.MSS;

        var result = OncologyAnalyzer.DetectMSI(flags);

        result.UnstableLoci.Should().Be(unstable);
        result.TotalLoci.Should().Be(totalLoci);
        result.Score.Should().BeApproximately(expectedScore, 1e-12, "MSI score = unstable / valid loci");
        result.Status.Should().Be(expectedStatus, "MSI-High ⟺ score ≥ 0.20 (MSIsensor2, inclusive)");
        OncologyAnalyzer.CalculateMSIScore(unstable, totalLoci).Should().Be(result.Score, "[INV-5] DetectMSI composes CalculateMSIScore");
    }

    /// <summary>
    /// Interaction witness (instability axis, inclusive boundary): the MSI call flips MSS→MSI-High exactly
    /// at the 20% cutoff — 4/25 = 16% is MSS, 5/25 = 20% is MSI-High. Source: niu-lab/msisensor2 (≥20%).
    /// </summary>
    [Test]
    public void ClassifyMSIStatus_TwentyPercentCutoff_IsInclusive()
    {
        OncologyAnalyzer.ClassifyMSIStatus(OncologyAnalyzer.CalculateMSIScore(4, 25))
            .Should().Be(OncologyAnalyzer.MsiStatus.MSS, "16% < 20% → MSS");
        OncologyAnalyzer.ClassifyMSIStatus(OncologyAnalyzer.CalculateMSIScore(5, 25))
            .Should().Be(OncologyAnalyzer.MsiStatus.MSI_High, "20% ≥ 20% → MSI-High");
    }

    /// <summary>
    /// Interaction witness (panel-size invariance): the same 20% unstable fraction gives an identical
    /// MSI-High call and identical score whether measured over 10 loci (2/10) or 50 loci (10/50) — the
    /// status depends on the fraction, not the absolute locus count.
    /// </summary>
    [Test]
    public void DetectMSI_SameFractionDifferentPanelSize_SameStatus()
    {
        var small = OncologyAnalyzer.DetectMSI(BuildLocusFlags(10, 2));
        var large = OncologyAnalyzer.DetectMSI(BuildLocusFlags(50, 10));

        small.Score.Should().Be(large.Score, "2/10 = 10/50 = 0.20");
        small.Status.Should().Be(large.Status).And.Be(OncologyAnalyzer.MsiStatus.MSI_High);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-HRD-001 — Homologous-recombination-deficiency genomic-scar score (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 94.
    // Spec: tests/TestSpecs/ONCO-HRD-001.md (OncologyAnalyzer.CalculateHRDScore / ClassifyHRDStatus / DetectHRD).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Telli et al. (2016) Clin Cancer Res 22:3764 (HRD = unweighted sum LOH+TAI+LST; HRD-High ⟺
    // score ≥ 42, inclusive); Birkbak et al. (2012) (TAI); Popova et al. (2012) (LST); Stewart et al. (2022).
    //
    // HRD score = LOH + TAI + LST;  ClassifyHRDStatus → HrdHigh ⟺ score ≥ 42.
    //
    // Checklist axes LOH(3) × TAI(3) × LST(3) map DIRECTLY onto the three real integer component inputs
    // (no deviation): LOH ∈ {5,14,25}, TAI ∈ {4,14,20}, LST ∈ {3,14,18}. Grid = 3³ = 27 = the checklist's
    // "Full Combos" for this row.
    //
    // The combinatorial point: HrdHigh depends on the SUM of all three scars — no single component decides
    // it. Each cell checks the unweighted sum and the inclusive 42 cutoff; the end-to-end DetectHRD result
    // preserves the components and composes the sum and classification.
    // ═══════════════════════════════════════════════════════════════════════

    private const int HrdHighCutoff = 42;

    /// <summary>
    /// For every (LOH, TAI, LST) the HRD score equals the unweighted sum and the status matches the
    /// inclusive 42 cutoff; DetectHRD preserves the components and composes the same score/status.
    /// </summary>
    [Test, Combinatorial]
    public void CalculateHRDScore_LohTaiLstGrid_UnweightedSumAndCutoff(
        [Values(5, 14, 25)] int loh,
        [Values(4, 14, 20)] int tai,
        [Values(3, 14, 18)] int lst)
    {
        int expectedScore = loh + tai + lst;
        var expectedStatus = expectedScore >= HrdHighCutoff ? OncologyAnalyzer.HrdStatus.HrdHigh : OncologyAnalyzer.HrdStatus.HrdNegative;

        OncologyAnalyzer.CalculateHRDScore(loh, tai, lst).Should().Be(expectedScore, "[INV-1] HRD = LOH + TAI + LST (unweighted)");
        OncologyAnalyzer.ClassifyHRDStatus(expectedScore).Should().Be(expectedStatus, "[INV-3] HrdHigh ⟺ score ≥ 42");

        var result = OncologyAnalyzer.DetectHRD(new OncologyAnalyzer.HrdComponents(loh, tai, lst));
        result.Score.Should().Be(expectedScore);
        result.Status.Should().Be(expectedStatus);
        result.Components.Should().Be(new OncologyAnalyzer.HrdComponents(loh, tai, lst), "[INV-4] DetectHRD preserves components");
    }

    /// <summary>
    /// Interaction witness: starting from a sub-threshold sum of 41, bumping ANY single scar component by
    /// one to reach 42 flips HRD-negative → HRD-high — no component is privileged; the call is on the sum.
    /// Source: Telli et al. (2016) unweighted sum, inclusive ≥42 cutoff.
    /// </summary>
    [Test]
    public void DetectHRD_AnyComponentCrossingFortyTwo_FlipsToHrdHigh()
    {
        OncologyAnalyzer.DetectHRD(new OncologyAnalyzer.HrdComponents(13, 14, 14)).Status
            .Should().Be(OncologyAnalyzer.HrdStatus.HrdNegative, "13+14+14 = 41 < 42");
        OncologyAnalyzer.DetectHRD(new OncologyAnalyzer.HrdComponents(14, 14, 14)).Status
            .Should().Be(OncologyAnalyzer.HrdStatus.HrdHigh, "LOH axis: 14+14+14 = 42");
        OncologyAnalyzer.DetectHRD(new OncologyAnalyzer.HrdComponents(13, 15, 14)).Status
            .Should().Be(OncologyAnalyzer.HrdStatus.HrdHigh, "TAI axis: 13+15+14 = 42");
        OncologyAnalyzer.DetectHRD(new OncologyAnalyzer.HrdComponents(13, 14, 15)).Status
            .Should().Be(OncologyAnalyzer.HrdStatus.HrdHigh, "LST axis: 13+14+15 = 42");
    }

    /// <summary>
    /// Interaction witness (INV-2 commutativity): the unweighted sum is order-independent — every
    /// permutation of (20, 15, 12) gives 47. Source: Telli et al. (2016) "unweighted sum".
    /// </summary>
    [Test]
    public void CalculateHRDScore_ComponentOrderPermuted_SameSum()
    {
        OncologyAnalyzer.CalculateHRDScore(20, 15, 12).Should().Be(47);
        OncologyAnalyzer.CalculateHRDScore(12, 20, 15).Should().Be(47);
        OncologyAnalyzer.CalculateHRDScore(15, 12, 20).Should().Be(47);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-SIG-002 — Mutational signature fitting / refitting (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 97.
    // Spec: tests/TestSpecs/ONCO-SIG-002.md (OncologyAnalyzer.FitSignatures / CosineSimilarity / ReconstructCatalog).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Blokzijl et al. (2018) MutationalPatterns (NNLS refit min‖Sx−d‖², x≥0; cosine quality);
    // Rosenthal et al. (2016) deconstructSigs (R = S·W, normalised weights); Lawson & Hanson (1974) NNLS.
    //
    // FitSignatures solves x = argmin‖S·x − d‖² s.t. x ≥ 0, then reports normalised exposures, the
    // reconstruction S·x, and cos(d, S·x).
    //
    // Checklist axes nSignatures(3) × nMutations(3) × solver(2). There is a single NNLS solver
    // (Lawson-Hanson); per the campaign convention we map the axes onto the real knobs and document it:
    //   • nSignatures → number of reference signatures k ∈ {1,2,3} (here built with DISJOINT channel
    //     support, so the NNLS reduces to an exact orthogonal projection with closed-form exposures).
    //   • nMutations  → the per-signature intensity v ∈ {50,500,2500} (∝ total mutation count).
    //   • solver      → the fit REGIME the single solver lands in: {ExactFit — catalog is an exact non-
    //     negative mix → reconstruction cosine = 1; ResidualBearing — catalog carries an unmodeled
    //     orthogonal residual block → exposures unchanged but cosine = √(k/(k+1)) < 1}. The active-set
    //     clamp branch (negative unconstrained coefficient) is covered by a dedicated witness below.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the NNLS projection recovers the true per-signature exposures (each = v,
    // INV-4/INV-7) regardless of intensity or an orthogonal residual, while the reconstruction cosine is a
    // JOINT function of k and the fit regime (1 for an exact mix, √(k/(k+1)) when a residual is present).
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Which fit regime the single NNLS solver lands in for the constructed catalog.</summary>
    public enum FitRegime
    {
        /// <summary>Catalog is an exact non-negative mix of the signatures → reconstruction cosine = 1.</summary>
        ExactFit,

        /// <summary>Catalog carries an unmodeled orthogonal residual block → cosine = √(k/(k+1)) &lt; 1.</summary>
        ResidualBearing,
    }

    /// <summary>
    /// For every (k signatures, intensity v, fit regime) the NNLS projection recovers exposure v for each
    /// disjoint-support signature (all ≥ 0, normalised to 1/k summing to 1), and the reconstruction cosine
    /// is 1 for an exact mix or √(k/(k+1)) when an unmodeled orthogonal residual is present — the exposures
    /// being unchanged by the residual (the projection ignores the unmodeled block).
    /// </summary>
    [Test, Combinatorial]
    public void FitSignatures_SignaturesIntensityRegimeGrid_ProjectsAndScoresReconstruction(
        [Values(1, 2, 3)] int nSignatures,
        [Values(50.0, 500.0, 2500.0)] double intensity,
        [Values] FitRegime regime)
    {
        var (catalog, signatures) = BuildOrthogonalFit(nSignatures, intensity, regime == FitRegime.ResidualBearing);

        double expectedCosine = regime == FitRegime.ExactFit ? 1.0 : Math.Sqrt((double)nSignatures / (nSignatures + 1));

        var result = OncologyAnalyzer.FitSignatures(catalog, signatures);

        result.Exposures.Should().HaveCount(nSignatures);
        result.Exposures.Should().OnlyContain(e => e >= 0.0, "[INV-4] NNLS exposures are non-negative");
        result.Exposures.Should().OnlyContain(e => Math.Abs(e - intensity) < 1e-9,
            "[INV-7] orthogonal projection recovers exposure v for each signature, residual ignored");
        result.NormalizedExposures.Sum().Should().BeApproximately(1.0, 1e-9, "[INV-6] proportions sum to 1");
        result.NormalizedExposures.Should().OnlyContain(p => Math.Abs(p - 1.0 / nSignatures) < 1e-9, "equal exposures → equal proportions");
        result.ReconstructionCosineSimilarity.Should().BeApproximately(expectedCosine, 1e-9,
            "reconstruction cosine is 1 for an exact mix, √(k/(k+1)) with an unmodeled residual");
    }

    /// <summary>
    /// Interaction witness (regime axis flips reconstruction quality, not exposures): for fixed k=2 and
    /// intensity, the exact-mix catalog reconstructs perfectly (cosine 1) while the residual-bearing
    /// catalog scores √(2/3) ≈ 0.8165 — yet both recover the same exposures. The cosine flips purely on the
    /// regime axis; the projection is invariant to the unmodeled residual.
    /// </summary>
    [Test]
    public void FitSignatures_RegimeAxis_FlipsCosineNotExposures()
    {
        var (exactCatalog, sigs) = BuildOrthogonalFit(2, 500.0, residual: false);
        var (residualCatalog, _) = BuildOrthogonalFit(2, 500.0, residual: true);

        var exact = OncologyAnalyzer.FitSignatures(exactCatalog, sigs);
        var residual = OncologyAnalyzer.FitSignatures(residualCatalog, sigs);

        exact.ReconstructionCosineSimilarity.Should().BeApproximately(1.0, 1e-9);
        residual.ReconstructionCosineSimilarity.Should().BeApproximately(Math.Sqrt(2.0 / 3.0), 1e-9);
        residual.Exposures.Should().BeEquivalentTo(exact.Exposures, "the unmodeled residual does not change the projection");
    }

    /// <summary>
    /// Witness for the active-set clamp branch (solver constraint binds): S columns [1,0] and [1,1] with
    /// d = [0,1] have a negative unconstrained coefficient for the first signature, so NNLS clamps it to 0
    /// and refits the second to 0.5 → exposures [0, 0.5]. Source: Lawson & Hanson (1974) active-set NNLS;
    /// spec M6.
    /// </summary>
    [Test]
    public void FitSignatures_NegativeUnconstrainedCoefficient_ClampsToZero()
    {
        var signatures = new IReadOnlyList<double>[]
        {
            new double[] { 1.0, 0.0 }, // signature 0
            new double[] { 1.0, 1.0 }, // signature 1
        };
        var catalog = new double[] { 0.0, 1.0 };

        var result = OncologyAnalyzer.FitSignatures(catalog, signatures);

        result.Exposures[0].Should().BeApproximately(0.0, 1e-9, "negative LS coefficient clamps to 0 (NNLS x ≥ 0)");
        result.Exposures[1].Should().BeApproximately(0.5, 1e-9, "second signature refits to 0.5");
    }

    /// <summary>
    /// Witness (cosine formula, spec M1-M4): identical vectors → 1, orthogonal → 0, and positive scaling is
    /// invariant. Source: Blokzijl et al. (2018) cosine similarity.
    /// </summary>
    [Test]
    public void CosineSimilarity_IdentityOrthogonalScale_MatchFormula()
    {
        OncologyAnalyzer.CosineSimilarity(new double[] { 1, 2, 3 }, new double[] { 1, 2, 3 }).Should().BeApproximately(1.0, 1e-12);
        OncologyAnalyzer.CosineSimilarity(new double[] { 1, 0 }, new double[] { 0, 1 }).Should().BeApproximately(0.0, 1e-12);
        OncologyAnalyzer.CosineSimilarity(new double[] { 3, 4 }, new double[] { 6, 8 }).Should().BeApproximately(1.0, 1e-12);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-SIG-003 — Bootstrap confidence intervals on signature exposures (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 98.
    // Spec: tests/TestSpecs/ONCO-SIG-003.md (OncologyAnalyzer.BootstrapExposures).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Senkin (2021) MSA (multinomial resample of the count catalog + NNLS refit + [2.5%,97.5%]
    // percentile CI); Huang et al. (2018); Efron (1979) percentile method; Hyndman & Fan (1996) type-7.
    //
    // BootstrapExposures resamples the catalog as a multinomial draw of N = Σcatalog, refits each draw by
    // NNLS, and reports a per-signature percentile CI; the point estimate is the NNLS fit of the observed
    // catalog. All three checklist axes are REAL parameters: nBootstrap → replicates, seed → seed,
    // nMutations → catalog total N.
    //
    // The grid uses a DEGENERATE catalog with a single non-zero channel: the multinomial draw is then
    // deterministic (every resample reproduces the observed catalog), so the bootstrap distribution
    // collapses to the point estimate exactly — INDEPENDENT of replicates and seed (Senkin 2021 corner
    // case). This makes every cell exactly verifiable: the active signature's interval is [N,N,N,N], the
    // absent signature's is [0,0,0,0].
    //   • nBootstrap → replicates ∈ {1, 10, 100}  • seed → ∈ {7, 42}  • nMutations → N ∈ {0, 100, 1000}.
    // Grid = 3 × 2 × 3 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: under the degenerate resample the CI collapses to the point estimate for
    // ALL (replicates, seed) — an invariance across two axes — while the nMutations axis scales the point
    // estimate (N). Seed-sensitivity on a NON-degenerate catalog (where the axis is genuinely live) and the
    // confidence-width / determinism properties are covered by witnesses.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// With a single-non-zero-channel catalog the multinomial resample is deterministic, so for every
    /// (replicates, seed, N) the bootstrap CI collapses exactly to the point estimate: the active signature
    /// reports [N,N,N,N] and the absent signature [0,0,0,0]. Replicates and seed are provably inert here;
    /// N scales the point estimate.
    /// </summary>
    [Test, Combinatorial]
    public void BootstrapExposures_ReplicatesSeedMutationsGrid_DegenerateResampleCollapsesToPointEstimate(
        [Values(1, 10, 100)] int replicates,
        [Values(7, 42)] int seed,
        [Values(0, 100, 1000)] int totalMutations)
    {
        var catalog = new[] { totalMutations, 0 }; // all mass on channel 0 → deterministic resample
        var signatures = new IReadOnlyList<double>[]
        {
            new double[] { 1.0, 0.0 }, // active signature (channel 0)
            new double[] { 0.0, 1.0 }, // absent signature (channel 1)
        };

        var intervals = OncologyAnalyzer.BootstrapExposures(catalog, signatures, replicates, 0.95, seed);

        intervals.Should().HaveCount(2, "[INV-5] one interval per signature, in order");

        var active = intervals[0];
        active.PointEstimate.Should().BeApproximately(totalMutations, 1e-9, "[INV-5] point estimate = NNLS exposure of observed catalog = N");
        active.Mean.Should().BeApproximately(totalMutations, 1e-9, "degenerate resample → every replicate = N");
        active.Lower.Should().BeApproximately(totalMutations, 1e-9);
        active.Upper.Should().BeApproximately(totalMutations, 1e-9);

        var absent = intervals[1];
        absent.PointEstimate.Should().Be(0.0);
        absent.Mean.Should().Be(0.0);
        absent.Lower.Should().Be(0.0);
        absent.Upper.Should().Be(0.0);

        foreach (var ci in intervals)
        {
            ci.Lower.Should().BeGreaterThanOrEqualTo(0.0, "[INV-1] bounds ≥ 0");
            ci.Lower.Should().BeLessThanOrEqualTo(ci.Upper, "[INV-2] lower ≤ upper");
            ci.Mean.Should().BeInRange(ci.Lower, ci.Upper, "[INV-3] lower ≤ mean ≤ upper");
        }
    }

    /// <summary>
    /// Interaction witness (determinism, INV-4): the same (catalog, signatures, replicates, confidence,
    /// seed) yields an element-wise identical result on a NON-degenerate catalog where the resample is
    /// genuinely random. Source: fixed RNG seed (Senkin 2021).
    /// </summary>
    [Test]
    public void BootstrapExposures_SameSeed_IsDeterministic()
    {
        var catalog = new[] { 13, 7 };
        var signatures = new IReadOnlyList<double>[] { new double[] { 1.0, 0.0 }, new double[] { 0.0, 1.0 } };

        var first = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 200, 0.95, seed: 42);
        var second = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 200, 0.95, seed: 42);

        second.Should().BeEquivalentTo(first, "identical inputs + seed → identical bootstrap result");
    }

    /// <summary>
    /// Interaction witness (seed axis is live on a non-degenerate catalog): two different seeds produce
    /// different bootstrap distributions — the seed genuinely matters when the multinomial draw is not
    /// degenerate (unlike the collapsed grid cells where it is provably inert).
    /// </summary>
    [Test]
    public void BootstrapExposures_DifferentSeeds_ProduceDifferentDistributions()
    {
        var catalog = new[] { 13, 7 };
        var signatures = new IReadOnlyList<double>[] { new double[] { 1.0, 0.0 }, new double[] { 0.0, 1.0 } };

        var seedA = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 200, 0.95, seed: 42);
        var seedB = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 200, 0.95, seed: 7);

        seedB.Should().NotBeEquivalentTo(seedA, "different seeds explore different resamples");
    }

    /// <summary>
    /// Interaction witness (confidence-width monotonicity, S1): a wider confidence level gives a
    /// wider-or-equal percentile interval — upper grows (or holds) and lower shrinks (or holds). Source:
    /// Efron (1979) percentile method.
    /// </summary>
    [Test]
    public void BootstrapExposures_WiderConfidence_GivesWiderInterval()
    {
        var catalog = new[] { 13, 7 };
        var signatures = new IReadOnlyList<double>[] { new double[] { 1.0, 0.0 }, new double[] { 0.0, 1.0 } };

        var narrow = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 500, 0.50, seed: 42)[0];
        var wide = OncologyAnalyzer.BootstrapExposures(catalog, signatures, 500, 0.99, seed: 42)[0];

        wide.Upper.Should().BeGreaterThanOrEqualTo(narrow.Upper, "wider confidence → upper bound does not decrease");
        wide.Lower.Should().BeLessThanOrEqualTo(narrow.Lower, "wider confidence → lower bound does not increase");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-FUSION-001 — Gene-fusion detection from supporting reads (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 100.
    // Spec: tests/TestSpecs/ONCO-FUSION-001.md (OncologyAnalyzer.DetectFusions / IsInFrame / ComputeTotalSupport).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Haas et al. (2019); STAR-Fusion (min_junction_reads=1, min_sum_frags=2,
    // min_spanning_frags_only=5); Uhrig et al. (2021) Arriba (split_reads1/2 + discordant_mates).
    //
    // A candidate (distinct genes) is reported iff: junction (split) reads ≥ 1 AND total support ≥ 2; OR,
    // when there are no junction reads, discordant mates ≥ min_spanning_frags_only. Total support =
    // split5p + split3p + discordant.
    //
    // Checklist axes splitReads(3) × spanningReads(3) × minMapQ(2) map onto the real knobs:
    //   • splitReads   → junction (split) read count ∈ {0, 1, 3}.
    //   • spanningReads → discordant (spanning) mate count ∈ {0, 4, 5}.
    //   • minMapQ      → there is no read-level mapping-quality parameter; the analogous binary stringency
    //     knob is the threshold set: {Default (min_spanning_frags_only=5) vs Relaxed (=3)}. Relaxing it
    //     moves the spanning-only floor, so a 4-discordant spanning-only candidate flips reject→detect.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: detection is a JOINT function of junction count, spanning count and the
    // stringency — the spanning-only rule applies only when junction = 0, total-support gates the junction
    // path, and the stringency axis moves the spanning floor. Each cell checks the rule and total-support
    // (INV-2) re-derived from the counts.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Detection stringency (the minMapQ-proxy threshold axis).</summary>
    public enum FusionStringency
    {
        /// <summary>STAR-Fusion defaults (min_spanning_frags_only = 5).</summary>
        Default,

        /// <summary>Relaxed spanning floor (min_spanning_frags_only = 3).</summary>
        Relaxed,
    }

    /// <summary>
    /// For every (junction reads, discordant mates, stringency) the detection decision and the reported
    /// total support match the STAR-Fusion min-support rule re-derived from the counts.
    /// </summary>
    [Test, Combinatorial]
    public void DetectFusions_SplitSpanningStringencyGrid_MatchesMinSupportRule(
        [Values(0, 1, 3)] int splitReads,
        [Values(0, 4, 5)] int discordantMates,
        [Values] FusionStringency stringency)
    {
        // LargeAnchorSupport: true so that the require_LDAS rule (S = 0 without LDAS) does not mask the min-support rule under test.
        var candidate = new OncologyAnalyzer.FusionCandidate("EML4", "ALK", splitReads, 0, discordantMates, LargeAnchorSupport: true);
        // min_junction_reads=0 so that the spanning-only floor is reachable (default min_junction_reads=1 drops J=0).
        var thresholds = new OncologyAnalyzer.FusionDetectionThresholds(
            MinJunctionReads: 0, MinSpanningFragsOnly: stringency == FusionStringency.Relaxed ? 3 : 5);

        // Independent ground truth.
        int spanningOnlyFloor = stringency == FusionStringency.Relaxed ? 3 : 5;
        int junction = splitReads;
        int totalSupport = splitReads + discordantMates;
        // STAR-Fusion.filter: J+S >= 2 AND (J >= 1 OR S >= min_spanning_frags_only).
        bool expectedDetected = totalSupport >= 2 && (junction >= 1 || discordantMates >= spanningOnlyFloor);

        var calls = OncologyAnalyzer.DetectFusions(new[] { candidate }, thresholds);

        calls.Should().HaveCount(expectedDetected ? 1 : 0,
            "detection = junction-path (total ≥ 2) when junction ≥ 1, else spanning-only (discordant ≥ floor)");
        if (expectedDetected)
        {
            var call = calls[0];
            call.JunctionReads.Should().Be(junction);
            call.DiscordantMates.Should().Be(discordantMates);
            call.TotalSupport.Should().Be(totalSupport, "[INV-2] total = split5p + split3p + discordant");
        }
    }

    /// <summary>
    /// Interaction witness (stringency × spanning, junction=0): a spanning-only candidate with 4 discordant
    /// mates is rejected under the STAR-Fusion default floor (5) but detected once the floor is relaxed to
    /// 3 — the call flips purely on the stringency axis. Source: STAR-Fusion min_spanning_frags_only.
    /// </summary>
    [Test]
    public void DetectFusions_StringencyAxis_FlipsSpanningOnlyCandidate()
    {
        var candidate = new OncologyAnalyzer.FusionCandidate("CD74", "ROS1", 0, 0, 4);

        OncologyAnalyzer.DetectFusions(new[] { candidate }, new OncologyAnalyzer.FusionDetectionThresholds(MinJunctionReads: 0))
            .Should().BeEmpty("4 < default spanning floor 5");
        OncologyAnalyzer.DetectFusions(new[] { candidate }, new OncologyAnalyzer.FusionDetectionThresholds(MinJunctionReads: 0, MinSpanningFragsOnly: 3))
            .Should().ContainSingle("4 ≥ relaxed spanning floor 3");
    }

    /// <summary>
    /// Interaction witness (INV-1 same-gene, INV-4 ordering): a gene is never fused with itself regardless
    /// of support, and reported fusions are ordered by descending total support. Source: Registry invariant;
    /// STAR-Fusion scoring by abundance.
    /// </summary>
    [Test]
    public void DetectFusions_RejectsSameGeneAndOrdersBySupport()
    {
        var candidates = new[]
        {
            new OncologyAnalyzer.FusionCandidate("ALK", "ALK", 20, 20, 20),   // same gene → rejected
            new OncologyAnalyzer.FusionCandidate("EML4", "ALK", 3, 2, 4),     // total 9
            new OncologyAnalyzer.FusionCandidate("TMPRSS2", "ERG", 1, 0, 1),  // total 2
        };

        var calls = OncologyAnalyzer.DetectFusions(candidates);

        calls.Should().HaveCount(2, "[INV-1] the ALK-ALK self-fusion is excluded");
        calls.Select(c => c.Score).Should().BeInDescendingOrder("[INV-4] ordered by descending STAR-Fusion score J*4+S");
        calls[0].TotalSupport.Should().Be(9);
    }

    /// <summary>
    /// Witness (INV-5 reading frame): a junction is in-frame iff (fivePrimeCodingBases − threePrimeStartPhase)
    /// mod 3 == 0. Source: Genomics England exon-phase rule + reading-frame modulo-3.
    /// </summary>
    [Test]
    public void IsInFrame_CodonPhaseRule_MatchesModuloThree()
    {
        OncologyAnalyzer.IsInFrame(300, 0).Should().BeTrue("300 mod 3 = 0");
        OncologyAnalyzer.IsInFrame(301, 0).Should().BeFalse("301 mod 3 = 1");
        OncologyAnalyzer.IsInFrame(301, 1).Should().BeTrue("(301 − 1) mod 3 = 0");
        OncologyAnalyzer.IsInFrame(302, 0).Should().BeFalse("302 mod 3 = 2");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CNA-001 — Copy-number alteration classification (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 103.
    // Spec: tests/TestSpecs/ONCO-CNA-001.md (OncologyAnalyzer.ClassifyCopyNumber / CallCopyNumber / Log2RatioToCopyNumber).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: CNVkit absolute_threshold (hard-threshold integer CN; default cutoffs −1.1,−0.25,0.2,0.7;
    // inclusive log2 ≤ thresh; amp = ceil(ploidy·2^log2)); Mermel et al. (2011) GISTIC2 amplitude semantics.
    //
    // ClassifyCopyNumber: integer CN = index of the first cutoff log2 ≤, else ceil(ploidy·2^log2); state
    // 0→DeepDeletion,1→Loss,2→Neutral,3→Gain,≥4→Amplification; absolute CN = ploidy·2^log2.
    //
    // Checklist axes log2Range(3) × binSize(3) × ploidy(2) map onto the real knobs:
    //   • log2Range → the log2 copy ratio ∈ {−0.3, 0.25, 1.0}, chosen NEAR cutoff boundaries so the bin
    //     partition matters.
    //   • binSize   → the cutoff set that defines the CN bins {Default (−1.1,−0.25,0.2,0.7), Germline
    //     (−1.1,−0.4,0.3,0.7), Narrow (−0.5,−0.1,0.1,0.5)} — the real thresholds parameter.
    //   • ploidy    → reference ploidy ∈ {2, 4} (the real parameter); scales the absolute CN and the
    //     amplification integer CN.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the state is a JOINT function of log2 and the bin cutoffs (the same −0.3 is
    // Loss under default/narrow but Neutral under germline cutoffs; 0.25 is Gain vs Neutral), while ploidy
    // scales the absolute CN and the amplification integer CN (CN 4 at ploidy 2 vs 8 at ploidy 4). Each
    // cell is checked against the CNVkit rule re-derived independently from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>The cutoff set defining the copy-number bins (the binSize-proxy axis).</summary>
    public enum CnThresholdSet
    {
        /// <summary>CNVkit tumor defaults (−1.1, −0.25, 0.2, 0.7).</summary>
        Default,

        /// <summary>Germline-tuned cutoffs (−1.1, −0.4, 0.3, 0.7).</summary>
        Germline,

        /// <summary>Narrow neutral band (−0.5, −0.1, 0.1, 0.5).</summary>
        Narrow,
    }

    private static double[] CnCutoffs(CnThresholdSet set) => set switch
    {
        CnThresholdSet.Default => new[] { -1.1, -0.25, 0.2, 0.7 },
        CnThresholdSet.Germline => new[] { -1.1, -0.4, 0.3, 0.7 },
        CnThresholdSet.Narrow => new[] { -0.5, -0.1, 0.1, 0.5 },
        _ => throw new ArgumentOutOfRangeException(nameof(set)),
    };

    /// <summary>
    /// For every (log2, cutoff set, ploidy) the integer CN, CNA state and absolute copy number match the
    /// CNVkit hard-threshold rule re-derived independently from the inputs.
    /// </summary>
    [Test, Combinatorial]
    public void ClassifyCopyNumber_Log2BinPloidyGrid_MatchesCnvkitThresholdRule(
        [Values(-0.3, 0.25, 1.0)] double log2Ratio,
        [Values] CnThresholdSet thresholdSet,
        [Values(2.0, 4.0)] double ploidy)
    {
        double[] cutoffs = CnCutoffs(thresholdSet);

        // Independent ground truth (CNVkit absolute_threshold).
        int expectedCn = ExpectedIntegerCopyNumber(log2Ratio, cutoffs, ploidy);
        var expectedState = ExpectedCopyNumberState(expectedCn);
        double expectedAbsolute = ploidy * Math.Pow(2.0, log2Ratio);

        var call = OncologyAnalyzer.ClassifyCopyNumber(log2Ratio, cutoffs, ploidy);

        call.IntegerCopyNumber.Should().Be(expectedCn, "CN = first cutoff index log2 ≤, else ceil(ploidy·2^log2)");
        call.State.Should().Be(expectedState, "[INV-4] state ↔ integer CN mapping");
        call.AbsoluteCopyNumber.Should().BeApproximately(expectedAbsolute, 1e-9, "absolute CN = ploidy·2^log2");
        call.Log2Ratio.Should().Be(log2Ratio);
    }

    /// <summary>
    /// Interaction witness (binSize axis flips state): the same log2 = 0.25 is a Gain under the default
    /// cutoffs (&gt; 0.2) but Neutral under the germline cutoffs (≤ 0.3) — the state flips purely on the
    /// cutoff-set axis. Source: CNVkit threshold bins.
    /// </summary>
    [Test]
    public void ClassifyCopyNumber_ThresholdSetAxis_FlipsGainVsNeutral()
    {
        OncologyAnalyzer.ClassifyCopyNumber(0.25, CnCutoffs(CnThresholdSet.Default)).State
            .Should().Be(OncologyAnalyzer.CopyNumberState.Gain, "0.25 > 0.2 default gain cutoff");
        OncologyAnalyzer.ClassifyCopyNumber(0.25, CnCutoffs(CnThresholdSet.Germline)).State
            .Should().Be(OncologyAnalyzer.CopyNumberState.Neutral, "0.25 ≤ 0.3 germline neutral cutoff");
    }

    /// <summary>
    /// Interaction witness (ploidy axis scales amplification CN): an amplified log2 = 1.0 is CN 4 at diploid
    /// reference but CN 8 at tetraploid — the amplification integer CN = ceil(ploidy·2^log2) tracks ploidy,
    /// while both remain the Amplification state. Source: CNVkit amp ceil.
    /// </summary>
    [Test]
    public void ClassifyCopyNumber_PloidyAxis_ScalesAmplificationCopyNumber()
    {
        var diploid = OncologyAnalyzer.ClassifyCopyNumber(1.0, ploidy: 2.0);
        var tetraploid = OncologyAnalyzer.ClassifyCopyNumber(1.0, ploidy: 4.0);

        diploid.IntegerCopyNumber.Should().Be(4, "ceil(2·2) = 4");
        tetraploid.IntegerCopyNumber.Should().Be(8, "ceil(4·2) = 8");
        diploid.State.Should().Be(OncologyAnalyzer.CopyNumberState.Amplification);
        tetraploid.State.Should().Be(OncologyAnalyzer.CopyNumberState.Amplification);
    }

    /// <summary>
    /// Witness (inclusive boundaries, spec M7-M10): a log2 exactly on a default cutoff takes the LOWER CN
    /// state of that bin (log2 ≤ thresh). Source: CNVkit binning loop.
    /// </summary>
    [Test]
    public void ClassifyCopyNumber_ExactCutoffs_AreInclusiveLowerState()
    {
        OncologyAnalyzer.ClassifyCopyNumber(-1.1).State.Should().Be(OncologyAnalyzer.CopyNumberState.DeepDeletion);
        OncologyAnalyzer.ClassifyCopyNumber(-0.25).State.Should().Be(OncologyAnalyzer.CopyNumberState.Loss);
        OncologyAnalyzer.ClassifyCopyNumber(0.2).State.Should().Be(OncologyAnalyzer.CopyNumberState.Neutral);
        OncologyAnalyzer.ClassifyCopyNumber(0.7).State.Should().Be(OncologyAnalyzer.CopyNumberState.Gain);
    }

    private static int ExpectedIntegerCopyNumber(double log2Ratio, double[] cutoffs, double ploidy)
    {
        if (double.IsNaN(log2Ratio))
            return (int)Math.Round(ploidy, MidpointRounding.AwayFromZero);
        for (int cn = 0; cn < cutoffs.Length; cn++)
        {
            if (log2Ratio <= cutoffs[cn])
                return cn;
        }
        return (int)Math.Ceiling(ploidy * Math.Pow(2.0, log2Ratio));
    }

    private static OncologyAnalyzer.CopyNumberState ExpectedCopyNumberState(int cn) => cn switch
    {
        0 => OncologyAnalyzer.CopyNumberState.DeepDeletion,
        1 => OncologyAnalyzer.CopyNumberState.Loss,
        2 => OncologyAnalyzer.CopyNumberState.Neutral,
        3 => OncologyAnalyzer.CopyNumberState.Gain,
        _ => OncologyAnalyzer.CopyNumberState.Amplification,
    };

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CNA-002 — Focal amplification detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 104.
    // Spec: tests/TestSpecs/ONCO-CNA-002.md (OncologyAnalyzer.DetectFocalAmplifications / IsFocalAmplification).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Mermel et al. (2011) GISTIC2 (focal = length < broad_len_cutoff·arm, default 0.98); GISTIC2
    // t_amp = 0.1 (amplified ⟺ log2 > 0.1).
    //
    // A segment is a focal amplification iff amplified (log2 > 0.1) AND focal (length/arm < 0.98).
    //
    // Checklist axes cnThreshold(3) × segLen(3) map onto the real knobs:
    //   • cnThreshold → segment log2 amplitude ∈ {0.05 (≤ t_amp, not amplified), 0.5 (amplified), 1.5
    //     (high amplitude)}.
    //   • segLen      → segment length as a fraction of the chromosome arm ∈ {0.1 (focal), 0.9 (focal),
    //     0.99 (broad ≥ 0.98 — arm-level, NOT focal)}.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: a segment is reported only when BOTH predicates pass — amplitude AND
    // focality are jointly required; a high-amplitude whole-arm event is arm-level, not focal (Mermel 2011
    // corner case). Each cell is checked against the GISTIC2 predicate re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    private const long CnaArmLength = 100_000;

    /// <summary>
    /// For every (amplitude, length fraction) the focal-amplification decision matches the GISTIC2
    /// predicate amplified(log2 > 0.1) AND focal(armFraction < 0.98), re-derived from the inputs.
    /// </summary>
    [Test, Combinatorial]
    public void DetectFocalAmplifications_AmplitudeLengthGrid_RequiresBothPredicates(
        [Values(0.05, 0.5, 1.5)] double log2Ratio,
        [Values(0.1, 0.9, 0.99)] double armFraction)
    {
        var segment = ArmSegment("17q", log2Ratio, armFraction);

        bool expectedFocal = log2Ratio > 0.1 && armFraction < 0.98;

        var detected = OncologyAnalyzer.DetectFocalAmplifications(new[] { segment });

        OncologyAnalyzer.IsFocalAmplification(segment, OncologyAnalyzer.FocalAmplificationThresholds.Default)
            .Should().Be(expectedFocal, "focal ⟺ amplified (log2 > 0.1) AND focal length (< 0.98·arm)");
        detected.Should().HaveCount(expectedFocal ? 1 : 0, "[INV-3] order-preserving subset filter");
    }

    /// <summary>
    /// Interaction witness (length axis flips at fixed high amplitude): a strongly amplified segment is
    /// focal at 10% of the arm but is NOT reported when it spans 99% of the arm — a whole-arm amplification
    /// is arm-level, not focal. The call flips purely on the length axis. Source: Mermel et al. (2011).
    /// </summary>
    [Test]
    public void DetectFocalAmplifications_LengthAxis_ExcludesBroadArmLevelEvent()
    {
        OncologyAnalyzer.DetectFocalAmplifications(new[] { ArmSegment("8q", 1.5, 0.10) })
            .Should().ContainSingle("a strong, short amplification is focal");
        OncologyAnalyzer.DetectFocalAmplifications(new[] { ArmSegment("8q", 1.5, 0.99) })
            .Should().BeEmpty("a strong amplification spanning 99% of the arm is arm-level, not focal");
    }

    /// <summary>
    /// Interaction witness (amplitude strictness): the t_amp threshold is strict — a segment at exactly
    /// log2 = 0.1 is not amplified and is excluded even at focal length. Source: GISTIC2 t_amp.
    /// </summary>
    [Test]
    public void DetectFocalAmplifications_AmplitudeThreshold_IsStrict()
    {
        OncologyAnalyzer.DetectFocalAmplifications(new[] { ArmSegment("7p", 0.1, 0.1) })
            .Should().BeEmpty("log2 = 0.1 is not > t_amp(0.1) → not amplified");
        OncologyAnalyzer.DetectFocalAmplifications(new[] { ArmSegment("7p", 0.11, 0.1) })
            .Should().ContainSingle("log2 = 0.11 > 0.1 → amplified and focal");
    }

    /// <summary>
    /// Witness (INV-4 oncogene mapping): a focal amplification on 17q maps to ERBB2. Source: NCBI Gene
    /// (ERBB2 17q12).
    /// </summary>
    [Test]
    public void IdentifyAmplifiedOncogenes_FocalAmpOn17q_MapsToErbb2()
    {
        var focal = OncologyAnalyzer.DetectFocalAmplifications(new[] { ArmSegment("17q", 1.0, 0.1) });

        OncologyAnalyzer.IdentifyAmplifiedOncogenes(focal).Should().Contain("ERBB2");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CNA-003 — Homozygous (deep) deletion detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 105.
    // Spec: tests/TestSpecs/ONCO-CNA-003.md (OncologyAnalyzer.DetectHomozygousDeletions / IsHomozygousDeletion).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Cheng et al. (2017) (homozygous = zero copies of both alleles → total CN 0); cBioPortal
    // (−2 = Deep Deletion); CNVkit absolute_threshold (integer CN 0 ⟺ log2 ≤ −1.1 default).
    //
    // A segment is a homozygous deletion iff its hard-threshold integer copy number is 0 (DeepDeletion) —
    // i.e. log2 ≤ −1.1 with the default cutoffs. A single-copy (heterozygous) loss (CN 1) is NOT one.
    //
    // Checklist axes cnThreshold(3) × segLen(3) map onto the real knobs:
    //   • cnThreshold → segment log2 amplitude ∈ {−2.0 (CN 0 deep deletion), −0.5 (CN 1 heterozygous loss),
    //     0.0 (CN 2 neutral)}.
    //   • segLen      → segment length as a fraction of the arm ∈ {0.1, 0.9, 0.99}.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: UNLIKE focal amplification (ONCO-CNA-002), the homozygous-deletion call is
    // defined by amplitude ALONE (integer CN = 0) and is INVARIANT to the segment length — a deep deletion
    // is reported whether focal or arm-spanning, while a heterozygous loss is never reported at any length.
    // Each cell is checked against the CN-0 rule re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (amplitude, length fraction) a segment is reported as a homozygous deletion iff its integer
    /// copy number is 0 (log2 ≤ −1.1) — independent of the segment length.
    /// </summary>
    [Test, Combinatorial]
    public void DetectHomozygousDeletions_AmplitudeLengthGrid_IsCopyNumberZeroLengthInvariant(
        [Values(-2.0, -0.5, 0.0)] double log2Ratio,
        [Values(0.1, 0.9, 0.99)] double armFraction)
    {
        var segment = ArmSegment("9p", log2Ratio, armFraction);

        // Integer CN 0 ⟺ log2 ≤ first default cutoff (−1.1); length plays no part.
        bool expectedDeletion = OncologyAnalyzer.CallCopyNumber(log2Ratio) == 0;

        var detected = OncologyAnalyzer.DetectHomozygousDeletions(new[] { segment });

        OncologyAnalyzer.IsHomozygousDeletion(segment).Should().Be(expectedDeletion,
            "homozygous deletion ⟺ integer CN 0 (DeepDeletion), independent of length");
        detected.Should().HaveCount(expectedDeletion ? 1 : 0, "[INV-3] order-preserving subset filter");
    }

    /// <summary>
    /// Interaction witness (length invariance): a deep deletion (CN 0) is reported whether it is focal (10%
    /// of the arm) or spans 99% of the arm — the homozygous-deletion call ignores length, in contrast to
    /// focal amplification. Source: Cheng et al. (2017) total-CN-0 definition.
    /// </summary>
    [Test]
    public void DetectHomozygousDeletions_LengthAxis_IsInvariant()
    {
        OncologyAnalyzer.DetectHomozygousDeletions(new[] { ArmSegment("9p", -2.0, 0.10) })
            .Should().ContainSingle("a focal deep deletion is reported");
        OncologyAnalyzer.DetectHomozygousDeletions(new[] { ArmSegment("9p", -2.0, 0.99) })
            .Should().ContainSingle("an arm-spanning deep deletion is still reported (length-invariant)");
    }

    /// <summary>
    /// Interaction witness (amplitude axis, INV-2): a single-copy heterozygous loss (CN 1, log2 −0.5) is
    /// never reported as a homozygous deletion at any length — one allele remains. Source: cBioPortal
    /// (−1 ≠ −2); Cheng et al. (2017).
    /// </summary>
    [Test]
    public void DetectHomozygousDeletions_HeterozygousLoss_IsNotReported()
    {
        OncologyAnalyzer.IsHomozygousDeletion(ArmSegment("13q", -0.5, 0.1)).Should().BeFalse("CN 1 is heterozygous, not homozygous");
        OncologyAnalyzer.DetectHomozygousDeletions(new[] { ArmSegment("13q", -0.5, 0.99) }).Should().BeEmpty();
    }

    /// <summary>
    /// Witness (INV-4 tumour-suppressor mapping): a homozygous deletion on 9p maps to CDKN2A. Source: NCBI
    /// Gene (CDKN2A 9p21.3).
    /// </summary>
    [Test]
    public void IdentifyDeletedTumorSuppressors_DeletionOn9p_MapsToCdkn2a()
    {
        var deletions = OncologyAnalyzer.DetectHomozygousDeletions(new[] { ArmSegment("9p", -2.0, 0.1) });

        OncologyAnalyzer.IdentifyDeletedTumorSuppressors(deletions).Should().Contain("CDKN2A");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-PURITY-001 — Tumor purity estimation (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 106.
    // Spec: tests/TestSpecs/ONCO-PURITY-001.md (OncologyAnalyzer.EstimatePurity / EstimatePurityFromVaf).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Antonello et al. (2024) CNAqc Genome Biology 25:38 — expected VAF v = m·π/[2(1−π)+π·n_tot];
    // inversion π = 2v/[m + v(2−n_tot)]; copy-neutral diploid heterozygous (m=1,n_tot=2) → π = 2·VAF.
    //
    // EstimatePurity inverts the CNAqc relation per variant and aggregates by median.
    //
    // Checklist axes nVariants(3) × vafDist(3) × cnModel(2) map onto the real knobs:
    //   • nVariants → number of clonal variants in the set ∈ {1, 3, 5} (median-aggregated).
    //   • vafDist   → realised as the TRUE purity that generates the VAFs ∈ {0.3, 0.6, 0.9} (each a
    //     distinct VAF level).
    //   • cnModel   → the allele-specific copy-number state {Diploid (m=1,n_tot=2), Amplified (m=1,n_tot=3)}.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: each cell GENERATES the VAF from a known (true purity, cn model) via the
    // forward CNAqc relation, and the estimator must invert it back to the true purity (INV-3 round-trip)
    // regardless of how many variants are aggregated — the recovered purity is a JOINT function of the VAF
    // and the copy-number model (the same VAF gives a different purity under a different cn model).
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Allele-specific copy-number model (the cnModel axis).</summary>
    public enum PurityCnModel
    {
        /// <summary>Copy-neutral diploid heterozygous SNV: m = 1, n_tot = 2 (π = 2·VAF).</summary>
        Diploid,

        /// <summary>Single-copy mutation on a 2:1 amplified segment: m = 1, n_tot = 3.</summary>
        Amplified,
    }

    private static (int Multiplicity, int TotalCopyNumber) CnModelState(PurityCnModel model) => model switch
    {
        PurityCnModel.Diploid => (1, 2),
        PurityCnModel.Amplified => (1, 3),
        _ => throw new ArgumentOutOfRangeException(nameof(model)),
    };

    /// <summary>Forward CNAqc expected-VAF relation v = m·π / [2(1−π) + π·n_tot].</summary>
    private static double ExpectedVaf(double purity, int m, int nTot)
        => m * purity / (2.0 * (1.0 - purity) + purity * nTot);

    /// <summary>
    /// For every (nVariants, true purity, cn model) the VAF is generated from the forward CNAqc relation and
    /// the estimator must invert it back to the true purity, regardless of the number of aggregated variants.
    /// </summary>
    [Test, Combinatorial]
    public void EstimatePurity_VariantsPurityCnModelGrid_InvertsToTruePurity(
        [Values(1, 3, 5)] int nVariants,
        [Values(0.3, 0.6, 0.9)] double truePurity,
        [Values] PurityCnModel cnModel)
    {
        var (m, nTot) = CnModelState(cnModel);
        double vaf = ExpectedVaf(truePurity, m, nTot);

        var variants = Enumerable.Range(0, nVariants)
            .Select(_ => new OncologyAnalyzer.PurityVariant(vaf, m, nTot))
            .ToList();

        double recovered = OncologyAnalyzer.EstimatePurity(variants);

        recovered.Should().BeInRange(0.0, 1.0, "[INV-1] purity ∈ [0, 1]");
        recovered.Should().BeApproximately(truePurity, 1e-9,
            "[INV-3] inverting the CNAqc relation recovers the purity that generated the VAF");
    }

    /// <summary>
    /// Interaction witness (cnModel axis): the same VAF = 0.3 yields purity 0.6 under the copy-neutral
    /// diploid model but ≈ 0.857 on a 2:1 amplified segment — the recovered purity flips on the cn-model
    /// axis. Source: Antonello et al. (2024) allele-specific inversion.
    /// </summary>
    [Test]
    public void EstimatePurity_CnModelAxis_ChangesRecoveredPurityForSameVaf()
    {
        var diploid = OncologyAnalyzer.EstimatePurity(new[] { new OncologyAnalyzer.PurityVariant(0.3, 1, 2) });
        var amplified = OncologyAnalyzer.EstimatePurity(new[] { new OncologyAnalyzer.PurityVariant(0.3, 1, 3) });

        diploid.Should().BeApproximately(0.6, 1e-9, "π = 2·0.3 / [1 + 0.3·0] = 0.6");
        amplified.Should().BeApproximately(2.0 * 0.3 / (1.0 - 0.3), 1e-9, "π = 2·0.3 / [1 + 0.3·(2−3)] ≈ 0.857");
    }

    /// <summary>
    /// Interaction witness (nVariants median robustness): a set of clonal variants plus one subclonal
    /// outlier still returns the clonal purity, because the per-variant estimates are aggregated by median.
    /// Source: CNAqc median aggregation (robust to subclonal VAFs).
    /// </summary>
    [Test]
    public void EstimatePurity_SubclonalOutlier_IsRejectedByMedian()
    {
        double clonalVaf = ExpectedVaf(0.6, 1, 2); // 0.30
        var variants = new[]
        {
            new OncologyAnalyzer.PurityVariant(clonalVaf, 1, 2),
            new OncologyAnalyzer.PurityVariant(clonalVaf, 1, 2),
            new OncologyAnalyzer.PurityVariant(clonalVaf, 1, 2),
            new OncologyAnalyzer.PurityVariant(0.05, 1, 2), // subclonal outlier
        };

        OncologyAnalyzer.EstimatePurity(variants).Should().BeApproximately(0.6, 1e-9,
            "the median ignores the subclonal outlier");
    }

    /// <summary>
    /// Witness (INV-2 / domain): the diploid closed form is π = 2·VAF, and a VAF &gt; 0.5 (purity &gt; 1) is
    /// rejected as not copy-neutral diploid heterozygous. Source: Antonello et al. (2024).
    /// </summary>
    [Test]
    public void EstimatePurityFromVaf_DiploidClosedFormAndDomain()
    {
        OncologyAnalyzer.EstimatePurityFromVaf(0.3).Should().BeApproximately(0.6, 1e-12, "ρ = 2·VAF");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimatePurityFromVaf(0.6),
            "VAF > 0.5 implies purity > 1 under the diploid heterozygous model");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-PLOIDY-001 — Tumor ploidy estimation + whole-genome doubling (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 107.
    // Spec: tests/TestSpecs/ONCO-PLOIDY-001.md (OncologyAnalyzer.EstimatePloidy / DetectWholeGenomeDoubling).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Patchwork (ψ = Σ(CN·L)/ΣL, length-weighted mean total CN); facets-suite is_genome_doubled
    // (WGD ⟺ Σlength[major CN ≥ 2] / Σ_autosomes(max end − min start) > 0.5, strict; uses MAJOR allele CN).
    //
    // Checklist axes nSegments(3) × cnDist(3) map onto the real knobs:
    //   • nSegments → number of equal-length segments ∈ {1, 3, 5}.
    //   • cnDist    → the per-segment copy-number pattern {Diploid (all 1:1), MinorityGain (one 2:2, rest
    //     1:1), Doubled (all 2:2)}.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: both the length-weighted ploidy and the WGD fraction are JOINT functions of
    // the number of segments and their CN pattern — under MinorityGain the single gained segment is the
    // genome majority only when it is alone (n=1), so WGD flips with nSegments, and the ploidy falls as
    // more diploid segments dilute it. Each cell is checked against both formulas re-derived from the
    // constructed segments.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Per-segment copy-number pattern (the cnDist axis).</summary>
    public enum PloidyCnDist
    {
        /// <summary>Every segment 1:1 (total CN 2, major CN 1).</summary>
        Diploid,

        /// <summary>The first segment is 2:2 (gained), the rest 1:1.</summary>
        MinorityGain,

        /// <summary>Every segment 2:2 (total CN 4, major CN 2).</summary>
        Doubled,
    }

    private const long PloidySegmentLength = 1_000_000;

    /// <summary>
    /// For every (nSegments, cnDist) the length-weighted ploidy and the WGD call match the Patchwork /
    /// facets-suite formulas re-derived from the constructed segments, and the ploidy lies within the
    /// per-segment total-CN range (INV-3).
    /// </summary>
    [Test, Combinatorial]
    public void EstimatePloidy_SegmentsCnDistGrid_MatchesWeightedMeanAndWgdFraction(
        [Values(1, 3, 5)] int nSegments,
        [Values] PloidyCnDist cnDist)
    {
        var segments = BuildPloidySegments(nSegments, cnDist);

        // Independent ground truth (Patchwork weighted mean + facets-suite WGD fraction).
        double weighted = 0.0;
        long totalLength = 0, elevatedLength = 0;
        int minCn = int.MaxValue, maxCn = int.MinValue;
        foreach (var s in segments)
        {
            int cn = s.MajorCopyNumber + s.MinorCopyNumber;
            weighted += (double)cn * s.Length;
            totalLength += s.Length;
            if (s.MajorCopyNumber >= 2) elevatedLength += s.Length;
            minCn = Math.Min(minCn, cn);
            maxCn = Math.Max(maxCn, cn);
        }
        double expectedPloidy = weighted / totalLength;
        // facets-suite get_sample_genome: all segments are on chr1 → denominator = max(End) − min(Start)
        // (the unsegmented gaps between the spaced segments count toward the interrogated genome).
        long span = segments.Max(s => s.End) - segments.Min(s => s.Start);
        bool expectedWgd = (double)elevatedLength / span > 0.5;

        double ploidy = OncologyAnalyzer.EstimatePloidy(segments);
        bool wgd = OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(segments);

        ploidy.Should().BeApproximately(expectedPloidy, 1e-9, "ψ = Σ(CN·L)/ΣL");
        ploidy.Should().BeInRange(minCn, maxCn, "[INV-3] weighted mean lies within the CN range");
        wgd.Should().Be(expectedWgd, "[INV-4] WGD ⟺ fraction(major CN ≥ 2 by length) > 0.5");
    }

    /// <summary>
    /// Interaction witness (nSegments flips WGD): a single gained 2:2 segment is the genome majority only
    /// when it stands alone — WGD is true at n=1 but false once two diploid segments dilute it to a 1/3
    /// minority. The call flips purely on the nSegments axis. Source: facets-suite strict &gt; 0.5 fraction.
    /// </summary>
    [Test]
    public void DetectWholeGenomeDoubling_NSegmentsAxis_FlipsForMinorityGain()
    {
        OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(BuildPloidySegments(1, PloidyCnDist.MinorityGain))
            .Should().BeTrue("the lone gained segment is 100% of the genome");
        OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(BuildPloidySegments(3, PloidyCnDist.MinorityGain))
            .Should().BeFalse("one gained 1 Mb segment over a 5 Mb interrogated chr1 span is 0.2 (≤ 0.5)");
    }

    /// <summary>
    /// Interaction witness (length weighting, pitfall): ploidy is length-weighted, not a plain mean — a long
    /// 1:1 segment (300 Mb) and a short 2:2 segment (10 Mb) give ψ = (2·300 + 4·10)/310 ≈ 2.065, near 2,
    /// not the unweighted 3. Source: Patchwork "weighted by segment length".
    /// </summary>
    [Test]
    public void EstimatePloidy_LengthWeighting_DominatesOverShortSegment()
    {
        var segments = new[]
        {
            new OncologyAnalyzer.AlleleSpecificSegment("1", 0, 300_000_000, 1, 1),         // 300 Mb, total CN 2
            new OncologyAnalyzer.AlleleSpecificSegment("1", 300_000_000, 310_000_000, 2, 2), // 10 Mb, total CN 4
        };

        OncologyAnalyzer.EstimatePloidy(segments).Should().BeApproximately(640.0 / 310.0, 1e-9,
            "ψ = (2·300 + 4·10)/310 ≈ 2.065, not the unweighted mean 3");
    }

    /// <summary>
    /// Interaction witness (WGD strict 0.5 boundary + major-not-total): exactly half the genome elevated is
    /// NOT doubled (strict &gt;), and a 2:0 LOH segment counts as elevated by MAJOR copy number even though
    /// the total CN is 2. Source: facets-suite is_genome_doubled (mcn ≥ 2, &gt; 0.5).
    /// </summary>
    [Test]
    public void DetectWholeGenomeDoubling_StrictBoundaryAndMajorAlleleRule()
    {
        // Exactly 50% elevated → not doubled.
        var half = new[]
        {
            new OncologyAnalyzer.AlleleSpecificSegment("1", 0, 1_000_000, 2, 2),         // elevated
            new OncologyAnalyzer.AlleleSpecificSegment("1", 1_000_000, 2_000_000, 1, 1), // not
        };
        OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(half).Should().BeFalse("exactly 0.5 is not > 0.5");

        // 2:0 LOH (major 2, total CN 2) over the whole genome → doubled by major allele.
        var loh = new[] { new OncologyAnalyzer.AlleleSpecificSegment("1", 0, 1_000_000, 2, 0) };
        OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(loh).Should().BeTrue("major CN 2 is elevated even at total CN 2");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-NEO-001 — Neoantigen candidate peptide window generation (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 109.
    // Spec: tests/TestSpecs/ONCO-NEO-001.md (OncologyAnalyzer.GenerateNeoantigenPeptides).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Reynisson et al. (2020) NetMHCpan-4.1 (class I 8-14-mer window); Hundal et al. (2020) pVACtools;
    // Li et al. (2020) ProGeo-neo (21-mer ±10-flank windowing); Wells et al. (2020) TESLA (agretope pairing).
    //
    // For length k, every k-window of the mutant protein that SPANS the mutation is emitted, paired with
    // the WT window at the same coordinates: count = (min(mutIdx, L−k) − max(0, mutIdx−k+1) + 1).
    //
    // Checklist axes peptideLen(3) × mutationPos(3) × mutationType(2) map onto the real knobs:
    //   • peptideLen   → the single peptide length k ∈ {8, 11, 14} (minLength = maxLength = k).
    //   • mutationPos  → 1-based mutation position ∈ {1 (N-term), 10 (interior), 21 (C-term)}.
    //   • mutationType → the substituted mutant residue ∈ {'C', 'D'}: the windowing is INVARIANT to which
    //     residue is substituted (any missense), while the mutant peptide carries it at the offset.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the number of windows is a JOINT function of length and position (a
    // terminal mutation truncates to one window; an interior one yields k), and every window spans the
    // mutation with a correct agretope pair — invariant to the mutant residue. Each cell is checked
    // against the windowing formula re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    private const string NeoProtein = "MKTAYIAKQRSTVWLNDEFGH"; // L = 21

    /// <summary>
    /// For every (length k, mutation position, mutant residue) the generated peptides exactly match the
    /// windowing rule: the count equals the number of k-windows spanning the mutation, every peptide has
    /// length k, spans the mutation, and forms a valid agretope pair differing only at the mutation offset.
    /// </summary>
    [Test, Combinatorial]
    public void GenerateNeoantigenPeptides_LengthPositionResidueGrid_MatchesWindowingRule(
        [Values(8, 11, 14)] int peptideLength,
        [Values(1, 10, 21)] int mutationPosition,
        [Values('C', 'D')] char mutantResidue)
    {
        int mutIdx = mutationPosition - 1;
        char wildType = NeoProtein[mutIdx];

        // Independent ground truth window count.
        int firstStart = Math.Max(0, mutIdx - peptideLength + 1);
        int lastStart = Math.Min(mutIdx, NeoProtein.Length - peptideLength);
        int expectedCount = lastStart - firstStart + 1;

        var peptides = OncologyAnalyzer.GenerateNeoantigenPeptides(
            NeoProtein, mutantResidue, mutationPosition, peptideLength, peptideLength);

        peptides.Should().HaveCount(expectedCount, "windows of length k spanning the mutation");
        peptides.Should().OnlyContain(p => p.Length == peptideLength, "[INV-1] every peptide has the requested length");
        peptides.Should().OnlyContain(p => p.StartPosition + p.MutationOffset == mutationPosition, "[INV-2] every window spans the mutation");
        peptides.Should().OnlyContain(p => p.MutantPeptide[p.MutationOffset] == mutantResidue, "[INV-4] mutant residue at the offset");
        peptides.Should().OnlyContain(p => p.WildTypePeptide[p.MutationOffset] == wildType, "[INV-4] wild-type residue at the offset");
        peptides.Should().OnlyContain(p => DiffersAtExactlyOneIndex(p.MutantPeptide, p.WildTypePeptide, p.MutationOffset),
            "[INV-3] agretope pair differs only at the mutation offset");
    }

    /// <summary>
    /// Interaction witness (mutationType invariance): substituting a different mutant residue at the same
    /// position and length produces the SAME window structure (count, start positions, offsets) — only the
    /// mutant peptide content differs at the offset. Source: any missense drives the same windowing.
    /// </summary>
    [Test]
    public void GenerateNeoantigenPeptides_MutantResidueAxis_PreservesWindowStructure()
    {
        var cysteine = OncologyAnalyzer.GenerateNeoantigenPeptides(NeoProtein, 'C', 5, 9, 9);
        var aspartate = OncologyAnalyzer.GenerateNeoantigenPeptides(NeoProtein, 'D', 5, 9, 9);

        cysteine.Select(p => (p.StartPosition, p.MutationOffset))
            .Should().Equal(aspartate.Select(p => (p.StartPosition, p.MutationOffset)),
                "window coordinates are invariant to the substituted residue");
        cysteine.Should().OnlyContain(p => p.MutantPeptide[p.MutationOffset] == 'C');
        aspartate.Should().OnlyContain(p => p.MutantPeptide[p.MutationOffset] == 'D');
    }

    /// <summary>
    /// Interaction witness (position axis truncates count): an interior k=9 mutation (V10A, ≥ k−1 from both
    /// ends) yields exactly 9 windows, while an N-terminal mutation (M1V) yields exactly 1 — the count
    /// flips on the position axis. Source: Li et al. (2020) windowing; ProGeo-neo "if possible".
    /// </summary>
    [Test]
    public void GenerateNeoantigenPeptides_PositionAxis_TruncatesWindowCount()
    {
        OncologyAnalyzer.GenerateNeoantigenPeptides(NeoProtein, 'A', 10, 9, 9).Should().HaveCount(9, "interior → k windows");

        var terminal = OncologyAnalyzer.GenerateNeoantigenPeptides(NeoProtein, 'V', 1, 9, 9);
        terminal.Should().ContainSingle("N-terminal → exactly one window");
        terminal[0].MutantPeptide.Should().Be("VKTAYIAKQ");
        terminal[0].WildTypePeptide.Should().Be("MKTAYIAKQ");
        terminal[0].MutationOffset.Should().Be(0);
    }

    /// <summary>
    /// Witness (agretope pairing, spec M3): the first 8-mer window of Y5C is mutant MKTACIAK / WT MKTAYIAK,
    /// offset 4, differing only at index 4 (C vs Y). Source: Wells et al. (2020); Hundal et al. (2020).
    /// </summary>
    [Test]
    public void GenerateNeoantigenPeptides_FirstWindow_FormsAgretopePair()
    {
        var first = OncologyAnalyzer.GenerateNeoantigenPeptides(NeoProtein, 'C', 5, 8, 8)[0];

        first.MutantPeptide.Should().Be("MKTACIAK");
        first.WildTypePeptide.Should().Be("MKTAYIAK");
        first.MutationOffset.Should().Be(4);
    }

    private static bool DiffersAtExactlyOneIndex(string a, string b, int expectedIndex)
    {
        if (a.Length != b.Length) return false;
        int diffs = 0, diffIndex = -1;
        for (int i = 0; i < a.Length; i++)
        {
            if (a[i] != b[i]) { diffs++; diffIndex = i; }
        }
        return diffs == 1 && diffIndex == expectedIndex;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-MHC-001 — MHC–peptide binding classification (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 110.
    // Spec: tests/TestSpecs/ONCO-MHC-001.md (OncologyAnalyzer.ClassifyMhcBinding / ClassifyBindingRank / IsValidPeptideLength).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Reynisson et al. (2020) NetMHCpan-4.1 (class I 8-14, %Rank strong<0.5/weak<2; class II
    // 13-25, %Rank strong<2/weak<10); Sette (1994) / IEDB (IC50 strong<50, weak<500 nM, strict <).
    //
    // ClassifyMhcBinding gates on the class-specific length range, then tiers the IC50 (strong<50,
    // weak<500, else non-binder); an invalid length is a NonBinder regardless of affinity.
    //
    // Checklist axes allele(3) × peptideLen(3) × affinityThreshold(2). The implemented classifier is
    // class-level (the per-allele NetMHCpan model is caller-supplied / out of scope); per the campaign
    // convention we map the axes onto the real knobs and document it:
    //   • allele           → the supplied IC50 affinity tier {10 nM (strong), 200 nM (weak), 1000 nM
    //     (non-binder)} — the per-allele model's output, supplied directly.
    //   • peptideLen       → peptide length {9 (valid class I only), 15 (valid class II only), 7 (invalid
    //     for both)}.
    //   • affinityThreshold→ the MHC class {ClassI, ClassII} — which selects the length range / cutoff
    //     regime.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the outcome is a JOINT function of length, class and affinity — the same
    // length is presentable under one class but not the other, and an invalid length forces NonBinder even
    // for a 10 nM strong binder. Each cell is checked against the gate + tier rule re-derived from inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (IC50 tier, peptide length, MHC class) the end-to-end classification matches the
    /// length-gate + IC50-tier rule re-derived from the inputs (invalid length ⇒ NonBinder).
    /// </summary>
    [Test, Combinatorial]
    public void ClassifyMhcBinding_AffinityLengthClassGrid_MatchesGateAndTierRule(
        [Values(10.0, 200.0, 1000.0)] double ic50Nm,
        [Values(9, 15, 7)] int peptideLength,
        [Values] OncologyAnalyzer.MhcClass mhcClass)
    {
        // Independent ground truth.
        bool validLength = mhcClass == OncologyAnalyzer.MhcClass.ClassI
            ? peptideLength is >= 8 and <= 14
            : peptideLength is >= 13 and <= 25;
        var affinityTier = ic50Nm < 50.0 ? OncologyAnalyzer.BindingStrength.Strong
            : ic50Nm < 500.0 ? OncologyAnalyzer.BindingStrength.Weak
            : OncologyAnalyzer.BindingStrength.NonBinder;
        var expected = validLength ? affinityTier : OncologyAnalyzer.BindingStrength.NonBinder;

        OncologyAnalyzer.IsValidPeptideLength(peptideLength, mhcClass).Should().Be(validLength,
            "class I accepts 8-14, class II accepts 13-25");
        OncologyAnalyzer.ClassifyMhcBinding(peptideLength, ic50Nm, mhcClass).Should().Be(expected,
            "valid length → IC50 tier; invalid length → NonBinder");
    }

    /// <summary>
    /// Interaction witness (length × class): a 9-mer is presentable under class I but not class II, while a
    /// 15-mer is the reverse — so the same strong-affinity peptide is a Strong binder under one class and a
    /// NonBinder under the other. The outcome flips on the class axis. Source: Reynisson et al. (2020) /
    /// IEDB length ranges.
    /// </summary>
    [Test]
    public void ClassifyMhcBinding_ClassAxis_FlipsPresentabilityByLength()
    {
        OncologyAnalyzer.ClassifyMhcBinding(9, 10.0, OncologyAnalyzer.MhcClass.ClassI)
            .Should().Be(OncologyAnalyzer.BindingStrength.Strong, "9-mer valid for class I, 10 nM strong");
        OncologyAnalyzer.ClassifyMhcBinding(9, 10.0, OncologyAnalyzer.MhcClass.ClassII)
            .Should().Be(OncologyAnalyzer.BindingStrength.NonBinder, "9-mer too short for class II");
        OncologyAnalyzer.ClassifyMhcBinding(15, 10.0, OncologyAnalyzer.MhcClass.ClassII)
            .Should().Be(OncologyAnalyzer.BindingStrength.Strong, "15-mer valid for class II, 10 nM strong");
    }

    /// <summary>
    /// Interaction witness (%Rank class-specific cutoffs): the same %Rank = 1.5 is a weak binder under class
    /// I (≥ 0.5, &lt; 2) but a strong binder under class II (&lt; 2) — the class selects the cutoff set.
    /// Source: Reynisson et al. (2020).
    /// </summary>
    [Test]
    public void ClassifyBindingRank_SameRankDifferentClass_DiffersByCutoffSet()
    {
        OncologyAnalyzer.ClassifyBindingRank(1.5, OncologyAnalyzer.MhcClass.ClassI)
            .Should().Be(OncologyAnalyzer.BindingStrength.Weak, "class I: 0.5 ≤ 1.5 < 2 → weak");
        OncologyAnalyzer.ClassifyBindingRank(1.5, OncologyAnalyzer.MhcClass.ClassII)
            .Should().Be(OncologyAnalyzer.BindingStrength.Strong, "class II: 1.5 < 2 → strong");
    }

    /// <summary>
    /// Witness (INV-4 strict IC50 boundaries): the affinity cutoffs are strict — 50 nM is Weak (not Strong)
    /// and 500 nM is NonBinder (not Weak). Source: IEDB / Sette (1994) strict inequalities.
    /// </summary>
    [Test]
    public void ClassifyBindingAffinity_StrictIc50Boundaries()
    {
        OncologyAnalyzer.ClassifyBindingAffinity(49.9).Should().Be(OncologyAnalyzer.BindingStrength.Strong);
        OncologyAnalyzer.ClassifyBindingAffinity(50.0).Should().Be(OncologyAnalyzer.BindingStrength.Weak, "50 nM is not < 50");
        OncologyAnalyzer.ClassifyBindingAffinity(500.0).Should().Be(OncologyAnalyzer.BindingStrength.NonBinder, "500 nM is not < 500");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CTDNA-001 — ctDNA Poisson limit-of-detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 111.
    // Spec: tests/TestSpecs/ONCO-CTDNA-001.md (OncologyAnalyzer.CtDnaDetectionProbability / IsCtDnaDetected / ExpectedMutantMolecules).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: US Patent 11,085,084 B2 / Avanzini (2020) — Poisson λ = n·d·k, p = 1 − e^(−λ); Newman et al.
    // (2014) CAPP-Seq detection range; Pessoa et al. (2023) worked example (n=15000, d=0.001 → λ=15).
    //
    // IsCtDnaDetected ⟺ p = 1 − e^(−n·d·k) ≥ minDetectionProbability (default 0.95).
    //
    // Checklist axes tumorFraction(3) × depth(3) × errorRate(2) map onto the real knobs:
    //   • tumorFraction → mutant allele fraction d ∈ {0.0005, 0.001, 0.01}.
    //   • depth         → sequenced genome equivalents n ∈ {1000, 5000, 15000}.
    //   • errorRate     → there is no explicit error-rate parameter; the implemented robustness knob is the
    //     number of independent tumour reporters k ∈ {1, 3} (multi-reporter tracking raises λ, counteracting
    //     per-reporter error/dropout — the MRD strategy).
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: all three axes feed the single Poisson mean λ = n·d·k, and detection is a
    // JOINT threshold on it — detection flips as λ crosses the LoD regime. Each cell checks λ, the closed-
    // form probability, and the detection decision re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (mutant allele fraction, genome equivalents, reporter count) the expected mutant-molecule
    /// count, the Poisson detection probability and the detection decision match the closed forms
    /// λ = n·d·k, p = 1 − e^(−λ), detected ⟺ p ≥ 0.95.
    /// </summary>
    [Test, Combinatorial]
    public void CtDnaDetection_FractionDepthReporterGrid_MatchesPoissonModel(
        [Values(0.0005, 0.001, 0.01)] double mutantAlleleFraction,
        [Values(1000, 5000, 15000)] int genomeEquivalents,
        [Values(1, 3)] int reporterCount)
    {
        double lambda = (double)genomeEquivalents * mutantAlleleFraction * reporterCount;
        double expectedProbability = 1.0 - Math.Exp(-lambda);
        bool expectedDetected = expectedProbability >= 0.95;

        OncologyAnalyzer.ExpectedMutantMolecules(genomeEquivalents, mutantAlleleFraction, reporterCount)
            .Should().BeApproximately(lambda, 1e-9, "λ = n·d·k");
        OncologyAnalyzer.CtDnaDetectionProbability(genomeEquivalents, mutantAlleleFraction, reporterCount)
            .Should().BeApproximately(expectedProbability, 1e-12, "p = 1 − e^(−λ)");
        OncologyAnalyzer.IsCtDnaDetected(genomeEquivalents, mutantAlleleFraction, reporterCount)
            .Should().Be(expectedDetected, "detected ⟺ p ≥ 0.95");
    }

    /// <summary>
    /// Interaction witness (monotonicity, INV-3): the detection probability is strictly increasing in each
    /// of the three axes — raising the tumor fraction, the depth, or the reporter count raises λ and hence
    /// p. Source: US Patent 11,085,084 (λ monotone).
    /// </summary>
    [Test]
    public void CtDnaDetectionProbability_IsMonotoneInEachAxis()
    {
        double baseP = OncologyAnalyzer.CtDnaDetectionProbability(5000, 0.001, 1);

        OncologyAnalyzer.CtDnaDetectionProbability(5000, 0.01, 1).Should().BeGreaterThan(baseP, "higher tumor fraction");
        OncologyAnalyzer.CtDnaDetectionProbability(15000, 0.001, 1).Should().BeGreaterThan(baseP, "higher depth");
        OncologyAnalyzer.CtDnaDetectionProbability(5000, 0.001, 3).Should().BeGreaterThan(baseP, "more reporters");
    }

    /// <summary>
    /// Interaction witness (audit A2): the Poisson model has no λ ≥ 1 gate. λ = 0.5 gives p = 0.3935, which clears a
    /// 0.3 threshold; the λ ≥ 1 rule applies only when the caller asks for it. Source: p = 1 − e^(−n·d·k)
    /// (US Patent 11,085,084).
    /// </summary>
    [Test]
    public void IsCtDnaDetected_LambdaBelowOne_DependsOnOptionalMoleculeFloor()
    {
        OncologyAnalyzer.IsCtDnaDetected(1000, 0.0005, 1, minDetectionProbability: 0.3)
            .Should().BeTrue("λ = 0.5 ⇒ p = 0.3935 ≥ 0.3");
        OncologyAnalyzer.IsCtDnaDetected(1000, 0.0005, 1, minDetectionProbability: 0.3, requireExpectedMolecule: true)
            .Should().BeFalse("λ = 0.5 < 1 with the opt-in floor");
        OncologyAnalyzer.IsCtDnaDetected(1200, 0.001, 1, minDetectionProbability: 0.3, requireExpectedMolecule: true)
            .Should().BeTrue("λ = 1.2 ≥ 1 and p clears the threshold");
    }

    /// <summary>
    /// Witness (worked example + INV-2): n = 15000 GE at d = 0.001 gives λ = 15 expected molecules
    /// (Pessoa et al. 2023), p ≈ 1; and a zero allele fraction gives p = 0 (1 − e⁰). Source: Poisson model.
    /// </summary>
    [Test]
    public void CtDnaDetection_WorkedExampleAndZeroFraction()
    {
        OncologyAnalyzer.ExpectedMutantMolecules(15000, 0.001).Should().BeApproximately(15.0, 1e-9);
        OncologyAnalyzer.CtDnaDetectionProbability(15000, 0.001).Should().BeApproximately(1.0 - Math.Exp(-15.0), 1e-12);
        OncologyAnalyzer.CtDnaDetectionProbability(15000, 0.0).Should().Be(0.0, "[INV-2] d = 0 → λ = 0 → p = 0");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-MRD-001 — Minimal residual disease detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 112.
    // Spec: tests/TestSpecs/ONCO-MRD-001.md (OncologyAnalyzer.DetectMRD / IsVariantDetected).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Reinert et al. (2019) / Signatera (MRD-positive ⟺ ≥ 2 of up to 16 tracked SNVs detected);
    // Wan et al. (2020) INVAR (IMAF = Σalt/Σtotal); Signatera Fig 2 panel Poisson p = 1 − e^(−n·f·m).
    //
    // DetectMRD counts markers with alt reads ≥ minSupportingReads, calls positive when that count reaches
    // the positivity threshold, and reports IMAF and the panel Poisson probability.
    //
    // Checklist axes nTrackedVariants(3) × depth(3) × detectionThreshold(2) map onto the real knobs:
    //   • nTrackedVariants  → panel size ∈ {2, 8, 16} markers.
    //   • depth             → per-locus plasma total reads ∈ {100, 1000, 5000} (the IMAF denominator).
    //   • detectionThreshold→ the positivity threshold ∈ {2 (Reinert default), 3 (stricter)}.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: with exactly two markers detected in every panel, the MRD status is a JOINT
    // function of that detected count and the positivity threshold (positive at ≥2, negative at ≥3), while
    // the panel size and depth jointly set the IMAF (Σalt/Σtotal) and the Poisson p. Each cell is checked
    // against the panel rule + IMAF + Poisson formulas re-derived from the constructed panel.
    // ═══════════════════════════════════════════════════════════════════════

    private const int MrdGenomeEquivalents = 10_000;
    private const int MrdDetectedAltReads = 10; // ≥ DefaultMrdMinSupportingReads (1) → detected

    /// <summary>
    /// For every (panel size, depth, positivity threshold) — with exactly two detected markers — the MRD
    /// status, detected/tracked counts, IMAF and panel Poisson probability match the formulas re-derived
    /// from the constructed panel.
    /// </summary>
    [Test, Combinatorial]
    public void DetectMRD_PanelDepthThresholdGrid_MatchesPanelRuleAndImaf(
        [Values(2, 8, 16)] int nTrackedVariants,
        [Values(100, 1000, 5000)] int depth,
        [Values(2, 3)] int positivityThreshold)
    {
        var panel = new List<OncologyAnalyzer.TumorMarker>();
        for (int i = 0; i < nTrackedVariants; i++)
        {
            int alt = i < 2 ? MrdDetectedAltReads : 0; // exactly two detected
            panel.Add(new OncologyAnalyzer.TumorMarker("chr1", 100 + i, "C", "T", alt, depth));
        }

        // Independent ground truth.
        const int detectedCount = 2;
        long altSum = 2L * MrdDetectedAltReads;
        long totalSum = (long)nTrackedVariants * depth;
        double expectedImaf = (double)altSum / totalSum;
        double expectedProbability = 1.0 - Math.Exp(-MrdGenomeEquivalents * expectedImaf * nTrackedVariants);
        var expectedStatus = detectedCount >= positivityThreshold
            ? OncologyAnalyzer.MrdStatus.Positive
            : OncologyAnalyzer.MrdStatus.Negative;

        var result = OncologyAnalyzer.DetectMRD(panel, positivityThreshold, minSupportingReads: 1, genomeEquivalents: MrdGenomeEquivalents);

        result.DetectedVariantCount.Should().Be(detectedCount, "[INV-2] two markers carry alt reads");
        result.TrackedVariantCount.Should().Be(nTrackedVariants);
        result.IntegratedMutantAlleleFraction.Should().BeApproximately(expectedImaf, 1e-12, "[INV-3] IMAF = Σalt/Σtotal");
        result.DetectionProbability.Should().BeApproximately(expectedProbability, 1e-9, "[INV-4] p = 1 − e^(−n·f·m)");
        result.Status.Should().Be(expectedStatus, "[INV-1] positive ⟺ detected ≥ threshold");
    }

    /// <summary>
    /// Interaction witness (threshold axis flips status): a panel with exactly two detected markers is
    /// MRD-positive under the Reinert ≥ 2 rule but MRD-negative under a stricter ≥ 3 threshold — the call
    /// flips purely on the threshold axis. Source: Reinert et al. (2019).
    /// </summary>
    [Test]
    public void DetectMRD_ThresholdAxis_FlipsStatusAtTwoDetected()
    {
        var panel = new[]
        {
            new OncologyAnalyzer.TumorMarker("chr1", 1, "C", "T", 10, 1000),
            new OncologyAnalyzer.TumorMarker("chr1", 2, "G", "A", 10, 1000),
            new OncologyAnalyzer.TumorMarker("chr1", 3, "A", "G", 0, 1000),
        };

        OncologyAnalyzer.DetectMRD(panel, positivityThreshold: 2).Status.Should().Be(OncologyAnalyzer.MrdStatus.Positive, "2 ≥ 2");
        OncologyAnalyzer.DetectMRD(panel, positivityThreshold: 3).Status.Should().Be(OncologyAnalyzer.MrdStatus.Negative, "2 < 3");
    }

    /// <summary>
    /// Interaction witness (exactly-one-detected corner case): a single detected variant is MRD-negative
    /// under the default ≥ 2 rule — below the positivity threshold. Source: Reinert et al. (2019) / PMC9265001.
    /// </summary>
    [Test]
    public void DetectMRD_ExactlyOneDetected_IsNegative()
    {
        var panel = new[]
        {
            new OncologyAnalyzer.TumorMarker("chr1", 1, "C", "T", 10, 1000),
            new OncologyAnalyzer.TumorMarker("chr1", 2, "G", "A", 0, 1000),
        };

        OncologyAnalyzer.DetectMRD(panel).Status.Should().Be(OncologyAnalyzer.MrdStatus.Negative, "1 < 2");
        OncologyAnalyzer.DetectMRD(panel).DetectedVariantCount.Should().Be(1);
    }

    /// <summary>
    /// Witness (depth axis sets IMAF): doubling per-locus depth at the same detected alt reads halves the
    /// integrated mutant allele fraction (Σalt fixed, Σtotal scales with depth). Source: Wan et al. (2020) IMAF.
    /// </summary>
    [Test]
    public void DetectMRD_DepthAxis_ScalesImaf()
    {
        OncologyAnalyzer.TumorMarker[] PanelAtDepth(int depth) => new[]
        {
            new OncologyAnalyzer.TumorMarker("chr1", 1, "C", "T", 10, depth),
            new OncologyAnalyzer.TumorMarker("chr1", 2, "G", "A", 10, depth),
        };

        double shallow = OncologyAnalyzer.DetectMRD(PanelAtDepth(1000)).IntegratedMutantAlleleFraction;
        double deep = OncologyAnalyzer.DetectMRD(PanelAtDepth(2000)).IntegratedMutantAlleleFraction;

        shallow.Should().BeApproximately(20.0 / 2000.0, 1e-12);
        deep.Should().BeApproximately(shallow / 2.0, 1e-12, "doubling depth halves IMAF at fixed alt reads");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CHIP-001 — Clonal-hematopoiesis (CHIP) filtering (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 113.
    // Spec: tests/TestSpecs/ONCO-CHIP-001.md (OncologyAnalyzer.IdentifyCHIPVariants / FilterCHIP / IsCanonicalChipGene).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Steensma et al. (2015) (CHIP = driver-gene mutation at VAF ≥ 2% in blood); Genovese et al.
    // (2014) (canonical CH genes); Razavi et al. (2019) (matched-WBC subtraction).
    //
    // IdentifyCHIPVariants flags a variant ⟺ its gene ∈ CHIP panel AND its VAF ≥ 0.02 (inclusive).
    //
    // Checklist axes geneList(3) × vafBand(3) map onto the real knobs:
    //   • geneList → the gene category {Driver "DNMT3A", LowercaseDriver "tet2" (case-insensitive
    //     membership), NonChip "EGFR"}.
    //   • vafBand  → plasma VAF relative to the 2% threshold {0.01 (below), 0.02 (boundary, inclusive),
    //     0.30 (above)}.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: a variant is CHIP only when BOTH gates pass — a driver gene below 2% VAF is
    // not CHIP, and a high-VAF non-CHIP gene is not CHIP; case-insensitive membership means "tet2" gates
    // like "TET2". Each cell is checked against the gene+VAF heuristic re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Gene category for the CHIP gene-membership axis.</summary>
    public enum ChipGeneCategory
    {
        /// <summary>A canonical CHIP driver gene (DNMT3A).</summary>
        Driver,

        /// <summary>The same driver in lower case (tet2) — membership is case-insensitive.</summary>
        LowercaseDriver,

        /// <summary>A non-CHIP gene (EGFR).</summary>
        NonChip,
    }

    private static string ChipGeneSymbol(ChipGeneCategory category) => category switch
    {
        ChipGeneCategory.Driver => "DNMT3A",
        ChipGeneCategory.LowercaseDriver => "tet2",
        ChipGeneCategory.NonChip => "EGFR",
        _ => throw new ArgumentOutOfRangeException(nameof(category)),
    };

    /// <summary>
    /// For every (gene category, VAF band) the CHIP flag matches the gene+VAF heuristic: flagged ⟺ the gene
    /// is in the CHIP panel (case-insensitive) AND the VAF ≥ 0.02.
    /// </summary>
    [Test, Combinatorial]
    public void IdentifyCHIPVariants_GeneVafGrid_RequiresBothGates(
        [Values] ChipGeneCategory geneCategory,
        [Values(0.01, 0.02, 0.30)] double vaf)
    {
        string gene = ChipGeneSymbol(geneCategory);
        bool isChipGene = geneCategory != ChipGeneCategory.NonChip;
        bool expectedFlagged = isChipGene && vaf >= 0.02;

        var variant = new OncologyAnalyzer.ChipVariant("chr2", 25_457_242, "C", "T", gene, vaf);

        OncologyAnalyzer.IsCanonicalChipGene(gene).Should().Be(isChipGene, "[INV-6] gene membership is case-insensitive");
        var flagged = OncologyAnalyzer.IdentifyCHIPVariants(new[] { variant });
        flagged.Should().HaveCount(expectedFlagged ? 1 : 0, "[INV-1] CHIP ⟺ driver gene AND VAF ≥ 0.02");
    }

    /// <summary>
    /// Interaction witness (VAF inclusive boundary, INV-2): a driver-gene variant is CHIP at exactly 2% VAF
    /// but not at 1.99% — the threshold is inclusive. Source: Steensma et al. (2015) "≥2%".
    /// </summary>
    [Test]
    public void IdentifyCHIPVariants_TwoPercentBoundary_IsInclusive()
    {
        var atBoundary = new OncologyAnalyzer.ChipVariant("chr2", 1, "C", "T", "DNMT3A", 0.02);
        var belowBoundary = new OncologyAnalyzer.ChipVariant("chr2", 1, "C", "T", "DNMT3A", 0.0199);

        OncologyAnalyzer.IdentifyCHIPVariants(new[] { atBoundary }).Should().ContainSingle("0.02 ≥ 0.02 → CHIP");
        OncologyAnalyzer.IdentifyCHIPVariants(new[] { belowBoundary }).Should().BeEmpty("0.0199 < 0.02 → not CHIP");
    }

    /// <summary>
    /// Interaction witness (matched-WBC subtraction, INV-4/5): a cfDNA variant present in the matched WBC is
    /// removed regardless of gene, while the same-gene variant absent from WBC is retained as candidate
    /// tumor. Source: Razavi et al. (2019).
    /// </summary>
    [Test]
    public void FilterCHIP_MatchedWbcSubtraction_RemovesWbcPresentRetainsAbsent()
    {
        var tumorVariant = new OncologyAnalyzer.ChipVariant("chr7", 55_000_000, "C", "T", "EGFR", 0.30);
        var wbcMatch = new OncologyAnalyzer.ChipVariant("chr7", 55_000_000, "C", "T", "EGFR", 0.40, AltReads: 50);

        OncologyAnalyzer.FilterCHIP(new[] { tumorVariant }, new[] { wbcMatch })
            .Should().BeEmpty("a variant present in matched WBC is CH-derived and removed");
        OncologyAnalyzer.FilterCHIP(new[] { tumorVariant }, System.Array.Empty<OncologyAnalyzer.ChipVariant>())
            .Should().ContainSingle("a non-CHIP variant absent from WBC is retained as candidate tumor");
    }

    /// <summary>
    /// Witness (FilterCHIP removes CHIP heuristic, preserves order/subset, INV-3): of a mixed panel, the
    /// CHIP-gene high-VAF variant is dropped while the others are kept in input order. Source: Steensma /
    /// Razavi composition.
    /// </summary>
    [Test]
    public void FilterCHIP_RemovesChipHeuristic_PreservesOrder()
    {
        var panel = new[]
        {
            new OncologyAnalyzer.ChipVariant("chr2", 1, "C", "T", "DNMT3A", 0.30), // CHIP heuristic → removed
            new OncologyAnalyzer.ChipVariant("chr7", 2, "G", "A", "EGFR", 0.30),   // tumor → kept
            new OncologyAnalyzer.ChipVariant("chr2", 3, "A", "G", "DNMT3A", 0.01), // driver but VAF < 2% → kept
        };

        var retained = OncologyAnalyzer.FilterCHIP(panel, System.Array.Empty<OncologyAnalyzer.ChipVariant>());

        retained.Select(v => v.Position).Should().Equal(new[] { 2, 3 }, "the CHIP-heuristic variant is removed, order preserved");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-PHYLO-001 — Tumor phylogeny reconstruction (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 114.
    // Spec: tests/TestSpecs/ONCO-PHYLO-001.md (OncologyAnalyzer.ReconstructPhylogeny / IdentifyTrunk/BranchMutations).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Popic et al. (2015) LICHeE (Eq.2 lineage precedence: parent CCF ≥ child CCF; Eq.5 sum rule:
    // Σ children CCF ≤ parent CCF, per sample); Zheng et al. (2022) PICTograph.
    //
    // ReconstructPhylogeny builds a rooted clonal tree (synthetic normal root, CCF 1) from CCF clusters,
    // obeying both inequalities within a tolerance ε.
    //
    // Checklist axes nClones(3) × nMutations(3) × method(2) map onto the real knobs:
    //   • nClones    → number of CCF clusters ∈ {2, 3, 4}.
    //   • nMutations → number of samples per cluster ∈ {1, 2, 3} (the multi-sample constraint dimension).
    //   • method     → reconstruction tolerance ε ∈ {0.0 (strict perfect phylogeny), 0.1 (noise-tolerant)}.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: for every (clone count, sample count, tolerance) the reconstructed tree must
    // satisfy the published perfect-phylogeny constraints — every edge obeys lineage precedence and every
    // node obeys the sum rule, the result is a single rooted tree, and the trunk/branch sets partition the
    // clusters. Each cell RE-CHECKS those inequalities independently on the produced tree.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (nClones, nSamples, tolerance) the reconstructed tree satisfies lineage precedence (Eq.2)
    /// on every edge and the sum rule (Eq.5) at every node, is a single rooted tree (one parent per
    /// cluster), and partitions clusters into trunk ∪ branch.
    /// </summary>
    [Test, Combinatorial]
    public void ReconstructPhylogeny_ClonesSamplesToleranceGrid_SatisfiesLineageConstraints(
        [Values(2, 3, 4)] int nClones,
        [Values(1, 2, 3)] int nSamples,
        [Values(0.0, 0.1)] double tolerance)
    {
        var clusters = BuildNestedClusters(nClones, nSamples);

        var phylo = OncologyAnalyzer.ReconstructPhylogeny(clusters, tolerance);

        // INV-3: every non-root cluster has exactly one parent edge.
        phylo.Edges.Should().HaveCount(nClones, "one parent edge per cluster");
        phylo.Edges.Select(e => e.ChildId).Should().OnlyHaveUniqueItems("each cluster has exactly one parent");

        // INV-1: lineage precedence on every edge — parent CCF ≥ child CCF − ε for every sample.
        foreach (var edge in phylo.Edges)
        {
            for (int s = 0; s < nSamples; s++)
            {
                ClusterCcf(phylo, edge.ParentId, s).Should()
                    .BeGreaterThanOrEqualTo(ClusterCcf(phylo, edge.ChildId, s) - tolerance - 1e-9,
                        "[INV-1] ancestor CCF ≥ descendant CCF − ε");
            }
        }

        // INV-2: sum rule at every node — Σ children CCF ≤ parent CCF + ε for every sample.
        foreach (int parentId in phylo.Clusters.Select(c => c.Id).Append(phylo.RootId))
        {
            var children = phylo.ChildrenOf(parentId);
            for (int s = 0; s < nSamples; s++)
            {
                double childSum = children.Sum(c => ClusterCcf(phylo, c, s));
                childSum.Should().BeLessThanOrEqualTo(ClusterCcf(phylo, parentId, s) + tolerance + 1e-9,
                    "[INV-2] Σ children CCF ≤ parent CCF + ε");
            }
        }

        // INV-4: trunk and branch partition the clusters.
        var trunk = OncologyAnalyzer.IdentifyTrunkMutations(phylo);
        var branch = OncologyAnalyzer.IdentifyBranchMutations(phylo);
        trunk.Intersect(branch).Should().BeEmpty("[INV-4] trunk ∩ branch = ∅");
        trunk.Concat(branch).Should().BeEquivalentTo(clusters.Select(c => c.Id), "[INV-4] trunk ∪ branch = all clusters");
    }

    /// <summary>
    /// Interaction witness (worked example): a single sample with CCFs 1.0, 0.6, 0.3 admits two valid trees
    /// (C under A or under B); LICHeE's top-ranked tree (lichee.jar, -cp) is Normal→A→{B, C}.
    /// Source: Popic et al. (2015) Eq.2/Eq.5; LICHeE PHYNetwork.getLineageTrees.
    /// </summary>
    [Test]
    public void ReconstructPhylogeny_NestedSingleSample_MatchesLicheeTopTree()
    {
        var clusters = new[]
        {
            new OncologyAnalyzer.CcfCluster(1, new[] { 1.0 }),
            new OncologyAnalyzer.CcfCluster(2, new[] { 0.6 }),
            new OncologyAnalyzer.CcfCluster(3, new[] { 0.3 }),
        };

        var phylo = OncologyAnalyzer.ReconstructPhylogeny(clusters);

        phylo.ParentOf(1).Should().Be(phylo.RootId, "the clonal cluster attaches to the normal root");
        phylo.ParentOf(2).Should().Be(1, "0.6 descends from 1.0");
        phylo.ParentOf(3).Should().Be(1, "LICHeE top tree: 0.3 is A's second child (0.6 + 0.3 ≤ 1.0)");
        phylo.ValidTreeCount.Should().Be(2, "C fits under A or B — two valid trees");
    }

    /// <summary>
    /// Interaction witness (sum-rule branching): two subclones present in disjoint samples ([0.6,0] and
    /// [0,0.6]) cannot be each other's ancestor (presence pattern), so they are siblings under the clonal
    /// cluster — their per-sample CCFs (0.6 each) stay within the parent's 0.9 budget. Source: Popic (2015)
    /// Eq.2 presence + Eq.5 sum rule.
    /// </summary>
    [Test]
    public void ReconstructPhylogeny_DisjointSubclones_ShareParent()
    {
        var clusters = new[]
        {
            new OncologyAnalyzer.CcfCluster(1, new[] { 0.9, 0.9 }), // clonal, deepest valid ancestor
            new OncologyAnalyzer.CcfCluster(2, new[] { 0.6, 0.0 }), // sample-0 subclone
            new OncologyAnalyzer.CcfCluster(3, new[] { 0.0, 0.6 }), // sample-1 subclone
        };

        var phylo = OncologyAnalyzer.ReconstructPhylogeny(clusters);

        phylo.ChildrenOf(1).Should().BeEquivalentTo(new[] { 2, 3 },
            "disjoint-sample subclones branch as siblings under the clonal cluster");
    }

    /// <summary>
    /// Interaction witness (determinism, INV-5): the same clusters reconstruct to the identical edge set on
    /// repeated calls. Source: deterministic LICHeE enumeration order (profiles in first-appearance order).
    /// </summary>
    [Test]
    public void ReconstructPhylogeny_SameInput_IsDeterministic()
    {
        var clusters = BuildNestedClusters(4, 2);

        var first = OncologyAnalyzer.ReconstructPhylogeny(clusters);
        var second = OncologyAnalyzer.ReconstructPhylogeny(clusters);

        second.Edges.Should().BeEquivalentTo(first.Edges, "identical input → identical tree");
    }

    /// <summary>CCF of a cluster (or 1.0 for the synthetic root) in a given sample.</summary>
    private static double ClusterCcf(OncologyAnalyzer.ClonalPhylogeny phylo, int clusterId, int sample)
    {
        if (clusterId == phylo.RootId) return 1.0;
        return phylo.Clusters.First(c => c.Id == clusterId).CcfPerSample[sample];
    }

    /// <summary>
    /// Builds <paramref name="nClones"/> nested CCF clusters (Ids 1..n) over <paramref name="nSamples"/>
    /// samples: clone i has CCF 1.0 − 0.2·i in every sample, a strictly descending chain that forms a valid
    /// linear phylogeny.
    /// </summary>
    private static List<OncologyAnalyzer.CcfCluster> BuildNestedClusters(int nClones, int nSamples)
    {
        var clusters = new List<OncologyAnalyzer.CcfCluster>(nClones);
        for (int i = 0; i < nClones; i++)
        {
            double ccf = 1.0 - 0.2 * i;
            clusters.Add(new OncologyAnalyzer.CcfCluster(i + 1, Enumerable.Repeat(ccf, nSamples).ToList()));
        }
        return clusters;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-CCF-001 — Cancer cell fraction estimation (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 115.
    // Spec: tests/TestSpecs/ONCO-CCF-001.md (OncologyAnalyzer.EstimateCcf).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: McGranahan et al. (2016), Tarabichi et al. (2021) Box 1, Zheng et al. (2022) — CCF =
    // VAF·(ρ·N_T + 2(1−ρ)) / (ρ·m), capped to [0, 1] (raw exposed separately; CNAqc noise can exceed 1).
    //
    // Checklist axes vaf(3) × copyNumber(3) × purity(3) map DIRECTLY onto the three real EstimateCcf
    // parameters (multiplicity fixed at m=1): vaf ∈ {0.1,0.3,0.5}, tumorCopyNumber ∈ {1,2,4}, purity ∈
    // {0.4,0.7,1.0}. Grid = 3³ = 27 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the CCF is a JOINT function of all three inputs — purity and copy number set
    // the total DNA per cell that converts the observed VAF into a cancer-cell fraction, and the reported
    // value is capped at 1 while the raw value can exceed it. Each cell is checked against the closed-form
    // formula re-derived from the inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (VAF, tumor copy number, purity) the raw and capped CCF match the closed form
    /// VAF·(ρ·N_T + 2(1−ρ)) / (ρ·m) with m = 1, and the reported CCF stays within [0, 1].
    /// </summary>
    [Test, Combinatorial]
    public void EstimateCcf_VafCopyNumberPurityGrid_MatchesClosedForm(
        [Values(0.1, 0.3, 0.5)] double vaf,
        [Values(1, 2, 4)] int tumorCopyNumber,
        [Values(0.4, 0.7, 1.0)] double purity)
    {
        const int multiplicity = 1;
        double totalDnaPerCell = purity * tumorCopyNumber + 2.0 * (1.0 - purity);
        double expectedRaw = vaf * totalDnaPerCell / (purity * multiplicity);
        double expectedCapped = Math.Min(1.0, expectedRaw);

        var estimate = OncologyAnalyzer.EstimateCcf(vaf, purity, tumorCopyNumber, multiplicity);

        estimate.RawCcf.Should().BeApproximately(expectedRaw, 1e-9, "raw CCF = VAF·(ρ·N_T + 2(1−ρ))/(ρ·m)");
        estimate.Ccf.Should().BeApproximately(expectedCapped, 1e-9, "reported CCF caps the raw value at 1");
        estimate.Ccf.Should().BeInRange(0.0, 1.0, "[INV-1] CCF ∈ [0, 1]");
    }

    /// <summary>
    /// Interaction witness (monotone in VAF, INV-2): with purity, copy number and multiplicity fixed, the
    /// CCF is strictly increasing in VAF. Source: the CCF formula is linear in VAF (Tarabichi 2021).
    /// </summary>
    [Test]
    public void EstimateCcf_IsMonotoneInVaf()
    {
        double low = OncologyAnalyzer.EstimateCcf(0.10, 0.7, 2, 1).RawCcf;
        double mid = OncologyAnalyzer.EstimateCcf(0.20, 0.7, 2, 1).RawCcf;
        double high = OncologyAnalyzer.EstimateCcf(0.30, 0.7, 2, 1).RawCcf;

        mid.Should().BeGreaterThan(low);
        high.Should().BeGreaterThan(mid);
    }

    /// <summary>
    /// Interaction witness (copy-number × purity capping, INV-1): a high-VAF mutation on an amplified
    /// 4-copy locus in an impure sample yields a raw CCF of 3.5 (sampling/CN noise), which the reported CCF
    /// caps at 1.0. Source: CNAqc / Tarabichi (2021) CCF > 1 cap.
    /// </summary>
    [Test]
    public void EstimateCcf_RawAboveOne_IsCappedButRawExposed()
    {
        var estimate = OncologyAnalyzer.EstimateCcf(0.5, 0.4, tumorCopyNumber: 4, multiplicity: 1);

        estimate.RawCcf.Should().BeApproximately(3.5, 1e-9, "0.5·(0.4·4+2·0.6)/0.4 = 3.5");
        estimate.Ccf.Should().Be(1.0, "the reported CCF caps the raw value at 1");
    }

    /// <summary>
    /// Witness (clonal worked example): a clonal heterozygous SNV at a copy-neutral diploid locus
    /// (VAF = ρ/2 = 0.35 at ρ = 0.7, N_T = 2, m = 1) has CCF exactly 1.0 — the clonal cluster. Source:
    /// Tarabichi et al. (2021).
    /// </summary>
    [Test]
    public void EstimateCcf_ClonalDiploidHet_CcfIsOne()
    {
        OncologyAnalyzer.EstimateCcf(0.35, 0.7, 2, 1).Ccf.Should().BeApproximately(1.0, 1e-9);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-HETERO-001 — Intratumour heterogeneity (MATH) (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 116.
    // Spec: tests/TestSpecs/ONCO-HETERO-001.md (OncologyAnalyzer.CalculateITH).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Mroz & Rocco (2013) / Mroz et al. (2015) MATH = 100 · 1.4826 · MAD / median over the VAF
    // distribution, MAD = median(|f − median(f)|).
    //
    // Checklist axes nVariants(3) × vafSpread(3) map onto the real knobs:
    //   • nVariants → number of VAFs ∈ {3, 5, 9} (odd, for a well-defined median).
    //   • vafSpread → the per-step dispersion δ of a symmetric VAF distribution about median 0.3 ∈ {0.0
    //     (degenerate), 0.02, 0.05}.
    // Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: MATH is a JOINT function of how many variants and how widely they disperse —
    // the same spread δ gives a different MAD (and MATH) at 3 vs 9 variants because the median-of-deviations
    // depends on the count. Each cell is checked against the MATH formula re-derived from the constructed
    // distribution.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (variant count, spread) the MATH score equals 100 · 1.4826 · median(|f − median|) / median
    /// computed independently from the constructed symmetric VAF distribution, and is ≥ 0.
    /// </summary>
    [Test, Combinatorial]
    public void CalculateITH_VariantsSpreadGrid_MatchesMathFormula(
        [Values(3, 5, 9)] int nVariants,
        [Values(0.0, 0.02, 0.05)] double spread)
    {
        var vafs = BuildSymmetricVafs(nVariants, spread, median: 0.3);

        // Independent ground truth MATH.
        double median = MedianOf(vafs);
        double mad = MedianOf(vafs.Select(v => Math.Abs(v - median)).ToList());
        double expectedMath = 100.0 * 1.4826 * mad / median;

        double math = OncologyAnalyzer.CalculateITH(vafs);

        math.Should().BeApproximately(expectedMath, 1e-9, "MATH = 100·1.4826·MAD/median");
        math.Should().BeGreaterThanOrEqualTo(0.0, "[INV-1] MATH ≥ 0");
    }

    /// <summary>
    /// Interaction witness (zero-spread, INV-2): a distribution of identical VAFs has MAD = 0 and hence
    /// MATH = 0 — no heterogeneity. Source: Mroz & Rocco (2013) formula.
    /// </summary>
    [Test]
    public void CalculateITH_IdenticalVafs_MathIsZero()
    {
        OncologyAnalyzer.CalculateITH(new[] { 0.3, 0.3, 0.3, 0.3, 0.3 }).Should().Be(0.0, "MAD = 0 → MATH = 0");
    }

    /// <summary>
    /// Interaction witness (spread axis monotonicity): at a fixed variant count, a wider VAF dispersion
    /// gives a higher MATH score. Source: MATH measures distribution width (Mroz et al. 2015).
    /// </summary>
    [Test]
    public void CalculateITH_SpreadAxis_IsMonotone()
    {
        double tight = OncologyAnalyzer.CalculateITH(BuildSymmetricVafs(5, 0.02, 0.3));
        double wide = OncologyAnalyzer.CalculateITH(BuildSymmetricVafs(5, 0.05, 0.3));

        wide.Should().BeGreaterThan(tight, "a wider VAF spread is more heterogeneous");
    }

    /// <summary>
    /// Witness (1.4826 scaling + undefined median): MATH carries the normal-consistency factor — a 3-variant
    /// {0.2,0.3,0.4} set scores 100·1.4826·0.1/0.3 ≈ 49.42 — and a zero median is rejected. Source: Mroz et
    /// al. (2015); maftools.
    /// </summary>
    [Test]
    public void CalculateITH_ScalingConstantAndZeroMedian()
    {
        OncologyAnalyzer.CalculateITH(new[] { 0.2, 0.3, 0.4 })
            .Should().BeApproximately(100.0 * 1.4826 * 0.1 / 0.3, 1e-9, "MAD = 0.1, median = 0.3");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateITH(new[] { 0.0, 0.0, 0.0 }),
            "a zero median makes the MATH ratio undefined");
    }

    private static double MedianOf(IReadOnlyList<double> values)
    {
        var sorted = values.OrderBy(v => v).ToList();
        int n = sorted.Count;
        return n % 2 == 1 ? sorted[n / 2] : 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
    }

    /// <summary>
    /// Builds <paramref name="n"/> VAFs symmetrically spaced about <paramref name="median"/> with per-step
    /// dispersion <paramref name="spread"/>: value_i = median + (i − (n−1)/2)·spread.
    /// </summary>
    private static List<double> BuildSymmetricVafs(int n, double spread, double median)
    {
        var vafs = new List<double>(n);
        double centre = (n - 1) / 2.0;
        for (int i = 0; i < n; i++)
            vafs.Add(median + (i - centre) * spread);
        return vafs;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-HLA-001 — HLA loss-of-heterozygosity (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 117.
    // Spec: tests/TestSpecs/ONCO-HLA-001.md (OncologyAnalyzer.DetectHlaLoh / ParseHlaAllele).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: McGranahan et al. (2017) LOHHLA — HLA LOH ⟺ exactly one allele has copy number < 0.5 AND the
    // allelic-imbalance paired-t-test p < 0.01 (over-calling guard); both alleles < 0.5 = homozygous loss.
    //
    // Checklist axes locus(3) × zygosity(2) × coverage(3) map onto the real knobs:
    //   • locus    → HLA gene {A, B, C} — informational; the LOH decision is gene-INDEPENDENT.
    //   • zygosity → the copy-number loss pattern {Retained (both ≥ 0.5), OneLost (one < 0.5)}.
    //   • coverage → the allelic-imbalance p value (coverage drives t-test power) {0.001 (significant),
    //     0.01 (boundary, NOT < 0.01), 0.5 (not significant)}.
    // Grid = 3 × 2 × 3 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: LOH requires BOTH an allele loss AND a significant imbalance — a lost allele
    // without significance is suppressed by the over-calling guard, and a retained locus is never LOH at any
    // p; the call is invariant to the locus. Each cell is checked against the LOHHLA rule re-derived from inputs.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (locus, zygosity, p value) the HLA-LOH call matches the LOHHLA rule: LOH ⟺ exactly one
    /// allele CN < 0.5 AND p < 0.01 — gene-independent, with the significance flag reported separately.
    /// </summary>
    [Test, Combinatorial]
    public void DetectHlaLoh_LocusZygosityCoverageGrid_MatchesLohhlaRule(
        [Values("A", "B", "C")] string locus,
        [Values(false, true)] bool oneLost,
        [Values(0.001, 0.01, 0.5)] double pValue)
    {
        double allele1Cn = oneLost ? 0.2 : 1.0;
        const double allele2Cn = 1.0;
        var cn = new OncologyAnalyzer.HlaAlleleCopyNumber(
            $"HLA-{locus}*02:01", allele1Cn, $"HLA-{locus}*03:01", allele2Cn, pValue);

        // Independent ground truth.
        bool significant = pValue < 0.01;
        bool expectedLoh = oneLost && significant;
        var expectedLost = expectedLoh ? OncologyAnalyzer.HlaLostAllele.Allele1 : OncologyAnalyzer.HlaLostAllele.None;

        var result = OncologyAnalyzer.DetectHlaLoh(cn);

        result.IsLoh.Should().Be(expectedLoh, "LOH ⟺ one allele < 0.5 AND p < 0.01");
        result.LostAllele.Should().Be(expectedLost);
        result.AllelicImbalanceSignificant.Should().Be(significant, "imbalance significant ⟺ p < 0.01");
    }

    /// <summary>
    /// Interaction witness (coverage/significance axis, over-calling guard): a lost allele is called LOH at
    /// p = 0.001 but suppressed at p = 0.5 and at the strict boundary p = 0.01 (not &lt; 0.01). The call
    /// flips on the significance axis. Source: McGranahan et al. (2017) p &lt; 0.01 guard.
    /// </summary>
    [Test]
    public void DetectHlaLoh_SignificanceAxis_GuardsAgainstOverCalling()
    {
        OncologyAnalyzer.HlaAlleleCopyNumber Cn(double p) =>
            new("HLA-A*02:01", 0.2, "HLA-A*03:01", 1.0, p);

        OncologyAnalyzer.DetectHlaLoh(Cn(0.001)).IsLoh.Should().BeTrue("significant imbalance → LOH");
        OncologyAnalyzer.DetectHlaLoh(Cn(0.01)).IsLoh.Should().BeFalse("p = 0.01 is not < 0.01 → guarded");
        OncologyAnalyzer.DetectHlaLoh(Cn(0.5)).IsLoh.Should().BeFalse("non-significant imbalance → guarded");
    }

    /// <summary>
    /// Interaction witness (zygosity axis): a locus with both alleles retained (CN ≥ 0.5) is never LOH even
    /// with a highly significant imbalance, while both alleles below 0.5 is homozygous loss (Both), not
    /// allele-specific LOH. Source: McGranahan et al. (2017).
    /// </summary>
    [Test]
    public void DetectHlaLoh_ZygosityAxis_RetainedAndHomozygousLoss()
    {
        var retained = OncologyAnalyzer.DetectHlaLoh(new("HLA-B*07:02", 1.0, "HLA-B*08:01", 1.0, 0.0001));
        retained.IsLoh.Should().BeFalse("both alleles retained → no LOH");
        retained.LostAllele.Should().Be(OncologyAnalyzer.HlaLostAllele.None);

        var homozygousLoss = OncologyAnalyzer.DetectHlaLoh(new("HLA-B*07:02", 0.2, "HLA-B*08:01", 0.1, 0.0001));
        homozygousLoss.IsLoh.Should().BeFalse("both below 0.5 → homozygous loss, not allele-specific LOH");
        homozygousLoss.LostAllele.Should().Be(OncologyAnalyzer.HlaLostAllele.Both);
    }

    /// <summary>
    /// Witness (HLA nomenclature parsing, INV-1/2): a two-field allele parses and round-trips, while a
    /// single-field name is invalid (two-field minimum). Source: WHO HLA Nomenclature.
    /// </summary>
    [Test]
    public void ParseHlaAllele_FieldCountRules()
    {
        var allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*02:01");
        allele.Fields.Should().HaveCount(2);
        allele.Name.Should().Be("HLA-A*02:01", "the parsed allele round-trips");

        OncologyAnalyzer.TryParseHlaAllele("HLA-A*02", out _).Should().BeFalse("a single-field name is incomplete");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-ACTION-001 — Clinical actionability (OncoKB levels) (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 118.
    // Spec: tests/TestSpecs/ONCO-ACTION-001.md (OncologyAnalyzer.AssessActionability / ClassifyActionabilityLevel).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Chakravarty et al. (2017) OncoKB; oncokb-annotator HIGHEST_LEVEL combined order
    // R1 > 1 > 2 > 3A > 3B > 4 > R2 > None; sensitivity levels {1,2,3A,3B,4}, resistance {R1,R2}.
    //
    // Checklist axes evidenceLevel(4) × variantType(3) map onto the real knobs:
    //   • evidenceLevel → the OncoKB level of the variant's drug association {Level1, Level3A, R1, None}.
    //   • variantType   → the variant kind {SNV, Indel, Fusion} — informational gene/protein change; the
    //     assessment is level-based and INVARIANT to the variant type.
    // Grid = 4 × 3 = 12 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the highest sensitive / resistance / combined level is a function of the
    // association's level alone — a sensitivity level fills the sensitive axis, a resistance level the
    // resistance axis, None is not actionable — and the result is the same for every variant type. Each
    // cell is checked against the OncoKB level partition re-derived from the input.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Variant kind for the (informational) variantType axis.</summary>
    public enum ActionVariantKind { Snv, Indel, Fusion }

    private static (string Gene, string ProteinChange) ActionVariant(ActionVariantKind kind) => kind switch
    {
        ActionVariantKind.Snv => ("BRAF", "p.V600E"),
        ActionVariantKind.Indel => ("EGFR", "p.L747_P753del"),
        ActionVariantKind.Fusion => ("ALK", "EML4-ALK"),
        _ => throw new ArgumentOutOfRangeException(nameof(kind)),
    };

    /// <summary>
    /// For every (evidence level, variant type) the actionability assessment matches the OncoKB level
    /// partition: the combined level equals the association level, the sensitive/resistance axes are filled
    /// only by their respective level classes, and the result is invariant to the variant type.
    /// </summary>
    [Test, Combinatorial]
    public void AssessActionability_LevelVariantTypeGrid_MatchesOncoKbPartition(
        [Values(OncologyAnalyzer.OncoKbLevel.Level1, OncologyAnalyzer.OncoKbLevel.Level3A,
                OncologyAnalyzer.OncoKbLevel.R1, OncologyAnalyzer.OncoKbLevel.None)] OncologyAnalyzer.OncoKbLevel evidenceLevel,
        [Values] ActionVariantKind variantType)
    {
        var (gene, proteinChange) = ActionVariant(variantType);
        var associations = evidenceLevel == OncologyAnalyzer.OncoKbLevel.None
            ? new List<OncologyAnalyzer.TherapyAssociation>()
            : new List<OncologyAnalyzer.TherapyAssociation> { new("DrugX", evidenceLevel) };
        var input = new OncologyAnalyzer.VariantActionabilityInput(gene, proteinChange, associations);

        // Independent ground truth from the OncoKB level partition.
        bool isSensitivity = evidenceLevel is OncologyAnalyzer.OncoKbLevel.Level1 or OncologyAnalyzer.OncoKbLevel.Level3A;
        bool isResistance = evidenceLevel is OncologyAnalyzer.OncoKbLevel.R1;
        var expectedSensitive = isSensitivity ? evidenceLevel : OncologyAnalyzer.OncoKbLevel.None;
        var expectedResistance = isResistance ? evidenceLevel : OncologyAnalyzer.OncoKbLevel.None;

        var assessment = OncologyAnalyzer.AssessActionability(new[] { input })[0];

        assessment.HighestCombinedLevel.Should().Be(evidenceLevel, "combined = the single association's level");
        assessment.HighestSensitiveLevel.Should().Be(expectedSensitive, "sensitive axis filled only by sensitivity levels");
        assessment.HighestResistanceLevel.Should().Be(expectedResistance, "resistance axis filled only by resistance levels");
        assessment.IsActionable.Should().Be(evidenceLevel != OncologyAnalyzer.OncoKbLevel.None, "actionable ⟺ a leveled association exists");
    }

    /// <summary>
    /// Interaction witness (combined order R1 > Level1): a variant with BOTH a Level-1 sensitivity and an R1
    /// resistance association reports the sensitive axis as Level1, the resistance axis as R1, and the
    /// combined highest as R1 (resistance outranks sensitivity in the combined order). Source: oncokb-annotator.
    /// </summary>
    [Test]
    public void AssessActionability_BothSensitivityAndResistance_CombinedIsHighest()
    {
        var input = new OncologyAnalyzer.VariantActionabilityInput("BRAF", "p.V600E",
            new List<OncologyAnalyzer.TherapyAssociation>
            {
                new("Vemurafenib", OncologyAnalyzer.OncoKbLevel.Level1),
                new("DrugR", OncologyAnalyzer.OncoKbLevel.R1),
            });

        var assessment = OncologyAnalyzer.AssessActionability(new[] { input })[0];

        assessment.HighestSensitiveLevel.Should().Be(OncologyAnalyzer.OncoKbLevel.Level1);
        assessment.HighestResistanceLevel.Should().Be(OncologyAnalyzer.OncoKbLevel.R1);
        assessment.HighestCombinedLevel.Should().Be(OncologyAnalyzer.OncoKbLevel.R1, "R1 > Level1 in the combined order");
    }

    /// <summary>
    /// Interaction witness (highest of multiple sensitivity associations): the assessment picks the most
    /// actionable level — Level1 over Level4. Source: oncokb-annotator HIGHEST_LEVEL.
    /// </summary>
    [Test]
    public void ClassifyActionabilityLevel_MultipleAssociations_PicksHighest()
    {
        var input = new OncologyAnalyzer.VariantActionabilityInput("EGFR", "p.L858R",
            new List<OncologyAnalyzer.TherapyAssociation>
            {
                new("DrugA", OncologyAnalyzer.OncoKbLevel.Level4),
                new("DrugB", OncologyAnalyzer.OncoKbLevel.Level1),
            });

        OncologyAnalyzer.ClassifyActionabilityLevel(input).Should().Be(OncologyAnalyzer.OncoKbLevel.Level1, "Level1 > Level4");
    }

    /// <summary>
    /// Witness (not actionable): a variant with no leveled associations is None / not actionable. Source:
    /// OncoKB (no leveled association).
    /// </summary>
    [Test]
    public void AssessActionability_NoAssociations_IsNotActionable()
    {
        var input = new OncologyAnalyzer.VariantActionabilityInput("TP53", "p.R175H",
            new List<OncologyAnalyzer.TherapyAssociation>());

        var assessment = OncologyAnalyzer.AssessActionability(new[] { input })[0];

        assessment.HighestCombinedLevel.Should().Be(OncologyAnalyzer.OncoKbLevel.None);
        assessment.IsActionable.Should().BeFalse();
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-SV-001 — Complex rearrangement (chromothripsis) classification (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 119.
    // Spec: tests/TestSpecs/ONCO-SV-001.md (OncologyAnalyzer.ClassifyComplexRearrangement / TestBreakpointClustering).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Korbel & Campbell (2013); Cortés-Ciriano et al. (2020); Zhang et al. (2013) —
    // chromothripsis ⟺ copy number oscillates between 2-3 states AND ≥ 10 oscillations AND ≥ 6 clustered SVs.
    //
    // Checklist axes nBreakpoints(3) × clustering(3) × svType(3) map onto the three AND-gates of the call:
    //   • clustering    → copy-number state structure {Mono (1 state), TwoState (2 states), MultiState (4
    //     states, progressive amplification → excluded)}.
    //   • nBreakpoints  → segment-profile length driving the oscillation count {6, 11, 15} → {5, 10, 14}
    //     transitions for the alternating profiles (crosses the ≥ 10 gate).
    //   • svType        → clustered SV burden {3, 6, 9} (crosses the ≥ 6 gate).
    // Grid = 3 × 3 × 3 = 27 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: chromothripsis is a JOINT three-way AND — the state structure, the
    // oscillation count and the SV burden must ALL clear their thresholds; failing any one gate yields
    // NotComplex. Each cell is checked against the gate re-derived from the constructed profile.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>Per-segment copy-number state structure (the clustering axis).</summary>
    public enum RearrangementStateStructure { Mono, TwoState, MultiState }

    /// <summary>
    /// For every (state structure, profile length, SV burden) the chromothripsis classification, oscillation
    /// and distinct-state counts, and confidence tier match the Korbel/Cortés-Ciriano gate re-derived from
    /// the constructed segment profile.
    /// </summary>
    [Test, Combinatorial]
    public void ClassifyComplexRearrangement_StateOscillationSvGrid_MatchesChromothripsisGate(
        [Values] RearrangementStateStructure stateStructure,
        [Values(6, 11, 15)] int profileLength,
        [Values(3, 6, 9)] int svBurden)
    {
        var profile = BuildRearrangementProfile(stateStructure, profileLength);

        // Independent ground truth.
        int oscillations = 0;
        for (int i = 1; i < profile.Count; i++)
            if (profile[i] != profile[i - 1]) oscillations++;
        int distinct = profile.Distinct().Count();
        // Longest run of contiguous segments alternating between two states (Cortés-Ciriano 2020); the profiles have no equal
        // neighbours except the constant one, so it is the longest window with exactly two distinct values.
        int oscillatingSegments = 0;
        for (int from = 0; from < profile.Count; from++)
            for (int length = 2; from + length <= profile.Count; length++)
                if (profile.Skip(from).Take(length).Distinct().Count() == 2)
                    oscillatingSegments = Math.Max(oscillatingSegments, length);
        bool chromo = distinct is >= 2 and <= 3 && oscillations >= 10 && oscillatingSegments >= 4 && svBurden >= 6;
        var expectedConfidence = oscillatingSegments >= 7 ? OncologyAnalyzer.ChromothripsisConfidence.High
            : oscillatingSegments >= 4 ? OncologyAnalyzer.ChromothripsisConfidence.Low
            : OncologyAnalyzer.ChromothripsisConfidence.None;

        var result = OncologyAnalyzer.ClassifyComplexRearrangement(
            new OncologyAnalyzer.ComplexRearrangementInput(profile, svBurden));

        result.Type.Should().Be(chromo ? OncologyAnalyzer.ComplexRearrangementType.Chromothripsis
                                        : OncologyAnalyzer.ComplexRearrangementType.NotComplex,
            "chromothripsis ⟺ 2-3 states AND ≥10 oscillations AND ≥6 SVs");
        result.OscillationCount.Should().Be(oscillations);
        result.DistinctStateCount.Should().Be(distinct);
        result.StructuralVariantCount.Should().Be(svBurden);
        result.Confidence.Should().Be(expectedConfidence, "confidence from the oscillating-segment count");
    }

    /// <summary>
    /// Interaction witness (three-way AND): a two-state profile with 14 oscillations is chromothripsis only
    /// when the SV burden also clears 6 — at burden 3 the SV gate fails and the call drops to NotComplex,
    /// flipping purely on the SV axis. Source: Cortés-Ciriano et al. (2020) operational thresholds.
    /// </summary>
    [Test]
    public void ClassifyComplexRearrangement_SvBurdenAxis_GatesAnOtherwiseChromothripticProfile()
    {
        var profile = BuildRearrangementProfile(RearrangementStateStructure.TwoState, 15); // 14 oscillations

        OncologyAnalyzer.ClassifyComplexRearrangement(new(profile, 9)).Type
            .Should().Be(OncologyAnalyzer.ComplexRearrangementType.Chromothripsis, "all three gates pass");
        OncologyAnalyzer.ClassifyComplexRearrangement(new(profile, 3)).Type
            .Should().Be(OncologyAnalyzer.ComplexRearrangementType.NotComplex, "SV burden 3 < 6 fails the gate");
    }

    /// <summary>
    /// Interaction witness (state-structure axis): a 4-state progressive-amplification profile is excluded
    /// even with many oscillations and a high SV burden — chromothripsis requires the 2-3-state hallmark.
    /// Source: Korbel & Campbell (2013) two-state oscillation.
    /// </summary>
    [Test]
    public void ClassifyComplexRearrangement_MultiStateProfile_IsExcluded()
    {
        var profile = BuildRearrangementProfile(RearrangementStateStructure.MultiState, 15);

        var result = OncologyAnalyzer.ClassifyComplexRearrangement(new(profile, 9));

        result.DistinctStateCount.Should().BeGreaterThan(3);
        result.Type.Should().Be(OncologyAnalyzer.ComplexRearrangementType.NotComplex, "progressive amplification is not chromothripsis");
    }

    /// <summary>
    /// Witness (breakpoint clustering): tightly clustered breakpoints (a few short gaps plus a long jump)
    /// are over-dispersed (CV &gt; 1) and flagged clustered, while near-uniform spacing (CV ≈ 0) is not.
    /// Source: Korbel & Campbell (2013) exponential null.
    /// </summary>
    [Test]
    public void TestBreakpointClustering_ClusteredVsUniform()
    {
        var clustered = OncologyAnalyzer.TestBreakpointClustering(new long[] { 100, 101, 102, 103, 10_000_000 });
        clustered.IsClustered.Should().BeTrue("short gaps with one long jump → CV > 1");

        var uniform = OncologyAnalyzer.TestBreakpointClustering(new long[] { 0, 1000, 2000, 3000, 4000 });
        uniform.IsClustered.Should().BeFalse("evenly spaced breakpoints → CV ≈ 0");
    }

    /// <summary>
    /// Builds a per-segment copy-number profile of the requested length and state structure: all one state
    /// (Mono), alternating two states (TwoState), or a four-state cycle (MultiState, progressive).
    /// </summary>
    private static List<int> BuildRearrangementProfile(RearrangementStateStructure structure, int length)
    {
        var profile = new List<int>(length);
        for (int i = 0; i < length; i++)
        {
            profile.Add(structure switch
            {
                RearrangementStateStructure.Mono => 2,
                RearrangementStateStructure.TwoState => i % 2 == 0 ? 2 : 3,
                RearrangementStateStructure.MultiState => 2 + (i % 4),
                _ => throw new ArgumentOutOfRangeException(nameof(structure)),
            });
        }
        return profile;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-EXPR-001 — Gene-expression outlier detection (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 120.
    // Spec: tests/TestSpecs/ONCO-EXPR-001.md (OncologyAnalyzer.IdentifyOutlierGenes / CalculateExpressionZScore).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: cBioPortal z-score normalization (z = (value − μ)/σ, sample SD, divisor n−1) and FAQ
    // (outlier ⟺ z > +threshold over / z < −threshold under, strict; default 2.0).
    //
    // Checklist axes nGenes(3) × zThreshold(3) × normalization(2) map onto the real knobs:
    //   • nGenes        → number of genes in the sample ∈ {1, 3, 5}.
    //   • zThreshold    → the absolute z-score threshold ∈ {1.5, 2.0, 3.0}.
    //   • normalization → the outlier direction the z-score normalization yields {Over (z > 0), Under
    //     (z < 0)} — every gene is engineered to a |z| ≈ 2.5 of the chosen sign.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: outlier status is a JOINT function of the z-score magnitude and the
    // threshold — every gene (|z| ≈ 2.5) is an outlier at thresholds 1.5 and 2.0 but not at 3.0 — and the
    // reported direction follows the sign; the count scales with the gene panel. Each cell is checked
    // against the |z| > threshold rule re-derived from the production z-score.
    // ═══════════════════════════════════════════════════════════════════════

    // Symmetric cohort μ = 0, sample SD σ = √2.5, so value = ±2.5·σ gives z = ±2.5.
    private static readonly double[] ExprCohort = { -2.0, -1.0, 0.0, 1.0, 2.0 };

    /// <summary>
    /// For every (gene count, threshold, direction) the outlier set matches the |z| &gt; threshold rule: with
    /// every gene at |z| ≈ 2.5 of the chosen sign, all genes are outliers at thresholds below 2.5 and none at
    /// 3.0, and every reported outlier carries the engineered direction.
    /// </summary>
    [Test, Combinatorial]
    public void IdentifyOutlierGenes_GenesThresholdDirectionGrid_MatchesZScoreRule(
        [Values(1, 3, 5)] int nGenes,
        [Values(1.5, 2.0, 3.0)] double threshold,
        [Values(true, false)] bool overExpressed)
    {
        double sigma = Math.Sqrt(2.5);
        double value = (overExpressed ? 1.0 : -1.0) * 2.5 * sigma;

        var sample = new Dictionary<string, double>();
        var cohorts = new Dictionary<string, IReadOnlyList<double>>();
        for (int i = 0; i < nGenes; i++)
        {
            sample[$"GENE{i}"] = value;
            cohorts[$"GENE{i}"] = ExprCohort;
        }

        // Independent ground truth via the production z-score (|z| ≈ 2.5).
        double z = OncologyAnalyzer.CalculateExpressionZScore(value, ExprCohort);
        bool isOutlier = Math.Abs(z) > threshold;
        var expectedDirection = overExpressed ? OncologyAnalyzer.ExpressionDirection.Over : OncologyAnalyzer.ExpressionDirection.Under;

        var outliers = OncologyAnalyzer.IdentifyOutlierGenes(sample, cohorts, threshold);

        outliers.Should().HaveCount(isOutlier ? nGenes : 0, "outlier ⟺ |z| > threshold (strict)");
        if (isOutlier)
            outliers.Should().OnlyContain(o => o.Direction == expectedDirection, "direction follows the z-score sign");
    }

    /// <summary>
    /// Interaction witness (threshold strictness): a gene at exactly z = 2.0 is NOT an outlier at threshold
    /// 2.0 (strict &gt;) but is at threshold 1.5. The call flips on the threshold axis. Source: cBioPortal FAQ.
    /// </summary>
    [Test]
    public void IdentifyOutlierGenes_ThresholdIsStrict()
    {
        double value = 2.0 * Math.Sqrt(2.5); // z = 2.0 exactly
        var sample = new Dictionary<string, double> { ["GENE"] = value };
        var cohorts = new Dictionary<string, IReadOnlyList<double>> { ["GENE"] = ExprCohort };

        OncologyAnalyzer.IdentifyOutlierGenes(sample, cohorts, 2.0).Should().BeEmpty("z = 2.0 is not > 2.0");
        OncologyAnalyzer.IdentifyOutlierGenes(sample, cohorts, 1.5).Should().ContainSingle("z = 2.0 > 1.5");
    }

    /// <summary>
    /// Interaction witness (per-gene independence): in a mixed sample only the gene whose |z| clears the
    /// threshold is reported, with the correct over/under direction. Source: cBioPortal per-gene z-score.
    /// </summary>
    [Test]
    public void IdentifyOutlierGenes_MixedSample_ReportsOnlyOutliers()
    {
        double sigma = Math.Sqrt(2.5);
        var sample = new Dictionary<string, double>
        {
            ["HIGH"] = 3.0 * sigma,  // z = +3 → over
            ["NORMAL"] = 0.5 * sigma, // z = +0.5 → not an outlier
            ["LOW"] = -3.0 * sigma,  // z = −3 → under
        };
        var cohorts = new Dictionary<string, IReadOnlyList<double>>
        {
            ["HIGH"] = ExprCohort, ["NORMAL"] = ExprCohort, ["LOW"] = ExprCohort,
        };

        var outliers = OncologyAnalyzer.IdentifyOutlierGenes(sample, cohorts, 2.0);

        outliers.Select(o => o.Gene).Should().BeEquivalentTo(new[] { "HIGH", "LOW" }, "only |z| > 2 genes");
        outliers.Single(o => o.Gene == "HIGH").Direction.Should().Be(OncologyAnalyzer.ExpressionDirection.Over);
        outliers.Single(o => o.Gene == "LOW").Direction.Should().Be(OncologyAnalyzer.ExpressionDirection.Under);
    }

    /// <summary>
    /// Witness (z-score formula): z = (value − μ)/σ with the sample standard deviation (divisor n−1). For
    /// cohort {0,2,4,6,8} (μ = 4, σ = √10) a sample value of 4 has z = 0. Source: cBioPortal normalization.
    /// </summary>
    [Test]
    public void CalculateExpressionZScore_MatchesSampleStandardDeviationFormula()
    {
        var cohort = new[] { 0.0, 2.0, 4.0, 6.0, 8.0 }; // μ = 4, sample SD = √10
        OncologyAnalyzer.CalculateExpressionZScore(4.0, cohort).Should().BeApproximately(0.0, 1e-12);
        OncologyAnalyzer.CalculateExpressionZScore(4.0 + Math.Sqrt(10.0), cohort).Should().BeApproximately(1.0, 1e-12);
    }

    // ───────────────────────────────────────────────────────────────────────
    // Helpers — engineered constructs + independent ground truth
    // ───────────────────────────────────────────────────────────────────────

    /// <summary>
    /// Builds a profile of <paramref name="n"/> genes with strictly-distinct descending expression
    /// (G0 highest … G(n-1) lowest), designating <paramref name="nHits"/> of them as signature genes
    /// at the requested ranking <paramref name="placement"/>. Distinct values make the descending
    /// rank order unambiguous; nHits &lt; n guarantees at least one miss (required by ssGSEA).
    /// </summary>
    private static (Dictionary<string, double> profile, string[] hitGenes, double[] values, HashSet<int> hitIdx)
        BuildEnrichmentProfile(int n, int nHits, HitPlacement placement)
    {
        var values = new double[n];
        for (int idx = 0; idx < n; idx++)
            values[idx] = n - idx; // G0 = n (highest) … G(n-1) = 1 (lowest)

        var hitIdx = new HashSet<int>();
        switch (placement)
        {
            case HitPlacement.Top:
                for (int k = 0; k < nHits; k++) hitIdx.Add(k);
                break;
            case HitPlacement.Bottom:
                for (int k = 0; k < nHits; k++) hitIdx.Add(n - 1 - k);
                break;
            case HitPlacement.Spread:
                int stride = n / nHits;
                for (int k = 0; k < nHits; k++) hitIdx.Add(k * stride);
                break;
        }

        var profile = new Dictionary<string, double>();
        for (int idx = 0; idx < n; idx++)
            profile[$"G{idx}"] = values[idx];

        string[] hitGenes = hitIdx.Select(i => $"G{i}").ToArray();
        return (profile, hitGenes, values, hitIdx);
    }

    /// <summary>
    /// Independent ground-truth ssGSEA enrichment score computed directly from the mathematical
    /// definition: rank genes descending, accumulate a running sum that gains rank^τ / Σrank^τ on
    /// each hit and loses 1/N_miss on each miss, and integrate (sum) the running sum over all
    /// positions. Source: Barbie et al. (2009); Hänzelmann et al. (2013) GSVA integral form.
    /// </summary>
    private static double GroundTruthSsGseaIntegral(IReadOnlyList<double> values, HashSet<int> hitIdx)
    {
        int n = values.Count;
        var order = Enumerable.Range(0, n).OrderByDescending(i => values[i]).ToList();

        int nHits = hitIdx.Count;
        int nMiss = n - nHits;
        if (nHits == 0 || nMiss == 0) return 0.0;

        double totalHitWeight = 0.0;
        for (int pos = 0; pos < n; pos++)
        {
            if (hitIdx.Contains(order[pos]))
                totalHitWeight += Math.Pow(n - pos, SsGseaTau);
        }
        if (totalHitWeight == 0.0) return 0.0;

        double runningSum = 0.0, integral = 0.0, missStep = 1.0 / nMiss;
        for (int pos = 0; pos < n; pos++)
        {
            if (hitIdx.Contains(order[pos]))
                runningSum += Math.Pow(n - pos, SsGseaTau) / totalHitWeight;
            else
                runningSum -= missStep;
            integral += runningSum;
        }
        return integral;
    }

    /// <summary>
    /// Builds <paramref name="k"/> reference signatures with DISJOINT channel support (signature j occupies
    /// channels [2j, 2j+1]) and a catalog that is their exact non-negative mix with per-signature intensity
    /// <paramref name="v"/>. With orthogonal signatures the NNLS reduces to a closed-form projection giving
    /// exposure v for each. When <paramref name="residual"/> is set, an extra unmodeled block [2k, 2k+1] —
    /// covered by NO signature — is filled with v, so the reconstruction cannot represent it and the cosine
    /// drops to √(k/(k+1)) while the exposures are unchanged.
    /// </summary>
    private static (List<double> catalog, IReadOnlyList<double>[] signatures) BuildOrthogonalFit(int k, double v, bool residual)
    {
        int channelCount = 2 * (k + 1);

        var signatures = new IReadOnlyList<double>[k];
        for (int j = 0; j < k; j++)
        {
            var sig = new double[channelCount];
            sig[2 * j] = 1.0;
            sig[2 * j + 1] = 1.0;
            signatures[j] = sig;
        }

        var catalog = new List<double>(new double[channelCount]);
        for (int j = 0; j < k; j++)
        {
            catalog[2 * j] = v;
            catalog[2 * j + 1] = v;
        }
        if (residual)
        {
            catalog[2 * k] = v;
            catalog[2 * k + 1] = v;
        }

        return (catalog, signatures);
    }

    /// <summary>
    /// Builds <paramref name="nSegments"/> equal-length allele-specific segments following the requested
    /// copy-number pattern: all 1:1 (Diploid), the first 2:2 and the rest 1:1 (MinorityGain), or all 2:2
    /// (Doubled).
    /// </summary>
    private static List<OncologyAnalyzer.AlleleSpecificSegment> BuildPloidySegments(int nSegments, PloidyCnDist cnDist)
    {
        var segments = new List<OncologyAnalyzer.AlleleSpecificSegment>(nSegments);
        for (int i = 0; i < nSegments; i++)
        {
            (int major, int minor) = cnDist switch
            {
                PloidyCnDist.Diploid => (1, 1),
                PloidyCnDist.MinorityGain => i == 0 ? (2, 2) : (1, 1),
                PloidyCnDist.Doubled => (2, 2),
                _ => throw new ArgumentOutOfRangeException(nameof(cnDist)),
            };
            long start = (long)i * 2 * PloidySegmentLength;
            segments.Add(new OncologyAnalyzer.AlleleSpecificSegment("1", start, start + PloidySegmentLength, major, minor));
        }
        return segments;
    }

    /// <summary>
    /// Builds an arm-anchored copy-number segment on <paramref name="arm"/> with the given mean log2 ratio
    /// and a length equal to <paramref name="armFraction"/> of a fixed-length chromosome arm.
    /// </summary>
    private static OncologyAnalyzer.CopyNumberArmSegment ArmSegment(string arm, double log2Ratio, double armFraction)
    {
        long end = (long)Math.Round(armFraction * CnaArmLength);
        return new OncologyAnalyzer.CopyNumberArmSegment(arm, 0, end, CnaArmLength, log2Ratio);
    }

    /// <summary>
    /// Builds <paramref name="totalLoci"/> per-locus stability flags with <paramref name="unstable"/> of them
    /// marked unstable (true) and the rest stable (false).
    /// </summary>
    private static List<bool> BuildLocusFlags(int totalLoci, int unstable)
    {
        var flags = new List<bool>(totalLoci);
        for (int i = 0; i < unstable; i++) flags.Add(true);
        for (int i = unstable; i < totalLoci; i++) flags.Add(false);
        return flags;
    }

    /// <summary>
    /// Builds a <see cref="OncologyAnalyzer.SomaticCall"/> carrying the requested status; only the status
    /// matters for the TMB count, so the variant and VAF fields are placeholders.
    /// </summary>
    private static OncologyAnalyzer.SomaticCall MakeSomaticCall(OncologyAnalyzer.SomaticStatus status)
    {
        var variant = new OncologyAnalyzer.VariantObservation("chr1", 1, "C", "T", 0, 0, 0, 0);
        return new OncologyAnalyzer.SomaticCall(variant, 0.0, 0.0, status, 0.0);
    }

    /// <summary>
    /// Builds an artifact observation for the requested substitution family (FFPE C&gt;T or OxoG G&gt;T),
    /// GIV read-orientation imbalance (R1/R2 ∈ {1.0, 1.5, 2.0}) and strand contingency table
    /// (Balanced/Mild/Strong). The three knobs populate disjoint fields of the record.
    /// </summary>
    private static OncologyAnalyzer.ArtifactObservation BuildArtifactObservation(
        ArtifactFamily family, GivLevel giv, StrandSegregation strand)
    {
        (char reference, char alternate) = family switch
        {
            ArtifactFamily.FfpeDeamination => ('C', 'T'), // C>T deamination
            ArtifactFamily.OxoG => ('G', 'T'),            // G>T oxidation
            _ => throw new ArgumentOutOfRangeException(nameof(family)),
        };

        (int r1, int r2) = giv switch
        {
            GivLevel.Undamaged => (100, 100), // 1.0
            GivLevel.Boundary => (150, 100),  // 1.5 (not > 1.5)
            GivLevel.Damaged => (200, 100),   // 2.0
            _ => throw new ArgumentOutOfRangeException(nameof(giv)),
        };

        (int rf, int rr, int af, int ar) = strand switch
        {
            StrandSegregation.Balanced => (20, 20, 20, 20),
            StrandSegregation.Mild => (20, 20, 16, 4),
            StrandSegregation.Strong => (30, 0, 0, 30),
            _ => throw new ArgumentOutOfRangeException(nameof(strand)),
        };

        return new OncologyAnalyzer.ArtifactObservation(reference, alternate, rf, rr, af, ar, r1, r2);
    }

    /// <summary>
    /// Builds a 10-mutation spectrum for the focal driver gene: <paramref name="recurrentCopies"/> copies
    /// of the query missense at the shared focal codon, an optional 5-mutation truncating (nonsense) block
    /// at distinct codons when <paramref name="tsgBackground"/> is set, and distinct-codon missense filler
    /// padding the total to a fixed 10 so the 20/20 fractions are exactly predictable. Filler codons never
    /// collide with the focal or truncating codons, so they add to the denominator only (not recurrent, not
    /// truncating).
    /// </summary>
    private static List<OncologyAnalyzer.GeneMutation> BuildDriverGeneSpectrum(int recurrentCopies, bool tsgBackground)
    {
        var mutations = new List<OncologyAnalyzer.GeneMutation>();

        for (int i = 0; i < recurrentCopies; i++)
            mutations.Add(new OncologyAnalyzer.GeneMutation(FocalGene, FocalPosition, OncologyAnalyzer.MutationConsequence.Missense));

        int truncating = tsgBackground ? 5 : 0;
        for (int i = 0; i < truncating; i++)
            mutations.Add(new OncologyAnalyzer.GeneMutation(FocalGene, 200 + i, OncologyAnalyzer.MutationConsequence.Nonsense));

        int p = 0;
        while (mutations.Count < DriverSpectrumTotal)
        {
            mutations.Add(new OncologyAnalyzer.GeneMutation(FocalGene, 300 + p, OncologyAnalyzer.MutationConsequence.Missense));
            p++;
        }

        return mutations;
    }

    /// <summary>
    /// Builds a bulk expression profile as the weighted sum of two cell-type signatures from the
    /// default LM22-style signature matrix: m = wₐ·Sₐ + w_b·S_b. By construction m lies in the
    /// column space of the signature matrix.
    /// </summary>
    private static Dictionary<string, double> BuildMixtureProfile(string cellTypeA, double weightA, string cellTypeB, double weightB)
    {
        var sigA = ImmuneAnalyzer.DefaultSignatureMatrix[cellTypeA];
        var sigB = ImmuneAnalyzer.DefaultSignatureMatrix[cellTypeB];

        var profile = new Dictionary<string, double>();
        foreach (var gene in sigA.Keys.Union(sigB.Keys))
        {
            double a = sigA.TryGetValue(gene, out double va) ? va : 0.0;
            double b = sigB.TryGetValue(gene, out double vb) ? vb : 0.0;
            profile[gene] = a * weightA + b * weightB;
        }
        return profile;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: ONCO-ASCAT-001 — Allele-specific purity/ploidy fit (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 235.
    // Spec: tests/TestSpecs/ONCO-ASCAT-001.md (OncologyAnalyzer.FitPurityPloidy). ADVANCED §10.
    //
    // Sources: Van Loo et al. (2010), ASCAT, PNAS 107:16910; VanLoo-lab/ascat runAscat.R (γ=1).
    //
    // Model: per-locus logR/BAF are generated from integer allele copy numbers (nA,nB) at an
    // aberrant cell fraction ρ (purity) and average sample ploidy ψ by the ASCAT forward model
    //   r = log2[(ρ·n + 2(1−ρ)) / (ρ·ψ + 2(1−ρ))],   b = (ρ·nB + (1−ρ)) / (ρ·n + 2(1−ρ)),  n = nA+nB
    // (the exact algebraic inverse of the cited nA/nB equations). FitPurityPloidy inverts this
    // with a (ρ × ψ) grid search, selecting the (ρ,ψ) whose inferred copy numbers are closest to
    // nonnegative integers (goodness-of-fit → 100%).
    //
    // Dimensions: purity(3) × ploidy(3). Full grid 3×3 = 9 cells (exhaustive [Combinatorial]).
    //
    // The combinatorial point: ρ and ψ INTERACT in both forward terms — the BAF scales with ρ,
    // the logR baseline with ρ·ψ — so a naive read of one axis is confounded by the other. Each
    // cell is synthesised from a segment set whose length-weighted mean total CN equals the
    // planted ψ, and the joint fit must recover BOTH planted parameters (within one grid step)
    // AND the exact integer (major,minor) CN per segment with GoF ≈ 100%, i.e. it disentangles
    // the two coupled axes in every cell.
    // ═══════════════════════════════════════════════════════════════════════

    private const double AscatGamma = 1.0;

    /// <summary>ASCAT forward model (γ=1): integer (nA,nB) at (ρ,ψ) ⇒ the locus (logR, BAF).</summary>
    private static (double LogR, double Baf) AscatForward(int nA, int nB, double rho, double psi)
    {
        int n = nA + nB;
        double denom = rho * n + 2.0 * (1.0 - rho);
        double d = rho * psi + 2.0 * (1.0 - rho);
        return (Math.Log2(denom / d), (rho * nB + (1.0 - rho)) / denom);
    }

    /// <summary>Replicates each integer segment into adjacent loci carrying its planted (logR, BAF), one chromosome
    /// per segment: with 5 loci (&lt; ASCAT kmin = 6) ascat.aspcf — run by SegmentAlleleSpecific (B24 F35) — emits
    /// exactly one segment per chromosome (noise-free data has MAD 0 ⇒ no in-chromosome breakpoint).</summary>
    private static List<OncologyAnalyzer.AlleleSpecificLocus> AscatLoci(
        IReadOnlyList<(int NA, int NB)> segments, double rho, double psi, int lociPerSegment = 5)
    {
        var loci = new List<OncologyAnalyzer.AlleleSpecificLocus>();
        long pos = 1000;
        int chromosome = 0;
        foreach (var (nA, nB) in segments)
        {
            (double r, double b) = AscatForward(nA, nB, rho, psi);
            string chrom = (++chromosome).ToString(System.Globalization.CultureInfo.InvariantCulture);
            for (int i = 0; i < lociPerSegment; i++)
            {
                loci.Add(new OncologyAnalyzer.AlleleSpecificLocus(chrom, pos, r, b));
                pos += 1000;
            }
        }
        return loci;
    }

    // Integer-CN segment sets whose mean total CN equals each planted ploidy. No two ADJACENT
    // segments are equal (each entry is also its own chromosome, so segmentation emits one run per entry) and each set carries an LOH
    // segment (minor = 0, BAF far from 0.5) which breaks the 2n-vs-4n sunrise symmetry.
    private static (int NA, int NB)[] AscatSegmentsForPloidy(double ploidy) => ploidy switch
    {
        2.0 => new[] { (1, 1), (2, 0), (1, 1) },         // mean (2+2+2)/3 = 2.0
        2.5 => new[] { (1, 1), (2, 1), (2, 0), (2, 1) }, // mean (2+3+2+3)/4 = 2.5
        _ => new[] { (2, 1), (3, 0), (2, 1) },           // ploidy 3.0: mean (3+3+3)/3 = 3.0
    };

    /// <summary>
    /// Pairwise grid over (purity × ploidy): from data synthesised at the planted (ρ,ψ) the joint
    /// ASCAT grid fit recovers both parameters within one grid step and the exact integer (major,
    /// minor) copy numbers per segment, with goodness-of-fit ≈ 100%.
    /// </summary>
    [Test, Combinatorial]
    public void AscatFit_RecoversPlantedPurityPloidyAndIntegerCopyNumbers(
        [Values(0.50, 0.70, 0.90)] double purity,
        [Values(2.0, 2.5, 3.0)] double ploidy)
    {
        var segments = AscatSegmentsForPloidy(ploidy);
        var loci = AscatLoci(segments, purity, ploidy);

        var summaries = OncologyAnalyzer.SegmentAlleleSpecific(
            loci, logRChangeThreshold: 0.2, minLociPerSegment: 1);

        OncologyAnalyzer.PurityPloidyFit fit = OncologyAnalyzer.FitPurityPloidy(
            summaries, purityMin: 0.05, purityMax: 1.0, purityStep: 0.01,
            ploidyMin: 1.5, ploidyMax: 5.0, ploidyStep: 0.05, gamma: AscatGamma);

        fit.Purity.Should().BeApproximately(purity, 0.01 + 1e-9, "the ρ axis is recovered within one grid step");
        fit.Ploidy.Should().BeApproximately(ploidy, 0.05 + 1e-9, "the ψ axis is recovered within one grid step");
        fit.GoodnessOfFit.Should().BeApproximately(100.0, 1e-6, "integer CN are recovered exactly at the truth ⇒ GoF 100%");

        fit.Segments.Should().HaveCount(segments.Length, "one emitted run per planted (adjacent-distinct) segment");
        for (int i = 0; i < segments.Length; i++)
        {
            int major = Math.Max(segments[i].NA, segments[i].NB);
            int minor = Math.Min(segments[i].NA, segments[i].NB);
            fit.Segments[i].MajorCopyNumber.Should().Be(major, $"segment {i} recovers the planted major CN {major}");
            fit.Segments[i].MinorCopyNumber.Should().Be(minor, $"segment {i} recovers the planted minor CN {minor}");
        }
    }

    /// <summary>
    /// Interaction witness: the two axes genuinely move the answer. Holding ploidy fixed, data
    /// synthesised at purity 0.9 recovers a higher ρ than data synthesised at 0.5; holding purity
    /// fixed, data synthesised at ψ=3.0 recovers a higher ψ than data at ψ=2.0. A purity/ploidy
    /// inversion that ignored either axis could not satisfy both.
    /// </summary>
    [Test]
    public void AscatFit_PurityAndPloidyAxes_EachDriveTheFit()
    {
        OncologyAnalyzer.PurityPloidyFit FitAt(double rho, double psi)
        {
            var loci = AscatLoci(AscatSegmentsForPloidy(psi), rho, psi);
            var summaries = OncologyAnalyzer.SegmentAlleleSpecific(loci, logRChangeThreshold: 0.2, minLociPerSegment: 1);
            return OncologyAnalyzer.FitPurityPloidy(summaries, gamma: AscatGamma);
        }

        FitAt(0.90, 2.0).Purity.Should().BeGreaterThan(FitAt(0.50, 2.0).Purity, "the purity axis drives the recovered ρ");
        FitAt(0.70, 3.0).Ploidy.Should().BeGreaterThan(FitAt(0.70, 2.0).Ploidy, "the ploidy axis drives the recovered ψ");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: MHC-NN-001 — MHCflurry pan-allele neural-network IC50 prediction (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 245.
    // Spec: tests/TestSpecs/MHC-NN-001.md (MhcflurryAffinityPredictor.PredictIc50WithPseudosequence). ADVANCED §10.
    //
    // Sources: O'Donnell et al. (2018/2020) MHCflurry 2.0 (Cell Systems); models_class1_pan architecture;
    //   regression_target.to_ic50 transform IC50 = 50000^(1−x).
    //
    // Model: each network maps the (peptide, allele-pseudosequence) BLOSUM62 encoding to an output x and
    //   IC50 = 50000^(1−x); an ENSEMBLE prediction is the GEOMETRIC MEAN of the per-network IC50s.
    //
    // Dimensions: peptideLen(4) × allele(3) × ensemble(2). Grid 4×3×2 = 24 (exhaustive).
    //
    // Axis mapping (documented): the allele axis is realised via three distinct 37-residue MHCflurry
    // pseudosequences passed to PredictIc50WithPseudosequence (two are the bundled HLA-A*02:01 / B*07:02
    // pseudosequences; the third a distinct valid 37-mer), bypassing the bundled allele table for test
    // determinism. The ensemble axis is a single test network vs a two-network ensemble.
    // ═══════════════════════════════════════════════════════════════════════

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadMhcPack(string resource)
    {
        var asm = typeof(OncologyCombinatorialTests).Assembly;
        using System.IO.Stream stream = asm.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource '{resource}' not found.");
        return MhcflurryAffinityPredictor.LoadWeightPack(stream);
    }

    private static readonly MhcflurryAffinityPredictor.Network MhcNet1 =
        LoadMhcPack("Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_single_net.bin")[0];
    private static readonly MhcflurryAffinityPredictor.Network MhcNet2 =
        LoadMhcPack("Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_skip_net.bin")[0];

    private static readonly string[] MhcPseudosequences =
    {
        "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA",                              // HLA-A*02:01 (bundled)
        "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA",                              // HLA-B*07:02 (bundled)
        "YFAMYGEKVAHTHVDTLYGLSYDDYYTWAERAYEWYA",                              // distinct hybrid 37-mer (third allele)
    };

    private static string MhcPeptide(int len) => "SIINFEKLAGV"[..len]; // 8..11-mers

    public enum MhcEnsemble { Single, Ensemble }

    [Test, Combinatorial]
    public void MhcNn_PredictsIc50_AcrossLengthAlleleAndEnsemble(
        [Values(8, 9, 10, 11)] int peptideLen,
        [Values(0, 1, 2)] int alleleIdx,
        [Values(MhcEnsemble.Single, MhcEnsemble.Ensemble)] MhcEnsemble mode)
    {
        string pep = MhcPeptide(peptideLen);
        string ps = MhcPseudosequences[alleleIdx];
        var nets = mode == MhcEnsemble.Single
            ? new[] { MhcNet1 }
            : new[] { MhcNet1, MhcNet2 };

        double ic50 = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, pep, ps);
        double.IsFinite(ic50).Should().BeTrue("IC50 = 50000^(1−x) is finite");
        ic50.Should().BeGreaterThan(0.0, "an IC50 concentration is positive");
        MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, pep, ps).Should().Be(ic50, "prediction is deterministic");

        if (mode == MhcEnsemble.Ensemble)
        {
            double a = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(new[] { MhcNet1 }, pep, ps);
            double b = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(new[] { MhcNet2 }, pep, ps);
            ic50.Should().BeApproximately(Math.Sqrt(a * b), Math.Sqrt(a * b) * 1e-9,
                "the ensemble IC50 is the geometric mean of the per-network IC50s");
        }
    }

    /// <summary>
    /// Interaction witness: the allele axis genuinely drives the prediction — two distinct allele
    /// pseudosequences give different IC50s for the same peptide and network.
    /// </summary>
    [Test]
    public void MhcNn_AlleleChangesPrediction()
    {
        var nets = new[] { MhcNet1 };
        double a = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "SIINFEKL", MhcPseudosequences[0]);
        double b = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "SIINFEKL", MhcPseudosequences[1]);
        a.Should().NotBe(b, "different allele pseudosequences yield different affinities");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: MHC-MATRIX-001 — SMM / BIMAS matrix pMHC prediction (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 246.
    // Spec: tests/TestSpecs/MHC-MATRIX-001.md
    //       (OncologyAnalyzer.PredictIc50Smm / PredictBindingHalfLifeBimas). ADVANCED §10.
    //
    // Sources: Peters & Sette (2005) SMM + IEDB mhc_i SMMMatrix (IC50 = 10^score, score = offset + Σ matrix);
    //   Parker et al. (1994) BIMAS
    //   (half-life = FinalConstant·∏ position coefficients).
    //
    // Dimensions: matrixLen(3) × method(SMM/BIMAS) × threshold(2). Grid 3×2×2 = 12 (exhaustive).
    //
    // The combinatorial point: each cell reproduces its method's closed form from the matrix definition,
    // and the threshold axis (a Strong vs Weak engineered regime) lands the prediction in the correct
    // BindingStrength class (SMM, via the 50/500 nM cutoffs) or the correct relative half-life (BIMAS).
    // ═══════════════════════════════════════════════════════════════════════

    private static OncologyAnalyzer.PmhcScoringMatrix UniformPmhcMatrix(int len, double perPosition, double finalConstant) =>
        new(Enumerable.Range(0, len)
                .Select(_ => (IReadOnlyDictionary<char, double>)new Dictionary<char, double> { ['A'] = perPosition })
                .ToArray(),
            finalConstant);

    public enum PmhcMethod { Smm, Bimas }

    [Test, Combinatorial]
    public void PmhcMatrix_ClosedFormAndThreshold_AcrossLengthMethodAndStrength(
        [Values(8, 9, 10)] int matrixLen,
        [Values(PmhcMethod.Smm, PmhcMethod.Bimas)] PmhcMethod method,
        [Values(true, false)] bool strong)
    {
        string peptide = new('A', matrixLen);

        if (method == PmhcMethod.Smm)
        {
            // Strong: score 1.0 ⇒ IC50 = 10^1 = 10 nM (< 50). Non-binder: score 3.0 ⇒ 10^3 = 1000 nM (≥ 500).
            double score = strong ? 1.0 : 3.0;
            var matrix = UniformPmhcMatrix(matrixLen, score / matrixLen, finalConstant: 0.0);

            double ic50 = OncologyAnalyzer.PredictIc50Smm(peptide, matrix);
            ic50.Should().BeApproximately(Math.Pow(10.0, score), 1e-6,
                "SMM (IEDB) IC50 = 10^score, score = Σ position contributions + offset");
            OncologyAnalyzer.ClassifyBindingAffinity(ic50).Should().Be(
                strong ? OncologyAnalyzer.BindingStrength.Strong : OncologyAnalyzer.BindingStrength.NonBinder,
                "the SMM IC50 lands in the expected NetMHC binding class");
        }
        else
        {
            double coeff = strong ? 2.0 : 0.5;
            var matrix = UniformPmhcMatrix(matrixLen, coeff, finalConstant: 1.0);

            double half = OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, matrix);
            half.Should().BeApproximately(1.0 * Math.Pow(coeff, matrixLen), Math.Pow(coeff, matrixLen) * 1e-9,
                "BIMAS half-life = FinalConstant · ∏ position coefficients");

            double weakHalf = OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, UniformPmhcMatrix(matrixLen, 0.5, 1.0));
            double strongHalf = OncologyAnalyzer.PredictBindingHalfLifeBimas(peptide, UniformPmhcMatrix(matrixLen, 2.0, 1.0));
            strongHalf.Should().BeGreaterThan(weakHalf, "stronger per-position coefficients ⇒ longer predicted half-life");
        }
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: IMMUNE-NUSVR-001 — CIBERSORT ν-SVR immune deconvolution (Oncology)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 247.
    // Spec: tests/TestSpecs/IMMUNE-NUSVR-001.md (ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr). ADVANCED §10.
    //
    // Sources: Newman et al. (2015) CIBERSORT (Nat. Methods 12:453); Schölkopf et al. (2000) ν-SVR.
    //
    // Model: a bulk profile m = B·f (signature matrix B, cell fractions f) is deconvolved by ν-SVR; the
    //   recovered fractions are zero-clipped and renormalised to sum to 1, and the ν giving the lowest
    //   RMSE is reported as BestNu.
    //
    // Dimensions: genes(3) × cellTypes(3) × ν(2). Grid 3×3×2 = 18 (exhaustive).
    //
    // Axis mapping (documented): the bundled signature gene set is fixed, so the "genes" axis is realised
    // as the number of co-planted signature components {1,2,3} (each contributing its marker genes); the
    // "cellTypes" axis is the dominant planted cell type; and ν is forced to a single swept value via the
    // nuValues parameter. Every noise-free planted mixture recovers a simplex of fractions whose largest
    // entry is the dominant planted cell type, and BestNu equals the forced ν.
    // ═══════════════════════════════════════════════════════════════════════

    private static readonly string[] NuSvrDominantTypes = { "T_cells_CD8", "B_cells_naive", "NK_cells_activated" };
    private static readonly string[] NuSvrCoPool = { "T_cells_CD8", "B_cells_naive", "NK_cells_activated", "Monocytes" };

    private static Dictionary<string, double> NuSvrPlantedMixture(string dominant, int nComponents)
    {
        var fractions = new Dictionary<string, double> { [dominant] = nComponents == 1 ? 1.0 : nComponents == 2 ? 0.7 : 0.6 };
        double[] extras = nComponents == 2 ? new[] { 0.3 } : nComponents == 3 ? new[] { 0.3, 0.1 } : System.Array.Empty<double>();
        int e = 0;
        foreach (var ct in NuSvrCoPool.Where(c => c != dominant))
        {
            if (e >= extras.Length) break;
            fractions[ct] = extras[e++];
        }

        var sig = ImmuneAnalyzer.DefaultSignatureMatrix;
        var genes = sig.Values.SelectMany(d => d.Keys).Distinct();
        var mixture = new Dictionary<string, double>();
        foreach (var gene in genes)
        {
            double v = 0.0;
            foreach (var (ct, f) in fractions)
                if (sig[ct].TryGetValue(gene, out double s)) v += f * s;
            mixture[gene] = v;
        }
        return mixture;
    }

    [Test, Combinatorial]
    public void NuSvr_RecoversDominantType_AcrossComponentsDominantAndNu(
        [Values(1, 2, 3)] int nComponents,
        [Values(0, 1, 2)] int dominantIdx,
        [Values(0.25, 0.75)] double nu)
    {
        string dominant = NuSvrDominantTypes[dominantIdx];
        var mixture = NuSvrPlantedMixture(dominant, nComponents);

        var result = ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr(mixture, signatureMatrix: null, nuValues: new[] { nu });

        result.BestNu.Should().Be(nu, "the forced single-ν sweep selects that ν");
        result.CellFractions.Values.Sum().Should().BeApproximately(1.0, 1e-6, "fractions form a simplex (sum to 1)");
        result.CellFractions.Values.Should().OnlyContain(f => f >= -1e-9, "fractions are non-negative");
        result.CellFractions[dominant].Should().Be(result.CellFractions.Values.Max(),
            "the dominant planted cell type is the largest recovered fraction");
    }
}
