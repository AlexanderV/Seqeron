namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Predicts intrinsically disordered regions (IDRs) in proteins.
/// Scoring: TOP-IDP scale averaged over a sliding window — Campen et al. (2008) PMC2676888.
/// Classification: Dunker et al. (2001) PMID 11381529.
/// </summary>
/// <remarks>
/// <para><b>Scope.</b>
/// <see cref="DisorderPredictor"/> is a toolkit of published disorder methods, each a separate entry point:
/// the single-residue TOP-IDP scale averaged over a sliding window (<see cref="PredictDisorder"/>, Campen et al. 2008),
/// the IUPred2A / IUPred3 pairwise-energy models and ANCHOR2 (<see cref="PredictIupred2Long"/>, <see cref="PredictIupred3"/>,
/// <see cref="PredictAnchor2"/>), the MoRFchibi 2.0 ensemble of convolutional networks (<see cref="PredictMoRFchibi"/>),
/// the DisEMBL neural networks (<see cref="PredictDisEmbl"/>) and the MobiDB-lite consensus
/// (<see cref="PredictMobiDbLiteConsensus"/>). The composition-only members (TOP-IDP window, Kyte-Doolittle hydropathy,
/// Shannon entropy) use no evolutionary information; the model-based members run the published parameters,
/// which for IUPred2A/3 and MoRFchibi are the caller's licensed copies (not bundled).</para>
///
/// <para><b>Expected accuracy.</b>
/// TOP-IDP is a single-residue scale: Campen et al. (2008, PMC2676888) report an area-ratio value
/// (ARV) of 0.761 for order/disorder discrimination on 21-residue windows, against 0.687 for the
/// best of 517 previously published scales (the paper reports no AUC). No AUC range is quoted here for the other
/// predictors: the community-wide comparison (CAID, Necci et al. 2021, Nat Methods 18:472-481, PMID 33875884)
/// gives its AUC and Fmax values in figures only, per benchmark data set (DisProt, DisProt-PDB, DisProt-Binding),
/// and they are not reproduced in this library.</para>
///
/// <para><b>Low complexity (SEG).</b>
/// <see cref="PredictLowComplexityRegions"/> is the full SEG algorithm of Wootton &amp; Federhen (1993, 1996):
/// trigger, extension, probability-minimising trim and left-hand recursion, segment-identical to the original
/// <c>seg</c> program.</para>
///
/// <para><b>MoRF prediction.</b>
/// The MoRF annotator detects short regions of relative order ("dips" below the
/// 0.5 disorder threshold) embedded within longer disordered regions, in the
/// 10–70 residue band — the operational definition of Cheng/Oldfield et al.
/// (PMC2570644) and Mohan et al. (2006, J Mol Biol 362:1043-1059, PMID 16935303),
/// not a trained predictor; the dip definition was developed on proprietary PONDR VL-XT
/// profiles (Mohan 2006 Methods), which are substituted by TOP-IDP here.
/// The published ANCHOR2 method (IUPred2A, Mészáros, Erdős &amp; Dosztányi 2018, NAR 46:W329-W337)
/// is implemented in <see cref="PredictAnchor2"/> / <see cref="PredictMoRFsAnchor2"/> and needs the
/// user's licensed IUPred2A parameter tables (<see cref="Iupred2aParameters"/>; not bundled — ELTE
/// academic licence forbids redistribution). MoRFchibi 2.0 (MC2; Malhis &amp; Gsponer) is implemented in
/// <see cref="PredictMoRFchibi"/> from the caller's copy of the MC2 weights and tables (<see cref="MoRFchibiParameters"/>).</para>
///
/// <para><b>IUPred2A / IUPred3.</b> <see cref="PredictIupred2Long"/>, <see cref="PredictIupred2Short"/>,
/// <see cref="PredictIupred2Glob"/> (globular domains) and <see cref="PredictIupred3"/> (long/short/glob, medium or strong
/// smoothing), <see cref="PredictIupred3Redox"/> follow the reference libraries <c>iupred2a_lib.py</c> / <c>iupred3_lib.py</c>
/// and use the caller's licensed tables.</para>
///
/// <para><b>MobiDB-lite consensus.</b> <see cref="PredictMobiDbLiteConsensus"/> is the 5-of-8 consensus of MobiDB-lite
/// (release 4.0 by default); its members are <see cref="PredictDisEmbl"/>, <see cref="PredictGlobPlot"/>,
/// <see cref="PredictIupred1"/> (caller's parameter files) and the three ESpritz predictors, closed-source programs whose scores
/// are supplied by the caller.</para>
///
/// <para><b>Recommended use.</b>
/// The TOP-IDP window and the composition profiles are coarse first-pass screens. For publication-grade or clinical
/// annotation use the model-based members with the original parameters, the MobiDB-lite consensus
/// (Necci et al. 2017, Bioinformatics 33:1765-1767, PMID 28130230), or curated DisProt annotations
/// (Hatos et al. 2020, NAR 48:D269-D276, PMID 31713636).</para>
/// </remarks>
public static partial class DisorderPredictor
{
    #region Constants

    // TOP-IDP disorder propensity scale
    // Source: Campen et al. (2008) "TOP-IDP-Scale: A New Amino Acid Scale Measuring
    //   Propensity for Intrinsic Disorder" Protein Pept Lett 15(9):956-963.
    //   PMC2676888, PMID 18991772, Table 2.
    // Ranking by value (order→disorder): W,F,Y,I,M,L,V,N,C,T,A,G,R,D,H,Q,S,K,E,P.
    // The abstract's rank string and Table 2's column order print "Q,K,S"; Figure 2A plots
    // Q,S,K with normalized bar heights S ≈ 0.655, K ≈ 0.786, confirming S = 0.341, K = 0.586.
    private static readonly Dictionary<char, double> DisorderPropensity = new()
    {
        ['A'] = 0.060,
        ['R'] = 0.180,
        ['N'] = 0.007,
        ['D'] = 0.192,
        ['C'] = 0.020,
        ['Q'] = 0.318,
        ['E'] = 0.736,
        ['G'] = 0.166,
        ['H'] = 0.303,
        ['I'] = -0.486,
        ['L'] = -0.326,
        ['K'] = 0.586,
        ['M'] = -0.397,
        ['F'] = -0.697,
        ['P'] = 0.987,
        ['S'] = 0.341,
        ['T'] = 0.059,
        ['W'] = -0.884,
        ['Y'] = -0.510,
        ['V'] = -0.121
    };

    // Disorder-promoting amino acids — Dunker et al. (2001) J Mol Graph Model 19:26-59.
    // PMID 11381529. The order- and disorder-promoting residues are restated in the
    // Introduction of Campen et al. (2008), PMC2676888.
    private static readonly HashSet<char> DisorderPromotingSet =
        new() { 'A', 'R', 'G', 'Q', 'S', 'P', 'E', 'K' };

    // Order-promoting amino acids — Dunker et al. (2001).
    private static readonly HashSet<char> OrderPromotingSet =
        new() { 'W', 'C', 'F', 'I', 'Y', 'V', 'L', 'N' };

    // Ambiguous amino acids — Dunker et al. (2001).
    // Neither clearly disorder-promoting nor order-promoting.
    private static readonly HashSet<char> AmbiguousSet =
        new() { 'H', 'M', 'T', 'D' };

    // Pre-sorted cached read-only lists for public API (not castable to a mutable List<char>).
    private static readonly IReadOnlyList<char> CachedDisorderPromoting =
        DisorderPromotingSet.OrderBy(c => c).ToList().AsReadOnly();
    private static readonly IReadOnlyList<char> CachedOrderPromoting =
        OrderPromotingSet.OrderBy(c => c).ToList().AsReadOnly();
    private static readonly IReadOnlyList<char> CachedAmbiguous =
        AmbiguousSet.OrderBy(c => c).ToList().AsReadOnly();

    // TOP-IDP normalization constants — Campen et al. (2008) Table 2.
    private const double TopIdpMin = -0.884;  // W (most order-promoting)
    private const double TopIdpMax = 0.987;   // P (most disorder-promoting)
    private const double TopIdpRange = TopIdpMax - TopIdpMin; // 1.871

    /// <summary>
    /// TOP-IDP prediction cutoff — Campen et al. (2008) PMC2676888.
    /// Based on maximum-likelihood methods.
    /// </summary>
    private const double TopIdpCutoff = 0.542;

    // SEG low-complexity defaults — Wootton &amp; Federhen (1993) Comput. Chem. 17(2):149-163;
    // reference values from the NCBI BLAST implementation (blast_seg.c:
    // kSegWindow=12, kSegLocut=2.2, kSegHicut=2.5). Complexity is the Shannon entropy
    // of the window residue composition in bits/residue (max log2(20) = 4.322).
    private const int SegTriggerWindow = 12;       // W (kSegWindow)
    private const double SegTriggerComplexity = 2.2; // K1 (kSegLocut), bits/residue
    private const double SegExtensionComplexity = 2.5; // K2 (kSegHicut), bits/residue

    // ── MobiDB-lite 3.0 disorder-flavor classification ──────────────────────────
    // Source: Necci, Piovesan, Clementel, Dosztányi, Tosatto (2020/2021),
    //   "MobiDB-lite 3.0: fast consensus annotation of intrinsic disorder flavors
    //   in proteins", Bioinformatics 36(22-23):5533-5534, DOI 10.1093/bioinformatics/btaa1045,
    //   PMID 33325498. Charge classes follow Das & Pappu (2013), PNAS 110(33):13392-13397,
    //   DOI 10.1073/pnas.1304749110, "diagram of states" for IDPs.
    // Constants are taken verbatim from the reference implementation
    //   BioComputingUP/MobiDB-lite (branch v3), mdblib/states.py (get_disorder_class,
    //   is_enriched) and mdblib/consensus.py (get_region_features).

    // is_enriched() default threshold: a composition class is assigned when its
    // residue-subset fraction is >= 0.32 (states.py: def is_enriched(..., threshold=0.32)).
    private const double FlavorEnrichmentThreshold = 0.32;

    // get_disorder_class(): "strong charge" gate and the polyampholyte/polyelectrolyte
    // split both use fcr/ncpr/f_plus/f_minus > 0.35 (states.py).
    private const double FlavorChargeThreshold = 0.35;

    // Polar residues used by the "Polar" class — consensus.py: token.is_enriched(['S','T','N','Q']).
    private static readonly HashSet<char> FlavorPolarResidues = new() { 'S', 'T', 'N', 'Q' };

    // consensus.py:get_region_features(window_size=9, feature_len_thr=10) tokenizes with
    // States.tokenize(n = window_size // 2 - 1) = n 3, i.e. 2n+1 = 7-residue windows mirrored at
    // the termini (the paper text says "nine"; the published v3 code — which produces MobiDB
    // annotations — uses 7). Each feature track then undergoes math_morphology(rmax=5) and
    // sub-regions shorter than 10 residues are dropped.
    private const int FlavorWindowHalfWidth = 9 / 2 - 1;
    private const int FlavorMorphologyRmax = 5;
    private const int FlavorSubregionMinLength = 10;

    #endregion

    #region Records

    /// <summary>
    /// Disordered region prediction result.
    /// </summary>
    /// <remarks>
    /// Sourced fields: <see cref="MeanScore"/> and <see cref="ScoreMargin"/> (TOP-IDP, Campen 2008), <see cref="Flavor"/>
    /// (MobiDB-lite 3.0, Necci 2020) and <see cref="RegionType"/>, which by default is the name of <see cref="Flavor"/>.
    /// The legacy unsourced <see cref="Confidence"/> value and the legacy 0.25-cut-off compositional label are produced only by the
    /// obsolete <see cref="DisorderPredictor.PredictDisorderLegacyHeuristics"/> (R2-A7.1).
    /// </remarks>
    /// <param name="Start">0-based first residue.</param>
    /// <param name="End">0-based last residue (inclusive).</param>
    /// <param name="MeanScore">Mean normalized TOP-IDP disorder score over the region.</param>
    /// <param name="Confidence"><b>Obsolete.</b> <see cref="double.NaN"/> in every default result. Only <see cref="DisorderPredictor.PredictDisorderLegacyHeuristics"/> fills it: <see cref="ScoreMargin"/> / (1 − 0.542) clamped to [0,1] — a rescaling of the margin, <b>not</b> a calibrated probability and not published by any source.</param>
    /// <param name="RegionType">Name of <see cref="Flavor"/> (MobiDB-lite 3.0 disorder flavor, e.g. "ProlineRich", "WeaklyCharged"); the obsolete legacy overload instead returns the library 0.25-cut-off compositional label (Proline-rich/Acidic/Basic/Ser/Thr-rich/Long IDR/Standard IDR).</param>
    public readonly record struct DisorderedRegion(
        int Start,
        int End,
        double MeanScore,
        [property: Obsolete("Unsourced rescaled margin, NaN by default (R2-A7.1). Use ScoreMargin; the legacy value is available only from PredictDisorderLegacyHeuristics.")] double Confidence,
        string RegionType)
    {
        /// <summary>
        /// Mean TOP-IDP score of the region minus the Campen 2008 maximum-likelihood cut-off 0.542 (always &gt;= 0 for a region
        /// called at the default threshold). A plain distance in score units; no calibration is claimed.
        /// </summary>
        public double ScoreMargin { get; init; }

        /// <summary>
        /// MobiDB-lite 3.0 disorder flavor of the region's sequence (<see cref="DisorderPredictor.ClassifyRegionFlavorMobiDbLite"/>;
        /// Necci 2020 / Das &amp; Pappu 2013) — the sourced classification (also exposed by name as <see cref="RegionType"/>).
        /// </summary>
        public DisorderFlavor Flavor { get; init; }
    }

    /// <summary>
    /// MobiDB-lite 3.0 disorder "flavor" of a region (Necci et al. 2020, Bioinformatics
    /// 36:5533, PMID 33325498). Charge classes follow the Das &amp; Pappu (2013) diagram of
    /// states. <c>WeaklyCharged</c> is the catch-all when no charge or composition class
    /// is enriched (it does <b>not</b> map to a MobiDB-lite subregion label — MobiDB-lite
    /// emits no subregion for such stretches).
    /// </summary>
    public enum DisorderFlavor
    {
        /// <summary>Strong polyampholyte (PA): FCR &gt; 0.35 with balanced + / − charge.</summary>
        Polyampholyte,
        /// <summary>Highly positive polyelectrolyte (PPE): FCR &gt; 0.35, f₊ &gt; 0.35.</summary>
        PositivePolyelectrolyte,
        /// <summary>Highly negative polyelectrolyte (NPE): FCR &gt; 0.35, f₋ &gt; 0.35.</summary>
        NegativePolyelectrolyte,
        /// <summary>Cysteine-rich: fraction of C &gt;= 0.32.</summary>
        CysteineRich,
        /// <summary>Proline-rich: fraction of P &gt;= 0.32.</summary>
        ProlineRich,
        /// <summary>Glycine-rich: fraction of G &gt;= 0.32.</summary>
        GlycineRich,
        /// <summary>Polar: fraction of {S,T,N,Q} &gt;= 0.32.</summary>
        Polar,
        /// <summary>Weakly charged and not compositionally enriched (no MobiDB-lite subregion).</summary>
        WeaklyCharged,
        /// <summary>Low complexity (MobiDB-lite feature code 7): the residue is masked by SEG.
        /// Only produced by <see cref="PredictFlavorSubregionsMobiDbLite"/>; ranks between
        /// glycine-rich and polar in the MobiDB-lite priority order.</summary>
        LowComplexity
    }

    /// <summary>
    /// A MobiDB-lite 3.0 disorder-flavor sub-region: 0-based inclusive coordinates.
    /// </summary>
    public readonly record struct FlavorSubregion(int Start, int End, DisorderFlavor Flavor);

    /// <summary>A predicted globular domain (0-based inclusive coordinates) of the IUPred "glob" mode.</summary>
    public readonly record struct GlobularDomain(int Start, int End);

    /// <summary>Result of the IUPred "glob" mode: per-residue disorder probabilities and the predicted globular domains.</summary>
    public sealed record IupredGlobResult(double[] Scores, IReadOnlyList<GlobularDomain> Domains);

    /// <summary>
    /// Per-residue disorder prediction.
    /// </summary>
    public readonly record struct ResiduePrediction(
        int Position,
        char Residue,
        double DisorderScore,
        bool IsDisordered);

    /// <summary>
    /// Full prediction result.
    /// </summary>
    public readonly record struct DisorderPredictionResult(
        string Sequence,
        IReadOnlyList<ResiduePrediction> ResiduePredictions,
        IReadOnlyList<DisorderedRegion> DisorderedRegions,
        double OverallDisorderContent,
        double MeanDisorderScore);

    #endregion

    #region Main Prediction Methods

    /// <summary>
    /// Predicts intrinsically disordered regions in a protein sequence.
    /// </summary>
    /// <remarks>
    /// Per-residue score = mean of the normalized TOP-IDP scale
    /// S(aa) = (TOP-IDP(aa) − (−0.884)) / 1.871 ∈ [0,1] over a window of
    /// <paramref name="windowSize"/> residues centered on the residue (⌊w/2⌋ residues on each
    /// side, truncated at the termini; residues outside the 20 standard amino acids are skipped).
    /// A residue is disordered when its score ≥ <paramref name="disorderThreshold"/>
    /// (default 0.542, the maximum-likelihood cutoff of Campen et al. 2008, applied to the
    /// averaged normalized scale; the paper's index I = −(⟨TOP-IDP⟩ − 0.542) &lt; 0 ⟹ disordered).
    /// The paper uses an odd window (21); an even <paramref name="windowSize"/> w is centered
    /// with w/2 residues on each side and therefore spans w + 1 residues.
    /// Every region carries only sourced attributes: <see cref="DisorderedRegion.ScoreMargin"/> (Campen 2008) and
    /// <see cref="DisorderedRegion.Flavor"/> (MobiDB-lite 3.0, Necci 2020; <see cref="DisorderedRegion.RegionType"/> is its name).
    /// No unsourced confidence is computed (<see cref="DisorderedRegion.Confidence"/> is NaN), so the call is valid under every
    /// <see cref="Seqeron.Genomics.Core.LimitationMode"/> (R2-A7.1; the former DISORDER-REGION-001 guard now applies only to
    /// <see cref="PredictDisorderLegacyHeuristics"/>).
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> &lt; 1.</exception>
    public static DisorderPredictionResult PredictDisorder(
        string sequence,
        int windowSize = 21,
        double disorderThreshold = TopIdpCutoff,
        int minRegionLength = 5)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSize, 1);
        if (string.IsNullOrEmpty(sequence))
        {
            return new DisorderPredictionResult(
                "", new List<ResiduePrediction>(), new List<DisorderedRegion>(), 0, 0);
        }

        return ComputeDisorder(sequence, windowSize, disorderThreshold, minRegionLength);
    }

    /// <summary>
    /// Identical to <see cref="PredictDisorder(string,int,double,int)"/> (kept as the name introduced for the confidence-free result
    /// before the legacy confidence was retired, R2-A7.1).
    /// </summary>
    public static DisorderPredictionResult PredictDisorderRegions(
        string sequence,
        int windowSize = 21,
        double disorderThreshold = TopIdpCutoff,
        int minRegionLength = 5) =>
        PredictDisorder(sequence, windowSize, disorderThreshold, minRegionLength);

    /// <summary>
    /// <b>Legacy.</b> The pre-R2-A7.1 result: the same TOP-IDP boundaries as <see cref="PredictDisorder(string,int,double,int)"/>, plus the
    /// two unsourced library conventions — <see cref="DisorderedRegion.Confidence"/> = ScoreMargin/(1 − 0.542) clamped to [0,1] (a rescaled
    /// margin, not a calibrated probability) and the 0.25-cut-off compositional <see cref="DisorderedRegion.RegionType"/> label
    /// (Proline-rich/Acidic/Basic/Ser/Thr-rich/Long IDR/Standard IDR). Guarded by DISORDER-REGION-001 (Permissive only).
    /// </summary>
    [Obsolete("Unsourced Confidence and 0.25-cut-off RegionType labels (R2-A7.1). Use PredictDisorder: ScoreMargin and the MobiDB-lite Flavor are the sourced attributes.")]
    public static DisorderPredictionResult PredictDisorderLegacyHeuristics(
        string sequence,
        int windowSize = 21,
        double disorderThreshold = TopIdpCutoff,
        int minRegionLength = 5)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSize, 1);
        if (string.IsNullOrEmpty(sequence))
        {
            return new DisorderPredictionResult(
                "", new List<ResiduePrediction>(), new List<DisorderedRegion>(), 0, 0);
        }

        Seqeron.Genomics.Core.LimitationPolicy.Enforce("DISORDER-REGION-001");

        return ComputeDisorder(sequence, windowSize, disorderThreshold, minRegionLength, legacy: true);
    }

    private static DisorderPredictionResult ComputeDisorder(
        string sequence,
        int windowSize,
        double disorderThreshold,
        int minRegionLength,
        bool legacy = false)
    {
        sequence = SequenceCase.ToUpperAscii(sequence);

        // Calculate per-residue disorder scores
        var residuePredictions = CalculatePerResidueScores(sequence, windowSize, disorderThreshold);

        // Identify disordered regions
        var regions = IdentifyDisorderedRegions(
            residuePredictions, disorderThreshold, minRegionLength, legacy).ToList();

        // Calculate overall statistics
        int disorderedCount = residuePredictions.Count(r => r.IsDisordered);
        double disorderContent = disorderedCount / (double)sequence.Length;
        double meanScore = residuePredictions.Average(r => r.DisorderScore);

        return new DisorderPredictionResult(
            sequence,
            residuePredictions,
            regions,
            disorderContent,
            meanScore);
    }

    /// <summary>
    /// Calculates per-residue disorder scores.
    /// </summary>
    private static List<ResiduePrediction> CalculatePerResidueScores(
        string sequence,
        int windowSize,
        double threshold)
    {
        var predictions = new List<ResiduePrediction>();
        int halfWindow = windowSize / 2;

        for (int i = 0; i < sequence.Length; i++)
        {
            int start = Math.Max(0, i - halfWindow);
            int end = Math.Min(sequence.Length, i + halfWindow + 1);
            string window = sequence[start..end];

            double score = CalculateDisorderScore(window);
            bool isDisordered = score >= threshold;

            predictions.Add(new ResiduePrediction(i, sequence[i], score, isDisordered));
        }

        return predictions;
    }

    /// <summary>
    /// Calculates disorder score for a window using the TOP-IDP prediction method.
    /// Score = average of normalized TOP-IDP values over the window.
    /// Source: Campen et al. (2008) PMC2676888, Section "TOP-IDP web-based prediction service".
    /// </summary>
    private static double CalculateDisorderScore(string window)
    {
        if (window.Length == 0)
            return 0;

        double sum = 0;
        int count = 0;
        foreach (char c in window)
        {
            if (DisorderPropensity.TryGetValue(c, out double prop))
            {
                sum += (prop - TopIdpMin) / TopIdpRange;
                count++;
            }
        }

        return count > 0 ? sum / count : 0;
    }

    /// <summary>
    /// Classifies a low complexity region by its dominant amino acid composition.
    /// </summary>
    private static string ClassifyLowComplexityType(string sequence, int start, int length)
    {
        var counts = new Dictionary<char, int>();
        for (int i = start; i < start + length; i++)
        {
            char c = sequence[i];
            counts[c] = counts.GetValueOrDefault(c) + 1;
        }

        var ranked = counts.OrderByDescending(kv => kv.Value).ToList();
        double topFraction = ranked[0].Value / (double)length;

        if (topFraction > 0.5)
            return $"{ranked[0].Key}-rich";

        if (ranked.Count >= 2)
            return $"{ranked[0].Key}/{ranked[1].Key}-rich";

        return $"{ranked[0].Key}-rich";
    }

    #endregion

    #region Region Identification

    /// <summary>
    /// Identifies contiguous disordered regions.
    /// </summary>
    private static IEnumerable<DisorderedRegion> IdentifyDisorderedRegions(
        List<ResiduePrediction> predictions,
        double threshold,
        int minLength,
        bool legacy)
    {
        int? regionStart = null;
        double scoreSum = 0;

        for (int i = 0; i < predictions.Count; i++)
        {
            var pred = predictions[i];

            if (pred.IsDisordered)
            {
                if (!regionStart.HasValue)
                {
                    regionStart = i;
                    scoreSum = 0;
                }
                scoreSum += pred.DisorderScore;
            }
            else if (regionStart.HasValue)
            {
                int length = i - regionStart.Value;
                if (length >= minLength)
                    yield return MakeRegion(predictions, regionStart.Value, length, scoreSum, legacy);
                regionStart = null;
            }
        }

        // Handle region at end
        if (regionStart.HasValue)
        {
            int length = predictions.Count - regionStart.Value;
            if (length >= minLength)
                yield return MakeRegion(predictions, regionStart.Value, length, scoreSum, legacy);
        }
    }

    private static DisorderedRegion MakeRegion(
        List<ResiduePrediction> predictions, int start, int length, double scoreSum, bool legacy)
    {
        double meanScore = scoreSum / length;
        var flavor = FlavorOfRegion(predictions, start, length);
        string regionType = legacy
            ? ClassifyDisorderedRegion(predictions.Skip(start).Take(length).ToList())
            : flavor.ToString();
        double confidence = legacy ? CalculateConfidence(meanScore) : double.NaN;

        return new DisorderedRegion(start, start + length - 1, meanScore, confidence, regionType)
        {
            ScoreMargin = meanScore - TopIdpCutoff,
            Flavor = flavor
        };
    }

    private static DisorderFlavor FlavorOfRegion(List<ResiduePrediction> predictions, int start, int length) =>
        ClassifyRegionFlavorMobiDbLite(new string(predictions.Skip(start).Take(length).Select(r => r.Residue).ToArray()));

    /// <summary>
    /// <b>Legacy label</b> (only <see cref="PredictDisorderLegacyHeuristics"/>). Classifies the type of disordered region by compositional bias; the sourced classification is
    /// <see cref="DisorderedRegion.Flavor"/> (MobiDB-lite 3.0).
    /// Priority order (internal design decision, no single authoritative source):
    /// Proline → Acidic (E+D) → Basic (K+R) → Ser/Thr-rich (S+T) → Long IDR (&gt;30) → Standard IDR.
    /// Enrichment threshold: fraction &gt; 0.25 = 5× random single-AA frequency (1/20).
    /// AA groups follow standard biochemical classifications.
    /// Subtype names inspired by van der Lee et al. (2014) Chem Rev 114:6589–6631.
    /// Length threshold (&gt;30) from Ward et al. (2004) J Mol Biol 337:635–645.
    /// </summary>
    private static string ClassifyDisorderedRegion(List<ResiduePrediction> region)
    {
        var sequence = new string(region.Select(r => r.Residue).ToArray());

        int proCount = sequence.Count(c => c == 'P');
        int gluAspCount = sequence.Count(c => c == 'E' || c == 'D');
        int serThrCount = sequence.Count(c => c == 'S' || c == 'T');
        int lysArgCount = sequence.Count(c => c == 'K' || c == 'R');

        double proFraction = proCount / (double)sequence.Length;
        double acidFraction = gluAspCount / (double)sequence.Length;
        double serThrFraction = serThrCount / (double)sequence.Length;
        double basicFraction = lysArgCount / (double)sequence.Length;

        // Enrichment threshold: 0.25 = 5× random single-AA frequency (1/20 = 0.05).
        // Internal heuristic — no single published source defines this value.
        const double enrichmentThreshold = 0.25;

        if (proFraction > enrichmentThreshold)
            return "Proline-rich";
        if (acidFraction > enrichmentThreshold)
            return "Acidic";
        if (basicFraction > enrichmentThreshold)
            return "Basic";
        if (serThrFraction > enrichmentThreshold)
            return "Ser/Thr-rich";

        // Ward et al. (2004): >30 residues defines a "substantial" disordered segment.
        // Van der Lee et al. (2014): "44% of human protein-coding genes contain
        // substantial disordered segments of >30 amino acids in length."
        if (sequence.Length > 30)
            return "Long IDR";

        return "Standard IDR";
    }

    /// <summary>
    /// <b>Legacy.</b> Calculates prediction confidence as the normalized distance from the
    /// TOP-IDP decision boundary (cutoff 0.542 from Campen et al. 2008).
    /// Formula: confidence = (meanScore − cutoff) / (1.0 − cutoff), clamped to [0, 1].
    /// The formula itself is an internal design decision — Campen defines only the cutoff.
    /// </summary>
    private static double CalculateConfidence(double meanScore)
    {
        // Normalized distance from the TOP-IDP cutoff (0.542).
        // Score 0.542 → confidence 0.0; score 1.0 → confidence 1.0.
        return Math.Max(0, Math.Min(1, (meanScore - TopIdpCutoff) / (1.0 - TopIdpCutoff)));
    }

    /// <summary>
    /// Classifies the disorder "flavor" of a region's amino-acid sequence using the
    /// deterministic MobiDB-lite 3.0 scheme — the sourced classification that
    /// <see cref="DisorderedRegion.Flavor"/> / <see cref="DisorderedRegion.RegionType"/> report by default. Region
    /// boundaries are not affected.
    /// </summary>
    /// <remarks>
    /// <para>Hierarchical assignment, in this exact priority order (MobiDB-lite
    /// <c>consensus.py:get_region_features</c>):</para>
    /// <list type="number">
    /// <item>Charge class via the Das &amp; Pappu (2013) diagram of states
    ///   (<c>states.py:get_disorder_class</c>): with f₊ = (R+K+H)/L, f₋ = (D+E)/L,
    ///   FCR = f₊+f₋, NCPR = |f₊−f₋| — if FCR &gt; 0.35 then PA when NCPR ≤ 0.35 (or both
    ///   f₊ &gt; 0.35 and f₋ &gt; 0.35), else PPE when f₊ &gt; 0.35, NPE when f₋ &gt; 0.35.</item>
    /// <item>Otherwise (weakly charged) the first enriched composition class, tested in
    ///   order C → P → G → polar{S,T,N,Q}, each at fraction ≥ 0.32
    ///   (<c>states.py:is_enriched</c>).</item>
    /// <item>Otherwise <see cref="DisorderFlavor.WeaklyCharged"/> (no MobiDB-lite subregion).</item>
    /// </list>
    /// <para>Low-complexity (SEG) sits between glycine-rich and polar in the MobiDB-lite
    /// pipeline; it is exposed separately by <see cref="PredictLowComplexityRegions"/> and is
    /// therefore not part of this composition-only flavor call.</para>
    /// <para>MobiDB-lite assigns flavors per residue from a sliding window and reports ≥ 10-residue
    /// sub-regions — that full algorithm is <see cref="PredictFlavorSubregionsMobiDbLite"/>. This
    /// method applies the identical deterministic window function to the <b>whole region</b> to
    /// yield one region-level label; for the charge class this is exactly MobiDB-lite's own
    /// region-level Pappu label (<c>consensus.py:set_pappu_classes_per_region</c>, used for the
    /// <c>mobidb4</c> output), while the region-level composition label is a Seqeron extension of
    /// the same thresholds. All thresholds are verbatim from BioComputingUP/MobiDB-lite (v3).</para>
    /// Source: Necci et al. (2020) Bioinformatics 36:5533-5534, PMID 33325498;
    ///   Das &amp; Pappu (2013) PNAS 110:13392-13397, PMID 23901099.
    /// </remarks>
    /// <param name="regionSequence">Amino-acid sequence of the region (case-insensitive).</param>
    /// <returns>The MobiDB-lite disorder flavor.</returns>
    /// <exception cref="ArgumentException"><paramref name="regionSequence"/> is null or empty.</exception>
    public static DisorderFlavor ClassifyRegionFlavorMobiDbLite(string regionSequence)
    {
        if (string.IsNullOrEmpty(regionSequence))
            throw new ArgumentException("Region sequence must be non-empty.", nameof(regionSequence));

        return ClassifyFlavorWindow(SequenceCase.ToUpperAscii(regionSequence), lowComplexity: false);
    }

    /// <summary>
    /// The deterministic per-window flavor function of MobiDB-lite v3
    /// (<c>consensus.py:get_region_features</c> hierarchy over <c>states.py:get_disorder_class</c>
    /// and <c>states.py:is_enriched</c>). <paramref name="window"/> must be upper-case and non-empty.
    /// </summary>
    private static DisorderFlavor ClassifyFlavorWindow(ReadOnlySpan<char> window, bool lowComplexity)
    {
        double length = window.Length;

        // get_disorder_class: positive = {R,K,H}, negative = {D,E}.
        // MobiDB-lite v3 states.py translates the sequence with
        //   intab='RKDEACFGHILMNPQSTVWY', outab='PPNN____P___________'
        // i.e. R,K,H → "P" (positive) and D,E → "N" (negative); f_plus = (R+K+H)/L,
        // f_minus = (D+E)/L. Histidine is counted as positive (verbatim from the source).
        int plusCount = 0, minusCount = 0, cys = 0, pro = 0, gly = 0, polar = 0;
        foreach (char c in window)
        {
            if (c == 'R' || c == 'K' || c == 'H') plusCount++;
            else if (c == 'D' || c == 'E') minusCount++;
            else if (c == 'C') cys++;
            else if (c == 'P') pro++;
            else if (c == 'G') gly++;
            else if (FlavorPolarResidues.Contains(c)) polar++;
        }

        double fPlus = plusCount / length;
        double fMinus = minusCount / length;
        double fcr = fPlus + fMinus;
        double ncpr = Math.Abs(fPlus - fMinus);

        // Strong-charge gate (states.py).
        if (fcr > FlavorChargeThreshold)
        {
            // Polyampholyte: NCPR <= 0.35, or both poles individually strong.
            if (ncpr <= FlavorChargeThreshold ||
                (fMinus > FlavorChargeThreshold && fPlus > FlavorChargeThreshold))
            {
                return DisorderFlavor.Polyampholyte;
            }

            // Polyelectrolytes.
            if (fPlus > FlavorChargeThreshold)
                return DisorderFlavor.PositivePolyelectrolyte;
            if (fMinus > FlavorChargeThreshold)
                return DisorderFlavor.NegativePolyelectrolyte;
        }

        // Weakly charged → composition classes in priority order C → P → G → (LC) → polar.
        if (cys / length >= FlavorEnrichmentThreshold)
            return DisorderFlavor.CysteineRich;
        if (pro / length >= FlavorEnrichmentThreshold)
            return DisorderFlavor.ProlineRich;
        if (gly / length >= FlavorEnrichmentThreshold)
            return DisorderFlavor.GlycineRich;
        if (lowComplexity)
            return DisorderFlavor.LowComplexity;
        if (polar / length >= FlavorEnrichmentThreshold)
            return DisorderFlavor.Polar;

        return DisorderFlavor.WeaklyCharged;
    }

    /// <summary>
    /// Annotates disorder-flavor <b>sub-regions</b> with the full MobiDB-lite 3.0 feature step
    /// (<c>consensus.py:MobidbLiteConsensus.get_region_features</c>, merge = true): per-residue
    /// flavor from a mirrored 7-residue sliding window, per-flavor mathematical morphology
    /// (dilation/erosion, rmax = 5), hierarchical merge, and runs of ≥ 10 residues reported
    /// inside each disordered region.
    /// </summary>
    /// <remarks>
    /// <para>Algorithm (verbatim port of BioComputingUP/MobiDB-lite v3,
    /// <c>mdblib/consensus.py</c> + <c>mdblib/states.py</c>):</para>
    /// <list type="number">
    /// <item>For every residue i, the window of 2n+1 = 7 residues centred on i
    /// (<c>States.tokenize(n = 9 // 2 − 1 = 3)</c>; the termini are padded with the mirror image
    /// of the sequence excluding the terminal residue; for L ≤ 3, n = L − 1) is classified by the
    /// priority PA → PPE → NPE (Das &amp; Pappu charge classes, gate 0.35) → C → P → G
    /// (fraction ≥ 0.32) → low complexity (residue i SEG-masked) → polar {S,T,N,Q} (≥ 0.32);
    /// otherwise no feature.</item>
    /// <item>For each feature code from 8 (polar) down to 1 (PA), the binary track of that feature
    /// undergoes <c>States.math_morphology(rmax = 5)</c> and its positions are written into the
    /// merged track, so higher-priority features overwrite lower ones.</item>
    /// <item>Within each disordered region the merged track is split into runs of identical
    /// feature; runs of ≥ 10 residues are reported (<c>feature_len_thr = 10</c>).</item>
    /// </list>
    /// <para>The MobiDB-lite paper (Necci et al. 2020) describes a "sliding window of nine
    /// residues"; the published v3 code tokenizes with n = 9 // 2 − 1 = 3 (7-residue windows).
    /// Likewise the paper reports sub-regions of "at least nine residues" while the code uses
    /// <c>feature_len_thr = 10</c>. The code is followed here because it produces the MobiDB
    /// annotations.</para>
    /// <para><b>Inputs.</b> MobiDB-lite's own IDRs are the consensus of eight predictors
    /// (<see cref="PredictMobiDbLiteConsensus"/>, which also calls this method); the caller may instead supply the
    /// disordered regions (e.g. the TOP-IDP regions of <see cref="PredictDisorderRegions"/>). When <paramref name="disorderedRegions"/>
    /// is null the whole sequence is annotated (MobiDB-lite <c>--featuresOutsideIdr</c>). The
    /// low-complexity track is MobiDB-lite's <c>seg -x</c> mask (window 12, K1 2.2, K2 2.5); when
    /// <paramref name="lowComplexityMask"/> is null it is computed with
    /// <see cref="PredictLowComplexityRegions"/> at those defaults (SEG, DISORDER-LC-001).</para>
    /// Source: Necci et al. (2020) Bioinformatics 36:5533-5534, PMID 33325498;
    ///   Das &amp; Pappu (2013) PNAS 110:13392-13397, PMID 23901099.
    /// </remarks>
    /// <param name="sequence">Full protein sequence (case-insensitive).</param>
    /// <param name="disorderedRegions">Disordered regions as 0-based inclusive (Start, End); null =
    /// whole sequence.</param>
    /// <param name="lowComplexityMask">Per-residue SEG mask (true = low complexity), same length as
    /// <paramref name="sequence"/>; null = computed with <see cref="PredictLowComplexityRegions"/>.</param>
    /// <param name="release">MobiDB-lite release whose 7-residue windowing is followed: <see cref="MobiDbLiteRelease.V4"/>
    /// (4.0, current <c>main</c>, default) or <see cref="MobiDbLiteRelease.V3"/>; they differ only in the windows of the first
    /// three and last two residues and of sequences shorter than 4 residues.</param>
    /// <returns>Flavor sub-regions (0-based inclusive), ordered by start.</returns>
    /// <exception cref="ArgumentException"><paramref name="sequence"/> is null or empty, or the mask
    /// length differs from the sequence length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A region lies outside the sequence or has End &lt; Start.</exception>
    public static IReadOnlyList<FlavorSubregion> PredictFlavorSubregionsMobiDbLite(
        string sequence,
        IEnumerable<(int Start, int End)>? disorderedRegions = null,
        IReadOnlyList<bool>? lowComplexityMask = null,
        MobiDbLiteRelease release = MobiDbLiteRelease.V4)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        if (!Enum.IsDefined(release))
            throw new ArgumentOutOfRangeException(nameof(release), release, "Unknown MobiDB-lite release.");

        string seq = SequenceCase.ToUpperAscii(sequence);
        int length = seq.Length;

        var regions = disorderedRegions?.ToList() ?? new List<(int Start, int End)> { (0, length - 1) };
        foreach (var (start, end) in regions)
        {
            if (start < 0 || end >= length || end < start)
                throw new ArgumentOutOfRangeException(nameof(disorderedRegions),
                    $"Region ({start}, {end}) is outside [0, {length - 1}] or has End < Start.");
        }

        bool[] lcMask;
        if (lowComplexityMask is null)
        {
            lcMask = new bool[length];
            foreach (var (start, end, _) in PredictLowComplexityRegions(seq))
                for (int i = start; i <= end; i++) lcMask[i] = true;
        }
        else
        {
            if (lowComplexityMask.Count != length)
                throw new ArgumentException("Low-complexity mask length must equal the sequence length.",
                    nameof(lowComplexityMask));
            lcMask = lowComplexityMask.ToArray();
        }

        // 1) Per-residue raw features over mirrored 7-residue windows (states.py:tokenize).
        var raw = new char[length];
        if (release == MobiDbLiteRelease.V3)
        {
            int n = FlavorWindowHalfWidth < length ? FlavorWindowHalfWidth : length - 1;
            string padded = SequenceExtensions.ReverseSequence(seq.Substring(1, n)) + seq + SequenceExtensions.ReverseSequence(seq.Substring(length - n - 1, n));
            for (int i = 0; i < length; i++)
                raw[i] = FlavorCode(ClassifyFlavorWindow(padded.AsSpan(i, 2 * n + 1), lcMask[i]));
        }
        else
        {
            for (int i = 0; i < length; i++)
                raw[i] = FlavorCode(ClassifyFlavorWindow(MobiDbLite4Window(seq, i), lcMask[i]));
        }

        // 2) Per-feature math morphology, merged hierarchically (codes 8 → 1; lower code wins).
        var merged = new char[length];
        Array.Fill(merged, '0');
        for (char code = '8'; code >= '1'; code--)
        {
            var binary = new string(raw.Select(c => c == code ? code : '0').ToArray());
            string morphed = MathMorphology(binary, FlavorMorphologyRmax, code, '0');
            for (int i = 0; i < length; i++)
                if (morphed[i] == code) merged[i] = code;
        }

        // 3) Runs of >= 10 identical features inside each disordered region.
        var result = new List<FlavorSubregion>();
        foreach (var (start, end) in regions)
        {
            int runStart = start;
            for (int i = start; i <= end + 1; i++)
            {
                if (i <= end && merged[i] == merged[runStart])
                    continue;
                if (merged[runStart] != '0' && i - runStart >= FlavorSubregionMinLength)
                    result.Add(new FlavorSubregion(runStart, i - 1, FlavorFromCode(merged[runStart])));
                runStart = i;
            }
        }

        return result.OrderBy(r => r.Start).ToList();
    }

    /// <summary>Release of the MobiDB-lite reference code that <see cref="PredictFlavorSubregionsMobiDbLite"/> follows.</summary>
    public enum MobiDbLiteRelease
    {
        /// <summary>
        /// MobiDB-lite 3.x (<c>BioComputingUP/MobiDB-lite@v3</c>, <c>mdblib/states.py:tokenize</c>): every residue gets its
        /// own centred, mirrored 7-residue window (n = min(3, L − 1)).
        /// </summary>
        V3,
        /// <summary>
        /// MobiDB-lite 4.0 (Mehdiabadi et al. 2025, Bioinformatics 41:btaf297; <c>src/mobidb_lite/consensus.py:_bin(size = 7)</c>,
        /// current <c>main</c>, the default): identical hierarchy, thresholds and morphology, but the windows of the first three
        /// residues are all the window of residue 0 and the last two residues get truncated windows (the code's
        /// <c>x = L − (i + n) + 1</c> mirrors too few residues), and n is not reduced for sequences shorter than 4.
        /// The 4.0 code is followed verbatim because it produces the current MobiDB annotations.
        /// </summary>
        V4
    }

    /// <summary>
    /// MobiDB-lite 4.0 <c>consensus.py:_bin(sequence, size = 7)</c> window of residue <paramref name="i"/>
    /// (n = ⌊(7 − 1) / 2⌋ = 3): <c>i &lt; n</c> → <c>seq[n::-1] + seq[1:n+1]</c> (Python slicing, clamped); <c>i + n &lt; L</c> →
    /// <c>seq[i−n : i+n+1]</c>; otherwise <c>seq[i−n:] + reversed(seq)[1 : x+1]</c> with <c>x = L − (i + n) + 1</c>.
    /// </summary>
    private static string MobiDbLite4Window(string seq, int i)
    {
        const int n = 3;
        int length = seq.Length;
        if (i < n)
        {
            // seq[n::-1]: indices min(n, L-1) down to 0; seq[1:n+1]: indices 1 .. min(n, L-1).
            int top = Math.Min(n, length - 1);
            var sb = new System.Text.StringBuilder();
            for (int k = top; k >= 0; k--) sb.Append(seq[k]);
            for (int k = 1; k <= top; k++) sb.Append(seq[k]);
            return sb.ToString();
        }
        if (i + n < length)
            return seq.Substring(i - n, 2 * n + 1);

        int x = length - (i + n) + 1;
        var tail = new System.Text.StringBuilder(seq.Substring(i - n));
        // reversed(seq)[1 : x+1]; an empty slice for x + 1 <= 1.
        for (int k = 1; k <= x && k < length; k++) tail.Append(seq[length - 1 - k]);
        return tail.ToString();
    }

    /// <summary>
    /// Verbatim port of MobiDB-lite v3 <c>States.math_morphology</c>: dilation then erosion of
    /// the <paramref name="dis"/> state against <paramref name="str"/>, for context sizes 1..rmax.
    /// </summary>
    private static string MathMorphology(string states, int rmax, char dis, char str)
    {
        string disPad = new(dis, rmax), strPad = new(str, rmax);

        // Disorder expansion.
        states = disPad + states + disPad;
        for (int r = 1; r <= rmax; r++)
        {
            string pattern = new string(dis, r) + new string(str, r) + new string(dis, r);
            string replacement = new(dis, 3 * r);
            for (int k = 0; k <= r; k++)
                states = states.Replace(pattern, replacement, StringComparison.Ordinal);
        }

        // Disorder contraction.
        states = strPad + states[rmax..^rmax] + strPad;
        for (int r = 1; r <= rmax; r++)
        {
            string pattern = new string(str, r) + new string(dis, r) + new string(str, r);
            string replacement = new(str, 3 * r);
            for (int k = 0; k <= r; k++)
                states = states.Replace(pattern, replacement, StringComparison.Ordinal);
        }

        return states[rmax..^rmax];
    }

    // MobiDB-lite feature codes (consensus.py: pappu_codes / feature_codes / feature_desc).
    private static char FlavorCode(DisorderFlavor flavor) => flavor switch
    {
        DisorderFlavor.Polyampholyte => '1',
        DisorderFlavor.PositivePolyelectrolyte => '2',
        DisorderFlavor.NegativePolyelectrolyte => '3',
        DisorderFlavor.CysteineRich => '4',
        DisorderFlavor.ProlineRich => '5',
        DisorderFlavor.GlycineRich => '6',
        DisorderFlavor.LowComplexity => '7',
        DisorderFlavor.Polar => '8',
        _ => '0'
    };

    private static DisorderFlavor FlavorFromCode(char code) => code switch
    {
        '1' => DisorderFlavor.Polyampholyte,
        '2' => DisorderFlavor.PositivePolyelectrolyte,
        '3' => DisorderFlavor.NegativePolyelectrolyte,
        '4' => DisorderFlavor.CysteineRich,
        '5' => DisorderFlavor.ProlineRich,
        '6' => DisorderFlavor.GlycineRich,
        '7' => DisorderFlavor.LowComplexity,
        '8' => DisorderFlavor.Polar,
        _ => DisorderFlavor.WeaklyCharged
    };

    #endregion

    #region Specialized Predictions

    /// <summary>
    /// Predicts low-complexity regions in a protein sequence with the SEG algorithm of Wootton &amp; Federhen, exactly as the
    /// original program <c>seg</c> (Debian <c>ncbi-seg</c>) segments it.
    /// </summary>
    /// <remarks>
    /// <para>Algorithm (canonical implementation: <see cref="Seqeron.Genomics.Alignment.BlastSeg.FindSegmentsNcbiSeg"/>):
    /// every window of W residues gets the complexity H = -&#931; p&#7522;&#183;log&#8322;(p&#7522;) over its standard amino acids
    /// (bits/residue); a window with H &#8804; K1 triggers, the raw segment is the contig of windows with H &#8804; K2 around it;
    /// the raw segment is then trimmed to the sub-segment of minimal compositional-state probability P&#8320; (Wootton &amp;
    /// Federhen 1993 eq. 3; at most 100 residues trimmed), the part left of the trimmed segment is searched again, and
    /// overlapping segments are merged (adjacent ones stay separate).</para>
    /// <para>Residues other than the 20 amino acids (X, B, Z, U, O, J, * and any other character) occupy a position but do not
    /// enter the composition, so coordinates always refer to the input (the <c>seg</c> FASTA reader instead deletes characters
    /// outside <c>ACDEFGHIKLMNPQRSTVWY BUXZ * -</c>); windows of the whole input holding '-' are not evaluated.</para>
    /// Source: Wootton &amp; Federhen (1993) Computers &amp; Chemistry 17(2):149-163;
    ///         Wootton &amp; Federhen (1996) Methods Enzymol 266:554-571; <c>seg.c</c>/<c>genwin.c</c> (ncbi-seg 0.0.20000620).
    /// </remarks>
    /// <param name="sequence">Protein sequence (ASCII case-insensitive).</param>
    /// <param name="triggerWindow">Trigger window length W (default 12, at least 1).</param>
    /// <param name="triggerThreshold">Trigger complexity K1 in bits/residue (default 2.2).</param>
    /// <param name="extensionThreshold">Extension complexity K2 in bits/residue (default 2.5); raised to K1 when smaller.</param>
    /// <param name="minLength">Report only segments of at least this length (default 1 = all SEG segments).</param>
    /// <returns>Non-overlapping (Start, End, Type) segments ordered by start, 0-based inclusive coordinates.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="triggerWindow"/> is less than 1.</exception>
    public static IEnumerable<(int Start, int End, string Type)> PredictLowComplexityRegions(
        string sequence,
        int triggerWindow = SegTriggerWindow,
        double triggerThreshold = SegTriggerComplexity,
        double extensionThreshold = SegExtensionComplexity,
        int minLength = 1)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(triggerWindow, 1);
        return PredictLowComplexityRegionsCore(sequence, triggerWindow, triggerThreshold, extensionThreshold, minLength);
    }

    private static IEnumerable<(int Start, int End, string Type)> PredictLowComplexityRegionsCore(
        string sequence, int triggerWindow, double triggerThreshold, double extensionThreshold, int minLength)
    {
        sequence = SequenceCase.ToUpperAscii(sequence);
        var segments = Seqeron.Genomics.Alignment.BlastSeg.FindSegmentsNcbiSeg(
            Seqeron.Genomics.Alignment.BlastCompositionAdjustment.Encode(sequence),
            triggerWindow, triggerThreshold, extensionThreshold);

        foreach (var (start, end) in segments)
        {
            int length = end - start + 1;
            if (length >= minLength)
                yield return (start, end, ClassifyLowComplexityType(sequence, start, length));
        }
    }

    /// <summary>
    /// MoRF order/disorder boundary in the per-residue disorder profile.
    /// A residue with disorder score below this value is treated as predicted ORDER
    /// (part of a "dip"); at or above it is predicted DISORDER.
    /// Source: Cheng/Oldfield et al. "Mining α-helix-forming molecular recognition
    /// features" (PMC2570644): MoRFs are identified as "short regions of order within
    /// longer regions of disorder – or 'dips'" using "the threshold of 0.5".
    /// </summary>
    private const double MoRFOrderThreshold = 0.5;

    /// <summary>
    /// Minimum MoRF length in residues. Source: Mohan et al. (2006) J Mol Biol
    /// 362:1043-1059 — MoRFs are "relatively short (10-70 residues)".
    /// </summary>
    private const int MoRFMinLength = 10;

    /// <summary>
    /// Maximum MoRF length in residues. Source: Mohan et al. (2006) — 10–70 residues.
    /// </summary>
    private const int MoRFMaxLength = 70;

    /// <summary>
    /// Predicts Molecular Recognition Features (MoRFs) in a protein sequence.
    /// A MoRF is a short region of relative <i>order</i> — a downward "dip" in the
    /// per-residue disorder profile (disorder score below <see cref="MoRFOrderThreshold"/>)
    /// — embedded <i>within a longer region of disorder</i> (flanked by predicted disorder
    /// on both sides) whose length lies in the 10–70 residue band. MoRFs undergo a
    /// disorder-to-order transition upon binding a partner protein.
    /// </summary>
    /// <remarks>
    /// Definition (dip-in-disorder): Cheng/Oldfield et al. "Mining α-helix-forming
    /// molecular recognition features" (PMC2570644) — "short regions of order within
    /// longer regions of disorder – or 'dips'", "threshold of 0.5".
    /// Length range 10–70: Mohan et al. (2006) J Mol Biol 362:1043-1059 (PMID 16935303).
    /// Per-residue disorder scores: normalized TOP-IDP scale via
    /// <see cref="PredictDisorder(string, int, double, int)"/> (Campen et al. 2008).
    /// The returned <c>Score</c> is the <b>dip depth</b> below the 0.5 threshold, normalized to
    /// [0,1] as (0.5 − meanDisorderScore) / 0.5 — a monotone rescaling of the mean TOP-IDP score over the dip (named "dip depth"
    /// by Cheng/Oldfield et al.; no probability or calibration is claimed). This is a
    /// dip-in-disorder annotation, not a trained machine-learning predictor.
    /// <para>Declared substitute: Cheng/Oldfield and Mohan 2006 apply the dip criterion to PONDR VL-XT
    /// neural-network profiles (Mohan 2006, Methods "Disorder prediction"); those networks and the
    /// α-MoRF-Pred discriminant are proprietary and not obtainable, so the TOP-IDP profile is used.
    /// For the published, reference-reproducible method use <see cref="PredictMoRFsAnchor2"/> (ANCHOR2).</para>
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="minLength">Minimum MoRF length (default 10, per Mohan 2006).</param>
    /// <param name="maxLength">Maximum MoRF length (default 70, per Mohan 2006).</param>
    /// <returns>Non-overlapping MoRFs ordered by start position; each as
    /// (Start, End inclusive 0-based, Score in [0,1]).</returns>
    public static IEnumerable<(int Start, int End, double Score)> PredictMoRFs(
        string sequence,
        int minLength = MoRFMinLength,
        int maxLength = MoRFMaxLength)
    {
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<(int, int, double)>();

        sequence = SequenceCase.ToUpperAscii(sequence);

        // Per-residue disorder scores (normalized TOP-IDP, higher = more disordered).
        // Uses the unguarded core: MoRFs need only the per-residue scores, not the uncalibrated
        // per-region Confidence that PredictDisorder guards (DISORDER-REGION-001).
        var prediction = ComputeDisorder(sequence, 21, TopIdpCutoff, 5);
        var residues = prediction.ResiduePredictions;

        var morfs = new List<(int Start, int End, double Score)>();

        // Scan for maximal ordered runs (a "dip": disorder score < 0.5).
        int i = 0;
        while (i < residues.Count)
        {
            if (residues[i].DisorderScore >= MoRFOrderThreshold)
            {
                i++;
                continue;
            }

            int start = i;
            double scoreSum = 0;
            while (i < residues.Count && residues[i].DisorderScore < MoRFOrderThreshold)
            {
                scoreSum += residues[i].DisorderScore;
                i++;
            }
            int end = i - 1;
            int length = end - start + 1;

            // Length must lie in the 10–70 residue band (Mohan 2006).
            if (length < minLength || length > maxLength)
                continue;

            // Must be embedded within disorder: flanked by a disordered residue
            // (score ≥ 0.5) on BOTH immediate sides. A dip touching either terminus
            // is not "within a longer region of disorder" (Oldfield 2005 / Mohan 2006).
            bool flankedLeft = start > 0 && residues[start - 1].DisorderScore >= MoRFOrderThreshold;
            bool flankedRight = end < residues.Count - 1 && residues[end + 1].DisorderScore >= MoRFOrderThreshold;
            if (!flankedLeft || !flankedRight)
                continue;

            // Score = dip depth below the 0.5 threshold, normalized to [0,1].
            double meanDisorder = scoreSum / length;
            double score = Math.Max(0.0, Math.Min(1.0, (MoRFOrderThreshold - meanDisorder) / MoRFOrderThreshold));

            morfs.Add((start, end, score));
        }

        return morfs;
    }

    #endregion

    #region ANCHOR2 (IUPred2A) disordered binding regions

    /// <summary>
    /// ANCHOR2 order/binding cut-off: residues with ANCHOR2 probability above 0.5 are predicted to
    /// lie in a disordered binding region. Source: Mészáros, Erdős &amp; Dosztányi (2018) Nucleic Acids
    /// Res 46:W329-W337 (IUPred2A), Table 2 note — "Datasets were evaluated using 0.5 cutoff to
    /// discriminate between disordered binding regions and non-binding residues".
    /// </summary>
    public const double Anchor2BindingCutoff = 0.5;

    // IUPred2 "long" window parameters (IUPred2A iupred2a_lib.py, mode 'long'):
    // neighbourhood 2..100 residues on each side (lc = 1, uc = 100), smoothing half-window wc = 10.
    private const int Iupred2LongLowerCut = 1;
    private const int Iupred2LongUpperCut = 100;
    private const int Iupred2LongSmoothingWindow = 10;

    // IUPred2 "short" (iupred2a_lib.iupred mode 'short'): neighbourhood 2..25, smoothing ±10 with the terminal pad energy -1.26.
    private const int Iupred2ShortUpperCut = 25;
    private const int Iupred2ShortSmoothingWindow = 10;
    private const double Iupred2ShortPadEnergy = -1.26;

    // IUPred2 "glob" (mode 'glob'): long tables, smoothing ±15; domains from the energy profile (> 0.3, join gap < 45, length >= 35).
    private const int Iupred2GlobSmoothingWindow = 15;
    private const double GlobularEnergyThreshold = 0.3;
    private const int GlobularMergeGap = 45;
    private const int GlobularMinLength = 35;

    // IUPred2A new_smoothing=True: second ±15 smoothing of the energy profile (long mode).
    private const int Iupred2NewSmoothingWindow = 15;

    // ANCHOR2 parameters (IUPred2A iupred2a_lib.py anchor2(); identical in IUPred3 iupred3_lib.py and
    // reproducing the live iupred2a.elte.hu server output, see DISORDER-MORF-001 Evidence).
    // Score S_k = (E_gain,k(w1) − E_gain,0) × (I_k(w2) − I_0) — Mészáros 2018, with a correction term
    // and a logistic calibration.
    private const int Anchor2LocalWindow = 41;          // w1: local-sequence half-window
    private const int Anchor2IupredWindow = 30;         // w2: IUPred smoothing half-window
    private const int Anchor2EnergySmoothingWindow = 5; // energy-gain smoothing half-window (applied twice)
    private const double Anchor2ParA = 0.0013;
    private const double Anchor2ParB = 0.26;            // E_gain,0
    private const double Anchor2ParC = 0.43;            // I_0
    private const double Anchor2SigmoidSlope = -22.97968;
    private const double Anchor2SigmoidCentre = 0.0116;

    /// <summary>
    /// Parameter tables of IUPred2 (long) and ANCHOR2 as distributed in the IUPred2A
    /// <c>data/</c> directory (<c>iupred2_long_energy_matrix</c>, <c>long_histogram</c>,
    /// <c>anchor2_energy_matrix</c>, <c>anchor2_interface_comp</c>).
    /// </summary>
    /// <remarks>
    /// The tables are the property of Eötvös Loránd University and are distributed only under the
    /// IUPred2A academic licence (no redistribution, no commercial use), so they are <b>not</b>
    /// bundled with Seqeron. A licensed user loads them from their own IUPred2A installation with
    /// <see cref="LoadFromDirectory(string)"/> or <see cref="Load(TextReader, TextReader, TextReader, TextReader)"/>.
    /// Parsing follows IUPred2A <c>read_matrix</c> / <c>read_histo</c> exactly: matrix lines are
    /// <c>AA1 AA2 value</c>; histogram lines starting with <c>#</c> are skipped, column 2 gives the
    /// energy-bin positions (their minimum and maximum define the range) and the last column the
    /// disorder probability; the bin step is <c>(max − min) / binCount</c>; interface-composition
    /// lines are <c>index AA fraction</c>.
    /// </remarks>
    public sealed class Iupred2aParameters
    {
        internal readonly double[,] IupredLongMatrix;
        internal readonly IupredHistogram LongHistogram;
        internal readonly double[,] Anchor2Matrix;
        internal readonly (char Residue, double Fraction)[] InterfaceComposition;
        /// <summary>IUPred2 "short" energy matrix (null when the short tables were not supplied).</summary>
        internal readonly double[,]? IupredShortMatrix;
        /// <summary>IUPred2 "short" histogram (null when the short tables were not supplied).</summary>
        internal readonly IupredHistogram? ShortHistogram;

        /// <summary>True when the IUPred2 "short" tables (<c>iupred2_short_energy_matrix</c>, <c>short_histogram</c>) are loaded.</summary>
        public bool HasShortTables => IupredShortMatrix is not null && ShortHistogram is not null;

        private Iupred2aParameters(
            double[,] iupredLongMatrix, IupredHistogram longHistogram,
            double[,] anchor2Matrix, (char, double)[] interfaceComposition,
            double[,]? iupredShortMatrix, IupredHistogram? shortHistogram)
        {
            IupredLongMatrix = iupredLongMatrix;
            LongHistogram = longHistogram;
            Anchor2Matrix = anchor2Matrix;
            InterfaceComposition = interfaceComposition;
            IupredShortMatrix = iupredShortMatrix;
            ShortHistogram = shortHistogram;
        }

        /// <summary>
        /// Loads the four IUPred2A parameter tables from readers (formats as in the class remarks).
        /// The "short" tables are not loaded (<see cref="HasShortTables"/> is false); use the six-reader overload for them.
        /// </summary>
        /// <exception cref="ArgumentNullException">Any reader is null.</exception>
        /// <exception cref="FormatException">A line is malformed or the histogram has no bins.</exception>
        public static Iupred2aParameters Load(
            TextReader iupred2LongEnergyMatrix,
            TextReader longHistogram,
            TextReader anchor2EnergyMatrix,
            TextReader anchor2InterfaceComposition) =>
            Load(iupred2LongEnergyMatrix, longHistogram, anchor2EnergyMatrix, anchor2InterfaceComposition, null, null);

        /// <summary>
        /// Loads the four IUPred2A parameter tables plus (optionally) the IUPred2 "short" tables
        /// (<c>iupred2_short_energy_matrix</c>, <c>short_histogram</c>), which <see cref="PredictIupred2Short(string, Iupred2aParameters)"/>
        /// and the IUPred3 short mode need.
        /// </summary>
        /// <exception cref="ArgumentNullException">A required reader is null.</exception>
        /// <exception cref="ArgumentException">Only one of the two short readers is given.</exception>
        /// <exception cref="FormatException">A line is malformed or a histogram has no bins.</exception>
        public static Iupred2aParameters Load(
            TextReader iupred2LongEnergyMatrix,
            TextReader longHistogram,
            TextReader anchor2EnergyMatrix,
            TextReader anchor2InterfaceComposition,
            TextReader? iupred2ShortEnergyMatrix,
            TextReader? shortHistogram)
        {
            ArgumentNullException.ThrowIfNull(iupred2LongEnergyMatrix);
            ArgumentNullException.ThrowIfNull(longHistogram);
            ArgumentNullException.ThrowIfNull(anchor2EnergyMatrix);
            ArgumentNullException.ThrowIfNull(anchor2InterfaceComposition);
            if ((iupred2ShortEnergyMatrix is null) != (shortHistogram is null))
                throw new ArgumentException("The IUPred2 short energy matrix and short histogram must be supplied together.");

            var iupredMatrix = ReadEnergyMatrix(iupred2LongEnergyMatrix);
            var anchorMatrix = ReadEnergyMatrix(anchor2EnergyMatrix);
            var longHisto = ReadHistogram(longHistogram);

            var composition = new List<(char, double)>();
            foreach (var fields in ReadFields(anchor2InterfaceComposition, skipComments: false))
            {
                if (fields.Length < 3 || fields[1].Length != 1)
                    throw new FormatException("ANCHOR2 interface-composition line must be 'index AA fraction'.");
                composition.Add((SequenceCase.ToUpperAscii(fields[1][0]), ParseDouble(fields[2])));
            }

            double[,]? shortMatrix = null;
            IupredHistogram? shortHisto = null;
            if (iupred2ShortEnergyMatrix is not null && shortHistogram is not null)
            {
                shortMatrix = ReadEnergyMatrix(iupred2ShortEnergyMatrix);
                shortHisto = ReadHistogram(shortHistogram);
            }

            return new Iupred2aParameters(iupredMatrix, longHisto, anchorMatrix, composition.ToArray(), shortMatrix, shortHisto);
        }

        /// <summary>
        /// Loads the tables from an IUPred2A <c>data</c> directory (or its parent): files
        /// <c>iupred2_long_energy_matrix</c>, <c>long_histogram</c>, <c>anchor2_energy_matrix</c>,
        /// <c>anchor2_interface_comp</c> and, when present, <c>iupred2_short_energy_matrix</c> and <c>short_histogram</c>.
        /// </summary>
        /// <exception cref="ArgumentException"><paramref name="dataDirectory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A required table file is missing.</exception>
        public static Iupred2aParameters LoadFromDirectory(string dataDirectory)
        {
            ArgumentException.ThrowIfNullOrEmpty(dataDirectory);
            string dir = File.Exists(Path.Combine(dataDirectory, "long_histogram"))
                ? dataDirectory
                : Path.Combine(dataDirectory, "data");
            using var m = new StreamReader(Path.Combine(dir, "iupred2_long_energy_matrix"));
            using var h = new StreamReader(Path.Combine(dir, "long_histogram"));
            using var a = new StreamReader(Path.Combine(dir, "anchor2_energy_matrix"));
            using var c = new StreamReader(Path.Combine(dir, "anchor2_interface_comp"));

            string shortMatrixPath = Path.Combine(dir, "iupred2_short_energy_matrix");
            string shortHistogramPath = Path.Combine(dir, "short_histogram");
            if (File.Exists(shortMatrixPath) && File.Exists(shortHistogramPath))
            {
                using var sm = new StreamReader(shortMatrixPath);
                using var sh = new StreamReader(shortHistogramPath);
                return Load(m, h, a, c, sm, sh);
            }
            return Load(m, h, a, c);
        }

        /// <summary>IUPred2A <c>read_histo</c> result: bin values, position range and step.</summary>
        internal sealed class IupredHistogram
        {
            internal readonly double[] Values;
            internal readonly double Min;
            internal readonly double Max;
            internal readonly double Step;

            internal IupredHistogram(double[] values, double min, double max)
            {
                Values = values;
                Min = min;
                Max = max;
                Step = (max - min) / values.Length;
            }
        }

        private static IupredHistogram ReadHistogram(TextReader reader)
        {
            var histogram = new List<double>();
            double hMin = double.PositiveInfinity, hMax = double.NegativeInfinity;
            foreach (var fields in ReadFields(reader, skipComments: true))
            {
                if (fields.Length < 2)
                    throw new FormatException("IUPred2A histogram line needs at least two columns.");
                double position = ParseDouble(fields[1]);
                if (position < hMin) hMin = position;
                if (position > hMax) hMax = position;
                histogram.Add(ParseDouble(fields[^1]));
            }
            if (histogram.Count == 0)
                throw new FormatException("IUPred2A histogram contains no bins.");
            return new IupredHistogram(histogram.ToArray(), hMin, hMax);
        }

        private static double[,] ReadEnergyMatrix(TextReader reader)
        {
            var matrix = new double[128, 128];
            foreach (var fields in ReadFields(reader, skipComments: false))
            {
                if (fields.Length < 3 || fields[0].Length != 1 || fields[1].Length != 1)
                    throw new FormatException("IUPred2A energy-matrix line must be 'AA1 AA2 value'.");
                char a = SequenceCase.ToUpperAscii(fields[0][0]), b = SequenceCase.ToUpperAscii(fields[1][0]);
                if (a >= 128 || b >= 128)
                    throw new FormatException("IUPred2A energy-matrix residue codes must be ASCII letters.");
                matrix[a, b] = ParseDouble(fields[2]);
            }
            return matrix;
        }

        private static IEnumerable<string[]> ReadFields(TextReader reader, bool skipComments)
        {
            string? line;
            while ((line = reader.ReadLine()) != null)
            {
                if (skipComments && line.StartsWith('#'))
                    continue;
                var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (fields.Length > 0)
                    yield return fields;
            }
        }

        private static double ParseDouble(string s) =>
            double.Parse(s, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture);
    }

    /// <summary>
    /// IUPred2 "long" per-residue disorder probability (Dosztányi et al. 2005, J Mol Biol 347:827 /
    /// Bioinformatics 21:3433; IUPred2A, Mészáros et al. 2018, NAR 46:W329): the pairwise energy of each
    /// residue with the amino-acid composition of its sequence neighbourhood (residues 2–100 positions
    /// away on each side) is estimated from the energy-predictor matrix, averaged over a ±10 window
    /// (truncated at the termini) and converted to a disorder probability with the IUPred2A histogram.
    /// </summary>
    /// <remarks>
    /// Faithful to IUPred2A <c>iupred2a_lib.iupred(seq, 'long')</c>: the input is upper-cased (as the
    /// IUPred2A server does since 2018-07-13); characters without a matrix entry contribute 0 energy but
    /// count in the neighbourhood composition denominator. Energies ≤ min + 2·step map to 1, ≥ max − 2·step
    /// to 0, otherwise to <c>histogram[⌊(E − min)·(1/step)⌋]</c>.
    /// Cross-checked against the live iupred2a.elte.hu server (TP53 P04637, 393 residues, max |Δ| ≤ 5e-5 =
    /// the server's 4-decimal rounding).
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables (licensed, user-supplied).</param>
    /// <returns>Per-residue disorder probability in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double[] PredictIupred2Long(string sequence, Iupred2aParameters parameters) =>
        PredictIupred2Long(sequence, parameters, newSmoothing: false);

    /// <summary>
    /// IUPred2 "long" with the optional second energy smoothing of IUPred2A
    /// (<c>iupred(seq, 'long', new_smoothing=True)</c>: the ±10-smoothed energy is smoothed once more over ±15
    /// before the histogram lookup). <paramref name="newSmoothing"/> = false is the default method.
    /// </summary>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables (licensed, user-supplied).</param>
    /// <param name="newSmoothing">Apply the extra ±15 energy smoothing (IUPred2A <c>new_smoothing</c>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double[] PredictIupred2Long(string sequence, Iupred2aParameters parameters, bool newSmoothing)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        return IupredScores(SequenceCase.ToUpperAscii(sequence), IupredMode.Long, parameters, newSmoothing, out _);
    }

    /// <summary>
    /// IUPred2 "short" per-residue disorder probability — the variant for short disordered regions (e.g. missing
    /// residues in X-ray structures): neighbourhood 2–25 positions away on each side, smoothing half-window ±10 where
    /// positions beyond the termini contribute the constant energy −1.26 (IUPred2A <c>iupred(seq, 'short')</c>),
    /// "short" energy matrix and histogram.
    /// </summary>
    /// <remarks>Port of <c>iupred2a_lib.iupred(seq, 'short')</c>; needs the licensed <c>iupred2_short_energy_matrix</c> and
    /// <c>short_histogram</c> tables (<see cref="Iupred2aParameters.HasShortTables"/>). Note that the terminal padding makes the
    /// short profile lower (more ordered) at the termini than the plain truncated average of the long variant.</remarks>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables including the short tables.</param>
    /// <returns>Per-residue disorder probability in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="InvalidOperationException">The short tables were not loaded.</exception>
    public static double[] PredictIupred2Short(string sequence, Iupred2aParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        RequireShortTables(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        return IupredScores(SequenceCase.ToUpperAscii(sequence), IupredMode.Short, parameters, false, out _);
    }

    /// <summary>
    /// IUPred2 "glob" mode: the long-variant energy profile with a ±15 smoothing window (disorder probability per residue,
    /// as the long histogram gives it) together with the predicted <b>globular domains</b> — runs of smoothed energy &gt; 0.3,
    /// runs separated by fewer than 45 positions joined, and joined runs of at least 35 residues kept
    /// (IUPred2A <c>iupred(seq, 'glob')</c>).
    /// </summary>
    /// <remarks>Port of the globular-domain branch of <c>iupred2a_lib.iupred</c>; the domain list is the library's
    /// <c>mgr</c> (the lib's text output reports it 1-based, here 0-based inclusive).</remarks>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty result.</param>
    /// <param name="parameters">IUPred2A tables (licensed, user-supplied).</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static IupredGlobResult PredictIupred2Glob(string sequence, Iupred2aParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            return new IupredGlobResult(Array.Empty<double>(), Array.Empty<GlobularDomain>());
        var scores = IupredScores(SequenceCase.ToUpperAscii(sequence), IupredMode.Glob, parameters, false, out var weighted);
        return new IupredGlobResult(scores, FindGlobularDomains(weighted));
    }

    private enum IupredMode { Long, Short, Glob }

    private static void RequireShortTables(Iupred2aParameters p)
    {
        if (!p.HasShortTables)
            throw new InvalidOperationException(
                "The IUPred2 short energy matrix and short histogram are not loaded " +
                "(Iupred2aParameters.Load with the six-reader overload, or a data directory containing " +
                "iupred2_short_energy_matrix and short_histogram).");
    }

    /// <summary>IUPred2A <c>iupred()</c>: neighbourhood energy → smoothing → histogram score (no IUPred3 post-smoothing).</summary>
    private static double[] IupredScores(
        string seq, IupredMode mode, Iupred2aParameters p, bool newSmoothing, out double[] weighted)
    {
        int n = seq.Length;
        int lc = Iupred2LongLowerCut;
        int uc = mode == IupredMode.Short ? Iupred2ShortUpperCut : Iupred2LongUpperCut;
        int wc = mode switch
        {
            IupredMode.Short => Iupred2ShortSmoothingWindow,
            IupredMode.Glob => Iupred2GlobSmoothingWindow,
            _ => Iupred2LongSmoothingWindow
        };
        double[,] matrix;
        Iupred2aParameters.IupredHistogram histogram;
        if (mode == IupredMode.Short)
        {
            RequireShortTables(p);
            matrix = p.IupredShortMatrix!;
            histogram = p.ShortHistogram!;
        }
        else
        {
            matrix = p.IupredLongMatrix;
            histogram = p.LongHistogram;
        }

        var energy = new double[n];
        for (int i = 0; i < n; i++)
            energy[i] = NeighbourhoodEnergy(seq, i, lc, uc, matrix);

        if (mode == IupredMode.Short)
        {
            // iupred2a_lib: positions outside the sequence contribute the constant -1.26; divisor 2*wc+1 everywhere.
            weighted = new double[n];
            for (int i = 0; i < n; i++)
            {
                double sum = 0;
                for (int j = i - wc; j <= i + wc; j++)
                    sum += (j < 0 || j >= n) ? Iupred2ShortPadEnergy : energy[j];
                weighted[i] = sum / (2 * wc + 1);
            }
        }
        else
        {
            weighted = SmoothIupred(energy, wc);
            if (newSmoothing)
                weighted = SmoothIupred(weighted, Iupred2NewSmoothingWindow);
        }

        var scores = new double[n];
        double lowLimit = histogram.Min + 2 * histogram.Step;
        double highLimit = histogram.Max - 2 * histogram.Step;
        double inverseStep = 1 / histogram.Step;
        for (int i = 0; i < n; i++)
        {
            double v = weighted[i];
            if (v <= lowLimit)
                scores[i] = 1;
            else if (v >= highLimit)
                scores[i] = 0;
            else
                scores[i] = histogram.Values[(int)((v - histogram.Min) * inverseStep)];
        }
        return scores;
    }

    private static double[] Iupred2LongCore(string seq, Iupred2aParameters p) =>
        IupredScores(seq, IupredMode.Long, p, false, out _);

    /// <summary>
    /// Globular domains of IUPred2A <c>iupred(seq, 'glob')</c> from the smoothed energy profile: runs &gt; 0.3, merge of runs
    /// separated by &lt; 45 positions, keep merged runs of ≥ 35 residues (verbatim control flow of the library, including
    /// its handling of the merge cursor <c>kk</c>).
    /// </summary>
    private static IReadOnlyList<GlobularDomain> FindGlobularDomains(double[] weighted)
    {
        var gr = new List<(int Begin, int End)>();
        bool inGr = false;
        int beg = 0, end = 0;
        for (int idx = 0; idx < weighted.Length; idx++)
        {
            double val = weighted[idx];
            if (inGr && val <= GlobularEnergyThreshold)
            {
                gr.Add((beg, end));
                inGr = false;
            }
            else if (inGr)
            {
                end++;
            }
            if (val > GlobularEnergyThreshold && !inGr)
            {
                beg = idx;
                end = idx;
                inGr = true;
            }
        }
        if (inGr)
            gr.Add((beg, end));

        var merged = new List<GlobularDomain>();
        int k = 0, kk = 1, nr = gr.Count;
        if (nr > 0)
        {
            beg = gr[0].Begin;
            end = gr[0].End;
        }
        while (k < nr)
        {
            if (kk < nr && gr[kk].Begin - end < GlobularMergeGap)
            {
                beg = gr[k].Begin;
                end = gr[kk].End;
                kk++;
            }
            else if (end - beg + 1 < GlobularMinLength)
            {
                k++;
                if (k < nr)
                {
                    beg = gr[k].Begin;
                    end = gr[k].End;
                }
            }
            else
            {
                merged.Add(new GlobularDomain(beg, end));
                k = kk;
                kk++;
                if (k < nr)
                {
                    beg = gr[k].Begin;
                    end = gr[k].End;
                }
            }
        }
        return merged;
    }

    /// <summary>
    /// ANCHOR2 per-residue probability of belonging to a disordered binding region
    /// (Mészáros, Erdős &amp; Dosztányi 2018, NAR 46:W329-W337; ANCHOR: Mészáros et al. 2009,
    /// PLoS Comput Biol 5:e1000376, Dosztányi et al. 2009, Bioinformatics 25:2745).
    /// </summary>
    /// <remarks>
    /// <para>Score S_k = (E_gain,k(w1) − E_gain,0) × (I_k(w2) − I_0) (Mészáros 2018), where E_gain is the
    /// energy gained by interacting with a globular-protein interface (ANCHOR2 energy matrix against the
    /// interface composition) instead of the local sequence environment (residues 2–41 positions away),
    /// smoothed twice over ±5; I_k is the IUPred2 long score averaged over ±30. As in the reference
    /// implementation, a sign flip applies when both factors are below their offsets, a correction
    /// <c>a/(I − I_0) + E_gain,0</c> is added when I &gt; I_0 − a/E_gain,0 and E_gain &lt; 0, and the result is
    /// calibrated with the logistic 1/(1 + e^(−22.97968·(S − 0.0116))); w1 = 41, w2 = 30, a = 0.0013,
    /// E_gain,0 = 0.26, I_0 = 0.43.</para>
    /// <para>Port of IUPred2A <c>iupred2a_lib.anchor2</c> (also IUPred3 <c>iupred3_lib.anchor2</c>);
    /// reproduces the live iupred2a.elte.hu ANCHOR2 output for TP53 (P04637) to within the server's
    /// 4-decimal rounding (max |Δ| ≤ 5e-5 over 393 residues).</para>
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables (licensed, user-supplied).</param>
    /// <returns>Per-residue ANCHOR2 probability in (0, 1).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double[] PredictAnchor2(string sequence, Iupred2aParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        string seq = SequenceCase.ToUpperAscii(sequence);
        int n = seq.Length;

        var iupred = SmoothIupred(Iupred2LongCore(seq, parameters), Anchor2IupredWindow);

        var gain = new double[n];
        for (int i = 0; i < n; i++)
        {
            double local = NeighbourhoodEnergy(seq, i, 1, Anchor2LocalWindow, parameters.Anchor2Matrix);
            double interfaceEnergy = 0;
            char r = seq[i];
            if (r < 128)
                foreach (var (aa, fraction) in parameters.InterfaceComposition)
                    if (aa < 128)
                        interfaceEnergy += parameters.Anchor2Matrix[r, aa] * fraction;
            gain[i] = local - interfaceEnergy;
        }
        gain = SmoothIupred(SmoothIupred(gain, Anchor2EnergySmoothingWindow), Anchor2EnergySmoothingWindow);

        double iupredLimit = Anchor2ParC - (Anchor2ParA / Anchor2ParB);
        var scores = new double[n];
        for (int i = 0; i < n; i++)
        {
            double sign = 1;
            if (gain[i] < Anchor2ParB && iupred[i] < Anchor2ParC)
                sign = -1;
            double corr = 0;
            if (iupred[i] > iupredLimit && gain[i] < 0)
                corr = (Anchor2ParA / (iupred[i] - Anchor2ParC)) + Anchor2ParB;
            double s = sign * (gain[i] + corr - Anchor2ParB) * (iupred[i] - Anchor2ParC);
            scores[i] = 1 / (1 + Math.Pow(Math.E, Anchor2SigmoidSlope * (s - Anchor2SigmoidCentre)));
        }
        return scores;
    }

    /// <summary>
    /// Predicts disordered binding regions (MoRF-like segments) with ANCHOR2: maximal runs of residues
    /// whose ANCHOR2 probability exceeds <see cref="Anchor2BindingCutoff"/> (0.5, Mészáros 2018).
    /// </summary>
    /// <remarks>
    /// Published-method alternative to the TOP-IDP dip heuristic <see cref="PredictMoRFs"/>. ANCHOR2 has
    /// no published region-length filter, so <paramref name="minLength"/> defaults to 1 (every run is
    /// reported). <c>Score</c> is the mean ANCHOR2 probability over the run.
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="parameters">IUPred2A tables (licensed, user-supplied).</param>
    /// <param name="minLength">Minimum reported run length (default 1).</param>
    /// <returns>Regions ordered by start: (Start, End inclusive 0-based, mean ANCHOR2 score).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minLength"/> &lt; 1.</exception>
    public static IReadOnlyList<(int Start, int End, double Score)> PredictMoRFsAnchor2(
        string sequence, Iupred2aParameters parameters, int minLength = 1)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        var scores = PredictAnchor2(sequence, parameters);
        var regions = new List<(int Start, int End, double Score)>();
        int i = 0;
        while (i < scores.Length)
        {
            if (scores[i] <= Anchor2BindingCutoff)
            {
                i++;
                continue;
            }
            int start = i;
            double sum = 0;
            while (i < scores.Length && scores[i] > Anchor2BindingCutoff)
                sum += scores[i++];
            int length = i - start;
            if (length >= minLength)
                regions.Add((start, i - 1, sum / length));
        }
        return regions;
    }

    /// <summary>
    /// IUPred2A <c>aa_freq</c> + energy sum: Σ_aa M[seq[i], aa] · f(aa) over the composition of
    /// seq[max(0, i − upper) .. max(0, i − lower)) ++ seq[i + lower + 1 .. i + upper], summed in order of
    /// first occurrence (as the Python dict) so the result is bit-compatible with the reference.
    /// </summary>
    private static double NeighbourhoodEnergy(string seq, int i, int lower, int upper, double[,] matrix)
    {
        int n = seq.Length;
        int leftStart = Math.Max(0, i - upper), leftEnd = Math.Max(0, i - lower);
        int rightStart = Math.Min(n, i + lower + 1), rightEnd = Math.Min(n, i + upper + 1);
        int total = (leftEnd - leftStart) + Math.Max(0, rightEnd - rightStart);
        if (total == 0)
            return 0;

        Span<int> counts = stackalloc int[128];
        Span<char> order = stackalloc char[128];
        int distinct = 0;
        for (int pass = 0; pass < 2; pass++)
        {
            int from = pass == 0 ? leftStart : rightStart, to = pass == 0 ? leftEnd : rightEnd;
            for (int k = from; k < to; k++)
            {
                char c = seq[k];
                if (c >= 128) continue; // no matrix entry → contributes exactly 0 (counted in total)
                if (counts[c]++ == 0) order[distinct++] = c;
            }
        }

        char r = seq[i];
        if (r >= 128)
            return 0;
        double energy = 0;
        for (int k = 0; k < distinct; k++)
        {
            char c = order[k];
            energy += matrix[r, c] * ((double)counts[c] / total);
        }
        return energy;
    }

    /// <summary>IUPred2A <c>smooth</c>: mean over [max(0, i − w), min(n, i + w + 1)).</summary>
    private static double[] SmoothIupred(double[] values, int window)
    {
        int n = values.Length;
        var result = new double[n];
        for (int i = 0; i < n; i++)
        {
            int from = Math.Max(0, i - window), to = Math.Min(n, i + window + 1);
            double sum = 0;
            for (int k = from; k < to; k++) sum += values[k];
            result[i] = sum / (to - from);
        }
        return result;
    }

    #endregion

    #region IUPred3

    /// <summary>IUPred3 prediction type (<c>iupred3_lib.iupred(seq, mode)</c>).</summary>
    public enum Iupred3Mode
    {
        /// <summary>Long disordered regions (default).</summary>
        Long,
        /// <summary>Short disordered regions.</summary>
        Short,
        /// <summary>Globular-domain mode (profile as long; domains via <see cref="PredictIupred3Glob"/>).</summary>
        Glob
    }

    /// <summary>IUPred3 output smoothing (<c>iupred3_lib.iupred(..., smoothing)</c>).</summary>
    public enum Iupred3Smoothing
    {
        /// <summary>No post-smoothing (the setting ANCHOR2 uses).</summary>
        None,
        /// <summary>Savitzky–Golay filter, window 19, polynomial order 5 (<c>scipy.signal.savgol_filter(x, 19, 5)</c>; library default).</summary>
        Medium,
        /// <summary>Moving average over ±11 residues (<c>smooth(scores, 11)</c>).</summary>
        Strong
    }

    private const int Iupred3SavgolWindow = 19;
    private const int Iupred3SavgolOrder = 5;
    private const int Iupred3StrongWindow = 11;

    // iupred3_lib.get_redox_regions thresholds.
    private const double RedoxOpeningScore = 0.5;
    private const double RedoxOpeningGain = 0.3;
    private const double RedoxRegionGain = 0.15;
    private const double RedoxRegionScore = 0.35;
    private const int RedoxMinSpan = 14;
    private const int RedoxMinOpenings = 2;
    private const int RedoxMergeGap = 10;

    /// <summary>
    /// IUPred3 per-residue disorder probability (Erdős &amp; Dosztányi 2021, NAR 49:W297-W303): the IUPred2 long/short
    /// energy-estimation predictor followed by an output smoothing (default Savitzky–Golay 19/5).
    /// </summary>
    /// <remarks>
    /// Port of <c>iupred3_lib.iupred(seq, mode, smoothing)</c>, which shares the IUPred2A tables
    /// (<see cref="Iupred2aParameters"/>). <see cref="Iupred3Smoothing.Medium"/> is <c>scipy.signal.savgol_filter(x, 19, 5)</c>
    /// with scipy's default <c>mode='interp'</c> (interior: least-squares polynomial value at the window centre; the 9
    /// outermost values on each side from one degree-5 fit of the first/last 19 points); like scipy it needs ≥ 19 residues.
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables (the short mode also needs the short tables).</param>
    /// <param name="mode">Long (default), short or glob profile.</param>
    /// <param name="smoothing">Post-smoothing of the probabilities (default <see cref="Iupred3Smoothing.Medium"/>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="InvalidOperationException"><see cref="Iupred3Mode.Short"/> without the short tables.</exception>
    /// <exception cref="ArgumentException">Medium smoothing with fewer than 19 residues (scipy raises ValueError).</exception>
    public static double[] PredictIupred3(
        string sequence, Iupred2aParameters parameters,
        Iupred3Mode mode = Iupred3Mode.Long, Iupred3Smoothing smoothing = Iupred3Smoothing.Medium)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (!Enum.IsDefined(mode))
            throw new ArgumentOutOfRangeException(nameof(mode), mode, "Unknown IUPred3 mode.");
        if (!Enum.IsDefined(smoothing))
            throw new ArgumentOutOfRangeException(nameof(smoothing), smoothing, "Unknown IUPred3 smoothing.");
        if (mode == Iupred3Mode.Short)
            RequireShortTables(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        var scores = IupredScores(SequenceCase.ToUpperAscii(sequence), ToIupredMode(mode), parameters, false, out _);
        return ApplyIupred3Smoothing(scores, smoothing);
    }

    /// <summary>
    /// IUPred3 "glob" mode: smoothed IUPred probabilities together with the predicted globular domains
    /// (domains come from the energy profile, before the output smoothing, as in <c>iupred3_lib</c>).
    /// </summary>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty result.</param>
    /// <param name="parameters">IUPred2A tables.</param>
    /// <param name="smoothing">Post-smoothing of the probabilities (default Savitzky–Golay 19/5).</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentException">Medium smoothing with fewer than 19 residues.</exception>
    public static IupredGlobResult PredictIupred3Glob(
        string sequence, Iupred2aParameters parameters, Iupred3Smoothing smoothing = Iupred3Smoothing.Medium)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (!Enum.IsDefined(smoothing))
            throw new ArgumentOutOfRangeException(nameof(smoothing), smoothing, "Unknown IUPred3 smoothing.");
        if (string.IsNullOrEmpty(sequence))
            return new IupredGlobResult(Array.Empty<double>(), Array.Empty<GlobularDomain>());
        var scores = IupredScores(SequenceCase.ToUpperAscii(sequence), IupredMode.Glob, parameters, false, out var weighted);
        return new IupredGlobResult(ApplyIupred3Smoothing(scores, smoothing), FindGlobularDomains(weighted));
    }

    /// <summary>
    /// IUPred3 redox-state profile (<c>iupred3_lib.iupred_redox</c>): the default IUPred3 long prediction of the sequence with
    /// every cysteine replaced by serine, i.e. the disorder expected when all cysteines are reduced.
    /// </summary>
    /// <param name="sequence">Protein sequence (case-insensitive). Null/empty → empty array.</param>
    /// <param name="parameters">IUPred2A tables.</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double[] PredictIupred3Redox(string sequence, Iupred2aParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        return PredictIupred3(SequenceCase.ToUpperAscii(sequence).Replace('C', 'S'), parameters);
    }

    /// <summary>
    /// Redox-sensitive regions (<c>iupred3_lib.get_redox_regions</c>): residues where the reduced-state profile exceeds the
    /// native profile by &gt; 0.15 with reduced score ≥ 0.35, kept when the span exceeds 14 residues and contains more than 2
    /// "opening" positions (reduced &gt; 0.5 &gt; native and difference &gt; 0.3); regions &lt; 10 residues apart are joined.
    /// </summary>
    /// <param name="redoxProfile">Output of <see cref="PredictIupred3Redox"/>.</param>
    /// <param name="iupredProfile">Default <see cref="PredictIupred3"/> profile of the same sequence.</param>
    /// <returns>0-based inclusive (Start, End) regions in order of start.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The profiles differ in length.</exception>
    public static IReadOnlyList<(int Start, int End)> FindIupred3RedoxRegions(
        IReadOnlyList<double> redoxProfile, IReadOnlyList<double> iupredProfile)
    {
        ArgumentNullException.ThrowIfNull(redoxProfile);
        ArgumentNullException.ThrowIfNull(iupredProfile);
        if (redoxProfile.Count != iupredProfile.Count)
            throw new ArgumentException("The redox and IUPred profiles must have the same length.");

        var opening = new HashSet<int>();
        for (int idx = 0; idx < redoxProfile.Count; idx++)
        {
            double redox = redoxProfile[idx], native = iupredProfile[idx];
            if (redox > RedoxOpeningScore && RedoxOpeningScore > native && redox - native > RedoxOpeningGain)
                opening.Add(idx);
        }

        // Python dict semantics: insertion-ordered, a repeated key overwrites its value.
        var starts = new List<int>();
        var ends = new Dictionary<int, int>();
        void Put(int s, int e)
        {
            if (!ends.ContainsKey(s)) starts.Add(s);
            ends[s] = e;
        }

        bool trigger = false;
        int start = 0, end = 0, counter = 0;
        for (int idx = 0; idx < redoxProfile.Count; idx++)
        {
            double redox = redoxProfile[idx];
            if (redox - iupredProfile[idx] > RedoxRegionGain && redox >= RedoxRegionScore)
            {
                if (!trigger)
                {
                    start = idx;
                    trigger = true;
                }
                if (opening.Contains(idx))
                    counter++;
                end = idx;
            }
            else
            {
                trigger = false;
                if (end - start > RedoxMinSpan && counter > RedoxMinOpenings)
                    Put(start, end);
                counter = 0;
            }
        }
        if (end - start > RedoxMinSpan && counter > RedoxMinOpenings)
            Put(start, end);

        // Combine close regions: the library loops over dict items while overwriting the current key's end.
        var deletable = new List<int>();
        foreach (int outerStart in starts.ToList())
        {
            int outerEnd = ends[outerStart];
            foreach (int innerStart in starts.ToList())
            {
                if (outerStart != innerStart && innerStart - outerEnd < RedoxMergeGap && innerStart > outerStart)
                {
                    ends[outerStart] = ends[innerStart];
                    deletable.Add(innerStart);
                }
            }
        }
        foreach (int s in deletable)
        {
            ends.Remove(s);
            starts.Remove(s);
        }
        return starts.Select(s => (s, ends[s])).ToList();
    }

    /// <summary>Convenience: redox-sensitive regions of a sequence (reduced profile vs default IUPred3 profile).</summary>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="parameters">IUPred2A tables.</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentException">Fewer than 19 residues (Savitzky–Golay smoothing).</exception>
    public static IReadOnlyList<(int Start, int End)> PredictIupred3RedoxRegions(string sequence, Iupred2aParameters parameters) =>
        FindIupred3RedoxRegions(PredictIupred3Redox(sequence, parameters), PredictIupred3(sequence, parameters));

    private static IupredMode ToIupredMode(Iupred3Mode mode) => mode switch
    {
        Iupred3Mode.Short => IupredMode.Short,
        Iupred3Mode.Glob => IupredMode.Glob,
        _ => IupredMode.Long
    };

    private static double[] ApplyIupred3Smoothing(double[] scores, Iupred3Smoothing smoothing) => smoothing switch
    {
        Iupred3Smoothing.Medium => SavitzkyGolay(scores, Iupred3SavgolWindow, Iupred3SavgolOrder),
        Iupred3Smoothing.Strong => SmoothIupred(scores, Iupred3StrongWindow),
        _ => scores
    };

    // Hat matrices of the least-squares polynomial fit over a window, keyed by (window, order).
    private static readonly System.Collections.Concurrent.ConcurrentDictionary<(int, int), double[,]> SavgolHatCache = new();

    /// <summary>
    /// <c>scipy.signal.savgol_filter(x, window, order)</c> with the default <c>mode='interp'</c> and <c>deriv=0</c>:
    /// the fitted polynomial value at the centre of each full window, and for the half-window at each end the value of one
    /// polynomial fitted to the first / last <paramref name="window"/> points.
    /// </summary>
    private static double[] SavitzkyGolay(double[] x, int window, int order)
    {
        int n = x.Length;
        if (n < window)
            throw new ArgumentException(
                $"Savitzky–Golay smoothing (IUPred3 'medium') needs at least {window} residues, got {n} " +
                "(scipy: 'window_length must be less than or equal to the size of x').", nameof(x));

        var hat = SavgolHatCache.GetOrAdd((window, order), key => BuildPolynomialHatMatrix(key.Item1, key.Item2));
        int half = window / 2;
        var y = new double[n];
        for (int i = half; i < n - half; i++)
        {
            double sum = 0;
            for (int k = 0; k < window; k++)
                sum += hat[half, k] * x[i - half + k];
            y[i] = sum;
        }
        for (int i = 0; i < half; i++)
        {
            double left = 0, right = 0;
            for (int k = 0; k < window; k++)
            {
                left += hat[i, k] * x[k];
                right += hat[window - half + i, k] * x[n - window + k];
            }
            y[i] = left;
            y[n - half + i] = right;
        }
        return y;
    }

    /// <summary>
    /// Projection matrix H = Q·Qᵀ of the least-squares polynomial fit of degree <paramref name="order"/> to
    /// <paramref name="window"/> equally spaced points (row i = coefficients of the fitted value at point i); Q from a
    /// twice-orthogonalised Gram–Schmidt of the scaled Vandermonde matrix.
    /// </summary>
    private static double[,] BuildPolynomialHatMatrix(int window, int order)
    {
        int cols = order + 1;
        var q = new double[window, cols];
        double centre = (window - 1) / 2.0;
        for (int i = 0; i < window; i++)
        {
            double t = (i - centre) / centre;
            double power = 1;
            for (int j = 0; j < cols; j++)
            {
                q[i, j] = power;
                power *= t;
            }
        }
        for (int j = 0; j < cols; j++)
        {
            for (int pass = 0; pass < 2; pass++)
            {
                for (int m = 0; m < j; m++)
                {
                    double dot = 0;
                    for (int i = 0; i < window; i++) dot += q[i, j] * q[i, m];
                    for (int i = 0; i < window; i++) q[i, j] -= dot * q[i, m];
                }
            }
            double norm = 0;
            for (int i = 0; i < window; i++) norm += q[i, j] * q[i, j];
            norm = Math.Sqrt(norm);
            for (int i = 0; i < window; i++) q[i, j] /= norm;
        }
        var hat = new double[window, window];
        for (int i = 0; i < window; i++)
            for (int k = 0; k < window; k++)
            {
                double sum = 0;
                for (int j = 0; j < cols; j++) sum += q[i, j] * q[k, j];
                hat[i, k] = sum;
            }
        return hat;
    }

    #endregion

    #region Utility Methods

    /// <summary>
    /// Gets the raw (unnormalized) TOP-IDP disorder propensity of an amino acid —
    /// Campen et al. (2008), Table 2: W = −0.884 (most order-promoting) … P = 0.987.
    /// </summary>
    /// <remarks>
    /// Case-insensitive for ASCII letters. The paper defines values for the 20 standard residues
    /// only; every other character returns 0, which is a placeholder and not a scale value
    /// (use <see cref="DisorderPromotingAminoAcids"/> and its sibling lists to test whether a
    /// residue is one of the 20).
    /// </remarks>
    public static double GetDisorderPropensity(char aminoAcid)
    {
        return DisorderPropensity.GetValueOrDefault(SequenceCase.ToUpperAscii(aminoAcid), 0);
    }

    /// <summary>
    /// Checks if amino acid is disorder-promoting per Dunker et al. (2001).
    /// Returns true for {A, R, G, Q, S, P, E, K}.
    /// Returns false for order-promoting {W, C, F, I, Y, V, L, N}
    /// and ambiguous {H, M, T, D} residues.
    /// </summary>
    public static bool IsDisorderPromoting(char aminoAcid)
    {
        return DisorderPromotingSet.Contains(SequenceCase.ToUpperAscii(aminoAcid));
    }

    /// <summary>
    /// Gets list of disorder-promoting amino acids — Dunker et al. (2001).
    /// {A, E, G, K, P, Q, R, S}
    /// </summary>
    public static IReadOnlyList<char> DisorderPromotingAminoAcids => CachedDisorderPromoting;

    /// <summary>
    /// Gets list of order-promoting amino acids — Dunker et al. (2001).
    /// {C, F, I, L, N, V, W, Y}
    /// </summary>
    public static IReadOnlyList<char> OrderPromotingAminoAcids => CachedOrderPromoting;

    /// <summary>
    /// Gets list of ambiguous amino acids — Dunker et al. (2001).
    /// {D, H, M, T} — neither clearly disorder-promoting nor order-promoting.
    /// </summary>
    public static IReadOnlyList<char> AmbiguousAminoAcids => CachedAmbiguous;

    /// <summary>
    /// Calculates mean Kyte-Doolittle hydropathy for a sequence.
    /// Source: Kyte &amp; Doolittle (1982) J Mol Biol 157:105-132.
    /// </summary>
    /// <remarks>
    /// Delegates to the canonical GRAVY implementation
    /// <see cref="SequenceStatistics.CalculateHydrophobicity(string)"/> (same Kyte-Doolittle
    /// table as Biopython <c>Bio.SeqUtils.ProtParamData.kd</c>): case-insensitive, residues
    /// outside the 20 standard amino acids are skipped, and 0 is returned for null/empty input
    /// or when no standard residue is present.
    /// </remarks>
    public static double CalculateHydropathy(string sequence) =>
        SequenceStatistics.CalculateHydrophobicity(sequence);

    #endregion
}
