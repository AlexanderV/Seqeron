namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region ctDNA analysis (ONCO-CTDNA-001)

    /// <summary>
    /// Computes the probability of detecting at least one circulating-tumor-DNA (ctDNA) molecule in a
    /// plasma cfDNA sample under the Poisson sampling model. With <paramref name="genomeEquivalents"/> n
    /// sequenced haploid genome equivalents, mutant allele fraction <paramref name="mutantAlleleFraction"/> d,
    /// and <paramref name="reporterCount"/> k independent tumour reporters, the expected number of mutant
    /// molecules is λ = n·d·k and the detection probability is
    /// <code>
    /// p = 1 − e^(−n·d·k)
    /// </code>
    /// Source: US Patent 11,085,084 B2 ("the probability of observing a single tumor reporter in cfDNA
    /// follows a Poisson distribution with mean λ = n × d … x = 1 − e^(−nd) … for k independent reporters
    /// p = 1 − e^(−ndk)"); Avanzini et al. (2020), <i>Science Advances</i> 6(50):eabc4308.
    /// </summary>
    /// <param name="genomeEquivalents">Number of sequenced haploid genome equivalents n (≥ 0).</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d ∈ [0, 1] (the ctDNA detection-limit fraction).</param>
    /// <param name="reporterCount">Number of independent tumour reporters k (≥ 1). Default 1.</param>
    /// <returns>Detection probability p = 1 − e^(−n·d·k) ∈ [0, 1].</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="genomeEquivalents"/> &lt; 0, <paramref name="mutantAlleleFraction"/> ∉ [0, 1] or not finite,
    /// or <paramref name="reporterCount"/> &lt; 1.
    /// </exception>
    public static double CtDnaDetectionProbability(
        int genomeEquivalents, double mutantAlleleFraction, int reporterCount = 1)
    {
        // λ = n·d·k (validated there); p = 1 − e^(−λ). λ = 0 ⇒ p = 0; large λ ⇒ p → 1 (never exceeds 1).
        double lambda = ExpectedMutantMolecules(genomeEquivalents, mutantAlleleFraction, reporterCount);
        return PoissonProbabilityAtLeastOne(lambda);
    }

    /// <summary>
    /// P(X ≥ 1) = 1 − e^(−λ) for X ~ Poisson(λ), evaluated without cancellation for small λ. The naive
    /// <c>1.0 - Math.Exp(-λ)</c> loses relative precision as λ → 0 (e.g. λ = 1e-12 gives 9.99977878e-13 instead
    /// of 9.999999999995e-13, a 2.2e-5 relative error), so for λ ≤ ln 2 this uses Kahan's expm1 identity
    /// 1 − u = (1 − u)·λ / (−ln u) with u = e^(−λ); for λ &gt; ln 2 (u &lt; 0.5) 1 − u is evaluated directly
    /// (no cancellation, and it avoids ln of a subnormal u for λ ≳ 708) (W. Kahan; Goldberg 1991, "What every computer scientist
    /// should know about floating-point arithmetic", ACM Comput. Surv. 23(1)), which agrees with
    /// <c>-numpy.expm1(-λ)</c> to the last bit on the tested grid. (.NET's <c>double.ExpM1</c> is not used
    /// because the runtime does not guarantee a cancellation-free implementation.)
    /// </summary>
    private static double PoissonProbabilityAtLeastOne(double lambda)
    {
        double u = Math.Exp(-lambda);
        if (u < 0.5)
        {
            // λ > ln 2: 1 − u has no cancellation (and u may be subnormal/0 for λ ≳ 708, where ln u is
            // no longer accurate enough for the Kahan quotient), so evaluate directly.
            return 1.0 - u;
        }

        if (u == 1.0)
        {
            return lambda; // λ below ~1.1e-16: 1 − e^(−λ) = λ to double precision.
        }

        return (1.0 - u) * lambda / -Math.Log(u);
    }

    /// <summary>
    /// Expected number of mutant molecules λ = n·d·k for a ctDNA sample. Source: US Patent 11,085,084 B2 /
    /// Avanzini et al. (2020) — Poisson mean λ = n × d (× k reporters); corroborated by the worked example of
    /// Pessoa et al. (2023): n = 15,000 genome equivalents at d = 0.001 (0.1% VAF) ⇒ λ = 15 mutant molecules.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n (≥ 0).</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d ∈ [0, 1].</param>
    /// <param name="reporterCount">Independent tumour reporters k (≥ 1). Default 1.</param>
    /// <returns>Expected mutant-molecule count λ = n·d·k.</returns>
    /// <exception cref="ArgumentOutOfRangeException">Same domain limits as <see cref="CtDnaDetectionProbability"/>.</exception>
    public static double ExpectedMutantMolecules(
        int genomeEquivalents, double mutantAlleleFraction, int reporterCount = 1)
    {
        if (genomeEquivalents < 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(genomeEquivalents), genomeEquivalents, "Genome equivalents (n) cannot be negative.");
        }

        if (double.IsNaN(mutantAlleleFraction) || mutantAlleleFraction < 0.0 || mutantAlleleFraction > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(mutantAlleleFraction), mutantAlleleFraction, "Mutant allele fraction (d) must be in [0, 1].");
        }

        if (reporterCount < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(reporterCount), reporterCount, "Reporter count (k) must be at least 1.");
        }

        return (double)genomeEquivalents * mutantAlleleFraction * reporterCount;
    }

    /// <summary>
    /// Decides whether ctDNA is detectable: at least one mutant molecule must be expected (λ = n·d·k ≥ 1)
    /// AND the Poisson detection probability must reach <paramref name="minDetectionProbability"/>. Source:
    /// the Poisson detection model (US Patent 11,085,084 B2; Avanzini et al. 2020) gives the probability;
    /// Newman et al. (2014), <i>Nat. Med.</i> 20(5):548–554 establish a validated detection range
    /// (0.025%–10% allele fraction) at the conventional 95% operating point. The λ ≥ 1 requirement enforces
    /// the physical limit that no mutant molecule can be observed when fewer than one is expected.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n (≥ 0).</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d ∈ [0, 1].</param>
    /// <param name="reporterCount">Independent tumour reporters k (≥ 1). Default 1.</param>
    /// <param name="minDetectionProbability">Minimum p to call detected; default <see cref="DefaultCtDnaDetectionProbability"/> (0.95).</param>
    /// <returns><c>true</c> if λ ≥ 1 and p ≥ <paramref name="minDetectionProbability"/>; otherwise <c>false</c>.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Domain limits of <see cref="CtDnaDetectionProbability"/>, or <paramref name="minDetectionProbability"/> ∉ (0, 1].
    /// </exception>
    public static bool IsCtDnaDetected(
        int genomeEquivalents,
        double mutantAlleleFraction,
        int reporterCount = 1,
        double minDetectionProbability = DefaultCtDnaDetectionProbability)
    {
        if (double.IsNaN(minDetectionProbability) || minDetectionProbability <= 0.0 || minDetectionProbability > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(minDetectionProbability), minDetectionProbability,
                "Minimum detection probability must be in (0, 1].");
        }

        double lambda = ExpectedMutantMolecules(genomeEquivalents, mutantAlleleFraction, reporterCount);
        if (lambda < MinExpectedMutantMolecules)
        {
            return false;
        }

        return PoissonProbabilityAtLeastOne(lambda) >= minDetectionProbability;
    }

    /// <summary>
    /// Estimates the ctDNA tumour fraction from clonal heterozygous somatic SNVs observed in plasma at
    /// copy-neutral diploid loci. For such a variant the expected VAF is half the tumour-derived fraction
    /// (v = TF/2), so tumour fraction = 2 · (mean VAF). The mean is taken over the supplied variants'
    /// plasma VAFs (alt / total reads). Source: Antonello et al. (2024), CNAqc, <i>Genome Biology</i> 25:38
    /// (m = 1, n_tot = 2 special case of v = m·π / [2(1−π) + π·n_tot] gives v = π/2). Because every per-variant VAF must be ≤ 0.5, the result lies in [0, 1].
    /// </summary>
    /// <param name="variants">Clonal heterozygous somatic SNVs observed in plasma (each VAF ≤ 0.5).</param>
    /// <returns>Estimated ctDNA tumour fraction ∈ [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="variants"/> is empty (tumour fraction undefined).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A variant has invalid read counts or a VAF &gt; 0.5.</exception>
    public static double CalculateTumorFraction(IEnumerable<VariantObservation> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        double meanVaf = MeanReporterVaf(
            variants, requireHeterozygousDiploid: true,
            "Cannot estimate tumour fraction from an empty variant set.");

        // TF = 2·v̄ (CNAqc clonal-het-diploid identity). Every per-variant VAF ≤ 0.5 ⇒ v̄ ≤ 0.5 ⇒ TF ≤ 1,
        // so the result is already in [0, 1] and no clamp is needed.
        return TumorFractionFromVafFactor * meanVaf;
    }

    /// <summary>
    /// Computes the mean plasma variant allele fraction across ctDNA reporters: the arithmetic mean of each
    /// variant's VAF = alt reads / total reads. Source: Newman et al. (2014), <i>Nat. Med.</i> 20(5):548–554 —
    /// ctDNA level is summarized as the fraction of mutant molecules across SNV/indel reporters.
    /// </summary>
    /// <param name="variants">Observed ctDNA reporters with plasma read counts.</param>
    /// <returns>Mean variant allele fraction ∈ [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="variants"/> is empty (mean undefined).</exception>
    public static double CalculateMeanVaf(IEnumerable<VariantObservation> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        return MeanReporterVaf(
            variants, requireHeterozygousDiploid: false, "Cannot compute mean VAF from an empty variant set.");
    }

    /// <summary>
    /// Arithmetic mean of per-reporter plasma VAF = alt / total (shared <see cref="CalculateVaf"/> validation).
    /// When <paramref name="requireHeterozygousDiploid"/> is set, a VAF &gt; 0.5 is rejected (impossible for a
    /// clonal heterozygous SNV at a copy-neutral diploid locus).
    /// </summary>
    private static double MeanReporterVaf(
        IEnumerable<VariantObservation> variants, bool requireHeterozygousDiploid, string emptyMessage)
    {
        double vafSum = 0.0;
        int count = 0;
        foreach (VariantObservation variant in variants)
        {
            double vaf = CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads);
            if (requireHeterozygousDiploid && vaf > 0.5)
            {
                throw new ArgumentOutOfRangeException(
                    nameof(variants), vaf,
                    "A clonal heterozygous SNV cannot have VAF > 0.5 under the diploid model; locus is not copy-neutral diploid heterozygous.");
            }

            vafSum += vaf;
            count++;
        }

        if (count == 0)
        {
            throw new ArgumentException(emptyMessage, nameof(variants));
        }

        return vafSum / count;
    }

    /// <summary>
    /// Converts a cfDNA input mass in nanograms to the number of haploid genome equivalents, using the
    /// standard conversion 3.3 pg per haploid genome (Devonshire et al. 2014, PMC4182654), i.e.
    /// GE = ng · 1000 / 3.3 (≈ 303 GE per ng; Alcaide et al. 2020, <i>Sci. Rep.</i> 10:12564). This gives the
    /// sampling depth n used in the Poisson detection model <see cref="CtDnaDetectionProbability"/>.
    /// </summary>
    /// <param name="cfDnaNanograms">cfDNA input mass in nanograms (≥ 0).</param>
    /// <returns>Haploid genome equivalents (a continuous count; not rounded).</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="cfDnaNanograms"/> is negative or not finite.</exception>
    public static double HaploidGenomeEquivalents(double cfDnaNanograms)
    {
        if (double.IsNaN(cfDnaNanograms) || double.IsInfinity(cfDnaNanograms) || cfDnaNanograms < 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(cfDnaNanograms), cfDnaNanograms, "cfDNA mass (ng) must be a finite non-negative value.");
        }

        return cfDnaNanograms * PicogramsPerNanogram / PicogramsPerHaploidGenome;
    }

    #endregion


    #region Minimal/Molecular Residual Disease (ONCO-MRD-001)

    /// <summary>
    /// Minimum number of tracked patient-specific variants that must be detected in plasma for a
    /// tumour-informed MRD assay to call the sample ctDNA-positive (MRD-positive). Source: Reinert et al.
    /// (2019), <i>JAMA Oncology</i> 5(8):1124–1131, as quoted in the tumour-informed ctDNA MRD review
    /// (PMC9265001, Table 1): "Plasma samples with at least two tumor-specific SNVs are defined as
    /// ctDNA-positive." (Signatera personalised 16-plex assay.)
    /// </summary>
    public const int DefaultMrdPositivityThreshold = 2;

    /// <summary>
    /// Minimum number of alternate (mutant) supporting reads at a tracked locus for that variant to be
    /// counted as detected in plasma. A variant with no supporting reads contributes no MRD signal.
    /// Source: Wan et al. (2020), <i>Sci. Transl. Med.</i> 12(548):eaaz8084 — per-locus signal must exceed
    /// background; the publishable universal read-count cutoff is error-model specific, so the minimal
    /// presence rule (≥ 1 alt read) is used by default and is configurable. The panel-level ≥2 calling rule
    /// (<see cref="DefaultMrdPositivityThreshold"/>) is independent of this value.
    /// </summary>
    public const int DefaultMrdMinSupportingReads = 1;

    /// <summary>
    /// A single patient-specific tumour marker tracked in plasma for MRD, with its plasma read evidence.
    /// </summary>
    /// <param name="Chromosome">Contig / chromosome identifier of the tracked locus.</param>
    /// <param name="Position">1-based reference position of the tracked variant.</param>
    /// <param name="ReferenceAllele">Reference allele.</param>
    /// <param name="AlternateAllele">Tumour-specific alternate allele tracked at this locus.</param>
    /// <param name="PlasmaAltReads">Alternate (mutant) supporting reads observed in plasma at this locus (≥ 0).</param>
    /// <param name="PlasmaTotalReads">Total covering reads in plasma at this locus (≥ 0).</param>
    public readonly record struct TumorMarker(
        string Chromosome,
        int Position,
        string ReferenceAllele,
        string AlternateAllele,
        int PlasmaAltReads,
        int PlasmaTotalReads);

    /// <summary>Binary MRD call for a plasma timepoint.</summary>
    public enum MrdStatus
    {
        /// <summary>Fewer than the positivity threshold of tracked variants detected: no residual disease signal.</summary>
        Negative,

        /// <summary>At least the positivity threshold of tracked variants detected: molecular residual disease present.</summary>
        Positive
    }

    /// <summary>
    /// Result of a tumour-informed MRD assessment of one plasma sample against a patient-specific marker panel.
    /// </summary>
    /// <param name="Status">MRD-positive when <see cref="DetectedVariantCount"/> ≥ positivity threshold; else negative.</param>
    /// <param name="DetectedVariantCount">Number of tracked variants detected (alt reads ≥ minSupportingReads).</param>
    /// <param name="TrackedVariantCount">Total number of tracked variants in the panel.</param>
    /// <param name="IntegratedMutantAlleleFraction">
    /// Depth-weighted (read-pooled) mean plasma VAF across tracked loci: Σ alt / Σ total (INVAR IMAF). 0 when no reads.
    /// </param>
    /// <param name="DetectionProbability">
    /// Panel-level Poisson probability of detecting ≥ 1 ctDNA molecule, p = 1 − e^(−n·f·m), at the observed IMAF.
    /// </param>
    public readonly record struct MrdResult(
        MrdStatus Status,
        int DetectedVariantCount,
        int TrackedVariantCount,
        double IntegratedMutantAlleleFraction,
        double DetectionProbability);

    /// <summary>Per-timepoint MRD call in a longitudinal series.</summary>
    /// <param name="TimepointIndex">0-based index of the timepoint in input order.</param>
    /// <param name="Result">The MRD assessment for that timepoint's plasma sample.</param>
    public readonly record struct MrdTimepoint(int TimepointIndex, MrdResult Result);

    /// <summary>Longitudinal MRD tracking across ordered plasma timepoints.</summary>
    /// <param name="Timepoints">Per-timepoint MRD results, preserving input order.</param>
    /// <param name="FirstPositiveIndex">0-based index of the earliest MRD-positive timepoint, or −1 if none.</param>
    public readonly record struct MrdLongitudinalResult(
        IReadOnlyList<MrdTimepoint> Timepoints,
        int FirstPositiveIndex);

    /// <summary>
    /// Reports whether a tracked tumour marker is detected in plasma: its alternate (mutant) supporting-read
    /// count is at or above <paramref name="minSupportingReads"/>. Source: Wan et al. (2020) — a locus
    /// contributes ctDNA signal only when supported by mutant reads above background.
    /// </summary>
    /// <param name="marker">The tracked marker with its plasma read evidence.</param>
    /// <param name="minSupportingReads">Minimum alt reads to count as detected (default <see cref="DefaultMrdMinSupportingReads"/>).</param>
    /// <returns><c>true</c> if <c>PlasmaAltReads ≥ minSupportingReads</c>; otherwise <c>false</c>.</returns>
    public static bool IsVariantDetected(TumorMarker marker, int minSupportingReads = DefaultMrdMinSupportingReads)
    {
        if (minSupportingReads < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(minSupportingReads), minSupportingReads, "Minimum supporting reads must be at least 1.");
        }

        return marker.PlasmaAltReads >= minSupportingReads;
    }

    /// <summary>
    /// Tumour-informed minimal/molecular residual disease (MRD) detection. Given a panel of patient-specific
    /// somatic markers (selected from the tumour and tracked in plasma), counts how many are detected and
    /// calls the sample MRD-positive when the number of detected variants reaches
    /// <paramref name="positivityThreshold"/> (default 2 of up to 16). Source: Reinert et al. (2019),
    /// <i>JAMA Oncology</i> 5(8):1124–1131 / Signatera analytical-validation white paper — "Plasma samples
    /// with at least two tumor-specific SNVs are defined as ctDNA-positive." The integrated mutant allele
    /// fraction (IMAF) is the depth-weighted mean plasma VAF across loci (Wan et al. 2020), and the
    /// panel-level Poisson detection probability p = 1 − e^(−n·f·m) reuses
    /// <see cref="CtDnaDetectionProbability"/> with m = number of tracked markers (Signatera white paper,
    /// Figure 2; Avanzini et al. 2020).
    /// </summary>
    /// <param name="tumorMarkers">Patient-specific tracked markers with plasma read evidence (non-empty).</param>
    /// <param name="positivityThreshold">Minimum detected variants to call positive (default <see cref="DefaultMrdPositivityThreshold"/>).</param>
    /// <param name="minSupportingReads">Minimum alt reads for a marker to count as detected (default <see cref="DefaultMrdMinSupportingReads"/>).</param>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n for the panel Poisson p (≥ 0; default 0 ⇒ p = 0).</param>
    /// <returns>The MRD call with detected count, tracked count, IMAF, and panel detection probability.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tumorMarkers"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="tumorMarkers"/> is empty (no panel to interrogate).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold or <paramref name="genomeEquivalents"/> is out of range.</exception>
    public static MrdResult DetectMRD(
        IEnumerable<TumorMarker> tumorMarkers,
        int positivityThreshold = DefaultMrdPositivityThreshold,
        int minSupportingReads = DefaultMrdMinSupportingReads,
        int genomeEquivalents = 0)
    {
        ArgumentNullException.ThrowIfNull(tumorMarkers);

        if (positivityThreshold < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(positivityThreshold), positivityThreshold, "Positivity threshold must be at least 1.");
        }

        if (minSupportingReads < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(minSupportingReads), minSupportingReads, "Minimum supporting reads must be at least 1.");
        }

        if (genomeEquivalents < 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(genomeEquivalents), genomeEquivalents, "Genome equivalents (n) cannot be negative.");
        }

        int trackedCount = 0;
        int detectedCount = 0;
        long altReadSum = 0;
        long totalReadSum = 0;
        foreach (TumorMarker marker in tumorMarkers)
        {
            trackedCount++;
            altReadSum += Math.Max(0, marker.PlasmaAltReads);
            totalReadSum += Math.Max(0, marker.PlasmaTotalReads);
            if (IsVariantDetected(marker, minSupportingReads))
            {
                detectedCount++;
            }
        }

        if (trackedCount == 0)
        {
            throw new ArgumentException(
                "Cannot assess MRD against an empty marker panel.", nameof(tumorMarkers));
        }

        // INVAR integrated mutant allele fraction: depth-weighted (read-pooled) plasma VAF across loci.
        double imaf = totalReadSum == 0 ? 0.0 : (double)altReadSum / totalReadSum;

        // Panel-level Poisson p = 1 - e^(-n*f*m) with f = IMAF, m = tracked markers (Signatera Fig 2).
        double detectionProbability = CtDnaDetectionProbability(genomeEquivalents, imaf, trackedCount);

        MrdStatus status = detectedCount >= positivityThreshold ? MrdStatus.Positive : MrdStatus.Negative;

        return new MrdResult(status, detectedCount, trackedCount, imaf, detectionProbability);
    }

    /// <summary>
    /// Longitudinal MRD tracking: applies <see cref="DetectMRD"/> to each timepoint's plasma marker panel,
    /// preserving input order, and reports the earliest MRD-positive timepoint (serial surveillance of
    /// residual disease, Reinert et al. 2019). Each timepoint is an independent plasma marker panel.
    /// </summary>
    /// <param name="timepoints">Ordered plasma marker panels, one per timepoint.</param>
    /// <param name="positivityThreshold">Minimum detected variants to call positive (default <see cref="DefaultMrdPositivityThreshold"/>).</param>
    /// <param name="minSupportingReads">Minimum alt reads for a marker to count as detected (default <see cref="DefaultMrdMinSupportingReads"/>).</param>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n for the panel Poisson p (≥ 0; default 0).</param>
    /// <returns>Per-timepoint MRD results and the 0-based index of the first positive timepoint (−1 if none).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="timepoints"/> is null, or a timepoint panel is null.</exception>
    /// <exception cref="ArgumentException">A timepoint panel is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold or <paramref name="genomeEquivalents"/> is out of range.</exception>
    public static MrdLongitudinalResult TrackVariantsOverTime(
        IEnumerable<IEnumerable<TumorMarker>> timepoints,
        int positivityThreshold = DefaultMrdPositivityThreshold,
        int minSupportingReads = DefaultMrdMinSupportingReads,
        int genomeEquivalents = 0)
    {
        ArgumentNullException.ThrowIfNull(timepoints);

        var results = new List<MrdTimepoint>();
        int firstPositiveIndex = -1;
        int index = 0;
        foreach (IEnumerable<TumorMarker> panel in timepoints)
        {
            ArgumentNullException.ThrowIfNull(panel);
            MrdResult result = DetectMRD(panel, positivityThreshold, minSupportingReads, genomeEquivalents);
            if (firstPositiveIndex < 0 && result.Status == MrdStatus.Positive)
            {
                firstPositiveIndex = index;
            }

            results.Add(new MrdTimepoint(index, result));
            index++;
        }

        return new MrdLongitudinalResult(results, firstPositiveIndex);
    }

    // ---------------------------------------------------------------------------------------------
    // INVAR ctDNA signal estimation (ONCO-MRD-001): port of the detection part of INVAR2 (Wan et al. 2020,
    // Sci. Transl. Med. 12(548):eaaz8084; reference implementation nrlab-CRUK/INVAR2):
    //  - per-context background error rates     calculateBackgroundError / errorTableComplementaryClasses
    //                                           (R/1_parse/createOnTargetMutationsTable.R)
    //  - locus-noise and both-strands filters   createLociErrorRateTable (R/1_parse/onTargetErrorRatesAndFilter.R)
    //  - patient-specific outlier suppression   repolish (R/3_outlier_suppression/outlierSuppression.R)
    //  - IMAFv2 and the GLRT, with/without size calculateIMAFv2, calculateLikelihoodRatioForSample*
    //                                           (R/4_detection/generalisedLikelihoodRatioTest.R) on top of
    //                                           R/shared/detectionFunctions.R
    //  - control-calibrated detection cut-off   cutPointGLRT (R/5_analysis/analysisCalculations.R)
    // Parameter defaults are those of the R functions / scripts; where the Nextflow pipeline (nextflow.config)
    // overrides them, the pipeline value is given in the parameter documentation.
    // ---------------------------------------------------------------------------------------------

    /// <summary>
    /// Initial value of the per-sample ctDNA fraction <c>p</c> for the INVAR EM maximum-likelihood
    /// estimator. Source: INVAR2 <c>estimate_p_EM</c> (R/shared/detectionFunctions.R) — <c>initial_p = 0.01</c>.
    /// </summary>
    private const double InvarEmInitialP = 0.01;

    /// <summary>
    /// Initial <c>p</c> of the EM re-run made when the first run did not converge to the MLE.
    /// Source: INVAR2 <c>calc_likelihood_ratio_with_RL</c> — <c>1e-5</c>.
    /// </summary>
    private const double InvarEmRestartP = 1e-5;

    /// <summary>
    /// Number of expectation-maximisation iterations used to estimate the ctDNA fraction <c>p</c>.
    /// Source: INVAR2 <c>estimate_p_EM</c> (R/shared/detectionFunctions.R) — <c>iterations = 200</c>.
    /// </summary>
    private const int InvarEmIterations = 200;

    /// <summary>Points of each grid of the two-stage grid search (INVAR2 <c>calc_likelihood_ratio_with_RL</c>).</summary>
    private const int InvarGridPoints = 1000;

    /// <summary>
    /// Score threshold used in place of an exact zero, so that a score of 0 is never "detected"
    /// (INVAR2 <c>cutPointGLRT</c>: <c>ifelse(threshold == 0, 1e-31, threshold)</c>).
    /// </summary>
    private const double InvarZeroScoreThreshold = 1e-31;

    /// <summary>
    /// A tracked patient-specific locus for INVAR ctDNA signal estimation: its plasma read evidence,
    /// the tumour allele fraction of the variant, and its background (non-reference) error rate.
    /// </summary>
    /// <param name="PlasmaAltReads">Mutant (alternate) supporting reads observed in plasma at this locus (≥ 0).</param>
    /// <param name="PlasmaTotalReads">Total covering reads in plasma at this locus (≥ 0).</param>
    /// <param name="TumorAlleleFraction">
    /// Tumour allele fraction of the tracked variant, <c>TUMOUR_AF</c> in INVAR (0 &lt; AF ≤ 1). Loci with higher
    /// tumour AF carry more ctDNA signal and are weighted more strongly in the likelihood (Wan et al. 2020).
    /// </param>
    /// <param name="BackgroundErrorRate">
    /// Background (non-reference) error rate <c>e</c> (<c>BACKGROUND_AF</c>, 0 ≤ e &lt; 1). In INVAR this is the rate of the
    /// mutation class and trinucleotide context of the locus, see <see cref="EstimateContextBackgrounds"/>.
    /// </param>
    public readonly record struct InvarLocus(
        int PlasmaAltReads,
        int PlasmaTotalReads,
        double TumorAlleleFraction,
        double BackgroundErrorRate)
    {
        /// <summary>
        /// Read depth from which <see cref="BackgroundErrorRate"/> was estimated (INVAR <c>BACKGROUND_DP</c>); a zero
        /// rate is replaced by <c>1/BACKGROUND_DP</c>. 0 (default) = not known: a zero rate is then replaced by one
        /// error in the informative plasma depth of the sample (a convention of this library, not of INVAR2).
        /// </summary>
        public long BackgroundDepth { get; init; } = 0;

        /// <summary>
        /// Mutation class + trinucleotide context (e.g. <see cref="InvarContextBackground.MutationContext"/>): the group
        /// in which IMAFv2 pools reads before subtracting the background. <c>null</c> (default) = a group of its own.
        /// </summary>
        public string? MutationContext { get; init; } = null;

        /// <summary>INVAR <c>LOCUS_NOISE.PASS</c> (see <see cref="EstimateLocusBackground"/>); default <c>true</c>.</summary>
        public bool LocusNoisePass { get; init; } = true;

        /// <summary>INVAR <c>BOTH_STRANDS.PASS</c> (see <see cref="PassesBothStrandsFilter"/>); default <c>true</c>.</summary>
        public bool BothStrandsPass { get; init; } = true;

        /// <summary>INVAR <c>OUTLIER.PASS</c> (set by <see cref="SuppressOutlierLoci"/>); default <c>true</c>.</summary>
        public bool OutlierPass { get; init; } = true;

        /// <summary>Whether the locus passes the three INVAR filters and enters IMAFv2 and the likelihood.</summary>
        internal bool PassesInvarFilters => LocusNoisePass && BothStrandsPass && OutlierPass;
    }

    /// <summary>
    /// Result of an INVAR background-subtracted, tumour-AF-weighted ctDNA signal estimate for one sample.
    /// </summary>
    /// <param name="IntegratedMutantAlleleFractionV2">
    /// Background-subtracted, depth-weighted aggregate mutant fraction (INVAR2 IMAFv2). NaN for the per-molecule
    /// (size-weighted) estimator, whose input carries no locus table.
    /// </param>
    /// <param name="EstimatedTumorFraction">
    /// Maximum-likelihood ctDNA fraction <c>p̂</c> from the INVAR EM estimator under the AF-weighted mixture model.
    /// </param>
    /// <param name="LikelihoodRatio">
    /// Generalised-likelihood-ratio statistic <c>logL(p̂) − logL(p = 0)</c>, averaged per molecule (INVAR2
    /// <c>INVAR_SCORE</c>). Larger ⇒ stronger ctDNA evidence; ≈ 0 for a pure-background sample.
    /// </param>
    /// <param name="Detected">
    /// <c>true</c> when at least one mutant read is present and <see cref="LikelihoodRatio"/> reaches the detection threshold.
    /// </param>
    /// <param name="LocusCount">Number of informative loci (molecules for the size-weighted estimator) used (tumour AF &gt; 0).</param>
    public readonly record struct InvarSignalResult(
        double IntegratedMutantAlleleFractionV2,
        double EstimatedTumorFraction,
        double LikelihoodRatio,
        bool Detected,
        int LocusCount);

    /// <summary>
    /// Computes the INVAR2 background-subtracted, depth-weighted integrated mutant allele fraction (IMAFv2). Source: INVAR2
    /// <c>calculateIMAFv2</c> (R/4_detection/generalisedLikelihoodRatioTest.R): the loci that pass the filters are pooled per
    /// mutation class and trinucleotide context (<see cref="InvarLocus.MutationContext"/>), the context background is subtracted
    /// from the pooled fraction, <c>pmax(0, MEAN_AF − BACKGROUND_AF)</c>, and the contexts are averaged with their depth as weight.
    /// Loci without a context are groups of their own.
    /// </summary>
    /// <param name="loci">The tracked loci (non-null). Loci with 0 total reads or a failed filter do not contribute.</param>
    /// <returns>The background-subtracted depth-weighted mutant fraction (≥ 0); 0 when no covering reads.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="loci"/> is null.</exception>
    public static double IntegratedMutantAlleleFractionV2(IEnumerable<InvarLocus> loci)
    {
        ArgumentNullException.ThrowIfNull(loci);

        double weightedSum = 0.0;
        long totalDepth = 0;
        var contexts = new Dictionary<string, (long Alt, long Depth, double Background)>(StringComparer.Ordinal);
        foreach (InvarLocus locus in loci)
        {
            int total = Math.Max(0, locus.PlasmaTotalReads);
            if (total == 0 || !locus.PassesInvarFilters)
            {
                continue;
            }

            int alt = Math.Max(0, locus.PlasmaAltReads);
            totalDepth += total;
            if (locus.MutationContext is null)
            {
                weightedSum += BackgroundSubtractedReads(alt, total, locus.BackgroundErrorRate);
                continue;
            }

            // The background is a property of the context: the first value stands for all (INVAR2 first(BACKGROUND_AF)).
            contexts[locus.MutationContext] = contexts.TryGetValue(locus.MutationContext, out var pooled)
                ? (pooled.Alt + alt, pooled.Depth + total, pooled.Background)
                : (alt, total, locus.BackgroundErrorRate);
        }

        foreach ((long alt, long depth, double background) in contexts.Values)
        {
            weightedSum += BackgroundSubtractedReads(alt, depth, background);
        }

        return totalDepth == 0 ? 0.0 : weightedSum / totalDepth;
    }

    /// <summary><c>max(0, alt/depth − background) · depth</c>: the context term of the IMAFv2 weighted mean.</summary>
    private static double BackgroundSubtractedReads(long alt, long depth, double background) =>
        Math.Max(0.0, ((double)alt / depth) - background) * depth;

    /// <summary>
    /// INVAR estimate of residual ctDNA signal from a panel of tracked loci (no fragment sizes): IMAFv2, the
    /// maximum-likelihood ctDNA fraction <c>p̂</c> and the generalised-likelihood-ratio statistic. Source: INVAR2
    /// <c>calculateLikelihoodRatioForSampleWithoutSize</c> → <c>calc_likelihood_ratio</c> (Wan et al. 2020).
    ///
    /// <para>Mixture model (per read at a locus with tumour AF <c>AF</c>, background <c>e</c>, ctDNA fraction
    /// <c>p</c>): the probability a read is mutant is <c>q = AF·(1−e)·p + (1−AF)·e·p + e·(1−p)</c>. As in INVAR2 every read
    /// is one observation (<c>DP = 1</c>), so the statistic is the mean over the reads of the sample, not over its loci.</para>
    /// </summary>
    /// <param name="loci">Tracked loci with plasma evidence, tumour AF and background rate. Loci that fail a filter flag are ignored.</param>
    /// <param name="detectionThreshold">
    /// Minimum statistic to call the sample ctDNA-positive (≥ 0); obtain it from control samples with
    /// <see cref="CalibrateInvarDetectionThreshold"/>. The default 0 calls any positive statistic with a mutant read.
    /// </param>
    /// <returns>The INVAR signal estimate: IMAFv2, ML ctDNA fraction, likelihood-ratio statistic and detection call.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="loci"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// No informative locus (tumour AF &gt; 0, covered, filters passed), or a zero background rate whose depth is unknown or 1
    /// in a sample with a single informative read.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="detectionThreshold"/> is negative or NaN, or a locus has a tumour AF outside [0, 1], a background rate
    /// outside [0, 1) or a negative background depth.
    /// </exception>
    public static InvarSignalResult EstimateInvarSignal(
        IEnumerable<InvarLocus> loci,
        double detectionThreshold = 0.0)
    {
        ArgumentNullException.ThrowIfNull(loci);
        ValidateInvarDetectionThreshold(detectionThreshold);

        var materialised = loci as IReadOnlyCollection<InvarLocus> ?? loci.ToList();
        foreach (InvarLocus locus in materialised)
        {
            ValidateInvarLocus(locus, nameof(loci));
        }

        List<InvarRow> rows = BuildInvarRows(
            materialised.Where(l => l.PassesInvarFilters && l.TumorAlleleFraction > 0.0 && l.PlasmaTotalReads > 0),
            nameof(loci));
        if (rows.Count == 0)
        {
            throw new ArgumentException(
                "No informative locus (tumour AF > 0 with covering reads) to estimate INVAR signal.", nameof(loci));
        }

        double pMle = EstimateCtDnaFractionEm(rows, InvarEmInitialP);
        double likelihoodRatio = InvarLogLikelihood(rows, pMle) - InvarLogLikelihood(rows, 0.0);

        return new InvarSignalResult(
            IntegratedMutantAlleleFractionV2(materialised),
            pMle,
            likelihoodRatio,
            IsInvarScoreDetected(rows, likelihoodRatio, detectionThreshold),
            rows.Count);
    }

    /// <summary>
    /// Molecules that share tumour AF, background rate and size likelihoods: the row of the INVAR likelihood.
    /// <c>G = AF·(1−e) + (1−AF)·e</c> is the mutant-read probability of a tumour molecule. <c>P0</c>/<c>P1</c> are the
    /// probabilities of the fragment length in normal/tumour cfDNA (1/1 without size information).
    /// </summary>
    private readonly record struct InvarRow(double Mutant, double WildType, double E, double G, double P0, double P1)
    {
        public static InvarRow Create(double mutant, double wildType, double af, double e, double p0 = 1.0, double p1 = 1.0) =>
            new(mutant, wildType, e, (af * (1.0 - e)) + ((1.0 - af) * e), p0, p1);
    }

    private static void ValidateInvarDetectionThreshold(double detectionThreshold)
    {
        if (!(detectionThreshold >= 0.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(detectionThreshold), detectionThreshold, "Detection threshold cannot be negative.");
        }
    }

    private static void ValidateInvarLocus(InvarLocus locus, string paramName) =>
        ValidateInvarRates(locus.TumorAlleleFraction, locus.BackgroundErrorRate, locus.BackgroundDepth, paramName);

    private static void ValidateInvarRates(double tumorAf, double background, long backgroundDepth, string paramName)
    {
        if (!(tumorAf >= 0.0 && tumorAf <= 1.0))
        {
            throw new ArgumentOutOfRangeException(paramName, tumorAf, "Tumour allele fraction must be in [0, 1].");
        }

        if (!(background >= 0.0 && background < 1.0))
        {
            throw new ArgumentOutOfRangeException(paramName, background, "Background error rate must be in [0, 1).");
        }

        if (backgroundDepth < 0)
        {
            throw new ArgumentOutOfRangeException(paramName, backgroundDepth, "Background depth cannot be negative.");
        }
    }

    /// <summary>Builds one likelihood row per locus (alt reads clamped to the depth) with zero background rates replaced.</summary>
    private static List<InvarRow> BuildInvarRows(IEnumerable<InvarLocus> informativeLoci, string paramName)
    {
        List<InvarLocus> kept = informativeLoci.ToList();
        long sampleDepth = kept.Sum(l => (long)l.PlasmaTotalReads);
        var rows = new List<InvarRow>(kept.Count);
        foreach (InvarLocus locus in kept)
        {
            int alt = Math.Clamp(locus.PlasmaAltReads, 0, locus.PlasmaTotalReads);
            double e = NonZeroInvarBackground(locus.BackgroundErrorRate, locus.BackgroundDepth, sampleDepth, paramName);
            rows.Add(InvarRow.Create(alt, locus.PlasmaTotalReads - alt, locus.TumorAlleleFraction, e));
        }

        return rows;
    }

    /// <summary>
    /// INVAR2 <c>ifelse(BACKGROUND_AF &gt; 0, BACKGROUND_AF, 1 / BACKGROUND_DP)</c>; with an unknown background depth one
    /// error in the informative depth of the sample is assumed.
    /// </summary>
    private static double NonZeroInvarBackground(double background, long backgroundDepth, long sampleDepth, string paramName)
    {
        if (background > 0.0)
        {
            return background;
        }

        long depth = backgroundDepth > 0 ? backgroundDepth : sampleDepth;
        return depth > 1
            ? 1.0 / depth
            : throw new ArgumentException(
                "A zero background error rate needs the depth it was estimated from (BackgroundDepth > 1).", paramName);
    }

    /// <summary>
    /// EM maximum-likelihood estimate of the ctDNA fraction <c>p</c> under the INVAR mixture model.
    /// Source: INVAR2 <c>estimate_p_EM_with_RL</c>, which is <c>estimate_p_EM</c> for P0 = P1 (R/shared/detectionFunctions.R):
    /// E-step <c>Z0 = (1−g)·P1·p / ((1−g)·P1·p + (1−e)·P0·(1−p))</c>, <c>Z1 = g·P1·p / (g·P1·p + e·P0·(1−p))</c>;
    /// M-step <c>p = Σ(M·Z1 + (R−M)·Z0) / ΣR</c>.
    /// </summary>
    private static double EstimateCtDnaFractionEm(IReadOnlyList<InvarRow> rows, double initialP)
    {
        double molecules = MoleculeCount(rows);
        double p = initialP;
        for (int iteration = 0; iteration < InvarEmIterations; iteration++)
        {
            double tumourMolecules = 0.0;
            foreach (InvarRow row in rows)
            {
                if (row.WildType > 0.0)
                {
                    double tumour = (1.0 - row.G) * row.P1 * p;
                    tumourMolecules += row.WildType * PosteriorOf(tumour, (1.0 - row.E) * row.P0 * (1.0 - p));
                }

                if (row.Mutant > 0.0)
                {
                    double tumour = row.G * row.P1 * p;
                    tumourMolecules += row.Mutant * PosteriorOf(tumour, row.E * row.P0 * (1.0 - p));
                }
            }

            p = tumourMolecules / molecules;
        }

        return p;
    }

    /// <summary><c>a / (a + b)</c>, 0 when both likelihoods vanished (p has underflowed to 0).</summary>
    private static double PosteriorOf(double a, double b) => a == 0.0 ? 0.0 : a / (a + b);

    private static double MoleculeCount(IReadOnlyList<InvarRow> rows)
    {
        double count = 0.0;
        foreach (InvarRow row in rows)
        {
            count += row.Mutant + row.WildType;
        }

        return count;
    }

    /// <summary>
    /// Per-molecule-mean log-likelihood of the sample given a ctDNA fraction <c>p</c> under the INVAR mixture model.
    /// Source: INVAR2 <c>calc_log_likelihood_with_RL</c>, which is <c>calc_log_likelihood</c> for P0 = P1 and one read per row
    /// (<c>lchoose(1, M) = 0</c>): <c>L0 = (1−e)·P0·(1−p) + (1−g)·P1·p</c>, <c>L1 = e·P0·(1−p) + g·P1·p</c>;
    /// <c>logL = Σ[ M·log(L1) + (R−M)·log(L0) ] / n</c>.
    /// </summary>
    private static double InvarLogLikelihood(IReadOnlyList<InvarRow> rows, double p)
    {
        double sum = 0.0;
        foreach (InvarRow row in rows)
        {
            // A size likelihood of 0 is floored so that the logs, and the difference of two of them, stay finite.
            if (row.Mutant > 0.0)
            {
                double l1 = (row.E * row.P0 * (1.0 - p)) + (row.G * row.P1 * p);
                sum += row.Mutant * Math.Log(Math.Max(l1, double.Epsilon));
            }

            if (row.WildType > 0.0)
            {
                double l0 = ((1.0 - row.E) * row.P0 * (1.0 - p)) + ((1.0 - row.G) * row.P1 * p);
                sum += row.WildType * Math.Log(Math.Max(l0, double.Epsilon));
            }
        }

        return sum / MoleculeCount(rows);
    }

    /// <summary>Detection rule: a sample without mutant reads scores 0, and a score of 0 is never detected (INVAR2).</summary>
    private static bool IsInvarScoreDetected(IReadOnlyList<InvarRow> rows, double score, double threshold) =>
        rows.Any(r => r.Mutant > 0.0) && score >= Math.Max(threshold, InvarZeroScoreThreshold);

    /// <summary>
    /// Default outlier-suppression threshold <c>α</c>: a tracked locus is flagged as a patient-specific
    /// outlier when its one-sided binomial tail probability under the sample ctDNA estimate falls at or below
    /// <c>α / (number of loci used for that estimate)</c> (Bonferroni). Source: INVAR2 <c>outlierSuppression.R</c> option
    /// <c>--outlier-suppression</c> default <c>0.05</c>.
    /// </summary>
    public const double InvarDefaultOutlierSuppression = 0.05;

    /// <summary>
    /// Default maximum per-locus allele fraction for a locus to be used when estimating the
    /// sample ctDNA fraction during outlier suppression (loci above this are assumed to carry real signal and
    /// are excluded from the estimate). Source: INVAR2 <c>--allele-frequency-threshold</c> script default <c>0.01</c>
    /// (the Nextflow pipeline passes 0.1).
    /// </summary>
    public const double InvarDefaultAlleleFrequencyThreshold = 0.01;

    /// <summary>
    /// Default maximum mutant-read count for a locus to contribute to the ctDNA estimate during outlier
    /// suppression. Source: INVAR2 <c>--maximum-mutant-reads</c> script default <c>10</c> (the Nextflow pipeline passes 100).
    /// </summary>
    public const int InvarDefaultMaximumMutantReads = 10;

    /// <summary>
    /// Default maximum fraction of control samples that may carry any alt read at a locus before the locus is
    /// blacklisted as recurrently noisy. Source: INVAR2 <c>--control-proportion</c> default <c>0.1</c>
    /// (<c>createLociErrorRateTable</c>: <c>N_SAMPLES_WITH_SIGNAL / N_SAMPLES &lt; proportion_of_controls</c>).
    /// </summary>
    public const double InvarDefaultControlProportion = 0.1;

    /// <summary>
    /// Default maximum mean control background allele fraction for a locus to pass the locus-noise filter.
    /// Source: INVAR2 <c>--max-background-allele-frequency</c> default <c>0.01</c>
    /// (<c>createLociErrorRateTable</c>: <c>BACKGROUND_AF &lt; max_background_mean_AF</c>).
    /// </summary>
    public const double InvarDefaultMaxBackgroundAlleleFrequency = 0.01;

    /// <summary>Default minimum cfDNA fragment length for the INVAR size window. Source: INVAR2
    /// <c>--minimum-fragment-length</c> default <c>60</c>.</summary>
    public const int InvarDefaultMinFragmentLength = 60;

    /// <summary>Default maximum cfDNA fragment length for the INVAR size window. Source: INVAR2
    /// <c>--maximum-fragment-length</c> default <c>300</c>.</summary>
    public const int InvarDefaultMaxFragmentLength = 300;

    /// <summary>
    /// Default multiplier of the Silverman bandwidth of the fragment-size density. Source: INVAR2
    /// <c>estimate_real_length_probability(bw_adjust = 0.03)</c> and <c>--smoothing</c> script default <c>0.03</c>
    /// (the Nextflow pipeline passes 0.25).
    /// </summary>
    public const double InvarDefaultSizeSmoothing = 0.03;

    /// <summary>
    /// Default number of informative reads a control sample must exceed to calibrate the detection cut-off. Source: INVAR2
    /// nextflow.config <c>MINIMUM_INFORMATIVE_READS = 20000</c>.
    /// </summary>
    public const long InvarDefaultMinimumInformativeReads = 20000;

    /// <summary>
    /// One molecule (read/fragment) covering a tracked locus, used by the INVAR fragment-size-weighted GLRT.
    /// Each molecule is mutant or wild-type and carries its cfDNA fragment length, the tumour allele fraction of
    /// the tracked variant, and the background error rate. Source: INVAR2
    /// <c>calculateLikelihoodRatioForSampleWithSize</c> (one row per molecule, <c>DP = 1</c>). Pass only the molecules of loci
    /// that pass the locus-noise, both-strands and outlier filters.
    /// </summary>
    /// <param name="IsMutant"><c>true</c> when this molecule supports the tumour (alternate) allele.</param>
    /// <param name="FragmentLength">cfDNA fragment length in bp (inside the window of the size profile).</param>
    /// <param name="TumorAlleleFraction">Tumour allele fraction <c>AF</c> of the tracked variant (0 &lt; AF ≤ 1).</param>
    /// <param name="BackgroundErrorRate">Background (non-reference) error rate <c>e</c> (0 ≤ e &lt; 1).</param>
    public readonly record struct InvarMolecule(
        bool IsMutant,
        int FragmentLength,
        double TumorAlleleFraction,
        double BackgroundErrorRate)
    {
        /// <summary>Depth behind the background rate (INVAR <c>BACKGROUND_DP</c>), see <see cref="InvarLocus.BackgroundDepth"/>.</summary>
        public long BackgroundDepth { get; init; } = 0;
    }

    /// <summary>
    /// A cfDNA fragment-size profile: for each fragment length, the probability of that length among mutant
    /// (tumour) and wild-type (normal) molecules. Tumour-derived cfDNA is shorter, so the mutant profile is enriched at
    /// short lengths. <see cref="FromKernelDensity"/> is the INVAR2 estimator
    /// (<c>estimate_real_length_probability</c>); the constructor is the plain length histogram.
    /// </summary>
    public sealed class FragmentSizeProfile
    {
        private readonly IReadOnlyDictionary<int, double> _mutantProbability;
        private readonly IReadOnlyDictionary<int, double> _normalProbability;

        /// <summary>
        /// Builds an <b>unsmoothed</b> size profile: <c>count/total</c> per length. Lengths without an entry get the uniform
        /// probability <c>1/(maxLength−minLength+1)</c>. INVAR2 does not use the histogram in its likelihood — use
        /// <see cref="FromKernelDensity"/> to reproduce INVAR2; the histogram suits exactly known length distributions.
        /// </summary>
        /// <param name="mutantCounts">Per-fragment-length molecule counts for tumour-derived (mutant) reads.</param>
        /// <param name="normalCounts">Per-fragment-length molecule counts for wild-type (normal) reads.</param>
        /// <param name="minLength">Minimum fragment length in the size window (INVAR2 default 60).</param>
        /// <param name="maxLength">Maximum fragment length in the size window (INVAR2 default 300).</param>
        public FragmentSizeProfile(
            IReadOnlyDictionary<int, int> mutantCounts,
            IReadOnlyDictionary<int, int> normalCounts,
            int minLength = InvarDefaultMinFragmentLength,
            int maxLength = InvarDefaultMaxFragmentLength)
            : this(
                Validated(mutantCounts, normalCounts, minLength, maxLength),
                minLength,
                maxLength)
        {
        }

        private FragmentSizeProfile(
            (IReadOnlyDictionary<int, double> Mutant, IReadOnlyDictionary<int, double> Normal) probabilities,
            int minLength,
            int maxLength)
        {
            (_mutantProbability, _normalProbability) = probabilities;
            MinLength = minLength;
            MaxLength = maxLength;
        }

        /// <summary>Minimum fragment length of the size window.</summary>
        public int MinLength { get; }

        /// <summary>Maximum fragment length of the size window.</summary>
        public int MaxLength { get; }

        /// <summary>
        /// <c>1/(maxLength−minLength+1)</c>: the length probability INVAR2 gives wild-type molecules when only mutant
        /// molecules are size-weighted (<c>onlyWeighMutants</c>).
        /// </summary>
        internal double UniformProbability => 1.0 / (MaxLength - MinLength + 1);

        /// <summary>
        /// Builds the <b>INVAR2 size profile</b> (<c>estimate_real_length_probability</c>, R/shared/detectionFunctions.R).
        /// For mutant and normal molecules separately, R's
        /// <c>density(length, weights = count/sum(count), adjust, from = minLength − 0.5, to = maxLength + 0.5)</c> — a Gaussian
        /// kernel density with the <c>bw.nrd0</c> bandwidth of the distinct lengths, evaluated on 512 points — is interpolated
        /// linearly and integrated over each integer bin <c>[L−0.5, L+0.5]</c>.
        /// <para>
        /// The weights refer to the reads of <b>all</b> lengths supplied, so lengths outside the window lower the total mass
        /// inside it; the masses are not renormalised (INVAR2: "Weights take into account the TOTAL number of reads of all
        /// sizes"). With fewer than two distinct lengths no density can be estimated and every probability is 0.
        /// </para>
        /// </summary>
        /// <param name="mutantCounts">Per-fragment-length molecule counts for tumour-derived (mutant) reads.</param>
        /// <param name="normalCounts">Per-fragment-length molecule counts for wild-type (normal) reads.</param>
        /// <param name="bandwidth">
        /// Explicit Gaussian-kernel bandwidth (&gt; 0) in bp, or <c>null</c> (default) for
        /// <c>bandwidthAdjust · bw.nrd0(distinct lengths)</c>.
        /// </param>
        /// <param name="bandwidthAdjust">
        /// Multiplier of the automatic bandwidth, &gt; 0 (default <see cref="InvarDefaultSizeSmoothing"/>). Ignored when
        /// <paramref name="bandwidth"/> is supplied.
        /// </param>
        /// <param name="minLength">Minimum fragment length in the size window (INVAR2 default 60).</param>
        /// <param name="maxLength">Maximum fragment length in the size window (INVAR2 default 300).</param>
        /// <returns>The kernel-smoothed <see cref="FragmentSizeProfile"/>.</returns>
        /// <exception cref="ArgumentNullException">Either count map is null.</exception>
        /// <exception cref="ArgumentException">A count map with several lengths has no molecule.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Invalid window, bandwidth, or adjust.</exception>
        public static FragmentSizeProfile FromKernelDensity(
            IReadOnlyDictionary<int, int> mutantCounts,
            IReadOnlyDictionary<int, int> normalCounts,
            double? bandwidth = null,
            double bandwidthAdjust = InvarDefaultSizeSmoothing,
            int minLength = InvarDefaultMinFragmentLength,
            int maxLength = InvarDefaultMaxFragmentLength)
        {
            ArgumentNullException.ThrowIfNull(mutantCounts);
            ArgumentNullException.ThrowIfNull(normalCounts);
            ValidateWindow(minLength, maxLength);

            if (bandwidth is { } h && !(h > 0.0 && double.IsFinite(h)))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(bandwidth), bandwidth, "Bandwidth must be positive.");
            }

            if (!(bandwidthAdjust > 0.0 && double.IsFinite(bandwidthAdjust)))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(bandwidthAdjust), bandwidthAdjust, "Bandwidth adjust must be positive.");
            }

            return new FragmentSizeProfile(
                (SmoothedProbabilities(mutantCounts, bandwidth, bandwidthAdjust, minLength, maxLength, nameof(mutantCounts)),
                    SmoothedProbabilities(normalCounts, bandwidth, bandwidthAdjust, minLength, maxLength, nameof(normalCounts))),
                minLength,
                maxLength);
        }

        /// <summary>
        /// Removes the mutant molecules of the sample under test from the mutant length counts pooled over all samples, so
        /// that the sample is not scored against itself. Source: INVAR2 <c>leaveOneOutFilter</c>: <c>pmax(COUNT − n, 0)</c>
        /// per length for mutant reads; the wild-type counts are left as they are.
        /// </summary>
        /// <param name="pooledMutantCounts">Mutant molecule counts per length over all samples, this one included.</param>
        /// <param name="sampleMolecules">The (filtered) molecules of the sample under test.</param>
        /// <returns>The corrected counts; lengths whose count drops to 0 are kept with 0, as in INVAR2.</returns>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        public static IReadOnlyDictionary<int, int> ExcludeSampleMutantMolecules(
            IReadOnlyDictionary<int, int> pooledMutantCounts,
            IEnumerable<InvarMolecule> sampleMolecules)
        {
            ArgumentNullException.ThrowIfNull(pooledMutantCounts);
            ArgumentNullException.ThrowIfNull(sampleMolecules);

            var remaining = new Dictionary<int, int>(pooledMutantCounts);
            foreach (InvarMolecule molecule in sampleMolecules)
            {
                if (molecule.IsMutant && remaining.TryGetValue(molecule.FragmentLength, out int count))
                {
                    remaining[molecule.FragmentLength] = Math.Max(count - 1, 0);
                }
            }

            return remaining;
        }

        /// <summary>Probability that a tumour-derived (mutant) molecule has the given fragment length.</summary>
        public double MutantProbability(int fragmentLength) =>
            _mutantProbability.TryGetValue(fragmentLength, out double p) ? p : UniformProbability;

        /// <summary>Probability that a wild-type (normal) molecule has the given fragment length.</summary>
        public double NormalProbability(int fragmentLength) =>
            _normalProbability.TryGetValue(fragmentLength, out double p) ? p : UniformProbability;

        /// <summary>INVAR2 <c>estimate_real_length_probability</c> for one set of length counts.</summary>
        private static Dictionary<int, double> SmoothedProbabilities(
            IReadOnlyDictionary<int, int> counts,
            double? bandwidth,
            double bandwidthAdjust,
            int minLength,
            int maxLength,
            string paramName)
        {
            // Every supplied length counts for the bandwidth, a length with count 0 included (R density ignores the
            // weights when it selects the bandwidth).
            int[] lengths = counts.Keys.Order().ToArray();
            var probabilities = new Dictionary<int, double>(maxLength - minLength + 1);
            if (lengths.Length < 2)
            {
                for (int length = minLength; length <= maxLength; length++)
                {
                    probabilities[length] = 0.0;
                }

                return probabilities;
            }

            double total = lengths.Sum(l => (double)Math.Max(0, counts[l]));
            if (total <= 0.0)
            {
                throw new ArgumentException("The fragment-length counts contain no molecule.", paramName);
            }

            double[] x = Array.ConvertAll(lengths, l => (double)l);
            double[] weights = Array.ConvertAll(lengths, l => Math.Max(0, counts[l]) / total);
            double h = bandwidth ?? (bandwidthAdjust * Infrastructure.StatisticsHelper.BandwidthNrd0(x));
            Infrastructure.KernelDensityEstimate density = Infrastructure.StatisticsHelper.WeightedGaussianKernelDensity(
                x, weights, h, minLength - 0.5, maxLength + 0.5);

            // The interpolated density is piecewise linear, so its integral is exact with the trapezoid rule on the knots.
            for (int length = minLength; length <= maxLength; length++)
            {
                probabilities[length] = density.Integrate(length - 0.5, length + 0.5);
            }

            return probabilities;
        }

        private static (IReadOnlyDictionary<int, double> Mutant, IReadOnlyDictionary<int, double> Normal) Validated(
            IReadOnlyDictionary<int, int> mutantCounts,
            IReadOnlyDictionary<int, int> normalCounts,
            int minLength,
            int maxLength)
        {
            ArgumentNullException.ThrowIfNull(mutantCounts);
            ArgumentNullException.ThrowIfNull(normalCounts);
            ValidateWindow(minLength, maxLength);
            return (Normalise(mutantCounts), Normalise(normalCounts));
        }

        private static void ValidateWindow(int minLength, int maxLength)
        {
            if (minLength <= 0 || maxLength < minLength)
            {
                throw new ArgumentOutOfRangeException(
                    nameof(maxLength), maxLength, "Require 0 < minLength <= maxLength for the size window.");
            }
        }

        private static Dictionary<int, double> Normalise(IReadOnlyDictionary<int, int> counts)
        {
            long total = counts.Values.Sum(c => (long)Math.Max(0, c));
            return total == 0
                ? new Dictionary<int, double>()
                : counts.ToDictionary(kv => kv.Key, kv => Math.Max(0, kv.Value) / (double)total);
        }
    }

    /// <summary>
    /// INVAR fragment-size-weighted generalised-likelihood-ratio statistic. Each molecule is weighted by the probability of its
    /// length under the tumour (P1) and normal (P0) size profile, so that short, tumour-like fragments carry more evidence.
    /// Source: INVAR2 <c>calculateLikelihoodRatioForSampleWithSize</c> → <c>calc_likelihood_ratio_with_RL</c>
    /// (R/shared/detectionFunctions.R):
    /// per molecule <c>L0 = (1−e)·P0·(1−p) + (1−g)·P1·p</c>, <c>L1 = e·P0·(1−p) + g·P1·p</c> with
    /// <c>g = AF·(1−e) + (1−AF)·e</c>; <c>logL = Σ[ M·log(L1) + (1−M)·log(L0) ] / n</c>; statistic
    /// <c>LR = logL(p̂) − logL(0)</c>. When the EM estimate is worse than <c>p = 0</c> (not converged), <c>p̂</c> is found with
    /// INVAR2's two-stage grid search, hence <c>LR ≥ 0</c>.
    /// </summary>
    /// <param name="molecules">Per-molecule observations covering the tracked loci.</param>
    /// <param name="sizeProfile">
    /// Mutant/normal cfDNA fragment-size profiles (non-null). In INVAR2: <see cref="FragmentSizeProfile.FromKernelDensity"/> on
    /// counts pooled over the cohort, without this sample
    /// (<see cref="FragmentSizeProfile.ExcludeSampleMutantMolecules"/>).
    /// </param>
    /// <param name="detectionThreshold">Minimum LR to call ctDNA-positive (≥ 0; default 0), see <see cref="CalibrateInvarDetectionThreshold"/>.</param>
    /// <param name="onlyWeighMutants">
    /// <c>true</c>: only mutant molecules are weighted by size, wild-type molecules get the uniform length probability in both
    /// profiles (INVAR2 <c>--only-weigh-mutants</c>; off by default in the script, switched on by the Nextflow pipeline).
    /// </param>
    /// <returns>The size-weighted INVAR signal estimate (ML <c>p̂</c>, LR, detection call).</returns>
    /// <exception cref="ArgumentNullException">Any reference argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// No informative molecule (tumour AF &gt; 0); a fragment length outside the window of the profile, or one with probability 0
    /// in both profiles (INVAR2 stops on both); or a zero background rate without a usable depth.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">Negative threshold or out-of-range AF / background.</exception>
    public static InvarSignalResult EstimateInvarSignalWithSize(
        IEnumerable<InvarMolecule> molecules,
        FragmentSizeProfile sizeProfile,
        double detectionThreshold = 0.0,
        bool onlyWeighMutants = false)
    {
        ArgumentNullException.ThrowIfNull(molecules);
        ArgumentNullException.ThrowIfNull(sizeProfile);
        ValidateInvarDetectionThreshold(detectionThreshold);

        var informative = new List<InvarMolecule>();
        foreach (InvarMolecule molecule in molecules)
        {
            ValidateInvarRates(
                molecule.TumorAlleleFraction, molecule.BackgroundErrorRate, molecule.BackgroundDepth, nameof(molecules));
            if (molecule.TumorAlleleFraction > 0.0)
            {
                informative.Add(molecule);
            }
        }

        if (informative.Count == 0)
        {
            throw new ArgumentException(
                "No informative molecule (tumour AF > 0) to estimate INVAR signal.", nameof(molecules));
        }

        List<InvarRow> rows = informative.ConvertAll(
            m => CreateSizedInvarRow(m, sizeProfile, onlyWeighMutants, informative.Count, nameof(molecules)));

        (double pMle, double likelihoodRatio) = SizedInvarLikelihoodRatio(rows);
        return new InvarSignalResult(
            double.NaN, pMle, likelihoodRatio, IsInvarScoreDetected(rows, likelihoodRatio, detectionThreshold), rows.Count);
    }

    private static InvarRow CreateSizedInvarRow(
        InvarMolecule molecule, FragmentSizeProfile profile, bool onlyWeighMutants, long sampleDepth, string paramName)
    {
        int length = molecule.FragmentLength;
        if (length < profile.MinLength || length > profile.MaxLength)
        {
            throw new ArgumentException(
                $"Fragment length {length} is outside the size window [{profile.MinLength}, {profile.MaxLength}].",
                paramName);
        }

        bool weighted = molecule.IsMutant || !onlyWeighMutants;
        double p0 = weighted ? profile.NormalProbability(length) : profile.UniformProbability;
        double p1 = weighted ? profile.MutantProbability(length) : profile.UniformProbability;
        if (p0 == 0.0 && p1 == 0.0)
        {
            throw new ArgumentException(
                $"Fragment length {length} has probability 0 in both size profiles.", paramName);
        }

        double e = NonZeroInvarBackground(molecule.BackgroundErrorRate, molecule.BackgroundDepth, sampleDepth, paramName);
        return InvarRow.Create(
            molecule.IsMutant ? 1.0 : 0.0, molecule.IsMutant ? 0.0 : 1.0, molecule.TumorAlleleFraction, e, p0, p1);
    }

    /// <summary>INVAR2 <c>calc_likelihood_ratio_with_RL</c>: EM estimate, with a grid search when the EM did not converge.</summary>
    private static (double P, double LikelihoodRatio) SizedInvarLikelihoodRatio(List<InvarRow> rows)
    {
        double nullLogLikelihood = InvarLogLikelihood(rows, 0.0);
        double pMle = EstimateCtDnaFractionEm(rows, InvarEmInitialP);
        double logLikelihood = InvarLogLikelihood(rows, pMle);
        if (logLikelihood < nullLogLikelihood)
        {
            // Restart the EM from a lower p, then search [0, p] and once more between the neighbours of the best point.
            double upper = EstimateCtDnaFractionEm(rows, InvarEmRestartP);
            int best = BestInvarGridIndex(rows, 0.0, upper);
            double step = upper / (InvarGridPoints - 1);
            double lowerNeighbour = Math.Max(0, best - 1) * step;
            double upperNeighbour = Math.Min(InvarGridPoints - 1, best + 1) * step;
            int finer = BestInvarGridIndex(rows, lowerNeighbour, upperNeighbour);
            pMle = lowerNeighbour + (finer * ((upperNeighbour - lowerNeighbour) / (InvarGridPoints - 1)));
            logLikelihood = InvarLogLikelihood(rows, pMle);
        }

        return (pMle, logLikelihood - nullLogLikelihood);
    }

    /// <summary>Index of the first maximum of the log-likelihood on an even grid over [from, to].</summary>
    private static int BestInvarGridIndex(List<InvarRow> rows, double from, double to)
    {
        double step = (to - from) / (InvarGridPoints - 1);
        int best = 0;
        double bestLogLikelihood = double.NegativeInfinity;
        for (int i = 0; i < InvarGridPoints; i++)
        {
            double logLikelihood = InvarLogLikelihood(rows, from + (i * step));
            if (logLikelihood > bestLogLikelihood)
            {
                bestLogLikelihood = logLikelihood;
                best = i;
            }
        }

        return best;
    }

    /// <summary>
    /// Result of INVAR patient-specific outlier suppression for one tracked locus.
    /// </summary>
    /// <param name="Locus">The tracked locus, with <see cref="InvarLocus.OutlierPass"/> set to the verdict.</param>
    /// <param name="IsOutlier">
    /// <c>true</c> when the locus carries more mutant signal than the sample-wide ctDNA estimate explains —
    /// its one-sided binomial tail probability is ≤ the Bonferroni outlier threshold (INVAR <c>OUTLIER.PASS = FALSE</c>).
    /// </param>
    /// <param name="BinomialTailProbability">
    /// One-sided binomial probability <c>P(X ≥ observed mutant reads)</c> under the sample ctDNA estimate
    /// (INVAR2 <c>binom.test(..., alternative = "greater")</c>).
    /// </param>
    public readonly record struct InvarOutlierResult(
        InvarLocus Locus,
        bool IsOutlier,
        double BinomialTailProbability);

    /// <summary>
    /// INVAR patient-specific outlier suppression. Estimates the sample ctDNA fraction from the loci that pass the locus-noise
    /// and both-strands filters and have a low allele fraction and few mutant reads, then flags any locus whose mutant-read
    /// count is a one-sided binomial outlier under that estimate.
    /// Source: INVAR2 <c>repolish</c> (R/3_outlier_suppression/outlierSuppression.R), evaluated on the selected loci:
    /// <c>P_THRESHOLD = outlierSuppression / n_distinct(loci)</c>;
    /// <c>P_ESTIMATE = max(estimate_p_EM(...), weighted.mean(AF, TUMOUR_AF))</c> over their reads (one row per read, so a locus
    /// weighs depth · tumour AF), or 0 when they carry no mutant read;
    /// <c>OUTLIER.PASS = binom.test(mutReads, DP, P_ESTIMATE, "greater")$p.value &gt; P_THRESHOLD</c>.
    /// When no locus is selected the threshold is infinite and every covered locus is an outlier, as in INVAR2.
    /// </summary>
    /// <param name="loci">Tracked loci (non-empty).</param>
    /// <param name="outlierSuppression">Family-wise outlier threshold α (default 0.05).</param>
    /// <param name="alleleFrequencyThreshold">Max per-locus plasma AF used in the ctDNA estimate (default 0.01).</param>
    /// <param name="maximumMutantReads">Max mutant reads for a locus in the ctDNA estimate (default 10).</param>
    /// <returns>Per-locus outlier verdicts in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="loci"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="loci"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold, tumour AF or background rate is out of range.</exception>
    public static IReadOnlyList<InvarOutlierResult> SuppressOutlierLoci(
        IEnumerable<InvarLocus> loci,
        double outlierSuppression = InvarDefaultOutlierSuppression,
        double alleleFrequencyThreshold = InvarDefaultAlleleFrequencyThreshold,
        int maximumMutantReads = InvarDefaultMaximumMutantReads)
    {
        ArgumentNullException.ThrowIfNull(loci);
        if (!(outlierSuppression > 0.0 && outlierSuppression <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(outlierSuppression), outlierSuppression, "Outlier suppression α must be in (0, 1].");
        }

        if (!(alleleFrequencyThreshold > 0.0 && alleleFrequencyThreshold <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(alleleFrequencyThreshold), alleleFrequencyThreshold, "AF threshold must be in (0, 1].");
        }

        if (maximumMutantReads < 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(maximumMutantReads), maximumMutantReads, "Maximum mutant reads cannot be negative.");
        }

        var materialised = loci as IReadOnlyList<InvarLocus> ?? loci.ToList();
        if (materialised.Count == 0)
        {
            throw new ArgumentException("Cannot suppress outliers in an empty locus set.", nameof(loci));
        }

        foreach (InvarLocus locus in materialised)
        {
            ValidateInvarLocus(locus, nameof(loci));
        }

        List<InvarLocus> selected = materialised
            .Where(l => l.LocusNoisePass && l.BothStrandsPass && l.TumorAlleleFraction > 0.0 && l.PlasmaTotalReads > 0
                && PlasmaAlleleFraction(l) <= alleleFrequencyThreshold && l.PlasmaAltReads <= maximumMutantReads)
            .ToList();
        double pEstimate = EstimateOutlierNullFraction(selected);
        double pThreshold = outlierSuppression / selected.Count; // +∞ for an empty selection

        var results = new List<InvarOutlierResult>(materialised.Count);
        foreach (InvarLocus locus in materialised)
        {
            int total = Math.Max(0, locus.PlasmaTotalReads);
            double tail = Infrastructure.StatisticsHelper.BinomialUpperTail(
                Math.Clamp(locus.PlasmaAltReads, 0, total), total, pEstimate);
            bool isOutlier = total > 0 && tail <= pThreshold;
            results.Add(new InvarOutlierResult(locus with { OutlierPass = !isOutlier }, isOutlier, tail));
        }

        return results;
    }

    /// <summary>Plasma allele fraction of a covered locus, alt reads clamped to the depth.</summary>
    private static double PlasmaAlleleFraction(InvarLocus locus) =>
        (double)Math.Clamp(locus.PlasmaAltReads, 0, locus.PlasmaTotalReads) / locus.PlasmaTotalReads;

    /// <summary>INVAR2 <c>repolish</c> <c>P_ESTIMATE</c> of the selected loci.</summary>
    private static double EstimateOutlierNullFraction(IReadOnlyList<InvarLocus> selected)
    {
        if (!selected.Any(l => l.PlasmaAltReads > 0))
        {
            return 0.0;
        }

        double weightedAf = 0.0;
        double weight = 0.0;
        foreach (InvarLocus locus in selected)
        {
            double locusWeight = locus.PlasmaTotalReads * locus.TumorAlleleFraction;
            weightedAf += PlasmaAlleleFraction(locus) * locusWeight;
            weight += locusWeight;
        }

        double em = EstimateCtDnaFractionEm(BuildInvarRows(selected, "loci"), InvarEmInitialP);
        return Math.Max(em, weightedAf / weight);
    }

    /// <summary>
    /// Observation of a tracked locus in a sample that does not carry the variant, used to estimate the per-locus background
    /// error rate and the locus-noise (blacklist) flag. INVAR uses the samples of the <i>other patients</i> as controls
    /// (<c>!PATIENT_SPECIFIC &amp; CASE_OR_CONTROL == 'case'</c>).
    /// Source: INVAR2 <c>createLociErrorRateTable</c> (R/1_parse/onTargetErrorRatesAndFilter.R).
    /// </summary>
    /// <param name="ControlSampleId">Identifier of the control sample this observation comes from.</param>
    /// <param name="AltForwardReads">Alt reads on the forward strand (<c>ALT_F</c>, ≥ 0).</param>
    /// <param name="AltReverseReads">Alt reads on the reverse strand (<c>ALT_R</c>, ≥ 0).</param>
    /// <param name="TotalReads">Total covering reads at the locus in this sample (<c>DP</c>, ≥ 0).</param>
    public readonly record struct ControlLocusObservation(
        string ControlSampleId,
        int AltForwardReads,
        int AltReverseReads,
        int TotalReads);

    /// <summary>
    /// Estimated background error model and locus-noise verdict for one tracked locus, derived from control samples.
    /// </summary>
    /// <param name="BackgroundErrorRate">
    /// Pooled control background allele fraction <c>BACKGROUND_AF = Σ(ALT_F+ALT_R) / Σ DP</c> across control samples; NaN when no
    /// control sample covers the locus.
    /// </param>
    /// <param name="ControlSampleCount">Number of distinct control samples observed at this locus (<c>N_SAMPLES</c>).</param>
    /// <param name="ControlSamplesWithSignal">Number of distinct control samples with ≥ 1 alt read (<c>N_SAMPLES_WITH_SIGNAL</c>).</param>
    /// <param name="LocusNoisePass">
    /// <c>true</c> when the locus is NOT recurrently noisy: signal appears in fewer than
    /// <c>controlProportion</c> of control samples AND the pooled background AF is below
    /// <c>maxBackgroundAlleleFrequency</c> (INVAR <c>LOCUS_NOISE.PASS</c>).
    /// </param>
    /// <param name="BackgroundDepth">Pooled control depth <c>DP_SUM = Σ DP</c>.</param>
    public readonly record struct LocusErrorRate(
        double BackgroundErrorRate,
        int ControlSampleCount,
        int ControlSamplesWithSignal,
        bool LocusNoisePass,
        long BackgroundDepth);

    /// <summary>
    /// Estimates a tracked locus's background error rate from control samples and computes the INVAR locus-noise (blacklist)
    /// verdict. A locus fails when alt reads recur in too many control samples, when the
    /// pooled background AF is too high, or when no control sample covers it. Source: INVAR2 <c>createLociErrorRateTable</c>
    /// (R/1_parse/onTargetErrorRatesAndFilter.R): <c>BACKGROUND_AF = Σ(ALT_F+ALT_R)/Σ DP</c>;
    /// <c>LOCUS_NOISE.PASS = (N_SAMPLES_WITH_SIGNAL / N_SAMPLES) &lt; proportion_of_controls AND
    /// BACKGROUND_AF &lt; max_background_mean_AF</c>, samples being counted with <c>n_distinct(SAMPLE_ID)</c>.
    /// </summary>
    /// <param name="controlObservations">Control-sample observations of the locus (non-empty; a sample may occur more than once).</param>
    /// <param name="controlProportion">Max fraction of control samples with signal before blacklisting (default 0.1).</param>
    /// <param name="maxBackgroundAlleleFrequency">Max pooled control background AF (default 0.01; INVAR2 uses 1 for blood spots).</param>
    /// <returns>The estimated background rate and locus-noise verdict.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="controlObservations"/> is null.</exception>
    /// <exception cref="ArgumentException">No control observation supplied, or one without a sample identifier.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is out of range.</exception>
    public static LocusErrorRate EstimateLocusBackground(
        IEnumerable<ControlLocusObservation> controlObservations,
        double controlProportion = InvarDefaultControlProportion,
        double maxBackgroundAlleleFrequency = InvarDefaultMaxBackgroundAlleleFrequency)
    {
        ArgumentNullException.ThrowIfNull(controlObservations);
        if (!(controlProportion > 0.0 && controlProportion <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(controlProportion), controlProportion, "Control proportion must be in (0, 1].");
        }

        if (!(maxBackgroundAlleleFrequency > 0.0 && maxBackgroundAlleleFrequency <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(maxBackgroundAlleleFrequency),
                maxBackgroundAlleleFrequency,
                "Maximum background allele frequency must be in (0, 1].");
        }

        long altSum = 0;
        long depthSum = 0;
        var samples = new HashSet<string>(StringComparer.Ordinal);
        var samplesWithSignal = new HashSet<string>(StringComparer.Ordinal);
        foreach (ControlLocusObservation obs in controlObservations)
        {
            if (obs.ControlSampleId is null)
            {
                throw new ArgumentException("A control observation has no sample identifier.", nameof(controlObservations));
            }

            long alt = (long)Math.Max(0, obs.AltForwardReads) + Math.Max(0, obs.AltReverseReads);
            altSum += alt;
            depthSum += Math.Max(0, obs.TotalReads);
            samples.Add(obs.ControlSampleId);
            if (alt > 0)
            {
                samplesWithSignal.Add(obs.ControlSampleId);
            }
        }

        if (samples.Count == 0)
        {
            throw new ArgumentException(
                "At least one control observation is required to estimate background.", nameof(controlObservations));
        }

        // Without control coverage the rate is undefined (R: 0/0 = NaN) and the locus cannot pass.
        double backgroundAf = depthSum == 0 ? double.NaN : (double)altSum / depthSum;
        double signalFraction = (double)samplesWithSignal.Count / samples.Count;
        bool locusNoisePass = signalFraction < controlProportion && backgroundAf < maxBackgroundAlleleFrequency;

        return new LocusErrorRate(backgroundAf, samples.Count, samplesWithSignal.Count, locusNoisePass, depthSum);
    }

    /// <summary>
    /// INVAR both-strands filter for a tracked locus: a locus passes when the alt allele is observed on BOTH the
    /// forward and reverse strands, or when there is no alt signal at all. Source: INVAR2
    /// <c>onTargetErrorRatesAndFilter.R</c> — <c>BOTH_STRANDS.PASS = ALT_F &gt; 0 &amp; ALT_R &gt; 0 | AF == 0</c>.
    /// </summary>
    /// <param name="altForwardReads">Alt reads on the forward strand (≥ 0).</param>
    /// <param name="altReverseReads">Alt reads on the reverse strand (≥ 0).</param>
    /// <returns><c>true</c> when the locus passes the both-strands filter.</returns>
    public static bool PassesBothStrandsFilter(int altForwardReads, int altReverseReads) =>
        (altForwardReads > 0) == (altReverseReads > 0);

    /// <summary>
    /// Pileup record of an off-target position (next to, but not at, a tracked locus) used to estimate the INVAR background
    /// error rates per mutation class and trinucleotide context. Supply records of non-control samples at positions that are
    /// not known SNPs (INVAR2 <c>filterForOffTarget</c>).
    /// </summary>
    /// <param name="ReferenceBase">Reference base (A, C, G, T).</param>
    /// <param name="AlternateBase">Observed alternate base, or <c>null</c> for a record without an alternate allele (<c>ALT == "."</c>).</param>
    /// <param name="Trinucleotide">Reference trinucleotide centred on the position.</param>
    /// <param name="AltForwardReads">Alt reads on the forward strand (<c>ALT_F</c>, ≥ 0).</param>
    /// <param name="AltReverseReads">Alt reads on the reverse strand (<c>ALT_R</c>, ≥ 0).</param>
    /// <param name="TotalReads">Total covering reads (<c>DP</c>, ≥ 0).</param>
    /// <param name="LocusNoisePass">Locus-noise verdict of the position (see <see cref="EstimateLocusBackground"/>).</param>
    public readonly record struct OffTargetObservation(
        char ReferenceBase,
        char? AlternateBase,
        string Trinucleotide,
        int AltForwardReads,
        int AltReverseReads,
        int TotalReads,
        bool LocusNoisePass = true);

    /// <summary>Background error rate of one mutation class in one trinucleotide context (pyrimidine strand).</summary>
    /// <param name="MutationContext">Context key as given by <see cref="ClassifySbsContext"/>, e.g. <c>A[C&gt;T]G</c>.</param>
    /// <param name="MutantReads">Pooled mutant reads of the class (<c>MUTATION_SUM_TOTAL</c>).</param>
    /// <param name="Depth">Pooled read depth of the trinucleotide (<c>TRINUCLEOTIDE_DEPTH</c>, INVAR <c>BACKGROUND_DP</c>).</param>
    /// <param name="BackgroundErrorRate"><c>BACKGROUND_AF = MutantReads / Depth</c>.</param>
    public readonly record struct InvarContextBackground(
        string MutationContext,
        long MutantReads,
        long Depth,
        double BackgroundErrorRate);

    /// <summary>
    /// Estimates the INVAR background error rates per mutation class and trinucleotide context from off-target positions: these
    /// are the rates <c>e</c> of the INVAR likelihood and of IMAFv2. Source: INVAR2 <c>calculateBackgroundError</c>,
    /// <c>missingErrorClasses</c> and <c>errorTableComplementaryClasses</c> (R/1_parse/createOnTargetMutationsTable.R) for the error-rate
    /// type the pipeline uses, <c>locus_noise.both_strands</c>:
    /// mutant reads of a class are summed over the records that pass both filters and divided by the depth of <b>all</b> passing
    /// records of the trinucleotide; classes seen only in filtered-out records get 0 mutant reads; reverse-complementary classes
    /// are then merged on the pyrimidine strand, mutant reads and depths being summed.
    /// </summary>
    /// <param name="observations">Off-target pileup records (non-null).</param>
    /// <returns>
    /// Background rates keyed by context (<see cref="ClassifySbsContext"/> notation). A class whose trinucleotide has no passing
    /// record or no depth has no rate (NA in INVAR2) and is left out.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="observations"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// A base is not A, C, G or T, reference and alternate are equal, or the trinucleotide is not centred on the reference base.
    /// </exception>
    public static IReadOnlyDictionary<string, InvarContextBackground> EstimateContextBackgrounds(
        IEnumerable<OffTargetObservation> observations)
    {
        ArgumentNullException.ThrowIfNull(observations);

        var trinucleotideDepth = new Dictionary<string, long>(StringComparer.Ordinal);
        var classReads = new Dictionary<(string Trinucleotide, char Alternate), long>();
        foreach (OffTargetObservation obs in observations)
        {
            string trinucleotide = ValidatedTrinucleotide(obs);
            bool passes = obs.LocusNoisePass && PassesBothStrandsFilter(obs.AltForwardReads, obs.AltReverseReads);
            if (passes)
            {
                trinucleotideDepth[trinucleotide] =
                    trinucleotideDepth.GetValueOrDefault(trinucleotide) + Math.Max(0, obs.TotalReads);
            }

            if (obs.AlternateBase is { } alternate)
            {
                var key = (trinucleotide, char.ToUpperInvariant(alternate));
                long reads = passes ? (long)Math.Max(0, obs.AltForwardReads) + Math.Max(0, obs.AltReverseReads) : 0L;
                classReads[key] = classReads.GetValueOrDefault(key) + reads;
            }
        }

        var merged = new Dictionary<string, (long Reads, long Depth, bool Known)>(StringComparer.Ordinal);
        foreach (((string trinucleotide, char alternate), long reads) in classReads)
        {
            string context = ClassifySbsContext(trinucleotide[0], trinucleotide[1], alternate, trinucleotide[2]);
            bool known = trinucleotideDepth.TryGetValue(trinucleotide, out long depth);
            merged[context] = merged.TryGetValue(context, out var other)
                ? (other.Reads + reads, other.Depth + depth, other.Known && known)
                : (reads, depth, known);
        }

        return merged
            .Where(kv => kv.Value.Known && kv.Value.Depth > 0)
            .ToDictionary(
                kv => kv.Key,
                kv => new InvarContextBackground(
                    kv.Key, kv.Value.Reads, kv.Value.Depth, (double)kv.Value.Reads / kv.Value.Depth),
                StringComparer.Ordinal);
    }

    private static string ValidatedTrinucleotide(OffTargetObservation observation)
    {
        const string bases = "ACGT";
        string trinucleotide = observation.Trinucleotide?.ToUpperInvariant() ?? string.Empty;
        char reference = char.ToUpperInvariant(observation.ReferenceBase);
        char? alternate = observation.AlternateBase is { } a ? char.ToUpperInvariant(a) : null;
        bool valid = trinucleotide.Length == 3
            && trinucleotide.All(b => bases.Contains(b, StringComparison.Ordinal))
            && trinucleotide[1] == reference
            && (alternate is null || (bases.Contains(alternate.Value, StringComparison.Ordinal) && alternate != reference));
        return valid
            ? trinucleotide
            : throw new ArgumentException(
                $"Invalid off-target record {observation.ReferenceBase}>{observation.AlternateBase} in '{observation.Trinucleotide}'.",
                nameof(observation));
    }

    /// <summary>
    /// INVAR contamination-risk rule: a sample whose pooled plasma allele fraction over its <b>own</b> tracked loci exceeds the
    /// threshold must not serve as a control for other patients. Source: INVAR2 <c>getContaminatedSamples</c>
    /// (R/1_parse/onTargetErrorRatesAndFilter.R): <c>Σ(ALT_F+ALT_R)/Σ DP &gt; afThreshold</c> over the loci that pass the
    /// locus-noise and both-strands filters.
    /// </summary>
    /// <param name="patientSpecificLoci">The tracked loci of the sample's own patient, observed in the sample.</param>
    /// <param name="alleleFrequencyThreshold">Allele-fraction threshold (default 0.01; the Nextflow pipeline passes 0.1).</param>
    /// <returns><c>true</c> when the sample is a contamination risk.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="patientSpecificLoci"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="alleleFrequencyThreshold"/> is outside [0, 1].</exception>
    public static bool IsInvarContaminationRisk(
        IEnumerable<InvarLocus> patientSpecificLoci,
        double alleleFrequencyThreshold = InvarDefaultAlleleFrequencyThreshold)
    {
        ArgumentNullException.ThrowIfNull(patientSpecificLoci);
        if (!(alleleFrequencyThreshold >= 0.0 && alleleFrequencyThreshold <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(alleleFrequencyThreshold), alleleFrequencyThreshold, "AF threshold must be in [0, 1].");
        }

        long alt = 0;
        long depth = 0;
        foreach (InvarLocus locus in patientSpecificLoci)
        {
            if (locus.LocusNoisePass && locus.BothStrandsPass)
            {
                alt += Math.Max(0, locus.PlasmaAltReads);
                depth += Math.Max(0, locus.PlasmaTotalReads);
            }
        }

        return depth > 0 && (double)alt / depth > alleleFrequencyThreshold;
    }

    /// <summary>INVAR score of one sample against one patient's loci, for the calibration of the detection cut-off.</summary>
    /// <param name="Score">Likelihood-ratio statistic (<see cref="InvarSignalResult.LikelihoodRatio"/>).</param>
    /// <param name="MutantReadsPresent">Whether the sample has a mutant read; without one its score counts as 0.</param>
    /// <param name="InformativeReads">Number of informative reads of the sample (<c>DP</c>).</param>
    public readonly record struct InvarScoreObservation(double Score, bool MutantReadsPresent, long InformativeReads);

    /// <summary>Control-calibrated detection cut-off of the INVAR score.</summary>
    /// <param name="ScoreThreshold">Score at or above which a sample is ctDNA-positive (<c>INVAR_SCORE_THRESHOLD</c>).</param>
    /// <param name="Specificity">Specificity at the ROC-optimal cut-point (<c>MAXIMUM_SPECIFICITY</c>).</param>
    public readonly record struct InvarDetectionCutoff(double ScoreThreshold, double Specificity);

    /// <summary>
    /// Calibrates the detection threshold of the INVAR score from patient samples (scored on their own loci) and controls (samples
    /// scored on the loci of other patients). Source: INVAR2 <c>scaleInvarScores</c> / <c>cutPointGLRT</c>
    /// (R/5_analysis/analysisCalculations.R): the ROC cut-point that maximises <c>min(specificity, sensitivity)</c>
    /// (R package OptimalCutpoints, method <c>MaxSpSe</c>; the highest specificity among tied cut-points) gives a specificity, and
    /// the threshold is the type-7 quantile of the control scores at that specificity (<c>1e-31</c> when it is 0).
    /// Controls need more than <paramref name="minimumInformativeReads"/> reads and at least as many as the shallowest patient
    /// sample. Calibrate separately with and without fragment sizes, and leave out controls taken from samples for which
    /// <see cref="IsInvarContaminationRisk"/> holds.
    /// </summary>
    /// <param name="patientScores">Scores of samples on their own patient's loci (non-empty).</param>
    /// <param name="controlScores">Scores of samples on other patients' loci.</param>
    /// <param name="minimumInformativeReads">Reads a control must exceed (default <see cref="InvarDefaultMinimumInformativeReads"/>).</param>
    /// <returns>The score threshold to pass to the estimators, and the specificity it stands for.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No patient score, no usable control score, or a NaN score.</exception>
    public static InvarDetectionCutoff CalibrateInvarDetectionThreshold(
        IEnumerable<InvarScoreObservation> patientScores,
        IEnumerable<InvarScoreObservation> controlScores,
        long minimumInformativeReads = InvarDefaultMinimumInformativeReads)
    {
        ArgumentNullException.ThrowIfNull(patientScores);
        ArgumentNullException.ThrowIfNull(controlScores);

        List<InvarScoreObservation> patients = patientScores.ToList();
        if (patients.Count == 0)
        {
            throw new ArgumentException("At least one patient score is required.", nameof(patientScores));
        }

        long minimumDepth = patients.Min(s => s.InformativeReads);
        double[] cases = patients.Select(AdjustedInvarScore).ToArray();
        double[] controls = controlScores
            .Where(s => s.InformativeReads > minimumInformativeReads && s.InformativeReads >= minimumDepth)
            .Select(AdjustedInvarScore)
            .ToArray();
        if (controls.Length == 0)
        {
            throw new ArgumentException("No control score with enough informative reads.", nameof(controlScores));
        }

        if (cases.Concat(controls).Any(s => !double.IsFinite(s)))
        {
            throw new ArgumentException("Every score must be finite.", nameof(patientScores));
        }

        // OptimalCutpoints compares the criterion after rounding to 10 decimals.
        (double Criterion, double Specificity) best = cases.Concat(controls).Distinct()
            .Select(cutoff =>
            {
                double sensitivity = (double)cases.Count(s => s >= cutoff) / cases.Length;
                double specificity = (double)controls.Count(s => s < cutoff) / controls.Length;
                return (Math.Round(Math.Min(sensitivity, specificity), 10), specificity);
            })
            .Max();

        double threshold = Infrastructure.StatisticsHelper.SampleQuantileType7(controls, best.Specificity);
        return new InvarDetectionCutoff(threshold == 0.0 ? InvarZeroScoreThreshold : threshold, best.Specificity);
    }

    /// <summary>
    /// Default number of scores computed per control sample: the sample itself and nine bootstrap resamples.
    /// Source: INVAR2 <c>--iterations</c> and nextflow.config <c>ITERATIONS</c>, both <c>10</c>.
    /// </summary>
    public const int InvarDefaultControlIterations = 10;

    /// <summary>
    /// Scores a control sample (a sample observed at the loci of another patient) for
    /// <see cref="CalibrateInvarDetectionThreshold"/>. Source: INVAR2 <c>singleIteration</c>
    /// (R/4_detection/generalisedLikelihoodRatioTest.R): the first score is that of the informative molecules themselves, each further
    /// score that of a bootstrap resample of the same size (<c>slice_sample(n = n, replace = TRUE)</c>). INVAR2 does not fix the
    /// random seed, so only the first score can be compared between implementations.
    /// </summary>
    /// <param name="molecules">Molecules of the control sample at the loci that pass the filters.</param>
    /// <param name="sizeProfile">Fragment-size profile, or <c>null</c> for the score without sizes.</param>
    /// <param name="onlyWeighMutants">See <see cref="EstimateInvarSignalWithSize"/>; ignored without a profile.</param>
    /// <param name="iterations">Number of scores (≥ 1; default <see cref="InvarDefaultControlIterations"/>).</param>
    /// <param name="seed">Seed of the resampling.</param>
    /// <returns>One score per iteration; the mutant-read flag and the read count are those of the whole sample.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="molecules"/> is null.</exception>
    /// <exception cref="ArgumentException">As for <see cref="EstimateInvarSignalWithSize"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="iterations"/> &lt; 1, or a molecule is out of range.</exception>
    public static IReadOnlyList<InvarScoreObservation> ScoreInvarControl(
        IEnumerable<InvarMolecule> molecules,
        FragmentSizeProfile? sizeProfile = null,
        bool onlyWeighMutants = false,
        int iterations = InvarDefaultControlIterations,
        int seed = 0)
    {
        ArgumentNullException.ThrowIfNull(molecules);
        ArgumentOutOfRangeException.ThrowIfLessThan(iterations, 1);

        InvarMolecule[] sample = molecules.Where(m => m.TumorAlleleFraction != 0.0).ToArray();
        bool mutantReadsPresent = sample.Any(m => m.IsMutant);
        var random = new Random(seed);
        var scores = new List<InvarScoreObservation>(iterations);
        for (int iteration = 0; iteration < iterations; iteration++)
        {
            InvarMolecule[] drawn = iteration == 0 ? sample : random.GetItems(sample, sample.Length);
            InvarSignalResult result = sizeProfile is null
                ? EstimateInvarSignal(drawn.Select(AsSingleReadLocus))
                : EstimateInvarSignalWithSize(drawn, sizeProfile, onlyWeighMutants: onlyWeighMutants);
            scores.Add(new InvarScoreObservation(result.LikelihoodRatio, mutantReadsPresent, sample.Length));
        }

        return scores;
    }

    private static InvarLocus AsSingleReadLocus(InvarMolecule molecule) =>
        new(molecule.IsMutant ? 1 : 0, 1, molecule.TumorAlleleFraction, molecule.BackgroundErrorRate)
        {
            BackgroundDepth = molecule.BackgroundDepth,
        };

    private static double AdjustedInvarScore(InvarScoreObservation observation) =>
        observation.MutantReadsPresent ? observation.Score : 0.0;

    #endregion

}
