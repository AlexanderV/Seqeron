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
    /// Decides whether ctDNA is detectable: the Poisson detection probability p = 1 − e^(−n·d·k)
    /// (<see cref="CtDnaDetectionProbability"/>) must reach <paramref name="minDetectionProbability"/>. Source:
    /// the Poisson detection model (US Patent 11,085,084 B2; Avanzini et al. 2020) gives the probability; the 0.95
    /// default is the conventional 95% operating point, not part of the model. The model has no lower limit on λ:
    /// λ is an expectation, and at λ = 0.5 at least one mutant molecule is still sampled with probability 0.39.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n (≥ 0).</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d ∈ [0, 1].</param>
    /// <param name="reporterCount">Independent tumour reporters k (≥ 1). Default 1.</param>
    /// <param name="minDetectionProbability">Minimum p to call detected; default <see cref="DefaultCtDnaDetectionProbability"/> (0.95).</param>
    /// <param name="requireExpectedMolecule">
    /// Additionally require at least one expected mutant molecule (λ ≥ 1), a stricter caller-chosen rule that is not
    /// part of the published model. Default <c>false</c>. It can only matter for
    /// <paramref name="minDetectionProbability"/> &lt; 1 − e^(−1) ≈ 0.632.
    /// </param>
    /// <returns><c>true</c> if p ≥ <paramref name="minDetectionProbability"/> (and λ ≥ 1 when requested); otherwise <c>false</c>.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Domain limits of <see cref="CtDnaDetectionProbability"/>, or <paramref name="minDetectionProbability"/> ∉ (0, 1].
    /// </exception>
    public static bool IsCtDnaDetected(
        int genomeEquivalents,
        double mutantAlleleFraction,
        int reporterCount = 1,
        double minDetectionProbability = DefaultCtDnaDetectionProbability,
        bool requireExpectedMolecule = false)
    {
        if (double.IsNaN(minDetectionProbability) || minDetectionProbability <= 0.0 || minDetectionProbability > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(minDetectionProbability), minDetectionProbability,
                "Minimum detection probability must be in (0, 1].");
        }

        double lambda = ExpectedMutantMolecules(genomeEquivalents, mutantAlleleFraction, reporterCount);
        if (requireExpectedMolecule && lambda < MinExpectedMutantMolecules)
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
    /// For loci with other multiplicities or copy numbers use <see cref="CalculateTumorFractionFromCopyNumber"/>.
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
    /// Estimates the ctDNA tumour fraction from clonal somatic mutations with known multiplicity m and tumour total
    /// copy number n: each plasma VAF v is inverted with the canonical <see cref="EstimatePurity"/> relation
    /// <code>
    /// π = 2·v / (m + 2·v − n·v)
    /// </code>
    /// (Antonello et al. 2024, CNAqc, <i>Genome Biology</i> 25:38; <c>purity_estimation_fun</c> in the CNAqc source),
    /// and the per-variant values are averaged, so that m = 1, n = 2 gives the same result as
    /// <see cref="CalculateTumorFraction"/>. The tumour fraction is the fraction of tumour <i>genomes</i> (cells)
    /// contributing to the cfDNA, i.e. the plasma analogue of purity; the tumour-derived share of the DNA
    /// <i>molecules</i> at a locus is π·n / (2(1−π) + π·n), which differs from π where n ≠ 2.
    /// </summary>
    /// <param name="variants">Clonal somatic mutations with plasma VAF, multiplicity and copy numbers.</param>
    /// <returns>Mean per-variant tumour fraction ∈ [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="variants"/> is empty (tumour fraction undefined).</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A variant is outside the domain of <see cref="EstimatePurity"/> or its VAF implies a tumour fraction &gt; 1.
    /// </exception>
    public static double CalculateTumorFractionFromCopyNumber(IEnumerable<PurityVariant> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        double sum = 0.0;
        int count = 0;
        foreach (PurityVariant variant in variants)
        {
            sum += EstimatePurityFromAlleleSpecificVaf(variant);
            count++;
        }

        if (count == 0)
        {
            throw new ArgumentException(
                "Cannot estimate tumour fraction from an empty variant set.", nameof(variants));
        }

        return sum / count;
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
    /// <exception cref="ArgumentException">The alternate reads are negative or exceed the total reads.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minSupportingReads"/> is below 1.</exception>
    public static bool IsVariantDetected(TumorMarker marker, int minSupportingReads = DefaultMrdMinSupportingReads)
    {
        if (minSupportingReads < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(minSupportingReads), minSupportingReads, "Minimum supporting reads must be at least 1.");
        }

        ValidateReadCounts(marker.PlasmaAltReads, marker.PlasmaTotalReads, nameof(marker));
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
    /// <exception cref="ArgumentException">
    /// <paramref name="tumorMarkers"/> is empty (no panel to interrogate), or the alternate reads of a marker are negative or
    /// exceed its total reads.
    /// </exception>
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
            ValidateReadCounts(marker.PlasmaAltReads, marker.PlasmaTotalReads, nameof(tumorMarkers));
            if (IsVariantDetected(marker, minSupportingReads))
            {
                detectedCount++;
            }

            trackedCount++;
            altReadSum += marker.PlasmaAltReads;
            totalReadSum += marker.PlasmaTotalReads;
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
    /// <exception cref="ArgumentException">A timepoint panel is empty, or a marker has invalid read counts.</exception>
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
    /// <exception cref="ArgumentException">The alternate reads of a locus are negative or exceed its total reads.</exception>
    public static double IntegratedMutantAlleleFractionV2(IEnumerable<InvarLocus> loci)
    {
        ArgumentNullException.ThrowIfNull(loci);

        double weightedSum = 0.0;
        long totalDepth = 0;
        var contexts = new Dictionary<string, (long Alt, long Depth, double Background)>(StringComparer.Ordinal);
        foreach (InvarLocus locus in loci)
        {
            ValidateReadCounts(locus.PlasmaAltReads, locus.PlasmaTotalReads, nameof(loci));
            int total = locus.PlasmaTotalReads;
            if (total == 0 || !locus.PassesInvarFilters)
            {
                continue;
            }

            int alt = locus.PlasmaAltReads;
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
    /// Invalid read counts, no informative locus (tumour AF &gt; 0, covered, filters passed), or a zero background rate whose depth is unknown or 1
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

    private static void ValidateInvarLocus(InvarLocus locus, string paramName)
    {
        ValidateReadCounts(locus.PlasmaAltReads, locus.PlasmaTotalReads, paramName);
        ValidateInvarRates(locus.TumorAlleleFraction, locus.BackgroundErrorRate, locus.BackgroundDepth, paramName);
    }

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

    /// <summary>Builds one likelihood row per locus with zero background rates replaced.</summary>
    private static List<InvarRow> BuildInvarRows(IEnumerable<InvarLocus> informativeLoci, string paramName)
    {
        List<InvarLocus> kept = informativeLoci.ToList();
        long sampleDepth = kept.Sum(l => (long)l.PlasmaTotalReads);
        var rows = new List<InvarRow>(kept.Count);
        foreach (InvarLocus locus in kept)
        {
            int alt = locus.PlasmaAltReads;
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
        /// Rebuilds a profile from length probabilities that were read off an existing profile with
        /// <see cref="MutantProbability"/> / <see cref="NormalProbability"/> — the inverse of those accessors, so that a
        /// profile can travel through a serialising boundary (e.g. the MCP server of MCP-ONCO-001) and come back
        /// unchanged. It smooths nothing and normalises nothing: the probabilities are stored as supplied, so a profile
        /// whose mass inside the window is below 1 (as <see cref="FromKernelDensity"/> produces, INVAR2 does not
        /// renormalise) is preserved exactly. A length without an entry keeps the uniform fallback of
        /// <see cref="MutantProbability"/>.
        /// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
        /// </summary>
        /// <param name="mutantProbabilities">Per-length probability of a tumour-derived (mutant) molecule.</param>
        /// <param name="normalProbabilities">Per-length probability of a wild-type (normal) molecule.</param>
        /// <param name="minLength">Minimum fragment length in the size window (INVAR2 default 60).</param>
        /// <param name="maxLength">Maximum fragment length in the size window (INVAR2 default 300).</param>
        /// <returns>The profile carrying exactly these probabilities.</returns>
        /// <exception cref="ArgumentNullException">Either probability map is null.</exception>
        /// <exception cref="ArgumentException">A probability is not a finite number in [0, 1].</exception>
        /// <exception cref="ArgumentOutOfRangeException">The size window is invalid, or a length lies outside it.</exception>
        public static FragmentSizeProfile FromProbabilities(
            IReadOnlyDictionary<int, double> mutantProbabilities,
            IReadOnlyDictionary<int, double> normalProbabilities,
            int minLength = InvarDefaultMinFragmentLength,
            int maxLength = InvarDefaultMaxFragmentLength)
        {
            ArgumentNullException.ThrowIfNull(mutantProbabilities);
            ArgumentNullException.ThrowIfNull(normalProbabilities);
            ValidateWindow(minLength, maxLength);

            return new FragmentSizeProfile(
                (ValidatedProbabilities(mutantProbabilities, minLength, maxLength, nameof(mutantProbabilities)),
                    ValidatedProbabilities(normalProbabilities, minLength, maxLength, nameof(normalProbabilities))),
                minLength,
                maxLength);
        }

        private static Dictionary<int, double> ValidatedProbabilities(
            IReadOnlyDictionary<int, double> probabilities,
            int minLength,
            int maxLength,
            string paramName)
        {
            var copy = new Dictionary<int, double>(probabilities.Count);
            foreach ((int length, double probability) in probabilities)
            {
                if (length < minLength || length > maxLength)
                {
                    throw new ArgumentOutOfRangeException(
                        paramName, length, "A fragment length lies outside the size window.");
                }

                if (!double.IsFinite(probability) || probability < 0.0 || probability > 1.0)
                {
                    throw new ArgumentException(
                        "A length probability must be a finite number in [0, 1].", paramName);
                }

                copy[length] = probability;
            }

            return copy;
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

        internal static void ValidateWindow(int minLength, int maxLength)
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
    /// <exception cref="ArgumentException"><paramref name="loci"/> is empty, or a locus has invalid read counts.</exception>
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
            int total = locus.PlasmaTotalReads;
            double tail = Infrastructure.StatisticsHelper.BinomialUpperTail(
                locus.PlasmaAltReads, total, pEstimate);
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
    /// <exception cref="ArgumentException">No control observation supplied, or one without a sample identifier or with invalid read counts.</exception>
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

            long alt = ValidatedStrandReads(obs.AltForwardReads, obs.AltReverseReads, obs.TotalReads, nameof(controlObservations));
            altSum += alt;
            depthSum += obs.TotalReads;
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
    /// A base is not A, C, G or T, reference and alternate are equal, the trinucleotide is not centred on the reference base, or
    /// the alternate reads are negative or exceed the depth.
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
            long altReads = ValidatedStrandReads(obs.AltForwardReads, obs.AltReverseReads, obs.TotalReads, nameof(observations));
            bool passes = obs.LocusNoisePass && PassesBothStrandsFilter(obs.AltForwardReads, obs.AltReverseReads);
            if (passes)
            {
                trinucleotideDepth[trinucleotide] =
                    trinucleotideDepth.GetValueOrDefault(trinucleotide) + obs.TotalReads;
            }

            if (obs.AlternateBase is { } alternate)
            {
                var key = (trinucleotide, char.ToUpperInvariant(alternate));
                long reads = passes ? altReads : 0L;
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
    /// <exception cref="ArgumentException">The alternate reads of a locus are negative or exceed its total reads.</exception>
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
            ValidateReadCounts(locus.PlasmaAltReads, locus.PlasmaTotalReads, nameof(patientSpecificLoci));
            if (locus.LocusNoisePass && locus.BothStrandsPass)
            {
                alt += locus.PlasmaAltReads;
                depth += locus.PlasmaTotalReads;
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
    /// <returns>
    /// One score per iteration; the mutant-read flag and the read count are those of the whole sample. The read count is the
    /// number of molecules given; INVAR2 counts the reads they were selected from
    /// (<see cref="InvarMoleculeSelection.InformativeReads"/>).
    /// </returns>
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

    #region Clonal hematopoiesis: published panels, WHO driver criteria, cfDNA–WBC origin (ONCO-CHIP-001)

    /// <summary>
    /// The 15 canonical clonal-hematopoiesis genes of Razavi et al. (2019), <i>Nat Med</i> 25:1928–1937 (<c>chip_genes</c> in the
    /// paper's code, ndbrown6/MSK-GRAIL-TECHVAL, <c>R/0_exec_config.R</c>).
    /// </summary>
    public static readonly IReadOnlyCollection<string> RazaviChipGenes = new[]
    {
        "DNMT3A", "TET2", "ASXL1", "PPM1D", "TP53", "JAK2", "RUNX1", "SF3B1", "SRSF2", "IDH1", "IDH2", "U2AF1", "CBL",
        "ATM", "CHEK2",
    };

    /// <summary>Protein-level class of a mutation, as distinguished by the WHO CH driver criteria.</summary>
    public enum ChipMutationClass
    {
        /// <summary>Frameshift insertion or deletion.</summary>
        Frameshift,

        /// <summary>Premature stop codon.</summary>
        Nonsense,

        /// <summary>Splice-site mutation.</summary>
        SpliceSite,

        /// <summary>Single amino-acid substitution.</summary>
        Missense,

        /// <summary>In-frame deletion.</summary>
        InFrameDeletion,

        /// <summary>In-frame insertion or duplication.</summary>
        InFrameInsertion,

        /// <summary>In-frame deletion–insertion.</summary>
        InFrameDelins,

        /// <summary>Any other change (synonymous, UTR, intronic, …); never a WHO CH driver.</summary>
        Other,
    }

    /// <summary>The protein-level description of a mutation on the WHO reference transcript of its gene.</summary>
    /// <param name="Class">Mutation class.</param>
    /// <param name="FirstResidue">First affected residue (1-based), or <c>null</c> when unknown.</param>
    /// <param name="LastResidue">Last affected residue; <c>null</c> = <paramref name="FirstResidue"/>. For an insertion, the two flanking residues.</param>
    /// <param name="ReferenceResidue">One-letter reference residue of a substitution, or <c>null</c>.</param>
    /// <param name="AlternateResidues">One-letter substituted or inserted residue(s), or <c>null</c>.</param>
    /// <param name="Exon">Exon number, or <c>null</c> when unknown.</param>
    public readonly record struct ChipMutation(
        ChipMutationClass Class,
        int? FirstResidue = null,
        int? LastResidue = null,
        string? ReferenceResidue = null,
        string? AlternateResidues = null,
        int? Exon = null);

    /// <summary>Outcome of the WHO CH driver-mutation criteria.</summary>
    public enum ChipDriverStatus
    {
        /// <summary>The mutation does not meet the criteria, or the gene is not in the table.</summary>
        NotDriver,

        /// <summary>The mutation meets the criteria.</summary>
        Driver,

        /// <summary>
        /// Not decidable: the residue or exon that the criterion needs was not supplied, or the table itself gives no
        /// coordinates (ZBTB33: "Missense involving functional domains").
        /// </summary>
        Undetermined,
    }

    // One row of WHO Table S1. Residue and exon intervals are closed. Truncating = frameshift / nonsense / splice-site.
    private sealed record WhoDriverRule(string Gene)
    {
        public bool Truncating { get; init; }
        public bool FrameshiftOnly { get; init; }
        public (int First, int Last)? TruncatingExons { get; init; }
        public (int First, int Last)? TruncatingResidues { get; init; }
        public (int First, int Last)[] Missense { get; init; } = [];
        public (int First, int Last)? MissenseExons { get; init; }
        public bool MissenseUnspecified { get; init; }
        public string[] Substitutions { get; init; } = [];
        public (int First, int Last)? InFrameWithin { get; init; }
        public (int First, int Last)? DeletionWithin { get; init; }
        public (int First, int Last)[] ExactDeletions { get; init; } = [];
        public int? InsertionAt { get; init; }
        public (int First, int Last, string Inserted)? ExactDelins { get; init; }
    }

    private static readonly IReadOnlyDictionary<string, WhoDriverRule> WhoDriverRules = new WhoDriverRule[]
    {
        new("DNMT3A") { Truncating = true, Missense = [(292, 350), (482, 614), (634, 912)] },
        new("TET2") { Truncating = true, Missense = [(1104, 1481), (1843, 2002)] },
        new("ASXL1") { Truncating = true, TruncatingExons = (11, 12) },
        new("JAK2") { Substitutions = ["V617F"], Missense = [(536, 547)], InFrameWithin = (536, 547) },
        new("TP53") { Truncating = true, Missense = [(72, 72), (95, 288), (337, 337)] },
        new("SF3B1") { Missense = [(529, 1201)] },
        new("PPM1D") { Truncating = true, TruncatingExons = (5, 6) },
        new("SRSF2") { Missense = [(95, 95)], DeletionWithin = (95, 95) },
        new("ZBTB33") { MissenseUnspecified = true },
        new("IDH1") { Missense = [(132, 132)] },
        new("IDH2") { Missense = [(140, 140), (172, 172)] },
        new("U2AF1") { Missense = [(34, 34), (156, 156), (157, 157)] },
        new("KRAS") { Missense = [(12, 12), (13, 13), (61, 61), (146, 146)] },
        new("NRAS") { Missense = [(12, 12), (13, 13), (61, 61)] },
        new("CTCF") { Truncating = true, Substitutions = ["R377C", "R377H", "P378A", "P378L"] },
        new("CBL") { Missense = [(345, 434)] },
        new("GNB1") { Missense = [(57, 57), (53, 53), (81, 81)] },
        new("BRCC3") { Truncating = true },
        new("PTPN11") { Missense = [(58, 76), (491, 510)] },
        new("GNAS") { Missense = [(201, 201)] },
        new("BCOR") { Truncating = true },
        new("BCORL1") { Truncating = true },
        new("BRAF") { Missense = [(590, 615), (469, 469)] },
        new("CALR") { Truncating = true, FrameshiftOnly = true, TruncatingExons = (9, 9) },
        new("CEBPA") { Truncating = true },
        new("CREBBP") { Truncating = true },
        new("CSF1R") { Missense = [(301, 301), (969, 969)] },
        new("CSF3R") { Truncating = true, TruncatingResidues = (741, 791), Substitutions = ["T615A", "T618I"] },
        new("CUX1") { Truncating = true },
        new("ETV6") { Truncating = true },
        new("EZH2") { Truncating = true, Missense = [(617, 732)] },
        new("GATA2")
        {
            Truncating = true,
            Substitutions =
            [
                "R293Q", "N317H", "A318T", "A318V", "A318G", "G320D", "L321P", "L321F", "L321V", "Q328P", "R330Q", "R361L",
                "L359V", "A372T", "R384G", "R384K",
            ],
        },
        new("JAK3") { Substitutions = ["M511T", "M511I", "A572V", "A572T", "A573V", "R657Q", "V715I", "V715A"] },
        new("KDM6A") { Truncating = true },
        new("KIT")
        {
            InsertionAt = 503,
            ExactDeletions = [(560, 560), (579, 579), (551, 559)],
            Substitutions =
            [
                "V559A", "V559D", "V559G", "V559I", "V560D", "V560A", "V560G", "V560E", "E561K", "P627L", "P627T", "R634W",
                "K642E", "K642Q", "V654A", "V654E", "H697Y", "H697D", "E761D", "K807R", "D816H", "D816Y", "D816F", "D816I",
                "D816V",
            ],
        },
        new("KMT2A") { Truncating = true },
        new("MPL")
        {
            ExactDeletions = [(513, 513)],
            ExactDelins = (515, 518, "KT"),
            Substitutions =
            [
                "S505G", "S505N", "S505C", "L510P", "W515A", "W515R", "W515K", "W515S", "W515L", "A519T", "A519V", "Y591D",
            ],
        },
        new("MYD88") { Substitutions = ["L265P"] },
        new("NOTCH1") { Truncating = true, TruncatingExons = (26, 34), MissenseExons = (26, 34) },
        new("PHF6") { Truncating = true },
        new("PIGA") { Truncating = true },
        new("PRPF40B") { Truncating = true },
        new("PTEN") { Truncating = true },
        new("RAD21") { Truncating = true },
        new("RUNX1")
        {
            Truncating = true,
            Substitutions =
            [
                "S73F", "H78Q", "H78L", "R80C", "R80P", "R80H", "L85Q", "P86L", "P86H", "S114L", "D133Y", "L134P", "R135G",
                "R135K", "R135S", "R139Q", "R142S", "A165V", "R174Q", "R177L", "R177Q", "A224T", "D171G", "D171V", "D171N",
                "R205W", "R223C",
            ],
        },
        new("SETBP1") { Substitutions = ["D868N", "D868T", "S869N", "G870S", "I871T", "D880N", "D880Q"] },
        new("SF1") { Truncating = true },
        new("SF3A1") { Truncating = true },
        new("SMC1A") { Missense = [(96, 96), (586, 586)] },
        new("SMC3") { Truncating = true },
        new("STAG2") { Truncating = true },
        new("STAT3") { Missense = [(580, 670)] },
        new("U2AF2") { Missense = [(149, 231), (259, 337), (381, 462)] },
        new("WT1") { Truncating = true },
        new("ZRSR2") { Truncating = true },
    }.ToDictionary(rule => rule.Gene, StringComparer.OrdinalIgnoreCase);

    /// <summary>
    /// Genes with clonal-haematopoiesis driver mutations in the WHO classification, 5th edition: Khoury et al. (2022),
    /// <i>Leukemia</i> 36:1703–1719, Supplemental Table S1 ("Examples of clonal haematopoiesis driver mutations").
    /// </summary>
    public static readonly IReadOnlyCollection<string> WhoChipGenes = WhoDriverRules.Values.Select(rule => rule.Gene).ToArray();

    /// <summary>
    /// Applies the "Criteria for classification as a CH driver mutation" of the WHO classification, 5th edition
    /// (Khoury et al. 2022, <i>Leukemia</i> 36:1703–1719, Supplemental Table S1) to one mutation. Residue and exon numbers refer
    /// to the reference transcript listed in that table (e.g. DNMT3A NM_022552, TP53 NM_001126112).
    /// </summary>
    /// <param name="gene">HGNC gene symbol (case-insensitive); null/empty ⇒ <see cref="ChipDriverStatus.NotDriver"/>.</param>
    /// <param name="mutation">Protein-level description of the mutation.</param>
    /// <returns>Whether the mutation is a WHO CH driver, or <see cref="ChipDriverStatus.Undetermined"/> when a needed coordinate is missing.</returns>
    public static ChipDriverStatus ClassifyWhoChipDriver(string? gene, ChipMutation mutation)
    {
        if (string.IsNullOrEmpty(gene) || !WhoDriverRules.TryGetValue(gene, out WhoDriverRule? rule))
        {
            return ChipDriverStatus.NotDriver;
        }

        int? first = mutation.FirstResidue;
        int? last = mutation.LastResidue ?? first;
        switch (mutation.Class)
        {
            case ChipMutationClass.Frameshift or ChipMutationClass.Nonsense or ChipMutationClass.SpliceSite:
                return ClassifyWhoTruncation(rule, mutation);

            case ChipMutationClass.Missense:
                return ClassifyWhoMissense(rule, mutation);

            case ChipMutationClass.InFrameDeletion:
                return AnyOf(
                    Overlaps(first, last, rule.InFrameWithin),
                    Overlaps(first, last, rule.DeletionWithin),
                    ClassifyExactDeletion(rule, first, last));

            case ChipMutationClass.InFrameInsertion:
                return AnyOf(
                    Overlaps(first, last, rule.InFrameWithin),
                    rule.InsertionAt is { } site ? Overlaps(first, last, (site, site)) : ChipDriverStatus.NotDriver);

            case ChipMutationClass.InFrameDelins:
                return AnyOf(Overlaps(first, last, rule.InFrameWithin), ClassifyExactDelins(rule, mutation, first, last));

            default:
                return ChipDriverStatus.NotDriver;
        }
    }

    private static ChipDriverStatus ClassifyWhoTruncation(WhoDriverRule rule, ChipMutation mutation)
    {
        if (!rule.Truncating || (rule.FrameshiftOnly && mutation.Class != ChipMutationClass.Frameshift))
        {
            return ChipDriverStatus.NotDriver;
        }

        if (rule.TruncatingExons is { } exons)
        {
            return Within(mutation.Exon, exons);
        }

        return rule.TruncatingResidues is { } residues ? Within(mutation.FirstResidue, residues) : ChipDriverStatus.Driver;
    }

    private static ChipDriverStatus ClassifyExactDeletion(WhoDriverRule rule, int? first, int? last)
    {
        if (rule.ExactDeletions.Length == 0)
        {
            return ChipDriverStatus.NotDriver;
        }

        return first is { } f && last is { } l ? Decide(rule.ExactDeletions.Contains((f, l))) : ChipDriverStatus.Undetermined;
    }

    private static ChipDriverStatus ClassifyWhoMissense(WhoDriverRule rule, ChipMutation mutation)
    {
        ChipDriverStatus byResidue = ChipDriverStatus.NotDriver;
        foreach ((int First, int Last) interval in rule.Missense)
        {
            byResidue = AnyOf(byResidue, Within(mutation.FirstResidue, interval));
        }

        ChipDriverStatus bySubstitution = ChipDriverStatus.NotDriver;
        if (rule.Substitutions.Length > 0)
        {
            bySubstitution = mutation is { FirstResidue: { } position, ReferenceResidue: { } from, AlternateResidues: { } to }
                ? Decide(rule.Substitutions.Contains(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"{from}{position}{to}"), StringComparer.OrdinalIgnoreCase))
                : ChipDriverStatus.Undetermined;
        }

        return AnyOf(
            byResidue,
            bySubstitution,
            rule.MissenseExons is { } exons ? Within(mutation.Exon, exons) : ChipDriverStatus.NotDriver,
            rule.MissenseUnspecified ? ChipDriverStatus.Undetermined : ChipDriverStatus.NotDriver);
    }

    private static ChipDriverStatus ClassifyExactDelins(WhoDriverRule rule, ChipMutation mutation, int? first, int? last)
    {
        if (rule.ExactDelins is not { } delins)
        {
            return ChipDriverStatus.NotDriver;
        }

        if (first is null || mutation.AlternateResidues is null)
        {
            return ChipDriverStatus.Undetermined;
        }

        return Decide(first == delins.First && last == delins.Last
            && string.Equals(mutation.AlternateResidues, delins.Inserted, StringComparison.OrdinalIgnoreCase));
    }

    private static ChipDriverStatus Decide(bool met) => met ? ChipDriverStatus.Driver : ChipDriverStatus.NotDriver;

    private static ChipDriverStatus Within(int? value, (int First, int Last) interval) =>
        value is { } v ? Decide(v >= interval.First && v <= interval.Last) : ChipDriverStatus.Undetermined;

    private static ChipDriverStatus Overlaps(int? first, int? last, (int First, int Last)? interval)
    {
        if (interval is not { } i)
        {
            return ChipDriverStatus.NotDriver;
        }

        return first is { } f && last is { } l ? Decide(f <= i.Last && l >= i.First) : ChipDriverStatus.Undetermined;
    }

    // Logical OR of criteria: one met criterion is enough; an undecidable one prevents a definite "no".
    private static ChipDriverStatus AnyOf(params ReadOnlySpan<ChipDriverStatus> statuses)
    {
        if (statuses.Contains(ChipDriverStatus.Driver))
        {
            return ChipDriverStatus.Driver;
        }

        return statuses.Contains(ChipDriverStatus.Undetermined) ? ChipDriverStatus.Undetermined : ChipDriverStatus.NotDriver;
    }

    /// <summary>
    /// Selects the variants of a blood sample that meet the CHIP definition of the WHO classification, 5th edition (Khoury et al.
    /// 2022): a mutation that fulfils the CH driver criteria (<see cref="ClassifyWhoChipDriver"/>) at VAF ≥ 2%, or ≥ 4% for an
    /// X-linked gene in a male. The remaining, clinical part of the definition (no diagnosed haematologic disorder, no
    /// unexplained cytopenia) is a property of the patient, not of the variant.
    /// </summary>
    /// <param name="variants">Blood variants with their protein-level description (non-null).</param>
    /// <param name="isMale">Whether the patient is male (selects the X-linked threshold).</param>
    /// <returns>The variants that meet the definition, in input order; undetermined mutations are not included.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    public static IReadOnlyList<ChipVariant> IdentifyWhoChipDrivers(
        IEnumerable<(ChipVariant Variant, ChipMutation Mutation)> variants, bool isMale)
    {
        ArgumentNullException.ThrowIfNull(variants);
        return variants
            .Where(v => MeetsChipVaf(v.Variant, ChipVafThreshold, isMale)
                && ClassifyWhoChipDriver(v.Variant.Gene, v.Mutation) == ChipDriverStatus.Driver)
            .Select(v => v.Variant)
            .ToList();
    }

    /// <summary>
    /// Parameters of the cfDNA–WBC origin call (<see cref="CallCfDnaVariantOrigin"/>): the joint model of GRAIL's assay
    /// (US 11,961,589 B2, section VI) and the label rules of Razavi et al. (2019) (<c>label_bio_source</c>).
    /// </summary>
    public sealed record CfDnaOriginModel
    {
        /// <summary>
        /// Breast and prostate cancer: k rises from 1.9 at WBC AF 0 to 3 at 1/3 (US 11,961,589 B2 Fig. 13, curve 1310, read from
        /// the drawing), posterior threshold 0.79 (Razavi et al. 2019 code, <c>gdna_params</c>).
        /// </summary>
        public static CfDnaOriginModel BreastProstate { get; } = new() { MinPosterior = 0.79 };

        /// <summary>Lung cancer: k rises from 1.7 (Fig. 13, curve 1320) to 3, posterior threshold 0.82 (<c>gdna_params</c>).</summary>
        public static CfDnaOriginModel Lung { get; } = new() { FoldAtZero = 1.7, MinPosterior = 0.82 };

        /// <summary>k at a WBC allele frequency of 0 (default 1.9, the stricter of the two published curves); ≥ 0.</summary>
        public double FoldAtZero { get; init; } = 1.9;

        /// <summary>k at and above <see cref="FoldHinge"/> (3); ≥ 0.</summary>
        public double MaxFold { get; init; } = 3.0;

        /// <summary>WBC allele frequency from which k is constant (1/3); in (0, 1].</summary>
        public double FoldHinge { get; init; } = 1.0 / 3.0;

        /// <summary>
        /// Posterior P(AF<sub>cfDNA</sub> ≥ k·AF<sub>WBC</sub>) below which a variant is not separable from the WBC (default 0.8,
        /// the paper's fixed threshold); in [0, 1].
        /// </summary>
        public double MinPosterior { get; init; } = 0.8;

        /// <summary>Mean plasma error rate per read, m in noise ~ NB(mean m·depth, size r); assay-specific, default 0 (no noise); ≥ 0.</summary>
        public double CfDnaNoiseRate { get; init; }

        /// <summary>Plasma noise dispersion r (NB size); &gt; 0, default ∞ (Poisson noise).</summary>
        public double CfDnaNoiseDispersion { get; init; } = double.PositiveInfinity;

        /// <summary>Mean WBC error rate per read; assay-specific, default 0 (no noise); ≥ 0.</summary>
        public double WbcNoiseRate { get; init; }

        /// <summary>WBC noise dispersion r (NB size); &gt; 0, default ∞ (Poisson noise).</summary>
        public double WbcNoiseDispersion { get; init; } = double.PositiveInfinity;

        /// <summary>Minimum plasma depth (200); lower depths are labelled <see cref="CfDnaOrigin.LowDepth"/>.</summary>
        public int MinCfDnaDepth { get; init; } = 200;

        /// <summary>WBC allele frequency AD/(depth + 0.5) above which a variant is germline (0.15, <c>germline_alpha</c>).</summary>
        public double GermlineWbcFrequency { get; init; } = 0.15;

        /// <summary>WBC evidence score AD/√(AD + 2) that must be exceeded for the ratio rule (2).</summary>
        public double WbcScoreThreshold { get; init; } = 2.0;

        /// <summary>Smoothed cfDNA/WBC frequency ratio below which a variant with WBC evidence is WBC-matched (4).</summary>
        public double MaxWbcMatchedRatio { get; init; } = 4.0;

        /// <summary>Base-quality score below which a variant is <see cref="CfDnaOrigin.LowQuality"/> (60, <c>update_filter</c>).</summary>
        public double MinQuality { get; init; } = 60.0;

        /// <summary>
        /// Mean squared distance of the WBC allele frequencies of a variant from the nearest of 0, 0.5 and 1 below which a germline
        /// variant fits a diploid genotype (0.005, <c>delta_germ</c>).
        /// </summary>
        public double MaxGermlineDeviation { get; init; } = 0.005;

        /// <summary>
        /// Fraction of the patients with a posterior below the threshold at one variant, above which it is a recurrent
        /// <see cref="CfDnaOrigin.Artifact"/> (0.05). Used by <see cref="CallCfDnaCohortOrigin"/> only; 1 switches the rule off.
        /// </summary>
        public double MaxWbcFilteredRecurrence { get; init; } = 0.05;

        /// <summary>Alternate reads in the biopsy that must be exceeded for <see cref="CfDnaSource.BiopsyReads"/> (2, <c>bam_read_count_cutoff</c>).</summary>
        public int BiopsyAltReadCutoff { get; init; } = 2;

        /// <summary>How the source is derived from the label (default <see cref="CfDnaSourceRule.PublishedAnalysis"/>).</summary>
        public CfDnaSourceRule SourceRule { get; init; }

        /// <summary>The multiplier k for an observed WBC allele frequency: linear up to <see cref="FoldHinge"/>, then constant.</summary>
        /// <param name="wbcAlleleFrequency">Observed WBC allele frequency in [0, 1].</param>
        public double FoldFor(double wbcAlleleFrequency) =>
            wbcAlleleFrequency >= FoldHinge
                ? MaxFold
                : FoldAtZero + ((MaxFold - FoldAtZero) * wbcAlleleFrequency / FoldHinge);

        internal void Validate(string parameterName)
        {
            bool valid = FoldAtZero >= 0 && MaxFold >= 0 && double.IsFinite(FoldAtZero) && double.IsFinite(MaxFold)
                && FoldHinge > 0 && FoldHinge <= 1
                && MinPosterior >= 0 && MinPosterior <= 1
                && CfDnaNoiseRate >= 0 && double.IsFinite(CfDnaNoiseRate) && CfDnaNoiseDispersion > 0
                && WbcNoiseRate >= 0 && double.IsFinite(WbcNoiseRate) && WbcNoiseDispersion > 0
                && MinCfDnaDepth >= 0
                && !double.IsNaN(GermlineWbcFrequency) && !double.IsNaN(WbcScoreThreshold) && !double.IsNaN(MaxWbcMatchedRatio)
                && !double.IsNaN(MinQuality) && !double.IsNaN(MaxGermlineDeviation) && !double.IsNaN(MaxWbcFilteredRecurrence)
                && BiopsyAltReadCutoff >= 0 && Enum.IsDefined(SourceRule);
            if (!valid)
            {
                throw new ArgumentException("The cfDNA origin model has a parameter outside its range.", parameterName);
            }
        }
    }

    /// <summary>Error-corrected read counts of one variant in plasma cfDNA and in the matched white blood cells.</summary>
    /// <param name="Chromosome">Contig / chromosome identifier of the locus.</param>
    /// <param name="Position">1-based reference position.</param>
    /// <param name="ReferenceAllele">Reference allele.</param>
    /// <param name="AlternateAllele">Alternate allele.</param>
    /// <param name="Gene">Gene symbol (reported only; the origin call does not use it).</param>
    /// <param name="CfDnaAltReads">Alternate reads in cfDNA; in [0, <paramref name="CfDnaDepth"/>].</param>
    /// <param name="CfDnaDepth">cfDNA depth.</param>
    /// <param name="WbcAltReads">Alternate reads in the WBC sample; in [0, <paramref name="WbcDepth"/>].</param>
    /// <param name="WbcDepth">WBC depth; 0 = locus not covered.</param>
    /// <param name="Annotation">Quality, effect and biopsy data; <c>null</c> = none, the rules that need them do not apply.</param>
    public readonly record struct CfDnaWbcCounts(
        string Chromosome,
        int Position,
        string ReferenceAllele,
        string AlternateAllele,
        string Gene,
        int CfDnaAltReads,
        int CfDnaDepth,
        int WbcAltReads,
        int WbcDepth,
        CfDnaVariantAnnotation? Annotation = null);

    /// <summary>Optional data of a plasma variant for the noise, synonymous and biopsy labels of Razavi et al. (2019).</summary>
    public sealed record CfDnaVariantAnnotation
    {
        /// <summary>Quality score of the plasma call (<c>qualnobaq</c>); <c>null</c> = unknown, the quality rule does not apply.</summary>
        public double? Quality { get; init; }

        /// <summary>The upstream caller marked the variant as an artefact of the read ends (<c>isedge</c>).</summary>
        public bool IsReadEdge { get; init; }

        /// <summary>The variant does not change the protein (<c>is_nonsyn</c> false).</summary>
        public bool IsSynonymous { get; init; }

        /// <summary>The variant was called in the matched tumour biopsy (<c>MSK</c>).</summary>
        public bool CalledInBiopsy { get; init; }

        /// <summary>The variant was called in plasma (<c>grail</c>); <c>false</c> for a biopsy variant whose locus was only read out.</summary>
        public bool CalledInCfDna { get; init; } = true;

        /// <summary>Alternate reads at the locus in the biopsy alignment (<c>IM-T.alt_count</c>); <c>null</c> = not examined.</summary>
        public int? BiopsyAltReads { get; init; }
    }

    /// <summary>Origin of a plasma cfDNA variant (Razavi et al. 2019, "Source of origin of plasma variants").</summary>
    public enum CfDnaOrigin
    {
        /// <summary>Plasma depth too low (<c>low_depth</c>, labelled noise).</summary>
        LowDepth,

        /// <summary>WBC allele frequency in the germline range and close to that of a diploid genotype (<c>germline</c>).</summary>
        Germline,

        /// <summary>Not separable from the WBC and seen there (<c>blood</c>): WBC-matched, i.e. clonal hematopoiesis.</summary>
        WbcMatchedJoint,

        /// <summary>Passes the joint model but has WBC evidence and a low cfDNA/WBC ratio (<c>bloodier</c>): WBC-matched.</summary>
        WbcMatchedRatio,

        /// <summary>
        /// Not separable from the WBC although no WBC read carries it (<c>bloodish</c>): the WBC depth does not suffice to exclude it.
        /// </summary>
        Ambiguous,

        /// <summary>Not explained by the WBC (<c>somatic</c>): candidate tumour variant.</summary>
        Somatic,

        /// <summary>Artefact of the read ends (<c>edge</c>, noise).</summary>
        ReadEdge,

        /// <summary>Quality score too low (<c>low_qual</c>, noise).</summary>
        LowQuality,

        /// <summary>WBC allele frequency in the germline range but far from 0.5 and 1 (<c>germlineish</c>).</summary>
        GermlineAtypical,

        /// <summary>Not separable from the WBC in too many patients of the cohort (<c>artifact</c>, noise).</summary>
        Artifact,

        /// <summary>No protein change (<c>SSV</c>): not assigned to blood or tumour.</summary>
        Synonymous,
    }

    /// <summary>How <see cref="CfDnaSource"/> is derived; the two published versions differ in the rank of a biopsy call.</summary>
    public enum CfDnaSourceRule
    {
        /// <summary>
        /// The analysis scripts of the paper (<c>0_exec_02_concordance_analysis.R</c>): a biopsy call decides whatever the label, and
        /// biopsy reads support a somatic variant.
        /// </summary>
        PublishedAnalysis,

        /// <summary>
        /// The function <c>label_bio_source</c>: noise, germline and WBC-matched labels rank above the biopsy call; plasma-only and
        /// biopsy-read information is not used.
        /// </summary>
        LabelBioSource,
    }

    /// <summary>Source of a plasma variant (<c>bio_source</c>).</summary>
    public enum CfDnaSource
    {
        /// <summary>Technical noise (<c>noise</c>): edge, low depth, low quality or recurrent artefact.</summary>
        Noise,

        /// <summary>Inherited variant (<c>germline</c>).</summary>
        Germline,

        /// <summary>White blood cells, i.e. clonal hematopoiesis (<c>WBC_matched</c>).</summary>
        WbcMatched,

        /// <summary>Called in the biopsy too (<c>biopsy_matched</c>).</summary>
        BiopsyMatched,

        /// <summary>Called in the biopsy only (<c>biopsy_only</c>).</summary>
        BiopsyOnly,

        /// <summary>Somatic, not called in the biopsy but supported by its reads (<c>IMPACT-BAM_matched</c>).</summary>
        BiopsyReads,

        /// <summary>Somatic variant of unknown source (<c>VUSo</c>).</summary>
        UnknownSource,

        /// <summary>None of these (<c>other</c>): ambiguous or synonymous.</summary>
        Other,
    }

    /// <summary>The origin call of one plasma variant with its evidence.</summary>
    /// <param name="Counts">The read counts.</param>
    /// <param name="Origin">The called origin.</param>
    /// <param name="Posterior">P(AF<sub>cfDNA</sub> ≥ k·AF<sub>WBC</sub> | counts).</param>
    /// <param name="SmoothedRatio">(AD<sub>cf</sub> + 2)(D<sub>wbc</sub> + 4) / ((AD<sub>wbc</sub> + 2)(D<sub>cf</sub> + 4)).</param>
    /// <param name="WbcScore">AD<sub>wbc</sub>/√(AD<sub>wbc</sub> + 2).</param>
    /// <param name="Source">Source of the variant, from the origin and the biopsy data (<see cref="CfDnaSourceRule"/>).</param>
    public readonly record struct CfDnaOriginCall(
        CfDnaWbcCounts Counts,
        CfDnaOrigin Origin,
        double Posterior,
        double SmoothedRatio,
        double WbcScore,
        CfDnaSource Source)
    {
        /// <summary>Whether the variant is attributed to white blood cells (either WBC-matched label).</summary>
        public bool IsWbcMatched => Origin is CfDnaOrigin.WbcMatchedJoint or CfDnaOrigin.WbcMatchedRatio;
    }

    /// <summary>
    /// Calls the origin of plasma cfDNA variants from the matched white-blood-cell sample with the procedure of Razavi et al.
    /// (2019), <i>Nat Med</i> 25:1928–1937. In order (<c>label_bio_source</c>, ndbrown6/MSK-GRAIL-TECHVAL):
    /// <list type="number">
    /// <item><see cref="CfDnaVariantAnnotation.IsReadEdge"/> ⇒ <see cref="CfDnaOrigin.ReadEdge"/>;</item>
    /// <item>plasma depth &lt; 200 ⇒ <see cref="CfDnaOrigin.LowDepth"/>;</item>
    /// <item>quality score &lt; 60 ⇒ <see cref="CfDnaOrigin.LowQuality"/>;</item>
    /// <item>WBC AD/(depth + 0.5) &gt; 0.15 ⇒ <see cref="CfDnaOrigin.Germline"/> if its squared distance from the nearest of 0, 0.5 and 1
    /// is &lt; 0.005, else <see cref="CfDnaOrigin.GermlineAtypical"/>;</item>
    /// <item>synonymous ⇒ <see cref="CfDnaOrigin.Synonymous"/>;</item>
    /// <item>posterior (<see cref="CfDnaExceedsWbcProbability"/>) &lt; threshold ⇒ <see cref="CfDnaOrigin.WbcMatchedJoint"/> if any WBC read
    /// carries the variant, else <see cref="CfDnaOrigin.Ambiguous"/>;</item>
    /// <item>WBC score &gt; 2 and smoothed ratio &lt; 4 ⇒ <see cref="CfDnaOrigin.WbcMatchedRatio"/>;</item>
    /// <item>otherwise ⇒ <see cref="CfDnaOrigin.Somatic"/>.</item>
    /// </list>
    /// The gene is not used. The read-edge, quality, synonymous and biopsy rules need
    /// <see cref="CfDnaWbcCounts.Annotation"/>. Each variant is called on its own; <see cref="CallCfDnaCohortOrigin"/> adds the
    /// recurrent-artefact rule and pools the germline statistic over patients.
    /// </summary>
    /// <param name="variants">Read counts per variant (non-null).</param>
    /// <param name="model">Model parameters; <c>null</c> = the defaults of <see cref="CfDnaOriginModel"/>.</param>
    /// <returns>One call per variant, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException">A count is negative or exceeds its depth, a quality score is NaN, or a model parameter is
    /// out of range.</exception>
    public static IReadOnlyList<CfDnaOriginCall> CallCfDnaVariantOrigin(
        IEnumerable<CfDnaWbcCounts> variants, CfDnaOriginModel? model = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        model ??= new CfDnaOriginModel();
        model.Validate(nameof(model));

        return variants
            .Select(c => MeasureCfDnaVariant(c, model, nameof(variants)))
            .Select(e => LabelCfDnaVariant(e, GermlineDeviation(e.Counts), isRecurrentArtifact: false, model))
            .ToList();
    }

    /// <summary>One plasma variant of one patient of a cohort.</summary>
    /// <param name="PatientId">Patient identifier (compared ordinally, non-null).</param>
    /// <param name="Counts">Read counts and annotation.</param>
    public readonly record struct CfDnaCohortVariant(string PatientId, CfDnaWbcCounts Counts);

    /// <summary>The origin call of one variant of a cohort with its cohort evidence.</summary>
    /// <param name="PatientId">Patient identifier.</param>
    /// <param name="Call">The call.</param>
    /// <param name="GermlineDeviation">Mean squared distance of the WBC allele frequencies of this variant from the nearest of 0, 0.5
    /// and 1, over all patients that have it (<c>q_germ</c>).</param>
    /// <param name="WbcFilteredRecurrence">Observations of this variant with a posterior below the threshold, divided by the number of
    /// patients (<c>gf_recur</c>).</param>
    public readonly record struct CfDnaCohortCall(
        string PatientId, CfDnaOriginCall Call, double GermlineDeviation, double WbcFilteredRecurrence);

    /// <summary>
    /// Calls the origin of the plasma variants of a cohort: the rules of <see cref="CallCfDnaVariantOrigin"/> with the two cohort
    /// statistics of <c>label_bio_source</c> (Razavi et al. 2019), computed per variant (locus and alleles) over all its observations,
    /// whatever their labels.
    /// <list type="bullet">
    /// <item>The germline rule uses the mean of the squared distances over the patients.</item>
    /// <item>After the germline rules, a variant whose posterior is below the threshold in more than 5% of the patients is an
    /// <see cref="CfDnaOrigin.Artifact"/> in every patient.</item>
    /// </list>
    /// As in the original, the number of patients is that of the distinct identifiers in <paramref name="variants"/>. With fewer than
    /// 20 patients one observation already exceeds 5%, so every WBC-derived variant becomes an artefact: use
    /// <see cref="CallCfDnaVariantOrigin"/> or raise <see cref="CfDnaOriginModel.MaxWbcFilteredRecurrence"/> for a small cohort.
    /// </summary>
    /// <param name="variants">All observations of the cohort, one per patient and variant (non-null).</param>
    /// <param name="model">Model parameters; <c>null</c> = the defaults of <see cref="CfDnaOriginModel"/>.</param>
    /// <returns>One call per observation, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException">A patient identifier or chromosome is null, a patient has the same variant twice, a count is negative or
    /// exceeds its depth, a quality score is NaN, or a model parameter is out of range.</exception>
    public static IReadOnlyList<CfDnaCohortCall> CallCfDnaCohortOrigin(
        IEnumerable<CfDnaCohortVariant> variants, CfDnaOriginModel? model = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        model ??= new CfDnaOriginModel();
        model.Validate(nameof(model));

        var observations = new List<(string PatientId, CfDnaEvidence Evidence)>();
        var seen = new HashSet<(string, (string, int, string, string))>();
        foreach (CfDnaCohortVariant v in variants)
        {
            if (v.PatientId is null || v.Counts.Chromosome is null || !seen.Add((v.PatientId, LocusKey(v.Counts))))
            {
                throw new ArgumentException(
                    $"Every observation needs a patient identifier, a chromosome and one row per variant; offending patient: '{v.PatientId}'.", nameof(variants));
            }

            observations.Add((v.PatientId, MeasureCfDnaVariant(v.Counts, model, nameof(variants))));
        }

        double patients = observations.Select(o => o.PatientId).Distinct(StringComparer.Ordinal).Count();
        var statistics = observations.GroupBy(o => LocusKey(o.Evidence.Counts)).ToDictionary(
            locus => locus.Key,
            locus => (Deviation: locus.Average(o => GermlineDeviation(o.Evidence.Counts)),
                Recurrence: locus.Count(o => o.Evidence.Posterior < model.MinPosterior) / patients));

        return observations.Select(o =>
        {
            (double deviation, double recurrence) = statistics[LocusKey(o.Evidence.Counts)];
            CfDnaOriginCall call = LabelCfDnaVariant(o.Evidence, deviation, recurrence > model.MaxWbcFilteredRecurrence, model);
            return new CfDnaCohortCall(o.PatientId, call, deviation, recurrence);
        }).ToList();
    }

    private static (string, int, string, string) LocusKey(CfDnaWbcCounts c) =>
        (NormalizeChromosomeName(c.Chromosome), c.Position, c.ReferenceAllele, c.AlternateAllele);

    // The statistics of label_bio_source that depend on the counts of one observation.
    private readonly record struct CfDnaEvidence(CfDnaWbcCounts Counts, double Posterior, double SmoothedRatio, double WbcScore);

    private static CfDnaEvidence MeasureCfDnaVariant(CfDnaWbcCounts c, CfDnaOriginModel model, string parameterName)
    {
        ValidateReadCounts(c.CfDnaAltReads, c.CfDnaDepth, parameterName);
        ValidateReadCounts(c.WbcAltReads, c.WbcDepth, parameterName);
        if (c.Annotation is { Quality: double.NaN } or { BiopsyAltReads: < 0 })
        {
            throw new ArgumentException("A quality score must be a number and biopsy reads must not be negative.", parameterName);
        }

        return new CfDnaEvidence(
            c,
            CfDnaExceedsWbcProbabilityCore(c.CfDnaAltReads, c.CfDnaDepth, c.WbcAltReads, c.WbcDepth, model),
            (c.CfDnaAltReads + 2.0) * (c.WbcDepth + 4.0) / ((c.WbcAltReads + 2.0) * (c.CfDnaDepth + 4.0)),
            c.WbcAltReads / Math.Sqrt(c.WbcAltReads + 2.0));
    }

    private static double SmoothedWbcFrequency(CfDnaWbcCounts c) => c.WbcAltReads / (c.WbcDepth + 0.5);

    // delta_germ: squared distance of the WBC allele frequency from the nearest diploid genotype.
    private static double GermlineDeviation(CfDnaWbcCounts c)
    {
        double frequency = SmoothedWbcFrequency(c);
        double distance = Math.Min(frequency, Math.Min(Math.Abs(frequency - 0.5), Math.Abs(frequency - 1.0)));
        return distance * distance;
    }

    private static CfDnaOriginCall LabelCfDnaVariant(
        CfDnaEvidence evidence, double germlineDeviation, bool isRecurrentArtifact, CfDnaOriginModel model)
    {
        CfDnaOrigin origin = CallOrigin(evidence, germlineDeviation, isRecurrentArtifact, model);
        return new CfDnaOriginCall(
            evidence.Counts,
            origin,
            evidence.Posterior,
            evidence.SmoothedRatio,
            evidence.WbcScore,
            CallSource(origin, evidence.Counts.Annotation, model));
    }

    // The case_when of label_bio_source: the first rule that holds decides.
    private static CfDnaOrigin CallOrigin(
        CfDnaEvidence evidence, double germlineDeviation, bool isRecurrentArtifact, CfDnaOriginModel model)
    {
        CfDnaWbcCounts c = evidence.Counts;
        if (c.Annotation is { IsReadEdge: true })
        {
            return CfDnaOrigin.ReadEdge;
        }

        if (c.CfDnaDepth < model.MinCfDnaDepth)
        {
            return CfDnaOrigin.LowDepth;
        }

        if (c.Annotation?.Quality < model.MinQuality)
        {
            return CfDnaOrigin.LowQuality;
        }

        if (SmoothedWbcFrequency(c) > model.GermlineWbcFrequency)
        {
            return germlineDeviation < model.MaxGermlineDeviation ? CfDnaOrigin.Germline : CfDnaOrigin.GermlineAtypical;
        }

        if (isRecurrentArtifact)
        {
            return CfDnaOrigin.Artifact;
        }

        if (c.Annotation is { IsSynonymous: true })
        {
            return CfDnaOrigin.Synonymous;
        }

        if (evidence.Posterior < model.MinPosterior)
        {
            return c.WbcAltReads > 0 ? CfDnaOrigin.WbcMatchedJoint : CfDnaOrigin.Ambiguous;
        }

        return evidence.WbcScore > model.WbcScoreThreshold && evidence.SmoothedRatio < model.MaxWbcMatchedRatio
            ? CfDnaOrigin.WbcMatchedRatio
            : CfDnaOrigin.Somatic;
    }

    private static CfDnaSource CallSource(CfDnaOrigin origin, CfDnaVariantAnnotation? annotation, CfDnaOriginModel model)
    {
        bool published = model.SourceRule == CfDnaSourceRule.PublishedAnalysis;
        bool calledInBiopsy = annotation is { CalledInBiopsy: true };
        if (published && calledInBiopsy)
        {
            return annotation!.CalledInCfDna ? CfDnaSource.BiopsyMatched : CfDnaSource.BiopsyOnly;
        }

        return origin switch
        {
            CfDnaOrigin.Artifact or CfDnaOrigin.ReadEdge or CfDnaOrigin.LowDepth or CfDnaOrigin.LowQuality => CfDnaSource.Noise,
            CfDnaOrigin.Germline or CfDnaOrigin.GermlineAtypical => CfDnaSource.Germline,
            CfDnaOrigin.WbcMatchedJoint or CfDnaOrigin.WbcMatchedRatio => CfDnaSource.WbcMatched,
            _ when calledInBiopsy => CfDnaSource.BiopsyMatched,
            CfDnaOrigin.Somatic when published && annotation?.BiopsyAltReads > model.BiopsyAltReadCutoff => CfDnaSource.BiopsyReads,
            CfDnaOrigin.Somatic => CfDnaSource.UnknownSource,
            _ => CfDnaSource.Other,
        };
    }

    /// <summary>
    /// Posterior probability P(AF<sub>cfDNA</sub> ≥ k·AF<sub>WBC</sub> | counts) that the true plasma allele frequency exceeds k times
    /// the true WBC allele frequency: the joint cfDNA–WBC model of GRAIL's assay (US 11,961,589 B2, section VI; the
    /// <c>PGTKXGDNA</c> score of Razavi et al. 2019). In each sample the alternate reads are Poisson(depth·AF) signal plus
    /// NB(mean m·depth, size r) noise, the priors on AF are independent and uniform on [0, 1], so the posterior density is
    /// f(AF) ∝ Σ<sub>i ≤ AD</sub> Poisson(i; AF·depth)·NB(AD − i; m·depth, r) and
    /// P = ∫ f<sub>WBC</sub>(y)·(1 − F<sub>cfDNA</sub>(k·y)) dy with k = <see cref="CfDnaOriginModel.FoldFor"/>(observed WBC AF).
    /// F<sub>cfDNA</sub> is exact (regularised incomplete gamma functions); the integral uses Gauss–Legendre panels.
    /// </summary>
    /// <param name="cfDnaAltReads">Alternate reads in cfDNA.</param>
    /// <param name="cfDnaDepth">cfDNA depth.</param>
    /// <param name="wbcAltReads">Alternate reads in the WBC sample.</param>
    /// <param name="wbcDepth">WBC depth; 0 leaves the uniform prior.</param>
    /// <param name="model">Model parameters; <c>null</c> = the defaults of <see cref="CfDnaOriginModel"/>.</param>
    /// <returns>The posterior probability in [0, 1].</returns>
    /// <exception cref="ArgumentException">A count is negative or exceeds its depth, or a model parameter is out of range.</exception>
    public static double CfDnaExceedsWbcProbability(
        int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth, CfDnaOriginModel? model = null)
    {
        ValidateReadCounts(cfDnaAltReads, cfDnaDepth, nameof(cfDnaAltReads));
        ValidateReadCounts(wbcAltReads, wbcDepth, nameof(wbcAltReads));
        model ??= new CfDnaOriginModel();
        model.Validate(nameof(model));
        return CfDnaExceedsWbcProbabilityCore(cfDnaAltReads, cfDnaDepth, wbcAltReads, wbcDepth, model);
    }

    /// <summary>Alternate reads of both strands, checked against the depth of the record.</summary>
    private static int ValidatedStrandReads(int altForwardReads, int altReverseReads, int depth, string parameterName)
    {
        ValidateReadCounts(altForwardReads, depth, parameterName);
        ValidateReadCounts(altReverseReads, depth - altForwardReads, parameterName);
        return altForwardReads + altReverseReads;
    }

    private static void ValidateReadCounts(int altReads, int depth, string parameterName)
    {
        if (altReads < 0 || altReads > depth)
        {
            throw new ArgumentException($"Alternate reads ({altReads}) must lie in [0, depth = {depth}].", parameterName);
        }
    }

    private static double CfDnaExceedsWbcProbabilityCore(
        int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth, CfDnaOriginModel model)
    {
        double fold = model.FoldFor(wbcDepth == 0 ? 0.0 : (double)wbcAltReads / wbcDepth);
        var cfDna = new AlleleFrequencyPosterior(cfDnaAltReads, cfDnaDepth, model.CfDnaNoiseRate, model.CfDnaNoiseDispersion);
        var wbc = new AlleleFrequencyPosterior(wbcAltReads, wbcDepth, model.WbcNoiseRate, model.WbcNoiseDispersion);

        // The integrand is zero for k·y > 1. It varies on the scale of the WBC density inside its core, and on the scale of the
        // cfDNA distribution (divided by k) inside that core; each piece is cut into panels of the finest active scale.
        double end = Math.Min(wbc.Upper, fold > 1.0 ? 1.0 / fold : 1.0);
        if (end <= wbc.Lower)
        {
            return 0.0;
        }

        double cfLower = fold > 0 ? Math.Clamp(cfDna.Lower / fold, wbc.Lower, end) : end;
        double cfUpper = fold > 0 ? Math.Clamp(cfDna.Upper / fold, wbc.Lower, end) : end;
        double integral = Integrate(wbc.Lower, cfLower, wbc.Scale)
            + Integrate(cfLower, cfUpper, Math.Min(wbc.Scale, cfDna.Scale / Math.Max(fold, double.Epsilon)))
            + Integrate(cfUpper, end, wbc.Scale);
        return Math.Clamp(integral, 0.0, 1.0);

        double Integrate(double from, double to, double scale)
        {
            if (!(to > from))
            {
                return 0.0;
            }

            int panels = (int)Math.Ceiling((to - from) / scale);
            double half = (to - from) / panels / 2.0;
            double sum = 0.0;
            for (int panel = 0; panel < panels; panel++)
            {
                double centre = from + (((2 * panel) + 1) * half);
                for (int node = 0; node < GaussLegendreNodes.Length; node++)
                {
                    double offset = half * GaussLegendreNodes[node];
                    sum += GaussLegendreWeights[node] * (Value(centre - offset) + Value(centre + offset));
                }
            }

            return sum * half;
        }

        double Value(double y) => wbc.Density(y) * cfDna.UpperTail(fold * y);
    }

    // Eight-point Gauss–Legendre rule on [−1, 1] (positive nodes; Abramowitz & Stegun, Table 25.4).
    private static readonly double[] GaussLegendreNodes =
        [0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];

    private static readonly double[] GaussLegendreWeights =
        [0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];

    // Posterior of a true allele frequency under a uniform prior on [0, 1], given AD = Poisson(depth·AF) + NB noise: a mixture over
    // the number i of signal reads, Poisson(i; AF·depth) weighted by NB(AD − i). ∫₀ˣ Poisson(i; t·depth) dt = P(i + 1, x·depth)/depth.
    private sealed class AlleleFrequencyPosterior
    {
        private const double NegligibleWeight = 1e-20;
        private readonly double _depth;
        private readonly int _firstSignal;
        private readonly double[] _weights;
        private readonly double[] _upperTailsAtOne;
        private readonly double _norm;

        public AlleleFrequencyPosterior(int altReads, int depth, double noiseRate, double noiseDispersion)
        {
            _depth = depth;
            var weights = new double[altReads + 1];
            for (int i = 0; i <= altReads; i++)
            {
                weights[i] = StatisticsHelper.NegativeBinomialMuPmf(altReads - i, noiseDispersion, noiseRate * depth);
            }

            double largest = weights.Max();
            if (!(largest > 0))
            {
                // Every weight underflows: the noise mean is far above AD, so the reads carry no signal.
                weights = [1.0];
                largest = 1.0;
            }

            _firstSignal = Array.FindIndex(weights, w => w >= NegligibleWeight * largest);
            int lastSignal = Array.FindLastIndex(weights, w => w >= NegligibleWeight * largest);
            _weights = weights[_firstSignal..(lastSignal + 1)];
            _upperTailsAtOne = new double[_weights.Length];
            if (depth == 0)
            {
                (_norm, Lower, Upper, Scale) = (1.0, 0.0, 1.0, 1.0);
                return;
            }

            for (int j = 0; j < _weights.Length; j++)
            {
                _upperTailsAtOne[j] = StatisticsHelper.RegularizedGammaQ(_firstSignal + j + 1.0, _depth);
                _norm += _weights[j] * (1.0 - _upperTailsAtOne[j]);
            }

            // Core of the mixture: ±12 standard deviations of the outer gamma components (+40 for the exponential tail).
            double low = _firstSignal + 1.0, high = lastSignal + 1.0;
            Lower = Math.Clamp((low - (12.0 * Math.Sqrt(low))) / _depth, 0.0, 1.0);
            Upper = Math.Min(1.0, (high + (12.0 * Math.Sqrt(high)) + 40.0) / _depth);
            Scale = Math.Sqrt(low) / _depth;
        }

        public double Lower { get; }

        public double Upper { get; }

        public double Scale { get; }

        public double Density(double frequency)
        {
            if (_depth == 0)
            {
                return 1.0;
            }

            double sum = 0.0;
            for (int j = 0; j < _weights.Length; j++)
            {
                sum += _weights[j]
                    * StatisticsHelper.NegativeBinomialMuPmf(_firstSignal + j, double.PositiveInfinity, frequency * _depth);
            }

            return sum * _depth / _norm;
        }

        public double UpperTail(double frequency)
        {
            if (_depth == 0)
            {
                return 1.0 - frequency;
            }

            double sum = 0.0;
            for (int j = 0; j < _weights.Length; j++)
            {
                sum += _weights[j]
                    * (StatisticsHelper.RegularizedGammaQ(_firstSignal + j + 1.0, frequency * _depth) - _upperTailsAtOne[j]);
            }

            return Math.Max(0.0, sum / _norm);
        }
    }

    #endregion
}
