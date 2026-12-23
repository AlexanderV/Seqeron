using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Circulating tumour DNA, minimal residual disease, INVAR and clonal haematopoiesis. Bindings over
/// <c>OncologyAnalyzer.CtdnaMrdChip.cs</c> and the CHIP members of <c>OncologyAnalyzer.Clonality.cs</c>
/// (units ONCO-CTDNA-001, ONCO-MRD-001 and ONCO-CHIP-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region ctDNA detection (ONCO-CTDNA-001, ONCO-MRD-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CtDnaDetectionProbability(int, double, int)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs</c>): the Poisson
    /// detection model p = 1 - e^(-n*d*k) (US Patent 11,085,084 B2; Avanzini et al. 2020,
    /// Science Advances 6(50):eabc4308).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n.</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d.</param>
    /// <param name="reporterCount">Independent tumour reporters k.</param>
    /// <returns>The detection probability.</returns>
    [McpServerTool(Name = "ctdna_detection_probability", Title = "Oncology — ctDNA Detection Probability", ReadOnly = true, OpenWorld = false)]
    [Description("Probability of sampling at least one circulating-tumour-DNA molecule under the Poisson model p = 1 - e^(-n*d*k), with n sequenced haploid genome equivalents, mutant allele fraction d and k independent reporters (US Patent 11,085,084 B2; Avanzini et al. 2020, Science Advances 6(50):eabc4308)." + ResearchGrade)]
    public static CtdnaDetectionProbabilityResult CtdnaDetectionProbability(
        [Description("Sequenced haploid genome equivalents n (>= 0).")] int genomeEquivalents,
        [Description("Mutant allele fraction d in [0, 1] (finite).")] double mutantAlleleFraction,
        [Description("Number of independent tumour reporters k (>= 1); library default 1.")] int reporterCount = 1)
        => new(OncologyAnalyzer.CtDnaDetectionProbability(
            genomeEquivalents, mutantAlleleFraction, reporterCount));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ExpectedMutantMolecules(int, double, int)</c>: the Poisson mean
    /// lambda = n*d*k (US Patent 11,085,084 B2; Avanzini et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n.</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d.</param>
    /// <param name="reporterCount">Independent tumour reporters k.</param>
    /// <returns>The expected number of mutant molecules.</returns>
    [McpServerTool(Name = "expected_mutant_molecules", Title = "Oncology — Expected Mutant Molecules", ReadOnly = true, OpenWorld = false)]
    [Description("Expected number of mutant molecules in a plasma sample: the Poisson mean lambda = n*d*k of n sequenced haploid genome equivalents at mutant allele fraction d with k reporters (US Patent 11,085,084 B2; Avanzini et al. 2020, Science Advances 6(50):eabc4308)." + ResearchGrade)]
    public static ExpectedMutantMoleculesResult ExpectedMutantMolecules(
        [Description("Sequenced haploid genome equivalents n (>= 0).")] int genomeEquivalents,
        [Description("Mutant allele fraction d in [0, 1] (finite).")] double mutantAlleleFraction,
        [Description("Number of independent tumour reporters k (>= 1); library default 1.")] int reporterCount = 1)
        => new(OncologyAnalyzer.ExpectedMutantMolecules(
            genomeEquivalents, mutantAlleleFraction, reporterCount));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IsCtDnaDetected(int, double, int, double, bool)</c>: the Poisson
    /// detection probability must reach the requested operating point (US Patent 11,085,084 B2;
    /// Avanzini et al. 2020). The 0.95 default is the conventional operating point, not part of the model.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents n.</param>
    /// <param name="mutantAlleleFraction">Mutant allele fraction d.</param>
    /// <param name="reporterCount">Independent tumour reporters k.</param>
    /// <param name="minDetectionProbability">Minimum detection probability to call ctDNA detected.</param>
    /// <param name="requireExpectedMolecule">Additionally require at least one expected mutant molecule.</param>
    /// <returns>Whether ctDNA is detectable.</returns>
    [McpServerTool(Name = "is_ctdna_detected", Title = "Oncology — Is ctDNA Detected", ReadOnly = true, OpenWorld = false)]
    [Description("Decide whether circulating tumour DNA is detectable: the Poisson detection probability p = 1 - e^(-n*d*k) must reach the requested operating point (library default 0.95, a convention rather than part of the model; US Patent 11,085,084 B2; Avanzini et al. 2020)." + ResearchGrade)]
    public static IsCtdnaDetectedResult IsCtdnaDetected(
        [Description("Sequenced haploid genome equivalents n (>= 0).")] int genomeEquivalents,
        [Description("Mutant allele fraction d in [0, 1] (finite).")] double mutantAlleleFraction,
        [Description("Number of independent tumour reporters k (>= 1); library default 1.")] int reporterCount = 1,
        [Description("Minimum detection probability in (0, 1]; library default 0.95.")] double minDetectionProbability = OncologyAnalyzer.DefaultCtDnaDetectionProbability,
        [Description("true also requires at least one expected mutant molecule (lambda >= 1), a stricter caller rule that is not part of the published model; library default false.")] bool requireExpectedMolecule = false)
        => new(OncologyAnalyzer.IsCtDnaDetected(
            genomeEquivalents,
            mutantAlleleFraction,
            reporterCount,
            minDetectionProbability,
            requireExpectedMolecule));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateTumorFraction(IEnumerable&lt;VariantObservation&gt;)</c>:
    /// twice the mean plasma variant allele fraction of the tracked reporters (CAPP-Seq;
    /// Newman et al. 2014, Nature Medicine 20(5):548-554).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Plasma observations of the tracked reporters.</param>
    /// <returns>The ctDNA tumour fraction.</returns>
    [McpServerTool(Name = "ctdna_tumor_fraction", Title = "Oncology — ctDNA Tumour Fraction", ReadOnly = true, OpenWorld = false)]
    [Description("Circulating-tumour-DNA tumour fraction: twice the mean plasma variant allele fraction of the tracked reporters, i.e. the clonal heterozygous model (CAPP-Seq; Newman et al. 2014, Nature Medicine 20(5):548-554)." + ResearchGrade)]
    public static CtdnaTumorFractionResult CtdnaTumorFraction(
        [Description("Plasma observations of the tracked reporters; at least one is required, the fraction is undefined without one.")] VariantObservationItem[] variants)
        => new(OncologyAnalyzer.CalculateTumorFraction(ToVariantObservations(variants)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateMeanVaf(IEnumerable&lt;VariantObservation&gt;)</c>: the mean
    /// plasma variant allele fraction over the tracked reporters (CAPP-Seq; Newman et al. 2014).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Plasma observations of the tracked reporters.</param>
    /// <returns>The mean plasma variant allele fraction.</returns>
    [McpServerTool(Name = "ctdna_mean_vaf", Title = "Oncology — ctDNA Mean VAF", ReadOnly = true, OpenWorld = false)]
    [Description("Mean plasma variant allele fraction over the tracked circulating-tumour-DNA reporters (CAPP-Seq; Newman et al. 2014, Nature Medicine 20(5):548-554)." + ResearchGrade)]
    public static CtdnaMeanVafResult CtdnaMeanVaf(
        [Description("Plasma observations of the tracked reporters; at least one is required, the mean is undefined without one.")] VariantObservationItem[] variants)
        => new(OncologyAnalyzer.CalculateMeanVaf(ToVariantObservations(variants)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.HaploidGenomeEquivalents(double)</c>: a haploid human genome weighs
    /// 3.3 pg, so n = ng / 0.0033 ng (Devonshire et al. 2014, Analytical and Bioanalytical Chemistry
    /// 406(26):6499-6512).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="cfDnaNanograms">Input cfDNA mass in nanograms.</param>
    /// <returns>The haploid genome equivalents of that mass.</returns>
    [McpServerTool(Name = "haploid_genome_equivalents", Title = "Oncology — Haploid Genome Equivalents", ReadOnly = true, OpenWorld = false)]
    [Description("Haploid genome equivalents of a cfDNA input mass: a haploid human genome weighs 3.3 pg, so the count is the mass in nanograms divided by 0.0033 ng (Devonshire et al. 2014, Analytical and Bioanalytical Chemistry 406(26):6499-6512)." + ResearchGrade)]
    public static HaploidGenomeEquivalentsResult HaploidGenomeEquivalents(
        [Description("cfDNA input mass in nanograms (finite, >= 0).")] double cfDnaNanograms)
        => new(OncologyAnalyzer.HaploidGenomeEquivalents(cfDnaNanograms));

    #endregion

    #region MRD (ONCO-MRD-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IsVariantDetected(TumorMarker, int)</c>: a tracked marker counts as
    /// detected when its plasma mutant reads reach the supporting-read cut-off
    /// (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="marker">The tracked marker and its plasma read counts.</param>
    /// <param name="minSupportingReads">Minimum plasma mutant reads for a detected locus.</param>
    /// <returns>Whether the marker is detected.</returns>
    [McpServerTool(Name = "is_mrd_variant_detected", Title = "Oncology — Is MRD Variant Detected", ReadOnly = true, OpenWorld = false)]
    [Description("Decide whether one tracked tumour marker is detected in plasma: its mutant supporting reads must reach the cut-off (inclusive; library default 1 read) (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131)." + ResearchGrade)]
    public static IsMrdVariantDetectedResult IsMrdVariantDetected(
        [Description("The tracked marker with its plasma mutant and total read counts.")] TumorMarkerItem marker,
        [Description("Minimum plasma mutant reads for a detected locus (>= 1); library default 1.")] int minSupportingReads = OncologyAnalyzer.DefaultMrdMinSupportingReads)
    {
        RequireNotNull(marker, nameof(marker));
        return new IsMrdVariantDetectedResult(
            OncologyAnalyzer.IsVariantDetected(ToTumorMarker(marker, nameof(marker)), minSupportingReads));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectMRD(IEnumerable&lt;TumorMarker&gt;, int, int, int)</c>: counts the detected
    /// markers of one plasma timepoint and calls the sample positive at or above the positivity threshold
    /// (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="tumorMarkers">The tracked markers with their plasma read counts.</param>
    /// <param name="positivityThreshold">Detected markers needed to call the sample MRD-positive.</param>
    /// <param name="minSupportingReads">Minimum plasma mutant reads for a detected locus.</param>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents, for the detection probability.</param>
    /// <returns>Status, counts, aggregate mutant fraction and detection probability.</returns>
    [McpServerTool(Name = "detect_mrd", Title = "Oncology — Detect MRD", ReadOnly = true, OpenWorld = false)]
    [Description("Minimal-residual-disease call of one plasma timepoint: counts the tracked markers whose mutant reads reach the supporting-read cut-off and calls the sample Positive at or above the positivity threshold (library default 2 markers) (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131)." + ResearchGrade)]
    public static DetectMrdResult DetectMrd(
        [Description("Tracked markers with their plasma mutant and total read counts.")] TumorMarkerItem[] tumorMarkers,
        [Description("Detected markers needed for a Positive call (>= 1); library default 2.")] int positivityThreshold = OncologyAnalyzer.DefaultMrdPositivityThreshold,
        [Description("Minimum plasma mutant reads for a detected locus (>= 1); library default 1.")] int minSupportingReads = OncologyAnalyzer.DefaultMrdMinSupportingReads,
        [Description("Sequenced haploid genome equivalents of the sample (>= 0), used for the Poisson detection probability; library default 0.")] int genomeEquivalents = 0)
        => ToDetectMrdResult(OncologyAnalyzer.DetectMRD(
            ToTumorMarkers(tumorMarkers, nameof(tumorMarkers)),
            positivityThreshold,
            minSupportingReads,
            genomeEquivalents));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.TrackVariantsOverTime(IEnumerable&lt;IEnumerable&lt;TumorMarker&gt;&gt;, int, int, int)</c>:
    /// runs the MRD call on each timepoint and reports the earliest positive one
    /// (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="timepoints">One marker list per timepoint, in chronological order.</param>
    /// <param name="positivityThreshold">Detected markers needed to call a timepoint MRD-positive.</param>
    /// <param name="minSupportingReads">Minimum plasma mutant reads for a detected locus.</param>
    /// <param name="genomeEquivalents">Sequenced haploid genome equivalents, for the detection probability.</param>
    /// <returns>The per-timepoint results and the index of the earliest positive timepoint.</returns>
    [McpServerTool(Name = "track_variants_over_time", Title = "Oncology — Track MRD over Time", ReadOnly = true, OpenWorld = false)]
    [Description("Longitudinal minimal-residual-disease track: runs the MRD call on each plasma timepoint in order and reports the index of the earliest MRD-positive timepoint, or -1 when none is positive (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131)." + ResearchGrade)]
    public static TrackVariantsOverTimeResult TrackVariantsOverTime(
        [Description("One list of tracked markers per timepoint, in chronological order.")] TumorMarkerItem[][] timepoints,
        [Description("Detected markers needed for a Positive timepoint (>= 1); library default 2.")] int positivityThreshold = OncologyAnalyzer.DefaultMrdPositivityThreshold,
        [Description("Minimum plasma mutant reads for a detected locus (>= 1); library default 1.")] int minSupportingReads = OncologyAnalyzer.DefaultMrdMinSupportingReads,
        [Description("Sequenced haploid genome equivalents of each sample (>= 0); library default 0.")] int genomeEquivalents = 0)
    {
        ArgumentNullException.ThrowIfNull(timepoints);

        var library = new OncologyAnalyzer.TumorMarker[timepoints.Length][];
        for (int i = 0; i < timepoints.Length; i++)
        {
            library[i] = ToTumorMarkers(timepoints[i], nameof(timepoints));
        }

        var result = OncologyAnalyzer.TrackVariantsOverTime(
            library, positivityThreshold, minSupportingReads, genomeEquivalents);

        var points = new MrdTimepointItem[result.Timepoints.Count];
        for (int i = 0; i < points.Length; i++)
        {
            var timepoint = result.Timepoints[i];
            points[i] = new MrdTimepointItem(timepoint.TimepointIndex, ToDetectMrdResult(timepoint.Result));
        }

        return new TrackVariantsOverTimeResult(points, result.FirstPositiveIndex);
    }

    #endregion

    #region INVAR (ONCO-MRD-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IntegratedMutantAlleleFractionV2(IEnumerable&lt;InvarLocus&gt;)</c>: the INVAR2
    /// depth-weighted mean of the background-subtracted allele fractions
    /// (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084; INVAR2 <c>calculateIMAFv2</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loci">The tracked patient-specific loci.</param>
    /// <returns>The integrated mutant allele fraction.</returns>
    [McpServerTool(Name = "integrated_mutant_allele_fraction", Title = "Oncology — Integrated Mutant Allele Fraction", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 IMAFv2: the depth-weighted mean of the background-subtracted plasma allele fractions over the tracked loci, each locus contributing max(0, VAF - background) (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084; INVAR2 calculateIMAFv2)." + ResearchGrade)]
    public static IntegratedMutantAlleleFractionResult IntegratedMutantAlleleFraction(
        [Description("Tracked patient-specific loci with plasma reads, tumour allele fraction and background error rate.")] InvarLocusItem[] loci)
        => new(OncologyAnalyzer.IntegratedMutantAlleleFractionV2(ToInvarLoci(loci, nameof(loci))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimateInvarSignal(IEnumerable&lt;InvarLocus&gt;, double)</c>: the
    /// INVAR generalised-likelihood-ratio test over the tracked loci
    /// (Wan et al. 2020; INVAR2 <c>estimate_p_EM</c> / <c>calc_likelihood_ratio</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loci">The tracked patient-specific loci.</param>
    /// <param name="detectionThreshold">Minimum likelihood-ratio statistic to call ctDNA-positive.</param>
    /// <returns>IMAFv2, the maximum-likelihood ctDNA fraction, the statistic and the detection call.</returns>
    [McpServerTool(Name = "estimate_invar_signal", Title = "Oncology — Estimate INVAR Signal", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR ctDNA signal of one plasma sample: the maximum-likelihood ctDNA fraction of the tumour-allele-fraction-weighted mixture model and the per-read generalised-likelihood-ratio statistic against no ctDNA (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084; INVAR2 estimate_p_EM and calc_likelihood_ratio)." + ResearchGrade)]
    public static EstimateInvarSignalResult EstimateInvarSignal(
        [Description("Tracked patient-specific loci; at least one must carry a tumour allele fraction above 0.")] InvarLocusItem[] loci,
        [Description("Minimum likelihood-ratio statistic for a detection (>= 0); library default 0.")] double detectionThreshold = 0.0)
        => ToInvarSignalResult(OncologyAnalyzer.EstimateInvarSignal(
            ToInvarLoci(loci, nameof(loci)), detectionThreshold));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(IReadOnlyDictionary&lt;int, int&gt;, IReadOnlyDictionary&lt;int, int&gt;, double?, double, int, int)</c>:
    /// the INVAR2 Gaussian kernel-density size profile of mutant and wild-type cfDNA molecules
    /// (INVAR2 <c>estimate_real_length_probability</c>; Wan et al. 2020). The reads outside the size window
    /// lower the mass inside it; INVAR2 does not renormalise.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutantCounts">Molecule counts per fragment length for mutant reads.</param>
    /// <param name="normalCounts">Molecule counts per fragment length for wild-type reads.</param>
    /// <param name="bandwidth">Explicit Gaussian-kernel bandwidth in bp, or null for the automatic one.</param>
    /// <param name="bandwidthAdjust">Multiplier of the automatic bandwidth.</param>
    /// <param name="minLength">Minimum fragment length of the size window.</param>
    /// <param name="maxLength">Maximum fragment length of the size window.</param>
    /// <returns>The per-length mutant and wild-type probabilities of the window.</returns>
    [McpServerTool(Name = "build_fragment_size_profile", Title = "Oncology — Build Fragment-Size Profile", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 cfDNA fragment-size profile: a Gaussian kernel density over the mutant and wild-type fragment-length counts, integrated over each integer length of the size window. Molecules outside the window lower the mass inside it, which INVAR2 does not renormalise (INVAR2 estimate_real_length_probability; Wan et al. 2020)." + ResearchGrade)]
    public static FragmentSizeProfileItem BuildFragmentSizeProfile(
        [Description("Molecule counts per fragment length (bp) for tumour-derived (mutant) reads; counts are >= 0.")] Dictionary<int, int> mutantCounts,
        [Description("Molecule counts per fragment length (bp) for wild-type (normal) reads; counts are >= 0.")] Dictionary<int, int> normalCounts,
        [Description("Explicit Gaussian-kernel bandwidth in bp (> 0), or omit for bandwidthAdjust x bw.nrd0 of the distinct lengths.")] double? bandwidth = null,
        [Description("Multiplier of the automatic bandwidth (> 0); library default 0.03.")] double bandwidthAdjust = OncologyAnalyzer.InvarDefaultSizeSmoothing,
        [Description("Minimum fragment length of the size window in bp; library default 60.")] int minLength = OncologyAnalyzer.InvarDefaultMinFragmentLength,
        [Description("Maximum fragment length of the size window in bp (>= minLength); library default 300.")] int maxLength = OncologyAnalyzer.InvarDefaultMaxFragmentLength)
    {
        RequireFragmentLengthCounts(mutantCounts, nameof(mutantCounts));
        RequireFragmentLengthCounts(normalCounts, nameof(normalCounts));

        return ToFragmentSizeProfileItem(OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            mutantCounts, normalCounts, bandwidth, bandwidthAdjust, minLength, maxLength));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FragmentSizeProfile.ExcludeSampleMutantMolecules(IReadOnlyDictionary&lt;int, int&gt;, IEnumerable&lt;InvarMolecule&gt;)</c>:
    /// the INVAR2 leave-one-out correction <c>pmax(COUNT - n, 0)</c> of the pooled mutant length counts
    /// (INVAR2 <c>leaveOneOutFilter</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="pooledMutantCounts">Mutant molecule counts per length pooled over all samples.</param>
    /// <param name="sampleMolecules">The molecules of the sample under test.</param>
    /// <returns>The pooled counts without this sample's mutant molecules.</returns>
    [McpServerTool(Name = "exclude_sample_mutant_molecules", Title = "Oncology — Exclude Sample Mutant Molecules", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 leave-one-out correction of the pooled mutant fragment-length counts: subtracts the sample's own mutant molecules per length and clamps at 0, so a sample is never scored against itself; wild-type molecules and lengths the sample does not carry are untouched (INVAR2 leaveOneOutFilter; Wan et al. 2020)." + ResearchGrade)]
    public static ExcludeSampleMutantMoleculesResult ExcludeSampleMutantMolecules(
        [Description("Mutant molecule counts per fragment length (bp) pooled over all samples, this one included; counts are >= 0.")] Dictionary<int, int> pooledMutantCounts,
        [Description("The (filtered) molecules of the sample under test; only the mutant ones are subtracted.")] InvarMoleculeItem[] sampleMolecules)
    {
        RequireFragmentLengthCounts(pooledMutantCounts, nameof(pooledMutantCounts));

        return new ExcludeSampleMutantMoleculesResult(
            OncologyAnalyzer.FragmentSizeProfile.ExcludeSampleMutantMolecules(
                pooledMutantCounts, ToInvarMolecules(sampleMolecules, nameof(sampleMolecules))));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EstimateInvarSignalWithSize(IEnumerable&lt;InvarMolecule&gt;, FragmentSizeProfile, double, bool)</c>:
    /// the INVAR size-weighted generalised-likelihood-ratio test, which weighs every molecule by the
    /// probability of its fragment length under the mutant and wild-type profile
    /// (INVAR2 <c>calc_likelihood_ratio_with_RL</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="molecules">Per-molecule observations covering the tracked loci.</param>
    /// <param name="sizeProfile">The mutant and wild-type fragment-size profile.</param>
    /// <param name="detectionThreshold">Minimum likelihood-ratio statistic to call ctDNA-positive.</param>
    /// <param name="onlyWeighMutants">Whether only mutant molecules are weighted by size.</param>
    /// <returns>The maximum-likelihood ctDNA fraction, the statistic and the detection call.</returns>
    [McpServerTool(Name = "estimate_invar_signal_with_size", Title = "Oncology — Estimate INVAR Signal with Fragment Size", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR size-weighted ctDNA signal: the generalised-likelihood-ratio test in which every molecule is weighted by the probability of its cfDNA fragment length under the mutant and the wild-type size profile, so short tumour-like fragments carry more evidence (INVAR2 calc_likelihood_ratio_with_RL; Wan et al. 2020)." + ResearchGrade)]
    public static EstimateInvarSignalResult EstimateInvarSignalWithSize(
        [Description("Per-molecule observations of the tracked loci; at least one must carry a tumour allele fraction above 0, and every fragment length must lie inside the profile's size window.")] InvarMoleculeItem[] molecules,
        [Description("The mutant and wild-type fragment-size profile, e.g. the result of build_fragment_size_profile.")] FragmentSizeProfileItem sizeProfile,
        [Description("Minimum likelihood-ratio statistic for a detection (>= 0); library default 0.")] double detectionThreshold = 0.0,
        [Description("true weights only mutant molecules by size and gives wild-type molecules the uniform length probability (INVAR2 --only-weigh-mutants); library default false.")] bool onlyWeighMutants = false)
        => ToInvarSignalResult(OncologyAnalyzer.EstimateInvarSignalWithSize(
            ToInvarMolecules(molecules, nameof(molecules)),
            ToFragmentSizeProfile(sizeProfile, nameof(sizeProfile)),
            detectionThreshold,
            onlyWeighMutants));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SuppressOutlierLoci(IEnumerable&lt;InvarLocus&gt;, double, double, int)</c>: the
    /// INVAR2 outlier suppression, which tests every locus against the null ctDNA estimate with a binomial
    /// tail probability (INVAR2 <c>repolish</c> / <c>binom.test</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loci">The tracked patient-specific loci.</param>
    /// <param name="outlierSuppression">Significance level of the binomial outlier test.</param>
    /// <param name="alleleFrequencyThreshold">Allele-frequency ceiling of a poolable locus.</param>
    /// <param name="maximumMutantReads">Mutant-read ceiling of a poolable locus.</param>
    /// <returns>One verdict per locus, in input order.</returns>
    [McpServerTool(Name = "suppress_outlier_loci", Title = "Oncology — Suppress INVAR Outlier Loci", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 outlier suppression: tests every tracked locus against the null ctDNA estimate of the sample with a binomial tail probability P(X >= observed mutant reads) and flags the loci that exceed the significance level (INVAR2 repolish; Wan et al. 2020)." + ResearchGrade)]
    public static SuppressOutlierLociResult SuppressOutlierLoci(
        [Description("Tracked patient-specific loci; at least one is required.")] InvarLocusItem[] loci,
        [Description("Significance level of the binomial outlier test, in (0, 1); library default 0.05.")] double outlierSuppression = OncologyAnalyzer.InvarDefaultOutlierSuppression,
        [Description("Allele-frequency ceiling above which a locus is not pooled into the null estimate, in (0, 1]; library default 0.01.")] double alleleFrequencyThreshold = OncologyAnalyzer.InvarDefaultAlleleFrequencyThreshold,
        [Description("Mutant-read ceiling above which a locus is not pooled into the null estimate (>= 0); library default 10.")] int maximumMutantReads = OncologyAnalyzer.InvarDefaultMaximumMutantReads)
    {
        var library = ToInvarLoci(loci, nameof(loci));
        if (library.Length == 0)
        {
            throw new ArgumentException(
                "At least one locus is required; there is nothing to test for outliers.", nameof(loci));
        }

        var results = OncologyAnalyzer.SuppressOutlierLoci(
            library,
            outlierSuppression,
            alleleFrequencyThreshold,
            maximumMutantReads);

        var items = new InvarOutlierResultItem[results.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var result = results[i];
            items[i] = new InvarOutlierResultItem(
                ToInvarLocusItem(result.Locus), result.IsOutlier, result.BinomialTailProbability);
        }

        return new SuppressOutlierLociResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EstimateLocusBackground(IEnumerable&lt;ControlLocusObservation&gt;, double, double)</c>:
    /// the INVAR2 per-locus error-rate table, which pools the control samples and decides the locus-noise
    /// verdict (INVAR2 <c>createLociErrorRateTable</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="controlObservations">One observation per control sample at the locus.</param>
    /// <param name="controlProportion">Share of control samples with signal that still passes.</param>
    /// <param name="maxBackgroundAlleleFrequency">Background allele frequency that still passes.</param>
    /// <returns>The pooled background rate, the control counts and the locus-noise verdict.</returns>
    [McpServerTool(Name = "estimate_locus_background", Title = "Oncology — Estimate INVAR Locus Background", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 per-locus background error rate: pools the mutant reads and the depth of the control samples (BACKGROUND_AF = sum(alt)/sum(depth)) and sets LOCUS_NOISE.PASS when both the share of controls carrying signal and the pooled rate stay below their ceilings (INVAR2 createLociErrorRateTable; Wan et al. 2020)." + ResearchGrade)]
    public static EstimateLocusBackgroundResult EstimateLocusBackground(
        [Description("One observation per control sample at this locus; at least one is required and each must name its sample.")] ControlLocusObservationItem[] controlObservations,
        [Description("Share of control samples that may carry signal before the locus is called noisy, in (0, 1]; library default 0.1.")] double controlProportion = OncologyAnalyzer.InvarDefaultControlProportion,
        [Description("Pooled background allele frequency that still passes, in (0, 1]; library default 0.01.")] double maxBackgroundAlleleFrequency = OncologyAnalyzer.InvarDefaultMaxBackgroundAlleleFrequency)
    {
        ArgumentNullException.ThrowIfNull(controlObservations);

        var library = new OncologyAnalyzer.ControlLocusObservation[controlObservations.Length];
        for (int i = 0; i < library.Length; i++)
        {
            ControlLocusObservationItem observation = controlObservations[i];
            RequireNotNull(observation, nameof(controlObservations));
            RequireSymbol(observation.ControlSampleId, nameof(controlObservations));
            library[i] = new OncologyAnalyzer.ControlLocusObservation(
                observation.ControlSampleId,
                observation.AltForwardReads,
                observation.AltReverseReads,
                observation.TotalReads);
        }

        var result = OncologyAnalyzer.EstimateLocusBackground(
            library, controlProportion, maxBackgroundAlleleFrequency);

        return new EstimateLocusBackgroundResult(
            result.BackgroundErrorRate,
            result.ControlSampleCount,
            result.ControlSamplesWithSignal,
            result.LocusNoisePass,
            result.BackgroundDepth);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.PassesBothStrandsFilter(int, int)</c>: the INVAR2
    /// <c>BOTH_STRANDS.PASS</c> filter (Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="altForwardReads">Mutant reads on the forward strand.</param>
    /// <param name="altReverseReads">Mutant reads on the reverse strand.</param>
    /// <returns>Whether the locus passes the both-strands filter.</returns>
    [McpServerTool(Name = "passes_both_strands_filter", Title = "Oncology — Both-Strands Filter", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 BOTH_STRANDS.PASS filter: mutant reads must appear on both strands; a locus with no mutant read at all cannot be strand-biased and passes (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084)." + ResearchGrade)]
    public static PassesBothStrandsFilterResult PassesBothStrandsFilter(
        [Description("Mutant reads on the forward strand (>= 0).")] int altForwardReads,
        [Description("Mutant reads on the reverse strand (>= 0).")] int altReverseReads)
    {
        RequireNonNegative(altForwardReads, nameof(altForwardReads));
        RequireNonNegative(altReverseReads, nameof(altReverseReads));
        return new PassesBothStrandsFilterResult(
            OncologyAnalyzer.PassesBothStrandsFilter(altForwardReads, altReverseReads));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EstimateContextBackgrounds(IEnumerable&lt;OffTargetObservation&gt;)</c>: the INVAR2
    /// background error rate of every mutation class and trinucleotide context, with the complementary
    /// contexts merged (INVAR2 <c>calculateBackgroundError</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="observations">Off-target observations with their trinucleotide context.</param>
    /// <returns>One background rate per mutation class and context.</returns>
    [McpServerTool(Name = "estimate_context_backgrounds", Title = "Oncology — Estimate INVAR Context Backgrounds", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 background error rate per mutation class and trinucleotide context (e.g. A[C>T]G): pools the mutant reads of the strand-balanced, locus-noise-passing off-target records with those of the complementary context and divides by the pooled reference depth; a class without a passing record is omitted (INVAR2 calculateBackgroundError; Wan et al. 2020)." + ResearchGrade)]
    public static EstimateContextBackgroundsResult EstimateContextBackgrounds(
        [Description("Off-target observations: reference base, alternate base (omit for a reference-only depth row), trinucleotide context whose middle base is the reference base, strand-wise mutant reads, total reads and the locus-noise verdict.")] OffTargetObservationItem[] observations)
    {
        ArgumentNullException.ThrowIfNull(observations);

        var library = new OncologyAnalyzer.OffTargetObservation[observations.Length];
        for (int i = 0; i < library.Length; i++)
        {
            OffTargetObservationItem observation = observations[i];
            RequireNotNull(observation, nameof(observations));
            library[i] = new OncologyAnalyzer.OffTargetObservation(
                ParseDnaBase(observation.ReferenceBase, nameof(observations)),
                observation.AlternateBase is null
                    ? null
                    : ParseDnaBase(observation.AlternateBase, nameof(observations)),
                observation.Trinucleotide,
                observation.AltForwardReads,
                observation.AltReverseReads,
                observation.TotalReads,
                observation.LocusNoisePass);
        }

        var backgrounds = OncologyAnalyzer.EstimateContextBackgrounds(library);

        var items = new Dictionary<string, InvarContextBackgroundItem>(backgrounds.Count, StringComparer.Ordinal);
        foreach ((string context, OncologyAnalyzer.InvarContextBackground background) in backgrounds)
        {
            items[context] = new InvarContextBackgroundItem(
                background.MutationContext,
                background.MutantReads,
                background.Depth,
                background.BackgroundErrorRate);
        }

        return new EstimateContextBackgroundsResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IsInvarContaminationRisk(IEnumerable&lt;InvarLocus&gt;, double)</c>: the INVAR2
    /// contamination screen over the pooled patient-specific allele fraction
    /// (INVAR2 <c>getContaminatedSamples</c>; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="patientSpecificLoci">The patient-specific loci of a control sample.</param>
    /// <param name="alleleFrequencyThreshold">Pooled allele frequency above which the sample is flagged.</param>
    /// <returns>Whether the sample is a contamination risk.</returns>
    [McpServerTool(Name = "is_invar_contamination_risk", Title = "Oncology — INVAR Contamination Risk", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 contamination screen: flags a sample whose pooled allele fraction over the locus-noise-passing patient-specific loci exceeds the threshold (strictly), which indicates cross-contamination rather than ctDNA (INVAR2 getContaminatedSamples; Wan et al. 2020)." + ResearchGrade)]
    public static IsInvarContaminationRiskResult IsInvarContaminationRisk(
        [Description("The patient-specific loci observed in the sample; loci that fail the locus-noise filter are excluded.")] InvarLocusItem[] patientSpecificLoci,
        [Description("Pooled allele frequency above which the sample is flagged, in [0, 1]; library default 0.01.")] double alleleFrequencyThreshold = OncologyAnalyzer.InvarDefaultAlleleFrequencyThreshold)
        => new(OncologyAnalyzer.IsInvarContaminationRisk(
            ToInvarLoci(patientSpecificLoci, nameof(patientSpecificLoci)), alleleFrequencyThreshold));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalibrateInvarDetectionThreshold(IEnumerable&lt;InvarScoreObservation&gt;, IEnumerable&lt;InvarScoreObservation&gt;, long)</c>:
    /// the INVAR2 cut-point search over patient and control scores
    /// (INVAR2 <c>cutPointGLRT</c> with OptimalCutpoints MaxSpSe; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="patientScores">INVAR scores of the patient samples.</param>
    /// <param name="controlScores">INVAR scores of the control samples.</param>
    /// <param name="minimumInformativeReads">Informative reads a sample needs to be usable.</param>
    /// <returns>The calibrated score threshold and its specificity.</returns>
    [McpServerTool(Name = "calibrate_invar_detection_threshold", Title = "Oncology — Calibrate INVAR Detection Threshold", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 detection cut-off: searches the INVAR_SCORE cut-point that maximises specificity and then sensitivity over the usable patient and control samples, falling back to the INVAR2 floor cut-off 1e-31 when every usable control scores 0 (INVAR2 cutPointGLRT; Wan et al. 2020)." + ResearchGrade)]
    public static CalibrateInvarDetectionThresholdResult CalibrateInvarDetectionThreshold(
        [Description("INVAR scores of the patient samples; at least one is required.")] InvarScoreObservationItem[] patientScores,
        [Description("INVAR scores of the control samples.")] InvarScoreObservationItem[] controlScores,
        [Description("Informative reads a sample needs to enter the calibration (>= 0); library default 20000.")] long minimumInformativeReads = OncologyAnalyzer.InvarDefaultMinimumInformativeReads)
    {
        if (minimumInformativeReads < 0)
        {
            throw new ArgumentException(
                $"A read count cannot be negative (got {minimumInformativeReads}).",
                nameof(minimumInformativeReads));
        }

        var patients = ToInvarScoreObservations(patientScores, nameof(patientScores));
        if (patients.Length == 0)
        {
            throw new ArgumentException(
                "At least one patient sample is required; a cut-off cannot be calibrated without one.",
                nameof(patientScores));
        }

        var cutoff = OncologyAnalyzer.CalibrateInvarDetectionThreshold(
            patients,
            ToInvarScoreObservations(controlScores, nameof(controlScores)),
            minimumInformativeReads);

        return new CalibrateInvarDetectionThresholdResult(cutoff.ScoreThreshold, cutoff.Specificity);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ScoreInvarControl(IEnumerable&lt;InvarMolecule&gt;, FragmentSizeProfile?, bool, int, int)</c>:
    /// the INVAR2 control scoring, which reports the sample's own score and then its bootstrap resamples
    /// (INVAR2 control iterations; Wan et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="molecules">Per-molecule observations covering the tracked loci.</param>
    /// <param name="sizeProfile">Optional fragment-size profile; omit for the unweighted statistic.</param>
    /// <param name="onlyWeighMutants">Whether only mutant molecules are weighted by size.</param>
    /// <param name="iterations">Number of scores, the sample's own included.</param>
    /// <param name="seed">Seed of the bootstrap resampling.</param>
    /// <returns>The sample's score followed by its bootstrap resamples.</returns>
    [McpServerTool(Name = "score_invar_control", Title = "Oncology — Score INVAR Control", ReadOnly = true, OpenWorld = false)]
    [Description("INVAR2 control scoring of one sample: the sample's own INVAR score followed by bootstrap resamples of its molecules, used to build the control score distribution for calibrate_invar_detection_threshold (INVAR2 control iterations; Wan et al. 2020)." + ResearchGrade)]
    public static ScoreInvarControlResult ScoreInvarControl(
        [Description("Per-molecule observations of the tracked loci; at least one must carry a tumour allele fraction above 0.")] InvarMoleculeItem[] molecules,
        [Description("Optional mutant and wild-type fragment-size profile; omit for the size-unweighted statistic.")] FragmentSizeProfileItem? sizeProfile = null,
        [Description("true weights only mutant molecules by size (INVAR2 --only-weigh-mutants); library default false.")] bool onlyWeighMutants = false,
        [Description("Number of reported scores, the sample's own included (>= 1); library default 10.")] int iterations = OncologyAnalyzer.InvarDefaultControlIterations,
        [Description("Seed of the bootstrap resampling; library default 0. The same seed gives the same scores.")] int seed = 0)
    {
        var scores = OncologyAnalyzer.ScoreInvarControl(
            ToInvarMolecules(molecules, nameof(molecules)),
            sizeProfile is null ? null : ToFragmentSizeProfile(sizeProfile, nameof(sizeProfile)),
            onlyWeighMutants,
            iterations,
            seed);

        var items = new InvarScoreObservationItem[scores.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var score = scores[i];
            items[i] = new InvarScoreObservationItem(
                score.Score, score.MutantReadsPresent, score.InformativeReads);
        }

        return new ScoreInvarControlResult(items);
    }

    #endregion

    #region CHIP (ONCO-CHIP-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IsCanonicalChipGene(string?, IReadOnlyCollection&lt;string&gt;?)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs</c>): membership of
    /// the clonal-haematopoiesis driver-gene panel (Genovese et al. 2014, New England Journal of Medicine
    /// 371(26):2477-2487; Steensma et al. 2015, Blood 126(1):9-16).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="gene">Gene symbol to test.</param>
    /// <param name="chipGenes">Optional panel replacing the bundled one.</param>
    /// <returns>Whether the gene is in the panel.</returns>
    [McpServerTool(Name = "is_canonical_chip_gene", Title = "Oncology — Is Canonical CHIP Gene", ReadOnly = true, OpenWorld = false)]
    [Description("Whether a gene symbol belongs to the clonal-haematopoiesis driver-gene panel, compared case-insensitively; a missing or empty symbol is not a CHIP gene (Genovese et al. 2014, New England Journal of Medicine 371(26):2477-2487; Steensma et al. 2015, Blood 126(1):9-16)." + ResearchGrade)]
    public static IsCanonicalChipGeneResult IsCanonicalChipGene(
        [Description("HGNC gene symbol to test; a missing or empty symbol simply is not a CHIP gene.")] string? gene,
        [Description("Optional gene panel that REPLACES the bundled one (it does not extend it); omit for the bundled panel. An empty panel is rejected.")] string[]? chipGenes = null)
        => new(OncologyAnalyzer.IsCanonicalChipGene(gene, RequireGenePanel(chipGenes, nameof(chipGenes))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyCHIPVariants(IEnumerable&lt;ChipVariant&gt;, IReadOnlyCollection&lt;string&gt;?, double, bool)</c>:
    /// the CHIP heuristic, a somatic variant in a canonical driver gene at an allele fraction of at least 2 %
    /// (Steensma et al. 2015, Blood 126(1):9-16).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The variants to screen.</param>
    /// <param name="chipGenes">Optional panel replacing the bundled one.</param>
    /// <param name="minVaf">Minimum allele fraction of a CHIP variant.</param>
    /// <param name="isMale">Whether the sample is male, which raises the X-linked threshold.</param>
    /// <returns>The variants that meet the heuristic, in input order.</returns>
    [McpServerTool(Name = "identify_chip_variants", Title = "Oncology — Identify CHIP Variants", ReadOnly = true, OpenWorld = false)]
    [Description("Clonal haematopoiesis of indeterminate potential: keeps the variants that fall in a canonical CH driver gene at an allele fraction of at least 2 % (inclusive), with the X-linked threshold doubled in a male sample (Steensma et al. 2015, Blood 126(1):9-16)." + ResearchGrade)]
    public static ChipVariantsResult IdentifyChipVariants(
        [Description("The variants to screen, each with its gene symbol and allele fraction.")] ChipVariantItem[] variants,
        [Description("Optional gene panel that REPLACES the bundled one; omit for the bundled panel. An empty panel is rejected.")] string[]? chipGenes = null,
        [Description("Minimum allele fraction of a CHIP variant, in (0, 1]; library default 0.02.")] double minVaf = OncologyAnalyzer.ChipVafThreshold,
        [Description("true applies the doubled threshold to X-linked genes (one active X chromosome); library default false.")] bool isMale = false)
        => ToChipVariantsResult(OncologyAnalyzer.IdentifyCHIPVariants(
            ToChipVariants(variants, nameof(variants)),
            RequireGenePanel(chipGenes, nameof(chipGenes)),
            minVaf,
            isMale));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FilterCHIP(IEnumerable&lt;ChipVariant&gt;, IEnumerable&lt;ChipVariant&gt;, IReadOnlyCollection&lt;string&gt;?, double, int, bool)</c>:
    /// removes the plasma variants that the matched white-blood-cell sample also carries
    /// (Razavi et al. 2019, Nature Medicine 25:1928-1937).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The plasma call set.</param>
    /// <param name="whiteBloodCellVariants">The matched white-blood-cell call set.</param>
    /// <param name="chipGenes">Optional panel replacing the bundled one.</param>
    /// <param name="minVaf">Minimum allele fraction of a CHIP variant.</param>
    /// <param name="minWbcAltReads">Minimum WBC mutant reads that make a locus WBC-positive.</param>
    /// <param name="isMale">Whether the sample is male, which raises the X-linked threshold.</param>
    /// <returns>The retained variants, in input order.</returns>
    [McpServerTool(Name = "filter_chip", Title = "Oncology — Filter CHIP Variants", ReadOnly = true, OpenWorld = false)]
    [Description("Removes clonal-haematopoiesis variants from a plasma call set: a variant whose locus the matched white-blood-cell sample also carries with supporting reads is dropped, and a variant that meets the CHIP heuristic is dropped as well (Razavi et al. 2019, Nature Medicine 25:1928-1937; Steensma et al. 2015)." + ResearchGrade)]
    public static ChipVariantsResult FilterChip(
        [Description("The plasma call set to filter.")] ChipVariantItem[] variants,
        [Description("The matched white-blood-cell call set; its altReads carry the WBC evidence.")] ChipVariantItem[] whiteBloodCellVariants,
        [Description("Optional gene panel that REPLACES the bundled one; omit for the bundled panel. An empty panel is rejected.")] string[]? chipGenes = null,
        [Description("Minimum allele fraction of a CHIP variant, in (0, 1]; library default 0.02.")] double minVaf = OncologyAnalyzer.ChipVafThreshold,
        [Description("Minimum white-blood-cell mutant reads that make a locus WBC-positive (>= 1); library default 1.")] int minWbcAltReads = OncologyAnalyzer.DefaultMrdMinSupportingReads,
        [Description("true applies the doubled threshold to X-linked genes; library default false.")] bool isMale = false)
        => ToChipVariantsResult(OncologyAnalyzer.FilterCHIP(
            ToChipVariants(variants, nameof(variants)),
            ToChipVariants(whiteBloodCellVariants, nameof(whiteBloodCellVariants)),
            RequireGenePanel(chipGenes, nameof(chipGenes)),
            minVaf,
            minWbcAltReads,
            isMale));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallVariantOrigin(IEnumerable&lt;ChipVariant&gt;, IEnumerable&lt;WbcObservation&gt;, double, double, int)</c>:
    /// the strict blood/tumour rule for a solid-tumour biopsy
    /// (Bolton et al. 2020, Nature Genetics 52(11):1219-1226). Not for plasma cfDNA - use
    /// <c>call_cfdna_variant_origin</c> there.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The tumour-biopsy variants whose origin is to be called.</param>
    /// <param name="whiteBloodCellObservations">The matched white-blood-cell observations.</param>
    /// <param name="wbcVafFold">Minimum WBC-to-tumour allele-fraction ratio for a CH call.</param>
    /// <param name="chipMinWbcVaf">Minimum WBC allele fraction for a CH call.</param>
    /// <param name="minWbcAltReads">Minimum WBC mutant reads for a CH call.</param>
    /// <returns>One call per variant with the WBC evidence used, in input order.</returns>
    [McpServerTool(Name = "call_variant_origin", Title = "Oncology — Call Variant Origin from Matched WBC", ReadOnly = true, OpenWorld = false)]
    [Description("Calls the origin of solid-tumour-biopsy variants from the matched blood sample: a variant is clonal-haematopoiesis origin when the matched white blood cells carry it at an allele fraction of at least 2 % with at least 10 supporting reads AND at least twice the tumour allele fraction, Germline when it also exceeds the population-frequency ceiling, otherwise tumour-derived. Not for plasma cfDNA (Bolton et al. 2020, Nature Genetics 52(11):1219-1226)." + ResearchGrade)]
    public static CallVariantOriginResult CallVariantOrigin(
        [Description("The tumour-biopsy variants; their vaf is the tumour allele fraction.")] ChipVariantItem[] variants,
        [Description("The matched white-blood-cell observations, one per locus; a locus that is absent is tumour-derived.")] WbcObservationItem[] whiteBloodCellObservations,
        [Description("Minimum white-blood-cell to tumour allele-fraction ratio (>= 1); library default 2.0, use 1.5 for a lymph-node biopsy site.")] double wbcVafFold = OncologyAnalyzer.DefaultWbcVafFold,
        [Description("Minimum white-blood-cell allele fraction for a CH call, in (0, 1]; library default 0.02.")] double chipMinWbcVaf = OncologyAnalyzer.ChipVafThreshold,
        [Description("Minimum white-blood-cell mutant reads for a CH call (>= 1); library default 10.")] int minWbcAltReads = OncologyAnalyzer.ChipMinWbcSupportingReads)
    {
        ArgumentNullException.ThrowIfNull(whiteBloodCellObservations);

        var observations = new OncologyAnalyzer.WbcObservation[whiteBloodCellObservations.Length];
        for (int i = 0; i < observations.Length; i++)
        {
            WbcObservationItem observation = whiteBloodCellObservations[i];
            RequireNotNull(observation, nameof(whiteBloodCellObservations));
            RequireFraction(observation.Vaf, nameof(whiteBloodCellObservations));
            observations[i] = new OncologyAnalyzer.WbcObservation(
                observation.Chromosome,
                observation.Position,
                observation.ReferenceAllele,
                observation.AlternateAllele,
                observation.Vaf,
                observation.AltReads,
                observation.MaxPopulationFrequency);
        }

        var calls = OncologyAnalyzer.CallVariantOrigin(
            ToChipVariants(variants, nameof(variants)),
            observations,
            wbcVafFold,
            chipMinWbcVaf,
            minWbcAltReads);

        var items = new VariantOriginCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new VariantOriginCallItem(
                ToChipVariantItem(call.Variant), call.Origin.ToString(), call.WbcVaf, call.WbcAltReads);
        }

        return new CallVariantOriginResult(items);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyWhoChipDriver(string?, ChipMutation)</c>: the WHO
    /// 5th-edition clonal-haematopoiesis driver-mutation criteria
    /// (Khoury et al. 2022, Leukemia 36:1703-1719, Supplementary Table S1).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="gene">Gene symbol the mutation falls in.</param>
    /// <param name="mutation">The protein-level mutation.</param>
    /// <returns>The WHO driver status.</returns>
    [McpServerTool(Name = "classify_who_chip_driver", Title = "Oncology — Classify WHO CHIP Driver", ReadOnly = true, OpenWorld = false)]
    [Description("Classify one protein-level mutation against the WHO 5th-edition clonal-haematopoiesis driver criteria, which fix per gene a residue range, a truncating / in-frame / exon restriction or an exact substitution list: Driver, NotDriver, or Undetermined when the criteria need information the mutation does not carry (Khoury et al. 2022, Leukemia 36:1703-1719, Supplementary Table S1)." + ResearchGrade)]
    public static ClassifyWhoChipDriverResult ClassifyWhoChipDriver(
        [Description("HGNC gene symbol the mutation falls in; a variant without a gene cannot meet any per-gene criterion.")] string? gene,
        [Description("The protein-level mutation: class, residue range, substitution residues and exon.")] ChipMutationItem mutation)
        => new(OncologyAnalyzer
            .ClassifyWhoChipDriver(gene, ToChipMutation(mutation, nameof(mutation)))
            .ToString());

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyWhoChipDrivers(IEnumerable&lt;(ChipVariant, ChipMutation)&gt;, bool)</c>:
    /// the WHO 5th-edition CHIP definition, a WHO driver mutation at an allele fraction of at least 2 %,
    /// raised to 4 % for an X-linked gene in a male (Khoury et al. 2022, Leukemia 36:1703-1719).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The candidates: a variant and the mutation it encodes.</param>
    /// <param name="isMale">Whether the sample is male, which raises the X-linked threshold.</param>
    /// <returns>The variants that meet the WHO definition, in input order.</returns>
    [McpServerTool(Name = "identify_who_chip_drivers", Title = "Oncology — Identify WHO CHIP Drivers", ReadOnly = true, OpenWorld = false)]
    [Description("WHO 5th-edition clonal haematopoiesis of indeterminate potential: keeps the candidates whose protein-level mutation meets the WHO driver criteria AND whose allele fraction reaches 2 %, raised to 4 % for an X-linked gene in a male sample (one active X chromosome) (Khoury et al. 2022, Leukemia 36:1703-1719; Steensma et al. 2015, Blood 126(1):9-16)." + ResearchGrade)]
    public static ChipVariantsResult IdentifyWhoChipDrivers(
        [Description("The candidates, each a variant with its allele fraction and the protein-level mutation it encodes.")] WhoChipCandidateItem[] variants,
        [Description("true applies the 4 % threshold to X-linked genes; false applies 2 % to every gene.")] bool isMale)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var library = new (OncologyAnalyzer.ChipVariant Variant, OncologyAnalyzer.ChipMutation Mutation)[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            WhoChipCandidateItem candidate = variants[i];
            RequireNotNull(candidate, nameof(variants));
            library[i] = (
                ToChipVariant(candidate.Variant, nameof(variants)),
                ToChipMutation(candidate.Mutation, nameof(variants)));
        }

        return ToChipVariantsResult(OncologyAnalyzer.IdentifyWhoChipDrivers(library, isMale));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallCfDnaVariantOrigin(IEnumerable&lt;CfDnaWbcCounts&gt;, CfDnaOriginModel?)</c>: the
    /// joint plasma / white-blood-cell origin model of Razavi et al. (2019), Nature Medicine 25:1928-1937
    /// (<c>label_bio_source</c> of the published analysis code; US 11,961,589 B2).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Paired plasma and white-blood-cell read counts per variant.</param>
    /// <param name="cfDnaOriginModel">Name of the bundled origin-model preset.</param>
    /// <returns>One call per variant with its evidence, in input order.</returns>
    [McpServerTool(Name = "call_cfdna_variant_origin", Title = "Oncology — Call cfDNA Variant Origin", ReadOnly = true, OpenWorld = false)]
    [Description("Calls the origin of plasma cfDNA variants from the matched white-blood-cell counts: low depth, germline, WBC-matched by the joint model, WBC-matched by the smoothed cfDNA/WBC ratio, ambiguous or somatic, in that order (Razavi et al. 2019, Nature Medicine 25:1928-1937; US 11,961,589 B2)." + ResearchGrade)]
    public static CallCfdnaVariantOriginResult CallCfdnaVariantOrigin(
        [Description("Paired plasma and matched white-blood-cell read counts per variant; no mutant count may exceed its depth.")] CfDnaWbcCountsItem[] variants,
        [Description("Origin-model preset, case-insensitive: breast_prostate (library default, fold 1.9 at allele frequency 0) or lung (fold 1.7).")] string? cfDnaOriginModel = null)
    {
        var calls = OncologyAnalyzer.CallCfDnaVariantOrigin(
            ToCfDnaWbcCounts(variants, nameof(variants)),
            ParseCfDnaOriginModel(cfDnaOriginModel, nameof(cfDnaOriginModel)));

        var items = new CfDnaOriginCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new CfDnaOriginCallItem(
                ToCfDnaWbcCountsItem(call.Counts),
                call.Origin.ToString(),
                call.Posterior,
                call.SmoothedRatio,
                call.WbcScore,
                call.Source.ToString(),
                call.IsWbcMatched);
        }

        return new CallCfdnaVariantOriginResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CfDnaExceedsWbcProbability(int, int, int, int, CfDnaOriginModel?)</c>: the joint
    /// cfDNA / white-blood-cell model's posterior that the plasma allele frequency exceeds k times the
    /// white-blood-cell allele frequency (US 11,961,589 B2; Razavi et al. 2019).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="cfDnaAltReads">Mutant reads in plasma.</param>
    /// <param name="cfDnaDepth">Total covering reads in plasma.</param>
    /// <param name="wbcAltReads">Mutant reads in the matched white-blood-cell sample.</param>
    /// <param name="wbcDepth">Total covering reads in the matched white-blood-cell sample.</param>
    /// <param name="cfDnaOriginModel">Name of the bundled origin-model preset.</param>
    /// <returns>The posterior probability.</returns>
    [McpServerTool(Name = "cfdna_exceeds_wbc_probability", Title = "Oncology — cfDNA Exceeds WBC Probability", ReadOnly = true, OpenWorld = false)]
    [Description("Posterior probability that the plasma allele frequency exceeds k times the matched white-blood-cell allele frequency, a double integral over the two allele-frequency posteriors with the published fold curve (k = 1.9 at allele frequency 0 for breast and prostate, 1.7 for lung) (US 11,961,589 B2; Razavi et al. 2019, Nature Medicine 25:1928-1937)." + ResearchGrade)]
    public static CfdnaExceedsWbcProbabilityResult CfdnaExceedsWbcProbability(
        [Description("Mutant reads in plasma (>= 0, <= cfDnaDepth).")] int cfDnaAltReads,
        [Description("Total covering reads in plasma (>= 0).")] int cfDnaDepth,
        [Description("Mutant reads in the matched white-blood-cell sample (>= 0, <= wbcDepth).")] int wbcAltReads,
        [Description("Total covering reads in the matched white-blood-cell sample (>= 0).")] int wbcDepth,
        [Description("Origin-model preset, case-insensitive: breast_prostate (library default, fold 1.9) or lung (fold 1.7).")] string? cfDnaOriginModel = null)
    {
        RequireReadCounts(cfDnaAltReads, cfDnaDepth, nameof(cfDnaAltReads), nameof(cfDnaDepth));
        RequireReadCounts(wbcAltReads, wbcDepth, nameof(wbcAltReads), nameof(wbcDepth));

        return new CfdnaExceedsWbcProbabilityResult(OncologyAnalyzer.CfDnaExceedsWbcProbability(
            cfDnaAltReads,
            cfDnaDepth,
            wbcAltReads,
            wbcDepth,
            ParseCfDnaOriginModel(cfDnaOriginModel, nameof(cfDnaOriginModel))));
    }

    #endregion

    // Argument shaping shared by the ctDNA, MRD, INVAR and CHIP tools.

    private static OncologyAnalyzer.TumorMarker ToTumorMarker(TumorMarkerItem marker, string parameterName)
    {
        RequireNonNegative(marker.PlasmaAltReads, parameterName);
        RequireNonNegative(marker.PlasmaTotalReads, parameterName);

        return new OncologyAnalyzer.TumorMarker(
            marker.Chromosome,
            marker.Position,
            marker.ReferenceAllele,
            marker.AlternateAllele,
            marker.PlasmaAltReads,
            marker.PlasmaTotalReads);
    }

    private static OncologyAnalyzer.TumorMarker[] ToTumorMarkers(TumorMarkerItem[] markers, string parameterName)
    {
        RequireNotNull(markers, parameterName);

        var library = new OncologyAnalyzer.TumorMarker[markers.Length];
        for (int i = 0; i < library.Length; i++)
        {
            TumorMarkerItem marker = markers[i];
            RequireNotNull(marker, parameterName);
            library[i] = ToTumorMarker(marker, parameterName);
        }

        return library;
    }

    private static DetectMrdResult ToDetectMrdResult(OncologyAnalyzer.MrdResult result)
        => new(
            result.Status.ToString(),
            result.DetectedVariantCount,
            result.TrackedVariantCount,
            result.IntegratedMutantAlleleFraction,
            result.DetectionProbability);

    private static OncologyAnalyzer.InvarLocus ToInvarLocus(InvarLocusItem locus, string parameterName)
    {
        RequireReadCounts(
            locus.PlasmaAltReads, locus.PlasmaTotalReads, parameterName, parameterName);
        RequireFraction(locus.TumorAlleleFraction, parameterName);
        RequireBackgroundErrorRate(locus.BackgroundErrorRate, parameterName);

        if (locus.BackgroundDepth < 0)
        {
            throw new ArgumentException(
                $"A background depth cannot be negative (got {locus.BackgroundDepth}).", parameterName);
        }

        return new OncologyAnalyzer.InvarLocus(
            locus.PlasmaAltReads,
            locus.PlasmaTotalReads,
            locus.TumorAlleleFraction,
            locus.BackgroundErrorRate)
        {
            BackgroundDepth = locus.BackgroundDepth,
            MutationContext = locus.MutationContext,
            LocusNoisePass = locus.LocusNoisePass,
            BothStrandsPass = locus.BothStrandsPass,
            OutlierPass = locus.OutlierPass,
        };
    }

    private static InvarLocusItem ToInvarLocusItem(OncologyAnalyzer.InvarLocus locus)
        => new(
            locus.PlasmaAltReads,
            locus.PlasmaTotalReads,
            locus.TumorAlleleFraction,
            locus.BackgroundErrorRate)
        {
            BackgroundDepth = locus.BackgroundDepth,
            MutationContext = locus.MutationContext,
            LocusNoisePass = locus.LocusNoisePass,
            BothStrandsPass = locus.BothStrandsPass,
            OutlierPass = locus.OutlierPass,
        };

    private static OncologyAnalyzer.InvarLocus[] ToInvarLoci(InvarLocusItem[] loci, string parameterName)
    {
        RequireNotNull(loci, parameterName);

        var library = new OncologyAnalyzer.InvarLocus[loci.Length];
        for (int i = 0; i < library.Length; i++)
        {
            InvarLocusItem locus = loci[i];
            RequireNotNull(locus, parameterName);
            library[i] = ToInvarLocus(locus, parameterName);
        }

        return library;
    }

    private static OncologyAnalyzer.InvarMolecule[] ToInvarMolecules(
        InvarMoleculeItem[] molecules, string parameterName)
    {
        RequireNotNull(molecules, parameterName);

        var library = new OncologyAnalyzer.InvarMolecule[molecules.Length];
        for (int i = 0; i < library.Length; i++)
        {
            InvarMoleculeItem molecule = molecules[i];
            RequireNotNull(molecule, parameterName);
            RequireNonNegative(molecule.FragmentLength, parameterName);
            RequireFraction(molecule.TumorAlleleFraction, parameterName);
            RequireBackgroundErrorRate(molecule.BackgroundErrorRate, parameterName);

            if (molecule.BackgroundDepth < 0)
            {
                throw new ArgumentException(
                    $"A background depth cannot be negative (got {molecule.BackgroundDepth}).", parameterName);
            }

            library[i] = new OncologyAnalyzer.InvarMolecule(
                molecule.IsMutant,
                molecule.FragmentLength,
                molecule.TumorAlleleFraction,
                molecule.BackgroundErrorRate)
            {
                BackgroundDepth = molecule.BackgroundDepth,
            };
        }

        return library;
    }

    private static OncologyAnalyzer.InvarScoreObservation[] ToInvarScoreObservations(
        InvarScoreObservationItem[] scores, string parameterName)
    {
        RequireNotNull(scores, parameterName);

        var library = new OncologyAnalyzer.InvarScoreObservation[scores.Length];
        for (int i = 0; i < library.Length; i++)
        {
            InvarScoreObservationItem score = scores[i];
            RequireNotNull(score, parameterName);
            library[i] = new OncologyAnalyzer.InvarScoreObservation(
                score.Score, score.MutantReadsPresent, score.InformativeReads);
        }

        return library;
    }

    private static EstimateInvarSignalResult ToInvarSignalResult(OncologyAnalyzer.InvarSignalResult result)
        => new(
            NullIfNotFinite(result.IntegratedMutantAlleleFractionV2),
            result.EstimatedTumorFraction,
            result.LikelihoodRatio,
            result.Detected,
            result.LocusCount);

    // The size profile travels as JSON (Evidence rule 6): the per-length probabilities of the window are
    // read off the library object, and FromProbabilities is its documented inverse.
    private static FragmentSizeProfileItem ToFragmentSizeProfileItem(
        OncologyAnalyzer.FragmentSizeProfile profile)
    {
        int length = profile.MaxLength - profile.MinLength + 1;
        var mutant = new Dictionary<int, double>(length);
        var normal = new Dictionary<int, double>(length);
        for (int fragmentLength = profile.MinLength; fragmentLength <= profile.MaxLength; fragmentLength++)
        {
            mutant[fragmentLength] = profile.MutantProbability(fragmentLength);
            normal[fragmentLength] = profile.NormalProbability(fragmentLength);
        }

        return new FragmentSizeProfileItem(profile.MinLength, profile.MaxLength, mutant, normal);
    }

    private static OncologyAnalyzer.FragmentSizeProfile ToFragmentSizeProfile(
        FragmentSizeProfileItem profile, string parameterName)
    {
        RequireNotNull(profile, parameterName);
        RequireNotNull(profile.MutantProbabilities, parameterName);
        RequireNotNull(profile.NormalProbabilities, parameterName);

        return OncologyAnalyzer.FragmentSizeProfile.FromProbabilities(
            profile.MutantProbabilities,
            profile.NormalProbabilities,
            profile.MinLength,
            profile.MaxLength);
    }

    private static OncologyAnalyzer.ChipVariant ToChipVariant(ChipVariantItem variant, string parameterName)
    {
        RequireNotNull(variant, parameterName);
        RequireFraction(variant.Vaf, parameterName);
        RequireNonNegative(variant.AltReads, parameterName);

        return new OncologyAnalyzer.ChipVariant(
            variant.Chromosome,
            variant.Position,
            variant.ReferenceAllele,
            variant.AlternateAllele,
            variant.Gene,
            variant.Vaf,
            variant.AltReads);
    }

    /// <summary>Validates that an argument is a finite fraction in [0, 1].</summary>
    /// <param name="value">The fraction supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentException">The value is not a finite number in [0, 1].</exception>
    private static void RequireFraction(double value, string parameterName)
    {
        if (!double.IsFinite(value) || value < 0.0 || value > 1.0)
        {
            throw new ArgumentException(
                $"A fraction in [0, 1] is required (got {value}).", parameterName);
        }
    }

    private static ChipVariantItem ToChipVariantItem(OncologyAnalyzer.ChipVariant variant)
        => new(
            variant.Chromosome,
            variant.Position,
            variant.ReferenceAllele,
            variant.AlternateAllele,
            variant.Gene,
            variant.Vaf,
            variant.AltReads);

    private static OncologyAnalyzer.ChipVariant[] ToChipVariants(ChipVariantItem[] variants, string parameterName)
    {
        RequireNotNull(variants, parameterName);

        var library = new OncologyAnalyzer.ChipVariant[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToChipVariant(variants[i], parameterName);
        }

        return library;
    }

    private static ChipVariantsResult ToChipVariantsResult(
        IReadOnlyList<OncologyAnalyzer.ChipVariant> variants)
    {
        var items = new ChipVariantItem[variants.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToChipVariantItem(variants[i]);
        }

        return new ChipVariantsResult(items);
    }

    private static OncologyAnalyzer.ChipMutation ToChipMutation(ChipMutationItem mutation, string parameterName)
    {
        RequireNotNull(mutation, parameterName);

        if (mutation.FirstResidue is int first && mutation.LastResidue is int last && last < first)
        {
            throw new ArgumentException(
                $"The residue range is inverted (first {first}, last {last}).", parameterName);
        }

        return new OncologyAnalyzer.ChipMutation(
            ParseEnum<OncologyAnalyzer.ChipMutationClass>(mutation.Class, parameterName),
            mutation.FirstResidue,
            mutation.LastResidue,
            mutation.ReferenceResidue,
            mutation.AlternateResidues,
            mutation.Exon);
    }

    private static OncologyAnalyzer.CfDnaWbcCounts[] ToCfDnaWbcCounts(
        CfDnaWbcCountsItem[] variants, string parameterName)
    {
        RequireNotNull(variants, parameterName);

        var library = new OncologyAnalyzer.CfDnaWbcCounts[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            CfDnaWbcCountsItem variant = variants[i];
            RequireNotNull(variant, parameterName);
            library[i] = new OncologyAnalyzer.CfDnaWbcCounts(
                variant.Chromosome,
                variant.Position,
                variant.ReferenceAllele,
                variant.AlternateAllele,
                variant.Gene,
                variant.CfDnaAltReads,
                variant.CfDnaDepth,
                variant.WbcAltReads,
                variant.WbcDepth,
                variant.Annotation is null
                    ? null
                    : new OncologyAnalyzer.CfDnaVariantAnnotation
                    {
                        Quality = variant.Annotation.Quality,
                        IsReadEdge = variant.Annotation.IsReadEdge,
                        IsSynonymous = variant.Annotation.IsSynonymous,
                        CalledInBiopsy = variant.Annotation.CalledInBiopsy,
                        CalledInCfDna = variant.Annotation.CalledInCfDna,
                        BiopsyAltReads = variant.Annotation.BiopsyAltReads,
                    });
        }

        return library;
    }

    private static CfDnaWbcCountsItem ToCfDnaWbcCountsItem(OncologyAnalyzer.CfDnaWbcCounts counts)
        => new(
            counts.Chromosome,
            counts.Position,
            counts.ReferenceAllele,
            counts.AlternateAllele,
            counts.Gene,
            counts.CfDnaAltReads,
            counts.CfDnaDepth,
            counts.WbcAltReads,
            counts.WbcDepth,
            counts.Annotation is null
                ? null
                : new CfDnaVariantAnnotationItem(
                    counts.Annotation.Quality,
                    counts.Annotation.IsReadEdge,
                    counts.Annotation.IsSynonymous,
                    counts.Annotation.CalledInBiopsy,
                    counts.Annotation.CalledInCfDna,
                    counts.Annotation.BiopsyAltReads));

    // The two bundled CfDnaOriginModel presets are selected by name (Evidence D-3); the preset itself is
    // library data, not a tool.
    private static OncologyAnalyzer.CfDnaOriginModel? ParseCfDnaOriginModel(string? name, string parameterName)
    {
        if (string.IsNullOrWhiteSpace(name))
        {
            return null;
        }

        return name.Trim().ToLowerInvariant() switch
        {
            "breast_prostate" => OncologyAnalyzer.CfDnaOriginModel.BreastProstate,
            "lung" => OncologyAnalyzer.CfDnaOriginModel.Lung,
            _ => throw new ArgumentException(
                $"Unknown cfDNA origin model '{name}'; allowed names: breast_prostate, lung.", parameterName),
        };
    }

    /// <summary>
    /// Validates an optional gene panel that REPLACES a bundled one: an empty panel would silently match
    /// nothing, and a blank entry is not a gene symbol.
    /// </summary>
    /// <param name="genes">The panel supplied by the caller, or null for the bundled panel.</param>
    /// <param name="parameterName">Name of the tool parameter the panel came from.</param>
    /// <returns>The same panel, or null.</returns>
    /// <exception cref="ArgumentException">The panel is empty or carries a blank entry.</exception>
    private static string[]? RequireGenePanel(string[]? genes, string parameterName)
    {
        if (genes is null)
        {
            return null;
        }

        if (genes.Length == 0)
        {
            throw new ArgumentException(
                "A replacement gene panel must name at least one gene; omit it for the bundled panel.",
                parameterName);
        }

        foreach (string gene in genes)
        {
            RequireSymbol(gene, parameterName);
        }

        return genes;
    }

    /// <summary>Validates a fragment-length count map: lengths are positive and counts are not negative.</summary>
    /// <param name="counts">The count map supplied by the caller.</param>
    /// <param name="parameterName">Name of the tool parameter the map came from.</param>
    /// <exception cref="ArgumentNullException">The map is null.</exception>
    /// <exception cref="ArgumentException">A length or a count is negative.</exception>
    private static void RequireFragmentLengthCounts(Dictionary<int, int> counts, string parameterName)
    {
        RequireNotNull(counts, parameterName);

        foreach ((int length, int count) in counts)
        {
            if (length < 0)
            {
                throw new ArgumentException(
                    $"A fragment length cannot be negative (got {length}).", parameterName);
            }

            if (count < 0)
            {
                throw new ArgumentException(
                    $"A molecule count cannot be negative (got {count}).", parameterName);
            }
        }
    }

    /// <summary>
    /// Validates an INVAR background (non-reference) error rate. INVAR2 divides by (1 - e), so the rate must
    /// stay strictly below 1 (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084).
    /// </summary>
    /// <param name="value">The error rate supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentException">The rate is not a finite number in [0, 1).</exception>
    private static void RequireBackgroundErrorRate(double value, string parameterName)
    {
        if (!double.IsFinite(value) || value < 0.0 || value >= 1.0)
        {
            throw new ArgumentException(
                $"A background error rate must be a finite value in [0, 1) (got {value}).", parameterName);
        }
    }

    /// <summary>Validates a mutant-read / depth pair.</summary>
    /// <param name="altReads">Mutant supporting reads.</param>
    /// <param name="depth">Total covering reads.</param>
    /// <param name="altParameterName">Name of the mutant-read parameter.</param>
    /// <param name="depthParameterName">Name of the depth parameter.</param>
    /// <exception cref="ArgumentException">A count is negative or the mutant reads exceed the depth.</exception>
    private static void RequireReadCounts(
        int altReads, int depth, string altParameterName, string depthParameterName)
    {
        RequireNonNegative(altReads, altParameterName);
        RequireNonNegative(depth, depthParameterName);

        if (altReads > depth)
        {
            throw new ArgumentException(
                $"There cannot be more mutant reads ({altReads}) than covering reads ({depth}).",
                altParameterName);
        }
    }
}
