using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Driver genes, sequencing artifacts and cancer-variant annotation. Bindings over
/// <c>OncologyAnalyzer.DriversArtifactsAnnotation.cs</c> (units ONCO-DRIVER-001, ONCO-ARTIFACT-001 and
/// ONCO-ANNOT-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Driver genes (ONCO-DRIVER-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyGene(IEnumerable&lt;GeneMutation&gt;, DriverGeneRuleOptions)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs</c>):
    /// the 20/20 rule (Vogelstein et al. 2013, Science 339:1546-1558).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutations">All observed mutations of one gene.</param>
    /// <param name="minOncogeneRecurrentMutations">Recurrent mutations an oncogene call needs.</param>
    /// <param name="minTumorSuppressorInactivatingMutations">Inactivating mutations a suppressor call needs.</param>
    /// <param name="recurrentPositionMinCount">Mutations at one codon before it counts as recurrent.</param>
    /// <returns>The gene's role with the two 20/20 fractions.</returns>
    [McpServerTool(Name = "classify_gene", Title = "Oncology — Classify Driver Gene", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a gene as Oncogene, TumorSuppressor or Ambiguous by the Vogelstein 20/20 rule: over 20 % of its mutations recurrent missense (oncogene) or over 20 % inactivating (tumour suppressor) (Vogelstein et al. 2013, Science 339:1546-1558)." + ResearchGrade)]
    public static ClassifyGeneResult ClassifyGene(
        [Description("All observed mutations of the gene, one entry per mutation.")] GeneMutationItem[] mutations,
        [Description("Recurrent missense / in-frame mutations an oncogene call needs (>= 0); 0 (library default) applies the fraction rule alone, 10 reproduces the Vogelstein count thresholds.")] int minOncogeneRecurrentMutations = 0,
        [Description("Inactivating mutations a tumour-suppressor call needs (>= 0); 0 (library default) applies the fraction rule alone, 7 reproduces the Vogelstein count thresholds.")] int minTumorSuppressorInactivatingMutations = 0,
        [Description("Mutations at the same codon before that codon counts as recurrent (>= 2); library default 2.")] int recurrentPositionMinCount = OncologyAnalyzer.RecurrentPositionMinCount)
    {
        var classification = OncologyAnalyzer.ClassifyGene(
            ToGeneMutations(mutations),
            ToDriverGeneRuleOptions(
                minOncogeneRecurrentMutations,
                minTumorSuppressorInactivatingMutations,
                recurrentPositionMinCount));

        return new ClassifyGeneResult(
            classification.Gene,
            classification.Role.ToString(),
            classification.TruncatingFraction,
            classification.RecurrentMissenseFraction,
            classification.MutationCount);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ScoreDriverPotential(IEnumerable&lt;GeneMutation&gt;)</c>: the larger of
    /// the two 20/20-rule fractions (Vogelstein et al. 2013, Science 339:1546-1558).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutations">All observed mutations of one gene; at least one.</param>
    /// <returns>The driver score.</returns>
    [McpServerTool(Name = "score_driver_potential", Title = "Oncology — Score Driver Potential", ReadOnly = true, OpenWorld = false)]
    [Description("Driver potential of a gene in [0, 1]: the larger of its recurrent-missense and truncating mutation fractions (Vogelstein et al. 2013, Science 339:1546-1558)." + ResearchGrade)]
    public static ScoreDriverPotentialResult ScoreDriverPotential(
        [Description("All observed mutations of the gene; at least one, since the score is a fraction of them.")] GeneMutationItem[] mutations)
    {
        var library = ToGeneMutations(mutations);
        if (library.Length == 0)
        {
            throw new ArgumentException(
                "At least one mutation is required: the driver score is a fraction of the gene's mutations.",
                nameof(mutations));
        }

        return new ScoreDriverPotentialResult(OncologyAnalyzer.ScoreDriverPotential(library));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.MatchCancerHotspots(GeneMutation, IReadOnlySet&lt;(string, int)&gt;)</c>: a hotspot is
    /// a specific codon of a specific gene (Chang et al. 2016, Nature Biotechnology 34(2):155-163).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutation">The mutation to test.</param>
    /// <param name="knownHotspots">The caller's hotspot set.</param>
    /// <returns>Whether the mutation sits on a hotspot.</returns>
    [McpServerTool(Name = "match_cancer_hotspots", Title = "Oncology — Match Cancer Hotspots", ReadOnly = true, OpenWorld = false)]
    [Description("Test whether a mutation sits on a known cancer hotspot: a hotspot is a specific codon of a specific gene, so neither the gene alone nor the codon alone matches (Chang et al. 2016, Nature Biotechnology 34(2):155-163)." + ResearchGrade)]
    public static MatchCancerHotspotsResult MatchCancerHotspots(
        [Description("The mutation to test, with its gene and 1-based codon position.")] GeneMutationItem mutation,
        [Description("The caller-supplied hotspot set, each entry a gene and a codon position.")] HotspotItem[] knownHotspots)
        => new(OncologyAnalyzer.MatchCancerHotspots(
            ToGeneMutation(mutation, nameof(mutation)), ToHotspotSet(knownHotspots)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyDriverMutations(IEnumerable&lt;GeneMutation&gt;, IReadOnlySet&lt;(string, int)&gt;, DriverGeneRuleOptions)</c>:
    /// a driver gene also carries passengers, so only the mutations that make up its score are returned
    /// (Vogelstein et al. 2013; Pereira et al. 2016, Nature Communications 7:11479).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutations">All somatic coding mutations of the sample.</param>
    /// <param name="knownHotspots">Optional hotspot set that rescues a mutation in a non-driver gene.</param>
    /// <param name="minOncogeneRecurrentMutations">Recurrent mutations an oncogene call needs.</param>
    /// <param name="minTumorSuppressorInactivatingMutations">Inactivating mutations a suppressor call needs.</param>
    /// <param name="recurrentPositionMinCount">Mutations at one codon before it counts as recurrent.</param>
    /// <returns>The driver mutations, a subset of the input in input order.</returns>
    [McpServerTool(Name = "identify_driver_mutations", Title = "Oncology — Identify Driver Mutations", ReadOnly = true, OpenWorld = false)]
    [Description("Select the driver mutations of a sample: each gene is classified by the Vogelstein 20/20 rule and only the mutations that make up its score are kept (an oncogene's recurrent mutations, a tumour suppressor's inactivating ones), plus any mutation on a supplied hotspot. The result is a subset of the input, in input order (Vogelstein et al. 2013; Pereira et al. 2016, Nature Communications 7:11479)." + ResearchGrade)]
    public static IdentifyDriverMutationsResult IdentifyDriverMutations(
        [Description("All somatic coding mutations of the sample, one entry per observed mutation.")] GeneMutationItem[] mutations,
        [Description("Optional hotspot set; a mutation on one of these codons is a driver whatever its gene's role. Omit for none.")] HotspotItem[]? knownHotspots = null,
        [Description("Recurrent missense / in-frame mutations an oncogene call needs (>= 0); 0 (library default) applies the fraction rule alone.")] int minOncogeneRecurrentMutations = 0,
        [Description("Inactivating mutations a tumour-suppressor call needs (>= 0); 0 (library default) applies the fraction rule alone.")] int minTumorSuppressorInactivatingMutations = 0,
        [Description("Mutations at the same codon before that codon counts as recurrent (>= 2); library default 2.")] int recurrentPositionMinCount = OncologyAnalyzer.RecurrentPositionMinCount)
    {
        var drivers = OncologyAnalyzer.IdentifyDriverMutations(
            ToGeneMutations(mutations),
            knownHotspots is null ? null : ToHotspotSet(knownHotspots),
            ToDriverGeneRuleOptions(
                minOncogeneRecurrentMutations,
                minTumorSuppressorInactivatingMutations,
                recurrentPositionMinCount));

        var items = new GeneMutationItem[drivers.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = new GeneMutationItem(
                drivers[i].Gene, drivers[i].ProteinPosition, drivers[i].Consequence.ToString());
        }

        return new IdentifyDriverMutationsResult(items);
    }

    #endregion

    #region Sequencing artifacts (ONCO-ARTIFACT-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateGivScore(int, int)</c>: the read-1 over read-2 imbalance of
    /// the alternate allele (Chen et al. 2017, Science 355(6326):752-756; Ettwiller Damage-estimator).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="r1Count">Alternate-supporting reads in read 1.</param>
    /// <param name="r2Count">Alternate-supporting reads in read 2.</param>
    /// <returns>The GIV score.</returns>
    [McpServerTool(Name = "giv_score", Title = "Oncology — GIV Score", ReadOnly = true, OpenWorld = false)]
    [Description("Global imbalance value (GIV): alternate-supporting read-1 observations divided by read-2 observations; 1 means balanced, above 1.5 means a damaged library, and one-sided support with no read-2 observation has no finite ratio (Chen et al. 2017, Science 355(6326):752-756)." + ResearchGrade)]
    public static GivScoreResult GivScore(
        [Description("Alternate-supporting reads in read 1 (>= 0).")] int r1Count,
        [Description("Alternate-supporting reads in read 2 (>= 0).")] int r2Count)
        => new(NullIfNotFinite(OncologyAnalyzer.CalculateGivScore(r1Count, r2Count)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateStrandBias(int, int, int, int)</c>: the GATK FisherStrand
    /// annotation, a Phred-scaled Fisher exact p (GATK <c>FisherStrand</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="refForward">Reference reads on the forward strand.</param>
    /// <param name="refReverse">Reference reads on the reverse strand.</param>
    /// <param name="altForward">Alternate reads on the forward strand.</param>
    /// <param name="altReverse">Alternate reads on the reverse strand.</param>
    /// <returns>The FS value.</returns>
    [McpServerTool(Name = "strand_bias", Title = "Oncology — Strand Bias (FisherStrand)", ReadOnly = true, OpenWorld = false)]
    [Description("GATK FisherStrand (FS): the Phred-scaled Fisher exact p-value of the strand contingency table; 0 means no strand bias (GATK FisherStrand annotation)." + ResearchGrade)]
    public static StrandBiasResult StrandBias(
        [Description("Reference-supporting reads on the forward strand (>= 0).")] int refForward,
        [Description("Reference-supporting reads on the reverse strand (>= 0).")] int refReverse,
        [Description("Alternate-supporting reads on the forward strand (>= 0).")] int altForward,
        [Description("Alternate-supporting reads on the reverse strand (>= 0).")] int altReverse)
        => new(NullIfNotFinite(
            OncologyAnalyzer.CalculateStrandBias(refForward, refReverse, altForward, altReverse)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateStrandOddsRatio(int, int, int, int)</c>: the GATK symmetric
    /// odds ratio annotation (GATK <c>StrandOddsRatio</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="refForward">Reference reads on the forward strand.</param>
    /// <param name="refReverse">Reference reads on the reverse strand.</param>
    /// <param name="altForward">Alternate reads on the forward strand.</param>
    /// <param name="altReverse">Alternate reads on the reverse strand.</param>
    /// <returns>The SOR value.</returns>
    [McpServerTool(Name = "strand_odds_ratio", Title = "Oncology — Strand Odds Ratio", ReadOnly = true, OpenWorld = false)]
    [Description("GATK StrandOddsRatio (SOR): the symmetric, depth-tolerant odds ratio of the strand contingency table, which keeps its value as coverage grows where FisherStrand does not (GATK StrandOddsRatio annotation)." + ResearchGrade)]
    public static StrandOddsRatioResult StrandOddsRatio(
        [Description("Reference-supporting reads on the forward strand (>= 0).")] int refForward,
        [Description("Reference-supporting reads on the reverse strand (>= 0).")] int refReverse,
        [Description("Alternate-supporting reads on the forward strand (>= 0).")] int altForward,
        [Description("Alternate-supporting reads on the reverse strand (>= 0).")] int altReverse)
        => new(NullIfNotFinite(
            OncologyAnalyzer.CalculateStrandOddsRatio(refForward, refReverse, altForward, altReverse)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyArtifact(ArtifactObservation)</c>: C&gt;T / G&gt;A is FFPE
    /// deamination (Do and Dobrovic 2015, Clinical Chemistry 61(1):64-71), G&gt;T / C&gt;A is 8-oxoguanine
    /// damage confirmed by the GIV imbalance (Chen et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="observation">The candidate substitution with its strand and read evidence.</param>
    /// <returns>The artifact class with its GIV and strand-bias evidence.</returns>
    [McpServerTool(Name = "classify_artifact", Title = "Oncology — Classify Sequencing Artifact", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a substitution as FfpeDeamination (C>T or G>A), OxoG (G>T or C>A confirmed by a GIV above 1.5) or None, reporting the GIV and FisherStrand evidence behind the call (Do and Dobrovic 2015, Clinical Chemistry 61(1):64-71; Chen et al. 2017, Science 355(6326):752-756)." + ResearchGrade)]
    public static ClassifyArtifactResult ClassifyArtifact(
        [Description("The candidate substitution with its strand-resolved and read-resolved counts.")] ArtifactObservationItem observation)
    {
        var call = OncologyAnalyzer.ClassifyArtifact(ToArtifactObservation(observation, nameof(observation)));
        return new ClassifyArtifactResult(
            call.Type.ToString(),
            NullIfNotFinite(call.GivScore),
            NullIfNotFinite(call.StrandBiasPhred),
            call.IsArtifact);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectOxoGArtifacts(IEnumerable&lt;ArtifactObservation&gt;)</c>: the
    /// OxoG calls whose GIV imbalance confirms the damage (Chen et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The candidate substitutions.</param>
    /// <returns>Only the confirmed OxoG calls.</returns>
    [McpServerTool(Name = "detect_oxog_artifacts", Title = "Oncology — Detect OxoG Artifacts", ReadOnly = true, OpenWorld = false)]
    [Description("Select the 8-oxoguanine artifacts of a variant set: G>T or C>A substitutions whose read-1 / read-2 imbalance (GIV) is above the damaged-library threshold of 1.5 (Chen et al. 2017, Science 355(6326):752-756)." + ResearchGrade)]
    public static DetectOxogArtifactsResult DetectOxogArtifacts(
        [Description("The candidate substitutions with their strand-resolved and read-resolved counts.")] ArtifactObservationItem[] variants)
    {
        var calls = OncologyAnalyzer.DetectOxoGArtifacts(ToArtifactObservations(variants));

        var items = new ArtifactCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new ArtifactCallItem(
                call.Type.ToString(),
                NullIfNotFinite(call.GivScore),
                NullIfNotFinite(call.StrandBiasPhred),
                call.IsArtifact);
        }

        return new DetectOxogArtifactsResult(items);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.FilterArtifacts(IEnumerable&lt;ArtifactObservation&gt;)</c>: drops every
    /// observation the artifact classifier flags (Do and Dobrovic 2015; Chen et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The candidate substitutions.</param>
    /// <returns>Only the observations that are not artifacts.</returns>
    [McpServerTool(Name = "filter_artifacts", Title = "Oncology — Filter Sequencing Artifacts", ReadOnly = true, OpenWorld = false)]
    [Description("Remove the sequencing artifacts from a variant set: every substitution the artifact classifier flags as FFPE deamination or confirmed OxoG is dropped, the rest are kept in input order (Do and Dobrovic 2015; Chen et al. 2017)." + ResearchGrade)]
    public static FilterArtifactsResult FilterArtifacts(
        [Description("The candidate substitutions with their strand-resolved and read-resolved counts.")] ArtifactObservationItem[] variants)
    {
        var kept = OncologyAnalyzer.FilterArtifacts(ToArtifactObservations(variants));

        var items = new ArtifactObservationItem[kept.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var variant = kept[i];
            items[i] = new ArtifactObservationItem(
                variant.ReferenceAllele.ToString(),
                variant.AlternateAllele.ToString(),
                variant.RefForward,
                variant.RefReverse,
                variant.AltForward,
                variant.AltReverse,
                variant.AltReadsR1,
                variant.AltReadsR2);
        }

        return new FilterArtifactsResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EstimateDamage(IEnumerable&lt;string&gt;, IEnumerable&lt;string&gt;, DamageEstimationOptions)</c>:
    /// the library-wide GIV scores of Ettwiller's <c>estimate_damage.pl</c> from the read-1 and read-2 mpileups
    /// (Chen et al. 2017, Science 355(6326):752-756).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="read1Mpileup">mpileup lines of the first-in-pair reads.</param>
    /// <param name="read2Mpileup">mpileup lines of the second-in-pair reads.</param>
    /// <param name="qualityScore">Base quality a base must exceed to count.</param>
    /// <param name="minCoverageLimit">Smallest usable mpileup depth.</param>
    /// <param name="maxCoverageLimit">Largest usable mpileup depth.</param>
    /// <param name="excludeSoftMaskedReference">Whether soft-masked reference positions are skipped.</param>
    /// <returns>One row per substitution family.</returns>
    [McpServerTool(Name = "estimate_oxidative_damage", Title = "Oncology — Estimate Oxidative Damage", ReadOnly = true, OpenWorld = false)]
    [Description("Library-wide damage estimate from the read-1 and read-2 samtools mpileups: per substitution family the read-oriented counts become a frequency over the reference-base totals, and GIV is that frequency over its reverse complement's (Ettwiller Damage-estimator estimate_damage.pl; Chen et al. 2017, Science 355(6326):752-756)." + ResearchGrade)]
    public static EstimateOxidativeDamageResult EstimateOxidativeDamage(
        [Description("mpileup lines of the first-in-pair reads, as produced by samtools mpileup -O -s.")] string[] read1Mpileup,
        [Description("mpileup lines of the second-in-pair reads, as produced by samtools mpileup -O -s.")] string[] read2Mpileup,
        [Description("A base counts only if its Phred+33 quality is strictly above this (estimate_damage.pl --qualityscore); library default 30.")] int qualityScore = 30,
        [Description("Smallest mpileup depth of a usable position (estimate_damage.pl --min_coverage_limit); library default 1, and must not exceed maxCoverageLimit.")] int minCoverageLimit = 1,
        [Description("Largest mpileup depth of a usable position (estimate_damage.pl --max_coverage_limit); library default 100.")] int maxCoverageLimit = 100,
        [Description("true (default): skip lower-case (soft-masked) reference positions, as estimate_damage.pl --soft_masked 1 does.")] bool excludeSoftMaskedReference = true)
    {
        ArgumentNullException.ThrowIfNull(read1Mpileup);
        ArgumentNullException.ThrowIfNull(read2Mpileup);

        if (minCoverageLimit > maxCoverageLimit)
        {
            throw new ArgumentException(
                $"The coverage window is inverted: minCoverageLimit {minCoverageLimit} is above maxCoverageLimit {maxCoverageLimit}, so no position can be used.",
                nameof(minCoverageLimit));
        }

        var estimates = OncologyAnalyzer.EstimateDamage(
            read1Mpileup,
            read2Mpileup,
            new OncologyAnalyzer.DamageEstimationOptions(
                qualityScore, minCoverageLimit, maxCoverageLimit, excludeSoftMaskedReference));

        var rows = new GivEstimateResult[estimates.Count];
        for (int i = 0; i < rows.Length; i++)
        {
            var estimate = estimates[i];
            rows[i] = new GivEstimateResult(
                estimate.ReferenceBase.ToString(),
                estimate.ReadBase.ToString(),
                estimate.VariantType,
                estimate.Count,
                estimate.Frequency,
                NullIfNotFinite(estimate.GivScore));
        }

        return new EstimateOxidativeDamageResult(rows);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.LearnReadOrientationModel(IEnumerable&lt;ReadOrientationSite&gt;, double, int, int)</c>:
    /// GATK's per-context expectation maximisation (GATK <c>LearnReadOrientationModel</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="sites">Read-orientation counts of the sample's sites.</param>
    /// <param name="convergenceThreshold">Euclidean prior change at which the EM stops.</param>
    /// <param name="maxIterations">Maximum EM iterations.</param>
    /// <param name="maxDepth">Depth cap of reference and single-alternate-read sites.</param>
    /// <returns>The prior of each of the 64 three-base contexts.</returns>
    [McpServerTool(Name = "learn_read_orientation_model", Title = "Oncology — Learn Read-Orientation Model", ReadOnly = true, OpenWorld = false)]
    [Description("Learn the GATK read-orientation artifact priors by expectation maximisation: one prior per three-base reference context, a context pooled with its reverse complement, contexts without evidence keeping the flat prior, and all 64 contexts returned (GATK LearnReadOrientationModel)." + ResearchGrade)]
    public static LearnReadOrientationModelResult LearnReadOrientationModel(
        [Description("Read-orientation counts of the sample's candidate sites; the reference context is three bases and the alternate base differs from its middle base.")] ReadOrientationSiteItem[] sites,
        [Description("The EM stops when the Euclidean change of the prior is at most this (finite, > 0); library default 1e-4 (GATK).")] double convergenceThreshold = 1e-4,
        [Description("Maximum EM iterations (>= 1); library default 20 (GATK).")] int maxIterations = 20,
        [Description("Depth cap of reference and single-alternate-read sites (>= 1); library default 200 (GATK).")] int maxDepth = 200)
    {
        var priors = OncologyAnalyzer.LearnReadOrientationModel(
            ToReadOrientationSites(sites), convergenceThreshold, maxIterations, maxDepth);

        var items = new Dictionary<string, ReadOrientationPriorItem>(priors.Count, StringComparer.Ordinal);
        foreach ((string context, OncologyAnalyzer.ReadOrientationPrior prior) in priors)
        {
            items[context] = new ReadOrientationPriorItem(
                prior.ReferenceContext, prior.Probabilities, prior.NumExamples, prior.NumAltExamples);
        }

        return new LearnReadOrientationModelResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateReadOrientationArtifactProbability(ReadOrientationPrior, ReadOrientationSite)</c>:
    /// GATK's posterior that the alternate allele is an orientation artifact, conditional on the site not being
    /// homozygous reference (GATK <c>ReadOrientationFilter</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="prior">The learned prior of the site's reference context.</param>
    /// <param name="site">The candidate site's read-orientation counts.</param>
    /// <returns>The artifact posterior.</returns>
    [McpServerTool(Name = "read_orientation_artifact_probability", Title = "Oncology — Read-Orientation Artifact Probability", ReadOnly = true, OpenWorld = false)]
    [Description("Posterior probability that a candidate alternate allele is a read-orientation (F1R2 / F2R1) artifact, given the learned prior of its reference context and conditional on the site not being homozygous reference; a context that is not modelled carries no evidence and scores 0 (GATK ReadOrientationFilter)." + ResearchGrade)]
    public static ReadOrientationArtifactProbabilityResult ReadOrientationArtifactProbability(
        [Description("The learned prior of the site's reference context, from learn_read_orientation_model; its context must be the site's context.")] ReadOrientationPriorItem prior,
        [Description("The candidate site's read-orientation counts.")] ReadOrientationSiteItem site)
    {
        ArgumentNullException.ThrowIfNull(prior);
        ArgumentNullException.ThrowIfNull(site);
        RequireNotNull(prior.Probabilities, nameof(prior));

        return new ReadOrientationArtifactProbabilityResult(NullIfNotFinite(
            OncologyAnalyzer.CalculateReadOrientationArtifactProbability(
                new OncologyAnalyzer.ReadOrientationPrior(
                    prior.ReferenceContext, prior.Probabilities, prior.NumExamples, prior.NumAltExamples),
                ToReadOrientationSite(site, nameof(site)))));
    }

    #endregion

    #region Cancer-variant annotation (ONCO-ANNOT-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyVariantTier(CancerVariantAnnotationInput)</c>: the
    /// AMP/ASCO/CAP four-tier system (Li et al. 2017, Journal of Molecular Diagnostics 19(1):4-23).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant with its evidence.</param>
    /// <returns>The tier name.</returns>
    [McpServerTool(Name = "classify_variant_tier", Title = "Oncology — Classify Variant Tier", ReadOnly = true, OpenWorld = false)]
    [Description("Assign the AMP/ASCO/CAP tier of a somatic cancer variant: evidence level A or B is Tier I (strong clinical significance), C or D is Tier II (potential significance), a common population variant is Tier IV and the rest is Tier III (Li et al. 2017, Journal of Molecular Diagnostics 19(1):4-23)." + ResearchGrade)]
    public static ClassifyVariantTierResult ClassifyVariantTier(
        [Description("The variant with its gene, protein change, clinical evidence level, population MAF and cancer / benign evidence flags.")] CancerVariantAnnotationInputItem variant)
        => new(OncologyAnalyzer
            .ClassifyVariantTier(ToCancerVariantAnnotationInput(variant, nameof(variant)))
            .ToString());

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AnnotateCancerVariants(IEnumerable&lt;CancerVariantAnnotationInput&gt;)</c>: the same
    /// tier assignment over a batch (Li et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The variants with their evidence.</param>
    /// <returns>One annotation per input variant, in input order.</returns>
    [McpServerTool(Name = "annotate_cancer_variants", Title = "Oncology — Annotate Cancer Variants", ReadOnly = true, OpenWorld = false)]
    [Description("Assign the AMP/ASCO/CAP tier of every variant of a batch, one annotation per input variant in input order (Li et al. 2017, Journal of Molecular Diagnostics 19(1):4-23)." + ResearchGrade)]
    public static AnnotateCancerVariantsResult AnnotateCancerVariants(
        [Description("The variants with their gene, protein change, clinical evidence level, population MAF and cancer / benign evidence flags.")] CancerVariantAnnotationInputItem[] variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var library = new OncologyAnalyzer.CancerVariantAnnotationInput[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToCancerVariantAnnotationInput(variants[i], nameof(variants));
        }

        var annotations = OncologyAnalyzer.AnnotateCancerVariants(library);

        var items = new CancerVariantAnnotationItem[annotations.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var annotation = annotations[i];
            items[i] = new CancerVariantAnnotationItem(
                new CancerVariantAnnotationInputItem(
                    annotation.Variant.Gene,
                    annotation.Variant.ProteinChange,
                    annotation.Variant.EvidenceLevel.ToString(),
                    annotation.Variant.PopulationMaf,
                    annotation.Variant.HasCancerAssociation,
                    annotation.Variant.HasBenignEvidence),
                annotation.Tier.ToString());
        }

        return new AnnotateCancerVariantsResult(items);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.GetCOSMICAnnotation(CancerVariantAnnotationInput, IReadOnlyDictionary&lt;(string, string), string&gt;)</c>:
    /// a lookup of the caller's COSMIC catalogue by gene and protein change (COSMIC, Tate et al. 2019,
    /// Nucleic Acids Research 47(D1):D941-D947).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant to look up.</param>
    /// <param name="cosmicCatalog">The caller's catalogue, keyed "Gene|ProteinChange".</param>
    /// <returns>The COSMIC identifier, or null when the variant is not catalogued.</returns>
    [McpServerTool(Name = "get_cosmic_annotation", Title = "Oncology — Get COSMIC Annotation", ReadOnly = true, OpenWorld = false)]
    [Description("Look a variant up in a caller-supplied COSMIC catalogue by gene and protein change; a variant that is not catalogued has no identifier (COSMIC, Tate et al. 2019, Nucleic Acids Research 47(D1):D941-D947)." + ResearchGrade)]
    public static GetCosmicAnnotationResult GetCosmicAnnotation(
        [Description("The variant to look up; only its gene and protein change are used.")] CancerVariantAnnotationInputItem variant,
        [Description("The caller's COSMIC catalogue: each key is the gene and the protein change joined by a vertical bar, e.g. \"BRAF|p.V600E\", and each value the COSMIC identifier.")] Dictionary<string, string> cosmicCatalog)
    {
        ArgumentNullException.ThrowIfNull(cosmicCatalog);

        var catalog = new Dictionary<(string Gene, string ProteinChange), string>(cosmicCatalog.Count);
        foreach ((string key, string value) in cosmicCatalog)
        {
            int separator = key.IndexOf('|', StringComparison.Ordinal);
            if (separator <= 0 || separator == key.Length - 1)
            {
                throw new ArgumentException(
                    $"COSMIC catalogue key '{key}' is not a gene and a protein change joined by a vertical bar, e.g. \"BRAF|p.V600E\".",
                    nameof(cosmicCatalog));
            }

            catalog[(key[..separator], key[(separator + 1)..])] = value;
        }

        return new GetCosmicAnnotationResult(OncologyAnalyzer.GetCOSMICAnnotation(
            ToCancerVariantAnnotationInput(variant, nameof(variant)), catalog));
    }

    #endregion

    #region Argument shaping

    private static OncologyAnalyzer.GeneMutation[] ToGeneMutations(GeneMutationItem[] mutations)
    {
        ArgumentNullException.ThrowIfNull(mutations);

        var library = new OncologyAnalyzer.GeneMutation[mutations.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToGeneMutation(mutations[i], nameof(mutations));
        }

        return library;
    }

    private static OncologyAnalyzer.GeneMutation ToGeneMutation(GeneMutationItem mutation, string parameterName)
    {
        RequireNotNull(mutation, parameterName);
        RequireSymbol(mutation.Gene, parameterName);
        RequireProteinPosition(mutation.ProteinPosition, parameterName);

        return new OncologyAnalyzer.GeneMutation(
            mutation.Gene,
            mutation.ProteinPosition,
            ParseEnum<OncologyAnalyzer.MutationConsequence>(mutation.Consequence, parameterName));
    }

    private static HashSet<(string Gene, int ProteinPosition)> ToHotspotSet(HotspotItem[] hotspots)
    {
        ArgumentNullException.ThrowIfNull(hotspots);

        var set = new HashSet<(string Gene, int ProteinPosition)>(hotspots.Length);
        foreach (HotspotItem hotspot in hotspots)
        {
            RequireNotNull(hotspot, nameof(hotspots));
            RequireSymbol(hotspot.Gene, nameof(hotspots));
            RequireProteinPosition(hotspot.ProteinPosition, nameof(hotspots));
            set.Add((hotspot.Gene, hotspot.ProteinPosition));
        }

        return set;
    }

    private static void RequireProteinPosition(int position, string parameterName)
    {
        if (position <= 0)
        {
            throw new ArgumentException(
                $"A protein position is 1-based and therefore positive (got {position}).", parameterName);
        }
    }

    private static OncologyAnalyzer.DriverGeneRuleOptions ToDriverGeneRuleOptions(
        int minOncogeneRecurrentMutations,
        int minTumorSuppressorInactivatingMutations,
        int recurrentPositionMinCount)
        => new()
        {
            MinOncogeneRecurrentMutations = minOncogeneRecurrentMutations,
            MinTumorSuppressorInactivatingMutations = minTumorSuppressorInactivatingMutations,
            RecurrentPositionMinCount = recurrentPositionMinCount,
        };

    private static OncologyAnalyzer.ArtifactObservation[] ToArtifactObservations(ArtifactObservationItem[] variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var library = new OncologyAnalyzer.ArtifactObservation[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToArtifactObservation(variants[i], nameof(variants));
        }

        return library;
    }

    private static OncologyAnalyzer.ArtifactObservation ToArtifactObservation(
        ArtifactObservationItem observation, string parameterName)
    {
        RequireNotNull(observation, parameterName);

        return new OncologyAnalyzer.ArtifactObservation(
            ParseDnaBase(observation.ReferenceAllele, parameterName),
            ParseDnaBase(observation.AlternateAllele, parameterName),
            observation.RefForward,
            observation.RefReverse,
            observation.AltForward,
            observation.AltReverse,
            observation.AltReadsR1,
            observation.AltReadsR2);
    }

    private static OncologyAnalyzer.ReadOrientationSite[] ToReadOrientationSites(ReadOrientationSiteItem[] sites)
    {
        ArgumentNullException.ThrowIfNull(sites);

        var library = new OncologyAnalyzer.ReadOrientationSite[sites.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToReadOrientationSite(sites[i], nameof(sites));
        }

        return library;
    }

    // The reference context is NOT validated here: the library reports a context it cannot model (one with a
    // base other than A/C/G/T) as "no orientation evidence", and validates length, counts and the alternate
    // allele itself (GATK).
    private static OncologyAnalyzer.ReadOrientationSite ToReadOrientationSite(
        ReadOrientationSiteItem site, string parameterName)
    {
        RequireNotNull(site, parameterName);
        RequireNotNull(site.ReferenceContext, parameterName);

        if (site.AlternateAllele is not { Length: 1 })
        {
            throw new ArgumentException(
                $"The alternate allele is a single nucleotide (got '{site.AlternateAllele}').", parameterName);
        }

        return new OncologyAnalyzer.ReadOrientationSite(
            site.ReferenceContext,
            site.AlternateAllele[0],
            site.RefF1R2,
            site.RefF2R1,
            site.AltF1R2,
            site.AltF2R1,
            site.OtherCount);
    }

    private static OncologyAnalyzer.CancerVariantAnnotationInput ToCancerVariantAnnotationInput(
        CancerVariantAnnotationInputItem variant, string parameterName)
    {
        RequireNotNull(variant, parameterName);
        RequireSymbol(variant.Gene, parameterName);
        RequireSymbol(variant.ProteinChange, parameterName);

        if (!double.IsFinite(variant.PopulationMaf) || variant.PopulationMaf is < 0.0 or > 1.0)
        {
            throw new ArgumentException(
                $"A population minor allele frequency is a fraction in [0, 1] (got {variant.PopulationMaf}).",
                parameterName);
        }

        return new OncologyAnalyzer.CancerVariantAnnotationInput(
            variant.Gene,
            variant.ProteinChange,
            ParseEnum<OncologyAnalyzer.ClinicalEvidenceLevel>(variant.EvidenceLevel, parameterName),
            variant.PopulationMaf,
            variant.HasCancerAssociation)
        {
            HasBenignEvidence = variant.HasBenignEvidence,
        };
    }

    #endregion
}
