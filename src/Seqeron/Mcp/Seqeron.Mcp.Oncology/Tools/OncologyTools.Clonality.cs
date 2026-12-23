using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Clonality, cancer cell fraction, clonal phylogeny and intratumour heterogeneity. Bindings over the
/// clonality members of <c>OncologyAnalyzer.Clonality.cs</c> and over
/// <c>OncologyAnalyzer.PhylogenyHeterogeneity.cs</c> (units ONCO-CLONAL-001, ONCO-PHYLO-001 and
/// ONCO-HETERO-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Clonality and CCF (ONCO-CLONAL-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ClassifyClonality(IEnumerable&lt;ClonalityVariant&gt;, double)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs</c>): the
    /// cancer cell fraction of every variant and the posterior probability that it is clonal
    /// (Landau et al. 2013, Cell 152(4):714-726; Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The variants with their read counts and local copy-number context.</param>
    /// <param name="purity">Tumour purity of the sample.</param>
    /// <returns>One call per variant plus the clonal / subclonal counts.</returns>
    [McpServerTool(Name = "classify_clonality", Title = "Oncology — Classify Clonality", ReadOnly = true, OpenWorld = false)]
    [Description("Classify somatic variants as Clonal or Subclonal: estimates each variant's cancer cell fraction from its read counts, the tumour purity and the local copy number, and calls it clonal when the posterior probability that the CCF reaches 0.95 is above 0.5 (Landau et al. 2013, Cell 152(4):714-726; Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static ClassifyClonalityResult ClassifyClonality(
        [Description("The variants, each with mutant reads, total reads, local copy number and mutation multiplicity.")] ClonalityVariantItem[] variants,
        [Description("Tumour purity of the sample, in (0, 1].")] double purity)
    {
        var result = OncologyAnalyzer.ClassifyClonality(
            ToClonalityVariants(variants, nameof(variants)), purity);

        var calls = new ClonalityCallItem[result.Calls.Count];
        for (int i = 0; i < calls.Length; i++)
        {
            var call = result.Calls[i];
            calls[i] = new ClonalityCallItem(
                new ClonalityVariantItem(
                    call.Variant.AltReads,
                    call.Variant.TotalReads,
                    call.Variant.LocalCopyNumber,
                    call.Variant.Multiplicity),
                call.Ccf,
                call.ProbabilityClonal,
                call.Status.ToString());
        }

        return new ClassifyClonalityResult(
            calls, result.ClonalCount, result.SubclonalCount, result.ClonalFraction);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IdentifyClonalMutations(IEnumerable&lt;double&gt;)</c>: the indices of
    /// the cancer cell fractions strictly above the clonal threshold 0.95
    /// (Landau et al. 2013, Cell 152(4):714-726).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="ccfValues">Cancer cell fractions, one per mutation.</param>
    /// <returns>The indices of the clonal mutations.</returns>
    [McpServerTool(Name = "identify_clonal_mutations", Title = "Oncology — Identify Clonal Mutations", ReadOnly = true, OpenWorld = false)]
    [Description("Indices of the mutations whose cancer cell fraction is STRICTLY above the clonal threshold 0.95, so a CCF of exactly 0.95 is subclonal (Landau et al. 2013, Cell 152(4):714-726)." + ResearchGrade)]
    public static IdentifyClonalMutationsResult IdentifyClonalMutations(
        [Description("Cancer cell fractions, one per mutation; each must be a finite, non-negative value.")] double[] ccfValues)
        => new(OncologyAnalyzer.IdentifyClonalMutations(
            RequireFiniteNonNegativeValues(ccfValues, nameof(ccfValues))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimateCcf(double, double, int, int)</c>: the cancer cell fraction
    /// CCF = VAF * (purity * CN_t + 2 * (1 - purity)) / (purity * multiplicity), capped at 1
    /// (Landau et al. 2013; Carter et al. 2012, Nature Biotechnology 30(5):413-421, ABSOLUTE).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="vaf">Variant allele fraction of the mutation.</param>
    /// <param name="purity">Tumour purity of the sample.</param>
    /// <param name="tumorCopyNumber">Total tumour copy number at the locus.</param>
    /// <param name="multiplicity">Copies of the chromosome that carry the mutation.</param>
    /// <returns>The capped and the raw cancer cell fraction.</returns>
    [McpServerTool(Name = "estimate_ccf", Title = "Oncology — Estimate Cancer Cell Fraction", ReadOnly = true, OpenWorld = false)]
    [Description("Cancer cell fraction of one mutation: VAF x (purity x tumour copy number + 2 x (1 - purity)) / (purity x multiplicity), reported both capped at 1 and raw, since sampling noise can push the raw estimate above 1 (Landau et al. 2013, Cell 152(4):714-726; Carter et al. 2012, Nature Biotechnology 30(5):413-421)." + ResearchGrade)]
    public static EstimateCcfResult EstimateCcf(
        [Description("Variant allele fraction of the mutation, in [0, 1].")] double vaf,
        [Description("Tumour purity of the sample, in (0, 1].")] double purity,
        [Description("Total tumour copy number at the locus (>= 1).")] int tumorCopyNumber,
        [Description("Copies of the chromosome carrying the mutation (1 to tumorCopyNumber).")] int multiplicity)
    {
        var estimate = OncologyAnalyzer.EstimateCcf(vaf, purity, tumorCopyNumber, multiplicity);
        return new EstimateCcfResult(estimate.Ccf, estimate.RawCcf);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClusterCcfValues(IReadOnlyList&lt;double&gt;, int)</c> or, when a range
    /// is given, to <c>ClusterCcfValues(IReadOnlyList&lt;double&gt;, int, int)</c>, which picks the cluster count
    /// by the elbow of the within-cluster sum of squares (Roth et al. 2014, Nature Methods 11(4):396-398,
    /// PyClone; Hartigan &amp; Wong 1979, Applied Statistics 28(1):100-108).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="ccfValues">Cancer cell fractions to cluster.</param>
    /// <param name="clusterCount">Exact number of clusters, or null when a range is given.</param>
    /// <param name="minClusters">Smallest cluster count of the search range.</param>
    /// <param name="maxClusters">Largest cluster count of the search range.</param>
    /// <returns>The centroids, the assignment of every value and the clonal cluster index.</returns>
    [McpServerTool(Name = "cluster_ccf_values", Title = "Oncology — Cluster CCF Values", ReadOnly = true, OpenWorld = false)]
    [Description("One-dimensional k-means clustering of cancer cell fractions into mutation clusters, with either an exact cluster count or a search range whose best count is chosen by the elbow of the within-cluster sum of squares; the cluster with the highest centroid is reported as the clonal one (Roth et al. 2014, Nature Methods 11(4):396-398; Hartigan and Wong 1979, Applied Statistics 28(1):100-108)." + ResearchGrade)]
    public static CcfClusteringItem ClusterCcfValues(
        [Description("Cancer cell fractions to cluster; each must be a finite, non-negative value.")] double[] ccfValues,
        [Description("Exact number of clusters (>= 1, <= the number of values). Give this OR the min/max range, not both.")] int? clusterCount = null,
        [Description("Smallest cluster count of the search range (>= 1). Give minClusters AND maxClusters, or clusterCount.")] int? minClusters = null,
        [Description("Largest cluster count of the search range (>= minClusters, <= the number of values).")] int? maxClusters = null)
    {
        RequireFiniteNonNegativeValues(ccfValues, nameof(ccfValues));

        bool hasRange = minClusters is not null || maxClusters is not null;
        if (clusterCount is not null && hasRange)
        {
            throw new ArgumentException(
                "Give either an exact clusterCount or a minClusters / maxClusters range, not both.",
                nameof(clusterCount));
        }

        OncologyAnalyzer.CcfClustering clustering;
        if (clusterCount is int exact)
        {
            clustering = OncologyAnalyzer.ClusterCcfValues(ccfValues, exact);
        }
        else if (minClusters is int min && maxClusters is int max)
        {
            clustering = OncologyAnalyzer.ClusterCcfValues(ccfValues, min, max);
        }
        else
        {
            throw new ArgumentException(
                "A cluster count is required: give clusterCount, or both minClusters and maxClusters.",
                hasRange ? nameof(minClusters) : nameof(clusterCount));
        }

        return new CcfClusteringItem(
            [.. clustering.Centroids], [.. clustering.Assignments], clustering.ClonalClusterIndex);
    }

    #endregion

    #region Phylogeny (ONCO-PHYLO-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ReconstructPhylogeny(IReadOnlyList&lt;CcfCluster&gt;, double)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs</c>):
    /// the clonal tree admitted by the LICHeE sum rule (Popic et al. 2015, Genome Biology 16:91).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="clusters">The mutation clusters with their per-sample cancer cell fractions.</param>
    /// <param name="tolerance">LICHeE error margin on the sum rule.</param>
    /// <returns>The reconstructed clonal phylogeny.</returns>
    [McpServerTool(Name = "reconstruct_phylogeny", Title = "Oncology — Reconstruct Clonal Phylogeny", ReadOnly = true, OpenWorld = false)]
    [Description("Clonal phylogeny of a set of mutation clusters: builds the LICHeE constraint network in which a parent's cancer cell fraction must cover the sum of its children's in every sample, and returns a spanning tree rooted at the germline node (Popic et al. 2015, Genome Biology 16:91)." + ResearchGrade)]
    public static ClonalPhylogenyItem ReconstructPhylogeny(
        [Description("The mutation clusters: a distinct id and one cancer cell fraction per sample, the same number of samples for every cluster.")] CcfClusterItem[] clusters,
        [Description("LICHeE error margin on the sum rule (>= 0); library default 0.1.")] double tolerance = OncologyAnalyzer.DefaultPhylogenyTolerance)
        => ToClonalPhylogenyItem(OncologyAnalyzer.ReconstructPhylogeny(
            ToCcfClusters(clusters, nameof(clusters)), tolerance));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CcfClusterSummary.FromMembers(int, IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;)</c>:
    /// the LICHeE per-sample centroid and population standard deviation of a mutation cluster
    /// (Popic et al. 2015, LICHeE <c>recomputeCentroidAndStdDev</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="memberCcfs">One CCF vector per member mutation.</param>
    /// <param name="id">Cluster identifier to label the summary with.</param>
    /// <returns>The centroid, the standard deviation and the member count.</returns>
    [McpServerTool(Name = "summarize_ccf_cluster", Title = "Oncology — Summarize CCF Cluster", ReadOnly = true, OpenWorld = false)]
    [Description("LICHeE summary of one mutation cluster: the per-sample mean of the member cancer cell fractions and the per-sample POPULATION standard deviation (divisor n, not n-1), as LICHeE's recomputeCentroidAndStdDev computes them (Popic et al. 2015, Genome Biology 16:91)." + ResearchGrade)]
    public static SummarizeCcfClusterResult SummarizeCcfCluster(
        [Description("One cancer-cell-fraction vector per member mutation; at least one member, and every member carries one value per sample.")] double[][] memberCcfs,
        [Description("Cluster identifier to label the summary with; default 0.")] int id = 0)
    {
        RequireNotNull(memberCcfs, nameof(memberCcfs));

        var members = new double[memberCcfs.Length][];
        for (int i = 0; i < members.Length; i++)
        {
            members[i] = RequireFiniteValues(memberCcfs[i], nameof(memberCcfs));
        }

        var summary = OncologyAnalyzer.CcfClusterSummary.FromMembers(id, members);

        return new SummarizeCcfClusterResult(
            summary.Id, summary.CcfPerSample, summary.StdDevPerSample, summary.MemberCount);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ReconstructPhylogenyFromClusterSummaries(IReadOnlyList&lt;CcfClusterSummary&gt;, double, bool)</c>:
    /// the full LICHeE pipeline, which builds the constraint network from the cluster centroids and their
    /// standard deviations, searches the valid spanning trees and returns the best one
    /// (Popic et al. 2015, Genome Biology 16:91).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="clusters">The cluster summaries.</param>
    /// <param name="tolerance">LICHeE error margin on the sum rule.</param>
    /// <param name="removeNonRobustClusters">Whether clusters without robust support are dropped first.</param>
    /// <returns>The best clonal phylogeny with its error score and search statistics.</returns>
    [McpServerTool(Name = "reconstruct_phylogeny_from_cluster_summaries", Title = "Oncology — Reconstruct Phylogeny from Cluster Summaries", ReadOnly = true, OpenWorld = false)]
    [Description("Full LICHeE reconstruction from cluster summaries: builds the constraint network from the per-sample centroids widened by 1.96 standard errors, enumerates the valid spanning trees, and returns the tree with the lowest error score together with the number of valid trees and whether the search fell back to the complete network (Popic et al. 2015, Genome Biology 16:91)." + ResearchGrade)]
    public static ClonalPhylogenyItem ReconstructPhylogenyFromClusterSummaries(
        [Description("The cluster summaries: a distinct id, one centroid and one standard deviation per sample, and the member count.")] CcfClusterSummaryItem[] clusters,
        [Description("LICHeE error margin on the sum rule (>= 0); library default 0.1.")] double tolerance = OncologyAnalyzer.DefaultPhylogenyTolerance,
        [Description("true drops the clusters without robust support before the search (LICHeE default); library default true.")] bool removeNonRobustClusters = true)
    {
        RequireNotNull(clusters, nameof(clusters));

        var library = new OncologyAnalyzer.CcfClusterSummary[clusters.Length];
        for (int i = 0; i < library.Length; i++)
        {
            CcfClusterSummaryItem cluster = clusters[i];
            RequireNotNull(cluster, nameof(clusters));
            RequireFiniteValues(cluster.CcfPerSample, nameof(clusters));
            RequireFiniteNonNegativeValues(cluster.StdDevPerSample, nameof(clusters));

            if (cluster.MemberCount < 1)
            {
                throw new ArgumentException(
                    $"A cluster must hold at least one member mutation (cluster {cluster.Id} holds {cluster.MemberCount}).",
                    nameof(clusters));
            }

            if (cluster.StdDevPerSample.Length != cluster.CcfPerSample.Length)
            {
                throw new ArgumentException(
                    $"Cluster {cluster.Id} carries {cluster.CcfPerSample.Length} centroids but {cluster.StdDevPerSample.Length} standard deviations.",
                    nameof(clusters));
            }

            library[i] = new OncologyAnalyzer.CcfClusterSummary(
                cluster.Id, cluster.CcfPerSample, cluster.StdDevPerSample, cluster.MemberCount)
            {
                RobustMemberCount = cluster.RobustMemberCount,
            };
        }

        return ToClonalPhylogenyItem(OncologyAnalyzer.ReconstructPhylogenyFromClusterSummaries(
            library, tolerance, removeNonRobustClusters));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IdentifyTrunkMutations(ClonalPhylogeny)</c>: the clusters present in
    /// every tumour cell, i.e. the trunk of the tree
    /// (Werner et al. 2017, Nature Communications 8:14973; Popic et al. 2015).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="phylogeny">The clonal phylogeny to read.</param>
    /// <returns>The ids of the trunk clusters.</returns>
    [McpServerTool(Name = "identify_trunk_mutations", Title = "Oncology — Identify Trunk Mutations", ReadOnly = true, OpenWorld = false)]
    [Description("Trunk clusters of a clonal phylogeny: the clusters every tumour cell carries, i.e. the unbranched path of clonal clusters descending from the germline root (Werner et al. 2017, Nature Communications 8:14973; Popic et al. 2015, Genome Biology 16:91)." + ResearchGrade)]
    public static ClonalClusterIdsResult IdentifyTrunkMutations(
        [Description("A clonal phylogeny, e.g. the result of reconstruct_phylogeny.")] ClonalPhylogenyItem phylogeny)
        => new(OncologyAnalyzer.IdentifyTrunkMutations(
            ToClonalPhylogeny(phylogeny, nameof(phylogeny))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IdentifyBranchMutations(ClonalPhylogeny)</c>: the clusters that only
    /// part of the tumour cells carry, i.e. the branches of the tree
    /// (Werner et al. 2017, Nature Communications 8:14973; Popic et al. 2015).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="phylogeny">The clonal phylogeny to read.</param>
    /// <returns>The ids of the branch clusters.</returns>
    [McpServerTool(Name = "identify_branch_mutations", Title = "Oncology — Identify Branch Mutations", ReadOnly = true, OpenWorld = false)]
    [Description("Branch clusters of a clonal phylogeny: every cluster that is not on the trunk, i.e. the subclonal clusters only part of the tumour cells carry (Werner et al. 2017, Nature Communications 8:14973; Popic et al. 2015, Genome Biology 16:91)." + ResearchGrade)]
    public static ClonalClusterIdsResult IdentifyBranchMutations(
        [Description("A clonal phylogeny, e.g. the result of reconstruct_phylogeny.")] ClonalPhylogenyItem phylogeny)
        => new(OncologyAnalyzer.IdentifyBranchMutations(
            ToClonalPhylogeny(phylogeny, nameof(phylogeny))));

    #endregion

    #region Heterogeneity (ONCO-HETERO-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateITH(IReadOnlyList&lt;double&gt;, double, int)</c>: the maftools MATH score
    /// of the variant allele fractions that survive the cut-off, or null when too few survive
    /// (Mroz &amp; Rocco 2013, Oral Oncology 49(3):211-215; maftools <c>math.score</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variantAlleleFractions">Variant allele fractions of the sample.</param>
    /// <param name="vafCutOff">Allele-fraction cut-off below which a variant is dropped.</param>
    /// <param name="minMutations">Retained mutations needed for a defined score.</param>
    /// <returns>The MATH score, or null when fewer than minMutations survive.</returns>
    [McpServerTool(Name = "calculate_ith", Title = "Oncology — Calculate ITH (MATH, filtered)", ReadOnly = true, OpenWorld = false)]
    [Description("Intratumour heterogeneity as the maftools MATH score: drops the variant allele fractions at or below the cut-off (default 0.075), then reports 100 x 1.4826 x MAD / median of the rest, or null when fewer than minMutations (default 5) survive, which is maftools' NA (Mroz and Rocco 2013, Oral Oncology 49(3):211-215)." + ResearchGrade)]
    public static CalculateIthResult CalculateIth(
        [Description("Variant allele fractions of the sample, each in [0, 1].")] double[] variantAlleleFractions,
        [Description("Allele-fraction cut-off, in [0, 1]; maftools uses 0.075.")] double vafCutOff,
        [Description("Retained mutations needed for a defined score (>= 1); library default 5.")] int minMutations = OncologyAnalyzer.MaftoolsMathMinMutations)
    {
        RequireFractions(variantAlleleFractions, nameof(variantAlleleFractions));
        RequireFraction(vafCutOff, nameof(vafCutOff));

        if (minMutations < 1)
        {
            throw new ArgumentException(
                $"At least one retained mutation is required (got {minMutations}).", nameof(minMutations));
        }

        return new CalculateIthResult(
            OncologyAnalyzer.CalculateITH(variantAlleleFractions, vafCutOff, minMutations));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateITH(IReadOnlyList&lt;double&gt;)</c>: the unfiltered MATH score
    /// 100 * 1.4826 * MAD / median (Mroz &amp; Rocco 2013, Oral Oncology 49(3):211-215; Mroz et al. 2015,
    /// Annals of Oncology 26(6):1183-1189).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="ccfDistribution">The distribution to score: variant allele fractions or CCFs.</param>
    /// <returns>The MATH score.</returns>
    [McpServerTool(Name = "calculate_ith_maftools", Title = "Oncology — Calculate ITH (MATH)", ReadOnly = true, OpenWorld = false)]
    [Description("Intratumour heterogeneity as the unfiltered MATH score of a distribution: 100 x 1.4826 x the median absolute deviation divided by the median, so a distribution with a zero MAD scores 0 (Mroz and Rocco 2013, Oral Oncology 49(3):211-215; Mroz et al. 2015, Annals of Oncology 26(6):1183-1189)." + ResearchGrade)]
    public static CalculateIthMaftoolsResult CalculateIthMaftools(
        [Description("The distribution to score (variant allele fractions or cancer cell fractions), each in [0, 1]; at least one value, the score is undefined without one.")] double[] ccfDistribution)
    {
        RequireFractions(ccfDistribution, nameof(ccfDistribution));

        if (ccfDistribution.Length == 0)
        {
            throw new ArgumentException(
                "At least one value is required; the MATH score is undefined for an empty distribution.",
                nameof(ccfDistribution));
        }

        return new CalculateIthMaftoolsResult(OncologyAnalyzer.CalculateITH(ccfDistribution));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateCloneShannonDiversity(IReadOnlyList&lt;double&gt;)</c>: the
    /// Shannon entropy of the normalised clone fractions
    /// (Martinez et al. 2017, Annals of Oncology 28(2):288-294; Shannon 1948).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="cloneFractions">Clone fractions, normalised internally.</param>
    /// <returns>The Shannon diversity in nats.</returns>
    [McpServerTool(Name = "clone_shannon_diversity", Title = "Oncology — Clone Shannon Diversity", ReadOnly = true, OpenWorld = false)]
    [Description("Shannon diversity of a tumour's clone fractions in nats: the fractions are normalised to sum to 1 first, so unnormalised input is accepted; four equal clones give ln 4 and a single clone gives 0 (Martinez et al. 2017, Annals of Oncology 28(2):288-294)." + ResearchGrade)]
    public static CloneShannonDiversityResult CloneShannonDiversity(
        [Description("Clone fractions, each in [0, 1]; they need not sum to 1, but at least one must be positive.")] double[] cloneFractions)
    {
        RequireFractions(cloneFractions, nameof(cloneFractions));

        double total = 0.0;
        foreach (double fraction in cloneFractions)
        {
            total += fraction;
        }

        if (total <= 0.0)
        {
            throw new ArgumentException(
                "At least one clone fraction must be positive; an all-zero profile has no diversity.",
                nameof(cloneFractions));
        }

        return new CloneShannonDiversityResult(
            OncologyAnalyzer.CalculateCloneShannonDiversity(cloneFractions));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.InferSubclones(CcfClustering)</c>: the clone richness, i.e. the number
    /// of clusters that hold at least one mutation
    /// (Martinez et al. 2017, Annals of Oncology 28(2):288-294).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="ccfClusters">A CCF clustering.</param>
    /// <returns>The number of occupied clusters.</returns>
    [McpServerTool(Name = "infer_subclones", Title = "Oncology — Infer Subclones", ReadOnly = true, OpenWorld = false)]
    [Description("Clone richness of a CCF clustering: the number of clusters that hold at least one mutation, so a cluster whose centroid no mutation was assigned to does not count (Martinez et al. 2017, Annals of Oncology 28(2):288-294)." + ResearchGrade)]
    public static InferSubclonesResult InferSubclones(
        [Description("A CCF clustering, e.g. the result of cluster_ccf_values.")] CcfClusteringItem ccfClusters)
        => new(OncologyAnalyzer.InferSubclones(ToCcfClustering(ccfClusters, nameof(ccfClusters))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AnalyzeHeterogeneity(IReadOnlyList&lt;double&gt;, IReadOnlyList&lt;double&gt;, int)</c>:
    /// the MATH score, the Shannon diversity, the clone richness and the subclonal fraction of one sample
    /// (Mroz &amp; Rocco 2013; Martinez et al. 2017; Landau et al. 2013).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variantAlleleFractions">Variant allele fractions of the sample.</param>
    /// <param name="ccfValues">Cancer cell fractions of the sample.</param>
    /// <param name="clusterCount">Number of CCF clusters to fit.</param>
    /// <returns>The four heterogeneity statistics.</returns>
    [McpServerTool(Name = "analyze_heterogeneity", Title = "Oncology — Analyze Heterogeneity", ReadOnly = true, OpenWorld = false)]
    [Description("Intratumour-heterogeneity profile of one sample: the MATH score of the variant allele fractions, the Shannon diversity and richness of the CCF clusters, and the share of cancer cell fractions at or below the clonal threshold 0.95 (Mroz and Rocco 2013, Oral Oncology 49(3):211-215; Martinez et al. 2017, Annals of Oncology 28(2):288-294; Landau et al. 2013, Cell 152(4):714-726)." + ResearchGrade)]
    public static AnalyzeHeterogeneityResult AnalyzeHeterogeneity(
        [Description("Variant allele fractions of the sample, each in [0, 1].")] double[] variantAlleleFractions,
        [Description("Cancer cell fractions of the sample, each a finite non-negative value.")] double[] ccfValues,
        [Description("Number of CCF clusters to fit (>= 1, <= the number of CCF values).")] int clusterCount)
    {
        RequireFractions(variantAlleleFractions, nameof(variantAlleleFractions));
        RequireFiniteNonNegativeValues(ccfValues, nameof(ccfValues));

        var result = OncologyAnalyzer.AnalyzeHeterogeneity(
            variantAlleleFractions, ccfValues, clusterCount);

        return new AnalyzeHeterogeneityResult(
            result.MathScore, result.ShannonDiversity, result.SubcloneCount, result.SubclonalFraction);
    }

    #endregion

    // Argument shaping shared by the clonality, phylogeny and heterogeneity tools.

    private static OncologyAnalyzer.ClonalityVariant[] ToClonalityVariants(
        ClonalityVariantItem[] variants, string parameterName)
    {
        RequireNotNull(variants, parameterName);

        var library = new OncologyAnalyzer.ClonalityVariant[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            ClonalityVariantItem variant = variants[i];
            RequireNotNull(variant, parameterName);
            RequireNonNegative(variant.AltReads, parameterName);

            if (variant.TotalReads < 1)
            {
                throw new ArgumentException(
                    $"A variant must be covered by at least one read (got {variant.TotalReads}).",
                    parameterName);
            }

            if (variant.AltReads > variant.TotalReads)
            {
                throw new ArgumentException(
                    $"There cannot be more mutant reads ({variant.AltReads}) than covering reads ({variant.TotalReads}).",
                    parameterName);
            }

            if (variant.LocalCopyNumber < 1)
            {
                throw new ArgumentException(
                    $"The local copy number must be at least 1 (got {variant.LocalCopyNumber}).",
                    parameterName);
            }

            if (variant.Multiplicity < 1 || variant.Multiplicity > variant.LocalCopyNumber)
            {
                throw new ArgumentException(
                    $"The multiplicity must lie between 1 and the local copy number {variant.LocalCopyNumber} (got {variant.Multiplicity}).",
                    parameterName);
            }

            library[i] = new OncologyAnalyzer.ClonalityVariant(
                variant.AltReads, variant.TotalReads, variant.LocalCopyNumber, variant.Multiplicity);
        }

        return library;
    }

    private static OncologyAnalyzer.CcfClustering ToCcfClustering(
        CcfClusteringItem clustering, string parameterName)
    {
        RequireNotNull(clustering, parameterName);
        RequireFiniteNonNegativeValues(clustering.Centroids, parameterName);
        RequireNotNull(clustering.Assignments, parameterName);

        if (clustering.Centroids.Length == 0)
        {
            throw new ArgumentException("A clustering must carry at least one centroid.", parameterName);
        }

        if (clustering.Assignments.Length == 0)
        {
            throw new ArgumentException("A clustering must carry at least one assignment.", parameterName);
        }

        foreach (int assignment in clustering.Assignments)
        {
            if (assignment < 0 || assignment >= clustering.Centroids.Length)
            {
                throw new ArgumentException(
                    $"An assignment must index one of the {clustering.Centroids.Length} centroids (got {assignment}).",
                    parameterName);
            }
        }

        if (clustering.ClonalClusterIndex < 0 || clustering.ClonalClusterIndex >= clustering.Centroids.Length)
        {
            throw new ArgumentException(
                $"The clonal cluster index must identify one of the {clustering.Centroids.Length} clusters (got {clustering.ClonalClusterIndex}).",
                parameterName);
        }

        return new OncologyAnalyzer.CcfClustering(
            clustering.Centroids, clustering.Assignments, clustering.ClonalClusterIndex);
    }

    private static OncologyAnalyzer.CcfCluster[] ToCcfClusters(CcfClusterItem[] clusters, string parameterName)
    {
        RequireNotNull(clusters, parameterName);

        var library = new OncologyAnalyzer.CcfCluster[clusters.Length];
        for (int i = 0; i < library.Length; i++)
        {
            CcfClusterItem cluster = clusters[i];
            RequireNotNull(cluster, parameterName);
            RequireFractions(cluster.CcfPerSample, parameterName);
            library[i] = new OncologyAnalyzer.CcfCluster(cluster.Id, cluster.CcfPerSample);
        }

        return library;
    }

    private static OncologyAnalyzer.ClonalPhylogeny ToClonalPhylogeny(
        ClonalPhylogenyItem phylogeny, string parameterName)
    {
        RequireNotNull(phylogeny, parameterName);
        RequireNotNull(phylogeny.Edges, parameterName);

        var clusters = ToCcfClusters(phylogeny.Clusters, parameterName);

        var ids = new HashSet<int> { phylogeny.RootId };
        foreach (var cluster in clusters)
        {
            if (cluster.CcfPerSample.Count != phylogeny.SampleCount)
            {
                throw new ArgumentException(
                    $"Cluster {cluster.Id} carries {cluster.CcfPerSample.Count} cancer cell fractions but the tree declares {phylogeny.SampleCount} samples.",
                    parameterName);
            }

            if (!ids.Add(cluster.Id))
            {
                throw new ArgumentException(
                    $"Cluster id {cluster.Id} appears twice, or repeats the root id.", parameterName);
            }
        }

        var edges = new OncologyAnalyzer.ClonalEdge[phylogeny.Edges.Length];
        for (int i = 0; i < edges.Length; i++)
        {
            ClonalEdgeItem edge = phylogeny.Edges[i];
            RequireNotNull(edge, parameterName);

            if (!ids.Contains(edge.ParentId) || !ids.Contains(edge.ChildId))
            {
                throw new ArgumentException(
                    $"Edge {edge.ParentId} -> {edge.ChildId} names a node that is not in the tree.",
                    parameterName);
            }

            edges[i] = new OncologyAnalyzer.ClonalEdge(edge.ParentId, edge.ChildId);
        }

        return new OncologyAnalyzer.ClonalPhylogeny(
            phylogeny.RootId, clusters, edges, phylogeny.SampleCount)
        {
            Tolerance = phylogeny.Tolerance,
            ErrorScore = phylogeny.ErrorScore,
            ValidTreeCount = phylogeny.ValidTreeCount,
            UsedCompleteNetwork = phylogeny.UsedCompleteNetwork,
            RemovedClusterIds = phylogeny.RemovedClusterIds ?? [],
        };
    }

    private static ClonalPhylogenyItem ToClonalPhylogenyItem(OncologyAnalyzer.ClonalPhylogeny phylogeny)
    {
        var clusters = new CcfClusterItem[phylogeny.Clusters.Count];
        for (int i = 0; i < clusters.Length; i++)
        {
            var cluster = phylogeny.Clusters[i];
            clusters[i] = new CcfClusterItem(cluster.Id, [.. cluster.CcfPerSample]);
        }

        var edges = new ClonalEdgeItem[phylogeny.Edges.Count];
        for (int i = 0; i < edges.Length; i++)
        {
            var edge = phylogeny.Edges[i];
            edges[i] = new ClonalEdgeItem(edge.ParentId, edge.ChildId);
        }

        return new ClonalPhylogenyItem(phylogeny.RootId, clusters, edges, phylogeny.SampleCount)
        {
            Tolerance = phylogeny.Tolerance,
            ErrorScore = phylogeny.ErrorScore,
            ValidTreeCount = phylogeny.ValidTreeCount,
            UsedCompleteNetwork = phylogeny.UsedCompleteNetwork,
            RemovedClusterIds = phylogeny.RemovedClusterIds,
        };
    }

    /// <summary>Validates that every element of a vector argument is a finite fraction in [0, 1].</summary>
    /// <param name="values">The vector supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentNullException">The vector is null.</exception>
    /// <exception cref="ArgumentException">An element is not a finite number in [0, 1].</exception>
    private static void RequireFractions(double[] values, string parameterName)
    {
        RequireNotNull(values, parameterName);

        foreach (double value in values)
        {
            RequireFraction(value, parameterName);
        }
    }
}
