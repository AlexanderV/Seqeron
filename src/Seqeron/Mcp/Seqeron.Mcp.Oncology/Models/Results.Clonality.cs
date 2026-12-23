using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Clonality and CCF (ONCO-CLONAL-001)
// ================================

/// <summary>
/// One variant with the local copy-number context its cancer cell fraction is derived from. Mirrors
/// <c>OncologyAnalyzer.ClonalityVariant</c> (Landau et al. 2013, Cell 152(4):714-726).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="AltReads">Mutant supporting reads (&gt;= 0, &lt;= TotalReads).</param>
/// <param name="TotalReads">Total covering reads (&gt;= 1).</param>
/// <param name="LocalCopyNumber">Total tumour copy number at the locus (&gt;= 1).</param>
/// <param name="Multiplicity">Copies of the chromosome that carry the mutation (1 to LocalCopyNumber).</param>
public record ClonalityVariantItem(
    int AltReads,
    int TotalReads,
    int LocalCopyNumber,
    int Multiplicity);

/// <summary>One clonality call. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Variant">The variant the call was made for.</param>
/// <param name="Ccf">Point estimate of the cancer cell fraction.</param>
/// <param name="ProbabilityClonal">Posterior probability that the CCF is at or above the clonal threshold.</param>
/// <param name="Status">Clonality status name: Clonal or Subclonal.</param>
public record ClonalityCallItem(
    ClonalityVariantItem Variant,
    double Ccf,
    double ProbabilityClonal,
    string Status);

/// <summary>Result of classify_clonality. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">One call per input variant, in input order.</param>
/// <param name="ClonalCount">Variants called Clonal.</param>
/// <param name="SubclonalCount">Variants called Subclonal.</param>
/// <param name="ClonalFraction">Share of the variants called Clonal.</param>
public record ClassifyClonalityResult(
    IReadOnlyList<ClonalityCallItem> Calls,
    int ClonalCount,
    int SubclonalCount,
    double ClonalFraction);

/// <summary>Result of identify_clonal_mutations. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Indices">0-based indices of the clonal mutations, in input order.</param>
public record IdentifyClonalMutationsResult(IReadOnlyList<int> Indices);

/// <summary>Result of estimate_ccf. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Ccf">Cancer cell fraction, capped at 1.</param>
/// <param name="RawCcf">The same estimate before the cap, which can exceed 1.</param>
public record EstimateCcfResult(double Ccf, double RawCcf);

/// <summary>
/// A k-means clustering of cancer cell fractions: result of cluster_ccf_values and input of
/// infer_subclones (Evidence rule 6: JSON in, JSON out). Mirrors
/// <c>OncologyAnalyzer.CcfClustering</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Centroids">Cluster centroids, in cluster-index order.</param>
/// <param name="Assignments">Cluster index of each input value, in input order.</param>
/// <param name="ClonalClusterIndex">Index of the cluster with the highest centroid, i.e. the clonal cluster.</param>
public record CcfClusteringItem(
    double[] Centroids,
    int[] Assignments,
    int ClonalClusterIndex);

// ================================
// Phylogeny (ONCO-PHYLO-001)
// ================================

/// <summary>
/// One mutation cluster with its cancer cell fraction per sample. Mirrors
/// <c>OncologyAnalyzer.CcfCluster</c> (Popic et al. 2015, Genome Biology 16:91, LICHeE).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Id">Cluster identifier, distinct within a tree and different from the root id.</param>
/// <param name="CcfPerSample">Cancer cell fraction in each sample, in [0, 1]; one value per sample.</param>
public record CcfClusterItem(int Id, double[] CcfPerSample);

/// <summary>
/// One parent-to-child edge of a clonal tree. Mirrors <c>OncologyAnalyzer.ClonalEdge</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ParentId">Cluster id of the parent, or the root id.</param>
/// <param name="ChildId">Cluster id of the child.</param>
public record ClonalEdgeItem(int ParentId, int ChildId);

/// <summary>
/// A clonal phylogeny: result of reconstruct_phylogeny and of
/// reconstruct_phylogeny_from_cluster_summaries, and input of identify_trunk_mutations /
/// identify_branch_mutations (Evidence rule 6: JSON in, JSON out). Mirrors
/// <c>OncologyAnalyzer.ClonalPhylogeny</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="RootId">Id of the germline (normal) root node, which is no cluster of its own.</param>
/// <param name="Clusters">The mutation clusters of the tree.</param>
/// <param name="Edges">The parent-to-child edges of the tree.</param>
/// <param name="SampleCount">Samples each cluster carries a cancer cell fraction for.</param>
public record ClonalPhylogenyItem(
    int RootId,
    CcfClusterItem[] Clusters,
    ClonalEdgeItem[] Edges,
    int SampleCount)
{
    /// <summary>The LICHeE error margin the tree was built with.</summary>
    public double Tolerance { get; init; }

    /// <summary>LICHeE error score of the tree; 0 when every sum rule holds without the margin.</summary>
    public double ErrorScore { get; init; }

    /// <summary>Valid spanning trees the LICHeE search found; 0 when the search was not run.</summary>
    public int ValidTreeCount { get; init; }

    /// <summary>Whether LICHeE fell back to the complete constraint network (ALL_EDGES).</summary>
    public bool UsedCompleteNetwork { get; init; }

    /// <summary>Ids of the clusters LICHeE removed as not robust.</summary>
    public IReadOnlyList<int> RemovedClusterIds { get; init; } = [];
}

/// <summary>
/// A LICHeE cluster summary: the per-sample centroid, standard deviation and member count of one mutation
/// cluster. Mirrors <c>OncologyAnalyzer.CcfClusterSummary</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Id">Cluster identifier, distinct within the input.</param>
/// <param name="CcfPerSample">Per-sample centroid (mean member CCF), in [0, 1].</param>
/// <param name="StdDevPerSample">Per-sample population standard deviation; one value per sample.</param>
/// <param name="MemberCount">Mutations in the cluster (&gt;= 1).</param>
public record CcfClusterSummaryItem(
    int Id,
    double[] CcfPerSample,
    double[] StdDevPerSample,
    int MemberCount)
{
    /// <summary>Members present in enough samples to count as robust support, or null when not known.</summary>
    [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
    public int? RobustMemberCount { get; init; }
}

/// <summary>Result of summarize_ccf_cluster. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Id">The cluster identifier that was supplied.</param>
/// <param name="Centroid">Per-sample mean of the member cancer cell fractions.</param>
/// <param name="StandardDeviation">Per-sample population standard deviation of the member CCFs.</param>
/// <param name="MemberCount">Mutations in the cluster.</param>
public record SummarizeCcfClusterResult(
    int Id,
    IReadOnlyList<double> Centroid,
    IReadOnlyList<double> StandardDeviation,
    int MemberCount);

/// <summary>
/// Result of identify_trunk_mutations and identify_branch_mutations.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ClusterIds">Ids of the selected clusters, in ascending order.</param>
public record ClonalClusterIdsResult(IReadOnlyList<int> ClusterIds);

// ================================
// Heterogeneity (ONCO-HETERO-001)
// ================================

/// <summary>Result of calculate_ith. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="MathScore">
/// maftools MATH score of the retained variant allele fractions; null when fewer than minMutations survive
/// the cut-off (maftools returns NA).
/// </param>
public record CalculateIthResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MathScore);

/// <summary>Result of calculate_ith_maftools. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="MathScore">MATH score: 100 * 1.4826 * MAD / median of the distribution.</param>
public record CalculateIthMaftoolsResult(double MathScore);

/// <summary>Result of clone_shannon_diversity. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="ShannonDiversity">Shannon entropy H of the normalised clone fractions, in nats.</param>
public record CloneShannonDiversityResult(double ShannonDiversity);

/// <summary>Result of infer_subclones. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="SubcloneCount">Clusters that hold at least one mutation (clone richness).</param>
public record InferSubclonesResult(int SubcloneCount);

/// <summary>Result of analyze_heterogeneity. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="MathScore">MATH score of the variant allele fractions.</param>
/// <param name="ShannonDiversity">Shannon entropy of the occupied clusters' mutation counts, in nats.</param>
/// <param name="SubcloneCount">Clusters that hold at least one mutation.</param>
/// <param name="SubclonalFraction">Share of the cancer cell fractions at or below the clonal threshold.</param>
public record AnalyzeHeterogeneityResult(
    double MathScore,
    double ShannonDiversity,
    int SubcloneCount,
    double SubclonalFraction);
