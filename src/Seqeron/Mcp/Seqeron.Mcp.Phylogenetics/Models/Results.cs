using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Phylogenetics.Models;

// JSON has no NaN / Infinity. A non-finite number is returned as an explicit null (JsonIgnore Never: the MCP
// serializer otherwise drops null properties) and the reason is named by a status string (NumericStatus).

/// <summary>Why a numeric result is, or is not, a number.</summary>
public static class NumericStatus
{
    /// <summary>The value is a finite number.</summary>
    public const string Ok = "ok";

    /// <summary>No value exists (the library's NaN): no comparable site, or a queried taxon is absent.</summary>
    public const string Undefined = "undefined";

    /// <summary>The JC69 / K80 correction has no finite value (the library's +Infinity).</summary>
    public const string Saturated = "saturated";

    /// <summary>The sum of branch lengths exceeds the double range.</summary>
    public const string Overflow = "overflow";
}

// ================================
// Phylogenetics Results
// ================================

/// <summary>Result of build_phylogenetic_tree and build_tree_from_matrix.</summary>
public record PhyloTreeBuildResult(
    string Newick,
    IReadOnlyList<string> Taxa,
    double[][] DistanceMatrix,
    string Method);

/// <summary>A pair of the distance matrix without a finite distance (row &lt; column, zero-based).</summary>
public record NonFiniteDistance(int Row, int Column, string Status);

/// <summary>
/// Result of distance_matrix. A cell without a finite distance is null and its pair is listed once in
/// <see cref="NonFinitePairs"/> with status "undefined" or "saturated". <see cref="Variances"/> is present only
/// when requested.
/// </summary>
public record DistanceMatrixResult(
    double?[][] Matrix,
    IReadOnlyList<NonFiniteDistance> NonFinitePairs,
    double?[][]? Variances = null);

/// <summary>Result of pairwise_distance.</summary>
public record PairwiseDistanceResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Distance,
    string Status,
    double? Variance = null,
    int? ComparableSites = null);

/// <summary>Result of to_newick.</summary>
public record ToNewickResult(string Newick);

/// <summary>Result of parse_newick.</summary>
public record ParseNewickResult(
    string Newick,
    IReadOnlyList<string> Taxa,
    int LeafCount,
    int Depth,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TotalLength);

/// <summary>Single leaf entry returned by tree_leaves.</summary>
public record TreeLeafItem(string Name, double BranchLength);

/// <summary>Result of tree_leaves.</summary>
public record TreeLeavesResult(IReadOnlyList<TreeLeafItem> Leaves);

/// <summary>Result of tree_length.</summary>
public record TreeLengthResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Length);

/// <summary>Result of tree_depth.</summary>
public record TreeDepthResult(int Depth);

/// <summary>Result of robinson_foulds_distance.</summary>
public record RobinsonFouldsDistanceResult(int Distance);

/// <summary>Result of unrooted_robinson_foulds_distance.</summary>
public record UnrootedRobinsonFouldsDistanceResult(int Distance, double NormalizedDistance);

/// <summary>Result of transfer_bootstrap_support.</summary>
public record TransferBootstrapSupportResult(IReadOnlyList<BootstrapSupportItem> Items);

/// <summary>Result of mrca.</summary>
public record MrcaResult(bool Found, string Name, IReadOnlyList<string> Taxa);

/// <summary>Result of patristic_distance.</summary>
public record PatristicDistanceResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Distance,
    string Status);

/// <summary>Single bootstrap support entry returned by bootstrap_support.</summary>
public record BootstrapSupportItem(string Clade, double Support);

/// <summary>Result of bootstrap_support.</summary>
public record BootstrapSupportResult(IReadOnlyList<BootstrapSupportItem> Support);

/// <summary>Consensus tree with internal nodes labelled by clade frequency, and the frequencies.</summary>
public record ConsensusTreeResult(string Newick, IReadOnlyList<BootstrapSupportItem> Clades);

/// <summary>One node of a tree with its depth; Parent is the index of the parent node, -1 for the root.</summary>
public record NodeDepthItem(
    int Index, int Parent, string Name, bool IsLeaf,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Depth);

/// <summary>Depths of all nodes, in preorder.</summary>
public record NodeDepthsResult(IReadOnlyList<NodeDepthItem> Nodes);

/// <summary>TBE statistics of one reference branch.</summary>
public record TransferBranchItem(string Clade, int Depth, double AverageTransferDistance, double Support);

/// <summary>Transfer index (percent) of one taxon; null where undefined.</summary>
public record TaxonTransferItem(
    string Taxon,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TransferIndex);

/// <summary>Auxiliary TBE outputs.</summary>
public record TransferBootstrapStatisticsResult(
    IReadOnlyList<TransferBranchItem> Branches, IReadOnlyList<TaxonTransferItem> Taxa);
