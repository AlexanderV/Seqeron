using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Phylogenetics.Models;

namespace Seqeron.Mcp.Phylogenetics.Tools;

[McpServerToolType]
public class PhylogeneticsTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private PhylogeneticsTools() { }

    // JSON has no NaN / Infinity: the value is nulled and NumericStatus says why.
    private static double? FiniteOrNull(double value) => double.IsFinite(value) ? value : null;

    #region PhylogeneticAnalyzer

    /// <summary>Build a phylogenetic tree from aligned sequences.</summary>
    [McpServerTool(Name = "build_phylogenetic_tree", Title = "Phylogenetics — Build Tree", ReadOnly = true)]
    [Description("Build a phylogenetic tree from a set of named, pre-aligned sequences. U (RNA) is read as T. Computes a pairwise distance matrix using the chosen substitution model (PDistance | JukesCantor | Kimura2Parameter | Hamming) and constructs the tree using UPGMA or NeighborJoining. Returns the Newick string, taxa, distance matrix, and method name. Fails if any pair has a non-finite distance (no comparable site, or saturated JukesCantor/Kimura2Parameter distance).")]
    public static PhyloTreeBuildResult BuildPhylogeneticTree(
        [Description("Aligned sequences keyed by taxon name. All values must be the same length.")] Dictionary<string, string> sequences,
        [Description("Distance method: PDistance | JukesCantor | Kimura2Parameter | Hamming. Default: JukesCantor.")] string? distanceMethod = null,
        [Description("Tree construction method: UPGMA | NeighborJoining. Default: UPGMA.")] string? treeMethod = null,
        [Description("Complete deletion (ape pairwise.deletion=FALSE): use only columns where every sequence has A/C/G/T/U. Default false (pairwise deletion).")] bool completeDeletion = false,
        [Description("Shape alpha (> 0) of gamma-distributed rates among sites; JukesCantor or Kimura2Parameter only. Default: equal rates.")] double? gammaShape = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null.", nameof(sequences));
        if (sequences.Count < 2)
            throw new ArgumentException("At least 2 sequences required.", nameof(sequences));

        var dm = ParseDistanceMethod(distanceMethod);
        var tm = ParseTreeMethod(treeMethod);
        var tree = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.BuildTree(
            sequences, dm, tm, Options(completeDeletion, gammaShape));
        var newick = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ToNewick(tree.Root);
        return new PhyloTreeBuildResult(
            newick,
            tree.Taxa.ToList(),
            ToJagged(tree.DistanceMatrix),
            tree.Method);
    }

    /// <summary>Build a phylogenetic tree from a precomputed distance matrix.</summary>
    [McpServerTool(Name = "build_tree_from_matrix", Title = "Phylogenetics — Build Tree From Matrix", ReadOnly = true)]
    [Description("Build a phylogenetic tree directly from a precomputed symmetric distance matrix (UPGMA or NeighborJoining). Useful for verifying tree-construction algorithms against reference matrices. The matrix must be finite, symmetric with a zero diagonal, and taxon names unique.")]
    public static PhyloTreeBuildResult BuildTreeFromMatrix(
        [Description("Taxon names in the same order as the matrix rows/columns.")] string[] taxa,
        [Description("Symmetric square distance matrix; size must equal the length of taxa.")] double[][] distanceMatrix,
        [Description("Tree construction method: UPGMA | NeighborJoining. Default: UPGMA.")] string? treeMethod = null)
    {
        if (taxa is null || taxa.Length < 2)
            throw new ArgumentException("At least 2 taxa required.", nameof(taxa));

        var tm = ParseTreeMethod(treeMethod);
        var matrix = ToMultiDim(distanceMatrix, taxa.Length);
        var tree = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.BuildTreeFromMatrix(taxa!, matrix, tm);
        var newick = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ToNewick(tree.Root);
        return new PhyloTreeBuildResult(
            newick,
            tree.Taxa.ToList(),
            ToJagged(tree.DistanceMatrix),
            tree.Method);
    }

    /// <summary>Compute the pairwise distance matrix for aligned sequences.</summary>
    [McpServerTool(Name = "distance_matrix", Title = "Phylogenetics — Distance Matrix", ReadOnly = true)]
    [Description("Compute the symmetric pairwise distance matrix for a list of aligned sequences using the chosen substitution model (PDistance | JukesCantor | Kimura2Parameter | Hamming). U (RNA) is read as T. Diagonal is zero. JSON has no NaN/Infinity: a pair without a finite distance is null in the matrix and listed in nonFinitePairs as 'undefined' (no comparable site: p, JC69, K80) or 'saturated' (JC69 p >= 0.75, or a non-positive K80 logarithm argument). Options as ape dist.dna: completeDeletion, gammaShape (JukesCantor/Kimura2Parameter), variance (adds a 'variances' matrix; not for Hamming).")]
    public static DistanceMatrixResult DistanceMatrix(
        [Description("Aligned sequences (equal length).")] string[] alignedSequences,
        [Description("Distance method: PDistance | JukesCantor | Kimura2Parameter | Hamming. Default: JukesCantor.")] string? method = null,
        [Description("Complete deletion (ape pairwise.deletion=FALSE): use only columns where every sequence has A/C/G/T/U. Default false (pairwise deletion).")] bool completeDeletion = false,
        [Description("Shape alpha (> 0) of gamma-distributed rates among sites; JukesCantor or Kimura2Parameter only. Default: equal rates.")] double? gammaShape = null,
        [Description("Also return the sampling variance (delta method; PDistance, JukesCantor, Kimura2Parameter). Default false.")] bool variance = false)
    {
        if (alignedSequences is null || alignedSequences.Length == 0)
            throw new ArgumentException("At least one aligned sequence is required.", nameof(alignedSequences));

        var dm = ParseDistanceMethod(method);
        var options = new global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceOptions
        {
            CompleteDeletion = completeDeletion,
            GammaShape = gammaShape
        };
        double[,] matrix;
        double[,]? variances = null;
        if (variance)
        {
            var estimate = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.EstimateDistanceMatrix(alignedSequences, dm, options);
            (matrix, variances) = (estimate.Distances, estimate.Variances);
        }
        else
        {
            matrix = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculateDistanceMatrix(alignedSequences, dm, options);
        }
        int n = alignedSequences.Length;
        var cells = new double?[n][];
        var nonFinite = new List<NonFiniteDistance>();
        for (int i = 0; i < n; i++)
        {
            cells[i] = new double?[n];
            for (int j = 0; j < n; j++)
            {
                cells[i][j] = FiniteOrNull(matrix[i, j]);
                if (i < j && cells[i][j] is null)
                    nonFinite.Add(new NonFiniteDistance(i, j, DistanceStatus(matrix[i, j])));
            }
        }
        return new DistanceMatrixResult(cells, nonFinite, variances is null ? null : ToNullableJagged(variances));
    }

    /// <summary>Calculate evolutionary distance between two aligned sequences.</summary>
    [McpServerTool(Name = "pairwise_distance", Title = "Phylogenetics — Pairwise Distance", ReadOnly = true)]
    [Description("Calculate the evolutionary distance between two aligned sequences under a chosen substitution model: p-distance, Hamming, Jukes-Cantor (JC69), or Kimura 2-parameter (K80). U (RNA) is read as T. JSON has no NaN/Infinity: distance is null with status 'undefined' (no comparable site, i.e. every column has a gap or a base other than A/C/G/T/U: p, JC69, K80; Hamming is 0) or 'saturated' (JC69 p >= 0.75, or a non-positive K80 logarithm argument); otherwise status is 'ok'. Options as ape dist.dna: gammaShape (JukesCantor/Kimura2Parameter); variance=true adds variance (null when the distance is null) and comparableSites (not for Hamming). completeDeletion is accepted for symmetry with distance_matrix (identical to pairwise deletion for two sequences).")]
    public static PairwiseDistanceResult PairwiseDistance(
        [Description("First aligned sequence.")] string seq1,
        [Description("Second aligned sequence (same length as seq1).")] string seq2,
        [Description("Distance method: PDistance | JukesCantor | Kimura2Parameter | Hamming. Default: JukesCantor.")] string? method = null,
        [Description("Complete deletion (ape pairwise.deletion=FALSE): use only columns where every sequence has A/C/G/T/U. Default false (pairwise deletion).")] bool completeDeletion = false,
        [Description("Shape alpha (> 0) of gamma-distributed rates among sites; JukesCantor or Kimura2Parameter only. Default: equal rates.")] double? gammaShape = null,
        [Description("Also return the sampling variance (delta method; PDistance, JukesCantor, Kimura2Parameter). Default false.")] bool variance = false)
    {
        if (seq1 is null)
            throw new ArgumentException("First sequence cannot be null.", nameof(seq1));
        if (seq2 is null)
            throw new ArgumentException("Second sequence cannot be null.", nameof(seq2));
        if (seq1.Length != seq2.Length)
            throw new ArgumentException("Sequences must have the same length.", nameof(seq2));

        var dm = ParseDistanceMethod(method);
        var options = new global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceOptions
        {
            CompleteDeletion = completeDeletion,
            GammaShape = gammaShape
        };
        if (variance)
        {
            var estimate = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.EstimatePairwiseDistance(seq1, seq2, dm, options);
            return new PairwiseDistanceResult(FiniteOrNull(estimate.Distance), DistanceStatus(estimate.Distance),
                FiniteOrNull(estimate.Variance), estimate.ComparableSites);
        }
        var d = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculatePairwiseDistance(seq1, seq2, dm, options);
        return new PairwiseDistanceResult(FiniteOrNull(d), DistanceStatus(d));
    }

    /// <summary>Serialize a tree (provided as Newick) back to Newick format.</summary>
    [McpServerTool(Name = "to_newick", Title = "Phylogenetics — To Newick", ReadOnly = true)]
    [Description("Serialize a phylogenetic tree to Newick format. The tool accepts a Newick string, parses it internally, and re-emits canonical Newick. Labels that need it (blank, ( ) [ ] ' : ; , _) are single-quoted, so it round-trips with parse_newick; [comments] are dropped. Branch lengths are written losslessly in invariant culture; a non-zero root length is kept.")]
    public static ToNewickResult ToNewick(
        [Description("Input tree in Newick format.")] string newick,
        [Description("Whether to include branch lengths. Default: true.")] bool includeBranchLengths = true,
        [Description("Read underscores in unquoted labels as blanks (PHYLIP convention). Default: false (kept).")] bool convertUnderscores = false)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick, convertUnderscores);
        var serialized = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ToNewick(node, includeBranchLengths);
        return new ToNewickResult(serialized);
    }

    /// <summary>Parse a Newick tree and report a structural summary.</summary>
    [McpServerTool(Name = "parse_newick", Title = "Phylogenetics — Parse Newick", ReadOnly = true)]
    [Description("Parse a Newick-format tree string and report a summary: canonical re-serialization (round-trip), taxa list, leaf count, depth, and total branch length (null if it exceeds the double range). Trailing ';' is stripped; an optional root branch length is supported. Whitespace (space, tab, CR, LF) and [comments] are accepted between tokens (multi-line trees parse) and single-quoted labels are read ('' = quote). A ':' not followed by a finite number is a format error.")]
    public static ParseNewickResult ParseNewick(
        [Description("Tree in Newick format.")] string newick,
        [Description("Read underscores in unquoted labels as blanks (PHYLIP convention). Default: false (kept).")] bool convertUnderscores = false)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick, convertUnderscores);
        var canonical = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ToNewick(node);
        var leaves = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.GetLeaves(node).ToList();
        var depth = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.GetTreeDepth(node);
        var totalLen = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculateTreeLength(node);
        var taxa = leaves.Select(l => l.Name).ToList();
        return new ParseNewickResult(canonical, taxa, leaves.Count, depth, FiniteOrNull(totalLen));
    }

    /// <summary>Enumerate the leaf (taxon) nodes of a tree.</summary>
    [McpServerTool(Name = "tree_leaves", Title = "Phylogenetics — Tree Leaves", ReadOnly = true)]
    [Description("Enumerate the leaf (taxon) nodes of a tree, returning each leaf's name and branch length.")]
    public static TreeLeavesResult TreeLeaves(
        [Description("Tree in Newick format.")] string newick)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var items = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer
            .GetLeaves(node)
            .Select(l => new TreeLeafItem(l.Name, l.BranchLength))
            .ToList();
        return new TreeLeavesResult(items);
    }

    /// <summary>Sum of all branch lengths in a tree.</summary>
    [McpServerTool(Name = "tree_length", Title = "Phylogenetics — Tree Length", ReadOnly = true)]
    [Description("Sum of all branch lengths in a tree. Negative branch lengths (possible from Neighbor-Joining output) are summed as-is. length is null if the sum exceeds the double range.")]
    public static TreeLengthResult TreeLength(
        [Description("Tree in Newick format.")] string newick)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var len = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculateTreeLength(node);
        return new TreeLengthResult(FiniteOrNull(len));
    }

    /// <summary>Maximum number of internal-node edges from root to any leaf.</summary>
    [McpServerTool(Name = "tree_depth", Title = "Phylogenetics — Tree Depth", ReadOnly = true)]
    [Description("Maximum number of internal-node edges from root to any leaf. A single-leaf tree has depth 0.")]
    public static TreeDepthResult TreeDepth(
        [Description("Tree in Newick format.")] string newick)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var d = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.GetTreeDepth(node);
        return new TreeDepthResult(d);
    }

    /// <summary>Robinson-Foulds distance between two trees.</summary>
    [McpServerTool(Name = "robinson_foulds_distance", Title = "Phylogenetics — Robinson-Foulds Distance", ReadOnly = true)]
    [Description("Robinson-Foulds (symmetric clade-difference) distance between two rooted trees over the same taxon set. Compares non-trivial clades only; trivial clades (single leaf, full taxon set) are excluded. Fails when the leaf sets differ or a leaf name is repeated.")]
    public static RobinsonFouldsDistanceResult RobinsonFouldsDistance(
        [Description("First tree in Newick format.")] string tree1,
        [Description("Second tree in Newick format.")] string tree2)
    {
        var n1 = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(tree1);
        var n2 = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(tree2);
        var d = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.RobinsonFouldsDistance(n1, n2);
        return new RobinsonFouldsDistanceResult(d);
    }

    /// <summary>Unrooted Robinson-Foulds distance, raw and normalized.</summary>
    [McpServerTool(Name = "unrooted_robinson_foulds_distance", Title = "Phylogenetics — Unrooted Robinson-Foulds Distance", ReadOnly = true)]
    [Description("Unrooted Robinson-Foulds distance (bipartitions; root placement ignored) between two trees over the same taxon set, and the normalized value RF / (2n - 6) for n leaves (in [0,1] for binary trees; 0 when n = 3). Fails with fewer than 3 leaves, different leaf sets or a repeated leaf name.")]
    public static UnrootedRobinsonFouldsDistanceResult UnrootedRobinsonFouldsDistance(
        [Description("First tree in Newick format.")] string tree1,
        [Description("Second tree in Newick format.")] string tree2)
    {
        var n1 = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(tree1);
        var n2 = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(tree2);
        var d = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculateUnrootedRobinsonFoulds(n1, n2);
        var normalized = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.CalculateNormalizedUnrootedRobinsonFoulds(n1, n2);
        return new UnrootedRobinsonFouldsDistanceResult(d, normalized);
    }

    /// <summary>Transfer bootstrap expectation of a reference tree from supplied replicate trees.</summary>
    [McpServerTool(Name = "transfer_bootstrap_support", Title = "Phylogenetics — Transfer Bootstrap Support", ReadOnly = true)]
    [Description("Transfer bootstrap expectation (TBE; Lemoine et al. 2018, as booster -a tbe) of the branches of a reference tree from replicate trees computed elsewhere on the same taxa. Trees are read as unrooted; only splits with at least 2 taxa on each side get a value. To generate replicates from an alignment use bootstrap_support.")]
    public static TransferBootstrapSupportResult TransferBootstrapSupport(
        [Description("Reference tree in Newick format.")] string referenceTree,
        [Description("Replicate trees in Newick format (at least one), same leaf names as the reference.")] string[] replicateTrees)
    {
        ArgumentNullException.ThrowIfNull(replicateTrees);
        var reference = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(referenceTree);
        var replicates = replicateTrees
            .Select(t => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(t))
            .ToList();
        var support = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.TransferBootstrapSupport(reference, replicates);
        return new TransferBootstrapSupportResult(
            support.Select(kv => new BootstrapSupportItem(kv.Key, kv.Value)).ToList());
    }

    /// <summary>Strict / majority-rule / extended majority-rule consensus of a set of trees.</summary>
    [McpServerTool(Name = "consensus_tree", Title = "Phylogenetics — Consensus Tree", ReadOnly = true)]
    [Description("Consensus tree of trees on the same taxa. method Strict (clades in every tree), MajorityRule (default; more than half of the trees for p = 0.5, else at least p, as ape consensus) or ExtendedMajorityRule (majority clades, then others by decreasing frequency while compatible, as PHYLIP CONSENSE MRe; equal frequencies are taken in clade-key order, which other programs may resolve differently). rooted=false (default) compares splits and roots the result next to the first leaf of the first tree; rooted=true compares clades. Returns the Newick with internal nodes labelled by frequency (no branch lengths) and the frequency of each non-trivial clade.")]
    public static ConsensusTreeResult ConsensusTree(
        [Description("Trees in Newick format (at least one), same leaf names.")] string[] trees,
        [Description("Strict | MajorityRule | ExtendedMajorityRule. Default: MajorityRule.")] string? method = null,
        [Description("Threshold proportion in [0.5, 1], MajorityRule only. Default: 0.5.")] double p = 0.5,
        [Description("Compare clades of rooted trees instead of splits. Default: false.")] bool rooted = false)
    {
        ArgumentNullException.ThrowIfNull(trees);
        var rule = (method ?? string.Empty).Trim().ToLowerInvariant().Replace("-", "").Replace("_", "") switch
        {
            "" or "majorityrule" or "majority" or "ml" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ConsensusMethod.MajorityRule,
            "strict" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ConsensusMethod.Strict,
            "extendedmajorityrule" or "extended" or "mre" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ConsensusMethod.ExtendedMajorityRule,
            _ => throw new ArgumentException($"Unknown consensus method: '{method}'. Expected: Strict | MajorityRule | ExtendedMajorityRule.")
        };
        var parsed = trees.Select(t => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(t)).ToList();
        var result = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ConsensusTree(parsed, rule, p, rooted);
        return new ConsensusTreeResult(
            global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ToNewick(result.Root, includeBranchLengths: false),
            result.Support.Select(kv => new BootstrapSupportItem(kv.Key, kv.Value)).ToList());
    }

    /// <summary>Depth of every node of a tree.</summary>
    [McpServerTool(Name = "node_depths", Title = "Phylogenetics — Node Depths", ReadOnly = true)]
    [Description("Depth of every node, as Biopython Bio.Phylo depths(): the root has its own branch length (usually 0), every other node adds its branch length to its parent's depth, or 1 per branch with unitBranchLengths=true. Nodes are in preorder with the parent's index (-1 for the root). depth is null if the sum exceeds the double range.")]
    public static NodeDepthsResult NodeDepths(
        [Description("Tree in Newick format.")] string newick,
        [Description("Count branches instead of adding branch lengths. Default: false.")] bool unitBranchLengths = false)
    {
        var node = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var depths = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.GetNodeDepths(node, unitBranchLengths);
        return new NodeDepthsResult(depths
            .Select((d, i) => new NodeDepthItem(i, d.ParentIndex, d.Node.Name, d.Node.IsLeaf, FiniteOrNull(d.Depth)))
            .ToList());
    }

    /// <summary>Average transfer distance per branch and transfer index per taxon (booster auxiliary outputs).</summary>
    [McpServerTool(Name = "transfer_bootstrap_statistics", Title = "Phylogenetics — Transfer Bootstrap Statistics", ReadOnly = true)]
    [Description("Auxiliary outputs of transfer bootstrap (booster -a tbe): for each internal branch of the reference tree its depth p (taxa on the smaller side), average transfer distance over the replicate trees and TBE support; for each taxon the transfer index in percent (booster -S): how often it must be moved on branches with p >= ceil(1/distanceCutoff + 1) and normalised distance <= distanceCutoff. transferIndex is null when some replicate has no such branch (e.g. no branch with p >= 5 at the default 0.3). The two branches at a bifurcating root are listed separately, as booster.")]
    public static TransferBootstrapStatisticsResult TransferBootstrapStatistics(
        [Description("Reference tree in Newick format.")] string referenceTree,
        [Description("Replicate trees in Newick format (at least one), same leaf names as the reference.")] string[] replicateTrees,
        [Description("Normalised transfer distance cutoff of the transfer index, in (0, 1] (booster -d). Default: 0.3.")] double distanceCutoff = 0.3)
    {
        ArgumentNullException.ThrowIfNull(replicateTrees);
        var reference = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(referenceTree);
        var replicates = replicateTrees
            .Select(t => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(t))
            .ToList();
        var result = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.TransferBootstrapStatistics(
            reference, replicates, distanceCutoff);
        return new TransferBootstrapStatisticsResult(
            result.Branches.Select(b => new TransferBranchItem(b.Clade, b.Depth, b.AverageTransferDistance, b.Support)).ToList(),
            result.TransferIndex.Select(kv => new TaxonTransferItem(kv.Key, FiniteOrNull(kv.Value))).ToList());
    }

    /// <summary>Most Recent Common Ancestor of two taxa in a rooted tree.</summary>
    [McpServerTool(Name = "mrca", Title = "Phylogenetics — Most Recent Common Ancestor", ReadOnly = true)]
    [Description("Most Recent Common Ancestor (MRCA) of two taxa in a rooted tree. Returns found=false (and empty fields) when the root is null or either taxon is missing. Self-MRCA is the leaf when taxon1 == taxon2 and that taxon exists. Fails when a queried name labels more than one leaf.")]
    public static MrcaResult Mrca(
        [Description("Tree in Newick format.")] string newick,
        [Description("First taxon name.")] string taxon1,
        [Description("Second taxon name.")] string taxon2)
    {
        var root = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var mrca = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.FindMRCA(root, taxon1, taxon2);
        if (mrca is null)
            return new MrcaResult(false, string.Empty, Array.Empty<string>());
        return new MrcaResult(true, mrca.Name, mrca.Taxa.ToList());
    }

    /// <summary>Patristic distance between two taxa in a rooted tree.</summary>
    [McpServerTool(Name = "patristic_distance", Title = "Phylogenetics — Patristic Distance", ReadOnly = true)]
    [Description("Sum of branch lengths along the unique path between two taxa in a rooted tree (via MRCA). distance is null with status 'undefined' when one or both taxa are missing, or 'overflow' when the sum exceeds the double range (JSON has no NaN/Infinity); otherwise status is 'ok'. Identical taxa returns 0. Fails when a queried name labels more than one leaf.")]
    public static PatristicDistanceResult PatristicDistance(
        [Description("Tree in Newick format.")] string newick,
        [Description("First taxon name.")] string taxon1,
        [Description("Second taxon name.")] string taxon2)
    {
        var root = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick);
        var d = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.PatristicDistance(root, taxon1, taxon2);
        // NaN means a taxon is missing (no MRCA); a non-finite value with an MRCA is an overflowing sum.
        var status = NumericStatus.Ok;
        if (!double.IsFinite(d))
        {
            status = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.FindMRCA(root, taxon1, taxon2) is null
                ? NumericStatus.Undefined
                : NumericStatus.Overflow;
        }
        return new PatristicDistanceResult(FiniteOrNull(d), status);
    }

    /// <summary>Non-parametric bootstrap support for clades of the reference tree.</summary>
    [McpServerTool(Name = "bootstrap_support", Title = "Phylogenetics — Bootstrap Support", ReadOnly = true)]
    [Description("Non-parametric bootstrap support for the branches of a reference tree. U (RNA) is read as T. Resamples alignment columns with replacement (taxon order randomized per replicate) and reports the proportion of replicates in which each non-trivial reference branch reappears: clades for UPGMA (rooted), bipartitions for NeighborJoining (unrooted), as ape boot.phylo. The RNG seed defaults to 42, so results are deterministic for identical inputs. completeDeletion / gammaShape apply to the reference and replicate distances. Cost is O(replicates * n^2 * L); replicates is limited to 10000. Fails if the alignment or a resampled replicate has a non-finite distance (e.g. JukesCantor saturation; use PDistance). blockSize=3 resamples whole codons (ape boot.phylo block). supportType TransferBootstrapExpectation (Lemoine et al. 2018, as booster -a tbe) reports splits with at least 2 taxa on each side.")]
    public static BootstrapSupportResult BootstrapSupport(
        [Description("Aligned sequences keyed by taxon name (equal length).")] Dictionary<string, string> sequences,
        [Description("Number of bootstrap replicates (1 to 10000). Default: 100.")] int replicates = 100,
        [Description("Distance method: PDistance | JukesCantor | Kimura2Parameter | Hamming. Default: JukesCantor.")] string? distanceMethod = null,
        [Description("Tree construction method: UPGMA | NeighborJoining. Default: UPGMA.")] string? treeMethod = null,
        [Description("Randomize the taxon order in each replicate so distance ties do not follow input order (ape jumble). Default: true.")] bool jumble = true,
        [Description("Adjacent columns resampled together; 3 = codons. The alignment length must be a multiple of it. Default: 1.")] int blockSize = 1,
        [Description("Support type: Felsenstein | TransferBootstrapExpectation (or TBE). Default: Felsenstein.")] string? supportType = null,
        [Description("Seed of the column resampling and taxon-order randomization. Default: 42.")] int seed = 42,
        [Description("Complete deletion (ape pairwise.deletion=FALSE): use only columns of the (re)sampled alignment where every sequence has A/C/G/T/U. Default false.")] bool completeDeletion = false,
        [Description("Shape alpha (> 0) of gamma-distributed rates among sites; JukesCantor or Kimura2Parameter only. Default: equal rates.")] double? gammaShape = null)
    {
        if (sequences is null)
            throw new ArgumentException("Sequences cannot be null.", nameof(sequences));
        if (sequences.Count < 2)
            throw new ArgumentException("At least 2 sequences required.", nameof(sequences));
        if (replicates < 1)
            throw new ArgumentException("At least 1 replicate required.", nameof(replicates));
        // Bound on the work of one server call (the library itself has no such limit).
        if (replicates > MaxBootstrapReplicates)
            throw new ArgumentException($"replicates is limited to {MaxBootstrapReplicates}.", nameof(replicates));

        var dm = ParseDistanceMethod(distanceMethod);
        var tm = ParseTreeMethod(treeMethod);
        var st = ParseSupportType(supportType);
        var support = global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.Bootstrap(
            sequences, Options(completeDeletion, gammaShape), replicates, dm, tm, seed, jumble, blockSize, st);
        var items = support.Select(kvp => new BootstrapSupportItem(kvp.Key, kvp.Value)).ToList();
        return new BootstrapSupportResult(items);
    }

    // ----------------------------------------------------------------------
    // Internal helpers (not MCP tools).
    // ----------------------------------------------------------------------

    private const int MaxBootstrapReplicates = 10_000;

    private static global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceOptions Options(
        bool completeDeletion, double? gammaShape) =>
        new() { CompleteDeletion = completeDeletion, GammaShape = gammaShape };

    private static global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceMethod ParseDistanceMethod(string? s)
    {
        var k = (s ?? string.Empty).Trim().ToLowerInvariant().Replace("-", "").Replace("_", "");
        return k switch
        {
            "" or "jukescantor" or "jc" or "jc69" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceMethod.JukesCantor,
            "pdistance" or "p" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceMethod.PDistance,
            "kimura2parameter" or "kimura" or "k2p" or "k80" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceMethod.Kimura2Parameter,
            "hamming" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.DistanceMethod.Hamming,
            _ => throw new ArgumentException($"Unknown distance method: '{s}'. Expected: PDistance | JukesCantor | Kimura2Parameter | Hamming.")
        };
    }

    private static global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.TreeMethod ParseTreeMethod(string? s)
    {
        var k = (s ?? string.Empty).Trim().ToLowerInvariant().Replace("-", "").Replace("_", "");
        return k switch
        {
            "" or "upgma" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.TreeMethod.UPGMA,
            "neighborjoining" or "nj" or "neighbourjoining" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.TreeMethod.NeighborJoining,
            _ => throw new ArgumentException($"Unknown tree method: '{s}'. Expected: UPGMA | NeighborJoining.")
        };
    }

    private static global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.BootstrapSupportType ParseSupportType(string? s)
    {
        var k = (s ?? string.Empty).Trim().ToLowerInvariant().Replace("-", "").Replace("_", "");
        return k switch
        {
            "" or "felsenstein" or "fbp" => global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.BootstrapSupportType.Felsenstein,
            "transferbootstrapexpectation" or "tbe" or "transfer" =>
                global::Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.BootstrapSupportType.TransferBootstrapExpectation,
            _ => throw new ArgumentException($"Unknown support type: '{s}'. Expected: Felsenstein | TransferBootstrapExpectation.")
        };
    }

    private static string DistanceStatus(double d)
    {
        if (double.IsFinite(d))
            return NumericStatus.Ok;
        return double.IsNaN(d) ? NumericStatus.Undefined : NumericStatus.Saturated;
    }

    private static double[][] ToJagged(double[,] m)
    {
        int rows = m.GetLength(0);
        int cols = m.GetLength(1);
        var result = new double[rows][];
        for (int i = 0; i < rows; i++)
        {
            var row = new double[cols];
            for (int j = 0; j < cols; j++) row[j] = m[i, j];
            result[i] = row;
        }
        return result;
    }

    private static double?[][] ToNullableJagged(double[,] m) =>
        ToJagged(m).Select(row => row.Select(FiniteOrNull).ToArray()).ToArray();

    private static double[,] ToMultiDim(double[][] m, int expectedSize)
    {
        if (m is null)
            throw new ArgumentException("Distance matrix is required.", nameof(m));
        int rows = m.Length;
        if (rows != expectedSize)
            throw new ArgumentException($"Distance matrix has {rows} rows but expected {expectedSize} (taxa.Length).");
        var result = new double[rows, rows];
        for (int i = 0; i < rows; i++)
        {
            var row = m[i];
            if (row is null || row.Length != rows)
                throw new ArgumentException($"Distance matrix row {i} must have length {rows}.");
            for (int j = 0; j < rows; j++) result[i, j] = row[j];
        }
        return result;
    }

    #endregion
}
