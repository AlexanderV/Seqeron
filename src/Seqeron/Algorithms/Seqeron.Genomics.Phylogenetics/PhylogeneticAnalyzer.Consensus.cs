using System.Globalization;
using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Phylogenetics;

public static partial class PhylogeneticAnalyzer
{
    /// <summary>Which clades of a set of trees a consensus tree keeps.</summary>
    public enum ConsensusMethod
    {
        /// <summary>Clades present in every tree.</summary>
        Strict,

        /// <summary>Clades present in more than half of the trees, or in at least a proportion p &gt; 0.5
        /// (Margush &amp; McMorris 1981 M_l; ape <c>consensus(p=)</c>).</summary>
        MajorityRule,

        /// <summary>The majority clades, then the others by decreasing frequency as long as they are compatible
        /// with those already taken (PHYLIP CONSENSE "extended majority rule", MRe).</summary>
        ExtendedMajorityRule
    }

    /// <summary>A consensus tree and the frequency of each of its non-trivial clades.</summary>
    /// <param name="Root">The consensus tree. Internal nodes below the root are labelled with their frequency
    /// (ape <c>node.label</c>); it carries no branch lengths.</param>
    /// <param name="Support">Proportion of trees containing each kept clade, keyed as in <see cref="Bootstrap"/>
    /// by the leaf names below the node.</param>
    public sealed record ConsensusTreeResult(PhyloNode Root, IReadOnlyDictionary<string, double> Support);

    /// <summary>Statistics of one reference branch in <see cref="TransferBootstrapStatistics"/>.</summary>
    /// <param name="Clade">Leaf names below the node, keyed as in <see cref="Bootstrap"/>.</param>
    /// <param name="Depth">Topological depth p: taxa on the smaller side of the branch.</param>
    /// <param name="AverageTransferDistance">Mean over replicates of the minimum transfer distance.</param>
    /// <param name="Support">1 − average distance / (p − 1).</param>
    public sealed record TransferBranchStatistics(string Clade, int Depth, double AverageTransferDistance, double Support);

    /// <summary>Result of <see cref="TransferBootstrapStatistics"/>.</summary>
    /// <param name="Branches">One entry per internal reference branch with p ≥ 2.</param>
    /// <param name="TransferIndex">Transfer index (percent) of every taxon; NaN where undefined.</param>
    public sealed record TransferBootstrapStatisticsResult(
        IReadOnlyList<TransferBranchStatistics> Branches, IReadOnlyDictionary<string, double> TransferIndex);

    /// <summary>A node with its depth, as listed by <see cref="GetNodeDepths"/>.</summary>
    /// <param name="Node">The node.</param>
    /// <param name="ParentIndex">Index of the parent in the list, −1 for the root.</param>
    /// <param name="Depth">Distance from the root.</param>
    public readonly record struct NodeDepth(PhyloNode Node, int ParentIndex, double Depth);

    /// <summary>
    /// The depth of every node of a tree, as Biopython <c>Bio.Phylo</c> <c>Tree.depths()</c>: the root has its
    /// own <see cref="PhyloNode.BranchLength"/> (usually 0) and every other node adds its branch length to the
    /// depth of its parent, or 1 per branch with <paramref name="unitBranchLengths"/> (the root value is kept,
    /// as in Biopython). Nodes are listed in preorder; the traversal is iterative.
    /// </summary>
    /// <param name="root">Root of the tree; null yields an empty list.</param>
    /// <param name="unitBranchLengths">Count branches instead of adding branch lengths.</param>
    public static IReadOnlyList<NodeDepth> GetNodeDepths(PhyloNode root, bool unitBranchLengths = false)
    {
        var result = new List<NodeDepth>();
        if (root == null) return result;

        var pending = new Stack<(PhyloNode Node, int Parent, double Depth)>();
        pending.Push((root, -1, root.BranchLength));
        while (pending.Count > 0)
        {
            var (node, parent, depth) = pending.Pop();
            int self = result.Count;
            result.Add(new NodeDepth(node, parent, depth));
            for (int c = node.Children.Count - 1; c >= 0; c--)
            {
                var child = node.Children[c];
                pending.Push((child, self, depth + (unitBranchLengths ? 1.0 : child.BranchLength)));
            }
        }

        return result;
    }

    /// <summary>
    /// Consensus tree of trees on the same taxa: strict, majority-rule (M_l) or extended majority rule.
    /// </summary>
    /// <remarks>
    /// <para>With <paramref name="rooted"/> false (default, ape <c>consensus</c> and PHYLIP CONSENSE) the trees
    /// are read as unrooted: splits are compared, and the result is rooted next to the first leaf of the first
    /// tree (<see cref="ConsensusTreeResult.Support"/> then names the side of each split without that leaf).
    /// With <paramref name="rooted"/> true the clades of the trees as rooted are compared (ape
    /// <c>rooted = TRUE</c>, Biopython <c>Bio.Phylo.Consensus</c>).</para>
    /// <para>Majority rule keeps a clade found in more than half of the trees when <paramref name="p"/> = 0.5,
    /// and in at least p·(number of trees) otherwise, as ape. (PHYLIP CONSENSE's M_l asks for strictly more
    /// than that fraction.) In the extended rule, clades of equal frequency are considered in ordinal order of
    /// their keys; the method itself does not determine which of two incompatible, equally frequent clades is
    /// kept, and other programs may choose differently.</para>
    /// <para>Cost O(t·n²) for t trees of n taxa, plus O(c·k) clade comparisons (c candidates, k kept).</para>
    /// </remarks>
    /// <param name="trees">One or more trees with the same, unique leaf names.</param>
    /// <param name="method">Consensus rule.</param>
    /// <param name="p">Threshold proportion in [0.5, 1]; <see cref="ConsensusMethod.MajorityRule"/> only.</param>
    /// <param name="rooted">Compare clades of rooted trees instead of splits.</param>
    /// <exception cref="ArgumentNullException">The sequence or a tree is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Unknown method, or p outside [0.5, 1].</exception>
    /// <exception cref="ArgumentException">No tree, repeated leaf names, different leaf sets, or p given for
    /// another method than majority rule.</exception>
    public static ConsensusTreeResult ConsensusTree(
        IEnumerable<PhyloNode> trees,
        ConsensusMethod method = ConsensusMethod.MajorityRule,
        double p = 0.5,
        bool rooted = false)
    {
        ArgumentNullException.ThrowIfNull(trees);
        ValidateMethod(method, nameof(method));
        if (!(p is >= 0.5 and <= 1))
            throw new ArgumentOutOfRangeException(nameof(p), p, "p must be in [0.5, 1].");
        if (method != ConsensusMethod.MajorityRule && p != 0.5)
            throw new ArgumentException("p applies to the majority-rule consensus only.", nameof(p));

        var list = trees.ToList();
        if (list.Count == 0)
            throw new ArgumentException("At least 1 tree required.", nameof(trees));
        if (list.Any(t => t is null))
            throw new ArgumentNullException(nameof(trees), "A tree is null.");

        // Taxa are numbered along the first tree.
        var taxa = GetLeaves(list[0]).Select(l => l.Name).ToList();
        var number = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var name in taxa)
        {
            if (!number.TryAdd(name, number.Count))
                throw new ArgumentException("Leaf names must be unique within a tree.", nameof(trees));
        }

        int n = taxa.Count;
        int words = (n + 63) / 64;
        string? referenceLeaf = rooted ? null : taxa[0];
        int maxClusterSize = n - (rooted ? 1 : 2);

        var candidates = new Dictionary<string, (ulong[] Members, int Count)>(StringComparer.Ordinal);
        foreach (var tree in list)
        {
            var names = GetLeaves(tree).Select(l => l.Name).ToList();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            if (names.Count != n || !names.All(name => number.ContainsKey(name) && seen.Add(name)))
                throw new ArgumentException("All trees must have the same, unique leaf names.", nameof(trees));

            // In the depth-first numbering of this tree every one of its clusters is an interval (Day 1985).
            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            var clusters = CollectClusters(tree, index, maxClusterSize, referenceLeaf);
            var taxonAt = new int[index.Count];
            foreach (var (name, i) in index)
                taxonAt[i] = number[name];

            var inTree = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (min, max, _) in clusters)
            {
                var members = new ulong[words];
                for (int i = min; i <= max; i++)
                    members[taxonAt[i] >> 6] |= 1UL << (taxonAt[i] & 63);

                var key = new string(MemoryMarshal.Cast<ulong, char>(members));
                if (!inTree.Add(key))
                    continue;
                candidates[key] = candidates.TryGetValue(key, out var found)
                    ? (found.Members, found.Count + 1)
                    : (members, 1);
            }
        }

        int total = list.Count;
        // The tolerance only absorbs the rounding of p * total (0.55 * 100 = 55.000000000000007).
        // Always more than half of the trees: only such clades are guaranteed to be compatible.
        bool IsMajority(int count) => 2L * count > total && (p == 0.5 || count >= p * total - 1e-9);
        long keyCharacters = 0;

        var ordered = candidates.Values
            .Where(c => method switch
            {
                ConsensusMethod.Strict => c.Count == total,
                ConsensusMethod.MajorityRule => IsMajority(c.Count),
                _ => true
            })
            .Select(c =>
            {
                var key = FormatCladeKey(MemberNames(c.Members, taxa));
                AddToKeyBudget(ref keyCharacters, key.Length);
                return (c.Members, c.Count, Key: key);
            })
            .OrderByDescending(c => c.Count)
            .ThenBy(c => c.Key, StringComparer.Ordinal)
            .ToList();

        var kept = new List<(ulong[] Members, int Count, string Key, int Size)>();
        foreach (var (members, count, key) in ordered)
        {
            // Clades (and the sides of splits without the reference leaf) are compatible iff nested or disjoint.
            if (method == ConsensusMethod.ExtendedMajorityRule && !kept.All(k => NestedOrDisjoint(k.Members, members)))
                continue;
            kept.Add((members, count, key, members.Sum(w => System.Numerics.BitOperations.PopCount(w))));
        }

        return BuildConsensus(taxa, kept, total);
    }

    private static IEnumerable<string> MemberNames(ulong[] members, List<string> taxa) =>
        Enumerable.Range(0, taxa.Count).Where(t => (members[t >> 6] >> (t & 63) & 1) != 0).Select(t => taxa[t]);

    private static bool NestedOrDisjoint(ulong[] a, ulong[] b)
    {
        bool overlap = false, aOnly = false, bOnly = false;
        for (int w = 0; w < a.Length; w++)
        {
            overlap |= (a[w] & b[w]) != 0;
            aOnly |= (a[w] & ~b[w]) != 0;
            bOnly |= (b[w] & ~a[w]) != 0;
        }

        return !overlap || !aOnly || !bOnly;
    }

    /// <summary>Assembles the tree of a compatible (nested or disjoint) family of clades.</summary>
    private static ConsensusTreeResult BuildConsensus(
        List<string> taxa, List<(ulong[] Members, int Count, string Key, int Size)> clades, int total)
    {
        int n = taxa.Count;
        var support = new Dictionary<string, double>(StringComparer.Ordinal);
        if (n == 1)
            return new ConsensusTreeResult(new PhyloNode(taxa[0]), support);

        var bySize = clades.OrderBy(c => c.Size).ToList();
        var nodes = bySize.Select(c =>
        {
            double frequency = (double)c.Count / total;
            support[c.Key] = frequency;
            return new PhyloNode { Name = frequency.ToString(CultureInfo.InvariantCulture) };
        }).ToList();

        var root = new PhyloNode();
        var children = nodes.Select(_ => new List<(int First, PhyloNode Node)>()).ToList();
        var rootChildren = new List<(int First, PhyloNode Node)>();

        // Parent = the smallest larger clade containing the first member.
        void Attach(PhyloNode child, int first, int from)
        {
            for (int k = from; k < bySize.Count; k++)
            {
                if ((bySize[k].Members[first >> 6] >> (first & 63) & 1) != 0)
                {
                    children[k].Add((first, child));
                    return;
                }
            }

            rootChildren.Add((first, child));
        }

        for (int t = 0; t < n; t++)
            Attach(new PhyloNode(taxa[t]), t, 0);
        for (int k = 0; k < bySize.Count; k++)
        {
            int first = 0;
            while ((bySize[k].Members[first >> 6] >> (first & 63) & 1) == 0)
                first++;
            Attach(nodes[k], first, k + 1);
        }

        for (int k = 0; k < nodes.Count; k++)
            nodes[k].Children.AddRange(children[k].OrderBy(c => c.First).Select(c => c.Node));
        root.Children.AddRange(rootChildren.OrderBy(c => c.First).Select(c => c.Node));

        return new ConsensusTreeResult(root, support);
    }
}
