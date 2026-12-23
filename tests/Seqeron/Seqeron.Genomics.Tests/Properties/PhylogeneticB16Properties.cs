using static Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>Random-tree generator shared by the B16 phylogeny heavy tests.</summary>
internal static class B16Trees
{
    public static string[] Taxa(int n) => Enumerable.Range(0, n).Select(i => $"L{i:D2}").ToArray();

    /// <summary>A random rooted tree; with <paramref name="multifurcations"/> nodes may have more than two children.</summary>
    public static PhyloNode Random(Random rng, IReadOnlyList<string> taxa, bool multifurcations = false)
    {
        var pool = taxa.Select(t => new PhyloNode(t) { BranchLength = rng.NextDouble() }).ToList();
        while (pool.Count > 1)
        {
            int k = multifurcations && pool.Count > 2 && rng.Next(3) == 0 ? 3 : 2;
            var node = new PhyloNode { BranchLength = rng.NextDouble() };
            for (int c = 0; c < k; c++)
            {
                int i = rng.Next(pool.Count);
                node.Children.Add(pool[i]);
                pool.RemoveAt(i);
            }

            pool.Add(node);
        }

        pool[0].BranchLength = 0;
        return pool[0];
    }

    public static IEnumerable<PhyloNode> Nodes(PhyloNode root) => GetNodeDepths(root).Select(d => d.Node);

    /// <summary>Rooted clades of 2..n−1 leaves, brute force.</summary>
    public static HashSet<string> Clades(PhyloNode root)
    {
        int n = GetLeaves(root).Count();
        return Nodes(root)
            .Select(v => GetLeaves(v).Select(l => l.Name).ToList())
            .Where(c => c.Count >= 2 && c.Count < n)
            .Select(Key)
            .ToHashSet();
    }

    /// <summary>Unrooted splits with both sides ≥ 2, each named by the side without <paramref name="reference"/>.</summary>
    public static HashSet<string> Splits(PhyloNode root, string reference)
    {
        var all = GetLeaves(root).Select(l => l.Name).ToList();
        return Nodes(root)
            .Select(v => GetLeaves(v).Select(l => l.Name).ToList())
            .Select(c => c.Contains(reference) ? all.Except(c).ToList() : c)
            .Where(c => c.Count >= 2 && c.Count <= all.Count - 2)
            .Select(Key)
            .ToHashSet();
    }

    public static string Key(IEnumerable<string> names) => string.Join("|", names.OrderBy(x => x, StringComparer.Ordinal));
}

/// <summary>
/// Properties of the B16 additions to <c>PhylogeneticAnalyzer</c> (B16.md F75, F77, F52, F50). Every invariant follows
/// from the definitions: a consensus clade's support is its frequency among the input trees (Margush &amp; McMorris
/// 1981); Robinson–Foulds is the size of a symmetric difference; node depth is the sum of branch lengths on the path
/// from the root; FBP ≤ TBE because the transfer distance is 0 when the branch is present and at most p − 1 otherwise
/// (Lemoine et al. 2018); the gamma correction α[(1−x)^(−1/α) − 1] ≥ −ln(1−x) because e^y − 1 ≥ y.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Phylogenetics")]
public class PhylogeneticB16Properties
{
    private static List<PhyloNode> Sample(Random rng, string[] taxa, int count)
    {
        // Few distinct trees, repeated: makes frequencies above and below one half occur.
        var distinct = Enumerable.Range(0, 3).Select(_ => B16Trees.Random(rng, taxa, multifurcations: true)).ToList();
        return Enumerable.Range(0, count).Select(_ => distinct[rng.Next(rng.Next(1, 4))]).ToList();
    }

    [Test]
    public void ConsensusSupport_EqualsBruteForceCladeFrequency_AndRulesAreNested([Range(1, 25)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(4, 10));
        var trees = Sample(rng, taxa, rng.Next(1, 9));

        foreach (bool rooted in new[] { true, false })
        {
            string reference = GetLeaves(trees[0]).First().Name;
            var frequency = trees
                .SelectMany(t => rooted ? B16Trees.Clades(t) : B16Trees.Splits(t, reference))
                .GroupBy(c => c)
                .ToDictionary(g => g.Key, g => (double)g.Count() / trees.Count);

            var strict = ConsensusTree(trees, ConsensusMethod.Strict, rooted: rooted);
            var major = ConsensusTree(trees, ConsensusMethod.MajorityRule, rooted: rooted);
            var high = ConsensusTree(trees, ConsensusMethod.MajorityRule, 0.8, rooted);
            var extended = ConsensusTree(trees, ConsensusMethod.ExtendedMajorityRule, rooted: rooted);

            Assert.That(strict.Support.Keys, Is.EquivalentTo(frequency.Where(f => f.Value == 1).Select(f => f.Key)));
            Assert.That(major.Support.Keys, Is.EquivalentTo(frequency.Where(f => f.Value > 0.5).Select(f => f.Key)));
            Assert.That(high.Support.Keys,
                Is.EquivalentTo(frequency.Where(f => f.Value > 0.5 && f.Value >= 0.8 - 1e-9).Select(f => f.Key)));
            Assert.That(major.Support.Keys, Is.SubsetOf(extended.Support.Keys));

            foreach (var result in new[] { strict, major, high, extended })
            {
                foreach (var (key, support) in result.Support)
                    Assert.That(support, Is.EqualTo(frequency[key]).Within(1e-12), key);

                // The returned tree carries exactly the listed clades / splits, on the same taxa.
                Assert.That(GetLeaves(result.Root).Select(l => l.Name), Is.EquivalentTo(taxa));
                var built = rooted ? B16Trees.Clades(result.Root) : B16Trees.Splits(result.Root, reference);
                Assert.That(built, Is.EquivalentTo(result.Support.Keys));
            }
        }
    }

    [Test]
    public void StrictConsensusOfTwoTrees_HasSharedClusterCountGivenByRobinsonFoulds([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(4, 12));
        var a = B16Trees.Random(rng, taxa, true);
        var b = B16Trees.Random(rng, taxa, true);
        var trees = new[] { a, b };

        int rooted = ConsensusTree(trees, ConsensusMethod.Strict, rooted: true).Support.Count;
        Assert.That(2 * rooted, Is.EqualTo(B16Trees.Clades(a).Count + B16Trees.Clades(b).Count - RobinsonFouldsDistance(a, b)));

        int unrooted = ConsensusTree(trees, ConsensusMethod.Strict).Support.Count;
        Assert.That(2 * unrooted, Is.EqualTo(
            B16Trees.Splits(a, taxa[0]).Count + B16Trees.Splits(b, taxa[0]).Count - CalculateUnrootedRobinsonFoulds(a, b)));
    }

    [Test]
    public void UnrootedRobinsonFoulds_IsABoundedMetric([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(4, 14));
        var (a, b, c) = (B16Trees.Random(rng, taxa), B16Trees.Random(rng, taxa), B16Trees.Random(rng, taxa));

        int ab = CalculateUnrootedRobinsonFoulds(a, b);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateUnrootedRobinsonFoulds(a, a), Is.Zero);
            Assert.That(CalculateUnrootedRobinsonFoulds(b, a), Is.EqualTo(ab));
            Assert.That(ab, Is.InRange(0, 2 * (taxa.Length - 3)));
            Assert.That(ab, Is.LessThanOrEqualTo(
                CalculateUnrootedRobinsonFoulds(a, c) + CalculateUnrootedRobinsonFoulds(c, b)));
            Assert.That(CalculateNormalizedUnrootedRobinsonFoulds(a, b), Is.InRange(0.0, 1.0));
        });
    }

    [Test]
    public void NodeDepths_ArePathSums_ConsistentWithPatristicDistanceHeightAndLength([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(2, 20));
        var tree = B16Trees.Random(rng, taxa, true);

        var depths = GetNodeDepths(tree);
        var unit = GetNodeDepths(tree, unitBranchLengths: true);
        Assert.That(depths, Has.Count.EqualTo(B16Trees.Nodes(tree).Distinct().Count()));
        Assert.That(depths[0].ParentIndex, Is.EqualTo(-1));
        for (int i = 1; i < depths.Count; i++)
        {
            Assert.That(depths[i].ParentIndex, Is.InRange(0, i - 1), "preorder");
            Assert.That(depths[i].Depth,
                Is.EqualTo(depths[depths[i].ParentIndex].Depth + depths[i].Node.BranchLength).Within(1e-12));
        }

        Assert.That(unit.Max(d => d.Depth), Is.EqualTo(GetTreeDepth(tree)));
        Assert.That(depths.Skip(1).Sum(d => d.Node.BranchLength), Is.EqualTo(CalculateTreeLength(tree)).Within(1e-9));

        var depth = depths.ToDictionary(d => d.Node, d => d.Depth);
        var leaves = GetLeaves(tree).ToList();
        var (x, y) = (leaves[0], leaves[^1]);
        var mrca = FindMRCA(tree, x.Name, y.Name)!;
        Assert.That(PatristicDistance(tree, x.Name, y.Name),
            Is.EqualTo(depth[x] + depth[y] - 2 * depth[mrca]).Within(1e-9));
    }

    [Test]
    public void TransferBootstrap_IsBoundedByFelsensteinSupportAndOne([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(5, 16));
        var reference = B16Trees.Random(rng, taxa);
        var replicates = Enumerable.Range(0, 8)
            .Select(i => i < 2 ? reference : B16Trees.Random(rng, taxa, true)).ToList();

        var support = TransferBootstrapSupport(reference, replicates);
        var statistics = TransferBootstrapStatistics(reference, replicates);
        var replicateSplits = replicates.Select(t => B16Trees.Splits(t, taxa[0])).ToList();

        foreach (var branch in statistics.Branches)
        {
            var clade = branch.Clade.Split('|');
            var side = clade.Contains(taxa[0]) ? B16Trees.Key(taxa.Except(clade)) : branch.Clade;
            double felsenstein = (double)replicateSplits.Count(s => s.Contains(side)) / replicates.Count;

            Assert.Multiple(() =>
            {
                Assert.That(branch.Depth, Is.EqualTo(Math.Min(clade.Length, taxa.Length - clade.Length)));
                Assert.That(branch.AverageTransferDistance, Is.InRange(0.0, branch.Depth - 1.0));
                Assert.That(branch.Support, Is.InRange(felsenstein - 1e-12, 1.0));
                Assert.That(branch.Support, Is.EqualTo(support[branch.Clade]).Within(1e-12));
            });
        }

        foreach (double index in statistics.TransferIndex.Values)
            Assert.That(double.IsNaN(index) || index is >= 0 and <= 100, Is.True, $"transfer index {index}");
    }

    [Test]
    public void TransferBootstrap_OfIdenticalReplicates_IsOneWithNoTransfers([Range(1, 10)] int seed)
    {
        var rng = new Random(seed);
        var reference = B16Trees.Random(rng, B16Trees.Taxa(rng.Next(12, 24)));

        var statistics = TransferBootstrapStatistics(reference, Enumerable.Repeat(reference, 5));

        Assert.That(statistics.Branches.Select(b => b.Support), Is.All.EqualTo(1.0));
        Assert.That(statistics.Branches.Select(b => b.AverageTransferDistance), Is.All.Zero);
        // NaN only when no branch is deep enough for the index (booster's 0/0).
        bool deep = statistics.Branches.Any(b => b.Depth >= 5);
        Assert.That(statistics.TransferIndex.Values, deep ? Is.All.Zero : Is.All.NaN);
    }

    [Test]
    public void GammaDistance_IsNeverBelowEqualRates_AndTendsToIt([Range(1, 40)] int seed)
    {
        var rng = new Random(seed);
        var a = new string(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var b = new string(a.Select(c => rng.NextDouble() < 0.25 ? "ACGT"[rng.Next(4)] : c).ToArray());

        foreach (var method in new[] { DistanceMethod.JukesCantor, DistanceMethod.Kimura2Parameter })
        {
            var equal = EstimatePairwiseDistance(a, b, method, new DistanceOptions());
            var gamma = EstimatePairwiseDistance(a, b, method, new DistanceOptions { GammaShape = 0.5 });
            var nearly = EstimatePairwiseDistance(a, b, method, new DistanceOptions { GammaShape = 1e6 });
            var complete = EstimatePairwiseDistance(a, b, method, new DistanceOptions { CompleteDeletion = true });

            Assert.Multiple(() =>
            {
                Assert.That(equal.Distance, Is.EqualTo(CalculatePairwiseDistance(a, b, method)));
                Assert.That(complete, Is.EqualTo(equal), "complete deletion of a single pair is pairwise deletion");
                Assert.That(gamma.Distance, Is.GreaterThanOrEqualTo(equal.Distance));
                Assert.That(nearly.Distance, Is.EqualTo(equal.Distance).Within(1e-5));
                Assert.That(equal.Variance, Is.GreaterThanOrEqualTo(0));
                Assert.That(gamma.Variance, Is.GreaterThanOrEqualTo(0));
            });
        }
    }
}
