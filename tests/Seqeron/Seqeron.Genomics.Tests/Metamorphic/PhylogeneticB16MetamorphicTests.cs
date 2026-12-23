using Seqeron.Genomics.Tests.Properties;
using static Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations of the B16 phylogeny additions: consensus trees and transfer statistics are functions of the
/// multiset of replicate trees and of the unordered tree topology (not of input order, child order, taxon names or, for
/// splits, the position of the root).
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class PhylogeneticB16MetamorphicTests
{
    private static PhyloNode Copy(PhyloNode node, Func<string, string> rename, Random? shuffle = null)
    {
        var children = node.Children.Select(c => Copy(c, rename, shuffle)).ToArray();
        shuffle?.Shuffle(children);
        var copy = node.IsLeaf ? new PhyloNode(rename(node.Name)) : new PhyloNode();
        copy.BranchLength = node.BranchLength;
        copy.Children.AddRange(children);
        return copy;
    }

    /// <summary>The same unrooted tree, rooted on the edge above a random node.</summary>
    private static PhyloNode Reroot(PhyloNode root, Random rng)
    {
        var nodes = B16Trees.Nodes(root).ToList();
        var adjacent = nodes.ToDictionary(v => v, _ => new List<PhyloNode>());
        foreach (var v in nodes)
            foreach (var c in v.Children)
            {
                adjacent[v].Add(c);
                adjacent[c].Add(v);
            }

        PhyloNode Build(PhyloNode v, PhyloNode from)
        {
            if (v.IsLeaf)
                return new PhyloNode(v.Name);
            var children = adjacent[v].Where(w => w != from).Select(w => Build(w, v)).ToList();
            // A former root of degree 2 becomes a unary vertex: suppress it.
            if (children.Count == 1)
                return children[0];
            var node = new PhyloNode();
            node.Children.AddRange(children);
            return node;
        }

        var child = nodes[rng.Next(1, nodes.Count)];
        var parent = nodes.First(v => v.Children.Contains(child));
        var result = new PhyloNode();
        result.Children.Add(Build(child, parent));
        result.Children.Add(Build(parent, child));
        return result;
    }

    private static Dictionary<string, double> Canonical(IReadOnlyDictionary<string, double> support, string[] taxa) =>
        support.ToDictionary(
            kv => kv.Key.Split('|').Contains(taxa[0]) ? B16Trees.Key(taxa.Except(kv.Key.Split('|'))) : kv.Key,
            kv => kv.Value);

    [Test]
    public void Consensus_IsInvariantToTreeOrderChildOrderAndRooting([Range(1, 25)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(4, 10));
        var distinct = Enumerable.Range(0, 2).Select(_ => B16Trees.Random(rng, taxa, true)).ToList();
        var trees = Enumerable.Range(0, 5).Select(_ => distinct[rng.Next(2)]).ToList();
        var moved = trees.Select(t => Reroot(Copy(t, x => x, rng), rng)).Reverse().ToList();

        foreach (var method in new[] { ConsensusMethod.Strict, ConsensusMethod.MajorityRule })
        {
            var before = ConsensusTree(trees, method);
            var after = ConsensusTree(moved, method);
            Assert.That(Canonical(after.Support, taxa), Is.EquivalentTo(Canonical(before.Support, taxa)));

            // Idempotence: the consensus of the consensus tree is that tree.
            var again = ConsensusTree(new[] { before.Root, before.Root }, ConsensusMethod.Strict);
            Assert.That(again.Support.Keys, Is.EquivalentTo(before.Support.Keys));
        }

        Assert.That(CalculateUnrootedRobinsonFoulds(moved[^1], trees[0]), Is.Zero);
    }

    [Test]
    public void TransferSupport_IsInvariantToReplicateOrderRootingAndRenaming([Range(1, 25)] int seed)
    {
        var rng = new Random(seed);
        var taxa = B16Trees.Taxa(rng.Next(5, 14));
        var reference = B16Trees.Random(rng, taxa);
        var replicates = Enumerable.Range(0, 6).Select(_ => B16Trees.Random(rng, taxa)).ToList();
        var expected = TransferBootstrapSupport(reference, replicates);

        var moved = replicates.Select(t => Reroot(t, rng)).Reverse().ToList();
        Assert.That(TransferBootstrapSupport(reference, moved), Is.EquivalentTo(expected));

        // Order-preserving renaming, so the clade keys map one to one.
        string Rename(string name) => "t" + name;
        var renamed = TransferBootstrapSupport(
            Copy(reference, Rename, rng), replicates.Select(t => Copy(t, Rename, rng)));
        Assert.That(renamed, Is.EquivalentTo(
            expected.ToDictionary(kv => string.Join("|", kv.Key.Split('|').Select(Rename)), kv => kv.Value)));
    }

    [Test]
    public void BootstrapTransferExpectation_IsNeverBelowFelsensteinSupport([Range(1, 6)] int seed)
    {
        var rng = new Random(seed);
        var ancestor = new string(Enumerable.Range(0, 120).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var sequences = B16Trees.Taxa(8).ToDictionary(
            t => t,
            _ => new string(ancestor.Select(c => rng.NextDouble() < 0.15 ? "ACGT"[rng.Next(4)] : c).ToArray()));

        // Same seed and settings: both kinds of support are computed from the same replicate trees (NJ: splits).
        IReadOnlyDictionary<string, double> Run(BootstrapSupportType type) => Bootstrap(
            sequences, 40, DistanceMethod.PDistance, TreeMethod.NeighborJoining, seed, supportType: type);
        var felsenstein = Run(BootstrapSupportType.Felsenstein);
        var transfer = Run(BootstrapSupportType.TransferBootstrapExpectation);

        Assert.That(felsenstein, Is.Not.Empty);
        foreach (var (clade, support) in felsenstein)
            Assert.That(transfer[clade], Is.InRange(support - 1e-12, 1.0), clade);
    }
}
