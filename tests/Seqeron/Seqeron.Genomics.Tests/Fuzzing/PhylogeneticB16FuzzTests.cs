using Seqeron.Genomics.Tests.Properties;
using static Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzzing of the B16 phylogeny additions (consensus, node depths, transfer statistics, distance options, block
/// bootstrap): only the documented exceptions, iterative traversals on very deep input.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Phylogenetics")]
public class PhylogeneticB16FuzzTests
{
    [Test]
    public void TreeSetOperations_OnRandomShapesAndLeafSets_ThrowOnlyArgumentException([Range(1, 60)] int seed)
    {
        var rng = new Random(seed);
        string[] pool = ["a", "b", "c", "d", "e|f", "'g", ""];
        PhyloNode Tree() => B16Trees.Random(
            rng, Enumerable.Range(0, rng.Next(1, 7)).Select(_ => pool[rng.Next(pool.Length)]).ToList(), true);
        var reference = Tree();
        var trees = Enumerable.Range(0, rng.Next(0, 4)).Select(_ => rng.Next(2) == 0 ? reference : Tree()).ToList();

        foreach (Action action in new Action[]
        {
            () => ConsensusTree(trees, (ConsensusMethod)rng.Next(3), rooted: rng.Next(2) == 0),
            () => TransferBootstrapSupport(reference, trees),
            () => TransferBootstrapStatistics(reference, trees, 1.0),
            () => CalculateUnrootedRobinsonFoulds(reference, Tree()),
        })
        {
            try
            {
                action();
            }
            catch (ArgumentException)
            {
                // documented: no tree, repeated or different leaf names, too few leaves
            }
        }

        Assert.That(GetNodeDepths(reference), Is.Not.Empty);
    }

    [TestCase(0.49)]
    [TestCase(1.01)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void InvalidThresholdsAndCutoffs_AreRejected(double value)
    {
        var tree = B16Trees.Random(new Random(1), B16Trees.Taxa(6));

        Assert.Throws<ArgumentOutOfRangeException>(() => ConsensusTree(new[] { tree }, ConsensusMethod.MajorityRule, value));
        if (value != 0.49)
            Assert.Throws<ArgumentOutOfRangeException>(() => TransferBootstrapStatistics(tree, new[] { tree }, value));
    }

    [Test]
    [CancelAfter(30_000)]
    public void NodeDepths_OnAVeryDeepTree_DoNotOverflowTheStack()
    {
        var root = new PhyloNode("leaf");
        for (int i = 0; i < 100_000; i++)
        {
            root.BranchLength = 1;
            var parent = new PhyloNode();
            parent.Children.Add(root);
            root = parent;
        }

        var depths = GetNodeDepths(root);

        Assert.That(depths, Has.Count.EqualTo(100_001));
        Assert.That(depths[^1].Depth, Is.EqualTo(100_000.0));
    }

    [Test]
    public void DistanceOptionsAndBlockBootstrap_OnRandomAlignments_NeverReturnNegativeOrOutOfRange([Range(1, 40)] int seed)
    {
        var rng = new Random(seed);
        const string alphabet = "ACGTUacgt-N?X";
        int length = rng.Next(0, 30);
        var sequences = B16Trees.Taxa(rng.Next(2, 6)).ToDictionary(
            t => t,
            _ => new string(Enumerable.Range(0, length).Select(_ => alphabet[rng.Next(rng.Next(4) == 0 ? alphabet.Length : 4)]).ToArray()));
        var method = (DistanceMethod)rng.Next(4);
        var options = new DistanceOptions
        {
            CompleteDeletion = rng.Next(2) == 0,
            GammaShape = method is DistanceMethod.JukesCantor or DistanceMethod.Kimura2Parameter && rng.Next(2) == 0
                ? 0.1 + rng.NextDouble() * 5
                : null,
        };

        var values = sequences.Values.ToList();
        IEnumerable<double> computed;
        if (method == DistanceMethod.Hamming)
        {
            // documented: the Hamming count has no variance estimator
            Assert.Throws<ArgumentException>(() => EstimateDistanceMatrix(values, method, options));
            computed = CalculateDistanceMatrix(values, method, options).Cast<double>();
        }
        else
        {
            var estimate = EstimateDistanceMatrix(values, method, options);
            computed = estimate.Distances.Cast<double>().Concat(estimate.Variances.Cast<double>());
        }

        foreach (double value in computed)
            Assert.That(double.IsNaN(value) || value >= 0, Is.True, $"{value}");

        int blockSize = rng.Next(1, 5);
        try
        {
            var support = Bootstrap(sequences, options, 5, method, (TreeMethod)rng.Next(2), seed, blockSize: blockSize);
            Assert.That(length % blockSize, Is.Zero);
            Assert.That(support.Values, Is.All.InRange(0.0, 1.0));
        }
        catch (ArgumentException)
        {
            // documented: length not a multiple of the block, or a saturated / non-comparable pair
        }
    }
}
