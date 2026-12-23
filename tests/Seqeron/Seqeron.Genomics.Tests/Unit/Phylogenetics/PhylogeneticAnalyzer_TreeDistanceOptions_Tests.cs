using P = Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Phylogenetics;

/// <summary>
/// BuildTree and Bootstrap with <see cref="P.DistanceOptions"/> (complete deletion, gamma rates).
/// Test Unit: PHYLO-TREE-001, PHYLO-BOOT-001
/// Reference values: ape 5.8 <c>nj(dist.dna(x, "JC69", gamma = 0.5, pairwise.deletion = ...))</c>.
/// </summary>
[TestFixture]
public class PhylogeneticAnalyzer_TreeDistanceOptions_Tests
{
    private static readonly Dictionary<string, string> Sequences = new()
    {
        ["A"] = "ACGTACGTACGTACGTACGTACGTAC",
        ["B"] = "ACGTACGTACGAACGTACGTTCGTAC",
        ["C"] = "ACGAACGTTCGAACGTACATTCGTAC",
        ["D"] = "TCGAACGTTCGAAC--ACATTCGAAC",
        ["E"] = "TCGAAGGTTCGAACGAACATTCGAGC",
    };

    // Path lengths A-E in ape's tree: 0.2098046875 + 0.3322021285 + 0.24998834 + 0.1837599696 (complete deletion)
    // and 0.2022094545 + 0.3271399793 + 0.2980659365 + 0.2175965369 (pairwise deletion).
    [TestCase(true, 0.099609375, 1.125, 0.9757551256)]
    [TestCase(false, 0.090612244898, 1.204986149584, 1.0450119072)]
    public void BuildTree_GammaOptions_MatchApe(bool completeDeletion, double ab, double ae, double pathAe)
    {
        var tree = P.BuildTree(Sequences, P.DistanceMethod.JukesCantor, P.TreeMethod.NeighborJoining,
            new P.DistanceOptions { GammaShape = 0.5, CompleteDeletion = completeDeletion });

        Assert.Multiple(() =>
        {
            Assert.That(tree.DistanceMatrix[0, 1], Is.EqualTo(ab).Within(1e-11));
            Assert.That(tree.DistanceMatrix[0, 4], Is.EqualTo(ae).Within(1e-11));
            Assert.That(P.PatristicDistance(tree.Root, "A", "E"), Is.EqualTo(pathAe).Within(1e-8));
        });
    }

    [Test]
    public void Bootstrap_DefaultOptions_EqualTheOverloadWithoutOptions_AndOptionsReachReplicates()
    {
        var plain = P.Bootstrap(Sequences, 50);
        var byOptions = P.Bootstrap(Sequences, new P.DistanceOptions(), 50);
        var hugeShape = P.Bootstrap(Sequences, new P.DistanceOptions { GammaShape = 1e9 }, 50);
        // Every column of the alignment with a gap removed: complete deletion changes nothing then.
        var gapless = Sequences.ToDictionary(kv => kv.Key, kv => kv.Value.Remove(14, 2));
        var complete = P.Bootstrap(gapless, new P.DistanceOptions { CompleteDeletion = true }, 50);

        Assert.Multiple(() =>
        {
            Assert.That(byOptions, Is.EquivalentTo(plain));
            Assert.That(hugeShape, Is.EquivalentTo(plain));
            Assert.That(complete, Is.EquivalentTo(P.Bootstrap(gapless, 50)));
            Assert.That(() => P.Bootstrap(Sequences, (P.DistanceOptions)null!),
                NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => P.Bootstrap(Sequences, new P.DistanceOptions { GammaShape = 1 }, 5, P.DistanceMethod.PDistance),
                NUnit.Framework.Throws.ArgumentException);
        });
    }
}
