// PHYLO-BOOT-001 — Phylogenetic Bootstrap Analysis
// Evidence: docs/Evidence/PHYLO-BOOT-001-Evidence.md
// TestSpec: tests/TestSpecs/PHYLO-BOOT-001.md
// Source: Felsenstein J (1985). Evolution 39(4):783-791. doi:10.1111/j.1558-5646.1985.tb00420.x
//         Lemoine et al. (2018). Nature 556:452-456. PMC6030568.
//         Biopython Bio.Phylo.Consensus (bootstrap, get_support).

namespace Seqeron.Genomics.Tests.Unit.Phylogenetics;

/// <summary>
/// Tests for PHYLO-BOOT-001: Phylogenetic Bootstrap Analysis (Felsenstein's bootstrap proportions).
/// Covers <see cref="PhylogeneticAnalyzer.Bootstrap"/>. Randomized resampling is made deterministic
/// via a fixed, documented seed (default 42; see Evidence Dataset 1).
/// </summary>
[TestFixture]
[Category("PHYLO-BOOT-001")]
public class PhylogeneticAnalyzer_Bootstrap_Tests
{
    // Fixed documented seed: makes the column-resampling reproducible (Evidence §Test Datasets).
    private const int Seed = 42;

    // Two well-separated groups: A=B (all A), C=D (all G). For any resampled multiset of these
    // columns, d(A,B)=d(C,D)=0 and the A/B-vs-C/D p-distances stay 1 (JC69 would be undefined), so every replicate
    // recovers the same {A,B},{C,D} topology (Evidence Dataset 1).
    private static Dictionary<string, string> TwoGroupAlignment() => new()
    {
        ["A"] = "AAAAAAAAAA",
        ["B"] = "AAAAAAAAAA",
        ["C"] = "GGGGGGGGGG",
        ["D"] = "GGGGGGGGGG",
    };

    #region Bootstrap — support values (M1, M2, M3, M6)

    [Test]
    [Description("M1: a clade recovered in every replicate has support exactly 1.0 (Felsenstein 1985: 100% -> P=1).")]
    public void Bootstrap_TwoSeparatedGroups_SupportIsExactlyOne()
    {
        // Arrange
        var sequences = TwoGroupAlignment();

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 100, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            treeMethod: PhylogeneticAnalyzer.TreeMethod.UPGMA, seed: Seed);

        // Assert — clade keys are sorted, '|'-joined leaf names (ordinal order).
        Assert.Multiple(() =>
        {
            Assert.That(support.ContainsKey("A|B"), Is.True, "Reference clade {A,B} must be scored.");
            Assert.That(support.ContainsKey("C|D"), Is.True, "Reference clade {C,D} must be scored.");
            Assert.That(support["A|B"], Is.EqualTo(1.0).Within(1e-10),
                "{A,B} is recovered in every replicate (distances invariant under column resampling).");
            Assert.That(support["C|D"], Is.EqualTo(1.0).Within(1e-10),
                "{C,D} is recovered in every replicate (distances invariant under column resampling).");
        });
    }

    [Test]
    [Description("M2 (INV-1): every reported support value lies in [0,1] (support = count/replicates).")]
    public void Bootstrap_MixedAlignment_AllSupportsInUnitInterval()
    {
        // Arrange — partly informative alignment so not every clade is 0 or 1.
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGTACGTAC",
            ["B"] = "ACGTACGTAA",
            ["C"] = "TGCATGCATG",
            ["D"] = "TGCATGCATT",
        };

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 50, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        // Assert
        Assert.That(support, Is.Not.Empty, "Reference tree must define at least one non-trivial clade.");
        Assert.That(support.Values, Has.All.InRange(0.0, 1.0),
            "Support is a proportion count/replicates, hence within [0,1] (INV-1).");
    }

    [Test]
    [Description("M3 (INV-2): every support value equals k/replicates for some integer k in [0, replicates].")]
    public void Bootstrap_KnownReplicateCount_SupportsAreQuantizedToCountOverReplicates()
    {
        // Arrange
        const int replicates = 20;
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGTACGTAC",
            ["B"] = "ACGTACGTAA",
            ["C"] = "TGCATGCATG",
            ["D"] = "TGCATGCATT",
        };

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: replicates, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        // Assert — value * replicates must be a non-negative integer not exceeding replicates.
        Assert.Multiple(() =>
        {
            foreach (var kvp in support)
            {
                double scaled = kvp.Value * replicates;
                double rounded = Math.Round(scaled);
                Assert.That(scaled, Is.EqualTo(rounded).Within(1e-9),
                    $"Support for {kvp.Key} must be an integer count over {replicates} replicates (INV-2).");
                Assert.That(rounded, Is.InRange(0.0, replicates),
                    $"Count for {kvp.Key} must be within [0,{replicates}].");
            }
        });
    }

    // Four identical taxa: every distance is 0, so each replicate UPGMA tree is the caterpillar
    // (((x1,x2),x3),x4) of that replicate's taxon order. With a random order (ape boot.phylo
    // jumble = TRUE) the reference clade {A,B} appears with probability 1/C(4,2) = 1/6 and {A,B,C}
    // with 1/C(4,3) = 1/4. ape 5.7.1 (6000 replicates, hclust "average"): 0.165 and 0.246.
    private static Dictionary<string, string> FourIdentical() => new()
    {
        ["A"] = "ACGT",
        ["B"] = "ACGT",
        ["C"] = "ACGT",
        ["D"] = "ACGT",
    };

    [Test]
    [Description("M6: branches the data do not resolve get the support of random tie-breaking, not 1.0 (ape jumble).")]
    public void Bootstrap_AllIdenticalSequences_UnresolvedCladesAreNotFullySupported()
    {
        var support = PhylogeneticAnalyzer.Bootstrap(
            FourIdentical(), replicates: 6000, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        Assert.Multiple(() =>
        {
            Assert.That(support.Keys, Is.EquivalentTo(new[] { "A|B", "A|B|C" }));
            Assert.That(support["A|B"], Is.EqualTo(1.0 / 6).Within(0.02));
            Assert.That(support["A|B|C"], Is.EqualTo(1.0 / 4).Within(0.02));
        });
    }

    [Test]
    [Description("M6b: with jumble = false (ape jumble = FALSE) ties follow the input order in every replicate.")]
    public void Bootstrap_AllIdenticalSequences_WithoutJumble_ReproducesInputOrderTies()
    {
        var support = PhylogeneticAnalyzer.Bootstrap(
            FourIdentical(), replicates: 30, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            seed: Seed, jumble: false);

        Assert.That(support.Values, Has.All.EqualTo(1.0));
    }

    [Test]
    [Description("M7 (N-ary NJ): NeighborJoining infers an UNROOTED tree whose centre is a trifurcation (Saitou & Nei 1987). For the 4-taxon two-group dataset the NJ root is the trifurcation ((A,B),C,D): {A,B} is the single non-trivial rooted CLADE (recovered in every replicate, support 1.0), while {C,D} sits across the unrooted trifurcation and is therefore NOT a rooted clade. The bootstrap proportion procedure is tree-method-agnostic (Felsenstein 1985).")]
    public void Bootstrap_NeighborJoining_TwoSeparatedGroups_SupportIsExactlyOne()
    {
        // Arrange — same two-group dataset, exercising the NeighborJoining branch.
        // d(A,B)=d(C,D)=0; the cross p-distances are 1, so every NJ replicate recovers the
        // same unrooted topology ((A,B),C,D). Hand-derived: with the N-ary model NJ stops at three
        // OTUs {AB, C, D} and connects them to one central node — a trifurcation, NOT a binary root.
        // Under a rooted-clade reading the only non-trivial clade is {A,B}; C and D hang directly off
        // the trifurcation so no internal node groups exactly {C,D}.
        var sequences = TwoGroupAlignment();

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 50, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            treeMethod: PhylogeneticAnalyzer.TreeMethod.NeighborJoining, seed: Seed);

        // Assert
        Assert.Multiple(() =>
        {
            // Exactly one non-trivial clade for the trifurcating root.
            Assert.That(support.Keys, Is.EquivalentTo(new[] { "A|B" }),
                "NJ trifurcation ((A,B),C,D) has exactly one non-trivial rooted clade: {A,B}.");
            Assert.That(support["A|B"], Is.EqualTo(1.0).Within(1e-10),
                "{A,B} is recovered in every NJ replicate (distances invariant under column resampling).");
            Assert.That(support.ContainsKey("C|D"), Is.False,
                "{C,D} crosses the unrooted NJ trifurcation, so it is not a rooted clade.");
        });
    }

    [Test]
    [Description("M8 (N-ary clade collection): a trifurcating NJ root whose THIRD child is itself an " +
        "internal clade must have that clade scored. Six taxa in three well-separated pairs give the " +
        "unrooted NJ tree ((A,B),(C,D),(E,F)) (Saitou & Nei 1987): a single central node with three " +
        "internal children. Felsenstein's procedure scores every non-trivial reference clade, so all " +
        "three pair-clades {A,B},{C,D},{E,F} are reported with support 1.0 (distances invariant under " +
        "column resampling). This test fails if clade collection visits only the first two children " +
        "of the trifurcation (the third-child clade {E,F} would be lost and a spurious {A,B,C,D} would " +
        "appear), so it directly guards the N-ary refactor's all-children traversal.")]
    public void Bootstrap_NeighborJoining_TrifurcationWithThreeInternalChildren_AllCladesScored()
    {
        // Arrange - three pairs; every between-pair column differs, so all cross p-distances are 1 and
        // d(A,B)=d(C,D)=0 < d(E,F)=0.5 (a fraction of 16 columns). NJ therefore joins {A,B} and {C,D}
        // first; at four OTUs the two complementary joins tie (Q(E,F) = Q(AB,CD), inherent to NJ) and
        // the first pair in input order, {E,F}, is taken, leaving the trifurcation of the three pairs.
        // Hand-derived non-trivial rooted clades: {A,B}, {C,D}, {E,F} - one per child of the centre.
        var sequences = new Dictionary<string, string>
        {
            ["E"] = "CCCCCCCCCCCCCCCC",
            ["F"] = "CCCCCCCCTTTTTTTT",
            ["A"] = "AAAAAAAAAAAAAAAA",
            ["B"] = "AAAAAAAAAAAAAAAA",
            ["C"] = "GGGGGGGGGGGGGGGG",
            ["D"] = "GGGGGGGGGGGGGGGG",
        };

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 50, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            treeMethod: PhylogeneticAnalyzer.TreeMethod.NeighborJoining, seed: Seed);

        // Assert — exactly the three pair-clades, each at full support; no spurious union clade.
        Assert.Multiple(() =>
        {
            Assert.That(support.Keys, Is.EquivalentTo(new[] { "A|B", "C|D", "E|F" }),
                "Trifurcation ((A,B),(C,D),(E,F)) has exactly three non-trivial rooted clades, one " +
                "per child of the central node; all three children must be visited during collection.");
            Assert.That(support["A|B"], Is.EqualTo(1.0).Within(1e-10), "{A,B} recovered every replicate.");
            Assert.That(support["C|D"], Is.EqualTo(1.0).Within(1e-10), "{C,D} recovered every replicate.");
            Assert.That(support["E|F"], Is.EqualTo(1.0).Within(1e-10),
                "{E,F} is the THIRD child's clade; full support proves it is collected, not dropped.");
            Assert.That(support.ContainsKey("A|B|C|D"), Is.False,
                "No spurious union clade: collection must not stop after the first two children.");
        });
    }

    #endregion

    #region Bootstrap — unrooted splits, keys, ape reference values

    [Test]
    [Description("R1: Neighbor-Joining is unrooted, so splits are counted (ape boot.phylo rooted = FALSE: 1.0). " +
        "Counting rooted clades gave 0.79, because a replicate drawn as (A,B,(C,D)) has no {A,B} clade.")]
    public void Bootstrap_NeighborJoining_CountsSplitsNotRootedClades([Values] bool reversed)
    {
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "AAGCTCCTAGAAATGGCGGTTAATTACGGTGGGCTTTAGGCTGCCGGCACGCCACAGATCTGAAACGCTCTAAAATCTTCCCACCCCCGTTTAATGTCCAACCCGCAAACTAATTGTGTGTAGAAAAACCATGTTATGTACAGAAGGAAGCATGCGGGCGATTTCTGCATCCGTCGTGCCCTAGTTGTGCCGCCCCCGTC",
            ["B"] = "AACGTCCTAGAAATGGCGGGTAACTACGTTGGGCTTTAGGCTGCCGGGACGACACAGGTCTGAAACGCTCTGAAATCTTCCCACCGCTGTTTAATGTCCAAGCCGCAACCGAATTTTATGTTGAAAAACAAGACTATGTACAGAAGGAAGAATGAAGCCGATGTCTGCTTCCGTCGTGCCCTAGTTCTGCCGCCTCCGTC",
            ["C"] = "CACTGCCTAGAACTGGCGTGTACCTATCTGGGGATTTAGGCTGCCGGCGCAACGGATATCGAATACGCTTTAGGCTTTTACCACCTCAGTTTAATATCCAACCCGCTACCTAATTTGGTGTGGAACGGCAATCTTATGTACAGAGGGAAGAAGGAGGCCGATTACTGCGTCCGCCGTGACCTATTTCTGCCGAATCCATC",
            ["D"] = "ACCTGCCTAGAACTGGCGGGGACCTATCTTGGGATTTACCCCGCCGGCTCGACGCATATCGAAAACGCTTTAGGCCCTTACCACCTCAGTGTACTATCGAACCCGCTACCTAATACGGTGTGGAAAGGCAATCTCATGTACAGAACGAAGAAGGAGGCCGATTACTGCCTCCGTCGTGACCTAGTTCTGCCGACTCCCTC",
        };
        if (reversed)
            sequences = sequences.Reverse().ToDictionary(kv => kv.Key, kv => kv.Value);

        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 2000, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            treeMethod: PhylogeneticAnalyzer.TreeMethod.NeighborJoining, seed: Seed);

        // The one internal split AB|CD, keyed by the side below the reference tree's internal node.
        Assert.That(support.Values, Is.EqualTo(new[] { 1.0 }));
        Assert.That(support.Keys.Single(), Is.AnyOf("A|B", "C|D"));
    }

    // ape 5.7.1 boot.phylo(B = 100000, jumble = TRUE), dist.dna(model = "raw"):
    // nj, rooted = FALSE; hclust "average" (UPGMA), rooted = TRUE.
    [TestCase(PhylogeneticAnalyzer.TreeMethod.NeighborJoining,
        new[] { "t4|t6", "t1|t2|t3", "t1|t2", "t0|t5" }, new[] { 0.861, 0.998, 0.951, 1.000 })]
    [TestCase(PhylogeneticAnalyzer.TreeMethod.UPGMA,
        new[] { "t1|t2|t3", "t0|t4|t5|t6", "t4|t6", "t0|t5", "t1|t2" }, new[] { 0.904, 0.555, 0.932, 0.937, 0.680 })]
    public void Bootstrap_MatchesApeBootPhylo(
        PhylogeneticAnalyzer.TreeMethod method, string[] clades, double[] apeSupport)
    {
        var sequences = new Dictionary<string, string>
        {
            ["t0"] = "ATTCCGGGGTCAGGAGCACACTACGAGTATTCAGCAGTTTTACTGAACAGCGGCGAACGAAGATAACAAAGTCGTCCCTA",
            ["t1"] = "ACCCCGGGATCATGCGGACTCTAGGAGTGATCCGCAGTTTTACTGGTAAGCGGCGGGAGAAGTCAATACAATCGTCACTA",
            ["t2"] = "AGCTCGGGATCATGCGGACTCTAGGAGTGATCCGCAGTATTACTGGTATGCGGCGGGCGAAGTCAATACAATCGACCCTA",
            ["t3"] = "AGCCCTGGGTAATGCGGACTCTAGGAGTGATCCGCAGTTTTACTGGAAAGCGGCGAGCGGAGTCAATACAATCGTCCCTA",
            ["t4"] = "AGTCCGGGGTCAGGCGGACTCTACGAGTGTTCCGCAGTTATACTGGAAAGCAGCGAACGAAGACAAAACAAACTTCGCTC",
            ["t5"] = "AGTCCGGGGTCAGGAGGACACTACGAGTATTCCGAAGTTTTACTGAAAATCGGCGAACGAAGAGAACAAAATCGTCCCTA",
            ["t6"] = "AGTCCGGGGTCAGGCGGACTCTACGAGTGTTACGCGGTTTTACTGGAAAGCGGCGAACGAAGACAATACAAACGTCGCTA",
        };

        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 20000, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance,
            treeMethod: method, seed: Seed);

        Assert.That(support.Keys, Is.EquivalentTo(clades));
        Assert.Multiple(() =>
        {
            // Monte-Carlo tolerance (NJ ties are also broken differently by the two programs).
            for (int i = 0; i < clades.Length; i++)
                Assert.That(support[clades[i]], Is.EqualTo(apeSupport[i]).Within(0.015), clades[i]);
        });
    }

    [Test]
    [Description("R2: taxon names containing '|' must not merge different clades into one key.")]
    public void Bootstrap_NamesContainingSeparator_KeepDistinctKeys()
    {
        var sequences = new Dictionary<string, string>
        {
            ["a"] = "AAAAAAAA",
            ["b|c"] = "AAAAAAAA",
            ["a|b"] = "GGGGGGGG",
            ["c"] = "GGGGGGGG",
        };

        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 10, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        Assert.That(support.Keys, Is.EquivalentTo(new[] { "a|'b|c'", "'a|b'|c" }));
        Assert.That(support.Values, Has.All.EqualTo(1.0));
    }

    [Test]
    [Description("R3: clade keys are in ordinal order, independent of the current culture.")]
    [SetCulture("en-US")]
    public void Bootstrap_CladeKeys_AreOrdinallySorted()
    {
        var sequences = new Dictionary<string, string>
        {
            ["a"] = "AAAAAAAA",
            ["B"] = "AAAAAAAA",
            ["c"] = "GGGGGGGG",
            ["d"] = "GGGGGGGG",
        };

        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 10, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        Assert.That(support.Keys, Is.EquivalentTo(new[] { "B|a", "c|d" }));
    }

    [Test]
    public void Bootstrap_NullSequenceValue_Throws()
    {
        var sequences = new Dictionary<string, string> { ["A"] = "ACGT", ["B"] = null! };
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(sequences));
    }

    #endregion

    #region Bootstrap — structure and determinism (M4, M5, S4)

    [Test]
    [Description("M4 (INV-3): result keys equal exactly the non-trivial clades of the reference tree.")]
    public void Bootstrap_ResultKeys_MatchReferenceTreeNonTrivialClades()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "AAAAAAAAAA",
            ["B"] = "AAAAAAAAAA",
            ["C"] = "GGGGGGGGGG",
            ["D"] = "GGGGGGGGGG",
        };

        // Act
        var support = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 10, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        // Reference (original-data) tree's non-trivial clades, computed the same way Bootstrap does.
        var refTree = PhylogeneticAnalyzer.BuildTree(sequences, PhylogeneticAnalyzer.DistanceMethod.PDistance);
        var expectedClades = NonTrivialCladeKeys(refTree.Root);

        // Assert
        Assert.That(support.Keys.OrderBy(k => k), Is.EqualTo(expectedClades.OrderBy(k => k)),
            "Bootstrap scores exactly the non-trivial clades of the reference tree (INV-3).");
    }

    [Test]
    [Description("M5 (INV-4): identical inputs and seed produce identical results across runs.")]
    public void Bootstrap_SameSeed_IsDeterministic()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGTACGTAC",
            ["B"] = "ACGTACGTAA",
            ["C"] = "TGCATGCATG",
            ["D"] = "TGCATGCATT",
        };

        // Act
        var first = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 25, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);
        var second = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: 25, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: Seed);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(second.Keys.OrderBy(k => k), Is.EqualTo(first.Keys.OrderBy(k => k)),
                "Same seed must yield the same clade keys (INV-4).");
            foreach (var key in first.Keys)
                Assert.That(second[key], Is.EqualTo(first[key]).Within(1e-12),
                    $"Same seed must yield identical support for {key} (INV-4).");
        });
    }

    [Test]
    [Description("S4: different seeds may differ but every result still satisfies the [0,1] / quantization invariants.")]
    public void Bootstrap_DifferentSeeds_RemainValidProportions()
    {
        // Arrange
        const int replicates = 40;
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGTACGTAC",
            ["B"] = "ACGTTCGTAA",
            ["C"] = "TGCATGCATG",
            ["D"] = "TGCATCCATT",
        };

        // Act
        var s1 = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: replicates, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: 1);
        var s7 = PhylogeneticAnalyzer.Bootstrap(
            sequences, replicates: replicates, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: 7);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(s1.Values, Has.All.InRange(0.0, 1.0), "Seed 1 results must be valid proportions.");
            Assert.That(s7.Values, Has.All.InRange(0.0, 1.0), "Seed 7 results must be valid proportions.");
        });
    }

    #endregion

    #region Bootstrap — input validation (S1, S2, S3)

    [Test]
    [Description("S1: null sequences throw ArgumentNullException.")]
    public void Bootstrap_NullSequences_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => PhylogeneticAnalyzer.Bootstrap(null!),
            "Null input is invalid.");
    }

    [Test]
    [Description("S2: fewer than 2 sequences throw ArgumentException (a tree needs >=2 taxa).")]
    public void Bootstrap_SingleSequence_Throws()
    {
        var sequences = new Dictionary<string, string> { ["A"] = "ACGT" };
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(sequences),
            "At least 2 sequences are required to build a tree.");
    }

    [Test]
    [Description("S3: replicates < 1 throws ArgumentException (the denominator must be >=1).")]
    public void Bootstrap_ZeroReplicates_Throws()
    {
        var sequences = TwoGroupAlignment();
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(sequences, replicates: 0),
            "At least 1 replicate is required.");
    }

    [Test]
    [Description("S3b: negative replicates throw ArgumentException (boundary below the >=1 contract).")]
    public void Bootstrap_NegativeReplicates_Throws()
    {
        var sequences = TwoGroupAlignment();
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(sequences, replicates: -5),
            "A negative replicate count is invalid (denominator must be >=1).");
    }

    [Test]
    [Description("S5: unequal-length sequences throw ArgumentException (bootstrap resamples columns of an alignment; Felsenstein 1985 requires aligned characters). Contract: surfaces from BuildTree.")]
    public void Bootstrap_UnequalLengthSequences_Throws()
    {
        // Bootstrap resamples alignment columns; sequences of different lengths are not an alignment.
        var sequences = new Dictionary<string, string> { ["A"] = "ACGT", ["B"] = "ACG" };
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(sequences, replicates: 10),
            "Sequences must be aligned (equal length) to resample columns.");
    }

    #endregion

    #region Helpers

    // Mirrors the Bootstrap clade keys of a rooted tree: non-trivial clade = sorted '|'-joined
    // leaf names of a subtree with >1 and < all leaves.
    private static HashSet<string> NonTrivialCladeKeys(PhylogeneticAnalyzer.PhyloNode root)
    {
        var clades = new HashSet<string>();
        int total = PhylogeneticAnalyzer.GetLeaves(root).Count();
        Collect(root, clades, total);
        return clades;

        static List<string> Collect(PhylogeneticAnalyzer.PhyloNode? node, HashSet<string> acc, int total)
        {
            if (node == null) return new List<string>();
            if (node.IsLeaf) return new List<string> { node.Name };
            var taxa = Collect(node.Left, acc, total)
                .Concat(Collect(node.Right, acc, total))
                .OrderBy(n => n, StringComparer.Ordinal).ToList();
            if (taxa.Count > 1 && taxa.Count < total)
                acc.Add(string.Join("|", taxa));
            return taxa;
        }
    }

    #endregion

    #region WP6: block (codon) bootstrap

    private static Dictionary<string, string> CodonSet(params string[] rows) =>
        rows.Select((r, i) => (Name: "ABCDE"[i].ToString(), Seq: r.ToUpperInvariant()))
            .ToDictionary(x => x.Name, x => x.Seq);

    private static readonly string[] CodonSet3 =
    {
        "gcgtggaggatgaaaggcaatctaactggggtgaag", "gcgtggggtatgctacccaatctagcgcttgtgaag",
        "gcgtggcgctagctaggcaggcaaactactgtgaag", "gcgtggtcattgtgaggcaattgcactcttgtgaag",
        "gcgctctcattgtgcggcaatctaactcgggtgaag"
    };

    private static readonly string[] CodonSet4 =
    {
        "gcattcagaaaagtcacccacctcaggctcccgcgc", "gcattcctcaaagtcggccacctccaactccttcgc",
        "ctcttcgtaaaagtcacccaactcgaaagccttcgc", "ctcttctgtactgtcatacacctcgaactcctttcc",
        "ctcatttgttctgtcacctacctcaatctccttcgc"
    };

    // Oracle: ape 5.7.1 boot.phylo(tree, x, FUN, B = 100000, block = 1 | 3), FUN = nj(dist.dna(z, "raw")) or
    // as.phylo(hclust(dist.dna(z, "raw"), "average")); values are BP / B (Monte Carlo sd ~0.0015).
    [TestCase(3, PhylogeneticAnalyzer.TreeMethod.NeighborJoining, 1, "B|C=0.56538;D|E=0.80735")]
    [TestCase(3, PhylogeneticAnalyzer.TreeMethod.NeighborJoining, 3, "B|C=0.48467;D|E=0.71387")]
    [TestCase(3, PhylogeneticAnalyzer.TreeMethod.UPGMA, 1, "D|E=0.65047;A|B|C=0.297;A|B=0.33899")]
    [TestCase(3, PhylogeneticAnalyzer.TreeMethod.UPGMA, 3, "D|E=0.53543;A|B|C=0.26227;A|B=0.28619")]
    [TestCase(4, PhylogeneticAnalyzer.TreeMethod.NeighborJoining, 1, "C|D|E=0.76832;D|E=0.91623")]
    [TestCase(4, PhylogeneticAnalyzer.TreeMethod.NeighborJoining, 3, "C|D|E=0.6142;D|E=0.78181")]
    [TestCase(4, PhylogeneticAnalyzer.TreeMethod.UPGMA, 1, "D|E=0.68999;A|B|C=0.47986;A|B=0.59241")]
    [TestCase(4, PhylogeneticAnalyzer.TreeMethod.UPGMA, 3, "D|E=0.5606;A|B|C=0.38735;A|B=0.51373")]
    public void Bootstrap_BlockSize_MatchesApeBootPhylo(
        int set, PhylogeneticAnalyzer.TreeMethod method, int blockSize, string expected)
    {
        var support = PhylogeneticAnalyzer.Bootstrap(
            CodonSet(set == 3 ? CodonSet3 : CodonSet4), 100000,
            PhylogeneticAnalyzer.DistanceMethod.PDistance, method, blockSize: blockSize);

        var reference = expected.Split(';').Select(x => x.Split('='))
            .ToDictionary(x => x[0], x => double.Parse(x[1], System.Globalization.CultureInfo.InvariantCulture));

        // For NJ a split is keyed by the leaf set below the node of the reference tree, which depends on
        // where the unrooted tree is drawn from: accept the complement.
        double Lookup(string key) => support.TryGetValue(key, out var v)
            ? v
            : support[string.Join("|", "ABCDE".Select(c => c.ToString()).Except(key.Split('|')))];

        Assert.That(support, Has.Count.EqualTo(reference.Count));
        foreach (var (key, value) in reference)
            Assert.That(Lookup(key), Is.EqualTo(value).Within(0.008), key);
    }

    [Test]
    public void Bootstrap_BlockSize_InvalidValuesThrow()
    {
        var set = CodonSet(CodonSet3);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => PhylogeneticAnalyzer.Bootstrap(set, 10, blockSize: 0));
            Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.Bootstrap(set, 10, blockSize: 5));
        });
    }

    #endregion

    #region WP7: transfer bootstrap expectation (Lemoine et al. 2018)

    private const PhylogeneticAnalyzer.BootstrapSupportType Tbe =
        PhylogeneticAnalyzer.BootstrapSupportType.TransferBootstrapExpectation;

    // Oracle: booster -a tbe (github.com/evolbioinfo/booster, built from source) on the same reference and
    // replicate trees; booster prints 6 decimals. The C# code agreed on all 5497 branches of 300 random cases.
    [Test]
    public void TransferBootstrapSupport_MatchesBooster()
    {
        var reference = PhylogeneticAnalyzer.ParseNewick(
            "(t3,((t10,t8),(t11,(t1,(t9,t5)))),((t6,(t7,t2)),t4));");
        var replicates = new[]
        {
            "(((t2,t8),(t4,(t11,(t9,t5)))),t3,((t6,(t7,t1)),t10));",
            "(t2,((t8,t9),(t11,(t1,(t4,t5)))),((t6,(t7,t3)),t10));",
            "(((t6,(t7,t2)),t4),((t10,t8),(t11,(t1,(t9,t5)))),t3);",
            "(((t11,t10),(t9,(t1,(t2,t6)))),((t7,(t8,t5)),t4),t3);",
            "((t1,(t7,(t2,t9))),((t5,t4),((t8,t10),t11)),(t3,t6));",
            "(((t6,t8),(t10,(t4,(t9,t5)))),((t3,(t7,t2)),t11),t1);",
            "(t2,(t3,((t7,t9),((t6,t4),(t10,(t5,t8))))),(t11,t1));",
            "(((t6,(t7,t2)),t4),t3,((t10,t8),(t11,(t1,(t9,t5)))));"
        }.Select(PhylogeneticAnalyzer.ParseNewick);

        var support = PhylogeneticAnalyzer.TransferBootstrapSupport(reference, replicates);

        var booster = new Dictionary<string, double>
        {
            ["t10|t8"] = 0.375000,
            ["t5|t9"] = 0.500000,
            ["t1|t5|t9"] = 0.375000,
            ["t1|t11|t5|t9"] = 0.458333,
            ["t1|t10|t11|t5|t8|t9"] = 0.500000,
            ["t2|t7"] = 0.375000,
            ["t2|t6|t7"] = 0.375000,
            ["t2|t4|t6|t7"] = 0.375000,
        };
        Assert.That(support.Keys, Is.EquivalentTo(booster.Keys));
        foreach (var (key, value) in booster)
            Assert.That(support[key], Is.EqualTo(value).Within(1e-6), key);
    }

    [Test]
    public void TransferBootstrapSupport_RootedReference_BothRootBranchesMatchBooster()
    {
        // booster -a tbe (upstream master) keeps the root of a rooted reference tree: it prints a value on
        // each of the two branches below the root (one unrooted split), and both are 0.75 here.
        var reference = PhylogeneticAnalyzer.ParseNewick("(((A,B),C),(D,(E,F)));");
        var replicates = new[] { "(((A,B),D),(C,(E,F)));", "(((A,C),B),(D,(E,F)));" }
            .Select(PhylogeneticAnalyzer.ParseNewick)
            .ToList();

        var support = PhylogeneticAnalyzer.TransferBootstrapSupport(reference, replicates);

        Assert.Multiple(() =>
        {
            Assert.That(support.Keys, Is.EquivalentTo(new[] { "A|B", "A|B|C", "D|E|F", "E|F" }));
            Assert.That(support["A|B"], Is.EqualTo(0.5).Within(1e-12));
            Assert.That(support["A|B|C"], Is.EqualTo(0.75).Within(1e-12));
            Assert.That(support["D|E|F"], Is.EqualTo(0.75).Within(1e-12));
            Assert.That(support["E|F"], Is.EqualTo(1.0).Within(1e-12));
        });
    }

    [Test]
    public void TransferBootstrapSupport_IdenticalReplicates_IsOne_AndInvalidInputThrows()
    {
        var tree = PhylogeneticAnalyzer.ParseNewick("((A,B),(C,D),(E,F));");
        var support = PhylogeneticAnalyzer.TransferBootstrapSupport(tree, new[] { tree, tree });

        Assert.Multiple(() =>
        {
            Assert.That(support.Keys, Is.EquivalentTo(new[] { "A|B", "C|D", "E|F" }));
            Assert.That(support.Values, Is.All.EqualTo(1.0));
            Assert.Throws<ArgumentException>(() =>
                PhylogeneticAnalyzer.TransferBootstrapSupport(tree, Array.Empty<PhylogeneticAnalyzer.PhyloNode>()));
            Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.TransferBootstrapSupport(
                tree, new[] { PhylogeneticAnalyzer.ParseNewick("((A,B),(C,D),(E,G));") }));
            Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.TransferBootstrapSupport(
                tree, new[] { PhylogeneticAnalyzer.ParseNewick("((A,B),(C,D),E);") }));
            Assert.Throws<ArgumentNullException>(() => PhylogeneticAnalyzer.TransferBootstrapSupport(tree, null!));
        });
    }

    // Same seed, same replicate trees: the transfer distance is 0 exactly when the branch is present and at
    // most p - 1, so TBE >= FBP on every branch with p >= 2.
    [TestCase(PhylogeneticAnalyzer.TreeMethod.NeighborJoining)]
    [TestCase(PhylogeneticAnalyzer.TreeMethod.UPGMA)]
    public void Bootstrap_TransferSupport_IsAtLeastFelsenstein(PhylogeneticAnalyzer.TreeMethod method)
    {
        var set = CodonSet(CodonSet4);
        var fbp = PhylogeneticAnalyzer.Bootstrap(set, 500, PhylogeneticAnalyzer.DistanceMethod.PDistance, method);
        var tbe = PhylogeneticAnalyzer.Bootstrap(
            set, 500, PhylogeneticAnalyzer.DistanceMethod.PDistance, method, supportType: Tbe);

        Assert.That(tbe, Is.Not.Empty);
        foreach (var (key, value) in tbe)
        {
            // With 5 taxa every scored branch has p = 2, where the split is either found (distance 0) or at
            // distance 1: TBE equals the split-based FBP of NJ. UPGMA's FBP counts rooted clades, which a
            // replicate can miss although it has the split (drawn as the complementary clade), so only >=.
            if (method == PhylogeneticAnalyzer.TreeMethod.NeighborJoining)
                Assert.That(value, Is.EqualTo(fbp[key]).Within(1e-12), key);
            else
                Assert.That(value, Is.GreaterThanOrEqualTo(fbp[key]), key);
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => PhylogeneticAnalyzer.Bootstrap(
            set, 10, supportType: (PhylogeneticAnalyzer.BootstrapSupportType)9));
    }

    #endregion
}
