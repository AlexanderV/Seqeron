// PHYLO-BOOT-001 — consensus trees, node depths, transfer bootstrap auxiliary outputs
// Evidence: docs/Evidence/PHYLO-BOOT-001-Evidence.md
// TestSpec: tests/TestSpecs/PHYLO-BOOT-001.md
// Sources: Margush & McMorris (1981) Bull Math Biol 43:239-244; ape 5.7.1 consensus(p=, rooted=);
//          PHYLIP 3.697 CONSENSE; Biopython 1.89 Bio.Phylo.Consensus and Tree.depths();
//          Lemoine et al. (2018) Nature 556:452-456 (booster -a tbe -S, built from the authors' source).

using static Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Phylogenetics;

/// <summary>
/// Reference values are the output of the named program on exactly these trees. Larger comparisons (3 x 300 random tree sets of
/// 4-14 taxa, binary and multifurcating, 1-20 trees, rooted and unrooted): <see cref="ConsensusTree"/> equals ape <c>consensus</c>
/// (strict, p = 0.5, 0.7, 0.8; 2400 consensus trees, split frequencies identical) and PHYLIP CONSENSE (strict, MR, MRe, 1800 trees; for
/// MRe ties between incompatible equally frequent clades are resolved by PHYLIP's hash order, there the result was checked to be a
/// valid greedy consensus), and Biopython strict/majority (rooted, 616 trees). <see cref="GetNodeDepths"/> equals <c>Tree.depths()</c>
/// on 2000 random trees (78,308 nodes). <see cref="TransferBootstrapStatistics"/> equals <c>booster -S</c> on 600 random tree sets
/// (11,731 branches, 14,382 taxon indices, 5,877 of them finite; maximum difference 5e-7 = the printed digits).
/// </summary>
[TestFixture]
[Category("PHYLO-BOOT-001")]
public class PhylogeneticAnalyzer_Consensus_Tests
{
    private static readonly string[] SetA =
    {
        "(((A,B),C),(D,(E,F)));", "(((A,B),C),((D,E),F));", "(((A,C),B),(D,(E,F)));", "(((A,C),B),((D,E),F));", "(((A,B),C),(D,(E,F)));"
    };

    private static readonly string[] SetB =
    {
        "(((A,B),C),(D,(E,F)));", "(((A,B),C),(D,(E,F)));", "(((A,B),D),(C,(E,F)));", "((A,C),B,(D,(E,F)));", "((A,E),(B,C),(D,F));"
    };

    private static IReadOnlyList<PhyloNode> Parse(string[] trees) => trees.Select(t => ParseNewick(t)).ToList();

    private static void AssertConsensus(string[] trees, ConsensusMethod method, double p, bool rooted,
        (string Clade, double Frequency)[] expected, string newick)
    {
        var result = ConsensusTree(Parse(trees), method, p, rooted);
        Assert.Multiple(() =>
        {
            Assert.That(result.Support.Keys, Is.EquivalentTo(expected.Select(e => e.Clade)));
            foreach (var (clade, frequency) in expected)
                Assert.That(result.Support[clade], Is.EqualTo(frequency).Within(1e-12), clade);
            Assert.That(ToNewick(result.Root, includeBranchLengths: false), Is.EqualTo(newick));
        });
    }

    [Test]
    [Description("ape consensus(p = 1 / 0.5 / 0.7, rooted = TRUE) on set A: clades AB and EF at 0.6, ABC and DEF in all trees.")]
    public void ConsensusTree_Rooted_SetA_MatchesApe()
    {
        AssertConsensus(SetA, ConsensusMethod.Strict, 0.5, true,
            new[] { ("A|B|C", 1.0), ("D|E|F", 1.0) }, "((A,B,C)1,(D,E,F)1);");
        AssertConsensus(SetA, ConsensusMethod.MajorityRule, 0.5, true,
            new[] { ("A|B", 0.6), ("E|F", 0.6), ("A|B|C", 1.0), ("D|E|F", 1.0) }, "(((A,B)0.6,C)1,(D,(E,F)0.6)1);");
        AssertConsensus(SetA, ConsensusMethod.MajorityRule, 0.7, true,
            new[] { ("A|B|C", 1.0), ("D|E|F", 1.0) }, "((A,B,C)1,(D,E,F)1);");
    }

    [Test]
    [Description("Unrooted (default): splits, rooted next to the first leaf; keys name the side without it (ape/CONSENSE).")]
    public void ConsensusTree_Unrooted_SetA_MatchesApe()
    {
        // ape: ((A,B,C),D,E,F) strict; (((A,B)0.6,C)1,(E,F)0.6,D) majority. The ABC|DEF split reads as D|E|F from leaf A.
        AssertConsensus(SetA, ConsensusMethod.Strict, 0.5, false,
            new[] { ("D|E|F", 1.0) }, "(A,B,C,(D,E,F)1);");
        AssertConsensus(SetA, ConsensusMethod.MajorityRule, 0.5, false,
            new[] { ("E|F", 0.6), ("D|E|F", 1.0), ("C|D|E|F", 0.6) }, "(A,B,(C,(D,(E,F)0.6)1)0.6);");
    }

    [Test]
    [Description("Set B (ape p = 1 / 0.5 / 0.7): strict is a star, majority keeps EF 0.8 and the 0.6 clades, p = 0.7 only EF.")]
    public void ConsensusTree_SetB_MatchesApe()
    {
        AssertConsensus(SetB, ConsensusMethod.Strict, 0.5, true, Array.Empty<(string, double)>(), "(A,B,C,D,E,F);");
        AssertConsensus(SetB, ConsensusMethod.MajorityRule, 0.5, true,
            new[] { ("E|F", 0.8), ("A|B", 0.6), ("D|E|F", 0.6) }, "((A,B)0.6,C,(D,(E,F)0.8)0.6);");
        AssertConsensus(SetB, ConsensusMethod.MajorityRule, 0.7, true,
            new[] { ("E|F", 0.8) }, "(A,B,C,D,(E,F)0.8);");
        AssertConsensus(SetB, ConsensusMethod.MajorityRule, 0.5, false,
            new[] { ("E|F", 0.8), ("D|E|F", 0.6), ("C|D|E|F", 0.6) }, "(A,B,(C,(D,(E,F)0.8)0.6)0.6);");
    }

    [Test]
    [Description("PHYLIP CONSENSE MRe: after the majority clades, ABC (0.4, compatible with all kept) is added; the rule is greedy.")]
    public void ConsensusTree_ExtendedMajorityRule_AddsCompatibleMinorityClade()
    {
        AssertConsensus(SetB, ConsensusMethod.ExtendedMajorityRule, 0.5, true,
            new[] { ("E|F", 0.8), ("A|B", 0.6), ("D|E|F", 0.6), ("A|B|C", 0.4) }, "(((A,B)0.6,C)0.4,(D,(E,F)0.8)0.6);");
        // Set A: the 0.4 clades AC and DE contradict AB and EF (0.6), so the extended and the plain majority rule agree.
        var plain = ConsensusTree(Parse(SetA), ConsensusMethod.MajorityRule, 0.5, true);
        var extended = ConsensusTree(Parse(SetA), ConsensusMethod.ExtendedMajorityRule, 0.5, true);
        Assert.That(extended.Support, Is.EquivalentTo(plain.Support));
    }

    [Test]
    [Description("Margush & McMorris: a clade in exactly half of the trees is not in the majority consensus (p = 0.5 means more than half; ape).")]
    public void ConsensusTree_ExactlyHalf_IsNotMajority_ButIsAtPointFive_WhenPIsAboveHalf()
    {
        var trees = Parse(new[] { "((A,B),(C,D));", "((A,B),(C,D));", "((A,C),(B,D));", "((A,C),(B,D));" });
        Assert.Multiple(() =>
        {
            Assert.That(ConsensusTree(trees, ConsensusMethod.MajorityRule, 0.5, true).Support, Is.Empty);
            Assert.That(ConsensusTree(trees, ConsensusMethod.MajorityRule, 0.55, true).Support, Is.Empty);
            Assert.That(ConsensusTree(trees, ConsensusMethod.MajorityRule, 1.0, true).Support, Is.Empty);
        });
    }

    [Test]
    public void ConsensusTree_SingleTree_ReturnsItsClades_AndInvalidInputThrows()
    {
        var single = ConsensusTree(Parse(new[] { "(((A,B),C),D);" }), ConsensusMethod.Strict, 0.5, true);
        Assert.That(single.Support.Keys, Is.EquivalentTo(new[] { "A|B", "A|B|C" }));

        Assert.Throws<ArgumentNullException>(() => ConsensusTree(null!));
        Assert.Throws<ArgumentException>(() => ConsensusTree(Array.Empty<PhyloNode>()));
        Assert.Throws<ArgumentException>(() => ConsensusTree(Parse(new[] { "((A,B),C);", "((A,B),D);" })));
        Assert.Throws<ArgumentException>(() => ConsensusTree(Parse(new[] { "((A,A),C);" })));
        Assert.Throws<ArgumentOutOfRangeException>(() => ConsensusTree(Parse(SetA), ConsensusMethod.MajorityRule, 0.4));
        Assert.Throws<ArgumentOutOfRangeException>(() => ConsensusTree(Parse(SetA), ConsensusMethod.MajorityRule, 1.1));
        Assert.Throws<ArgumentException>(() => ConsensusTree(Parse(SetA), ConsensusMethod.Strict, 0.7));
        Assert.Throws<ArgumentOutOfRangeException>(() => ConsensusTree(Parse(SetA), (ConsensusMethod)9));
    }

    [Test]
    [Description("Bio.Phylo Tree.depths(): root keeps its own length; unit_branch_lengths=True adds 1 per branch.")]
    public void GetNodeDepths_MatchesBiopython()
    {
        var root = ParseNewick("((A:1,B:2.5)X:0.5,(C:3,(D:1.25,E:0.75)Y:2)Z:1.5):0.25;");

        var lengths = GetNodeDepths(root);
        var units = GetNodeDepths(root, unitBranchLengths: true);
        Assert.Multiple(() =>
        {
            Assert.That(lengths.Select(d => d.Node.Name), Is.EqualTo(new[] { "", "X", "A", "B", "Z", "C", "Y", "D", "E" }));
            Assert.That(lengths.Select(d => d.Depth), Is.EqualTo(new[] { 0.25, 0.75, 1.75, 3.25, 1.75, 4.75, 3.75, 5.0, 4.5 }));
            Assert.That(units.Select(d => d.Depth), Is.EqualTo(new[] { 0.25, 1.25, 2.25, 2.25, 1.25, 2.25, 2.25, 3.25, 3.25 }));
            Assert.That(lengths.Select(d => d.ParentIndex), Is.EqualTo(new[] { -1, 0, 1, 1, 0, 4, 4, 6, 6 }));
            Assert.That(GetNodeDepths(null!), Is.Empty);
        });
    }

    [Test]
    public void GetNodeDepths_VeryDeepLadder_IsIterative()
    {
        PhyloNode node = new PhyloNode("leaf") { BranchLength = 1 };
        for (int i = 0; i < 200_000; i++)
            node = new PhyloNode { BranchLength = 1, Children = { node, new PhyloNode("x" + i) { BranchLength = 1 } } };

        var depths = GetNodeDepths(node, unitBranchLengths: true);
        Assert.That(depths.Max(d => d.Depth), Is.EqualTo(200_001)); // the root's own length 1 + 200,000 branches to the deepest leaf
    }

    private const string TbeReference = "(t3,(t0,t4),(((t6,t7),t2),(t1,(t5,t8))));";

    private static readonly string[] TbeReplicates =
    {
        "(t8,(t0,t7),(((t3,t4),t2),(t6,(t5,t1))));",
        "(t5,(t0,t3),(((t7,t6),t2),(t8,(t4,t1))));",
        "(t0,(t6,t4),(((t2,t7),t5),(t1,(t3,t8))));"
    };

    [Test]
    [Description("booster -a tbe -S -d 0.5 on these trees: MeanMinDist per branch (depth >= 2) and tIndex per taxon.")]
    public void TransferBootstrapStatistics_MatchesBooster()
    {
        var result = TransferBootstrapStatistics(ParseNewick(TbeReference), Parse(TbeReplicates), distanceCutoff: 0.5);

        // booster EdgeId -> Depth, MeanMinDist (sorted: depth, distance).
        var expected = new[] { (2, 1.0), (2, 1.0), (2, 2.0 / 3), (3, 4.0 / 3), (3, 1.0), (3, 5.0 / 3) }.OrderBy(e => e).ToList();
        var actual = result.Branches.Select(b => (b.Depth, Math.Round(b.AverageTransferDistance, 6))).OrderBy(e => e).ToList();
        Assert.That(actual, Is.EqualTo(expected.Select(e => (e.Item1, Math.Round(e.Item2, 6)))));

        var index = new Dictionary<string, double>
        {
            ["t3"] = 0, ["t0"] = 100.0 / 6, ["t4"] = 100.0 / 6, ["t6"] = 100.0 / 3, ["t7"] = 0, ["t2"] = 0, ["t1"] = 0, ["t5"] = 0, ["t8"] = 100.0 / 6
        };
        Assert.Multiple(() =>
        {
            foreach (var (taxon, value) in index)
                Assert.That(result.TransferIndex[taxon], Is.EqualTo(value).Within(1e-6), taxon);
            foreach (var b in result.Branches)
                Assert.That(b.Support, Is.EqualTo(1 - b.AverageTransferDistance / (b.Depth - 1)).Within(1e-12));
            // The statistics agree with the support map.
            var support = TransferBootstrapSupport(ParseNewick(TbeReference), Parse(TbeReplicates));
            foreach (var b in result.Branches)
                Assert.That(support[b.Clade], Is.EqualTo(b.Support).Within(1e-12));
        });
    }

    [Test]
    [Description("booster: no branch with p >= ceil(1/c + 1) in a replicate gives 0/0, a NaN transfer index.")]
    public void TransferBootstrapStatistics_NoCloseBranch_IsNaN_AndInvalidInputThrows()
    {
        var result = TransferBootstrapStatistics(ParseNewick(TbeReference), Parse(TbeReplicates)); // default c = 0.3 needs p >= 5
        Assert.That(result.TransferIndex.Values, Has.All.NaN);
        Assert.That(result.Branches, Has.Count.EqualTo(6));

        Assert.Throws<ArgumentOutOfRangeException>(() => TransferBootstrapStatistics(ParseNewick(TbeReference), Parse(TbeReplicates), 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => TransferBootstrapStatistics(ParseNewick(TbeReference), Parse(TbeReplicates), 1.5));
        Assert.Throws<ArgumentException>(() => TransferBootstrapStatistics(ParseNewick(TbeReference), Array.Empty<PhyloNode>()));
        Assert.Throws<ArgumentNullException>(() => TransferBootstrapStatistics(null!, Parse(TbeReplicates)));
    }

    [Test]
    public void ConsensusTree_POnlyJustAboveHalf_DropsSplitsFoundInExactlyHalfTheTrees()
    {
        // Two incompatible splits, each in 1 of 2 trees: neither is a majority for any p >= 0.5.
        var trees = new[] { PhylogeneticAnalyzer.ParseNewick("((A,B),C,D);"), PhylogeneticAnalyzer.ParseNewick("((A,C),B,D);") };
        var result = PhylogeneticAnalyzer.ConsensusTree(trees, PhylogeneticAnalyzer.ConsensusMethod.MajorityRule, 0.5000000001);
        Assert.That(result.Support, Is.Empty);
    }

    [Test]
    public void ConsensusTree_AndTransferSupport_RejectOutputsOverTheKeyBudget()
    {
        // Ladder with 6,000 leaves: the branch keys total about 1e8 characters.
        const int n = 6000;
        var newick = new System.Text.StringBuilder().Append('(', n - 1).Append("t0");
        for (int i = 1; i < n; i++)
            newick.Append(",t").Append(i).Append(')');
        var tree = PhylogeneticAnalyzer.ParseNewick(newick.Append(';').ToString());

        Assert.That(() => PhylogeneticAnalyzer.ConsensusTree(new[] { tree }, rooted: true), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => PhylogeneticAnalyzer.TransferBootstrapSupport(tree, new[] { tree }), NUnit.Framework.Throws.ArgumentException);
    }
}
