using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class ScaffoldContigsTests
{
    [Test]
    public void ScaffoldContigs_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AlignmentTools.ScaffoldContigs(
            new[] { "AAA", "GGG" }, new[] { new ContigLinkInput(0, 1, 3) }, "N"));
        // gapCharacter must be exactly one character.
        Assert.Throws<ArgumentException>(() => AlignmentTools.ScaffoldContigs(
            new[] { "AAA", "GGG" }, new[] { new ContigLinkInput(0, 1, 3) }, "NN"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ScaffoldContigs(
            new[] { "AAA", "GGG" }, new[] { new ContigLinkInput(0, 1, 3) }, ""));
    }

    [Test]
    public void ScaffoldContigs_Binding_InvokesSuccessfully()
    {
        // Link 0 -> 1 with gapSize 3 places contig[1] after contig[0] separated by 3 'N's:
        // "AAA" + "NNN" + "GGG".
        var r = AlignmentTools.ScaffoldContigs(
            new[] { "AAA", "GGG" }, new[] { new ContigLinkInput(0, 1, 3) }, "N");
        Assert.Multiple(() =>
        {
            Assert.That(r.Scaffolds, Has.Length.EqualTo(1));
            Assert.That(r.Scaffolds[0], Is.EqualTo("AAANNNGGG"));
        });
    }

    [Test]
    public void ScaffoldContigs_ChompTrailingN_RetriesTheOverlapLikeAbyss()
    {
        // ABySS MergeContigs (scaffold_chomp_oracle.py hand case): tail CCGGGGnn vs CCCCGGGG disagrees; chomping the two trailing
        // lower-case n makes the 8-base overlap agree -> AAAACCCCGGGGTTTT; chompTrailingN = false keeps the 100-N unknown gap.
        var contigs = new[] { "AAAACCCCGGGGnn", "CCCCGGGGTTTT" };
        var links = new[] { new ContigLinkInput(0, 1, -8) };

        Assert.That(AlignmentTools.ScaffoldContigs(contigs, links).Scaffolds[0], Is.EqualTo("AAAACCCCGGGGTTTT"));
        Assert.That(AlignmentTools.ScaffoldContigs(contigs, links, chompTrailingN: false).Scaffolds[0],
            Is.EqualTo("AAAACCCCGGGGnn" + new string('N', 100) + "CCCCGGGGTTTT"));
    }

    [Test]
    public void ScaffoldContigs_OrientationWeightAndOverlap_DelegateToGreedyScaffolder()
    {
        // Heavier 0→2 link wins over 0→1 (Huson et al. 2002 greedy); contig 2 reverse-complemented.
        var weighted = AlignmentTools.ScaffoldContigs(
            new[] { "AAAA", "CCCC", "GGTT" },
            new[] { new ContigLinkInput(0, 1, 2), new ContigLinkInput(0, 2, 3, Contig2Reversed: true, Weight: 4) });
        // A link into a lower-index contig is joined; a −3 agreeing overlap is collapsed.
        var overlap = AlignmentTools.ScaffoldContigs(
            new[] { "TACGGA", "ACGTAC" }, new[] { new ContigLinkInput(1, 0, -3) });
        Assert.Multiple(() =>
        {
            Assert.That(weighted.Scaffolds, Is.EqualTo(new[] { "AAAANNNAACC", "CCCC" }));
            Assert.That(overlap.Scaffolds, Is.EqualTo(new[] { "ACGTACGGA" }));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ScaffoldContigs(
                new[] { "AA", "CC" }, new[] { new ContigLinkInput(0, 1, 1, Weight: 0) }));
        });
    }

    [Test]
    public void ScaffoldContigs_UnknownGapLength_SetsUnknownGapSize()
    {
        // A5-4a: zero estimate = gap of unknown size: default 100 N (AGP v2.1), 1 N for ABySS/SSPACE.
        var contigs = new[] { "ACGTAC", "TTCGGA" };
        var links = new[] { new ContigLinkInput(0, 1, 0) };
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, links, "N").Scaffolds[0], Is.EqualTo("ACGTAC" + new string('N', 100) + "TTCGGA"));
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, links, "N", 1).Scaffolds[0], Is.EqualTo("ACGTACNTTCGGA"));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ScaffoldContigs(contigs, links, "N", 0));
        });
    }

    [Test]
    public void ScaffoldContigs_StdDevAndTransitiveReduction_DelegateToHusonAlgorithms()
    {
        // R1-WP15 (A5-1, A5-3); reference: tools/review/oracles/B10/scaffold_zipper_oracle.py.
        var contigs = new[] { "AAAAAAAAAA", "CCCCCCCCCC", "GGGGGGGGGG" };
        var zipper = new[] { new ContigLinkInput(0, 2, 30, Weight: 5), new ContigLinkInput(0, 1, 5, Weight: 3, StdDev: 1) };
        var noSigma = new[] { new ContigLinkInput(0, 2, 30, Weight: 5), new ContigLinkInput(0, 1, 5, Weight: 3) };
        var reducible = new[]
        {
            new ContigLinkInput(0, 1, 5), new ContigLinkInput(1, 2, 5), new ContigLinkInput(0, 2, 20, Weight: 9),
        };
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, zipper).Scaffolds,
                Is.EqualTo(new[] { "AAAAAAAAAA" + new string('N', 5) + "CCCCCCCCCC" + new string('N', 15) + "GGGGGGGGGG" }));
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, noSigma).Scaffolds.Length, Is.EqualTo(2));
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, reducible).Scaffolds.Length, Is.EqualTo(2));
            Assert.That(AlignmentTools.ScaffoldContigs(contigs, reducible, "N", 100, true).Scaffolds,
                Is.EqualTo(new[] { "AAAAAAAAAA" + new string('N', 5) + "CCCCCCCCCC" + new string('N', 5) + "GGGGGGGGGG" }));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ScaffoldContigs(
                contigs, new[] { new ContigLinkInput(0, 1, 5, StdDev: -1) }));
        });
    }

    [Test]
    public void ScaffoldContigs_CombinatorialConstraints_PlacesActiveContigByMateEdge()
    {
        // Huson §6 (R2-WP4, A19-15): the guide puts A (contig 2) before X0 (contig 0); a mate-edge X1 -> A says A follows X1.
        string x0 = "G" + new string('C', 20) + "T", x1 = "G" + new string('A', 20) + "T", a = "GACCGT";
        var links = new[]
        {
            new ContigLinkInput(0, 1, 20, Weight: 100),
            new ContigLinkInput(2, 0, 30, Weight: 50, StdDev: 40),
            new ContigLinkInput(1, 2, 10, Weight: 5),
        };
        var plain = AlignmentTools.ScaffoldContigs(new[] { x0, x1, a }, links, alignOverlaps: false).Scaffolds.Single();
        var moved = AlignmentTools.ScaffoldContigs(new[] { x0, x1, a }, links, alignOverlaps: false, combinatorialConstraints: true).Scaffolds.Single();
        Assert.That(plain, Does.StartWith(a));
        Assert.That(moved, Does.EndWith(a));
    }
}
