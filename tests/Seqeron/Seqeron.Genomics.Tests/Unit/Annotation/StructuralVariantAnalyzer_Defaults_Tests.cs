using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>Defaults of the SV methods (code review B21 WP8).</summary>
[TestFixture]
public class StructuralVariantAnalyzer_Defaults_Tests
{
    private static SplitRead Junction(int position, string id) =>
        new(id, "chr1", position, position, 20, "") { ClipSide = ClipSide.Right };

    [Test]
    public void ClusterSplitReads_DefaultTolerance_IsFiveBases()
    {
        var reads = new[] { Junction(100, "a"), Junction(100, "b"), Junction(105, "c"), Junction(111, "d"), Junction(111, "e") };

        var positions = ClusterSplitReads(reads).Select(b => (b.Position1, b.SupportingReads)).ToList();

        Assert.That(positions, Is.EqualTo(new[] { (102, 3), (111, 2) }));
    }

    // ClipCrop 0.1.7 cluster_breaks.js: Math.floor(sum / num + 0.5).
    [TestCase(1000, 1001, 1001)]
    [TestCase(1001, 1002, 1002)]
    public void ClusterSplitReads_MeanJunction_IsRoundedHalfUp(int first, int second, int expected)
    {
        var breakpoint = ClusterSplitReads(new[] { Junction(first, "a"), Junction(second, "b") }).Single();

        Assert.That(breakpoint.Position1, Is.EqualTo(expected));
    }

    [Test]
    public void FindSplitReads_DefaultMinClipLength_IsTwentyInclusive()
    {
        var alignments = new[]
        {
            ("clip19", "chr1", 100, "19S31M", "*"),
            ("clip20", "chr1", 100, "20S30M", "*"),
        };

        Assert.That(FindSplitReads(alignments).Select(r => r.ReadId), Is.EqualTo(new[] { "clip20" }));
    }

    [Test]
    public void FindDiscordantPairs_ConcordantLongInsertLibrary_IsNotFlaggedByDefault()
    {
        // Span 20000 inside 20000 ± 3·2000: concordant by the library cutoff.
        var pairs = new[] { ("p", "chr1", 1000, '+', "chr1", 21000, '-', 20000) };

        Assert.That(FindDiscordantPairs(pairs, 20000, 2000), Is.Empty);
        Assert.That(FindDiscordantPairs(pairs, 20000, 2000, maxInsertSize: 10000), Has.Exactly(1).Items);
    }

    [Test]
    public void ClusterDiscordantPairs_DefaultWindow_IsDerivedAsDetectSVs()
    {
        // 6 deletion pairs, anchors 120 nt apart; mean 400 → d = 400 (BreakDancer), so one region per side.
        var pairs = Enumerable.Range(0, 6)
            .Select(i => ($"p{i}", "chr1", 10_000 + 120 * i, '+', "chr1", 20_000 + 120 * i, '-', 10_000))
            .ToList();
        var signatures = FindDiscordantPairs(pairs).ToList();

        var byDefault = ClusterDiscordantPairs(signatures, coveredReferenceLength: 1_000_000).ToList();
        var detected = DetectSVs(pairs, minScore: -1, coveredReferenceLength: 1_000_000).ToList();

        Assert.That(byDefault.Select(v => (v.Start, v.End, v.SupportingReads)),
            Is.EqualTo(detected.Select(v => (v.Start, v.End, v.SupportingReads))));
        Assert.That(byDefault.Single().SupportingReads, Is.EqualTo(6));
        Assert.That(ClusterDiscordantPairs(signatures, clusterDistance: 100, coveredReferenceLength: 1_000_000), Is.Empty);
    }

    [Test]
    public void FilterSVs_DefaultMaxLength_KeepsChromosomeScaleEvents()
    {
        var variant = new StructuralVariant("sv1", "chr1", 1, 150_000_001, SVType.Deletion, 150_000_000, 50, 5, "");

        Assert.That(FilterSVs(new[] { variant }), Has.Exactly(1).Items);
        Assert.That(FilterSVs(new[] { variant }, maxLength: 100_000_000), Is.Empty);
    }

    [Test]
    public void FindMicrohomology_DefaultSearch_IsNotCappedAtTwenty()
    {
        const string homology = "ACGGTCATTGCAGGATCCAATGCTAAG"; // 27 nt
        var result = FindMicrohomology("TTTTTTTTTT" + homology, homology + "CCCCCCCCCC");

        Assert.That(result, Is.EqualTo((27, homology)));
    }
}
