// ONCO-SV-001 — complex amplicons (gGnome amp).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Hadi et al. (2020) Cell 183:197-210; mskilab-org/gGnome @dc85a56 amp().
// Expected values follow the published decision tree; the original program gives the same calls on these graphs.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ClassifyAmplicons_Tests
{
    /// <summary>Two chromosomes at two copies, with a 200 kb amplicon on each (ploidy 2.05).</summary>
    private static readonly TotalCopyNumberSegment[] Genome =
    {
        new("1", 1, 100_000_000, 2),
        new("1", 100_000_001, 100_100_000, 20),
        new("1", 100_100_001, 100_190_000, 40),
        new("1", 100_190_001, 100_200_000, 40),
        new("1", 100_200_001, 200_000_000, 2),
        new("2", 1, 50_000_000, 2),
        new("2", 50_000_001, 50_200_000, 30),
        new("2", 50_200_001, 100_000_000, 2)
    };

    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2, double cn) => new(c1, p1, s1, c2, p2, s2, cn);

    /// <summary>Closes the amplicon of chromosome 1 into a circle.</summary>
    private static SomaticRearrangement Circle(double cn) => Sv("1", 100_200_000, '+', "1", 100_000_001, '-', cn);

    private static SomaticRearrangement Foldback(double cn) => Sv("1", 100_190_000, '+', "1", 100_200_000, '+', cn);

    private static AmpliconType? TypeOf(params SomaticRearrangement[] svs) => ClassifyAmplicons(Genome, svs).SingleOrDefault()?.Type;

    [Test]
    public void ClassifyAmplicons_Circle_IsDoubleMinute()
    {
        var amplicon = ClassifyAmplicons(Genome, new[] { Circle(18) }).Single();
        Assert.Multiple(() =>
        {
            Assert.That(amplicon.Type, Is.EqualTo(AmpliconType.DoubleMinute));
            Assert.That(amplicon.Segments, Is.EqualTo(Genome[1..4]));
            Assert.That(amplicon.Junctions, Is.EqualTo(new[] { 0 }));
            Assert.That((amplicon.FoldbackCopyNumber, amplicon.HighCopyJunctionCount, amplicon.MaxJunctionCopyNumber, amplicon.MaxCopyNumber),
                Is.EqualTo((0.0, 1, 18.0, 40)));
        });
    }

    // 2·jcn / 40 ≥ 0.5
    [TestCase(10, AmpliconType.BreakageFusionBridge)]
    [TestCase(9, AmpliconType.DoubleMinute)]
    public void ClassifyAmplicons_FoldbackFraction(double copies, AmpliconType expected)
        => Assert.That(TypeOf(Foldback(copies)), Is.EqualTo(expected));

    [TestCase(10, 25, 4, AmpliconType.Tyfonas)] // 26 high-copy junctions
    [TestCase(10, 24, 4, AmpliconType.BreakageFusionBridge)]
    [TestCase(10, 25, 3, AmpliconType.BreakageFusionBridge)] // copy number 3 is not high
    [TestCase(8, 30, 4, AmpliconType.ComplexDoubleMinute)] // 31 high-copy junctions
    [TestCase(8, 29, 4, AmpliconType.DoubleMinute)]
    public void ClassifyAmplicons_HighCopyJunctionCount(double foldbackCopies, int others, double copies, AmpliconType expected)
        => Assert.That(TypeOf(Enumerable.Repeat(Circle(copies), others).Prepend(Foldback(foldbackCopies)).ToArray()), Is.EqualTo(expected));

    [Test]
    public void ClassifyAmplicons_JunctionCopyThreshold()
        => Assert.That((TypeOf(Circle(8)), TypeOf(Circle(7)), TypeOf()), Is.EqualTo(((AmpliconType?)AmpliconType.DoubleMinute, (AmpliconType?)null, (AmpliconType?)null)));

    // Inversion-like junctions of 99,999 bp are fold-backs, of 100,000 bp are not.
    [TestCase(100_100_001, AmpliconType.BreakageFusionBridge)]
    [TestCase(100_100_000, AmpliconType.DoubleMinute)]
    public void ClassifyAmplicons_FoldbackSpan(long position, AmpliconType expected)
        => Assert.That(TypeOf(Sv("1", position, '+', "1", 100_200_000, '+', 18)), Is.EqualTo(expected));

    [TestCase(100_190_001, '-', false)] // 9,999 bp, duplication-like
    [TestCase(100_190_000, '-', true)] // 10,000 bp
    [TestCase(100_190_001, '+', true)] // small, but inversion-like
    public void ClassifyAmplicons_TinyJunctions_AreIgnored(long position, char strand, bool counted)
        => Assert.That(TypeOf(Sv("1", position, strand, "1", 100_200_000, '+', 18)), counted ? Is.Not.Null : Is.Null);

    [Test]
    public void ClassifyAmplicons_JunctionsConnectSegments()
    {
        var link = Sv("1", 100_200_000, '+', "2", 50_000_001, '-', 12);
        var toUnamplified = Sv("2", 50_200_000, '+', "2", 90_000_000, '-', 9);
        var joined = ClassifyAmplicons(Genome, new[] { toUnamplified, link }).Single();
        var separate = ClassifyAmplicons(Genome, new[] { toUnamplified, Circle(18) });
        Assert.Multiple(() =>
        {
            Assert.That(joined.Segments, Is.EqualTo(Genome[1..4].Append(Genome[6])));
            Assert.That(joined.Junctions, Is.EqualTo(new[] { 0, 1 }), "one end in the amplicon is enough");
            Assert.That(separate.Select(a => a.Junctions.Single()), Is.EqualTo(new[] { 1, 0 }), "genome order");
        });
    }

    [Test]
    public void ClassifyAmplicons_WidthAndCopyRatio_AreStrict()
    {
        static int Count(long width, long rest)
            => ClassifyAmplicons(
                new TotalCopyNumberSegment[] { new("1", 1, width, 40), new("1", width + 1, width + rest, 0) },
                new[] { Sv("1", width, '+', "1", 1, '-', 20) }).Count;
        Assert.Multiple(() =>
        {
            Assert.That((Count(100_000, 900_000), Count(100_001, 900_000)), Is.EqualTo((0, 1)), "wider than 100 kb");
            Assert.That((Count(200_000, 200_000), Count(200_000, 200_001)), Is.EqualTo((0, 1)), "more than twice the ploidy");
        });
    }

    [Test]
    public void ClassifyAmplicons_Unclassified_OnRequest()
    {
        var nos = new AmpliconOptions { IncludeUnclassified = true };
        AmpliconType[] Run(params SomaticRearrangement[] svs) => ClassifyAmplicons(Genome, svs, nos).Select(a => a.Type).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(Run(Circle(7), Foldback(2)), Is.EqualTo(new[] { AmpliconType.Unclassified }));
            Assert.That(Run(Circle(7)), Is.Empty, "one junction");
            Assert.That(Run(Sv("2", 50_200_000, '+', "2", 50_000_001, '-', 7), Sv("2", 50_200_000, '+', "3", 5, '-', 7)), Is.Empty, "one segment");
            Assert.That(Run(Circle(8)), Is.EqualTo(new[] { AmpliconType.DoubleMinute }));
        });
    }

    [Test]
    public void ClassifyAmplicons_Contract()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ClassifyAmplicons(Array.Empty<TotalCopyNumberSegment>(), new[] { Circle(9) }), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => ClassifyAmplicons(null!, Array.Empty<SomaticRearrangement>()));
            Assert.Throws<ArgumentNullException>(() => ClassifyAmplicons(Genome, null!));
            Assert.Throws<ArgumentException>(() => ClassifyAmplicons(Genome, new[] { new SomaticRearrangement("1", 1, '+', "1", 9, '-') }), "no copy number");
            Assert.Throws<ArgumentException>(() => ClassifyAmplicons(Genome, new[] { Circle(double.NaN) }));
            Assert.Throws<ArgumentException>(() => ClassifyAmplicons(Genome.Append(Genome[1]).ToArray(), new[] { Circle(9) }), "overlap");
        });
    }
}
