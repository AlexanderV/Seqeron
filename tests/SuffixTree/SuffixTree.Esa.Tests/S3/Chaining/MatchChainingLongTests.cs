namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R10: <c>long</c> coordinates, by arithmetic on struct anchors (an anchor is a 40-byte struct: no <c>Large</c> build and no memory beyond the anchors). Shifted copies (the diagonals change by a constant, which mgaps never uses) and
/// scaled copies (the numbers of a case all even and multiplied, <c>-d</c> = 0, <c>-c</c>, <c>-g</c> and <c>-D</c> multiplied: every comparison of the clusterer is linear in them) give the clusters of the original with the numbers shifted or multiplied;
/// the floating product is pinned at powers of two and at saturation.
/// </summary>
[TestFixture]
public class MatchChainingLongTests
{
    private const int CasesPerShift = 2000;

    private static readonly long[] Shifts = [0, int.MaxValue, 1L << 31, (1L << 32) + 5, (1L << 40) + 7, (1L << 50) + 3];

    private static readonly long[] Scales = [1L << 23, 1L << 28, 1L << 31];

    private static IReadOnlyList<long> Numbers(ChainCluster c) => [c.DocumentId, (long)c.Strand, .. c.Matches.SelectMany(m => new[] { m.ReferenceOffset, m.QueryOffset, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap })];

    [Test]
    public void ShiftedCopies_GiveTheClustersOfTheOriginal_PerDocument()
    {
        int compared = 0;
        foreach (long k1 in Shifts)
        {
            foreach (long k2 in Shifts)
            {
                for (long i = 0; i < CasesPerShift / Shifts.Length; i++)
                {
                    AnchorCase c = AnchorCase.Of(S3Seeds.Default, (i * 31) + (k1 % 7) + (k2 % 5));
                    Anchor[] moved = [.. c.Anchors.Select(a => a with { ReferenceOffset = a.ReferenceOffset + k1, QueryOffset = a.QueryOffset + k2 })];
                    IReadOnlyList<ChainCluster> want = MatchChaining.Cluster(c.Anchors, c.Options);
                    IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(moved, c.Options);
                    Assert.That(got.Select(x => (x.DocumentId, x.Strand, x.Matches.Count)), Is.EqualTo(want.Select(x => (x.DocumentId, x.Strand, x.Matches.Count))), $"{c.Family}#{c.Index} shift {k1}/{k2}");
                    for (int j = 0; j < want.Count; j++)
                    {
                        Assert.That(got[j].Matches.Select(m => (m.ReferenceOffset - k1, m.QueryOffset - k2, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap)),
                            Is.EqualTo(want[j].Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap))), $"{c.Family}#{c.Index} shift {k1}/{k2}");
                        Assert.That((got[j].ReferenceStart - k1, got[j].ReferenceEnd - k1, got[j].QueryStart - k2, got[j].QueryEnd - k2, got[j].Length),
                            Is.EqualTo((want[j].ReferenceStart, want[j].ReferenceEnd, want[j].QueryStart, want[j].QueryEnd, want[j].Length)));
                    }

                    compared++;
                }
            }
        }

        S39Report.Print("R10", $"model=per-document shiftedCases={compared} differences=0");
    }

    [Test]
    public void ShiftedCopies_GiveTheClustersOfTheOriginal_Pooled()
    {
        // the shift of the reference is a first document of that length that holds no anchor: every pooled start moves by the same amount
        int compared = 0;
        foreach (long k1 in Shifts)
        {
            foreach (long k2 in Shifts)
            {
                for (long i = 0; i < CasesPerShift / Shifts.Length; i++)
                {
                    AnchorCase c = AnchorCase.Of(S3Seeds.Default, (i * 29) + (k1 % 7) + (k2 % 5));
                    Anchor[] moved = [.. c.Anchors.Select(a => a with { DocumentId = a.DocumentId + 1, QueryOffset = a.QueryOffset + k2 })];
                    long[] lengths = [k1, .. c.Lengths];
                    IReadOnlyList<ChainCluster> want = MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options);
                    IReadOnlyList<ChainCluster> got = MatchChaining.ClusterPooled(moved, lengths, c.Options);
                    Assert.That(got, Has.Count.EqualTo(want.Count), $"{c.Family}#{c.Index} shift {k1}/{k2}");
                    for (int j = 0; j < want.Count; j++)
                    {
                        Assert.That(got[j].DocumentId, Is.EqualTo(want[j].DocumentId + 1));
                        Assert.That(got[j].Matches.Select(m => (m.ReferenceOffset, m.QueryOffset - k2, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap)),
                            Is.EqualTo(want[j].Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap))), $"{c.Family}#{c.Index} shift {k1}/{k2}");
                    }

                    compared++;
                }
            }
        }

        S39Report.Print("R10", $"model=pooled shiftedCases={compared} differences=0");
    }

    private static AnchorCase Even(AnchorCase c)
    {
        // every number doubled (so that every half-length rule is exact), -d = 0
        Anchor[] doubled = [.. c.Anchors.Select(a => a with { ReferenceOffset = a.ReferenceOffset * 2, QueryOffset = a.QueryOffset * 2, Length = a.Length * 2 })];
        var options = new ChainOptions(c.Options.MinClusterLength * 2, c.Options.MaxGap * 2, 0, c.Options.DiagonalDifference * 2);
        return new AnchorCase(c.Family, c.Index, [.. doubled], options, [.. c.Lengths.Select(l => (l * 2) + 1)]);
    }

    [Test]
    public void ScaledCopies_GiveTheClustersOfTheOriginal_BothModels()
    {
        int compared = 0;
        foreach (long s in Scales)
        {
            for (long i = 0; i < CasesPerShift; i++)
            {
                AnchorCase c = Even(AnchorCase.Of(S3Seeds.Default, (i * 13) + 5));
                Anchor[] scaled = [.. c.Anchors.Select(a => a with { ReferenceOffset = a.ReferenceOffset * s, QueryOffset = a.QueryOffset * s, Length = a.Length * s })];
                var options = new ChainOptions(c.Options.MinClusterLength * s, c.Options.MaxGap * s, 0, c.Options.DiagonalDifference * s);
                // the pooled starts are sums of (length + 1): a document of s * (length + 1) - 1 letters keeps them in proportion
                long[] scaledLengths = [.. c.Lengths.Select(l => (s * (l + 1)) - 1)];
                for (int model = 0; model < 2; model++)
                {
                    IReadOnlyList<ChainCluster> want = model == 0 ? MatchChaining.Cluster(c.Anchors, c.Options) : MatchChaining.ClusterPooled(c.Anchors, [.. c.Lengths], c.Options);
                    IReadOnlyList<ChainCluster> got = model == 0 ? MatchChaining.Cluster(scaled, options) : MatchChaining.ClusterPooled(scaled, scaledLengths, options);
                    Assert.That(got, Has.Count.EqualTo(want.Count), $"{c.Family}#{c.Index} scale {s} model {model}");
                    for (int j = 0; j < want.Count; j++)
                        Assert.That(Numbers(got[j]).Skip(2), Is.EqualTo(Numbers(want[j]).Skip(2).Select(v => v * s)), $"{c.Family}#{c.Index} scale {s} model {model} cluster {j}");
                }

                compared++;
            }
        }

        S39Report.Print("R10", $"scaledCases={compared} scales={string.Join(',', Scales)} models=2 differences=0 largestLengthAbove=2^34");
    }

    [Test]
    public void TheFloatingProduct_IsExactAtAPowerOfTwo()
    {
        // factor 0.5 and a gap of 2^40: the threshold is exactly 2^39; the lengths (2^42) pay the penalty of the chain
        const long len = 1L << 42, gap = 1L << 40, half = 1L << 39;
        ChainOptions options = new(1, 1L << 41, 0.5, 0);
        foreach ((long difference, int clusters) in new[] { (half, 1), (half + 1, 2), (half - 1, 1), (0L, 1) })
        {
            Anchor a = ChainKit.A(0, 0, 0, len), b = ChainKit.A(0, len + gap - difference, len + gap, len);
            // diagonal(a) = 0, diagonal(b) = difference
            Assert.That(MatchChaining.Cluster([a, b], options), Has.Count.EqualTo(clusters), $"difference {difference}");
            Assert.That(MatchChaining.ClusterPooled([a, b], [1L << 44], options), Has.Count.EqualTo(clusters), $"difference {difference} pooled");
        }

        IReadOnlyList<ChainCluster> chained = MatchChaining.Cluster([ChainKit.A(0, 0, 0, len), ChainKit.A(0, len + gap - half, len + gap, len)], options);
        Assert.That(chained.Single().Matches, Has.Count.EqualTo(2));
        Assert.That(chained.Single().Matches[1].QueryGap, Is.EqualTo(gap));
    }

    [Test]
    public void TheFloatingProduct_Saturates_AndNothingOverflows()
    {
        const long len = 1L << 52, gap = 1L << 41, difference = 1L << 50;
        ChainOptions huge = new(1, 1L << 42, 1e300, 0);
        Anchor a = ChainKit.A(0, 0, 0, len), b = ChainKit.A(0, len + gap - difference, len + gap, len);
        Assert.That(MatchChaining.Cluster([a, b], huge).Single().Matches, Has.Count.EqualTo(2), "a threshold of long.MaxValue links them");
        Assert.That(MatchChaining.Cluster([a, b], new ChainOptions(1, 1L << 42, 0.5, 0)), Has.Count.EqualTo(2), "0.5 x 2^41 is far below 2^50");
        Assert.That(MatchChaining.Cluster([a, b], new ChainOptions(1, 1L << 42, double.MaxValue, 0)).Single().Matches, Has.Count.EqualTo(2));
        Assert.DoesNotThrow(() => MatchChaining.Cluster([a, b], new ChainOptions(long.MaxValue, long.MaxValue, 1e300, long.MaxValue)));
    }

    [Test]
    public void TheLengthsOfTheNumbers_AtTheEdgeOfLong_AreExact()
    {
        const long top = long.MaxValue;
        Anchor big = ChainKit.A(0, top - 100, top - 200, 100);
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([big], ChainKit.Options(minCluster: 100));
        Assert.That(got.Single().ReferenceEnd, Is.EqualTo(top));
        Assert.That(got.Single().QueryEnd, Is.EqualTo(top - 100));
        Assert.That(got.Single().ForwardQueryStart(top), Is.EqualTo(top - 200), "a forward cluster: the start as it is");
        IReadOnlyList<ChainCluster> reverse = MatchChaining.Cluster([big with { Strand = Strand.Reverse }], ChainKit.Options(minCluster: 100));
        Assert.That((reverse.Single().ForwardQueryStart(top), reverse.Single().ForwardQueryEnd(top)), Is.EqualTo((100L, 200L)), "a reverse cluster: L - end and L - start");
    }

    [Test]
    public void ADocumentIdAboveTwoToThe32_IsAGroup()
    {
        long id = (1L << 40) + 9;
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([ChainKit.A(id, 100, 0, 70, Strand.Reverse), ChainKit.A(id - 1, 100, 0, 70)], ChainKit.Options());
        Assert.That(got.Select(c => (c.DocumentId, c.Strand)), Is.EqualTo(new[] { (id - 1, Strand.Forward), (id, Strand.Reverse) }));
    }

    // ---- added after the code, for the mutants that the first audit pass left alive: the products and sums at the edge of 64 bits

    [Test]
    public void TheFloatingProduct_AtExactlyTwoToThe63_Saturates_InsteadOfWrapping()
    {
        // factor 2^20 x gap 2^43 = 2^63 exactly: (long) of that is not a long; the threshold is long.MaxValue, so a difference of 2^50 links
        const long len = 1L << 52, gap = 1L << 43, difference = 1L << 50;
        ChainOptions options = new(1, 1L << 44, 1048576.0, 5);
        Anchor a = ChainKit.A(0, 0, 0, len), b = ChainKit.A(0, len + gap - difference, len + gap, len);
        Assert.That(MatchChaining.Cluster([a, b], options).Single().Matches, Has.Count.EqualTo(2));
    }

    [Test]
    public void TheTotalOfAChain_SaturatesAtLongMaxValue()
    {
        // A (0, 0, 2^62) and B, overlapping A by 10 on the query and by 9 on the reference (2 diagonals apart in the way that costs 11): the untrimmed total is 2^62 + (2^62 + 5) = long.MaxValue + 6
        const long x = 1L << 62, y = (1L << 62) + 5, overlap = 10;
        Anchor a = ChainKit.A(0, 0, 0, x), b = ChainKit.A(0, x - overlap + 1, x - overlap, y);
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([a, b], new ChainOptions(long.MaxValue, long.MaxValue, 0.12, 5));
        ChainCluster c = got.Single();
        Assert.That(c.Matches, Has.Count.EqualTo(2), "the total saturates at long.MaxValue, which reaches the minimum of long.MaxValue");
        Assert.That(c.Matches[1].Overlap, Is.EqualTo(overlap));
        Assert.That(c.Length, Is.EqualTo(x + (y - overlap)));
    }

    [Test]
    public void ADiagonalDistanceAboveTwoToThe63_NeverMakesAChainThroughAMiddleMatch()
    {
        // A and C are 2^64 - 34 diagonals apart, B lies between them and links both: the penalty of A -> C overflows 64 unsigned bits and must not chain them
        const long top = long.MaxValue;
        Anchor a = ChainKit.A(0, top - 15, 1, 10), b = ChainKit.A(0, 1L << 62, 1L << 62, 10), c = ChainKit.A(0, 1, top - 15, 10);
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([a, b, c], new ChainOptions(1, long.MaxValue, 1e300, 0));
        Assert.That(got.Select(x => x.Matches.Count), Is.EqualTo(new[] { 1, 1, 1 }));
        Assert.That(got.Select(x => x.Matches[0].ReferenceOffset), Is.EqualTo(new[] { top - 15, 1L << 62, 1L }));
    }
}
