using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>S3.4, registered rows R2 and R6 at 10^5 cases each, in the <c>Exhaustive</c> category (explicit, listed in <c>skips.tsv</c>): the comparisons of <see cref="MsEqualityTests"/>, <see cref="MsAnchorTests"/> and <see cref="MsStreamTests"/> with the seed of the category.</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy (S3.4): 10^5 cases per definition; run with --filter Category=Exhaustive")]
public class MsExhaustiveTests
{
    private const int Cases = 100_000;

    [Test]
    public void Fill_EqualsOracle_Exhaustive()
    {
        var tallies = new MsTallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "memory");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Exhaustive, 400))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "larger");
        }

        foreach (QueryCase c in S3Cases.Enumerated(2, 7, 7))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "enumerated");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("ms-public").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    [Test]
    public void Intervals_EqualThePatternSearch_Exhaustive()
    {
        var tallies = new MsTallies();
        Tally tally = tallies.Of("intervals");
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases, 60, 50))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Intervals(tally, c, tree, $"{c} memory");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    [TestCase(false)]
    [TestCase(true)]
    public void TheStrandModes_EqualTheOracle_Exhaustive(bool rna)
    {
        var tallies = new MsTallies();
        foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Exhaustive, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Strands(tallies, c, tree, "memory");
        }

        tallies.Report("exhaustive", rna ? "memory-rna" : "memory-dna");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("strands").Cases, Is.GreaterThanOrEqualTo(3L * Cases));
    }

    [Test]
    public void Anchors_EqualTheProductionAnchors_Exhaustive()
    {
        var tallies = new MsTallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            foreach (long min in new long[] { 1, 2, 3, 4, 5, 6, c.MinLength, c.Query.Length + 1 }.Distinct()) MsAnchorTests.Check(tallies, c, tree, min, "memory");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("anchors-int").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    [Test]
    public void ChunkedStream_EqualsOneCall_Exhaustive()
    {
        var tallies = new MsTallies();
        int[] sizes = [.. Enumerable.Range(1, 17), 23, 64, 100, 1000, 4096];
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases / 5, 100, 150))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            List<MsEvent> one = MsRun.Events(tree, c.Query, MsVariant.Public);
            foreach (int size in sizes)
            {
                Tally t = tallies.Of($"chunk-{size}");
                t.Count(1, 1, one.Count);
                if (!one.SequenceEqual(MsRun.Chunked(tree, c.Query, size))) t.Differ($"{c} chunk {size}");
            }
        }

        foreach (StrandCase c in StrandSupport.Cases(false, S3Seeds.Exhaustive, Cases / 5).Where(c => StrandSupport.FirstRefused(c.Alphabet, c.Query) < 0))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            var sink = new MsStrandListSink([]);
            MatchingStatistics.Stream(tree, c.Query, StrandMode.Reverse, StrandAlphabet.Dna, ref sink);
            List<MsEvent> one = [.. sink.List.Select(e => new MsEvent(e.QueryStart, e.Length, e.Lo, e.Hi))];
            foreach (int size in sizes)
            {
                Tally t = tallies.Of($"chunk-{size}-reverse");
                t.Count(1, 1, one.Count);
                if (!one.SequenceEqual(MsRun.Chunked(tree, c.Query, size, Strand.Reverse, StrandAlphabet.Dna))) t.Differ($"{c} reverse chunk {size}");
            }
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }
}
