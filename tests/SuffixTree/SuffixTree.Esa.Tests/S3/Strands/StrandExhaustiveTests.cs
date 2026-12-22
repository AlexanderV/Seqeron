namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, row R2 in the <c>Exhaustive</c> category: at least 10^5 cases per alphabet (Dna and Rna) on all three modes for count, exists, locate (the hits, strands and coordinates) and for the matches of a query (MEM, MUM both,
/// MUM reference), in memory for every case and over an opened container for every tenth. The counts are printed per definition and stage (lines <c>S32-REPORT</c>). Heavy; explicit, category <c>Exhaustive</c>.
/// </summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: at least 10^5 cases per alphabet (work package S3.2); run with --filter Category=Exhaustive")]
public class StrandExhaustiveTests
{
    private const int Cases = 100_000;
    private const int Stride = 10;

    [TestCase(false)]
    [TestCase(true)]
    public void CountAndExists_EqualTheOracle(bool rna)
    {
        (Tally memory, Tally container) = StrandCountTests.RunCases(rna, S3Seeds.Exhaustive, Cases, Stride, "exhaustive", "count-exists", StrandSupport.CheckCount);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(3L * Cases));
        Assert.That(container.Cases, Is.GreaterThan(0));
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Locate_EqualsTheOracle(bool rna)
    {
        (Tally memory, Tally container) = StrandCountTests.RunCases(rna, S3Seeds.Exhaustive, Cases, Stride, "exhaustive", "locate", StrandSupport.CheckLocate);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(2L * Cases));
        Assert.That(container.Cases, Is.GreaterThan(0));
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Matches_EqualTheOracle(bool rna)
    {
        (Tally memory, Tally container) = StrandCountTests.RunCases(rna, S3Seeds.Exhaustive, Cases, Stride, "exhaustive", "matches", StrandSupport.CheckMatches);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(9L * Cases));
        Assert.That(container.Cases, Is.GreaterThan(0));
    }
}
