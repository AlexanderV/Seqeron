namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, registered rows R2 (c) and R16: the comparisons of <see cref="WideEqualityTests"/> and <see cref="WideChunkTests"/> at 10^5 cases each, in the <c>Exhaustive</c> category (explicit, listed in <c>skips.tsv</c>).</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy (S3.3): 10^5 cases per definition; run with --filter Category=Exhaustive")]
public class WideExhaustiveTests
{
    private const int Cases = 100_000;

    [Test]
    public void EqualTheIntCode_OnQueryCases_Exhaustive()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheIntCode(tallies, c, tree, "memory");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Exhaustive, 400))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheIntCode(tallies, c, tree, "larger");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("mem").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    [Test]
    public void EqualTheDefinitionCode_OnSmallCases_Exhaustive()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases, 40, 40))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheDefinition(tallies, c, tree, "memory");
        }

        foreach (QueryCase c in S3Cases.Enumerated(2, 7, 7))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheDefinition(tallies, c, tree, "enumerated");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("mem-by-definition").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    [TestCase(false)]
    [TestCase(true)]
    public void TheStrandOverloads_EqualTheS32Members_AndTheOracle_Exhaustive(bool rna)
    {
        var tallies = new Tallies();
        foreach (StrandCase c in WideChecks.StrandCases(rna, S3Seeds.Exhaustive, Cases))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            foreach (OracleStrandMode om in Enum.GetValues<OracleStrandMode>()) WideChecks.StrandCase(tallies, c, tree, om, "memory");
        }

        tallies.Report("exhaustive", rna ? "memory-rna" : "memory-dna");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("strand-mem").Cases, Is.GreaterThanOrEqualTo(3L * Cases));
    }

    [Test]
    public void ChunkedQuery_EqualsOneCall_Exhaustive()
    {
        var tallies = new Tallies();
        int i = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases, 60, 60))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChunkTests.Forward(tallies, c, tree, WideChunkTests.Sizes[i++ % WideChunkTests.Sizes.Length], "memory");
            WideChunkTests.Forward(tallies, c, tree, 1 + (i % 17), "memory");
        }

        tallies.Report("exhaustive", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }
}
