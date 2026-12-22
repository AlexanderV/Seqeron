namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// S3.3, G1 (registered rows R2 and R16): the 64-bit copies of MEM, MUM, the anchors and the LCS family against the `int` code (on every instantiation: the public path, the engine over the widened 32-bit navigator and over the
/// long navigator), against the by-definition code and, on the strands, against the S3.2 members and the oracle of S3.1; in memory and over an opened container; the counts printed as <c>S33-REPORT</c> lines.
/// </summary>
[TestFixture]
public class WideEqualityTests
{
    [Test]
    public void EqualTheIntCode_OnQueryCases()
    {
        var memory = new Tallies();
        var container = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheIntCode(memory, c, tree, "memory");
            if (c.Index % WideRun.ContainerStride != 0) continue;
            using EsaSuffixTree? file = WideRun.Container(c.Text);
            if (file is not null) WideChecks.AgainstTheIntCode(container, c, file, "container");
        }

        memory.Report("default", "memory");
        container.Report("default", "container");
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
    }

    [Test]
    public void EqualTheIntCode_OnTheLargerCases()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 24))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheIntCode(tallies, c, tree, "larger");
        }

        tallies.Report("default", "larger");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void EqualTheDefinitionCode_OnSmallCases()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases, 40, 40))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheDefinition(tallies, c, tree, "memory");
        }

        foreach (QueryCase c in S3Cases.Enumerated(2, 5, 5))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.AgainstTheDefinition(tallies, c, tree, "enumerated");
        }

        tallies.Report("default", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void LcsFamily_EqualsTheIntCode_AndFindLongestCommonSubstrings()
    {
        var tallies = new Tallies();
        Tally kCommon = tallies.Of("lcs-k-common");
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            WideChecks.Lcs(tallies, c, tree, "memory");
            if (c.Text.Length == 0 || c.Query.Length == 0) continue;
            // the longest substrings shared by the two documents, as the k-common code of the tree layer computes them (it builds a tree over the documents joined by two separator letters)
            IReadOnlyList<string> expected = SuffixTreeAlgorithms.FindLongestCommonSubstrings([c.Text, c.Query], 2, static s => EsaSuffixTree.Build(s));
            List<string> got = [.. WideMatching.FindAllDistinctLongestCommonSubstrings(tree, c.Query).Select(g => g.Substring)];
            got.Sort(StringComparer.Ordinal);
            kCommon.Count(2, 1, got.Count);
            if (!expected.SequenceEqual(got, StringComparer.Ordinal)) kCommon.Differ($"{c}: {string.Join('|', got)} against the k-common code {string.Join('|', expected)}");
        }

        tallies.Report("default", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(kCommon.Cases, Is.GreaterThan(3000));
    }

    [Test]
    public void TheTreeOverAContainer_GivesTheSameMatchesAsTheTreeInMemory_OnEveryInstantiation()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 600))
        {
            using EsaSuffixTree memory = WideRun.Memory(c.Text);
            using EsaSuffixTree? file = WideRun.Container(c.Text);
            if (file is null) continue;
            Tally t = tallies.Of("container-vs-memory");
            foreach (WideVariant v in WideRun.Variants)
            {
                t.Count(1, 1, 2);
                if (WideRun.Diff(WideRun.Mem(memory, c.Query, c.MinLength, v), WideRun.Mem(file, c.Query, c.MinLength, v)) is { } d) t.Differ($"{c} [{v}] MEM: {d}");
                if (WideRun.Diff(WideRun.Mum(memory, c.Query, c.MinLength, MumUniqueness.Both, v), WideRun.Mum(file, c.Query, c.MinLength, MumUniqueness.Both, v)) is { } e) t.Differ($"{c} [{v}] MUM: {e}");
            }
        }

        tallies.Report("default", "memory+container");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("container-vs-memory").Cases, Is.GreaterThan(1000));
    }

    [TestCase(false)]
    [TestCase(true)]
    public void TheStrandOverloads_EqualTheS32Members_AndTheOracle_OnStrandCases_AllThreeModes(bool rna)
    {
        var memory = new Tallies();
        var container = new Tallies();
        int i = 0;
        foreach (StrandCase c in WideChecks.StrandCases(rna, S3Seeds.Default, S3Cases.DefaultCases))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            foreach (OracleStrandMode om in Enum.GetValues<OracleStrandMode>()) WideChecks.StrandCase(memory, c, tree, om, "memory");
            if (i++ % WideRun.ContainerStride != 0) continue;
            using EsaSuffixTree? file = WideRun.Container(c.Text);
            if (file is null) continue;
            foreach (OracleStrandMode om in Enum.GetValues<OracleStrandMode>()) WideChecks.StrandCase(container, c, file, om, "container");
        }

        memory.Report("default", rna ? "memory-rna" : "memory-dna");
        container.Report("default", rna ? "container-rna" : "container-dna");
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Of("strand-mem").Cases, Is.GreaterThanOrEqualTo(3L * S3Cases.DefaultCases));
    }
}
