using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>S3.5, rows R2 and R3 at 10^5 cases each: the definitions of SMEM, the brute force of the options and of re-seeding, and the chunked stream. Every tenth case is also run over an opened container.</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: at least 10^5 cases per definition (work package S3.5); run with --filter Category=Exhaustive")]
public class SeedExhaustiveTests
{
    private const int Cases = 100_000;
    private const int ContainerEvery = 10;

    private static void Finish(Tally memory, Tally container, string definition, long minimum)
    {
        SeedRun.Report(definition, "exhaustive", "memory", memory);
        SeedRun.Report(definition, "exhaustive", "container", container);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(minimum), definition);
    }

    private static void ForEachQueryCase(Action<int, QueryCase, EsaSuffixTree> memory, Action<int, QueryCase, EsaSuffixTree> container)
    {
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, Cases))
        {
            using (EsaSuffixTree tree = MsRun.Memory(c.Text)) memory(index, c, tree);
            if (index % ContainerEvery == 0)
            {
                using EsaSuffixTree? mapped = MsRun.Container(c.Text);
                if (mapped is not null) container(index, c, mapped);
            }

            index++;
        }
    }

    [Test]
    public void Seeds_EqualTheDefinitions()
    {
        var memory = new Tally();
        var container = new Tally();
        ForEachQueryCase((_, c, tree) => SeedChecks.Definitions(memory, c, tree, true, "memory"), (_, c, tree) => SeedChecks.Definitions(container, c, tree, true, "container"));
        foreach (QueryCase c in S3Cases.Enumerated(2, 6, 6))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            SeedChecks.Definitions(memory, c, tree, false, "enumerated");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Exhaustive, 200))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            SeedChecks.Definitions(memory, c, tree, true, "larger");
        }

        Finish(memory, container, "smem-definitions", Cases);
    }

    [Test]
    public void Seeds_OnTheStrands_EqualTheDefinitions()
    {
        var memory = new Tally();
        var container = new Tally();
        long reseeds = 0;
        foreach (bool rna in new[] { false, true })
        {
            int index = 0;
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Exhaustive, Cases))
            {
                var options = new SeedOptions(c.MinLength);
                using (EsaSuffixTree tree = MsRun.Memory(c.Text)) SeedChecks.OnStrands(memory, c, tree, options, ref reseeds);
                if (index++ % ContainerEvery != 0) continue;
                using EsaSuffixTree? mapped = MsRun.Container(c.Text);
                if (mapped is not null) SeedChecks.OnStrands(container, c, mapped, options, ref reseeds);
            }
        }

        Finish(memory, container, "smem-strands", Cases);
    }

    [TestCase("min-occurrences")]
    [TestCase("max-occurrences")]
    [TestCase("reseed")]
    public void TheOptions_EqualTheBruteForce(string option)
    {
        long[] occurrences = [2, 3, 4, 6, 11];
        long[] maxima = [0, 1, 2, 3, 5];
        double[] factors = [1.5, 1.5, 0.5, 1.0, 2.0, 3.0, 1.6, 1.9];
        var memory = new Tally();
        var container = new Tally();
        long reseeds = 0;
        SeedOptions Options(int index, QueryCase c) => option switch
        {
            "min-occurrences" => new SeedOptions(1 + (c.MinLength / 3)) { MinOccurrences = occurrences[index % occurrences.Length] },
            "max-occurrences" => new SeedOptions(1 + (c.MinLength / 4)) { MaxOccurrences = maxima[index % maxima.Length] },
            _ => new SeedOptions(c.MinLength) { ReseedFactor = factors[index % factors.Length], MinOccurrences = index % 11 == 0 ? 2 : 1, MaxOccurrences = index % 7 == 0 ? 2 : long.MaxValue },
        };

        ForEachQueryCase(
            (index, c, tree) => reseeds += SeedChecks.Brute(memory, c.Text, c.Query, Options(index, c), tree, index % 2 == 0 ? MsVariant.Public : MsVariant.Long, c.ToString()),
            (index, c, tree) => SeedChecks.Brute(container, c.Text, c.Query, Options(index, c), tree, MsVariant.Public, c.ToString()));
        foreach (bool rna in new[] { false, true })
        {
            int k = 0;
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Exhaustive, Cases / 2))
            {
                using EsaSuffixTree tree = MsRun.Memory(c.Text);
                var probe = new QueryCase("strand", k, c.Text, c.Query, c.MinLength);
                SeedChecks.OnStrands(memory, c, tree, Options(k++, probe), ref reseeds);
            }
        }

        TestContext.Out.WriteLine($"S35-REPORT definition={option}-reseeds stage=exhaustive reseeds={reseeds}");
        Finish(memory, container, option, Cases);
    }

    [Test]
    public void ChunkedStream_EqualsOneCall()
    {
        var tally = new Tally();
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Exhaustive, 20_000, 120, 200))
        {
            var options = new SeedOptions(1 + (c.MinLength / 3)) { ReseedFactor = index++ % 2 == 0 ? 0 : 1.5, MinOccurrences = index % 9 == 4 ? 2 : 1 };
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            List<Seed> one = SeedRun.Find(tree, c.Query, options);
            foreach (int chunk in new[] { 1, 2, 3, 5, 7, 16, 61, 1024 })
            {
                List<Seed> chunked = SeedRun.Chunked(tree, c.Query, options, chunk);
                tally.Count(1, 1, chunked.Count);
                if (!chunked.SequenceEqual(one)) tally.Differ($"{c} {options} chunk {chunk}: [{SeedRun.Show(chunked)}] against [{SeedRun.Show(one)}]");
            }
        }

        SeedRun.Report("chunked", "exhaustive", "memory", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(100_000));
    }
}
