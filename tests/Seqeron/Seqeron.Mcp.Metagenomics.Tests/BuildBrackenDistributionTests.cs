using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.BuildBrackenKmerDistribution. Values: Bracken kmer2read_distr +
// generate_kmer_distribution.py (MetagenomicsAnalyzer_Bracken_Tests).
[TestFixture]
public class BuildBrackenDistributionTests
{
    private static readonly TaxonNodeInput[] Tree =
    {
        new(1, "root", "no rank", 1), new(2, "Bacteria", "superkingdom", 1), new(10, "G", "genus", 2),
        new(100, "A", "species", 10), new(101, "B", "species", 10)
    };

    private static readonly ReferenceGenomeInput[] References = { new(100, "ACGGTCAGGCATAC"), new(101, "ACGGTCAGTTGCAA") };

    [Test]
    public void BuildBrackenDistribution_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            MetagenomicsTools.BuildBrackenDistribution(References, Array.Empty<KmerDatabaseEntry>(), Tree, 4, 3));
    }

    [Test]
    public void BuildBrackenDistribution_Binding_InvokesSuccessfully()
    {
        var database = MetagenomicsTools.BuildKmerDatabase(References, Tree, 4).Entries;

        var r = MetagenomicsTools.BuildBrackenDistribution(References, database, Tree, 4, 6).Items;

        Assert.That(r.Select(e => (e.MappedTaxonId, e.GenomeTaxonId, e.MappedKmers, e.TotalKmers)),
            Is.EqualTo(new[] { (10, 100, 3L, 9L), (10, 101, 3L, 9L), (100, 100, 6L, 9L), (101, 101, 6L, 9L) }));
    }
}
