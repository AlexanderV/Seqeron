using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.EstimateBrackenAbundance. Values: Bracken est_abundance.py
// (MetagenomicsAnalyzer_Bracken_Tests).
[TestFixture]
public class EstimateBrackenAbundanceTests
{
    private static readonly TaxonNodeInput[] Tree =
    {
        new(1, "root", "no rank", 1), new(2, "Bacteria", "superkingdom", 1), new(10, "G", "genus", 2),
        new(100, "A", "species", 10), new(101, "B", "species", 10)
    };

    private static readonly TaxonReadCount[] Reads = { new(10, 100), new(100, 30), new(101, 10) };

    private const string Distribution =
        "mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers\n10\t100:20:100 101:40:100\n100\t100:80:100\n101\t101:60:100\n";

    [Test]
    public void EstimateBrackenAbundance_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBrackenAbundance(Reads, Tree));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBrackenAbundance(
            new TaxonReadCount[] { new(10, 1), new(10, 2) }, Tree, kmerDistributionText: Distribution));
    }

    [Test]
    public void EstimateBrackenAbundance_Binding_InvokesSuccessfully()
    {
        var r = MetagenomicsTools.EstimateBrackenAbundance(Reads, Tree, kmerDistributionText: Distribution);
        var auto = MetagenomicsTools.EstimateBrackenAbundance(Reads, Tree, kmerDistributionText: Distribution, level: "auto");

        Assert.Multiple(() =>
        {
            Assert.That(r.Abundances.Select(a => (a.TaxonId, a.AddedReads, a.NewEstimatedReads)),
                Is.EqualTo(new[] { (100, 52L, 82L), (101, 47L, 57L) }));
            Assert.That(r.DistributedReads, Is.EqualTo(100));
            Assert.That(auto.Level, Is.EqualTo("S"));
        });
    }
}
