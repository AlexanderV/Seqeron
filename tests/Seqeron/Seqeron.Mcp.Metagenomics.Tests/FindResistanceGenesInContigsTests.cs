using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindResistanceGenesInContigs (CARD RGI contig input; RGI parity is locked in the library
// tests MetagenomicsAnalyzer_RgiContigs_Tests).
[TestFixture]
public class FindResistanceGenesInContigsTests
{
    private const string Contig =
        "CCGTTAACGGATGAAAACCATTGCGCGCCTGGGCGAAGATTTCTGGCAGAACGTGAGCCCGCATTATCTGGAAAAAGGCCTGATTGCGGTGCTGCGCGATGAAACCCTGTAACCGTAGG";

    [Test]
    public void FindResistanceGenesInContigs_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceGenesInContigs([], []));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceGenesInContigs(
            [new GeneInput("c", "ACGT")], [new RgiModelEntry("nope", "1", "M", "g", "a", 1)]));
    }

    [Test]
    public void FindResistanceGenesInContigs_Binding_DelegatesToLibrary()
    {
        var library = MetagenomicsAnalyzer.FindResistanceGenesInContigs(
            [("c1", Contig)], [], new MetagenomicsAnalyzer.RgiContigOptions());
        var orf = library.Orfs.MaxBy(o => o.ProteinSequence.Length)!;
        var model = new RgiModelEntry("protein_homolog", "7", orf.ProteinSequence, "geneA", "beta-lactam", 20);

        var result = MetagenomicsTools.FindResistanceGenesInContigs([new GeneInput("c1", Contig)], [model]);

        var hit = result.Hits.Single(h => h.Hit.GeneId == orf.OrfId);
        Assert.Multiple(() =>
        {
            Assert.That(result.Metagenomic, Is.True, "A contig below 20000 nt switches RGI to metagenomic mode.");
            Assert.That(result.Orfs.Select(o => (o.OrfId, o.Start, o.End, o.Strand)),
                Is.EqualTo(library.Orfs.Select(o => (o.OrfId, o.Start, o.End, o.Strand.ToString()))));
            Assert.That((hit.Hit.Category, hit.Hit.Identity, hit.Hit.ReferenceId, hit.ContigId),
                Is.EqualTo(("Perfect", 1.0, "7", "c1")));
            Assert.That((hit.Start, hit.End, hit.Strand), Is.EqualTo(((int?)orf.Start, (int?)orf.End, orf.Strand.ToString())));
        });
    }
}
