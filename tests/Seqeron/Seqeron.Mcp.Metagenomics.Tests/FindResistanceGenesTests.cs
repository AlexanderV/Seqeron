using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindResistanceGenes (exact-marker search, either strand).
// A gene hits when it contains the DB motif; Identity is the BLAST identity of that exact match (1).
// Reference values hand-derived from the algorithm contract.
[TestFixture]
public class FindResistanceGenesTests
{
    [Test]
    public void FindResistanceGenes_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("g1", "AAACGTACGT") },
            new[] { new ResistanceDatabaseEntry("CGTACGT", "blaX-like", "beta-lactam") }));

        // Empty gene set is defined input (no hits), not an error.
        Assert.DoesNotThrow(() => MetagenomicsTools.FindResistanceGenes(
            System.Array.Empty<GeneInput>(),
            new[] { new ResistanceDatabaseEntry("CGTACGT", "blaX-like", "beta-lactam") }));
    }

    [Test]
    public void FindResistanceGenes_Binding_InvokesSuccessfully()
    {
        // Gene "AAACGTACGT" contains motif "CGTACGT" -> hit, identity = 7/7.
        var hits = MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("g1", "AAACGTACGT") },
            new[] { new ResistanceDatabaseEntry("CGTACGT", "blaX-like", "beta-lactam") });

        var hit = hits.Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.GeneId, Is.EqualTo("g1"));
            Assert.That(hit.ResistanceGene, Is.EqualTo("blaX-like"));
            Assert.That(hit.AntibioticClass, Is.EqualTo("beta-lactam"));
            Assert.That(hit.Identity, Is.EqualTo(1.0),
                "BLAST identity = 7 identical columns / 7 alignment columns.");
        });

        // A gene not containing the motif yields no hit.
        var noHit = MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("g2", "AAAAAAAAAA") },
            new[] { new ResistanceDatabaseEntry("CGTACGT", "blaX-like", "beta-lactam") });
        Assert.That(noHit.Items, Is.Empty, "Gene without the motif -> no resistance hit.");
    }

    [Test]
    public void FindResistanceGenes_ReferenceGenes_SearchesByAlignment()
    {
        const string gene =
            "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";
        var hit = MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("c1", "TTGACCA" + gene) },
            referenceGenes: new[] { new ReferenceGeneEntry("g", gene, "geneA", "beta-lactam") }).Items.Single();

        Assert.That((hit.Identity, hit.Coverage, hit.QueryStart, hit.QueryEnd), Is.EqualTo((1.0, 1.0, 8, 127)));
    }

    [Test]
    public void FindResistanceGenes_ProteinModels_ClassifiesPerfect()
    {
        const string protein = "PWPPTYEQTSVQDPICNWRVMPVQVATNRREGVAPLPYETGISANPHFWNH";
        var hit = MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("p1", protein) },
            proteinModels: new[] { new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ResistanceModel("m", protein, "tet", "tetracycline", 50) }).Items.Single();

        Assert.That((hit.Category, hit.Identity, hit.Coverage), Is.EqualTo(("Perfect", 1.0, 1.0)));
    }

    [Test]
    public void FindResistanceGenes_RgiModels_ReportsVariantMutation()
    {
        const string reference = "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY";
        const string mutant = "YKNTARICGENSIPVEWIAIQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY";
        var model = new RgiModelEntry("protein_variant", "1", reference, "gyrA", "fluoroquinolone", 100, new[] { "H20I" });

        var hit = MetagenomicsTools.FindResistanceGenes(
            new[] { new GeneInput("q", mutant), new GeneInput("wild", reference) }, rgiModels: new[] { model }).Items.Single();

        Assert.Multiple(() =>
        {
            Assert.That((hit.GeneId, hit.Category, hit.Mutation, hit.ModelType, hit.Nudged),
                Is.EqualTo(("q", "Strict", "H20I", "protein_variant", (bool?)false)));
            Assert.That(hit.BitScore, Is.EqualTo(126.331).Within(1e-3));
        });
    }

    [Test]
    public void FindResistanceGenes_InvalidDatabaseArguments_Throw()
    {
        var genes = new[] { new GeneInput("g1", "ACGT") };
        var entry = new ResistanceDatabaseEntry("CGTACGT", "x", "y");
        Assert.Throws<System.ArgumentException>(() => MetagenomicsTools.FindResistanceGenes(genes));
        Assert.Throws<System.ArgumentException>(
            () => MetagenomicsTools.FindResistanceGenes(genes, new[] { entry, entry }));
    }
}
