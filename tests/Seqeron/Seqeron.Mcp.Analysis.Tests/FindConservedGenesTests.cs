using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_conserved_genes</c> MCP tool (Tettelin et al. 2005). The alignment rows are lines of real
/// FASTA 36.3.8i <c>-m 8</c> output (see ComparativeGenomics_TettelinConservation_Tests).
/// </summary>
[TestFixture]
public class FindConservedGenesTests
{
    private static GeneInput G(string id, int length, char residue) => new(id, "A", 0, length, '+', new string(residue, length));

    private static readonly GeneInput[] Proteins = { G("diverged", 90, 'A'), G("short", 90, 'A') };
    private static readonly GeneInput[] Genes = { G("diverged", 273, 'A'), G("short", 273, 'A') };

    [Test]
    public void FindConservedGenes_DelegatesTheThreeSearches()
    {
        var r = AnalysisTools.FindConservedGenes(Proteins, Genes,
            proteinVsProteins: "diverged\tb_diverged\t48.89\t90\t46\t0\t1\t90\t1\t90\t1.4e-17\t70.6",
            geneVsGenome: "diverged\tB\t58.91\t258\t106\t5\t14\t273\t1310\t1570\t8.1e-18\t75.8",
            proteinVsGenome: "short\tB\t87.80\t41\t5\t0\t1\t41\t1691\t1810\t3.7e-25\t98.6");

        Assert.That(r.ConservedGenes, Is.EqualTo(1));
        Assert.That(r.Items.Select(i => (i.GeneId, i.Conserved)), Is.EqualTo(new[] { ("diverged", true), ("short", false) }));
        Assert.That(r.Items[0].Searches, Is.EqualTo(new[] { "GeneVsGenome" }));
        Assert.That(r.Items[1].Searches, Is.Empty);
    }

    [Test]
    public void FindConservedGenes_OtherProteins_RunsSsearchNatively()
    {
        const string sequence = "MFWDKESRSPHESAPQYARKIWEMAAAVAPHQATIRSVINIIRLAQVEGL";
        GeneInput[] proteins = { new("kept", "A", 0, 150, '+', sequence) };
        GeneInput[] other = { new("b", "B", 0, 150, '+', sequence) };

        var r = AnalysisTools.FindConservedGenes(proteins, Array.Empty<GeneInput>(), otherProteins: other);

        Assert.That(r.ConservedGenes, Is.EqualTo(1));
        Assert.That(r.Items[0].Searches, Is.EqualTo(new[] { "ProteinVsProteins" }));
    }

    [Test]
    public void FindConservedGenes_OtherGenome_RunsFastaNatively()
    {
        const string orf = "ATGTTCTGGGATAAAGAATCTCGTTCTCCGCACGAATCTGCTCCGCAGTACGCTCGTAAAATCTGGGAAATGGCTGCTGCTGTTGCTCCG";
        GeneInput[] genes = { new("kept", "A", 0, orf.Length, '+', orf) };
        GeneInput[] genome = { new("chr", "B", 0, orf.Length + 20, '+', "GGCCGGCCGG" + orf + "CCGGCCGGCC") };

        var r = AnalysisTools.FindConservedGenes(Array.Empty<GeneInput>(), genes, otherGenome: genome);

        Assert.That(r.ConservedGenes, Is.EqualTo(1));
        Assert.That(r.Items[0].Searches, Is.EqualTo(new[] { "GeneVsGenome" }));
    }

    [Test]
    public void FindConservedGenes_OtherGenome_RunsTfastyNatively()
    {
        // The genome writes the protein with one frameshift; no gene DNA is supplied for the DNA search.
        const string protein = "MFWDKESRSPHESAPQYARKIWEMAAAVAPHQATIRSVINIIRLAQVEGL";
        const string coding = "ATGTTCTGGGATAAAGAATCTCGTTCTCCGCACGAATCTGCTCCGCAGTACGCTCGTAAAATCTGGGAAATGGCTGCTGCTGTT"
            + "GCTCCGCACCAGGCTACCATCCGTTCTGTTATCAACATCATCCGTCTGGCTCAGGTTGAAGGTCTG";
        GeneInput[] proteins = { new("kept", "A", 0, 150, '+', protein) };
        string dna = "GGCCGGCCGG" + coding[..75] + "A" + coding[75..] + "CCGGCCGGCC";
        GeneInput[] genome = { new("chr", "B", 0, dna.Length, '+', dna) };

        var r = AnalysisTools.FindConservedGenes(proteins, Array.Empty<GeneInput>(), otherGenome: genome);

        Assert.That(r.ConservedGenes, Is.EqualTo(1));
        Assert.That(r.Items[0].Searches, Is.EqualTo(new[] { "ProteinVsGenome" }));
    }

    [Test]
    public void FindConservedGenes_NoQueries_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindConservedGenes(
            Array.Empty<GeneInput>(), Array.Empty<GeneInput>()));
    }
}
