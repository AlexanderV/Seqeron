using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-2): <c>find_protein_marker_hits</c> and <c>assess_protein_completeness</c> delegate to
/// GenomeAssemblyAnalyzer.FindProteinMarkerHits / AssessProteinCompleteness (tblastn-style translated search).
/// </summary>
[TestFixture]
public class ProteinCompletenessToolsTests
{
    private const string Protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY";

    private static string BackTranslate(string protein)
    {
        var codon = new Dictionary<char, string>
        {
            ['A'] = "GCT", ['C'] = "TGT", ['D'] = "GAT", ['E'] = "GAA", ['F'] = "TTT", ['G'] = "GGT", ['H'] = "CAT",
            ['I'] = "ATT", ['K'] = "AAA", ['L'] = "CTG", ['M'] = "ATG", ['N'] = "AAT", ['P'] = "CCT", ['Q'] = "CAG",
            ['R'] = "CGT", ['S'] = "TCT", ['T'] = "ACT", ['V'] = "GTT", ['W'] = "TGG", ['Y'] = "TAT",
        };
        return string.Concat(protein.Select(a => codon[a]));
    }

    private static List<NamedSequence> Asm() => [new("scaf", "ACGTTGCA" + BackTranslate(Protein) + "TTGACCAG")];

    [Test]
    public void FindProteinMarkerHits_Binding_ForwardHitGeometry()
    {
        var hit = ChromosomeTools.FindProteinMarkerHits(Protein, Asm()).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Strand, Is.EqualTo('+'));
            Assert.That((hit.Start, hit.End), Is.EqualTo((8, 8 + 3 * Protein.Length - 1)));
            Assert.That((hit.MarkerStart, hit.MarkerEnd), Is.EqualTo((0, Protein.Length - 1)));
            Assert.That(hit.Identity, Is.EqualTo(1.0));
            Assert.That(hit.EValue, Is.LessThan(1e-30));
        });
    }

    [Test]
    public void FindProteinMarkerHits_Schema_Validates()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(null!, Asm()));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), neighborhoodThreshold: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), twoHitWindow: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), maxEValue: 0));
    }

    [Test]
    public void AssessProteinCompleteness_Binding_ClassifiesSingleAndMissing()
    {
        var r = ChromosomeTools.AssessProteinCompleteness(Asm(),
            [new("m1", Protein), new("m2", "WWCCHHMMWWCCHHMMWWCCHHMMWWCCHH")]);
        Assert.That(r.BuscoNotation, Is.EqualTo("C:50.0%[S:50.0%,D:0.0%],F:0.0%,M:50.0%,n:2"));
    }

    [Test]
    public void AssessProteinCompleteness_Schema_Validates()
    {
        var m = new List<NamedSequence> { new("m", Protein) };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(null!, m));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(Asm(), null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(Asm(), m, identityThreshold: 2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(Asm(), m, maxEValue: -1));
    }
}
