using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R2-WP5 (A19-17 / A19-18): the <c>geneticCode</c> table-number parameter of the protein / spliced / profile tools and
/// the <c>ambiguityUsage</c> / <c>ambiguityScore</c> parameters of <c>evaluate_assembly_reference</c>, asserted through the wrappers.
/// </summary>
[TestFixture]
public class GeneticCodeToolsTests
{
    private const string Protein = "MKWAGLRSTPQHWYVFNDECIKLMWPASGTRHQEDWNKLY";

    // Table 4 back-translation: every W is TGA (a stop in the Standard code).
    private static string Dna()
    {
        var codon = new Dictionary<char, string>
        {
            ['A'] = "GCT", ['C'] = "TGT", ['D'] = "GAT", ['E'] = "GAA", ['F'] = "TTT", ['G'] = "GGT", ['H'] = "CAT", ['I'] = "ATT",
            ['K'] = "AAA", ['L'] = "CTG", ['M'] = "ATG", ['N'] = "AAT", ['P'] = "CCT", ['Q'] = "CAG", ['R'] = "CGT", ['S'] = "TCT",
            ['T'] = "ACT", ['V'] = "GTT", ['W'] = "TGA", ['Y'] = "TAT",
        };
        return "ACGTTGCA" + string.Concat(Protein.Select(a => codon[a])) + "TTGACCAG";
    }

    private static List<NamedSequence> Asm() => new() { new("c", Dna()) };

    [Test]
    public void FindProteinMarkerHits_Table4_FindsExactGene_StandardDoesNot()
    {
        var t4 = ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), maxEValue: 10, geneticCode: 4).Items;
        var t1 = ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), maxEValue: 10).Items;
        Assert.That(t4.Max(h => h.Identity), Is.EqualTo(1.0));
        Assert.That(t1.Count == 0 || t1.Max(h => h.Identity) < 1.0);
    }

    [Test]
    public void AssessProteinCompleteness_Table4_Complete_AcceptsGeneticCode()
    {
        var m = new List<NamedSequence> { new("g", Protein) };
        var r = ChromosomeTools.AssessProteinCompleteness(Asm(), m, identityThreshold: 1.0, minLengthFraction: 1.0, geneticCode: 4);
        var s = ChromosomeTools.AssessProteinCompleteness(Asm(), m, identityThreshold: 1.0, minLengthFraction: 1.0);
        // the Standard-code local alignment bridges the TGA stops, so it is also complete; only the table-4 search is exact
        Assert.That((r.Complete, s.Complete), Is.EqualTo((1, 1)));
    }

    [Test]
    public void SplicedTools_AcceptGeneticCode()
    {
        var hits = ChromosomeTools.FindSplicedProteinHits(Protein, Asm(), geneticCode: 4).Items;
        Assert.That(hits, Is.Not.Empty);
        var r = ChromosomeTools.AssessSplicedProteinCompleteness(Asm(), new List<NamedSequence> { new("g", Protein) }, geneticCode: 4);
        Assert.That(r.Complete, Is.EqualTo(1));
    }

    [Test]
    public void UnknownGeneticCode_ThrowsArgumentOutOfRange_OnEveryTool()
    {
        var m = new List<NamedSequence> { new("g", Protein) };
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, Asm(), geneticCode: 99));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AssessProteinCompleteness(Asm(), m, geneticCode: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindSplicedProteinHits(Protein, Asm(), geneticCode: 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AssessSplicedProteinCompleteness(Asm(), m, geneticCode: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AssessProfileCompleteness(Asm(), new List<NamedSequence>(), "", "", 1, 99));
    }

    [Test]
    public void EvaluateAssemblyReference_AmbiguityUsage_NoneOneAll()
    {
        var reference = new List<NamedSequence> { new("r", new string('A', 20000)) };
        var assembly = new List<NamedSequence> { new("c", new string('A', 1000)) };
        var al = new List<GenomeAssemblyAnalyzer.ReferenceAlignment> { new("r", "c", 1, 1000, 1, 1000, 100), new("r", "c", 5001, 6000, 1, 1000, 100) };
        var one = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, al, circularReference: false);
        var none = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, al, circularReference: false, ambiguityUsage: "none");
        var all = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, al, circularReference: false, ambiguityUsage: "ALL");
        Assert.Multiple(() =>
        {
            Assert.That((one.AlignedReferenceBases, none.AlignedReferenceBases, all.AlignedReferenceBases), Is.EqualTo((1000L, 0L, 2000L)));
            Assert.That(all.AmbiguousExtraBases, Is.EqualTo(1000));
        });
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EvaluateAssemblyReference(reference, assembly, al, ambiguityUsage: "some"));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.EvaluateAssemblyReference(reference, assembly, al, ambiguityScore: 1.5));
    }
}
