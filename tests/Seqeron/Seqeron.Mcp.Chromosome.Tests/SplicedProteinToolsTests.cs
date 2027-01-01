using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-3b): <c>find_spliced_protein_hits</c> and <c>assess_spliced_protein_completeness</c> delegate to
/// GenomeAssemblyAnalyzer.FindSplicedProteinHits / AssessSplicedProteinCompleteness (miniprot-model spliced alignment).
/// </summary>
[TestFixture]
public class SplicedProteinToolsTests
{
    private const string Protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY";
    private const string Intron = "GTAAGTATGCATGCATGCATTTCTCTTTCTCTTTCCAG";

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

    private static string Gene()
    {
        string cds = BackTranslate(Protein);
        return "ACGTTGCA" + cds[..150] + Intron + cds[150..] + "TTGACCAG";
    }

    [Test]
    public void FindSplicedProteinHits_Binding_TwoExonsOneGtAgIntron()
    {
        var hit = ChromosomeTools.FindSplicedProteinHits(Protein, [new("scaf", Gene())]).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Hit.Strand, Is.EqualTo('+'));
            Assert.That(hit.Introns, Is.EqualTo(new[] { "GT-AG" }));
            Assert.That(hit.Exons, Has.Count.EqualTo(2));
            Assert.That(hit.Exons[0].Start, Is.EqualTo(8));
            Assert.That(hit.Exons[0].End, Is.EqualTo(8 + 150 - 1));
            Assert.That(hit.Exons[1].Start, Is.EqualTo(8 + 150 + Intron.Length));
            Assert.That(hit.Hit.Coverage, Is.GreaterThan(0.98));
        });
    }

    [Test]
    public void AssessSplicedProteinCompleteness_Binding_ClassifiesComplete()
    {
        var r = ChromosomeTools.AssessSplicedProteinCompleteness([new("scaf", Gene())], [new("g", Protein)]);
        Assert.That((r.CompleteSingleCopy, r.Missing), Is.EqualTo((1, 0)));
    }

    /// <summary>Spliced hits carry no bit score / E-value (NaN); the server's JSON options must still serialize them.</summary>
    [Test]
    public void FindSplicedProteinHits_Result_SerializesWithServerJsonOptions()
    {
        var result = ChromosomeTools.FindSplicedProteinHits(Protein, [new("scaf", Gene())]);
        string json = System.Text.Json.JsonSerializer.Serialize(result, ModelContextProtocol.McpJsonUtilities.DefaultOptions);
        using var doc = System.Text.Json.JsonDocument.Parse(json);
        var hit = doc.RootElement.GetProperty("items")[0].GetProperty("hit");
        Assert.Multiple(() =>
        {
            Assert.That(hit.GetProperty("bitScore").GetString(), Is.EqualTo("NaN"));
            Assert.That(hit.GetProperty("eValue").GetString(), Is.EqualTo("NaN"));
        });
    }

    [Test]
    public void SplicedTools_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(null!, [new("a", "ACGT")]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(Protein, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(Protein, [new("a", "ACGT")], minIntron: 2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(Protein, [new("a", "ACGT")], minIntron: 30, maxIntron: 5));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessSplicedProteinCompleteness(null!, [new("g", Protein)]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessSplicedProteinCompleteness([new("a", "ACGT")], [new("g", Protein)], identityThreshold: 2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessSplicedProteinCompleteness([new("a", "ACGT")], [new("g", Protein)], seedMaxEValue: 0));
    }

    /// <summary>R7-WP3 (F727): <c>miniprotNoSplicing</c> (-S) and <c>miniprotDebugAlignFilterOff</c> (--dbg-aflt) reach the analyzer options.</summary>
    [Test]
    public void FindSplicedProteinHits_MiniprotNoSplicingAndDbgAflt_DelegateToTheOptions()
    {
        string unspliced = "ACGTTGCA" + BackTranslate(Protein) + "TTGACCAG";
        var asm = new[] { new NamedSequence("scaf", unspliced) };
        var tool = ChromosomeTools.FindSplicedProteinHits(Protein, asm, search: "miniprot", miniprotNoSplicing: true, miniprotDebugAlignFilterOff: true);
        var direct = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.FindSplicedProteinHits(Protein, [("scaf", unspliced)], search: Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.SplicedSearch.Miniprot,
            miniprotMap: Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.MiniprotMapOptions.NoSplicing() with { DebugAlignFilterOff = true });
        Assert.That(tool.Items.Select(h => (h.Hit.Start, h.Hit.End, h.Hit.Strand)), Is.EqualTo(direct.Select(h => (h.Hit.Start, h.Hit.End, h.Hit.Strand))));
        Assert.That(tool.Items, Has.Count.EqualTo(1));
        Assert.That(tool.Items[0].Hit.Coverage, Is.GreaterThan(0.95));
    }
}
