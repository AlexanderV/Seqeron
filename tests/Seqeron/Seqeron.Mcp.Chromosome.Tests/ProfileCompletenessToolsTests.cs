using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>ASSEMBLY-COMPLETE-001 (A11-1): <c>assess_profile_completeness</c> delegates to GenomeAssemblyAnalyzer.AssessProfileCompleteness.</summary>
[TestFixture]
public class ProfileCompletenessToolsTests
{
    private static string Sh3()
    {
        using var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return new StreamReader(s).ReadToEnd();
    }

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

    [Test]
    public void AssessProfileCompleteness_Binding_ClassifiesSingleAndMissing()
    {
        string gene = "TAATTAGTAATTAATTA" + BackTranslate("VALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPS") + "TAATTAGTAATTAATTA";
        var profiles = new List<NamedSequence> { new("SH3_1", Sh3()) };
        var present = ChromosomeTools.AssessProfileCompleteness([new("c", "GGGGGGGGGG" + gene + "GGGGGGGGGG")], profiles, "SH3_1 15\n", "SH3_1 0.1 4 48\n");
        Assert.That((present.TotalGenes, present.CompleteSingleCopy, present.Missing), Is.EqualTo((1, 1, 0)));
        var absent = ChromosomeTools.AssessProfileCompleteness([new("c", new string('A', 300))], profiles, "SH3_1 15\n", "SH3_1 0.1 4 48\n");
        Assert.That((absent.TotalGenes, absent.Missing), Is.EqualTo((1, 1)));
    }

    [Test]
    public void AssessProfileCompleteness_InvalidArguments_Throw()
    {
        var p = new List<NamedSequence> { new("SH3_1", Sh3()) };
        var a = new List<NamedSequence> { new("c", "ACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(null!, p, "x 1", "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(a, null!, "x 1", "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(a, p, null!, "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(a, p, "x 1", null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(a, p, "x 1", "x 0 1 1", 0));
    }

    [Test]
    public void AssessProfileCompleteness_Odb12Versions_AndFilterOptions_Bind()
    {
        string gene = "TAATTAGTAATTAATTA" + BackTranslate("VALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPS") + "TAATTAGTAATTAATTA";
        var profiles = new List<NamedSequence> { new("SH3_1", Sh3()) };
        var asm = new List<NamedSequence> { new("c", "GGGGGGGGGG" + gene + "GGGGGGGGGG") };
        var legacy = ChromosomeTools.AssessProfileCompleteness(asm, profiles, "SH3_1 15\n", "", datasetVersion: "odb12");
        Assert.That(legacy.TotalGenes, Is.EqualTo(1));
        var v2 = ChromosomeTools.AssessProfileCompleteness(asm, profiles, "SH3_1 15\n", "SH3_1 48 4\n", datasetVersion: "odb12.2");
        Assert.That(v2.TotalGenes, Is.EqualTo(1));
        var max = ChromosomeTools.AssessProfileCompleteness(asm, profiles, "SH3_1 15\n", "SH3_1 0.1 4 48\n", hmmerFilters: false);
        Assert.That((max.TotalGenes, max.CompleteSingleCopy), Is.EqualTo((1, 1)));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(asm, profiles, "SH3_1 15\n", "x", datasetVersion: "odb99"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProfileCompleteness(asm, profiles, "SH3_1 15\n", "SH3_1 0.1 4 48\n", f1: -1));
    }

    [Test]
    public void ParseBuscoLengthCutoffs_Odb12_2_ReturnsMedianAndScaledMad()
    {
        var r = ChromosomeTools.ParseBuscoLengthCutoffs("1at1 250.5 12.3\n2at1 100 0\n", "odb12.2");
        Assert.That(r.Items.Select(c => (c.Id, c.MeanLength, c.Sigma)), Is.EqualTo(new[] { ("1at1", 250.5, 12.3), ("2at1", 100.0, 0.0) }));
        var odb10 = ChromosomeTools.ParseBuscoLengthCutoffs("1at1 0.2 0 300.5\n");
        Assert.That(odb10.Items.Single().Sigma, Is.EqualTo(1.0));
    }
}
