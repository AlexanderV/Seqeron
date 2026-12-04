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
}
