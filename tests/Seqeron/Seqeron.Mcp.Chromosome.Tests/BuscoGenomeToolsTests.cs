using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>ASSEMBLY-COMPLETE-001 (R10-WP5): <c>assess_busco_genome_completeness</c> delegates to GenomeAssemblyAnalyzer.AssessBuscoGenomeCompleteness.</summary>
[TestFixture]
public class BuscoGenomeToolsTests
{
    private static string Sh3()
    {
        using var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return new StreamReader(s).ReadToEnd();
    }

    [Test]
    public void AssessBuscoGenomeCompleteness_Binding_MatchesLibraryAndHandlesNoHits()
    {
        var asm = new List<NamedSequence> { new("c", new string('A', 400)) };
        var refs = new List<NamedSequence> { new("1at1_0:1", "MKQVALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPSGGSRAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA") };
        var profiles = new List<NamedSequence> { new("1at1", Sh3()) };
        var r = ChromosomeTools.AssessBuscoGenomeCompleteness(asm, refs, profiles, "1at1 15\n", "1at1 0 4 48\n");
        var lib = GenomeAssemblyAnalyzer.AssessBuscoGenomeCompleteness(asm.Select(s => (s.Id, s.Sequence)), refs.Select(s => (s.Id, s.Sequence)),
            profiles.Select(s => (s.Id, s.Sequence)), "1at1 15\n", "1at1 0 4 48\n");
        Assert.That(r.Summary, Is.EqualTo(lib.Summary));
        Assert.That((r.Summary.TotalGenes, r.Summary.Missing), Is.EqualTo((1, 1)));
        Assert.That(r.Genes, Is.Empty);
    }

    [Test]
    public void AssessBuscoGenomeCompleteness_InvalidArguments_Throw()
    {
        var a = new List<NamedSequence> { new("c", "ACGT") };
        var p = new List<NamedSequence> { new("1at1", Sh3()) };
        var refs = new List<NamedSequence> { new("1at1_0", "MAAAA") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(null!, refs, p, "x 1", "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, null!, p, "x 1", "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, refs, null!, "x 1", "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, refs, p, null!, "x 0 1 1"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, refs, p, "x 1", null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, refs, p, "x 1", "x 0 1 1", datasetVersion: "bogus"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoGenomeCompleteness(a, refs, p, "x 1", "x 0 1 1", stopCodonSource: "bogus"));
    }
}
