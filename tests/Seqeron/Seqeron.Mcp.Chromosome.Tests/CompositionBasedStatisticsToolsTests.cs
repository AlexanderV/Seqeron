using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R3-WP12 (F470-F477): the <c>compositionBasedStatistics</c> option (tblastn -comp_based_stats) of <c>find_protein_marker_hits</c> and
/// <c>assess_protein_completeness</c> is forwarded to the library, accepts none/mode1/mode2/mode3 (any case) and 0-3, and rejects other values.
/// </summary>
[TestFixture]
public class CompositionBasedStatisticsToolsTests
{
    private const string Aa = "ACDEFGHIKLMNPQRSTVWY";

    private static (string Marker, List<NamedSequence> Assembly) BiasedCase()
    {
        var rng = new Random(424242);
        string favoured = "AGSLE";
        var protein = new System.Text.StringBuilder();
        while (protein.Length < 150)
            protein.Append(rng.NextDouble() < 0.55 ? favoured[rng.Next(favoured.Length)] : Aa[rng.Next(Aa.Length)]);
        string marker = protein.ToString();
        var codon = new Dictionary<char, string>
        {
            ['A'] = "GCT", ['C'] = "TGT", ['D'] = "GAT", ['E'] = "GAA", ['F'] = "TTT", ['G'] = "GGT", ['H'] = "CAT", ['I'] = "ATT", ['K'] = "AAA",
            ['L'] = "CTG", ['M'] = "ATG", ['N'] = "AAT", ['P'] = "CCT", ['Q'] = "CAG", ['R'] = "CGT", ['S'] = "TCT", ['T'] = "ACT", ['V'] = "GTT",
            ['W'] = "TGG", ['Y'] = "TAT",
        };
        // the marker with 25 % substituted residues plus a biased decoy gene
        string mutated = string.Concat(marker.Select(a => rng.NextDouble() < 0.25 ? favoured[rng.Next(favoured.Length)] : a));
        string coding = string.Concat(mutated.Select(a => codon[a]));
        string flank = string.Concat(Enumerable.Range(0, 90).Select(_ => "ACGT"[rng.Next(4)]));
        string decoy = string.Concat(Enumerable.Range(0, 120).Select(_ => codon[rng.NextDouble() < 0.55 ? favoured[rng.Next(favoured.Length)] : Aa[rng.Next(Aa.Length)]]));
        return (marker, [new("c0", flank + coding + flank), new("c1", flank + decoy + flank)]);
    }

    [Test]
    public void FindProteinMarkerHits_CompositionBasedStatisticsOption_IsForwarded_AndValidated()
    {
        var (marker, asm) = BiasedCase();
        var seqs = asm.Select(s => (s.Id, s.Sequence)).ToList();
        var lib2 = SourceGa.FindProteinMarkerHits(marker, seqs, maxEValue: 10, compositionBasedStatistics: SourceGa.CompositionBasedStatistics.Mode2);
        var lib1 = SourceGa.FindProteinMarkerHits(marker, seqs, maxEValue: 10, compositionBasedStatistics: SourceGa.CompositionBasedStatistics.Mode1);
        var libNone = SourceGa.FindProteinMarkerHits(marker, seqs, maxEValue: 10, compositionBasedStatistics: SourceGa.CompositionBasedStatistics.None);
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "mode2").Items, Is.EqualTo(lib2));
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "MODE2").Items, Is.EqualTo(lib2));
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "2").Items, Is.EqualTo(lib2));
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "mode1").Items, Is.EqualTo(lib1));
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "none").Items, Is.EqualTo(libNone));
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, compositionBasedStatistics: "0").Items, Is.EqualTo(libNone));
            Assert.That(lib2, Is.Not.EqualTo(libNone), "composition-based statistics change the hits");
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10).Items, Is.EqualTo(lib2), "R3-WP12: the default is tblastn's -comp_based_stats 2");
            Assert.That(ChromosomeTools.FindProteinMarkerHits(marker, asm, maxEValue: 10, extension: "exhaustive").Items,
                Is.EqualTo(SourceGa.FindProteinMarkerHits(marker, seqs, maxEValue: 10, extension: SourceGa.ProteinExtension.Exhaustive)));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(marker, asm, compositionBasedStatistics: "mode4"));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(asm, [new("m", marker)], compositionBasedStatistics: "nonsense"));
        });
    }

    [Test]
    public void AssessProteinCompleteness_CompositionBasedStatisticsOption_IsForwarded()
    {
        var (marker, asm) = BiasedCase();
        var viaMcp = ChromosomeTools.AssessProteinCompleteness(asm, [new("m", marker)], maxEValue: 10, compositionBasedStatistics: "mode3");
        var lib = SourceGa.AssessProteinCompleteness(asm.Select(s => (s.Id, s.Sequence)), [("m", marker)], maxEValue: 10,
            compositionBasedStatistics: SourceGa.CompositionBasedStatistics.Mode3);
        Assert.That((viaMcp.Complete, viaMcp.Fragmented, viaMcp.Missing), Is.EqualTo((lib.Complete, lib.Fragmented, lib.Missing)));
    }
}
