using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R3-WP6b: (1) the miniprot stop accounting fields of <c>find_spliced_protein_hits</c> / <c>align_protein_to_window</c>
/// (n_stop, dist_stop, terminal stop_codon); (2) the <c>sumStatistics</c> option (F370 default true) of
/// <c>find_protein_marker_hits</c> / <c>assess_protein_completeness</c> is forwarded to the library: false gives the plain
/// Spouge E-value, true the BLAST_LinkHsps sum-statistics value.
/// </summary>
[TestFixture]
public class SplicedStopAndSumStatisticsToolsTests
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

    private static string Gene(string afterCds)
    {
        string cds = BackTranslate(Protein);
        return "ACGTTGCA" + cds[..150] + Intron + cds[150..] + afterCds;
    }

    [Test]
    public void FindSplicedProteinHits_Binding_TerminalStopPresent()
    {
        var hit = ChromosomeTools.FindSplicedProteinHits(Protein, [new("scaf", Gene("TAAGACCAG"))]).Items.Single();
        int lastExonEnd = hit.Exons[^1].End;
        Assert.Multiple(() =>
        {
            Assert.That(hit.StopCodons, Is.EqualTo(0));
            Assert.That(hit.ExonStopCodons, Is.EqualTo(new[] { 0, 0 }));
            Assert.That(hit.DistStop, Is.EqualTo(0));
            Assert.That(hit.TerminalStop, Is.Not.Null);
            Assert.That((hit.TerminalStop!.Value.Start, hit.TerminalStop.Value.End), Is.EqualTo((lastExonEnd + 1, lastExonEnd + 3)));
        });
    }

    [Test]
    public void FindSplicedProteinHits_Binding_NoTerminalStop_WhenSenseCodonFollows()
    {
        var hit = ChromosomeTools.FindSplicedProteinHits(Protein, [new("scaf", Gene("GCTGACCAG"))]).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.TerminalStop, Is.Null);
            Assert.That(hit.DistStop, Is.Not.EqualTo(0));
        });
    }

    [Test]
    public void FindSplicedProteinHits_Binding_InternalStopIsCounted_OnMinusStrand()
    {
        string cds = BackTranslate(Protein);
        string withStop = cds[..(3 * 20)] + "TAG" + cds[(3 * 21)..];
        string gene = "ACGTTGCA" + withStop[..150] + Intron + withStop[150..] + "TAAGACCAG";
        string contig = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(gene);
        var hit = ChromosomeTools.FindSplicedProteinHits(Protein, [new("scaf", contig)]).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Hit.Strand, Is.EqualTo('-'));
            Assert.That(hit.StopCodons, Is.EqualTo(1));
            Assert.That(hit.ExonStopCodons, Is.EqualTo(new[] { 1, 0 }));
            Assert.That(hit.TerminalStop, Is.Not.Null);
            Assert.That(hit.TerminalStop!.Value.End, Is.EqualTo(hit.Exons[^1].Start - 1));
        });
    }

    [Test]
    public void AlignProteinToWindow_Binding_StopFields()
    {
        string cds = BackTranslate(Protein);
        var a = ChromosomeTools.AlignProteinToWindow(Protein, "GGCC" + cds + "TGAGGCC");
        var b = ChromosomeTools.AlignProteinToWindow(Protein, "GGCC" + cds + "GCCGCCGCCTGAGGC");
        Assert.Multiple(() =>
        {
            Assert.That(a.Aligned, Is.True);
            Assert.That((a.StopCodons, a.DistStop, a.HasTerminalStop), Is.EqualTo((0, 0, true)));
            Assert.That((b.StopCodons, b.DistStop, b.HasTerminalStop), Is.EqualTo((0, 9, false)));
        });
        Assert.That(ChromosomeTools.AlignProteinToWindow(Protein, "ACGT").HasTerminalStop, Is.False);
    }

    private static List<NamedSequence> Asm() => [new("scaf", "ACGTTGCA" + BackTranslate(Protein) + "TTGACCAG")];

    [Test]
    public void FindProteinMarkerHits_SumStatisticsOption_IsForwarded_FalseGivesPlainSpougeEValue()
    {
        var asm = Asm();
        var plain = ChromosomeTools.FindProteinMarkerHits(Protein, asm, sumStatistics: false).Items.Single();
        var sum = ChromosomeTools.FindProteinMarkerHits(Protein, asm, sumStatistics: true).Items.Single();
        var byDefault = ChromosomeTools.FindProteinMarkerHits(Protein, asm).Items.Single();
        var libPlain = SourceGa.FindProteinMarkerHits(Protein, asm.Select(s => (s.Id, s.Sequence)), sumStatistics: false).Single();
        var libSum = SourceGa.FindProteinMarkerHits(Protein, asm.Select(s => (s.Id, s.Sequence)), sumStatistics: true).Single();
        Assert.Multiple(() =>
        {
            Assert.That(plain.EValue, Is.EqualTo(libPlain.EValue));
            Assert.That(sum.EValue, Is.EqualTo(libSum.EValue));
            Assert.That(byDefault.EValue, Is.EqualTo(libSum.EValue), "F370: sum statistics are the default");
            Assert.That(plain.EValue, Is.Not.EqualTo(sum.EValue));
            Assert.That(plain.EValue, Is.GreaterThan(sum.EValue), "plain Spouge E-value is larger (the /0.9 and n = floor(frameLen/3) of BLAST_LinkHsps lower the sum-statistics value)");
        });
    }

    [Test]
    public void AssessProteinCompleteness_SumStatisticsOption_IsForwarded()
    {
        var asm = Asm();
        double ePlain = ChromosomeTools.FindProteinMarkerHits(Protein, asm, sumStatistics: false, extension: "exhaustive").Items.Single().EValue;
        double eSum = ChromosomeTools.FindProteinMarkerHits(Protein, asm, sumStatistics: true, extension: "exhaustive").Items.Single().EValue;
        double cutoff = Math.Sqrt(ePlain * eSum); // between the two statistics
        var markers = new List<NamedSequence> { new("m", Protein) };
        // the exhaustive engine filters the final E-values only; the default X-drop engine additionally reaps preliminary E-values with
        // n = nucleotide length / 3 (next test), so this option test pins the engine
        var withSum = ChromosomeTools.AssessProteinCompleteness(asm, markers, maxEValue: cutoff, extension: "exhaustive");
        var plain = ChromosomeTools.AssessProteinCompleteness(asm, markers, maxEValue: cutoff, sumStatistics: false, extension: "exhaustive");
        Assert.Multiple(() =>
        {
            Assert.That(withSum.Complete, Is.EqualTo(1), "default sumStatistics = true keeps the hit");
            Assert.That(plain.Complete, Is.EqualTo(0), "sumStatistics = false: the plain E-value exceeds the cut-off");
            Assert.That(plain.Missing, Is.EqualTo(1));
        });
    }

    [Test]
    public void AssessProteinCompleteness_DefaultXDropEngine_ReapsPreliminaryEValuesLikeTblastn()
    {
        // tblastn 2.12.0 on this planted exact copy (query = Protein, subject = "ACGTTGCA" + back-translation + "TTGACCAG", -comp_based_stats 0 -seg no):
        // final E 2.27e-68 with sum statistics and 1.11e-67 without; -evalue 1e-66 reports the HSP in both modes, -evalue 5e-68 and 1.1e-67
        // report nothing: the preliminary E-value (Spouge with n = nucleotide length / 3 and the gap-decay divisor) exceeds them.
        var asm = Asm();
        var markers = new List<NamedSequence> { new("m", Protein) };
        Assert.Multiple(() =>
        {
            foreach (bool sum in new[] { true, false })
            {
                Assert.That(ChromosomeTools.AssessProteinCompleteness(asm, markers, maxEValue: 1e-66, sumStatistics: sum, compositionBasedStatistics: "none").Complete, Is.EqualTo(1), $"sum {sum}, 1e-66");
                Assert.That(ChromosomeTools.AssessProteinCompleteness(asm, markers, maxEValue: 5e-68, sumStatistics: sum, compositionBasedStatistics: "none").Complete, Is.EqualTo(0), $"sum {sum}, 5e-68");
            }
        });
    }

    [Test]
    public void FindProteinMarkerHits_ExtensionOption_IsForwarded_AndValidated()
    {
        var asm = Asm();
        var lib = SourceGa.FindProteinMarkerHits(Protein, asm.Select(s => (s.Id, s.Sequence)), extension: SourceGa.ProteinExtension.BlastXDrop);
        var viaMcp = ChromosomeTools.FindProteinMarkerHits(Protein, asm, extension: "BlastXDrop").Items;
        var lower = ChromosomeTools.FindProteinMarkerHits(Protein, asm, extension: "blastxdrop").Items;
        var byDefault = ChromosomeTools.FindProteinMarkerHits(Protein, asm).Items;
        var exhaustiveLib = SourceGa.FindProteinMarkerHits(Protein, asm.Select(s => (s.Id, s.Sequence)), extension: SourceGa.ProteinExtension.Exhaustive);
        var exhaustiveMcp = ChromosomeTools.FindProteinMarkerHits(Protein, asm, extension: "exhaustive").Items;
        Assert.Multiple(() =>
        {
            Assert.That(viaMcp, Is.EqualTo(lib));
            Assert.That(lower, Is.EqualTo(lib));
            Assert.That(byDefault, Is.EqualTo(lib), "R3-WP11 (F460): the default extension is the BLAST+ X-drop pipeline");
            Assert.That(SourceGa.FindProteinMarkerHits(Protein, asm.Select(s => (s.Id, s.Sequence))), Is.EqualTo(lib), "library default = BlastXDrop");
            Assert.That(exhaustiveMcp, Is.EqualTo(exhaustiveLib), "exhaustive stays available explicitly");
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits(Protein, asm, extension: "nonsense"));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessProteinCompleteness(asm, [new("m", Protein)], extension: "42"));
        });
    }

    [Test]
    public void AssessProteinCompleteness_ExtensionOption_IsForwarded()
    {
        var asm = Asm();
        var markers = new List<NamedSequence> { new("m", Protein) };
        var viaMcp = ChromosomeTools.AssessProteinCompleteness(asm, markers, extension: "blastXDrop");
        var lib = SourceGa.AssessProteinCompleteness(asm.Select(s => (s.Id, s.Sequence)), [("m", Protein)], extension: SourceGa.ProteinExtension.BlastXDrop);
        Assert.That((viaMcp.Complete, viaMcp.Fragmented, viaMcp.Missing), Is.EqualTo((lib.Complete, lib.Fragmented, lib.Missing)));
    }
}
