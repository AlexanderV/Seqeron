using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (B10 R4-WP10b, F620-F623): <c>map_miniprot_protein</c> and <c>find_spliced_protein_hits</c> with search = miniprot
/// delegate to GenomeAssemblyAnalyzer.MapMiniprotProtein / FindSplicedProteinHits (SplicedSearch.Miniprot).
/// </summary>
[TestFixture]
public class MiniprotSearchToolsTests
{
    private static (string Protein, string Contig) Planted()
    {
        var rng = new Random(5);
        const string aa = "ARNDCQEGHILKMFPSTWYV";
        string protein = new(Enumerable.Range(0, 80).Select(_ => aa[rng.Next(20)]).ToArray());
        var gc = Seqeron.Genomics.Core.GeneticCode.Standard;
        var codons = new Dictionary<char, string>();
        foreach (var c in from x in "ACGT" from y in "ACGT" from z in "ACGT" select $"{x}{y}{z}")
            codons.TryAdd(gc.Translate(c), c);
        string cds = string.Concat(protein.Select(a => codons[a]));
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string gene = cds[..99] + "GT" + Rand(70) + "AG" + cds[99..];
        return (protein, Rand(600) + gene + Rand(600));
    }

    [Test]
    public void MapMiniprotProtein_Binding_ReportsTheRegionAndItsWindow()
    {
        var (protein, contig) = Planted();
        var r = ChromosomeTools.MapMiniprotProtein(protein, [new("chr", contig)], modBit: 0, minOrfLength: 20, maxIntron: 3000, kmer2: 4);
        Assert.Multiple(() =>
        {
            Assert.That(r.BlockCount, Is.EqualTo(2 * ((contig.Length + 255) / 256)));
            Assert.That(r.KmerBlockPairs, Is.GreaterThan(0));
            Assert.That(r.QuerySketchSize, Is.EqualTo(protein.Length - 5));
            Assert.That(r.ChainCount, Is.GreaterThan(0));
            Assert.That(r.Regions, Is.Not.Empty);
            var best = r.Regions[0];
            Assert.That(best.SequenceId, Is.EqualTo("chr"));
            Assert.That(best.Strand, Is.EqualTo('+'));
            Assert.That(best.Start, Is.InRange(570, 630));
            Assert.That(best.WindowAligned, Is.True);
            Assert.That(best.WindowStart, Is.LessThanOrEqualTo(best.Start));
            Assert.That(best.WindowEnd, Is.GreaterThanOrEqualTo(best.End));
        });
    }

    [Test]
    public void FindSplicedProteinHits_Binding_MiniprotSearch_FindsTwoExonsOneGtAgIntron()
    {
        var (protein, contig) = Planted();
        var hit = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotModBit: 0, miniprotMinOrfLength: 20,
            miniprotMaxIntron: 3000, miniprotKmer2: 4).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Exons, Has.Count.EqualTo(2));
            Assert.That(hit.Introns, Is.EqualTo(new[] { "GT-AG" }));
            Assert.That(hit.Hit.Coverage, Is.GreaterThan(0.95));
        });
    }

    [Test]
    public void Binding_Validation()
    {
        var (protein, contig) = Planted();
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "blast"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.MapMiniprotProtein(null!, [new("chr", contig)]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.MapMiniprotProtein(" ", [new("chr", contig)]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.MapMiniprotProtein(protein, null!));
        Assert.That(ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)]).Items, Is.Not.Null);
    }
}
