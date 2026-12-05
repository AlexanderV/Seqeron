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

    [Test]
    public void FindSplicedProteinHits_Binding_MiniprotKernelOptions_ReachTheAlignmentKernel()
    {
        var (protein, contig) = Planted();
        var def = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotModBit: 0, miniprotMinOrfLength: 20,
            miniprotMaxIntron: 3000, miniprotKmer2: 4).Items.Single();
        // dp_max (substitutions minus gaps, no intron / splice terms) is reported next to the score (dp_score, with the intron open 29 + splice terms)
        Assert.That(def.DpMax, Is.GreaterThan(def.Score));
        // a larger intron-open penalty lowers the score of a spliced hit by the difference but keeps dp_max
        var dearer = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotModBit: 0, miniprotMinOrfLength: 20,
            miniprotMaxIntron: 3000, miniprotKmer2: 4, miniprotIntronOpen: 35).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(dearer.Exons, Has.Count.EqualTo(2));
            Assert.That(dearer.Score, Is.EqualTo(def.Score - 6));
            Assert.That(dearer.DpMax, Is.EqualTo(def.DpMax));
        });
        // external splice scores (--spsc): positions without a score pay the null bonus (+7 on donor and acceptor) and the intron open rises by 10
        // (mp_set_spsc), so a sparse track makes the intron dearer; scores at the planted donor (first intron base 699) and acceptor (first base after
        // the intron, 773) keep the two-exon structure
        var sparse = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotModBit: 0, miniprotMinOrfLength: 20,
            miniprotMaxIntron: 3000, miniprotKmer2: 4, spliceScores: [new SpliceSiteScore("chr", 3, "+", "D", 2)]).Items.Single();
        Assert.That(sparse.Exons, Has.Count.EqualTo(1), "an unscored intron costs 10 + 7 + 7 more than without a track");
        var covered = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotModBit: 0, miniprotMinOrfLength: 20,
            miniprotMaxIntron: 3000, miniprotKmer2: 4,
            spliceScores: [new SpliceSiteScore("chr", 699, "+", "D", 8), new SpliceSiteScore("chr", 773, "+", "A", 8)]).Items.Single();
        Assert.That(covered.Exons.Select(e => (e.Start, e.End)), Is.EqualTo(def.Exons.Select(e => (e.Start, e.End))));
        Assert.That(covered.Introns, Is.EqualTo(def.Introns));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotFrameshift: 300));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot", miniprotSpliceModel: 7));
    }
}
