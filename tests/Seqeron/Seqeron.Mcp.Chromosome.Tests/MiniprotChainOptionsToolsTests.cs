using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// B10 audit p43 (MCP/library option parity): <c>map_miniprot_protein</c> and <c>find_spliced_protein_hits</c> expose the miniprot
/// seeding / chaining / output options (-c -g -e -n -m --max-skip -w -p -N --outc --outn -C --ie-coef --no-pre-chain) that
/// <see cref="SourceGa.MiniprotMapOptions"/> already implements.
/// </summary>
[TestFixture]
public class MiniprotChainOptionsToolsTests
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
    public void MapMiniprotProtein_ChainingOptions_ReachTheLibrary()
    {
        var (protein, contig) = Planted();
        MiniprotMappingResult Map(int minChainCount = 3, int minChainScore = 0, int maxOccurrence = 20000) => ChromosomeTools.MapMiniprotProtein(
            protein, [new("chr", contig)], modBit: 0, minOrfLength: 20, maxIntron: 3000, kmer2: 4,
            minChainCount: minChainCount, minChainScore: minChainScore, maxOccurrence: maxOccurrence);

        Assert.Multiple(() =>
        {
            Assert.That(Map().Regions, Is.Not.Empty);
            Assert.That(Map(minChainCount: 10_000).Regions, Is.Empty); // -n
            Assert.That(Map(minChainScore: 1_000_000).Regions, Is.Empty); // -m
            Assert.Throws<ArgumentException>(() => Map(maxOccurrence: 0)); // -c: at least 1
        });
    }

    [Test]
    public void FindSplicedProteinHits_OutputOptions_EqualTheLibraryCall()
    {
        var (protein, contig) = Planted();
        var tool = ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot",
            miniprotModBit: 0, miniprotMinOrfLength: 20, miniprotMaxIntron: 3000, miniprotPrimaryRatio: 0.3, miniprotMaxSecondary: 5,
            miniprotMaxExtension: 500, miniprotSpliceScale: 0.5);
        var library = SourceGa.FindSplicedProteinHits(protein, [("chr", contig)], search: SourceGa.SplicedSearch.Miniprot,
            geneticCode: Seqeron.Genomics.Core.GeneticCode.Standard,
            miniprotIndex: new SourceGa.MiniprotIndexOptions { ModBit = 0, MinAaLength = 20 },
            miniprotMap: new SourceGa.MiniprotMapOptions
            {
                MaxIntron = 3000, PrimaryRatio = 0.3f, BestN = 5, MaxExtension = 500, SpliceScale = 0.5f,
            });

        Assert.Multiple(() =>
        {
            Assert.That(tool.Items, Is.Not.Empty);
            Assert.That(tool.Items.Select(h => h.ToString()), Is.EqualTo(library.Select(h => h.ToString())));
            Assert.That(ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], search: "miniprot",
                miniprotModBit: 0, miniprotMinOrfLength: 20, miniprotMaxIntron: 3000, miniprotOutCount: 0).Items, Is.Empty); // --outn
        });
    }

    [Test]
    public void ChainingOptions_OutOfRange_AreArgumentErrors()
    {
        var (protein, contig) = Planted();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ChromosomeTools.MapMiniprotProtein(protein, [new("chr", contig)], maxSecondary: -1));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.MapMiniprotProtein(protein, [new("chr", contig)], primaryRatio: 1.5));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSplicedProteinHits(protein, [new("chr", contig)], miniprotOutCoverage: 2));
        });
    }
}
