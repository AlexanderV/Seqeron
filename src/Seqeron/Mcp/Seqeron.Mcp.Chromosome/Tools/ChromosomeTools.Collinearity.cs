using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Mcp.Chromosome.Models;
using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tools;

// MCScanX tools over ChromosomeAnalyzer.
public partial class ChromosomeTools
{
    [McpServerTool(Name = "find_collinear_blocks", Title = "Synteny — MCScanX blocks between genomes", ReadOnly = true)]
    [Description("Collinear blocks between two genomes with the algorithm and default cutoffs of MCScanX (-b 2), with score, E-value and gene pairs. Gaps are counted in genes: give all annotated genes. For cutoffs in Mb and a number of pairs, or as input of detect_rearrangements, use find_synteny_blocks.")]
    public static CollinearBlocksResult FindCollinearBlocks(
        [Description("Homologous gene pairs across the two genomes.")] IReadOnlyList<OrthologPair> orthologPairs,
        [Description("All genes of the first genome (chromosome, start, gene). Omitted: only the genes in the pairs count as gaps.")] IReadOnlyList<GeneLocation>? species1Genes = null,
        [Description("All genes of the second genome.")] IReadOnlyList<GeneLocation>? species2Genes = null,
        [Description("Score of a gene pair (MCScanX -k, default 50).")] int matchScore = 50,
        [Description("Score cutoff in gene pairs (-s, default 5).")] int matchSize = 5,
        [Description("Score of one intervening gene (<= 0; -g, default -1).")] int gapPenalty = -1,
        [Description("Most intervening genes between neighbouring pairs (-m, default 25).")] int maxGaps = 25,
        [Description("Blocks with an E-value of at least this are dropped (-e, default 1e-5).")] double maxEValue = 1e-5,
        [Description("Matches of a gene to partners at most this many genes apart are collapsed (-w, default 5).")] int overlapWindow = 5)
    {
        RequireItems(orthologPairs);
        RequireItems(species1Genes);
        RequireItems(species2Genes);
        ArgumentNullException.ThrowIfNull(orthologPairs);
        return ToResult(SourceCa.FindCollinearBlocks(orthologPairs.Select(ToTuple),
            species1Genes?.Select(ToTuple), species2Genes?.Select(ToTuple),
            new CollinearityChainer.Options(matchScore, matchSize, gapPenalty, maxGaps, maxEValue, overlapWindow)));
    }

    [McpServerTool(Name = "find_collinear_blocks_within_genome", Title = "Synteny — MCScanX blocks within a genome", ReadOnly = true)]
    [Description("Duplicated segments of one genome: collinear blocks among homologous gene pairs of the same genome with the algorithm and default cutoffs of MCScanX (-b 1). A segment paired with itself (tandem array) is not reported.")]
    public static CollinearBlocksResult FindCollinearBlocksWithinGenome(
        [Description("Homologous gene pairs of the genome, in any order.")] IReadOnlyList<OrthologPair> paralogPairs,
        [Description("All genes of the genome (chromosome, start, gene). Omitted: only the genes in the pairs count as gaps.")] IReadOnlyList<GeneLocation>? genes = null,
        [Description("Score of a gene pair (MCScanX -k, default 50).")] int matchScore = 50,
        [Description("Score cutoff in gene pairs (-s, default 5).")] int matchSize = 5,
        [Description("Score of one intervening gene (<= 0; -g, default -1).")] int gapPenalty = -1,
        [Description("Most intervening genes between neighbouring pairs (-m, default 25).")] int maxGaps = 25,
        [Description("Blocks with an E-value of at least this are dropped (-e, default 1e-5).")] double maxEValue = 1e-5,
        [Description("Matches of a gene to partners at most this many genes apart are collapsed (-w, default 5).")] int overlapWindow = 5)
    {
        RequireItems(paralogPairs);
        RequireItems(genes);
        ArgumentNullException.ThrowIfNull(paralogPairs);
        return ToResult(SourceCa.FindCollinearBlocksWithinGenome(paralogPairs.Select(ToTuple), genes?.Select(ToTuple),
            new CollinearityChainer.Options(matchScore, matchSize, gapPenalty, maxGaps, maxEValue, overlapWindow)));
    }

    [McpServerTool(Name = "align_collinear_blocks", Title = "Synteny — Multiple alignment of blocks", ReadOnly = true)]
    [Description("Lay all collinear blocks beside every gene as reference (progressive multiple alignment of MCScanX). depth is the number of blocks that contain the gene, i.e. its duplication depth.")]
    public static CollinearRowsResult AlignCollinearBlocks(
        [Description("Blocks from find_collinear_blocks or find_collinear_blocks_within_genome, or both.")] IReadOnlyList<CollinearBlockItem> blocks,
        [Description("All genes of the genomes (chromosome, start, gene); names must be unique.")] IReadOnlyList<GeneLocation> genes)
    {
        RequireItems(blocks);
        RequireItems(genes);
        ArgumentNullException.ThrowIfNull(blocks);
        ArgumentNullException.ThrowIfNull(genes);
        return new(SourceCa.AlignCollinearBlocks(
            blocks.Select(b => new SourceCa.CollinearBlock(
                b.Block, b.Score, b.EValue, b.GenePairs.Select(p => (p.Gene1, p.Gene2)).ToList())).ToList(),
            genes.Select(ToTuple)));
    }

    [McpServerTool(Name = "find_tandem_pairs", Title = "Synteny — Tandem gene pairs", ReadOnly = true)]
    [Description("Tandem duplicates: the homologous gene pairs that are direct neighbours on their chromosome, each pair once (MCScanX .tandem file).")]
    public static TandemPairsResult FindTandemPairs(
        [Description("Homologous gene pairs (gene1, gene2).")] IReadOnlyList<GenePair> homologousPairs,
        [Description("All genes of the genomes (chromosome, start, gene); names must be unique.")] IReadOnlyList<GeneLocation> genes)
    {
        RequireItems(homologousPairs);
        RequireItems(genes);
        ArgumentNullException.ThrowIfNull(homologousPairs);
        ArgumentNullException.ThrowIfNull(genes);
        return new(SourceCa.FindTandemPairs(homologousPairs.Select(p => (p.Gene1, p.Gene2)), genes.Select(ToTuple))
            .Select(p => new GenePair(p.Gene1, p.Gene2)).ToList());
    }

    private static CollinearBlocksResult ToResult(IEnumerable<SourceCa.CollinearBlock> blocks) =>
        new(blocks.Select(b => new CollinearBlockItem(
            b.Block, b.Score, b.EValue, b.GenePairs.Select(p => new GenePair(p.Gene1, p.Gene2)).ToList())).ToList());

    private static (string Chr1, int Start1, int End1, string Gene1, string Chr2, int Start2, int End2, string Gene2) ToTuple(
        OrthologPair p) => (p.Chr1, p.Start1, p.End1, p.Gene1, p.Chr2, p.Start2, p.End2, p.Gene2);

    private static (string Chromosome, int Start, string Gene) ToTuple(GeneLocation g) => (g.Chromosome, g.Start, g.Gene);
}
