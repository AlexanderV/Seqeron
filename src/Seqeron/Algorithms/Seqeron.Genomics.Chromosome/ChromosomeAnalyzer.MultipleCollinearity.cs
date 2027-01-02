namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    /// <summary>
    /// Place of a gene in one collinear block.
    /// </summary>
    /// <param name="Block">Index of the block in the input.</param>
    /// <param name="Partner">Gene of the other segment in the same row; null when the block has no pair for the gene.</param>
    public readonly record struct CollinearCell(int Block, string? Partner);

    /// <summary>
    /// Row of a multiple alignment of collinear blocks.
    /// </summary>
    /// <param name="Chromosome">Chromosome of the reference gene.</param>
    /// <param name="Start">Start of the reference gene.</param>
    /// <param name="Gene">Name of the reference gene.</param>
    /// <param name="Columns">Blocks beside the gene; null where a column is empty. Columns after the last block are missing.</param>
    public sealed record CollinearRow(string Chromosome, int Start, string Gene, IReadOnlyList<CollinearCell?> Columns)
    {
        /// <summary>Number of filled columns (the duplication depth of MCScanX): the blocks beside the gene.</summary>
        public int Depth => Columns.Count(c => c is not null);
    }

    /// <summary>
    /// Aligns all collinear blocks against every chromosome as reference, the progressive multiple alignment of MCScanX
    /// (Wang et al. 2012, Nucleic Acids Res. 40:e49; the content of its HTML files; BSD, see CollinearityChainer.LICENSE.md).
    /// </summary>
    /// <remarks>
    /// Both segments of every block are laid beside the genes they cover, by their start, each in the first column that is free
    /// at its first gene. Segments are taken by their first gene (chromosome, start, name), and those with the same first gene in
    /// the order of the blocks, first segment first (MCScanX leaves that order open).
    /// <para>One difference from MCScanX: <c>msa.cc</c> orders segments by start only, so where two genes share a start the
    /// block of the later gene can be overwritten by one that starts at the earlier gene and disappears beside some genes.
    /// Here no block is lost.</para>
    /// </remarks>
    /// <param name="blocks">Blocks of <see cref="FindCollinearBlocks"/> or <see cref="FindCollinearBlocksWithinGenome"/>, or both.</param>
    /// <param name="genes">All genes of the genomes. Names must be unique.</param>
    /// <returns>One row per gene, by chromosome name, start and gene name.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Two genes have the same name, or a gene of a block is missing.</exception>
    public static IReadOnlyList<CollinearRow> AlignCollinearBlocks(
        IReadOnlyList<CollinearBlock> blocks,
        IEnumerable<(string Chromosome, int Start, string Gene)> genes)
    {
        ArgumentNullException.ThrowIfNull(blocks);
        if (blocks.Any(b => b.GenePairs.Count == 0))
            throw new ArgumentException("Every collinear block needs at least one gene pair.", nameof(blocks));
        var (ordered, ranks) = RankAllGenes(genes);

        var columns = Array.ConvertAll(ordered, _ => new List<CollinearCell?>());
        // Segments in the order of their first gene (chromosome, start, name). msa.cc compares only chromosome and start, so
        // where genes share a start a later segment can overwrite the column of an earlier one there; this order cannot.
        foreach (var segment in Segments(blocks, ranks).OrderBy(s => s.First))
        {
            int column = columns[segment.First].IndexOf(null);
            if (column < 0)
                column = columns[segment.First].Count;

            var last = ordered[segment.Last];
            for (int i = segment.First; i < ordered.Length && ordered[i].Chromosome == last.Chromosome && ordered[i].Start <= last.Start; i++)
            {
                while (columns[i].Count <= column)
                    columns[i].Add(null);
                columns[i][column] = new CollinearCell(segment.Block, segment.Partners.GetValueOrDefault(i));
            }
        }

        return ordered.Select((g, i) => new CollinearRow(g.Chromosome, g.Start, g.Gene, columns[i])).ToList();
    }

    /// <summary>
    /// Finds tandem pairs: homologous genes that are neighbours on their chromosome (the <c>.tandem</c> file of MCScanX).
    /// </summary>
    /// <param name="homologousPairs">Homologous gene pairs.</param>
    /// <param name="genes">All genes of the genomes. Names must be unique.</param>
    /// <returns>The tandem pairs in input order, each pair of genes once (its first occurrence, in either order).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Two genes have the same name, or a gene of a pair is missing.</exception>
    public static IReadOnlyList<(string Gene1, string Gene2)> FindTandemPairs(
        IEnumerable<(string Gene1, string Gene2)> homologousPairs,
        IEnumerable<(string Chromosome, int Start, string Gene)> genes)
    {
        ArgumentNullException.ThrowIfNull(homologousPairs);
        var (ordered, ranks) = RankAllGenes(genes);
        var seen = new HashSet<(int, int)>();
        return homologousPairs.Where(pair =>
        {
            int rank1 = RankOf(ranks, pair.Gene1), rank2 = RankOf(ranks, pair.Gene2);
            return Math.Abs(rank1 - rank2) == 1 && ordered[rank1].Chromosome == ordered[rank2].Chromosome
                && seen.Add((Math.Min(rank1, rank2), Math.Max(rank1, rank2)));
        }).ToList();
    }

    private static ((string Chromosome, int Start, string Gene)[] Ordered, Dictionary<string, int> Ranks) RankAllGenes(
        IEnumerable<(string Chromosome, int Start, string Gene)> genes)
    {
        ArgumentNullException.ThrowIfNull(genes);
        var ordered = genes.ToArray();
        Array.Sort(ordered, CompareGenes);
        var ranks = new Dictionary<string, int>(ordered.Length);
        for (int i = 0; i < ordered.Length; i++)
        {
            if (!ranks.TryAdd(ordered[i].Gene, i))
                throw new ArgumentException($"Gene {ordered[i].Gene} occurs more than once.", nameof(genes));
        }

        return (ordered, ranks);
    }

    private static int RankOf(Dictionary<string, int> ranks, string gene) =>
        ranks.TryGetValue(gene, out int rank) ? rank : throw new ArgumentException($"Gene {gene} is not in the gene list.", nameof(gene));

    // Both sides of every block: first and last gene, and the partners of its genes.
    private static IEnumerable<(int Block, int First, int Last, Dictionary<int, string> Partners)> Segments(
        IReadOnlyList<CollinearBlock> blocks, Dictionary<string, int> ranks)
    {
        for (int block = 0; block < blocks.Count; block++)
        {
            var pairs = blocks[block].GenePairs;
            yield return Segment(block, pairs.ToDictionary(p => RankOf(ranks, p.Gene1), p => p.Gene2));
            yield return Segment(block, pairs.ToDictionary(p => RankOf(ranks, p.Gene2), p => p.Gene1));
        }

        static (int, int, int, Dictionary<int, string>) Segment(int block, Dictionary<int, string> partners) =>
            (block, partners.Keys.Min(), partners.Keys.Max(), partners);
    }
}
