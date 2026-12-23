using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    private const long BasesPerMegabase = 1_000_000;

    /// <summary>
    /// Collinear block with its MCScanX statistics.
    /// </summary>
    /// <param name="Block">Coordinates, orientation and size.</param>
    /// <param name="Score">MatchScore per gene pair plus the gap penalties.</param>
    /// <param name="EValue">Expected number of such blocks by chance (Wang et al. 2006).</param>
    /// <param name="GenePairs">Gene pairs of the block, in the order of the first genome.</param>
    public sealed record CollinearBlock(
        SyntenyBlock Block,
        double Score,
        double EValue,
        IReadOnlyList<(string Gene1, string Gene2)> GenePairs);

    /// <summary>
    /// Finds synteny blocks from ortholog coordinates: runs of at least <paramref name="minGenes"/> pairs whose order is
    /// conserved, or reversed, and whose neighbours are at most <paramref name="maxGap"/> Mb apart in both genomes.
    /// </summary>
    /// <remarks>
    /// <para>The runs come from the MCScanX chaining (Wang et al. 2012; <see cref="CollinearityChainer"/>): +50 per pair, −1 per
    /// intervening gene, so single pairs that are out of order do not break a block. The cutoffs differ from MCScanX: a
    /// distance in Mb instead of 25 genes, a number of pairs instead of a score, and no E-value filter, because short blocks
    /// do not reach the MCScanX cutoff of 1e-5. <see cref="FindCollinearBlocks"/> applies the MCScanX cutoffs.</para>
    /// <para>MCScanX chains can span a rearranged segment. Here a chain is cut where another chain has at least
    /// <paramref name="minGenes"/> pairs between two of its neighbouring genes, in either genome, so that
    /// <see cref="DetectRearrangements"/> sees the segment. A pair that fits a forward and an inverted chain goes to the one
    /// in which it has the closer neighbour.</para>
    /// <para>Genes are ordered by start, so genes that overlap keep their order. Only genes in
    /// <paramref name="orthologPairs"/> count as intervening.</para>
    /// </remarks>
    /// <param name="orthologPairs">Ortholog pairs with their positions in both genomes.</param>
    /// <param name="minGenes">Smallest number of pairs in a block (≥ 1). Two pairs are needed to define an order, so 1 acts
    /// as 2.</param>
    /// <param name="maxGap">Largest distance between neighbouring genes of a block, in Mb (≥ 0).</param>
    /// <returns>Blocks grouped by chromosome pair in input order, sorted by position on the first genome.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="orthologPairs"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is out of range.</exception>
    /// <exception cref="ArgumentException">A gene ends before it starts.</exception>
    public static IEnumerable<SyntenyBlock> FindSyntenyBlocks(
        IEnumerable<(string Chr1, int Start1, int End1, string Gene1,
                    string Chr2, int Start2, int End2, string Gene2)> orthologPairs,
        int minGenes = 3,
        int maxGap = 10)
    {
        ArgumentNullException.ThrowIfNull(orthologPairs);
        ArgumentOutOfRangeException.ThrowIfLessThan(minGenes, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);

        int minPairs = Math.Max(minGenes, 2);
        var options = new CollinearityChainer.Options(
            MatchSize: minPairs,
            MaxGaps: int.MaxValue,
            MaxEValue: double.PositiveInfinity,
            MaxDistance: maxGap * BasesPerMegabase,
            CutoffByAnchorCount: true,
            ReuseAnchors: true);

        var orthologs = new RankedOrthologs(orthologPairs, null, null);
        var chains = new List<OrthologChain>();
        foreach (int[] members in orthologs.ByChromosomePair())
            chains.AddRange(AssignSharedPairs(orthologs, orthologs.Chain(members, options), minPairs));

        return CutAtOtherChains(orthologs, chains, minPairs)
            .GroupBy(piece => orthologs.ChromosomesOf(piece.Pairs[0]))
            .SelectMany(pieces => pieces.Select(piece => orthologs.ToBlock(piece.Pairs, piece.IsInverted))
                .OrderBy(b => b.Species1Start).ThenBy(b => b.Species1End)
                .ThenBy(b => b.Species2Start).ThenBy(b => b.Species2End))
            .ToList();
    }

    /// <summary>
    /// Finds collinear blocks between two genomes with the algorithm and the default cutoffs of MCScanX (Wang et al. 2012,
    /// Nucleic Acids Res. 40:e49).
    /// </summary>
    /// <remarks>
    /// Corresponds to <c>MCScanX -b 2</c>, where the first genome is the one whose chromosome names sort first. For blocks inside
    /// one genome (<c>-b 1</c>) see <see cref="FindCollinearBlocksWithinGenome"/>. MCScanX counts gaps over all annotated genes: pass them as
    /// <paramref name="species1Genes"/> and <paramref name="species2Genes"/>, otherwise only the genes with an ortholog count.
    /// </remarks>
    /// <param name="orthologPairs">Homologous gene pairs with their positions in both genomes.</param>
    /// <param name="species1Genes">All genes of the first genome.</param>
    /// <param name="species2Genes">All genes of the second genome.</param>
    /// <param name="options">Scores and cutoffs; default: those of MCScanX.</param>
    /// <returns>Blocks grouped by chromosome pair in input order, first the '+' blocks, then the '-' blocks.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="orthologPairs"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">A gene ends before it starts.</exception>
    public static IReadOnlyList<CollinearBlock> FindCollinearBlocks(
        IEnumerable<(string Chr1, int Start1, int End1, string Gene1,
                    string Chr2, int Start2, int End2, string Gene2)> orthologPairs,
        IEnumerable<(string Chromosome, int Start, string Gene)>? species1Genes = null,
        IEnumerable<(string Chromosome, int Start, string Gene)>? species2Genes = null,
        CollinearityChainer.Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(orthologPairs);
        options ??= new CollinearityChainer.Options();

        return ToCollinearBlocks(new RankedOrthologs(orthologPairs, species1Genes, species2Genes), options, isOneGenome: false);
    }

    /// <summary>
    /// Finds collinear blocks inside one genome, that is duplicated segments, with the algorithm and the default cutoffs of
    /// MCScanX (Wang et al. 2012, Nucleic Acids Res. 40:e49).
    /// </summary>
    /// <remarks>
    /// Corresponds to <c>MCScanX -b 1</c>. A pair can have its genes in any order and can occur more than once; a gene paired with
    /// itself is ignored. In the result the first chromosome is the one whose name sorts first, or the first segment on the same
    /// chromosome. A chain whose two segments overlap is a tandem array and is not reported. MCScanX also drops some inverted
    /// blocks on one chromosome that do not overlap (<see cref="CollinearityChainer.FindChains"/>); here they are reported.
    /// </remarks>
    /// <param name="paralogPairs">Homologous gene pairs with the positions of both genes.</param>
    /// <param name="genes">All genes of the genome; without them only the genes with a paralog count as gaps.</param>
    /// <param name="options">Scores and cutoffs; default: those of MCScanX.</param>
    /// <returns>Blocks grouped by chromosome pair, first the '+' blocks, then the '-' blocks.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="paralogPairs"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">A gene ends before it starts.</exception>
    public static IReadOnlyList<CollinearBlock> FindCollinearBlocksWithinGenome(
        IEnumerable<(string Chr1, int Start1, int End1, string Gene1,
                    string Chr2, int Start2, int End2, string Gene2)> paralogPairs,
        IEnumerable<(string Chromosome, int Start, string Gene)>? genes = null,
        CollinearityChainer.Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(paralogPairs);
        options ??= new CollinearityChainer.Options();

        var pairs = paralogPairs
            .Select(p => CompareGenes((p.Chr1, p.Start1, p.Gene1), (p.Chr2, p.Start2, p.Gene2)) <= 0
                ? p
                : (Chr1: p.Chr2, Start1: p.Start2, End1: p.End2, Gene1: p.Gene2, Chr2: p.Chr1, Start2: p.Start1, End2: p.End1, Gene2: p.Gene1))
            .Where(p => CompareGenes((p.Chr1, p.Start1, p.Gene1), (p.Chr2, p.Start2, p.Gene2)) != 0)
            .DistinctBy(p => (p.Chr1, p.Start1, p.Gene1, p.Chr2, p.Start2, p.Gene2))
            .OrderBy(p => p.Chr1, StringComparer.Ordinal).ThenBy(p => p.Chr2, StringComparer.Ordinal)
            .ToList();
        var allGenes = pairs.SelectMany(p => new[] { (p.Chr1, p.Start1, p.Gene1), (p.Chr2, p.Start2, p.Gene2) })
            .Concat(genes ?? []).ToHashSet();
        return ToCollinearBlocks(new RankedOrthologs(pairs, allGenes, allGenes), options, isOneGenome: true);
    }

    private static List<CollinearBlock> ToCollinearBlocks(
        RankedOrthologs orthologs, CollinearityChainer.Options options, bool isOneGenome) =>
        orthologs.ByChromosomePair()
            .SelectMany(members => orthologs.Chain(
                members, options, isOneGenome && orthologs[members[0]].Chr1 == orthologs[members[0]].Chr2))
            .Select(chain => new CollinearBlock(
                orthologs.ToBlock(chain.Pairs, chain.IsInverted), chain.Score, chain.EValue, orthologs.GenesOf(chain.Pairs)))
            .ToList();

    // Order of the genes in MCScanX.
    private static int CompareGenes(
        (string Chromosome, int Start, string Gene) a, (string Chromosome, int Start, string Gene) b)
    {
        int order = string.CompareOrdinal(a.Chromosome, b.Chromosome);
        if (order == 0) order = a.Start.CompareTo(b.Start);
        return order != 0 ? order : string.CompareOrdinal(a.Gene, b.Gene);
    }

    // A forward and an inverted chain can cross in one pair. It stays where the next gene of the chain is closer.
    private static IEnumerable<OrthologChain> AssignSharedPairs(
        RankedOrthologs orthologs, List<OrthologChain> chains, int minPairs)
    {
        var forward = OwnersOf(chains.Where(c => !c.IsInverted));
        var inverted = OwnersOf(chains.Where(c => c.IsInverted));

        return chains
            .Select(chain => chain with { Pairs = chain.Pairs.Where(pair => Keeps(chain, pair)).ToList() })
            .Where(chain => chain.Pairs.Count >= minPairs);

        static Dictionary<int, OrthologChain> OwnersOf(IEnumerable<OrthologChain> chains) => chains
            .SelectMany(chain => chain.Pairs.Select(pair => (pair, chain)))
            .ToDictionary(x => x.pair, x => x.chain);

        bool Keeps(OrthologChain chain, int pair)
        {
            if (!(chain.IsInverted ? forward : inverted).TryGetValue(pair, out var other))
                return true;
            int gap = orthologs.SmallestGap(chain.Pairs, pair);
            int otherGap = orthologs.SmallestGap(other.Pairs, pair);
            if (gap != otherGap)
                return gap < otherGap;
            return chain.Score != other.Score ? chain.Score > other.Score : !chain.IsInverted;
        }
    }

    private static IEnumerable<OrthologChain> CutAtOtherChains(
        RankedOrthologs orthologs, List<OrthologChain> chains, int minPairs)
    {
        var occupied1 = OccupiedRanks(i => orthologs[i].Chr1, orthologs.Rank1);
        var occupied2 = OccupiedRanks(i => orthologs[i].Chr2, orthologs.Rank2);

        foreach (var chain in chains)
        {
            var others1 = OthersOn(occupied1, orthologs[chain.Pairs[0]].Chr1, chain);
            var others2 = OthersOn(occupied2, orthologs[chain.Pairs[0]].Chr2, chain);
            int start = 0;
            for (int k = 1; k <= chain.Pairs.Count; k++)
            {
                if (k < chain.Pairs.Count
                    && !IsInterrupted(others1, orthologs.Rank1(chain.Pairs[k - 1]), orthologs.Rank1(chain.Pairs[k]))
                    && !IsInterrupted(others2, orthologs.Rank2(chain.Pairs[k - 1]), orthologs.Rank2(chain.Pairs[k])))
                    continue;

                if (k - start >= minPairs)
                    yield return chain with { Pairs = chain.Pairs.GetRange(start, k - start) };
                start = k;
            }
        }

        ILookup<string, (OrthologChain Chain, int[] Ranks)> OccupiedRanks(Func<int, string> chromosome, Func<int, int> rank) =>
            chains.ToLookup(c => chromosome(c.Pairs[0]), c => (c, c.Pairs.Select(rank).Order().ToArray()));

        static List<int[]> OthersOn(ILookup<string, (OrthologChain Chain, int[] Ranks)> occupied, string chromosome, OrthologChain chain) =>
            occupied[chromosome].Where(o => !ReferenceEquals(o.Chain, chain)).Select(o => o.Ranks).ToList();

        bool IsInterrupted(List<int[]> others, int rankA, int rankB)
        {
            int low = Math.Min(rankA, rankB), high = Math.Max(rankA, rankB);
            return high - low > minPairs && others.Any(ranks => CountBelow(ranks, high) - CountBelow(ranks, low + 1) >= minPairs);
        }

        static int CountBelow(int[] sorted, int value)
        {
            int low = 0, high = sorted.Length;
            while (low < high)
            {
                int middle = (low + high) / 2;
                if (sorted[middle] < value)
                    low = middle + 1;
                else
                    high = middle;
            }

            return low;
        }
    }

    // Pairs: indices of ortholog pairs in the order of the first genome.
    private sealed record OrthologChain(List<int> Pairs, bool IsInverted, long Score, double EValue);

    private sealed class RankedOrthologs
    {
        private readonly List<(string Chr1, int Start1, int End1, string Gene1,
            string Chr2, int Start2, int End2, string Gene2)> _pairs;
        private readonly int[] _rank1;
        private readonly int[] _rank2;

        public RankedOrthologs(
            IEnumerable<(string Chr1, int Start1, int End1, string Gene1,
                        string Chr2, int Start2, int End2, string Gene2)> orthologPairs,
            IEnumerable<(string Chromosome, int Start, string Gene)>? species1Genes,
            IEnumerable<(string Chromosome, int Start, string Gene)>? species2Genes)
        {
            _pairs = orthologPairs.ToList();
            foreach (var p in _pairs)
            {
                if (p.End1 < p.Start1 || p.End2 < p.Start2)
                    throw new ArgumentException($"Gene pair {p.Gene1}/{p.Gene2} has a gene that ends before it starts.", nameof(orthologPairs));
            }

            var genes1 = _pairs.ConvertAll(p => (p.Chr1, p.Start1, p.Gene1));
            var genes2 = _pairs.ConvertAll(p => (p.Chr2, p.Start2, p.Gene2));
            _rank1 = RankGenes(genes1, species1Genes ?? []);
            _rank2 = RankGenes(genes2, species2Genes ?? []);
        }

        public (string Chr1, int Start1, int End1, string Gene1,
            string Chr2, int Start2, int End2, string Gene2) this[int pair] => _pairs[pair];

        public int Rank1(int pair) => _rank1[pair];

        public int Rank2(int pair) => _rank2[pair];

        public (string, string) ChromosomesOf(int pair) => (_pairs[pair].Chr1, _pairs[pair].Chr2);

        public IEnumerable<int[]> ByChromosomePair() =>
            Enumerable.Range(0, _pairs.Count).GroupBy(ChromosomesOf).Select(group => group.ToArray());

        public List<OrthologChain> Chain(int[] members, CollinearityChainer.Options options, bool isSelfComparison = false)
        {
            var anchors = Array.ConvertAll(members, i => new CollinearityChainer.Anchor(
                _rank1[i], _rank2[i], _pairs[i].Start1, _pairs[i].End1, _pairs[i].Start2, _pairs[i].End2));
            return CollinearityChainer.FindChains(anchors, options, isSelfComparison)
                .Select(c => new OrthologChain(c.Anchors.Select(a => members[a]).ToList(), c.IsInverted, c.Score, c.EValue))
                .ToList();
        }

        public int SmallestGap(List<int> chain, int pair)
        {
            int k = chain.IndexOf(pair);
            int before = k > 0 ? Gap(chain[k - 1], pair) : int.MaxValue;
            int after = k < chain.Count - 1 ? Gap(pair, chain[k + 1]) : int.MaxValue;
            return Math.Min(before, after);
        }

        private int Gap(int a, int b) => Math.Max(Math.Abs(_rank1[a] - _rank1[b]), Math.Abs(_rank2[a] - _rank2[b])) - 1;

        public List<(string Gene1, string Gene2)> GenesOf(List<int> pairs) =>
            pairs.ConvertAll(i => (_pairs[i].Gene1, _pairs[i].Gene2));

        public SyntenyBlock ToBlock(List<int> pairs, bool isInverted) => new(
            _pairs[pairs[0]].Chr1, pairs.Min(i => _pairs[i].Start1), pairs.Max(i => _pairs[i].End1),
            _pairs[pairs[0]].Chr2, pairs.Min(i => _pairs[i].Start2), pairs.Max(i => _pairs[i].End2),
            isInverted ? '-' : '+',
            pairs.Count,
            double.NaN); // no sequences, no identity

        private static int[] RankGenes(
            List<(string Chromosome, int Start, string Gene)> genes,
            IEnumerable<(string Chromosome, int Start, string Gene)> otherGenes)
        {
            var ranks = genes.Concat(otherGenes).Distinct()
                .GroupBy(g => g.Chromosome)
                .SelectMany(chromosome => chromosome
                    .OrderBy(g => g.Start).ThenBy(g => g.Gene, StringComparer.Ordinal)
                    .Select((gene, rank) => (gene, rank)))
                .ToDictionary(g => g.gene, g => g.rank);
            return genes.Select(g => ranks[g]).ToArray();
        }
    }
}
