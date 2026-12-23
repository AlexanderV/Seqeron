using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Provides comparative genomics algorithms for analyzing relationships between genomes.
/// Includes synteny detection, genome rearrangements, and ortholog identification.
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary>
    /// Represents a syntenic block between two genomes.
    /// </summary>
    public readonly record struct SyntenicBlock(
        string Genome1Id,
        int Start1,
        int End1,
        string Genome2Id,
        int Start2,
        int End2,
        bool IsInverted,
        int GeneCount,
        double Identity)
    {
        /// <summary>MCScanX chain score of the block: 50 per anchor pair − 1 per gap (Wang et al. 2012).</summary>
        public double Score { get; init; }

        /// <summary>
        /// MCScanX E-value of the block, <c>2 · P(N,m) · Π(l1ᵢ·l2ᵢ) / (L1·L2)^(m−1)</c> (ColinearScan statistic,
        /// MCScanX <c>dagchainer.cc is_significant</c>).
        /// </summary>
        public double EValue { get; init; }
    }

    /// <summary>
    /// Represents an orthologous gene pair.
    /// </summary>
    public readonly record struct OrthologPair(
        string Gene1Id,
        string Gene2Id,
        double Identity,
        double Coverage,
        int AlignmentLength);

    /// <summary>
    /// Represents a genome rearrangement event.
    /// </summary>
    public readonly record struct RearrangementEvent(
        RearrangementType Type,
        string GenomeId,
        int Position,
        int Length,
        string? TargetPosition = null);

    /// <summary>
    /// Types of genome rearrangements.
    /// </summary>
    public enum RearrangementType
    {
        Inversion,
        Translocation,
        Deletion,
        Insertion,
        Duplication,
        Transposition
    }

    /// <summary>
    /// Represents a gene for comparative analysis.
    /// </summary>
    public readonly record struct Gene(
        string Id,
        string GenomeId,
        int Start,
        int End,
        char Strand,
        string? Sequence = null);

    /// <summary>
    /// Result of comparative genome analysis.
    /// </summary>
    public readonly record struct ComparisonResult(
        IReadOnlyList<SyntenicBlock> SyntenicBlocks,
        IReadOnlyList<OrthologPair> Orthologs,
        IReadOnlyList<RearrangementEvent> Rearrangements,
        double OverallSynteny,
        int ConservedGenes,
        int GenomeSpecificGenes1,
        int GenomeSpecificGenes2);

    // --- MCScanX (Wang et al. 2012, NAR 40(7):e49) — port of the reference implementation
    // github.com/wyp1125/MCScanX (mcscan.cc defaults, read_data.cc, dagchainer.cc, permutation.cc) ---
    // Score(v) = max(MatchScore, max_u(Score(u) + MatchScore + GapPenalty * NumberofGaps(u,v)))

    /// <summary>Score awarded per anchored (collinear) gene pair. MCScanX <c>MATCH_SCORE</c> = 50.</summary>
    private const int MatchScore = 50;

    /// <summary>Penalty per intervening gene between two anchors. MCScanX <c>GAP_PENALTY</c> = −1.</summary>
    private const int GapPenalty = -1;

    /// <summary>
    /// Maximum number of intervening genes (on either genome) between consecutive anchors.
    /// MCScanX <c>MAX_GAPS</c> = 25 (a predecessor is rejected when the gap is &gt; 25).
    /// </summary>
    private const int DefaultMaxGaps = 25;

    /// <summary>
    /// Minimum block size. MCScanX <c>MATCH_SIZE</c> = 5: the chain-score cutoff is
    /// <c>MATCH_SCORE × MATCH_SIZE</c> = 250.
    /// </summary>
    private const int DefaultMinAnchors = 5;

    /// <summary>Block significance cutoff. MCScanX <c>E_VALUE</c> = 1e-5 (a block is kept when E &lt; cutoff).</summary>
    private const double DefaultMaxEValue = 1e-5;

    /// <summary>
    /// Window (in genes) within which matches sharing one gene are collapsed to a single representative.
    /// MCScanX <c>OVERLAP_WINDOW</c> = 5.
    /// </summary>
    private const int DefaultOverlapWindow = 5;

    /// <summary>
    /// Detects syntenic (collinear) blocks between two gene-ordered genomes from orthologous anchors with the
    /// MCScanX algorithm (Wang et al. 2012, <i>Nucleic Acids Research</i> 40(7):e49): collapsing of locally
    /// repeated anchors, dynamic-programming chaining in both orientations, a chain-score cutoff and the
    /// collinearity E-value test.
    /// </summary>
    /// <param name="genome1Genes">
    /// Genes of genome 1. <see cref="Gene.GenomeId"/> names the sequence (chromosome) a gene lies on; genes are
    /// ordered along each sequence by <see cref="Gene.Start"/> (ties by id), which is also the position used by
    /// the E-value, so real coordinates are required.
    /// </param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="orthologMap">Anchor map: genome-1 gene id → homologous genome-2 gene id. Use
    /// <see cref="FindSyntenicBlocksFromAnchorPairs"/> for many-to-many anchors.</param>
    /// <param name="minAnchors">MCScanX <c>MATCH_SIZE</c> (default 5): score cutoff 50 × minAnchors.</param>
    /// <param name="maxGap">MCScanX <c>MAX_GAPS</c> (default 25): maximum intervening genes between anchors.</param>
    /// <param name="maxEValue">
    /// MCScanX <c>E_VALUE</c> (default 1e-5): a block is reported when its E-value is below this. With the default,
    /// an isolated perfectly collinear run needs 7 anchors (E = 4.6e-6; 5 anchors give 3.7e-3). Pass
    /// <see cref="double.PositiveInfinity"/> to keep every chain that reaches the score cutoff.
    /// </param>
    /// <param name="overlapWindow">MCScanX <c>OVERLAP_WINDOW</c> (default 5) for anchor collapsing.</param>
    /// <returns>Blocks per sequence pair: forward blocks, then inverted blocks, each by descending score.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxEValue"/> is NaN.</exception>
    public static IEnumerable<SyntenicBlock> FindSyntenicBlocks(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        int minAnchors = DefaultMinAnchors,
        int maxGap = DefaultMaxGaps,
        double maxEValue = DefaultMaxEValue,
        int overlapWindow = DefaultOverlapWindow)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        return FindSyntenicBlocksFromAnchorPairs(
            genome1Genes, genome2Genes, orthologMap.Select(kv => (kv.Key, kv.Value)),
            minAnchors, maxGap, maxEValue, overlapWindow);
    }

    /// <summary>
    /// <see cref="FindSyntenicBlocks"/> for an arbitrary (many-to-many) anchor list, as MCScanX reads it from
    /// its <c>.blast</c>/homology input: a gene may have several partners (duplicated segments, tandem hits).
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1.</param>
    /// <param name="genome2Genes">Genes of genome 2.</param>
    /// <param name="anchorPairs">(genome-1 gene id, genome-2 gene id) pairs; duplicates and unknown ids are ignored.</param>
    /// <param name="minAnchors">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="maxGap">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="maxEValue">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="overlapWindow">See <see cref="FindSyntenicBlocks"/>.</param>
    public static IEnumerable<SyntenicBlock> FindSyntenicBlocksFromAnchorPairs(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IEnumerable<(string Gene1Id, string Gene2Id)> anchorPairs,
        int minAnchors = DefaultMinAnchors,
        int maxGap = DefaultMaxGaps,
        double maxEValue = DefaultMaxEValue,
        int overlapWindow = DefaultOverlapWindow)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(anchorPairs);
        if (double.IsNaN(maxEValue))
            throw new ArgumentOutOfRangeException(nameof(maxEValue), "The E-value cutoff must be a number.");

        return ChainSyntenicBlocks(
            genome1Genes, genome2Genes, anchorPairs, minAnchors, maxGap, maxEValue, overlapWindow, onCollinearPair: null);
    }

    /// <summary>
    /// The MCScanX run behind <see cref="FindSyntenicBlocksFromAnchorPairs"/>; <paramref name="onCollinearPair"/> receives
    /// the (genome-1 id, genome-2 id) of every anchor of every reported block (MCScanX's <c>colgenes</c>).
    /// </summary>
    private static List<SyntenicBlock> ChainSyntenicBlocks(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IEnumerable<(string Gene1Id, string Gene2Id)> anchorPairs,
        int minAnchors,
        int maxGap,
        double maxEValue,
        int overlapWindow,
        Action<string, string>? onCollinearPair)
    {
        var ranks1 = RankGenes(genome1Genes);
        var ranks2 = RankGenes(genome2Genes);

        // One list of anchors per (genome-1 sequence, genome-2 sequence) pair. As in MCScanX (read_data.cc),
        // the x axis is the sequence whose name sorts first; Swapped records that x belongs to genome 2.
        var sequencePairs = new Dictionary<(string Mol1, string Mol2), List<AnchorPoint>>();
        var seen = new HashSet<(string, string)>();
        foreach (var (id1, id2) in anchorPairs)
        {
            if (id1 is null || id2 is null ||
                !ranks1.TryGetValue(id1, out var g1) || !ranks2.TryGetValue(id2, out var g2) ||
                !seen.Add((id1, id2)))
                continue;

            var key = (g1.Gene.GenomeId ?? string.Empty, g2.Gene.GenomeId ?? string.Empty);
            if (!sequencePairs.TryGetValue(key, out var points))
                sequencePairs[key] = points = new List<AnchorPoint>();

            bool swapped = string.CompareOrdinal(key.Item2, key.Item1) < 0;
            points.Add(swapped ? new AnchorPoint(g2, g1) : new AnchorPoint(g1, g2));
        }

        var blocks = new List<SyntenicBlock>();
        foreach (var entry in sequencePairs
                     .OrderBy(e => McScanXPairName(e.Key.Mol1, e.Key.Mol2), StringComparer.Ordinal)
                     .ThenBy(e => e.Key.Mol1, StringComparer.Ordinal))
        {
            // MCScanX only compares sequence pairs that have at least MATCH_SIZE matches.
            if (entry.Value.Count < minAnchors)
                continue;

            bool swapped = string.CompareOrdinal(entry.Key.Mol2, entry.Key.Mol1) < 0;
            var points = CollapseLocalRepeats(entry.Value, overlapWindow);
            int maxY = points.Max(p => p.Y.Rank);

            Action<AnchorPoint>? onAnchor = onCollinearPair is null
                ? null
                : p => onCollinearPair((swapped ? p.Y : p.X).Gene.Id, (swapped ? p.X : p.Y).Gene.Id);

            // Forward pass, then the reverse pass on the flipped second axis (dagchainer.cc dag_main).
            ChainAndCollect(points, p => p.Y.Rank, swapped, minAnchors, maxGap, maxEValue, blocks, onAnchor);
            ChainAndCollect(points, p => maxY - p.Y.Rank + 1, swapped, minAnchors, maxGap, maxEValue, blocks, onAnchor);
        }

        return blocks;
    }

    /// <summary>A gene and its 0-based rank along its sequence.</summary>
    private readonly record struct RankedGene(Gene Gene, int Rank);

    /// <summary>A homologous pair on the (x, y) comparison matrix.</summary>
    private readonly record struct AnchorPoint(RankedGene X, RankedGene Y);

    private static string McScanXPairName(string mol1, string mol2)
        => string.CompareOrdinal(mol2, mol1) < 0 ? mol2 + "&" + mol1 : mol1 + "&" + mol2;

    /// <summary>Ranks genes along each sequence by (start, id), as MCScanX does (struct.h geneCmp).</summary>
    private static Dictionary<string, RankedGene> RankGenes(IReadOnlyList<Gene> genes)
    {
        var byId = new Dictionary<string, Gene>();
        foreach (var gene in genes)
            byId[gene.Id] = gene;

        var ranked = new Dictionary<string, RankedGene>(byId.Count);
        foreach (var sequence in byId.Values.GroupBy(g => g.GenomeId ?? string.Empty, StringComparer.Ordinal))
        {
            int rank = 0;
            foreach (var gene in sequence.OrderBy(g => g.Start).ThenBy(g => g.Id, StringComparer.Ordinal))
                ranked[gene.Id] = new RankedGene(gene, rank++);
        }

        return ranked;
    }

    /// <summary>
    /// MCScanX read_data.cc <c>filter_matches_x/y</c>: successive matches that share a gene and whose partners
    /// are at most <paramref name="window"/> genes apart form one group, represented by its first member (all
    /// matches carry the same score there).
    /// </summary>
    private static List<AnchorPoint> CollapseLocalRepeats(List<AnchorPoint> points, int window)
    {
        static List<AnchorPoint> Collapse(
            IEnumerable<AnchorPoint> ordered, Func<AnchorPoint, int> shared, Func<AnchorPoint, int> other, int window)
        {
            var kept = new List<AnchorPoint>();
            AnchorPoint previous = default;
            foreach (var point in ordered)
            {
                if (kept.Count == 0 || shared(previous) != shared(point) || other(point) - other(previous) > window)
                    kept.Add(point);
                previous = point;
            }

            return kept;
        }

        var collapsedX = Collapse(points.OrderBy(p => p.X.Rank).ThenBy(p => p.Y.Rank), p => p.X.Rank, p => p.Y.Rank, window);
        return Collapse(collapsedX.OrderBy(p => p.Y.Rank).ThenBy(p => p.X.Rank), p => p.Y.Rank, p => p.X.Rank, window);
    }

    /// <summary>
    /// One orientation of MCScanX <c>print_chains</c>: DP over all predecessor anchors, extraction of
    /// non-overlapping chains by descending score (re-running the DP on the remaining anchors whenever a chain
    /// runs into an already used one), then the E-value test. Anchors consumed before a re-run are removed from
    /// <paramref name="points"/>, as in the reference.
    /// </summary>
    private static void ChainAndCollect(
        List<AnchorPoint> points,
        Func<AnchorPoint, int> yCoordinate,
        bool swapped,
        int minAnchors,
        int maxGap,
        double maxEValue,
        List<SyntenicBlock> blocks,
        Action<AnchorPoint>? onAnchor)
    {
        const int Root = -1;
        const int Used = -2;
        double cutoff = (double)MatchScore * minAnchors;

        bool done;
        do
        {
            done = true;
            var ordered = points
                .Select(p => (Point: p, X: p.X.Rank, Y: yCoordinate(p)))
                .OrderBy(t => t.X).ThenBy(t => t.Y)
                .ToArray();
            int n = ordered.Length;
            var score = new double[n];
            var from = new int[n];
            for (int j = 0; j < n; j++)
            {
                score[j] = MatchScore;
                from[j] = Root;
                for (int i = j - 1; i >= 0; i--)
                {
                    int gapX = ordered[j].X - ordered[i].X - 1;
                    int gapY = ordered[j].Y - ordered[i].Y - 1;
                    if (gapX < 0 || gapY < 0)
                        continue;
                    if (gapX > maxGap)
                        break;
                    if (gapY > maxGap)
                        continue;

                    double extended = score[i] + MatchScore + (double)GapPenalty * Math.Max(gapX, gapY);
                    if (extended > score[j])
                    {
                        score[j] = extended;
                        from[j] = i;
                    }
                }
            }

            var heads = Enumerable.Range(0, n)
                .Where(i => score[i] >= cutoff)
                .OrderByDescending(i => score[i])
                .ThenByDescending(i => ordered[i].X + ordered[i].Y)
                .ToArray();

            var chain = new List<int>();
            foreach (int head in heads)
            {
                if (from[head] == Used)
                    continue;

                chain.Clear();
                int k = head;
                for (; from[k] >= 0; k = from[k])
                    chain.Add(k);
                chain.Add(k);
                if (from[k] == Used)
                {
                    done = false;
                    break;
                }

                chain.Reverse();
                foreach (int index in chain)
                    from[index] = Used;

                var block = BuildBlock(chain.Select(i => ordered[i].Point).ToList(), points, score[head], swapped);
                if (block.EValue < maxEValue)
                {
                    blocks.Add(block);
                    if (onAnchor is not null)
                        foreach (int index in chain)
                            onAnchor(ordered[index].Point);
                }
            }

            if (!done)
            {
                points.Clear();
                for (int i = 0; i < n; i++)
                    if (from[i] != Used)
                        points.Add(ordered[i].Point);
            }
        }
        while (!done);
    }

    /// <summary>
    /// Builds a block from an x-ordered chain and computes its MCScanX E-value (dagchainer.cc
    /// <c>is_significant</c>): <c>E = 2 · N!/(N−m)! · Π(l1ᵢ·l2ᵢ) / (L1·L2)^(m−1)</c>, with m anchors, N matches
    /// inside the block region, lᵢ the distances between successive anchors and L the region lengths.
    /// </summary>
    private static SyntenicBlock BuildBlock(
        List<AnchorPoint> chain, List<AnchorPoint> matches, double score, bool swapped)
    {
        var first = chain[0];
        var last = chain[^1];
        bool sameStrand = first.Y.Rank < last.Y.Rank;

        int xStart = first.X.Gene.Start, xEnd = last.X.Gene.Start;
        int yStart = Math.Min(first.Y.Gene.Start, last.Y.Gene.Start);
        int yEnd = Math.Max(first.Y.Gene.Start, last.Y.Gene.Start);

        int m = chain.Count;
        int regionMatches = matches.Count(p =>
            p.X.Gene.Start >= xStart && p.X.Gene.Start <= xEnd &&
            p.Y.Gene.Start >= yStart && p.Y.Gene.Start <= yEnd);

        double logDistances = 0;
        for (int i = 1; i < m; i++)
        {
            logDistances += Math.Log(Math.Abs((double)chain[i].X.Gene.Start - chain[i - 1].X.Gene.Start))
                          + Math.Log(Math.Abs((double)chain[i].Y.Gene.Start - chain[i - 1].Y.Gene.Start));
        }

        double eValue = Math.Exp(
            Math.Log(2) + LogPermutations(regionMatches, m) + logDistances
            - (m - 1) * (Math.Log((double)xEnd - xStart) + Math.Log((double)yEnd - yStart)));

        var side1 = chain.Select(p => swapped ? p.Y.Gene : p.X.Gene).ToList();
        var side2 = chain.Select(p => swapped ? p.X.Gene : p.Y.Gene).ToList();

        return new SyntenicBlock(
            Genome1Id: side1[0].GenomeId,
            Start1: side1.Min(g => Math.Min(g.Start, g.End)),
            End1: side1.Max(g => Math.Max(g.Start, g.End)),
            Genome2Id: side2[0].GenomeId,
            Start2: side2.Min(g => Math.Min(g.Start, g.End)),
            End2: side2.Max(g => Math.Max(g.Start, g.End)),
            IsInverted: !sameStrand,
            GeneCount: m,
            Identity: 1.0)
        {
            Score = score,
            EValue = eValue
        };
    }

    /// <summary>ln P(n, r) as in MCScanX permutation.cc (Stirling series from 12! upwards).</summary>
    private static double LogPermutations(int n, int r)
    {
        static double LogFactorial(int x)
        {
            if (x < 12)
            {
                double product = 1;
                for (int i = 2; i <= x; i++)
                    product *= i;
                return Math.Log(product);
            }

            double dx = x, inverse = 1 / dx, inverse2 = inverse * inverse;
            double inverse3 = inverse2 * inverse, inverse5 = inverse3 * inverse2, inverse7 = inverse5 * inverse2;
            return (dx + 0.5) * Math.Log(dx) - dx + Math.Log(2 * Math.PI) / 2
                   + inverse / 12 - inverse3 / 360 + inverse5 / 1260 - inverse7 / 1680;
        }

        return r > n || r <= 0 ? 0 : LogFactorial(n) - LogFactorial(n - r);
    }

    /// <summary>
    /// Renders syntenic blocks as a human-readable text summary, one line per block.
    /// Visualization helper for <see cref="FindSyntenicBlocks"/>.
    /// </summary>
    public static string VisualizeSynteny(IReadOnlyList<SyntenicBlock> blocks)
    {
        ArgumentNullException.ThrowIfNull(blocks);

        var sb = new StringBuilder();
        for (int i = 0; i < blocks.Count; i++)
        {
            var b = blocks[i];
            string orientation = b.IsInverted ? "reverse" : "forward";
            sb.Append(b.Genome1Id).Append(':').Append(b.Start1).Append('-').Append(b.End1)
              .Append(" <=> ")
              .Append(b.Genome2Id).Append(':').Append(b.Start2).Append('-').Append(b.End2)
              .Append(" [").Append(orientation).Append(", ")
              .Append(b.GeneCount).Append(" genes]");
            if (i < blocks.Count - 1)
                sb.Append('\n');
        }

        return sb.ToString();
    }

    // --- Reciprocal Best Hit (RBH) ortholog-detection constants ---
    // Moreno-Hagelsieb & Latimer (2008), Bioinformatics 24(3):319–324,
    // https://doi.org/10.1093/bioinformatics/btm585 :
    // "two genes residing in two different genomes are deemed orthologs if their protein
    //  products find each other as the best hit in the opposite genome."

    /// <summary>
    /// Minimum fraction of the shorter sequence that must be covered by the match.
    /// Moreno-Hagelsieb &amp; Latimer (2008) require "coverage of at least 50% of any of
    /// the protein sequences in the alignments" (default 0.5).
    /// </summary>
    private const double DefaultMinCoverage = 0.5;

    /// <summary>
    /// Minimum similarity score for a hit to qualify, mapping the significance gate
    /// (max E-value 1e-6 in Moreno-Hagelsieb &amp; Latimer 2008) onto the alignment-free
    /// similarity used here (default 0.3). See Evidence Assumption 1.
    /// </summary>
    private const double DefaultMinIdentity = 0.3;

    /// <summary>
    /// Identifies orthologous gene pairs as <b>reciprocal best hits</b> (RBH/BBH): two genes,
    /// one in each genome, are orthologs iff each gene's best qualifying hit in the other genome
    /// is the other gene. This is the symmetrical-best-hit criterion of Tatusov, Koonin &amp; Lipman
    /// (1997, <i>Science</i> 278:631–637) and the operational RBH definition of Moreno-Hagelsieb &amp;
    /// Latimer (2008, <i>Bioinformatics</i> 24:319–324). A one-directional best hit is NOT an ortholog.
    /// Hits are ranked here by an alignment-free 5-mer Jaccard similarity (suited to closely related nucleotide
    /// sequences; diverged proteins share few 5-mers). For protein orthologs ranked by alignment bit score as in the
    /// cited paper use <see cref="FindOrthologsByAlignment"/>; for in-paralog-aware groups <see cref="FindInParanoidGroups"/>.
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1 (each must carry a non-empty <see cref="Gene.Sequence"/>).</param>
    /// <param name="genome2Genes">Genes of genome 2.</param>
    /// <param name="minIdentity">Minimum similarity score for a qualifying hit (default 0.3).</param>
    /// <param name="minCoverage">Minimum coverage fraction for a qualifying hit (default 0.5).</param>
    /// <returns>The reciprocal best-hit ortholog pairs (an unordered matching: each gene appears at most once).</returns>
    /// <exception cref="ArgumentNullException">Either gene list is null.</exception>
    /// <exception cref="ArgumentException">Two genes with a sequence in one genome have the same id.</exception>
    public static IEnumerable<OrthologPair> FindOrthologs(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        double minIdentity = DefaultMinIdentity,
        double minCoverage = DefaultMinCoverage)
        // Orthology by RBH is exactly the reciprocal-best-hit criterion; delegate to the
        // canonical RBH implementation so the two entry points cannot diverge.
        => FindReciprocalBestHits(genome1Genes, genome2Genes, minIdentity, minCoverage);

    /// <summary>
    /// Identifies within-genome paralog pairs as <b>mutual best hits inside the same genome</b> (5-mer Jaccard ranking).
    /// Paralogs arise by gene duplication (Fitch 1970, <i>Syst. Zool.</i> 19:99–106). This reports only each gene's
    /// closest mutual relative and, having no second species, cannot separate in-paralogs from out-paralogs; for
    /// in-paralogs in the sense of Remm, Storm &amp; Sonnhammer (2001) use <see cref="FindInParanoidGroups"/>.
    /// </summary>
    /// <param name="genes">Genes of a single genome (each must carry a non-empty <see cref="Gene.Sequence"/>).</param>
    /// <param name="minIdentity">Minimum similarity score for a qualifying hit (default 0.3).</param>
    /// <param name="minCoverage">Minimum coverage fraction for a qualifying hit (default 0.5).</param>
    /// <returns>Within-genome reciprocal best-hit paralog pairs (each unordered pair reported once).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="genes"/> is null.</exception>
    /// <exception cref="ArgumentException">Two genes with a sequence have the same id.</exception>
    public static IEnumerable<OrthologPair> FindParalogs(
        IReadOnlyList<Gene> genes,
        double minIdentity = DefaultMinIdentity,
        double minCoverage = DefaultMinCoverage)
    {
        ArgumentNullException.ThrowIfNull(genes);

        var seqGenes = genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        ThrowIfRepeatedGeneId(seqGenes, nameof(genes));
        if (seqGenes.Count < 2)
            return Array.Empty<OrthologPair>();

        // Best within-genome hit for each gene (excluding itself).
        var bestHit = new Dictionary<string, (Gene hit, double identity, double coverage, int alignLen)>();
        foreach (var g in seqGenes)
        {
            var others = seqGenes.Where(o => o.Id != g.Id).ToList();
            var bh = FindBestHit(g, others, minIdentity, minCoverage);
            if (bh != null)
                bestHit[g.Id] = bh.Value;
        }

        // Mutual best hits, each unordered pair reported once.
        var paralogs = new List<OrthologPair>();
        var seen = new HashSet<string>();
        foreach (var g in seqGenes)
        {
            if (!bestHit.TryGetValue(g.Id, out var hit))
                continue;
            if (!bestHit.TryGetValue(hit.hit.Id, out var back) || back.hit.Id != g.Id)
                continue;

            string key = string.CompareOrdinal(g.Id, hit.hit.Id) < 0
                ? g.Id + "\0" + hit.hit.Id
                : hit.hit.Id + "\0" + g.Id;
            if (!seen.Add(key))
                continue;

            paralogs.Add(new OrthologPair(
                Gene1Id: g.Id,
                Gene2Id: hit.hit.Id,
                Identity: hit.identity,
                Coverage: hit.coverage,
                AlignmentLength: hit.alignLen));
        }

        return paralogs;
    }

    /// <summary>
    /// Shortest sequence length for which the nucleotide significance test runs: BLAST+ treats queries under 50 nt as a
    /// separate task (<c>blastn-short</c>); two random sequences that short share almost no 5-mers (Jaccard below 0.05).
    /// </summary>
    private const int SignificanceTestMinLength = 50;

    /// <summary>Seed length of the nucleotide significance test: the BLASTN default <c>word_size</c> (11).</summary>
    private const int BlastnWordSize = 11;

    /// <summary>
    /// Significance gate of a nucleotide hit. 5-mers cannot separate homology from chance in DNA (4⁵ = 1024 words: two
    /// unrelated 900-nt sequences already have a 5-mer Jaccard index of about 0.4), so the hit must also pass the E-value
    /// cutoff 1×10⁻⁶ of Moreno-Hagelsieb &amp; Latimer (2008) as a BLASTN search would compute it: seeds are shared 11-mers,
    /// the score is the best ungapped segment on a seeded diagonal under <see cref="SequenceAligner.BlastDna"/>
    /// (+2/−3, the reward and penalty of BLAST+ <c>blastn</c>), and E comes from <see cref="BlastStatistics.EValue"/> with the
    /// target gene set as database. An ungapped segment scores no higher than the gapped alignment, so no hit passes that
    /// a gapped search would reject on score. Pairs with a sequence under 50 nt or a non-nucleotide sequence pass
    /// (short sequences and protein 5-mers, 20⁵ words, rarely share words by chance).
    /// </summary>
    private static bool IsSignificantSimilarity(string query, string target, long databaseLength, int databaseSequences)
    {
        if (query.Length < SignificanceTestMinLength || target.Length < SignificanceTestMinLength ||
            !IsNucleotideSequence(query) || !IsNucleotideSequence(target))
            return true;

        string q = query.ToUpperInvariant();
        string t = target.ToUpperInvariant();

        var queryWords = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        for (int i = 0; i + BlastnWordSize <= q.Length; i++)
        {
            string word = q.Substring(i, BlastnWordSize);
            if (!queryWords.TryGetValue(word, out var positions))
                queryWords[word] = positions = new List<int>();
            positions.Add(i);
        }

        var diagonals = new HashSet<int>();
        int score = 0;
        for (int j = 0; j + BlastnWordSize <= t.Length; j++)
        {
            if (!queryWords.TryGetValue(t.Substring(j, BlastnWordSize), out var positions))
                continue;

            foreach (int i in positions)
            {
                if (diagonals.Add(i - j))
                    score = Math.Max(score, BestSegmentScore(q, t, i - j));
            }
        }

        if (score == 0)
            return false;

        var scoring = SequenceAligner.BlastDna;
        double eValue = BlastStatistics.EValue(
            score, BlastStatistics.GetBlastnGappedParameters(scoring), q.Length, databaseLength, databaseSequences);
        return eValue <= DefaultRbhMaxEValue;
    }

    /// <summary>Maximum-scoring ungapped segment on the diagonal <c>queryPosition − targetPosition = diagonal</c>.</summary>
    private static int BestSegmentScore(string query, string target, int diagonal)
    {
        var scoring = SequenceAligner.BlastDna;
        int best = 0, running = 0;
        for (int i = Math.Max(0, diagonal); i < query.Length && i - diagonal < target.Length; i++)
        {
            running = Math.Max(0, running + (query[i] == target[i - diagonal] ? scoring.Match : scoring.Mismatch));
            best = Math.Max(best, running);
        }

        return best;
    }

    private static bool IsNucleotideSequence(string sequence)
    {
        foreach (char c in sequence)
        {
            if (char.ToUpperInvariant(c) is not ('A' or 'C' or 'G' or 'T' or 'U' or 'N'))
                return false;
        }

        return true;
    }

    /// <summary>
    /// Returns the single best qualifying hit of <paramref name="query"/> among <paramref name="targets"/>.
    /// "Best" = maximum similarity score; ties are broken by larger coverage, then by ordinal gene id, so
    /// the best hit is unique and deterministic (Moreno-Hagelsieb &amp; Latimer 2008: sort hits by score,
    /// break ties deterministically). A hit qualifies only when the two genes share at least one 5-mer (a pair with no
    /// similarity is not a hit, whatever the thresholds), identity ≥ minIdentity, coverage ≥ minCoverage and the similarity
    /// is significant (<see cref="IsSignificantSimilarity"/>).
    /// </summary>
    private static (Gene hit, double identity, double coverage, int alignLen)? FindBestHit(
        Gene query,
        IReadOnlyList<Gene> targets,
        double minIdentity,
        double minCoverage)
    {
        (Gene hit, double identity, double coverage, int alignLen)? best = null;

        // Database of the significance test: the genes searched.
        long databaseLength = 0;
        int databaseSequences = 0;
        foreach (var target in targets)
        {
            if (string.IsNullOrEmpty(target.Sequence))
                continue;
            databaseLength += target.Sequence.Length;
            databaseSequences++;
        }

        foreach (var target in targets)
        {
            if (string.IsNullOrEmpty(target.Sequence))
                continue;

            var (identity, coverage, alignLen) = CalculateSequenceSimilarity(
                query.Sequence!, target.Sequence!);

            if (identity <= 0 || identity < minIdentity || coverage < minCoverage)
                continue;

            bool better = best == null ||
                identity > best.Value.identity ||
                (identity == best.Value.identity && coverage > best.Value.coverage) ||
                (identity == best.Value.identity && coverage == best.Value.coverage &&
                 string.CompareOrdinal(target.Id, best.Value.hit.Id) < 0);

            // The significance test is run only for a candidate that would become the best hit.
            if (better && IsSignificantSimilarity(query.Sequence!, target.Sequence!, databaseLength, databaseSequences))
            {
                best = (target, identity, coverage, alignLen);
            }
        }

        return best;
    }

    /// <summary>
    /// Finds <b>reciprocal best hits</b> (RBH, a.k.a. bidirectional/symmetrical best hits) between two
    /// genomes for ortholog identification. Per Moreno-Hagelsieb &amp; Latimer (2008,
    /// <i>Bioinformatics</i> 24:319–324): "two genes residing in two different genomes are deemed orthologs
    /// if their protein products find each other as the best hit in the opposite genome." This is the
    /// symmetrical-best-hit criterion underlying the COGs of Tatusov, Koonin &amp; Lipman (1997,
    /// <i>Science</i> 278:631–637). A one-directional best hit is NOT an ortholog.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Similarity here is alignment-free (Jaccard index of the distinct 5-mer sets, forward strand, case-insensitive), so
    /// this method is for coding sequences of closely related genomes. The criterion of the cited paper (BLASTP bit score,
    /// E-value ≤ 1×10⁻⁶, ≥ 50% coverage, Smith-Waterman) on protein sequences is <see cref="FindOrthologsByAlignment"/>.
    /// </para>
    /// <para>
    /// A candidate hit qualifies only when it shares at least one 5-mer with the query, identity ≥ <paramref name="minIdentity"/>,
    /// coverage ≥ <paramref name="minCoverage"/> (the ≥ 50% coverage gate) and, for nucleotide pairs of 50 nt or more, the similarity is
    /// significant: BLASTN-style E-value ≤ 1×10⁻⁶ (the gate of Moreno-Hagelsieb &amp; Latimer 2008; 11-mer seed, best
    /// ungapped segment). The 5-mer index is not a percent identity; for diverged genes use
    /// <see cref="FindOrthologsByAlignment"/> on their proteins. The best hit is the qualifying candidate with the maximum similarity
    /// score; ties are broken deterministically (larger coverage, then ordinal gene id) so the returned matching
    /// is unique and order-independent. Each returned pair carries the actual identity, coverage, and alignment
    /// length of the hit. This is the dedicated RBH entry point; <see cref="FindOrthologs"/> applies the same
    /// criterion under the "orthologs" name. Gene ids identify genes within a genome, so a repeated id in one genome is
    /// rejected (the same id may occur in both genomes).
    /// </para>
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 (each must carry a non-empty <see cref="Gene.Sequence"/>).</param>
    /// <param name="genome2Genes">Genes of genome 2.</param>
    /// <param name="minIdentity">Minimum similarity score for a qualifying hit (default 0.3).</param>
    /// <param name="minCoverage">Minimum coverage fraction for a qualifying hit (default 0.5, per the ≥50% gate).</param>
    /// <returns>The reciprocal best-hit pairs (an unordered matching: each gene appears at most once).</returns>
    /// <exception cref="ArgumentNullException">Either gene list is null.</exception>
    /// <exception cref="ArgumentException">Two genes with a sequence in one genome have the same id.</exception>
    public static IEnumerable<OrthologPair> FindReciprocalBestHits(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        double minIdentity = DefaultMinIdentity,
        double minCoverage = DefaultMinCoverage)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);

        var seqGenes1 = genome1Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        var seqGenes2 = genome2Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        ThrowIfRepeatedGeneId(seqGenes1, nameof(genome1Genes));
        ThrowIfRepeatedGeneId(seqGenes2, nameof(genome2Genes));

        if (seqGenes1.Count == 0 || seqGenes2.Count == 0)
            return Array.Empty<OrthologPair>();

        // Best qualifying hit of each genome-1 gene into genome 2 (with full hit metrics),
        // and the best-hit id of each genome-2 gene back into genome 1.
        var best1To2 = new Dictionary<string, (Gene hit, double identity, double coverage, int alignLen)>();
        foreach (var g1 in seqGenes1)
        {
            var bh = FindBestHit(g1, seqGenes2, minIdentity, minCoverage);
            if (bh != null)
                best1To2[g1.Id] = bh.Value;
        }

        var best2To1Id = new Dictionary<string, string>();
        foreach (var g2 in seqGenes2)
        {
            var bh = FindBestHit(g2, seqGenes1, minIdentity, minCoverage);
            if (bh != null)
                best2To1Id[g2.Id] = bh.Value.hit.Id;
        }

        // Keep only reciprocal pairs: g1's best hit is g2 AND g2's best hit is g1.
        var rbh = new List<OrthologPair>();
        foreach (var g1 in seqGenes1)
        {
            if (best1To2.TryGetValue(g1.Id, out var hit) &&
                best2To1Id.TryGetValue(hit.hit.Id, out string? backId) &&
                backId == g1.Id)
            {
                rbh.Add(new OrthologPair(
                    Gene1Id: g1.Id,
                    Gene2Id: hit.hit.Id,
                    Identity: hit.identity,
                    Coverage: hit.coverage,
                    AlignmentLength: hit.alignLen));
            }
        }

        return rbh;
    }

    /// <summary>
    /// Best hits are recorded per gene id, so an id repeated within one genome would merge two genes (a pair reported twice,
    /// another lost). Reciprocal-BLAST tools reject repeated identifiers (Cock et al. 2015, <c>blast_rbh.py</c>).
    /// </summary>
    private static void ThrowIfRepeatedGeneId(IReadOnlyList<Gene> genes, string paramName)
    {
        var ids = new HashSet<string>(StringComparer.Ordinal);
        foreach (var gene in genes)
        {
            if (!ids.Add(gene.Id))
                throw new ArgumentException($"Gene id '{gene.Id}' occurs more than once in one genome.", paramName);
        }
    }

    /// <summary>
    /// Alignment-free similarity of two gene sequences used by the k-mer best-hit methods: identity = Jaccard index of the
    /// distinct 5-mer sets (<see cref="KmerAnalyzer.JaccardSimilarity(string, string, int)"/>); coverage = shared 5-mers over
    /// the smaller set (the larger of the two <see cref="KmerAnalyzer.ContainmentIndex(string, string, int)"/> values);
    /// alignment length = the shorter sequence length (no alignment is computed). All zero below 5 nt.
    /// </summary>
    private static (double identity, double coverage, int alignLength) CalculateSequenceSimilarity(
        string seq1, string seq2)
    {
        const int k = 5;

        if (seq1.Length < k || seq2.Length < k)
            return (0, 0, 0);

        double identity = KmerAnalyzer.JaccardSimilarity(seq1, seq2, k);
        double coverage = Math.Max(
            KmerAnalyzer.ContainmentIndex(seq1, seq2, k),
            KmerAnalyzer.ContainmentIndex(seq2, seq1, k));

        return (identity, coverage, Math.Min(seq1.Length, seq2.Length));
    }

    // --- Signed-permutation breakpoint model (Bafna & Pevzner 1998; Tannier et al. 2009) ---
    // A genome's marker order is a signed permutation; the target (genome 2) is relabelled to the
    // identity. The permutation is extended with a left sentinel 0 and a right sentinel n+1
    // (Bafna & Pevzner 1998, SIAM J. Discrete Math. 11(2):224–240). A consecutive pair (x, y) of
    // the extended permutation is a BREAKPOINT iff it is not an identity adjacency, i.e. iff
    // y != x + 1 (this single signed test subsumes both the (x,y) and (-y,-x) clauses of the
    // breakpoint definition because a reversal negates the signs of the block it reverses —
    // Hunter College CompBio Lecture 16). Each breakpoint marks a rearrangement boundary;
    // for a linear signed permutation the count b gives the lower bound d >= b/2 on the reversal
    // distance (Hunter Lecture 16). Multichromosomal / circular genomes: Tannier et al. (2009),
    // BMC Bioinformatics 10:120, d_BP = n - a - e/2.

    /// <summary>Left sentinel prepended to the extended signed permutation (π₀ = 0). Bafna &amp; Pevzner (1998).</summary>
    private const int LeftSentinel = 0;

    /// <summary>Weight of a telomere relative to an adjacency in the breakpoint distance <c>n − a − e/2</c> (Tannier et al. 2009).</summary>
    private const double TelomereWeight = 0.5;

    /// <summary>
    /// Detects genome rearrangements between two gene orders as <b>breakpoints</b> of the signed
    /// gene order. Orthologous markers (via <paramref name="orthologMap"/>) are the common gene set;
    /// genes without an ortholog are ignored, and <see cref="Gene.GenomeId"/> names the chromosome
    /// (list order is the gene order within it).
    /// </summary>
    /// <remarks>
    /// <para>
    /// <b>One linear chromosome in each genome</b> (signed permutation): markers are read in genome-1
    /// order, relabelled to genome 2's rank with a sign for relative strand, and the permutation is
    /// extended with sentinels <c>0</c> and <c>n+1</c>. Every consecutive pair with <c>y ≠ x + 1</c>
    /// is a breakpoint (Bafna &amp; Pevzner 1998; Hunter College CompBio Lecture 16), reported as one
    /// event with <see cref="RearrangementEvent.TargetPosition"/> <c>"x-&gt;y"</c>. The chromosome
    /// ends are fixed, so this count differs from <see cref="CalculateBreakpointDistance"/>.
    /// </para>
    /// <para>
    /// <b>Several chromosomes</b> in either genome, or any circular chromosome
    /// (<paramref name="circularChromosomes"/>): genomes are sets of adjacencies of gene extremities
    /// and telomeres, chromosomes are unoriented (Tannier, Zheng &amp; Sankoff 2009). One event is
    /// reported for each genome-1 adjacency and each genome-1 telomere absent from genome 2;
    /// <see cref="RearrangementEvent.TargetPosition"/> names the two extremities with genome-2 gene
    /// ids (<c>"h1_h|h4_t"</c>; a telomere is <c>"h1_t|telomere"</c>).
    /// <see cref="RearrangementType.Translocation"/>: the disrupted adjacency (for a telomere, the
    /// adjacency that replaces it in genome 2) joins markers of two different chromosomes of the
    /// other genome (translocation, fusion or fission); otherwise
    /// <see cref="RearrangementType.Inversion"/> if the two markers' relative orientation differs
    /// between the genomes, else <see cref="RearrangementType.Transposition"/>.
    /// </para>
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order.</param>
    /// <param name="genome2Genes">Genes of genome 2 in chromosomal order.</param>
    /// <param name="orthologMap">Anchor map: genome-1 gene id → orthologous genome-2 gene id (one-to-one).</param>
    /// <param name="circularChromosomes">Chromosome ids (<see cref="Gene.GenomeId"/>) that are circular; null or empty: all linear.</param>
    /// <returns>One <see cref="RearrangementEvent"/> per breakpoint, in genome-1 order.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor (thrown on enumeration).</exception>
    public static IEnumerable<RearrangementEvent> DetectRearrangements(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        return DetectRearrangementsIterator(genome1Genes, genome2Genes, orthologMap, circularChromosomes);
    }

    /// <summary>
    /// Breakpoint distance between two genomes over their common (orthologous) markers,
    /// <c>d = n − a − e/2</c>, where <c>n</c> is the number of markers, <c>a</c> the number of common
    /// adjacencies and <c>e</c> the number of common telomeres (Tannier, Zheng &amp; Sankoff 2009,
    /// <i>BMC Bioinformatics</i> 10:120). Valid for linear, circular, multichromosomal and mixed
    /// genomes; <see cref="Gene.GenomeId"/> names the chromosome and chromosomes are unoriented
    /// (reading a linear chromosome from the other end does not change it).
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order.</param>
    /// <param name="genome2Genes">Genes of genome 2 in chromosomal order.</param>
    /// <param name="orthologMap">Anchor map: genome-1 gene id → orthologous genome-2 gene id (one-to-one).</param>
    /// <param name="circularChromosomes">Chromosome ids that are circular; null or empty: all linear.</param>
    /// <returns>The distance, a multiple of 0.5 in <c>[0, n]</c>.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor.</exception>
    public static double CalculateBreakpointDistance(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);

        // Every marker missing from the extremity sets is a weighted loss: n − a − e/2 equals the
        // total weight (adjacency 1, telomere 1/2) of genome-1 elements that genome 2 lacks.
        var links2 = BuildExtremityLinks(markers2, circularChromosomes);
        return EnumerateLinks(markers1, circularChromosomes)
            .Where(l => !(links2.TryGetValue(l.First, out var partner) && partner == l.Second))
            .Sum(l => l.Second is null ? TelomereWeight : 1.0);
    }

    /// <summary>A common marker: its identity (genome-2 rank), strand and source gene.</summary>
    private readonly record struct Marker(int Rank, int Sign, Gene Gene);

    /// <summary>A gene extremity: marker rank and head (true) or tail.</summary>
    private readonly record struct Extremity(int Rank, bool Head);

    /// <summary>Common markers of both genomes, each in its own genome's order.</summary>
    private static (List<Marker> Genome1, List<Marker> Genome2) CollectMarkers(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap)
    {
        // Genome-2 rank index (1-based so sentinel 0 cannot collide with a real marker).
        var genome2Rank = new Dictionary<string, int>(genome2Genes.Count);
        var duplicated = new HashSet<string>();
        for (int i = 0; i < genome2Genes.Count; i++)
        {
            if (!genome2Rank.TryAdd(genome2Genes[i].Id, i + 1))
                duplicated.Add(genome2Genes[i].Id);
        }

        var genome1 = new List<Marker>();
        var used = new HashSet<int>();
        var seen1 = new HashSet<string>();
        foreach (var g1 in genome1Genes)
        {
            if (!orthologMap.TryGetValue(g1.Id, out string? ortholog) ||
                !genome2Rank.TryGetValue(ortholog, out int rank))
                continue;

            // Breakpoints are defined on genomes with a single copy of every marker.
            if (!seen1.Add(g1.Id) || !used.Add(rank) || duplicated.Contains(ortholog))
                throw new ArgumentException(
                    $"Orthologous markers must be one-to-one; '{g1.Id}' -> '{ortholog}' repeats a gene.",
                    nameof(orthologMap));

            genome1.Add(new Marker(rank, g1.Strand == '-' ? -1 : 1, g1));
        }

        var genome2 = used.OrderBy(r => r)
            .Select(r => new Marker(r, genome2Genes[r - 1].Strand == '-' ? -1 : 1, genome2Genes[r - 1]))
            .ToList();

        return (genome1, genome2);
    }

    private static Extremity LeftEnd(Marker m) => new(m.Rank, m.Sign < 0);

    private static Extremity RightEnd(Marker m) => new(m.Rank, m.Sign > 0);

    /// <summary>
    /// Adjacencies (both extremities) and telomeres (<c>Second</c> null) of a genome, with the gene
    /// after each (the flanking gene for a telomere).
    /// </summary>
    private static IEnumerable<(Extremity First, Extremity? Second, Gene After)> EnumerateLinks(
        IReadOnlyList<Marker> markers,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var circular = circularChromosomes is null ? [] : new HashSet<string>(circularChromosomes);
        foreach (var chromosome in markers.GroupBy(m => m.Gene.GenomeId))
        {
            var order = chromosome.ToList();
            bool isCircular = circular.Contains(chromosome.Key);
            if (!isCircular)
                yield return (LeftEnd(order[0]), null, order[0].Gene);

            for (int i = 1; i < order.Count; i++)
                yield return (RightEnd(order[i - 1]), LeftEnd(order[i]), order[i].Gene);

            if (isCircular)
                yield return (RightEnd(order[^1]), LeftEnd(order[0]), order[0].Gene);
            else
                yield return (RightEnd(order[^1]), null, order[^1].Gene);
        }
    }

    /// <summary>Extremity → its neighbour (null for a telomere).</summary>
    private static Dictionary<Extremity, Extremity?> BuildExtremityLinks(
        IReadOnlyList<Marker> markers,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var links = new Dictionary<Extremity, Extremity?>(2 * markers.Count);
        foreach (var (first, second, _) in EnumerateLinks(markers, circularChromosomes))
        {
            links[first] = second;
            if (second is { } other)
                links[other] = first;
        }

        return links;
    }

    private static IEnumerable<RearrangementEvent> DetectRearrangementsIterator(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);
        if (markers1.Count == 0)
            yield break;

        bool hasCircular = circularChromosomes is { Count: > 0 } &&
            markers1.Concat(markers2).Any(m => circularChromosomes.Contains(m.Gene.GenomeId));
        bool unichromosomal =
            markers1.Select(m => m.Gene.GenomeId).Distinct().Count() == 1 &&
            markers2.Select(m => m.Gene.GenomeId).Distinct().Count() == 1;

        var events = unichromosomal && !hasCircular
            ? PermutationBreakpoints(markers1, markers2)
            : MultichromosomalBreakpoints(markers1, markers2, circularChromosomes);

        foreach (var rearrangement in events)
            yield return rearrangement;
    }

    private static IEnumerable<RearrangementEvent> PermutationBreakpoints(
        IReadOnlyList<Marker> markers1,
        IReadOnlyList<Marker> markers2)
    {
        // A permutation of fewer than 2 markers has no internal adjacency, hence no breakpoint.
        int n = markers1.Count;
        if (n < 2)
            yield break;

        // Relative signed permutation: each genome-1 marker's genome-2 order position 1..n,
        // signed + when the strands agree.
        var position = new Dictionary<int, (int Order, int Sign)>(n);
        for (int i = 0; i < n; i++)
            position[markers2[i].Rank] = (i + 1, markers2[i].Sign);

        // Extended permutation (0, π, n+1): a pair (x, y) is a breakpoint iff y != x + 1.
        int prev = LeftSentinel;
        for (int i = 0; i <= n; i++)
        {
            int curr = n + 1;
            if (i < n)
            {
                var (order, sign) = position[markers1[i].Rank];
                curr = markers1[i].Sign == sign ? order : -order;
            }

            if (curr != prev + 1)
            {
                yield return new RearrangementEvent(
                    Type: ClassifyBoundary(prev, curr),
                    GenomeId: markers1[0].Gene.GenomeId,
                    // Start of the marker after the boundary (of the last marker for the right end).
                    Position: markers1[Math.Min(i, n - 1)].Gene.Start,
                    Length: Math.Abs(curr - prev),
                    TargetPosition: $"{prev}->{curr}");
            }

            prev = curr;
        }
    }

    private static IEnumerable<RearrangementEvent> MultichromosomalBreakpoints(
        IReadOnlyList<Marker> markers1,
        IReadOnlyList<Marker> markers2,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var links2 = BuildExtremityLinks(markers2, circularChromosomes);
        var byRank1 = markers1.ToDictionary(m => m.Rank);
        var byRank2 = markers2.ToDictionary(m => m.Rank);
        var index1 = new Dictionary<string, int>();
        for (int i = 0; i < markers1.Count; i++)
            index1[markers1[i].Gene.Id] = i;

        // Do the two markers keep their relative orientation in both genomes?
        bool SameOrientation(int a, int b) =>
            byRank1[a].Sign * byRank1[b].Sign == byRank2[a].Sign * byRank2[b].Sign;

        string Name(Extremity x) => $"{byRank2[x.Rank].Gene.Id}_{(x.Head ? 'h' : 't')}";

        var events = new List<(int Order, RearrangementEvent Event)>();
        foreach (var (first, second, after) in EnumerateLinks(markers1, circularChromosomes))
        {
            var partner = links2[first];
            if (partner == second)
                continue;

            // The pair of markers that decides the type: the genome-1 adjacency itself, or (for a
            // genome-1 telomere) the genome-2 adjacency that joins this end to another marker.
            var other = second ?? partner!.Value;
            var chromosomes = second is null ? byRank1 : byRank2;
            var type = RearrangementType.Translocation;
            if (chromosomes[first.Rank].Gene.GenomeId == chromosomes[other.Rank].Gene.GenomeId)
            {
                type = SameOrientation(first.Rank, other.Rank)
                    ? RearrangementType.Transposition
                    : RearrangementType.Inversion;
            }

            events.Add((index1[after.Id], new RearrangementEvent(
                Type: type,
                GenomeId: after.GenomeId,
                Position: after.Start,
                Length: second is null ? 0 : 1,
                TargetPosition: $"{Name(first)}|{(second is { } s ? Name(s) : "telomere")}")));
        }

        foreach (var (_, rearrangement) in events.OrderBy(e => e.Order))
            yield return rearrangement;
    }

    /// <summary>
    /// Classifies a single breakpoint boundary (the signed pair <paramref name="x"/>→<paramref name="y"/>
    /// of the extended permutation) into a <see cref="RearrangementType"/>: a sign reversal across the
    /// boundary (a negative value) indicates an
    /// <b>inversion</b> (a reversal negates the signs of the block it reverses — Hunter College CompBio
    /// Lecture 16); an orientation-preserving discontinuity (both values positive, non-consecutive)
    /// indicates a <b>transposition</b> (a block relocated to a new position preserving orientation —
    /// Bafna &amp; Pevzner 1998).
    /// </summary>
    private static RearrangementType ClassifyBoundary(int x, int y)
    {
        // A reversal negates the signs of the block it reverses, a transposition does not: a
        // breakpoint touching a reversed (negative) marker is an inversion boundary.
        return x < 0 || y < 0 ? RearrangementType.Inversion : RearrangementType.Transposition;
    }

    /// <summary>
    /// Classifies a detected <see cref="RearrangementEvent"/> by its breakpoint signature. The event's
    /// <see cref="RearrangementEvent.TargetPosition"/> records the signed pair <c>x-&gt;y</c> spanning the
    /// breakpoint; a sign reversal across the pair denotes an <b>inversion</b> (a reversal negates the
    /// signs of the reversed block — Hunter College CompBio Lecture 16), while an orientation-preserving
    /// discontinuity denotes a <b>transposition</b> (Bafna &amp; Pevzner 1998, <i>SIAM J. Discrete Math.</i>
    /// 11(2):224–240). The label is exact when a single reversal or transposition separates the
    /// genomes; with several operations a boundary alone does not determine the scenario. Events of
    /// multichromosomal or circular comparisons carry no signed pair and keep their stored
    /// <see cref="RearrangementEvent.Type"/>.
    /// </summary>
    /// <param name="rearrangement">A breakpoint event produced by <see cref="DetectRearrangements"/>.</param>
    /// <returns>The rearrangement type implied by the breakpoint signature.</returns>
    public static RearrangementType ClassifyRearrangement(RearrangementEvent rearrangement)
    {
        // Re-derive (x, y) from TargetPosition "x->y" when available; otherwise trust the stored Type.
        if (rearrangement.TargetPosition is string tp)
        {
            int arrow = tp.IndexOf("->", StringComparison.Ordinal);
            if (arrow > 0 &&
                int.TryParse(tp.AsSpan(0, arrow), out int x) &&
                int.TryParse(tp.AsSpan(arrow + 2), out int y))
            {
                return ClassifyBoundary(x, y);
            }
        }

        return rearrangement.Type;
    }

    // --- CompareGenomes: two-genome core/dispensable partition + fraction of collinear genes ---
    // Tettelin H, et al. (2005) PNAS 102(39):13950–13955, https://doi.org/10.1073/pnas.0506758102:
    // the pan-genome = "a core genome containing genes present in all strains" plus "a dispensable
    // genome composed of genes absent from one or more strains and genes that are unique to each
    // strain". For two genomes a gene with an ortholog in the other genome is CORE, a gene without
    // one is DISPENSABLE (genome-specific). Orthologs are reciprocal best hits by default, or the
    // pairs the caller supplies. OverallSynteny is MCScanX's "Number of collinear genes /
    // Number of all genes" (out_utils.cc print_align).

    /// <summary>Default minimum similarity of the k-mer reciprocal best hits (COMPGEN-RBH-001).</summary>
    private const double DefaultCompareMinIdentity = DefaultMinIdentity;

    /// <summary>
    /// Default minimum block size passed by CompareGenomes to the MCScanX chaining: the MCScanX
    /// <c>MATCH_SIZE</c> default (5). The MCScanX E-value cutoff (1e-5) applies as well.
    /// </summary>
    private const int DefaultCompareMinSyntenicBlockSize = DefaultMinAnchors;

    /// <summary>
    /// Compares two gene-annotated genomes: orthologs as k-mer reciprocal best hits
    /// (<see cref="FindReciprocalBestHits"/>), then the partition, synteny and rearrangement analysis of
    /// <see cref="CompareGenomes(IReadOnlyList{Gene}, IReadOnlyList{Gene}, IEnumerable{OrthologPair}, int, IReadOnlyCollection{string})"/>
    /// (all chromosomes linear). The k-mer hits suit nucleotide sequences of closely related genomes; for proteomes pass the
    /// pairs of <see cref="FindOrthologsByAlignment"/> to the other overload.
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="minOrthologIdentity">Minimum 5-mer Jaccard similarity of a reciprocal best hit.</param>
    /// <param name="minSyntenicBlockSize">MCScanX <c>MATCH_SIZE</c>.</param>
    /// <returns>The comparison result.</returns>
    /// <exception cref="ArgumentNullException">Either gene list is null.</exception>
    /// <exception cref="ArgumentException">A gene id is repeated within one genome.</exception>
    public static ComparisonResult CompareGenomes(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        double minOrthologIdentity = DefaultCompareMinIdentity,
        int minSyntenicBlockSize = DefaultCompareMinSyntenicBlockSize)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ThrowIfRepeatedGeneId(genome1Genes, nameof(genome1Genes));
        ThrowIfRepeatedGeneId(genome2Genes, nameof(genome2Genes));

        return CompareGenomes(
            genome1Genes, genome2Genes,
            FindReciprocalBestHits(genome1Genes, genome2Genes, minOrthologIdentity).ToList(),
            minSyntenicBlockSize);
    }

    /// <summary>
    /// Compares two gene-annotated genomes on given ortholog pairs, for example from
    /// <see cref="FindOrthologsByAlignment"/> (bit-score reciprocal best hits, one-to-one) or the co-orthologs of
    /// <see cref="FindInParanoidGroups"/> (many-to-many).
    /// </summary>
    /// <remarks>
    /// <para><b>Partition</b> (Tettelin et al. 2005, <i>PNAS</i> 102:13950): a gene with at least one ortholog is core, a gene
    /// with none is genome-specific. <see cref="ComparisonResult.ConservedGenes"/> counts ortholog groups (connected
    /// components of the pair graph), which equals the number of pairs when they are one-to-one; then
    /// <c>ConservedGenes + GenomeSpecificGenes_i = |genome_i|</c>.</para>
    /// <para><b>Synteny</b>: MCScanX blocks over all pairs; <see cref="ComparisonResult.OverallSynteny"/> is the number of
    /// distinct genes (of both genomes) in the reported blocks divided by the number of genes of both genomes (MCScanX
    /// "Percentage of collinear genes", inter-genome run <c>-b 2</c>).</para>
    /// <para><b>Rearrangements</b>: <see cref="DetectRearrangements"/> needs single-copy markers, so only the pairs whose two
    /// genes occur in no other pair are used.</para>
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="orthologs">Ortholog pairs (genome-1 id, genome-2 id); a repeated pair counts once.</param>
    /// <param name="minSyntenicBlockSize">MCScanX <c>MATCH_SIZE</c>.</param>
    /// <param name="circularChromosomes">Chromosome ids that are circular (rearrangement analysis); null: all linear.</param>
    /// <returns>The comparison result; <see cref="ComparisonResult.Orthologs"/> holds the distinct pairs.</returns>
    /// <exception cref="ArgumentNullException">A gene list or <paramref name="orthologs"/> is null.</exception>
    /// <exception cref="ArgumentException">A gene id is repeated within one genome, or a pair names an unknown gene.</exception>
    public static ComparisonResult CompareGenomes(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IEnumerable<OrthologPair> orthologs,
        int minSyntenicBlockSize = DefaultCompareMinSyntenicBlockSize,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologs);
        ThrowIfRepeatedGeneId(genome1Genes, nameof(genome1Genes));
        ThrowIfRepeatedGeneId(genome2Genes, nameof(genome2Genes));

        var pairs = orthologs.DistinctBy(o => (o.Gene1Id, o.Gene2Id)).ToList();
        var ids1 = genome1Genes.Select(g => g.Id).ToHashSet();
        var ids2 = genome2Genes.Select(g => g.Id).ToHashSet();
        foreach (var pair in pairs)
        {
            if (!ids1.Contains(pair.Gene1Id) || !ids2.Contains(pair.Gene2Id))
                throw new ArgumentException(
                    $"Ortholog pair '{pair.Gene1Id}' - '{pair.Gene2Id}' names a gene absent from its genome.",
                    nameof(orthologs));
        }

        var partners1 = pairs.ToLookup(o => o.Gene1Id, o => o.Gene2Id);
        var partners2 = pairs.ToLookup(o => o.Gene2Id, o => o.Gene1Id);

        var collinear1 = new HashSet<string>();
        var collinear2 = new HashSet<string>();
        var syntenicBlocks = ChainSyntenicBlocks(
            genome1Genes, genome2Genes, pairs.Select(o => (o.Gene1Id, o.Gene2Id)),
            minSyntenicBlockSize, DefaultMaxGaps, DefaultMaxEValue, DefaultOverlapWindow,
            (id1, id2) =>
            {
                collinear1.Add(id1);
                collinear2.Add(id2);
            });

        var singleCopy = pairs
            .Where(o => partners1[o.Gene1Id].Count() == 1 && partners2[o.Gene2Id].Count() == 1)
            .ToDictionary(o => o.Gene1Id, o => o.Gene2Id);
        var rearrangements = DetectRearrangements(genome1Genes, genome2Genes, singleCopy, circularChromosomes).ToList();

        int allGenes = genome1Genes.Count + genome2Genes.Count;
        double synteny = allGenes > 0 ? (double)(collinear1.Count + collinear2.Count) / allGenes : 0;

        return new ComparisonResult(
            SyntenicBlocks: syntenicBlocks,
            Orthologs: pairs,
            Rearrangements: rearrangements,
            OverallSynteny: synteny,
            ConservedGenes: CountOrthologGroups(partners1, partners2),
            GenomeSpecificGenes1: genome1Genes.Count - partners1.Count,
            GenomeSpecificGenes2: genome2Genes.Count - partners2.Count);
    }

    /// <summary>Connected components of the bipartite ortholog graph.</summary>
    private static int CountOrthologGroups(ILookup<string, string> partners1, ILookup<string, string> partners2)
    {
        var visited1 = new HashSet<string>();
        var pending = new Stack<string>();
        int groups = 0;
        foreach (var seed in partners1)
        {
            if (!visited1.Add(seed.Key))
                continue;

            groups++;
            pending.Push(seed.Key);
            while (pending.Count > 0)
            {
                foreach (var id2 in partners1[pending.Pop()])
                {
                    foreach (var id1 in partners2[id2])
                    {
                        if (visited1.Add(id1))
                            pending.Push(id1);
                    }
                }
            }
        }

        return groups;
    }

    // --- Conserved gene clusters ---
    // Each genome is read as the sequence of ortholog-GROUP labels of its genes. Gene.GenomeId names the
    // chromosome: a cluster occurrence never spans two chromosomes.
    //  * maxGap = 0: COMMON INTERVALS (Uno & Yagiura 2000; Heber & Stoye 2001; with repeated labels
    //    Didier et al. 2013, Schmidt & Stoye 2004): every set of groups that is the set of ALL genes of
    //    some window in EVERY genome.
    //  * maxGap > 0: GENE TEAMS (max-gap clusters; Bergeron, Corteel & Raffinot 2002; Beal et al. 2004;
    //    with paralogs He & Goldwasser 2005, J Comput Biol 12:638, Definitions 7-11).

    /// <summary>Smallest meaningful cluster has size 2 (intervals are defined for i &lt; j; Bui-Xuan et al. 2013 §2).</summary>
    private const int MinCommonIntervalSize = 2;

    /// <summary>
    /// Finds gene clusters conserved in all genomes. With <paramref name="maxGap"/> = 0 (default) the
    /// result is every <b>common interval</b>: a set of ortholog groups that is exactly the content of a
    /// contiguous window in <i>every</i> genome (Uno &amp; Yagiura 2000; Heber &amp; Stoye 2001; paralogs:
    /// Didier et al. 2013). With <paramref name="maxGap"/> &gt; 0 the result is the <b>gene teams</b> of
    /// <see cref="FindGeneTeams"/> (maximal sets only). Genes with no group in
    /// <paramref name="orthologGroups"/> are non-members.
    /// </summary>
    /// <param name="genomes">Genomes, each a gene list in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="orthologGroups">Map: gene id → ortholog-group id.</param>
    /// <param name="minClusterSize">Minimum number of distinct ortholog groups per cluster (raised to 2). Default 3.</param>
    /// <param name="maxGap">Maximum number of other genes between neighbouring members of a cluster. Default 0 (contiguous).</param>
    /// <returns>Clusters as ordinally sorted group-label lists, ordered by size then labels; empty for fewer than two genomes.</returns>
    /// <exception cref="ArgumentNullException">A genome list, genome or map is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxGap"/> is negative.</exception>
    public static IEnumerable<IReadOnlyList<string>> FindConservedClusters(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups,
        int minClusterSize = 3,
        int maxGap = 0)
    {
        ArgumentNullException.ThrowIfNull(genomes);
        ArgumentNullException.ThrowIfNull(orthologGroups);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);

        if (maxGap > 0)
            return FindGeneTeams(genomes, orthologGroups, maxGap, minClusterSize);

        if (genomes.Count < MinCommonIntervalSize)
            return Array.Empty<IReadOnlyList<string>>();

        var (sequences, labels) = EncodeClusterGenomes(genomes, orthologGroups);
        return SortClusters(EnumerateCommonIntervals(sequences, labels, Math.Max(minClusterSize, MinCommonIntervalSize)));
    }

    /// <summary>
    /// Finds <b>gene teams</b> (max-gap clusters) of two or more genomes: a set of ortholog groups that in
    /// every genome is the content of a chain of member genes, on one chromosome, with at most
    /// <paramref name="maxGap"/> other genes between neighbours (δ = maxGap + 1), such that these chains
    /// cannot be extended together with a larger set (He &amp; Goldwasser 2005, Definitions 7-11; Béal et al.
    /// 2004 for one gene per group). Member order is free. Teams are found by their divide-and-conquer:
    /// restrict every genome to the common groups and cut at gaps larger than δ until nothing changes.
    /// </summary>
    /// <param name="genomes">Genomes, each a gene list in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="orthologGroups">Map: gene id → ortholog-group id.</param>
    /// <param name="maxGap">Maximum number of other genes between neighbouring members (0 = adjacent).</param>
    /// <param name="minClusterSize">Minimum number of distinct ortholog groups per team (raised to 2).</param>
    /// <returns>Distinct teams as ordinally sorted group-label lists, ordered by size then labels.</returns>
    public static IReadOnlyList<IReadOnlyList<string>> FindGeneTeams(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups,
        int maxGap,
        int minClusterSize = 2)
    {
        ArgumentNullException.ThrowIfNull(genomes);
        ArgumentNullException.ThrowIfNull(orthologGroups);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);

        if (genomes.Count < MinCommonIntervalSize)
            return Array.Empty<IReadOnlyList<string>>();

        int minSize = Math.Max(minClusterSize, MinCommonIntervalSize);
        var (sequences, labels) = EncodeClusterGenomes(genomes, orthologGroups);
        // Positions are gene ranks; a chromosome separator is kept further than any gap.
        long delta = maxGap + 1L;
        var positions = new long[sequences.Length][];
        var whole = new int[sequences.Length][];
        for (int g = 0; g < sequences.Length; g++)
        {
            var sequence = sequences[g];
            positions[g] = new long[sequence.Length];
            long offset = 0;
            for (int i = 0; i < sequence.Length; i++)
            {
                if (sequence[i] == ChromosomeBreak)
                    offset += delta;
                positions[g][i] = i + offset;
            }

            whole[g] = Enumerable.Range(0, sequence.Length).Where(i => sequence[i] >= 0).ToArray();
        }

        var teams = new List<List<string>>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var pending = new Stack<int[][]>();
        pending.Push(whole);
        while (pending.Count > 0)
        {
            var parts = pending.Pop();
            var common = new HashSet<int>(parts[0].Select(i => sequences[0][i]));
            for (int g = 1; g < parts.Length; g++)
                common.IntersectWith(parts[g].Select(i => sequences[g][i]));
            if (common.Count < minSize)
                continue;

            bool split = false;
            for (int g = 0; g < parts.Length && !split; g++)
            {
                var kept = parts[g].Where(i => common.Contains(sequences[g][i])).ToArray();
                parts[g] = kept;
                int start = 0;
                for (int i = 1; i <= kept.Length; i++)
                {
                    if (i < kept.Length && positions[g][kept[i]] - positions[g][kept[i - 1]] <= delta)
                        continue;
                    if (start == 0 && i == kept.Length)
                        break; // a single δ-run: nothing to cut.

                    var child = (int[][])parts.Clone();
                    child[g] = kept[start..i];
                    pending.Push(child);
                    start = i;
                    split = true;
                }
            }

            if (split)
                continue;

            // Every genome is one δ-run over the same groups: a team.
            AddCluster(common.Select(c => labels[c]), seen, teams);
        }

        return SortClusters(teams);
    }

    // Sequence codes that are not ortholog groups.
    private const int NonMember = -1;
    private const int ChromosomeBreak = -2;

    /// <summary>Encodes each genome as group numbers, chromosome by chromosome (list order within a chromosome).</summary>
    private static (int[][] Sequences, List<string> Labels) EncodeClusterGenomes(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups)
    {
        var codes = new Dictionary<string, int>(StringComparer.Ordinal);
        var labels = new List<string>();
        var sequences = new int[genomes.Count][];
        for (int g = 0; g < genomes.Count; g++)
        {
            ArgumentNullException.ThrowIfNull(genomes[g]);
            var sequence = new List<int>(genomes[g].Count);
            foreach (var chromosome in genomes[g].GroupBy(x => x.GenomeId ?? string.Empty, StringComparer.Ordinal))
            {
                if (sequence.Count > 0)
                    sequence.Add(ChromosomeBreak);
                foreach (var gene in chromosome)
                {
                    int code = NonMember;
                    if (orthologGroups.TryGetValue(gene.Id, out string? group) && group is not null &&
                        !codes.TryGetValue(group, out code))
                    {
                        codes[group] = code = labels.Count;
                        labels.Add(group);
                    }

                    sequence.Add(code);
                }
            }

            sequences[g] = sequence.ToArray();
        }

        return (sequences, labels);
    }

    /// <summary>
    /// All common intervals of the sequences in O(k·n²) plus output size: the candidate sets are the
    /// windows of the first sequence, grown to the right from every start; in each other sequence the
    /// positions of the members are marked incrementally and merged into runs, and a set of size c is an
    /// interval there iff some run holds c distinct groups (table of distinct counts per window, as in
    /// Algorithm CI of Schmidt &amp; Stoye 2004).
    /// </summary>
    private static List<List<string>> EnumerateCommonIntervals(int[][] sequences, List<string> labels, int minSize)
    {
        int groups = labels.Count;
        var others = sequences.Length - 1;
        var occurrences = new List<int>[others][];
        var distinct = new int[others][][];
        var marked = new bool[others][];
        var runStart = new int[others][];
        var runEnd = new int[others][];
        for (int g = 0; g < others; g++)
        {
            var sequence = sequences[g + 1];
            int n = sequence.Length;
            marked[g] = new bool[n];
            runStart[g] = new int[n];
            runEnd[g] = new int[n];
            occurrences[g] = new List<int>[groups];
            for (int c = 0; c < groups; c++)
                occurrences[g][c] = new List<int>();

            distinct[g] = new int[n][];
            var lastStart = new int[groups];
            Array.Fill(lastStart, -1);
            for (int a = 0; a < n; a++)
            {
                if (sequence[a] < 0)
                {
                    distinct[g][a] = Array.Empty<int>();
                    continue;
                }

                occurrences[g][sequence[a]].Add(a);
                // distinct[a][b - a]: groups in [a, b], up to the next non-member.
                int end = a;
                while (end < n && sequence[end] >= 0)
                    end++;
                var row = new int[end - a];
                int count = 0;
                for (int b = a; b < end; b++)
                {
                    if (lastStart[sequence[b]] != a)
                    {
                        lastStart[sequence[b]] = a;
                        count++;
                    }

                    row[b - a] = count;
                }

                distinct[g][a] = row;
            }
        }

        var result = new List<List<string>>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var first = sequences[0];
        var members = new List<int>();
        var lastSeen = new int[groups];
        Array.Fill(lastSeen, -1);
        for (int start = 0; start < first.Length; start++)
        {
            members.Clear();
            foreach (var flags in marked)
                Array.Clear(flags);

            bool exhausted = false;
            for (int end = start; end < first.Length && first[end] >= 0 && !exhausted; end++)
            {
                int group = first[end];
                if (lastSeen[group] == start)
                    continue;

                lastSeen[group] = start;
                members.Add(group);
                bool common = true;
                for (int g = 0; g < others; g++)
                {
                    bool found = false;
                    foreach (int p in occurrences[g][group])
                    {
                        marked[g][p] = true;
                        int left = p > 0 && marked[g][p - 1] ? runStart[g][p - 1] : p;
                        int right = p + 1 < marked[g].Length && marked[g][p + 1] ? runEnd[g][p + 1] : p;
                        runStart[g][right] = left;
                        runEnd[g][left] = right;
                        found |= distinct[g][left][right - left] == members.Count;
                    }

                    // A group absent from one genome rules out every larger window too.
                    exhausted |= occurrences[g][group].Count == 0;
                    common &= found;
                }

                if (common && members.Count >= minSize)
                    AddCluster(members.Select(c => labels[c]), seen, result);
            }
        }

        return result;
    }

    private static void AddCluster(IEnumerable<string> members, HashSet<string> seen, List<List<string>> clusters)
    {
        var sorted = members.ToList();
        sorted.Sort(StringComparer.Ordinal);
        if (seen.Add(string.Join("\u0001", sorted)))
            clusters.Add(sorted);
    }

    /// <summary>Deterministic, genome-order-independent output: by size, then lexicographically by joined labels.</summary>
    private static IReadOnlyList<IReadOnlyList<string>> SortClusters(List<List<string>> clusters)
        => clusters
            .OrderBy(c => c.Count)
            .ThenBy(c => string.Join("\u0001", c), StringComparer.Ordinal)
            .ToList<IReadOnlyList<string>>();

    // --- Average Nucleotide Identity (ANI) — Goris et al. 2007 (ANIb) ---
    // ANI of two genomes is the mean nucleotide identity of the conserved (alignable) genomic
    // fragments. The query genome is cut into consecutive non-overlapping fragments of a fixed
    // length, each fragment is aligned to the reference genome, and the per-fragment identity is
    // computed over the fragment length. Fragments whose best alignment passes the identity and
    // alignable-region cut-offs contribute to the mean; the rest are discarded.
    // Source: Goris J, Konstantinidis KT, Klappenbach JA, Coenye T, Vandamme P, Tiedje JM (2007).
    //   "DNA-DNA hybridization values and their relationship to whole-genome sequence similarities."
    //   Int J Syst Evol Microbiol 57:81-91. DOI:10.1099/ijs.0.64483-0 (Methods, ANI calculation).

    // Goris et al. 2007 cut the query genome into consecutive 1020 nt fragments to mirror the
    // ~1 kb fragmentation of genomic DNA in DDH experiments ("cut into consecutive 1020 nt
    // fragments").
    private const int DefaultAniFragmentLength = 1020;

    // Goris et al. 2007: a BLASTN match contributes to ANI only when it shows "more than 30 %
    // overall sequence identity (recalculated to an identity along the entire sequence)".
    private const double DefaultAniMinIdentity = 0.30;

    // Goris et al. 2007: the match must span "an alignable region of at least 70 % of their
    // length" (i.e. 70 % of the fragment length).
    private const double DefaultAniMinAlignableFraction = 0.70;

    // Per-fragment identity and ANI are fractions in [0, 1].
    private const double MaxIdentity = 1.0;

    /// <summary>
    /// Calculates the Average Nucleotide Identity (ANI) between two genomes following the ANIb
    /// definition of Goris et al. (2007, <i>Int J Syst Evol Microbiol</i> 57:81-91). The
    /// <paramref name="querySequence"/> is cut into consecutive non-overlapping fragments of
    /// <paramref name="fragmentLength"/> nucleotides; each fragment is locally aligned (ungapped)
    /// to <paramref name="referenceSequence"/> to find its best match. The match contributes to
    /// ANI only when its identity recalculated over the whole fragment exceeds
    /// <paramref name="minIdentity"/> and its alignable region covers at least
    /// <paramref name="minAlignableFraction"/> of the fragment. ANI is the mean of the qualifying
    /// fragments' identities. ANI ≈ 95 % corresponds to the 70 % DDH species boundary.
    /// </summary>
    /// <param name="querySequence">Query genome nucleotide sequence (the one that is fragmented).</param>
    /// <param name="referenceSequence">Reference genome nucleotide sequence searched against.</param>
    /// <param name="fragmentLength">Fragment length in nucleotides; Goris et al. use 1020.</param>
    /// <param name="minIdentity">Minimum per-fragment identity (over the fragment length) to keep a match; Goris et al. use 0.30.</param>
    /// <param name="minAlignableFraction">Minimum fraction of the fragment that must align; Goris et al. use 0.70.</param>
    /// <param name="gapped">
    /// When <see langword="true"/> each fragment is placed by a <b>gapped</b> Smith-Waterman local
    /// alignment against the reference (as Goris et al. use gapped BLASTN), so insertions/deletions
    /// between query and reference are recovered. When <see langword="false"/> (default) the faster
    /// ungapped best-offset placement is used, which is exact for substitution-only divergence.
    /// </param>
    /// <returns>
    /// ANI as a fraction in [0, 1] (mean identity of qualifying fragments), or 0 when either
    /// sequence is null/empty, no fragment of the requested length fits, or no fragment qualifies.
    /// </returns>
    public static double CalculateANI(
        string querySequence,
        string referenceSequence,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = false)
    {
        if (string.IsNullOrEmpty(querySequence) || string.IsNullOrEmpty(referenceSequence))
            return 0;
        if (fragmentLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(fragmentLength), "Fragment length must be positive.");

        string query = querySequence.ToUpperInvariant();
        string reference = referenceSequence.ToUpperInvariant();

        // Goris et al. 2007: consecutive (non-overlapping) fragments of the query genome.
        var qualifyingIdentities = new List<double>();
        for (int start = 0; start + fragmentLength <= query.Length; start += fragmentLength)
        {
            (double identity, double alignableFraction) = gapped
                ? BestGappedFragmentMatch(query.Substring(start, fragmentLength), reference)
                : BestUngappedFragmentMatch(query.AsSpan(start, fragmentLength), reference);

            // Keep only matches passing BOTH the identity and the alignable-region cut-offs.
            if (identity > minIdentity && alignableFraction >= minAlignableFraction)
                qualifyingIdentities.Add(identity);
        }

        return qualifyingIdentities.Count > 0 ? qualifyingIdentities.Average() : 0;
    }

    /// <summary>
    /// Calculates the <b>reciprocal (bidirectional)</b> Average Nucleotide Identity between two
    /// genomes as the mean of the two single-direction ANIb values, ANI(A&#8594;B) and ANI(B&#8594;A).
    /// Goris et al. (2007) perform the BLASTN search in both directions ("reverse searching, i.e.
    /// in which the reference genome is used as the query, was also performed to provide reciprocal
    /// values"); averaging the two directions yields a symmetric ANI. The parameters are passed
    /// through to <see cref="CalculateANI"/> for each direction.
    /// </summary>
    /// <param name="genomeA">First genome nucleotide sequence.</param>
    /// <param name="genomeB">Second genome nucleotide sequence.</param>
    /// <param name="fragmentLength">Fragment length in nucleotides; Goris et al. use 1020.</param>
    /// <param name="minIdentity">Minimum per-fragment identity to keep a match; Goris et al. use 0.30.</param>
    /// <param name="minAlignableFraction">Minimum fraction of the fragment that must align; Goris et al. use 0.70.</param>
    /// <param name="gapped">Whether to use gapped fragment placement (see <see cref="CalculateANI"/>).</param>
    /// <returns>
    /// The symmetric reciprocal ANI as a fraction in [0, 1] — the arithmetic mean of the two
    /// directional ANI values — or 0 when either sequence is null/empty.
    /// </returns>
    public static double CalculateReciprocalAni(
        string genomeA,
        string genomeB,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = false)
    {
        if (string.IsNullOrEmpty(genomeA) || string.IsNullOrEmpty(genomeB))
            return 0;
        if (fragmentLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(fragmentLength), "Fragment length must be positive.");

        double forward = CalculateANI(genomeA, genomeB, fragmentLength, minIdentity, minAlignableFraction, gapped);
        double reverse = CalculateANI(genomeB, genomeA, fragmentLength, minIdentity, minAlignableFraction, gapped);

        // Goris et al. 2007 reciprocal value: mean of the two directional ANIs (the only operands).
        return (forward + reverse) / 2.0;
    }

    /// <summary>
    /// Finds the best ungapped local placement of <paramref name="fragment"/> within
    /// <paramref name="reference"/> and returns (identity over the fragment length, alignable
    /// fraction). Identity is the number of matching bases at the best offset divided by the
    /// fragment length ("recalculated to an identity along the entire sequence", Goris et al. 2007).
    /// For ungapped full-length placement the alignable region equals the fragment, so the alignable
    /// fraction is 1.0 whenever any placement fits; it is 0 only when the reference is shorter than
    /// the fragment (no placement of the full fragment exists).
    /// </summary>
    private static (double identity, double alignableFraction) BestUngappedFragmentMatch(
        ReadOnlySpan<char> fragment, string reference)
    {
        int fragLen = fragment.Length;
        if (reference.Length < fragLen)
            return (0.0, 0.0);

        int bestMatches = 0;
        ReadOnlySpan<char> refSpan = reference.AsSpan();
        for (int offset = 0; offset + fragLen <= refSpan.Length; offset++)
        {
            int matches = 0;
            for (int k = 0; k < fragLen; k++)
            {
                if (fragment[k] == refSpan[offset + k])
                    matches++;
            }
            if (matches > bestMatches)
            {
                bestMatches = matches;
                if (bestMatches == fragLen)
                    break; // Perfect placement; cannot improve.
            }
        }

        double identity = Math.Min((double)bestMatches / fragLen, MaxIdentity);
        return (identity, MaxIdentity);
    }

    /// <summary>
    /// Finds the best <b>gapped</b> local (Smith-Waterman) placement of <paramref name="fragment"/>
    /// within <paramref name="reference"/> and returns (identity recalculated over the fragment
    /// length, alignable fraction over the fragment length). This mirrors Goris et al. (2007), whose
    /// best BLASTN match is gapped: per-fragment identity = identical aligned columns / fragment
    /// length (pyani: <c>ani_pid = ani_alnids / qlen</c>); alignable fraction = ungapped aligned
    /// columns / fragment length (pyani: <c>ani_alnlen = blast_alnlen - blast_gaps</c>,
    /// <c>ani_coverage = ani_alnlen / qlen</c>). Reuses <see cref="SequenceAligner"/> for the
    /// alignment so the gapped dynamic-programming logic is shared with the rest of the library.
    /// </summary>
    private static (double identity, double alignableFraction) BestGappedFragmentMatch(
        string fragment, string reference)
    {
        int fragLen = fragment.Length;
        if (fragLen == 0 || reference.Length == 0)
            return (0.0, 0.0);

        AlignmentResult result = SequenceAligner.LocalAlign(fragment, reference, SequenceAligner.BlastDna);

        string a1 = result.AlignedSequence1; // fragment side, may contain '-'
        string a2 = result.AlignedSequence2; // reference side, may contain '-'
        if (a1.Length == 0)
            return (0.0, 0.0);

        int identicalColumns = 0;   // aligned columns where both bases are equal (and not gaps)
        int ungappedColumns = 0;    // aligned columns with no gap on either side (alnlen - gaps)
        for (int i = 0; i < a1.Length; i++)
        {
            char c1 = a1[i];
            char c2 = a2[i];
            if (c1 == AlignmentGap || c2 == AlignmentGap)
                continue;
            ungappedColumns++;
            if (c1 == c2)
                identicalColumns++;
        }

        // Goris/pyani: identity and coverage are BOTH recalculated over the full fragment length.
        double identity = Math.Min((double)identicalColumns / fragLen, MaxIdentity);
        double alignableFraction = Math.Min((double)ungappedColumns / fragLen, MaxIdentity);
        return (identity, alignableFraction);
    }

    // Gap character used by SequenceAligner in its aligned output strings.
    private const char AlignmentGap = '-';

    // Default word (tuple) size for the word-match dot plot. EMBOSS dottup uses a default
    // wordsize of 10 (Rice, Longden & Bleasby 2000; EMBOSS dottup manual). A dot is drawn
    // wherever an exact word of this length is shared by both sequences (Gibbs & McIntyre 1970).
    private const int DefaultDotPlotWordSize = 10;

    // Default sampling step along sequence 1. Step 1 examines every starting position, which is
    // the standard exhaustive word-match dot matrix (Gibbs & McIntyre 1970).
    private const int DefaultDotPlotStepSize = 1;

    /// <summary>
    /// Generates a word-match (k-tuple) dot plot of two sequences in the style of EMBOSS
    /// <c>dottup</c>: it reports every position pair (x, y) at which an exact word of length
    /// <paramref name="wordSize"/> starting at <c>sequence1[x]</c> equals the word starting at
    /// <c>sequence2[y]</c>. Plotting the returned coordinates yields the classic dot matrix in
    /// which regions of similarity appear as diagonal runs (Gibbs &amp; McIntyre 1970; Rice et al. 2000).
    /// </summary>
    /// <param name="sequence1">First sequence; positions map to the x coordinate (0-based).</param>
    /// <param name="sequence2">Second sequence; positions map to the y coordinate (0-based).</param>
    /// <param name="wordSize">
    /// Length of the exact-match word (tuple). Longer words show less random noise but are less
    /// sensitive; shorter words are more sensitive but noisier (EMBOSS dottup). Must be positive.
    /// </param>
    /// <param name="stepSize">
    /// Sampling step along <paramref name="sequence1"/>; 1 examines every start position. Must be positive.
    /// </param>
    /// <returns>
    /// Lazily yielded (x, y) coordinate pairs of exact word matches; empty when either sequence is
    /// null/empty or shorter than <paramref name="wordSize"/>. Comparison is case-insensitive.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="wordSize"/> or <paramref name="stepSize"/> is not positive.
    /// </exception>
    public static IEnumerable<(int x, int y)> GenerateDotPlot(
        string sequence1,
        string sequence2,
        int wordSize = DefaultDotPlotWordSize,
        int stepSize = DefaultDotPlotStepSize)
    {
        if (wordSize <= 0)
            throw new ArgumentOutOfRangeException(nameof(wordSize), "Word size must be positive.");
        if (stepSize <= 0)
            throw new ArgumentOutOfRangeException(nameof(stepSize), "Step size must be positive.");

        return GenerateDotPlotIterator(sequence1, sequence2, wordSize, stepSize);
    }

    private static IEnumerable<(int x, int y)> GenerateDotPlotIterator(
        string sequence1,
        string sequence2,
        int wordSize,
        int stepSize)
    {
        if (string.IsNullOrEmpty(sequence1) || string.IsNullOrEmpty(sequence2))
            yield break;
        if (sequence1.Length < wordSize || sequence2.Length < wordSize)
            yield break;

        // Build a SuffixTree on sequence2: after O(n) construction every wordSize-length query is
        // located in O(wordSize + occurrences), giving exact word-match enumeration (dottup-style).
        var suffixTree = global::SuffixTree.SuffixTree.Build(sequence2.ToUpperInvariant());

        // Slide an exact word along sequence1 and report each occurrence found in sequence2.
        for (int i = 0; i <= sequence1.Length - wordSize; i += stepSize)
        {
            string word = sequence1.Substring(i, wordSize).ToUpperInvariant();
            foreach (int j in suffixTree.FindAllOccurrences(word))
            {
                yield return (i, j);
            }
        }
    }
}
