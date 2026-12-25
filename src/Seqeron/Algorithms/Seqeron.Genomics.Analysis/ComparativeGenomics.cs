using System.Text;
using Seqeron.Genomics.Alignment;

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Provides comparative genomics algorithms for analyzing relationships between genomes.
/// Includes synteny detection, genome rearrangements, and ortholog identification.
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary>
    /// Represents a syntenic block between two genomes (or two segments of one genome).
    /// </summary>
    /// <remarks>
    /// <see cref="Identity"/> is the arithmetic mean of <see cref="OrthologPair.Identity"/> over the anchor pairs of the block,
    /// and null when the anchors were given as bare gene ids (MCScanX itself reports no block identity). It is on the scale
    /// of the method that made the pairs: alignment identity for <see cref="FindOrthologsByAlignment"/>, 5-mer Jaccard
    /// similarity for <see cref="FindReciprocalBestHits"/>.
    /// </remarks>
    public readonly record struct SyntenicBlock(
        string Genome1Id,
        int Start1,
        int End1,
        string Genome2Id,
        int Start2,
        int End2,
        bool IsInverted,
        int GeneCount,
        double? Identity)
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
    /// <remarks>
    /// The meaning of the fields depends on the analysis that made the event:
    /// <list type="bullet">
    /// <item><description><see cref="DetectRearrangements"/>, one linear chromosome per genome: one breakpoint <c>(x, y)</c> of the
    /// signed permutation. <c>Position</c> = genome-1 start of the marker after the breakpoint (of the last marker at the right
    /// end); <c>Length</c> = <c>|y − x|</c>, the jump in marker numbers across the breakpoint (not a segment length);
    /// <c>TargetPosition</c> = <c>"x-&gt;y"</c>.</description></item>
    /// <item><description><see cref="DetectRearrangements"/>, several or circular chromosomes: one genome-1 adjacency or telomere
    /// absent from genome 2. <c>Length</c> = 1 for an adjacency, 0 for a telomere; <c>TargetPosition</c> = the two genome-2
    /// extremities (<c>"h1_h|h4_t"</c>, <c>"h1_t|telomere"</c>).</description></item>
    /// <item><description><see cref="FindUnsharedGeneSegments"/>: one segment of genes without an ortholog. <c>GenomeId</c> and
    /// <c>Position</c> are those of its first gene (in the genome that carries it: genome 1 for a deletion, genome 2 for an
    /// insertion), <c>Length</c> = number of genes, <c>TargetPosition</c> = the flanking marker extremities.</description></item>
    /// </list>
    /// </remarks>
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
        /// <summary>Breakpoint whose two markers change their relative orientation (a reversed segment).</summary>
        Inversion,

        /// <summary>Breakpoint involving an exchange between chromosomes that is not a fusion or a fission.</summary>
        Translocation,

        /// <summary>Genes of genome 1 without an ortholog in genome 2 (<see cref="FindUnsharedGeneSegments"/>).</summary>
        Deletion,

        /// <summary>Genes of genome 2 without an ortholog in genome 1 (<see cref="FindUnsharedGeneSegments"/>).</summary>
        Insertion,

        /// <summary>
        /// Not produced by any method of this class: the breakpoint and unshared-segment models are defined on genomes
        /// without duplicated markers (one-to-one orthologs), and the input carries no homology between genes of one genome.
        /// </summary>
        Duplication,

        /// <summary>Breakpoint within one chromosome whose two markers keep their relative orientation.</summary>
        Transposition,

        /// <summary>
        /// Two chromosome ends joined: telomeres of two different genome-1 chromosomes that are adjacent in genome 2
        /// (the DCJ operation on two telomeres, Bergeron, Mixtacki &amp; Stoye 2006/2008).
        /// </summary>
        Fusion,

        /// <summary>
        /// A chromosome cut in two: a genome-1 adjacency whose extremities are both telomeres in genome 2, on two
        /// different genome-2 chromosomes (the inverse of <see cref="Fusion"/>).
        /// </summary>
        Fission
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

    // --- MCScanX (Wang et al. 2012, NAR 40(7):e49) ---
    // Anchor collapsing, DP chaining, chain extraction and the E-value are CollinearityChainer
    // (Infrastructure, port of github.com/wyp1125/MCScanX); this file ranks the genes and maps the chains to blocks.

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
    /// <param name="minAnchors">MCScanX <c>MATCH_SIZE</c> (default 5, ≥ 1): score cutoff 50 × minAnchors.</param>
    /// <param name="maxGap">MCScanX <c>MAX_GAPS</c> (default 25): maximum intervening genes between anchors.</param>
    /// <param name="maxEValue">
    /// MCScanX <c>E_VALUE</c> (default 1e-5): a block is reported when its E-value is below this. With the default,
    /// an isolated perfectly collinear run needs 7 anchors (E = 4.6e-6; 5 anchors give 3.7e-3). Pass
    /// <see cref="double.PositiveInfinity"/> to keep every chain that reaches the score cutoff (with
    /// <paramref name="minAnchors"/> = 1 that includes single anchors, E ≥ 2, which MCScanX always drops).
    /// </param>
    /// <param name="overlapWindow">MCScanX <c>OVERLAP_WINDOW</c> (default 5) for anchor collapsing.</param>
    /// <returns>Blocks per sequence pair: forward blocks, then inverted blocks, each by descending score;
    /// <see cref="SyntenicBlock.Identity"/> is null (the anchors carry no identity).</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minAnchors"/> is below 1, <paramref name="maxGap"/>
    /// or <paramref name="overlapWindow"/> is negative, or <paramref name="maxEValue"/> is negative or NaN.</exception>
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

        return ChainSyntenicBlocks(
            RankGenes(genome1Genes), RankGenes(genome2Genes), anchorPairs,
            ChainingOptions(minAnchors, maxGap, maxEValue, overlapWindow), isOneGenome: false);
    }

    /// <summary>
    /// Finds collinear blocks inside one genome, that is duplicated segments (MCScanX intra-species mode, <c>-b 1</c>;
    /// Wang et al. 2012), with the same ranking, chaining, cutoffs and E-value as <see cref="FindSyntenicBlocks"/>.
    /// </summary>
    /// <remarks>
    /// <para>A pair may name its two genes in either order and may occur more than once; a gene paired with itself is ignored.
    /// The first segment of a block (<see cref="SyntenicBlock.Genome1Id"/>, <see cref="SyntenicBlock.Start1"/>) is the one on
    /// the sequence whose name sorts first, or the earlier one on the same sequence.</para>
    /// <para>On one sequence, a chain whose two segments overlap is a tandem array and is not reported (MCScanX
    /// <c>check_overlap</c>). MCScanX also applies that test to the inverted search, on mirrored ranks, and so drops some
    /// inverted blocks whose segments do not overlap; they are reported here
    /// (see <see cref="CollinearityChainer.FindChains"/>).</para>
    /// </remarks>
    /// <param name="genes">All genes of the genome; <see cref="Gene.GenomeId"/> names the sequence (chromosome).</param>
    /// <param name="paralogPairs">Homologous (gene id, gene id) pairs inside the genome; unknown ids are ignored.</param>
    /// <param name="minAnchors">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="maxGap">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="maxEValue">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <param name="overlapWindow">See <see cref="FindSyntenicBlocks"/>.</param>
    /// <returns>Blocks per sequence pair: forward blocks, then inverted blocks.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A cutoff is out of range.</exception>
    public static IEnumerable<SyntenicBlock> FindSyntenicBlocksWithinGenome(
        IReadOnlyList<Gene> genes,
        IEnumerable<(string Gene1Id, string Gene2Id)> paralogPairs,
        int minAnchors = DefaultMinAnchors,
        int maxGap = DefaultMaxGaps,
        double maxEValue = DefaultMaxEValue,
        int overlapWindow = DefaultOverlapWindow)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(paralogPairs);

        var ranks = RankGenes(genes);
        return ChainSyntenicBlocks(
            ranks, ranks, paralogPairs,
            ChainingOptions(minAnchors, maxGap, maxEValue, overlapWindow), isOneGenome: true);
    }

    /// <summary>The MCScanX parameters; throws for values <see cref="CollinearityChainer"/> does not accept.</summary>
    private static CollinearityChainer.Options ChainingOptions(int minAnchors, int maxGap, double maxEValue, int overlapWindow)
    {
        var options = new CollinearityChainer.Options(
            MatchSize: minAnchors, MaxGaps: maxGap, MaxEValue: maxEValue, OverlapWindow: overlapWindow);
        _ = CollinearityChainer.FindChains([], options); // validate even when there is nothing to chain
        return options;
    }

    /// <summary>
    /// One MCScanX run: anchors are grouped by sequence pair and chained by <see cref="CollinearityChainer.FindChains"/>.
    /// <paramref name="onCollinearPair"/> receives the (first id, second id) of every anchor of every reported block
    /// (MCScanX's <c>colgenes</c>); with <paramref name="identities"/> each block gets the mean identity of its anchors.
    /// </summary>
    private static List<SyntenicBlock> ChainSyntenicBlocks(
        Dictionary<string, RankedGene> ranks1,
        Dictionary<string, RankedGene> ranks2,
        IEnumerable<(string Gene1Id, string Gene2Id)> anchorPairs,
        CollinearityChainer.Options options,
        bool isOneGenome,
        IReadOnlyDictionary<(string, string), double>? identities = null,
        Action<string, string>? onCollinearPair = null)
    {
        // One list of anchors per (first sequence, second sequence) pair. As in MCScanX (read_data.cc), the x axis is the
        // sequence whose name sorts first (Swapped records that x belongs to genome 2); within one genome and one sequence
        // it is the earlier gene.
        var sequencePairs = new Dictionary<(string Mol1, string Mol2), List<AnchorPoint>>();
        var seen = new HashSet<(string, string)>();
        foreach (var (id1, id2) in anchorPairs)
        {
            if (id1 is null || id2 is null ||
                !ranks1.TryGetValue(id1, out var g1) || !ranks2.TryGetValue(id2, out var g2))
                continue;

            if (isOneGenome)
            {
                int order = string.CompareOrdinal(g1.Gene.GenomeId ?? string.Empty, g2.Gene.GenomeId ?? string.Empty);
                if (order == 0)
                    order = g1.Rank.CompareTo(g2.Rank);
                if (order == 0)
                    continue; // a gene paired with itself
                if (order > 0)
                    (g1, g2) = (g2, g1);
            }

            if (!seen.Add((g1.Gene.Id, g2.Gene.Id)))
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
            var points = entry.Value;
            if (points.Count < options.MatchSize)
                continue;

            bool swapped = string.CompareOrdinal(entry.Key.Mol2, entry.Key.Mol1) < 0;
            var anchors = points.ConvertAll(p => new CollinearityChainer.Anchor(
                p.X.Rank, p.Y.Rank, p.X.Gene.Start, p.X.Gene.End, p.Y.Gene.Start, p.Y.Gene.End));
            bool isSelfComparison = isOneGenome && entry.Key.Mol1 == entry.Key.Mol2;

            foreach (var chain in CollinearityChainer.FindChains(anchors, options, isSelfComparison))
            {
                var members = chain.Anchors.Select(i => points[i]).ToList();
                var genePairs = members.ConvertAll(p => swapped ? (p.Y.Gene, p.X.Gene) : (p.X.Gene, p.Y.Gene));

                if (onCollinearPair is not null)
                    foreach (var (first, second) in genePairs)
                        onCollinearPair(first.Id, second.Id);

                blocks.Add(new SyntenicBlock(
                    Genome1Id: genePairs[0].Item1.GenomeId,
                    Start1: genePairs.Min(p => Math.Min(p.Item1.Start, p.Item1.End)),
                    End1: genePairs.Max(p => Math.Max(p.Item1.Start, p.Item1.End)),
                    Genome2Id: genePairs[0].Item2.GenomeId,
                    Start2: genePairs.Min(p => Math.Min(p.Item2.Start, p.Item2.End)),
                    End2: genePairs.Max(p => Math.Max(p.Item2.Start, p.Item2.End)),
                    IsInverted: chain.IsInverted,
                    GeneCount: members.Count,
                    Identity: identities is null ? null : genePairs.Average(p => identities[(p.Item1.Id, p.Item2.Id)]))
                {
                    Score = chain.Score,
                    EValue = chain.EValue
                });
            }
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
    /// Minimum 5-mer Jaccard similarity for a hit to qualify (default 0.3). A convention of this library, not a published
    /// cutoff, and not equivalent to the E-value gate of Moreno-Hagelsieb &amp; Latimer (2008): unrelated DNA sequences
    /// exceed 0.3 by chance from a few hundred nucleotides on (about 0.4 at 900 nt). Significance is tested separately for
    /// nucleotide pairs (<see cref="IsSignificantSimilarity"/>, E ≤ 1×10⁻⁶).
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
    /// <exception cref="ArgumentOutOfRangeException">A cutoff is outside [0, 1] or NaN.</exception>
    public static IEnumerable<OrthologPair> FindParalogs(
        IReadOnlyList<Gene> genes,
        double minIdentity = DefaultMinIdentity,
        double minCoverage = DefaultMinCoverage)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minCoverage);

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
    private static int BestSegmentScore(string query, string target, int diagonal) =>
        BestSegment(query, target, diagonal).Score;

    /// <summary>
    /// <see cref="BestSegmentScore"/> with the segment's query start (inclusive) and end (exclusive) under
    /// <see cref="SequenceAligner.BlastDna"/>. With <paramref name="xDrop"/> a segment also ends where its running
    /// score falls more than that below its maximum (the BLAST ungapped X-drop rule), so a segment never bridges a
    /// deeper dip.
    /// </summary>
    private static (int Score, int QueryStart, int QueryEnd) BestSegment(
        string query, string target, int diagonal, int xDrop = int.MaxValue, Func<char, char, int>? columnScore = null)
    {
        var scoring = SequenceAligner.BlastDna;
        int best = 0, running = 0, runMax = 0, runStart = 0, bestStart = 0, bestEnd = 0;
        for (int i = Math.Max(0, diagonal); i < query.Length && i - diagonal < target.Length; i++)
        {
            if (running == 0)
                runStart = i;
            char q = query[i], t = target[i - diagonal];
            int column = columnScore?.Invoke(q, t) ?? (q == t ? scoring.Match : scoring.Mismatch);
            running = Math.Max(0, running + column);
            runMax = Math.Max(runMax, running);
            if (running == 0 || runMax - running > xDrop)
                running = runMax = 0;
            if (running > best)
            {
                best = running;
                bestStart = runStart;
                bestEnd = i + 1;
            }
        }

        return (best, bestStart, bestEnd);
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
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minCoverage);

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
    /// The type follows the DCJ operations on linear chromosomes (Bergeron, Mixtacki &amp; Stoye):
    /// <see cref="RearrangementType.Fission"/> for an adjacency whose two extremities are telomeres of two
    /// different genome-2 chromosomes; <see cref="RearrangementType.Fusion"/> for a telomere that genome 2
    /// joins to a telomere of another genome-1 chromosome (both joined telomeres are reported, so one fusion
    /// gives two events and one fission one, each fusion or fission adding 1 to
    /// <see cref="CalculateBreakpointDistance"/>). Otherwise
    /// <see cref="RearrangementType.Translocation"/> if the disrupted adjacency (for a telomere, the
    /// adjacency that replaces it in genome 2) joins markers of two different chromosomes of the
    /// other genome, <see cref="RearrangementType.Inversion"/> if the two markers' relative orientation differs
    /// between the genomes, else <see cref="RearrangementType.Transposition"/>. Like the other labels, these
    /// describe one breakpoint, not a rearrangement scenario.
    /// </para>
    /// <para>Genes without an ortholog (insertions and deletions) are reported by
    /// <see cref="FindUnsharedGeneSegments"/>.</para>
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

    /// <summary>
    /// Finds the gene content that only one of the two genomes has, as <b>segments</b>: maximal runs of consecutive genes
    /// without an ortholog on one chromosome, the units that the DCJ-indel model inserts or deletes in one operation
    /// (the labels of the <i>G</i>-adjacencies of Braga, Willing &amp; Stoye 2010/2011). Runs of genome 1 are
    /// <see cref="RearrangementType.Deletion"/> events, runs of genome 2 <see cref="RearrangementType.Insertion"/> events.
    /// </summary>
    /// <remarks>
    /// A run may be flanked by two common markers, by one marker and a chromosome end, or be a whole chromosome without any
    /// common marker; on a circular chromosome a run continues from the last gene to the first.
    /// <see cref="RearrangementEvent.TargetPosition"/> names the two flanking extremities with genome-2 gene ids, as
    /// <see cref="DetectRearrangements"/> does (<c>"h1_h|h2_t"</c>, <c>"telomere|h1_t"</c>, <c>"telomere|telomere"</c>),
    /// and is null for a whole circular chromosome. Each event is one segment present in the genomes as given; a
    /// rearrangement scenario can bring segments together first and remove them in fewer operations, so the number of
    /// events is an upper bound of the indel operations (see <see cref="CalculateDcjIndelDistance"/>). Duplicated genes are not modelled:
    /// a copy without an ortholog pair is part of an unshared segment.
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="orthologMap">Anchor map: genome-1 gene id → orthologous genome-2 gene id (one-to-one).</param>
    /// <param name="circularChromosomes">Chromosome ids that are circular; null or empty: all linear.</param>
    /// <returns>Deletions in genome-1 order, then insertions in genome-2 order (chromosomes in order of first appearance).</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor (thrown on enumeration).</exception>
    public static IEnumerable<RearrangementEvent> FindUnsharedGeneSegments(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        return FindUnsharedGeneSegmentsIterator(genome1Genes, genome2Genes, orthologMap, circularChromosomes);
    }

    private static IEnumerable<RearrangementEvent> FindUnsharedGeneSegmentsIterator(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);
        var byRank2 = markers2.ToDictionary(m => m.Rank);

        // Common markers by gene id; in genome 1 they carry the genome-2 rank, so both sides name the same extremities.
        var common1 = markers1.ToDictionary(m => m.Gene.Id);
        var common2 = markers2.ToDictionary(m => m.Gene.Id);

        foreach (var deletion in UnsharedRuns(genome1Genes, common1, byRank2, circularChromosomes, RearrangementType.Deletion))
            yield return deletion;
        foreach (var insertion in UnsharedRuns(genome2Genes, common2, byRank2, circularChromosomes, RearrangementType.Insertion))
            yield return insertion;
    }

    private static IEnumerable<RearrangementEvent> UnsharedRuns(
        IReadOnlyList<Gene> genes,
        IReadOnlyDictionary<string, Marker> common,
        IReadOnlyDictionary<int, Marker> byRank2,
        IReadOnlyCollection<string>? circularChromosomes,
        RearrangementType type)
    {
        foreach (var chromosome in genes.GroupBy(g => g.GenomeId))
        {
            var order = chromosome.ToList();
            bool isCircular = circularChromosomes?.Contains(chromosome.Key) == true;
            var anchors = Enumerable.Range(0, order.Count).Where(i => common.ContainsKey(order[i].Id)).ToList();

            if (anchors.Count == 0)
            {
                yield return Segment(order[0], order.Count, isCircular ? null : "telomere|telomere");
                continue;
            }

            if (!isCircular && anchors[0] > 0)
                yield return Segment(order[0], anchors[0], $"telomere|{Name(LeftEnd(common[order[anchors[0]].Id]))}");

            for (int a = 0; a < anchors.Count; a++)
            {
                bool last = a == anchors.Count - 1;
                int from = anchors[a];
                // The run after this marker ends at the next marker: around the circle, or at the chromosome end.
                int end = isCircular ? anchors[0] + order.Count : order.Count;
                int to = last ? end : anchors[a + 1];
                int length = to - from - 1;
                if (length == 0)
                    continue;

                string left = Name(RightEnd(common[order[from].Id]));
                string right = last && !isCircular ? "telomere" : Name(LeftEnd(common[order[to % order.Count].Id]));
                yield return Segment(order[(from + 1) % order.Count], length, $"{left}|{right}");
            }
        }

        string Name(Extremity x) => ExtremityName(x, byRank2);

        RearrangementEvent Segment(Gene first, int length, string? flanks) =>
            new(type, first.GenomeId, first.Start, length, flanks);
    }

    /// <summary>A gene extremity named by the genome-2 gene id of its marker: <c>"h1_h"</c> (head) or <c>"h1_t"</c> (tail).</summary>
    private static string ExtremityName(Extremity x, IReadOnlyDictionary<int, Marker> byRank2) =>
        $"{byRank2[x.Rank].Gene.Id}_{(x.Head ? 'h' : 't')}";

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
        var links1 = BuildExtremityLinks(markers1, circularChromosomes);
        var links2 = BuildExtremityLinks(markers2, circularChromosomes);
        var byRank1 = markers1.ToDictionary(m => m.Rank);
        var byRank2 = markers2.ToDictionary(m => m.Rank);
        var index1 = new Dictionary<string, int>();
        for (int i = 0; i < markers1.Count; i++)
            index1[markers1[i].Gene.Id] = i;

        // Do the two markers keep their relative orientation in both genomes?
        bool SameOrientation(int a, int b) =>
            byRank1[a].Sign * byRank1[b].Sign == byRank2[a].Sign * byRank2[b].Sign;

        string Name(Extremity x) => ExtremityName(x, byRank2);

        bool DifferentChromosomes(IReadOnlyDictionary<int, Marker> genome, Extremity x, Extremity y) =>
            genome[x.Rank].Gene.GenomeId != genome[y.Rank].Gene.GenomeId;

        var events = new List<(int Order, RearrangementEvent Event)>();
        foreach (var (first, second, after) in EnumerateLinks(markers1, circularChromosomes))
        {
            var partner = links2[first];
            if (partner == second)
                continue;

            RearrangementType type;
            if (second is { } end && partner is null && links2[end] is null &&
                DifferentChromosomes(byRank2, first, end))
            {
                // Adjacency -> two telomeres on two chromosomes: the chromosome was cut.
                type = RearrangementType.Fission;
            }
            else if (second is null && links1[partner!.Value] is null &&
                DifferentChromosomes(byRank1, first, partner.Value))
            {
                // Two telomeres of two chromosomes -> adjacency: the chromosomes were joined.
                type = RearrangementType.Fusion;
            }
            else
            {
                // The pair of markers that decides the type: the genome-1 adjacency itself, or (for a
                // genome-1 telomere) the genome-2 adjacency that joins this end to another marker.
                var other = second ?? partner!.Value;
                var chromosomes = second is null ? byRank1 : byRank2;
                if (DifferentChromosomes(chromosomes, first, other))
                    type = RearrangementType.Translocation;
                else
                    type = SameOrientation(first.Rank, other.Rank) ? RearrangementType.Transposition : RearrangementType.Inversion;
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
    /// "Percentage of collinear genes", inter-genome run <c>-b 2</c>). <see cref="SyntenicBlock.Identity"/> is the mean
    /// <see cref="OrthologPair.Identity"/> of the block's anchor pairs (of a repeated pair, the first one).</para>
    /// <para><b>Rearrangements</b>: <see cref="DetectRearrangements"/> needs single-copy markers, so only the pairs whose two
    /// genes occur in no other pair are used.</para>
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="orthologs">Ortholog pairs (genome-1 id, genome-2 id); a repeated pair counts once.</param>
    /// <param name="minSyntenicBlockSize">MCScanX <c>MATCH_SIZE</c> (≥ 1).</param>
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
        => CompareGenomes(
            genome1Genes, genome2Genes, orthologs, minSyntenicBlockSize, circularChromosomes,
            DefaultMaxGaps, DefaultMaxEValue, DefaultOverlapWindow);

    /// <summary>
    /// <see cref="CompareGenomes(IReadOnlyList{Gene}, IReadOnlyList{Gene}, IEnumerable{OrthologPair}, int, IReadOnlyCollection{string})"/>
    /// with the remaining MCScanX parameters of the synteny step (see <see cref="FindSyntenicBlocks"/>).
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1.</param>
    /// <param name="genome2Genes">Genes of genome 2.</param>
    /// <param name="orthologs">Ortholog pairs (genome-1 id, genome-2 id).</param>
    /// <param name="minSyntenicBlockSize">MCScanX <c>MATCH_SIZE</c> (≥ 1).</param>
    /// <param name="circularChromosomes">Chromosome ids that are circular (rearrangement analysis); null: all linear.</param>
    /// <param name="maxGap">MCScanX <c>MAX_GAPS</c> (MCScanX default 25).</param>
    /// <param name="maxEValue">MCScanX <c>E_VALUE</c> of a syntenic block (MCScanX default 1e-5).</param>
    /// <param name="overlapWindow">MCScanX <c>OVERLAP_WINDOW</c> (MCScanX default 5).</param>
    /// <returns>The comparison result.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An MCScanX parameter is out of range.</exception>
    public static ComparisonResult CompareGenomes(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IEnumerable<OrthologPair> orthologs,
        int minSyntenicBlockSize,
        IReadOnlyCollection<string>? circularChromosomes,
        int maxGap,
        double maxEValue,
        int overlapWindow)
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
            RankGenes(genome1Genes), RankGenes(genome2Genes), pairs.Select(o => (o.Gene1Id, o.Gene2Id)),
            ChainingOptions(minSyntenicBlockSize, maxGap, maxEValue, overlapWindow),
            isOneGenome: false,
            identities: pairs.ToDictionary(o => (o.Gene1Id, o.Gene2Id), o => o.Identity),
            onCollinearPair: (id1, id2) =>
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
    // chromosome: a cluster occurrence never spans two chromosomes. On a circular chromosome it may continue
    // from the last gene to the first (Heber & Stoye 2001 §5-6; Béal et al. 2004 §5.2).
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
    /// <paramref name="orthologGroups"/> are non-members. A window of a circular chromosome
    /// (<paramref name="circularChromosomes"/>) may continue from its last gene to its first (common intervals of
    /// circular, multichromosomal and mixed genomes, Heber &amp; Stoye 2001, WABI, §5-6).
    /// </summary>
    /// <param name="genomes">Genomes, each a gene list in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="orthologGroups">Map: gene id → ortholog-group id.</param>
    /// <param name="minClusterSize">Minimum number of distinct ortholog groups per cluster (raised to 2). Default 3.</param>
    /// <param name="maxGap">Maximum number of other genes between neighbouring members of a cluster. Default 0 (contiguous).</param>
    /// <param name="circularChromosomes">Chromosome ids (<see cref="Gene.GenomeId"/>) that are circular, in any genome; null or empty: all linear.</param>
    /// <returns>Clusters as ordinally sorted group-label lists, ordered by size then labels; empty for fewer than two genomes.</returns>
    /// <exception cref="ArgumentNullException">A genome list, genome or map is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxGap"/> is negative.</exception>
    /// <remarks>
    /// Memory with <paramref name="maxGap"/> = 0 is quadratic in genome length: for every genome after the first, a table
    /// of the number of distinct groups in each window is held, one 32-bit integer per window of consecutive member genes
    /// (genes of a group), about 2·n² bytes for a run of n member genes (about 200 MB per further genome at n = 10,000;
    /// a circular chromosome of n genes counts as 2n − 1 positions). Non-member genes split the runs and shrink the
    /// tables. With <paramref name="maxGap"/> &gt; 0 (<see cref="FindGeneTeams"/>) no such table is built.
    /// </remarks>
    public static IEnumerable<IReadOnlyList<string>> FindConservedClusters(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups,
        int minClusterSize = 3,
        int maxGap = 0,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genomes);
        ArgumentNullException.ThrowIfNull(orthologGroups);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);

        if (maxGap > 0)
            return FindGeneTeams(genomes, orthologGroups, maxGap, minClusterSize, circularChromosomes);

        if (genomes.Count < MinCommonIntervalSize)
            return Array.Empty<IReadOnlyList<string>>();

        var (chromosomes, labels) = EncodeClusterGenomes(genomes, orthologGroups, circularChromosomes);
        var sequences = Array.ConvertAll(chromosomes, LinearizeForIntervals);
        return SortClusters(EnumerateCommonIntervals(sequences, labels, Math.Max(minClusterSize, MinCommonIntervalSize)));
    }

    /// <summary>
    /// Finds <b>gene teams</b> (max-gap clusters) of two or more genomes: a set of ortholog groups that in
    /// every genome is the content of a chain of member genes, on one chromosome, with at most
    /// <paramref name="maxGap"/> other genes between neighbours (δ = maxGap + 1), such that these chains
    /// cannot be extended together with a larger set (He &amp; Goldwasser 2005, Definitions 7-11; Béal et al.
    /// 2004 for one gene per group). Member order is free. Teams are found by their divide-and-conquer:
    /// restrict every genome to the common groups and cut at gaps larger than δ until nothing changes. On a
    /// circular chromosome (<paramref name="circularChromosomes"/>) the distance is also measured from the last
    /// gene to the first, so a chain may pass that point or go all around the chromosome (Béal et al. 2004,
    /// <i>Theoretical Computer Science</i> 320:395, §5.2).
    /// </summary>
    /// <param name="genomes">Genomes, each a gene list in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="orthologGroups">Map: gene id → ortholog-group id.</param>
    /// <param name="maxGap">Maximum number of other genes between neighbouring members (0 = adjacent).</param>
    /// <param name="minClusterSize">Minimum number of distinct ortholog groups per team (raised to 2).</param>
    /// <param name="circularChromosomes">Chromosome ids (<see cref="Gene.GenomeId"/>) that are circular, in any genome; null or empty: all linear.</param>
    /// <returns>Distinct teams as ordinally sorted group-label lists, ordered by size then labels.</returns>
    public static IReadOnlyList<IReadOnlyList<string>> FindGeneTeams(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups,
        int maxGap,
        int minClusterSize = 2,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genomes);
        ArgumentNullException.ThrowIfNull(orthologGroups);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);

        if (genomes.Count < MinCommonIntervalSize)
            return Array.Empty<IReadOnlyList<string>>();

        int minSize = Math.Max(minClusterSize, MinCommonIntervalSize);
        var (chromosomes, labels) = EncodeClusterGenomes(genomes, orthologGroups, circularChromosomes);
        // Positions are gene ranks along each chromosome; δ = maxGap + 1.
        long delta = maxGap + 1L;
        var sequences = new int[chromosomes.Length][];
        var places = new (int Chromosome, int Rank)[chromosomes.Length][];
        var whole = new int[chromosomes.Length][];
        for (int g = 0; g < chromosomes.Length; g++)
        {
            sequences[g] = chromosomes[g].SelectMany(c => c.Codes).ToArray();
            places[g] = chromosomes[g].SelectMany((c, id) => Enumerable.Range(0, c.Codes.Length).Select(rank => (id, rank))).ToArray();
            whole[g] = Enumerable.Range(0, sequences[g].Length).Where(i => sequences[g][i] >= 0).ToArray();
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
                var runs = DeltaRuns(kept, places[g], chromosomes[g], delta);
                if (runs.Count == 1)
                    continue; // a single δ-run: nothing to cut.

                foreach (var run in runs)
                {
                    var child = (int[][])parts.Clone();
                    child[g] = run;
                    pending.Push(child);
                }

                split = true;
            }

            if (split)
                continue;

            // Every genome is one δ-run over the same groups: a team.
            AddCluster(common.Select(c => labels[c]), seen, teams);
        }

        return SortClusters(teams);
    }

    /// <summary>
    /// Cuts member positions (ascending) into maximal δ-runs: a run ends where the next position is on another
    /// chromosome or more than δ genes further. On a circular chromosome the last and the first run are one when the
    /// distance across the end of the list is at most δ (Béal et al. 2004, §5.2).
    /// </summary>
    private static List<int[]> DeltaRuns(
        int[] positions, (int Chromosome, int Rank)[] places, List<ClusterChromosome> chromosomes, long delta)
    {
        var runs = new List<int[]>();
        int start = 0, firstRun = 0, firstPosition = 0;
        for (int i = 1; i <= positions.Length; i++)
        {
            var previous = places[positions[i - 1]];
            bool sameChromosome = i < positions.Length && places[positions[i]].Chromosome == previous.Chromosome;
            if (sameChromosome && places[positions[i]].Rank - previous.Rank <= delta)
                continue;

            runs.Add(positions[start..i]);
            start = i;
            if (sameChromosome)
                continue;

            // The chromosome is complete: close the circle.
            var (length, isCircular) = (chromosomes[previous.Chromosome].Codes.Length, chromosomes[previous.Chromosome].IsCircular);
            if (isCircular && runs.Count - firstRun > 1 &&
                places[positions[firstPosition]].Rank + length - previous.Rank <= delta)
            {
                runs[firstRun] = [.. runs[firstRun], .. runs[^1]];
                runs.RemoveAt(runs.Count - 1);
            }

            firstRun = runs.Count;
            firstPosition = i;
        }

        return runs;
    }

    // Sequence codes that are not ortholog groups.
    private const int NonMember = -1;
    private const int ChromosomeBreak = -2;

    /// <summary>One chromosome of a genome as group numbers, in list order.</summary>
    private sealed record ClusterChromosome(int[] Codes, bool IsCircular);

    /// <summary>Encodes each genome as group numbers, chromosome by chromosome (list order within a chromosome).</summary>
    private static (List<ClusterChromosome>[] Genomes, List<string> Labels) EncodeClusterGenomes(
        IReadOnlyList<IReadOnlyList<Gene>> genomes,
        IReadOnlyDictionary<string, string> orthologGroups,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var circular = new HashSet<string>(circularChromosomes ?? [], StringComparer.Ordinal);
        var codes = new Dictionary<string, int>(StringComparer.Ordinal);
        var labels = new List<string>();
        var encoded = new List<ClusterChromosome>[genomes.Count];
        for (int g = 0; g < genomes.Count; g++)
        {
            ArgumentNullException.ThrowIfNull(genomes[g]);
            encoded[g] = new List<ClusterChromosome>();
            foreach (var chromosome in genomes[g].GroupBy(x => x.GenomeId ?? string.Empty, StringComparer.Ordinal))
            {
                var sequence = chromosome.Select(gene =>
                {
                    int code = NonMember;
                    if (orthologGroups.TryGetValue(gene.Id, out string? group) && group is not null &&
                        !codes.TryGetValue(group, out code))
                    {
                        codes[group] = code = labels.Count;
                        labels.Add(group);
                    }

                    return code;
                }).ToArray();
                encoded[g].Add(new ClusterChromosome(sequence, circular.Contains(chromosome.Key)));
            }
        }

        return (encoded, labels);
    }

    /// <summary>
    /// One sequence whose windows are the windows of the genome: chromosomes are separated by a break, and a circular
    /// chromosome of n genes is followed by its first n − 1 genes, so that every cyclic window occurs as a linear one.
    /// </summary>
    private static int[] LinearizeForIntervals(List<ClusterChromosome> chromosomes)
    {
        var sequence = new List<int>();
        foreach (var chromosome in chromosomes)
        {
            if (sequence.Count > 0)
                sequence.Add(ChromosomeBreak);
            sequence.AddRange(chromosome.Codes);
            if (chromosome.IsCircular && chromosome.Codes.Length > 1)
                sequence.AddRange(chromosome.Codes.AsSpan(0, chromosome.Codes.Length - 1));
        }

        return sequence.ToArray();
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
    // Default word (tuple) size for the word-match dot plot. EMBOSS dottup uses a default
    // wordsize of 10 (Rice, Longden & Bleasby 2000; EMBOSS dottup manual). A dot is drawn
    // wherever an exact word of this length is shared by both sequences (Gibbs & McIntyre 1970).
    private const int DefaultDotPlotWordSize = 10;

    // Default sampling step along sequence 1. Step 1 examines every starting position, which is
    // the standard exhaustive word-match dot matrix (Gibbs & McIntyre 1970).
    private const int DefaultDotPlotStepSize = 1;

    /// <summary>
    /// Generates a word-match (k-tuple) dot plot of two sequences as EMBOSS <c>dottup</c> does (Gibbs &amp; McIntyre 1970;
    /// Rice et al. 2000): every position pair (x, y) at which the word of length <paramref name="wordSize"/> starting at
    /// <c>sequence1[x]</c> equals the word starting at <c>sequence2[y]</c>, ignoring case. As in <c>dottup</c>
    /// (<c>embWordGetTable</c>), a word containing the unknown-residue symbol takes no part: <c>N</c> when both sequences
    /// are nucleotide (only IUPAC codes, <c>U</c>, <c>X</c> or gap characters), <c>X</c> otherwise, so runs of unknown
    /// bases (assembly gaps) do not fill the plot. All other symbols, IUPAC ambiguity codes included, match literally.
    /// </summary>
    /// <param name="sequence1">First sequence; positions map to the x coordinate (0-based).</param>
    /// <param name="sequence2">Second sequence; positions map to the y coordinate (0-based).</param>
    /// <param name="wordSize">
    /// Length of the exact-match word (tuple). Longer words show less random noise but are less
    /// sensitive; shorter words are more sensitive but noisier (EMBOSS dottup). Must be positive.
    /// </param>
    /// <param name="stepSize">
    /// Sampling step along <paramref name="sequence1"/>; 1 examines every start position (dottup). Must be positive.
    /// </param>
    /// <returns>
    /// Lazily yielded (x, y) word-start pairs; empty when either sequence is null/empty or shorter than
    /// <paramref name="wordSize"/>. <c>dottup</c> draws each maximal diagonal run of these pairs as one line.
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
        string upper1 = sequence1.ToUpperInvariant();

        // dottup's word table skips words holding the unknown residue (embWordGetTable skipchar).
        char unknown = IsNucleotideDotPlotInput(sequence1) && IsNucleotideDotPlotInput(sequence2) ? 'N' : 'X';

        // Slide an exact word along sequence1 and report each occurrence found in sequence2.
        for (int i = 0; i <= upper1.Length - wordSize; i += stepSize)
        {
            string word = upper1.Substring(i, wordSize);
            if (word.Contains(unknown))
                continue;

            foreach (int j in suffixTree.FindAllOccurrences(word))
            {
                yield return (i, j);
            }
        }
    }

    // EMBOSS dotmatcher ACD defaults: -windowsize 10, -threshold 23.
    private const int DefaultDotPlotWindowSize = 10;
    private const int DefaultDotPlotThreshold = 23;

    /// <summary>
    /// A diagonal stretch of a windowed (threshold) dot plot: residues <c>sequence1[X + k]</c> and
    /// <c>sequence2[Y + k]</c>, <c>0 ≤ k &lt; Length</c> (0-based).
    /// </summary>
    public readonly record struct DotPlotSegment(int X, int Y, int Length);

    /// <summary>
    /// Generates the windowed-score (threshold) dot plot of EMBOSS <c>dotmatcher</c>: a window of
    /// <paramref name="windowSize"/> residue pairs is moved along every diagonal, the substitution scores inside it are
    /// summed, and a window reaching <paramref name="threshold"/> is plotted. Each returned segment covers a maximal run
    /// of consecutive passing windows on one diagonal (first window start to last window end), the line
    /// <c>dotmatcher</c> draws. Two off-by-one errors of EMBOSS 6.6.0 are not reproduced: it starts a run that begins
    /// inside a diagonal one residue before its first passing window, and it never examines the two off-main diagonals
    /// whose length is exactly <paramref name="windowSize"/>.
    /// </summary>
    /// <param name="sequence1">First sequence (x).</param>
    /// <param name="sequence2">Second sequence (y).</param>
    /// <param name="windowSize">Window length (<c>-windowsize</c>, default 10). Must be positive.</param>
    /// <param name="threshold">Minimum window score (<c>-threshold</c>, default 23).</param>
    /// <param name="substitutionScore">
    /// Residue-pair score. Null = the <c>dotmatcher</c> default matrix, <c>EDNAFULL</c> when both sequences are nucleotide
    /// and <c>EBLOSUM62</c> otherwise, case-insensitive, with 0 for a symbol outside the matrix.
    /// </param>
    /// <returns>
    /// Segments in ascending order of diagonal (x − y), then position; empty when either sequence is null/empty or shorter
    /// than <paramref name="windowSize"/>. Time O(n·m), memory O(1) besides the output.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> is not positive.</exception>
    public static IEnumerable<DotPlotSegment> GenerateWindowedDotPlot(
        string sequence1,
        string sequence2,
        int windowSize = DefaultDotPlotWindowSize,
        int threshold = DefaultDotPlotThreshold,
        Func<char, char, int>? substitutionScore = null)
    {
        if (windowSize <= 0)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be positive.");

        return GenerateWindowedDotPlotIterator(sequence1, sequence2, windowSize, threshold, substitutionScore);
    }

    private static IEnumerable<DotPlotSegment> GenerateWindowedDotPlotIterator(
        string sequence1,
        string sequence2,
        int windowSize,
        int threshold,
        Func<char, char, int>? substitutionScore)
    {
        if (string.IsNullOrEmpty(sequence1) || string.IsNullOrEmpty(sequence2))
            yield break;
        int n = sequence1.Length, m = sequence2.Length;
        if (n < windowSize || m < windowSize)
            yield break;

        var score = substitutionScore ??
            (IsNucleotideDotPlotInput(sequence1) && IsNucleotideDotPlotInput(sequence2)
                ? DotMatcherNucleotideScore
                : (Func<char, char, int>)DotMatcherProteinScore);

        for (int diagonal = windowSize - m; diagonal <= n - windowSize; diagonal++)
        {
            int x0 = Math.Max(0, diagonal);
            int y0 = x0 - diagonal;
            int length = Math.Min(n - x0, m - y0);

            long total = 0;
            for (int k = 0; k < windowSize; k++)
                total += score(sequence1[x0 + k], sequence2[y0 + k]);

            int first = -1;
            for (int p = 0; p <= length - windowSize; p++)
            {
                // Slide the window: add the pair entering it, drop the pair leaving it.
                if (p > 0)
                {
                    total += score(sequence1[x0 + p + windowSize - 1], sequence2[y0 + p + windowSize - 1])
                        - score(sequence1[x0 + p - 1], sequence2[y0 + p - 1]);
                }

                if (total >= threshold)
                {
                    if (first < 0)
                        first = p;
                }
                else if (first >= 0)
                {
                    yield return new DotPlotSegment(x0 + first, y0 + first, p - 1 - first + windowSize);
                    first = -1;
                }
            }

            if (first >= 0)
                yield return new DotPlotSegment(x0 + first, y0 + first, length - first);
        }
    }

    // Autodetection of EMBOSS ajSeqIsNuc: IUPAC nucleotide codes, U, X and gap characters only.
    private static bool IsNucleotideDotPlotInput(string sequence)
    {
        foreach (char c in sequence)
        {
            char u = char.ToUpperInvariant(c);
            if (!IupacHelper.IsNucleotideCode(u) && u is not ('U' or 'X' or '-' or '.'))
                return false;
        }

        return true;
    }

    // dotmatcher converts residues to matrix codes; a symbol outside the matrix gets code 0, which scores 0.
    private static int DotMatcherNucleotideScore(char a, char b)
    {
        a = char.ToUpperInvariant(a);
        b = char.ToUpperInvariant(b);
        return OverlapAlignment.EdnaFullAlphabet.Contains(a) && OverlapAlignment.EdnaFullAlphabet.Contains(b)
            ? OverlapAlignment.EdnaFullMatrixScore(a, b)
            : 0;
    }

    private static int DotMatcherProteinScore(char a, char b) =>
        ProteinAligner.Labels.Contains(char.ToUpperInvariant(a)) && ProteinAligner.Labels.Contains(char.ToUpperInvariant(b))
            ? ProteinAligner.Score(a, b)
            : 0;
}
