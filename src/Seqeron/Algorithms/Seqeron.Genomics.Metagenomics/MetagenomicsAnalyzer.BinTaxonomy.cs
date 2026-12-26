namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Taxonomy of bins by the voting algorithm of BAT, the Bin Annotation Tool (von Meijenfeldt et al. 2019,
/// Genome Biology 20:217; MGXlab/CAT_pack <c>tax.py</c> <c>find_weighted_LCA</c>).
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>BAT's default minimum support fraction <c>f</c> (von Meijenfeldt et al. 2019).</summary>
    public const double DefaultBinTaxonomySupport = 0.3;

    /// <summary>One taxon supported by the votes of a bin.</summary>
    /// <param name="TaxonId">Taxon id.</param>
    /// <param name="TaxonName">Taxon name.</param>
    /// <param name="Rank">Taxon rank label.</param>
    /// <param name="Lineage">Names from below the root down to the taxon, <c>;</c>-separated (the root's name for the root).</param>
    /// <param name="Support">Weight of the votes inside the taxon's clade divided by the total weight.</param>
    public readonly record struct BinTaxonAssignment(
        int TaxonId,
        string TaxonName,
        string Rank,
        string Lineage,
        double Support);

    /// <summary>
    /// BAT's weighted-LCA vote. Each vote (a taxon and a weight) supports its taxon and all its ancestors. A taxon
    /// qualifies when its support exceeds ⌊f · total weight⌋; the qualifying taxa that are not ancestors of
    /// another qualifying taxon are reported, deepest first (ties: the taxon voted for earliest). With
    /// <paramref name="minSupport"/> ≥ 0.5 at most one taxon is reported; below that, conflicting lineages can
    /// each qualify, as in BAT.
    /// </summary>
    /// <param name="votes">Taxon id and weight of each voter; votes of weight ≤ 0 are ignored.</param>
    /// <param name="taxonomy">Taxonomy tree containing every voted taxon.</param>
    /// <param name="minSupport">BAT's <c>f</c>, in [0, 1) (default 0.3).</param>
    /// <returns>The supported taxa; empty when there is no vote.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minSupport"/> is outside [0, 1).</exception>
    /// <exception cref="KeyNotFoundException">A voted taxon is not in <paramref name="taxonomy"/>.</exception>
    public static IReadOnlyList<BinTaxonAssignment> VoteBinTaxonomy(
        IEnumerable<(int TaxonId, long Weight)> votes,
        TaxonomyTree taxonomy,
        double minSupport = DefaultBinTaxonomySupport)
    {
        ArgumentNullException.ThrowIfNull(votes);
        ArgumentNullException.ThrowIfNull(taxonomy);
        ThrowIfInvalidSupport(minSupport);

        // Clade support of every voted lineage, with the position of its first voter for the tie order.
        var support = new Dictionary<int, (long Weight, int FirstVoter)>();
        long total = 0;
        int voter = 0;
        foreach (var (taxonId, weight) in votes)
        {
            if (weight <= 0)
                continue;
            total += weight;
            foreach (int node in taxonomy.GetPathToRoot(taxonId))
                support[node] = support.TryGetValue(node, out var s) ? (s.Weight + weight, s.FirstVoter) : (weight, voter);
            voter++;
        }

        // CAT_pack: int(total) * numerator // denominator; decimal keeps f = 0.3 exact.
        decimal cutoff = decimal.Floor(total * (decimal)minSupport);
        var candidates = support
            .Where(p => p.Value.Weight > cutoff)
            .Select(p => (Taxon: p.Key, p.Value.Weight, p.Value.FirstVoter, Depth: taxonomy.GetDepth(p.Key)))
            .OrderByDescending(c => c.Depth)
            .ThenBy(c => c.FirstVoter);

        var covered = new HashSet<int>();
        var result = new List<BinTaxonAssignment>();
        foreach (var candidate in candidates)
        {
            if (covered.Contains(candidate.Taxon))
                continue;

            var path = taxonomy.GetPathToRoot(candidate.Taxon);
            covered.UnionWith(path);

            var node = taxonomy.GetNode(candidate.Taxon);
            string lineage = path.Count == 1
                ? node.Name
                : string.Join(';', path.Take(path.Count - 1).Reverse().Select(id => taxonomy.GetNode(id).Name));
            result.Add(new BinTaxonAssignment(
                node.Id, node.Name, node.Rank, lineage, (double)candidate.Weight / total));
        }

        return result;
    }

    /// <summary>
    /// Fills <see cref="GenomeBin.PredictedTaxonomy"/> of bins (from either binner): every member contig is
    /// classified with the Kraken algorithm (<see cref="ClassifyReads"/>) and the bin takes the BAT vote over its
    /// contigs (<see cref="VoteBinTaxonomy"/>).
    /// </summary>
    /// <remarks>
    /// BAT's voters are the predicted ORFs of a bin, weighted by the bit score of their DIAMOND hits. Without gene
    /// prediction and a protein database the voters here are the contigs, weighted by the number of their k-mers on
    /// the winning root-to-leaf path (<see cref="TaxonomicClassification.RtlScore"/>): the amount of matched
    /// sequence behind the label. Contigs without a database hit do not vote, as ORFs without a taxonomy do not.
    /// </remarks>
    /// <param name="bins">Bins to annotate.</param>
    /// <param name="contigs">Sequences of (at least) every contig named by the bins, ids unique.</param>
    /// <param name="kmerDatabase">Canonical-k-mer → taxon-id database (<see cref="BuildKmerDatabase"/>).</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="k">K-mer length of the database (default 31).</param>
    /// <param name="minSupport">BAT's <c>f</c>, in [0, 1) (default 0.3).</param>
    /// <returns>The bins, in order, with <c>PredictedTaxonomy</c> set to the lineage of the supported taxon
    /// (several conflicting lineages joined by <c> | </c>; empty when no contig of the bin has a hit).</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">Duplicate contig id, or a bin names a contig that was not supplied.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> or <paramref name="minSupport"/> is out of range.</exception>
    public static IReadOnlyList<GenomeBin> AssignBinTaxonomy(
        IEnumerable<GenomeBin> bins,
        IEnumerable<(string ContigId, string Sequence)> contigs,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k = 31,
        double minSupport = DefaultBinTaxonomySupport)
    {
        ArgumentNullException.ThrowIfNull(bins);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(kmerDatabase);
        ArgumentNullException.ThrowIfNull(taxonomy);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(k);
        ThrowIfInvalidSupport(minSupport);

        return VoteBins(bins, contigs, members => ClassifyReads(members, kmerDatabase, taxonomy, k), taxonomy, minSupport);
    }

    /// <summary>
    /// <see cref="AssignBinTaxonomy(IEnumerable{GenomeBin}, IEnumerable{ValueTuple{string, string}}, IReadOnlyDictionary{string, int}, TaxonomyTree, int, double)"/>
    /// with the contigs classified against a Kraken 2 minimizer database.
    /// </summary>
    /// <param name="bins">Bins to annotate.</param>
    /// <param name="contigs">Sequences of (at least) every contig named by the bins, ids unique.</param>
    /// <param name="database">Minimizer database (<see cref="BuildKmerDatabase(IEnumerable{ValueTuple{int, string}}, TaxonomyTree, KrakenMinimizerOptions)"/>).</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="minSupport">BAT's <c>f</c>, in [0, 1) (default 0.3).</param>
    /// <param name="minimumHitGroups">kraken2 <c>--minimum-hit-groups</c> (default 2).</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">Duplicate contig id, or a bin names a contig that was not supplied.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minSupport"/> or <paramref name="minimumHitGroups"/> is out of range.</exception>
    public static IReadOnlyList<GenomeBin> AssignBinTaxonomy(
        IEnumerable<GenomeBin> bins,
        IEnumerable<(string ContigId, string Sequence)> contigs,
        KrakenMinimizerDatabase database,
        TaxonomyTree taxonomy,
        double minSupport = DefaultBinTaxonomySupport,
        int minimumHitGroups = 2)
    {
        ArgumentNullException.ThrowIfNull(bins);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(database);
        ArgumentNullException.ThrowIfNull(taxonomy);
        ThrowIfInvalidSupport(minSupport);
        ArgumentOutOfRangeException.ThrowIfNegative(minimumHitGroups);

        return VoteBins(bins, contigs,
            members => ClassifyReads(members, database, taxonomy, confidenceThreshold: 0, minimumHitGroups),
            taxonomy, minSupport);
    }

    private static List<GenomeBin> VoteBins(
        IEnumerable<GenomeBin> bins,
        IEnumerable<(string ContigId, string Sequence)> contigs,
        Func<List<(string Id, string Sequence)>, IEnumerable<TaxonomicClassification>> classify,
        TaxonomyTree taxonomy,
        double minSupport)
    {
        var sequences = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (contigId, sequence) in contigs)
        {
            if (!sequences.TryAdd(contigId, sequence))
                throw new ArgumentException($"Duplicate contig id '{contigId}'.", nameof(contigs));
        }

        var result = new List<GenomeBin>();
        foreach (var bin in bins)
        {
            var members = new List<(string Id, string Sequence)>(bin.ContigIds.Count);
            foreach (string id in bin.ContigIds)
            {
                if (!sequences.TryGetValue(id, out var sequence))
                    throw new ArgumentException($"Contig '{id}' of bin '{bin.BinId}' was not supplied.", nameof(contigs));
                members.Add((id, sequence));
            }

            var votes = classify(members).Select(c => (c.TaxonId, (long)c.RtlScore));
            string predicted = string.Join(" | ", VoteBinTaxonomy(votes, taxonomy, minSupport).Select(a => a.Lineage));
            result.Add(bin with { PredictedTaxonomy = predicted });
        }

        return result;
    }

    private static void ThrowIfInvalidSupport(double minSupport)
    {
        if (!(minSupport >= 0 && minSupport < 1))
            throw new ArgumentOutOfRangeException(nameof(minSupport), minSupport, "Must be in [0, 1).");
    }
}
