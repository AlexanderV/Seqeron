using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

// Bracken (Lu, Breitwieser, Thielen & Salzberg 2017, PeerJ Comput. Sci. 3:e104): Bayesian re-estimation of the
// reads Kraken assigns above a target rank. Ported from jenniferlu717/Bracken src/kmer2read_distr.cpp +
// generate_kmer_distribution.py (database k-mer distribution) and src/est_abundance.py (re-estimation).
public static partial class MetagenomicsAnalyzer
{
    /// <summary>
    /// One record of a Bracken <c>database&lt;L&gt;mers.kmer_distrib</c> file: of the <paramref name="TotalKmers"/>
    /// read-length windows of a genome, <paramref name="MappedKmers"/> are classified by Kraken to
    /// <paramref name="MappedTaxonId"/> (0 = unclassified).
    /// </summary>
    public readonly record struct BrackenKmerDistributionEntry(
        int MappedTaxonId, int GenomeTaxonId, long MappedKmers, long TotalKmers);

    /// <summary>One row of the Bracken abundance table (the columns of <c>est_abundance.py</c>'s output).</summary>
    /// <param name="TaxonId">Taxon at the estimation level.</param>
    /// <param name="Name">Taxon name.</param>
    /// <param name="Level">Estimation level code.</param>
    /// <param name="KrakenAssignedReads">Reads Kraken assigned to the taxon's clade.</param>
    /// <param name="AddedReads">Reads redistributed from higher levels.</param>
    /// <param name="NewEstimatedReads">Estimated reads (truncated to an integer, as Bracken prints it).</param>
    /// <param name="FractionTotalReads">Estimated reads / all estimated reads at the level.</param>
    public readonly record struct BrackenAbundance(
        int TaxonId, string Name, string Level,
        long KrakenAssignedReads, long AddedReads, long NewEstimatedReads, double FractionTotalReads);

    /// <summary>One line of the re-estimated Kraken-style report Bracken writes (<c>_bracken_*.kreport</c>).</summary>
    /// <param name="Percent">Clade reads as a percentage of all estimated reads.</param>
    /// <param name="CladeReads">Estimated reads in the clade.</param>
    /// <param name="DirectReads">Equal to <paramref name="CladeReads"/> for a line with no listed children, otherwise 0.</param>
    /// <param name="Level">Report rank code (R, D, K, P, C, O, F, G, S, or parent code + depth).</param>
    /// <param name="TaxonId">Taxon id.</param>
    /// <param name="Depth">Depth in the taxonomy (report indentation).</param>
    /// <param name="Name">Taxon name.</param>
    public readonly record struct BrackenReportLine(
        double Percent, long CladeReads, long DirectReads, string Level, int TaxonId, int Depth, string Name);

    /// <summary>Result of <see cref="EstimateBrackenAbundance"/>.</summary>
    /// <param name="Level">Level the reads were re-estimated at.</param>
    /// <param name="Abundances">Taxa at that level with at least the threshold number of clade reads.</param>
    /// <param name="Report">The re-estimated report: those taxa and their ancestors.</param>
    /// <param name="ReadsBelowThreshold">Clade reads of level taxa discarded by the threshold.</param>
    /// <param name="DistributedReads">Reads above the level that had a distribution (and were processed).</param>
    /// <param name="UndistributedReads">Reads above the level without one.</param>
    public sealed record BrackenResult(
        string Level,
        IReadOnlyList<BrackenAbundance> Abundances,
        IReadOnlyList<BrackenReportLine> Report,
        long ReadsBelowThreshold,
        long DistributedReads,
        long UndistributedReads);

    /// <summary>
    /// Builds the Bracken k-mer distribution of a database (<c>bracken-build</c>: <c>kmer2read_distr</c> +
    /// <c>generate_kmer_distribution.py</c>): every window of <paramref name="readLength"/> bases of every
    /// reference is classified as Kraken would classify that read, and the classifications are tallied per genome
    /// taxon. K-mers with ambiguous symbols or absent from the database count as unclassified positions.
    /// </summary>
    /// <param name="referenceSequences">The database's library (taxon id + sequence); records sharing a taxon are summed.</param>
    /// <param name="kmerDatabase">Canonical-k-mer → taxon-id database built from them (<see cref="BuildKmerDatabase"/>).</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="k">K-mer length of the database (default 31).</param>
    /// <param name="readLength">Read length of the samples to be re-estimated (default 100); at least <paramref name="k"/>.</param>
    /// <returns>Entries ordered by mapped taxon, then genome taxon.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">k is not positive or the read length is shorter than k.</exception>
    /// <exception cref="KeyNotFoundException">A reference's taxon id is not in the taxonomy.</exception>
    public static IReadOnlyList<BrackenKmerDistributionEntry> BuildBrackenKmerDistribution(
        IEnumerable<(int TaxonId, string Sequence)> referenceSequences,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k = 31,
        int readLength = 100)
    {
        ArgumentNullException.ThrowIfNull(referenceSequences);
        ArgumentNullException.ThrowIfNull(kmerDatabase);
        ArgumentNullException.ThrowIfNull(taxonomy);
        if (k <= 0) throw new ArgumentOutOfRangeException(nameof(k), k, "k must be positive.");
        if (readLength < k)
            throw new ArgumentOutOfRangeException(nameof(readLength), readLength, "The read length must be at least k.");

        int window = readLength - k + 1;
        var mapped = new Dictionary<(int Mapped, int Genome), long>();
        var totals = new Dictionary<int, long>();

        foreach (var (genome, sequence) in referenceSequences)
        {
            if (!taxonomy.Contains(genome))
                throw new KeyNotFoundException($"Reference taxon id {genome} is not in the taxonomy tree.");
            if (sequence is null || sequence.Length < readLength)
                continue;

            var kmerTaxa = KmerTaxa(sequence, k, kmerDatabase, taxonomy);
            var counts = new Dictionary<int, int>();
            int call = 0;
            bool stale = true;
            for (int i = 0; i < kmerTaxa.Length; i++)
            {
                int entering = kmerTaxa[i];
                int leaving = i >= window ? kmerTaxa[i - window] : 0;
                if (entering != leaving)
                {
                    if (entering != 0)
                        counts[entering] = counts.GetValueOrDefault(entering) + 1;
                    if (leaving != 0 && --counts[leaving] == 0)
                        counts.Remove(leaving);
                    stale = true;
                }

                if (i < window - 1)
                    continue;
                if (stale)
                {
                    call = counts.Count == 0 ? 0 : ResolveRtlPaths(counts, taxonomy).Taxon;
                    stale = false;
                }
                mapped[(call, genome)] = mapped.GetValueOrDefault((call, genome)) + 1;
                totals[genome] = totals.GetValueOrDefault(genome) + 1;
            }
        }

        return mapped
            .OrderBy(e => e.Key.Mapped).ThenBy(e => e.Key.Genome)
            .Select(e => new BrackenKmerDistributionEntry(e.Key.Mapped, e.Key.Genome, e.Value, totals[e.Key.Genome]))
            .ToList();
    }

    // Database taxon of every k-mer position (0: ambiguous or not in the database), the Kraken per-k-mer LCA list.
    private static int[] KmerTaxa(
        string sequence, int k, IReadOnlyDictionary<string, int> kmerDatabase, TaxonomyTree taxonomy)
    {
        var taxa = new int[sequence.Length - k + 1];
        for (int i = 0; i < taxa.Length; i++)
        {
            foreach (string canonical in KmerAnalyzer.CountKmers(sequence.Substring(i, k), k, CanonicalKmers).Keys)
                if (kmerDatabase.TryGetValue(canonical, out int taxon) && taxonomy.Contains(taxon))
                    taxa[i] = taxon;
        }
        return taxa;
    }

    /// <summary>
    /// Reads a Bracken <c>kmer_distrib</c> file (header line, then
    /// <c>mapped_taxid&lt;TAB&gt;genome_taxid:kmers_mapped:total_genome_kmers …</c>).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line does not have that form, or a number does not fit its type.</exception>
    public static IReadOnlyList<BrackenKmerDistributionEntry> ParseBrackenKmerDistribution(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);

        var entries = new List<BrackenKmerDistributionEntry>();
        reader.ReadLine(); // header
        while (reader.ReadLine() is { } line)
        {
            if (string.IsNullOrWhiteSpace(line)) continue;
            var columns = line.Trim().Split('\t');
            if (columns.Length != 2)
                throw new FormatException($"Invalid k-mer distribution line: '{line}'.");
            int mapped = Number<int>(columns[0], line);
            foreach (var genome in columns[1].Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                var parts = genome.Split(':');
                if (parts.Length != 3)
                    throw new FormatException($"Invalid k-mer distribution record: '{genome}'.");
                entries.Add(new BrackenKmerDistributionEntry(
                    mapped,
                    Number<int>(parts[0], line),
                    Number<long>(parts[1], line),
                    Number<long>(parts[2], line)));
            }
        }
        return entries;

        // Parse<T> raises OverflowException for a value out of range: it is a line without that form as well.
        static T Number<T>(string text, string line) where T : System.Numerics.IBinaryInteger<T>
            => T.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out var value)
                ? value
                : throw new FormatException($"Invalid number '{text}' in k-mer distribution line: '{line}'.");
    }

    private sealed class BrackenNode
    {
        public required int TaxonId { get; init; }
        public required string Name { get; init; }
        public required string Level { get; init; }
        public required int Depth { get; init; }
        public required long CladeReads { get; init; }
        public required long DirectReads { get; init; }
        public BrackenNode? Parent { get; init; }
        public List<BrackenNode> Children { get; } = new();
    }

    private const string BrackenMainLevels = "RKDPCOFGS";

    /// <summary>
    /// Bracken abundance re-estimation (<c>est_abundance.py</c>). The reads form a Kraken report over
    /// <paramref name="taxonomy"/>; taxa at <paramref name="level"/> with at least <paramref name="threshold"/>
    /// clade reads are kept, and each read Kraken left at a higher node <i>t</i> is divided among the genomes
    /// <i>G</i> below the level by Bayes' rule, P(G | t) ∝ P(t | G)·P(G), where P(t | G) is the fraction of G's
    /// read windows classified at t (k-mer distribution) and P(G) is proportional to G's direct reads divided by
    /// the fraction of G's windows classified at G itself; the shares are summed up to the level.
    /// </summary>
    /// <remarks>
    /// Sibling taxa are processed in report order (clade reads descending, then taxon id). As in Bracken, a node
    /// deeper than the estimation level whose lineage has no node of that level is assigned to the preceding
    /// level taxon in report order.
    /// </remarks>
    /// <param name="directReads">Reads Kraken assigned directly to each taxon (unclassified reads excluded).</param>
    /// <param name="taxonomy">Taxonomy containing those taxa.</param>
    /// <param name="kmerDistribution">The database's distribution (<see cref="BuildBrackenKmerDistribution"/> /
    /// <see cref="ParseBrackenKmerDistribution"/>).</param>
    /// <param name="level">Level code <c>D, K, P, C, O, F, G, S</c>, optionally with a sub-level number such as
    /// <c>S1</c> (default <c>S</c>); null picks the deepest taxon's code with at least the threshold reads
    /// (<c>--estimate</c>).</param>
    /// <param name="threshold">Minimum clade reads for a taxon at the level (default 10).</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">The level code is invalid, or no reads remain at the level.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A read count is negative.</exception>
    /// <exception cref="KeyNotFoundException">A taxon with reads is not in the taxonomy.</exception>
    public static BrackenResult EstimateBrackenAbundance(
        IReadOnlyDictionary<int, long> directReads,
        TaxonomyTree taxonomy,
        IEnumerable<BrackenKmerDistributionEntry> kmerDistribution,
        string? level = "S",
        long threshold = 10)
    {
        ArgumentNullException.ThrowIfNull(directReads);
        ArgumentNullException.ThrowIfNull(taxonomy);
        ArgumentNullException.ThrowIfNull(kmerDistribution);

        var report = BrackenReportTree(directReads, taxonomy);
        level ??= report.Where(n => n.CladeReads >= threshold).MaxBy(n => n.Depth)?.Level
            ?? throw new ArgumentException("No reads found at any level.", nameof(directReads));
        if (level.Length == 0 || !BrackenMainLevels.Contains(level[0]) || !level.AsSpan(1).ToArray().All(char.IsAsciiDigit))
            throw new ArgumentException($"Invalid Bracken level '{level}'.", nameof(level));

        int branch = level.Length > 1 ? int.Parse(level.AsSpan(1), CultureInfo.InvariantCulture) : 0;
        int levelIndex = BrackenMainLevels.IndexOf(level[0]);

        // Level taxa (kept / discarded) and the mapping of every node at or below the level to its level taxon.
        var levelTaxa = new List<BrackenNode>();
        var added = new Dictionary<int, double>();
        var toLevel = new List<(int Genome, int LevelTaxon, long DirectReads)>();
        var genomes = new Dictionary<int, (long DirectReads, double Share)>();
        long belowThreshold = 0;
        int last = -1;
        void Map(BrackenNode node, int levelTaxon)
        {
            toLevel.Add((node.TaxonId, levelTaxon, node.DirectReads));
            genomes[node.TaxonId] = (node.DirectReads, 0);
        }

        foreach (var node in report.Skip(1)) // the root is never a level taxon
        {
            if (node.Level == level)
            {
                if (node.CladeReads < threshold)
                {
                    belowThreshold += node.CladeReads;
                    last = -1;
                }
                else
                {
                    levelTaxa.Add(node);
                    added[node.TaxonId] = 0;
                    last = node.TaxonId;
                    Map(node, node.TaxonId);
                }
            }
            else if (last != -1 &&
                     ((branch > 0 && SubLevel(node.Level) > branch) || BrackenMainLevels.IndexOf(node.Level[0]) >= levelIndex))
            {
                Map(node, last);
            }
        }

        // P(t | G) per classification node t, for the genomes of this sample (first record per genome wins).
        var distribution = new Dictionary<int, Dictionary<int, double>>();
        var genomeOrder = new Dictionary<int, List<int>>();
        foreach (var entry in kmerDistribution)
        {
            if (!genomes.ContainsKey(entry.GenomeTaxonId)) continue;
            if (!distribution.TryGetValue(entry.MappedTaxonId, out var fractions))
            {
                distribution[entry.MappedTaxonId] = fractions = new Dictionary<int, double>();
                genomeOrder[entry.MappedTaxonId] = new List<int>();
            }
            if (fractions.TryAdd(entry.GenomeTaxonId, (double)entry.MappedKmers / entry.TotalKmers))
                genomeOrder[entry.MappedTaxonId].Add(entry.GenomeTaxonId);
        }

        // Breadth-first over the nodes above the level, distributing each one's direct reads.
        long distributed = 0, undistributed = 0;
        var queue = new Queue<BrackenNode>();
        queue.Enqueue(report[0]);
        while (queue.Count > 0)
        {
            var node = queue.Dequeue();
            if (node.Level == level) continue;
            foreach (var child in node.Children)
                queue.Enqueue(child);
            if (node.DirectReads == 0) continue;

            if (!distribution.TryGetValue(node.TaxonId, out var fractions))
            {
                undistributed += node.DirectReads;
                continue;
            }
            distributed += node.DirectReads;

            var priors = new List<(int Genome, double Fraction, double Reads)>();
            double allGenomeReads = 0;
            foreach (int genome in genomeOrder[node.TaxonId])
            {
                double unique = distribution.TryGetValue(genome, out var own) && own.TryGetValue(genome, out double f) ? f : 1.0;
                double estimated = genomes[genome].DirectReads / unique;
                allGenomeReads += estimated;
                priors.Add((genome, fractions[genome], estimated));
            }
            if (allGenomeReads == 0) continue;

            var posteriors = priors.Select(p => (p.Genome, Value: p.Fraction * (p.Reads / allGenomeReads))).ToList();
            double total = 0;
            foreach (var (_, value) in posteriors)
                total += value;
            foreach (var (genome, value) in posteriors)
            {
                var current = genomes[genome];
                genomes[genome] = (current.DirectReads, current.Share + value / total * node.DirectReads);
            }
        }

        foreach (var (genome, levelTaxon, _) in toLevel)
            added[levelTaxon] += genomes[genome].Share;

        double sum = 0;
        foreach (var node in levelTaxa)
            sum += node.CladeReads + added[node.TaxonId];
        if (sum == 0)
            throw new ArgumentException($"No reads found at level '{level}'.", nameof(directReads));

        var abundances = levelTaxa.Select(node =>
        {
            long estimated = (long)(node.CladeReads + added[node.TaxonId]);
            return new BrackenAbundance(node.TaxonId, node.Name, level, node.CladeReads,
                estimated - node.CladeReads, estimated, (double)estimated / (long)sum);
        }).ToList();

        var lines = BrackenEstimatedReport(report[0], level, levelTaxa, added, sum);

        return new BrackenResult(level, abundances, lines, belowThreshold, distributed, undistributed);
    }

    // The re-estimated report of est_abundance.py: the level taxa and their ancestors, depth first. Siblings are
    // ordered by reads descending (ties: reverse report order), where a level taxon still sorts by its Kraken clade
    // reads. A node's direct column is its clade estimate when no child is traversed, otherwise 0; a child is not
    // traversed when the first letter of its code equals the level and its code does not (as written there, a
    // two-character level such as S1 therefore excludes nothing).
    private static List<BrackenReportLine> BrackenEstimatedReport(
        BrackenNode root, string level, List<BrackenNode> levelTaxa, Dictionary<int, double> added, double sum)
    {
        var newReads = new Dictionary<BrackenNode, double>();
        var sortReads = new Dictionary<BrackenNode, double>();
        foreach (var node in levelTaxa)
        {
            double estimate = added[node.TaxonId] + node.CladeReads;
            newReads[node] = estimate;
            for (var current = node.Parent; current is not null; current = current.Parent)
            {
                newReads[current] = newReads.GetValueOrDefault(current) + estimate;
                sortReads[current] = sortReads.GetValueOrDefault(current) + estimate;
            }
        }

        var lines = new List<BrackenReportLine>();
        var stack = new Stack<BrackenNode>();
        stack.Push(root);
        while (stack.Count > 0)
        {
            var node = stack.Pop();
            var children = node.Children
                .Where(c => c.Level == level || level != c.Level[..1])
                .OrderBy(c => sortReads.TryGetValue(c, out double reads) ? reads : c.CladeReads)
                .ToList();
            foreach (var child in children)
                stack.Push(child);
            if (newReads.TryGetValue(node, out double estimate))
                lines.Add(new BrackenReportLine(
                    estimate / sum * 100,
                    (long)estimate,
                    children.Count == 0 ? (long)estimate : 0,
                    node.Level, node.TaxonId, node.Depth, node.Name));
        }
        return lines;
    }

    // Sub-level number as est_abundance.py tracks it: 0 for a main level.
    private static int SubLevel(string level) => level.Length > 1 ? int.Parse(level.AsSpan(1), CultureInfo.InvariantCulture) : 0;

    private static string NextSubLevel(string parentLevel) =>
        parentLevel.Length == 1
            ? parentLevel + "1"
            : parentLevel[..^1] + (parentLevel[^1] - '0' + 1).ToString(CultureInfo.InvariantCulture);

    // The Kraken report of the reads: taxa with clade reads in depth-first order (children by clade reads
    // descending, then id), with report rank codes; an unranked node takes its parent's code plus a depth number.
    private static List<BrackenNode> BrackenReportTree(
        IReadOnlyDictionary<int, long> directReads, TaxonomyTree taxonomy)
    {
        var direct = new Dictionary<int, long>();
        var clade = new Dictionary<int, long> { [taxonomy.Root] = 0 };
        var children = new Dictionary<int, List<int>>();
        foreach (var (taxon, reads) in directReads)
        {
            if (reads < 0)
                throw new ArgumentOutOfRangeException(nameof(directReads), reads, "Read counts must be non-negative.");
            var path = taxonomy.GetPathToRoot(taxon);
            if (reads == 0) continue;
            direct[taxon] = reads;
            for (int i = 0; i < path.Count; i++)
            {
                if (!clade.ContainsKey(path[i]))
                {
                    if (!children.TryGetValue(path[i + 1], out var siblings))
                        children[path[i + 1]] = siblings = new List<int>();
                    siblings.Add(path[i]);
                }
                clade[path[i]] = clade.GetValueOrDefault(path[i]) + reads;
            }
        }

        var report = new List<BrackenNode>();
        var stack = new Stack<(int Taxon, BrackenNode? Parent)>();
        stack.Push((taxonomy.Root, null));
        while (stack.Count > 0)
        {
            var (taxon, parent) = stack.Pop();
            var taxonNode = taxonomy.GetNode(taxon);
            string? ranked = (taxonNode.Rank ?? "").ToLowerInvariant() switch
            {
                "superkingdom" or "domain" => "D",
                "kingdom" => "K",
                "phylum" => "P",
                "class" => "C",
                "order" => "O",
                "family" => "F",
                "genus" => "G",
                "species" => "S",
                _ => null,
            };
            string code = parent is null ? "R" : ranked ?? NextSubLevel(parent.Level);
            var node = new BrackenNode
            {
                TaxonId = taxon,
                Name = taxonNode.Name,
                Level = code,
                Depth = parent is null ? 0 : parent.Depth + 1,
                CladeReads = clade[taxon],
                DirectReads = direct.GetValueOrDefault(taxon),
                Parent = parent,
            };
            parent?.Children.Add(node);
            report.Add(node);

            if (children.TryGetValue(taxon, out var kids))
                foreach (int kid in kids.OrderByDescending(c => clade[c]).ThenBy(c => c).Reverse())
                    stack.Push((kid, node));
        }
        return report;
    }
}
