using System.Text;
using Seqeron.Genomics.Phylogenetics;

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Provides algorithms for metagenomic analysis and taxonomic classification.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    #region Records and Types

    /// <summary>
    /// Represents the taxonomic classification of a single read by the Kraken-style
    /// k-mer / lowest-common-ancestor classifier.
    /// </summary>
    /// <param name="ReadId">Input read identifier.</param>
    /// <param name="TaxonId">
    /// Assigned taxon id — the leaf of the maximum-scoring root-to-leaf (RTL) path in the read's
    /// classification tree (Wood &amp; Salzberg 2014). Reads with no k-mer hits are assigned the
    /// root / unclassified taxon (<see cref="TaxonomyTree.RootId"/>).
    /// </param>
    /// <param name="TaxonName">Name of the assigned taxon, from the taxonomy tree.</param>
    /// <param name="Rank">Rank label of the assigned taxon, from the taxonomy tree.</param>
    /// <param name="RtlScore">
    /// Score of the winning RTL path: the sum of node weights (k-mer hit counts) along the path
    /// from the root to the assigned leaf.
    /// </param>
    /// <param name="Confidence">
    /// Kraken C/Q confidence: C = number of k-mers mapped to a taxon in the clade rooted at the
    /// assigned label, Q = number of non-ambiguous k-mers queried. 0 when there are no hits.
    /// </param>
    /// <param name="MatchedKmers">C — k-mers supporting the assigned clade.</param>
    /// <param name="TotalKmers">Q — non-ambiguous k-mers queried against the database.</param>
    /// <param name="Kingdom">Kingdom on the assigned taxon's lineage, or empty.</param>
    /// <param name="Phylum">Phylum on the assigned taxon's lineage, or empty.</param>
    /// <param name="Class">Class on the assigned taxon's lineage, or empty.</param>
    /// <param name="Order">Order on the assigned taxon's lineage, or empty.</param>
    /// <param name="Family">Family on the assigned taxon's lineage, or empty.</param>
    /// <param name="Genus">Genus on the assigned taxon's lineage, or empty.</param>
    /// <param name="Species">Species on the assigned taxon's lineage, or empty.</param>
    public readonly record struct TaxonomicClassification(
        string ReadId,
        int TaxonId,
        string TaxonName,
        string Rank,
        int RtlScore,
        double Confidence,
        int MatchedKmers,
        int TotalKmers,
        string Kingdom,
        string Phylum,
        string Class,
        string Order,
        string Family,
        string Genus,
        string Species);

    /// <summary>
    /// Represents a taxonomic profile of a metagenomic sample
    /// (see <see cref="GenerateTaxonomicProfile"/>).
    /// </summary>
    /// <param name="KingdomAbundance">Reads per kingdom / <paramref name="ClassifiedReads"/>.</param>
    /// <param name="PhylumAbundance">Reads per phylum / <paramref name="ClassifiedReads"/> (sums to &lt; 1 when some classified reads lack a phylum).</param>
    /// <param name="GenusAbundance">Reads per genus / <paramref name="ClassifiedReads"/> (sums to &lt; 1 when some classified reads lack a genus).</param>
    /// <param name="SpeciesAbundance">Reads per species / <paramref name="ClassifiedReads"/> (sums to &lt; 1 when some classified reads lack a species).</param>
    /// <param name="ShannonDiversity">Shannon index H = −Σ pᵢ ln pᵢ (nats) over the species-resolved reads (Shannon 1948).</param>
    /// <param name="SimpsonDiversity">Simpson's concentration index λ = Σ pᵢ² over the species-resolved reads (Simpson 1949;
    /// = scikit-bio <c>dominance</c>) — <em>not</em> Gini–Simpson 1 − λ.</param>
    /// <param name="TotalReads">Number of input classification records.</param>
    /// <param name="ClassifiedReads">Records whose <c>Kingdom</c> is neither empty nor <c>"Unclassified"</c>.</param>
    public readonly record struct TaxonomicProfile(
        IReadOnlyDictionary<string, double> KingdomAbundance,
        IReadOnlyDictionary<string, double> PhylumAbundance,
        IReadOnlyDictionary<string, double> GenusAbundance,
        IReadOnlyDictionary<string, double> SpeciesAbundance,
        double ShannonDiversity,
        double SimpsonDiversity,
        int TotalReads,
        int ClassifiedReads)
    {
        /// <summary>Reads per class name / <see cref="ClassifiedReads"/>.</summary>
        public IReadOnlyDictionary<string, double> ClassAbundance { get; init; } = new Dictionary<string, double>();

        /// <summary>Reads per order name / <see cref="ClassifiedReads"/>.</summary>
        public IReadOnlyDictionary<string, double> OrderAbundance { get; init; } = new Dictionary<string, double>();

        /// <summary>Reads per family name / <see cref="ClassifiedReads"/>.</summary>
        public IReadOnlyDictionary<string, double> FamilyAbundance { get; init; } = new Dictionary<string, double>();

        /// <summary>
        /// One entry per distinct taxon at each of the seven standard ranks, keyed by full lineage (and by
        /// taxon id when the profile was built with a taxonomy), so homonymous taxa stay separate — unlike the
        /// name-keyed maps, which sum same-named taxa of a rank. Ordered by rank (kingdom first), then by first
        /// appearance.
        /// </summary>
        public IReadOnlyList<CladeAbundance> Clades { get; init; } = Array.Empty<CladeAbundance>();
    }

    /// <summary>
    /// Clade-rooted abundance of one taxon (a Kraken report line / MetaPhlAn <c>clade_name</c> row).
    /// </summary>
    /// <param name="Rank"><c>kingdom</c>, <c>phylum</c>, <c>class</c>, <c>order</c>, <c>family</c>, <c>genus</c> or <c>species</c>.</param>
    /// <param name="Name">Taxon name.</param>
    /// <param name="Lineage">MetaPhlAn-style lineage <c>k__…|p__…|c__…|o__…|f__…|g__…|s__…</c> down to this taxon;
    /// ranks absent from the lineage are omitted.</param>
    /// <param name="TaxonId">NCBI-style taxon id when a taxonomy was supplied, otherwise null.</param>
    /// <param name="ReadCount">Classified reads in the clade rooted at this taxon.</param>
    /// <param name="Abundance"><paramref name="ReadCount"/> / <c>ClassifiedReads</c>.</param>
    public readonly record struct CladeAbundance(
        string Rank,
        string Name,
        string Lineage,
        int? TaxonId,
        int ReadCount,
        double Abundance);

    /// <summary>
    /// Represents alpha diversity metrics.
    /// </summary>
    public readonly record struct AlphaDiversity(
        double ShannonIndex,
        double SimpsonIndex,
        double InverseSimpson,
        double Chao1Estimate,
        double ObservedSpecies,
        double PielouEvenness);

    /// <summary>
    /// Represents beta diversity comparison between samples
    /// (see <see cref="CalculateBetaDiversity(string, IReadOnlyDictionary{string, double}, string, IReadOnlyDictionary{string, double})"/>).
    /// </summary>
    /// <param name="Sample1">Label of the first sample.</param>
    /// <param name="Sample2">Label of the second sample.</param>
    /// <param name="BrayCurtis">Bray-Curtis dissimilarity Σ|aᵢ−bᵢ| / Σ(aᵢ+bᵢ) on the supplied abundances;
    /// <see cref="double.NaN"/> (0/0) when both samples have no abundance.</param>
    /// <param name="JaccardDistance">Jaccard distance on presence/absence (abundance &gt; 0); 0 when neither sample has a taxon.</param>
    /// <param name="UniFracDistance">Unweighted UniFrac (Lozupone &amp; Knight 2005); <see cref="double.NaN"/> when no
    /// phylogenetic tree was supplied (not computed).</param>
    /// <param name="SharedSpecies">Taxa present in both samples.</param>
    /// <param name="UniqueToSample1">Taxa present only in sample 1.</param>
    /// <param name="UniqueToSample2">Taxa present only in sample 2.</param>
    public readonly record struct BetaDiversity(
        string Sample1,
        string Sample2,
        double BrayCurtis,
        double JaccardDistance,
        double UniFracDistance,
        int SharedSpecies,
        int UniqueToSample1,
        int UniqueToSample2)
    {
        /// <summary>
        /// Raw weighted UniFrac Σ bᵢ·|pᵢ(1) − pᵢ(2)| (Lozupone et al. 2007; branch-length units, not bounded by 1);
        /// <see cref="double.NaN"/> when no tree was supplied.
        /// </summary>
        public double WeightedUniFracDistance { get; init; } = double.NaN;

        /// <summary>
        /// Normalized weighted UniFrac in [0, 1]: raw weighted UniFrac / Σ d(tip, root)·(p(1) + p(2))
        /// (Lozupone et al. 2007); <see cref="double.NaN"/> when no tree was supplied.
        /// </summary>
        public double NormalizedWeightedUniFracDistance { get; init; } = double.NaN;
    }

    /// <summary>
    /// Represents a binned contig (MAG - Metagenome Assembled Genome). <c>PredictedTaxonomy</c> is empty as
    /// returned by the binners; <see cref="AssignBinTaxonomy"/> fills it from a k-mer database.
    /// </summary>
    public readonly record struct GenomeBin(
        string BinId,
        IReadOnlyList<string> ContigIds,
        double TotalLength,
        double GcContent,
        double Coverage,
        double Completeness,
        double Contamination,
        string PredictedTaxonomy);

    /// <summary>
    /// Represents a functional annotation.
    /// </summary>
    public readonly record struct FunctionalAnnotation(
        string GeneId,
        string Function,
        string Pathway,
        string KoNumber,
        string CogCategory,
        double EValue,
        double BitScore);

    /// <summary>
    /// Result of a pathway over-representation (enrichment) test.
    /// </summary>
    /// <param name="Pathway">Pathway id.</param>
    /// <param name="Overlap">Query genes (within the background) that belong to the pathway, x.</param>
    /// <param name="PathwaySize">Pathway members within the background, M.</param>
    /// <param name="QuerySize">Distinct query genes within the background, n.</param>
    /// <param name="BackgroundSize">Genes in the background, N.</param>
    /// <param name="PValue">Right-tail hypergeometric probability P(X ≥ Overlap).</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted <paramref name="PValue"/>; 1 for a pathway that was not
    /// tested (no query gene, unless <see cref="PathwayEnrichmentOptions.CorrectOverAllPathways"/>).</param>
    public readonly record struct PathwayEnrichment(
        string Pathway,
        int Overlap,
        int PathwaySize,
        int QuerySize,
        int BackgroundSize,
        double PValue,
        double AdjustedPValue = 1.0)
    {
        /// <summary>Storey q-value over the same tests as <see cref="AdjustedPValue"/> (see
        /// <see cref="PathwayEnrichmentOptions.Pi0Method"/>); 1 for a pathway that was not tested, NaN when
        /// <c>qvalue</c> cannot estimate π0 from the p-values.</summary>
        public double QValue { get; init; } = double.NaN;
    }

    /// <summary>How π0 of the pathway q-values is estimated (Bioconductor <c>qvalue::pi0est</c>).</summary>
    public enum PathwayPi0Method
    {
        /// <summary>One λ = 0.05, as clusterProfiler's ORA (<c>qvalue(p, lambda = 0.05)</c>, enrichit
        /// <c>calculate_qvalue</c>).</summary>
        FixedLambda,

        /// <summary><c>qvalue</c>'s default smoother (Storey &amp; Tibshirani 2003).</summary>
        Smoother,

        /// <summary><c>qvalue</c>'s bootstrap (Storey, Taylor &amp; Siegmund 2004).</summary>
        Bootstrap
    }

    /// <summary>
    /// Optional conventions of <see cref="FindPathwayEnrichment(IEnumerable{string}, IReadOnlyDictionary{string, IReadOnlyCollection{string}}, IEnumerable{string}?, PathwayEnrichmentOptions?)"/>.
    /// </summary>
    /// <param name="MinPathwaySize">Pathways with fewer members in the background are not reported (clusterProfiler
    /// <c>minGSSize</c>, default there 10; here 0, so that every pathway of the database is reported).</param>
    /// <param name="MaxPathwaySize">Pathways with more members in the background are not reported (clusterProfiler
    /// <c>maxGSSize</c>, default there 500; here unlimited).</param>
    /// <param name="RestrictBackgroundToAnnotated">Intersect a supplied background with the union of all pathway members,
    /// as clusterProfiler <c>enricher</c> does unless <c>enrichment_force_universe</c> is set. Off by default: the supplied
    /// background is used as given (GO::TermFinder, GOATOOLS, GSEApy).</param>
    /// <param name="CorrectOverAllPathways">Benjamini-Hochberg over every reported pathway, including those without a query
    /// gene (GOATOOLS). Off by default: only pathways sharing a gene with the query are hypotheses (clusterProfiler).</param>
    public sealed record PathwayEnrichmentOptions(
        int MinPathwaySize = 0,
        int MaxPathwaySize = int.MaxValue,
        bool RestrictBackgroundToAnnotated = false,
        bool CorrectOverAllPathways = false)
    {
        /// <summary>Method of <see cref="PathwayEnrichment.AdjustedPValue"/> (R <c>p.adjust</c>, clusterProfiler
        /// <c>pAdjustMethod</c>): Benjamini-Hochberg by default; Bonferroni, Holm and the others on request.</summary>
        public PAdjustMethod PAdjustMethod { get; init; } = PAdjustMethod.BenjaminiHochberg;

        /// <summary>π0 estimator of <see cref="PathwayEnrichment.QValue"/>.</summary>
        public PathwayPi0Method Pi0Method { get; init; } = PathwayPi0Method.FixedLambda;
    }

    /// <summary>
    /// K-mer database entry for taxonomic classification.
    /// </summary>
    public readonly record struct KmerTaxonEntry(
        string Kmer,
        string TaxonId,
        string TaxonName,
        int TaxonomicLevel);

    #endregion

    #region K-mer / LCA Taxonomic Classification (Kraken)

    // Kraken (Wood & Salzberg 2014, Genome Biology 15:R46) taxonomic classifier.
    //
    // Database build: "a database that contains records consisting of a k-mer and the LCA of all
    // organisms whose genomes contain that k-mer". As reference sequences are processed, "if a
    // k-mer from a sequence has had its LCA value previously set, then the LCA of the stored value
    // and the current sequence's taxon is calculated" and stored.
    //
    // Per-read classification: the read's hit taxa "and their ancestors in the taxonomy tree form
    // what we term the classification tree ... Each node in the classification tree is weighted with
    // the number of k-mers in K(S) that mapped to the taxon associated with that node. ... each
    // root-to-leaf (RTL) path in the classification tree is scored by calculating the sum of all
    // node weights along the path. The maximum scoring RTL path in the classification tree is the
    // classification path [and its leaf is the assigned label]." Tie-break: "if there are multiple
    // maximally scoring paths, the LCA of all those paths' leaves is selected."
    //
    // Unclassified: "Sequences for which none of the k-mers in K(S) are found in any genome are left
    // unclassified by this algorithm" — reported here as the root taxon (TaxonomyTree.RootId).
    //
    // Confidence reuses Kraken 2's C/Q score: C = k-mers mapped to a taxon in the clade rooted at the
    // assigned label, Q = non-ambiguous k-mers queried.

    /// <summary>Kraken's k-mer view of a sequence: canonical k-mers, windows with a non-ACGT symbol skipped.</summary>
    private static readonly KmerCountingOptions CanonicalKmers = new(Canonical: true);

    /// <summary>
    /// Classifies metagenomic reads with the Kraken k-mer / LCA algorithm: for each read it
    /// collects the (canonical) k-mer hits, builds the classification tree over the hit taxa and
    /// their ancestors weighted by k-mer count, finds the maximum-scoring root-to-leaf (RTL) path,
    /// and assigns the leaf of that path (LCA-of-leaves on ties). Reads with no hits are assigned
    /// the root / unclassified taxon.
    /// </summary>
    /// <param name="reads">Reads to classify (id + nucleotide sequence).</param>
    /// <param name="kmerDatabase">
    /// Canonical-k-mer → taxon-id database (see <see cref="BuildKmerDatabase"/>). Keys are canonical
    /// k-mers; values are taxon ids present in <paramref name="taxonomy"/>.
    /// </param>
    /// <param name="taxonomy">Taxonomy tree providing parent chains and the LCA operation.</param>
    /// <param name="k">K-mer length (default 31, per Kraken). Must be positive.</param>
    /// <returns>One <see cref="TaxonomicClassification"/> per input read, in input order.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> is not positive.</exception>
    public static IEnumerable<TaxonomicClassification> ClassifyReads(
        IEnumerable<(string Id, string Sequence)> reads,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k = 31) =>
        ClassifyReads(reads, kmerDatabase, taxonomy, k, confidenceThreshold: 0);

    /// <summary>
    /// <see cref="ClassifyReads(IEnumerable{ValueTuple{string, string}}, IReadOnlyDictionary{string, int}, TaxonomyTree, int)"/>
    /// with a confidence threshold (Kraken 2 <c>--confidence</c>, Kraken 1 <c>kraken-filter --threshold</c>): the label
    /// assigned by the RTL paths is moved up the tree until the clade rooted at it holds at least
    /// <c>ceil(confidenceThreshold · Q)</c> k-mers (kraken2 <c>classify.cc</c> <c>ResolveTree</c>); when not even the
    /// root does, the read is unclassified.
    /// </summary>
    /// <remarks>
    /// Q is the number of k-mers without an ambiguous symbol, as in the Kraken 2 manual ("Confidence Scoring") and in
    /// <c>kraken-filter</c>. The kraken2 binary also counts ambiguous k-mers in the total it passes to
    /// <c>ResolveTree</c>, so for reads containing N it can demand more support than this method.
    /// An unclassified read is reported as the root with <c>RtlScore</c> = <c>MatchedKmers</c> = 0.
    /// </remarks>
    /// <param name="reads">Reads to classify (id + nucleotide sequence).</param>
    /// <param name="kmerDatabase">Canonical-k-mer → taxon-id database.</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="k">K-mer length. Must be positive.</param>
    /// <param name="confidenceThreshold">Required C/Q in [0, 1]; 0 (the Kraken default) disables the re-walk.</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> is not positive or the threshold is outside [0, 1].</exception>
    public static IEnumerable<TaxonomicClassification> ClassifyReads(
        IEnumerable<(string Id, string Sequence)> reads,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k,
        double confidenceThreshold)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ValidateClassification(kmerDatabase, taxonomy, k, confidenceThreshold);

        return Iterate();

        IEnumerable<TaxonomicClassification> Iterate()
        {
            foreach (var (id, sequence) in reads)
                yield return ClassifyRead(id, sequence, kmerDatabase, taxonomy, k, confidenceThreshold);
        }
    }

    /// <summary>
    /// Classifies read pairs as single fragments (Kraken <c>--paired</c>): the k-mers of both mates are pooled into one
    /// classification tree and Q, and no k-mer spans the junction between the mates (Kraken 1 <c>read_merger.pl</c>
    /// joins them with a non-ACGT delimiter; kraken2 <c>classify.cc</c> scans each mate separately). Mates are used as
    /// given; canonical k-mers make their orientation irrelevant.
    /// </summary>
    /// <param name="readPairs">Fragments (id + the two mate sequences; an empty mate contributes nothing).</param>
    /// <param name="kmerDatabase">Canonical-k-mer → taxon-id database.</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="k">K-mer length (default 31). Must be positive.</param>
    /// <param name="confidenceThreshold">Required C/Q in [0, 1] (default 0).</param>
    /// <returns>One classification per pair, in input order.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> is not positive or the threshold is outside [0, 1].</exception>
    public static IEnumerable<TaxonomicClassification> ClassifyReadPairs(
        IEnumerable<(string Id, string Mate1, string Mate2)> readPairs,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k = 31,
        double confidenceThreshold = 0)
    {
        ArgumentNullException.ThrowIfNull(readPairs);
        ValidateClassification(kmerDatabase, taxonomy, k, confidenceThreshold);

        return ClassifyReads(
            readPairs.Select(p => (p.Id, p.Mate1 + "N" + p.Mate2)), kmerDatabase, taxonomy, k, confidenceThreshold);
    }

    private static void ValidateClassification(
        IReadOnlyDictionary<string, int> kmerDatabase, TaxonomyTree taxonomy, int k, double confidenceThreshold)
    {
        ArgumentNullException.ThrowIfNull(kmerDatabase);
        ArgumentNullException.ThrowIfNull(taxonomy);
        if (k <= 0) throw new ArgumentOutOfRangeException(nameof(k), k, "k must be positive.");
        if (!(confidenceThreshold >= 0 && confidenceThreshold <= 1))
            throw new ArgumentOutOfRangeException(nameof(confidenceThreshold), confidenceThreshold,
                "The confidence threshold must be in [0, 1].");
    }

    private static TaxonomicClassification ClassifyRead(
        string id,
        string sequence,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k,
        double confidenceThreshold)
    {
        // Collect per-taxon k-mer hit counts (the leaf weights of the classification tree) and Q.
        var hitCounts = new Dictionary<int, int>();
        int totalKmers = 0; // Q = non-ambiguous k-mers queried

        // Canonical counting skips windows with an ambiguous symbol (not counted in Q).
        foreach (var (canonical, count) in KmerAnalyzer.CountKmers(sequence, k, CanonicalKmers))
        {
            totalKmers += count;
            if (kmerDatabase.TryGetValue(canonical, out int taxon) && taxonomy.Contains(taxon))
            {
                hitCounts.TryGetValue(taxon, out int c);
                hitCounts[taxon] = c + count;
            }
        }

        if (hitCounts.Count == 0)
            return BuildResult(id, taxonomy.Root, 0, 0, totalKmers, taxonomy);

        var (assigned, bestScore) = ResolveRtlPaths(hitCounts, taxonomy);

        // C = k-mers mapped to any taxon in the clade rooted at the assigned label.
        int CladeKmers(int root) =>
            hitCounts.Where(hit => taxonomy.IsAncestorOf(root, hit.Key)).Sum(hit => hit.Value);

        int cladeKmers = CladeKmers(assigned);

        // Confidence re-walk (kraken2 ResolveTree): climb until the clade holds the required support.
        double requiredKmers = Math.Ceiling(confidenceThreshold * totalKmers);
        while (cladeKmers < requiredKmers)
        {
            if (assigned == taxonomy.Root)
                return BuildResult(id, taxonomy.Root, 0, 0, totalKmers, taxonomy); // unclassified
            assigned = taxonomy.GetParent(assigned);
            cladeKmers = CladeKmers(assigned);
        }

        return BuildResult(id, assigned, bestScore, cladeKmers, totalKmers, taxonomy);
    }

    /// <summary>
    /// Kraken 1 <c>resolve_tree</c>: the taxon (and RTL score) chosen from non-empty per-taxon k-mer counts.
    /// </summary>
    private static (int Taxon, int Score) ResolveRtlPaths(
        IReadOnlyDictionary<int, int> hitCounts, TaxonomyTree taxonomy)
    {
        // Classification tree node weights: weight[node] = k-mers mapped to that exact taxon
        // (= hitCounts). The RTL score of a leaf L is Σ weight over taxa lying on the path Root..L.
        //
        // Leaves of the classification tree = hit taxa that are not a proper ancestor of another hit
        // taxon. (A hit taxon that is an ancestor of another hit taxon is an internal node, never a
        // leaf, since the deeper hit extends the path.) Score each candidate leaf as the sum of
        // hit-weights over taxa lying on its root path.
        var hitTaxa = hitCounts.Keys.ToList();
        var leaves = new List<int>();
        foreach (int candidate in hitTaxa)
        {
            bool isAncestorOfAnother = hitTaxa.Any(other =>
                other != candidate && taxonomy.IsAncestorOf(candidate, other));
            if (!isAncestorOfAnother)
                leaves.Add(candidate);
        }

        int bestScore = int.MinValue;
        var bestLeaves = new List<int>();
        foreach (int leaf in leaves)
        {
            int score = 0;
            foreach (int node in taxonomy.GetPathToRoot(leaf))
                if (hitCounts.TryGetValue(node, out int w))
                    score += w;

            if (score > bestScore)
            {
                bestScore = score;
                bestLeaves.Clear();
                bestLeaves.Add(leaf);
            }
            else if (score == bestScore)
            {
                bestLeaves.Add(leaf);
            }
        }

        // Tie-break: LCA of all maximally-scoring leaves.
        int winner = bestLeaves.Count == 1 ? bestLeaves[0] : taxonomy.Lca(bestLeaves);

        return (winner, bestScore);
    }

    private static TaxonomicClassification BuildResult(
        string id, int assignedTaxon, int rtlScore, int cladeKmers, int totalKmers, TaxonomyTree taxonomy)
    {
        var node = taxonomy.GetNode(assignedTaxon);
        double confidence = totalKmers > 0 ? (double)cladeKmers / totalKmers : 0.0;
        var ranks = ExtractRankLineage(assignedTaxon, taxonomy);

        return new TaxonomicClassification(
            ReadId: id,
            TaxonId: assignedTaxon,
            TaxonName: node.Name,
            Rank: node.Rank,
            RtlScore: rtlScore,
            Confidence: confidence,
            MatchedKmers: cladeKmers,
            TotalKmers: totalKmers,
            Kingdom: ranks.GetValueOrDefault("kingdom", ""),
            Phylum: ranks.GetValueOrDefault("phylum", ""),
            Class: ranks.GetValueOrDefault("class", ""),
            Order: ranks.GetValueOrDefault("order", ""),
            Family: ranks.GetValueOrDefault("family", ""),
            Genus: ranks.GetValueOrDefault("genus", ""),
            Species: ranks.GetValueOrDefault("species", ""));
    }

    /// <summary>
    /// Reads the seven standard ranks off the assigned taxon's lineage (root path), keyed by the
    /// lowercased rank label on each node, for compatibility with the downstream profile.
    /// </summary>
    private static Dictionary<string, string> ExtractRankLineage(int taxonId, TaxonomyTree taxonomy) =>
        ExtractRankNodes(taxonId, taxonomy).ToDictionary(kv => kv.Key, kv => kv.Value.Name);

    /// <summary>
    /// The nodes of the seven standard ranks on a taxon's root path. The <c>kingdom</c> slot holds the
    /// top-level (Kraken report code "D") taxon: NCBI <c>superkingdom</c> and its 2025 rename <c>domain</c>
    /// (kraken2 <c>src/reports.cc</c> maps both to "D"); a <c>kingdom</c>-ranked node is used only when the
    /// lineage has no D-level node (the walk is leaf→root and root-ward writes win).
    /// </summary>
    private static Dictionary<string, TaxonNode> ExtractRankNodes(int taxonId, TaxonomyTree taxonomy)
    {
        var result = new Dictionary<string, TaxonNode>(StringComparer.Ordinal);
        bool topLevelIsDomain = false;
        foreach (int id in taxonomy.GetPathToRoot(taxonId))
        {
            var node = taxonomy.GetNode(id);
            string rank = (node.Rank ?? "").ToLowerInvariant();
            switch (rank)
            {
                case "domain":
                case "superkingdom":
                    result["kingdom"] = node;
                    topLevelIsDomain = true;
                    break;
                case "kingdom":
                    if (!topLevelIsDomain)
                        result["kingdom"] = node;
                    break;
                case "phylum":
                case "class":
                case "order":
                case "family":
                case "genus":
                case "species":
                    result[rank] = node;
                    break;
            }
        }
        return result;
    }

    /// <summary>
    /// Builds a Kraken-style canonical-k-mer → taxon database from labeled reference sequences.
    /// Each canonical k-mer is mapped to the <em>lowest common ancestor</em> of the taxa of all
    /// references that contain it: the first reference sets the k-mer's taxon, and every subsequent
    /// reference replaces the stored value with its LCA against that reference's taxon.
    /// </summary>
    /// <param name="referenceSequences">
    /// Labeled references (taxon id + nucleotide sequence). The taxon id must exist in
    /// <paramref name="taxonomy"/>.
    /// </param>
    /// <param name="taxonomy">Taxonomy tree used to compute the LCA of shared k-mers.</param>
    /// <param name="k">K-mer length (default 31). Must be positive.</param>
    /// <returns>A canonical-k-mer → taxon-id database for <see cref="ClassifyReads"/>.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> is not positive.</exception>
    /// <exception cref="KeyNotFoundException">A reference's taxon id is not in <paramref name="taxonomy"/>.</exception>
    public static Dictionary<string, int> BuildKmerDatabase(
        IEnumerable<(int TaxonId, string Sequence)> referenceSequences,
        TaxonomyTree taxonomy,
        int k = 31)
    {
        ArgumentNullException.ThrowIfNull(referenceSequences);
        ArgumentNullException.ThrowIfNull(taxonomy);
        if (k <= 0) throw new ArgumentOutOfRangeException(nameof(k), k, "k must be positive.");

        var database = new Dictionary<string, int>();

        foreach (var (taxonId, sequence) in referenceSequences)
        {
            if (string.IsNullOrEmpty(sequence) || sequence.Length < k)
                continue;
            if (!taxonomy.Contains(taxonId))
                throw new KeyNotFoundException($"Reference taxon id {taxonId} is not in the taxonomy tree.");

            // One LCA step per distinct k-mer of the reference (the LCA is idempotent).
            foreach (string canonical in KmerAnalyzer.CountKmers(sequence, k, CanonicalKmers).Keys)
            {
                if (database.TryGetValue(canonical, out int existing))
                    database[canonical] = taxonomy.Lca(existing, taxonId); // collapse to LCA
                else
                    database[canonical] = taxonId;
            }
        }

        return database;
    }

    #endregion

    #region Taxonomic Profile Generation

    /// <summary>
    /// Generates a taxonomic profile from classified reads.
    /// </summary>
    /// <remarks>
    /// <para>Relative abundance of taxon <i>t</i> at a rank = reads whose lineage names <i>t</i> at that
    /// rank ÷ <c>ClassifiedReads</c> (reads with an empty or <c>"Unclassified"</c> kingdom are excluded
    /// from the denominator, as in MetaPhlAn / Bracken relative abundances). Reads resolved only to a
    /// higher rank (empty value at a lower rank) are not redistributed (see <see cref="EstimateBrackenAbundance"/>), so lower-rank maps may sum to
    /// less than 1 — the same clade-rooted semantics as a Kraken report, but normalised by classified
    /// rather than total reads.</para>
    /// <para>Diversity is computed on the species-level count table only (reads with a species), by the
    /// same helpers as <see cref="CalculateAlphaDiversity"/>; the helpers renormalise, so
    /// pᵢ = cᵢ / Σ<sub>species</sub> c. Values match scikit-bio <c>shannon</c> (natural log) and
    /// <c>dominance</c> on those counts.</para>
    /// <para>The name-keyed maps sum homonymous taxa of a rank (e.g. the genus name <i>Bacillus</i>, used for
    /// both a bacterial and a stick-insect genus). <see cref="TaxonomicProfile.Clades"/> keeps them apart by
    /// full lineage (MetaPhlAn <c>clade_name</c>), and the species diversity is computed over those distinct
    /// clades. Use the overload taking a <see cref="TaxonomyTree"/> to key clades by taxon id, as Kraken /
    /// Bracken reports do.</para>
    /// </remarks>
    public static TaxonomicProfile GenerateTaxonomicProfile(
        IEnumerable<TaxonomicClassification> classifications) =>
        BuildTaxonomicProfile(classifications, taxonomy: null);

    /// <summary>
    /// Generates a taxonomic profile with <see cref="TaxonomicProfile.Clades"/> keyed by taxon id: each
    /// classified read counts towards every standard-rank ancestor of its <c>TaxonId</c> (the clade counts of
    /// a Kraken report). All other fields are those of the overload without a taxonomy.
    /// </summary>
    /// <param name="classifications">Per-read classifications made against <paramref name="taxonomy"/>.</param>
    /// <param name="taxonomy">Taxonomy containing every classified read's taxon id.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="KeyNotFoundException">A classified read's taxon id is not in the taxonomy.</exception>
    public static TaxonomicProfile GenerateTaxonomicProfile(
        IEnumerable<TaxonomicClassification> classifications,
        TaxonomyTree taxonomy)
    {
        ArgumentNullException.ThrowIfNull(taxonomy);
        return BuildTaxonomicProfile(classifications, taxonomy);
    }

    private static readonly (string Rank, char Prefix)[] ProfileRanks =
    {
        ("kingdom", 'k'), ("phylum", 'p'), ("class", 'c'), ("order", 'o'),
        ("family", 'f'), ("genus", 'g'), ("species", 's'),
    };

    private static TaxonomicProfile BuildTaxonomicProfile(
        IEnumerable<TaxonomicClassification> classifications,
        TaxonomyTree? taxonomy)
    {
        ArgumentNullException.ThrowIfNull(classifications);
        var classList = classifications.ToList();
        int totalReads = classList.Count;
        var classified = classList.Where(c => c.Kingdom != "Unclassified" && !string.IsNullOrEmpty(c.Kingdom)).ToList();
        int classifiedReads = classified.Count;

        double total = classifiedReads > 0 ? classifiedReads : 1;

        var clades = CountClades(classified, taxonomy, total);

        // Name-keyed relative abundances of one rank.
        Dictionary<string, double> ByName(Func<TaxonomicClassification, string> name)
        {
            var counts = new Dictionary<string, int>();
            foreach (var c in classified)
                IncrementCount(counts, name(c));
            return counts.ToDictionary(kv => kv.Key, kv => kv.Value / total);
        }

        // Diversity over distinct species taxa (homonyms are not merged).
        var speciesValues = clades.Where(c => c.Rank == "species").Select(c => c.Abundance).ToList();

        return new TaxonomicProfile(
            KingdomAbundance: ByName(c => c.Kingdom),
            PhylumAbundance: ByName(c => c.Phylum),
            GenusAbundance: ByName(c => c.Genus),
            SpeciesAbundance: ByName(c => c.Species),
            ShannonDiversity: CalculateShannonIndex(speciesValues),
            SimpsonDiversity: CalculateSimpsonIndex(speciesValues),
            TotalReads: totalReads,
            ClassifiedReads: classifiedReads)
        {
            ClassAbundance = ByName(c => c.Class),
            OrderAbundance = ByName(c => c.Order),
            FamilyAbundance = ByName(c => c.Family),
            Clades = clades,
        };
    }

    // Clade counts per rank, keyed by (lineage, taxon id).
    private static List<CladeAbundance> CountClades(
        List<TaxonomicClassification> classified, TaxonomyTree? taxonomy, double total)
    {
        var perRank = ProfileRanks
            .Select(_ => (Order: new List<(string Lineage, int? TaxonId, string Name)>(),
                          Counts: new Dictionary<(string Lineage, int? TaxonId), int>()))
            .ToArray();

        var lineage = new StringBuilder();
        foreach (var c in classified)
        {
            var nodes = taxonomy is null ? null : ExtractRankNodes(c.TaxonId, taxonomy);
            string[] names = { c.Kingdom, c.Phylum, c.Class, c.Order, c.Family, c.Genus, c.Species };
            lineage.Clear();
            for (int r = 0; r < ProfileRanks.Length; r++)
            {
                string name;
                int? taxonId = null;
                if (nodes is null)
                {
                    name = names[r];
                }
                else if (nodes.TryGetValue(ProfileRanks[r].Rank, out var node))
                {
                    name = node.Name;
                    taxonId = node.Id;
                }
                else
                {
                    continue;
                }
                if (string.IsNullOrEmpty(name)) continue;

                if (lineage.Length > 0) lineage.Append('|');
                lineage.Append(ProfileRanks[r].Prefix).Append("__").Append(name);

                var key = (lineage.ToString(), taxonId);
                var (order, counts) = perRank[r];
                if (!counts.TryGetValue(key, out int count))
                    order.Add((key.Item1, taxonId, name));
                counts[key] = count + 1;
            }
        }

        var clades = new List<CladeAbundance>();
        for (int r = 0; r < ProfileRanks.Length; r++)
        {
            foreach (var (path, taxonId, name) in perRank[r].Order)
            {
                int count = perRank[r].Counts[(path, taxonId)];
                clades.Add(new CladeAbundance(ProfileRanks[r].Rank, name, path, taxonId, count, count / total));
            }
        }
        return clades;
    }

    private static void IncrementCount(Dictionary<string, int> counts, string key)
    {
        if (string.IsNullOrEmpty(key)) return;
        if (!counts.ContainsKey(key))
            counts[key] = 0;
        counts[key]++;
    }

    #endregion

    #region Alpha Diversity

    /// <summary>
    /// Calculates alpha diversity metrics for a sample.
    /// </summary>
    /// <remarks>
    /// <para>Zero abundances are ignored; the rest are renormalised, so counts or
    /// proportions give the same Shannon (natural log), Simpson concentration λ = Σpᵢ² (scikit-bio
    /// <c>dominance</c>, not <c>simpson</c> = 1 − λ), inverse Simpson 1/λ and Pielou J = H/ln S
    /// (0 by convention when S ≤ 1; scikit-bio returns NaN).</para>
    /// <para>Chao1 is the classic estimator of Chao (1984) Eq. 6, S_obs + F₁²/(2F₂), switching to the
    /// bias-corrected S_obs + F₁(F₁−1)/(2(F₂+1)) (Chao 1987; EstimateS) when F₁ = 0 or F₂ = 0 —
    /// identical to scikit-bio <c>chao1(counts, bias_corrected=False)</c> (scikit-bio's default is
    /// <c>bias_corrected=True</c>; use the overload to select it). F₁/F₂ require integer counts: when any positive
    /// abundance is not an exact integer (e.g. relative abundances, or a trace value such as 1e-12),
    /// singletons/doubletons are undefined and <see cref="AlphaDiversity.Chao1Estimate"/> is reported as S_obs
    /// (no unseen-richness correction). Every positive abundance counts as observed (scikit-bio <c>sobs</c>:
    /// <c>counts != 0</c>).</para>
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static AlphaDiversity CalculateAlphaDiversity(IReadOnlyDictionary<string, double> abundances) =>
        CalculateAlphaDiversity(abundances, biasCorrectedChao1: false);

    /// <summary>
    /// <see cref="CalculateAlphaDiversity(IReadOnlyDictionary{string, double})"/> with the choice of Chao1 estimator.
    /// </summary>
    /// <param name="abundances">Taxon abundances (finite, non-negative).</param>
    /// <param name="biasCorrectedChao1">True for the bias-corrected S_obs + F₁(F₁−1)/(2(F₂+1)) whatever F₁ and F₂ are
    /// (scikit-bio <c>chao1(counts, bias_corrected=True)</c>, its default); false for the classic estimator.</param>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static AlphaDiversity CalculateAlphaDiversity(
        IReadOnlyDictionary<string, double> abundances,
        bool biasCorrectedChao1)
    {
        if (abundances == null || abundances.Count == 0)
            return new AlphaDiversity(0, 0, 0, 0, 0, 0);

        foreach (var (name, value) in abundances)
            ThrowIfInvalidAbundance(name, value, nameof(abundances));

        var values = abundances.Values.Where(v => v > 0).ToList();
        int observedSpecies = values.Count;

        if (observedSpecies == 0)
            return new AlphaDiversity(0, 0, 0, 0, 0, 0);

        double shannon = CalculateShannonIndex(values);
        double simpson = CalculateSimpsonIndex(values);
        double inverseSimpson = simpson > 0 ? 1 / simpson : 0;

        // Chao1 estimator — Chao (1984) / Chao (1987)
        double chao1 = CalculateChao1(values, observedSpecies, biasCorrectedChao1);

        // Pielou's evenness
        double evenness = observedSpecies > 1 ? shannon / Math.Log(observedSpecies) : 0;

        return new AlphaDiversity(
            ShannonIndex: shannon,
            SimpsonIndex: simpson,
            InverseSimpson: inverseSimpson,
            Chao1Estimate: chao1,
            ObservedSpecies: observedSpecies,
            PielouEvenness: evenness);
    }

    // Natural-log Shannon index of positive abundances (canonical StatisticsHelper); 0 for no values,
    // NaN when the total is not finite.
    private static double CalculateShannonIndex(IEnumerable<double> abundances)
    {
        var values = abundances.ToList();
        if (values.Count == 0) return 0;
        return double.IsFinite(values.Sum())
            ? StatisticsHelper.ShannonIndexOfWeights(values)
            : double.NaN;
    }

    private static double CalculateSimpsonIndex(IEnumerable<double> abundances)
    {
        double sum = abundances.Sum();
        if (sum == 0) return 0;

        double d = 0;
        foreach (var p in abundances.Where(a => a > 0))
        {
            double pi = p / sum;
            d += pi * pi;
        }
        return d;
    }

    /// <summary>
    /// Chao1 richness estimator (scikit-bio <c>chao1</c>).
    /// Classic (Chao 1984 Eq. 6): S_Chao1 = S_obs + f1²/(2·f2) when f1 > 0 and f2 > 0;
    /// S_Chao1 = S_obs + f1·(f1−1)/(2·(f2+1)) otherwise (bias-corrected, Chao 1987), i.e.
    /// S_obs + f1·(f1−1)/2 when f2 = 0 and S_obs when f1 = 0.
    /// Arithmetic is done in double: f1² overflows Int32 for f1 &gt; 46340.
    /// f1 = singletons (species with count = 1), f2 = doubletons (count = 2).
    /// Requires integer count data; for proportional data, returns S_obs.
    /// </summary>
    private static double CalculateChao1(List<double> values, int observedSpecies, bool biasCorrected)
    {
        // Exact comparisons, as scikit-bio's singleton / doubleton counts.
        if (!values.All(v => v == Math.Floor(v)))
            return observedSpecies;

        int f1 = values.Count(v => v == 1.0);
        int f2 = values.Count(v => v == 2.0);

        if (f1 == 0)
            return observedSpecies;

        if (biasCorrected)
            return observedSpecies + (double)f1 * (f1 - 1) / (2.0 * (f2 + 1));

        if (f2 > 0)
            return observedSpecies + (double)f1 * f1 / (2.0 * f2);

        // Bias-corrected form when f2 = 0
        return observedSpecies + (double)f1 * (f1 - 1) / 2.0;
    }

    #endregion

    #region Beta Diversity

    /// <summary>
    /// Calculates beta diversity between two samples: Bray-Curtis dissimilarity (Bray &amp; Curtis 1957),
    /// Jaccard distance (Jaccard 1901) and shared / unique taxon counts, with the conventions of
    /// scikit-bio <c>beta_diversity</c> (SciPy <c>braycurtis</c> / <c>jaccard</c>).
    /// </summary>
    /// <remarks>
    /// The two samples are compared over the union of their taxon names (ordinal comparison); a taxon
    /// missing from one sample has abundance 0 there. Bray-Curtis uses the abundances as supplied (no
    /// rarefaction or normalization to proportions); presence means abundance &gt; 0. Both samples empty
    /// (or all zero): Bray-Curtis is 0/0 = <see cref="double.NaN"/> and Jaccard is 0, as in SciPy.
    /// UniFrac needs a tree and is <see cref="double.NaN"/> here; use the overload taking a tree.
    /// </remarks>
    /// <exception cref="ArgumentNullException">A sample is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static BetaDiversity CalculateBetaDiversity(
        string sample1Name,
        IReadOnlyDictionary<string, double> sample1,
        string sample2Name,
        IReadOnlyDictionary<string, double> sample2)
    {
        var (taxa, abundance1, abundance2) = AlignAbundances(sample1, sample2);

        int shared = 0;
        int unique1 = 0;
        int unique2 = 0;

        for (int i = 0; i < taxa.Count; i++)
        {
            bool in1 = abundance1[i] > 0;
            bool in2 = abundance2[i] > 0;

            if (in1 && in2) shared++;
            else if (in1) unique1++;
            else if (in2) unique2++;
        }

        return new BetaDiversity(
            Sample1: sample1Name,
            Sample2: sample2Name,
            BrayCurtis: CalculateBrayCurtis(abundance1, abundance2),
            JaccardDistance: CalculateJaccardDistance(shared, unique1, unique2),
            UniFracDistance: double.NaN, // not computed: requires a phylogenetic tree
            SharedSpecies: shared,
            UniqueToSample1: unique1,
            UniqueToSample2: unique2);
    }

    /// <summary>
    /// Calculates beta diversity including the phylogenetic UniFrac distances over a rooted tree whose
    /// tip names are the taxon names: unweighted UniFrac (Lozupone &amp; Knight 2005), raw and normalized
    /// weighted UniFrac (Lozupone et al. 2007), computed as scikit-bio <c>unweighted_unifrac</c> /
    /// <c>weighted_unifrac(normalized=False/True)</c>. The other fields are those of the overload
    /// without a tree.
    /// </summary>
    /// <param name="sample1Name">Label of the first sample.</param>
    /// <param name="sample1">Taxon abundances of the first sample.</param>
    /// <param name="sample2Name">Label of the second sample.</param>
    /// <param name="sample2">Taxon abundances of the second sample.</param>
    /// <param name="tree">
    /// Rooted tree (at most two children at the root), e.g. from
    /// <see cref="PhylogeneticAnalyzer.ParseNewick"/>. Tip names must be unique and include every taxon of
    /// both samples (extra tips are allowed). A missing branch length is read as 0 (the parser does not
    /// record whether a length was written).
    /// </param>
    /// <exception cref="ArgumentException">
    /// The tree is unrooted, has duplicate tip names, lacks a taxon, has a non-finite branch length, or
    /// has no non-zero branch length below the root.
    /// </exception>
    public static BetaDiversity CalculateBetaDiversity(
        string sample1Name,
        IReadOnlyDictionary<string, double> sample1,
        string sample2Name,
        IReadOnlyDictionary<string, double> sample2,
        PhylogeneticAnalyzer.PhyloNode tree)
    {
        ArgumentNullException.ThrowIfNull(tree);

        var result = CalculateBetaDiversity(sample1Name, sample1, sample2Name, sample2);
        var (taxa, abundance1, abundance2) = AlignAbundances(sample1, sample2);
        var (unweighted, weighted, normalized) = CalculateUniFrac(taxa, abundance1, abundance2, tree);

        return result with
        {
            UniFracDistance = unweighted,
            WeightedUniFracDistance = weighted,
            NormalizedWeightedUniFracDistance = normalized
        };
    }

    // Shared by the alpha and beta diversity entry points.
    private static void ThrowIfInvalidAbundance(string name, double value, string parameterName)
    {
        if (!double.IsFinite(value) || value < 0)
            throw new ArgumentOutOfRangeException(parameterName, value,
                $"Abundance of '{name}' must be finite and non-negative.");
    }

    // Union of the taxon names (ordinal) with the two abundance vectors aligned to it.
    private static (List<string> Taxa, double[] Abundance1, double[] Abundance2) AlignAbundances(
        IReadOnlyDictionary<string, double> sample1,
        IReadOnlyDictionary<string, double> sample2)
    {
        ArgumentNullException.ThrowIfNull(sample1);
        ArgumentNullException.ThrowIfNull(sample2);

        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var taxa = new List<string>();
        foreach (var name in sample1.Keys.Concat(sample2.Keys))
        {
            if (index.TryAdd(name, taxa.Count))
                taxa.Add(name);
        }

        return (taxa, ToVector(sample1, nameof(sample1)), ToVector(sample2, nameof(sample2)));

        double[] ToVector(IReadOnlyDictionary<string, double> sample, string parameterName)
        {
            var vector = new double[taxa.Count];
            foreach (var (name, value) in sample)
            {
                ThrowIfInvalidAbundance(name, value, parameterName);
                vector[index[name]] = value;
            }
            return vector;
        }
    }

    private static double CalculateBrayCurtis(double[] abundance1, double[] abundance2)
    {
        double sumDifference = 0;
        double sumTotal = 0;

        for (int i = 0; i < abundance1.Length; i++)
        {
            sumDifference += Math.Abs(abundance1[i] - abundance2[i]);
            sumTotal += abundance1[i] + abundance2[i];
        }

        return sumDifference / sumTotal; // 0/0 = NaN when neither sample has any abundance
    }

    private static double CalculateJaccardDistance(int shared, int unique1, int unique2)
    {
        int total = shared + unique1 + unique2;
        return total > 0 ? (double)(unique1 + unique2) / total : 0;
    }

    // UniFrac over all branches, including a root branch if one is given (scikit-bio TreeNode.to_array).
    private static (double Unweighted, double Weighted, double Normalized) CalculateUniFrac(
        IReadOnlyList<string> taxa,
        double[] abundance1,
        double[] abundance2,
        PhylogeneticAnalyzer.PhyloNode tree)
    {
        if (tree.Children.Count > 2)
            throw new ArgumentException("The tree must be rooted (at most two children at the root).", nameof(tree));

        // Pre-order listing (parent before child) with parent indices; iterative, so deep trees are safe.
        var nodes = new List<(PhylogeneticAnalyzer.PhyloNode Node, int Parent)> { (tree, -1) };
        for (int i = 0; i < nodes.Count; i++)
        {
            foreach (var child in nodes[i].Node.Children)
                nodes.Add((child, i));
        }

        var tips = new Dictionary<string, int>(StringComparer.Ordinal);
        var rootDistance = new double[nodes.Count];
        bool hasBranchLength = false;
        for (int i = 0; i < nodes.Count; i++)
        {
            var (node, parent) = nodes[i];
            if (!double.IsFinite(node.BranchLength))
                throw new ArgumentException("Branch lengths must be finite.", nameof(tree));
            rootDistance[i] = node.BranchLength + (parent >= 0 ? rootDistance[parent] : 0);
            hasBranchLength |= parent >= 0 && node.BranchLength != 0;
            if (parent >= 0 && node.IsLeaf && !tips.TryAdd(node.Name, i))
                throw new ArgumentException($"Duplicate tip name '{node.Name}' in the tree.", nameof(tree));
        }

        if (nodes.Count > 1 && !hasBranchLength)
            throw new ArgumentException("The tree has no branch lengths.", nameof(tree));

        var count1 = new double[nodes.Count];
        var count2 = new double[nodes.Count];
        double total1 = 0;
        double total2 = 0;
        for (int t = 0; t < taxa.Count; t++)
        {
            if (!tips.TryGetValue(taxa[t], out int tip))
                throw new ArgumentException($"Taxon '{taxa[t]}' is not a tip of the tree.", nameof(tree));
            count1[tip] = abundance1[t];
            count2[tip] = abundance2[t];
            total1 += abundance1[t];
            total2 += abundance2[t];
        }

        // Children follow their parent, so a reverse sweep accumulates subtree abundances.
        for (int i = nodes.Count - 1; i > 0; i--)
        {
            count1[nodes[i].Parent] += count1[i];
            count2[nodes[i].Parent] += count2[i];
        }

        double uniqueLength = 0;
        double observedLength = 0;
        double weighted = 0;
        double normalizer = 0;
        for (int i = 0; i < nodes.Count; i++)
        {
            bool in1 = count1[i] > 0;
            bool in2 = count2[i] > 0;
            double length = nodes[i].Node.BranchLength;
            if (in1 || in2) observedLength += length;
            if (in1 != in2) uniqueLength += length;

            double p1 = total1 > 0 ? count1[i] / total1 : 0;
            double p2 = total2 > 0 ? count2[i] / total2 : 0;
            weighted += length * Math.Abs(p1 - p2);
            if (nodes[i].Node.IsLeaf)
                normalizer += rootDistance[i] * (p1 + p2);
        }

        double unweighted = observedLength == 0 ? 0 : uniqueLength / observedLength;
        double normalized = total1 == 0 && total2 == 0 ? 0 : weighted / normalizer;
        return (unweighted, weighted, normalized);
    }

    #endregion

    #region Genome Binning

    // Number of distinct tetranucleotides over the {A,C,G,T} alphabet (4^4),
    // the full TETRA signature dimensionality (Teeling et al. 2004).
    private const int TetranucleotideAlphabetSize = 256;

    /// <summary>
    /// Computes the TETRA z-score tetranucleotide signature of a DNA sequence
    /// (Teeling et al. 2004, BMC Bioinformatics 5:163; Environ Microbiol 6(9):938–947).
    /// <para>
    /// This is the <b>opt-in, Markov-corrected</b> signature: for each of the 256 tetranucleotides
    /// the observed count is compared to the value <b>predicted by a maximal-order (2nd-order)
    /// Markov model</b> from the constituent di-/trinucleotide composition, and the divergence is
    /// expressed as a z-score using the Schbath (1997) variance approximation:
    /// </para>
    /// <list type="bullet">
    /// <item><description>Expected count E(n1n2n3n4) = N(n1n2n3)·N(n2n3n4) / N(n2n3).</description></item>
    /// <item><description>Variance var(n1n2n3n4) = E·[N(n2n3)−N(n1n2n3)]·[N(n2n3)−N(n2n3n4)] / N(n2n3)².</description></item>
    /// <item><description>z(n1n2n3n4) = (N(n1n2n3n4) − E) / √var.</description></item>
    /// </list>
    /// <para>
    /// As in TETRA, the sequence is extended by its reverse complement so the signature is
    /// strand-symmetric: N(·) is the number of overlapping occurrences on the forward strand plus that on
    /// the reverse-complement strand. The two strands are counted separately (as pyani's <c>tetra.py</c>
    /// does), so no word spans the junction between them. All 256 words are scored, including unobserved
    /// ones (z = −E/√var when E &gt; 0). A tetranucleotide whose denominator N(n2n3)=0 or whose variance ≤0
    /// receives z=0 (no evidence of over-/under-representation).
    /// </para>
    /// <para>
    /// Differences from pyani 0.2/0.3 <c>calculate_tetra_zscore</c>, which follows neither formula there:
    /// pyani scores only observed words (others stay 0), replaces a zero-variance z by 1/N(n2n3)², and
    /// omits the last tetranucleotide window of every strand (its di-/trinucleotide counts include it).
    /// To pool several contigs of one genome into one signature, join them with <c>N</c>. The 256-component z-score vectors of two sequences are then
    /// compared with <see cref="TetranucleotideZScoreCorrelation"/> (Pearson correlation).
    /// </para>
    /// <para>
    /// This does <b>not</b> replace the default raw-frequency path used internally by
    /// <see cref="BinContigs"/>; it is provided for callers who want the full TETRA z-score signature.
    /// </para>
    /// </summary>
    /// <param name="sequence">
    /// DNA sequence (case-insensitive). A word containing any non-ACGT symbol is not counted, so words never
    /// bridge an ambiguous base or gap.
    /// </param>
    /// <returns>
    /// A 256-entry map keyed by the ACGT tetranucleotide, with the Teeling z-score for each.
    /// Null, empty or input without a run of 4 ACGT bases has no tetranucleotide and no predicted one,
    /// and produces an all-zero 256-entry map (as may very short inputs, whose Schbath variances vanish).
    /// </returns>
    public static IReadOnlyDictionary<string, double> CalculateTetranucleotideZScores(string sequence)
    {
        double[] vector = TetranucleotideZScoreVector(sequence);
        var z = new Dictionary<string, double>(TetranucleotideAlphabetSize);
        for (int i = 0; i < TetranucleotideAlphabetSize; i++)
            z[Tetranucleotides[i]] = vector[i];
        return z;
    }

    /// <summary>
    /// The TETRA z-scores as a vector in the fixed lexicographic order of <see cref="Tetranucleotides"/>.
    /// </summary>
    private static double[] TetranucleotideZScoreVector(string sequence)
    {
        // TETRA extends the sequence by its reverse complement to make the signature
        // strand-symmetric (compensates leading/lagging-strand tetranucleotide skew).
        string extended = ExtendWithReverseComplement(sequence);

        // Canonical word counting; a window holding any non-ACGT symbol is not a word.
        var acgtOnly = new KmerCountingOptions { AcgtOnly = true };
        var n2 = KmerAnalyzer.CountKmers(extended, 2, acgtOnly);
        var n3 = KmerAnalyzer.CountKmers(extended, 3, acgtOnly);
        var n4 = KmerAnalyzer.CountKmers(extended, 4, acgtOnly);

        var z = new double[TetranucleotideAlphabetSize];
        for (int i = 0; i < TetranucleotideAlphabetSize; i++)
            z[i] = TetranucleotideZScore(Tetranucleotides[i], n4, n3, n2);
        return z;
    }

    /// <summary>
    /// Pearson correlation of the TETRA z-score signatures of two DNA sequences
    /// (Teeling et al. 2004) — the tetranucleotide correlation coefficient.
    /// Identical signatures correlate to 1.0; unrelated compositions correlate near 0.
    /// </summary>
    /// <param name="sequenceA">First DNA sequence.</param>
    /// <param name="sequenceB">Second DNA sequence.</param>
    /// <returns>
    /// Pearson r ∈ [−1, 1] over the aligned 256-component z-score vectors; 0 when either vector
    /// has zero variance (no usable signal).
    /// </returns>
    public static double TetranucleotideZScoreCorrelation(string sequenceA, string sequenceB)
        => CorrelationOrZero(TetranucleotideZScoreVector(sequenceA), TetranucleotideZScoreVector(sequenceB));

    /// <summary>
    /// <see cref="StatisticsHelper.PearsonCorrelation"/>, with 0 (no linear association evidence) where r is
    /// undefined because a signature is constant.
    /// </summary>
    private static double CorrelationOrZero(double[] a, double[] b)
    {
        double r = StatisticsHelper.PearsonCorrelation(a, b);
        return double.IsNaN(r) ? 0.0 : r;
    }

    /// <summary>
    /// Teeling/Schbath z-score for one tetranucleotide from the maximal-order (2nd-order) Markov
    /// expected count and its variance approximation. Returns 0 when the denominator N(n2n3)=0
    /// or the variance is non-positive (no evidence of over-/under-representation).
    /// </summary>
    private static double TetranucleotideZScore(
        string tetra,
        Dictionary<string, int> n4,
        Dictionary<string, int> n3,
        Dictionary<string, int> n2)
    {
        int observed = n4.GetValueOrDefault(tetra, 0);
        int prefix3 = n3.GetValueOrDefault(tetra.Substring(0, 3), 0);   // N(n1n2n3)
        int suffix3 = n3.GetValueOrDefault(tetra.Substring(1, 3), 0);   // N(n2n3n4)
        int middle2 = n2.GetValueOrDefault(tetra.Substring(1, 2), 0);   // N(n2n3)

        if (middle2 == 0)
            return 0.0;

        // Expected count: E(n1n2n3n4) = N(n1n2n3)·N(n2n3n4) / N(n2n3)   (Teeling 2004)
        double expected = (double)prefix3 * suffix3 / middle2;

        // Variance (Schbath 1997 approximation):
        // var = E·[N(n2n3)−N(n1n2n3)]·[N(n2n3)−N(n2n3n4)] / N(n2n3)²
        double variance = expected
            * (middle2 - prefix3) * (double)(middle2 - suffix3)
            / ((double)middle2 * middle2);

        if (variance <= 0)
            return 0.0;

        // z(n1n2n3n4) = (N(n1n2n3n4) − E) / √var
        return (observed - expected) / Math.Sqrt(variance);
    }

    /// <summary>
    /// The upper-cased sequence, an <c>N</c>, and its reverse complement (TETRA strand-symmetric extension).
    /// Every non-ACGT symbol becomes <c>N</c>, and words with <c>N</c> are not counted, so no word is formed
    /// across a gap, an ambiguous base or the junction of the two strands.
    /// </summary>
    private static string ExtendWithReverseComplement(string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            return string.Empty;

        string forward = string.Create(sequence.Length, sequence, static (dest, src) =>
        {
            for (int i = 0; i < src.Length; i++)
            {
                char u = char.ToUpperInvariant(src[i]);
                dest[i] = u is 'A' or 'C' or 'G' or 'T' ? u : 'N';
            }
        });

        return forward + "N" + DnaSequence.GetReverseComplementString(forward);
    }

    /// <summary>All 256 ACGT tetranucleotides in lexicographic order.</summary>
    private static readonly string[] Tetranucleotides =
        KmerAnalyzer.GenerateAllKmers(4).ToArray();

    /// <summary>
    /// Bins contigs with the repository's k-means binner: hard clustering over GC content, coverage and the
    /// TETRA tetranucleotide signature. The composite distance and the k-means procedure are a repository
    /// design, not a published binner; for the published MetaBAT 2 algorithm use
    /// <see cref="BinContigsMetaBat2"/>.
    /// <para>
    /// Distance: <c>|GC_a − GC_b| + |cov_a − cov_b| / max(cov) + (1 − r)/2</c>, where r is the Pearson
    /// correlation of the two 256-component TETRA z-score signatures (Teeling et al. 2004; see
    /// <see cref="CalculateTetranucleotideZScores"/>), so the signature does not depend on the strand on
    /// which a contig was assembled. Lloyd iteration (at most 50) from deterministic seeds spread over the
    /// GC-sorted contigs; no random numbers are used.
    /// </para>
    /// <para>
    /// The quality fields are proxies, not marker-gene estimates: completeness is
    /// <c>min(100 · length / expectedGenomeSize, 100)</c>; contamination is the population standard deviation
    /// of the per-contig GC fractions relative to its maximum 0.5 on [0, 1], in percent. For CheckM
    /// (Parks et al. 2015) marker-gene quality use <see cref="EstimateBinQualityFromMarkers"/>.
    /// </para>
    /// </summary>
    /// <param name="contigs">Input contigs with sequences and coverage (finite, ≥ 0).</param>
    /// <param name="numBins">Maximum number of bins (k for k-means), ≥ 1.</param>
    /// <param name="minBinSize">Minimum total length for a bin to be reported.</param>
    /// <param name="expectedGenomeSize">Expected genome size in bp for completeness estimation, &gt; 0.</param>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> or a sequence is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A numeric argument or a coverage is out of range.</exception>
    public static IEnumerable<GenomeBin> BinContigs(
        IEnumerable<(string ContigId, string Sequence, double Coverage)> contigs,
        int numBins = 10,
        double minBinSize = 500000,
        double expectedGenomeSize = 4_000_000)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(numBins);
        if (!(minBinSize >= 0))
            throw new ArgumentOutOfRangeException(nameof(minBinSize), minBinSize, "Must be ≥ 0.");
        ThrowIfNotPositive(expectedGenomeSize, nameof(expectedGenomeSize));

        var contigList = contigs.ToList();
        foreach (var (contigId, sequence, coverage) in contigList)
        {
            if (sequence is null)
                throw new ArgumentNullException(nameof(contigs), $"Contig '{contigId}' has a null sequence.");
            ThrowIfInvalidDepth(coverage, contigId);
        }

        var bins = new List<GenomeBin>();
        if (contigList.Count == 0)
            return bins;

        // Coverage is scaled to [0, 1] for the distance.
        double maxCov = contigList.Max(c => c.Coverage);
        if (maxCov <= 0) maxCov = 1;

        var features = contigList.Select(c => new ContigFeatures(
            GcContent: c.Sequence.CalculateGcFractionFast(),
            Coverage: c.Coverage / maxCov,
            Signature: TetranucleotideZScoreVector(c.Sequence)
        )).ToList();

        var assignments = KMeansCluster(features, Math.Min(numBins, contigList.Count));

        foreach (var cluster in Enumerable.Range(0, contigList.Count).GroupBy(i => assignments[i]))
        {
            var members = cluster.ToList();
            if (members.Sum(i => (double)contigList[i].Sequence.Length) < minBinSize)
                continue;

            bins.Add(CreateGenomeBin(
                bins.Count + 1,
                members.Select(i => contigList[i]).ToList(),
                expectedGenomeSize));
        }

        return bins;
    }

    private static void ThrowIfNotPositive(double value, string name)
    {
        if (!(value > 0))
            throw new ArgumentOutOfRangeException(name, value, "Must be > 0.");
    }

    private static void ThrowIfInvalidDepth(double depth, string contigId)
    {
        if (!(depth >= 0) || double.IsPositiveInfinity(depth))
            throw new ArgumentOutOfRangeException(
                nameof(depth), depth, $"Contig '{contigId}': coverage must be finite and ≥ 0.");
    }

    /// <summary>Summary record of one bin (shared by both binners).</summary>
    private static GenomeBin CreateGenomeBin(
        int number,
        IReadOnlyList<(string ContigId, string Sequence, double Coverage)> members,
        double expectedGenomeSize)
    {
        double totalLength = members.Sum(m => (double)m.Sequence.Length);
        var gcValues = members.Select(m => m.Sequence.CalculateGcFractionFast()).ToList();

        return new GenomeBin(
            BinId: $"bin.{number}",
            ContigIds: members.Select(m => m.ContigId).ToList(),
            TotalLength: totalLength,
            GcContent: gcValues.Average(),
            Coverage: members.Average(m => m.Coverage),
            Completeness: Math.Min(totalLength / expectedGenomeSize * 100, 100),
            // Population SD (the bin's contigs are the whole population); 0.5 is its maximum on [0, 1]
            // (Popoviciu's inequality).
            Contamination: Math.Min(Math.Sqrt(StatisticsHelper.PopulationVariance(gcValues)) / 0.5 * 100, 100),
            PredictedTaxonomy: "");
    }

    private readonly record struct ContigFeatures(
        double GcContent,
        double Coverage,
        double[] Signature);

    private static int[] KMeansCluster(List<ContigFeatures> features, int k, int maxIterations = 50)
    {
        int n = features.Count;

        // -1 = unassigned, so the first assignment step is always followed by a centroid update.
        var assignments = new int[n];
        Array.Fill(assignments, -1);

        // Initialize centroids by spreading across GC-sorted data (deterministic, diverse)
        var sortedIndices = Enumerable.Range(0, n).OrderBy(i => features[i].GcContent).ToList();
        var centroids = new ContigFeatures[k];
        for (int c = 0; c < k; c++)
        {
            centroids[c] = features[sortedIndices[(int)((long)c * n / k)]];
        }

        for (int iter = 0; iter < maxIterations; iter++)
        {
            bool changed = false;

            // Assignment step: assign each point to nearest centroid
            for (int i = 0; i < n; i++)
            {
                double minDist = double.MaxValue;
                int best = 0;
                for (int c = 0; c < k; c++)
                {
                    double dist = CompositeDistance(features[i], centroids[c]);
                    if (dist < minDist)
                    {
                        minDist = dist;
                        best = c;
                    }
                }
                if (assignments[i] != best)
                {
                    assignments[i] = best;
                    changed = true;
                }
            }

            if (!changed)
                break;

            // Update step: recompute centroids
            for (int c = 0; c < k; c++)
            {
                var members = Enumerable.Range(0, n).Where(i => assignments[i] == c).ToList();
                if (members.Count == 0)
                    continue;

                var signature = new double[TetranucleotideAlphabetSize];
                foreach (int i in members)
                    for (int t = 0; t < signature.Length; t++)
                        signature[t] += features[i].Signature[t] / members.Count;

                centroids[c] = new ContigFeatures(
                    members.Average(i => features[i].GcContent),
                    members.Average(i => features[i].Coverage),
                    signature);
            }
        }

        return assignments;
    }

    /// <summary>
    /// GC difference + scaled coverage difference + TETRA signature distance (1 − r)/2 ∈ [0, 1].
    /// </summary>
    private static double CompositeDistance(ContigFeatures a, ContigFeatures b)
        => Math.Abs(a.GcContent - b.GcContent)
           + Math.Abs(a.Coverage - b.Coverage)
           + (1.0 - CorrelationOrZero(a.Signature, b.Signature)) / 2.0;

    #endregion

    #region Functional Profiling

    /// <summary>A characterised reference protein searched by <see cref="PredictFunctionsByAlignment"/>.</summary>
    /// <param name="Id">Reference identifier.</param>
    /// <param name="Sequence">Amino-acid sequence (single-letter codes).</param>
    /// <param name="Function">Function transferred to a query whose best hit is this reference.</param>
    /// <param name="Pathway">Pathway transferred with the function.</param>
    /// <param name="Ko">KEGG orthology number transferred with the function.</param>
    /// <param name="CogCategory">COG functional category of the reference (empty when unknown).</param>
    public readonly record struct FunctionalReference(
        string Id,
        string Sequence,
        string Function,
        string Pathway,
        string Ko,
        string CogCategory = "");

    /// <summary>BLAST+ <c>-evalue</c> default: hits with a larger E-value are not reported.</summary>
    public const double DefaultFunctionalMaxEValue = 10.0;

    /// <summary>
    /// Predicts functional annotations by signature (motif) transfer: every database signature that occurs
    /// exactly (case-insensitively) in the query protein is an ungapped hit, scored with its BLOSUM62
    /// self-score (a signature whose self-score is not positive is never a hit), and the annotation of the hit
    /// with the lowest E-value is transferred. For homology search
    /// against full-length reference proteins use <see cref="PredictFunctionsByAlignment"/>.
    /// </summary>
    /// <remarks>
    /// Bit score S' = (λ·S − ln K) / ln 2; E-value E = K·m·n·e^(−λ·S) = m·n·2^(−S'), with the ungapped
    /// BLOSUM62 λ = 0.3176, K = 0.134 (<see cref="BlastStatistics.Blosum62Ungapped"/>), m the query length and
    /// n the total length of all non-empty database signatures (the database search space, Karlin &amp; Altschul
    /// 1990; NCBI <c>blast_setup.c</c>). No edge-effect length correction is applied: the correction models
    /// local alignments between long sequences and is meaningless for motif-length subjects. Among hits with
    /// equal E-value the first in database enumeration order wins.
    /// </remarks>
    /// <param name="proteins">Query genes as (GeneId, ProteinSequence) pairs (single-letter amino acids).</param>
    /// <param name="functionDatabase">Maps a signature (subsequence) to its (Function, Pathway, KO).</param>
    /// <param name="signatureCogCategories">Optional COG category per signature; empty where not supplied
    /// (a COG category cannot be derived from a function name).</param>
    /// <returns>One best-hit <see cref="FunctionalAnnotation"/> per gene that matched at least one signature.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="proteins"/> or <paramref name="functionDatabase"/> is null.</exception>
    public static IEnumerable<FunctionalAnnotation> PredictFunctions(
        IEnumerable<(string GeneId, string ProteinSequence)> proteins,
        IReadOnlyDictionary<string, (string Function, string Pathway, string Ko)> functionDatabase,
        IReadOnlyDictionary<string, string>? signatureCogCategories = null)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(functionDatabase);

        return Iterate();

        IEnumerable<FunctionalAnnotation> Iterate()
        {
            long databaseLength = functionDatabase.Keys.Sum(k => (long)k.Length);

            foreach (var (geneId, sequence) in proteins)
            {
                if (string.IsNullOrWhiteSpace(sequence))
                    continue;

                string query = SequenceCase.ToUpperAscii(sequence);
                FunctionalAnnotation? best = null;

                foreach (var entry in functionDatabase)
                {
                    string signature = entry.Key;
                    if (string.IsNullOrEmpty(signature)
                        || !query.Contains(SequenceCase.ToUpperAscii(signature), StringComparison.Ordinal))
                        continue;

                    int rawScore = Blosum62SelfScore(signature);
                    if (rawScore <= 0)
                        continue; // not a high-scoring segment (e.g. a run of X): BLAST reports positive scores only

                    double eValue = ExpectedValue(rawScore, sequence.Length, databaseLength);
                    if (best is not null && !(eValue < best.Value.EValue))
                        continue;

                    var (function, pathway, ko) = entry.Value;
                    string cog = signatureCogCategories is not null
                        && signatureCogCategories.TryGetValue(signature, out var category)
                            ? category
                            : string.Empty;
                    best = new FunctionalAnnotation(
                        GeneId: geneId,
                        Function: function,
                        Pathway: pathway,
                        KoNumber: ko,
                        CogCategory: cog,
                        EValue: eValue,
                        BitScore: FunctionalBitScore(rawScore));
                }

                if (best is not null)
                    yield return best.Value;
            }
        }
    }

    /// <summary>
    /// Homology-based function transfer by protein database search: each query is aligned to every reference
    /// with the optimal BLOSUM62 local alignment (gap existence 11, extension 1;
    /// <see cref="ProteinAligner.LocalAlignAffine"/>) and the annotation of the best hit is transferred.
    /// </summary>
    /// <remarks>
    /// <para>Statistics are those of BLAST+ <c>blastp -comp_based_stats 0 -seg no</c>: bit score
    /// (λS − ln K)/ln 2 with the gapped 11/1 λ = 0.267, K = 0.041, and the E-value with Spouge's finite-size
    /// correction scaled to the total database length (<see cref="BlastStatistics.SpougeEValue"/>). The best hit
    /// has the lowest E-value, then the highest score, then the earliest database position.</para>
    /// <para>The search is exhaustive Smith-Waterman (no word seeding), so it also reports hits the BLAST
    /// heuristic can miss. Composition-based score adjustment (the <c>blastp</c> default,
    /// <c>-comp_based_stats 2</c>) and SEG masking are not applied, so for compositionally biased sequences
    /// E-values are smaller than default <c>blastp</c> would report.</para>
    /// </remarks>
    /// <param name="proteins">Query genes as (GeneId, ProteinSequence) pairs.</param>
    /// <param name="database">Reference proteins; entries with an empty sequence are ignored.</param>
    /// <param name="maxEValue">Largest E-value reported (BLAST+ default 10).</param>
    /// <returns>One annotation per gene with a hit of E-value ≤ <paramref name="maxEValue"/>.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="proteins"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If <paramref name="maxEValue"/> is not positive.</exception>
    public static IEnumerable<FunctionalAnnotation> PredictFunctionsByAlignment(
        IEnumerable<(string GeneId, string ProteinSequence)> proteins,
        IReadOnlyList<FunctionalReference> database,
        double maxEValue = DefaultFunctionalMaxEValue)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(database);
        if (!(maxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(maxEValue), maxEValue, "The E-value threshold must be positive.");

        return Iterate();

        IEnumerable<FunctionalAnnotation> Iterate()
        {
            var gapped = BlastStatistics.GetBlosum62GappedParameters();
            var spouge = BlastStatistics.GetBlosum62SpougeParameters();
            var references = database.Where(r => !string.IsNullOrEmpty(r.Sequence)).ToList();
            long databaseLength = references.Sum(r => (long)r.Sequence.Length);

            foreach (var (geneId, sequence) in proteins)
            {
                if (string.IsNullOrWhiteSpace(sequence))
                    continue;

                int bestIndex = -1, bestScore = 0;
                double bestEValue = 0;
                for (int i = 0; i < references.Count; i++)
                {
                    string subject = references[i].Sequence;
                    int score = ProteinAligner.LocalAlignAffine(sequence, subject).Score;
                    if (score <= 0)
                        continue;

                    double eValue = BlastStatistics.SpougeEValue(score, spouge, sequence.Length, subject.Length, databaseLength);
                    if (eValue > maxEValue)
                        continue;

                    if (bestIndex < 0 || eValue < bestEValue || (eValue == bestEValue && score > bestScore))
                    {
                        bestIndex = i;
                        bestScore = score;
                        bestEValue = eValue;
                    }
                }

                if (bestIndex < 0)
                    continue;

                var hit = references[bestIndex];
                yield return new FunctionalAnnotation(
                    GeneId: geneId,
                    Function: hit.Function,
                    Pathway: hit.Pathway,
                    KoNumber: hit.Ko,
                    CogCategory: hit.CogCategory ?? string.Empty,
                    EValue: bestEValue,
                    BitScore: BlastStatistics.BitScore(bestScore, gapped));
            }
        }
    }

    /// <summary>
    /// Ungapped BLOSUM62 raw self-alignment score of a protein segment: Σ s(aᵢ, aᵢ) over the NCBI matrix
    /// (<see cref="ProteinAligner.Score"/>, case-insensitive; B 4, Z 4, X −1, * 1; letters outside the matrix
    /// score as X).
    /// </summary>
    public static int Blosum62SelfScore(string segment)
    {
        if (string.IsNullOrEmpty(segment))
            return 0;

        int score = 0;
        foreach (char residue in segment)
            score += ProteinAligner.Score(residue, residue);

        return score;
    }

    /// <summary>
    /// Bit (normalized) score of a raw ungapped BLOSUM62 alignment score: S' = (λ·S − ln K) / ln 2.
    /// </summary>
    public static double FunctionalBitScore(double rawScore)
        => BlastStatistics.BitScore(rawScore, BlastStatistics.Blosum62Ungapped);

    /// <summary>
    /// Karlin-Altschul E-value of an ungapped BLOSUM62 alignment with raw score <paramref name="rawScore"/>
    /// over a search space of size m·n: E = K·m·n·e^(−λ·S), without edge-effect length correction
    /// (for the corrected form see <see cref="BlastStatistics.EValue"/>).
    /// </summary>
    /// <param name="rawScore">Raw alignment score S.</param>
    /// <param name="queryLength">Query length m.</param>
    /// <param name="subjectLength">Subject (or total database) length n.</param>
    public static double ExpectedValue(double rawScore, int queryLength, int subjectLength)
        => ExpectedValue(rawScore, queryLength, (long)subjectLength);

    /// <inheritdoc cref="ExpectedValue(double, int, int)"/>
    public static double ExpectedValue(double rawScore, int queryLength, long subjectLength)
        => BlastStatistics.Blosum62Ungapped.K * queryLength * subjectLength
           * Math.Exp(-BlastStatistics.Blosum62Ungapped.Lambda * rawScore);

    /// <summary>
    /// Pathway over-representation analysis (ORA): the one-sided hypergeometric (Fisher exact) test of every pathway,
    /// with adjusted p-values (Benjamini-Hochberg unless
    /// <see cref="PathwayEnrichmentOptions.PAdjustMethod"/> says otherwise) and Storey q-values. For each pathway P(X ≥ x) = Σ_{i=x}^{min(n,M)} C(M,i)·C(N−M, n−i) / C(N, n),
    /// where N = background size, M = pathway members in the background, n = query genes in the background, x = overlap
    /// (Boyle et al. 2004, Bioinformatics 20:3710).
    /// </summary>
    /// <remarks>
    /// Query genes and pathway members outside the background are discarded, as in GO::TermFinder, clusterProfiler
    /// <c>enricher</c>, GOATOOLS and GSEApy. Gene ids are compared ordinally (case-sensitive).
    /// </remarks>
    /// <param name="queryGenes">The gene set of interest (e.g. predicted/differential genes).</param>
    /// <param name="pathwayDatabase">Maps pathway id → its member genes.</param>
    /// <param name="backgroundGenes">
    /// The background gene universe. If null or empty, the union of all pathway members (the annotated genes) is used.
    /// </param>
    /// <param name="options">Size limits, background restriction and correction family; null for the defaults.</param>
    /// <returns>One <see cref="PathwayEnrichment"/> per pathway within the size limits, ascending by p-value
    /// (ties in database order).</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="queryGenes"/> or <paramref name="pathwayDatabase"/> is null.</exception>
    public static IReadOnlyList<PathwayEnrichment> FindPathwayEnrichment(
        IEnumerable<string> queryGenes,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>> pathwayDatabase,
        IEnumerable<string>? backgroundGenes = null,
        PathwayEnrichmentOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(queryGenes);
        ArgumentNullException.ThrowIfNull(pathwayDatabase);
        options ??= new PathwayEnrichmentOptions();

        var background = backgroundGenes is not null
            ? new HashSet<string>(backgroundGenes, StringComparer.Ordinal)
            : new HashSet<string>(StringComparer.Ordinal);
        bool supplied = background.Count > 0;
        if (!supplied || options.RestrictBackgroundToAnnotated)
        {
            var annotated = new HashSet<string>(pathwayDatabase.Values.SelectMany(m => m), StringComparer.Ordinal);
            if (supplied)
                background.IntersectWith(annotated);
            else
                background = annotated;
        }

        var query = new HashSet<string>(queryGenes, StringComparer.Ordinal);
        query.IntersectWith(background);

        int n = query.Count;            // sample size (interesting genes)
        int bigN = background.Count;    // population size (background)

        var results = new List<PathwayEnrichment>(pathwayDatabase.Count);
        foreach (var (pathwayId, rawMembers) in pathwayDatabase)
        {
            var members = new HashSet<string>(rawMembers, StringComparer.Ordinal);
            members.IntersectWith(background);

            int bigM = members.Count;   // successes in population (pathway size)
            if (bigM < options.MinPathwaySize || bigM > options.MaxPathwaySize)
                continue;
            int x = query.Count(members.Contains);   // observed successes in sample (overlap)

            results.Add(new PathwayEnrichment(pathwayId, x, bigM, n, bigN, HypergeometricUpperTail(x, bigN, bigM, n)));
        }

        var tested = Enumerable.Range(0, results.Count)
            .Where(i => options.CorrectOverAllPathways || results[i].Overlap > 0)
            .ToList();
        var pValues = tested.Select(i => results[i].PValue).ToList();
        var adjusted = StatisticsHelper.AdjustPValues(pValues, options.PAdjustMethod);
        var qValues = PathwayQValues(pValues, options.Pi0Method);
        for (int i = 0; i < results.Count; i++)
            results[i] = results[i] with { QValue = 1.0 };
        for (int k = 0; k < tested.Count; k++)
            results[tested[k]] = results[tested[k]] with { AdjustedPValue = adjusted[k], QValue = qValues[k] };

        return results.OrderBy(r => r.PValue).ToList();
    }

    // enrichit calculate_qvalue / qvalue::qvalue: all NaN where qvalue stops with an error.
    private static double[] PathwayQValues(List<double> pValues, PathwayPi0Method method)
    {
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown pi0 method.");
        if (pValues.Count == 0 || pValues.All(p => p == 0))
            return new double[pValues.Count];
        if (pValues.All(p => p == 1))
            return pValues.ToArray();

        const double fixedLambda = 0.05, largestLambda = 0.95;
        if (pValues.Max() < (method == PathwayPi0Method.FixedLambda ? fixedLambda : largestLambda))
            return Enumerable.Repeat(double.NaN, pValues.Count).ToArray();

        double pi0;
        switch (method)
        {
            case PathwayPi0Method.FixedLambda:
                pi0 = StatisticsHelper.StoreyPi0AtLambda(pValues, fixedLambda);
                break;
            case PathwayPi0Method.Bootstrap:
                pi0 = StatisticsHelper.StoreyPi0Bootstrap(pValues);
                break;
            default:
                try { pi0 = StatisticsHelper.StoreyPi0(pValues); }
                catch (InvalidOperationException) { pi0 = 1.0; } // qvalue 2.15: estimate <= 0 is replaced by 1
                break;
        }
        return StatisticsHelper.StoreyQValues(pValues, pi0);
    }

    /// <summary>
    /// Right-tail hypergeometric probability P(X ≥ x) for drawing <paramref name="n"/> items without replacement
    /// from a population of <paramref name="bigN"/> containing <paramref name="bigM"/> successes:
    /// P(X ≥ x) = Σ_{i=x}^{min(n,M)} C(M,i)·C(N−M, n−i) / C(N, n). Equals
    /// <c>scipy.stats.hypergeom.sf(x−1, M=bigN, n=bigM, N=n)</c> (note that SciPy's <c>M</c> is the population size) and R
    /// <c>phyper(x−1, bigM, bigN−bigM, n, lower.tail=FALSE)</c>. P is 1 when x is not above the smallest possible count
    /// (in particular x ≤ 0) and 0 when x exceeds min(n, M) (in particular x ≥ 1 with M = 0 or n = 0).
    /// Delegates to <see cref="StatisticsHelper.HypergeometricUpperTail"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative, or <paramref name="bigM"/> or
    /// <paramref name="n"/> exceeds <paramref name="bigN"/>.</exception>
    public static double HypergeometricUpperTail(int x, int bigN, int bigM, int n)
        => StatisticsHelper.HypergeometricUpperTail(x, bigN, bigM, n);

    /// <summary>
    /// Calculates functional diversity metrics.
    /// </summary>
    public static (double FunctionalRichness, double FunctionalDiversity, IReadOnlyDictionary<string, int> PathwayCounts)
        CalculateFunctionalDiversity(IEnumerable<FunctionalAnnotation> annotations)
    {
        var annotList = annotations.ToList();

        var pathwayCounts = annotList
            .Where(a => !string.IsNullOrEmpty(a.Pathway))
            .GroupBy(a => a.Pathway)
            .ToDictionary(g => g.Key, g => g.Count());

        var functionCounts = annotList
            .Where(a => !string.IsNullOrEmpty(a.Function))
            .GroupBy(a => a.Function)
            .ToDictionary(g => g.Key, g => g.Count());

        double richness = functionCounts.Count;

        // Shannon diversity of functions (natural log).
        double diversity = functionCounts.Count == 0
            ? 0
            : StatisticsHelper.ShannonIndex(functionCounts.Values.ToList());

        return (richness, diversity, pathwayCounts);
    }

    #endregion

    #region Sample Comparison

    /// <summary>One taxon of a two-condition differential-abundance analysis.</summary>
    /// <param name="Taxon">Taxon identifier.</param>
    /// <param name="Log2FoldChange">
    /// log2(mean2/mean1): +∞ / −∞ when the taxon is absent from condition 1 / condition 2, 0 when absent from both.
    /// </param>
    /// <param name="PValue">Welch t-test two-sided p-value (R <c>t.test</c>).</param>
    /// <param name="AdjustedPValue">Benjamini–Hochberg adjusted p-value over all taxa (R <c>p.adjust(p, "BH")</c>).</param>
    /// <param name="Significant">The chosen p-value is below the threshold and |log2FC| &gt; 1.</param>
    public readonly record struct DifferentialTaxon(
        string Taxon,
        double Log2FoldChange,
        double PValue,
        double AdjustedPValue,
        bool Significant);

    /// <summary>
    /// Performs differential abundance analysis between two conditions: per taxon the log2 ratio of the mean
    /// abundances and the Welch t-test p-value. Projection of <see cref="AnalyzeDifferentialAbundance"/> with
    /// significance on the unadjusted p-value; <c>FoldChange</c> is log2(mean2/mean1).
    /// </summary>
    /// <exception cref="ArgumentNullException">A condition or a sample is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static IEnumerable<(string Taxon, double FoldChange, double PValue, bool Significant)>
        DifferentialAbundance(
            IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
            IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
            double pValueThreshold = 0.05)
        => AnalyzeDifferentialAbundance(condition1Samples, condition2Samples, pValueThreshold)
            .Select(t => (t.Taxon, t.Log2FoldChange, t.PValue, t.Significant));

    /// <summary>
    /// Differential abundance between two conditions over the union of taxon names (ordinal; a taxon absent from a
    /// sample has abundance 0): log2(mean2/mean1), the Welch (1947) t-test p-value of R <c>t.test</c>
    /// (<see cref="StatisticsHelper.WelchTTestPValueOrLimit"/>: 1 with fewer than two samples in a condition; for
    /// essentially constant data 1 for equal and 0 for different means) and its Benjamini–Hochberg adjustment over
    /// all taxa. Abundances are tested as supplied (no normalization).
    /// </summary>
    /// <param name="condition1Samples">Taxon abundances of each sample of condition 1.</param>
    /// <param name="condition2Samples">Taxon abundances of each sample of condition 2.</param>
    /// <param name="pValueThreshold">A significant taxon has a p-value below this and |log2FC| &gt; 1.</param>
    /// <param name="useAdjustedPValue">Judge significance on the adjusted p-value (false-discovery-rate control).</param>
    /// <returns>One entry per taxon; empty when a condition has no sample.</returns>
    /// <exception cref="ArgumentNullException">A condition or a sample is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static IReadOnlyList<DifferentialTaxon> AnalyzeDifferentialAbundance(
        IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
        IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
        double pValueThreshold = 0.05,
        bool useAdjustedPValue = false)
        => AnalyzeDifferentialAbundance(condition1Samples, condition2Samples, TestAlternative.TwoSided,
            pValueThreshold, useAdjustedPValue);

    /// <summary>
    /// <see cref="AnalyzeDifferentialAbundance(IEnumerable{IReadOnlyDictionary{string, double}}, IEnumerable{IReadOnlyDictionary{string, double}}, double, bool)"/>
    /// with a chosen alternative of the Welch test (R <c>t.test(condition1, condition2, alternative=…)</c>):
    /// <see cref="TestAlternative.Greater"/> asks whether the mean is higher in condition 1,
    /// <see cref="TestAlternative.Less"/> whether it is higher in condition 2 (log2FC is log2(mean2/mean1) in all cases).
    /// </summary>
    /// <exception cref="ArgumentNullException">A condition or a sample is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is invalid or the alternative undefined.</exception>
    public static IReadOnlyList<DifferentialTaxon> AnalyzeDifferentialAbundance(
        IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
        IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
        TestAlternative alternative,
        double pValueThreshold = 0.05,
        bool useAdjustedPValue = false)
    {
        ArgumentNullException.ThrowIfNull(condition1Samples);
        ArgumentNullException.ThrowIfNull(condition2Samples);
        if (!Enum.IsDefined(alternative))
            throw new ArgumentOutOfRangeException(nameof(alternative), alternative, "Unknown alternative.");
        var c1 = condition1Samples.ToList();
        var c2 = condition2Samples.ToList();

        if (c1.Count == 0 || c2.Count == 0)
            return Array.Empty<DifferentialTaxon>();

        var (taxa, values) = AlignProfiles(c1.Concat(c2).ToList());

        var tests = new List<(double Log2FoldChange, double PValue)>(taxa.Count);
        foreach (var vector in values)
        {
            var values1 = new ArraySegment<double>(vector, 0, c1.Count);
            var values2 = new ArraySegment<double>(vector, c1.Count, c2.Count);
            double mean1 = StatisticsHelper.RMean(values1);
            double mean2 = StatisticsHelper.RMean(values2);
            double log2FoldChange = mean1 == 0 && mean2 == 0 ? 0.0 : Math.Log2(mean2) - Math.Log2(mean1);
            tests.Add((log2FoldChange, StatisticsHelper.WelchTTestPValueOrLimit(values1, values2, alternative)));
        }

        var adjusted = StatisticsHelper.BenjaminiHochbergAdjust(tests.Select(t => t.PValue).ToList());

        return taxa.Select((taxon, i) =>
        {
            var (log2FoldChange, pValue) = tests[i];
            double judged = useAdjustedPValue ? adjusted[i] : pValue;
            bool significant = judged < pValueThreshold && Math.Abs(log2FoldChange) > 1;
            return new DifferentialTaxon(taxon, log2FoldChange, pValue, adjusted[i], significant);
        }).ToList();
    }

    // Union of the taxon names (ordinal, in order of first appearance) and, per taxon, its abundance in every
    // profile (0 when absent).
    private static (List<string> Taxa, List<double[]> Values) AlignProfiles(
        IReadOnlyList<IReadOnlyDictionary<string, double>> profiles)
    {
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var taxa = new List<string>();
        var values = new List<double[]>();
        for (int s = 0; s < profiles.Count; s++)
        {
            var profile = profiles[s] ?? throw new ArgumentNullException(nameof(profiles), "A profile is null.");
            foreach (var (name, value) in profile)
            {
                if (!double.IsFinite(value) || value < 0)
                    throw new ArgumentOutOfRangeException(nameof(profiles), value,
                        $"Abundance of '{name}' must be finite and non-negative.");
                if (index.TryAdd(name, taxa.Count))
                {
                    taxa.Add(name);
                    values.Add(new double[profiles.Count]);
                }
                values[index[name]][s] = value;
            }
        }
        return (taxa, values);
    }

    #endregion

    #region Significant Taxa Detection (Mann–Whitney U)

    /// <summary>
    /// Result of a single taxon's two-group differential-abundance test.
    /// </summary>
    /// <param name="Taxon">Taxon identifier.</param>
    /// <param name="U">The larger of U1 and U2.</param>
    /// <param name="Z">Normal-approximation score (see <see cref="MannWhitneyResult"/>).</param>
    /// <param name="PValue">p-value of the requested alternative (two-sided by default), exact or asymptotic.</param>
    /// <param name="Significant">The judged p-value (raw by default) is below <c>pThreshold</c>.</param>
    public readonly record struct SignificantTaxon(
        string Taxon,
        double U,
        double Z,
        double PValue,
        bool Significant)
    {
        /// <summary>Benjamini–Hochberg adjusted p-value over all tested taxa.</summary>
        public double AdjustedPValue { get; init; }
    }

    /// <summary>
    /// Result of the Mann–Whitney U (Wilcoxon rank-sum) test.
    /// </summary>
    /// <param name="U1">U statistic for <c>group1</c>: <c>R1 − n1(n1+1)/2</c>.</param>
    /// <param name="U2">U statistic for <c>group2</c>: <c>n1·n2 − U1</c>.</param>
    /// <param name="Z">Normal-approximation score of the larger U, floored at 0 (informational when exact).</param>
    /// <param name="PValue">Two-sided p-value in [0,1].</param>
    public readonly record struct MannWhitneyResult(double U1, double U2, double Z, double PValue);

    /// <summary>
    /// Two-sided Mann–Whitney U (Wilcoxon rank-sum) test of two independent samples with midranks for ties
    /// (Mann &amp; Whitney 1947), as <c>scipy.stats.mannwhitneyu</c>. Delegates to
    /// <see cref="StatisticsHelper.MannWhitneyUTest"/>: by default the exact distribution when the smaller sample
    /// has at most 8 values and there are no ties, otherwise the tie-corrected normal approximation.
    /// </summary>
    /// <param name="group1">First sample's observations (e.g., abundances). Non-empty, no NaN.</param>
    /// <param name="group2">Second sample's observations. Non-empty, no NaN.</param>
    /// <param name="useContinuityCorrection">Continuity correction of the normal approximation (default true).</param>
    /// <param name="method">Exact, asymptotic or SciPy's automatic choice (default).</param>
    /// <exception cref="ArgumentNullException">A group is null.</exception>
    /// <exception cref="ArgumentException">A group is empty or holds NaN.</exception>
    public static MannWhitneyResult MannWhitneyU(
        IReadOnlyList<double> group1,
        IReadOnlyList<double> group2,
        bool useContinuityCorrection = true,
        StatisticsHelper.RankTestMethod method = StatisticsHelper.RankTestMethod.Auto)
    {
        ArgumentNullException.ThrowIfNull(group1);
        ArgumentNullException.ThrowIfNull(group2);
        var r = StatisticsHelper.MannWhitneyUTest(group1, group2, method, useContinuityCorrection);
        return new MannWhitneyResult(r.U1, r.U2, Math.Abs(r.Z), r.PValue);
    }

    /// <summary>
    /// Mann–Whitney U test with a chosen alternative about <paramref name="group1"/> relative to
    /// <paramref name="group2"/> (<c>scipy.stats.mannwhitneyu(group1, group2, alternative=…)</c>).
    /// </summary>
    /// <returns>U1, U2 and the p-value. For a one-sided alternative Z is the signed score of U1 with that
    /// alternative's continuity correction; for two-sided the result is that of the two-sided overload.</returns>
    /// <exception cref="ArgumentNullException">A group is null.</exception>
    /// <exception cref="ArgumentException">A group is empty or holds NaN.</exception>
    public static MannWhitneyResult MannWhitneyU(
        IReadOnlyList<double> group1,
        IReadOnlyList<double> group2,
        TestAlternative alternative,
        bool useContinuityCorrection = true,
        StatisticsHelper.RankTestMethod method = StatisticsHelper.RankTestMethod.Auto)
    {
        ArgumentNullException.ThrowIfNull(group1);
        ArgumentNullException.ThrowIfNull(group2);
        var r = StatisticsHelper.MannWhitneyUTest(group1, group2, alternative, method, useContinuityCorrection);
        double z = alternative == TestAlternative.TwoSided ? Math.Abs(r.Z) : r.Z;
        return new MannWhitneyResult(r.U1, r.U2, z, r.PValue);
    }

    /// <summary>
    /// Identifies taxa whose abundances differ between two sample groups with a per-taxon
    /// <c>MannWhitneyU</c> test (Xia &amp; Sun 2017) and reports the Benjamini–Hochberg adjusted p-value
    /// over all taxa, as QIIME <c>group_significance.py</c> reports <c>FDR_P</c> beside <c>P</c>.
    /// </summary>
    /// <param name="profiles">Per-sample taxon→abundance maps (names ordinal). A taxon absent in a profile is 0.</param>
    /// <param name="groups">Group label (1 or 2) for each profile, aligned by index with <paramref name="profiles"/>.</param>
    /// <param name="pThreshold">Significance threshold.</param>
    /// <param name="useContinuityCorrection">Passed to <c>MannWhitneyU</c> (default true).</param>
    /// <param name="method">Passed to <c>MannWhitneyU</c>.</param>
    /// <param name="useAdjustedPValue">Judge significance on the adjusted p-value instead of the raw one.</param>
    /// <returns>One <see cref="SignificantTaxon"/> per taxon observed in any profile, ordered by ascending p-value.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="profiles"/>, a profile or <paramref name="groups"/> is null.</exception>
    /// <exception cref="ArgumentException">Counts mismatch, fewer than two groups present, or a profile lacks a 1/2 label.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is negative, NaN or infinite.</exception>
    public static IReadOnlyList<SignificantTaxon> FindSignificantTaxa(
        IReadOnlyList<IReadOnlyDictionary<string, double>> profiles,
        IReadOnlyList<int> groups,
        double pThreshold = 0.05,
        bool useContinuityCorrection = true,
        StatisticsHelper.RankTestMethod method = StatisticsHelper.RankTestMethod.Auto,
        bool useAdjustedPValue = false)
        => FindSignificantTaxa(profiles, groups, TestAlternative.TwoSided, pThreshold, useContinuityCorrection,
            method, useAdjustedPValue);

    /// <summary>
    /// <see cref="FindSignificantTaxa(IReadOnlyList{IReadOnlyDictionary{string, double}}, IReadOnlyList{int}, double, bool, StatisticsHelper.RankTestMethod, bool)"/>
    /// with a chosen alternative about group 1 relative to group 2: <see cref="TestAlternative.Greater"/> tests for
    /// taxa more abundant in group 1, <see cref="TestAlternative.Less"/> for taxa more abundant in group 2.
    /// <see cref="SignificantTaxon.U"/> stays the larger of U1 and U2; a one-sided Z is the signed score of U1.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="profiles"/>, a profile or <paramref name="groups"/> is null.</exception>
    /// <exception cref="ArgumentException">Counts mismatch, fewer than two groups present, or a profile lacks a 1/2 label.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance is invalid or the alternative undefined.</exception>
    public static IReadOnlyList<SignificantTaxon> FindSignificantTaxa(
        IReadOnlyList<IReadOnlyDictionary<string, double>> profiles,
        IReadOnlyList<int> groups,
        TestAlternative alternative,
        double pThreshold = 0.05,
        bool useContinuityCorrection = true,
        StatisticsHelper.RankTestMethod method = StatisticsHelper.RankTestMethod.Auto,
        bool useAdjustedPValue = false)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        ArgumentNullException.ThrowIfNull(groups);
        if (!Enum.IsDefined(alternative))
            throw new ArgumentOutOfRangeException(nameof(alternative), alternative, "Unknown alternative.");
        if (profiles.Count != groups.Count)
            throw new ArgumentException("profiles and groups must have the same length.");
        if (profiles.Count == 0)
            return Array.Empty<SignificantTaxon>();

        var group1Indices = new List<int>();
        var group2Indices = new List<int>();
        for (int i = 0; i < groups.Count; i++)
        {
            if (groups[i] == 1) group1Indices.Add(i);
            else if (groups[i] == 2) group2Indices.Add(i);
            else throw new ArgumentException($"Group label at index {i} must be 1 or 2.");
        }

        if (group1Indices.Count == 0 || group2Indices.Count == 0)
            throw new ArgumentException("Both group 1 and group 2 must contain at least one profile.");

        var (taxa, values) = AlignProfiles(profiles);

        var tests = new List<MannWhitneyResult>(taxa.Count);
        foreach (var vector in values)
        {
            var g1 = group1Indices.Select(i => vector[i]).ToList();
            var g2 = group2Indices.Select(i => vector[i]).ToList();
            tests.Add(MannWhitneyU(g1, g2, alternative, useContinuityCorrection, method));
        }

        var adjusted = StatisticsHelper.BenjaminiHochbergAdjust(tests.Select(t => t.PValue).ToList());

        var results = taxa.Select((taxon, i) =>
        {
            var mw = tests[i];
            double judged = useAdjustedPValue ? adjusted[i] : mw.PValue;
            return new SignificantTaxon(taxon, Math.Max(mw.U1, mw.U2), mw.Z, mw.PValue, judged < pThreshold)
            {
                AdjustedPValue = adjusted[i]
            };
        }).ToList();

        // Deterministic ordering: ascending p-value, then taxon name for stable ties.
        results.Sort((x, y) =>
        {
            int cmp = x.PValue.CompareTo(y.PValue);
            return cmp != 0 ? cmp : string.CompareOrdinal(x.Taxon, y.Taxon);
        });
        return results;
    }

    #endregion

    #region CheckM-style marker-gene completeness / contamination (opt-in; META-BIN-001)

    /// <summary>
    /// A collocated single-copy marker set <c>s</c> — one of the marker sets <c>M</c> over which
    /// CheckM averages completeness and contamination (Parks et al. 2015). The marker IDs are
    /// opaque identifiers (e.g. Pfam accessions) keyed against a per-bin marker-count map.
    /// </summary>
    /// <param name="MarkerIds">The marker identifiers in this collocated set (set <c>s</c>).</param>
    public readonly record struct MarkerSet(IReadOnlyList<string> MarkerIds);

    /// <summary>
    /// CheckM-style marker-gene quality of a bin: completeness and contamination (percentages),
    /// computed from collocated single-copy marker sets per Parks et al. (2015).
    /// </summary>
    /// <param name="Completeness">Completeness in % (0–100).</param>
    /// <param name="Contamination">Contamination in % (≥ 0; can exceed 100 with heavy duplication).</param>
    /// <param name="MarkerSetCount">Number of collocated marker sets |M| used.</param>
    /// <param name="MarkerCount">Total number of markers across all sets.</param>
    /// <param name="MarkersPresent">Distinct markers found at least once.</param>
    public readonly record struct BinMarkerQuality(
        double Completeness,
        double Contamination,
        int MarkerSetCount,
        int MarkerCount,
        int MarkersPresent)
    {
        /// <summary>
        /// CheckM strain heterogeneity in % (see <see cref="CalculateStrainHeterogeneity"/>): 0 when no marker is multi-copy;
        /// <c>null</c> when only copy numbers were given (no sequences to compare).
        /// </summary>
        public double? StrainHeterogeneity { get; init; }
    }

    /// <summary>
    /// A loaded single-copy marker HMM: a Plan7 profile plus its marker identifier and the
    /// per-sequence bit-score threshold used to call the marker present.
    /// </summary>
    /// <param name="MarkerId">Marker identifier (e.g. Pfam accession "PF00318").</param>
    /// <param name="Hmm">The parsed Plan7 profile HMM.</param>
    /// <param name="BitScoreThreshold">
    /// Per-sequence bit-score cutoff of a hit (the Pfam GA1 gathering threshold); NaN for a profile without
    /// cutoff lines, which is then judged by E-value and coverage (see <see cref="DetectMarkers"/>).
    /// </param>
    public readonly record struct MarkerHmm(string MarkerId, Plan7ProfileHmm Hmm, double BitScoreThreshold);

    // CheckM hit criteria (checkm/defaultValues.py): E_VAL, LENGTH (profiles without cutoffs) and
    // PSEUDOGENE_LENGTH (minimum aligned fraction of the model for any hit).
    private const double MarkerMaxEValue = 1e-10;
    private const double MarkerMinCoverage = 0.7;
    private const double MarkerMinPseudogeneCoverage = 0.3;

    // The bundled CC0 universal single-copy ribosomal-protein marker HMMs (see Resources/README.md).
    // Each is treated as its own singleton collocated marker set in the default set (ribosomal
    // proteins of distinct families are not collocated as one operon-set here — see algorithm doc).
    // Provenance: EMBL-EBI InterPro Pfam HMM API, 2026-06-25; licence CC0 (public domain).
    private static readonly (string Resource, string MarkerId)[] BundledRibosomalMarkers =
    {
        ("PF00318_Ribosomal_S2.hmm",  "PF00318"),
        ("PF00177_Ribosomal_S7.hmm",  "PF00177"),
        ("PF00410_Ribosomal_S8.hmm",  "PF00410"),
        ("PF00380_Ribosomal_S9.hmm",  "PF00380"),
        ("PF00338_Ribosomal_S10.hmm", "PF00338"),
        ("PF00411_Ribosomal_S11.hmm", "PF00411"),
        ("PF00203_Ribosomal_S19.hmm", "PF00203"),
        ("PF00687_Ribosomal_L1.hmm",  "PF00687"),
        ("PF00297_Ribosomal_L3.hmm",  "PF00297"),
    };

    // The Pfam-defined members of the GTDB bac120 (Bacteria) domain-level universal single-copy
    // marker set (Parks et al. 2018 Nat Biotechnol 36:996; GTDB-Tk bac120.marker_info). bac120 is
    // 120 markers (6 Pfam + 114 TIGRFAM); only the 6 Pfam markers are CC0 and bundled. The 114
    // TIGRFAM-defined markers (CC BY-SA 4.0) are NOT bundled — supply them via LoadMarkerHmms.
    // Provenance + licence: see Resources/README.md.
    private static readonly (string Resource, string MarkerId)[] BundledBacterialPfamMarkers =
    {
        ("PF00380_Ribosomal_S9.hmm", "PF00380"),
        ("PF00410_Ribosomal_S8.hmm", "PF00410"),
        ("PF00466_Ribosomal_L10.hmm", "PF00466"),
        ("PF01025_GrpE.hmm",          "PF01025"),
        ("PF02576_DUF150.hmm",        "PF02576"),
        ("PF03726_PNPase.hmm",        "PF03726"),
    };

    // The Pfam-defined members of the GTDB ar122 (Archaea) domain-level universal single-copy
    // marker set (Parks et al. 2018; GTDB-Tk ar122.marker_info). ar122 is 122 markers (35 Pfam +
    // 87 TIGRFAM); only the 35 Pfam markers are CC0 and bundled. The 87 TIGRFAM-defined markers
    // (CC BY-SA 4.0) are NOT bundled — supply them via LoadMarkerHmms. See Resources/README.md.
    private static readonly (string Resource, string MarkerId)[] BundledArchaealPfamMarkers =
    {
        ("PF00368_HMGCoA_red.hmm",      "PF00368"),
        ("PF00410_Ribosomal_S8.hmm",    "PF00410"),
        ("PF00466_Ribosomal_L10.hmm",   "PF00466"),
        ("PF00687_Ribosomal_L1.hmm",    "PF00687"),
        ("PF00827_Ribosomal_L15e.hmm",  "PF00827"),
        ("PF00900_Ribosomal_S4e.hmm",   "PF00900"),
        ("PF01000_RNA_pol_A_bac.hmm",   "PF01000"),
        ("PF01015_Ribosomal_S3Ae.hmm",  "PF01015"),
        ("PF01090_Ribosomal_S19e.hmm",  "PF01090"),
        ("PF01092_Ribosomal_S6e.hmm",   "PF01092"),
        ("PF01157_Ribosomal_L21e.hmm",  "PF01157"),
        ("PF01191_RNA_pol_Rpb5_C.hmm",  "PF01191"),
        ("PF01194_RNA_pol_N.hmm",       "PF01194"),
        ("PF01198_Ribosomal_L31e.hmm",  "PF01198"),
        ("PF01200_Ribosomal_S28e.hmm",  "PF01200"),
        ("PF01269_Fibrillarin.hmm",     "PF01269"),
        ("PF01280_Ribosomal_L19e.hmm",  "PF01280"),
        ("PF01282_Ribosomal_S24e.hmm",  "PF01282"),
        ("PF01496_V_ATPase_I.hmm",      "PF01496"),
        ("PF01655_Ribosomal_L32e.hmm",  "PF01655"),
        ("PF01798_Nop.hmm",             "PF01798"),
        ("PF01864_DUF46.hmm",           "PF01864"),
        ("PF01866_Diphthamide_syn.hmm", "PF01866"),
        ("PF01868_UPF0086.hmm",         "PF01868"),
        ("PF01984_dsDNA_bind.hmm",      "PF01984"),
        ("PF01990_ATPsynt_F.hmm",       "PF01990"),
        ("PF02006_DUF137.hmm",          "PF02006"),
        ("PF02978_SRP_SPB.hmm",         "PF02978"),
        ("PF03874_RNA_pol_Rpb4.hmm",    "PF03874"),
        ("PF04019_DUF359.hmm",          "PF04019"),
        ("PF04104_DNA_primase_lrg.hmm", "PF04104"),
        ("PF04919_DUF655.hmm",          "PF04919"),
        ("PF07541_EIF_2_alpha.hmm",     "PF07541"),
        ("PF13656_RNA_pol_L_2.hmm",     "PF13656"),
        ("PF13685_FeADH_2.hmm",         "PF13685"),
    };

    /// <summary>
    /// Computes CheckM-style genome completeness and contamination from collocated single-copy
    /// marker SETS and a per-marker copy-count map, using the exact CheckM formula
    /// (Parks et al. 2015, <i>Genome Res</i> 25:1043; reference implementation
    /// <c>MarkerSet.genomeCheck</c>).
    /// </summary>
    /// <remarks>
    /// <para>
    /// Let <c>M</c> be the set of collocated marker sets and <c>G_M</c> the markers identified in
    /// the genome. For each set <c>s ∈ M</c>:
    /// </para>
    /// <list type="bullet">
    /// <item><description><c>present_s = |s ∩ G_M|</c> — markers in <c>s</c> found ≥ 1 time.</description></item>
    /// <item><description><c>multiCopy_s = Σ_{g ∈ s} C_g</c>, where <c>C_g = N − 1</c> for a marker
    /// found <c>N ≥ 1</c> times and <c>0</c> for a missing marker.</description></item>
    /// </list>
    /// <para>
    /// Completeness = <c>100 · (1/|M|) · Σ_{s∈M} present_s/|s|</c>;
    /// Contamination = <c>100 · (1/|M|) · Σ_{s∈M} multiCopy_s/|s|</c>.
    /// </para>
    /// </remarks>
    /// <param name="markerSets">The collocated marker sets <c>M</c>. Empty sets are ignored; a repeated id within a set
    /// counts once (CheckM's marker sets are sets).</param>
    /// <param name="markerCounts">
    /// Map from marker id to the number of copies found in the bin. Missing keys (or values ≤ 0)
    /// are treated as absent.
    /// </param>
    /// <returns>The completeness/contamination percentages and marker tallies.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinMarkerQuality EstimateBinQualityFromMarkerCounts(
        IEnumerable<MarkerSet> markerSets,
        IReadOnlyDictionary<string, int> markerCounts)
        => EstimateBinQualityFromMarkerCounts(markerSets, markerCounts, individualMarkers: false);

    /// <summary>
    /// <see cref="EstimateBinQualityFromMarkerCounts(IEnumerable{MarkerSet}, IReadOnlyDictionary{string, int})"/> with
    /// CheckM's <c>--individual_markers</c> option: when <paramref name="individualMarkers"/> is true the collocation sets
    /// are not averaged; completeness = <c>100 · present / N</c> and contamination = <c>100 · Σ (N_g − 1) / N</c>, where
    /// the sums run over the distinct markers and <c>N</c> is the total size of the sets
    /// (<c>markerSets.py</c> <c>genomeCheck</c>).
    /// </summary>
    /// <param name="markerSets">The collocated marker sets <c>M</c>.</param>
    /// <param name="markerCounts">Map from marker id to the number of copies found.</param>
    /// <param name="individualMarkers">Score markers individually instead of by collocated set.</param>
    /// <returns>The completeness/contamination percentages and marker tallies.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinMarkerQuality EstimateBinQualityFromMarkerCounts(
        IEnumerable<MarkerSet> markerSets,
        IReadOnlyDictionary<string, int> markerCounts,
        bool individualMarkers)
    {
        ArgumentNullException.ThrowIfNull(markerSets);
        ArgumentNullException.ThrowIfNull(markerCounts);

        // Domain-level CheckM only — no per-lineage refinement / reference genome tree. Strict mode
        // throws; Moderate/Permissive allow this coarser-but-correct estimate. (The sequence-based entry points
        // delegate here, so this single guard covers them.)
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("META-BIN-001");

        double comp = 0.0;
        double cont = 0.0;
        int usedSets = 0;
        int totalMarkers = 0;
        var markers = new HashSet<string>(StringComparer.Ordinal);

        int Copies(string marker) => markerCounts.TryGetValue(marker, out var c) && c > 0 ? c : 0;

        foreach (var set in markerSets)
        {
            if (set.MarkerIds is null || set.MarkerIds.Count == 0)
                continue; // empty marker set contributes nothing and would divide by zero

            var ids = set.MarkerIds.Distinct(StringComparer.Ordinal).ToList();
            int present = 0;
            int multiCopy = 0;
            foreach (var marker in ids)
            {
                markers.Add(marker);
                int count = Copies(marker);
                if (count >= 1)
                    present++;                       // C_g counted once toward |s ∩ G_M|
                if (count > 1)
                    multiCopy += count - 1;           // C_g = N - 1 for a duplicated marker
            }

            comp += (double)present / ids.Count;
            cont += (double)multiCopy / ids.Count;
            usedSets++;
            totalMarkers += ids.Count;
        }

        // |M| = 0 ⇒ no information; completeness and contamination are both 0 (avoid div-by-zero).
        double completeness = 0.0, contamination = 0.0;
        if (usedSets > 0)
        {
            if (individualMarkers)
            {
                completeness = 100.0 * markers.Count(m => Copies(m) > 0) / totalMarkers;
                contamination = 100.0 * markers.Sum(m => (long)Math.Max(Copies(m) - 1, 0)) / totalMarkers;
            }
            else
            {
                completeness = 100.0 * comp / usedSets;
                contamination = 100.0 * cont / usedSets;
            }
        }

        return new BinMarkerQuality(
            Completeness: completeness,
            Contamination: contamination,
            MarkerSetCount: usedSets,
            MarkerCount: totalMarkers,
            MarkersPresent: markers.Count(m => Copies(m) > 0));
    }

    /// <summary>
    /// Counts, for each marker HMM, how many of a bin's predicted proteins it detects — i.e. the copy number of
    /// that marker in the bin. Hits are those of <see cref="FindMarkerGeneHits"/> without gene names (so hits on
    /// adjacent genes are not merged; use <see cref="DetectMarkersInGenes"/> for that).
    /// </summary>
    /// <param name="proteins">The bin's predicted protein sequences (single-letter amino acids).</param>
    /// <param name="markerHmms">The single-copy marker HMMs (calibrated, i.e. with <c>STATS LOCAL</c> lines).</param>
    /// <returns>Map from marker id to the number of proteins detected as that marker.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    /// <exception cref="InvalidOperationException">A profile is not calibrated.</exception>
    public static IReadOnlyDictionary<string, int> DetectMarkers(
        IEnumerable<string> proteins,
        IEnumerable<MarkerHmm> markerHmms)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(markerHmms);

        return CountHits(SearchMarkers(UnnamedGenes(proteins), markerHmms.ToList(), UnnamedOptions));
    }

    // The domain value of the cutoff line that gave the sequence threshold (CheckM's order first); none for an
    // overridden threshold.
    private static double DomainCutoff(Plan7ProfileHmm hmm, double sequenceCutoff)
    {
        foreach (var cutoff in new[] { DefaultMarkerCutoff(hmm), hmm.GatheringCutoff, hmm.TrustedCutoff, hmm.NoiseCutoff })
        {
            if (cutoff is { } c && c.Sequence == sequenceCutoff)
                return c.Domain;
        }

        return double.NegativeInfinity;
    }

    /// <summary>CheckM's default cutoff of a profile: NC for TIGRFAM models, else GA, TC, NC.</summary>
    private static Plan7ProfileHmm.BitCutoff? DefaultMarkerCutoff(Plan7ProfileHmm hmm)
        => hmm.Accession.Contains("TIGR", StringComparison.Ordinal) && hmm.NoiseCutoff is { } tigr
            ? tigr
            : hmm.GatheringCutoff ?? hmm.TrustedCutoff ?? hmm.NoiseCutoff;

    private static double DefaultMarkerThreshold(Plan7ProfileHmm hmm)
        => DefaultMarkerCutoff(hmm)?.Sequence ?? double.NaN;

    /// <summary>
    /// Detects single-copy markers in a bin's proteins with <see cref="DetectMarkers"/> and computes
    /// CheckM-style completeness, contamination and strain heterogeneity (Parks et al. 2015) over the supplied collocated
    /// marker sets. Opt-in; the TNF/proxy <see cref="BinContigs"/> path and its defaults are unchanged.
    /// </summary>
    /// <param name="proteins">The bin's predicted protein sequences.</param>
    /// <param name="markerSets">The collocated marker sets <c>M</c> (ids must match the HMM marker ids).</param>
    /// <param name="markerHmms">The marker HMMs used to detect the markers.</param>
    /// <returns>The bin's completeness/contamination quality.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinMarkerQuality EstimateBinQualityFromMarkers(
        IEnumerable<string> proteins,
        IEnumerable<MarkerSet> markerSets,
        IEnumerable<MarkerHmm> markerHmms)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(markerSets);
        ArgumentNullException.ThrowIfNull(markerHmms);

        return EstimateFromSearch(UnnamedGenes(proteins), markerSets.ToList(), markerHmms.ToList(),
            UnnamedOptions, DefaultAaiStrainThreshold).Quality;
    }

    /// <summary>
    /// Loads the bundled CC0 universal single-copy ribosomal-protein marker HMMs (9 Pfam families:
    /// S2, S7, S8, S9, S10, S11, S19, L1, L3). Each marker's bit-score gate is its Pfam GA1
    /// gathering threshold.
    /// </summary>
    /// <remarks>
    /// This is a SMALL universal set, not CheckM's full lineage-specific marker DB. For lineage-
    /// specific marker sets + tree-based placement, supply your own marker HMMs via
    /// <see cref="LoadMarkerHmms(IEnumerable{System.IO.TextReader}, System.Collections.Generic.IReadOnlyDictionary{string, double})"/>.
    /// Provenance + CC0 licence: see <c>Resources/README.md</c>.
    /// </remarks>
    /// <returns>The bundled marker HMMs.</returns>
    public static IReadOnlyList<MarkerHmm> LoadBundledRibosomalMarkerHmms()
        => LoadEmbeddedMarkerHmms(BundledRibosomalMarkers);

    /// <summary>
    /// Loads the bundled Pfam-defined markers of the GTDB <c>bac120</c> Bacteria domain-level
    /// universal single-copy marker set (Parks et al. 2018, <i>Nat Biotechnol</i> 36:996; GTDB-Tk).
    /// bac120 has 120 markers (6 Pfam + 114 TIGRFAM); these are the 6 CC0 Pfam markers
    /// (PF00380, PF00410, PF00466, PF01025, PF02576, PF03726).
    /// </summary>
    /// <remarks>
    /// The 114 TIGRFAM-defined bac120 markers are licensed CC BY-SA 4.0 (not public domain) and are
    /// NOT bundled; supply them via
    /// <see cref="LoadMarkerHmms(IEnumerable{System.IO.TextReader}, System.Collections.Generic.IReadOnlyDictionary{string, double})"/>.
    /// Each marker's bit-score gate is its Pfam GA1 gathering threshold. Provenance + CC0 licence:
    /// see <c>Resources/README.md</c>.
    /// </remarks>
    /// <returns>The 6 bundled bac120 Pfam marker HMMs.</returns>
    public static IReadOnlyList<MarkerHmm> LoadBundledBacterialMarkerHmms()
        => LoadEmbeddedMarkerHmms(BundledBacterialPfamMarkers);

    /// <summary>
    /// Loads the bundled Pfam-defined markers of the GTDB <c>ar122</c> Archaea domain-level
    /// universal single-copy marker set (Parks et al. 2018, <i>Nat Biotechnol</i> 36:996; GTDB-Tk).
    /// ar122 has 122 markers (35 Pfam + 87 TIGRFAM); these are the 35 CC0 Pfam markers.
    /// </summary>
    /// <remarks>
    /// The 87 TIGRFAM-defined ar122 markers are licensed CC BY-SA 4.0 (not public domain) and are
    /// NOT bundled; supply them via
    /// <see cref="LoadMarkerHmms(IEnumerable{System.IO.TextReader}, System.Collections.Generic.IReadOnlyDictionary{string, double})"/>.
    /// Each marker's bit-score gate is its Pfam GA1 gathering threshold. Provenance + CC0 licence:
    /// see <c>Resources/README.md</c>.
    /// </remarks>
    /// <returns>The 35 bundled ar122 Pfam marker HMMs.</returns>
    public static IReadOnlyList<MarkerHmm> LoadBundledArchaealMarkerHmms()
        => LoadEmbeddedMarkerHmms(BundledArchaealPfamMarkers);

    // Shared loader for an embedded-resource marker table: parses each profile with the Plan7
    // engine and gates on its Pfam GA1 gathering threshold.
    private static IReadOnlyList<MarkerHmm> LoadEmbeddedMarkerHmms(
        (string Resource, string MarkerId)[] markers)
    {
        var result = new List<MarkerHmm>(markers.Length);
        var asm = typeof(MetagenomicsAnalyzer).Assembly;
        foreach (var (resource, markerId) in markers)
        {
            string resourceName = $"Seqeron.Genomics.Metagenomics.Resources.{resource}";
            using var stream = asm.GetManifestResourceStream(resourceName)
                ?? throw new InvalidOperationException($"Embedded marker HMM not found: {resourceName}");
            using var reader = new System.IO.StreamReader(stream);
            var hmm = Plan7ProfileHmm.Parse(reader);
            double threshold = DefaultMarkerThreshold(hmm);
            result.Add(new MarkerHmm(markerId, hmm, threshold));
        }
        return result;
    }

    /// <summary>
    /// Builds the default marker SETS for the bundled universal ribosomal markers: one singleton
    /// collocated set per Pfam family (these distinct ribosomal families are scored independently;
    /// CheckM's operon-based collocation grouping requires the full lineage DB — see algorithm doc).
    /// </summary>
    /// <returns>One singleton <see cref="MarkerSet"/> per bundled marker id.</returns>
    public static IReadOnlyList<MarkerSet> BundledRibosomalMarkerSets()
        => BundledRibosomalMarkers
            .Select(m => new MarkerSet(new[] { m.MarkerId }))
            .ToList();

    /// <summary>
    /// Builds the default marker SETS for the bundled bac120 Bacteria Pfam markers: one singleton
    /// collocated set per Pfam family. CheckM's operon-based collocation grouping requires the full
    /// lineage DB — see the algorithm doc — so each universal family is scored independently here.
    /// </summary>
    /// <returns>One singleton <see cref="MarkerSet"/> per bundled bac120 Pfam marker id (6 sets).</returns>
    public static IReadOnlyList<MarkerSet> BundledBacterialMarkerSets()
        => BundledBacterialPfamMarkers
            .Select(m => new MarkerSet(new[] { m.MarkerId }))
            .ToList();

    /// <summary>
    /// Builds the default marker SETS for the bundled ar122 Archaea Pfam markers: one singleton
    /// collocated set per Pfam family. CheckM's operon-based collocation grouping requires the full
    /// lineage DB — see the algorithm doc — so each universal family is scored independently here.
    /// </summary>
    /// <returns>One singleton <see cref="MarkerSet"/> per bundled ar122 Pfam marker id (35 sets).</returns>
    public static IReadOnlyList<MarkerSet> BundledArchaealMarkerSets()
        => BundledArchaealPfamMarkers
            .Select(m => new MarkerSet(new[] { m.MarkerId }))
            .ToList();

    /// <summary>
    /// Caller-supplied marker-HMM loader: parses HMMER3/f ASCII profiles from the given readers
    /// (e.g. lineage-specific Pfam/TIGRFAM marker HMMs from the full CheckM data) into
    /// <see cref="MarkerHmm"/> entries keyed by each profile's accession (falling back to its name).
    /// Lets users with the full CheckM marker database supply their own markers.
    /// </summary>
    /// <param name="hmmReaders">Readers over HMMER3/f ASCII <c>.hmm</c> profiles.</param>
    /// <param name="bitScoreThresholds">
    /// Optional per-marker-id sequence bit-score cutoffs. When absent for a marker, CheckM's choice is used: NC1 for
    /// a TIGRFAM profile, else GA1, TC1, NC1; NaN (E-value and coverage rule) for a profile without cutoffs.
    /// </param>
    /// <returns>The loaded marker HMMs, in reader order.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="hmmReaders"/> is null.</exception>
    public static IReadOnlyList<MarkerHmm> LoadMarkerHmms(
        IEnumerable<System.IO.TextReader> hmmReaders,
        IReadOnlyDictionary<string, double>? bitScoreThresholds = null)
    {
        ArgumentNullException.ThrowIfNull(hmmReaders);

        var result = new List<MarkerHmm>();
        foreach (var reader in hmmReaders)
        {
            var hmm = Plan7ProfileHmm.Parse(reader);
            string markerId = !string.IsNullOrEmpty(hmm.Accession) ? hmm.Accession : hmm.Name;
            double threshold =
                bitScoreThresholds is not null && bitScoreThresholds.TryGetValue(markerId, out var t)
                    ? t
                    : DefaultMarkerThreshold(hmm);
            result.Add(new MarkerHmm(markerId, hmm, threshold));
        }
        return result;
    }

    #endregion
}
