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
        int ClassifiedReads);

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
    /// Represents a binned contig (MAG - Metagenome Assembled Genome).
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
    /// <paramref name="PValue"/> is the right-tail hypergeometric probability
    /// P(X ≥ Overlap): the chance of seeing at least this many query genes in the
    /// pathway by random sampling from the background.
    /// </summary>
    public readonly record struct PathwayEnrichment(
        string Pathway,
        int Overlap,
        int PathwaySize,
        int QuerySize,
        int BackgroundSize,
        double PValue);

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

    private const string AcgtAlphabet = "ACGT";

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
        int k = 31)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(kmerDatabase);
        ArgumentNullException.ThrowIfNull(taxonomy);
        if (k <= 0) throw new ArgumentOutOfRangeException(nameof(k), k, "k must be positive.");

        return Iterate();

        IEnumerable<TaxonomicClassification> Iterate()
        {
            foreach (var (id, sequence) in reads)
                yield return ClassifyRead(id, sequence, kmerDatabase, taxonomy, k);
        }
    }

    private static TaxonomicClassification ClassifyRead(
        string id,
        string sequence,
        IReadOnlyDictionary<string, int> kmerDatabase,
        TaxonomyTree taxonomy,
        int k)
    {
        // Collect per-taxon k-mer hit counts (the leaf weights of the classification tree) and Q.
        var hitCounts = new Dictionary<int, int>();
        int totalKmers = 0; // Q = non-ambiguous k-mers queried

        if (!string.IsNullOrEmpty(sequence) && sequence.Length >= k)
        {
            string seq = sequence.ToUpperInvariant();
            for (int i = 0; i <= seq.Length - k; i++)
            {
                string kmer = seq.Substring(i, k);
                if (!IsAcgtOnly(kmer))
                    continue; // skip ambiguous k-mers (not counted in Q)

                totalKmers++;
                string canonical = GetCanonicalKmer(kmer);
                if (kmerDatabase.TryGetValue(canonical, out int taxon) && taxonomy.Contains(taxon))
                {
                    hitCounts.TryGetValue(taxon, out int c);
                    hitCounts[taxon] = c + 1;
                }
            }
        }

        if (hitCounts.Count == 0)
            return BuildResult(id, taxonomy.Root, 0, 0, totalKmers, taxonomy);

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
        int assigned = bestLeaves.Count == 1 ? bestLeaves[0] : taxonomy.Lca(bestLeaves);

        // C = k-mers mapped to any taxon in the clade rooted at the assigned label.
        int cladeKmers = 0;
        foreach (var (taxon, weight) in hitCounts)
            if (taxonomy.IsAncestorOf(assigned, taxon))
                cladeKmers += weight;

        return BuildResult(id, assigned, bestScore, cladeKmers, totalKmers, taxonomy);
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
    /// The <c>Kingdom</c> slot holds the top-level (Kraken report code "D") taxon: NCBI
    /// <c>superkingdom</c> and its 2025 rename <c>domain</c> (kraken2 <c>src/reports.cc</c> maps both to
    /// "D"); a <c>kingdom</c>-ranked node is used only when the lineage has no D-level node. The walk
    /// is leaf→root and later (root-ward) writes win, so a D-level node always overrides a kingdom node.
    /// </summary>
    private static Dictionary<string, string> ExtractRankLineage(int taxonId, TaxonomyTree taxonomy)
    {
        var result = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        foreach (int node in taxonomy.GetPathToRoot(taxonId))
        {
            var n = taxonomy.GetNode(node);
            string rank = (n.Rank ?? "").ToLowerInvariant();
            switch (rank)
            {
                case "kingdom":
                case "domain":
                case "superkingdom":
                    result["kingdom"] = n.Name; break;
                case "phylum":
                case "class":
                case "order":
                case "family":
                case "genus":
                case "species":
                    result[rank] = n.Name; break;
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

            string seq = sequence.ToUpperInvariant();
            for (int i = 0; i <= seq.Length - k; i++)
            {
                string kmer = seq.Substring(i, k);
                if (!IsAcgtOnly(kmer))
                    continue;

                string canonical = GetCanonicalKmer(kmer);
                if (database.TryGetValue(canonical, out int existing))
                    database[canonical] = taxonomy.Lca(existing, taxonId); // collapse to LCA
                else
                    database[canonical] = taxonId;
            }
        }

        return database;
    }

    private static bool IsAcgtOnly(string kmer)
    {
        foreach (char c in kmer)
            if (AcgtAlphabet.IndexOf(c) < 0)
                return false;
        return true;
    }

    private static string GetCanonicalKmer(string kmer)
    {
        string revComp = DnaSequence.GetReverseComplementString(kmer);
        return string.Compare(kmer, revComp, StringComparison.Ordinal) <= 0 ? kmer : revComp;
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
    /// higher rank (empty value at a lower rank) are not redistributed, so lower-rank maps may sum to
    /// less than 1 — the same clade-rooted semantics as a Kraken report, but normalised by classified
    /// rather than total reads.</para>
    /// <para>Diversity is computed on the species-level count table only (reads with a species), by the
    /// same helpers as <see cref="CalculateAlphaDiversity"/>; the helpers renormalise, so
    /// pᵢ = cᵢ / Σ<sub>species</sub> c. Values match scikit-bio <c>shannon</c> (natural log) and
    /// <c>dominance</c> on those counts.</para>
    /// <para>Limitation: taxa are keyed by name within each rank, so homonymous taxa at the same rank
    /// (e.g. the genus name <i>Bacillus</i>, used for both a bacterial and a stick-insect genus) are merged. The
    /// class / order / family ranks carried by <see cref="TaxonomicClassification"/> are not profiled.</para>
    /// </remarks>
    public static TaxonomicProfile GenerateTaxonomicProfile(
        IEnumerable<TaxonomicClassification> classifications)
    {
        var classList = classifications.ToList();
        int totalReads = classList.Count;
        var classified = classList.Where(c => c.Kingdom != "Unclassified" && !string.IsNullOrEmpty(c.Kingdom)).ToList();
        int classifiedReads = classified.Count;

        var kingdomCounts = new Dictionary<string, int>();
        var phylumCounts = new Dictionary<string, int>();
        var genusCounts = new Dictionary<string, int>();
        var speciesCounts = new Dictionary<string, int>();

        foreach (var c in classified)
        {
            IncrementCount(kingdomCounts, c.Kingdom);
            IncrementCount(phylumCounts, c.Phylum);
            IncrementCount(genusCounts, c.Genus);
            IncrementCount(speciesCounts, c.Species);
        }

        double total = classifiedReads > 0 ? classifiedReads : 1;

        var kingdomAbundance = kingdomCounts.ToDictionary(kv => kv.Key, kv => kv.Value / total);
        var phylumAbundance = phylumCounts.Where(kv => !string.IsNullOrEmpty(kv.Key))
            .ToDictionary(kv => kv.Key, kv => kv.Value / total);
        var genusAbundance = genusCounts.Where(kv => !string.IsNullOrEmpty(kv.Key))
            .ToDictionary(kv => kv.Key, kv => kv.Value / total);
        var speciesAbundance = speciesCounts.Where(kv => !string.IsNullOrEmpty(kv.Key))
            .ToDictionary(kv => kv.Key, kv => kv.Value / total);

        double shannon = CalculateShannonIndex(speciesAbundance.Values);
        double simpson = CalculateSimpsonIndex(speciesAbundance.Values);

        return new TaxonomicProfile(
            KingdomAbundance: kingdomAbundance,
            PhylumAbundance: phylumAbundance,
            GenusAbundance: genusAbundance,
            SpeciesAbundance: speciesAbundance,
            ShannonDiversity: shannon,
            SimpsonDiversity: simpson,
            TotalReads: totalReads,
            ClassifiedReads: classifiedReads);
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
    /// <para>Non-positive (and NaN) abundances are ignored; the rest are renormalised, so counts or
    /// proportions give the same Shannon (natural log), Simpson concentration λ = Σpᵢ² (scikit-bio
    /// <c>dominance</c>, not <c>simpson</c> = 1 − λ), inverse Simpson 1/λ and Pielou J = H/ln S
    /// (0 by convention when S ≤ 1; scikit-bio returns NaN).</para>
    /// <para>Chao1 is the classic estimator of Chao (1984) Eq. 6, S_obs + F₁²/(2F₂), switching to the
    /// bias-corrected S_obs + F₁(F₁−1)/(2(F₂+1)) (Chao 1987; EstimateS) when F₁ = 0 or F₂ = 0 —
    /// identical to scikit-bio <c>chao1(counts, bias_corrected=False)</c> (scikit-bio's default is
    /// <c>bias_corrected=True</c>). F₁/F₂ require integer counts: when any positive abundance is
    /// non-integer (e.g. relative abundances), singletons/doubletons are undefined and
    /// <see cref="AlphaDiversity.Chao1Estimate"/> is reported as S_obs (no unseen-richness correction).</para>
    /// </remarks>
    public static AlphaDiversity CalculateAlphaDiversity(IReadOnlyDictionary<string, double> abundances)
    {
        if (abundances == null || abundances.Count == 0)
            return new AlphaDiversity(0, 0, 0, 0, 0, 0);

        var values = abundances.Values.Where(v => v > 0).ToList();
        int observedSpecies = values.Count;

        if (observedSpecies == 0)
            return new AlphaDiversity(0, 0, 0, 0, 0, 0);

        double shannon = CalculateShannonIndex(values);
        double simpson = CalculateSimpsonIndex(values);
        double inverseSimpson = simpson > 0 ? 1 / simpson : 0;

        // Chao1 estimator — Chao (1984)
        double chao1 = CalculateChao1(values, observedSpecies);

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
    /// Chao1 richness estimator — Chao (1984) Eq. 6 (scikit-bio <c>chao1(bias_corrected=False)</c>).
    /// S_Chao1 = S_obs + f1²/(2·f2) when f1 > 0 and f2 > 0;
    /// S_Chao1 = S_obs + f1·(f1−1)/(2·(f2+1)) otherwise (bias-corrected, Chao 1987), i.e.
    /// S_obs + f1·(f1−1)/2 when f2 = 0 and S_obs when f1 = 0.
    /// Arithmetic is done in double: f1² overflows Int32 for f1 &gt; 46340.
    /// f1 = singletons (species with count = 1), f2 = doubletons (count = 2).
    /// Requires integer count data; for proportional data, returns S_obs.
    /// </summary>
    private static double CalculateChao1(List<double> values, int observedSpecies)
    {
        const double intTolerance = 1e-9;
        bool isCountData = values.All(v => Math.Abs(v - Math.Round(v)) < intTolerance);
        if (!isCountData)
            return observedSpecies;

        int f1 = values.Count(v => Math.Abs(v - 1.0) < intTolerance);
        int f2 = values.Count(v => Math.Abs(v - 2.0) < intTolerance);

        if (f1 == 0)
            return observedSpecies;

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
                if (!double.IsFinite(value) || value < 0)
                    throw new ArgumentOutOfRangeException(parameterName, value,
                        $"Abundance of '{name}' must be finite and non-negative.");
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
    /// As in TETRA, the sequence is first extended by its reverse complement so the signature is
    /// strand-symmetric; counts are taken over overlapping words on the extended strand. A
    /// tetranucleotide whose denominator N(n2n3)=0 or whose variance ≤0 receives z=0 (no evidence
    /// of over-/under-representation). The 256-component z-score vectors of two sequences are then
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
    /// Because of the reverse-complement extension, an input of ≥2 usable ACGT bases already yields
    /// a ≥4-nt extended strand on which tetranucleotides can be counted; null, empty, or single-base
    /// input produces an all-zero 256-entry map. (Very short inputs may still be all-zero where every
    /// count is 1, since the Schbath variance then vanishes — see the z=0 fallback below.)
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
    /// Appends the reverse complement to the upper-cased sequence (TETRA strand-symmetric extension).
    /// Every non-ACGT symbol becomes <c>N</c> and keeps its position, so no word is formed across a gap or
    /// an ambiguous base.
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

        return forward + DnaSequence.GetReverseComplementString(forward);
    }

    /// <summary>All 256 ACGT tetranucleotides in lexicographic order.</summary>
    private static readonly string[] Tetranucleotides =
        (from a in "ACGT"
         from b in "ACGT"
         from c in "ACGT"
         from d in "ACGT"
         select new string(new[] { a, b, c, d })).ToArray();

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

                    double eValue = ExpectedValue(rawScore, sequence.Length, checked((int)databaseLength));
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
        => BlastStatistics.Blosum62Ungapped.K * queryLength * subjectLength
           * Math.Exp(-BlastStatistics.Blosum62Ungapped.Lambda * rawScore);

    /// <summary>
    /// Pathway over-representation (enrichment) analysis using the hypergeometric test.
    /// For each pathway, computes the right-tail probability of observing at least as many
    /// query genes in the pathway as were observed, by random sampling from the background:
    /// P(X ≥ x) = 1 − Σ_{i=0}^{x−1} C(M,i)·C(N−M, n−i) / C(N, n), where N = background size,
    /// M = pathway size, n = query size, x = overlap. Source: PNNL Proteomics Data Analysis
    /// §8.2 Over-Representation Analysis.
    /// </summary>
    /// <param name="queryGenes">The gene set of interest (e.g. predicted/differential genes).</param>
    /// <param name="pathwayDatabase">Maps pathway id → its member genes.</param>
    /// <param name="backgroundGenes">
    /// The background gene universe. If null or empty, the union of all pathway members is
    /// used as the background.
    /// </param>
    /// <returns>One <see cref="PathwayEnrichment"/> per pathway, ascending by p-value.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="queryGenes"/> or <paramref name="pathwayDatabase"/> is null.</exception>
    public static IReadOnlyList<PathwayEnrichment> FindPathwayEnrichment(
        IEnumerable<string> queryGenes,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>> pathwayDatabase,
        IEnumerable<string>? backgroundGenes = null)
    {
        ArgumentNullException.ThrowIfNull(queryGenes);
        ArgumentNullException.ThrowIfNull(pathwayDatabase);

        var query = new HashSet<string>(queryGenes, StringComparer.Ordinal);

        var background = backgroundGenes is not null
            ? new HashSet<string>(backgroundGenes, StringComparer.Ordinal)
            : new HashSet<string>(StringComparer.Ordinal);
        if (background.Count == 0)
        {
            foreach (var members in pathwayDatabase.Values)
                foreach (var gene in members)
                    background.Add(gene);
        }
        // The query is part of the universe being sampled from.
        background.UnionWith(query);

        int n = query.Count;            // sample size (interesting genes)
        int bigN = background.Count;    // population size (background)

        var results = new List<PathwayEnrichment>(pathwayDatabase.Count);
        foreach (var (pathwayId, rawMembers) in pathwayDatabase)
        {
            // Count pathway members and overlap relative to the background universe.
            var members = new HashSet<string>(rawMembers, StringComparer.Ordinal);
            members.IntersectWith(background);

            int bigM = members.Count;   // successes in population (pathway size)
            int x = 0;                  // observed successes in sample (overlap)
            foreach (var gene in query)
                if (members.Contains(gene)) x++;

            double pValue = HypergeometricUpperTail(x, bigN, bigM, n);
            results.Add(new PathwayEnrichment(pathwayId, x, bigM, n, bigN, pValue));
        }

        results.Sort((a, b) => a.PValue.CompareTo(b.PValue));
        return results;
    }

    /// <summary>
    /// Right-tail hypergeometric probability P(X ≥ x) for drawing <paramref name="n"/> items
    /// from a population of <paramref name="bigN"/> containing <paramref name="bigM"/> successes:
    /// P(X ≥ x) = Σ_{i=x}^{min(n,M)} C(M,i)·C(N−M, n−i) / C(N, n). Degenerate inputs
    /// (x, M, n or N ≤ 0) give 1; the value is computed by
    /// <see cref="StatisticsHelper.HypergeometricUpperTail"/>.
    /// Source: PNNL ORA §8.2; Boyle et al. (2004), Bioinformatics 20(18):3710-3715.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="bigM"/> or <paramref name="n"/> exceeds <paramref name="bigN"/>.</exception>
    public static double HypergeometricUpperTail(int x, int bigN, int bigM, int n)
    {
        // Degenerate / empty-sum cases: no over-representation possible ⇒ p = 1.
        if (x <= 0 || bigM <= 0 || n <= 0 || bigN <= 0)
            return 1.0;

        return StatisticsHelper.HypergeometricUpperTail(x, bigN, bigM, n);
    }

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

    #region Antibiotic Resistance Gene Detection

    // ResFinder-style acquired-resistance-gene detection thresholds.
    // ResFinder reports the best-matching database gene found by a sequence search and
    // applies a percent-identity (%ID) cutoff and a coverage (length) cutoff.
    // Zankari et al. (2012) JAC 67(11):2640-2644: the web service default %ID is 100% and
    // is user-selectable; a gene must "cover at least 2/5 of the length of the resistance
    // gene in the database". The 90% identity / 60% coverage pair is the documented
    // ResFinder web-service operating point (Zankari et al. 2017, JAC 72(10):2764-2768).
    // Source URLs recorded in docs/Evidence/META-RESIST-001-Evidence.md.

    /// <summary>Default minimum percent identity (0–1) for calling a resistance gene present.</summary>
    public const double DefaultResistanceIdentityThreshold = 0.90;   // ResFinder web service default %ID.

    /// <summary>Default minimum coverage (0–1) of the reference gene length.</summary>
    public const double DefaultResistanceCoverageThreshold = 0.60;   // ResFinder min coverage (Zankari 2012/2017).

    /// <summary>
    /// A detected antibiotic-resistance gene: the best-matching reference gene for a contig
    /// that meets the identity and coverage thresholds.
    /// </summary>
    /// <param name="ContigId">Identifier of the query contig/gene that was searched.</param>
    /// <param name="ResistanceGene">Name of the matched reference resistance gene.</param>
    /// <param name="AntibioticClass">Antibiotic class conferred by the matched gene.</param>
    /// <param name="PercentIdentity">
    /// BLAST-style percent identity (0–1): identical positions divided by the gapless
    /// alignment length of the best ungapped match.
    /// </param>
    /// <param name="Coverage">
    /// Fraction (0–1) of the reference gene length spanned by the best ungapped match.
    /// </param>
    public readonly record struct ResistanceHit(
        string ContigId,
        string ResistanceGene,
        string AntibioticClass,
        double PercentIdentity,
        double Coverage);

    /// <summary>
    /// Detects acquired antibiotic-resistance genes in assembled contigs against a
    /// caller-supplied reference database, following the ResFinder methodology: for each
    /// reference gene the best ungapped alignment to the contig is located, percent identity
    /// and reference coverage are computed, and the reference gene is reported only when it
    /// passes both thresholds. For each contig the single best-matching reference gene is
    /// reported (highest identity, ties broken by higher coverage), mirroring ResFinder's
    /// "best-matching gene" output.
    /// </summary>
    /// <param name="contigs">Assembled contigs (id + nucleotide sequence) to screen.</param>
    /// <param name="referenceGenes">
    /// Reference resistance genes (id, full nucleotide sequence, gene name, antibiotic class).
    /// The caller supplies the curated database (e.g. ResFinder/CARD); no gene list is hard-coded.
    /// </param>
    /// <param name="identityThreshold">Minimum percent identity (0–1). Defaults to the ResFinder web-service value.</param>
    /// <param name="coverageThreshold">Minimum reference coverage (0–1). Defaults to the ResFinder value.</param>
    /// <returns>One <see cref="ResistanceHit"/> per contig that has a passing best match.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="contigs"/> or <paramref name="referenceGenes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1].</exception>
    public static IEnumerable<ResistanceHit> FindAntibioticResistanceGenes(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        IEnumerable<(string GeneId, string Sequence, string Name, string AntibioticClass)> referenceGenes,
        double identityThreshold = DefaultResistanceIdentityThreshold,
        double coverageThreshold = DefaultResistanceCoverageThreshold)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(referenceGenes);
        if (identityThreshold < 0.0 || identityThreshold > 1.0)
            throw new ArgumentOutOfRangeException(nameof(identityThreshold), identityThreshold, "Identity threshold must be in [0, 1].");
        if (coverageThreshold < 0.0 || coverageThreshold > 1.0)
            throw new ArgumentOutOfRangeException(nameof(coverageThreshold), coverageThreshold, "Coverage threshold must be in [0, 1].");

        var refList = referenceGenes
            .Where(r => !string.IsNullOrEmpty(r.Sequence))
            .ToList();

        return Iterate();

        IEnumerable<ResistanceHit> Iterate()
        {
            foreach (var (contigId, sequence) in contigs)
            {
                if (string.IsNullOrEmpty(sequence))
                    continue;

                ResistanceHit? best = null;

                foreach (var reference in refList)
                {
                    var (identity, coverage) = BestUngappedMatch(sequence, reference.Sequence);

                    // ResFinder: report only matches passing both the %ID and coverage cutoffs.
                    if (identity < identityThreshold || coverage < coverageThreshold)
                        continue;

                    var candidate = new ResistanceHit(
                        ContigId: contigId,
                        ResistanceGene: reference.Name,
                        AntibioticClass: reference.AntibioticClass,
                        PercentIdentity: identity,
                        Coverage: coverage);

                    // Best-matching gene: highest identity, ties broken by greater coverage.
                    if (best is null
                        || candidate.PercentIdentity > best.Value.PercentIdentity
                        || (candidate.PercentIdentity == best.Value.PercentIdentity
                            && candidate.Coverage > best.Value.Coverage))
                    {
                        best = candidate;
                    }
                }

                if (best is not null)
                    yield return best.Value;
            }
        }
    }

    /// <summary>
    /// Finds the best ungapped (gapless) alignment of <paramref name="reference"/> within
    /// <paramref name="contig"/> and returns its BLAST-style percent identity and reference
    /// coverage. The reference is slid across the contig at every offset (including offsets
    /// where it overhangs an end, so partially assembled genes on a contig edge are scored);
    /// for each offset identical positions are counted over the overlapping window. The
    /// returned identity = identical positions / window length (gaps are not introduced, so
    /// the gapless alignment length equals the overlap length); coverage = window length /
    /// reference length. The offset maximizing identical positions is chosen; on an equal
    /// match count the higher-identity (shorter) window is preferred so the alignment is never
    /// padded with flanking mismatches (a padded window would lower identity and could spuriously
    /// fail the identity threshold even when a perfect HSP exists).
    /// </summary>
    private static (double Identity, double Coverage) BestUngappedMatch(string contig, string reference)
    {
        int n = contig.Length;
        int m = reference.Length;
        int bestMatches = 0;
        int bestWindow = 0;

        // Offsets from -(m-1) (reference overhangs the left end) to (n-1) (overhangs the right end).
        for (int offset = -(m - 1); offset <= n - 1; offset++)
        {
            int start = Math.Max(0, offset);
            int end = Math.Min(n, offset + m);     // exclusive on the contig
            int window = end - start;
            if (window <= 0)
                continue;

            int matches = 0;
            for (int i = 0; i < window; i++)
            {
                // contig[start + i] aligns to reference[(start - offset) + i]
                if (contig[start + i] == reference[start - offset + i])
                    matches++;
            }

            // Prefer the window with the most identical positions; on an equal match count
            // favour the shorter (higher-identity) window so the chosen alignment is not padded
            // with mismatching flanks. bestWindow == 0 marks the unset state.
            if (matches > bestMatches
                || (matches == bestMatches && bestWindow != 0 && window < bestWindow))
            {
                bestMatches = matches;
                bestWindow = window;
            }
        }

        if (bestWindow == 0)
            return (0.0, 0.0);

        double identity = (double)bestMatches / bestWindow;   // identical positions / gapless alignment length
        double coverage = (double)bestWindow / m;             // fraction of reference gene length covered
        return (identity, coverage);
    }

    /// <summary>
    /// Searches for antibiotic resistance genes.
    /// </summary>
    public static IEnumerable<(string GeneId, string ResistanceGene, string AntibioticClass, double Identity)>
        FindResistanceGenes(
            IEnumerable<(string GeneId, string Sequence)> genes,
            IReadOnlyDictionary<string, (string Name, string AntibioticClass)> resistanceDatabase)
    {
        foreach (var (geneId, sequence) in genes)
        {
            if (string.IsNullOrEmpty(sequence))
                continue;

            foreach (var entry in resistanceDatabase)
            {
                string targetMotif = entry.Key;
                var (name, antibioticClass) = entry.Value;

                // Simple containment check (real implementation would use alignment)
                if (sequence.Contains(targetMotif))
                {
                    double identity = (double)targetMotif.Length / sequence.Length;
                    yield return (geneId, name, antibioticClass, identity);
                }
            }
        }
    }

    #endregion

    #region Sample Comparison

    /// <summary>
    /// Performs differential abundance analysis between two conditions.
    /// </summary>
    public static IEnumerable<(string Taxon, double FoldChange, double PValue, bool Significant)>
        DifferentialAbundance(
            IEnumerable<IReadOnlyDictionary<string, double>> condition1Samples,
            IEnumerable<IReadOnlyDictionary<string, double>> condition2Samples,
            double pValueThreshold = 0.05)
    {
        var c1List = condition1Samples.ToList();
        var c2List = condition2Samples.ToList();

        if (c1List.Count == 0 || c2List.Count == 0)
            yield break;

        var allTaxa = c1List.SelectMany(s => s.Keys)
            .Union(c2List.SelectMany(s => s.Keys))
            .Distinct();

        foreach (var taxon in allTaxa)
        {
            var values1 = c1List.Select(s => s.GetValueOrDefault(taxon, 0)).ToList();
            var values2 = c2List.Select(s => s.GetValueOrDefault(taxon, 0)).ToList();

            double mean1 = values1.Average();
            double mean2 = values2.Average();

            double foldChangeNoBaseline = mean2 > 0 ? double.PositiveInfinity : 1;
            double foldChange = mean1 > 0 ? mean2 / mean1 : foldChangeNoBaseline;
            double logFoldChange = Math.Log2(Math.Max(foldChange, 0.001));

            // Simple t-test (Welch's approximation)
            double pValue = CalculateTTestPValue(values1, values2);
            bool significant = pValue < pValueThreshold && Math.Abs(logFoldChange) > 1;

            yield return (taxon, logFoldChange, pValue, significant);
        }
    }

    private static double CalculateTTestPValue(List<double> group1, List<double> group2)
    {
        if (group1.Count < 2 || group2.Count < 2)
            return 1.0;

        double mean1 = group1.Average();
        double mean2 = group2.Average();
        double var1 = group1.Sum(x => (x - mean1) * (x - mean1)) / (group1.Count - 1);
        double var2 = group2.Sum(x => (x - mean2) * (x - mean2)) / (group2.Count - 1);

        if (var1 == 0 && var2 == 0)
            return mean1 == mean2 ? 1.0 : 0.0;

        double se = Math.Sqrt(var1 / group1.Count + var2 / group2.Count);
        if (se == 0) return 1.0;

        double t = Math.Abs(mean1 - mean2) / se;

        // Approximate p-value using normal distribution
        return 2 * (1 - StatisticsHelper.NormalCDF(t));
    }

    #endregion

    #region Significant Taxa Detection (Mann–Whitney U)

    // Normal-approximation constants for the Mann–Whitney U statistic.
    // Mean m_U = n1*n2/2 and variance n1*n2*(n1+n2+1)/12 per Mann & Whitney (1947),
    // Ann. Math. Statist. 18(1):50–60 (see docs/Evidence/META-TAXA-001-Evidence.md).
    private const double MannWhitneyVarianceDivisor = 12.0;
    // Continuity correction subtracts 0.5 from |U − m_U| (SciPy mannwhitneyu, use_continuity=True default).
    private const double ContinuityCorrection = 0.5;

    /// <summary>
    /// Result of a single taxon's two-group differential-abundance test.
    /// </summary>
    /// <param name="Taxon">Taxon identifier.</param>
    /// <param name="U">Mann–Whitney U statistic (the larger of U1, U2 used for the z-score).</param>
    /// <param name="Z">Normal-approximation z-score, <c>(|U − m_U| − cc) / σ_U</c>.</param>
    /// <param name="PValue">Two-tailed asymptotic p-value, <c>2·SF(|z|)</c>, clamped to [0,1].</param>
    /// <param name="Significant"><c>PValue &lt; pThreshold</c>.</param>
    public readonly record struct SignificantTaxon(
        string Taxon,
        double U,
        double Z,
        double PValue,
        bool Significant);

    /// <summary>
    /// Result of the Mann–Whitney U (Wilcoxon rank-sum) test under the normal approximation.
    /// </summary>
    /// <param name="U1">U statistic for <c>group1</c>: <c>R1 − n1(n1+1)/2</c>.</param>
    /// <param name="U2">U statistic for <c>group2</c>: <c>n1·n2 − U1</c>.</param>
    /// <param name="Z">z-score from the larger U: <c>(|U − m_U| − cc) / σ_U</c>.</param>
    /// <param name="PValue">Two-tailed asymptotic p-value <c>2·SF(|z|)</c>, clamped to [0,1].</param>
    public readonly record struct MannWhitneyResult(double U1, double U2, double Z, double PValue);

    /// <summary>
    /// Computes the Mann–Whitney U (Wilcoxon rank-sum) test between two independent samples using
    /// the asymptotic normal approximation with midrank tie handling.
    /// </summary>
    /// <remarks>
    /// U1 = R1 − n1(n1+1)/2 where R1 is the rank sum of <paramref name="group1"/> in the pooled
    /// midrank ranking; U2 = n1·n2 − U1. The z-score uses m_U = n1·n2/2 and the tie-corrected
    /// σ_U = sqrt(n1·n2·(n1+n2+1)/12 − n1·n2·Σ(t³−t)/(12·n·(n−1))). Mann &amp; Whitney (1947).
    /// </remarks>
    /// <param name="group1">First sample's observations (e.g., abundances). Must be non-empty.</param>
    /// <param name="group2">Second sample's observations. Must be non-empty.</param>
    /// <param name="useContinuityCorrection">Subtract 0.5 from |U − m_U| (default true, matching SciPy).</param>
    /// <returns>U1, U2, z, and the two-tailed asymptotic p-value.</returns>
    /// <exception cref="ArgumentNullException">A group is null.</exception>
    /// <exception cref="ArgumentException">A group is empty.</exception>
    public static MannWhitneyResult MannWhitneyU(
        IReadOnlyList<double> group1,
        IReadOnlyList<double> group2,
        bool useContinuityCorrection = true)
    {
        ArgumentNullException.ThrowIfNull(group1);
        ArgumentNullException.ThrowIfNull(group2);
        if (group1.Count == 0 || group2.Count == 0)
            throw new ArgumentException("Both groups must contain at least one observation.");

        int n1 = group1.Count;
        int n2 = group2.Count;
        int n = n1 + n2;

        // Pool both samples and assign midranks (ties share the average of their positions).
        var pooled = new (double Value, int Group)[n];
        for (int i = 0; i < n1; i++) pooled[i] = (group1[i], 1);
        for (int j = 0; j < n2; j++) pooled[n1 + j] = (group2[j], 2);
        Array.Sort(pooled, (a, b) => a.Value.CompareTo(b.Value));

        var ranks = new double[n];
        double tieTermSum = 0; // Σ (t_k³ − t_k) over tie groups
        int idx = 0;
        while (idx < n)
        {
            int start = idx;
            while (idx < n && pooled[idx].Value == pooled[start].Value) idx++;
            int tieCount = idx - start;
            // Ranks are 1-based; midrank = average of the (start+1 .. idx) positions.
            double midRank = (start + 1 + idx) / 2.0;
            for (int k = start; k < idx; k++) ranks[k] = midRank;
            if (tieCount > 1)
            {
                double t = tieCount;
                tieTermSum += t * t * t - t;
            }
        }

        double r1 = 0;
        for (int k = 0; k < n; k++)
            if (pooled[k].Group == 1) r1 += ranks[k];

        // U1 = R1 − n1(n1+1)/2 ; U2 = n1·n2 − U1  (Mann & Whitney 1947).
        double u1 = r1 - (double)n1 * (n1 + 1) / 2.0;
        double nProduct = (double)n1 * n2;
        double u2 = nProduct - u1;

        double meanU = nProduct / 2.0;
        // Tie-corrected variance: n1·n2/12 · [(n+1) − Σ(t³−t)/(n(n−1))].
        double variance = n > 1
            ? nProduct / MannWhitneyVarianceDivisor * ((n + 1) - tieTermSum / ((double)n * (n - 1)))
            : 0.0;

        double z;
        double pValue;
        if (variance <= 0)
        {
            // Degenerate: all observations tied → σ = 0, no evidence against H0.
            z = 0.0;
            pValue = 1.0;
        }
        else
        {
            double sigma = Math.Sqrt(variance);
            double uForZ = Math.Max(u1, u2);
            double distance = Math.Abs(uForZ - meanU);
            if (useContinuityCorrection)
                distance = Math.Max(0.0, distance - ContinuityCorrection);
            z = distance / sigma;
            // Two-tailed: 2·SF(|z|) = 2·(1 − Φ(|z|)). Clamp to [0,1] for tiny numerical overshoot.
            pValue = Math.Clamp(2.0 * (1.0 - StatisticsHelper.NormalCDF(z)), 0.0, 1.0);
        }

        return new MannWhitneyResult(u1, u2, z, pValue);
    }

    /// <summary>
    /// Identifies taxa whose abundances differ significantly between two sample groups using a
    /// per-taxon Mann–Whitney U (Wilcoxon rank-sum) test, the standard non-parametric approach for
    /// differential abundance in metagenomics (Xia &amp; Sun 2017).
    /// </summary>
    /// <param name="profiles">Per-sample taxon→abundance maps. A taxon absent in a profile counts as abundance 0.</param>
    /// <param name="groups">Group label (1 or 2) for each profile, aligned by index with <paramref name="profiles"/>.</param>
    /// <param name="pThreshold">Significance threshold; a taxon is significant when its p-value is below it.</param>
    /// <param name="useContinuityCorrection">Passed to <see cref="MannWhitneyU"/> (default true).</param>
    /// <returns>One <see cref="SignificantTaxon"/> per taxon observed in any profile, ordered by ascending p-value.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="profiles"/> or <paramref name="groups"/> is null.</exception>
    /// <exception cref="ArgumentException">Counts mismatch, fewer than two groups present, or a profile lacks a 1/2 label.</exception>
    public static IReadOnlyList<SignificantTaxon> FindSignificantTaxa(
        IReadOnlyList<IReadOnlyDictionary<string, double>> profiles,
        IReadOnlyList<int> groups,
        double pThreshold = 0.05,
        bool useContinuityCorrection = true)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        ArgumentNullException.ThrowIfNull(groups);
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

        var allTaxa = new SortedSet<string>(StringComparer.Ordinal);
        foreach (var profile in profiles)
            foreach (var taxon in profile.Keys)
                allTaxa.Add(taxon);

        var results = new List<SignificantTaxon>(allTaxa.Count);
        foreach (var taxon in allTaxa)
        {
            var g1 = group1Indices.Select(i => profiles[i].GetValueOrDefault(taxon, 0.0)).ToList();
            var g2 = group2Indices.Select(i => profiles[i].GetValueOrDefault(taxon, 0.0)).ToList();

            var mw = MannWhitneyU(g1, g2, useContinuityCorrection);
            double u = Math.Max(mw.U1, mw.U2);
            results.Add(new SignificantTaxon(taxon, u, mw.Z, mw.PValue, mw.PValue < pThreshold));
        }

        // Deterministic ordering: ascending p-value, then taxon name for stable ties.
        results.Sort((a, b) =>
        {
            int cmp = a.PValue.CompareTo(b.PValue);
            return cmp != 0 ? cmp : string.CompareOrdinal(a.Taxon, b.Taxon);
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
        int MarkersPresent);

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
    /// <param name="markerSets">The collocated marker sets <c>M</c>. Empty sets are ignored.</param>
    /// <param name="markerCounts">
    /// Map from marker id to the number of copies found in the bin. Missing keys (or values ≤ 0)
    /// are treated as absent.
    /// </param>
    /// <returns>The completeness/contamination percentages and marker tallies.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinMarkerQuality EstimateBinQualityFromMarkerCounts(
        IEnumerable<MarkerSet> markerSets,
        IReadOnlyDictionary<string, int> markerCounts)
    {
        ArgumentNullException.ThrowIfNull(markerSets);
        ArgumentNullException.ThrowIfNull(markerCounts);

        // Domain-level CheckM only — no per-lineage refinement / reference genome tree. Strict mode
        // throws; Moderate/Permissive allow this coarser-but-correct estimate. (EstimateBinQualityFromMarkers
        // delegates here, so this single guard covers both entry points.)
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("META-BIN-001");

        double comp = 0.0;
        double cont = 0.0;
        int usedSets = 0;
        int totalMarkers = 0;
        var distinctPresent = new HashSet<string>(StringComparer.Ordinal);

        foreach (var set in markerSets)
        {
            var ids = set.MarkerIds;
            if (ids is null || ids.Count == 0)
                continue; // empty marker set contributes nothing and would divide by zero

            int present = 0;
            int multiCopy = 0;
            foreach (var marker in ids)
            {
                int count = markerCounts.TryGetValue(marker, out var c) && c > 0 ? c : 0;
                if (count >= 1)
                {
                    present++;                       // C_g counted once toward |s ∩ G_M|
                    distinctPresent.Add(marker);
                }
                if (count > 1)
                    multiCopy += count - 1;           // C_g = N - 1 for a duplicated marker
            }

            comp += (double)present / ids.Count;
            cont += (double)multiCopy / ids.Count;
            usedSets++;
            totalMarkers += ids.Count;
        }

        // |M| = 0 ⇒ no information; completeness and contamination are both 0 (avoid div-by-zero).
        double completeness = usedSets > 0 ? 100.0 * comp / usedSets : 0.0;
        double contamination = usedSets > 0 ? 100.0 * cont / usedSets : 0.0;

        return new BinMarkerQuality(
            Completeness: completeness,
            Contamination: contamination,
            MarkerSetCount: usedSets,
            MarkerCount: totalMarkers,
            MarkersPresent: distinctPresent.Count);
    }

    /// <summary>
    /// Counts, for each marker HMM, how many of a bin's predicted proteins it detects — i.e. the copy number of
    /// that marker in the bin. Each profile is searched with <see cref="Plan7ProfileHmm.HmmSearch"/>
    /// (HMMER <c>hmmsearch</c>: filter cascade, local multihit Forward, null2) and a protein counts once when
    /// one of its domains passes CheckM's test (Parks et al. 2015; <c>resultsParser.py</c> <c>vetHit</c>):
    /// sequence score ≥ <see cref="MarkerHmm.BitScoreThreshold"/> and domain score ≥ the domain value of the
    /// same GA / TC / NC cutoff line (a caller-overridden threshold gates the sequence score only); for a profile
    /// without cutoffs, sequence E-value ≤ 1e-10 and ≥ 70 % of the model aligned. In all cases the aligned part
    /// of the protein must be at least 30 % of the model length (CheckM's pseudogene correction).
    /// CheckM's Pfam clan filter and its merging of hits on adjacent genes need data this method is not given.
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

        var targets = proteins.Where(p => !string.IsNullOrEmpty(p))
            .Select((p, i) => (Name: i.ToString(System.Globalization.CultureInfo.InvariantCulture), Sequence: p))
            .ToList();

        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var marker in markerHmms)
        {
            int copies = targets.Count == 0 ? 0 : CountMarkerHits(marker, targets);
            // A marker id may appear once; if duplicated in the input, accumulate.
            counts[marker.MarkerId] = counts.TryGetValue(marker.MarkerId, out var prev) ? prev + copies : copies;
        }
        return counts;
    }

    private static int CountMarkerHits(MarkerHmm marker, IReadOnlyList<(string Name, string Sequence)> targets)
    {
        var hmm = marker.Hmm;
        double threshold = marker.BitScoreThreshold;
        bool byEValue = double.IsNaN(threshold);

        var options = byEValue
            ? new Plan7ProfileHmm.HmmSearchOptions(E: MarkerMaxEValue, DomE: double.MaxValue)
            : new Plan7ProfileHmm.HmmSearchOptions(T: threshold, DomT: DomainCutoff(hmm, threshold));
        double minCoverage = byEValue ? MarkerMinCoverage : MarkerMinPseudogeneCoverage;

        // CheckM measures the aligned length as ali_to − ali_from.
        return hmm.HmmSearch(targets, options).Hits.Count(hit => hit.Domains.Any(d =>
            d.Reported && (double)(d.Hit.AlignmentEnd - d.Hit.AlignmentStart) / hmm.Length >= minCoverage));
    }

    private static double DomainCutoff(Plan7ProfileHmm hmm, double sequenceCutoff)
    {
        foreach (var cutoff in new[] { hmm.GatheringCutoff, hmm.TrustedCutoff, hmm.NoiseCutoff })
        {
            if (cutoff is { } c && c.Sequence == sequenceCutoff)
                return c.Domain;
        }

        return float.MinValue;
    }

    /// <summary>CheckM's default cutoff of a profile: NC for TIGRFAM models, else GA, TC, NC; NaN if none.</summary>
    private static double DefaultMarkerThreshold(Plan7ProfileHmm hmm)
    {
        if (hmm.Accession.Contains("TIGR", StringComparison.Ordinal) && hmm.NoiseCutoff is { } tigr)
            return tigr.Sequence;
        return (hmm.GatheringCutoff ?? hmm.TrustedCutoff ?? hmm.NoiseCutoff)?.Sequence ?? double.NaN;
    }

    /// <summary>
    /// Detects single-copy markers in a bin's proteins with <see cref="DetectMarkers"/> and computes
    /// CheckM-style completeness and contamination (Parks et al. 2015) over the supplied collocated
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

        var counts = DetectMarkers(proteins, markerHmms);
        return EstimateBinQualityFromMarkerCounts(markerSets, counts);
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
