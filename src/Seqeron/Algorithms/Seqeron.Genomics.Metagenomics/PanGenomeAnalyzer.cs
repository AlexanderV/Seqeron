using System.Text;

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Provides algorithms for pan-genome analysis.
/// </summary>
public static partial class PanGenomeAnalyzer
{
    #region Records and Types

    /// <summary>
    /// Represents a pan-genome analysis result.
    /// </summary>
    public readonly record struct PanGenomeResult(
        IReadOnlyList<string> CoreGenes,
        IReadOnlyList<string> AccessoryGenes,
        IReadOnlyList<string> UniqueGenes,
        IReadOnlyDictionary<string, IReadOnlyList<string>> GenomeToGenes,
        PanGenomeStatistics Statistics);

    /// <summary>
    /// Statistics about the pan-genome.
    /// </summary>
    public readonly record struct PanGenomeStatistics(
        int TotalGenomes,
        int TotalGenes,
        int CoreGeneCount,
        int AccessoryGeneCount,
        int UniqueGeneCount,
        double CoreFraction,
        double GenomeFluidity,
        PanGenomeType Type);

    /// <summary>
    /// Type of pan-genome (open vs closed).
    /// </summary>
    public enum PanGenomeType
    {
        Open,     // New genomes add new genes
        Closed    // Gene content is largely conserved
    }

    /// <summary>
    /// Represents a gene cluster (ortholog group).
    /// </summary>
    public readonly record struct GeneCluster(
        string ClusterId,
        IReadOnlyList<string> GeneIds,
        IReadOnlyList<string> GenomeIds,
        int GenomeCount,
        double AverageIdentity,
        string ConsensusSequence)
    {
        /// <summary>
        /// Strand on which each member of <see cref="GeneIds"/> (same order) matched the
        /// representative: <c>'+'</c> as given, <c>'-'</c> its reverse complement (the
        /// <c>+/</c> and <c>-/</c> of a cd-hit-est <c>.clstr</c> line; the representative and
        /// every protein gene are <c>'+'</c>). Set by <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double)"/>;
        /// null (all members read as given) for clusters built by the caller.
        /// </summary>
        public IReadOnlyList<char>? GeneStrands { get; init; }
    }

    /// <summary>
    /// Represents a gene presence/absence matrix entry.
    /// </summary>
    public readonly record struct GenePresenceRow(
        string GenomeId,
        IReadOnlyDictionary<string, bool> GenePresence,
        int TotalGenes,
        int PresentGenes);

    /// <summary>
    /// Result of fitting Heaps' law to the pan-genome new-gene-discovery curve
    /// (Tettelin et al., 2008; micropan <c>heaps()</c>). The fitted model is
    /// <c>n(N) = Intercept · N^(-Alpha)</c>, the number of <em>new</em> gene clusters
    /// contributed by the N-th genome.
    /// </summary>
    /// <param name="Intercept">
    /// The Heaps' law intercept K (micropan "Intercept" parameter), constrained to
    /// [0, 10000] per the micropan <c>heaps()</c> reference implementation.
    /// </param>
    /// <param name="Alpha">
    /// The Heaps' law decay exponent α (micropan "alpha" parameter), constrained to
    /// [0, 2]. Per Tettelin et al. (2008) the pan-genome is OPEN when α &lt; 1 and
    /// CLOSED when α &gt; 1.
    /// </param>
    /// <param name="IsOpen">
    /// <c>true</c> when α &lt; 1 (open pan-genome), otherwise <c>false</c>
    /// (Tettelin et al., 2008).
    /// </param>
    /// <param name="PredictNewGenes">
    /// Predictor n(N) = Intercept · N^(-Alpha): the expected number of new gene
    /// clusters added by the N-th genome.
    /// </param>
    public readonly record struct HeapsLawFit(
        double Intercept,
        double Alpha,
        bool IsOpen,
        Func<int, double> PredictNewGenes);

    #endregion

    #region Pan-Genome Construction

    /// <summary>
    /// Constructs a pan-genome from multiple genomes (Tettelin et al., 2005, 2008): genes are
    /// clustered into gene families with <see cref="ClusterGenes"/>, and each cluster is
    /// classified by its occupancy (number of distinct genomes) as <b>core</b> when
    /// <c>occupancy / N &gt;= coreFraction</c> (Roary: "a gene being in at least 99% of
    /// samples"; Page et al., 2015), otherwise <b>unique</b> (strain-specific) when
    /// occupancy = 1, otherwise <b>accessory</b>. Also reports genome fluidity
    /// (Kislyuk et al., 2011) and the open/closed call from the all-orderings Heaps'
    /// law fit (<see cref="FitHeapsLaw(IEnumerable{GenePresenceRow}, int)"/>; micropan
    /// <c>heaps()</c>; open ⟺ alpha &lt; 1, requires N &gt;= 3, else Closed).
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence). Null/empty → empty result.</param>
    /// <param name="identityThreshold">CD-HIT global identity cutoff for clustering (default 0.9).</param>
    /// <param name="coreFraction">Minimum occupancy fraction for a core cluster (Roary -cd, default 0.99).</param>
    /// <exception cref="ArgumentOutOfRangeException">A cutoff is outside [0,1] or NaN.</exception>
    public static PanGenomeResult ConstructPanGenome(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = 0.9,
        double coreFraction = 0.99)
        => ConstructPanGenome(
            genomes, identityThreshold, coreFraction, GeneSequenceType.Auto,
            emulateCdHitWordFilter: false, compareBothStrands: true);

    /// <summary>
    /// <see cref="ConstructPanGenome(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, double)"/>
    /// with the clustering options of
    /// <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType, bool, bool)"/>.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence). Null/empty → empty result.</param>
    /// <param name="identityThreshold">CD-HIT global identity cutoff for clustering.</param>
    /// <param name="coreFraction">Minimum occupancy fraction for a core cluster.</param>
    /// <param name="sequenceType">Alphabet of the genes (CD-HIT vs CD-HIT-EST).</param>
    /// <param name="emulateCdHitWordFilter">CD-HIT's word index, short-word filter and candidate order.</param>
    /// <param name="compareBothStrands">Nucleotide genes: cd-hit-est <c>-r 1</c> (<c>false</c>: <c>-r 0</c>).</param>
    public static PanGenomeResult ConstructPanGenome(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold,
        double coreFraction,
        GeneSequenceType sequenceType,
        bool emulateCdHitWordFilter,
        bool compareBothStrands)
    {
        ArgumentGuard.ThrowIfNotFraction(identityThreshold);
        ArgumentGuard.ThrowIfNotFraction(coreFraction);

        if (genomes == null || genomes.Count == 0)
        {
            return new PanGenomeResult(
                new List<string>(),
                new List<string>(),
                new List<string>(),
                new Dictionary<string, IReadOnlyList<string>>(),
                new PanGenomeStatistics(0, 0, 0, 0, 0, 0, 0, PanGenomeType.Closed));
        }

        // Cluster genes into ortholog groups (the partition does not read the clusters' average identity)
        var clusters = ClusterGenesIterator(
            genomes, identityThreshold, sequenceType, emulateCdHitWordFilter, compareBothStrands,
            computeAverageIdentity: false).ToList();

        int totalGenomes = genomes.Count;

        var coreGenes = new List<string>();
        var accessoryGenes = new List<string>();
        var uniqueGenes = new List<string>();

        foreach (var cluster in clusters)
        {
            // Roary core definition (Page et al., 2015): "a gene being in at least 99% of
            // samples", i.e. occupancy/N >= coreFraction. This is a fractional (percentage)
            // test, NOT floor(coreFraction*N): a 2-of-3 (66.7%) cluster is NOT core under a
            // 0.99 threshold. A small epsilon absorbs the exact-boundary float round-off
            // (e.g. 0.99*100 = 98.999...).
            if (IsCoreOccupancy(cluster.GenomeCount, totalGenomes, coreFraction))
            {
                coreGenes.Add(cluster.ClusterId);
            }
            else if (cluster.GenomeCount == 1)
            {
                uniqueGenes.Add(cluster.ClusterId);
            }
            else
            {
                accessoryGenes.Add(cluster.ClusterId);
            }
        }

        var genomeToGenes = genomes.ToDictionary(
            g => g.Key,
            g => (IReadOnlyList<string>)(g.Value?.Select(gene => gene.GeneId).ToList() ?? new List<string>()));

        int totalGenes = clusters.Count;
        double coreFrac = totalGenes > 0 ? (double)coreGenes.Count / totalGenes : 0;

        // Calculate genome fluidity
        double fluidity = CalculateGenomeFluidity(genomes, clusters);

        // Determine if pan-genome is open or closed
        var type = DeterminePanGenomeType(genomes, clusters);

        var stats = new PanGenomeStatistics(
            TotalGenomes: totalGenomes,
            TotalGenes: totalGenes,
            CoreGeneCount: coreGenes.Count,
            AccessoryGeneCount: accessoryGenes.Count,
            UniqueGeneCount: uniqueGenes.Count,
            CoreFraction: coreFrac,
            GenomeFluidity: fluidity,
            Type: type);

        return new PanGenomeResult(coreGenes, accessoryGenes, uniqueGenes, genomeToGenes, stats);
    }

    // Float tolerance for the fractional core-occupancy boundary (absorbs e.g. the
    // 0.99*100 = 98.99999999999999 round-off so a 99/100 cluster is correctly core).
    private const double CoreOccupancyEpsilon = 1e-9;

    /// <summary>
    /// Roary core-membership test (Page et al., 2015): a gene cluster is core when it is
    /// present in at least <paramref name="coreFraction"/> of the genomes — that is, when
    /// its occupancy fraction <c>occupancy / totalGenomes &gt;= coreFraction</c>. This is a
    /// fractional ("at least 99% of samples") test, not <c>floor(coreFraction*totalGenomes)</c>.
    /// </summary>
    private static bool IsCoreOccupancy(int occupancy, int totalGenomes, double coreFraction)
    {
        if (totalGenomes <= 0)
            return false;
        return (double)occupancy / totalGenomes >= coreFraction - CoreOccupancyEpsilon;
    }

    // CD-HIT default sequence-identity clustering threshold (-c option, default 0.9):
    // "sequence identity threshold, default 0.9" (Li & Godzik 2006; CD-HIT User's Guide).
    private const double DefaultIdentityThreshold = 0.9;

    /// <summary>
    /// Residue alphabet of the gene sequences given to <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType)"/>.
    /// It selects which CD-HIT program the pairwise identity reproduces.
    /// </summary>
    public enum GeneSequenceType
    {
        /// <summary>
        /// Nucleotide when every letter of every sequence is one of A, C, G, T, U, N (case-insensitive),
        /// otherwise protein.
        /// </summary>
        Auto,

        /// <summary>
        /// Nucleotide genes: CD-HIT-EST scoring (match 2, mismatch −2, gap opening −6, extension −1;
        /// 4-mer band search; word length 10), both strands by default (cd-hit-est <c>-r 1</c>).
        /// </summary>
        Nucleotide,

        /// <summary>
        /// Protein genes: CD-HIT scoring (BLOSUM62, gap opening −11, extension −1; dipeptide band
        /// search; word length 5).
        /// </summary>
        Protein,
    }

    /// <summary>
    /// Clusters genes into ortholog (homolog) groups with the CD-HIT greedy incremental clustering
    /// model (Li &amp; Godzik, 2006) and CD-HIT's own pairwise global sequence identity; the alphabet
    /// is detected automatically (<see cref="GeneSequenceType.Auto"/>). See
    /// <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType)"/>.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence) entries.</param>
    /// <param name="identityThreshold">
    /// Global sequence-identity cutoff in [0,1]; a gene joins a cluster only when its
    /// identity to that cluster's representative is &gt;= this value (CD-HIT -c, default 0.9).
    /// </param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="identityThreshold"/> is outside [0,1] or NaN
    /// (checked by every overload). CD-HIT itself accepts 0.4-1.0 and cd-hit-est 0.8-1.0.</exception>
    public static IEnumerable<GeneCluster> ClusterGenes(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = DefaultIdentityThreshold)
        => ClusterGenes(genomes, identityThreshold, GeneSequenceType.Auto);

    /// <summary>
    /// Clusters genes into ortholog (homolog) groups using the CD-HIT greedy incremental
    /// clustering model (Li &amp; Godzik, 2006): sequences are sorted from longest to
    /// shortest; the longest sequence becomes the representative of the first cluster, and
    /// each remaining sequence joins the first existing representative whose global
    /// sequence identity meets <paramref name="identityThreshold"/>, otherwise it becomes
    /// the representative of a new cluster.
    /// <para>
    /// Global sequence identity is CD-HIT's (<c>-G 1</c> default): the number of identical
    /// residues in the alignment divided by the full length of the shorter sequence. The
    /// alignment is CD-HIT's own (<c>cdhit-common.c++</c>, weizhongli/cdhit): the band of
    /// diagonals is chosen from shared dipeptides (protein) or 4-mers (nucleotide) by
    /// <c>diag_test_aapn</c>/<c>diag_test_aapn_est</c> (band width 20, <c>-b</c>), and the
    /// gapped alignment inside the band is <c>local_band_align</c> (end gaps scored as gap
    /// extensions, a small bonus toward the best diagonal), so homologs separated by internal
    /// insertions/deletions are scored as CD-HIT scores them. A pair whose band cannot be placed
    /// is not similar (CD-HIT <c>FAILED_FUNC</c>), as is a pair with fewer identities than
    /// CD-HIT's <c>required_aa1</c>. Residues are the letters of each sequence, upper-cased
    /// (CD-HIT reads only alphabetic characters).
    /// </para>
    /// <para>
    /// In this mode every representative is aligned, in creation order (fast mode, <c>-g 0</c>:
    /// the first that passes wins). CD-HIT's short-word filter (word-table counts,
    /// <c>required_aan</c>/<c>required_aas</c>) and its word-hit order of candidates are reproduced
    /// only by the <c>emulateCdHitWordFilter</c> overload; the filter is a speed device that also
    /// skips some pairs passing the alignment test. As in CD-HIT the identity is compared in
    /// single precision (<c>tiden_pc</c> is a float), so 9/10 does not reach a cutoff of 0.9 while
    /// 7/8 reaches 0.875.
    /// </para>
    /// <para>
    /// Nucleotide genes are compared on both strands, as by cd-hit-est's default <c>-r 1</c>
    /// (<c>CheckOneEST</c>): after the pass with the gene as given, its reverse complement
    /// (A-T, C-G, U read as T, other letters stay N) is compared, and it takes the gene only
    /// when it matches a representative of an earlier cluster than the one found on the plus
    /// strand (or no plus match exists), so at equal cluster the plus strand is kept.
    /// <see cref="GeneCluster.GeneStrands"/> reports the matched strand. Protein genes have no
    /// strand. The overload with <c>compareBothStrands: false</c> is cd-hit-est <c>-r 0</c>.
    /// </para>
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence) entries.</param>
    /// <param name="identityThreshold">
    /// Global sequence-identity cutoff in [0,1]; a gene joins a cluster only when its
    /// identity to that cluster's representative is &gt;= this value (CD-HIT -c, default 0.9).
    /// </param>
    /// <param name="sequenceType">Alphabet (CD-HIT vs CD-HIT-EST scoring); see <see cref="GeneSequenceType"/>.</param>
    public static IEnumerable<GeneCluster> ClusterGenes(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold,
        GeneSequenceType sequenceType)
        => ClusterGenes(genomes, identityThreshold, sequenceType, emulateCdHitWordFilter: false);

    /// <summary>
    /// <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType)"/>
    /// with an option to reproduce the CD-HIT program run itself (<c>cd-hit</c>, or
    /// <c>cd-hit-est</c> with its default <c>-r 1</c>, single thread, default options): with
    /// <paramref name="emulateCdHitWordFilter"/> the representatives are indexed by their
    /// words (length 10 for nucleotides; 5 for proteins, or the longest of 4..2 that CD-HIT's
    /// <c>Options::Validate</c> accepts for the cutoff), a query is compared only with the
    /// representatives that pass CD-HIT's short-word filter (<c>required_aan</c> shared words,
    /// <c>required_aas</c> k-mer hits in the band) in CD-HIT's word-hit order
    /// (<c>WordTable::CountWords</c>), and the first one passing the alignment test wins. This
    /// reproduces CD-HIT's output, including the pairs its filter misses and its choice among
    /// several qualifying representatives. CD-HIT itself only accepts cutoffs of 0.8-1.0
    /// (cd-hit-est) and 0.4-1.0 (cd-hit) and discards sequences of 10 or fewer residues
    /// (<c>-l 10</c>); such inputs go through the same formulas here, and a sequence shorter
    /// than the word length has no words, so in this mode it never joins a cluster.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence) entries.</param>
    /// <param name="identityThreshold">Global sequence-identity cutoff (CD-HIT -c).</param>
    /// <param name="sequenceType">Alphabet (CD-HIT vs CD-HIT-EST); see <see cref="GeneSequenceType"/>.</param>
    /// <param name="emulateCdHitWordFilter">
    /// <c>true</c>: CD-HIT's word index, short-word filter and candidate order;
    /// <c>false</c>: every representative is tested, in creation order.
    /// </param>
    public static IEnumerable<GeneCluster> ClusterGenes(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold,
        GeneSequenceType sequenceType,
        bool emulateCdHitWordFilter)
        => ClusterGenes(genomes, identityThreshold, sequenceType, emulateCdHitWordFilter, compareBothStrands: true);

    /// <summary>
    /// <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType, bool)"/>
    /// with cd-hit-est's strand option <c>-r</c>.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence) entries.</param>
    /// <param name="identityThreshold">Global sequence-identity cutoff (CD-HIT -c).</param>
    /// <param name="sequenceType">Alphabet (CD-HIT vs CD-HIT-EST); see <see cref="GeneSequenceType"/>.</param>
    /// <param name="emulateCdHitWordFilter">CD-HIT's word index, short-word filter and candidate order.</param>
    /// <param name="compareBothStrands">
    /// Nucleotide genes only: <c>true</c> (the default of the other overloads, cd-hit-est
    /// <c>-r 1</c>) also compares each gene's reverse complement; <c>false</c> (<c>-r 0</c>)
    /// compares the given strand only, e.g. for coding sequences known to be in coding orientation.
    /// Ignored for proteins.
    /// </param>
    public static IEnumerable<GeneCluster> ClusterGenes(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold,
        GeneSequenceType sequenceType,
        bool emulateCdHitWordFilter,
        bool compareBothStrands)
    {
        ArgumentGuard.ThrowIfNotFraction(identityThreshold); // at the call, not at the first MoveNext
        return ClusterGenesIterator(
            genomes, identityThreshold, sequenceType, emulateCdHitWordFilter, compareBothStrands,
            computeAverageIdentity: true);
    }

    /// <summary>
    /// The clustering of <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType, bool, bool)"/>.
    /// With <paramref name="computeAverageIdentity"/> false (callers that use the partition only) the all-pairs
    /// alignments are skipped and <see cref="GeneCluster.AverageIdentity"/> is NaN.
    /// </summary>

    private static IEnumerable<GeneCluster> ClusterGenesIterator(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold,
        GeneSequenceType sequenceType,
        bool emulateCdHitWordFilter,
        bool compareBothStrands,
        bool computeAverageIdentity)
    {
        if (genomes == null)
            yield break;

        var allGenes = new List<(string GenomeId, string GeneId, string Sequence)>();
        foreach (var (genomeId, genes) in genomes)
        {
            if (genes == null)
                continue;
            foreach (var (geneId, sequence) in genes)
                allGenes.Add((genomeId, geneId, sequence));
        }

        if (allGenes.Count == 0)
            yield break;

        bool nucleotide = sequenceType switch
        {
            GeneSequenceType.Nucleotide => true,
            GeneSequenceType.Protein => false,
            _ => allGenes.All(g => IsCdHitNucleotide(g.Sequence)),
        };

        // CD-HIT reads only alphabetic characters, upper-cased, and encodes them through its
        // residue index (aa2idx / na2idx).
        var encoded = allGenes.Select(g => EncodeCdHit(g.Sequence, nucleotide)).ToList();
        var ctx = CreateCdHitContext(nucleotide, identityThreshold);
        var wordTable = emulateCdHitWordFilter ? new Dictionary<long, List<(int Rep, int Count)>>() : null;

        // CD-HIT: "sorts the input sequences from long to short, and processes them
        // sequentially from the longest to the shortest." CD-HIT's counting sort keeps the
        // input order among equal lengths; OrderByDescending is stable as well.
        var order = Enumerable.Range(0, allGenes.Count)
            .OrderByDescending(i => encoded[i].Length)
            .ToList();

        // Each cluster keeps its representative's index plus its accumulated members.
        var representatives = new List<int>();
        var members = new List<List<int>>();
        var strands = new char[allGenes.Count]; // matched strand of each gene
        bool bothStrands = nucleotide && compareBothStrands;

        foreach (int idx in order)
        {
            int[] query = encoded[idx];
            var required = CdHitRequiredBases(query, ctx);
            CdHitWords? words = wordTable != null ? CdHitEncodeWords(query, ctx) : null;

            // "each query sequence ... is compared to the representative sequences found
            // before it, and is classified as redundant ... if it is similar to one of the
            // existing representative sequences." First match wins (greedy).
            IEnumerable<int> candidates = words != null
                ? CdHitCandidates(words, wordTable!, required.Aan)
                : Enumerable.Range(0, representatives.Count);

            int joined = -1;
            foreach (int c in candidates)
            {
                if (IsCdHitRedundant(query, encoded[representatives[c]], ctx, required, words != null))
                {
                    joined = c;
                    break;
                }
            }

            strands[idx] = '+';

            // CheckOneEST, comp = 1 (-r 1): the reverse complement may only move the query to
            // an earlier cluster than the plus-strand match ("rep->cluster_id >=
            // seq->cluster_id ... continue"), again the first candidate passing wins.
            if (bothStrands)
            {
                int[] reverse = CdHitReverseComplement(query);
                int earlier = joined >= 0 ? joined : representatives.Count;
                IEnumerable<int> reverseCandidates = words != null
                    ? CdHitCandidates(CdHitComplementWords(words, ctx.WordLength), wordTable!, required.Aan)
                        .Where(c => c < earlier)
                    : Enumerable.Range(0, earlier);

                foreach (int c in reverseCandidates)
                {
                    if (IsCdHitRedundant(reverse, encoded[representatives[c]], ctx, required, words != null))
                    {
                        joined = c;
                        strands[idx] = '-';
                        break;
                    }
                }
            }

            if (joined >= 0)
            {
                members[joined].Add(idx);
            }
            else
            {
                representatives.Add(idx);
                members.Add(new List<int> { idx });
                if (words != null)
                    CdHitAddWordCounts(words, wordTable!, representatives.Count - 1, ctx.Nucleotide);
            }
        }

        var averager = computeAverageIdentity ? new CdHitAverageIdentity(encoded, strands, ctx) : null;

        int clusterId = 1;
        foreach (var clusterMembers in members)
        {
            var geneIds = clusterMembers.Select(m => allGenes[m].GeneId).ToList();
            var genomeIds = clusterMembers.Select(m => allGenes[m].GenomeId).Distinct().ToList();
            double avgIdentity = averager?.Of(clusterMembers) ?? double.NaN;

            // The cluster representative (longest member, per CD-HIT) is its consensus.
            string consensus = allGenes[clusterMembers[0]].Sequence ?? string.Empty;

            yield return new GeneCluster(
                ClusterId: $"cluster_{clusterId++}",
                GeneIds: geneIds,
                GenomeIds: genomeIds,
                GenomeCount: genomeIds.Count,
                AverageIdentity: avgIdentity,
                ConsensusSequence: consensus)
            {
                GeneStrands = clusterMembers.Select(m => strands[m]).ToList(),
            };
        }
    }

    #region CD-HIT pairwise global identity (port of weizhongli/cdhit cdhit-common.c++)

    /// <summary>
    /// Average pairwise CD-HIT global identity of a cluster (1.0 for a singleton, identical to itself). Members are in
    /// processing order (longest first), so the later member of each pair is CD-HIT's query (the shorter one); members on
    /// opposite strands are compared in the matched orientation. The identity depends on the two letter sequences only,
    /// so each ordered pair of distinct sequences (per relative orientation) is aligned once.
    /// </summary>
    private sealed class CdHitAverageIdentity(List<int[]> encoded, char[] strands, CdHitContext ctx)
    {
        private readonly Dictionary<string, int> _sequenceIds = new(StringComparer.Ordinal);
        private readonly Dictionary<(int Later, int Earlier, bool Reversed), double> _identities = [];

        public double Of(List<int> members)
        {
            if (members.Count < 2)
                return 1.0;

            var ids = members
                .Select(m =>
                {
                    string key = string.Create(encoded[m].Length, encoded[m], static (span, codes) =>
                    {
                        for (int i = 0; i < span.Length; i++)
                            span[i] = (char)codes[i];
                    });
                    if (!_sequenceIds.TryGetValue(key, out int id))
                        _sequenceIds[key] = id = _sequenceIds.Count;
                    return id;
                })
                .ToArray();

            double sum = 0;
            int pairs = 0;
            for (int a = 0; a < members.Count; a++)
            {
                for (int b = a + 1; b < members.Count; b++)
                {
                    var pair = (ids[b], ids[a], strands[members[a]] != strands[members[b]]);
                    if (!_identities.TryGetValue(pair, out double identity))
                    {
                        int[] later = encoded[members[b]];
                        if (pair.Item3)
                            later = CdHitReverseComplement(later);
                        _identities[pair] = identity = CdHitGlobalIdentity(later, encoded[members[a]], ctx);
                    }

                    sum += identity;
                    pairs++;
                }
            }

            return sum / pairs;
        }
    }

    // Options defaults (cdhit-common.h Options()): -b band_width 20; word length NAA 5 (cd-hit)
    // and 10 (cd-hit-est main: options.NAA = 10).
    private const int CdHitBandWidth = 20;
    private const int CdHitProteinWordLength = 5;
    private const int CdHitNucleotideWordLength = 10;

    // MAX_SEQ (cdhit-common.h): ScoreMatrix multiplies every matrix entry and gap penalty by it,
    // so the diagonal bonus of local_band_align (1..4, unscaled) only breaks ties.
    private const long CdHitScoreScale = 655360;

    // ScoreMatrix::init: set_gap(-11, -1) (protein); ScoreMatrix::set_to_na: set_gap(-6, -1).
    private const long CdHitProteinGapOpen = -11 * CdHitScoreScale;
    private const long CdHitNucleotideGapOpen = -6 * CdHitScoreScale;
    private const long CdHitGapExtension = -1 * CdHitScoreScale;

    // aa2idx: residue index of letters A..Z (index 20 is CD-HIT's "B" matrix row, used for
    // J, O, U and X; B reads as N, Z as E).
    private static readonly int[] CdHitAaIndex =
        { 0, 2, 4, 3, 6, 13, 7, 8, 9, 20, 11, 10, 12, 2, 20, 14, 5, 1, 15, 16, 20, 19, 17, 20, 18, 6 };

    // na2idx: A=0, C=1, G=2, T=U=3, every other letter 4 (N).
    private static readonly int[] CdHitNaIndex =
        { 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4 };

    // CD-HIT's BLOSUM62 rows are ARNDCQEGHILKMFPSTWYV then B (index 20); the scores are the
    // canonical BLOSUM62 of ProteinAligner (same NCBI matrix, same label order).
    private const string CdHitProteinLabels = "ARNDCQEGHILKMFPSTWYVB";
    private static readonly long[,] CdHitProteinMatrix = BuildCdHitProteinMatrix();

    // BLOSUM62_na (cdhit-common.c++), rows A, C, G, T, U in index space 0..4: na2idx gives N
    // index 4, so N reads the "U" row (N·T = 1, N·N = 2); match 2, mismatch -2.
    private static readonly long[,] CdHitNucleotideMatrix = BuildCdHitNucleotideMatrix();

    private static long[,] BuildCdHitProteinMatrix()
    {
        var m = new long[21, 21];
        for (int i = 0; i < 21; i++)
            for (int j = 0; j < 21; j++)
                m[i, j] = CdHitScoreScale * Alignment.ProteinAligner.Score(CdHitProteinLabels[i], CdHitProteinLabels[j]);
        return m;
    }

    private static long[,] BuildCdHitNucleotideMatrix()
    {
        int[] lower = { 2, -2, 2, -2, -2, 2, -2, -2, -2, 2, -2, -2, -2, 1, 2 };
        var m = new long[5, 5];
        int k = 0;
        for (int i = 0; i < 5; i++)
            for (int j = 0; j <= i; j++)
                m[i, j] = m[j, i] = CdHitScoreScale * lower[k++];
        return m;
    }

    private static bool IsCdHitNucleotide(string? sequence)
    {
        if (sequence == null)
            return true;
        foreach (char ch in sequence)
        {
            if (!char.IsAsciiLetter(ch))
                continue;
            switch (char.ToUpperInvariant(ch))
            {
                case 'A': case 'C': case 'G': case 'T': case 'U': case 'N':
                    break;
                default:
                    return false;
            }
        }
        return true;
    }

    /// <summary>Sequence::Read keeps alphabetic characters upper-cased; ConvertBases maps them through aa2idx/na2idx.</summary>
    private static int[] EncodeCdHit(string? sequence, bool nucleotide)
    {
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<int>();
        var table = nucleotide ? CdHitNaIndex : CdHitAaIndex;
        var codes = new List<int>(sequence.Length);
        foreach (char ch in sequence)
        {
            if (char.IsAsciiLetter(ch))
                codes.Add(table[char.ToUpperInvariant(ch) - 'A']);
        }
        return codes.ToArray();
    }

    // make_comp_iseq (cdhit-common.c++): c = {3,2,1,0,4,5} over the reversed na2idx codes.
    private static int[] CdHitReverseComplement(int[] seq)
    {
        var reverse = new int[seq.Length];
        for (int i = 0; i < seq.Length; i++)
        {
            int c = seq[seq.Length - 1 - i];
            reverse[i] = c < 4 ? 3 - c : c;
        }
        return reverse;
    }

    /// <summary>
    /// CheckOneEST's reverse-strand word list: every word of the sorted forward list is replaced
    /// by its reverse complement (<c>aan_list_comp[j] = Comp_AAN_idx[word_encodes[j]]</c>; N words
    /// stay −1). The list is not re-sorted, so CountWords visits the words in forward order.
    /// </summary>
    private static CdHitWords CdHitComplementWords(CdHitWords words, int naa)
    {
        var codes = new long[words.Sorted.Length];
        for (int j = 0; j < codes.Length; j++)
        {
            long code = words.Sorted[j];
            if (code < 0)
            {
                codes[j] = code;
                continue;
            }
            long complement = 0;
            for (int t = 0; t < naa; t++, code /= 32)
                complement = complement * 32 + (3 - code % 32);
            codes[j] = complement;
        }
        return words with { Sorted = codes };
    }

    // naa_stat[1] (cdhit-common.c++, "cover 0.95" block = default tolerance -t 2): per cutoff
    // 40%..100%, the percentage of shared words for word lengths 5, 4, 3, 2.
    private const int CdHitNaaStatStartPercent = 40;
    private static readonly int[,] CdHitNaaStatTolerance2 =
    {
        { 0, 0, 1, 9 }, { 0, 0, 2, 10 }, { 0, 0, 2, 11 }, { 0, 0, 3, 12 }, { 0, 0, 3, 12 }, { 0, 0, 4, 14 },
        { 0, 0, 4, 14 }, { 0, 1, 5, 16 }, { 0, 1, 6, 17 }, { 0, 2, 7, 19 }, { 0, 2, 8, 19 }, { 0, 2, 8, 20 },
        { 0, 2, 9, 21 }, { 0, 4, 10, 23 }, { 1, 4, 11, 24 }, { 1, 4, 11, 24 }, { 1, 5, 13, 26 }, { 2, 5, 13, 27 },
        { 2, 6, 15, 29 }, { 2, 7, 15, 30 }, { 3, 8, 16, 31 }, { 4, 8, 18, 32 }, { 4, 9, 18, 33 }, { 5, 11, 20, 36 },
        { 6, 12, 22, 37 }, { 6, 12, 22, 38 }, { 8, 14, 24, 40 }, { 8, 15, 25, 41 }, { 10, 16, 27, 42 }, { 10, 18, 28, 45 },
        { 11, 18, 29, 45 }, { 14, 21, 31, 47 }, { 14, 22, 32, 48 }, { 14, 22, 33, 50 }, { 17, 24, 36, 52 }, { 17, 25, 36, 52 },
        { 18, 27, 39, 54 }, { 20, 29, 41, 56 }, { 21, 31, 42, 58 }, { 21, 31, 46, 60 }, { 27, 35, 46, 60 }, { 28, 37, 50, 63 },
        { 31, 38, 50, 64 }, { 34, 43, 53, 66 }, { 36, 45, 54, 67 }, { 41, 50, 60, 70 }, { 43, 51, 60, 71 }, { 45, 54, 63, 74 },
        { 48, 55, 64, 75 }, { 54, 60, 68, 78 }, { 55, 62, 71, 80 }, { 56, 63, 71, 80 }, { 64, 70, 76, 84 }, { 69, 74, 80, 86 },
        { 73, 78, 83, 88 }, { 74, 78, 84, 89 }, { 80, 84, 87, 91 }, { 83, 86, 90, 93 }, { 86, 89, 92, 95 }, { 91, 93, 95, 97 },
        { 92, 93, 95, 97 },
    };

    /// <summary>Per-run CD-HIT settings: alphabet, cutoff, word length and the aa1/aas/aan cutoffs.</summary>
    private sealed record CdHitContext(
        bool Nucleotide, double Threshold, int WordLength, double Aa1Cutoff, double AasCutoff, double AanCutoff);

    /// <summary>Required identities (aa1), band k-mers (aas) and shared words (aan) for one query.</summary>
    private readonly record struct CdHitRequired(int Aa1, int Aas, int Aan);

    /// <summary>A query's words (EncodeWords): sorted codes (−1 = EST word with N) and run counts.</summary>
    private sealed record CdHitWords(long[] Sorted, int[] RunCount);

    private static int CdHitNaaStatRow(double threshold)
    {
        int idx = (int)(threshold * 100) - CdHitNaaStatStartPercent;
        if (idx < 0) idx = 0;
        // CD-HIT never reads beyond its 100% row (it refuses -c > 1).
        if (idx > CdHitNaaStatTolerance2.GetLength(0) - 1) idx = CdHitNaaStatTolerance2.GetLength(0) - 1;
        return idx;
    }

    /// <summary>
    /// cd-hit-est uses word length 10 (main: options.NAA = 10). cd-hit uses 5 when
    /// Options::Validate accepts it for the cutoff (naa_stat[t-1][c][5-NAA] &gt;= 5), otherwise the
    /// longest accepted of 4, 3, 2 (the user guide's "-n 5 for 0.7~1.0, -n 4 for 0.6~0.7,
    /// -n 3 for 0.5~0.6, -n 2 for 0.4~0.5").
    /// </summary>
    private static CdHitContext CreateCdHitContext(bool nucleotide, double threshold)
    {
        if (nucleotide)
        {
            // DoClustering for EST: aas = 1-(1-c)*4, aan = 1-(1-c)*NAA (no cal_aax_cutoff).
            return new CdHitContext(true, threshold, CdHitNucleotideWordLength,
                threshold, 1 - (1 - threshold) * 4, 1 - (1 - threshold) * CdHitNucleotideWordLength);
        }

        int row = CdHitNaaStatRow(threshold);
        int naa = CdHitProteinWordLength;
        while (naa > 2 && CdHitNaaStatTolerance2[row, 5 - naa] < 5)
            naa--;

        // cal_aax_cutoff with tolerance 2.
        double aa2 = 1 - (1 - threshold) * 2;
        double aan = 1 - (1 - threshold) * naa;
        double d2 = CdHitNaaStatTolerance2[row, 3] / 100.0;
        double dn = CdHitNaaStatTolerance2[row, 5 - naa] / 100.0;
        return new CdHitContext(false, threshold, naa, threshold, d2 > aa2 ? d2 : aa2, dn > aan ? dn : aan);
    }

    /// <summary>
    /// WorkingParam::ComputeRequiredBases (identity branch) for the query with len_eff = its
    /// length, ss = 2 (cd-hit) / 4 (cd-hit-est); CheckOneEST then subtracts the number of words
    /// containing N (EncodeWords "skip") and floors each requirement at 1.
    /// </summary>
    private static CdHitRequired CdHitRequiredBases(int[] query, CdHitContext ctx)
    {
        int lenEff = query.Length;
        int ss = ctx.Nucleotide ? 4 : 2;
        int naa = ctx.WordLength;

        int requiredAa1 = (lenEff - ss) - (int)(ss * Math.Ceiling((1.0 - ctx.Aa1Cutoff) * lenEff));
        if (requiredAa1 < 0)
            requiredAa1 = 0;
        int requiredAas = requiredAa1;
        int requiredAan = (lenEff - naa) - (int)(naa * Math.Ceiling((1.0 - ctx.Aa1Cutoff) * lenEff));
        if (requiredAan < 0)
            requiredAan = 0;

        int aa1Old = (int)(ctx.Aa1Cutoff * lenEff) - ss + 1;
        int aasOld = (int)(ctx.AasCutoff * lenEff);
        int aanOld = (int)(ctx.AanCutoff * lenEff);

        double rest = (lenEff - naa) / (double)(lenEff * naa);
        double thd0 = 1.0 - rest;
        double fnew = 0, fold = 1;
        if (ctx.Threshold > thd0)
        {
            fnew = (ctx.Threshold - thd0) / rest;
            fold = 1.0 - fnew;
        }
        requiredAa1 = (int)(fnew * requiredAa1 + fold * aa1Old);
        requiredAas = (int)(fnew * requiredAas + fold * aasOld);
        requiredAan = (int)(fnew * requiredAan + fold * aanOld);

        if (ctx.Nucleotide)
        {
            int skip = 0;
            for (int w = 0; w + naa <= lenEff; w++)
            {
                for (int p = w; p < w + naa; p++)
                {
                    if (query[p] >= 4)
                    {
                        skip++;
                        break;
                    }
                }
            }
            requiredAan -= skip;
            requiredAas -= skip;
            requiredAa1 -= skip;
            if (requiredAan <= 0) requiredAan = 1;
            if (requiredAas <= 0) requiredAas = 1;
            if (requiredAa1 <= 0) requiredAa1 = 1;
        }
        return new CdHitRequired(requiredAa1, requiredAas, requiredAan);
    }

    /// <summary>
    /// CD-HIT's decision that <paramref name="query"/> is redundant to representative
    /// <paramref name="rep"/> (CheckOne/CheckOneEST): [with the word filter: at least
    /// required_aas k-mer hits in the chosen band] the band alignment succeeds, identities reach
    /// required_aa1, and identities / query length (single precision) &gt;= the cutoff. Two
    /// empty sequences are identical by convention; an empty and a non-empty one are not.
    /// </summary>
    private static bool IsCdHitRedundant(
        int[] query, int[] rep, CdHitContext ctx, CdHitRequired required, bool wordFilter)
    {
        if (query.Length == 0 || rep.Length == 0)
            return (query.Length == 0 && rep.Length == 0 ? 1.0 : 0.0) >= ctx.Threshold;

        // CheckOne/CheckOneEST: "if (best_sum < required_aas) continue;" before local_band_align.
        var (aligned, identities) = CdHitAlign(query, rep, ctx, required.Aa1, wordFilter ? required.Aas : 0);
        if (!aligned)
            return false;
        if (identities < required.Aa1)
            return false;
        // CheckOne/CheckOneEST: "tiden_pc = tiden_no / (float) len_eff1; if (tiden_pc <
        // options.cluster_thd) continue;" - single-precision identity against the double cutoff,
        // so e.g. 9/10 (0.9f = 0.89999998) is below -c 0.9 exactly as in CD-HIT.
        float identity = identities / (float)query.Length;
        return identity >= ctx.Threshold;
    }

    /// <summary>
    /// CD-HIT global identity of <paramref name="query"/> (the shorter or later sequence) to
    /// <paramref name="rep"/>: identities in CD-HIT's band alignment / query length; 0 when the
    /// band cannot be placed. Two empty sequences are 1.0, an empty and a non-empty one 0.0.
    /// </summary>
    private static double CdHitGlobalIdentity(int[] query, int[] rep, CdHitContext ctx)
    {
        if (query.Length == 0 && rep.Length == 0)
            return 1.0;
        if (query.Length == 0 || rep.Length == 0)
            return 0.0;
        var (aligned, identities) = CdHitAlign(query, rep, ctx, CdHitRequiredBases(query, ctx).Aa1, requiredBestSum: 0);
        return aligned ? identities / (double)query.Length : 0.0;
    }

    /// <summary>
    /// diag_test_aapn (protein, dipeptides) / diag_test_aapn_est (nucleotide, 4-mers without N)
    /// followed by local_band_align: whether the band alignment succeeded and its number of
    /// identical aligned residues (iden_no = count3 under -G 1). With fewer than
    /// <paramref name="requiredBestSum"/> k-mer hits in the band (best_sum) nothing is aligned.
    /// </summary>
    private static (bool Aligned, int Identities) CdHitAlign(
        int[] query, int[] rep, CdHitContext ctx, int requiredAa1, int requiredBestSum)
    {
        int len1 = query.Length, len2 = rep.Length;
        int bandWidth = CdHitBandWidth < len1 + len2 - 2 ? CdHitBandWidth : len1 + len2 - 2;

        var (bandLeft, bandCenter, bandRight, bestSum) =
            CdHitDiagonalBand(query, rep, ctx.Nucleotide, bandWidth, requiredAa1, ctx.Threshold);
        if (bestSum < requiredBestSum)
            return (false, 0);
        return CdHitLocalBandAlign(query, rep, ctx.Nucleotide, bandLeft, bandCenter, bandRight);
    }

    /// <summary>
    /// WorkingBuffer::EncodeWords: the query's words of length NAA (codes in residue-index order;
    /// EST words containing N are −1), sorted, with each run's count at its first index.
    /// </summary>
    private static CdHitWords CdHitEncodeWords(int[] seq, CdHitContext ctx)
    {
        int naa = ctx.WordLength;
        int aanNo = seq.Length - naa + 1;
        if (aanNo <= 0)
            return new CdHitWords(Array.Empty<long>(), Array.Empty<int>());

        var codes = new long[aanNo];
        for (int j = 0; j < aanNo; j++)
        {
            long code = 0;
            bool hasN = false;
            for (int t = 0; t < naa; t++)
            {
                int c = seq[j + t];
                if (ctx.Nucleotide && c >= 4)
                    hasN = true;
                code = code * 32 + c;
            }
            codes[j] = hasN ? -1 : code;
        }
        Array.Sort(codes);
        var runCount = new int[aanNo];
        for (int j = 0; j < aanNo; j++)
            runCount[j] = 1;
        for (int j = aanNo - 1; j > 0; j--)
        {
            if (codes[j] == codes[j - 1])
            {
                runCount[j - 1] += runCount[j];
                runCount[j] = 0;
            }
        }
        return new CdHitWords(codes, runCount);
    }

    /// <summary>
    /// WordTable::CountWords then the CheckOne candidate filter: representatives in the order they
    /// are first hit while scanning the query's sorted words, a representative first met when
    /// fewer than <paramref name="requiredAan"/> query words remain being ignored; each candidate's
    /// count is the sum over words of min(query count, representative count); candidates with
    /// fewer than <paramref name="requiredAan"/> shared words are skipped.
    /// </summary>
    private static IEnumerable<int> CdHitCandidates(
        CdHitWords words, Dictionary<long, List<(int Rep, int Count)>> table, int requiredAan)
    {
        int aanNo = words.Sorted.Length;
        var order = new List<int>();
        var counts = new Dictionary<int, int>();
        int j0 = 0;
        while (j0 < aanNo && words.Sorted[j0] < 0)
            j0++;
        for (; j0 < aanNo; j0++)
        {
            int queryCount = words.RunCount[j0];
            if (queryCount == 0)
                continue;
            if (!table.TryGetValue(words.Sorted[j0], out var row))
                continue;
            int rest = aanNo - j0 + 1;
            foreach (var (rep, repCount) in row)
            {
                int c = repCount < queryCount ? repCount : queryCount;
                if (counts.TryGetValue(rep, out int existing))
                {
                    counts[rep] = existing + c;
                }
                else
                {
                    if (rest < requiredAan)
                        continue;
                    counts[rep] = c;
                    order.Add(rep);
                }
            }
        }
        return order.Where(rep => counts[rep] >= requiredAan).ToList();
    }

    /// <summary>WordTable::AddWordCounts: index a new representative by its words (EST skips N words).</summary>
    private static void CdHitAddWordCounts(
        CdHitWords words, Dictionary<long, List<(int Rep, int Count)>> table, int rep, bool nucleotide)
    {
        for (int i = 0; i < words.Sorted.Length; i++)
        {
            int k = words.RunCount[i];
            if (k == 0)
                continue;
            long code = words.Sorted[i];
            if (nucleotide && code < 0)
                continue;
            if (!table.TryGetValue(code, out var row))
                table[code] = row = new List<(int Rep, int Count)>();
            row.Add((rep, k));
        }
    }

    private static (int BandLeft, int BandCenter, int BandRight, int BestSum) CdHitDiagonalBand(
        int[] query, int[] rep, bool nucleotide, int bandWidth, int requiredAa1, double threshold)
    {
        int len1 = query.Length, len2 = rep.Length;
        int nall = len1 + len2 - 1;
        int k = nucleotide ? 4 : 2;

        // ComputeAAP / ComputeAAP2: positions of each query k-mer (EST k-mers containing N skipped).
        var positions = new Dictionary<long, List<int>>();
        for (int j1 = 0; j1 + k <= len1; j1++)
        {
            if (!TryCdHitWord(query, j1, k, nucleotide, out long code))
                continue;
            if (!positions.TryGetValue(code, out var list))
                positions[code] = list = new List<int>();
            list.Add(j1);
        }

        // MAX_DIAG-sized buffers in CD-HIT; the scan below may read index nall (zero).
        var diagScore = new int[nall + 2];
        var diagScore2 = new int[nall + 2];
        int i1 = len1 - 1;
        for (int i = 0; i + k <= len2; i++, i1++)
        {
            if (!TryCdHitWord(rep, i, k, nucleotide, out long code))
                continue;
            int cpx = 1;
            for (int t = 0; t + 1 < k; t++)
                cpx += rep[i + t] != rep[i + t + 1] ? 1 : 0;
            if (!positions.TryGetValue(code, out var list))
                continue;
            foreach (int p in list)
            {
                diagScore[i1 - p]++;
                diagScore2[i1 - p] += cpx;
            }
        }

        int bandB = requiredAa1 - 1 >= 0 ? requiredAa1 - 1 : 0;
        int bandE = nall - bandB;
        int bandM = bandB + bandWidth - 1 < bandE ? bandB + bandWidth - 1 : bandE;
        int bestScore = 0, bestScore2 = 0, maxDiag2 = 0, imaxDiag = 0;
        for (int i = bandB; i <= bandM; i++)
        {
            bestScore += diagScore[i];
            bestScore2 += diagScore2[i];
            if (diagScore2[i] > maxDiag2)
            {
                maxDiag2 = diagScore2[i];
                imaxDiag = i;
            }
        }
        int from = bandB, end = bandM, score = bestScore, score2 = bestScore2;
        for (int kk = from, j = bandM + 1; j < bandE; j++, kk++)
        {
            score -= diagScore[kk];
            score += diagScore[j];
            score2 -= diagScore2[kk];
            score2 += diagScore2[j];
            if (score2 > bestScore2)
            {
                from = kk + 1;
                end = j;
                bestScore = score;
                bestScore2 = score2;
                if (diagScore2[j] > maxDiag2)
                {
                    maxDiag2 = diagScore2[j];
                    imaxDiag = j;
                }
            }
        }

        int mlen = imaxDiag;
        if (imaxDiag > len1)
            mlen = nall - imaxDiag;
        int emax = (int)((1.0 - threshold) * mlen) + 1;
        for (int j = from; j < imaxDiag; j++)
        {
            if ((imaxDiag - j) > emax || diagScore[j] < 1)
            {
                bestScore -= diagScore[j];
                from++;
            }
            else break;
        }
        for (int j = end; j > imaxDiag; j--)
        {
            if ((j - imaxDiag) > emax || diagScore[j] < 1)
            {
                bestScore -= diagScore[j];
                end--;
            }
            else break;
        }

        return (from - len1 + 1, imaxDiag - len1 + 1, end - len1 + 1, bestScore);
    }

    private static bool TryCdHitWord(int[] seq, int start, int k, bool nucleotide, out long code)
    {
        code = 0;
        for (int t = 0; t < k; t++)
        {
            int c = seq[start + t];
            if (nucleotide && c >= 4)
                return false;
            code = code * 32 + c;
        }
        return true;
    }

    private const int DpNone = 0, DpLeftTop = 1, DpLeft = 2, DpTop = 3;

    /// <summary>
    /// local_band_align (cdhit-common.c++): banded dynamic programming of the query (rows)
    /// against the representative over diagonals [bandLeft, bandRight]; leading end gaps cost a
    /// gap extension per residue, a gap touching the last row/column opens at the extension
    /// cost, matches gain a 4/3/2/1 bonus by distance to the best diagonal; the traceback from
    /// the band's last cell counts identical aligned pairs (count3).
    /// </summary>
    private static (bool Aligned, int Identities) CdHitLocalBandAlign(
        int[] seq1, int[] seq2, bool nucleotide, int bandLeft, int bandCenter, int bandRight)
    {
        int len1 = seq1.Length, len2 = seq2.Length;
        if (bandRight >= len2 || bandLeft <= -len1 || bandLeft > bandRight)
            return (false, 0);

        var matrix = nucleotide ? CdHitNucleotideMatrix : CdHitProteinMatrix;
        long gapOpen = nucleotide ? CdHitNucleotideGapOpen : CdHitProteinGapOpen;
        long extGap = CdHitGapExtension;

        int bandWidth = bandRight - bandLeft + 1;
        int bandWidth1 = bandWidth + 1;
        var scoreMat = new long[len1 + 1, bandWidth1];
        var backMat = new int[len1 + 1, bandWidth1];

        if (bandLeft < 0)
        {
            int tband = bandRight < 0 ? bandRight : 0;
            for (int k = bandLeft; k <= tband; k++)
            {
                int i = -k;
                int j1 = k - bandLeft;
                scoreMat[i, j1] = extGap * i;
                backMat[i, j1] = DpTop;
            }
            backMat[-tband, tband - bandLeft] = DpNone;
        }

        if (bandRight >= 0)
        {
            int tband = bandLeft > 0 ? bandLeft : 0;
            for (int j = tband; j <= bandRight; j++)
            {
                int j1 = j - bandLeft;
                scoreMat[0, j1] = extGap * j;
                backMat[0, j1] = DpLeft;
            }
            backMat[0, tband - bandLeft] = DpNone;
        }

        int maxDiag = bandCenter - bandLeft;
        int[] extraScore = { 4, 3, 2, 1 };
        for (int i = 1; i <= len1; i++)
        {
            int jStart = 1 - bandLeft - i;
            int jEnd = len2 - bandLeft - i;
            if (jStart < 0) jStart = 0;
            if (jEnd >= bandWidth) jEnd = bandWidth;
            for (int j1 = jStart; j1 <= jEnd; j1++)
            {
                int j = j1 + i + bandLeft;
                long sij = matrix[seq1[i - 1], seq2[j - 1]];
                int extra = extraScore[Math.Abs(j1 - maxDiag) & 3];
                if (sij > 0)
                    sij += extra;

                int back = DpLeftTop;
                long best = scoreMat[i - 1, j1] + sij;
                long gap0 = (i == len1) || (j == len2) ? extGap : gapOpen;
                if (j1 > 0)
                {
                    long gap = backMat[i, j1 - 1] == DpLeft ? extGap : gap0;
                    long s = scoreMat[i, j1 - 1] + gap;
                    if (s > best)
                    {
                        back = DpLeft;
                        best = s;
                    }
                }
                if (j1 + 1 < bandWidth)
                {
                    long gap = backMat[i - 1, j1 + 1] == DpTop ? extGap : gap0;
                    long s = scoreMat[i - 1, j1 + 1] + gap;
                    if (s > best)
                    {
                        back = DpTop;
                        best = s;
                    }
                }
                scoreMat[i, j1] = best;
                backMat[i, j1] = back;
            }
        }

        int ci, cj;
        if (len2 - bandLeft < len1)
        {
            ci = len2 - bandLeft;
            cj = len2;
        }
        else if (len1 + bandRight < len2)
        {
            ci = len1;
            cj = len1 + bandRight;
        }
        else
        {
            ci = len1;
            cj = len2;
        }
        int cj1 = cj - ci - bandLeft;

        // Traceback: count3 = identical aligned pairs (iden_no under -G 1). Residues are never
        // masked (EST masks codes > 4; na2idx codes are <= 4). The lowest/highest running scores
        // give the aligned region's begin/end, whose unmatched head + tail is then checked
        // against -U (99999999), -uS and -uL (1.0) as in CD-HIT.
        long smin = scoreMat[ci, cj1], smax = smin - 1;
        int begin1 = 0, begin2 = 0, end1 = 0, end2 = 0;
        int identities = 0;
        int backPtr = backMat[ci, cj1];
        while (backPtr != DpNone)
        {
            long score = scoreMat[ci, cj1];
            switch (backPtr)
            {
                case DpTop:
                    if (score < smin)
                    {
                        smin = score;
                        begin1 = ci;
                        begin2 = cj;
                    }
                    ci -= 1;
                    cj1 += 1;
                    break;
                case DpLeft:
                    if (score < smin)
                    {
                        smin = score;
                        begin1 = ci;
                        begin2 = cj;
                    }
                    cj1 -= 1;
                    cj -= 1;
                    break;
                default:
                    ci -= 1;
                    cj -= 1;
                    bool match = seq1[ci] == seq2[cj];
                    if (score > smax)
                    {
                        smax = score;
                        end1 = ci;
                        end2 = cj;
                    }
                    if (match)
                        identities++;
                    if (score < smin)
                    {
                        int mm = match ? 0 : 1;
                        smin = score;
                        begin1 = ci + mm;
                        begin2 = cj + mm;
                    }
                    break;
            }
            backPtr = backMat[ci, cj1];
        }

        int umTail1 = len1 - 1 - end1;
        int umTail2 = len2 - 1 - end2;
        int umHead = begin1 < begin2 ? begin1 : begin2;
        int umTail = umTail1 < umTail2 ? umTail1 : umTail2;
        int umLen = umHead + umTail;
        if (umLen > 99999999 || umLen > len1 * 1.0 || umLen > len2 * 1.0)
            return (false, identities);

        return (true, identities);
    }

    #endregion

    #endregion

    #region Gene Presence/Absence Matrix

    /// <summary>
    /// Clusters <paramref name="genomes"/> as
    /// <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, GeneSequenceType, bool, bool)"/>
    /// does and returns <see cref="CreatePresenceAbsenceMatrix"/> of the clusters. Cheaper than the two calls: the
    /// clusters' average identities (an alignment of every pair of members), which the matrix does not hold, are not computed.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence). Null/empty → no rows.</param>
    /// <param name="identityThreshold">CD-HIT global identity cutoff (default 0.9).</param>
    /// <param name="sequenceType">Alphabet (CD-HIT vs CD-HIT-EST).</param>
    /// <param name="emulateCdHitWordFilter">CD-HIT's word index, short-word filter and candidate order.</param>
    /// <param name="compareBothStrands">Nucleotide genes: cd-hit-est <c>-r 1</c>.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="identityThreshold"/> is outside [0,1] or NaN.</exception>
    public static IReadOnlyList<GenePresenceRow> ClusterPresenceAbsence(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = DefaultIdentityThreshold,
        GeneSequenceType sequenceType = GeneSequenceType.Auto,
        bool emulateCdHitWordFilter = false,
        bool compareBothStrands = true)
    {
        ArgumentGuard.ThrowIfNotFraction(identityThreshold);
        if (genomes == null || genomes.Count == 0)
            return Array.Empty<GenePresenceRow>();

        var clusters = ClusterGenesIterator(
            genomes, identityThreshold, sequenceType, emulateCdHitWordFilter, compareBothStrands,
            computeAverageIdentity: false).ToList();
        return CreatePresenceAbsenceMatrix(genomes, clusters).ToList();
    }

    /// <summary>
    /// Creates a gene presence/absence matrix: one row per genome, one column per gene
    /// cluster. A cluster is present in a genome when at least one of its member genes
    /// comes from that genome, i.e. when the genome is listed in the cluster's
    /// <see cref="GeneCluster.GenomeIds"/> (micropan <c>panMatrix()</c>: cell [i,j] = number of
    /// members genome i has in cluster j, binarised; Roary gene_presence_absence: the
    /// isolate contributes a gene to the cluster). Membership is keyed by the member's genome,
    /// not by gene identifier, so identical gene names used in different genomes (e.g.
    /// "dnaA") never mark a cluster present in a genome that contributed no member to it.
    /// </summary>
    /// <param name="genomes">Genome id → genes; supplies the matrix rows (one per genome, in
    /// dictionary order). Gene lists themselves are not consulted.</param>
    /// <param name="clusters">Gene clusters (matrix columns), e.g. from <see cref="ClusterGenes"/>.</param>
    public static IEnumerable<GenePresenceRow> CreatePresenceAbsenceMatrix(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> clusters)
    {
        var clusterList = clusters.ToList();
        var clusterGenomes = clusterList
            .Select(c => new HashSet<string>(c.GenomeIds ?? Array.Empty<string>()))
            .ToList();

        foreach (var genomeId in genomes.Keys)
        {
            var presence = new Dictionary<string, bool>();

            // Columns are cluster ids: entries repeating an id are one column (union).
            for (int i = 0; i < clusterList.Count; i++)
            {
                string id = clusterList[i].ClusterId;
                presence[id] = clusterGenomes[i].Contains(genomeId) || presence.GetValueOrDefault(id);
            }

            int presentCount = presence.Values.Count(v => v);

            yield return new GenePresenceRow(
                GenomeId: genomeId,
                GenePresence: presence,
                TotalGenes: presence.Count,
                PresentGenes: presentCount);
        }
    }

    #endregion

    #region Pan-Genome Statistics

    /// <summary>
    /// Genome fluidity (Kislyuk et al., 2011):
    /// <c>φ = [2/(N(N−1))]·Σ_{k&lt;l} (U_k + U_l)/(M_k + M_l)</c>, where U_k is the number of
    /// gene clusters of genome k absent from genome l and M_k the number of clusters in k.
    /// A pair of two empty genomes (M_k + M_l = 0) has an undefined term (micropan
    /// <c>fluidity()</c> would yield NaN); such pairs are excluded from the average, which is
    /// then taken over the defined pairs only. N &lt; 2 (no pairs) gives 0.
    /// </summary>
    private static double CalculateGenomeFluidity(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> clusters)
    {
        var genomeList = genomes.Keys.ToList();
        if (genomeList.Count < 2)
            return 0;

        var clusterList = clusters.ToList();

        // Build genome to cluster map
        var genomeToClusterIds = new Dictionary<string, HashSet<string>>();
        foreach (var genomeId in genomeList)
        {
            genomeToClusterIds[genomeId] = new HashSet<string>();
        }

        foreach (var cluster in clusterList)
        {
            foreach (var genomeId in cluster.GenomeIds)
            {
                if (genomeToClusterIds.TryGetValue(genomeId, out HashSet<string>? value))
                {
                    value.Add(cluster.ClusterId);
                }
            }
        }

        double totalFluidity = 0;
        int pairCount = 0;

        for (int i = 0; i < genomeList.Count; i++)
        {
            for (int j = i + 1; j < genomeList.Count; j++)
            {
                var set1 = genomeToClusterIds[genomeList[i]];
                var set2 = genomeToClusterIds[genomeList[j]];

                int unique = set1.Except(set2).Count() + set2.Except(set1).Count();
                int total = set1.Count + set2.Count;

                if (total > 0)
                {
                    totalFluidity += (double)unique / total;
                    pairCount++;
                }
            }
        }

        return pairCount > 0 ? totalFluidity / pairCount : 0;
    }

    // The Heaps decay exponent is only identifiable when the pooled new-gene curve has at
    // least two distinct abscissae N = 2, 3 (micropan heaps() fits x = 2:ng). With fewer
    // than 3 genomes every point sits at N = 2, so n(2) = K·2^(-alpha) fixes only the
    // product K·2^(-alpha) and alpha is undetermined; the conservative default is Closed.
    private const int MinGenomesForOpennessFit = 3;

    /// <summary>
    /// Determines whether the pan-genome is open or closed with the Heaps' law decay
    /// exponent of the new-gene-discovery curve (Tettelin et al., 2008), delegating to the
    /// canonical micropan <c>heaps()</c> implementation <see cref="FitHeapsLaw(IEnumerable{GenePresenceRow}, int)"/>:
    /// the new-gene curve of the already-computed clusters is averaged over all genome
    /// orderings and <c>n(N) = K·N^(-alpha)</c> is fitted to it. Open when alpha &lt; 1, closed otherwise ("If alpha&lt;1.0 the
    /// pan-genome is open, if alpha&gt;1.0 it is closed"). The call is invariant to the
    /// order in which genomes are supplied, as a population property must be.
    /// </summary>
    private static PanGenomeType DeterminePanGenomeType(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IReadOnlyList<GeneCluster> clusters)
    {
        if (genomes.Count < MinGenomesForOpennessFit || clusters.Count == 0)
            return PanGenomeType.Closed;

        var fit = FitHeapsLaw(CreatePresenceAbsenceMatrix(genomes, clusters));
        return fit.IsOpen ? PanGenomeType.Open : PanGenomeType.Closed;
    }

    // micropan heaps() classification rule (Tettelin et al., 2008): the pan-genome is
    // OPEN when the decay exponent alpha < 1 and CLOSED when alpha > 1.
    private const double HeapsAlphaOpenThreshold = 1.0;

    // Lower/upper bounds on the fitted parameters, copied verbatim from the micropan
    // heaps() reference implementation:
    //   optim(p0, objectFun, ..., lower = c(0, 0), upper = c(10000, 2))
    // i.e. Intercept K in [0, 10000] and decay exponent alpha in [0, 2].
    private const double HeapsInterceptLowerBound = 0.0;
    private const double HeapsInterceptUpperBound = 10000.0;
    private const double HeapsAlphaLowerBound = 0.0;
    private const double HeapsAlphaUpperBound = 2.0;

    // Heaps' law is fit to new-gene counts at genome indices N = 2, 3, ... ; the first
    // genome has no predecessor against which "new" can be defined (micropan: x = 2:ng).
    private const int HeapsFirstFittedIndex = 2;

    // Default: average the new-gene curve over ALL genome orderings (closed form), i.e. the
    // n.perm -> infinity limit of micropan heaps() ("n.perm should be as large as possible").
    private const int AllGenomeOrderings = 0;

    // micropan's start value for alpha (p0 = c(mean(y at x==2), 1)); also reported when the
    // data do not determine alpha (see FitHeapsCurve).
    private const double HeapsAlphaStart = 1.0;

    // Deterministic RNG seed so a sampled (permutations > 0) fit is reproducible.
    private const int HeapsPermutationSeed = 42;

    /// <summary>
    /// Fits Heaps' law to the pan-genome new-gene-discovery curve from a gene
    /// presence/absence matrix, following the micropan <c>heaps()</c> reference
    /// implementation (Tettelin et al., 2008): the number of new gene clusters contributed by
    /// the N-th genome is modelled as <c>n(N) = K · N^(-alpha)</c> and fitted for N = 2..G by
    /// minimizing <c>J = sqrt(Σ (y − K·x^(−alpha))²) / |x|</c> over K ∈ [0,10000],
    /// alpha ∈ [0,2].
    /// </summary>
    /// <param name="matrix">
    /// Gene presence/absence rows (one per genome), e.g. from
    /// <see cref="CreatePresenceAbsenceMatrix"/>. A cluster is present in a genome when its
    /// entry in <see cref="GenePresenceRow.GenePresence"/> is <c>true</c>.
    /// </param>
    /// <param name="permutations">
    /// 0 (default, also any negative value): y is the mean new-gene count over <em>all</em> G!
    /// genome orderings, computed in closed form (Tettelin et al., 2005 average over every
    /// ordering; hypergeometric rarefaction, as vegan <c>specaccum(method="exact")</c>). This
    /// is the limit of micropan's estimator for n.perm → ∞ and does not depend on the row
    /// order. A positive value samples that many orderings as micropan's <c>n.perm</c> does
    /// (fixed seed): 1 uses the given row order only; larger values shuffle the rows sorted
    /// by genome id (micropan <c>panMatrix()</c> row order).
    /// </param>
    /// <returns>The fitted Intercept (K), decay exponent (alpha), open/closed flag, and a
    /// predictor for new genes at the N-th genome. When alpha is not determined by the data
    /// (only two genomes, or no new cluster at any N) alpha is 1 (micropan's start value,
    /// neither open nor closed; <see cref="HeapsLawFit.IsOpen"/> is false). Fewer than two
    /// genomes gives an all-zero fit.</returns>
    public static HeapsLawFit FitHeapsLaw(
        IEnumerable<GenePresenceRow> matrix,
        int permutations = AllGenomeOrderings)
    {
        var rows = matrix?.ToList() ?? new List<GenePresenceRow>();
        if (rows.Count < HeapsFirstFittedIndex)
            return EmptyHeapsFit();

        // Sampled orderings must not depend on the order the genomes were supplied in.
        if (permutations > 1)
            rows = rows.OrderBy(r => r.GenomeId, StringComparer.Ordinal).ToList();

        var presence = BinaryPresence(rows);
        if (presence[0].Length == 0)
            return EmptyHeapsFit();

        var x = new List<double>();
        var y = new List<double>();
        if (permutations <= AllGenomeOrderings)
        {
            var expected = ExpectedNewGeneCurve(presence);
            for (int k = 0; k < expected.Length; k++)
            {
                x.Add(HeapsFirstFittedIndex + k);
                y.Add(expected[k]);
            }
        }
        else
        {
            // Pooled points, micropan: x = rep(2:ng, n.perm), y = stacked new-gene counts.
            foreach (var curve in SampledNewGeneCurves(presence, permutations))
            {
                for (int k = 0; k < curve.Length; k++)
                {
                    x.Add(HeapsFirstFittedIndex + k);
                    y.Add(curve[k]);
                }
            }
        }

        return FitHeapsCurve(x, y, genomeCount: rows.Count);
    }

    /// <summary>
    /// Convenience overload that clusters <paramref name="genomes"/> into ortholog groups,
    /// builds the presence/absence matrix, and fits Heaps' law (micropan <c>heaps()</c>;
    /// Tettelin et al., 2008). See <see cref="FitHeapsLaw(IEnumerable{GenePresenceRow}, int)"/>.
    /// </summary>
    public static HeapsLawFit FitHeapsLaw(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = DefaultIdentityThreshold,
        int permutations = AllGenomeOrderings)
    {
        ArgumentGuard.ThrowIfNotFraction(identityThreshold);
        if (genomes == null || genomes.Count == 0)
            return EmptyHeapsFit();

        return FitHeapsLaw(ClusterPresenceAbsence(genomes, identityThreshold), permutations);
    }

    /// <summary>
    /// Binary presence vector per genome over the union of cluster columns
    /// (micropan: <c>pan.matrix[pan.matrix &gt; 0] &lt;- 1</c>).
    /// </summary>
    private static bool[][] BinaryPresence(IReadOnlyList<GenePresenceRow> rows)
    {
        var clusterIds = rows
            .SelectMany(r => r.GenePresence.Keys)
            .Distinct()
            .ToList();

        return rows
            .Select(r => clusterIds
                .Select(c => r.GenePresence.TryGetValue(c, out bool p) && p)
                .ToArray())
            .ToArray();
    }

    /// <summary>
    /// Element k is the number of clusters present in exactly k of the G genomes (k = 0..G).
    /// </summary>
    private static int[] ClustersByOccupancy(bool[][] presence)
    {
        var counts = new int[presence.Length + 1];
        for (int c = 0; c < presence[0].Length; c++)
            counts[presence.Count(row => row[c])]++;
        return counts;
    }

    /// <summary>
    /// Mean number of new clusters at positions N = 2..G over all G! genome orderings.
    /// A cluster present in k of G genomes first appears at position N with probability
    /// C(G−N, k−1)/C(G, k) = [Π_{i=0}^{N−2} (G−k−i)/(G−i)] · k/(G−N+1).
    /// </summary>
    private static double[] ExpectedNewGeneCurve(bool[][] presence)
    {
        int genomeCount = presence.Length;
        var clustersByOccupancy = ClustersByOccupancy(presence);

        var expected = new double[genomeCount - 1];
        for (int k = 1; k <= genomeCount; k++)
        {
            if (clustersByOccupancy[k] == 0)
                continue;

            double notYetSeen = (double)(genomeCount - k) / genomeCount; // after position 1
            for (int n = HeapsFirstFittedIndex; n <= genomeCount && notYetSeen > 0; n++)
            {
                int remaining = genomeCount - n + 1;
                expected[n - HeapsFirstFittedIndex] += clustersByOccupancy[k] * notYetSeen * k / remaining;
                notYetSeen *= (double)(remaining - k) / remaining;
            }
        }

        return expected;
    }

    /// <summary>
    /// Per-ordering counts of newly observed clusters (micropan
    /// <c>rowSums((cm == 1)[2:ng,] &amp; (cm == 0)[1:(ng-1),])</c>). With one permutation the
    /// given row order is used; otherwise every ordering is a Fisher-Yates shuffle.
    /// </summary>
    private static IEnumerable<int[]> SampledNewGeneCurves(bool[][] presence, int permutations)
    {
        int genomeCount = presence.Length;
        var random = new Random(HeapsPermutationSeed);

        for (int perm = 0; perm < permutations; perm++)
        {
            int[] order = Enumerable.Range(0, genomeCount).ToArray();
            if (permutations > 1)
            {
                for (int i = genomeCount - 1; i > 0; i--)
                {
                    int j = random.Next(i + 1);
                    (order[i], order[j]) = (order[j], order[i]);
                }
            }

            var seen = (bool[])presence[order[0]].Clone();
            var newCounts = new int[genomeCount - 1]; // for positions 2..G
            for (int pos = 1; pos < genomeCount; pos++)
            {
                int added = 0;
                var pv = presence[order[pos]];
                for (int c = 0; c < seen.Length; c++)
                {
                    if (pv[c] && !seen[c])
                    {
                        seen[c] = true;
                        added++;
                    }
                }
                newCounts[pos - 1] = added;
            }
            yield return newCounts;
        }
    }

    /// <summary>
    /// Fits n(N) = K · N^(-alpha) to the (N, new-gene-count) points with micropan's
    /// <c>heaps()</c> objective, bounds and start values.
    /// </summary>
    private static HeapsLawFit FitHeapsCurve(List<double> x, List<double> y, int genomeCount)
    {
        // micropan start values: p0 = c(mean(y at x==2), 1).
        double meanAtFirst = y.Where((_, i) => x[i] == HeapsFirstFittedIndex).Average();
        double intercept, alpha;

        if (genomeCount == HeapsFirstFittedIndex || y.All(v => v == 0))
        {
            // Alpha is not identifiable: with x = {2} only the product K·2^(-alpha) is
            // fixed, and an all-zero curve fits K = 0 with any alpha.
            alpha = HeapsAlphaStart;
            intercept = Math.Min(y.Average() * Math.Pow(HeapsFirstFittedIndex, alpha), HeapsInterceptUpperBound);
        }
        else
        {
            (intercept, alpha) = MinimizeHeapsObjective(x, y, meanAtFirst, HeapsAlphaStart);
        }

        bool isOpen = alpha < HeapsAlphaOpenThreshold;
        Func<int, double> predictor = n => intercept * Math.Pow(n, -alpha);
        return new HeapsLawFit(intercept, alpha, isOpen, predictor);
    }

    private static HeapsLawFit EmptyHeapsFit()
    {
        // Below 2 genomes (or no clusters) the new-gene curve is undefined: report a
        // degenerate, closed fit with a zero predictor rather than inventing parameters.
        return new HeapsLawFit(0, 0, IsOpen: false, n => 0);
    }

    /// <summary>
    /// Heaps' law least-squares objective from micropan heaps():
    /// <c>J(K, alpha) = sqrt(Σ (y − K·x^(−alpha))²) / |x|</c>.
    /// </summary>
    private static double HeapsObjective(IReadOnlyList<double> x, IReadOnlyList<double> y,
        double k, double alpha)
    {
        double ss = 0;
        for (int i = 0; i < x.Count; i++)
        {
            double yHat = k * Math.Pow(x[i], -alpha);
            double r = y[i] - yHat;
            ss += r * r;
        }
        return Math.Sqrt(ss) / x.Count;
    }

    /// <summary>
    /// Bounded minimization of the Heaps' law objective over K ∈ [0,10000], alpha ∈ [0,2]
    /// (the micropan optim() bounds). Deterministic coordinate descent with geometric
    /// step refinement from the micropan start point; for data lying exactly on a power
    /// curve within the bounds it recovers the analytic (K, alpha) to machine precision.
    /// </summary>
    private static (double K, double Alpha) MinimizeHeapsObjective(
        IReadOnlyList<double> x, IReadOnlyList<double> y, double k0, double alpha0)
    {
        double k = Math.Clamp(k0, HeapsInterceptLowerBound, HeapsInterceptUpperBound);
        double alpha = Math.Clamp(alpha0, HeapsAlphaLowerBound, HeapsAlphaUpperBound);
        double best = HeapsObjective(x, y, k, alpha);

        double kStep = Math.Max(k, 1.0);
        double alphaStep = HeapsAlphaUpperBound;
        const double minStep = 1e-12;
        const int maxIterations = 200_000;

        int iterations = 0;
        while ((kStep > minStep || alphaStep > minStep) && iterations < maxIterations)
        {
            bool improved = false;
            foreach (double dk in new[] { kStep, -kStep })
            {
                double nk = Math.Clamp(k + dk, HeapsInterceptLowerBound, HeapsInterceptUpperBound);
                double j = HeapsObjective(x, y, nk, alpha);
                if (j < best) { best = j; k = nk; improved = true; }
            }
            foreach (double da in new[] { alphaStep, -alphaStep })
            {
                double na = Math.Clamp(alpha + da, HeapsAlphaLowerBound, HeapsAlphaUpperBound);
                double j = HeapsObjective(x, y, k, na);
                if (j < best) { best = j; alpha = na; improved = true; }
            }
            if (!improved)
            {
                kStep *= 0.5;
                alphaStep *= 0.5;
            }
            iterations++;
        }

        return (k, alpha);
    }

    #endregion

    #region Core Genome Analysis

    /// <summary>
    /// Returns the core gene clusters: those present in at least <paramref name="threshold"/>
    /// of the <paramref name="totalGenomes"/> genomes, i.e. <c>GenomeCount / totalGenomes &gt;= threshold</c>
    /// (Roary core: "a gene being in at least 99% of samples"; Page et al., 2015). Same rule
    /// as the core partition of <see cref="ConstructPanGenome"/>. totalGenomes &lt;= 0 → none.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is outside [0,1] or NaN.</exception>
    public static IEnumerable<GeneCluster> GetCoreGeneClusters(
        IEnumerable<GeneCluster> clusters,
        int totalGenomes,
        double threshold = 0.99)
    {
        ArgumentGuard.ThrowIfNotFraction(threshold);
        // Roary core definition (Page et al., 2015): present in at least `threshold` of the
        // genomes, i.e. occupancy/totalGenomes >= threshold (a fractional test, not
        // floor(threshold*totalGenomes)).
        return clusters.Where(c => IsCoreOccupancy(c.GenomeCount, totalGenomes, threshold));
    }

    /// <summary>
    /// Returns one genome's row of the core genome alignment: for every core cluster, in the
    /// given order, that genome's row of the cluster's multiple alignment, concatenated
    /// (Roary <c>MergeMultifastaAlignments</c>; Page et al., 2015). All rows have the same length.
    /// See <see cref="CreateCoreGenomeAlignments"/>. Unknown <paramref name="genomeId"/> → "".
    /// </summary>
    public static string CreateCoreGenomeAlignment(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> coreClusters,
        string genomeId)
    {
        if (!genomes.ContainsKey(genomeId))
            return "";

        return CreateCoreGenomeAlignments(genomes, coreClusters)[genomeId];
    }

    /// <summary>
    /// Builds the core genome alignment of all genomes. Each core cluster's members are aligned
    /// (by default with <see cref="AlignGeneSequences"/>) and the per-cluster alignments are
    /// concatenated in cluster order; a genome without a member of a cluster is padded with gaps
    /// of that cluster's alignment width, and clusters in which a genome has two or more genes
    /// (paralogs) are left out, as in Roary (<c>MergeMultifastaAlignments</c>,
    /// <c>ExtractCoreGenesFromSpreadsheet</c> without <c>allow_paralogs</c>).
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence).</param>
    /// <param name="coreClusters">Core clusters, e.g. from <see cref="GetCoreGeneClusters"/>.</param>
    /// <param name="aligner">
    /// Multiple aligner: unaligned member sequences → equal-length rows in the same order
    /// (e.g. a MAFFT run). Null = <see cref="AlignGeneSequences"/>.
    /// </param>
    /// <returns>Genome id → aligned row (every genome of <paramref name="genomes"/>).</returns>
    public static IReadOnlyDictionary<string, string> CreateCoreGenomeAlignments(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> coreClusters,
        Func<IReadOnlyList<string>, IReadOnlyList<string>>? aligner = null)
    {
        ArgumentNullException.ThrowIfNull(genomes);
        ArgumentNullException.ThrowIfNull(coreClusters);

        var index = IndexGenes(genomes);
        var owners = IndexOwners(index);
        var rows = genomes.Keys.ToDictionary(g => g, _ => new StringBuilder());

        foreach (var cluster in coreClusters)
        {
            var members = ResolveSingleCopyMembers(cluster, index, owners);
            if (members == null || members.Select(m => m.GenomeId).Distinct().Count() != members.Count)
                continue; // paralogs or unresolvable gene ids

            var aligned = AlignMembers(members.Select(m => m.Sequence).ToList(), aligner);
            int width = aligned.Count > 0 ? aligned[0].Length : 0;
            var byGenome = new Dictionary<string, string>(members.Count);
            for (int i = 0; i < members.Count; i++)
                byGenome[members[i].GenomeId] = aligned[i];

            foreach (var (genomeId, row) in rows)
            {
                if (byGenome.TryGetValue(genomeId, out var segment))
                    row.Append(segment);
                else
                    row.Append('-', width);
            }
        }

        return rows.ToDictionary(r => r.Key, r => r.Value.ToString());
    }

    #endregion

    #region Accessory Genome Analysis

    /// <summary>
    /// Lists accessory (shell) clusters under the strict Tettelin et al. (2005, 2008)
    /// definition — present in more than one but not all genomes (<c>1 &lt; GenomeCount &lt; totalGenomes</c>) —
    /// with their frequency <c>GenomeCount / totalGenomes</c>. Strain-specific clusters
    /// (GenomeCount = 1) are reported by <see cref="FindGenomeSpecificGenes"/>. Note: this uses
    /// the strict core (present in all genomes); <see cref="ConstructPanGenome"/> with
    /// coreFraction &lt; 1 counts near-universal clusters (e.g. 99/100) as core instead.
    /// </summary>
    public static IEnumerable<(string ClusterId, IReadOnlyList<string> GenomesWithGene, double Frequency)>
        AnalyzeAccessoryGenes(
            IEnumerable<GeneCluster> clusters,
            int totalGenomes)
    {
        return clusters
            .Where(c => c.GenomeCount > 1 && c.GenomeCount < totalGenomes)
            .Select(c => (
                c.ClusterId,
                c.GenomeIds,
                (double)c.GenomeCount / totalGenomes));
    }

    /// <summary>
    /// Finds strain-specific (unique) gene clusters — clusters present in exactly one genome
    /// (Tettelin et al., 2005) — grouped by that genome. Only genomes with at least one
    /// unique cluster are returned; the values are cluster identifiers.
    /// </summary>
    public static IEnumerable<(string GenomeId, IReadOnlyList<string> UniqueGeneIds)>
        FindGenomeSpecificGenes(
            IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
            IEnumerable<GeneCluster> clusters)
    {
        var uniqueClusters = clusters.Where(c => c.GenomeCount == 1).ToList();

        var genomeToUnique = new Dictionary<string, List<string>>();
        foreach (var genomeId in genomes.Keys)
        {
            genomeToUnique[genomeId] = new List<string>();
        }

        foreach (var cluster in uniqueClusters)
        {
            var genomeId = cluster.GenomeIds[0];
            if (genomeToUnique.TryGetValue(genomeId, out List<string>? value))
            {
                value.Add(cluster.ClusterId);
            }
        }

        return genomeToUnique
            .Where(kv => kv.Value.Count > 0)
            .Select(kv => (kv.Key, (IReadOnlyList<string>)kv.Value));
    }

    #endregion

    #region Phylogenetic Marker Selection

    // Default cap on the number of returned markers (a library default, not taken from a tool).
    private const int DefaultMaxMarkers = 100;

    // A column is parsimony-informative only when at least two distinct states each occur
    // in at least this many sequences (Zvelebil & Baum 2008, "Understanding Bioinformatics";
    // IQ-TREE Alignment::computeConst: ">= 2 states, each appearing at least twice").
    private const int MinSequencesPerState = 2;

    // A parsimony-informative column needs at least this many distinct character states
    // (Zvelebil & Baum 2008): monomorphic columns carry no phylogenetic signal.
    private const int MinDistinctStates = 2;

    // A marker must have at least one parsimony-informative site: without one its alignment
    // supports every tree topology equally under parsimony.
    private const int MinInformativeSites = 1;

    // The character states of an alignment column (IQ-TREE buildStateMap): the four bases
    // (U = T) or the twenty amino acids. Gaps, N/X/?, ambiguity codes and any other symbol are
    // missing data, not states.
    private const string NucleotideStates = "ACGTU";
    private const string AminoAcidStates = "ACDEFGHIKLMNPQRSTVWY";

    // NCBI BLASTN defaults (-task blastn: reward 2, penalty -3, gapopen 5, gapextend 2; a gap of
    // length k costs 5 + 2k, the library's GapOpen + k*GapExtend convention). Protein members are
    // scored with the same match/mismatch values (no substitution matrix).
    private static readonly ScoringMatrix GeneAlignmentScoring = new(
        Match: 2, Mismatch: -3, GapOpen: -5, GapExtend: -2);

    /// <summary>
    /// Counts the parsimony-informative sites in a multiple sequence alignment. A column
    /// is parsimony-informative when at least two different character states each occur in at
    /// least two sequences (Zvelebil &amp; Baum, <em>Understanding Bioinformatics</em>, 2008; the
    /// count IQ-TREE reports). States are case-insensitive bases (U = T) or the 20 amino acids;
    /// gaps, N/X/?, ambiguity codes and other symbols are missing data. Equivalent to
    /// <see cref="CountParsimonyInformativeSites(IReadOnlyList{string}, GeneSequenceType)"/>
    /// with <see cref="GeneSequenceType.Auto"/>.
    /// </summary>
    /// <param name="alignedSequences">
    /// Aligned sequences (rows) of equal length; column <c>j</c> is the <c>j</c>-th
    /// character of every sequence. Fewer than two rows, empty rows, null, or rows of
    /// unequal length yield 0 (not an alignment).
    /// </param>
    /// <returns>The number of parsimony-informative columns (0 ≤ result ≤ alignment length).</returns>
    public static int CountParsimonyInformativeSites(IReadOnlyList<string> alignedSequences)
        => CountParsimonyInformativeSites(alignedSequences, GeneSequenceType.Auto);

    /// <summary>
    /// <see cref="CountParsimonyInformativeSites(IReadOnlyList{string})"/> with an explicit
    /// alphabet. <see cref="GeneSequenceType.Auto"/> is IQ-TREE's detection
    /// (<c>detectSequenceType</c>): nucleotide when more than 90% of the symbols other than
    /// gaps, ?, N, X and ~ are A, C, G, T or U, otherwise protein.
    /// </summary>
    /// <param name="alignedSequences">Aligned rows of equal length.</param>
    /// <param name="sequenceType">Alphabet that defines the character states.</param>
    public static int CountParsimonyInformativeSites(
        IReadOnlyList<string> alignedSequences,
        GeneSequenceType sequenceType)
    {
        if (alignedSequences == null || alignedSequences.Count < MinSequencesPerState)
            return 0;

        int length = alignedSequences[0]?.Length ?? -1;
        if (length <= 0)
            return 0;

        foreach (var seq in alignedSequences)
        {
            if (seq == null || seq.Length != length)
                return 0;
        }

        bool nucleotide = sequenceType switch
        {
            GeneSequenceType.Nucleotide => true,
            GeneSequenceType.Protein => false,
            _ => IsNucleotideAlignment(alignedSequences),
        };
        string states = nucleotide ? NucleotideStates : AminoAcidStates;

        int informative = 0;
        var stateCounts = new Dictionary<char, int>();

        for (int col = 0; col < length; col++)
        {
            stateCounts.Clear();
            foreach (var seq in alignedSequences)
            {
                char state = char.ToUpperInvariant(seq[col]);
                if (!states.Contains(state))
                    continue; // missing data
                if (nucleotide && state == 'U')
                    state = 'T';
                stateCounts[state] = stateCounts.TryGetValue(state, out int n) ? n + 1 : 1;
            }

            if (stateCounts.Values.Count(c => c >= MinSequencesPerState) >= MinDistinctStates)
                informative++;
        }

        return informative;
    }

    // IQ-TREE Alignment::detectSequenceType: DNA when num_nuc / num_ungap > 0.9.
    private static bool IsNucleotideAlignment(IReadOnlyList<string> rows)
    {
        long nucleotides = 0, ungapped = 0;
        foreach (var row in rows)
        {
            foreach (char ch in row)
            {
                char c = char.ToUpperInvariant(ch);
                if (NucleotideStates.Contains(c))
                {
                    nucleotides++;
                    ungapped++;
                }
                else if (c is not ('?' or '-' or '.' or 'N' or 'X' or '~'))
                {
                    ungapped++;
                }
            }
        }

        return nucleotides > 0.9 * ungapped;
    }

    /// <summary>
    /// Aligns the member genes of one cluster (default aligner of the marker selection and the
    /// core genome alignment): centre-star multiple alignment (Gusfield 1993) whose centre is the
    /// longest member (CD-HIT's representative; ties by ordinal order), every other member being
    /// aligned to it with <see cref="Alignment.SequenceAligner.GlobalAlignAffine(string, string, ScoringMatrix?)"/>
    /// (BLASTN default scores, global) and the pairwise gaps merged ("once a gap, always a gap").
    /// Gap characters ('-', '.') in the input are removed first; residues keep their case.
    /// </summary>
    /// <param name="sequences">Unaligned sequences.</param>
    /// <returns>Aligned rows of equal length, in input order.</returns>
    public static IReadOnlyList<string> AlignGeneSequences(IReadOnlyList<string> sequences)
    {
        ArgumentNullException.ThrowIfNull(sequences);

        var raw = sequences.Select(StripGaps).ToList();
        if (raw.Count == 0)
            return raw;

        var upper = raw.Select(r => r.ToUpperInvariant()).ToList();
        string centre = upper
            .OrderByDescending(r => r.Length)
            .ThenBy(r => r, StringComparer.Ordinal)
            .First();

        // For every distinct member: the residue (or gap) under each centre position and the
        // residues inserted before each centre position (index centre.Length = after the end).
        var projections = new Dictionary<string, (char[] Aligned, string[] Inserts)>(StringComparer.Ordinal);
        var insertWidths = new int[centre.Length + 1];
        foreach (var member in upper)
        {
            if (projections.ContainsKey(member))
                continue;
            var projection = ProjectOntoCentre(centre, member);
            projections[member] = projection;
            for (int p = 0; p <= centre.Length; p++)
                insertWidths[p] = Math.Max(insertWidths[p], projection.Inserts[p].Length);
        }

        var rows = new string[raw.Count];
        for (int i = 0; i < raw.Count; i++)
        {
            var (aligned, inserts) = projections[upper[i]];
            var row = new StringBuilder();
            int next = 0; // next residue of the original (cased) sequence

            void Append(char column) => row.Append(column == '-' ? '-' : raw[i][next++]);

            for (int p = 0; p <= centre.Length; p++)
            {
                foreach (char ch in inserts[p])
                    Append(ch);
                row.Append('-', insertWidths[p] - inserts[p].Length);
                if (p < centre.Length)
                    Append(aligned[p]);
            }

            rows[i] = row.ToString();
        }

        return rows;
    }

    private static string StripGaps(string? sequence)
        => sequence == null ? "" : sequence.Replace("-", "").Replace(".", "");

    private static (char[] Aligned, string[] Inserts) ProjectOntoCentre(string centre, string member)
    {
        var aligned = new char[centre.Length];
        var inserts = Enumerable.Repeat("", centre.Length + 1).ToArray();

        if (member == centre)
        {
            centre.CopyTo(0, aligned, 0, centre.Length);
        }
        else if (member.Length == 0)
        {
            Array.Fill(aligned, '-');
        }
        else
        {
            var pair = Alignment.SequenceAligner.GlobalAlignAffine(centre, member, GeneAlignmentScoring);
            int p = 0;
            for (int c = 0; c < pair.AlignedSequence1.Length; c++)
            {
                if (pair.AlignedSequence1[c] == '-')
                    inserts[p] += pair.AlignedSequence2[c];
                else
                    aligned[p++] = pair.AlignedSequence2[c];
            }
        }

        return (aligned, inserts);
    }

    // Applies the aligner and checks its contract; identical members need no alignment.
    private static IReadOnlyList<string> AlignMembers(
        List<string> members,
        Func<IReadOnlyList<string>, IReadOnlyList<string>>? aligner)
    {
        if (members.Count < 2 || members.All(m => string.Equals(m, members[0], StringComparison.Ordinal)))
            return members;

        var aligned = (aligner ?? AlignGeneSequences)(members);
        if (aligned == null || aligned.Count != members.Count
            || aligned.Any(r => r == null || r.Length != aligned[0].Length))
        {
            throw new InvalidOperationException(
                "The aligner must return one row per input sequence, all of the same length.");
        }

        return aligned;
    }

    // Genome id → gene id → sequence (gene ids are only unique within a genome).
    private static Dictionary<string, Dictionary<string, string>> IndexGenes(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes)
    {
        var index = new Dictionary<string, Dictionary<string, string>>(genomes.Count);
        foreach (var (genomeId, genes) in genomes)
        {
            var byId = new Dictionary<string, string>();
            foreach (var (geneId, sequence) in genes ?? Array.Empty<(string, string)>())
                byId.TryAdd(geneId, sequence ?? string.Empty);
            index[genomeId] = byId;
        }

        return index;
    }

    // The (genome, sequence) members of a cluster with one gene per genome, in cluster.GeneIds
    // order; null when the cluster has paralogs or a gene id cannot be identified. An id that
    // occurs in one genome only identifies itself; an id shared by several genomes is read from
    // cluster.GenomeIds at the same position (ClusterGenes lists the two in parallel for
    // single-copy clusters). A member on the '-' strand (cluster.GeneStrands) is returned as its
    // reverse complement, so that the members are aligned in one orientation.
    private static List<(string GenomeId, string Sequence)>? ResolveSingleCopyMembers(
        GeneCluster cluster,
        Dictionary<string, Dictionary<string, string>> index,
        ILookup<string, string> owners)
    {
        var geneIds = cluster.GeneIds;
        var genomeIds = cluster.GenomeIds;
        if (genomeIds.Count != geneIds.Count)
            return null;

        var members = new List<(string, string)>(geneIds.Count);
        for (int i = 0; i < geneIds.Count; i++)
        {
            string genomeId = genomeIds[i];
            var holders = owners[geneIds[i]];
            if (holders.Count() == 1)
                genomeId = holders.First();

            if (!index.TryGetValue(genomeId, out var genes) || !genes.TryGetValue(geneIds[i], out var sequence))
                return null;
            if (cluster.GeneStrands is { } strands && i < strands.Count && strands[i] == '-')
                sequence = ReverseStrand(sequence);
            members.Add((genomeId, sequence));
        }

        return members;
    }

    // The other strand of a gene that matched as '-' (RNA input stays RNA).
    private static string ReverseStrand(string sequence)
    {
        string reverse = SequenceExtensions.ReverseComplementKeepingCase(sequence);
        return sequence.AsSpan().IndexOfAny('U', 'u') >= 0
            ? reverse.Replace('T', 'U').Replace('t', 'u')
            : reverse;
    }

    // Gene id → the genomes that have a gene with that id.
    private static ILookup<string, string> IndexOwners(Dictionary<string, Dictionary<string, string>> index)
        => index.SelectMany(g => g.Value.Keys.Select(id => (id, Genome: g.Key)))
            .ToLookup(x => x.id, x => x.Genome);

    /// <summary>
    /// Selects single-copy core gene clusters as phylogenetic markers, ranked by their
    /// number of parsimony-informative sites. A cluster qualifies when it is <em>single-copy
    /// core</em> — present in all <paramref name="totalGenomes"/> genomes with exactly one gene
    /// per genome (Ding et al. 2018, panX: "gene clusters in which all strains are represented
    /// exactly once"; Page et al. 2015, Roary filters out paralog-containing clusters) — and the
    /// multiple alignment of its members (<see cref="AlignGeneSequences"/>; as in panX and Roary,
    /// members are aligned before columns are read) has at least one parsimony-informative site
    /// (<see cref="CountParsimonyInformativeSites(IReadOnlyList{string})"/>). Markers are ordered
    /// by descending site count (ties by ordinal cluster id), capped at
    /// <paramref name="maxMarkers"/>. Ranking by this count is the library's criterion; panX and
    /// Roary themselves use every single-copy core gene.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence) entries, used to
    /// recover each cluster's per-genome member sequences.</param>
    /// <param name="coreClusters">Candidate clusters (typically the core set from
    /// <see cref="GetCoreGeneClusters"/>).</param>
    /// <param name="totalGenomes">Total number of genomes in the analysis; a marker must be
    /// present in all of them with exactly one gene each.</param>
    /// <param name="maxMarkers">Maximum number of markers to return (default 100).</param>
    public static IEnumerable<GeneCluster> SelectPhylogeneticMarkers(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> coreClusters,
        int totalGenomes,
        int maxMarkers = DefaultMaxMarkers)
        => SelectPhylogeneticMarkers(
            genomes, coreClusters, totalGenomes, maxMarkers, aligner: null, GeneSequenceType.Auto);

    /// <summary>
    /// <see cref="SelectPhylogeneticMarkers(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, IEnumerable{GeneCluster}, int, int)"/>
    /// with a caller-supplied multiple aligner (e.g. MAFFT or PRANK, as panX and Roary use) and
    /// an explicit alphabet.
    /// </summary>
    /// <param name="genomes">Genome id → list of (gene id, sequence).</param>
    /// <param name="coreClusters">Candidate clusters.</param>
    /// <param name="totalGenomes">Number of genomes in the analysis.</param>
    /// <param name="maxMarkers">Maximum number of markers.</param>
    /// <param name="aligner">
    /// Unaligned member sequences → equal-length rows in the same order. Null =
    /// <see cref="AlignGeneSequences"/>. Not called when all members are identical.
    /// </param>
    /// <param name="sequenceType">Alphabet of the genes.</param>
    public static IEnumerable<GeneCluster> SelectPhylogeneticMarkers(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        IEnumerable<GeneCluster> coreClusters,
        int totalGenomes,
        int maxMarkers,
        Func<IReadOnlyList<string>, IReadOnlyList<string>>? aligner,
        GeneSequenceType sequenceType)
    {
        if (genomes == null || coreClusters == null || totalGenomes <= 0 || maxMarkers <= 0)
            return Enumerable.Empty<GeneCluster>();

        var index = IndexGenes(genomes);
        var owners = IndexOwners(index);
        var scored = new List<(GeneCluster Cluster, int Pis)>();

        foreach (var cluster in coreClusters)
        {
            // Single-copy core: present in every genome with exactly one gene per genome
            // (panX "all strains represented exactly once"; Roary paralog filtering).
            if (cluster.GenomeCount != totalGenomes || cluster.GeneIds.Count != totalGenomes)
                continue;

            var members = ResolveSingleCopyMembers(cluster, index, owners);
            if (members == null)
                continue;

            var aligned = AlignMembers(members.Select(m => m.Sequence).ToList(), aligner);
            int pis = CountParsimonyInformativeSites(aligned, sequenceType);

            if (pis >= MinInformativeSites)
                scored.Add((cluster, pis));
        }

        return scored
            .OrderByDescending(t => t.Pis)
            .ThenBy(t => t.Cluster.ClusterId, StringComparer.Ordinal) // deterministic ties
            .Take(maxMarkers)
            .Select(t => t.Cluster);
    }

    #endregion
}
