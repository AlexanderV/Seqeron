using Seqeron.Genomics.Phylogenetics;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Kraken 2 (Wood, Lu &amp; Langmead 2019, Genome Biology 20:257) minimizer / spaced-seed mode: a port of
/// <c>mmscanner.cc</c>, <c>build_db.cc</c> and <c>classify.cc</c> of kraken2 2.1.3 (MIT licence).
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    #region Kraken 2 minimizer mode

    /// <summary>
    /// Kraken 2 index parameters. Defaults are those of <c>kraken2-build</c> for nucleotide databases
    /// (<c>--kmer-len 35 --minimizer-len 31 --minimizer-spaces 7</c>, toggle mask <c>mmscanner.h</c>).
    /// </summary>
    public sealed record KrakenMinimizerOptions
    {
        /// <summary>Kraken 2's <c>DEFAULT_TOGGLE_MASK</c>, XORed onto candidate l-mers to order them.</summary>
        public const ulong DefaultToggleMask = 0xe37e28c4271b5a2dUL;

        /// <summary>k-mer length (<c>--kmer-len</c>).</summary>
        public int K { get; init; } = 35;

        /// <summary>Minimizer length (<c>--minimizer-len</c>), 1-31 and at most <see cref="K"/>.</summary>
        public int L { get; init; } = 31;

        /// <summary>
        /// Number of masked positions of the default seed template (<c>--minimizer-spaces</c>, at most L/4): the
        /// template is <c>"1"×(L−2s) + "01"×s</c> (<c>kraken2-build construct_seed_template</c>). Ignored when
        /// <see cref="SpacedSeedTemplate"/> is given.
        /// </summary>
        public int MinimizerSpaces { get; init; } = 7;

        /// <summary>Explicit seed template (<c>build_db -S</c>): L characters '1' (compared) / '0' (ignored), 5'→3'.</summary>
        public string? SpacedSeedTemplate { get; init; }

        /// <summary>Order-toggling XOR mask; 0 gives lexicographic minimizers.</summary>
        public ulong ToggleMask { get; init; } = DefaultToggleMask;

        /// <summary>
        /// Hash-based subsampling of <c>--max-db-size</c>: minimizers whose <c>MurmurHash3</c> finaliser is below this
        /// value are neither stored nor looked up (<c>min_clear_hash_value</c>). 0 keeps every minimizer.
        /// </summary>
        public ulong MinimumAcceptableHashValue { get; init; }

        /// <summary>The seed template in effect.</summary>
        public string EffectiveSeedTemplate =>
            SpacedSeedTemplate ?? new string('1', L - 2 * MinimizerSpaces) +
                string.Concat(Enumerable.Repeat("01", MinimizerSpaces));

        /// <summary>Validates the parameters and returns the 2-bit-per-base l-mer mask.</summary>
        internal static ulong ExpandedSeedMask(KrakenMinimizerOptions options)
        {
            if (options.L < 1 || options.L > 31)
                throw new ArgumentOutOfRangeException("options", options.L, "The minimizer length must be in [1, 31].");
            if (options.K < options.L)
                throw new ArgumentOutOfRangeException("options", options.K, "k cannot be less than the minimizer length.");
            if (options.SpacedSeedTemplate is null && (options.MinimizerSpaces < 0 || options.MinimizerSpaces > options.L / 4))
                throw new ArgumentOutOfRangeException("options", options.MinimizerSpaces,
                    "The number of minimizer spaces must be in [0, L/4].");

            string template = options.EffectiveSeedTemplate;
            if (template.Length != options.L || template.Any(c => c is not ('0' or '1')))
                throw new ArgumentException("The seed template must consist of L characters '0' / '1'.",
                    "options");

            ulong mask = 0; // ExpandSpacedSeedMask: every template bit covers the two bits of one base
            foreach (char c in template)
                mask = (mask << 2) | (c == '1' ? 3UL : 0UL);
            return mask;
        }
    }

    /// <summary>A Kraken 2 style database: minimizer → LCA taxon id, with the parameters it was built with.</summary>
    public sealed class KrakenMinimizerDatabase
    {
        /// <summary>Creates a database from stored entries (see <see cref="EncodeLmer"/>).</summary>
        /// <exception cref="ArgumentNullException">An argument is null.</exception>
        /// <exception cref="ArgumentException">The parameters are invalid.</exception>
        public KrakenMinimizerDatabase(KrakenMinimizerOptions options, IReadOnlyDictionary<ulong, int> minimizers)
        {
            ArgumentNullException.ThrowIfNull(options);
            ArgumentNullException.ThrowIfNull(minimizers);
            _ = KrakenMinimizerOptions.ExpandedSeedMask(options);
            Options = options;
            Minimizers = minimizers;
        }

        /// <summary>Parameters of the index.</summary>
        public KrakenMinimizerOptions Options { get; }

        /// <summary>2-bit coded (A=0, C=1, G=2, T=3; 5' base most significant) canonical masked l-mer → taxon id.</summary>
        public IReadOnlyDictionary<ulong, int> Minimizers { get; }

        /// <summary>The l-mer text of a stored minimizer (masked positions read as 'A').</summary>
        public static string DecodeLmer(ulong minimizer, int length) =>
            string.Create(length, minimizer, static (span, value) =>
            {
                for (int i = span.Length - 1; i >= 0; i--, value >>= 2)
                    span[i] = "ACGT"[(int)(value & 3)];
            });

        /// <summary>Inverse of <see cref="DecodeLmer"/>.</summary>
        /// <exception cref="ArgumentException">The text is longer than 31 bases or not made of A, C, G, T.</exception>
        public static ulong EncodeLmer(string lmer)
        {
            ArgumentNullException.ThrowIfNull(lmer);
            if (lmer.Length > 31)
                throw new ArgumentException("An l-mer holds at most 31 bases.", nameof(lmer));
            ulong value = 0;
            foreach (char c in lmer)
            {
                int code = NucleotideCode(c);
                if (code < 0)
                    throw new ArgumentException($"'{c}' is not one of A, C, G, T.", nameof(lmer));
                value = (value << 2) | (uint)code;
            }
            return value;
        }
    }

    private static int NucleotideCode(char c) => c switch
    {
        'A' or 'a' => 0,
        'C' or 'c' => 1,
        'G' or 'g' => 2,
        'T' or 't' => 3,
        _ => -1,
    };

    /// <summary>
    /// The minimizer Kraken 2 looks up for every k-mer of a sequence (kraken2 <c>MinimizerScanner</c>), in order:
    /// the smallest (after XOR with the toggle mask) canonical, seed-masked l-mer of the window, and the
    /// ambiguity flag (kraken2 skips flagged k-mers in the database build and reports them as "A" hits).
    /// </summary>
    /// <remarks>
    /// Port of kraken2 2.1.3 including its behaviour after an ambiguous symbol: the window of k−l l-mers that follows
    /// it is flagged, so the k-mer one position before the first fully unambiguous one is already queried.
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static IEnumerable<(ulong Minimizer, bool IsAmbiguous)> EnumerateKrakenMinimizers(
        string sequence, KrakenMinimizerOptions options)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(options);
        return ScanMinimizers(sequence, options.K, options.L, KrakenMinimizerOptions.ExpandedSeedMask(options), options.ToggleMask);
    }

    private static IEnumerable<(ulong Minimizer, bool IsAmbiguous)> ScanMinimizers(
        string sequence, int k, int l, ulong seedMask, ulong toggleMask)
    {
        ulong lmerMask = (1UL << (2 * l)) - 1;
        toggleMask &= lmerMask;
        var queue = new List<(ulong Candidate, int Position)>(); // sliding-window minima
        int queuePosition = 0, loaded = 0, position = 0, end = sequence.Length;
        ulong lmer = 0, ambiguous = 0, last = ulong.MaxValue;

        while (position < end)
        {
            // One call of NextMinimizer: consume characters until the next k-mer is complete.
            while (true)
            {
                bool incompleteKmer = false;
                if (loaded == l)
                    loaded--;
                while (loaded < l && position < end)
                {
                    loaded++;
                    lmer <<= 2;
                    ambiguous <<= 2;
                    int code = NucleotideCode(sequence[position++]);
                    if (code < 0)
                    {
                        queue.Clear();
                        queuePosition = 0;
                        lmer = 0;
                        loaded = 0;
                        ambiguous |= 3;
                    }
                    else
                    {
                        lmer |= (uint)code;
                    }
                    lmer &= lmerMask;
                    ambiguous &= lmerMask;
                    if (position >= k && loaded < l)
                    {
                        incompleteKmer = true; // report the previous minimizer for this position
                        break;
                    }
                }
                if (incompleteKmer)
                    break;
                if (loaded < l)
                    yield break;

                ulong reverse = ReverseComplement2Bit(lmer, l);
                ulong canonical = lmer < reverse ? lmer : reverse;
                if (seedMask != 0)
                    canonical &= seedMask;
                ulong candidate = canonical ^ toggleMask;
                if (k == l)
                {
                    last = candidate ^ toggleMask;
                    break;
                }

                while (queue.Count > 0 && queue[^1].Candidate > candidate)
                    queue.RemoveAt(queue.Count - 1);
                queue.Add((candidate, queuePosition));
                if (queue[0].Position < queuePosition - k + l)
                    queue.RemoveAt(0);
                queuePosition++;

                if (position >= k)
                {
                    last = queue[0].Candidate ^ toggleMask;
                    break;
                }
            }

            yield return (last, queuePosition < k - l || ambiguous != 0);
        }
    }

    /// <summary>Reverse complement of an n-base 2-bit word (kraken2 <c>reverse_complement</c>, revcom version 1).</summary>
    private static ulong ReverseComplement2Bit(ulong word, int n)
    {
        word = ((word & 0xCCCCCCCCCCCCCCCCUL) >> 2) | ((word & 0x3333333333333333UL) << 2);
        word = ((word & 0xF0F0F0F0F0F0F0F0UL) >> 4) | ((word & 0x0F0F0F0F0F0F0F0FUL) << 4);
        word = System.Buffers.Binary.BinaryPrimitives.ReverseEndianness(word);
        return (~word >> (64 - 2 * n)) & ((1UL << (2 * n)) - 1);
    }

    /// <summary>kraken2 <c>kv_store.h</c> <c>MurmurHash3</c> (the 64-bit finaliser).</summary>
    private static ulong MurmurHash3Finalizer(ulong key)
    {
        key ^= key >> 33;
        key *= 0xff51afd7ed558ccdUL;
        key ^= key >> 33;
        key *= 0xc4ceb9fe1a85ec53UL;
        key ^= key >> 33;
        return key;
    }

    /// <summary>
    /// Builds a Kraken 2 style database: every unambiguous minimizer of each reference is mapped to the lowest common
    /// ancestor of the taxa of all references producing it (kraken2 <c>build_db</c>).
    /// </summary>
    /// <remarks>
    /// Matches <c>build_db</c> when each reference fits in one processing block (<c>-B</c>/<c>-b</c> at least the
    /// sequence length; the reference splits longer sequences into thread-dependent sub-blocks). The minimizers are
    /// held exactly, without the hash collisions of kraken2's compact hash table. Low-complexity masking
    /// (<c>kraken2-build</c> runs <c>k2mask</c> / <c>dustmasker</c> over the library by default) is a preprocessing
    /// step: pass masked sequences (masked bases as non-ACGT) to reproduce a masked library.
    /// </remarks>
    /// <param name="referenceSequences">Labeled references (taxon id + nucleotide sequence).</param>
    /// <param name="taxonomy">Taxonomy tree used for the LCA.</param>
    /// <param name="options">k, minimizer length, spaced seed, toggle mask and subsampling.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The parameters are invalid.</exception>
    /// <exception cref="KeyNotFoundException">A reference's taxon id is not in the taxonomy.</exception>
    public static KrakenMinimizerDatabase BuildKmerDatabase(
        IEnumerable<(int TaxonId, string Sequence)> referenceSequences,
        TaxonomyTree taxonomy,
        KrakenMinimizerOptions options)
    {
        ArgumentNullException.ThrowIfNull(referenceSequences);
        ArgumentNullException.ThrowIfNull(taxonomy);
        ArgumentNullException.ThrowIfNull(options);
        ulong seedMask = KrakenMinimizerOptions.ExpandedSeedMask(options);

        var database = new Dictionary<ulong, int>();
        foreach (var (taxonId, sequence) in referenceSequences)
        {
            if (string.IsNullOrEmpty(sequence) || sequence.Length < options.K)
                continue;
            if (!taxonomy.Contains(taxonId))
                throw new KeyNotFoundException($"Reference taxon id {taxonId} is not in the taxonomy tree.");

            foreach (var (minimizer, isAmbiguous) in
                     ScanMinimizers(sequence, options.K, options.L, seedMask, options.ToggleMask))
            {
                if (isAmbiguous || MurmurHash3Finalizer(minimizer) < options.MinimumAcceptableHashValue)
                    continue;
                if (!database.TryGetValue(minimizer, out int existing))
                    database[minimizer] = taxonId;
                else if (existing != taxonId)
                    database[minimizer] = taxonomy.Lca(existing, taxonId);
            }
        }

        return new KrakenMinimizerDatabase(options, database);
    }

    /// <summary>
    /// Classifies reads against a minimizer database as <c>kraken2</c> does: every k-mer is looked up through its
    /// minimizer; the call is the maximum root-to-leaf path (LCA on ties), moved up until its clade holds
    /// <c>ceil(confidenceThreshold · Q)</c> k-mers, and voided when fewer than <paramref name="minimumHitGroups"/>
    /// hit groups (runs of a new, found minimizer) support it.
    /// </summary>
    /// <remarks>
    /// Unlike the exact k-mer overload (Kraken 1), Q counts every k-mer of the read including ambiguous ones, as the
    /// kraken2 binary does. <c>TotalKmers</c> is Q, <c>MatchedKmers</c> the k-mers in the called clade; an
    /// unclassified read is the root with <c>MatchedKmers</c> = 0.
    /// </remarks>
    /// <param name="reads">Reads (id + nucleotide sequence).</param>
    /// <param name="database">Minimizer database.</param>
    /// <param name="taxonomy">Taxonomy tree.</param>
    /// <param name="confidenceThreshold"><c>--confidence</c> in [0, 1] (default 0).</param>
    /// <param name="minimumHitGroups"><c>--minimum-hit-groups</c> (default 2, as the <c>kraken2</c> script).</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A numeric argument is out of range.</exception>
    public static IEnumerable<TaxonomicClassification> ClassifyReads(
        IEnumerable<(string Id, string Sequence)> reads,
        KrakenMinimizerDatabase database,
        TaxonomyTree taxonomy,
        double confidenceThreshold = 0,
        int minimumHitGroups = 2)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return ClassifyFragments(reads.Select(r => (r.Id, (IReadOnlyList<string>)[r.Sequence])),
            database, taxonomy, confidenceThreshold, minimumHitGroups);
    }

    /// <summary>
    /// <see cref="ClassifyReads(IEnumerable{ValueTuple{string, string}}, KrakenMinimizerDatabase, TaxonomyTree, double, int)"/>
    /// for read pairs (<c>kraken2 --paired</c>): each mate is scanned separately and both feed one call.
    /// </summary>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A numeric argument is out of range.</exception>
    public static IEnumerable<TaxonomicClassification> ClassifyReadPairs(
        IEnumerable<(string Id, string Mate1, string Mate2)> readPairs,
        KrakenMinimizerDatabase database,
        TaxonomyTree taxonomy,
        double confidenceThreshold = 0,
        int minimumHitGroups = 2)
    {
        ArgumentNullException.ThrowIfNull(readPairs);
        return ClassifyFragments(readPairs.Select(p => (p.Id, (IReadOnlyList<string>)[p.Mate1, p.Mate2])),
            database, taxonomy, confidenceThreshold, minimumHitGroups);
    }

    private static IEnumerable<TaxonomicClassification> ClassifyFragments(
        IEnumerable<(string Id, IReadOnlyList<string> Mates)> fragments,
        KrakenMinimizerDatabase database,
        TaxonomyTree taxonomy,
        double confidenceThreshold,
        int minimumHitGroups)
    {
        ArgumentNullException.ThrowIfNull(database);
        ArgumentNullException.ThrowIfNull(taxonomy);
        if (!(confidenceThreshold >= 0 && confidenceThreshold <= 1))
            throw new ArgumentOutOfRangeException(nameof(confidenceThreshold), confidenceThreshold,
                "The confidence threshold must be in [0, 1].");
        ArgumentOutOfRangeException.ThrowIfNegative(minimumHitGroups);

        var options = database.Options;
        ulong seedMask = KrakenMinimizerOptions.ExpandedSeedMask(options);
        return Iterate();

        IEnumerable<TaxonomicClassification> Iterate()
        {
            var hitCounts = new Dictionary<int, int>();
            foreach (var (id, mates) in fragments)
            {
                hitCounts.Clear();
                int totalKmers = 0, hitGroups = 0;
                foreach (string mate in mates)
                {
                    ulong lastMinimizer = ulong.MaxValue;
                    int? lastTaxon = null;
                    foreach (var (minimizer, isAmbiguous) in ScanMinimizers(
                                 mate ?? "", options.K, options.L, seedMask, options.ToggleMask))
                    {
                        totalKmers++;
                        if (isAmbiguous)
                            continue;
                        if (minimizer != lastMinimizer)
                        {
                            lastMinimizer = minimizer;
                            lastTaxon = null;
                            if (MurmurHash3Finalizer(minimizer) >= options.MinimumAcceptableHashValue &&
                                database.Minimizers.TryGetValue(minimizer, out int taxon) && taxonomy.Contains(taxon))
                            {
                                lastTaxon = taxon;
                                hitGroups++;
                            }
                        }
                        if (lastTaxon is { } hit)
                            hitCounts[hit] = hitCounts.GetValueOrDefault(hit) + 1;
                    }
                }

                var (assigned, rtlScore, cladeKmers) =
                    ResolveCall(hitCounts, totalKmers, confidenceThreshold, taxonomy);
                if (hitGroups < minimumHitGroups)
                    (assigned, rtlScore, cladeKmers) = (taxonomy.Root, 0, 0);
                yield return BuildResult(id, assigned, rtlScore, cladeKmers, totalKmers, taxonomy);
            }
        }
    }

    #endregion
}
