using Seqeron.Genomics.Alignment;

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// Alignment-based orthology (COMPGEN-ORTHO-001): protein (Moreno-Hagelsieb & Latimer 2008) and BLASTN reciprocal
// best hits, and InParanoid seed orthologs + in-paralogs (Remm, Storm & Sonnhammer 2001; InParanoid 4.1 rules).
public static partial class ComparativeGenomics
{
    /// <summary>
    /// One homology hit (query → subject; protein, or nucleotide from <see cref="SearchNucleotideHits"/>), with the quantities the orthology criteria read. It can be produced by
    /// <see cref="SearchProteinHits"/> or filled from external BLASTP output. One hit is one HSP, or the already combined HSPs
    /// of a pair; HSPs that carry <see cref="QueryStart"/> and <see cref="SubjectStart"/> can be combined as InParanoid does
    /// (<see cref="CombineHighScoringPairs"/>).
    /// </summary>
    /// <param name="QueryId">Query protein id.</param>
    /// <param name="SubjectId">Subject protein id.</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">Expect value.</param>
    /// <param name="QueryLength">Query length (residues or nt).</param>
    /// <param name="SubjectLength">Subject length (residues or nt).</param>
    /// <param name="QueryMatchSpan">Query residues from the start of the first aligned segment to the end of the last.</param>
    /// <param name="SubjectMatchSpan">The same on the subject.</param>
    /// <param name="QueryMatchLength">Query residues inside aligned segments (sum over segments).</param>
    /// <param name="SubjectMatchLength">The same on the subject.</param>
    /// <param name="Identities">Identical aligned residue pairs.</param>
    /// <param name="AlignmentColumns">Alignment columns including gaps.</param>
    public readonly record struct HomologyHit(
        string QueryId,
        string SubjectId,
        double BitScore,
        double EValue,
        int QueryLength,
        int SubjectLength,
        int QueryMatchSpan,
        int SubjectMatchSpan,
        int QueryMatchLength,
        int SubjectMatchLength,
        int Identities = 0,
        int AlignmentColumns = 0)
    {
        /// <summary>0-based query position of the first aligned residue; null when unknown.</summary>
        public int? QueryStart { get; init; }

        /// <summary>0-based subject position of the first aligned residue; null when unknown.</summary>
        public int? SubjectStart { get; init; }
    }

    /// <summary>How <see cref="SearchProteinHits"/> searches.</summary>
    public enum ProteinSearchAlgorithm
    {
        /// <summary>
        /// The word-seeded <c>blastp</c> search (<see cref="BlastProteinSearch"/>: two-hit ungapped and gapped X-drop extension)
        /// selects the subjects, and each gets the optimal Smith-Waterman local alignment
        /// (<see cref="BlastProteinSearch.Options.SmithWatermanTraceback"/>): <c>blastp -use_sw_tback</c>, the final alignment
        /// Moreno-Hagelsieb &amp; Latimer (2008) recommend. As there, a subject with several preliminary HSPs gets every
        /// significant non-overlapping alignment, otherwise one.
        /// </summary>
        BlastpSmithWaterman,

        /// <summary><c>blastp</c> with its X-drop traceback: every HSP of every subject.</summary>
        Blastp,

        /// <summary>No seeding: every query-subject pair is aligned by Smith-Waterman (full search; time grows with the
        /// product of the two proteome lengths). Every significant non-overlapping alignment of a pair (Waterman &amp; Eggert).</summary>
        Exhaustive,
    }

    /// <summary>Maximum E-value of a reciprocal best hit (Moreno-Hagelsieb &amp; Latimer 2008: 1×10⁻⁶).</summary>
    public const double DefaultRbhMaxEValue = 1e-6;

    /// <summary>BLAST+ default E-value cut-off of a search (<c>-evalue 10</c>).</summary>
    private const double DefaultSearchMaxEValue = 10.0;

    /// <summary>BLASTP default <c>-comp_based_stats 2</c>: conditional compositional score matrix adjustment.</summary>
    public const BlastCompositionAdjustment.Mode DefaultProteinCompositionBasedStats = BlastCompositionAdjustment.Mode.Conditional;

    /// <summary>
    /// Protein search of every query against a protein database (BLOSUM62, gap cost 11 + k), as <c>blastp</c>: bit scores
    /// (λ = 0.267, K = 0.041) and BLAST+ 2.x gapped E-values (Spouge finite-size correction, scaled to the database length).
    /// <para><paramref name="algorithm"/>: <see cref="ProteinSearchAlgorithm.BlastpSmithWaterman"/> (default) and
    /// <see cref="ProteinSearchAlgorithm.Blastp"/> run the word-seeded search <see cref="BlastProteinSearch"/>;
    /// <see cref="ProteinSearchAlgorithm.Exhaustive"/> aligns every pair. With Smith-Waterman the alignment of a pair is computed
    /// as <c>blastp -use_sw_tback</c> computes it (<see cref="BlastCompositionRedo.ProteinQuery"/>): with composition-based
    /// statistics (<c>-comp_based_stats</c> 1, 2 or 3; BLASTP default 2) the matrix of the pair is rescaled or adjusted to the two
    /// compositions and the subject SEG-filtered unless nearly identical to the query, and the composition-adjusted score must
    /// pass the Karlin-Altschul cut-off with effective lengths before the traceback.</para>
    /// <para>By default the query is not SEG-filtered (<c>-seg no</c>, the <c>blastp</c> default). With
    /// <paramref name="softMasking"/> the search is <c>-seg yes -soft_masking true</c>: low-complexity words of the query are
    /// not seeded, extensions, statistics and alignments use the unmasked query; it affects seeding only, so it does not apply
    /// to <see cref="ProteinSearchAlgorithm.Exhaustive"/>. <c>-max_target_seqs</c> is not applied: every subject is
    /// kept.</para>
    /// </summary>
    /// <param name="queries">Proteins to search (<see cref="Gene.Sequence"/> = amino acids; genes without a sequence are skipped).</param>
    /// <param name="database">Proteins searched.</param>
    /// <param name="maxEValue">Hits with a larger E-value are dropped (BLAST default 10).</param>
    /// <param name="compositionBasedStatistics"><c>-comp_based_stats</c> (default 2; None = plain BLOSUM62).</param>
    /// <param name="algorithm">Search algorithm (default: seeded <c>blastp</c> with Smith-Waterman final alignment).</param>
    /// <param name="softMasking">SEG soft masking of the query (<c>-seg yes -soft_masking true</c>; default off, as
    /// <c>blastp</c>).</param>
    /// <returns>The hits, grouped by query in input order and sorted by decreasing bit score (ties: database order).</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Unknown composition-based statistics mode or algorithm, or
    /// <paramref name="maxEValue"/> not greater than 0 (BLAST's rule for <c>-evalue</c>).</exception>
    public static IReadOnlyList<HomologyHit> SearchProteinHits(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> database,
        double maxEValue = DefaultSearchMaxEValue,
        BlastCompositionAdjustment.Mode compositionBasedStatistics = DefaultProteinCompositionBasedStats,
        ProteinSearchAlgorithm algorithm = ProteinSearchAlgorithm.BlastpSmithWaterman,
        bool softMasking = false)
    {
        ArgumentGuard.ThrowIfNotPositive(maxEValue);
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(database);
        ThrowIfUnknownMode(compositionBasedStatistics);
        ThrowIfUnknownAlgorithm(algorithm);

        return SearchProteins(
            queries, database, maxEValue, compositionBasedStatistics, algorithm, softMasking, effectiveDatabaseLength: null);
    }

    // effectiveDatabaseLength: -dbsize (blastall -z); null = the length of the database.
    private static IReadOnlyList<HomologyHit> SearchProteins(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> database,
        double maxEValue,
        BlastCompositionAdjustment.Mode compositionBasedStatistics,
        ProteinSearchAlgorithm algorithm,
        bool softMasking,
        long? effectiveDatabaseLength)
    {
        var targets = database.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        long databaseLength = effectiveDatabaseLength ?? targets.Sum(g => (long)g.Sequence!.Length);
        var searched = queries.Where(q => !string.IsNullOrEmpty(q.Sequence));
        if (algorithm == ProteinSearchAlgorithm.Exhaustive)
            return SearchExhaustively(searched, targets, maxEValue, compositionBasedStatistics, databaseLength);

        return SearchSeeded(searched, targets, new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = compositionBasedStatistics,
            MaxEValue = maxEValue,
            MaxTargetSequences = int.MaxValue,
            EffectiveDatabaseLength = databaseLength > 0 ? databaseLength : null,
            SmithWatermanTraceback = algorithm == ProteinSearchAlgorithm.BlastpSmithWaterman,
            SegFilterQuery = softMasking,
            SoftMasking = softMasking,
        });
    }

    private static IReadOnlyList<HomologyHit> SearchSeeded(
        IEnumerable<Gene> queries, List<Gene> targets, BlastProteinSearch.Options options)
    {
        var database = new BlastProteinSearch.Database(targets.Select(g => g.Sequence!).ToList());
        return queries
            .SelectMany(query => database.Search(query.Sequence!, options)
                .OrderByDescending(h => h.BitScore)
                .ThenBy(h => h.SubjectIndex) // stable: the HSPs of one pair keep BLAST's order
                .Select(h => Pair(
                    query, targets[h.SubjectIndex], h.BitScore, h.EValue,
                    h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd,
                    CountIdentities(h.AlignedQuery, h.AlignedSubject), h.Columns)))
            .ToList();
    }

    // BLAST compares the input letters (U-U and X-X are identities, J against O is not). Hit.Identities is counted on the
    // scoring alphabet, where J, O, U and X are one symbol.
    private static int CountIdentities(string alignedQuery, string alignedSubject)
    {
        int identities = 0;
        for (int i = 0; i < alignedQuery.Length; i++)
        {
            if (alignedQuery[i] == alignedSubject[i])
                identities++;
        }

        return identities;
    }

    // Every pair aligned as blastp -use_sw_tback aligns a subject whose seeding found several HSPs, without the seeding.
    private static IReadOnlyList<HomologyHit> SearchExhaustively(
        IEnumerable<Gene> queries,
        List<Gene> targets,
        double maxEValue,
        BlastCompositionAdjustment.Mode compositionBasedStatistics,
        long databaseLength)
    {
        var statistics = BlastStatistics.GetBlosum62GappedParameters();
        var spouge = BlastStatistics.GetBlosum62SpougeParameters();
        // BlastHitSavingParametersUpdate: comp_based_stats 2 and 3 stretch the preliminary E-value cut-off by 5.
        double preliminaryEValue = compositionBasedStatistics >= BlastCompositionAdjustment.Mode.Conditional
            ? 5 * maxEValue
            : maxEValue;

        var hits = new List<HomologyHit>();
        foreach (var query in queries)
        {
            int queryLength = query.Sequence!.Length;
            var redo = new BlastCompositionRedo.ProteinQuery(query.Sequence, compositionBasedStatistics);
            bool Significant(double score) =>
                BlastStatistics.EValue(score, statistics, queryLength, databaseLength, targets.Count) < maxEValue;

            var queryHits = new List<HomologyHit>();
            foreach (var target in targets)
            {
                var preliminary = redo.Preliminary(target.Sequence!);
                if (preliminary.Score <= 0 ||
                    BlastStatistics.SpougeEValue(
                        preliminary.Score, spouge, queryLength, target.Sequence!.Length, databaseLength) > preliminaryEValue)
                {
                    continue;
                }

                foreach (var a in redo.AlignAll(target.Sequence, preliminary, Significant))
                {
                    double eValue = BlastStatistics.SpougeEValue(a.Score, spouge, queryLength, target.Sequence.Length, databaseLength);
                    if (eValue > maxEValue)
                        continue;

                    queryHits.Add(Pair(
                        query, target, BlastStatistics.BitScore(a.ReportedScore, statistics), eValue,
                        a.QueryStart, a.QueryEnd, a.SubjectStart, a.SubjectEnd, a.Identities, a.Columns));
                }
            }

            hits.AddRange(queryHits.OrderByDescending(h => h.BitScore));
        }

        return hits;
    }

    private static HomologyHit Pair(Gene query, Gene target, double bitScore, double eValue,
        int queryStart, int queryEnd, int subjectStart, int subjectEnd, int identities, int columns)
    {
        int querySpan = queryEnd - queryStart + 1;
        int subjectSpan = subjectEnd - subjectStart + 1;
        return new HomologyHit(
            query.Id, target.Id, bitScore, eValue, query.Sequence!.Length, target.Sequence!.Length,
            querySpan, subjectSpan, querySpan, subjectSpan, identities, columns)
        {
            QueryStart = queryStart,
            SubjectStart = subjectStart,
        };
    }

    /// <summary>
    /// The HSPs of every ordered query-subject pair combined as InParanoid's <c>blast_parser.pl</c> combines them: the HSPs
    /// are taken in input order (BLAST's order, best first) and one is skipped when it overlaps an accepted HSP by more than 5 %
    /// of the shorter segment on either sequence or is not in the same order on both sequences; bit scores, aligned lengths,
    /// identities and columns of the accepted HSPs are summed; the match span runs from the first to the last accepted HSP; a
    /// pair whose sum is below <paramref name="minBitScore"/> is dropped and the sum is rounded to one decimal, as printed.
    /// The E-value is that of the first HSP. A pair with a hit without <see cref="HomologyHit.QueryStart"/> /
    /// <see cref="HomologyHit.SubjectStart"/> is taken as already combined: its first hit is returned unchanged.
    /// </summary>
    /// <param name="hits">HSP-level hits.</param>
    /// <param name="minBitScore">Smallest summed bit score kept (InParanoid: 40).</param>
    /// <returns>One hit per pair, grouped by query in order of first appearance, by decreasing bit score.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="hits"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minBitScore"/> is negative or NaN.</exception>
    public static IReadOnlyList<HomologyHit> CombineHighScoringPairs(IReadOnlyList<HomologyHit> hits, double minBitScore = 0)
    {
        ArgumentNullException.ThrowIfNull(hits);
        ArgumentGuard.ThrowIfNotNonNegative(minBitScore);

        var combined = new List<HomologyHit>();
        foreach (var query in hits.GroupBy(h => h.QueryId, StringComparer.Ordinal))
        {
            var pairs = new List<(double Score, HomologyHit Hit)>();
            foreach (var pair in query.GroupBy(h => h.SubjectId, StringComparer.Ordinal))
            {
                var hsps = pair.ToList();
                if (hsps.Any(h => h.QueryStart is null || h.SubjectStart is null))
                {
                    pairs.Add((hsps[0].BitScore, hsps[0]));
                    continue;
                }

                var accepted = new List<HomologyHit>();
                foreach (var h in hsps)
                {
                    if (!accepted.Any(other => HspsOverlap(h, other)))
                        accepted.Add(h);
                }

                double score = accepted.Sum(h => h.BitScore);
                if (score < minBitScore)
                    continue;

                var byQuery = accepted.OrderBy(h => h.QueryStart).ToList();
                var bySubject = accepted.OrderBy(h => h.SubjectStart).ToList();
                pairs.Add((score, hsps[0] with
                {
                    BitScore = Math.Round(score, 1),
                    QueryMatchSpan = byQuery[^1].QueryStart!.Value + byQuery[^1].QueryMatchSpan - byQuery[0].QueryStart!.Value,
                    SubjectMatchSpan = bySubject[^1].SubjectStart!.Value + bySubject[^1].SubjectMatchSpan
                        - bySubject[0].SubjectStart!.Value,
                    // summed lengths, not spans: an already combined hit keeps them when it is combined again
                    QueryMatchLength = accepted.Sum(h => h.QueryMatchLength),
                    SubjectMatchLength = accepted.Sum(h => h.SubjectMatchLength),
                    Identities = accepted.Sum(h => h.Identities),
                    AlignmentColumns = accepted.Sum(h => h.AlignmentColumns),
                    QueryStart = byQuery[0].QueryStart,
                    SubjectStart = bySubject[0].SubjectStart,
                }));
            }

            combined.AddRange(pairs.OrderByDescending(p => p.Score).Select(p => p.Hit)); // stable
        }

        return combined;
    }

    // blast_parser.pl check_if_overlap_linear: the same query start, or (ordered by query start) a gap below -5 % of the shorter
    // segment on the query or on the subject.
    private static bool HspsOverlap(HomologyHit x, HomologyHit y)
    {
        if (x.QueryStart == y.QueryStart)
            return true;
        var (first, last) = x.QueryStart < y.QueryStart ? (x, y) : (y, x);

        static bool Overlap(int start1, int length1, int start2, int length2)
            => (double)(start2 - (start1 + length1 - 1) - 1) / Math.Min(length1, length2) < -0.05;

        return Overlap(first.QueryStart!.Value, first.QueryMatchSpan, last.QueryStart!.Value, last.QueryMatchSpan)
            || Overlap(first.SubjectStart!.Value, first.SubjectMatchSpan, last.SubjectStart!.Value, last.SubjectMatchSpan);
    }

    /// <summary>
    /// Nucleotide search of every query against a database of genes, as <c>blastn -task blastn</c> with its default
    /// scoring (+2/−3, gap 5 + 2·k), 11-mer words, both strands, X-drops 20/30/100 bits and DUST soft masking
    /// (<c>-dust "20 64 1" -soft_masking true</c>). Every HSP with E ≤ <paramref name="maxEValue"/> is returned, the
    /// database size being the total length of the genes searched. IUPAC ambiguity codes score as in BLASTN and do not
    /// seed; U is read as T, any other symbol as N. The search is heuristic (word-seeded), not exhaustive. The engine is
    /// the port of the BLAST procedure that also computes ANIb (<see cref="CalculateANI"/>): query lookup table, scan and
    /// ungapped extension, preliminary and traceback gapped extension over the packed record, containment and endpoint
    /// culling. Residual differences from BLAST+ 2.12.0 (docs/algorithms/Comparative_Genomics/Average_Nucleotide_Identity.md):
    /// the ungapped λ and K (gap trigger, ungapped X-drop) are those of the query composition, as BLAST+ computes them.
    /// </summary>
    /// <param name="queries">Genes to search (<see cref="Gene.Sequence"/> = nucleotides; genes without a sequence are skipped).</param>
    /// <param name="database">Genes searched.</param>
    /// <param name="maxEValue">E-value cut-off (BLAST default 10).</param>
    /// <param name="dust">Query DUST filtering (BLAST default on; <see langword="false"/> = <c>-dust no</c>).</param>
    /// <returns>The hits, grouped by query in input order and sorted by decreasing bit score (ties: database order);
    /// match spans and lengths are the query / subject extents of the HSP on either strand.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxEValue"/> is not greater than 0.</exception>
    public static IReadOnlyList<HomologyHit> SearchNucleotideHits(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> database,
        double maxEValue = DefaultSearchMaxEValue,
        bool dust = true)
    {
        ArgumentGuard.ThrowIfNotPositive(maxEValue);
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(database);

        var targets = database.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        var subjects = targets.Select(g => new BlastnSubject(NormalizeBlastnSequence(g.Sequence!))).ToList();
        long databaseLength = subjects.Sum(s => (long)s.Sequence.Length);
        var options = new BlastnOptions(maxEValue, BlastnFinalXDropBits, dust);
        var statistics = BlastStatistics.GetBlastnGappedParameters(SequenceAligner.BlastDna);

        var hits = new List<HomologyHit>();
        foreach (var query in queries)
        {
            if (string.IsNullOrEmpty(query.Sequence) || subjects.Count == 0)
                continue;

            string sequence = NormalizeBlastnSequence(query.Sequence);
            hits.AddRange(SearchBlastn(sequence, subjects, databaseLength, gapped: true, options)
                .OrderByDescending(h => h.Score)
                .ThenBy(h => h.Subject)
                .Select(h => new HomologyHit(
                    query.Id, targets[h.Subject].Id,
                    BlastStatistics.BitScore(h.Score, statistics),
                    BlastStatistics.EValue(h.Score, statistics, sequence.Length, databaseLength, subjects.Count),
                    sequence.Length, subjects[h.Subject].Sequence.Length,
                    h.QuerySpan, h.SubjectSpan, h.QuerySpan, h.SubjectSpan,
                    h.Identities, h.Columns)));
        }

        return hits;
    }

    /// <summary>
    /// Orthologs as <b>reciprocal best hits of nucleotide (BLASTN) alignments</b>: the reciprocal-best-hit rules of
    /// <see cref="FindOrthologsByAlignment"/> (<see cref="FindOrthologsFromHits"/>: HSPs with E ≤ 1×10⁻⁶ covering at
    /// least 50% of one of the two genes, best hit by bit score, then E-value, then ordinal gene id) applied to the
    /// hits of <see cref="SearchNucleotideHits"/>. The criterion of Moreno-Hagelsieb &amp; Latimer (2008) was measured
    /// on proteins; nucleotide comparison detects only closely related genes.
    /// </summary>
    /// <param name="genome1Genes">Genes of genome 1 (<see cref="Gene.Sequence"/> = nucleotides).</param>
    /// <param name="genome2Genes">Genes of genome 2.</param>
    /// <param name="maxEValue">Maximum E-value (default 1e-6).</param>
    /// <param name="minCoverage">Minimum aligned fraction of at least one of the two genes (default 0.5).</param>
    /// <param name="dust">Query DUST filtering (BLASTN default on).</param>
    /// <returns>Reciprocal pairs. Identity = identities / alignment columns, AlignmentLength = columns,
    /// Coverage = the larger of the two aligned fractions.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">Two genes with a sequence in one genome have the same id.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxEValue"/> is not greater than 0, or
    /// <paramref name="minCoverage"/> is outside [0, 1].</exception>
    public static IEnumerable<OrthologPair> FindOrthologsByNucleotideAlignment(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        double maxEValue = DefaultRbhMaxEValue,
        double minCoverage = DefaultMinCoverage,
        bool dust = true)
    {
        ArgumentGuard.ThrowIfNotPositive(maxEValue);
        ArgumentGuard.ThrowIfNotFraction(minCoverage);
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ThrowIfRepeatedGeneId(genome1Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList(), nameof(genome1Genes));
        ThrowIfRepeatedGeneId(genome2Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList(), nameof(genome2Genes));

        return FindOrthologsFromHits(
            SearchNucleotideHits(genome1Genes, genome2Genes, maxEValue, dust),
            SearchNucleotideHits(genome2Genes, genome1Genes, maxEValue, dust),
            maxEValue,
            minCoverage);
    }

    private static void ThrowIfUnknownAlgorithm(ProteinSearchAlgorithm algorithm)
    {
        if (!Enum.IsDefined(algorithm))
            throw new ArgumentOutOfRangeException(nameof(algorithm), algorithm, "Unknown protein search algorithm.");
    }

    private static void ThrowIfUnknownMode(BlastCompositionAdjustment.Mode compositionBasedStatistics)
    {
        if (!Enum.IsDefined(compositionBasedStatistics))
            throw new ArgumentOutOfRangeException(nameof(compositionBasedStatistics), compositionBasedStatistics, "comp_based_stats is 0, 1, 2 or 3.");
    }

    /// <summary>
    /// Orthologs as <b>reciprocal best hits of protein alignments</b>, the criterion of Moreno-Hagelsieb &amp; Latimer (2008):
    /// hits ranked by bit score, then by E-value; E-value ≤ 1×10⁻⁶; the alignment covering at least 50% of one of the two
    /// proteins; recommended final Smith-Waterman alignment. Alignments come from <see cref="SearchProteinHits"/>, by default
    /// the seeded <c>blastp</c> search with soft masking, Smith-Waterman final alignment and BLASTP's composition-based statistics
    /// (<c>-seg yes -soft_masking true -use_sw_tback -comp_based_stats 2</c>; the authors' <c>-F "m S" -s T</c>). Equal bit
    /// score and E-value are resolved by ordinal gene id.
    /// </summary>
    /// <param name="genome1Genes">Proteome 1 (<see cref="Gene.Sequence"/> = amino acids).</param>
    /// <param name="genome2Genes">Proteome 2.</param>
    /// <param name="maxEValue">Maximum E-value (default 1e-6).</param>
    /// <param name="minCoverage">Minimum aligned fraction of at least one of the two proteins (default 0.5).</param>
    /// <param name="compositionBasedStatistics"><c>-comp_based_stats</c> (default 2; None = plain BLOSUM62).</param>
    /// <param name="algorithm">Search algorithm (see <see cref="ProteinSearchAlgorithm"/>).</param>
    /// <param name="softMasking">SEG soft masking of the query (default on, as recommended by the authors; no effect with
    /// <see cref="ProteinSearchAlgorithm.Exhaustive"/>).</param>
    /// <returns>Reciprocal pairs. Identity = identities / alignment columns, AlignmentLength = columns,
    /// Coverage = the larger of the two aligned fractions.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">Two genes with a sequence in one genome have the same id.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxEValue"/> is not greater than 0, or
    /// <paramref name="minCoverage"/> is outside [0, 1].</exception>
    public static IEnumerable<OrthologPair> FindOrthologsByAlignment(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        double maxEValue = DefaultRbhMaxEValue,
        double minCoverage = DefaultMinCoverage,
        BlastCompositionAdjustment.Mode compositionBasedStatistics = DefaultProteinCompositionBasedStats,
        ProteinSearchAlgorithm algorithm = ProteinSearchAlgorithm.BlastpSmithWaterman,
        bool softMasking = true)
    {
        ArgumentGuard.ThrowIfNotPositive(maxEValue);
        ArgumentGuard.ThrowIfNotFraction(minCoverage);
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ThrowIfRepeatedGeneId(genome1Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList(), nameof(genome1Genes));
        ThrowIfRepeatedGeneId(genome2Genes.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList(), nameof(genome2Genes));

        ThrowIfUnknownMode(compositionBasedStatistics);
        ThrowIfUnknownAlgorithm(algorithm);

        return FindOrthologsFromHits(
            SearchProteinHits(genome1Genes, genome2Genes, maxEValue, compositionBasedStatistics, algorithm, softMasking),
            SearchProteinHits(genome2Genes, genome1Genes, maxEValue, compositionBasedStatistics, algorithm, softMasking),
            maxEValue,
            minCoverage);
    }

    /// <summary>
    /// The reciprocal-best-hit criterion of <see cref="FindOrthologsByAlignment"/> applied to precomputed hits
    /// (for example BLASTP output with any scoring options).
    /// </summary>
    /// <param name="hits1To2">Hits of genome-1 queries against genome 2.</param>
    /// <param name="hits2To1">Hits of genome-2 queries against genome 1.</param>
    /// <param name="maxEValue">Maximum E-value.</param>
    /// <param name="minCoverage">Minimum aligned fraction (match span / length) of at least one of the two proteins.</param>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxEValue"/> is not greater than 0, or
    /// <paramref name="minCoverage"/> is outside [0, 1].</exception>
    public static IEnumerable<OrthologPair> FindOrthologsFromHits(
        IReadOnlyList<HomologyHit> hits1To2,
        IReadOnlyList<HomologyHit> hits2To1,
        double maxEValue = DefaultRbhMaxEValue,
        double minCoverage = DefaultMinCoverage)
    {
        ArgumentGuard.ThrowIfNotPositive(maxEValue);
        ArgumentGuard.ThrowIfNotFraction(minCoverage);
        ArgumentNullException.ThrowIfNull(hits1To2);
        ArgumentNullException.ThrowIfNull(hits2To1);

        static double Coverage(HomologyHit h) => Math.Max(
            h.QueryLength > 0 ? (double)h.QueryMatchSpan / h.QueryLength : 0,
            h.SubjectLength > 0 ? (double)h.SubjectMatchSpan / h.SubjectLength : 0);

        Dictionary<string, HomologyHit> BestHits(IReadOnlyList<HomologyHit> hits) => hits
            .Where(h => h.EValue <= maxEValue && Coverage(h) >= minCoverage)
            .GroupBy(h => h.QueryId)
            .ToDictionary(
                g => g.Key,
                g => g.OrderByDescending(h => h.BitScore)
                    .ThenBy(h => h.EValue)
                    .ThenBy(h => h.SubjectId, StringComparer.Ordinal)
                    .First());

        var best1 = BestHits(hits1To2);
        var best2 = BestHits(hits2To1);
        var pairs = new List<OrthologPair>();
        foreach (var hit in best1.Values)
        {
            if (best2.TryGetValue(hit.SubjectId, out var back) && back.SubjectId == hit.QueryId)
            {
                pairs.Add(new OrthologPair(
                    hit.QueryId,
                    hit.SubjectId,
                    hit.AlignmentColumns > 0 ? (double)hit.Identities / hit.AlignmentColumns : 0,
                    Coverage(hit),
                    hit.AlignmentColumns));
            }
        }

        return pairs;
    }

    // --- InParanoid (Remm et al. 2001; rules and defaults of InParanoid 4.1) ---

    /// <summary>Parameters of InParanoid; the defaults are those of InParanoid 4.1.</summary>
    public sealed record InParanoidOptions
    {
        /// <summary>Hits below this bit score are ignored; also the score given to a missing reverse hit (40).</summary>
        public double BitScoreCutoff { get; init; } = 40;

        /// <summary>The match span must cover at least this fraction of both sequences (0.5).</summary>
        public double SequenceOverlapCutoff { get; init; } = 0.5;

        /// <summary>The aligned segments themselves must cover at least this fraction of both sequences (0.25).</summary>
        public double SegmentCoverageCutoff { get; init; } = 0.25;

        /// <summary>In-paralogs with a lower confidence are not reported (0.05).</summary>
        public double ConfidenceCutoff { get; init; } = 0.05;

        /// <summary>A seed ortholog held by a stronger group above this confidence merges the two groups (0.5).</summary>
        public double GroupOverlapCutoff { get; init; } = 0.5;

        /// <summary>Score difference treated as equal (0).</summary>
        public double GreyZone { get; init; }

        /// <summary>A seed pair is rejected when an outgroup hit beats it by more than this many bits (50).</summary>
        public double OutgroupCutoff { get; init; } = 50;

        /// <summary>
        /// The built-in search of <see cref="FindInParanoidGroups"/> (InParanoid <c>$blast_two_passes</c>, default on):
        /// pass 1 selects the pairs that reach <see cref="BitScoreCutoff"/> with unconditional compositional matrix adjustment
        /// and SEG soft masking (<c>-C3 -F"m S"</c>); pass 2 aligns those pairs with no adjustment and no filter
        /// (<c>-C0 -FF</c>) and supplies the scores and lengths. Off = InParanoid's one-pass search (BLASTP default <c>-C2</c>,
        /// soft masked: <c>-F"m S"</c>). Not used for precomputed hits.
        /// </summary>
        public bool TwoPassBlast { get; init; } = true;

        /// <summary>
        /// The built-in search of <see cref="FindInParanoidGroups"/>: <see cref="ProteinSearchAlgorithm.Blastp"/> (default;
        /// InParanoid runs heuristic <c>blastall</c> and sums the HSPs of a pair) or, as explicit alternatives, one
        /// Smith-Waterman alignment per pair with seeding or exhaustively. Not used for precomputed hits.
        /// </summary>
        public ProteinSearchAlgorithm SearchAlgorithm { get; init; } = ProteinSearchAlgorithm.Blastp;

        /// <summary>Throws for a negative or NaN score and for a fraction outside [0, 1].</summary>
        internal void Validate()
        {
            ArgumentGuard.ThrowIfNotNonNegative(BitScoreCutoff);
            ArgumentGuard.ThrowIfNotFraction(SequenceOverlapCutoff);
            ArgumentGuard.ThrowIfNotFraction(SegmentCoverageCutoff);
            ArgumentGuard.ThrowIfNotFraction(ConfidenceCutoff);
            ArgumentGuard.ThrowIfNotFraction(GroupOverlapCutoff);
            ArgumentGuard.ThrowIfNotNonNegative(GreyZone);
            ArgumentGuard.ThrowIfNotNonNegative(OutgroupCutoff);
            ThrowIfUnknownAlgorithm(SearchAlgorithm);
        }
    }

    /// <summary>A member of an InParanoid group.</summary>
    /// <param name="GeneId">Protein id.</param>
    /// <param name="Confidence">(score(seed, gene) − S) / (score(seed, seed) − S), S = score of the seed ortholog pair;
    /// 1 for the seed itself.</param>
    public readonly record struct InParalog(string GeneId, double Confidence);

    /// <summary>An InParanoid ortholog group.</summary>
    /// <param name="Score">Symmetrised bit score of the seed ortholog pair.</param>
    /// <param name="SeedA">Seed ortholog of species A.</param>
    /// <param name="SeedB">Seed ortholog of species B.</param>
    /// <param name="MembersA">In-paralogs of species A, by decreasing confidence.</param>
    /// <param name="MembersB">In-paralogs of species B, by decreasing confidence.</param>
    public sealed record InParanoidGroup(
        int Score,
        string SeedA,
        string SeedB,
        IReadOnlyList<InParalog> MembersA,
        IReadOnlyList<InParalog> MembersB);

    /// <summary>
    /// InParanoid ortholog groups with in-paralogs for two proteomes, using <see cref="SearchProteinHits"/> for the four
    /// searches (A→B, B→A, A→A, B→B) with InParanoid 4.1's BLAST settings (<see cref="InParanoidOptions.TwoPassBlast"/>).
    /// As InParanoid, the database size of the E-values is 5,000,000 (<c>blastall -z</c>), every subject is kept
    /// (<c>-v</c>, <c>-b</c>) and the non-overlapping HSPs of a pair are summed (<see cref="CombineHighScoringPairs"/>). The
    /// search is <see cref="BlastProteinSearch"/> (BLAST+ procedure), not legacy <c>blastall</c>. To use BLASTP output, pass
    /// the hits to <see cref="FindInParanoidGroupsFromHits"/>.
    /// </summary>
    /// <param name="speciesA">Proteome A (amino-acid <see cref="Gene.Sequence"/>, unique ids; order = FASTA order).</param>
    /// <param name="speciesB">Proteome B.</param>
    /// <param name="options">InParanoid parameters; null = defaults.</param>
    /// <param name="outgroup">Optional outgroup proteome.</param>
    /// <exception cref="ArgumentNullException">A proteome is null.</exception>
    public static IReadOnlyList<InParanoidGroup> FindInParanoidGroups(
        IReadOnlyList<Gene> speciesA,
        IReadOnlyList<Gene> speciesB,
        InParanoidOptions? options = null,
        IReadOnlyList<Gene>? outgroup = null)
    {
        ArgumentNullException.ThrowIfNull(speciesA);
        ArgumentNullException.ThrowIfNull(speciesB);

        var a = speciesA.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();
        var b = speciesB.Where(g => !string.IsNullOrEmpty(g.Sequence)).ToList();

        options ??= new InParanoidOptions();
        options.Validate();

        IReadOnlyList<HomologyHit> Search(IReadOnlyList<Gene> queries, IReadOnlyList<Gene> database) =>
            InParanoidSearch(queries, database, options);

        return FindInParanoidGroupsFromHits(
            a.Select(g => g.Id).ToList(),
            b.Select(g => g.Id).ToList(),
            Search(a, b),
            Search(b, a),
            Search(a, a),
            Search(b, b),
            options,
            outgroup is null ? null : Search(a, outgroup),
            outgroup is null ? null : Search(b, outgroup));
    }

    // inparanoid.pl 4.1: blastall -z 5000000.
    private const long InParanoidEffectiveDatabaseLength = 5_000_000;

    /// <summary>One InParanoid comparison: <c>do_blast_2pass</c> or <c>do_blast_1pass</c> of inparanoid.pl 4.1.</summary>
    private static IReadOnlyList<HomologyHit> InParanoidSearch(
        IReadOnlyList<Gene> queries, IReadOnlyList<Gene> database, InParanoidOptions options)
    {
        IReadOnlyList<HomologyHit> Run(
            IReadOnlyList<Gene> q, IReadOnlyList<Gene> db, BlastCompositionAdjustment.Mode mode, bool softMasking) =>
            CombineHighScoringPairs(
                SearchProteins(
                    q, db, DefaultSearchMaxEValue, mode, options.SearchAlgorithm, softMasking, InParanoidEffectiveDatabaseLength),
                options.BitScoreCutoff);

        if (!options.TwoPassBlast)
            return Run(queries, database, DefaultProteinCompositionBasedStats, softMasking: true);

        var selected = Run(queries, database, BlastCompositionAdjustment.Mode.Unconditional, softMasking: true)
            .Where(h => h.BitScore >= options.BitScoreCutoff)
            .ToLookup(h => h.QueryId, h => h.SubjectId, StringComparer.Ordinal);

        // Pass 2 searches, per query, the database of the sequences selected in pass 1.
        var hits = new List<HomologyHit>();
        foreach (var query in queries)
        {
            var subjects = selected[query.Id].ToHashSet(StringComparer.Ordinal);
            if (subjects.Count > 0)
                hits.AddRange(Run(
                    [query], database.Where(g => subjects.Contains(g.Id)).ToList(), BlastCompositionAdjustment.Mode.None,
                    softMasking: false));
        }

        return hits;
    }

    /// <summary>
    /// The InParanoid clustering applied to precomputed hits: overlap and bit-score filtering; symmetrised inter-species
    /// scores; seed orthologs = mutual best hits (ties kept); in-paralogs = intra-species hits scoring at least as high as the
    /// best inter-species hit of both genes, with confidence values; merging, deletion and division of overlapping groups;
    /// reassignment of the members of a group left empty on one side.
    /// </summary>
    /// <remarks>
    /// InParanoid's optional bootstrap values of seed orthologs are not computed: the published description does not define
    /// the resampling (docs/Evidence/COMPGEN-ORTHO-001-Evidence.md).
    /// </remarks>
    /// <param name="idsA">All proteins of species A, in FASTA order (the order breaks ties).</param>
    /// <param name="idsB">All proteins of species B.</param>
    /// <param name="hitsAB">Hits A→B, per query in decreasing score order; the HSPs of a pair are combined
    /// (<see cref="CombineHighScoringPairs"/>).</param>
    /// <param name="hitsBA">Hits B→A.</param>
    /// <param name="hitsAA">Hits A→A including self hits, per query in decreasing score order.</param>
    /// <param name="hitsBB">Hits B→B including self hits.</param>
    /// <param name="options">InParanoid parameters; null = defaults.</param>
    /// <param name="hitsAOutgroup">Optional hits of A against an outgroup species.</param>
    /// <param name="hitsBOutgroup">Optional hits of B against the outgroup species.</param>
    /// <returns>Groups ordered by decreasing seed score.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">Ids of one species are not unique.</exception>
    public static IReadOnlyList<InParanoidGroup> FindInParanoidGroupsFromHits(
        IReadOnlyList<string> idsA,
        IReadOnlyList<string> idsB,
        IReadOnlyList<HomologyHit> hitsAB,
        IReadOnlyList<HomologyHit> hitsBA,
        IReadOnlyList<HomologyHit> hitsAA,
        IReadOnlyList<HomologyHit> hitsBB,
        InParanoidOptions? options = null,
        IReadOnlyList<HomologyHit>? hitsAOutgroup = null,
        IReadOnlyList<HomologyHit>? hitsBOutgroup = null)
    {
        ArgumentNullException.ThrowIfNull(idsA);
        ArgumentNullException.ThrowIfNull(idsB);
        ArgumentNullException.ThrowIfNull(hitsAB);
        ArgumentNullException.ThrowIfNull(hitsBA);
        ArgumentNullException.ThrowIfNull(hitsAA);
        ArgumentNullException.ThrowIfNull(hitsBB);
        options ??= new InParanoidOptions();
        options.Validate();

        var indexA = IndexIds(idsA, nameof(idsA));
        var indexB = IndexIds(idsB, nameof(idsB));

        // blast_parser.pl: one line per pair.
        hitsAB = CombineHighScoringPairs(hitsAB, options.BitScoreCutoff);
        hitsBA = CombineHighScoringPairs(hitsBA, options.BitScoreCutoff);
        hitsAA = CombineHighScoringPairs(hitsAA, options.BitScoreCutoff);
        hitsBB = CombineHighScoringPairs(hitsBB, options.BitScoreCutoff);
        hitsAOutgroup = hitsAOutgroup is null ? null : CombineHighScoringPairs(hitsAOutgroup, options.BitScoreCutoff);
        hitsBOutgroup = hitsBOutgroup is null ? null : CombineHighScoringPairs(hitsBOutgroup, options.BitScoreCutoff);

        bool Passes(HomologyHit h) =>
            h.QueryMatchSpan >= options.SequenceOverlapCutoff * h.QueryLength &&
            h.SubjectMatchSpan >= options.SequenceOverlapCutoff * h.SubjectLength &&
            h.QueryMatchLength >= options.SegmentCoverageCutoff * h.QueryLength &&
            h.SubjectMatchLength >= options.SegmentCoverageCutoff * h.SubjectLength &&
            h.BitScore >= options.BitScoreCutoff;

        // Inter-species scores, keyed (a, b): A→B and B→A, a missing direction counted as the cut-off, then averaged.
        var forward = new Dictionary<(int, int), double>();
        var backward = new Dictionary<(int, int), double>();
        var neighboursA = Lists(idsA.Count);
        var neighboursB = Lists(idsB.Count);
        foreach (var h in hitsAB.Where(Passes))
        {
            if (!indexA.TryGetValue(h.QueryId, out int a) || !indexB.TryGetValue(h.SubjectId, out int b))
                continue;
            if (!forward.ContainsKey((a, b)))
                neighboursA[a].Add(b);
            forward[(a, b)] = h.BitScore;
        }
        foreach (var h in hitsBA.Where(Passes))
        {
            if (!indexB.TryGetValue(h.QueryId, out int b) || !indexA.TryGetValue(h.SubjectId, out int a))
                continue;
            if (!backward.ContainsKey((a, b)))
                neighboursB[b].Add(a);
            backward[(a, b)] = h.BitScore;
        }

        var pairScore = new Dictionary<(int A, int B), int>();
        foreach (var key in forward.Keys.Union(backward.Keys))
        {
            double ab = forward.TryGetValue(key, out double f) ? f : options.BitScoreCutoff;
            double ba = backward.TryGetValue(key, out double r) ? r : options.BitScoreCutoff;
            pairScore[key] = (int)((ab + ba) / 2.0 + 0.5);
        }

        // Best inter-species hits (all within the grey zone of the best score).
        var bestScoreA = new int[idsA.Count];
        var bestScoreB = new int[idsB.Count];
        var bestA = BestInterSpeciesHits(neighboursA, bestScoreA, (a, b) => pairScore[(a, b)], options.GreyZone);
        var bestB = BestInterSpeciesHits(neighboursB, bestScoreB, (b, a) => pairScore[(a, b)], options.GreyZone);

        // Seed ortholog pairs, ordered by decreasing score (ties: smaller sum of the FASTA positions).
        var seeds = new List<(int A, int B, int Score)>();
        for (int a = 0; a < idsA.Count; a++)
            foreach (int b in bestA[a])
                if (bestB[b].Contains(a))
                    seeds.Add((a, b, pairScore[(a, b)]));
        seeds = seeds.OrderByDescending(s => s.Score).ThenBy(s => s.A + s.B).ToList(); // stable

        var rejected = new bool[seeds.Count];
        if (hitsAOutgroup is not null || hitsBOutgroup is not null)
        {
            var outA = BestOutgroupScores(hitsAOutgroup, indexA, Passes);
            var outB = BestOutgroupScores(hitsBOutgroup, indexB, Passes);
            for (int i = 0; i < seeds.Count; i++)
            {
                rejected[i] =
                    (outA.TryGetValue(seeds[i].A, out double sa) && sa - seeds[i].Score > options.OutgroupCutoff) ||
                    (outB.TryGetValue(seeds[i].B, out double sb) && sb - seeds[i].Score > options.OutgroupCutoff);
            }
        }

        var intraA = IntraSpeciesScores(hitsAA, indexA, seeds.Select(s => s.A).ToHashSet(), Passes);
        var intraB = IntraSpeciesScores(hitsBB, indexB, seeds.Select(s => s.B).ToHashSet(), Passes);

        // In-paralog clustering.
        var sideA = new InParanoidSide(idsA.Count, seeds.Count, intraA, bestScoreA);
        var sideB = new InParanoidSide(idsB.Count, seeds.Count, intraB, bestScoreB);
        for (int i = 0; i < seeds.Count; i++)
        {
            if (rejected[i])
                continue;

            var (a, b, score) = seeds[i];
            int merge = -1;
            bool delete = false;
            for (int j = 0; j < i; j++)
            {
                bool hasA = sideA.Members[j].Contains(a);
                bool hasB = sideB.Members[j].Contains(b);
                if (hasA && hasB)
                {
                    merge = j; // both seeds already in group j
                    break;
                }
                if (seeds[j].Score - score <= options.GreyZone && (seeds[j].A == a || seeds[j].B == b))
                {
                    merge = j; // competing, equally scoring seed pairs
                    break;
                }
                if ((hasA || hasB) && seeds[j].Score - score > options.BitScoreCutoff)
                {
                    delete = true; // one seed belongs to a much stronger group
                    break;
                }
                if ((hasA && sideA.Confidence[a] > options.GroupOverlapCutoff) ||
                    (hasB && sideB.Confidence[b] > options.GroupOverlapCutoff))
                {
                    merge = j; // a seed is close to the centre of group j
                    break;
                }
                // Any other overlap divides the two groups (handled member by member below).
            }

            if (delete)
                continue;

            sideA.AddParalogs(i, merge, a, score, options.ConfidenceCutoff);
            sideB.AddParalogs(i, merge, b, score, options.ConfidenceCutoff);
        }

        // Drop empty groups; groups by decreasing size, then stably by decreasing seed score.
        var order = OrderGroups(Enumerable.Range(0, seeds.Count));

        // Members of a group that lost one species entirely move to the group holding their closest confidence-1 in-paralog.
        foreach (int i in order)
        {
            int countA = sideA.Members[i].Count, countB = sideB.Members[i].Count;
            if (countA == 0 && countB > 0)
                sideB.ReassignOrphans(i, order);
            if (countA > 0 && countB == 0)
                sideA.ReassignOrphans(i, order);
        }
        order = OrderGroups(order);

        return order.Select(i => new InParanoidGroup(
            seeds[i].Score,
            idsA[seeds[i].A],
            idsB[seeds[i].B],
            sideA.Report(i, idsA),
            sideB.Report(i, idsB))).ToList();

        List<int> OrderGroups(IEnumerable<int> groups) => groups
            .Where(i => sideA.Members[i].Count + sideB.Members[i].Count > 0)
            .OrderByDescending(i => seeds[i].Score)
            .ThenByDescending(i => sideA.Members[i].Count + sideB.Members[i].Count) // stable
            .ToList();
    }

    private static Dictionary<string, int> IndexIds(IReadOnlyList<string> ids, string parameterName)
    {
        var index = new Dictionary<string, int>(ids.Count, StringComparer.Ordinal);
        for (int i = 0; i < ids.Count; i++)
        {
            if (!index.TryAdd(ids[i], i))
                throw new ArgumentException($"Duplicate id '{ids[i]}'.", parameterName);
        }

        return index;
    }

    private static List<int>[] Lists(int count)
    {
        var lists = new List<int>[count];
        for (int i = 0; i < count; i++)
            lists[i] = new List<int>();
        return lists;
    }

    private static List<int>[] BestInterSpeciesHits(
        List<int>[] neighbours, int[] bestScore, Func<int, int, int> score, double greyZone)
    {
        var best = Lists(neighbours.Length);
        for (int q = 0; q < neighbours.Length; q++)
        {
            if (neighbours[q].Count == 0)
                continue;

            var sorted = neighbours[q].OrderByDescending(s => score(q, s)).ToList(); // stable
            bestScore[q] = score(q, sorted[0]);
            best[q] = sorted.TakeWhile(s => bestScore[q] - score(q, s) <= greyZone).ToList();
        }

        return best;
    }

    private static Dictionary<int, double> BestOutgroupScores(
        IReadOnlyList<HomologyHit>? hits, Dictionary<string, int> index, Func<HomologyHit, bool> passes)
    {
        var best = new Dictionary<int, double>();
        foreach (var h in (hits ?? Array.Empty<HomologyHit>()).Where(passes))
        {
            if (index.TryGetValue(h.QueryId, out int q))
                best.TryAdd(q, h.BitScore); // hits are in decreasing score order
        }

        return best;
    }

    private static (Dictionary<(int, int), int> Scores, Dictionary<int, List<int>> Hits) IntraSpeciesScores(
        IReadOnlyList<HomologyHit> hits, Dictionary<string, int> index, HashSet<int> seedGenes,
        Func<HomologyHit, bool> passes)
    {
        var scores = new Dictionary<(int, int), int>();
        var lists = new Dictionary<int, List<int>>();
        foreach (var h in hits.Where(passes))
        {
            if (!index.TryGetValue(h.QueryId, out int q) || !index.TryGetValue(h.SubjectId, out int s) ||
                !seedGenes.Contains(q))
                continue;

            if (!lists.TryGetValue(q, out var list))
                lists[q] = list = new List<int>();
            if (!scores.ContainsKey((q, s)))
                list.Add(s);
            scores[(q, s)] = (int)(h.BitScore + 0.5);
        }

        return (scores, lists);
    }

    /// <summary>Group membership and confidence values of one species during InParanoid clustering.</summary>
    private sealed class InParanoidSide
    {
        private readonly Dictionary<(int, int), int> _scores;
        private readonly Dictionary<int, List<int>> _hits;
        private readonly int[] _bestInterScore;

        public InParanoidSide(
            int genes, int groups,
            (Dictionary<(int, int), int> Scores, Dictionary<int, List<int>> Hits) intra, int[] bestInterScore)
        {
            (_scores, _hits) = intra;
            _bestInterScore = bestInterScore;
            Confidence = new double[genes];
            Members = Lists(groups);
        }

        /// <summary>Latest confidence value computed for each gene.</summary>
        public double[] Confidence { get; }

        public List<int>[] Members { get; }

        private int Score(int a, int b) => _scores.TryGetValue((a, b), out int s) ? s : 0;

        private double ConfidenceOf(int seed, int gene, int seedScore)
        {
            int self = Score(seed, seed);
            if (self == seedScore)
                return Score(seed, gene) == self ? 1.0 : 0.0;
            return (double)(Score(seed, gene) - seedScore) / (self - seedScore);
        }

        public void AddParalogs(int group, int merge, int seed, int seedScore, double confidenceCutoff)
        {
            var candidates = new List<int>();
            var hits = _hits.TryGetValue(seed, out var list) ? list : new List<int>();
            for (int rank = 0; rank < hits.Count; rank++)
            {
                int gene = hits[rank];
                if (gene != seed &&
                    !(Score(seed, gene) >= _bestInterScore[seed] && Score(seed, gene) >= _bestInterScore[gene]))
                    continue;

                double here = ConfidenceOf(seed, gene, seedScore);
                bool accept = true;
                for (int k = 0; k < group; k++)
                {
                    if (!Members[k].Contains(gene))
                        continue;

                    // Already in group k: it stays there when closer to that seed (never for the top hit).
                    if (Confidence[gene] >= here && rank != 0)
                        accept = false;
                    else
                        Members[k].RemoveAll(m => m == gene);
                    break;
                }

                if (accept)
                    candidates.Add(gene);
            }

            var kept = new List<int>();
            foreach (int gene in candidates)
            {
                Confidence[gene] = ConfidenceOf(seed, gene, seedScore);
                if (Confidence[gene] >= confidenceCutoff)
                    kept.Add(gene);
            }

            var target = Members[merge >= 0 ? merge : group];
            foreach (int gene in kept)
            {
                if (merge < 0 || !target.Contains(gene))
                    target.Add(gene);
            }
        }

        public void ReassignOrphans(int group, IReadOnlyList<int> groups)
        {
            foreach (int orphan in Members[group].ToList())
            {
                int bestScore = 0, bestGroup = -1;
                foreach (int j in groups)
                {
                    if (j == group)
                        continue;
                    foreach (int member in Members[j])
                    {
                        if (Confidence[member] == 1.0 && Score(orphan, member) > bestScore)
                        {
                            bestScore = Score(orphan, member);
                            bestGroup = j;
                        }
                    }
                }

                if (bestGroup >= 0)
                    Members[bestGroup].Add(orphan);
                Members[group].Clear();
            }
        }

        public IReadOnlyList<InParalog> Report(int group, IReadOnlyList<string> ids) => Members[group]
            .OrderByDescending(m => Confidence[m])
            .Select(m => new InParalog(ids[m], Confidence[m]))
            .ToList();
    }
}
