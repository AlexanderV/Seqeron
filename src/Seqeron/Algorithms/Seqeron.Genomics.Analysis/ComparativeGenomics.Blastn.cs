using System.Numerics;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// The BLASTN (<c>-task blastn</c>) search shared by ANIb (<see cref="CalculateANI"/>) and nucleotide reciprocal best
/// hits (<see cref="FindOrthologsByNucleotideAlignment"/>): both strands, BLAST's 11-mer word finder over the packed
/// database sequence, ungapped extension (gap
/// trigger 27 bits), preliminary gapped X-drop extension (30 bits) and BLAST's X-drop traceback (NCBI
/// <c>blast_gapalign.c</c> <c>ALIGN_EX</c> tie rules) under <see cref="SequenceAligner.BlastDna"/> (+2/−3,
/// gap 5 + 2·k), E-values from <see cref="BlastStatistics"/>.
/// </summary>
public static partial class ComparativeGenomics
{
    // blastn-task search options in bits (BLAST+ blast_options.h): ungapped X-drop trigger and gapped X-drop.
    private const double BlastnUngappedXDropBits = 20.0;
    private const double BlastnGapTriggerBits = 27.0;
    private const double BlastnGappedXDropBits = 30.0;

    /// <summary>blastn-task default <c>-xdrop_gap_final</c> (<c>BLAST_GAP_X_DROPOFF_FINAL_NUCL</c>).</summary>
    private const double BlastnFinalXDropBits = 100.0;

    // Ungapped Karlin-Altschul λ, K, H of reward 2 / penalty −3 for an unambiguous query (Statistics_lambda, _kappa,
    // _entropy of the BLAST+ 2.12 XML report), used by the gap trigger and by the ungapped (−ungapped) search.
    private const double BlastnUngappedLambda = 0.633731443099174;
    private const double BlastnUngappedK = 0.408145662544724;
    private const double BlastnUngappedH = 0.91243839227971;

    /// <summary>β of the ungapped length adjustment (<c>s_GetUngappedBeta</c>: −2 for reward 2 / penalty −3).</summary>
    private const double BlastnUngappedBeta = -2;

    /// <summary><c>BlastGetStartForGappedAlignmentNucl</c>: an identity run longer than this is a good start.</summary>
    private const int BlastnMaxStartIdentityRun = 10;

    /// <summary><c>CUTOFF_E_BLASTN</c>: the word finder's E-value in an ungapped search.</summary>
    private const double BlastnUngappedCutoffEValue = 0.05;

    /// <summary>blastn-task <c>min_diag_separation</c> (<c>blast_nucl_options.cpp</c>).</summary>
    private const int BlastnMinDiagSeparation = 50;

    private const int BlastnGapInSubject = 1; // alignment column consuming a query base only
    private const int BlastnGapInQuery = 2;   // alignment column consuming a subject base only
    private const byte BlastnOpMask = 0x07;
    private const byte BlastnExtendGapInQuery = 0x10;
    private const byte BlastnExtendGapInSubject = 0x40;

    private const string BlastnNucleotideCodes = "ACGTRYMKWSBDHVN";

    /// <summary>Options that differ between the callers of the BLASTN search.</summary>
    /// <param name="MaxEValue">E-value cut-off (<c>-evalue</c>).</param>
    /// <param name="FinalXDropBits">Traceback X-drop in bits (<c>-xdrop_gap_final</c>).</param>
    /// <param name="Dust">Query DUST filtering as soft mask (<c>-dust "20 64 1" -soft_masking true</c>): a word
    /// overlapping a low-complexity interval does not seed; extensions see the unmasked sequence.</param>
    private readonly record struct BlastnOptions(double MaxEValue, double FinalXDropBits, bool Dust);

    /// <summary>One alignment (HSP) of a query (either strand) against one database record.</summary>
    private readonly record struct BlastnHit(
        int Subject, int Score, int Identities, int Columns, int GapColumns, int QuerySpan, int SubjectSpan);

    /// <summary>Alignment or segment: score and extent (ends exclusive) in oriented-query and subject coordinates.</summary>
    private readonly record struct BlastnExtent(int Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd);

    /// <summary>Upper-cases, maps U to T and every symbol that is not an IUPAC nucleotide code to N.</summary>
    private static string NormalizeBlastnSequence(string sequence) =>
        string.Create(sequence.Length, sequence, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = char.ToUpperInvariant(source[i]);
                if (c == 'U')
                    c = 'T';
                span[i] = BlastnNucleotideCodes.Contains(c) ? c : 'N';
            }
        });

    /// <summary>NCBI4NA bit mask (A 1, C 2, G 4, T 8) of an IUPAC nucleotide code.</summary>
    private static int BlastnBaseMask(char c) => c switch
    {
        'A' => 1,
        'C' => 2,
        'G' => 4,
        'T' => 8,
        'R' => 5,
        'Y' => 10,
        'M' => 3,
        'K' => 12,
        'W' => 9,
        'S' => 6,
        'B' => 14,
        'D' => 13,
        'H' => 11,
        'V' => 7,
        _ => 15,
    };

    /// <summary>
    /// BLASTN column score (<c>blast_stat.c</c> <c>BlastScoreBlkNuclMatrixCreate</c>): non-overlapping codes score the
    /// penalty; overlapping codes score round(((d−1)·penalty + reward) / d), d the larger degeneracy
    /// (+2/−3: two-fold −1, three-fold −1, N −2), ties rounded away from zero.
    /// </summary>
    private static int BlastnColumnScore(char query, char subject) =>
        BlastnScoreTable.Scores[query * BlastnScoreTable.Width + subject];

    /// <summary><see cref="BlastnColumnScore"/> of every pair of normalized (ASCII) letters, tabulated.</summary>
    private static class BlastnScoreTable
    {
        public const int Width = 128;

        public static readonly int[] Scores = Create();

        private static int[] Create()
        {
            var scoring = SequenceAligner.BlastDna;
            var scores = new int[Width * Width];
            foreach (char query in BlastnNucleotideCodes)
            {
                foreach (char subject in BlastnNucleotideCodes)
                {
                    int q = BlastnBaseMask(query), s = BlastnBaseMask(subject);
                    int degeneracy = Math.Max(BitOperations.PopCount((uint)q), BitOperations.PopCount((uint)s));
                    scores[query * Width + subject] = (q & s) == 0
                        ? scoring.Mismatch
                        : (int)Math.Round(((degeneracy - 1) * scoring.Mismatch + scoring.Match) / (double)degeneracy,
                            MidpointRounding.AwayFromZero);
                }
            }

            return scores;
        }
    }

    /// <summary>BLASTN search of one query, both strands, keeping the HSPs with E ≤ <c>-evalue</c>.</summary>
    private static List<BlastnHit> SearchBlastn(
        string fragment, List<BlastnSubject> subjects, long databaseLength, bool gapped, BlastnOptions options)
    {
        var scoring = SequenceAligner.BlastDna;
        var gappedStatistics = BlastStatistics.GetBlastnGappedParameters(scoring);
        var ungappedStatistics = new BlastStatistics.Parameters(
            scoring.Match, scoring.Mismatch, 0, 0, BlastnUngappedLambda, BlastnUngappedK, BlastnUngappedH,
            BlastnUngappedLambda / BlastnUngappedH, BlastnUngappedBeta, false);
        var statistics = gapped ? gappedStatistics : ungappedStatistics;

        // BLAST_Cutoffs: raw scores equivalent to the bit values of the gap trigger and the gapped X-drops.
        int gapTrigger = (int)((BlastnGapTriggerBits * Math.Log(2) + Math.Log(BlastnUngappedK)) / BlastnUngappedLambda);
        int xDrop = (int)(BlastnGappedXDropBits * Math.Log(2) / gappedStatistics.Lambda);
        int finalXDrop = (int)(options.FinalXDropBits * Math.Log(2) / gappedStatistics.Lambda);
        int ungappedXDrop = (int)Math.Ceiling(BlastnUngappedXDropBits * Math.Log(2) / BlastnUngappedLambda);

        bool IsSignificant(int score) => BlastStatistics.EValue(
            score, statistics, fragment.Length, databaseLength, subjects.Count) <= options.MaxEValue;

        // cutoff_score (BLAST_Cutoffs, blast_parameters.c): the raw score of -evalue. It takes the score as it is, also
        // where the E-value rounds an odd score down, so the gapped stages keep (and let contain others) alignments that
        // the E-value test drops afterwards.
        var rawStatistics = statistics with { RoundDown = false };
        int low = 0, hitCutoff = int.MaxValue;
        while (low + 1 < hitCutoff)
        {
            int middle = low + (hitCutoff - low) / 2;
            if (BlastStatistics.EValue(middle, rawStatistics, fragment.Length, databaseLength, subjects.Count)
                <= options.MaxEValue)
            {
                hitCutoff = middle;
            }
            else
            {
                low = middle;
            }
        }

        bool ReachesCutoff(int score) => score >= hitCutoff;

        // Saving cut-off of the word finder (BlastInitialWordParametersUpdate): the gap trigger (gapped) or the raw
        // score of E = 0.05 over the average record (ungapped), never above the score -evalue asks for.
        int cutoff = gapTrigger;
        if (!gapped)
        {
            long averageLength = databaseLength / subjects.Count;
            double searchSpace = (double)Math.Min(averageLength, 2L * fragment.Length) * averageLength;
            cutoff = (int)Math.Ceiling(Math.Log(BlastnUngappedK * searchSpace / BlastnUngappedCutoffEValue)
                / BlastnUngappedLambda);
        }

        cutoff = Math.Min(cutoff, hitCutoff);

        var wordParameters = new BlastnWordParameters(cutoff, (int)(0.8 * cutoff), ungappedXDrop);

        // Low-complexity intervals of the query (plus strand).
        IReadOnlyList<(int Start, int End)> masked = options.Dust
            ? SequenceComplexity.FindLowComplexityIntervals(
                fragment, linker: 1, engine: DustEngine.Dustmasker)
            : [];

        var hits = new List<BlastnHit>();
        if (fragment.Length < BlastnWordSize)
            return hits;

        string reverse = DnaSequence.GetReverseComplementString(fragment);
        var lookup = new BlastnQuery(fragment, reverse, masked);
        string[] strands = [fragment, reverse];
        int StrandOf(BlastnInitialHit h) => h.QueryOffset <= fragment.Length ? 0 : 1;

        for (int s = 0; s < subjects.Count; s++)
        {
            var record = subjects[s];
            var candidates = new[] { new List<BlastnCandidate>(), new List<BlastnCandidate>() };

            // A long record is searched up to the traceback in overlapping chunks (s_GetNextSubjectChunk); the HSP
            // lists of the chunks are merged.
            foreach (var (chunkOffset, chunk) in record.Chunks())
            {
                var words = FindBlastnWords(lookup, chunk, wordParameters);
                for (int strand = 0; strand < 2; strand++)
                {
                    string query = strands[strand];
                    int offset = strand * (fragment.Length + 1);
                    var initial = words.Where(h => StrandOf(h) == strand)
                        .Select(h => (Word: h.QueryOffset - offset, SubjectWord: h.SubjectOffset,
                            Segment: new BlastnExtent(h.Score, h.QueryStart - offset,
                                h.QueryStart - offset + h.Length, h.SubjectStart, h.SubjectStart + h.Length)));
                    var found = gapped
                        ? PurgePreliminaryBlastnHits(
                            PreliminaryBlastnHits(query, chunk.Packed, initial, xDrop, ReachesCutoff))
                        : initial.Select(h => new BlastnCandidate(h.Segment, h.Word, h.SubjectWord)).ToList();
                    candidates[strand] = MergeBlastnChunk(
                        candidates[strand], found.ConvertAll(c => c.Shift(chunkOffset)), chunkOffset, gapped);
                }
            }

            for (int strand = 0; strand < 2; strand++)
            {
                string query = strands[strand];
                if (!gapped)
                {
                    // blast_engine.c reaps by E-value on the preliminary score (packed subject) before the segments are
                    // re-evaluated with the ambiguity codes, and again after.
                    foreach (var (segment, _, _) in candidates[strand].Where(c => IsSignificant(c.Extent.Score)))
                    {
                        if (ReevaluateBlastnSegment(query, record.Sequence, segment, cutoff) is { } kept
                            && IsSignificant(kept.Score))
                        {
                            hits.Add(CountBlastnColumns(s, query, record.Sequence,
                                new BlastnAlignment(kept, [.. new byte[kept.QueryEnd - kept.QueryStart]])));
                        }
                    }

                    continue;
                }

                var alignments = new List<BlastnAlignment>();
                var operations = new List<byte>();
                var tracebackTree = new BlastnContainmentTree();
                // s_Blast_HSPListReapByPrelimEvalue before the traceback.
                foreach (var (extent, queryStart, subjectStart) in candidates[strand]
                    .Where(c => IsSignificant(c.Extent.Score)))
                {
                    // BLAST_ComputeTraceback: a preliminary alignment inside one already traced back is dropped.
                    if (tracebackTree.Contains(extent))
                        continue;

                    var (queryAnchor, subjectAnchor) = BlastnTracebackStart(
                        query, record.Sequence, extent, queryStart, subjectStart);
                    operations.Clear();
                    var traced = ExtendGapped(
                        query, record.Sequence, queryAnchor, subjectAnchor, finalXDrop, operations);
                    var alignment = PruneBlastnAlignment(traced, operations);
                    alignments.Add(alignment);
                    tracebackTree.Add(alignment.Extent);
                }

                foreach (var alignment in PurgeBlastnAlignments(query, record.Sequence, alignments, ReachesCutoff))
                {
                    if (IsSignificant(alignment.Extent.Score))
                        hits.Add(CountBlastnColumns(s, query, record.Sequence, alignment));
                }
            }
        }

        return hits;
    }

    /// <summary>
    /// <c>BLAST_GetGappedScore</c>: preliminary gapped extensions of the initial hits of one query strand over the
    /// packed subject (chunk), best segment first.
    /// </summary>
    private static List<BlastnCandidate> PreliminaryBlastnHits(
        string query, string packedSubject, IEnumerable<(int Word, int SubjectWord, BlastnExtent Segment)> initial,
        int xDrop, Func<int, bool> reachesCutoff)
    {
        var scoring = SequenceAligner.BlastDna;
        var preliminary = new List<BlastnCandidate>();
        var tree = new BlastnContainmentTree();
        foreach (var (word, subjectWord, segment) in initial)
        {
            if (tree.Contains(segment))
                continue;

            // The start is 3 letters into the word; the extension splits at the next 4-letter boundary of the
            // subject, with X-drop no larger than the segment score (and no smaller than a new gap).
            int queryStart = word, subjectStart = subjectWord;
            if (segment.SubjectEnd >= subjectStart + 8)
            {
                queryStart += 3;
                subjectStart += 3;
            }

            int split = 4 - subjectStart % 4;
            if (queryStart + split > query.Length || subjectStart + split > packedSubject.Length)
                split -= 4;

            // s_BlastAlignPackedNucl walks the subject in the outer loop (it decides which of equally scoring ends
            // and which X-drop region are taken), so the sequences swap places; the matrix is symmetric.
            var swapped = ExtendGapped(packedSubject, query, subjectStart + split - 1, queryStart + split - 1,
                Math.Max(Math.Min(xDrop, segment.Score), -scoring.GapOpen - scoring.GapExtend), null);
            var extent = TransposeBlastnExtent(swapped);
            if (reachesCutoff(extent.Score))
            {
                preliminary.Add(new BlastnCandidate(extent, queryStart, subjectStart));
                tree.Add(extent);
            }
        }

        return preliminary;
    }

    /// <summary>An extent computed with query and subject exchanged, in query/subject coordinates again.</summary>
    private static BlastnExtent TransposeBlastnExtent(BlastnExtent e)
    {
        var (score, subjectStart, subjectEnd, queryStart, queryEnd) = e;
        return new BlastnExtent(score, queryStart, queryEnd, subjectStart, subjectEnd);
    }

    /// <summary>
    /// <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c> after the preliminary stage (of alignments sharing a start or
    /// an end only the first in the sort order stays) followed by the sort by score (<c>ScoreCompareHSPs</c>).
    /// </summary>
    private static List<BlastnCandidate> PurgePreliminaryBlastnHits(List<BlastnCandidate> hits)
    {
        var byStart = hits
            .OrderBy(h => h.Extent.QueryStart).ThenBy(h => h.Extent.SubjectStart)
            .ThenByDescending(h => h.Extent.Score)
            .ThenByDescending(h => h.Extent.QueryEnd).ThenByDescending(h => h.Extent.SubjectEnd)
            .DistinctBy(h => (h.Extent.QueryStart, h.Extent.SubjectStart));
        var byEnd = byStart
            .OrderBy(h => h.Extent.QueryEnd).ThenBy(h => h.Extent.SubjectEnd)
            .ThenByDescending(h => h.Extent.Score)
            .ThenByDescending(h => h.Extent.QueryStart).ThenByDescending(h => h.Extent.SubjectStart)
            .DistinctBy(h => (h.Extent.QueryEnd, h.Extent.SubjectEnd));
        return SortBlastnCandidates(byEnd);
    }

    /// <summary>
    /// <c>Blast_HSPReevaluateWithAmbiguitiesUngapped</c>: the best part of an ungapped segment over the sequences with
    /// their ambiguity codes (an ungapped search only), or null below the cut-off.
    /// </summary>
    private static BlastnExtent? ReevaluateBlastnSegment(string query, string subject, BlastnExtent segment, int cutoff)
    {
        int sum = 0, score = 0;
        int current = 0, bestStart = 0, bestEnd = 0;
        int length = Math.Min(segment.QueryEnd - segment.QueryStart,
            Math.Min(query.Length - segment.QueryStart, subject.Length - segment.SubjectStart));
        for (int i = 0; i < length; i++)
        {
            sum += BlastnColumnScore(query[segment.QueryStart + i], subject[segment.SubjectStart + i]);
            if (sum < 0)
            {
                sum = 0;
                current = i + 1;
                if (score < cutoff)
                {
                    bestStart = bestEnd = i + 1;
                    score = 0;
                }
            }
            else if (sum > score)
            {
                score = sum;
                (bestStart, bestEnd) = (current, i + 1);
            }
        }

        return score < cutoff
            ? null
            : new BlastnExtent(score, segment.QueryStart + bestStart, segment.QueryStart + bestEnd,
                segment.SubjectStart + bestStart, segment.SubjectStart + bestEnd);
    }

    /// <summary>
    /// <c>s_HSPIsContained</c> (<c>blast_itree.c</c>): both ends of the ungapped segment lie inside the extent of a
    /// gapped alignment scoring at least as much, and one end is within <c>min_diag_separation</c> (50 for the blastn
    /// task) diagonals of the corresponding end of that alignment.
    /// </summary>
    private static bool IsContainedBlastnSegment(BlastnExtent segment, BlastnExtent gapped)
    {
        static bool Inside(BlastnExtent e, int q, int s) =>
            q >= e.QueryStart && q <= e.QueryEnd && s >= e.SubjectStart && s <= e.SubjectEnd;
        static bool Close(int q1, int s1, int q2, int s2) =>
            Math.Abs(q1 - s1 - (q2 - s2)) < BlastnMinDiagSeparation;

        return segment.Score <= gapped.Score
            && Inside(gapped, segment.QueryStart, segment.SubjectStart)
            && Inside(gapped, segment.QueryEnd, segment.SubjectEnd)
            && (Close(gapped.QueryStart, gapped.SubjectStart, segment.QueryStart, segment.SubjectStart)
                || Close(gapped.QueryEnd, gapped.SubjectEnd, segment.QueryEnd, segment.SubjectEnd));
    }

    /// <summary>A traced-back alignment: score and extent, and its columns (0 = aligned pair, else a gap code).</summary>
    private sealed record BlastnAlignment(BlastnExtent Extent, List<byte> Operations);

    /// <summary>Like BLAST, prunes leading and trailing gaps of a traceback and returns their cost to the score.</summary>
    private static BlastnAlignment PruneBlastnAlignment(BlastnExtent alignment, List<byte> operations)
    {
        var scoring = SequenceAligner.BlastDna;
        var (score, queryStart, queryEnd, subjectStart, subjectEnd) = alignment;
        int first = 0, last = operations.Count;
        while (first < last && operations[first] != 0)
        {
            score -= scoring.GapExtend;
            if (first + 1 == last || operations[first + 1] != operations[first])
                score -= scoring.GapOpen;
            if (operations[first] == BlastnGapInSubject)
                queryStart++;
            else
                subjectStart++;
            first++;
        }

        while (last > first && operations[last - 1] != 0)
        {
            score -= scoring.GapExtend;
            if (last - 1 == first || operations[last - 2] != operations[last - 1])
                score -= scoring.GapOpen;
            if (operations[last - 1] == BlastnGapInSubject)
                queryEnd--;
            else
                subjectEnd--;
            last--;
        }

        return new BlastnAlignment(
            new BlastnExtent(score, queryStart, queryEnd, subjectStart, subjectEnd),
            operations.GetRange(first, last - first));
    }

    /// <summary>
    /// The clean-up BLAST applies to the alignments of one query strand and subject after the traceback
    /// (<c>blast_traceback.c</c>): <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c> cuts off the part of an alignment
    /// that shares its start (then its end) with a better one and re-scores it
    /// (<c>Blast_HSPReevaluateWithAmbiguitiesGapped</c>), a second purge drops what still shares a start or an end,
    /// and then alignments contained in a higher-scoring one are removed.
    /// </summary>
    private static List<BlastnAlignment> PurgeBlastnAlignments(
        string query, string subject, List<BlastnAlignment> alignments, Func<int, bool> isSignificant)
    {
        if (alignments.Count < 2)
            return alignments;

        var remainders = new List<BlastnAlignment>();
        var kept = PurgeBlastnCommonEndpoints(alignments, (other, best, atStart) =>
        {
            if (CutBlastnAlignment(query, subject, other, best, atStart) is { } remainder)
                remainders.Add(remainder);
        });
        foreach (var remainder in remainders)
        {
            if (BestBlastnStretch(query, subject, remainder, isSignificant) is { } rescored)
                kept.Add(rescored);
        }

        var result = new List<BlastnAlignment>();
        var tree = new BlastnContainmentTree();
        foreach (var alignment in SortBlastnByScore(PurgeBlastnCommonEndpoints(kept, null)))
        {
            if (!tree.Contains(alignment.Extent))
            {
                result.Add(alignment);
                tree.Add(alignment.Extent);
            }
        }

        return result;
    }

    /// <summary><c>ScoreCompareHSPs</c>: the order in which BLAST processes and lists alignments.</summary>
    private static IOrderedEnumerable<BlastnAlignment> SortBlastnByScore(List<BlastnAlignment> alignments) =>
        alignments.OrderByDescending(a => a.Extent.Score)
            .ThenBy(a => a.Extent.SubjectStart).ThenByDescending(a => a.Extent.SubjectEnd)
            .ThenBy(a => a.Extent.QueryStart).ThenByDescending(a => a.Extent.QueryEnd);

    /// <summary>
    /// <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c>: first of the alignments sharing a start point only the first
    /// in <c>s_QueryOffsetCompareHSPs</c> order stays (highest score, then longest), then of those sharing an end point
    /// only the first in <c>s_QueryEndCompareHSPs</c> order (highest score, then shortest). With
    /// <paramref name="cut"/>, a removed alignment reaching beyond the one that stays is handed to it
    /// (alignment, the one that stays, whether they share the start) instead of being dropped.
    /// </summary>
    private static List<BlastnAlignment> PurgeBlastnCommonEndpoints(
        List<BlastnAlignment> alignments, Action<BlastnAlignment, BlastnExtent, bool>? cut)
    {
        var kept = alignments;
        foreach (bool atStart in (bool[])[true, false])
        {
            var sorted = atStart
                ? kept.OrderBy(a => a.Extent.QueryStart).ThenBy(a => a.Extent.SubjectStart)
                    .ThenByDescending(a => a.Extent.Score)
                    .ThenByDescending(a => a.Extent.QueryEnd).ThenByDescending(a => a.Extent.SubjectEnd)
                : kept.OrderBy(a => a.Extent.QueryEnd).ThenBy(a => a.Extent.SubjectEnd)
                    .ThenByDescending(a => a.Extent.Score)
                    .ThenByDescending(a => a.Extent.QueryStart).ThenByDescending(a => a.Extent.SubjectStart);

            var survivors = new List<BlastnAlignment>(kept.Count);
            foreach (var alignment in sorted)
            {
                if (survivors.Count == 0 || !ShareBlastnEndpoint(survivors[^1].Extent, alignment.Extent, atStart))
                {
                    survivors.Add(alignment);
                    continue;
                }

                var best = survivors[^1].Extent;
                if (atStart ? alignment.Extent.QueryEnd > best.QueryEnd : alignment.Extent.QueryStart < best.QueryStart)
                    cut?.Invoke(alignment, best, atStart);
            }

            kept = survivors;
        }

        return kept;
    }

    /// <summary>
    /// The containment tests of BLAST's interval tree (<c>blast_itree.c</c>). Adding an alignment that shares a start
    /// (then an end) point with a stored one keeps the better of the two (higher score, then shorter query and
    /// subject range, then the stored one), so a lower-scoring alignment sharing an end point never hides others.
    /// </summary>
    private sealed class BlastnContainmentTree
    {
        // At most one stored extent per start point and per end point.
        private readonly Dictionary<(int, int), BlastnExtent> _byStart = [];
        private readonly Dictionary<(int, int), BlastnExtent> _byEnd = [];

        public bool Contains(BlastnExtent candidate)
        {
            foreach (var (_, stored) in _byStart)
            {
                if (IsContainedBlastnSegment(candidate, stored))
                    return true;
            }

            return false;
        }

        public void Add(BlastnExtent added)
        {
            foreach (bool atStart in (bool[])[true, false])
            {
                var map = atStart ? _byStart : _byEnd;
                if (!map.TryGetValue(BlastnEndpoint(added, atStart), out var stored))
                    continue;

                if (!IsBetter(added, stored))
                    return;

                _byStart.Remove(BlastnEndpoint(stored, atStart: true));
                _byEnd.Remove(BlastnEndpoint(stored, atStart: false));
            }

            _byStart[BlastnEndpoint(added, atStart: true)] = added;
            _byEnd[BlastnEndpoint(added, atStart: false)] = added;
        }

        private static bool IsBetter(BlastnExtent added, BlastnExtent stored)
        {
            if (added.Score != stored.Score)
                return added.Score > stored.Score;

            int queryDifference = added.QueryEnd - added.QueryStart - (stored.QueryEnd - stored.QueryStart);
            if (queryDifference != 0)
                return queryDifference < 0;

            return added.SubjectEnd - added.SubjectStart < stored.SubjectEnd - stored.SubjectStart;
        }
    }

    private static (int Query, int Subject) BlastnEndpoint(BlastnExtent e, bool atStart) =>
        atStart ? (e.QueryStart, e.SubjectStart) : (e.QueryEnd, e.SubjectEnd);

    private static bool ShareBlastnEndpoint(BlastnExtent a, BlastnExtent b, bool atStart) =>
        BlastnEndpoint(a, atStart) == BlastnEndpoint(b, atStart);

    /// <summary>
    /// The part of <paramref name="alignment"/> beyond the end (or before the start) of <paramref name="other"/>
    /// (<c>s_CutOffGapEditScript</c>): the columns after (before) the first one at which both the query and the subject
    /// cut point are reached. An alignment that never reaches both is returned unchanged, as NCBI does; null when
    /// nothing is left.
    /// </summary>
    private static BlastnAlignment? CutBlastnAlignment(
        string query, string subject, BlastnAlignment alignment, BlastnExtent other, bool atStart)
    {
        var operations = alignment.Operations;
        var extent = alignment.Extent;
        int queryCut = atStart ? other.QueryEnd : other.QueryStart;
        int subjectCut = atStart ? other.SubjectEnd : other.SubjectStart;

        // Columns up to the cut point; a gap run is consumed as a whole.
        int column = 0, q = extent.QueryStart, s = extent.SubjectStart;
        while (column < operations.Count && (q < queryCut || s < subjectCut))
        {
            byte operation = operations[column];
            do
            {
                if (operation != BlastnGapInQuery)
                    q++;
                if (operation != BlastnGapInSubject)
                    s++;
                column++;
            }
            while (operation != 0 && column < operations.Count && operations[column] == operation);
        }

        if (q < queryCut || s < subjectCut)
            return alignment;

        var rest = atStart
            ? new BlastnAlignment(new BlastnExtent(extent.Score, q, extent.QueryEnd, s, extent.SubjectEnd),
                operations.GetRange(column, operations.Count - column))
            : new BlastnAlignment(new BlastnExtent(extent.Score, extent.QueryStart, q, extent.SubjectStart, s),
                operations.GetRange(0, column));
        return rest.Operations.Count == 0 ? null : rest;
    }

    /// <summary>
    /// The best-scoring run of columns of an alignment (<c>Blast_HSPReevaluateWithAmbiguitiesGapped</c>: a gap run
    /// counts as one step, so the sum is never restarted inside it), extended over identical letters; null when it
    /// stays below the cut-off. A restart forgets a best run that had not reached the cut-off, as NCBI does: such a
    /// run is not extended afterwards.
    /// </summary>
    private static BlastnAlignment? BestBlastnStretch(
        string query, string subject, BlastnAlignment alignment, Func<int, bool> isSignificant)
    {
        var operations = alignment.Operations;
        int queryStart = alignment.Extent.QueryStart, subjectStart = alignment.Extent.SubjectStart;
        var scoring = SequenceAligner.BlastDna;
        int sum = 0, best = 0, bestFrom = 0, bestTo = 0, from = 0, q = queryStart, s = subjectStart;
        (int Query, int Subject) start = (q, s), bestStart = start, bestEnd = start;
        int column = 0;
        while (column < operations.Count)
        {
            byte operation = operations[column];
            if (operation == 0)
            {
                sum += BlastnColumnScore(query[q++], subject[s++]);
                column++;
            }
            else
            {
                int length = 1;
                while (column + length < operations.Count && operations[column + length] == operation)
                    length++;
                sum += scoring.GapOpen + length * scoring.GapExtend;
                if (operation == BlastnGapInSubject)
                    q += length;
                else
                    s += length;
                column += length;
            }

            if (sum < 0)
            {
                sum = 0;
                from = column;
                start = (q, s);
                if (best > 0 && !isSignificant(best))
                    best = 0;
            }
            else if (sum > best)
            {
                best = sum;
                (bestFrom, bestTo) = (from, column);
                (bestStart, bestEnd) = (start, (q, s));
            }
        }

        if (best == 0)
            return null;

        // The stretch is then extended over identical ACGT letters on both sides.
        var stretch = operations.GetRange(bestFrom, bestTo - bestFrom);
        while (bestStart.Query > 0 && bestStart.Subject > 0
            && IsBlastnExactMatch(query[bestStart.Query - 1], subject[bestStart.Subject - 1]))
        {
            bestStart = (bestStart.Query - 1, bestStart.Subject - 1);
            stretch.Insert(0, 0);
            best += scoring.Match;
        }

        while (bestEnd.Query < query.Length && bestEnd.Subject < subject.Length
            && IsBlastnExactMatch(query[bestEnd.Query], subject[bestEnd.Subject]))
        {
            bestEnd = (bestEnd.Query + 1, bestEnd.Subject + 1);
            stretch.Add(0);
            best += scoring.Match;
        }

        return isSignificant(best)
            ? new BlastnAlignment(
                new BlastnExtent(best, bestStart.Query, bestEnd.Query, bestStart.Subject, bestEnd.Subject), stretch)
            : null;
    }

    private static bool IsBlastnExactMatch(char query, char subject) => query == subject && "ACGT".Contains(query);

    /// <summary>Identities, columns and gap columns of an alignment. Identical ambiguity codes count as identities.</summary>
    private static BlastnHit CountBlastnColumns(int subjectIndex, string query, string subject, BlastnAlignment alignment)
    {
        var (score, queryStart, queryEnd, subjectStart, subjectEnd) = alignment.Extent;
        int identities = 0, gapColumns = 0, q = queryStart, t = subjectStart;
        foreach (byte operation in alignment.Operations)
        {
            switch (operation)
            {
                case BlastnGapInSubject:
                    q++;
                    gapColumns++;
                    break;
                case BlastnGapInQuery:
                    t++;
                    gapColumns++;
                    break;
                default:
                    if (query[q++] == subject[t++])
                        identities++;
                    break;
            }
        }

        return new BlastnHit(subjectIndex, score, identities, alignment.Operations.Count, gapColumns,
            queryEnd - queryStart, subjectEnd - subjectStart);
    }

    /// <summary>
    /// Start point of the traceback, a port of NCBI <c>BlastGetStartForGappedAlignmentNucl</c>: the preliminary start
    /// is kept when it lies in a run of more than 10 identities; otherwise the start is taken from the runs on its
    /// diagonal within the preliminary alignment (the first run of more than 15, else the longest).
    /// </summary>
    private static (int Query, int Subject) BlastnTracebackStart(
        string query, string subject, BlastnExtent extent, int queryStart, int subjectStart)
    {
        int score = -1;
        for (int q = queryStart, s = subjectStart;
             q < extent.QueryEnd && s < subject.Length && query[q] == subject[s]; q++, s++)
        {
            if (++score > BlastnMaxStartIdentityRun)
                return (queryStart, subjectStart);
        }

        for (int q = queryStart, s = subjectStart; q >= 0 && s >= 0 && query[q] == subject[s]; q--, s--)
        {
            if (++score > BlastnMaxStartIdentityRun)
                return (queryStart, subjectStart);
        }

        const int movedRun = BlastnMaxStartIdentityRun * 3 / 2; // a moved start demands a longer run
        int offset = Math.Min(subjectStart - extent.SubjectStart, queryStart - extent.QueryStart);
        int from = queryStart - offset, diagonal = queryStart - subjectStart;
        int to = from + Math.Min(extent.SubjectEnd - (subjectStart - offset), extent.QueryEnd - from);
        int best = 0, bestStart = from, run = 0, index = from;
        bool previous = false;
        for (; index < to; index++)
        {
            bool match = query[index] == subject[index - diagonal];
            if (match != previous)
            {
                previous = match;
                if (match)
                {
                    run = 1;
                }
                else if (run > best)
                {
                    best = run;
                    bestStart = index - run / 2;
                }
            }
            else if (match && ++run > movedRun)
            {
                return (index - movedRun / 2, index - movedRun / 2 - diagonal);
            }
        }

        if (previous && run > best)
        {
            best = run;
            bestStart = index - run / 2;
        }

        return best > 0 ? (bestStart, bestStart - diagonal) : (queryStart, subjectStart);
    }

    /// <summary>
    /// Gapped X-drop extension in both directions from an anchor pair (the left part includes the anchor, as BLAST's
    /// does). With <paramref name="operations"/> the alignment columns are returned left to right
    /// (0 = aligned pair, otherwise a gap code).
    /// </summary>
    private static BlastnExtent ExtendGapped(
        string query, string subject, int queryAnchor, int subjectAnchor, int xDrop, List<byte>? operations)
    {
        var (leftScore, leftQuery, leftSubject) = AlignXDrop(
            query, subject, queryAnchor + 1, subjectAnchor + 1, true, xDrop, operations);
        int rightFrom = operations?.Count ?? 0;
        var (rightScore, rightQuery, rightSubject) = AlignXDrop(
            query, subject, queryAnchor + 1, subjectAnchor + 1, false, xDrop, operations);
        operations?.Reverse(rightFrom, operations.Count - rightFrom);

        return new BlastnExtent(
            leftScore + rightScore,
            queryAnchor + 1 - leftQuery, queryAnchor + 1 + rightQuery,
            subjectAnchor + 1 - leftSubject, subjectAnchor + 1 + rightSubject);
    }

    /// <summary>
    /// One direction of the gapped X-drop dynamic programming, a port of NCBI <c>ALIGN_EX</c> /
    /// <c>Blast_SemiGappedAlign</c> (<c>blast_gapalign.c</c>; Zhang Z et al. (2000) J Comput Biol 7:203-214):
    /// cells more than <paramref name="xDrop"/> below the best score die; ties prefer an aligned pair over a gap, a
    /// gap in the subject over a gap in the query, and gap extension over opening. <paramref name="reverse"/> aligns
    /// the letters before the split leftwards, otherwise the letters from the split rightwards. The traceback is
    /// appended to <paramref name="operations"/> from the far end back to the split.
    /// </summary>
    private static (int Score, int QueryLength, int SubjectLength) AlignXDrop(
        string query, string subject, int querySplit, int subjectSplit, bool reverse, int xDrop,
        List<byte>? operations)
    {
        var scoring = SequenceAligner.BlastDna;
        int extend = -scoring.GapExtend;
        int openExtend = extend - scoring.GapOpen;
        int m = reverse ? querySplit : query.Length - querySplit;
        int n = reverse ? subjectSplit : subject.Length - subjectSplit;
        const int Dead = int.MinValue / 4;
        if (m <= 0 || n <= 0)
            return (0, 0, 0);

        int[] scores = BlastnScoreTable.Scores;
        int step = reverse ? -1 : 1;
        int subjectFirst = reverse ? subjectSplit - 1 : subjectSplit;

        // bests[j], gaps[j]: best score at column j of the previous row, and of a path ending there in a subject gap.
        var bests = new int[64];
        var gaps = new int[64];
        gaps[0] = -openExtend;
        int size = 1;
        for (int j = 1; j <= n; j++)
        {
            int score = -openExtend - (j - 1) * extend;
            if (score < -xDrop)
                break;
            EnsureBlastnCapacity(ref bests, size + 1);
            EnsureBlastnCapacity(ref gaps, size + 1);
            bests[size] = score;
            gaps[size] = score - openExtend;
            size++;
        }

        var traceback = operations is null ? null : new BlastnTraceback(size);
        int firstColumn = 0;
        int best = 0, bestI = 0, bestJ = 0;
        for (int i = 1; i <= m; i++)
        {
            int row = query[reverse ? querySplit - i : querySplit + i - 1] * BlastnScoreTable.Width;
            Span<byte> script = traceback is null ? default : traceback.StartRow(firstColumn, size - firstColumn);
            int rowStart = firstColumn;
            int current = Dead, rowGap = Dead, lastColumn = firstColumn;
            for (int j = firstColumn; j < size; j++)
            {
                int previousBest = bests[j], columnGap = gaps[j];
                int next = Dead;
                if (j < n)
                    next = previousBest + scores[row + subject[subjectFirst + step * j]];

                int operation = 0;
                if (current < columnGap)
                {
                    operation = BlastnGapInSubject;
                    current = columnGap;
                }

                if (current < rowGap)
                {
                    operation = BlastnGapInQuery;
                    current = rowGap;
                }

                if (best - current > xDrop)
                {
                    if (j == firstColumn)
                    {
                        firstColumn++;
                    }
                    else
                    {
                        bests[j] = Dead;
                        gaps[j] = columnGap;
                    }
                }
                else
                {
                    lastColumn = j;
                    if (current > best)
                    {
                        best = current;
                        bestI = i;
                        bestJ = j;
                    }

                    int opened = current - openExtend;
                    rowGap -= extend;
                    columnGap -= extend;
                    if (columnGap < opened)
                        columnGap = opened;
                    else
                        operation |= BlastnExtendGapInSubject;

                    if (rowGap < opened)
                        rowGap = opened;
                    else
                        operation |= BlastnExtendGapInQuery;

                    bests[j] = current;
                    gaps[j] = columnGap;
                }

                current = next;
                if (!script.IsEmpty)
                    script[j - rowStart] = (byte)operation;
            }

            if (firstColumn == size)
                break;

            if (lastColumn < size - 1)
            {
                size = lastColumn + 1;
            }
            else
            {
                while (rowGap >= best - xDrop && size <= n)
                {
                    EnsureBlastnCapacity(ref bests, size + 1);
                    EnsureBlastnCapacity(ref gaps, size + 1);
                    bests[size] = rowGap;
                    gaps[size] = rowGap - openExtend;
                    rowGap -= extend;
                    traceback?.Append(BlastnGapInQuery);
                    size++;
                }
            }

            if (size <= n)
            {
                EnsureBlastnCapacity(ref bests, size + 1);
                EnsureBlastnCapacity(ref gaps, size + 1);
                bests[size] = Dead;
                gaps[size] = Dead;
                size++;
            }
        }

        if (operations is not null)
            TraceBlastnPath(traceback!, bestI, bestJ, operations);

        return (best, bestI, bestJ);
    }

    private static void EnsureBlastnCapacity<T>(ref T[] array, int length)
    {
        if (length > array.Length)
            Array.Resize(ref array, Math.Max(length, checked(2 * array.Length)));
    }

    /// <summary>The traceback letters of the rows of one extension, each row a run of consecutive columns.</summary>
    private sealed class BlastnTraceback
    {
        private byte[] _script = new byte[1024];
        private (int Column, int Offset)[] _rows = new (int, int)[64];
        private int _length;
        private int _count;

        /// <summary>Starts with row 0, the leading gap in the query of <paramref name="firstRowLength"/> − 1 letters.</summary>
        public BlastnTraceback(int firstRowLength)
        {
            StartRow(0, firstRowLength)[1..].Fill(BlastnGapInQuery);
        }

        public Span<byte> StartRow(int column, int length)
        {
            EnsureBlastnCapacity(ref _rows, _count + 1);
            _rows[_count++] = (column, _length);
            EnsureBlastnCapacity(ref _script, _length + length);
            var span = _script.AsSpan(_length, length);
            _length += length;
            return span;
        }

        public void Append(byte operation)
        {
            EnsureBlastnCapacity(ref _script, _length + 1);
            _script[_length++] = operation;
        }

        public byte this[int row, int column] => _script[_rows[row].Offset + column - _rows[row].Column];
    }

    private static void TraceBlastnPath(BlastnTraceback traceback, int i, int j, List<byte> operations)
    {
        int state = 0;
        while (i > 0 || j > 0)
        {
            byte next = traceback[i, j];
            state = state switch
            {
                BlastnGapInQuery when (next & BlastnExtendGapInQuery) != 0 => BlastnGapInQuery,
                BlastnGapInSubject when (next & BlastnExtendGapInSubject) != 0 => BlastnGapInSubject,
                _ => next & BlastnOpMask,
            };

            if (state != BlastnGapInSubject)
                j--;
            if (state != BlastnGapInQuery)
                i--;
            operations.Add((byte)state);
        }
    }
}
