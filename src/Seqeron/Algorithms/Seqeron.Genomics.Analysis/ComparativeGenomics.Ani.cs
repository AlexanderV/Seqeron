using System.Numerics;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Average Nucleotide Identity, ANIb (Goris J, Konstantinidis KT, Klappenbach JA, Coenye T, Vandamme P,
/// Tiedje JM (2007) Int J Syst Evol Microbiol 57:81-91, doi:10.1099/ijs.0.64483-0), as implemented by the
/// reference tool pyani (<c>anib.py</c>): the query is cut into consecutive 1020 nt fragments, every fragment is
/// searched against the reference with <c>blastn -task blastn -xdrop_gap_final 150 -dust no -evalue 1e-15
/// -max_target_seqs 1</c>, and the identities of the matches passing the 30 % / 70 % cut-offs are averaged.
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary>Goris et al. 2007: the query genome is "cut into consecutive 1020 nt fragments".</summary>
    private const int DefaultAniFragmentLength = 1020;

    /// <summary>Goris et al. 2007: more than 30 % identity, recalculated along the entire fragment.</summary>
    private const double DefaultAniMinIdentity = 0.30;

    /// <summary>Goris et al. 2007: an alignable region of at least 70 % of the fragment length.</summary>
    private const double DefaultAniMinAlignableFraction = 0.70;

    /// <summary>pyani ANIb: <c>blastn -evalue 1e-15</c>.</summary>
    private const double AniMaxEValue = 1e-15;

    // blastn-task search options in bits (BLAST+ blast_options.h): ungapped X-drop trigger and gapped X-drop.
    private const double BlastnUngappedXDropBits = 20.0;
    private const double BlastnGapTriggerBits = 27.0;
    private const double BlastnGappedXDropBits = 30.0;
    private const double BlastnFinalXDropBits = 150.0;

    // Ungapped Karlin-Altschul λ, K, H of reward 2 / penalty −3 at uniform base composition, as BLAST+ 2.12 prints
    // them for this scoring system (used by the gap trigger and by the ungapped (−ungapped) search).
    private const double AniUngappedLambda = 0.634;
    private const double AniUngappedK = 0.408;
    private const double AniUngappedH = 0.912;

    /// <summary><c>BlastGetStartForGappedAlignmentNucl</c>: an identity run longer than this is a good start.</summary>
    private const int BlastnMaxStartIdentityRun = 10;

    /// <summary>
    /// Calculates the one-way Average Nucleotide Identity ANIb(query → reference) of Goris et al. (2007) as pyani
    /// computes it.
    /// </summary>
    /// <remarks>
    /// <para><b>Fragments.</b> The query is cut into consecutive non-overlapping fragments of
    /// <paramref name="fragmentLength"/> nt; a shorter trailing remainder is kept as its own fragment
    /// (pyani <c>fragment_fasta_files</c>).</para>
    /// <para><b>Search</b> (BLASTN, <c>-task blastn</c>): both strands, exact 11-mer seeds, ungapped extension
    /// (gap trigger 27 bits), preliminary gapped X-drop extension (30 bits) and BLAST's X-drop traceback
    /// (150 bits; NCBI <c>blast_gapalign.c</c> <c>ALIGN_EX</c> tie rules) under
    /// <see cref="SequenceAligner.BlastDna"/> (+2/−3, gap 5 + 2·k). A hit needs E ≤ 10⁻¹⁵
    /// (<see cref="BlastStatistics"/>, database = the whole reference). IUPAC ambiguity codes score as in BLASTN
    /// (N against anything −2) and do not seed. The engine is a port of the BLAST procedure, not NCBI's code: seed
    /// bookkeeping differs, so on diverged or repetitive input an alignment may still differ by a few columns.</para>
    /// <para><b>Filter and mean.</b> A fragment counts when identities / fragment length &gt;
    /// <paramref name="minIdentity"/> and (alignment columns − gap columns) / fragment length ≥
    /// <paramref name="minAlignableFraction"/>. ANI is the mean, over those fragments, of the BLAST identity of the
    /// match (identities / alignment columns; pyani <c>blast_pid</c>).</para>
    /// <para>Because of the 11-mer seeds and the E-value cut-off, sequences of a few dozen nucleotides or less
    /// cannot produce a hit (result 0).</para>
    /// </remarks>
    /// <param name="querySequence">Query genome (the one that is fragmented).</param>
    /// <param name="referenceSequence">Reference genome searched (both strands).</param>
    /// <param name="fragmentLength">Fragment length in nucleotides (default 1020).</param>
    /// <param name="minIdentity">Identity cut-off over the fragment length (default 0.30).</param>
    /// <param name="minAlignableFraction">Alignable-region cut-off over the fragment length (default 0.70).</param>
    /// <param name="gapped">
    /// <see langword="true"/> (default): gapped BLASTN, the ANIb definition. <see langword="false"/>: ungapped
    /// search (<c>blastn -ungapped</c>), a variant that ends every match at the first insertion or deletion.
    /// </param>
    /// <returns>ANI as a fraction in [0, 1]; 0 when an input is null/empty or no fragment has a qualifying hit.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateANI(
        string querySequence,
        string referenceSequence,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        if (string.IsNullOrEmpty(querySequence) || string.IsNullOrEmpty(referenceSequence))
            return 0;

        return CalculateAniForContigs(
            [querySequence], [referenceSequence], fragmentLength, minIdentity, minAlignableFraction, gapped);
    }

    /// <summary>
    /// <see cref="CalculateANI"/> for multi-sequence (draft) genomes: every query record is fragmented on its own,
    /// all reference records form the BLAST database, and each fragment uses its best-scoring reference record
    /// (<c>-max_target_seqs 1</c>), as pyani does with multi-FASTA input.
    /// </summary>
    /// <param name="querySequences">Query contigs / replicons; null or empty entries are ignored.</param>
    /// <param name="referenceSequences">Reference contigs / replicons; null or empty entries are ignored.</param>
    /// <param name="fragmentLength">See <see cref="CalculateANI"/>.</param>
    /// <param name="minIdentity">See <see cref="CalculateANI"/>.</param>
    /// <param name="minAlignableFraction">See <see cref="CalculateANI"/>.</param>
    /// <param name="gapped">See <see cref="CalculateANI"/>.</param>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateAniForContigs(
        IReadOnlyList<string> querySequences,
        IReadOnlyList<string> referenceSequences,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        ArgumentNullException.ThrowIfNull(querySequences);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        if (fragmentLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(fragmentLength), "Fragment length must be positive.");

        var subjects = referenceSequences
            .Where(r => !string.IsNullOrEmpty(r))
            .Select(r => new AniSubject(NormalizeAniSequence(r)))
            .ToList();
        if (subjects.Count == 0)
            return 0;

        long databaseLength = subjects.Sum(s => (long)s.Sequence.Length);
        double sum = 0;
        int count = 0;
        foreach (string record in querySequences)
        {
            if (string.IsNullOrEmpty(record))
                continue;

            string query = NormalizeAniSequence(record);
            for (int start = 0; start < query.Length; start += fragmentLength)
            {
                string fragment = query.Substring(start, Math.Min(fragmentLength, query.Length - start));
                double? identity = BestAniMatch(
                    fragment, subjects, databaseLength, gapped, minIdentity, minAlignableFraction);
                if (identity is { } value)
                {
                    sum += value;
                    count++;
                }
            }
        }

        return count > 0 ? sum / count : 0;
    }

    /// <summary>
    /// Calculates the reciprocal (two-way) ANI: the mean of ANIb(A → B) and ANIb(B → A). Goris et al. (2007)
    /// also ran the "reverse searching ... to provide reciprocal values".
    /// </summary>
    /// <param name="genomeA">First genome.</param>
    /// <param name="genomeB">Second genome.</param>
    /// <param name="fragmentLength">See <see cref="CalculateANI"/>.</param>
    /// <param name="minIdentity">See <see cref="CalculateANI"/>.</param>
    /// <param name="minAlignableFraction">See <see cref="CalculateANI"/>.</param>
    /// <param name="gapped">See <see cref="CalculateANI"/>.</param>
    /// <returns>The mean of the two directional values, or 0 when an input is null/empty.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateReciprocalAni(
        string genomeA,
        string genomeB,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        if (string.IsNullOrEmpty(genomeA) || string.IsNullOrEmpty(genomeB))
            return 0;

        double forward = CalculateANI(genomeA, genomeB, fragmentLength, minIdentity, minAlignableFraction, gapped);
        double reverse = CalculateANI(genomeB, genomeA, fragmentLength, minIdentity, minAlignableFraction, gapped);
        return (forward + reverse) / 2.0;
    }

    private const int AniGapInSubject = 1; // alignment column consuming a query base only
    private const int AniGapInQuery = 2;   // alignment column consuming a subject base only
    private const byte AniOpMask = 0x07;
    private const byte AniExtendGapInQuery = 0x10;
    private const byte AniExtendGapInSubject = 0x40;

    private const string AniNucleotideCodes = "ACGTRYMKWSBDHVN";

    /// <summary>A reference record with the exact-word index used for seeding.</summary>
    private sealed class AniSubject(string sequence)
    {
        public string Sequence { get; } = sequence;

        public global::SuffixTree.SuffixTree Index { get; } = global::SuffixTree.SuffixTree.Build(sequence);
    }

    /// <summary>One alignment of a fragment (either strand) against one reference record.</summary>
    private readonly record struct AniHit(int Subject, int Score, int Identities, int Columns, int GapColumns);

    /// <summary>Alignment or segment: score and extent (ends exclusive) in oriented-query and subject coordinates.</summary>
    private readonly record struct AniExtent(int Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd);

    /// <summary>Upper-cases, maps U to T and every symbol that is not an IUPAC nucleotide code to N.</summary>
    private static string NormalizeAniSequence(string sequence) =>
        string.Create(sequence.Length, sequence, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = char.ToUpperInvariant(source[i]);
                if (c == 'U')
                    c = 'T';
                span[i] = AniNucleotideCodes.Contains(c) ? c : 'N';
            }
        });

    /// <summary>NCBI4NA bit mask (A 1, C 2, G 4, T 8) of an IUPAC nucleotide code.</summary>
    private static int AniBaseMask(char c) => c switch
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
    private static int AniColumnScore(char query, char subject)
    {
        var scoring = SequenceAligner.BlastDna;
        int q = AniBaseMask(query), s = AniBaseMask(subject);
        if ((q & s) == 0)
            return scoring.Mismatch;

        int degeneracy = Math.Max(BitOperations.PopCount((uint)q), BitOperations.PopCount((uint)s));
        return (int)Math.Round(
            ((degeneracy - 1) * scoring.Mismatch + scoring.Match) / (double)degeneracy, MidpointRounding.AwayFromZero);
    }

    /// <summary>
    /// BLAST identity (identities / columns) of the fragment's best match passing both cut-offs, or null. Only the
    /// reference record holding the highest-scoring alignment is considered (<c>-max_target_seqs 1</c>); within it
    /// the highest-scoring alignment that passes is used (pyani takes the first passing row per query).
    /// </summary>
    private static double? BestAniMatch(
        string fragment, List<AniSubject> subjects, long databaseLength, bool gapped,
        double minIdentity, double minAlignableFraction)
    {
        var hits = SearchAniFragment(fragment, subjects, databaseLength, gapped);
        if (hits.Count == 0)
            return null;

        int bestSubject = hits.MaxBy(h => h.Score).Subject;
        double length = fragment.Length;
        foreach (var hit in hits.Where(h => h.Subject == bestSubject).OrderByDescending(h => h.Score))
        {
            if (hit.Identities / length > minIdentity
                && (hit.Columns - hit.GapColumns) / length >= minAlignableFraction)
                return hit.Identities / (double)hit.Columns;
        }

        return null;
    }

    /// <summary>BLASTN-style search of one fragment, both strands, keeping alignments with E ≤ 10⁻¹⁵.</summary>
    private static List<AniHit> SearchAniFragment(
        string fragment, List<AniSubject> subjects, long databaseLength, bool gapped)
    {
        var scoring = SequenceAligner.BlastDna;
        var gappedStatistics = BlastStatistics.GetBlastnGappedParameters(scoring);
        var ungappedStatistics = new BlastStatistics.Parameters(
            scoring.Match, scoring.Mismatch, 0, 0, AniUngappedLambda, AniUngappedK, AniUngappedH,
            AniUngappedLambda / AniUngappedH, 0, false);
        var statistics = gapped ? gappedStatistics : ungappedStatistics;

        // BLAST_Cutoffs: raw scores equivalent to the bit values of the gap trigger and the gapped X-drops.
        int gapTrigger = (int)((BlastnGapTriggerBits * Math.Log(2) + Math.Log(AniUngappedK)) / AniUngappedLambda);
        int xDrop = (int)(BlastnGappedXDropBits * Math.Log(2) / gappedStatistics.Lambda);
        int finalXDrop = (int)(BlastnFinalXDropBits * Math.Log(2) / gappedStatistics.Lambda);
        int ungappedXDrop = (int)Math.Ceiling(BlastnUngappedXDropBits * Math.Log(2) / AniUngappedLambda);

        bool IsSignificant(int score) => BlastStatistics.EValue(
            score, statistics, fragment.Length, databaseLength, subjects.Count) <= AniMaxEValue;

        var hits = new List<AniHit>();
        string reverse = DnaSequence.GetReverseComplementString(fragment);
        foreach (string query in (string[])[fragment, reverse])
        {
            for (int s = 0; s < subjects.Count; s++)
            {
                string subject = subjects[s].Sequence;
                var segments = CollectAniSegments(query, subjects[s], ungappedXDrop);
                if (!gapped)
                {
                    foreach (var segment in segments)
                    {
                        if (!IsSignificant(segment.Score))
                            continue;

                        int identities = 0;
                        for (int i = segment.QueryStart; i < segment.QueryEnd; i++)
                        {
                            if (query[i] == subject[segment.SubjectStart + i - segment.QueryStart])
                                identities++;
                        }

                        hits.Add(new AniHit(s, segment.Score, identities, segment.QueryEnd - segment.QueryStart, 0));
                    }

                    continue;
                }

                var extents = new List<(AniExtent Extent, int QueryAnchor, int SubjectAnchor)>();
                foreach (var segment in segments.Where(x => x.Score >= gapTrigger).OrderByDescending(x => x.Score))
                {
                    int queryMiddle = (segment.QueryStart + segment.QueryEnd) / 2;
                    int subjectMiddle = segment.SubjectStart + queryMiddle - segment.QueryStart;
                    if (extents.Any(e => queryMiddle >= e.Extent.QueryStart && queryMiddle < e.Extent.QueryEnd
                            && subjectMiddle >= e.Extent.SubjectStart && subjectMiddle < e.Extent.SubjectEnd))
                        continue;

                    var extent = ExtendGapped(query, subject, queryMiddle, subjectMiddle, xDrop, null);
                    if (IsSignificant(extent.Score))
                        extents.Add((extent, queryMiddle, subjectMiddle));
                }

                var seen = new HashSet<AniExtent>();
                var operations = new List<byte>();
                foreach (var (extent, queryMiddle, subjectMiddle) in extents.OrderByDescending(e => e.Extent.Score))
                {
                    var (queryAnchor, subjectAnchor) = BlastnTracebackStart(
                        query, subject, extent, queryMiddle, subjectMiddle);
                    operations.Clear();
                    var alignment = ExtendGapped(query, subject, queryAnchor, subjectAnchor, finalXDrop, operations);
                    var (hit, trimmed) = ScoreAniAlignment(s, query, subject, alignment, operations);
                    if (IsSignificant(hit.Score) && seen.Add(trimmed))
                        hits.Add(hit);
                }
            }
        }

        return hits;
    }

    /// <summary>
    /// Seeds every ACGT 11-mer of the (oriented) fragment in the record and extends each seeded diagonal once
    /// without gaps (<see cref="BestSegment"/> with the BLASTN X-drop of 20 bits), keeping its best segment.
    /// </summary>
    private static List<AniExtent> CollectAniSegments(string query, AniSubject subject, int xDrop)
    {
        var segments = new List<AniExtent>();
        var diagonals = new HashSet<int>();
        for (int i = 0; i + BlastnWordSize <= query.Length; i++)
        {
            string word = query.Substring(i, BlastnWordSize);
            if (word.AsSpan().ContainsAnyExcept("ACGT"))
                continue;

            foreach (int j in subject.Index.FindAllOccurrences(word))
            {
                int diagonal = i - j;
                if (!diagonals.Add(diagonal))
                    continue;

                var (score, start, end) = BestSegment(query, subject.Sequence, diagonal, xDrop, AniColumnScore);
                segments.Add(new AniExtent(score, start, end, start - diagonal, end - diagonal));
            }
        }

        return segments;
    }

    /// <summary>
    /// Identities, columns and gap columns of a traceback; like BLAST, leading and trailing gaps are pruned and
    /// their cost returned to the score. Identical ambiguity codes count as identities.
    /// </summary>
    private static (AniHit Hit, AniExtent Extent) ScoreAniAlignment(
        int subjectIndex, string query, string subject, AniExtent alignment, List<byte> operations)
    {
        var scoring = SequenceAligner.BlastDna;
        var (score, queryStart, queryEnd, subjectStart, subjectEnd) = alignment;
        int first = 0, last = operations.Count;
        while (first < last && operations[first] != 0)
        {
            score -= scoring.GapExtend;
            if (first + 1 == last || operations[first + 1] != operations[first])
                score -= scoring.GapOpen;
            if (operations[first] == AniGapInSubject)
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
            if (operations[last - 1] == AniGapInSubject)
                queryEnd--;
            else
                subjectEnd--;
            last--;
        }

        int identities = 0, gapColumns = 0, q = queryStart, t = subjectStart;
        for (int i = first; i < last; i++)
        {
            switch (operations[i])
            {
                case AniGapInSubject:
                    q++;
                    gapColumns++;
                    break;
                case AniGapInQuery:
                    t++;
                    gapColumns++;
                    break;
                default:
                    if (query[q++] == subject[t++])
                        identities++;
                    break;
            }
        }

        return (new AniHit(subjectIndex, score, identities, last - first, gapColumns),
            new AniExtent(score, queryStart, queryEnd, subjectStart, subjectEnd));
    }

    /// <summary>
    /// Start point of the traceback, after NCBI <c>BlastGetStartForGappedAlignmentNucl</c>: the middle of the first
    /// run of more than 10 identities, else of the longest run, on the diagonal of the preliminary anchor within the
    /// preliminary alignment.
    /// </summary>
    private static (int Query, int Subject) BlastnTracebackStart(
        string query, string subject, AniExtent extent, int queryAnchor, int subjectAnchor)
    {
        int diagonal = queryAnchor - subjectAnchor;
        int from = Math.Max(extent.QueryStart, extent.SubjectStart + diagonal);
        int to = Math.Min(extent.QueryEnd, extent.SubjectEnd + diagonal);
        int bestRun = 0, bestMiddle = -1, run = 0;
        for (int i = from; i < to; i++)
        {
            run = query[i] == subject[i - diagonal] ? run + 1 : 0;
            if (run > bestRun)
            {
                bestRun = run;
                bestMiddle = i - run / 2;
                if (run > BlastnMaxStartIdentityRun)
                    break;
            }
        }

        return bestMiddle < 0 ? (queryAnchor, subjectAnchor) : (bestMiddle, bestMiddle - diagonal);
    }

    /// <summary>
    /// Gapped X-drop extension in both directions from an anchor pair (the left part includes the anchor, as BLAST's
    /// does). With <paramref name="operations"/> the alignment columns are returned left to right
    /// (0 = aligned pair, otherwise a gap code).
    /// </summary>
    private static AniExtent ExtendGapped(
        string query, string subject, int queryAnchor, int subjectAnchor, int xDrop, List<byte>? operations)
    {
        var (leftScore, leftQuery, leftSubject) = AlignXDrop(
            query, subject, queryAnchor + 1, subjectAnchor + 1, true, xDrop, operations);
        int rightFrom = operations?.Count ?? 0;
        var (rightScore, rightQuery, rightSubject) = AlignXDrop(
            query, subject, queryAnchor + 1, subjectAnchor + 1, false, xDrop, operations);
        operations?.Reverse(rightFrom, operations.Count - rightFrom);

        return new AniExtent(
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

        // cells[j]: best score at column j of the previous row, and of a path ending there in a subject gap.
        var cells = new List<(int Best, int Gap)> { (0, -openExtend) };
        var firstRow = new List<byte> { 0 };
        for (int j = 1; j <= n; j++)
        {
            int score = -openExtend - (j - 1) * extend;
            if (score < -xDrop)
                break;
            cells.Add((score, score - openExtend));
            firstRow.Add(AniGapInQuery);
        }

        var rows = operations is null ? null : new List<(int Start, List<byte> Script)> { (0, firstRow) };
        int size = cells.Count, firstColumn = 0;
        int best = 0, bestI = 0, bestJ = 0;
        for (int i = 1; i <= m; i++)
        {
            char c = query[reverse ? querySplit - i : querySplit + i - 1];
            var script = rows is null ? null : new List<byte>(size - firstColumn + 4);
            int rowStart = firstColumn;
            int current = Dead, rowGap = Dead, lastColumn = firstColumn;
            for (int j = firstColumn; j < size; j++)
            {
                var (previousBest, columnGap) = cells[j];
                int next = Dead;
                if (j < n)
                    next = previousBest + AniColumnScore(c, subject[reverse ? subjectSplit - j - 1 : subjectSplit + j]);

                int operation = 0;
                if (current < columnGap)
                {
                    operation = AniGapInSubject;
                    current = columnGap;
                }

                if (current < rowGap)
                {
                    operation = AniGapInQuery;
                    current = rowGap;
                }

                if (best - current > xDrop)
                {
                    if (j == firstColumn)
                        firstColumn++;
                    else
                        cells[j] = (Dead, columnGap);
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
                        operation |= AniExtendGapInSubject;

                    if (rowGap < opened)
                        rowGap = opened;
                    else
                        operation |= AniExtendGapInQuery;

                    cells[j] = (current, columnGap);
                }

                current = next;
                script?.Add((byte)operation);
            }

            if (script is not null)
                rows!.Add((rowStart, script));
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
                    SetCell(cells, size, (rowGap, rowGap - openExtend));
                    rowGap -= extend;
                    script?.Add(AniGapInQuery);
                    size++;
                }
            }

            if (size <= n)
            {
                SetCell(cells, size, (Dead, Dead));
                size++;
            }
        }

        if (operations is not null)
            TraceAniPath(rows!, bestI, bestJ, operations);

        return (best, bestI, bestJ);
    }

    private static void SetCell(List<(int Best, int Gap)> cells, int index, (int Best, int Gap) value)
    {
        if (index < cells.Count)
            cells[index] = value;
        else
            cells.Add(value);
    }

    private static void TraceAniPath(List<(int Start, List<byte> Script)> rows, int i, int j, List<byte> operations)
    {
        int state = 0;
        while (i > 0 || j > 0)
        {
            byte next = rows[i].Script[j - rows[i].Start];
            state = state switch
            {
                AniGapInQuery when (next & AniExtendGapInQuery) != 0 => AniGapInQuery,
                AniGapInSubject when (next & AniExtendGapInSubject) != 0 => AniGapInSubject,
                _ => next & AniOpMask,
            };

            if (state != AniGapInSubject)
                j--;
            if (state != AniGapInQuery)
                i--;
            operations.Add((byte)state);
        }
    }
}
