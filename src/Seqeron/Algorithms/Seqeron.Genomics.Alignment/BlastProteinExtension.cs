namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The NCBI BLAST+ protein HSP pipeline of <c>tblastn</c> (one translated frame at a time): two-hit ungapped X-drop
/// extension (<c>aa_ungapped.c</c> <c>s_BlastAaWordFinder_TwoHit</c>, <c>s_BlastAaExtendTwoHit</c>), preliminary gapped
/// X-drop extension from the best 11-residue window of the ungapped HSP (<c>blast_gapalign.c</c>
/// <c>BLAST_GetGappedScore</c>, <c>s_BlastProtGappedAlignment</c>, <c>Blast_SemiGappedAlign</c>), HSP containment
/// (<c>blast_itree.c</c> <c>s_HSPIsContained</c>) and the traceback phase (<c>blast_traceback.c</c>
/// <c>Blast_TracebackFromHSPList</c>, <c>ALIGN_EX</c> with the final X-drop, <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c>,
/// (<c>Blast_HSPReevaluateWithAmbiguitiesGapped</c> is not reached for protein programs). Parameters follow <c>blast_parameters.c</c>.
/// </summary>
public static class BlastProteinExtension
{
    /// <summary>Protein word size of tblastn.</summary>
    public const int WordSize = 3;

    /// <summary><c>HSP_MAX_WINDOW</c>: window scanned for the gapped-extension start.</summary>
    public const int HspMaxWindow = 11;

    /// <summary>Ungapped BLOSUM62 Karlin-Altschul λ (<c>blast_stat.c</c> <c>blosum62_values</c> ungapped row).</summary>
    public const double UngappedLambda = 0.3176;

    /// <summary>Ungapped BLOSUM62 Karlin-Altschul K.</summary>
    public const double UngappedK = 0.134;

    /// <summary>Default <c>-xdrop_ungap</c> in bits (7).</summary>
    public const double UngappedXDropBits = 7;

    /// <summary>Default <c>-xdrop_gap</c> in bits (15).</summary>
    public const double GappedXDropBits = 15;

    /// <summary>Default <c>-xdrop_gap_final</c> in bits (25).</summary>
    public const double FinalXDropBits = 25;

    /// <summary>Default gap trigger in bits (22).</summary>
    public const double GapTriggerBits = 22;

    /// <summary><c>BLAST_SEQSRC_MINLENGTH</c> (<c>blast_seqsrc.h</c>): the minimum sequence length a BLAST database without a stored minimum reports.</summary>
    public const int BlastSeqSrcMinLength = 10;

    /// <summary><c>CODON_LENGTH</c>.</summary>
    public const int CodonLength = 3;

    /// <summary>The subject length of the tblastn hit-saving cut-off: <c>BLAST_SEQSRC_MINLENGTH / CODON_LENGTH</c> = 3 (<c>BLAST_GapAlignSetUp</c>).</summary>
    public const int CutoffSubjectLength = BlastSeqSrcMinLength / CodonLength;

    internal const byte OpSub = 0, OpDel = 1, OpIns = 2;
    private const int MinInt = int.MinValue / 2;
    private const byte Sub = 0, Del = 1, Ins = 2; // Del: subject residue against a gap; Ins: query residue against a gap
    /// <summary>
    /// The BLOSUM62 matrix of every BLAST+ protein alignment, over the 28 NCBIstdaa codes of <see cref="Codes(string)"/>
    /// (<c>BlastScoreBlkProteinMatrixLoad</c>, <c>blast_stat.c</c>): the C++ toolkit table <c>sm_blosum62</c>, which has its own
    /// rows for J, B, Z, X and '*', with selenocysteine (U) scored as C and pyrrolysine (O) as X. It differs from the matrix
    /// file behind <see cref="ProteinAligner"/> in the ambiguity codes (X scores -1 against every residue, B-N and Z-Q 4,
    /// W-Z -2, B-Z 0).
    /// </summary>
    internal static readonly int[,] Matrix = BuildMatrix();

    private static int[,] BuildMatrix()
    {
        const int n = BlastCompositionAdjustment.AlphabetSize;
        var letters = BlastCompositionData.Blosum62ScoreLetters;
        var matrix = new int[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                matrix[i, j] = BlastCompositionAdjustment.ScoreMin;

        for (int i = 0; i < letters.Length; i++)
            for (int j = 0; j < letters.Length; j++)
                matrix[BlastCompositionAdjustment.FromLabel(letters[i]), BlastCompositionAdjustment.FromLabel(letters[j])] =
                    BlastCompositionData.Blosum62Scores[i * letters.Length + j];

        const int u = BlastCompositionAdjustment.Selenocysteine, o = BlastCompositionAdjustment.OChar;
        for (int i = 0; i < n; i++)
        {
            matrix[u, i] = matrix[BlastCompositionAdjustment.CChar, i];
            matrix[i, u] = matrix[i, BlastCompositionAdjustment.CChar];
            matrix[o, i] = matrix[BlastCompositionAdjustment.XChar, i];
            matrix[i, o] = matrix[i, BlastCompositionAdjustment.XChar];
        }
        return matrix;
    }

    /// <summary>Derived cut-offs and X-drop values (raw scores).</summary>
    /// <param name="UngappedXDrop"><c>x_dropoff_init</c>: ceil(7·ln2/λ_ungapped) = 16.</param>
    /// <param name="UngappedCutoff">Ungapped HSP cut-off: min(gap trigger, Spouge cut-off for the E-value).</param>
    /// <param name="GappedXDrop">(Int4)(15·ln2/λ_gapped) = 38.</param>
    /// <param name="FinalXDrop">max((Int4)(25·ln2/λ_gapped), gapped) = 64.</param>
    /// <param name="GappedCutoff">Hit-saving <c>cutoff_score</c> (gapped HSPs below it are dropped).</param>
    /// <param name="GapExtend">Gap extension penalty of the gapped extension (<c>-gapextend</c>; default 1, gap existence 11).</param>
    public readonly record struct Parameters(int UngappedXDrop, int UngappedCutoff, int GappedXDrop, int FinalXDrop, int GappedCutoff,
        int GapExtend = ProteinAligner.DefaultGapExtend);

    /// <summary>
    /// <c>BlastInitialWordParametersNew/Update</c> and <c>BlastHitSavingParametersNew</c> for tblastn BLOSUM62 11/1:
    /// gap trigger (Int4)((22·ln2 + ln K)/λ) = 41, cut-off from <c>BLAST_SpougeEtoS</c> at the subject length <see cref="CutoffSubjectLength"/> (= 3, sourced: <c>BLAST_SEQSRC_MINLENGTH / CODON_LENGTH</c>),
    /// lowered by <c>BLAST_Cutoffs</c> (E 1, gap decay 0.1) when sum statistics are on. The ungapped λ, K are the
    /// query-specific block of <see cref="BlastUngappedKarlin.Compute"/> (<paramref name="ungapped"/>; null = the standard 0.3176/0.134).
    /// <paramref name="minSubjectLength"/> is kept for compatibility and unused: a BLAST database search always uses <see cref="CutoffSubjectLength"/>.
    /// </summary>
    public static Parameters ComputeParameters(int queryLength, long minSubjectLength, long dbLength, double expect, bool sumStatistics,
        BlastUngappedKarlin.Block? ungapped = null, double cutoffStretch = 1.0)
        => ComputeParametersForSubjectLength(queryLength, CutoffSubjectLength, dbLength, expect, sumStatistics, ungapped, cutoffStretch);

    /// <summary>
    /// <see cref="ComputeParameters"/> with the subject length of the hit-saving cut-off given by the caller: tblastn uses
    /// <see cref="CutoffSubjectLength"/> (= 3); a blastp database search uses <see cref="BlastSeqSrcMinLength"/> (= 10).
    /// </summary>
    public static Parameters ComputeParametersForSubjectLength(int queryLength, long cutoffSubjectLength, long dbLength, double expect,
        bool sumStatistics, BlastUngappedKarlin.Block? ungapped = null, double cutoffStretch = 1.0, int gapExtend = ProteinAligner.DefaultGapExtend)
    {
        var u = ungapped ?? new BlastUngappedKarlin.Block(UngappedLambda, UngappedK, 0.401);
        var gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, gapExtend);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(ProteinAligner.DefaultGapOpen, gapExtend);
        double ln2 = Math.Log(2);
        int gapTrigger = (int)((GapTriggerBits * ln2 + u.LogK) / u.Lambda);
        int xInit = (int)Math.Ceiling(UngappedXDropBits * ln2 / u.Lambda);
        // BlastHitSavingParametersUpdate: BLAST_SpougeEtoS(e, kbp, gbp, query_length, avg_subject_length) returns the largest score whose
        // E-value still exceeds e and is used unchanged as the cut-off. The subject length handed to it is the constant CutoffSubjectLength = 3
        // (R4-WP13, F640: sourced). bsetup.c BLAST_GapAlignSetUp: min_subject_length = BlastSeqSrcGetMinSeqLen(seq_src), divided by CODON_LENGTH
        // for a translated subject, is passed to BlastHitSavingParametersNew -> BlastHitSavingParametersUpdate(avg_subject_length). For a BLAST
        // database s_SeqDbGetMinLength returns CSeqDBImpl::m_MinLength, which the constructor sets to BLAST_SEQSRC_MINLENGTH (= 10,
        // blast_seqsrc.h) because a plain makeblastdb volume stores no minimum length (CSeqDBImpl::x_GetMinLength reads the alias file: 0):
        // 10 / 3 = 3. It does not depend on the contigs. (-subject FASTA searches use s_MultiSeqGetMinLength = max(real minimum, 10) / 3:
        // BlastTranslatedSearch.Search.)
        // Measured earlier: E_c(S) = Spouge(S + 1; m, n = 3, db = total / 3) reproduces the score at which a weak HSP appears as -evalue is raised.
        long n = cutoffSubjectLength;
        int cutoffMax = SpougeEtoS(cutoffStretch * expect, spouge, gapped.Lambda, queryLength, n, dbLength);
        int cutoff = cutoffMax;
        if (sumStatistics)
        {
            // BLAST_Cutoffs with searchsp = MIN(avg_qlen, avg_subject_length) * avg_subject_length
            double searchSpace = (double)Math.Min(queryLength, n) * n;
            double e = 1.0 * BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
            int es = (int)Math.Ceiling(Math.Log(gapped.K * searchSpace / e) / gapped.Lambda);
            cutoff = Math.Min(Math.Max(es, 1), cutoff);
        }
        int gx = (int)(GappedXDropBits * ln2 / gapped.Lambda);
        int fx = Math.Max((int)(FinalXDropBits * ln2 / gapped.Lambda), gx);
        return new Parameters(xInit, Math.Min(gapTrigger, cutoffMax), gx, fx, cutoff, gapExtend);
    }

    /// <summary>Port of <c>BLAST_SpougeEtoS</c> (returns the largest score whose E-value still exceeds <paramref name="e0"/>).</summary>
    public static int SpougeEtoS(double e0, BlastStatistics.SpougeParameters spouge, double lambda, long m, long n, long dbLength)
    {
        int a = 0;
        int b = Math.Max((int)(Math.Log((double)dbLength / e0) / lambda), 2);
        double e = BlastStatistics.SpougeEValue(b, spouge, m, n, dbLength);
        if (e > e0)
        {
            while (e > e0)
            {
                a = b;
                b *= 2;
                e = BlastStatistics.SpougeEValue(b, spouge, m, n, dbLength);
            }
        }
        while (b - a > 1)
        {
            int c = (a + b) / 2;
            e = BlastStatistics.SpougeEValue(c, spouge, m, n, dbLength);
            if (e > e0) a = c; else b = c;
        }
        return a;
    }

    /// <summary>One local alignment of the marker to a translated frame (end offsets exclusive, 0-based). Public because the Chromosome
    /// protein marker search consumes it (<c>GenomeAssemblyAnalyzer.FindProteinMarkerHits</c>).</summary>
    public sealed class Hsp
    {
        /// <summary>Raw alignment score (BLOSUM62, or the composition-adjusted matrix after a redo).</summary>
        public int Score { get; set; }
        /// <summary>Start of the alignment in the marker (0-based, inclusive).</summary>
        public int QStart { get; set; }
        /// <summary>End of the alignment in the marker (0-based, exclusive).</summary>
        public int QEnd { get; set; }
        /// <summary>Start of the alignment in the translated frame (0-based, inclusive).</summary>
        public int SStart { get; set; }
        /// <summary>End of the alignment in the translated frame (0-based, exclusive).</summary>
        public int SEnd { get; set; }
        /// <summary>Marker offset of the seed (the ungapped start of the gapped extension, <c>hsp-&gt;query.gapped_start</c>).</summary>
        public int QSeed { get; set; }
        /// <summary>Frame offset of the seed (<c>hsp-&gt;subject.gapped_start</c>).</summary>
        public int SSeed { get; set; }
        /// <summary>Translation frame, +1..+3 forward, -1..-3 reverse.</summary>
        public int Frame { get; set; }
        /// <summary>The translated frame (NCBIstdaa codes) the HSP lies on.</summary>
        public byte[] Subject { get; set; } = [];
        /// <summary>Edit script (op, run length) from the traceback; null before the traceback (preliminary HSPs).</summary>
        public List<(byte Op, int Count)>? Script { get; set; }
        /// <summary>Aligned columns with identical residues (filled by the traceback / re-evaluation).</summary>
        public int Identities { get; set; }
        /// <summary>Aligned columns BLAST+ counts as positives (<see cref="IsPositive"/>).</summary>
        public int Positives { get; set; }
        /// <summary>Alignment length in columns (matches, mismatches and gap columns).</summary>
        public int Columns { get; set; }
    }

    /// <summary>
    /// NCBIstdaa codes of a protein, the alphabet of the BLOSUM62 table of the search (case-insensitive; J, U and O keep their
    /// own codes; any other symbol, the gap included, reads as X).
    /// </summary>
    public static byte[] Codes(string s)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
            r[i] = Codes(s[i]);
        return r;
    }

    internal static byte Codes(char residue)
    {
        int k = BlastCompositionAdjustment.FromLabel(residue);
        return (byte)(k == 0 ? BlastCompositionAdjustment.XChar : k); // 0 is the gap, not a residue
    }

    /// <summary>The optimal local alignment (Smith-Waterman-Gotoh, gap 11 + k·1) under the BLAST+ table <see cref="Matrix"/>.</summary>
    public static ProteinAlignment LocalAlign(string query, string subject)
        {
        byte[] q = Codes(query), s = Codes(subject);
        return ProteinAligner.LocalAlignAffine(query, subject, q, s, Matrix, isPositive: IsPositive);
    }

    // ---------------- ungapped two-hit ----------------

    private static int ExtendLeft(byte[] q, byte[] s, int sOff, int qOff, int dropoff, out int length, int maxScore)
    {
        int n = Math.Min(sOff, qOff);
        int bestI = n + 1;
        int score = maxScore;
        for (int i = n; i >= 0; i--)
        {
            score += Matrix[q[qOff - n + i], s[sOff - n + i]];
            if (score > maxScore) { maxScore = score; bestI = i; }
            if (maxScore - score >= dropoff) break;
        }
        length = n - bestI + 1;
        return maxScore;
    }

    private static int ExtendRight(byte[] q, byte[] s, int sOff, int qOff, int dropoff, out int length, int maxScore, out int sLast)
    {
        int n = Math.Min(s.Length - sOff, q.Length - qOff);
        int bestI = -1, score = maxScore, i;
        for (i = 0; i < n; i++)
        {
            score += Matrix[q[qOff + i], s[sOff + i]];
            if (score > maxScore) { maxScore = score; bestI = i; }
            if (score <= 0 || maxScore - score >= dropoff) break;
        }
        length = bestI + 1;
        sLast = sOff + i;
        return maxScore;
    }

    private static int ExtendTwoHit(byte[] q, byte[] s, int sLeftOff, int sRightOff, int qRightOff, int dropoff, int wordSize,
        out int hspQ, out int hspS, out int hspLen, out bool rightExtend, out int sLastOff)
    {
        int leftScore = 0, rightScore = 0, rightD = 0, score = 0;
        for (int i = 0; i < wordSize; i++)
        {
            score += Matrix[q[qRightOff + i], s[sRightOff + i]];
            if (score > leftScore) { leftScore = score; rightD = i + 1; }
        }
        qRightOff += rightD;
        sRightOff += rightD;
        rightExtend = false;
        sLastOff = sRightOff;
        leftScore = ExtendLeft(q, s, sRightOff - 1, qRightOff - 1, dropoff, out int leftD, 0);
        int rd = 0;
        if (leftD >= sRightOff - sLeftOff)
        {
            rightExtend = true;
            rightScore = ExtendRight(q, s, sRightOff, qRightOff, dropoff, out rd, leftScore, out sLastOff);
        }
        hspQ = qRightOff - leftD;
        hspS = sRightOff - leftD;
        hspLen = leftD + rd;
        return Math.Max(leftScore, rightScore);
    }

    private readonly record struct InitHsp(int QStart, int SStart, int Length, int Score, int QHit, int SHit);

    private static List<InitHsp> TwoHitScan(byte[] q, byte[] s, IEnumerable<(int S, int Q)> wordHits, int window, int xdrop, int cutoff, int wordSize)
    {
        // No two hits of one diagonal are farther apart than the subject is long, so a larger window selects the same pairs;
        // bounding it keeps the diagonal array finite and `sOff - (-window)` inside int.
        window = (int)Math.Min(window, (long)q.Length + s.Length + wordSize);
        int size = 1;
        while (size < q.Length + window) size <<= 1;
        int mask = size - 1;
        var last = new int[size];
        var flag = new bool[size];
        Array.Fill(last, -window);
        var result = new List<InitHsp>();
        foreach (var (sOff, qOff) in wordHits)
        {
            int d = (qOff - sOff) & mask;
            if (flag[d])
            {
                if (sOff < last[d]) continue;
                last[d] = sOff;
                flag[d] = false;
            }
            else
            {
                int lastHit = last[d];
                int diff = sOff - lastHit;
                if (diff >= window) { last[d] = sOff; continue; }
                if (diff < wordSize) continue;
                int score = ExtendTwoHit(q, s, lastHit + wordSize, sOff, qOff, xdrop, wordSize,
                    out int hq, out int hs, out int hl, out bool right, out int sLast);
                if (score >= cutoff)
                    result.Add(new InitHsp(hq, hs, hl, score, qOff, sOff));
                if (right) { flag[d] = true; last[d] = sLast - (wordSize - 1); }
                else last[d] = sOff;
            }
        }
        // score_compare_match: score desc, s_start asc, length desc, q_start asc
        result.Sort((a, b) =>
        {
            int c = b.Score.CompareTo(a.Score);
            if (c != 0) return c;
            c = a.SStart.CompareTo(b.SStart);
            if (c != 0) return c;
            c = b.Length.CompareTo(a.Length);
            return c != 0 ? c : a.QStart.CompareTo(b.QStart);
        });
        return result;
    }

    private static int StartForGappedAlignment(byte[] q, byte[] s, int qStart, int qLength, int sStart, int sLength)
    {
        if (qLength <= HspMaxWindow)
            return qStart + qLength / 2;
        int hspEnd = qStart + HspMaxWindow;
        int score = 0;
        for (int i = qStart, j = sStart; i < hspEnd; i++, j++)
            score += Matrix[q[i], s[j]];
        int maxScore = score, maxOffset = hspEnd - 1;
        hspEnd = qStart + Math.Min(qLength, sLength);
        for (int i = qStart + HspMaxWindow; i < hspEnd; i++)
        {
            int j = sStart + (i - qStart);
            score -= Matrix[q[i - HspMaxWindow], s[j - HspMaxWindow]];
            score += Matrix[q[i], s[j]];
            if (score > maxScore) { maxScore = score; maxOffset = i; }
        }
        return maxScore > 0 ? maxOffset - HspMaxWindow / 2 : qStart;
    }

    // ---------------- semi-gapped X-drop DP (ALIGN_EX / Blast_SemiGappedAlign) ----------------

    private struct Dp { public int Best, BestGap; }

    /// <summary>
    /// <c>ALIGN_EX</c>: X-drop affine extension from an anchor in one direction. <paramref name="a"/>(i) is the i-th (1-based)
    /// query residue code in extension order, <paramref name="b"/>(k) the (k+1)-th subject residue code.
    /// Returns the best score; <paramref name="aOffset"/>/<paramref name="bOffset"/> the residues consumed; ops from the far end to the anchor.
    /// </summary>
    private static int AlignEx(Func<int, int> a, Func<int, int> b, int M, int N, int xdrop, int gapOpen, int gapExtend,
        bool traceback, out int aOffset, out int bOffset, out List<byte>? ops, int[,]? scoreMatrix = null)
    {
        var matrix = scoreMatrix ?? Matrix;
        aOffset = 0; bOffset = 0; ops = null;
        int gapOpenExtend = gapOpen + gapExtend;
        if (xdrop < gapOpenExtend) xdrop = gapOpenExtend;
        if (N <= 0 || M <= 0) return 0;

        int extra = gapExtend > 0 ? xdrop / gapExtend + 3 : N + 3;
        var dp = new Dp[N + extra + 10];
        var rows = traceback ? new List<byte[]>() : null;
        var rowStart = traceback ? new List<int>() : null;

        int score = -gapOpenExtend;
        dp[0].Best = 0;
        dp[0].BestGap = -gapOpenExtend;
        var row0 = traceback ? new byte[N + extra + 10] : null;
        int i;
        for (i = 1; i <= N; i++)
        {
            if (score < -xdrop) break;
            dp[i].Best = score;
            dp[i].BestGap = score - gapOpenExtend;
            score -= gapExtend;
            if (row0 != null) row0[i] = Del;
        }
        rows?.Add(row0!);
        rowStart?.Add(0);
        int bSize = i;
        int bestScore = 0, firstB = 0;

        for (int aIndex = 1; aIndex <= M; aIndex++)
        {
            byte[]? rowArr = null;
            if (traceback)
            {
                rowArr = new byte[Math.Min(bSize - firstB + extra + 5, N + 5) + extra + 5];
                rows!.Add(rowArr);
                rowStart!.Add(firstB);
            }
            int origB = firstB;
            int aCode = a(aIndex);
            score = MinInt;
            int scoreGapRow = MinInt;
            int lastB = firstB;
            int bIndex;
            for (bIndex = firstB; bIndex < bSize; bIndex++)
            {
                int scoreGapCol = dp[bIndex].BestGap;
                // beyond the sequence BLAST reads the sentinel byte, whose matrix scores are BLAST_SCORE_MIN
                int nextScore = dp[bIndex].Best + (bIndex < N ? matrix[aCode, b(bIndex)] : -16384);
                byte script = Sub;
                const byte extCol = 0x40, extRow = 0x10;
                if (score < scoreGapCol) { script = Ins; score = scoreGapCol; }
                if (score < scoreGapRow) { script = Del; score = scoreGapRow; }

                if (bestScore - score > xdrop)
                {
                    if (firstB == bIndex) firstB++;
                    else dp[bIndex].Best = MinInt;
                }
                else
                {
                    lastB = bIndex;
                    if (score > bestScore) { bestScore = score; aOffset = aIndex; bOffset = bIndex; }
                    scoreGapRow -= gapExtend;
                    scoreGapCol -= gapExtend;
                    if (scoreGapCol < score - gapOpenExtend) dp[bIndex].BestGap = score - gapOpenExtend;
                    else { dp[bIndex].BestGap = scoreGapCol; script += extCol; }
                    if (scoreGapRow < score - gapOpenExtend) scoreGapRow = score - gapOpenExtend;
                    else script += extRow;
                    dp[bIndex].Best = score;
                }
                score = nextScore;
                if (rowArr != null) rowArr[bIndex - origB] = script;
            }

            if (firstB == bSize) break;
            if (lastB < bSize - 1)
                bSize = lastB + 1;
            else
            {
                while (scoreGapRow >= bestScore - xdrop && bSize <= N)
                {
                    dp[bSize].Best = scoreGapRow;
                    dp[bSize].BestGap = scoreGapRow - gapOpenExtend;
                    scoreGapRow -= gapExtend;
                    if (rowArr != null) rowArr[bSize - origB] = Del;
                    bSize++;
                }
            }
            if (bSize <= N)
            {
                dp[bSize].Best = MinInt;
                dp[bSize].BestGap = MinInt;
                bSize++;
            }
        }

        if (traceback)
        {
            int ai = aOffset, bi = bOffset;
            byte script = Sub;
            ops = [];
            while (ai > 0 || bi > 0)
            {
                byte next = rows![ai][bi - rowStart![ai]];
                switch (script)
                {
                    case Del:
                        script = (byte)(next & 0x07);
                        if ((next & 0x10) != 0) script = Del;
                        break;
                    case Ins:
                        script = (byte)(next & 0x07);
                        if ((next & 0x40) != 0) script = Ins;
                        break;
                    default:
                        script = (byte)(next & 0x07);
                        break;
                }
                if (script == Del) bi--;
                else if (script == Ins) ai--;
                else { ai--; bi--; }
                ops.Add(script);
            }
        }
        return bestScore;
    }

    // RESTRICT_SIZE (blast_gapalign.c): gaps may only start at offsets that are multiples of it.
    private const int RestrictSize = 10;

    // blast_gapalign.c s_RestrictedGappedAlign (Cameron, Williams & Cannane 2004), the approximate score-only extension of the
    // blastp preliminary stage; a(i) is the i-th (1-based) query residue in extension order, b(k) the (k+1)-th subject residue.
    private static int RestrictedAlign(Func<int, int> a, Func<int, int> b, int m, int n, int xdrop, int gapOpen, int gapExtend,
        out int aOffset, out int bOffset, int[,] matrix)
    {
        aOffset = 0;
        bOffset = 0;
        int gapOpenExtend = gapOpen + gapExtend;
        if (xdrop < gapOpenExtend) xdrop = gapOpenExtend;
        if (n <= 0 || m <= 0) return 0;

        var dp = new Dp[n + 2];
        int score = -gapOpenExtend;
        dp[0] = new Dp { Best = 0, BestGap = -gapOpenExtend };
        int size;
        for (size = 1; size <= n; size++)
        {
            if (score < -xdrop) break;
            dp[size] = new Dp { Best = score, BestGap = score - gapOpenExtend };
            score -= gapExtend;
        }

        int best = 0, first = 0, gapColumn = 0; // gapColumn: next offset where a gap in B may start
        for (int aIndex = 1; aIndex <= m; aIndex++)
        {
            int aCode = a(aIndex);
            score = MinInt;
            int rowGap = MinInt;
            int last = first;
            bool gapInA = aIndex % RestrictSize == 0; // whether a gap may start in A in this row

            for (int bIndex = first; bIndex < size; bIndex++)
            {
                int next = dp[bIndex].Best + (bIndex < n ? matrix[aCode, b(bIndex)] : -16384);
                bool gapInB = bIndex == gapColumn;
                if (gapInB)
                {
                    gapColumn += RestrictSize;
                    score = Math.Max(score, dp[bIndex].BestGap);
                }

                if (gapInA)
                    score = Math.Max(score, rowGap);

                if (best - score > xdrop)
                {
                    dp[bIndex].Best = MinInt;
                    if (bIndex == first) first++;
                }
                else
                {
                    last = bIndex;
                    if (score > best)
                    {
                        best = score;
                        aOffset = aIndex;
                        bOffset = bIndex;
                    }

                    if (gapInB)
                        dp[bIndex].BestGap = Math.Max(score - gapOpenExtend, dp[bIndex].BestGap - gapExtend);
                    if (gapInA)
                        rowGap = Math.Max(score - gapOpenExtend, rowGap - gapExtend);
                    dp[bIndex].Best = score;
                }

                score = next;
            }

            // as the C code: after a row without gaps in A the row gap holds the carried diagonal score
            if (!gapInA)
                rowGap = score;
            if (first == size) break;

            gapColumn = first + ((RestrictSize - first % RestrictSize) % RestrictSize);
            if (last < size - 1)
            {
                size = last + 1;
            }
            else
            {
                while (rowGap >= best - xdrop && size <= n)
                {
                    dp[size] = new Dp { Best = rowGap, BestGap = rowGap - gapOpenExtend };
                    rowGap -= gapExtend;
                    size++;
                }
            }

            if (size <= n)
            {
                dp[size] = new Dp { Best = MinInt, BestGap = MinInt };
                size++;
            }
        }

        return best;
    }

    /// <summary>
    /// One forward <c>ALIGN_EX</c> with traceback from the start of a Smith-Waterman alignment towards its end
    /// (<c>s_SWFindFinalEndsUsingXdrop</c> of <c>blast_kappa.c</c>): <paramref name="ops"/> are in alignment order.
    /// </summary>
    internal static int ForwardXDrop(byte[] q, int qStart, int qLength, byte[] s, int sStart, int sLength, int xdrop,
        int[,] matrix, int open, int ext, out int queryExtent, out int subjectExtent, out List<byte> ops)
    {
        int score = AlignEx(i => q[qStart + i - 1], k => s[sStart + k], qLength, sLength, xdrop, open, ext, true,
            out queryExtent, out subjectExtent, out var reversed, matrix);
        ops = reversed ?? [];
        ops.Reverse();
        return score;
    }

    // ---------------- preliminary gapped stage ----------------

    /// <summary>
    /// One translated frame: two-hit ungapped extension, then (<c>BLAST_GetGappedScore</c>) gapped score-only extension of every
    /// ungapped HSP that is not contained in an earlier gapped HSP; kept when the score reaches <see cref="Parameters.GappedCutoff"/>.
    /// Word hits must be in subject-scan order (subject offset ascending, then query offset ascending).
    /// </summary>
    public static List<Hsp> PreliminaryFrame(string query, string subject, int frame, IEnumerable<(int S, int Q)> wordHits, int window, Parameters p)
        => PreliminaryFrame(query, subject, frame, wordHits, window, p, WordSize);

    /// <summary><see cref="PreliminaryFrame(string, string, int, IEnumerable{ValueTuple{int, int}}, int, Parameters)"/> for word hits
    /// of the given word length (<c>blastp-fast</c> / <c>tblastn-fast</c> use 5).</summary>
    public static List<Hsp> PreliminaryFrame(string query, string subject, int frame, IEnumerable<(int S, int Q)> wordHits, int window,
        Parameters p, int wordSize)
        => PreliminaryFrame(query, subject, frame, wordHits, window, p, wordSize, restrictedAlignment: false);

    /// <summary><c>RESTRICTED_ALIGNMENT_WORST_EVALUE</c> (<c>blast_parameters.h</c>): a <c>blastp</c> search with an E-value
    /// threshold up to this one may use the restricted preliminary gapped alignment.</summary>
    internal const double RestrictedAlignmentWorstEValue = 10.0;

    // blast_gapalign.c BLAST_GetGappedScore: kRestrictedMult.
    private const double RestrictedCutoffFraction = 0.68;

    // With restrictedAlignment (blastp, BlastHitSavingParametersUpdate restricted_align): when the best ungapped HSP of the subject
    // scores below 0.68 of the cut-off, the score-only extensions are the restricted ones (s_RestrictedGappedAlign); a restricted
    // score in [0.68 cut-off, cut-off) is inconclusive and the subject is recomputed with the ordinary extension.
    internal static List<Hsp> PreliminaryFrame(string query, string subject, int frame, IEnumerable<(int S, int Q)> wordHits, int window,
        Parameters p, int wordSize, bool restrictedAlignment)
    {
        byte[] q = Codes(query), s = Codes(subject);
        var init = TwoHitScan(q, s, wordHits, window, p.UngappedXDrop, p.UngappedCutoff, wordSize);
        var list = new List<Hsp>();
        var tree = new HspTree();
        int restrictedCutoff = (int)(RestrictedCutoffFraction * p.GappedCutoff);
        bool restricted = restrictedAlignment && init.Count > 0 && init[0].Score < restrictedCutoff;
        int next = 0;
        while (next < init.Count)
        {
            var ih = init[next++];
            // BlastIntervalTreeContainsHSP on the ungapped extent, ungapped score.
            if (tree.Contains(ih.QStart, ih.QStart + ih.Length, ih.SStart, ih.SStart + ih.Length, ih.Score, frame))
                continue;
            int qOff = StartForGappedAlignment(q, s, ih.QStart, ih.Length, ih.SStart, ih.Length);
            int sOff = ih.SHit + (qOff - ih.QHit);
            var h = GappedAlign(q, s, qOff, sOff, p.GappedXDrop, traceback: false, ext: p.GapExtend, restricted: restricted);
            if (h.Score < p.GappedCutoff)
            {
                if (restricted && h.Score >= restrictedCutoff)
                {
                    // throw away the approximate alignments and recompute them all exactly
                    restricted = false;
                    list.Clear();
                    tree.Reset();
                    next = 0;
                }

                continue;
            }
            h.QSeed = qOff; h.SSeed = sOff; h.Frame = frame; h.Subject = s;
            list.Add(h);
            tree.Add(h);
        }
        PurgeCommonEndpoints(list);
        return list;
    }

    /// <summary>
    /// The HSP interval tree of <c>blast_itree.c</c> with its set semantics: <see cref="Contains"/> is
    /// <c>BlastIntervalTreeContainsHSP</c> (<c>s_HSPIsContained</c>), <see cref="Add"/> is <c>BlastIntervalTreeAddHSP</c> with
    /// <c>eQueryAndSubject</c> including <c>s_IntervalTreeHasHSPEndpoint</c>: an HSP that shares its start or end point
    /// (query and subject offset) with a better HSP of the tree (higher score; equal score: shorter in query, then in subject;
    /// identical: the one already there) is not added, and a worse HSP of the tree with a common endpoint is removed from the tree
    /// (but not from the HSP list, which keeps every saved HSP).
    /// </summary>
    private sealed class HspTree
    {
        private readonly List<Hsp> items = [];

        public bool Contains(int qs, int qe, int ss, int se, int score, int frame)
        {
            foreach (var t in items)
            {
                if (Math.Sign(frame) != Math.Sign(t.Frame)) continue;
                if (score <= t.Score
                    && t.QStart <= qs && t.QEnd >= qs && t.SStart <= ss && t.SEnd >= ss
                    && t.QStart <= qe && t.QEnd >= qe && t.SStart <= se && t.SEnd >= se)
                    return true;
            }
            return false;
        }

        public void Reset() => items.Clear();

        public void Add(Hsp h)
        {
            if (HasEndpoint(h, left: true) || HasEndpoint(h, left: false))
                return;
            items.Add(h);
        }

        private bool HasEndpoint(Hsp h, bool left)
        {
            for (int i = 0; i < items.Count; i++)
            {
                var t = items[i];
                if (Math.Sign(h.Frame) != Math.Sign(t.Frame)) continue;
                bool match = left ? h.QStart == t.QStart && h.SStart == t.SStart : h.QEnd == t.QEnd && h.SEnd == t.SEnd;
                if (!match) continue;
                if (BetterThan(t, h)) return true;
                items.RemoveAt(i);
                return false;
            }
            return false;
        }

        // s_HSPsHaveCommonEndpoint: higher score wins, then the shorter query extent, then the shorter subject extent; a tie keeps the tree HSP.
        private static bool BetterThan(Hsp tree, Hsp input)
        {
            if (input.Score != tree.Score) return tree.Score > input.Score;
            int iq = input.QEnd - input.QStart, tq = tree.QEnd - tree.QStart;
            if (iq != tq) return tq < iq;
            int isl = input.SEnd - input.SStart, tsl = tree.SEnd - tree.SStart;
            return tsl <= isl;
        }
    }

    internal static Hsp GappedAlign(byte[] q, byte[] s, int qOff, int sOff, int xdrop, bool traceback,
        int[,]? scoreMatrix = null, int open = ProteinAligner.DefaultGapOpen, int ext = ProteinAligner.DefaultGapExtend,
        bool restricted = false)
    {
        int qLen = q.Length, sLen = s.Length;
        var h = new Hsp();
        int scoreLeft = 0, scoreRight = 0, qStart, sStart, qStop, sStop;
        List<byte>? leftOps = null, rightOps = null;
        int privQ = 0, privS = 0;
        if (!traceback)
        {
            // Blast_SemiGappedAlign: left includes the seed, right starts after it.
            int ql = qOff + 1, sl = sOff + 1;
            scoreLeft = ScoreOnly(i => q[qOff - (i - 1)], k => s[sOff - k], ql, sl, out privQ, out privS);
            qStart = ql - privQ;
            sStart = sl - privS;
            bool foundEnd = false;
            qStop = sStop = 0;
            if (ql < qLen && sl < sLen)
            {
                foundEnd = true;
                scoreRight = ScoreOnly(i => q[qOff + i], k => s[sOff + 1 + k], qLen - ql, sLen - sl, out int rq, out int rs);
                qStop = rq + qOff + 1;
                sStop = rs + sOff + 1;
            }
            if (!foundEnd) { qStop = qOff; sStop = sOff; }
            h.Score = scoreLeft + scoreRight;
            h.QStart = qStart; h.SStart = sStart; h.QEnd = qStop; h.SEnd = sStop;
            return h;

            int ScoreOnly(Func<int, int> a, Func<int, int> b, int m, int n, out int aOffset, out int bOffset)
                => restricted
                    ? RestrictedAlign(a, b, m, n, xdrop, open, ext, out aOffset, out bOffset, scoreMatrix ?? Matrix)
                    : AlignEx(a, b, m, n, xdrop, open, ext, false, out aOffset, out bOffset, out _, scoreMatrix);
        }

        scoreLeft = AlignEx(i => q[qOff - (i - 1)], k => s[sOff - k], qOff + 1, sOff + 1, xdrop, open, ext, true, out privQ, out privS, out leftOps, scoreMatrix);
        qStart = qOff - privQ + 1;
        sStart = sOff - privS + 1;
        bool found = false;
        qStop = qOff - 1; sStop = sOff - 1;
        if (qOff < qLen && sOff < sLen)
        {
            found = true;
            scoreRight = AlignEx(i => q[qOff + i], k => s[sOff + 1 + k], qLen - qOff - 1, sLen - sOff - 1, xdrop, open, ext, true, out int rq, out int rs, out rightOps, scoreMatrix);
            qStop = qOff + rq + 1;
            sStop = sOff + rs + 1;
        }
        _ = found;
        // far-end-to-anchor lists: left is already in alignment order, right must be reversed.
        var all = new List<byte>(leftOps ?? []);
        if (rightOps != null)
        {
            for (int i = rightOps.Count - 1; i >= 0; i--) all.Add(rightOps[i]);
        }
        // prune leading/trailing gaps (rare)
        int lo = 0, hi = all.Count;
        while (lo < hi && all[lo] != Sub)
        {
            int run = 0;
            byte op = all[lo];
            while (lo < hi && all[lo] == op) { run++; lo++; }
            scoreLeft += open + run * ext;
            if (op == Del) sStart += run; else qStart += run;
        }
        while (hi > lo && all[hi - 1] != Sub)
        {
            int run = 0;
            byte op = all[hi - 1];
            while (hi > lo && all[hi - 1] == op) { run++; hi--; }
            scoreRight += open + run * ext;
            if (op == Del) sStop -= run; else qStop -= run;
        }
        h.Score = scoreLeft + scoreRight;
        h.QStart = qStart; h.SStart = sStart; h.QEnd = qStop; h.SEnd = sStop;
        h.Script = [];
        for (int i = lo; i < hi; i++)
        {
            if (h.Script.Count > 0 && h.Script[^1].Op == all[i])
                h.Script[^1] = (all[i], h.Script[^1].Count + 1);
            else h.Script.Add((all[i], 1));
        }
        return h;
    }

    // ---------------- list-level operations ----------------

    /// <summary>
    /// <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c> with <c>purge = TRUE</c> (protein programs): same start or same end → keep the first.
    /// <b>The subject frame is not compared</b> (R4-WP13, F640): the traceback list holds the HSPs of all six frames, and the installed tblastn 2.12.0
    /// purges a weak HSP of one strand whose (query end, subject end) or (query start, subject start) frame offsets coincide numerically with those of a
    /// better HSP of the other strand (140 planted cases of <c>tblastn_endpoint_oracle.py</c>: 36 lists differ when the frame is compared, 0 when it is
    /// not; biased-corpus case 41). The master text of <c>blast_hits.c</c> that was opened compares <c>hsp-&gt;subject.frame</c> in this function, so that
    /// comparison was added after 2.12.0; the engine follows the installed binary. The preliminary lists are per frame, so the omission only acts in the traceback.
    /// </summary>
    private static void PurgeCommonEndpoints(List<Hsp> list)
    {
        if (list.Count == 0) return;
        StableSort(list, (x, y) =>
        {
            int c = x.QStart.CompareTo(y.QStart);
            if (c != 0) return c;
            c = x.SStart.CompareTo(y.SStart);
            if (c != 0) return c;
            c = y.Score.CompareTo(x.Score);
            if (c != 0) return c;
            // s_QueryOffsetCompareHSPs tie breakers: decreasing score, then DECREASING query end, then decreasing subject end (the comment
            // of the C text says "increasing size", but `h1->query.end < h2->query.end` returns 1: the longer HSP comes first and is kept).
            c = y.QEnd.CompareTo(x.QEnd);
            return c != 0 ? c : y.SEnd.CompareTo(x.SEnd);
        });
        for (int i = 0; i < list.Count; i++)
            while (i + 1 < list.Count && list[i].QStart == list[i + 1].QStart && list[i].SStart == list[i + 1].SStart)
                list.RemoveAt(i + 1);
        StableSort(list, (x, y) =>
        {
            int c = x.QEnd.CompareTo(y.QEnd);
            if (c != 0) return c;
            c = x.SEnd.CompareTo(y.SEnd);
            if (c != 0) return c;
            c = y.Score.CompareTo(x.Score);
            if (c != 0) return c;
            c = y.QStart.CompareTo(x.QStart);
            return c != 0 ? c : y.SStart.CompareTo(x.SStart);
        });
        for (int i = 0; i < list.Count; i++)
            while (i + 1 < list.Count && list[i].QEnd == list[i + 1].QEnd && list[i].SEnd == list[i + 1].SEnd)
                list.RemoveAt(i + 1);
    }

    // BLAST sorts with glibc qsort, a merge sort: equal HSPs keep their order (the first one survives the purge).
    private static void StableSort(List<Hsp> list, Comparison<Hsp> compare)
    {
        var array = list.ToArray();
        GlibcMergeSort.Sort(array, compare);
        list.Clear();
        list.AddRange(array);
    }

    /// <summary><c>ScoreCompareHSPs</c>: score desc, subject start asc, subject end desc, query start asc, query end desc.</summary>
    public static int CompareByScore(Hsp x, Hsp y)
    {
        int c = y.Score.CompareTo(x.Score);
        if (c != 0) return c;
        c = x.SStart.CompareTo(y.SStart);
        if (c != 0) return c;
        c = y.SEnd.CompareTo(x.SEnd);
        if (c != 0) return c;
        c = x.QStart.CompareTo(y.QStart);
        return c != 0 ? c : y.QEnd.CompareTo(x.QEnd);
    }

    /// <summary>
    /// <c>Blast_TracebackFromHSPList</c> (tblastn, compositional statistics off): the preliminary HSPs of all frames are sorted by
    /// score; each HSP not contained in an earlier one (by sign of the subject frame only, as in <c>s_HSPIsContained</c>) is realigned
    /// with traceback from its gapped start with the final X-drop; common-endpoint HSPs are purged and contained HSPs removed.
    /// </summary>
    public static List<Hsp> Traceback(string query, IReadOnlyList<Hsp> preliminary, Parameters p)
        => Traceback(query, preliminary, p, out _);

    // lastTraced: the last preliminary HSP that was realigned (not contained at its turn), whether or not it survives the purge.
    // Its translated frame is the stat_length of the E-values after a tblastn traceback.
    internal static List<Hsp> Traceback(string query, IReadOnlyList<Hsp> preliminary, Parameters p, out Hsp? lastTraced)
    {
        lastTraced = null;
        byte[] q = Codes(query);
        var ordered = preliminary.ToList();
        StableSort(ordered, CompareByScore);
        var done = new List<Hsp>();
        var tree = new HspTree();
        foreach (var hsp in ordered)
        {
            if (tree.Contains(hsp.QStart, hsp.QEnd, hsp.SStart, hsp.SEnd, hsp.Score, hsp.Frame))
                continue;
            lastTraced = hsp;
            var t = GappedAlign(q, hsp.Subject, hsp.QSeed, hsp.SSeed, p.FinalXDrop, traceback: true, ext: p.GapExtend);
            t.QSeed = hsp.QSeed; t.SSeed = hsp.SSeed; t.Frame = hsp.Frame; t.Subject = hsp.Subject;
            done.Add(t);
            tree.Add(t);
        }
        PurgeCommonEndpoints(done);
        // Blast_HSPReevaluateWithAmbiguitiesGapped runs only for index >= extra_start (the HSPs cut by a non-purging
        // Blast_HSPListPurgeHSPsWithCommonEndpoints); for protein programs purge is forced, extra_start == hspcnt, so no HSP is re-evaluated.
        var kept = new List<Hsp>(done);
        StableSort(kept, CompareByScore);
        var final = new List<Hsp>();
        tree.Reset();
        foreach (var h in kept)
        {
            if (tree.Contains(h.QStart, h.QEnd, h.SStart, h.SEnd, h.Score, h.Frame))
                continue;
            final.Add(h);
            tree.Add(h);
        }
        foreach (var h in final) Tally(h, q);
        return final;
    }

    // The "Positives" of BLAST+ output: identical letters (X-X and O-O included), or a positive matrix score. The formatter's
    // table has no J, so a J pair counts only when identical, although J-I, J-L, J-M and J-V score above zero.
    private static bool IsPositive(byte q, byte s)
        => q == s || (q != BlastCompositionAdjustment.JChar && s != BlastCompositionAdjustment.JChar && Matrix[q, s] > 0);

    public static void Tally(Hsp h, byte[] q)
    {
        int qi = h.QStart, si = h.SStart, ident = 0, pos = 0, cols = 0;
        foreach (var (op, n) in h.Script!)
        {
            if (op == Sub)
            {
                for (int k = 0; k < n; k++, qi++, si++)
                {
                    cols++;
                    if (q[qi] == h.Subject[si]) ident++;
                    if (IsPositive(q[qi], h.Subject[si])) pos++;
                }
            }
            else { cols += n; if (op == Del) si += n; else qi += n; }
        }
        h.Identities = ident; h.Positives = pos; h.Columns = cols;
    }
}
