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

    /// <summary><c>RESTRICTED_ALIGNMENT_WORST_EVALUE</c>.</summary>
    public const double RestrictedAlignmentWorstEValue = 10.0;

    private const double RestrictedMultiplier = 0.68;

    private const int RestrictSize = 10;

    internal const byte OpSub = 0, OpDel = 1, OpIns = 2;
    private const int MinInt = int.MinValue / 2;
    private const byte Sub = 0, Del = 1, Ins = 2; // Del: subject residue against a gap; Ins: query residue against a gap
    private static readonly int[,] Matrix = BuildMatrix();

    private static int[,] BuildMatrix()
    {
        // the NCBI BLOSUM62 data file (the canonical EMBOSS table differs in the B / Z / X rows)
        return BlastScoringMatrix.Get(BlastScoringMatrix.DefaultName).ExtendedScores;
    }

    /// <summary>Derived cut-offs and X-drop values (raw scores).</summary>
    /// <param name="UngappedXDrop"><c>x_dropoff_init</c>: ceil(7·ln2/λ_ungapped) = 16.</param>
    /// <param name="UngappedCutoff">Ungapped HSP cut-off: min(gap trigger, Spouge cut-off for the E-value).</param>
    /// <param name="GappedXDrop">(Int4)(15·ln2/λ_gapped) = 38.</param>
    /// <param name="FinalXDrop">max((Int4)(25·ln2/λ_gapped), gapped) = 64.</param>
    /// <param name="GappedCutoff">Hit-saving <c>cutoff_score</c> (gapped HSPs below it are dropped).</param>
    /// <param name="ScoreMatrix">The 24 x 24 score matrix in <see cref="ProteinAligner.Labels"/> order the extensions use (null = BLOSUM62).</param>
    /// <param name="WordSize">The seed word length (<c>-word_size</c>, 3 by default).</param>
    /// <param name="RestrictedAlign"><c>BlastHitSavingParameters.restricted_align</c>: set by blastp when the E-value cut-off is at most
    /// <see cref="RestrictedAlignmentWorstEValue"/>; the score-only gapped extension of a subject then uses the approximate
    /// <c>s_RestrictedGappedAlign</c> as long as the best ungapped HSP scores below 0.68 of the hit-saving cut-off.</param>
    public readonly record struct Parameters(int UngappedXDrop, int UngappedCutoff, int GappedXDrop, int FinalXDrop, int GappedCutoff,
        int[,]? ScoreMatrix = null, int WordSize = BlastProteinExtension.WordSize, bool RestrictedAlign = false);

    /// <summary>
    /// <c>BlastInitialWordParametersNew/Update</c> and <c>BlastHitSavingParametersNew</c> for tblastn BLOSUM62 11/1:
    /// gap trigger (Int4)((22·ln2 + ln K)/λ) = 41, cut-off from <c>BLAST_SpougeEtoS</c> at the subject length <see cref="CutoffSubjectLength"/> (= 3, sourced: <c>BLAST_SEQSRC_MINLENGTH / CODON_LENGTH</c>),
    /// lowered by <c>BLAST_Cutoffs</c> (E 1, gap decay 0.1) when sum statistics are on. The ungapped λ, K are the
    /// query-specific block of <see cref="BlastUngappedKarlin.Compute"/> (<paramref name="ungapped"/>; null = the standard 0.3176/0.134).
    /// <paramref name="searchSpace"/> &gt; 0 (<c>-searchsp</c>) replaces the Spouge cut-off by the Karlin-Altschul one of that search space.
    /// <paramref name="minSubjectLength"/> is kept for compatibility and unused: a BLAST database search always uses <see cref="CutoffSubjectLength"/>.
    /// </summary>
    public static Parameters ComputeParameters(int queryLength, long minSubjectLength, long dbLength, double expect, bool sumStatistics,
        BlastUngappedKarlin.Block? ungapped = null, double cutoffStretch = 1.0, long cutoffSubjectLength = CutoffSubjectLength,
        int gapOpen = ProteinAligner.DefaultGapOpen, int gapExtend = ProteinAligner.DefaultGapExtend, BlastScoringMatrix? matrix = null,
        double ungappedXDropBits = UngappedXDropBits, double gappedXDropBits = GappedXDropBits, double finalXDropBits = FinalXDropBits, int wordSize = WordSize,
        long searchSpace = 0)
    {
        var u = ungapped ?? new BlastUngappedKarlin.Block(UngappedLambda, UngappedK, 0.401);
        string matrixName = matrix?.Name ?? BlastScoringMatrix.DefaultName;
        var gapped = BlastStatistics.GetProteinGappedParameters(matrixName, gapOpen, gapExtend);
        var spouge = BlastStatistics.GetProteinSpougeParameters(matrixName, gapOpen, gapExtend);
        double ln2 = Math.Log(2);
        int gapTrigger = (int)((GapTriggerBits * ln2 + u.LogK) / u.Lambda);
        int xInit = (int)Math.Ceiling(ungappedXDropBits * ln2 / u.Lambda);
        // BlastHitSavingParametersUpdate: BLAST_SpougeEtoS(e, kbp, gbp, query_length, avg_subject_length) returns the largest score whose
        // E-value still exceeds e and is used unchanged as the cut-off. The subject length handed to it is the constant CutoffSubjectLength = 3
        // (R4-WP13, F640: sourced). bsetup.c BLAST_GapAlignSetUp: min_subject_length = BlastSeqSrcGetMinSeqLen(seq_src), divided by CODON_LENGTH
        // for a translated subject, is passed to BlastHitSavingParametersNew -> BlastHitSavingParametersUpdate(avg_subject_length). For a BLAST
        // database s_SeqDbGetMinLength returns CSeqDBImpl::m_MinLength, which the constructor sets to BLAST_SEQSRC_MINLENGTH (= 10,
        // blast_seqsrc.h) because a plain makeblastdb volume stores no minimum length (CSeqDBImpl::x_GetMinLength reads the alias file: 0):
        // 10 / 3 = 3. It does not depend on the contigs. (-subject FASTA searches use s_MultiSeqGetMinLength = max(real minimum, 10) and the per-
        // subject statistics of BLAST_OneSubjectUpdateParameters; they are not modelled: 7 of the 110 biased cases differ between -db and -subject.)
        // Measured earlier: E_c(S) = Spouge(S + 1; m, n = 3, db = total / 3) reproduces the score at which a weak HSP appears as -evalue is raised.
        long n = cutoffSubjectLength;
        // -searchsp: the search space is given, the BLAST+ API then drops the Gumbel block and the cut-off comes from BLAST_Cutoffs (Karlin-Altschul, no stretch of the E-value)
        int cutoffMax = searchSpace > 0
            ? Math.Max((int)Math.Ceiling(Math.Log(gapped.K * searchSpace / Math.Max(expect, 1.0e-297)) / gapped.Lambda), 1)
            : SpougeEtoS(cutoffStretch * expect, spouge, gapped.Lambda, queryLength, n, dbLength);
        int cutoff = cutoffMax;
        if (sumStatistics)
        {
            // BLAST_Cutoffs with searchsp = MIN(avg_qlen, avg_subject_length) * avg_subject_length
            double linkSearchSpace = (double)Math.Min(queryLength, n) * n;
            double e = 1.0 * BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
            int es = (int)Math.Ceiling(Math.Log(gapped.K * linkSearchSpace / e) / gapped.Lambda);
            cutoff = Math.Min(Math.Max(es, 1), cutoff);
        }
        int gx = (int)(gappedXDropBits * ln2 / gapped.Lambda);
        int fx = Math.Max((int)(finalXDropBits * ln2 / gapped.Lambda), gx);
        return new Parameters(xInit, Math.Min(gapTrigger, cutoffMax), gx, fx, cutoff, matrix is null ? null : matrix.ExtendedScores, wordSize);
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
        /// <summary>Aligned columns with a positive BLOSUM62 score (identities included).</summary>
        public int Positives { get; set; }
        /// <summary>Alignment length in columns (matches, mismatches and gap columns).</summary>
        public int Columns { get; set; }
    }

    public static byte[] Codes(string s)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            // 0..23: ARNDCQEGHILKMFPSTWYVBZX*; 24 U, 25 O, 26 J (anything else reads as X)
            int k = ProteinAligner.Labels.IndexOf(SequenceCase.ToUpperAscii(s[i]));
            if (k < 0)
                k = SequenceCase.ToUpperAscii(s[i]) switch { 'U' => 24, 'O' => 25, 'J' => 26, _ => 22 };
            r[i] = (byte)k;
        }
        return r;
    }

    // ---------------- ungapped two-hit ----------------

    private static int ExtendLeft(int[,] matrix, byte[] q, byte[] s, int sOff, int qOff, int dropoff, out int length, int maxScore)
    {
        int n = Math.Min(sOff, qOff);
        int bestI = n + 1;
        int score = maxScore;
        for (int i = n; i >= 0; i--)
        {
            score += matrix[q[qOff - n + i], s[sOff - n + i]];
            if (score > maxScore) { maxScore = score; bestI = i; }
            if (maxScore - score >= dropoff) break;
        }
        length = n - bestI + 1;
        return maxScore;
    }

    private static int ExtendRight(int[,] matrix, byte[] q, byte[] s, int sOff, int qOff, int dropoff, out int length, int maxScore, out int sLast)
    {
        int n = Math.Min(s.Length - sOff, q.Length - qOff);
        int bestI = -1, score = maxScore, i;
        for (i = 0; i < n; i++)
        {
            score += matrix[q[qOff + i], s[sOff + i]];
            if (score > maxScore) { maxScore = score; bestI = i; }
            if (score <= 0 || maxScore - score >= dropoff) break;
        }
        length = bestI + 1;
        sLast = sOff + i;
        return maxScore;
    }

    private static int ExtendTwoHit(int[,] matrix, int wordSize, byte[] q, byte[] s, int sLeftOff, int sRightOff, int qRightOff, int dropoff,
        out int hspQ, out int hspS, out int hspLen, out bool rightExtend, out int sLastOff)
    {
        int leftScore = 0, rightScore = 0, rightD = 0, score = 0;
        for (int i = 0; i < wordSize; i++)
        {
            score += matrix[q[qRightOff + i], s[sRightOff + i]];
            if (score > leftScore) { leftScore = score; rightD = i + 1; }
        }
        qRightOff += rightD;
        sRightOff += rightD;
        rightExtend = false;
        sLastOff = sRightOff;
        leftScore = ExtendLeft(matrix, q, s, sRightOff - 1, qRightOff - 1, dropoff, out int leftD, 0);
        int rd = 0;
        if (leftD >= sRightOff - sLeftOff)
        {
            rightExtend = true;
            rightScore = ExtendRight(matrix, q, s, sRightOff, qRightOff, dropoff, out rd, leftScore, out sLastOff);
        }
        hspQ = qRightOff - leftD;
        hspS = sRightOff - leftD;
        hspLen = leftD + rd;
        return Math.Max(leftScore, rightScore);
    }

    // s_BlastAaExtendOneHit: the single-hit extension (-window_size 0): best-scoring prefix of the word, then left and right X-drop extension.
    private static int ExtendOneHit(int[,] matrix, int wordSize, byte[] q, byte[] s, int sOff, int qOff, int dropoff,
        out int hspQ, out int hspS, out int hspLen, out int sLastOff)
    {
        int score = 0, sum = 0;
        int qLeftOff = qOff, qRightOff = qOff + wordSize, qBestLeftOff = qOff;
        for (int i = 0; i < wordSize; i++)
        {
            sum += matrix[q[qOff + i], s[sOff + i]];
            if (sum > score)
            {
                score = sum;
                qBestLeftOff = qLeftOff;
                qRightOff = qOff + i;
            }
            else if (sum <= 0)
            {
                sum = 0;
                qLeftOff = qOff + i + 1;
            }
        }
        int initHitWidth = qRightOff - qLeftOff + 1;
        qLeftOff = qBestLeftOff;
        int sLeftOff = qLeftOff + (sOff - qOff);
        int sRightOff = qRightOff + (sOff - qOff);
        int leftScore = ExtendLeft(matrix, q, s, sLeftOff - 1, qLeftOff - 1, dropoff, out int leftDisp, score);
        int total = ExtendRight(matrix, q, s, sRightOff + 1, qRightOff + 1, dropoff, out int rightDisp, leftScore, out sLastOff);
        hspQ = qLeftOff - leftDisp;
        hspS = sLeftOff - leftDisp;
        hspLen = leftDisp + rightDisp + initHitWidth;
        return total;
    }

    private readonly record struct InitHsp(int QStart, int SStart, int Length, int Score, int QHit, int SHit);

    private static List<InitHsp> TwoHitScan(int[,] matrix, int wordSize, byte[] q, byte[] s, IEnumerable<(int S, int Q)> wordHits, int window, int xdrop, int cutoff)
    {
        int size = 1;
        while (size < q.Length + window) size <<= 1;
        int mask = size - 1;
        var last = new int[size];
        var flag = new bool[size];
        // window 0 is the one-hit mode: last_hit is the first subject offset that may still start an extension (0 initially)
        if (window > 0) Array.Fill(last, -window);
        var result = new List<InitHsp>();
        foreach (var (sOff, qOff) in wordHits)
        {
            int d = (qOff - sOff) & mask;
            if (window == 0)
            {
                if (sOff - last[d] < 0) continue;
                int sc1 = ExtendOneHit(matrix, wordSize, q, s, sOff, qOff, xdrop, out int hq1, out int hs1, out int hl1, out int sLast1);
                if (sc1 >= cutoff)
                    result.Add(new InitHsp(hq1, hs1, hl1, sc1, qOff, sOff));
                last[d] = sLast1 - (wordSize - 1);
                continue;
            }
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
                int score = ExtendTwoHit(matrix, wordSize, q, s, lastHit + wordSize, sOff, qOff, xdrop,
                    out int hq, out int hs, out int hl, out bool right, out int sLast);
                if (score >= cutoff)
                    result.Add(new InitHsp(hq, hs, hl, score, qOff, sOff));
                if (right) { flag[d] = true; last[d] = sLast - (wordSize - 1); }
                else last[d] = sOff;
            }
        }
        // score_compare_match: score desc, s_start asc, length desc, q_start asc
        StableSort(result, (a, b) =>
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

    private static int StartForGappedAlignment(int[,] matrix, byte[] q, byte[] s, int qStart, int qLength, int sStart, int sLength)
    {
        if (qLength <= HspMaxWindow)
            return qStart + qLength / 2;
        int hspEnd = qStart + HspMaxWindow;
        int score = 0;
        for (int i = qStart, j = sStart; i < hspEnd; i++, j++)
            score += matrix[q[i], s[j]];
        int maxScore = score, maxOffset = hspEnd - 1;
        hspEnd = qStart + Math.Min(qLength, sLength);
        for (int i = qStart + HspMaxWindow; i < hspEnd; i++)
        {
            int j = sStart + (i - qStart);
            score -= matrix[q[i - HspMaxWindow], s[j - HspMaxWindow]];
            score += matrix[q[i], s[j]];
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
    internal static int AlignEx(Func<int, int> a, Func<int, int> b, int M, int N, int xdrop, int gapOpen, int gapExtend,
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

    /// <summary>
    /// <c>s_RestrictedGappedAlign</c> (Cameron, Williams, Cannane 2004): score-only X-drop extension in which a gap may only start at query / subject
    /// offsets that are multiples of 10 from the anchor. The approximate score is never above the exact one.
    /// </summary>
    private static int RestrictedAlignEx(Func<int, int> a, Func<int, int> b, int M, int N, int xdrop, int gapOpen, int gapExtend,
        out int aOffset, out int bOffset, int[,]? scoreMatrix)
    {
        var matrix = scoreMatrix ?? Matrix;
        aOffset = 0; bOffset = 0;
        int gapOpenExtend = gapOpen + gapExtend;
        if (xdrop < gapOpenExtend) xdrop = gapOpenExtend;
        if (N <= 0 || M <= 0) return 0;
        int extra = gapExtend > 0 ? xdrop / gapExtend + 3 : N + 3;
        var dp = new Dp[N + extra + 10 + RestrictSize];

        int score = -gapOpenExtend;
        dp[0].Best = 0;
        dp[0].BestGap = -gapOpenExtend;
        int i;
        for (i = 1; i <= N; i++)
        {
            if (score < -xdrop) break;
            dp[i].Best = score;
            dp[i].BestGap = score - gapOpenExtend;
            score -= gapExtend;
        }
        int bSize = i, bestScore = 0, firstB = 0, bGap = 0;

        for (int aIndex = 1; aIndex <= M; aIndex++)
        {
            int aCode = a(aIndex);
            score = MinInt;
            int scoreGapRow = MinInt;
            int lastB = firstB;
            if (aIndex % RestrictSize != 0)
            {
                for (int bIndex = firstB; bIndex < bSize; bIndex++)
                {
                    int nextScore = dp[bIndex].Best + (bIndex < N ? matrix[aCode, b(bIndex)] : -16384);
                    if (bIndex != bGap)
                    {
                        if (bestScore - score > xdrop)
                        {
                            dp[bIndex].Best = MinInt;
                            if (bIndex == firstB) firstB++;
                        }
                        else
                        {
                            lastB = bIndex;
                            if (score > bestScore) { bestScore = score; aOffset = aIndex; bOffset = bIndex; }
                            dp[bIndex].Best = score;
                        }
                    }
                    else
                    {
                        bGap += RestrictSize;
                        int scoreGapCol = dp[bIndex].BestGap;
                        if (score < scoreGapCol) score = scoreGapCol;
                        if (bestScore - score > xdrop)
                        {
                            dp[bIndex].Best = MinInt;
                            if (bIndex == firstB) firstB++;
                        }
                        else
                        {
                            lastB = bIndex;
                            if (score > bestScore) { bestScore = score; aOffset = aIndex; bOffset = bIndex; }
                            scoreGapCol -= gapExtend;
                            dp[bIndex].BestGap = Math.Max(score - gapOpenExtend, scoreGapCol);
                            dp[bIndex].Best = score;
                        }
                    }
                    score = nextScore;
                }
                scoreGapRow = score;
            }
            else
            {
                for (int bIndex = firstB; bIndex < bSize; bIndex++)
                {
                    int nextScore = dp[bIndex].Best + (bIndex < N ? matrix[aCode, b(bIndex)] : -16384);
                    if (bIndex != bGap)
                    {
                        if (score < scoreGapRow) score = scoreGapRow;
                        if (bestScore - score > xdrop)
                        {
                            dp[bIndex].Best = MinInt;
                            if (bIndex == firstB) firstB++;
                        }
                        else
                        {
                            lastB = bIndex;
                            if (score > bestScore) { bestScore = score; aOffset = aIndex; bOffset = bIndex; }
                            scoreGapRow -= gapExtend;
                            scoreGapRow = Math.Max(score - gapOpenExtend, scoreGapRow);
                            dp[bIndex].Best = score;
                        }
                    }
                    else
                    {
                        bGap += RestrictSize;
                        int scoreGapCol = dp[bIndex].BestGap;
                        if (score < scoreGapCol) score = scoreGapCol;
                        if (score < scoreGapRow) score = scoreGapRow;
                        if (bestScore - score > xdrop)
                        {
                            dp[bIndex].Best = MinInt;
                            if (bIndex == firstB) firstB++;
                        }
                        else
                        {
                            lastB = bIndex;
                            if (score > bestScore) { bestScore = score; aOffset = aIndex; bOffset = bIndex; }
                            scoreGapRow -= gapExtend;
                            scoreGapCol -= gapExtend;
                            dp[bIndex].BestGap = Math.Max(score - gapOpenExtend, scoreGapCol);
                            scoreGapRow = Math.Max(score - gapOpenExtend, scoreGapRow);
                            dp[bIndex].Best = score;
                        }
                    }
                    score = nextScore;
                }
            }

            if (firstB == bSize) break;
            int rem = firstB % RestrictSize;
            bGap = firstB;
            if (rem > 0) bGap += RestrictSize - rem;

            if (lastB < bSize - 1)
                bSize = lastB + 1;
            else
            {
                while (scoreGapRow >= bestScore - xdrop && bSize <= N)
                {
                    dp[bSize].Best = scoreGapRow;
                    dp[bSize].BestGap = scoreGapRow - gapOpenExtend;
                    scoreGapRow -= gapExtend;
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
        return bestScore;
    }

    // ---------------- preliminary gapped stage ----------------

    /// <summary>
    /// One translated frame: two-hit ungapped extension, then (<c>BLAST_GetGappedScore</c>) gapped score-only extension of every
    /// ungapped HSP that is not contained in an earlier gapped HSP; kept when the score reaches <see cref="Parameters.GappedCutoff"/>.
    /// Word hits must be in subject-scan order (subject offset ascending, then query offset ascending).
    /// </summary>
    public static List<Hsp> PreliminaryFrame(string query, string subject, int frame, IEnumerable<(int S, int Q)> wordHits, int window, Parameters p,
        int gapOpen = ProteinAligner.DefaultGapOpen, int gapExtend = ProteinAligner.DefaultGapExtend)
    {
        byte[] q = Codes(query), s = Codes(subject);
        var matrix = p.ScoreMatrix ?? Matrix;
        var init = TwoHitScan(matrix, p.WordSize, q, s, wordHits, window, p.UngappedXDrop, p.UngappedCutoff);
        var list = new List<Hsp>();
        var tree = new HspTree();
        // BLAST_GetGappedScore: the approximate alignment is chosen per subject from the first (best) ungapped HSP, and abandoned for good
        // (all gapped HSPs recomputed exactly) when one restricted score lands in [0.68 * cutoff, cutoff).
        bool restricted = p.RestrictedAlign && init.Count > 0 && init[0].Score < (int)(RestrictedMultiplier * p.GappedCutoff);
        int index = 0;
        while (index < init.Count)
        {
            var ih = init[index++];
            // BlastIntervalTreeContainsHSP on the ungapped extent, ungapped score.
            if (tree.Contains(ih.QStart, ih.QStart + ih.Length, ih.SStart, ih.SStart + ih.Length, ih.Score, frame))
                continue;
            int qOff = StartForGappedAlignment(matrix, q, s, ih.QStart, ih.Length, ih.SStart, ih.Length);
            int sOff = ih.SHit + (qOff - ih.QHit);
            var h = GappedAlign(q, s, qOff, sOff, p.GappedXDrop, traceback: false, p.ScoreMatrix, gapOpen, gapExtend, restricted);
            if (restricted && h.Score < p.GappedCutoff && h.Score >= (int)(RestrictedMultiplier * p.GappedCutoff))
            {
                restricted = false;
                list.Clear();
                tree.Reset();
                index = 0;
                continue;
            }
            if (h.Score < p.GappedCutoff) continue;
            h.QSeed = qOff; h.SSeed = sOff; h.Frame = frame; h.Subject = s;
            list.Add(h);
            tree.Add(h);
        }
        PurgeCommonEndpoints(list);
        return list;
    }

    /// <summary>
    /// The HSPs of an ungapped search (<c>blastp -ungapped</c>): the saved initial hits of the two-hit (or one-hit) scan, each ungapped
    /// extent being one HSP (<c>BLAST_GetUngappedHSPList</c>), sorted by <see cref="CompareByScore"/>. There is no containment test, no gapped
    /// extension and no purge of common end points in this mode. <see cref="Parameters.UngappedCutoff"/> is the saving cut-off.
    /// </summary>
    public static List<Hsp> UngappedHsps(string query, string subject, int frame, IEnumerable<(int S, int Q)> wordHits, int window, Parameters p)
    {
        byte[] q = Codes(query), s = Codes(subject);
        var matrix = p.ScoreMatrix ?? Matrix;
        var init = TwoHitScan(matrix, p.WordSize, q, s, wordHits, window, p.UngappedXDrop, p.UngappedCutoff);
        var list = new List<Hsp>();
        foreach (var ih in init)
        {
            list.Add(new Hsp
            {
                Score = ih.Score,
                QStart = ih.QStart,
                QEnd = ih.QStart + ih.Length,
                SStart = ih.SStart,
                SEnd = ih.SStart + ih.Length,
                QSeed = ih.QHit,
                SSeed = ih.SHit,
                Frame = frame,
                Subject = s,
                Script = [(Sub, ih.Length)],
            });
        }
        StableSort(list, CompareByScore);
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
        int[,]? scoreMatrix = null, int open = ProteinAligner.DefaultGapOpen, int ext = ProteinAligner.DefaultGapExtend, bool restricted = false)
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
            scoreLeft = restricted
                ? RestrictedAlignEx(i => q[qOff - (i - 1)], k => s[sOff - k], ql, sl, xdrop, open, ext, out privQ, out privS, scoreMatrix)
                : AlignEx(i => q[qOff - (i - 1)], k => s[sOff - k], ql, sl, xdrop, open, ext, false, out privQ, out privS, out _, scoreMatrix);
            qStart = ql - privQ;
            sStart = sl - privS;
            bool foundEnd = false;
            qStop = sStop = 0;
            if (ql < qLen && sl < sLen)
            {
                foundEnd = true;
                int rq, rs;
                scoreRight = restricted
                    ? RestrictedAlignEx(i => q[qOff + i], k => s[sOff + 1 + k], qLen - ql, sLen - sl, xdrop, open, ext, out rq, out rs, scoreMatrix)
                    : AlignEx(i => q[qOff + i], k => s[sOff + 1 + k], qLen - ql, sLen - sl, xdrop, open, ext, false, out rq, out rs, out _, scoreMatrix);
                qStop = rq + qOff + 1;
                sStop = rs + sOff + 1;
            }
            if (!foundEnd) { qStop = qOff; sStop = sOff; }
            h.Score = scoreLeft + scoreRight;
            h.QStart = qStart; h.SStart = sStart; h.QEnd = qStop; h.SEnd = sStop;
            return h;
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

    /// <summary>
    /// The forward X-drop extension with traceback of <c>s_SWFindFinalEndsUsingXdrop</c> (<c>ALIGN_EX</c> from the start of a Smith-Waterman alignment): the
    /// first <paramref name="m"/> residues of <paramref name="q"/> from <paramref name="qStart"/> against the first <paramref name="n"/> of <paramref name="s"/>
    /// from <paramref name="sStart"/>, all as NCBIstdaa codes. Returns the score and the residues consumed; the script is in alignment order.
    /// </summary>
    internal static int AlignForward(int[,] matrix, byte[] q, int qStart, int m, byte[] s, int sStart, int n, int xdrop, int open, int ext,
        out int qExtent, out int sExtent, out List<(byte Op, int Count)> script)
    {
        int score = AlignEx(i => q[qStart + i - 1], k => s[sStart + k], m, n, xdrop, open, ext, true, out qExtent, out sExtent, out var ops, matrix);
        script = [];
        if (ops is not null)
        {
            for (int i = ops.Count - 1; i >= 0; i--)
            {
                if (script.Count > 0 && script[^1].Op == ops[i])
                    script[^1] = (ops[i], script[^1].Count + 1);
                else
                    script.Add((ops[i], 1));
            }
        }

        return score;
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
    /// <summary>
    /// The sort of the C library <c>qsort</c> the BLAST code calls (glibc's merge sort): elements that compare equal keep their order
    /// (<see cref="List{T}.Sort(Comparison{T})"/> is an unstable introsort: two HSPs of equal score and extent but different gapped
    /// starts, which the common-endpoint purge keeps one of, would be exchanged).
    /// </summary>
    internal static void StableSort<T>(List<T> list, Comparison<T> comparison)
    {
        var items = list.ToArray();
        var order = new int[items.Length];
        for (int i = 0; i < order.Length; i++) order[i] = i;
        Array.Sort(order, (a, b) =>
        {
            int c = comparison(items[a], items[b]);
            return c != 0 ? c : a.CompareTo(b);
        });
        for (int i = 0; i < order.Length; i++) list[i] = items[order[i]];
    }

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
    /// <param name="query">The (possibly masked) query the alignments are computed on.</param>
    /// <param name="preliminary">The preliminary HSPs.</param>
    /// <param name="p">The derived parameters.</param>
    /// <param name="gapOpen">Gap-open cost.</param>
    /// <param name="gapExtend">Gap-extension cost.</param>
    /// <param name="unmaskedQuery">The query before hard masking (<c>sequence_nomask</c>): identities and positives are counted on it (null = <paramref name="query"/>).</param>
    public static List<Hsp> Traceback(string query, IReadOnlyList<Hsp> preliminary, Parameters p,
        int gapOpen = ProteinAligner.DefaultGapOpen, int gapExtend = ProteinAligner.DefaultGapExtend, string? unmaskedQuery = null)
    {
        byte[] q = Codes(query);
        var ordered = preliminary.ToList();
        StableSort(ordered, CompareByScore);
        var done = new List<Hsp>();
        var tree = new HspTree();
        foreach (var hsp in ordered)
        {
            if (tree.Contains(hsp.QStart, hsp.QEnd, hsp.SStart, hsp.SEnd, hsp.Score, hsp.Frame))
                continue;
            var t = GappedAlign(q, hsp.Subject, hsp.QSeed, hsp.SSeed, p.FinalXDrop, traceback: true, p.ScoreMatrix, gapOpen, gapExtend);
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
        byte[] qCount = unmaskedQuery is null ? q : Codes(unmaskedQuery);
        foreach (var h in final) Tally(h, qCount, p.ScoreMatrix);
        return final;
    }

    public static void Tally(Hsp h, byte[] q, int[,]? scoreMatrix = null)
    {
        (h.Identities, h.Positives, h.Columns) = Count(h.Script!, h.QStart, h.SStart, q, h.Subject, scoreMatrix);
    }

    /// <summary>
    /// The counts of a hit whose alignment runs past the end of the sequence the report shows for the subject (the formatter of the XML report compares the two rows of the report as strings, character by character). The subject row is the
    /// residues of that sequence from the start of the aligned range, one per column of the alignment that has no gap of the subject, and gaps behind the end of the sequence; the identities are the columns where the two rows are equal
    /// (so a column behind the end where the query has a gap as well counts as an identity and a positive), the positives add the columns whose pair scores above zero.
    /// </summary>
    public static (int Identities, int Positives, int Columns) CountContiguous(IEnumerable<(byte Op, int Count)> script, int qStart, int sStart, byte[] q, byte[] s, int[,]? scoreMatrix = null)
    {
        var matrix = scoreMatrix ?? Matrix;
        int qi = qStart, si = sStart, column = 0, ident = 0, pos = 0;
        foreach (var (op, n) in script)
        {
            for (int k = 0; k < n; k++, column++)
            {
                bool queryColumn = op != Del;
                bool subjectColumn = op != Ins;
                bool queryHas = queryColumn && qi < q.Length;
                bool subjectHas = subjectColumn && si < s.Length;
                if (queryHas && subjectHas)
                {
                    if (q[qi] == s[si]) { ident++; pos++; }
                    else if (q[qi] is not (24 or 25) && s[si] is not (24 or 25) && matrix[q[qi], s[si]] > 0) pos++;
                }
                else if (!queryColumn && !subjectHas)
                {
                    // a gap of the query against a gap of the report row: the two rows are equal there
                    ident++;
                    pos++;
                }

                if (queryColumn)
                    qi++;
                if (subjectColumn)
                    si++;
            }
        }

        return (ident, pos, column);
    }

    /// <summary>
    /// The identities, positives and columns of an alignment (<c>Blast_HSPGetNumIdentitiesAndPositives</c>) counted on the residues <paramref name="q"/> and <paramref name="s"/>; a subject position behind the end of
    /// <paramref name="s"/> counts as a column only (a report whose alignment runs past the end of the sequence it shows is counted by <see cref="CountContiguous"/>).
    /// </summary>
    public static (int Identities, int Positives, int Columns) Count(IEnumerable<(byte Op, int Count)> script, int qStart, int sStart, byte[] q, byte[] s, int[,]? scoreMatrix = null)
    {
        var matrix = scoreMatrix ?? Matrix;
        int qi = qStart, si = sStart, ident = 0, pos = 0, cols = 0;
        foreach (var (op, n) in script)
        {
            if (op == Sub)
            {
                for (int k = 0; k < n; k++, qi++, si++)
                {
                    cols++;
                    if (qi >= q.Length || si >= s.Length)
                        continue;
                    // Blast_HSPGetNumIdentitiesAndPositives: positives = identities (whatever their score, X:X is -1) + non-identical pairs with a positive score
                    // The XML report does not score the selenocysteine (U, 24) and pyrrolysine (O, 25) rows of the matrix: U against C is not a positive
                    byte residue = s[si];
                    if (q[qi] == residue) { ident++; pos++; }
                    else if (q[qi] is not (24 or 25) && residue is not (24 or 25) && matrix[q[qi], residue] > 0) pos++;
                }
            }
            else { cols += n; if (op == Del) si += n; else qi += n; }
        }

        return (ident, pos, cols);
    }
}
