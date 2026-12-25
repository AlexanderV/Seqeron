namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The tblastn traceback under composition-based statistics: a port of <c>blast_kappa.c</c> (<c>Blast_RedoAlignmentCore_MT</c> for one subject,
/// <c>s_ResultHspToDistinctAlign</c>, <c>s_SequenceGetTranslatedRange</c>, <c>s_RedoOneAlignment</c>, <c>s_HitlistReapContained</c>,
/// <c>s_HitlistEvaluateAndPurge</c>, <c>s_HSPListNormalizeScores</c>) and <c>redo_alignment.c</c> (<c>Blast_RedoOneMatch</c>, windows of
/// <c>kWindowBorder</c> = 200 residues, <c>s_IsContained</c>, <c>s_WithDistinctEnds</c>, <c>s_preliminaryTestNearIdentical</c>).
/// Every preliminary HSP is realigned from its gapped start with the composition-adjusted matrix (scaled by 32, gap costs scaled) on the
/// SEG-filtered subject window, replacing the plain traceback of <see cref="BlastProteinExtension.Traceback"/>.
/// <see cref="RedoOneProteinMatch"/> is the blastp variant (whole subject).
/// </summary>
public static partial class BlastCompositionRedo
{
    /// <summary><c>SCALING_FACTOR</c> of kappa.</summary>
    public const int ScalingFactor = 32;

    private const int WindowBorder = 200;
    private const double NearIdenticalBitsPerPosition = 1.74;
    private const double KappaBitTolerance = 2.0;
    private const int MinimumLengthNearIdentical = 50;

    /// <summary>Settings of one redo run.</summary>
    /// <param name="Mode">tblastn <c>-comp_based_stats</c> (1, 2 or 3).</param>
    /// <param name="GappedLambda">Unscaled gapped λ (BLOSUM62 11/1: 0.267).</param>
    /// <param name="CutoffScoreMin">Hit-saving <c>cutoff_score_min</c> (unscaled), used when <paramref name="SumStatistics"/> is on; otherwise the cut-off is 1.</param>
    /// <param name="SumStatistics"><c>do_sum_stats</c>.</param>
    public readonly record struct Settings(BlastCompositionAdjustment.Mode Mode, double GappedLambda, int CutoffScoreMin, bool SumStatistics)
    {
        /// <summary>
        /// SEG variant of the subject filter. The default keeps every segment of a left trim; <see cref="SegCompatibility.BlastPlus"/>
        /// drops the ones that the BLAST+ binary loses.
        /// </summary>
        public SegCompatibility SegCompatibility { get; init; }
    }

    /// <summary>One alignment realigned with the adjusted matrix (absolute 0-based coordinates in the translated frame, exclusive ends).</summary>
    public sealed class Aligned
    {
        public BlastProteinExtension.Hsp Hsp { get; set; } = null!;
        public int Frame { get; set; }
        public int ScaledScore { get; set; }
        public BlastCompositionAdjustment.Rule Rule { get; set; }
    }

    private sealed class Align
    {
        public int Score, QStart, QEnd, SStart, SEnd, Frame;
        public BlastProteinExtension.Hsp? Source;     // the preliminary HSP (gapped start)
        public BlastProteinExtension.Hsp? Result;     // the realigned HSP (traceback)
        public BlastCompositionAdjustment.Rule Rule;
    }

    private sealed class Window
    {
        public int Begin, End, Frame;
        public List<Align> Aligns = [];
    }

    /// <summary>
    /// <c>Blast_RedoOneMatch</c> for all preliminary HSPs of one subject. Returns the realigned HSPs (scaled scores) after the in-window
    /// duplicate removal, i.e. the list that <c>s_HSPListFromDistinctAlignments</c> receives.
    /// </summary>
    public static List<Aligned> RedoOneMatch(string query, IReadOnlyList<BlastProteinExtension.Hsp> prelim,
        IReadOnlyDictionary<int, string> frameProteins, Settings settings)
        => RedoCore(query, prelim, frameProteins, settings, translated: true);

    /// <summary>
    /// <c>Blast_RedoOneMatch</c> for a protein (blastp) subject: one window over the whole subject
    /// (<c>s_WindowsFromProteinAligns</c>), the preliminary HSPs in their incoming (score) order, the composition of the whole
    /// (SEG-filtered when biased) subject, and one matrix adjustment per subject unless the near-identity status changes
    /// (<c>redo_alignment.c</c>). The preliminary HSPs must carry frame 0.
    /// </summary>
    public static List<Aligned> RedoOneProteinMatch(string query, string subject,
        IReadOnlyList<BlastProteinExtension.Hsp> prelim, Settings settings)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(subject);
        ArgumentNullException.ThrowIfNull(prelim);
        return RedoCore(query, prelim, new Dictionary<int, string> { [0] = subject }, settings, translated: false);
    }

    private static List<Aligned> RedoCore(string query, IReadOnlyList<BlastProteinExtension.Hsp> prelim,
        IReadOnlyDictionary<int, string> frameProteins, Settings settings, bool translated)
    {
        var results = new List<Align>();
        if (prelim.Count == 0) return [];
        byte[] queryData = BlastCompositionAdjustment.Encode(query);
        for (int i = 0; i < queryData.Length; i++)
            if (queryData[i] == BlastCompositionAdjustment.Selenocysteine) queryData[i] = BlastCompositionAdjustment.CChar;
        var queryComposition = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(query));
        ulong[] queryWords = CreateWordArray(queryData);
        var info = BlastCompositionAdjustment.CreateMatrixInfo(ScalingFactor);
        var workspace = new BlastCompositionAdjustment.Workspace();
        var matrix = new int[BlastCompositionAdjustment.AlphabetSize, BlastCompositionAdjustment.AlphabetSize];
        double lambdaScaled = settings.GappedLambda / ScalingFactor;
        int open = (int)Math.Round(ProteinAligner.DefaultGapOpen * (double)ScalingFactor, MidpointRounding.AwayFromZero);
        int ext = (int)Math.Round(ProteinAligner.DefaultGapExtend * (double)ScalingFactor, MidpointRounding.AwayFromZero);
        int xdrop = (int)Math.Max(BlastProteinExtension.FinalXDropBits * Math.Log(2) / lambdaScaled, 0);
        int cutoffS = settings.SumStatistics ? settings.CutoffScoreMin * ScalingFactor : 1;
        int qLen = query.Length;

        var encoded = new Dictionary<int, byte[]>();
        byte[] Frame(int frame)
        {
            if (!encoded.TryGetValue(frame, out var e)) encoded[frame] = e = BlastCompositionAdjustment.Encode(frameProteins[frame]);
            return e;
        }

        // s_ResultHspToDistinctAlign + s_WindowsFromTranslatedAligns
        var windows = new List<Window>();
        foreach (var h in prelim)
        {
            int frameLength = frameProteins[h.Frame].Length;
            var a = new Align
            {
                Score = h.Score * ScalingFactor, QStart = h.QStart, QEnd = h.QEnd, SStart = h.SStart, SEnd = h.SEnd, Frame = h.Frame, Source = h,
            };
            var w = new Window
            {
                Begin = translated ? Math.Max(0, a.SStart - WindowBorder) : 0,
                End = translated ? Math.Min(frameLength, a.SEnd + WindowBorder) : frameLength,
                Frame = h.Frame,
            };
            w.Aligns.Add(a);
            windows.Add(w);
        }
        windows = [.. windows.OrderBy(w => w.Frame).ThenBy(w => w.Begin).ThenBy(w => w.End)];
        var joined = new List<Window>();
        for (int k = 0; k < windows.Count; k++)
        {
            var w = windows[k];
            var next = k + 1 < windows.Count ? windows[k + 1] : null;
            if (next != null && w.Frame == next.Frame && w.End >= next.Begin)
            {
                // s_WindowInfoJoin(nextWindow, &windows[k]): the joined window keeps the next window's place; the earlier alignments follow
                next.Begin = Math.Min(next.Begin, w.Begin);
                next.End = Math.Max(next.End, w.End);
                next.Aligns.AddRange(w.Aligns);
            }
            else joined.Add(w);
        }
        if (translated) foreach (var w in joined) w.Aligns.Sort(CompareAlign);
        else
        {
            // s_WindowsFromProteinAligns keeps the incoming alignment order.
            joined = [new Window { Begin = 0, End = frameProteins[0].Length, Frame = 0, Aligns = [.. windows.SelectMany(w => w.Aligns)] }];
        }
        joined = [.. joined.OrderBy(w => w.Begin).ThenBy(w => w.End).ThenBy(w => w.Frame)];

        foreach (var window in joined)
        {
            byte[] frameAll = Frame(window.Frame);
            byte[]? subject = null;
            bool subjectMaybeBiased = true;
            bool nearIdentical = true, oldNearIdentical = false;
            int numAdjustments = 0;
            int hspIndex = 0;
            BlastCompositionAdjustment.Rule rule = default;
            foreach (var inAlign in window.Aligns)
            {
                if (hspIndex == 0 || subjectMaybeBiased)
                    nearIdentical = PreliminaryTestNearIdentical(inAlign, qLen, settings.GappedLambda);
                if (hspIndex == 0 || (subjectMaybeBiased && nearIdentical != oldNearIdentical))
                {
                    subject = new byte[window.End - window.Begin];
                    Array.Copy(frameAll, window.Begin, subject, 0, subject.Length);
                    if (subjectMaybeBiased && !(nearIdentical && TestNearIdentical(subject, window.Begin, queryData, queryWords, window.Aligns[0])))
                        subjectMaybeBiased = BlastSeg.MaskSequence(subject, 0, subject.Length, settings.SegCompatibility);
                }
                if (!IsContained(inAlign, results, lambdaScaled))
                {
                    int failed = 0;
                    if (translated || hspIndex == 0 || nearIdentical != oldNearIdentical)
                    {
                        var (left, right) = translated
                            ? BlastCompositionAdjustment.GetCompositionRange(subject!, subject!.Length,
                                inAlign.SStart - window.Begin, inAlign.SEnd - window.Begin)
                            : (0, subject!.Length);
                        var subjectComposition = BlastCompositionAdjustment.ReadComposition(subject.AsSpan(left, right - left));
                        failed = BlastCompositionAdjustment.AdjustScores(matrix, queryComposition, qLen, subjectComposition, subject.Length,
                            info, settings.Mode, BlastCompositionAdjustment.ReMatrixAdjustmentPseudocounts, workspace, out rule, out _);
                        numAdjustments++;
                    }
                    if (failed == 0)
                    {
                        var h = BlastProteinExtension.GappedAlign(queryData, subject!, inAlign.Source!.QSeed, inAlign.Source.SSeed - window.Begin, xdrop,
                            traceback: true, matrix, open, ext);
                        if (h.Script != null && h.Score >= cutoffS)
                        {
                            var n = new Align
                            {
                                Score = h.Score, QStart = h.QStart, QEnd = h.QEnd, SStart = h.SStart + window.Begin, SEnd = h.SEnd + window.Begin,
                                Frame = window.Frame, Rule = rule, Source = inAlign.Source,
                            };
                            h.SStart = n.SStart; h.SEnd = n.SEnd; h.Frame = window.Frame; h.Subject = inAlign.Source.Subject;
                            n.Result = h;
                            WithDistinctEnds(n, results, numAdjustments == 1);
                        }
                    }
                }
                oldNearIdentical = nearIdentical;
                hspIndex++;
            }
        }
        return [.. results.Select(r => new Aligned { Hsp = r.Result!, Frame = r.Frame, ScaledScore = r.Score, Rule = r.Rule })];
    }

    // s_AlignmentCmp: score desc, match start asc, match end desc, query start asc, query end desc
    private static int CompareAlign(Align a, Align b)
    {
        int c = b.Score.CompareTo(a.Score);
        if (c != 0) return c;
        c = a.SStart.CompareTo(b.SStart);
        if (c != 0) return c;
        c = b.SEnd.CompareTo(a.SEnd);
        if (c != 0) return c;
        c = a.QStart.CompareTo(b.QStart);
        return c != 0 ? c : b.QEnd.CompareTo(a.QEnd);
    }

    private static bool Contained(int a, int b, int c, int d, int e, int f) => a <= c && b >= c && d <= f && e >= f;

    // s_IsContained: a previously computed alignment of the same strand contains both end points and scores at least 2 bits more
    private static bool IsContained(Align inAlign, List<Align> alignments, double lambda)
    {
        double scoreThreshold = inAlign.Score + KappaBitTolerance * Math.Log(2) / lambda;
        foreach (var a in alignments)
        {
            if (Math.Sign(inAlign.Frame) == Math.Sign(a.Frame)
                && Contained(a.QStart, a.QEnd, inAlign.QStart, a.SStart, a.SEnd, inAlign.SStart)
                && Contained(a.QStart, a.QEnd, inAlign.QEnd, a.SStart, a.SEnd, inAlign.SEnd)
                && scoreThreshold <= a.Score)
                return true;
        }
        return false;
    }

    private static bool IsSameEndPoint(Align n, Align a)
        => (a.QStart == n.QStart && a.SStart == n.SStart) || (a.QEnd == n.QEnd && a.SEnd == n.SEnd);

    private static bool IsSimilarEndPoint(Align n, Align a)
    {
        bool startContained = Contained(a.QStart, a.QEnd, n.QStart, a.SStart, a.SEnd, n.SStart);
        bool endContained = Contained(a.QStart, a.QEnd, n.QEnd, a.SStart, a.SEnd, n.SEnd);
        return (startContained && n.QStart - n.SStart == a.QStart - a.SStart) || (endContained && n.QEnd - n.SEnd == a.QEnd - a.SEnd);
    }

    // s_WithDistinctEnds: the new alignment replaces every alignment of its frame that shares an end with it, unless one of those
    // (or, if the adjustments differ, one that contains an end point on the same diagonal) scores at least as much
    private static void WithDistinctEnds(Align n, List<Align> old, bool isSameAdjustment)
    {
        foreach (var a in old)
        {
            if (a.Frame == n.Frame && ((isSameAdjustment && IsSameEndPoint(n, a)) || (!isSameAdjustment && IsSimilarEndPoint(n, a)))
                && n.Score <= a.Score)
                return;
        }
        old.RemoveAll(a => a.Frame == n.Frame && ((a.QStart == n.QStart && a.SStart == n.SStart) || (a.QEnd == n.QEnd && a.SEnd == n.SEnd)));
        old.Insert(0, n);
    }

    // s_preliminaryTestNearIdentical with cutoff > 0: the alignment is long enough and scores >= 1.74 bits per position
    private static bool PreliminaryTestNearIdentical(Align a, int queryLength, double gappedLambda)
    {
        double cutoff = NearIdenticalBitsPerPosition * Math.Log(2) / (gappedLambda / ScalingFactor);
        if (a.SEnd - a.SStart + 1 < Math.Min(queryLength, MinimumLengthNearIdentical)) return false;
        int alignLength = Math.Min(a.QEnd - a.QStart, a.SEnd - a.SStart);
        return (double)a.Score / alignLength >= cutoff;
    }

    // ------------------------------------------------------------------ s_TestNearIdentical (blast_kappa.c)

    private const int NearIdenticalWord = 8;
    private const int NearIdenticalMaxShift = 8;
    // blast_kappa.c master: kMinFractionNearIdentical = 0.95. The installed tblastn 2.12.0 behaves as 0.96: on 160 unbiased cases the score of the
    // near-identical copies matches the real tool in 328/328 HSPs with 0.96 (0.95: 325/328, the three failures have 95.3-95.7 % identities and are
    // SEG-filtered by tblastn; 0.97: 327/328; 0.99: 323/328; never near identical: 319/328).
    private const double MinFractionNearIdentical = 0.96;

    // s_ExtendRight: identities while extending to the right, allowing shifts (gaps) of up to max_shift anchored by two matching residues
    private static int ExtendRight(byte[] q, int qOff, int queryLen, byte[] s, int sOff, int subjectLen, int maxShift,
        out int queryExt, out int subjectExt)
    {
        int numIdentical = 0, qPos = 0, sPos = 0;
        while (qPos < queryLen && sPos < subjectLen)
        {
            bool match = false;
            while (qPos < queryLen && sPos < subjectLen && q[qOff + qPos] == s[sOff + sPos])
            {
                numIdentical++; qPos++; sPos++;
            }
            for (int n = 1; n < maxShift && qPos + n + 1 < queryLen && sPos + n + 1 < subjectLen && !match; n++)
            {
                if (q[qOff + qPos + n] == s[sOff + sPos + n] && q[qOff + qPos + n + 1] == s[sOff + sPos + n + 1])
                {
                    qPos += n + 2; sPos += n + 2; numIdentical += 2; match = true;
                }
                if (!match && q[qOff + qPos + n] == s[sOff + sPos] && q[qOff + qPos + n + 1] == s[sOff + sPos + 1])
                {
                    qPos += n + 2; sPos += 2; numIdentical += 2; match = true;
                }
                if (!match && q[qOff + qPos] == s[sOff + sPos + n] && q[qOff + qPos + 1] == s[sOff + sPos + n + 1])
                {
                    qPos += 2; sPos += n + 2; numIdentical += 2; match = true;
                }
            }
            if (!match) break;
        }
        queryExt = qPos;
        subjectExt = sPos;
        return numIdentical;
    }

    // s_ExtendLeft: the mirror image (scans from the end of the given ranges towards their start)
    private static int ExtendLeft(byte[] q, int qOff, int queryLen, byte[] s, int sOff, int subjectLen, int maxShift,
        out int queryExt, out int subjectExt)
    {
        int qPos = queryLen - 1, sPos = subjectLen - 1, numIdentical = 0;
        while (qPos >= 0 && sPos >= 0)
        {
            bool match = false;
            while (qPos > 0 && sPos > 0 && q[qOff + qPos] == s[sOff + sPos])
            {
                numIdentical++; qPos--; sPos--;
            }
            for (int n = 1; n < maxShift && qPos - n - 1 > 0 && sPos - n - 1 > 0 && !match; n++)
            {
                if (q[qOff + qPos - n] == s[sOff + sPos - n] && q[qOff + qPos - n - 1] == s[sOff + sPos - n - 1])
                {
                    qPos -= n + 2; sPos -= n + 2; numIdentical += 2; match = true;
                }
                if (!match && q[qOff + qPos - n] == s[sOff + sPos] && q[qOff + qPos - n - 1] == s[sOff + sPos - 1])
                {
                    qPos -= n + 2; sPos -= 2; numIdentical += 2; match = true;
                }
                if (!match && q[qOff + qPos] == s[sOff + sPos - n] && q[qOff + qPos - 1] == s[sOff + sPos - n - 1])
                {
                    qPos -= 2; sPos -= n + 2; numIdentical += 2; match = true;
                }
            }
            if (!match) break;
        }
        queryExt = queryLen - qPos - 1;
        subjectExt = subjectLen - sPos - 1;
        return numIdentical;
    }

    private static ulong WordHash(byte[] data, int offset)
    {
        ulong hash = 0;
        for (int k = 0; k < NearIdenticalWord; k++)
        {
            hash <<= 5;
            hash += data[offset + k];
        }
        return hash;
    }

    // s_CreateWordArray: hashes of the 8-residue words of the query (the last word is not hashed)
    private static ulong[] CreateWordArray(byte[] queryData)
    {
        var hashes = new ulong[Math.Max(queryData.Length - NearIdenticalWord + 1, 0)];
        if (queryData.Length < NearIdenticalWord) return hashes;
        const ulong mask = 0xFFFFFFFFFFUL;
        hashes[0] = WordHash(queryData, 0);
        for (int i = 1; i < queryData.Length - NearIdenticalWord; i++)
        {
            hashes[i] = hashes[i - 1];
            hashes[i] <<= 5;
            hashes[i] &= mask;
            hashes[i] += queryData[i + NearIdenticalWord - 1];
        }
        return hashes;
    }

    // s_FindNumIdentical: identities of 8-residue exact words (found by hash) extended on both sides
    private static int FindNumIdentical(byte[] q, int qOff, ulong[] queryHashes, int hashOff, int queryLen, byte[] s, int sOff, int subjectLen, int maxShift)
    {
        const ulong mask = 0xFFFFFFFFFFUL;
        if (queryLen < NearIdenticalWord || subjectLen < NearIdenticalWord) return 0;
        ulong hash = 0;
        int queryFrom = 0, subjectFrom = 0, numIdentical = 0;
        bool match = false;
        int sPos = 0;
        while (sPos < subjectLen - NearIdenticalWord)
        {
            if (sPos == 0 || match) hash = WordHash(s, sOff + sPos);
            else
            {
                hash <<= 5;
                hash &= mask;
                hash += s[sOff + sPos + NearIdenticalWord - 1];
            }
            int qPos;
            for (qPos = queryFrom; qPos < queryLen - NearIdenticalWord; qPos++)
                if (queryHashes[hashOff + qPos] == hash) break;
            if (qPos < queryLen - NearIdenticalWord)
            {
                int queryStart = qPos, subjectStart = sPos;
                match = true;
                numIdentical += NearIdenticalWord;
                numIdentical += ExtendLeft(q, qOff + queryFrom, queryStart - queryFrom, s, sOff + subjectFrom, subjectStart - subjectFrom, maxShift, out _, out _);
                numIdentical += ExtendRight(q, qOff + queryStart + NearIdenticalWord, queryLen - queryStart - NearIdenticalWord,
                    s, sOff + subjectStart + NearIdenticalWord, subjectLen - subjectStart - NearIdenticalWord, maxShift, out int qRight, out int sRight);
                queryFrom = queryStart + NearIdenticalWord + qRight;
                subjectFrom = subjectStart + NearIdenticalWord + sRight;
                sPos = subjectFrom - 1;
            }
            else match = false;
            sPos++;
        }
        return numIdentical;
    }

    private static bool TestNearIdentical(byte[] subject, int subjectOffset, byte[] queryData, ulong[] queryWords, Align align)
    {
        int qStart = align.QStart;
        int qEnd = align.QEnd - 1;
        int sStart = align.SStart - subjectOffset;
        int sEnd = align.SEnd - subjectOffset - 1;
        int queryLen = qEnd - qStart + 1;
        int subjectLen = sEnd - sStart + 1;
        int alignLen = Math.Min(queryLen, subjectLen);

        int numIdentical = ExtendRight(queryData, qStart, queryLen, subject, sStart, subjectLen, NearIdenticalMaxShift, out int qRight, out int sRight);
        if (qRight >= queryLen || sRight >= subjectLen)
            return (double)numIdentical / alignLen > MinFractionNearIdentical;

        numIdentical += ExtendLeft(queryData, qStart + qRight, queryLen - qRight, subject, sStart + sRight, subjectLen - sRight, NearIdenticalMaxShift,
            out int qLeft, out int sLeft);
        if (qLeft + qRight >= queryLen || sLeft + sRight >= subjectLen)
            return (double)numIdentical / alignLen > MinFractionNearIdentical;

        numIdentical += FindNumIdentical(queryData, qStart + qRight, queryWords, qStart + qRight, queryLen - qLeft - qRight,
            subject, sStart + sRight, subjectLen - sLeft - sRight, NearIdenticalMaxShift);
        return (double)numIdentical / alignLen > MinFractionNearIdentical;
    }

    // ------------------------------------------------------------------ s_HitlistReapContained

    /// <summary><c>s_HitlistReapContained</c>: the list must be sorted by score; an HSP contained in an earlier one of the same frame with at least its score is removed.</summary>
    public static void ReapContained(List<Aligned> sorted)
    {
        for (int iread = 1; iread < sorted.Count; iread++)
        {
            var h1 = sorted[iread];
            for (int back = 0; back < iread; back++)
            {
                var h2 = sorted[back];
                if (h2 == null) continue;
                if (h2.Frame == h1.Frame
                    && Contained(h2.Hsp.QStart, h2.Hsp.QEnd, h1.Hsp.QStart, h2.Hsp.SStart, h2.Hsp.SEnd, h1.Hsp.SStart)
                    && Contained(h2.Hsp.QStart, h2.Hsp.QEnd, h1.Hsp.QEnd, h2.Hsp.SStart, h2.Hsp.SEnd, h1.Hsp.SEnd)
                    && h1.ScaledScore <= h2.ScaledScore)
                {
                    sorted[iread] = null!;
                    break;
                }
            }
        }
        sorted.RemoveAll(x => x == null);
    }
}
