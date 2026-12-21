namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The rigorous Smith-Waterman routines of the composition-adjustment library (<c>smith_waterman.c</c>: <c>Blast_SmithWatermanScoreOnly</c>,
/// <c>Blast_SmithWatermanFindStart</c>, <c>Blast_ForbiddenRanges*</c>) that <c>blastp -use_sw_tback</c> runs for every subject instead of the
/// X-drop traceback. The matrix is indexed by NCBIstdaa codes (<c>matrix[query][subject]</c>); gap costs are the (scaled) integer costs of the redo.
/// </summary>
public static class BlastSmithWaterman
{
    private const int ScoreMin = short.MinValue; // COMPO_SCORE_MIN = INT2_MIN

    /// <summary>The cells of the subject that a further local alignment must not use, per query position (<c>Blast_ForbiddenRanges</c>).</summary>
    public sealed class ForbiddenRanges
    {
        private readonly List<(int Start, int End)>?[] _ranges;

        /// <summary>Capacity is the query length (<c>Blast_ForbiddenRangesInitialize</c>).</summary>
        public ForbiddenRanges(int capacity) => _ranges = new List<(int, int)>?[capacity];

        /// <summary>True until a range was pushed (<c>isEmpty</c>).</summary>
        public bool IsEmpty { get; private set; } = true;

        /// <summary><c>Blast_ForbiddenRangesClear</c>.</summary>
        public void Clear()
        {
            Array.Clear(_ranges);
            IsEmpty = true;
        }

        /// <summary>
        /// <c>Blast_ForbiddenRangesPush</c>: the subject positions <paramref name="matchStart"/> to <paramref name="matchEnd"/> (both inclusive) are forbidden for
        /// the query positions <paramref name="queryStart"/> up to, not including, <paramref name="queryEnd"/>.
        /// </summary>
        public void Push(int queryStart, int queryEnd, int matchStart, int matchEnd)
        {
            for (int f = queryStart; f < queryEnd; f++)
                (_ranges[f] ??= []).Add((matchStart, matchEnd));
            IsEmpty = false;
        }

        internal List<(int Start, int End)>? At(int queryPosition) => _ranges[queryPosition];
    }

    private static bool Forbidden(List<(int Start, int End)>? ranges, int matchPosition)
    {
        if (ranges is null)
            return false;
        foreach (var (start, end) in ranges)
        {
            if (matchPosition >= start && matchPosition <= end)
                return true;
        }

        return false;
    }

    private struct Cell
    {
        public int NoGap;
        public int GapExists;
    }

    /// <summary>
    /// <c>Blast_SmithWatermanScoreOnly</c>: the score and the right-hand end points (0-based, inclusive) of the best local alignment that avoids the
    /// forbidden cells. Ties keep the first cell in query-major order.
    /// </summary>
    public static (int Score, int MatchEnd, int QueryEnd) ScoreOnly(byte[] subject, byte[] query, int[,] matrix, int gapOpen, int gapExtend, ForbiddenRanges forbidden)
    {
        int n = subject.Length;
        var cells = new Cell[n];
        int newGapCost = gapOpen + gapExtend;
        for (int j = 0; j < n; j++)
        {
            cells[j].NoGap = 0;
            cells[j].GapExists = -gapOpen;
        }

        int bestScore = 0, bestMatch = 0, bestQuery = 0;
        for (int queryPos = 0; queryPos < query.Length; queryPos++)
        {
            int row = query[queryPos];
            var ranges = forbidden.IsEmpty ? null : forbidden.At(queryPos);
            int newScore = 0, prevNoGap = 0, prevGapMatch = -gapOpen;
            for (int j = 0; j < n; j++)
            {
                // a gap in the subject, new or extended
                newScore -= newGapCost;
                prevGapMatch -= gapExtend;
                if (newScore > prevGapMatch)
                    prevGapMatch = newScore;
                // a gap in the query, new or extended
                newScore = cells[j].NoGap - newGapCost;
                int continueGap = cells[j].GapExists - gapExtend;
                if (newScore > continueGap)
                    continueGap = newScore;
                newScore = Forbidden(ranges, j) ? ScoreMin : prevNoGap + matrix[row, subject[j]];
                if (newScore < 0)
                    newScore = 0;
                if (newScore < prevGapMatch)
                    newScore = prevGapMatch;
                if (newScore < continueGap)
                    newScore = continueGap;
                prevNoGap = cells[j].NoGap;
                cells[j].NoGap = newScore;
                cells[j].GapExists = continueGap;
                if (newScore > bestScore)
                {
                    bestScore = newScore;
                    bestQuery = queryPos;
                    bestMatch = j;
                }
            }
        }

        return (Math.Max(bestScore, 0), bestMatch, bestQuery);
    }

    /// <summary>
    /// <c>Blast_SmithWatermanFindStart</c>: runs the recurrence backwards from the end points and stops at the first cell that reaches
    /// <paramref name="scoreIn"/>; returns that cell as the left-hand end point.
    /// </summary>
    public static (int Score, int MatchStart, int QueryStart) FindStart(byte[] subject, byte[] query, int[,] matrix, int gapOpen, int gapExtend,
        int matchEnd, int queryEnd, int scoreIn, ForbiddenRanges forbidden)
    {
        int n = subject.Length;
        var cells = new Cell[n];
        int newGapCost = gapOpen + gapExtend;
        for (int j = 0; j < n; j++)
        {
            cells[j].NoGap = 0;
            cells[j].GapExists = -gapOpen;
        }

        int bestScore = 0, bestMatch = 0, bestQuery = 0;
        for (int queryPos = queryEnd; queryPos >= 0; queryPos--)
        {
            int row = query[queryPos];
            var ranges = forbidden.IsEmpty ? null : forbidden.At(queryPos);
            int newScore = 0, prevNoGap = 0, prevGapMatch = -gapOpen;
            for (int j = matchEnd; j >= 0; j--)
            {
                newScore -= newGapCost;
                prevGapMatch -= gapExtend;
                if (newScore > prevGapMatch)
                    prevGapMatch = newScore;
                newScore = cells[j].NoGap - newGapCost;
                int continueGap = cells[j].GapExists - gapExtend;
                if (newScore > continueGap)
                    continueGap = newScore;
                newScore = Forbidden(ranges, j) ? ScoreMin : prevNoGap + matrix[row, subject[j]];
                if (newScore < 0)
                    newScore = 0;
                if (newScore < prevGapMatch)
                    newScore = prevGapMatch;
                if (newScore < continueGap)
                    newScore = continueGap;
                prevNoGap = cells[j].NoGap;
                cells[j].NoGap = newScore;
                cells[j].GapExists = continueGap;
                if (newScore > bestScore)
                {
                    bestScore = newScore;
                    bestQuery = queryPos;
                    bestMatch = j;
                }

                if (bestScore >= scoreIn)
                    break;
            }

            if (bestScore >= scoreIn)
                break;
        }

        return (Math.Max(bestScore, 0), bestMatch, bestQuery);
    }
}
