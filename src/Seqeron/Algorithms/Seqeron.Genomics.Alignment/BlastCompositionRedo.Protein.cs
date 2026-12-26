namespace Seqeron.Genomics.Alignment;

// blastp traceback by Smith-Waterman (-use_sw_tback): Blast_RedoOneMatchSmithWaterman (redo_alignment.c) with the callbacks of
// blast_kappa.c for a protein subject (s_SequenceGetProteinRange, s_NewAlignmentUsingXdrop) and smith_waterman.c.
public static partial class BlastCompositionRedo
{
    /// <summary>The best alignment of one protein pair as <c>blastp -use_sw_tback</c> computes it.</summary>
    /// <param name="Score">Raw score in BLOSUM62 units (under composition-based statistics: the scaled score / 32, a fraction).</param>
    /// <param name="QueryStart">0-based, inclusive.</param>
    /// <param name="QueryEnd">0-based, inclusive.</param>
    /// <param name="SubjectStart">0-based, inclusive.</param>
    /// <param name="SubjectEnd">0-based, inclusive.</param>
    /// <param name="Identities">Identical residue pairs (unmasked sequences).</param>
    /// <param name="Columns">Alignment columns including gaps.</param>
    public readonly record struct ProteinAlignmentResult(
        double Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Identities, int Columns)
    {
        /// <summary>The integer score BLAST+ reports and derives the bit score from (<c>s_HSPListNormalizeScores</c>).</summary>
        public int ReportedScore => (int)Math.Floor(Score + 0.5);
    }

    /// <summary>
    /// The per-query state of a <c>blastp -use_sw_tback -comp_based_stats 0|1|2|3</c> search (BLOSUM62, gap 11/1): composition-based
    /// statistics rescale or adjust the matrix for every subject (<see cref="BlastCompositionAdjustment.AdjustScores"/>) on the whole
    /// subject, SEG-filtered (window 10, locut 1.8, hicut 2.1) unless it is nearly identical to the query. Not thread safe.
    /// </summary>
    public sealed class ProteinQuery
    {
        private readonly BlastCompositionAdjustment.Mode _mode;
        private readonly byte[] _original;
        private readonly byte[] _query;              // the residues scored
        private readonly ulong[] _words;
        private readonly BlastCompositionAdjustment.Composition _composition;
        private readonly BlastCompositionAdjustment.MatrixInfo? _info;
        private readonly BlastCompositionAdjustment.Workspace? _workspace;
        private readonly int[,] _matrix;
        private readonly int _scale, _xDrop;
        private readonly double _gappedLambda;

        /// <param name="query">Query protein.</param>
        /// <param name="mode"><c>-comp_based_stats</c> 0 (None), 1, 2 or 3.</param>
        public ProteinQuery(string query, BlastCompositionAdjustment.Mode mode)
        {
            ArgumentNullException.ThrowIfNull(query);
            if (!Enum.IsDefined(mode))
                throw new ArgumentOutOfRangeException(nameof(mode), mode, "comp_based_stats is 0, 1, 2 or 3.");

            _mode = mode;
            _original = EncodeProtein(query);
            // for the scores blastp reads selenocysteine (U) as C and pyrrolysine (O) as X; identities compare the input letters
            _query = (byte[])_original.Clone();
            for (int i = 0; i < _query.Length; i++)
            {
                if (_query[i] == BlastCompositionAdjustment.Selenocysteine) _query[i] = BlastCompositionAdjustment.CChar;
                else if (_query[i] == BlastCompositionAdjustment.OChar) _query[i] = BlastCompositionAdjustment.XChar;
            }
            _words = CreateWordArray(_query);
            _composition = BlastCompositionAdjustment.ReadComposition(_original);
            _gappedLambda = BlastStatistics.GetBlosum62GappedParameters().Lambda;
            _scale = mode == BlastCompositionAdjustment.Mode.None ? 1 : ScalingFactor;
            _xDrop = (int)Math.Max(BlastProteinExtension.FinalXDropBits * Math.Log(2) / (_gappedLambda / _scale),
                BlastProteinExtension.FinalXDropBits * Math.Log(2) / _gappedLambda);
            if (mode == BlastCompositionAdjustment.Mode.None)
            {
                _matrix = PlainMatrix;
            }
            else
            {
                _info = BlastCompositionAdjustment.CreateMatrixInfo(ScalingFactor);
                _workspace = new BlastCompositionAdjustment.Workspace();
                _matrix = new int[BlastCompositionAdjustment.AlphabetSize, BlastCompositionAdjustment.AlphabetSize];
            }
        }

        /// <summary>
        /// The optimal plain BLOSUM62 (BLAST+ table) local alignment with <paramref name="subject"/>: score and end points. It is
        /// the upper bound of the score of BLAST's preliminary HSP.
        /// </summary>
        public ProteinAlignmentResult Preliminary(string subject)
        {
            ArgumentNullException.ThrowIfNull(subject);
            byte[] data = EncodeProtein(subject);
            int open = ProteinAligner.DefaultGapOpen, ext = ProteinAligner.DefaultGapExtend;
            var (score, sEnd, qEnd) = SmithWatermanScoreOnly(data, _query, PlainMatrix, open, ext);
            if (score <= 0)
                return default;
            var (sStart, qStart) = SmithWatermanFindStart(data, _query, PlainMatrix, open, ext, sEnd, qEnd, score);
            return new ProteinAlignmentResult(score, qStart, qEnd, sStart, sEnd, 0, 0);
        }

        /// <summary>
        /// The optimal local alignment with <paramref name="subject"/> under the pair's matrix; null when the matrix cannot be
        /// built (no standard residue left), the score is not positive or <paramref name="isSignificant"/> rejects it.
        /// </summary>
        /// <param name="subject">Subject protein.</param>
        /// <param name="preliminary">The <see cref="Preliminary"/> alignment of the pair (stands for BLAST's preliminary HSP in the
        /// near-identity test that switches the SEG filter off).</param>
        /// <param name="isSignificant">The cut-off on the Smith-Waterman score (BLOSUM62 units), applied before the traceback.</param>
        public ProteinAlignmentResult? Align(string subject, ProteinAlignmentResult preliminary, Func<double, bool> isSignificant)
        {
            ArgumentNullException.ThrowIfNull(subject);
            ArgumentNullException.ThrowIfNull(isSignificant);
            if (!Prepare(subject, preliminary, out var original, out var data))
                return null;

            // Blast_RedoOneMatchSmithWaterman: successive local alignments, the earlier ones forbidden (Waterman & Eggert). A later
            // alignment has no higher Smith-Waterman score than an earlier one, so it can outrank the first only when the X-drop
            // traceback of an earlier one stayed below its Smith-Waterman score; otherwise the first alignment is final.
            List<(int Start, int End)>?[]? forbidden = null;
            ProteinAlignmentResult? best = null;
            while (true)
            {
                if (Next(original, data, forbidden, isSignificant, best?.Score) is not { } next)
                    return best;

                if (best is null || next.Alignment.Score > best.Value.Score)
                    best = next.Alignment;
                if (best.Value.Score >= next.SmithWatermanScore)
                    return best;

                Forbid(next.Alignment, ref forbidden);
            }
        }

        /// <summary>
        /// Every significant local alignment with <paramref name="subject"/>, each one forbidding the aligned ranges to the later
        /// ones (Waterman &amp; Eggert), as <c>blastp -use_sw_tback</c> reports the HSPs of a subject for which its seeding found
        /// several preliminary HSPs (<c>Blast_RedoOneMatchSmithWaterman</c>); contained alignments are removed
        /// (<c>s_HitlistReapContained</c>).
        /// </summary>
        /// <param name="subject">Subject protein.</param>
        /// <param name="preliminary">As for <see cref="Align"/>.</param>
        /// <param name="isSignificant">As for <see cref="Align"/>; the search stops at the first alignment that fails it.</param>
        /// <returns>The alignments by decreasing score.</returns>
        public IReadOnlyList<ProteinAlignmentResult> AlignAll(
            string subject, ProteinAlignmentResult preliminary, Func<double, bool> isSignificant)
        {
            ArgumentNullException.ThrowIfNull(subject);
            ArgumentNullException.ThrowIfNull(isSignificant);
            return [.. Traceback(subject, preliminary, isSignificant, severalHsps: true).Select(t => t.Alignment)];
        }

        // Blast_RedoOneMatchSmithWaterman with the edit operations: do ... while (significant && window->hspcnt > 1), so a subject
        // with one preliminary HSP gives one alignment; contained alignments are removed (s_HitlistReapContained).
        internal IReadOnlyList<(ProteinAlignmentResult Alignment, List<byte> Operations)> Traceback(
            string subject, ProteinAlignmentResult preliminary, Func<double, bool> isSignificant, bool severalHsps)
        {
            if (!Prepare(subject, preliminary, out var original, out var data))
                return [];

            List<(int Start, int End)>?[]? forbidden = null;
            var found = new List<(ProteinAlignmentResult Alignment, List<byte> Operations)>();
            while (Next(original, data, forbidden, isSignificant, best: null) is { } next)
            {
                found.Add((next.Alignment, next.Operations));
                if (!severalHsps)
                    break;
                Forbid(next.Alignment, ref forbidden);
            }

            var kept = new List<(ProteinAlignmentResult Alignment, List<byte> Operations)>();
            // Blast_HSPListSortByScore (ScoreCompareHSPs): of equally scoring alignments the one starting first in the subject,
            // then the longer one, comes first and is the one that can contain the others.
            foreach (var candidate in found.OrderByDescending(f => f.Alignment.Score)
                .ThenBy(f => f.Alignment.SubjectStart).ThenByDescending(f => f.Alignment.SubjectEnd)
                .ThenBy(f => f.Alignment.QueryStart).ThenByDescending(f => f.Alignment.QueryEnd))
            {
                var a = candidate.Alignment;
                if (!kept.Any(f => Contained(f.Alignment.QueryStart, f.Alignment.QueryEnd, a.QueryStart, f.Alignment.SubjectStart, f.Alignment.SubjectEnd, a.SubjectStart)
                        && Contained(f.Alignment.QueryStart, f.Alignment.QueryEnd, a.QueryEnd, f.Alignment.SubjectStart, f.Alignment.SubjectEnd, a.SubjectEnd)))
                    kept.Add(candidate);
            }
            return kept;
        }

        // Blast_ForbiddenRangesPush: query positions [start, end), subject positions start..end of the alignment
        private void Forbid(ProteinAlignmentResult found, ref List<(int Start, int End)>?[]? forbidden)
        {
            forbidden ??= new List<(int, int)>?[_query.Length];
            for (int i = found.QueryStart; i <= found.QueryEnd; i++)
                (forbidden[i] ??= []).Add((found.SubjectStart, found.SubjectEnd + 1));
        }

        // The subject residues scored and the matrix of the pair; false when there is nothing to align.
        private bool Prepare(string subject, ProteinAlignmentResult preliminary, out byte[] original, out byte[] data)
        {
            original = data = [];
            if (_query.Length == 0 || subject.Length == 0) return false;

            original = EncodeProtein(subject);
            data = original;
            if (_mode == BlastCompositionAdjustment.Mode.None)
                return true;

            data = (byte[])original.Clone();
            var seed = new Align
            {
                Score = (int)preliminary.Score * ScalingFactor,
                QStart = preliminary.QueryStart,
                QEnd = preliminary.QueryEnd + 1,
                SStart = preliminary.SubjectStart,
                SEnd = preliminary.SubjectEnd + 1,
            };
            bool nearIdentical = preliminary.Score > 0
                && PreliminaryTestNearIdentical(seed, _query.Length, _gappedLambda)
                && TestNearIdentical(data, 0, _query, _words, seed);
            if (!nearIdentical)
                BlastSeg.MaskSequence(data, 0, data.Length, SegCompatibility.BlastPlus);

            var composition = BlastCompositionAdjustment.ReadComposition(data);
            return BlastCompositionAdjustment.AdjustScores(_matrix, _composition, _query.Length, composition, data.Length, _info!,
                _mode, BlastCompositionAdjustment.ReMatrixAdjustmentPseudocounts, _workspace!, out _, out _) == 0;
        }

        private (ProteinAlignmentResult Alignment, double SmithWatermanScore, List<byte> Operations)? Next(
            byte[] original, byte[] data, List<(int Start, int End)>?[]? forbidden, Func<double, bool> isSignificant, double? best)
        {
            int open = ProteinAligner.DefaultGapOpen * _scale, ext = ProteinAligner.DefaultGapExtend * _scale;
            var (score, sEnd, qEnd) = SmithWatermanScoreOnly(data, _query, _matrix, open, ext, forbidden);
            double swScore = score / (double)_scale;
            if (score <= 0 || swScore <= best || !isSignificant(swScore))
                return null;

            var (sStart, qStart) = SmithWatermanFindStart(data, _query, _matrix, open, ext, sEnd, qEnd, score, forbidden);

            // s_SWFindFinalEndsUsingXdrop: the X-drop is doubled (at most twice) while it misses the Smith-Waterman score
            int xDrop = _xDrop, found, attempts = 0, queryExtent, subjectExtent;
            List<byte> ops;
            do
            {
                found = BlastProteinExtension.ForwardXDrop(_query, qStart, qEnd - qStart + 1, data, sStart, sEnd - sStart + 1,
                    xDrop, _matrix, open, ext, out queryExtent, out subjectExtent, out ops);
                xDrop *= 2;
                attempts++;
            }
            while (found < score && attempts < 3);

            int qi = qStart, si = sStart, identities = 0;
            foreach (byte op in ops)
            {
                if (op == BlastProteinExtension.OpDel) si++;
                else if (op == BlastProteinExtension.OpIns) qi++;
                else
                {
                    if (_original[qi] == original[si]) identities++;
                    qi++; si++;
                }
            }

            return (new ProteinAlignmentResult(found / (double)_scale, qStart, qStart + queryExtent - 1,
                sStart, sStart + subjectExtent - 1, identities, ops.Count), swScore, ops);
        }
    }

    private static byte[] EncodeProtein(string protein)
    {
        var data = BlastCompositionAdjustment.Encode(protein);
        for (int i = 0; i < data.Length; i++)
            if (data[i] == 0) data[i] = BlastCompositionAdjustment.XChar; // '-' is not a residue
        return data;
    }

    // BlastScoreBlkProteinMatrixLoad (blast_stat.c): sm_blosum62 in NCBIstdaa; U scores as C, O as X, the gap letter never
    private static readonly int[,] PlainMatrix = BuildPlainMatrix();

    private static int[,] BuildPlainMatrix()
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

    private static bool IsForbidden(List<(int Start, int End)> ranges, int subjectPosition)
    {
        foreach (var (start, end) in ranges)
        {
            if (subjectPosition >= start && subjectPosition <= end)
                return true;
        }
        return false;
    }

    // BLbasicSmithWatermanScoreOnly and its forbidden-range variant (smith_waterman.c): the first maximum in (query, subject) order
    private static (int Score, int SubjectEnd, int QueryEnd) SmithWatermanScoreOnly(byte[] s, byte[] q, int[,] matrix, int open, int ext,
        List<(int Start, int End)>?[]? forbidden = null)
    {
        var noGap = new int[s.Length];
        var gapExists = new int[s.Length];
        Array.Fill(gapExists, -open);
        int best = 0, bestS = 0, bestQ = 0, newGap = open + ext;
        for (int qPos = 0; qPos < q.Length; qPos++)
        {
            int code = q[qPos], score = 0, previousNoGap = 0, previousGap = -open;
            var ranges = forbidden?[qPos];
            for (int sPos = 0; sPos < s.Length; sPos++)
            {
                previousGap = Math.Max(score - newGap, previousGap - ext);
                int continueGap = Math.Max(noGap[sPos] - newGap, gapExists[sPos] - ext);
                int diagonal = ranges is not null && IsForbidden(ranges, sPos)
                    ? BlastCompositionAdjustment.ScoreMin
                    : previousNoGap + matrix[code, s[sPos]];
                score = Math.Max(Math.Max(diagonal, 0), Math.Max(previousGap, continueGap));
                previousNoGap = noGap[sPos];
                noGap[sPos] = score;
                gapExists[sPos] = continueGap;
                if (score > best) { best = score; bestQ = qPos; bestS = sPos; }
            }
        }
        return (best, bestS, bestQ);
    }

    // BLSmithWatermanFindStart: the same recurrence backwards from the end cell until the score is reached
    private static (int SubjectStart, int QueryStart) SmithWatermanFindStart(byte[] s, byte[] q, int[,] matrix, int open, int ext,
        int subjectEnd, int queryEnd, int target, List<(int Start, int End)>?[]? forbidden = null)
    {
        var noGap = new int[subjectEnd + 1];
        var gapExists = new int[subjectEnd + 1];
        Array.Fill(gapExists, -open);
        int best = 0, bestS = 0, bestQ = 0, newGap = open + ext;
        for (int qPos = queryEnd; qPos >= 0 && best < target; qPos--)
        {
            int code = q[qPos], score = 0, previousNoGap = 0, previousGap = -open;
            var ranges = forbidden?[qPos];
            for (int sPos = subjectEnd; sPos >= 0 && best < target; sPos--)
            {
                previousGap = Math.Max(score - newGap, previousGap - ext);
                int continueGap = Math.Max(noGap[sPos] - newGap, gapExists[sPos] - ext);
                int diagonal = ranges is not null && IsForbidden(ranges, sPos)
                    ? BlastCompositionAdjustment.ScoreMin
                    : previousNoGap + matrix[code, s[sPos]];
                score = Math.Max(Math.Max(diagonal, 0), Math.Max(previousGap, continueGap));
                previousNoGap = noGap[sPos];
                noGap[sPos] = score;
                gapExists[sPos] = continueGap;
                if (score > best) { best = score; bestQ = qPos; bestS = sPos; }
            }
        }
        return (bestS, bestQ);
    }
}
