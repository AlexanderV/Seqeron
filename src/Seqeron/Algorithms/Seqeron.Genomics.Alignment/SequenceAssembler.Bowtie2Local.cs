using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Bowtie 2 <c>--local</c> in the heuristic search (R5-WP1): the local branch of <c>SwAligner::align</c> / <c>nextAlignment</c>
/// (<c>aligner_sw.cpp</c>) with the SSE kernels <c>aligner_swsse_loc_u8.cpp</c> (8-bit, bias, saturation at 255) and
/// <c>aligner_swsse_loc_i16.cpp</c> (16-bit): the local fill with the gap barrier, the early stop of the column loop, the candidate gathering
/// <c>gatherCellsNucleotidesLocalSseU8/I16</c> (score ≥ minsc, row ≥ ceil(minsc/ma) − 1, a matching cell whose diagonal successor is not a match, sorted
/// by <c>DpBtCandidate::operator&lt;</c>), the domination filter of <c>nextAlignment</c> (within dpRows/16), the deterministic backtrace
/// <c>backtraceNucleotidesLocalSseU8/I16</c> (stop at H = 0 = soft trim, reported-through cells, core diagonal, N ceiling) and the per-attempt RNG
/// reseed; plus the redundancy cells of <c>RedundantAlns::makeRuns</c> shared by every alignment of the heuristic search.
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 heuristic search: --local (R5-WP1)

    /// <summary>
    /// <c>RedundantAlns::add</c> / <c>overlap</c> (aligner_result.cpp): the cells Bowtie 2 marks for an alignment. Rows run from the first row that is not
    /// soft-trimmed on the left (<c>lead</c>) for <c>readExtentRows()</c> rows; row i covers columns [left, right), right = left + 1 + the read gaps (D) that follow
    /// row i (none on the last row); the next row's left is right, or right − 1 if row i is a reference gap (I). Cells of the two strands never compare
    /// (<c>a.fw == q.fw</c>), so the strand is part of the key. The walk compares the absolute row index i with the edit positions, which <c>AlnRes::setShape</c>
    /// has already made relative to the trimmed start, so after a soft clip the cells are not those of the alignment (F6201): every gap takes effect
    /// <c>lead</c> rows early, and when the first edit (mismatch or gap) lies below <c>lead</c> the edit cursor never advances and no gap shifts the diagonal.
    /// </summary>
    private static List<long> RedundancyKeys(GappedHit hit)
    {
        int lead = hit.Ops.Count > 0 && hit.Ops[0].Op == 'S' ? hit.Ops[0].Length : 0;
        int rows = 0, firstEdit = hit.FirstMismatchRow == int.MaxValue ? int.MaxValue : hit.FirstMismatchRow - lead;
        var insertionRows = new HashSet<int>();
        var deletions = new Dictionary<int, int>();
        foreach (var (op, length) in hit.Ops)
        {
            switch (op)
            {
                case 'M': rows += length; break;
                case 'I':
                    firstEdit = Math.Min(firstEdit, rows);
                    for (int k = 0; k < length; k++) insertionRows.Add(rows++);
                    break;
                case 'D':
                    firstEdit = Math.Min(firstEdit, rows);
                    deletions[rows] = deletions.GetValueOrDefault(rows) + length;
                    break;
            }
        }

        bool stalled = firstEdit < lead;
        long strand = hit.Reverse ? 1L << 62 : 0;
        var keys = new List<long>(rows + 4);
        long left = hit.RefStart;
        for (int i = 0; i < rows; i++)
        {
            int row = lead + i; // the index compared with the (trim-relative) edit positions
            long right = left + 1;
            if (!stalled && i < rows - 1) right += deletions.GetValueOrDefault(row + 1);
            for (long c = left; c < right; c++) keys.Add(strand | CellKey(row, (int)c));
            left = right + (!stalled && insertionRows.Contains(row) ? 0 : 1) - 1;
        }

        return keys;
    }

    /// <summary>
    /// <c>SwAligner::ungappedAlign</c> (aligner_sw.cpp, overhang not allowed): the whole read on the diagonal <paramref name="off"/>. End-to-end (monotone: match bonus 0): the
    /// running score may never fall below <paramref name="minsc"/> and the N columns never exceed <paramref name="nCeil"/>. Local: the best-scoring stretch (the running score is
    /// floored at 0, which restarts the stretch; rows before / after it are soft-trimmed); more than one distinct stretch returns −1 (the DP decides).
    /// Returns 1 with the alignment, 0 on failure.
    /// </summary>
    private static int UngappedAlign(string oriented, int[] pens, string reference, long off, ReadPlacementOptions o, int minsc, int nCeil, bool reverse, out GappedHit? hit)
    {
        hit = null;
        int l = oriented.Length;
        if (off < 0 || off + l > reference.Length) return 0;
        int ma = o.EffectiveMatchBonus;
        int o0 = (int)off;
        int ns = 0, score = 0, rowi = 0, rowf = l - 1;
        int Column(int i)
        {
            char rc = oriented[i], fc = reference[o0 + i];
            if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc)) { ns++; return -o.NPenalty; }
            return rc == fc ? ma : -pens[i];
        }

        if (ma == 0)
        {
            for (int i = 0; i < l; i++)
            {
                score += Column(i);
                if (score < minsc || ns > nCeil) return 0;
            }
        }
        else
        {
            int scoreMax = 0, lastFloor = 0, sols = 0;
            int? first = null;
            for (int i = 0; i < l; i++)
            {
                score += Column(i);
                if (score >= minsc && score >= scoreMax)
                {
                    scoreMax = score;
                    rowf = i;
                    if (first != lastFloor) { first = lastFloor; sols++; }
                }

                if (score <= 0) { score = 0; lastFloor = i + 1; }
            }

            if (ns > nCeil || scoreMax < minsc) return 0;
            if (sols > 1) return -1;
            score = scoreMax;
            rowi = first ?? 0;
        }

        hit = new GappedHit { Reverse = reverse, Score = score, RefStart = o0 + rowi, RefEnd = o0 + rowf + 1, ReadStart = rowi };
        if (rowi > 0) hit.Ops.Add(('S', rowi));
        hit.Ops.Add(('M', rowf - rowi + 1));
        if (rowf < l - 1) hit.Ops.Add(('S', l - 1 - rowf));
        for (int i = rowi; i <= rowf; i++)
        {
            hit.Cells.Add((i, o0 + i));
            char rc = oriented[i], fc = reference[o0 + i];
            if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc)) hit.NColumns++;
            else if (rc == fc) hit.Matches++;
        }

        return 1;
    }

    /// <summary>Reference character mask of Bowtie 2's <c>rf_</c> (A 1, C 2, G 4, T 8, anything else N 16).</summary>
    private static int BowtieRefMask(char c) => c switch { 'A' => 1, 'C' => 2, 'G' => 4, 'T' => 8, _ => 16 };

    /// <summary>Read character code (A 0, C 1, G 2, T 3, N 4).</summary>
    private static int BowtieReadCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };

    /// <summary>Score of read row <paramref name="row"/> against reference character <paramref name="fc"/> (−n-penalty for any ambiguous base).</summary>
    private static int BowtieSubstitution(string read, int[] penalties, ReadPlacementOptions options, int matchBonus, int row, char fc)
    {
        char rc = read[row];
        if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc)) return -options.NPenalty;
        return rc == fc ? matchBonus : -penalties[row];
    }

    /// <summary>Full-matrix local DP of one framed rectangle (rows = read characters, columns = reference [ws, we)) with the semantics of the SSE kernels.</summary>
    private sealed class BowtieLocalDp
    {
        private readonly string _read, _ref;
        private readonly int[] _pen;
        private readonly ReadPlacementOptions _o;
        private readonly int _l, _w, _ws, _ma;
        private readonly int[] _h, _e, _f;
        private readonly int _bias;

        public BowtieLocalDp(string read, int[] penalties, string reference, int ws, int we, ReadPlacementOptions options)
        {
            _read = read; _pen = penalties; _ref = reference; _ws = ws; _o = options;
            _l = read.Length; _w = we - ws; _ma = options.EffectiveMatchBonus;
            int size = _l * _w;
            _h = new int[size]; _e = new int[size]; _f = new int[size];
            _bias = ComputeBias();
            Fill();
        }

        private int Sub(int row, char fc) => BowtieSubstitution(_read, _pen, _o, _ma, row, fc);

        /// <summary><c>buildQueryProfileLocalSseU8</c>: bias = −(the most negative score of the profile over the reference characters A C G T N).</summary>
        private int ComputeBias() => LocalBias(_read, _pen, _o);

        /// <summary><c>buildQueryProfileLocalSseU8</c> bias of a read (shared with the checkpointed gather fill).</summary>
        internal static int LocalBias(string read, int[] penalties, ReadPlacementOptions options)
        {
            int most = 0;
            for (int i = 0; i < read.Length; i++)
            {
                bool acgt = IsUnambiguousBase(read[i]);
                int worst = acgt ? Math.Max(penalties[i], options.NPenalty) : options.NPenalty;
                if (worst > most) most = worst;
            }

            return most;
        }

        private void Fill()
        {
            int gbar = _o.GapBarrier;
            int rdgO = _o.ReadGapOpen + _o.ReadGapExtend, rdgE = _o.ReadGapExtend;
            int rfgO = _o.RefGapOpen + _o.RefGapExtend, rfgE = _o.RefGapExtend;
            for (int i = 0; i < _l; i++)
            {
                int row = i * _w, up = row - _w;
                bool gapOk = i >= gbar && i <= _l - 1 - gbar;
                for (int j = 0; j < _w; j++)
                {
                    int s = Sub(i, _ref[_ws + j]);
                    int diag = i > 0 && j > 0 ? _h[up + j - 1] : 0;
                    int h = Math.Max(0, diag + s);
                    int e = 0, f = 0;
                    if (gapOk)
                    {
                        if (j > 0) e = Math.Max(0, Math.Max(_e[row + j - 1] - rdgE, _h[row + j - 1] - rdgO));
                        if (i > 0) f = Math.Max(0, Math.Max(_f[up + j] - rfgE, _h[up + j] - rfgO));
                    }

                    _e[row + j] = e; _f[row + j] = f;
                    _h[row + j] = Math.Max(h, Math.Max(e, f));
                }
            }
        }

        /// <summary>Column loop of <c>alignNucleotidesLocalSseU8</c> (<paramref name="breakOnSaturation"/>) or <c>...I16</c>.</summary>
        private (bool Saturated, int LastSolutionColumn, int Max, int[] ColumnMax) Scan(bool breakOnSaturation, int minsc)
        {
            bool saturated = false;
            int lastSol = 0, vmax = 0;
            var colMax = new List<int>(_w);
            for (int j = 0; j < _w; j++)
            {
                int cm = 0;
                for (int i = 0; i < _l; i++) cm = Math.Max(cm, _h[i * _w + j]);
                colMax.Add(cm);
                vmax = Math.Max(vmax, cm);
                if (breakOnSaturation && cm + _bias >= 255) { saturated = true; break; }
                if (cm < minsc)
                {
                    if ((long)cm + (long)(_w - j - 1) * _ma < minsc) break;
                }
                else lastSol = j;
            }

            return (saturated, lastSol, vmax, colMax.ToArray());
        }

        /// <summary>
        /// <c>SwAligner::align</c> + <c>nextAlignment</c> (local) as a lazy sequence; see <see cref="NextAlignments"/>. The fill and the candidate list are made
        /// once for <paramref name="minsc"/> (the value at the DP); each candidate is compared with <paramref name="minscNow"/>.
        /// </summary>
        public IEnumerable<GappedHit> Alignments(bool reverse, int minsc, Func<int> minscNow, int nCeil, int cap, int triml, int corel, int corer, Bowtie2RandomSource rnd, DpProbe? probe = null)
        {
            var (saturated, lastSol, vmax, colMax) = Scan(true, minsc);
            if (saturated) (_, lastSol, vmax, colMax) = Scan(false, minsc); // 16-bit kernel
            if (vmax == 0 || vmax < minsc) yield break;
            bool sse8 = !saturated;
            int ma = _ma;
            long minrow = ((long)minsc + ma - 1) / ma - 1;
            if (minrow < 0) minrow = long.MaxValue; // size_t wrap-around of minsc = 0
            var cands = new List<(int Score, int Row, int Col)>();
            int ncol = Math.Min(lastSol + 1, colMax.Length);
            for (int j = 0; j < ncol; j++)
            {
                if (colMax[j] < minsc) continue;
                for (int i = 0; i < _l; i++)
                {
                    if (i < minrow) continue;
                    int sc = _h[i * _w + j];
                    if (sc < minsc) continue;
                    bool match = (BowtieRefMask(_ref[_ws + j]) & (1 << BowtieReadCode(_read[i]))) != 0;
                    bool succ = false;
                    if (i < _l - 1)
                    {
                        char rs = _ws + j + 1 < _ref.Length ? _ref[_ws + j + 1] : 'N'; // the extra reference character outside the rectangle (real, or N past the end)
                        succ = (BowtieRefMask(rs) & (1 << BowtieReadCode(_read[i + 1]))) != 0;
                    }

                    if (match && !succ) cands.Add((sc, i, j));
                }
            }

            if (probe is not null) probe.Found = cands.Count > 0;
            cands.Sort((a, b) =>
            {
                if (a.Score != b.Score) return b.Score.CompareTo(a.Score);
                if (a.Row != b.Row) return b.Row.CompareTo(a.Row);
                return b.Col.CompareTo(a.Col);
            });
            int sq = Math.Max(1, _l >> 4);
            var reported = new bool[_l * _w];
            var done = new List<(int Row, int Col)>();
            int n = 0;
            foreach (var (sc, row0, col0) in cands)
            {
                if (sc < minscNow()) continue;
                if (reported[row0 * _w + col0]) continue;
                bool dominated = false;
                foreach (var (r2, c2) in done)
                    if (Math.Abs(col0 - c2) <= sq && Math.Abs(row0 - r2) <= sq) { dominated = true; break; }
                if (dominated) continue;
                uint reseed;
                unchecked
                {
                    reseed = rnd.NextU32() + 1;
                    rnd.Init(reseed);
                }

                var hit = Backtrace(reverse, row0, col0, sc, reported, triml, corel, corer, nCeil);
                unchecked { rnd.Init(sse8 ? reseed + 1 : reseed); }
                done.Add((row0, col0));
                if (hit is null) continue;
                n++;
                yield return hit;
                if (n > cap) yield break;
            }
        }

        /// <summary>
        /// <c>backtraceNucleotidesLocalSseU8/I16</c> from one candidate. ONE deterministic path (the random choice is compiled out, <c>#if 1</c>; a branch popped from
        /// the stack is itself a marked cell, so a failed step fails the attempt): H state diagonal (needs H above-left &gt; 0), H-up open, F-up extend, H-left open,
        /// E-left extend; E state: open from H-left before extend; F state: open before extend. The walk ends at row 0 or at a cell with no valid predecessor
        /// (a fresh start); the rows before and after the path are soft-trimmed. Every visited cell is marked reported-through at once.
        /// </summary>
        private GappedHit? Backtrace(bool reverse, int row0, int colEnd, int escore, bool[] reported, int triml, int corel, int corer, int nCeil)
        {
            int gbar = _o.GapBarrier;
            int rdgO = _o.ReadGapOpen + _o.ReadGapExtend, rdgE = _o.ReadGapExtend;
            int rfgO = _o.RefGapOpen + _o.RefGapExtend, rfgE = _o.RefGapExtend;
            int row = row0, col = colEnd;
            char ct = 'H';
            var ops = new List<char>();
            var cells = new List<(int Row, int Col)>();
            bool core = false;
            while (true)
            {
                int idx = row * _w + col;
                if (reported[idx]) return null;
                bool empty = false, canMove = true;
                string cur = "";
                if (row > 0)
                {
                    bool gapsAllowed = !(row < gbar || _l - row - 1 < gbar);
                    int up = idx - _w, left = idx - 1;
                    int mask = 0;
                    if (ct == 'E')
                    {
                        int sc = _e[idx];
                        if (_h[left] > 0 && _h[left] - rdgO == sc) mask |= 1;
                        if (_e[left] > 0 && _e[left] - rdgE == sc) mask |= 2;
                        int orig = mask;
                        if (mask == 3 || mask == 1) cur = "RO";
                        else if (mask == 2) cur = "RE";
                        else { empty = true; canMove = orig == 0; }
                    }
                    else if (ct == 'F')
                    {
                        int sc = _f[idx];
                        if (_h[up] > 0 && _h[up] - rfgO == sc) mask |= 1;
                        if (_f[up] > 0 && _f[up] - rfgE == sc) mask |= 2;
                        int orig = mask;
                        if (mask == 3 || mask == 1) cur = "FO";
                        else if (mask == 2) cur = "FE";
                        else { empty = true; canMove = orig == 0; }
                    }
                    else
                    {
                        int sc = _h[idx];
                        int hu = _h[up], fu = _f[up];
                        int hl = col > 0 ? _h[left] : 0, el = col > 0 ? _e[left] : 0, hul = col > 0 ? _h[up - 1] : 0;
                        int sdiag = Sub(row, _ref[_ws + col]);
                        if (gapsAllowed)
                        {
                            if (hu > 0 && sc == hu - rfgO) mask |= 1;
                            if (hl > 0 && sc == hl - rdgO) mask |= 2;
                            if (fu > 0 && sc == fu - rfgE) mask |= 4;
                            if (el > 0 && sc == el - rdgE) mask |= 8;
                        }

                        if (hul > 0 && sc == hul + sdiag) mask |= 16;
                        int orig = mask;
                        if ((mask & 16) != 0) cur = "DG";
                        else if ((mask & 1) != 0) cur = "FO";
                        else if ((mask & 4) != 0) cur = "FE";
                        else if ((mask & 2) != 0) cur = "RO";
                        else if ((mask & 8) != 0) cur = "RE";
                        else { empty = true; canMove = orig == 0; }
                    }
                }

                reported[idx] = true;
                if (!canMove) return null;
                int diag = col - row + triml;
                if (diag >= 0 && diag >= corel && diag <= corer) core = true;
                if (empty || row == 0) break;
                switch (cur)
                {
                    case "DG": ops.Add('M'); cells.Add((row, col)); row--; col--; ct = 'H'; break;
                    case "FO": ops.Add('I'); row--; ct = 'H'; break;
                    case "FE": ops.Add('I'); row--; ct = 'F'; break;
                    case "RO": ops.Add('D'); col--; ct = 'H'; break;
                    default: ops.Add('D'); col--; ct = 'E'; break;
                }
            }

            ops.Add('M'); cells.Add((row, col)); // the start cell: a match bonus
            if (!core) return null;
            var hit = new GappedHit { Reverse = reverse, Score = escore, RefStart = _ws + col, RefEnd = _ws + colEnd + 1, ReadStart = row };
            ops.Reverse(); cells.Reverse();
            if (row > 0) hit.Ops.Add(('S', row));
            foreach (char op in ops)
            {
                if (hit.Ops.Count > 0 && hit.Ops[^1].Op == op) hit.Ops[^1] = (op, hit.Ops[^1].Length + 1);
                else hit.Ops.Add((op, 1));
            }

            if (row0 < _l - 1) hit.Ops.Add(('S', _l - 1 - row0));
            foreach (var (r, c) in cells)
            {
                int refPos = _ws + c;
                hit.Cells.Add((r, refPos));
                char rc = _read[r], fc = _ref[refPos];
                bool ambiguous = !IsUnambiguousBase(rc) || !IsUnambiguousBase(fc);
                if (ambiguous) hit.NColumns++;
                else if (rc == fc) hit.Matches++;
                if (ambiguous || rc != fc) hit.FirstMismatchRow = Math.Min(hit.FirstMismatchRow, r);
            }

            return hit.NColumns > nCeil ? null : hit;
        }
    }

    #endregion
}
