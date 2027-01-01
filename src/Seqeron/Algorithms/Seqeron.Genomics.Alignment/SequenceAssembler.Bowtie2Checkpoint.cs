namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Bowtie 2 checkpointed backtrace for reads of <c>cminlen</c> (default 2000) bases or more (R9-WP2, bowtie2 v2.5.4): the checkpoint branches of
/// <c>SwAligner::align</c> / <c>nextAlignment</c> (<c>aligner_sw.cpp</c>: <c>rdlen &gt;= cperMinlen_</c>), the gather fills <c>alignGatherEE8/EE16/Loc8/Loc16</c>
/// (<c>aligner_swsse_ee_u8.cpp</c>, <c>_ee_i16</c>, <c>_loc_u8</c>, <c>_loc_i16</c>: candidate lists and the <c>Checkpointer</c> of <c>sse_util.h</c>) and the
/// mini-fill tracer <c>BtBranchTracer::initBt</c> → <c>squareFill</c> / <c>triangleFill</c> → <c>trySolutions</c> / <c>trySolution</c> (<c>aligner_bt.cpp</c>).
/// <para>
/// The striped SSE kernel is not re-implemented: the full H/E/F matrices come from the same recurrences as the non-checkpointed model and the checkpoint cells
/// (<c>qdiag1s/qdiag2s</c> for triangles; <c>qrows</c> and <c>qcols</c> for squares) are read from them through the conversions the SSE code applies when it commits a
/// column (8-bit end-to-end: byte 0 → MIN_I16 else byte − 0xff; 16-bit end-to-end: raw ≠ MIN_I16 → raw − 0x7fff in <c>int16_t</c> arithmetic; local: the byte or
/// raw + 0x8000). The tracer itself is a line-for-line transcription: the <c>int16_t</c> arithmetic, the mask bits, the always-true <c>&gt; MIN_I64</c> tests,
/// <c>sawcell_</c> aborts, <c>CHECK_ROW_COL</c> marking the cell a local trace enters before it tests for H = 0 and the branch bookkeeping that
/// <c>trySolution</c> reads. Findings: the tracer never draws from the RNG (<c>best(rnd)</c>, <c>addOffshoots</c>, <c>examineBranch</c>, <c>flushUnsorted</c> belong to
/// the <c>fill == false</c> branch that <c>SwAligner::backtrace</c> never selects), so the checkpointed path differs in the generator stream only through the
/// attempt count; and the local gather keeps the two LOWEST scoring candidates of a diagonal (<c>NBest::add</c> inserts when <c>o &gt; elts[i]</c>, and
/// <c>DpBtCandidate::operator&gt;</c> means "sorts later", i.e. a lower score).
/// </para>
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 checkpointed backtrace (R9-WP2)

    private const int CkMin16 = short.MinValue;

    private static int CkI16(long x) => (short)(x & 0xFFFF);

    /// <summary>One <c>BtBranch</c>: the bottom cell, the number of rows of its match stretch and the edit that started it (mismatch / read gap / reference gap).</summary>
    private sealed class CkBranch
    {
        public int Row, Col, Len;
        public char Edit;            // '\0' none, 'M' mismatch, 'D' read gap, 'I' reference gap
        public int RefMask, ReadCode;
    }

    /// <summary>The checkpointed DP of one framed rectangle plus the <c>BtBranchTracer</c> state (<c>sawcell_</c> persists across the candidates of the rectangle).</summary>
    private sealed class BowtieCheckpointDp
    {
        private readonly string _read, _ref;
        private readonly int[] _pen;
        private readonly ReadPlacementOptions _o;
        private readonly int _l, _w, _ws, _ma, _gbar, _rdo, _rde, _rfo, _rfe;
        private readonly bool _local, _tri;
        private readonly int[] _h, _e, _f;
        private readonly int _pp, _per, _lomask;
        private bool _is8;
        private readonly int _nCeil, _triml, _corel, _corer;
        private readonly HashSet<long> _saw = [];
        private List<CkBranch> _bs = [];
        private List<(int Row, int Col, char Op)> _path = [];
        private List<CkBranch>? _solution;

        public BowtieCheckpointDp(string read, int[] pens, string reference, int ws, int we, ReadPlacementOptions o, Bowtie2SearchOptions h, int nCeil, int triml, int corel, int corer)
        {
            _read = read; _pen = pens; _ref = reference; _ws = ws; _o = o;
            _l = read.Length; _w = we - ws; _local = o.IsLocal; _ma = _local ? o.EffectiveMatchBonus : 0;
            _gbar = o.GapBarrier; _rdo = o.ReadGapOpen + o.ReadGapExtend; _rde = o.ReadGapExtend; _rfo = o.RefGapOpen + o.RefGapExtend; _rfe = o.RefGapExtend;
            _pp = h.CheckpointPow2; _per = 1 << _pp; _lomask = _per - 1; _tri = h.CheckpointTriangles;
            _nCeil = nCeil; _triml = triml; _corel = corel; _corer = corer;
            int size = _l * _w;
            _h = new int[size]; _e = new int[size]; _f = new int[size];
            Fill();
        }

        private int Sub(int row, char fc) => BowtieSubstitution(_read, _pen, _o, _ma, row, fc);

        private void Fill()
        {
            const int U = Unreachable;
            for (int i = 0; i < _l; i++)
            {
                int row = i * _w, up = row - _w;
                bool gapOk = i >= _gbar && i <= _l - 1 - _gbar;
                for (int j = 0; j < _w; j++)
                {
                    int prev;
                    if (i > 0 && j > 0) prev = _h[up + j - 1];
                    else prev = i == 0 || _local ? 0 : U;
                    if (_local && prev < 0) prev = 0;
                    int m = prev <= U / 2 ? U : prev + Sub(i, _ref[_ws + j]);
                    if (_local && m < 0) m = 0;
                    int e = U, f = U;
                    if (gapOk)
                    {
                        if (j > 0)
                        {
                            int el = _e[row + j - 1], hl = _h[row + j - 1];
                            if (el > U / 2) e = el - _rde;
                            if (hl > U / 2) e = Math.Max(e, hl - _rdo);
                        }

                        if (i > 0)
                        {
                            int fu = _f[up + j], hu = _h[up + j];
                            if (fu > U / 2) f = fu - _rfe;
                            if (hu > U / 2) f = Math.Max(f, hu - _rfo);
                        }

                        if (_local) { e = Math.Max(e, 0); f = Math.Max(f, 0); }
                    }
                    else if (_local) { e = 0; f = 0; }

                    if (e < U / 2) e = U;
                    if (f < U / 2) f = U;
                    int hh = Math.Max(m, Math.Max(e, f));
                    if (hh < U / 2) hh = U;
                    _e[row + j] = e; _f[row + j] = f; _h[row + j] = hh;
                }
            }
        }

        // ---- the Checkpointer: stored cell values through the conversions of the gather fills

        private int Conv(int s)
        {
            if (_local) return CkI16(s);
            if (s <= Unreachable / 2) return CkMin16;
            if (_is8) return s <= -255 ? CkMin16 : s;
            return s <= -65535 ? CkMin16 : CkI16(s);
        }

        private int[] Matrix(int which)
        {
            if (which == 0) return _h;
            return which == 1 ? _e : _f;
        }

        private int Cell(int which, int r, int c) => Conv(Matrix(which)[r * _w + c]);

        /// <summary><c>Checkpointer::scoreTriangle</c> / <c>scoreSquare</c>; null = MIN_I64.</summary>
        private int? ScoreTriangle(int row, int col, int hef)
        {
            int v = Cell(hef, row, col);
            return v == CkMin16 ? null : v;
        }

        private int? ScoreSquare(int row, int col, int hef)
        {
            if ((row & _lomask) == _lomask && hef != 1)
            {
                int v = Cell(hef, row, col);
                return v == CkMin16 ? null : v;
            }

            int s = Matrix(hef)[row * _w + col]; // qcols word, converted without the int16 wrap
            if (_local) return s;
            if (_is8) return s <= -255 ? null : s;
            return s <= -65535 ? null : s;
        }

        // ---- gather (alignGatherEE8/EE16/Loc8/Loc16) and nextAlignment

        public IEnumerable<GappedHit> Alignments(bool reverse, int minsc, Func<int> minscNow, int cap, Bowtie2RandomSource rnd, DpProbe? probe = null)
        {
            var cands = new List<(int Score, int Row, int Col)>();
            bool sse8;
            if (!_local)
            {
                _is8 = minsc >= -254;
                sse8 = _is8;
                for (int c = 0; c < _w; c++)
                {
                    int s = _h[(_l - 1) * _w + c];
                    if (s > Unreachable / 2 && s >= minsc && (_is8 || s >= -65534)) cands.Add((s, _l - 1, c));
                }
            }
            else
            {
                int bias = BowtieLocalDp.LocalBias(_read, _pen, _o);
                var colMax = new int[_w];
                for (int c = 0; c < _w; c++)
                {
                    int cm = 0;
                    for (int r = 0; r < _l; r++) cm = Math.Max(cm, _h[r * _w + c]);
                    colMax[c] = cm;
                }

                bool sat = false;
                for (int c = 0; c < _w; c++)
                {
                    if (colMax[c] + bias >= 255) { sat = true; break; }
                    if (colMax[c] < minsc && colMax[c] + (long)(_w - c - 1) * _ma < minsc) break;
                }

                sse8 = !sat; _is8 = sse8;
                int ScoreOf(int c) => sse8 || colMax[c] > 0 ? colMax[c] : Unreachable;
                int nproc = _w;
                bool bailed = false;
                for (int c = 0; c < _w; c++)
                {
                    int s16 = ScoreOf(c);
                    if (s16 < minsc && Math.Max(s16, 0) + (long)(_w - c - 1) * _ma < minsc) { nproc = c + 1; bailed = true; break; }
                }

                int ngather = bailed ? nproc - 1 : nproc;
                var nbest = new Dictionary<int, List<(int Score, int Row, int Col)>>();
                for (int c = 0; c < ngather; c++)
                {
                    if (ScoreOf(c) < minsc) continue;
                    for (int r = 0; r < _l; r++)
                    {
                        int s = _h[r * _w + c];
                        if (s < minsc) continue;
                        char rc = _read[r], fc = _ref[_ws + c];
                        if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc) || rc != fc) continue; // the profile word is positive on a match only
                        int d = _l - 1 - r + c;
                        if (!nbest.TryGetValue(d, out var lst)) nbest[d] = lst = [];
                        NBestAdd(lst, (s, r, c));
                    }
                }

                foreach (var lst in nbest.Values) cands.AddRange(lst);
                int vmax = 0;
                for (int c = 0; c < nproc; c++) vmax = Math.Max(vmax, colMax[c]);
                if (vmax == 0 || vmax < minsc) yield break;
            }

            if (probe is not null) probe.Found = cands.Count > 0;
            cands.Sort((a, b) =>
            {
                if (a.Score != b.Score) return b.Score.CompareTo(a.Score);
                if (a.Row != b.Row) return b.Row.CompareTo(a.Row);
                return b.Col.CompareTo(a.Col);
            });
            int sq = Math.Max(1, _l >> 4);
            var done = new List<(int Row, int Col)>();
            int n = 0;
            foreach (var (sc, row0, col0) in cands)
            {
                if (sc < minscNow()) continue;
                if (_local)
                {
                    bool dominated = false;
                    foreach (var (r2, c2) in done)
                        if (Math.Abs(col0 - c2) <= sq && Math.Abs(row0 - r2) <= sq) { dominated = true; break; }
                    if (dominated) continue;
                }

                uint reseed;
                unchecked { reseed = rnd.NextU32() + 1; }
                GappedHit? hit = null;
                if (InitBt(row0, col0))
                    hit = TrySolution(reverse, sc, row0, col0);
                unchecked { rnd.Init(sse8 ? reseed + 1 : reseed); }
                if (_local) done.Add((row0, col0));
                if (hit is null) continue;
                n++;
                yield return hit;
                if (n > cap) yield break;
            }
        }

        /// <summary><c>NBest&lt;DpBtCandidate&gt;::add</c> with N = 2: <c>o &gt; elts[i]</c> (o sorts later = a lower score, then row, then column) inserts at i.</summary>
        private static void NBestAdd(List<(int Score, int Row, int Col)> lst, (int Score, int Row, int Col) o)
        {
            int ncur = lst.Count;
            for (int i = 0; i < 2 && i <= ncur; i++)
            {
                if (i >= ncur || CandGreater(o, lst[i]))
                {
                    lst.Insert(i, o);
                    if (lst.Count > 2) lst.RemoveAt(2);
                    return;
                }
            }
        }

        private static bool CandGreater((int Score, int Row, int Col) o, (int Score, int Row, int Col) e)
        {
            if (o.Score != e.Score) return o.Score < e.Score;
            if (o.Row != e.Row) return o.Row < e.Row;
            return o.Col < e.Col;
        }

        // ---- BtBranchTracer

        private int RefMask(int c) => BowtieRefMask(_ref[_ws + c]);

        private int ReadCode(int r) => BowtieReadCode(_read[r]);

        private bool Check(int r, int c) => r < 0 || c < 0 || _saw.Add((long)r * _w + c); // CHECK_ROW_COL: false = abort

        private CkBranch NewBranch(int row, int col, char edit, int refMask, int readCode)
            => new() { Row = row, Col = col, Edit = edit, RefMask = refMask, ReadCode = readCode, Len = edit == 'M' ? 1 : 0 };

        /// <summary><c>BtBranchTracer::initBt</c> (fill): true when a solution was recorded (not aborted on a cell of an earlier trace).</summary>
        private bool InitBt(int row, int col)
        {
            _bs = []; _path = []; _solution = null;
            int r = row, c = col, hef = 0;
            bool done = false, abort = false;
            while (!done && !abort)
            {
                if (_tri) TriangleFill(ref r, ref c, ref hef, out done, out abort);
                else SquareFill(ref r, ref c, ref hef, out done, out abort);
            }

            return !abort && _solution is not null;
        }

        private static int Select(int hefc, int mask)
        {
            int sel = -1;
            if (hefc == 0)
            {
                if ((mask & 1) != 0) sel = 0;
                else if ((mask & 8) != 0) sel = 3;
                else if ((mask & 16) != 0) sel = 4;
                else if ((mask & 2) != 0) sel = 1;
                else if ((mask & 4) != 0) sel = 2;
            }
            else if (hefc == 1)
            {
                if ((mask & 32) != 0) sel = 5;
                else if ((mask & 64) != 0) sel = 6;
            }
            else
            {
                if ((mask & 128) != 0) sel = 7;
                else if ((mask & 256) != 0) sel = 8;
            }

            return sel;
        }

        /// <summary>One <c>if(sc_x &gt;= sc_best) { if(sc_x &gt; sc_best) mask = 0; mask |= bit; sc_best = sc_x; }</c> step of the mask computation.</summary>
        private static (int Mask, int Best) Candidate(bool allowed, int value, int best, int mask, int bit)
        {
            if (!allowed || value < best) return (mask, best);
            return (value > best ? bit : mask | bit, value);
        }

        /// <summary>The H/E/F best and the move mask of one mini-fill cell (the block shared verbatim by <c>squareFill</c> and <c>triangleFill</c>); inputs are the already adjusted <c>*_c</c> values.</summary>
        private (int Best, int EBest, int FBest, int Mask) CellMask(int rowc, int colc, int hDg, int hUp, int fUp, int hLf, int eLf)
        {
            int dg = CkMin16;
            if (hDg > CkMin16) dg = CkI16(hDg + Sub(rowc, _ref[_ws + colc]));
            if (_local) dg = Math.Max(dg, 0);
            int best = dg;
            int mask = 1; // `sc_h_dg_c > MIN_I64` holds for every int16
            (mask, best) = Candidate(colc > 0, hLf, best, mask, 2);
            (mask, best) = Candidate(colc > 0, eLf, best, mask, 4);
            (mask, best) = Candidate(rowc > 0, hUp, best, mask, 8);
            (mask, best) = Candidate(rowc > 0, fUp, best, mask, 16);
            int eBest = hLf;
            if (colc > 0)
            {
                if (hLf >= eLf)
                {
                    if (hLf == eLf) mask |= 64;
                    mask |= 32;
                }
                else { eBest = eLf; mask |= 64; }
            }

            if (eBest > best) { best = eBest; mask &= ~31; }
            int fBest = hUp;
            if (rowc > 0)
            {
                if (hUp >= fUp)
                {
                    if (hUp == fUp) mask |= 256;
                    mask |= 128;
                }
                else { fBest = fUp; mask |= 256; }
            }

            if (fBest > best) { best = fBest; mask &= ~127; }
            return (best, eBest, fBest, mask);
        }

        /// <summary>One move of the backtrace with the branch bookkeeping of <c>squareFill</c> / <c>triangleFill</c>; returns the new (row, col, hef).</summary>
        private (int Row, int Col, int Hef) Move(int sel, int rowc, int colc, int hefc)
        {
            int rm = RefMask(colc), qc = ReadCode(rowc);
            var cur = _bs[^1];
            if (sel == 0)
            {
                if ((rm & (1 << qc)) == 0)
                {
                    bool empty = cur.Len == 0 && _bs.Count == 1;
                    var b = NewBranch(rowc, colc, 'M', rm, qc);
                    if (!empty) _bs.Add(b);
                    else { b.Len = 1; _bs[^1] = b; } // the initial branch is initialised in place with the mismatch edit
                }
                else cur.Len++;

                _path.Add((rowc, colc, 'M'));
                return (rowc - 1, colc - 1, 0);
            }

            if ((sel >= 1 && sel <= 2) || (sel >= 5 && sel <= 6))
            {
                _bs.Add(NewBranch(rowc, colc - 1, 'D', rm, qc));
                _path.Add((rowc, colc, 'D'));
                return (rowc, colc - 1, sel == 1 || sel == 5 ? 0 : 1);
            }

            _bs.Add(NewBranch(rowc - 1, colc, 'I', rm, qc));
            _path.Add((rowc, colc, 'I'));
            return (rowc - 1, colc, sel == 3 || sel == 7 ? 0 : 2);
        }

        private void StartBranch(int rowc, int colc)
        {
            var b = NewBranch(rowc, colc, '\0', 0, 0);
            b.Len = 0;
            _bs.Add(b);
        }

        private void SquareFill(ref int row, ref int col, ref int hef, out bool done, out bool abort)
        {
            done = abort = false;
            int xmod = col & _lomask, ymod = row & _lomask, xdiv = col >> _pp, ydiv = row >> _pp;
            int xedge = xdiv * _per, yedge = ydiv * _per;
            var sq = new (int Best, int E, int F, int Mask)[ymod + 1, xmod + 1];
            int hDgLastRow = CkMin16;
            for (int i = 0; i <= ymod; i++)
            {
                int yi = yedge + i;
                bool allow = _l - yi - 1 >= _gbar && yi >= _gbar;
                int hLfLast = CkMin16, eLfLast = CkMin16;
                for (int j = 0; j <= xmod; j++)
                {
                    int xi = xedge + j;
                    int hUpC = CkMin16, fUpC = CkMin16, hLfC = CkMin16, eLfC = CkMin16;
                    int hDg;
                    if (yi == 0) hDg = 0;
                    else if (xi == 0) hDg = _local ? 0 : CkMin16;
                    else if (i == 0 && j == 0) hDg = Cell(0, yedge - 1, xedge - 1);
                    else if (j == 0) hDg = hDgLastRow;
                    else hDg = i == 0 ? Cell(0, yedge - 1, xi - 1) : sq[i - 1, j - 1].Best;
                    int hLf = CkMin16, eLf = CkMin16;
                    if (j == 0 && xi > 0)
                    {
                        eLf = Cell(1, yi, xi - 1); hLf = Cell(0, yi, xi - 1);
                        hDgLastRow = hLf;
                    }

                    if (allow)
                    {
                        if (j == 0 && xi > 0)
                        {
                            hLfC = hLf; eLfC = eLf;
                            if (hLfC != CkMin16) hLfC = CkI16(hLfC - _rdo);
                            if (eLfC != CkMin16) eLfC = CkI16(eLfC - _rde);
                        }
                        else if (xi > 0)
                        {
                            if (hLfLast != CkMin16) hLfC = CkI16(hLfLast - _rdo);
                            if (eLfLast != CkMin16) eLfC = CkI16(eLfLast - _rde);
                        }

                        if (yi > 0)
                        {
                            int up0 = i == 0 ? Cell(0, yedge - 1, xi) : sq[i - 1, j].Best;
                            int up2 = i == 0 ? Cell(2, yedge - 1, xi) : sq[i - 1, j].F;
                            if (up0 > CkMin16) hUpC = CkI16(up0 - _rfo);
                            if (up2 > CkMin16) fUpC = CkI16(up2 - _rfe);
                        }

                        if (_local)
                        {
                            hUpC = Math.Max(hUpC, 0);
                            fUpC = Math.Max(fUpC, 0);
                            hLfC = Math.Max(hLfC, 0);
                            eLfC = Math.Max(eLfC, 0);
                        }
                    }

                    var cm = CellMask(yi, xi, hDg, hUpC, fUpC, hLfC, eLfC);
                    sq[i, j] = cm;
                    hLfLast = cm.Best; eLfLast = cm.EBest;
                }
            }

            int rowc = row, colc = col, hefc = hef;
            if (_bs.Count == 0)
            {
                if (!Check(rowc, colc)) { abort = true; row = rowc; col = colc; hef = hefc; return; }
                StartBranch(rowc, colc);
            }

            while (true)
            {
                int mask = sq[ymod, xmod].Mask;
                int sel = Select(hefc, mask);
                bool xexit = false, yexit = false;
                if (sel == 0)
                {
                    if (xmod == 0) xexit = true;
                    if (ymod == 0) yexit = true;
                    (rowc, colc, hefc) = Move(sel, rowc, colc, hefc); ymod--; xmod--;
                }
                else if ((sel >= 1 && sel <= 2) || (sel >= 5 && sel <= 6))
                {
                    if (xmod == 0) xexit = true;
                    (rowc, colc, hefc) = Move(sel, rowc, colc, hefc); xmod--;
                }
                else
                {
                    if (ymod == 0) yexit = true;
                    (rowc, colc, hefc) = Move(sel, rowc, colc, hefc); ymod--;
                }

                if (!Check(rowc, colc)) { abort = true; row = rowc; col = colc; hef = hefc; return; }
                bool inside = !xexit && !yexit;
                if (colc < 0 || rowc < 0 || (inside && _local && sq[ymod, xmod].Best == 0))
                {
                    _solution = [.. _bs]; done = true; row = rowc; col = colc; hef = hefc; return;
                }

                if (xexit || yexit)
                {
                    int? tn = rowc < 0 || colc < 0 ? 0 : ScoreSquare(rowc, colc, hefc);
                    done = false;
                    if (_local && tn == 0) { done = true; _solution = [.. _bs]; }
                    row = rowc; col = colc; hef = hefc;
                    return;
                }
            }
        }

        private void TriangleFill(ref int row, ref int col, ref int hef, out bool done, out bool abort)
        {
            done = abort = false;
            int mod = (row + col) & _lomask;
            int depth = mod + 1, breadth = depth;
            bool upperLeft = ((row + col) >> _pp) == 0;
            int rowLo = row - mod;
            int group = ((row + col) >> _pp) - 1;
            int Stored(int which, int rowi, int hefi)
            {
                int d = group * _per + _per - 2 + which;
                int cc = d - rowi;
                if (rowi < 0 || rowi >= _l || cc < 0 || cc >= _w) return CkMin16;
                return Cell(hefi, rowi, cc);
            }

            var tri = new (int Best, int E, int F, int Mask)?[depth][];
            (int Best, int E, int F, int Mask)?[]? p1 = null, p2 = null;
            for (int i = 0; i < depth; i++)
            {
                int doff = mod - i;
                var cur = new (int Best, int E, int F, int Mask)?[breadth];
                for (int j = 0; j < breadth; j++)
                {
                    int rowc = row - doff + j, cc = col - j;
                    if (rowc < 0 || rowc > _l - 1 || cc < 0 || cc > _w - 1) continue;
                    bool allow = _l - rowc - 1 >= _gbar && rowc >= _gbar;
                    int hUp = CkMin16, fUp = CkMin16, hLf = CkMin16, eLf = CkMin16;
                    if (allow)
                    {
                        if (rowc > 0)
                        {
                            int a0, a2;
                            if (i == 0)
                            {
                                a0 = upperLeft ? CkMin16 : Stored(1, rowLo - 1 + j, 0);
                                a2 = upperLeft ? CkMin16 : Stored(1, rowLo - 1 + j, 2);
                            }
                            else
                            {
                                a0 = p1![j]!.Value.Best;
                                a2 = p1[j]!.Value.F;
                            }
                            if (a0 > CkMin16) { hUp = CkI16(a0 - _rfo); if (_local) hUp = Math.Max(hUp, 0); }
                            if (a2 > CkMin16) { fUp = CkI16(a2 - _rfe); if (_local) fUp = Math.Max(fUp, 0); }
                        }

                        if (cc > 0)
                        {
                            int b0, b1;
                            if (i == 0)
                            {
                                b0 = upperLeft ? CkMin16 : Stored(1, rowLo + j, 0);
                                b1 = upperLeft ? CkMin16 : Stored(1, rowLo + j, 1);
                            }
                            else
                            {
                                b0 = p1![j + 1]!.Value.Best;
                                b1 = p1[j + 1]!.Value.E;
                            }
                            if (b0 > CkMin16) { hLf = CkI16(b0 - _rdo); if (_local) hLf = Math.Max(hLf, 0); }
                            if (b1 > CkMin16) { eLf = CkI16(b1 - _rde); if (_local) eLf = Math.Max(eLf, 0); }
                        }
                    }

                    int hDg;
                    if (rowc > 0 && cc > 0)
                    {
                        if (i == 0) hDg = upperLeft ? CkMin16 : Stored(0, rowLo - 1 + j, 0);
                        else if (i == 1) hDg = upperLeft ? CkMin16 : Stored(1, rowLo + j, 0);
                        else hDg = p2![j + 1]!.Value.Best;
                    }
                    else hDg = 0;
                    if (cc == 0 && rowc > 0 && !_local) hDg = CkMin16;
                    cur[j] = CellMask(rowc, cc, hDg, hUp, fUp, hLf, eLf);
                }

                tri[i] = cur;
                if (i < depth - 1) { breadth--; p2 = p1; p1 = cur; }
            }

            int rowC = row, colC = col, hefc = hef;
            if (_bs.Count == 0)
            {
                if (!Check(rowC, colC)) { abort = true; return; }
                StartBranch(rowC, colC);
            }

            int idxOrig = (row + col) >> _pp;
            while (true)
            {
                int m = (rowC + colC) & _lomask;
                var cell = tri[m][rowC - rowLo - m]!.Value;
                int sel = Select(hefc, cell.Mask);
                (rowC, colC, hefc) = Move(sel, rowC, colC, hefc);
                if (!Check(rowC, colC)) { abort = true; row = rowC; col = colC; hef = hefc; return; }
                int modNew = (rowC + colC) & _lomask;
                int idx = (rowC + colC) >> _pp;
                bool curNew = colC >= 0 && rowC >= 0 && idx == idxOrig;
                bool hitNewTri = idx < idxOrig && colC >= 0 && rowC >= 0;
                if (colC < 0 || rowC < 0 || (curNew && _local && tri[modNew][rowC - rowLo - modNew]!.Value.Best == 0))
                {
                    _solution = [.. _bs]; done = true; row = rowC; col = colC; hef = hefc; return;
                }

                if (hitNewTri)
                {
                    int? tn = rowC < 0 || colC < 0 ? 0 : ScoreTriangle(rowC, colC, hefc);
                    done = false;
                    if (_local && tn == 0) { done = true; _solution = [.. _bs]; }
                    row = rowC; col = colC; hef = hefc;
                    return;
                }
            }
        }

        /// <summary><c>BtBranchTracer::trySolution</c> (lookForOlap false): N ceiling over the mismatch edits, a branch cell on a core diagonal, then the alignment.</summary>
        private GappedHit? TrySolution(bool reverse, int score, int row0, int col0)
        {
            var sol = _solution!;
            int ns = 0;
            foreach (var b in sol)
                if (b.Edit == 'M' && (b.ReadCode == 4 || b.RefMask == 16)) ns++;
            if (ns > _nCeil) return null;
            bool core = false;
            foreach (var b in sol)
            {
                int dg = b.Col - b.Row + _triml;
                if (dg >= 0 && dg >= _corel && dg <= _corer) core = true;
            }

            if (!core) return null;
            var last = sol[^1];
            int off = last.Col + 1 - last.Len, trimBeg = last.Row + 1 - last.Len;
            var hit = new GappedHit { Reverse = reverse, Score = score, RefStart = _ws + off, RefEnd = _ws + col0 + 1, ReadStart = _local ? trimBeg : 0 };
            var ops = new List<char>();
            var cells = new List<(int Row, int Col)>();
            foreach (var (r, c, op) in _path)
            {
                ops.Add(op);
                if (op == 'M') cells.Add((r, c));
            }

            ops.Reverse(); cells.Reverse();
            if (_local && trimBeg > 0) hit.Ops.Add(('S', trimBeg));
            foreach (char op in ops)
            {
                if (hit.Ops.Count > 0 && hit.Ops[^1].Op == op) hit.Ops[^1] = (op, hit.Ops[^1].Length + 1);
                else hit.Ops.Add((op, 1));
            }

            if (_local && row0 < _l - 1) hit.Ops.Add(('S', _l - 1 - row0));
            foreach (var (r, c) in cells)
            {
                int refPos = _ws + c;
                hit.Cells.Add((r, refPos));
                char rc = _read[r], fc = _ref[refPos];
                bool ambiguous = !IsUnambiguousBase(rc) || !IsUnambiguousBase(fc);
                if (ambiguous) hit.NColumns++;
                else if (rc == fc) hit.Matches++;
                if (_local && (ambiguous || rc != fc)) hit.FirstMismatchRow = Math.Min(hit.FirstMismatchRow, r);
            }

            return hit;
        }
    }

    #endregion
}
