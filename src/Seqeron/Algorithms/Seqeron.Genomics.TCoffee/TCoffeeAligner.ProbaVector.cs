// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.TCoffee;

using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAligner;

// =====================================================================================================================
// The forward and backward recursions of the pair-HMM (`forward_proba_pair_wise` / `backward_proba_pair_wise` of T-Coffee 13.41, `ComputeForwardMatrix` / `ComputeBackwardMatrix` of ProbCons 1.12), exact and faster
// (B09 WP108, R14-16b). The float operations are the program's, on the same operands, in the same order; only the order in which independent cells are visited and the width of the instruction change, so
// every cell of both matrices is bit-identical to the cell-by-cell loop (SequenceAligner_ProbaVector_Tests compares the matrices bit by bit with that loop on random inputs).
//   * Cell (i, j) depends on (i - 1, j - 1) (match state), (i - 1, j) and (i, j - 1) (insert states), all on earlier anti-diagonals d = i + j, so the cells of one anti-diagonal are independent: the recursion runs
//     diagonal by diagonal with the cells of a diagonal as SIMD lanes (the forward recursion up the diagonals, the backward recursion down them). The insert-Y recursion along a row, a chain of dependent
//     log-sums that no vector can widen, is no longer a chain.
//   * The states live in planar diagonal-major arrays while the recursion runs (a diagonal is contiguous, its neighbours are the same index or one below), the emission of the match state is converted to the
//     same layout, the insert-Y emissions are read in reverse (their column falls along the diagonal); the result is written to the interleaved row-major matrix of the program (every state of every cell,
//     for the training) or, for the posterior probabilities that read only the match state and the total probability, to one row-major plane of the match state.
//   * Cells that are not a full vector group (the boundary cells of the matrix, the start cells with their initial distribution, the remainder of a diagonal) go through the one scalar cell function of the
//     recursion, the same code as the vector path lane by lane.
//   * LOG_ADD / LOG_PLUS_EQUALS (util.c) per lane: the smaller and the larger operand by a compare and two selects, the underflow tests, and LOOKUP as the four polynomials of the program picked by the segment
//     of the argument (selects of the coefficient vectors, then Horner's scheme without fused multiply-add).
// =====================================================================================================================

public static partial class TCoffeeAligner
{
    private static readonly int TcLanes = Vector<float>.Count;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Vector<float> TcLookupV(Vector<float> x)
    {
        var le1 = Vector.LessThanOrEqual(x, new Vector<float>(1.00f));
        var le2 = Vector.LessThanOrEqual(x, new Vector<float>(2.50f));
        var le3 = Vector.LessThanOrEqual(x, new Vector<float>(4.50f));
        ref float t = ref MemoryMarshal.GetArrayDataReference(TcLookupCoefficients);
        // segment of the argument: <= 1, <= 2.5, <= 4.5, above (a NaN fails every test and takes the last one, as in the scalar chain)
        var a = Vector.ConditionalSelect(le1, new Vector<float>(Unsafe.Add(ref t, 0)), Vector.ConditionalSelect(le2, new Vector<float>(Unsafe.Add(ref t, 4)), Vector.ConditionalSelect(le3, new Vector<float>(Unsafe.Add(ref t, 8)), new Vector<float>(Unsafe.Add(ref t, 12)))));
        var b = Vector.ConditionalSelect(le1, new Vector<float>(Unsafe.Add(ref t, 1)), Vector.ConditionalSelect(le2, new Vector<float>(Unsafe.Add(ref t, 5)), Vector.ConditionalSelect(le3, new Vector<float>(Unsafe.Add(ref t, 9)), new Vector<float>(Unsafe.Add(ref t, 13)))));
        var c = Vector.ConditionalSelect(le1, new Vector<float>(Unsafe.Add(ref t, 2)), Vector.ConditionalSelect(le2, new Vector<float>(Unsafe.Add(ref t, 6)), Vector.ConditionalSelect(le3, new Vector<float>(Unsafe.Add(ref t, 10)), new Vector<float>(Unsafe.Add(ref t, 14)))));
        var d = Vector.ConditionalSelect(le1, new Vector<float>(Unsafe.Add(ref t, 3)), Vector.ConditionalSelect(le2, new Vector<float>(Unsafe.Add(ref t, 7)), Vector.ConditionalSelect(le3, new Vector<float>(Unsafe.Add(ref t, 11)), new Vector<float>(Unsafe.Add(ref t, 15)))));
        return ((a * x + b) * x + c) * x + d;
    }

    /// <summary><see cref="TcLogAdd"/> on every lane.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Vector<float> TcLogAddV(Vector<float> x, Vector<float> y)
    {
        var less = Vector.LessThan(x, y);
        var lo = Vector.ConditionalSelect(less, x, y);
        var hi = Vector.ConditionalSelect(less, y, x);
        var d = hi - lo;
        var keepHi = Vector.BitwiseOr(Vector.Equals(lo, new Vector<float>(TcLogZero)), Vector.GreaterThanOrEqual(d, new Vector<float>(TcLogUnderflowThreshold)));
        return Vector.ConditionalSelect(keepHi, hi, TcLookupV(d) + lo);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Vector<float> Load(float[] a, int index) => Vector.LoadUnsafe(ref MemoryMarshal.GetArrayDataReference(a), (nuint)index);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void Store(Vector<float> v, float[] a, int index) => v.StoreUnsafe(ref MemoryMarshal.GetArrayDataReference(a), (nuint)index);

    private const int TcTile = 32;

    /// <summary>
    /// The pair-HMM of one pair for the diagonal recursions: the anti-diagonals of the (I + 1) x (J + 1) matrix (diagonal d holds the cells (i, d - i) for i = Lo[d] .. min(I, d), stored one after the other from
    /// Off[d]), the tables of the model as flat arrays, the match-state emission in diagonal order, and the planar state arrays (state s at <c>s * Cells</c>).
    /// </summary>
    private sealed class TcPairHmm : IDisposable
    {
        private readonly int _I, _J, _nmt, _nis, _width, _cells;
        private readonly int[] _lo, _off;
        private readonly float[] _init, _tp, _ins0, _ins1, _matchProb;
        private readonly int _tpStride, _ins0Stride, _ins1Stride;
        private readonly float[][] _ins1Reversed;
        private float[]? _matchByDiagonal;
        private float[]? _states;

        public TcPairHmm(int I, int J, int nmt, int nis, TcProbaModel m, float[] matchProb, float[][,] insProb)
        {
            if (I < 1 || J < 1)
                throw new ArgumentOutOfRangeException(I < 1 ? nameof(I) : nameof(J), "The pair-HMM needs two non-empty sequences.");
            _ = checked((int)(((long)I + 1) * (J + 1) * nmt));
            (_I, _J, _nmt, _nis, _width, _matchProb) = (I, J, nmt, nis, J + 1, matchProb);
            _init = m.InitialDistribution;
            // flat copies of the two-dimensional tables, so the inner loops have no multi-dimensional index arithmetic
            _tp = FlattenTrans(m.TransProb, out _tpStride);
            _ins0 = FlattenIns(insProb[0], out _ins0Stride);
            _ins1 = FlattenIns(insProb[1], out _ins1Stride);
            // the insert-Y emissions reversed, reversed[k][J - j] = ins1[k * stride + j]: along a diagonal the column j falls while the row i rises
            _ins1Reversed = new float[nis][];
            for (int k = 0; k < nis; k++)
            {
                _ins1Reversed[k] = new float[J + 1];
                for (int j = 0; j <= J; j++)
                    _ins1Reversed[k][J - j] = _ins1[k * _ins1Stride + j];
            }

            int n = I + J + 1, at = 0;
            _lo = new int[n];
            _off = new int[n];
            for (int d = 0; d < n; d++)
            {
                _lo[d] = Math.Max(0, d - J);
                _off[d] = at;
                at += Math.Min(I, d) - _lo[d] + 1;
            }

            _cells = at;
        }

        /// <summary>Position of cell (i, j) in a diagonal-major array.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int At(int i, int j)
        {
            int d = i + j;
            return _off[d] + i - _lo[d];
        }

        public void Dispose()
        {
            if (_matchByDiagonal is not null)
                System.Buffers.ArrayPool<float>.Shared.Return(_matchByDiagonal);
            if (_states is not null)
                System.Buffers.ArrayPool<float>.Shared.Return(_states);
            _matchByDiagonal = _states = null;
        }

        private void PrepareStates()
        {
            if (_matchByDiagonal is null)
            {
                _matchByDiagonal = System.Buffers.ArrayPool<float>.Shared.Rent(_cells);
                RowsToDiagonals(_matchProb, _matchByDiagonal);
            }

            _states ??= System.Buffers.ArrayPool<float>.Shared.Rent(checked(_nmt * _cells));
        }

        /// <summary>Row-major (I + 1) x (J + 1) array to diagonal-major order, in square tiles visited along their anti-diagonals (the destination is then written in order, the source tile stays in the cache).</summary>
        private void RowsToDiagonals(float[] source, float[] destination)
        {
            for (int ib = 0; ib <= _I; ib += TcTile)
                for (int jb = 0; jb <= _J; jb += TcTile)
                {
                    int iEnd = Math.Min(ib + TcTile, _I + 1), jEnd = Math.Min(jb + TcTile, _width);
                    for (int d = ib + jb; d <= iEnd + jEnd - 2; d++)
                    {
                        int iFirst = Math.Max(ib, d - jEnd + 1), iLast = Math.Min(iEnd - 1, d - jb);
                        int to = _off[d] + iFirst - _lo[d], from = iFirst * _width + (d - iFirst);
                        for (int i = iFirst; i <= iLast; i++, to++, from += _width - 1)
                            destination[to] = source[from];
                    }
                }
        }

        /// <summary>
        /// The planar diagonal-major states of <c>states</c> to <paramref name="matrix"/>: cell (i, j) holds the states <paramref name="first"/> .. <paramref name="first"/> + <paramref name="count"/> - 1 at
        /// <c>count * (i * (J + 1) + j) + state - first</c> (all states: the interleaved matrix of the program; one state: a plane). Square tiles; inside a tile the cells are visited along their
        /// anti-diagonals (the source is then read in order, the destination tile is small enough to stay in the cache).
        /// </summary>
        private void DiagonalsToRows(float[] matrix, int first, int count)
        {
            ref float source = ref MemoryMarshal.GetArrayDataReference(_states!);
            ref float target = ref MemoryMarshal.GetArrayDataReference(matrix);
            for (int ib = 0; ib <= _I; ib += TcTile)
                for (int jb = 0; jb <= _J; jb += TcTile)
                {
                    int iEnd = Math.Min(ib + TcTile, _I + 1), jEnd = Math.Min(jb + TcTile, _width);
                    for (int d = ib + jb; d <= iEnd + jEnd - 2; d++)
                    {
                        int iFirst = Math.Max(ib, d - jEnd + 1), iLast = Math.Min(iEnd - 1, d - jb);
                        int from = _off[d] + iFirst - _lo[d] + first * _cells, to = count * (iFirst * _width + (d - iFirst)), step = count * (_width - 1);
                        for (int i = iFirst; i <= iLast; i++, from++, to += step)
                            for (int s = 0; s < count; s++)
                                Unsafe.Add(ref target, to + s) = Unsafe.Add(ref source, from + s * _cells);
                    }
                }
        }

        /// <summary>The value of state <paramref name="state"/> of cell (i, j) after <see cref="Forward"/> or <see cref="Backward"/>.</summary>
        public float State(int i, int j, int state) => _states![state * _cells + At(i, j)];

        /// <summary>The forward matrix: <c>forward_proba_pair_wise</c> / <c>ComputeForwardMatrix</c>, in <see cref="State"/>.</summary>
        public void Forward()
        {
            PrepareStates();
            var f = _states!;
            int I = _I, J = _J, nmt = _nmt, nis = _nis, sc = _cells, tpStride = _tpStride, ins0Stride = _ins0Stride, ins1Stride = _ins1Stride;
            var tp = _tp;
            var ins0 = _ins0;
            var lanes = TcLanes;

            // one cell, the program's loop body: `if (i > 1 || j > 1)` (the cells (0, 0), (0, 1), (1, 0), (1, 1) are not computed), the match state from the diagonal neighbour, the insert-X states from the
            // cell above, the insert-Y states from the cell to the left; the start cells then hold the initial distribution
            void Cell(int i, int j)
            {
                int at = At(i, j);
                bool compute = i > 1 || j > 1;
                if (compute && i > 0 && j > 0)
                {
                    int from = At(i - 1, j - 1);
                    float acc = f[from] + tp[0];
                    for (int k = 1; k < nmt; k++)
                        TcLogPlusEquals(ref acc, f[k * sc + from] + tp[k * tpStride]);
                    f[at] = acc + _matchProb[i * _width + j];
                }
                else
                {
                    f[at] = TcLogZero;
                }

                for (int k = 0; k < nis; k++)
                {
                    int x = 2 * k + 1, y = 2 * k + 2;
                    if (compute && i > 0)
                    {
                        int up = At(i - 1, j);
                        f[x * sc + at] = ins0[k * ins0Stride + i] + TcLogAdd(f[up] + tp[x], f[x * sc + up] + tp[x * tpStride + x]);
                    }
                    else
                    {
                        f[x * sc + at] = TcLogZero;
                    }

                    if (compute && j > 0)
                    {
                        int left = At(i, j - 1);
                        f[y * sc + at] = _ins1[k * ins1Stride + j] + TcLogAdd(f[left] + tp[y], f[y * sc + left] + tp[y * tpStride + y]);
                    }
                    else
                    {
                        f[y * sc + at] = TcLogZero;
                    }
                }

                if (i == 1 && j == 1)
                    f[at] = _init[0] + _matchProb[J + 2];
                else if (i == 1 && j == 0)
                    for (int k = 0; k < nis; k++)
                        f[(2 * k + 1) * sc + at] = _init[2 * k + 1] + ins0[k * ins0Stride + 1];
                else if (i == 0 && j == 1)
                    for (int k = 0; k < nis; k++)
                        f[(2 * k + 2) * sc + at] = _init[2 * k + 2] + _ins1[k * ins1Stride + 1];
            }

            for (int d = 0; d <= I + J; d++)
            {
                AlignmentCancellation.ThrowIfRequested();
                int lo = _lo[d], hi = Math.Min(I, d);
                // the interior of a diagonal (row and column both above 0) from the third diagonal on: whole vector groups, then the remainder cell by cell
                int first = d >= 3 ? Math.Max(1, lo) : hi + 1, last = d >= 3 ? Math.Min(I, d - 1) : hi;
                int i = first;
                if (d >= 3 && last - first + 1 >= lanes)
                {
                    int cur0 = _off[d] - _lo[d], m2 = _off[d - 2] - _lo[d - 2] - 1, a1 = _off[d - 1] - _lo[d - 1] - 1, b1 = _off[d - 1] - _lo[d - 1];
                    for (; i + lanes - 1 <= last; i += lanes)
                    {
                        int cur = cur0 + i, from = m2 + i, up = a1 + i, left = b1 + i;
                        var acc = Load(f, from) + new Vector<float>(tp[0]);
                        for (int k = 1; k < nmt; k++)
                            acc = TcLogAddV(acc, Load(f, k * sc + from) + new Vector<float>(tp[k * tpStride]));
                        Store(acc + Load(_matchByDiagonal!, cur), f, cur);
                        var above0 = Load(f, up);
                        var left0 = Load(f, left);
                        for (int k = 0; k < nis; k++)
                        {
                            int x = 2 * k + 1, y = 2 * k + 2;
                            Store(Load(ins0, k * ins0Stride + i) + TcLogAddV(above0 + new Vector<float>(tp[x]), Load(f, x * sc + up) + new Vector<float>(tp[x * tpStride + x])), f, x * sc + cur);
                            Store(Load(_ins1Reversed[k], J - d + i) + TcLogAddV(left0 + new Vector<float>(tp[y]), Load(f, y * sc + left) + new Vector<float>(tp[y * tpStride + y])), f, y * sc + cur);
                        }
                    }
                }

                // cells outside the vector groups: the boundary cells of the matrix, the early diagonals, the remainder
                if (d < 3)
                {
                    for (int r = lo; r <= hi; r++)
                        Cell(r, d - r);
                }
                else
                {
                    if (lo == 0)
                        Cell(0, d);
                    if (d <= I)
                        Cell(d, 0);
                    for (; i <= last; i++)
                        Cell(i, d - i);
                }
            }
        }

        /// <summary>The backward matrix: <c>backward_proba_pair_wise</c> / <c>ComputeBackwardMatrix</c>, in <see cref="State"/>.</summary>
        /// <param name="endMatch">T-Coffee's copy of the pair-HMM adds the emission of the last cell to the match state of the start value; ProbCons 1.12 does not.</param>
        public void Backward(bool endMatch)
        {
            PrepareStates();
            var b = _states!;
            int I = _I, J = _J, nmt = _nmt, nis = _nis, sc = _cells, tpStride = _tpStride, ins0Stride = _ins0Stride, ins1Stride = _ins1Stride;
            var tp = _tp;
            var ins0 = _ins0;
            var lanes = TcLanes;

            // one cell, the program's loop body from the last cell up: the diagonal neighbour feeds every state (`i < I && j < J`), the cell below the match state and the insert-X states (`i < I`), the cell to the
            // right the match state and the insert-Y states (`j < J`); the last cell holds the initial distribution
            void Cell(int i, int j)
            {
                int at = At(i, j);
                if (i == I && j == J)
                {
                    for (int k = 0; k < nmt; k++)
                        b[k * sc + at] = _init[k];
                    if (endMatch)
                        b[at] += _matchProb[(I + 1) * (J + 1) - 1];
                    return;
                }

                for (int k = 0; k < nmt; k++)
                    b[k * sc + at] = TcLogZero;
                if (i < I && j < J)
                {
                    float probXY = b[At(i + 1, j + 1)] + _matchProb[(i + 1) * _width + j + 1];
                    for (int k = 0; k < nmt; k++)
                        TcLogPlusEquals(ref b[k * sc + at], probXY + tp[k * tpStride]);
                }

                if (i < I)
                {
                    int below = At(i + 1, j);
                    for (int k = 0; k < nis; k++)
                    {
                        int x = 2 * k + 1;
                        TcLogPlusEquals(ref b[at], b[x * sc + below] + ins0[k * ins0Stride + i + 1] + tp[x]);
                        TcLogPlusEquals(ref b[x * sc + at], b[x * sc + below] + ins0[k * ins0Stride + i + 1] + tp[x * tpStride + x]);
                    }
                }

                if (j < J)
                {
                    int right = At(i, j + 1);
                    for (int k = 0; k < nis; k++)
                    {
                        int y = 2 * k + 2;
                        TcLogPlusEquals(ref b[at], b[y * sc + right] + _ins1[k * ins1Stride + j + 1] + tp[y]);
                        TcLogPlusEquals(ref b[y * sc + at], b[y * sc + right] + _ins1[k * ins1Stride + j + 1] + tp[y * tpStride + y]);
                    }
                }
            }

            Span<Vector<float>> acc = stackalloc Vector<float>[nmt];
            for (int d = I + J; d >= 0; d--)
            {
                AlignmentCancellation.ThrowIfRequested();
                int lo = _lo[d], hi = Math.Min(I, d);
                // the interior of a diagonal: the cells with a cell below, to the right and diagonally (i < I, j < J); the cell of the last column (j = J) and of the last row (i = I) are the boundary
                int first = Math.Max(0, d - J + 1), last = Math.Min(I - 1, d);
                int i = first;
                if (d + 2 <= I + J && last - first + 1 >= lanes)
                {
                    int cur0 = _off[d] - _lo[d], diag0 = _off[d + 2] - _lo[d + 2] + 1, side0 = _off[d + 1] - _lo[d + 1];
                    var zero = new Vector<float>(TcLogZero);
                    for (; i + lanes - 1 <= last; i += lanes)
                    {
                        int cur = cur0 + i, diagonal = diag0 + i, below = side0 + i + 1, right = side0 + i;
                        // the diagonal neighbour feeds every state
                        var probXY = Load(b, diagonal) + Load(_matchByDiagonal!, diagonal);
                        for (int k = 0; k < nmt; k++)
                            acc[k] = TcLogAddV(zero, probXY + new Vector<float>(tp[k * tpStride]));
                        // the cell below: match state and insert-X states
                        for (int k = 0; k < nis; k++)
                        {
                            int x = 2 * k + 1;
                            var v = Load(b, x * sc + below) + Load(ins0, k * ins0Stride + i + 1);
                            acc[0] = TcLogAddV(acc[0], v + new Vector<float>(tp[x]));
                            acc[x] = TcLogAddV(acc[x], v + new Vector<float>(tp[x * tpStride + x]));
                        }

                        // the cell to the right: match state and insert-Y states
                        for (int k = 0; k < nis; k++)
                        {
                            int y = 2 * k + 2;
                            var v = Load(b, y * sc + right) + Load(_ins1Reversed[k], J - d + i - 1);
                            acc[0] = TcLogAddV(acc[0], v + new Vector<float>(tp[y]));
                            acc[y] = TcLogAddV(acc[y], v + new Vector<float>(tp[y * tpStride + y]));
                        }

                        for (int k = 0; k < nmt; k++)
                            Store(acc[k], b, k * sc + cur);
                    }
                }

                // cells outside the vector groups: the last column, the remainder, the last row (each cell exactly once; the last cell is the one of both boundaries)
                for (int r = lo; r < first; r++)
                    Cell(r, d - r);
                for (; i <= last; i++)
                    Cell(i, d - i);
                for (int r = Math.Max(last + 1, first); r <= hi; r++)
                    Cell(r, d - r);
            }
        }

        /// <summary>The interleaved row-major matrix of every state of every cell (the layout of the program: cell (i, j) holds its states at <c>nmt * (i * (J + 1) + j) + state</c>).</summary>
        public float[] ToInterleaved()
        {
            var matrix = GC.AllocateUninitializedArray<float>(checked(_nmt * (_I + 1) * _width));
            DiagonalsToRows(matrix, 0, _nmt);
            return matrix;
        }

        /// <summary>One row-major plane of a state: <c>plane[i * (J + 1) + j]</c>.</summary>
        public float[] ToPlane(int state)
        {
            var plane = GC.AllocateUninitializedArray<float>((_I + 1) * _width);
            DiagonalsToRows(plane, state, 1);
            return plane;
        }
    }

    internal static float[] TcProbaForward(int I, int J, int nmt, int nis, TcProbaModel m, float[] matchProb, float[][,] insProb)
    {
        using var hmm = new TcPairHmm(I, J, nmt, nis, m, matchProb, insProb);
        hmm.Forward();
        return hmm.ToInterleaved();
    }

    internal static float[] TcProbaBackward(int I, int J, int nmt, int nis, TcProbaModel m, float[] matchProb, float[][,] insProb, bool endMatch = true)
    {
        using var hmm = new TcPairHmm(I, J, nmt, nis, m, matchProb, insProb);
        hmm.Backward(endMatch);
        return hmm.ToInterleaved();
    }

    /// <summary>
    /// <c>ComputeForwardMatrix</c> + <c>ComputeBackwardMatrix</c> + <c>ComputeTotalProbability</c> for the readers that need only the match state: the forward and the backward value of the match state of every cell
    /// (row-major planes, <c>plane[i * (J + 1) + j]</c>, the values of the match state of <see cref="TcProbaForward"/> / <see cref="TcProbaBackward"/>) and the total probability, without the interleaved matrices.
    /// </summary>
    internal static float TcProbaMatchPlanes(int I, int J, int nmt, int nis, TcProbaModel m, float[] matchProb, float[][,] insProb, bool endMatch, out float[] forwardMatch, out float[] backwardMatch)
    {
        using var hmm = new TcPairHmm(I, J, nmt, nis, m, matchProb, insProb);
        hmm.Forward();
        forwardMatch = hmm.ToPlane(0);
        // the total reads the start cells and the last cell of both matrices: the forward values now, the backward values after the backward recursion has replaced the states
        var forwardAt = new Dictionary<(int, int, int), float>();
        foreach (var (i, j, s) in TcProbaTotalCells(I, J, nmt, nis))
            forwardAt[(i, j, s)] = hmm.State(i, j, s);
        hmm.Backward(endMatch);
        backwardMatch = hmm.ToPlane(0);
        return TcProbaTotal(I, J, nmt, nis, (i, j, s) => forwardAt[(i, j, s)] + hmm.State(i, j, s));
    }
}
