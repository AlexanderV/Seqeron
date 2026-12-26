// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.TCoffee;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP108, F400, R14-16b): the pair-HMM forward and backward recursions of the T-Coffee / ProbCons port (<see cref="TCoffeeAligner.TcProbaForward"/>, <see cref="TCoffeeAligner.TcProbaBackward"/>,
/// <see cref="TCoffeeAligner.TcProbaMatchPlanes"/>) run on the anti-diagonals with SIMD lanes (SequenceAligner pair-HMM; see TCoffeeAligner.ProbaVector.cs). The speed-up is exact: every state of every cell, and the total
/// probability, equal BIT FOR BIT the cell-by-cell recursion of the program that it replaces (kept below verbatim, with the program's branching <c>LOG_ADD</c> and polynomial <c>LOOKUP</c>), on random models, random
/// emissions (log-zero cells and arguments exactly on the segment borders of LOOKUP included), every size from 1 x 1 up, both ends of the backward initialisation, one and two insert states.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_ProbaVector_Tests
{
    /// <summary>The cell-by-cell recursions of T-Coffee 13.41 / ProbCons 1.12 as they were before the diagonal recursions (WP78 form: flat tables, branching LOG_ADD).</summary>
    private static class Reference
    {
        private static float[] FlattenTrans(float[,] table, out int stride)
        {
            int rows = table.GetLength(0), cols = table.GetLength(1);
            stride = cols;
            var flat = new float[rows * cols];
            for (int r = 0; r < rows; r++)
                for (int c = 0; c < cols; c++)
                    flat[r * cols + c] = table[r, c];
            return flat;
        }

        private static float[] FlattenIns(float[,] table, out int stride) => FlattenTrans(table, out stride);

        private static float Lookup(float x)
        {
            if (x <= 1.00f) return ((-0.009350833524763f * x + 0.130659527668286f) * x + 0.498799810682272f) * x + 0.693203116424741f;
            if (x <= 2.50f) return ((-0.014532321752540f * x + 0.139942324101744f) * x + 0.495635523139337f) * x + 0.692140569840976f;
            if (x <= 4.50f) return ((-0.004605031767994f * x + 0.063427417320019f) * x + 0.695956496475118f) * x + 0.514272634594009f;
            return ((-0.000458661602210f * x + 0.009695946122598f) * x + 0.930734667215156f) * x + 0.168037164329057f;
        }

            /// <summary><c>LOG_PLUS_EQUALS</c> (util.c).</summary>
        private static void LogPlusEquals(ref float x, float y)
        {
            if (x < y)
                x = (x == TCoffeeAligner.TcLogZero || y - x >= 7.50f) ? y : Lookup(y - x) + x;
            else
                x = (y == TCoffeeAligner.TcLogZero || x - y >= 7.50f) ? x : Lookup(x - y) + y;
        }

        public static float LogAddForTests(float x, float y) => LogAdd(x, y);

        /// <summary><c>LOG_ADD</c> (util.c).</summary>
        private static float LogAdd(float x, float y)
        {
            if (x < y) return (x == TCoffeeAligner.TcLogZero || y - x >= 7.50f) ? y : Lookup(y - x) + x;
            return (y == TCoffeeAligner.TcLogZero || x - y >= 7.50f) ? x : Lookup(x - y) + y;
        }

        public static float[] Forward(int I, int J, int nmt, int nis, TCoffeeAligner.TcProbaModel m, float[] matchProb, float[][,] insProb)
        {
            int l = checked((int)(((long)I + 1) * (J + 1) * nmt));
            var forward = new float[l];
            Array.Fill(forward, TCoffeeAligner.TcLogZero);
            var init = m.InitialDistribution;
            // B09 WP78 (R14-16): flat copies of the two-dimensional tables, so the inner loop has no multi-dimensional index arithmetic; the float operations are the same, in the same order
            var tp = FlattenTrans(m.TransProb, out int tpStride);
            var ins0 = FlattenIns(insProb[0], out int ins0Stride);
            var ins1 = FlattenIns(insProb[1], out int ins1Stride);

            forward[0 + nmt * (1 * (J + 1) + 1)] = init[0] + matchProb[J + 2];
            for (int k = 0; k < nis; k++)
            {
                forward[2 * k + 1 + nmt * (1 * (J + 1) + 0)] = init[2 * k + 1] + ins0[k * ins0Stride + 1];
                forward[2 * k + 2 + nmt * (0 * (J + 1) + 1)] = init[2 * k + 2] + ins1[k * ins1Stride + 1];
            }

            int ij = 0, i1j = -J - 1, ij1 = -1, i1j1 = -J - 2;
            ij *= nmt;
            i1j *= nmt;
            ij1 *= nmt;
            i1j1 *= nmt;
            int mIdx = 0;
            for (int i = 0; i <= I; i++)
                for (int j = 0; j <= J; j++, mIdx++)
                {
                                    if (i > 1 || j > 1)
                    {
                        if (i > 0 && j > 0)
                        {
                            forward[0 + ij] = forward[0 + i1j1] + tp[0];
                            for (int k = 1; k < nmt; k++)
                                LogPlusEquals(ref forward[0 + ij], forward[k + i1j1] + tp[k * tpStride]);
                            forward[0 + ij] += matchProb[mIdx];
                        }

                        if (i > 0)
                            for (int k = 0; k < nis; k++)
                                forward[2 * k + 1 + ij] = ins0[k * ins0Stride + i] + LogAdd(forward[0 + i1j] + tp[2 * k + 1], forward[2 * k + 1 + i1j] + tp[(2 * k + 1) * tpStride + 2 * k + 1]);

                        if (j > 0)
                            for (int k = 0; k < nis; k++)
                                forward[2 * k + 2 + ij] = ins1[k * ins1Stride + j] + LogAdd(forward[0 + ij1] + tp[2 * k + 2], forward[2 * k + 2 + ij1] + tp[(2 * k + 2) * tpStride + 2 * k + 2]);
                    }

                    ij += nmt;
                    i1j += nmt;
                    ij1 += nmt;
                    i1j1 += nmt;
                }

            return forward;
        }

        public static float[] Backward(int I, int J, int nmt, int nis, TCoffeeAligner.TcProbaModel m, float[] matchProb, float[][,] insProb, bool endMatch = true)
        {
            int l = checked((int)(((long)I + 1) * (J + 1) * nmt));
            var backward = new float[l];
            Array.Fill(backward, TCoffeeAligner.TcLogZero);
            var init = m.InitialDistribution;
            var tp = FlattenTrans(m.TransProb, out int tpStride);
            var ins0 = FlattenIns(insProb[0], out int ins0Stride);
            var ins1 = FlattenIns(insProb[1], out int ins1Stride);

            for (int k = 0; k < nmt; k++)
                backward[nmt * ((I + 1) * (J + 1) - 1) + k] = init[k];
            // T-Coffee's copy of the pair-HMM adds the emission of the last cell to the match state's start value; ProbCons 1.12 does not (endMatch = false)
            if (endMatch) backward[nmt * ((I + 1) * (J + 1) - 1) + 0] += matchProb[(I + 1) * (J + 1) - 1];

            int ij = (I + 1) * (J + 1) - 1;
            int i1j = ij + J + 1;
            int ij1 = ij + 1;
            int i1j1 = ij + J + 2;
            ij *= nmt;
            i1j *= nmt;
            ij1 *= nmt;
            i1j1 *= nmt;

            for (int i = I; i >= 0; i--)
                for (int j = J; j >= 0; j--)
                {
                                    if (i < I && j < J)
                    {
                        int mm = ((i + 1) * (J + 1)) + j + 1;
                        float probXY = backward[0 + i1j1] + matchProb[mm];
                        for (int k = 0; k < nmt; k++)
                            LogPlusEquals(ref backward[k + ij], probXY + tp[k * tpStride]);
                    }

                    if (i < I)
                        for (int k = 0; k < nis; k++)
                        {
                            LogPlusEquals(ref backward[0 + ij], backward[2 * k + 1 + i1j] + ins0[k * ins0Stride + i + 1] + tp[2 * k + 1]);
                            LogPlusEquals(ref backward[2 * k + 1 + ij], backward[2 * k + 1 + i1j] + ins0[k * ins0Stride + i + 1] + tp[(2 * k + 1) * tpStride + 2 * k + 1]);
                        }

                    if (j < J)
                        for (int k = 0; k < nis; k++)
                        {
                            LogPlusEquals(ref backward[0 + ij], backward[2 * k + 2 + ij1] + ins1[k * ins1Stride + j + 1] + tp[2 * k + 2]);
                            LogPlusEquals(ref backward[2 * k + 2 + ij], backward[2 * k + 2 + ij1] + ins1[k * ins1Stride + j + 1] + tp[(2 * k + 2) * tpStride + 2 * k + 2]);
                        }

                    ij -= nmt;
                    i1j -= nmt;
                    ij1 -= nmt;
                    i1j1 -= nmt;
                }

            return backward;
        }

    }

    private static TCoffeeAligner.TcProbaModel[] Models() => new[]
    {
        TCoffeeAligner.TcProbaModel.For(TcSeqKind.Dna),
        TCoffeeAligner.TcProbaModel.For(TcSeqKind.Protein),
    };

    private static (float[] Match, float[][,] Insert) Emissions(Random rng, int I, int J, int nmt, int mode)
    {
        float Draw()
        {
            // mode 0: ordinary log probabilities; mode 1: the arguments of LOOKUP on the borders of its segments and the log-zero value; mode 2: wide range (underflow threshold 7.5)
            double u = rng.NextDouble();
            if (mode == 1)
            {
                float[] special = { 0f, -1f, -2.5f, -4.5f, -7.5f, -0.5f, -3f, TCoffeeAligner.TcLogZero, -1e-6f, -8f };
                return special[rng.Next(special.Length)] + (rng.Next(3) == 0 ? (float)(u * 1e-3) : 0f);
            }

            if (mode == 2)
                return (float)(-12 * u);
            return (float)(-4 * u);
        }

        var tIns = new float[2][,];
        tIns[0] = new float[nmt, I + 1];
        tIns[1] = new float[nmt, J + 1];
        for (int i = 1; i <= I; i++)
            for (int k = 0; k < nmt; k++)
                tIns[0][k, i] = Draw();
        for (int j = 1; j <= J; j++)
            for (int k = 0; k < nmt; k++)
                tIns[1][k, j] = Draw();
        var match = new float[(I + 1) * (J + 1)];
        for (int i = 1; i <= I; i++)
            for (int j = 1; j <= J; j++)
                match[i * (J + 1) + j] = Draw();
        return (match, tIns);
    }

    private static void AssertSameBits(float[] expected, float[] actual, string what)
    {
        Assert.That(actual.Length, Is.EqualTo(expected.Length), what);
        for (int n = 0; n < expected.Length; n++)
            if (BitConverter.SingleToInt32Bits(expected[n]) != BitConverter.SingleToInt32Bits(actual[n]))
                Assert.Fail($"{what}: element {n}: expected {expected[n]:R} ({BitConverter.SingleToInt32Bits(expected[n]):X8}), got {actual[n]:R} ({BitConverter.SingleToInt32Bits(actual[n]):X8})");
    }

    [Test]
    public void ForwardAndBackward_AreBitIdenticalToTheCellByCellRecursion_OnRandomInputs()
    {
        var rng = new Random(80801);
        int checkedCases = 0;
        foreach (var model in Models())
        {
            int nmt = model.MatrixTypes, nis = model.InsertStates;
            for (int round = 0; round < 220; round++)
            {
                // sizes from 1 x 1 across the vector widths (4, 8, 16 lanes) with remainders, thin and fat shapes
                int I = round < 40 ? 1 + round % 6 : 1 + rng.Next(round % 5 == 0 ? 130 : 45);
                int J = round < 40 ? 1 + round / 6 : 1 + rng.Next(round % 7 == 0 ? 130 : 45);
                var (match, ins) = Emissions(rng, I, J, nmt, round % 3);
                var f = TCoffeeAligner.TcProbaForward(I, J, nmt, nis, model, match, ins);
                AssertSameBits(Reference.Forward(I, J, nmt, nis, model, match, ins), f, $"forward {I}x{J} nmt={nmt} round={round}");
                foreach (bool endMatch in new[] { true, false })
                {
                    var b = TCoffeeAligner.TcProbaBackward(I, J, nmt, nis, model, match, ins, endMatch);
                    var expectedBackward = Reference.Backward(I, J, nmt, nis, model, match, ins, endMatch);
                    AssertSameBits(expectedBackward, b, $"backward {I}x{J} nmt={nmt} endMatch={endMatch} round={round}");

                    // the match planes and the total probability of the readers that do not need every state
                    float total = TCoffeeAligner.TcProbaMatchPlanes(I, J, nmt, nis, model, match, ins, endMatch, out var fp, out var bp);
                    float expectedTotal = TCoffeeAligner.TcProbaTotal(I, J, nmt, nis, f, expectedBackward);
                    Assert.That(BitConverter.SingleToInt32Bits(total), Is.EqualTo(BitConverter.SingleToInt32Bits(expectedTotal)), $"total {I}x{J}");
                    var expectedF0 = new float[(I + 1) * (J + 1)];
                    var expectedB0 = new float[(I + 1) * (J + 1)];
                    for (int p = 0; p < expectedF0.Length; p++)
                    {
                        expectedF0[p] = f[p * nmt];
                        expectedB0[p] = expectedBackward[p * nmt];
                    }

                    AssertSameBits(expectedF0, fp, $"forward match plane {I}x{J}");
                    AssertSameBits(expectedB0, bp, $"backward match plane {I}x{J}");
                    checkedCases++;
                }
            }
        }

        Assert.That(checkedCases, Is.GreaterThanOrEqualTo(400));
    }

    [Test]
    public void LogAdd_AndPlusEquals_AreBitIdenticalToTheProgramsBranches_OnTheBordersOfLookup()
    {
        // LOG_ADD / LOG_PLUS_EQUALS on pairs whose difference falls on and next to the borders of the polynomial segments (1, 2.5, 4.5) and of the underflow threshold (7.5), both orders, the log-zero value, equal values
        var rng = new Random(80802);
        var specials = new List<float> { 0f, 1f, 2.5f, 4.5f, 7.5f, TCoffeeAligner.TcLogZero, -TCoffeeAligner.TcLogZero, float.NegativeInfinity, float.PositiveInfinity, float.NaN, -0f };
        foreach (float border in new[] { 1f, 2.5f, 4.5f, 7.5f })
        {
            specials.Add(border);
            specials.Add(MathF.BitIncrement(border));
            specials.Add(MathF.BitDecrement(border));
        }

        int pairs = 0;
        for (int round = 0; round < 60000; round++)
        {
            float x = round % 3 == 0 ? specials[rng.Next(specials.Count)] - (float)(rng.NextDouble() * 20) : (float)(-30 * rng.NextDouble());
            float d = round % 2 == 0 ? specials[rng.Next(specials.Count)] : (float)(10 * rng.NextDouble());
            float y = round % 5 == 0 ? specials[rng.Next(specials.Count)] : x + (rng.Next(2) == 0 ? d : -d);
            foreach (var (a, b) in new[] { (x, y), (y, x) })
            {
                float expected = Reference.LogAddForTests(a, b);
                Assert.That(BitConverter.SingleToInt32Bits(TCoffeeAligner.TcLogAdd(a, b)), Is.EqualTo(BitConverter.SingleToInt32Bits(expected)).Or.Matches<int>(_ => float.IsNaN(expected) && float.IsNaN(TCoffeeAligner.TcLogAdd(a, b))), $"LogAdd({a:R}, {b:R})");
                float p = a;
                TCoffeeAligner.TcLogPlusEquals(ref p, b);
                Assert.That(BitConverter.SingleToInt32Bits(p), Is.EqualTo(BitConverter.SingleToInt32Bits(expected)).Or.Matches<int>(_ => float.IsNaN(expected) && float.IsNaN(p)), $"LogPlusEquals({a:R}, {b:R})");
                pairs++;
            }
        }

        Assert.That(pairs, Is.EqualTo(120000));
    }

    [Test]
    public void EmptySequence_IsRefused()
    {
        var model = TCoffeeAligner.TcProbaModel.For(TcSeqKind.Dna);
        var (match, ins) = Emissions(new Random(1), 0, 5, model.MatrixTypes, 0);
        Assert.Throws<ArgumentOutOfRangeException>(() => TCoffeeAligner.TcProbaForward(0, 5, model.MatrixTypes, model.InsertStates, model, match, ins));
        Assert.Throws<ArgumentOutOfRangeException>(() => TCoffeeAligner.TcProbaBackward(0, 5, model.MatrixTypes, model.InsertStates, model, match, ins));
    }
}
