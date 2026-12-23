using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    #region Arithmetic of the partition-function recursions

    // The McCaskill fills (inside, exterior, outside, region read-out) are written once over this number type and are
    // specialised by the JIT for each of the two value types below: PfDouble (IEEE double, the fast path, used with a
    // pf_scale) and PfExtended (double mantissa with its own wide exponent, which cannot overflow or underflow).
    private interface IPfNumber<T> where T : struct, IPfNumber<T>
    {
        static abstract T One { get; }
        static abstract T Exp(double x);          // e^x
        static abstract T operator +(T a, T b);
        static abstract T operator -(T a, T b);
        static abstract T operator *(T a, T b);
        static abstract T operator /(T a, T b);
        bool IsZero { get; }
        bool IsPositive { get; }                  // > 0 (false for NaN)
        bool IsNotPositive { get; }               // ≤ 0 (false for NaN)
        double ToDouble();                        // +∞ / 0 outside the range of a double
        double Log();                             // natural logarithm, finite for every positive value
    }

    private readonly struct PfDouble : IPfNumber<PfDouble>
    {
        public readonly double Value;
        public PfDouble(double value) => Value = value;
        public static PfDouble One => new(1.0);
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfDouble Exp(double x) => new(Math.Exp(x));
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfDouble operator +(PfDouble a, PfDouble b) => new(a.Value + b.Value);
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfDouble operator -(PfDouble a, PfDouble b) => new(a.Value - b.Value);
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfDouble operator *(PfDouble a, PfDouble b) => new(a.Value * b.Value);
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfDouble operator /(PfDouble a, PfDouble b) => new(a.Value / b.Value);
        public bool IsZero => Value == 0.0;
        public bool IsPositive => Value > 0.0;
        public bool IsNotPositive => Value <= 0.0;
        public double ToDouble() => Value;
        public double Log() => Math.Log(Value);
    }

    // value = m · 2^(512·e) with |m| in [2^−256, 2^256), or zero (m = 0; default(PfExtended) is zero). The wide radix
    // keeps the hot operations to one comparison: a product or quotient of two normalised mantissas stays inside the
    // double range and needs at most one renormalisation, and a summand two or more blocks below the other is smaller
    // than 2^−512 of it, i.e. far below half an ulp.
    private readonly struct PfExtended : IPfNumber<PfExtended>
    {
        private const double Big = 1.157920892373162e77;       // 2^256
        private const double Small = 8.636168555094445e-78;    // 2^−256
        private const double Radix = Big * Big;                // 2^512
        private const double InvRadix = Small * Small;         // 2^−512
        private const double LogRadix = 512 * 0.6931471805599453;
        // e^x below e^−MaxLog is 0: only the weight of a prohibited term (TurnerModel.Inf / RT) is that small.
        private const double MaxLog = 1e15;

        private readonly double _m;
        private readonly long _e;

        private PfExtended(double m, long e) { _m = m; _e = e; }

        public static PfExtended One => new(1.0, 0);

        public static PfExtended Exp(double x)
        {
            if (x < -MaxLog) return default;
            double k = Math.Round(x / LogRadix);
            return Normalize(Math.Exp(x - k * LogRadix), (long)k);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static PfExtended Normalize(double m, long e)
        {
            double a = Math.Abs(m);
            if (a >= Big) return new(m * InvRadix, e + 1);
            if (a < Small) return a == 0.0 ? default : new(m * Radix, e - 1);
            return new(m, e);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfExtended operator +(PfExtended a, PfExtended b)
            => a._e == b._e ? Normalize(a._m + b._m, a._e) : AddUnaligned(a, b);

        private static PfExtended AddUnaligned(PfExtended a, PfExtended b)
        {
            if (a._m == 0.0) return b;
            if (b._m == 0.0) return a;
            long d = a._e - b._e;
            if (d == 1) return Normalize(a._m + b._m * InvRadix, a._e);
            if (d == -1) return Normalize(a._m * InvRadix + b._m, b._e);
            return d > 0 ? a : b;
        }

        public static PfExtended operator -(PfExtended a, PfExtended b) => a + new PfExtended(-b._m, b._e);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static PfExtended operator *(PfExtended a, PfExtended b)
        {
            double m = a._m * b._m;
            return m == 0.0 ? default : Normalize(m, a._e + b._e);
        }

        public static PfExtended operator /(PfExtended a, PfExtended b)
            => a._m == 0.0 ? default : Normalize(a._m / b._m, a._e - b._e);

        public bool IsZero => _m == 0.0;
        public bool IsPositive => _m > 0.0;
        public bool IsNotPositive => _m <= 0.0;

        public double Log() => Math.Log(_m) + _e * LogRadix;

        public double ToDouble()
        {
            double v = _m;
            if (_e > 3) return v * double.PositiveInfinity;
            if (_e < -3) return 0.0;
            for (long k = 0; k < _e; k++) v *= Radix;
            for (long k = 0; k > _e; k--) v *= InvRadix;
            return v;
        }
    }

    #endregion
}
