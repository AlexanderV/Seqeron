#pragma warning disable S2743 // static abstract members of the lane interface, not static fields
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The vector operations of the parasail kernels, for a lane type <typeparamref name="T"/> in a vector <typeparamref name="TVec"/>: 8- and 16-bit lanes add and subtract with saturation, 32- and 64-bit lanes wrap around (as the SSE / AVX2 /
/// AltiVec / NEON instructions parasail uses do). The portable <c>System.Runtime.Intrinsics</c> vectors give the same results on every processor.
/// </summary>
internal interface IParasailSimd<TVec, T>
    where TVec : struct
    where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
{
    static abstract int Lanes { get; }

    static abstract TVec Zero { get; }

    static abstract TVec Set1(long value);

    static abstract TVec Load(ReadOnlySpan<T> source);

    static abstract void Store(TVec value, Span<T> destination);

    static abstract TVec Adds(TVec a, TVec b);

    static abstract TVec Subs(TVec a, TVec b);

    static abstract TVec Max(TVec a, TVec b);

    static abstract TVec Min(TVec a, TVec b);

    static abstract TVec Eq(TVec a, TVec b);

    static abstract TVec Gt(TVec a, TVec b);

    /// <summary>Lane-wise <c>mask ? b : a</c> (<c>blendv</c>).</summary>
    static abstract TVec Blend(TVec a, TVec b, TVec mask);

    static abstract TVec And(TVec a, TVec b);

    static abstract TVec Or(TVec a, TVec b);

    /// <summary><c>~a &amp; b</c> (<c>andnot</c>).</summary>
    static abstract TVec AndNot(TVec a, TVec b);

    static abstract bool Any(TVec mask);

    /// <summary>Lane k takes lane k - 1, lane 0 becomes zero (<c>slli</c> by one lane).</summary>
    static abstract TVec ShiftUp(TVec value);

    static abstract TVec Insert(TVec value, long element, int lane);

    static abstract long Get(TVec value, int lane);
}

/// <summary>128-bit vectors (the SSE2 / SSE4.1 / AltiVec / NEON width).</summary>
internal readonly struct ParasailSimd128<T> : IParasailSimd<Vector128<T>, T>
    where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
{
    private static bool Saturating => Unsafe.SizeOf<T>() <= 2;

    public static int Lanes => Vector128<T>.Count;

    public static Vector128<T> Zero => Vector128<T>.Zero;

    public static Vector128<T> Set1(long value) => Vector128.Create(T.CreateTruncating(value));

    public static Vector128<T> Load(ReadOnlySpan<T> source) => Vector128.Create(source);

    public static void Store(Vector128<T> value, Span<T> destination) => value.CopyTo(destination);

    public static Vector128<T> Adds(Vector128<T> a, Vector128<T> b) => Saturating ? Vector128.AddSaturate(a, b) : a + b;

    public static Vector128<T> Subs(Vector128<T> a, Vector128<T> b) => Saturating ? Vector128.SubtractSaturate(a, b) : a - b;

    public static Vector128<T> Max(Vector128<T> a, Vector128<T> b) => Vector128.Max(a, b);

    public static Vector128<T> Min(Vector128<T> a, Vector128<T> b) => Vector128.Min(a, b);

    public static Vector128<T> Eq(Vector128<T> a, Vector128<T> b) => Vector128.Equals(a, b);

    public static Vector128<T> Gt(Vector128<T> a, Vector128<T> b) => Vector128.GreaterThan(a, b);

    public static Vector128<T> Blend(Vector128<T> a, Vector128<T> b, Vector128<T> mask) => Vector128.ConditionalSelect(mask, b, a);

    public static Vector128<T> And(Vector128<T> a, Vector128<T> b) => a & b;

    public static Vector128<T> Or(Vector128<T> a, Vector128<T> b) => a | b;

    public static Vector128<T> AndNot(Vector128<T> a, Vector128<T> b) => ~a & b;

    public static bool Any(Vector128<T> mask) => mask != Vector128<T>.Zero;

    public static Vector128<T> ShiftUp(Vector128<T> value)
    {
        Span<T> buffer = stackalloc T[2 * Vector128<T>.Count];
        buffer[0] = T.Zero;
        value.CopyTo(buffer[1..]);
        return Vector128.Create((ReadOnlySpan<T>)buffer[..Vector128<T>.Count]);
    }

    public static Vector128<T> Insert(Vector128<T> value, long element, int lane) => value.WithElement(lane, T.CreateTruncating(element));

    public static long Get(Vector128<T> value, int lane) => long.CreateTruncating(value.GetElement(lane));
}

/// <summary>256-bit vectors (the AVX2 width).</summary>
internal readonly struct ParasailSimd256<T> : IParasailSimd<Vector256<T>, T>
    where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
{
    private static bool Saturating => Unsafe.SizeOf<T>() <= 2;

    public static int Lanes => Vector256<T>.Count;

    public static Vector256<T> Zero => Vector256<T>.Zero;

    public static Vector256<T> Set1(long value) => Vector256.Create(T.CreateTruncating(value));

    public static Vector256<T> Load(ReadOnlySpan<T> source) => Vector256.Create(source);

    public static void Store(Vector256<T> value, Span<T> destination) => value.CopyTo(destination);

    public static Vector256<T> Adds(Vector256<T> a, Vector256<T> b) => Saturating ? Vector256.AddSaturate(a, b) : a + b;

    public static Vector256<T> Subs(Vector256<T> a, Vector256<T> b) => Saturating ? Vector256.SubtractSaturate(a, b) : a - b;

    public static Vector256<T> Max(Vector256<T> a, Vector256<T> b) => Vector256.Max(a, b);

    public static Vector256<T> Min(Vector256<T> a, Vector256<T> b) => Vector256.Min(a, b);

    public static Vector256<T> Eq(Vector256<T> a, Vector256<T> b) => Vector256.Equals(a, b);

    public static Vector256<T> Gt(Vector256<T> a, Vector256<T> b) => Vector256.GreaterThan(a, b);

    public static Vector256<T> Blend(Vector256<T> a, Vector256<T> b, Vector256<T> mask) => Vector256.ConditionalSelect(mask, b, a);

    public static Vector256<T> And(Vector256<T> a, Vector256<T> b) => a & b;

    public static Vector256<T> Or(Vector256<T> a, Vector256<T> b) => a | b;

    public static Vector256<T> AndNot(Vector256<T> a, Vector256<T> b) => ~a & b;

    public static bool Any(Vector256<T> mask) => mask != Vector256<T>.Zero;

    public static Vector256<T> ShiftUp(Vector256<T> value)
    {
        Span<T> buffer = stackalloc T[2 * Vector256<T>.Count];
        buffer[0] = T.Zero;
        value.CopyTo(buffer[1..]);
        return Vector256.Create((ReadOnlySpan<T>)buffer[..Vector256<T>.Count]);
    }

    public static Vector256<T> Insert(Vector256<T> value, long element, int lane) => value.WithElement(lane, T.CreateTruncating(element));

    public static long Get(Vector256<T> value, int lane) => long.CreateTruncating(value.GetElement(lane));
}
