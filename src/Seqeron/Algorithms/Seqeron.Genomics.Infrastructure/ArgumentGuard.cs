using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>Range checks of numeric arguments shared by the analyzers.</summary>
public static class ArgumentGuard
{
    /// <summary>Throws unless <paramref name="value"/> is a fraction in [0, 1] (NaN is rejected).</summary>
    public static void ThrowIfNotFraction(double value, [CallerArgumentExpression(nameof(value))] string? paramName = null)
    {
        if (!(value >= 0 && value <= 1))
            throw new ArgumentOutOfRangeException(paramName, value, "The value must be in [0, 1].");
    }

    /// <summary>Throws unless <paramref name="value"/> is greater than 0 (NaN is rejected), as BLAST requires of <c>-evalue</c>.</summary>
    public static void ThrowIfNotPositive(double value, [CallerArgumentExpression(nameof(value))] string? paramName = null)
    {
        if (!(value > 0))
            throw new ArgumentOutOfRangeException(paramName, value, "The value must be greater than 0.");
    }

    /// <summary>Throws unless <paramref name="value"/> is 0 or greater (NaN is rejected).</summary>
    public static void ThrowIfNotNonNegative(double value, [CallerArgumentExpression(nameof(value))] string? paramName = null)
    {
        if (!(value >= 0))
            throw new ArgumentOutOfRangeException(paramName, value, "The value must not be negative.");
    }

    /// <summary>Throws unless <paramref name="value"/> is a finite number (NaN and ±infinity are rejected).</summary>
    public static void ThrowIfNotFinite(double value, [CallerArgumentExpression(nameof(value))] string? paramName = null)
    {
        if (!double.IsFinite(value))
            throw new ArgumentOutOfRangeException(paramName, value, "The value must be a finite number.");
    }

    /// <summary>Throws unless the optional <paramref name="value"/> is absent or a finite number.</summary>
    public static void ThrowIfNotFinite(double? value, [CallerArgumentExpression(nameof(value))] string? paramName = null)
    {
        if (value is { } v)
            ThrowIfNotFinite(v, paramName);
    }
}
