namespace Seqeron.Genomics.Infrastructure;

/// <summary>Integer arithmetic shared by circular-coordinate and periodic-register code.</summary>
public static class IntegerMath
{
    /// <summary>
    /// The least non-negative remainder r of <paramref name="value"/> modulo <paramref name="modulus"/>
    /// (0 ≤ r &lt; <paramref name="modulus"/>, value ≡ r). The C# <c>%</c> operator takes the sign of the
    /// dividend instead (−1 % 7 = −1, whereas this returns 6).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="modulus"/> is not positive.</exception>
    public static int NonNegativeRemainder(long value, int modulus)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(modulus);
        long remainder = value % modulus;
        return (int)(remainder < 0 ? remainder + modulus : remainder);
    }
}
