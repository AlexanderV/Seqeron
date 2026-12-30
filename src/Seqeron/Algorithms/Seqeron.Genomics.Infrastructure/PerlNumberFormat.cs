using System.Globalization;
using System.Numerics;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Perl / C <c>sprintf</c> number formatting of a finite non-negative <see cref="double"/> that is bit-identical to glibc:
/// the exact binary value is rounded to the requested digits, and an exact tie (a value such as 0.125 that is representable)
/// goes to the even digit (round-half-to-even, glibc's round-to-nearest rounding mode).
/// </summary>
/// <remarks>
/// Experiment (R4-A12 D1, 100 038 doubles incl. exact ties 0.125 / 0.375 / 0.5 / 2.5·10⁻ᵏ versus CPython
/// <c>'%.Nf' % x</c> / <c>'%.15g' % x</c>, which call the C library's correctly rounded printf): <see cref="Fixed"/> and
/// <see cref="G15"/> match every value. Re-checked R5-A8.1 on this runtime (.NET 10): <c>0.125.ToString("F2")</c> = "0.12",
/// <c>0.375.ToString("F2")</c> = "0.38", <c>2.5.ToString("F0")</c> = "2", <c>0.5.ToString("F0")</c> = "0", <c>1.5.ToString("F0")</c> = "2",
/// i.e. .NET <c>F</c> formatting rounds the exact value and ties to even like printf (the earlier "away from zero" remark was wrong).
/// </remarks>
public static class PerlNumberFormat
{
    /// <summary>Perl's <c>sprintf("%.&lt;digits&gt;f", value)</c> of a finite non-negative double (exact value, ties to even).</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is NaN, infinite or negative, or <paramref name="digits"/> is negative.</exception>
    public static string Fixed(double value, int digits)
    {
        if (double.IsNaN(value) || double.IsInfinity(value) || value < 0)
            throw new ArgumentOutOfRangeException(nameof(value), value, "A finite non-negative value is required.");
        ArgumentOutOfRangeException.ThrowIfNegative(digits);
        var (numerator, denominator) = ExactRational(value);
        BigInteger scaled = RoundHalfEven(numerator * BigInteger.Pow(10, digits), denominator);
        string text = scaled.ToString(CultureInfo.InvariantCulture);
        if (digits == 0)
            return text;
        text = text.PadLeft(digits + 1, '0');
        return string.Concat(text.AsSpan(0, text.Length - digits), ".", text.AsSpan(text.Length - digits));
    }

    /// <summary>Perl's default number stringification, <c>sprintf("%.15g", value)</c>, of a finite non-negative double.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is NaN, infinite or negative.</exception>
    public static string G15(double value)
    {
        if (value == 0)
            return "0";
        if (double.IsNaN(value) || double.IsInfinity(value) || value < 0)
            throw new ArgumentOutOfRangeException(nameof(value), value, "A finite non-negative value is required.");
        var (numerator, denominator) = ExactRational(value);
        int exponent = (int)Math.Floor(Math.Log10(value));
        BigInteger digits;
        while (true)
        {
            // value * 10^(14 - exponent) rounded to an integer with 15 digits
            digits = exponent <= 14
                ? RoundHalfEven(numerator * BigInteger.Pow(10, 14 - exponent), denominator)
                : RoundHalfEven(numerator, denominator * BigInteger.Pow(10, exponent - 14));
            if (digits >= BigInteger.Pow(10, 15)) exponent++;
            else if (digits < BigInteger.Pow(10, 14)) exponent--;
            else break;
        }

        string d = digits.ToString(CultureInfo.InvariantCulture);
        if (exponent < -4 || exponent >= 15)
        {
            string mantissa = d.TrimEnd('0');
            string body = mantissa.Length <= 1 ? d[..1] : string.Concat(d.AsSpan(0, 1), ".", mantissa.AsSpan(1));
            return string.Create(CultureInfo.InvariantCulture, $"{body}e{(exponent < 0 ? '-' : '+')}{Math.Abs(exponent):00}");
        }

        if (exponent >= 0)
        {
            string integerPart = d[..(exponent + 1)];
            string fraction = d[(exponent + 1)..].TrimEnd('0');
            return fraction.Length == 0 ? integerPart : integerPart + "." + fraction;
        }

        return "0." + (new string('0', -exponent - 1) + d).TrimEnd('0');
    }

    /// <summary>
    /// C / Perl <c>sprintf("%.&lt;digits&gt;f", value)</c> of any finite double, sign included (exact value, ties to even; a negative value that
    /// rounds to zero keeps its sign, "-0.00", as printf does). <see cref="Fixed"/> is the non-negative form.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is NaN or infinite, or <paramref name="digits"/> is negative.</exception>
    public static string FixedSigned(double value, int digits)
    {
        if (double.IsNaN(value) || double.IsInfinity(value))
            throw new ArgumentOutOfRangeException(nameof(value), value, "A finite value is required.");
        return double.IsNegative(value) ? "-" + Fixed(-value, digits) : Fixed(value, digits);
    }

    /// <summary>
    /// C / Perl <c>sprintf("%.&lt;digits&gt;e", value)</c> of any finite double: <c>d.dddde+XX</c> (exponent of at least two digits, exact value,
    /// ties to even), e.g. <c>Exp(1234.5, 6)</c> = "1.234500e+03".
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is NaN or infinite, or <paramref name="digits"/> is negative.</exception>
    public static string Exp(double value, int digits)
    {
        if (double.IsNaN(value) || double.IsInfinity(value))
            throw new ArgumentOutOfRangeException(nameof(value), value, "A finite value is required.");
        ArgumentOutOfRangeException.ThrowIfNegative(digits);
        string sign = double.IsNegative(value) ? "-" : "";
        double magnitude = Math.Abs(value);
        BigInteger mantissaDigits;
        int exponent;
        if (magnitude == 0)
        {
            mantissaDigits = BigInteger.Zero;
            exponent = 0;
        }
        else
        {
            var (numerator, denominator) = ExactRational(magnitude);
            exponent = (int)Math.Floor(Math.Log10(magnitude));
            BigInteger low = BigInteger.Pow(10, digits);
            while (true)
            {
                // magnitude * 10^(digits - exponent) rounded to an integer with digits + 1 significant digits
                int shift = digits - exponent;
                mantissaDigits = shift >= 0
                    ? RoundHalfEven(numerator * BigInteger.Pow(10, shift), denominator)
                    : RoundHalfEven(numerator, denominator * BigInteger.Pow(10, -shift));
                if (mantissaDigits >= low * 10) exponent++;
                else if (mantissaDigits < low) exponent--;
                else break;
            }
        }

        string d = mantissaDigits.ToString(CultureInfo.InvariantCulture).PadLeft(digits + 1, '0');
        string body = digits == 0 ? d : string.Concat(d.AsSpan(0, 1), ".", d.AsSpan(1));
        return string.Create(CultureInfo.InvariantCulture, $"{sign}{body}e{(exponent < 0 ? '-' : '+')}{Math.Abs(exponent):00}");
    }

    /// <summary>
    /// C / Perl / Python <c>sprintf("%.&lt;precision&gt;g", value)</c> of any double: the shorter of the <c>%f</c> / <c>%e</c> forms by the C rule
    /// (exponent X of the <c>%e</c> form: fixed when <c>-4 &lt;= X &lt; precision</c>), trailing zeros and a bare decimal point removed (exact value, ties to even),
    /// e.g. <c>General(1234.125, 6)</c> = "1234.12", <c>General(1e-5, 6)</c> = "1e-05", <c>General(100000, 6)</c> = "100000", <c>General(1e6, 6)</c> = "1e+06".
    /// NaN and the infinities are "nan" / "inf" / "-inf".
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="precision"/> is negative.</exception>
    public static string General(double value, int precision)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(precision);
        if (double.IsNaN(value))
            return "nan";
        if (double.IsInfinity(value))
            return value > 0 ? "inf" : "-inf";
        if (precision == 0)
            precision = 1;
        if (value == 0)
            return double.IsNegative(value) ? "-0" : "0";

        string scientific = Exp(value, precision - 1);
        int exponent = int.Parse(scientific.AsSpan(scientific.IndexOf('e') + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        string text;
        if (exponent >= -4 && exponent < precision)
        {
            text = FixedSigned(value, precision - 1 - exponent);
            if (text.Contains('.'))
                text = text.TrimEnd('0').TrimEnd('.');
        }
        else
        {
            int e = scientific.IndexOf('e');
            string mantissa = scientific[..e];
            if (mantissa.Contains('.'))
                mantissa = mantissa.TrimEnd('0').TrimEnd('.');
            text = mantissa + scientific[e..];
        }
        return text;
    }

    private static (BigInteger Numerator, BigInteger Denominator) ExactRational(double value)
    {
        long bits = BitConverter.DoubleToInt64Bits(value);
        int exponentBits = (int)((bits >> 52) & 0x7FF);
        long fraction = bits & 0xFFFFFFFFFFFFFL;
        BigInteger mantissa = exponentBits == 0 ? fraction : fraction | (1L << 52);
        int exponent = (exponentBits == 0 ? 1 : exponentBits) - 1075;
        return exponent >= 0 ? (mantissa * BigInteger.Pow(2, exponent), BigInteger.One) : (mantissa, BigInteger.Pow(2, -exponent));
    }

    private static BigInteger RoundHalfEven(BigInteger numerator, BigInteger denominator)
    {
        BigInteger quotient = BigInteger.DivRem(numerator, denominator, out BigInteger remainder);
        int comparison = (remainder * 2).CompareTo(denominator);
        return comparison > 0 || (comparison == 0 && !quotient.IsEven) ? quotient + 1 : quotient;
    }
}
