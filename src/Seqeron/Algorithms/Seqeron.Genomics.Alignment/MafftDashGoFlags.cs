#pragma warning disable S3776, S1541, S138, S107, S3358
using System.Globalization;
using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The value parsers of Go's <c>flag</c> package as <c>dash_client</c> uses them (Go 1.19): <c>flag.IntVar</c> = <c>strconv.ParseInt(s, 0, 64)</c> (prefixes <c>0x</c> <c>0b</c> <c>0o</c> and a leading 0, underscores between digits), <c>flag.Float64Var</c> = <c>strconv.ParseFloat(s, 64)</c>
/// (decimal and hexadecimal floating point numbers, <c>inf</c> / <c>infinity</c> / <c>nan</c>, underscores), <c>flag.BoolVar</c> = <c>strconv.ParseBool</c>. The error of a failed parse is the text of <c>numError</c>: "parse error" or "value out of range".
/// </summary>
internal static class MafftDashGoFlags
{
    internal const string ParseError = "parse error";
    internal const string RangeError = "value out of range";

    /// <summary><c>strconv.ParseBool</c>.</summary>
    internal static bool? ParseBool(string s) => s switch
    {
        "1" or "t" or "T" or "true" or "TRUE" or "True" => true,
        "0" or "f" or "F" or "false" or "FALSE" or "False" => false,
        _ => null,
    };

    private static int Lower(char c) => c | 0x20;

    /// <summary><c>underscoreOK</c> of <c>strconv</c>: underscores only between digits or between a base prefix and a digit.</summary>
    private static bool UnderscoreOk(string s)
    {
        char saw = '^';
        int i = 0;
        if (s.Length >= 1 && (s[0] is '-' or '+'))
            s = s[1..];
        bool hex = false;
        if (s.Length >= 2 && s[0] == '0' && Lower(s[1]) is 'b' or 'o' or 'x')
        {
            i = 2;
            saw = '0';
            hex = Lower(s[1]) == 'x';
        }
        for (; i < s.Length; i++)
        {
            if ((s[i] >= '0' && s[i] <= '9') || (hex && Lower(s[i]) >= 'a' && Lower(s[i]) <= 'f'))
            {
                saw = '0';
                continue;
            }
            if (s[i] == '_')
            {
                if (saw != '0')
                    return false;
                saw = '_';
                continue;
            }
            if (saw == '_')
                return false;
            saw = '!';
        }
        return saw != '_';
    }

    /// <summary><c>strconv.ParseInt(s, 0, 64)</c>: the value, or "parse error" / "value out of range" (the value then is the clamped one, as in Go).</summary>
    internal static (long Value, string? Error) ParseInt(string s)
    {
        if (s.Length == 0)
            return (0, ParseError);
        string s0 = s;
        bool neg = false;
        if (s[0] is '+' or '-')
        {
            neg = s[0] == '-';
            s = s[1..];
        }
        // ParseUint, base 0
        if (s.Length == 0)
            return (0, ParseError);
        int radix = 10;
        bool underscores = false;
        if (s[0] == '0')
        {
            if (s.Length >= 3 && Lower(s[1]) == 'b')
            {
                radix = 2;
                s = s[2..];
            }
            else if (s.Length >= 3 && Lower(s[1]) == 'o')
            {
                radix = 8;
                s = s[2..];
            }
            else if (s.Length >= 3 && Lower(s[1]) == 'x')
            {
                radix = 16;
                s = s[2..];
            }
            else
            {
                radix = 8;
                s = s[1..];
            }
        }
        BigInteger n = BigInteger.Zero;
        bool any = s0.Length > 0 && s.Length == 0 && radix == 8; // "0" itself
        foreach (char c in s)
        {
            int d;
            if (c == '_')
            {
                underscores = true;
                continue;
            }
            if (c >= '0' && c <= '9')
                d = c - '0';
            else if (Lower(c) >= 'a' && Lower(c) <= 'z')
                d = Lower(c) - 'a' + 10;
            else
                return (0, ParseError);
            if (d >= radix)
                return (0, ParseError);
            n = n * radix + d;
            any = true;
            if (n > ulong.MaxValue)
                return (neg ? long.MinValue : long.MaxValue, RangeError); // ParseUint stops at the first digit that overflows, before it reads what follows
        }
        if (!any)
            return (0, ParseError);
        if (underscores && !UnderscoreOk(s0))
            return (0, ParseError);
        var max = BigInteger.One << 63;
        if (!neg && n >= max)
            return (long.MaxValue, RangeError);
        if (neg && n > max)
            return (long.MinValue, RangeError);
        return ((long)(neg ? -n : n), null);
    }

    /// <summary><c>strconv.ParseFloat(s, 64)</c>.</summary>
    internal static (double Value, string? Error) ParseFloat(string s)
    {
        if (s.Length == 0)
            return (0, ParseError);
        // special values
        {
            string t = s;
            double sign = 1;
            int nsign = 0;
            bool signed = false;
            if (t[0] is '+' or '-')
            {
                sign = t[0] == '-' ? -1 : 1;
                nsign = 1;
                t = t[1..];
                signed = true;
            }
            if (t.Length > 0 && Lower(t[0]) == 'i')
            {
                int n = CommonPrefixIgnoreCase(t, "infinity");
                if (n > 3 && n < 8)
                    n = 3;
                if (n == 3 || n == 8)
                    return nsign + n == s.Length ? (sign * double.PositiveInfinity, null) : (0, ParseError);
            }
            else if (!signed && t.Length > 0 && Lower(t[0]) == 'n' && CommonPrefixIgnoreCase(t, "nan") == 3)
            {
                return t.Length == 3 ? (double.NaN, null) : (0, ParseError);
            }
        }
        int i = 0;
        bool neg = false;
        if (s[i] is '+' or '-')
        {
            neg = s[i] == '-';
            i++;
        }
        bool hex = false;
        if (i + 2 < s.Length && s[i] == '0' && Lower(s[i + 1]) == 'x')
        {
            hex = true;
            i += 2;
        }
        bool underscores = false, sawDot = false, sawDigits = false;
        var digits = new System.Text.StringBuilder(); // mantissa digits without the dot
        int dp = 0, nd = 0;
        for (; i < s.Length; i++)
        {
            char c = s[i];
            if (c == '_')
            {
                underscores = true;
                continue;
            }
            if (c == '.')
            {
                if (sawDot)
                    break;
                sawDot = true;
                dp = nd;
                continue;
            }
            if ((c >= '0' && c <= '9') || (hex && Lower(c) >= 'a' && Lower(c) <= 'f'))
            {
                sawDigits = true;
                digits.Append(c);
                nd++;
                continue;
            }
            break;
        }
        if (!sawDigits)
            return (0, ParseError);
        if (!sawDot)
            dp = nd;
        long exp = 0;
        bool sawExp = false;
        char expChar = hex ? 'p' : 'e';
        if (i < s.Length && Lower(s[i]) == expChar)
        {
            sawExp = true;
            i++;
            if (i >= s.Length)
                return (0, ParseError);
            int esign = 1;
            if (s[i] is '+' or '-')
            {
                if (s[i] == '-')
                    esign = -1;
                i++;
            }
            if (i >= s.Length || s[i] < '0' || s[i] > '9')
                return (0, ParseError);
            long e = 0;
            for (; i < s.Length && ((s[i] >= '0' && s[i] <= '9') || s[i] == '_'); i++)
            {
                if (s[i] == '_')
                {
                    underscores = true;
                    continue;
                }
                if (e < 10000)
                    e = e * 10 + (s[i] - '0');
            }
            exp = e * esign;
        }
        else if (hex)
        {
            return (0, ParseError); // a hexadecimal mantissa needs a 'p' exponent
        }
        if (i != s.Length)
            return (0, ParseError);
        if (underscores && !UnderscoreOk(s))
            return (0, ParseError);
        _ = sawExp;
        string mant = digits.ToString();
        double v;
        if (hex)
        {
            // value = mantissa(hex) * 2^(exp - 4 * (nd - dp))
            var m = BigInteger.Parse("0" + mant, NumberStyles.AllowHexSpecifier, CultureInfo.InvariantCulture);
            v = ScaleExact(m, exp - 4L * (nd - dp));
        }
        else
        {
            long e10 = exp + dp - nd;
            string text = (mant.Trim('0').Length == 0 ? "0" : mant) + "e" + e10.ToString(CultureInfo.InvariantCulture);
            v = double.Parse(text, NumberStyles.Float, CultureInfo.InvariantCulture);
        }
        if (double.IsInfinity(v))
            return (neg ? double.NegativeInfinity : double.PositiveInfinity, RangeError);
        return (neg ? -v : v, null);
    }

    private static int CommonPrefixIgnoreCase(string s, string prefix)
    {
        int n = Math.Min(s.Length, prefix.Length);
        int i = 0;
        for (; i < n; i++)
            if (Lower(s[i]) != prefix[i])
                break;
        return i;
    }

    /// <summary><c>m * 2^e</c> rounded to the nearest double (ties to even; the subnormal range keeps its precision).</summary>
    private static double ScaleExact(BigInteger m, long e)
    {
        if (m.IsZero)
            return 0.0;
        long bl = m.GetBitLength();
        long lsb = Math.Max(e + bl - 53, -1074);
        if (lsb > e)
        {
            int shift = (int)Math.Min(lsb - e, bl + 2);
            var q = m >> shift;
            var rem = m - (q << shift);
            var half = BigInteger.One << (shift - 1);
            if (rem > half || (rem == half && !q.IsEven))
                q += 1;
            m = q;
            e = lsb;
        }
        if (m.IsZero)
            return 0.0;
        if (e + m.GetBitLength() > 1024)
            return double.PositiveInfinity;
        return Math.ScaleB((double)m, (int)Math.Max(e, int.MinValue / 2));
    }
}
