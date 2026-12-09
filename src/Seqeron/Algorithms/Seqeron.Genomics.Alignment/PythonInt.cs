using System.Globalization;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>OverflowError</c>.</summary>
public sealed class PythonOverflowErrorException(string message) : InvalidOperationException(message);

/// <summary>
/// The integer behaviour of Python 3.13 that the location and position classes of Bio.SeqFeature inherit (they are <c>int</c> subclasses): unbounded values (<see cref="BigInteger"/>), the 4300-digit limit of <c>int(str)</c> and <c>str(int)</c>
/// (<c>sys.int_info.default_max_str_digits</c>), and the <c>len()</c> range of <c>__len__</c>.
/// </summary>
internal static class PythonInt
{
    private const int MaxStrDigits = 4300;

    /// <summary><c>str(value)</c> / <c>%i</c>: the decimal text; more than 4300 digits is a <c>ValueError</c>.</summary>
    internal static string Str(BigInteger value)
    {
        string text = BigInteger.Abs(value).ToString(CultureInfo.InvariantCulture);
        if (text.Length > MaxStrDigits)
            throw new PythonValueErrorException($"Exceeds the limit ({MaxStrDigits} digits) for integer string conversion; use sys.set_int_max_str_digits() to increase the limit");
        return value.Sign < 0 ? "-" + text : text;
    }

    /// <summary><c>int(text)</c> in base 10 (white space, sign, any Unicode decimal digit, single underscores): <c>ValueError</c> for a bad literal and for more than 4300 digits.</summary>
    internal static BigInteger Parse(string text)
    {
        string t = PythonText.Strip(text);
        int i = t.Length > 0 && t[0] is '+' or '-' ? 1 : 0;
        int digits = 0;
        foreach (var rune in t[i..].EnumerateRunes())
        {
            if (rune.Value == '_')
                continue;
            if (!Rune.IsDigit(rune))
                break;
            digits++;
        }

        if (digits > MaxStrDigits)
            throw new PythonValueErrorException($"Exceeds the limit ({MaxStrDigits} digits) for integer string conversion: value has {digits} digits; use sys.set_int_max_str_digits() to increase the limit");
        if (!PythonText.TryParseInt(text, out var value))
            throw new PythonValueErrorException($"invalid literal for int() with base 10: {PythonText.ReprString(text)}");
        return value;
    }

    /// <summary>The result of <c>__len__</c> as <c>len()</c> accepts it: negative is a <c>ValueError</c>, beyond a C <c>ssize_t</c> an <c>OverflowError</c>.</summary>
    internal static long ToLength(BigInteger value)
    {
        if (value.Sign < 0)
            throw new PythonValueErrorException("__len__() should return >= 0");
        if (value > long.MaxValue)
            throw new PythonOverflowErrorException("cannot fit 'int' into an index-sized integer");
        return (long)value;
    }

    /// <summary>The bounds of <c>sequence[start:stop]</c> (step 1) for a sequence of <paramref name="length"/> letters and unbounded indices.</summary>
    internal static (int Start, int Stop) SliceBounds(BigInteger start, BigInteger stop, int length)
    {
        static int Clamp(BigInteger v, int n)
        {
            if (v.Sign < 0)
                v += n;
            if (v.Sign < 0)
                return 0;
            return v > n ? n : (int)v;
        }

        int a = Clamp(start, length);
        int b = Clamp(stop, length);
        return (a, Math.Max(a, b));
    }
}
