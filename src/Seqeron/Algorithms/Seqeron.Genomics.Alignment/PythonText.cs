using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's text conventions of the Biopython objects (B09 WP106): <c>str(value)</c> / <c>repr(value)</c> of annotation values (None, bools, ints, floats, strings, lists, dicts) and <c>repr(str)</c> with its quote and escape rules.</summary>
internal static class PythonText
{
    /// <summary><c>type(value).__name__</c> of a JSON-typed annotation value (a number written with a point or an exponent is a <c>float</c>, any other one an <c>int</c>).</summary>
    internal static string TypeName(JsonNode? value) => value switch
    {
        null => "NoneType",
        JsonArray => "list",
        JsonObject => "dict",
        JsonValue v when v.TryGetValue<string>(out _) => "str",
        JsonValue v when v.TryGetValue<bool>(out _) => "bool",
        _ => value.ToJsonString().AsSpan().IndexOfAny(".eE") >= 0 ? "float" : "int",
    };

    /// <summary><c>str(value)</c> of a JSON-typed annotation value.</summary>
    internal static string Str(JsonNode? value) => value is JsonValue v && v.TryGetValue<string>(out var s) ? s : Repr(value);

    /// <summary><c>repr(value)</c> of a JSON-typed annotation value (a list prints its items with <c>repr</c>, a dict as <c>{'key': value}</c>).</summary>
    internal static string Repr(JsonNode? value)
    {
        switch (value)
        {
            case null:
                return "None";
            case JsonArray a:
                return "[" + string.Join(", ", a.Select(Repr)) + "]";
            case JsonObject o:
                return "{" + string.Join(", ", o.Select(kv => ReprString(kv.Key) + ": " + Repr(kv.Value))) + "}";
            case JsonValue v:
                if (v.TryGetValue<string>(out var s))
                    return ReprString(s);
                if (v.TryGetValue<bool>(out var b))
                    return b ? "True" : "False";
                if (v.GetValueKind() == System.Text.Json.JsonValueKind.Number && value.ToJsonString() is var raw && raw.AsSpan().IndexOfAny(".eE") < 0)
                    return System.Numerics.BigInteger.Parse(raw, CultureInfo.InvariantCulture).ToString(CultureInfo.InvariantCulture);
                return AlignmentCoordinateFormats.PyStr(value);
            default:
                return value.ToJsonString();
        }
    }

    /// <summary><c>repr(text)</c>: single quotes unless the text holds a single and no double quote; backslash, the chosen quote, <c>\n \r \t</c> and non-printable characters escaped (a code point outside the Basic Multilingual Plane is one character: printable ones stay, the others become <c>\U0001f600</c>-style escapes; a lone surrogate is <c>\ud800</c>).</summary>
    internal static string ReprString(string text)
    {
        char quote = text.Contains('\'') && !text.Contains('"') ? '"' : '\'';
        var sb = new StringBuilder(text.Length + 2);
        sb.Append(quote);
        int i = 0;
        while (i < text.Length)
        {
            char c = text[i++];
            if (c == quote || c == '\\')
            {
                sb.Append('\\').Append(c);
            }
            else if (c == '\n')
            {
                sb.Append("\\n");
            }
            else if (c == '\r')
            {
                sb.Append("\\r");
            }
            else if (c == '\t')
            {
                sb.Append("\\t");
            }
            else if (c < 0x20 || c == 0x7f)
            {
                sb.Append("\\x").Append(((int)c).ToString("x2", CultureInfo.InvariantCulture));
            }
            else if (char.IsHighSurrogate(c) && i < text.Length && char.IsLowSurrogate(text[i]))
            {
                int codePoint = char.ConvertToUtf32(c, text[i]);
                if (IsPrintable(text, i - 1))
                    sb.Append(c).Append(text[i]);
                else
                    sb.Append("\\U").Append(codePoint.ToString("x8", CultureInfo.InvariantCulture));
                i++;
            }
            else if (c < 0x7f || (!char.IsSurrogate(c) && IsPrintable(text, i - 1)))
            {
                sb.Append(c);
            }
            else if (c < 0x100)
            {
                sb.Append("\\x").Append(((int)c).ToString("x2", CultureInfo.InvariantCulture));
            }
            else
            {
                sb.Append("\\u").Append(((int)c).ToString("x4", CultureInfo.InvariantCulture));
            }
        }

        return sb.Append(quote).ToString();
    }

    private static bool IsPrintable(string text, int index)
    {
        var category = char.GetUnicodeCategory(text, index);
        return category is not (UnicodeCategory.Control or UnicodeCategory.Format or UnicodeCategory.Surrogate or UnicodeCategory.PrivateUse or UnicodeCategory.OtherNotAssigned
            or UnicodeCategory.LineSeparator or UnicodeCategory.ParagraphSeparator or UnicodeCategory.SpaceSeparator);
    }

    /// <summary>The escape Python's <c>repr</c> / codec messages use for a code point (<c>\xNN</c>, <c>\uNNNN</c>, <c>\UNNNNNNNN</c>).</summary>
    internal static string EscapeCodePoint(int code)
    {
        if (code < 0x100)
            return "\\x" + code.ToString("x2", CultureInfo.InvariantCulture);
        return code < 0x10000 ? "\\u" + code.ToString("x4", CultureInfo.InvariantCulture) : "\\U" + code.ToString("x8", CultureInfo.InvariantCulture);
    }

    /// <summary><c>text.upper()</c> (the one expansion that matters for the letters of a matrix: U+00DF gives <c>SS</c>).</summary>
    internal static string Upper(string text) => text.ToUpperInvariant().Replace("\u00DF", "SS", StringComparison.Ordinal);

    /// <summary><c>text.lower()</c>.</summary>
    internal static string Lower(string text) => text.ToLowerInvariant();

    /// <summary>True when the text holds a UTF-16 surrogate (only then do UTF-16 units and code points differ).</summary>
    internal static bool HasSurrogate(string text) => text.AsSpan().IndexOfAnyInRange('\uD800', '\uDFFF') >= 0;

    /// <summary><c>len(text)</c>: the number of code points (a surrogate pair is one, a lone surrogate is one).</summary>
    internal static int Length(string text)
    {
        int n = text.Length;
        if (!HasSurrogate(text))
            return n;
        int i = 0;
        while (i + 1 < text.Length)
        {
            if (char.IsHighSurrogate(text[i]) && char.IsLowSurrogate(text[i + 1]))
            {
                n--;
                i += 2;
            }
            else
            {
                i++;
            }
        }

        return n;
    }

    /// <summary><c>list(text)</c>: the code points of a string, each as a string.</summary>
    internal static IEnumerable<string> Characters(string text)
    {
        int i = 0;
        while (i < text.Length)
        {
            int width = char.IsHighSurrogate(text[i]) && i + 1 < text.Length && char.IsLowSurrogate(text[i + 1]) ? 2 : 1;
            yield return text.Substring(i, width);
            i += width;
        }
    }

    /// <summary>The UTF-16 offset of code point number <paramref name="codePoints"/> (<c>0 &lt;= codePoints &lt;= len(text)</c>).</summary>
    internal static int Offset(string text, int codePoints)
    {
        if (!HasSurrogate(text))
            return codePoints;
        int i = 0;
        for (int n = 0; n < codePoints; n++)
            i += i + 1 < text.Length && char.IsHighSurrogate(text[i]) && char.IsLowSurrogate(text[i + 1]) ? 2 : 1;
        return i;
    }

    /// <summary><c>text[start:stop]</c> for non-negative code point indices that may lie beyond the end (Python clamps them).</summary>
    internal static string Slice(string text, long start, long stop)
    {
        int length = Length(text);
        int a = (int)Math.Min(Math.Max(start, 0), length);
        int b = (int)Math.Min(Math.Max(stop, 0), length);
        if (b <= a)
            return "";
        int ua = Offset(text, a);
        return text.Substring(ua, Offset(text, b) - ua);
    }

    /// <summary><c>text[:count]</c> (a count beyond the end gives the whole text).</summary>
    internal static string Truncate(string text, int count) => Slice(text, 0, count);

    /// <summary><c>text.ljust(width)</c>: padded with spaces on the right up to <paramref name="width"/> code points.</summary>
    internal static string PadRight(string text, int width) => text + new string(' ', Math.Max(0, width - Length(text)));

    /// <summary><c>text.rjust(width)</c>: padded with spaces on the left up to <paramref name="width"/> code points.</summary>
    internal static string PadLeft(string text, int width) => new string(' ', Math.Max(0, width - Length(text))) + text;

    /// <summary>Python's string ordering (<c>a &lt; b</c>): by code point, not by UTF-16 unit (the two differ for a character above U+FFFF against one in U+E000..U+FFFF).</summary>
    internal static int CompareCodePoints(string a, string b)
    {
        int i = 0;
        int j = 0;
        while (i < a.Length && j < b.Length)
        {
            int x = char.IsHighSurrogate(a[i]) && i + 1 < a.Length && char.IsLowSurrogate(a[i + 1]) ? char.ConvertToUtf32(a[i], a[i + 1]) : a[i];
            int y = char.IsHighSurrogate(b[j]) && j + 1 < b.Length && char.IsLowSurrogate(b[j + 1]) ? char.ConvertToUtf32(b[j], b[j + 1]) : b[j];
            if (x != y)
                return x < y ? -1 : 1;
            i += x > 0xFFFF ? 2 : 1;
            j += y > 0xFFFF ? 2 : 1;
        }

        return (a.Length - i).CompareTo(b.Length - j) switch { < 0 => -1, > 0 => 1, _ => 0 };
    }

    /// <summary>A comparer with Python's string ordering (<c>sorted(list_of_str)</c>).</summary>
    internal static readonly IComparer<string> CodePointComparer = Comparer<string>.Create(CompareCodePoints);

    /// <summary><c>"%{width}.{decimals}f" % value</c>: fixed-point text of the exact binary value, rounded half to even (<c>inf</c> / <c>nan</c> as Python prints them, a negative value that rounds to zero keeps its minus sign).</summary>
    internal static string FormatFixed(double value, int decimals, int minWidth = 0)
    {
        string text;
        if (double.IsNaN(value))
        {
            text = "nan";
        }
        else if (double.IsInfinity(value))
        {
            text = value > 0 ? "inf" : "-inf";
        }
        else
        {
            long bits = BitConverter.DoubleToInt64Bits(value);
            bool negative = bits < 0;
            int exponent = (int)((bits >> 52) & 0x7FF);
            long mantissa = bits & 0xFFFFFFFFFFFFFL;
            if (exponent == 0)
                exponent = 1;
            else
                mantissa |= 1L << 52;
            exponent -= 1075;
            System.Numerics.BigInteger numerator = mantissa;
            System.Numerics.BigInteger denominator = 1;
            if (exponent > 0)
                numerator <<= exponent;
            else
                denominator <<= -exponent;
            numerator *= System.Numerics.BigInteger.Pow(10, decimals);
            var quotient = System.Numerics.BigInteger.DivRem(numerator, denominator, out var remainder);
            int cmp = (remainder * 2).CompareTo(denominator);
            if (cmp > 0 || (cmp == 0 && !quotient.IsEven))
                quotient += 1;
            string digits = quotient.ToString(CultureInfo.InvariantCulture).PadLeft(decimals + 1, '0');
            text = (negative ? "-" : "") + (decimals == 0 ? digits : digits[..^decimals] + "." + digits[^decimals..]);
        }

        return text.PadLeft(minWidth);
    }

    /// <summary><c>str.isspace()</c> of one character (Unicode White_Space plus the separators U+001C..U+001F).</summary>
    internal static bool IsSpace(char c) => c is (>= '\t' and <= '\r') or (>= '\u001c' and <= ' ') or '\u0085' or '\u00a0' or '\u1680' or (>= '\u2000' and <= '\u200a') or '\u2028' or '\u2029' or '\u202f' or '\u205f' or '\u3000';

    /// <summary><c>text.strip()</c> (without argument).</summary>
    internal static string Strip(string text)
    {
        int a = 0;
        int b = text.Length;
        while (a < b && IsSpace(text[a]))
            a++;
        while (b > a && IsSpace(text[b - 1]))
            b--;
        return text[a..b];
    }

    /// <summary><c>text.split()</c> (without argument): the maximal runs of non-space characters.</summary>
    internal static List<string> Split(string text)
    {
        var words = new List<string>();
        int i = 0;
        while (i < text.Length)
        {
            while (i < text.Length && IsSpace(text[i]))
                i++;
            int start = i;
            while (i < text.Length && !IsSpace(text[i]))
                i++;
            if (i > start)
                words.Add(text[start..i]);
        }

        return words;
    }

    /// <summary><c>int(text)</c> in base 10: optional white space and sign, digits (any Unicode decimal digit) with single underscores between digits. Returns false where Python raises <c>ValueError</c>.</summary>
    internal static bool TryParseInt(string text, out System.Numerics.BigInteger value)
    {
        value = System.Numerics.BigInteger.Zero;
        string t = Strip(text);
        if (t.Length == 0)
            return false;
        int i = 0;
        bool negative = false;
        if (t[0] is '+' or '-')
        {
            negative = t[0] == '-';
            i = 1;
        }

        if (i >= t.Length)
            return false;
        var digits = new StringBuilder();
        bool lastUnderscore = true;
        foreach (var rune in t[i..].EnumerateRunes())
        {
            if (rune.Value == '_')
            {
                if (lastUnderscore)
                    return false;
                lastUnderscore = true;
                continue;
            }

            int d = System.Text.Rune.IsDigit(rune) ? (int)System.Text.Rune.GetNumericValue(rune) : -1;
            if (d < 0)
                return false;
            digits.Append((char)('0' + d));
            lastUnderscore = false;
        }

        if (lastUnderscore)
            return false;
        value = System.Numerics.BigInteger.Parse(digits.ToString(), CultureInfo.InvariantCulture);
        if (negative)
            value = -value;
        return true;
    }

    /// <summary><c>float(text)</c>: white space, sign, decimal digits with underscores, a fraction and an exponent, <c>inf</c> / <c>infinity</c> / <c>nan</c> in any case. Returns false where Python raises <c>ValueError</c>.</summary>
    internal static bool TryParseFloat(string text, out double value)
    {
        value = 0;
        string t = Strip(text).ToLowerInvariant();
        if (t.Length == 0)
            return false;
        string body = t[0] is '+' or '-' ? t[1..] : t;
        bool negative = t[0] == '-';
        if (body is "inf" or "infinity")
        {
            value = negative ? double.NegativeInfinity : double.PositiveInfinity;
            return true;
        }

        if (body == "nan")
        {
            value = double.NaN;
            return true;
        }

        if (!FloatSyntax.IsMatch(body))
            return false;
        string clean = body.Replace("_", "", StringComparison.Ordinal);
        if (!double.TryParse(clean, NumberStyles.Float, CultureInfo.InvariantCulture, out double d))
            return false;
        value = negative ? -d : d;
        return true;
    }

    private static readonly System.Text.RegularExpressions.Regex FloatSyntax = new(
        @"^(?:(?:[0-9]+(?:_[0-9]+)*)(?:\.(?:[0-9]+(?:_[0-9]+)*)?)?|\.[0-9]+(?:_[0-9]+)*)(?:e[+-]?[0-9]+(?:_[0-9]+)*)?$",
        System.Text.RegularExpressions.RegexOptions.CultureInvariant);

    /// <summary><c>round(value, 3)</c> (half to even on the exact binary value) as a float.</summary>
    internal static double Round3(double value)
    {
        if (double.IsNaN(value) || double.IsInfinity(value))
            return value;
        decimal exact;
        try
        {
            exact = new decimal(value);
        }
        catch (OverflowException)
        {
            return value;
        }

        if ((double)exact == value && Math.Abs(exact) < 1e15m)
            return (double)Math.Round(exact, 3, MidpointRounding.ToEven);
        return double.Parse(value.ToString("F3", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
    }

    /// <summary><c>text.encode("ASCII")</c> as a check: a <c>UnicodeEncodeError</c> (an <see cref="ArgumentException"/> here) names the first run of non-ASCII code points ("character '\xe9' in position 3" or "characters in position 3-5").</summary>
    internal static void EnsureAscii(string text)
    {
        int position = 0;
        for (int i = 0; i < text.Length;)
        {
            int code = char.IsHighSurrogate(text[i]) && i + 1 < text.Length && char.IsLowSurrogate(text[i + 1]) ? char.ConvertToUtf32(text[i], text[i + 1]) : text[i];
            if (code <= 127)
            {
                i += code > 0xFFFF ? 2 : 1;
                position++;
                continue;
            }

            int first = code;
            int run = 0;
            while (i < text.Length)
            {
                int c = char.IsHighSurrogate(text[i]) && i + 1 < text.Length && char.IsLowSurrogate(text[i + 1]) ? char.ConvertToUtf32(text[i], text[i + 1]) : text[i];
                if (c <= 127)
                    break;
                i += c > 0xFFFF ? 2 : 1;
                run++;
            }

            throw new ArgumentException(run == 1
                ? $"'ascii' codec can't encode character '{EscapeCodePoint(first)}' in position {position}: ordinal not in range(128)"
                : $"'ascii' codec can't encode characters in position {position}-{position + run - 1}: ordinal not in range(128)");
        }
    }
}
