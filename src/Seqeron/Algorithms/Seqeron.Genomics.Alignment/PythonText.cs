using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's text conventions of the Biopython objects (B09 WP106): <c>str(value)</c> / <c>repr(value)</c> of annotation values (None, bools, ints, floats, strings, lists, dicts) and <c>repr(str)</c> with its quote and escape rules.</summary>
internal static class PythonText
{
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
                return AlignmentCoordinateFormats.PyStr(value);
            default:
                return value.ToJsonString();
        }
    }

    /// <summary><c>repr(text)</c>: single quotes unless the text holds a single and no double quote; backslash, the chosen quote, <c>\n \r \t</c> and non-printable characters escaped.</summary>
    internal static string ReprString(string text)
    {
        char quote = text.Contains('\'') && !text.Contains('"') ? '"' : '\'';
        var sb = new StringBuilder(text.Length + 2);
        sb.Append(quote);
        for (int i = 0; i < text.Length; i++)
        {
            char c = text[i];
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
            else if (c < 0x7f || IsPrintable(text, i))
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
        for (; i < t.Length; i++)
        {
            char c = t[i];
            if (c == '_')
            {
                if (lastUnderscore)
                    return false;
                lastUnderscore = true;
                continue;
            }

            int d = char.IsDigit(c) ? (int)char.GetNumericValue(c) : -1;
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
}
