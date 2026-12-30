using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// CPython text of numbers and strings as <c>str()</c> / <c>repr()</c> write them (used where a Python tool prints a value with <c>str</c>
/// or a list with <c>repr</c>, e.g. the R script of <c>macs3 callpeak</c> and its <c># ChIP-seq file = ['x.bed']</c> header line).
/// </summary>
public static class PythonNumberFormat
{
    /// <summary>
    /// <c>repr(float)</c> (= <c>str(float)</c> and the <c>str(numpy.float64)</c> of NumPy 2): the shortest digit string that round-trips, in
    /// fixed notation for decimal exponents -4 … 15 (always with a fractional part, "5.0") and otherwise as <c>d.ddde+XX</c>
    /// (at least two exponent digits); "nan", "inf", "-inf".
    /// </summary>
    public static string Repr(double value)
    {
        if (double.IsNaN(value))
            return "nan";
        if (double.IsInfinity(value))
            return value > 0 ? "inf" : "-inf";
        string sign = double.IsNegative(value) ? "-" : "";
        if (value == 0)
            return sign + "0.0";

        var (digits, decpt) = ShortestDigits(value);
        if (decpt <= -4 || decpt > 16)
        {
            int x = decpt - 1;
            string mantissa = digits.Length == 1 ? digits : digits[..1] + "." + digits[1..];
            return string.Create(CultureInfo.InvariantCulture, $"{sign}{mantissa}e{(x < 0 ? '-' : '+')}{Math.Abs(x):00}");
        }
        if (decpt <= 0)
            return sign + "0." + new string('0', -decpt) + digits;
        if (digits.Length <= decpt)
            return sign + digits + new string('0', decpt - digits.Length) + ".0";
        return sign + digits[..decpt] + "." + digits[decpt..];
    }

    /// <summary>
    /// The shortest digit string that round-trips <paramref name="value"/> and the position of the decimal point: |value| = 0.DIGITS x 10^<c>DecimalPoint</c>
    /// (digits without leading or trailing zeros; "0" with point 1 for zero). Shared by the <c>repr</c> of Python and the <c>Double.toString</c> of Java, which only differ in layout.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is NaN or infinite.</exception>
    public static (string Digits, int DecimalPoint) ShortestDigits(double value)
    {
        if (double.IsNaN(value) || double.IsInfinity(value))
            throw new ArgumentOutOfRangeException(nameof(value), value, "A finite value is required.");
        if (value == 0)
            return ("0", 1);
        string r = Math.Abs(value).ToString("R", CultureInfo.InvariantCulture);
        int exponent10 = 0;
        int e = r.IndexOfAny(['E', 'e']);
        if (e >= 0)
        {
            exponent10 = int.Parse(r.AsSpan(e + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
            r = r[..e];
        }
        int point = r.IndexOf('.');
        string digits = point < 0 ? r : r.Remove(point, 1);
        int decpt = (point < 0 ? r.Length : point) + exponent10;
        int leading = digits.Length - digits.TrimStart('0').Length;
        digits = digits.TrimStart('0').TrimEnd('0');
        return (digits, decpt - leading);
    }

    /// <summary><c>repr(str)</c>: single quotes (double quotes when the text has a single and no double quote), backslash escapes for <c>\</c>, the quote, <c>\t \n \r</c> and the other control characters (<c>\xNN</c>).</summary>
    public static string Repr(string value)
    {
        ArgumentNullException.ThrowIfNull(value);
        char quote = value.Contains('\'') && !value.Contains('"') ? '"' : '\'';
        var sb = new StringBuilder().Append(quote);
        foreach (char c in value)
        {
            if (c == quote || c == '\\')
                sb.Append('\\').Append(c);
            else if (c == '\t')
                sb.Append("\\t");
            else if (c == '\n')
                sb.Append("\\n");
            else if (c == '\r')
                sb.Append("\\r");
            else if (c < 0x20 || c == 0x7F)
                sb.Append(string.Create(CultureInfo.InvariantCulture, $"\\x{(int)c:x2}"));
            else
                sb.Append(c);
        }
        return sb.Append(quote).ToString();
    }

    /// <summary><c>repr(list of str)</c>: <c>['a', 'b']</c>, <c>[]</c> when empty.</summary>
    public static string Repr(IEnumerable<string> values)
    {
        ArgumentNullException.ThrowIfNull(values);
        return "[" + string.Join(", ", values.Select(Repr)) + "]";
    }

    /// <summary>
    /// <c>repr(bytes)</c> of the UTF-8 bytes of <paramref name="value"/>, <c>b'x'</c> (what <c>"%s" % bytes_value</c> prints: MACS3 writes it
    /// into its bedGraph track lines): quotes as for <see cref="Repr(string)"/>, <c>\xNN</c> for bytes outside printable ASCII.
    /// </summary>
    public static string BytesRepr(string value)
    {
        ArgumentNullException.ThrowIfNull(value);
        var bytes = Encoding.UTF8.GetBytes(value);
        char quote = bytes.Contains((byte)'\'') && !bytes.Contains((byte)'"') ? '"' : '\'';
        var sb = new StringBuilder("b").Append(quote);
        foreach (byte b in bytes)
        {
            if (b == quote || b == '\\')
                sb.Append('\\').Append((char)b);
            else if (b == '\t')
                sb.Append("\\t");
            else if (b == '\n')
                sb.Append("\\n");
            else if (b == '\r')
                sb.Append("\\r");
            else if (b < 0x20 || b >= 0x7F)
                sb.Append(string.Create(CultureInfo.InvariantCulture, $"\\x{b:x2}"));
            else
                sb.Append((char)b);
        }
        return sb.Append(quote).ToString();
    }
}
