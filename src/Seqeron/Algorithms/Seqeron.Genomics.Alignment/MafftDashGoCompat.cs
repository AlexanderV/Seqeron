#pragma warning disable S3776, S1541, S138, S107, S3241
using System.Globalization;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Alignment;

/// <summary>The texts of the Go standard library that <c>dash_client.go</c> writes to its standard error: <c>strconv</c> errors, the syntax errors of <c>encoding/json</c>, <c>fmt.Sprint</c> of a struct.</summary>
internal static class MafftDashGo
{
    /// <summary><c>strconv.Quote</c> of an ASCII / Latin-1 text (the cases the client can meet: printable characters, the usual escapes, <c>\xNN</c> for the rest).</summary>
    internal static string Quote(string s)
    {
        var sb = new StringBuilder("\"");
        foreach (char c in s)
        {
            switch (c)
            {
                case '"': sb.Append("\\\""); break;
                case '\\': sb.Append("\\\\"); break;
                case '\n': sb.Append("\\n"); break;
                case '\r': sb.Append("\\r"); break;
                case '\t': sb.Append("\\t"); break;
                case '\a': sb.Append("\\a"); break;
                case '\b': sb.Append("\\b"); break;
                case '\f': sb.Append("\\f"); break;
                case '\v': sb.Append("\\v"); break;
                default:
                    if (c < 0x20 || c == 0x7f)
                        sb.Append("\\x").Append(((int)c).ToString("x2", CultureInfo.InvariantCulture));
                    else
                        sb.Append(c);
                    break;
            }
        }
        return sb.Append('"').ToString();
    }

    /// <summary><c>strconv.Atoi</c>: the value, or the text of the error (<c>strconv.Atoi: parsing "x": invalid syntax</c>).</summary>
    internal static (int Value, string? Error) Atoi(string s)
    {
        string syntax = "strconv.Atoi: parsing " + Quote(s) + ": invalid syntax";
        if (s.Length == 0)
            return (0, syntax);
        int i = 0;
        if (s[0] is '+' or '-')
        {
            i = 1;
            if (s.Length == 1)
                return (0, syntax);
        }
        for (; i < s.Length; i++)
            if (s[i] < '0' || s[i] > '9')
                return (0, syntax);
        // Go's int is 64 bit; the sequence lengths and residue numbers the client reads always fit a 32 bit int, a larger value is refused like an out of range index would be
        if (!long.TryParse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long value) || value > int.MaxValue || value < int.MinValue)
            return (0, "strconv.Atoi: parsing " + Quote(s) + ": value out of range");
        return ((int)value, null);
    }

    /// <summary><c>strconv.ParseFloat(string(oneByte), 64)</c>: the value of a digit, otherwise the error text.</summary>
    internal static (double Value, string? Error) ParseFloatChar(char c)
        => c >= '0' && c <= '9' ? (c - '0', null) : (0, "strconv.ParseFloat: parsing " + Quote(c.ToString()) + ": invalid syntax");

    /// <summary>The lines <c>bufio.Scanner</c> (<c>ScanLines</c>, the default 64 KiB buffer) returns: split at '\n', a '\r' before it dropped, the last line without a newline kept only when not empty; a line of 65 536 bytes or more ends the scan silently (<c>ErrTooLong</c>, which the client never reads).</summary>
    internal static List<string> ScanLines(string text, int maxToken = 65536)
    {
        var lines = new List<string>();
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos);
            string line;
            int next;
            if (nl < 0)
            {
                line = text[pos..];
                next = text.Length;
            }
            else
            {
                line = text[pos..nl];
                next = nl + 1;
            }
            if (line.Length >= maxToken)
                break;
            if (line.EndsWith('\r'))
                line = line[..^1];
            lines.Add(line);
            pos = next;
        }
        return lines;
    }

    #region encoding/json

    /// <summary>The text of the error that <c>json.Unmarshal</c> gives for a text that is not valid JSON (<c>invalid character '&lt;' looking for beginning of value</c>, <c>unexpected end of JSON input</c>), <c>null</c> for valid JSON.</summary>
    internal static string? SyntaxError(string s)
    {
        var p = new JsonCheck(s);
        return p.Check();
    }

    private sealed class JsonCheck(string s)
    {
        private int _i;

        private static string QuoteChar(char c)
        {
            if (c == '\'')
                return "'\\''";
            if (c == '"')
                return "'\"'";
            string q = Quote(c.ToString());
            return "'" + q[1..^1] + "'";
        }

        private string Err(string ctx) => "invalid character " + QuoteChar(s[_i]) + " " + ctx;

        private string? SkipSpace()
        {
            while (_i < s.Length && s[_i] is ' ' or '\t' or '\r' or '\n')
                _i++;
            return null;
        }

        internal string? Check()
        {
            SkipSpace();
            if (_i >= s.Length)
                return "unexpected end of JSON input";
            string? e = Value();
            if (e != null)
                return e;
            SkipSpace();
            if (_i < s.Length)
                return Err("after top-level value");
            return null;
        }

        private string? Value()
        {
            if (_i >= s.Length)
                return "unexpected end of JSON input";
            char c = s[_i];
            switch (c)
            {
                case '{': return Obj();
                case '[': return Arr();
                case '"': return Str();
                case '-':
                case >= '0' and <= '9':
                    return Num();
                case 't': return Lit("true");
                case 'f': return Lit("false");
                case 'n': return Lit("null");
                default: return Err("looking for beginning of value");
            }
        }

        private string? Lit(string word)
        {
            for (int k = 1; k < word.Length; k++)
            {
                _i++;
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] != word[k])
                    return Err("in literal " + word + " (expecting '" + word[k] + "')");
            }
            _i++;
            return null;
        }

        private string? Num()
        {
            if (s[_i] == '-')
            {
                _i++;
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] is < '0' or > '9')
                    return Err("in numeric literal");
            }
            if (s[_i] == '0')
            {
                _i++;
            }
            else
            {
                while (_i < s.Length && s[_i] is >= '0' and <= '9')
                    _i++;
            }
            if (_i < s.Length && s[_i] == '.')
            {
                _i++;
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] is < '0' or > '9')
                    return Err("after decimal point in numeric literal");
                while (_i < s.Length && s[_i] is >= '0' and <= '9')
                    _i++;
            }
            if (_i < s.Length && s[_i] is 'e' or 'E')
            {
                _i++;
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] is '+' or '-')
                {
                    _i++;
                    if (_i >= s.Length)
                        return "unexpected end of JSON input";
                }
                if (s[_i] is < '0' or > '9')
                    return Err("in exponent of numeric literal");
                while (_i < s.Length && s[_i] is >= '0' and <= '9')
                    _i++;
            }
            return null;
        }

        private string? Str()
        {
            _i++;
            while (true)
            {
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                char c = s[_i];
                if (c == '"')
                {
                    _i++;
                    return null;
                }
                if (c == '\\')
                {
                    _i++;
                    if (_i >= s.Length)
                        return "unexpected end of JSON input";
                    char e = s[_i];
                    if (e == 'u')
                    {
                        for (int k = 0; k < 4; k++)
                        {
                            _i++;
                            if (_i >= s.Length)
                                return "unexpected end of JSON input";
                            if (!Uri.IsHexDigit(s[_i]))
                                return Err("in \\u hexadecimal character escape");
                        }
                    }
                    else if ("\"\\/bfnrt".IndexOf(e) < 0)
                    {
                        return Err("in string escape code");
                    }
                    _i++;
                    continue;
                }
                if (c < 0x20)
                    return Err("in string literal");
                _i++;
            }
        }

        private string? Arr()
        {
            _i++;
            SkipSpace();
            if (_i >= s.Length)
                return "unexpected end of JSON input";
            if (s[_i] == ']')
            {
                _i++;
                return null;
            }
            while (true)
            {
                string? e = Value();
                if (e != null)
                    return e;
                SkipSpace();
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] == ',')
                {
                    _i++;
                    SkipSpace();
                    continue;
                }
                if (s[_i] == ']')
                {
                    _i++;
                    return null;
                }
                return Err("after array element");
            }
        }

        private string? Obj()
        {
            _i++;
            SkipSpace();
            if (_i >= s.Length)
                return "unexpected end of JSON input";
            if (s[_i] == '}')
            {
                _i++;
                return null;
            }
            while (true)
            {
                SkipSpace();
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] != '"')
                    return Err("looking for beginning of object key string");
                string? e = Str();
                if (e != null)
                    return e;
                SkipSpace();
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] != ':')
                    return Err("after object key");
                _i++;
                SkipSpace();
                e = Value();
                if (e != null)
                    return e;
                SkipSpace();
                if (_i >= s.Length)
                    return "unexpected end of JSON input";
                if (s[_i] == ',')
                {
                    _i++;
                    continue;
                }
                if (s[_i] == '}')
                {
                    _i++;
                    return null;
                }
                return Err("after object key:value pair");
            }
        }
    }

    internal enum FieldKind { Int, String, Bool }

    /// <summary>
    /// <c>json.Unmarshal(text, &amp;struct)</c> for a struct of the client: the keys match a field by name, an exact match before a match that ignores the case, the last duplicate wins, unknown keys and <c>null</c> are skipped, a value of the wrong type
    /// stores nothing and gives <c>json: cannot unmarshal X into Go struct field T.F of type int</c> (the first such error is returned after the whole text was read).
    /// </summary>
    /// <returns>The values by field name (<c>int</c> / <c>string</c> / <c>bool</c>) and the error text or <c>null</c>.</returns>
    internal static (Dictionary<string, object> Values, string? Error) Unmarshal(string text, string typeName, IReadOnlyList<(string Name, FieldKind Kind)> fields)
    {
        var values = new Dictionary<string, object>();
        string? syntax = SyntaxError(text);
        if (syntax != null)
            return (values, syntax);
        using var doc = JsonDocument.Parse(text, new JsonDocumentOptions { MaxDepth = 10000 });
        var root = doc.RootElement;
        string Describe(JsonElement e) => e.ValueKind switch
        {
            JsonValueKind.Object => "object",
            JsonValueKind.Array => "array",
            JsonValueKind.String => "string",
            JsonValueKind.Number => "number",
            _ => "bool",
        };
        if (root.ValueKind == JsonValueKind.Null)
            return (values, null);
        if (root.ValueKind != JsonValueKind.Object)
            return (values, "json: cannot unmarshal " + Describe(root) + " into Go value of type main." + typeName);
        string? first = null;
        foreach (var prop in root.EnumerateObject())
        {
            var f = fields.Where(x => x.Name == prop.Name).Cast<(string Name, FieldKind Kind)?>().FirstOrDefault()
                    ?? fields.Where(x => string.Equals(x.Name, prop.Name, StringComparison.OrdinalIgnoreCase)).Cast<(string Name, FieldKind Kind)?>().FirstOrDefault();
            if (f == null || prop.Value.ValueKind == JsonValueKind.Null)
                continue;
            var v = prop.Value;
            string goType = f.Value.Kind switch { FieldKind.Int => "int", FieldKind.String => "string", _ => "bool" };
            bool ok = false;
            switch (f.Value.Kind)
            {
                case FieldKind.Int:
                    if (v.ValueKind == JsonValueKind.Number)
                    {
                        if (long.TryParse(v.GetRawText(), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long l))
                        {
                            values[f.Value.Name] = (int)Math.Clamp(l, int.MinValue, int.MaxValue);
                            ok = true;
                        }
                        else
                        {
                            first ??= "json: cannot unmarshal number " + v.GetRawText() + " into Go struct field " + typeName + "." + f.Value.Name + " of type int";
                            continue;
                        }
                    }
                    break;
                case FieldKind.String:
                    if (v.ValueKind == JsonValueKind.String)
                    {
                        values[f.Value.Name] = v.GetString() ?? "";
                        ok = true;
                    }
                    break;
                default:
                    if (v.ValueKind is JsonValueKind.True or JsonValueKind.False)
                    {
                        values[f.Value.Name] = v.GetBoolean();
                        ok = true;
                    }
                    break;
            }
            if (!ok)
                first ??= "json: cannot unmarshal " + Describe(v) + " into Go struct field " + typeName + "." + f.Value.Name + " of type " + goType;
        }
        return (values, first);
    }

    #endregion
}
