using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>Bio.Seq.UndefinedSequenceError</c> (a <c>ValueError</c>): the letters of a <c>Seq(None, length=n)</c> were asked for.</summary>
public sealed class PythonUndefinedSequenceErrorException(string message) : ArgumentException(message);

/// <summary>Python's <c>NotImplementedError</c>.</summary>
public sealed class PythonNotImplementedErrorException(string message) : InvalidOperationException(message);

/// <summary>
/// The writers of <c>Bio/SeqIO/InsdcIO.py</c> of Biopython 1.88 as <c>AlignIO.write</c> reaches them for <c>embl</c>, <c>gb</c> / <c>genbank</c> and <c>imgt</c> (B09 WP108b, F404, R15-7a item 7, second part): the LOCUS / ID / AC / DE / KW / OS / OC / PR / DBLINK /
/// REFERENCE (RN, RP, RX, RG, RA, RT, RL) / COMMENT (CC) / CONTIG (CO) / ORIGIN (SQ) lines, the feature table (<c>_insdc_location_string</c> with its special cases, location and qualifier wrapping at 80 columns, the
/// quote rules, the <c>BiopythonWarning</c>s of keys and over-long lines) and the exceptions of the original for annotation values of the wrong type (the writers use them through <c>str()</c>, <c>join()</c>, <c>len()</c>, <c>strip()</c>, <c>in</c>).
/// JSON convention of the record model (<c>record.annotations</c> is a <see cref="JsonObject"/>): a <c>Bio.SeqFeature.Reference</c> is an object <c>{"__type__": "Reference", "location": [location JSON of <see cref="SeqFeatureJson"/>, ...], "authors", "consrtm", "title",
/// "journal", "medline_id", "pubmed_id", "comment"}</c> (any other entry of the list is not a reference and is skipped, as the original does), a <c>datetime.date</c> is <c>{"__type__": "date", "value": "YYYY-MM-DD"}</c> and a <c>datetime.datetime</c>
/// is <c>{"__type__": "datetime", "value": "YYYY-MM-DDTHH:MM:SS"}</c>; the letters of <c>Seq(None, length=n)</c> are undefined (<see cref="SeqRecord.UndefinedLength"/>: the CONTIG annotation is written instead of the sequence).
/// </summary>
internal sealed class SeqIoInsdcWriter
{
    private const int MaxWidth = 80;
    private static readonly string[] Months = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];

    private static readonly HashSet<string> NoQuote = new(StringComparer.Ordinal)
    {
        "anticodon", "citation", "codon_start", "compare", "direction", "estimated_length", "mod_base", "number", "rpt_type", "rpt_unit_range", "tag_peptide", "transl_except", "transl_table",
    };

    private static readonly string[] GenBankDivisions = ["PRI", "ROD", "MAM", "VRT", "INV", "PLN", "BCT", "VRL", "PHG", "SYN", "UNA", "EST", "PAT", "STS", "GSS", "HTG", "HTC", "ENV", "CON", "TSA"];
    private static readonly string[] EmblDivisions = ["PHG", "ENV", "FUN", "HUM", "INV", "MAM", "VRT", "MUS", "PLN", "PRO", "ROD", "SYN", "TGN", "UNC", "VRL", "XXX"];

    private readonly StringBuilder _handle;
    private readonly ICollection<string> _warnings;
    private readonly bool _genBank;
    private readonly int _qualifierIndent;
    private readonly string _qualifierIndentStr;
    private readonly string _qualifierIndentTemplate;
    private readonly string _featureHeader;

    private SeqIoInsdcWriter(StringBuilder handle, ICollection<string> warnings, string format)
    {
        _handle = handle;
        _warnings = warnings;
        _genBank = format is "gb" or "genbank";
        if (_genBank)
        {
            _qualifierIndent = 21;
            _qualifierIndentStr = new string(' ', 21);
            _qualifierIndentTemplate = "     {0}                ";
            _featureHeader = "FEATURES             Location/Qualifiers\n";
        }
        else if (format == "imgt")
        {
            _qualifierIndent = 25;
            _qualifierIndentStr = "FT" + new string(' ', 23);
            _qualifierIndentTemplate = "FT   {0}                    ";
            _featureHeader = "FH   Key                 Location/Qualifiers\nFH\n";
        }
        else
        {
            _qualifierIndent = 21;
            _qualifierIndentStr = "FT" + new string(' ', 19);
            _qualifierIndentTemplate = "FT   {0}                ";
            _featureHeader = "FH   Key             Location/Qualifiers\nFH\n";
        }
    }

    /// <summary><c>writer.write_record(record)</c> of <c>GenBankWriter</c> (<c>gb</c>, <c>genbank</c>), <c>EmblWriter</c> (<c>embl</c>) or <c>ImgtWriter</c> (<c>imgt</c>).</summary>
    internal static void Write(StringBuilder handle, SeqRecord record, string format, ICollection<string> warnings)
    {
        var writer = new SeqIoInsdcWriter(handle, warnings, format);
        if (writer._genBank)
            writer.WriteGenBankRecord(record);
        else
            writer.WriteEmblRecord(record);
    }

    private int HeaderWidth => _genBank ? 12 : 5;

    private void Warn(string message) => BiopythonWarnings.Add(_warnings, message);

    // ------------------------------------------------------------------ Python helpers on JSON-typed values ----

    private static bool IsString(JsonNode? node, out string text)
    {
        if (node is JsonValue v && v.TryGetValue<string>(out var s))
        {
            text = s;
            return true;
        }

        text = "";
        return false;
    }

    private static bool IsTagged(JsonNode? node, string type) => node is JsonObject o && o["__type__"] is JsonValue v && v.TryGetValue<string>(out var t) && t == type;

    /// <summary><c>repr(value)</c> of an annotation value, with the reprs of <c>datetime.date</c> / <c>datetime.datetime</c> for the tagged objects.</summary>
    private static string AnnotationRepr(JsonNode? node)
    {
        if (IsTagged(node, "date") || IsTagged(node, "datetime"))
        {
            var o = (JsonObject)node!;
            string value = o["value"]!.GetValue<string>();
            bool isDate = IsTagged(node, "date");
            var parts = value.Split('-', 'T', ':').Select(p => int.Parse(p, CultureInfo.InvariantCulture)).ToList();
            if (isDate)
                return $"datetime.date({parts[0]}, {parts[1]}, {parts[2]})";
            string tail = parts[5] != 0 ? $", {parts[3]}, {parts[4]}, {parts[5]}" : $", {parts[3]}, {parts[4]}";
            return $"datetime.datetime({parts[0]}, {parts[1]}, {parts[2]}{tail})";
        }

        if (node is JsonArray a)
            return "[" + string.Join(", ", a.Select(AnnotationRepr)) + "]";
        return PythonText.Repr(node);
    }

    private static bool IsInteger(JsonNode? node) => node is JsonValue v && (v.TryGetValue<bool>(out _) || (v.GetValueKind() == System.Text.Json.JsonValueKind.Number && node.ToJsonString().AsSpan().IndexOfAny(".eE") < 0));

    /// <summary><c>len(value)</c>.</summary>
    private static long PyLen(JsonNode? node) => node switch
    {
        JsonArray a => a.Count,
        JsonObject o => o.Count,
        JsonValue v when v.TryGetValue<string>(out var s) => PythonText.Length(s),
        _ => throw new PythonTypeErrorException($"object of type '{PythonText.TypeName(node)}' has no len()"),
    };

    /// <summary><c>for item in value</c>: the characters of a string, the entries of a list, the keys of a dictionary.</summary>
    private static List<JsonNode?> Iterate(JsonNode? node)
    {
        switch (node)
        {
            case JsonArray a:
                return [.. a];
            case JsonObject o:
                return [.. o.Select(kv => (JsonNode?)JsonValue.Create(kv.Key))];
            case JsonValue v when v.TryGetValue<string>(out var s):
                return [.. PythonText.Characters(s).Select(c => (JsonNode?)JsonValue.Create(c))];
            default:
                throw new PythonTypeErrorException($"'{PythonText.TypeName(node)}' object is not iterable");
        }
    }

    /// <summary><c>separator.join(value)</c>.</summary>
    private static string PyJoin(string separator, JsonNode? node)
    {
        if (node is not (JsonArray or JsonObject) && !IsString(node, out _))
            throw new PythonTypeErrorException("can only join an iterable");
        var items = Iterate(node);
        var texts = new List<string>(items.Count);
        for (int i = 0; i < items.Count; i++)
        {
            if (!IsString(items[i], out var s))
                throw new PythonTypeErrorException($"sequence item {i}: expected str instance, {PythonText.TypeName(items[i])} found");
            texts.Add(s);
        }

        return string.Join(separator, texts);
    }

    /// <summary><c>needle in value</c> for a string needle.</summary>
    private static bool PyContains(string needle, JsonNode? node)
    {
        switch (node)
        {
            case JsonArray a:
                return a.Any(x => IsString(x, out var s) && s == needle);
            case JsonObject o:
                return o.ContainsKey(needle);
            case JsonValue v when v.TryGetValue<string>(out var text):
                return text.Contains(needle, StringComparison.Ordinal);
            default:
                throw new PythonTypeErrorException($"argument of type '{PythonText.TypeName(node)}' is not iterable");
        }
    }

    private static string RequireString(JsonNode? node, string method)
        => IsString(node, out var s) ? s : throw new PythonAttributeErrorException($"'{PythonText.TypeName(node)}' object has no attribute '{method}'");

    private static string LStrip(string text)
    {
        int i = 0;
        while (i < text.Length && PythonText.IsSpace(text[i]))
            i++;
        return text[i..];
    }

    private static bool IsPyDigits(string text)
    {
        if (text.Length == 0)
            return false;
        int i = 0;
        while (i < text.Length)
        {
            if (CharUnicodeInfo.GetDigitValue(text, i) < 0)
                return false;
            i += char.IsSurrogatePair(text, i) ? 2 : 1;
        }

        return true;
    }

    /// <summary>Code point index of the last occurrence of <paramref name="c"/> in the first <paramref name="count"/> code points, or -1 (<c>text[:count].rfind(c)</c>).</summary>
    private static int RFindCodePoint(string text, int count, char c)
    {
        string head = PythonText.Truncate(text, count);
        int u = head.LastIndexOf(c);
        return u < 0 ? -1 : PythonText.Length(head[..u]);
    }

    // ------------------------------------------------------------------ record helpers ----

    private static bool TryAnnotation(SeqRecord record, string key, out JsonNode? node) => record.Annotations.TryGetPropertyValue(key, out node);

    /// <summary><c>_get_annotation_str</c>: <c>str(value)</c>, the (only) entry of a list; the default for a missing key.</summary>
    private static string? AnnotationString(SeqRecord record, string key, string? defaultValue, bool justFirst = false)
    {
        if (!TryAnnotation(record, key, out var answer))
            return defaultValue;
        if (answer is JsonArray list)
        {
            if (!justFirst && list.Count != 1)
                throw new PythonAssertionErrorException("");
            if (list.Count == 0)
                throw new PythonIndexErrorException("list index out of range");
            return PythonText.Str(list[0]);
        }

        return PythonText.Str(answer);
    }

    private static string Clean(string text) => text.Replace("\n", " ", StringComparison.Ordinal).Replace("\r", " ", StringComparison.Ordinal);

    private static bool AllowedTableChars(string text)
    {
        foreach (char c in text)
        {
            if (!(c is (>= 'a' and <= 'z') or (>= 'A' and <= 'Z') or (>= '0' and <= '9') or '_' or '-' or '\'' or '*'))
                return false;
        }

        return true;
    }

    // ------------------------------------------------------------------ lines ----

    /// <summary><c>_split_multi_line(text, max_len)</c>.</summary>
    private static List<string> SplitMultiLine(string text, int maxLength)
    {
        text = PythonText.Strip(text);
        if (PythonText.Length(text) <= maxLength)
            return [text];
        var words = new Queue<string>(PythonText.Split(text));
        text = "";
        while (words.Count > 0 && PythonText.Length(text) + 1 + PythonText.Length(words.Peek()) <= maxLength)
        {
            text = PythonText.Strip(text + " " + words.Dequeue());
        }

        var answer = new List<string> { text };
        while (words.Count > 0)
        {
            text = words.Dequeue();
            while (words.Count > 0 && PythonText.Length(text) + 1 + PythonText.Length(words.Peek()) <= maxLength)
            {
                text = PythonText.Strip(text + " " + words.Dequeue());
            }

            answer.Add(text);
        }

        return answer;
    }

    /// <summary>GenBank <c>_write_single_line(tag, text)</c> for a text of any Python type.</summary>
    private void GenBankSingleLine(string tag, JsonNode? text)
    {
        long length = PyLen(text);
        if (length > MaxWidth - HeaderWidth)
            Warn(tag.Length > 0 ? $"Annotation {AnnotationRepr(text)} too long for {PythonText.ReprString(tag)} line" : $"Annotation {AnnotationRepr(text)} too long");
        string s = RequireString(text, "replace");
        _handle.Append(PythonText.PadRight(tag, HeaderWidth)).Append(s.Replace("\n", " ", StringComparison.Ordinal)).Append('\n');
    }

    private void GenBankSingleLine(string tag, string text)
    {
        if (PythonText.Length(text) > MaxWidth - HeaderWidth)
            Warn(tag.Length > 0 ? $"Annotation {PythonText.ReprString(text)} too long for {PythonText.ReprString(tag)} line" : $"Annotation {PythonText.ReprString(text)} too long");
        _handle.Append(PythonText.PadRight(tag, HeaderWidth)).Append(text.Replace("\n", " ", StringComparison.Ordinal)).Append('\n');
    }

    /// <summary>EMBL <c>_write_single_line(tag, text)</c>.</summary>
    private void EmblSingleLine(string tag, JsonNode? text)
    {
        if (!IsString(text, out var s))
            throw new PythonTypeErrorException($"can only concatenate str (not \"{PythonText.TypeName(text)}\") to str");
        EmblSingleLine(tag, s);
    }

    private void EmblSingleLine(string tag, string text)
    {
        string line = tag + "   " + text;
        if (PythonText.Length(text) > MaxWidth)
            Warn($"Line {PythonText.ReprString(line)} too long");
        _handle.Append(line).Append('\n');
    }

    /// <summary><c>_write_multi_line(tag, text)</c> (GenBank: the first line carries the tag, the others do not; EMBL: every line carries it).</summary>
    private void MultiLine(string tag, JsonNode? text)
    {
        string s = RequireString(text, "strip");
        var lines = SplitMultiLine(s, MaxWidth - HeaderWidth);
        if (_genBank)
        {
            GenBankSingleLine(tag, lines[0]);
            foreach (string line in lines.Skip(1))
                GenBankSingleLine("", line);
        }
        else
        {
            foreach (string line in lines)
                EmblSingleLine(tag, line);
        }
    }

    private void MultiLine(string tag, string text) => MultiLine(tag, JsonValue.Create(text));

    // ------------------------------------------------------------------ locations ----

    /// <summary><c>_insdc_feature_position_string(pos, offset)</c>.</summary>
    private static string PositionString(Position pos, BigInteger offset) => pos.Kind switch
    {
        PositionKind.Exact or PositionKind.Uncertain => PythonInt.Str(pos.Value + offset),
        PositionKind.Within => $"({PythonInt.Str(pos.Left + offset)}.{PythonInt.Str(pos.Right + offset)})",
        PositionKind.Between => $"({PythonInt.Str(pos.Left + offset)}^{PythonInt.Str(pos.Right + offset)})",
        PositionKind.Before => "<" + PythonInt.Str(pos.Value + offset),
        PositionKind.After => ">" + PythonInt.Str(pos.Value + offset),
        PositionKind.OneOf => "one-of(" + string.Join(",", pos.Choices.Select(p => PositionString(p, offset))) + ")",
        _ => throw new PythonNotImplementedErrorException("Please report this as a bug in Biopython."),
    };

    private static bool IsExact(Position p) => p.Kind is PositionKind.Exact or PositionKind.Uncertain;

    /// <summary><c>"%i" % position</c>: the integer value; an unknown position has none.</summary>
    private static string PercentI(Position p) => p.Kind == PositionKind.Unknown
        ? throw new PythonTypeErrorException("%i format: a real number is required, not UnknownPosition")
        : PythonInt.Str(p.Value);

    /// <summary><c>_insdc_location_string_ignoring_strand_and_subfeatures(location, rec_length)</c>.</summary>
    private static string LocationStringIgnoringStrand(ISeqLocation? location, long recLength)
    {
        if (location is null)
            throw new PythonAttributeErrorException("'NoneType' object has no attribute 'ref'");
        string reference = string.IsNullOrEmpty(location.Ref) ? "" : location.Ref + ":";
        if (!string.IsNullOrEmpty(location.RefDb))
            throw new PythonAssertionErrorException("");
        var start = location.Start;
        var end = location.End;
        if (IsExact(start) && IsExact(end) && start.Value == end.Value)
        {
            // a zero length slice: the point between two letters (at the end of a circular record N^1)
            if (end.Value == recLength)
                return $"{reference}{PythonInt.Str(recLength)}^1";
            return $"{reference}{PythonInt.Str(end.Value)}^{PythonInt.Str(end.Value + 1)}";
        }

        if (IsExact(start) && IsExact(end) && start.Value + 1 == end.Value)
            return $"{reference}{PythonInt.Str(end.Value)}";
        if (start.Kind == PositionKind.Unknown || end.Kind == PositionKind.Unknown)
        {
            if (start.Kind == PositionKind.Unknown && end.Kind == PositionKind.Unknown)
                throw new PythonValueErrorException("Feature with unknown location");
            if (start.Kind == PositionKind.Unknown)
                return $"{reference}<{PercentI(end)}..{PositionString(end, 0)}";
            return $"{reference}{PositionString(start, 1)}..>{PythonInt.Str(start.Value + 1)}";
        }

        return reference + PositionString(start, 1) + ".." + PositionString(end, 0);
    }

    /// <summary><c>_insdc_location_string(location, rec_length)</c>.</summary>
    private static string LocationString(ISeqLocation? location, long recLength)
    {
        if (location is CompoundLocation compound)
        {
            if (compound.Strand == -1)
                return $"complement({compound.Operator}({string.Join(",", compound.Parts.Reverse().Select(p => LocationStringIgnoringStrand(p, recLength)))}))";
            return $"{compound.Operator}({string.Join(",", compound.Parts.Select(p => LocationString(p, recLength)))})";
        }

        string loc = LocationStringIgnoringStrand(location, recLength);
        return location!.Strand == -1 ? $"complement({loc})" : loc;
    }

    /// <summary><c>_wrap_location(location)</c>: break at commas so that every line fits the 80 columns.</summary>
    private string WrapLocation(string location)
    {
        int length = MaxWidth - _qualifierIndent;
        if (PythonText.Length(location) <= length)
            return location;
        int index = RFindCodePoint(location, length, ',');
        if (index == -1)
        {
            Warn($"Couldn't split location:\n{location}");
            return location;
        }

        return PythonText.Slice(location, 0, index + 1) + "\n" + _qualifierIndentStr + WrapLocation(PythonText.Slice(location, index + 1, long.MaxValue));
    }

    // ------------------------------------------------------------------ features ----

    private void WriteFeatureQualifier(string key, JsonNode? value)
    {
        if (!AllowedTableChars(key))
            Warn($"Feature qualifier key '{key}' contains characters not allowed by standard.");
        if (PythonText.Length(key) > 20)
            Warn($"Feature qualifier key '{key}' is longer than maximum length specified by standard (20 characters).");
        if (value is null)
        {
            _handle.Append(_qualifierIndentStr).Append('/').Append(key).Append('\n');
            return;
        }

        string text;
        if (IsString(value, out var s))
            text = s.Replace("\"", "\"\"", StringComparison.Ordinal);
        else if (value is JsonValue v && IsInteger(value) && !v.TryGetValue<bool>(out _))
            text = PythonInt.Str(BigInteger.Parse(value.ToJsonString(), CultureInfo.InvariantCulture));
        else
            text = PythonText.Str(value);
        bool quote = !(IsInteger(value) || NoQuote.Contains(key));
        string line = quote ? $"{_qualifierIndentStr}/{key}=\"{text}\"" : $"{_qualifierIndentStr}/{key}={text}";
        if (PythonText.Length(line) <= MaxWidth)
        {
            _handle.Append(line).Append('\n');
            return;
        }

        while (LStrip(line).Length > 0)
        {
            var cps = PythonText.Characters(line).ToArray();
            if (cps.Length <= MaxWidth)
            {
                _handle.Append(line).Append('\n');
                return;
            }

            // insert a line break at the last space before column 80 (never before the indent)
            int index = -1;
            for (int i = Math.Min(cps.Length - 1, MaxWidth); i > _qualifierIndent + 1; i--)
            {
                if (cps[i] == " ")
                {
                    index = i;
                    break;
                }
            }

            if (index < 0)
                index = MaxWidth;
            _handle.Append(string.Concat(cps.Take(index))).Append('\n');
            line = _qualifierIndentStr + LStrip(string.Concat(cps.Skip(index)));
        }
    }

    private void WriteFeature(SeqFeature feature, long recordLength)
    {
        if (feature.Type.Length == 0)
            throw new PythonAssertionErrorException(feature.ToString());
        string featureType = feature.Type.Replace(" ", "_", StringComparison.Ordinal);
        if (!AllowedTableChars(featureType))
            Warn($"Feature key '{featureType}' contains characters not allowed by standard.");
        if (PythonText.Length(featureType) > 15)
            Warn($"Feature key '{featureType}' is longer than maximum length specified by standard (15 characters).");
        string location = LocationString(feature.Location, recordLength);
        string head = PythonText.Truncate(string.Format(CultureInfo.InvariantCulture, _qualifierIndentTemplate, featureType), _qualifierIndent);
        _handle.Append(head).Append(WrapLocation(location)).Append('\n');
        foreach (var kv in feature.Qualifiers)
        {
            if (kv.Value is JsonArray values)
            {
                foreach (var value in values)
                    WriteFeatureQualifier(kv.Key, value);
            }
            else
            {
                WriteFeatureQualifier(kv.Key, kv.Value);
            }
        }
    }

    // ------------------------------------------------------------------ the sequence, CONTIG ----

    /// <summary><c>_split_contig(record, max_len)</c>.</summary>
    private static List<string> SplitContig(SeqRecord record, int maxLength)
    {
        string contig;
        if (!TryAnnotation(record, "contig", out var node))
        {
            contig = "";
        }
        else if (node is JsonArray list)
        {
            contig = PyJoin("", list);
            contig = Clean(contig);
        }
        else
        {
            contig = Clean(RequireString(node, "replace"));
        }

        var answer = new List<string>();
        while (contig.Length > 0)
        {
            string text;
            if (PythonText.Length(contig) > maxLength)
            {
                int pos = RFindCodePoint(contig, maxLength - 1, ',');
                if (pos == -1)
                    throw new PythonValueErrorException("Could not break up CONTIG");
                text = PythonText.Slice(contig, 0, pos + 1);
                contig = PythonText.Slice(contig, pos + 1, long.MaxValue);
            }
            else
            {
                text = contig;
                contig = "";
            }

            answer.Add(text);
        }

        return answer;
    }

    private void WriteGenBankSequence(SeqRecord record)
    {
        if (record.UndefinedLength is not null)
        {
            if (record.Annotations.ContainsKey("contig"))
            {
                var lines = SplitContig(record, MaxWidth - HeaderWidth);
                if (lines.Count == 0)
                    throw new PythonIndexErrorException("list index out of range");
                GenBankSingleLine("CONTIG", lines[0]);
                foreach (string text in lines.Skip(1))
                    GenBankSingleLine("", text);
            }
            else
            {
                _handle.Append("ORIGIN\n");
            }

            return;
        }

        var data = PythonText.Characters(PythonText.Lower(record.Seq)).ToArray();
        _handle.Append("ORIGIN\n");
        for (int lineNumber = 0; lineNumber < data.Length; lineNumber += 60)
        {
            _handle.Append(PythonText.PadLeft((lineNumber + 1).ToString(CultureInfo.InvariantCulture), 9));
            for (int words = lineNumber; words < Math.Min(lineNumber + 60, data.Length); words += 10)
                _handle.Append(' ').Append(string.Concat(data.Skip(words).Take(10)));
            _handle.Append('\n');
        }
    }

    private void WriteEmblSequence(SeqRecord record)
    {
        if (record.UndefinedLength is not null)
        {
            if (record.Annotations.ContainsKey("contig"))
            {
                foreach (string text in SplitContig(record, MaxWidth - HeaderWidth))
                    EmblSingleLine("CO", text);
            }
            else
            {
                _handle.Append("SQ   \n");
            }

            return;
        }

        var data = PythonText.Characters(PythonText.Lower(record.Seq)).ToArray();
        int seqLength = data.Length;
        TryAnnotation(record, "molecule_type", out var moleculeType);
        if (moleculeType is not null && PyContains("DNA", moleculeType))
        {
            int a = data.Count(c => c is "A" or "a");
            int c1 = data.Count(c => c is "C" or "c");
            int g = data.Count(c => c is "G" or "g");
            int t = data.Count(c => c is "T" or "t");
            int other = seqLength - (a + c1 + g + t);
            _handle.Append($"SQ   Sequence {seqLength} BP; {a} A; {c1} C; {g} G; {t} T; {other} other;\n");
        }
        else
        {
            _handle.Append("SQ   \n");
        }

        const int perLine = 60;
        const int perBlock = 10;
        for (int lineNumber = 0; lineNumber < seqLength / perLine; lineNumber++)
        {
            _handle.Append("    ");
            for (int block = 0; block < 6; block++)
            {
                int index = (perLine * lineNumber) + (perBlock * block);
                _handle.Append(' ').Append(string.Concat(data.Skip(index).Take(perBlock)));
            }

            _handle.Append(PythonText.PadLeft(((lineNumber + 1) * perLine).ToString(CultureInfo.InvariantCulture), 10)).Append('\n');
        }

        if (seqLength % perLine != 0)
        {
            int lineNumber = seqLength / perLine;
            _handle.Append("    ");
            for (int block = 0; block < 6; block++)
            {
                int index = (perLine * lineNumber) + (perBlock * block);
                _handle.Append(PythonText.PadRight(" " + string.Concat(data.Skip(index).Take(perBlock)), 11));
            }

            _handle.Append(PythonText.PadLeft(seqLength.ToString(CultureInfo.InvariantCulture), 10)).Append('\n');
        }
    }

    // ------------------------------------------------------------------ GenBank ----

    private static readonly Dictionary<string, string> EmblToGenBank = new(StringComparer.Ordinal) { ["FUN"] = "PLN", ["HUM"] = "PRI", ["MUS"] = "ROD", ["PRO"] = "BCT", ["UNC"] = "UNK", ["XXX"] = "UNK" };
    private static readonly Dictionary<string, string> GenBankToEmbl = new(StringComparer.Ordinal) { ["BCT"] = "PRO", ["UNK"] = "UNC" };

    private string DataDivision(SeqRecord record)
    {
        string fallback = _genBank ? "UNK" : "UNC";
        if (!TryAnnotation(record, "data_file_division", out var node))
            return fallback;
        if (IsString(node, out var division))
        {
            if (Array.IndexOf(_genBank ? GenBankDivisions : EmblDivisions, division) >= 0)
                return division;
            var map = _genBank ? EmblToGenBank : GenBankToEmbl;
            return map.TryGetValue(division, out var mapped) ? mapped : fallback;
        }

        // a value that is not a string is never in the list; the dictionary lookup needs a hashable key
        if (node is JsonArray or JsonObject)
            throw new PythonTypeErrorException($"unhashable type: '{PythonText.TypeName(node)}'");
        return fallback;
    }

    /// <summary><c>_get_date(record)</c>.</summary>
    private string GetDate(SeqRecord record)
    {
        const string defaultDate = "01-JAN-1980";
        if (!TryAnnotation(record, "date", out var original))
            return defaultDate;
        var date = original;
        if (date is JsonArray list && list.Count == 1)
            date = list[0];
        string? text = null;
        if (IsTagged(date, "date") || IsTagged(date, "datetime"))
        {
            var parts = ((JsonObject)date!)["value"]!.GetValue<string>().Split('-', 'T', ':').Select(p => int.Parse(p, CultureInfo.InvariantCulture)).ToList();
            text = $"{parts[2].ToString("00", CultureInfo.InvariantCulture)}-{Months[parts[1] - 1]}-{parts[0].ToString(CultureInfo.InvariantCulture)}";
        }
        else if (IsString(date, out var s))
        {
            text = s;
        }

        if (text is null || PythonText.Length(text) != 11)
        {
            Warn($"Invalid date format provided {AnnotationRepr(original)}, using default {PythonText.ReprString(defaultDate)}");
            return defaultDate;
        }

        if (!ValidDate(text))
        {
            Warn($"Invalid date provided {AnnotationRepr(original)}, using default {PythonText.ReprString(defaultDate)}");
            return defaultDate;
        }

        return text;
    }

    /// <summary><c>datetime(int(date[-4:]), months.index(date[3:6]) + 1, int(date[0:2]))</c> succeeds.</summary>
    private static bool ValidDate(string date)
    {
        if (!PythonText.TryParseInt(PythonText.Slice(date, 7, 11), out var year))
            return false;
        int month = Array.IndexOf(Months, PythonText.Slice(date, 3, 6)) + 1;
        if (month == 0)
            return false;
        if (!PythonText.TryParseInt(PythonText.Slice(date, 0, 2), out var day))
            return false;
        if (year < 1 || year > 9999 || day < 1)
            return false;
        return day <= DateTime.DaysInMonth((int)year, month);
    }

    private static string GetTopology(SeqRecord record)
    {
        string topology = AnnotationString(record, "topology", "")!;
        if (topology.Length > 0 && PythonText.Length(topology) <= 8)
            return PythonText.PadRight(topology, 8);
        return new string(' ', 8);
    }

    private void WriteGenBankFirstLine(SeqRecord record)
    {
        string locus = record.Name;
        if (locus.Length == 0 || locus == SeqRecord.UnknownName)
            locus = record.Id;
        if (locus.Length == 0 || locus == SeqRecord.UnknownId)
            locus = AnnotationString(record, "accession", ".", justFirst: true)!;
        long recordLength = record.LongLength;
        string lengthText = PythonInt.Str(recordLength);
        int locusLength = PythonText.Length(locus);
        if (locusLength > 16 && locusLength + 1 + lengthText.Length > 28)
            Warn("Increasing length of locus line to allow long name. This will result in fields that are not in usual positions.");
        if (PythonText.Split(locus).Count > 1)
            throw new PythonValueErrorException($"Invalid whitespace in {PythonText.ReprString(locus)} for LOCUS line");
        if (recordLength > 99999999999)
            Warn("The sequence length is very long. The LOCUS line will be increased in length to compensate. This may cause unexpected behavior.");

        string? molType = AnnotationString(record, "molecule_type", null);
        if (molType is null)
            throw new PythonValueErrorException("missing molecule_type in annotations");
        if (molType.Length > 0 && PythonText.Length(molType) > 7)
        {
            molType = molType.Replace("unassigned ", "", StringComparison.Ordinal).Replace("genomic ", "", StringComparison.Ordinal);
            if (PythonText.Length(molType) > 7)
            {
                Warn($"Molecule type {PythonText.ReprString(molType)} too long");
                molType = "DNA";
            }
        }

        if (molType is "protein" or "PROTEIN")
            molType = "";
        string units = molType.Length == 0 ? "aa" : "bp";
        string topology = GetTopology(record);
        string division = DataDivision(record);

        string nameLength;
        if (locusLength > 16 && lengthText.Length > 11 - (locusLength - 16))
        {
            nameLength = locus + " " + lengthText;
        }
        else
        {
            string padded = PythonText.PadLeft(lengthText, 28);
            nameLength = locus + PythonText.Slice(padded, locusLength, long.MaxValue);
            if (PythonText.Length(nameLength) != 28)
                throw new PythonAssertionErrorException(nameLength);
            if (!nameLength.Contains(' ', StringComparison.Ordinal))
                throw new PythonAssertionErrorException(nameLength);
        }

        string line = $"LOCUS       {nameLength} {units}    {PythonText.PadRight(molType, 7)} {topology} {division} {GetDate(record)}\n";
        if (PythonText.Length(line) > 80)
        {
            var split = PythonText.Split(line);
            string At(int i) => i < split.Count ? split[i] : throw new PythonIndexErrorException("list index out of range");
            if (At(3) is not ("bp" or "aa"))
                throw new PythonValueErrorException("LOCUS line does not contain size units at expected position:\n" + line);
            if (!(PythonText.Strip(At(3)) == "aa" || PythonText.Upper(PythonText.Strip(At(4))).Contains("DNA", StringComparison.Ordinal) || PythonText.Upper(PythonText.Strip(At(4))).Contains("RNA", StringComparison.Ordinal)))
                throw new PythonValueErrorException("LOCUS line does not contain valid sequence type (DNA, RNA, ...):\n" + line);
            _handle.Append(line);
            return;
        }

        if (PythonText.Length(line) != 80)
            throw new PythonAssertionErrorException(PythonText.ReprString(line));
        var fields = PythonText.Split(PythonText.Slice(line, 12, 40));
        if (fields.Count != 2 || fields[0] != locus || fields[1] != lengthText)
            throw new PythonAssertionErrorException(line);
        string S(int a, int b) => PythonText.Slice(line, a, b);
        if (S(40, 44) is not (" bp " or " aa "))
            throw new PythonValueErrorException("LOCUS line does not contain size units at expected position:\n" + line);
        if (S(44, 47) is not ("   " or "ss-" or "ds-" or "ms-"))
            throw new PythonValueErrorException("LOCUS line does not have valid strand type (Single stranded, ...):\n" + line);
        string type = PythonText.Strip(S(47, 54));
        if (!(type.Length == 0 || PythonText.Upper(type).Contains("DNA", StringComparison.Ordinal) || PythonText.Upper(type).Contains("RNA", StringComparison.Ordinal)))
            throw new PythonValueErrorException("LOCUS line does not contain valid sequence type (DNA, RNA, ...):\n" + line);
        if (S(54, 55) != " ")
            throw new PythonValueErrorException("LOCUS line does not contain space at position 55:\n" + line);
        if (PythonText.Strip(S(55, 63)) is not ("" or "linear" or "circular"))
            throw new PythonValueErrorException("LOCUS line does not contain valid entry (linear, circular, ...):\n" + line);
        if (S(63, 64) != " ")
            throw new PythonValueErrorException("LOCUS line does not contain space at position 64:\n" + line);
        if (S(67, 68) != " ")
            throw new PythonValueErrorException("LOCUS line does not contain space at position 68:\n" + line);
        if (S(70, 71) != "-")
            throw new PythonValueErrorException("LOCUS line does not contain - at position 71 in date:\n" + line);
        if (S(74, 75) != "-")
            throw new PythonValueErrorException("LOCUS line does not contain - at position 75 in date:\n" + line);
        _handle.Append(line);
    }

    private static bool IsReference(JsonNode? node, out JsonObject reference)
    {
        reference = node as JsonObject ?? [];
        return IsTagged(node, "Reference");
    }

    private static JsonNode? RefField(JsonObject reference, string name) => reference.TryGetPropertyValue(name, out var v) ? v : JsonValue.Create("");

    private static string RepeatedNote(string units, ISeqLocation location)
    {
        string start = PercentI(location.Start.Add(1));
        string end = PercentI(location.End);
        return $"  ({units} {start} to {end})";
    }

    private void WriteGenBankReferences(SeqRecord record)
    {
        int number = 0;
        foreach (var node in Iterate(record.Annotations["references"]))
        {
            if (!IsReference(node, out var reference))
                continue;
            number++;
            string data = number.ToString(CultureInfo.InvariantCulture);
            if (RefField(reference, "location") is JsonArray { Count: 1 } locations)
            {
                TryAnnotation(record, "molecule_type", out var moleculeType);
                string units = SeqIoQualityWriters.IsTruthy(moleculeType) && PyContains("protein", moleculeType) ? "residues" : "bases";
                data += RepeatedNote(units, SeqFeatureJson.LocationFromJson(locations[0]));
            }

            GenBankSingleLine("REFERENCE", data);
            foreach (var (field, tag) in new[] { ("authors", "  AUTHORS"), ("consrtm", "  CONSRTM"), ("title", "  TITLE"), ("journal", "  JOURNAL"), ("medline_id", "  MEDLINE"), ("pubmed_id", "   PUBMED"), ("comment", "  REMARK") })
            {
                var value = RefField(reference, field);
                if (SeqIoQualityWriters.IsTruthy(value))
                    MultiLine(tag, value);
            }
        }
    }

    private void WriteGenBankComment(SeqRecord record)
    {
        var lines = new List<JsonNode?>();
        if (TryAnnotation(record, "structured_comment", out var structured))
        {
            var sections = ItemsOf(structured);
            int padding = 0;
            foreach (var (_, data) in sections)
            {
                foreach (var (subKey, _) in ItemsOf(data))
                    padding = Math.Max(padding, PythonText.Length(subKey));
            }

            foreach (var (key, data) in sections)
            {
                lines.Add($"##{key}-START##");
                foreach (var (subKey, subData) in ItemsOf(data))
                    lines.Add($"{subKey}{new string(' ', padding - PythonText.Length(subKey))} :: {PythonText.Str(subData)}");
                lines.Add($"##{key}-END##");
            }
        }

        if (TryAnnotation(record, "comment", out var comment))
        {
            if (IsString(comment, out var text))
                lines.AddRange(text.Split('\n').Select(l => (JsonNode?)JsonValue.Create(l)));
            else if (comment is JsonArray list)
                lines.AddRange(list);
            else
                throw new PythonValueErrorException("Could not understand comment annotation");
        }

        if (lines.Count == 0)
            throw new PythonIndexErrorException("list index out of range");
        MultiLine("COMMENT", lines[0]);
        foreach (var line in lines.Skip(1))
            MultiLine("", line);
    }

    /// <summary><c>value.items()</c> of a dictionary.</summary>
    private static List<(string Key, JsonNode? Value)> ItemsOf(JsonNode? node)
        => node is JsonObject o ? [.. o.Select(kv => (kv.Key, kv.Value))] : throw new PythonAttributeErrorException($"'{PythonText.TypeName(node)}' object has no attribute 'items'");

    private void WriteGenBankRecord(SeqRecord record)
    {
        WriteGenBankFirstLine(record);

        string id = record.Id;
        string defaultAccession = id;
        int firstDot = id.IndexOf('.', StringComparison.Ordinal);
        if (firstDot >= 0 && id.IndexOf('.', firstDot + 1) < 0 && IsPyDigits(id[(firstDot + 1)..]))
            defaultAccession = id[..firstDot];
        string accession = AnnotationString(record, "accession", defaultAccession, justFirst: true)!;
        string withVersion = accession;
        if (id.StartsWith(accession + ".", StringComparison.Ordinal) && PythonText.TryParseInt(id[(id.IndexOf('.', StringComparison.Ordinal) + 1)..], out var version))
            withVersion = $"{accession}.{PythonInt.Str(version)}";

        string gi = AnnotationString(record, "gi", ".", justFirst: true)!;
        string description = record.Description == SeqRecord.UnknownDescription ? "" : record.Description;
        description += ".";
        MultiLine("DEFINITION", description);
        GenBankSingleLine("ACCESSION", accession);
        GenBankSingleLine("VERSION", gi != "." ? $"{withVersion}  GI:{gi}" : withVersion);

        bool first = true;
        foreach (string x in record.DbXrefs.Select(x => x.Contains(": ", StringComparison.Ordinal) ? x : x.Replace(":", ": ", StringComparison.Ordinal)))
        {
            GenBankSingleLine(first ? "DBLINK" : "", x);
            first = false;
        }

        string keywords;
        if (TryAnnotation(record, "keywords", out var keywordNode))
        {
            keywords = PyJoin("; ", keywordNode);
            if (!keywords.EndsWith('.'))
                keywords += ".";
        }
        else
        {
            keywords = ".";
        }

        MultiLine("KEYWORDS", keywords);

        if (TryAnnotation(record, "segment", out var segment))
        {
            if (segment is JsonArray segments)
            {
                if (segments.Count != 1)
                    throw new PythonAssertionErrorException(PythonText.Repr(segment));
                segment = segments[0];
            }

            GenBankSingleLine("SEGMENT", segment);
        }

        MultiLine("SOURCE", AnnotationString(record, "source", ".")!);
        string organism = AnnotationString(record, "organism", ".")!;
        if (PythonText.Length(organism) > MaxWidth - HeaderWidth)
            organism = PythonText.Slice(organism, 0, MaxWidth - HeaderWidth - 4) + "...";
        GenBankSingleLine("  ORGANISM", organism);
        string taxonomy;
        if (TryAnnotation(record, "taxonomy", out var taxonomyNode))
        {
            taxonomy = PyJoin("; ", taxonomyNode);
            if (!taxonomy.EndsWith('.'))
                taxonomy += ".";
        }
        else
        {
            taxonomy = ".";
        }

        MultiLine("", taxonomy);

        if (TryAnnotation(record, "db_source", out var dbSource))
        {
            if (dbSource is JsonArray dbSources)
                dbSource = dbSources.Count > 0 ? dbSources[0] : throw new PythonIndexErrorException("list index out of range");
            GenBankSingleLine("DBSOURCE", dbSource);
        }

        if (record.Annotations.ContainsKey("references"))
            WriteGenBankReferences(record);
        if (record.Annotations.ContainsKey("comment") || record.Annotations.ContainsKey("structured_comment"))
            WriteGenBankComment(record);

        _handle.Append(_featureHeader);
        long recordLength = record.LongLength;
        foreach (var feature in record.Features)
            WriteFeature(feature, recordLength);
        WriteGenBankSequence(record);
        _handle.Append("//\n");
    }

    // ------------------------------------------------------------------ EMBL / IMGT ----

    private void WriteEmblFirstLines(SeqRecord record)
    {
        string id = record.Id;
        string version;
        string accession;
        int lastDot = id.LastIndexOf('.');
        if (lastDot >= 0 && IsPyDigits(id[(lastDot + 1)..]))
        {
            version = "SV " + id[(lastDot + 1)..];
            accession = AnnotationString(record, "accession", id[..lastDot], justFirst: true)!;
        }
        else
        {
            version = "";
            accession = AnnotationString(record, "accession", id, justFirst: true)!;
        }

        if (accession.Contains(';', StringComparison.Ordinal))
            throw new PythonValueErrorException($"Cannot have semi-colon in EMBL accession, '{accession}'");
        if (accession.Contains(' ', StringComparison.Ordinal))
            throw new PythonValueErrorException($"Cannot have spaces in EMBL accession, '{accession}'");

        string topology = AnnotationString(record, "topology", "")!;
        TryAnnotation(record, "molecule_type", out var moleculeNode);
        if (moleculeNode is null)
            throw new PythonValueErrorException("missing molecule_type in annotations");
        bool known = IsString(moleculeNode, out var molType) && molType is "DNA" or "genomic DNA" or "unassigned DNA" or "mRNA" or "RNA" or "protein";
        if (!known)
            Warn($"Non-standard molecule type: {PythonText.Str(moleculeNode)}");
        molType = RequireString(moleculeNode, "upper");
        string upper = PythonText.Upper(molType);
        string units;
        if (upper.Contains("DNA", StringComparison.Ordinal))
        {
            units = "BP";
        }
        else if (upper.Contains("RNA", StringComparison.Ordinal))
        {
            units = "BP";
        }
        else if (upper.Contains("PROTEIN", StringComparison.Ordinal))
        {
            molType = "PROTEIN";
            units = "AA";
        }
        else
        {
            throw new PythonValueErrorException($"failed to understand molecule_type '{molType}'");
        }

        string division = DataDivision(record);
        EmblSingleLine("ID", $"{accession}; {version}; {topology}; {molType}; ; {division}; {PythonInt.Str(record.LongLength)} {units}.");
        _handle.Append("XX\n");
        EmblSingleLine("AC", accession + ";");
        _handle.Append("XX\n");
    }

    private void WriteEmblReferences(SeqRecord record)
    {
        int number = 0;
        foreach (var node in Iterate(record.Annotations["references"]))
        {
            if (!IsReference(node, out var reference))
                continue;
            number++;
            EmblSingleLine("RN", $"[{number}]");
            if (RefField(reference, "location") is JsonArray { Count: 1 } locations)
            {
                var location = SeqFeatureJson.LocationFromJson(locations[0]);
                EmblSingleLine("RP", $"{PercentI(location.Start.Add(1))}-{PercentI(location.End)}");
            }

            var pubmed = RefField(reference, "pubmed_id");
            if (SeqIoQualityWriters.IsTruthy(pubmed))
                EmblSingleLine("RX", $"PUBMED; {PythonText.Str(pubmed)}.");
            var consortium = RefField(reference, "consrtm");
            if (SeqIoQualityWriters.IsTruthy(consortium))
                EmblSingleLine("RG", PythonText.Str(consortium));
            var authors = RefField(reference, "authors");
            if (SeqIoQualityWriters.IsTruthy(authors))
                MultiLine("RA", AddSemicolon(authors));
            var title = RefField(reference, "title");
            if (SeqIoQualityWriters.IsTruthy(title))
                MultiLine("RT", $"\"{PythonText.Str(title)}\";");
            var journal = RefField(reference, "journal");
            if (SeqIoQualityWriters.IsTruthy(journal))
                MultiLine("RL", journal);
            _handle.Append("XX\n");
        }
    }

    /// <summary><c>value + ";"</c>.</summary>
    private static string AddSemicolon(JsonNode? value)
    {
        if (IsString(value, out var s))
            return s + ";";
        string type = PythonText.TypeName(value);
        throw new PythonTypeErrorException(value is JsonArray ? "can only concatenate list (not \"str\") to list" : $"unsupported operand type(s) for +: '{type}' and 'str'");
    }

    private void WriteEmblComment(SeqRecord record)
    {
        var comment = record.Annotations["comment"];
        List<JsonNode?> lines;
        if (IsString(comment, out var text))
            lines = [.. text.Split('\n').Select(l => (JsonNode?)JsonValue.Create(l))];
        else if (comment is JsonArray list)
            lines = [.. list];
        else
            throw new PythonValueErrorException("Could not understand comment annotation");
        if (lines.Count == 0)
            return;
        foreach (var line in lines)
            MultiLine("CC", line);
        _handle.Append("XX\n");
    }

    private void WriteEmblRecord(SeqRecord record)
    {
        WriteEmblFirstLines(record);

        // PR line: the (new) BioProject:... is sorted before the old Project:...
        foreach (string xref in record.DbXrefs.OrderBy(x => x, PythonText.CodePointComparer))
        {
            if (xref.StartsWith("BioProject:", StringComparison.Ordinal))
            {
                EmblSingleLine("PR", PythonText.Slice(xref, 3, long.MaxValue) + ";");
                _handle.Append("XX\n");
                break;
            }

            if (xref.StartsWith("Project:", StringComparison.Ordinal))
            {
                EmblSingleLine("PR", xref + ";");
                _handle.Append("XX\n");
                break;
            }
        }

        string description = record.Description == SeqRecord.UnknownDescription ? "." : record.Description;
        MultiLine("DE", description);
        _handle.Append("XX\n");

        if (TryAnnotation(record, "keywords", out var keywords))
        {
            foreach (var keyword in Iterate(keywords))
                EmblSingleLine("KW", keyword);
            _handle.Append("XX\n");
        }

        MultiLine("OS", AnnotationString(record, "organism", ".")!);
        string taxonomy = TryAnnotation(record, "taxonomy", out var taxonomyNode) ? PyJoin("; ", taxonomyNode) + "." : ".";
        MultiLine("OC", taxonomy);
        _handle.Append("XX\n");

        if (record.Annotations.ContainsKey("references"))
            WriteEmblReferences(record);
        if (record.Annotations.ContainsKey("comment"))
            WriteEmblComment(record);

        _handle.Append(_featureHeader);
        long recordLength = record.LongLength;
        foreach (var feature in record.Features)
            WriteFeature(feature, recordLength);
        _handle.Append("XX\n");
        WriteEmblSequence(record);
        _handle.Append("//\n");
    }
}
