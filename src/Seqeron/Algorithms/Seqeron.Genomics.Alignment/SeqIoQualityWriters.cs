using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>BiopythonWarning</c> as <see cref="AlignIoResult.Warnings"/> carry it: <c>"BiopythonWarning: message"</c>.</summary>
internal static class BiopythonWarnings
{
    internal static void Add(ICollection<string> warnings, string message) => warnings.Add("BiopythonWarning: " + message);
}

/// <summary>The kinds of entry of a quality letter annotation that the writers of <c>Bio.SeqIO.QualityIO</c> handle (<c>bool</c> is an <c>int</c> in Python).</summary>
internal enum ScoreKind
{
    None,
    Int,
    Float,
}

/// <summary>One quality value of a letter annotation: <c>None</c>, an <c>int</c> (any size) or a <c>float</c>.</summary>
internal readonly record struct Score(ScoreKind Kind, BigInteger Int, double Float)
{
    internal static Score None => new(ScoreKind.None, BigInteger.Zero, 0);

    internal static Score OfInt(BigInteger value) => new(ScoreKind.Int, value, 0);

    internal static Score OfFloat(double value) => new(ScoreKind.Float, BigInteger.Zero, value);

    /// <summary>The value of a JSON letter annotation entry (a number written with a point or an exponent is a float).</summary>
    internal static Score FromJson(JsonNode? node)
    {
        if (node is null)
            return None;
        if (node is JsonValue v)
        {
            if (v.TryGetValue<bool>(out var b))
                return OfInt(b ? 1 : 0);
            if (v.GetValueKind() == System.Text.Json.JsonValueKind.Number)
            {
                string raw = node.ToJsonString();
                if (raw.AsSpan().IndexOfAny(".eE") >= 0)
                    return OfFloat(double.Parse(raw, CultureInfo.InvariantCulture));
                return OfInt(BigInteger.Parse(raw, CultureInfo.InvariantCulture));
            }
        }

        throw new NotSupportedException("The quality writers model entries that are int, float, bool or None (Bio.SeqIO takes the other types through the generic Python protocols).");
    }

    /// <summary><c>repr(value)</c>.</summary>
    internal string Repr() => Kind switch
    {
        ScoreKind.None => "None",
        ScoreKind.Int => Int.ToString(CultureInfo.InvariantCulture),
        _ => AlignmentCoordinateFormats.PyFloat(Float),
    };

    /// <summary>The value as a float (<c>OverflowError</c> for an integer that is too large).</summary>
    internal double ToDouble()
    {
        if (Kind == ScoreKind.Float)
            return Float;
        // Python rounds an integer to the nearest float; the cast of BigInteger truncates
        double d = BigInteger.Abs(Int) <= (BigInteger.One << 53) ? (double)Int : double.Parse(Int.ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        if (double.IsInfinity(d))
            throw new PythonOverflowErrorException("int too large to convert to float");
        return d;
    }

    /// <summary><c>value &lt; threshold</c> / <c>value &gt;= threshold</c> against a number (exact for integers).</summary>
    internal bool Less(int threshold) => Kind == ScoreKind.Int ? Int < threshold : Float < threshold;

    /// <summary>The value is an integer (an <c>int</c>, or a <c>float</c> with an integral value: it equals and hashes like the integer, so a dictionary lookup finds it).</summary>
    internal bool IsIntegral(out BigInteger value)
    {
        if (Kind == ScoreKind.Int)
        {
            value = Int;
            return true;
        }

        if (Kind == ScoreKind.Float && double.IsFinite(Float) && Math.Floor(Float) == Float)
        {
            value = new BigInteger(Float);
            return true;
        }

        value = default;
        return false;
    }

    /// <summary><c>value &gt;= threshold</c> for a threshold with a fraction (62.5, 93.5).</summary>
    internal bool AtLeast(double threshold) => Kind == ScoreKind.Int ? Int >= new BigInteger(Math.Ceiling(threshold)) : Float >= threshold;

    /// <summary><c>int(round(value))</c> (half to even).</summary>
    internal BigInteger RoundToInt()
    {
        if (Kind == ScoreKind.Int)
            return Int;
        if (double.IsNaN(Float))
            throw new ArgumentException("cannot convert float NaN to integer");
        if (double.IsInfinity(Float))
            throw new PythonOverflowErrorException("cannot convert float infinity to integer");
        return new BigInteger(Math.Round(Float, MidpointRounding.ToEven));
    }
}

/// <summary>A quality letter annotation: a list of scores, or a string (its characters are the entries; they are not numbers).</summary>
internal sealed class ScoreList
{
    internal List<Score> Items { get; } = [];

    internal bool IsString { get; init; }

    internal int StringLength { get; init; }

    internal int Count => IsString ? StringLength : Items.Count;

    internal static ScoreList FromJson(JsonNode? node)
    {
        if (node is JsonArray array)
        {
            var list = new ScoreList();
            foreach (var item in array)
                list.Items.Add(Score.FromJson(item));
            return list;
        }

        if (node is JsonValue v && v.TryGetValue<string>(out var text))
            return new ScoreList { IsString = true, StringLength = PythonText.Length(text) };
        throw new NotSupportedException("A letter annotation is a string or an array.");
    }
}

/// <summary>
/// The FASTQ writers (<c>fastq</c> = <c>fastq-sanger</c>, <c>fastq-solexa</c>, <c>fastq-illumina</c>), the QUAL writer and the PHD writer of <c>Bio.SeqIO</c> (Biopython 1.88, <c>QualityIO.py</c> / <c>PhdIO.py</c>) as <c>AlignIO.write</c> reaches them
/// (B09 WP108, F403, R15-7a item 7): the quality strings (the pre-computed tables of integer scores and the slow path of floats, with the data-loss warnings and the truncation at 93 / 62), the conversions between PHRED and Solexa
/// scores (<c>10 * log(10 ** (q / 10.0) +- 1, 10)</c> with Python's <c>log(x, 10) = log(x) / log(10)</c>), <c>round()</c> half to even, the exception types and messages of the original (<c>ValueError</c> for a missing score annotation, <c>TypeError</c>
/// for a <c>None</c> score, <c>OverflowError</c> of <c>10 ** y</c>).
/// </summary>
internal static class SeqIoQualityWriters
{
    private const string NoneFound = "A quality value of None was found";
    private const string StringIn = "'in <string>' requires string as left operand, not NoneType";

    private static readonly string[] PhdKeywords =
    [
        "chromat_file", "abi_thumbprint", "phred_version", "call_method", "quality_levels", "time", "trace_array_min_index", "trace_array_max_index", "trim", "trace_peak_area_ratio", "chem", "dye",
    ];

    // ------------------------------------------------------------------ conversions ----

    private static double Log10Python(double x)
    {
        if (x <= 0)
            throw new PythonValueErrorException("math domain error");
        return Math.Log(x) / Math.Log(10.0);
    }

    private static double Pow10(double y)
    {
        double r = Math.Pow(10.0, y);
        if (double.IsInfinity(r))
            throw new PythonOverflowErrorException("(34, 'Numerical result out of range')");
        return r;
    }

    /// <summary><c>phred_quality_from_solexa(q)</c>: null for None.</summary>
    private static double? PhredFromSolexa(Score q, ICollection<string> warnings)
    {
        if (q.Kind == ScoreKind.None)
            return null;
        if (q.Less(-5))
            BiopythonWarnings.Add(warnings, $"Solexa quality less than -5 passed, {q.Repr()}");
        return 10 * Log10Python(Pow10(q.ToDouble() / 10.0) + 1);
    }

    /// <summary><c>solexa_quality_from_phred(q)</c>: null for None.</summary>
    private static double? SolexaFromPhred(Score q)
    {
        if (q.Kind == ScoreKind.None)
            return null;
        bool positive = q.Kind == ScoreKind.Int ? q.Int > 0 : q.Float > 0;
        if (positive)
            return Math.Max(-5.0, 10 * Log10Python(Pow10(q.ToDouble() / 10.0) - 1));
        bool zero = q.Kind == ScoreKind.Int ? q.Int.IsZero : q.Float == 0;
        if (zero)
            return -5.0;
        throw new PythonValueErrorException($"PHRED qualities must be positive (or zero), not {q.Repr()}");
    }

    private static BigInteger RoundHalfEven(double value) => Score.OfFloat(value).RoundToInt();

    private static char Chr(BigInteger code)
    {
        if (code.Sign < 0)
            throw new PythonValueErrorException("chr() arg not in range(0x110000)");
        return (char)(int)BigInteger.Min(code, 126);
    }

    private static BigInteger MinWith126(BigInteger value) => BigInteger.Min(126, value);

    // ------------------------------------------------------------------ quality strings ----

    private static ScoreList? Get(SeqRecord record, string key) => record.LetterAnnotations.TryGetPropertyValue(key, out var node) ? ScoreList.FromJson(node) : null;

    private static string NoScores(SeqRecord record) => $"No suitable quality scores found in letter_annotations of SeqRecord (id={record.Id}).";

    private static void CheckNoNone(ScoreList list)
    {
        if (list.IsString)
            throw new PythonTypeErrorException(StringIn);
        if (list.Items.Any(s => s.Kind == ScoreKind.None))
            throw new PythonTypeErrorException(NoneFound);
    }

    private static bool AnyAtLeast(ScoreList list, double threshold) => list.Items.Any(s => s.AtLeast(threshold));

    /// <summary>The fast path of a quality string: every entry is a key of the pre-computed table (an integer in the range, an integral float too).</summary>
    private static bool TryTable(ScoreList list, int low, int high, Func<int, char> table, out string text)
    {
        text = "";
        if (list.IsString)
            return list.StringLength == 0;
        var sb = new StringBuilder();
        foreach (var s in list.Items)
        {
            if (!s.IsIntegral(out var key) || key < low || key > high)
                return false;
            sb.Append(table((int)key));
        }

        text = sb.ToString();
        return true;
    }

    /// <summary><c>_get_phred_quality(record)</c>.</summary>
    private static ScoreList GetPhred(SeqRecord record, ICollection<string> warnings)
    {
        var phred = Get(record, "phred_quality");
        if (phred is not null)
            return phred;
        var solexa = Get(record, "solexa_quality") ?? throw new PythonValueErrorException(NoScores(record));
        var result = new ScoreList();
        if (solexa.IsString)
        {
            if (solexa.StringLength > 0)
                throw new PythonTypeErrorException("'<' not supported between instances of 'str' and 'int'");
            return result;
        }

        foreach (var q in solexa.Items)
        {
            double? p = PhredFromSolexa(q, warnings);
            result.Items.Add(p is { } d ? Score.OfFloat(d) : Score.None);
        }

        return result;
    }

    private static string SangerQualityString(SeqRecord record, ICollection<string> warnings)
    {
        var phred = Get(record, "phred_quality");
        if (phred is not null)
        {
            if (TryTable(phred, 0, 93, q => (char)(q + 33), out var fast))
                return fast;
            CheckNoNone(phred);
            if (AnyAtLeast(phred, 93.5))
                BiopythonWarnings.Add(warnings, "Data loss - max PHRED quality 93 in Sanger FASTQ");
            return string.Concat(phred.Items.Select(q => Chr(MinWith126(q.RoundToInt() + 33))));
        }

        var solexa = Get(record, "solexa_quality") ?? throw new PythonValueErrorException(NoScores(record));
        if (TryTable(solexa, -5, 93, q => Chr(MinWith126(RoundHalfEven(PhredFromSolexa(Score.OfInt(q), [])!.Value) + 33)), out var table))
            return table;
        CheckNoNone(solexa);
        if (AnyAtLeast(solexa, 93.5))
            BiopythonWarnings.Add(warnings, "Data loss - max PHRED quality 93 in Sanger FASTQ");
        var sb = new StringBuilder();
        foreach (var q in solexa.Items)
            sb.Append(Chr(MinWith126(RoundHalfEven(PhredFromSolexa(q, warnings)!.Value) + 33)));
        return sb.ToString();
    }

    private static string IlluminaQualityString(SeqRecord record, ICollection<string> warnings)
    {
        var phred = Get(record, "phred_quality");
        if (phred is not null)
        {
            if (TryTable(phred, 0, 62, q => (char)(q + 64), out var fast))
                return fast;
            CheckNoNone(phred);
            if (AnyAtLeast(phred, 62.5))
                BiopythonWarnings.Add(warnings, "Data loss - max PHRED quality 62 in Illumina FASTQ");
            return string.Concat(phred.Items.Select(q => Chr(MinWith126(q.RoundToInt() + 64))));
        }

        var solexa = Get(record, "solexa_quality") ?? throw new PythonValueErrorException(NoScores(record));
        if (TryTable(solexa, -5, 62, q => Chr(RoundHalfEven(PhredFromSolexa(Score.OfInt(q), [])!.Value) + 64), out var table))
            return table;
        CheckNoNone(solexa);
        if (AnyAtLeast(solexa, 62.5))
            BiopythonWarnings.Add(warnings, "Data loss - max PHRED quality 62 in Illumina FASTQ");
        var sb = new StringBuilder();
        foreach (var q in solexa.Items)
            sb.Append(Chr(MinWith126(RoundHalfEven(PhredFromSolexa(q, warnings)!.Value) + 64)));
        return sb.ToString();
    }

    private static string SolexaQualityString(SeqRecord record, ICollection<string> warnings)
    {
        var solexa = Get(record, "solexa_quality");
        if (solexa is not null)
        {
            if (TryTable(solexa, -5, 62, q => Chr(MinWith126(q + 64)), out var fast))
                return fast;
            CheckNoNone(solexa);
            if (AnyAtLeast(solexa, 62.5))
                BiopythonWarnings.Add(warnings, "Data loss - max Solexa quality 62 in Solexa FASTQ");
            return string.Concat(solexa.Items.Select(q => Chr(MinWith126(q.RoundToInt() + 64))));
        }

        var phred = Get(record, "phred_quality") ?? throw new PythonValueErrorException(NoScores(record));
        if (TryTable(phred, 0, 62, q => Chr(MinWith126(RoundHalfEven(SolexaFromPhred(Score.OfInt(q))!.Value) + 64)), out var table))
            return table;
        CheckNoNone(phred);
        if (AnyAtLeast(phred, 62.5))
            BiopythonWarnings.Add(warnings, "Data loss - max Solexa quality 62 in Solexa FASTQ");
        return string.Concat(phred.Items.Select(q => Chr(MinWith126(RoundHalfEven(SolexaFromPhred(q)!.Value) + 64))));
    }

    // ------------------------------------------------------------------ record writers ----

    private static string Title(SeqRecord record)
    {
        string id = record.Id.Length > 0 ? Clean(record.Id) : "";
        string description = Clean(record.Description);
        if (description.Length > 0)
        {
            var words = PythonText.Split(description);
            if (words.Count == 0)
                throw new PythonIndexErrorException("list index out of range");
            return words[0] == id ? description : $"{id} {description}";
        }

        return id;
    }

    private static string Clean(string text) => text.Replace("\n", " ", StringComparison.Ordinal).Replace("\r", " ", StringComparison.Ordinal);

    /// <summary><c>FastqPhredWriter</c> / <c>FastqSolexaWriter</c> / <c>FastqIlluminaWriter</c>: <c>write_record(record)</c>.</summary>
    internal static void WriteFastq(StringBuilder handle, SeqRecord record, string format, ICollection<string> warnings)
    {
        string seq = record.Seq;   // _get_seq_string(record) comes first: an undefined sequence ends the write before the scores are looked at
        string qualities = format switch
        {
            "fastq-solexa" => SolexaQualityString(record, warnings),
            "fastq-illumina" => IlluminaQualityString(record, warnings),
            _ => SangerQualityString(record, warnings),
        };
        int seqLength = PythonText.Length(seq);
        int qualityLength = PythonText.Length(qualities);
        if (qualityLength != seqLength)
            throw new PythonValueErrorException($"Record {record.Id} has sequence length {seqLength} but {qualityLength} quality scores");
        handle.Append('@').Append(Title(record)).Append('\n').Append(seq).Append("\n+\n").Append(qualities).Append('\n');
    }

    /// <summary><c>QualPhredWriter(handle, wrap=60).write_record(record)</c>.</summary>
    internal static void WriteQual(StringBuilder handle, SeqRecord record, ICollection<string> warnings)
    {
        const int wrap = 60;
        handle.Append('>').Append(Title(record)).Append('\n');
        var qualities = GetPhred(record, warnings);
        var strs = new List<string>();
        if (qualities.IsString)
        {
            if (qualities.StringLength > 0)
                throw new PythonTypeErrorException(StringIn);
        }
        else
        {
            if (qualities.Items.Any(s => s.Kind == ScoreKind.None))
                throw new PythonTypeErrorException(NoneFound);
            foreach (var q in qualities.Items)
                strs.Add(IntegerText(q));
        }

        string data = string.Join(' ', strs);
        while (true)
        {
            if (PythonText.Length(data) <= wrap)
            {
                handle.Append(data).Append('\n');
                break;
            }

            // data.rfind(" ", 0, wrap): a first number that is wider than the line leaves the original in an endless loop
            string head = PythonText.Slice(data, 0, wrap);
            int i = head.LastIndexOf(' ');
            if (i < 0)
                throw new PythonNonTerminationException("QualPhredWriter.write_record: the first quality score is wider than the line (data.rfind returns -1 and data is not shortened).");
            handle.Append(data[..i]).Append('\n');
            data = data[(i + 1)..];
        }
    }

    /// <summary><c>"%i" % round(q, 0)</c>.</summary>
    private static string IntegerText(Score q)
    {
        if (q.Kind == ScoreKind.Int)
            return q.Int.ToString(CultureInfo.InvariantCulture);
        double rounded = Math.Round(q.Float, MidpointRounding.ToEven);
        if (double.IsNaN(rounded))
            throw new PythonValueErrorException("cannot convert float NaN to integer");
        if (double.IsInfinity(rounded))
            throw new PythonOverflowErrorException("cannot convert float infinity to integer");
        return new BigInteger(rounded).ToString(CultureInfo.InvariantCulture);
    }

    /// <summary><c>PhdWriter.write_record(record)</c>.</summary>
    internal static void WritePhd(StringBuilder handle, SeqRecord record, ICollection<string> warnings)
    {
        if (record.LongLength == 0)
            throw new InvalidOperationException("No sequence present in SeqRecord");
        var phred = GetPhred(record, warnings);
        record.LetterAnnotations.TryGetPropertyValue("peak_location", out var peakNode);
        ScoreList? peaks = peakNode is null ? null : ScoreList.FromJson(peakNode);
        int length = record.Length;
        if (length != phred.Count)
            throw new PythonValueErrorException("Number of phd quality scores does not match length of sequence");
        if (peaks is not null && peaks.Count > 0 && length != peaks.Count)
            throw new PythonValueErrorException("Number of peak location scores does not match length of sequence");
        if (phred.IsString)
            throw new PythonTypeErrorException(StringIn);
        if (phred.Items.Any(q => q.Kind == ScoreKind.None))
            throw new PythonValueErrorException(NoneFound);
        string title = record.Description.StartsWith(record.Id + " ", StringComparison.Ordinal) ? record.Description : $"{record.Id} {record.Description}";
        handle.Append("BEGIN_SEQUENCE ").Append(Clean(title)).Append("\nBEGIN_COMMENT\n");
        foreach (string annot in PhdKeywords)
        {
            string? value = PhdComment(record, annot);
            if (value is not null)
                handle.Append(annot.ToUpperInvariant()).Append(": ").Append(value).Append('\n');
        }

        handle.Append("END_COMMENT\nBEGIN_DNA\n");
        int index = 0;
        foreach (string site in PythonText.Characters(record.Seq))
        {
            handle.Append(site).Append(' ').Append(phred.Items[index].RoundToInt().ToString(CultureInfo.InvariantCulture));
            if (peaks is not null && peaks.Count > 0)
                handle.Append(' ').Append(PeakText(peaks, index));
            handle.Append('\n');
            index++;
        }

        handle.Append("END_DNA\nEND_SEQUENCE\n");
    }

    /// <summary><c>"%i" % peak_locations[i]</c>.</summary>
    private static string PeakText(ScoreList peaks, int index)
    {
        if (peaks.IsString)
            throw new PythonTypeErrorException("%i format: a real number is required, not str");
        var q = peaks.Items[index];
        if (q.Kind == ScoreKind.None)
            throw new PythonTypeErrorException("%i format: a real number is required, not NoneType");
        if (q.Kind == ScoreKind.Int)
            return q.Int.ToString(CultureInfo.InvariantCulture);
        if (double.IsNaN(q.Float))
            throw new PythonValueErrorException("cannot convert float NaN to integer");
        if (double.IsInfinity(q.Float))
            throw new PythonOverflowErrorException("cannot convert float infinity to integer");
        return new BigInteger(Math.Truncate(q.Float)).ToString(CultureInfo.InvariantCulture);
    }

    /// <summary>The text after <c>KEY: </c> of a PHD comment line, or null when the value is falsy and not zero.</summary>
    private static string? PhdComment(SeqRecord record, string annot)
    {
        record.Annotations.TryGetPropertyValue(annot, out var node);
        if (annot == "trim")
        {
            if (!IsTruthy(node))
                return null;
            return TrimText(node);
        }

        if (annot == "trace_peak_area_ratio")
        {
            if (!IsTruthy(node))
                return null;
            return FixedFour(node, false);
        }

        if (IsTruthy(node) || IsZero(node))
            return PythonText.Str(node);
        return null;
    }

    private static bool IsZero(JsonNode? node)
    {
        if (node is not JsonValue v || v.TryGetValue<string>(out _))
            return false;
        if (v.TryGetValue<bool>(out var b))
            return !b;
        return node.ToJsonString() is var raw && double.TryParse(raw, NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d == 0;
    }

    /// <summary>Python truthiness of a JSON-typed value.</summary>
    internal static bool IsTruthy(JsonNode? node) => node switch
    {
        null => false,
        JsonArray a => a.Count > 0,
        JsonObject o => o.Count > 0,
        JsonValue v when v.TryGetValue<string>(out var s) => s.Length > 0,
        JsonValue v when v.TryGetValue<bool>(out var b) => b,
        _ => !IsZero(node),
    };

    /// <summary><c>"%s %s %.4f" % record.annotations["trim"]</c> with the tuple that the PHD parser stores (a JSON array stands for the tuple).</summary>
    private static string TrimText(JsonNode? node)
    {
        // a value that is not the tuple is the single argument of the format
        var items = node as JsonArray ?? [node?.DeepClone()];

        if (items.Count < 3)
            throw new PythonTypeErrorException("not enough arguments for format string");
        if (items.Count > 3)
            throw new PythonTypeErrorException("not all arguments converted during string formatting");
        return $"{PythonText.Str(items[0])} {PythonText.Str(items[1])} {FixedFour(items[2], true)}";
    }

    /// <summary><c>"%.4f" % value</c> (<paramref name="percent"/>) or <c>f"{value:.4f}"</c>.</summary>
    private static string FixedFour(JsonNode? value, bool percent)
    {
        if (value is JsonValue v && !v.TryGetValue<string>(out _))
        {
            if (v.TryGetValue<bool>(out var b))
                return b ? "1.0000" : "0.0000";
            return PythonText.FormatFixed(Score.FromJson(value).ToDouble(), 4);
        }

        string type = PythonText.TypeName(value);
        if (percent)
            throw new PythonTypeErrorException($"must be real number, not {type}");
        if (type == "str")
            throw new PythonValueErrorException("Unknown format code 'f' for object of type 'str'");
        throw new PythonTypeErrorException($"unsupported format string passed to {type}.__format__");
    }
}
