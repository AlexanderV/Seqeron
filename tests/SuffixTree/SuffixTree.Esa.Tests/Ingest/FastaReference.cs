using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>One record of a parse: the bytes of its name, the position of its first letter in the cleaned text and the number of its letters.</summary>
internal sealed record FastaRecord(byte[] Name, long Start, long Length)
{
    internal string NameText => Encoding.UTF8.GetString(Name);
}

/// <summary>What a parse of a FASTA input gave: the cleaned text, the table, or the first error.</summary>
internal sealed record FastaParse(byte[] Text, IReadOnlyList<FastaRecord> Records, FastaErrorInfo? Error)
{
    /// <summary>True when the text, the records and the error are those of <paramref name="other"/>; says what differs.</summary>
    internal string? Difference(FastaParse other)
    {
        if (Error != other.Error) return $"error {Fmt(Error)} against {Fmt(other.Error)}";
        if (Error is not null) return null; // after an error the text and the table are not a result
        if (!Text.AsSpan().SequenceEqual(other.Text)) return $"cleaned text of {Text.Length} bytes against {other.Text.Length} bytes (first difference at {FirstDifference(Text, other.Text)})";
        if (Records.Count != other.Records.Count) return $"{Records.Count} records against {other.Records.Count}";
        for (int i = 0; i < Records.Count; i++)
        {
            FastaRecord a = Records[i], b = other.Records[i];
            if (!a.Name.AsSpan().SequenceEqual(b.Name) || a.Start != b.Start || a.Length != b.Length) return $"record {i}: ({a.NameText.Length} name chars, start {a.Start}, length {a.Length}) against ({b.NameText.Length} name chars, start {b.Start}, length {b.Length})";
        }
        return null;
    }

    private static string Fmt(FastaErrorInfo? e) => e is { } x ? $"{x.Error} at line {x.Line}, offset {x.Offset}" : "none";

    private static int FirstDifference(byte[] a, byte[] b)
    {
        int n = Math.Min(a.Length, b.Length);
        for (int i = 0; i < n; i++)
        {
            if (a[i] != b[i]) return i;
        }
        return n;
    }
}

/// <summary>
/// The reference parser of the tests (work package S2.11): the grammar of ADR-005 section 7.2 as a program over strings, line by line, with no state machine and no pieces: the whole input is one string (a byte is the char of the same value, Latin-1), it is cut at
/// its LF, and every line is judged on its own. It is written from the rulings of the package and shares no line with <see cref="FastaReader"/>. The first error is the answer; the order in which a line is judged is the rule: the first byte decides what the line is
/// (<c>&gt;</c> header, <c>;</c> comment, a CR that is not followed by LF an error, an empty line or CR LF a blank line, anything else a sequence line); a sequence line before the first header is an error of the line; the bytes of a sequence line are judged from the left;
/// of a header the CRs come first, then the length of the name, then its UTF-8.
/// </summary>
internal static class FastaReference
{
    private const string Bom = "ï»¿";

    internal static FastaParse Parse(byte[] file, FastaOptions options)
    {
        string s = Encoding.Latin1.GetString(file);
        var text = new StringBuilder();
        var names = new List<string>();
        var starts = new List<long>();
        long lineNo = 0;
        int pos = s.StartsWith(Bom, StringComparison.Ordinal) ? 3 : 0;

        FastaParse Fail(FastaError kind, long line, long offset) => new([], [], new FastaErrorInfo(kind, line, offset));

        while (pos < s.Length)
        {
            lineNo++;
            int lf = s.IndexOf('\n', pos);
            bool terminated = lf >= 0;
            int lineStart = pos;
            string content = s[pos..(terminated ? lf : s.Length)];
            pos = terminated ? lf + 1 : s.Length;

            if (content.Length == 0) continue; // an empty line
            if (terminated && content == "\r") continue; // CR LF alone
            string body = terminated && content[^1] == '\r' ? content[..^1] : content; // the terminator is not part of the line
            char first = body[0];

            if (first == '>')
            {
                if (options.Records == FastaRecords.First && names.Count == 1) break; // the rest is not read
                string name = body[1..];
                int cr = name.IndexOf('\r');
                if (cr >= 0) return Fail(FastaError.LoneCr, lineNo, lineStart + 1 + cr);
                if (name.Length > FastaReader.MaxNameBytes) return Fail(FastaError.NameTooLong, lineNo, lineStart);
                try
                {
                    _ = new UTF8Encoding(false, true).GetString(Encoding.Latin1.GetBytes(name));
                }
                catch (DecoderFallbackException e)
                {
                    return Fail(FastaError.NameNotUtf8, lineNo, lineStart + 1 + e.Index);
                }
                names.Add(name);
                starts.Add(text.Length);
                continue;
            }
            if (first == ';') return Fail(FastaError.Comment, lineNo, lineStart);
            if (first == '\r') return Fail(FastaError.LoneCr, lineNo, lineStart);
            if (names.Count == 0) return Fail(FastaError.SequenceBeforeHeader, lineNo, lineStart);

            for (int i = 0; i < body.Length; i++)
            {
                char c = body[i];
                if (c == '\r') return Fail(FastaError.LoneCr, lineNo, lineStart + i);
                if (c < 0x21 || c == 0x7F) return Fail(FastaError.ControlByte, lineNo, lineStart + i);
                if (options.CaseFold && c is >= 'a' and <= 'z') c = (char)(c - 32);
                if (options.NPolicy == FastaNPolicy.Reject && "ACGT".IndexOf(c, StringComparison.Ordinal) < 0) return Fail(FastaError.NotNucleotide, lineNo, lineStart + i);
                text.Append(c);
            }
        }

        var records = new List<FastaRecord>();
        for (int i = 0; i < names.Count; i++)
        {
            long end = i + 1 < names.Count ? starts[i + 1] : text.Length;
            records.Add(new FastaRecord(Encoding.Latin1.GetBytes(names[i]), starts[i], end - starts[i]));
        }
        return new FastaParse(Encoding.Latin1.GetBytes(text.ToString()), records, null);
    }
}
