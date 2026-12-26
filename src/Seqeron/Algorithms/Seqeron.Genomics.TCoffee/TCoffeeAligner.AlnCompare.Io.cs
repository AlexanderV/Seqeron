// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.TCoffee;

// =====================================================================================================================
// The file readers of `t_coffee -other_pg aln_compare`: main_read_aln (util_lib/reformat.c) with the format decision of
// identify_seq_format, the readers get_fasta_sequence / get_pir_sequence, and the perl scripts the program calls
// (seq2name_seq.pl, nameseq2fasta.pl, seq2intersection.pl; the scripts are restated here rule by rule).
// =====================================================================================================================

/// <summary>A fatal stop of the emulated program; <see cref="TCoffeeAligner.TCoffeeAlnCompare"/> catches it and reports the message on standard error with exit status 1.</summary>
public sealed class TCoffeeProgramStopException(string message) : Exception(message);

public static partial class TCoffeeAligner
{
    private enum TcCmpFormat { NameSeq, Stockholm, Msf, Unsupported, FastaSeq, FastaAln, PirSeq, PirAln, Clustal }

    /// <summary>An alignment as <c>main_read_aln</c> leaves it: names, rows of equal length (gap characters as in the file).</summary>
    private sealed class TcCmpAln
    {
        public List<string> Names { get; init; } = new();
        public List<char[]> Rows { get; init; } = new();
        public int Length => Rows.Count == 0 ? 0 : Rows[0].Length;
    }

    private const string TcCmpGaps = "-.#*~";

    private static bool TcCmpIsGap(char c) => TcCmpGaps.Contains(c);

    private static bool TcCmpIsCSpace(char c) => c == ' ' || (c >= '\t' && c <= '\r');

    private static string TcCmpUngap(IEnumerable<char> row) => new(row.Where(c => !TcCmpIsGap(c)).ToArray());

    // ---------- format decision ----------

    private static bool TcCmpTokenInLines(string text, string token, int lines)
    {
        int end = 0;
        for (int n = 0; n < lines && end < text.Length; n++)
        {
            int nl = text.IndexOf('\n', end);
            end = nl < 0 ? text.Length : nl + 1;
        }

        return text.AsSpan(0, end).IndexOf(token, StringComparison.Ordinal) >= 0;
    }

    private static bool TcCmpHasLineStart(string text, string token) =>
        text.Contains("\n" + token, StringComparison.Ordinal);

    private static bool TcCmpIsPirName(string header) =>
        header.Length > 2 && header[2] == ';' &&
        new[] { "P1;", "F1;", "DL;", "DC;", "RL;", "RC;", "XX;" }.Any(t => header.Contains(t, StringComparison.Ordinal));

    // `fast_format_determination`: fgets pieces of at most 400 characters
    private static TcCmpFormat TcCmpFastaKind(string text)
    {
        bool pir = true, hasGap = false;
        int lastLength = -1, currentLength = -1, nSeqs = 0;
        char last = '/';
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos, Math.Min(400, text.Length - pos));
            int len = nl < 0 ? Math.Min(400, text.Length - pos) : nl - pos + 1;
            string line = text.Substring(pos, len);
            pos += len;
            if (line[0] == '>')
            {
                nSeqs++;
                if (!TcCmpIsPirName(line[1..])) pir = false;
                if (lastLength != -1 && last != '*') pir = false;
                lastLength = currentLength;
                currentLength = 0;
            }
            else
            {
                foreach (char c in line)
                {
                    if (c == '\n' || c == ' ') continue;
                    if (TcCmpIsGap(c)) hasGap = true;
                    currentLength++;
                    last = c;
                }
            }
        }

        if (last != '*') pir = false;
        bool aln = hasGap && nSeqs > 1;
        if (pir) return aln ? TcCmpFormat.PirAln : TcCmpFormat.PirSeq;
        return aln ? TcCmpFormat.FastaAln : TcCmpFormat.FastaSeq;
    }

    private static TcCmpFormat TcCmpIdentify(string text)
    {
        if (TcCmpTokenInLines(text, "#NAMESEQ_01", 2)) return TcCmpFormat.NameSeq;
        if (TcCmpTokenInLines(text, "STOCKHOLM", 2)) return TcCmpFormat.Stockholm;
        if (TcCmpTokenInLines(text, "MSF:", 5) && TcCmpTokenInLines(text, "Type:", 5)) return TcCmpFormat.Msf;
        if (text.Contains("<SequenceSimilaritySearchResult>", StringComparison.Ordinal) ||
            (text.Contains("Lambda", StringComparison.Ordinal) && text.Contains("Altschul,", StringComparison.Ordinal)))
            return TcCmpFormat.Unsupported; // BLAST report
        if (TcCmpHasLineStart(text, "HEADER") && TcCmpHasLineStart(text, "SEQRES") && TcCmpHasLineStart(text, "ATOM"))
            return TcCmpFormat.Unsupported; // PDB
        if (text.Length > 0 && text[0] == '>') return TcCmpFastaKind(text);
        int firstNl = text.IndexOf('\n');
        if ((firstNl < 0 ? text : text[..firstNl]) == "ALPHABET") return TcCmpFormat.Unsupported; // oligo
        foreach (var token in new[] { "SAGA", "CLUSTAL", "ClustalW", "clustalw", "clustal", "T-COFFEE_MSA", "INTERLEAVED_MSA" })
            if (text.Contains(token, StringComparison.Ordinal))
                return TcCmpFormat.Clustal;
        return TcCmpFormat.Unsupported;
    }

    // ---------- FASTA / PIR ----------

    private static string TcCmpTranslateName(string name)
    {
        var chars = name.ToCharArray();
        for (int i = 0; i < chars.Length; i++)
        {
            if (TcCmpIsCSpace(chars[i])) return new string(chars, 0, i);
            if (";(),:#><'".Contains(chars[i])) chars[i] = '_';
        }

        return new string(chars);
    }

    // `fscanf (fp, "%s", name)` then the MAXNAMES cut
    private static string TcCmpScanToken(string text, ref int pos)
    {
        while (pos < text.Length && TcCmpIsCSpace(text[pos])) pos++;
        int s = pos;
        while (pos < text.Length && !TcCmpIsCSpace(text[pos])) pos++;
        string t = text[s..pos];
        return t.Length > 1000 ? t[..1000] : t;
    }

    private static void TcCmpSkipLine(string text, ref int pos)
    {
        while (pos < text.Length && text[pos] != '\n') pos++;
        if (pos < text.Length) pos++;
    }

    private static List<(string Name, string Seq)> TcCmpFastaRecords(string text)
    {
        var records = new List<(string, string)>();
        int pos = 0;
        var seq = new StringBuilder();
        string token = string.Empty;
        // the program makes room for as many sequences as there are lines beginning with '>' and then starts a record at every '>'
        int room = TcCmpPerlLines(text).Count(l => l.StartsWith('>'));
        while (pos < text.Length)
        {
            if (text[pos++] != '>') continue;
            if (records.Count == room)
                throw new TCoffeeProgramStopException("ERROR: a '>' inside a line: the program reads more sequences than it made room for");
            // fscanf "%s" at the end of the file leaves the buffer as it was: the name of the record before
            string read = TcCmpScanToken(text, ref pos);
            if (read.Length > 0) token = read;
            string name = token;
            if (name.EndsWith(',') || name.EndsWith(';')) name = name[..^1];
            name = TcCmpTranslateName(name);
            TcCmpSkipLine(text, ref pos); // the comment
            seq.Clear();
            while (pos < text.Length && text[pos] != '>')
            {
                if (!TcCmpIsCSpace(text[pos])) seq.Append(text[pos]);
                pos++;
            }

            records.Add((name, seq.ToString()));
        }

        // room made for a '>' that started no record (a bare '>' line takes the next line as its name) stays a sequence without name and residues
        while (records.Count < room) records.Add((string.Empty, string.Empty));
        return records;
    }

    private static List<(string Name, string Seq)> TcCmpPirRecords(string text)
    {
        var records = new List<(string, string)>();
        int pos = 0;
        var seq = new StringBuilder();
        while (pos < text.Length)
        {
            if (text[pos++] != '>') continue;
            if (pos < text.Length && text[pos] == 'P')
            {
                int semi = text.IndexOf(';', pos + 1);
                if (semi < 0) throw new TCoffeeProgramStopException("ERROR: a PIR header without ';'");
                pos = semi + 1;
            }

            string name = TcCmpScanToken(text, ref pos);
            if (name.EndsWith(',')) name = name[..^1];
            name = TcCmpTranslateName(name);
            TcCmpSkipLine(text, ref pos); // the rest of the header line
            TcCmpSkipLine(text, ref pos); // the description line
            seq.Clear();
            while (pos < text.Length && text[pos] != '>')
            {
                char c = text[pos++];
                if (char.IsAsciiLetter(c)) seq.Append(char.ToLowerInvariant(c));
                else if (!TcCmpIsCSpace(c) && c != '*') seq.Append(c);
            }

            records.Add((name, seq.ToString()));
        }

        return records;
    }

    // ---------- seq2name_seq.pl ----------

    private static readonly Regex TcCmpPerlClustalFirst = new(@"^(CLUSTAL|SAGA)", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlPhylipFirst = new(@"[ \t\r\n\f]+[0-9]+[ \t\r\n\f]+[0-9]+[ \t\r\n\f]", RegexOptions.CultureInvariant);

    // lines with their "\n" (perl's <F>)
    private static List<string> TcCmpPerlLines(string text)
    {
        var lines = new List<string>();
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos);
            int end = nl < 0 ? text.Length : nl + 1;
            lines.Add(text[pos..end]);
            pos = end;
        }

        return lines;
    }

    private static string TcCmpChomp(string line) => line.EndsWith('\n') ? line[..^1] : line;

    private static string TcCmpSeq2NameSeq(string text, string fileName)
    {
        var lines = TcCmpPerlLines(text);
        string first = lines.Count == 0 ? string.Empty : lines[0];
        if (TcCmpPerlClustalFirst.IsMatch(first)) return TcCmpClustal2NameSeq(text, fileName);
        if (first.StartsWith('>')) return TcCmpFasta2NameSeq(lines);
        if (first.StartsWith("PileUp", StringComparison.Ordinal)) return TcCmpMsf2NameSeq(lines);
        if (TcCmpPerlPhylipFirst.IsMatch(first)) return TcCmpPhylip2NameSeq(lines);
        if (first.Contains("#NAMESEQ_01", StringComparison.Ordinal)) return text;
        throw new TCoffeeProgramStopException("ERROR: " + fileName + " FILE is NOT a supported format [ERROR]");
    }

    private static void TcCmpNameSeqLine(StringBuilder sb, string name, string seq) =>
        sb.Append('>').Append(name.Length).Append(' ').Append(seq.Length).Append(' ').Append(name).Append(' ').Append(seq).Append('\n');

    private static readonly Regex TcCmpPerlFastaHeader = new(@"^>([^ \t\r\n\f\v]+)", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlFastaHeaderLine = new("^>([^ \\t\\r\\n\\f\\v]+)(.*)\n", RegexOptions.CultureInvariant);

    private static string TcCmpFasta2NameSeq(List<string> lines)
    {
        var lengths = new Dictionary<string, int>(StringComparer.Ordinal);
        var seq = new StringBuilder();
        string name = string.Empty;
        int n = 0;
        foreach (var line in lines)
        {
            var m = TcCmpPerlFastaHeader.Match(line);
            if (m.Success)
            {
                n++;
                seq.Clear();
                name = m.Groups[1].Value;
            }
            else
            {
                seq.Append(TcCmpChomp(line));
                lengths[name] = seq.Length;
            }
        }

        var sb = new StringBuilder("#NAMESEQ_01\n# ").Append(n);
        foreach (var line in lines)
        {
            var m = TcCmpPerlFastaHeaderLine.Match(line);
            if (!m.Success)
            {
                sb.Append(TcCmpChomp(line));
                continue;
            }

            string id = m.Groups[1].Value, comment = m.Groups[2].Value;
            if (comment.Length > 0 && comment != "0")
            {
                comment = comment.TrimStart(' ', '\t', '\r', '\n', '\f', '\v');
                sb.Append("\n#").Append(comment.Length).Append(' ').Append(comment).Append('\n');
            }

            // a name whose records have no line at all has no length: the script prints nothing in its place
            string length = lengths.TryGetValue(id, out int l) ? l.ToString(CultureInfo.InvariantCulture) : string.Empty;
            sb.Append("\n>").Append(id.Length).Append(' ').Append(length).Append(' ').Append(id).Append(' ');
        }

        return sb.Append('\n').ToString();
    }

    private static readonly Regex TcCmpPerlAnnotationLines = new(@"\n[.:* \t\r\n\f]+\n", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlLeadingBlanks = new(@"\n[ \t\r\f]+(?=[A-Za-z0-9_])", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlInnerBlanks = new(@"(\n[^ \t\r\n\f\v]+)([ \t\r\n\f\v]+)([^ \t\r\n\f\v])", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlBlankLine = new(@"\n[ \t\r\n\f\v]*\n", RegexOptions.CultureInvariant);
    private static readonly Regex TcCmpPerlNameAndSeq = new(@"([^ \t\r\n\f\v]+)[ \t\r\n\f\v]+([^ \t\r\n\f\v]*)", RegexOptions.CultureInvariant);

    // perl `split`: trailing empty fields are removed
    private static List<string> TcCmpPerlSplit(string text, char separator)
    {
        var fields = text.Split(separator).ToList();
        while (fields.Count > 0 && fields[^1].Length == 0) fields.RemoveAt(fields.Count - 1);
        return fields;
    }

    private static string TcCmpClustal2NameSeq(string text, string fileName)
    {
        var file = new StringBuilder();
        foreach (var line in TcCmpPerlLines(text))
            file.Append(line.Replace("\r\n", "\n").Replace("\n\r", "\n").Replace("\r\r", "\n").Replace("\r", "\n"));
        string f = file.ToString().Replace("#", "_hash_symbol_").Replace("@", "_arobase_symbol_");
        f = TcCmpPerlAnnotationLines.Replace(f, "\n\n");
        f = TcCmpPerlLeadingBlanks.Replace(f, "\n");
        f = TcCmpPerlInnerBlanks.Replace(f, "$1_blank_$3");
        f = f.Replace(" ", string.Empty).Replace("_blank_", " ");
        f = TcCmpPerlBlankLine.Replace(f, "#") + "#";
        f = f.Replace('\n', '@');

        var blocks = TcCmpPerlSplit(f, '#');
        if (blocks.Count < 2) throw new TCoffeeProgramStopException("ERROR: " + fileName + " is NOT an MSA in Clustalw format [ERROR]");
        blocks.RemoveAt(0);
        int nseq = TcCmpPerlSplit(blocks[0], '@').Count;
        var names = new string?[Math.Max(nseq, 1)];
        var seqs = new StringBuilder[Math.Max(nseq, 1)];
        for (int i = 0; i < seqs.Length; i++) seqs[i] = new StringBuilder();
        int c = 0;
        foreach (var line in TcCmpPerlSplit(string.Join('@', blocks), '@'))
        {
            if (line.All(TcCmpIsCSpace)) continue;
            // a line without white space leaves the script's captures undefined (a name glued to its residues)
            var m = TcCmpPerlNameAndSeq.Match(line);
            if (c >= seqs.Length) throw new TCoffeeProgramStopException("ERROR: " + fileName + " is NOT an MSA in Clustalw format [ERROR]");
            seqs[c].Append(m.Success ? m.Groups[2].Value : string.Empty);
            names[c] = m.Success ? m.Groups[1].Value : null;
            c++;
            if (c == nseq) c = 0;
        }

        if (c != 0)
            throw new TCoffeeProgramStopException("ERROR: " + fileName + " is NOT an MSA in Clustalw format: make sure there is no blank line within a block [ERROR]");

        var sb = new StringBuilder("#NAMESEQ_01\n# ").Append(nseq).Append('\n');
        for (int a = 0; a < nseq; a++)
        {
            string residues = Clean(seqs[a].ToString());
            if (names[a] is { } name) TcCmpNameSeqLine(sb, Clean(name), residues);
            else sb.Append("> ").Append(residues.Length).Append("  ").Append(residues).Append('\n'); // length(undef) prints nothing
        }

        return sb.ToString();

        static string Clean(string v) =>
            v.Replace("_hash_symbol_", "#").Replace("_arobase_symbol_", "@").Replace(" ", string.Empty).Replace("\t", string.Empty);
    }

    private static readonly Regex TcCmpPerlMsfLine = new(@"([^ \t\r\n\f\v]+)[ \t\r\n\f\v]+(.*)", RegexOptions.CultureInvariant);

    private static string TcCmpMsf2NameSeq(List<string> lines)
    {
        var names = new List<string>();
        var seqs = new List<StringBuilder>();
        bool inAln = false;
        int n = 0, nseq = 0;
        foreach (var line in lines)
        {
            if (line.Contains("//", StringComparison.Ordinal))
            {
                inAln = true;
                continue;
            }

            var m = inAln ? TcCmpPerlMsfLine.Match(line) : Match.Empty;
            if (!m.Success)
            {
                n = 0;
                continue;
            }

            string name = m.Groups[1].Value;
            var seq = new StringBuilder();
            foreach (char ch in m.Groups[2].Value)
                if (!TcCmpIsCSpace(ch))
                    seq.Append(ch is '~' or '.' ? '-' : ch);
            while (names.Count <= n)
            {
                names.Add(string.Empty);
                seqs.Add(new StringBuilder());
            }

            if (names[n].Length > 0 && names[n] != name) throw new TCoffeeProgramStopException(names[n] + " Vs " + name);
            names[n] = name;
            seqs[n].Append(seq);
            nseq = ++n;
        }

        var sb = new StringBuilder("#NAMESEQ_01\n# ").Append(nseq).Append('\n');
        for (int a = 0; a < nseq; a++) TcCmpNameSeqLine(sb, names[a], seqs[a].ToString());
        return sb.ToString();
    }

    private static readonly Regex TcCmpPerlPhylipName = new(@"[ \t\r\n\f\v]*([^ \t\r\n\f\v]+)(.*)", RegexOptions.CultureInvariant);

    private static string TcCmpPhylip2NameSeq(List<string> lines)
    {
        var names = new List<string>();
        var seqs = new List<StringBuilder>();
        bool first = true;
        int cn = 0, nseq = 0;
        foreach (var line in lines.Skip(1))
        {
            if (line.All(TcCmpIsCSpace))
            {
                cn = 0;
                first = false;
                continue;
            }

            while (seqs.Count <= cn)
            {
                names.Add(string.Empty);
                seqs.Add(new StringBuilder());
            }

            string rest = line;
            if (first)
            {
                var m = TcCmpPerlPhylipName.Match(line);
                names[cn] = m.Groups[1].Value;
                rest = m.Groups[2].Value;
                nseq++;
            }

            foreach (char ch in rest)
                if (!TcCmpIsCSpace(ch))
                    seqs[cn].Append(ch);
            cn++;
        }

        var sb = new StringBuilder("#NAMESEQ_01\n# ").Append(nseq).Append('\n');
        for (int a = 0; a < nseq; a++) TcCmpNameSeqLine(sb, names[a], seqs[a].ToString());
        return sb.ToString();
    }

    // `read_nameseq`
    private static List<(string Name, string Seq)> TcCmpReadNameSeq(string text)
    {
        var records = new List<(string, string)>();
        int pos = 0;
        SkipLiteral("#NAMESEQ_01");
        SkipSpaces();
        if (pos < text.Length && text[pos] == '#')
        {
            pos++;
            SkipSpaces();
            ScanInt();
            SkipSpaces();
        }

        while (pos < text.Length)
        {
            char c = text[pos++];
            if (c == '>')
            {
                SkipSpaces();
                ScanInt();
                SkipSpaces();
                ScanInt();
                SkipSpaces();
                string name = TcCmpScanToken(text, ref pos);
                SkipSpaces();
                int s = pos;
                while (pos < text.Length && !TcCmpIsCSpace(text[pos])) pos++;
                string seq = text[s..pos];
                SkipSpaces();
                records.Add((name, seq));
            }
            else if (c == '#')
            {
                SkipSpaces();
                int l = ScanInt();
                SkipSpaces();
                int taken = 0; // fgets (buf, l): at most l - 1 characters, through the newline
                while (pos < text.Length && taken < l - 1)
                {
                    taken++;
                    if (text[pos++] == '\n') break;
                }

                if (pos < text.Length) pos++;
            }
        }

        return records;

        void SkipSpaces()
        {
            while (pos < text.Length && TcCmpIsCSpace(text[pos])) pos++;
        }

        void SkipLiteral(string literal)
        {
            if (string.CompareOrdinal(text, pos, literal, 0, literal.Length) == 0) pos += literal.Length;
        }

        int ScanInt()
        {
            int value = 0;
            while (pos < text.Length && char.IsAsciiDigit(text[pos])) value = unchecked((value * 10) + (text[pos++] - '0'));
            return value;
        }
    }

    // `nameseq2fasta.pl`
    private static readonly Regex TcCmpPerlNameSeqRecord = new(@"[0-9]+[ \t\r\n\f\v]+[0-9]+[ \t\r\n\f\v]+([^ \t\r\n\f\v]+)[ \t\r\n\f\v]+([^ \t\r\n\f\v]+)", RegexOptions.CultureInvariant);

    private static string TcCmpNameSeq2Fasta(string nameSeq)
    {
        var sb = new StringBuilder();
        foreach (var line in TcCmpPerlLines(nameSeq))
        {
            if (line.StartsWith('#')) continue;
            var m = TcCmpPerlNameSeqRecord.Match(line);
            if (m.Success) sb.Append('>').Append(m.Groups[1].Value).Append('\n').Append(m.Groups[2].Value).Append('\n');
        }

        return sb.ToString();
    }

    // `seq2intersection.pl file1 file2 -fasta`
    private static string TcCmpIntersection(string nameSeq1, string nameSeq2)
    {
        var count = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var text in new[] { nameSeq2, nameSeq1 })
            foreach (var line in TcCmpPerlLines(text))
            {
                if (line.StartsWith('#')) continue;
                var m = TcCmpPerlNameSeqRecord.Match(line);
                if (!m.Success) continue;
                string n = m.Groups[1].Value;
                count[n] = count.TryGetValue(n, out int k) ? k + 1 : 1;
            }

        var sb = new StringBuilder();
        foreach (var line in TcCmpPerlLines(nameSeq1))
        {
            if (line.StartsWith('#')) continue;
            var m = TcCmpPerlNameSeqRecord.Match(line);
            if (m.Success && m.Index > 0 && count.TryGetValue(m.Groups[1].Value, out int k) && k == 2)
                sb.Append('>').Append(m.Groups[1].Value).Append('\n').Append(m.Groups[2].Value).Append('\n');
        }

        return sb.ToString();
    }

    // ---------- main_read_aln / quick_read_seq ----------

    private static void TcCmpRequireUniqueNames(List<(string Name, string Seq)> records, string fileName)
    {
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (name, _) in records)
            if (!seen.Add(name))
                throw new TCoffeeProgramStopException("ERROR -- Duplicated Sequences " + name + "\nERROR - (main_read_aln): duplicated sequence in File " + fileName);
    }

    private static TcCmpAln TcCmpPad(List<(string Name, string Seq)> records)
    {
        int length = records.Max(r => r.Seq.Length);
        var aln = new TcCmpAln();
        foreach (var (name, seq) in records)
        {
            aln.Names.Add(name);
            aln.Rows.Add(seq.PadRight(length, '-').ToCharArray());
        }

        return aln;
    }

    // `compress_aln`: the columns made of '-' only are removed
    private static TcCmpAln TcCmpCompress(TcCmpAln aln)
    {
        var keep = new List<int>();
        for (int c = 0; c < aln.Length; c++)
            if (aln.Rows.Any(r => r[c] != '-'))
                keep.Add(c);
        if (keep.Count == aln.Length) return aln;
        return new TcCmpAln { Names = aln.Names, Rows = aln.Rows.Select(r => keep.Select(c => r[c]).ToArray()).ToList() };
    }

    /// <summary><c>main_read_aln</c> on the text of one file.</summary>
    private static TcCmpAln TcCmpReadAlignment(string text, string fileName)
    {
        var format = TcCmpIdentify(text);
        List<(string Name, string Seq)> records = format switch
        {
            TcCmpFormat.NameSeq => TcCmpReadNameSeq(TcCmpSeq2NameSeq(text, fileName)),
            TcCmpFormat.Clustal or TcCmpFormat.Msf => TcCmpFastaRecords(TcCmpNameSeq2Fasta(TcCmpSeq2NameSeq(text, fileName))),
            TcCmpFormat.FastaSeq or TcCmpFormat.FastaAln => TcCmpFastaRecords(text),
            TcCmpFormat.PirSeq or TcCmpFormat.PirAln => TcCmpPirRecords(text),
            _ => new List<(string, string)>(),
        };
        if (records.Count == 0)
            throw new TCoffeeProgramStopException("ERROR: " + fileName + " could not be read as an alignment (unsupported format or no sequence)");
        if (format is TcCmpFormat.FastaSeq or TcCmpFormat.PirSeq && records.Any(r => r.Seq.Length != records[0].Seq.Length))
            throw new TCoffeeProgramStopException("ERROR: " + fileName + " holds sequences of different lengths without any gap: it is not an alignment");
        records = records.Select(r => (TcCmpTranslateName(r.Name), r.Seq)).ToList();
        TcCmpRequireUniqueNames(records, fileName);
        return TcCmpCompress(TcCmpPad(records)); // an alignment without a residue is compared like any other (no pairs, "-nan" or 0)
    }

    /// <summary><c>quick_read_seq</c> (the reader of <c>-pep1</c>, <c>-pep2</c> and <c>-st file pep</c>).</summary>
    private static List<(string Name, string Seq)> TcCmpQuickRead(string text, string fileName)
    {
        var records = TcCmpReadNameSeq(TcCmpSeq2NameSeq(text, fileName));
        if (records.Count == 0) throw new TCoffeeProgramStopException("Could Not Read File " + fileName + " [FATAL:T-COFFEE]");
        TcCmpRequireUniqueNames(records, fileName);
        return records;
    }
}
