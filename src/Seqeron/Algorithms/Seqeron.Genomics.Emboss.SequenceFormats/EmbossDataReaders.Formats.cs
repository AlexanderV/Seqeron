// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2325, S1172, S127, S1199
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.IO.Compression;
using System.Text;
using System.Text.RegularExpressions;

// The readers of the formats. Each one reads what the reference reads of the buffer and reports what it reports; the data themselves are not kept.
internal sealed partial class EmbossDataInput
{
    private static InvalidOperationException Fault(string why) => new($"The reference program dies by a fault here ({why}).");

    private static string Invariant(long value) => value.ToString(CultureInfo.InvariantCulture);

    // ajStrTokenAssignC / ajStrTokenNextParse: the tokens between the delimiters, none empty
    private static string[] Tokens(string line, string delimiters) => line.Split(delimiters.ToCharArray(), StringSplitOptions.RemoveEmptyEntries);

    private static string Token(string[] tokens, int index) => index < tokens.Length ? tokens[index] : "";

    private static string TrimWhite(string text)
    {
        int a = 0, b = text.Length;
        while (a < b && EmbossSeqFeatureTable.IsCSpace(text[a]))
            a++;
        while (b > a && EmbossSeqFeatureTable.IsCSpace(text[b - 1]))
            b--;
        return text[a..b];
    }

    private static string TrimEndWhite(string text)
    {
        int b = text.Length;
        while (b > 0 && EmbossSeqFeatureTable.IsCSpace(text[b - 1]))
            b--;
        return text[..b];
    }

    // ---- obo (oboinReadObo) ------------------------------------------------------------------------------------------

    // obo->Id of the one object a stream reads all its entries into: it stays a string once a term has had an identifier
    private bool _oboNamed;

    private bool ReadObo(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        bool ok = buffer.Read(out string line);
        while (ok && !line.StartsWith("[Term]", StringComparison.Ordinal))
            ok = buffer.Read(out line);
        if (!ok)
            return false;
        buffer.Clear(1);
        ok = buffer.Read(out line);
        if (ok)
            ok = buffer.Read(out line);

        var saved = new StringBuilder();
        bool incomplete = false, comment = false, obsolete = false;
        bool hasName = false, hasNamespace = false, hasDefinition = false, hasComment = false;
        string id = "", db = "";
        uint count = 0;
        while (ok)
        {
            line = TrimWhite(line);
            if (line.Length == 0 || line[0] == '[')
                break;
            count++;
            comment = CutComment(ref line, out string note) && note.Length > 0;
            line = Unescape(line);
            if (line.EndsWith('\\') && (line.Length < 2 || line[^2] != '\\'))
            {
                incomplete = true;
                saved.Append(line);
                ok = buffer.Read(out line);
                continue;
            }

            if (incomplete)
            {
                saved.Append(line);
                line = saved.ToString();
                saved.Clear();
                incomplete = false;
            }

            if (line.Length == 0)
            {
                if (!comment)
                    break;
                ok = buffer.Read(out line);
                continue;
            }

            CutModifier(ref line);
            var (word, rest) = Word(line);
            if (rest.Length == 0)
                OboWarn(buffer, count, id, $"missing value for tag '{word}' in Term '{Term()}'");
            if (!word.EndsWith(':'))
                OboWarn(buffer, count, id, $"bad name '{word}'");
            string name = word.Length > 0 ? word[..^1] : "";

            string Term() => _oboNamed ? id : "<null>";           // the library prints "<null>" for the string it has not made yet

            void Multiple(bool set)
            {
                if (set)
                    OboWarn(buffer, count, id, $"Multiple '{name}' tags for ID '{Term()}'");
            }

            void Flag()
            {
                Multiple(obsolete);
                if (rest.StartsWith("true", StringComparison.Ordinal))
                    obsolete |= name == "is_obsolete";
                else if (rest.StartsWith("false", StringComparison.Ordinal))
                    obsolete &= name != "is_obsolete";
                else
                    OboWarn(buffer, count, id, $"Bad value '{name}' boolean tag for ID '{Term()}'");
            }

            switch (name)
            {
                case "id":
                    Multiple(id.Length > 0);
                    int colon = rest.LastIndexOf(':');
                    if (colon < 0)
                    {
                        id = rest;
                    }
                    else
                    {
                        // ajStrAssignSubS: an end before the start of the text is its end, a start behind the text is its last character
                        db = colon == 0 ? rest : rest[..colon];
                        id = colon == rest.Length - 1 ? ":" : rest[(colon + 1)..];
                    }

                    _oboNamed = true;
                    break;
                case "name":
                    Multiple(hasName);
                    Entry.Name = rest;
                    hasName = rest.Length > 0;
                    break;
                case "namespace":
                    Multiple(hasNamespace);
                    hasNamespace = rest.Length > 0;
                    break;
                case "def":
                    Multiple(hasDefinition);
                    Entry.Definition = Quoted(rest) ?? rest;
                    hasDefinition = Entry.Definition.Length > 0;
                    break;
                case "comment":
                    Multiple(hasComment);
                    hasComment = rest.Length > 0;
                    break;
                case "is_obsolete":
                case "builtin":
                    Flag();
                    break;
            }

            ok = buffer.Read(out line);
        }

        Entry.Id = id;
        Entry.Db = db;
        buffer.Clear(ok ? 1 : 0);
        return true;
    }

    private void OboWarn(EmbossDataBuffer buffer, uint line, string id, string message)
        => _env.Context.Warn(id.Length == 0
            ? $"File {buffer.Name} line {Invariant(line)}: {message}"
            : $"File {buffer.Name} term {id} line {Invariant(line)}: {message}");

    // ajObolineCutComment: an unescaped '!' and the blanks before it start a comment
    private static bool CutComment(ref string line, out string comment)
    {
        bool escape = false;
        int spaces = 0;
        for (int i = 0; i < line.Length; i++)
        {
            char c = line[i];
            if (c == '!' && !escape)
            {
                comment = TrimWhite(line[(i + 1)..]);
                line = line[..(i - spaces)];
                return true;
            }

            if (c == '\\')
            {
                escape = true;
            }
            else
            {
                escape = false;
                spaces = EmbossSeqFeatureTable.IsCSpace(c) ? spaces + 1 : 0;
            }
        }

        comment = "";
        return false;
    }

    // ajObolineEscape: the character behind a backslash stands for itself (\n, \t, \W for a blank); the library looks at the character read before, so after "\\" the next one is escaped too
    private static string Unescape(string line)
    {
        var text = new StringBuilder(line.Length);
        bool changed = false;
        char last = '\0';
        foreach (char c in line)
        {
            if (last == '\\')
            {
                changed = true;
                if (c == 'n')
                    text.Append('\n');
                else if (c == 't')
                    text.Append('\t');
                else if (c == 'W')
                    text.Append(' ');
                else if (c != '\n')
                    text.Append(c);
            }
            else if (c != '\\')
            {
                text.Append(c);
            }

            last = c;
        }

        return changed || last == '\\' ? text.ToString() : line;
    }

    // ajObolineCutModifier: a trailing "{...}"
    private void CutModifier(ref string line)
    {
        if (!line.EndsWith('}'))
            return;
        int brace = line.LastIndexOf('{');
        if (brace < 0)
        {
            _env.Context.Warn($"Failed to complete trailing modifier: '{line}'");
            return;
        }

        line = brace > 0 ? TrimWhite(line[..brace]) : "";
    }

    // obolineParseDef: the quoted text of a definition; null when there is no closed quote
    private static string? Quoted(string line)
    {
        int i = line.IndexOf('"', StringComparison.Ordinal);
        if (i < 0)
            return null;
        var text = new StringBuilder();
        for (i++; i < line.Length && line[i] != '"'; i++)
        {
            if (line[i] != '\\')
            {
                text.Append(line[i]);
                continue;
            }

            if (++i >= line.Length)
                return null;
            char c = line[i];
            if (c == 'n')
                text.Append('\n');
            else if (c == 't')
                text.Append('\t');
            else if (c == 'W')
                text.Append(' ');
            else if (c != '\n')
                text.Append(c);
        }

        return i < line.Length ? text.ToString() : null;
    }

    // ---- resource (resourceinReadDrcat) -------------------------------------------------------------------------------

    private bool ReadDrcat(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        if (EmbossDrcat.ReadRecord(buffer) is not { } record)
            return false;
        Entry.Id = record.Id;
        Entry.Resource = record;
        return true;
    }

    // ---- taxon (taxinReadNcbi, taxinReadEbi) --------------------------------------------------------------------------

    private bool ReadNcbi(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        bool first = true;
        while (buffer.Read(out string line))
        {
            string field = TrimWhite(Token(Tokens(line, "|"), 0));
            if (first)
                Entry.Id = field;
            else if (field != Entry.Id)
                break;
            first = false;
        }

        return true;
    }

    private bool ReadAll(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        buffer.ReadToEnd();
        return true;
    }

    // ---- text (textinReadText ... textinReadPdb) ----------------------------------------------------------------------

    private bool ReadText(EmbossDataBuffer buffer, string format)
    {
        // the identifier of a text is the name of its file without directory and extension
        Entry = new EmbossDataEntry { Id = EmbossSeqin.FilenameTrimAll(buffer.Name) };
        var (start, end) = format switch
        {
            "obo" => ("[Term]", "["),
            "embl" or "swissprot" or "swiss" or "uniprot" or "uniprotkb" or "ipi" => ("ID   ", "//"),
            "genbank" => ("LOCUS     ", "//"),
            "pdb" or "mmcif" => ("HEADER  ", "END"),
            _ => ("", ""),
        };
        if (start.Length == 0)
            return buffer.ReadToEnd() > 0;

        bool ok = buffer.Read(out string line);
        while (ok && !line.StartsWith(start, StringComparison.Ordinal))
            ok = buffer.Read(out line);
        if (!ok)
            return false;
        buffer.Clear(1);
        ok = buffer.Read(out line);
        if (ok)
            ok = buffer.Read(out line);
        while (ok)
        {
            line = TrimWhite(line);
            if (line.Length == 0 || (end == "[" ? line[0] == '[' : line == end))
                break;
            ok = buffer.Read(out line);
        }

        return true;
    }

    // ---- xml (xmlinReadXml) -------------------------------------------------------------------------------------------

    private bool ReadXml(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        var text = new StringBuilder();
        int count = 0;
        do
        {
            if (buffer.Read(out string line))
            {
                text.Append(line);
                count++;
            }
            else if (!buffer.IsEmpty)
            {
                // the parser is given an empty line again and again: the next file of the list is not opened while the buffer holds lines
                if (EmbossExpat.RejectsBeginning(text.ToString()))
                {
                    _rejected = true;
                    return false;
                }

                throw new InvalidOperationException("The reference program never stops here: the reader waits for the next file of a wildcard name, which the buffered input does not open.");
            }
        }
        while (!buffer.IsEmpty);

        // expat reads the bytes of the file: the texts of the run hold one byte in each character
        int failed = EmbossExpat.FailureLine(text.ToString());
        if (failed != 0)
        {
            // the parser is given one line at a time and stops at its error: what is behind it has not been read
            if (buffer.IsLoaded && !buffer.IsBuffered)
                buffer.GiveBack(count - Math.Min(failed, count));
            else if (!buffer.IsLoaded)
                _rejected = EmbossExpat.RejectsBeginning(text.ToString());
            return false;
        }

        buffer.Clear(0);
        return true;
    }

    // ---- reference sequence (refseqinReadEmblcon) ---------------------------------------------------------------------

    private bool ReadEmblcon(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        if (!buffer.Read(out string line))
            return false;
        while (line.StartsWith("WP ", StringComparison.Ordinal))
        {
            if (!buffer.Read(out line))
                return false;
            _records++;
        }

        while (IsWhite(line))
        {
            if (!buffer.Read(out line))
                return false;
        }

        if (!line.StartsWith("ID   ", StringComparison.Ordinal))
        {
            buffer.Reset();
            return false;
        }

        _records++;
        var words = Tokens(line, " ;\t\n\r");
        Entry.Id = Token(words, 1);
        if (Token(words, 2) != "SV"
            && (line.Contains(" PRT; ", StringComparison.Ordinal) || line.Contains(" Unreviewed; ", StringComparison.Ordinal)
                || line.Contains(" Reviewed; ", StringComparison.Ordinal) || line.Contains(" Preliminary; ", StringComparison.Ordinal)))
        {
            buffer.Reset();
            return false;
        }

        bool keywords = false;
        bool ok = buffer.Read(out line);
        while (ok && !line.StartsWith("CO", StringComparison.Ordinal) && !line.StartsWith("SQ", StringComparison.Ordinal))
        {
            _records++;
            if (line.StartsWith("EN   ", StringComparison.Ordinal) || line.StartsWith("TN   ", StringComparison.Ordinal) || line.StartsWith("EX   ", StringComparison.Ordinal))
            {
                buffer.Reset();
                return false;
            }

            // behind the code and its blanks any character is one more token of the keywords
            if (line.StartsWith("KW   ", StringComparison.Ordinal))
                keywords |= line.AsSpan(5).ContainsAnyExcept(' ', '\n', '\r');

            ok = buffer.Read(out line);
        }

        var ranges = new List<(long Start, long Length, string? Query, bool Reverse)>();
        if (ok && line.StartsWith("SQ", StringComparison.Ordinal))
        {
            ok = buffer.Read(out line);
            while (ok && !line.StartsWith("//", StringComparison.Ordinal))
            {
                _records++;
                ok = buffer.Read(out line);
            }
        }
        else if (ok && line.StartsWith("CO", StringComparison.Ordinal))
        {
            var joined = new StringBuilder();
            while (ok && line.StartsWith("CO", StringComparison.Ordinal))
            {
                string trimmed = TrimEndWhite(line);
                if (trimmed.Length > 5)
                    joined.Append(trimmed, 5, trimmed.Length - 5);
                ok = buffer.Read(out line);
            }

            Contig(joined.ToString(), ranges);
        }

        if (ok && !line.StartsWith("//", StringComparison.Ordinal))
            _env.Context.Warn($"Unexpected line after sequence data: {line}");
        if (!ok)
            _env.Context.Warn("Unexpected end of file after sequence data");
        Assemble(ranges);
        buffer.Clear(0);
        // the list of keywords is freed through a variable that only a keyword sets
        if (!keywords)
            throw Fault("an entry without keywords frees an unset text");
        return true;
    }

    // the ranges of a CO line: join(accession.version:start..end,gap(n),complement(...))
    private void Contig(string text, List<(long Start, long Length, string? Query, bool Reverse)> ranges)
    {
        if (text.StartsWith("join(", StringComparison.Ordinal) && text.EndsWith(')'))
            text = text[5..^1];
        long length = 0;
        uint gap = 0;
        bool reverse = false;
        string? database = null, query = null;
        string field = "sv";
        foreach (string part in Tokens(text, ","))
        {
            string token = part;
            if (token.StartsWith("gap(", StringComparison.Ordinal))
            {
                string number = token.Length > 5 ? token[4..^1] : "";
                if (CStr.ToUint(number, out uint value))
                    gap = value;
                else
                    _env.Context.Warn($"Unknown gap length in '{text}'");
                ranges.Add((length, gap, null, false));
                length += gap;
                continue;
            }

            if (token.StartsWith("complement(", StringComparison.Ordinal))
            {
                token = token.Length > 12 ? token[11..^1] : "";
                reverse = true;                                                  // the library never clears it
            }

            // the database and the field of the ranges: special attributes of the database of the entry, asked for at the first range
            if (database is null)
            {
                database = Special("ConDatabase") ?? Textin.Db;
                field = Special("ConField") ?? "sv";
            }

            int dot = token.IndexOf('.', StringComparison.Ordinal), colon = token.IndexOf(':', StringComparison.Ordinal);
            string numbers = token[(colon + 1)..];
            var match = Span().Match(numbers);
            uint start = 1, end = 0;
            if (match.Success && CStr.ToUint(match.Groups[1].Value, out uint s) && CStr.ToUint(match.Groups[2].Value, out uint e))
                (start, end) = (s, e);
            else
                _env.Context.Warn($"EMBLCON badly formed fragment '{token}'");
            uint size = unchecked(1 + end - start);
            // another field than sv takes the accession without its version; a range without one keeps the query of the range before
            if (field == "sv")
                query = $"{Textin.Db}-sv:{token}{(reverse ? ":r" : "")}";
            else if (dot > 0 && dot < colon)
                query = $"{database}-{field}:{token.Remove(dot, colon - dot)}{(reverse ? ":r" : "")}";
            ranges.Add((length, size, query, reverse));
            length += size;
        }
    }

    // ajNamDbGetAttrSpecialC: an attribute "special: name=value" of the database; an unknown database is reported
    private string? Special(string attribute)
    {
        if (_env.Query.Names?.Database(Textin.Db) is not { } database)
        {
            _env.Context.Warn($"unknown database '{Textin.Db}'");
            return null;
        }

        return database.Lists.GetValueOrDefault("special")?
            .FirstOrDefault(v => v.Length > attribute.Length && v[attribute.Length] == '=' && v.StartsWith(attribute, StringComparison.Ordinal))?[(attribute.Length + 1)..];
    }

    [GeneratedRegex(@"^\s*\+?([0-9]+)\.\.\s*\+?([0-9]+)")]
    private static partial Regex Span();

    // the sequences of the ranges are read in turn (each query goes through the sequence reader); the positions are compared with the length reached
    private void Assemble(List<(long Start, long Length, string? Query, bool Reverse)> ranges)
    {
        long length = 0;
        foreach (var range in ranges)
        {
            if (range.Start != length)
                _env.Context.Warn($"EMBLCON entry '{Entry.Id}' reading at {Invariant(length)} expected {Invariant(range.Start)}");
            if (range.Query is null)
            {
                length += range.Length;
                continue;
            }

            if (_env.SequenceLength(range.Query) is { } size)
                length += size;
            else
                _env.Context.Error($"EMBLCON entry '{Entry.Id}' failed to read '{range.Query}'");
        }
    }

    // ---- variation (varinLoadVcf40, varinLoadVcf41, varinLoadVcf3x, varinLoadBcf) -------------------------------------

    private const string VcfColumns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

    private bool ReadVcf(EmbossDataBuffer buffer, string format)
    {
        Entry = new EmbossDataEntry();
        if (_datadone)
            return false;
        string version = format switch { "vcf41" => "##fileformat=VCFv4.1", "vcf3" => "##fileformat=VCFv3.", _ => "##fileformat=VCFv4.0" };
        if (_records == 0)
        {
            string last = "";
            while (buffer.Read(out string line))
            {
                last = TrimEndWhite(line);
                _records++;
                if (!last.StartsWith("##", StringComparison.Ordinal))
                    break;
                if (_records == 1)
                {
                    if (!last.StartsWith(version, StringComparison.Ordinal))
                    {
                        buffer.Reset();
                        if (format == "vcf41")
                            break;
                        return false;
                    }
                }
                else
                {
                    VcfHeaderLine(last, format);
                }
            }

            if (_records == 0 || !last.StartsWith(VcfColumns, StringComparison.Ordinal))
            {
                buffer.Reset();
                return false;
            }

            return true;
        }

        uint expected = 0, read = 0;
        bool ok = true;
        while (ok && read < 1000)
        {
            ok = buffer.Read(out string line);
            if (!ok)
                break;
            read++;
            _records++;
            if (line.StartsWith('#'))
            {
                // the line is kept: the next call meets it again, and (but for 4.1, which stops there) again after that
                if (format != "vcf41")
                {
                    if (_commentKept)
                        throw new InvalidOperationException("The reference program never stops here: a comment line among the data of a variation file that the query does not match is read again and again.");
                    _commentKept = true;
                }

                buffer.Clear(1);
                if (format == "vcf41")
                    _datadone = true;
                return true;
            }

            uint samples = unchecked((uint)(line.Count(c => c == '\t') - 8));
            if (read == 1)
                expected = samples;
            else if (samples != expected)
                _env.Context.Warn($"{(format == "vcf41" ? "VCFformat" : "VCF format")}: expected {Invariant(expected)} samples, read {Invariant(samples)}");
        }

        if (!ok)
        {
            _datadone = true;
            buffer.Clear(0);
        }

        return true;
    }

    // of the header lines only a SAMPLE line with lists of unequal length is reported
    private void VcfHeaderLine(string line, string format)
    {
        int equals = line.IndexOf('=', StringComparison.Ordinal);
        if (equals < 3 || line[2..equals] != "SAMPLE" || !line.StartsWith("##SAMPLE", StringComparison.Ordinal))
            return;
        if (!VcfId().IsMatch(line))
            return;
        var description = VcfQuotedDescription().Match(line);
        if (!description.Success)
            description = VcfDescription().Match(line);
        if (!description.Success)
            return;
        int number = 1 + description.Groups[1].Value.Count(c => c == ';');
        var genomes = VcfGenomes().Match(line);
        if (!genomes.Success)
            return;
        int count = 1 + genomes.Groups[1].Value.Count(c => c == ';');
        if (count != number)
        {
            _env.Context.Warn($"expected {Invariant(number)} genomes, read {Invariant(count)}");
            return;
        }

        var mixture = VcfMixture().Match(line);
        if (!mixture.Success)
            return;
        int parts = 1 + mixture.Groups[1].Value.Count(c => c == ';');
        if (parts != number)
            _env.Context.Warn($"expected {Invariant(number)} mixtures, read {Invariant(parts)}");
    }

    [GeneratedRegex("ID[=]([^,>]+)[,>]")]
    private static partial Regex VcfId();

    [GeneratedRegex("Description[=]\"(.*)\"")]
    private static partial Regex VcfQuotedDescription();

    [GeneratedRegex("Description[=]([^,>]+)[,>]")]
    private static partial Regex VcfDescription();

    [GeneratedRegex("Genomes[=]([^,>]+)[,>]")]
    private static partial Regex VcfGenomes();

    [GeneratedRegex("Mixture[=]([^,>]+)[,>]")]
    private static partial Regex VcfMixture();

    private bool ReadBcf(EmbossDataBuffer buffer)
    {
        Entry = new EmbossDataEntry();
        if (_datadone || buffer.IsEnded)
            return false;
        // the header is read from the file itself; a file that is none of this format still passes. Its text holds no line the reader counts, so the next call reads it again, without end
        if (_dataread)
            throw new InvalidOperationException("The reference program never stops here: the header of a binary variation file that the query does not match is read again and again.");
        var bgzf = new Bgzf(buffer.FileText, _env.Context);
        foreach (int size in (int[])[4, 4, 4, 4])
            bgzf.Read(size);
        return true;
    }

    // ---- assembly (asseminLoadSam, asseminLoadMaf, asseminLoadBam) -----------------------------------------------------

    private bool ReadSam(EmbossDataBuffer buffer)
    {
        if (_datadone)
            return false;
        if (_records == 0)
            return ReadSamHeader(buffer);
        bool ok = true, one = false;
        while (ok && !one)
        {
            ok = buffer.Read(out string line);
            if (!ok)
                break;
            if (SamAlignment(buffer, line))
            {
                _records++;
                one = true;
            }
        }

        if (!ok)
        {
            _datadone = true;
            buffer.Clear(0);
        }

        return true;
    }

    private bool ReadSamHeader(EmbossDataBuffer buffer)
    {
        bool bad = false;
        while (buffer.Read(out string line) && line.StartsWith('@'))
        {
            _records++;
            line = TrimEndWhite(line);
            if (SamHeaderLine(line, validateResult: false) is not { } header)
            {
                bad = true;
                continue;
            }

            switch (header.Type[0])
            {
                case 'H' or 'P' or 'C':
                    break;
                case 'S':
                    if (header.Tags.TryGetValue("SN", out string? name))
                        _contigs.Add(name);
                    break;
                case 'R':
                    if (header.Tags.ContainsKey("ID"))
                        continue;
                    break;
                default:
                    bad = true;
                    break;
            }

            if (bad)
            {
                _env.Context.Error($"bad SAM header line: '{line}'");
                return false;
            }
        }

        return _records > 0;
    }

    private static readonly string[] SamTypes = ["HD", "SQ", "RG", "PG", "CO"];
    private static readonly string[][] SamRequired = [["VN"], ["SN", "LN"], ["ID"], ["ID"], []];

    // bamHeaderLineParse and bamHeaderLineValidate; null when the line does not parse (or, with validateResult, does not validate)
    private (string Type, Dictionary<string, string> Tags)? SamHeaderLine(string line, bool validateResult)
    {
        void Warn(string message) => _env.Context.Warn(message);
        if (line.Length == 0 || line[0] != '@')
        {
            Warn($"[bamHeaderLineParse] expected '@', got [{line}]\n");
            return null;
        }

        int to = 1;
        while (to < line.Length && line[to] != '\t')
            to++;
        if (to - 1 != 2)
        {
            Warn($"[bamHeaderLineParse] expected '@XY', got [{line}]\n");
            return null;
        }

        string type = line.Substring(1, 2);
        int kind = Array.IndexOf(SamTypes, type);
        int from = to;
        while (to < line.Length && line[to] == '\t')
            to++;
        if (to - from != 1)
        {
            Warn($"[bamHeaderLineParse] multiple tabs on line [{line}] ({Invariant(to - from)})\n");
            return null;
        }

        bool plain = kind < 0 || SamRequired[kind].Length == 0;
        var tags = new Dictionary<string, string>(StringComparer.Ordinal);
        from = to;
        while (from < line.Length)
        {
            while (to < line.Length && line[to] != '\t')
                to++;
            string key, value;
            if (plain)
            {
                (key, value) = ("  ", line[from..to]);
            }
            else
            {
                if (to - from < 2)
                    throw Fault("a header tag of one character is copied with a negative length");
                key = line.Substring(from, 2);
                value = to - from > 3 ? line[(from + 3)..to] : "";
            }

            if (tags.ContainsKey(key))
                Warn($"The tag '{key}' is present (at least) twice on line [{line}]\n");
            tags[key] = value;
            from = to;
            while (to < line.Length && line[to] == '\t')
                to++;
            if (to < line.Length && to - from != 1)
            {
                Warn($"[bamHeaderLineParse] multiple tabs on line [{line}] ({Invariant(to - from)})\n");
                return null;
            }

            from = to;
        }

        bool valid = true;
        if (kind < 0)
        {
            Warn($"The type [{type}] not recognised.\n");
            valid = false;
        }
        else if (SamRequired[kind].FirstOrDefault(tag => !tags.ContainsKey(tag)) is { } missing)
        {
            Warn($"The tag [{missing}] required for [{type}] not present.\n");
            valid = false;
        }

        return valid || !validateResult ? (type, tags) : null;
    }

    // one alignment line of a SAM file (asseminReadSamAlignments): what it reports and whether it is one
    private bool SamAlignment(EmbossDataBuffer buffer, string line)
    {
        if (Tokens(line, "\t").Length < 11)
            return false;
        var fields = line.Split(SamSeparators);
        string Field(int i) => i < fields.Length ? fields[i] : "";
        string name = Field(0), reference = Field(2);
        if (!_contigs.Contains(reference))
        {
            if (reference != "*" && _ignored.Add(reference))
                _env.Context.Warn($"reference '{reference}' is recognised as '*', no header (@SQ) entries was found for it");
            if (!_contigs.Contains("*"))
                _contigs.Add("*");
        }

        if (Field(3).Length > 0 && !CStr.ToUint(Field(3), out _))
        {
            _env.Context.Error($"SAM {buffer.Name} '{name}' invalid POS value {Field(3)}\n");
            return false;
        }

        if (Field(7).Length > 0 && !EmbossQueryParse.ToLong(Field(7), out _))
        {
            _env.Context.Error($"SAM {buffer.Name} '{name}' invalid PNEXT(MPOS) value {Field(7)}\n");
            return false;
        }

        if (Field(8).Length > 0 && !CStr.ToInt(Field(8), out _))
        {
            _env.Context.Error($"SAM {buffer.Name} '{name}' invalid TLEN(ISIZE) value {Field(8)}\n");
            return false;
        }

        string sequence = Field(9), quality = Field(10);
        if (quality == "*")
            return true;
        if (quality.Length != sequence.Length)
        {
            _env.Context.Error($"SAM quality length mismatch '{buffer.Name}' '{name}' expected: {Invariant(sequence.Length)} found: {Invariant(quality.Length)} '{sequence}' '{quality}'");
            return false;
        }

        for (int i = 0; i < quality.Length; i++)
        {
            int value = quality[i] > 127 ? quality[i] - 256 : quality[i];        // the characters of the file are signed
            if (value < 33)
                _env.Context.Warn($"SAM '{buffer.Name}' sequence '{name}' quality value {Invariant(i + 1)} '{quality[i]}' too low");
            else if (value > 126)
                _env.Context.Warn($"SAM '{buffer.Name}' sequence '{name}' quality value '{quality[i]}' too high");
        }

        return true;
    }

    private static readonly char[] SamSeparators = ['\t', '\n'];

    private static readonly string[] MafReadTags = ["RS", "RQ", "TN", "DI", "TF", "TT", "SF", "CL", "CR", "SL", "SR", "QL", "QR", "ST", "RT"];

    private bool ReadMaf(EmbossDataBuffer buffer)
    {
        if (_datadone)
            return false;

        static (string Code, string Keyword, string Second) Line(string line)
        {
            var words = Tokens(line, " \n\r\t");
            return (line.Length > 1 ? line[..2] : line, Token(words, 0), Token(words, 1));
        }

        if (_records == 0)
        {
            while (buffer.Read(out string line))
            {
                _records++;
                var (code, keyword, second) = Line(line);
                switch (code)
                {
                    case "\\\\":
                        return true;
                    case "CO":
                        _contigs.Add(second);
                        break;
                    case "NR" or "LC" or "CS" or "CQ" or "CT":
                        if (_contigs.Count == 0)
                            throw Fault("a line of a contig before the contig");
                        break;
                    default:
                        _env.Context.Warn($"unknown MAF contig tag: {keyword} - {line}\n");
                        break;
                }
            }
        }

        bool ok = true, inRead = false;
        int reads = 0;
        while (ok && reads < 1000)
        {
            ok = buffer.Read(out string line);
            if (!ok)
                break;
            var (code, keyword, _) = Line(line);
            _records++;
            if (code == "RD")
            {
                inRead = true;
                reads++;
            }
            else if (code == "AT" || MafReadTags.Contains(code))
            {
                if (!inRead)
                    throw Fault("a line of a read before the read");
                if (code == "AT")
                    return true;
            }
            else if (code is not ("ER" or "LR" or "AO" or "//" or "EC"))
            {
                _env.Context.Warn($"unknown MAF read tag: {keyword} - {line}\n");
            }
        }

        if (!ok)
        {
            _datadone = true;
            buffer.Clear(0);
        }

        return true;
    }

    private bool ReadBam(EmbossDataBuffer buffer)
    {
        if (_datadone)
            return false;
        if (_records > 0)
        {
            // one call reads one alignment until the file ends; nothing is reported
            _datadone = true;
            buffer.End();
            return true;
        }

        string file = buffer.FileText;
        if (file.Length < 28)
            return false;                                                        // the end of file marker cannot be looked for
        var bgzf = new Bgzf(file, _env.Context);
        if (bgzf.Read(4) is not { } magic || magic.Length < 4 || magic[0] != 'B' || magic[1] != 'A' || magic[2] != 'M' || magic[3] != 1)
            return false;
        byte[]? size = bgzf.Read(4);
        if (size is not { Length: 4 })
        {
            _env.Context.Error("seqReadBam failed to read reference length");
            throw Fault("the length of the header text is not read");
        }

        uint length = BitConverter.ToUInt32(size);
        if (length > 1 << 26)
            throw Fault("the header text is longer than the file");
        string text = Encoding.Latin1.GetString(bgzf.Read((int)length) ?? []);
        foreach (string headerLine in text.Split('\0')[0].Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            if (SamHeaderLine(headerLine.TrimEnd('\r'), validateResult: true) is null)
                break;
        }

        byte[] targets = bgzf.Read(4) ?? [];
        uint count = targets.Length == 4 ? BitConverter.ToUInt32(targets) : 0;
        if (count > 1 << 20)
            throw Fault("more reference sequences than the file holds");
        for (uint i = 0; i < count; i++)
        {
            byte[] bytes = bgzf.Read(4) ?? [];
            uint nameLength = bytes.Length == 4 ? BitConverter.ToUInt32(bytes) : 0;
            if (nameLength > 1 << 20)
                throw Fault("a reference name longer than the file");
            byte[] name = bgzf.Read((int)nameLength) ?? [];
            bgzf.Read(4);
            _contigs.Add(Encoding.Latin1.GetString(name).Split('\0')[0]);
        }

        _records++;
        return true;
    }

    /// <summary>The blocks of a BGZF file as <c>bamReadBlock</c> reads them from its start.</summary>
    private sealed class Bgzf(string file, EmbossFeatureReadContext context)
    {
        private int _pos;
        private byte[] _block = [];
        private int _offset;

        private byte Byte(int i) => (byte)file[i];

        private bool Load()
        {
            int left = file.Length - _pos;
            _block = [];
            _offset = 0;
            if (left <= 0)
                return true;
            if (left < 18)
            {
                _pos = file.Length;
                return Report("read failed");
            }

            int start = _pos;
            _pos += 18;
            bool header = Byte(start) == 31 && Byte(start + 1) == 139 && Byte(start + 2) == 8 && (Byte(start + 3) & 4) != 0
                && (Byte(start + 10) | (Byte(start + 11) << 8)) == 6 && Byte(start + 12) == 'B' && Byte(start + 13) == 'C' && (Byte(start + 14) | (Byte(start + 15) << 8)) == 2;
            if (!header)
                return false;
            int size = (Byte(start + 16) | (Byte(start + 17) << 8)) + 1;
            if (size < 26 || start + size > file.Length)
            {
                _pos = file.Length;
                return Report("read failed");
            }

            _pos = start + size;
            var data = new byte[size - 18];
            for (int i = 0; i < data.Length; i++)
                data[i] = Byte(start + 18 + i);
            try
            {
                using var inflate = new DeflateStream(new MemoryStream(data, 0, data.Length - 8), CompressionMode.Decompress);
                using var output = new MemoryStream();
                inflate.CopyTo(output);
                _block = output.ToArray();
            }
            catch (InvalidDataException)
            {
                return Report("inflate failed");
            }

            return true;
        }

        private bool Report(string message)
        {
            context.Warn($"++bamReportError '{message}'");
            return false;
        }

        /// <summary><c>ajSeqBamBgzfRead</c>: up to <paramref name="length"/> bytes; null when a block cannot be read.</summary>
        public byte[]? Read(int length)
        {
            var result = new List<byte>();
            while (result.Count < length)
            {
                if (_offset >= _block.Length)
                {
                    if (!Load())
                        return null;
                    if (_block.Length == 0)
                        break;
                }

                int take = Math.Min(length - result.Count, _block.Length - _offset);
                result.AddRange(_block.AsSpan(_offset, take));
                _offset += take;
            }

            return [.. result];
        }
    }

    // ---- url (urlinRead) ----------------------------------------------------------------------------------------------

    private bool UrlRead()
    {
        // without an entry of the data resource catalogue the library calls the access method of the query: the one of a url database (urlonly) finds
        // no entry and fails; a file or a database read as text has none
        if (_queryResource is null && Textin.Query.Method == "urlonly")
            return false;
        var resource = _queryResource ?? throw Fault("a url read without a catalogue entry has no access method");
        string types = IdentifierTypes;
        if (Swiss || Embl)
        {
            foreach (var link in resource.Xref)
            {
                if (Swiss && link.Source.StartsWith("SP_", StringComparison.Ordinal))
                    types = CutBraces(link.Term);
                if (Embl && link.Source.StartsWith("EMBL_", StringComparison.Ordinal))
                    types = CutBraces(link.Term);
            }
        }

        if (types.Length > 0)
            types = CutBraces(types);
        string identifiers = Textin.Query.Fields.LastOrDefault(f => f.Field == "id")?.Wildquery ?? "";
        int count = 1 + identifiers.Count(c => c == ';');
        bool any = resource.Query.Any(q => 1 + q.Term.Count(c => c == ';') == count && q.Format == "HTML"
            && (types.Length == 0 || (q.Term.StartsWith(types, StringComparison.Ordinal) && (q.Term == types || CutBraces(q.Term) == types))));
        if (!any)
            return false;
        Entry = new EmbossDataEntry { Id = identifiers };
        return true;
    }

    // ajStrCutBraces: a trailing "{...}" and the blanks before it
    private static string CutBraces(string text)
    {
        int length = text.Length;
        bool inside = false, skip = false;
        for (int i = text.Length - 1; i >= 0; i--)
        {
            if (!EmbossSeqFeatureTable.IsCSpace(text[i]))
            {
                if (!inside)
                {
                    if (text[i] != '}')
                        break;
                    inside = true;
                }
                else if (text[i] == '{')
                {
                    skip = true;
                    inside = false;
                    length = i;
                }
            }
            else if (skip)
            {
                length = i;
            }
        }

        return text[..length];
    }
}
