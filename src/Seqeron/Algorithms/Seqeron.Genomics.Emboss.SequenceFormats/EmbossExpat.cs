// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Text;
using System.Text.RegularExpressions;
using System.Xml;

/// <summary>
/// Whether the XML parser of the XML reader of EMBOSS 6.6.0 accepts a text (<c>ajDomReadFilebuffText</c>: <c>XML_ParserCreate(NULL)</c> of expat, no handler for unknown encodings or external entities).
/// Only success and failure are observable: a failed parse prints nothing. Checked against expat 2.6.1 (B09 WP112y2).
/// </summary>
internal static partial class EmbossExpat
{
    // XMLDecl as expat checks it: any version of its characters, the encoding name, standalone yes or no
    [GeneratedRegex("""^<\?xml[ \t\r\n]+version[ \t\r\n]*=[ \t\r\n]*(?:"[A-Za-z0-9_.-]*"|'[A-Za-z0-9_.-]*')(?:[ \t\r\n]+encoding[ \t\r\n]*=[ \t\r\n]*(?:"(?<enc>[A-Za-z][A-Za-z0-9._-]*)"|'(?<enc>[A-Za-z][A-Za-z0-9._-]*)'))?(?:[ \t\r\n]+standalone[ \t\r\n]*=[ \t\r\n]*(?:"(?<sa>yes|no)"|'(?<sa>yes|no)'))?[ \t\r\n]*\?>""", RegexOptions.CultureInvariant)]
    private static partial Regex Declaration();

    [GeneratedRegex("""&([^#;&<>"' \t\r\n%]+);""", RegexOptions.CultureInvariant)]
    private static partial Regex Reference();

    // the prolog up to the document type declaration: white space, comments and processing instructions
    [GeneratedRegex("""^(?:[ \t\r\n]+|<!--(?:(?!--).)*-->|<\?(?:(?!\?>).)*\?>)*<!DOCTYPE[ \t\r\n]+[^ \t\r\n\[>]+(?<external>[ \t\r\n]+(?:SYSTEM[ \t\r\n]+(?:"[^"]*"|'[^']*')|PUBLIC[ \t\r\n]+(?:"[^"]*"|'[^']*')[ \t\r\n]+(?:"[^"]*"|'[^']*')))?[ \t\r\n]*""", RegexOptions.CultureInvariant | RegexOptions.Singleline)]
    private static partial Regex Doctype();

    // one piece of an internal subset: white space, a reference of a parameter entity (its name is checked), a comment, a processing instruction, a declaration (its literals may hold '>')
    [GeneratedRegex("""\G(?:%(?<pe>[^ \t\r\n;%"'<>\]]+);|[ \t\r\n]+|<!--(?:(?!--).)*-->|<\?(?:(?!\?>).)*\?>|<!(?!--)(?:"[^"]*"|'[^']*'|[^"'<>])*>)""", RegexOptions.CultureInvariant | RegexOptions.Singleline)]
    private static partial Regex SubsetPiece();

    // the system literal of an external identifier in a declaration of an entity or a notation: the parser takes any text, so it is replaced by one the .NET reader takes too
    [GeneratedRegex("""^(?<head><!(?:ENTITY|NOTATION)[ \t\r\n]+(?:%[ \t\r\n]+)?[^ \t\r\n"']+[ \t\r\n]+(?:SYSTEM[ \t\r\n]+|PUBLIC[ \t\r\n]+(?:"[^"]*"|'[^']*')[ \t\r\n]+))(?:"[^"]*"|'[^']*')""", RegexOptions.CultureInvariant)]
    private static partial Regex SystemLiteral();

    [GeneratedRegex("""^(<!ENTITY[ \t\r\n]+)[^ \t\r\n%"']+""", RegexOptions.CultureInvariant)]
    private static partial Regex EntityName();

    // the document type declaration made readable for the .NET reader; null when the internal subset is not one. The system literals are replaced. A document with an external subset or a reference of a parameter
    // entity that is not standalone: expat (no parameter entity parsing) skips a reference to an entity that was not read - the references of the parameter entities are taken off the internal subset and every
    // entity the document refers to gets an empty declaration behind those of the subset (the first declaration of a name counts)
    private static string? Prepared(string text, bool standalone)
    {
        var doctype = Doctype().Match(text);
        if (!doctype.Success)
            return text;
        int at = doctype.Index + doctype.Length;
        bool subset = at < text.Length && text[at] == '[', parameters = false;
        var internalSubset = new StringBuilder();
        int end = at;
        if (subset)
        {
            for (end = at + 1; SubsetPiece().Match(text, end) is { Success: true, Length: > 0 } piece; end += piece.Length)
            {
                if (piece.Groups["pe"].Success && !IsName(piece.Groups["pe"].Value))
                    return null;
                if (piece.Groups["pe"].Success)
                {
                    parameters = true;
                    internalSubset.Append(' ');
                    continue;
                }

                string declaration = SystemLiteral().Replace(piece.Value, "${head}\"x\"");
                // expat does not take the declarations of entities behind a reference of a parameter entity it did not read: each keeps its syntax under a name nothing refers to
                if (parameters && !standalone)
                    declaration = EntityName().Replace(declaration, m => $"{m.Groups[1].Value}unread.{end.ToString(System.Globalization.CultureInfo.InvariantCulture)}");
                internalSubset.Append(declaration);
            }

            if (end >= text.Length || text[end] != ']')
                return null;
        }

        var external = doctype.Groups["external"];
        string head = text[..at];
        if (external.Success)
        {
            int quote = external.Index + external.Value.LastIndexOf(external.Value[^1]);
            int open = text.LastIndexOf(external.Value[^1], quote - 1);
            head = string.Concat(text.AsSpan(0, open), "\"x\"", text.AsSpan(quote + 1, at - quote - 1));
        }

        bool skips = !standalone && (parameters || external.Success);
        string declarations = !skips ? "" : string.Concat(Reference().Matches(text).Select(m => m.Groups[1].Value).Distinct(StringComparer.Ordinal)
            .Where(n => n is not ("lt" or "gt" or "amp" or "apos" or "quot") && IsName(n)).Select(n => $"<!ENTITY {n} \"\">"));
        if (!subset && !skips)
            return head + text[at..];
        return $"{head}[{internalSubset}{declarations}]{text[(subset ? end + 1 : at)..]}";
    }

    /// <summary>True when expat parses the whole text; <paramref name="bytes"/> is the file, one character per byte.</summary>
    public static bool Accepts(string bytes) => FailureLine(bytes) == 0;

    /// <summary>
    /// The line (from 1) of the text at which a parser that is given one line at a time stops with an error; 0 when the text is accepted. A text that only ends too soon fails at its last line.
    /// </summary>
    public static int FailureLine(string bytes)
    {
        var lines = EmbossSeqin.SplitLines(bytes);
        int all = Math.Max(lines.Count, 1);
        string? text = Decode(bytes, out bool standalone);
        if (text is null)
        {
            // bytes that are no UTF-8 fail on their own line
            var strict = new UTF8Encoding(false, true);
            for (int i = 0; i < lines.Count; i++)
            {
                try
                {
                    strict.GetCharCount(Encoding.Latin1.GetBytes(lines[i]));
                }
                catch (DecoderFallbackException)
                {
                    return i + 1;
                }
            }

            return 1;                                                   // the declaration names an encoding the parser does not have
        }

        int bad = Invalid(text);
        if (bad >= 0)
        {
            int badLine = 1 + text.AsSpan(0, bad).Count('\n');
            int before = Parse(text[..(text.LastIndexOf('\n', bad) + 1)], standalone);
            return before == 0 ? badLine : Math.Min(before, badLine);
        }

        return Math.Min(Parse(text, standalone), all);
    }

    /// <summary>
    /// True when a parser that has been given these lines, and is told that more follow, has stopped with an error: the error stays where it is whatever follows (a document that is only unfinished fails later once something follows).
    /// </summary>
    public static bool RejectsBeginning(string bytes)
    {
        int line = FailureLine(bytes);
        return line != 0 && FailureLine(bytes + "<z/>\n") == line;
    }

    // the decoded text parsed whole: 0, or the line of the error (int.MaxValue when the document type cannot be read)
    private static int Parse(string decoded, bool standalone)
    {
        string? text = Prepared(decoded, standalone);
        if (text is null)
            return int.MaxValue;
        try
        {
            // the document type is read as expat reads it; the resolver serves nothing, so no file or address is ever opened
#pragma warning disable S2755
            using var reader = new XmlTextReader(new StringReader(text))
            {
                Namespaces = false,
                DtdProcessing = DtdProcessing.Parse,
                XmlResolver = new NothingExternal(),
                EntityHandling = EntityHandling.ExpandEntities,
                Normalization = true,
            };
#pragma warning restore S2755
            while (reader.Read())
            {
                // the values of the attributes are expanded (and so checked) when they are read
                for (int i = 0; i < reader.AttributeCount; i++)
                    reader.GetAttribute(i);
            }

            return 0;
        }
        catch (XmlException e)
        {
            return Math.Max(e.LineNumber, 1);
        }
    }

    // expat refuses a character that is none of XML anywhere in the document: the position of the first, -1 without one
    private static int Invalid(string text)
    {
        int i = 0;
        while (i < text.Length)
        {
            if (char.IsHighSurrogate(text[i]) && i + 1 < text.Length && char.IsLowSurrogate(text[i + 1]))
                i += 2;
            else if (XmlConvert.IsXmlChar(text[i]))
                i++;
            else
                return i;
        }

        return -1;
    }

    private static bool IsName(string name)
        => (XmlConvert.IsStartNCNameChar(name[0]) || name[0] == ':') && name.All(c => XmlConvert.IsNCNameChar(c) || c == ':');

    // the encoding as expat finds it (byte order mark, the bytes of '<', the declaration) and the declaration taken off; null when the text cannot be decoded
    private static string? Decode(string bytes, out bool standalone)
    {
        standalone = false;
        byte[] raw = Encoding.Latin1.GetBytes(bytes);
        Encoding encoding = new UTF8Encoding(false, true);
        int skip = 0;
        bool wide = false, mark = false;
        if (raw.Length >= 3 && raw[0] == 0xEF && raw[1] == 0xBB && raw[2] == 0xBF)
        {
            (skip, mark) = (3, true);
        }
        else if (raw.Length >= 2 && ((raw[0] == 0xFE && raw[1] == 0xFF) || (raw[0] == 0 && raw[1] == '<')))
        {
            (encoding, skip, wide) = (new UnicodeEncoding(true, false, true), raw[0] == 0 ? 0 : 2, true);
        }
        else if (raw.Length >= 2 && ((raw[0] == 0xFF && raw[1] == 0xFE) || (raw[0] == '<' && raw[1] == 0)))
        {
            (encoding, skip, wide) = (new UnicodeEncoding(false, false, true), raw[0] == '<' ? 0 : 2, true);
        }

        if (!wide)
        {
            var first = Declaration().Match(Encoding.Latin1.GetString(raw, skip, raw.Length - skip));
            string name = first.Success ? first.Groups["enc"].Value.ToUpperInvariant() : "";
            switch (name)
            {
                case "" or "UTF-8":
                    break;
                case "ISO-8859-1" when !mark:
                    encoding = Encoding.Latin1;
                    break;
                case "US-ASCII" when !mark:
                    encoding = Encoding.GetEncoding("us-ascii", EncoderFallback.ExceptionFallback, DecoderFallback.ExceptionFallback);
                    break;
                default:
                    return null;
            }
        }

        string text;
        try
        {
            if (wide && (raw.Length - skip) % 2 != 0)
                return null;
            text = encoding.GetString(raw, skip, raw.Length - skip);
        }
        catch (DecoderFallbackException)
        {
            return null;
        }

        if (text.Length >= 6 && text.StartsWith("<?xml", StringComparison.Ordinal) && text[5] is ' ' or '\t' or '\r' or '\n')
        {
            var declaration = Declaration().Match(text);
            if (!declaration.Success)
                return null;
            string name = declaration.Groups["enc"].Value.ToUpperInvariant();
            if (wide && name.Length > 0 && !name.StartsWith("UTF-16", StringComparison.Ordinal))
                return null;
            standalone = declaration.Groups["sa"].Value == "yes";
            // what is left of the declaration keeps a later "<?xml" from becoming the first thing of the document
            text = "<!---->" + text[declaration.Length..];
        }

        return text;
    }

    // no external entity is read (expat without a handler): each one is empty
    private sealed class NothingExternal : XmlResolver
    {
        public override object GetEntity(Uri absoluteUri, string? role, Type? ofObjectToReturn) => new MemoryStream();
    }
}
