// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2325, S1172
using System.IO.Compression;
using System.Reflection;
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>A term of a resource (<c>AjPResterm</c>): the identifier and the name of an EDAM or taxonomy term.</summary>
public sealed record EmbossResTerm(string Id, string Name);

/// <summary>A query line of a resource (<c>AjPResquery</c>, the <c>Query</c> line of <c>DRCAT.dat</c>): the datatype, the format, the EDAM term of the format, the identifier terms and the URL with <c>%s</c>.</summary>
public sealed record EmbossResQuery(string Datatype, string Format, string FormatTerm, string Term, string Url);

/// <summary>A cross-reference of a resource (<c>AjPReslink</c>).</summary>
public sealed record EmbossResLink(string Source, string Term);

/// <summary>
/// An entry of the data resource catalogue (<c>AjPResource</c> of <c>ajresource.c</c>, read from <c>DRCAT.dat</c> by <c>resourceinReadDrcat</c> of <c>ajresourceread.c</c>; B09 WP67, F309): the fields the reader keeps and
/// <see cref="Write"/> writes the entry as <c>resourceoutWriteDrcat</c> does. A value <c>None</c> is not stored.
/// </summary>
public sealed class EmbossResource
{
    public string Id = "", Acc = "", Name = "", Desc = "", Url = "", Urllink = "", Urlrest = "", Urlsoap = "";
    public readonly List<string> Idalt = [], Cat = [], Example = [];
    public readonly List<EmbossResTerm> Taxon = [], Edamdat = [], Edamfmt = [], Edamid = [], Edamtpc = [];
    public readonly List<EmbossResLink> Xref = [];
    public readonly List<EmbossResQuery> Query = [];

    /// <summary><c>resourceoutWriteDrcat</c>: every field the reader keeps, a blank line after the entry.</summary>
    public string Write()
    {
        var sb = new StringBuilder();
        sb.Append("ID      ").Append(Id).Append('\n');
        foreach (string a in Idalt)
            sb.Append("IDalt   ").Append(a).Append('\n');
        if (Acc.Length > 0)
            sb.Append("Acc     ").Append(Acc).Append('\n');
        sb.Append("Name    ").Append(Name).Append('\n');
        sb.Append("Desc    ").Append(Desc).Append('\n');
        if (Url.Length > 0)
            sb.Append("URL     ").Append(Url).Append('\n');
        if (Urllink.Length > 0)
            sb.Append("URLlink ").Append(Urllink).Append('\n');
        if (Urlrest.Length > 0)
            sb.Append("URLrest ").Append(Urlrest).Append('\n');
        if (Urlsoap.Length > 0)
            sb.Append("URLsoap ").Append(Urlsoap).Append('\n');
        foreach (string c in Cat)
            sb.Append("Cat     ").Append(c).Append('\n');
        Terms(sb, "Taxon   ", Taxon);
        Terms(sb, "EDAMtpc ", Edamtpc);
        Terms(sb, "EDAMdat ", Edamdat);
        Terms(sb, "EDAMid  ", Edamid);
        Terms(sb, "EDAMfmt ", Edamfmt);
        foreach (var x in Xref)
            sb.Append("Xref    ").Append(x.Source).Append(" | ").Append(x.Term).Append('\n');
        foreach (var q in Query)
            sb.Append("Query    ").Append(q.Datatype).Append(" | ").Append(q.Format).Append(" | ").Append(q.Term).Append(" | ").Append(q.Url).Append('\n');
        foreach (string e in Example)
            sb.Append("Example ").Append(e).Append('\n');
        sb.Append('\n');
        return sb.ToString();

        static void Terms(StringBuilder sb, string tag, List<EmbossResTerm> terms)
        {
            foreach (var t in terms)
                sb.Append(tag).Append(t.Id).Append(" | ").Append(t.Name).Append('\n');
        }
    }
}

/// <summary>The data resource catalogue of the EMBOSS 6.6.0 installation (<c>DRCAT.dat</c> of the data directory), read as <c>ajResourceinNewDrcat</c> reads it through the index of the <c>drcat</c> database (fields <c>id</c> and <c>acc</c>, the identifier and the alternative identifiers).</summary>
public static class EmbossDrcat
{
    private static readonly Lazy<IReadOnlyList<EmbossResource>> LazyAll = new(Load);
    private static readonly Lazy<Dictionary<string, EmbossResource>> LazyIndex = new(BuildIndex);

    /// <summary>Every entry in the order of the file.</summary>
    public static IReadOnlyList<EmbossResource> All => LazyAll.Value;

    /// <summary>The entry whose identifier or alternative identifier is <paramref name="name"/> (the index keys are lower case).</summary>
    public static EmbossResource? Lookup(string name) => LazyIndex.Value.GetValueOrDefault(name.ToLowerInvariant());

    /// <summary>The text of an embedded data file (gzip).</summary>
    internal static string ReadResource(string name) => ResourceCache.GetOrAdd(name, ReadResourceUncached);

    private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, string> ResourceCache = new(StringComparer.Ordinal);

    private static string ReadResourceUncached(string name)
    {
        using var s = typeof(EmbossDrcat).Assembly.GetManifestResourceStream("Seqeron.Genomics.Emboss.SequenceFormats.Data." + name) ?? throw new InvalidOperationException($"Embedded data '{name}' not found.");
        using var gz = new GZipStream(s, CompressionMode.Decompress);
        using var r = new StreamReader(gz, Encoding.Latin1);
        return r.ReadToEnd();
    }

    private static Dictionary<string, EmbossResource> BuildIndex()
    {
        var index = new Dictionary<string, EmbossResource>(StringComparer.Ordinal);
        foreach (var e in All)
        {
            index.TryAdd(e.Id.ToLowerInvariant(), e);
            foreach (string a in e.Idalt)
                index.TryAdd(a.ToLowerInvariant(), e);
        }

        return index;
    }

    private static IReadOnlyList<EmbossResource> Load() => Parse(ReadResource("DRCAT.dat.gz"));

    /// <summary><c>resourceinReadDrcat</c> over a whole file: a record starts at a line that begins with <c>ID      </c> and ends at the first line that is empty or at the next <c>ID</c> line.</summary>
    internal static IReadOnlyList<EmbossResource> Parse(string text)
    {
        var all = new List<EmbossResource>();
        var buffer = new EmbossDataBuffer([("", new EmbossLineFile(text))]);
        while (ReadRecord(buffer) is { } record)
            all.Add(record);
        return all;
    }

    /// <summary><c>resourceinReadDrcat</c>: the next record of the file; null when no line that begins with <c>ID      </c> is left.</summary>
    internal static EmbossResource? ReadRecord(EmbossDataBuffer buffer)
    {
        bool ok = buffer.Read(out string line);
        while (ok && !line.StartsWith("ID      ", StringComparison.Ordinal))
            ok = buffer.Read(out line);
        if (!ok)
            return null;
        buffer.Clear(1);
        ok = buffer.Read(out line);
        string name = "", rest = "";
        ExtractFirst(line, ref name, ref rest);
        var record = new EmbossResource { Id = rest = TrimWhite(rest) };
        if (ok)
            ok = buffer.Read(out line);
        int count = 0;
        while (ok && line.Length > 1)                                       // the line with its end of line: only an empty one ends the record
        {
            count++;
            ExtractFirst(line, ref name, ref rest);
            rest = TrimWhite(rest);
            if (count > 1 && name == "ID")
                break;
            if (rest != "None")
                Field(record, name, rest);
            ok = buffer.Read(out line);
        }

        buffer.Clear(ok ? 1 : 0);
        return record;
    }

    // ajStrExtractFirst: the word at the start of the line and what follows the white space behind it; a line that starts with white space leaves both as they were (the library then takes the last field once more)
    private static void ExtractFirst(string line, ref string word, ref string rest)
    {
        if (line.Length == 0 || EmbossSeqFeatureTable.IsCSpace(line[0]))
            return;
        int end = 0;
        while (end < line.Length && !EmbossSeqFeatureTable.IsCSpace(line[end]))
            end++;
        int next = end;
        while (next < line.Length && EmbossSeqFeatureTable.IsCSpace(line[next]))
            next++;
        word = line[..end];
        rest = line[next..];
    }

    // ajStrTrimWhite
    private static string TrimWhite(string text) => text.Trim('\t', ' ', '\n', '\r');

    private static void Field(EmbossResource record, string name, string rest)
    {
        switch (name)
        {
            case "IDalt": record.Idalt.Add(rest); break;
            case "Acc": record.Acc = rest; break;
            case "Name": record.Name = rest; break;
            case "Desc": record.Desc = rest; break;
            case "URL": record.Url = rest; break;
            case "URLlink": record.Urllink = rest; break;
            case "URLrest": record.Urlrest = rest; break;
            case "URLsoap": record.Urlsoap = rest; break;
            case "Cat":
                for (var parts = new StrTok(rest, ";"); parts.Next(out string category);)
                    record.Cat.Add(EmbossLabelledMatrix.RemoveWhiteExcess(category));
                break;
            case "EDAMtpc": record.Edamtpc.Add(Term(rest)); break;
            case "EDAMdat": record.Edamdat.Add(Term(rest)); break;
            case "EDAMid": record.Edamid.Add(Term(rest)); break;
            case "EDAMfmt": record.Edamfmt.Add(Term(rest)); break;
            case "Taxon": record.Taxon.Add(Term(rest)); break;
            case "Xref":
            {
                var link = Term(rest);
                record.Xref.Add(new EmbossResLink(link.Id, link.Name));
                break;
            }

            case "Query":
            {
                var parts = new StrTok(rest, "|");
                string datatype = Word(parts), format = Word(parts), formatTerm = "";
                foreach (var f in record.Edamfmt)
                {
                    if (f.Name == format)
                        formatTerm = f.Id;
                }

                string term = Word(parts);
                parts.Rest(out string url);
                record.Query.Add(new EmbossResQuery(datatype, format, formatTerm, term, EmbossLabelledMatrix.RemoveWhiteExcess(url)));
                break;
            }

            case "Example": record.Example.Add(rest); break;
        }
    }

    // ajStrTokenNextParse and ajStrRemoveWhiteExcess
    private static string Word(StrTok parts)
    {
        parts.Next(out string word);
        return EmbossLabelledMatrix.RemoveWhiteExcess(word);
    }

    // the first part up to '|' and the rest behind the bars
    private static EmbossResTerm Term(string rest)
    {
        var parts = new StrTok(rest, "|");
        string id = Word(parts);
        parts.Rest(out string name);
        return new EmbossResTerm(id, EmbossLabelledMatrix.RemoveWhiteExcess(name));
    }
}
