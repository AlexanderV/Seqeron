// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;
using Seqeron.Genomics.Analysis;

/// <summary>
/// The sequence access method <c>biomart</c> (<c>seqAccessMart</c> of <c>ajseqdb.c</c> with <c>ajmart.c</c>): the attributes and filters of the dataset are asked from the mart service and checked against the query, then the query is sent
/// as XML. This port opens no connection: the replies come from <see cref="EmbossRunEnvironment.ServerReplies"/>. B09 WP113f.
/// </summary>
internal static class EmbossMartAccess
{
    private const string DefaultHost = "www.biomart.org";
    private static readonly char[] White = [' ', '\t', '\n', '\r'];

    // the datasets whose virtual schema is not "default" (dataset_schemas)
    private static readonly Dictionary<string, string> Schemas = new(StringComparer.Ordinal)
    {
        ["dna"] = "dictyMart", ["est"] = "dictyMart", ["gene"] = "dictyMart", ["dictygo"] = "dictyMart", ["COSMIC46"] = "cosmic",
        ["hm27_variation_yri"] = "rel27_NCBI_Build36", ["hm27_variation_tsi"] = "rel27_NCBI_Build36", ["hm27_gene"] = "rel27_NCBI_Build36", ["hm27_variation_chd"] = "rel27_NCBI_Build36",
        ["hm27_variation"] = "rel27_NCBI_Build36", ["hm27_variation_chb"] = "rel27_NCBI_Build36", ["hm27_variation_ceu"] = "rel27_NCBI_Build36", ["hm27_variation_asw"] = "rel27_NCBI_Build36",
        ["hm27_variation_mkk"] = "rel27_NCBI_Build36", ["hm27_variation_lwk"] = "rel27_NCBI_Build36", ["hm27_encode"] = "rel27_NCBI_Build36", ["hm27_variation_jpt"] = "rel27_NCBI_Build36",
        ["hm27_variation_mex"] = "rel27_NCBI_Build36", ["hm27_variation_gih"] = "rel27_NCBI_Build36",
        ["phytozome_structure"] = "zome_mart", ["phytozome"] = "zome_mart", ["phytozome_clusters"] = "zome_mart",
    };

    private sealed class Mart
    {
        public required EmbossQuery Query;
        public required EmbossQueryEnv Env;
        public required EmbossFeatureReadContext Context;
        public required string Host, Path;
        public required int Port;

        // ajHttpRead with the settings of the database
        public EmbossReplyBuffer? Get(string path) => EmbossHttp.Read(Query, Env, Host, Port, path, Context);

        public int NoHeader(EmbossReplyBuffer buffer) => buffer.HtmlNoheader((held, url) => held.Load(EmbossHttp.ReadUrl(url, Env, Context)), Context);
    }

    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.Fields.Count == 0)
            return Failed();

        // the attribute "sequence" is read for a database of a server only (ajNamDbGetDbalias always answers, so the other branch never is taken)
        string dbSequence = "", search;
        if (qry.SvrName.Length > 0)
        {
            string? alias = null;
            if (env.Names!.CachedServerDatabase(qry.DbName, qry.SvrName) is { } found)
            {
                dbSequence = EmbossQueryParse.Attribute(env, found.Database, "sequence") ?? "";
                alias = EmbossQueryParse.Attribute(env, found.Database, "dbalias");
            }

            search = alias is { Length: > 0 } ? alias : qry.DbName;
        }
        else
        {
            var db = env.Names!.Database(qry.DbName) ?? throw new EmbossFatalException($"\n   EMBOSS An error in ajnam.c at line 8344:\n{qry.DbName} is not a known database");
            search = EmbossQueryParse.Attribute(env, db, "dbalias") is { Length: > 0 } alias ? alias : qry.DbName.ToLowerInvariant();
        }

        if (!EmbossTextAccess.QueryUrl(qry, context, out string host, out int port, out string path))
            return Failed();
        var mart = new Mart { Query = qry, Env = env, Context = context, Host = host, Path = path, Port = port };

        string? id = null;
        foreach (var field in qry.Fields)
        {
            if (field.Field == "id")
                id = field.Wildquery;
        }

        if (string.IsNullOrEmpty(id))
            return Failed();
        id = id.ToUpperInvariant();

        string filters = $"{qry.DbIdentifier}=\"{id}\"";
        if (qry.DbFilter.Length > 0)
            filters += "," + qry.DbFilter;
        string attributes = qry.DbIdentifier;
        if (qry.DbReturn.Length > 0)
            attributes += "," + qry.DbReturn;
        attributes += "," + dbSequence;

        var (atts, filts) = Parameters(attributes, filters, context);
        Check(mart, search, atts, filts);

        var xml = new StringBuilder("<?xml version=\"1.0\" encoding=\"UTF-8\"?><!DOCTYPE Query><Query virtualSchemaName = \"default\" formatter = \"TSV\" completionStamp = \"1\" >");
        xml.Append("<Dataset name = \"").Append(search).Append("\" interface = \"default\" >");
        foreach (string filter in filts)
            xml.Append("<Filter name = ").Append(filter).Append("/>");
        foreach (string attribute in atts)
            xml.Append("<Attribute name = \"").Append(attribute).Append("\" />");
        xml.Append("</Dataset></Query>");

        // ajMartSendQuery: ajMartFixMart was called by the check
        string get = $"{mart.Path}?query={Encode(xml.ToString())}";
        var reply = mart.Get(get);
        if (reply is null)
        {
            context.Warn("Query Failed");                       // there is no buffer: the reading finds nothing
        }
        else if (mart.NoHeader(reply) is var code and not 0)
        {
            context.Warn($"ajMartSendQuery: HTTP code {code.ToString(CultureInfo.InvariantCulture)} from '{get}'");
            context.Warn("Query Failed");
        }

        if (!qry.CaseId)
            qry.QryDone = true;
        return new EmbossQueryParse.ReadResult(true, "", "", false) { Lines = reply?.Lines ?? [], LastLine = reply?.Last ?? "" };
    }

    private static EmbossQueryParse.ReadResult Failed() => new(false, null, "", false);

    // ajStrtokQuotR: the next word of the text from `at`; a quoted part does not end the word, a quote without its end ends the reading
    private static bool Token(string text, ref int at, out string token)
    {
        token = "";
        const string delimiters = ",\t\n";
        while (at < text.Length && delimiters.Contains(text[at], StringComparison.Ordinal))
            at++;
        if (at >= text.Length)
            return false;
        int start = at;
        bool quoted = false;
        while (at < text.Length)
        {
            char c = text[at];
            if (c is '"' or '\'')
            {
                at++;
                quoted = true;
                while (at < text.Length && text[at] != c)
                    at++;
                if (at < text.Length)
                {
                    at++;
                    quoted = false;
                }

                continue;
            }

            if (delimiters.Contains(c, StringComparison.Ordinal))
                break;
            at++;
        }

        if (at >= text.Length && quoted)
            return false;
        token = text[start..at];
        return true;
    }

    // ajMartParseParameters: the attributes and the filters as the query writes them
    private static (List<string> Attributes, List<string> Filters) Parameters(string attributes, string filters, EmbossFeatureReadContext context)
    {
        var atts = new List<string>();
        var filts = new List<string>();
        for (int at = 0; Token(attributes, ref at, out string word);)
            atts.Add(word.Trim(White));
        if (atts.Count == 0)
        {
            context.Warn($"ajMartParseParameters: No parseable attributes given [{attributes}]");
            return (atts, filts);
        }

        for (int at = 0; Token(filters, ref at, out string word);)
        {
            string filter = word.Trim(White);
            if (filter.StartsWith('!'))
            {
                int equals = filter.IndexOf('=', StringComparison.Ordinal);
                if (equals >= 0)
                {
                    if (equals == 1)
                    {
                        context.Warn($"ajMartParseParameters: Illegal filter [{filter}]");
                        break;
                    }

                    context.Warn($"ajMartParseParameters: Illegal assignment for negated boolean filter [{filter}]\nStripping assignment and adding boolean");
                    filts.Add($"\"{filter[1..equals]}\" excluded = \"1\"");
                }
                else
                {
                    if (filter.Length < 2)
                    {
                        context.Warn($"ajMartParseParameters: Illegal filter [{filter}]");
                        break;
                    }

                    filts.Add($"\"{filter[1..]}\" excluded = \"1\"");
                }

                continue;
            }

            int assign = filter.IndexOf('=', StringComparison.Ordinal);
            if (assign >= 0)
            {
                if (assign == 0)
                {
                    context.Warn($"ajMartParseParameters: Illegal filter [{filter}]");
                    break;
                }

                int value = assign;
                while (value < filter.Length && filter[value] == '=')
                    value++;
                filts.Add($"\"{filter[..assign]}\" value = \"{filter[value..].Trim('"', '\'')}\"");
                continue;
            }

            filts.Add($"\"{filter}\" excluded = \"0\"");
        }

        return (atts, filts);
    }

    // ajMartCheckQinfo: the attributes and the filters of the dataset are asked for and the words of the query looked up in them; the query is sent whatever the check finds
    private static void Check(Mart mart, string dataset, List<string> attributes, List<string> filters)
    {
        var context = mart.Context;
        if (mart.Host.Length == 0)
            mart.Host = DefaultHost;
        if (mart.Port == 0)
            mart.Port = 80;

        var reply = Ask(mart, "attributes", dataset, "ajMartGetAttributes");
        if (reply is null)
        {
            context.Warn($"ajMartCheckQinfo: Cannot retrieve attributes for dataset {dataset}");
            return;
        }

        var known = Attributes(reply, context, out bool broken);
        for (int i = 0; i < attributes.Count; i++)
        {
            if (broken && known.Count > 0)
                throw new InvalidOperationException("The reference program dies by a fault: a line of the attributes of the dataset has too few fields, and it looks an attribute up in the list it has not made.");
            if (!known.Contains(attributes[i]))
            {
                context.Warn($"ajMartCheckQinfo: Attribute {attributes[i]} not in dataset {dataset}");
                Rotate(attributes, i + 1);
                return;
            }
        }

        reply = Ask(mart, "filters", dataset, "ajMartGetFilters");
        if (reply is null)
        {
            context.Warn($"ajMartCheckQinfo: Cannot retrieve filters for dataset {dataset}");
            return;
        }

        var names = Filters(reply, context, out broken);
        for (int i = 0; i < filters.Count; i++)
        {
            // ajFmtScanS "%S": the first word, without the quotes, blanks and line ends around it
            string filter = filters[i];
            string name = filter.Split([' ', '\t', '\n', '\r', '\f', '\v'], StringSplitOptions.RemoveEmptyEntries) is [var first, ..] ? first.Trim('"', '\n', ' ') : "";
            if (broken && names.Count > 0)
                throw new InvalidOperationException("The reference program dies by a fault: a line of the filters of the dataset has too few fields, and it looks a filter up in the list it has not made.");
            if (!names.Contains(name))
            {
                context.Warn($"ajMartCheckQinfo: Filter {name} not in dataset {dataset}");
                Rotate(filters, i + 1);
                return;
            }
        }
    }

    // the lists of the query are turned as they are looked through (each word popped and appended): a check that stops leaves them turned
    private static void Rotate(List<string> words, int by)
    {
        var turned = words.Skip(by).Concat(words.Take(by)).ToList();
        words.Clear();
        words.AddRange(turned);
    }

    // ajMartGetAttributes / ajMartGetFilters: the reply without its header; null when it cannot be read
    private static EmbossReplyBuffer? Ask(Mart mart, string type, string dataset, string function)
    {
        string schema = Schemas.GetValueOrDefault(dataset, "default");
        string get = $"{mart.Path}?type={type}&dataset={dataset}&virtualSchema={schema}";
        var buffer = mart.Get(get);
        if (buffer is null)
            return null;
        int code = mart.NoHeader(buffer);
        if (code != 0)
        {
            mart.Context.Warn($"{function}: HTTP code {code.ToString(CultureInfo.InvariantCulture)} from '{get}'");
            return null;
        }

        // martBuffIsXML: one of the first five lines holds "/>"
        for (int i = 0; i < 5 && buffer.ReadLine() is { } line; i++)
        {
            if (line.Contains("/>", StringComparison.Ordinal))
                throw new EmbossFatalException($"\n   EMBOSS An error in ajmart.c at line {(type == "attributes" ? "2144" : "2580")}:\nLooks like the new Biomart XML format for {type} has just been implemented. New function needed");
        }

        buffer.Reset();
        return buffer;
    }

    // martTabToToken: the field that starts at `at` and ends at a tab or line end; false when the line has ended before it
    private static bool Field(string line, ref int at, out string field)
    {
        field = "";
        if (at < 0 || at >= line.Length)
        {
            at = -1;
            return false;
        }

        int end = at;
        while (end < line.Length && line[end] != '\t' && line[end] != '\n')
            end++;
        field = line[at..end];
        at = end < line.Length ? end + 1 : end;
        return true;
    }

    // martParseTabbedAttributes: the names of the lines of at least ten characters, sorted (the length of the name, then the name) and made unique; `broken`: a line with fewer than seven fields, the list is not made
    private static HashSet<string> Attributes(EmbossReplyBuffer buffer, EmbossFeatureReadContext context, out bool broken)
    {
        var lines = new List<string>();
        while (buffer.ReadLine() is { } line)
        {
            if (line.Length >= 10)
                lines.Add(line);
        }

        lines.Reverse();                                            // ajListPush: every line in front
        if (lines.Count > 1 && !lines.Exists(l => l.Contains('\t', StringComparison.Ordinal)) && lines.Distinct(StringComparer.Ordinal).Skip(1).Any())
            throw new InvalidOperationException("The reference program orders lines of attributes that have no tab by their addresses in memory: the message it prints is not defined.");
        // a line with no tab compares by the address of its text: it comes behind the others
        var sorted = lines.OrderBy(l => Name(l) < 0 ? int.MaxValue : Name(l)).ThenBy(l => Name(l) < 0 ? "" : l[..Name(l)], StringComparer.Ordinal).ToList();
        var names = new HashSet<string>(StringComparer.Ordinal);
        broken = false;
        string? previous = null;
        foreach (string line in sorted)
        {
            string? key = Name(line) < 0 ? null : line[..Name(line)];
            if (key is not null && key == previous)
                continue;
            previous = key;
            int at = 0;
            Field(line, ref at, out string name);
            if (!Field(line, ref at, out _))
            {
                context.Warn($"martParseTabbedAttributes: missing tab field (2)\n{line}");
                broken = true;
                break;
            }

            for (int k = 2; k < 7; k++)
            {
                if (!Field(line, ref at, out _))
                    broken = true;
            }

            names.Add(name);
        }

        return names;

        static int Name(string line) => line.IndexOf('\t', StringComparison.Ordinal);
    }

    // martParseTabbedFilters: the lines of at least ten characters in turn, nine fields each
    private static HashSet<string> Filters(EmbossReplyBuffer buffer, EmbossFeatureReadContext context, out bool broken)
    {
        var names = new HashSet<string>(StringComparer.Ordinal);
        broken = false;
        while (!broken && buffer.ReadLine() is { } line)
        {
            if (line.Length < 10)
                continue;
            int at = 0;
            Field(line, ref at, out string name);
            if (!Field(line, ref at, out _))
            {
                context.Warn($"martParseTabbedFilters: missing tab field (2)\n{line}");
                broken = true;
                break;
            }

            for (int k = 2; k < 9 && !broken; k++)
                broken = !Field(line, ref at, out _);
            if (!broken)
                names.Add(name);
        }

        return names;
    }

    // martHttpEncode: letters, digits and "$&+,/:;=?@_-." as they are, every other byte as "%" and its value in hexadecimal, two places wide (the byte is a signed char)
    private static string Encode(string text)
    {
        var sb = new StringBuilder(text.Length * 3);
        foreach (char c in text)
        {
            if (char.IsAsciiLetterOrDigit(c) || "$&+,/:;=?@_-.".Contains(c, StringComparison.Ordinal))
            {
                sb.Append(c);
                continue;
            }

            int value = c >= 128 ? c - 256 : c;
            sb.Append('%').Append(((uint)value).ToString("x", CultureInfo.InvariantCulture).PadRight(2));
        }

        return sb.ToString();
    }
}
