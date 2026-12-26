// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S127, S1066
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

/// <summary>
/// The methods of <c>ajtextdb.c</c> that ask a server: <c>url</c>, <c>dbfetch</c>, <c>srswww</c>, <c>mrs</c> / <c>mrs3</c> / <c>mrs4</c>, <c>entrez</c> and <c>seqhound</c> (B09 WP113e). The port opens no connection
/// (<see cref="EmbossHttp"/>): the addresses are built as the library builds them, the replies come from the run environment and are read as the library reads them.
/// </summary>
internal static partial class EmbossTextAccess
{
    private static readonly Regex DbfetchError = new(@"ERROR ([0-9]+) .*\.", RegexOptions.CultureInvariant);
    private static readonly Regex EntrezCount = new("<Count>([0-9]+)</Count>", RegexOptions.CultureInvariant);
    private static readonly Regex EntrezId = new("<Id>([0-9]+)</Id>", RegexOptions.CultureInvariant);
    private static readonly Regex Gi = new("([0-9]+)", RegexOptions.CultureInvariant);

    // a search that is made again for the same input (seqhound): the reference program reads the same entries again; the port follows it up to this number of searches
    private const int SearchLimit = 2000;

    // ajStrExchangeCS: every occurrence from the left; the search stops at an occurrence inside a replacement already made
    private static string Exchange(string text, string old, string replacement)
    {
        int last = 0;
        for (int at = text.IndexOf(old, StringComparison.Ordinal); at >= last; at = text.IndexOf(old, StringComparison.Ordinal))
        {
            text = text[..at] + replacement + text[(at + old.Length)..];
            last = at + replacement.Length;
        }

        return text;
    }

    // ajHttpQueryUrl (it asks whether the query object has an address string, not whether the string is empty)
    internal static bool QueryUrl(EmbossQuery qry, EmbossFeatureReadContext context, out string host, out int port, out string path)
    {
        port = 80;
        host = path = "";
        if (qry.DbUrl.Length == 0 && !qry.HadUrl)
        {
            context.Error($"no URL defined for database {qry.DbName}");
            return false;
        }

        EmbossHttp.Deconstruct(qry.DbUrl, ref port, out host, out path);
        return true;
    }

    // the entries are in the buffer of a reply: textin->Db, and qry->QryDone unless the identifiers are case sensitive
    private static EmbossQueryParse.ReadResult Loaded(EmbossQuery qry, EmbossReplyBuffer buffer)
    {
        if (!qry.CaseId)
            qry.QryDone = true;
        return new EmbossQueryParse.ReadResult(true, "", "", false, qry.DbName) { Lines = buffer.Lines, LastLine = buffer.Last };
    }

    private static void NoHeader(EmbossReplyBuffer buffer, EmbossQueryEnv env, EmbossFeatureReadContext context) =>
        buffer.HtmlNoheader((held, url) => held.Load(EmbossHttp.ReadUrl(url, env, context)), context);

    /// <summary><c>textAccessUrl</c>: <c>%s</c> of the URL is the word of the query; the header and the HTML of the reply are removed.</summary>
    public static EmbossQueryParse.ReadResult Url(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.Fields.Count == 0)
            return Fail();
        if (qry.DbUrl.Contains("%s", StringComparison.Ordinal))
        {
            foreach (var field in qry.Fields)
                qry.DbUrl = Exchange(qry.DbUrl, "%s", field.Wildquery);
        }

        if (!QueryUrl(qry, context, out string host, out int port, out string path))
            return Fail();
        // an entry of the data resource catalogue with no server given at all: it is reported as not read, as when the server answers with an error
        if (qry.InDrcat && EmbossRunEnvironment.Current is { ServerReplies: null, UnknownHosts: null })
            return Fail();
        foreach (var field in qry.Fields)
        {
            if (field.Field == "id")
                path = Exchange(path, "%s", field.Wildquery);
        }

        if (EmbossHttp.Read(qry, env, host, port, path, context) is not { } buffer)
            return Fail();
        NoHeader(buffer, env, context);
        buffer.HtmlStrip();
        return Loaded(qry, buffer);
    }

    /// <summary><c>textAccessDbfetch</c>: the REST service of the EBI.</summary>
    private static EmbossQueryParse.ReadResult Dbfetch(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (!QueryUrl(qry, context, out string host, out int port, out string path) || qry.Fields.Count == 0)
            return Fail();
        string? ids = null;
        foreach (var field in qry.Fields)
        {
            if (field.Field == "id")
                ids = ids is null ? field.Wildquery : ids + "," + field.Wildquery;
            else
                context.Warn($"Unexpected field name '{field.Field}' in dbfetch query");
        }

        string get = $"{path}?db={qry.DbAlias}&id={ids ?? "<null>"}&style=raw";
        if (qry.Formatstr.Length > 0 && qry.Formatstr != "unknown")
            get += $"&format={qry.Formatstr}";
        var buffer = EmbossHttp.Read(qry, env, host, port, get, context);
        if (buffer is null)
        {
            if (!qry.CaseId)
                qry.QryDone = true;
            return Fail();
        }

        NoHeader(buffer, env, context);
        bool error = buffer.ReadLine() is { } first && DbfetchError.IsMatch(first);
        buffer.Reset();
        var result = Loaded(qry, buffer);
        return error ? result with { Ok = false } : result;            // the access fails, the reply stays in the buffer of the input
    }

    // the entries an SRS server has been asked for (qry->CountEntries, qry->TotalEntries): the chunks of a data input follow one another
    private sealed class SrsChunks
    {
        public uint Read, Total;
    }

    /// <summary><c>textAccessSrswww</c>: the entries are counted, then asked for in chunks of 30 (one entry at a time for a text input in the format <c>text</c>).</summary>
    private static EmbossQueryParse.ReadResult Srswww(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context) => Srswww(qry, env, context, new SrsChunks());

    private static EmbossQueryParse.ReadResult Srswww(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context, SrsChunks chunks)
    {
        if (!QueryUrl(qry, context, out string host, out int port, out string path))
            return Fail();
        var fields = new StringBuilder();
        foreach (var field in qry.Fields)
        {
            if (fields.Length == 0)
            {
                fields.Append('+');
            }
            else
            {
                if (field.Link == '^')
                {
                    context.Error("Query link operator '^' (EOR) not supported for access method SRSWWW");
                    return Fail();
                }

                fields.Append(field.Link switch { '&' => '&', '!' => '!', _ => '|' });
            }

            if (field.Field == "gi")
                fields.Clear().Append(CultureInfo.InvariantCulture, $"[{qry.DbAlias}-gid:{field.Wildquery}]");      // the library prints this field over what is there
            else
                fields.Append(CultureInfo.InvariantCulture, $"[{qry.DbAlias}-{(qry.HasAcc && field.Field == "acc" ? "acc" : field.Field)}:{field.Wildquery}]");
        }

        if (fields.Length == 0)
            fields.Append('+').Append(qry.DbAlias);
        string query = fields.ToString();
        if (qry.Organisms.Length > 0)
            query = $"+[{qry.DbAlias}-org:{qry.Organisms}]&({query[1..]})";
        if (qry.Namespace.Length > 0)
            query = $"+[{qry.DbAlias}-ns:{qry.Namespace}]&({query[1..]})";

        if (chunks.Total == 0)
        {
            string count = qry.ServerVer.StartsWith('5')
                ? "-newId+-fun+PageEntries+-bv+1+-lv+1+-bl+1+-ll+1+-ascii"
                : "-page+qResult+-bv+1+-lv+1+-view+%2a%20Names%20only%20%2a+-ascii";
            var reply = EmbossHttp.Read(qry, env, host, port, $"{path}?{count}{query}", context);
            while (reply?.ReadLine() is { } line)
            {
                int found = line.IndexOf("ound", StringComparison.Ordinal);
                if (found < 1)
                    continue;
                int start = found + 4, entries = line.IndexOf("entries", StringComparison.Ordinal);
                if (entries < start)
                    continue;
                foreach (char c in line[start..(entries + 1)])
                {
                    if (char.IsAsciiDigit(c))
                        chunks.Total = unchecked(10 * chunks.Total + (uint)(c - '0'));
                }

                break;
            }

            if (chunks.Total == 0)
                return Fail();
        }

        uint size = qry.DataType == "text" && qry.Formatstr == "text" ? 1u : 30u;
        uint first = chunks.Read + 1, last = chunks.Read + size;
        if (first > chunks.Total)
            return Fail();
        if (last > chunks.Total)
            size = chunks.Total - chunks.Read;
        chunks.Read += size;
        var buffer = EmbossHttp.Read(qry, env, host, port, $"{path}?-e+-ascii+-bv+{first.ToString(CultureInfo.InvariantCulture)}+-lv+{size.ToString(CultureInfo.InvariantCulture)}{query}", context);
        if (!qry.CaseId)
            qry.QryDone = true;
        if (buffer is null)
            return Fail();
        if (qry.DataType == "text" && qry.Formatstr != "text")
            NoHeader(buffer, env, context);
        else
            buffer.HtmlStrip();
        return Loaded(qry, buffer) with { Chunk = () => Srswww(qry, env, context, chunks) };
    }

    /// <summary><c>textAccessMrs5</c> (<c>mrs</c>), <c>textAccessMrs4</c> and <c>textAccessMrs3</c>: of the fields of a query only <c>id</c> is sent.</summary>
    private static EmbossQueryParse.ReadResult Mrs(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (!QueryUrl(qry, context, out string host, out int port, out string path))
            return Fail();
        bool third = qry.Method == "mrs3";
        _ = EmbossHttp.Version(qry.DbHttpVer, env, context);
        var proxy = EmbossHttp.ProxyInfo(qry.DbProxy, env, context);
        var get = new StringBuilder(path).Append("?db=").Append(qry.DbAlias);
        if (third)
            get.Append("&query=");
        int terms = 0;
        foreach (var field in qry.Fields)
        {
            if (field.Field != "id")
                continue;
            if (terms++ > 0 && !third)
                get.Append("+or+");
            get.Append("&id=").Append(field.Wildquery);
        }

        if (!third)
            get.Append("&format=text");
        if (EmbossHttp.Open(qry.DbName, host, host, port, get.ToString(), proxy, context) is not { } reply)
            return Fail();
        var buffer = new EmbossReplyBuffer(reply);
        buffer.HtmlStrip();
        return Loaded(qry, buffer);
    }

    // the identifiers a search has found and the next ones to fetch (qry->QryData)
    private sealed class Found
    {
        public string? Identifiers;
        public int Searches;
    }

    /// <summary><c>textAccessEntrez</c>: the search of the identifiers at NCBI, then one entry for every read (<c>textEntrezQryNext</c>).</summary>
    private static EmbossQueryParse.ReadResult Entrez(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context) => Entrez(qry, env, context, new Found());

    private static EmbossQueryParse.ReadResult Entrez(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context, Found state)
    {
        if (state.Identifiers is null)
        {
            Searched(state);
            const string host = "eutils.ncbi.nlm.nih.gov";
            _ = EmbossHttp.Version(qry.DbHttpVer, env, context);
            var proxy = EmbossHttp.ProxyInfo(qry.DbProxy, env, context);
            var get = new StringBuilder("/entrez/eutils/esearch.fcgi?tool=emboss&email=emboss-bug@emboss.open-bio.org&retmax=1000&db=").Append(qry.DbAlias);
            int terms = 0;
            foreach (var field in qry.Fields)
            {
                string tag = field.Field switch { "id" => "[UID]", "acc" or "sv" => "[ACCN]", "des" => "[TITL]", "org" => "[ORGN]", "key" => "[KYWD]", _ => $"[{field.Field}]" };
                get.Append(terms++ > 0 ? "|" : "&term=").Append(field.Wildquery).Append(tag);
            }

            if (EmbossHttp.Open(qry.DbName, host, host, 80, get.ToString(), proxy, context) is not { } reply || Identifiers(reply) is not { } identifiers)
                return Fail();
            state.Identifiers = identifiers;
        }

        if (!Next(state, out string gi))
        {
            state.Identifiers = null;
            return Fail();
        }

        const string fetch = "www.ncbi.nlm.nih.gov";
        _ = EmbossHttp.Version(qry.DbHttpVer, env, context);
        var through = EmbossHttp.ProxyInfo(qry.DbProxy, env, context);
        string database = qry.DbType switch
        {
            "Nucleotide" => "&db=nucleotide&retmode=text&rettype=gb",
            "Protein" => "&db=nucleotide&retmode=text&rettype=gp",
            _ => "&db=" + qry.DbName,
        };
        string address = $"/entrez/eutils/efetch.fcgi?tool=emboss&email=emboss-bug@emboss.open-bio.org&retmax=1000{database}&id={gi}";
        if (EmbossHttp.Open(qry.DbName, fetch, fetch, 80, address, through, context) is not { } entry)
        {
            state.Identifiers = null;
            return Fail();
        }

        var buffer = new EmbossReplyBuffer(entry);
        NoHeader(buffer, env, context);
        return Loaded(qry, buffer) with { Next = () => Entrez(qry, env, context, state) };
    }

    // the lines of a reply that is read as the library reads it from the connection (ajBuffreadLineTrim)
    private static IEnumerable<string> Trimmed(EmbossReplyBuffer buffer)
    {
        while (buffer.ReadLine() is { } line)
        {
            if (line.EndsWith('\n'))
                line = line[..^1];
            if (line.EndsWith('\r'))
                line = line[..^1];
            yield return line;
        }
    }

    // the gi numbers of a reply of esearch, joined by '+'; null when there is none or the count is 0
    private static string? Identifiers(string reply)
    {
        var buffer = new EmbossReplyBuffer(reply);
        _ = Trimmed(buffer).FirstOrDefault(line => line.Length == 0);          // the header
        var found = new StringBuilder();
        int count = 0;
        foreach (string line in Trimmed(buffer))
        {
            string text = TrimWhite(line);
            if (count == 0 && EntrezCount.Match(text) is { Success: true } total)
            {
                _ = CStr.ToInt(total.Groups[1].Value, out count);
                if (count == 0)
                    return null;
            }

            if (EntrezId.Match(text) is { Success: true } id)
            {
                if (found.Length > 0)
                    found.Append('+');
                found.Append(id.Groups[1].Value);
            }
        }

        return found.Length > 0 ? found.ToString() : null;
    }

    private static string TrimWhite(string text) => text.Trim(' ', '\t', '\n', '\v', '\f', '\r');

    private static void Searched(Found state)
    {
        if (++state.Searches > SearchLimit)
            throw new InvalidOperationException("The reference program never stops on this input: the server is searched again after the last entry, and the entries are read again and again.");
    }

    // the first number of the identifiers that are left, and what follows it
    private static bool Next(Found state, out string gi)
    {
        var match = Gi.Match(state.Identifiers!);
        gi = match.Success ? match.Groups[1].Value : "";
        if (match.Success)
            state.Identifiers = state.Identifiers![(match.Index + match.Length)..];
        return match.Success;
    }

    /// <summary><c>textAccessSeqhound</c>: the first field of the query gives the identifiers, then one entry for every read (<c>textSeqhoundQryNext</c>); after the last one the search is made again.</summary>
    private static EmbossQueryParse.ReadResult Seqhound(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context) => Seqhound(qry, env, context, new Found());

    private static EmbossQueryParse.ReadResult Seqhound(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context, Found state)
    {
        if (state.Identifiers is null)
        {
            Searched(state);
            if (!QueryUrl(qry, context, out string host, out int port, out string path) || SeqhoundSearch(qry, env, context, host, port, path) is not { Length: > 0 } identifiers)
                return Fail();
            state.Identifiers = identifiers;
        }

        if (!Next(state, out string gi))
        {
            state.Identifiers = null;
            return Fail();
        }

        if (!QueryUrl(qry, context, out string server, out int number, out string page))
            return Fail();
        _ = EmbossHttp.Version(qry.DbHttpVer, env, context);
        var proxy = EmbossHttp.ProxyInfo(qry.DbProxy, env, context);
        if (EmbossHttp.Open(qry.DbName, server, server, number, $"{page}?fnct=SeqHoundGetGenBankff&gi={gi}", proxy, context) is not { } reply)
            return Fail();
        var buffer = new EmbossReplyBuffer(reply);
        buffer.HtmlStrip();
        if (TrimWhite(buffer.ReadLine() ?? "") != "SEQHOUND_OK")
        {
            buffer.Reset();                                            // the access fails, the reply stays in the buffer of the input
            return new EmbossQueryParse.ReadResult(false, "", "", false, qry.DbName) { Lines = buffer.Lines, LastLine = buffer.Last, Next = () => Seqhound(qry, env, context, state) };
        }

        buffer.DropRead();
        if (state.Identifiers!.Length == 0)
            state.Identifiers = null;
        return Loaded(qry, buffer) with { Next = () => Seqhound(qry, env, context, state) };
    }

    // the search of the gi numbers; null when the server gives none
    private static string? SeqhoundSearch(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context, string host, int port, string path)
    {
        _ = EmbossHttp.Version(qry.DbHttpVer, env, context);
        var proxy = EmbossHttp.ProxyInfo(qry.DbProxy, env, context);
        var get = new StringBuilder(path).Append('?');
        if (qry.Fields.Count == 0)
        {
            context.Warn("SeqHound search for whole database not yet available\n");
        }
        else
        {
            var field = qry.Fields[0];
            if (field.Field == "id")
                get.Append("fnct=SeqHoundFindNameList&pname=").Append(field.Wildquery);
            else if (qry.HasAcc && field.Field == "acc")
                get.Append("fnct=SeqHoundFindAccList&pacc=").Append(field.Wildquery);
            else if (field.Field == "gi")
                return field.Wildquery;
            else if (field.Field == "sv")
            {
                if (EmbossFastaReader.SeqVersionAccession(field.Wildquery) is { } accession)
                    get.Append("fnct=SeqHoundFindAccList&pacc=").Append(accession);
                else
                    context.Warn($"SeqHound invalid Seqversion '{field.Wildquery}'");
            }
            else if (field.Field == "des")
                context.Warn("SeqHound search by description not yet available\n");
            else if (field.Field == "org")
                get.Append(qry.DbType.StartsWith('N') || qry.DbType.StartsWith('n') ? "SeqHoundDNAFromTaxIDList&taxid=" : "SeqHoundProteinFromTaxIDList&taxid=").Append(field.Wildquery);
            else if (field.Field == "key")
                context.Warn("SeqHound search by keyword not yet available\n");
        }

        if (EmbossHttp.Open(qry.DbName, host, host, port, get.ToString(), proxy, context) is not { } reply)
            return null;
        var buffer = new EmbossReplyBuffer(reply);
        _ = Trimmed(buffer).FirstOrDefault(line => line.Length == 0);          // the header
        if (TrimWhite(Trimmed(buffer).FirstOrDefault() ?? "") != "SEQHOUND_OK")
            return null;
        var found = new StringBuilder();
        int count = 0;
        foreach (string line in Trimmed(buffer))
        {
            string text = TrimWhite(line);
            if (count > 0)
                found.Append('+');
            else if (text == "(null)")
                return null;
            found.Append(text);
            count++;
        }

        return found.ToString();
    }
}
