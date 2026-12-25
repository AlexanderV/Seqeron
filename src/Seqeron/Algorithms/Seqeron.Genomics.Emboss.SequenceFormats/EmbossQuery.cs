// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2692

using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>The kind of a query (<c>AJQUERY_*</c> of <c>ajquery.h</c>).</summary>
public enum EmbossQueryType
{
    Unknown,
    All,
    Query,
    Entry,
}

/// <summary>One field of a query (<c>AjSQueryField</c>): the field name in lower case, the wildcard text and the link operator (<c>AJQLINK_*</c>: init, OR, AND, EOR, NOT, ELSE).</summary>
public sealed class EmbossQueryField(string field, string wildquery, char link)
{
    public string Field { get; } = field.ToLowerInvariant();

    public string Wildquery { get; set; } = wildquery;

    /// <summary>I = init, | = OR, &amp; = AND, ^ = EOR, ! = NOT, E = ELSE.</summary>
    public char Link { get; } = link;
}

/// <summary>A query of a text input (<c>AjSQuery</c> of <c>ajquery.c</c>) in the parts a file or a local database query uses.</summary>
public sealed class EmbossQuery
{
    public List<EmbossQueryField> Fields { get; } = [];

    /// <summary><c>DbFields</c>: the fields of the data type (the sequence fields for a file) or of the database definition.</summary>
    public string DbFields = "";

    public string Qlinks = "", SingleField = "", QryString = "", QryFields = "", Filename = "";

    /// <summary>The link operators have been assigned at least once: <c>ajQueryClear</c> empties a string that exists, a query that never had one prints <c>&lt;null&gt;</c>.</summary>
    public bool HasLinks;

    /// <summary>The link operators as a message prints them.</summary>
    public string LinksText => HasLinks ? Qlinks : "<null>";

    /// <summary>The database of the query (<c>ajNamDbData</c>): its name as typed, the type (<c>Nucleotide</c> ...), the access method, the data directory, the files (a wildcard) and those excluded, the format of the entries.</summary>
    public string DbName = "", DbType = "", Method = "", Directory = "", Exclude = "", Formatstr = "";

    /// <summary><c>SvrName</c>: the server of a <c>server:database</c> query, as typed; empty for a database of the configuration.</summary>
    public string SvrName = "";

    /// <summary><c>IndexDir</c> (the <c>indexdirectory</c> of the definition, else its <c>directory</c>), <c>DbAlias</c> (the <c>dbalias</c> of the definition, else the lower case name: the base name of the index files), <c>Namespace</c> and <c>Organisms</c> (the restrictions of the definition), <c>Application</c> (<c>app</c>).</summary>
    public string IndexDir = "", DbAlias = "", Namespace = "", Organisms = "", Application = "";
    public bool Wild, CaseId, HasAcc = true;
    public long Fpos;
    public EmbossQueryType QueryType;
    public bool SetQuery;

    /// <summary>The <c>proxy</c>, <c>httpversion</c> and <c>serverversion</c> of the definition (the requests to a server).</summary>
    public string DbProxy = "", DbHttpVer = "", ServerVer = "";

    /// <summary>The <c>identifier</c>, <c>filters</c> and <c>return</c> of the definition (<c>biomart</c>, <c>sql</c>).</summary>
    public string DbIdentifier = "", DbFilter = "", DbReturn = "";

    /// <summary><c>QryData</c> of an OBDA query: the hits that are left and the files of the index.</summary>
    internal EmbossObdaAccess.State? Obda;

    /// <summary><c>InDrcat</c> / <c>DbUrl</c>: the database was found in the data resource catalogue (<c>ajResourceGetDbdata</c>): the entries are fetched from the URL of the catalogue entry.</summary>
    public bool InDrcat;
    public string DbUrl = "";

    /// <summary><c>QryData</c> of a url query: the entry of the data resource catalogue whose query lines give the addresses.</summary>
    public EmbossResource? Resource;

    /// <summary><c>DataType</c> of the query (<c>ajQueryGetDatatype</c>): <c>sequence</c> for the sequence readers, else the data type of the reader (<c>obo</c>, <c>resource</c>, <c>taxon</c> ...; <c>unknown</c> for the text reader).</summary>
    public string DataType = "sequence";

    /// <summary><c>QryDone</c>: the access method has found the entries the query asks for, so the reader does not test them again (<c>seqQueryMatch</c>); the index methods set it unless the identifiers are case sensitive.</summary>
    public bool QryDone;

    /// <summary>
    /// <c>seqEmbossQryClose</c> (the method <c>embossgcg</c>) has freed the results list of the query object, and <c>ajQueryClear</c> does not make a new one: a later search of the same input that would put a hit into the list ends
    /// the program (<see cref="ResultsListAssertion"/>).
    /// </summary>
    public bool ResultsListLost { get; set; }

    /// <summary>The failed assertion of <c>ajlist.c</c> at <paramref name="line"/> (397 <c>ajListPush</c>, 437 <c>ajListPushAppend</c>).</summary>
    public static EmbossProgramFatalException ResultsListAssertion(int line) => new($"Uncaught exception:  Assertion failed, raised at ajlist.c:{line}");

    /// <summary>
    /// The query object has been given an address (<c>qry-&gt;DbUrl</c> is a string): <c>ajQueryClear</c> empties it and keeps it, so <c>ajHttpQueryUrl</c> does not say that no URL is defined for a later query of the same input.
    /// </summary>
    public bool HadUrl { get; private set; }

    /// <summary>The range of the sequence input when the query is read (<c>seqin-&gt;Begin</c> / <c>End</c>), which the access method <c>das</c> puts in its request.</summary>
    public int SeqinBegin { get; set; }

    /// <summary>See <see cref="SeqinBegin"/>.</summary>
    public int SeqinEnd { get; set; }

    /// <summary><c>ajQueryClear</c>.</summary>
    public void Clear()
    {
        HadUrl |= DbUrl.Length > 0;
        Fields.Clear();
        DbFields = Qlinks = SingleField = QryString = QryFields = Filename = "";
        DbName = DbType = Method = Directory = Exclude = Formatstr = SvrName = "";
        IndexDir = DbAlias = Namespace = Organisms = Application = "";
        DbProxy = DbHttpVer = ServerVer = "";
        DbIdentifier = DbFilter = DbReturn = "";
        Obda = null;
        Fpos = 0;
        QueryType = EmbossQueryType.Unknown;
        SetQuery = false;
        InDrcat = false;
        DbUrl = "";
        Resource = null;
        QryDone = false;
        Wild = false;
        CaseId = false;
        HasAcc = true;
    }

    /// <summary><c>ajQueryKnownFieldC</c>: the field is one of the fields of the data type or database, or is <c>id</c>, or <c>acc</c> when the database has accession numbers.</summary>
    public bool KnownField(string field)
    {
        foreach (string token in DbFields.Split(['\t', ' ', ',', ';', '\n', '\r'], StringSplitOptions.RemoveEmptyEntries))
        {
            if (string.Equals(token, field, StringComparison.OrdinalIgnoreCase))
                return true;
        }

        if (string.Equals(field, "id", StringComparison.OrdinalIgnoreCase))
            return true;
        return HasAcc && string.Equals(field, "acc", StringComparison.OrdinalIgnoreCase);
    }

    /// <summary><c>ajQueryAddFieldOrC</c> / <c>S</c>: the first field of a query is the initial one.</summary>
    public void AddOr(string field, string wildquery) => Fields.Add(new EmbossQueryField(field, wildquery, Fields.Count == 0 ? 'I' : '|'));

    public void AddAnd(string field, string wildquery) => Fields.Add(new EmbossQueryField(field, wildquery, '&'));

    public void AddNot(string field, string wildquery) => Fields.Add(new EmbossQueryField(field, wildquery, '!'));

    public void AddEor(string field, string wildquery) => Fields.Add(new EmbossQueryField(field, wildquery, '^'));

    public void AddElse(string field, string wildquery) => Fields.Add(new EmbossQueryField(field, wildquery, 'E'));

    /// <summary>
    /// <c>ajQuerySetWild</c>: a wildcard in the id, or a query with a field that is tested after another. The expression of a wildcard is the
    /// one <c>ajQuerystrParseRead</c> compiled before (<c>(.*[*].*)</c>): a <c>?</c> does not make a query wild.
    /// </summary>
    public bool SetWildFlag()
    {
        foreach (var f in Fields)
        {
            if (f.Field == "id")
            {
                if (f.Wildquery.Contains('*', StringComparison.Ordinal))
                {
                    Wild = true;
                    return true;
                }

                break;
            }
        }

        bool ret = false;
        int ifield = 0;
        foreach (var f in Fields)
        {
            if (ifield++ > 0 && f.Link != 'E')
                return true;
            if (f.Field == "id")
                continue;
            if (f.Wildquery.Contains('*', StringComparison.Ordinal))
            {
                Wild = true;
                return true;
            }

            if (f.Field != "acc")
                ret = true;
        }

        return ret;
    }

    /// <summary><c>ajNamFileQuery</c>: the fields and link operators the sequence reader can test (<c>ajSeqinTypeGetFields</c>, <c>ajSeqinTypeGetQlinks</c>).</summary>
    public void SetFileQuery()
    {
        if (SetQuery)
            return;
        SetQuery = true;
        (Qlinks, DbFields) = DataType switch
        {
            "sequence" => ("|&!^=", "id acc sv gi des key org"),
            "obo" => ("|", "id acc nam des"),
            "assembly" => ("", "id acc"),
            "refseq" or "unknown" or "text" => ("|", "id"),                    // the library has no fields for reference sequences and takes those of a text input
            _ => ("|", "id acc"),
        };
        HasLinks = true;
    }
}

/// <summary>The text input of a program run (<c>AjSTextin</c>): the parts the USA processing of the sequence input reads and writes.</summary>
public sealed class EmbossTextin
{
    /// <summary><c>Qry</c>: the USA as given.</summary>
    public string Qry = "";

    /// <summary><c>Formatstr</c>: the input format as named by <c>-sformat</c> or the prefix of the USA.</summary>
    public string Formatstr = "";

    /// <summary><c>QryFields</c>: <c>-iquery</c>.</summary>
    public string QryFields = "";

    public string Db = "";

    /// <summary><c>Fpos</c>: <c>-ioffset</c>.</summary>
    public long Fpos;

    public EmbossQuery Query = new();

    /// <summary><c>ajTextinClear</c>: back to the state of a new input except for the format number and the settings of the ACD.</summary>
    public void Clear()
    {
        Db = Qry = Formatstr = QryFields = "";
        Query.Clear();
    }
}

/// <summary>The statics of <c>ajquery.c</c> that keep their value from one query to the next (<c>queryChr</c>, <c>querySvr</c>) and what the parsers need from the environment.</summary>
public sealed class EmbossQueryEnv
{
    /// <summary>The names of the files (the text of a file by name; null when there is none).</summary>
    public Func<string, string?> Files { get; init; } = _ => null;

    /// <summary><c>ajNamServer</c>: a defined server name.</summary>
    public Func<string, bool> IsServer { get; init; } = _ => false;

    /// <summary><c>queryDbfind</c> for a database name: a defined database (<c>ajNamAliasDatabase</c>).</summary>
    public Func<string, bool> IsDatabase { get; init; } = _ => false;

    /// <summary>The definitions of databases of the EMBOSS configuration (<c>.embossrc</c>); null = none.</summary>
    public EmbossNames? Names { get; init; }

    /// <summary>The names of the files of a directory (the file names without the directory); null when there is no such directory (<c>ajFilebuffNewPathWildExclude</c> lists the directory).</summary>
    public Func<string, IReadOnlyList<string>?> Directory { get; init; } = _ => null;

    /// <summary>The names of the files a name with wildcards stands for (<c>ajFilewildnameExists</c>); null = the reader of the input takes no wildcards.</summary>
    public Func<string, IReadOnlyList<string>>? Matching { get; init; }

    private readonly EmbossRunEnvironment.QueryStatics _statics = EmbossRunEnvironment.Current.Statics;

    internal string QueryChr { get => _statics.Chr; set => _statics.Chr = value; }
    internal string QuerySvr { get => _statics.Svr; set => _statics.Svr = value; }

    internal EmbossCdNameBuffer TextCdName => _statics.TextCdName;

    internal EmbossCdNameBuffer SeqCdName => _statics.SeqCdName;

    internal EmbossCdNameBuffer FeatCdName => _statics.FeatCdName;

    // the registry of ensregistry.c, its messages into the context of the input that is read now
    internal EnsRegistry Ensembl(EmbossFeatureReadContext context)
    {
        var registry = _statics.Ensembl ??= new EnsRegistry(context);
        registry.Sink.Context = context;
        return registry;
    }
}

/// <summary>The query-string parsers of <c>ajquery.c</c> (<c>ajQuerystrParseFormat</c>, <c>ajQuerystrParseListfile</c>, <c>ajQuerystrParseRange</c>, <c>ajQuerystrParseRead</c>) for the sequence input. A5-8c3h, B09 F255.</summary>
public static class EmbossQueryParse
{
    private const RegexOptions Opt = RegexOptions.CultureInvariant;
    private static readonly Regex RegFmt = new("^([A-Za-z0-9-]*)::(.*)$", Opt | RegexOptions.Singleline);
    private static readonly Regex RegSvr = new("^([A-Za-z][A-Za-z0-9_.]+):", Opt | RegexOptions.Singleline);
    private static readonly Regex RegDb = new("^[A-Za-z][A-Za-z0-9_.]*[A-Za-z0-9]$", Opt);
    private static readonly Regex RegQryField = new("^([A-Za-z]+)?(([:]?)(([{]?)([^}]*)(}?)))?$", Opt);
    private static readonly Regex RegQryId = new("^([{]?)([^}]*)(}?)$", Opt);
    private static readonly Regex RegFieldId = new("^(([^{|]+[|])|[^{:]+)[:-]([^{:-]+)([:{]+)([^}]+)(}?)$", Opt);
    private static readonly Regex RegId = new("^(([^|{]+[|])|[^:{%]*[^:{%-])([:%-]?)(({?)([^}]*)(}?))?$", Opt);
    private static readonly Regex RegList = new("^(@|[Ll][Ii][Ss][Tt]:+)(.+)$", Opt);
    private static readonly Regex RegAsis = new("^[Aa][Ss][Ii][Ss]:+(.+)$", Opt);
    private static readonly Regex RegFtp = new("^([Ff][Tt][Pp]:/*.+)$", Opt);
    private static readonly Regex RegHttp = new("^([Hh][Tt][Tt][Pp]:/*.+)$", Opt);
    private static readonly Regex RegRange = new("(.*)[[](-?[0-9]*):(-?[0-9]*)(:([Rr])?)?[]]$", Opt);
    private static readonly Regex RegRefrange = new("(.*):([0-9]*)(:|\\.\\.)([0-9]*)(:([Rr]))?$", Opt);

    private static string Trim(string s) => s.Trim(' ', '\t', '\n');

    // strtol(text, &end, 10) with the check of ajStrToInt / ajStrToLong: the whole text is a number (leading white space and a sign allowed), the value fits a long
    private static bool StrToL(string s, out long value)
    {
        value = 0;
        if (s.Length == 0)
            return false;
        int i = 0;
        while (i < s.Length && s[i] is ' ' or '\t' or '\n' or '\v' or '\f' or '\r')
            i++;
        int start = i;
        if (i < s.Length && s[i] is '+' or '-')
            i++;
        int digits = i;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
            i++;
        if (i == digits || i != s.Length)
            return false;
        return long.TryParse(s.AsSpan(start), System.Globalization.NumberStyles.AllowLeadingSign, System.Globalization.CultureInfo.InvariantCulture, out value);
    }

    /// <summary><c>ajStrToInt</c>: the value of a decimal text, false when it has none (a value out of the range of int is clipped to it, one that does not fit a long gives false and 0).</summary>
    internal static bool ToInt(string s, out int value)
    {
        bool ok = StrToL(s, out long l);
        value = ok ? (int)Math.Clamp(l, int.MinValue, int.MaxValue) : 0;
        return ok;
    }

    /// <summary><c>ajStrToLong</c>.</summary>
    internal static bool ToLong(string s, out long value) => StrToL(s, out value);

    /// <summary>
    /// <c>ajQuerystrParseFormat</c>: strips a <c>format::</c> prefix and sets the format of the input. Returns the prefix (null when there is none, or for an asis / list USA); an unknown format is reported.
    /// </summary>
    public static string? ParseFormat(ref string qry, EmbossTextin textin, Func<string, bool> findFormat, EmbossFeatureReadContext context)
    {
        qry = Trim(qry);
        if (RegList.IsMatch(qry) || RegAsis.IsMatch(qry))
            return null;
        var m = RegFmt.Match(qry);
        if (!m.Success)
        {
            if (textin.Formatstr.Length > 0 && findFormat(textin.Formatstr))
                textin.Query.Formatstr = textin.Formatstr;
            return null;
        }

        string format = m.Groups[1].Value;
        qry = m.Groups[2].Value;
        if (format.Length == 0)
            format = "unknown";
        if (findFormat(format))
        {
            textin.Formatstr = format;
            textin.Query.Formatstr = format;
        }
        else
        {
            context.Error($"Unknown input format '{format}'\n");
        }
        return format;
    }

    /// <summary><c>ajQuerystrParseListfile</c>: strips <c>list::</c> / <c>@</c>; true when it was there.</summary>
    public static bool ParseListfile(ref string qry)
    {
        qry = Trim(qry);
        var m = RegList.Match(qry);
        if (!m.Success)
            return false;
        qry = m.Groups[2].Value;
        return true;
    }

    /// <summary><c>ajQuerystrParseRange</c>: strips <c>[begin:end:r]</c> or <c>:begin:end:r</c> / <c>:begin..end:r</c> and sets the range.</summary>
    public static bool ParseRange(ref string qry, ref int begin, ref int end, ref bool rev)
    {
        var m = RegRange.Match(qry);
        if (m.Success)
        {
            if (m.Groups[2].Length > 0)
                ToInt(m.Groups[2].Value, out begin);
            if (m.Groups[3].Length > 0)
                ToInt(m.Groups[3].Value, out end);
            if (m.Groups[5].Length > 0)
                rev = true;
            qry = m.Groups[1].Value;
            return true;
        }

        m = RegRefrange.Match(qry);
        if (m.Success)
        {
            if (m.Groups[2].Length > 0)
                ToInt(m.Groups[2].Value, out begin);
            if (m.Groups[4].Length > 0)
                ToInt(m.Groups[4].Value, out end);
            if (m.Groups[6].Length > 0)
                rev = true;
            qry = m.Groups[1].Value;
            return true;
        }

        return false;
    }

    /// <summary>The result of <see cref="ParseRead"/>: success, the text of the file the query reads from (null for a database query) and the offset in it.</summary>
    public sealed record ReadResult(bool Ok, string? Text, string Filename, bool Asis, string? DbName = null)
    {
        /// <summary>The files of a database or of a wildcard name in reading order (one text for a file).</summary>
        public IReadOnlyList<string>? Texts { get; init; }

        /// <summary>The names of the files of <see cref="Texts"/> (the files a wildcard stands for, the files of a database directory).</summary>
        public IReadOnlyList<string>? Names { get; init; }

        /// <summary>The lines of <see cref="Lines"/> are the file of an FTP server: the data readers go through them as through a file (the reply of an HTTP server stays a buffer of lines read).</summary>
        public bool Stream { get; init; }

        /// <summary>The method of the database reads one entry at a time (<c>textin-&gt;Single</c>): the text of the file from the offset of each hit, in the order of the hits.</summary>
        public IReadOnlyList<string>? HitTexts { get; init; }

        /// <summary>The lines of the reply of a server after its header and HTML readers (a line may have no line feed); <see cref="Text"/> is then not read.</summary>
        public IReadOnlyList<string>? Lines { get; init; }

        /// <summary>The last line the server sent, as it came (see <see cref="Lines"/>).</summary>
        public string LastLine { get; init; } = "";

        /// <summary>The <see cref="Lines"/> are loaded into a buffer that has no file behind it (the rows of an SQL database).</summary>
        public bool Nofile { get; init; }

        /// <summary>The <see cref="Lines"/> of a further call are appended to the buffer that has no file (<c>featAccessGcg</c>), not loaded into a new one.</summary>
        public bool Appends { get; init; }

        /// <summary>The sequence the access method has read itself (<c>seqin-&gt;Inseq</c>: <c>gcg</c>, <c>embossgcg</c>, <c>blast</c>): the readers that know it take it in place of a sequence of the lines; null when the method has not set it.</summary>
        public string? Inseq { get; init; }

        /// <summary>The access method that the format reader <c>ensembl</c> calls for every sequence (<c>seqReadEnsembl</c>): it fills the sequence and says whether there was one left to ask for.</summary>
        internal Func<EmbossSeq, EmbossFeatureReadContext, bool>? Fetch { get; init; }

        /// <summary>The byte at which the reading of <see cref="Text"/> starts (the entry of an OBDA index: the file is positioned there, a reader of bytes reads the file from its start).</summary>
        public long Offset { get; init; }

        /// <summary>The table the access method itself has made (<c>chado</c>): the input has no lines.</summary>
        public EmbossSeqFeatureTable? Table { get; init; }

        /// <summary><see cref="Names"/> are the names the messages print for <see cref="Texts"/> (the files of a list that a database method opens).</summary>
        public bool PerFileNames { get; init; }

        /// <summary>The entry after the last of <see cref="HitTexts"/> is in a file that cannot be opened: the reference program closes the file its buffer reads and dies by a fault when the reading goes on.</summary>
        public bool HitFault { get; init; }

        /// <summary>The message of that fault.</summary>
        internal const string HitFaultMessage = "The reference program dies by a fault when a further entry of a query is in a file that cannot be opened: the buffer of the input still reads the file it has closed.";

        /// <summary>The indexes of the files of <see cref="Texts"/> (the list of the files of a database) that cannot be opened; their texts are empty.</summary>
        public IReadOnlySet<int>? Missing { get; init; }

        /// <summary>The access has answered that it succeeded but has opened no file (<see cref="Ok"/> is false): the input of the library has no buffer. A sequence set reads on as from an input that is open.</summary>
        public bool NoBuffer { get; init; }

        /// <summary><c>ajFilebuffNewListinList</c>: the files of a database in their order (null: a file that cannot be opened). The first one has to open; a later one is met when the reading gets to it.</summary>
        internal static ReadResult OfList(IReadOnlyList<string?> files, string filename, string dbName)
        {
            if (files.Count == 0 || files[0] is null)
                return new ReadResult(false, null, "", false) { NoBuffer = true };
            var missing = Enumerable.Range(0, files.Count).Where(i => files[i] is null).ToHashSet();
            List<string> texts = [.. files.Select(t => t ?? "")];
            return new ReadResult(true, texts[0], filename, false, dbName) { Texts = texts, Missing = missing.Count > 0 ? missing : null };
        }

        /// <summary><c>textin-&gt;Single</c>: the access method is called again for the next entry (<c>entrez</c>, <c>seqhound</c>, <c>obda</c>).</summary>
        public Func<ReadResult>? Next { get; init; }

        /// <summary><c>textin-&gt;ChunkEntries</c>: the access method is called again for the next entries when the buffer is used up (<c>srswww</c>; the sequence reader never does so).</summary>
        public Func<ReadResult>? Chunk { get; init; }
    }

    /// <summary>
    /// <c>ajQuerystrParseRead</c> for a file (or asis text) query: finds the file, sets the query fields from <c>file:id</c> / <c>file:field:query</c> / <c>file{...}</c> / <c>-iquery</c> and opens the text.
    /// </summary>
    public static ReadResult ParseRead(ref string pqry, EmbossTextin textin, Func<string, bool> findFormat, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var qry = textin.Query;
        qry.QryString = pqry;
        qry.SingleField = "";
        qry.QryFields = textin.QryFields;
        qry.Fpos = textin.Fpos;
        pqry = Trim(pqry);

        bool isSpecial = false, asis = false;
        var am = RegAsis.Match(pqry);
        if (am.Success)
        {
            // only a sequence has the format asis: every other reader refuses the name, then the query
            if (qry.DataType != "sequence")
            {
                findFormat("asis");
                context.Error($"asis:: not supported by datatype for '{pqry}'");
                return new ReadResult(false, null, "", false);
            }

            asis = true;
            textin.Formatstr = "asis";
            qry.Filename = am.Groups[1].Value;
            isSpecial = true;
        }

        var fm = RegFtp.Match(pqry);
        bool ftp = fm.Success;
        if (ftp)
        {
            qry.Filename = fm.Groups[1].Value;
            isSpecial = true;
        }

        var hm = RegHttp.Match(pqry);
        bool http = hm.Success;
        if (http)
        {
            qry.Filename = hm.Groups[1].Value;
            isSpecial = true;
        }

        bool svrstat = false;
        var sm = RegSvr.Match(pqry);
        if (sm.Success)
        {
            svrstat = true;
            env.QuerySvr = sm.Groups[1].Value;
            if (env.IsServer(env.QuerySvr))
                pqry = pqry[sm.Length..];
            else
            {
                env.QuerySvr = "";
                svrstat = false;
            }
        }

        bool regstat = false, dbstat = false, drcatstat = false;
        string queryDb = pqry, braceopen = "", braceclose = "";
        if (!isSpecial)
        {
            var m = RegFieldId.Match(pqry);
            regstat = m.Success;
            if (regstat)
            {
                queryDb = m.Groups[1].Value;
                if (DbFind(ref queryDb, env, qry, findFormat, context, out dbstat, out drcatstat, out bool reparsed))
                {
                    // the parts are taken from the expression after the catalogue has been asked: a reparse has used it for a query that does not match it
                    qry.SingleField = reparsed ? "" : m.Groups[3].Value;
                    braceopen = reparsed ? "" : m.Groups[4].Value;
                    qry.QryFields = reparsed ? "" : m.Groups[5].Value;
                    braceclose = reparsed ? "" : m.Groups[6].Value;
                    braceopen = braceopen.TrimStart(':');
                }
                else
                    regstat = false;
            }

            if (!regstat)
            {
                m = RegId.Match(pqry);
                regstat = m.Success;
                if (regstat)
                {
                    queryDb = m.Groups[1].Value;
                    env.QueryChr = m.Groups[3].Value;
                    braceopen = m.Groups[5].Value;
                    qry.QryFields = m.Groups[6].Value;
                    braceclose = m.Groups[7].Value;
                    regstat = DbFind(ref queryDb, env, qry, findFormat, context, out dbstat, out drcatstat, out _);
                }
            }
        }

        if (svrstat && !dbstat)
        {
            context.Error($"Server '{env.QuerySvr}:' but no database name in '{pqry}'");
            return new ReadResult(false, null, "", false);
        }

        if (regstat && !dbstat && env.QueryChr == "%")
        {
            ToLong(qry.QryFields, out qry.Fpos);
            regstat = false;
        }

        // no query found, but test -iquery input
        if (!regstat && textin.QryFields.Length > 0)
        {
            var m = RegQryField.Match(textin.QryFields);
            regstat = m.Success;
            if (regstat)
            {
                qry.SingleField = m.Groups[1].Value;
                env.QueryChr = m.Groups[3].Value;
                braceopen = m.Groups[5].Value;
                qry.QryFields = m.Groups[6].Value;
                braceclose = m.Groups[7].Value;
            }
        }

        if (!regstat && textin.QryFields.Length > 0)
        {
            var m = RegQryId.Match(textin.QryFields);
            regstat = m.Success;
            if (regstat)
            {
                braceopen = m.Groups[1].Value;
                qry.QryFields = m.Groups[2].Value;
                braceclose = m.Groups[3].Value;
            }
        }

        if (dbstat)
        {
            // we have a database
            qry.DbName = queryDb;
            if (env.QuerySvr.Length > 0)
                qry.SvrName = env.QuerySvr;
            if (env.QuerySvr.Length > 0 ? !NamSvrData(qry, env, context) : !drcatstat && !NamDbData(qry, env, context, findFormat))
            {
                qry.QryFields = "";
                return new ReadResult(false, null, "", false);
            }

            if (findFormat(qry.Formatstr))
            {
                textin.Formatstr = qry.Formatstr;
            }
            else
            {
                context.Error($"unknown format '{qry.Formatstr}' for '{pqry}' type '{DbTypeText(qry)}'\n");
                return new ReadResult(false, null, "", false);
            }
        }

        qry.QryFields = qry.QryFields.Trim('\t', ' ', '\n', '\r');
        bool inbraces = false;
        if (braceopen.Length > 0)
        {
            if (braceclose.Length > 0)
                inbraces = true;
            else
            {
                context.Error($"Bad query syntax: unclosed braces '{pqry}'");
                qry.QryFields = "";
                return new ReadResult(false, null, "", false);
            }
        }
        else if (braceclose.Length > 0)
        {
            context.Error($"Bad query syntax: unopened braces '{pqry}'");
            qry.QryFields = "";
            return new ReadResult(false, null, "", false);
        }

        if (regstat)
        {
            if (qry.QryFields.Length > 0)
            {
                if (qry.QryFields[0] == '!')
                    qry.QryFields = "*" + qry.QryFields;
                string lastoper = "|";
                int iquery = 0;
                string idstr = "";
                if (qry.SingleField.Length > 0)
                {
                    qry.QueryType = EmbossQueryType.Query;
                    SetQuery(qry, dbstat, env, context);
                    if (!qry.KnownField(qry.SingleField))
                    {
                        context.Error($"Query '{pqry}' query field '{qry.SingleField}' not defined for {Target(qry, dbstat)}");
                        return new ReadResult(false, null, "", false);
                    }

                    string delims = inbraces ? "|&!^ \t\n\r" : "|&!^\t\n\r";
                    var tok = new DelimTokens(qry.QryFields, delims);
                    while (tok.Next(out idstr, out string oper))
                    {
                        if (iquery > 0 && (qry.Qlinks.Length == 0 || qry.Qlinks.IndexOfAny(lastoper.ToCharArray()) < 0))
                        {
                            context.Error($"Query link operator '{lastoper}' not supported by access method '{qry.Method}' for {Target(qry, dbstat)} allowed links are '{qry.LinksText}'");
                            return new ReadResult(false, null, "", false);
                        }

                        iquery++;
                        AddField(qry, lastoper, qry.SingleField, idstr, context);
                        lastoper = oper.Trim('\t', ' ', '\n', '\r');
                    }
                }
                else if (qry.QryFields.IndexOf(':') > 0)
                {
                    qry.QueryType = EmbossQueryType.Query;
                    SetQuery(qry, dbstat, env, context);
                    var tok = new DelimTokens(qry.QryFields, "|&^!");
                    while (tok.Next(out string qrystr, out string oper))
                    {
                        if (oper.Length > 0 && (qry.Qlinks.Length == 0 || qry.Qlinks.IndexOfAny(oper.ToCharArray()) < 0))
                        {
                            context.Error($"Query link operator '{oper}' not supported by access method '{qry.Method}' for {Target(qry, dbstat)} allowed links are '{qry.LinksText}'");
                            return new ReadResult(false, null, "", false);
                        }

                        qrystr = qrystr.Trim('\t', ' ', '\n', '\r');
                        int i = qrystr.IndexOf(':');
                        if (i > 0)
                        {
                            qry.SingleField = qrystr[..i];
                            idstr = qrystr[(i + 1)..];
                        }

                        if (!qry.KnownField(qry.SingleField))
                        {
                            context.Error($"Query '{pqry}' query field '{qry.SingleField}' not defined for {Target(qry, dbstat)}");
                            qry.QryFields = "";
                            return new ReadResult(false, null, "", false);
                        }

                        if (iquery > 0 && (qry.Qlinks.Length == 0 || qry.Qlinks.IndexOfAny(lastoper.ToCharArray()) < 0))
                        {
                            context.Error($"Query link operator '{lastoper}' not supported by access method '{qry.Method}' for {Target(qry, dbstat)} allowed links are '{qry.LinksText}'");
                            return new ReadResult(false, null, "", false);
                        }

                        iquery++;
                        AddField(qry, lastoper, qry.SingleField, idstr, context);
                        lastoper = oper.Trim('\t', ' ', '\n', '\r');
                    }
                }
                else if (qry.QryFields.IndexOfAny([' ', '\t', '\n', '\r', ',', ';', '|']) >= 0)
                {
                    qry.QueryType = EmbossQueryType.Query;
                    SetQuery(qry, dbstat, env, context);
                    foreach (string id in qry.QryFields.Split([' ', '\t', '\n', '\r', ',', ';', '|'], StringSplitOptions.RemoveEmptyEntries))
                        AddIdFields(qry, id);
                }
                else
                {
                    qry.QueryType = EmbossQueryType.Entry;
                    SetQuery(qry, dbstat, env, context);
                    AddIdFields(qry, qry.QryFields);
                }
            }
            else
            {
                qry.QueryType = EmbossQueryType.All;
            }
        }
        else
        {
            qry.QueryType = EmbossQueryType.All;
        }

        if (qry.SetWildFlag() && qry.QueryType == EmbossQueryType.Entry)
            qry.QueryType = EmbossQueryType.Query;

        // a database definition that restricts its entries: a query of everything becomes a query of the restriction (first the organisms, by the field org or tax, then the namespaces)
        if (qry.QueryType == EmbossQueryType.All && qry.Organisms.Length > 0)
        {
            qry.QueryType = EmbossQueryType.Query;
            if (qry.KnownField("org"))
                qry.AddOr("org", qry.Organisms);
            else if (qry.KnownField("tax"))
                qry.AddOr("tax", qry.Organisms);
            else
                context.Error($"Query '{pqry}' query field 'org' or 'tax' not defined for {Target(qry, dbstat)}");
        }

        if (qry.QueryType == EmbossQueryType.All && qry.Namespace.Length > 0)
        {
            qry.QueryType = EmbossQueryType.Query;
            if (qry.KnownField("namespace"))
                qry.AddOr("namespace", qry.Namespace);
            else if (qry.KnownField("ns"))
                qry.AddOr("ns", qry.Namespace);
            else
                context.Error($"Query '{pqry}' query field 'ns' or 'namespace' not defined for {Target(qry, dbstat)}");
        }

        if (isSpecial)
        {
            if (asis)
                return new ReadResult(true, qry.Filename, "asis", true);
            // ftp and http: the text is read from a server; this port opens no connection, the replies are given by the run
            return ftp ? EmbossUrlAccess.Ftp(qry, context) : EmbossUrlAccess.Http(qry, env, context);
        }

        if (dbstat)
            return Access(qry, env, context);

        // a file name that ends with '|' is a command the library runs and reads the output of
        if (queryDb.EndsWith('|'))
        {
            qry.Filename = queryDb;
            return new ReadResult(true, PipeOutput(queryDb, context), queryDb, false);
        }

        // a file name with a possible query
        if (env.Matching?.Invoke(queryDb) is { Count: > 0 } matched)
        {
            // ajTextinAccessFile (ajTextinAccessOffset) of a wildcard: the files are read one after the other as one list file; the input keeps the wildcard as its file name
            qry.Filename = queryDb;
            if (qry.Fpos != 0)
                qry.QryFields = "";
            List<string> found = [.. matched.Select(n => env.Files(n) ?? "")];
            return new ReadResult(true, found[0], queryDb, false) { Texts = found, Names = matched };
        }

        string? text = env.Files(queryDb);
        if (text is not null)
        {
            qry.Filename = queryDb;
            if (qry.Fpos != 0)
            {
                // ajTextinAccessOffset: the file is opened and positioned at the byte offset
                qry.QryFields = "";
                return new ReadResult(true, text, queryDb, false);
            }

            return new ReadResult(true, text, queryDb, false);
        }

        context.Error($"Failed to open filename '{queryDb}'");
        return new ReadResult(false, null, "", false);
    }

    /// <summary>
    /// <c>ajFileNewInPipe</c>: the name less its final <c>|</c> is a command; the library runs it and reads its standard output as the file. The child
    /// of a command that cannot be run prints why and closes the pipe: the file is empty. This port runs no program: it gives that result for a command
    /// that cannot be run - one that is not among the executable programs of the run (<see cref="EmbossRunEnvironment.ExecutablePrograms"/>) or, when the
    /// run does not name them, one with a <c>:</c> (a query <c>db:id|id</c>) - and refuses every other command whose output the run does not give
    /// (<see cref="EmbossRunEnvironment.CommandOutputs"/>).
    /// </summary>
    /// <exception cref="NotSupportedException">The command may exist: its output is not known.</exception>
    internal static string PipeOutput(string name, EmbossFeatureReadContext context)
    {
        string command = name[..^1];
        if (EmbossRunEnvironment.Current.CommandOutputs is { } outputs && outputs.TryGetValue(command.Trim(), out var output))
            return output;
        string program = command.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries).FirstOrDefault() ?? "";
        var executable = EmbossRunEnvironment.Current.ExecutablePrograms;
        bool missing = EmbossRunEnvironment.Current.MissingPrograms?.Contains(program, StringComparer.Ordinal) ?? false;
        if (!missing && program.Length > 0 && (executable?.Contains(program, StringComparer.Ordinal) ?? !program.Contains(':', StringComparison.Ordinal)))
            throw new NotSupportedException($"The input name '{name}' ends with '|': the library runs it as a command, which this port does not do; give what it writes in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.CommandOutputs)}.");
        context.Error($"ajSysCreateInpipeC: execvp ('{command}', NULL) failed: 'No such file or directory'\n");
        return "";
    }

    // textAccessDirect: the files of the directory that match the file name (a wildcard) and are not excluded, read one after the other (the library lists the directory, so the order is the one of the file system;
    // this port sorts the names)
    private static ReadResult TextAccessDirect(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.Filename.Length == 0)
        {
            context.Error("DIRECT access: filename not specified");
            return new ReadResult(false, null, "", false);
        }

        string dir = qry.Directory.Length > 0 ? qry.Directory : ".";
        if (!dir.EndsWith('/'))
            dir += "/";
        var names = env.Directory(dir.TrimEnd('/')) ?? InstallationListing(dir, qry.Filename, env);
        if (names is null)
            return new ReadResult(false, null, "", false);
        var accepted = new List<string>();
        foreach (string n in names.Order(StringComparer.Ordinal))
        {
            if (n is "." or "..")
                continue;
            if (FilenameTestExclude(n, qry.Exclude, qry.Filename))
                accepted.Add(n);
        }

        var texts = new List<string>();
        var paths = new List<string>();
        foreach (string n in accepted)
        {
            string path = dir == "./" ? n : dir + n;
            string? t = env.Files(path);
            if (t is not null)
            {
                texts.Add(t);
                paths.Add(path);
            }
        }

        if (texts.Count == 0)
            return new ReadResult(false, null, "", false);
        return new ReadResult(true, texts[0], qry.Filename, false, qry.DbName) { Texts = texts, Names = paths };
    }

    // a directory of the installation: what the caller gives is its content, together with the two files the port holds; without it a definition has to name files that the port holds
    private static List<string>? InstallationListing(string dir, string include, EmbossQueryEnv env)
    {
        if (!dir.StartsWith(EmbossObo.InstallationDirectory, StringComparison.Ordinal))
            return null;
        if (EmbossRunEnvironment.Current.InstallationFiles is { } given)
        {
            string below = dir[EmbossObo.InstallationDirectory.Length..];
            string[] held = below == "data/" ? ["DRCAT.dat", "EDAM.obo"] : [];
            var entries = given.Keys.Where(k => k.StartsWith(below, StringComparison.Ordinal) && k.IndexOf('/', below.Length) < 0).Select(k => k[below.Length..]);
            return [.. entries.Union(held).Order(StringComparer.Ordinal)];
        }

        List<string> names = [.. include.Split([' ', '\t', ',', ';', '\n'], StringSplitOptions.RemoveEmptyEntries)];
        if (names.Count == 0 || names.Exists(n => n.AsSpan().IndexOfAny('*', '?') >= 0 || env.Files(dir + n) is null))
            throw new NotSupportedException($"The database reads the files '{include}' of the installation directory '{dir}', which are not all part of this port: give them in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.InstallationFiles)}.");
        return names;
    }

    // ajFilenameTestExclude: the name matches a pattern of the include list and none of the exclude list (patterns separated by blanks, commas, semicolons)
    private static bool FilenameTestExclude(string filename, string exclude, string include)
    {
        bool ret = false;
        char[] sep = [' ', '\t', ',', ';', '\n'];
        foreach (string token in include.Split(sep, StringSplitOptions.RemoveEmptyEntries))
        {
            if (EmbossWild.Match(filename, token))
                ret = true;
        }

        foreach (string token in exclude.Split(sep, StringSplitOptions.RemoveEmptyEntries))
        {
            if (EmbossWild.Match(filename, token))
                ret = false;
        }

        return ret;
    }

    private static readonly string[] DbTypes = ["N", "P", "Nucleotide", "Protein", "Sequence", "Nucfeatures", "Protfeatures", "Features", "Assembly", "Obo", "Refseq", "Resource", "Taxonomy", "Html", "Text", "Url", "Variation", "Xml", "Unknown"];

    // the data type of a database type name (namDbTypes): only the sequence types matter for a sequence input
    private static bool IsSequenceType(string type) => type.ToLowerInvariant() is "n" or "p" or "nucleotide" or "protein" or "sequence";

    // namVarResolve: a value that starts with $name gets the value of the variable (again and again)
    private static string VarResolve(EmbossQueryEnv env, string value)
    {
        var re = new Regex(@"^\$([a-zA-Z0-9_.]+)", RegexOptions.CultureInvariant);
        for (int guard = 0; guard < 100; guard++)
        {
            var m = re.Match(value);
            if (!m.Success)
                break;
            string v = env.Names?.Variable(m.Groups[1].Value) ?? "";
            value = v + value[m.Length..];
        }

        return value;
    }

    // namDbSetAttrStrC: an attribute of the definition, with its default; false when the database has no value and the default is empty
    private static bool DbAttr(EmbossQueryEnv env, EmbossDatabase db, string attribute, ref string target)
    {
        string value;
        if (db.Lists.TryGetValue(attribute, out var list))
        {
            var sb = new StringBuilder();
            char delim = ' ';
            foreach (string item in list)
            {
                foreach (string word in item.Split(' ', StringSplitOptions.RemoveEmptyEntries))
                {
                    if (word == "!")
                        break;
                    if (sb.Length > 0)
                    {
                        sb.Append(delim);
                        delim = ' ';
                    }

                    sb.Append(word);
                }

                delim = ';';
            }

            value = sb.ToString();
        }
        else if (db.Attributes.TryGetValue(attribute, out string? v))
        {
            if (v.Length == 0)
                return false;
            value = v;
        }
        else
        {
            return false;
        }

        target = VarResolve(env, value);
        return true;
    }

    // the type of the database in a message: a database without the attribute type leaves the string unset, which the library prints as <null>
    private static string DbTypeText(EmbossQuery qry) => qry.DbType.Length > 0 ? qry.DbType : "<null>";

    // ajNamDbData for the data type sequence
    private static bool NamDbData(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context, Func<string, bool> findFormat)
    {
        var db = env.Names?.Database(qry.DbName);
        if (db is null)
            return false;
        string liststr = "";
        if (DbAttr(env, db, "type", ref liststr))
        {
            qry.DbType = "";
            foreach (string token0 in liststr.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries))
            {
                string token = token0;
                if (token.Equals("n", StringComparison.OrdinalIgnoreCase))
                    token = "Nucleotide";
                else if (token.Equals("p", StringComparison.OrdinalIgnoreCase))
                    token = "Protein";
                else if (token.Equals("prot", StringComparison.OrdinalIgnoreCase))
                    token = "Protein";
                if (!DbTypes.Contains(token, StringComparer.OrdinalIgnoreCase))
                {
                    context.Error($"Database {qry.DbName} type '{token}' unknown");
                    continue;
                }

                if (qry.DataType == "unknown")
                    qry.DataType = DataTypeOf(token);                          // a text input takes the first type of the definition
                if (DataTypeOf(token) == qry.DataType)
                {
                    qry.DbType = token;
                    break;
                }
            }

            if (qry.DbType.Length == 0)
            {
                context.Error($"Database {qry.DbName} type(s) '{liststr}' do not match query type '{PrintedType(qry.DataType)}'");
                return false;
            }
        }

        if (qry.Formatstr.Length > 0)
        {
            if (!FormatTest(qry.Formatstr, qry.DbType))
            {
                context.Error($"Query format '{qry.Formatstr}' does not support datatype '{DbTypeText(qry)}'");
                return false;
            }
        }
        else if (DbAttr(env, db, "format", ref liststr))
        {
            bool ok = false;
            foreach (string token in liststr.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries))
            {
                if (FormatTest(token, qry.DbType))
                {
                    ok = true;
                    qry.Formatstr = token;
                }
            }

            if (!ok)
            {
                context.Error($"Database {qry.DbName} format(s) '{liststr}' do not support datatype '{DbTypeText(qry)}'");
                return false;
            }
        }

        string tmp = "";
        DatabaseAccess(qry, env, db);
        qry.DbAlias = DatabaseAlias(qry, env, db);
        if (DbAttr(env, db, "caseidmatch", ref tmp))
            qry.CaseId = ToBool(tmp);
        tmp = "";
        if (DbAttr(env, db, "hasaccession", ref tmp))
            qry.HasAcc = ToBool(tmp);
        return true;
    }

    // namSvrSetAttrStrC: a value of the definition of a server (the words of a list joined by blanks, up to a "!" in each item); false = none
    private static bool SvrAttr(EmbossQueryEnv env, EmbossDatabase server, string attribute, ref string target)
    {
        if (server.Lists.TryGetValue(attribute, out var list))
        {
            target = VarResolve(env, string.Join(' ', list.SelectMany(item => item.Split(' ', StringSplitOptions.RemoveEmptyEntries).TakeWhile(word => word != "!"))));
            return true;
        }

        if (server.Get(attribute) is not { Length: > 0 } value)
            return false;
        target = VarResolve(env, value);
        return true;
    }

    // the type names of a "type" attribute of a server or of one of its databases: a word that starts with n or p and does not end with "features" stands for Nucleotide or Protein
    private static IEnumerable<string> ServerTypes(string list) => list.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries).Select(token =>
        token.EndsWith("features", StringComparison.OrdinalIgnoreCase) ? token
        : token.StartsWith("n", StringComparison.OrdinalIgnoreCase) ? "Nucleotide"
        : token.StartsWith("p", StringComparison.OrdinalIgnoreCase) ? "Protein"
        : token);

    // ajNamSvrData: the attributes of the server, then those of its database. B09 WP113e
    private static bool NamSvrData(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (env.Names?.CachedServerDatabase(qry.DbName, qry.SvrName) is not { } found)
            return false;
        var (server, db) = found;
        string? list = null;                                        // liststr: every attribute that is read replaces it
        string testType = "unknown", saveType = "";
        bool Read(Func<EmbossDatabase, string, string?> read, EmbossDatabase table, string attribute)
        {
            if (read(table, attribute) is not { } value)
                return false;
            list = value;
            return true;
        }

        string? Server(EmbossDatabase table, string attribute)
        {
            string value = "";
            return SvrAttr(env, table, attribute, ref value) ? value : null;
        }

        string? Database(EmbossDatabase table, string attribute)
        {
            string value = "";
            return DbAttr(env, table, attribute, ref value) ? value : null;
        }

        // the first type of the data of the query; a query without a data type takes the first type, a text type before the others
        void TakeType(string token)
        {
            string type = DataTypeOf(token);
            if (qry.DataType == "unknown" && (testType == "unknown" || type == "text"))
                (testType, saveType) = (type, token);
            if (type == qry.DataType)
                qry.DbType = token;
        }

        Read(Server, server, "type");
        qry.DbType = "";
        foreach (string token in ServerTypes(list ?? ""))
        {
            if (!DbTypes.Contains(token, StringComparer.OrdinalIgnoreCase))
                throw new InvalidOperationException($"The reference program dies by a fault: the type '{token}' of the server '{qry.SvrName}' is unknown.");
            TakeType(token);
            if (qry.DbType.Length > 0)
                break;
        }

        if (qry.Formatstr.Length > 0)
        {
            if (qry.DbType.Length > 0 && qry.DbType != "unknown" && !FormatTest(qry.Formatstr, qry.DbType))
            {
                context.Error($"Query format '{qry.Formatstr}' does not support datatype '{qry.DbType}'");
                return false;
            }
        }
        else if (Read(Server, server, "format"))
        {
            bool ok = false;
            foreach (string token in list!.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries))
            {
                if (FormatTest(token, qry.DbType))
                    (ok, qry.Formatstr) = (true, token);
                if (saveType.Length > 0 && FormatTest(token, saveType))
                    (ok, qry.Formatstr) = (true, token);
            }

            if (!ok)
            {
                context.Error($"Server {qry.SvrName} format(s) '{list}' do not support datatype '{qry.DbType}'");
                return false;
            }
        }

        SvrAttr(env, server, "method", ref qry.Method);
        SvrAttr(env, server, "indexdirectory", ref qry.IndexDir);
        SvrAttr(env, server, "indexdirectory", ref qry.Directory);
        SvrAttr(env, server, "field", ref qry.DbFields);
        SvrAttr(env, server, "url", ref qry.DbUrl);
        SvrAttr(env, server, "proxy", ref qry.DbProxy);
        SvrAttr(env, server, "httpversion", ref qry.DbHttpVer);
        SvrAttr(env, server, "serverversion", ref qry.ServerVer);
        bool caseId = false, hasAcc = true;                         // the defaults of the two switches
        string flag = "";
        if (SvrAttr(env, server, "caseidmatch", ref flag))
            caseId = ToBool(flag);
        if (SvrAttr(env, server, "hasaccession", ref flag))
            hasAcc = ToBool(flag);

        if (Read(Database, db, "type"))
        {
            qry.DbType = "";
            foreach (string token in ServerTypes(list!))
            {
                if (!DbTypes.Contains(token, StringComparer.OrdinalIgnoreCase))
                {
                    context.Error($"Database {qry.DbName} type '{token}' unknown");
                    continue;
                }

                TakeType(token);
                if (qry.DbType.Length > 0)
                    break;
            }
        }

        if (qry.DataType == "unknown")
            (qry.DataType, qry.DbType) = (testType, saveType);
        if (qry.DbType.Length == 0)
        {
            context.Error($"Server {qry.SvrName} database '{qry.DbName}' type(s) '{list ?? "<null>"}' no match to query type '{PrintedType(qry.DataType)}'");
            return false;
        }

        if (qry.Formatstr.Length > 0)
        {
            if (qry.DbType != "unknown" && !FormatTest(qry.Formatstr, qry.DbType))
            {
                context.Error($"Query format '{qry.Formatstr}' does not support datatype '{qry.DbType}'");
                return false;
            }
        }
        else if (Read(Database, db, "format"))
        {
            string? format = list!.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries).FirstOrDefault(token => FormatTest(token, qry.DbType));
            if (format is null)
            {
                context.Error($"Server {qry.SvrName} database {qry.DbName} format(s) '{list}' do not support datatype '{qry.DbType}'");
                return false;
            }

            qry.Formatstr = format;
        }

        DatabaseAccess(qry, env, db);
        qry.CaseId = DbAttr(env, db, "caseidmatch", ref flag) ? ToBool(flag) : caseId;
        qry.HasAcc = DbAttr(env, db, "hasaccession", ref flag) ? ToBool(flag) : hasAcc;
        return true;
    }

    // the attributes of a database definition that say where and how its entries are read
    private static void DatabaseAccess(EmbossQuery qry, EmbossQueryEnv env, EmbossDatabase db)
    {
        DbAttr(env, db, "method", ref qry.Method);
        DbAttr(env, db, "app", ref qry.Application);
        DbAttr(env, db, "url", ref qry.DbUrl);
        DbAttr(env, db, "proxy", ref qry.DbProxy);
        DbAttr(env, db, "httpversion", ref qry.DbHttpVer);
        DbAttr(env, db, "serverversion", ref qry.ServerVer);
        DbAttr(env, db, "directory", ref qry.IndexDir);
        DbAttr(env, db, "indexdirectory", ref qry.IndexDir);
        DbAttr(env, db, "indexdirectory", ref qry.Directory);
        DbAttr(env, db, "directory", ref qry.Directory);
        DbAttr(env, db, "namespace", ref qry.Namespace);
        DbAttr(env, db, "organisms", ref qry.Organisms);
        DbAttr(env, db, "exclude", ref qry.Exclude);
        DbAttr(env, db, "filename", ref qry.Filename);
        if (!DbAttr(env, db, "field", ref qry.DbFields))
            DbAttr(env, db, "fields", ref qry.DbFields);
        DbAttr(env, db, "identifier", ref qry.DbIdentifier);
        DbAttr(env, db, "filters", ref qry.DbFilter);
        DbAttr(env, db, "return", ref qry.DbReturn);
    }

    /// <summary>The value of an attribute of a definition (<c>namDbSetAttrStrC</c>); null = none.</summary>
    internal static string? Attribute(EmbossQueryEnv env, EmbossDatabase db, string attribute)
    {
        string value = "";
        return DbAttr(env, db, attribute, ref value) ? value : null;
    }

    // ajStrToBool: Y, YES, T, TRUE, 1 (any case)
    private static bool ToBool(string s) => s.Length > 0 && (char.ToUpperInvariant(s[0]) is 'Y' or 'T' or '1');

    // namInformatTest: the format is one of the formats of the reader of the data type
    private static bool FormatTest(string format, string dbtype)
    {
        if (!DbTypes.Contains(dbtype, StringComparer.OrdinalIgnoreCase))
            return false;
        if (IsSequenceType(dbtype))
            return EmbossSeqin.FormatNameKnown(format);
        return EmbossNamTables.InputFormats.TryGetValue(DataTypeOf(dbtype), out var formats) && formats.Names.Contains(format, StringComparer.OrdinalIgnoreCase);
    }

    // the data type of a database type name (namDbTypes)
    private static string DataTypeOf(string dbtype) => EmbossNamTables.DbTypes.FirstOrDefault(t => t.Name.Equals(dbtype, StringComparison.OrdinalIgnoreCase)).DataType ?? "unknown";

    // ajNamQueryGetDatatypeC: the last database type name of a data type
    private static string TypeName(string dataType) => EmbossNamTables.DbTypes.Last(t => t.DataType == dataType).Name;

    // ajQueryGetDatatype: the table of names of the library lacks "refseq", so the types behind it get the name of the next one and the last ones read past its end
    private static string PrintedType(string dataType) => dataType switch
    {
        "refseq" => "resource",
        "resource" => "taxon",
        "taxon" => "text",
        "url" or "variation" or "xml" => "<null>",
        _ => dataType,
    };

    // ajNamDbQuery / ajNamFileQuery for a query that has fields; false when the library reports a definition it cannot use
    private static bool SetQuery(EmbossQuery qry, bool dbstat, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (!dbstat)
        {
            qry.SetFileQuery();
            return true;
        }

        if (qry.SetQuery)
            return true;
        qry.SetQuery = true;
        if (qry.InDrcat)
            return true;
        EmbossDatabase? db;
        if (qry.SvrName.Length > 0)
        {
            var found = env.Names!.CachedServerDatabase(qry.DbName, qry.SvrName);
            if (found is { } definitions)
                NamSvrQuery(qry, definitions.Server, env, context);
            db = found?.Database;
        }
        else
        {
            db = env.Names!.Database(qry.DbName);
        }

        if (db is null)
            return true;
        if (qry.DbType.Length == 0 && !NamDbData(qry, env, context, _ => true))
            return false;
        if (qry.QueryType == EmbossQueryType.All || (qry.QueryType == EmbossQueryType.Unknown && qry.Fields.Count == 0))
        {
            DbAttr(env, db, "methodall", ref qry.Method);
            DbAttr(env, db, "formatall", ref qry.Formatstr);
            DbAttr(env, db, "appall", ref qry.Application);
            qry.QueryType = EmbossQueryType.All;
        }
        else
        {
            DbAttr(env, db, "methodquery", ref qry.Method);
            DbAttr(env, db, "formatquery", ref qry.Formatstr);
            DbAttr(env, db, "appquery", ref qry.Application);
            if (qry.QueryType != EmbossQueryType.Query && !qry.SetWildFlag())
            {
                DbAttr(env, db, "methodentry", ref qry.Method);
                DbAttr(env, db, "formatentry", ref qry.Formatstr);
                DbAttr(env, db, "appentry", ref qry.Application);
                qry.QueryType = EmbossQueryType.Entry;
            }
            else
            {
                qry.QueryType = EmbossQueryType.Query;
            }
        }

        if (qry.Formatstr.Length == 0)
        {
            context.Error($"No format defined for database '{qry.DbName}'");
            return false;
        }

        if (qry.Method.Length == 0)
        {
            context.Error($"No access method for database '{qry.DbName}'");
            return false;
        }

        if (EmbossAccessMethods.Qlinks(qry.Method, qry.DataType) is not { } links)
        {
            context.Error($"Unknown access method '{qry.Method}' for database '{qry.DbName}'");
            return false;
        }

        (qry.Qlinks, qry.HasLinks) = (links, true);
        return true;
    }

    // ajNamSvrQuery: the access method, format and command of the server for the level of the query; a server without any is reported and the query goes on
    private static void NamSvrQuery(EmbossQuery qry, EmbossDatabase server, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.QueryType == EmbossQueryType.All || (qry.QueryType == EmbossQueryType.Unknown && qry.Fields.Count == 0))
        {
            SvrAttr(env, server, "methodall", ref qry.Method);
            SvrAttr(env, server, "formatall", ref qry.Formatstr);
            SvrAttr(env, server, "appall", ref qry.Application);
            qry.QueryType = EmbossQueryType.All;
        }
        else
        {
            SvrAttr(env, server, "methodquery", ref qry.Method);
            SvrAttr(env, server, "formatquery", ref qry.Formatstr);
            SvrAttr(env, server, "appquery", ref qry.Application);
            if (qry.QueryType != EmbossQueryType.Query && !qry.SetWildFlag())
            {
                SvrAttr(env, server, "methodentry", ref qry.Method);
                SvrAttr(env, server, "formatentry", ref qry.Formatstr);
                SvrAttr(env, server, "appentry", ref qry.Application);
                qry.QueryType = EmbossQueryType.Entry;
            }
            else
            {
                qry.QueryType = EmbossQueryType.Query;
            }
        }

        if (qry.Method.Length == 0)
            context.Error($"No access method for server '{qry.SvrName}'");
    }

    // ajNamDbGetDbalias: the "dbalias" of the definition, else the name in lower case
    private static string DatabaseAlias(EmbossQuery qry, EmbossQueryEnv env, EmbossDatabase db)
    {
        string alias = "";
        return DbAttr(env, db, "dbalias", ref alias) && alias.Length > 0 ? alias : qry.DbName.ToLowerInvariant();
    }

    // the name a method of a server:database query asks for. The methods that look the database up among those of the configuration end the run unless the configuration has one of that name too.
    private static void ServerAlias(EmbossQuery qry, EmbossQueryEnv env)
    {
        switch (qry.Method)
        {
            case "entrez" or "dbfetch" or "srswww":
                if (env.Names!.CachedServerDatabase(qry.DbName, qry.SvrName) is not { } found)
                    return;
                string alias = "";
                if (qry.Method != "entrez")
                    alias = DatabaseAlias(qry, env, found.Database);
                else if (!DbAttr(env, found.Database, "dbalias", ref alias) || alias.Length == 0)
                    alias = qry.DbName;                              // textAccessEntrez keeps the case of the name
                qry.DbAlias = alias;
                break;
            case "seqhound" or "mrs" or "mrs3" or "mrs4" or "emboss" or "embosstax" or "obda" or "srs" or "srsfasta":
                var db = env.Names!.Database(qry.DbName)
                    ?? throw new EmbossFatalException($"\n   EMBOSS An error in ajnam.c at line 8344:\n{qry.DbName} is not a known database");
                qry.DbAlias = DatabaseAlias(qry, env, db);
                break;
        }
    }

    // the access method of the database of a query (textDbMethods and the methods of the data type)
    private static ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.SvrName.Length > 0)
            ServerAlias(qry, env);
        switch (qry.Method)
        {
            case "direct":
                return TextAccessDirect(qry, env, context);
            case "emboss":
                return EmbossIndexAccess.Emboss(qry, env, context);
            case "embosstax" when qry.DataType == "taxon":
                return EmbossIndexAccess.Emboss(qry, env, context, references: true);
            case "urlonly" when qry.DataType == "url":
                // urlAccessUrlonly: nothing is fetched; a query without fields is refused
                return new ReadResult(qry.Fields.Count > 0, null, "", false, qry.DbName);
            case "emblcd":
                return EmbossCdAccess.Access(qry, env, context);
            case "gcg" when qry.DataType is "sequence" or "features":
                return EmbossSeqAccess.GcgAccess(qry, env, context);
            case "embossgcg" when qry.DataType is "sequence" or "features":
                return EmbossSeqAccess.EmbossGcgAccess(qry, env, context);
            case "blast" when qry.DataType == "sequence":
                return EmbossSeqAccess.BlastAccess(qry, env, context);
            case "biomart" when qry.DataType == "sequence":
                return EmbossMartAccess.Access(qry, env, context);
            case "das" when qry.DataType == "sequence":
                return EmbossDasAccess.Access(qry, env, context);
            case "das" when qry.DataType == "features":
                return EmbossDasAccess.Features(qry, env, context);
            case "chado" when qry.DataType == "features":
                return EmbossChadoAccess.Access(qry, env, context);
            case "ensembl" or "ensemblgenomes" when qry.DataType == "sequence":
                return EmbossEnsemblAccess.Access(qry, env, context);
            case "sql" when qry.DataType == "sequence":
                return EmbossSqlAccess.Access(qry, env, context);
            case "app" or "external":
                return EmbossTextAccess.Application(qry, context);
            case "srs" or "srsfasta":
                return EmbossTextAccess.Srs(qry, context);
            case "url":
                return EmbossTextAccess.Url(qry, env, context);
        }

        // the methods that ask a server or read an OBDA index: for every data type, sequences included
        if (EmbossTextAccess.Remote(qry, env, context) is { } remote)
            return remote;

        if (EmbossAccessMethods.Qlinks(qry.Method, qry.DataType) is not null || qry.DataType is "unknown" or "text")
            throw new NotSupportedException($"The database access method '{qry.Method}' is not implemented by this port.");
        if (qry.DataType == "sequence")
        {
            context.Error($"sequence access method '{qry.Method}' not found");
            return new ReadResult(false, null, "", false);
        }

        // the reader of a data type looks its method up and calls what it finds without a test
        throw new InvalidOperationException($"The reference program dies by a fault here: the database '{qry.DbName}' has no access method '{qry.Method}' for its data.");
    }

    // the end of the messages about a query: "database 'name'" or "datatype 'sequence'"
    private static string Target(EmbossQuery qry, bool dbstat) => dbstat ? $"database '{qry.DbName}'" : $"datatype '{PrintedType(qry.DataType)}'";

    private static void AddIdFields(EmbossQuery qry, string id)
    {
        qry.AddOr("id", id);
        if (qry.HasAcc && qry.KnownField("acc"))
            qry.AddElse("acc", id);
        if (qry.KnownField("sv"))
            qry.AddElse("sv", id);
    }

    private static void AddField(EmbossQuery qry, string oper, string field, string wild, EmbossFeatureReadContext context)
    {
        switch (oper.Length > 0 ? oper[0] : '\0')
        {
            case '|':
                qry.AddOr(field, wild);
                break;
            case '&':
                qry.AddAnd(field, wild);
                break;
            case '!':
                qry.AddNot(field, wild);
                break;
            case '^':
                qry.AddEor(field, wild);
                break;
            default:
                context.Error($"bad query syntax: unknown operator '{oper}'");
                break;
        }
    }

    // ajResourceNewDrcat: the entry of the data resource catalogue with the identifier or alternative identifier "name", read through the database drcat of the configuration (ajResourceinNewDrcat forces the method
    // emboss; methodquery replaces it). When the access fails before it has answered the query, the reader parses "drcat:name" once more and calls the method again: reparsed.
    private static EmbossResource? NewDrcat(string name, EmbossQueryEnv env, EmbossFeatureReadContext context, out bool reparsed)
    {
        reparsed = false;
        var names = env.Names ?? EmbossObo.Standard;
        var catalogue = new EmbossQueryEnv
        {
            Files = file => env.Files(file) ?? EmbossObo.File(file),
            Names = names,
            IsDatabase = names.IsDatabase,
            IsServer = names.IsServerName,
            Directory = env.Directory,
            Matching = env.Matching,
        };
        var input = new EmbossDataInput("resource", new EmbossDataEnvironment
        {
            Query = catalogue,
            Context = context,
            Files = catalogue.Files,
            Matching = pattern => catalogue.Matching?.Invoke(pattern) ?? [],
            SequenceLength = _ => null,
        });
        var qry = input.Textin.Query;
        qry.DataType = "resource";
        qry.DbName = "drcat";
        input.Textin.Qry = "drcat:" + name;
        if (!NamDbData(qry, catalogue, context, _ => true))
            throw new EmbossFatalException($"Died: ajResourceinNewDrcat '{name}' failed to find drcat");
        qry.AddOr("id", name);
        qry.AddOr("acc", name);
        qry.Formatstr = input.Textin.Formatstr = "drcat";
        qry.Method = "emboss";
        if (!SetQuery(qry, true, catalogue, context))
            throw new EmbossFatalException($"Died: ajResourceinNewDrcat '{name}' failed to set querytype");

        int before = context.Messages.Count;
        var result = Access(qry, catalogue, context);
        if (result.Ok)
            return input.ReadAccessed(result) ? input.Entry.Resource : null;
        if (qry.QryDone)
            return null;                                                    // the reader parses no query that is done

        reparsed = true;
        // the second call of the method: an index that has been opened answers nothing more, the others report what they reported before
        if (qry.Method != "emboss" && !(qry.Method == "emblcd" && qry.IndexDir.Length > 0))
            context.Messages.AddRange(context.Messages.Skip(before).ToList());
        return null;
    }

    // queryDbfind: a defined database, an existing file, else the data resource catalogue (DRCAT): the entry must have a query line whose format the reader knows (ajResourceGetDbdata)
    private static bool DbFind(ref string db, EmbossQueryEnv env, EmbossQuery qry, Func<string, bool> findFormat, EmbossFeatureReadContext context, out bool dbstat, out bool drcatstat, out bool reparsed)
    {
        dbstat = false;
        drcatstat = false;
        reparsed = false;
        bool ret = false;
        if (RegDb.IsMatch(db))
        {
            dbstat = true;
            string alias = db;
            if (env.QuerySvr.Length > 0)
            {
                // is it server:dbname: a database of the cache file of the server
                dbstat = env.Names is { } definitions && definitions.AliasServer(ref db, env.QuerySvr, context);
            }
            else if (env.Names is { } names && names.AliasDatabase(ref alias))
            {
                db = alias;
            }
            else
            {
                if (env.Files(db) is not null)
                {
                    ret = true;
                    dbstat = false;
                }
                else
                {
                    var drcat = NewDrcat(db, env, context, out reparsed);
                    if (reparsed)
                    {
                        // the query "drcat:name" has been parsed in between: the statics of the parser now name the catalogue
                        db = "drcat";
                        env.QueryChr = ":";
                    }

                    if (drcat is not null && GetDbdata(drcat, qry, findFormat))
                        drcatstat = true;
                    else
                        dbstat = false;
                }
            }
        }

        if (dbstat || ret)
            return true;
        // ajFilewildnameExists: the standard input and the output of a command (a name that ends with '|') always exist
        if (db == "stdin" || db.EndsWith('|') || env.Files(db) is not null || env.Matching?.Invoke(db) is { Count: > 0 })
        {
            ret = true;
            dbstat = false;
        }

        return ret;
    }

    // ajResourceGetDbdata for a sequence query: the method is url, the query is an entry query, and the last query line whose format (or the EDAM term of its format) the reader knows gives the format and the URL
    private static bool GetDbdata(EmbossResource resource, EmbossQuery qry, Func<string, bool> findFormat)
    {
        qry.InDrcat = true;
        qry.DbType = TypeName(qry.DataType);
        qry.Method = qry.DataType == "url" ? "urlonly" : "url";
        qry.QueryType = EmbossQueryType.Entry;
        qry.HasAcc = false;
        bool ret = false;
        if (qry.DataType == "url")
        {
            foreach (var q in resource.Query.Where(q => q.FormatTerm == "2331"))
            {
                qry.Formatstr = q.FormatTerm;
                qry.DbUrl = q.Url;
                ret = true;
            }

            if (ret)
                qry.Resource = resource;
            return ret;
        }

        foreach (var q in resource.Query)
        {
            if (qry.DataType != "sequence" && q.Datatype == "None" && q.Format.Length == 0 && q.Url.Length == 0)
                continue;                                                      // "Query None" is no query line
            if (findFormat(q.Format))
            {
                qry.Formatstr = q.Format;
                qry.DbUrl = q.Url;
                ret = true;
            }

            if (q.FormatTerm.Length > 0 && findFormat(q.FormatTerm))
            {
                qry.Formatstr = q.FormatTerm;
                qry.DbUrl = q.Url;
                ret = true;
            }
        }

        return ret;
    }

    /// <summary><c>ajStrTokenAssignC</c> + <c>ajStrTokenNextParseDelimiters</c>.</summary>
    private sealed class DelimTokens
    {
        private readonly string _s, _delims;
        private int _pos;

        public DelimTokens(string s, string delims)
        {
            _s = s;
            _delims = delims;
            while (_pos < _s.Length && _delims.Contains(_s[_pos], StringComparison.Ordinal))
                _pos++;
        }

        public bool Next(out string token, out string delim)
        {
            token = delim = "";
            if (_pos >= _s.Length)
            {
                _pos = 0;
                while (_pos < _s.Length && _delims.Contains(_s[_pos], StringComparison.Ordinal))
                    _pos++;
                _pos = _s.Length + 1;
                return false;
            }

            int start = _pos;
            while (_pos < _s.Length && !_delims.Contains(_s[_pos], StringComparison.Ordinal))
                _pos++;
            token = _s[start.._pos];
            start = _pos;
            while (_pos < _s.Length && _delims.Contains(_s[_pos], StringComparison.Ordinal))
                _pos++;
            delim = _s[start.._pos];
            return true;
        }
    }
}
