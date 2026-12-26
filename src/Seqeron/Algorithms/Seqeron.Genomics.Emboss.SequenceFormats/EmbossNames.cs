// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2325, S1172

using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>A database definition of the EMBOSS configuration (<c>DBNAME name [ attribute: value ... ]</c>): the attributes by name in lower case; the list attributes (<c>field</c>, <c>example</c>, <c>special</c>, <c>edam*</c>, <c>taxon</c>) keep every value.</summary>
public sealed class EmbossDatabase(string name)
{
    public string Name { get; } = name;

    /// <summary>The single-value attributes (<c>format method type directory filename fields ...</c>).</summary>
    public Dictionary<string, string> Attributes { get; } = [];

    /// <summary>The attributes that can be given more than once.</summary>
    public Dictionary<string, List<string>> Lists { get; } = [];

    /// <summary>The short name of the definition file (<c>standard</c>, <c>user</c>, or the name of an included file without its directory): <c>NamPEntry.file</c>.</summary>
    public string Defined { get; init; } = "user";

    public string? Get(string attribute) => Attributes.GetValueOrDefault(attribute);

    /// <summary>The entry a finished definition is stored as: the attribute table that "[" opened (null when there was none) under the name of the definition.</summary>
    internal static EmbossDatabase Stored(string name, string defined, EmbossDatabase? table)
    {
        var entry = new EmbossDatabase(name) { Defined = defined };
        foreach (var (key, value) in table?.Attributes ?? [])
            entry.Attributes[key] = value;
        foreach (var (key, values) in table?.Lists ?? [])
            entry.Lists[key] = values;
        return entry;
    }
}

/// <summary>
/// The EMBOSS configuration (<c>ajnam.c</c>: <c>namProcessFile</c> / <c>namListParse</c> of a file such as <c>.embossrc</c> or <c>emboss.default</c>): the words of the file, the variables of <c>SET</c> / <c>ENV</c> (resolved in the values as <c>$name</c>,
/// <c>ajNamResolve</c>), the aliases and the <c>DBNAME</c> definitions (<c>ajNamDatabase</c>, <c>ajNamAliasDatabase</c>, <c>ajNamDbData</c>). A5-8c3h, B09 F256.
/// </summary>
public sealed partial class EmbossNames
{
    /// <summary>The attributes of a database definition (<c>namDbAttrs</c>): name and whether it takes a list of values.</summary>
    private static readonly (string Name, bool List)[] DbAttrs =
    [
        ("format", false), ("method", false), ("type", false), ("accession", false), ("app", false), ("appall", false), ("appentry", false), ("appquery", false), ("caseidmatch", false), ("comment", false), ("dbalias", false),
        ("directory", false), ("example", true), ("exclude", false), ("field", true), ("fields", false), ("filters", false), ("filename", false), ("formatall", false), ("formatentry", false), ("formatquery", false),
        ("hasaccession", false), ("httpversion", false), ("identifier", false), ("indexdirectory", false), ("methodall", false), ("methodentry", false), ("methodquery", false), ("namespace", false), ("organisms", false),
        ("proxy", false), ("query", false), ("release", false), ("return", false), ("sequence", false), ("serverversion", false), ("special", true), ("url", false), ("view", false), ("edamdat", true), ("edamfmt", true),
        ("edamid", true), ("edamtpc", true), ("taxon", true),
    ];

    // the attributes of a server definition (namSvrAttrs) and of a resource definition (namRsAttrs)
    private static readonly string[] SvrAttrs =
    [
        "method", "type", "cachedirectory", "cachefile", "accession", "app", "appall", "appentry", "appquery", "caseidmatch", "comment", "directory", "field", "filters", "format", "formatall", "formatentry", "formatquery", "hasaccession", "httpversion", "identifier",
        "indexdirectory", "methodall", "methodentry", "methodquery", "proxy", "query", "return", "sequence", "serverversion", "special", "url", "view", "edamdat", "edamfmt", "edamid", "edamtpc", "taxon",
    ];

    private static readonly string[] RsAttrs = ["type", "release", "pagesize", "secpagesize", "cachesize", "seccachesize", "fields", "value"];

    private static readonly Regex VarExp = new(@"^\$([A-Za-z0-9_]+)", RegexOptions.CultureInvariant);

    private readonly Dictionary<string, string> _vars = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, string> _aliases = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, EmbossDatabase> _databases = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, EmbossDatabase> _servers = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, Dictionary<string, string>> _resources = new(StringComparer.OrdinalIgnoreCase);
    private Func<string, EmbossNamFile?> _open = _ => null;
    private readonly HashSet<string> _included = new(StringComparer.Ordinal);
    private string _fileName = ".embossrc";
    private string _shortName = "user";
    private bool _ifNow = true;
    private readonly Stack<bool> _ifStack = new();

    /// <summary>The messages the library printed while reading the definitions (<c>Warning: ...</c>, <c>Error: ...</c>).</summary>
    public List<string> Messages { get; } = [];

    /// <summary><c>namErrorCount</c>: the errors of the definitions; the program stops ("Died: Error(s) in configuration files") when there are any.</summary>
    public int ErrorCount { get; private set; }

    /// <summary><c>ajNamServer</c>: a defined server.</summary>
    public bool IsServerName(string name) => _servers.ContainsKey(name);

    private int _line = 1;

    // namError: ajErr("File %S line %d: %S")
    /// <summary><c>namDoValid</c> (<c>ajNamSetControl("namvalid")</c>: <c>showdb</c>): every definition is validated when it is stored (<c>namValid</c>), its errors are messages and stop the program.</summary>
    public bool Validate { get; private set; }

    private static readonly string[] DbStrAttrs =
    [
        "format", "method", "type", "accession", "app", "appall", "appentry", "appquery", "comment", "dbalias", "directory", "exclude", "fields", "filters", "filename", "formatall", "formatentry", "formatquery", "httpversion",
        "identifier", "indexdirectory", "methodall", "methodentry", "methodquery", "namespace", "organisms", "proxy", "query", "release", "return", "sequence", "serverversion", "url", "view",
    ];

    private static readonly string[] SvrStrAttrs =
    [
        "method", "type", "cachedirectory", "cachefile", "accession", "app", "appall", "appentry", "appquery", "comment", "directory", "filters", "format", "formatall", "formatentry", "formatquery", "httpversion", "identifier",
        "indexdirectory", "methodall", "methodentry", "methodquery", "proxy", "query", "return", "sequence", "serverversion", "url", "view",
    ];

    private static string[] Tokens(string? text) => text is null ? [] : text.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries);

    // namInformatTest: the data type of the type name (the table is case insensitive) and the formats of its library; the EDAM identifier is compared with case
    private static bool InformatTest(string format, string? dbtype)
    {
        var type = dbtype is null ? default : EmbossNamTables.DbTypes.FirstOrDefault(t => string.Equals(t.Name, dbtype, StringComparison.OrdinalIgnoreCase));
        if (type.Name is null || !EmbossNamTables.InputFormats.TryGetValue(type.DataType, out var formats))
            return false;
        return formats.Names.Any(n => string.Equals(n, format, StringComparison.OrdinalIgnoreCase)) || formats.Obo.Contains(format, StringComparer.Ordinal);
    }

    // namAccessTest: the methods of the data type text are known for every type, then those of the data type of the type name (case sensitive)
    private static bool AccessTest(string method, string? dbtype)
    {
        if (EmbossNamTables.AccessMethods["text"].Contains(method, StringComparer.Ordinal))
            return true;
        var type = dbtype is null ? default : EmbossNamTables.DbTypes.FirstOrDefault(t => string.Equals(t.Name, dbtype, StringComparison.OrdinalIgnoreCase));
        return type.Name is not null && EmbossNamTables.AccessMethods.TryGetValue(type.DataType, out var methods) && methods.Contains(method, StringComparer.Ordinal);
    }

    // namValidDatabase / namValidServer / namValidResource (the variables and aliases have no attribute tables: nothing to test)
    private void ValidateEntry(ParseType type, string name, IReadOnlyDictionary<string, string>? attrs)
    {
        if (attrs is null)
        {
            NamError($"{(type == ParseType.Svr ? "Server" : type == ParseType.Resource ? "Resource" : "Database")} '{name}' has no list of valid attributes");
            return;
        }

        string? dbtype = attrs.GetValueOrDefault("type");
        int iattr = 0;
        bool hasformat = false, hasmethod = false, hastype = false;
        string kind = type == ParseType.Svr ? "Server" : "Database";
        if (type == ParseType.Resource)
        {
            if (!attrs.Keys.Any(k => RsAttrs.Contains(k, StringComparer.Ordinal)))
                NamError($"Resource '{name}' has no attributes");
            return;
        }

        foreach (string attr in type == ParseType.Svr ? SvrStrAttrs : DbStrAttrs)
        {
            if (!attrs.TryGetValue(attr, out string? value))
                continue;
            iattr++;
            if (attr.StartsWith("format", StringComparison.Ordinal))
            {
                hasformat = true;
                if (type == ParseType.Svr)
                {
                    if (!InformatTest(value, dbtype))
                        NamError($"Database '{name}' {attr}: '{value}' unknown");
                }
                else
                {
                    foreach (string typetoken in Tokens(dbtype))
                    {
                        if (!Tokens(value).Any(t => InformatTest(t, typetoken)))
                            NamError($"Database '{name}' {attr}: '{value}' unknown for type '{typetoken}'");
                    }
                }
            }

            if (attr.StartsWith("method", StringComparison.Ordinal))
            {
                hasmethod = true;
                if (type == ParseType.Svr)
                {
                    foreach (string typetoken in Tokens(dbtype))
                    {
                        if (!AccessTest(value, typetoken))
                            NamError($"Server '{name}' {attr}: '{value}' unknown");
                    }
                }
                else
                {
                    foreach (string typetoken in Tokens(dbtype))
                    {
                        if (!Tokens(value).Any(_ => AccessTest(value, typetoken)))
                            NamError($"Database '{name}' {attr}: '{value}' unknown for type '{typetoken}'");
                    }
                }
            }

            if (attr.StartsWith("type", StringComparison.Ordinal))
            {
                hastype = true;
                bool oktype;
                if (type == ParseType.Svr)
                    oktype = EmbossNamTables.DbTypes.Any(t => value.AsSpan().IndexOfAny(t.Name) >= 0);                  // ajStrFindAnyC: any character of the type name
                else
                    oktype = Tokens(value).Any(tok => EmbossNamTables.DbTypes.Any(t => string.Equals(tok, t.Name, StringComparison.OrdinalIgnoreCase)));
                if (!oktype)
                    NamError($"{kind} '{name}' {attr}: '{value}' unknown");
            }
        }

        if (iattr == 0)
            NamError($"{kind} '{name}' has no attributes");
        if (!hasformat && type == ParseType.Db)
            NamError($"Database '{name}' has no format definition");
        if (!hastype)
            NamError($"Database '{name}' has no type definition");
        if (!hasmethod)
            NamError($"Database '{name}' has no access method definition");
    }

    private void NamError(string message)
    {
        ErrorCount++;
        Messages.Add($"Error: File {_fileName} line {_line}: {message}");
    }

    /// <summary>The definitions in the text of the files (in the order the library reads them: later definitions of a name replace earlier ones).</summary>
    public static EmbossNames Parse(params string[] texts) => Parse(null, null, texts);

    /// <summary>The definitions in the texts of the files; <paramref name="files"/> gives the files that <c>INCLUDE</c> names (null when there are none), <paramref name="fileName"/> is the name of the files in the messages.</summary>
    public static EmbossNames Parse(Func<string, string?>? files, string? fileName, params string[] texts)
    {
        var names = Create(Lookup(files));
        foreach (string text in texts)
        {
            names._fileName = fileName ?? ".embossrc";
            names.ProcessFile(text);
        }

        return names;
    }

    // the INCLUDE files of a parse of texts: found by their names
    // a file of the work directory (the cache file of a server in .embossdata) is given by its name below it
    private static Func<string, EmbossNamFile?> Lookup(Func<string, string?>? files) => name =>
        files?.Invoke(name.StartsWith(EmbossConfigurationFiles.WorkDirectory + "/", StringComparison.Ordinal) ? name[(EmbossConfigurationFiles.WorkDirectory.Length + 1)..] : name) is { } text ? new EmbossNamFile(name, text) : null;

    // ajNamInit: the variables the library sets itself (the installation was built with MySQL and PostgreSQL and without Axis2C)
    private static EmbossNames Create(Func<string, EmbossNamFile?> open)
    {
        var names = new EmbossNames { _open = open };
        names._vars["emboss_sql"] = "1";
        names._vars["emboss_mysql"] = "1";
        names._vars["emboss_postgresql"] = "1";
        return names;
    }

    /// <summary>
    /// The configuration the library always has: the definitions of <c>emboss.standard</c> of the installation (the ontologies, the taxonomy and the data resource catalogue as databases, the public servers; <c>$emboss_standard</c> is the installation
    /// directory) read first, then the texts of the user's files (B09 WP67, F309).
    /// </summary>
    public static EmbossNames ParseWithStandard(Func<string, string?>? files, string? fileName, params string[] texts)
    {
        var names = Create(Lookup(files));
        names._vars["emboss_standard"] = EmbossNamDisk.Installation;
        names._fileName = "emboss.standard";
        names._shortName = "standard";
        names.ProcessFile(EmbossDrcat.ReadResource("emboss.standard.gz"));
        names._shortName = "user";
        foreach (string text in texts)
        {
            names._fileName = fileName ?? ".embossrc";
            names.ProcessFile(text);
        }

        return names;
    }

    /// <summary>
    /// The configuration of a run (<c>ajNamInit</c>): <c>emboss.standard</c> of the installation, then the user's files in the order the library reads them, each with its own name in the messages and its short name (<c>special</c> for the file
    /// of the directory <c>EMBOSSRC</c>, <c>user</c> for <c>$HOME/.embossrc</c>); a later definition of a variable replaces an earlier one (B09 WP110d, F434).
    /// </summary>
    public static EmbossNames ParseFilesWithStandard(Func<string, string?>? files, IEnumerable<(string FileName, string ShortName, string Text)> texts, bool validate = false) =>
        ParseFiles(Lookup(files), texts, validate);

    // the configuration of a run whose files are opened as the library opens them (EmbossNamDisk)
    internal static EmbossNames ParseFiles(Func<string, EmbossNamFile?> open, IEnumerable<(string FileName, string ShortName, string Text)> texts, bool validate)
    {
        var names = Create(open);
        names.Validate = validate;
        names._vars["emboss_standard"] = EmbossNamDisk.Installation;
        names._fileName = "emboss.standard";
        names._shortName = "standard";
        names.ProcessFile(EmbossDrcat.ReadResource("emboss.standard.gz"));
        try
        {
            foreach (var (fileName, shortName, text) in texts)
            {
                names._fileName = fileName;
                names._shortName = shortName;
                names.ProcessFile(text);
            }
        }
        catch (EmbossProgramFatalException e)
        {
            // the messages the library had printed come in front of the fatal error
            throw new EmbossProgramFatalException(EmbossRunResult.Join(names.Messages) + e.Message);
        }

        return names;
    }

    /// <summary>The attributes of a <c>RESOURCE</c> definition by its name (<c>ajNamRsAttrValueS</c>, the known values of a list); null when there is none.</summary>
    internal IReadOnlyDictionary<string, string>? Resource(string name) => _resources.TryGetValue(name, out var resource) ? resource : null;

    /// <summary>The names of the defined databases as defined (<c>ajNamListListDatabases</c>; the caller sorts them).</summary>
    public List<string> DatabaseNames() => [.. _databases.Values.Select(d => d.Name)];

    /// <summary><c>ajNamDatabase</c>: the name is a defined database (any case).</summary>
    public bool IsDatabase(string name) => _databases.ContainsKey(name);

    /// <summary><c>ajNamListFindAliases</c>: the names of the aliases whose value is the (lower-cased) database name, in the order of <c>ajStrVcmp</c>.</summary>
    public IReadOnlyList<string> FindAliases(string dbname)
    {
        string test = dbname.ToLowerInvariant();
        var found = _aliases.Where(kv => kv.Value == test).Select(kv => kv.Key).ToList();
        found.Sort(StringComparer.Ordinal);
        return found;
    }

    /// <summary><c>ajNamAliasDatabase</c>: the name is a database, or an alias of one (the alias chain is followed).</summary>
    public bool AliasDatabase(ref string name)
    {
        if (_databases.ContainsKey(name))
            return true;
        string tryname = name;
        var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        while (_aliases.TryGetValue(tryname, out string? alias))
        {
            if (!seen.Add(tryname))
                throw new InvalidOperationException($"The reference program never stops on the aliases of '{name}': they lead back to '{tryname}' without reaching a database.");
            if (_databases.ContainsKey(alias))
            {
                name = alias;
                return true;
            }

            tryname = alias;
        }

        return false;
    }

    /// <summary>The definition of a database (the name as defined, any case); null when there is none.</summary>
    public EmbossDatabase? Database(string name) => _databases.GetValueOrDefault(name);

    /// <summary><c>ajNamGetValueS</c> of a variable (any case).</summary>
    public string? Variable(string name) => _vars.GetValueOrDefault(name);

    /// <summary><c>ajNamResolve</c>: a value that starts with <c>$name</c> gets the value of the variable (an unknown one is dropped with a warning).</summary>
    public string Resolve(string value)
    {
        var m = VarExp.Match(value);
        if (!m.Success)
            return value;
        string rest = value[m.Length..];
        if (_vars.TryGetValue(m.Groups[1].Value, out string? v))
            return v + rest;
        Messages.Add($"Warning: Variable unknown in '{value}'");
        return rest;
    }

    private static int DbAttr(string name)
    {
        string lower = name.ToLowerInvariant();
        int found = 0, j = -1;
        for (int i = 0; i < DbAttrs.Length; i++)
        {
            if (DbAttrs[i].Name == lower)
                return i;
            if (DbAttrs[i].Name.StartsWith(lower, StringComparison.Ordinal))
            {
                found++;
                j = i;
            }
        }

        return found == 1 ? j : -1;
    }

    private static bool IsDbname(string name)
    {
        if (name.Length < 2 || !char.IsAsciiLetter(name[0]))
            return false;
        foreach (char c in name.AsSpan(1))
        {
            if (!char.IsAsciiLetterOrDigit(c) && c != '_')
                return false;
        }

        return true;
    }

    // the lines of a file as ajReadlineTrim gives them: without the newline and one carriage return before it
    private static List<string> Lines(string text)
    {
        var lines = text.Split('\n').ToList();
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        for (int i = 0; i < lines.Count; i++)
        {
            if (lines[i].EndsWith('\r'))
                lines[i] = lines[i][..^1];
        }

        return lines;
    }

    // the words of the lines (namProcessFile, namSvrCacheParse): blanks split, a quote opens a part that the parse joins again, "]" is a word of its own; the counts are the number of words before each line
    private static (List<string> Words, Queue<int> Counts) SplitWords(IEnumerable<string> lines)
    {
        var words = new List<string>();
        var counts = new Queue<int>();
        var word = new StringBuilder();
        char quote = '\0';
        foreach (string line in lines)
        {
            counts.Enqueue(words.Count);                                   // the number of words before the line
            if (line.Length == 0 || line[0] == '#')
                continue;
            foreach (char c in line)
            {
                if (c is ' ' or '\t')
                {
                    if (word.Length > 0)
                    {
                        words.Add(word.ToString());
                        word.Clear();
                    }

                    continue;
                }

                if (c is '\'' or '"')
                {
                    word.Append(c);
                    if (quote != '\0')
                    {
                        if (quote == c)
                            quote = '\0';
                    }
                    else
                    {
                        quote = c;
                    }
                }
                else if (quote == '\0' && word.Length > 0 && c == ']')
                {
                    words.Add(word.ToString());
                    word.Clear();
                    words.Add("]");
                }
                else
                {
                    word.Append(c);
                }
            }

            if (word.Length > 0)
            {
                words.Add(word.ToString());
                word.Clear();
            }
        }

        counts.Enqueue(words.Count);
        return (words, counts);
    }

    // namProcessFile: the words of the file and their parse. Returns false when the file had errors.
    private bool ProcessFile(string text)
    {
        int preverrors = ErrorCount;
        var (words, counts) = SplitWords(Lines(text));
        ListParse(words, counts);
        return ErrorCount <= preverrors;
    }

    private enum ParseType { None, Env, Svr, Db, Resource, IFile, Alias, If, IfDef, Else, EndIf }

    private ParseType _parseType = ParseType.None;

    // the static variables of namListParse: the name (emptied when a file starts), the attribute tables "[" opened and the attribute a value is awaited for, which stay from one file to the next
    private string? _name;
    private EmbossDatabase? _svrTable, _dbTable;
    private Dictionary<string, string>? _rsTable;
    private int _svrInput = -1, _dbInput = -1, _rsInput = -1;

    private static string TypeName(ParseType t) => t switch { ParseType.Env => "SET", ParseType.Svr => "SERVER", ParseType.Db => "DBNAME", ParseType.Resource => "RESOURCE", ParseType.IFile => "INCLUDE", ParseType.Alias => "ALIAS", ParseType.If or ParseType.IfDef => "IF", ParseType.Else => "ELSE", ParseType.EndIf => "ENDIF", _ => "unknown" };

    // ajCharPrefixS(text, word): the text starts with the word (with an empty word, too)
    private static bool PrefixOf(string keyword, string word) => keyword.StartsWith(word, StringComparison.Ordinal);

    // namNoColon: one ':' at the end is dropped
    private static string NoColon(string word) => word.EndsWith(':') ? word[..^1] : word;

    // ajStrCutEnd of one character
    private static string CutEnd(string text) => text.Length > 0 ? text[..^1] : text;

    // a value of an attribute that takes one value or a list of them (namDbtablePutAttrS, namSvrtablePutAttrS); a table that "[" never opened takes nothing
    private void PutAttribute(EmbossDatabase? table, string key, bool list, string value, string kind)
    {
        if (table is null)
            return;
        if (list)
        {
            if (!table.Lists.TryGetValue(key, out var values))
                table.Lists[key] = values = [];
            values.Add(value);
            return;
        }

        if (table.Attributes.TryGetValue(key, out string? previous))
            Messages.Add($"Warning: duplicate {kind} keyword value for '{key}' = '{previous}'");
        table.Attributes[key] = value;
    }

    private static int AttrIndex(string[] attrs, string name)
    {
        string lower = name.ToLowerInvariant();
        int found = 0, j = -1;
        for (int i = 0; i < attrs.Length; i++)
        {
            if (attrs[i] == lower)
                return i;
            if (attrs[i].StartsWith(lower, StringComparison.Ordinal))
            {
                found++;
                j = i;
            }
        }

        return found == 1 ? j : -1;
    }

    // namRsAttrFieldS: a resource of the type Index has the attributes NAMElen, NAMEpagesize ... for every field it indexes
    private static bool RsAttrField(Dictionary<string, string>? rs, string str)
    {
        if (rs is null || !rs.TryGetValue("type", out string? type) || type != "Index")
            return false;
        string prefix;
        if (str.EndsWith("len", StringComparison.Ordinal))
            prefix = str[..^3];
        else if (str.EndsWith("seccachesize", StringComparison.Ordinal))
            prefix = str[..^12];
        else if (str.EndsWith("cachesize", StringComparison.Ordinal))
            prefix = str[..^9];
        else if (str.EndsWith("secpagesize", StringComparison.Ordinal))
            prefix = str[..^11];
        else if (str.EndsWith("pagesize", StringComparison.Ordinal))
            prefix = str[..^8];
        else
            return false;
        if (prefix.Length == 0)
            return false;
        string fields = rs.TryGetValue("fields", out string? f) ? f : "id,acc,sv,key,des,org,nam,isa,xref";
        return fields.Split([' ', ',', ';'], StringSplitOptions.RemoveEmptyEntries).Contains(prefix, StringComparer.Ordinal);
    }

    /// <summary><c>ajNamGetValueS</c> of the definitions and the built-in variables of the installation (<c>EMBOSS_INSTALLDIRECTORY</c>, <c>EMBOSS_ROOTDIRECTORY</c>, <c>EMBOSS_BASEDIRECTORY</c> of the reference installation); null = none (the environment of the machine is not part of this port).</summary>
    internal string? ValueOf(string name)
    {
        if (GetValue(name, out string value))
            return value;
        string upper = name.StartsWith("EMBOSS_", StringComparison.OrdinalIgnoreCase) ? name.ToUpperInvariant() : "EMBOSS_" + name.ToUpperInvariant();
        return upper switch
        {
            "EMBOSS_INSTALLDIRECTORY" => "/usr",
            "EMBOSS_ROOTDIRECTORY" => "/usr/share/EMBOSS",
            "EMBOSS_BASEDIRECTORY" => "/usr/share/",
            _ => null,
        };
    }

    // ajNamGetValueS: a variable of the definitions (the environment is not part of this port)
    private bool GetValue(string name, out string value)
    {
        value = "";
        string upper = name.StartsWith("EMBOSS_", StringComparison.OrdinalIgnoreCase) ? name.ToUpperInvariant() : "EMBOSS_" + name.ToUpperInvariant();
        if (_vars.TryGetValue(upper, out string? v) || _vars.TryGetValue(name, out v))
        {
            value = v;
            return true;
        }

        return false;
    }

    // namListParse
    private void ListParse(List<string> words, Queue<int> counts)
    {
        string? value = null, rsName = null;
        char quoteOpen = '\0', quoteClose = '\0';
        bool saveit = false, dbsave = false, svrsave = false, rssave = false, saveifblock = false;
        int wordcount = 0, linecount = 0, lineword = 0;
        _name = null;
        _line = 1;
        string savedFile = _fileName;
        foreach (string curword0 in words)
        {
            string curword = curword0;
            while (counts.Count > 0 && lineword < wordcount)
            {
                lineword = counts.Dequeue();
                linecount++;
                _line = linecount - 1;
            }

            wordcount++;
            if (_parseType == ParseType.None)
            {
                string lower = NoColon(curword).ToLowerInvariant();
                if (PrefixOf("env", lower) || PrefixOf("setenv", lower))
                {
                    _parseType = ParseType.Env;
                }
                else if (PrefixOf("server", lower))
                {
                    _parseType = ParseType.Svr;
                }
                else if (PrefixOf("dbname", lower))
                {
                    _parseType = ParseType.Db;
                }
                else if (PrefixOf("resource", lower))
                {
                    _parseType = ParseType.Resource;
                }
                else if (PrefixOf("alias", lower))
                {
                    _parseType = ParseType.Alias;
                }
                else if (PrefixOf("include", lower))
                {
                    _parseType = ParseType.IFile;
                }
                else if (PrefixOf("if", lower))
                {
                    _parseType = ParseType.If;
                    saveifblock = false;
                }
                else if (PrefixOf("ifdef", lower))
                {
                    _parseType = ParseType.IfDef;
                    saveifblock = false;
                }
                else if (PrefixOf("else", lower))
                {
                    _parseType = ParseType.Else;
                }
                else if (PrefixOf("endif", lower))
                {
                    _parseType = ParseType.EndIf;
                }

                if (_parseType == ParseType.None)
                    NamError($"Invalid definition type '{lower}'");
            }
            else if (quoteOpen != '\0' && curword == "]")
            {
                NamError($"']' found, unclosed quotes in '{value}'");
                quoteOpen = '\0';
                _parseType = ParseType.None;
            }
            else if (quoteOpen != '\0')
            {
                value = string.Concat(value, " ", curword);
                if (curword.Length > 0 && curword[^1] == quoteClose)
                {
                    value = CutEnd(value);
                    quoteOpen = quoteClose = '\0';
                    switch (_parseType)
                    {
                        case ParseType.Env or ParseType.Alias:
                            saveit = true;
                            break;
                        case ParseType.Svr:
                            svrsave = true;
                            break;
                        case ParseType.Db:
                            dbsave = true;
                            break;
                        case ParseType.Resource:
                            rssave = true;
                            break;
                        case ParseType.If or ParseType.IfDef:
                            saveifblock = true;
                            break;
                    }
                }
            }
            else if (_parseType is ParseType.If or ParseType.IfDef)
            {
                if (curword.StartsWith('\''))
                    quoteOpen = quoteClose = '\'';
                else if (curword.StartsWith('"'))
                    quoteOpen = quoteClose = '"';
                value = curword;
                if (quoteOpen != '\0')
                {
                    value = value[1..];
                    if (value.Length == 0)
                        Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
                }
                else
                {
                    saveifblock = true;
                }

                if (curword.Length > 0 && quoteClose != '\0' && curword[^1] == quoteClose)
                {
                    quoteOpen = quoteClose = '\0';
                    value = CutEnd(value);
                    saveifblock = true;
                }
            }
            else if (_parseType is ParseType.Env or ParseType.Alias)
            {
                if (_name is not null && value is not null)
                {
                    saveit = true;
                }
                else if (_name is not null)
                {
                    if (curword.StartsWith('\''))
                        quoteOpen = quoteClose = '\'';
                    else if (curword.StartsWith('"'))
                        quoteOpen = quoteClose = '"';
                    value = curword;
                    if (quoteOpen != '\0')
                    {
                        value = value[1..];
                        if (value.Length == 0)
                            Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
                    }
                    else
                    {
                        saveit = true;
                    }

                    if (curword.Length > 0 && quoteClose != '\0' && curword[^1] == quoteClose)
                    {
                        quoteOpen = quoteClose = '\0';
                        saveit = true;
                        value = CutEnd(value);
                    }

                    if (saveit)
                        value = Resolve(value);
                }
                else
                {
                    _name = curword;
                }
            }
            else if (_parseType == ParseType.Svr)
            {
                if (curword == "[")
                {
                    _svrTable = new EmbossDatabase("");
                }
                else if (curword == "]")
                {
                    saveit = true;
                }
                else if (_name is not null)
                {
                    if (_svrInput >= 0)
                    {
                        if (curword.StartsWith('\''))
                            quoteOpen = quoteClose = '\'';
                        else if (curword.StartsWith('"'))
                            quoteOpen = quoteClose = '"';
                        value = curword;
                        if (quoteOpen != '\0')
                        {
                            value = value[1..];
                            if (value.Length == 0)
                                Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
                        }
                        else
                        {
                            svrsave = true;
                        }

                        if (curword.Length > 0 && quoteClose != '\0' && curword[^1] == quoteClose)
                        {
                            quoteOpen = quoteClose = '\0';
                            value = CutEnd(value);
                            svrsave = true;
                        }

                        if (quoteOpen == '\0')
                            svrsave = true;
                        if (svrsave)
                            value = Resolve(value);
                    }
                    else if (curword.EndsWith(':'))
                    {
                        _svrInput = AttrIndex(SvrAttrs, NoColon(curword));
                        if (_svrInput < 0)
                            Messages.Add($"Warning: {_fileName}: bad attribute '{NoColon(curword).ToLowerInvariant()}' for server '{_name}'");
                    }
                    else
                    {
                        Messages.Add($"Warning: {_fileName}: unexpected token '{curword}' for server '{_name}'");
                    }
                }
                else
                {
                    _name = curword;
                    if (!IsDbname(_name))
                        Messages.Add($"Error: Invalid server name '{_name}'");                    // ajErr, not namError: the program goes on
                }
            }
            else if (_parseType == ParseType.Db)
            {
                if (curword == "[")
                {
                    _dbTable = new EmbossDatabase("");
                }
                else if (curword == "]")
                {
                    saveit = true;
                }
                else if (_name is not null)
                {
                    if (_dbInput >= 0)
                    {
                        if (curword.StartsWith('\''))
                            quoteOpen = quoteClose = '\'';
                        else if (curword.StartsWith('"'))
                            quoteOpen = quoteClose = '"';
                        value = curword;
                        if (quoteOpen != '\0')
                        {
                            value = value[1..];
                            if (value.Length == 0)
                                Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
                        }
                        else
                        {
                            dbsave = true;
                        }

                        if (curword.Length > 0 && quoteClose != '\0' && curword[^1] == quoteClose)
                        {
                            quoteOpen = quoteClose = '\0';
                            value = CutEnd(value);
                            dbsave = true;
                        }

                        if (quoteOpen == '\0')
                            dbsave = true;
                        if (dbsave)
                            value = Resolve(value);
                    }
                    else if (curword.EndsWith(':'))
                    {
                        _dbInput = DbAttr(NoColon(curword));
                        if (_dbInput < 0)
                            Messages.Add($"Warning: {_fileName}: bad attribute '{NoColon(curword).ToLowerInvariant()}' for database '{_name}'");
                    }
                    else
                    {
                        Messages.Add($"Warning: {_fileName}: unexpected token '{curword}' for database '{_name}'");
                    }
                }
                else
                {
                    _name = curword;
                    if (!IsDbname(_name))
                        Messages.Add($"Error: Invalid database name '{_name}'");
                }
            }
            else if (_parseType == ParseType.Resource)
            {
                if (curword == "[")
                {
                    _rsTable = [];
                }
                else if (curword == "]")
                {
                    saveit = true;
                }
                else if (_name is not null)
                {
                    if (curword.EndsWith(':'))
                    {
                        string lower = NoColon(curword.ToLowerInvariant());
                        _rsInput = AttrIndex(RsAttrs, lower);
                        rsName = null;
                        if (_rsInput < 0)
                        {
                            if (RsAttrField(_rsTable, lower))
                                rsName = lower;
                            else
                                NamError($"Bad attribute '{lower}' for resource '{_name}'");
                        }
                    }
                    else if (rsName is not null || _rsInput >= 0)
                    {
                        if (curword.StartsWith('\''))
                            quoteOpen = quoteClose = '\'';
                        else if (curword.StartsWith('"'))
                            quoteOpen = quoteClose = '"';
                        value = curword;
                        if (quoteOpen != '\0')
                        {
                            value = value[1..];
                            if (value.Length == 0)
                                Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
                        }
                        else
                        {
                            rssave = true;
                        }

                        if (curword.Length > 0 && quoteClose != '\0' && curword[^1] == quoteClose)
                        {
                            quoteOpen = quoteClose = '\0';
                            value = CutEnd(value);
                            rssave = true;
                        }

                        if (quoteOpen == '\0')
                            rssave = true;
                    }

                    if (rssave)
                        value = Resolve(value ?? "");
                }
                else
                {
                    _name = curword;
                }
            }
            else if (_parseType == ParseType.IFile)
            {
                _parseType = ParseType.None;
                string saveword = curword;
                string includefn = Resolve(curword);
                if (!_included.Add(includefn))
                {
                    NamError(includefn == saveword ? $"{includefn} already read ... skipping" : $"{saveword} ({includefn}) already read ... skipping");
                }
                else
                {
                    var included = _open(includefn);
                    if (included is null)
                        NamError(includefn == saveword ? $"Failed to open include file '{includefn}'" : $"Failed to open include file '{saveword}' ({includefn})");
                    else
                        Include(included, includefn, saveword, linecount);
                }
            }

            if (svrsave)
            {
                string key = SvrAttrs[_svrInput];
                PutAttribute(_svrTable, key, key is "field" or "special" or "edamdat" or "edamfmt" or "edamid" or "edamtpc" or "taxon", value ?? "", "server");
                value = null;                                                       // the table takes the string
                _svrInput = -1;
                svrsave = false;
            }

            if (dbsave)
            {
                var (key, list) = DbAttrs[_dbInput];
                PutAttribute(_dbTable, key, list, value ?? "", "db");
                value = null;
                _dbInput = -1;
                dbsave = false;
            }

            if (rssave)
            {
                string? key = _rsInput >= 0 ? RsAttrs[_rsInput] : rsName;
                if (key is not null && _rsTable is not null)
                    _rsTable[key] = value ?? "";
                value = null;
                _rsInput = -1;
                rsName = null;
                rssave = false;
            }

            if (_parseType == ParseType.EndIf)
            {
                if (_ifStack.Count == 0)
                {
                    NamError("endif not in if-block");
                }
                else
                {
                    _ifNow = _ifStack.Pop();
                }

                _parseType = ParseType.None;
            }
            else if (_parseType == ParseType.Else)
            {
                _ifNow = !_ifNow;
                _parseType = ParseType.None;
            }

            if (saveifblock)
            {
                if (_parseType is ParseType.If or ParseType.IfDef)
                {
                    string v = Resolve(value ?? "");
                    _ifStack.Push(_ifNow);
                    if (_parseType == ParseType.If)
                    {
                        string test = GetValue(v, out string tv) ? tv : "";
                        _ifNow = test.Length > 0 && char.ToUpperInvariant(test[0]) is 'Y' or 'T' or '1';
                    }
                    else
                    {
                        _ifNow = GetValue(v, out _);
                    }

                    _parseType = ParseType.None;
                    value = null;
                }

                saveifblock = false;
            }
            else if (saveit)
            {
                if (_ifNow)
                {
                    Store(value);
                }
                else
                {
                    _svrTable = null;
                    _dbTable = null;
                    _rsTable = null;
                }

                _name = null;
                // namListParse of a definition skipped by IF / IFDEF / ELSE frees the name and the attribute tables but not the value: the next SET / ALIAS finds the old value
                // with its name, so it is saved with it (the first word after the name is taken as the next definition's value: dropped)
                if (_ifNow || _parseType is not (ParseType.Env or ParseType.Alias))
                    value = null;
                saveit = false;
                _parseType = ParseType.None;
            }
        }

        if (_parseType != ParseType.None)
        {
            NamError($"Unexpected end of file in {TypeName(_parseType)} definition");
            _parseType = ParseType.None;
        }

        _included.Clear();
        _fileName = savedFile;
    }

    // the definition that is complete goes into its table (a name that was never given is a fault of the reference)
    private void Store(string? value)
    {
        string name = _name ?? throw new InvalidOperationException($"The reference program dies by a fault: a {TypeName(_parseType)} definition ends before it has a name.");
        switch (_parseType)
        {
            case ParseType.Svr:
                if (Validate)
                    ValidateEntry(_parseType, name, _svrTable?.Attributes);
                _servers[name] = EmbossDatabase.Stored(name, _shortName, _svrTable);
                _svrTable = null;
                break;
            case ParseType.Db:
                if (Validate)
                    ValidateEntry(_parseType, name, _dbTable?.Attributes);
                _databases[name] = EmbossDatabase.Stored(name, _shortName, _dbTable);
                _dbTable = null;
                break;
            case ParseType.Resource:
                if (Validate)
                    ValidateEntry(_parseType, name, _rsTable);
                _resources[name] = _rsTable ?? [];
                _rsTable = null;
                break;
            case ParseType.Env:
                _vars[name] = value ?? "";
                break;
            case ParseType.Alias:
                _aliases.Remove(name);                                               // the new entry gives the alias its spelling
                _aliases[name] = value ?? "";
                break;
        }
    }

    // the INCLUDE of a file: its definitions are read as those of a file of the short name of the included file
    private void Include(EmbossNamFile included, string includefn, string saveword, int linecount)
    {
        if (included.OpenMessage is { } message)
            Messages.Add(message);
        string parentFile = _fileName, parentShort = _shortName;
        _fileName = included.PrintName;
        _shortName = includefn[(includefn.LastIndexOf('/') + 1)..];
        bool ok = ProcessFile(included.Text);
        _fileName = parentFile;
        _shortName = parentShort;
        _line = linecount - 1;
        if (!ok)
            NamError(includefn == saveword ? $"Error(s) found in included file {included.PrintName}" : $"Error(s) found in included file {saveword} ({included.PrintName})");
    }
}
