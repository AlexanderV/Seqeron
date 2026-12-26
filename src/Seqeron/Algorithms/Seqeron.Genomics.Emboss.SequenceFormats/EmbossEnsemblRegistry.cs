// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066, S3358, S107     // the functions keep the control flow of ensdatabaseconnection.c, ensdatabaseadaptor.c and ensregistry.c

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

/// <summary>The values of a row as <c>ajSqlcolumnTo*</c> converts them: a column that is NULL (or not there) leaves the preset value (zero, false, the empty string).</summary>
internal static class EnsColumn
{
    public static string Str(string?[] row, int column) => column < row.Length ? row[column] ?? "" : "";

    public static bool Present(string?[] row, int column) => column < row.Length && row[column] is not null;

    public static uint Uint(string?[] row, int column) => Present(row, column) && CStr.ToUint(row[column], out uint v) ? v : 0;

    public static int Int(string?[] row, int column) => Present(row, column) && CStr.ToInt(row[column], out int v) ? v : 0;

    // ajStrToBool: the first character decides, whatever the rest of the word is
    public static bool Bool(string?[] row, int column)
    {
        string s = Str(row, column);
        if (s.Length == 0)
            return false;
        if ("YyTt123456789".Contains(s[0], StringComparison.Ordinal))
            return true;
        return "0+-".Contains(s[0], StringComparison.Ordinal) && s.AsSpan().IndexOfAnyInRange('1', '9') >= 0;
    }
}

/// <summary>Where the messages of the library go: the input that is read now (the adaptors of a run outlive the input that made them).</summary>
internal sealed class EnsSink(EmbossFeatureReadContext context)
{
    public EmbossFeatureReadContext Context { get; set; } = context;
}

/// <summary>
/// <c>ensdatabaseconnection.c</c>: the address of a database server and the connection made at the first statement. This port opens no connection: the rows of a statement are those of
/// <see cref="EmbossRunEnvironment.ServerReplies"/> (see <see cref="EmbossSqlClient"/>), by the canonical address <c>client://[user[:password]@]host[:port]/[database]</c>. B09 WP113f.
/// </summary>
internal sealed class EnsDbc
{
    private static readonly Regex UrlPattern = new(@"([^:]+)://(?:([^@:]+)(?::([^@]*))?@)?([^:/]+)(?::)?([0-9]+)?(?:/([A-Za-z0-9_]+))?", RegexOptions.CultureInvariant);

    private readonly string _client, _user, _password, _host, _port;
    private readonly EnsSink _sink;
    private EmbossSqlClient.Connection? _link;

    public string Database { get; }

    private EnsDbc(string client, string user, string password, string host, string port, string database, EnsSink sink) =>
        (_client, _user, _password, _host, _port, Database, _sink) = (client, user, password, host, port, database, sink);

    /// <summary><c>ensDatabaseconnectionNewUrl</c>: null when the address does not match or names no client <c>mysql</c> / <c>postgresql</c>.</summary>
    public static EnsDbc? FromUrl(string url, EnsSink sink)
    {
        if (url.Length == 0)
            return null;
        var m = UrlPattern.Match(url);
        if (!m.Success || m.Groups[1].Value is not ("mysql" or "postgresql"))
            return null;
        return new EnsDbc(m.Groups[1].Value, m.Groups[2].Value, m.Groups[3].Value, m.Groups[4].Value, m.Groups[5].Value, m.Groups[6].Value, sink);
    }

    /// <summary><c>ensDatabaseconnectionNewCpy</c>: a connection of its own to <paramref name="database"/> (the database of this one when the name is empty).</summary>
    public EnsDbc Copy(string database) => new(_client, _user, _password, _host, _port, database.Length > 0 ? database : Database, _sink);

    public string HostName => Text(_host);

    public string HostPort => Text(_port);

    public string Url =>
        $"{_client}://{(_user.Length > 0 ? _user + (_password.Length > 0 ? ":" + _password : "") + "@" : "")}{_host}{(_port.Length > 0 ? ":" + _port : "")}/{Database}";

    // the parts of the address that are empty are no strings of the connection, which '%S' prints as "<null>"
    private static string Text(string part) => part.Length > 0 ? part : "<null>";

    private bool Connect()
    {
        if (_link is not null)
            return true;
        _link = EmbossSqlClient.Connect(Url, _client, Text(_port), _sink.Context);
        if (_link is null)
            _sink.Context.Warn($"Could not establish an SQL connection for user '{Text(_user)}' to host '{Text(_host)}' at port '{Text(_port)}' for database '{Text(Database)}'.\n");
        return _link is not null;
    }

    /// <summary>The rows of a statement; null when no connection is made or the server refuses the statement (the warnings are those of the library).</summary>
    public List<string?[]>? Run(string statement) => Connect() ? EmbossSqlClient.Run(_link, statement, _sink.Context) : null;

    /// <summary>The rows of a statement; none when it fails (the row iterator of a statement that failed is empty).</summary>
    public List<string?[]> Rows(string statement) => Run(statement) ?? [];

    /// <summary><c>ensDatabaseconnectionEscapeC</c> (<c>mysql_real_escape_string</c> / <c>PQescapeStringConn</c>); a connection is made for it.</summary>
    public string Escape(string value)
    {
        if (!Connect())
            return "";
        if (_link!.Postgres)
            return value.Replace("'", "''", StringComparison.Ordinal);
        var b = new StringBuilder(value.Length);
        foreach (char c in value)
        {
            string? escaped = c switch
            {
                '\0' => "\\0",
                '\n' => "\\n",
                '\r' => "\\r",
                '\\' => "\\\\",
                '\'' => "\\'",
                '"' => "\\\"",
                '\u001a' => "\\Z",
                _ => null,
            };
            if (escaped is null)
                b.Append(c);
            else
                b.Append(escaped);
        }

        return b.ToString();
    }
}

/// <summary>The groups of the database adaptors (<c>databaseadaptorKGroup</c>).</summary>
internal enum EnsGroup
{
    None, Core, Vega, OtherFeatures, Cdna, Variation, Funcgen, Compara, Ontology, Qc, Pipeline, Hive, CoreExpressionEst, CoreExpressionGnf, Ancestral, Website, Production,
}

/// <summary>
/// <c>ensregistry.c</c> of one run: the database adaptors by species and group, the species aliases and the stable identifier prefixes of the databases that have been registered. B09 WP113f.
/// </summary>
internal sealed class EnsRegistry
{
    private const string SoftwareVersion = "68";

    private static readonly string[] GroupNames =
        ["", "core", "vega", "otherfeatures", "cdna", "variation", "funcgen", "compara", "ontology", "qc", "pipeline", "hive", "coreexpressionest", "coreexpressiongnf", "ancestral", "website", "production"];

    private static readonly string[] AliasKeys = ["assembly.name", "species.alias", "species.common_name", "species.stable_id_prefix", "species.taxonomy_id"];

    private static readonly Regex CollectionName = new(@"^([A-Za-z0-9_]+)_collection_([a-z]+)(?:_[0-9]+)?_([0-9]+)_[0-9a-z]+$", RegexOptions.CultureInvariant);
    private static readonly Regex MultiName = new(@"^ensembl(?:genomes)?_([a-z]+)(_[A-Za-z0-9_]+?)*?(?:_[0-9]+)?_([0-9]+)$", RegexOptions.CultureInvariant);
    private static readonly Regex SpeciesName = new(@"^([a-z]+_[0-9a-z]+(?:_[a-z0-9]+)?)_([a-z]+)(?:_[0-9]+)?_([0-9]+)_[0-9a-z]+$", RegexOptions.CultureInvariant);

    private readonly Dictionary<string, int> _loaded = new(StringComparer.Ordinal);      // registryGSource: the adaptors a source has given
    private readonly Dictionary<string, SortedDictionary<EnsGroup, EnsDba>> _entries = new(StringComparer.Ordinal);
    private readonly Dictionary<string, string> _aliases = new(StringComparer.Ordinal);
    private readonly Dictionary<EnsDba, string> _prefixes = [];

    public EnsRegistry(EmbossFeatureReadContext context) => Sink = new EnsSink(context);

    public EnsSink Sink { get; }

    public static EnsGroup GroupFromStr(string group)
    {
        for (int i = 1; i < GroupNames.Length; i++)
        {
            if (string.Equals(group, GroupNames[i], StringComparison.OrdinalIgnoreCase))
                return (EnsGroup)i;
        }

        return EnsGroup.None;
    }

    private static bool CurrentVersion(string version) => string.Equals(version, SoftwareVersion, StringComparison.OrdinalIgnoreCase);

    // ensRegistryAliasResolve
    private string Resolve(string alias) => _aliases.GetValueOrDefault(alias, alias);

    public EnsDba? Adaptor(EnsGroup group, string alias) => _entries.TryGetValue(Resolve(alias), out var entry) && entry.TryGetValue(group, out var dba) ? dba : null;

    /// <summary><c>ensRegistryGetAllDatabaseadaptors</c> of every group for a species: in the order of the groups.</summary>
    public IEnumerable<EnsDba> All(string alias)
    {
        string species = Resolve(alias);
        return _entries.Values.SelectMany(e => e.Where(p => p.Key <= EnsGroup.Ontology && string.Equals(species, p.Value.Species, StringComparison.Ordinal)).Select(p => p.Value)).ToList();
    }

    public string? Prefix(EnsDba dba) => _prefixes.GetValueOrDefault(dba);

    // ensRegistryAddStableidentifierprefix (the core-style groups only)
    private void AddPrefix(EnsDba dba, string prefix)
    {
        if (prefix.Length > 0 && dba.Group <= EnsGroup.Cdna)
            _prefixes[dba] = prefix;
    }

    // ensRegistryAddDatabaseadaptor
    private bool Add(EnsDba? dba)
    {
        if (dba is null)
            return false;
        if (!_entries.TryGetValue(dba.Species, out var entry))
            _entries[dba.Species] = entry = [];
        if (dba.Group > EnsGroup.Ontology)
            return false;
        if (entry.ContainsKey(dba.Group))
        {
            Sink.Context.Warn($"ensRegistryAddDatabaseadaptor already has an Ensembl Database Adaptor of the same species '{dba.Species}' and group '{GroupNames[(int)dba.Group]}' registered.");
            return false;
        }

        entry[dba.Group] = dba;
        return true;
    }

    // ensRegistryNewDatabaseadaptor
    private EnsDba? NewAdaptor(EnsDbc dbc, string database, string alias, EnsGroup group, bool multi, uint identifier)
    {
        if (alias.Length == 0)
            return null;
        var dba = new EnsDba(dbc.Copy(database), Resolve(alias), group, multi, identifier, Sink);
        return Add(dba) ? dba : null;
    }

    // ensDatabaseadaptorNewUrl: the database of the address names species, group and release
    private EnsDba? FromUrl(string url)
    {
        if (EnsDbc.FromUrl(url, Sink) is not { Database.Length: > 0 } dbc)
            return null;
        string database = dbc.Database, species, group, version;
        bool multi = false;
        if (CollectionName.Match(database) is { Success: true } c)
            (species, group, version, multi) = (c.Groups[1].Value, c.Groups[2].Value, c.Groups[3].Value, true);
        else if (MultiName.Match(database) is { Success: true } m)
        {
            string prefix = m.Groups[2].Value;
            if (prefix.StartsWith('_'))
                prefix = prefix[1..];
            (species, group, version) = (prefix.Length > 0 ? prefix : "default", m.Groups[1].Value, m.Groups[3].Value);
        }
        else if (SpeciesName.Match(database) is { Success: true } s)
            (species, group, version) = (s.Groups[1].Value, s.Groups[2].Value, s.Groups[3].Value);
        else
            return null;
        if (!CurrentVersion(version) || GroupFromStr(group) is var g && g == EnsGroup.None)
            return null;
        return new EnsDba(dbc.Copy(database), species, g, multi, 0, Sink);
    }

    // registryAliasLoadDatabaseconnection
    private void LoadAliases(EnsDbc server, EnsDba dba)
    {
        if (dba.Group > EnsGroup.Cdna)
            return;
        string database = server.Escape(dba.Connection.Database);
        foreach (string key in AliasKeys)
        {
            foreach (var row in server.Rows(string.Create(CultureInfo.InvariantCulture,
                $"SELECT {database}.meta.meta_value FROM {database}.meta WHERE {database}.meta.meta_key = '{key}' AND {database}.meta.species_id = {dba.Id}")))
            {
                string value = EnsColumn.Str(row, 0);
                if (key == "species.stable_id_prefix")
                    AddPrefix(dba, value);
                else
                    _aliases.TryAdd(value, dba.Species);
            }
        }
    }

    // registryEntryLoadCollection
    private int LoadCollection(EnsDbc server, string database, EnsGroup group)
    {
        string name = server.Escape(database);
        int count = 0;
        foreach (var row in server.Rows($"SELECT {name}.meta.species_id, {name}.meta.meta_value FROM {name}.meta WHERE {name}.meta.meta_key = 'species.db_name'"))
        {
            if (NewAdaptor(server, database, EnsColumn.Str(row, 1), group, true, EnsColumn.Uint(row, 0)) is { } dba)
            {
                LoadAliases(server, dba);
                count++;
            }
        }

        return count;
    }

    /// <summary><c>ensRegistryLoadDatabaseconnection</c>: every database of the server that is one of this release of the software; the number of adaptors the server has given.</summary>
    /// <exception cref="EmbossFatalException">The server does not answer the statement.</exception>
    public int LoadServer(EnsDbc? server)
    {
        if (server is null)
            return 0;
        if (_loaded.TryGetValue(server.Url, out int known))
            return known;
        int count = 0;
        var databases = server.Run("SHOW DATABASES")
            ?? throw new EmbossFatalException(ServerFatal(server.HostName, server.HostPort));
        foreach (var row in databases)
        {
            string database = EnsColumn.Str(row, 0);
            if (CollectionName.Match(database) is { Success: true } c)
            {
                if (CurrentVersion(c.Groups[3].Value) && GroupFromStr(c.Groups[2].Value) is var g && g != EnsGroup.None)
                    count += LoadCollection(server, database, g);
            }
            else if (MultiName.Match(database) is { Success: true } m)
            {
                string prefix = m.Groups[2].Value;
                if (prefix.StartsWith('_'))
                    prefix = prefix[1..];
                if (CurrentVersion(m.Groups[3].Value) && GroupFromStr(m.Groups[1].Value) is var g && g != EnsGroup.None
                    && NewAdaptor(server, database, prefix.Length > 0 ? prefix : "default", g, false, 0) is not null)
                {
                    count++;
                }
            }
            else if (SpeciesName.Match(database) is { Success: true } s && CurrentVersion(s.Groups[3].Value) && GroupFromStr(s.Groups[2].Value) is var g && g != EnsGroup.None
                && NewAdaptor(server, database, s.Groups[1].Value, g, false, 0) is { } dba)
            {
                LoadAliases(server, dba);
                count++;
            }
        }

        _loaded.Add(server.Url, count);
        return count;
    }

    private static string ServerFatal(string host, string port) =>
        $"\n   EMBOSS An error in ensregistry.c at line 1964:\nensRegistryLoadDatabaseconnection SQL statement failed.\nPlease check the SQL server address '{host}', your network connection or that any firewalls permit outgong TCP/IP connections on port '{port}'.\n";

    /// <summary><c>ensRegistryLoadServername</c>: the databases the cache file of a server definition names.</summary>
    public int LoadServerDefinition(string server, EmbossQueryEnv env)
    {
        var definition = env.Names!.ServerDefinition(server);
        if (definition is null || EmbossQueryParse.Attribute(env, definition, "method") is not { } method)
        {
            Sink.Context.Warn($"ensRegistryLoadServername could not get attribute key 'method' for server name '{server}'.");
            return 0;
        }

        if (method != "ensembl")
            return 0;
        string source = "file:///";
        if (EmbossQueryParse.Attribute(env, definition, "cachedirectory") is { } directory)
            source += directory + "/";
        if (EmbossQueryParse.Attribute(env, definition, "cachefile") is not { } cachefile)
        {
            Sink.Context.Warn($"ensRegistryLoadServername could not get attribute key 'cachefile' for server name '{server}'.");
            return 0;
        }

        source += cachefile;
        if (_loaded.TryGetValue(source, out int known))
            return known;
        if (EmbossQueryParse.Attribute(env, definition, "url") is not { } url)
        {
            Sink.Context.Warn($"ensRegistryLoadServername could not get attribute key 'url' for server name '{server}'.");
            return 0;
        }

        if (EnsDbc.FromUrl(url, Sink) is null)
            return 0;
        if (!url.EndsWith('/'))
            url += "/";
        int count = 0;
        foreach (var database in env.Names.ServerDatabases(server, Sink.Context))
        {
            if (EmbossQueryParse.Attribute(env, database, "dbalias") is not { } alias)
            {
                Sink.Context.Warn($"ensRegistryLoadServername could not get attribute key 'dbalias' for database name '{database.Name}' and server name '{server}'.");
                continue;
            }

            var dba = FromUrl(url + alias);
            if (dba is { Multispecies: true })
            {
                if (Special(database, "SpeciesIdentifier") is not { } identifier)
                    continue;
                if (identifier.EndsWith(';'))
                    identifier = identifier[..^1];
                if (!CStr.ToUint(identifier, out uint id))
                    continue;
                dba = new EnsDba(dba.Connection, database.Name, dba.Group, true, id, Sink);
            }

            if (!Add(dba))
                continue;
            if (Special(database, "SpeciesPrefix") is { } prefix)
                AddPrefix(dba!, prefix);
            count++;
        }

        _loaded.Add(source, count);
        return count;
    }

    // ajNamSvrGetdbAttrSpecialC: the value of "attribute=" when exactly one of the values of "special" begins with it
    private static string? Special(EmbossDatabase database, string attribute)
    {
        if (!database.Lists.TryGetValue("special", out var values))
            return null;
        var found = values.Where(v => v.StartsWith(attribute + "=", StringComparison.Ordinal)).ToList();
        return found.Count == 1 ? found[0][(attribute.Length + 1)..] : null;
    }
}
