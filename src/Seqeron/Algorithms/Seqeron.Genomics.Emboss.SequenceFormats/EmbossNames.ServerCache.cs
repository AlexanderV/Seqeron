// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066, S3358, S1075     // S1075: the paths are those the library builds its file names from

namespace Seqeron.Genomics.Emboss.SequenceFormats;

public sealed partial class EmbossNames
{
    /// <summary>
    /// <c>ajNamDatabaseServer</c>: the definition of the server <paramref name="server"/> and that of its database <paramref name="database"/>. The databases of a server are those of its cache file: the file of the attribute <c>cachefile</c>,
    /// else <c>server.</c> and the server name as given, of the installation or of <c>$HOME/.embossdata</c> (the one with the newer date in its first line). Null = no such server, no cache file or no such database (the messages are in
    /// <see cref="Messages"/>). B09 WP113c.
    /// </summary>
    internal (EmbossDatabase Server, EmbossDatabase Database)? ServerDatabase(string database, string server)
    {
        if (!_servers.TryGetValue(server, out var definition))
        {
            Messages.Add($"Error: Server '{server}' not found, unable to search for database '{database}'");
            return null;
        }

        if (ServerCacheOf(definition, server) is not { } cache)
        {
            Messages.Add($"Warning: Server '{server}' has no databases");
            return null;
        }

        if (!cache.Databases.TryGetValue(database, out var found))
        {
            Messages.Add($"Warning: Server '{server}' has no database '{database}'");
            return null;
        }

        return (definition, found);
    }

    /// <summary>
    /// <c>ajNamAliasServer</c>: <paramref name="database"/> is a database of the server <paramref name="server"/>, or an alias of one (the alias chain of the cache file is followed and the name becomes that of the target).
    /// The messages of the call go to <paramref name="context"/>. B09 WP113e.
    /// </summary>
    internal bool AliasServer(ref string database, string server, EmbossFeatureReadContext context)
    {
        int before = Messages.Count;
        try
        {
            if (!_servers.TryGetValue(server, out var definition))
            {
                Messages.Add($"Error: Server '{server}' not found, unable to search for database '{database}'");
                return false;
            }

            if (ServerCacheOf(definition, server) is not { } cache)
            {
                Messages.Add($"Warning: Server '{server}' has no databases");
                return false;
            }

            string alias = database;
            var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
            while (cache.Aliases.TryGetValue(alias, out var next))
            {
                if (!seen.Add(alias))
                    throw new InvalidOperationException($"The reference program does not end: the alias '{database}' of the server cache file names itself.");
                alias = next.Value;
            }

            if (!cache.Databases.ContainsKey(alias))
            {
                Messages.Add(seen.Count > 0 ? $"Warning: Server '{server}' has no database '{database}' (alias '{alias}')" : $"Warning: Server '{server}' has no database '{database}'");
                return false;
            }

            database = alias;
            return true;
        }
        finally
        {
            context.Messages.AddRange(Messages.Skip(before));
        }
    }

    /// <summary>The definition of a server (<c>namSvrMasterTable</c>); null = none.</summary>
    internal EmbossDatabase? ServerDefinition(string server) => _servers.GetValueOrDefault(server);

    /// <summary><c>ajNamSvrListListDatabases</c>: the databases of the cache file of a defined server, in the order of their names; the messages of the call go to <paramref name="context"/>. B09 WP113f.</summary>
    internal List<EmbossDatabase> ServerDatabases(string server, EmbossFeatureReadContext context)
    {
        int before = Messages.Count;
        ServerCache? cache = null;
        if (_servers.TryGetValue(server, out var definition))
        {
            cache = ServerCacheOf(definition, server);
            if (cache is null)
                Messages.Add($"Warning: Server '{server}' has no databases");
        }

        context.Messages.AddRange(Messages.Skip(before));
        return cache is null ? [] : [.. cache.Databases.Values.OrderBy(d => d.Name, StringComparer.Ordinal)];
    }

    /// <summary>The database <paramref name="database"/> of a cache file that has been read (<c>namSvrDatabaseTable</c>); null = none.</summary>
    internal (EmbossDatabase Server, EmbossDatabase Database)? CachedServerDatabase(string database, string server) =>
        _servers.TryGetValue(server, out var definition) && _serverCaches.TryGetValue(server, out var cache) && cache.Databases.TryGetValue(database, out var found) ? (definition, found) : null;

    // namSvrDatabaseTable / namSvrAliasTable: the cache file of a server is read once in a run; a server without one is looked for again
    private readonly Dictionary<string, ServerCache> _serverCaches = new(StringComparer.OrdinalIgnoreCase);

    private sealed record ServerCache(Dictionary<string, EmbossDatabase> Databases, Dictionary<string, (string Name, string Value, string File)> Aliases);

    /// <summary>A run starts: no cache file has been read.</summary>
    internal void ForgetServerCaches() => _serverCaches.Clear();

    private ServerCache? ServerCacheOf(EmbossDatabase definition, string server)
    {
        if (_serverCaches.TryGetValue(server, out var cache))
            return cache;
        cache = ReadServerCache(definition.Get("cachefile") is { Length: > 0 } cachefile ? cachefile : "server." + server);
        if (cache is not null)
            _serverCaches[server] = cache;
        return cache;
    }

    // namUserDir: the directory of the user's data files in the home directory, which in a run is the work directory
    private const string UserData = EmbossConfigurationFiles.WorkDirectory + "/.embossdata/";

    // namSvrCacheRead: the databases of the cache file of the name; null when neither the installation nor the user has one
    private ServerCache? ReadServerCache(string cachename)
    {
        var system = OpenServerCache(EmbossNamDisk.Installation + "/" + cachename, cachename);
        var user = OpenServerCache(UserData + cachename, cachename);
        // namSvrCacheOpen: the user's file when there is no other, or when its date is later
        if ((user is not null && (system is null || user.Value.Time > system.Value.Time) ? user : system) is not { } chosen)
            return null;
        var cache = new ServerCache(new(StringComparer.OrdinalIgnoreCase), new(StringComparer.OrdinalIgnoreCase));
        ParseServerCache(chosen.PrintName, chosen.Lines.Skip(1), cache);
        return cache;
    }

    // a cache file and its first line: "# NAME DATE"
    private (string PrintName, List<string> Lines, long Time)? OpenServerCache(string path, string cachename)
    {
        if (_open(path) is not { } file)
            return null;
        if (file.OpenMessage is { } message)
            Messages.Add(message);
        var lines = Lines(file.Text);
        var (token, tail) = FirstToken(lines.Count > 0 ? lines[0] : "");
        if (token != cachename)
            Messages.Add($"Warning: {file.PrintName}: Cache file name '{cachename}' expected, '{token}' found");
        // ajTimeSetS: a text without a field leaves the structure that ajTimeNew zeroed (the day before 1900)
        return (file.PrintName, lines, EmbossRunEnvironment.SecondsOfEpoch(EmbossRunEnvironment.ScanTime(tail) ?? (0, 0, 0, 0, 0, 0)));
    }

    // ajStrTokenAssignC with "# \t": the first word of the line and the rest of the line after the delimiters that follow the word
    private static (string Token, string Tail) FirstToken(string line)
    {
        static bool Delimiter(char c) => c is '#' or ' ' or '\t';
        int i = 0;
        while (i < line.Length && Delimiter(line[i]))
            i++;
        int end = i;
        while (end < line.Length && !Delimiter(line[end]))
            end++;
        int rest = end;
        while (rest < line.Length && Delimiter(line[rest]))
            rest++;
        return (line[i..end], line[rest..]);
    }

    // namSvrCacheParse / namSvrCacheParseList: the DBNAME and ALIAS definitions of a cache file and its INCLUDE files (configuration files, read into the tables of the run)
    private void ParseServerCache(string cacheName, IEnumerable<string> lines, ServerCache cache)
    {
        var (words, counts) = SplitWords(lines);
        var databases = cache.Databases;
        var aliases = cache.Aliases;
        var included = new HashSet<string>(StringComparer.Ordinal);
        EmbossDatabase? table = null;
        string? name = null, value = null;
        int input = -1;
        char quoteOpen = '\0', quoteClose = '\0';
        int wordcount = 0, linecount = 0, lineword = 0;
        bool saveit = false, dbsave = false;
        _fileName = cacheName;
        _line = 1;
        foreach (string word in words)
        {
            string curword = word;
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
                if (PrefixOf("dbname", lower))
                    _parseType = ParseType.Db;
                if (PrefixOf("alias", lower))
                    _parseType = ParseType.Alias;
                else if (PrefixOf("include", lower))
                    _parseType = ParseType.IFile;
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
                if (curword[^1] == quoteClose)
                {
                    value = CutEnd(value);
                    quoteOpen = quoteClose = '\0';
                    dbsave = _parseType is ParseType.Db or ParseType.Alias;          // an alias in quotes is saved as an attribute value
                }
            }
            else if (_parseType == ParseType.Alias)
            {
                if (name is not null && value is not null)
                {
                    saveit = true;
                }
                else if (name is not null)
                {
                    value = OpenQuote(curword, ref quoteOpen, ref quoteClose);
                    if (quoteOpen == '\0')
                        saveit = true;
                    if (quoteClose != '\0' && curword[^1] == quoteClose)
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
                    name = curword;
                }
            }
            else if (_parseType == ParseType.Db)
            {
                if (curword == "[")
                {
                    table = new EmbossDatabase("");
                }
                else if (curword == "]")
                {
                    saveit = true;
                }
                else if (name is not null)
                {
                    if (input >= 0)
                    {
                        value = OpenQuote(curword, ref quoteOpen, ref quoteClose);
                        if (quoteOpen == '\0')
                            dbsave = true;
                        if (quoteClose != '\0' && curword[^1] == quoteClose)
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
                        string attribute = NoColon(curword.ToLowerInvariant());
                        input = DbAttr(attribute);
                        if (input < 0)
                            Messages.Add($"Warning: {cacheName}: bad attribute '{attribute}' for database '{name}'");
                    }
                    else
                    {
                        Messages.Add($"Warning: {cacheName}: unexpected token '{curword}' for database '{name}'");
                    }
                }
                else
                {
                    name = curword;
                    if (!IsDbname(name))
                        Messages.Add($"Error: Invalid database name '{name}'");
                }
            }
            else if (_parseType == ParseType.IFile)
            {
                _parseType = ParseType.None;
                string saveword = curword;
                string includefn = Resolve(curword);
                if (!included.Add(includefn))
                {
                    NamError(includefn == saveword ? $"{includefn} already read ... skipping" : $"{saveword} ({includefn}) already read ... skipping");
                }
                else if (_open(includefn) is { } file)
                {
                    // the file is read by the parser of the configuration files; the name of this parser keeps the short name of the file: the next definition finds it as its name
                    name = includefn[(includefn.LastIndexOf('/') + 1)..];
                    Include(file, includefn, saveword, linecount);
                    _fileName = cacheName;
                }
                else
                {
                    NamError(includefn == saveword ? $"Failed to open include file '{includefn}'" : $"Failed to open include file '{saveword}' ({includefn})");
                }
            }

            if (dbsave)
            {
                if (input < 0)
                    throw new InvalidOperationException("The reference program dies by a fault: a quoted alias of a server cache file is stored as the value of an attribute that was never named.");
                var (key, list) = DbAttrs[input];
                PutAttribute(table, key, list, value ?? "", "db");
                value = null;
                input = -1;
                dbsave = false;
            }

            if (saveit)
            {
                string entry = name ?? throw new InvalidOperationException($"The reference program dies by a fault: a {TypeName(_parseType)} definition of a server cache file ends before it has a name.");
                if (_parseType == ParseType.Db)
                {
                    if (databases.TryGetValue(entry, out var previous))
                        Messages.Add($"Error: {cacheName}: replaced DBNAME {previous.Name} definition from {previous.Defined}\n");
                    databases[entry] = EmbossDatabase.Stored(entry, cacheName, table);
                    table = null;
                }
                else
                {
                    if (aliases.TryGetValue(entry, out var previous))
                        Messages.Add($"Error: {cacheName}: replaced ALIAS {previous.Name} definition from {previous.File}\n");
                    aliases[entry] = (entry, value ?? "", cacheName);
                }

                name = null;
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
    }

    // a word that opens a value: without its quote when it starts with one (a quote alone is an error)
    private string OpenQuote(string word, ref char quoteOpen, ref char quoteClose)
    {
        if (word[0] is '\'' or '"')
            quoteOpen = quoteClose = word[0];
        if (quoteOpen == '\0')
            return word;
        string value = word[1..];
        if (value.Length == 0)
            Messages.Add($"Error: Bare quote {quoteOpen} found in namListParse");
        return value;
    }
}
