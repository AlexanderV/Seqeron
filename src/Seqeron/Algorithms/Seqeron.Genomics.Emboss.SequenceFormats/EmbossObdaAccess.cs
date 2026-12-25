// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S127, S1075     // S1075: the paths are those the library builds its file names from
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;

/// <summary>
/// <c>textAccessObda</c> of <c>ajtextdb.c</c> (B09 WP113e): the entries of the files of an OBDA "flat/1" index (<c>config.dat</c>, the key index <c>key_&lt;namespace&gt;.key</c>, the secondary indexes
/// <c>id_&lt;namespace&gt;.index</c>), found as the library finds them - the searches of a sorted index, the sets of the hits of the fields of a query, one entry for every read from its offset in the file on.
/// </summary>
internal static class EmbossObdaAccess
{
    internal readonly record struct Hit(uint File, ulong Offset);

    // the data of the query (TextPObdaQry)
    internal sealed class State
    {
        public required EmbossQueryEnv Env;
        public required EmbossFeatureReadContext Context;
        public required string Database;
        public readonly List<string> Files = [];
        public bool[] Skip = [];
        public string IndexName = "";
        public Index? Keys;
        public readonly List<Hit> Results = [];
        public bool Closed;

        // the record of the key index that was read last (qryd->idxLine): a search that fails leaves it
        public string Entry = "";
        public uint Division;
        public ulong Offset;

        public string Target = "";

        // the bytes of the record that was read last (textObdaName, a static string of the library): a read beyond the end of an index leaves them
        public string Bytes = "";
        public int OpenFile = -1;
        public string? OpenText;
    }

    // an index file: four characters with the size of a record, then the records (TextPObdaFile)
    internal sealed class Index(string name, string text, int size, long records)
    {
        public long Records => records;

        /// <summary>The name the messages print.</summary>
        public string Name => name;

        // ajReadbinStrTrim: the bytes of the record as C text without the spaces at its end; what is not there keeps the bytes of the record read before
        public string Record(long number, State state)
        {
            if (number < 0)
                throw Fault($"a record before the start of the index '{name}' is read");
            long start = Math.Min(4 + number * size, text.Length);
            int there = (int)Math.Min(size, text.Length - start);
            string record = text.Substring((int)start, there);
            if (there < size && state.Bytes.Length > there)
                record += state.Bytes[there..Math.Min(size, state.Bytes.Length)];
            int nul = record.IndexOf('\0', StringComparison.Ordinal);
            state.Bytes = (nul >= 0 ? record[..nul] : record).TrimEnd(' ');
            return state.Bytes;
        }
    }

    private static InvalidOperationException Fault(string why) => new($"The reference program dies by a fault (or reads memory it has not set) on this OBDA index: {why}.");

    private static EmbossQueryParse.ReadResult Fail() => new(false, null, "", false);

    // ajFileNewInNamePathS: the directory, "./" for none, with its slash
    private static string Join(string directory, string name)
    {
        if (directory.Length == 0)
            return "./" + name;
        return (directory.EndsWith('/') ? directory : directory + "/") + name;
    }

    /// <summary><c>textAccessObda</c>.</summary>
    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.QueryType == EmbossQueryType.All)
            return All(qry, env, context);
        var state = qry.Obda;
        if (state is null)
        {
            state = Open(qry, env, context);
            if (state is null)
                return Fail();
            qry.Obda = state;
            if (qry.QueryType == EmbossQueryType.Entry)
                Entry(qry, state);
            if (qry.QueryType == EmbossQueryType.Query)
                Query(qry, state);
        }

        EmbossQueryParse.ReadResult? result = null;
        if (state.Results.Count > 0)
            result = Next(qry, state);
        return result ?? Fail();
    }

    // textObdaQryNext: the next hit, read from its offset to the end of its file
    private static EmbossQueryParse.ReadResult? Next(EmbossQuery qry, State state)
    {
        var hit = state.Results[0];
        state.Results.RemoveAt(0);
        if (state.OpenText is null || hit.File != (uint)state.OpenFile)
        {
            state.OpenFile = (int)hit.File;
            bool open = state.OpenText is not null;
            state.OpenText = state.Env.Files(state.Files[(int)hit.File]);
            if (state.OpenText is null && open)
                throw new InvalidOperationException(EmbossQueryParse.ReadResult.HitFaultMessage);
            if (state.OpenText is null)
            {
                state.Context.Error($"Cannot open file '{state.Files[(int)hit.File]}' for database '{state.Database}'");
                return null;
            }
        }

        if (!qry.CaseId)
            qry.QryDone = true;
        long offset = (long)Math.Min(hit.Offset, (ulong)state.OpenText.Length);
        string name = state.Files[state.OpenFile];
        Func<EmbossQueryParse.ReadResult> again = () => Access(qry, state.Env, state.Context);
        return offset == 0
            ? new EmbossQueryParse.ReadResult(true, state.OpenText, name, false, state.Database) { Next = again }
            : new EmbossQueryParse.ReadResult(true, state.OpenText, name, false, state.Database) { Offset = offset, Next = again };
    }

    // textObdaQryOpen: the configuration, the files left out, the key index
    private static State? Open(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.IndexDir.Length == 0)
        {
            context.Error($"no indexdir defined for database '{qry.DbName}'");
            return null;
        }

        var state = new State { Env = env, Context = context, Database = qry.DbName };
        Configuration(qry, state);
        state.Skip = new bool[state.Files.Count];
        for (int i = 0; i < state.Files.Count; i++)
        {
            // ajFilenameReplacePathS: the directory of the definition is put in front of a name that has none
            string full = state.Files[i];
            if (qry.Directory.Length > 0 && !full.Contains('/', StringComparison.Ordinal) && full.Length > 0)
                full = Join(qry.Directory, full);
            state.Skip[i] = !EmbossIndexAccess.Included(full, qry.Exclude, qry.Filename);
        }

        state.Keys = OpenIndex(qry.IndexDir, state.IndexName, env);
        if (state.Keys is null)
        {
            context.Error($"Cannot open OBDA index file '{state.IndexName}' for database '{qry.DbName}'");
            return null;
        }

        return state;
    }

    // textObdaConfigOpen: config.dat of the index directory, else of <directory>/<dbalias>
    private static void Configuration(EmbossQuery qry, State state)
    {
        string? text = state.Env.Files(Join(qry.IndexDir, "config.dat")) ?? state.Env.Files(Join($"{qry.Directory}/{qry.DbAlias}", "config.dat"));
        if (text is null)
            throw new EmbossFatalException($"\n   EMBOSS An error in ajtextdb.c at line 6288:\nFailed to open OBDA config file 'config.dat' in {qry.IndexDir} or {qry.Directory}/{qry.DbAlias}");

        var file = new EmbossLineFile(text);
        _ = file.ReadTrim(out string first);
        if (first != "index\tflat/1")
            state.Context.Error($"Obda index '<null>' in format '{first}'");      // %F of a structure that is no file
        while (file.ReadTrim(out string line))
        {
            var words = line.Split([' ', '\t', '\n', '\r'], StringSplitOptions.RemoveEmptyEntries);
            if (words.Length == 0)
                continue;
            if (words[0].StartsWith("fileid_", StringComparison.Ordinal))
                state.Files.Add(words.Length > 1 ? words[1] : "");
            else if (words[0] == "primary_namespace")
                state.IndexName = $"key_{(words.Length > 1 ? words[1] : "<null>")}.key";
        }
    }

    // textObdaFileOpen; null when the file cannot be opened
    private static Index? OpenIndex(string directory, string name, EmbossQueryEnv env)
    {
        string path = Join(directory, name);
        if (name.Length == 0)
            throw Fault("the configuration names no primary namespace");
        if (env.Files(path) is not { } text)
            return null;
        string digits = (text.Length >= 4 ? text[..4] : text + "0000"[text.Length..]).TrimStart(' ', '\t', '\n', '\v', '\f', '\r');
        int size = 0;
        foreach (char c in digits)
        {
            if (!char.IsAsciiDigit(c))
                break;
            size = 10 * size + (c - '0');
        }

        if (size == 0)
            throw Fault($"the index '{path}' gives no record size (a division by zero)");
        if (text.Length < 4)
            throw Fault($"the index '{path}' is shorter than its record size");
        return new Index(path, text, size, (text.Length - 4L) / size);
    }

    // ajStrParseCountC
    private static int Count(string record, string delimiters)
    {
        var tokens = new StrTok(record, delimiters);
        int count = 0;
        while (tokens.Next(out _))
            count++;
        return count;
    }

    private static void BadRecord(State state, Index index, long number) =>
        state.Context.Error($"bad OBDA index record at {((uint)number).ToString(CultureInfo.InvariantCulture)} in '{index.Name}'");

    // textObdaIdxName: the identifier of a record of the key index
    private static string Name(State state, Index index, long number)
    {
        string record = index.Record(number, state);
        if (Count(record, "\t;") != 4)
        {
            BadRecord(state, index, number);
            return "";                                  // no name (NULL), which the string compare of the library takes as the empty text
        }

        _ = new StrTok(record, "\t;").Next(out string name);
        return name;
    }

    // textObdaIdxLine: identifier, file and offset of a record of the key index; a bad record is reported and leaves the values
    private static void Line(State state, Index index, long number)
    {
        string record = index.Record(number, state);
        if (Count(record, "\t") != 4)
        {
            BadRecord(state, index, number);
            return;
        }

        var tokens = new StrTok(record, "\t");
        _ = tokens.Next(out state.Entry);
        _ = tokens.Next(out string token);
        _ = CStr.ToUint(token, out state.Division);
        _ = tokens.Next(out token);
        _ = CStr.ToUlong(token, out state.Offset);
    }

    // qryd->Skip[div]: a division the configuration does not list is read outside the array
    private static bool Skipped(State state) =>
        state.Division < (uint)state.Skip.Length ? state.Skip[state.Division] : throw Fault($"the division {state.Division.ToString(CultureInfo.InvariantCulture)} of an entry is not a file of the configuration");

    private static string Upper(string text) => string.Create(text.Length, text, (span, s) =>
    {
        for (int i = 0; i < s.Length; i++)
            span[i] = s[i] is >= 'a' and <= 'z' ? (char)(s[i] - 32) : s[i];
    });

    // textObdaIdxSearch: the record of the identifier (in upper case) in the key index; -1 when it is not there
    private static long Search(State state, string entry)
    {
        var index = state.Keys!;
        string wanted = Upper(entry);
        long low = 0, high = index.Records - 1, at = 0;
        int order = 0;
        while (low <= high)
        {
            at = (low + high) / 2;
            order = string.CompareOrdinal(wanted, Name(state, index, at));
            if (order == 0)
                break;
            if (order < 0)
                high = at - 1;
            else
                low = at + 1;
        }

        if (order != 0)
            return -1;
        Line(state, index, at);
        return at;
    }

    // textObdaSecName / textObdaSecLine: the key and the identifier of a record of a secondary index
    private static string SecondaryName(State state, Index index, long number)
    {
        _ = new StrTok(index.Record(number, state), "\t").Next(out string name);
        return name;
    }

    private static void SecondaryLine(State state, Index index, long number)
    {
        var tokens = new StrTok(index.Record(number, state), "\t");
        _ = tokens.Next(out _);
        _ = tokens.Next(out state.Target);
    }

    // textObdaSecSearch
    private static long SecondarySearch(State state, Index index, string entry)
    {
        string wanted = Upper(entry);
        if (index.Records < 1)
            return -1;
        long low = 0, high = index.Records, at = (low + high) / 2;
        int order = string.CompareOrdinal(wanted, SecondaryName(state, index, at));
        while (order != 0)
        {
            if (order < 0)
                high = at;
            else
                low = at;
            long next = (low + high) / 2;
            if (next == at)
                return -1;
            at = next;
            order = string.CompareOrdinal(wanted, SecondaryName(state, index, at));
        }

        SecondaryLine(state, index, at);
        return at;
    }

    private static void Add(State state)
    {
        if (!Skipped(state))
            state.Results.Add(new Hit(state.Division, state.Offset));
    }

    // textObdaQryEntry: one identifier (or one key of a secondary index)
    private static void Entry(EmbossQuery qry, State state)
    {
        long found = -1;
        foreach (var field in qry.Fields)
        {
            if (field.Link == 'E' && state.Results.Count > 0)
                continue;
            string? index = field.Field switch { "acc" => "ACC", "sv" => "seqvn", "org" => "taxon", "key" => "keyword", "des" => "des", "gi" => "gi", _ => null };
            if (field.Field == "id")
            {
                found = Search(state, field.Wildquery);
                if (found >= 0)
                    Add(state);
            }
            else if (index is not null && OpenIndex(qry.IndexDir, $"id_{index}.index", state.Env) is { } secondary && SecondarySearch(state, secondary, field.Wildquery) >= 0)
            {
                _ = Search(state, state.Target);
                Add(state);
            }
        }

        if (found >= 0 && state.Results.Count > 0 && !qry.CaseId)
            qry.QryDone = true;
    }

    // ajStrRemoveWild: the text before the first wildcard
    private static string Prefix(string text)
    {
        int at = text.IndexOfAny(['?', '*']);
        return at < 0 ? text : text[..at];
    }

    // the first and the last record of a sorted index whose name is the text (the library compares the whole name), as the two passes of the library find them; null when there is none.
    // The second pass starts one behind the lowest hit of the first for the key index, one before it for a secondary index.
    private static (long First, long Last)? Range(long records, string text, Func<long, string> name, int step)
    {
        long low = 0, high = records - 1, lowest = 0, upper = records - 1, last = records - 1;
        bool none = true;
        while (low <= high)
        {
            long at = (low + high) / 2;
            int order = string.CompareOrdinal(text, name(at));
            if (order == 0)
            {
                if (none)
                {
                    upper = high;
                    none = false;
                    last = at;
                }

                lowest = at;
            }

            if (order > 0)
                low = at + 1;
            else
                high = at - 1;
        }

        return none ? null : (lowest, Last(text, name, lowest + step, upper, last));
    }

    private static long Last(string text, Func<long, string> name, long low, long high, long last)
    {
        while (low <= high)
        {
            long at = (low + high) / 2;
            int order = string.CompareOrdinal(text, name(at));
            if (order == 0)
                last = at;
            if (order < 0)
                high = at - 1;
            else
                low = at + 1;
        }

        return last;
    }

    // textObdaIdxQuery: the identifiers that match a word with wildcards
    private static void IdentifierQuery(State state, string word)
    {
        var index = state.Keys!;
        string wanted = Upper(word), prefix = Prefix(wanted);
        long first = 0, last = index.Records - 1;
        if (prefix.Length > 0)
        {
            if (Range(index.Records, prefix, i => Name(state, index, i), 1) is not { } found)
                return;
            (first, last) = found;
        }

        for (long i = first; i <= last; i++)
        {
            Line(state, index, i);
            if (EmbossWild.Match(state.Entry, wanted) && !Skipped(state))
                state.Results.Add(new Hit(state.Division, state.Offset));
        }
    }

    // textObdaSecFind: the keys of a secondary index that match a word, and the entry of each
    private static void SecondaryFind(EmbossQuery qry, State state, string name, string word)
    {
        if (OpenIndex(qry.IndexDir, $"id_{name}.index", state.Env) is not { } index)
            return;
        string wanted = Upper(word), prefix = Prefix(wanted);
        long first = 0, last = index.Records - 1;
        if (prefix.Length > 0)
        {
            if (Range(index.Records, prefix, i => SecondaryName(state, index, i), -1) is not { } found)
                return;
            (first, last) = found;
        }

        for (long i = first; i <= last; i++)
        {
            if (!EmbossWild.Match(SecondaryName(state, index, i), wanted))
                continue;
            SecondaryLine(state, index, i);
            _ = Search(state, state.Target);
            Add(state);
        }
    }

    // textObdaQryQuery: the hits of the fields are put together as their link operators say, then sorted by file and offset
    private static void Query(EmbossQuery qry, State state)
    {
        if (!qry.CaseId)
            qry.QryDone = true;
        var table = new Dictionary<ulong, Hit>();
        int lastHits = 0;
        foreach (var field in qry.Fields)
        {
            if (field.Link == 'E' && lastHits > 0)
                continue;
            if (field.Field == "id")
            {
                IdentifierQuery(state, field.Wildquery);
            }
            else
            {
                string? name = field.Field switch { "org" => "taxon", "key" => "keyword", "des" => "des", "sv" => "seqvn", "gi" => "gi", "acc" when qry.HasAcc => "ACC", _ => null };
                if (name is not null)
                    SecondaryFind(qry, state, name, field.Wildquery);
            }

            int hits = state.Results.Count;
            var found = new Dictionary<ulong, Hit>();
            foreach (var hit in state.Results)
                found[((ulong)hit.File << 4) + hit.Offset] = hit;                // the key of the library: the file shifted by four bits
            state.Results.Clear();
            switch (field.Link)
            {
                case '&':
                    foreach (ulong key in table.Keys.Where(k => !found.ContainsKey(k)).ToList())
                        table.Remove(key);
                    break;
                case '^' or 'E':
                    foreach (var (key, hit) in found)
                    {
                        if (!table.Remove(key))
                            table.Add(key, hit);
                    }

                    break;
                case '!':
                    foreach (ulong key in found.Keys)
                        table.Remove(key);
                    break;
                default:
                    foreach (var (key, hit) in found)
                        table[key] = hit;
                    break;
            }

            lastHits = hits;
        }

        state.Results.AddRange(table.Values.Distinct().OrderBy(h => h.File).ThenBy(h => h.Offset));
    }

    // textObdaAll: the files of the configuration that are not left out, read one after the other
    private static EmbossQueryParse.ReadResult All(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.IndexDir.Length == 0)
        {
            context.Error($"no indexdir defined for database {qry.DbName}");
            return Fail();
        }

        if (Open(qry, env, context) is not { } state)
            return Fail();
        var names = state.Files.Where(f => EmbossIndexAccess.Included(f, qry.Exclude, qry.Filename)).ToList();
        if (!qry.CaseId)
            qry.QryDone = true;
        var list = EmbossQueryParse.ReadResult.OfList([.. names.Select(env.Files)], names.Count > 0 ? names[0] : "", qry.DbName);
        return list.Ok ? list with { Names = names, PerFileNames = true } : list;
    }
}
