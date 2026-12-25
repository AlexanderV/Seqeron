// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;

/// <summary>
/// The connection to an SQL server of <c>ajsql.c</c> for the access methods that ask one. This port opens no connection: <see cref="EmbossRunEnvironment.ServerReplies"/> holds, by the address of the database, a blank
/// and the statement, what the server answers - the rows, one to a line, the columns between tabs, <c>\N</c> for NULL and <c>\t</c>, <c>\n</c>, <c>\\</c> for a tab, a line end and a backslash of a value; or
/// <c>\E</c> and the message of the client library for a statement the server refuses. A null value for the address alone: the connection cannot be made. B09 WP113f.
/// </summary>
internal static class EmbossSqlClient
{
    /// <summary>A connection: the address as the configuration writes it and the server of its method.</summary>
    public sealed record Connection(string Url, bool Postgres);

    /// <summary><c>ajSqlconnectionNewData</c>: null when no connection is made (only a port that is no number says so here).</summary>
    public static Connection? Connect(string url, string method, string port, EmbossFeatureReadContext context)
    {
        bool postgres = method.Equals("postgresql", StringComparison.OrdinalIgnoreCase);
        if (!postgres && !method.Equals("mysql", StringComparison.OrdinalIgnoreCase))
            return null;
        if (!postgres && !CStr.ToUint(port, out _))
        {
            context.Warn($"sqlconnectionMysqlNewData could not parse port '{port}' into an AJAX unsigned integer value.");
            return null;
        }

        return EmbossRunEnvironment.Current.ServerReplies?.TryGetValue(url, out string? refused) == true && refused is null ? null : new Connection(url, postgres);
    }

    /// <summary><c>ajSqlstatementNewRun</c> and the rows of the result (a value that is NULL is null): null when there is no connection or the server refuses the statement.</summary>
    /// <exception cref="NotSupportedException">The answer of the server is not given.</exception>
    public static List<string?[]>? Run(Connection? connection, string statement, EmbossFeatureReadContext context)
    {
        if (connection is null)
            return null;
        string key = $"{connection.Url} {statement.TrimEnd(' ', '\t', '\n', '\r', '\v', '\f')}";        // a server drops the blanks at the end of a statement: the address and the statement as the server records it
        if (EmbossRunEnvironment.Current.ServerReplies?.TryGetValue(key, out string? reply) != true)
            throw new NotSupportedException($"The database is an SQL server and this port opens no connection: give what the server answers to '{key}' in EmbossRunEnvironment.ServerReplies (a null value for '{connection.Url}': no connection).");
        if (reply is null)
            return null;
        if (reply.StartsWith("\\E", StringComparison.Ordinal))
        {
            var (call, server) = connection.Postgres ? ("PQexec", "PostgreSQL") : ("mysql_real_query", "MySQL");
            context.Warn($"sqlstatement{(connection.Postgres ? "Postgresql" : "Mysql")}NewRun encountered an error upon calling {call}.\n  statement: {statement}\n  {server} error: {reply[2..]}\n");
            return null;
        }

        var rows = new List<string?[]>();
        var lines = reply.Split('\n');
        for (int i = 0; i < lines.Length; i++)
        {
            if (i == lines.Length - 1 && lines[i].Length == 0)
                break;
            rows.Add([.. lines[i].Split('\t').Select(Value)]);
        }

        return rows;
    }

    private static string? Value(string written)
    {
        if (written == "\\N")
            return null;
        if (!written.Contains('\\', StringComparison.Ordinal))
            return written;
        var value = new StringBuilder(written.Length);
        bool escaped = false;
        foreach (char c in written)
        {
            if (!escaped && c == '\\')
            {
                escaped = true;
                continue;
            }

            value.Append(!escaped ? c : c switch { 't' => '\t', 'n' => '\n', _ => c });
            escaped = false;
        }

        return value.ToString();
    }
}

/// <summary>
/// The sequence access method <c>sql</c> (<c>seqAccessSql</c> of <c>ajseqdb.c</c>): one <c>SELECT</c> of the sequence and identifier columns (and those the attribute <c>return</c> names) of the table for the query, on
/// a MySQL or PostgreSQL server; every row becomes a line, its values between tabs, that the format of the database reads. B09 WP113f.
/// </summary>
internal static class EmbossSqlAccess
{
    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        // the attribute "sequence" is read for a database of a server only (ajNamDbGetDbalias always answers, so the other branch never is taken: the SELECT of any other database names no sequence column)
        string dbSequence = "", table;
        if (qry.SvrName.Length > 0)
        {
            string? alias = null;
            if (env.Names!.CachedServerDatabase(qry.DbName, qry.SvrName) is { } found)
            {
                dbSequence = EmbossQueryParse.Attribute(env, found.Database, "sequence") ?? "";
                alias = EmbossQueryParse.Attribute(env, found.Database, "dbalias");
            }

            table = alias is { Length: > 0 } ? alias : qry.DbName;
        }
        else
        {
            var own = env.Names!.Database(qry.DbName) ?? throw new EmbossFatalException($"\n   EMBOSS An error in ajnam.c at line 8344:\n{qry.DbName} is not a known database");
            table = EmbossQueryParse.Attribute(env, own, "dbalias") is { Length: > 0 } alias ? alias : qry.DbName.ToLowerInvariant();
        }

        // ajNamDbGetUrl: the address of the database of this name, also for a database of a server
        var db = env.Names!.Database(qry.DbName) ?? throw new EmbossFatalException($"\n   EMBOSS An error in ajnam.c at line 8300:\n{qry.DbName} is not a known database");
        string url = EmbossQueryParse.Attribute(env, db, "url") ?? "";
        if (url.Length == 0)
        {
            context.Error($"no URL defined for database {qry.DbName}");
            return new EmbossQueryParse.ReadResult(false, null, "", false);
        }

        var parts = EmbossHttp.Parts(url);
        var connection = EmbossSqlClient.Connect(url, parts.Method, parts.Port.Length > 0 ? parts.Port : "3306", context);
        if (connection is null)
            context.Error("Could not connect to SQL database server");

        // ajQueryGetId: the word of the first field id
        string id = qry.Fields.FirstOrDefault(f => f.Field == "id")?.Wildquery ?? "<null>";
        string compare = qry.QueryType switch
        {
            EmbossQueryType.Entry => $"='{id}'",
            EmbossQueryType.Query => $" LIKE '{id}'".Replace('*', '%').Replace('?', '_'),
            EmbossQueryType.All => " LIKE '%'",
            _ => "",
        };
        var statement = new StringBuilder().Append(CultureInfo.InvariantCulture, $"SELECT {dbSequence},{qry.DbIdentifier}");
        if (qry.DbReturn.Length > 0)
            statement.Append(',').Append(qry.DbReturn);
        statement.Append(CultureInfo.InvariantCulture, $" FROM {table} WHERE {qry.DbIdentifier}{compare}");
        if (qry.DbFilter.Length > 0)
            statement.Append(' ').Append(qry.DbFilter);
        statement.Append(';');

        var rows = EmbossSqlClient.Run(connection, statement.ToString(), context);
        if (rows is null)
            context.Error($"Could not execute SQL statement [{statement}]");

        var lines = new List<string>();
        foreach (var row in rows ?? [])
            lines.Add(Line(row, connection!.Postgres));
        if (!qry.CaseId)
            qry.QryDone = true;
        return new EmbossQueryParse.ReadResult(true, "", "", false) { Lines = lines, Nofile = true };
    }

    // the columns of a row between tabs: the client of MySQL gives no value for NULL (the sequence or identifier is then empty, and the other columns end before the first NULL); the client of PostgreSQL gives ""
    private static string Line(string?[] row, bool postgres)
    {
        var line = new StringBuilder(row.Length > 0 ? row[0] : "").Append('\t').Append(row.Length > 1 ? row[1] : "");
        for (int i = 2; i < row.Length && (postgres || row[i] is not null); i++)
            line.Append('\t').Append(row[i]);
        return line.ToString();
    }
}
