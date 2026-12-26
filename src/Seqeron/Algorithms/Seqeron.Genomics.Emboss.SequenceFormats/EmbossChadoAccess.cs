// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;

/// <summary>
/// The feature access method <c>chado</c> (<c>featAccessChado</c> of <c>ajfeatdb.c</c>): the features of a CHADO database on a MySQL or PostgreSQL server - one <c>SELECT</c> of the feature of the query and, for each row, one of the
/// features located on it. The features become the table of the input; there are no lines. This port opens no connection: the rows come from <see cref="EmbossRunEnvironment.ServerReplies"/>. B09 WP113f.
/// </summary>
internal static class EmbossChadoAccess
{
    private const string Query1 =
        "SELECT feature.name, feature.uniquename,\n" +
        " (SELECT COUNT(*) FROM featureloc WHERE feature.feature_id = featureloc.srcfeature_id),\n" +
        " srcfeatureloc.srcfeature_id, srcfeature.uniquename, srcfeatureloc.fmin, srcfeatureloc.fmax, srcfeatureloc.strand, srcfeatureloc.phase,\n" +
        " feature.seqlen, cvterm.name, db.name, feature.timelastmodified, feature.is_obsolete\n" +
        " FROM feature\n" +
        " LEFT JOIN cvterm ON cvterm.cvterm_id = feature.type_id\n" +
        " LEFT OUTER JOIN dbxref ON dbxref.dbxref_id = feature.dbxref_id\n" +
        " LEFT OUTER JOIN db USING (db_id)\n" +
        " LEFT OUTER JOIN featureloc srcfeatureloc ON feature.feature_id = srcfeatureloc.feature_id\n" +
        " LEFT OUTER JOIN feature srcfeature ON srcfeature.feature_id = srcfeatureloc.srcfeature_id\n" +
        " WHERE feature.";

    private const string Query2 =
        "SELECT sfeature.name, sfeature.uniquename, relation.name, object.uniquename, object_type.name, featureloc.fmin, featureloc.fmax, featureloc.strand, featureloc.phase,\n" +
        " cvterm.name, db.name, analysis.program, analysisfeature.rawscore, sfeature.timelastmodified, sfeature.is_obsolete\n" +
        " FROM feature\n" +
        " JOIN featureloc ON feature.feature_id = featureloc.srcfeature_id\n" +
        " JOIN feature sfeature ON sfeature.feature_id = featureloc.feature_id\n" +
        " LEFT OUTER JOIN feature_relationship ON sfeature.feature_id = feature_relationship.subject_id\n" +
        " LEFT OUTER JOIN cvterm relation ON relation.cvterm_id = feature_relationship.type_id\n" +
        " LEFT OUTER JOIN feature object ON object.feature_id = feature_relationship.object_id\n" +
        " LEFT OUTER JOIN cvterm object_type ON object.type_id = object_type.cvterm_id\n" +
        " JOIN cvterm ON cvterm.cvterm_id = sfeature.type_id\n" +
        " LEFT OUTER JOIN dbxref ON dbxref.dbxref_id = sfeature.dbxref_id\n" +
        " LEFT OUTER JOIN db USING (db_id)\n" +
        " LEFT OUTER JOIN analysisfeature ON sfeature.feature_id=analysisfeature.feature_id\n" +
        " LEFT OUTER JOIN analysis USING(analysis_id)\n" +
        " WHERE \n";

    /// <summary><c>featAccessChado</c>: the table of the query (also when the access fails for a result without rows).</summary>
    /// <exception cref="EmbossFeatureDiedException">A statement cannot be run: the library ends the program.</exception>
    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        string seqid = "";
        var filter = new StringBuilder();
        foreach (var field in qry.Fields)
        {
            string name = field.Field, value = field.Wildquery;
            if (name.Equals("id", StringComparison.OrdinalIgnoreCase))
            {
                seqid = value;
                name = "uniquename";
            }

            if (filter.Length > 0)
                filter.Append(" AND ");
            if (value.AsSpan().IndexOfAny('*', '?') >= 0)
                filter.Append(CultureInfo.InvariantCulture, $" {name} LIKE '{value.Replace('*', '%').Replace('?', '_')}'");
            else
                filter.Append(CultureInfo.InvariantCulture, $"{name} = '{value}'");
        }

        if (qry.DbFilter.Length > 0)
            filter.Append(CultureInfo.InvariantCulture, $" AND {qry.DbFilter}");

        var table = new EmbossSeqFeatureTable(context) { SeqId = seqid };
        var connection = Connect(qry, env, context);
        bool rows = QueryFeatures(connection, filter.ToString(), table, qry, context);
        qry.QryDone = true;
        return new EmbossQueryParse.ReadResult(rows, "", "", false) { Table = table };
    }

    // featChadoConnect
    private static EmbossSqlClient.Connection? Connect(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var db = env.Names!.Database(qry.DbName) ?? throw new EmbossFatalException($"\n   EMBOSS An error in ajnam.c at line 8300:\n{qry.DbName} is not a known database");
        string url = EmbossQueryParse.Attribute(env, db, "url") ?? "";
        if (url.Length == 0)
        {
            context.Error($"no URL defined for database {qry.DbName}");
            return null;
        }

        var parts = EmbossHttp.Parts(url);
        var connection = EmbossSqlClient.Connect(url, parts.Method, parts.Port.Length > 0 ? parts.Port : "3306", context);
        if (connection is null)
            context.Error("Could not connect to database server");
        return connection;
    }

    // a statement that cannot be run: ajErr, then ajExitBad / ajExitAbort - the program ends with its messages
    private static List<string?[]> Run(EmbossSqlClient.Connection? connection, string statement, EmbossFeatureReadContext context)
    {
        if (EmbossSqlClient.Run(connection, statement, context) is { } rows)
            return rows;
        context.Error($"Could not execute SQL statement [{statement}]");
        throw new EmbossFeatureDiedException(context.Messages[^1], [.. context.Messages.Take(context.Messages.Count - 1)]);
    }

    // featChadoQryfeatureQuery: false when the result has no rows
    private static bool QueryFeatures(EmbossSqlClient.Connection? connection, string filter, EmbossSeqFeatureTable table, EmbossQuery qry, EmbossFeatureReadContext context)
    {
        var rows = Run(connection, Query1 + filter + "\n", context);
        foreach (var row in rows)
        {
            string region = FeatureRow(table, new Columns(row, connection!.Postgres), qry);
            ChildFeatures(connection!, table, region, context);
        }

        return rows.Count > 0;
    }

    // featChadoQryfeatureRow: the feature of the query; the name of the sequence region it is on (else its own) is returned
    private static string FeatureRow(EmbossSeqFeatureTable table, Columns row, EmbossQuery qry)
    {
        string name = row.Text(), uniquename = row.Text();
        row.Text();                                             // the number of the features located on it: used for a debug message only
        row.Text();                                             // srcfeature_id
        string region = row.Text();
        int regionStart = row.Int(1), regionEnd = row.Int(0);
        char strand = Strand(row.Int(0));
        int frame = row.Int(0), seqlen = row.Int(0);
        string type = row.Text(), source = row.Text();
        string modified = Time(row.Value());
        bool obsolete = Bool(row.Value());
        if (source.Length == 0)
            source = qry.DbName;
        int start = 1;
        if (qry.SeqinEnd != 0)
        {
            start = qry.SeqinBegin;
            seqlen = qry.SeqinEnd;
        }

        regionStart = unchecked(regionStart + 1);
        var feature = table.NewNuc(source, type, region.Length > 0 ? regionStart : start, region.Length > 0 ? regionEnd : seqlen, 0f, strand, frame, 0, 0, 0, null, null, 0, null)
            ?? throw Fault("a feature without a type is given its tags");
        EmbossSeqFeatureTable.GfftagAdd(feature, "ID", uniquename);
        EmbossSeqFeatureTable.GfftagAdd(feature, "Name", name);
        EmbossSeqFeatureTable.GfftagAdd(feature, "timelastmodified", modified);
        if (obsolete)
            EmbossSeqFeatureTable.GfftagAdd(feature, "isObsolete", "true");
        if (region.Length == 0)
            return uniquename;
        table.SeqId = region;
        return region;
    }

    // featChadoChildfeatureQuery: the features located on the region, within the positions of the last feature of the table
    private static void ChildFeatures(EmbossSqlClient.Connection connection, EmbossSeqFeatureTable table, string region, EmbossFeatureReadContext context)
    {
        var last = table.Features[^1];
        string statement = string.Create(CultureInfo.InvariantCulture,
            $"{Query2} feature.uniquename='{region}' AND ((featureloc.fmin>{last.Start} AND featureloc.fmin<{last.End}) OR (featureloc.fmax>={last.Start} AND featureloc.fmax<={last.End}))\n");
        foreach (var row in Run(connection, statement, context))
            ChildRow(table, new Columns(row, connection.Postgres));
    }

    // featChadoChildfeatureRow
    private static void ChildRow(EmbossSeqFeatureTable table, Columns row)
    {
        string name = row.Text(), entry = row.Text(), relation = row.Text(), parent = row.Text(), parentType = row.Text();
        int start = row.Int(0), end = row.Int(0);
        char strand = Strand(row.Int(0));
        int frame = row.Int(0);
        string type = row.Text(), sourceDb = row.Text(), sourceProgram = row.Text();
        float score = row.Float();
        string modified = Time(row.Value());
        bool obsolete = Bool(row.Value());
        string source = sourceDb;
        if (source.Length == 0)
            source = sourceProgram.Length > 0 ? sourceProgram : ".";

        var previous = table.Features[^1];
        start = unchecked(start + 1);
        EmbossSeqFeature? feature = null;
        if (start == previous.Start && end == previous.End)
        {
            var first = previous.GffTags.Count > 0 ? previous.GffTags[0] : throw Fault("the first tag of a feature that has none is compared");
            if (entry == first.Value)
                feature = previous;
        }

        bool update = feature is not null;
        if (feature is null)
        {
            feature = table.NewNuc(source, type, start, end, score, strand, frame, 0, 0, 0, null, null, 0, null) ?? throw Fault("a feature without a type is given its tags");
            EmbossSeqFeatureTable.GfftagAdd(feature, "ID", entry);
            EmbossSeqFeatureTable.GfftagAdd(feature, "Name", name);
            if (feature.Type == "SO:0000110")
                EmbossSeqFeatureTable.GfftagAdd(feature, "type", type);
        }

        if (relation is "part_of" or "proper_part_of" or "partof" or "producedby")
        {
            EmbossSeqFeatureTable.GfftagAdd(feature, "Parent", parent);
            EmbossSeqFeatureTable.GfftagAdd(feature, "parent_type", parentType);
        }
        else if (relation == "derives_from")
        {
            EmbossSeqFeatureTable.GfftagAdd(feature, "Derives_from", parent);
            EmbossSeqFeatureTable.GfftagAdd(feature, "parent_type", parentType);
        }
        else if (relation.Length > 0)
        {
            EmbossSeqFeatureTable.GfftagAdd(feature, relation, parent);
            EmbossSeqFeatureTable.GfftagAdd(feature, "object_type", parentType);
        }

        if (update)
            return;
        EmbossSeqFeatureTable.GfftagAdd(feature, "timelastmodified", modified);
        if (obsolete)
            EmbossSeqFeatureTable.GfftagAdd(feature, "isObsolete", "true");
    }

    private static InvalidOperationException Fault(string what) => new($"The reference program dies by a fault: {what}.");

    private static char Strand(int value) => value switch { 1 => '+', -1 => '-', _ => '\0' };

    // ajSqlcolumnToTime (ajTimeSetS: the fields that are not read are 0, mktime brings them into range) printed by %D: dd/mm/yy; a value that gives no time leaves the structure of zeros
    private static string Time(string? value) =>
        value is not null && EmbossRunEnvironment.ParseTimeToday(value) is { } time ? time.ToString("dd'/'MM'/'yy", CultureInfo.InvariantCulture) : "00/01/00";

    // ajSqlcolumnToBool (ajStrToBool: the value, whatever the function answers)
    private static bool Bool(string? value)
    {
        if (string.IsNullOrEmpty(value))
            return false;
        char first = value[0];
        if (first is 'Y' or 'y' or 'T' or 't' or (>= '1' and <= '9'))
            return true;
        return first is '0' or '+' or '-' && value.AsSpan().IndexOfAnyInRange('1', '9') >= 0;
    }

    // the columns of a row in their order. The client of MySQL gives no value for NULL (a number of the caller then stays as it was), the client of PostgreSQL gives the empty value (a number is then 0)
    private sealed class Columns(string?[] row, bool postgres)
    {
        private int _next;

        public string? Value()
        {
            string? value = _next < row.Length ? row[_next++] : null;
            return value ?? (postgres ? "" : null);
        }

        public string Text() => Value() ?? "";

        public int Int(int held)
        {
            string? value = Value();
            if (value is null)
                return held;
            return CStr.ToInt(value, out int number) ? number : 0;
        }

        public float Float()
        {
            string? value = Value();
            return value is not null && CStr.ToFloat(value, out float number) ? number : 0f;
        }
    }
}
