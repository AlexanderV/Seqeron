// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;

/// <summary>
/// The sequence access method <c>das</c> (<c>seqAccessDAS</c> of <c>ajseqdb.c</c>): the <c>sequence</c> command of a DAS server for the segments of the query; the reply is read by the format <c>das</c>.
/// This port opens no connection: the reply comes from <see cref="EmbossRunEnvironment.ServerReplies"/>. <see cref="Features"/> is the feature method of the same name. B09 WP113f.
/// </summary>
internal static class EmbossDasAccess
{
    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.QryDone || !EmbossTextAccess.QueryUrl(qry, context, out string host, out int port, out string path))
            return Failed();
        if (!path.EndsWith('/'))
            path += "/";

        var segments = new StringBuilder();
        foreach (var field in qry.Fields)
        {
            if (field.Field is not ("segment" or "id"))
                continue;
            segments.Append(segments.Length == 0 ? "segment=" : ";segment=").Append(field.Wildquery);
            if (qry.SeqinEnd > 0)
                segments.Append(CultureInfo.InvariantCulture, $":{unchecked((uint)qry.SeqinBegin)},{unchecked((uint)qry.SeqinEnd)}");
        }

        var reply = EmbossHttp.Read(qry, env, host, port, $"{path}sequence?{segments}", context);
        qry.QryDone = true;
        if (reply is null)
            return Failed();
        reply.HtmlNoheader((held, url) => held.Load(EmbossHttp.ReadUrl(url, env, context)), context);
        return new EmbossQueryParse.ReadResult(true, "", "", false) { Lines = reply.Lines, LastLine = reply.Last };
    }

    /// <summary>
    /// The feature access method <c>das</c> (<c>featAccessDas</c> of <c>ajfeatdb.c</c>): the <c>features</c> command of a DAS server for the query (the field <c>id</c> as <c>segment</c>, another field by its name; with the range of the
    /// query after each); the reply is read by the format of the database.
    /// </summary>
    public static EmbossQueryParse.ReadResult Features(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.QryDone || !EmbossTextAccess.QueryUrl(qry, context, out string host, out int port, out string path))
            return Failed();
        if (!path.EndsWith('/'))
            path += "/";

        var query = new StringBuilder();
        foreach (var field in qry.Fields)
        {
            if (query.Length > 0)
                query.Append(';');
            query.Append(field.Field.Equals("id", StringComparison.OrdinalIgnoreCase) ? "segment" : field.Field).Append('=').Append(field.Wildquery);
            if (qry.SeqinEnd > 0)
                query.Append(CultureInfo.InvariantCulture, $":{unchecked((uint)qry.SeqinBegin)},{unchecked((uint)qry.SeqinEnd)}");
        }

        var reply = EmbossHttp.Read(qry, env, host, port, $"{path}features?{query}", context);
        qry.QryDone = true;
        if (reply is null)
            return Failed();
        reply.HtmlNoheader((held, url) => held.Load(EmbossHttp.ReadUrl(url, env, context)), context);
        return new EmbossQueryParse.ReadResult(true, "", "", false) { Lines = reply.Lines, LastLine = reply.Last };
    }

    private static EmbossQueryParse.ReadResult Failed() => new(false, null, "", false);
}
