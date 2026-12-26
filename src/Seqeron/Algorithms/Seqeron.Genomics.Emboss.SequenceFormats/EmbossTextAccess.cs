// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S127
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Text;

/// <summary>
/// The text access methods of <c>ajtextdb.c</c> that build a command or an address from the query of a database: <c>app</c> / <c>external</c> (<c>textAccessApp</c>), <c>srs</c> / <c>srsfasta</c> (<c>textAccessSrs</c>,
/// <c>textAccessSrsfasta</c>); the methods that ask a server are in the other part of the class (<see cref="Remote"/>, <see cref="Url"/>). The port runs no program and opens no connection: a command is read through
/// <see cref="EmbossQueryParse.PipeOutput"/>.
/// </summary>
internal static partial class EmbossTextAccess
{
    /// <summary><c>textAccessApp</c>: the command is the <c>app</c> of the definition with the word of the last field (<c>%s</c>), or <c>app database:word</c>.</summary>
    /// <exception cref="InvalidOperationException">The application has a conversion for which the library passes no argument.</exception>
    public static EmbossQueryParse.ReadResult Application(EmbossQuery qry, EmbossFeatureReadContext context)
    {
        if (qry.Application.Length == 0)
        {
            context.Error($"APP access: application not defined for {qry.DbName}");
            return Fail();
        }

        // every field prints the command anew, so the last one stands
        string? wild = qry.Fields.Count > 0 ? qry.Fields[^1].Wildquery : null;
        string command = qry.Application.Contains("%s", StringComparison.Ordinal)
            ? Format(qry.Application, wild ?? "*") + " |"
            : $"{qry.Application} {qry.DbName}:{wild ?? "*"}|";
        return Command(qry, command, context);
    }

    /// <summary><c>textAccessSrs</c> (the entries as text) and <c>textAccessSrsfasta</c> (in FASTA format): the call of <c>getz</c> (or of the <c>app</c> of the definition).</summary>
    public static EmbossQueryParse.ReadResult Srs(EmbossQuery qry, EmbossFeatureReadContext context)
    {
        bool fasta = qry.Method == "srsfasta";
        string program = qry.Application.Length > 0 ? qry.Application : "getz";
        var line = new StringBuilder(program).Append(fasta ? " -d -sf fasta '" : " -e '");
        bool organisms = !fasta && qry.Organisms.Length > 0, space = !fasta && qry.Namespace.Length > 0;
        if (organisms)
            line.Append('[').Append(qry.DbName).Append("-org:").Append(qry.Organisms).Append("]&(");
        if (space)
            line.Append('[').Append(qry.DbName).Append("-ns:").Append(qry.Namespace).Append("]&(");
        int fields = 0;
        foreach (var field in qry.Fields)
        {
            if (fields++ > 0)
                line.Append(field.Link switch { '&' => '&', '!' => '!', _ => '|' });
            if (field.Field == "gi")
            {
                // the library prints this field over the command, not behind it
                line.Clear().Append('[').Append(qry.DbAlias).Append("-gid:").Append(field.Wildquery).Append(']');
            }
            else
            {
                string name = qry.HasAcc && field.Field == "acc" ? "acc" : field.Field;
                line.Append('[').Append(qry.DbAlias).Append('-').Append(name).Append(':').Append(field.Wildquery).Append(']');
            }
        }

        if (fields == 0)
            line.Append(qry.DbAlias);
        if (space)
            line.Append(')');
        if (organisms)
            line.Append(')');
        return Command(qry, line.Append("'|").ToString(), context);
    }

    /// <summary>
    /// The other text access methods of a database that ask a server or read an OBDA index, and <c>wsdbfetch</c> / <c>ebeye</c> (SOAP: the installed library is built without it): they are tried for every data type, sequences
    /// included (<c>ajQuerystrParseRead</c>). Null for any other method.
    /// </summary>
    /// <exception cref="NotSupportedException">The reply of a server is not given.</exception>
    /// <exception cref="EmbossFatalException">The library dies.</exception>
    public static EmbossQueryParse.ReadResult? Remote(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        switch (qry.Method)
        {
            case "wsdbfetch":
                context.Warn("Cannot use access method wsdbfetch without Axis2C enabled");
                return Fail();
            case "ebeye":
                // ajNamSvrGetDbalias of the server of the database, which a DBNAME definition does not have
                throw new EmbossFatalException("\n   EMBOSS An error in ajnam.c at line 7549:\n is not a known server");
            case "dbfetch":
                return Dbfetch(qry, env, context);
            case "srswww":
                return Srswww(qry, env, context);
            case "seqhound":
                return Seqhound(qry, env, context);
            case "mrs" or "mrs3" or "mrs4":
                return Mrs(qry, env, context);
            case "entrez":
                return Entrez(qry, env, context);
            case "obda":
                return EmbossObdaAccess.Access(qry, env, context);
            default:
                return null;
        }
    }

    private static EmbossQueryParse.ReadResult Fail() => new(false, null, "", false);

    // ajFilebuffNewNameS of a name that ends with '|': the output of the command (empty when it cannot be run)
    private static EmbossQueryParse.ReadResult Command(EmbossQuery qry, string command, EmbossFeatureReadContext context)
    {
        string text = EmbossQueryParse.PipeOutput(command, context);
        if (!qry.CaseId)
            qry.QryDone = true;
        return new EmbossQueryParse.ReadResult(true, text, command, false, qry.DbName);
    }

    // ajFmtPrintS of the application with the one argument the library passes: "%s" and "%%"
    private static string Format(string application, string word)
    {
        var text = new StringBuilder();
        bool used = false;
        for (int i = 0; i < application.Length; i++)
        {
            char c = application[i];
            if (c != '%')
            {
                text.Append(c);
                continue;
            }

            char next = i + 1 < application.Length ? application[i + 1] : '\0';
            if (next == '%')
                text.Append('%');
            else if (next == 's' && !used)
            {
                text.Append(word);
                used = true;
            }
            else
                throw new InvalidOperationException($"The reference program reads an argument it does not have for the application '{application}' of a database: its result is not defined.");
            i++;
        }

        return text.ToString();
    }
}
