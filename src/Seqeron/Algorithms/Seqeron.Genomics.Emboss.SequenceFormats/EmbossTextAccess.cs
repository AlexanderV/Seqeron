// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S127
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Text;

/// <summary>
/// The text access methods of <c>ajtextdb.c</c> that build a command or an address from the query of a database: <c>app</c> / <c>external</c> (<c>textAccessApp</c>), <c>srs</c> / <c>srsfasta</c> (<c>textAccessSrs</c>,
/// <c>textAccessSrsfasta</c>) and <c>url</c> (<c>textAccessUrl</c>), and what the methods that ask a server or read an OBDA index do before they read anything (<see cref="Remote"/>). The port runs no program and opens no connection: a command
/// is read through <see cref="EmbossQueryParse.PipeOutput"/>.
/// </summary>
internal static class EmbossTextAccess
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

    /// <summary><c>textAccessUrl</c>: a definition without <c>url</c> is refused by the library; the address of one that has it is a request to a server.</summary>
    /// <exception cref="NotSupportedException">The data of a data input come from a network service.</exception>
    public static EmbossQueryParse.ReadResult Url(EmbossQuery qry, EmbossFeatureReadContext context)
    {
        if (qry.Fields.Count == 0)
            return Fail();
        if (qry.DbUrl.Length == 0)
        {
            context.Error($"no URL defined for database {qry.DbName}");
            return Fail();
        }

        // the entry of the data resource catalogue that a sequence comes from is fetched from its URL (ajHttpGet): this port has no network, the fetch fails and the library reports that it could not read the sequence
        if (qry.DataType == "sequence")
            return Fail();
        throw new NotSupportedException($"The database '{qry.DbName}' is read from a server (access method url): this port has no network.");
    }

    /// <summary>
    /// <c>dbfetch</c>, <c>wsdbfetch</c>, <c>ebeye</c>, <c>entrez</c>, <c>seqhound</c>, <c>mrs</c>, <c>mrs3</c>, <c>mrs4</c>, <c>srswww</c> and <c>obda</c> of a data input, as far as the result does not depend on what a server holds or on the
    /// entries of an OBDA index: SOAP (the installed library is built without it), a definition without an address or an index that is not there. Null for any other method.
    /// </summary>
    /// <exception cref="NotSupportedException">The result is what a server answers, or what an OBDA index leads to.</exception>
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
            case "dbfetch" or "srswww" or "seqhound" or "mrs" or "mrs3" or "mrs4" when qry.DbUrl.Length == 0:
                context.Error($"no URL defined for database {qry.DbName}");
                return Fail();
            case "dbfetch" or "entrez" or "srswww" or "seqhound" or "mrs" or "mrs3" or "mrs4":
                throw new NotSupportedException($"The database '{qry.DbName}' is read from a server (access method {qry.Method}): this port has no network.");
            case "obda" when qry.IndexDir.Length == 0:
                string quote = qry.QueryType == EmbossQueryType.All ? "" : "'";
                context.Error($"no indexdir defined for database {quote}{qry.DbName}{quote}");
                return Fail();
            case "obda":
                if (Config(qry.IndexDir) || Config($"{qry.Directory}/{qry.DbAlias}"))
                    throw new NotSupportedException($"The database '{qry.DbName}' is read through an OBDA index (access method obda), which this port does not read.");
                throw new EmbossFatalException($"\n   EMBOSS An error in ajtextdb.c at line 6288:\nFailed to open OBDA config file 'config.dat' in {qry.IndexDir} or {qry.Directory}/{qry.DbAlias}");
            default:
                return null;
        }

        bool Config(string directory) => env.Files(directory.EndsWith('/') ? directory + "config.dat" : directory + "/config.dat") is not null;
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
