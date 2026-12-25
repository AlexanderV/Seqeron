// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.Motifs;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Mcp.EmbossMotifs.Tools;

// B09 WP112r2 (F468): the command line of the pattern programs, through the shared qualifier parser of the ACD library.
public partial class EmbossMotifsTools
{
    [McpServerTool(Name = "emboss_pattern_command", Title = "Motifs — EMBOSS fuzznuc / fuzzpro / fuzztran command line", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 command line of fuzznuc, fuzzpro or fuzztran through the ACD qualifier parser of the library (-pattern text or @file, -pmismatch, -pname, -pformat, -complement, -frame / -table of fuzztran, the report qualifiers -outfile -rformat ..., unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). The pattern is classified, typed and searched as embpat.c does (the notation accepted by the installed programs, warnings of refused patterns). Returns the standard output, the files written (the report) and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds is read from the replies given in serverReplies: the tool opens no connection.")]
    public static EmbossProgramToolResult EmbossPatternCommand(
        [Description("fuzznuc | fuzzpro | fuzztran.")] string program,
        [Description("The command line as the installed program takes it, one token per element (for example [\"-sequence\", \"a.fa\", \"-pattern\", \"GAATTC\", \"-rformat\", \"excel\", \"-outfile\", \"stdout\"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program.")] string[]? arguments = null,
        [Description("The files the program may read or write by name (file name -> text); the sequence files and the pattern files named on the command line are put here.")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The replies of servers by what the program asks for (the tool opens no connection). HTTP (database entries, DAS, BioMart, http:// inputs): http://host:port/path?query -> the whole reply with its status line and header lines, one character per byte, null = the connection is refused. FTP inputs: ftp://host:port/path -> the text of the file, null = no such file; ftp://host:port with null = the connection is refused. SQL databases (methods sql, chado, ensembl / ensemblgenomes): the database address as the definition writes it (ensembl: client://[user[:password]@]host[:port]/ followed by the database name for a statement of one database), a blank and the statement -> the rows one to a line with the columns between tabs (\\N for NULL; \\t, \\n, \\\\ for a tab, a line end, a backslash in a value), or \\E and the message of the client library; the address alone with null = no connection. A request without a reply fails with a message that names it.")] IReadOnlyDictionary<string, string?>? serverReplies = null,
        [Description("Hosts that the resolver does not find (host -> its message, e.g. \"Name or service not known\").")] IReadOnlyDictionary<string, string>? unknownHosts = null)
    {
        string[] programs = ["fuzznuc", "fuzzpro", "fuzztran"];          // the names are literals of the tool
        string name = (program ?? "").Trim().ToLowerInvariant();
        if (!programs.Contains(name))
            throw new ArgumentException("program must be one of " + string.Join(", ", programs), nameof(program));
        try
        {
            var r = EmbossMotifProgramRunner.Run(name, arguments ?? [], files ?? new Dictionary<string, string>(), new EmbossRunEnvironment { ServerReplies = serverReplies, UnknownHosts = unknownHosts });
            var messages = r.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            if (r.ExitCode != 0)
                throw new ArgumentException(string.Join("; ", messages), nameof(arguments));
            return new EmbossProgramToolResult(r.Stdout, new Dictionary<string, string>(r.Files), messages);
        }
        catch (Exception e) when (e is NotSupportedException or InvalidOperationException)
        {
            throw new ArgumentException(e.Message, nameof(arguments));
        }
    }
}
