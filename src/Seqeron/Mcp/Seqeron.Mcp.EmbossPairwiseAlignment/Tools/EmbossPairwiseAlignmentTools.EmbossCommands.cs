// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

// B09 WP112r2 (F466 - F467), WP112r4 (F471 - F475): the command line of the pairwise aligners and of diffseq, distmat, dotmatcher, est2genome and megamerger, through the shared qualifier parser of the ACD library.
public partial class EmbossPairwiseAlignmentTools
{
    [McpServerTool(Name = "emboss_pairwise_command", Title = "Pairwise — EMBOSS needle / needleall / water / stretcher / matcher / supermatcher / diffseq / distmat / dotmatcher / est2genome / megamerger command line", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 command line of needle, needleall, water, stretcher, matcher, supermatcher, diffseq, distmat, dotmatcher, est2genome or megamerger through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written (alignment, report, feature and sequence outputs, graph data files of -graph data / -xygraph data, -errfile) and the messages of the error stream; a failing command line raises the message of the installed program; a combination the installed program leaves undefined (it reads beyond a buffer or never ends) is refused, and the graph devices of dotmatcher are all ported (data, none, ps, cps, hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek, tekt, xterm and x11: the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library, third-party data (owner decision O-16), must be among files; binary files are returned as the text of their bytes; every page prompt of the terminal devices is answered with a line feed; x11 stops as the program does without a display). A database of .embossrc whose entries a server holds is read from the replies given in serverReplies: the tool opens no connection.")]
    public static EmbossProgramToolResult EmbossPairwiseCommand(
        [Description("needle | needleall | water | stretcher | matcher | supermatcher | diffseq | distmat | dotmatcher | est2genome | megamerger.")] string program,
        [Description("The command line as the installed program takes it, one token per element (for example [\"-asequence\", \"a.fa\", \"-bsequence\", \"b.fa\", \"-outfile\", \"stdout\"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program.")] string[]? arguments = null,
        [Description("The files the program may read or write by name (file name -> text); the sequence files and the matrix files named on the command line are put here.")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The replies of servers by what the program asks for (the tool opens no connection). HTTP (database entries, DAS, BioMart, http:// inputs): http://host:port/path?query -> the whole reply with its status line and header lines, one character per byte, null = the connection is refused. FTP inputs: ftp://host:port/path -> the text of the file, null = no such file; ftp://host:port with null = the connection is refused. SQL databases (methods sql, chado, ensembl / ensemblgenomes): the database address as the definition writes it (ensembl: client://[user[:password]@]host[:port]/ followed by the database name for a statement of one database), a blank and the statement -> the rows one to a line with the columns between tabs (\\N for NULL; \\t, \\n, \\\\ for a tab, a line end, a backslash in a value), or \\E and the message of the client library; the address alone with null = no connection. A request without a reply fails with a message that names it.")] IReadOnlyDictionary<string, string?>? serverReplies = null,
        [Description("Hosts that the resolver does not find (host -> its message, e.g. \"Name or service not known\").")] IReadOnlyDictionary<string, string>? unknownHosts = null)
    {
        string[] programs = ["needle", "needleall", "water", "stretcher", "matcher", "supermatcher", "diffseq", "distmat", "dotmatcher", "est2genome", "megamerger"];          // the names are literals of the tool
        string name = (program ?? "").Trim().ToLowerInvariant();
        if (!programs.Contains(name))
            throw new ArgumentException("program must be one of " + string.Join(", ", programs), nameof(program));
        try
        {
            var r = EmbossPairwiseProgramRunner.Run(name, arguments ?? [], files ?? new Dictionary<string, string>(), EmbossRunEnvironment.Unattended(name) with { ServerReplies = serverReplies, UnknownHosts = unknownHosts });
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
