// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossFeatureTools, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.SequenceFormats;
using Seqeron.Genomics.Emboss.FeatureTools;
using Seqeron.Mcp.EmbossSequenceFormats.Tools;

namespace Seqeron.Mcp.EmbossFeatureTools.Tools;

// B09 WP112r (F462 - F464): the command line of the EMBOSS programs that had only a library API, through the shared qualifier parser of the ACD library.
public partial class EmbossFeatureToolsTools
{
    [McpServerTool(Name = "emboss_feature_command", Title = "Alignment — EMBOSS coderet / extractfeat / featreport / maskfeat / showfeat / twofeat command line", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 command line of coderet, extractfeat, featreport, maskfeat, showfeat or twofeat through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds is read from the replies given in serverReplies: the tool opens no connection.")]
    public static EmbossProgramToolResult EmbossFeatureCommand(
        [Description("coderet | extractfeat | featreport | maskfeat | showfeat | twofeat.")] string program,
        [Description("The command line as the installed program takes it, one token per element (for example [\"-sequence\", \"in.fa\", \"-outseq\", \"stdout\"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program.")] string[]? arguments = null,
        [Description("The files the program may read or write by name (file name -> text); the sequence files named on the command line are put here.")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The replies of database servers by the address the program requests (http://host:port/path?query -> the whole reply with its HTTP status line and header lines, one character per byte); null = the connection is refused. A request without a reply fails with a message that names the address.")] IReadOnlyDictionary<string, string?>? serverReplies = null,
        [Description("Hosts that the resolver does not find (host -> its message, e.g. \"Name or service not known\").")] IReadOnlyDictionary<string, string>? unknownHosts = null)
    {
        string[] programs = ["coderet", "extractfeat", "featreport", "maskfeat", "showfeat", "twofeat"];          // the names are literals of the tool
        string name = (program ?? "").Trim().ToLowerInvariant();
        if (!programs.Contains(name))
            throw new ArgumentException("program must be one of " + string.Join(", ", programs), nameof(program));
        try
        {
            var r = EmbossFeatureToolsProgramRunner.Run(name, arguments ?? [], files ?? new Dictionary<string, string>(), new EmbossRunEnvironment { ServerReplies = serverReplies, UnknownHosts = unknownHosts });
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
