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
    [Description("EMBOSS 6.6.0 command line of fuzznuc, fuzzpro or fuzztran through the ACD qualifier parser of the library (-pattern text or @file, -pmismatch, -pname, -pformat, -complement, -frame / -table of fuzztran, the report qualifiers -outfile -rformat ..., unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). The pattern is classified, typed and searched as embpat.c does (the notation accepted by the installed programs, warnings of refused patterns). Returns the standard output, the files written (the report) and the messages of the error stream; a failing command line raises the message of the installed program.")]
    public static EmbossProgramToolResult EmbossPatternCommand(
        [Description("fuzznuc | fuzzpro | fuzztran.")] string program,
        [Description("The command line as the installed program takes it, one token per element (for example [\"-sequence\", \"a.fa\", \"-pattern\", \"GAATTC\", \"-rformat\", \"excel\", \"-outfile\", \"stdout\"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program.")] string[]? arguments = null,
        [Description("The files the program may read or write by name (file name -> text); the sequence files and the pattern files named on the command line are put here.")] IReadOnlyDictionary<string, string>? files = null)
    {
        string[] programs = ["fuzznuc", "fuzzpro", "fuzztran"];          // the names are literals of the tool
        string name = (program ?? "").Trim().ToLowerInvariant();
        if (!programs.Contains(name))
            throw new ArgumentException("program must be one of " + string.Join(", ", programs), nameof(program));
        try
        {
            var r = EmbossMotifProgramRunner.Run(name, arguments ?? [], files ?? new Dictionary<string, string>(), new EmbossRunEnvironment());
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
