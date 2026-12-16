// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossRepeats, licensed under the terms stated in LICENSE (this directory).
using System.Globalization;

namespace Seqeron.Mcp.EmbossRepeats.Tools;

// B09 WP110c (F425 - F429): the common part of the MCP tools of the EMBOSS repeat and dot-plot programs palindrome, einverted, dottup, dotpath, polydot.
public partial class EmbossRepeatsTools
{
    private static void AddQualifierTokens(List<string> args, string? qualifiers)
    {
        if (!string.IsNullOrWhiteSpace(qualifiers))
            args.AddRange(qualifiers.Split([' ', '\t', '\r', '\n'], StringSplitOptions.RemoveEmptyEntries));
    }

    private static void AddInt(List<string> args, string option, int? value)
    {
        if (value.HasValue)
            args.AddRange([option, value.Value.ToString(CultureInfo.InvariantCulture)]);
    }

    private static void SetInput(List<string> args, Dictionary<string, string> all, string parameter, string text, string file, string? format)
    {
        if (string.IsNullOrWhiteSpace(text))
            throw new ArgumentException("The sequences cannot be empty", parameter);
        all[file] = text;
        args.AddRange(["-" + Path.GetFileNameWithoutExtension(file), SequenceSpec(null, text, file)]);
        if (!string.IsNullOrWhiteSpace(format))
            args.AddRange(["-sformat", format]);
    }

    // the main output of a graph program: its data file
    private const string GraphDataFile = "*.dat";

    // a program with several outputs: the text of the main output (a file, or the standard output when it is "stdout") and the other files the program wrote
    private static EmbossProgramToolResult RunEmbossRepeatProgram(string program, List<string> args, IReadOnlyDictionary<string, string> files, string parameter, string main)
    {
        try
        {
            var r = EmbossRepeatProgramRunner.Run(program, args, files, EmbossRunEnvironment.Unattended(program));
            var messages = r.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            if (r.ExitCode != 0)
                throw new ArgumentException(string.Join("; ", messages), parameter);
            // the data file of a graph program (dottup1.dat, or the name -goutfile / -gdirectory give it)
            if (main == GraphDataFile)
                main = r.Files.Keys.FirstOrDefault(k => k.EndsWith(".dat", StringComparison.Ordinal)) ?? main;
            var others = r.Files.Where(f => f.Key != main).ToDictionary(f => f.Key, f => f.Value);
            string text = r.Stdout;
            if (main != "stdout")
                text = r.Files.TryGetValue(main, out string? t) ? t : "";
            return new EmbossProgramToolResult(text, others, messages);
        }
        catch (Exception e) when (e is NotSupportedException or InvalidOperationException)
        {
            throw new ArgumentException(e.Message, parameter);
        }
    }
}
