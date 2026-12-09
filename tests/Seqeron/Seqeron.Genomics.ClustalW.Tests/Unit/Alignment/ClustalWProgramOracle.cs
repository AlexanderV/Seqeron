// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>One run of the installed <c>clustalw</c> 2.1: the command line, the files it was given, and what it printed, returned and wrote (B09 WP105; scripts/alignment/generate_clustalw_tree_oracle.py, generate_clustalw_input_formats_oracle.py).</summary>
/// <param name="Id">Row id (group-number).</param>
/// <param name="Group">The option group or input-format reader.</param>
/// <param name="Mode"><c>full</c>: stdout, stderr, exit status and files are compared (<see cref="ClustalWProgram.Execute"/>); <c>files</c>: the files only (<see cref="ClustalWProgram.Run"/>).</param>
/// <param name="Args">The arguments.</param>
/// <param name="Files">The input files.</param>
/// <param name="Stdout">What the program printed to the output stream.</param>
/// <param name="Stderr">What the program printed to the error stream.</param>
/// <param name="ExitCode">Exit status.</param>
/// <param name="Out">The files the program created or changed (the time of <c>-STATS</c> is masked as <c>&lt;TIME&gt;</c>).</param>
public sealed record ClustalWProgramOracleRow(string Id, string Group, string Mode, string[] Args, Dictionary<string, string> Files, string Stdout, string Stderr, int ExitCode, Dictionary<string, string> Out);

/// <summary>Loads the oracle rows and runs one row through the port.</summary>
public static class ClustalWProgramOracle
{
    private static readonly Regex Time = new(@"( on )\w{3} \w{3} [ \d]\d \d\d:\d\d:\d\d \d{4}", RegexOptions.Compiled);

    /// <summary>The rows of one embedded oracle (JSON lines, gzip).</summary>
    public static List<ClustalWProgramOracleRow> Load(string plainName)
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment." + plainName)
            ?? throw new InvalidOperationException($"Embedded oracle '{plainName}' not found.");
        using var reader = new StreamReader(stream);
        var rows = new List<ClustalWProgramOracleRow>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var e = doc.RootElement;
            rows.Add(new ClustalWProgramOracleRow(
                e.GetProperty("id").GetString()!, e.GetProperty("group").GetString()!, e.GetProperty("mode").GetString()!,
                [.. e.GetProperty("args").EnumerateArray().Select(a => a.GetString()!)],
                Map(e.GetProperty("files")), e.GetProperty("stdout").GetString()!, e.GetProperty("stderr").GetString()!, e.GetProperty("rc").GetInt32(), Map(e.GetProperty("out"))));
        }

        return rows;
    }

    private static Dictionary<string, string> Map(JsonElement e) => e.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!, StringComparer.Ordinal);

    /// <summary>Runs the row through the port; null = the port reproduces the program byte for byte, else what differs.</summary>
    public static string? Compare(ClustalWProgramOracleRow row)
    {
        Dictionary<string, string> written;
        if (row.Mode == "full")
        {
            var run = ClustalWProgram.Execute(row.Args, row.Files);
            if (run.Stdout != row.Stdout)
                return $"{row.Id} [{string.Join(' ', row.Args)}]: stdout\nwant: {Show(row.Stdout)}\ngot:  {Show(run.Stdout)}";
            if (run.Stderr != row.Stderr)
                return $"{row.Id} [{string.Join(' ', row.Args)}]: stderr\nwant: {Show(row.Stderr)}\ngot:  {Show(run.Stderr)}";
            if (run.ExitCode != row.ExitCode)
                return $"{row.Id} [{string.Join(' ', row.Args)}]: exit status want {row.ExitCode} got {run.ExitCode}";
            written = run.Files.ToDictionary(p => p.Key, p => p.Value, StringComparer.Ordinal);
        }
        else
        {
            // the alignment commands: their files only (the progress text of the alignment is not emulated); the statistics file carries the clock
            if (row.ExitCode != 0)
            {
                try
                {
                    ClustalWProgram.Run(row.Args, row.Files);
                }
                catch (ArgumentException)
                {
                    return null;
                }

                return $"{row.Id} [{string.Join(' ', row.Args)}]: the program fails (exit status {row.ExitCode}), the port does not";
            }

            try
            {
                written = ClustalWProgram.Run(row.Args, row.Files, new DateTime(2026, 12, 9, 15, 8, 28, DateTimeKind.Local)).Files.ToDictionary(p => p.Key, p => p.Value, StringComparer.Ordinal);
            }
            catch (Exception e) when (e is ArgumentException or NotSupportedException or InvalidOperationException)
            {
                return $"{row.Id} [{string.Join(' ', row.Args)}]: the program writes files, the port fails: {e.GetType().Name}: {e.Message}";
            }
        }

        var changed = written.Where(p => !row.Files.TryGetValue(p.Key, out var before) || before != p.Value)
            .ToDictionary(p => p.Key, p => Time.Replace(p.Value, "$1<TIME>"), StringComparer.Ordinal);
        foreach (var name in changed.Keys.Union(row.Out.Keys).OrderBy(n => n, StringComparer.Ordinal))
        {
            changed.TryGetValue(name, out var got);
            row.Out.TryGetValue(name, out var want);
            if (got != want)
                return $"{row.Id} [{string.Join(' ', row.Args)}]: file {name}\nwant: {Show(want)}\ngot:  {Show(got)}";
        }

        return null;
    }

    private static string Show(string? s) => s is null ? "(none)" : $"\"{s.Replace("\n", "\\n", StringComparison.Ordinal).Replace("\r", "\\r", StringComparison.Ordinal)}\"";
}
