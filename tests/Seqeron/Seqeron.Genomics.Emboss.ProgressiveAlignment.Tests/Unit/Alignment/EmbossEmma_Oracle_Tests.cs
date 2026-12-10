// SPDX-License-Identifier: GPL-3.0-or-later
// Tests of the port of EMBOSS 6.6.0 (emma; the GNU General Public License, version 2 or later) on the port of ClustalW 2.1 (LGPL-3.0-or-later).
// Part of Seqeron.Genomics.Emboss.ProgressiveAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.IO.Compression;
using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP110 (F417, R15-9b): the EMBOSS 6.6.0 program <c>emma</c> (the wrapper that writes the sequences to a temporary file named by the process id, runs <c>clustalw</c>, reads its MSF file back and copies its dendrogram) run from its command line
/// (<see cref="EmbossProgressiveAlignmentProgramRunner"/>) equals the installed program byte for byte: the standard output (which holds the whole transcript of clustalw), the error stream, the exit status and every file left in the work directory, with the clock
/// and the process id of the recorded run (<see cref="EmbossRunEnvironment"/>: FAKE_EPOCH / FAKE_PID of scripts/alignment/faketime.c), on the rows of TestData/Alignment/emboss_prog_emma_oracle.jsonl.gz
/// (scripts/alignment/generate_emboss_prog_wp110_oracle.py: every row is one run of <c>emma -auto ARGS</c>, done twice and byte-compared; <c>without</c> = clustalw: the run had a PATH without clustalw). A row on which the reference program dies by a signal or
/// never ends must be refused by the port (<see cref="InvalidOperationException"/>: the result is not defined).
/// </summary>
[TestFixture]
public class EmbossEmma_Oracle_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_emma_oracle.jsonl.gz";

    private sealed record Row(JsonElement Json, int Id, List<string> Args, Dictionary<string, string> Files, int Rc, bool Refusal, EmbossRunEnvironment Environment);

    private static IEnumerable<Row> Rows()
    {
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(Resource) ?? throw new InvalidOperationException($"Embedded oracle '{Resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var j = JsonDocument.Parse(line).RootElement;
            var files = new Dictionary<string, string>();
            foreach (var p in j.GetProperty("files").EnumerateObject())
                files[p.Name] = p.Value.GetString()!;
            int rc = j.GetProperty("rc").GetInt32();
            var env = new EmbossRunEnvironment(DateTimeOffset.FromUnixTimeSeconds(j.GetProperty("epoch").GetInt64()).UtcDateTime)
            {
                ProcessId = j.TryGetProperty("pid", out var pid) ? pid.GetInt32() : null,
                MissingPrograms = j.TryGetProperty("without", out var without) && without.ValueKind == JsonValueKind.String ? [without.GetString()!] : null,
            };
            yield return new Row(j, j.GetProperty("id").GetInt32(), j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList(), files, rc, j.GetProperty("hang").GetBoolean() || rc < 0, env);
        }
    }

    private static string FirstDifference(IReadOnlyDictionary<string, string> actual, IReadOnlyDictionary<string, string> expected)
    {
        foreach (var (name, text) in expected)
        {
            if (!actual.TryGetValue(name, out string? got))
                return $"'{name}' is missing";
            if (got == text)
                continue;
            int i = 0;
            while (i < got.Length && i < text.Length && got[i] == text[i])
                i++;
            return $"'{name}' differs at {i}: got '{got[Math.Max(0, i - 20)..Math.Min(got.Length, i + 40)].Replace("\n", "|")}' expected '{text[Math.Max(0, i - 20)..Math.Min(text.Length, i + 40)].Replace("\n", "|")}'";
        }

        return "an extra file";
    }

    [Test]
    public void Emma_EqualsTheInstalledProgram_AllRows()
    {
        var failures = new List<string>();
        int rows = 0, aligned = 0, died = 0, refused = 0, withoutClustalw = 0;
        foreach (var row in Rows())
        {
            rows++;
            string id = $"row {row.Id} [{string.Join(' ', row.Args)}]";
            try
            {
                var r = EmbossProgressiveAlignmentProgramRunner.Run("emma", row.Args, row.Files, row.Environment);
                if (row.Refusal)
                {
                    failures.Add($"{id}: the reference dies by a signal or never ends (status {row.Rc}), the port returned");
                    continue;
                }

                var expectedFiles = new SortedDictionary<string, string>(StringComparer.Ordinal);
                foreach (var p in row.Json.GetProperty("outfiles").EnumerateObject())
                    expectedFiles[p.Name] = p.Value.GetString()!;
                string why = "";
                if (r.ExitCode != row.Rc)
                    why = $"exit status {r.ExitCode} expected {row.Rc} (error stream '{r.Stderr.Replace("\n", "|")}')";
                else if (r.Stdout != row.Json.GetProperty("out").GetString())
                    why = "standard output differs";
                else if (r.Stderr != row.Json.GetProperty("err").GetString())
                    why = $"error stream '{r.Stderr.Replace("\n", "|")}' expected '{row.Json.GetProperty("err").GetString()!.Replace("\n", "|")}'";
                else if (!expectedFiles.SequenceEqual(new SortedDictionary<string, string>(r.Files.ToDictionary(k => k.Key, k => k.Value), StringComparer.Ordinal)))
                    why = $"files {string.Join(",", r.Files.Keys)} expected {string.Join(",", expectedFiles.Keys)} (or their text differs: {FirstDifference(r.Files, expectedFiles)})";
                if (why.Length > 0)
                {
                    failures.Add($"{id}: {why}");
                    continue;
                }

                if (row.Rc != 0)
                    died++;
                else
                    aligned++;
                if (row.Environment.MissingPrograms is not null)
                    withoutClustalw++;
            }
            catch (InvalidOperationException) when (row.Refusal)
            {
                refused++;
            }
            catch (Exception e)
            {
                failures.Add($"{id}: {e.GetType().Name}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows}:\n" + string.Join("\n", failures.Take(12)));
        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "at least 200 real runs");
        Assert.That(aligned, Is.GreaterThan(rows / 2), "runs that aligned");
        Assert.That(died, Is.GreaterThan(5), "runs the program refuses (bad values, one sequence, no clustalw)");
        Assert.That(withoutClustalw, Is.GreaterThan(0), "runs without clustalw in the PATH");
        _ = refused;
    }
}
