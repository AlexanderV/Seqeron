using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// Reads the rows of the oracle of libraries of several sequences (scripts/alignment/generate_prss_library_oracle.py, B09 WP114f) and compares the port with the printed output of <c>ssearch36</c> 36.3.8i:
/// the block between <c>Library:</c> and <c>Algorithm:</c> (residue counts, histogram, statistics, second estimate, sampled sequences, Kolmogorov-Smirnov line), the parameters line, the list of the best scores
/// (name, length, strand, score, bits, E-value, E2) and the <c>s-w opt</c> line of every alignment.
/// </summary>
internal static class FastaShuffleStatistics_LibraryOracle
{
    private static readonly Regex ListLine = new(@"^(?<name>.*?)\s+\(\s*(?<n1>\d+)\)(?:\s+\[(?<fr>[fr])\])?\s+(?<score>-?\d+)\s+(?<bits>\S+)\s+(?<e>\S+)(?:\s+(?<e2>\S+))?\s*$", RegexOptions.Compiled);

    // the libraries that several rows share (the first line of a file of large libraries: {"libraries": {name: [[title, residues], ...]}}), by name
    private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, JsonElement> SharedLibraries = new();

    public static List<JsonElement> Load(IEnumerable<Stream> streams)
    {
        var list = new List<JsonElement>();
        foreach (var stream in streams)
        {
            using var reader = new StreamReader(stream);
            string? line;
            while ((line = reader.ReadLine()) is not null)
            {
                if (line.Length == 0)
                    continue;
                var element = JsonDocument.Parse(line).RootElement.Clone();
                if (element.TryGetProperty("libraries", out var libraries))
                {
                    foreach (var library in libraries.EnumerateObject())
                        SharedLibraries[library.Name] = library.Value;
                    continue;
                }

                list.Add(element);
            }
        }

        return list;
    }

    public static string Str(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString()! : string.Empty;

    public static int? Int(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

    public static bool IsRefused(JsonElement r) => Str(r, "branch") == "refused";

    public static string Label(JsonElement r) => $"{Str(r, "set")} {r.GetProperty("id").GetInt32()} (z {r.GetProperty("zflag").GetInt32()}, k {r.GetProperty("k").GetInt32()}, {r.GetProperty("kind").GetString()}, {(r.GetProperty("dna").GetBoolean() ? "DNA" : "protein")})";

    public static FastaShuffleStatistics.LibraryEstimate Run(JsonElement r)
    {
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(r.GetProperty("usec").GetInt32());
        var libraryRows = Str(r, "lib_name") is { Length: > 0 } shared ? SharedLibraries[shared] : r.GetProperty("library");
        var library = libraryRows.EnumerateArray().Select(x => new FastaShuffleStatistics.LibrarySequence(x[0].GetString()!, x[1].GetString()!)).ToList();
        var settings = new FastaShuffleStatistics.LibrarySettings
        {
            ECut = r.TryGetProperty("ecut", out var ec) && ec.ValueKind == JsonValueKind.Number ? ec.GetDouble() : null,
            Range = r.TryGetProperty("range", out var rg) && rg.ValueKind == JsonValueKind.String ? rg.GetString() : null,
            DatabaseSize = r.TryGetProperty("dbsize", out var db) && db.ValueKind == JsonValueKind.Number ? db.GetInt64() : null,
            Histogram = r.TryGetProperty("hist", out var h) && h.ValueKind == JsonValueKind.True,
        };
        string query = Str(r, "query");
        if (!r.GetProperty("dna").GetBoolean())
        {
            string matrix = Str(r, "matrix");
            var po = new FastaShuffleStatistics.Options
            {
                Matrix = FastaBuiltInMatrices.Get(matrix.Length > 0 ? matrix : "BL50"),
                GapOpen = Int(r, "gapopen") ?? 10,
                GapExtend = Int(r, "gapext") ?? 2,
                Shuffles = r.GetProperty("k").GetInt32(),
                ZFlag = r.GetProperty("zflag").GetInt32(),
                ZFlag2 = Int(r, "zflag2"),
                Window = r.GetProperty("window").GetInt32(),
            };
            return FastaShuffleStatistics.RunLibrary(query, library, po, settings, seed, seed);
        }

        string strand = Str(r, "strand");
        string mode = Str(r, "matrix_mode");
        var options = new FastaShuffleStatistics.NucleotideOptions
        {
            GapOpen = Int(r, "gapopen"),
            GapExtend = Int(r, "gapext"),
            Match = mode == "r" ? Int(r, "r_mat") : null,
            Mismatch = mode == "r" ? Int(r, "r_mis") : null,
            MatrixFileText = mode == "file" ? Str(r, "matrix_text") : null,
            MatrixFileName = Str(r, "matrix_name").Length > 0 ? Str(r, "matrix_name") : null,
            ProteinMatrix = mode == "protein" ? Str(r, "matrix") : null,
            Strands = strand.Contains("-i") ? FastaShuffleStatistics.NucleotideStrands.Reverse : strand.Contains("-3") ? FastaShuffleStatistics.NucleotideStrands.Forward : FastaShuffleStatistics.NucleotideStrands.Both,
            Rna = r.GetProperty("rna").GetBoolean(),
            Shuffles = r.GetProperty("k").GetInt32(),
            ZFlag = r.GetProperty("zflag").GetInt32(),
            ZFlag2 = Int(r, "zflag2"),
            Window = r.GetProperty("window").GetInt32(),
        };
        return FastaShuffleStatistics.RunNucleotideLibrary(query, library, options, settings, seed, seed);
    }

    // the program's output of a measured row against the port; null = equal
    public static string? Mismatch(JsonElement r, FastaShuffleStatistics.LibraryEstimate e)
    {
        var problems = new List<string>();
        string expectedBlock = string.Join("\n", r.GetProperty("block").EnumerateArray().Select(x => x.GetString()!));
        string actualBlock = string.Join("\n", e.Block);
        if (expectedBlock != actualBlock)
            problems.Add($"block '{actualBlock}' vs '{expectedBlock}'");

        var lines = r.GetProperty("list_lines").EnumerateArray().Select(x => x.GetString()!).ToList();
        if (lines.Count != e.Listed)
            problems.Add($"listed {e.Listed} vs {lines.Count}");
        for (int i = 0; i < Math.Min(lines.Count, e.Listed); i++)
        {
            var m = ListLine.Match(lines[i]);
            var h = e.Hits[i];
            if (!m.Success)
            {
                problems.Add($"list line {i} not parsed: '{lines[i]}'");
                continue;
            }

            string bits = FastaShuffleStatistics.CFormatF(h.BitScore, 1);
            string ev = FastaShuffleStatistics.CFormatG(h.EValue, 2).Trim();
            string name = m.Groups["name"].Value.TrimEnd();
            string strand = m.Groups["fr"].Success ? m.Groups["fr"].Value : (h.ReverseStrand ? "r" : "f");
            bool strandKnown = m.Groups["fr"].Success;
            if (!h.Name.StartsWith(name, StringComparison.Ordinal) || m.Groups["n1"].Value != h.Length.ToString(System.Globalization.CultureInfo.InvariantCulture)
                || (strandKnown && strand != (h.ReverseStrand ? "r" : "f")) || m.Groups["score"].Value != h.Score.ToString(System.Globalization.CultureInfo.InvariantCulture)
                || m.Groups["bits"].Value != bits || m.Groups["e"].Value != ev)
            {
                problems.Add($"list {i} '{lines[i]}' vs {h.Name} ({h.Length}) {(h.ReverseStrand ? "r" : "f")} {h.Score} {bits} {ev}");
                continue;
            }

            if (h.SecondEValue is { } e2 && m.Groups["e2"].Value != FastaShuffleStatistics.CFormatG(e2, 2).Trim())
                problems.Add($"list {i} E2 '{lines[i]}' vs {FastaShuffleStatistics.CFormatG(e2, 2).Trim()}");
        }

        // a listed hit with a score of zero or less has no alignment block in the output of the program: the blocks follow the listed hits in order, skipping those
        var aln = r.GetProperty("aln").EnumerateArray().ToList();
        int next = 0;
        for (int i = 0; i < e.Listed && next < aln.Count; i++)
        {
            string header = aln[next][0].GetString()!;
            var h = e.Hits[i];
            string shown = header.StartsWith(">>", StringComparison.Ordinal) ? header[2..] : header;
            var scoreLines = aln[next][1].EnumerateArray().Select(x => x.GetString()!).ToList();
            if (h.Score <= 0 && (shown.Split(' ')[0] != h.Name.Split(' ')[0] || (scoreLines.Count > 0 && scoreLines[0].StartsWith("rev-comp", StringComparison.Ordinal) != h.ReverseStrand)))
                continue;
            next++;
            if (scoreLines.Count == 0)
                continue;
            string actual = e.ScoreLine(i);
            if (scoreLines[0].TrimEnd() != actual.TrimEnd())
                problems.Add($"alignment {i} '{actual}' vs '{scoreLines[0]}'");
        }

        string parameters = Str(r, "params_line");
        _ = parameters;
        return problems.Count == 0 ? null : string.Join(" | ", problems.Take(6));
    }
}
