using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>The four recorded corpora of the real MUMmer 3.23.</summary>
public enum CorpusKind
{
    /// <summary><c>mummer -mum | -mumreference | -maxmatch -b -l ..</c> and <c>mgaps</c>: 200 rows.</summary>
    Mgaps,

    /// <summary>The nucmer option matrix (the final delta): 60 rows.</summary>
    Nucopts,

    /// <summary>The tool matrices (show-coords, show-snps, show-aligns, delta-filter): 40 rows.</summary>
    Tools,

    /// <summary>The dnadiff file sets: 50 rows.</summary>
    Dnadiff,
}

/// <summary>A named sequence of a row.</summary>
public sealed record MummerRecord(string Name, string Sequence);

/// <summary>A recorded match as <c>mummer</c> prints it: 1-based reference and query start, the length; for a reverse-strand match the query start is on the reverse complement of the query.</summary>
public readonly record struct RecordedMatch(bool Reverse, int Reference, int Query, int Length);

/// <summary>The arguments of the <c>mummer</c> and <c>mgaps</c> run of a row.</summary>
public readonly record struct MgapsArgs(int MinMatch, int MinCluster, int MaxGap, int DiagonalDifference, double DiagonalFactor);

/// <summary>A line of the recorded <c>mgaps</c> output: the (trimmed) match, the overlap with the previous match that mgaps cut off (null for <c>none</c>) and the gaps to the previous match (null for <c>-</c>).</summary>
public sealed record ClusterLine(RecordedMatch Match, int? Overlap, int? ReferenceGap, int? QueryGap);

/// <summary>A recorded cluster: its lines and its extent (0-based, ends inclusive, the query extent on the forward strand of the query).</summary>
public sealed class RecordedCluster
{
    private RecordedCluster(bool reverse, IReadOnlyList<ClusterLine> lines, int referenceStart, int referenceEnd, int queryStart, int queryEnd)
    {
        Reverse = reverse;
        Lines = lines;
        ReferenceStart = referenceStart;
        ReferenceEnd = referenceEnd;
        QueryStart = queryStart;
        QueryEnd = queryEnd;
    }

    /// <summary>Whether the cluster is on the reverse strand.</summary>
    public bool Reverse { get; }

    /// <summary>The recorded lines.</summary>
    public IReadOnlyList<ClusterLine> Lines { get; }

    /// <summary>The first reference position (0-based).</summary>
    public int ReferenceStart { get; }

    /// <summary>The last reference position (0-based, inclusive).</summary>
    public int ReferenceEnd { get; }

    /// <summary>The first query position on the forward strand (0-based).</summary>
    public int QueryStart { get; }

    /// <summary>The last query position on the forward strand (0-based, inclusive).</summary>
    public int QueryEnd { get; }

    /// <summary>Builds a cluster from its lines; the extent is computed as the repository's replay test does.</summary>
    public static RecordedCluster Create(bool reverse, IReadOnlyList<ClusterLine> lines, int queryLength)
    {
        int s1 = lines.Min(l => l.Match.Reference) - 1, e1 = lines.Max(l => l.Match.Reference + l.Match.Length - 1) - 1;
        int s2 = lines.Min(l => l.Match.Query) - 1, e2 = lines.Max(l => l.Match.Query + l.Match.Length - 1) - 1;
        if (reverse) (s2, e2) = (queryLength - 1 - e2, queryLength - 1 - s2);
        return new RecordedCluster(reverse, lines, s1, e1, s2, e2);
    }

    /// <inheritdoc />
    public override string ToString()
        => $"{(Reverse ? 'R' : 'F')} ref[{ReferenceStart},{ReferenceEnd}] query[{QueryStart},{QueryEnd}] " +
           string.Join(' ', Lines.Select(l => $"({l.Match.Reference},{l.Match.Query},{l.Match.Length}|{l.Overlap?.ToString(CultureInfo.InvariantCulture) ?? "none"}|{l.ReferenceGap?.ToString(CultureInfo.InvariantCulture) ?? "-"}|{l.QueryGap?.ToString(CultureInfo.InvariantCulture) ?? "-"})"));
}

/// <summary>A row of the mgaps corpus.</summary>
public sealed class MgapsRow
{
    /// <summary>Creates a row (see <see cref="MummerCorpus.ReadMgaps"/>).</summary>
    public MgapsRow(int index, IReadOnlyList<MummerRecord> references, IReadOnlyList<MummerRecord> queries, string mode, MgapsArgs args, string mummerText, string mgapsText,
        IReadOnlyList<RecordedMatch> matches, IReadOnlyList<RecordedCluster> clusters)
    {
        Index = index;
        References = references;
        Queries = queries;
        Mode = mode;
        Args = args;
        MummerText = mummerText;
        MgapsText = mgapsText;
        Matches = matches;
        Clusters = clusters;
        ForwardSet = [.. matches.Where(m => !m.Reverse)];
        ReverseSet = [.. matches.Where(m => m.Reverse)];
    }

    /// <summary>The 0-based row number.</summary>
    public int Index { get; }

    /// <summary>The reference record(s).</summary>
    public IReadOnlyList<MummerRecord> References { get; }

    /// <summary>The query record(s).</summary>
    public IReadOnlyList<MummerRecord> Queries { get; }

    /// <summary><c>-mum</c>, <c>-mumreference</c> or <c>-maxmatch</c>.</summary>
    public string Mode { get; }

    /// <summary>The arguments (<c>l</c>, <c>c</c>, <c>s</c>, <c>d</c>, <c>f</c>).</summary>
    public MgapsArgs Args { get; }

    /// <summary>The recorded <c>mummer</c> output.</summary>
    public string MummerText { get; }

    /// <summary>The recorded <c>mgaps</c> output.</summary>
    public string MgapsText { get; }

    /// <summary>The recorded matches, forward section first.</summary>
    public IReadOnlyList<RecordedMatch> Matches { get; }

    /// <summary>The recorded clusters.</summary>
    public IReadOnlyList<RecordedCluster> Clusters { get; }

    /// <summary>The forward-strand matches as a set.</summary>
    public HashSet<RecordedMatch> ForwardSet { get; }

    /// <summary>The reverse-strand matches as a set.</summary>
    public HashSet<RecordedMatch> ReverseSet { get; }
}

/// <summary>An alignment of a recorded delta: 1-based inclusive coordinates, <c>Reverse</c> when the query start is above the query end.</summary>
public sealed record DeltaAlignment(string Reference, string Query, int ReferenceStart, int ReferenceEnd, int QueryStart, int QueryEnd, bool Reverse);

/// <summary>A row of the nucmer option matrix.</summary>
public sealed class NucoptsRow
{
    /// <summary>Creates a row.</summary>
    public NucoptsRow(int index, IReadOnlyList<MummerRecord> references, IReadOnlyList<MummerRecord> queries, IReadOnlyDictionary<string, string> options, string deltaText, IReadOnlyList<DeltaAlignment> alignments)
    {
        Index = index;
        References = references;
        Queries = queries;
        Options = options;
        DeltaText = deltaText;
        Alignments = alignments;
    }

    /// <summary>The 0-based row number.</summary>
    public int Index { get; }

    /// <summary>The references (1 - 3).</summary>
    public IReadOnlyList<MummerRecord> References { get; }

    /// <summary>The queries (1 - 4).</summary>
    public IReadOnlyList<MummerRecord> Queries { get; }

    /// <summary>The options as recorded (raw JSON values by name).</summary>
    public IReadOnlyDictionary<string, string> Options { get; }

    /// <summary>The recorded delta text.</summary>
    public string DeltaText { get; }

    /// <summary>The alignments of the delta.</summary>
    public IReadOnlyList<DeltaAlignment> Alignments { get; }

    /// <summary>The anchor mode: <c>mum</c>, <c>mumreference</c> (the default) or <c>maxmatch</c>.</summary>
    public string Mode => Options.GetValueOrDefault("mode", "mumreference");

    /// <summary>The minimum match length (nucmer's default 20).</summary>
    public int MinMatch => Options.TryGetValue("minMatch", out string? v) ? int.Parse(v, CultureInfo.InvariantCulture) : 20;

    /// <summary>The strand option: <c>f</c>, <c>r</c> or empty.</summary>
    public string Strand => Options.GetValueOrDefault("strand", string.Empty);
}

/// <summary>A row of the tool matrices.</summary>
public sealed class ToolsRow
{
    /// <summary>Creates a row.</summary>
    public ToolsRow(int index, IReadOnlyList<MummerRecord> references, IReadOnlyList<MummerRecord> queries, IReadOnlyDictionary<string, string> options, string deltaText, int coordsRuns, int snpsRuns, int alignsRuns, int filterRuns)
    {
        Index = index;
        References = references;
        Queries = queries;
        Options = options;
        DeltaText = deltaText;
        CoordsRuns = coordsRuns;
        SnpsRuns = snpsRuns;
        AlignsRuns = alignsRuns;
        FilterRuns = filterRuns;
    }

    /// <summary>The 0-based row number.</summary>
    public int Index { get; }

    /// <summary>The references.</summary>
    public IReadOnlyList<MummerRecord> References { get; }

    /// <summary>The queries.</summary>
    public IReadOnlyList<MummerRecord> Queries { get; }

    /// <summary>The nucmer options as recorded.</summary>
    public IReadOnlyDictionary<string, string> Options { get; }

    /// <summary>The recorded delta text.</summary>
    public string DeltaText { get; }

    /// <summary>The number of recorded <c>show-coords</c> runs.</summary>
    public int CoordsRuns { get; }

    /// <summary>The number of recorded <c>show-snps</c> runs.</summary>
    public int SnpsRuns { get; }

    /// <summary>The number of recorded <c>show-aligns</c> runs.</summary>
    public int AlignsRuns { get; }

    /// <summary>The number of recorded <c>delta-filter</c> runs.</summary>
    public int FilterRuns { get; }
}

/// <summary>A row of the dnadiff file sets.</summary>
public sealed class DnadiffRow
{
    /// <summary>Creates a row.</summary>
    public DnadiffRow(int index, IReadOnlyList<MummerRecord> references, IReadOnlyList<MummerRecord> queries, IReadOnlyDictionary<string, string> options, string deltaText, IReadOnlyDictionary<string, string?> files, int returnCode, string error)
    {
        Index = index;
        References = references;
        Queries = queries;
        Options = options;
        DeltaText = deltaText;
        Files = files;
        ReturnCode = returnCode;
        Error = error;
    }

    /// <summary>The 0-based row number.</summary>
    public int Index { get; }

    /// <summary>The references.</summary>
    public IReadOnlyList<MummerRecord> References { get; }

    /// <summary>The queries.</summary>
    public IReadOnlyList<MummerRecord> Queries { get; }

    /// <summary>The options as recorded.</summary>
    public IReadOnlyDictionary<string, string> Options { get; }

    /// <summary>The recorded delta text.</summary>
    public string DeltaText { get; }

    /// <summary>The recorded files (report, 1delta, mdelta, 1coords, mcoords, snps, qdiff, rdiff, unref, unqry); null when the file was not produced.</summary>
    public IReadOnlyDictionary<string, string?> Files { get; }

    /// <summary>The return code of <c>dnadiff</c>.</summary>
    public int ReturnCode { get; }

    /// <summary>The standard error text.</summary>
    public string Error { get; }
}

/// <summary>
/// The loaders of the four recorded corpora of the real MUMmer 3.23 (D5 of DEFINITIONS.md). The files are read IN PLACE, from the Genomics tests' data directory found from the repository root
/// (the directory of <c>Seqeron.sln</c>); nothing is copied. There is no clustering oracle: the recorded outputs are the oracle.
/// </summary>
public static class MummerCorpus
{
    private static readonly string[] Relative = ["tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Assembly"];

    /// <summary>The repository root: the nearest ancestor of the test binaries that holds <c>Seqeron.sln</c>.</summary>
    public static string RepositoryRoot
    {
        get
        {
            for (DirectoryInfo? dir = new(AppContext.BaseDirectory); dir is not null; dir = dir.Parent)
            {
                if (File.Exists(Path.Combine(dir.FullName, "Seqeron.sln"))) return dir.FullName;
            }

            throw new DirectoryNotFoundException("Seqeron.sln was not found above " + AppContext.BaseDirectory);
        }
    }

    /// <summary>The path of the corpus file.</summary>
    public static string PathOf(CorpusKind kind)
        => Path.Combine([RepositoryRoot, .. Relative, $"mummer_suite_{kind.ToString().ToLowerInvariant()}_real_oracle.jsonl.gz"]);

    private static IEnumerable<JsonDocument> Lines(CorpusKind kind)
    {
        using var gz = new GZipStream(File.OpenRead(PathOf(kind)), CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0) yield return JsonDocument.Parse(line);
        }
    }

    private static List<MummerRecord> Records(JsonElement e) => [.. e.EnumerateArray().Select(r => new MummerRecord(r[0].GetString()!, r[1].GetString()!))];

    private static Dictionary<string, string> OptionsOf(JsonElement e)
        => e.ValueKind == JsonValueKind.Object ? e.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.ToString(), StringComparer.Ordinal) : [];

    /// <summary>Reads the 200 rows of the mgaps corpus.</summary>
    public static IReadOnlyList<MgapsRow> ReadMgaps()
    {
        var rows = new List<MgapsRow>();
        foreach (JsonDocument doc in Lines(CorpusKind.Mgaps))
        {
            using (doc)
            {
                JsonElement e = doc.RootElement;
                JsonElement a = e.GetProperty("args");
                var args = new MgapsArgs(a.GetProperty("l").GetInt32(), a.GetProperty("c").GetInt32(), a.GetProperty("s").GetInt32(), a.GetProperty("d").GetInt32(), a.GetProperty("f").GetDouble());
                List<MummerRecord> refs = Records(e.GetProperty("refs")), qrys = Records(e.GetProperty("qrys"));
                string mummer = e.GetProperty("mummer").GetString()!, mgaps = e.GetProperty("mgaps").GetString()!;
                rows.Add(new MgapsRow(rows.Count, refs, qrys, e.GetProperty("mode").GetString()!, args, mummer, mgaps,
                    ParseMatches(mummer), ParseClusters(mgaps, qrys[0].Sequence.Length)));
            }
        }

        return rows;
    }

    /// <summary>Parses the text of <c>mummer</c>: <c>&gt; name</c> or <c>&gt; name Reverse</c>, then <c>ref query length</c> lines.</summary>
    public static IReadOnlyList<RecordedMatch> ParseMatches(string text)
    {
        var matches = new List<RecordedMatch>();
        bool reverse = false;
        foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            if (line.StartsWith('>'))
            {
                reverse = line.Contains("Reverse", StringComparison.Ordinal);
                continue;
            }

            string[] p = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            matches.Add(new RecordedMatch(reverse, int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture), int.Parse(p[2], CultureInfo.InvariantCulture)));
        }

        return matches;
    }

    /// <summary>Parses the text of <c>mgaps</c> into clusters (a <c>#</c> line or a header ends one); the query length maps the extent of a reverse cluster to the forward strand.</summary>
    public static IReadOnlyList<RecordedCluster> ParseClusters(string text, int queryLength)
    {
        var clusters = new List<RecordedCluster>();
        var current = new List<ClusterLine>();
        bool reverse = false;
        void Flush()
        {
            if (current.Count > 0) clusters.Add(RecordedCluster.Create(reverse, [.. current], queryLength));
            current.Clear();
        }

        foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            if (line.StartsWith('>'))
            {
                Flush();
                reverse = line.Contains("Reverse", StringComparison.Ordinal);
                continue;
            }

            if (line.StartsWith('#'))
            {
                Flush();
                continue;
            }

            string[] p = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            var match = new RecordedMatch(reverse, int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture), int.Parse(p[2], CultureInfo.InvariantCulture));
            current.Add(new ClusterLine(match, p[3] == "none" ? null : int.Parse(p[3], CultureInfo.InvariantCulture),
                p[4] == "-" ? null : int.Parse(p[4], CultureInfo.InvariantCulture), p[5] == "-" ? null : int.Parse(p[5], CultureInfo.InvariantCulture)));
        }

        Flush();
        return clusters;
    }

    /// <summary>Parses the alignments of a nucmer delta text: after the two header lines, <c>&gt;ref query reflen qrylen</c> opens a pair and a line of seven integers an alignment (the single-integer lines are the indels).</summary>
    public static IReadOnlyList<DeltaAlignment> ParseDelta(string text)
    {
        var result = new List<DeltaAlignment>();
        string reference = string.Empty, query = string.Empty;
        foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(2))
        {
            if (line.StartsWith('>'))
            {
                string[] h = line[1..].Split(' ', StringSplitOptions.RemoveEmptyEntries);
                reference = h[0];
                query = h[1];
                continue;
            }

            string[] p = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (p.Length != 7) continue;
            int rs = int.Parse(p[0], CultureInfo.InvariantCulture), re = int.Parse(p[1], CultureInfo.InvariantCulture), qs = int.Parse(p[2], CultureInfo.InvariantCulture), qe = int.Parse(p[3], CultureInfo.InvariantCulture);
            result.Add(new DeltaAlignment(reference, query, rs, re, qs, qe, qs > qe));
        }

        return result;
    }

    /// <summary>Reads the 60 rows of the nucmer option matrix.</summary>
    public static IReadOnlyList<NucoptsRow> ReadNucopts()
    {
        var rows = new List<NucoptsRow>();
        foreach (JsonDocument doc in Lines(CorpusKind.Nucopts))
        {
            using (doc)
            {
                JsonElement e = doc.RootElement;
                string delta = e.GetProperty("delta").GetString()!;
                rows.Add(new NucoptsRow(rows.Count, Records(e.GetProperty("refs")), Records(e.GetProperty("qrys")), OptionsOf(e.GetProperty("options")), delta, ParseDelta(delta)));
            }
        }

        return rows;
    }

    /// <summary>Reads the 40 rows of the tool matrices.</summary>
    public static IReadOnlyList<ToolsRow> ReadTools()
    {
        var rows = new List<ToolsRow>();
        foreach (JsonDocument doc in Lines(CorpusKind.Tools))
        {
            using (doc)
            {
                JsonElement e = doc.RootElement;
                rows.Add(new ToolsRow(rows.Count, Records(e.GetProperty("refs")), Records(e.GetProperty("qrys")), OptionsOf(e.GetProperty("options")), e.GetProperty("delta").GetString()!,
                    e.GetProperty("coords").GetArrayLength(), e.GetProperty("snps").GetArrayLength(), e.GetProperty("aligns").GetArrayLength(), e.GetProperty("filters").GetArrayLength()));
            }
        }

        return rows;
    }

    /// <summary>Reads the 50 rows of the dnadiff file sets.</summary>
    public static IReadOnlyList<DnadiffRow> ReadDnadiff()
    {
        var rows = new List<DnadiffRow>();
        foreach (JsonDocument doc in Lines(CorpusKind.Dnadiff))
        {
            using (doc)
            {
                JsonElement e = doc.RootElement;
                var files = e.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.ValueKind == JsonValueKind.Null ? null : p.Value.GetString(), StringComparer.Ordinal);
                rows.Add(new DnadiffRow(rows.Count, Records(e.GetProperty("refs")), Records(e.GetProperty("qrys")), OptionsOf(e.GetProperty("options")), e.GetProperty("delta").GetString()!,
                    files, e.GetProperty("rc").GetInt32(), e.GetProperty("err").GetString()!));
            }
        }

        return rows;
    }
}
