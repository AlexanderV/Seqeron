using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R31a (F2741): the statistics `abyss-pe db=FILE` writes to SQLite (DataBase/DB.cc and the addToDb calls of the tools, ABySS 2.3.7,
// read as text), without the columns that hold the run id, the time, the path, the command line and the species/strain/library names.
// Verified against the SQLite file of the real run by tools/review/oracles/B10/abyss_bowtie_db_real_oracle.py.

/// <summary>One row that <c>abyss-pe db=FILE</c> inserts: one run of one tool.</summary>
/// <param name="Table">The table: <c>ABYSS_assembly</c>, <c>AdjList</c>, <c>MergeContigs</c>, <c>abyss_map</c>, <c>abyss_fixmate</c>, <c>DistanceEst</c>,
/// <c>SimpleGraph</c>, <c>MergePaths</c>, <c>PathOverlap</c>, <c>PathConsensus</c> or <c>abyss_scaffold</c>.</param>
/// <param name="Counters">The counter columns of the row that are not NULL, in the order the tool adds them.</param>
public sealed record AbyssDbRow(string Table, IReadOnlyList<KeyValuePair<string, int>> Counters)
{
    /// <summary>The value of a column, or null when the row has none.</summary>
    public int? this[string column] => Counters.Where(c => c.Key == column).Select(c => (int?)c.Value).FirstOrDefault();
}

public static partial class SequenceAssembler
{
    /// <summary>The counters of one tool run (<c>statMap</c>): the first value added under a name is kept.</summary>
    internal sealed class AbyssDbCounters
    {
        private readonly List<KeyValuePair<string, int>> _items = [];
        private readonly HashSet<string> _keys = new(StringComparer.OrdinalIgnoreCase);

        public IReadOnlyList<KeyValuePair<string, int>> Items => _items;

        public void Add(string key, long value)
        {
            if (_keys.Add(key)) _items.Add(new(key, unchecked((int)value)));
        }
    }

    /// <summary>The database: the first row of a table creates its columns. Any SQL error makes the tool exit with a failure (<c>DB::query</c>): a tool that adds no
    /// counter (<c>DistanceEst</c> with a single contig) or a column the table lacks therefore stops the pipeline.</summary>
    private sealed class AbyssDatabase
    {
        private readonly Dictionary<string, HashSet<string>> _columns = new(StringComparer.Ordinal);

        public List<AbyssDbRow> Rows { get; } = [];

        public void Insert(string table, AbyssDbCounters counters)
        {
            if (counters.Items.Count == 0) throw new InvalidOperationException($"[{table}] SQL error: incomplete input (the tool added no counter).");
            var keys = counters.Items.Select(c => c.Key);
            if (!_columns.TryGetValue(table, out var columns)) _columns[table] = keys.ToHashSet(StringComparer.OrdinalIgnoreCase);
            else if (!keys.All(columns.Contains)) throw new InvalidOperationException($"[{table}] SQL error: the table has no such column.");
            Rows.Add(new AbyssDbRow(table, counters.Items));
        }

        public void Insert(string table, params (string Key, long Value)[] counters)
        {
            var row = new AbyssDbCounters();
            foreach (var (key, value) in counters) row.Add(key, value);
            Insert(table, row);
        }
    }

    /// <summary><c>round</c> of C and the conversion to <c>int</c>; NaN becomes <see cref="int.MinValue"/> as on x86.</summary>
    private static int AbyssRoundToInt(double value) => double.IsNaN(value) ? int.MinValue : (int)Math.Round(value, MidpointRounding.AwayFromZero);

    /// <summary><c>passGraphStatsVal</c>: vertices, edges, the percentages of vertices with out-degree 0, 1, 2-4 and 5+, and the largest out-degree.</summary>
    private static void AddAbyssGraphStats(AbyssDbCounters row, IReadOnlyList<int> outDegrees, string vertices, string edges,
        string degree0, string degree1, string degree234, string degree5, string max)
    {
        int n = outDegrees.Count, n0 = outDegrees.Count(d => d == 0), n1 = outDegrees.Count(d => d == 1), n234 = outDegrees.Count(d => d is >= 2 and <= 4);
        row.Add(vertices, n);
        row.Add(edges, outDegrees.Sum(d => (long)d));
        row.Add(degree0, AbyssRoundToInt(100.0 * n0 / n));
        row.Add(degree1, AbyssRoundToInt(100.0 * n1 / n));
        row.Add(degree234, AbyssRoundToInt(100.0 * n234 / n));
        row.Add(degree5, AbyssRoundToInt(100.0 * (n - n0 - n1 - n234) / n));
        row.Add(max, n == 0 ? 0 : outDegrees.Max());
    }

    /// <summary>The out-degrees of the two vertices of every contig of a graph in <c>adj</c> format.</summary>
    private static List<int> AbyssAdjOutDegrees(string adj)
    {
        var degrees = new List<int>();
        foreach (string line in adj.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            var parts = System.Text.RegularExpressions.Regex.Replace(line, @"\[[^\]]*\]", "", System.Text.RegularExpressions.RegexOptions.None, TimeSpan.FromSeconds(10)).Split(';');
            for (int strand = 1; strand <= 2; strand++)
                degrees.Add(strand < parts.Length ? parts[strand].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries).Length : 0);
        }

        return degrees;
    }

    /// <summary>The value after <c>label</c> in the statistics a tool prints (<c>label: 12</c>).</summary>
    private static long AbyssReportedCount(string report, string label)
    {
        int at = report.IndexOf(label + ":", StringComparison.Ordinal);
        if (at < 0) return 0;
        var rest = report.AsSpan(at + label.Length + 1).TrimStart();
        int end = 0;
        while (end < rest.Length && char.IsAsciiDigit(rest[end])) end++;
        return long.Parse(rest[..end], CultureInfo.InvariantCulture);
    }
}
