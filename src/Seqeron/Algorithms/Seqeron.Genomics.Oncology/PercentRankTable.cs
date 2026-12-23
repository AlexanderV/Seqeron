using System.Collections.Concurrent;
using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// MHCflurry's per-allele percent-rank transform read from <c>percent_ranks.csv</c>: the binding-affinity percentile
/// of an IC50 against the distribution of IC50s of random peptides for that allele (lower = stronger binder).
/// <para>
/// <b>Format.</b> Header <c>bin,&lt;allele&gt;,...</c>; the first and the last data row have an empty <c>bin</c> cell and
/// carry <c>cdf[0]</c> and <c>cdf[-1]</c>, the rows between carry the bin edges (IC50 nM, <c>1.0 .. 50000.0</c>) and the
/// cumulative percentages, so a CDF vector is <c>edges + 2</c> long (<c>HistogramPercentRankTransform.to_series</c> /
/// <c>from_series</c>: index <c>[nan] + bin_edges + [nan]</c>).
/// </para>
/// <para>
/// <b>Transform.</b> <c>min(cdf[searchsorted(edges, x)], 100)</c> with <c>searchsorted</c> on the left side
/// (<c>histogram_percent_rank_transform.py</c>); NaN maps to NaN. At exactly the last edge the index is
/// <c>len(edges) − 1</c>, so the result need not be 100; the stored CDF may be <c>100.00000000000001</c> and is clipped.
/// An allele without its own column uses the allele with an identical pseudosequence (first in ordinal order that has a
/// column), as <c>Class1AffinityPredictor.percent_rank_calibrated_allele</c> does; if none exists the allele cannot
/// be ranked (<see cref="KeyNotFoundException"/> / <see cref="TryTransform"/> false).
/// </para>
/// Research-grade, alpha, not for clinical or diagnostic use. Source: MHCflurry 2.0.6 / 2.5.45 (Apache-2.0),
/// released <c>models_class1_pan.selected.20200610</c>.
/// </summary>
public sealed class PercentRankTable
{
    private const double MaxPercentile = 100.0;

    private readonly double[] _edges;
    private readonly List<double[]> _rows;
    private readonly Dictionary<string, int> _columns;
    private readonly IReadOnlyDictionary<string, string>? _sequences;
    private readonly ConcurrentDictionary<string, int> _resolved = new(StringComparer.Ordinal);

    private PercentRankTable(
        double[] edges, List<double[]> rows, Dictionary<string, int> columns, IReadOnlyDictionary<string, string>? sequences)
    {
        _edges = edges;
        _rows = rows;
        _columns = columns;
        _sequences = sequences;
    }

    /// <summary>The bin edges (IC50 nM) in increasing order.</summary>
    public IReadOnlyList<double> Edges => Array.AsReadOnly(_edges);

    /// <summary>The alleles that have their own column.</summary>
    public IReadOnlyCollection<string> Alleles => _columns.Keys;

    /// <summary>
    /// Reads <c>percent_ranks.csv</c> in a streaming fashion (the released file is ~83 MB with 6,417 allele columns).
    /// </summary>
    /// <param name="percentRanksCsv">The file text.</param>
    /// <param name="alleleSequences">Optional <c>allele_sequences.csv</c> content that enables the equal-pseudosequence fallback.</param>
    /// <returns>The table.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="percentRanksCsv"/> is null.</exception>
    /// <exception cref="InvalidDataException">The header does not start with <c>bin</c>, rows are short, edges are missing or unordered, or a value is not a finite number.</exception>
    public static PercentRankTable Read(TextReader percentRanksCsv, IReadOnlyDictionary<string, string>? alleleSequences = null)
    {
        ArgumentNullException.ThrowIfNull(percentRanksCsv);
        string headerLine = percentRanksCsv.ReadLine() ?? throw new InvalidDataException("percent_ranks.csv is empty.");
        string[] header = headerLine.Split(',');
        if (header.Length < 2 || header[0] != "bin")
        {
            throw new InvalidDataException("percent_ranks.csv must start with the header 'bin,<allele>,...'.");
        }
        var columns = new Dictionary<string, int>(header.Length - 1, StringComparer.Ordinal);
        for (int c = 1; c < header.Length; c++)
        {
            if (!columns.TryAdd(header[c], c - 1))
            {
                throw new InvalidDataException($"percent_ranks.csv lists allele '{header[c]}' more than once.");
            }
        }

        var edges = new List<double>();
        var rows = new List<double[]>();
        string? line;
        while ((line = percentRanksCsv.ReadLine()) is not null)
        {
            if (line.Length == 0)
            {
                continue;
            }
            rows.Add(ParseRow(line, header.Length, rows.Count, edges));
        }
        ValidateShape(rows.Count, edges);
        return new PercentRankTable([.. edges], rows, columns, alleleSequences);
    }

    private static double[] ParseRow(string line, int fieldCount, int rowIndex, List<double> edges)
    {
        ReadOnlySpan<char> rest = line.AsSpan();
        int comma = rest.IndexOf(',');
        if (comma < 0 || line.Contains('"', StringComparison.Ordinal))
        {
            throw new InvalidDataException($"percent_ranks.csv row {rowIndex + 1} is malformed.");
        }
        ReadOnlySpan<char> bin = rest[..comma];
        rest = rest[(comma + 1)..];
        if (rowIndex > 0 && bin.Length == 0 && edges.Count == 0)
        {
            throw new InvalidDataException("percent_ranks.csv has an empty bin cell after the first row but before any edge.");
        }
        if (bin.Length > 0)
        {
            edges.Add(ParseValue(bin, rowIndex));
        }
        var values = new double[fieldCount - 1];
        for (int i = 0; i < values.Length; i++)
        {
            int next = rest.IndexOf(',');
            bool last = i == values.Length - 1;
            if ((next < 0) != last)
            {
                throw new InvalidDataException($"percent_ranks.csv row {rowIndex + 1} has the wrong number of fields.");
            }
            values[i] = ParseValue(last ? rest : rest[..next], rowIndex);
            rest = last ? default : rest[(next + 1)..];
        }
        return values;
    }

    private static double ParseValue(ReadOnlySpan<char> text, int rowIndex)
    {
        if (!double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double value) || !double.IsFinite(value))
        {
            throw new InvalidDataException($"percent_ranks.csv row {rowIndex + 1} holds '{text}', which is not a finite number.");
        }
        return value;
    }

    private static void ValidateShape(int rowCount, List<double> edges)
    {
        // rows = cdf[0] row + one row per edge + cdf[-1] row; the first and last bin cells are empty.
        if (edges.Count == 0 || rowCount != edges.Count + 2)
        {
            throw new InvalidDataException(
                "percent_ranks.csv needs a leading and a trailing row with an empty bin cell around at least one bin edge.");
        }
        for (int i = 1; i < edges.Count; i++)
        {
            if (edges[i] <= edges[i - 1])
            {
                throw new InvalidDataException("percent_ranks.csv bin edges must be strictly increasing.");
            }
        }
    }

    /// <summary>
    /// The index of the first edge that is not smaller than <paramref name="x"/> (NumPy <c>searchsorted(..., side='left')</c>);
    /// <c>edges.Length</c> when <paramref name="x"/> is above every edge.
    /// </summary>
    private static int SearchSortedLeft(ReadOnlySpan<double> edges, double x)
    {
        int low = 0;
        int high = edges.Length;
        while (low < high)
        {
            int middle = low + ((high - low) / 2);
            if (edges[middle] < x)
            {
                low = middle + 1;
            }
            else
            {
                high = middle;
            }
        }
        return low;
    }

    /// <summary>
    /// The pure transform of one allele: <c>min(cdf[searchsorted(edges, x)], 100)</c>; NaN in, NaN out.
    /// </summary>
    /// <param name="edges">The bin edges (IC50 nM, increasing).</param>
    /// <param name="cdf">The CDF vector, <c>edges.Length + 2</c> long (<c>cdf[0]</c>, one value per edge, <c>cdf[-1]</c>).</param>
    /// <param name="ic50Nm">The IC50 in nM.</param>
    /// <returns>The percentile in [0, 100].</returns>
    /// <exception cref="ArgumentException"><paramref name="cdf"/> is not <c>edges.Length + 2</c> long.</exception>
    public static double Transform(ReadOnlySpan<double> edges, ReadOnlySpan<double> cdf, double ic50Nm)
    {
        if (cdf.Length != edges.Length + 2)
        {
            throw new ArgumentException("The CDF must have edges + 2 values.", nameof(cdf));
        }
        if (double.IsNaN(ic50Nm))
        {
            return double.NaN;
        }
        return Math.Min(cdf[SearchSortedLeft(edges, ic50Nm)], MaxPercentile);
    }

    /// <summary>Transforms an IC50 with the allele's own column, or that of its equal-pseudosequence donor.</summary>
    /// <param name="allele">The allele name exactly as in the file (normalise it first).</param>
    /// <param name="ic50Nm">The IC50 in nM.</param>
    /// <returns>The percentile in [0, 100]; NaN for NaN.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="allele"/> is null.</exception>
    /// <exception cref="KeyNotFoundException">The allele has no column and no donor.</exception>
    public double Transform(string allele, double ic50Nm)
    {
        ArgumentNullException.ThrowIfNull(allele);
        int column = ResolveColumn(allele);
        if (column < 0)
        {
            throw new KeyNotFoundException($"No percent-rank transform for allele '{allele}' (no column and no allele with an identical pseudosequence).");
        }
        return Lookup(column, ic50Nm);
    }

    /// <summary>As <see cref="Transform(string, double)"/> but returns <see langword="false"/> instead of throwing for an unresolvable allele.</summary>
    /// <param name="allele">The allele name.</param>
    /// <param name="ic50Nm">The IC50 in nM.</param>
    /// <param name="percentile">The percentile, or NaN when <see langword="false"/>.</param>
    /// <returns><see langword="true"/> when a transform exists for the allele.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="allele"/> is null.</exception>
    public bool TryTransform(string allele, double ic50Nm, out double percentile)
    {
        ArgumentNullException.ThrowIfNull(allele);
        int column = ResolveColumn(allele);
        percentile = column < 0 ? double.NaN : Lookup(column, ic50Nm);
        return column >= 0;
    }

    private double Lookup(int column, double ic50Nm)
    {
        if (double.IsNaN(ic50Nm))
        {
            return double.NaN;
        }
        return Math.Min(_rows[SearchSortedLeft(_edges, ic50Nm)][column], MaxPercentile);
    }

    private int ResolveColumn(string allele)
    {
        if (_columns.TryGetValue(allele, out int own))
        {
            return own;
        }
        if (_sequences is null || !_sequences.TryGetValue(allele, out string? sequence))
        {
            return -1;
        }
        return _resolved.GetOrAdd(allele, _ => FindDonorColumn(sequence));
    }

    private int FindDonorColumn(string sequence)
    {
        string? donor = null;
        foreach ((string other, string otherSequence) in _sequences!)
        {
            if (otherSequence == sequence
                && _columns.ContainsKey(other)
                && (donor is null || string.CompareOrdinal(other, donor) < 0))
            {
                donor = other;
            }
        }
        return donor is null ? -1 : _columns[donor];
    }
}
