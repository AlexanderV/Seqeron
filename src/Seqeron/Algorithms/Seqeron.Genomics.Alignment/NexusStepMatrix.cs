using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>KeyError</c> of a dictionary lookup: the message is the <c>repr</c> of the missing key.</summary>
public sealed class PythonKeyErrorException(string message) : InvalidOperationException(message);

/// <summary>Python's <c>ValueError</c> raised by a built-in (<c>math.log</c>, <c>range</c>, <c>reduce</c> ...).</summary>
public sealed class PythonValueErrorException(string message) : ArgumentException(message);

/// <summary>
/// <c>Bio.Nexus.Nexus.StepMatrix</c> of Biopython 1.88 (Wheeler 1990, Cladistics 6:269-275): the symmetric matrix of association counts of the symbols of a character set (plus the gap symbol), turned into
/// a step matrix for weighted parsimony by <see cref="Transformation"/> (normalisation), <see cref="Weighting"/> (negative logarithm) and <see cref="Print"/> (the PAUP <c>usertype</c> text). Values are Python numbers
/// (<c>int</c> or <c>float</c>); they are kept as <see cref="double"/> here, which is exact for the counts a matrix of 2^53 sites or fewer collects.
/// </summary>
public sealed class NexusStepMatrix
{
    private readonly PyDict<string, double> _data = new();
    private readonly List<string> _symbols;

    /// <summary><c>StepMatrix(symbols, gap)</c>: every pair of different symbols starts with 0.</summary>
    /// <param name="symbols">The symbols (<c>sorted(symbols)</c>: a string is split into its characters, a list is taken as it is).</param>
    /// <param name="gap">The gap symbol appended after the sorted symbols; null or empty for none.</param>
    public NexusStepMatrix(IEnumerable<string> symbols, string? gap)
    {
        ArgumentNullException.ThrowIfNull(symbols);
        _symbols = [.. symbols.OrderBy(s => s, PythonText.CodePointComparer)];
        if (!string.IsNullOrEmpty(gap))
            _symbols.Add(gap);
        foreach (string x in _symbols)
        {
            foreach (string y in _symbols.Where(s => s != x).ToList())
                Set(x, y, 0);
        }
    }

    /// <summary><c>StepMatrix(symbols, gap)</c> for a string of one-character symbols (<c>sorted("ACGT")</c>).</summary>
    /// <param name="symbols">The symbols.</param>
    /// <param name="gap">The gap symbol.</param>
    public NexusStepMatrix(string symbols, string? gap) : this(PythonText.Characters(symbols), gap)
    {
    }

    /// <summary><c>self.symbols</c>: the sorted symbols and the gap.</summary>
    public IReadOnlyList<string> Symbols => _symbols;

    /// <summary><c>self.data</c>: the counts by the concatenated key of a symbol pair, in insertion order.</summary>
    public IReadOnlyList<KeyValuePair<string, double>> Data => [.. _data.Items];

    private static (string X, string Y) Order(string x, string y) => PythonText.CompareCodePoints(x, y) > 0 ? (y, x) : (x, y);

    /// <summary><c>set(x, y, value)</c>.</summary>
    /// <param name="x">The first symbol.</param>
    /// <param name="y">The second symbol.</param>
    /// <param name="value">The value.</param>
    public void Set(string x, string y, double value)
    {
        (x, y) = Order(x, y);
        _data[x + y] = value;
    }

    /// <summary><c>add(x, y, value)</c>.</summary>
    /// <param name="x">The first symbol.</param>
    /// <param name="y">The second symbol.</param>
    /// <param name="value">The amount to add.</param>
    /// <exception cref="PythonKeyErrorException">The pair is not in the matrix (<c>KeyError</c> with the repr of the key).</exception>
    public void Add(string x, string y, double value)
    {
        (x, y) = Order(x, y);
        string key = x + y;
        if (!_data.TryGetValue(key, out double old))
            throw new PythonKeyErrorException(PythonText.ReprString(key));
        _data[key] = old + value;
    }

    /// <summary><c>sum()</c>: <c>reduce(lambda x, y: x + y, self.data.values())</c>.</summary>
    /// <returns>The sum of all values.</returns>
    /// <exception cref="PythonTypeErrorException">The matrix is empty (<c>reduce() of empty iterable with no initial value</c>).</exception>
    public double Sum()
    {
        if (_data.Count == 0)
            throw new PythonTypeErrorException("reduce() of empty iterable with no initial value");
        return _data.Values.Aggregate((x, y) => x + y);
    }

    /// <summary><c>transformation()</c>: every value divided by the total (nothing changes when the total is 0).</summary>
    /// <returns>This matrix.</returns>
    public NexusStepMatrix Transformation()
    {
        double total = Sum();
        if (total != 0)
        {
            foreach (string k in _data.Keys.ToList())
                _data[k] /= total;
        }

        return this;
    }

    /// <summary><c>weighting()</c>: every non-zero value replaced by <c>-log(value)</c>.</summary>
    /// <returns>This matrix.</returns>
    /// <exception cref="PythonValueErrorException">A negative value (<c>math domain error</c>).</exception>
    public NexusStepMatrix Weighting()
    {
        foreach (string k in _data.Keys.ToList())
        {
            double v = _data[k];
            if (v != 0)
            {
                if (v < 0 || double.IsNaN(v))
                    throw new PythonValueErrorException("math domain error");
                _data[k] = -Math.Log(v);
            }
        }

        return this;
    }

    /// <summary><c>smprint(name)</c>: the PAUP <c>usertype</c> text of the matrix.</summary>
    /// <param name="name">The name of the user type.</param>
    /// <returns>The text.</returns>
    public string Print(string name = "your_name_here")
    {
        var sb = new StringBuilder();
        sb.Append("usertype ").Append(name).Append(" stepmatrix=").Append(_symbols.Count).Append('\n');
        sb.Append("        ").Append(string.Join("        ", _symbols)).Append('\n');
        foreach (string x in _symbols)
        {
            sb.Append('[').Append(x).Append("]    ");
            foreach (string y in _symbols)
            {
                if (x == y)
                {
                    sb.Append(" .       ");
                    continue;
                }

                var (x1, y1) = Order(x, y);
                double v = _data[x1 + y1];
                if (v == 0)
                    sb.Append("inf.     ");
                else
                    sb.Append(PythonText.FormatFixed(v, 2, 2)).Append("     ");
            }

            sb.Append('\n');
        }

        sb.Append(";\n");
        return sb.ToString();
    }
}
