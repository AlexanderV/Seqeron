using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// ChromHMM v1.28 model-selection commands <c>StatePruning</c> (<c>NestedEliminateInitialize.java</c>) and <c>EvalSubset</c>
/// (<c>ChromHMM.makeSegmentationConfusion</c>) (EPIGEN-CHROM-001, audit R2-A4). Checked against <c>ChromHMM.jar</c> v1.28.
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region ChromHMM StatePruning

    /// <summary>A ChromHMM model file offered to <see cref="StatePruning"/>: its file name (must start with <c>model_</c>) and text.</summary>
    public readonly record struct ChromHmmModelFile(string Name, string Text);

    /// <summary>One pruning step of <see cref="StatePruning"/>.</summary>
    /// <param name="StateCount">States left after the step (the <c>elim_N_</c> number).</param>
    /// <param name="EliminatedState">The 1-based state of the highest-likelihood model removed in this step.</param>
    /// <param name="TotalAgreement">The total agreement (−distance, or correlation) of the other models' states with the remaining states after the removal.</param>
    /// <param name="RetainedStates">The 1-based states of the starting model that are still present.</param>
    /// <param name="FileName">ChromHMM's output file name <c>elim_N_modelfile</c>.</param>
    /// <param name="Text">The pruned model file (initial values for <c>LearnModel -l</c>), in ChromHMM's text format.</param>
    public sealed record ChromHmmPruningStep(
        int StateCount, int EliminatedState, double TotalAgreement, IReadOnlyList<int> RetainedStates, string FileName, string Text);

    /// <summary>
    /// ChromHMM <c>StatePruning</c> (Ernst &amp; Kellis 2017, Nat Protoc 12:2478): generates a nested set of models by greedily
    /// pruning states from the highest-likelihood model. At every step the state is removed whose removal leaves the largest
    /// total agreement — the sum over the states of all other models (of the given models; of the model itself if it is the
    /// only one) of the agreement with the closest remaining state, agreement = −Euclidean distance of the emission vectors
    /// (default) or their correlation. Removed states' initial and transition probability is spread uniformly over the
    /// remaining states, so each pruned file is a valid <c>LearnModel -l</c> initialization.
    /// </summary>
    /// <param name="models">The model files (names starting with <c>model_</c> are used; ChromHMM lists a directory, so the
    /// order is the caller's: it decides the mark numbering — the first model — and the winner among equal likelihoods —
    /// the first).</param>
    /// <param name="euclidean"><c>true</c> (default): −Euclidean distance; <c>false</c>: <c>-correlation</c>.</param>
    /// <returns>The steps from N−1 states down to 2.</returns>
    /// <exception cref="ArgumentException">No <c>model_</c> file.</exception>
    /// <exception cref="FormatException">A model file is malformed or has other marks than the first.</exception>
    public static IReadOnlyList<ChromHmmPruningStep> StatePruning(IReadOnlyList<ChromHmmModelFile> models, bool euclidean = true)
    {
        ArgumentNullException.ThrowIfNull(models);
        ChromHmmModelFile[] used = models.Where(m => m.Name.StartsWith("model_", StringComparison.Ordinal)).ToArray();
        if (used.Length < 1)
            throw new ArgumentException("No model file with the prefix 'model_' was given.", nameof(models));

        var markId = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string line in ReadAllLines(used[0].Text))
        {
            if (!line.StartsWith("emission", StringComparison.Ordinal)) continue;
            string[] t = line.Split('\t', StringSplitOptions.RemoveEmptyEntries);
            if (t.Length < 4) throw new FormatException($"Malformed emission line in {used[0].Name}.");
            markId.TryAdd(t[3].Trim(), markId.Count);
        }

        int numMarks = markId.Count;
        var emissions = new double[used.Length][][];
        double bestLikelihood = double.NegativeInfinity;
        int best = -1;
        char bestOrder = '0';
        for (int f = 0; f < used.Length; f++)
        {
            string[] lines = ReadAllLines(used[f].Text).ToArray();
            if (lines.Length == 0) throw new FormatException($"{used[f].Name} is empty.");
            string[] head = lines[0].Split(['\t', ' '], StringSplitOptions.RemoveEmptyEntries);
            if (head.Length < 4) throw new FormatException($"{used[f].Name} has no 'states marks order likelihood' header.");
            int states = ParseJavaInt(head[0]);
            char order = head[2][0];
            double likelihood = ParseJavaDouble(head[3]);
            emissions[f] = new double[states][];
            for (int s = 0; s < states; s++) emissions[f][s] = new double[numMarks];
            int count = 0;
            foreach (string line in lines.Skip(1))
            {
                if (!line.StartsWith("emissionprobs", StringComparison.Ordinal)) continue;
                string[] t = line.Split('\t', StringSplitOptions.RemoveEmptyEntries).Select(x => x.Trim()).ToArray();
                if (t.Length < 6) throw new FormatException($"Malformed emission line in {used[f].Name}.");
                if (!markId.TryGetValue(t[3], out int mark))
                    throw new FormatException($"{t[3]} not found in {used[f].Name}.");
                if (t[4] == "1")
                {
                    emissions[f][ParseJavaInt(t[1]) - 1][mark] = ParseJavaDouble(t[5]);
                    count++;
                }
            }

            if (count != states * numMarks)
                throw new FormatException($"{used[f].Name} had {count} emission values while expecting {states * numMarks}.");
            if (likelihood > bestLikelihood)
            {
                bestLikelihood = likelihood;
                best = f;
                bestOrder = order;
            }
        }

        return PruneStates(used[best], emissions, best, bestOrder, numMarks, euclidean);
    }

    private static IReadOnlyList<ChromHmmPruningStep> PruneStates(
        ChromHmmModelFile main, double[][][] emissions, int bestModel, char order, int numMarks, bool euclidean)
    {
        string[] lines = ReadAllLines(main.Text).ToArray();
        int n = emissions[bestModel].Length;
        var initial = new double[n];
        var transition = new double[n, n];
        int line = 1;
        for (int i = 0; i < n; i++)
            initial[i] = ParseJavaDouble(Field(lines, line++, 2, main.Name));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                transition[i, j] = ParseJavaDouble(Field(lines, line++, 3, main.Name));
        var emissionLines = new List<string>[n];
        for (int i = 0; i < n; i++) emissionLines[i] = [];
        for (; line < lines.Length; line++)
        {
            string[] t = lines[line].Split('\t', StringSplitOptions.RemoveEmptyEntries).Select(x => x.Trim()).ToArray();
            emissionLines[ParseJavaInt(t[1]) - 1].Add(string.Join('\t', t[2], t[3], t[4], t[5]));
        }

        var eliminated = new bool[n];
        double[][] bestEmissions = emissions[bestModel];
        var steps = new List<ChromHmmPruningStep>();
        int left = n;
        while (left > 2)
        {
            int removeState = -1;
            double bestTotal = -double.MaxValue;
            for (int candidate = 0; candidate < n; candidate++)
            {
                if (eliminated[candidate]) continue;
                double total = 0;
                for (int c = 0; c < emissions.Length; c++)
                {
                    if (bestModel == c && emissions.Length != 1) continue;
                    foreach (double[] other in emissions[c])
                    {
                        double closest = -int.MaxValue;
                        for (int b = 0; b < n; b++)
                        {
                            if (eliminated[b] || b == candidate) continue;
                            double agreement = euclidean
                                ? -ChromHmmEuclid(bestEmissions[b], other)
                                : ChromHmmCorrelation(bestEmissions[b], other);
                            if (agreement > closest) closest = agreement;
                        }

                        total += closest;
                    }
                }

                if (total > bestTotal)
                {
                    bestTotal = total;
                    removeState = candidate;
                }
            }

            eliminated[removeState] = true;
            left--;
            steps.Add(WritePruned(left, removeState, bestTotal, order, numMarks, initial, transition, eliminated, emissionLines,
                $"elim_{left}_{main.Name}"));
        }

        return steps;
    }

    private static ChromHmmPruningStep WritePruned(
        int left, int removed, double total, char order, int numMarks, double[] initial, double[,] transition,
        bool[] eliminated, List<string>[] emissionLines, string fileName)
    {
        int n = initial.Length;
        var sb = new StringBuilder();
        sb.Append(left).Append('\t').Append(numMarks).Append('\t').Append(order).Append('\n');
        double extra = 0;
        var kept = new List<int>();
        for (int i = 0; i < n; i++)
        {
            if (eliminated[i]) extra += initial[i];
            else kept.Add(i);
        }

        extra /= left;
        for (int k = 0; k < kept.Count; k++)
            sb.Append("probinit\t").Append(k + 1).Append('\t').Append(JavaDoubleString(initial[kept[k]] + extra)).Append('\n');

        for (int a = 0, row = 0; a < n; a++)
        {
            if (eliminated[a]) continue;
            double spread = 0;
            for (int i = 0; i < n; i++)
                if (eliminated[i]) spread += transition[a, i];
            spread /= left;
            for (int k = 0; k < kept.Count; k++)
                sb.Append("transitionprobs\t").Append(row + 1).Append('\t').Append(k + 1).Append('\t')
                    .Append(JavaDoubleString(transition[a, kept[k]] + spread)).Append('\n');
            row++;
        }

        for (int k = 0; k < kept.Count; k++)
            foreach (string e in emissionLines[kept[k]])
                sb.Append("emissionprobs\t").Append(k + 1).Append('\t').Append(e).Append('\n');

        return new ChromHmmPruningStep(left, removed + 1, total, kept.Select(i => i + 1).ToArray(), fileName, sb.ToString());
    }

    private static string Field(string[] lines, int index, int field, string file)
    {
        if (index >= lines.Length) throw new FormatException($"{file} is missing lines.");
        string[] t = lines[index].Split('\t', StringSplitOptions.RemoveEmptyEntries);
        if (t.Length <= field) throw new FormatException($"Malformed line '{lines[index]}' in {file}.");
        return t[field].Trim();
    }

    private static List<string> ReadAllLines(string text)
    {
        using var reader = new StringReader(text);
        var lines = new List<string>();
        while (reader.ReadLine() is { } line) lines.Add(line);
        return lines;
    }

    private static double ChromHmmEuclid(double[] x, double[] y)
    {
        double distance = 0;
        for (int i = 0; i < x.Length; i++) distance += (x[i] - y[i]) * (x[i] - y[i]);
        return Math.Sqrt(distance);
    }

    private static double ParseJavaDouble(string s)
    {
        if (!double.TryParse(s, NumberStyles.Float, CultureInfo.InvariantCulture, out double v))
            throw new FormatException($"'{s}' is not a number.");
        return v;
    }

    /// <summary>Java <c>Double.toString</c> (JDK 19+: shortest round-trip digits; scientific notation outside [1e-3, 1e7)).</summary>
    internal static string JavaDoubleString(double value)
    {
        if (double.IsNaN(value)) return "NaN";
        if (double.IsInfinity(value)) return value > 0 ? "Infinity" : "-Infinity";
        if (value == 0) return double.IsNegative(value) ? "-0.0" : "0.0";
        string r = Math.Abs(value).ToString("R", CultureInfo.InvariantCulture);
        int exp = 0;
        int e = r.IndexOf('E');
        if (e >= 0) { exp = int.Parse(r[(e + 1)..], CultureInfo.InvariantCulture); r = r[..e]; }
        int dot = r.IndexOf('.');
        string digits = r.Replace(".", "");
        int point = (dot < 0 ? r.Length : dot) + exp;
        int lead = 0;
        while (lead < digits.Length - 1 && digits[lead] == '0') lead++;
        digits = digits[lead..];
        point -= lead;
        digits = digits.TrimEnd('0');
        if (digits.Length == 0) digits = "0";
        string sign = value < 0 ? "-" : "";
        double abs = Math.Abs(value);
        if (abs >= 1e-3 && abs < 1e7)
        {
            if (point <= 0) return sign + "0." + new string('0', -point) + digits;
            if (point >= digits.Length) return sign + digits + new string('0', point - digits.Length) + ".0";
            return sign + digits[..point] + "." + digits[point..];
        }

        return sign + digits[0] + "." + (digits.Length > 1 ? digits[1..] : "0") + "E" + (point - 1).ToString(CultureInfo.InvariantCulture);
    }

    #endregion

    #region ChromHMM EvalSubset

    /// <summary>
    /// One sequence (cell type × chromosome) for <see cref="EvalSubset"/>: the binarized marks in the model's mark order and
    /// the state assignment obtained with all marks, either hard (<see cref="States"/>: <c>-readstatesbyline</c> / the
    /// segmentation) or soft (<see cref="Posterior"/>: <c>-readposterior</c>).
    /// </summary>
    public sealed record ChromHmmSubsetSequence
    {
        /// <summary>Binarized data: one row per bin, one 0/1/2 value per model mark (model order).</summary>
        public required IReadOnlyList<IReadOnlyList<int>> Bins { get; init; }

        /// <summary>Full-data state of every bin (0-based).</summary>
        public IReadOnlyList<int>? States { get; init; }

        /// <summary>Full-data posterior of every bin (row = bin, column = state).</summary>
        public IReadOnlyList<IReadOnlyList<double>>? Posterior { get; init; }

        /// <summary>The hard assignment of a segmentation (<c>*_segments.bed</c> rows of this sequence; bins [start/binSize, (end−1)/binSize]).</summary>
        public static IReadOnlyList<int> StatesFromSegments(IEnumerable<ChromatinSegment> segments, int binSize, int binCount)
        {
            ArgumentNullException.ThrowIfNull(segments);
            ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);
            var states = new int[binCount];
            foreach (ChromatinSegment s in segments)
                for (int b = s.Start / binSize; b <= (s.End - 1) / binSize; b++)
                    states[b] = s.StateIndex;
            return states;
        }
    }

    /// <summary>The result of <see cref="EvalSubset"/>.</summary>
    /// <param name="IncludeMarks">The 0/1 string of the evaluated mark subset.</param>
    /// <param name="MarkNames">The names of the included marks.</param>
    /// <param name="Confusion">Counts (or posterior mass): row = state with all marks, column = state with the subset.</param>
    /// <param name="Normalized">Each row of <paramref name="Confusion"/> divided by its sum.</param>
    public sealed record ChromHmmEvalSubsetResult(
        string IncludeMarks, IReadOnlyList<string> MarkNames, double[][] Confusion, double[][] Normalized)
    {
        /// <summary>The confusion file text of ChromHMM (<c>EvalSubset</c> output, entries with 4 fractional digits, half-even).</summary>
        /// <param name="stateLabel">The state-label letter of the model's header (E for emission order).</param>
        public string ToText(char stateLabel = 'E')
        {
            var sb = new StringBuilder();
            sb.Append("EvalSubset\t").Append(IncludeMarks).Append('\t').Append(string.Join(',', MarkNames)).Append('\n');
            for (int i = 0; i < Normalized.Length; i++) sb.Append('\t').Append(stateLabel).Append(i + 1);
            sb.Append('\n');
            for (int i = 0; i < Normalized.Length; i++)
            {
                sb.Append(stateLabel).Append(i + 1);
                foreach (double v in Normalized[i]) sb.Append('\t').Append(JavaDecimalFormat4(v));
                sb.Append('\n');
            }

            return sb.ToString();
        }
    }

    /// <summary>The numerical switches of ChromHMM <c>EvalSubset</c> (<c>-many</c>, <c>-scalebeta</c>, <c>-lowmem</c>).</summary>
    public sealed record ChromHmmEvalSubsetOptions
    {
        /// <summary>
        /// <c>-many</c>: "a slower, but more numerically stable procedure for evaluating the emission parameters"
        /// (ChromHMM manual; only needed with at least several hundred marks): the emission product is rescaled to maximum 1 after
        /// every mark and the backward emission terms by their maximum.
        /// </summary>
        public bool Many { get; init; }

        /// <summary>
        /// <c>-scalebeta</c>: the backward variables are rescaled by the sum of their values (instead of reusing the forward
        /// scaling) and alpha/beta are floored at 1e-300 (prevents numerical overflow observed in specialised settings).
        /// </summary>
        public bool ScaleBeta { get; init; }

        /// <summary>
        /// <c>-lowmem</c>: "reduces the memory usage at the cost of additional run time": the table of emission rows holds only
        /// the mark combinations of the sequence being evaluated instead of those of the whole data set (the jar reads one
        /// chromosome at a time). The result is identical to the default path.
        /// </summary>
        public bool LowMemory { get; init; }
    }

    /// <summary>
    /// ChromHMM <c>EvalSubset</c> (v1.28) with the jar's default numerics: how well a subset of the marks reproduces the state
    /// assignment obtained with all marks. The model is applied to the data with the excluded marks treated as missing; every
    /// bin's maximum-posterior state with the subset is cross-tabulated against its full-data state (hard assignment), or — with
    /// a full-data posterior — the posterior mass that the subset moves from states with a deficit to states with a surplus is
    /// accumulated (ChromHMM's soft confusion). The emission products are used directly (floored at 1e-300), as the jar does
    /// without <c>-many</c>; use <see cref="EvalSubset(ChromHmmModel, IReadOnlyList{ChromHmmSubsetSequence}, string, ChromHmmEvalSubsetOptions)"/>
    /// for <c>-many</c>, <c>-scalebeta</c> and <c>-lowmem</c>.
    /// </summary>
    /// <param name="model">The ChromHMM model.</param>
    /// <param name="sequences">The sequences with their full-data assignment (all hard or all soft).</param>
    /// <param name="includeMarks">One '0'/'1' per model mark, in model order.</param>
    /// <exception cref="ArgumentException">Invalid mask, or a sequence without (or with both) assignments.</exception>
    public static ChromHmmEvalSubsetResult EvalSubset(
        ChromHmmModel model, IReadOnlyList<ChromHmmSubsetSequence> sequences, string includeMarks)
        => EvalSubset(model, sequences, includeMarks, new ChromHmmEvalSubsetOptions());

    /// <summary>
    /// ChromHMM <c>EvalSubset</c> (v1.28) with its numerical switches; see
    /// <see cref="EvalSubset(ChromHmmModel, IReadOnlyList{ChromHmmSubsetSequence}, string)"/> and
    /// <see cref="ChromHmmEvalSubsetOptions"/>. Each switch is the jar's code path (<c>makeSegmentationConfusion</c>,
    /// <c>makeSegmentationConfusionWithLoad</c> for <c>-lowmem</c>), reproduced bit for bit.
    /// </summary>
    /// <param name="model">The ChromHMM model.</param>
    /// <param name="sequences">The sequences with their full-data assignment (all hard or all soft).</param>
    /// <param name="includeMarks">One '0'/'1' per model mark, in model order.</param>
    /// <param name="options">The jar's <c>-many</c>, <c>-scalebeta</c>, <c>-lowmem</c>.</param>
    /// <exception cref="ArgumentException">Invalid mask, or a sequence without (or with both) assignments.</exception>
    public static ChromHmmEvalSubsetResult EvalSubset(
        ChromHmmModel model, IReadOnlyList<ChromHmmSubsetSequence> sequences, string includeMarks, ChromHmmEvalSubsetOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentNullException.ThrowIfNull(model);
        ArgumentNullException.ThrowIfNull(sequences);
        ArgumentNullException.ThrowIfNull(includeMarks);
        int marks = model.MarkNames.Count, states = model.StateCount;
        if (includeMarks.Length != marks)
            throw new ArgumentException($"The mask '{includeMarks}' has {includeMarks.Length} entries; the model has {marks} marks.", nameof(includeMarks));
        if (includeMarks.Any(c => c is not ('0' or '1')))
            throw new ArgumentException($"'{includeMarks}' is not a valid bit string for the included marks.", nameof(includeMarks));

        var confusion = new double[states][];
        for (int s = 0; s < states; s++) confusion[s] = new double[states];
        var agree = new double[states];
        var surplus = new double[states];
        var deficit = new double[states];
        var rows = new Dictionary<string, (double[] Row, double Log)>(StringComparer.Ordinal);
        foreach (ChromHmmSubsetSequence seq in sequences)
        {
            if ((seq.States == null) == (seq.Posterior == null))
                throw new ArgumentException("A sequence needs exactly one of States and Posterior.", nameof(sequences));
            var masked = seq.Bins.Select(row => (IReadOnlyList<int>)row
                .Select((v, m) => includeMarks[m] == '1' ? v : ChromHmmModel.MissingObservation).ToArray()).ToArray();
            if (options.LowMemory) rows.Clear();   // -lowmem: the emission rows of the current sequence only
            double[][] partial = model.Posterior(masked, options.Many, options.ScaleBeta, rows);
            if (seq.States != null)
            {
                for (int t = 0; t < partial.Length; t++)
                {
                    int top = 0;
                    double max = 0;
                    for (int s = 0; s < states; s++)
                        if (partial[t][s] > max) { max = partial[t][s]; top = s; }
                    confusion[seq.States[t]][top]++;
                }

                continue;
            }

            for (int t = 0; t < partial.Length; t++)
                SoftConfusion(seq.Posterior![t], partial[t], confusion, agree, surplus, deficit);
        }

        var normalized = confusion.Select(row =>
        {
            double sum = row.Sum();
            return row.Select(v => v / sum).ToArray();
        }).ToArray();
        string[] names = Enumerable.Range(0, marks).Where(m => includeMarks[m] == '1').Select(m => model.MarkNames[m]).ToArray();
        return new ChromHmmEvalSubsetResult(includeMarks, names, confusion, normalized);
    }

    private static void SoftConfusion(
        IReadOnlyList<double> full, double[] partial, double[][] confusion, double[] agree, double[] surplus, double[] deficit)
    {
        int n = partial.Length;
        for (int s = 0; s < n; s++)
        {
            if (full[s] >= partial[s])
            {
                agree[s] += partial[s];
                deficit[s] = full[s] - partial[s];
                surplus[s] = 0;
            }
            else
            {
                agree[s] += full[s];
                surplus[s] = partial[s] - full[s];
                deficit[s] = 0;
            }
        }

        double denominator = 0;
        for (int s = 0; s < n; s++) denominator += surplus[s];
        for (int s = 0; s < n; s++) surplus[s] /= denominator;
        for (int b = 0; b < n; b++)
        {
            if (!(deficit[b] > 0)) continue;
            for (int c = 0; c < n; c++) confusion[b][c] += deficit[b] * surplus[c];
        }

        for (int b = 0; b < n; b++) confusion[b][b] = agree[b];
    }

    /// <summary>Java <c>NumberFormat.getInstance()</c> with at most four fraction digits (half-even, exact binary value, no grouping below 1000).</summary>
    private static string JavaDecimalFormat4(double value)
    {
        if (double.IsNaN(value)) return "\uFFFD";
        // java.text.DigitList treats the single shortest digit "5" that sits exactly one place beyond the kept digits as a plain
        // HALF_EVEN tie (-> 0) and ignores that the double 5e-5 is slightly above it; every other value follows the exact binary value
        // (checked against java.text.NumberFormat on 23 001 values: i * 5e-5 and i / 3200).
        if (Math.Abs(value) == 5e-5) return "0";
        string exact = Math.Abs(value).ToString("F25", CultureInfo.InvariantCulture);
        int dot = exact.IndexOf('.');
        string integer = exact[..dot], fraction = exact[(dot + 1)..];
        string keep = fraction[..4], rest = fraction[4..];
        bool roundUp = rest[0] > '5' || (rest[0] == '5' && (rest[1..].Any(c => c != '0') || (keep[^1] - '0') % 2 == 1));
        decimal scaled = decimal.Parse(integer + keep, CultureInfo.InvariantCulture);
        if (roundUp) scaled++;
        string digits = scaled.ToString("F0", CultureInfo.InvariantCulture).PadLeft(5, '0');
        string whole = digits[..^4], frac = digits[^4..].TrimEnd('0');
        string text = frac.Length == 0 ? whole : whole + "." + frac;
        return value < 0 && text != "0" ? "-" + text : text;
    }

    #endregion
}
