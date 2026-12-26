using Seqeron.Genomics.Phylogenetics;

namespace Seqeron.Genomics.Annotation;

// Model-based conservation: phyloP (LRT, CONACC mode; Pollard et al. 2010, Genome Res. 20:110), GERP
// "rejected substitutions" (Cooper et al. 2005, Genome Res. 15:901) and phastCons (Siepel et al. 2005,
// Genome Res. 15:1034). Numerically verified against PHAST 1.6 (phyloP --method LRT/GERP, phastCons).
public static partial class VariantAnnotator
{
    /// <summary>
    /// Neutral substitution model: a phylogeny whose branch lengths are expected substitutions per site and a
    /// time-reversible nucleotide rate matrix.
    /// </summary>
    public sealed class NeutralModel
    {
        private readonly double[] _frequencies;
        private readonly double[] _eigenvalues;
        private readonly double[,] _left;  // D^-1/2 V
        private readonly double[,] _right; // V^T D^1/2

        internal Node Root { get; }

        /// <summary>Leaf (species) names of the tree.</summary>
        public IReadOnlyList<string> Species { get; }

        /// <param name="newick">Neutral tree with branch lengths; leaf names are the species names.</param>
        /// <param name="frequencies">Equilibrium frequencies of A, C, G, T.</param>
        /// <param name="exchangeabilities">
        /// Reversible exchangeabilities in the order AC, AG, AT, CG, CT, GT (all 1 = F81; transitions AG and CT
        /// set to κ = HKY85). The rate matrix is scaled to one expected substitution per unit branch length.
        /// </param>
        public NeutralModel(string newick, IReadOnlyList<double> frequencies, IReadOnlyList<double> exchangeabilities)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(newick);
            ArgumentNullException.ThrowIfNull(frequencies);
            ArgumentNullException.ThrowIfNull(exchangeabilities);
            if (frequencies.Count != 4 || frequencies.Any(f => !(f > 0) || !double.IsFinite(f)) ||
                Math.Abs(frequencies.Sum() - 1) > 1e-6)
            {
                throw new ArgumentException("Four positive A, C, G, T frequencies summing to 1 are required.", nameof(frequencies));
            }

            if (exchangeabilities.Count != 6 || exchangeabilities.Any(r => !(r >= 0) || !double.IsFinite(r)) ||
                exchangeabilities.Sum() <= 0)
            {
                throw new ArgumentException("Six non-negative exchangeabilities (AC, AG, AT, CG, CT, GT) are required.",
                    nameof(exchangeabilities));
            }

            _frequencies = frequencies.Select(f => f / frequencies.Sum()).ToArray();

            var species = new List<string>();
            Root = Convert(PhylogeneticAnalyzer.ParseNewick(newick), species, isRoot: true);
            if (species.Count < 2 || species.Distinct(StringComparer.Ordinal).Count() != species.Count ||
                species.Any(string.IsNullOrWhiteSpace))
            {
                throw new ArgumentException("The tree needs at least two uniquely named leaves.", nameof(newick));
            }

            Species = species;

            var q = new double[4, 4];
            int index = 0;
            for (int i = 0; i < 4; i++)
            {
                for (int j = i + 1; j < 4; j++, index++)
                {
                    q[i, j] = exchangeabilities[index] * _frequencies[j];
                    q[j, i] = exchangeabilities[index] * _frequencies[i];
                }
            }

            double rate = 0;
            for (int i = 0; i < 4; i++)
            {
                double row = 0;
                for (int j = 0; j < 4; j++)
                    if (j != i) row += q[i, j];
                q[i, i] = -row;
                rate += _frequencies[i] * row;
            }

            var symmetric = new double[4, 4];
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                    symmetric[i, j] = q[i, j] / rate * Math.Sqrt(_frequencies[i] / _frequencies[j]);

            var (values, vectors) = JacobiEigen(symmetric);
            _eigenvalues = values;
            _left = new double[4, 4];
            _right = new double[4, 4];
            for (int i = 0; i < 4; i++)
            {
                for (int k = 0; k < 4; k++)
                {
                    _left[i, k] = vectors[i, k] / Math.Sqrt(_frequencies[i]);
                    _right[k, i] = vectors[i, k] * Math.Sqrt(_frequencies[i]);
                }
            }
        }

        /// <summary>HKY85 model (Hasegawa, Kishino &amp; Yano 1985) with transition/transversion rate ratio κ.</summary>
        public static NeutralModel Hky85(string newick, IReadOnlyList<double> frequencies, double kappa)
        {
            if (!(kappa > 0) || !double.IsFinite(kappa))
                throw new ArgumentOutOfRangeException(nameof(kappa), kappa, "κ must be positive.");
            return new NeutralModel(newick, frequencies, [1, kappa, 1, 1, kappa, 1]);
        }

        internal sealed class Node
        {
            public string? Name;
            public double Length;
            public List<Node> Children = [];
        }

        private static Node Convert(PhylogeneticAnalyzer.PhyloNode source, List<string> species, bool isRoot)
        {
            double length = isRoot ? 0 : source.BranchLength;
            if (!(length >= 0) || !double.IsFinite(length))
                throw new ArgumentException("Branch lengths must be finite and non-negative.");

            var node = new Node { Length = length };
            if (source.Children.Count == 0)
            {
                node.Name = source.Name;
                species.Add(source.Name);
            }
            else
            {
                node.Children = source.Children.Select(c => Convert(c, species, isRoot: false)).ToList();
            }

            return node;
        }

        // ln P(column | tree with all branches multiplied by scale). Species absent from `states` are
        // marginalised (Felsenstein 1981 pruning with per-node rescaling).
        internal double LogLikelihood(IReadOnlyDictionary<string, int> states, double scale)
        {
            double logScale = 0;
            var partial = Prune(Root, states, scale, ref logScale);
            double total = 0;
            for (int i = 0; i < 4; i++)
                total += _frequencies[i] * partial[i];
            return Math.Log(total) + logScale;
        }

        private double[] Prune(Node node, IReadOnlyDictionary<string, int> states, double scale, ref double logScale)
        {
            var partial = new double[] { 1, 1, 1, 1 };
            if (node.Children.Count == 0)
            {
                if (states.TryGetValue(node.Name!, out int state))
                {
                    for (int i = 0; i < 4; i++)
                        partial[i] = i == state ? 1 : 0;
                }

                return partial;
            }

            Span<double> exponent = stackalloc double[4];
            Span<double> inner = stackalloc double[4];
            foreach (var child in node.Children)
            {
                var below = Prune(child, states, scale, ref logScale);
                for (int k = 0; k < 4; k++)
                {
                    exponent[k] = Math.Exp(_eigenvalues[k] * child.Length * scale);
                    inner[k] = 0;
                    for (int j = 0; j < 4; j++)
                        inner[k] += _right[k, j] * below[j];
                }

                for (int i = 0; i < 4; i++)
                {
                    double sum = 0;
                    for (int k = 0; k < 4; k++)
                        sum += _left[i, k] * exponent[k] * inner[k];
                    partial[i] *= Math.Max(sum, 0);
                }
            }

            double max = Math.Max(Math.Max(partial[0], partial[1]), Math.Max(partial[2], partial[3]));
            if (max > 0 && max < 1e-100)
            {
                for (int i = 0; i < 4; i++)
                    partial[i] /= max;
                logScale += Math.Log(max);
            }

            return partial;
        }

        // Total branch length of the subtree connecting the species present (GERP/phyloP "neutral substitutions").
        internal double SpanningLength(IReadOnlyDictionary<string, int> states)
        {
            double total = 0;
            int present = states.Count;
            CountAndAdd(Root);
            return total;

            int CountAndAdd(Node node)
            {
                int below = 0;
                if (node.Children.Count == 0)
                    below = states.ContainsKey(node.Name!) ? 1 : 0;
                else
                {
                    foreach (var child in node.Children)
                        below += CountAndAdd(child);
                }
                if (below > 0 && below < present)
                    total += node.Length;
                return below;
            }
        }

        // Maximum-likelihood tree scale over [0, maxScale]. The likelihood can have several peaks, so every
        // local maximum of a geometric grid is refined by golden-section search.
        internal (double Scale, double LogLikelihood) MaximumLikelihoodScale(
            IReadOnlyDictionary<string, int> states, double maxScale)
        {
            var grid = new List<double> { 0 };
            for (double s = 1e-4; s < maxScale; s *= 1.25)
                grid.Add(s);
            grid.Add(maxScale);
            var values = grid.ConvertAll(s => LogLikelihood(states, s));

            double bestScale = 0, bestValue = values[0];
            for (int i = 0; i < grid.Count; i++)
            {
                bool peak = (i == 0 || values[i] >= values[i - 1]) && (i == grid.Count - 1 || values[i] >= values[i + 1]);
                if (!peak)
                    continue;

                var (scale, value) = Refine(states, grid[Math.Max(0, i - 1)], grid[Math.Min(grid.Count - 1, i + 1)]);
                if (values[i] > value)
                    (scale, value) = (grid[i], values[i]);
                if (value > bestValue)
                    (bestScale, bestValue) = (scale, value);
            }

            return (bestScale, bestValue);
        }

        private (double Scale, double LogLikelihood) Refine(IReadOnlyDictionary<string, int> states, double low, double high)
        {
            const double Golden = 0.6180339887498949;
            double a = high - Golden * (high - low), b = low + Golden * (high - low);
            double fa = LogLikelihood(states, a), fb = LogLikelihood(states, b);
            for (int i = 0; i < 80 && high - low > 1e-9 * (1 + high); i++)
            {
                if (fa >= fb)
                {
                    high = b; b = a; fb = fa;
                    a = high - Golden * (high - low);
                    fa = LogLikelihood(states, a);
                }
                else
                {
                    low = a; a = b; fa = fb;
                    b = low + Golden * (high - low);
                    fb = LogLikelihood(states, b);
                }
            }

            double middle = (low + high) / 2;
            return (middle, LogLikelihood(states, middle));
        }

        private static (double[] Values, double[,] Vectors) JacobiEigen(double[,] matrix)
        {
            var a = (double[,])matrix.Clone();
            var v = new double[4, 4];
            for (int i = 0; i < 4; i++) v[i, i] = 1;

            for (int sweep = 0; sweep < 100; sweep++)
            {
                double off = 0;
                for (int i = 0; i < 4; i++)
                    for (int j = i + 1; j < 4; j++)
                        off += a[i, j] * a[i, j];
                if (off < 1e-30)
                    break;

                for (int p = 0; p < 4; p++)
                {
                    for (int q = p + 1; q < 4; q++)
                    {
                        if (Math.Abs(a[p, q]) < 1e-300)
                            continue;
                        double theta = (a[q, q] - a[p, p]) / (2 * a[p, q]);
                        double t = Math.CopySign(1, theta) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                        double c = 1 / Math.Sqrt(t * t + 1), s = t * c;
                        for (int k = 0; k < 4; k++)
                        {
                            double akp = a[k, p], akq = a[k, q];
                            a[k, p] = c * akp - s * akq;
                            a[k, q] = s * akp + c * akq;
                        }

                        for (int k = 0; k < 4; k++)
                        {
                            double apk = a[p, k], aqk = a[q, k];
                            a[p, k] = c * apk - s * aqk;
                            a[q, k] = s * apk + c * aqk;
                            double vkp = v[k, p], vkq = v[k, q];
                            v[k, p] = c * vkp - s * vkq;
                            v[k, q] = s * vkp + c * vkq;
                        }
                    }
                }
            }

            return (new[] { a[0, 0], a[1, 1], a[2, 2], a[3, 3] }, v);
        }
    }

    // Upper bound of the free tree scale for the phyloP likelihood-ratio test (the likelihood is flat far below it).
    private const double MaxPhyloPScale = 1000;

    // Davydov et al. 2010, PLoS Comput Biol 6:e1001025, Methods: "we impose a cap of r = 3 on GERP++ rate
    // estimates, yielding RS scores that range between −2n and +n" (n = neutral rate of the column).
    private const double MaxGerpScale = 3;

    // Columns with fewer species than this get no RS score (as phyloP --method GERP).
    private const int MinGerpSpecies = 3;

    private static Dictionary<string, int> ColumnStates(IReadOnlyList<char> alleles, IReadOnlyList<string> species)
    {
        ArgumentNullException.ThrowIfNull(alleles);
        if (alleles.Count != species.Count)
            throw new ArgumentException($"Each column needs one allele per species ({species.Count}); got {alleles.Count}.");

        var states = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < alleles.Count; i++)
        {
            int state = char.ToUpperInvariant(alleles[i]) switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' or 'U' => 3, _ => -1 };
            if (state >= 0)
                states[species[i]] = state; // gaps, N and other symbols are missing data
        }

        return states;
    }

    private static IReadOnlyList<string> ResolveSpecies(NeutralModel model, IReadOnlyList<string>? species)
    {
        ArgumentNullException.ThrowIfNull(model);
        if (species is null)
            return model.Species;

        var known = model.Species.ToHashSet(StringComparer.Ordinal);
        if (species.Any(s => !known.Contains(s)) || species.Distinct(StringComparer.Ordinal).Count() != species.Count)
            throw new ArgumentException("Species must be distinct leaf names of the neutral tree.", nameof(species));
        return species;
    }

    /// <summary>
    /// Per-column conservation under a neutral model.
    /// <list type="bullet">
    /// <item><b>PhyloP</b>: likelihood-ratio test of a free tree scale against the neutral tree; −log10 p,
    /// positive for conservation (scale &lt; 1), negative for acceleration.</item>
    /// <item><b>PhastCons</b>: posterior probability of the conserved state of the two-state phylo-HMM, run over
    /// each stretch of consecutive positions.</item>
    /// <item><b>Gerp</b>: rejected substitutions = neutral − observed = L·(1 − scale), L being the branch length
    /// spanned by the species with data, the scale bounded to [0, 3] (RS in [−2L, L]); 0 with fewer than three
    /// species.</item>
    /// <item><b>ConservedSpeciesCount</b>: species whose base equals the first (reference) allele.</item>
    /// </list>
    /// </summary>
    /// <param name="alignedPositions">Columns; alleles in <paramref name="species"/> order, gaps/N = missing.</param>
    /// <param name="model">Neutral tree and substitution model.</param>
    /// <param name="species">Species of the alleles; the model's leaf order when null.</param>
    /// <param name="expectedLength">phastCons expected conserved-element length (1/μ), ≥ 1.</param>
    /// <param name="targetCoverage">phastCons expected conserved fraction γ, in (0, 1).</param>
    /// <param name="rho">phastCons scale of the conserved tree relative to the neutral one, in (0, 1].</param>
    public static IEnumerable<ConservationScore> CalculateConservation(
        IEnumerable<(string Chromosome, int Position, IReadOnlyList<char> SpeciesAlleles)> alignedPositions,
        NeutralModel model,
        IReadOnlyList<string>? species = null,
        double expectedLength = 45,
        double targetCoverage = 0.3,
        double rho = 0.3)
    {
        ArgumentNullException.ThrowIfNull(alignedPositions);
        var names = ResolveSpecies(model, species);
        var (mu, nu) = PhastConsTransitions(expectedLength, targetCoverage, rho);

        var columns = alignedPositions.ToList();
        var states = columns.Select(c => ColumnStates(c.SpeciesAlleles, names)).ToList();
        var posterior = new double[columns.Count];
        foreach (var run in ContiguousRuns(columns))
            ForwardBackward(run, columns, states, model, mu, nu, rho, posterior);

        var scores = new List<ConservationScore>(columns.Count);
        for (int i = 0; i < columns.Count; i++)
        {
            var (chromosome, position, alleles) = columns[i];
            double phyloP = 0, gerp = 0;
            if (states[i].Count > 1)
            {
                var (scale, logLikelihood) = model.MaximumLikelihoodScale(states[i], MaxPhyloPScale);
                double statistic = Math.Max(0, 2 * (logLikelihood - model.LogLikelihood(states[i], 1)));
                double p = StatisticsHelper.Erfc(Math.Sqrt(statistic / 2)); // chi-square, 1 df
                double score = -Math.Log10(Math.Max(p, double.Epsilon));
                phyloP = scale <= 1 ? score : -score;
                if (states[i].Count >= MinGerpSpecies)
                {
                    if (scale > MaxGerpScale)
                        scale = model.MaximumLikelihoodScale(states[i], MaxGerpScale).Scale;
                    gerp = model.SpanningLength(states[i]) * (1 - scale);
                }
            }

            int conserved = alleles.Count > 0
                ? alleles.Count(a => char.ToUpperInvariant(a) == char.ToUpperInvariant(alleles[0]))
                : 0;
            scores.Add(new ConservationScore(chromosome, position, phyloP, posterior[i], gerp, conserved));
        }

        return scores;
    }

    /// <summary>
    /// Conserved elements as phastCons predicts them: the stretches the Viterbi path of the two-state
    /// phylo-HMM spends in the conserved state (<c>phastCons --most-conserved</c>).
    /// </summary>
    /// <returns>Chromosome with inclusive start and end positions.</returns>
    public static IEnumerable<(string Chromosome, int Start, int End)> PredictConservedElements(
        IEnumerable<(string Chromosome, int Position, IReadOnlyList<char> SpeciesAlleles)> alignedPositions,
        NeutralModel model,
        IReadOnlyList<string>? species = null,
        double expectedLength = 45,
        double targetCoverage = 0.3,
        double rho = 0.3)
    {
        ArgumentNullException.ThrowIfNull(alignedPositions);
        var names = ResolveSpecies(model, species);
        var (mu, nu) = PhastConsTransitions(expectedLength, targetCoverage, rho);

        var columns = alignedPositions.ToList();
        var states = columns.Select(c => ColumnStates(c.SpeciesAlleles, names)).ToList();
        var elements = new List<(string, int, int)>();

        // State 0 = conserved, 1 = non-conserved.
        double[,] transition = { { Math.Log(1 - mu), Math.Log(mu) }, { Math.Log(nu), Math.Log(1 - nu) } };
        foreach (var run in ContiguousRuns(columns))
        {
            var score = new[] { Math.Log(targetCoverage), Math.Log(1 - targetCoverage) };
            var back = new int[run.Count, 2];
            for (int i = 0; i < run.Count; i++)
            {
                var next = new double[2];
                for (int to = 0; to < 2; to++)
                {
                    if (i == 0)
                    {
                        next[to] = score[to];
                    }
                    else
                    {
                        int from = score[0] + transition[0, to] >= score[1] + transition[1, to] ? 0 : 1;
                        back[i, to] = from;
                        next[to] = score[from] + transition[from, to];
                    }

                    if (to == 1)
                        next[to] += model.LogLikelihood(states[run[i]], 1);
                    else if (IsInformative(columns[run[i]].SpeciesAlleles))
                        next[to] += model.LogLikelihood(states[run[i]], rho);
                    else
                        next[to] = double.NegativeInfinity;
                }

                score = next;
            }

            var path = new int[run.Count];
            path[^1] = score[0] >= score[1] ? 0 : 1;
            for (int i = run.Count - 1; i > 0; i--)
                path[i - 1] = back[i, path[i]];

            int start = -1;
            for (int i = 0; i < run.Count; i++)
            {
                if (path[i] != 0)
                    continue;
                if (start < 0)
                    start = i;
                if (i + 1 == run.Count || path[i + 1] != 0)
                {
                    elements.Add((columns[run[start]].Chromosome, columns[run[start]].Position, columns[run[i]].Position));
                    start = -1;
                }
            }
        }

        return elements;
    }

    // phastCons default --require-informative: a column with fewer than two non-missing (non-N) characters,
    // gaps included, cannot be emitted by the conserved state.
    private static bool IsInformative(IReadOnlyList<char> alleles) =>
        alleles.Count(a => char.ToUpperInvariant(a) is not ('N' or '*')) >= 2;

    // phastCons: μ = 1/expected-length, ν = μγ/(1−γ).
    private static (double Mu, double Nu) PhastConsTransitions(double expectedLength, double targetCoverage, double rho)
    {
        if (!(expectedLength >= 1) || !double.IsFinite(expectedLength))
            throw new ArgumentOutOfRangeException(nameof(expectedLength), expectedLength, "Must be at least 1.");
        if (!(targetCoverage > 0 && targetCoverage < 1))
            throw new ArgumentOutOfRangeException(nameof(targetCoverage), targetCoverage, "Must be in (0, 1).");
        if (!(rho > 0 && rho <= 1))
            throw new ArgumentOutOfRangeException(nameof(rho), rho, "Must be in (0, 1].");

        double mu = 1 / expectedLength;
        double nu = mu * targetCoverage / (1 - targetCoverage);
        if (!(nu < 1))
            throw new ArgumentOutOfRangeException(nameof(targetCoverage), targetCoverage,
                "Coverage is too high for this expected length (ν = μγ/(1−γ) must be below 1).");
        return (mu, nu);
    }

    // Column indices of each stretch of consecutive positions on one chromosome.
    private static IEnumerable<List<int>> ContiguousRuns(
        IReadOnlyList<(string Chromosome, int Position, IReadOnlyList<char> SpeciesAlleles)> columns)
    {
        var order = Enumerable.Range(0, columns.Count)
            .OrderBy(i => columns[i].Chromosome, StringComparer.Ordinal)
            .ThenBy(i => columns[i].Position);
        var run = new List<int>();
        foreach (int i in order)
        {
            if (run.Count > 0 && (columns[run[^1]].Chromosome != columns[i].Chromosome ||
                                  columns[i].Position != columns[run[^1]].Position + 1))
            {
                yield return run;
                run = [];
            }

            run.Add(i);
        }

        if (run.Count > 0)
            yield return run;
    }

    private static void ForwardBackward(
        List<int> run,
        IReadOnlyList<(string Chromosome, int Position, IReadOnlyList<char> SpeciesAlleles)> columns,
        List<Dictionary<string, int>> states,
        NeutralModel model,
        double mu,
        double nu,
        double rho,
        double[] posterior)
    {
        int n = run.Count;
        double gamma = nu / (mu + nu);
        var emission = new double[n, 2];
        for (int i = 0; i < n; i++)
        {
            double conserved = IsInformative(columns[run[i]].SpeciesAlleles)
                ? model.LogLikelihood(states[run[i]], rho)
                : double.NegativeInfinity;
            double neutral = model.LogLikelihood(states[run[i]], 1);
            double max = Math.Max(conserved, neutral);
            emission[i, 0] = Math.Exp(conserved - max);
            emission[i, 1] = Math.Exp(neutral - max);
        }

        double[,] transition = { { 1 - mu, mu }, { nu, 1 - nu } };
        var forward = new double[n, 2];
        for (int i = 0; i < n; i++)
        {
            for (int to = 0; to < 2; to++)
            {
                double prior = to == 0 ? gamma : 1 - gamma;
                if (i > 0)
                    prior = forward[i - 1, 0] * transition[0, to] + forward[i - 1, 1] * transition[1, to];
                forward[i, to] = prior * emission[i, to];
            }

            double sum = forward[i, 0] + forward[i, 1];
            forward[i, 0] /= sum;
            forward[i, 1] /= sum;
        }

        double b0 = 1, b1 = 1;
        for (int i = n - 1; i >= 0; i--)
        {
            double p0 = forward[i, 0] * b0, p1 = forward[i, 1] * b1;
            posterior[run[i]] = p0 / (p0 + p1);
            double n0 = transition[0, 0] * emission[i, 0] * b0 + transition[0, 1] * emission[i, 1] * b1;
            double n1 = transition[1, 0] * emission[i, 0] * b0 + transition[1, 1] * emission[i, 1] * b1;
            b0 = n0 / (n0 + n1);
            b1 = n1 / (n0 + n1);
        }
    }
}
