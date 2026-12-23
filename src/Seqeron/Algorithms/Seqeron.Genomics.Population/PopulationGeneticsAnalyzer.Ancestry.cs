using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Population;

public static partial class PopulationGeneticsAnalyzer
{
    #region Unsupervised Ancestry and Bootstrap Standard Errors

    // ADMIXTURE keeps every q and f in [1e-5, 1 − 1e-5] in joint estimation (observed in the 1.3.0
    // output files; the same "pseudocount" is used by OpenADMIXTURE projections.jl).
    private const double AncestryParameterFloor = 1e-5;

    private const int AncestryEmPrimingSteps = 5;              // ADMIXTURE: "Performing five EM steps"
    private const double AncestryBlockLengthBp = 10_000_000;   // Alexander et al. 2009: h spans 10 cM
    private const int DefaultAncestrySeed = 43;                // ADMIXTURE default --seed

    /// <summary>
    /// Parameters of the moving block bootstrap (ADMIXTURE <c>-B</c>; Alexander et al. 2009, "Standard errors").
    /// Blocks of <c>h</c> consecutive SNPs are drawn with replacement until ⌈J/h⌉ blocks are assembled, the first
    /// J columns form the replicate, and the model is re-estimated from the point estimate with a fixed number of
    /// iterations.
    /// </summary>
    public sealed record AncestryBootstrapOptions
    {
        /// <summary>Number of replicates (ADMIXTURE <c>-B</c> default 200; at least 2).</summary>
        public int Replicates { get; init; } = 200;

        /// <summary>
        /// Block length h in SNPs. When null it is derived from <see cref="SnpPositions"/> as ADMIXTURE does:
        /// ⌈10,000,000 bp / average distance between consecutive markers of a chromosome⌉.
        /// </summary>
        public int? BlockSize { get; init; }

        /// <summary>Chromosome and base-pair position of every SNP, in genotype column order.</summary>
        public IReadOnlyList<(string Chromosome, long Position)>? SnpPositions { get; init; }

        /// <summary>Optimizer iterations per replicate (ADMIXTURE default 3).</summary>
        public int Iterations { get; init; } = 3;

        /// <summary>Seed of the block sampler.</summary>
        public int Seed { get; init; } = DefaultAncestrySeed;
    }

    /// <summary>Parameters of <see cref="EstimateAncestryUnsupervised"/>; the defaults are those of ADMIXTURE 1.3.0.</summary>
    public sealed record UnsupervisedAncestryOptions
    {
        /// <summary>Seed of the random starting point.</summary>
        public int Seed { get; init; } = DefaultAncestrySeed;

        /// <summary>Block relaxation (default) or FRAPPE EM.</summary>
        public AncestryAlgorithm Algorithm { get; init; } = AncestryAlgorithm.BlockRelaxation;

        /// <summary>
        /// Number of secant conditions q of the quasi-Newton acceleration (Zhou, Alexander &amp; Lange 2011);
        /// ADMIXTURE default 3 (<c>-a qn3</c>), 0 = no acceleration (<c>-a none</c>).
        /// </summary>
        public int SecantConditions { get; init; } = 3;

        /// <summary>Iteration stops when the log-likelihood changes by less than this (<c>-C</c>, default 1e-4).</summary>
        public double Tolerance { get; init; } = AncestryLogLikelihoodTolerance;

        /// <summary>Maximum number of main-algorithm iterations.</summary>
        public int MaxIterations { get; init; } = 1000;

        /// <summary>Bootstrap standard errors of Q; null = point estimates only.</summary>
        public AncestryBootstrapOptions? Bootstrap { get; init; }
    }

    /// <summary>Block-bootstrap uncertainty of the ancestry proportions (ADMIXTURE <c>.Q_se</c> and <c>.Q_bias</c>).</summary>
    /// <param name="StandardErrors">Sample standard deviation of the replicate estimates, per individual.</param>
    /// <param name="Bias">Mean of the replicate estimates minus the point estimate, per individual.</param>
    /// <param name="BlockSize">Block length h (SNPs) that was used.</param>
    /// <param name="Replicates">Number of replicates.</param>
    public sealed record AncestryBootstrapSummary(
        IReadOnlyList<AncestryProportion> StandardErrors,
        IReadOnlyList<AncestryProportion> Bias,
        int BlockSize,
        int Replicates);

    /// <summary>Result of <see cref="EstimateAncestryUnsupervised"/>.</summary>
    /// <param name="Individuals">Ancestry proportions Q, keyed by population id <c>K1</c>…<c>Kk</c>.</param>
    /// <param name="Populations">Estimated allele-1 frequencies F of every population, one per SNP
    /// (NaN for a SNP without any genotype).</param>
    /// <param name="LogLikelihood">Log-likelihood (Equation 2, without the binomial coefficients).</param>
    /// <param name="Iterations">Main-algorithm iterations performed.</param>
    /// <param name="Converged">Whether the tolerance was reached within the iteration limit.</param>
    /// <param name="Bootstrap">Standard errors, when requested.</param>
    public sealed record AncestryModelResult(
        IReadOnlyList<AncestryProportion> Individuals,
        IReadOnlyList<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> Populations,
        double LogLikelihood,
        int Iterations,
        bool Converged,
        AncestryBootstrapSummary? Bootstrap);

    /// <summary>Result of <see cref="EstimateAncestryBootstrap"/>.</summary>
    public sealed record SupervisedAncestryBootstrapResult(
        IReadOnlyList<AncestryProportion> Individuals,
        AncestryBootstrapSummary Bootstrap);

    /// <summary>
    /// Unsupervised maximum-likelihood ancestry estimation: joint estimation of the individuals' ancestry
    /// proportions Q and the ancestral populations' allele frequencies F under the binomial admixture model
    /// (ADMIXTURE; Alexander, Novembre &amp; Lange 2009, Genome Res 19:1655).
    /// </summary>
    /// <remarks>
    /// Random start, five FRAPPE EM steps, then block relaxation — one sequential-quadratic-programming update
    /// of every individual's q (the update of <see cref="EstimateAncestry"/>) followed by one of every SNP's f —
    /// accelerated by the quasi-Newton method with q secant conditions; an accelerated step that lowers the
    /// log-likelihood is replaced by two ordinary steps. q and f are kept in [1e-5, 1 − 1e-5] as ADMIXTURE does.
    /// The likelihood is not concave jointly in (Q, F): the result is a local maximum that depends on the seed,
    /// and the population labels are arbitrary.
    /// </remarks>
    /// <param name="individuals">Id and allele-1 counts (0, 1, 2; any other value = missing) over the same SNPs.</param>
    /// <param name="populations">K, the number of ancestral populations (at least 2).</param>
    /// <param name="options">ADMIXTURE defaults when null.</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">No individuals, unequal genotype lengths, or an individual without any
    /// genotype; bootstrap requested without a usable block size.</exception>
    /// <exception cref="ArgumentOutOfRangeException">K or an option out of range.</exception>
    public static AncestryModelResult EstimateAncestryUnsupervised(
        IEnumerable<(string IndividualId, IReadOnlyList<int> Genotypes)> individuals,
        int populations,
        UnsupervisedAncestryOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(individuals);
        options ??= new UnsupervisedAncestryOptions();
        ArgumentOutOfRangeException.ThrowIfLessThan(populations, 2);
        if (options.MaxIterations < 0 || options.SecantConditions < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options, "Iteration and secant counts must not be negative.");
        if (!(options.Tolerance >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.Tolerance, "Tolerance must be non-negative.");
        if (!Enum.IsDefined(options.Algorithm))
            throw new ArgumentOutOfRangeException(nameof(options), options.Algorithm, "Unknown ancestry algorithm.");

        var list = individuals.ToList();
        if (list.Count == 0)
            throw new ArgumentException("At least one individual is required.", nameof(individuals));

        int snps = list[0].Genotypes?.Count ?? 0;
        var genotypes = new IReadOnlyList<int>[list.Count];
        var informative = new int[list.Count][];
        for (int i = 0; i < list.Count; i++)
        {
            var (id, g) = list[i];
            if (g is null || g.Count != snps)
                throw new ArgumentException($"Individual '{id}' needs a genotype list of the common length.", nameof(individuals));
            genotypes[i] = g;
            informative[i] = CalledSnps(g);
            if (informative[i].Length == 0)
                throw new ArgumentException($"Individual '{id}' has no genotype; its ancestry is undefined.", nameof(individuals));
        }

        int blockSize = options.Bootstrap is null ? 0 : ResolveAncestryBlockSize(options.Bootstrap, snps);

        // Random start (uniform on the simplex and on the unit interval), then EM priming.
        var random = new Random(options.Seed);
        var q = new double[list.Count][];
        for (int i = 0; i < q.Length; i++)
        {
            q[i] = new double[populations];
            double sum = 0;
            for (int k = 0; k < populations; k++)
            {
                q[i][k] = -Math.Log(1 - random.NextDouble());
                sum += q[i][k];
            }
            for (int k = 0; k < populations; k++)
                q[i][k] /= sum;
            ProjectOntoFlooredSimplex(q[i], AncestryParameterFloor);
        }

        var f = new double[populations][];
        for (int k = 0; k < populations; k++)
            f[k] = new double[snps];
        for (int snp = 0; snp < snps; snp++)
        {
            for (int k = 0; k < populations; k++)
                f[k][snp] = ClipFrequency(random.NextDouble(), AncestryParameterFloor);
        }

        var model = new AncestryModel(genotypes, informative, populations, AncestryParameterFloor, fixedF: false);
        var state = new AncestryState(q, f);
        if (options.MaxIterations > 0)
        {
            for (int step = 0; step < AncestryEmPrimingSteps; step++)
                state = model.EmStep(state);
        }

        var (final, logLikelihood, iterations, converged) = model.Optimize(
            state, options.Algorithm, options.SecantConditions, options.MaxIterations, options.Tolerance);

        var ids = Enumerable.Range(1, populations).Select(k => "K" + k.ToString(System.Globalization.CultureInfo.InvariantCulture)).ToArray();
        var proportions = ToProportions(list.Select(x => x.IndividualId).ToList(), ids, final.Q);

        AncestryBootstrapSummary? bootstrap = null;
        if (options.Bootstrap is { } b)
        {
            bootstrap = BootstrapAncestry(model, final, options.Algorithm, options.SecantConditions,
                list.Select(x => x.IndividualId).ToList(), ids, b, blockSize);
        }

        var estimated = new List<(string, IReadOnlyList<double>)>(populations);
        var hasGenotype = new bool[snps];
        foreach (var called in informative)
        {
            foreach (int snp in called)
                hasGenotype[snp] = true;
        }
        for (int k = 0; k < populations; k++)
            estimated.Add((ids[k], final.F[k].Select((value, snp) => hasGenotype[snp] ? value : double.NaN).ToArray()));

        return new AncestryModelResult(proportions, estimated, logLikelihood, iterations, converged, bootstrap);
    }

    /// <summary>
    /// Supervised ancestry proportions (<see cref="EstimateAncestry"/>, fixed reference frequencies) with
    /// moving-block-bootstrap standard errors (ADMIXTURE <c>-P -B</c>). Each replicate resamples SNP blocks of
    /// genotypes and reference frequencies together and re-estimates Q from the point estimate with
    /// <see cref="AncestryBootstrapOptions.Iterations"/> block-relaxation iterations.
    /// </summary>
    /// <param name="individuals">As in <see cref="EstimateAncestry"/>, but every genotype list must cover all SNPs.</param>
    /// <param name="referencePops">As in <see cref="EstimateAncestry"/>.</param>
    /// <param name="bootstrap">Replicates and block size (or SNP positions).</param>
    /// <param name="maxIterations">Iteration limit of the point estimate.</param>
    /// <param name="tolerance">Stopping tolerance of the point estimate.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Invalid input (see <see cref="EstimateAncestry"/>) or block size.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option out of range.</exception>
    public static SupervisedAncestryBootstrapResult EstimateAncestryBootstrap(
        IEnumerable<(string IndividualId, IReadOnlyList<int> Genotypes)> individuals,
        IEnumerable<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> referencePops,
        AncestryBootstrapOptions bootstrap,
        int maxIterations = 100,
        double tolerance = AncestryLogLikelihoodTolerance)
    {
        ArgumentNullException.ThrowIfNull(individuals);
        ArgumentNullException.ThrowIfNull(referencePops);
        ArgumentNullException.ThrowIfNull(bootstrap);

        var list = individuals.ToList();
        var references = referencePops.ToList();
        if (list.Count == 0 || references.Count == 0)
            throw new ArgumentException("At least one individual and one reference population are required.", nameof(individuals));

        var estimates = EstimateAncestry(list, references, maxIterations, AncestryAlgorithm.BlockRelaxation, tolerance).ToList();
        if (estimates.Count != list.Count)
            throw new ArgumentException("Every individual needs one genotype per reference SNP.", nameof(individuals));

        int snps = references[0].AlleleFrequencies.Count;
        int blockSize = ResolveAncestryBlockSize(bootstrap, snps);
        var ids = references.Select(r => r.PopulationId).ToArray();

        var q = estimates.Select(e => ids.Select(id => e.Proportions[id]).ToArray()).ToArray();
        var f = references.Select(r => r.AlleleFrequencies.ToArray()).ToArray();
        var genotypes = list.Select(x => x.Genotypes).ToArray();
        var informative = genotypes.Select(g => InformativeAncestrySnps(g, references)).ToArray();
        var model = new AncestryModel(genotypes, informative, ids.Length, 0, fixedF: true);

        var summary = BootstrapAncestry(model, new AncestryState(q, f), AncestryAlgorithm.BlockRelaxation,
            3, list.Select(x => x.IndividualId).ToList(), ids, bootstrap, blockSize);
        return new SupervisedAncestryBootstrapResult(estimates, summary);
    }

    private static int[] CalledSnps(IReadOnlyList<int> genotypes)
    {
        var called = new List<int>(genotypes.Count);
        for (int snp = 0; snp < genotypes.Count; snp++)
        {
            if (genotypes[snp] is >= 0 and <= 2)
                called.Add(snp);
        }
        return called.ToArray();
    }

    // h: explicit, or ADMIXTURE's ceil(10 Mb / mean distance between consecutive markers of a chromosome).
    private static int ResolveAncestryBlockSize(AncestryBootstrapOptions options, int snps)
    {
        if (options.Replicates < 2 || options.Iterations < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options, "At least 2 replicates and 1 iteration are required.");

        int blockSize;
        if (options.BlockSize is int explicitSize)
        {
            if (explicitSize < 1)
                throw new ArgumentOutOfRangeException(nameof(options), explicitSize, "The block size must be positive.");
            blockSize = explicitSize;
        }
        else
        {
            var positions = options.SnpPositions
                ?? throw new ArgumentException("The bootstrap needs a block size or SNP positions.", nameof(options));
            if (positions.Count != snps)
                throw new ArgumentException("One position per SNP is required.", nameof(options));

            double span = 0;
            long intervals = 0;
            foreach (var chromosome in positions.GroupBy(p => p.Chromosome, StringComparer.Ordinal))
            {
                long min = long.MaxValue, max = long.MinValue, count = 0;
                foreach (var (_, position) in chromosome)
                {
                    min = Math.Min(min, position);
                    max = Math.Max(max, position);
                    count++;
                }
                span += max - min;
                intervals += count - 1;
            }
            if (intervals == 0 || span <= 0)
                throw new ArgumentException("SNP positions do not define a marker spacing; give a block size.", nameof(options));
            blockSize = (int)Math.Min(int.MaxValue, Math.Ceiling(AncestryBlockLengthBp * intervals / span));
        }

        if (blockSize >= snps)
            throw new ArgumentException(
                $"The block size ({blockSize} SNPs) must be smaller than the number of SNPs ({snps}); " +
                "one block reproduces the data and gives no standard error.", nameof(options));
        return blockSize;
    }

    // Moving block bootstrap column sample: ceil(J/h) blocks of h consecutive columns, first J kept.
    private static int[] SampleSnpBlocks(Random random, int snps, int blockSize)
    {
        var columns = new int[snps];
        for (int filled = 0; filled < snps;)
        {
            int start = random.Next(snps - blockSize + 1);
            for (int offset = 0; offset < blockSize && filled < snps; offset++)
                columns[filled++] = start + offset;
        }
        return columns;
    }

    private static AncestryBootstrapSummary BootstrapAncestry(
        AncestryModel model,
        AncestryState estimate,
        AncestryAlgorithm algorithm,
        int secantConditions,
        IReadOnlyList<string> individualIds,
        IReadOnlyList<string> populationIds,
        AncestryBootstrapOptions options,
        int blockSize)
    {
        int individuals = estimate.Q.Length, k = populationIds.Count, snps = estimate.F[0].Length;
        var random = new Random(options.Seed);
        var mean = new double[individuals, k];
        var squares = new double[individuals, k];

        for (int replicate = 1; replicate <= options.Replicates; replicate++)
        {
            int[] columns = SampleSnpBlocks(random, snps, blockSize);
            var resampled = model.Resample(columns);
            var start = new AncestryState(
                estimate.Q.Select(row => (double[])row.Clone()).ToArray(),
                estimate.F.Select(row => columns.Select(c => row[c]).ToArray()).ToArray());
            var (state, _, _, _) = resampled.Optimize(start, algorithm, secantConditions, options.Iterations, 0);

            for (int i = 0; i < individuals; i++)
            {
                for (int pop = 0; pop < k; pop++)
                {
                    // Welford's running mean and sum of squared deviations.
                    double delta = state.Q[i][pop] - mean[i, pop];
                    mean[i, pop] += delta / replicate;
                    squares[i, pop] += delta * (state.Q[i][pop] - mean[i, pop]);
                }
            }
        }

        var errors = new double[individuals][];
        var bias = new double[individuals][];
        for (int i = 0; i < individuals; i++)
        {
            errors[i] = new double[k];
            bias[i] = new double[k];
            for (int pop = 0; pop < k; pop++)
            {
                errors[i][pop] = Math.Sqrt(squares[i, pop] / (options.Replicates - 1));
                bias[i][pop] = mean[i, pop] - estimate.Q[i][pop];
            }
        }

        return new AncestryBootstrapSummary(
            ToProportions(individualIds, populationIds, errors),
            ToProportions(individualIds, populationIds, bias),
            blockSize,
            options.Replicates);
    }

    private static List<AncestryProportion> ToProportions(
        IReadOnlyList<string> individualIds, IReadOnlyList<string> populationIds, double[][] values)
    {
        var result = new List<AncestryProportion>(individualIds.Count);
        for (int i = 0; i < individualIds.Count; i++)
        {
            var dictionary = new Dictionary<string, double>(populationIds.Count);
            for (int k = 0; k < populationIds.Count; k++)
                dictionary[populationIds[k]] = values[i][k];
            result.Add(new AncestryProportion(individualIds[i], dictionary));
        }
        return result;
    }

    private static double ClipFrequency(double value, double floor) => Math.Min(1 - floor, Math.Max(floor, value));

    // Euclidean projection onto {q : q_k ≥ floor, Σ q_k = 1}.
    private static void ProjectOntoFlooredSimplex(double[] q, double floor)
    {
        int k = q.Length;
        double total = 1 - k * floor;
        var sorted = new double[k];
        for (int i = 0; i < k; i++)
            sorted[i] = q[i] - floor;
        Array.Sort(sorted);
        Array.Reverse(sorted);

        double sum = 0, threshold = 0;
        for (int i = 0; i < k; i++)
        {
            sum += sorted[i];
            double candidate = (sum - total) / (i + 1);
            if (sorted[i] > candidate)
                threshold = candidate;
        }

        for (int i = 0; i < k; i++)
            q[i] = Math.Max(q[i] - floor - threshold, 0) + floor;
    }

    private sealed record AncestryState(double[][] Q, double[][] F);

    // The likelihood of one data set and the fixed-point maps of its maximization.
    private sealed class AncestryModel(
        IReadOnlyList<int>[] genotypes, int[][] informative, int populations, double floor, bool fixedF)
    {
        public AncestryModel Resample(int[] columns)
        {
            var resampled = new IReadOnlyList<int>[genotypes.Length];
            var called = new int[genotypes.Length][];
            for (int i = 0; i < genotypes.Length; i++)
            {
                var usable = new bool[genotypes[i].Count];
                foreach (int snp in informative[i])
                    usable[snp] = true;
                var row = new int[columns.Length];
                var rowCalled = new List<int>(columns.Length);
                for (int j = 0; j < columns.Length; j++)
                {
                    row[j] = genotypes[i][columns[j]];
                    if (usable[columns[j]])
                        rowCalled.Add(j);
                }
                resampled[i] = row;
                called[i] = rowCalled.ToArray();
            }
            return new AncestryModel(resampled, called, populations, floor, fixedF);
        }

        private static List<(string, IReadOnlyList<double>)> Panels(double[][] f) =>
            f.Select((row, k) => (string.Empty, (IReadOnlyList<double>)row)).ToList();

        public double LogLikelihood(AncestryState state)
        {
            var panels = Panels(state.F);
            var values = new double[genotypes.Length];
            Parallel.For(0, genotypes.Length, i =>
                values[i] = AncestryLogLikelihood(genotypes[i], informative[i], panels, state.Q[i]));
            return values.Sum();
        }

        // FRAPPE EM (Equations 3 and 4), both blocks from the current values.
        public AncestryState EmStep(AncestryState state)
        {
            var panels = Panels(state.F);
            var q = new double[genotypes.Length][];
            Parallel.For(0, genotypes.Length, i =>
            {
                if (informative[i].Length == 0)
                {
                    q[i] = state.Q[i];
                    return;
                }
                q[i] = AncestryEmStep(genotypes[i], informative[i], panels, state.Q[i]);
                ProjectOntoFlooredSimplex(q[i], floor);
            });

            if (fixedF)
                return new AncestryState(q, state.F);

            var (rows, columns) = CallsBySnp(state.F[0].Length);
            var f = state.F.Select(row => (double[])row.Clone()).ToArray();
            Parallel.For(0, columns, snp =>
            {
                var one = new double[populations];
                var two = new double[populations];
                foreach (int i in rows[snp])
                {
                    int g = genotypes[i][snp];
                    var (allele1, allele2) = MixAlleleFrequencies(panels, state.Q[i], snp);
                    for (int k = 0; k < populations; k++)
                    {
                        double frequency = state.F[k][snp];
                        if (g > 0)
                            one[k] += g * state.Q[i][k] * frequency / allele1;
                        if (g < 2)
                            two[k] += (2 - g) * state.Q[i][k] * (1 - frequency) / allele2;
                    }
                }

                for (int k = 0; k < populations; k++)
                {
                    if (one[k] + two[k] > 0)
                        f[k][snp] = ClipFrequency(one[k] / (one[k] + two[k]), floor);
                }
            });
            return new AncestryState(q, f);
        }

        private (List<int>[] Rows, int Snps) CallsBySnp(int snps)
        {
            var rows = new List<int>[snps];
            for (int snp = 0; snp < snps; snp++)
                rows[snp] = new List<int>();
            for (int i = 0; i < genotypes.Length; i++)
            {
                foreach (int snp in informative[i])
                    rows[snp].Add(i);
            }
            return (rows, snps);
        }

        // One block relaxation sweep: the q of every individual, then (unless fixed) the f of every SNP.
        private AncestryState BlockStep(AncestryState state)
        {
            var panels = Panels(state.F);
            var q = new double[genotypes.Length][];
            Parallel.For(0, genotypes.Length, i =>
            {
                if (informative[i].Length == 0)
                {
                    q[i] = state.Q[i];
                    return;
                }
                double current = AncestryLogLikelihood(genotypes[i], informative[i], panels, state.Q[i]);
                (q[i], _) = AncestrySqpStep(genotypes[i], informative[i], panels, state.Q[i], current, floor);
            });

            if (fixedF)
                return new AncestryState(q, state.F);

            var (rows, snps) = CallsBySnp(state.F[0].Length);
            var f = state.F.Select(row => (double[])row.Clone()).ToArray();
            Parallel.For(0, snps, snp =>
            {
                if (rows[snp].Count == 0)
                    return;
                var column = new double[populations];
                for (int k = 0; k < populations; k++)
                    column[k] = state.F[k][snp];
                column = FrequencySqpStep(snp, rows[snp], q, column);
                for (int k = 0; k < populations; k++)
                    f[k][snp] = column[k];
            });
            return new AncestryState(q, f);
        }

        // Equation 2 restricted to one SNP, as a function of its K frequencies.
        private double SnpLogLikelihood(int snp, List<int> rows, double[][] q, double[] f)
        {
            double value = 0;
            foreach (int i in rows)
            {
                double allele1 = 0, allele2 = 0;
                for (int k = 0; k < populations; k++)
                {
                    allele1 += q[i][k] * f[k];
                    allele2 += q[i][k] * (1 - f[k]);
                }
                int g = genotypes[i][snp];
                if (g > 0)
                    value += g * Math.Log(allele1);
                if (g < 2)
                    value += (2 - g) * Math.Log(allele2);
            }
            return value;
        }

        // Maximize the second-order Taylor model of one SNP over the box [floor, 1 − floor]^K, then backtrack.
        private double[] FrequencySqpStep(int snp, List<int> rows, double[][] q, double[] f)
        {
            var gradient = new double[populations];
            var information = new double[populations, populations];
            foreach (int i in rows)
            {
                double allele1 = 0, allele2 = 0;
                for (int k = 0; k < populations; k++)
                {
                    allele1 += q[i][k] * f[k];
                    allele2 += q[i][k] * (1 - f[k]);
                }
                int g = genotypes[i][snp];
                double first = (g > 0 ? g / allele1 : 0) - (g < 2 ? (2 - g) / allele2 : 0);
                double second = (g > 0 ? g / (allele1 * allele1) : 0) + (g < 2 ? (2 - g) / (allele2 * allele2) : 0);
                for (int a = 0; a < populations; a++)
                {
                    gradient[a] += q[i][a] * first;
                    for (int b = 0; b < populations; b++)
                        information[a, b] += q[i][a] * q[i][b] * second;
                }
            }

            double[] target = MaximizeQuadraticOnBox(gradient, information, f, floor, 1 - floor);
            double current = SnpLogLikelihood(snp, rows, q, f);
            var trial = new double[populations];
            for (double step = 1.0; step > 1e-12; step /= 2)
            {
                for (int k = 0; k < populations; k++)
                    trial[k] = step == 1.0 ? target[k] : ClipFrequency(f[k] + step * (target[k] - f[k]), floor);
                if (SnpLogLikelihood(snp, rows, q, trial) >= current)
                    return trial;
            }
            return f;
        }

        // Main loop: plain iteration of the map, or quasi-Newton acceleration (Zhou, Alexander & Lange 2011):
        // with x1 = M(x), x2 = M(x1), secant pairs u = x1 − x, v = x2 − x1, the extrapolated point is
        // x1 − V (UᵀU − UᵀV)⁻¹ Uᵀ (x − x1), projected onto the constraints; it is taken only if it raises
        // the log-likelihood above that of x, otherwise x2 is taken.
        public (AncestryState State, double LogLikelihood, int Iterations, bool Converged) Optimize(
            AncestryState state, AncestryAlgorithm algorithm, int secantConditions, int maxIterations, double tolerance)
        {
            Func<AncestryState, AncestryState> map = algorithm == AncestryAlgorithm.FrappeEm ? EmStep : BlockStep;
            double logLikelihood = LogLikelihood(state);
            var u = new List<double[]>();
            var v = new List<double[]>();

            for (int iteration = 1; iteration <= maxIterations; iteration++)
            {
                AncestryState next;
                double value;
                if (secantConditions == 0)
                {
                    next = map(state);
                    value = LogLikelihood(next);
                }
                else
                {
                    var first = map(state);
                    var second = map(first);
                    double[] x = Flatten(state), x1 = Flatten(first), x2 = Flatten(second);
                    if (u.Count == secantConditions)
                    {
                        u.RemoveAt(0);
                        v.RemoveAt(0);
                    }
                    u.Add(x1.Zip(x, (a, b) => a - b).ToArray());
                    v.Add(x2.Zip(x1, (a, b) => a - b).ToArray());

                    var accelerated = Extrapolate(x, x1, u, v);
                    next = second;
                    value = double.NaN;
                    if (accelerated is not null)
                    {
                        var candidate = Unflatten(accelerated, state);
                        double candidateValue = LogLikelihood(candidate);
                        if (candidateValue > logLikelihood)
                        {
                            next = candidate;
                            value = candidateValue;
                        }
                    }
                    if (double.IsNaN(value))
                        value = LogLikelihood(second);
                }

                bool converged = Math.Abs(value - logLikelihood) < tolerance;
                state = next;
                logLikelihood = value;
                if (converged)
                    return (state, logLikelihood, iteration, true);
            }

            return (state, logLikelihood, maxIterations, false);
        }

        private static double Dot(double[] a, double[] b)
        {
            double sum = 0;
            for (int i = 0; i < a.Length; i++)
                sum += a[i] * b[i];
            return sum;
        }

        private static double[]? Extrapolate(double[] x, double[] x1, List<double[]> u, List<double[]> v)
        {
            int n = u.Count;
            var system = new double[n, n];
            var rhs = new double[n];
            double[] residual = x.Zip(x1, (a, b) => a - b).ToArray();
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                    system[i, j] = Dot(u[i], u[j]) - Dot(u[i], v[j]);
                rhs[i] = Dot(u[i], residual);
            }

            double[] coefficients;
            try
            {
                coefficients = StatisticsHelper.SolveLinearSystem(system, rhs);
            }
            catch (InvalidOperationException)
            {
                return null; // linearly dependent secants (e.g. already at the fixed point)
            }

            var result = (double[])x1.Clone();
            for (int j = 0; j < n; j++)
            {
                for (int i = 0; i < result.Length; i++)
                    result[i] -= v[j][i] * coefficients[j];
            }
            return Array.TrueForAll(result, double.IsFinite) ? result : null;
        }

        private double[] Flatten(AncestryState state)
        {
            var rows = fixedF ? state.Q : state.Q.Concat(state.F);
            return rows.SelectMany(row => row).ToArray();
        }

        // Inverse of Flatten, projecting q onto the floored simplex and f onto the box.
        private AncestryState Unflatten(double[] x, AncestryState shape)
        {
            int offset = 0;
            var q = new double[shape.Q.Length][];
            for (int i = 0; i < q.Length; i++)
            {
                q[i] = x.AsSpan(offset, populations).ToArray();
                ProjectOntoFlooredSimplex(q[i], floor);
                offset += populations;
            }

            if (fixedF)
                return new AncestryState(q, shape.F);

            var f = new double[shape.F.Length][];
            for (int k = 0; k < f.Length; k++)
            {
                f[k] = x.AsSpan(offset, shape.F[k].Length).ToArray();
                for (int snp = 0; snp < f[k].Length; snp++)
                    f[k][snp] = ClipFrequency(f[k][snp], floor);
                offset += f[k].Length;
            }
            return new AncestryState(q, f);
        }
    }

    // Primal active-set method for: maximize g·(x−f) − ½ (x−f)ᵀ M (x−f) with lower ≤ x ≤ upper,
    // M positive semi-definite, started at the feasible point f.
    private static double[] MaximizeQuadraticOnBox(
        double[] gradient, double[,] information, double[] start, double lower, double upper)
    {
        int k = start.Length;
        var x = (double[])start.Clone();
        var free = new bool[k];
        double trace = 0;
        for (int i = 0; i < k; i++)
        {
            free[i] = x[i] > lower && x[i] < upper;
            trace += information[i, i];
        }

        double ridge = 1e-9 * (trace / k + 1);
        double scale = 1;
        foreach (double value in gradient)
            scale = Math.Max(scale, Math.Abs(value));

        double Residual(int i)
        {
            double value = gradient[i] - ridge * (x[i] - start[i]);
            for (int j = 0; j < k; j++)
                value -= information[i, j] * (x[j] - start[j]);
            return value;
        }

        for (int iteration = 0; iteration < 10 * k + 20; iteration++)
        {
            var index = Enumerable.Range(0, k).Where(i => free[i]).ToArray();
            int n = index.Length;
            var system = new double[n, n];
            var rhs = new double[n];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                    system[i, j] = information[index[i], index[j]];
                system[i, i] += ridge;
                rhs[i] = Residual(index[i]);
            }
            double[] direction = n == 0 ? [] : StatisticsHelper.SolveLinearSystem(system, rhs);

            double alpha = 1;
            int blocking = -1;
            double bound = 0;
            for (int i = 0; i < n; i++)
            {
                double p = direction[i];
                double limit = p < 0 ? lower : upper;
                if (p != 0 && (limit - x[index[i]]) / p < alpha)
                {
                    alpha = (limit - x[index[i]]) / p;
                    blocking = index[i];
                    bound = limit;
                }
            }

            for (int i = 0; i < n; i++)
                x[index[i]] = Math.Min(upper, Math.Max(lower, x[index[i]] + alpha * direction[i]));
            if (blocking >= 0)
            {
                x[blocking] = bound;
                free[blocking] = false;
                continue;
            }

            int release = -1;
            double violation = 1e-10 * scale;
            for (int i = 0; i < k; i++)
            {
                if (free[i])
                    continue;
                double inward = x[i] <= lower ? Residual(i) : -Residual(i);
                if (inward > violation)
                {
                    violation = inward;
                    release = i;
                }
            }
            if (release < 0)
                break;
            free[release] = true;
        }

        return x;
    }

    #endregion
}
