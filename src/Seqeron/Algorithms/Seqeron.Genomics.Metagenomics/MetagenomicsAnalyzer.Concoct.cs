// Port of CONCOCT 1.1.0 (BinPro/CONCOCT: concoct/input.py, concoct/transform.py, c-concoct/c_vbgmm_fit.c).
// CONCOCT is distributed under the FreeBSD licence, Copyright (c) 2013, the CONCOCT authors
// (J. Alneberg, B. S. Bjarnason, I. de Bruijn, M. Schirmer, J. Quick, U. Z. Ijaz, L. Lahti, N. J. Loman,
// A. F. Andersson, C. Quince).

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    /// <summary>A contig to be binned by CONCOCT.</summary>
    /// <param name="ContigId">Contig identifier (unique).</param>
    /// <param name="Sequence">Contig sequence; only A, C, G and T words are counted (any case).</param>
    /// <param name="Coverage">
    /// Mean coverage in every sample, the row of the contig in <c>--coverage_file</c>; null = the contig has no row.
    /// </param>
    public readonly record struct ConcoctContig(
        string ContigId,
        string Sequence,
        IReadOnlyList<double>? Coverage = null);

    /// <summary>CONCOCT parameters; defaults are those of the <c>concoct</c> 1.1.0 command.</summary>
    public sealed record ConcoctOptions
    {
        /// <summary>Number of mixture components the Gaussian mixture starts with (<c>-c</c>).</summary>
        public int Clusters { get; init; } = 400;

        /// <summary>k-mer length of the composition vector (<c>-k</c>, 1-8).</summary>
        public int KmerLength { get; init; } = 4;

        /// <summary>Only contigs longer than this are clustered (<c>-l</c>).</summary>
        public int LengthThreshold { get; init; } = 1000;

        /// <summary>Read length of the coverage pseudo-count <c>read_length / contig_length</c> (<c>-r</c>).</summary>
        public int ReadLength { get; init; } = 100;

        /// <summary>Percentage of variance kept by the principal components (<c>--total_percentage_pca</c>, 1-100; 100 = all).</summary>
        public int TotalPercentagePca { get; init; } = 90;

        /// <summary>Seed of the k-means initialisation (<c>-s</c>); 0 draws a random seed, as <c>concoct</c> does.</summary>
        public int Seed { get; init; } = 1;

        /// <summary>Maximum number of k-means and variational Bayes iterations (<c>-i</c>).</summary>
        public int Iterations { get; init; } = 500;

        /// <summary>Only log-transform the coverage (<c>--no_cov_normalization</c>).</summary>
        public bool NoCoverageNormalization { get; init; }

        /// <summary>Do not add the total-coverage column (<c>--no_total_coverage</c>).</summary>
        public bool NoTotalCoverage { get; init; }
    }

    /// <summary>Cluster of one contig (a line of <c>clustering_gt&lt;L&gt;.csv</c>).</summary>
    public readonly record struct ConcoctAssignment(string ContigId, int ClusterId);

    /// <summary>Result of <see cref="BinContigsConcoct"/>.</summary>
    /// <param name="Bins">One bin per non-empty cluster, by cluster id; <c>BinId</c> is <c>bin.&lt;cluster id&gt;</c>.</param>
    /// <param name="Assignments">Cluster of every clustered contig, in input order.</param>
    /// <param name="TooShort">Contigs not longer than <see cref="ConcoctOptions.LengthThreshold"/>.</param>
    /// <param name="NoCoverage">Long contigs without coverage when other contigs have it (dropped by the inner join).</param>
    /// <param name="TransformedData">
    /// Principal-component scores of every clustered contig (<c>PCA_transformed_data_gt&lt;L&gt;.csv</c>); the sign of each
    /// column is that of scikit-learn &lt; 1.5 (the entry of largest magnitude is positive).
    /// </param>
    public sealed record ConcoctBinning(
        IReadOnlyList<GenomeBin> Bins,
        IReadOnlyList<ConcoctAssignment> Assignments,
        IReadOnlyList<string> TooShort,
        IReadOnlyList<string> NoCoverage,
        IReadOnlyList<double[]> TransformedData);

    private const int ConcoctMaxKmerLength = 8;

    /// <summary>
    /// Bins contigs with CONCOCT (Alneberg et al. 2014, Nat Methods 11:1144), ported from <c>concoct</c> 1.1.0:
    /// k-mer composition with pseudo-count 1, normalised and log-transformed; coverage with pseudo-count
    /// <c>read_length / length</c>, normalised per sample and per contig and log-transformed, plus total coverage;
    /// PCA of the joined matrix keeping <see cref="ConcoctOptions.TotalPercentagePca"/> % of the variance; a
    /// variational Bayesian Gaussian mixture (Bishop 2006 §10.2) initialised by k-means with the GSL Mersenne Twister.
    /// The scripts run around the command are <see cref="CutUpContigs"/> and <see cref="MergeCutupClustering"/>;
    /// they are not applied here.
    /// The labels equal those of <c>concoct</c> unless rounding noise decides them there as well: a component without
    /// variance under <c>TotalPercentagePca</c> 100, or exact ties among a handful of contigs.
    /// </summary>
    /// <param name="contigs">Contigs; all coverage lists must have the same length.</param>
    /// <param name="options">Parameters; null = <c>concoct</c> defaults.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException">A null argument, identifier or sequence.</exception>
    /// <exception cref="ArgumentException">
    /// Duplicate identifiers, inconsistent sample counts, fewer than two clustered contigs, or all components requested
    /// (<c>TotalPercentagePca</c> 100) with fewer contigs than features.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter or a coverage is out of range.</exception>
    /// <exception cref="InvalidOperationException">
    /// The mixture cannot be fitted: a covariance matrix is not positive definite, or the k-means initialisation cannot
    /// refill an empty cluster (<c>concoct</c> exits, respectively loops for ever).
    /// </exception>
    public static ConcoctBinning BinContigsConcoct(
        IEnumerable<ConcoctContig> contigs,
        ConcoctOptions? options = null,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        options ??= new ConcoctOptions();
        ValidateConcoctOptions(options);

        var all = contigs.ToList();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        int samples = -1;
        foreach (var contig in all)
        {
            if (contig.ContigId is null || contig.Sequence is null)
                throw new ArgumentNullException(nameof(contigs), "A contig id or sequence is null.");
            if (!seen.Add(contig.ContigId))
                throw new ArgumentException($"Duplicate contig '{contig.ContigId}'.", nameof(contigs));
            if (contig.Coverage is null)
                continue;
            if (samples >= 0 && contig.Coverage.Count != samples)
                throw new ArgumentException($"Contig '{contig.ContigId}' has {contig.Coverage.Count} samples, others {samples}.", nameof(contigs));
            samples = contig.Coverage.Count;
            if (samples == 0)
                throw new ArgumentException($"Contig '{contig.ContigId}' has an empty coverage list.", nameof(contigs));
            foreach (double depth in contig.Coverage)
                ThrowIfInvalidDepth(depth, contig.ContigId);
        }

        var tooShort = new List<string>();
        var noCoverage = new List<string>();
        var kept = new List<ConcoctContig>();
        var withLength = new List<ConcoctContig>(); // the coverage table is filtered to these before normalisation
        foreach (var contig in all)
        {
            if (contig.Sequence.Length <= options.LengthThreshold)
            {
                tooShort.Add(contig.ContigId);
                continue;
            }

            withLength.Add(contig);
            if (samples > 0 && contig.Coverage is null)
                noCoverage.Add(contig.ContigId);
            else
                kept.Add(contig);
        }

        if (withLength.Count < 2 || kept.Count < 2)
            throw new ArgumentException(
                $"Fewer than two contigs longer than {options.LengthThreshold} bp (with coverage, if any is given).", nameof(contigs));

        double[][] joined = ConcoctFeatures(kept, samples, options, cancellationToken);
        double[][] transformed = ConcoctPca(joined, options.TotalPercentagePca);
        cancellationToken.ThrowIfCancellationRequested();

        int seed = options.Seed == 0 ? Random.Shared.Next(2, 10001) : options.Seed;
        int[] clusters = FitConcoctVbgmm(transformed, options.Clusters, (uint)seed, options.Iterations, cancellationToken);

        var assignments = kept.Select((c, i) => new ConcoctAssignment(c.ContigId, clusters[i])).ToList();
        var bins = Enumerable.Range(0, kept.Count)
            .GroupBy(i => clusters[i])
            .OrderBy(g => g.Key)
            .Select(g => CreateGenomeBin(g.Key, g.Select(i => (
                kept[i].ContigId,
                kept[i].Sequence,
                Coverage: kept[i].Coverage is { } c ? c.Average() : 0.0)).ToList()))
            .ToList();
        return new ConcoctBinning(bins, assignments, tooShort, noCoverage, transformed);
    }

    private static void ValidateConcoctOptions(ConcoctOptions o)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.Clusters);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.KmerLength);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.KmerLength, ConcoctMaxKmerLength);
        ArgumentOutOfRangeException.ThrowIfNegative(o.LengthThreshold);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.ReadLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.TotalPercentagePca);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.TotalPercentagePca, 100);
        ArgumentOutOfRangeException.ThrowIfNegative(o.Seed);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.Iterations);
    }

    // input.py generate_feature_mapping: words in the order of product("ATGC"), a word and its reverse complement
    // share the index. Keys of the result are the canonical (lexicographically smaller) words.
    private static Dictionary<string, int> ConcoctFeatureMapping(int k)
    {
        const string alphabet = "ATGC";
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var word = new char[k];
        for (int code = 0; code < 1 << (2 * k); code++)
        {
            for (int i = 0; i < k; i++)
                word[i] = alphabet[(code >> (2 * (k - 1 - i))) & 3];
            string forward = new(word);
            string reverse = DnaSequence.GetReverseComplementString(forward);
            index.TryAdd(string.CompareOrdinal(forward, reverse) <= 0 ? forward : reverse, index.Count);
        }

        return index;
    }

    // The joined composition and coverage matrix (input.py), one row per contig.
    private static double[][] ConcoctFeatures(
        List<ConcoctContig> contigs, int samples, ConcoctOptions options, CancellationToken cancellationToken)
    {
        var features = ConcoctFeatureMapping(options.KmerLength);
        int words = features.Count;
        int totalColumns = options.NoTotalCoverage ? 0 : 1;
        int coverageColumns = samples > 0 ? samples + totalColumns : 0;
        var rows = new double[contigs.Count][];
        for (int i = 0; i < contigs.Count; i++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var row = new double[words + coverageColumns];
            Array.Fill(row, 1.0, 0, words); // pseudo-count
            foreach (var (kmer, count) in KmerAnalyzer.CountKmers(
                contigs[i].Sequence, options.KmerLength, new KmerCountingOptions { Canonical = true }, cancellationToken))
                row[features[kmer]] += count;

            double total = 0;
            for (int j = 0; j < words; j++) total += row[j];
            for (int j = 0; j < words; j++) row[j] = Math.Log(row[j] / total);
            rows[i] = row;
        }

        if (samples <= 0)
            return rows;

        var coverage = contigs
            .Select(c => c.Coverage!.Select(d => d + (double)options.ReadLength / c.Sequence.Length).ToArray())
            .ToArray();
        if (!options.NoCoverageNormalization)
        {
            for (int s = 0; s < samples; s++)
            {
                double column = 0;
                foreach (var row in coverage) column += row[s];
                foreach (var row in coverage) row[s] /= column;
            }
        }

        for (int i = 0; i < contigs.Count; i++)
        {
            double total = coverage[i].Sum(); // after the per-sample, before the per-contig normalisation
            for (int s = 0; s < samples; s++)
            {
                double value = options.NoCoverageNormalization ? coverage[i][s] : coverage[i][s] / total;
                rows[i][words + s] = Math.Log(value);
            }

            if (!options.NoTotalCoverage)
                rows[i][words + samples] = Math.Log(total);
        }

        return rows;
    }

    // transform.py perform_pca: scikit-learn PCA(n_components = fraction of variance), full SVD.
    private static double[][] ConcoctPca(double[][] data, int percentage)
    {
        int n = data.Length, p = data[0].Length;
        if (percentage == 100 && n < p)
            throw new ArgumentException(
                $"All {p} components were requested but only {n} contigs are clustered (scikit-learn requires n_components ≤ n_samples).",
                nameof(percentage));

        var pca = PrincipalComponents.Compute(data, p);
        int components = p;
        if (percentage < 100)
        {
            // searchsorted(cumsum(explained_variance_ratio_), fraction, side="right") + 1
            double fraction = percentage / 100.0, cumulative = 0;
            components = pca.ExplainedVarianceRatio.Count;
            for (int k = 0; k < pca.ExplainedVarianceRatio.Count; k++)
            {
                cumulative += pca.ExplainedVarianceRatio[k];
                if (cumulative > fraction)
                {
                    components = k + 1;
                    break;
                }
            }
        }

        var scores = Enumerable.Range(0, n).Select(_ => new double[components]).ToArray();
        for (int k = 0; k < components; k++)
        {
            int largest = 0;
            for (int i = 1; i < n; i++)
                if (Math.Abs(pca.Scores[i][k]) > Math.Abs(pca.Scores[largest][k]))
                    largest = i;
            double sign = pca.Scores[largest][k] < 0 ? -1 : 1;
            for (int i = 0; i < n; i++)
                scores[i][k] = sign * pca.Scores[i][k];

            // A component without variance (all components requested, e.g. one sample, whose normalised coverage is
            // constant). scikit-learn returns LAPACK rounding noise there and concoct clusters on it, so its labels are
            // not reproducible outside its own build; a fixed pattern of the same size stands in for the noise.
            if (pca.ExplainedVariance[k] == 0)
                for (int i = 0; i < n; i++)
                    scores[i][k] = 1e-16 * (i - 0.5 * (n - 1));
        }

        return scores;
    }

    #region Variational Bayesian Gaussian mixture (c_vbgmm_fit.c)

    private const double ConcoctBeta0 = 1.0e-3;     // DEF_BETA0
    private const double ConcoctMinZ = 1.0e-6;      // MIN_Z
    private const double ConcoctMinPi = 0.1;        // MIN_PI
    private const double ConcoctEpsilon = 1.0e-4;   // DEF_EPSILON

    private sealed class ConcoctMixture
    {
        public required double[][] X;
        public required int K;
        public required int D;
        public required double[] InverseW0;   // diagonal of the Wishart inverse scale prior
        public required double[][] Z;         // responsibilities
        public required double[][] Mean;      // sample mean of a component (10.52)
        public required double[][] M;         // posterior mean (10.61)
        public required double[][] Covariance;
        public required double[][] W;         // posterior Wishart scale (inverse of 10.62)
        public required double[] Pi;
        public required double[] Beta;
        public required double[] Nu;
        public required double[] LogDet;
    }

    /// <summary>
    /// <c>vbgmm.fit</c> of CONCOCT: random assignment with <c>gsl_rng_uniform_int</c> (MT19937), k-means, then
    /// variational EM until the lower bound changes by no more than 1e-4 or <paramref name="maxIterations"/>. Returns the
    /// component of every row, numbered over the components that keep a positive weight.
    /// </summary>
    internal static int[] FitConcoctVbgmm(
        double[][] x, int clusters, uint seed, int maxIterations, CancellationToken cancellationToken = default)
    {
        int n = x.Length, d = x[0].Length;

        // setVBParams: W0^-1 = diag(sample variance · D), nu0 = D.
        var inverseW0 = new double[d];
        for (int j = 0; j < d; j++)
        {
            double mean = 0, squares = 0;
            for (int i = 0; i < n; i++)
            {
                mean += x[i][j];
                squares += x[i][j] * x[i][j];
            }

            mean /= n;
            inverseW0[j] = (squares - n * mean * mean) / (n - 1.0) * d;
        }

        double logDetInverseW0 = 0;
        foreach (double v in inverseW0)
        {
            if (!(v > 0))
                throw new InvalidOperationException("The data do not vary in every dimension (concoct: failed Cholesky decomposition).");
            logDetInverseW0 += 2.0 * Math.Log(Math.Sqrt(v));
        }

        // dLogWishartB(W0^-1, D, nu0 = D, inverse)
        double normaliser = 0.5 * d * d * Math.Log(2.0) + 0.25 * d * (d - 1.0) * Math.Log(Math.PI);
        for (int i = 0; i < d; i++)
            normaliser += StatisticsHelper.LogGamma(0.5 * (d - (double)i));
        double logWishartB = 0.5 * d * logDetInverseW0 - normaliser;

        double[][] Matrix(int rows, int columns) => Enumerable.Range(0, rows).Select(_ => new double[columns]).ToArray();
        var model = new ConcoctMixture
        {
            X = x,
            K = clusters,
            D = d,
            InverseW0 = inverseW0,
            Z = Matrix(n, clusters),
            Mean = Matrix(clusters, d),
            M = Matrix(clusters, d),
            Covariance = Matrix(clusters, d * d),
            W = Matrix(clusters, d * d),
            Pi = new double[clusters],
            Beta = new double[clusters],
            Nu = new double[clusters],
            LogDet = new double[clusters],
        };

        var parallel = new ParallelOptions { CancellationToken = cancellationToken };
        ConcoctKMeans(model, seed, maxIterations, cancellationToken);
        ConcoctMStep(model, parallel);
        ConcoctEStep(model, parallel);
        double bound = ConcoctLowerBound(model, logWishartB, parallel);
        double change = double.MaxValue;
        for (int iteration = 0; iteration < maxIterations && change > ConcoctEpsilon; iteration++)
        {
            ConcoctMStep(model, parallel);
            ConcoctEStep(model, parallel);
            double previous = bound;
            bound = ConcoctLowerBound(model, logWishartB, parallel);
            change = Math.Abs(bound - previous);
        }

        // compressCluster: components with positive weight, each row to its largest responsibility (first on ties).
        var live = Enumerable.Range(0, clusters).Where(k => model.Pi[k] > 0.0).ToArray();
        var assignment = new int[n];
        for (int i = 0; i < n; i++)
        {
            double best = model.Z[i][live[0]];
            for (int c = 1; c < live.Length; c++)
            {
                if (model.Z[i][live[c]] > best)
                {
                    best = model.Z[i][live[c]];
                    assignment[i] = c;
                }
            }
        }

        return assignment;
    }

    // gsl_rng_uniform_int for gsl_rng_mt19937 (range [0, 2^32 - 1]).
    private static int GslUniformInt(MersenneTwister19937 random, int count)
    {
        uint scale = uint.MaxValue / (uint)count;
        uint value;
        do
        {
            value = random.NextUInt32() / scale;
        }
        while (value >= (uint)count);

        return (int)value;
    }

    // initKMeans: random assignment, then Lloyd iterations with immediate refilling of emptied clusters.
    private static void ConcoctKMeans(ConcoctMixture model, uint seed, int maxIterations, CancellationToken cancellationToken)
    {
        var x = model.X;
        int n = x.Length, d = model.D, clusters = model.K;
        // gsl_rng_set: seed 0 means the GSL default 4357.
        var random = MersenneTwister19937.FromSeed(seed == 0 ? 4357u : seed);
        var assigned = new int[n];
        var size = new int[clusters];
        for (int i = 0; i < n; i++)
        {
            assigned[i] = GslUniformInt(random, clusters);
            size[assigned[i]]++;
        }

        var means = model.Mean;
        void UpdateMeans()
        {
            foreach (var mean in means) Array.Clear(mean);
            for (int i = 0; i < n; i++)
            {
                var mean = means[assigned[i]];
                for (int j = 0; j < d; j++) mean[j] += x[i][j];
            }

            for (int k = 0; k < clusters; k++)
                if (size[k] > 0)
                    for (int j = 0; j < d; j++) means[k][j] /= size[k];
        }

        UpdateMeans();
        var nearest = new int[n];
        int changes = n;
        for (int iteration = 0; changes > 0 && iteration < maxIterations; iteration++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            changes = 0;
            // The means are fixed during a pass, so the nearest means can be found in parallel.
            Parallel.For(0, n, i =>
            {
                double smallest = double.MaxValue;
                for (int k = 0; k < clusters; k++)
                {
                    double distance = 0;
                    var mean = means[k];
                    for (int j = 0; j < d; j++)
                    {
                        double v = x[i][j] - mean[j];
                        distance += v * v;
                    }

                    distance = Math.Sqrt(distance);
                    if (distance < smallest)
                    {
                        nearest[i] = k;
                        smallest = distance;
                    }
                }
            });

            for (int i = 0; i < n; i++)
            {
                if (nearest[i] == assigned[i])
                    continue;

                int current = assigned[i];
                changes++;
                size[current]--;
                size[nearest[i]]++;
                assigned[i] = nearest[i];
                if (size[current] != 0)
                    continue;

                if (size.All(s => s <= 1))
                    throw new InvalidOperationException(
                        "k-means initialisation: no cluster has a point to spare for an emptied cluster (concoct loops for ever); use fewer clusters.");
                int chosen = GslUniformInt(random, n);
                while (size[assigned[chosen]] == 1)
                    chosen = GslUniformInt(random, n);
                size[assigned[chosen]]--;
                size[current] = 1;
                assigned[chosen] = current;
            }

            UpdateMeans();
        }

        for (int i = 0; i < n; i++)
        {
            Array.Clear(model.Z[i]);
            model.Z[i][assigned[i]] = 1.0;
        }
    }

    // performMStepMP / mstep: Bishop 10.51-10.63.
    private static void ConcoctMStep(ConcoctMixture model, ParallelOptions parallel)
    {
        var x = model.X;
        int n = x.Length, d = model.D;
        Parallel.For(0, model.K, parallel, k =>
        {
            var mean = model.Mean[k];
            var posterior = model.M[k];
            Array.Clear(mean);
            double weight = 0;
            for (int i = 0; i < n; i++)
            {
                double z = model.Z[i][k];
                if (z > ConcoctMinZ)
                {
                    weight += z;
                    for (int j = 0; j < d; j++) mean[j] += z * x[i][j];
                }
            }

            var inverseW = new double[d, d];
            if (weight > ConcoctMinPi)
            {
                double beta = ConcoctBeta0 + weight;
                for (int j = 0; j < d; j++)
                {
                    posterior[j] = mean[j] / beta;
                    mean[j] /= weight;
                }

                var scatter = model.Covariance[k];
                Array.Clear(scatter);
                var difference = new double[d];
                for (int i = 0; i < n; i++)
                {
                    double z = model.Z[i][k];
                    if (z <= ConcoctMinZ)
                        continue;
                    for (int j = 0; j < d; j++) difference[j] = x[i][j] - mean[j];
                    for (int l = 0; l < d; l++)
                    {
                        double scaled = z * difference[l];
                        for (int m = 0; m <= l; m++) scatter[l * d + m] += scaled * difference[m];
                    }
                }

                double factor = ConcoctBeta0 * weight / beta;
                for (int l = 0; l < d; l++)
                {
                    for (int m = 0; m <= l; m++)
                    {
                        inverseW[l, m] = (l == m ? model.InverseW0[l] : 0.0) + scatter[l * d + m] + factor * mean[l] * mean[m];
                        inverseW[m, l] = inverseW[l, m];
                        double covariance = scatter[l * d + m] / weight;
                        scatter[l * d + m] = covariance;
                        scatter[m * d + l] = covariance;
                    }
                }

                model.Beta[k] = beta;
                model.Nu[k] = d + weight;
            }
            else
            {
                weight = 0;
                Array.Clear(mean);
                Array.Clear(posterior);
                for (int l = 0; l < d; l++) inverseW[l, l] = model.InverseW0[l];
                model.Beta[k] = ConcoctBeta0;
                model.Nu[k] = d;
            }

            // 10.65: ln Λ~ = Σ ψ((ν + 1 − i)/2) + D ln 2 + ln|W|
            double logDet = d * Math.Log(2.0);
            for (int l = 0; l < d; l++)
                logDet += StatisticsHelper.Digamma(0.5 * (model.Nu[k] - l));
            logDet -= ConcoctInvert(inverseW, model.W[k]);
            model.LogDet[k] = logDet;
            model.Pi[k] = weight;
        });

        double total = model.Pi.Sum();
        for (int k = 0; k < model.K; k++) model.Pi[k] /= total;
    }

    // decomposeMatrix: Cholesky log-determinant of a and its inverse (into inverse, row-major).
    private static double ConcoctInvert(double[,] a, double[] inverse)
    {
        if (!StatisticsHelper.TryCholesky(a, 0.0, out var lower))
            throw new InvalidOperationException("A covariance matrix is not positive definite (concoct: failed Cholesky decomposition).");

        int d = a.GetLength(0);
        var inverseLower = new double[d, d];
        double logDet = 0;
        for (int j = 0; j < d; j++)
        {
            logDet += 2.0 * Math.Log(lower[j, j]);
            inverseLower[j, j] = 1.0 / lower[j, j];
            for (int i = j + 1; i < d; i++)
            {
                double sum = 0;
                for (int k = j; k < i; k++) sum -= lower[i, k] * inverseLower[k, j];
                inverseLower[i, j] = sum / lower[i, i];
            }
        }

        for (int i = 0; i < d; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                double sum = 0;
                for (int k = i; k < d; k++) sum += inverseLower[k, i] * inverseLower[k, j];
                inverse[i * d + j] = sum;
                inverse[j * d + i] = sum;
            }
        }

        return logDet;
    }

    private static double ConcoctQuadraticForm(double[] matrix, ReadOnlySpan<double> v)
    {
        int d = v.Length;
        double result = 0;
        for (int l = 0; l < d; l++)
        {
            var row = matrix.AsSpan(l * d, d);
            double sum = 0;
            for (int m = 0; m < d; m++) sum += row[m] * v[m];
            result += v[l] * sum;
        }

        return result;
    }

    // calcZ_MP: Bishop 10.46, responsibilities below MIN_Z set to 0 and renormalised.
    private static void ConcoctEStep(ConcoctMixture model, ParallelOptions parallel)
    {
        int d = model.D, clusters = model.K;
        Parallel.For(0, model.X.Length, parallel, i =>
        {
            var z = model.Z[i];
            var distance = new double[clusters];
            var difference = new double[d];
            double smallest = double.MaxValue;
            for (int k = 0; k < clusters; k++)
            {
                if (!(model.Pi[k] > 0.0))
                    continue;
                for (int l = 0; l < d; l++) difference[l] = model.X[i][l] - model.M[k][l];
                distance[k] = ConcoctQuadraticForm(model.W[k], difference) * model.Nu[k] - model.LogDet[k] + d / model.Beta[k];
                if (distance[k] < smallest) smallest = distance[k];
            }

            double total = 0, retained = 0;
            for (int k = 0; k < clusters; k++)
            {
                z[k] = model.Pi[k] > 0.0 ? model.Pi[k] * Math.Exp(-0.5 * (distance[k] - smallest)) : 0.0;
                total += z[k];
            }

            for (int k = 0; k < clusters; k++)
            {
                if (z[k] / total < ConcoctMinZ) z[k] = 0.0;
                retained += z[k];
            }

            if (retained > 0.0)
                for (int k = 0; k < clusters; k++) z[k] /= retained;
        });
    }

    // calcVBL_MP: Bishop 10.71-10.77 as CONCOCT evaluates them.
    private static double ConcoctLowerBound(ConcoctMixture model, double logWishartB, ParallelOptions parallel)
    {
        int d = model.D, clusters = model.K, n = model.X.Length;
        var count = new double[clusters];
        double responsibilityLogWeight = 0, entropy = 0;
        for (int i = 0; i < n; i++)
        {
            var z = model.Z[i];
            for (int k = 0; k < clusters; k++)
            {
                count[k] += z[k];
                if (model.Pi[k] > 0.0) responsibilityLogWeight += z[k] * Math.Log(model.Pi[k]);
                if (z[k] > 0.0) entropy += z[k] * Math.Log(z[k]);
            }
        }

        double log2Pi = Math.Log(2.0 * Math.PI);
        var likelihood = new double[clusters];
        var prior = new double[clusters];
        var posterior = new double[clusters];
        Parallel.For(0, clusters, parallel, k =>
        {
            if (!(count[k] > 0.0))
                return;

            var w = model.W[k];
            var difference = new double[d];
            double trace = 0, priorTrace = 0;
            for (int l = 0; l < d; l++)
            {
                difference[l] = model.Mean[k][l] - model.M[k][l];
                double diagonal = 0;
                for (int m = 0; m < d; m++) diagonal += model.Covariance[k][l * d + m] * w[m * d + l];
                trace += diagonal;
                priorTrace += model.InverseW0[l] * w[l * d + l];
            }

            likelihood[k] = 0.5 * count[k] * (model.LogDet[k]
                - model.Nu[k] * (trace + ConcoctQuadraticForm(w, difference))
                - d * (log2Pi + 1.0 / model.Beta[k]));
            prior[k] = 0.5 * (d * Math.Log(ConcoctBeta0 / (2.0 * Math.PI)) + model.LogDet[k] - d * ConcoctBeta0 / model.Beta[k]
                - ConcoctBeta0 * model.Nu[k] * ConcoctQuadraticForm(w, model.M[k]) - model.Nu[k] * priorTrace
                - model.LogDet[k]); // (nu0 − D − 1)·ln|Λ~| with nu0 = D

            // dWishartExpectLogDet(W, nu)
            var matrix = new double[d, d];
            for (int l = 0; l < d; l++)
                for (int m = 0; m < d; m++) matrix[l, m] = w[l * d + m];
            double expected = d * Math.Log(2.0) + ConcoctInvert(matrix, new double[d * d]);
            for (int l = 0; l < d; l++)
                expected += StatisticsHelper.Digamma(0.5 * (model.Nu[k] - l));
            posterior[k] = 0.5 * model.LogDet[k] + 0.5 * d * Math.Log(model.Beta[k] / (2.0 * Math.PI)) - 0.5 * d - expected;
        });

        int occupied = count.Count(c => c > 0.0);
        return likelihood.Sum() + responsibilityLogWeight + prior.Sum() + occupied * logWishartB - entropy - posterior.Sum();
    }

    #endregion
}
