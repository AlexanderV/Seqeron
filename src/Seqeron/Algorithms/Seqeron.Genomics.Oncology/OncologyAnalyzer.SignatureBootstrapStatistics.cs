namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Bootstrap replicates (ONCO-SIG-003)

    /// <summary>
    /// Fills <c>destination</c> with one resample of the catalog <c>observed</c>, whose counts add up to <c>total</c>.
    /// </summary>
    internal delegate void CatalogResampler(double[] observed, long total, double[] destination);

    /// <summary>How <see cref="BootstrapExposureReplicates"/> fits a catalog to the signatures.</summary>
    public enum BootstrapRefit
    {
        /// <summary>The NNLS weights of <see cref="FitSignatures"/>, as MSA <c>run_NNLS.py</c>.</summary>
        NonNegativeLeastSquares = 0,

        /// <summary>
        /// NNLS weights rescaled to add up to the mutation count of the fitted catalog: sigminer
        /// <c>method = "NNLS"</c>, MSA <c>--normalise_mutations</c>.
        /// </summary>
        ScaledNonNegativeLeastSquares = 1,

        /// <summary>
        /// Least squares under the constraint that the exposures add up to the mutation count: sigminer's default
        /// <c>method = "QP"</c> (SignatureEstimation). Expects signatures that add up to 1.
        /// </summary>
        SumConstrainedLeastSquares = 2,

        /// <summary>
        /// sigminer <c>method = "likelihood"</c>: signatures are dropped and added again one at a time while the
        /// multinomial log-likelihood of the catalog tells them apart (<see cref="SigminerFitOptions.LikelihoodToKeep"/>,
        /// <see cref="SigminerFitOptions.LikelihoodToAdd"/>); the rest is fitted as
        /// <see cref="SumConstrainedLeastSquares"/>. Expects signatures that add up to 1.
        /// </summary>
        LikelihoodStepwise = 3,

        /// <summary>
        /// sigminer <c>method = "lrt"</c>: the smallest set of signatures that a likelihood-ratio test does not tell from
        /// all signatures and that loses by the removal of any member (<see cref="SigminerFitOptions.Significance"/>),
        /// fitted as <see cref="SumConstrainedLeastSquares"/>. Expects signatures that add up to 1.
        /// </summary>
        LikelihoodRatioMinimalSet = 4,
    }

    /// <summary>
    /// All bootstrap refits of one catalog, produced by <see cref="BootstrapExposureReplicates"/>: the content of the
    /// list that sigminer <c>sig_fit_bootstrap</c> returns (unrounded), plus the point estimate.
    /// </summary>
    /// <param name="PointEstimate">Exposure of every signature in the fit of the observed catalog.</param>
    /// <param name="Exposures">Exposures[j][b]: exposure of signature j in replicate b (sigminer <c>expo</c>).</param>
    /// <param name="Errors">
    /// ‖d − S·x⁽ᵇ⁾‖₂ per replicate, d being the <i>observed</i> catalog (sigminer <c>errors</c>).
    /// </param>
    /// <param name="Cosines">
    /// Cosine similarity of S·x⁽ᵇ⁾ and the <i>resampled</i> catalog per replicate (sigminer <c>cosine</c>).
    /// </param>
    public readonly record struct SignatureExposureBootstrap(
        IReadOnlyList<double> PointEstimate,
        IReadOnlyList<IReadOnlyList<double>> Exposures,
        IReadOnlyList<double> Errors,
        IReadOnlyList<double> Cosines);

    /// <summary>
    /// Refits every bootstrap resample of a catalog to the reference signatures and returns all replicates, for use by
    /// <see cref="BootstrapExposurePValues"/> or any other statistic. <see cref="BootstrapExposures"/> summarises the
    /// same replicates as percentile intervals.
    /// </summary>
    /// <param name="catalog">Observed non-negative mutation counts per channel.</param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors.</param>
    /// <param name="replicates">Number of bootstrap replicates (≥ 1; sigminer's default is 100, MSA's paper uses 1000).</param>
    /// <param name="seed">Seed of the resampling.</param>
    /// <param name="resampling">Resampling scheme.</param>
    /// <param name="stream">Random stream, see <see cref="ResampleCatalogs"/>.</param>
    /// <param name="selection">
    /// When given, the signature set is optimised anew for the observed catalog and for every resample (MSA
    /// <c>run_NNLS.py --optimise_signatures</c>, see <see cref="OptimiseSignatureSet"/>); signatures left out have
    /// exposure 0. By default all signatures are fitted.
    /// </param>
    /// <param name="refit">
    /// Fitting method. sigminer <c>sig_fit_bootstrap</c> uses <see cref="BootstrapRefit.SumConstrainedLeastSquares"/>.
    /// </param>
    /// <param name="fitOptions">Further options of the fit (sigminer); null changes nothing.</param>
    /// <exception cref="ArgumentNullException">An argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged signatures, catalog length ≠ channel count, a negative count, or
    /// <see cref="SigminerFitOptions.AutoReduce"/> with a likelihood fit.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, an unrecognised enum value, a fit option out of range, or a negative seed with a NumPy stream.
    /// </exception>
    public static SignatureExposureBootstrap BootstrapExposureReplicates(
        IReadOnlyList<int> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet,
        SignatureSelection? selection = null,
        BootstrapRefit refit = BootstrapRefit.NonNegativeLeastSquares,
        SigminerFitOptions? fitOptions = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return BootstrapReplicates(
            [.. catalog.Select(count => (double)count)], signatures, replicates, seed, resampling, stream,
            selection, refit, fitOptions);
    }

    /// <summary>
    /// As <see cref="BootstrapExposureReplicates(IReadOnlyList{int}, IReadOnlyList{IReadOnlyList{double}}, int, int, BootstrapResampling, RandomStream, SignatureSelection, BootstrapRefit, SigminerFitOptions)"/>
    /// for a catalog that is not integral — a catalog normalised by trinucleotide frequency
    /// (<see cref="NormalizeToTrinucleotideFrequencies(IReadOnlyDictionary{string, double}, TrinucleotideNormalization)"/>),
    /// an exome-to-genome rescaled one, or the mean of several. The resampling probabilities are the catalog
    /// divided by its own sum, and the number of mutations drawn is that sum truncated towards zero, as MSA
    /// (<c>run_NNLS.py</c>: <c>np.random.binomial(int(col_sum), column / col_sum)</c>) and SigProfiler do;
    /// a catalog summing to less than 1 therefore resamples to all zeros.
    /// </summary>
    /// <param name="catalog">Observed non-negative, finite per-channel counts; need not be whole numbers.</param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors.</param>
    /// <param name="replicates">Number of bootstrap replicates (≥ 1).</param>
    /// <param name="seed">Seed of the resampling.</param>
    /// <param name="resampling">Resampling scheme.</param>
    /// <param name="stream">Random stream, see <see cref="ResampleCatalogs(IReadOnlyList{int}, int, int, BootstrapResampling, RandomStream)"/>.</param>
    /// <param name="selection">Optional signature-set optimisation per resample, see the integer overload.</param>
    /// <param name="refit">Fitting method.</param>
    /// <param name="fitOptions">Further options of the fit (sigminer); null changes nothing.</param>
    /// <returns>The point estimate and every replicate.</returns>
    /// <exception cref="ArgumentNullException">An argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged signatures, catalog length ≠ channel count, a negative or non-finite count, or
    /// <see cref="SigminerFitOptions.AutoReduce"/> with a likelihood fit.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, an unrecognised enum value, a fit option out of range, or a negative seed with a NumPy stream.
    /// </exception>
    public static SignatureExposureBootstrap BootstrapExposureReplicates(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet,
        SignatureSelection? selection = null,
        BootstrapRefit refit = BootstrapRefit.NonNegativeLeastSquares,
        SigminerFitOptions? fitOptions = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return BootstrapReplicates(
            [.. catalog], signatures, replicates, seed, resampling, stream, selection, refit, fitOptions);
    }

    private static SignatureExposureBootstrap BootstrapReplicates(
        double[] catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        int replicates,
        int seed,
        BootstrapResampling resampling,
        RandomStream stream,
        SignatureSelection? selection,
        BootstrapRefit refit,
        SigminerFitOptions? fitOptions)
    {
        RequireRefitInput(catalog, signatures, refit, fitOptions);

        // The fit whose residuals MSA resamples is the plain NNLS fit, also under --normalise_mutations.
        double[]? fitted = null;
        if (resampling == BootstrapResampling.Residuals)
        {
            RequireCounts(catalog);
            BootstrapRefit central = refit == BootstrapRefit.ScaledNonNegativeLeastSquares
                ? BootstrapRefit.NonNegativeLeastSquares
                : refit;
            fitted = [.. ReconstructCatalog(signatures, Refit(catalog, signatures, selection, central, fitOptions))];
        }

        return RefitResamples(
            catalog,
            Resamples(catalog, replicates, seed, resampling, stream, fitted),
            signatures,
            selection,
            refit,
            fitOptions);
    }

    private static void RequireRefitInput(
        double[] catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        BootstrapRefit refit,
        SigminerFitOptions? fitOptions)
    {
        int channelCount = ValidateSignatures(signatures);
        if (catalog.Length != channelCount)
        {
            throw new ArgumentException(
                $"Catalog length ({catalog.Length}) must equal the signature channel count ({channelCount}).",
                nameof(catalog));
        }

        // The sum-constrained refit went straight into the NNLS solver, which gives an all-zero fit for a NaN
        // signature instead of refusing it; every entry point now shares the check of the reference.
        RequireFiniteSignatures(signatures, channelCount, nameof(signatures));

        if (!Enum.IsDefined(refit))
        {
            throw new ArgumentOutOfRangeException(nameof(refit), refit, "Unrecognised fitting method.");
        }

        fitOptions?.Validate(refit);
    }

    /// <summary>Fits the observed catalog and every resample of it.</summary>
    internal static SignatureExposureBootstrap RefitResamples(
        double[] observed,
        IEnumerable<double[]> resamples,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        SignatureSelection? selection,
        BootstrapRefit refit,
        SigminerFitOptions? fitOptions = null)
    {
        var exposures = signatures.Select(_ => new List<double>()).ToArray();
        var errors = new List<double>();
        var cosines = new List<double>();
        foreach (double[] resampled in resamples)
        {
            double[] fitted = Refit(resampled, signatures, selection, refit, fitOptions);
            for (int j = 0; j < exposures.Length; j++)
            {
                exposures[j].Add(fitted[j]);
            }

            IReadOnlyList<double> reconstruction = ReconstructCatalog(signatures, fitted);
            errors.Add(Math.Sqrt(observed.Zip(reconstruction, (d, r) => (d - r) * (d - r)).Sum()));
            cosines.Add(CosineSimilarity(reconstruction, resampled));
        }

        return new SignatureExposureBootstrap(
            Refit(observed, signatures, selection, refit, fitOptions), exposures, errors, cosines);
    }

    private static double[] Refit(
        double[] catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        SignatureSelection? selection,
        BootstrapRefit refit,
        SigminerFitOptions? fitOptions)
    {
        IReadOnlyList<int> active = selection is null
            ? Enumerable.Range(0, signatures.Count).ToArray()
            : OptimiseSignatureSet(catalog, signatures, selection).ActiveSignatures;
        var exposures = new double[signatures.Count];
        double burden = catalog.Sum();
        if (active.Count == 0 || burden == 0.0)
        {
            return exposures;
        }

        fitOptions ??= SigminerFitOptions.Default;
        IReadOnlyList<double>[] subset = active.Select(j => signatures[j]).ToArray();
        IReadOnlyList<double> fitted = refit switch
        {
            BootstrapRefit.LikelihoodStepwise => StepwiseLikelihoodWeights(catalog, subset, fitOptions),
            BootstrapRefit.LikelihoodRatioMinimalSet => MinimalLikelihoodRatioWeights(catalog, subset, fitOptions),
            _ when fitOptions.AutoReduce => ReducedWeights(catalog, subset, refit),
            _ => LeastSquaresWeights(catalog, subset, refit),
        };
        double total = fitted.Sum();
        double scale = refit == BootstrapRefit.NonNegativeLeastSquares || total == 0.0 ? 1.0 : burden / total;
        for (int i = 0; i < active.Count; i++)
        {
            // sigminer return_expo: expo[expo <= rel_threshold] <- 0, without rescaling the others.
            bool dropped = fitted[i] / total <= fitOptions.RelativeThreshold;
            exposures[active[i]] = dropped ? 0.0 : fitted[i] * scale;
        }

        return exposures;
    }

    // Unscaled weights of the two least-squares fits.
    private static IReadOnlyList<double> LeastSquaresWeights(
        double[] catalog, IReadOnlyList<IReadOnlyList<double>> signatures, BootstrapRefit refit)
        => refit == BootstrapRefit.SumConstrainedLeastSquares
            ? SumConstrainedWeights(catalog, catalog.Sum(), signatures)
            : FitSignatures(catalog, signatures).Exposures;

    /// <summary>
    /// Weights proportional to the minimiser of ‖S·e − d/N‖² over e ≥ 0, Σe = 1, found by one NNLS fit. With
    /// q(e) = ‖(S − (d/N)·1ᵀ)·e‖², which is the objective when Σe = 1, append a row of ones to that matrix and fit
    /// (0, …, 0, 1). For x = s·e the residual is s²·q(e) + (s − 1)², at best q/(1 + q), which grows with q, so x is
    /// proportional to the constrained minimiser.
    /// </summary>
    private static double[] SumConstrainedWeights(
        double[] catalog, double burden, IReadOnlyList<IReadOnlyList<double>> signatures)
    {
        double[][] augmented = signatures
            .Select(signature => signature.Select((weight, k) => weight - (catalog[k] / burden)).Append(1.0).ToArray())
            .ToArray();
        double[] target = [.. new double[catalog.Length], 1.0];
        return SolveNonNegativeLeastSquares(augmented, target, target.Length);
    }

    /// <summary>
    /// Draws the bootstrap resamples of a catalog. With a NumPy stream they are the numbers the Python references draw:
    /// <list type="bullet">
    /// <item><see cref="RandomStream.NumPyRandomState"/>: MSA <c>run_NNLS.py --seed <paramref name="seed"/></c>;
    /// replicate i = 1, 2, … draws from <c>np.random.seed(SeedSequence([seed, i]).generate_state(1)[0])</c>.</item>
    /// <item><see cref="RandomStream.NumPyPcg64"/>, <see cref="RandomStream.NumPyPcg64Dxsm"/>: one
    /// <c>Generator</c> seeded with <paramref name="seed"/>, whose <c>multinomial</c>, <c>poisson</c>,
    /// <c>binomial</c> or <c>choice</c> is called once per replicate.</item>
    /// </list>
    /// </summary>
    /// <param name="catalog">Observed non-negative mutation counts per channel.</param>
    /// <param name="replicates">Number of resamples (≥ 1).</param>
    /// <param name="seed">Seed of the stream.</param>
    /// <param name="resampling">Resampling scheme.</param>
    /// <param name="stream">Random stream.</param>
    /// <returns>One count vector per replicate.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalog"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// A count is negative, or the scheme is <see cref="BootstrapResampling.Residuals"/>, which needs a fit
    /// (<see cref="ResampleResiduals"/>).
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, an unrecognised enum value, or a negative seed with a NumPy stream.
    /// </exception>
    public static IReadOnlyList<IReadOnlyList<double>> ResampleCatalogs(
        IReadOnlyList<int> catalog,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return [.. Resamples([.. catalog.Select(count => (double)count)], replicates, seed, resampling, stream)];
    }

    /// <summary>
    /// As <see cref="ResampleCatalogs(IReadOnlyList{int}, int, int, BootstrapResampling, RandomStream)"/> for a
    /// catalog that is not integral: the probabilities are the catalog divided by its own sum and the number of
    /// mutations drawn is that sum truncated towards zero (MSA <c>run_NNLS.py</c>: <c>int(col_sum)</c>).
    /// </summary>
    /// <param name="catalog">Observed non-negative, finite per-channel counts; need not be whole numbers.</param>
    /// <param name="replicates">Number of resamples (≥ 1).</param>
    /// <param name="seed">Seed of the stream.</param>
    /// <param name="resampling">Resampling scheme.</param>
    /// <param name="stream">Random stream.</param>
    /// <returns>One count vector per replicate.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalog"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// A count is negative or not finite, or the scheme is <see cref="BootstrapResampling.Residuals"/>.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, an unrecognised enum value, or a negative seed with a NumPy stream.
    /// </exception>
    public static IReadOnlyList<IReadOnlyList<double>> ResampleCatalogs(
        IReadOnlyList<double> catalog,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return [.. Resamples([.. catalog], replicates, seed, resampling, stream)];
    }

    /// <summary>
    /// Draws bootstrap resamples by the residuals of a fit (<see cref="BootstrapResampling.Residuals"/>, MSA
    /// <c>bootstrap_method='bootstrap_residuals'</c>): channel k of a replicate is fittedₖ plus the residual
    /// catalogᵢ − fittedᵢ of a channel i drawn uniformly with replacement, or 0 when that is negative.
    /// </summary>
    /// <param name="catalog">Observed non-negative, finite per-channel counts.</param>
    /// <param name="fitted">The fit S·x of the catalog, e.g. <see cref="SignatureFitResult.Reconstruction"/>.</param>
    /// <param name="replicates">Number of resamples (≥ 1).</param>
    /// <param name="seed">Seed of the stream.</param>
    /// <param name="stream">Random stream, see <see cref="ResampleCatalogs(IReadOnlyList{int}, int, int, BootstrapResampling, RandomStream)"/>.</param>
    /// <returns>One vector of non-negative, in general fractional counts per replicate.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// A count is negative or not finite, or the fit has another length or a value that is not finite.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, an unrecognised stream, or a negative seed with a NumPy stream.
    /// </exception>
    public static IReadOnlyList<IReadOnlyList<double>> ResampleResiduals(
        IReadOnlyList<double> catalog,
        IReadOnlyList<double> fitted,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        RandomStream stream = RandomStream.DotNet)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        ArgumentNullException.ThrowIfNull(fitted);
        if (fitted.Count != catalog.Count || !fitted.All(double.IsFinite))
        {
            throw new ArgumentException("The fit needs one finite value per channel.", nameof(fitted));
        }

        return [.. Resamples([.. catalog], replicates, seed, BootstrapResampling.Residuals, stream, [.. fitted])];
    }

    private static void RequireCounts(double[] catalog)
    {
        if (catalog.Any(count => !double.IsFinite(count) || count < 0.0))
        {
            throw new ArgumentException("Catalog counts must be finite and non-negative.", nameof(catalog));
        }
    }

    // Validates at once and draws lazily, one replicate per step. The fit is needed for the residual scheme only.
    private static IEnumerable<double[]> Resamples(
        double[] catalog, int replicates, int seed, BootstrapResampling resampling, RandomStream stream, double[]? fitted = null)
    {
        if (replicates < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(replicates), replicates, "At least one bootstrap replicate is required.");
        }

        if (!Enum.IsDefined(resampling))
        {
            throw new ArgumentOutOfRangeException(
                nameof(resampling), resampling, "Unrecognised bootstrap resampling scheme.");
        }

        if (!Enum.IsDefined(stream))
        {
            throw new ArgumentOutOfRangeException(nameof(stream), stream, "Unrecognised random stream.");
        }

        RequireCounts(catalog);
        if (resampling == BootstrapResampling.Residuals && fitted is null)
        {
            throw new ArgumentException(
                $"The residual scheme needs a fit of the catalog; use {nameof(ResampleResiduals)}.", nameof(resampling));
        }

        Func<int, CatalogResampler> resampler;
        if (stream == RandomStream.NumPyRandomState)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(seed);
            resampler = replicate => Resampler(resampling, NumPyRandom.RandomState(
                NumPySeedSequence.FromSequence(seed, replicate + 1).GenerateState(1)[0]), fitted);
        }
        else
        {
            CatalogResampler single = stream == RandomStream.DotNet
                ? Resampler(resampling, new Random(seed), fitted)
                : Resampler(resampling, NumPyRandom.Create(stream, seed), fitted);
            resampler = _ => single;
        }

        double[] observed = catalog;
        // MSA run_NNLS.py draws int(col_sum) mutations, i.e. the total truncated towards zero; for integer
        // catalogs this is the exact burden.
        long total = (long)observed.Sum();
        return Enumerable.Range(0, replicates).Select(replicate =>
        {
            var resampled = new double[observed.Length];
            resampler(replicate)(observed, total, resampled);
            return resampled;
        });
    }

    private static CatalogResampler Resampler(BootstrapResampling scheme, Random random, double[]? fitted = null) => scheme switch
    {
        BootstrapResampling.Poisson => (observed, _, destination) => PoissonResample(observed, random, destination),
        BootstrapResampling.Binomial => (observed, total, destination) =>
            BinomialResample(observed, total, random, destination),
        BootstrapResampling.Multinomial => (observed, total, destination) =>
            MultinomialResample(observed, total, random, destination),
        _ => (observed, _, destination) => ChannelResample(
            scheme,
            observed,
            fitted,
            new ChannelDraws(
                () => SamplePoisson(1.0, random),
                n => [.. Enumerable.Range(0, n).Select(_ => random.Next(n))],
                n =>
                {
                    var counts = new long[n];
                    NumPyDistributions.Multinomial(n, EqualProbabilities(n), counts, random.NextDouble);
                    return counts;
                },
                random.Shuffle),
            destination),
    };

    /// <summary>The random numbers of the MSA schemes that resample channels, for n channels.</summary>
    /// <param name="Weight">A Poisson(1) variate.</param>
    /// <param name="Rows">n channel indices, drawn uniformly with replacement.</param>
    /// <param name="Repeats">Multinomial(n, (1/n, …, 1/n)).</param>
    /// <param name="Shuffle">Random order, in place.</param>
    private sealed record ChannelDraws(
        Func<long> Weight, Func<int, int[]> Rows, Func<int, long[]> Repeats, Action<double[]> Shuffle);

    private static double[] EqualProbabilities(int n) => [.. Enumerable.Repeat(1.0 / n, n)];

    // MSA run_NNLS.py bootstrap_mutation_table for poisson, multinomial_weight, classic and bootstrap_residuals.
    private static void ChannelResample(
        BootstrapResampling scheme, double[] observed, double[]? fitted, ChannelDraws draws, double[] destination)
    {
        int n = observed.Length;
        switch (scheme)
        {
            case BootstrapResampling.PoissonWeights:
                for (int k = 0; k < n; k++)
                {
                    destination[k] = observed[k] * draws.Weight();
                }

                break;
            case BootstrapResampling.MultinomialWeights:
                int next = 0;
                long[] repeats = draws.Repeats(n);
                for (int k = 0; k < n; k++)
                {
                    Array.Fill(destination, observed[k], next, (int)repeats[k]);
                    next += (int)repeats[k];
                }

                draws.Shuffle(destination);
                break;
            default:
                int[] rows = draws.Rows(n);
                for (int k = 0; k < n; k++)
                {
                    int row = rows[k];
                    destination[k] = fitted is null
                        ? observed[row]
                        : Math.Max(0.0, fitted[k] + (observed[row] - fitted[row]));
                }

                break;
        }
    }

    /// <summary>
    /// The scheme drawn as the NumPy references call it, with probabilities dₖ / N. An all-zero catalog stays zero.
    /// </summary>
    private static CatalogResampler Resampler(BootstrapResampling scheme, NumPyRandom random, double[]? fitted = null)
        => (observed, total, destination) =>
        {
            if (scheme >= BootstrapResampling.PoissonWeights)
            {
                ChannelResample(
                    scheme,
                    observed,
                    fitted,
                    new ChannelDraws(
                        () => random.Poisson(1.0), n => random.Choice(n, n),
                        n => random.Multinomial(n, EqualProbabilities(n)), random.Shuffle),
                    destination);
                return;
            }

            Array.Clear(destination);
            if (total == 0)
            {
                return;
            }

            // Un-normalized mass; equals N for integer counts. MSA and sigminer take the probabilities from the
            // catalog itself (`column / sum(column)`) and only the number of draws from the truncated total.
            double mass = observed.Sum();
            if (scheme == BootstrapResampling.Multinomial)
            {
                long[] drawn = random.Multinomial(total, observed.Select(count => count / mass).ToArray());
                Array.Copy(drawn, destination, drawn.Length);
                return;
            }

            for (int k = 0; k < destination.Length; k++)
            {
                destination[k] = scheme == BootstrapResampling.Poisson
                    ? random.Poisson(observed[k])
                    : random.Binomial(total, observed[k] / mass);
            }
        };

    #endregion

    #region Bootstrap p-values (sigminer report_bootstrap_p_value)

    /// <summary>Relative-exposure thresholds of sigminer <c>report_bootstrap_p_value</c>: 1 %, 5 % and 10 %.</summary>
    public static IReadOnlyList<double> DefaultBootstrapPValueThresholds { get; } = [0.01, 0.05, 0.1];

    /// <summary>How bootstrap exposures become relative exposures in <see cref="BootstrapExposurePValues"/>.</summary>
    public enum RelativeExposureDenominator
    {
        /// <summary>Each exposure is divided by the total exposure of its own replicate, the definition of a relative exposure.</summary>
        ReplicateTotal = 0,

        /// <summary>
        /// Literally sigminer 2.4.1 <c>x / colSums(x)</c>. R recycles the vector of replicate totals down the columns of
        /// the signatures × replicates matrix, so exposure (j, b) is divided by the total of replicate
        /// (j + b·signatures) mod replicates. The results are the same when all replicates have the same total, as in
        /// sigminer's own fixed-N fits with <c>rel_threshold = 0</c>, and differ otherwise.
        /// </summary>
        SigminerRecycled = 1,
    }

    /// <summary>
    /// p-values for the presence of each signature, sigminer <c>report_bootstrap_p_value</c> (v2.4.1): for every threshold
    /// θ, a one-sided one-sample t-test of the bootstrap relative exposures against the alternative "mean &gt; θ", so a
    /// small value supports an exposure above θ. Where R's <c>t.test</c> gives no result (fewer than two replicates, or
    /// constant exposures) the proportion of replicates below θ is returned instead, as sigminer does.
    /// </summary>
    /// <remarks>
    /// The t-test treats the replicates as independent observations, so for a fixed spread the p-value shrinks as the
    /// number of replicates grows. It is not the bootstrap proportion test of Huang et al. (2018).
    /// </remarks>
    /// <param name="exposures">
    /// Exposures[j][b] of signature j in replicate b, e.g. <see cref="SignatureExposureBootstrap.Exposures"/>.
    /// </param>
    /// <param name="thresholds">Relative-exposure thresholds; null uses <see cref="DefaultBootstrapPValueThresholds"/>.</param>
    /// <param name="denominator">What the exposures are divided by.</param>
    /// <returns>PValues[j][i] for signature j and threshold i; NaN when every relative exposure of j is undefined (0/0).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="exposures"/> or a row is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, no replicates, rows of different length, or a value that is not finite.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="denominator"/> is undefined.</exception>
    public static IReadOnlyList<IReadOnlyList<double>> BootstrapExposurePValues(
        IReadOnlyList<IReadOnlyList<double>> exposures,
        IReadOnlyList<double>? thresholds = null,
        RelativeExposureDenominator denominator = RelativeExposureDenominator.ReplicateTotal)
    {
        ArgumentNullException.ThrowIfNull(exposures);
        thresholds ??= DefaultBootstrapPValueThresholds;
        if (!Enum.IsDefined(denominator))
        {
            throw new ArgumentOutOfRangeException(nameof(denominator), denominator, "Unrecognised denominator.");
        }

        if (exposures.Count == 0 || exposures.Any(row => row is null))
        {
            throw new ArgumentException("There must be at least one signature and no null row.", nameof(exposures));
        }

        int replicates = exposures[0].Count;
        if (replicates == 0 || exposures.Any(row => row.Count != replicates || !row.All(double.IsFinite)))
        {
            throw new ArgumentException(
                "Every signature needs the same, non-zero number of finite replicate exposures.", nameof(exposures));
        }

        if (!thresholds.All(double.IsFinite))
        {
            throw new ArgumentException("Thresholds must be finite.", nameof(thresholds));
        }

        double[] totals = Enumerable.Range(0, replicates).Select(b => exposures.Sum(row => row[b])).ToArray();
        var pValues = new double[exposures.Count][];
        for (int j = 0; j < pValues.Length; j++)
        {
            double[] relative = exposures[j]
                .Select((x, b) => x / totals[denominator == RelativeExposureDenominator.ReplicateTotal
                    ? b
                    : (int)((j + ((long)b * exposures.Count)) % replicates)])
                .Where(x => !double.IsNaN(x)) // R drops 0/0
                .ToArray();
            pValues[j] = thresholds.Select(threshold => ExposureAbovePValue(relative, threshold)).ToArray();
        }

        return pValues;
    }

    // sigminer my.t.test.p.value(x, mu, alternative = "greater") and its fallback.
    private static double ExposureAbovePValue(double[] relative, double threshold)
    {
        if (relative.Length == 0)
        {
            return double.NaN;
        }

        // R's t.test stops on an infinite value (its variance is NaN), which only the recycled totals can produce.
        if (!relative.All(double.IsFinite))
        {
            return ProportionBelow(relative, threshold);
        }

        // Constant values: t.test stops ("essentially constant") or divides by a zero standard error. The latter,
        // for zeros only, gives t = ∓∞, or NaN and thus the fallback when the threshold is 0 as well.
        bool allZero = relative.All(x => x == 0.0);
        if (allZero && threshold != 0.0 && relative.Length > 1)
        {
            return threshold > 0.0 ? 1.0 : 0.0;
        }

        double twoSided = allZero ? double.NaN : StatisticsHelper.OneSampleTTestPValue(relative, threshold);
        if (double.IsNaN(twoSided))
        {
            return ProportionBelow(relative, threshold);
        }

        return relative.Average() > threshold ? 0.5 * twoSided : 1.0 - (0.5 * twoSided);
    }

    private static double ProportionBelow(double[] values, double threshold)
        => (double)values.Count(x => x < threshold) / values.Length;

    #endregion
}
