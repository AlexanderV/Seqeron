using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-003 against the executed references: the bootstrap functions of MSA <c>bin/run_NNLS.py</c> with all six
/// <c>--bootstrap_method</c> values (TestData/Oncology/msa_bootstrap_oracle.py) and <c>sig_fit</c> / <c>sig_fit_bootstrap</c>
/// of sigminer 2.4.1 with the methods QP, NNLS, likelihood and lrt, <c>auto_reduce</c> and <c>rel_threshold</c>
/// (sigminer_fits_oracle.R). Exposures are compared relative to the mutation count.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_SignatureRefitOracle_Tests
{
    private const double Tolerance = 1e-9;

    private static StreamReader Open(string name) => new(
        new GZipStream(
            typeof(OncologyAnalyzer_SignatureRefitOracle_Tests).Assembly.GetManifestResourceStream(
                "Seqeron.Genomics.Tests.TestData.Oncology." + name)!,
            CompressionMode.Decompress));

    private static double[] Normalised(IReadOnlyCollection<double> weights)
    {
        double total = weights.Sum();
        return [.. weights.Select(weight => weight / total)];
    }

    private static void AssertClose(IEnumerable<double> actual, IEnumerable<double> expected, double scale, string message)
        => Assert.That(actual.Select(x => x / scale), Is.EqualTo(expected.Select(x => x / scale)).Within(Tolerance), message);

    #region MSA run_NNLS.py --bootstrap_method

    private sealed record MsaCase(
        int N, double[] D, double[][] S, string M, string R, int Seed, JsonElement[] O, double[][] T, double[][] X, double[] C)
    {
        public double[][] Signatures { get; } = [.. S.Select(Normalised)];

        public BootstrapResampling Scheme => M switch
        {
            "poisson" => BootstrapResampling.PoissonWeights,
            "multinomial_weight" => BootstrapResampling.MultinomialWeights,
            "classic" => BootstrapResampling.Channels,
            "bootstrap_residuals" => BootstrapResampling.Residuals,
            "binomial" => BootstrapResampling.Binomial,
            "multinomial" => BootstrapResampling.Multinomial,
            _ => throw new InvalidDataException(M),
        };

        public RandomStream Stream => R switch
        {
            "RandomState" => RandomStream.NumPyRandomState,
            "PCG64" => RandomStream.NumPyPcg64,
            "PCG64DXSM" => RandomStream.NumPyPcg64Dxsm,
            _ => throw new InvalidDataException(R),
        };

        public SignatureSelection? Selection => O[0].GetBoolean()
            ? new SignatureSelection(
                O[1].GetString() switch
                {
                    "removal" => SignatureSelectionStrategy.Removal,
                    "addition" => SignatureSelectionStrategy.Addition,
                    _ => SignatureSelectionStrategy.AddRemove,
                },
                O[2].GetDouble(),
                O[3].GetDouble())
            : null;

        public BootstrapRefit Refit => O[4].GetBoolean()
            ? BootstrapRefit.ScaledNonNegativeLeastSquares
            : BootstrapRefit.NonNegativeLeastSquares;
    }

    private static readonly MsaCase[] MsaCases = LoadMsa();

    private static MsaCase[] LoadMsa()
    {
        using StreamReader reader = Open("msa_bootstrap_oracle.jsonl.gz");
        var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
        return [.. reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(line => JsonSerializer.Deserialize<MsaCase>(line, options)!)];
    }

    private static IEnumerable<TestCaseData> MsaGroups => MsaCases
        .GroupBy(c => (c.Scheme, c.Stream))
        .Select(group => new TestCaseData(group.Key.Scheme, group.Key.Stream));

    // The resampled tables themselves: equal to the last bit, except for the residual scheme, which starts from a fit.
    [TestCaseSource(nameof(MsaGroups))]
    public void Resamples_EqualMsa(BootstrapResampling scheme, RandomStream stream)
    {
        Assert.Multiple(() =>
        {
            foreach (MsaCase c in MsaCases.Where(c => c.Scheme == scheme && c.Stream == stream))
            {
                if (scheme != BootstrapResampling.Residuals)
                {
                    Assert.That(ResampleCatalogs(c.D, 3, c.Seed, scheme, stream), Is.EqualTo(c.T), $"case {c.N}");
                    continue;
                }

                SelectedSignatureFit? selected = c.Selection is { } selection
                    ? OptimiseSignatureSet(c.D, c.Signatures, selection)
                    : null;
                IReadOnlyList<double> weights = selected?.Exposures ?? FitSignatures(c.D, c.Signatures).Exposures;
                IReadOnlyList<IReadOnlyList<double>> resamples = ResampleResiduals(
                    c.D, ReconstructCatalog(c.Signatures, weights), 3, c.Seed, stream);
                for (int b = 0; b < 3; b++)
                {
                    AssertClose(resamples[b], c.T[b], 1.0 + c.D.Max(), $"case {c.N}, replicate {b}");
                }
            }
        });
    }

    // The whole chain: resample, --optimise_signatures, NNLS, --normalise_mutations.
    [TestCaseSource(nameof(MsaGroups))]
    public void BootstrapExposureReplicates_EqualMsa(BootstrapResampling scheme, RandomStream stream)
    {
        Assert.Multiple(() =>
        {
            foreach (MsaCase c in MsaCases.Where(c => c.Scheme == scheme && c.Stream == stream))
            {
                SignatureExposureBootstrap bootstrap = BootstrapExposureReplicates(
                    c.D, c.Signatures, 3, c.Seed, scheme, stream, c.Selection, c.Refit);

                AssertClose(bootstrap.PointEstimate, c.C, 1.0 + c.C.Sum(), $"case {c.N}, observed catalog");
                for (int b = 0; b < 3; b++)
                {
                    AssertClose(bootstrap.Exposures.Select(row => row[b]), c.X[b], 1.0 + c.X[b].Sum(), $"case {c.N}, replicate {b}");
                }
            }
        });
    }

    [Test]
    public void MsaOracle_CoversSchemesStreamsAndOptions()
    {
        MsaCase[] residuals = [.. MsaCases.Where(c => c.Scheme == BootstrapResampling.Residuals)];

        Assert.Multiple(() =>
        {
            Assert.That(MsaCases, Has.Length.EqualTo(240));
            Assert.That(MsaCases.GroupBy(c => (c.Scheme, c.Stream)).Select(g => g.Count()), Has.Exactly(18).AtLeast(10));
            Assert.That(residuals.Count(c => c.T.Any(t => t.Contains(0.0))), Is.AtLeast(10), "negative counts set to 0");
            Assert.That(residuals.Count(c => c.Selection is not null), Is.AtLeast(10));
            Assert.That(residuals.Count(c => c.Refit == BootstrapRefit.ScaledNonNegativeLeastSquares), Is.AtLeast(5));
            Assert.That(MsaCases.Count(c => c.D.All(count => count == 0.0)), Is.AtLeast(3));
            Assert.That(MsaCases.Count(c => c.D.Any(count => count != Math.Floor(count))), Is.AtLeast(50));
            Assert.That(MsaCases.Count(c => c.D.Length == 1), Is.AtLeast(2));
        });
    }

    #endregion

    #region The same schemes with System.Random

    private static readonly double[] Counts = [0.5, 0, 7, 31, 2, 118, 44, 9];

    [Test]
    public void ResampleCatalogs_PoissonWeights_MultipliesEveryChannelByItsOwnWeight()
    {
        double[][] resamples = [.. ResampleCatalogs(Counts, 20_000, 5, BootstrapResampling.PoissonWeights).Select(r => r.ToArray())];
        double[] weights = [.. resamples.SelectMany(r => r.Zip(Counts).Where(pair => pair.Second > 0).Select(pair => pair.First / pair.Second))];

        Assert.Multiple(() =>
        {
            Assert.That(weights.Select(weight => Math.Abs(weight - Math.Round(weight))), Is.All.LessThan(1e-12));
            // Poisson(1): mean 1, variance 1, P(0) = 1/e; 140 000 weights, limits of about 5 standard errors.
            Assert.That(weights.Average(), Is.EqualTo(1.0).Within(0.014));
            Assert.That(weights.Select(weight => (weight - 1.0) * (weight - 1.0)).Average(), Is.EqualTo(1.0).Within(0.025));
            Assert.That(weights.Count(weight => weight == 0.0) / (double)weights.Length, Is.EqualTo(Math.Exp(-1)).Within(0.007));
            Assert.That(resamples.Select(r => r[1]), Is.All.Zero);
        });
    }

    // Both schemes put a count of a random channel into every channel: mean of the catalog, all counts equally often.
    [TestCase(BootstrapResampling.MultinomialWeights)]
    [TestCase(BootstrapResampling.Channels)]
    public void ResampleCatalogs_ChannelSchemes_DrawEveryCountEquallyOftenInEveryChannel(BootstrapResampling scheme)
    {
        const int replicates = 20_000;
        IReadOnlyList<IReadOnlyList<double>> resamples = ResampleCatalogs(Counts, replicates, 5, scheme);

        Assert.Multiple(() =>
        {
            for (int k = 0; k < Counts.Length; k++)
            {
                double[] drawn = [.. resamples.Select(r => r[k])];
                foreach (double count in Counts)
                {
                    // 5 standard errors of a proportion of 1/8
                    Assert.That(drawn.Count(x => x == count) / (double)replicates, Is.EqualTo(0.125).Within(0.012), $"channel {k}, count {count}");
                }
            }
        });
    }

    [Test]
    public void ResampleResiduals_AddsAResidualOfTheFitToEveryChannel()
    {
        double[] fitted = [1, 2, 3, 40, 5, 100, 40, 20];
        double[] residuals = [.. Counts.Zip(fitted, (count, fit) => count - fit)];
        IReadOnlyList<IReadOnlyList<double>> resamples = ResampleResiduals(Counts, fitted, 2_000, 5);

        Assert.Multiple(() =>
        {
            for (int k = 0; k < Counts.Length; k++)
            {
                double[] possible = [.. residuals.Select(residual => Math.Max(0.0, fitted[k] + residual)).Distinct().Order()];
                Assert.That(resamples.Select(r => r[k]).Distinct().Order(), Is.EqualTo(possible), $"channel {k}");
            }
        });
    }

    [Test]
    public void ResampleResiduals_PerfectFit_ReturnsTheCatalog()
        => Assert.That(ResampleResiduals(Counts, Counts, 4, 5), Is.All.EqualTo(Counts));

    // sigminer has no residual bootstrap: with its fits the residuals are those of the fit that is bootstrapped.
    [TestCase(BootstrapRefit.SumConstrainedLeastSquares)]
    [TestCase(BootstrapRefit.LikelihoodStepwise)]
    public void BootstrapExposureReplicates_Residuals_StartFromTheChosenFit(BootstrapRefit refit)
    {
        double[][] signatures = [[.4, .1, .1, .1, .1, .1, .05, .05], [.05, .05, .1, .1, .1, .4, .1, .1]];
        double[] fitted = [.. ReconstructCatalog(signatures, RefitExposures(Counts, signatures, refit))];
        IReadOnlyList<IReadOnlyList<double>> resamples = ResampleResiduals(Counts, fitted, 5, 9);
        SignatureExposureBootstrap bootstrap = BootstrapExposureReplicates(
            Counts, signatures, 5, 9, BootstrapResampling.Residuals, refit: refit);

        Assert.Multiple(() =>
        {
            for (int b = 0; b < 5; b++)
            {
                Assert.That(bootstrap.Exposures.Select(row => row[b]), Is.EqualTo(RefitExposures(resamples[b], signatures, refit)));
            }
        });
    }

    [Test]
    public void Resampling_InvalidInput_Throws()
    {
        double[][] signatures = [[.5, .5]];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ResampleCatalogs(Counts, 1, 1, BootstrapResampling.Residuals));
            Assert.Throws<ArgumentException>(() => ResampleResiduals(Counts, [1, 2]));
            Assert.Throws<ArgumentException>(() => ResampleResiduals([1, 2], [1, double.NaN]));
            Assert.Throws<ArgumentException>(() => ResampleResiduals([1, -2], [1, 2]));
            Assert.Throws<ArgumentNullException>(() => ResampleResiduals(null!, [1]));
            Assert.Throws<ArgumentNullException>(() => ResampleResiduals([1], null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResampleResiduals([1, 2], [1, 2], 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResampleCatalogs(Counts, 1, 1, (BootstrapResampling)7));
            Assert.Throws<ArgumentException>(
                () => BootstrapExposureReplicates(new double[] { 1, -1 }, signatures, 1, resampling: BootstrapResampling.Residuals));
        });
    }

    #endregion

    #region sigminer sig_fit and sig_fit_bootstrap

    private sealed record SigminerCase(int Number, double[][] Signatures, double[] Catalog, List<string[]> Lines);

    private static readonly SigminerCase[] SigminerCases = LoadSigminer();

    private static double Number(string text)
        => text is "NA" or "NaN" ? double.NaN : double.Parse(text, CultureInfo.InvariantCulture);

    private static double[] Vector(string text) => [.. text.Split(',').Select(Number)];

    private static double[][] LoadCosmic()
    {
        using Stream raw = typeof(OncologyAnalyzer_SignatureRefitOracle_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Cosmic.COSMIC_v3.4_SBS_GRCh37.txt")!;
        using var reader = new StreamReader(raw);
        double[][] rows = [.. reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(1)
            .Select(line => line.TrimEnd('\r').Split('\t').Skip(1).Select(Number).ToArray())];
        return [.. Enumerable.Range(0, rows[0].Length).Select(j => rows.Select(row => row[j]).ToArray())];
    }

    private static SigminerCase[] LoadSigminer()
    {
        double[][] cosmic = LoadCosmic();
        var cases = new List<SigminerCase>();
        using StreamReader reader = Open("sigminer_fits_oracle.txt.gz");
        string[] header = [];
        while (reader.ReadLine() is { } line)
        {
            string[] fields = line.Split('\t');
            switch (fields[0])
            {
                case "CASE":
                    header = fields;
                    break;
                case "D":
                    double[][] signatures = header[2][0] == 'C'
                        ? [.. Vector(header[2][1..]).Select(column => cosmic[(int)column - 1])]
                        : [.. header[2][1..].Split(';').Select(Vector)];
                    cases.Add(new SigminerCase(
                        int.Parse(header[1], CultureInfo.InvariantCulture), [.. signatures.Select(Normalised)], Vector(fields[1]), []));
                    break;
                case "EXACT":
                    // Leaving out a signature without weight costs nothing. sigminer compares such costs with their rounding
                    // noise of 1e-13; where that decides the result, the line of sigminer without the noise counts.
                    cases[^1].Lines[^1][0] = "NOISE";
                    fields[0] = "FIT";
                    cases[^1].Lines.Add(fields);
                    break;
                default:
                    cases[^1].Lines.Add(fields);
                    break;
            }
        }

        return [.. cases];
    }

    private static IEnumerable<(SigminerCase Case, string[] Fields)> SigminerLines(string kind, string? method = null)
        => SigminerCases.SelectMany(c => c.Lines.Where(f => f[0] == kind && (method is null || f[1] == method)).Select(f => (c, f)));

    private static BootstrapRefit Method(string name) => name switch
    {
        "QP" => BootstrapRefit.SumConstrainedLeastSquares,
        "NNLS" => BootstrapRefit.ScaledNonNegativeLeastSquares,
        "likelihood" => BootstrapRefit.LikelihoodStepwise,
        "lrt" => BootstrapRefit.LikelihoodRatioMinimalSet,
        _ => throw new InvalidDataException(name),
    };

    [TestCase("QP")]
    [TestCase("NNLS")]
    [TestCase("likelihood")]
    [TestCase("lrt")]
    public void RefitExposures_EqualSigminerSigFit(string method)
    {
        Assert.Multiple(() =>
        {
            foreach ((SigminerCase c, string[] f) in SigminerLines("FIT", method))
            {
                var options = new SigminerFitOptions(Number(f[3]), f[2] == "1", Number(f[4]), Number(f[5]), Number(f[6]));
                IReadOnlyList<double> exposures = RefitExposures(c.Catalog, c.Signatures, Method(method), options);
                if (f[8] == "stop")
                {
                    Assert.That(exposures, Is.All.Zero, $"case {c.Number}: catalog and signatures share no channel");
                }
                else
                {
                    AssertClose(exposures, Vector(f[8]), c.Catalog.Sum(), $"case {c.Number}: {string.Join(' ', f[1..8])}");
                }
            }
        });
    }

    [TestCase("QP")]
    [TestCase("NNLS")]
    [TestCase("likelihood")]
    [TestCase("lrt")]
    public void RefitResamples_EqualSigminerSigFitBootstrap(string method)
    {
        Assert.Multiple(() =>
        {
            foreach ((SigminerCase c, string[] f) in SigminerLines("BOOT", method))
            {
                double[][] resamples = [.. f[4].Split(';').Select(Vector)];
                double[][] expected = [.. f[5].Split(';').Select(Vector)];
                SignatureExposureBootstrap bootstrap = RefitResamples(
                    c.Catalog, resamples, c.Signatures, null, Method(method), new SigminerFitOptions(Number(f[3]), f[2] == "1"));

                double burden = c.Catalog.Sum();
                for (int b = 0; b < resamples.Length; b++)
                {
                    AssertClose(bootstrap.Exposures.Select(row => row[b]), expected[b], burden, $"case {c.Number}, replicate {b}");
                }

                AssertClose(bootstrap.Errors, Vector(f[6]), burden, $"case {c.Number}, errors");
                bool[] defined = [.. Vector(f[7]).Select(cosine => !double.IsNaN(cosine))];
                AssertClose(
                    bootstrap.Cosines.Where((_, b) => defined[b]), Vector(f[7]).Where((_, b) => defined[b]), 1.0, $"case {c.Number}, cosines");
            }
        });
    }

    // Shares of 0.495 and 0.505 (QP: 0.4955 and 0.5045): only the last threshold, 0.501, drops the first signature. sigminer with
    // the limits 2 and -0.9 takes 51 steps and returns the exposures 0 and 1100.
    [TestCase(BootstrapRefit.SumConstrainedLeastSquares)]
    [TestCase(BootstrapRefit.NonNegativeLeastSquares)]
    public void ReducedWeights_LastThreshold_IsHalf(BootstrapRefit refit)
    {
        IReadOnlyList<double> weights = ReducedWeights([495, 505, 100], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], refit, 2.0, -0.9);

        AssertClose(Normalised([.. weights]), [0.0, 1.0], 1.0, refit.ToString());
    }

    // The limits of sigminer (0.95 and 0.01) end the search with its first step in all cases; the oracle runs the same code
    // with other limits, so that the further steps are compared as well.
    [Test]
    public void ReducedWeights_WithOtherLimits_EqualSigminerAutoReduce()
    {
        Assert.Multiple(() =>
        {
            foreach ((SigminerCase c, string[] f) in SigminerLines("LOOP").Where(line => line.Fields[4] != "stop"))
            {
                IReadOnlyList<double> weights = ReducedWeights(c.Catalog, c.Signatures, Method(f[1]), 2.0, Number(f[2]));

                AssertClose(Normalised(weights.ToArray()), Normalised(Vector(f[4])), 1.0, $"case {c.Number}: {string.Join(' ', f[1..4])}");
            }
        });
    }

    [Test]
    public void SigminerOracle_CoversTheBranches()
    {
        int Reductions(string method) => SigminerLines("FIT", method).Count(line => line.Fields[7] != "0");
        int[] kept = [.. SigminerLines("FIT", "lrt").Select(line => Vector(line.Fields[8]).Count(x => x > 0.0))];

        Assert.Multiple(() =>
        {
            Assert.That(SigminerCases, Has.Length.EqualTo(208));
            Assert.That(SigminerLines("NOISE").Count(), Is.EqualTo(4), "sets decided by the order of signatures without weight");
            Assert.That(new[] { "QP", "NNLS", "likelihood", "lrt" }.Select(m => SigminerLines("BOOT", m).Count()), Is.All.AtLeast(20));
            Assert.That(new[] { Reductions("QP"), Reductions("NNLS") }, Is.All.AtLeast(50));
            Assert.That(SigminerLines("LOOP").Select(line => (int)Number(line.Fields[3])).Distinct().Count(), Is.AtLeast(8));
            Assert.That(kept.Count(count => count == 0), Is.AtLeast(5), "no signature is present");
            Assert.That(kept.Count(count => count > 12), Is.AtLeast(3), "too many signatures to try all subsets");
            Assert.That(SigminerLines("FIT", "likelihood").Count(line => Number(line.Fields[4]) < Number(line.Fields[5])), Is.AtLeast(40));
        });
    }

    #endregion

    #region Options

    private static readonly double[][] ThreeSignatures =
    [
        [.05, .4, .1, .05, .2, .05, .1, .05],
        [.02, .03, .1, .05, .1, .1, .5, .1],
        [.3, .05, .05, .3, .05, .1, .05, .1],
    ];

    private static readonly double[] Catalog = [30, 95, 60, 38, 71, 42, 160, 37];

    // MSA weights and the threshold of sigminer: the share is that of the fitted weights, the others stay as they are.
    [Test]
    public void RelativeThreshold_WithUnscaledWeights_DropsBySharesOfTheFit()
    {
        IReadOnlyList<double> all = RefitExposures(Catalog, ThreeSignatures, BootstrapRefit.NonNegativeLeastSquares);
        double smallest = all[2] / all.Sum();

        Assert.Multiple(() =>
        {
            Assert.That(all, Is.EqualTo(FitSignatures(Catalog, ThreeSignatures).Exposures));
            Assert.That(
                RefitExposures(Catalog, ThreeSignatures, BootstrapRefit.NonNegativeLeastSquares, new(RelativeThreshold: smallest)),
                Is.EqualTo(new[] { all[0], all[1], 0.0 }), "expo <= rel_threshold");
            Assert.That(
                RefitExposures(Catalog, ThreeSignatures, BootstrapRefit.NonNegativeLeastSquares, new(RelativeThreshold: Math.BitDecrement(smallest))),
                Is.EqualTo(all));
            Assert.That(RefitExposures(Catalog, ThreeSignatures, fitOptions: new(RelativeThreshold: 1.0)), Is.All.Zero);
        });
    }

    [Test]
    public void BootstrapExposureReplicates_AppliesTheOptionsToEveryReplicate()
    {
        var options = new SigminerFitOptions(RelativeThreshold: 0.2);
        IReadOnlyList<IReadOnlyList<double>> resamples = ResampleCatalogs(Catalog, 4, 11);
        SignatureExposureBootstrap bootstrap = BootstrapExposureReplicates(
            Catalog, ThreeSignatures, 4, 11, refit: BootstrapRefit.SumConstrainedLeastSquares, fitOptions: options);
        int[] integral = [.. Catalog.Select(count => (int)count)];

        Assert.Multiple(() =>
        {
            Assert.That(bootstrap.PointEstimate[2], Is.Zero);
            Assert.That(bootstrap.Exposures[2], Is.All.Zero);
            for (int b = 0; b < 4; b++)
            {
                Assert.That(bootstrap.Exposures.Select(row => row[b]),
                    Is.EqualTo(RefitExposures(resamples[b], ThreeSignatures, fitOptions: options)));
            }

            Assert.That(
                BootstrapExposureReplicates(
                    integral, ThreeSignatures, 4, 11, refit: BootstrapRefit.SumConstrainedLeastSquares, fitOptions: options).Exposures,
                Is.EqualTo(bootstrap.Exposures));
        });
    }

    // quadprog stops at linearly dependent signatures, so sigminer cannot weigh such sets. Here the stepwise search drops one
    // of two equal signatures; the presence tests of "lrt" find neither, because each test keeps the other one.
    [Test]
    public void LikelihoodFits_EqualSignatures_KeepOneOrNone()
    {
        double[][] twice = [ThreeSignatures[0], ThreeSignatures[1], ThreeSignatures[1]];
        IReadOnlyList<double> single = RefitExposures(Catalog, ThreeSignatures[..2]);
        IReadOnlyList<double> stepwise = RefitExposures(Catalog, twice, BootstrapRefit.LikelihoodStepwise);

        Assert.Multiple(() =>
        {
            Assert.That(stepwise, Is.EqualTo(new[] { single[0], 0.0, single[1] }).Within(1e-9));
            Assert.That(RefitExposures(Catalog, twice, BootstrapRefit.LikelihoodRatioMinimalSet),
                Is.EqualTo(new[] { Catalog.Sum(), 0.0, 0.0 }).Within(1e-9));
        });
    }

    [Test]
    public void RefitExposures_EmptyCatalog_IsZero()
        => Assert.That(
            Enum.GetValues<BootstrapRefit>().SelectMany(refit => RefitExposures(new double[8], ThreeSignatures, refit)), Is.All.Zero);

    [Test]
    public void RefitExposures_InvalidInput_Throws()
    {
        void Refused<T>(BootstrapRefit refit, SigminerFitOptions options)
            where T : Exception
            => Assert.Throws<T>(() => RefitExposures(Catalog, ThreeSignatures, refit, options), $"{refit}, {options}");

        const BootstrapRefit qp = BootstrapRefit.SumConstrainedLeastSquares;
        Assert.Multiple(() =>
        {
            foreach (double value in new[] { -0.1, 1.1, double.NaN })
            {
                Refused<ArgumentOutOfRangeException>(qp, new(RelativeThreshold: value));
                Refused<ArgumentOutOfRangeException>(BootstrapRefit.LikelihoodRatioMinimalSet, new(Significance: value));
            }

            Refused<ArgumentOutOfRangeException>(BootstrapRefit.LikelihoodStepwise, new(LikelihoodToAdd: double.NaN));
            Refused<ArgumentOutOfRangeException>(BootstrapRefit.LikelihoodStepwise, new(LikelihoodToKeep: double.NaN));

            // sigminer: "Method 'likelihood' does not support 'auto_reduce'", the same for "lrt"
            Refused<ArgumentException>(BootstrapRefit.LikelihoodStepwise, new(AutoReduce: true));
            Refused<ArgumentException>(BootstrapRefit.LikelihoodRatioMinimalSet, new(AutoReduce: true));
            Assert.Throws<ArgumentException>(
                () => BootstrapExposureReplicates(Catalog, ThreeSignatures, 1, refit: BootstrapRefit.LikelihoodStepwise, fitOptions: new(AutoReduce: true)));

            Assert.Throws<ArgumentException>(() => RefitExposures([1, 2], ThreeSignatures));
            Assert.Throws<ArgumentException>(() => RefitExposures([1, -2, 0, 0, 0, 0, 0, 0], ThreeSignatures));
            Assert.Throws<ArgumentException>(() => RefitExposures(Catalog, [[.1, .1, .1, .1, .1, .1, .1, double.NaN]]));
            Assert.Throws<ArgumentOutOfRangeException>(() => RefitExposures(Catalog, ThreeSignatures, (BootstrapRefit)5));
            Assert.Throws<ArgumentNullException>(() => RefitExposures(null!, ThreeSignatures));
            Assert.Throws<ArgumentNullException>(() => RefitExposures(Catalog, null!));
        });
    }

    #endregion
}
