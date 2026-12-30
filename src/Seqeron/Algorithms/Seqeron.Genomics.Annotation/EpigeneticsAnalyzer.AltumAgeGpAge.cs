// AltumAge (de Lima Camillo, Lapierre, Singh 2022, npj Aging 8:1) and GP-age (Varshavsky et al. 2023, Cell Rep Methods 3:100638) — audit R6-A5.4.
// Weights and scaling of AltumAge: the authors' AltumAge model (repository MIT) as shipped with biolearn 0.10.1 (BSD-3); GP-age: the six
// trained GPy models (8,085 - 8,337 training profiles) as shipped with biolearn. Provenance and licences: Data/published_clock_coefficients_r6.LICENSE.md.
// Oracle: the unmodified biolearn 0.10.1 ModelGallery (torch 2.16) for AltumAge and the GPy prediction formula for GP-age (B15.md F236-F237).

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    private const string AltumAgeModelResource = "Seqeron.Genomics.Annotation.Data.altumage_model.pt";
    private const string AltumAgeScalingResource = "Seqeron.Genomics.Annotation.Data.altumage_scaling.csv";
    private const string GpAgeSitesResource = "Seqeron.Genomics.Annotation.Data.gpage_sites.csv";
    private const string GpAgeAlphaResource = "Seqeron.Genomics.Annotation.Data.gpage_alpha.csv.gz";

    #region AltumAge

    private sealed record AltumAgeNetwork(
        string[] Cpgs, float[] Center, float[] Scale, float[][] Weights, float[][] Biases,
        float[][] BnWeight, float[][] BnBias, float[][] BnMean, float[][] BnVariance);

    private static readonly Lazy<AltumAgeNetwork> AltumAgeNet = new(() =>
    {
        var cpgs = new List<string>(20318);
        var center = new List<float>(20318);
        var scale = new List<float>(20318);
        foreach (string line in ReadEmbeddedLines(AltumAgeScalingResource))
        {
            if (line.Length == 0 || line.StartsWith("CpGmarker", StringComparison.Ordinal))
                continue;
            string[] f = line.Split(',');
            cpgs.Add(f[0]);
            center.Add(float.Parse(f[1], CultureInfo.InvariantCulture));
            scale.Add(float.Parse(f[2], CultureInfo.InvariantCulture));
        }

        Dictionary<string, DisorderPredictor.TorchCheckpoint.Tensor> tensors;
        using (var stream = EmbeddedResource.Open(typeof(EpigeneticsAnalyzer), AltumAgeModelResource))
        using (var copy = new MemoryStream())
        {
            stream.CopyTo(copy);
            copy.Position = 0;
            tensors = DisorderPredictor.TorchCheckpoint.Read(copy);
        }

        float[][] Get(string suffix, int count) => Enumerable.Range(1, count).Select(i => tensors[$"{suffix.Replace("#", i.ToString(CultureInfo.InvariantCulture), StringComparison.Ordinal)}"].Data).ToArray();
        return new AltumAgeNetwork(cpgs.ToArray(), center.ToArray(), scale.ToArray(), Get("linear#.weight", 6), Get("linear#.bias", 6),
            Get("bn#.weight", 6), Get("bn#.bias", 6), Get("bn#.running_mean", 6), Get("bn#.running_var", 6));
    });

    /// <summary>The 20,318 CpGs of AltumAge in the order of the model input.</summary>
    public static IReadOnlyList<string> AltumAgeCpGs => AltumAgeNet.Value.Cpgs;

    /// <summary>The training centre (mean β) of every AltumAge CpG: biolearn's <c>altumage_center</c> imputation reference (value of a standardised 0).</summary>
    public static IReadOnlyDictionary<string, double> GetAltumAgeCenters()
    {
        var net = AltumAgeNet.Value;
        var result = new Dictionary<string, double>(net.Cpgs.Length, StringComparer.Ordinal);
        for (int i = 0; i < net.Cpgs.Length; i++)
            result[net.Cpgs[i]] = net.Center[i];
        return result;
    }

    /// <summary>
    /// <b>AltumAge</b> multi-tissue epigenetic age in years (de Lima Camillo et al. 2022): β at the 20,318 CpGs is standardised
    /// <c>(β − center) / (scale + 1e−8)</c>, then six blocks of batch normalisation (inference mode, ε = 0.001), a linear layer (20318 → 32 → 32 → 32 → 32 → 32 → 1) and SELU
    /// (not after the last). Computed in single precision like the PyTorch network; equals biolearn's <c>AltumAgeModel</c> (agreement ≈ 1e−4 years).
    /// </summary>
    /// <remarks>
    /// Missing CpGs: ImputeReferenceMeans (default, as biolearn's gallery) replaces them with the Sesame blood medians; pass
    /// <see cref="GetAltumAgeCenters"/> as <paramref name="referenceMeans"/> for biolearn's <c>altumage_center</c> imputation. Skip is biolearn's
    /// <c>imputation_method = "none"</c>: the model sets missing values to β = 0 before standardising. Throw rejects.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">β-values keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing CpGs.</param>
    /// <param name="referenceMeans">Reference β per CpG for imputation.</param>
    /// <param name="referencePlatform">Array platform selecting the default Sesame reference.</param>
    /// <exception cref="ArgumentException">A CpG is missing and cannot be resolved.</exception>
    public static double CalculateAltumAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        var net = AltumAgeNet.Value;
        var values = CompleteMitoticProfile(methylationAtClockCpGs, net.Cpgs, missingHandling, referenceMeans, referencePlatform);
        var x = new float[net.Cpgs.Length];
        for (int i = 0; i < x.Length; i++)
        {
            float beta = values.TryGetValue(net.Cpgs[i], out double v) ? (float)v : 0f;
            x[i] = (beta - net.Center[i]) / (net.Scale[i] + 1e-8f);
        }

        float[] h = x;
        for (int layer = 0; layer < 6; layer++)
        {
            var normalised = new float[h.Length];
            for (int i = 0; i < h.Length; i++)
                normalised[i] = (h[i] - net.BnMean[layer][i]) / MathF.Sqrt(net.BnVariance[layer][i] + 0.001f) * net.BnWeight[layer][i] + net.BnBias[layer][i];
            int outputs = net.Biases[layer].Length;
            var next = new float[outputs];
            var weights = net.Weights[layer];
            for (int o = 0; o < outputs; o++)
            {
                float sum = net.Biases[layer][o];
                int offset = o * normalised.Length;
                for (int i = 0; i < normalised.Length; i++)
                    sum += weights[offset + i] * normalised[i];
                next[o] = layer < 5 ? Selu(sum) : sum;
            }

            h = next;
        }

        return h[0];
    }

    private static float Selu(float x) => x > 0 ? 1.0507009873554805f * x : 1.0507009873554805f * 1.6732632423543772f * (MathF.Exp(x) - 1f);

    #endregion

    #region GP-age

    /// <summary>The six GP-age models (Varshavsky 2023): number of CpGs of the models "10", "30", "71" and the three further variants "a", "b", "c" of the paper's supplement.</summary>
    public enum GpAgeModel
    {
        /// <summary>10 CpGs.</summary>
        Cpgs10,
        /// <summary>30 CpGs.</summary>
        Cpgs30,
        /// <summary>71 CpGs.</summary>
        Cpgs71,
        /// <summary>Model "a" (18 CpGs).</summary>
        ModelA,
        /// <summary>Model "b" (32 CpGs).</summary>
        ModelB,
        /// <summary>Model "c" (21 CpGs).</summary>
        ModelC,
    }

    private sealed record GpAgeFit(string[] Cpgs, double[][] Training, double[] Alpha, double Variance, double LengthScale, double[] TrainingMeans);

    private static string GpAgeKey(GpAgeModel model) => model switch
    {
        GpAgeModel.Cpgs10 => "10", GpAgeModel.Cpgs30 => "30", GpAgeModel.Cpgs71 => "71",
        GpAgeModel.ModelA => "a", GpAgeModel.ModelB => "b", GpAgeModel.ModelC => "c",
        _ => throw new ArgumentOutOfRangeException(nameof(model), model, "Unknown GP-age model.")
    };

    private static readonly Lazy<IReadOnlyDictionary<string, string[]>> GpAgeSites = new(() =>
    {
        var result = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(GpAgeSitesResource))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            int comma = line.IndexOf(',');
            string key = line[..comma];
            if (!result.TryGetValue(key, out var list)) result[key] = list = [];
            list.Add(line[(comma + 1)..]);
        }

        return result.ToDictionary(kv => kv.Key, kv => kv.Value.ToArray(), StringComparer.Ordinal);
    });

    private static readonly Lazy<IReadOnlyDictionary<string, double[]>> GpAgeAlphas = new(() =>
    {
        var result = new Dictionary<string, List<double>>(StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(GpAgeAlphaResource, gzip: true))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            string[] f = line.Split(',');
            if (!result.TryGetValue(f[0], out var list)) result[f[0]] = list = [];
            list.Add(double.Parse(f[2], CultureInfo.InvariantCulture));
        }

        return result.ToDictionary(kv => kv.Key, kv => kv.Value.ToArray(), StringComparer.Ordinal);
    });

    private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, Lazy<GpAgeFit>> GpAgeFits = new(StringComparer.Ordinal);

    private static GpAgeFit LoadGpAge(string key) => GpAgeFits.GetOrAdd(key, k => new Lazy<GpAgeFit>(() =>
    {
        using var stream = new GZipStream(EmbeddedResource.Open(typeof(EpigeneticsAnalyzer), $"Seqeron.Genomics.Annotation.Data.gpage_model_{k}.json.gz"), CompressionMode.Decompress);
        using var document = JsonDocument.Parse(stream);
        var root = document.RootElement;
        var training = root.GetProperty("X").EnumerateArray().Select(r => r.EnumerateArray().Select(v => v.GetDouble()).ToArray()).ToArray();
        var kernel = root.GetProperty("kernel");
        double variance = kernel.GetProperty("variance")[0].GetDouble(), lengthScale = kernel.GetProperty("lengthscale")[0].GetDouble();
        var cpgs = GpAgeSites.Value[k];
        var alpha = GpAgeAlphas.Value[k];
        if (training.Length != alpha.Length || training[0].Length != cpgs.Length)
            throw new InvalidOperationException($"GP-age model '{k}' resources are inconsistent.");
        var means = Enumerable.Range(0, cpgs.Length).Select(c => NumPyReductions.Mean(training.Select(r => r[c]).ToArray())).ToArray();
        return new GpAgeFit(cpgs, training, alpha, variance, lengthScale, means);
    })).Value;

    /// <summary>The CpGs (columns of the training matrix, in order) of a GP-age model.</summary>
    public static IReadOnlyList<string> GetGpAgeCpGs(GpAgeModel model) => GpAgeSites.Value[GpAgeKey(model)];

    /// <summary>
    /// <b>GP-age</b> (Varshavsky et al. 2023): the posterior mean of a Gaussian process regression of age on the β-values of a few CpGs, as GPy's
    /// <c>GPRegression.predict</c> of the published model: <c>variance · exp(−‖x − xᵢ‖² / (2 l²))</c> against every training profile xᵢ, weighted by
    /// α = (K + (σ² + 10⁻⁸) I)⁻¹ y (precomputed from the published training data and hyper-parameters with the algorithm of GPy's exact Gaussian
    /// inference; <c>tools/review/oracles/B15/otherclocks_r6/gen_altumage_gpage_data.py</c>).
    /// </summary>
    /// <remarks>
    /// Missing CpGs: ImputeReferenceMeans (default, as biolearn's gallery) uses the Sesame blood medians. Skip is biolearn's
    /// <c>imputation_method = "none"</c> path: a missing value takes the training mean of that CpG (at least one CpG must be present). Throw rejects.
    /// </remarks>
    /// <param name="model">The model.</param>
    /// <param name="methylationAtClockCpGs">β-values keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing CpGs.</param>
    /// <param name="referenceMeans">Reference β per CpG for imputation.</param>
    /// <param name="referencePlatform">Array platform selecting the default Sesame reference.</param>
    /// <exception cref="ArgumentException">A CpG is missing and cannot be resolved, or (Skip) none of the model's CpGs is present.</exception>
    public static double CalculateGpAge(
        GpAgeModel model,
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        var fit = LoadGpAge(GpAgeKey(model));
        var values = CompleteMitoticProfile(methylationAtClockCpGs, fit.Cpgs, missingHandling, referenceMeans, referencePlatform);
        if (values.Count == 0)
            throw new ArgumentException($"The data has none of the {fit.Cpgs.Length} CpG sites this model needs.", nameof(methylationAtClockCpGs));
        var x = fit.Cpgs.Select((cpg, i) => values.TryGetValue(cpg, out double v) ? v : fit.TrainingMeans[i]).ToArray();
        double mean = 0;
        double scale = -0.5 / (fit.LengthScale * fit.LengthScale);
        for (int t = 0; t < fit.Training.Length; t++)
        {
            var row = fit.Training[t];
            double r2 = 0;
            for (int c = 0; c < x.Length; c++)
            {
                double d = x[c] - row[c];
                r2 += d * d;
            }

            mean += fit.Variance * Math.Exp(scale * r2) * fit.Alpha[t];
        }

        return mean;
    }

    #endregion
}
