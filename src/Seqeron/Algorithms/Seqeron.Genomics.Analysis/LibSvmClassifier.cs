using System.Globalization;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Prediction side of a two-class LIBSVM C-SVC with the RBF kernel and Platt probabilities, as LIBSVM 3.x computes it
/// (<c>svm_predict_values</c>, <c>sigmoid_predict</c>, <c>multiclass_probability</c>, <c>svm_predict_probability</c>), so that the
/// probabilities of a model trained elsewhere (EFoldMine's scikit-learn SVC, DISOPRED3's protein-binding model) are the library's.
/// Training is not part of it.
/// <para>
/// The two-class probability is NOT the plain Platt sigmoid: LIBSVM refines the pair <c>(r01, r10)</c> with the iterative
/// <c>multiclass_probability</c> (stopping tolerance 0.005 / k), which moves a probability by up to about 2e-4 from the sigmoid
/// (scikit-learn <c>SVC(probability=True).predict_proba</c> inherits it; the first draft of EFoldMine with the plain sigmoid differed by that much).
/// </para>
/// Source: LIBSVM <c>svm.cpp</c> (https://www.csie.ntu.edu.tw/~cjlin/libsvm/, 3-clause BSD licence, Copyright (c) 2000-2023 Chih-Chung Chang and
/// Chih-Jen Lin; the code of the DISOPRED3 distribution is LIBSVM 3.17).
/// </summary>
internal sealed class LibSvmClassifier
{
    private const double MinProbability = 1e-7;

    private readonly double[][] _supportVectors;
    private readonly double[] _coefficients;

    /// <summary>The RBF width.</summary>
    internal double Gamma { get; }

    /// <summary>LIBSVM <c>rho</c>: the decision value is Σ coef·K − rho.</summary>
    internal double Rho { get; }

    /// <summary>Platt A and B.</summary>
    internal double ProbA { get; }

    /// <summary>Platt A and B.</summary>
    internal double ProbB { get; }

    /// <summary>The class labels in model order (the order of the probabilities).</summary>
    internal int[] Labels { get; }

    internal int SupportVectorCount => _coefficients.Length;

    internal LibSvmClassifier(double gamma, double rho, double probA, double probB, int[] labels, double[] coefficients, double[][] supportVectors)
    {
        if (labels.Length != 2) throw new ArgumentException("Only two-class models are supported.", nameof(labels));
        if (coefficients.Length != supportVectors.Length) throw new ArgumentException("One coefficient per support vector.", nameof(coefficients));
        Gamma = gamma;
        Rho = rho;
        ProbA = probA;
        ProbB = probB;
        Labels = labels;
        _coefficients = coefficients;
        _supportVectors = supportVectors;
    }

    /// <summary>
    /// <c>svm_predict_values</c> of a two-class model: Σ coef<sub>i</sub>·exp(−γ‖x − sv<sub>i</sub>‖²) − rho, the terms added in support-vector order and the
    /// squared distance in ascending index order (a missing component is zero, as in the sparse <c>k_function</c>).
    /// </summary>
    internal double DecisionValue(ReadOnlySpan<double> x)
    {
        double sum = 0;
        for (int i = 0; i < _coefficients.Length; i++)
            sum += _coefficients[i] * RbfKernel(x, _supportVectors[i]);
        return sum - Rho;
    }

    private double RbfKernel(ReadOnlySpan<double> x, double[] y)
    {
        double sum = 0;
        int common = Math.Min(x.Length, y.Length);
        for (int k = 0; k < common; k++)
        {
            double d = x[k] - y[k];
            sum += d * d;
        }
        for (int k = common; k < x.Length; k++) sum += x[k] * x[k];
        for (int k = common; k < y.Length; k++) sum += y[k] * y[k];
        return Math.Exp(-Gamma * sum);
    }

    /// <summary><c>svm_predict_probability</c>: the probabilities of the two labels, in the order of <see cref="Labels"/>.</summary>
    internal double[] Probabilities(ReadOnlySpan<double> x)
    {
        double decision = DecisionValue(x);
        double r01 = Math.Min(Math.Max(SigmoidPredict(decision, ProbA, ProbB), MinProbability), 1 - MinProbability);
        double[,] r = { { 0, r01 }, { 1 - r01, 0 } };
        return MulticlassProbability(2, r);
    }

    private static double SigmoidPredict(double decisionValue, double a, double b)
    {
        double fApB = decisionValue * a + b;
        // 1-p used later; avoid catastrophic cancellation (LIBSVM comment).
        return fApB >= 0 ? Math.Exp(-fApB) / (1.0 + Math.Exp(-fApB)) : 1.0 / (1 + Math.Exp(fApB));
    }

    // Wu, Lin, Weng (2004) "Probability estimates for multi-class classification by pairwise coupling", method 2, as svm.cpp implements it.
    private static double[] MulticlassProbability(int k, double[,] r)
    {
        int maxIter = Math.Max(100, k);
        double eps = 0.005 / k;
        var q = new double[k, k];
        var qp = new double[k];
        var p = new double[k];
        for (int t = 0; t < k; t++)
        {
            p[t] = 1.0 / k;
            q[t, t] = 0;
            for (int j = 0; j < t; j++)
            {
                q[t, t] += r[j, t] * r[j, t];
                q[t, j] = q[j, t];
            }
            for (int j = t + 1; j < k; j++)
            {
                q[t, t] += r[j, t] * r[j, t];
                q[t, j] = -r[j, t] * r[t, j];
            }
        }
        for (int iter = 0; iter < maxIter; iter++)
        {
            // stopping condition, recalculate Qp, pQp for numerical accuracy
            double pQp = 0;
            for (int t = 0; t < k; t++)
            {
                qp[t] = 0;
                for (int j = 0; j < k; j++) qp[t] += q[t, j] * p[j];
                pQp += p[t] * qp[t];
            }
            double maxError = 0;
            for (int t = 0; t < k; t++)
            {
                double error = Math.Abs(qp[t] - pQp);
                if (error > maxError) maxError = error;
            }
            if (maxError < eps) break;

            for (int t = 0; t < k; t++)
            {
                double diff = (-qp[t] + pQp) / q[t, t];
                p[t] += diff;
                pQp = (pQp + diff * (diff * q[t, t] + 2 * qp[t])) / (1 + diff) / (1 + diff);
                for (int j = 0; j < k; j++)
                {
                    qp[j] = (qp[j] + diff * q[t, j]) / (1 + diff);
                    p[j] /= 1 + diff;
                }
            }
        }
        return p;
    }

    /// <summary>
    /// Reads a LIBSVM model file (<c>svm-train -b 1 -t 2</c>: <c>svm_type c_svc</c>, <c>kernel_type rbf</c>, two classes, <c>probA</c> / <c>probB</c>, sparse
    /// <c>SV</c> block). Support vectors are stored dense (a missing index is zero).
    /// </summary>
    /// <exception cref="FormatException">The model is not a two-class RBF C-SVC with probability estimates, or a line is malformed.</exception>
    internal static LibSvmClassifier Parse(TextReader reader, string origin)
    {
        var header = new Dictionary<string, string[]>(StringComparer.Ordinal);
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            line = line.Trim();
            if (line.Length == 0) continue;
            if (line == "SV") break;
            var parts = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            header[parts[0]] = parts[1..];
        }
        if (line == null) throw new FormatException($"'{origin}': no SV block.");
        string Need(string key, int count = 1) =>
            header.TryGetValue(key, out var v) && v.Length >= count ? v[0] : throw new FormatException($"'{origin}': missing '{key}'.");
        double Number(string key) => double.Parse(Need(key), NumberStyles.Float, CultureInfo.InvariantCulture);

        if (Need("svm_type") != "c_svc") throw new FormatException($"'{origin}': svm_type must be c_svc.");
        if (Need("kernel_type") != "rbf") throw new FormatException($"'{origin}': kernel_type must be rbf.");
        if (Need("nr_class") != "2") throw new FormatException($"'{origin}': only two-class models are supported.");
        if (!header.TryGetValue("probA", out var probA) || !header.TryGetValue("probB", out var probB))
            throw new FormatException($"'{origin}': the model has no probability estimates (probA / probB).");
        Need("label", 2);
        var labels = header["label"].Select(x => int.Parse(x, CultureInfo.InvariantCulture)).ToArray();
        if (labels.Length != 2) throw new FormatException($"'{origin}': two labels expected.");

        var coefficients = new List<double>();
        var vectors = new List<List<(int Index, double Value)>>();
        int maxIndex = 0;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Trim().Length == 0) continue;
            var tokens = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            coefficients.Add(double.Parse(tokens[0], NumberStyles.Float, CultureInfo.InvariantCulture));
            var nodes = new List<(int, double)>(tokens.Length - 1);
            for (int i = 1; i < tokens.Length; i++)
            {
                int colon = tokens[i].IndexOf(':');
                if (colon <= 0) throw new FormatException($"'{origin}': bad support-vector node '{tokens[i]}'.");
                int index = int.Parse(tokens[i].AsSpan(0, colon), NumberStyles.Integer, CultureInfo.InvariantCulture);
                if (index < 1) throw new FormatException($"'{origin}': support-vector indices start at 1.");
                nodes.Add((index, double.Parse(tokens[i].AsSpan(colon + 1), NumberStyles.Float, CultureInfo.InvariantCulture)));
                if (index > maxIndex) maxIndex = index;
            }
            vectors.Add(nodes);
        }
        if (!int.TryParse(Need("total_sv"), NumberStyles.Integer, CultureInfo.InvariantCulture, out int total) || total != coefficients.Count)
            throw new FormatException($"'{origin}': total_sv does not match the number of support vectors ({coefficients.Count}).");
        var dense = new double[vectors.Count][];
        for (int s = 0; s < dense.Length; s++)
        {
            dense[s] = new double[maxIndex];
            foreach (var (index, value) in vectors[s]) dense[s][index - 1] = value;
        }
        return new LibSvmClassifier(Number("gamma"), Number("rho"), double.Parse(probA[0], NumberStyles.Float, CultureInfo.InvariantCulture),
            double.Parse(probB[0], NumberStyles.Float, CultureInfo.InvariantCulture), labels, coefficients.ToArray(), dense);
    }
}
