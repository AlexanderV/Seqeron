// EPIGEN-AGE-001 — cohort impute.knn (Bioconductor `impute` 1.76.0) and the multi-sample path of Horvath's StepwiseAnalysis.R.
// Evidence: docs/Evidence/EPIGEN-AGE-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-AGE-001.md
//
// Oracle (executed): R 4.3.3 with `impute` 1.76.0 built from the Bioconductor 3.18 source tarball (R/allknnimp.R +
// src/knnimpute.f) and CRAN RPMM 1.25 running the UNMODIFIED NORMALIZATION.R and StepwiseAnalysis.R of
// aldringsvitenskap/epigeneticclock (only printFlush / incProgress defined as no-ops).
//   * TestData/Epigenetics/impute_knn_oracle.tsv: 9 matrices (set.seed + runif/rbeta/rnorm, 4 decimals) and
//     impute.knn(...)$data at 17 significant digits: plain kNN, rows over rowmax (3 omitted; exactly 1 omitted), a value with
//     no neighbour, the > maxp two-means branch (single split, small block <= k, nested), ties of equal rows.
//   * cohort: 4 samples x 21,368 probes, β_{i,s} = clip(0.06 + 0.86 g_i + 0.02 (s-1)(g_i - 0.5) + 0.01 (s-1)
//     + 0.08 (((7919 i + 104729 s) mod 1009)/1009 - 0.5), 0.005, 0.995) (g = goldstandard2, i, s 1-based); sample s misses
//     every (90 + 3s)-th probe from position s (~ 220 each), sample 2 also misses cg01027739, cg14658362, cg01262913.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;

[TestFixture]
[Category("EPIGEN-AGE-001")]
public class EpigeneticsAnalyzer_ImputeKnn_Tests
{
    private sealed record Case(string Name, int K, double RowMax, double ColMax, int MaxP, int Seed, double[,] Input, double[,] Expected);

    private static double Parse(string s) => s == "NA" ? double.NaN : double.Parse(s, CultureInfo.InvariantCulture);

    private static List<Case> Cases()
    {
        using var stream = typeof(EpigeneticsAnalyzer_ImputeKnn_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.impute_knn_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var cases = new List<Case>();
        string[]? head = null;
        List<double[]> input = new(), output = new();
        void Flush()
        {
            if (head is null) return;
            int p = int.Parse(head[7]), n = int.Parse(head[8]);
            var a = new double[p, n];
            var b = new double[p, n];
            for (int i = 0; i < p; i++)
                for (int j = 0; j < n; j++) { a[i, j] = input[i][j]; b[i, j] = output[i][j]; }
            cases.Add(new Case(head[1], int.Parse(head[2]), Parse(head[3]), Parse(head[4]), int.Parse(head[5]), int.Parse(head[6]), a, b));
        }

        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            if (f[0] == "#case") { Flush(); head = f; input = new(); output = new(); }
            else if (f[0] == "in") input.Add(f[2].Split(',').Select(Parse).ToArray());
            else if (f[0] == "out") output.Add(f[2].Split(',').Select(Parse).ToArray());
        }

        Flush();
        return cases;
    }

    private static IEnumerable<string> CaseNames() => Cases().Select(c => c.Name);

    [TestCaseSource(nameof(CaseNames))]
    public void ImputeKnn_MatchesBioconductorImputeKnn(string name)
    {
        var c = Cases().Single(x => x.Name == name);
        var actual = EpigeneticsAnalyzer.ImputeKnn(c.Input, c.K, c.RowMax, c.ColMax, c.MaxP, c.Seed);
        double worst = 0;
        for (int i = 0; i < actual.GetLength(0); i++)
            for (int j = 0; j < actual.GetLength(1); j++)
            {
                if (double.IsNaN(c.Expected[i, j])) { Assert.That(double.IsNaN(actual[i, j]), $"{name} [{i},{j}] expected NA"); continue; }
                worst = Math.Max(worst, Math.Abs(actual[i, j] - c.Expected[i, j]));
            }

        Assert.That(worst, Is.LessThan(1e-12), name);
    }

    [Test]
    public void ImputeKnn_OracleCasesCoverEveryBranch()
    {
        var cases = Cases();
        Assert.That(cases, Has.Count.EqualTo(9));
        // omitted rows (more than trunc(0.5 n) missing) exist in the two omit cases, and the split cases have > maxP rows
        Assert.That(cases.Single(c => c.Name == "omit3_k4").Input.GetLength(0), Is.EqualTo(50));
        Assert.That(cases.Where(c => c.Name.StartsWith("split")).All(c => c.Input.GetLength(0) > c.MaxP));
    }

    [Test]
    public void ImputeKnn_DoesNotChangeInputAndKeepsObservedValues()
    {
        var c = Cases().First();
        var copy = (double[,])c.Input.Clone();
        var result = EpigeneticsAnalyzer.ImputeKnn(c.Input, c.K);
        for (int i = 0; i < copy.GetLength(0); i++)
            for (int j = 0; j < copy.GetLength(1); j++)
            {
                Assert.That(c.Input[i, j], Is.EqualTo(copy[i, j]).Or.NaN);
                if (!double.IsNaN(copy[i, j])) Assert.That(result[i, j], Is.EqualTo(copy[i, j]));
                else Assert.That(double.IsFinite(result[i, j]));
            }
    }

    [Test]
    public void ImputeKnn_Guards()
    {
        var ok = new double[12, 3];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ImputeKnn(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.ImputeKnn(ok, k: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.ImputeKnn(ok, rowMax: 1.5));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ImputeKnn(new double[0, 3]));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ImputeKnn(new double[5, 3], k: 10)); // p <= k
            var tooMissing = new double[10, 3];
            for (int i = 0; i < 9; i++) tooMissing[i, 0] = double.NaN; // 90 % of column 0 > colmax 0.8
            Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.ImputeKnn(tooMissing, k: 3));
        });
    }

    // ---------- cohort path of StepwiseAnalysis.R ----------

    private static readonly string[] MissingClockCpGs = { "cg01027739", "cg14658362", "cg01262913" };

    private static double[,] CohortMatrix(out string[] probes, int samples = 4)
    {
        probes = EpigeneticsAnalyzer.HorvathBmiqProbes.ToArray();
        int nP = probes.Length;
        var m = new double[nP, samples];
        for (int s = 1; s <= samples; s++)
        {
            for (int i = 1; i <= nP; i++)
            {
                double g = EpigeneticsAnalyzer.HorvathBmiqGoldStandard[probes[i - 1]];
                double v = 0.06 + 0.86 * g + 0.02 * (s - 1) * (g - 0.5) + 0.01 * (s - 1)
                           + 0.08 * ((((7919L * i) + (104729L * s)) % 1009) / 1009.0 - 0.5);
                m[i - 1, s - 1] = Math.Min(Math.Max(v, 0.005), 0.995);
            }

            for (int i = s; i <= nP; i += 90 + (3 * s)) m[i - 1, s - 1] = double.NaN;
        }

        foreach (var cpg in MissingClockCpGs) m[Array.IndexOf(probes, cpg), 1] = double.NaN;
        return m;
    }

    // R: datout$DNAmAge of the unmodified StepwiseAnalysis.R on the matrix above.
    private static readonly double[] AgesBmiq = { 37.9166575953948, 37.9690414283759, 36.4982299846817, 34.9105991626758 };
    private static readonly double[] AgesNoBmiq = { 42.0862367510629, 41.6675659335807, 39.1729115527387, 37.7009340667413 };

    [Test]
    public void CalculateEpigeneticAgeCohort_MatchesStepwiseAnalysisR_WithBmiq()
    {
        var beta = CohortMatrix(out var probes);
        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, beta, normalizeBmiq: true);
        Assert.Multiple(() =>
        {
            Assert.That(result.KnnImputed, Is.True);
            Assert.That(result.Normalized, Is.True);
            Assert.That(result.Ages, Is.EqualTo(AgesBmiq).Within(1e-6));
            Assert.That(result.MissingPerSample, Is.EqualTo(new[] { 230, 226, 216, 210 }));
        });
    }

    [Test]
    public void CalculateEpigeneticAgeCohort_MatchesStepwiseAnalysisR_WithoutBmiq()
    {
        var beta = CohortMatrix(out var probes);
        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, beta, normalizeBmiq: false);
        Assert.Multiple(() =>
        {
            Assert.That(result.KnnImputed, Is.True);
            Assert.That(result.Normalized, Is.False);
            Assert.That(result.Ages, Is.EqualTo(AgesNoBmiq).Within(1e-9));
        });
    }

    [Test]
    public void CalculateEpigeneticAgeCohort_DictionaryOverloadEqualsMatrixOverload()
    {
        var beta = CohortMatrix(out var probes);
        var maps = Enumerable.Range(0, 4).Select(s => (IReadOnlyDictionary<string, double>)probes
            .Select((p, i) => (p, v: beta[i, s])).ToDictionary(t => t.p, t => t.v)).ToList(); // NaN entries = missing, keeps the row order
        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(maps, normalizeBmiq: false);
        Assert.That(result.Ages, Is.EqualTo(AgesNoBmiq).Within(1e-9));
    }

    // R transcription: impute.knn on the supplied rows, gold standard for the probes nobody supplies, BMIQcalibration, clock.
    [Test]
    public void CalculateEpigeneticAgeCohort_ProbesAbsentFromAllSamplesTakeTheGoldStandard()
    {
        var full = CohortMatrix(out var allProbes);
        var absent = new HashSet<string>(Enumerable.Range(0, allProbes.Length).Where(i => (i + 1 - 7) % 50 == 0 && i + 1 >= 7).Select(i => allProbes[i])) { "cg01873645" };
        var keep = allProbes.Select((p, i) => (p, i)).Where(t => !absent.Contains(t.p)).ToList();
        var probes = keep.Select(t => t.p).ToArray();
        var beta = new double[probes.Length, 4];
        for (int r = 0; r < keep.Count; r++)
            for (int s = 0; s < 4; s++) beta[r, s] = full[keep[r].i, s];

        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, beta);
        Assert.Multiple(() =>
        {
            Assert.That(result.Ages, Is.EqualTo(new[] { 38.962724398089, 38.8584837155679, 38.3553654487937, 36.5073622057342 }).Within(1e-6));
            Assert.That(result.Profiles[0]["cg01873645"], Is.Not.NaN);
        });
    }

    [Test]
    public void CalculateEpigeneticAgeCohort_SingleSampleUsesGoldStandardFillNotKnn()
    {
        var beta = CohortMatrix(out var probes);
        var one = new double[probes.Length, 1];
        for (int i = 0; i < probes.Length; i++) one[i, 0] = beta[i, 0];
        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, one, normalizeBmiq: false);
        var dict = probes.Select((p, i) => (p, v: one[i, 0])).Where(t => !double.IsNaN(t.v)).ToDictionary(t => t.p, t => t.v);
        Assert.Multiple(() =>
        {
            Assert.That(result.KnnImputed, Is.False);
            Assert.That(result.Ages[0], Is.EqualTo(EpigeneticsAnalyzer.CalculateEpigeneticAge(dict)).Within(1e-9));
        });
    }

    [Test]
    public void CalculateEpigeneticAgeCohort_ThreeThousandMissingSwitchesImputationAndNormalisationOff()
    {
        var beta = CohortMatrix(out var probes);
        for (int i = 0; i < 3000; i++) beta[i, 2] = double.NaN; // sample 3: >= 3000 missing
        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, beta, normalizeBmiq: true);
        Assert.Multiple(() =>
        {
            Assert.That(result.KnnImputed, Is.False);
            Assert.That(result.Normalized, Is.False);
            Assert.That(result.Ages.Count(double.IsNaN), Is.GreaterThan(0), "a clock CpG left missing gives no age (R: NA)");
        });
    }

    [Test]
    public void CalculateEpigeneticAgeCohort_Guards()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort((IReadOnlyList<IReadOnlyDictionary<string, double>>)null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(new List<IReadOnlyDictionary<string, double>>()));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(new[] { "a", "a" }, new double[2, 2]));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(new[] { "a" }, new double[2, 2]));
        });
    }
}
