// SPDX-License-Identifier: LGPL-3.0-or-later
// Tests of the port of Ckmeans.1d.dp 4.3.6 (CcfClusterer), part of Seqeron.Genomics.OptimalClustering.Tests; licensed under the GNU Lesser General Public License, version 3 or later (see LICENSE in the production project).
using System.Globalization;
using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests of the Ckmeans.1d.dp port: the returned partition attains the optimal within-cluster sum of squares
/// (independent dynamic program / brute force over the sorted values), centroids ascend and are the cluster means, the
/// BIC-selected k lies in the adjusted bounds and equals the fixed-k clustering for that k; constant input gives one cluster.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Oncology")]
public class CcfClustererProperties
{
    private const double CcfTolerance = 1e-9;

    private static Arbitrary<(double[] Values, int K, int Seed)> CcfArbitrary() =>
        (from n in Gen.Choose(1, 40)
         from raw in Gen.Choose(0, 1000).ArrayOf(n)
         from k in Gen.Choose(1, Math.Max(1, Math.Min(6, n)))
         from seed in Gen.Choose(0, int.MaxValue)
         select (raw.Select(v => v / 1000.0).ToArray(), k, seed)).ToArbitrary();

    private static double OptimalWcss(double[] values, int k)
    {
        double[] x = values.OrderBy(v => v).ToArray();
        int n = x.Length;
        double Cost(int i, int j) // inclusive [i, j]
        {
            double mean = 0;
            for (int t = i; t <= j; t++) mean += x[t];
            mean /= j - i + 1;
            double s = 0;
            for (int t = i; t <= j; t++) s += (x[t] - mean) * (x[t] - mean);
            return s;
        }

        var d = new double[k + 1, n + 1];
        for (int j = 1; j <= n; j++) d[0, j] = double.PositiveInfinity;
        for (int c = 1; c <= k; c++)
        {
            for (int j = 0; j <= n; j++)
            {
                if (j < c) { d[c, j] = j == 0 ? 0 : double.PositiveInfinity; continue; }
                double best = double.PositiveInfinity;
                for (int i = c; i <= j; i++) // last cluster = x[i-1 .. j-1]
                {
                    best = Math.Min(best, d[c - 1, i - 1] + Cost(i - 1, j - 1));
                }

                d[c, j] = best;
            }
        }

        return d[k, n];
    }

    private static double Wcss(double[] values, CcfClustering c) =>
        values.Select((v, i) => (v - c.Centroids[c.Assignments[i]]) * (v - c.Centroids[c.Assignments[i]])).Sum();

    /// <summary>
    /// F46 (SMAWK row fill): the returned clustering attains the brute-force optimal WCSS for k* = min(k, #distinct)
    /// clusters (only the choice among equal-WCSS optima may differ from the quadratic fill), centroids are ascending
    /// cluster means and the clonal index is the last centroid.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property ClusterCcfValues_AttainsBruteForceOptimalWcss()
    {
        return Prop.ForAll(CcfArbitrary(), t =>
        {
            var c = CcfClusterer.ClusterCcfValues(t.Values, t.K);
            int kEff = Math.Min(t.K, t.Values.Distinct().Count());
            double wcss = Wcss(t.Values, c);
            double optimum = OptimalWcss(t.Values, kEff);
            bool means = Enumerable.Range(0, c.Centroids.Count).All(j =>
                Math.Abs(c.Centroids[j] - t.Values.Where((_, i) => c.Assignments[i] == j).Average()) <= 1e-12);
            bool ascending = c.Centroids.Zip(c.Centroids.Skip(1), (a, b) => a < b).All(ok => ok);
            return (c.Centroids.Count == kEff && Math.Abs(wcss - optimum) <= 1e-9 * (1 + optimum) && means && ascending
                    && c.ClonalClusterIndex == c.Centroids.Count - 1)
                .Label($"k*={kEff}, centroids={c.Centroids.Count}, wcss={wcss}, optimum={optimum}");
        });
    }

    /// <summary>
    /// F47 (Ckmeans.1d.dp <c>select_levels</c> BIC): the selected k lies in [min(k_min, d), min(k_max, d)] (d = #distinct,
    /// R's bound adjustment) and the clustering is the fixed-k clustering for that k; all-equal input gives one cluster.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property ClusterCcfValues_BicSelection_WithinBounds_EqualsFixedK()
    {
        return Prop.ForAll(CcfArbitrary(), t =>
        {
            int kMin = Math.Max(1, t.K - 1), kMax = t.K + 2;
            int distinct = t.Values.Distinct().Count();
            var auto = CcfClusterer.ClusterCcfValues(t.Values, kMin, kMax);
            int k = auto.Centroids.Count;
            int lo = distinct < kMin ? distinct : kMin, hi = Math.Min(kMax, distinct);
            var fixedK = CcfClusterer.ClusterCcfValues(t.Values, k);
            var constant = CcfClusterer.ClusterCcfValues(Enumerable.Repeat(t.Values[0], t.Values.Length).ToArray(), kMin, kMax);
            return (k >= lo && k <= hi && auto.Assignments.SequenceEqual(fixedK.Assignments)
                    && auto.Centroids.Zip(fixedK.Centroids, (a, b) => Math.Abs(a - b) <= 1e-12).All(ok => ok)
                    && constant.Centroids.Count == 1)
                .Label($"k={k} ∉ [{lo}, {hi}] or differs from fixed-k");
        });
    }

    /// <summary>
    /// <c>ClusterCcfValues</c> produces min(k, distinct) ascending centroids, every cluster non-empty, one valid
    /// assignment per input value, and reports the highest-centroid cluster (last index) as clonal.
    /// (Tarabichi 2021 highest-CP-clonal; Ckmeans.1d.dp Kmax = min(k, unique))
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property ClusterCcfValues_AscendingCentroids_ValidAssignments_HighestIsClonal()
    {
        var arb = (from n in Gen.Choose(1, 12)
                   from values in Gen.Choose(0, 1000).Select(v => v / 1000.0).ArrayOf(n)
                   from k in Gen.Choose(1, n)
                   select (values, k)).ToArbitrary();

        return Prop.ForAll(arb, t =>
        {
            var clustering = CcfClusterer.ClusterCcfValues(t.values, t.k);

            // Ckmeans.1d.dp (Wang & Song 2011): Kmax = min(k, number of distinct values); no empty clusters.
            int expectedCount = Math.Min(t.k, t.values.Distinct().Count());
            bool centroidCount = clustering.Centroids.Count == expectedCount;
            bool ascending = true;
            for (int i = 1; i < clustering.Centroids.Count; i++)
            {
                ascending &= clustering.Centroids[i] >= clustering.Centroids[i - 1] - CcfTolerance;
            }

            bool assignmentsOk = clustering.Assignments.Count == t.values.Length
                && clustering.Assignments.All(a => a >= 0 && a < expectedCount)
                && clustering.Assignments.Distinct().Count() == expectedCount;
            bool clonalIsHighest = clustering.ClonalClusterIndex == expectedCount - 1;

            return (centroidCount && ascending && assignmentsOk && clonalIsHighest)
                .Label($"k={t.k}, centroids=[{string.Join(",", clustering.Centroids)}], clonalIndex={clustering.ClonalClusterIndex}");
        });
    }

    /// <summary>
    /// O (optimality, Wang &amp; Song 2011): <c>ClusterCcfValues</c> attains the minimum within-cluster sum of
    /// squares over <i>all</i> partitions of the sorted values into min(k, distinct) contiguous non-empty blocks
    /// (an optimal 1-D k-means partition is contiguous). The oracle enumerates every partition by brute force,
    /// independently of production.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property ClusterCcfValues_AttainsBruteForceMinimumWcss()
    {
        var arb = (from n in Gen.Choose(1, 9)
                   from values in Gen.Choose(0, 1000).Select(v => v / 1000.0).ArrayOf(n)
                   from k in Gen.Choose(1, n)
                   select (values, k)).ToArbitrary();

        return Prop.ForAll(arb, t =>
        {
            var clustering = CcfClusterer.ClusterCcfValues(t.values, t.k);
            double wcss = t.values.Select((v, i) => Math.Pow(v - clustering.Centroids[clustering.Assignments[i]], 2)).Sum();

            double[] sorted = t.values.OrderBy(v => v).ToArray();
            int kEff = Math.Min(t.k, sorted.Distinct().Count());
            double best = BruteForceMinWcss(sorted, 0, kEff);
            return (wcss <= best + 1e-12).Label($"WCSS {wcss} > brute-force optimum {best} (k={kEff})");
        });
    }

    private static double BruteForceMinWcss(double[] sorted, int start, int blocks)
    {
        if (blocks == 1)
        {
            return BlockSsq(sorted, start, sorted.Length - 1);
        }

        double best = double.PositiveInfinity;
        for (int end = start; end <= sorted.Length - blocks; end++)
        {
            best = Math.Min(best, BlockSsq(sorted, start, end) + BruteForceMinWcss(sorted, end + 1, blocks - 1));
        }

        return best;
    }

    private static double BlockSsq(double[] sorted, int from, int to)
    {
        double mean = 0.0;
        for (int i = from; i <= to; i++)
        {
            mean += sorted[i];
        }

        mean /= to - from + 1;
        double ssq = 0.0;
        for (int i = from; i <= to; i++)
        {
            ssq += (sorted[i] - mean) * (sorted[i] - mean);
        }

        return ssq;
    }


    /// <summary>
    /// Agreement of the two implementations: the MIT <c>AnalyzeHeterogeneity</c> (independent optimal one-dimensional k-means)
    /// and the Ckmeans.1d.dp port report the same subclone count, and each reports the clone-size Shannon diversity of a partition
    /// of least within-cluster sum of squares. Where that partition is unique the two diversities are therefore equal; where
    /// several partitions are optimal, each implementation may take another one. On rare inputs (about 1 in 100 000) the port's
    /// own partition is not a minimum: Ckmeans.1d.dp's SMAWK fill runs in double precision and rounding misleads it, while the
    /// same steps in exact arithmetic reach the minimum (B09 R15-54). Its diversity is then not compared.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property AnalyzeHeterogeneity_AgreesWithCkmeansPort()
    {
        var arb = (from n in Gen.Choose(1, 30)
                   from raw in Gen.Choose(0, 200).ArrayOf(n)
                   from k in Gen.Choose(1, n)
                   select (raw, k)).ToArbitrary();

        return Prop.ForAll(arb, t =>
        {
            var (countsAgree, port, portIsOptimal, mit, optimal) = Heterogeneity(t.raw, t.k);
            return (countsAgree && IsOneOf(mit, optimal) && (!portIsOptimal || IsOneOf(port, optimal)))
                .Label($"k={t.k}, shannon port {port}, MIT {mit}, optimal {string.Join(' ', optimal)}");
        });
    }

    /// <summary>
    /// A case with two optimal partitions of different cluster sizes: in units of 1/200, {67 75 78 84}{169 171 171 173}{179 181}
    /// and {67}{75 78 84}{169 171 171 173 179 181} both cost 160, the other six clusters being the same.
    /// </summary>
    [Test]
    public void AnalyzeHeterogeneity_TiedOptima_EachImplementationTakesOneOfThem()
    {
        int[] units =
        [
            193, 75, 146, 169, 22, 78, 181, 115, 141, 96, 20, 84, 97, 102, 171,
            96, 190, 8, 5, 118, 173, 26, 67, 199, 126, 94, 171, 179, 22, 144,
        ];

        var (countsAgree, port, portIsOptimal, mit, optimal) = Heterogeneity(units, 9);

        Assert.That(countsAgree, Is.True);
        Assert.That(optimal, Has.Length.EqualTo(2));
        Assert.That(portIsOptimal, Is.True);
        Assert.That(IsOneOf(port, optimal), Is.True);
        Assert.That(IsOneOf(mit, optimal), Is.True);
    }

    private static (bool CountsAgree, double Port, bool PortIsOptimal, double Mit, double[] Optimal) Heterogeneity(int[] units, int k)
    {
        double[] values = units.Select(v => v / 200.0).ToArray();
        var port = CcfClusterer.ClusterCcfValues(values, k);
        var sizes = new int[port.Centroids.Count];
        foreach (int label in port.Assignments)
            sizes[label]++;
        // The allele fractions enter only the MATH score, which is not compared here and is undefined for a median of 0.
        var mit = OncologyAnalyzer.AnalyzeHeterogeneity(Enumerable.Repeat(0.5, values.Length).ToArray(), values, k);
        long common = LeastCommonMultipleUpTo(units.Length);
        long portCost = port.Assignments.Zip(units).GroupBy(p => p.First)
            .Sum(g => Cost(g.Select(p => (long)p.Second), common));
        var (least, optimal) = OptimalPartitions(units, k, common);
        return (mit.SubcloneCount == InferSubclones(port), StatisticsHelper.ShannonIndex(sizes), portCost == least,
            mit.ShannonDiversity, optimal);
    }

    private static bool IsOneOf(double value, double[] optimal) => optimal.Any(o => Math.Abs(o - value) <= 1e-12);

    private static long LeastCommonMultipleUpTo(int count)
    {
        long common = 1;
        for (long i = 2; i <= count; i++)
        {
            long a = common, b = i;
            while (b != 0)
                (a, b) = (b, a % b);
            common = common / a * i;
        }

        return common;
    }

    // Within-cluster sum of squares (n Σx² − (Σx)²) / n of one block of values, exact: scaled by a multiple of every block size.
    private static long Cost(IEnumerable<long> block, long common)
    {
        long n = 0, sum = 0, squares = 0;
        foreach (long v in block)
        {
            n++;
            sum += v;
            squares += v * v;
        }

        return (n * squares - sum * sum) * (common / n);
    }

    // The least within-cluster sum of squares over the partitions of the sorted values into min(k, distinct) contiguous blocks,
    // and the clone-size Shannon diversities of all partitions that attain it.
    private static (long Least, double[] Diversities) OptimalPartitions(int[] units, int k, long common)
    {
        long[] x = units.Order().Select(v => (long)v).ToArray();
        int n = x.Length, blocks = Math.Min(k, x.Distinct().Count());

        // best[i]: least cost of the first i values in the current number of blocks, with the block sizes of all partitions that reach it
        var best = new (long Cost, HashSet<string> Sizes)[n + 1];
        for (int i = 1; i <= n; i++)
            best[i] = (Cost(x.Take(i), common), [i.ToString(CultureInfo.InvariantCulture)]);
        for (int block = 2; block <= blocks; block++)
        {
            var next = new (long Cost, HashSet<string> Sizes)[n + 1];
            for (int i = block; i <= n; i++)
            {
                next[i] = (long.MaxValue, []);
                for (int j = block - 1; j < i; j++)
                {
                    long cost = best[j].Cost + Cost(x.Skip(j).Take(i - j), common);
                    if (cost > next[i].Cost)
                        continue;
                    if (cost < next[i].Cost)
                        next[i] = (cost, []);
                    foreach (string sizes in best[j].Sizes)
                        next[i].Sizes.Add(string.Join(',', sizes.Split(',').Append((i - j).ToString(CultureInfo.InvariantCulture)).Order()));
                }
            }

            best = next;
        }

        return (best[n].Cost, best[n].Sizes
            .Select(s => StatisticsHelper.ShannonIndex(s.Split(',').Select(c => int.Parse(c, CultureInfo.InvariantCulture)).ToArray()))
            .Distinct()
            .ToArray());
    }
}
