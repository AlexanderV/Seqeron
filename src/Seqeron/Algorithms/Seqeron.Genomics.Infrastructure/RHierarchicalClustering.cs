namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Distance matrices (<c>stats::dist</c>) and agglomerative clustering (<c>stats::hclust</c>) with the agglomeration methods and
/// the merge, height and leaf order of R 4.3.3: a port of <c>src/library/stats/src/hclust.f</c> (F. Murtagh 1986; Ross Ihaka 1996;
/// Fritz Leisch 2000; Martin Maechler 2001 / 2014 "ward.D2"; GPL-2+) with <c>HCASS2</c> (merge matrix and dendrogram order) and of
/// the <c>dist</c> kernels of <c>src/library/stats/src/distance.c</c>.
/// </summary>
/// <remarks>
/// <see cref="HierarchicalClustering"/> is the average-linkage chain algorithm for a distance callback; this class is the
/// general Lance–Williams routine with R's tie rules (lowest index first), the non-monotone methods (median, centroid) and the
/// dendrogram order, which a methylKit <c>clusterSamples</c> result needs. A missing value is <see cref="double.NaN"/>.
/// </remarks>
public static class RHierarchicalClustering
{
    /// <summary>The <c>method</c> argument of <c>hclust</c> (values are the Fortran <c>IOPT</c> codes).</summary>
    public enum Linkage
    {
        /// <summary><c>ward.D</c>: Ward's criterion applied to the distances as given (R's former "ward").</summary>
        WardD = 1,
        /// <summary><c>single</c>.</summary>
        Single = 2,
        /// <summary><c>complete</c>.</summary>
        Complete = 3,
        /// <summary><c>average</c> (UPGMA).</summary>
        Average = 4,
        /// <summary><c>mcquitty</c> (WPGMA).</summary>
        Mcquitty = 5,
        /// <summary><c>median</c> (WPGMC, Gower); meant for squared Euclidean distances.</summary>
        Median = 6,
        /// <summary><c>centroid</c> (UPGMC); meant for squared Euclidean distances.</summary>
        Centroid = 7,
        /// <summary><c>ward.D2</c>: Ward's criterion on squared distances, heights are the square roots.</summary>
        WardD2 = 8,
    }

    /// <summary>The <c>method</c> argument of <c>dist</c>.</summary>
    public enum DistanceMethod
    {
        /// <summary>Euclidean.</summary>
        Euclidean,
        /// <summary>Maximum (Chebyshev).</summary>
        Maximum,
        /// <summary>Manhattan.</summary>
        Manhattan,
        /// <summary>Canberra: Σ |x − y| / (|x| + |y|) (R 4.3.3 <c>distance.c</c>, measured on its output; terms with 0/0 dropped).</summary>
        Canberra,
        /// <summary>Binary: share of the positions where exactly one of two vectors is non-zero, among positions where at least one is.</summary>
        Binary,
        /// <summary>Minkowski with exponent <c>p</c>.</summary>
        Minkowski,
    }

    /// <summary>The <c>hclust</c> object.</summary>
    /// <param name="Merge">Row k (k = 0 … n−2) joins two clusters; a negative entry −i is the singleton i (1-based), a positive entry j the cluster formed in row j (1-based). As R: singletons first, singletons in increasing index, clusters in increasing row.</param>
    /// <param name="Height">Criterion value of every merge.</param>
    /// <param name="Order">Leaf order of the dendrogram, 1-based observation indices (R <c>$order</c>).</param>
    public sealed record Result(IReadOnlyList<(int A, int B)> Merge, IReadOnlyList<double> Height, IReadOnlyList<int> Order);

    /// <summary>
    /// <c>hclust(d, method)</c> for a distance vector in the lower-triangle column order of <c>dist</c>
    /// ((2,1), (3,1), …, (n,1), (3,2), …).
    /// </summary>
    /// <param name="count">Number of observations (≥ 2).</param>
    /// <param name="dissimilarities">n(n−1)/2 finite dissimilarities.</param>
    /// <param name="method">Agglomeration method.</param>
    /// <exception cref="ArgumentNullException"><paramref name="dissimilarities"/> is null.</exception>
    /// <exception cref="ArgumentException">Wrong length or a value that is not finite.</exception>
    public static Result Cluster(int count, IReadOnlyList<double> dissimilarities, Linkage method)
    {
        ArgumentNullException.ThrowIfNull(dissimilarities);
        if (count < 2)
            throw new ArgumentOutOfRangeException(nameof(count), count, "At least 2 observations are needed.");
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown agglomeration method.");
        int len = count * (count - 1) / 2;
        if (dissimilarities.Count != len)
            throw new ArgumentException($"Expected {len} dissimilarities for {count} observations, got {dissimilarities.Count}.", nameof(dissimilarities));
        if (dissimilarities.Any(d => !double.IsFinite(d)))
            throw new ArgumentException("NA/NaN/Inf in a dissimilarity (as hclust).", nameof(dissimilarities));

        int n = count;
        // 1-based Fortran arrays.
        double[] diss = new double[len + 1];
        for (int i = 0; i < len; i++) diss[i + 1] = dissimilarities[i];
        int[] ia = new int[n + 1], ib = new int[n + 1], nn = new int[n + 1];
        double[] crit = new double[n + 1], membr = new double[n + 1], disnn = new double[n + 1];
        bool[] flag = new bool[n + 1];
        Array.Fill(membr, 1.0);
        Hclust(n, (int)method, ia, ib, crit, membr, nn, disnn, flag, diss);

        Hcass2(n, ia, ib, out int[] iorder, out int[] iia, out int[] iib);
        var merge = new (int, int)[n - 1];
        var height = new double[n - 1];
        for (int i = 1; i < n; i++)
        {
            merge[i - 1] = (iia[i], iib[i]);
            height[i - 1] = crit[i];
        }

        return new Result(merge, height, iorder.Skip(1).ToArray());
    }

    private const double MinNormal = 2.2250738585072014e-308; // DBL_MIN

    private static int Offset(int n, int i, int j) => (int)(j + (long)(i - 1) * n - (long)i * (i + 1) / 2);

    // Fortran HCLUST (hclust.f), verbatim control flow.
    private static void Hclust(int n, int iopt, int[] ia, int[] ib, double[] crit, double[] membr, int[] nn, double[] disnn, bool[] flag, double[] diss)
    {
        const double Inf = 1e300;
        int im = 0, jj = 0, jm = 0;
        for (int i = 1; i <= n; i++) flag[i] = true;
        int ncl = n;
        int len = n * (n - 1) / 2;
        if (iopt == 8)
        {
            for (int i = 1; i <= len; i++) diss[i] *= diss[i];
        }

        double dmin;
        for (int i = 1; i <= n - 1; i++)
        {
            dmin = Inf;
            for (int j = i + 1; j <= n; j++)
            {
                int ind = Offset(n, i, j);
                if (dmin > diss[ind])
                {
                    dmin = diss[ind];
                    jm = j;
                }
            }

            nn[i] = jm;
            disnn[i] = dmin;
        }

        do
        {
            dmin = Inf;
            for (int i = 1; i <= n - 1; i++)
            {
                if (flag[i] && disnn[i] < dmin)
                {
                    dmin = disnn[i];
                    im = i;
                    jm = nn[i];
                }
            }

            ncl--;
            int i2 = Math.Min(im, jm);
            int j2 = Math.Max(im, jm);
            ia[n - ncl] = i2;
            ib[n - ncl] = j2;
            bool isWard = iopt == 1 || iopt == 8;
            if (iopt == 8) dmin = Math.Sqrt(dmin);
            crit[n - ncl] = dmin;
            flag[j2] = false;

            dmin = Inf;
            for (int k = 1; k <= n; k++)
            {
                if (!flag[k] || k == i2) continue;
                int ind1 = i2 < k ? Offset(n, i2, k) : Offset(n, k, i2);
                int ind2 = j2 < k ? Offset(n, j2, k) : Offset(n, k, j2);
                double d12 = diss[Offset(n, i2, j2)];
                if (isWard)
                {
                    diss[ind1] = (membr[i2] + membr[k]) * diss[ind1] + (membr[j2] + membr[k]) * diss[ind2] - membr[k] * d12;
                    diss[ind1] /= membr[i2] + membr[j2] + membr[k];
                }
                else if (iopt == 2)
                {
                    diss[ind1] = Math.Min(diss[ind1], diss[ind2]);
                }
                else if (iopt == 3)
                {
                    diss[ind1] = Math.Max(diss[ind1], diss[ind2]);
                }
                else if (iopt == 4)
                {
                    diss[ind1] = (membr[i2] * diss[ind1] + membr[j2] * diss[ind2]) / (membr[i2] + membr[j2]);
                }
                else if (iopt == 5)
                {
                    diss[ind1] = (diss[ind1] + diss[ind2]) / 2;
                }
                else if (iopt == 6)
                {
                    diss[ind1] = (diss[ind1] + diss[ind2] - d12 / 2) / 2;
                }
                else if (iopt == 7)
                {
                    diss[ind1] = (membr[i2] * diss[ind1] + membr[j2] * diss[ind2] - membr[i2] * membr[j2] * d12 / (membr[i2] + membr[j2]))
                                 / (membr[i2] + membr[j2]);
                }

                if (i2 < k)
                {
                    if (diss[ind1] < dmin)
                    {
                        dmin = diss[ind1];
                        jj = k;
                    }
                }
                else if (diss[ind1] < disnn[k])
                {
                    // R's fix for non-monotone methods: the nearest neighbour of k may now be i2.
                    disnn[k] = diss[ind1];
                    nn[k] = i2;
                }
            }

            membr[i2] += membr[j2];
            disnn[i2] = dmin;
            nn[i2] = jj;

            for (int i = 1; i <= n - 1; i++)
            {
                if (flag[i] && (nn[i] == i2 || nn[i] == j2))
                {
                    dmin = Inf;
                    for (int j = i + 1; j <= n; j++)
                    {
                        if (!flag[j]) continue;
                        int ind = Offset(n, i, j);
                        if (diss[ind] < dmin)
                        {
                            dmin = diss[ind];
                            jj = j;
                        }
                    }

                    nn[i] = jj;
                    disnn[i] = dmin;
                }
            }
        }
        while (ncl > 1);
    }

    // Fortran HCASS2: merge matrix in hclust coding and dendrogram order.
    private static void Hcass2(int n, int[] ia, int[] ib, out int[] iorder, out int[] iia, out int[] iib)
    {
        iia = new int[n + 1];
        iib = new int[n + 1];
        iorder = new int[n + 1];
        for (int i = 1; i <= n; i++)
        {
            iia[i] = ia[i];
            iib[i] = ib[i];
        }

        for (int i = 1; i <= n - 2; i++)
        {
            int k = Math.Min(ia[i], ib[i]);
            for (int j = i + 1; j <= n - 1; j++)
            {
                if (ia[j] == k) iia[j] = -i;
                if (ib[j] == k) iib[j] = -i;
            }
        }

        for (int i = 1; i <= n - 1; i++)
        {
            iia[i] = -iia[i];
            iib[i] = -iib[i];
        }

        for (int i = 1; i <= n - 1; i++)
        {
            if (iia[i] > 0 && iib[i] < 0)
                (iia[i], iib[i]) = (iib[i], iia[i]);
            if (iia[i] > 0 && iib[i] > 0)
            {
                int k1 = Math.Min(iia[i], iib[i]), k2 = Math.Max(iia[i], iib[i]);
                iia[i] = k1;
                iib[i] = k2;
            }
        }

        iorder[1] = iia[n - 1];
        iorder[2] = iib[n - 1];
        int loc = 2;
        for (int i = n - 2; i >= 1; i--)
        {
            for (int j = 1; j <= loc; j++)
            {
                if (iorder[j] != i) continue;
                iorder[j] = iia[i];
                if (j == loc)
                {
                    loc++;
                    iorder[loc] = iib[i];
                }
                else
                {
                    loc++;
                    for (int k = loc; k >= j + 2; k--) iorder[k] = iorder[k - 1];
                    iorder[j + 1] = iib[i];
                }

                break;
            }
        }

        for (int i = 1; i <= n; i++) iorder[i] = -iorder[i];
    }

    /// <summary>
    /// <c>dist(x, method)</c>: distances between the rows of a matrix, as the lower triangle in column order. Pairs of values with
    /// a missing (NaN) member are skipped and the sum rescaled by (number of columns / number used), as R. A pair with no usable
    /// column gives NaN.
    /// </summary>
    /// <param name="rows">Equal-length rows.</param>
    /// <param name="method">Distance.</param>
    /// <param name="minkowskiP">Exponent of <see cref="DistanceMethod.Minkowski"/> (R default 2).</param>
    /// <exception cref="ArgumentNullException"><paramref name="rows"/> is null.</exception>
    /// <exception cref="ArgumentException">Rows of different lengths.</exception>
    public static double[] Distances(IReadOnlyList<IReadOnlyList<double>> rows, DistanceMethod method, double minkowskiP = 2.0)
    {
        ArgumentNullException.ThrowIfNull(rows);
        int n = rows.Count;
        int nc = n == 0 ? 0 : rows[0].Count;
        if (rows.Any(r => r.Count != nc))
            throw new ArgumentException("All rows must have the same length.", nameof(rows));
        if (method == DistanceMethod.Minkowski && !(double.IsFinite(minkowskiP) && minkowskiP > 0))
            throw new ArgumentOutOfRangeException(nameof(minkowskiP), minkowskiP, "The Minkowski exponent must be positive.");

        var result = new double[n * (n - 1) / 2];
        int pos = 0;
        for (int j = 0; j < n; j++)
        {
            for (int i = j + 1; i < n; i++)
                result[pos++] = Pair(rows[i], rows[j], nc, method, minkowskiP);
        }

        return result;
    }

    private static double Pair(IReadOnlyList<double> x, IReadOnlyList<double> y, int nc, DistanceMethod method, double p)
    {
        int count = 0;
        double dist = 0;
        switch (method)
        {
            case DistanceMethod.Maximum:
                dist = double.NegativeInfinity;
                for (int k = 0; k < nc; k++)
                {
                    if (double.IsNaN(x[k]) || double.IsNaN(y[k])) continue;
                    double dev = Math.Abs(x[k] - y[k]);
                    if (!double.IsNaN(dev))
                    {
                        if (dev > dist) dist = dev;
                        count++;
                    }
                }

                return count == 0 ? double.NaN : dist;

            case DistanceMethod.Binary:
                int total = 0;
                for (int k = 0; k < nc; k++)
                {
                    if (double.IsNaN(x[k]) || double.IsNaN(y[k]) || !double.IsFinite(x[k]) || !double.IsFinite(y[k])) continue;
                    if (x[k] != 0 || y[k] != 0)
                    {
                        count++;
                        if (!(x[k] != 0 && y[k] != 0)) dist++;
                    }

                    total++;
                }

                if (total == 0) return double.NaN;
                return count == 0 ? 0 : dist / count;
        }

        for (int k = 0; k < nc; k++)
        {
            if (double.IsNaN(x[k]) || double.IsNaN(y[k])) continue;
            double term;
            switch (method)
            {
                case DistanceMethod.Euclidean:
                    term = (x[k] - y[k]) * (x[k] - y[k]);
                    break;
                case DistanceMethod.Manhattan:
                    term = Math.Abs(x[k] - y[k]);
                    break;
                case DistanceMethod.Canberra:
                {
                    double sum = Math.Abs(x[k]) + Math.Abs(y[k]), diff = Math.Abs(x[k] - y[k]);
                    if (!(sum > MinNormal || diff > MinNormal)) continue;
                    double dev = diff / sum;
                    if (double.IsNaN(dev))
                    {
                        if (!(double.IsInfinity(diff) && diff == sum)) continue;
                        dev = 1.0;
                    }

                    term = dev;
                    break;
                }
                default: // Minkowski
                    term = Math.Pow(Math.Abs(x[k] - y[k]), p);
                    break;
            }

            if (!double.IsNaN(term))
            {
                dist += term;
                count++;
            }
        }

        if (count == 0) return double.NaN;
        if (count != nc) dist /= (double)count / nc;
        return method switch
        {
            DistanceMethod.Euclidean => Math.Sqrt(dist),
            DistanceMethod.Minkowski => Math.Pow(dist, 1.0 / p),
            _ => dist,
        };
    }
}
