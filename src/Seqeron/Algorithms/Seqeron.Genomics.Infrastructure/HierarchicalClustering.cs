namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Average-linkage (UPGMA; Sokal &amp; Michener 1958) agglomerative clustering of a distance matrix, and flat clusters cut from it.
/// </summary>
/// <remarks>
/// Merges are found with the nearest-neighbour chain (Murtagh 1983), O(n²) time, which gives the same dendrogram as repeatedly
/// joining the closest pair because average linkage is reducible. Equal distances may be joined in another order than in R's
/// <c>hclust</c> or SciPy's <c>linkage</c>.
/// </remarks>
public static class HierarchicalClustering
{
    /// <summary>Join of the clusters that contain two items.</summary>
    /// <param name="ItemA">Any item of the first cluster.</param>
    /// <param name="ItemB">Any item of the second cluster.</param>
    /// <param name="Height">Mean distance between the items of the two clusters.</param>
    public readonly record struct Merge(int ItemA, int ItemB, double Height);

    /// <summary>
    /// Clusters <paramref name="count"/> items by average linkage; returns the count − 1 merges by increasing height.
    /// </summary>
    /// <param name="count">Number of items.</param>
    /// <param name="distance">Distance of the items i &lt; j; called once per pair.</param>
    /// <exception cref="ArgumentNullException"><paramref name="distance"/> is null.</exception>
    /// <exception cref="ArgumentException">A distance is NaN.</exception>
    public static IReadOnlyList<Merge> AverageLinkage(int count, Func<int, int, double> distance)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        ArgumentNullException.ThrowIfNull(distance);

        double[][] d = LowerTriangle(count, distance);
        ref double Between(int a, int b) => ref a > b ? ref d[a][b] : ref d[b][a];

        var size = new int[count];
        Array.Fill(size, 1);
        var active = Enumerable.Range(0, count).ToList();
        var chain = new List<int>();
        var merges = new List<Merge>(Math.Max(0, count - 1));

        while (active.Count > 1)
        {
            if (chain.Count == 0) chain.Add(active[0]);
            int tip = chain[^1];
            int previous = chain.Count > 1 ? chain[^2] : -1;

            // On a tie the previous element wins, so that the chain always ends in a reciprocal pair.
            int nearest = previous;
            double best = previous >= 0 ? Between(tip, previous) : double.PositiveInfinity;
            foreach (int other in active)
            {
                if (other != tip && (nearest < 0 || Between(tip, other) < best))
                {
                    nearest = other;
                    best = Between(tip, other);
                }
            }

            if (nearest != previous)
            {
                chain.Add(nearest);
                continue;
            }

            chain.RemoveRange(chain.Count - 2, 2);
            merges.Add(new Merge(previous, tip, best));
            active.Remove(tip);
            foreach (int other in active)
            {
                if (other == previous) continue;
                Between(previous, other) =
                    (size[previous] * Between(previous, other) + size[tip] * Between(tip, other)) / (size[previous] + size[tip]);
            }

            size[previous] += size[tip];
        }

        return merges.OrderBy(m => m.Height).ToList();
    }

    /// <summary>
    /// Cuts the dendrogram: applies the lowest merges until <paramref name="clusterCount"/> clusters remain or the next merge is
    /// higher than <paramref name="maxHeight"/>. Returns a label per item, numbered from 0 in order of first appearance (R
    /// <c>cutree</c> minus 1).
    /// </summary>
    public static int[] Cut(IReadOnlyList<Merge> merges, int clusterCount, double maxHeight = double.PositiveInfinity)
    {
        ArgumentNullException.ThrowIfNull(merges);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(clusterCount);

        int count = merges.Count + 1;
        int[] parent = Enumerable.Range(0, count).ToArray();
        int Root(int item)
        {
            while (parent[item] != item)
                item = parent[item] = parent[parent[item]];
            return item;
        }

        foreach (Merge merge in merges.Take(Math.Max(0, count - clusterCount)).TakeWhile(m => m.Height <= maxHeight))
            parent[Root(merge.ItemB)] = Root(merge.ItemA);

        var labels = new Dictionary<int, int>();
        var result = new int[count];
        for (int i = 0; i < count; i++)
        {
            int root = Root(i);
            labels.TryAdd(root, labels.Count);
            result[i] = labels[root];
        }

        return result;
    }

    private static double[][] LowerTriangle(int count, Func<int, int, double> distance)
    {
        var rows = new double[count][];
        for (int j = 0; j < count; j++)
        {
            rows[j] = new double[j];
            for (int i = 0; i < j; i++)
            {
                rows[j][i] = distance(i, j);
                if (double.IsNaN(rows[j][i]))
                    throw new ArgumentException($"The distance of items {i} and {j} is NaN.", nameof(distance));
            }
        }

        return rows;
    }
}
