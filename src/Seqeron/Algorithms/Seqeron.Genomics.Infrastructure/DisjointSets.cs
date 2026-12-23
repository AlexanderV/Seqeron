namespace Seqeron.Genomics.Infrastructure;

/// <summary>Partition of the items 0..<paramref name="count"/>−1 into sets that can be joined (union-find with path halving).</summary>
public sealed class DisjointSets(int count)
{
    private readonly int[] _parents = Enumerable.Range(0, count).ToArray();

    /// <summary>Representative of the set that contains the item.</summary>
    public int Find(int item)
    {
        while (_parents[item] != item)
            item = _parents[item] = _parents[_parents[item]];
        return item;
    }

    /// <summary>Joins the sets of two items; the representative of the set of <paramref name="a"/> stands for both.</summary>
    public void Union(int a, int b) => _parents[Find(b)] = Find(a);
}
