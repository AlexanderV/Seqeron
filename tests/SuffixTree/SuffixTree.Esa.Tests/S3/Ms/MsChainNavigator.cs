namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// The tree of <c>a^n</c> in closed form as a navigator of the matching statistics (test code only; the double of <c>ChainNavigator</c> of S3.3 for the one loop of S3.4): <c>SA[r] = n - r</c>, the lcp-interval of value <c>k</c> is <c>[k, n]</c> with the
/// depth <c>k</c> (a chain of internal nodes, each with the leaf of its own suffix and the next node), the leaf of rank <c>n</c> has the depth <c>n + 1</c>. It lets a walk of 2^31 + 10 symbols run in a minute without a section of that size: a match whose
/// length, depth and interval are above 2^31, and a query whose starts are above 2^31.
/// </summary>
internal readonly struct MsChainNavigator(long n) : IMsNavigator
{
    private const int A = 'a';

    /// <inheritdoc />
    public long TextLength => n;

    /// <inheritdoc />
    public int TextAt(long position) => (ulong)position < (ulong)n ? A : -1;

    /// <inheritdoc />
    public bool TryChild(in MsLocus node, int key, out MsLocus child)
    {
        child = default;
        if (key != A || node.Lo == node.Hi || node.Lo >= n) return false;
        long d = node.Lo;
        child = d + 1 == n ? new MsLocus(n, n, n + 1, 0, true) : new MsLocus(d + 1, n, d + 1, n - (d + 1), true);
        return true;
    }

    /// <inheritdoc />
    public void Link(in MsLocus node, long t, out MsLocus target) => target = new MsLocus(t, n, t, n - t, true);
}
