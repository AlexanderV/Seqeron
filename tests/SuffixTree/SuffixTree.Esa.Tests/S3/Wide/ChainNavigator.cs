using System.Runtime.CompilerServices;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>A query that is generated: <c>a^count</c> followed by an optional <c>c</c> (any length, so more than 2^31 symbols).</summary>
internal readonly struct ChainQuery(long aCount, bool tailC) : IQuery
{
    public long Length => aCount + (tailC ? 1 : 0);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int At(long index) => index < aCount ? 'a' : 'c';

    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>
/// The suffix tree of <c>a^n</c> (with the terminator) as a navigator in closed form (S3.3): the nodes are <c>a^k</c> (the interval <c>[k..n]</c>, <c>SA[r] = n - r</c>), the suffix link of <c>a^k</c> is <c>a^(k-1)</c>, a node has the terminator
/// leaf and the child <c>a^(k+1)</c> (the last one a leaf with the edge <c>a$</c>); every step is a few instructions, so a walk of 2^31 symbols takes minutes, where the walk over generated readers takes hours. The depths, lengths and offsets
/// of the walk are above 2^31 on it, which is what the mutants that narrow a <c>long</c> need. It is checked against the real index at small n (<see cref="WideChainSelfTests"/>).
/// </summary>
internal readonly struct ChainNavigator(long n) : IWideNavigator<EsaNode64>
{
    public EsaNode64 Root => new(0, n, 0, 0, n, true);

    public EsaNode64 NullNode => EsaNode64.Null;

    public bool IsNull(EsaNode64 node) => node.Lb < 0;

    public bool IsRoot(EsaNode64 node) => node.Depth == 0;

    public int TextAt(long position) => (ulong)position < (ulong)n ? 'a' : -1;

    public int GetEdgeSymbol(EsaNode64 node, long offset) => TextAt(node.Pos + node.ParentDepth + offset);

    public long LengthOf(EsaNode64 node) => node.Depth - node.ParentDepth;

    private EsaNode64 Inner(long k) => new(k, n, k, k - 1, n - k, true);

    private EsaNode64 FinalLeaf => new(n, n, n + 1, n - 1, 0, true);

    private EsaNode64 TerminatorLeaf(long k) => new(k, k, k + 1, k, n - k, false);

    private EsaNode64 NextOf(long depth) => depth + 1 <= n - 1 ? Inner(depth + 1) : FinalLeaf;

    public EsaNode64 GetSuffixLink(EsaNode64 node)
    {
        if (node.Depth == 0) return Root;
        if (node.Lb == node.Rb) return node.Depth == n + 1 ? TerminatorLeaf(n - 1) : (node.Lb == 0 ? Root : TerminatorLeaf(node.Lb - 1));
        return node.Depth == 1 ? Root : Inner(node.Depth - 1);
    }

    public bool TryGetChild(EsaNode64 node, int key, out EsaNode64 child)
    {
        child = EsaNode64.Null;
        if (key != 'a' || node.Lb == node.Rb) return false;
        child = NextOf(node.Depth);
        return true;
    }

    public void GetChildren(EsaNode64 node, List<EsaNode64> children)
    {
        children.Clear();
        if (node.Lb == node.Rb) return;
        children.Add(TerminatorLeaf(node.Depth));
        children.Add(NextOf(node.Depth));
    }

    public long FirstLeafRank(EsaNode64 node) => Math.Max(node.Lb, 1);

    public long LastLeafRank(EsaNode64 node) => node.Rb;

    public long LeafAt(long rank) => n - rank;

    public long FindAnyLeafPosition(EsaNode64 node) => node.Lb == 0 ? (node.Rb >= 1 ? n - 1 : -1) : node.Pos;

    public long OccurrenceOf(EsaNode64 node) => node.Pos;
}

/// <summary>The answers of the chain cells in closed form, as functions of n (the same functions are checked against the by-definition code at small n and used at 2^31 + 10).</summary>
internal static class ChainExpected
{
    internal const int Extra = 8;
    internal const int MinBelow = 3;

    internal static long Min(long n) => n - MinBelow;

    internal static List<WideMatch> Mem(long n)
    {
        var l = new List<WideMatch>();
        for (long r = 0; r <= MinBelow; r++) l.Add(new WideMatch(r, 0, n - r));
        for (long q = 1; q <= Extra + MinBelow; q++) l.Add(new WideMatch(0, q, Math.Min(n, n + Extra - q)));
        return l;
    }

    internal static List<WideMatch> MumReference(long n)
    {
        var l = new List<WideMatch>();
        for (long q = 0; q <= Extra; q++) l.Add(new WideMatch(0, q, n));
        return l;
    }

    internal static List<WideMatch> MumBoth(long n) => [new WideMatch(0, 0, n)];

    internal static List<WideMatch> Anchors(long n) => [new WideMatch(0, 0, n)];
}
