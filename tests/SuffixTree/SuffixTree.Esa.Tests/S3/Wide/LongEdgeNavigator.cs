using System.Runtime.CompilerServices;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// The suffix tree of <c>T = x b a^m c y b a^m d</c> (with the terminator) as a navigator in closed form (S3.3, the audit of the narrowing mutants): the one text of the package whose tree has an INTERNAL edge longer than 2^31 - 1
/// symbols (the edge of <c>b a^m</c> from the root, <c>m + 1</c> symbols), so that the node depth after such an edge, the length of an edge that is skipped by the rescan and the offset into an edge that the rescan stops in are all
/// above 2^31 in a walk. (The edges of <c>a^n</c>, <c>(ab)^m</c> and <c>(a^k b)*</c> are short, which a narrowing of those numbers cannot show.) Nodes: the root; the chain <c>a^k</c> (<c>k = 1 .. m</c>, an edge of one symbol, the
/// children <c>a^(k+1)</c>, <c>c</c> and <c>d</c>); the node <c>b a^m</c> with the children <c>c</c> and <c>d</c>; the leaves. The suffix array is <c>[empty, a^m c, a^m d, a^(m-1) c, a^(m-1) d, ..., a c, a d, b a^m c, b a^m d, c, d, x, y]</c>.
/// It is checked against the real index at small m (<see cref="WideLongEdgeSelfTests"/>).
/// </summary>
internal readonly struct LongEdgeNavigator(long m) : IWideNavigator<EsaNode64>
{
    private static readonly int[] Keys = ['a', 'b', 'c', 'd', 'x', 'y'];

    private long Length => (2 * m) + 6;

    public EsaNode64 Root => new(0, Length, 0, 0, 0, true);

    public EsaNode64 NullNode => EsaNode64.Null;

    public bool IsNull(EsaNode64 node) => node.Lb < 0;

    public bool IsRoot(EsaNode64 node) => node.Depth == 0;

    public int TextAt(long position)
    {
        if (position < 0 || position >= Length) return -1;
        if (position == 0) return 'x';
        if (position == 1) return 'b';
        if (position <= m + 1) return 'a';
        if (position == m + 2) return 'c';
        if (position == m + 3) return 'y';
        if (position == m + 4) return 'b';
        return position <= (2 * m) + 4 ? 'a' : 'd';
    }

    public int GetEdgeSymbol(EsaNode64 node, long offset) => TextAt(node.Pos + node.ParentDepth + offset);

    public long LengthOf(EsaNode64 node) => node.Depth - node.ParentDepth;

    private EsaNode64 Chain(long k) => new(1, 2 * (m - k + 1), k, k - 1, 2, true);

    private EsaNode64 B => new((2 * m) + 1, (2 * m) + 2, m + 1, 0, 1, true);

    private EsaNode64 Leaf(long rank, long position, long parentDepth) => new(rank, rank, Length - position + 1, parentDepth, position, true);

    private EsaNode64 CLeaf(long k) => Leaf((2 * (m - k)) + 1, m + 2 - k, k);

    private EsaNode64 DLeaf(long k) => Leaf((2 * (m - k)) + 2, (2 * m) + 5 - k, k);

    public EsaNode64 GetSuffixLink(EsaNode64 node)
    {
        if (node.Lb == node.Rb) throw new NotSupportedException("the walks never follow the suffix link of a leaf");
        if (node.Depth == 0) return Root;
        if (node.Lb == (2 * m) + 1) return Chain(m);
        return node.Depth == 1 ? Root : Chain(node.Depth - 1);
    }

    public bool TryGetChild(EsaNode64 node, int key, out EsaNode64 child)
    {
        child = EsaNode64.Null;
        if (node.Lb == node.Rb) return false;
        if (node.Depth == 0)
        {
            switch (key)
            {
                case 'a': child = Chain(1); return true;
                case 'b': child = B; return true;
                case 'c': child = Leaf((2 * m) + 3, m + 2, 0); return true;
                case 'd': child = Leaf((2 * m) + 4, (2 * m) + 5, 0); return true;
                case 'x': child = Leaf((2 * m) + 5, 0, 0); return true;
                case 'y': child = Leaf((2 * m) + 6, m + 3, 0); return true;
                default: return false;
            }
        }

        if (node.Lb == (2 * m) + 1)
        {
            if (key == 'c') child = Leaf((2 * m) + 1, 1, m + 1);
            else if (key == 'd') child = Leaf((2 * m) + 2, m + 4, m + 1);
            return !IsNull(child);
        }

        long k = node.Depth;
        if (key == 'a' && k < m) child = Chain(k + 1);
        else if (key == 'c') child = CLeaf(k);
        else if (key == 'd') child = DLeaf(k);
        return !IsNull(child);
    }

    public void GetChildren(EsaNode64 node, List<EsaNode64> children)
    {
        children.Clear();
        foreach (int key in Keys)
        {
            if (TryGetChild(node, key, out EsaNode64 child)) children.Add(child);
        }
    }

    public long FirstLeafRank(EsaNode64 node) => Math.Max(node.Lb, 1);

    public long LastLeafRank(EsaNode64 node) => node.Rb;

    public long LeafAt(long rank)
    {
        if (rank == 0) return Length;
        if (rank <= 2 * m)
        {
            long j = rank - 1;
            long k = m - (j / 2);
            return j % 2 == 0 ? m + 2 - k : (2 * m) + 5 - k;
        }

        return (rank - (2 * m)) switch
        {
            1 => 1,
            2 => m + 4,
            3 => m + 2,
            4 => (2 * m) + 5,
            5 => 0,
            _ => m + 3,
        };
    }

    public long FindAnyLeafPosition(EsaNode64 node) => LeafAt(FirstLeafRank(node));

    public long OccurrenceOf(EsaNode64 node) => node.Pos;
}

/// <summary>A query of the long-edge cells that is generated, so that it can be above 2^31 symbols: <c>lead</c> (0 or 1 symbols), <c>b</c>, <c>a^count</c>, the symbols of <c>tail</c>.</summary>
internal readonly struct LongEdgeQuery(char lead, long aCount, string tail) : IQuery
{
    private int Lead => lead == '\0' ? 0 : 1;

    public long Length => Lead + 1 + aCount + tail.Length;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int At(long index)
    {
        if (Lead == 1)
        {
            if (index == 0) return lead;
            index--;
        }

        if (index == 0) return 'b';
        return index <= aCount ? 'a' : tail[(int)(index - aCount - 1)];
    }

    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>One query of the long-edge cells with the answers in closed form (as functions of m), derived by hand and checked against the by-definition code and the real index at small m.</summary>
internal sealed record LongEdgeCase(string Name, char Lead, long ACount, string Tail, long Min, List<WideMatch> Mem, List<WideMatch> MumReference, List<WideMatch> MumBoth, List<WideMatch> Anchors, long LcsLength, long LcsQuery, long LcsText)
{
    internal string Query() => (Lead == '\0' ? string.Empty : Lead.ToString()) + "b" + new string('a', (int)ACount) + Tail;

    internal LongEdgeQuery Generated => new(Lead, ACount, Tail);

    /// <summary>The ends of the longest common substring in the query, with the one text position of each (every longest substring of these queries occurs once in the text).</summary>
    internal List<(long Query, long Text)> LcsEnds(long m) => Name switch
    {
        "y-b-a^m-d" => [(0, m + 3)],
        "x-b-a^m-dd" => [(0, 0), (1, m + 4)],
        "b-a^m-c" => [(0, 1)],
        _ => [(0, 0)],
    };

    /// <summary>The text of the navigator for the m, as a string (small m only).</summary>
    internal static string TextOf(long m) => "xb" + new string('a', (int)m) + "cyb" + new string('a', (int)m) + "d";

    /// <summary>
    /// The query <c>x b a^(m-1) b</c> (m = 2^32 in the cell): the start 0 stops at the last symbol, the start 1 lands inside the long edge at the offset m, which a narrowing to 32 bits turns into 0, where the edge holds
    /// <c>b</c>, the symbol that the query goes on with: a match that is one symbol too long, which no query at m = 2^31 can show (the offset then wraps to a negative one, which reads no symbol, as the true offset does not match either).
    /// </summary>
    internal static LongEdgeCase Offset(long m) => new("x-b-a^(m-1)-b", 'x', m - 1, "b", m,
        [new WideMatch(0, 0, m + 1), new WideMatch(m + 4, 1, m)], [new WideMatch(0, 0, m + 1)], [new WideMatch(0, 0, m + 1)], [new WideMatch(0, 0, m + 1)], m + 1, 0, 0);

    internal static IEnumerable<LongEdgeCase> All(long m)
    {
        // x b a^m c: the text's own prefix; the whole query is one match, b a^m of the second occurrence is the other
        yield return new LongEdgeCase("x-b-a^m-c", 'x', m, "c", m + 1,
            [new WideMatch(0, 0, m + 3), new WideMatch(m + 4, 1, m + 1)], [new WideMatch(0, 0, m + 3)], [new WideMatch(0, 0, m + 3)], [new WideMatch(0, 0, m + 3)], m + 3, 0, 0);
        // y b a^m d: the second half of the text
        yield return new LongEdgeCase("y-b-a^m-d", 'y', m, "d", m + 1,
            [new WideMatch(m + 3, 0, m + 3), new WideMatch(1, 1, m + 1)], [new WideMatch(m + 3, 0, m + 3)], [new WideMatch(m + 3, 0, m + 3)], [new WideMatch(m + 3, 0, m + 3)], m + 3, 0, m + 3);
        // x b a^m d d: the start 0 stops at the d (the text has c), the start 1 goes on through the other child of the long edge: the rescan after the link skips the whole long edge, the depth that it carries is used by every later start, and the second d separates a locus on the edge of the leaf from a locus on its parent
        yield return new LongEdgeCase("x-b-a^m-dd", 'x', m, "dd", m + 1,
            [new WideMatch(0, 0, m + 2), new WideMatch(m + 4, 1, m + 2)], [new WideMatch(0, 0, m + 2), new WideMatch(m + 4, 1, m + 2)], [new WideMatch(0, 0, m + 2), new WideMatch(m + 4, 1, m + 2)], [new WideMatch(0, 0, m + 2)], m + 2, 0, 0);
        // b a^m c: starts at the long edge itself (the locus is below it)
        yield return new LongEdgeCase("b-a^m-c", '\0', m, "c", m + 1,
            [new WideMatch(1, 0, m + 2), new WideMatch(m + 4, 0, m + 1)], [new WideMatch(1, 0, m + 2)], [new WideMatch(1, 0, m + 2)], [new WideMatch(1, 0, m + 2)], m + 2, 0, 1);
        // x b a^(m-1): the rescan after the link ends inside the long edge, with a remaining length of m
        yield return new LongEdgeCase("x-b-a^(m-1)", 'x', m - 1, string.Empty, m,
            [new WideMatch(0, 0, m + 1), new WideMatch(m + 4, 1, m)], [new WideMatch(0, 0, m + 1)], [new WideMatch(0, 0, m + 1)], [new WideMatch(0, 0, m + 1)], m + 1, 0, 0);
    }
}
