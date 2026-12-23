using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The locus of a match in the walk of the matching statistics (work package S3.4): the lcp-interval <c>[Lo, Hi]</c> of the lowest explicit node at or below the match (the root <c>[0, n]</c> for the empty match), its string depth
/// (a leaf counts the terminator: <c>n - Pos + 1</c>), <c>Pos = SA[Lo]</c> (an occurrence of the string of the node, read for the symbols of an edge) and whether the node is the last child of its parent (the child table is read by it).
/// </summary>
internal struct MsLocus(long lo, long hi, long depth, long pos, bool lastChild)
{
    internal long Lo = lo;
    internal long Hi = hi;
    internal long Depth = depth;
    internal long Pos = pos;
    internal bool LastChild = lastChild;

    /// <summary>The root of a text of <paramref name="n"/> symbols.</summary>
    internal static MsLocus Root(long n) => new(0, n, 0, n, true);
}

/// <summary>
/// What the one loop of the matching statistics reads of the index (work package S3.4): the symbols of the text, the child of a node by a symbol, and the suffix link of a locus, which is the kernel (c2) of ADR-001 section 5 with the threshold
/// <c>t</c>: <c>a = Psi(lo)</c>, <c>b = Psi(hi)</c>, the interval of value <c>t</c> around them from <c>PrevLess</c> and <c>NextLess</c> of the pyramid of the LCP array (no explicit node, no rescan). Every number is a <see cref="long"/>; two
/// structs implement it, one over the 32-bit views of an index that <see cref="EsaIndex.IsNarrow"/> says the 32-bit navigator serves, one over the long views (<see cref="EsaNavigator64"/>, <see cref="PosSource"/>, <see cref="ILcpRanges"/>) that
/// serve every index and are the only ones above 2^31 - 1 symbols.
/// </summary>
internal interface IMsNavigator
{
    /// <summary>The number of symbols n of the text.</summary>
    long TextLength { get; }

    /// <summary>The symbol of the text at a position, -1 at and beyond the end.</summary>
    int TextAt(long position);

    /// <summary>The child of the node whose edge starts with <paramref name="key"/>; false when there is none (a leaf has no child).</summary>
    bool TryChild(in MsLocus node, int key, out MsLocus child);

    /// <summary>
    /// The locus of the string without its first symbol: <paramref name="node"/> is the locus of a string of <paramref name="t"/> + 1 symbols (<paramref name="t"/> at least 1), the result the locus of the suffix of <paramref name="t"/> symbols.
    /// A container is untrusted: PSI, the suffix array and the pyramid are checked where they are read.
    /// </summary>
    /// <exception cref="InvalidDataException">The container is damaged where the link reads it.</exception>
    void Link(in MsLocus node, long t, out MsLocus target);
}

/// <summary>The walk over the 32-bit views: the navigator of S1 (<see cref="EsaNavigator"/>) for the children, the pack's <see cref="LcpPyramid"/> for the borders, the numbers widened at this boundary.</summary>
internal readonly struct NarrowMsNavigator : IMsNavigator
{
    private const string Member = "matching statistics";

    private readonly EsaNavigator _nav;
    private readonly EsaNavigationPack _pack;
    private readonly LcpPyramid _pyramid;
    private readonly SaView _sa;
    private readonly ChildTable _child;
    private readonly CompactLcp _lcp;
    private readonly EsaText _text;
    private readonly int _n;
    private readonly bool _mapped;
    private readonly bool _verifyPsi;

    internal NarrowMsNavigator(EsaIndex index)
    {
        ArgumentNullException.ThrowIfNull(index);
        _nav = new EsaNavigator(index);
        _pack = index.Navigation;
        _pyramid = _pack.Pyramid;
        _sa = index.Sa;
        _child = index.Child;
        _lcp = index.Lcp;
        _text = index.TextView;
        _n = index.Length;
        _mapped = index.IsMapped;
        _verifyPsi = _mapped && _pack.UsesPsi && index.NavigationSections().IsChecked;
    }

    /// <inheritdoc />
    public long TextLength
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _n;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int TextAt(long position) => (ulong)position < (ulong)_n ? _text[(int)position] : -1;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryChild(in MsLocus node, int key, out MsLocus child)
    {
        if (_nav.TryGetChild(new EsaNode((int)node.Lo, (int)node.Hi, (int)node.Depth, 0, (int)node.Pos, node.LastChild), key, out EsaNode c))
        {
            child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);
            return true;
        }

        child = default;
        return false;
    }

    /// <inheritdoc />
    public void Link(in MsLocus node, long t, out MsLocus target)
    {
        int lo = (int)node.Lo, hi = (int)node.Hi;
        int a = (int)_pack.Psi(lo, Member);
        int b = lo == hi ? a : (int)_pack.Psi(hi, Member);
        if (_mapped && ((uint)a > (uint)_n || (uint)b > (uint)_n || b < a)) throw Damaged();
        if (_verifyPsi && (_sa[a] != (int)node.Pos + 1 || _sa[b] != _sa[hi] + 1)) throw Damaged();
        _pyramid.Borders(a, b, (int)t, out int left, out int right, out int leftValue, out int rightValue);
        int parentDepth = Math.Max(leftValue, rightValue);
        if (_mapped && (parentDepth >= t || (uint)left > (uint)_n)) throw Damaged();
        int pos = _sa[left];
        if (_mapped && (uint)pos > (uint)_n) throw Damaged();
        bool lastChild = leftValue > rightValue;
        int last = right - 1;
        int depth;
        if (left == last)
        {
            depth = _n - pos + 1;
        }
        else
        {
            int first = _child.FirstLIndex(left, last, lastChild);
            if (_mapped && (first <= left || first > last)) throw Damaged();
            depth = _lcp[first];
            if (_mapped && depth < t) throw Damaged();
        }

        target = new MsLocus(left, last, depth, pos, lastChild);
    }

    private static InvalidDataException Damaged() => new("a node of the container's tree has no suffix link in the inverse suffix array or in PSI: the file is damaged");
}

/// <summary>The walk over the long views (<see cref="EsaNavigator64"/>, <see cref="PosSource"/>, the child cells, <see cref="ILcpRanges"/>): nothing is narrowed anywhere, so it serves every index and a text of any size.</summary>
internal readonly struct LongMsNavigator : IMsNavigator
{
    private const string Member = "matching statistics";

    private readonly EsaNavigator64 _nav;
    private readonly EsaNavigationPack _pack;
    private readonly ILcpRanges _ranges;
    private readonly PosSource _sa;
    private readonly IWideCells _cells;
    private readonly ILetters _text;
    private readonly long _n;
    private readonly bool _mapped;
    private readonly bool _verifyPsi;

    /// <summary>The walk over sources (an index, or the generated sections of a test).</summary>
    /// <param name="nav">The long navigator (the children).</param>
    /// <param name="pack">The pack (PSI, or the inverse suffix array, and the ranges).</param>
    /// <param name="cells">The first l-index of an interval and the LCP value at it (the depth of an interval).</param>
    /// <param name="sa">The suffix array, <c>n + 1</c> entries.</param>
    /// <param name="text">The text.</param>
    /// <param name="n">The length of the text.</param>
    /// <param name="mapped">True when the sources are untrusted (a container, generated readers of a test).</param>
    /// <param name="verifyPsi">True when PSI is read in place and each entry is verified against the suffix array.</param>
    internal LongMsNavigator(EsaNavigator64 nav, EsaNavigationPack pack, IWideCells cells, PosSource sa, ILetters text, long n, bool mapped, bool verifyPsi)
    {
        _nav = nav;
        _pack = pack;
        _ranges = pack.Ranges;
        _cells = cells;
        _sa = sa;
        _text = text;
        _n = n;
        _mapped = mapped;
        _verifyPsi = verifyPsi && pack.UsesPsi;
    }

    /// <inheritdoc />
    public long TextLength => _n;

    /// <inheritdoc />
    public int TextAt(long position) => (ulong)position < (ulong)_n ? _text.At(position) : -1;

    /// <inheritdoc />
    public bool TryChild(in MsLocus node, int key, out MsLocus child)
    {
        if (_nav.TryChild(new EsaNode64(node.Lo, node.Hi, node.Depth, 0, node.Pos, node.LastChild), key, out EsaNode64 c))
        {
            child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);
            return true;
        }

        child = default;
        return false;
    }

    /// <inheritdoc />
    public void Link(in MsLocus node, long t, out MsLocus target)
    {
        long a = _pack.Psi(node.Lo, Member);
        long b = node.Lo == node.Hi ? a : _pack.Psi(node.Hi, Member);
        if (_mapped && (a > _n || b < a || b > _n)) throw Damaged();
        if (_verifyPsi && (_sa[a] != node.Pos + 1 || _sa[b] != _sa[node.Hi] + 1)) throw Damaged();
        _ranges.Borders(a, b, t, out long left, out long right, out long leftValue, out long rightValue);
        long parentDepth = Math.Max(leftValue, rightValue);
        if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();
        long pos = _sa[left];
        if (_mapped && (ulong)pos > (ulong)_n) throw Damaged();
        bool lastChild = leftValue > rightValue;
        long last = right - 1;
        long depth;
        if (left == last)
        {
            depth = _n - pos + 1;
        }
        else
        {
            long first = _cells.First(left, last, lastChild);
            if (_mapped && (first <= left || first > last)) throw Damaged();
            depth = _cells.Depth(first);
            if (_mapped && depth < t) throw Damaged();
        }

        target = new MsLocus(left, last, depth, pos, lastChild);
    }

    private static InvalidDataException Damaged() => new("a node of the container's tree has no suffix link in the inverse suffix array or in PSI: the file is damaged");
}

/// <summary>The navigators of an index for the matching statistics.</summary>
internal static class MsNavigators
{
    /// <summary>True when the 32-bit views serve the index (<see cref="EsaIndex.IsNarrow"/>).</summary>
    internal static bool UsesNarrow(EsaIndex index) => index.IsNarrow;

    /// <summary>The walk over the 32-bit views, for an index that they serve.</summary>
    /// <exception cref="NotSupportedException">The pack cannot link (a container without PSI above the limit of the heap array).</exception>
    internal static NarrowMsNavigator Narrow(EsaIndex index) => new(index);

    /// <summary>The walk over the long views, for any index.</summary>
    /// <exception cref="NotSupportedException">The container has no PSI and more than <see cref="EsaNavigationPack.PackHeapLimit"/> symbols.</exception>
    internal static LongMsNavigator Long(EsaIndex index)
    {
        ArgumentNullException.ThrowIfNull(index);
        EsaNavigationPack pack = index.Navigation;
        var nav = new EsaNavigator64(index);
        bool verify = index.IsMapped && pack.UsesPsi && index.NavigationSections().IsChecked;
        return new LongMsNavigator(nav, pack, new ChildTableCells(index.Child, index.Lcp), PosSource.Of(index.Sa), new EsaLetters(index.TextView), index.TextLength, index.IsMapped, verify);
    }
}
