using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The navigator of the 64-bit copies of the generic algorithms (work package S3.3): the members of <see cref="ISuffixTreeNavigator{TNode}"/> with every number a <see cref="long"/> and the leaves read by rank, so that no list of
/// leaves is built. Two structs implement it, one over the 32-bit navigator of S1 (an index that the 32-bit forms hold: the numbers are widened at this boundary) and one over the long navigator <see cref="EsaNavigator64"/> (every
/// index, the only one for a text above 2^31 - 1 symbols); the engine (<see cref="WideEngine"/>) is generic over it, as <c>SuffixTreeAlgorithms</c> is over <see cref="ISuffixTreeNavigator{TNode}"/>.
/// </summary>
internal interface IWideNavigator<TNode>
{
    /// <summary>The root.</summary>
    TNode Root { get; }

    /// <summary>The node that means no node.</summary>
    TNode NullNode { get; }

    /// <summary>True for the null node.</summary>
    bool IsNull(TNode node);

    /// <summary>True for the root.</summary>
    bool IsRoot(TNode node);

    /// <summary>The symbol of the text at a position, -1 at and beyond the end.</summary>
    int TextAt(long position);

    /// <summary>The symbol at <paramref name="offset"/> of the edge into <paramref name="node"/>, -1 for the terminator.</summary>
    int GetEdgeSymbol(TNode node, long offset);

    /// <summary>The length of the edge into <paramref name="node"/>.</summary>
    long LengthOf(TNode node);

    /// <summary>The suffix link.</summary>
    TNode GetSuffixLink(TNode node);

    /// <summary>The child whose edge starts with <paramref name="key"/>.</summary>
    bool TryGetChild(TNode node, int key, out TNode child);

    /// <summary>Replaces the contents of <paramref name="children"/> with the children of <paramref name="node"/>.</summary>
    void GetChildren(TNode node, List<TNode> children);

    /// <summary>The first suffix-array rank below the node that is a position of the text (rank 0 is the empty suffix).</summary>
    long FirstLeafRank(TNode node);

    /// <summary>The last suffix-array rank below the node.</summary>
    long LastLeafRank(TNode node);

    /// <summary>The suffix-array entry at a rank (a text position; an entry of a container that is no position is damage).</summary>
    long LeafAt(long rank);

    /// <summary>One text position below the node (-1 if there is none).</summary>
    long FindAnyLeafPosition(TNode node);

    /// <summary>A text position at which the label of the node occurs (not meaningful for the root).</summary>
    long OccurrenceOf(TNode node);
}

/// <summary>The navigator of S1 (<see cref="EsaNavigator"/>) as an <see cref="IWideNavigator{TNode}"/>: the index is one that the 32-bit forms hold, so every number fits and is widened here.</summary>
internal readonly struct NarrowWideNavigator : IWideNavigator<EsaNode>
{
    private readonly EsaNavigator _nav;
    private readonly EsaText _text;
    private readonly SaView _sa;
    private readonly int _n;
    private readonly bool _vet;

    internal NarrowWideNavigator(EsaIndex index)
    {
        ArgumentNullException.ThrowIfNull(index);
        _nav = index.CreateNavigator();
        _text = index.TextView;
        _sa = index.Sa;
        _n = index.Length;
        _vet = index.IsMapped;
    }

    /// <inheritdoc />
    public EsaNode Root
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _nav.Root;
    }

    /// <inheritdoc />
    public EsaNode NullNode
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => EsaNode.Null;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNull(EsaNode node) => node.Lb < 0;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRoot(EsaNode node) => node.Depth == 0;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int TextAt(long position) => (ulong)position < (ulong)_n ? _text[(int)position] : -1;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetEdgeSymbol(EsaNode node, long offset) => _nav.GetEdgeSymbol(node, (int)offset);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public long LengthOf(EsaNode node) => _nav.LengthOf(node);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public EsaNode GetSuffixLink(EsaNode node) => _nav.GetSuffixLink(node);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetChild(EsaNode node, int key, out EsaNode child) => _nav.TryGetChild(node, key, out child);

    /// <inheritdoc />
    public void GetChildren(EsaNode node, List<EsaNode> children) => _nav.GetChildren(node, children);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public long FirstLeafRank(EsaNode node) => Math.Max(node.Lb, 1);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public long LastLeafRank(EsaNode node) => node.Rb;

    /// <inheritdoc />
    public long LeafAt(long rank)
    {
        long entry = _sa[rank];
        if (_vet && (ulong)entry >= (ulong)_n) throw new InvalidDataException($"the suffix array holds {entry}, which is no position of a text of {_n} symbols: the file is damaged");
        return entry;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public long FindAnyLeafPosition(EsaNode node) => _nav.FindAnyLeafPosition(node, 0);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public long OccurrenceOf(EsaNode node) => node.Pos;
}

/// <summary>The long navigator (<see cref="EsaNavigator64"/>, <see cref="PosSource"/>, <see cref="ILetters"/>) as an <see cref="IWideNavigator{TNode}"/>: nothing is narrowed anywhere, so it serves every index and a text of any size.</summary>
internal readonly struct LongWideNavigator : IWideNavigator<EsaNode64>
{
    private readonly EsaNavigator64 _nav;
    private readonly PosSource _sa;
    private readonly ILetters _text;
    private readonly long _n;
    private readonly bool _mapped;

    /// <summary>The navigator over sources.</summary>
    /// <param name="nav">The long navigator.</param>
    /// <param name="sa">The suffix array, <c>n + 1</c> entries.</param>
    /// <param name="text">The text.</param>
    /// <param name="n">The length of the text.</param>
    /// <param name="mapped">True when the sources are untrusted (a container, generated readers of a test): an entry that is no position is <see cref="InvalidDataException"/>.</param>
    internal LongWideNavigator(EsaNavigator64 nav, PosSource sa, ILetters text, long n, bool mapped)
    {
        _nav = nav;
        _sa = sa;
        _text = text;
        _n = n;
        _mapped = mapped;
    }

    /// <inheritdoc />
    public EsaNode64 Root => _nav.Root;

    /// <inheritdoc />
    public EsaNode64 NullNode => EsaNode64.Null;

    /// <inheritdoc />
    public bool IsNull(EsaNode64 node) => node.Lb < 0;

    /// <inheritdoc />
    public bool IsRoot(EsaNode64 node) => node.Depth == 0;

    /// <inheritdoc />
    public int TextAt(long position) => (ulong)position < (ulong)_n ? _text.At(position) : -1;

    /// <inheritdoc />
    public int GetEdgeSymbol(EsaNode64 node, long offset) => TextAt(node.Pos + node.ParentDepth + offset);

    /// <inheritdoc />
    public long LengthOf(EsaNode64 node)
    {
        if (_mapped && node.Lb < 0) throw new InvalidDataException("the tree of the container has no child where its text and tables say there must be one: the file is damaged");
        return node.Depth - node.ParentDepth;
    }

    /// <inheritdoc />
    public EsaNode64 GetSuffixLink(EsaNode64 node) => _nav.SuffixLink(in node);

    /// <inheritdoc />
    public bool TryGetChild(EsaNode64 node, int key, out EsaNode64 child) => _nav.TryChild(in node, key, out child);

    /// <inheritdoc />
    public void GetChildren(EsaNode64 node, List<EsaNode64> children)
    {
        children.Clear();
        var sink = new ListSink(children);
        _ = _nav.Children(in node, ref sink);
    }

    /// <inheritdoc />
    public long FirstLeafRank(EsaNode64 node) => Math.Max(node.Lb, 1);

    /// <inheritdoc />
    public long LastLeafRank(EsaNode64 node) => node.Rb;

    /// <inheritdoc />
    public long LeafAt(long rank)
    {
        long entry = _sa[rank];
        if (_mapped && (ulong)entry >= (ulong)_n) throw new InvalidDataException($"the suffix array holds {entry}, which is no position of a text of {_n} symbols: the file is damaged");
        return entry;
    }

    /// <inheritdoc />
    public long FindAnyLeafPosition(EsaNode64 node)
    {
        if (node.Lb == 0) return node.Rb >= 1 ? LeafAt(1) : -1;
        return node.Pos;
    }

    /// <inheritdoc />
    public long OccurrenceOf(EsaNode64 node) => node.Pos;
}

/// <summary>The navigators of an index for the 64-bit copies.</summary>
internal static class WideNavigators
{
    /// <summary>The navigator over the 32-bit navigator of S1, for an index that the 32-bit forms hold (<see cref="EsaIndex.IsNarrow"/>).</summary>
    internal static NarrowWideNavigator Narrow(EsaIndex index) => new(index);

    /// <summary>The navigator over the long navigator, for any index.</summary>
    /// <exception cref="NotSupportedException">The index is a container without PSI that cannot link.</exception>
    internal static LongWideNavigator Long(EsaIndex index)
    {
        ArgumentNullException.ThrowIfNull(index);
        var nav = new EsaNavigator64(index);
        nav.Pack.EnsureLinkable();
        return new LongWideNavigator(nav, PosSource.Of(index.Sa), new EsaLetters(index.TextView), index.TextLength, index.IsMapped);
    }

    /// <summary>The navigator that serves the index: the widened 32-bit one where the 32-bit forms hold it, the long one otherwise.</summary>
    internal static bool UsesNarrow(EsaIndex index) => index.IsNarrow;
}
