namespace SuffixTree.Esa;

/// <summary>
/// The maximal-exact-match walk of <c>SuffixTreeAlgorithms.FindMaximalExactMatches</c> as a state machine (work package S3.3): two loci per query start (the longest match and its prefix of the minimum length), the suffix link
/// of each, the leaves below the minimum-length locus tested for left-maximality. <see cref="Run{TQuery, TSink}"/> decides every start whose match ends inside the symbols available; a start whose match touches the end of the symbols
/// available is <b>undecided</b> (right-maximality needs the next symbol) unless the call is final, and the state (the start, both loci, the symbol before the start) is kept for the next call. Query indices are those of the whole query;
/// the query offset of a stream is added when a match is handed to the sink.
/// </summary>
internal sealed class MemWalk<TNode, TNav>
    where TNav : struct, IWideNavigator<TNode>
{
    private readonly long _min;
    private readonly MatchOrder _order;
    private readonly long _offset;
    private readonly List<TNode> _children = [];
    private TNav _nav;
    private long _s;
    private int _left = -1;
    private TNode _mNode;
    private TNode _mEdge;
    private long _mOffset;
    private long _mLen;
    private long _mDepth;
    private TNode _pNode;
    private TNode _pEdge;
    private long _pOffset;
    private long _pLen;
    private long _pDepth;
    private long[] _hitR = new long[16];
    private long[] _hitLength = new long[16];
    private int _hits;

    internal MemWalk(TNav nav, long minLength, MatchOrder order, long queryOffset)
    {
        _nav = nav;
        _min = minLength;
        _order = order;
        _offset = queryOffset;
        _mNode = nav.Root;
        _mEdge = nav.NullNode;
        _pNode = nav.Root;
        _pEdge = nav.NullNode;
    }

    /// <summary>The first query index that the walk has not read: the symbols before it that are still needed are the matched part, which the text holds.</summary>
    internal long NextUnread => _s + _mLen;

    /// <summary>
    /// Walks the symbols available (<paramref name="query"/>), handing the decided matches to <paramref name="sink"/>. The state of the walk is read into locals for the duration of the call and written back at each exit (a
    /// local that the steps take by reference is not a field of an object, so the steps can keep it in a register); nothing else differs from keeping it in the fields.
    /// </summary>
    internal void Run<TQuery, TSink>(ref TQuery query, bool final, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        long n = query.Length;
        long s = _s;
        int left = _left;
        TNav nav = _nav;
        TNode mNode = _mNode, mEdge = _mEdge, pNode = _pNode, pEdge = _pEdge;
        long mOffset = _mOffset, mLen = _mLen, mDepth = _mDepth, pOffset = _pOffset, pLen = _pLen, pDepth = _pDepth;
        while (s < n)
        {
            WideOps.Extend<TNode, TNav, TQuery>(ref nav, ref query, s, n - s, ref mNode, ref mEdge, ref mOffset, ref mLen, ref mDepth);
            if (!final && s + mLen == n) break;
            if (mLen > 0) query.Matched(s, WideOps.Occurrence<TNode, TNav>(ref nav, mNode, mEdge), mLen);
            WideOps.Extend<TNode, TNav, TQuery>(ref nav, ref query, s, Math.Min(mLen, _min), ref pNode, ref pEdge, ref pOffset, ref pLen, ref pDepth);
            if (mLen >= _min) Emit(ref nav, ref query, ref sink, s, left, mLen, pNode, pEdge, pDepth);
            int here = query.At(s);
            if (mLen > 0) WideOps.FollowLinkAndRescan<TNode, TNav, TQuery>(ref nav, ref query, s + mLen, ref mNode, ref mEdge, ref mOffset, ref mLen, ref mDepth);
            if (pLen > 0) WideOps.FollowLinkAndRescan<TNode, TNav, TQuery>(ref nav, ref query, s + pLen, ref pNode, ref pEdge, ref pOffset, ref pLen, ref pDepth);
            left = here;
            s++;
        }

        _s = s;
        _left = left;
        _mNode = mNode;
        _mEdge = mEdge;
        _pNode = pNode;
        _pEdge = pEdge;
        _mOffset = mOffset;
        _mLen = mLen;
        _mDepth = mDepth;
        _pOffset = pOffset;
        _pLen = pLen;
        _pDepth = pDepth;
    }

    private void Emit<TQuery, TSink>(ref TNav nav, ref TQuery query, ref TSink sink, long s, int left, long mLen, TNode pNode, TNode pEdge, long pDepth)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        bool inEdge = !nav.IsNull(pEdge);
        TNode y = inEdge ? pEdge : pNode;
        long yStart = inEdge ? pDepth : pDepth - nav.LengthOf(pNode);
        long yEnd = yStart + nav.LengthOf(y);
        _hits = 0;
        while (mLen > yEnd)
        {
            int pathSymbol = query.At(s + yEnd);
            nav.GetChildren(y, _children);
            for (int i = 0; i < _children.Count; i++)
            {
                TNode child = _children[i];
                if (nav.GetEdgeSymbol(child, 0) == pathSymbol) continue;
                AddLeftMaximal(ref nav, child, yEnd, s, left, ref sink);
            }

            nav.TryGetChild(y, pathSymbol, out TNode next);
            y = next;
            yStart = yEnd;
            yEnd = yStart + nav.LengthOf(y);
        }

        AddLeftMaximal(ref nav, y, mLen, s, left, ref sink);
        if (_order == MatchOrder.TextPosition) Flush(s, ref sink);
    }

    /// <summary>The leaves below <paramref name="node"/> that are left-maximal (the start is 0, the leaf is the start of the text, or the symbols before them differ), each with the match length <paramref name="length"/>.</summary>
    private void AddLeftMaximal<TSink>(ref TNav nav, TNode node, long length, long s, int left, ref TSink sink)
        where TSink : struct, IMatchSink
    {
        long last = nav.LastLeafRank(node);
        for (long rank = nav.FirstLeafRank(node); rank <= last; rank++)
        {
            long r = nav.LeafAt(rank);
            if (left >= 0 && r != 0 && nav.TextAt(r - 1) == left) continue;
            if (_order == MatchOrder.SuffixArray) sink.Add(r, _offset + s, length);
            else Push(s, r, length);
        }
    }

    private void Push(long s, long r, long length)
    {
        if (_hits == _hitR.Length) Grow(s);
        _hitR[_hits] = r;
        _hitLength[_hits] = length;
        _hits++;
    }

    private void Grow(long s)
    {
        if (_hits >= WideMatching.MaxSortedHitsPerStart)
            throw new NotSupportedException($"the query start {_offset + s} has more than {WideMatching.MaxSortedHitsPerStart} matches, more than the sorted buffer of MatchOrder.TextPosition holds; ask for MatchOrder.SuffixArray (no buffer) or raise the minimum length");
        int size = (int)Math.Min(WideMatching.MaxSortedHitsPerStart, (long)_hitR.Length * 2);
        Array.Resize(ref _hitR, size);
        Array.Resize(ref _hitLength, size);
    }

    private void Flush<TSink>(long s, ref TSink sink)
        where TSink : struct, IMatchSink
    {
        if (_hits > 1) Array.Sort(_hitR, _hitLength, 0, _hits);
        for (int i = 0; i < _hits; i++) sink.Add(_hitR[i], _offset + s, _hitLength[i]);
    }
}

/// <summary>One reference-unique candidate of a MUM walk.</summary>
internal readonly record struct MumCandidate(long Text, long Query, long Length);

/// <summary>
/// The maximal-unique-match walk of <c>SuffixTreeAlgorithms.FindMaximalUniqueMatches</c> as a state machine (work package S3.3): one locus per query start; a candidate is the longest match when its locus lies on a leaf edge (the
/// string occurs once in the text) and it is left-maximal. <see cref="MumUniqueness.Reference"/> hands the candidates to the sink as they are decided; <see cref="MumUniqueness.Both"/> keeps them (24 bytes each) and, at
/// <see cref="Finish{TSink}"/>, keeps those whose text interval does not lie inside another candidate's (the sweep of MUMmer 3, <c>mumuniqueinquery</c>).
/// </summary>
internal sealed class MumWalk<TNode, TNav>
    where TNav : struct, IWideNavigator<TNode>
{
    private readonly long _min;
    private readonly MumUniqueness _uniqueness;
    private readonly long _offset;
    private readonly List<MumCandidate> _candidates = [];
    private TNav _nav;
    private long _s;
    private int _left = -1;
    private TNode _node;
    private TNode _edge;
    private long _edgeOffset;
    private long _len;
    private long _depth;

    internal MumWalk(TNav nav, long minLength, MumUniqueness uniqueness, long queryOffset)
    {
        _nav = nav;
        _min = minLength;
        _uniqueness = uniqueness;
        _offset = queryOffset;
        _node = nav.Root;
        _edge = nav.NullNode;
    }

    /// <summary>The first query index that the walk has not read.</summary>
    internal long NextUnread => _s + _len;

    internal void Run<TQuery, TSink>(ref TQuery query, bool final, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        long n = query.Length;
        while (_s < n)
        {
            WideOps.Extend<TNode, TNav, TQuery>(ref _nav, ref query, _s, n - _s, ref _node, ref _edge, ref _edgeOffset, ref _len, ref _depth);
            if (!final && _s + _len == n) return;
            if (_len > 0) query.Matched(_s, WideOps.Occurrence<TNode, TNav>(ref _nav, _node, _edge), _len);
            if (_len >= _min && !_nav.IsNull(_edge) && _nav.GetEdgeSymbol(_edge, _nav.LengthOf(_edge) - 1) < 0)
            {
                long r = _nav.FindAnyLeafPosition(_edge);
                if (r >= 0 && (_left < 0 || r == 0 || _nav.TextAt(r - 1) != _left))
                {
                    if (_uniqueness == MumUniqueness.Reference) sink.Add(r, _offset + _s, _len);
                    else _candidates.Add(new MumCandidate(r, _offset + _s, _len));
                }
            }

            int here = query.At(_s);
            if (_len > 0) WideOps.FollowLinkAndRescan<TNode, TNav, TQuery>(ref _nav, ref query, _s + _len, ref _node, ref _edge, ref _edgeOffset, ref _len, ref _depth);
            _left = here;
            _s++;
        }
    }

    /// <summary>For <see cref="MumUniqueness.Both"/>: the sweep over the candidates of the whole query, the survivors in the order of the query position and then the text position.</summary>
    internal void Finish<TSink>(ref TSink sink)
        where TSink : struct, IMatchSink
    {
        if (_uniqueness != MumUniqueness.Both || _candidates.Count == 0) return;
        List<MumCandidate> mums = KeepUniqueInQuery(_candidates);
        mums.Sort(static (a, b) => a.Query != b.Query ? a.Query.CompareTo(b.Query) : a.Text.CompareTo(b.Text));
        foreach (MumCandidate m in mums) sink.Add(m.Text, m.Query, m.Length);
    }

    private static List<MumCandidate> KeepUniqueInQuery(List<MumCandidate> c)
    {
        c.Sort(static (a, b) => a.Text != b.Text ? a.Text.CompareTo(b.Text) : b.Length.CompareTo(a.Length));
        var kept = new List<MumCandidate>();
        long rightmost = -1;
        bool ignorePrevious = false;
        for (int i = 0; i < c.Count; i++)
        {
            bool ignoreCurrent = false;
            long currentRight = c[i].Text + c[i].Length - 1;
            if (rightmost > currentRight)
            {
                ignoreCurrent = true;
            }
            else if (rightmost == currentRight)
            {
                ignoreCurrent = true;
                if (!ignorePrevious && c[i - 1].Text == c[i].Text) ignorePrevious = true;
            }
            else
            {
                rightmost = currentRight;
            }

            if (i > 0 && !ignorePrevious) kept.Add(c[i - 1]);
            ignorePrevious = ignoreCurrent;
        }

        if (!ignorePrevious) kept.Add(c[^1]);
        return kept;
    }
}

/// <summary>
/// The anchor walk of <c>SuffixTreeAlgorithms.FindExactMatchAnchors</c> as a state machine (work package S3.3): the matching statistic at every query end, one anchor per maximal run of at least the minimum length, at its first
/// peak. It reads every symbol once, so a chunk is never undecided; the peak of the run in progress is carried to the next chunk.
/// </summary>
internal sealed class AnchorWalk<TNode, TNav>
    where TNav : struct, IWideNavigator<TNode>
{
    private readonly long _min;
    private readonly long _offset;
    private TNav _nav;
    private long _i;
    private TNode _node;
    private TNode _edge;
    private long _edgeOffset;
    private long _len;
    private long _depth;
    private long _peakLen;
    private long _peakEnd = -1;
    private TNode _peakNode;

    internal AnchorWalk(TNav nav, long minLength, long queryOffset)
    {
        _nav = nav;
        _min = minLength;
        _offset = queryOffset;
        _node = nav.Root;
        _edge = nav.NullNode;
        _peakNode = nav.NullNode;
    }

    /// <summary>The first query index that the walk has not read.</summary>
    internal long NextUnread => _i;

    internal void Run<TQuery, TSink>(ref TQuery query, ref TSink sink)
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchSink
    {
        long n = query.Length;
        for (; _i < n; _i++)
        {
            WideOps.Advance<TNode, TNav, TQuery>(ref _nav, ref query, _i, ref _node, ref _edge, ref _edgeOffset, ref _len, ref _depth);
            if (_len >= _min)
            {
                if (_len > _peakLen)
                {
                    _peakLen = _len;
                    _peakEnd = _i;
                    _peakNode = _nav.IsNull(_edge) ? _node : _edge;
                }
            }
            else if (_peakLen >= _min)
            {
                EmitPeak(ref sink);
                _peakLen = 0;
                _peakEnd = -1;
                _peakNode = _nav.NullNode;
            }
        }
    }

    /// <summary>Emits the run that was in progress at the end of the query.</summary>
    internal void Finish<TSink>(ref TSink sink)
        where TSink : struct, IMatchSink
    {
        if (_peakLen >= _min && !_nav.IsNull(_peakNode)) EmitPeak(ref sink);
        _peakLen = 0;
        _peakNode = _nav.NullNode;
    }

    private void EmitPeak<TSink>(ref TSink sink)
        where TSink : struct, IMatchSink
    {
        long refPos = _nav.FindAnyLeafPosition(_peakNode);
        if (refPos >= 0) sink.Add(refPos, _offset + _peakEnd - _peakLen + 1, _peakLen);
    }
}

/// <summary>The first longest common substring of the text and the query so far, as a state machine (the first pass of the longest-common-substring family and the stream kind <see cref="MatchKind.LongestCommonSubstring"/>).</summary>
internal sealed class LcsWalk<TNode, TNav>
    where TNav : struct, IWideNavigator<TNode>
{
    private readonly long _offset;
    private TNav _nav;
    private long _i;
    private TNode _node;
    private TNode _edge;
    private long _edgeOffset;
    private long _len;
    private long _depth;
    private long _best;
    private long _bestEnd = -1;
    private long _bestText = -1;

    internal LcsWalk(TNav nav, long queryOffset)
    {
        _nav = nav;
        _offset = queryOffset;
        _node = nav.Root;
        _edge = nav.NullNode;
    }

    /// <summary>The first query index that the walk has not read.</summary>
    internal long NextUnread => _i;

    internal void Run<TQuery>(ref TQuery query)
        where TQuery : struct, IQuery, allows ref struct
    {
        long n = query.Length;
        for (; _i < n; _i++)
        {
            WideOps.Advance<TNode, TNav, TQuery>(ref _nav, ref query, _i, ref _node, ref _edge, ref _edgeOffset, ref _len, ref _depth);
            if (_len > _best)
            {
                _best = _len;
                _bestEnd = _i;
                _bestText = _nav.FindAnyLeafPosition(_nav.IsNull(_edge) ? _node : _edge);
            }
        }
    }

    /// <summary>The first longest common substring: its length, its start in the query and one occurrence in the text; <c>(0, -1, -1)</c> when there is none.</summary>
    internal LcsSummary Result => _best == 0 ? new LcsSummary(0, -1, -1) : new LcsSummary(_best, _offset + _bestEnd - _best + 1, _bestText);
}

/// <summary>The first longest common substring: the length, the start in the query and one text position (<c>(0, -1, -1)</c> when the text and the query share no letter).</summary>
/// <param name="Length">The length.</param>
/// <param name="QueryStart">The start in the query.</param>
/// <param name="TextPosition">One occurrence in the text.</param>
internal readonly record struct LcsSummary(long Length, long QueryStart, long TextPosition);
