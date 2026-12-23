namespace SuffixTree.Esa;

/// <summary>
/// The exact-match anchors as a sink over the matching statistics (work package S3.4, ADR-006 "The streaming-anchor use"): <c>FindExactMatchAnchors</c> is by definition a filter over the matching statistics, so it needs no array and no walk of
/// its own. Let <c>ms[i]</c> be the start-indexed statistic of <see cref="IMatchingStatisticsSink"/> and <c>R(i) = i + ms[i]</c>, the right end of the match of the start <c>i</c>; <c>R</c> never decreases. The end-indexed statistic <c>e(j)</c> (the length
/// of the longest suffix of <c>q[0..j]</c> that occurs in the text) is <c>j + 1 - i</c> for the ends <c>j + 1</c> in <c>(R(i - 1), R(i)]</c>, a segment that ends in the value <c>ms[i]</c> at the start <c>i</c> that advances the right end. A maximal run
/// of ends with <c>e >= minLength</c> goes on across such a start exactly when <c>R(i - 1) + 1 - i >= minLength</c>, and its peaks are the values <c>ms[i]</c> at the starts that advance the right end: the sink keeps the first start of the largest
/// value of the run in progress and hands it to the inner sink when the run ends, <b>one anchor per maximal run at its first peak</b>, the text position being the first rank of the interval of the peak read through the suffix array (what the production
/// anchors report). <b>The memory a caller bounds:</b> the sink is a handful of fields and keeps no array, whatever the query or the number of anchors; the inner sink is the caller's.
/// <para>Use it as the sink of a <see cref="MatchingStatistics.Stream{TSink}(EsaSuffixTree, ReadOnlySpan{char}, ref TSink)"/> call or of a <see cref="MatchingStatisticsStream"/>, and call <see cref="Complete"/> after the last event (after <c>Finish</c>): the
/// run that is in progress at the end of the query is handed over there. <see cref="MatchingStatistics.FindExactMatchAnchors{TSink}(EsaSuffixTree, ReadOnlySpan{char}, long, ref TSink)"/> does both.</para>
/// </summary>
/// <typeparam name="TSink">The inner sink, a struct, that receives the anchors.</typeparam>
public struct MatchingStatisticsAnchorSink<TSink> : IMatchingStatisticsSink
    where TSink : struct, IMatchSink
{
    private readonly EsaSuffixTree _tree;
    private readonly long _minLength;
    private TSink _inner;
    private bool _started;
    private long _previousEnd;
    private bool _inRun;
    private long _peakLength;
    private long _peakStart;
    private long _peakLo;

    /// <summary>The sink over the matching statistics of a query against the text of <paramref name="tree"/>.</summary>
    /// <param name="tree">The tree whose suffix array gives the text position of an anchor.</param>
    /// <param name="minLength">The minimum length of a run (a value below 1 gives no anchor).</param>
    /// <param name="inner">Receives the anchors: <c>(text position, query position, length)</c>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    public MatchingStatisticsAnchorSink(EsaSuffixTree tree, long minLength, TSink inner)
    {
        ArgumentNullException.ThrowIfNull(tree);
        _tree = tree;
        _minLength = minLength;
        _inner = inner;
    }

    /// <summary>The inner sink (it holds what it received).</summary>
    public readonly TSink Inner => _inner;

    /// <inheritdoc />
    public void Add(long queryStart, long length, long lo, long hi)
    {
        if (_minLength <= 0) return;
        if (!_started)
        {
            _started = true;
            _previousEnd = queryStart;
        }

        long end = queryStart + length;
        if (end <= _previousEnd) return;
        if (_inRun && _previousEnd + 1 - queryStart < _minLength) EmitPeak();
        if (length >= _minLength)
        {
            if (!_inRun)
            {
                _inRun = true;
                _peakLength = 0;
            }

            if (length > _peakLength)
            {
                _peakLength = length;
                _peakStart = queryStart;
                _peakLo = lo;
            }
        }

        _previousEnd = end;
    }

    /// <summary>Hands over the run that is in progress at the end of the query. Call it once, after the last event (after <c>Finish</c> of a stream); it registers with the reader gate of the tree.</summary>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public void Complete()
    {
        if (!_inRun) return;
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        Flush();
    }

    /// <summary>The same inside a call that already holds the reader scope.</summary>
    internal void Flush()
    {
        if (_inRun) EmitPeak();
    }

    private void EmitPeak()
    {
        EsaIndex index = _tree.Index;
        long position = index.Sa[_peakLo];
        if (index.IsMapped && (ulong)position >= (ulong)index.TextLength) throw new InvalidDataException($"the suffix array holds {position} at rank {_peakLo}, which is no position of a text of {index.TextLength} symbols: the file is damaged");
        _inner.Add(position, _peakStart, _peakLength);
        _inRun = false;
        _peakLength = 0;
    }
}
