namespace SuffixTree.Esa;

/// <summary>
/// The state of the walk of the matching statistics between two calls (work package S3.4): the query start under decision, the length of its match so far, the locus of the match and the offset added to the query starts that go to the sink.
/// It is all that a stream keeps: the next symbol that the walk reads is always the one at <c>start + length</c>, which is never before the first symbol that has not been read, and the suffix link of a locus needs no query symbol, so no
/// symbol of the query is kept (not the match in flight, not the chunk).
/// </summary>
internal struct MsState
{
    /// <summary>The query start under decision (the first start that has not been handed to the sink).</summary>
    internal long Start;

    /// <summary>The length of the match of <see cref="Start"/> so far (the symbols at <c>Start .. Start + Length - 1</c> have been read).</summary>
    internal long Length;

    /// <summary>The locus of the match: the lowest explicit node at or below it.</summary>
    internal MsLocus Locus;

    /// <summary>Added to every query start handed to the sink.</summary>
    internal long Offset;

    /// <summary>The state before the first symbol: the root.</summary>
    internal static MsState Begin(long textLength, long offset) => new() { Locus = MsLocus.Root(textLength), Offset = offset };
}

/// <summary>
/// The locus walk of the matching statistics (work package S3.4, ADR-006 section 3 (B)): <b>one generic loop</b> over a navigator and a query and a struct sink, instantiated over the 32-bit views and over the long views. For every query
/// start <c>s</c> the match is extended symbol by symbol (a comparison with the text at <c>Pos + length</c> inside an edge, a child lookup at a node), the start is handed to the sink as <c>(s, length, lo, hi)</c> when the next symbol does
/// not extend it (or the query ends), and the match of the next start is its suffix of one symbol less, which is the suffix link of the locus: PSI of the two bounds of the interval and the pyramid of the LCP array, no explicit node and no rescan.
/// A call that is not final leaves a start whose match reaches the end of the symbols available <b>undecided</b> (the next symbol may extend it) and keeps it in the state; the final call decides it.
/// </summary>
internal static class MsEngine
{
    /// <summary>The whole query in one call (the final call over a fresh state).</summary>
    internal static void Run<TNav, TQuery, TSink>(ref TNav nav, in TQuery query, ref TSink sink)
        where TNav : struct, IMsNavigator
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchingStatisticsSink, allows ref struct
    {
        MsState state = MsState.Begin(nav.TextLength, 0);
        TQuery q = query;
        Run(ref nav, ref state, ref q, true, ref sink);
    }

    /// <summary>
    /// Walks the symbols available (<paramref name="query"/>: the query indices are those of the whole query, <c>query.Length</c> is the index after the last symbol available), handing the decided starts to <paramref name="sink"/>.
    /// With <paramref name="final"/> false a start whose match reaches the end is left undecided in <paramref name="state"/>; true decides every start. The state is read into locals for the duration of the call and written back at the end.
    /// </summary>
    internal static void Run<TNav, TQuery, TSink>(ref TNav nav, ref MsState state, ref TQuery query, bool final, ref TSink sink)
        where TNav : struct, IMsNavigator
        where TQuery : struct, IQuery, allows ref struct
        where TSink : struct, IMatchingStatisticsSink, allows ref struct
    {
        long n = query.Length;
        long s = state.Start;
        long length = state.Length;
        long offset = state.Offset;
        MsLocus node = state.Locus;
        while (s < n)
        {
            while (s + length < n)
            {
                int symbol = query.At(s + length);
                if (length < node.Depth)
                {
                    if (nav.TextAt(node.Pos + length) != symbol) break;
                }
                else
                {
                    if (!nav.TryChild(in node, symbol, out MsLocus child)) break;
                    node = child;
                }

                length++;
            }

            if (!final && s + length == n) break;
            if (length == 0)
            {
                sink.Add(offset + s, 0, 0, -1);
                s++;
                continue;
            }

            sink.Add(offset + s, length, node.Lo, node.Hi);
            length--;
            if (length == 0)
            {
                node = MsLocus.Root(nav.TextLength);
            }
            else
            {
                nav.Link(in node, length, out MsLocus target);
                node = target;
            }

            s++;
        }

        state.Start = s;
        state.Length = length;
        state.Locus = node;
    }
}
