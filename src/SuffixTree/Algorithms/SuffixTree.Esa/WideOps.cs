using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The steps of the suffix-link walks of <c>SuffixTreeAlgorithms</c> (consume a symbol, extend a match, follow a suffix link and rescan) with every number a <see cref="long"/> (work package S3.3), over an
/// <see cref="IWideNavigator{TNode}"/> and an <see cref="IQuery"/>. A copy of the code of the 32-bit algorithms, line for line, except that the symbols of the matched part of the query are announced
/// (<see cref="IQuery.Matched"/>) before they are read again.
/// </summary>
internal static class WideOps
{
    /// <summary>One symbol of the descent: along the edge, or into the child of the node.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static bool TryConsume<TNode, TNav>(ref TNav nav, int symbol, ref TNode currentNode, ref TNode currentEdge, ref long edgeOffset, ref long currentMatchLen, ref long currentNodeDepth)
        where TNav : struct, IWideNavigator<TNode>
    {
        if (!nav.IsNull(currentEdge))
        {
            if (nav.GetEdgeSymbol(currentEdge, edgeOffset) != symbol) return false;
            edgeOffset++;
            currentMatchLen++;
            if (edgeOffset >= nav.LengthOf(currentEdge))
            {
                currentNodeDepth += nav.LengthOf(currentEdge);
                currentNode = currentEdge;
                currentEdge = nav.NullNode;
                edgeOffset = 0;
            }

            return true;
        }

        if (!nav.TryGetChild(currentNode, symbol, out TNode nextChild) || nav.IsNull(nextChild)) return false;
        currentEdge = nextChild;
        edgeOffset = 1;
        currentMatchLen++;
        if (edgeOffset >= nav.LengthOf(currentEdge))
        {
            currentNodeDepth += nav.LengthOf(currentEdge);
            currentNode = currentEdge;
            currentEdge = nav.NullNode;
            edgeOffset = 0;
        }

        return true;
    }

    /// <summary>Extends the match <c>query[start .. start + length)</c> along the tree while <paramref name="length"/> is below <paramref name="maxLength"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static void Extend<TNode, TNav, TQuery>(ref TNav nav, ref TQuery query, long start, long maxLength, ref TNode node, ref TNode edge, ref long edgeOffset, ref long length, ref long nodeDepth)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
    {
        while (length < maxLength)
        {
            if (!TryConsume<TNode, TNav>(ref nav, query.At(start + length), ref node, ref edge, ref edgeOffset, ref length, ref nodeDepth)) return;
        }
    }

    /// <summary>Follows the suffix link of the current locus and rescans the rest of the match from the query (the matched part, from the text for a stream).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static void FollowLinkAndRescan<TNode, TNav, TQuery>(ref TNav nav, ref TQuery query, long sourceIndex, ref TNode currentNode, ref TNode currentEdge, ref long edgeOffset, ref long currentMatchLen, ref long currentNodeDepth)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
    {
        if (!nav.IsRoot(currentNode))
        {
            currentNode = nav.GetSuffixLink(currentNode);
            currentNodeDepth--;
        }

        currentMatchLen--;
        long nodeDepth = currentNodeDepth;
        long remaining = currentMatchLen - nodeDepth;
        if (remaining > 0)
        {
            long pos = sourceIndex - remaining;
            currentEdge = nav.NullNode;
            edgeOffset = 0;
            while (remaining > 0)
            {
                if (!nav.TryGetChild(currentNode, query.At(pos), out TNode nc) || nav.IsNull(nc)) break;
                long edgeLen = nav.LengthOf(nc);
                if (edgeLen <= remaining)
                {
                    pos += edgeLen;
                    remaining -= edgeLen;
                    currentNodeDepth += edgeLen;
                    currentNode = nc;
                }
                else
                {
                    currentEdge = nc;
                    edgeOffset = remaining;
                    remaining = 0;
                }
            }
        }
        else
        {
            currentEdge = nav.NullNode;
            edgeOffset = 0;
        }
    }

    /// <summary>An occurrence in the text of the string of the locus: the occurrence of the child on an edge, else of the node.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static long Occurrence<TNode, TNav>(ref TNav nav, TNode node, TNode edge)
        where TNav : struct, IWideNavigator<TNode>
        => nav.OccurrenceOf(nav.IsNull(edge) ? node : edge);

    /// <summary>One matching-statistics step: extends the current match by the symbol at <paramref name="i"/>, following suffix links until it extends or the match is empty.</summary>
    internal static void Advance<TNode, TNav, TQuery>(ref TNav nav, ref TQuery query, long i, ref TNode currentNode, ref TNode currentEdge, ref long edgeOffset, ref long currentMatchLen, ref long currentNodeDepth)
        where TNav : struct, IWideNavigator<TNode>
        where TQuery : struct, IQuery, allows ref struct
    {
        int c = query.At(i);
        while (true)
        {
            if (TryConsume<TNode, TNav>(ref nav, c, ref currentNode, ref currentEdge, ref edgeOffset, ref currentMatchLen, ref currentNodeDepth)) break;
            if (currentMatchLen == 0) break;
            query.Matched(i - currentMatchLen, Occurrence<TNode, TNav>(ref nav, currentNode, currentEdge), currentMatchLen);
            FollowLinkAndRescan<TNode, TNav, TQuery>(ref nav, ref query, i, ref currentNode, ref currentEdge, ref edgeOffset, ref currentMatchLen, ref currentNodeDepth);
        }
    }
}
