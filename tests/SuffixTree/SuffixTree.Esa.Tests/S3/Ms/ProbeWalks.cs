namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// The walks of the S3-0 probe (<c>analysis/s3/overlay/MsProbe.cs</c>, rows M1 - M5) as a third computation for the registered row R2 (d) of S3.4: (A) the production suffix-link walk of <c>SuffixTreeAlgorithms</c> (its private helpers <c>ExtendMatch</c>,
/// <c>TryConsumeSymbol</c> and <c>FollowSuffixLinkAndRescan</c> copied so that the loop writes the matching statistics) and (B) the locus walk of the probe, which is the prototype of the walk of the product (the same algorithm, written for the one
/// query and the 32-bit views only). The code is copied from the probe without a change of a line of logic (the namespace, the names of the sink and the arrays differ): it shares nothing with the product's walk but the navigator of S1 that both read.
/// </summary>
internal static class ProbeWalks
{
    /// <summary>The probe's walk A: the production suffix-link walk. Writes <c>length</c>, <c>lo</c> and <c>hi</c> (the interval of the locus) of every start.</summary>
    internal static void WalkLinks(ref EsaNavigator nav, ReadOnlySpan<char> q, int[] length, int[] lo, int[] hi)
    {
        EsaNode node = nav.Root, edge = nav.NullNode;
        int offset = 0, len = 0, depth = 0;
        for (int s = 0; s < q.Length; s++)
        {
            ExtendMatch(ref nav, q, s, q.Length - s, ref node, ref edge, ref offset, ref len, ref depth);
            EsaNode loc = nav.IsNull(edge) ? node : edge;
            length[s] = len;
            lo[s] = loc.Lb;
            hi[s] = loc.Rb;
            if (len > 0) FollowSuffixLinkAndRescan(ref nav, q, s + len, ref node, ref edge, ref offset, ref len, ref depth);
        }
    }

    private static void ExtendMatch(ref EsaNavigator nav, ReadOnlySpan<char> source, int start, int maxLength, ref EsaNode node, ref EsaNode edge, ref int edgeOffset, ref int length, ref int nodeDepth)
    {
        while (length < maxLength)
        {
            if (!TryConsumeSymbol(ref nav, source[start + length], ref node, ref edge, ref edgeOffset, ref length, ref nodeDepth)) return;
        }
    }

    private static bool TryConsumeSymbol(ref EsaNavigator nav, int symbol, ref EsaNode currentNode, ref EsaNode currentEdge, ref int edgeOffset, ref int currentMatchLen, ref int currentNodeDepth)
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

        if (!nav.TryGetChild(currentNode, symbol, out EsaNode nextChild) || nav.IsNull(nextChild)) return false;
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

    private static void FollowSuffixLinkAndRescan(ref EsaNavigator nav, ReadOnlySpan<char> source, int sourceIndex, ref EsaNode currentNode, ref EsaNode currentEdge, ref int edgeOffset, ref int currentMatchLen, ref int currentNodeDepth)
    {
        if (!nav.IsRoot(currentNode))
        {
            currentNode = nav.GetSuffixLink(currentNode);
            currentNodeDepth--;
        }

        currentMatchLen--;
        int nodeDepth = currentNodeDepth;
        int remaining = currentMatchLen - nodeDepth;
        if (remaining > 0)
        {
            int pos = sourceIndex - remaining;
            currentEdge = nav.NullNode;
            edgeOffset = 0;
            while (remaining > 0)
            {
                if (!nav.TryGetChild(currentNode, source[pos], out EsaNode nc) || nav.IsNull(nc)) break;
                int edgeLen = nav.LengthOf(nc);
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

    /// <summary>The probe's walk B: the locus walk by PSI of the S3-0 prototype (the state is the interval of the lowest explicit node, the match length and the node depth; the suffix link of a locus is the kernel (c2)). Writes the same three arrays.</summary>
    internal static void WalkLocus(EsaIndex index, ref EsaNavigator nav, ReadOnlySpan<char> q, int[] length, int[] loOut, int[] hiOut)
    {
        EsaNavigationPack pack = index.Navigation;
        int n = index.Length;
        ChildTable child = index.Child;
        CompactLcp lcp = index.Lcp;
        LcpPyramid pyramid = pack.Pyramid;
        Buf<int> sa = pack.Sa;
        int lo = 0, hi = n, d = 0, pd = 0, pos = n, l = 0;
        bool lc = true;
        int m = q.Length;
        for (int s = 0; s < m; s++)
        {
            while (s + l < m)
            {
                int c = q[s + l];
                if (l < d)
                {
                    int sym = nav.GetEdgeSymbol(new EsaNode(lo, hi, d, 0, pos, lc), l);
                    if (sym != c) break;
                    l++;
                }
                else
                {
                    if (!nav.TryGetChild(new EsaNode(lo, hi, d, pd, pos, lc), c, out EsaNode ch)) break;
                    lo = ch.Lb;
                    hi = ch.Rb;
                    d = ch.Depth;
                    pd = ch.ParentDepth;
                    pos = ch.Pos;
                    lc = ch.LastChild;
                    l++;
                }
            }

            length[s] = l;
            loOut[s] = lo;
            hiOut[s] = hi;
            if (l == 0) continue;
            l--;
            if (l == 0)
            {
                lo = 0;
                hi = n;
                d = 0;
                pd = 0;
                pos = n;
                lc = true;
                continue;
            }

            int a = (int)pack.Psi(lo, "ms");
            int b = lo == hi ? a : (int)pack.Psi(hi, "ms");
            pyramid.Borders(a, b, l, out int left, out int right, out int lv, out int rv);
            lo = left;
            hi = right - 1;
            pd = Math.Max(lv, rv);
            lc = lv > rv;
            pos = sa[lo];
            d = lo == hi ? n - pos + 1 : lcp[child.FirstLIndex(lo, hi, lc)];
        }
    }
}
