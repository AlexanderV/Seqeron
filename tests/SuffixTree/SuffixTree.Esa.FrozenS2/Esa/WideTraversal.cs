using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>What a run of <see cref="WideTraversal.Run{TVisitor}"/> saw: the number of leaves and of internal nodes (the root is one), the most frames that the walk held at one time, and the ranks of the suffix array that it read to find leftmost occurrences.</summary>
internal readonly record struct WideTraversalReport(long Leaves, long InternalNodes, long PeakOpenFrames, long ScannedRanks);

/// <summary>An <see cref="ISuffixTreeLongVisitor"/> seen as an <see cref="IWideTreeVisitor"/> (the events are the same, every number 64-bit: nothing is narrowed).</summary>
internal readonly struct LongVisitorAdapter(ISuffixTreeLongVisitor inner) : IWideTreeVisitor
{
    /// <inheritdoc />
    public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => inner.VisitNode(startIndex, endIndex, leafCount, childCount, depth);

    /// <inheritdoc />
    public void EnterBranch(int key) => inner.EnterBranch(key);

    /// <inheritdoc />
    public void ExitBranch() => inner.ExitBranch();
}

/// <summary>
/// The traversal of the whole tree with a 64-bit visitor (work package S2.18): the events of <c>EsaIndex.Traverse</c> (the same order and fields, every number <see cref="long"/>) over the sources of an index (<see cref="PosSource"/> for the suffix
/// array, <see cref="IWideCells"/> for the child table and the LCP array, <see cref="ILetters"/> for the text), so that the same code walks a container of any size and the generated readers of a test at 2^31 + 10 symbols and more.
/// <para>
/// <b>What it holds.</b> No table and no bitmap of n entries. (1) <i>The leftmost occurrence without a table.</i> A node reports <c>min SA[lb..rb]</c> before its children (<see cref="LeftmostOccurrence"/>: the 32-bit walk holds it for every
/// interval, 4 bytes a rank). Here a frame carries its own occurrence and the rank at which it lies; the child that contains that rank takes both at no cost, and every other internal child is given its minimum by one pass over its ranks of the
/// suffix array (the root's minimum is not known: its children are scanned). (2) <i>The stack.</i> A frame exists only for an open node that still has a later sibling to visit: when the child that is entered is the last child of its parent the
/// parent's frame is replaced by the child's, which then owes one more <c>ExitBranch</c>, so the order of the events does not change and the chains of <c>a^n</c> and <c>(ab)^m</c> hold a frame or two; a tree whose deep path is a first child
/// (<c>a^n b</c>) holds a frame per level, at most the height of the tree and never more than <see cref="MaxOpenFrames"/>. (3) <i>The permutation check without a bitmap.</i> For a container the suffix array must be a permutation of 0..n: a position
/// outside it is refused at its leaf, and a repeated one by the two sums that a permutation has (the sum and the sum of the squares of the positions of the n + 1 leaves, in 128 bits), at the end of the walk.
/// </para>
/// </summary>
internal static class WideTraversal
{
    /// <summary>The most frames that the walk holds (one of 56 bytes for an open node that has a later sibling): 2^24, 940 MB. A tree that needs more is <see cref="NotSupportedException"/>, by name, before the node whose frame would exceed it is reported.</summary>
    internal const int MaxOpenFrames = 1 << 24;

    /// <summary>One open internal node: the next child starts at <c>A</c>, the one after it at <c>NextBoundary</c> (-1: the next child is the last).</summary>
    private struct Frame
    {
        internal long A;
        internal long NextBoundary;
        internal long Rb;
        internal long Ell;
        internal long Occ;
        internal long ArgMin;
        internal long Exits;
    }

    /// <summary>
    /// Walks the tree top-down in suffix-array order and emits the events of <c>Traverse</c> to <paramref name="visitor"/>. The root is <c>(0, 0, n + 1, children, 0)</c>, a leaf <c>(SA[i] + parentDepth, -1, 1, 0, parentDepth)</c>, an internal node
    /// <c>(occ + parentDepth, occ + depth, leaves, children, parentDepth)</c> with <c>occ = min SA[lb..rb]</c>; the empty text has the single event <c>(0, 0, 0, 0, 0)</c>.
    /// </summary>
    /// <param name="n">The length of the text.</param>
    /// <param name="sa">The suffix array, <c>n + 1</c> entries.</param>
    /// <param name="cells">The first and next l-indices of the intervals and the LCP value at an l-index.</param>
    /// <param name="text">The text, in the alphabet of the keys.</param>
    /// <param name="mapped">True when the sources are untrusted (a container, generated readers): every inconsistency is <see cref="InvalidDataException"/>.</param>
    /// <param name="visitor">The visitor.</param>
    /// <param name="maxOpenFrames">The bound on the stack; the default is <see cref="MaxOpenFrames"/> (a parameter, not a setting, so that a test can show the refusal at a small bound).</param>
    /// <exception cref="InvalidDataException">The child table, the LCP array or the suffix array that the walk reads is inconsistent (the file is damaged).</exception>
    /// <exception cref="NotSupportedException">The tree needs more than <paramref name="maxOpenFrames"/> frames.</exception>
    internal static WideTraversalReport Run<TVisitor>(long n, PosSource sa, IWideCells cells, ILetters text, bool mapped, TVisitor visitor, int maxOpenFrames = MaxOpenFrames)
        where TVisitor : IWideTreeVisitor
    {
        ArgumentNullException.ThrowIfNull(sa);
        ArgumentNullException.ThrowIfNull(cells);
        ArgumentNullException.ThrowIfNull(text);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxOpenFrames, 1);
        if (n == 0)
        {
            visitor.VisitNode(0, 0, 0, 0, 0);
            return new WideTraversalReport(0, 1, 1, 0);
        }

        long firstOfRoot = cells.First(0, n, true);
        if (mapped) CheckFirst(firstOfRoot, 0, n);
        visitor.VisitNode(0, 0, n + 1, CountChildren(cells, firstOfRoot, n, mapped), 0);

        var frames = new Frame[64];
        frames[0] = new Frame { A = 0, NextBoundary = firstOfRoot, Rb = n, Ell = 0, Occ = -1, ArgMin = -1, Exits = 0 };
        int count = 1, peak = 1;
        long leaves = 0, internalNodes = 1, scanned = 0;
        UInt128 sum = 0, squares = 0;
        long scanLimit = mapped ? n : long.MaxValue;
        while (count > 0)
        {
            ref Frame f = ref frames[count - 1];
            if (f.A > f.Rb)
            {
                for (long exits = f.Exits; exits > 0; exits--) visitor.ExitBranch();
                count--;
                continue;
            }

            bool lastChild = f.NextBoundary < 0;
            long a = f.A;
            long b = lastChild ? f.Rb : f.NextBoundary - 1;
            long next = lastChild ? -1 : cells.Next(f.NextBoundary, f.Rb);
            if (mapped && (b < a || b > f.Rb || (next >= 0 && (next <= f.NextBoundary || next > f.Rb)))) throw DamagedChildTable();
            long ell = f.Ell, parentOcc = f.Occ, parentArg = f.ArgMin, parentExits = f.Exits;
            if (!lastChild && a != b && count == maxOpenFrames) throw TooDeep(maxOpenFrames);
            f.A = b + 1;
            f.NextBoundary = next;

            long position = sa[a];
            long p = position + ell;
            visitor.EnterBranch((ulong)p < (ulong)n ? text.At(p) : -1);
            if (a == b)
            {
                if (mapped)
                {
                    if ((ulong)position > (ulong)n) throw new InvalidDataException("the suffix array holds a position outside the text: the file is damaged");
                    sum += (ulong)position;
                    squares += (UInt128)(ulong)position * (ulong)position;
                }

                leaves++;
                visitor.VisitNode(p, -1, 1, 0, ell);
                visitor.ExitBranch();
                continue;
            }

            long first = cells.First(a, b, lastChild);
            if (mapped) CheckFirst(first, a, b);
            long childEll = cells.Depth(first);
            if (mapped && (childEll <= ell || childEll > n)) throw DamagedChildTable();
            long occ, arg;
            if ((ulong)(parentArg - a) <= (ulong)(b - a))
            {
                occ = parentOcc;
                arg = parentArg;
            }
            else
            {
                occ = sa.MinOf(a, b, scanLimit, out arg);
                scanned += b - a + 1;
            }

            visitor.VisitNode(occ + ell, occ + childEll, b - a + 1, CountChildren(cells, first, b, mapped), ell);
            internalNodes++;
            var frame = new Frame { A = a, NextBoundary = first, Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };
            if (lastChild)
            {
                // nothing is left to visit in the parent: the child's frame takes its place and owes the parent's exits as well as its own
                frame.Exits = parentExits + 1;
                frames[count - 1] = frame;
            }
            else
            {
                frame.Exits = 1;
                if (count == frames.Length) Array.Resize(ref frames, frames.Length > maxOpenFrames / 2 ? maxOpenFrames : frames.Length * 2);
                frames[count++] = frame;
                if (count > peak) peak = count;
            }
        }

        if (mapped) CheckPermutation(n, leaves, sum, squares);
        return new WideTraversalReport(leaves, internalNodes, peak, scanned);
    }

    /// <summary>Number of children of an internal interval ending at <paramref name="rb"/> whose first l-index is <paramref name="first"/>: the l-indices plus the first child.</summary>
    private static long CountChildren(IWideCells cells, long first, long rb, bool mapped)
    {
        long count = 1;
        for (long k = first; k >= 0;)
        {
            count++;
            long next = cells.Next(k, rb);
            if (mapped && next >= 0 && (next <= k || next > rb)) throw DamagedChildTable();
            k = next;
        }

        return count;
    }

    /// <summary>The first l-index of an interval that spans <c>[lb..rb]</c> must lie in <c>(lb, rb]</c>.</summary>
    private static void CheckFirst(long first, long lb, long rb)
    {
        if (first <= lb || first > rb) throw DamagedChildTable();
    }

    /// <summary>The n + 1 leaves must be the n + 1 positions 0..n once each: their number, the sum and the sum of the squares of the positions are those of a permutation of 0..n.</summary>
    [MethodImpl(MethodImplOptions.NoInlining)]
    private static void CheckPermutation(long n, long leaves, UInt128 sum, UInt128 squares)
    {
        UInt128 m = (ulong)n;
        UInt128 expectedSum = m * (m + 1) / 2;
        UInt128 expectedSquares = m * (m + 1) * ((2 * m) + 1) / 6;
        if (leaves != n + 1 || sum != expectedSum || squares != expectedSquares) throw new InvalidDataException("the suffix array is not a permutation of the positions 0..n (a position is named twice, or the child table does not reach every rank): the file is damaged");
    }

    [MethodImpl(MethodImplOptions.NoInlining)]
    private static NotSupportedException TooDeep(int bound) =>
        new($"the traversal of this tree needs more than {bound} open levels that still have a later sibling (one frame of 56 bytes each): more than WideTraversal.MaxOpenFrames allows; the tree is deeper than the traversal's stack");

    private static InvalidDataException DamagedChildTable() => new("the child table or the LCP array is inconsistent: the file is damaged");
}
