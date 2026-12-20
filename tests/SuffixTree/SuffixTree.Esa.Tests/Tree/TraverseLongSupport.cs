using System.Security.Cryptography;
using System.Text;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Tree;

/// <summary>
/// Work package S2.18: what the tests of the 64-bit traversal compute from the events of a traversal, one way for the three visitors (the 64-bit public interface, the internal generic one and the 32-bit one): the number of nodes, of leaves and of internal
/// nodes (the root is one), the deepest internal node (its string depth), the sum of the lengths of all edges (an internal node: <c>end - start</c>; a leaf: <c>n - start + 1</c>, the suffix and its terminator less the depth of the parent), the
/// numbers of <c>EnterBranch</c> and <c>ExitBranch</c>, the nodes in order, and the SHA-256 of the events as <see cref="TestSupport.TraverseRecorder"/> writes them (one event a line, lines joined by <c>\n</c>), so that the hash of a 64-bit
/// traversal and the hash of a 32-bit one are the same string when the sequences are the same.
/// </summary>
internal sealed class EventStats
{
    private readonly IncrementalHash _hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
    private bool _first = true;

    internal EventStats(long textLength, bool keepNodes = false)
    {
        TextLength = textLength;
        Tuples = keepNodes ? [] : null;
    }

    /// <summary>The length of the text (a leaf's edge is measured against it).</summary>
    internal long TextLength { get; }

    internal long Nodes { get; private set; }

    internal long Leaves { get; private set; }

    internal long Internal { get; private set; }

    internal long Deepest { get; private set; }

    internal long EdgeSum { get; private set; }

    internal long Enters { get; private set; }

    internal long Exits { get; private set; }

    internal long Events { get; private set; }

    /// <summary>The VisitNode events in order (null when not kept).</summary>
    internal List<(long Start, long End, long Leaves, long Children, long Depth)>? Tuples { get; }

    private void Line(string line)
    {
        if (!_first) _hash.AppendData("\n"u8);
        _first = false;
        _hash.AppendData(Encoding.ASCII.GetBytes(line));
        Events++;
    }

    internal void Node(long start, long end, long leaves, long children, long depth)
    {
        Line($"N {start} {end} {leaves} {children} {depth}");
        Nodes++;
        Tuples?.Add((start, end, leaves, children, depth));
        if (end == -1)
        {
            Leaves++;
            EdgeSum += TextLength - start + 1;
            return;
        }

        Internal++;
        EdgeSum += end - start;
        long stringDepth = depth + (end - start);
        if (stringDepth > Deepest) Deepest = stringDepth;
    }

    internal void Enter(int key)
    {
        Line($"E {key}");
        Enters++;
    }

    internal void Exit()
    {
        Line("X");
        Exits++;
    }

    /// <summary>The SHA-256 of the events so far (lower case hex); the hash is not consumed.</summary>
    internal string Sha256 => Convert.ToHexString(_hash.GetCurrentHash()).ToLowerInvariant();

    /// <summary>The numbers that two traversals of one tree must share.</summary>
    internal (long Nodes, long Leaves, long Internal, long Deepest, long EdgeSum, long Enters, long Exits) Summary => (Nodes, Leaves, Internal, Deepest, EdgeSum, Enters, Exits);
}

/// <summary>The 64-bit visitor of the public surface and of the internal generic walk, over <see cref="EventStats"/>.</summary>
internal sealed class LongStatsVisitor(EventStats stats) : ISuffixTreeLongVisitor, IWideTreeVisitor
{
    public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => stats.Node(startIndex, endIndex, leafCount, childCount, depth);

    public void EnterBranch(int key) => stats.Enter(key);

    public void ExitBranch() => stats.Exit();
}

/// <summary>The 32-bit visitor over <see cref="EventStats"/> (the numbers of an event are widened).</summary>
internal sealed class IntStatsVisitor(EventStats stats) : ISuffixTreeVisitor
{
    public void VisitNode(int startIndex, int endIndex, int leafCount, int childCount, int depth) => stats.Node(startIndex, endIndex, leafCount, childCount, depth);

    public void EnterBranch(int key) => stats.Enter(key);

    public void ExitBranch() => stats.Exit();
}

/// <summary>A visitor that throws at the k-th event (a node, an enter or an exit each count one); the exception is the same object every time.</summary>
internal sealed class ThrowingVisitor(long at, Exception error) : ISuffixTreeLongVisitor, ISuffixTreeVisitor, IWideTreeVisitor
{
    /// <summary>Events delivered, the throwing one included.</summary>
    internal long Delivered { get; private set; }

    private void Tick()
    {
        Delivered++;
        if (Delivered == at) throw error;
    }

    public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => Tick();

    public void VisitNode(int startIndex, int endIndex, int leafCount, int childCount, int depth) => Tick();

    public void EnterBranch(int key) => Tick();

    public void ExitBranch() => Tick();
}

/// <summary>The walk by <c>GetChildren</c> (the contract of the long surface), the independent oracle of the 64-bit traversal: a stack of the pending siblings, children in the order that the index gives them.</summary>
internal static class ChildrenWalk
{
    /// <summary>
    /// Walks the whole tree of <paramref name="tree"/> and returns the numbers of <see cref="EventStats"/> as the walk sees them. <paramref name="tuples"/> keeps the node of every visit with its leftmost occurrence (the minimum of the suffix
    /// array over its ranks, read by <c>SuffixAt</c>: O(n) a node, for texts of a few thousand symbols).
    /// </summary>
    internal static EventStats Run(EsaSuffixTree tree, bool tuples)
    {
        long n = tree.TextLength;
        var stats = new EventStats(n, tuples);
        ISuffixTreeNavigation nav = tree;
        ISuffixArrayAccess sa = tree;
        if (n == 0)
        {
            stats.Node(0, 0, 0, 0, 0);
            return stats;
        }

        // the stack holds (the node, the string depth of its parent); the root is the one node with parent depth -1
        var stack = new Stack<(IndexLocus Node, long ParentDepth)>();
        stack.Push((tree.Root, -1));
        var buffer = new IndexLocus[1024];
        while (stack.Count > 0)
        {
            (IndexLocus node, long parentDepth) = stack.Pop();
            bool root = parentDepth < 0;
            if (!root)
            {
                stats.Enter(0); // the numbers of the branches that the traversal reports (the key is not compared with the walk)
                stats.Exit();
            }

            if (!root && node.Lo == node.Hi)
            {
                stats.Node(sa.SuffixAt(node.Lo) + parentDepth, -1, 1, 0, parentDepth);
                continue;
            }

            int kids = nav.GetChildren(node, buffer);
            if (kids > buffer.Length)
            {
                buffer = new IndexLocus[kids];
                kids = nav.GetChildren(node, buffer);
            }

            if (root)
            {
                stats.Node(0, 0, node.Hi - node.Lo + 1, kids, 0);
            }
            else
            {
                long occurrence = 0; // without the tuples the occurrence is not read: the numbers of the events that do not depend on it (edge lengths, depths) are the same for any occurrence
                if (tuples)
                {
                    occurrence = long.MaxValue;
                    for (long r = node.Lo; r <= node.Hi; r++) occurrence = Math.Min(occurrence, sa.SuffixAt(r));
                }

                stats.Node(occurrence + parentDepth, occurrence + node.Length, node.Hi - node.Lo + 1, kids, parentDepth);
            }

            for (int i = kids - 1; i >= 0; i--) stack.Push((buffer[i], node.Length));
        }

        return stats;
    }
}
