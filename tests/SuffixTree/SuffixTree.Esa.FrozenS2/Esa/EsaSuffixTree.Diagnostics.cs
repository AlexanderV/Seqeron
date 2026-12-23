using System.Globalization;
using System.Text;

namespace SuffixTree.Esa;

public sealed partial class EsaSuffixTree
{
    private const int PrintTreeInitialCapacityLimit = 100_000;

    /// <inheritdoc />
    /// <remarks>
    /// The layout of the other backends: the header <c>Content length: n</c>, a blank line, <c>0:ROOT</c>, then one line per node, indented by two spaces per depth, children in key order
    /// (the terminator first), <c>(Leaf)</c> after a leaf, and for an internal node whose suffix link is not the root <c>-&gt; [c]</c> with <c>c</c> the first symbol of the incoming edge of the
    /// link target (as the persistent tree prints it). The link marks need the navigation pack, which the first call builds.
    /// </remarks>
    public string PrintTree()
    {
        using ReadScope scope = Enter();
        if (_beyond32) throw new NotSupportedException($"EsaSuffixTree.PrintTree: the text has {_index.TextLength} symbols and the tree has at least as many lines, which is more than a string holds ({IndexLimits.Quote(nameof(IndexLimits.MaxString), IndexLimits.MaxString)}); Traverse and the navigation members visit the tree without printing it");
        int n = _index.Length;
        var ci = CultureInfo.InvariantCulture;
        var sb = new StringBuilder(Math.Max(256, Math.Min(n, PrintTreeInitialCapacityLimit) * 100));
        sb.Append(ci, $"Content length: {n}").AppendLine();
        sb.AppendLine();
        sb.Append(ci, $"0:ROOT").AppendLine();
        if (n == 0) return sb.ToString();

        EsaNavigator nav = _index.CreateNavigator();
        var stack = new Stack<(List<EsaNode> Children, int Index, int Depth)>();
        var rootChildren = new List<EsaNode>();
        nav.GetChildren(nav.Root, rootChildren);
        stack.Push((rootChildren, 0, 0));
        while (stack.Count > 0)
        {
            var (children, index, depth) = stack.Pop();
            if (index >= children.Count) continue;
            stack.Push((children, index + 1, depth));

            EsaNode child = children[index];
            int childDepth = depth + 1;
            sb.Append(' ', childDepth * 2);
            sb.Append(ci, $"{childDepth}: ");
            AppendLabel(sb, in nav, child);
            if (child.IsLeaf)
            {
                sb.AppendLine(" (Leaf)");
                continue;
            }

            EsaNode link = nav.GetSuffixLink(child);
            if (!nav.IsRoot(link)) sb.Append(ci, $" -> [{(char)nav.GetEdgeSymbol(link, 0)}]");
            sb.AppendLine();
            var grandChildren = new List<EsaNode>();
            nav.GetChildren(child, grandChildren);
            stack.Push((grandChildren, 0, childDepth));
        }
        return sb.ToString();
    }

    private static void AppendLabel(StringBuilder sb, in EsaNavigator nav, EsaNode node)
    {
        int length = nav.LengthOf(node);
        for (int i = 0; i < length; i++)
        {
            int symbol = nav.GetEdgeSymbol(node, i);
            if (symbol < 0)
            {
                sb.Append('#');
                return;
            }
            sb.Append((char)symbol);
        }
    }

    /// <inheritdoc />
    public void Traverse(ISuffixTreeVisitor visitor)
    {
        using ReadScope scope = Enter();
        _index.Traverse(visitor);
    }

    /// <summary>
    /// Walks the whole tree with a visitor whose numbers are 64-bit (work package S2.18): the events of <see cref="Traverse(ISuffixTreeVisitor)"/>, in the same order and with the same fields, for a tree of any size that the long surface opens (the 32-bit
    /// <c>Traverse</c> refuses a text above 2^31 symbols by name, because its visitor cannot be told <c>n + 1</c> leaves). The walk is iterative and holds no table of n entries: a stack of at most the height of the tree (at most 2^24 frames of 56 bytes,
    /// <c>NotSupportedException</c> beyond), the pages of the container that it reads, and a few counters. A visitor that throws, or cancels by throwing <see cref="OperationCanceledException"/>, ends the walk with its own exception and leaves the tree usable.
    /// </summary>
    /// <param name="visitor">The visitor.</param>
    /// <exception cref="ArgumentNullException"><paramref name="visitor"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="InvalidDataException">The container is damaged where the walk reads it (a position named twice in the suffix array is found at the end of the walk).</exception>
    /// <exception cref="NotSupportedException">The tree is deeper than the walk's stack.</exception>
    public void TraverseLong(ISuffixTreeLongVisitor visitor)
    {
        using ReadScope scope = Enter();
        ArgumentNullException.ThrowIfNull(visitor);
        _index.TraverseLong(new LongVisitorAdapter(visitor));
    }
}
