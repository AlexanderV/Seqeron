namespace SuffixTree.Esa;

/// <summary>
/// The visitor of <see cref="EsaSuffixTree.TraverseLong"/> (work package S2.18): the three events of <see cref="ISuffixTreeVisitor"/> with every number a <see cref="long"/>, so that the whole tree of a container above 2^31 symbols can be walked in
/// one call. The root of a text of n symbols reports <c>n + 1</c> leaves; a leaf reports <c>endIndex = -1</c> (boundless); the depth of an event is the string depth of the parent. The events come in the order of <see cref="ISuffixTreeVisitor"/>:
/// the root, then for every child in ascending key order (the terminator, key -1, first) <see cref="EnterBranch"/>, the child's node and subtree, <see cref="ExitBranch"/>.
/// </summary>
public interface ISuffixTreeLongVisitor
{
    /// <summary>Called when entering a node (<paramref name="endIndex"/> is -1 for a leaf: boundless).</summary>
    /// <param name="startIndex">The text position at which the edge into the node starts.</param>
    /// <param name="endIndex">The text position at which it ends, -1 for a leaf.</param>
    /// <param name="leafCount">The number of leaves below the node (1 for a leaf, <c>n + 1</c> for the root).</param>
    /// <param name="childCount">The number of children (0 for a leaf).</param>
    /// <param name="depth">The string depth of the parent (0 for the root).</param>
    void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth);

    /// <summary>Called before visiting a child branch.</summary>
    /// <param name="key">The code unit that the edge starts with, -1 for the terminator.</param>
    void EnterBranch(int key);

    /// <summary>Called after visiting a child branch.</summary>
    void ExitBranch();
}
