namespace SuffixTree.Esa;

internal sealed partial class EsaIndex
{
    /// <summary>
    /// Walks the whole tree with a 64-bit visitor (work package S2.18): the events of <see cref="Traverse{TVisitor}"/> in the same order, for a text of any length, with no table of the leftmost occurrences and no bitmap of the positions (see
    /// <see cref="WideTraversal"/> for what it holds). The 32-bit <see cref="Traverse(ISuffixTreeVisitor)"/> and <see cref="Traverse{TVisitor}"/> are not changed.
    /// </summary>
    /// <param name="visitor">The visitor.</param>
    /// <param name="maxOpenFrames">The bound on the walk's stack (<see cref="WideTraversal.MaxOpenFrames"/> by default).</param>
    /// <exception cref="InvalidDataException">The container is damaged where the walk reads it.</exception>
    /// <exception cref="NotSupportedException">The tree needs more than <paramref name="maxOpenFrames"/> frames.</exception>
    internal WideTraversalReport TraverseLong<TVisitor>(TVisitor visitor, int maxOpenFrames = WideTraversal.MaxOpenFrames)
        where TVisitor : IWideTreeVisitor =>
        WideTraversal.Run(_length, PosSource.Of(Sa), new ChildTableCells(Child, Lcp), new EsaLetters(TextView), IsMapped, visitor, maxOpenFrames);
}
