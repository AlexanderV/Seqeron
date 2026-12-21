using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The one internal member that the 64-bit copies of MEM, MUM, the anchors and the longest-common-substring family need from the tree (work package S3.3): the registration of a call with the reader gate, which every public member
/// of the tree does through its private <c>Enter</c>, so that a tree over a container cannot be disposed (and its mapping released) while a walk reads it. A partial declaration in a file of its own: no existing member or
/// file of the tree changes, and no public member is added.
/// </summary>
public sealed partial class EsaSuffixTree
{
    /// <summary>The registration of one call of the 64-bit copies (dispose it when the call ends): the same as the private scope of the members of the tree.</summary>
    internal readonly struct WideReadScope(object holder, ReaderCell? cell) : IDisposable
    {
        /// <summary>Ends the registration.</summary>
        public void Dispose()
        {
            if (cell is not null) Unsafe.As<ReaderGate<ReaderGateSeams>>(holder).Leave(cell);
        }
    }

    /// <summary>Registers a call as a reader, or throws <see cref="ObjectDisposedException"/> when the tree is disposed: what <c>Enter</c> does for the public members (a tree over a container goes through its reader gate, an in-memory tree reads its flag).</summary>
    internal WideReadScope EnterReaders()
    {
        ReaderGate<ReaderGateSeams>? gate = _gate;
        if (gate is not null) return new WideReadScope(gate, gate.Enter());
        ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0, this);
        return new WideReadScope(this, null);
    }
}
