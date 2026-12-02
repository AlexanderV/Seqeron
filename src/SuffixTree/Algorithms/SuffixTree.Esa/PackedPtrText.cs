#pragma warning disable S2325, CA1822 // the stub of the first commit of S2.9: no member reads a field yet

namespace SuffixTree.Esa;

/// <summary>STUB of the first commit of S2.9.</summary>
internal readonly struct PackedPtrText : IPtrText
{
    internal PackedPtrText(Buf<byte> data, int length, int bits) => throw new NotImplementedException();

    public int Length => throw new NotImplementedException();

    public int this[int index] => throw new NotImplementedException();

    public void Prefetch(int index) => throw new NotImplementedException();
}

/// <summary>STUB of the first commit of S2.9.</summary>
internal readonly struct PackedLcpText
{
    internal PackedLcpText(Buf<byte> data, int length, int bits) => throw new NotImplementedException();

    internal int Width => throw new NotImplementedException();

    internal void Prefetch(int index) => throw new NotImplementedException();

    internal bool Same(int a, int b) => throw new NotImplementedException();

    internal int EqualPrefix(int a, int b) => throw new NotImplementedException();

    internal int CommonPrefix(int a, int b, int max) => throw new NotImplementedException();
}
