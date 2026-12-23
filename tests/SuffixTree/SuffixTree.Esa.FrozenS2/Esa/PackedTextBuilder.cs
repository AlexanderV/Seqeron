using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// Makes the payload of a <see cref="PackedDnaText"/> from letters that arrive in chunks (work package S2.9). The alphabet is known only at the end, so a letter gets a provisional code in the order in which it is first met and the symbols are packed at 3 bits (the width of
/// eight letters) as they come; <see cref="Complete"/> sorts the letters, maps the provisional codes to the dense ones and packs the stream again, in the same memory and in one forward pass, at the width that the alphabet needs (<see cref="PackedTextFormat.BitsFor"/>: 1, 2 or 3). A pass that
/// writes the width <c>b</c> at the position of a block of 8,192 symbols never overtakes the read of the next block (<c>b &lt;= 3</c>, and a block of 8,192 symbols ends on a byte border at every width), so the second pass needs no second block.
/// <para>
/// Every block is written by <see cref="PackedTextFormat.PackInto"/>, the packer of the container's writer, so the layout is the container's by construction.
/// </para>
/// </summary>
internal sealed unsafe class PackedTextBuilder : IDisposable
{
    private const int Block = 8192;
    private const int ProvisionalBits = 3;
    private const byte Unseen = 0xFF;

    private readonly long _length;
    private readonly byte[] _codes = new byte[65_536];
    private readonly char[] _first = new char[PackedDnaText.MaxLetters];
    private readonly byte[] _stage = new byte[Block];
    private byte* _block;
    private long _allocated;
    private int _letters;
    private int _staged;
    private long _packed;
    private long _appended;
    private bool _done;

    /// <summary>Takes the memory of a text of <paramref name="length"/> symbols at the provisional width.</summary>
    /// <exception cref="NotSupportedException">The length is above <see cref="IndexLimits.MaxContainer5"/>.</exception>
    internal PackedTextBuilder(long length)
    {
        PackedDnaText.CheckLength(length);
        _length = length;
        Array.Fill(_codes, Unseen);
        _allocated = PackedTextFormat.TotalBytes(length, ProvisionalBits);
        _block = PackedStorage.AllocateBlock(_allocated);
    }

    /// <summary>Appends the next symbols.</summary>
    /// <exception cref="ArgumentException">A ninth letter, or more symbols than the length announced.</exception>
    internal void Append(ReadOnlySpan<char> text)
    {
        CheckRoom(text.Length);
        foreach (char c in text)
        {
            byte code = _codes[c];
            if (code == Unseen) code = AddLetter(c);
            Stage(code);
        }
    }

    /// <summary>Appends the next symbols of a text of bytes.</summary>
    internal void Append(ReadOnlySpan<byte> text)
    {
        CheckRoom(text.Length);
        foreach (byte b in text)
        {
            byte code = _codes[b];
            if (code == Unseen) code = AddLetter((char)b);
            Stage(code);
        }
    }

    /// <summary>Ends the text: packs it again at the width of its alphabet and hands the memory to the result.</summary>
    /// <exception cref="InvalidOperationException">Fewer symbols were appended than the length announced, or the text is complete already.</exception>
    internal PackedDnaText Complete()
    {
        if (_done) throw new InvalidOperationException("the text is complete");
        if (_appended != _length) throw new InvalidOperationException($"{_appended} symbols were appended, {_length} were announced");
        Flush();
        char[] letters = [.. _first.Take(_letters).Order()];
        int bits = PackedTextFormat.BitsFor(letters.Length);
        var rank = new byte[PackedDnaText.MaxLetters];
        for (int provisional = 0; provisional < _letters; provisional++) rank[provisional] = (byte)Array.BinarySearch(letters, _first[provisional]);
        bool identity = true;
        for (int provisional = 0; provisional < _letters; provisional++) identity &= rank[provisional] == provisional;
        if (bits != ProvisionalBits || !identity) Repack(rank, bits);
        byte* block = _block;
        _block = null;
        _done = true;
        PackedStorage storage;
        try
        {
            storage = PackedStorage.Adopt(block, _length, bits, letters, _allocated);
        }
        catch
        {
            _done = false;
            throw;
        }
        return PackedDnaText.Of(storage);
    }

    /// <summary>Frees the memory when the text was not completed.</summary>
    public void Dispose()
    {
        if (_block is not null)
        {
            PackedStorage.FreeBlock(_block);
            _block = null;
        }
    }

    private void CheckRoom(int count)
    {
        if (_done) throw new InvalidOperationException("the text is complete");
        if (count > _length - _appended) throw new ArgumentException($"{_appended + count} symbols were appended, {_length} were announced");
        _appended += count;
    }

    private byte AddLetter(char c)
    {
        if (_letters == PackedDnaText.MaxLetters) throw new ArgumentException(PackedDnaText.TooManyLetters(c));
        _first[_letters] = c;
        _codes[c] = (byte)_letters;
        return (byte)_letters++;
    }

    private void Stage(byte code)
    {
        _stage[_staged++] = code;
        if (_staged == Block) Flush();
    }

    /// <summary>Packs the staged provisional codes at their place; every block but the last has a multiple of eight symbols, so it ends on a byte border and the blocks are independent.</summary>
    private void Flush()
    {
        if (_staged == 0) return;
        long offset = _packed * ProvisionalBits / 8;
        PackedTextFormat.PackInto(_stage.AsSpan(0, _staged), ProvisionalBits, new Span<byte>(_block + offset, (int)PackedTextFormat.DataBytes(_staged, ProvisionalBits)));
        _packed += _staged;
        _staged = 0;
    }

    /// <summary>
    /// Replaces the provisional codes by the dense ones and the width 3 by <paramref name="bits"/>, block by block in the same memory: the block that is read lies at <c>i * 3 / 8</c>, the block that is written at <c>i * bits / 8 &lt;= i * 3 / 8</c>, and a block ends on a
    /// byte border, so what a block writes was read by it or by an earlier one. Then the bytes after the data are zero again (the padding of the container's layout) and the memory is shrunk to the new size.
    /// </summary>
    private void Repack(byte[] rank, int bits)
    {
        Span<byte> codes = stackalloc byte[Block];
        long dataBytes = PackedTextFormat.DataBytes(_length, bits);
        for (long start = 0; start < _length; start += Block)
        {
            int take = (int)Math.Min(Block, _length - start);
            ReadBlock(start, codes[..take], rank);
            PackedTextFormat.PackInto(codes[..take], bits, new Span<byte>(_block + (start * bits / 8), (int)PackedTextFormat.DataBytes(take, bits)));
        }
        if (bits < ProvisionalBits)
        {
            _allocated = PackedTextFormat.TotalBytes(_length, bits);
            _block = (byte*)System.Runtime.InteropServices.NativeMemory.Realloc(_block, (nuint)_allocated);
        }
        new Span<byte>(_block + dataBytes, PackedTextFormat.PadBytes).Clear();
    }

    /// <summary>Reads <c>codes.Length</c> provisional symbols from <paramref name="start"/> (a multiple of 8) and maps them through <paramref name="rank"/>.</summary>
    private void ReadBlock(long start, Span<byte> codes, byte[] rank)
    {
        byte* p = _block + (start * ProvisionalBits / 8);
        long bit = 0;
        for (int i = 0; i < codes.Length; i++, bit += ProvisionalBits)
        {
            byte* q = p + (bit >> 3);
            int shift = 16 - (int)(bit & 7) - ProvisionalBits;
            codes[i] = rank[(((q[0] << 8) | q[1]) >> shift) & 7];
        }
    }
}
