using System.Runtime.InteropServices;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// The memory of a <see cref="PackedDnaText"/>, shared between the handle that the caller holds and every index and tree that was made from it (work package S2.9). It is the payload of the TEXT section of a container (TEXT codec 4, <see cref="PackedTextFormat"/>):
/// <c>b</c> bits per symbol, a big-endian bit stream, 64 zero bytes of padding, so that a packed text and a container's TEXT section are interchangeable. The payload is either native memory that this object owns (<see cref="NativeMemory"/>, zero-initialised,
/// freed with the last reference) or the mapped TEXT section of a container (the container is disposed with the last reference).
/// <para>
/// Lifetime: a count of owners, one for the handle at the start. <see cref="TryAddRef"/> adds an owner (the index of the in-memory build takes one and the tree releases it when its last reader has left, the way the file of a file-backed tree is released), <see cref="Release"/> removes one,
/// and the block is freed when the count reaches zero, exactly once. A block that nobody released (an index that no one disposed) is freed by the finalizer when it is unreachable, which is also when no reader can exist. The mapped TEXT section of a container is NOT given back by the collector (the container keeps its acquired view until it is disposed): a text from
/// <c>PackedDnaText.OpenContainer</c> that nobody disposes keeps its mapping until the process ends.
/// </para>
/// </summary>
internal sealed unsafe class PackedStorage
{
    private static int s_liveBlocks;

    private readonly SesaFile? _file;
    private readonly MappedTextReader _reader;
    private byte* _data;
    private int _references = 1;
    private int _freed;

    private PackedStorage(byte* data, long totalBytes, long allocatedBytes, long length, int bits, char[] letters, MappedTextReader reader, SesaFile? file)
    {
        _data = data;
        TotalBytes = totalBytes;
        AllocatedBytes = allocatedBytes;
        Length = length;
        Bits = bits;
        Letters = letters;
        _reader = reader;
        _file = file;
    }

    /// <summary>Number of native blocks and container mappings that are alive (a test hook: every block is counted from its allocation until it is freed).</summary>
    internal static int LiveBlocks => Volatile.Read(ref s_liveBlocks);

    /// <summary>The first byte of the payload (valid while the caller holds an owner).</summary>
    internal byte* Data => _data;

    /// <summary>The payload: <see cref="PackedTextFormat.TotalBytes"/> of the length and the width.</summary>
    internal long TotalBytes { get; }

    /// <summary>The bytes of native memory that this storage owns: <see cref="TotalBytes"/> for a block that the builder made (it shrinks the block when the alphabet needs fewer bits than the provisional three), 0 for the mapped section of a container.</summary>
    internal long AllocatedBytes { get; }

    /// <summary>Number of symbols.</summary>
    internal long Length { get; }

    /// <summary>Bits per symbol (1 to 3).</summary>
    internal int Bits { get; }

    /// <summary>The letters, sorted; the dense symbol <c>i</c> is <c>Letters[i]</c>.</summary>
    internal char[] Letters { get; }

    /// <summary>The reader of the dense symbols (64-bit windows; a read after the last owner left is an <see cref="ObjectDisposedException"/>, never a read of freed memory).</summary>
    internal MappedTextReader Reader => _reader;

    /// <summary>Allocates a block of <paramref name="totalBytes"/> bytes, zeroed (the pages of the operating system are untouched until written), and counts it.</summary>
    internal static byte* AllocateBlock(long totalBytes)
    {
        byte* block = (byte*)NativeMemory.AllocZeroed((nuint)totalBytes);
        Interlocked.Increment(ref s_liveBlocks);
        return block;
    }

    /// <summary>Gives a block that was allocated by <see cref="AllocateBlock"/> back.</summary>
    internal static void FreeBlock(byte* block)
    {
        NativeMemory.Free(block);
        Interlocked.Decrement(ref s_liveBlocks);
    }

    /// <summary>The storage of a block that <see cref="AllocateBlock"/> made (its bytes are the payload of <paramref name="length"/> symbols of <paramref name="bits"/> bits; the storage owns it from here on).</summary>
    internal static PackedStorage Adopt(byte* block, long length, int bits, char[] letters, long allocatedBytes)
    {
        long total = PackedTextFormat.TotalBytes(length, bits);
        MappedTextReader reader;
        try
        {
            reader = MappedTextReader.FromMemory(block, total, length, bits);
        }
        catch
        {
            FreeBlock(block);
            throw;
        }
        return new PackedStorage(block, total, allocatedBytes, length, bits, letters, reader, null);
    }

    /// <summary>The storage of a text of <paramref name="length"/> symbols that nobody has written: zero pages, every symbol is the first letter.</summary>
    internal static PackedStorage Zeroed(long length, char[] sortedLetters)
    {
        int bits = PackedTextFormat.BitsFor(sortedLetters.Length);
        long total = PackedTextFormat.TotalBytes(length, bits);
        return Adopt(AllocateBlock(total), length, bits, sortedLetters, total);
    }

    /// <summary>The TEXT section of an opened container as a packed text; the storage owns <paramref name="file"/> and disposes it with the last reference.</summary>
    internal static PackedStorage OfFile(SesaFile file)
    {
        MappedTextReader reader = file.TextReader;
        Interlocked.Increment(ref s_liveBlocks);
        return new PackedStorage(reader.Pointer, PackedTextFormat.TotalBytes(reader.Length, reader.Bits), 0, reader.Length, reader.Bits, file.Parsed.Letters, reader, file);
    }

    /// <summary>Adds an owner; false when the last owner has already let go.</summary>
    internal bool TryAddRef()
    {
        while (true)
        {
            int current = Volatile.Read(ref _references);
            if (current <= 0) return false;
            if (Interlocked.CompareExchange(ref _references, current + 1, current) == current) return true;
        }
    }

    /// <summary>Removes an owner; the last one frees the block.</summary>
    internal void Release()
    {
        if (Interlocked.Decrement(ref _references) == 0) Free();
    }

    private void Free()
    {
        if (Interlocked.Exchange(ref _freed, 1) != 0) return;
        _reader.Dispose(); // reads that come later are an ObjectDisposedException, not a read of freed memory
        _data = null;
        ReturnMemory(_file is not null);
    }

    /// <summary>Gives the memory back (a mapped container is disposed, an owned block freed) and counts it down; the caller has won the race on <c>_freed</c>.</summary>
    private void ReturnMemory(bool mapped)
    {
        if (mapped)
        {
            _file!.Dispose();
            Interlocked.Decrement(ref s_liveBlocks);
        }
        else
        {
            FreeBlock(_reader.Pointer);
        }
    }

    ~PackedStorage()
    {
        // unreachable and never released: nobody can read it any more. An owned block is freed here. A mapped container is not: the finalizer may not dispose the container (its handles are finalized in no
        // defined order, and the container holds the acquired view pointer until its own Dispose), so the mapping of a text from OpenContainer that nobody disposed stays until the process ends; it is counted down only
        if (Interlocked.Exchange(ref _freed, 1) != 0) return;
        if (_file is null) FreeBlock(_reader.Pointer);
        else Interlocked.Decrement(ref s_liveBlocks);
    }
}
