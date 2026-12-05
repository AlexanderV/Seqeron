using System.Diagnostics.CodeAnalysis;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Microsoft.Win32.SafeHandles;

namespace SuffixTree.Esa.External;

/// <summary>
/// The scratch side of the DIST primitive of ADR-004 section 3.3, generalised in the tuple type (the prototype's <c>Spool</c>): P chunk files <c>tag-chunk.bin</c> of fixed-size tuples, each appended to by one or
/// several <see cref="DistWriter{T}"/> (the append offset of a chunk is reserved atomically, so tasks never overlap), read back chunk by chunk in order through <see cref="DistReader{T}"/> and deleted as soon as the
/// chunk has been consumed (ADR-004 Q1: scratch is released stage by stage). Every explicit read and write goes through <see cref="CountedFile"/> or the same counters, every byte on disk through the <see cref="IoCounters"/> scratch
/// level. Disposing removes the files that are left (a failed build).
/// </summary>
/// <remarks>
/// The append is the hot path of PH4 and of the Structure level: one call for every full write buffer, n x 20 / 32,768 of them in PH4 and twice that in the Structure level. Work package S2.14: it made 304 bytes of garbage a call (the path of the chunk file, built twice,
/// a <see cref="CountedFile"/> and the handle of the file it opened and closed again), 0.2 bytes a symbol, which the generation 0 budget of a machine with a large cache (250 MB) never collected: RssAnon grew with n. The path of a chunk is made once, and the
/// write handles of up to <see cref="MaxOpenWriters"/> chunks stay open (the chunks of a text of 5 x 10^8 symbols at R = 8 M are 63; the limit of open files of a shell on macOS is 256, which 2 x 375 chunks of 3 x 10^9 symbols would exceed), the one that has
/// been open longest is closed when a chunk without a handle is appended to: an append is then allocation-free for as many chunks as the cache holds and costs one handle (and no string) for more. A handle is borrowed under its reference count,
/// so a task that writes is never cut off by the closing of its handle. What a miss leaves behind is bounded by <see cref="GarbageBound"/>.
/// </remarks>
internal sealed unsafe class DistScratch<T> : IDisposable
    where T : unmanaged
{
    /// <summary>The write handles that a scratch keeps open at a time (a constant, not a function of n: 64 + 64 for the two distributions of PH4 stay far below the limit of open files of a shell on macOS, 256).</summary>
    internal const int MaxOpenWriters = 64;

    private readonly string _dir;
    private readonly string _tag;
    private readonly long[] _entries;
    private readonly string?[] _paths;
    private readonly IoCounters? _counters;
    private readonly object _gate = new();
    private readonly GarbageBound _bound;
    private readonly SafeFileHandle?[] _writers;
    private readonly long[] _open;
    private int _openCount;
    private int _hand;

    /// <param name="dir">The directory of the chunk files.</param>
    /// <param name="tag">The prefix of their names.</param>
    /// <param name="chunks">The number of chunks.</param>
    /// <param name="counters">Receives the scratch and the I/O (null: not counted).</param>
    /// <param name="bound">What counts the garbage of the misses of the handle cache (null: the bound of the process, <see cref="GarbageBound.Shared"/>); the tests pass one over counters of their own.</param>
    internal DistScratch(string dir, string tag, long chunks, IoCounters? counters = null, GarbageBound? bound = null)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(chunks);
        _dir = dir;
        _tag = tag;
        _entries = new long[chunks];
        _paths = new string?[chunks];
        _writers = new SafeFileHandle?[chunks];
        _open = new long[Math.Min(MaxOpenWriters, chunks)];
        _counters = counters;
        _bound = bound ?? GarbageBound.Shared;
    }

    /// <summary>Number of chunk files (some may never be created).</summary>
    internal long Chunks => _entries.Length;

    /// <summary>Entries written to chunk <paramref name="chunk"/> so far.</summary>
    internal long Entries(long chunk) => Interlocked.Read(ref _entries[chunk]);

    /// <summary>The path of the file of <paramref name="chunk"/> (made once: the hot path of the append builds no string).</summary>
    internal string PathOf(long chunk)
    {
        if ((ulong)chunk >= (ulong)_paths.Length) return Path.Combine(_dir, $"{_tag}-{chunk:D8}.bin");
        return _paths[chunk] ??= Path.Combine(_dir, $"{_tag}-{chunk:D8}.bin");
    }

    /// <summary>Appends <paramref name="items"/> to the file of <paramref name="chunk"/> (thread-safe; the file is created by the first append).</summary>
    internal void Append(long chunk, ReadOnlySpan<T> items)
    {
        if (items.IsEmpty) return;
        long at = Interlocked.Add(ref _entries[chunk], items.Length) - items.Length;
        long bytes = (long)items.Length * sizeof(T);
        _counters?.AddScratch(bytes); // accounted with the reservation, so that Delete gives back exactly what was taken, also after a failed write
        SafeFileHandle handle = BorrowWriter(chunk);
        try
        {
            RandomAccess.Write(handle, MemoryMarshal.AsBytes(items), at * sizeof(T));
            _counters?.AddWrite(bytes);
        }
        finally
        {
            handle.DangerousRelease();
        }
    }

    /// <summary>The open write handle of <paramref name="chunk"/> with one reference added (the caller releases it), opened and cached when the chunk has none.</summary>
    private SafeFileHandle BorrowWriter(long chunk)
    {
        lock (_gate)
        {
            if (_writers[chunk] is { } cached) return Borrow(cached);
        }
        // a chunk without a handle: the file is opened outside the lock; a task that opened it first keeps its handle and this one is closed again. The handle is garbage once it is closed: the bound counts it
        _bound.Poll();
        SafeFileHandle fresh = File.OpenHandle(PathOf(chunk), FileMode.OpenOrCreate, FileAccess.Write, FileShare.ReadWrite, FileOptions.None);
        SafeFileHandle? closing = null;
        SafeFileHandle result;
        lock (_gate)
        {
            if (_writers[chunk] is { } raced)
            {
                result = Borrow(raced);
                closing = fresh;
            }
            else
            {
                if (_openCount < _open.Length)
                {
                    _open[_openCount++] = chunk;
                }
                else
                {
                    long victim = _open[_hand];
                    closing = _writers[victim];
                    _writers[victim] = null;
                    _open[_hand] = chunk;
                    _hand = (_hand + 1) % _open.Length;
                }
                _writers[chunk] = fresh;
                result = Borrow(fresh);
            }
        }
        closing?.Dispose(); // the close waits for the tasks that still hold a reference
        return result;
    }

    private static SafeFileHandle Borrow(SafeFileHandle handle)
    {
        bool added = false;
        handle.DangerousAddRef(ref added);
        return handle;
    }

    /// <summary>Closes the write handle of <paramref name="chunk"/>, if it has one.</summary>
    private void CloseWriter(long chunk)
    {
        SafeFileHandle? closing;
        lock (_gate)
        {
            closing = _writers[chunk];
            if (closing is null) return;
            _writers[chunk] = null;
            for (int i = 0; i < _openCount; i++)
            {
                if (_open[i] != chunk) continue;
                _open[i] = _open[--_openCount];
                break;
            }
        }
        closing.Dispose();
    }

    /// <summary>Closes every write handle that the scratch keeps open: the owner calls it when the last append of a distribution is done (the files stay, and an append after it opens its chunk again).</summary>
    internal void CloseWriters()
    {
        SafeFileHandle[] closing;
        lock (_gate)
        {
            closing = new SafeFileHandle[_openCount];
            for (int i = 0; i < _openCount; i++)
            {
                closing[i] = _writers[_open[i]]!;
                _writers[_open[i]] = null;
            }
            _openCount = 0;
        }
        foreach (SafeFileHandle h in closing) h.Dispose();
    }

    /// <summary>Opens chunk <paramref name="chunk"/> for sequential reading.</summary>
    internal DistReader<T> OpenReader(long chunk)
    {
        long count = Entries(chunk);
        return new DistReader<T>(count > 0 ? new CountedFile(PathOf(chunk), FileMode.Open, FileAccess.Read, _counters) : null, count);
    }

    /// <summary>Removes the file of <paramref name="chunk"/> and gives its bytes back to the scratch accounting (once).</summary>
    internal void Delete(long chunk)
    {
        long count = Interlocked.Exchange(ref _entries[chunk], 0);
        if (count == 0) return;
        _counters?.RemoveScratch(count * sizeof(T));
        CloseWriter(chunk);
        File.Delete(PathOf(chunk));
    }

    public void Dispose()
    {
        CloseWriters();
        for (long c = 0; c < _entries.Length; c++) Delete(c);
    }
}

/// <summary>Sequential reader of one chunk of a <see cref="DistScratch{T}"/>.</summary>
internal sealed unsafe class DistReader<T> : IDisposable
    where T : unmanaged
{
    private readonly CountedFile? _file;
    private long _position;

    internal DistReader(CountedFile? file, long count)
    {
        _file = file;
        Count = count;
    }

    /// <summary>Entries in the chunk.</summary>
    internal long Count { get; }

    /// <summary>Reads the next entries into <paramref name="buffer"/>; returns the number read (0 at the end). A chunk file that is shorter than its count throws <see cref="EndOfStreamException"/>.</summary>
    internal int Read(Span<T> buffer)
    {
        int take = (int)Math.Min(buffer.Length, Count - _position);
        if (take <= 0) return 0;
        _file!.ReadExactAt(MemoryMarshal.AsBytes(buffer[..take]), _position * sizeof(T));
        _position += take;
        return take;
    }

    public void Dispose() => _file?.Dispose();
}

/// <summary>
/// One task's write side of a distribution (the prototype's <c>SpoolWriter</c>): a buffer of at most <c>bufferBytes</c> per chunk (all taken from one arena block, so the sum of the P buffers is charged to the
/// budget), flushed to the chunk file of the <see cref="DistScratch{T}"/> when it is full and by <see cref="FlushAll"/>. What is still in a buffer is readable through <see cref="PendingSpan"/>, so a chunk that
/// never outgrows its buffer need not touch the disk. Not thread-safe: every task has its own writer, the files are shared.
/// </summary>
internal sealed unsafe class DistWriter<T>
    where T : unmanaged
{
    private readonly DistScratch<T> _scratch;
    private readonly Buf<T> _buffers;
    private readonly int[] _filled;
    private readonly long _firstChunk;
    private readonly int _capacity;

    /// <param name="scratch">The files.</param>
    /// <param name="arena">Owner of the buffer block.</param>
    /// <param name="firstChunk">The first chunk this writer will see.</param>
    /// <param name="chunkCount">Number of consecutive chunks from <paramref name="firstChunk"/>.</param>
    /// <param name="bufferBytes">Buffer per chunk (at least one tuple).</param>
    internal DistWriter(DistScratch<T> scratch, BudgetedArena arena, long firstChunk, long chunkCount, int bufferBytes)
    {
        ArgumentNullException.ThrowIfNull(scratch);
        ArgumentNullException.ThrowIfNull(arena);
        ArgumentOutOfRangeException.ThrowIfNegative(firstChunk);
        ArgumentOutOfRangeException.ThrowIfNegative(chunkCount);
        _scratch = scratch;
        _firstChunk = firstChunk;
        _capacity = Math.Max(1, bufferBytes / sizeof(T));
        _filled = new int[chunkCount];
        _buffers = arena.Allocate<T>(checked((int)(chunkCount * _capacity)), zero: false, "dist.tuples");
    }

    /// <summary>Tuples a chunk buffer holds before it is flushed.</summary>
    internal int Capacity => _capacity;

    /// <summary>Appends one tuple to the buffer of <paramref name="chunk"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal void Add(long chunk, in T item)
    {
        int local = Local(chunk);
        int filled = _filled[local];
        _buffers[(local * _capacity) + filled] = item;
        if (++filled == _capacity)
        {
            Flush(local, filled);
            filled = 0;
        }
        _filled[local] = filled;
    }

    /// <summary>Entries of <paramref name="chunk"/> that are still in the buffer.</summary>
    internal int Pending(long chunk) => _filled[Local(chunk)];

    /// <summary>The buffered entries of <paramref name="chunk"/> (valid until the next <see cref="Add"/> to it).</summary>
    internal ReadOnlySpan<T> PendingSpan(long chunk)
    {
        int local = Local(chunk);
        int filled = _filled[local];
        return _buffers.Slice(local * _capacity, filled).AsSpan(filled);
    }

    /// <summary>Writes out every partly filled buffer.</summary>
    internal void FlushAll()
    {
        for (int local = 0; local < _filled.Length; local++)
        {
            if (_filled[local] == 0) continue;
            Flush(local, _filled[local]);
            _filled[local] = 0;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int Local(long chunk)
    {
        long local = chunk - _firstChunk;
        if ((ulong)local >= (ulong)_filled.Length) ThrowChunkOutside(chunk);
        return (int)local;
    }

    [DoesNotReturn]
    private void ThrowChunkOutside(long chunk)
        => throw new ArgumentOutOfRangeException(nameof(chunk), $"chunk {chunk} is outside [{_firstChunk}, {_firstChunk + _filled.Length})");

    private void Flush(int local, int count) => _scratch.Append(_firstChunk + local, _buffers.Slice(local * _capacity, count).AsSpan(count));
}
