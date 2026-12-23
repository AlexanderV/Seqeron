using System.Buffers.Binary;
using System.Globalization;

namespace SuffixTree.Esa.External;

/// <summary>Receives a span (a delegate type, because a span cannot be a type argument of <c>Action</c>).</summary>
/// <param name="bytes">The bytes.</param>
internal delegate void SpanSink(ReadOnlySpan<byte> bytes);

/// <summary>
/// The writer of the record table that the FASTA ingest makes on the way (ADR-005 section 7.2, the DOCMAP section): the names and the starts of the records go straight to three scratch files (the starts, the offsets of the names, the names), through four buffers of a fixed size,
/// so that the memory held does not grow with the number of records (a draft assembly of 10^6 contigs does not hold its 60 MB of names). <see cref="Complete"/> closes the table, appends the last offset of the names, and fixes the length and the CRC-32C of the payload, which is the
/// three files one after the other (the starts, then the offsets, then the names; <see cref="Stream"/>). Numbers are four bytes little endian: the builder writes <c>POS_WIDTH</c> 4 only (owner decision O2 of ADR-005).
/// </summary>
internal sealed class DocMapTable : IDisposable
{
    /// <summary>Default bytes of each of the four buffers.</summary>
    internal const int DefaultBufferBytes = 1 << 16;

    private const int Width = 4;

    private readonly string _directory;
    private readonly Spool _starts;
    private readonly Spool _offsets;
    private readonly Spool _names;
    private readonly byte[] _read;
    private long _count;
    private long _namesBytes;
    private long _firstStart;
    private long _lastStart;
    private bool _completed;
    private bool _disposed;

    internal DocMapTable(string directory, IoCounters? counters = null, int bufferBytes = DefaultBufferBytes)
    {
        ArgumentNullException.ThrowIfNull(directory);
        ArgumentOutOfRangeException.ThrowIfLessThan(bufferBytes, 1);
        _directory = directory;
        Directory.CreateDirectory(directory);
        _starts = new Spool(Path.Combine(directory, "docmap-starts.bin"), counters, bufferBytes);
        _offsets = new Spool(Path.Combine(directory, "docmap-offsets.bin"), counters, bufferBytes);
        _names = new Spool(Path.Combine(directory, "docmap-names.bin"), counters, bufferBytes);
        _read = new byte[bufferBytes];
    }

    /// <summary>Records added.</summary>
    internal long Count => _count;

    /// <summary>Bytes of names added.</summary>
    internal long NamesBytes => _namesBytes;

    /// <summary>Bytes of the payload of the section (known after <see cref="Complete"/>).</summary>
    internal long PayloadLength { get; private set; }

    /// <summary>CRC-32C of the payload (known after <see cref="Complete"/>).</summary>
    internal uint Crc { get; private set; }

    /// <summary>Bytes of the buffers held: three write buffers and one read buffer, a number that does not depend on the number of records.</summary>
    internal long HeldBytes => _starts.BufferBytes + _offsets.BufferBytes + _names.BufferBytes + _read.Length;

    /// <summary>Bytes of scratch files alive (the account of the build's <see cref="IoCounters"/>).</summary>
    internal long ScratchBytes => _starts.Flushed + _offsets.Flushed + _names.Flushed;

    /// <summary>Adds a record: its name and the position in the text of its first letter.</summary>
    /// <exception cref="InvalidOperationException">The table is closed, or the start is before the start of the record before it.</exception>
    /// <exception cref="NotSupportedException">The start or the names do not fit four bytes.</exception>
    internal void Add(ReadOnlySpan<byte> name, long start)
    {
        if (_completed) throw new InvalidOperationException("the record table is closed");
        if (start < _lastStart) throw new InvalidOperationException(string.Create(CultureInfo.InvariantCulture, $"record {_count} starts at {start}, before the record before it, which starts at {_lastStart}"));
        if (start > IndexLimits.MaxContainer4 || _namesBytes + name.Length > IndexLimits.MaxContainer4) throw new NotSupportedException($"the record table of a container with 4-byte positions holds positions and names up to {IndexLimits.Quote(nameof(IndexLimits.MaxContainer4), IndexLimits.MaxContainer4)} bytes");
        Span<byte> number = stackalloc byte[Width];
        BinaryPrimitives.WriteUInt32LittleEndian(number, (uint)start);
        _starts.Append(number);
        BinaryPrimitives.WriteUInt32LittleEndian(number, (uint)_namesBytes);
        _offsets.Append(number);
        _names.Append(name);
        if (_count == 0) _firstStart = start;
        _count++;
        _namesBytes += name.Length;
        _lastStart = start;
    }

    /// <summary>Closes the table for a text of <paramref name="textLength"/> symbols: checks that the first start is 0 and the last is inside the text, appends the last offset of the names, fixes the length and the CRC-32C of the payload.</summary>
    /// <exception cref="InvalidOperationException">The table is closed, has no record, or its starts do not fit the text.</exception>
    internal void Complete(long textLength)
    {
        if (_completed) throw new InvalidOperationException("the record table is closed");
        if (_count == 0) throw new InvalidOperationException("a record table of no record is no table");
        if (_firstStart != 0) throw new InvalidOperationException(string.Create(CultureInfo.InvariantCulture, $"the first record starts at {_firstStart}, not at 0"));
        if (_lastStart > textLength) throw new InvalidOperationException(string.Create(CultureInfo.InvariantCulture, $"a record starts at {_lastStart}, past the end of the text of {textLength} symbols"));
        Span<byte> number = stackalloc byte[Width];
        BinaryPrimitives.WriteUInt32LittleEndian(number, (uint)_namesBytes);
        _offsets.Append(number);
        _starts.Flush();
        _offsets.Flush();
        _names.Flush();
        _completed = true;
        PayloadLength = (Width * ((2 * _count) + 1)) + _namesBytes;
        uint crc = 0;
        Stream(bytes => crc = Crc32C.Append(crc, bytes));
        Crc = crc;
    }

    /// <summary>Hands the payload of the section, in order, to <paramref name="sink"/> (pieces of at most the buffer size).</summary>
    /// <exception cref="InvalidOperationException">The table is not closed.</exception>
    internal void Stream(SpanSink sink)
    {
        ArgumentNullException.ThrowIfNull(sink);
        if (!_completed) throw new InvalidOperationException("the record table is not closed: the payload is not known");
        foreach (Spool file in new[] { _starts, _offsets, _names }) file.ReadAll(_read, sink);
    }

    /// <summary>Deletes the scratch files and takes their bytes off the account.</summary>
    public void Dispose()
    {
        if (_disposed) return;
        _disposed = true;
        _starts.Dispose();
        _offsets.Dispose();
        _names.Dispose();
        try
        {
            if (Directory.Exists(_directory) && !Directory.EnumerateFileSystemEntries(_directory).Any()) Directory.Delete(_directory);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // the directory belongs to the ingest, which removes it
        }
    }

    /// <summary>One scratch file with a write buffer of its own and the account of its bytes.</summary>
    private sealed class Spool : IDisposable
    {
        private readonly CountedFile _file;
        private readonly IoCounters? _counters;
        private readonly byte[] _buffer;
        private readonly string _path;
        private int _filled;
        private bool _disposed;

        internal Spool(string path, IoCounters? counters, int bufferBytes)
        {
            _path = path;
            _counters = counters;
            _buffer = new byte[bufferBytes];
            _file = new CountedFile(path, FileMode.Create, FileAccess.ReadWrite, counters);
        }

        internal long BufferBytes => _buffer.Length;

        /// <summary>Bytes that reached the file (and the account).</summary>
        internal long Flushed { get; private set; }

        internal void Append(ReadOnlySpan<byte> data)
        {
            while (!data.IsEmpty)
            {
                int take = Math.Min(_buffer.Length - _filled, data.Length);
                data[..take].CopyTo(_buffer.AsSpan(_filled));
                _filled += take;
                data = data[take..];
                if (_filled == _buffer.Length) Flush();
            }
        }

        internal void Flush()
        {
            if (_filled == 0) return;
            _file.WriteAt(_buffer.AsSpan(0, _filled), Flushed);
            Flushed += _filled;
            _counters?.AddScratch(_filled);
            _filled = 0;
        }

        internal void ReadAll(byte[] buffer, SpanSink sink)
        {
            for (long at = 0; at < Flushed; at += buffer.Length)
            {
                int take = (int)Math.Min(buffer.Length, Flushed - at);
                _file.ReadExactAt(buffer.AsSpan(0, take), at);
                sink(buffer.AsSpan(0, take));
            }
        }

        public void Dispose()
        {
            if (_disposed) return;
            _disposed = true;
            _file.Dispose();
            try
            {
                File.Delete(_path);
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                // the ledger is made right below whatever happens to the file
            }
            _counters?.RemoveScratch(Flushed);
        }
    }
}
