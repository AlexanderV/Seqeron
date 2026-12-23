using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Reader for BGZF, the blocked gzip format of htslib (SAM specification, "The BGZF compression format"): a
/// series of gzip members of at most 64 KiB each, whose <c>BC</c> extra subfield gives the block size. It reads
/// the uncompressed bytes forward and supports random access by <em>virtual file offset</em>
/// (<c>coffset &lt;&lt; 16 | uoffset</c>), the address used by BAI, tabix and CSI indexes.
/// </summary>
/// <remarks>Each block's CRC-32 and length are verified. Malformed, truncated or non-BGZF input raises
/// <see cref="InvalidDataException"/>, also when the data ends without the end-of-file marker block (a cut on a
/// block boundary). Not thread-safe.</remarks>
public sealed class BgzfReader : Stream
{
    private const int MaxBlockSize = 65536;

    private readonly Stream _stream;
    private readonly bool _leaveOpen;
    private readonly long _start;
    private readonly byte[] _block = new byte[MaxBlockSize];
    private readonly byte[] _compressed = new byte[MaxBlockSize];
    private long _blockOffset;       // compressed offset of the loaded block
    private long _nextBlockOffset;   // compressed offset of the block after it
    private long _dataEndOffset;     // compressed offset after the last block that held data
    private int _blockLength;
    private int _position;           // uncompressed offset within the loaded block
    private bool _lastBlockEmpty;    // the last block read holds no data, as the end-of-file marker

    /// <summary>Reads BGZF from a stream positioned at the first block; seeking requires a seekable stream.</summary>
    public BgzfReader(Stream stream, bool leaveOpen = false)
    {
        ArgumentNullException.ThrowIfNull(stream);
        if (!stream.CanRead)
            throw new ArgumentException("A BGZF stream must be readable.", nameof(stream));
        _stream = stream;
        _leaveOpen = leaveOpen;
        _start = stream.CanSeek ? stream.Position : 0;
    }

    // samtools faidx / fqidx read a BGZF file without the end-of-file marker (htslib only warns), so the
    // indexed-FASTA readers opt out of the truncation check; every other reader keeps it.
    internal bool AllowMissingEofMarker { get; init; }

    /// <summary>Opens a BGZF file.</summary>
    public static BgzfReader Open(string filePath) =>
        new(new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.Read));

    /// <summary>True when the file starts with a BGZF block header (gzip with a <c>BC</c> extra subfield).</summary>
    public static bool IsBgzfFile(string filePath)
    {
        using var stream = File.OpenRead(filePath);
        return HasBlockHeader(stream);
    }

    // True when a BGZF block header starts at the position of the (seekable) stream, which is kept.
    internal static bool HasBlockHeader(Stream stream)
    {
        long start = stream.Position;
        Span<byte> header = stackalloc byte[BlockHeaderLength];
        int read = stream.ReadAtLeast(header, header.Length, throwOnEndOfStream: false);
        stream.Position = start;
        return IsBlockHeader(header[..read]);
    }

    internal const int BlockHeaderLength = 18;

    // True when the bytes start with a BGZF block header.
    internal static bool IsBlockHeader(ReadOnlySpan<byte> header) =>
        header.Length >= BlockHeaderLength
        && header[0] == 0x1f && header[1] == 0x8b && header[2] == 8 && (header[3] & 4) != 0
        && header[12] == (byte)'B' && header[13] == (byte)'C';

    // Random access never reaches the end of the file, so the indexed readers look for the marker when they open,
    // as bcftools does.
    internal static BgzfReader OpenComplete(string filePath)
    {
        var reader = Open(filePath);
        if (reader.HasEofMarker())
            return reader;
        reader.Dispose();
        throw new InvalidDataException($"'{filePath}' has no BGZF end-of-file marker: the file is truncated.");
    }

    // Reads the block that follows, giving its compressed offset and uncompressed length (for building a .gzi).
    internal bool TryReadBlock(out long compressedOffset, out int length)
    {
        bool loaded = LoadBlock();
        compressedOffset = loaded ? _blockOffset : 0;
        length = loaded ? _blockLength : 0;
        _position = _blockLength;
        return loaded;
    }

    /// <summary>
    /// Virtual file offset of the next byte to be read. At the end of a block it is the start of the next
    /// block, as <c>bgzf_tell</c> reports after reading a whole block.
    /// </summary>
    public long VirtualPosition => _position < _blockLength
        ? (_blockOffset << 16) | (uint)_position
        : _nextBlockOffset << 16;

    // Start of the block following the last data block read so far (where htslib's bgzf_tell stays at the end).
    internal long VirtualDataEnd => _dataEndOffset << 16;

    /// <summary>Moves to a virtual file offset (<c>coffset &lt;&lt; 16 | uoffset</c>).</summary>
    public void SeekVirtual(long virtualOffset)
    {
        if (!_stream.CanSeek)
            throw new NotSupportedException("Random access requires a seekable stream.");
        long compressedOffset = virtualOffset >>> 16;
        int within = (int)(virtualOffset & 0xffff);

        if (_blockLength == 0 || compressedOffset != _blockOffset)
        {
            _stream.Position = _start + compressedOffset;
            _nextBlockOffset = compressedOffset;
            _blockLength = _position = 0;
            if (within > 0 && !LoadBlock())
                throw new InvalidDataException($"Virtual offset {virtualOffset} is past the end of the BGZF file.");
        }

        if (within > _blockLength)
            throw new InvalidDataException($"Virtual offset {virtualOffset} points past the end of its BGZF block.");
        _position = within;
    }

    /// <summary>True when the (seekable) file ends with the 28-byte BGZF end-of-file marker block.</summary>
    public bool HasEofMarker()
    {
        var marker = BgzfWriter.EofMarker;
        long saved = _stream.Position;
        if (_stream.Length - _start < marker.Length)
            return false;
        Span<byte> tail = stackalloc byte[28];
        _stream.Position = _stream.Length - marker.Length;
        _stream.ReadExactly(tail);
        _stream.Position = saved;
        return tail.SequenceEqual(marker);
    }

    /// <inheritdoc />
    public override int Read(Span<byte> buffer)
    {
        int total = 0;
        while (total < buffer.Length && EnsureData())
        {
            int count = Math.Min(buffer.Length - total, _blockLength - _position);
            _block.AsSpan(_position, count).CopyTo(buffer[total..]);
            _position += count;
            total += count;
        }

        return total;
    }

    /// <inheritdoc />
    public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

    /// <summary>Reads the next LF-terminated line (UTF-8; a trailing CR is removed), or null at the end.</summary>
    public string? ReadLine()
    {
        MemoryStream? pending = null;
        while (EnsureData())
        {
            var rest = _block.AsSpan(_position, _blockLength - _position);
            int newline = rest.IndexOf((byte)'\n');
            if (newline < 0)
            {
                (pending ??= new MemoryStream()).Write(rest);
                _position = _blockLength;
                continue;
            }

            _position += newline + 1;
            if (pending == null)
                return Decode(rest[..newline]);
            pending.Write(rest[..newline]);
            return Decode(pending.GetBuffer().AsSpan(0, (int)pending.Length));
        }

        return pending == null ? null : Decode(pending.GetBuffer().AsSpan(0, (int)pending.Length));

        static string Decode(ReadOnlySpan<byte> line) =>
            Encoding.UTF8.GetString(line.Length > 0 && line[^1] == (byte)'\r' ? line[..^1] : line);
    }

    private bool EnsureData()
    {
        while (_position >= _blockLength)
        {
            if (!LoadBlock())
                return false;
        }

        return true;
    }

    // Loads the block at _nextBlockOffset (the stream is positioned there). False at the end of the file.
    private bool LoadBlock()
    {
        int read = _stream.ReadAtLeast(_compressed.AsSpan(0, 12), 12, throwOnEndOfStream: false);
        if (read == 0)
        {
            // htslib's rule (bgzf.c, "EOF marker is absent"): the data must end with an empty block.
            if (!AllowMissingEofMarker && !_lastBlockEmpty && !(_stream.CanSeek && HasEofMarker()))
                throw new InvalidDataException("No BGZF end-of-file marker: the input is truncated.");
            return false;
        }
        if (read < 12 || _compressed[0] != 0x1f || _compressed[1] != 0x8b || _compressed[2] != 8 || (_compressed[3] & 4) == 0)
            throw new InvalidDataException("Not a BGZF block: wrong or truncated gzip header.");

        int extraLength = BinaryPrimitives.ReadUInt16LittleEndian(_compressed.AsSpan(10));
        if (12 + extraLength > MaxBlockSize)
            throw new InvalidDataException("BGZF extra field is too long.");
        Fill(12, extraLength);

        int blockSize = 0;
        for (int i = 12; i + 4 <= 12 + extraLength;)
        {
            int length = BinaryPrimitives.ReadUInt16LittleEndian(_compressed.AsSpan(i + 2));
            if (_compressed[i] == (byte)'B' && _compressed[i + 1] == (byte)'C' && length == 2 && i + 6 <= 12 + extraLength)
                blockSize = BinaryPrimitives.ReadUInt16LittleEndian(_compressed.AsSpan(i + 4)) + 1;
            i += 4 + length;
        }

        if (blockSize < 12 + extraLength + 8)
            throw new InvalidDataException("Not a BGZF block: the BC block-size subfield is missing or invalid.");
        Fill(12 + extraLength, blockSize - 12 - extraLength);

        uint inputSize = BinaryPrimitives.ReadUInt32LittleEndian(_compressed.AsSpan(blockSize - 4));
        if (inputSize > MaxBlockSize)
            throw new InvalidDataException("BGZF block claims more than 65536 uncompressed bytes.");

        // zlib verifies the CRC-32 and ISIZE trailer of the member.
        int length2 = 0;
        using (var gzip = new GZipStream(new MemoryStream(_compressed, 0, blockSize, writable: false), CompressionMode.Decompress))
        {
            int n;
            while (length2 < MaxBlockSize && (n = gzip.Read(_block, length2, MaxBlockSize - length2)) > 0)
                length2 += n;
            if (length2 == MaxBlockSize && gzip.ReadByte() >= 0)
                throw new InvalidDataException("BGZF block holds more than 65536 uncompressed bytes.");
        }

        if (length2 != inputSize)
            throw new InvalidDataException("BGZF block length does not match its ISIZE field (truncated or corrupt block).");

        _blockOffset = _nextBlockOffset;
        _nextBlockOffset += blockSize;
        _blockLength = length2;
        _lastBlockEmpty = length2 == 0;
        _position = 0;
        if (length2 > 0)
            _dataEndOffset = _nextBlockOffset;
        return true;
    }

    private void Fill(int offset, int count)
    {
        if (_stream.ReadAtLeast(_compressed.AsSpan(offset, count), count, throwOnEndOfStream: false) < count)
            throw new InvalidDataException("Truncated BGZF block.");
    }

    /// <inheritdoc />
    public override bool CanRead => true;
    /// <summary>False: byte-offset seeking is not supported; use <see cref="SeekVirtual"/>.</summary>
    public override bool CanSeek => false;
    /// <inheritdoc />
    public override bool CanWrite => false;
    /// <inheritdoc />
    public override long Length => throw new NotSupportedException();
    /// <inheritdoc />
    public override long Position
    {
        get => throw new NotSupportedException("Use VirtualPosition.");
        set => throw new NotSupportedException("Use SeekVirtual.");
    }
    /// <inheritdoc />
    public override void Flush() { }
    /// <inheritdoc />
    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException("Use SeekVirtual.");
    /// <inheritdoc />
    public override void SetLength(long value) => throw new NotSupportedException();
    /// <inheritdoc />
    public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();

    /// <inheritdoc />
    protected override void Dispose(bool disposing)
    {
        if (disposing && !_leaveOpen)
            _stream.Dispose();
        base.Dispose(disposing);
    }
}
