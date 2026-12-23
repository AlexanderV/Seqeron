using System.Buffers.Binary;
using System.IO.Compression;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Writer for BGZF, the blocked gzip format of htslib (SAM specification §4.1): the data is cut into blocks of
/// at most 65280 bytes (<c>BGZF_BLOCK_SIZE</c>), each written as one gzip member with a <c>BC</c> extra
/// subfield, and disposing appends the 28-byte end-of-file marker block. As htslib <c>bgzf.c</c>,
/// <see cref="FlushBlockIfNeeded"/> keeps a record inside one block where it fits.
/// </summary>
/// <remarks>The blocks are those of htslib; the deflate bytes inside a block come from the .NET zlib and need not
/// equal those of another zlib build. Not thread-safe.</remarks>
public sealed class BgzfWriter : Stream
{
    /// <summary>Uncompressed bytes per block (htslib <c>BGZF_BLOCK_SIZE</c>).</summary>
    public const int BlockSize = 0xff00;

    private const int MaxMemberSize = 65536;
    private const int HeaderSize = 18;

    private readonly Stream _stream;
    private readonly bool _leaveOpen;
    private readonly CompressionLevel _level;
    private readonly byte[] _block = new byte[BlockSize];
    private readonly MemoryStream _member = new(MaxMemberSize);
    private int _length;
    private long _blockAddress; // compressed bytes written so far
    private bool _closed;

    /// <summary>Writes BGZF to <paramref name="stream"/>, starting at its current position.</summary>
    public BgzfWriter(Stream stream, CompressionLevel level = CompressionLevel.Optimal, bool leaveOpen = false)
    {
        ArgumentNullException.ThrowIfNull(stream);
        if (!stream.CanWrite)
            throw new ArgumentException("A BGZF output stream must be writable.", nameof(stream));
        _stream = stream;
        _level = level;
        _leaveOpen = leaveOpen;
    }

    /// <summary>Creates a BGZF file.</summary>
    public static BgzfWriter Create(string filePath, CompressionLevel level = CompressionLevel.Optimal) =>
        new(new FileStream(filePath, FileMode.Create, FileAccess.Write, FileShare.None), level);

    /// <summary>Compresses a file into BGZF, as <c>bgzip -c source &gt; destination</c>.</summary>
    public static void CompressFile(string sourcePath, string destinationPath, CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(sourcePath);
        ArgumentNullException.ThrowIfNull(destinationPath);
        using var source = File.OpenRead(sourcePath);
        if (Path.GetFullPath(sourcePath) == Path.GetFullPath(destinationPath))
            throw new ArgumentException("Source and destination must be different files.", nameof(destinationPath));
        using var writer = Create(destinationPath, level);
        source.CopyTo(writer, BlockSize);
    }

    /// <summary>
    /// Virtual file offset (<c>coffset &lt;&lt; 16 | uoffset</c>) of the next byte to be written, as
    /// <c>bgzf_tell</c>.
    /// </summary>
    public long VirtualPosition => (_blockAddress << 16) | (uint)_length;

    /// <summary>
    /// Ends the current block when <paramref name="size"/> more bytes would not fit into it (htslib
    /// <c>bgzf_flush_try</c>), so that a following record of that size is not split.
    /// </summary>
    public void FlushBlockIfNeeded(long size)
    {
        ThrowIfClosed();
        if (_length + size > BlockSize)
            WriteBlock();
    }

    /// <inheritdoc />
    public override void Write(ReadOnlySpan<byte> buffer)
    {
        ThrowIfClosed();
        while (buffer.Length > 0)
        {
            int count = Math.Min(BlockSize - _length, buffer.Length);
            buffer[..count].CopyTo(_block.AsSpan(_length));
            _length += count;
            buffer = buffer[count..];
            if (_length == BlockSize)
                WriteBlock();
        }
    }

    /// <inheritdoc />
    public override void Write(byte[] buffer, int offset, int count) => Write(buffer.AsSpan(offset, count));

    /// <inheritdoc />
    public override void WriteByte(byte value) => Write([value]);

    /// <summary>Ends the current block (if it holds data) and flushes the underlying stream.</summary>
    public override void Flush()
    {
        ThrowIfClosed();
        WriteBlock();
        _stream.Flush();
    }

    private void WriteBlock()
    {
        if (_length == 0)
            return;

        var data = _block.AsSpan(0, _length);
        Compress(data, _level);
        // Incompressible data can exceed the 64 KiB member limit; store it instead, as htslib does.
        if (_member.Length - 10 + HeaderSize > MaxMemberSize)
            Compress(data, CompressionLevel.NoCompression);

        // .NET writes a gzip member with a plain 10-byte header; keep its deflate data, CRC-32 and ISIZE.
        var member = _member.GetBuffer();
        if (member[0] != 0x1f || member[1] != 0x8b || member[3] != 0)
            throw new InvalidOperationException("Unexpected gzip header from the compression library.");
        int payload = (int)_member.Length - 10;
        Span<byte> header = [0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0];
        BinaryPrimitives.WriteUInt16LittleEndian(header[16..], (ushort)(HeaderSize + payload - 1));
        _stream.Write(header);
        _stream.Write(member, 10, payload);
        _blockAddress += HeaderSize + payload;
        _length = 0;
    }

    private void Compress(ReadOnlySpan<byte> data, CompressionLevel level)
    {
        _member.SetLength(0);
        using var gzip = new GZipStream(_member, level, leaveOpen: true);
        gzip.Write(data);
    }

    private void ThrowIfClosed() => ObjectDisposedException.ThrowIf(_closed, this);

    /// <inheritdoc />
    public override bool CanRead => false;
    /// <inheritdoc />
    public override bool CanSeek => false;
    /// <inheritdoc />
    public override bool CanWrite => !_closed;
    /// <inheritdoc />
    public override long Length => throw new NotSupportedException();
    /// <inheritdoc />
    public override long Position
    {
        get => throw new NotSupportedException("Use VirtualPosition.");
        set => throw new NotSupportedException();
    }
    /// <inheritdoc />
    public override int Read(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    /// <inheritdoc />
    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
    /// <inheritdoc />
    public override void SetLength(long value) => throw new NotSupportedException();

    /// <summary>Writes the last block and the end-of-file marker.</summary>
    protected override void Dispose(bool disposing)
    {
        if (disposing && !_closed)
        {
            try
            {
                WriteBlock();
                _stream.Write(EofMarker);
                _stream.Flush();
            }
            finally
            {
                _closed = true;
                if (!_leaveOpen)
                    _stream.Dispose();
            }
        }

        base.Dispose(disposing);
    }

    internal static ReadOnlySpan<byte> EofMarker =>
    [
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0,
        0, 0, 0, 0, 0, 0, 0, 0
    ];
}
