using System.Buffers.Binary;
using System.IO.Compression;

namespace Seqeron.Genomics.IO;

/// <summary>
/// The one decompressing reader of the file inputs. A gzip or BGZF input that is truncated or corrupt is an
/// <see cref="InvalidDataException"/>, never a shorter result: members are read as <c>gzip -dc</c> reads them
/// (concatenated members, zero padding; a truncated file, a wrong CRC-32 or ISIZE or trailing data is an error),
/// and a BGZF file must also end with the end-of-file marker block, as <c>bcftools</c> and pysam require
/// (a cut on a block boundary leaves a valid gzip file).
/// </summary>
/// <remarks>
/// <para>Input that cannot seek (a pipe, FIFO or <c>/dev/stdin</c>) is read once, front to back: plain text and
/// BGZF are streamed (a BGZF stream that ends without the marker block is an error when its end is reached), and
/// other gzip input is first copied to a temporary file, deleted on close, and verified there.</para>
/// </remarks>
/// <remarks>Public so that readers outside the IO layer use it instead of <c>GZipStream</c>, which returns a
/// truncated input as if it were whole.</remarks>
public static class CompressedTextInput
{
    /// <summary>
    /// Text input of the sequence, annotation and variant parsers: gzip is recognised by its magic bytes, as zlib
    /// <c>gzopen</c> and htslib do, and decompressed.
    /// </summary>
    public static StreamReader OpenText(string filePath) => new(OpenDetected(filePath));

    /// <summary>The bytes of a file, decompressed when it starts with the gzip magic.</summary>
    public static Stream OpenDetected(string filePath) => OpenDetected(filePath, out _);

    /// <summary><see cref="OpenDetected(string)"/>.</summary>
    /// <param name="filePath">The file, pipe or FIFO.</param>
    /// <param name="rereadable">False when the path can be read only once, so it must not be opened again.</param>
    internal static Stream OpenDetected(string filePath, out bool rereadable)
    {
        var file = File.OpenRead(filePath);
        rereadable = file.CanSeek;
        try
        {
            if (rereadable)
            {
                Span<byte> magic = stackalloc byte[2];
                int read = file.ReadAtLeast(magic, magic.Length, throwOnEndOfStream: false);
                file.Position = 0;
                return HasGzipMagic(magic[..read]) ? OpenGzip(file) : file;
            }

            var input = Peek(file, BgzfReader.BlockHeaderLength, out var head);
            return HasGzipMagic(head) ? OpenForwardGzip(head, input) : input;
        }
        catch
        {
            file.Dispose();
            throw;
        }
    }

    /// <summary>
    /// The first bytes of a stream that need not seek, and a stream that still yields all of them.
    /// </summary>
    internal static Stream Peek(Stream stream, int count, out byte[] head)
    {
        head = new byte[count];
        int read = stream.ReadAtLeast(head, count, throwOnEndOfStream: false);
        Array.Resize(ref head, read);
        return new PrefixedStream(head, stream);
    }

    /// <summary>
    /// A new empty temporary file, private to the user. On Unix it is unlinked at once, so that nothing is left even
    /// when the process dies; on Windows it is deleted when it is closed.
    /// </summary>
    internal static FileStream CreateTemporaryFile()
    {
        var options = new FileStreamOptions
        {
            Mode = FileMode.CreateNew,
            Access = FileAccess.ReadWrite,
            Share = FileShare.None
        };
        if (OperatingSystem.IsWindows())
            options.Options = FileOptions.DeleteOnClose;
        else
            options.UnixCreateMode = UnixFileMode.UserRead | UnixFileMode.UserWrite;

        var file = new FileStream(Path.Combine(Path.GetTempPath(), Path.GetRandomFileName()), options);
        if (!OperatingSystem.IsWindows())
            File.Delete(file.Name);
        return file;
    }

    /// <summary>The rest of a stream, copied to a temporary file and positioned at its start.</summary>
    internal static FileStream Spool(Stream source)
    {
        var spool = CreateTemporaryFile();
        try
        {
            using (source)
                source.CopyTo(spool);
            spool.Position = 0;
            return spool;
        }
        catch
        {
            spool.Dispose();
            throw;
        }
    }

    /// <summary>True when the bytes start with the gzip magic (RFC 1952).</summary>
    internal static bool HasGzipMagic(ReadOnlySpan<byte> bytes) => bytes.Length >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b;

    /// <summary>
    /// A text input of <c>bedToBigBed</c> (BED, chrom.sizes), chosen by the name as kent <c>lineFileOpen</c> does: a
    /// file named <c>*.gz</c> or <c>*.zip</c> is decompressed, any other is read as it is; a zip archive must hold one
    /// entry. <c>*.Z</c> and <c>*.bz2</c>, which kent hands to <c>gzip -dc</c> and <c>bzip2 -dc</c>, have no decoder
    /// in .NET and are rejected.
    /// </summary>
    internal static Stream Open(string filePath)
    {
        if (filePath.EndsWith(".gz", StringComparison.Ordinal))
            return OpenGzip(File.OpenRead(filePath));
        if (filePath.EndsWith(".zip", StringComparison.Ordinal))
            return OpenZip(filePath);
        if (filePath.EndsWith(".bz2", StringComparison.Ordinal) || filePath.EndsWith(".Z", StringComparison.Ordinal))
            throw new InvalidDataException(
                $"'{filePath}': bzip2 and compress (.Z) input cannot be decompressed by .NET; decompress it first.");
        return File.OpenRead(filePath);
    }

    /// <summary>
    /// The uncompressed bytes of a seekable gzip stream; every member is verified when it ends. The missing BGZF
    /// end-of-file marker is not checked here.
    /// </summary>
    internal static Stream Inflate(Stream gzip) => new GzipMembersStream(gzip);

    // BGZF goes through BgzfReader, which verifies a block before it hands out any of its bytes, as htslib does;
    // the marker is looked for when the file is opened, as bcftools and pysam do.
    private static Stream OpenGzip(FileStream file)
    {
        if (!file.CanSeek)
        {
            var input = Peek(file, BgzfReader.BlockHeaderLength, out var head);
            return OpenForwardGzip(head, input);
        }

        if (!BgzfReader.HasBlockHeader(file))
            return Inflate(file);

        var bgzf = new BgzfReader(file);
        if (bgzf.HasEofMarker())
            return bgzf;
        bgzf.Dispose();
        throw new InvalidDataException($"'{file.Name}' has no BGZF end-of-file marker: the file is truncated.");
    }

    // BgzfReader reads forward and checks for the marker at the end; other gzip members are located by seeking.
    private static Stream OpenForwardGzip(ReadOnlySpan<byte> head, Stream input) =>
        BgzfReader.IsBlockHeader(head) ? new BgzfReader(input) : Inflate(Spool(input));

    private static MemoryStream OpenZip(string filePath)
    {
        Stream file = File.OpenRead(filePath);
        if (!file.CanSeek)
            file = Spool(file); // the directory of a zip archive is at its end
        using var archive = new ZipArchive(file, ZipArchiveMode.Read);
        if (archive.Entries.Count != 1)
            throw new InvalidDataException($"'{filePath}' holds {archive.Entries.Count} entries; one is expected.");

        var entry = archive.Entries[0];
        var content = new MemoryStream();
        using (var stream = entry.Open())
            stream.CopyTo(content);
        if (content.Length != entry.Length ||
            Crc32.Append(0, content.GetBuffer().AsSpan(0, (int)content.Length)) != entry.Crc32)
            throw new InvalidDataException($"'{filePath}' is truncated or corrupt.");

        content.Position = 0;
        return content;
    }

    // The peeked bytes, then the rest of the stream. Forward only.
    private sealed class PrefixedStream(ReadOnlyMemory<byte> head, Stream rest) : Stream
    {
        private ReadOnlyMemory<byte> _head = head;

        public override int Read(Span<byte> buffer)
        {
            if (_head.IsEmpty)
                return rest.Read(buffer);

            int count = Math.Min(buffer.Length, _head.Length);
            _head.Span[..count].CopyTo(buffer);
            _head = _head[count..];
            // Filled in the same call: StreamReader looks for a byte order mark in its first read only.
            return count < buffer.Length ? count + rest.Read(buffer[count..]) : count;
        }

        public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

        protected override void Dispose(bool disposing)
        {
            if (disposing)
                rest.Dispose();
            base.Dispose(disposing);
        }

        public override bool CanRead => true;
        public override bool CanSeek => false;
        public override bool CanWrite => false;
        public override long Length => throw new NotSupportedException();
        public override long Position
        {
            get => throw new NotSupportedException();
            set => throw new NotSupportedException();
        }

        public override void Flush() { }
        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long value) => throw new NotSupportedException();
        public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    }

    // CRC-32 of gzip and zip (RFC 1952 §8).
    private static class Crc32
    {
        private static readonly uint[] Table = Enumerable.Range(0, 256).Select(n =>
        {
            uint c = (uint)n;
            for (int k = 0; k < 8; k++)
                c = (c & 1) != 0 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            return c;
        }).ToArray();

        public static uint Append(uint crc, ReadOnlySpan<byte> data)
        {
            crc = ~crc;
            foreach (byte b in data)
                crc = Table[(byte)(crc ^ b)] ^ (crc >> 8);
            return ~crc;
        }
    }

    // GZipStream returns a truncated stream as if it were whole and ignores trailing data, so each member is inflated
    // by DeflateStream and its CRC-32 and ISIZE trailer is then located and required.
    private sealed class GzipMembersStream(Stream file) : Stream
    {
        // DeflateStream reads ahead by less than this.
        private const int ReadAhead = 1 << 17;

        private DeflateStream? _member;
        private long _dataStart;
        private uint _crc;
        private long _length;
        private bool _any;
        private bool _end;

        public override int Read(Span<byte> buffer)
        {
            while (!_end && !buffer.IsEmpty)
            {
                if (_member == null && !StartMember())
                    break;

                int read = _member!.Read(buffer);
                if (read > 0)
                {
                    _crc = Crc32.Append(_crc, buffer[..read]);
                    _length += read;
                    return read;
                }

                FinishMember();
            }

            return 0;
        }

        public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

        private static InvalidDataException Corrupt() => new("The gzip file is truncated, corrupt or has trailing data.");

        private bool StartMember()
        {
            Span<byte> header = stackalloc byte[10];
            int got = file.ReadAtLeast(header, header.Length, throwOnEndOfStream: false);
            if (got == 0 && _any)
            {
                _end = true;
                return false;
            }

            if (got < 10 || header[0] != 0x1f || header[1] != 0x8b || header[2] != 8)
                throw Corrupt();

            int flags = header[3];
            if ((flags & 4) != 0) // FEXTRA: XLEN, then that many bytes
            {
                int length = Byte() | Byte() << 8; // read first: Position moves with the two bytes
                file.Position += length;
            }

            for (int name = 8; name <= 16; name <<= 1) // FNAME, FCOMMENT: zero-terminated
            {
                if ((flags & name) != 0)
                    SkipString();
            }

            if ((flags & 2) != 0) // FHCRC
                file.Position += 2;

            _any = true;
            _dataStart = file.Position;
            _crc = 0;
            _length = 0;
            _member = new DeflateStream(file, CompressionMode.Decompress, leaveOpen: true);
            return true;
        }

        private int Byte() => file.ReadByte() is var b and >= 0 ? b : throw Corrupt();

        private void SkipString()
        {
            int b;
            do
                b = Byte();
            while (b != 0);
        }

        private void FinishMember()
        {
            _member!.Dispose();
            _member = null;

            long from = Math.Max(_dataStart, file.Position - ReadAhead);
            long to = Math.Min(file.Length, file.Position + 8);
            if (to - from < 8)
                throw Corrupt();
            var tail = new byte[to - from];
            file.Position = from;
            file.ReadExactly(tail);

            Span<byte> trailer = stackalloc byte[8];
            BinaryPrimitives.WriteUInt32LittleEndian(trailer, _crc);
            BinaryPrimitives.WriteUInt32LittleEndian(trailer[4..], unchecked((uint)_length));
            for (int at = 0; ;)
            {
                int found = tail.AsSpan(at).IndexOf(trailer);
                if (found < 0)
                    throw Corrupt();

                // What follows the trailer: the end, another member, or zero padding.
                at += found;
                file.Position = from + at + 8;
                if (ContinuesValidly())
                    return;
                at++;
            }
        }

        private bool ContinuesValidly()
        {
            long position = file.Position;
            int first = file.ReadByte();
            if (first < 0)
            {
                _end = true;
                return true;
            }

            if (first == 0x1f && file.ReadByte() == 0x8b)
            {
                file.Position = position;
                return true;
            }

            if (first != 0)
                return false;

            int b;
            do
                b = file.ReadByte();
            while (b == 0);
            _end = b < 0;
            return _end;
        }

        protected override void Dispose(bool disposing)
        {
            if (disposing)
            {
                _member?.Dispose();
                file.Dispose();
            }

            base.Dispose(disposing);
        }

        public override bool CanRead => true;
        public override bool CanSeek => false;
        public override bool CanWrite => false;
        public override long Length => throw new NotSupportedException();
        public override long Position
        {
            get => throw new NotSupportedException();
            set => throw new NotSupportedException();
        }

        public override void Flush() { }
        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long value) => throw new NotSupportedException();
        public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    }
}
