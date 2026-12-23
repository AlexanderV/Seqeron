using System.Buffers.Binary;
using System.IO.Compression;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Opens a text input of <c>bedToBigBed</c> (BED, chrom.sizes) as kent <c>lineFileOpen</c> does: a file named
/// <c>*.gz</c> or <c>*.zip</c> is decompressed, any other is read as it is. gzip is read as <c>gzip -dc</c> reads it
/// (concatenated members, zero padding; a truncated file or trailing data is an error); a zip archive must hold one
/// entry. <c>*.Z</c> and <c>*.bz2</c>, which kent hands to <c>gzip -dc</c> and <c>bzip2 -dc</c>, have no decoder in
/// .NET and are rejected.
/// </summary>
internal static class CompressedTextInput
{
    public static Stream Open(string filePath)
    {
        if (filePath.EndsWith(".gz", StringComparison.Ordinal))
            return new GzipMembersStream(File.OpenRead(filePath));
        if (filePath.EndsWith(".zip", StringComparison.Ordinal))
            return OpenZip(filePath);
        if (filePath.EndsWith(".bz2", StringComparison.Ordinal) || filePath.EndsWith(".Z", StringComparison.Ordinal))
            throw new InvalidDataException(
                $"'{filePath}': bzip2 and compress (.Z) input cannot be decompressed by .NET; decompress it first.");
        return File.OpenRead(filePath);
    }

    private static MemoryStream OpenZip(string filePath)
    {
        using var archive = ZipFile.OpenRead(filePath);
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
    private sealed class GzipMembersStream(FileStream file) : Stream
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
            if ((flags & 4) != 0) // FEXTRA
                file.Position += Byte() | Byte() << 8;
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
            var tail = new byte[Math.Min(file.Length, file.Position + 8) - from];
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
