using System.Buffers.Binary;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// Gives a finished container its RMQ section (work package S3.4, ADR-006 O-S3-4 (b)): the pyramid of the LCP array (the optional section kind 9, about 0.13 bytes per symbol) from which a reader serves <c>Parent</c>, <c>Lcp</c>, <c>Lca</c>,
/// the suffix link and the matching statistics straight from the mapped file, with nothing on the heap. <see cref="EsaBuildOptions.IncludeRmq"/> cannot be combined with <see cref="EsaBuildOptions.Resume"/> (a resumable build does not
/// record the section), so a container that was built resumable, as the builds of 10^9 symbols and more are, has none; this writer is the way to give it one without a second build. The section is the same bytes that the builder writes with
/// <c>IncludeRmq</c> (the same levels, the same fanout of 32, the same CRC-32C, the same table entry, last in the file), and the container is read as before by every reader of format 1.0 and 1.1, which finds an optional section by its kind.
/// <para><b>Memory (gate A1, RssAnon at most 320 MB at every n):</b> the LCP section is read in blocks of 1 Mi entries and level 0 of the pyramid is written to the file as it is produced; only the upper levels stay in memory
/// (1/1,024 of an entry per symbol of the text: 12 MB at 3 x 10^9 symbols), so no array of the size of the text, or of a fraction of it that grows past that, is held.</para>
/// <para><b>Safety:</b> the section is appended after the last section and forced to storage first; then the header page (4,096 bytes: the new section entry, the new file size, the new header CRC-32C) is rewritten in one write and forced
/// to storage. A copy of the old header page is kept beside the container (<c>&lt;path&gt;.header.bak</c>) from before that write until after it. A call that fails or is cancelled before the header write truncates the file to its old
/// size, and one that a crash interrupted is repaired by the next call (data past the file size of the header are cut off; a header page that does not parse while the copy exists is put back from the copy, but only when the copy describes
/// THIS file: every section that it lists is there and has the CRC-32C that it records, one pass over the file in that case only; a copy left beside another container is refused and nothing is changed). The container must not be open
/// anywhere while the call runs (the file is opened without sharing).</para>
/// </summary>
public static class EsaRmqWriter
{
    private const int ReadBlockEntries = 1 << 20;
    private const int WriteBlockEntries = 1 << 18;
    private const int Fanout = SesaFormat.RmqFanout;

    /// <summary>
    /// Appends the RMQ section to the container at <paramref name="path"/> and updates its header. Does nothing and returns 0 when the container already has the section or has a single LCP entry (the empty text).
    /// </summary>
    /// <param name="path">The container (a file made by <see cref="EsaIndexBuilder"/>), not open anywhere.</param>
    /// <param name="fsync">True (the default): the data and then the header are forced to storage, so that a power failure leaves the old container or the new one; false is for scratch containers that nobody needs after a crash.</param>
    /// <param name="cancellation">Checked once per block of 1 Mi LCP entries; a cancelled call leaves the container as it was.</param>
    /// <returns>The bytes of the section that were written (0 when nothing was done).</returns>
    /// <exception cref="ArgumentException"><paramref name="path"/> is null or empty.</exception>
    /// <exception cref="FileNotFoundException">There is no file at <paramref name="path"/>.</exception>
    /// <exception cref="IOException">The file is open elsewhere, or cannot be written.</exception>
    /// <exception cref="InvalidDataException">The file is not a container, or is damaged where the writer reads it (the header, the LCP section, its overflow list).</exception>
    /// <exception cref="NotSupportedException">The container has 5-byte positions or a 64-bit LCP array (the builder has no RMQ writer for them either), or its table has no room for another section.</exception>
    /// <exception cref="OperationCanceledException">The call was cancelled.</exception>
    public static long AddRmqSection(string path, bool fsync = true, CancellationToken cancellation = default)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        if (!File.Exists(path)) throw new FileNotFoundException("the container does not exist", path);
        using SafeFileHandle file = File.OpenHandle(path, FileMode.Open, FileAccess.ReadWrite, FileShare.None);
        string backup = path + ".header.bak";
        long length = RandomAccess.GetLength(file);
        if (length < SesaFormat.PageBytes) throw new InvalidDataException($"truncated: the file has {length} bytes, shorter than the header page of {SesaFormat.PageBytes}");
        var page = new byte[SesaFormat.PageBytes];
        ReadExactly(file, page, 0);
        (SesaHeader, List<SesaSection>)? parsed = TryParse(page, out string? why);
        if (File.Exists(backup))
        {
            if (parsed is null)
            {
                parsed = Restore(file, backup, page, fsync) ?? throw new InvalidDataException(why + " (and the copy of the old page, <path>.header.bak, is not a header page of this file that this writer reproduces: it is left as it is)");
            }

            File.Delete(backup);
            length = RandomAccess.GetLength(file);
        }

        if (parsed is null) throw new InvalidDataException(why);
        (SesaHeader header, List<SesaSection> sections) = parsed.Value;
        CheckLayout(sections, header.FileSize);
        if (length > header.FileSize)
        {
            RandomAccess.SetLength(file, header.FileSize);
            length = header.FileSize;
        }

        if (length < header.FileSize) throw new InvalidDataException($"FILE_SIZE is {header.FileSize} but the file has {length} bytes");
        if (sections.Exists(s => s.Kind == SesaFormat.KindRmq)) return 0;
        if (header.PosWidth != 4) throw new NotSupportedException($"the container has {header.PosWidth}-byte positions: the RMQ section is written for 4-byte positions only (the builder has no writer for the others either: owner decision O2 of ADR-005)");
        if (sections.Count >= SesaFormat.MaxSections) throw new NotSupportedException($"the header page holds {SesaFormat.MaxSections} sections and the container has {sections.Count}: there is no room for the RMQ section");
        SesaSection lcp = sections.Find(s => s.Kind == SesaFormat.KindLcp) ?? throw new InvalidDataException("the container has no LCP section");
        long rows = header.TextLength + 1;
        if (lcp.Count != rows) throw new InvalidDataException($"the LCP section has {lcp.Count} entries, the text has {header.TextLength} symbols: the file is damaged");
        if (RmqWriter.CountFor(rows) == 0) return 0;
        LcpKind kind = lcp.Codec switch
        {
            1 => LcpKind.U8,
            2 => LcpKind.U16,
            3 => LcpKind.U32,
            4 => throw new NotSupportedException("the container has a 64-bit LCP array: the RMQ section has no writer for it (the builder has none either)"),
            _ => throw new InvalidDataException($"the LCP codec is {lcp.Codec}: 1, 2, 3 or 4"),
        };
        int width = kind switch { LcpKind.U8 => 1, LcpKind.U16 => 2, _ => 4 };
        if (lcp.ElemWidth != width || lcp.Length != lcp.Count * width) throw new InvalidDataException($"the LCP entry has ELEM_WIDTH {lcp.ElemWidth} and LENGTH {lcp.Length} for {lcp.Count} entries of codec {lcp.Codec}");
        SesaSection? overflow = sections.Find(s => s.Kind == SesaFormat.KindLcpOverflow);
        long sectionLength = RmqWriter.LengthFor(rows);
        long offset = SesaFormat.AlignedOffset(header.FileSize, sectionLength);
        uint crc;
        try
        {
            WriteZeros(file, header.FileSize, offset - header.FileSize);
            crc = WriteLevels(file, kind, lcp, rows, overflow, offset, cancellation);
            if (fsync) RandomAccess.FlushToDisk(file);
        }
        catch
        {
            Rollback(file, header.FileSize);
            throw;
        }

        SesaSection added = new(SesaFormat.KindRmq, SesaFormat.FlagHasCrc, offset, sectionLength, sectionLength / 4, 4, 1, Fanout, 0, crc);
        byte[] newPage = SesaFormat.EncodeHeaderPage(header with { FileSize = offset + sectionLength }, [.. sections, added], withMagic: true);
        WriteBackup(backup, page, fsync);
        RandomAccess.Write(file, newPage, 0);
        if (fsync) RandomAccess.FlushToDisk(file);
        File.Delete(backup);
        return sectionLength;
    }

    internal static void Rollback(SafeFileHandle file, long size)
    {
        try
        {
            RandomAccess.SetLength(file, size);
        }
        catch (IOException)
        {
            // the next call cuts the data past FILE_SIZE off, as it does after a crash
        }
    }

    internal static void WriteBackup(string backup, byte[] page, bool fsync)
    {
        using var stream = new FileStream(backup, FileMode.Create, FileAccess.Write, FileShare.None);
        stream.Write(page);
        stream.Flush(fsync);
    }

    /// <summary>The header page that a crash left unreadable in the write of the page is put back from its copy (the data that the interrupted call appended are cut off by the caller); null when the copy is not a page either, or when it does not
    /// describe this file (<see cref="SectionsMatch"/>).</summary>
    internal static (SesaHeader, List<SesaSection>)? Restore(SafeFileHandle file, string backup, byte[] page, bool fsync)
    {
        byte[] old = File.ReadAllBytes(backup);
        if (old.Length != SesaFormat.PageBytes) return null;
        if (TryParse(old, out _) is not { } parsed) return null;
        if (!SectionsMatch(file, parsed.Item2)) return null;
        RandomAccess.Write(file, old, 0);
        if (fsync) RandomAccess.FlushToDisk(file);
        old.CopyTo(page, 0);
        return parsed;
    }

    /// <summary>Whether every section of the table lies in the file and has the CRC-32C that the table records: what tells that the copy of an old page belongs to this file and not to a container that was at the same path before (putting such a
    /// page back would describe this file by another one's sections and cut it to the other's size).</summary>
    private static bool SectionsMatch(SafeFileHandle file, List<SesaSection> sections)
    {
        long length = RandomAccess.GetLength(file);
        var buffer = new byte[1 << 20];
        foreach (SesaSection s in sections)
        {
            if ((s.Flags & SesaFormat.FlagHasCrc) == 0 || s.Offset < SesaFormat.PageBytes || s.Length < 0 || s.Offset > length - s.Length) return false;
            uint crc = 0;
            for (long done = 0; done < s.Length;)
            {
                int take = (int)Math.Min(buffer.Length, s.Length - done);
                ReadExactly(file, buffer.AsSpan(0, take), s.Offset + done);
                crc = Crc32C.Append(crc, buffer.AsSpan(0, take));
                done += take;
            }

            if (crc != s.Crc) return false;
        }

        return true;
    }

    internal static void ReadExactly(SafeFileHandle file, Span<byte> buffer, long offset)
    {
        int done = 0;
        while (done < buffer.Length)
        {
            int n = RandomAccess.Read(file, buffer[done..], offset + done);
            if (n <= 0) throw new InvalidDataException($"the file ends at {offset + done}: it is truncated");
            done += n;
        }
    }

    internal static void WriteZeros(SafeFileHandle file, long from, long count)
    {
        if (count <= 0) return;
        RandomAccess.Write(file, new byte[count], from);
    }

    /// <summary>
    /// The header and the table of a header page, or null (with the reason) when the page is not one that this writer reproduces byte for byte: the magic, the version, the table and the CRC-32C as the reader validates them, then the page encoded again
    /// from what was read must be the page itself (so that no field that the writer does not know is lost by the rewrite).
    /// </summary>
    internal static (SesaHeader, List<SesaSection>)? TryParse(byte[] page, out string? why)
    {
        ReadOnlySpan<byte> p = page;
        why = null;
        if (!p[..8].SequenceEqual(SesaFormat.Magic))
        {
            why = "not a SESA container: the magic bytes differ (the first page of a container whose header write a crash interrupted is put back from <path>.header.bak when that copy exists)";
            return null;
        }

        int major = BinaryPrimitives.ReadUInt16LittleEndian(p[8..]);
        if (major != SesaFormat.VersionMajor)
        {
            why = $"the container has format version {major}: this writer reads major version {SesaFormat.VersionMajor}";
            return null;
        }

        int count = BinaryPrimitives.ReadInt32LittleEndian(p[48..]);
        if (BinaryPrimitives.ReadInt64LittleEndian(p[40..]) != SesaFormat.HeaderBytes || BinaryPrimitives.ReadInt32LittleEndian(p[52..]) != SesaFormat.EntryBytes || count is < 1 or > SesaFormat.MaxSections)
        {
            why = "the section table of the header page is not of the format: the file is damaged";
            return null;
        }

        uint stored = BinaryPrimitives.ReadUInt32LittleEndian(p[SesaFormat.CrcOffset..]);
        uint crc = Crc32C.Append(Crc32C.Append(0, p[..SesaFormat.CrcOffset]), p.Slice(SesaFormat.HeaderBytes, SesaFormat.EntryBytes * count));
        if (crc != stored)
        {
            why = $"the header CRC-32C is {stored:X8}, the header page and the section table have {crc:X8}: the file is damaged";
            return null;
        }

        var header = new SesaHeader
        {
            TextLength = BinaryPrimitives.ReadInt64LittleEndian(p[16..]),
            NodeCount = BinaryPrimitives.ReadInt64LittleEndian(p[24..]),
            FileSize = BinaryPrimitives.ReadInt64LittleEndian(p[32..]),
            LrsDepth = BinaryPrimitives.ReadInt64LittleEndian(p[56..]),
            LrsRank = BinaryPrimitives.ReadInt64LittleEndian(p[64..]),
            PosWidth = BinaryPrimitives.ReadInt32LittleEndian(p[72..]),
            Sigma = BinaryPrimitives.ReadInt32LittleEndian(p[76..]),
            TextSha256 = p.Slice(80, 32).ToArray(),
            BuildFlags = BinaryPrimitives.ReadInt64LittleEndian(p[112..]),
        };
        var sections = new List<SesaSection>(count);
        for (int i = 0; i < count; i++)
        {
            ReadOnlySpan<byte> e = p.Slice(SesaFormat.HeaderBytes + (SesaFormat.EntryBytes * i), SesaFormat.EntryBytes);
            sections.Add(new SesaSection(
                BinaryPrimitives.ReadInt32LittleEndian(e),
                BinaryPrimitives.ReadInt32LittleEndian(e[4..]),
                BinaryPrimitives.ReadInt64LittleEndian(e[8..]),
                BinaryPrimitives.ReadInt64LittleEndian(e[16..]),
                BinaryPrimitives.ReadInt64LittleEndian(e[24..]),
                BinaryPrimitives.ReadInt32LittleEndian(e[32..]),
                BinaryPrimitives.ReadInt32LittleEndian(e[36..]),
                BinaryPrimitives.ReadInt64LittleEndian(e[40..]),
                BinaryPrimitives.ReadInt64LittleEndian(e[48..]),
                BinaryPrimitives.ReadUInt32LittleEndian(e[56..])));
        }

        if (!SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).AsSpan().SequenceEqual(p))
        {
            why = "the header page is not one that this writer reproduces byte for byte (a later minor version of the format, an entry with a reserved bit set, or damage): the container is left as it is";
            return null;
        }

        return (header, sections);
    }

    /// <summary>The sections lie inside the file, after the header page, and the last one ends at the file size of the header (so that what lies past it is not described by the table).</summary>
    internal static void CheckLayout(List<SesaSection> sections, long fileSize)
    {
        long end = SesaFormat.PageBytes;
        foreach (SesaSection s in sections)
        {
            if (s.Offset < SesaFormat.PageBytes || s.Length < 0 || s.Offset > fileSize - s.Length) throw new InvalidDataException($"section {s.Kind} [{s.Offset}, {s.Offset}+{s.Length}) lies outside the file of {fileSize} bytes");
            end = Math.Max(end, s.Offset + s.Length);
        }

        if (end != fileSize) throw new InvalidDataException($"the last section ends at {end} but FILE_SIZE is {fileSize}: FILE_SIZE must be the end of the last section");
    }

    /// <summary>
    /// Streams the levels of the pyramid of the LCP section (the code of <see cref="RmqWriter.Build"/>, with level 0 written to the file as it is produced and the upper levels kept): returns the CRC-32C of the section.
    /// The levels are the block minima, <see cref="Fanout"/> entries to a block, level k + 1 the minima of the blocks of level k, until a level has one entry.
    /// </summary>
    private static uint WriteLevels(SafeFileHandle file, LcpKind kind, SesaSection lcp, long rows, SesaSection? overflow, long offset, CancellationToken cancellation)
    {
        int width = kind switch { LcpKind.U8 => 1, LcpKind.U16 => 2, _ => 4 };
        uint escape = kind switch { LcpKind.U8 => byte.MaxValue, LcpKind.U16 => ushort.MaxValue, _ => uint.MaxValue };
        var sizes = new List<long>();
        for (long size = rows; size > 1;)
        {
            size = (size + Fanout - 1) / Fanout;
            sizes.Add(size);
        }

        var upper = new List<uint>[sizes.Count];
        for (int i = 1; i < upper.Length; i++) upper[i] = new List<uint>((int)Math.Min(sizes[i], 1 << 20));
        var accMin = new uint[sizes.Count];
        var accCount = new int[sizes.Count];
        Array.Fill(accMin, uint.MaxValue);
        var output = new byte[4 * WriteBlockEntries];
        int outputUsed = 0;
        long written = 0;
        uint crc = 0;

        void FlushOutput()
        {
            if (outputUsed == 0) return;
            RandomAccess.Write(file, output.AsSpan(0, outputUsed), offset + written);
            crc = Crc32C.Append(crc, output.AsSpan(0, outputUsed));
            written += outputUsed;
            outputUsed = 0;
        }

        // feeds a value of level k (0 = the blocks of the LCP array) to its level and to the accumulator of the level above it
        void Push(int k, uint value)
        {
            if (k == 0)
            {
                BinaryPrimitives.WriteUInt32LittleEndian(output.AsSpan(outputUsed), value);
                outputUsed += 4;
                if (outputUsed == output.Length) FlushOutput();
            }
            else
            {
                upper[k].Add(value);
            }

            if (k + 1 >= sizes.Count) return;
            if (value < accMin[k]) accMin[k] = value;
            if (++accCount[k] == Fanout)
            {
                uint m = accMin[k];
                accMin[k] = uint.MaxValue;
                accCount[k] = 0;
                Push(k + 1, m);
            }
        }

        int entries = (int)Math.Min(rows, (long)ReadBlockEntries / Fanout * Fanout);
        var buffer = new byte[entries * width];
        var pairs = new OverflowPairs(file, overflow?.Offset ?? 0, kind == LcpKind.U32 ? 0 : overflow?.Count ?? 0);
        uint min = uint.MaxValue;
        for (long first = 0; first < rows; first += entries)
        {
            cancellation.ThrowIfCancellationRequested();
            int take = (int)Math.Min(entries, rows - first);
            ReadExactly(file, buffer.AsSpan(0, take * width), lcp.Offset + (first * width));
            for (int i = 0; i < take; i++)
            {
                uint v = width switch
                {
                    1 => buffer[i],
                    2 => BinaryPrimitives.ReadUInt16LittleEndian(buffer.AsSpan(2 * i)),
                    _ => BinaryPrimitives.ReadUInt32LittleEndian(buffer.AsSpan(4 * i)),
                };
                if (kind != LcpKind.U32 && v == escape) v = pairs.ValueAt(first + i);
                if (v < min) min = v;
                if (((first + i + 1) % Fanout) == 0 || first + i + 1 == rows)
                {
                    Push(0, min);
                    min = uint.MaxValue;
                }
            }
        }

        if (pairs.Remaining != 0) throw new InvalidDataException("the overflow list of the LCP section does not match the escapes of its base array");
        // the partial groups that the end of a level leaves, from the lowest level up (a push can complete the group of the level above)
        for (int k = 0; k + 1 < sizes.Count; k++)
        {
            if (accCount[k] == 0) continue;
            uint m = accMin[k];
            accMin[k] = uint.MaxValue;
            accCount[k] = 0;
            Push(k + 1, m);
        }

        FlushOutput();
        for (int k = 1; k < upper.Length; k++)
        {
            if (upper[k].Count != sizes[k]) throw new InvalidDataException($"the pyramid has {upper[k].Count} entries at level {k}, expected {sizes[k]}");
            byte[] bytes = new byte[4 * upper[k].Count];
            for (int i = 0; i < upper[k].Count; i++) BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan(4 * i), upper[k][i]);
            RandomAccess.Write(file, bytes, offset + written);
            crc = Crc32C.Append(crc, bytes);
            written += bytes.Length;
        }

        if (written != 4 * RmqWriter.CountFor(rows)) throw new InvalidDataException($"the pyramid has {written / 4} entries, expected {RmqWriter.CountFor(rows)}");
        return crc;
    }

    /// <summary>The overflow pairs <c>(rank, value)</c> of the LCP section in rank order, read in blocks; <see cref="ValueAt"/> must be asked for ascending ranks.</summary>
    private sealed class OverflowPairs
    {
        private const int PairsPerBlock = 1 << 16;
        private readonly SafeFileHandle _file;
        private readonly long _offset;
        private readonly long _count;
        private readonly byte[] _block = new byte[8 * PairsPerBlock];
        private long _loaded;
        private int _have;
        private int _at;

        internal OverflowPairs(SafeFileHandle file, long offset, long count)
        {
            _file = file;
            _offset = offset;
            _count = count;
        }

        internal long Remaining => _count - (_loaded - _have + _at);

        internal uint ValueAt(long rank)
        {
            if (_at == _have) Refill();
            if (_at == _have) throw new InvalidDataException($"the overflow list ends before the escape at rank {rank}");
            uint r = BinaryPrimitives.ReadUInt32LittleEndian(_block.AsSpan(8 * _at));
            if (r != rank) throw new InvalidDataException($"the escape at rank {rank} has no pair in the overflow list (the next pair is for rank {r})");
            uint v = BinaryPrimitives.ReadUInt32LittleEndian(_block.AsSpan((8 * _at) + 4));
            _at++;
            return v;
        }

        private void Refill()
        {
            int take = (int)Math.Min(PairsPerBlock, _count - _loaded);
            if (take <= 0) return;
            ReadExactly(_file, _block.AsSpan(0, 8 * take), _offset + (8 * _loaded));
            _loaded += take;
            _have = take;
            _at = 0;
        }
    }
}
