using System.Globalization;
using System.IO.MemoryMappedFiles;
using Microsoft.Win32.SafeHandles;

namespace SuffixTree.Esa.External;

/// <summary>The rank of a position in the mapped <c>DOCBITS</c> section.</summary>
internal readonly struct MappedRank(DocBitsView view) : IRankSource
{
    public long Rank(long position) => view.Rank(position);
}

/// <summary>
/// Gives a finished container its derived sections (work package S3.8; the writers of <see cref="EsaDerivedSections"/> and the build with the options call it). Phase A: the header page is read and, when a copy of an old page lies beside the container, repaired exactly as
/// <see cref="EsaRmqWriter.AddRmqSection"/> repairs it; the container is checked for what a section needs and the build is checked against its budget, before anything is allocated. Phase B: the container is mapped read-only (the Header level, checked access), each section is made
/// by <see cref="DerivedPasses"/> into a staging file beside the container (a writable map: file pages, not RssAnon) and the map is released. Phase C: the container is opened without sharing, the header page is read again and must be what phase A saw, the staged payloads are appended
/// in the order of their kinds with their CRC-32C, forced to storage, and the header page is rewritten in one write (the copy of the old page is kept beside the container during that write). Any failure before the header write truncates the container to its old size; the staging files
/// are removed in every case.
/// </summary>
internal static unsafe class DerivedSectionWriter
{
    private const int CopyBlock = 1 << 20;

    /// <summary>What a call wrote.</summary>
    /// <param name="Written">The bytes of the payloads that were appended (0 when every requested section was there).</param>
    /// <param name="FileSize">The size of the container after the call.</param>
    /// <param name="Sections">The section table after the call.</param>
    internal sealed record Outcome(long Written, long FileSize, IReadOnlyList<SesaSection> Sections);

    /// <summary>Adds the sections of <paramref name="kinds"/> that the container does not have.</summary>
    internal static Outcome Add(string path, CollectionSections kinds, bool fsync, long budgetBytes, CancellationToken cancellation)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(budgetBytes);
        if (!File.Exists(path)) throw new FileNotFoundException("the container does not exist", path);
        cancellation.ThrowIfCancellationRequested();
        (SesaHeader header, List<SesaSection> sections, byte[] page) = Inspect(path, fsync);
        if (header.PosWidth != 4) throw new NotSupportedException($"the container has {header.PosWidth}-byte positions: the derived sections are written for 4-byte positions only (the builder has no writer for the others either: owner decision O2 of ADR-005)");
        var missing = DerivedLayout.KindsOf(kinds).Where(k => !sections.Exists(s => s.Kind == k)).ToList();
        if (missing.Count == 0) return new Outcome(0, header.FileSize, sections);
        SesaSection collection = sections.Find(s => s.Kind == SesaFormat.KindCollection)
            ?? throw new NotSupportedException("the container is not a separated collection: it has no COLLECTION section, so its documents follow each other with nothing between them, a match could cross the border of two of them and a document start can be shared by an empty document. Rebuild it from FASTA with FastaOptions.Separator to give it derived document sections");
        if (!sections.Exists(s => s.Kind == SesaFormat.KindDocMap)) throw new InvalidDataException("the container has a COLLECTION section but no DOCMAP section: the documents cannot be mapped: the file is damaged");
        EsaDerivedSections.CheckRoom(sections.Count, missing.Count);
        long n = header.TextLength, r = collection.Count;
        CollectionSections need = missing.Aggregate(CollectionSections.None, (acc, k) => acc | DerivedLayout.FlagOf(k));
        bool bitsPresent = sections.Exists(s => s.Kind == SesaFormat.KindDocBits);
        EsaDerivedSections.CheckBuild(need, n, r, budgetBytes, bitsPresent || (need & CollectionSections.DocBits) != 0);
        var stagePaths = new Dictionary<int, string>();
        try
        {
            foreach (int kind in missing) stagePaths[kind] = path + "." + DerivedLayout.NameOf(kind).ToLowerInvariant() + ".stage";
            Stage(path, need, bitsPresent, n, r, budgetBytes, stagePaths, cancellation);
            return Append(path, header, sections, page, missing, stagePaths, r, fsync, cancellation);
        }
        finally
        {
            foreach (string stage in stagePaths.Values) DeleteQuietly(stage);
        }
    }

    /// <summary>Phase A: the header page of the container, repaired when a crash left it half written; the handle is closed before the call returns (the passes map the container themselves).</summary>
    private static (SesaHeader, List<SesaSection>, byte[]) Inspect(string path, bool fsync)
    {
        using SafeFileHandle file = File.OpenHandle(path, FileMode.Open, FileAccess.ReadWrite, FileShare.None);
        string backup = path + ".header.bak";
        long length = RandomAccess.GetLength(file);
        if (length < SesaFormat.PageBytes) throw new InvalidDataException($"truncated: the file has {length} bytes, shorter than the header page of {SesaFormat.PageBytes}");
        var page = new byte[SesaFormat.PageBytes];
        EsaRmqWriter.ReadExactly(file, page, 0);
        (SesaHeader, List<SesaSection>)? parsed = EsaRmqWriter.TryParse(page, out string? why);
        if (File.Exists(backup))
        {
            if (parsed is null)
            {
                parsed = EsaRmqWriter.Restore(file, backup, page, fsync) ?? throw new InvalidDataException(why + " (and the copy of the old page, <path>.header.bak, is not a header page of this file that this writer reproduces: it is left as it is)");
            }

            File.Delete(backup);
            length = RandomAccess.GetLength(file);
        }

        if (parsed is null) throw new InvalidDataException(why);
        (SesaHeader header, List<SesaSection> sections) = parsed.Value;
        EsaRmqWriter.CheckLayout(sections, header.FileSize);
        if (length > header.FileSize)
        {
            RandomAccess.SetLength(file, header.FileSize);
            length = header.FileSize;
        }

        if (length < header.FileSize) throw new InvalidDataException($"FILE_SIZE is {header.FileSize} but the file has {length} bytes");
        return (header, sections, page);
    }

    /// <summary>Phase B: the payloads into their staging files, <c>DOCBITS</c> first (the <c>DOCARRAY</c> pass reads the rank from it when it can).</summary>
    private static void Stage(string path, CollectionSections need, bool bitsPresent, long n, long r, long budgetBytes, Dictionary<int, string> stagePaths, CancellationToken cancellation)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        DocumentMap map = DocumentMap.Of(tree) ?? throw new InvalidDataException("the container has no DOCMAP section: the documents cannot be mapped: the file is damaged");
        if (map.Count != r || map.TextLength != n) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the record table lists {map.Count} documents over {map.TextLength} letters, the header and the COLLECTION section say {r} over {n}: the file is damaged"));
        DocBitsView? bits = bitsPresent ? DerivedViews.OpenBits(tree.File!) : null;
        using var bitsStage = (need & CollectionSections.DocBits) != 0 ? Staged.Create(stagePaths[SesaFormat.KindDocBits], DerivedLayout.BitsLength(n)) : null;
        if (bitsStage is not null)
        {
            DerivedPasses.DocBits(map, n, bitsStage.Pointer);
            bitsStage.Flush();
            bits = new DocBitsView(bitsStage.Pointer, n, r);
        }

        cancellation.ThrowIfCancellationRequested();
        if ((need & CollectionSections.DocArray) != 0)
        {
            using Staged stage = Staged.Create(stagePaths[SesaFormat.KindDocArray], DerivedLayout.ArrayLength(n, r));
            if (bits is null) DerivedPasses.DocArray(tree, map, stage.Pointer, cancellation);
            else DerivedPasses.DocArray(tree, map, new MappedRank(bits), stage.Pointer, cancellation);
            stage.Flush();
        }

        if ((need & CollectionSections.DocCount) != 0)
        {
            using Staged stage = Staged.Create(stagePaths[SesaFormat.KindDocCount], DerivedLayout.CountLength(n, r));
            DerivedPasses.DocCount(tree, map, stage.Pointer, EsaDerivedSections.FramesFor(n, r, budgetBytes), cancellation);
            stage.Flush();
        }
    }

    /// <summary>Phase C: the staged payloads are appended and the header page is rewritten.</summary>
    private static Outcome Append(string path, SesaHeader header, List<SesaSection> sections, byte[] page, List<int> missing, Dictionary<int, string> stagePaths, long r, bool fsync, CancellationToken cancellation)
    {
        using SafeFileHandle file = File.OpenHandle(path, FileMode.Open, FileAccess.ReadWrite, FileShare.None);
        var now = new byte[SesaFormat.PageBytes];
        if (RandomAccess.GetLength(file) != header.FileSize) throw new IOException($"the container {path} changed while its derived sections were made (its length is not the {header.FileSize} bytes that the call started from): nothing was written");
        EsaRmqWriter.ReadExactly(file, now, 0);
        if (!now.AsSpan().SequenceEqual(page)) throw new IOException($"the container {path} changed while its derived sections were made (its header page is not the page that the call started from): nothing was written");
        long n = header.TextLength;
        long end = header.FileSize, written = 0;
        var added = new List<SesaSection>();
        string backup = path + ".header.bak";
        try
        {
            foreach (int kind in missing.Order())
            {
                cancellation.ThrowIfCancellationRequested();
                long length = new FileInfo(stagePaths[kind]).Length;
                long offset = SesaFormat.AlignedOffset(end, length);
                EsaRmqWriter.WriteZeros(file, end, offset - end);
                uint crc = Copy(file, stagePaths[kind], offset, length, cancellation);
                added.Add(kind switch
                {
                    SesaFormat.KindDocArray => new SesaSection(kind, SesaFormat.FlagHasCrc, offset, length, n + 1, 0, DerivedLayout.Version, DerivedLayout.ArrayWidth(r), r, crc),
                    SesaFormat.KindDocCount => new SesaSection(kind, SesaFormat.FlagHasCrc, offset, length, n + 1, 0, DerivedLayout.Version, DerivedLayout.CountWidth(r), r, crc),
                    _ => new SesaSection(kind, SesaFormat.FlagHasCrc, offset, length, r, 0, DerivedLayout.Version, DerivedLayout.BlockBits, 0, crc),
                });
                end = offset + length;
                written += length;
            }

            cancellation.ThrowIfCancellationRequested();
            if (fsync) RandomAccess.FlushToDisk(file);
        }
        catch
        {
            EsaRmqWriter.Rollback(file, header.FileSize);
            throw;
        }

        SesaSection[] all = [.. sections, .. added];
        byte[] newPage = SesaFormat.EncodeHeaderPage(header with { FileSize = end }, all, withMagic: true);
        EsaRmqWriter.WriteBackup(backup, page, fsync);
        RandomAccess.Write(file, newPage, 0);
        if (fsync) RandomAccess.FlushToDisk(file);
        File.Delete(backup);
        return new Outcome(written, end, all);
    }

    /// <summary>Copies a staging file to <paramref name="offset"/> of the container and returns its CRC-32C.</summary>
    private static uint Copy(SafeFileHandle file, string stage, long offset, long length, CancellationToken cancellation)
    {
        using SafeFileHandle input = File.OpenHandle(stage, FileMode.Open, FileAccess.Read, FileShare.Read);
        var buffer = new byte[(int)Math.Min(CopyBlock, Math.Max(1, length))];
        uint crc = 0;
        for (long done = 0; done < length;)
        {
            cancellation.ThrowIfCancellationRequested();
            int take = (int)Math.Min(buffer.Length, length - done);
            EsaRmqWriter.ReadExactly(input, buffer.AsSpan(0, take), done);
            crc = Crc32C.Append(crc, buffer.AsSpan(0, take));
            RandomAccess.Write(file, buffer.AsSpan(0, take), offset + done);
            done += take;
        }

        return crc;
    }

    private static void DeleteQuietly(string path)
    {
        try
        {
            File.Delete(path);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // the failure of the call is what the caller needs; a staging file that is left is replaced by the next call
        }
    }

    /// <summary>A staging file mapped for writing: zero bytes of the length asked for, a pointer to them, and the release of both.</summary>
    private sealed class Staged : IDisposable
    {
        private readonly MemoryMappedFile _map;
        private readonly MemoryMappedViewAccessor _view;
        private readonly byte* _pointer;

        private Staged(MemoryMappedFile map, MemoryMappedViewAccessor view, byte* pointer)
        {
            _map = map;
            _view = view;
            _pointer = pointer;
        }

        internal byte* Pointer => _pointer;

        internal static Staged Create(string path, long length)
        {
            MemoryMappedFile map = MemoryMappedFile.CreateFromFile(path, FileMode.Create, null, length, MemoryMappedFileAccess.ReadWrite);
            MemoryMappedViewAccessor view = map.CreateViewAccessor(0, length, MemoryMappedFileAccess.ReadWrite);
            byte* p = null;
            view.SafeMemoryMappedViewHandle.AcquirePointer(ref p);
            return new Staged(map, view, p + view.PointerOffset);
        }

        internal void Flush() => _view.Flush();

        public void Dispose()
        {
            _view.SafeMemoryMappedViewHandle.ReleasePointer();
            _view.Dispose();
            _map.Dispose();
        }
    }
}
