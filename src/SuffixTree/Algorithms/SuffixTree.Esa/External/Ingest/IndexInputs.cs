using System.Security.Cryptography;

namespace SuffixTree.Esa.External;

/// <summary>What an input needs to know about the build that reads it.</summary>
/// <param name="Directory">Where the scratch of the ingest (the spool of a stream, the record table) is made: a subdirectory of its own, removed when the build ends.</param>
/// <param name="HasWorkDirectory">The caller named a work directory (<see cref="SesaBuildOptions.WorkDirectory"/>); a stream input needs one.</param>
/// <param name="Counters">The counters of the build: the scratch of the ingest is on their account.</param>
internal sealed record IngestContext(string Directory, bool HasWorkDirectory, IoCounters? Counters);

/// <summary>
/// An input as PH0 reads it (work package S2.11): pass 1 (<see cref="Scan"/>) validates, counts the letters and collects the record table; pass 2 (<see cref="Pack"/>) writes the packed text. What the two passes produce is what the text path
/// produces from the cleaned text. Disposing it removes everything that it made on disk.
/// </summary>
internal abstract class PackedSource : IDisposable
{
    /// <summary>Pass 1: the length, the alphabet, the counts, the width and the SHA-256 of the cleaned letters.</summary>
    internal abstract PackedTextInfo Scan(PackedTextWriterOptions options);

    /// <summary>Pass 2: packs the cleaned letters into <paramref name="target"/>.</summary>
    internal abstract void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options);

    /// <summary>The record table made by <see cref="Scan"/>, or null (the input has no records, or none were asked for).</summary>
    internal virtual DocMapTable? Table => null;

    /// <summary>The collection that pass 1 made of a FASTA input with <see cref="FastaOptions.Separator"/> (work package S3.6: the letter and the number of documents), or null (no separator, or no record).</summary>
    internal virtual CollectionInfo? Collection => null;

    /// <summary>Which file pass 1 read (work package S2.17: a FASTA file scanned with <see cref="PackedTextWriterOptions.RecordInput"/>), or null.</summary>
    internal virtual SesaInputBinding? Identity => null;

    /// <summary>The bytes of the spool (a stream input), 0 for an input that is read in place.</summary>
    internal virtual long SpoolBytes => 0;

    /// <summary>The text is packed and the record table is written: what only the passes needed (the spool, the scratch of the table) is not needed any more and is deleted.</summary>
    internal virtual void ReleaseInput()
    {
    }

    /// <summary>Removes everything the input made on disk.</summary>
    public void Dispose()
    {
        Dispose(true);
        GC.SuppressFinalize(this);
    }

    /// <summary>Releases what the input made on disk (the spool, the scratch of the record table, the directory of the ingest).</summary>
    /// <param name="disposing">True when called by <see cref="Dispose()"/>.</param>
    protected virtual void Dispose(bool disposing)
    {
        if (!disposing) return;
        ReleaseInput();
        RemoveDirectory();
    }

    /// <summary>Removes the directory of the ingest, if the input made one.</summary>
    protected virtual void RemoveDirectory()
    {
    }

    /// <summary>A directory of the ingest that an earlier build left behind (it was killed) is not this build's: it is removed before it is made again.</summary>
    protected static void ClearStale(string directory)
    {
        if (Directory.Exists(directory)) Directory.Delete(directory, true);
    }

    /// <summary>Deletes a directory of the ingest and what is in it; a failure is the build's to report, not this cleanup's.</summary>
    protected static void DeleteDirectoryQuietly(string directory)
    {
        try
        {
            if (Directory.Exists(directory)) Directory.Delete(directory, true);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // what is left is reported by the files that are left
        }
    }
}

/// <summary>The text of today's builder: a file of bytes, one letter per byte.</summary>
internal sealed class TextFileSource(string path) : PackedSource
{
    internal override PackedTextInfo Scan(PackedTextWriterOptions options) => PackedTextWriter.Scan(path, options);

    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options) => PackedTextWriter.Pack(path, info, target, options);
}

/// <summary>The sink of pass 1 over FASTA: the letters go to the statistics, the records to the table.</summary>
internal sealed class ScanSink(LetterStats stats, DocMapTable? table) : IFastaSink
{
    public void Letters(ReadOnlySpan<byte> letters) => stats.Add(letters);

    public void Record(ReadOnlySpan<byte> name, long start) => table?.Add(name, start);
}

/// <summary>The sink of pass 2 over FASTA: the letters are packed; the records are not looked at (pass 1 made the table).</summary>
internal sealed class PackSink(BlockPacker packer) : IFastaSink
{
    public void Letters(ReadOnlySpan<byte> letters) => packer.Add(letters);

    public void Record(ReadOnlySpan<byte> name, long start)
    {
    }
}

/// <summary>A FASTA file: two passes over it through the reader, no copy of it on disk.</summary>
internal sealed class FastaFileSource(string path, FastaOptions fasta, IngestContext context) : PackedSource
{
    private DocMapTable? _table;
    private SesaInputBinding? _identity;
    private CollectionInfo? _collection;

    internal override DocMapTable? Table => _table;

    internal override CollectionInfo? Collection => _collection;

    internal override SesaInputBinding? Identity => _identity;

    internal override PackedTextInfo Scan(PackedTextWriterOptions options)
    {
        PackedTextWriter.CheckOptions(options);
        using var input = new CountedFile(path, FileMode.Open, FileAccess.Read, options.Counters);
        long length = input.Length;
        using var stats = new LetterStats(options.MaxSymbols);
        using IncrementalHash? raw = options.RecordInput ? IncrementalHash.CreateHash(HashAlgorithmName.SHA256) : null; // S2.17: the SHA-256 of the bytes of the file that this pass reads, in the loop that reads them (no second read)
        _identity = null;
        _table?.Dispose();
        _table = null;
        _collection = null;
        DocMapTable? table = null;
        try
        {
            if (fasta.RecordTable)
            {
                ClearStale(context.Directory);
                table = new DocMapTable(context.Directory, options.Counters ?? context.Counters);
            }
            var reader = new FastaReader(fasta, new ScanSink(stats, table));
            var block = new byte[options.BlockSymbols];
            for (long at = 0; at < length;)
            {
                options.Cancellation.ThrowIfCancellationRequested();
                options.Progress?.Invoke(at, length);
                int take = (int)Math.Min(block.Length, length - at);
                input.ReadExactAt(block.AsSpan(0, take), at);
                raw?.AppendData(block.AsSpan(0, take));
                at += take;
                if (!reader.Feed(block.AsSpan(0, take))) break;
            }
            reader.Finish();
            if (raw is not null) _identity = new SesaInputBinding(SesaInputBinding.FastaKind, length, Convert.ToHexStringLower(raw.GetHashAndReset()), SesaInputBinding.IngestOf(fasta));
            PackedTextInfo info = stats.Info(options.MinBits);
            if (table is not null && reader.Records > 0)
            {
                table.Complete(info.N);
                _table = table;
                table = null;
                if (fasta.Separator is { } separator) _collection = new CollectionInfo(separator, reader.Records);
            }
            return info;
        }
        finally
        {
            table?.Dispose();
        }
    }

    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options)
    {
        PackedTextWriter.CheckOptions(options);
        var packer = new BlockPacker(info, target, options.BlockSymbols);
        using var input = new CountedFile(path, FileMode.Open, FileAccess.Read, options.Counters);
        long length = input.Length;
        var reader = new FastaReader(fasta, new PackSink(packer), collectNames: false);
        var block = new byte[options.BlockSymbols];
        for (long at = 0; at < length;)
        {
            options.Cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(at, length);
            int take = (int)Math.Min(block.Length, length - at);
            input.ReadExactAt(block.AsSpan(0, take), at);
            at += take;
            if (!reader.Feed(block.AsSpan(0, take))) break;
        }
        reader.Finish();
        if (reader.Letters != info.N) throw new InvalidOperationException($"the input has {reader.Letters} letters, {info.N} were scanned: the input changed between the two passes");
        packer.Complete();
    }

    internal override void ReleaseInput()
    {
        _table?.Dispose();
    }

    protected override void Dispose(bool disposing)
    {
        if (disposing) _table?.Dispose();
        base.Dispose(disposing);
    }

    protected override void RemoveDirectory() => DeleteDirectoryQuietly(context.Directory);
}

/// <summary>
/// A stream: it is read once, into a clean byte file in the work directory (the spool: the cleaned letters of a FASTA, the bytes of a plain stream), which pass 2 then reads as a text file. The spool is on the account of the scratch ledger and is deleted as soon as the text is
/// packed, and at the latest when the build ends, whatever way it ends.
/// </summary>
internal sealed class StreamSource(Stream stream, FastaOptions? fasta, IngestContext context) : PackedSource
{
    private string? _spoolPath;
    private long _spoolBytes;
    private IoCounters? _counters;
    private DocMapTable? _table;
    private CollectionInfo? _collection;
    private bool _spoolReleased;

    internal override DocMapTable? Table => _table;

    internal override CollectionInfo? Collection => _collection;

    internal override long SpoolBytes => _spoolBytes;

    internal override PackedTextInfo Scan(PackedTextWriterOptions options)
    {
        PackedTextWriter.CheckOptions(options);
        ClearStale(context.Directory);
        Directory.CreateDirectory(context.Directory);
        _counters = options.Counters ?? context.Counters;
        _spoolPath = Path.Combine(context.Directory, "spool.bin");
        using var stats = new LetterStats(options.MaxSymbols);
        DocMapTable? table = null;
        try
        {
            if (fasta is { RecordTable: true }) table = new DocMapTable(context.Directory, _counters);
            using var spool = new CountedFile(_spoolPath, FileMode.CreateNew, FileAccess.ReadWrite, options.Counters);
            var sink = new SpoolSink(this, stats, table, spool);
            var block = new byte[options.BlockSymbols];
            long records = 0;
            long size = stream.CanSeek ? Math.Max(0, stream.Length - stream.Position) : 0;
            long taken = 0;
            if (fasta is null)
            {
                for (int got = stream.ReadAtLeast(block, block.Length, throwOnEndOfStream: false); got > 0; got = stream.ReadAtLeast(block, block.Length, throwOnEndOfStream: false))
                {
                    options.Cancellation.ThrowIfCancellationRequested();
                    taken += got;
                    options.Progress?.Invoke(taken, size);
                    sink.Letters(block.AsSpan(0, got));
                }
            }
            else
            {
                var reader = new FastaReader(fasta, sink);
                for (int got = stream.ReadAtLeast(block, block.Length, throwOnEndOfStream: false); got > 0; got = stream.ReadAtLeast(block, block.Length, throwOnEndOfStream: false))
                {
                    options.Cancellation.ThrowIfCancellationRequested();
                    taken += got;
                    options.Progress?.Invoke(taken, size);
                    if (!reader.Feed(block.AsSpan(0, got))) break;
                }
                reader.Finish();
                records = reader.Records;
            }
            PackedTextInfo info = stats.Info(options.MinBits);
            if (table is not null && records > 0)
            {
                table.Complete(info.N);
                _table = table;
                table = null;
                if (fasta?.Separator is { } separator) _collection = new CollectionInfo(separator, records);
            }
            return info;
        }
        finally
        {
            table?.Dispose();
        }
    }

    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options)
    {
        if (_spoolPath is null || _spoolReleased) throw new InvalidOperationException("the stream was not read: there is no spool to pack");
        PackedTextWriter.Pack(_spoolPath, info, target, options);
    }

    internal override void ReleaseInput()
    {
        _table?.Dispose();
        if (_spoolReleased) return;
        _spoolReleased = true;
        if (_spoolPath is null) return;
        try
        {
            File.Delete(_spoolPath);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // the account is settled whatever happened to the file; the directory is removed with what is in it
        }
        _counters?.RemoveScratch(_spoolBytes);
    }

    protected override void Dispose(bool disposing)
    {
        if (disposing) _table?.Dispose();
        base.Dispose(disposing);
    }

    protected override void RemoveDirectory() => DeleteDirectoryQuietly(context.Directory);

    /// <summary>Writes the letters to the spool (and the account) as well as to the statistics and the table.</summary>
    private sealed class SpoolSink(StreamSource owner, LetterStats stats, DocMapTable? table, CountedFile spool) : IFastaSink
    {
        public void Letters(ReadOnlySpan<byte> letters)
        {
            stats.Add(letters);
            spool.WriteAt(letters, owner._spoolBytes);
            owner._spoolBytes += letters.Length;
            owner._counters?.AddScratch(letters.Length);
        }

        public void Record(ReadOnlySpan<byte> name, long start) => table?.Add(name, start);
    }
}

/// <summary>Text in memory: read twice, in place, like a text file; nothing is made on disk.</summary>
internal sealed class MemorySource(ReadOnlyMemory<byte> bytes) : PackedSource
{
    internal override PackedTextInfo Scan(PackedTextWriterOptions options)
    {
        PackedTextWriter.CheckOptions(options);
        if (bytes.Length > options.MaxSymbols) throw new NotSupportedException(IndexLimits.BuilderTooLong(bytes.Length, options.MaxSymbols));
        using var stats = new LetterStats(options.MaxSymbols);
        for (int at = 0; at < bytes.Length; at += options.BlockSymbols)
        {
            options.Cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(at, bytes.Length);
            stats.Add(bytes.Span.Slice(at, Math.Min(options.BlockSymbols, bytes.Length - at)));
        }
        return stats.Info(options.MinBits);
    }

    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options)
    {
        PackedTextWriter.CheckOptions(options);
        var packer = new BlockPacker(info, target, options.BlockSymbols);
        if (bytes.Length != info.N) throw new InvalidOperationException($"the input has {bytes.Length} bytes, {info.N} were scanned: the input changed between the two passes");
        for (int at = 0; at < bytes.Length; at += options.BlockSymbols)
        {
            options.Cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(at, bytes.Length);
            packer.Add(bytes.Span.Slice(at, Math.Min(options.BlockSymbols, bytes.Length - at)));
        }
        packer.Complete();
    }
}

/// <summary>The implementation of <see cref="IIndexInput"/>: the builder accepts no other.</summary>
internal abstract class IndexInputBase : IIndexInput
{
    /// <inheritdoc/>
    public abstract string Description { get; }

    /// <inheritdoc/>
    public override string ToString() => Description;

    /// <summary>False for an input that cannot be read again after a failure (a stream): a resumable build refuses it.</summary>
    internal virtual bool Rereadable => true;

    /// <summary>Refuses, before anything is made (the builder asks before it takes a lock), an input that the build cannot read: a stream without a work directory. Does no I/O.</summary>
    /// <exception cref="ArgumentException">The input cannot be read by this build.</exception>
    internal virtual void CheckBuildable(bool hasWorkDirectory)
    {
    }

    /// <summary>
    /// The input as a source of PH0. Does no I/O. What the source makes on disk (the spool, the record table, the directory of the ingest) it makes in <see cref="PackedSource.Scan"/>, and what it removes when it is disposed of, so that the builder makes it AFTER it holds the
    /// locks of the target and of the directory of the ingest and disposes of it BEFORE it gives them up: no cleanup deletes a path that a lock guards while the lock is not held.
    /// </summary>
    /// <exception cref="ArgumentException">The input cannot be read by this build (<see cref="CheckBuildable"/>).</exception>
    internal abstract PackedSource Open(IngestContext context);
}

/// <summary><see cref="IIndexInput.FromTextFile"/>.</summary>
internal sealed class TextFileInput(string path) : IndexInputBase
{
    internal string Path => path;

    public override string Description => $"text file {path}";

    internal override PackedSource Open(IngestContext context) => new TextFileSource(path);
}

/// <summary><see cref="IIndexInput.FromFasta"/>.</summary>
internal sealed class FastaFileInput(string path, FastaOptions options) : IndexInputBase
{
    internal string Path => path;

    internal FastaOptions Options => options;

    public override string Description => $"FASTA file {path}";

    internal override PackedSource Open(IngestContext context) => new FastaFileSource(path, options, context);
}

/// <summary><see cref="IIndexInput.FromStream(Stream)"/> and <see cref="IIndexInput.FromStream(Stream, FastaOptions)"/>: <paramref name="options"/> is null for plain text.</summary>
internal sealed class StreamInput(Stream stream, FastaOptions? options) : IndexInputBase
{
    internal Stream Stream => stream;

    internal FastaOptions? Options => options;

    public override string Description => options is null ? "stream of plain text" : "stream of FASTA";

    internal override bool Rereadable => false;

    internal override void CheckBuildable(bool hasWorkDirectory)
    {
        if (!hasWorkDirectory) throw new ArgumentException("a stream input needs a work directory (SesaBuildOptions.WorkDirectory): a stream cannot be read twice, so it is read once into a clean file there, which is deleted when the build ends");
    }

    internal override PackedSource Open(IngestContext context)
    {
        CheckBuildable(context.HasWorkDirectory);
        return new StreamSource(stream, options, context);
    }
}

/// <summary><see cref="IIndexInput.FromMemory"/>.</summary>
internal sealed class MemoryInput(ReadOnlyMemory<byte> bytes) : IndexInputBase
{
    internal ReadOnlyMemory<byte> Bytes => bytes;

    public override string Description => $"{bytes.Length} bytes in memory";

    internal override PackedSource Open(IngestContext context) => new MemorySource(bytes);
}
