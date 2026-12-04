#pragma warning disable S2325, S3881, S1694, S3453 // work package S2.11: the stubs of the first commit; removed with the implementation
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

    /// <summary>The bytes of the spool (a stream input), 0 for an input that is read in place.</summary>
    internal virtual long SpoolBytes => 0;

    /// <summary>False for an input that cannot be read again after a failure (a stream): a resumable build refuses it.</summary>
    internal virtual bool Rereadable => true;

    /// <summary>The text is packed: what only the passes needed (the spool) is not needed any more and is deleted.</summary>
    internal virtual void ReleaseInput()
    {
    }

    /// <summary>Removes everything the input made on disk.</summary>
    public virtual void Dispose()
    {
    }
}

/// <summary>The text of today's builder: a file of bytes, one letter per byte.</summary>
internal sealed class TextFileSource(string path) : PackedSource
{
    internal override PackedTextInfo Scan(PackedTextWriterOptions options) => PackedTextWriter.Scan(path, options);

    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options) => PackedTextWriter.Pack(path, info, target, options);
}

/// <summary>The implementation of <see cref="IIndexInput"/>: the builder accepts no other.</summary>
internal abstract class IndexInputBase : IIndexInput
{
    /// <inheritdoc/>
    public abstract string Description { get; }

    /// <summary>The input as a source of PH0. Does no I/O; refuses an input that the build cannot read (a stream without a work directory).</summary>
    /// <exception cref="ArgumentException">The input cannot be read by this build.</exception>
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

    internal override PackedSource Open(IngestContext context) => throw new NotImplementedException();
}

/// <summary><see cref="IIndexInput.FromStream(Stream)"/> and <see cref="IIndexInput.FromStream(Stream, FastaOptions)"/>: <paramref name="options"/> is null for plain text.</summary>
internal sealed class StreamInput(Stream stream, FastaOptions? options) : IndexInputBase
{
    internal Stream Stream => stream;

    internal FastaOptions? Options => options;

    public override string Description => options is null ? "stream of plain text" : "stream of FASTA";

    internal override PackedSource Open(IngestContext context) => throw new NotImplementedException();
}

/// <summary><see cref="IIndexInput.FromMemory"/>.</summary>
internal sealed class MemoryInput(ReadOnlyMemory<byte> bytes) : IndexInputBase
{
    internal ReadOnlyMemory<byte> Bytes => bytes;

    public override string Description => $"{bytes.Length} bytes in memory";

    internal override PackedSource Open(IngestContext context) => throw new NotImplementedException();
}
