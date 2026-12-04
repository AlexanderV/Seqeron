using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// Where the text of a container build comes from (ADR-005 section 7.2, owner decision O9). An input is made by one of the factory members of this interface and handed to a builder; the builder reads it once (a stream) or twice (a file, memory) and
/// never makes a managed string of it. The inputs of the factories are the only implementations the builder accepts. <list type="bullet">
/// <item><see cref="FromTextFile"/>: a file of bytes, one letter per byte, no header and no line break (the text of today's builder).</item>
/// <item><see cref="FromFasta"/>: a FASTA file; the text is its letters (<see cref="FastaOptions"/>), the record table is made on the way.</item>
/// <item><see cref="FromStream(Stream, FastaOptions)"/> and <see cref="FromStream(Stream)"/>: a stream (a pipe, standard input, a <see cref="System.IO.Compression.GZipStream"/>) is read once into a clean byte file in the work directory of the build, which is deleted when the build ends; a stream input needs a work directory.</item>
/// <item><see cref="FromMemory"/>: bytes in memory, one letter per byte.</item>
/// </list>
/// </summary>
public interface IIndexInput
{
    /// <summary>A short description of the input for a message or a log: its kind and, for a file, its path.</summary>
    string Description { get; }

    /// <summary>A file of bytes, one byte per letter, no header and no line break.</summary>
    /// <param name="path">The file.</param>
    /// <exception cref="ArgumentException"><paramref name="path"/> is null or empty.</exception>
    static IIndexInput FromTextFile(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        return new TextFileInput(path);
    }

    /// <summary>A FASTA file.</summary>
    /// <param name="path">The file.</param>
    /// <param name="options">How it is read; null is <see cref="FastaOptions"/> with its defaults.</param>
    /// <exception cref="ArgumentException"><paramref name="path"/> is null or empty, or an option holds a value that names no member.</exception>
    static IIndexInput FromFasta(string path, FastaOptions? options = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        options ??= new FastaOptions();
        options.Validate(nameof(options));
        return new FastaFileInput(path, options);
    }

    /// <summary>A stream of FASTA, read once (the build needs a work directory: the letters go to a clean file there).</summary>
    /// <param name="stream">A readable stream; the caller keeps its ownership (the builder does not dispose it).</param>
    /// <param name="options">How it is read.</param>
    /// <exception cref="ArgumentException">The stream is null or not readable, or an option holds a value that names no member.</exception>
    static IIndexInput FromStream(Stream stream, FastaOptions options)
    {
        ArgumentNullException.ThrowIfNull(stream);
        ArgumentNullException.ThrowIfNull(options);
        if (!stream.CanRead) throw new ArgumentException("the stream cannot be read", nameof(stream));
        options.Validate(nameof(options));
        return new StreamInput(stream, options);
    }

    /// <summary>A stream of plain text (one letter per byte, no header, no line break), read once (the build needs a work directory).</summary>
    /// <param name="stream">A readable stream; the caller keeps its ownership.</param>
    /// <exception cref="ArgumentException">The stream is null or not readable.</exception>
    static IIndexInput FromStream(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        if (!stream.CanRead) throw new ArgumentException("the stream cannot be read", nameof(stream));
        return new StreamInput(stream, null);
    }

    /// <summary>Plain text in memory (one letter per byte, no header, no line break); no work directory is needed, the bytes are read twice.</summary>
    /// <param name="bytes">The text; it must not change while a build reads it.</param>
    static IIndexInput FromMemory(ReadOnlyMemory<byte> bytes) => new MemoryInput(bytes);
}
