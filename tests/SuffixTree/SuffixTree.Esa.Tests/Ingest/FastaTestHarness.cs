using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>A sink that keeps what the reader gives it (for small inputs).</summary>
internal sealed class RecordingSink : IFastaSink
{
    private readonly MemoryStream _text = new();
    private readonly List<(byte[] Name, long Start)> _records = [];

    internal long LetterCalls { get; private set; }

    internal long RecordCalls => _records.Count;

    public void Letters(ReadOnlySpan<byte> letters)
    {
        LetterCalls++;
        _text.Write(letters);
    }

    public void Record(ReadOnlySpan<byte> name, long start) => _records.Add((name.ToArray(), start));

    internal FastaParse Result(FastaErrorInfo? error)
    {
        byte[] text = _text.ToArray();
        var records = new List<FastaRecord>();
        for (int i = 0; i < _records.Count; i++)
        {
            long end = i + 1 < _records.Count ? _records[i + 1].Start : text.Length;
            records.Add(new FastaRecord(_records[i].Name, _records[i].Start, end - _records[i].Start));
        }
        return new FastaParse(text, records, error);
    }
}

/// <summary>A sink that only counts, for the inputs that are too big to keep.</summary>
internal sealed class CountingSink : IFastaSink
{
    internal long LetterBytes { get; private set; }

    internal long Records { get; private set; }

    internal long NameBytes { get; private set; }

    internal long LastStart { get; private set; }

    public void Letters(ReadOnlySpan<byte> letters) => LetterBytes += letters.Length;

    public void Record(ReadOnlySpan<byte> name, long start)
    {
        Records++;
        NameBytes += name.Length;
        LastStart = start;
    }
}

/// <summary>Runs <see cref="FastaReader"/> over bytes in pieces and returns what it gave, in the form of <see cref="FastaParse"/>.</summary>
internal static class FastaRun
{
    /// <summary>The input in pieces of <paramref name="piece"/> bytes (the last may be shorter); the error is the reader's first.</summary>
    internal static FastaParse Parse(byte[] file, FastaOptions options, int piece, bool collectNames = true)
    {
        var sink = new RecordingSink();
        var reader = new FastaReader(options, sink, collectNames);
        FastaErrorInfo? error = null;
        try
        {
            for (int at = 0; at < file.Length; at += piece)
            {
                if (!reader.Feed(file.AsSpan(at, Math.Min(piece, file.Length - at)))) break;
            }
            reader.Finish();
        }
        catch (InvalidDataException e)
        {
            error = FastaFailure.Of(e) ?? throw new InvalidOperationException("an InvalidDataException that is not a FASTA error: " + e.Message, e);
        }
        return sink.Result(error);
    }

    /// <summary>The input in the pieces that <paramref name="cuts"/> name (ascending offsets inside the input).</summary>
    internal static FastaParse ParseCut(byte[] file, FastaOptions options, params int[] cuts)
    {
        var sink = new RecordingSink();
        var reader = new FastaReader(options, sink);
        FastaErrorInfo? error = null;
        try
        {
            int at = 0;
            foreach (int cut in cuts.Append(file.Length))
            {
                if (cut > at && !reader.Feed(file.AsSpan(at, cut - at))) break;
                at = Math.Max(at, cut);
            }
            reader.Finish();
        }
        catch (InvalidDataException e)
        {
            error = FastaFailure.Of(e) ?? throw new InvalidOperationException("an InvalidDataException that is not a FASTA error: " + e.Message, e);
        }
        return sink.Result(error);
    }
}

/// <summary>A stream whose <c>Read</c> returns at most <c>k</c> bytes (the test (d) of the package: a pipe, a socket, a decompressor give what they have).</summary>
internal sealed class ChunkedStream(byte[] data, int chunk) : Stream
{
    private int _at;

    internal int Reads { get; private set; }

    internal int LargestRead { get; private set; }

    internal long TotalBytes { get; private set; }

    public override bool CanRead => true;

    public override bool CanSeek => false;

    public override bool CanWrite => false;

    public override long Length => throw new NotSupportedException();

    public override long Position
    {
        get => throw new NotSupportedException();
        set => throw new NotSupportedException();
    }

    public override void Flush()
    {
    }

    public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

    public override int Read(Span<byte> buffer)
    {
        Reads++;
        int take = Math.Min(Math.Min(chunk, buffer.Length), data.Length - _at);
        data.AsSpan(_at, take).CopyTo(buffer);
        _at += take;
        TotalBytes += take;
        LargestRead = Math.Max(LargestRead, take);
        return take;
    }

    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();

    public override void SetLength(long value) => throw new NotSupportedException();

    public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
}

/// <summary>A stream that gives <paramref name="good"/> bytes of <paramref name="data"/> and then fails (a connection that drops).</summary>
internal sealed class FailingStream(byte[] data, int good) : Stream
{
    private int _at;

    public override bool CanRead => true;

    public override bool CanSeek => false;

    public override bool CanWrite => false;

    public override long Length => throw new NotSupportedException();

    public override long Position
    {
        get => throw new NotSupportedException();
        set => throw new NotSupportedException();
    }

    public override void Flush()
    {
    }

    public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

    public override int Read(Span<byte> buffer)
    {
        if (_at >= good) throw new IOException("the stream dropped (injected)");
        int take = Math.Min(Math.Min(good - _at, buffer.Length), data.Length - _at);
        data.AsSpan(_at, take).CopyTo(buffer);
        _at += take;
        return take;
    }

    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();

    public override void SetLength(long value) => throw new NotSupportedException();

    public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
}
