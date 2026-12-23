// DATA-RESOURCES-001 - test doubles for the resource-provider layer (test code, not production).
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md (section 4, "Test helper")
// Source: RFC 9110 (HTTP Semantics) 8.8.3.2, 13.1.5, 14.1.2, 14.2, 14.4, 15.3.7, 15.5.17 - https://www.rfc-editor.org/rfc/rfc9110.txt
//
// ScriptedHandler is an HttpMessageHandler that records every request (method, URI, Range, If-Range) and answers from a
// queue, a route table or a server model (RangeServerModel) that implements the RFC 9110 range rules written out in the
// oracle `server` rows. Nothing here touches the network, the wall clock or any file outside the test directory.

using System.Security.Cryptography;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Helpers;

/// <summary>One request as seen by the handler.</summary>
internal sealed record RecordedRequest(HttpMethod Method, Uri Uri, string? Range, string? IfRange);

/// <summary>How a scripted body ends once <c>cut</c> bytes were delivered.</summary>
internal enum CutMode
{
    /// <summary>The connection is reset: the read throws <see cref="IOException"/>.</summary>
    Throw,
    /// <summary>The connection closes early: the read returns 0 although more bytes were declared.</summary>
    Eof,
}

/// <summary>Thread-safe recording handler; the response comes from a function of (request, zero-based call index).</summary>
internal sealed class ScriptedHandler : HttpMessageHandler
{
    private readonly Func<HttpRequestMessage, int, HttpResponseMessage> _responder;
    private readonly List<RecordedRequest> _requests = [];
    private readonly object _gate = new();

    public ScriptedHandler(Func<HttpRequestMessage, int, HttpResponseMessage> responder) => _responder = responder;

    /// <summary>Answers call n with step n; a call beyond the script is a test failure (unexpected extra request).</summary>
    public static ScriptedHandler Sequence(params Func<HttpRequestMessage, HttpResponseMessage>[] steps) =>
        new((req, i) => i < steps.Length
            ? steps[i](req)
            : throw new InvalidOperationException($"Unexpected request #{i + 1} {req.Method} {req.RequestUri}: the script has {steps.Length} step(s)."));

    /// <summary>Answers every call with the same function.</summary>
    public static ScriptedHandler Always(Func<HttpRequestMessage, HttpResponseMessage> step) => new((req, _) => step(req));

    /// <summary>Answers by absolute path; any other path is a 404.</summary>
    public static ScriptedHandler Routes(IReadOnlyDictionary<string, Func<HttpRequestMessage, HttpResponseMessage>> byPath) =>
        new((req, _) => byPath.TryGetValue(req.RequestUri!.AbsolutePath, out var step) ? step(req) : Reply.Status(404));

    /// <summary>Answers every call with a request-independent server model.</summary>
    public static ScriptedHandler Serving(RangeServerModel model) => new((req, _) => model.Respond(req));

    public int Calls { get { lock (_gate) return _requests.Count; } }

    public IReadOnlyList<RecordedRequest> Requests { get { lock (_gate) return [.. _requests]; } }

    /// <summary>An HttpClient over this handler; 3xx answers are followed like SocketsHttpHandler does (each hop is recorded).</summary>
    public HttpClient CreateClient() => new(new RedirectFollowingHandler(this), disposeHandler: true);

    protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
    {
        int index;
        lock (_gate)
        {
            index = _requests.Count;
            _requests.Add(new RecordedRequest(request.Method, request.RequestUri!, Raw(request, "Range"), Raw(request, "If-Range")));
        }
        cancellationToken.ThrowIfCancellationRequested();
        var response = _responder(request, index);
        response.RequestMessage = request;
        return Task.FromResult(response);
    }

    internal static string? Raw(HttpRequestMessage request, string name) =>
        request.Headers.TryGetValues(name, out var values) ? string.Join(",", values) : null;
}

/// <summary>Follows 301/302/303/307/308 (max 10 hops) copying Range and If-Range, as the default .NET handler does.</summary>
internal sealed class RedirectFollowingHandler : DelegatingHandler
{
    public RedirectFollowingHandler(HttpMessageHandler inner) : base(inner) { }

    protected override async Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
    {
        var current = request;
        int hop = 0;
        while (true)
        {
            var response = await base.SendAsync(current, cancellationToken).ConfigureAwait(false);
            int code = (int)response.StatusCode;
            if (code is not (301 or 302 or 303 or 307 or 308) || response.Headers.Location is null || hop >= 10)
            {
                response.RequestMessage = current;
                return response;
            }
            var target = new Uri(current.RequestUri!, response.Headers.Location);
            response.Dispose();
            var next = new HttpRequestMessage(HttpMethod.Get, target);
            foreach (var h in current.Headers)
                if (!string.Equals(h.Key, "Authorization", StringComparison.OrdinalIgnoreCase))
                    next.Headers.TryAddWithoutValidation(h.Key, h.Value);
            current = next;
            hop++;
        }
    }
}

/// <summary>Response builders. Bodies are streamed through a non-seekable stream, so no Content-Length appears unless declared.</summary>
internal static class Reply
{
    public const string StrongEtag = "\"e45c82-65de2506a7f7e\"";

    /// <summary>200 with the whole body.</summary>
    public static HttpResponseMessage Full(byte[] body, string? etag = null, string? lastModified = null, string? acceptRanges = null,
        string contentType = "application/octet-stream", bool declareLength = true) =>
        Build(200, new ScriptedStream(body, body.Length, CutMode.Eof), declareLength ? body.Length : null, etag, lastModified, acceptRanges, contentType, null);

    /// <summary>A body that delivers only <paramref name="cut"/> bytes and then fails or ends early; the declared length stays the full length.</summary>
    public static HttpResponseMessage Truncated(byte[] body, int cut, CutMode mode, string? etag = null, string? lastModified = null,
        string? acceptRanges = "bytes", Action? atCut = null, CancellationToken observe = default, long? declaredLength = null) =>
        Build(200, new ScriptedStream(body, cut, mode, atCut, observe), declaredLength ?? body.Length, etag, lastModified, acceptRanges, "application/octet-stream", null);

    /// <summary>A body whose first read waits <paramref name="delayMs"/> ms (keeps a download in flight for the concurrency test).</summary>
    public static HttpResponseMessage Slow(byte[] body, int delayMs, string? etag = null) =>
        Build(200, new ScriptedStream(body, body.Length, CutMode.Eof, delayFirstReadMs: delayMs), body.Length, etag, null, "bytes", "application/octet-stream", null);

    /// <summary>206 with bytes [first..last] and the given (possibly wrong) Content-Range text.</summary>
    public static HttpResponseMessage Partial(byte[] body, long first, long last, string? contentRange = null, string? etag = null)
    {
        int length = checked((int)(last - first + 1));
        var slice = body.AsSpan((int)first, length).ToArray();
        return Build(206, new ScriptedStream(slice, slice.Length, CutMode.Eof), slice.Length, etag, null, "bytes", "application/octet-stream",
            contentRange ?? $"bytes {first}-{last}/{body.Length}");
    }

    /// <summary>A bodiless (or small-bodied) answer with the given status, Location and Content-Range.</summary>
    public static HttpResponseMessage Status(int status, string? contentRange = null, string? location = null, byte[]? body = null,
        string? contentType = null)
    {
        body ??= [];
        var r = Build(status, new ScriptedStream(body, body.Length, CutMode.Eof), body.Length, null, null, null, contentType, contentRange);
        if (location is not null) r.Headers.TryAddWithoutValidation("Location", location);
        return r;
    }

    public static HttpResponseMessage Redirect(string location) => Status(302, location: location);

    /// <summary>200 text body (manifests, HTML).</summary>
    public static HttpResponseMessage Text(string text, string contentType = "text/plain") =>
        Full(Encoding.UTF8.GetBytes(text), contentType: contentType);

    /// <summary>Adds a raw response header (e.g. x-goog-hash).</summary>
    public static HttpResponseMessage With(this HttpResponseMessage response, string name, string value)
    {
        response.Headers.TryAddWithoutValidation(name, value);
        return response;
    }

    private static HttpResponseMessage Build(int status, Stream stream, long? length, string? etag, string? lastModified,
        string? acceptRanges, string? contentType, string? contentRange)
    {
        var content = new StreamContent(stream);
        if (length is not null) content.Headers.ContentLength = length;
        if (contentType is not null) content.Headers.TryAddWithoutValidation("Content-Type", contentType);
        if (lastModified is not null) content.Headers.TryAddWithoutValidation("Last-Modified", lastModified);
        if (contentRange is not null) content.Headers.TryAddWithoutValidation("Content-Range", contentRange);
        var response = new HttpResponseMessage((System.Net.HttpStatusCode)status) { Content = content };
        if (etag is not null) response.Headers.TryAddWithoutValidation("ETag", etag);
        if (acceptRanges is not null) response.Headers.TryAddWithoutValidation("Accept-Ranges", acceptRanges);
        return response;
    }
}

/// <summary>Delivers <c>cut</c> bytes (in chunks of at most 64), fires <c>atCut</c> once, then throws or ends according to <see cref="CutMode"/>.</summary>
internal sealed class ScriptedStream : Stream
{
    private readonly byte[] _data;
    private readonly int _cut;
    private readonly CutMode _mode;
    private readonly Action? _atCut;
    private readonly CancellationToken _observe;
    private readonly int _delayFirstReadMs;
    private int _pos;
    private bool _cutFired;
    private bool _delayed;

    public ScriptedStream(byte[] data, int cut, CutMode mode, Action? atCut = null, CancellationToken observe = default, int delayFirstReadMs = 0)
    {
        _data = data;
        _cut = Math.Min(cut, data.Length);
        _mode = mode;
        _atCut = atCut;
        _observe = observe;
        _delayFirstReadMs = delayFirstReadMs;
    }

    public override bool CanRead => true;
    public override bool CanSeek => false;
    public override bool CanWrite => false;
    public override long Length => throw new NotSupportedException();
    public override long Position { get => _pos; set => throw new NotSupportedException(); }
    public override void Flush() { }
    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
    public override void SetLength(long value) => throw new NotSupportedException();
    public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();

    public override int Read(byte[] buffer, int offset, int count) => ReadCore(buffer.AsSpan(offset, count), CancellationToken.None);

    public override int Read(Span<byte> buffer) => ReadCore(buffer, CancellationToken.None);

    public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
    {
        if (_delayFirstReadMs > 0 && !_delayed)
        {
            _delayed = true;
            await Task.Delay(_delayFirstReadMs, cancellationToken).ConfigureAwait(false);
        }
        return ReadCore(buffer.Span, cancellationToken);
    }

    public override Task<int> ReadAsync(byte[] buffer, int offset, int count, CancellationToken cancellationToken) =>
        ReadAsync(buffer.AsMemory(offset, count), cancellationToken).AsTask();

    private int ReadCore(Span<byte> buffer, CancellationToken ct)
    {
        ct.ThrowIfCancellationRequested();
        _observe.ThrowIfCancellationRequested();
        if (_pos >= _cut)
        {
            if (!_cutFired)
            {
                _cutFired = true;
                _atCut?.Invoke();
            }
            ct.ThrowIfCancellationRequested();
            _observe.ThrowIfCancellationRequested();
            if (_mode == CutMode.Throw && _cut < _data.Length) throw new IOException("scripted connection reset");
            return 0;
        }
        int n = Math.Min(Math.Min(buffer.Length, 64), _cut - _pos);
        _data.AsSpan(_pos, n).CopyTo(buffer);
        _pos += n;
        return n;
    }
}

/// <summary>
/// A server that implements RFC 9110 14.1.2 (Range), 13.1.5 (If-Range: strong comparison only, a weak ETag never matches),
/// 14.2 (a server MAY ignore Range) and 14.4 (416 with <c>bytes */size</c>), exactly as the oracle `server` rows state them.
/// </summary>
internal sealed class RangeServerModel
{
    private readonly byte[] _body;
    private readonly string? _etag;
    private readonly bool _honorRange;
    private readonly bool _advertise;
    private readonly string? _lastModified;

    public RangeServerModel(byte[] body, string? etag, bool honorRange = true, bool advertiseRanges = true, string? lastModified = null)
    {
        _body = body;
        _etag = etag;
        _honorRange = honorRange;
        _advertise = advertiseRanges;
        _lastModified = lastModified;
    }

    public HttpResponseMessage Respond(HttpRequestMessage request)
    {
        string? range = ScriptedHandler.Raw(request, "Range");
        string? ifRange = ScriptedHandler.Raw(request, "If-Range");
        long size = _body.Length;
        string? ar = _advertise ? "bytes" : null;

        bool useRange = _honorRange && range is not null;
        if (useRange && ifRange is not null)
        {
            bool strongMatch = _etag is not null && !_etag.StartsWith("W/", StringComparison.Ordinal) && ifRange == _etag;
            bool dateMatch = _lastModified is not null && ifRange == _lastModified;
            if (!strongMatch && !dateMatch) useRange = false;
        }
        if (useRange && TryParse(range!, size, out long first, out long last, out bool unsatisfiable))
        {
            if (unsatisfiable)
            {
                var unsat = Reply.Status(416, contentRange: $"bytes */{size}");
                return _etag is null ? unsat : unsat.With("ETag", _etag);
            }
            return Reply.Partial(_body, first, last, etag: _etag);
        }
        return Reply.Full(_body, _etag, _lastModified, ar);
    }

    // "bytes=a-b" | "bytes=a-" | "bytes=-n" (RFC 9110 14.1.2); anything else is ignored (200).
    private static bool TryParse(string spec, long size, out long first, out long last, out bool unsatisfiable)
    {
        first = last = 0;
        unsatisfiable = false;
        if (!spec.StartsWith("bytes=", StringComparison.Ordinal)) return false;
        string[] parts = spec[6..].Split('-');
        if (parts.Length != 2) return false;
        if (parts[0].Length == 0)
        {
            if (!long.TryParse(parts[1], out long suffix)) return false;
            if (suffix == 0) { unsatisfiable = true; return true; }
            first = Math.Max(0, size - suffix);
            last = size - 1;
            return true;
        }
        if (!long.TryParse(parts[0], out first)) return false;
        if (first >= size) { unsatisfiable = true; return true; }
        last = parts[1].Length == 0 ? size - 1 : (long.TryParse(parts[1], out long b) ? Math.Min(b, size - 1) : size - 1);
        return true;
    }
}

/// <summary>A per-test temp directory (removed on dispose); every test file lives under it.</summary>
internal sealed class TempDir : IDisposable
{
    public TempDir() => Path = System.IO.Path.Combine(System.IO.Path.GetTempPath(), "seqeron-dr001-" + Guid.NewGuid().ToString("N"));

    public string Path { get; }

    public string CacheRoot
    {
        get
        {
            string p = System.IO.Path.Combine(Path, "cache");
            Directory.CreateDirectory(p);
            return p;
        }
    }

    /// <summary>Writes a file in the temp directory and returns its path.</summary>
    public string Write(string name, byte[] bytes)
    {
        Directory.CreateDirectory(Path);
        string p = System.IO.Path.Combine(Path, name);
        File.WriteAllBytes(p, bytes);
        return p;
    }

    /// <summary>Files under the cache root with exactly this name (the "final" path never exists before verification).</summary>
    public IReadOnlyList<string> CacheFilesNamed(string fileName) =>
        Directory.Exists(CacheRoot) ? [.. Directory.EnumerateFiles(CacheRoot, fileName, SearchOption.AllDirectories)] : [];

    /// <summary>Resumable partials under the cache root (INV-12: behaviour is tested through the ".partial" suffix of the TestSpec).</summary>
    public IReadOnlyList<string> Partials() =>
        Directory.Exists(CacheRoot) ? [.. Directory.EnumerateFiles(CacheRoot, "*.partial", SearchOption.AllDirectories)] : [];

    /// <summary>Everything stored under the cache root, as Latin-1 text (to look for leaked URLs in metadata).</summary>
    public string AllCacheText() =>
        string.Concat(Directory.EnumerateFiles(CacheRoot, "*", SearchOption.AllDirectories).Select(f => Encoding.Latin1.GetString(File.ReadAllBytes(f))));

    public void Dispose()
    {
        try { if (Directory.Exists(Path)) Directory.Delete(Path, recursive: true); }
        catch (IOException) { /* best-effort cleanup of a temp directory */ }
        catch (UnauthorizedAccessException) { /* best-effort cleanup of a temp directory */ }
    }
}

/// <summary>One oracle `digest` row.</summary>
internal sealed record DigestRow(string Id, byte[] Body, string Md5, string Sha1, string Sha256);

/// <summary>Oracle access and shared fixtures for DATA-RESOURCES-001.</summary>
internal static class ResourceKit
{
    public const string ChecksumCorpus = "data_resources_checksum_formats.jsonl";
    public const string RangeCorpus = "data_resources_http_range_tables.jsonl";

    public static List<JsonElement> Rows(string corpus, string kind) =>
        [.. OracleData.ReadRows(corpus).Where(r => r.GetProperty("kind").GetString() == kind)];

    public static JsonElement Row(string corpus, string kind, string id) =>
        Rows(corpus, kind).Single(r => r.GetProperty("id").GetString() == id);

    public static DigestRow Digest(string id)
    {
        var r = Row(ChecksumCorpus, "digest", id);
        return new DigestRow(id, Convert.FromHexString(r.GetProperty("body_hex").GetString()!),
            r.GetProperty("md5").GetString()!, r.GetProperty("sha1").GetString()!, r.GetProperty("sha256").GetString()!);
    }

    public static string? Str(JsonElement row, string name) =>
        row.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;

    public static long? Lng(JsonElement row, string name) =>
        row.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt64() : null;

    public static bool Bool(JsonElement row, string name) => row.GetProperty(name).GetBoolean();

    /// <summary>Deterministic synthetic body (no RNG): byte i = (i * 131 + 7) mod 256.</summary>
    public static byte[] SyntheticBody(int length) => [.. Enumerable.Range(0, length).Select(i => (byte)((i * 131 + 7) & 0xFF))];

    /// <summary>Independent reference digest (BCL SHA-256, the same function as hashlib.sha256) for bodies the oracle file does not list.</summary>
    public static string ReferenceSha256(byte[] data) => Convert.ToHexStringLower(SHA256.HashData(data));

    public static byte[] FlipBit(byte[] data)
    {
        var copy = (byte[])data.Clone();
        copy[copy.Length / 2] ^= 0x01;
        return copy;
    }

    public static ChecksumAlgorithm Algorithm(string name) => name switch
    {
        "md5" => ChecksumAlgorithm.Md5,
        "sha1" => ChecksumAlgorithm.Sha1,
        "sha256" => ChecksumAlgorithm.Sha256,
        _ => throw new ArgumentOutOfRangeException(nameof(name), name, "unknown algorithm in the oracle"),
    };

    public static ChecksumFormat Format(string name) => name switch
    {
        "untagged" => ChecksumFormat.Untagged,
        "tagged" => ChecksumFormat.Tagged,
        "metalink" => ChecksumFormat.Metalink,
        _ => throw new ArgumentOutOfRangeException(nameof(name), name, "unknown manifest format in the oracle"),
    };

    public static ChecksumPin Md5Pin(string hex) => new(ChecksumAlgorithm.Md5, hex, null);

    public static ChecksumPin Sha256Pin(string hex, long size) => new(ChecksumAlgorithm.Sha256, hex, size);

    public static readonly ResourceLicence OpenLicence = new("CC0 1.0", "test fixture licence", true, false, false);

    public static ResourceDescriptor Descriptor(string fileName = "payload.bin", string? url = "https://data.example.test/files/payload.bin",
        long? size = null, ChecksumPin? pin = null, ChecksumFormat? manifestFormat = null, string? manifestUrl = null,
        string id = "test.resource", string release = "r1", bool autoDownload = true, bool rangeResume = true, ResourceLicence? licence = null) =>
        new(id, release, fileName, url is null ? null : new Uri(url), size, pin, manifestFormat,
            manifestUrl is null ? null : new Uri(manifestUrl), licence ?? OpenLicence, autoDownload, rangeResume);
}
