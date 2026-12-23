using System.Collections.Concurrent;
using System.Globalization;
using System.Net.Http.Headers;
using System.Text.Json;

namespace Seqeron.Genomics.Infrastructure;

// DATA-RESOURCES-001 - the verified, atomic, resumable fetch of a published resource.
//
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md; TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md.
// Sources: RFC 9110 "HTTP Semantics" (STD 97) 13.1.5, 14.1.2, 14.2, 14.3, 14.4, 15.3.7, 15.5.17 -
//            https://www.rfc-editor.org/rfc/rfc9110.txt
//          datacache 2.0.0 resume.py / offline.py / download.py / bundle_store.py (Apache-2.0) -
//            https://pypi.org/project/datacache/ (Evidence S11.1-11.5)
//          MHCflurry 2.5.45 downloads.py (Apache-2.0) - https://pypi.org/project/mhcflurry/ (Evidence S10.3-10.5)
//          COSMIC download / licensing (Evidence S8.1-8.4); IEDB export (Evidence S9.2-9.3);
//          IPD-IMGT/HLA live range transcript (Evidence S7.4); gnomAD x-goog-hash (Evidence S6.3).

/// <summary>
/// Fetches a <see cref="ResourceDescriptor"/> into a <see cref="ResourceCache"/>, verifying it against the digest the
/// publisher provides and publishing it atomically. The transport is a caller-owned <see cref="HttpClient"/>, so an
/// <see cref="HttpMessageHandler"/> can be injected and nothing in this class needs the network to be exercised.
/// </summary>
/// <remarks>
/// <para>The rules implemented here are not a simplification of the published behaviour:</para>
/// <list type="bullet">
///   <item>Ranged resume only with a known size and either a strong <c>ETag</c> or a pinned SHA-256; a 206 is appended
///     only when its <c>Content-Range</c> is exactly the requested tail; a 200 to a ranged request replaces the
///     partial; a 416 discards it (RFC 9110 14.2/14.4/15.5.17, datacache <c>resume.py</c>, Evidence S11.1-11.3).</item>
///   <item>The final name never holds unverified bytes, and a failed refresh leaves an existing file byte-identical
///     (datacache <c>bundle_store.py</c>, Evidence S11.5).</item>
///   <item>HTTP 200 is not file success: an HTML body for a non-HTML resource is the publisher's login page
///     (COSMIC, Evidence S8.2).</item>
///   <item>Registration-only data is never requested; the caller supplies the file (Evidence S8.4).</item>
/// </list>
/// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
/// </remarks>
public sealed class ResourceFetcher
{
    private const int BufferSize = 81920;
    private const string IdentityEncoding = "identity";

    private readonly ResourceCache _cache;
    private readonly HttpClient _http;
    private readonly Func<string, long> _freeSpaceProbe;
    private readonly ConcurrentDictionary<string, SemaphoreSlim> _locks = new(StringComparer.Ordinal);

    /// <summary>Creates a fetcher over a cache and a caller-owned HTTP client.</summary>
    /// <param name="cache">The directory cache the resources are published into.</param>
    /// <param name="http">
    /// The HTTP client; it is not disposed by this class. Tests inject an <see cref="HttpMessageHandler"/> through it.
    /// </param>
    /// <param name="freeSpaceProbe">
    /// Returns the free bytes of the volume holding the given directory, so the declared size of a multi-gigabyte
    /// resource can be checked before the transfer starts (Evidence corner case 10; TestSpec assumption A2). Defaults
    /// to the volume's reported free space.
    /// </param>
    public ResourceFetcher(ResourceCache cache, HttpClient http, Func<string, long>? freeSpaceProbe = null)
    {
        ArgumentNullException.ThrowIfNull(cache);
        ArgumentNullException.ThrowIfNull(http);
        _cache = cache;
        _http = http;
        _freeSpaceProbe = freeSpaceProbe ?? DefaultFreeSpace;
    }

    /// <summary>Fetches the resource, or returns the verified copy already in the cache.</summary>
    /// <param name="descriptor">What to fetch.</param>
    /// <param name="options">Offline switch, forced refresh, manual supply and digest override.</param>
    /// <param name="ct">Cancellation token; a cancelled transfer leaves a resumable partial and no final file.</param>
    /// <returns>Where the bytes are and whether they were verified.</returns>
    /// <exception cref="ResourceLicenceException">The publisher's terms forbid an automatic download (Evidence S8.4).</exception>
    /// <exception cref="ResourceOfflineException">Offline mode is on and the resource is not cached (Evidence S11.4).</exception>
    /// <exception cref="ResourceIntegrityException">The bytes do not match the expected digest (Evidence S11.5).</exception>
    /// <exception cref="ResourceDownloadException">The transfer failed or the server did not answer with the file.</exception>
    /// <exception cref="FileNotFoundException"><see cref="ResourceFetchOptions.ManualPath"/> does not exist.</exception>
    public async Task<ResourceFile> FetchAsync(ResourceDescriptor descriptor, ResourceFetchOptions? options = null,
        CancellationToken ct = default)
    {
        ArgumentNullException.ThrowIfNull(descriptor);
        options ??= new ResourceFetchOptions();
        var expected = options.ExpectedOverride ?? descriptor.Checksum;

        // MHCflurry --already-downloaded-dir (Evidence S10.4): a file the caller obtained is verified and copied in
        // without any request. This is also the only route for registration-only data (Evidence S8.4).
        if (options.ManualPath is { Length: > 0 } manual)
        {
            if (!File.Exists(manual))
                throw new FileNotFoundException($"The supplied resource file '{manual}' does not exist.", manual);

            string registered = _cache.Register(descriptor, manual, expected);
            return new ResourceFile(registered, StatusOf(expected), descriptor.Release, null);
        }

        if (!options.Force && _cache.TryGetVerified(descriptor, expected) is { } hit)
            return new ResourceFile(hit, StatusOf(expected), descriptor.Release, null);

        // COSMIC: "All users must be registered" and the unauthenticated download answers with the login page
        // (Evidence S8.1, S8.2); such a descriptor never reaches the handler.
        if (!descriptor.AutoDownloadAllowed || descriptor.Licence.RequiresRegistration)
            throw new ResourceLicenceException(
                $"Resource '{descriptor.Id}' may not be downloaded automatically: {descriptor.Licence.Name}. " +
                "Obtain the file from the publisher and pass it as ResourceFetchOptions.ManualPath (Evidence S8.1, S8.4).");

        // datacache offline.py: "Cache hits and file:// URLs are never blocked"; the remote schemes are
        // http, https, ftp, ftps (Evidence S11.4).
        bool offline = OfflineSwitch.Resolve(options.Offline, options.GetEnvironmentVariable ?? Environment.GetEnvironmentVariable);
        if (offline && IsRemote(descriptor.Url))
            throw new ResourceOfflineException(
                $"Offline mode is on and resource '{descriptor.Id}' is not cached; '{descriptor.Url}' would need the network (Evidence S11.4).");

        if (descriptor.Url is null)
            throw new ResourceDownloadException(
                $"Resource '{descriptor.Id}' has no URL; supply the file with ResourceFetchOptions.ManualPath.");

        EnsureDiskSpace(descriptor);

        // datacache keeps the partial private and the destination intact while one transfer runs (Evidence S11.5);
        // an in-process gate per resource is enough here (TestSpec assumption A3).
        var gate = _locks.GetOrAdd(_cache.PathFor(descriptor), _ => new SemaphoreSlim(1, 1));
        await gate.WaitAsync(ct);
        try
        {
            if (!options.Force && _cache.TryGetVerified(descriptor, expected) is { } raced)
                return new ResourceFile(raced, StatusOf(expected), descriptor.Release, null);

            return await DownloadAsync(descriptor, options, expected, ct);
        }
        finally
        {
            gate.Release();
        }
    }

    private async Task<ResourceFile> DownloadAsync(ResourceDescriptor descriptor, ResourceFetchOptions options,
        ChecksumPin? expected, CancellationToken ct)
    {
        string finalPath = _cache.PathFor(descriptor);
        string partialPath = _cache.PartialPathFor(descriptor);
        string metadataPath = _cache.MetadataPathFor(descriptor);
        Directory.CreateDirectory(Path.GetDirectoryName(finalPath)!);

        var warnings = new List<string>();
        var published = expected is null
            ? await ReadManifestExpectationAsync(descriptor, warnings, ct)
            : (expected.Algorithm, expected.Digest);

        if (options.Force) DeleteIfExists(partialPath);
        long offset = File.Exists(partialPath) ? new FileInfo(partialPath).Length : 0;
        var metadata = LoadMetadata(metadataPath);
        long? expectedSize = descriptor.Size ?? expected?.Size;
        bool sha256Pinned = expected?.Algorithm == ChecksumAlgorithm.Sha256;

        var plan = descriptor.SupportsRangeResume
            ? HttpRangeRules.PlanRequest(offset, expectedSize, metadata.ETag, metadata.LastModified, sha256Pinned, metadata.AcceptRanges)
            : new ResumePlan(ResumeMode.Full, null, null);

        HttpResponseMessage? response = null;
        try
        {
            response = await SendAsync(descriptor.Url!, plan, ct);
            var action = Classify(plan, response, offset, expectedSize);

            if (action == ResponseAction.Fail)
                throw new ResourceDownloadException(
                    $"'{descriptor.Url}' answered HTTP {(int)response.StatusCode}, which is not a usable answer for resource '{descriptor.Id}' (RFC 9110 15.5).");

            if (action == ResponseAction.DiscardRestart)
            {
                // RFC 9110 14.4 / 15.5.17 and datacache resume.py: the partial cannot be recombined, so it is thrown
                // away and the whole representation is requested once, without a Range (Evidence S11.2).
                response.Dispose();
                offset = 0;
                response = await SendAsync(descriptor.Url!, new ResumePlan(ResumeMode.Full, null, null), ct);
                if ((int)response.StatusCode != 200)
                    throw new ResourceDownloadException(
                        $"'{descriptor.Url}' answered HTTP {(int)response.StatusCode} to the restarted download of resource '{descriptor.Id}'.");

                action = ResponseAction.ReplaceWithFull;
            }

            RejectAuthenticationWall(descriptor, response);
            SaveMetadata(metadataPath, descriptor, response, expectedSize);

            long writeOffset = action == ResponseAction.Append ? offset : 0;
            long total = await WriteBodyAsync(response, partialPath, writeOffset, expectedSize, ct);
            if (total < 0)
            {
                // The body exceeded the declared size: datacache raises 'download exceeds expected_size' and the
                // partial is removed, because nothing about it can be trusted any more (Evidence S11.2, INV-9).
                DeleteIfExists(partialPath);
                throw new ResourceDownloadException(
                    $"The body of '{descriptor.Url}' exceeds the declared size of {expectedSize} bytes; the partial download was discarded (Evidence S11.2).");
            }

            if (expectedSize is long declared && total < declared)
                throw new ResourceDownloadException(
                    $"Incomplete download of '{descriptor.Url}': {total.ToString(CultureInfo.InvariantCulture)} of " +
                    $"{declared.ToString(CultureInfo.InvariantCulture)} bytes arrived; the resumable partial was kept (Evidence S11.2).");

            var status = await VerifyAsync(descriptor, response, partialPath, published, ct);

            // os.replace: "A rename happens completely or not at all" (Evidence S11.5).
            File.Move(partialPath, finalPath, overwrite: true);
            return new ResourceFile(finalPath, status, descriptor.Release, response.RequestMessage?.RequestUri) { Warnings = warnings };
        }
        finally
        {
            response?.Dispose();
        }
    }

    /// <summary>
    /// Classifies the response: a ranged request goes through the RFC 9110 table, and a request for the whole
    /// representation accepts only a 200 (RFC 9110 14.2, 15.3.7, 15.5.17; Evidence S11.2).
    /// </summary>
    private static ResponseAction Classify(ResumePlan plan, HttpResponseMessage response, long offset, long? expectedSize)
    {
        int status = (int)response.StatusCode;
        if (plan.Mode == ResumeMode.Range)
            return HttpRangeRules.ClassifyResponse(offset, expectedSize!.Value, status, FirstHeader(response.Content.Headers, "Content-Range"));

        return status == 200 ? ResponseAction.ReplaceWithFull : ResponseAction.Fail;
    }

    /// <summary>Reads the publisher's checksum manifest and picks the entry that covers this file.</summary>
    private async Task<(ChecksumAlgorithm Algorithm, string Digest)?> ReadManifestExpectationAsync(
        ResourceDescriptor descriptor, List<string> warnings, CancellationToken ct)
    {
        if (descriptor.ManifestUrl is null || descriptor.ManifestFormat is not ChecksumFormat format) return null;

        string text = await GetTextAsync(descriptor.ManifestUrl, ct);
        var entries = ChecksumManifest.Parse(format, text, ChecksumManifest.LastSegment(descriptor.ManifestUrl.AbsolutePath));
        AddReleaseMismatchWarnings(entries, descriptor, warnings);

        var entry = ChecksumManifest.FindEntry(entries, descriptor.FileName);
        return entry is null ? null : (entry.Algorithm, entry.Digest);
    }

    /// <summary>
    /// Writes the response body into the partial file. Returns the number of bytes on disk, or -1 when the body went
    /// beyond <paramref name="expectedSize"/> (the caller then discards the partial, Evidence S11.2).
    /// </summary>
    private static async Task<long> WriteBodyAsync(HttpResponseMessage response, string partialPath, long writeOffset,
        long? expectedSize, CancellationToken ct)
    {
        long total = writeOffset;
        bool excess = false;
        await using (var body = await response.Content.ReadAsStreamAsync(ct))
        await using (var file = new FileStream(partialPath, FileMode.OpenOrCreate, FileAccess.Write, FileShare.None, BufferSize, useAsync: true))
        {
            file.SetLength(writeOffset);
            file.Position = writeOffset;

            byte[] buffer = new byte[BufferSize];
            int read;
            while ((read = await body.ReadAsync(buffer.AsMemory(0, BufferSize), ct)) > 0)
            {
                if (expectedSize is long max && total + read > max)
                {
                    excess = true;
                    break;
                }

                await file.WriteAsync(buffer.AsMemory(0, read), ct);
                total += read;
            }
        }

        return excess ? -1 : total;
    }

    /// <summary>
    /// Checks the bytes against every expectation that exists: the pinned or manifest digest, and the base64 MD5 a
    /// Google Cloud Storage object reports in <c>x-goog-hash</c> (Evidence S6.3). With no expectation at all the file
    /// is reported <see cref="ChecksumStatus.Unverified"/> rather than silently trusted (IEDB, Evidence S9.3).
    /// </summary>
    private static async Task<ChecksumStatus> VerifyAsync(ResourceDescriptor descriptor, HttpResponseMessage response,
        string partialPath, (ChecksumAlgorithm Algorithm, string Digest)? published, CancellationToken ct)
    {
        var expectations = new List<(ChecksumAlgorithm Algorithm, string Digest, string Source)>();
        if (published is { } pinned)
            expectations.Add((pinned.Algorithm, pinned.Digest, "the published digest"));

        string? googHash = FirstHeader(response.Headers, "x-goog-hash");
        if (googHash is not null && googHash.Contains("md5=", StringComparison.OrdinalIgnoreCase))
            expectations.Add((ChecksumAlgorithm.Md5, ChecksumManifest.ParseGoogHashMd5Hex(googHash), "the x-goog-hash md5 header"));

        foreach (var (algorithm, digest, source) in expectations)
        {
            string actual = await ChecksumVerifier.ComputeFileHexAsync(partialPath, algorithm, ct);
            if (string.Equals(actual, digest, StringComparison.OrdinalIgnoreCase)) continue;

            DeleteIfExists(partialPath);
            throw new ResourceIntegrityException(
                $"Resource '{descriptor.Id}' downloaded from '{descriptor.Url}' has {algorithm} {actual}, " +
                $"but {source} is {digest}; nothing was published (Evidence S11.5).");
        }

        return expectations.Count == 0 ? ChecksumStatus.Unverified : ChecksumStatus.Verified;
    }

    /// <summary>
    /// COSMIC answers an unauthenticated download with <c>302 -&gt; /cosmic/login</c> and then <c>200 text/html</c>
    /// (Evidence S8.2): HTTP success is not file success, so an HTML body for a resource that is not HTML is refused.
    /// </summary>
    private static void RejectAuthenticationWall(ResourceDescriptor descriptor, HttpResponseMessage response)
    {
        string? mediaType = response.Content.Headers.ContentType?.MediaType;
        if (!string.Equals(mediaType, "text/html", StringComparison.OrdinalIgnoreCase)) return;
        if (descriptor.FileName.EndsWith(".html", StringComparison.OrdinalIgnoreCase)
            || descriptor.FileName.EndsWith(".htm", StringComparison.OrdinalIgnoreCase)) return;

        throw new ResourceDownloadException(
            $"'{descriptor.Url}' answered HTTP {(int)response.StatusCode} with a text/html body for '{descriptor.FileName}': " +
            "that is an authentication or error page, not the file (Evidence S8.2).");
    }

    private Task<HttpResponseMessage> SendAsync(Uri url, ResumePlan plan, CancellationToken ct)
    {
        // datacache _attempt sends Accept-Encoding: identity so the byte offsets of a range refer to the stored
        // representation and not to a re-encoded body (RFC 9110 14.1.2, Evidence S11.2).
        var request = new HttpRequestMessage(HttpMethod.Get, url);
        request.Headers.TryAddWithoutValidation("Accept-Encoding", IdentityEncoding);
        if (plan.Range is not null) request.Headers.TryAddWithoutValidation("Range", plan.Range);

        // RFC 9110 13.1.5: "A client MUST NOT generate an If-Range header field in a request that does not contain a
        // Range header field."
        if (plan.Range is not null && plan.IfRange is not null) request.Headers.TryAddWithoutValidation("If-Range", plan.IfRange);

        return _http.SendAsync(request, HttpCompletionOption.ResponseHeadersRead, ct);
    }

    private async Task<string> GetTextAsync(Uri url, CancellationToken ct)
    {
        using var response = await _http.GetAsync(url, ct);
        if (!response.IsSuccessStatusCode)
            throw new ResourceDownloadException($"The checksum manifest '{url}' answered HTTP {(int)response.StatusCode}.");

        // The manifest is parsed as text whatever the server claims: ClinVar serves its .md5 as application/x-gzip
        // (Evidence S4.2, corner case 7).
        return await response.Content.ReadAsStringAsync(ct);
    }

    private void EnsureDiskSpace(ResourceDescriptor descriptor)
    {
        if (descriptor.Size is not long needed) return;

        long free = _freeSpaceProbe(_cache.Root);
        if (free < 0 || free >= needed) return;

        throw new ResourceDownloadException(
            $"Resource '{descriptor.Id}' declares {needed.ToString(CultureInfo.InvariantCulture)} bytes but only " +
            $"{free.ToString(CultureInfo.InvariantCulture)} bytes are free under '{_cache.Root}' (Evidence corner case 10).");
    }

    private static long DefaultFreeSpace(string directory)
    {
        try
        {
            string? root = Path.GetPathRoot(Path.GetFullPath(directory));
            return root is null ? -1 : new DriveInfo(root).AvailableFreeSpace;
        }
        catch (ArgumentException) { return -1; }
        catch (IOException) { return -1; }
        catch (UnauthorizedAccessException) { return -1; }
    }

    // IPD-IMGT/HLA names Alignments_Rel_3660.zip in md5checksum.txt while release_version.txt says 3.63.0; the
    // disagreement is surfaced, never silently resolved (Evidence S7.1).
    private static void AddReleaseMismatchWarnings(IReadOnlyList<ChecksumEntry> entries, ResourceDescriptor descriptor,
        List<string> warnings)
    {
        const string marker = "_Rel_";
        string releaseDigits = new string(descriptor.Release.Where(char.IsAsciiDigit).ToArray());
        if (releaseDigits.Length == 0) return;

        foreach (var entry in entries)
        {
            string name = ChecksumManifest.LastSegment(entry.Name);
            int at = name.IndexOf(marker, StringComparison.Ordinal);
            if (at < 0) continue;

            int start = at + marker.Length;
            int end = start;
            while (end < name.Length && char.IsAsciiDigit(name[end])) end++;
            if (end == start) continue;

            string listed = name[start..end];
            if (string.Equals(listed, releaseDigits, StringComparison.Ordinal)) continue;

            warnings.Add($"The checksum manifest of '{descriptor.Id}' lists '{name}', whose release number {listed} " +
                $"disagrees with the declared release {descriptor.Release}; reported, not reconciled (Evidence S7.1).");
        }
    }

    private static ChecksumStatus StatusOf(ChecksumPin? expected) =>
        expected is null ? ChecksumStatus.Unverified : ChecksumStatus.Verified;

    private static bool IsRemote(Uri? url) =>
        url is not null && url.Scheme.ToLowerInvariant() is "http" or "https" or "ftp" or "ftps";

    private static string? FirstHeader(HttpHeaders headers, string name) =>
        headers.TryGetValues(name, out var values) ? values.FirstOrDefault() : null;

    private static void DeleteIfExists(string path)
    {
        if (File.Exists(path)) File.Delete(path);
    }

    /// <summary>The validators of the last response, kept beside the partial so a later run can plan a resume.</summary>
    private sealed record DownloadMetadata(string? ETag, string? LastModified, string? AcceptRanges);

    private static DownloadMetadata LoadMetadata(string path)
    {
        var empty = new DownloadMetadata(null, null, null);
        if (!File.Exists(path)) return empty;

        try
        {
            using var document = JsonDocument.Parse(File.ReadAllBytes(path));
            var root = document.RootElement;
            return new DownloadMetadata(StringProperty(root, "etag"), StringProperty(root, "lastModified"), StringProperty(root, "acceptRanges"));
        }
        catch (JsonException)
        {
            return empty;
        }
    }

    private static string? StringProperty(JsonElement element, string name) =>
        element.TryGetProperty(name, out var value) && value.ValueKind == JsonValueKind.String ? value.GetString() : null;

    private static void SaveMetadata(string path, ResourceDescriptor descriptor, HttpResponseMessage response, long? expectedSize)
    {
        using var stream = new FileStream(path, FileMode.Create, FileAccess.Write, FileShare.None);
        using var writer = new Utf8JsonWriter(stream);
        writer.WriteStartObject();
        writer.WriteString("id", descriptor.Id);
        writer.WriteString("release", descriptor.Release);

        // The descriptor's own URL, never the final redirect target: GitHub release assets redirect to a short-lived
        // signed URL that must not become the resource's identity (Evidence S10.5, corner case 8).
        if (descriptor.Url is not null) writer.WriteString("url", descriptor.Url.AbsoluteUri);

        WriteIfPresent(writer, "etag", FirstHeader(response.Headers, "ETag"));
        WriteIfPresent(writer, "lastModified", FirstHeader(response.Content.Headers, "Last-Modified") ?? FirstHeader(response.Headers, "Last-Modified"));
        WriteIfPresent(writer, "acceptRanges", FirstHeader(response.Headers, "Accept-Ranges"));
        if (expectedSize is long size) writer.WriteNumber("size", size);
        writer.WriteEndObject();
    }

    private static void WriteIfPresent(Utf8JsonWriter writer, string name, string? value)
    {
        if (value is not null) writer.WriteString(name, value);
    }
}
