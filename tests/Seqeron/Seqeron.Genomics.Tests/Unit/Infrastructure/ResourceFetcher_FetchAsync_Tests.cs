// DATA-RESOURCES-001 - Resource provider layer: FetchAsync (atomic publish, verification, offline, licence gate, manual supply, cache)
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: datacache 2.0.0 resume.py / offline.py / bundle_store.py (S11, Apache-2.0) - https://pypi.org/project/datacache/
//         RFC 9110 HTTP Semantics - https://www.rfc-editor.org/rfc/rfc9110.txt ; COSMIC licensing (S8) - https://www.cosmickb.org/licensing/
//         MHCflurry downloads.py --already-downloaded-dir (S10.4); IEDB database export (S9); IPD-IMGT/HLA (S7)
//         Oracle: tools/review/oracles/B29/data_resources_oracle.py (bodies and digests via hashlib)
//
// Every test uses a ScriptedHandler and a temp directory: no network, no wall clock. Resume / range behaviour is in
// ResourceFetcher_FetchAsync_Resume_Tests.cs. Assumed members beyond the TestSpec listing are noted at their use:
//   ResourceFile.Warnings (S12), ResourceFetcher(cache, http, freeSpaceProbe) (S8, assumption A2).

using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

/// <summary>Shared fixtures of the two FetchAsync test classes.</summary>
internal static class FetchKit
{
    public static readonly DigestRow B256 = ResourceKit.Digest("bytes256");

    public static ResourceFetcher Fetcher(TempDir temp, ScriptedHandler handler) => new(new ResourceCache(temp.CacheRoot), handler.CreateClient());

    /// <summary>bytes 0..255, size declared, md5 pinned from the oracle (an md5 pin never makes a partial resumable by itself, S11.3).</summary>
    public static ResourceDescriptor B256Descriptor(bool pinned = true, long? size = 256, ChecksumPin? pin = null) =>
        ResourceKit.Descriptor("bytes256.bin", "https://data.example.test/files/bytes256.bin", size, pin ?? (pinned ? ResourceKit.Md5Pin(B256.Md5) : null));

    /// <summary>Leaves a resumable partial of <paramref name="cut"/> bytes by letting a first run die mid-body (behaviour, not file-name spelling: INV-12).</summary>
    public static async Task SeedPartialAsync(TempDir temp, ResourceDescriptor d, byte[] body, int cut, string? etag, string? lastModified = null,
        string? acceptRanges = "bytes")
    {
        var seed = ScriptedHandler.Always(_ => Reply.Truncated(body, cut, CutMode.Throw, etag, lastModified, acceptRanges));
        var fetcher = Fetcher(temp, seed);

        await Assert.ThatAsync(() => fetcher.FetchAsync(d), NUnit.Framework.Throws.Exception, "the seeding run dies mid-body (scripted connection reset)");

        var partials = temp.Partials();
        Assert.That(partials, Has.Count.EqualTo(1), "precondition: one resumable partial remains (S11.5)");
        Assert.That(new FileInfo(partials[0]).Length, Is.EqualTo(cut), "precondition: the partial holds exactly the bytes delivered");
        Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "precondition: nothing under the final name (INV-2)");
    }

    /// <summary>INV-4: no recorded request has If-Range without Range.</summary>
    public static void AssertNoOrphanIfRange(ScriptedHandler h)
    {
        foreach (var r in h.Requests)
            Assert.That(r.IfRange is null || r.Range is not null, Is.True, $"INV-4 (RFC 9110 13.1.5): If-Range '{r.IfRange}' sent without Range to {r.Uri}");
    }
}

[TestFixture]
public class ResourceFetcher_FetchAsync_Tests
{
    private static readonly DigestRow B256 = FetchKit.B256;

    #region FetchAsync - verification and atomic publish

    // M8 - the body digest differs from the pin: nothing is published, no partial is left (datacache S11.5, NCBI .md5 S4.3).
    [Test]
    public async Task FetchAsync_DigestMismatch_ThrowsIntegrity_NoFinalNoPartial()
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => Reply.Full(ResourceKit.FlipBit(B256.Body), Reply.StrongEtag, acceptRanges: "bytes"));
        var d = FetchKit.B256Descriptor();

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "digest mismatch (S11.5)");

        Assert.Multiple(() =>
        {
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "INV-2: the final path never holds unverified bytes");
            Assert.That(temp.Partials(), Is.Empty, "a corrupt download leaves no .partial (S11.5)");
        });
    }

    // M9 - end to end for every oracle manifest that carries files: manifest + bodies from the handler, each file Verified; a flipped bit fails.
    [Test]
    public async Task FetchAsync_EveryManifestFormat_VerifiesFiles_AndRejectsFlippedBit()
    {
        var rows = ResourceKit.Rows(ResourceKit.ChecksumCorpus, "manifest").Where(r => r.GetProperty("files").GetArrayLength() > 0).ToList();
        Assert.That(rows.Select(r => r.GetProperty("id").GetString()), Is.SupersetOf(new[] { "gencode_synthetic", "untagged_binary_star", "imgt_synthetic_with_self", "clinvar_synthetic", "uniprot_metalink" }),
            "oracle manifests with files");

        foreach (var row in rows)
        {
            string id = row.GetProperty("id").GetString()!;
            string manifestName = row.GetProperty("manifestName").GetString()!;
            foreach (var file in row.GetProperty("files").EnumerateArray())
            {
                string name = file.GetProperty("name").GetString()!;
                if (name.Contains('\n') || name.Contains('\\')) continue; // escaped names are not URL path segments (parse-level C1 covers them)
                byte[] body = Convert.FromHexString(file.GetProperty("body_hex").GetString()!);
                var d = ResourceKit.Descriptor(name, $"https://data.example.test/files/{name}", file.GetProperty("size").GetInt64(), null,
                    ResourceKit.Format(row.GetProperty("format").GetString()!), $"https://data.example.test/manifest/{manifestName}", id: $"test.{id}", release: "r1");

                foreach (bool tamper in new[] { false, true })
                {
                    using var temp = new TempDir();
                    var handler = ScriptedHandler.Routes(new Dictionary<string, Func<HttpRequestMessage, HttpResponseMessage>>
                    {
                        [$"/files/{name}"] = _ => Reply.Full(tamper ? ResourceKit.FlipBit(body) : body),
                        [$"/manifest/{manifestName}"] = _ => Reply.Text(row.GetProperty("text").GetString()!),
                    });
                    var fetcher = FetchKit.Fetcher(temp, handler);

                    if (!tamper)
                    {
                        var result = await fetcher.FetchAsync(d);
                        Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), $"{id}/{name}: manifest digest matches (Evidence S1, S3, S4, S5, S7, S13)");
                        Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(body), $"{id}/{name}: bytes = oracle body_hex");
                        Assert.That(result.Release, Is.EqualTo("r1"), $"{id}/{name}: release is echoed, never replaced by 'latest'");
                    }
                    else
                    {
                        await Assert.ThatAsync(() => fetcher.FetchAsync(d), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), $"{id}/{name}: one flipped bit must fail");
                        Assert.That(temp.CacheFilesNamed(name), Is.Empty, $"{id}/{name}: INV-2");
                    }
                }
            }
        }
    }

    // M5 - ClinVar: the name column is a server path that never equals the local name; the digest alone verifies, and the basename also resolves.
    [Test]
    public async Task FetchAsync_ClinvarServerPathManifest_VerifiesByDigestAndByBasename()
    {
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "manifest", "clinvar_synthetic");
        byte[] body = ResourceKit.Digest("vcf").Body;
        foreach (string localName in new[] { "clinvar_syn.vcf.gz", "clinvar_20261221_papu.vcf.gz" })
        {
            using var temp = new TempDir();
            var handler = ScriptedHandler.Routes(new Dictionary<string, Func<HttpRequestMessage, HttpResponseMessage>>
            {
                [$"/clinvar/{localName}"] = _ => Reply.Full(body),
                ["/clinvar/m.md5"] = _ => Reply.Text(row.GetProperty("text").GetString()!),
            });
            var d = ResourceKit.Descriptor(localName, $"https://data.example.test/clinvar/{localName}", body.Length, null, ChecksumFormat.Untagged, "https://data.example.test/clinvar/m.md5");

            var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), $"'{localName}': digest alone / basename lookup verifies (Evidence S4.2, pitfall 2)");
        }
    }

    // S4 - a .md5 served as application/x-gzip is still parsed as text (Evidence corner case 7, INV-11).
    [Test]
    public async Task FetchAsync_ManifestServedAsGzipContentType_IsStillParsed()
    {
        using var temp = new TempDir();
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "manifest", "clinvar_synthetic");
        byte[] body = ResourceKit.Digest("vcf").Body;
        var handler = ScriptedHandler.Routes(new Dictionary<string, Func<HttpRequestMessage, HttpResponseMessage>>
        {
            ["/clinvar/clinvar_syn.vcf.gz"] = _ => Reply.Full(body, contentType: "application/octet-stream"),
            ["/clinvar/clinvar_syn.vcf.gz.md5"] = _ => Reply.Text(row.GetProperty("text").GetString()!, "application/x-gzip"),
        });
        var d = ResourceKit.Descriptor("clinvar_syn.vcf.gz", "https://data.example.test/clinvar/clinvar_syn.vcf.gz", body.Length, null, ChecksumFormat.Untagged,
            "https://data.example.test/clinvar/clinvar_syn.vcf.gz.md5");

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "Content-Type is unreliable and must not change parsing (Evidence S4.2, corner case 7)");
    }

    // M10 - while the body stalls and then dies after half the bytes the final path does not exist and the partial does; the next run publishes atomically.
    [Test]
    public async Task FetchAsync_StalledThenThrowingBody_NeverPublishesPartialUnderFinalName()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        bool finalMissingDuringStall = false, partialPresentDuringStall = false;
        var first = ScriptedHandler.Always(_ => Reply.Truncated(B256.Body, 128, CutMode.Throw, Reply.StrongEtag, atCut: () =>
        {
            finalMissingDuringStall = temp.CacheFilesNamed(d.FileName).Count == 0;
            partialPresentDuringStall = temp.Partials().Count > 0;
        }));

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, first).FetchAsync(d), NUnit.Framework.Throws.Exception, "connection reset after half the bytes");

        Assert.Multiple(() =>
        {
            Assert.That(finalMissingDuringStall, Is.True, "INV-2 / S11.5: during the transfer nothing exists under the final name");
            Assert.That(partialPresentDuringStall, Is.True, "S11.5: the bytes go to a .partial first");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "after the failure: still no final file (S11.5)");
            Assert.That(temp.Partials(), Has.Count.EqualTo(1), "after the failure: a resumable partial remains");
        });

        var second = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Reply.StrongEtag));
        var result = await FetchKit.Fetcher(temp, second).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "after success the final file is the full content (S11.5)");
            Assert.That(temp.Partials(), Is.Empty, "the .partial is gone after publish (S11.5)");
        });
    }

    #endregion

    #region FetchAsync - size guard

    // M20 - a body longer than the declared size aborts, deletes the partial, publishes nothing (datacache excess-bytes abort, S11.2; INV-9).
    [Test]
    public async Task FetchAsync_BodyLongerThanDeclared_ThrowsDownloadException_PartialDeleted()
    {
        using var temp = new TempDir();
        byte[] longer = [.. B256.Body, .. ResourceKit.SyntheticBody(44)];
        var handler = ScriptedHandler.Always(_ => Reply.Full(longer, Reply.StrongEtag, declareLength: false));
        var d = FetchKit.B256Descriptor();

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d), NUnit.Framework.Throws.InstanceOf<ResourceDownloadException>(), "S11.2: excess bytes abort");

        Assert.Multiple(() =>
        {
            Assert.That(temp.Partials(), Is.Empty, "the over-long partial is deleted (S11.2)");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "INV-9: bytes on disk never exceed the declared size, nothing published");
        });
    }

    #endregion

    #region FetchAsync - offline

    // M23 - Offline=true and an uncached descriptor: ResourceOfflineException and zero handler calls, for every network scheme.
    [TestCase("https://data.example.test/x.bin")]
    [TestCase("http://data.example.test/x.bin")]
    [TestCase("ftp://data.example.test/x.bin")]
    [TestCase("ftps://data.example.test/x.bin")]
    public async Task FetchAsync_OfflineAndUncached_ThrowsOffline_ZeroHandlerCalls(string url)
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("offline mode must never reach the handler"));
        var d = ResourceKit.Descriptor("x.bin", url, 3, ResourceKit.Md5Pin(ResourceKit.Digest("abc").Md5));

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d, new ResourceFetchOptions(Offline: true)), NUnit.Framework.Throws.InstanceOf<ResourceOfflineException>(),
            $"{url}: offline refuses every network scheme (S11.4)");

        Assert.That(handler.Calls, Is.EqualTo(0), "INV-8: offline never reaches the handler (S11.4)");
    }

    // M23 - the switch can come from the environment through the injected getter (SEQERON_OFFLINE=1).
    [Test]
    public async Task FetchAsync_OfflineFromEnvironment_ThrowsOffline_ZeroHandlerCalls()
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("offline mode must never reach the handler"));
        var d = ResourceKit.Descriptor("x.bin", "https://data.example.test/x.bin", 3, ResourceKit.Md5Pin(ResourceKit.Digest("abc").Md5));
        var options = new ResourceFetchOptions(GetEnvironmentVariable: k => k == "SEQERON_OFFLINE" ? "1" : null);

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d, options), NUnit.Framework.Throws.InstanceOf<ResourceOfflineException>(), "env 1 = offline (S11.4)");

        Assert.That(handler.Calls, Is.EqualTo(0), "INV-8");
    }

    // M22 (integration) - an explicit Offline=false beats the environment value 1 (S11.4): the fetch goes online.
    [Test]
    public async Task FetchAsync_ExplicitOnlineBeatsOfflineEnvironment()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var handler = ScriptedHandler.Always(_ => Reply.Full(abc.Body));
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt", 3, ResourceKit.Md5Pin(abc.Md5));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d, new ResourceFetchOptions(Offline: false, GetEnvironmentVariable: _ => "1"));

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(1), "explicit false wins over env (datacache offline.py, S11.4)");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified));
        });
    }

    // M24a - offline with an already verified cache entry: returned, zero handler calls.
    [Test]
    public async Task FetchAsync_OfflineCacheHit_ReturnsFileWithoutHandler()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt", 3, ResourceKit.Md5Pin(abc.Md5));
        var cache = new ResourceCache(temp.CacheRoot);
        cache.Register(d, temp.Write("abc.src", abc.Body), d.Checksum);
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("must not be called"));

        var result = await new ResourceFetcher(cache, handler.CreateClient()).FetchAsync(d, new ResourceFetchOptions(Offline: true));

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(0), "INV-8: cache hits work offline (S11.4)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(abc.Body), "cached bytes (oracle 'abc')");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "verified against the pin");
        });
    }

    // M24b - offline with a caller-supplied local path: returned, zero handler calls.
    [Test]
    public async Task FetchAsync_OfflineManualPath_ReturnsFileWithoutHandler()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt", 3, ResourceKit.Md5Pin(abc.Md5));
        string manual = temp.Write("abc.manual", abc.Body);
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("must not be called"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d, new ResourceFetchOptions(Offline: true, ManualPath: manual));

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(0), "INV-8: local paths work offline (S11.4)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(abc.Body), "bytes of the supplied file");
        });
    }

    #endregion

    #region FetchAsync - manual supply

    // M25 - ManualPath + matching sha256 override: registered in the cache, no handler call, Verified.
    [Test]
    public async Task FetchAsync_ManualPathWithMatchingSha256_RegistersAndVerifies()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt");
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("must not be called"));
        var options = new ResourceFetchOptions(ManualPath: temp.Write("abc.manual", abc.Body), ExpectedOverride: ResourceKit.Sha256Pin(abc.Sha256, abc.Body.Length));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d, options);

        Assert.Multiple(() =>
        {
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "sha256 override matches the oracle digest (S10.4)");
            Assert.That(handler.Calls, Is.EqualTo(0), "manual supply makes no request (S10.4, S8.4)");
            Assert.That(temp.CacheFilesNamed("abc.txt"), Has.Count.EqualTo(1), "registered in the cache");
            Assert.That(new ResourceCache(temp.CacheRoot).TryGetVerified(d, options.ExpectedOverride), Is.Not.Null, "and found by the cache afterwards");
        });
    }

    // M25 - a wrong digest is rejected and nothing is registered.
    [Test]
    public async Task FetchAsync_ManualPathWithWrongSha256_ThrowsIntegrity_NothingRegistered()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt");
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("must not be called"));
        var options = new ResourceFetchOptions(ManualPath: temp.Write("abc.manual", ResourceKit.FlipBit(abc.Body)),
            ExpectedOverride: ResourceKit.Sha256Pin(abc.Sha256, abc.Body.Length));

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d, options), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "digest mismatch (S10.4)");

        Assert.Multiple(() =>
        {
            Assert.That(temp.CacheFilesNamed("abc.txt"), Is.Empty, "nothing registered (INV-2)");
            Assert.That(handler.Calls, Is.EqualTo(0), "no request");
        });
    }

    // M25 - a non-existent path is a FileNotFoundException naming that path.
    [Test]
    public async Task FetchAsync_ManualPathMissing_ThrowsFileNotFound_NamingThePath()
    {
        using var temp = new TempDir();
        string missing = Path.Combine(temp.Path, "does-not-exist.bin");
        var d = ResourceKit.Descriptor("abc.txt", "https://data.example.test/abc.txt");
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("must not be called"));

        var ex = Assert.CatchAsync<FileNotFoundException>(() => FetchKit.Fetcher(temp, handler).FetchAsync(d, new ResourceFetchOptions(ManualPath: missing)));

        Assert.That(ex!.Message, Does.Contain(missing), "the error names the path the user supplied (S10.4)");
        await Task.CompletedTask;
    }

    #endregion

    #region FetchAsync - licence gate and auth wall

    // M26 - a cosmic.* descriptor never reaches the handler: the licence error comes first (Evidence S8.1, S8.4; INV-7).
    [Test]
    public async Task FetchAsync_CosmicWithoutManualPath_ThrowsLicence_ZeroHandlerCalls()
    {
        using var temp = new TempDir();
        var cosmic = ResourceCatalog.All.First(d => d.Id.StartsWith("cosmic.", StringComparison.Ordinal));
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("COSMIC must never be requested"));

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(cosmic), NUnit.Framework.Throws.InstanceOf<ResourceLicenceException>(), "registration-only data (S8.1)");

        Assert.That(handler.Calls, Is.EqualTo(0), "INV-7: the gate fires before any request (S8.4)");
    }

    // M26 - the same descriptor works with a manually downloaded file (the user accepted the licence on the publisher's site).
    [Test]
    public async Task FetchAsync_CosmicWithManualPath_Works()
    {
        using var temp = new TempDir();
        var cosmic = ResourceCatalog.All.First(d => d.Id.StartsWith("cosmic.", StringComparison.Ordinal));
        var abc = ResourceKit.Digest("abc");
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("COSMIC must never be requested"));
        var options = new ResourceFetchOptions(ManualPath: temp.Write("cosmic.manual", abc.Body), ExpectedOverride: ResourceKit.Sha256Pin(abc.Sha256, abc.Body.Length));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(cosmic, options);

        Assert.Multiple(() =>
        {
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "manual supply is the only COSMIC route (S8.4)");
            Assert.That(handler.Calls, Is.EqualTo(0), "no request");
        });
    }

    // M27 - COSMIC-style auth wall: 302 to /cosmic/login, then 200 text/html for a non-HTML resource must fail and cache nothing (Evidence S8.2).
    [Test]
    public async Task FetchAsync_RedirectToLoginPageHtml_Fails_NothingCached()
    {
        using var temp = new TempDir();
        byte[] html = Encoding.UTF8.GetBytes("<html><body>Please log in to COSMIC</body></html>");
        var handler = ScriptedHandler.Sequence(
            _ => Reply.Redirect("https://data.example.test/cosmic/login"),
            _ => Reply.Full(html, contentType: "text/html; charset=utf-8"));
        var d = ResourceKit.Descriptor("sample.tsv.gz", "https://data.example.test/files/sample.tsv.gz", null, ResourceKit.Md5Pin(ResourceKit.Digest("abc").Md5));

        var ex = Assert.CatchAsync<IOException>(() => FetchKit.Fetcher(temp, handler).FetchAsync(d));

        Assert.Multiple(() =>
        {
            Assert.That(ex, Is.InstanceOf<ResourceDownloadException>().Or.InstanceOf<ResourceIntegrityException>(), "HTTP 200 is not file success (Evidence S8.2, pitfall 1)");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "no final file");
            Assert.That(temp.Partials(), Is.Empty, "no .partial");
        });
        await Task.CompletedTask;
    }

    // M27 - the same wall when the descriptor publishes no checksum at all: an HTML page for a non-HTML file is still refused (S8.2).
    [Test]
    public async Task FetchAsync_HtmlBodyForBinaryResourceWithoutChecksum_Fails()
    {
        using var temp = new TempDir();
        byte[] html = Encoding.UTF8.GetBytes("<!DOCTYPE html><html><head><title>Login</title></head></html>");
        var handler = ScriptedHandler.Always(_ => Reply.Full(html, contentType: "text/html"));
        var d = ResourceKit.Descriptor("sample.tsv.gz", "https://data.example.test/files/sample.tsv.gz");

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d), NUnit.Framework.Throws.InstanceOf<IOException>(), "Evidence S8.2: a login page is not the file");

        Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "nothing cached");
    }

    #endregion

    #region FetchAsync - cache hit, corruption, forced refresh

    // M32 - an already cached verified file is returned with zero handler calls (online mode).
    [Test]
    public async Task FetchAsync_CacheHit_ReturnsVerifiedWithoutHandler()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        var cache = new ResourceCache(temp.CacheRoot);
        cache.Register(d, temp.Write("b.src", B256.Body), d.Checksum);
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("a verified cache entry needs no request"));

        var result = await new ResourceFetcher(cache, handler.CreateClient()).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(0), "S11.5: cache hit, no request");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "digest = pin");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "oracle bytes256");
        });
    }

    // M33 - a corrupted cache entry raises and is not replaced; Force=true re-downloads and replaces it.
    [Test]
    public async Task FetchAsync_CorruptCache_ThrowsIntegrity_ForceReplaces()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        var cache = new ResourceCache(temp.CacheRoot);
        string path = cache.Register(d, temp.Write("b.src", B256.Body), d.Checksum);
        File.WriteAllBytes(path, ResourceKit.FlipBit(B256.Body));
        var good = ScriptedHandler.Always(_ => Reply.Full(B256.Body, Reply.StrongEtag, acceptRanges: "bytes"));
        var fetcher = new ResourceFetcher(cache, good.CreateClient());

        await Assert.ThatAsync(() => fetcher.FetchAsync(d), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "S11.5: a corrupt cache entry is reported, not silently replaced");
        Assert.That(good.Calls, Is.EqualTo(0), "no silent re-download without Force");

        var result = await fetcher.FetchAsync(d, new ResourceFetchOptions(Force: true));

        Assert.Multiple(() =>
        {
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "Force=true re-downloads and replaces (S11.5)");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "the replacement is verified");
            Assert.That(temp.Partials(), Is.Empty, "no .partial left after the atomic replace");
        });
    }

    // M34 / INV-3 - Force=true with a server returning bad bytes leaves the old verified file byte-identical.
    [Test]
    public async Task FetchAsync_ForceWithBadBytes_KeepsOldFileByteIdentical()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        var cache = new ResourceCache(temp.CacheRoot);
        string path = cache.Register(d, temp.Write("b.src", B256.Body), d.Checksum);
        var bad = ScriptedHandler.Always(_ => Reply.Full(ResourceKit.FlipBit(B256.Body), Reply.StrongEtag, acceptRanges: "bytes"));

        await Assert.ThatAsync(() => new ResourceFetcher(cache, bad.CreateClient()).FetchAsync(d, new ResourceFetchOptions(Force: true)),
            NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "bad refresh bytes (S11.5)");

        Assert.Multiple(() =>
        {
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(B256.Body), "INV-3: a failed refresh leaves the destination unchanged (datacache S11.3, S11.5)");
            Assert.That(temp.Partials(), Is.Empty, "the failed refresh leaves no .partial");
        });
    }

    #endregion

    #region FetchAsync - checksum from the response, unverified resources

    // S1 - gnomAD publishes a base64 md5 in x-goog-hash; a body that matches verifies (Evidence S6.3).
    [Test]
    public async Task FetchAsync_GoogHashHeader_VerifiesBody()
    {
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "goog_hash", "synthetic_abc");
        byte[] body = Convert.FromHexString(row.GetProperty("body_hex").GetString()!);
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => Reply.Full(body).With("x-goog-hash", row.GetProperty("header").GetString()!));
        var d = ResourceKit.Descriptor("abc.vcf.bgz", "https://data.example.test/gnomad/abc.vcf.bgz", body.Length);

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "x-goog-hash md5 equals the body md5 (S6.3, oracle goog_hash)");
    }

    // S1 - a body that does not match the x-goog-hash md5 is rejected.
    [Test]
    public async Task FetchAsync_GoogHashHeaderMismatch_ThrowsIntegrity()
    {
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "goog_hash", "synthetic_abc");
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => Reply.Full(ResourceKit.Digest("vcf").Body).With("x-goog-hash", row.GetProperty("header").GetString()!));
        var d = ResourceKit.Descriptor("abc.vcf.bgz", "https://data.example.test/gnomad/abc.vcf.bgz");

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, handler).FetchAsync(d), NUnit.Framework.Throws.InstanceOf<ResourceIntegrityException>(), "header md5 of 'abc' vs body of the vcf row (S6.3)");

        Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "INV-2");
    }

    // S5 - IEDB style: no Content-Length, no ETag, no Accept-Ranges, no published checksum -> the file is delivered but reported Unverified (Evidence S9.2-3).
    [Test]
    public async Task FetchAsync_IedbStyleWithoutChecksum_IsUnverified()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var handler = ScriptedHandler.Always(_ => Reply.Full(abc.Body, declareLength: false));
        var d = ResourceKit.Descriptor("iedb.zip", "https://data.example.test/iedb.zip", null, null, rangeResume: false);

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Unverified), "no checksum published (Evidence S9.3): INV-2 allows Unverified by design");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(abc.Body), "bytes delivered");
        });
    }

    // S5 - the same server with a caller-supplied pin verifies.
    [Test]
    public async Task FetchAsync_IedbStyleWithCallerPin_IsVerified()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        var handler = ScriptedHandler.Always(_ => Reply.Full(abc.Body, declareLength: false));
        var d = ResourceKit.Descriptor("iedb.zip", "https://data.example.test/iedb.zip", null, null, rangeResume: false);

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d, new ResourceFetchOptions(ExpectedOverride: ResourceKit.Sha256Pin(abc.Sha256, abc.Body.Length)));

        Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "caller pin = oracle sha256 of 'abc' (Evidence S9.3)");
    }

    // S5 - IEDB ignores Range (200): after a dropped transfer the retry restarts from byte 0 and still ends with exactly the body.
    [Test]
    public async Task FetchAsync_IedbStyleAfterDroppedTransfer_RestartsFromZero()
    {
        using var temp = new TempDir();
        var d = ResourceKit.Descriptor("iedb.bin", "https://data.example.test/iedb.bin", null, ResourceKit.Md5Pin(B256.Md5), rangeResume: false);
        var seed = ScriptedHandler.Always(_ => Reply.Truncated(B256.Body, 100, CutMode.Throw, acceptRanges: null));
        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, seed).FetchAsync(d), NUnit.Framework.Throws.Exception);
        var retry = ScriptedHandler.Always(_ => Reply.Full(B256.Body, declareLength: false));

        var result = await FetchKit.Fetcher(temp, retry).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(retry.Requests.All(r => r.Range is null), Is.True, "INV-6: unknown size and no validator -> never a ranged request (S9.2, S11.1)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final file is exactly the body, not partial + body (INV-9)");
        });
    }

    #endregion

    #region FetchAsync - edge cases (SHOULD)

    // S8 - declared size larger than the free space: early IOException, nothing written, no request (injected probe, assumption A2).
    [Test]
    public async Task FetchAsync_InsufficientFreeSpace_ThrowsIOException_NothingWritten()
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => throw new InvalidOperationException("the disk precheck must fire before any request"));
        var fetcher = new ResourceFetcher(new ResourceCache(temp.CacheRoot), handler.CreateClient(), freeSpaceProbe: _ => 100L);
        var d = ResourceKit.Descriptor("big.bin", "https://data.example.test/big.bin", 29552227779L);

        await Assert.ThatAsync(() => fetcher.FetchAsync(d), NUnit.Framework.Throws.InstanceOf<IOException>(), "29.5 GB declared against 100 free bytes (Evidence S5.2 size)");

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(0), "early failure: no request");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "nothing written (final)");
            Assert.That(temp.Partials(), Is.Empty, "nothing written (partial)");
        });
    }

    // S9 - a 404 (for example an old release name that moved, Evidence S1.1, S3.1) is a clear ResourceDownloadException, not a silent miss.
    [Test]
    public async Task FetchAsync_NotFound_ThrowsDownloadExceptionMentioning404()
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Always(_ => Reply.Status(404));
        var d = ResourceKit.Descriptor("gone.bin", "https://data.example.test/release_1/gone.bin", 10, ResourceKit.Md5Pin(ResourceKit.Digest("abc").Md5));

        var ex = Assert.CatchAsync<ResourceDownloadException>(() => FetchKit.Fetcher(temp, handler).FetchAsync(d));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.Contain("404"), "RFC 9110 15.5.5: the status is named (S1.1 alias pitfall)");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "nothing cached");
        });
        await Task.CompletedTask;
    }

    // S10 - two concurrent fetches of one resource download once (in-process per-resource lock, assumption A3).
    [Test]
    public async Task FetchAsync_TwoConcurrentFetches_OneDownload()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        var handler = ScriptedHandler.Always(_ => Reply.Slow(B256.Body, 150, Reply.StrongEtag));
        var fetcher = FetchKit.Fetcher(temp, handler);

        var results = await Task.WhenAll(fetcher.FetchAsync(d), fetcher.FetchAsync(d));

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(1), "S11.5 per-resource lock: the second caller waits and takes the cache hit");
            Assert.That(results[0].Path, Is.EqualTo(results[1].Path), "one file");
            Assert.That(File.ReadAllBytes(results[0].Path), Is.EqualTo(B256.Body), "a single valid file");
        });
    }

    // S12 - the IMGT manifest names Alignments_Rel_3660.zip while the release is 3.63.0: surfaced as a warning, not reconciled (Evidence S7.1).
    [Test]
    public async Task FetchAsync_ImgtManifestReleaseMismatch_SurfacedAsWarning()
    {
        using var temp = new TempDir();
        var abc = ResourceKit.Digest("abc");
        string manifest = $"MD5 (Allelelist.txt) = {abc.Md5}\nMD5 (Alignments_Rel_3660.zip) = {ResourceKit.Digest("fasta").Md5}\n";
        var handler = ScriptedHandler.Routes(new Dictionary<string, Func<HttpRequestMessage, HttpResponseMessage>>
        {
            ["/hla/Allelelist.txt"] = _ => Reply.Full(abc.Body),
            ["/hla/md5checksum.txt"] = _ => Reply.Text(manifest),
        });
        var d = ResourceKit.Descriptor("Allelelist.txt", "https://data.example.test/hla/Allelelist.txt", abc.Body.Length, null, ChecksumFormat.Tagged,
            "https://data.example.test/hla/md5checksum.txt", id: "test.imgthla", release: "3.63.0");

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "the file itself verifies");
            Assert.That(result.Release, Is.EqualTo("3.63.0"), "the release is not reconciled with the manifest's file name");
            Assert.That(string.Join("|", result.Warnings), Does.Contain("3660"), "Evidence S7.1: Alignments_Rel_3660.zip vs 3.63.0 is a warning (assumed ResourceFile.Warnings)");
        });
    }

    #endregion

    #region Real-network smoke (COULD)

    // C6 - HEAD of the two published files; excluded from the fast tier (Explicit + category). The only test that touches a network.
    [Test, Explicit("real network smoke (C6); never part of the fast tier"), Category("RealNetwork")]
    public async Task RealNetwork_HeadOfGencodeTrnaAndImgtProt_Succeeds()
    {
        using var http = new HttpClient();
        http.DefaultRequestHeaders.UserAgent.ParseAdd("Seqeron-review/1.0");
        foreach (string url in new[]
        {
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.tRNAs.gtf.gz",
            "https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla_prot.fasta",
        })
        {
            using var response = await http.SendAsync(new HttpRequestMessage(HttpMethod.Head, url));
            Assert.That(response.IsSuccessStatusCode, Is.True, $"HEAD {url} (Evidence S1, S7)");
        }
    }

    #endregion
}
