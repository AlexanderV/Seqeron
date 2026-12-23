// DATA-RESOURCES-001 - Resource provider layer: FetchAsync resumable ranged download (RFC 9110 range semantics)
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md (S7.4 live IMGT transcript, S9.2 IEDB, S10.5 GitHub redirects, S11.1-11.3 datacache resume)
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: RFC 9110 HTTP Semantics 13.1.5 (If-Range), 14.1.2 (Range), 14.2, 14.3, 14.4 (Content-Range), 15.3.7, 15.5.17 -
//         https://www.rfc-editor.org/rfc/rfc9110.txt ; datacache 2.0.0 resume.py (Apache-2.0) - https://pypi.org/project/datacache/
//         Oracle: tools/review/oracles/B29/data_resources_oracle.py (`server` rows implemented by Helpers/ScriptedHandler.cs RangeServerModel)
//
// A resumable partial is produced behaviourally: a first run whose body dies after N bytes (INV-12: no file-name spelling is assumed).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ResourceFetcher_FetchAsync_Resume_Tests
{
    private static readonly DigestRow B256 = FetchKit.B256;
    private const string Etag = Reply.StrongEtag;

    #region Request shape on the wire

    // M12 - a 100-byte partial with a strong ETag is resumed with `Range: bytes=100-` and `If-Range: "<etag>"`.
    [Test]
    public async Task FetchAsync_PartialWithStrongEtag_SendsRangeAndIfRange()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag));

        await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].Range, Is.EqualTo("bytes=100-"), "RFC 9110 14.1.2: open-ended range from the partial length (S11.2)");
            Assert.That(handler.Requests[0].IfRange, Is.EqualTo(Etag), "RFC 9110 13.1.5: the stored strong ETag is the If-Range validator");
        });
        FetchKit.AssertNoOrphanIfRange(handler);
    }

    // M12 - without a partial neither header is sent (the very first request of a fresh download).
    [Test]
    public async Task FetchAsync_NoPartial_SendsNeitherRangeNorIfRange()
    {
        using var temp = new TempDir();
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag));

        await FetchKit.Fetcher(temp, handler).FetchAsync(FetchKit.B256Descriptor());

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests, Has.Count.EqualTo(1), "one request");
            Assert.That(handler.Requests[0].Range, Is.Null, "no partial, no Range (RFC 9110 14.2)");
            Assert.That(handler.Requests[0].IfRange, Is.Null, "INV-4: no If-Range without Range");
        });
    }

    // M12 / S7 - a weak stored ETag is never sent in If-Range (RFC 9110 13.1.5 MUST NOT); with no pinned sha256 the download restarts in full.
    [Test]
    public async Task FetchAsync_WeakEtagWithoutPinnedSha256_FullDownload_NoIfRange()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, "W/\"x\"");
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, "W/\"x\""));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests.All(r => r.IfRange is null), Is.True, "RFC 9110 13.1.5: a weak entity tag MUST NOT be used in If-Range");
            Assert.That(handler.Requests.All(r => r.Range is null), Is.True, "no strong ETag and no pinned sha256: no ranged request (S11.1/11.3)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "full download from 0 ends correct");
        });
        FetchKit.AssertNoOrphanIfRange(handler);
    }

    // S7 - a weak ETag with a pinned sha256 may resume (the digest guards integrity, S11.3) but still sends no If-Range.
    [Test]
    public async Task FetchAsync_WeakEtagWithPinnedSha256_RangeButNoIfRange()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor(pin: ResourceKit.Sha256Pin(B256.Sha256, 256));
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, "W/\"x\"");
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, "W/\"x\""));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].Range, Is.EqualTo("bytes=100-"), "pinned sha256 makes the resume safe (datacache S11.3)");
            Assert.That(handler.Requests[0].IfRange, Is.Null, "RFC 9110 13.1.5: weak ETag never in If-Range");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
        });
    }

    #endregion

    #region Accepting, discarding and restarting

    // M14 - 206 with `bytes 100-(N-1)/N`: appended, one request, final digest = oracle.
    [Test]
    public async Task FetchAsync_Server206Resume_AppendsInOneRequest()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(1), "RFC 9110 14.2: a single ranged request completes the file");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "partial + 206 body = whole body (oracle bytes256, md5 " + B256.Md5 + ")");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "digest verified against the oracle md5 pin");
            Assert.That(temp.Partials(), Is.Empty, "partial consumed");
        });
    }

    // M16 - a 206 whose Content-Range starts at 0 (not the offset) is never appended: partial discarded, one fresh request without Range.
    [Test]
    public async Task FetchAsync_Server206WrongStart_DiscardsAndRestartsFromZero()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Sequence(
            _ => Reply.Partial(B256.Body, 0, 255, contentRange: "bytes 0-255/256", etag: Etag),
            _ => Reply.Full(B256.Body, Etag, acceptRanges: "bytes"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].Range, Is.EqualTo("bytes=100-"), "first attempt is the resume");
            Assert.That(handler.Calls, Is.EqualTo(2), "RFC 9110 14.4 / INV-5: wrong Content-Range -> discard, one fresh request");
            Assert.That(handler.Requests[1].Range, Is.Null, "the restart carries no Range");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "the wrong bytes were never appended (INV-5)");
        });
        FetchKit.AssertNoOrphanIfRange(handler);
    }

    // M17 - stale If-Range (server model row 3: validator mismatch) gets 200 with the full body: the partial is truncated, not extended.
    [Test]
    public async Task FetchAsync_StaleValidator_Server200_ReplacesPartialWithFullBody()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, "\"a-newer-version\""));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].IfRange, Is.EqualTo(Etag), "the stale validator was sent (RFC 9110 13.1.5)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "RFC 9110 13.1.5/14.2: 200 = whole body, final is exactly the body, not partial + body (INV-9)");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), "digest verified");
        });
    }

    // M17 - IEDB-style server that ignores Range altogether (RFC 9110 14.2 MAY, Evidence S9.2): 200 replaces the partial.
    [Test]
    public async Task FetchAsync_ServerIgnoresRange_Server200_ReplacesPartialWithFullBody()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag, honorRange: false));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(1), "a 200 to a ranged request is accepted as the full body (S11.2)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "partial truncated, not extended (RFC 9110 14.2)");
        });
    }

    // M18 - 416 `bytes */N` to the ranged request: partial discarded, new request from 0 without Range.
    [Test]
    public async Task FetchAsync_Server416_DiscardsPartialAndRestartsWithoutRange()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Sequence(
            _ => Reply.Status(416, contentRange: "bytes */256"),
            _ => Reply.Full(B256.Body, Etag, acceptRanges: "bytes"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].Range, Is.EqualTo("bytes=100-"), "the resume attempt");
            Assert.That(handler.Requests[1].Range, Is.Null, "RFC 9110 15.5.17 / datacache S11.2: 416 -> restart without Range");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
        });
    }

    // M19 - only Last-Modified known and no pinned sha256 (NCBI case, Evidence S4.1): the retry is a full download, never ranged.
    [Test]
    public async Task FetchAsync_OnlyLastModified_NoPinnedSha256_NeverRanges()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        const string lm = "Thu, 15 Oct 2026 15:00:53 GMT";
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, etag: null, lastModified: lm);
        var handler = ScriptedHandler.Always(_ => Reply.Full(B256.Body, lastModified: lm, acceptRanges: "bytes"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests.All(r => r.Range is null), Is.True, "datacache S11.1/11.3: no strong ETag and no pinned sha256 -> no resume");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "full download from 0 ends correct");
        });
        FetchKit.AssertNoOrphanIfRange(handler);
    }

    // M19 / INV-6 - unknown declared size: no ranged request even with a strong ETag.
    [Test]
    public async Task FetchAsync_UnknownSize_NeverRanges()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor(size: null);
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag);
        var handler = ScriptedHandler.Always(_ => Reply.Full(B256.Body, Etag, acceptRanges: "bytes"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests.All(r => r.Range is null), Is.True, "INV-6: ranging needs a known size (S11.1)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
        });
    }

    // M21 - a body shorter than declared (connection closes early): IOException, partial kept with the received bytes, no final file; the next run resumes.
    [Test]
    public async Task FetchAsync_ShortBody_KeepsPartial_NextRunResumes()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        var shortRun = ScriptedHandler.Always(_ => Reply.Truncated(B256.Body, 100, CutMode.Eof, Etag));

        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, shortRun).FetchAsync(d), NUnit.Framework.Throws.InstanceOf<IOException>(), "S11.2: incomplete download is an error");

        var partials = temp.Partials();
        Assert.Multiple(() =>
        {
            Assert.That(partials, Has.Count.EqualTo(1), "the received bytes stay as a resumable partial");
            Assert.That(File.ReadAllBytes(partials[0]), Is.EqualTo(B256.Body.AsSpan(0, 100).ToArray()), "exactly the 100 received bytes");
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "never at the final name (INV-2)");
        });

        var resume = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag));
        var result = await FetchKit.Fetcher(temp, resume).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(resume.Requests[0].Range, Is.EqualTo("bytes=100-"), "M12 shape: the second run resumes");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "and succeeds");
        });
    }

    #endregion

    #region Accept-Ranges

    // S6 - Accept-Ranges: none recorded on the first response: the retry makes no ranged request (RFC 9110 14.3).
    [Test]
    public async Task FetchAsync_AcceptRangesNone_NoRangedRequest()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag, acceptRanges: "none");
        var handler = ScriptedHandler.Always(_ => Reply.Full(B256.Body, Etag, acceptRanges: "none"));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests.All(r => r.Range is null), Is.True, "RFC 9110 14.3: the server said it does not support ranges");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
        });
    }

    // S6 - an absent Accept-Ranges header with a strong ETag does not forbid the ranged retry (RFC 9110 14.3).
    [Test]
    public async Task FetchAsync_AcceptRangesAbsent_StrongEtag_StillRanges()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        await FetchKit.SeedPartialAsync(temp, d, B256.Body, 100, Etag, acceptRanges: null);
        var handler = ScriptedHandler.Serving(new RangeServerModel(B256.Body, Etag, advertiseRanges: false));

        var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

        Assert.Multiple(() =>
        {
            Assert.That(handler.Requests[0].Range, Is.EqualTo("bytes=100-"), "absence is not a refusal (RFC 9110 14.3)");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
        });
    }

    #endregion

    #region Redirects and cancellation

    // M31 - a 302 to another host (GitHub signed-URL style) is followed; validators come from the final response; the signed URL is not stored as identity.
    [Test]
    public async Task FetchAsync_RedirectToSignedUrl_FollowsAndTakesValidatorsFromFinalResponse()
    {
        using var temp = new TempDir();
        var d = ResourceKit.Descriptor("bytes256.bin", "https://github.example.test/releases/bytes256.bin", 256, ResourceKit.Md5Pin(B256.Md5));
        const string signed = "https://objects.signed-host.test/blob/abc?sig=SECRETSIGNATURE123";
        var firstRun = ScriptedHandler.Sequence(
            _ => Reply.Redirect(signed),
            _ => Reply.Truncated(B256.Body, 100, CutMode.Throw, Etag));
        await Assert.ThatAsync(() => FetchKit.Fetcher(temp, firstRun).FetchAsync(d), NUnit.Framework.Throws.Exception, "the signed download dies after 100 bytes");
        var model = new RangeServerModel(B256.Body, Etag);
        var secondRun = ScriptedHandler.Always(req => req.RequestUri!.Host == "github.example.test" ? Reply.Redirect(signed) : model.Respond(req));

        var result = await FetchKit.Fetcher(temp, secondRun).FetchAsync(d);

        var last = secondRun.Requests[^1];
        Assert.Multiple(() =>
        {
            Assert.That(last.Uri.Host, Is.EqualTo("objects.signed-host.test"), "the redirect was followed to the other host (S10.5)");
            Assert.That(last.Range, Is.EqualTo("bytes=100-"), "the resume range is carried through the redirect");
            Assert.That(last.IfRange, Is.EqualTo(Etag), "the validator stored from the FINAL response of the first run (S10.5)");
            Assert.That(result.FinalUrl!.Host, Is.EqualTo("objects.signed-host.test"), "FinalUrl reports where the bytes came from");
            Assert.That(File.ReadAllBytes(result.Path), Is.EqualTo(B256.Body), "final correct");
            Assert.That(temp.AllCacheText(), Does.Not.Contain("signed-host").And.Not.Contain("SECRETSIGNATURE123"), "INV-11: cache metadata keeps the descriptor URL, never the signed redirect target");
        });
    }

    // S11 - a cancelled token: OperationCanceledException, no final file, the resumable partial remains.
    [Test]
    public async Task FetchAsync_Cancelled_NoFinalFile_PartialRemains()
    {
        using var temp = new TempDir();
        var d = FetchKit.B256Descriptor();
        using var cts = new CancellationTokenSource();
        var handler = ScriptedHandler.Always(_ => Reply.Truncated(B256.Body, 100, CutMode.Eof, Etag, atCut: cts.Cancel, observe: cts.Token));

        Assert.CatchAsync<OperationCanceledException>(() => FetchKit.Fetcher(temp, handler).FetchAsync(d, ct: cts.Token), "RFC-independent: cooperative cancellation");

        Assert.Multiple(() =>
        {
            Assert.That(temp.CacheFilesNamed(d.FileName), Is.Empty, "S11.5: no final file after a cancel");
            Assert.That(temp.Partials(), Has.Count.EqualTo(1), "the bytes received so far stay as a resumable partial");
        });
        await Task.CompletedTask;
    }

    #endregion

    #region Server-model table (oracle `server` rows)

    // M35 - for every oracle `server` row answered 206 simulate a partial of `start` bytes (clamped to the 600-byte synthetic body) and resume against the server model.
    [Test]
    public async Task FetchAsync_ResumeAgainstEveryOracleServer206Row_FinalDigestEqualsWholeBody()
    {
        byte[] body = ResourceKit.SyntheticBody(600);
        string sha = ResourceKit.ReferenceSha256(body);
        var rows = ResourceKit.Rows(ResourceKit.RangeCorpus, "server").Where(r => r.GetProperty("status").GetInt32() == 206).ToList();
        Assert.That(rows, Has.Count.EqualTo(7), "oracle server has 7 rows answered 206");

        foreach (var row in rows)
        {
            int start = (int)Math.Min(row.GetProperty("start").GetInt64(), body.Length - 1);
            string why = $"RFC 9110 14.1.2 row range '{ResourceKit.Str(row, "range")}', partial of {start} bytes";
            using var temp = new TempDir();
            var d = ResourceKit.Descriptor("synthetic.bin", "https://data.example.test/synthetic.bin", body.Length, ResourceKit.Sha256Pin(sha, body.Length));
            if (start > 0) await FetchKit.SeedPartialAsync(temp, d, body, start, Etag);
            var handler = ScriptedHandler.Serving(new RangeServerModel(body, Etag));

            var result = await FetchKit.Fetcher(temp, handler).FetchAsync(d);

            Assert.That(ResourceKit.ReferenceSha256(File.ReadAllBytes(result.Path)), Is.EqualTo(sha), why + ": final digest = digest of the whole body (BCL sha256 = hashlib)");
            Assert.That(result.Status, Is.EqualTo(ChecksumStatus.Verified), why);
        }
    }

    #endregion
}
