// DATA-RESOURCES-001 - self-check of the test double Helpers/ScriptedHandler.cs against the oracle `server` rows
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md (S7.4 live IMGT transcript)
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md (section 4, "Test helper")
// Source: RFC 9110 14.1.2 (Range), 13.1.5 (If-Range), 14.2, 14.4 - https://www.rfc-editor.org/rfc/rfc9110.txt
//
// The RangeServerModel is what every resume test trusts; this fixture proves it reproduces all 14 oracle `server` rows
// (status, Content-Range, body length) so a wrong model cannot make a wrong implementation look right.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ScriptedHandler_Tests
{
    // The model answers each oracle row exactly as RFC 9110 prescribes (size 14965890, strong ETag as in the live transcript).
    [Test]
    public async Task RangeServerModel_ReproducesEveryOracleServerRow()
    {
        var rows = ResourceKit.Rows(ResourceKit.RangeCorpus, "server");
        Assert.That(rows, Has.Count.EqualTo(14), "oracle server has 14 rows");
        byte[] body = new byte[14965890];
        var model = new RangeServerModel(body, Reply.StrongEtag);

        foreach (var row in rows)
        {
            using var request = new HttpRequestMessage(HttpMethod.Get, "https://data.example.test/x");
            string? range = ResourceKit.Str(row, "range");
            string? ifRange = ResourceKit.Str(row, "ifRange");
            if (range is not null) request.Headers.TryAddWithoutValidation("Range", range);
            if (ifRange is not null) request.Headers.TryAddWithoutValidation("If-Range", ifRange);

            using var response = model.Respond(request);
            string why = $"RFC 9110 row Range '{range ?? "<none>"}' If-Range '{ifRange ?? "<none>"}'";

            Assert.That((int)response.StatusCode, Is.EqualTo(row.GetProperty("status").GetInt32()), why + ": status");
            response.Content.Headers.TryGetValues("Content-Range", out var cr);
            Assert.That(cr?.SingleOrDefault(), Is.EqualTo(ResourceKit.Str(row, "contentRange")), why + ": Content-Range");
            long length = (await response.Content.ReadAsByteArrayAsync()).Length;
            Assert.That(length, Is.EqualTo(row.GetProperty("length").GetInt64()), why + ": body length");
        }
    }

    // The handler records every hop, including those of a followed redirect.
    [Test]
    public async Task ScriptedHandler_RecordsRedirectHops()
    {
        var handler = ScriptedHandler.Sequence(_ => Reply.Redirect("https://other.example.test/y"), _ => Reply.Full([1, 2, 3]));
        using var client = handler.CreateClient();

        using var response = await client.GetAsync("https://data.example.test/x");

        Assert.Multiple(() =>
        {
            Assert.That(handler.Calls, Is.EqualTo(2), "302 + final answer");
            Assert.That(handler.Requests[1].Uri.Host, Is.EqualTo("other.example.test"), "second hop went to the Location host");
            Assert.That(response.RequestMessage!.RequestUri!.Host, Is.EqualTo("other.example.test"), "the final response reports the final URL");
        });
    }
}
