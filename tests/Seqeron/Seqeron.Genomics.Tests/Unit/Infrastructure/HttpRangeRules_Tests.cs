// DATA-RESOURCES-001 - Resource provider layer: pure RFC 9110 range / validator rules (no I/O)
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: RFC 9110 HTTP Semantics, 8.8.3.2 (strong comparison), 13.1.5 (If-Range), 14.2, 14.3, 14.4 (Content-Range), 15.3.7, 15.5.17
//         https://www.rfc-editor.org/rfc/rfc9110.txt ; datacache 2.0.0 resume.py (S11)
//         Oracle: tools/review/oracles/B29/data_resources_oracle.py (hand-coded RFC tables: strong_compare, content_range, plan, response)
//
// Assumed shape of the result types (the TestSpec names them without listing members): ContentRangeInfo exposes
// Syntax, First, Last, Complete, Valid (oracle column names); ResumePlan exposes Mode (Full|Range), Range, IfRange;
// ResponseAction is an enum whose names are the oracle strings without underscores (Append, DiscardRestart, ReplaceWithFull, Fail).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class HttpRangeRules_Tests
{
    private static List<JsonElement> Table(string kind) => ResourceKit.Rows(ResourceKit.RangeCorpus, kind);

    private static string Normalize(string s) => s.Replace("_", string.Empty).ToLowerInvariant();

    #region StrongEquals(string, string)

    // C5 - RFC 9110 8.8.3.2 table: two entity tags are strongly equal only if neither is weak and the opaque tags match.
    [Test]
    public void StrongEquals_Rfc9110Table_AllRows()
    {
        var rows = Table("strong_compare");
        Assert.That(rows, Has.Count.EqualTo(7), "oracle strong_compare has 7 rows");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
                Assert.That(HttpRangeRules.StrongEquals(r.GetProperty("a").GetString()!, r.GetProperty("b").GetString()!), Is.EqualTo(r.GetProperty("match").GetBoolean()),
                    $"RFC 9110 8.8.3.2: {r.GetProperty("a").GetString()} vs {r.GetProperty("b").GetString()}");
        });
    }

    // C5 - the two cases the TestSpec names explicitly.
    [Test]
    public void StrongEquals_WeakVsWeakIsFalse_StrongVsStrongIsTrue()
    {
        Assert.Multiple(() =>
        {
            Assert.That(HttpRangeRules.StrongEquals("W/\"1\"", "W/\"1\""), Is.False, "RFC 9110 8.8.3.2: weak/weak never matches strongly");
            Assert.That(HttpRangeRules.StrongEquals("\"1\"", "\"1\""), Is.True, "RFC 9110 8.8.3.2: identical strong tags match");
        });
    }

    #endregion

    #region ParseContentRange(string?) + AcceptsAppend(ContentRangeInfo, long, long)

    // M13 - every oracle content_range row: syntax, first, last, complete, validity, and the exact (offset, size-1, size) accept rule.
    [Test]
    public void ParseContentRange_AndAcceptsAppend_Rfc9110Table_AllRows()
    {
        var rows = Table("content_range");
        Assert.That(rows, Has.Count.EqualTo(18), "oracle content_range has 18 rows");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                string? value = ResourceKit.Str(r, "value");
                var cr = HttpRangeRules.ParseContentRange(value);
                string why = $"RFC 9110 14.4 + datacache exact-match rule, value '{value ?? "<null>"}'";
                Assert.That(cr.Syntax, Is.EqualTo(ResourceKit.Bool(r, "syntax")), why + ": syntax");
                Assert.That(cr.First, Is.EqualTo(ResourceKit.Lng(r, "first")), why + ": first-pos");
                Assert.That(cr.Last, Is.EqualTo(ResourceKit.Lng(r, "last")), why + ": last-pos");
                Assert.That(cr.Complete, Is.EqualTo(ResourceKit.Lng(r, "complete")), why + ": complete-length");
                Assert.That(cr.Valid, Is.EqualTo(ResourceKit.Bool(r, "valid")), why + ": valid");
                Assert.That(HttpRangeRules.AcceptsAppend(cr, r.GetProperty("offset").GetInt64(), r.GetProperty("expected").GetInt64()), Is.EqualTo(ResourceKit.Bool(r, "accept")),
                    why + ": accept at offset " + r.GetProperty("offset").GetInt64());
            }
        });
    }

    // M13 - the three headline rows of the TestSpec spelled out.
    [Test]
    public void AcceptsAppend_OnlyTheExactTailRangeIsAccepted()
    {
        const long size = 14965890;
        Assert.Multiple(() =>
        {
            Assert.That(HttpRangeRules.AcceptsAppend(HttpRangeRules.ParseContentRange("bytes 100-14965889/14965890"), 100, size), Is.True, "(offset, size-1, size) exactly");
            Assert.That(HttpRangeRules.AcceptsAppend(HttpRangeRules.ParseContentRange("bytes 101-199/14965890"), 100, size), Is.False, "first-pos != offset");
            Assert.That(HttpRangeRules.ParseContentRange("bytes 199-100/14965890").Valid, Is.False, "RFC 9110 14.4: last < first is invalid");
            Assert.That(HttpRangeRules.ParseContentRange("bytes 100-199/100").Valid, Is.False, "RFC 9110 14.4: complete-length <= last is invalid");
            var star = HttpRangeRules.ParseContentRange("bytes 100-199/*");
            Assert.That(star.Valid, Is.True, "unknown complete-length is valid syntax");
            Assert.That(HttpRangeRules.AcceptsAppend(star, 100, size), Is.False, "but an unknown total cannot be appended safely");
            var unsat = HttpRangeRules.ParseContentRange("bytes */14965890");
            Assert.That(unsat.First, Is.Null, "unsatisfied-range has no first-pos (RFC 9110 14.4)");
            Assert.That(unsat.Complete, Is.EqualTo(size), "unsatisfied-range carries the complete length");
        });
    }

    #endregion

    #region PlanRequest(long, long?, string?, string?, bool, string?)

    // M11 - every oracle plan row: Mode, Range, IfRange exactly as in the table.
    [Test]
    public void PlanRequest_OraclePlanTable_AllRows()
    {
        var rows = Table("plan");
        Assert.That(rows, Has.Count.EqualTo(13), "oracle plan has 13 rows");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var plan = HttpRangeRules.PlanRequest(r.GetProperty("offset").GetInt64(), ResourceKit.Lng(r, "expected"), ResourceKit.Str(r, "etag"),
                    ResourceKit.Str(r, "lastModified"), ResourceKit.Bool(r, "sha256Pinned"), ResourceKit.Str(r, "acceptRanges"));
                string why = $"RFC 9110 13.1.5/14.3 + datacache resume rules ('{ResourceKit.Str(r, "reason")}', offset {r.GetProperty("offset").GetInt64()})";
                Assert.That(Normalize(plan.Mode.ToString()!), Is.EqualTo(r.GetProperty("mode").GetString()), why + ": mode");
                Assert.That(plan.Range, Is.EqualTo(ResourceKit.Str(r, "range")), why + ": Range");
                Assert.That(plan.IfRange, Is.EqualTo(ResourceKit.Str(r, "ifRange")), why + ": If-Range");
            }
        });
    }

    // M11 - headline rows: strong ETag -> bytes=100- with that ETag; weak without pin -> Full; unknown size -> Full; offset >= size -> Full; Accept-Ranges none -> Full.
    [Test]
    public void PlanRequest_HeadlineCases()
    {
        const string etag = "\"e45c82-65de2506a7f7e\"";
        Assert.Multiple(() =>
        {
            var strong = HttpRangeRules.PlanRequest(100, 14965890, etag, null, false, "bytes");
            Assert.That(strong.Range, Is.EqualTo("bytes=100-"), "RFC 9110 14.1.2 open-ended range from the partial length");
            Assert.That(strong.IfRange, Is.EqualTo(etag), "RFC 9110 13.1.5: strong ETag as the If-Range validator");
            Assert.That(Normalize(HttpRangeRules.PlanRequest(100, 14965890, "W/\"x\"", null, false, "bytes").Mode.ToString()!), Is.EqualTo("full"), "weak ETag, no pinned sha256 (S11.1)");
            Assert.That(Normalize(HttpRangeRules.PlanRequest(100, null, etag, null, false, "bytes").Mode.ToString()!), Is.EqualTo("full"), "unknown size (S11.1)");
            Assert.That(Normalize(HttpRangeRules.PlanRequest(14965890, 14965890, etag, null, false, "bytes").Mode.ToString()!), Is.EqualTo("full"), "partial not shorter than size");
            Assert.That(Normalize(HttpRangeRules.PlanRequest(100, 14965890, etag, null, false, "none").Mode.ToString()!), Is.EqualTo("full"), "RFC 9110 14.3: Accept-Ranges none");
        });
    }

    // S6 - an absent Accept-Ranges header alone does not forbid a ranged request when the ETag is strong (RFC 9110 14.3: absence is not a refusal).
    [Test]
    public void PlanRequest_AcceptRangesAbsent_StrongEtag_StillRange()
    {
        var plan = HttpRangeRules.PlanRequest(100, 14965890, "\"e45c82-65de2506a7f7e\"", null, false, null);

        Assert.That(Normalize(plan.Mode.ToString()!), Is.EqualTo("range"), "RFC 9110 14.3: a server that does not advertise ranges may still honour them");
    }

    // S7 - a weak ETag is never sent as If-Range, even when a pinned sha256 makes ranging legal (RFC 9110 13.1.5 MUST NOT).
    [Test]
    public void PlanRequest_WeakEtagWithPinnedSha256_RangeWithoutIfRange()
    {
        var plan = HttpRangeRules.PlanRequest(100, 14965890, "W/\"x\"", null, true, "bytes");

        Assert.Multiple(() =>
        {
            Assert.That(Normalize(plan.Mode.ToString()!), Is.EqualTo("range"), "pinned sha256 makes the resume safe (S11.3)");
            Assert.That(plan.IfRange, Is.Null, "RFC 9110 13.1.5: a weak entity tag MUST NOT be used in If-Range");
        });
    }

    // C4 - the Last-Modified validator is used only when no ETag exists (rows with a date: ETag absent -> date, weak ETag present -> none).
    [Test]
    public void PlanRequest_LastModifiedValidator_OnlyWhenEtagAbsent()
    {
        var rows = Table("plan").Where(r => ResourceKit.Str(r, "lastModified") is not null && ResourceKit.Bool(r, "sha256Pinned")).ToList();
        Assert.That(rows, Has.Count.EqualTo(2), "oracle: two pinned rows carry a Last-Modified date");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var plan = HttpRangeRules.PlanRequest(r.GetProperty("offset").GetInt64(), ResourceKit.Lng(r, "expected"), ResourceKit.Str(r, "etag"),
                    ResourceKit.Str(r, "lastModified"), true, ResourceKit.Str(r, "acceptRanges"));
                string? expected = ResourceKit.Str(r, "etag") is null ? ResourceKit.Str(r, "lastModified") : null;
                Assert.That(plan.IfRange, Is.EqualTo(expected), "RFC 9110 13.1.5: date validator only when no ETag; oracle ifRange " + ResourceKit.Str(r, "ifRange"));
                Assert.That(plan.IfRange, Is.EqualTo(ResourceKit.Str(r, "ifRange")), "oracle plan row");
            }
        });
    }

    #endregion

    #region ClassifyResponse(long, long, int, string?)

    // M15 - every oracle response row at offset 100 of 14965890 bytes.
    [Test]
    public void ClassifyResponse_OracleTable_AllRows()
    {
        var rows = Table("response");
        Assert.That(rows, Has.Count.EqualTo(13), "oracle response has 13 rows");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var action = HttpRangeRules.ClassifyResponse(100, 14965890, r.GetProperty("status").GetInt32(), ResourceKit.Str(r, "contentRange"));
                Assert.That(Normalize(action.ToString()!), Is.EqualTo(Normalize(r.GetProperty("action").GetString()!)),
                    $"RFC 9110 14.4/15.3.7/15.5.17 + datacache: status {r.GetProperty("status").GetInt32()}, Content-Range '{ResourceKit.Str(r, "contentRange") ?? "<none>"}'");
            }
        });
    }

    // M15 - headline outcomes: 206 wrong start -> restart; 200 -> replace; 416 -> restart; 404/500/304/412 -> fail.
    [Test]
    public void ClassifyResponse_HeadlineOutcomes()
    {
        string A(int status, string? cr) => Normalize(HttpRangeRules.ClassifyResponse(100, 14965890, status, cr).ToString()!);
        Assert.Multiple(() =>
        {
            Assert.That(A(206, "bytes 100-14965889/14965890"), Is.EqualTo("append"), "exact tail range");
            Assert.That(A(206, "bytes 0-14965889/14965890"), Is.EqualTo("discardrestart"), "start != offset: never append (S11.2)");
            Assert.That(A(200, null), Is.EqualTo("replacewithfull"), "RFC 9110 14.2: server ignored the range, 200 carries the whole body");
            Assert.That(A(416, "bytes */14965890"), Is.EqualTo("discardrestart"), "RFC 9110 15.5.17");
            foreach (int s in new[] { 404, 500, 304, 412 })
                Assert.That(A(s, null), Is.EqualTo("fail"), $"status {s} is not a usable answer to a ranged request");
        });
    }

    #endregion
}
