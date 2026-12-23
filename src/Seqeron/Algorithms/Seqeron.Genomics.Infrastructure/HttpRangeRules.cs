using System.Globalization;

namespace Seqeron.Genomics.Infrastructure;

// DATA-RESOURCES-001 - the pure HTTP range / validator rules of a resumable download (no I/O).
//
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md; TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md.
// Sources: RFC 9110 "HTTP Semantics" (STD 97, June 2022), https://www.rfc-editor.org/rfc/rfc9110.txt -
//            8.8.3.2 strong comparison, 13.1.5 If-Range, 14.1.2 byte ranges, 14.2 Range, 14.3 Accept-Ranges,
//            14.4 Content-Range, 15.3.7 206 Partial Content, 15.5.17 416 Range Not Satisfiable;
//          datacache 2.0.0 resume.py (Apache-2.0), https://pypi.org/project/datacache/ (Evidence S11.1-11.3).

/// <summary>How the next request for a partially downloaded file is shaped.</summary>
public enum ResumeMode
{
    /// <summary>Request the whole representation: no <c>Range</c>, no <c>If-Range</c>.</summary>
    Full,

    /// <summary>Request the remainder with <c>Range: bytes=&lt;offset&gt;-</c> (RFC 9110 14.1.2).</summary>
    Range,
}

/// <summary>What to do with a response to a ranged request (RFC 9110 14.4, 15.3.7, 15.5.17; Evidence S11.2).</summary>
public enum ResponseAction
{
    /// <summary>A 206 whose <c>Content-Range</c> is exactly the requested tail: append its body to the partial.</summary>
    Append,

    /// <summary>Throw the partial away and request the whole representation again (wrong 206, or 416).</summary>
    DiscardRestart,

    /// <summary>A 200: the server ignored <c>Range</c>, so the body is the whole representation (RFC 9110 14.2).</summary>
    ReplaceWithFull,

    /// <summary>No usable answer to a ranged request (404, 500, 304, 412, ...).</summary>
    Fail,
}

/// <summary>
/// A parsed <c>Content-Range</c> field (RFC 9110 14.4:
/// <c>range-resp = incl-range "/" ( complete-length / "*" )</c>, <c>unsatisfied-range = "*/" complete-length</c>).
/// </summary>
/// <param name="Syntax">The value is syntactically a <c>bytes</c> Content-Range.</param>
/// <param name="First">The first-pos of the enclosed range, or <see langword="null"/> for an unsatisfied-range.</param>
/// <param name="Last">The last-pos (inclusive, RFC 9110 14.1.2), or <see langword="null"/>.</param>
/// <param name="Complete">The complete-length, or <see langword="null"/> when the server sent <c>*</c>.</param>
/// <param name="Valid">
/// <see langword="false"/> when "it contains a range-resp that has a last-pos value less than its first-pos value, or
/// a complete-length value less than or equal to its last-pos value"; such content "MUST NOT" be recombined with a
/// stored representation (RFC 9110 14.4).
/// </param>
public sealed record ContentRangeInfo(bool Syntax, long? First, long? Last, long? Complete, bool Valid);

/// <summary>The headers of the next request for a partial download.</summary>
/// <param name="Mode">Whether to range or to start over.</param>
/// <param name="Range">The <c>Range</c> field value, or <see langword="null"/> in <see cref="ResumeMode.Full"/>.</param>
/// <param name="IfRange">
/// The <c>If-Range</c> field value, or <see langword="null"/>. RFC 9110 13.1.5 forbids it without a <c>Range</c>, with
/// a weak entity tag, and with a date when an entity tag for the representation is known.
/// </param>
public sealed record ResumePlan(ResumeMode Mode, string? Range, string? IfRange);

/// <summary>
/// The RFC 9110 range rules a resumable download must obey, as pure functions of their inputs. They are separated
/// from the transfer so they can be checked against the specification's own tables.
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public static class HttpRangeRules
{
    private const string BytesUnitPrefix = "bytes ";

    /// <summary>
    /// The strong comparison function of RFC 9110 8.8.3.2: "two entity tags are equivalent if both are not weak and
    /// their opaque-tags match character-by-character". The specification's table makes <c>W/"1"</c> vs <c>W/"1"</c>
    /// a non-match.
    /// </summary>
    /// <param name="etagA">One entity tag, with its quotes.</param>
    /// <param name="etagB">The other entity tag.</param>
    /// <returns><see langword="true"/> when the two tags are strongly equal.</returns>
    public static bool StrongEquals(string? etagA, string? etagB) =>
        IsStrong(etagA) && IsStrong(etagB) && string.Equals(etagA, etagB, StringComparison.Ordinal);

    /// <summary>
    /// Parses a <c>Content-Range</c> field value (RFC 9110 14.4). An unparsable or non-<c>bytes</c> value is reported
    /// with <see cref="ContentRangeInfo.Syntax"/> <see langword="false"/>; nothing is guessed.
    /// </summary>
    /// <param name="value">The field value, or <see langword="null"/> when the header is absent.</param>
    /// <returns>The parsed field.</returns>
    public static ContentRangeInfo ParseContentRange(string? value)
    {
        var unparsable = new ContentRangeInfo(false, null, null, null, false);
        if (string.IsNullOrWhiteSpace(value)) return unparsable;

        string text = value.Trim();
        if (!text.StartsWith(BytesUnitPrefix, StringComparison.Ordinal)) return unparsable;
        string body = text[BytesUnitPrefix.Length..].Trim();

        // unsatisfied-range = "*/" complete-length (RFC 9110 14.4); 416 SHOULD carry it.
        if (body.StartsWith("*/", StringComparison.Ordinal))
            return TryParseLength(body[2..], out long unsatisfiedLength)
                ? new ContentRangeInfo(true, null, null, unsatisfiedLength, true)
                : unparsable;

        int slash = body.IndexOf('/', StringComparison.Ordinal);
        if (slash <= 0) return unparsable;

        string inclusive = body[..slash];
        string completeText = body[(slash + 1)..];
        int dash = inclusive.IndexOf('-', StringComparison.Ordinal);
        if (dash <= 0) return unparsable;
        if (!TryParseLength(inclusive[..dash], out long first) || !TryParseLength(inclusive[(dash + 1)..], out long last))
            return unparsable;

        long? complete = null;
        if (!string.Equals(completeText, "*", StringComparison.Ordinal))
        {
            if (!TryParseLength(completeText, out long parsed)) return unparsable;
            complete = parsed;
        }

        bool valid = last >= first && (complete is null || complete > last);
        return new ContentRangeInfo(true, first, last, complete, valid);
    }

    /// <summary>
    /// Whether a 206 body may be appended to a partial of <paramref name="offset"/> bytes. datacache requires the
    /// <c>Content-Range</c> to match <c>(offset, expected_size - 1, expected_size)</c> exactly (Evidence S11.2); an
    /// invalid field "MUST NOT" be recombined at all (RFC 9110 14.4), and a <c>*</c> complete-length leaves the total
    /// unknown, so it is refused too.
    /// </summary>
    /// <param name="contentRange">The parsed <c>Content-Range</c> of the 206.</param>
    /// <param name="offset">The number of bytes already on disk, i.e. the requested first-pos.</param>
    /// <param name="expectedSize">The expected complete length of the representation.</param>
    /// <returns><see langword="true"/> when appending is safe.</returns>
    public static bool AcceptsAppend(ContentRangeInfo contentRange, long offset, long expectedSize)
    {
        ArgumentNullException.ThrowIfNull(contentRange);
        return contentRange is { Syntax: true, Valid: true }
            && contentRange.First == offset
            && contentRange.Last == expectedSize - 1
            && contentRange.Complete == expectedSize;
    }

    /// <summary>
    /// Plans the next request for a partial download. A ranged request needs a known size and a trusted validator:
    /// datacache refuses to resume "when the server sends no strong ETag (without a trusted SHA-256)" and
    /// <c>validate_resume</c> requires an <c>expected_size</c> (Evidence S11.1, S11.3). RFC 9110 13.1.5 then fixes the
    /// <c>If-Range</c> value: a strong entity tag when one is known, an HTTP-date only when no entity tag exists, and
    /// never a weak entity tag. <c>Accept-Ranges: none</c> is the server saying it supports no range unit
    /// (RFC 9110 14.3), while an absent header forbids nothing.
    /// </summary>
    /// <param name="partialLength">Bytes already on disk.</param>
    /// <param name="expectedSize">The expected complete length, or <see langword="null"/> when it is unknown.</param>
    /// <param name="etag">The entity tag stored from the previous response, with quotes and any <c>W/</c> prefix.</param>
    /// <param name="lastModified">The stored <c>Last-Modified</c> value.</param>
    /// <param name="sha256Pinned">A trusted SHA-256 of the whole representation is pinned.</param>
    /// <param name="acceptRanges">The stored <c>Accept-Ranges</c> value, or <see langword="null"/> when absent.</param>
    /// <returns>The planned <c>Range</c> / <c>If-Range</c> headers.</returns>
    public static ResumePlan PlanRequest(long partialLength, long? expectedSize, string? etag,
        string? lastModified, bool sha256Pinned, string? acceptRanges)
    {
        var full = new ResumePlan(ResumeMode.Full, null, null);
        if (partialLength <= 0) return full;                                           // nothing to resume
        if (expectedSize is not long size || partialLength >= size) return full;       // unknown or already complete (S11.1)
        if (string.Equals(acceptRanges?.Trim(), "none", StringComparison.OrdinalIgnoreCase)) return full;  // RFC 9110 14.3

        bool strongEtag = IsStrong(etag);
        if (!strongEtag && !sha256Pinned) return full;                                 // Evidence S11.1, S11.3

        // RFC 9110 13.1.5: an entity tag only if strong; a date only "unless the client has no entity tag for the
        // corresponding representation", so a weak tag suppresses the date as well.
        string? ifRange = null;
        if (strongEtag) ifRange = etag;
        else if (etag is null) ifRange = NullIfBlank(lastModified);

        return new ResumePlan(ResumeMode.Range,
            string.Create(CultureInfo.InvariantCulture, $"bytes={partialLength}-"), ifRange);
    }

    /// <summary>
    /// Classifies the response to a ranged request (RFC 9110 14.4, 15.3.7, 15.5.17 and datacache's <c>_attempt</c>,
    /// Evidence S11.2): a 206 is appended only when its <c>Content-Range</c> is the exact requested tail, a 200 means
    /// the server ignored the range and carries the whole representation, a 416 means the partial is useless and the
    /// download restarts, and anything else is a failure.
    /// </summary>
    /// <param name="offset">Bytes already on disk (the requested first-pos).</param>
    /// <param name="expectedSize">The expected complete length.</param>
    /// <param name="status">The HTTP status code.</param>
    /// <param name="contentRange">The response's <c>Content-Range</c> field value, if any.</param>
    /// <returns>What to do with the response.</returns>
    public static ResponseAction ClassifyResponse(long offset, long expectedSize, int status, string? contentRange) => status switch
    {
        206 => AcceptsAppend(ParseContentRange(contentRange), offset, expectedSize) ? ResponseAction.Append : ResponseAction.DiscardRestart,
        200 => ResponseAction.ReplaceWithFull,
        416 => ResponseAction.DiscardRestart,
        _ => ResponseAction.Fail,
    };

    /// <summary>Whether an entity tag is present and not marked weak (RFC 9110 8.8.3.2).</summary>
    /// <param name="etag">The entity tag with its quotes.</param>
    /// <returns><see langword="true"/> for a strong entity tag.</returns>
    public static bool IsStrong(string? etag) =>
        !string.IsNullOrWhiteSpace(etag) && !etag.StartsWith("W/", StringComparison.Ordinal);

    private static string? NullIfBlank(string? text) => string.IsNullOrWhiteSpace(text) ? null : text;

    private static bool TryParseLength(string text, out long value) =>
        long.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out value);
}
