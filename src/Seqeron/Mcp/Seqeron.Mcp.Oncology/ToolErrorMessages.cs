using System.Text.Json;
using System.Text.Json.Nodes;
using ModelContextProtocol;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Core;

namespace Seqeron.Mcp.Oncology;

/// <summary>
/// Call-tool filter of the oncology server. Two kinds of failure are translated so that the model can act
/// on them (MCP specification 2025-11-25, "Tools": input validation and business-logic failures are tool
/// execution errors, not protocol errors):
/// <list type="number">
/// <item><description>
/// <b>Input errors.</b> Whatever the tool throws, the SDK renders it as "An error occurred invoking
/// '&lt;tool&gt;': &lt;message&gt;" — with the message only for an <see cref="McpException"/>, as the
/// neighbouring <c>Seqeron.Mcp.Population</c> server relies on. The prefix states the obvious and buries the
/// reason, so the documented <see cref="ArgumentException"/> / <see cref="FormatException"/> messages of the
/// tools and of <c>Seqeron.Genomics.Oncology</c> are returned as the text of a tool execution error instead,
/// verbatim and on their own (docs/Evidence/MCP-ONCO-001-Evidence.md M7).
/// </description></item>
/// <item><description>
/// <b>Limitation errors.</b> <see cref="SeqeronLimitationException"/> derives from
/// <see cref="InvalidOperationException"/> and would reach the model only as that generic text, telling it
/// neither which limitation stopped the call nor what to do. The filter turns it into a
/// <see cref="CallToolResult"/> with <c>IsError = true</c> and a structured
/// <c>structuredContent.error</c> object carrying the catalogue fields of the limitation
/// (docs/Evidence/MCP-ONCO-001-Evidence.md, "Limitation-error contract"; ASM-2). The tool methods stay
/// free of limitation logic: this filter is the only place that knows the exception type.
/// </description></item>
/// </list>
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
internal static class ToolErrorMessages
{
    /// <summary>The research-grade statement every result-bearing payload of this server carries.</summary>
    public const string ResearchGradeStatement = "research-grade, alpha, not for clinical or diagnostic use";

    /// <summary>Stable machine-readable code of a limitation error.</summary>
    public const string LimitationErrorCode = "limitation";

    /// <summary>The call-tool filter registered by <c>Program</c>.</summary>
    /// <param name="next">The next handler of the request pipeline.</param>
    /// <returns>A handler that translates input and limitation failures.</returns>
    public static McpRequestHandler<CallToolRequestParams, CallToolResult> Filter(
        McpRequestHandler<CallToolRequestParams, CallToolResult> next) =>
        async (request, cancellationToken) =>
        {
            try
            {
                return await next(request, cancellationToken);
            }
            catch (SeqeronLimitationException ex)
            {
                return LimitationResult(ex);
            }
            catch (Exception ex) when (ex is ArgumentException or FormatException)
            {
                return InputErrorResult(ex);
            }
        };

    /// <summary>
    /// Builds the tool execution error of a rejected input: the exception's own message, with nothing added
    /// (MCP specification 2025-11-25, "Tools" — "errors that occur during tool execution SHOULD be reported
    /// inside the result object ... so that the LLM can see that an error occurred and can take corrective
    /// action").
    /// </summary>
    /// <param name="exception">The validation failure raised by a tool or by the library.</param>
    /// <returns>The textual input error.</returns>
    private static CallToolResult InputErrorResult(Exception exception) =>
        new()
        {
            IsError = true,
            Content = [new TextContentBlock { Text = exception.Message }],
        };

    /// <summary>
    /// Builds the tool execution error of a guarded call: the same JSON object in
    /// <see cref="CallToolResult.StructuredContent"/> and, for backwards compatibility (MCP specification:
    /// "a tool that returns structured content SHOULD also return the serialized JSON in a TextContent
    /// block"), in the text content.
    /// </summary>
    /// <param name="exception">The limitation raised by <see cref="LimitationPolicy.Enforce"/>.</param>
    /// <returns>The structured limitation error.</returns>
    private static CallToolResult LimitationResult(SeqeronLimitationException exception)
    {
        var error = new JsonObject
        {
            ["code"] = LimitationErrorCode,
            ["limitationId"] = exception.LimitationId,
            ["category"] = exception.Category.ToString(),
            ["branch"] = exception.Branch,
            ["minimumMode"] = exception.MinimumMode.ToString(),
            ["effectiveMode"] = LimitationPolicy.CurrentMode.ToString(),
            ["summary"] = Summary(exception.LimitationId),
            ["relatedTo"] = exception.RelatedTo,
            ["workaround"] = exception.Workaround,
            ["reportPath"] = exception.ReportPath,
            ["stop"] = true,
            ["researchGrade"] = ResearchGradeStatement,
        };

        var structured = new JsonObject { ["error"] = error };
        string json = structured.ToJsonString(SerializerOptions);

        // CallToolResult.StructuredContent is a JsonElement; parsing the very text that goes into the content
        // block keeps the two representations of the error identical by construction.
        using JsonDocument document = JsonDocument.Parse(json);

        return new CallToolResult
        {
            IsError = true,
            StructuredContent = document.RootElement.Clone(),
            Content = [new TextContentBlock { Text = json }],
        };
    }

    // LimitationInfo.Summary is the one catalogue field the exception does not carry.
    private static string Summary(string limitationId)
    {
        try
        {
            return LimitationCatalog.Get(limitationId).Summary;
        }
        catch (KeyNotFoundException)
        {
            return string.Empty;
        }
    }

    private static readonly JsonSerializerOptions SerializerOptions = new(JsonSerializerDefaults.Web);
}
