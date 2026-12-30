using ModelContextProtocol;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Population;

/// <summary>
/// Companion of <see cref="ToolErrorMessages"/> for the servers hosting the assembly tools (Alignment and Chromosome).
/// Their tools document refusals that mirror the reference programs (SPAdes coverage abort, cutadapt limitations, ABySS /
/// Velvet / Quake assertions, a limitation-policy stop) as <see cref="InvalidOperationException"/>,
/// <see cref="NotSupportedException"/> or <see cref="InvalidDataException"/>. Such a message is sent to the client only when
/// Seqeron code raised the exception (or the exception type is Seqeron's own); the same types coming out of the framework are
/// unexpected internal errors and keep the SDK's generic text. The shared argument / format error policy is not changed.
/// </summary>
internal static class DocumentedRefusals
{
    public static McpRequestHandler<CallToolRequestParams, CallToolResult> Filter(
        McpRequestHandler<CallToolRequestParams, CallToolResult> next) =>
        async (request, cancellationToken) =>
        {
            try
            {
                return await next(request, cancellationToken);
            }
            catch (Exception ex) when (IsDocumented(ex))
            {
                throw new McpException(ex.Message, ex);
            }
        };

    internal static bool IsDocumented(Exception ex) =>
        ex is InvalidOperationException or NotSupportedException or InvalidDataException
        && (IsSeqeron(ex.GetType().Assembly.GetName().Name) || IsSeqeron(ex.Source));

    // Exception.Source is the name of the assembly whose code threw.
    private static bool IsSeqeron(string? assembly) => assembly?.StartsWith("Seqeron.", StringComparison.Ordinal) == true;
}
