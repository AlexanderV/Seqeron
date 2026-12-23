using ModelContextProtocol;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Phylogenetics;

/// <summary>
/// The MCP SDK sends the message of an <see cref="McpException"/> to the client and replaces every other
/// exception message with "An error occurred invoking '&lt;tool&gt;'". Input errors raised by the tools or the
/// library carry the documented message, so they are re-thrown as <see cref="McpException"/>; any other
/// exception keeps the SDK's generic text.
/// </summary>
internal static class ToolErrorMessages
{
    public static McpRequestHandler<CallToolRequestParams, CallToolResult> Filter(
        McpRequestHandler<CallToolRequestParams, CallToolResult> next) =>
        async (request, cancellationToken) =>
        {
            try
            {
                return await next(request, cancellationToken);
            }
            catch (Exception ex) when (ex is ArgumentException or FormatException)
            {
                throw new McpException(ex.Message, ex);
            }
        };
}
