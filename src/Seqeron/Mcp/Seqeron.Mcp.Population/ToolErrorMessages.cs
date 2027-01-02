using System.Globalization;
using System.Text.Json;
using ModelContextProtocol;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Population;

/// <summary>
/// The MCP SDK sends the message of an <see cref="McpException"/> to the client and replaces every other
/// exception message with "An error occurred invoking '&lt;tool&gt;'". Input errors raised by the tools or the
/// library (including a file or directory argument that does not exist) carry the documented message, so they are re-thrown as <see cref="McpException"/>; any other
/// exception keeps the SDK's generic text. An argument the SDK cannot bind (a <see cref="JsonException"/>: null or a
/// wrong JSON kind where the input schema does not allow it) is reported with the path of the first such value.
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
            catch (Exception ex) when (ex is ArgumentException or FormatException or FileNotFoundException or DirectoryNotFoundException)
            {
                throw new McpException(ex.Message, ex);
            }
            catch (Exception ex) when (ex is OverflowException or OutOfMemoryException)
            {
                // A size or count argument beyond what an array or an integer can hold.
                throw new McpException($"A numeric argument is too large for this computation: {ex.Message}", ex);
            }
            catch (JsonException ex)
            {
                string detail = DiagnoseCall(request) ?? ex.Message;
                throw new McpException($"Invalid arguments: {detail}", ex);
            }
            catch (Exception ex) when (ex is not (McpException or OperationCanceledException) && DiagnoseCall(request) is not null)
            {
                throw new McpException($"Invalid arguments: {DiagnoseCall(request)}", ex);
            }
        };

    private static string? DiagnoseCall(RequestContext<CallToolRequestParams> request)
        => request.MatchedPrimitive is McpServerTool tool ? Diagnose(tool.ProtocolTool.InputSchema, request.Params?.Arguments) : null;

    /// <summary>The first value of <paramref name="arguments"/> that does not fit <paramref name="schema"/>; null when all fit.</summary>
    internal static string? Diagnose(JsonElement schema, IEnumerable<KeyValuePair<string, JsonElement>>? arguments)
    {
        if (!schema.TryGetProperty("properties", out var properties)) return null;
        foreach (var (name, value) in arguments ?? [])
            if (properties.TryGetProperty(name, out var property) && Mismatch(schema, property, value, name, 0) is { } found)
                return found;
        return null;
    }

    private static string? Mismatch(JsonElement root, JsonElement schema, JsonElement value, string path, int depth)
    {
        if (depth > 16 || schema.ValueKind != JsonValueKind.Object) return null;
        if (schema.TryGetProperty("$ref", out var reference) && Resolve(root, reference.GetString()!) is { } target)
            schema = target;

        string[] types = Types(schema);
        if (types.Length > 0 && !types.Any(t => Fits(t, value)))
        {
            string expected = string.Join(" or ", types.Where(t => t != "null"));
            return value.ValueKind == JsonValueKind.Null
                ? $"{path} is null (expected {expected})."
                : $"{path} must be {expected}, got {Describe(value)}.";
        }

        if (value.ValueKind == JsonValueKind.Array && schema.TryGetProperty("items", out var items))
        {
            int i = 0;
            foreach (var item in value.EnumerateArray())
                if (Mismatch(root, items, item, $"{path}[{i++}]", depth + 1) is { } found)
                    return found;
        }

        if (value.ValueKind != JsonValueKind.Object) return null;
        if (schema.TryGetProperty("required", out var required))
            foreach (var field in required.EnumerateArray())
                if (!value.EnumerateObject().Any(p => p.Name.Equals(field.GetString(), StringComparison.OrdinalIgnoreCase)))
                    return $"{path}.{field.GetString()} is missing.";
        if (schema.TryGetProperty("properties", out var properties))
            foreach (var p in value.EnumerateObject())
                foreach (var declared in properties.EnumerateObject())
                    if (p.Name.Equals(declared.Name, StringComparison.OrdinalIgnoreCase)
                        && Mismatch(root, declared.Value, p.Value, $"{path}.{declared.Name}", depth + 1) is { } found)
                        return found;
        return null;
    }

    private static string[] Types(JsonElement schema)
    {
        if (!schema.TryGetProperty("type", out var type)) return [];
        return type.ValueKind == JsonValueKind.Array ? [.. type.EnumerateArray().Select(t => t.GetString()!)] : [type.GetString()!];
    }

    private static JsonElement? Resolve(JsonElement root, string reference)
    {
        foreach (string part in reference.TrimStart('#').Split('/', StringSplitOptions.RemoveEmptyEntries))
        {
            if (root.ValueKind == JsonValueKind.Object && root.TryGetProperty(part, out var child)) root = child;
            else if (root.ValueKind == JsonValueKind.Array && int.TryParse(part, out int i) && i < root.GetArrayLength()) root = root[i];
            else return null;
        }

        return root;
    }

    // Numbers may be given as strings (the SDK reads them); an integer must fit 64 bits.
    private static bool Fits(string type, JsonElement value) => (type, value.ValueKind) switch
    {
        ("null", JsonValueKind.Null) => true,
        ("string", JsonValueKind.String) => true,
        ("boolean", JsonValueKind.True or JsonValueKind.False) => true,
        ("array", JsonValueKind.Array) => true,
        ("object", JsonValueKind.Object) => true,
        ("number", JsonValueKind.Number) => true,
        ("integer", JsonValueKind.Number) => value.TryGetInt64(out _),
        ("number", JsonValueKind.String) => double.TryParse(value.GetString(), NumberStyles.Float, CultureInfo.InvariantCulture, out _),
        ("integer", JsonValueKind.String) => long.TryParse(value.GetString(), NumberStyles.Integer, CultureInfo.InvariantCulture, out _),
        _ => false,
    };

    private static string Describe(JsonElement value) => value.ValueKind switch
    {
        JsonValueKind.Number => $"the number {value.GetRawText()}",
        JsonValueKind.String => "a string",
        JsonValueKind.True or JsonValueKind.False => "a boolean",
        JsonValueKind.Array => "an array",
        _ => "an object",
    };
}
