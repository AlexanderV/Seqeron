using System.Numerics;
using System.Text.Json;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The JSON form of <see cref="SeqFeature"/> objects used by the tools and the oracle tests (B09 WP106, R14-10c). A position is an integer (exact) or an object <c>{"kind": "uncertain" | "unknown" | "before" | "after" | "within" | "between" | "oneof", "value": n, "left": n, "right": n, "choices": [position, ...]}</c>;
/// a simple location is <c>{"start": position, "end": position, "strand": 1 | -1 | 0 | null, "ref": text, "ref_db": text}</c>, a compound one <c>{"operator": "join" | "order" | "bond", "parts": [simple location, ...]}</c>;
/// a feature is <c>{"type": text, "id": text, "qualifiers": {...}, "location": location | null}</c>.
/// </summary>
public static class SeqFeatureJson
{
    /// <summary>The JSON of a position.</summary>
    public static JsonNode PositionToJson(Position position)
    {
        ArgumentNullException.ThrowIfNull(position);
        return position.Kind switch
        {
            PositionKind.Exact => Num(position.Value),
            PositionKind.Unknown => new JsonObject { ["kind"] = "unknown" },
            PositionKind.Within or PositionKind.Between => new JsonObject { ["kind"] = KindName(position.Kind), ["value"] = Num(position.Value), ["left"] = Num(position.Left), ["right"] = Num(position.Right) },
            PositionKind.OneOf => new JsonObject { ["kind"] = "oneof", ["value"] = Num(position.Value), ["choices"] = new JsonArray([.. position.Choices.Select(PositionToJson)]) },
            _ => new JsonObject { ["kind"] = KindName(position.Kind), ["value"] = Num(position.Value) },
        };
    }

    private static JsonNode Num(BigInteger value) => value >= long.MinValue && value <= long.MaxValue ? JsonValue.Create((long)value) : JsonNode.Parse(value.ToString(System.Globalization.CultureInfo.InvariantCulture))!;

    private static BigInteger? Big(JsonNode? node) => node is JsonValue && BigInteger.TryParse(node.ToJsonString(), System.Globalization.NumberStyles.AllowLeadingSign, System.Globalization.CultureInfo.InvariantCulture, out var value) ? value : null;

    private static string KindName(PositionKind kind) => kind.ToString().ToLowerInvariant();

    /// <summary>The position of its JSON.</summary>
    /// <exception cref="ArgumentException">The JSON is not a position.</exception>
    public static Position PositionFromJson(JsonNode? node)
    {
        if (Big(node) is { } exact)
            return Position.Exact(exact);
        var o = node as JsonObject ?? throw new ArgumentException("A position is an integer or an object {\"kind\", \"value\", ...}.");
        string kind = o["kind"]?.GetValue<string>() ?? throw new ArgumentException("A position object needs a kind.");
        BigInteger Value() => Big(o["value"]) ?? throw new ArgumentException($"A '{kind}' position needs a value.");
        switch (kind.ToLowerInvariant())
        {
            case "exact": return Position.Exact(Value());
            case "uncertain": return Position.Uncertain(Value());
            case "unknown": return Position.Unknown();
            case "before": return Position.Before(Value());
            case "after": return Position.After(Value());
            case "within": return Position.Within(Value(), Big(o["left"]) ?? throw new ArgumentException("A within position needs left and right."), Big(o["right"]) ?? throw new ArgumentException("A within position needs left and right."));
            case "between": return Position.Between(Value(), Big(o["left"]) ?? throw new ArgumentException("A between position needs left and right."), Big(o["right"]) ?? throw new ArgumentException("A between position needs left and right."));
            case "oneof": return Position.OneOf(Value(), (o["choices"] as JsonArray ?? throw new ArgumentException("A oneof position needs choices.")).Select(PositionFromJson).ToList());
            default: throw new ArgumentException($"Unknown position kind '{kind}'.");
        }
    }

    /// <summary>The JSON of a location.</summary>
    public static JsonObject LocationToJson(ISeqLocation location)
    {
        ArgumentNullException.ThrowIfNull(location);
        if (location is CompoundLocation c)
            return new JsonObject { ["operator"] = c.Operator, ["parts"] = new JsonArray([.. c.Parts.Select(p => (JsonNode)LocationToJson(p))]) };
        var s = (SimpleLocation)location;
        var o = new JsonObject { ["start"] = PositionToJson(s.Start), ["end"] = PositionToJson(s.End), ["strand"] = s.Strand };
        if (s.Ref is not null)
            o["ref"] = s.Ref;
        if (s.RefDb is not null)
            o["ref_db"] = s.RefDb;
        return o;
    }

    /// <summary>The location of its JSON.</summary>
    /// <exception cref="ArgumentException">The JSON is not a location, or the location is refused (start after end, a strand other than 1, -1, 0, null; one part).</exception>
    public static ISeqLocation LocationFromJson(JsonNode? node)
    {
        var o = node as JsonObject ?? throw new ArgumentException("A location is a JSON object.");
        if (o["parts"] is JsonArray parts)
            return new CompoundLocation(parts.Select(p => (SimpleLocation)LocationFromJson(p)).ToList(), o["operator"]?.GetValue<string>() ?? "join");
        int? strand = o["strand"] is null ? null : o["strand"]!.GetValue<int>();
        return new SimpleLocation(PositionFromJson(o["start"]), PositionFromJson(o["end"]), strand, o["ref"]?.GetValue<string>(), o["ref_db"]?.GetValue<string>());
    }

    /// <summary>The JSON of a feature.</summary>
    public static JsonObject ToJson(SeqFeature feature)
    {
        ArgumentNullException.ThrowIfNull(feature);
        return new JsonObject { ["type"] = feature.Type, ["id"] = feature.Id, ["qualifiers"] = feature.Qualifiers.DeepClone(), ["location"] = feature.Location is null ? null : LocationToJson(feature.Location) };
    }

    /// <summary>The feature of its JSON.</summary>
    /// <exception cref="ArgumentException">The JSON is not a feature.</exception>
    public static SeqFeature FromJson(JsonNode? node)
    {
        var o = node as JsonObject ?? throw new ArgumentException("A feature is a JSON object {\"type\", \"location\", ...}.");
        return new SeqFeature(o["location"] is null ? null : LocationFromJson(o["location"]), o["type"]?.GetValue<string>() ?? "", o["id"]?.GetValue<string>() ?? SeqFeature.UnknownId, o["qualifiers"] as JsonObject);
    }
}
