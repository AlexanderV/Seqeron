using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP106 (F397, R14-10c): <see cref="Position"/> / <see cref="SimpleLocation"/> / <see cref="CompoundLocation"/> / <see cref="SeqFeature"/> and the feature handling of <see cref="SeqRecord"/> (<see cref="SeqRecord.Slice"/>,
/// <see cref="SeqRecord.Add(SeqRecord)"/>, <see cref="SeqRecord.Add(string)"/>, <see cref="SeqRecord.AddLeft"/>) equal Biopython 1.88 on the rows of TestData/Alignment/seqfeature_oracle.jsonl.gz (scripts/alignment/generate_seqfeature_oracle.py):
/// per operation at least 320 generated cases with every position class (exact, uncertain, unknown, within, between, before, after, one-of), strands, references and join / order / bond compounds: <c>str</c>, <c>repr</c>, <c>len</c>, <c>int(start)</c>, <c>int(end)</c>,
/// <c>_shift</c>, <c>_flip</c>, <c>in</c>, <c>list</c>, slices with negative / out-of-range / strided bounds, record + record, record + str and str + record; the refusals (start after end, strand, one-of, compound with one part, unknown positions) with exception type and message.
/// </summary>
[TestFixture]
public class SeqFeature_Oracle_Tests
{
    private static List<JsonElement> Rows()
    {
        const string resource = "Seqeron.Genomics.Tests.TestData.Alignment.seqfeature_oracle.jsonl.gz";
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is { Length: > 0 })
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    internal static JsonObject Obj(JsonElement e) => (JsonObject)JsonNode.Parse(e.GetRawText())!;

    private static long Long(JsonElement e, string name) => e.GetProperty(name).GetInt64();

    private static Position BuildPosition(JsonElement p)
    {
        switch (p.GetProperty("k").GetString())
        {
            case "exact": return Position.Exact(Long(p, "v"));
            case "uncertain": return Position.Uncertain(Long(p, "v"));
            case "unknown": return Position.Unknown();
            case "before": return Position.Before(Long(p, "v"));
            case "after": return Position.After(Long(p, "v"));
            case "within": return Position.Within(Long(p, "v"), Long(p, "left"), Long(p, "right"));
            case "between": return Position.Between(Long(p, "v"), Long(p, "left"), Long(p, "right"));
            default: return Position.OneOf(Long(p, "v"), p.GetProperty("choices").EnumerateArray().Select(BuildPosition).ToList());
        }
    }

    private static string? Text(JsonElement e, string name) => e.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;

    private static SimpleLocation BuildSimple(JsonElement s)
    {
        int? strand = s.GetProperty("strand").ValueKind == JsonValueKind.Null ? null : s.GetProperty("strand").GetInt32();
        return new SimpleLocation(BuildPosition(s.GetProperty("start")), BuildPosition(s.GetProperty("end")), strand, Text(s, "ref"), Text(s, "ref_db"));
    }

    private static ISeqLocation? BuildLocation(JsonElement s) => s.ValueKind == JsonValueKind.Null
        ? null
        : s.GetProperty("t").GetString() == "simple" ? BuildSimple(s) : new CompoundLocation(s.GetProperty("parts").EnumerateArray().Select(BuildSimple).ToList(), s.GetProperty("op").GetString()!);

    internal static SeqFeature BuildFeature(JsonElement f) => new(BuildLocation(f.GetProperty("location")), f.GetProperty("type").GetString()!, f.GetProperty("id").GetString()!, Obj(f.GetProperty("qualifiers")));

    private static SeqRecord BuildRecord(JsonElement r) => new(
        r.GetProperty("seq").GetString()!, r.GetProperty("id").GetString(), r.GetProperty("name").GetString(), r.GetProperty("description").GetString(), Obj(r.GetProperty("annotations")), Obj(r.GetProperty("letter_annotations")),
        r.GetProperty("dbxrefs").EnumerateArray().Select(x => x.GetString()!), r.GetProperty("features").EnumerateArray().Select(BuildFeature));

    internal static string PythonType(Exception e) => e switch
    {
        PythonTypeErrorException => "TypeError",
        PythonUndefinedSequenceErrorException => "UndefinedSequenceError",
        PythonIndexErrorException => "IndexError",
        PythonAttributeErrorException => "AttributeError",
        PythonRuntimeErrorException => "RuntimeError",
        InvalidOperationException => "AssertionError",
        ArgumentException => "ValueError",
        _ => e.GetType().Name,
    };

    internal static JsonObject Guard(Func<JsonNode?> work)
    {
        try
        {
            return new JsonObject { ["kind"] = "ok", ["value"] = work() };
        }
        catch (Exception e)
        {
            return new JsonObject { ["kind"] = "error", ["type"] = PythonType(e), ["message"] = e.Message };
        }
    }

    private static JsonNode? LocationSnapshot(ISeqLocation? loc) => loc is null ? null : new JsonObject
    {
        ["str"] = Guard(() => loc.ToString()), ["repr"] = Guard(() => loc.Repr()), ["strand"] = loc.Strand, ["ref"] = loc.Ref, ["ref_db"] = loc.RefDb, ["parts"] = loc.Parts.Count,
        ["start"] = Guard(() => loc.Start.Repr()), ["end"] = Guard(() => loc.End.Repr()), ["len"] = Guard(() => loc.Length),
        ["int_start"] = Guard(() => (long)loc.Start.ToInteger()), ["int_end"] = Guard(() => (long)loc.End.ToInteger()),
    };

    internal static JsonNode FeatureSnapshot(SeqFeature f) => new JsonObject
    {
        ["type"] = f.Type, ["id"] = f.Id, ["qualifiers"] = f.Qualifiers.DeepClone(), ["location"] = LocationSnapshot(f.Location), ["str"] = Guard(() => f.ToString()), ["repr"] = Guard(() => f.Repr()),
    };

    private static JsonNode RecordSnapshot(SeqRecord r) => new JsonObject
    {
        ["seq"] = r.Seq, ["id"] = r.Id, ["name"] = r.Name, ["description"] = r.Description, ["annotations"] = r.Annotations.DeepClone(), ["letter_annotations"] = r.LetterAnnotations.DeepClone(),
        ["dbxrefs"] = new JsonArray([.. r.DbXrefs.Select(x => (JsonNode?)JsonValue.Create(x))]), ["features"] = new JsonArray([.. r.Features.Select(f => (JsonNode?)FeatureSnapshot(f))]),
    };

    internal static JsonNode? Normalize(JsonNode? node)
    {
        switch (node)
        {
            case JsonObject o:
                var result = new JsonObject();
                foreach (var kv in o.OrderBy(k => k.Key, StringComparer.Ordinal))
                    result[kv.Key] = Normalize(kv.Value);
                return result;
            case JsonArray a:
                return new JsonArray([.. a.Select(Normalize)]);
            case JsonValue v when v.GetValueKind() == JsonValueKind.Number:
                return JsonValue.Create(double.Parse(v.ToJsonString(), System.Globalization.CultureInfo.InvariantCulture));
            case null:
                return null;
            default:
                return node.DeepClone();
        }
    }

    private static JsonNode? Work(JsonElement row)
    {
        switch (row.GetProperty("op").GetString())
        {
            case "location":
                {
                    var loc = BuildLocation(row.GetProperty("spec"))!;
                    long shift = Long(row, "shift");
                    long flip = Long(row, "flip");
                    return new JsonObject
                    {
                        ["loc"] = LocationSnapshot(loc),
                        ["shift"] = Guard(() => LocationSnapshot(loc.Shift(shift))),
                        ["flip"] = Guard(() => LocationSnapshot(loc.Flip(flip))),
                        ["contains"] = new JsonArray([.. row.GetProperty("probes").EnumerateArray().Select(p => (JsonNode?)Guard(() => loc.Contains(p.GetInt64())))]),
                        ["list"] = Guard(() => loc.Length < 200 ? new JsonArray([.. loc.Positions().Select(v => (JsonNode?)JsonValue.Create((long)v))]) : null),
                    };
                }

            case "feature":
                {
                    var f = BuildFeature(row.GetProperty("spec"));
                    long shift = Long(row, "shift");
                    long flip = Long(row, "flip");
                    return new JsonObject
                    {
                        ["feature"] = FeatureSnapshot(f),
                        ["len"] = Guard(() => f.Length),
                        ["shift"] = Guard(() => FeatureSnapshot(f.Shift(shift))),
                        ["flip"] = Guard(() => FeatureSnapshot(f.Flip(flip))),
                    };
                }

            case "slice":
                {
                    var sl = row.GetProperty("slice").EnumerateArray().Select(e => e.ValueKind == JsonValueKind.Null ? (int?)null : e.GetInt32()).ToList();
                    return RecordSnapshot(BuildRecord(row.GetProperty("spec")).Slice(new PySlice(sl[0], sl[1], sl[2])));
                }

            default:
                {
                    var left = BuildRecord(row.GetProperty("left"));
                    return row.GetProperty("mode").GetString() switch
                    {
                        "rr" => RecordSnapshot(left.Add(BuildRecord(row.GetProperty("right")))),
                        "rs" => RecordSnapshot(left.Add(row.GetProperty("text").GetString()!)),
                        _ => RecordSnapshot(left.AddLeft(row.GetProperty("text").GetString()!)),
                    };
                }
        }
    }

    [Test]
    public void SeqFeature_AndSeqRecord_Features_EqualBiopython_OnTheOracleRows()
    {
        var rows = Rows();
        foreach (string op in new[] { "location", "feature", "slice", "add" })
            Assert.That(rows.Count(r => r.GetProperty("op").GetString() == op && r.GetProperty("result").GetProperty("kind").GetString() == "ok"), Is.GreaterThanOrEqualTo(320), op);
        var failures = new List<string>();
        foreach (var row in rows)
        {
            var got = Guard(() => Work(row));
            var want = JsonNode.Parse(row.GetProperty("result").GetRawText());
            if (!JsonNode.DeepEquals(Normalize(want), Normalize(got)))
            {
                string a = want!.ToJsonString();
                string b = got.ToJsonString();
                int at = 0;
                while (at < a.Length && at < b.Length && a[at] == b[at])
                    at++;
                failures.Add($"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("op").GetString()}): differs at {at}: want ...{a.Substring(Math.Max(0, at - 60), Math.Min(140, a.Length - Math.Max(0, at - 60)))} got ...{b.Substring(Math.Max(0, at - 60), Math.Min(140, b.Length - Math.Max(0, at - 60)))}");
            }
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(10)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }
}
