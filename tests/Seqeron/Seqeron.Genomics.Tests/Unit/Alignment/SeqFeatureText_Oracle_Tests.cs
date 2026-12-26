using System.Numerics;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108 (F402, R15-7a items 3 and 4): <see cref="SeqLocationSyntax"/> (<c>Position.fromstring</c>, <c>Location.fromstring</c>, the BiopythonParserWarnings), <see cref="ISeqLocation.Extract"/> / <see cref="SeqFeature.Extract"/> and the big-integer positions
/// equal Biopython 1.88 on the rows of TestData/Alignment/seqfeature_text_oracle.jsonl.gz (scripts/alignment/generate_seqfeature_text_oracle.py, generated twice and compared): 340 generated and mutated location texts per operation
/// (<c>pos</c>, <c>loc</c>, <c>locops</c>, <c>extract</c>) with every position class, join / order / bond / complement, origin wrapping of circular records, unicode digits, integers from 2**63 up to the 4300-digit limit of <c>int(str)</c> / <c>str(int)</c>, parents of
/// type <c>str</c> / <c>Seq</c> / <c>MutableSeq</c>, references, and the refusals with exception type and message.
/// </summary>
[TestFixture]
public class SeqFeatureText_Oracle_Tests
{
    private const string File = "seqfeature_text_oracle.jsonl.gz";

    private static List<JsonElement> Rows(string op) => BioNexus_Oracle_Tests.Rows(File).Where(r => r.GetProperty("op").GetString() == op).ToList();

    private static string TypeOf(Exception e) => e switch
    {
        LocationParserException => "LocationParserError",
        PythonOverflowErrorException => "OverflowError",
        PythonAssertionErrorException => "AssertionError",
        ArgumentException => "ValueError",
        _ => BioNexus_Oracle_Tests.PythonType(e),
    };

    /// <summary>The observation of the generator: <c>{"v": value}</c> or <c>{"e": [type, message]}</c>.</summary>
    private static JsonNode Obs(Func<JsonNode?> go)
    {
        try
        {
            return new JsonObject { ["v"] = go() };
        }
        catch (Exception e) when (e is not NullReferenceException)
        {
            return new JsonObject { ["e"] = new JsonArray(TypeOf(e), e.Message) };
        }
    }

    private static JsonNode? Canonical(JsonNode? expected)
    {
        // a UnicodeEncodeError is a ValueError
        if (expected is JsonObject o && o["e"] is JsonArray { Count: 2 } e && e[0]?.GetValue<string>() == "UnicodeEncodeError")
            return new JsonObject { ["e"] = new JsonArray("ValueError", e[1]!.GetValue<string>()) };
        return expected;
    }

    private static string Difference(JsonNode? expected, JsonNode? actual)
    {
        var e = BioNexus_Oracle_Tests.Normalize(Walk(expected));
        var a = BioNexus_Oracle_Tests.Normalize(actual);
        return BioNexus_Oracle_Tests.FirstDifference(e, a, "");
    }

    private static JsonNode? Walk(JsonNode? node) => node switch
    {
        JsonObject o when o.Count == 1 && o["e"] is JsonArray => Canonical(o.DeepClone()),
        JsonObject o => Rebuild(o),
        JsonArray a => new JsonArray([.. a.Select(Walk)]),
        _ => node?.DeepClone(),
    };

    private static JsonObject Rebuild(JsonObject o)
    {
        var result = new JsonObject();
        foreach (var kv in o)
            result[kv.Key] = Walk(kv.Value);
        return result;
    }

    private static BigInteger Big(JsonElement e) => BigInteger.Parse(e.GetRawText(), System.Globalization.CultureInfo.InvariantCulture);

    private static BigInteger? OptBig(JsonElement row, string name) => row.GetProperty(name).ValueKind == JsonValueKind.Null ? null : Big(row.GetProperty(name));

    private static JsonNode S(string text) => JsonValue.Create(text);

    private static JsonNode Snap(ISeqLocation loc) => new JsonObject
    {
        ["repr"] = Obs(() => S(loc.Repr())),
        ["str"] = Obs(() => S(loc.ToString()!)),
        ["len"] = Obs(() => S(loc.Length.ToString(System.Globalization.CultureInfo.InvariantCulture))),
        ["start"] = Obs(() => S(loc.Start.Repr())),
        ["end"] = Obs(() => S(loc.End.Repr())),
        ["strand"] = Obs(() => S(loc.Strand is null ? "None" : loc.Strand.Value.ToString())),
        ["ref"] = Obs(() => S(loc.Ref is null ? "None" : PythonText.ReprString(loc.Ref))),
        ["parts"] = loc.Parts.Count,
    };

    private static void Finish(List<string> failures, int rows)
    {
        Assert.That(rows, Is.GreaterThanOrEqualTo(300));
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows} rows)");
    }

    private static (ISeqLocation? Location, JsonNode? Error, List<string> Warnings) Parse(JsonElement row, bool circular, bool stranded)
    {
        var warnings = new List<string>();
        try
        {
            return (SeqLocationSyntax.Parse(row.GetProperty("text").GetString()!, OptBig(row, "length"), circular, stranded, warnings), null, warnings);
        }
        catch (Exception e) when (e is not NullReferenceException)
        {
            return (null, new JsonObject { ["e"] = new JsonArray(TypeOf(e), e.Message) }, warnings);
        }
    }

    private static List<string> Expected(JsonElement row) => [.. row.GetProperty("warnings").EnumerateArray().Select(w => w.GetString()!)];

    [Test]
    public void PositionFromString_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Rows("pos");
        foreach (var row in rows)
        {
            string text = row.GetProperty("text").GetString()!;
            int offset = row.GetProperty("offset").GetInt32();
            var actual = Obs(() =>
            {
                var p = SeqLocationSyntax.ParsePosition(text, offset);
                return new JsonObject { ["repr"] = Obs(() => S(p.Repr())), ["str"] = Obs(() => S(p.ToString())), ["int"] = Obs(() => S(PythonInt.Str(p.ToInteger()))) };
            });
            string d = Difference(JsonNode.Parse(row.GetProperty("result").GetRawText()), actual);
            if (d.Length > 0)
                failures.Add($"row {row.GetProperty("id").GetInt32()} {PythonText.ReprString(text)}/{offset}: {d}");
        }

        Finish(failures, rows.Count);
    }

    [Test]
    public void LocationFromString_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Rows("loc");
        foreach (var row in rows)
        {
            var (loc, error, warnings) = Parse(row, row.GetProperty("circular").GetBoolean(), row.GetProperty("stranded").GetBoolean());
            JsonNode actual = error ?? new JsonObject { ["v"] = Snap(loc!) };
            string d = Difference(JsonNode.Parse(row.GetProperty("result").GetRawText()), actual);
            if (d.Length == 0 && !warnings.SequenceEqual(Expected(row)))
                d = $"warnings [{string.Join(" | ", warnings)}] vs [{string.Join(" | ", Expected(row))}]";
            if (d.Length > 0)
                failures.Add($"row {row.GetProperty("id").GetInt32()} {PythonText.ReprString(row.GetProperty("text").GetString()!)}: {d}");
        }

        Finish(failures, rows.Count);
    }

    private static ISeqLocation WithRefDb(ISeqLocation loc, string refDb)
    {
        var parts = loc.Parts.Select(p => new SimpleLocation(p.Start, p.End, p.Strand, p.Ref, refDb)).ToList();
        return loc is CompoundLocation c ? new CompoundLocation(parts, c.Operator) : parts[0];
    }

    private static ISeqLocation Mutate(ISeqLocation loc, JsonElement mut)
    {
        if (mut.TryGetProperty("strand", out var strand))
            loc = loc.WithStrand(strand.ValueKind == JsonValueKind.Null ? null : strand.GetInt32());
        if (mut.TryGetProperty("ref_db", out var refDb))
            loc = WithRefDb(loc, refDb.GetString()!);
        return loc;
    }

    [Test]
    public void LocationOperations_WithBigIntegers_EqualBiopython()
    {
        var failures = new List<string>();
        var rows = Rows("locops");
        foreach (var row in rows)
        {
            var (loc, error, warnings) = Parse(row, true, true);
            JsonNode actual;
            if (error is not null)
            {
                actual = error;
            }
            else
            {
                actual = Obs(() =>
                {
                    var mutated = Obs(() =>
                    {
                        loc = Mutate(loc!, row.GetProperty("mut"));
                        return null;
                    });
                    if (mutated["e"] is not null)
                        return new JsonObject { ["mutation"] = mutated };
                    var current = loc!;
                    BigInteger shift = Big(row.GetProperty("shift")), flip = Big(row.GetProperty("flip"));
                    return new JsonObject
                    {
                        ["mutation"] = mutated,
                        ["loc"] = Snap(current),
                        ["int_start"] = Obs(() => S(PythonInt.Str(current.Start.ToInteger()))),
                        ["int_end"] = Obs(() => S(PythonInt.Str(current.End.ToInteger()))),
                        ["shift"] = Obs(() => Snap(current.Shift(shift))),
                        ["flip"] = Obs(() => Snap(current.Flip(flip))),
                        ["contains"] = new JsonArray([.. row.GetProperty("probes").EnumerateArray().Select(p => (JsonNode?)Obs(() => JsonValue.Create(current.Contains(Big(p)))))]),
                        ["list"] = Obs(() => current.Length < 60 ? new JsonArray([.. current.Positions().Select(v => (JsonNode?)S(v.ToString()))]) : null),
                    };
                });
            }

            string d = Difference(JsonNode.Parse(row.GetProperty("result").GetRawText()), actual);
            if (d.Length == 0 && !warnings.SequenceEqual(Expected(row)))
                d = $"warnings [{string.Join(" | ", warnings)}]";
            if (d.Length > 0)
                failures.Add($"row {row.GetProperty("id").GetInt32()} {PythonText.ReprString(row.GetProperty("text").GetString()!)}: {d}");
        }

        Finish(failures, rows.Count);
    }

    private static PythonSeq Seq(JsonElement e) => PythonSeq.Create(Enum.Parse<PythonSeqKind>(e.GetProperty("kind").GetString()!, true), e.GetProperty("value").GetString()!);

    [Test]
    public void Extract_EqualsBiopython()
    {
        var failures = new List<string>();
        var rows = Rows("extract");
        foreach (var row in rows)
        {
            var (loc, error, warnings) = Parse(row, true, true);
            string mode = row.GetProperty("mode").GetString()!;
            JsonNode actual;
            if (mode == "none")
            {
                actual = Obs(() => Seq(row.GetProperty("parent")) is var parent ? Result(new SeqFeature(null).Extract(parent)) : null);
            }
            else if (error is not null)
            {
                actual = error;
            }
            else
            {
                actual = Obs(() =>
                {
                    var current = Mutate(loc!, row.GetProperty("mut"));
                    var parent = Seq(row.GetProperty("parent"));
                    Dictionary<string, PythonSeq>? refs = row.GetProperty("refs").ValueKind == JsonValueKind.Null
                        ? null
                        : row.GetProperty("refs").EnumerateObject().ToDictionary(p => p.Name, p => Seq(p.Value));
                    return Result(mode == "feature" ? new SeqFeature(current).Extract(parent, refs) : current.Extract(parent, refs));
                });
            }

            string d = Difference(JsonNode.Parse(row.GetProperty("result").GetRawText()), actual);
            if (d.Length == 0 && mode != "none" && !warnings.SequenceEqual(Expected(row)))
                d = $"warnings [{string.Join(" | ", warnings)}]";
            if (d.Length > 0)
                failures.Add($"row {row.GetProperty("id").GetInt32()} {PythonText.ReprString(row.GetProperty("text").GetString()!)}: {d}");
        }

        Finish(failures, rows.Count);
    }

    private static JsonNode Result(PythonSeq seq) => new JsonObject { ["type"] = seq.TypeName, ["value"] = seq.Value };
}
