using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP106 (F398, R15-7): the Stockholm reader and writer (<see cref="AlignmentFormats"/>) with <see cref="BioAlignment.Operations"/> (<c>alignment.operations</c>: M / D '-' / I '.') equal <c>Bio.Align.stockholm</c> of Biopython 1.88 on the rows of
/// TestData/Alignment/stockholm_operations_oracle.jsonl.gz (scripts/alignment/generate_stockholm_operations_oracle.py): 330 generated Stockholm files (#=GF / #=GS / #=GC / #=GR lines, deletions, insertions, all-gap columns, several alignments per
/// file) and 100 refused ones; per alignment the records, annotations, column annotations, operations and the writer text as read and with generated operations (also of the wrong length: the writer's assertion).
/// </summary>
[TestFixture]
public class StockholmOperations_Oracle_Tests
{
    private static List<JsonElement> Rows()
    {
        const string resource = "Seqeron.Genomics.Tests.TestData.Alignment.stockholm_operations_oracle.jsonl.gz";
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is { Length: > 0 })
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static JsonNode Snapshot(BioAlignment a) => new JsonObject
    {
        ["records"] = new JsonArray([.. a.Records.Select(r => (JsonNode?)new JsonObject
        {
            ["id"] = r.Id, ["description"] = r.Description, ["row"] = r.Row, ["annotations"] = r.Annotations.DeepClone(), ["letter"] = r.LetterAnnotations.DeepClone(),
            ["dbxrefs"] = new JsonArray([.. r.DbXrefs.Select(x => (JsonNode?)JsonValue.Create(x))]),
        })]),
        ["annotations"] = a.Annotations.DeepClone(), ["column_annotations"] = a.ColumnAnnotations.DeepClone(), ["operations"] = a.Operations,
    };

    private static JsonNode? Normalize(JsonNode? node)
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

    private static string PythonType(Exception e) => e switch
    {
        InvalidOperationException => "AssertionError",
        FormatException => "ValueError",
        ArgumentException => "ValueError",
        KeyNotFoundException => "KeyError",
        _ => e.GetType().Name,
    };

    private static string? Written(BioAlignment a, out Exception? error)
    {
        try
        {
            error = null;
            return AlignmentFormats.Format(a, AlignmentFileFormat.Stockholm);
        }
        catch (Exception e)
        {
            error = e;
            return null;
        }
    }

    private static void CheckWrite(int id, string what, BioAlignment alignment, JsonElement expected, List<string> failures)
    {
        string? text = Written(alignment, out var error);
        if (expected.TryGetProperty("text", out var want))
        {
            if (error is not null)
                failures.Add($"row {id} {what}: writer threw {PythonType(error)}: {error.Message}");
            else if (text != want.GetString())
                failures.Add($"row {id} {what}: writer text differs");
        }
        else
        {
            string type = expected.GetProperty("type").GetString()!;
            if (error is null)
                failures.Add($"row {id} {what}: expected {type}, wrote");
            else if (PythonType(error) != type || error.Message != expected.GetProperty("message").GetString())
                failures.Add($"row {id} {what}: expected {type}: {expected.GetProperty("message").GetString()} / got {PythonType(error)}: {error.Message}");
        }
    }

    [Test]
    public void Stockholm_ReaderAndWriter_EqualBiopython_WithOperations()
    {
        var rows = Rows();
        Assert.That(rows.Count(r => r.GetProperty("result").GetProperty("kind").GetString() == "ok"), Is.GreaterThanOrEqualTo(330));
        Assert.That(rows.Count(r => r.GetProperty("result").GetProperty("kind").GetString() == "error"), Is.GreaterThanOrEqualTo(100));
        var failures = new List<string>();
        int variantsChecked = 0;
        foreach (var row in rows)
        {
            int id = row.GetProperty("id").GetInt32();
            string text = row.GetProperty("text").GetString()!;
            var expected = row.GetProperty("result");
            IReadOnlyList<BioAlignment>? parsed = null;
            Exception? error = null;
            try
            {
                parsed = AlignmentFormats.Parse(text, AlignmentFileFormat.Stockholm);
            }
            catch (Exception e)
            {
                error = e;
            }

            if (expected.GetProperty("kind").GetString() == "error")
            {
                string type = expected.GetProperty("type").GetString()!;
                string message = expected.GetProperty("message").GetString()!;
                if (error is null)
                    failures.Add($"row {id}: expected {type}: {message}, parsed");
                else if (PythonType(error) != type || error.Message != message)
                    failures.Add($"row {id}: expected {type}: {message} / got {PythonType(error)}: {error.Message}");
                continue;
            }

            if (error is not null)
            {
                failures.Add($"row {id}: expected a parse, got {PythonType(error)}: {error.Message}");
                continue;
            }

            var wanted = expected.GetProperty("alignments").EnumerateArray().ToList();
            if (wanted.Count != parsed!.Count)
            {
                failures.Add($"row {id}: {wanted.Count} alignments expected, {parsed.Count} parsed");
                continue;
            }

            for (int k = 0; k < wanted.Count; k++)
            {
                var al = parsed[k];
                var want = Normalize(JsonNode.Parse(wanted[k].GetRawText()));
                var got = Normalize(Snapshot(al));
                foreach (var key in new[] { "written", "variants" })
                    want!.AsObject().Remove(key);
                if (!JsonNode.DeepEquals(want, got))
                {
                    failures.Add($"row {id}/{k}: alignment differs: {want!.ToJsonString()[..Math.Min(300, want.ToJsonString().Length)]} <> {got!.ToJsonString()[..Math.Min(300, got!.ToJsonString().Length)]}");
                    continue;
                }

                CheckWrite(id, $"/{k} as read", al, wanted[k].GetProperty("written"), failures);
                foreach (var v in wanted[k].GetProperty("variants").EnumerateArray())
                {
                    variantsChecked++;
                    var changed = new BioAlignment { Records = al.Records, Annotations = al.Annotations, ColumnAnnotations = al.ColumnAnnotations, Operations = v.GetProperty("operations").GetString() };
                    CheckWrite(id, $"/{k} operations {v.GetProperty("operations").GetString()}", changed, v, failures);
                }
            }
        }

        Assert.That(variantsChecked, Is.GreaterThanOrEqualTo(500));
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures)");
    }

    [Test]
    public void Stockholm_Operations_AreMatchDeletionInsertion_PerColumn()
    {
        const string text = "# STOCKHOLM 1.0\nA  AG-T\nB  AGAT\nC  AG.T\n//\n";
        // column 2 mixes '-' and '.': the reference asserts (Bio.Align.stockholm: assert operations[i] != ord("D"))
        Assert.Throws<InvalidOperationException>(() => AlignmentFormats.Parse(text, AlignmentFileFormat.Stockholm));
        const string ok = "# STOCKHOLM 1.0\nA  AC-.G-T\nB  AC-.GAT\nC  A.CAG-T\n//\n";
        var al = AlignmentFormats.Parse(ok, AlignmentFileFormat.Stockholm).Single();
        Assert.That(al.Operations, Is.EqualTo("MIDIMDM"));
    }
}
