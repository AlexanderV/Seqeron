using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108c (F408): slicing and addition of <see cref="SeqRecord"/>s whose sequence is defined, undefined (<c>Seq(None, length=n)</c>) or partially defined (<c>Seq({start: letters}, length=n)</c>) -
/// <see cref="SeqContent"/> and <see cref="SeqRecord.Slice"/>, <see cref="SeqRecord.Add(SeqRecord)"/>, <see cref="SeqRecord.Add(string)"/>, <see cref="SeqRecord.Add(SeqContent)"/>, <see cref="SeqRecord.AddLeft(string)"/>,
/// <see cref="SeqRecord.AddLeft(SeqContent)"/> and <see cref="SeqFeature.Extract"/> with a <see cref="PythonSeq"/> parent that has a <see cref="PythonSeq.Content"/> - equal Biopython 1.88 on the rows of TestData/Alignment/seqrecord_undefined_oracle.jsonl.gz (scripts/alignment/generate_seqrecord_undefined_oracle.py, run twice and
/// compared byte for byte): per row the sequence is snapshotted with its length, <c>repr</c>, <c>str</c> (or the <c>UndefinedSequenceError</c> message), <c>defined</c>, <c>defined_ranges</c>, the storage class,
/// the segments of a partial storage in the insertion order of the Python dict and the <c>reverse_complement</c>; the record with its features, letter annotations and annotations.
/// </summary>
[TestFixture]
public class SeqRecordUndefined_Oracle_Tests
{
    private static List<JsonElement> Rows()
    {
        const string resource = "Seqeron.Genomics.Tests.TestData.Alignment.seqrecord_undefined_oracle.jsonl.gz";
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is { Length: > 0 })
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static SeqContent BuildSeq(JsonElement s)
    {
        switch (s.GetProperty("k").GetString())
        {
            case "defined":
                return SeqContent.Defined(s.GetProperty("text").GetString()!);
            case "undefined":
                return SeqContent.Undefined(s.GetProperty("length").GetInt64());
            default:
                {
                    // the Python dict {start: letters}: a repeated start keeps the last letters
                    var segments = new Dictionary<long, string>();
                    foreach (var p in s.GetProperty("segments").EnumerateArray())
                        segments[p[0].GetInt64()] = p[1].GetString()!;
                    return SeqContent.Partial(s.GetProperty("length").GetInt64(), segments);
                }
        }
    }

    private static SeqRecord BuildRecord(JsonElement r) => new(
        BuildSeq(r.GetProperty("seq")), r.GetProperty("id").GetString(), r.GetProperty("name").GetString(), r.GetProperty("description").GetString(), SeqFeature_Oracle_Tests.Obj(r.GetProperty("annotations")),
        SeqFeature_Oracle_Tests.Obj(r.GetProperty("letter_annotations")), r.GetProperty("dbxrefs").EnumerateArray().Select(x => x.GetString()!), r.GetProperty("features").EnumerateArray().Select(SeqFeature_Oracle_Tests.BuildFeature));

    private static JsonNode SeqSnapshot(SeqContent q)
    {
        var o = new JsonObject
        {
            ["len"] = q.Length, ["repr"] = q.Repr(), ["str"] = SeqFeature_Oracle_Tests.Guard(() => q.Text), ["defined"] = q.IsDefined,
            ["defined_ranges"] = new JsonArray([.. q.DefinedRanges.Select(r => (JsonNode?)new JsonArray(r.Start, r.End))]),
            ["storage"] = q.Kind switch { SeqContentKind.Defined => "bytes", SeqContentKind.Undefined => "undefined", _ => "partial" },
        };
        if (q.Kind == SeqContentKind.PartiallyDefined)
            o["segments"] = new JsonArray([.. q.Segments.Select(s => (JsonNode?)new JsonArray(s.Key, s.Value))]);
        o["reverse_complement"] = SeqFeature_Oracle_Tests.Guard(() => q.ReverseComplement().Repr());
        return o;
    }

    private static JsonNode RecordSnapshot(SeqRecord r) => new JsonObject
    {
        ["seq"] = SeqSnapshot(r.Content), ["id"] = r.Id, ["name"] = r.Name, ["description"] = r.Description, ["annotations"] = r.Annotations.DeepClone(), ["letter_annotations"] = r.LetterAnnotations.DeepClone(),
        ["dbxrefs"] = new JsonArray([.. r.DbXrefs.Select(x => (JsonNode?)JsonValue.Create(x))]), ["features"] = new JsonArray([.. r.Features.Select(f => (JsonNode?)SeqFeature_Oracle_Tests.FeatureSnapshot(f))]),
    };

    private static JsonNode? Work(JsonElement row)
    {
        if (row.GetProperty("op").GetString() == "slice")
        {
            var sl = row.GetProperty("slice").EnumerateArray().Select(e => e.ValueKind == JsonValueKind.Null ? (int?)null : e.GetInt32()).ToList();
            var rec = BuildRecord(row.GetProperty("spec"));
            return new JsonObject
            {
                ["slice"] = RecordSnapshot(rec.Slice(new PySlice(sl[0], sl[1], sl[2]))),
                ["index"] = new JsonArray([.. row.GetProperty("probes").EnumerateArray().Select(p => (JsonNode?)SeqFeature_Oracle_Tests.Guard(() => rec[p.GetInt32()]))]),
            };
        }

        if (row.GetProperty("op").GetString() == "extract")
        {
            var feature = SeqFeature_Oracle_Tests.BuildFeature(row.GetProperty("feature"));
            var extracted = feature.Extract(PythonSeq.Of(PythonSeqKind.Seq, BuildSeq(row.GetProperty("seq"))));
            return new JsonObject { ["type"] = extracted.TypeName, ["seq"] = SeqSnapshot(extracted.ToContent()) };
        }

        var left = BuildRecord(row.GetProperty("left"));
        return row.GetProperty("mode").GetString() switch
        {
            "rr" => RecordSnapshot(left.Add(BuildRecord(row.GetProperty("right")))),
            "rs" => RecordSnapshot(left.Add(row.GetProperty("text").GetString()!)),
            "rS" => RecordSnapshot(left.Add(BuildSeq(row.GetProperty("operand")))),
            "sr" => RecordSnapshot(left.AddLeft(row.GetProperty("text").GetString()!)),
            _ => RecordSnapshot(left.AddLeft(BuildSeq(row.GetProperty("operand")))),
        };
    }

    private static void Check(string op)
    {
        var rows = Rows().Where(r => r.GetProperty("op").GetString() == op).ToList();
        Assert.That(rows.Count(r => r.GetProperty("result").GetProperty("kind").GetString() == "ok"), Is.GreaterThanOrEqualTo(300), op);
        var failures = new List<string>();
        foreach (var row in rows)
        {
            var got = SeqFeature_Oracle_Tests.Guard(() => Work(row));
            var want = JsonNode.Parse(row.GetProperty("result").GetRawText());
            if (!JsonNode.DeepEquals(SeqFeature_Oracle_Tests.Normalize(want), SeqFeature_Oracle_Tests.Normalize(got)))
            {
                string a = want!.ToJsonString(), b = got.ToJsonString();
                int at = 0;
                while (at < a.Length && at < b.Length && a[at] == b[at])
                    at++;
                int from = Math.Max(0, at - 80);
                failures.Add($"row {row.GetProperty("id").GetInt32()} ({op}): differs at {at}: want ...{a.Substring(from, Math.Min(200, a.Length - from))} got ...{b.Substring(from, Math.Min(200, b.Length - from))}");
            }
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(6)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }

    [Test]
    public void Slice_OfDefinedUndefinedAndPartiallyDefinedRecords_EqualsBiopython() => Check("slice");

    [Test]
    public void Add_OfDefinedUndefinedAndPartiallyDefinedRecords_EqualsBiopython() => Check("add");

    [Test]
    public void Extract_OfDefinedUndefinedAndPartiallyDefinedParents_EqualsBiopython() => Check("extract");

    [Test]
    public void Oracle_CoversTheThreeStorageClasses_InSlicesAndSums()
    {
        var rows = Rows();
        string Storage(JsonElement r) => r.GetProperty("op").GetString() switch
        {
            "slice" => r.GetProperty("result").GetProperty("value").GetProperty("slice").GetProperty("seq").GetProperty("storage").GetString()!,
            "extract" => r.GetProperty("result").GetProperty("value").GetProperty("seq").GetProperty("storage").GetString()!,
            _ => r.GetProperty("result").GetProperty("value").GetProperty("seq").GetProperty("storage").GetString()!,
        };
        foreach (string op in new[] { "slice", "add", "extract" })
            foreach (string storage in new[] { "bytes", "undefined", "partial" })
                Assert.That(rows.Count(r => r.GetProperty("op").GetString() == op && r.GetProperty("result").GetProperty("kind").GetString() == "ok" && Storage(r) == storage), Is.GreaterThanOrEqualTo(3), $"{op} {storage}");
        foreach (string mode in new[] { "rr", "rs", "rS", "sr", "Sr" })
            Assert.That(rows.Count(r => r.GetProperty("op").GetString() == "add" && r.GetProperty("mode").GetString() == mode && r.GetProperty("result").GetProperty("kind").GetString() == "ok"), Is.GreaterThanOrEqualTo(40), mode);
    }
}
