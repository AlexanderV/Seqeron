using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108b (F404, R15-7a item 7, second part): <see cref="AlignIo.Write(IEnumerable{MultipleSeqAlignment}, string)"/> for <c>embl</c>, <c>gb</c>, <c>genbank</c> and <c>imgt</c> equals <c>Bio.AlignIO.write</c> of Biopython 1.88 (Bio/SeqIO/InsdcIO.py) on the rows of
/// TestData/Alignment/seqio_insdc_oracle.jsonl.gz (scripts/alignment/generate_seqio_insdc_oracle.py, generated twice and compared): at least 330 texts per format and the refusals (missing molecule type, white space in the locus, accession with space or semicolon,
/// locus line checks, annotation values of the wrong Python type, features without type or location, undefined sequences without CONTIG) with exception type, message, count and the <c>BiopythonWarning</c>s. Group <c>undefined</c>: <c>Seq(None, length=n)</c>
/// offered to the other writers of <c>AlignIO.write</c>.
/// JSON convention of the record model: see <see cref="SeqIoInsdcWriter"/>.
/// </summary>
[TestFixture]
public class SeqIoInsdc_Oracle_Tests
{
    private static readonly string[] Formats = ["embl", "gb", "genbank", "imgt"];

    internal static string TypeOf(Exception e) => e switch
    {
        PythonUndefinedSequenceErrorException => "UndefinedSequenceError",
        PythonNotImplementedErrorException => "NotImplementedError",
        PythonOverflowErrorException => "OverflowError",
        PythonTypeErrorException => "TypeError",
        PythonIndexErrorException => "IndexError",
        PythonAttributeErrorException => "AttributeError",
        PythonNonTerminationException => "NonTermination",
        PythonStreamModeErrorException => "StreamModeError",
        NexusException => "NexusError",
        ArgumentException => "ValueError",
        InvalidOperationException => "AssertionError",
        _ => e.GetType().Name,
    };

    private static JsonObject Obj(JsonElement e) => (JsonObject)JsonNode.Parse(e.GetRawText())!;

    internal static MultipleSeqAlignment Build(JsonElement spec)
    {
        var records = new List<SeqRecord>();
        foreach (var r in spec.GetProperty("records").EnumerateArray())
        {
            long? undefined = r.TryGetProperty("undefined_length", out var u) && u.ValueKind == JsonValueKind.Number ? u.GetInt64() : null;
            var features = r.TryGetProperty("features", out var f) ? f.EnumerateArray().Select(x => SeqFeatureJson.FromJson(JsonNode.Parse(x.GetRawText()))).ToList() : [];
            records.Add(new SeqRecord(
                r.GetProperty("seq").GetString()!,
                r.GetProperty("id").GetString(),
                r.GetProperty("name").GetString(),
                r.GetProperty("description").GetString(),
                Obj(r.GetProperty("annotations")),
                Obj(r.GetProperty("letter_annotations")),
                r.GetProperty("dbxrefs").EnumerateArray().Select(x => x.GetString()!),
                features,
                undefined));
        }

        return new MultipleSeqAlignment(records);
    }

    private static string FirstDifference(string expected, string actual)
    {
        var e = expected.Split('\n');
        var a = actual.Split('\n');
        for (int i = 0; i < Math.Max(e.Length, a.Length); i++)
        {
            string x = i < e.Length ? e[i] : "<end>";
            string y = i < a.Length ? a[i] : "<end>";
            if (x != y)
                return $"line {i}: expected '{x}' / got '{y}'";
        }

        return "";
    }

    private static List<string> Compare(JsonElement row)
    {
        var failures = new List<string>();
        int id = row.GetProperty("id").GetInt32();
        string format = row.GetProperty("format").GetString()!;
        var expected = row.GetProperty("result");
        AlignIoResult result = default;
        Exception? error = null;
        try
        {
            result = AlignIo.Write(row.GetProperty("alignments").EnumerateArray().Select(Build).ToList(), format);
        }
        catch (Exception e)
        {
            error = e;
        }

        if (expected.GetProperty("kind").GetString() == "text")
        {
            if (error is not null)
                failures.Add($"row {id} {format}: threw {TypeOf(error)}: {error.Message}");
            else if (result.Text != expected.GetProperty("value").GetString())
                failures.Add($"row {id} {format}: text differs: {FirstDifference(expected.GetProperty("value").GetString()!, result.Text)}");
            else if (result.Count != row.GetProperty("count").GetInt32())
                failures.Add($"row {id} {format}: count differs");
            else if (!result.Warnings.SequenceEqual(row.GetProperty("warnings").EnumerateArray().Select(w => w.GetString()!)))
                failures.Add($"row {id} {format}: warnings [{string.Join(" | ", result.Warnings)}] vs [{string.Join(" | ", row.GetProperty("warnings").EnumerateArray().Select(w => w.GetString()))}]");
            return failures;
        }

        string type = expected.GetProperty("type").GetString()!;
        string message = expected.GetProperty("message").GetString()!;
        if (error is null)
            failures.Add($"row {id} {format}: expected {type}: {message}, wrote");
        else if (TypeOf(error) != type || error.Message != message)
            failures.Add($"row {id} {format}: expected {type}: {message} / got {TypeOf(error)}: {error.Message}");
        return failures;
    }

    [Test]
    public void AlignIo_Write_InsdcFormats_EqualBiopython()
    {
        var rows = AlignIo_Oracle_Tests.Rows("seqio_insdc_oracle.jsonl.gz").Where(r => r.GetProperty("group").GetString() == "writer").ToList();
        foreach (string format in Formats)
            Assert.That(rows.Count(r => r.GetProperty("format").GetString() == format && r.GetProperty("result").GetProperty("kind").GetString() == "text"), Is.GreaterThanOrEqualTo(300), format);
        var failures = rows.SelectMany(Compare).ToList();
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }

    [Test]
    public void AlignIo_Write_UndefinedSequence_OtherWriters_EqualBiopython()
    {
        var rows = AlignIo_Oracle_Tests.Rows("seqio_insdc_oracle.jsonl.gz").Where(r => r.GetProperty("group").GetString() == "undefined").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        var failures = rows.SelectMany(Compare).ToList();
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }
}
