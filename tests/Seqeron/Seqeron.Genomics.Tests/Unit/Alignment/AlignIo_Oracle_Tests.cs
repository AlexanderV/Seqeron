using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP106 (F397, R14-10c): <see cref="AlignIo"/> equals <c>Bio.AlignIO.write</c> / <c>format(alignment, fmt)</c> of Biopython 1.88 on the rows of TestData/Alignment/alignio_writer_oracle.jsonl.gz
/// (scripts/alignment/generate_alignio_writer_oracle.py): per format (fasta, fasta-2line, clustal, phylip, phylip-sequential, phylip-relaxed, stockholm, nexus, maf, mauve, tab, pir) at least 300 generated file texts of 0 - 3 alignments
/// (ids with white space, ':' ';' '(' ')' ',' and tabs, descriptions with line breaks and white space only, molecule types, start / end / strand / size annotations, letter and column annotations, Clustal version / star info, MAF block annotations) and
/// the refusals (empty, upper-case, reading-only, unknown and binary formats, empty alignments, repeated names, dots, duplicate identifiers); the file text byte for byte, the count, and the exception type and message of every refusal.
/// </summary>
[TestFixture]
public class AlignIo_Oracle_Tests
{
    internal static List<JsonElement> Rows(string file = "alignio_writer_oracle.jsonl.gz")
    {
        string resource = "Seqeron.Genomics.Tests.TestData.Alignment." + file;
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is { Length: > 0 })
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static JsonObject Obj(JsonElement e) => (JsonObject)JsonNode.Parse(e.GetRawText())!;

    internal static MultipleSeqAlignment Build(JsonElement spec)
    {
        var records = new List<SeqRecord>();
        foreach (var r in spec.GetProperty("records").EnumerateArray())
        {
            records.Add(new SeqRecord(
                r.GetProperty("seq").GetString()!,
                r.GetProperty("id").GetString(),
                r.GetProperty("name").GetString(),
                r.GetProperty("description").GetString(),
                Obj(r.GetProperty("annotations")),
                Obj(r.GetProperty("letter_annotations")),
                r.GetProperty("dbxrefs").EnumerateArray().Select(x => x.GetString()!)));
        }

        var alignment = new MultipleSeqAlignment(records, Obj(spec.GetProperty("annotations")), Obj(spec.GetProperty("column_annotations")));
        var priv = spec.GetProperty("private");
        if (priv.TryGetProperty("_version", out var version))
            alignment.ClustalVersion = version.GetString();
        if (priv.TryGetProperty("_star_info", out var star))
            alignment.StarInfo = star.GetString();
        if (priv.TryGetProperty("_annotations", out var maf))
            alignment.MafAnnotations = Obj(maf);
        return alignment;
    }

    internal static string PythonType(Exception e) => e switch
    {
        PythonAttributeErrorException => "AttributeError",
        PythonStreamModeErrorException => "StreamModeError",
        PythonIndexErrorException => "IndexError",
        PythonTypeErrorException => "TypeError",
        NexusException => "NexusError",
        InvalidOperationException => "AssertionError",
        ArgumentException => "ValueError",
        _ => e.GetType().Name,
    };

    [Test]
    public void AlignIo_Write_EqualsBiopythonAlignIO_OnTheOracleRows()
    {
        var rows = Rows();
        var perFormat = rows.Where(r => r.GetProperty("result").GetProperty("kind").GetString() == "text").GroupBy(r => r.GetProperty("format").GetString()!).ToDictionary(g => g.Key, g => g.Count());
        foreach (string format in new[] { "fasta", "fasta-2line", "clustal", "phylip", "phylip-sequential", "phylip-relaxed", "stockholm", "nexus", "maf", "mauve", "tab", "pir" })
            Assert.That(perFormat.GetValueOrDefault(format), Is.GreaterThanOrEqualTo(300), format);
        var failures = new List<string>();
        foreach (var row in rows)
        {
            int id = row.GetProperty("id").GetInt32();
            string format = row.GetProperty("format").GetString()!;
            var expected = row.GetProperty("result");
            AlignIoResult? result = null;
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
                    failures.Add($"row {id} {format}: threw {PythonType(error)}: {error.Message}");
                else if (result!.Value.Text != expected.GetProperty("value").GetString())
                    failures.Add($"row {id} {format}: text differs");
                else if (result.Value.Count != row.GetProperty("count").GetInt32())
                    failures.Add($"row {id} {format}: count {result.Value.Count} <> {row.GetProperty("count").GetInt32()}");
                continue;
            }

            string type = expected.GetProperty("type").GetString()!;
            string message = expected.GetProperty("message").GetString()!;
            if (error is null)
                failures.Add($"row {id} {format}: expected {type}: {message}, wrote");
            else if (PythonType(error) != type || error.Message != message)
                failures.Add($"row {id} {format}: expected {type}: {message} / got {PythonType(error)}: {error.Message}");
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }

    [Test]
    public void AlignIo_Format_EmptySpecificationIsStr_AndMatchesWrite()
    {
        var alignment = new MultipleSeqAlignment([new SeqRecord("ACGT", "a"), new SeqRecord("AC-T", "b")]);
        Assert.That(AlignIo.Format(alignment, ""), Is.EqualTo(alignment.ToString()));
        Assert.That(AlignIo.Format(alignment, "clustal"), Does.StartWith("CLUSTAL X (1.81) multiple sequence alignment\n\n\na"));
        Assert.That(AlignIo.Format(alignment, "fasta"), Is.EqualTo(">a <unknown description>\nACGT\n>b <unknown description>\nAC-T\n"));
        Assert.That(AlignIo.Write(alignment, "phylip").Count, Is.EqualTo(1));
        // fastq is implemented (F403): records without quality annotation raise Biopython's ValueError.
        Assert.Throws<PythonValueErrorException>(() => AlignIo.Write(alignment, "fastq"));
        // genbank / embl / imgt are implemented (F404): records without molecule_type raise Biopython's ValueError.
        var ex = Assert.Throws<PythonValueErrorException>(() => AlignIo.Write(alignment, "genbank"));
        Assert.That(ex!.Message, Is.EqualTo("missing molecule_type in annotations"));
    }
}
