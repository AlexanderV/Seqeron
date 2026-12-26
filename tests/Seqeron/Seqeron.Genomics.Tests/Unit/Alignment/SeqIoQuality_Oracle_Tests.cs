using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108 (F403, R15-7a item 7, first part): <see cref="AlignIo.Write(IEnumerable{MultipleSeqAlignment}, string)"/> for <c>fastq</c>, <c>fastq-sanger</c>, <c>fastq-solexa</c>, <c>fastq-illumina</c>, <c>qual</c> and <c>phd</c> equals
/// <c>Bio.AlignIO.write</c> of Biopython 1.88 on the rows of TestData/Alignment/seqio_quality_oracle.jsonl.gz (scripts/alignment/generate_seqio_quality_oracle.py, generated twice and compared): at least 330 texts per format and the
/// refusals (no score annotation, None scores, string annotations, blank descriptions, <c>chr()</c> of a negative code, <c>10 ** y</c> overflow, PHD comment values of every type, an empty sequence) with exception type, message, alignment count and the
/// <c>BiopythonWarning</c>s (data loss above 93 / 62, Solexa score below -5); group <c>nonterminating</c>: 330 QUAL records whose first score is wider than the line of the writer (the reference never ends: three runs hit the 0.6 s / 3 GiB limit; the port ends with
/// <see cref="PythonNonTerminationException"/>, the same alignment with narrow scores is written).
/// </summary>
[TestFixture]
public class SeqIoQuality_Oracle_Tests
{
    private static readonly string[] Formats = ["fastq", "fastq-sanger", "fastq-solexa", "fastq-illumina", "qual", "phd"];

    private static string TypeOf(Exception e) => e switch
    {
        PythonOverflowErrorException => "OverflowError",
        PythonTypeErrorException => "TypeError",
        PythonIndexErrorException => "IndexError",
        PythonAttributeErrorException => "AttributeError",
        PythonNonTerminationException => "NonTermination",
        ArgumentException => "ValueError",
        InvalidOperationException => "AssertionError",
        _ => e.GetType().Name,
    };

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

    [Test]
    public void AlignIo_Write_QualityFormats_EqualBiopython()
    {
        var rows = AlignIo_Oracle_Tests.Rows("seqio_quality_oracle.jsonl.gz");
        var writer = rows.Where(r => r.GetProperty("group").GetString() == "writer").ToList();
        foreach (string format in Formats)
            Assert.That(writer.Count(r => r.GetProperty("format").GetString() == format && r.GetProperty("result").GetProperty("kind").GetString() == "text"), Is.GreaterThanOrEqualTo(300), format);
        var failures = new List<string>();
        foreach (var row in writer)
        {
            int id = row.GetProperty("id").GetInt32();
            string format = row.GetProperty("format").GetString()!;
            var expected = row.GetProperty("result");
            AlignIoResult result = default;
            Exception? error = null;
            try
            {
                result = AlignIo.Write(row.GetProperty("alignments").EnumerateArray().Select(AlignIo_Oracle_Tests.Build).ToList(), format);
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
                continue;
            }

            string type = expected.GetProperty("type").GetString()!;
            string message = expected.GetProperty("message").GetString()!;
            if (error is null)
                failures.Add($"row {id} {format}: expected {type}: {message}, wrote");
            else if (TypeOf(error) != type || error.Message != message)
                failures.Add($"row {id} {format}: expected {type}: {message} / got {TypeOf(error)}: {error.Message}");
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {writer.Count} rows)");
    }

    [Test]
    public void AlignIo_Write_Qual_WithAScoreWiderThanTheLine_DoesNotTerminateInTheReference()
    {
        var rows = AlignIo_Oracle_Tests.Rows("seqio_quality_oracle.jsonl.gz").Where(r => r.GetProperty("group").GetString() == "nonterminating").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        var failures = new List<string>();
        foreach (var row in rows)
        {
            int id = row.GetProperty("id").GetInt32();
            Assert.That(row.GetProperty("limit_hits").GetInt32(), Is.EqualTo(3));
            try
            {
                AlignIo.Write(row.GetProperty("alignments").EnumerateArray().Select(AlignIo_Oracle_Tests.Build).ToList(), "qual");
                failures.Add($"row {id}: wrote");
            }
            catch (PythonNonTerminationException)
            {
            }

            try
            {
                AlignIo.Write(row.GetProperty("control_alignments").EnumerateArray().Select(AlignIo_Oracle_Tests.Build).ToList(), "qual");
            }
            catch (Exception e)
            {
                failures.Add($"row {id}: control threw {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(10)));
    }
}
