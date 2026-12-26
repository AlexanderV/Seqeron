using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP108 (F401, R15-7a items 5 and 8): <see cref="AlignIo.Write"/> equals <c>Bio.AlignIO.write</c> of Biopython 1.88 on the rows of TestData/Alignment/alignio_extras_oracle.jsonl.gz
/// (scripts/alignment/generate_alignio_extras_oracle.py): group <c>accession</c> = 330 Stockholm alignments whose <c>accession</c> annotation is not a string (None, bool, int, float, list, dict; the exact AttributeError text of
/// <c>text.replace</c>), group <c>astral</c> = at least 300 texts per format of the WP106 oracle with identifiers, names, descriptions and sequences outside the Basic Multilingual Plane (Python counts, slices and pads in code points,
/// .NET strings in UTF-16 units), with their refusals.
/// </summary>
[TestFixture]
public class AlignIo_Extras_Oracle_Tests
{
    private static readonly string[] Formats = ["fasta", "fasta-2line", "clustal", "phylip", "phylip-sequential", "phylip-relaxed", "stockholm", "nexus", "maf", "mauve", "tab", "pir"];

    [Test]
    public void AlignIo_Write_EqualsBiopythonAlignIO_OnAccessionAndAstralRows()
    {
        var rows = AlignIo_Oracle_Tests.Rows("alignio_extras_oracle.jsonl.gz");
        var texts = rows.Where(r => r.GetProperty("group").GetString() == "astral" && r.GetProperty("result").GetProperty("kind").GetString() == "text").GroupBy(r => r.GetProperty("format").GetString()!).ToDictionary(g => g.Key, g => g.Count());
        foreach (string format in Formats)
            Assert.That(texts.GetValueOrDefault(format), Is.GreaterThanOrEqualTo(300), format);
        Assert.That(rows.Count(r => r.GetProperty("group").GetString() == "accession"), Is.GreaterThanOrEqualTo(300));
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
                result = AlignIo.Write(row.GetProperty("alignments").EnumerateArray().Select(AlignIo_Oracle_Tests.Build).ToList(), format);
            }
            catch (Exception e)
            {
                error = e;
            }

            if (expected.GetProperty("kind").GetString() == "text")
            {
                if (error is not null)
                    failures.Add($"row {id} {format}: threw {AlignIo_Oracle_Tests.PythonType(error)}: {error.Message}");
                else if (result!.Value.Text != expected.GetProperty("value").GetString())
                    failures.Add($"row {id} {format}: text differs");
                else if (result.Value.Count != row.GetProperty("count").GetInt32())
                    failures.Add($"row {id} {format}: count differs");
                continue;
            }

            string type = expected.GetProperty("type").GetString()!;
            string message = expected.GetProperty("message").GetString()!;
            if (error is null)
                failures.Add($"row {id} {format}: expected {type}: {message}, wrote");
            else if (AlignIo_Oracle_Tests.PythonType(error) != type || error.Message != message)
                failures.Add($"row {id} {format}: expected {type}: {message} / got {AlignIo_Oracle_Tests.PythonType(error)}: {error.Message}");
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(15)) + $"\n({failures.Count} failures of {rows.Count} rows)");
    }
}
