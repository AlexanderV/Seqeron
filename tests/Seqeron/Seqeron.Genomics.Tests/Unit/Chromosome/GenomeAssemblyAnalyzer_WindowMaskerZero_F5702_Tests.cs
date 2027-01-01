// ASSEMBLY-REPEAT-001 F5702 — windowmasker -t_extend 0 and the unit-counts table of a genome without a countable unit.
// Evidence: docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md; TestSpec: tests/TestSpecs/ASSEMBLY-REPEAT-001.md
// Oracle: tools/review/oracles/B10/windowmasker_zero_real_oracle.py (installed BLAST+ 2.12.0 windowmasker -mk_counts / -ustat).

using System.Security.Cryptography;
using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerZero_F5702_Tests
{
    private static List<(string, string)> Sequences(JsonElement row, string name) =>
        row.GetProperty(name).EnumerateArray().Select(e => (e[0].GetString()!, e[1].GetString()!)).ToList();

    private static int? Option(JsonElement row, string name) =>
        row.GetProperty("options").TryGetProperty(name, out var v) ? v.GetInt32() : null;

    private static WindowMaskerCountsFormat Format(JsonElement row) => row.GetProperty("fmt").GetString() switch
    {
        "ascii" => WindowMaskerCountsFormat.Ascii,
        "oascii" => WindowMaskerCountsFormat.OAscii,
        "binary" => WindowMaskerCountsFormat.Binary,
        _ => WindowMaskerCountsFormat.OBinary,
    };

    [Test]
    public void CountsFilesAndMasks_EqualWindowMasker()
    {
        var rows = OracleData.ReadRows("windowmasker_zero_f5702_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(38));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
            {
                string name = row.GetProperty("name").GetString()!;
                byte[] bytes = GenerateWindowMaskerCounts(Sequences(row, "genome"), row.GetProperty("unit").GetInt32()).ToBytes(Format(row));
                Assert.That(Convert.ToHexStringLower(SHA256.HashData(bytes)), Is.EqualTo(row.GetProperty("sha256").GetString()), name + " counts");

                List<(string, int, int)> Mask() => FindRepetitiveRegions(Sequences(row, "target"), minCopies: Option(row, "t_thres"), extendCopies: Option(row, "t_extend"),
                        options: new WindowMaskerOptions { TLow = Option(row, "t_low"), THigh = Option(row, "t_high") }, counts: ParseWindowMaskerCounts(bytes))
                    .Select(r => (r.SequenceId, r.Start, r.End)).ToList();

                var mask = row.GetProperty("mask");
                if (mask.ValueKind == JsonValueKind.Null)
                    Assert.Throws<InvalidDataException>(() => Mask(), name + ": the tool exits with an error");
                else
                    Assert.That(Mask(), Is.EqualTo(mask.EnumerateArray().Select(m => (m[0].GetString()!, m[1].GetInt32(), m[2].GetInt32())).ToList()), name);
            }
        });
    }

    [Test]
    public void ExtendCopiesZero_IsOmitted_WithoutATable()
    {
        var seqs = new[] { ("s", string.Concat(Enumerable.Repeat("ACGGTCATTGCA", 20)) + "TTGACCGTAAGGCATCGATCGGATCCAT") };
        Assert.Multiple(() =>
        {
            Assert.That(FindRepetitiveRegions(seqs, 6, extendCopies: 0).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 6).ToList()));
            Assert.That(FindRepetitiveRegions(seqs, 6, 3, extendCopies: 0).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 6, 3).ToList()));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 6, 3, extendCopies: -1));
        });
    }
}
