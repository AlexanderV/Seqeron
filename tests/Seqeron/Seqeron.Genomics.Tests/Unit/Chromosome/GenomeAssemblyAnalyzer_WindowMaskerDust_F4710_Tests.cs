// F4710 - windowmasker -dust / -dust_level in the masking stage.
// Sources (ncbi-cxx-toolkit, read as text): app/winmasker/win_mask_app.cpp, app/winmasker/win_mask_sdust_masker.cpp, algo/winmask/seq_masker.cpp (MergeMaskInfo), algo/dustmask/symdust.cpp.
// Oracle: apt windowmasker 2.12.0: tools/review/oracles/B10/windowmasker_dust_real.py -> TestData/Assembly/windowmasker_f4710_dust_real.jsonl.gz.

using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerDust_F4710_Tests
{
    private static List<(int Seq, int Start, int End)> Expected(JsonElement row, string name)
        => row.GetProperty(name).EnumerateArray()
            .SelectMany((list, i) => list.EnumerateArray().Select(p => (i, p[0].GetInt32(), p[1].GetInt32()))).ToList();

    [Test]
    public void FindRepetitiveRegions_WithDust_EqualsRealWindowmasker()
    {
        var failures = new List<int>();
        int rows = 0, changed = 0;
        foreach (var row in OracleData.ReadRows("windowmasker_f4710_dust_real.jsonl"))
        {
            rows++;
            var sequences = row.GetProperty("sequences").EnumerateArray().Select((s, i) => (Id: i.ToString(), Sequence: s.GetString()!)).ToList();
            var counts = ParseWindowMaskerCounts(row.GetProperty("counts").GetString()!);
            int? window = row.GetProperty("window").ValueKind == JsonValueKind.Null ? null : row.GetProperty("window").GetInt32();
            var options = new WindowMaskerOptions { Dust = true };
            if (row.GetProperty("level").ValueKind != JsonValueKind.Null) options = options with { DustLevel = row.GetProperty("level").GetInt32() };

            List<(int, int, int)> Run(WindowMaskerOptions? o)
                => FindRepetitiveRegions(sequences, windowSize: window, options: o, counts: counts).Select(r => (int.Parse(r.SequenceId), r.Start, r.End)).ToList();

            var expected = Expected(row, "dust");
            if (!expected.SequenceEqual(Expected(row, "plain"))) changed++;
            if (!Run(options).SequenceEqual(expected) || !Run(null).SequenceEqual(Expected(row, "plain"))) failures.Add(row.GetProperty("seed").GetInt32());
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Is.EqualTo(400));
            Assert.That(changed, Is.GreaterThan(200));
            Assert.That(failures, Is.Empty);
        });
    }

    [Test]
    public void Dust_ShortSequenceAndInvalidLevel()
    {
        var sequences = new[] { ("s", new string('A', 10)) };
        var regions = FindRepetitiveRegions(sequences, options: new WindowMaskerOptions { Dust = true }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(regions.Select(r => (r.Start, r.End, r.Copies)), Is.EqualTo(new[] { (0, 9, 0) }), "shorter than the window: dust only, no unit");
            Assert.That(FindRepetitiveRegions(sequences).ToList(), Is.Empty);
            foreach (int level in new[] { 1, 65 })
                Assert.That(() => FindRepetitiveRegions(sequences, options: new WindowMaskerOptions { Dust = true, DustLevel = level }).ToList(),
                    NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
