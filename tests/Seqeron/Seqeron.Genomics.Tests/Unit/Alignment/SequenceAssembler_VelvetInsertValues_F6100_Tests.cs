// ASSEMBLY-DBG-001 F6100-F6103 — velvetg insert-length values: a deviation without an insert length, 0 / tiny values, long-library values.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md; TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 run2.c (setInsertLengths), scaffold.c (estimateMissingInsertLengths, readjustConnection, expectedNumberOfConnections), shortReadPairs.c.
// Oracle: tools/review/oracles/B10/velvet_insert_values_real_oracle.py (installed velveth / velvetg 1.2.10); contigs frozen in TestData/Assembly.

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetInsertValues_F6100_Tests
{
    private const string Corpus = "velvet_insert_values_f6100_real.jsonl";

    private static List<string> Strings(JsonElement row, string name) =>
        row.TryGetProperty(name, out var v) ? v.EnumerateArray().Select(x => x.GetString()!).ToList() : [];

    private static double? Optional(JsonElement row, string name) => row.TryGetProperty(name, out var v) ? v.GetDouble() : null;

    private static List<(int, int)> Interleaved(int offset, int count) =>
        Enumerable.Range(0, count / 2).Select(i => (offset + 2 * i, offset + 2 * i + 1)).ToList();

    private static List<string> Key(IEnumerable<string> contigs) =>
        contigs.Select(Canonical).OrderBy(c => c.ToUpperInvariant(), StringComparer.Ordinal).ThenBy(c => c, StringComparer.Ordinal).ToList();

    private static string Canonical(string c)
    {
        string r = new(c.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', var o => o }).ToArray());
        return string.CompareOrdinal(c.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? c : r;
    }

    private static List<string> Run(JsonElement row)
    {
        var reads = new List<string>();
        var libraries = new List<PebbleLibrary>();
        foreach (var n in new[] { "1", "2" })
        {
            var r = Strings(row, "reads" + n);
            if (r.Count == 0) continue;
            libraries.Add(new PebbleLibrary(Interleaved(reads.Count, r.Count), Optional(row, "ins" + n), Optional(row, "sd" + n)));
            reads.AddRange(r);
        }

        var longs = Strings(row, "readsL");
        var longLibrary = longs.Count > 0 ? new PebbleLongReadLibrary(Interleaved(0, longs.Count), Optional(row, "insL"), Optional(row, "sdL")) : null;
        return Key(ResolveRepeatsWithLibraries(reads, libraries, row.GetProperty("k").GetInt32(), row.GetProperty("exp").GetDouble(),
            longReads: longs.Count > 0 ? longs : null, longReadLibrary: longLibrary));
    }

    private static void EqualVelvetg(string prefix, int expectedRows)
    {
        var rows = OracleData.ReadRows(Corpus).Where(r => r.GetProperty("name").GetString()!.StartsWith(prefix, StringComparison.Ordinal)).ToList();
        Assert.That(rows, Has.Count.EqualTo(expectedRows));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
                Assert.That(Run(row), Is.EqualTo(Strings(row, "velvet")), row.GetProperty("name").GetString());
        });
    }

    // F6100: run2.c keeps a given -ins_length_sd for a library without -ins_length; it weights the pairs when no pair lies on one node.
    [Test]
    public void DeviationWithoutInsertLength_EqualsVelvetg()
    {
        EqualVelvetg("sd_only_", 6);
        // In every row the binary's output without -ins_length_sd differs, so the deviation really is used.
        foreach (var row in OracleData.ReadRows(Corpus).Where(r => r.TryGetProperty("without_sd", out _)))
            Assert.That(Strings(row, "without_sd"), Is.Not.EqualTo(Strings(row, "velvet")), row.GetProperty("name").GetString());
    }

    // F6101-F6102: insert length 0, deviation 0 and insert / 10 = 0 run as in velvetg, including the NaN distances and int32 overflow of the binary.
    [Test]
    public void ZeroAndTinyInsertValues_EqualVelvetg() => EqualVelvetg("zero_", 11);

    // F6103: velvetg does not sign-check -ins_length_long / -ins_length_long_sd.
    [Test]
    public void UncheckedLongLibraryValues_EqualVelvetg() => EqualVelvetg("long_", 3);
}
