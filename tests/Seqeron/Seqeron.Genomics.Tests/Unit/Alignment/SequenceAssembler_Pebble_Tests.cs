// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R1-WP31 (A2-6c) — Velvet Pebble read-pair repeat resolution (ResolveRepeatsWithReadPairs)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R1-WP31 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 shortReadPairs.c, scaffold.c, readCoherentGraph.c (dzerbino/velvet, read as text); Zerbino et al. 2009.
// Oracle: tools/review/oracles/B10/pebble_oracle.py (independent Python transcription), 6 simulated genomes A-R-B-spacer-C-R-D
//         embedded as TestData/Assembly/pebble_oracle.jsonl. Invariant: with correct pairs the genome is one contig through the repeat.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Pebble_Tests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("pebble_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static (List<string> Reads, List<(int, int)> Pairs) Data(JsonElement row) =>
        (row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList(),
         row.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList());

    [Test]
    public void ResolveRepeats_MatchesIndependentOracle()
    {
        foreach (var row in Rows())
        {
            var (reads, pairs) = Data(row);
            var got = ResolveRepeatsWithReadPairs(reads, pairs, row.GetProperty("k").GetInt32(), row.GetProperty("ins").GetDouble(),
                row.GetProperty("sd").GetDouble(), row.GetProperty("expCov").GetDouble(), row.GetProperty("minPair").GetInt32(), velvetGraph: false);
            var want = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            Assert.That(got, Is.EqualTo(want));
        }
    }

    [Test]
    public void ResolveRepeats_CorrectPairs_JoinGenomeThroughRepeat()
    {
        foreach (var row in Rows())
        {
            var (reads, pairs) = Data(row);
            string genome = row.GetProperty("genome").GetString()!;
            var got = ResolveRepeatsWithReadPairs(reads, pairs, 15, 200, 15, row.GetProperty("expCov").GetDouble(), velvetGraph: false);
            string longest = got[0];
            Assert.That(genome.Contains(longest) || genome.Contains(Rc(longest)), Is.True);
            Assert.That(longest.Length, Is.GreaterThanOrEqualTo(genome.Length - 8), "the repeat-split contigs are joined into one (genome ends not covered by reads are lost)");
            Assert.That(longest.Length, Is.GreaterThan(row.GetProperty("unitigs").EnumerateArray().Max(x => x.GetString()!.Length)));
        }
    }

    [Test]
    public void ResolveRepeats_NoPairs_ReturnsUnitigs()
    {
        foreach (var row in Rows())
        {
            var (reads, _) = Data(row);
            var got = ResolveRepeatsWithReadPairs(reads, [], 15, 200, 15, row.GetProperty("expCov").GetDouble(), velvetGraph: false);
            var want = row.GetProperty("unitigs").EnumerateArray().Select(x => x.GetString()!).OrderByDescending(s => s.Length).ThenBy(s => s, StringComparer.Ordinal).ToList();
            Assert.That(got, Is.EqualTo(want));
        }
    }

    [Test]
    public void ResolveRepeats_MinPairCountAboveEvidence_KeepsRepeatUnresolved()
    {
        var row = Rows()[0];
        var (reads, pairs) = Data(row);
        var got = ResolveRepeatsWithReadPairs(reads, pairs, 15, 200, 15, row.GetProperty("expCov").GetDouble(), minPairCount: 100000, velvetGraph: false);
        Assert.That(got.Count, Is.EqualTo(row.GetProperty("unitigs").GetArrayLength()));
    }

    [Test]
    public void ResolveRepeats_ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => ResolveRepeatsWithReadPairs(null!, [], 15, 200, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(["ACGT"], [], 1, 200, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(["ACGT"], [], 3, 0, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(["ACGT"], [], 3, 200, 0, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(["ACGT"], [], 3, 200, 15, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(["ACGT", "ACGT"], [(0, 5)], 3, 200, 15, 10));
        Assert.That(ResolveRepeatsWithReadPairs([], [], 15, 200, 15, 10), Is.Empty);
    }
}
