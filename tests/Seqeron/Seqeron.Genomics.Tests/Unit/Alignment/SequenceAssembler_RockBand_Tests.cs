// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R4-WP7a — Velvet Rock Band long-read repeat resolution (ResolveRepeatsWithLongReads)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP7a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 readCoherentGraph.c, passageMarker.c, run2.c (dzerbino/velvet, read as text); Zerbino and Birney 2008.
// Oracle: tools/review/oracles/B10/rockband_oracle.py (independent Python transcription with a different marker data model),
//         150 simulated genomes (single/double/triple/inverted repeats, error-free and erroneous long reads, -long_mult_cutoff 1/2/3)
//         embedded as TestData/Assembly/rockband_oracle.jsonl.gz. Invariant: with correct long reads spanning the repeats the
//         repeat-split genome is joined through the repeat (longest contig = genome substring within 12 bp of its length).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_RockBand_Tests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static readonly Lazy<List<JsonElement>> RowsLazy = new(() => OracleData.ReadRows("rockband_oracle.jsonl"));

    private static List<JsonElement> Rows() => RowsLazy.Value;
    private static List<string> Strs(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(JsonElement row, IReadOnlyList<string>? longReads = null, int? cutoff = null) =>
        ResolveRepeatsWithLongReads(Strs(row, "reads"), longReads ?? Strs(row, "longReads"), row.GetProperty("k").GetInt32(),
            row.GetProperty("expCov").GetDouble(), cutoff ?? row.GetProperty("cutoff").GetInt32());

    [Test]
    public void OracleCorpus_HasAtLeast120Cases() => Assert.That(Rows().Count, Is.GreaterThanOrEqualTo(120));

    [Test]
    public void ResolveRepeats_CorrectLongReadsSpanningRepeats_JoinGenomeThroughRepeat()
    {
        int checkedRows = 0;
        foreach (var row in Rows().Where(r => r.GetProperty("resolvable").GetBoolean()))
        {
            string genome = row.GetProperty("genome").GetString()!;
            var got = Run(row);
            string longest = got[0];
            Assert.That(genome.Contains(longest) || genome.Contains(Rc(longest)), Is.True, "contig is a genome substring");
            Assert.That(longest.Length, Is.GreaterThanOrEqualTo(genome.Length - 12));
            Assert.That(longest.Length, Is.GreaterThan(Strs(row, "unitigs")[0].Length), "longer than every unitig");
            checkedRows++;
        }
        Assert.That(checkedRows, Is.GreaterThanOrEqualTo(60));
    }

    [Test]
    public void ResolveRepeats_ErrorFreeLongReads_AllContigsAreGenomeSubstrings()
    {
        foreach (var row in Rows().Where(r => r.GetProperty("err").GetDouble() == 0))
        {
            string genome = row.GetProperty("genome").GetString()!;
            foreach (string c in Run(row))
                Assert.That(genome.Contains(c) || genome.Contains(Rc(c)), Is.True, $"case {row.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void ResolveRepeats_NoLongReads_IsThePebbleRunOfTheShortReads()
    {
        // run2.c: without long reads readCoherentGraph has nothing to bridge, the single Pebble round of the short reads remains (R21a: the node-graph route is the default)
        foreach (var row in Rows().Take(40))
        {
            int k = row.GetProperty("k").GetInt32();
            double cov = row.GetProperty("expCov").GetDouble();
            var pebble = ResolveRepeatsWithLibraries(Strs(row, "reads"), [], k, cov);
            Assert.That(Run(row, []), Is.EqualTo(pebble), $"case {row.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void ResolveRepeats_MultiplicityCutoffAboveSupport_KeepsRepeatUnresolved()
    {
        // no node pair is supported by 100000 long reads, so nothing is bridged: the result is shorter than the resolved genome and shorter than the cutoff-2 run
        foreach (var row in Rows().Where(r => r.GetProperty("resolvable").GetBoolean()).Take(20))
        {
            string genome = row.GetProperty("genome").GetString()!;
            var resolved = Run(row);
            var unresolved = Run(row, cutoff: 100000);
            Assert.That(resolved[0].Length, Is.GreaterThanOrEqualTo(genome.Length - 12), $"case {row.GetProperty("id").GetInt32()}");
            Assert.That(unresolved[0].Length, Is.LessThan(resolved[0].Length), $"case {row.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void ResolveRepeats_Deterministic()
    {
        var row = Rows().First(r => r.GetProperty("resolvable").GetBoolean());
        var first = Run(row);
        var second = Run(row);
        Assert.That(second, Is.EqualTo(first));
    }

    [Test]
    public void ResolveRepeats_MinContigLength_OnlyRemovesContigs()
    {
        var row = Rows().First(r => r.GetProperty("resolvable").GetBoolean());
        var all = Run(row);
        var filtered = ResolveRepeatsWithLongReads(Strs(row, "reads"), Strs(row, "longReads"), row.GetProperty("k").GetInt32(),
            row.GetProperty("expCov").GetDouble(), row.GetProperty("cutoff").GetInt32(), minContigLength: 200);
        Assert.That(filtered, Is.EqualTo(all.Where(c => c.Length >= 200).ToList()));
    }

    [Test]
    public void ResolveRepeats_ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => ResolveRepeatsWithLongReads(null!, [], 15, 10));
        Assert.Throws<ArgumentNullException>(() => ResolveRepeatsWithLongReads([], null!, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGT"], [], 1, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGT"], [], 3, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGT"], [], 3, 10, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGT"], [], 3, 10, 2, -1));
        Assert.That(ResolveRepeatsWithLongReads([], [], 15, 10), Is.Empty);
    }
}
