// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R4-WP7a — Velvet Rock Band long-read repeat resolution (ResolveRepeatsWithLongReads)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP7a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 readCoherentGraph.c, passageMarker.c, run2.c (dzerbino/velvet, read as text); Zerbino and Birney 2008.
// Oracle: tools/review/oracles/B10/rockband_oracle.py (independent Python transcription with a different marker data model),
//         150 simulated genomes (single/double/triple/inverted repeats, error-free and erroneous long reads, -long_mult_cutoff 1/2/3)
//         embedded as TestData/Assembly/rockband_oracle.jsonl. Invariant: with correct long reads spanning the repeats the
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

    private static readonly Lazy<List<JsonElement>> RowsLazy = new(() =>
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("rockband_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    });

    private static List<JsonElement> Rows() => RowsLazy.Value;
    private static List<string> Strs(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(JsonElement row, IReadOnlyList<string>? longReads = null, int? cutoff = null) =>
        ResolveRepeatsWithLongReads(Strs(row, "reads"), longReads ?? Strs(row, "longReads"), row.GetProperty("k").GetInt32(),
            row.GetProperty("expCov").GetDouble(), cutoff ?? row.GetProperty("cutoff").GetInt32());

    [Test]
    public void OracleCorpus_HasAtLeast120Cases() => Assert.That(Rows().Count, Is.GreaterThanOrEqualTo(120));

    [Test]
    public void ResolveRepeats_MatchesIndependentOracle_AllCases()
    {
        foreach (var row in Rows())
            Assert.That(Run(row), Is.EqualTo(Strs(row, "contigs")), $"case {row.GetProperty("id").GetInt32()}");
    }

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
    public void ResolveRepeats_NoLongReads_ReturnsTheUnitigsOfTheShortReads()
    {
        foreach (var row in Rows().Take(40))
        {
            int k = row.GetProperty("k").GetInt32();
            double cov = row.GetProperty("expCov").GetDouble();
            var unitigs = ResolveRepeatsWithReadPairs(Strs(row, "reads"), [], k, 200, 15, cov, singleReadConnections: false, scaffolding: false, velvetGraph: false); // no pairs, no single-read evidence, no jumps: the unresolved unitig graph (R4-WP7b/d: Velvet's defaults would also use the reads' own connections)
            Assert.That(Run(row, []), Is.EqualTo(unitigs), $"case {row.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void ResolveRepeats_MultiplicityCutoffAboveSupport_KeepsRepeatUnresolved()
    {
        var row = Rows().First(r => r.GetProperty("resolvable").GetBoolean());
        Assert.That(Run(row, cutoff: 100000), Is.EqualTo(Strs(row, "unitigs")));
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
