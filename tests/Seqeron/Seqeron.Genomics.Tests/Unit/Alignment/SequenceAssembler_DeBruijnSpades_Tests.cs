// ASSEMBLY-DBG-001 R4-WP9c (A21-32) — SPAdes k iteration + graph simplification (AssembleDeBruijnSpades)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP9c addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Bankevich et al. 2012 J Comput Biol 19:455 (SPAdes); ablab/spades tag v3.15.5 assembler/src (simplification.cpp,
//         graph_simplification.hpp, tip_clipper.hpp, bulge_remover.hpp, path_processor.hpp, simplification.info, construction.cpp,
//         spades_iteration_stage.py), read as text.
// Oracle: tools/review/oracles/B10/spades_oracle.py (independent edge-object transcription), 130 simulated genomes (repeats, uneven
//         coverage, 0-2 % errors) embedded as TestData/Assembly/spades_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpades_Tests
{
    private static List<JsonElement> ResourceRows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static AssemblyResult Run(JsonElement c, bool allK = true)
    {
        var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
        var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        if (!allK) ks = ks.Take(1).ToList();
        return AssembleDeBruijnSpades(reads, ks, c.GetProperty("ecBound").GetDouble(), c.GetProperty("meanCoverage").GetDouble(),
            c.GetProperty("careful").GetBoolean(), 0, new SpadesSimplificationOptions { CorrectMismatches = false });   // oracle rows predate F680: stage off
    }

    [Test]
    public void AssembleDeBruijnSpades_MatchesSpadesSimplificationOracle()
    {
        int cases = 0, multiK = 0, genomeSubstrings = 0;
        foreach (var c in ResourceRows("spades_oracle.jsonl"))
        {
            var got = Run(c);
            var expected = c.GetProperty("expected").EnumerateArray().Select(x => x.GetString()!).ToArray();
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(expected), $"case {cases}");
            string genome = c.GetProperty("genome").GetString()!;
            bool substrings = got.Contigs.All(x => genome.Contains(x, StringComparison.Ordinal) || genome.Contains(Rc(x), StringComparison.Ordinal));
            Assert.That(substrings, Is.EqualTo(c.GetProperty("substrings").GetBoolean()), $"case {cases}");
            if (substrings) genomeSubstrings++;
            Assert.That(got.N50, Is.EqualTo(c.GetProperty("n50").GetInt32()), $"case {cases}");
            if (c.GetProperty("ks").GetArrayLength() > 1) multiK++;
            cases++;
        }

        Assert.That(cases, Is.EqualTo(130));
        Assert.That(multiK, Is.GreaterThan(80));
        Assert.That(genomeSubstrings, Is.GreaterThan(90), "contigs are genome substrings once the simplification has corrected the errors");
    }

    [Test]
    public void AssembleDeBruijnSpades_N50_IsNotBelowSingleK_ExceptOracleRecordedCases()
    {
        int notBelow = 0, cases = 0;
        foreach (var c in ResourceRows("spades_oracle.jsonl"))
        {
            var multi = Run(c);
            var single = Run(c, allK: false);
            Assert.That(single.N50, Is.EqualTo(c.GetProperty("n50Single").GetInt32()), $"case {cases}");
            if (multi.N50 >= single.N50) notBelow++;
            cases++;
        }

        Assert.That(notBelow, Is.EqualTo(128), "oracle: N50 of the k iteration >= first-k N50 in 128 of 130 cases");
    }

    [Test]
    public void AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome()
    {
        var rng = new Random(11);
        string genome = new(Enumerable.Range(0, 300).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i + 50 <= genome.Length; i += 5)
            reads.Add(genome.Substring(i, 50));
        var result = AssembleDeBruijnSpades(reads, [15, 23]);
        Assert.That(result.Contigs, Has.Count.EqualTo(1));
        string contig = result.Contigs[0];
        Assert.That(contig == genome || Rc(contig) == genome, Is.True);
        Assert.That(result.LongestContig, Is.EqualTo(genome.Length));
    }

    [Test]
    public void AssembleDeBruijnSpades_TipRemoved_OnlyWithSpadesLengthAndCoverageRule()
    {
        // 2-base-pair-error tip on an otherwise clean backbone: the tip (length <= max(round(min(k, RL/2) * 3.5), RL)) with coverage
        // below 2 * (competitor coverage + 1) is clipped by the relative-coverage clipper even with coverageBound 0.
        var rng = new Random(5);
        string genome = new(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int rep = 0; rep < 6; rep++)
            for (int i = 0; i + 40 <= genome.Length; i += 4)
                reads.Add(genome.Substring(i, 40));
        string bad = genome.Substring(100, 40).Remove(35, 5) + "TTTTT";
        reads.Add(bad);
        var clean = AssembleDeBruijnSpades(reads, [15]);
        Assert.That(clean.Contigs, Has.Count.EqualTo(1));
        Assert.That(clean.Contigs[0] == genome || Rc(clean.Contigs[0]) == genome, Is.True);
    }

    [Test]
    public void AssembleDeBruijnSpades_ArgumentValidation()
    {
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnSpades(["ACGTACGT"], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], []));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [4]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [21, 21]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [21, 15]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [21], -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [21], 0, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(["ACGT"], [21], 0, 0, false, -1));
        var empty = AssembleDeBruijnSpades(Array.Empty<string>(), [21]);
        Assert.That(empty.Contigs, Is.Empty);
        Assert.That(empty.TotalReads, Is.EqualTo(0));
    }

    [Test]
    public void AssembleDeBruijnSpades_ReadsShorterThanKPlusOne_GiveNoContigs()
    {
        var result = AssembleDeBruijnSpades(["ACGTACGTAC", "GGGTTTAAAC"], [21]);
        Assert.That(result.Contigs, Is.Empty);
        Assert.That(result.TotalReads, Is.EqualTo(2));
    }
}
