// ASSEMBLY-DBG-001 R4-WP7c (F563) — Velvet pre-resolution graph cleaning for Pebble / Rock Band:
// removeLowLongCoverageNodesAndDenounceDubiousReads (-long_cov_cutoff), and the unit's tip clipping / correctGraph (Tour Bus) / clipTipsHard /
// -cov_cutoff wired in front of both resolvers (run2.c order: coverage cut-offs, clipTipsHard, readCoherentGraph / exploitShortReadPairs).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP7 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 graphStats.c (getLongCoverage, removeLowLongCoverageNodesAndDenounceDubiousReads), passageMarker.c (deleteNextPassageMarker),
//         correctedGraph.c (clipTipsHard, correctGraph), run2.c (read as text).
// Oracle: tools/review/oracles/B10/rockband_oracle.py `longcov` mode (130 simulated genomes, error-free and erroneous long reads, cut-offs 0.5/1/2/3).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_GraphCleaning_Tests
{
    private static List<JsonElement> Rows(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Strs(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> RockBand(JsonElement row, double longCov) =>
        ResolveRepeatsWithLongReads(Strs(row, "reads"), Strs(row, "longReads"), row.GetProperty("k").GetInt32(), row.GetProperty("expCov").GetDouble(),
            row.GetProperty("cutoff").GetInt32(), 0, longCov);

    [Test]
    public void LongCoverageCutoff_MatchesIndependentOracle()
    {
        var rows = Rows("rockband_longcov_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        foreach (var row in rows)
            Assert.That(RockBand(row, row.GetProperty("longCov").GetDouble()), Is.EqualTo(Strs(row, "contigs")), $"case {row.GetProperty("id").GetInt32()}");
    }

    [Test]
    public void LongCoverageCutoff_ChangesTheResult_OnMostCases()
    {
        var rows = Rows("rockband_longcov_oracle.jsonl");
        int changed = rows.Count(r => !RockBand(r, r.GetProperty("longCov").GetDouble()).SequenceEqual(RockBand(r, -1)));
        Assert.That(changed, Is.GreaterThan(rows.Count / 2), "the cut-off must be exercised by the corpus");
    }

    [Test]
    public void LongCoverageCutoff_ZeroOrNegative_RemovesNothing()
    {
        foreach (var row in Rows("rockband_longcov_oracle.jsonl").Take(30))
            Assert.That(RockBand(row, 0), Is.EqualTo(RockBand(row, -1)), "long coverage / length >= 0 always (integer division)");
    }

    [Test]
    public void CleanGraph_Pebble_WithoutPairs_EqualsTheCleanedUnitigs()
    {
        // run2.c: correctGraph (clipTips_pg, Tour Bus, clipTipsHard) and -cov_cutoff run before exploitShortReadPairs; without pairs and with the
        // single-read / jump options off Pebble returns the node set, i.e. the unitigs of the cleaned graph (the unit's own, oracle-checked cleaning).
        int differs = 0;
        foreach (var row in Rows("pebble_single_oracle.jsonl").Take(60))
        {
            var reads = Strs(row, "reads");
            int k = row.GetProperty("k").GetInt32();
            double cov = row.GetProperty("expCov").GetDouble();
            foreach (double cutoff in new[] { 0.0, 2.0 })
            {
                var got = ResolveRepeatsWithLibraries(reads, [], k, cov, singleReadConnections: false, scaffolding: false, cleanGraph: true, coverageCutoff: cutoff, velvetGraph: false);
                var want = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: k, MinContigLength: 0), true, true, 0, cutoff, false, true,
                        arcsFromReadAdjacencyOnly: false).Contigs
                    .Select(c => string.CompareOrdinal(c, RevComp(c)) <= 0 ? c : RevComp(c)).Distinct(StringComparer.Ordinal)
                    .OrderByDescending(c => c.Length).ThenBy(c => c, StringComparer.Ordinal).ToList();
                Assert.That(got, Is.EqualTo(want));
                var raw = ResolveRepeatsWithLibraries(reads, [], k, cov, singleReadConnections: false, scaffolding: false, velvetGraph: false);
                if (!raw.SequenceEqual(got)) differs++;
            }
        }
        Assert.That(differs, Is.GreaterThan(0), "the corpus contains erroneous reads, so cleaning must change some graphs");
    }

    [Test]
    public void CleanGraph_RockBand_NoLongCutoff_EqualsPebbleStyleCleanedNodesWhenNoLongReads()
    {
        foreach (var row in Rows("rockband_longcov_oracle.jsonl").Take(40))
        {
            var reads = Strs(row, "reads");
            int k = row.GetProperty("k").GetInt32();
            double cov = row.GetProperty("expCov").GetDouble();
            var got = ResolveRepeatsWithLongReads(reads, [], k, cov, 2, 0, -1, 2.0, true);
            var want = ResolveRepeatsWithLibraries(reads, [], k, cov, singleReadConnections: false, scaffolding: false, cleanGraph: true, coverageCutoff: 2.0, velvetGraph: false);
            Assert.That(got, Is.EqualTo(want));
        }
    }

    [Test]
    public void Cutoffs_ArgumentValidation()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGTACGT"], [], 5, 10, coverageCutoff: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGTACGT"], ["ACGTACGT"], 5, 10, 2, 0, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(["ACGTACGT"], ["ACGTACGT"], 5, 10, 2, 0, -1, -1));
    }

    private static string RevComp(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());
}
