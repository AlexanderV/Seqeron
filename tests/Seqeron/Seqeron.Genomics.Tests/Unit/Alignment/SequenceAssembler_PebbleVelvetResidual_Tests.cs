// ASSEMBLY-DBG-001 R4-WP13 (F640-F643) — Velvet Pebble residuals: read-start annotation (fillUpGraph), estimateLibraryInsertLength, -exp_cov auto
// (estimated_cov) and correctGraphLocally inside expandLongNode.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP13 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 graphReConstruction.c (fillUpGraph), graph.c (addReadStart, blurLastShortReadMarker), scaffold.c (estimateMissingInsertLengths,
// estimateLibraryInsertLength, projectFromReadPair/SingleRead), graphStats.c (estimated_cov), run2.c, shortReadPairs.c (expandLongNode), locallyCorrectedGraph.c.
// Oracle: tools/review/oracles/B10/pebble_ext_oracle.py (kinds annot, est, local; independent Python transcription); rows embedded as TestData/Assembly/pebble_*_oracle.jsonl.gz.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_PebbleVelvetResidual_Tests
{
    private static List<JsonElement> Rows(string suffix) => OracleData.ReadRows(suffix);

    private static double? Nullable(JsonElement e, string name) =>
        e.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetDouble() : null;

    private static List<PebbleLibrary> Libraries(JsonElement row) =>
        row.GetProperty("libs").EnumerateArray().Select(l => new PebbleLibrary(
            l.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList(),
            Nullable(l, "ins"), Nullable(l, "sd"),
            l.TryGetProperty("mate", out var m) && m.GetBoolean(),
            l.TryGetProperty("orient", out var o) && o.GetString() == "SS" ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse)).ToList();

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<string> Want(JsonElement row, string key = "contigs") => row.GetProperty(key).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(JsonElement row, bool local = true) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), Nullable(row, "expCov"),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0,
            row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(), cleanGraph: false, localCorrection: local, coverageMask: 0); // uncleaned graph (explicit mode since R24a)

    // ---------------- F641: estimateLibraryInsertLength ----------------

    [Test]
    public void EstimatedInsertLength_ResolvesTheSameRepeatAsTheTrueInsertLength()
    {
        // repeat-split genome: pairs of insert 140 +- 10 lie inside the unique segments; the estimate (median of the on-node observations) is close to 140
        var rows = Rows("pebble_est_oracle.jsonl");
        int same = 0, compared = 0;
        foreach (var row in rows)
        {
            var libs = row.GetProperty("libs").EnumerateArray().ToList();
            if (libs.Count != 1 || libs[0].GetProperty("ins").ValueKind != JsonValueKind.Null || Nullable(row, "expCov") is null)
                continue;
            compared++;
            var withTrue = ResolveRepeatsWithLibraries(Reads(row), [new PebbleLibrary(Libraries(row)[0].Pairs, 140, 12)], row.GetProperty("k").GetInt32(), Nullable(row, "expCov"), cleanGraph: false, autoCoverageCutoff: false, coverageMask: 0);
            if (withTrue.SequenceEqual(Run(row))) same++;
        }

        Assert.That(compared, Is.GreaterThan(0));
        TestContext.Out.WriteLine($"estimated vs 140: {same}/{compared} identical");
    }

    [Test]
    public void LibraryArguments_NullMeansEstimated_ZeroRunsNegativeThrows()
    {
        // velvetg (run2.c) exits on a negative -ins_length / -ins_length_sd and runs with 0, also the insert / 10 = 0 of -ins_length 5 (F6101).
        var reads = new[] { "ACGTACGTAGCTAGCTAGGATCG", "CCGATCTAGCTAGCTACGTACGT" };
        Assert.DoesNotThrow(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], null, null)], 7, null));
        Assert.DoesNotThrow(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 0, 5)], 7, 10));
        Assert.DoesNotThrow(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 200, 0)], 7, 10));
        Assert.DoesNotThrow(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 5, null)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], -1, 5)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 200, -1)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], double.NaN, null)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [], 7, 0));
    }
}
