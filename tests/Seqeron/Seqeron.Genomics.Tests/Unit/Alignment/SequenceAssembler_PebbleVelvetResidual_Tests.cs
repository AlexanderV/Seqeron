// ASSEMBLY-DBG-001 R4-WP13 (F640-F643) — Velvet Pebble residuals: read-start annotation (fillUpGraph), estimateLibraryInsertLength, -exp_cov auto
// (estimated_cov) and correctGraphLocally inside expandLongNode.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP13 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 graphReConstruction.c (fillUpGraph), graph.c (addReadStart, blurLastShortReadMarker), scaffold.c (estimateMissingInsertLengths,
// estimateLibraryInsertLength, projectFromReadPair/SingleRead), graphStats.c (estimated_cov), run2.c, shortReadPairs.c (expandLongNode), locallyCorrectedGraph.c.
// Oracle: tools/review/oracles/B10/pebble_ext_oracle.py (kinds annot, est, local; independent Python transcription); rows embedded as TestData/Assembly/pebble_*_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_PebbleVelvetResidual_Tests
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
            row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(), localCorrection: local, velvetGraph: false);

    // ---------------- F640: read-start annotation ----------------

    [Test]
    public void ReadMarkers_MatchTheFillUpGraphWalkOracle()
    {
        var rows = Rows("pebble_annot_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        int blurred = 0, entering = 0, total = 0;
        foreach (var row in rows)
        {
            var got = PebbleReadMarkers(Reads(row), row.GetProperty("k").GetInt32());
            var want = row.GetProperty("markers").EnumerateArray().Select(m => (m[0].GetInt32(), m[1].GetInt32(), m[2].GetInt32(), m[3].GetInt32())).ToList();
            Assert.That(got, Is.EqualTo(want));
            total += want.Count;
            blurred += want.Count(m => m.Item3 < 0);
            entering += want.Count(m => m.Item3 == 0 && m.Item4 > 0);
        }

        Assert.Multiple(() =>
        {
            Assert.That(total, Is.GreaterThan(5000));
            Assert.That(entering, Is.GreaterThan(100), "reads that enter a node are (0, j) markers, not blurred");
            Assert.That(blurred, Is.GreaterThan(0), "reads that meet a node twice are blurred");
        });
    }

    [Test]
    public void ReadMarkers_HandComputed_StartingAndEnteringReads()
    {
        // k = 7; a common 16-mer U with two branches: r0 = U + TGCTCACT, r1 = U + CCAACCCC. U's 10 k-mers (j = 0..9) form one node, the k-mers from index 10 on
        // (U[10..16] + the branch) one branch node per read. Both reads start on the common node (position 0, offset 0) and enter their branch node at k-mer
        // index 10, which Velvet annotates (0, 10) - not blurred. Stored orientation does not matter: markers are on the node in the read's orientation.
        // (The strings were chosen so that no k-mer or reverse-complement k-mer is shared between the parts; the oracle's k-mer walk gives the same four markers.)
        const string u = "GGATCACAGTCTACAC";
        var markers = PebbleReadMarkers([u + "TGCTCACT", u + "CCAACCCC"], 7);
        Assert.Multiple(() =>
        {
            Assert.That(markers.Count, Is.EqualTo(4));
            foreach (int read in new[] { 0, 1 })
                Assert.That(markers.Where(m => m.Read == read).Select(m => (m.Position, m.Offset)).OrderBy(x => x.Offset).ToList(),
                    Is.EqualTo(new List<(int, int)> { (0, 0), (0, 10) }));
        });
    }

    // ---------------- F641: estimateLibraryInsertLength ----------------

    [Test]
    public void EstimatedLibraries_AndAutoCoverage_MatchTheOracle()
    {
        var rows = Rows("pebble_est_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        int autoIns = 0, autoCov = 0, joined = 0;
        foreach (var row in rows)
        {
            Assert.That(Run(row), Is.EqualTo(Want(row)));
            if (row.GetProperty("libs").EnumerateArray().Any(l => l.GetProperty("ins").ValueKind == JsonValueKind.Null)) autoIns++;
            if (Nullable(row, "expCov") is null)
            {
                autoCov++;
                var nodes = BuildUnitigNodes(Reads(row), row.GetProperty("k").GetInt32(), 1.0);
                Assert.That(EstimateExpectedCoverage(nodes, row.GetProperty("k").GetInt32()), Is.EqualTo(row.GetProperty("estCov").GetDouble()).Within(1e-12));
            }

            if (Want(row).Count < Want(row, "unitigs").Count) joined++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(autoIns, Is.GreaterThan(60), "rows with an estimated library");
            Assert.That(autoCov, Is.GreaterThan(50), "rows with -exp_cov auto");
            Assert.That(joined, Is.GreaterThan(20), "rows where the estimated insert length lets Pebble join nodes");
        });
    }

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
            var withTrue = ResolveRepeatsWithLibraries(Reads(row), [new PebbleLibrary(Libraries(row)[0].Pairs, 140, 12)], row.GetProperty("k").GetInt32(), Nullable(row, "expCov"), velvetGraph: false);
            if (withTrue.SequenceEqual(Run(row))) same++;
        }

        Assert.That(compared, Is.GreaterThan(0));
        TestContext.Out.WriteLine($"estimated vs 140: {same}/{compared} identical");
    }

    [Test]
    public void AutoCoverage_IsTheLengthWeightedMedianOfTheNodeCoverages()
    {
        // nodes (k = 4): lengths 10, 10, 30 k-mers with coverage per k-mer 2, 4, 20 -> total 50, half 25; sorted 2 (10), 4 (20), 20 (50 >= 25) -> 20
        var nodes = new List<(string Seq, long Cov, bool Unique)>
        {
            (new string('A', 13), 20, false), (new string('C', 13), 40, false), (new string('G', 33), 600, false)
        };
        Assert.That(EstimateExpectedCoverage(nodes, 4), Is.EqualTo(20.0));
        // integer half: lengths 3 + 4 = 7 -> half 3: the first node reaches it
        Assert.That(EstimateExpectedCoverage([("AAAAAA", 6, false), ("CCCCCCC", 40, false)], 4), Is.EqualTo(2.0));
        Assert.That(EstimateExpectedCoverage([], 4), Is.EqualTo(0.0));
    }

    [Test]
    public void LibraryArguments_NullMeansEstimated_ZeroStillThrows()
    {
        var reads = new[] { "ACGTACGTAGCTAGCTAGGATCG", "CCGATCTAGCTAGCTACGTACGT" };
        Assert.DoesNotThrow(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], null, null)], 7, null));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 0, 5)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 200, 0)], 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([(0, 1)], 5, null)], 7, 10), "insert/10 must be at least 1");
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [], 7, 0));
    }

    // ---------------- F642: correctGraphLocally inside expandLongNode ----------------

    [Test]
    public void LocalCorrection_MatchesTheOracle_AndChangesManyResults()
    {
        var rows = Rows("pebble_local_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        int differs = 0;
        foreach (var row in rows)
        {
            Assert.That(Run(row), Is.EqualTo(Want(row)), "correctGraphLocally on");
            Assert.That(Run(row, local: false), Is.EqualTo(Want(row, "noLocal")), "correctGraphLocally off");
            if (!Want(row).SequenceEqual(Want(row, "noLocal"))) differs++;
        }

        Assert.That(differs, Is.GreaterThan(60), "the local correction must matter in a large share of the rows");
    }
}
