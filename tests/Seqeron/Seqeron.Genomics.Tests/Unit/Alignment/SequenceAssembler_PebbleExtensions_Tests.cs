// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R4-WP7b/d (F560-F562) — Velvet Pebble: single-read connections (projectFromSingleRead),
// -scaffolding gap jumps (pushNeighbours force_jumps / appendGap), second library, mate-pair (shadow) libraries and pair orientation.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP7 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 scaffold.c, shortReadPairs.c, run2.c, readSet.c, graph.c, graphStats.c and the Velvet manual (3.2.3, 4.1.2, 4.2.1), read as text.
// Oracle: tools/review/oracles/B10/pebble_ext_oracle.py (independent Python transcription); rows embedded as TestData/Assembly/pebble_*_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_PebbleExtensions_Tests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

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

    private static List<PebbleLibrary> Libraries(JsonElement row) =>
        row.GetProperty("libs").EnumerateArray().Select(l => new PebbleLibrary(
            l.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList(),
            l.GetProperty("ins").GetDouble(), l.GetProperty("sd").GetDouble(),
            l.TryGetProperty("mate", out var m) && m.GetBoolean(),
            l.TryGetProperty("orient", out var o) && o.GetString() == "SS" ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse)).ToList();

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(JsonElement row, bool? single = null, bool? jumps = null) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), row.GetProperty("expCov").GetDouble(),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0,
            single ?? row.GetProperty("single").GetBoolean(), jumps ?? row.GetProperty("jumps").GetBoolean(), velvetGraph: false);

    private static List<string> Want(JsonElement row) => row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static void AssertOracle(string suffix, int minRows)
    {
        var rows = Rows(suffix);
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(minRows));
        for (int i = 0; i < rows.Count; i++)
            Assert.That(Run(rows[i]), Is.EqualTo(Want(rows[i])), $"{suffix} row {i}");
    }

    [Test]
    public void ProjectSingleRead_MatchesOracle_AllBranches()
    {
        var rows = Rows("pebble_unit_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        int multi = 0;
        foreach (var r in rows)
        {
            var got = ProjectSingleRead(r.GetProperty("node").GetInt32(), r.GetProperty("nl").GetInt64(), r.GetProperty("target").GetInt32(),
                r.GetProperty("tl").GetInt64(), r.GetProperty("pos").GetInt64(), r.GetProperty("off").GetInt64(), r.GetProperty("length").GetInt64(),
                r.GetProperty("rpos").GetInt64(), r.GetProperty("roff").GetInt64());
            var want = r.GetProperty("out").EnumerateArray().Select(x => (x[0].GetInt32(), x[1].GetInt32(), x[2].GetInt64(), x[3].GetDouble())).ToList();
            Assert.That(got, Is.EqualTo(want));
            if (want.Count > 1) multi++;
        }
        Assert.That(multi, Is.GreaterThan(10), "the oracle rows must reach the two-orientation branches");
    }

    [Test]
    public void ProjectSingleRead_HandComputedBlurredMarkers()
    {
        // scaffold.c projectFromSingleRead: node 100 k-mers at a blurred marker (variance 1 + 100*100/16 = 626 is not used: position >= 0 here),
        // position 10, offset 0, target 80 k-mers blurred, read 40 k-mers: distance 10 - 50 = -40; variance 1 + 80*80/16 (400) + 40*40/16 (100) = 501;
        // no ordering information: both orientations with distance 100/2 + 80/2 = 90.
        var got = ProjectSingleRead(3, 100, -5, 80, 10, 0, 40, -1, -1);
        Assert.That(got, Is.EqualTo(new List<(int, int, long, double)> { (3, -5, 90, 501.0), (-3, 5, 90, 501.0) }));
        // both read offsets known and ordered (offset 4 < 9): one orientation, distance = (10 - 50) + (-20 + 40) + (9 - 4) = -15; -15 - 50 - 40 < -10: no connection
        Assert.That(ProjectSingleRead(3, 100, -5, 80, 10, 4, 40, 20, 9), Is.Empty);
        // distance (30 - 50) + (-0 + 40) + (70 - 4) = 86: 86 - 50 - 40 >= -10 and 86 < 50 + 40 -> clamped to 90
        Assert.That(ProjectSingleRead(3, 100, -5, 80, 30, 4, 40, 0, 70), Is.EqualTo(new List<(int, int, long, double)> { (3, -5, 90, 1.0) }));
    }

    [Test]
    public void SingleReadConnections_MatchOracle() => AssertOracle("pebble_single_oracle.jsonl", 120);

    [Test]
    public void ScaffoldingJumps_MatchOracle() => AssertOracle("pebble_jumps_oracle.jsonl", 120);

    [Test]
    public void TwoLibraries_MateAndOrientation_MatchOracle() => AssertOracle("pebble_libs_oracle.jsonl", 120);

    [Test]
    public void Scaffolding_JoinsAcrossACoverageHole_WithNGap()
    {
        int withGap = 0;
        foreach (var row in Rows("pebble_jumps_oracle.jsonl"))
        {
            var on = Run(row, jumps: true);
            var off = Run(row, jumps: false);
            Assert.That(off.Any(c => c.Contains('N')), Is.False, "-scaffolding no never creates N");
            if (!on.Any(c => c.Contains('N'))) continue;
            withGap++;
            string c0 = on.First(c => c.Contains('N'));
            var runs = System.Text.RegularExpressions.Regex.Matches(c0, "N+");
            Assert.That(runs.Count, Is.GreaterThanOrEqualTo(1));
            foreach (System.Text.RegularExpressions.Match run in runs)
                Assert.That(run.Length, Is.GreaterThanOrEqualTo(10), "gaps shorter than 10 are written as 10 N (Velvet manual 4.2.1)");
            string genome = row.GetProperty("genome").GetString()!;
            string[] flanks = c0.Split('N', StringSplitOptions.RemoveEmptyEntries);
            foreach (string f in flanks)
                Assert.That(genome.Contains(f) || genome.Contains(Rc(f)), Is.True, "both flanks are genome substrings");
            foreach (System.Text.RegularExpressions.Match run in runs)
                Assert.That(run.Length, Is.LessThanOrEqualTo(row.GetProperty("libs")[0].GetProperty("ins").GetInt32()), "the estimated gap cannot exceed the insert length");
        }
        Assert.That(withGap, Is.GreaterThan(30));
    }

    [Test]
    public void FlagsOff_EqualsPairsOnlyBehaviour()
    {
        // rows without single-read evidence and jumps reduce to the R1 pairs-only Pebble
        foreach (var row in Rows("pebble_libs_oracle.jsonl").Take(10))
        {
            var libs = Libraries(row);
            if (libs.Count != 1) continue;
            var viaPairs = ResolveRepeatsWithReadPairs(Reads(row), libs[0].Pairs, row.GetProperty("k").GetInt32(), libs[0].InsertLength!.Value, libs[0].InsertStdDev!.Value,
                row.GetProperty("expCov").GetDouble(), singleReadConnections: false, scaffolding: false, velvetGraph: false);
            var viaLibs = ResolveRepeatsWithLibraries(Reads(row), libs, row.GetProperty("k").GetInt32(), row.GetProperty("expCov").GetDouble(),
                singleReadConnections: false, scaffolding: false, velvetGraph: false);
            Assert.That(viaPairs, Is.EqualTo(viaLibs));
        }
    }

    [Test]
    public void SameStrandOrientation_EqualsReverseComplementedFirstReads()
    {
        // Velvet manual 4.1.2: a circularised (same-strand) library works after the first read of each pair is replaced by its reverse complement
        foreach (var row in Rows("pebble_libs_oracle.jsonl").Take(40))
        {
            var libs = Libraries(row);
            var reads = Reads(row);
            var flipped = reads.ToList();
            var libsSs = libs.Select(l => l.Orientation == ReadPairOrientation.SameStrand ? l with { Orientation = ReadPairOrientation.ForwardReverse } : l).ToList();
            foreach (var l in libs.Where(l => l.Orientation == ReadPairOrientation.SameStrand))
                foreach (var (a, _) in l.Pairs)
                    flipped[a] = Rc(flipped[a]);
            int k = row.GetProperty("k").GetInt32();
            double e = row.GetProperty("expCov").GetDouble();
            Assert.That(ResolveRepeatsWithLibraries(reads, libs, k, e, velvetGraph: false), Is.EqualTo(ResolveRepeatsWithLibraries(flipped, libsSs, k, e, velvetGraph: false)));
        }
    }

    [Test]
    public void Libraries_ArgumentValidation()
    {
        var one = new PebbleLibrary([(0, 1)], 200, 15);
        Assert.Throws<ArgumentNullException>(() => ResolveRepeatsWithLibraries(["ACGT"], (IReadOnlyList<PebbleLibrary>)null!, 5, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGT", "ACGT"], [one, one, one], 5, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGT", "ACGT"], [one with { InsertLength = 0 }], 5, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGT", "ACGT"], [one with { InsertStdDev = 0 }], 5, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGT", "ACGT"], [new PebbleLibrary([(0, 0)], 200, 15)], 5, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGT", "ACGT"], [one], 5, 0));
        Assert.That(ResolveRepeatsWithLibraries([], [], 15, 10), Is.Empty);
    }
}
