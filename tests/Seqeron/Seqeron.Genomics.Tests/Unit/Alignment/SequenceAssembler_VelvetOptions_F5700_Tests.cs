// ASSEMBLY-DBG-001 F5700 / F5701 — velvetg with two paired libraries and with -max_branch_length / -max_divergence / -max_gap_count.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md; TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 scaffold.c (testConnection, expectedNumberOfConnections), graph.c (getInsertLength), run2.c, correctedGraph.c / locallyCorrectedGraph.c (setters).
// Oracle: tools/review/oracles/B10/velvet_options_real_oracle.py (installed velveth / velvetg 1.2.10); contigs frozen in TestData/Assembly.

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetOptions_F5700_Tests
{
    private const string TwoLibraries = "velvet_two_lib_f5700_real.jsonl";
    private const string Bubbles = "velvet_bubble_options_f5701_real.jsonl";

    private static List<string> Strings(JsonElement row, string name) =>
        row.TryGetProperty(name, out var v) ? v.EnumerateArray().Select(x => x.GetString()!).ToList() : [];

    private static double Number(JsonElement row, string name, double fallback) =>
        row.TryGetProperty(name, out var v) ? v.GetDouble() : fallback;

    /// <summary>The oracle's order of a contig set (contigs in the strand the oracle chose: case-insensitive canonical).</summary>
    private static List<string> Key(IEnumerable<string> contigs) =>
        contigs.Select(Canonical).OrderBy(c => c.ToUpperInvariant(), StringComparer.Ordinal).ThenBy(c => c, StringComparer.Ordinal).ToList();

    private static string Canonical(string c)
    {
        string r = new(c.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', var o => o }).ToArray());
        return string.CompareOrdinal(c.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? c : r;
    }

    /// <summary>reads1 / reads2 are interleaved pairs of library 1 / 2; reads are unpaired (-short).</summary>
    private static (List<string> Reads, List<PebbleLibrary> Libraries) ReadSet(JsonElement row)
    {
        var reads = new List<string>();
        var libraries = new List<PebbleLibrary>();
        foreach (var (key, insert) in new[] { ("reads1", "ins"), ("reads2", "ins2") })
        {
            var r = Strings(row, key);
            if (r.Count == 0) continue;
            int offset = reads.Count;
            reads.AddRange(r);
            libraries.Add(new PebbleLibrary(Enumerable.Range(0, r.Count / 2).Select(i => (offset + 2 * i, offset + 2 * i + 1)).ToList(), row.GetProperty(insert).GetDouble(), null));
        }

        reads.AddRange(Strings(row, "reads"));
        return (reads, libraries);
    }

    private static IReadOnlyList<string> Run(JsonElement row, bool withOptions)
    {
        var (reads, libraries) = ReadSet(row);
        var longs = Strings(row, "longs");
        return ResolveRepeatsWithLibraries(reads, libraries, row.GetProperty("k").GetInt32(), row.GetProperty("exp").GetDouble(),
            pairedExpFraction: Number(row, "frac", 0.1), coverageCutoff: row.GetProperty("cov").GetDouble(), longReads: longs.Count > 0 ? longs : null,
            maxBranchLength: withOptions ? (int)Number(row, "mbl", 100) : 100,
            maxDivergence: withOptions ? Number(row, "mdiv", 0.2) : 0.2,
            maxGapCount: withOptions ? (int)Number(row, "mgc", 3) : 3);
    }

    // F5700: library 2's expected connection count is computed with library 1's insert length and variance, as the binary does.
    [Test]
    public void TwoPairedLibraries_EqualVelvetg()
    {
        var rows = OracleData.ReadRows(TwoLibraries);
        Assert.That(rows, Has.Count.EqualTo(8));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
                Assert.That(Key(Run(row, false)), Is.EqualTo(Strings(row, "velvet")), row.GetProperty("name").GetString());
        });
    }

    // F5701: both Tour Bus passes (correctGraph and correctGraphLocally) take the three options.
    [Test]
    public void BubbleOptions_EqualVelvetg()
    {
        var rows = OracleData.ReadRows(Bubbles);
        Assert.That(rows, Has.Count.EqualTo(31));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
            {
                string name = row.GetProperty("name").GetString()!;
                Assert.That(Key(Run(row, false)), Is.EqualTo(Strings(row, "default")), name + " default");
                Assert.That(Key(Run(row, true)), Is.EqualTo(Strings(row, "velvet")), name + " options");
            }
        });
        Assert.That(rows.Count(r => !Strings(r, "default").SequenceEqual(Strings(r, "velvet"))), Is.GreaterThan(20), "the options must matter in the corpus");
    }

    [Test]
    public void BubbleOptions_LongReadEntryPoint_EqualsVelvetg()
    {
        var rows = OracleData.ReadRows(Bubbles).Where(r => r.GetProperty("name").GetString()!.StartsWith('l')).ToList();
        Assert.That(rows, Has.Count.EqualTo(6));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
                Assert.That(Key(ResolveRepeatsWithLongReads(Strings(row, "reads"), Strings(row, "longs"), row.GetProperty("k").GetInt32(), row.GetProperty("exp").GetDouble(),
                        coverageCutoff: 3, maxBranchLength: row.GetProperty("mbl").GetInt32(), maxDivergence: row.GetProperty("mdiv").GetDouble(), maxGapCount: row.GetProperty("mgc").GetInt32())),
                    Is.EqualTo(Strings(row, "velvet")), row.GetProperty("name").GetString());
        });
    }

    [Test]
    public void BubbleOptions_PairEntryPointAndMultiKDriver_PassThemOn()
    {
        // one paired row whose output depends on the options
        var row = OracleData.ReadRows(Bubbles).First(r => r.TryGetProperty("reads1", out _) && !r.TryGetProperty("longs", out _)
            && !Strings(r, "default").SequenceEqual(Strings(r, "velvet")));
        var (reads, libraries) = ReadSet(row);
        int k = row.GetProperty("k").GetInt32(), mbl = (int)Number(row, "mbl", 100), mgc = (int)Number(row, "mgc", 3);
        double exp = row.GetProperty("exp").GetDouble(), mdiv = Number(row, "mdiv", 0.2), ins = row.GetProperty("ins").GetDouble();

        var pair = ResolveRepeatsWithReadPairs(reads, libraries[0].Pairs, k, ins, Math.Floor(ins / 10), exp, coverageCutoff: 3,
            maxBranchLength: mbl, maxDivergence: mdiv, maxGapCount: mgc);
        var multi = ResolveRepeatsWithLibrariesAtHashLengths(reads, libraries, k, null, null, exp, coverageCutoff: 3,
            maxBranchLength: mbl, maxDivergence: mdiv, maxGapCount: mgc);

        Assert.That(Key(pair), Is.EqualTo(Strings(row, "velvet")));
        Assert.That(Key(multi.Single().Contigs), Is.EqualTo(Strings(row, "velvet")));
    }

    [TestCase(-1, 0.2, 3)]
    [TestCase(100, -0.01, 3)]
    [TestCase(100, 1.01, 3)]
    [TestCase(100, double.NaN, 3)]
    [TestCase(100, 0.2, -1)]
    public void BubbleOptions_ValuesVelvetgRejects_Throw(int maxBranchLength, double maxDivergence, int maxGapCount) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(["ACGTACGTTGCA"], [], 5, 10,
            maxBranchLength: maxBranchLength, maxDivergence: maxDivergence, maxGapCount: maxGapCount));
}
