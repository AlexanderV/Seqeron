// ASSEMBLY-SCAFFOLD-001 R2-WP4 (A19-15) — Huson, Reinert & Myers (2002) §6 combinatorial constraints in Scaffold (combinatorialConstraints)
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R2-WP4 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Source: Huson, Reinert & Myers 2002, Bioinformatics 18 Suppl 1:S182, §6 + Fig. 4 captions (paper text opened).
// Oracle: tools/review/oracles/B10/scaffold_huson6_oracle.py (independent transcription, brute-force placement), 400 random link graphs
//         embedded as TestData/Assembly/scaffold_huson6_oracle.jsonl (61 of them change the result relative to the exact-distance placement).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ScaffoldConstraints_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("scaffold_huson6_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static (List<string> Contigs, List<ScaffoldLink> Links) Data(JsonElement row) =>
        (row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList(),
         row.GetProperty("links").EnumerateArray().Select(l => new ScaffoldLink(
             l.GetProperty("c1").GetInt32(), l.GetProperty("c2").GetInt32(), l.GetProperty("gap").GetInt32(),
             Weight: l.GetProperty("w").GetInt32(), StdDev: l.GetProperty("sd").GetInt32())).ToList());

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    [Test]
    public void CombinatorialConstraints_MatchIndependentOracle_400Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        foreach (var row in rows)
        {
            var (contigs, links) = Data(row);
            Assert.That(Scaffold(contigs, links, combinatorialConstraints: true, alignOverlaps: false), Is.EqualTo(Strings(row, "expected")));
        }
    }

    [Test]
    public void WithoutTheOption_PlacementIsTheExactGuideDistance_MatchesOracleBaseline()
    {
        int changed = 0;
        foreach (var row in Rows())
        {
            var (contigs, links) = Data(row);
            var got = Scaffold(contigs, links, alignOverlaps: false);
            Assert.That(got, Is.EqualTo(Strings(row, "baseline")));
            if (!got.SequenceEqual(Strings(row, "expected"))) changed++;
        }

        Assert.That(changed, Is.GreaterThan(30), "the constraints must actually move the active contig in many cases");
    }

    [Test]
    public void DirectConstraint_MovesActiveContigToTheSideTheMateEdgeSays()
    {
        // P2 = X0 (len 22) .. 20 .. X1 (len 22); A (len 6) guided to precede X0 by 30 (sigma 40 => window +-120).
        // A mate-edge X1 -> A (weight 5) says A follows X1 (Fig. 4 b): A is placed after X1.
        string x0 = "G" + new string('C', 20) + "T", x1 = "G" + new string('A', 20) + "T", a = "GACCGT";
        var contigs = new[] { x0, x1, a };
        var links = new List<ScaffoldLink>
        {
            new(0, 1, 20, Weight: 100),
            new(2, 0, 30, Weight: 50, StdDev: 40),
            new(1, 2, 10, Weight: 5),
        };
        Assert.That(Scaffold(contigs, links, alignOverlaps: false).Single().Replace("N", "|"),
            Does.StartWith(a), "exact placement: A before X0");
        var moved = Scaffold(contigs, links, combinatorialConstraints: true, alignOverlaps: false).Single();
        Assert.That(moved.IndexOf(x0, StringComparison.Ordinal), Is.LessThan(moved.IndexOf(x1, StringComparison.Ordinal)));
        Assert.That(moved.IndexOf(x1, StringComparison.Ordinal), Is.LessThan(moved.IndexOf(a, StringComparison.Ordinal)));
    }

    [Test]
    public void NoConstraintLinks_NoBehaviourChange()
    {
        var contigs = new[] { "GAAAT", "GCCCT", "GTTTT" };
        var links = new List<ScaffoldLink> { new(0, 1, 20, Weight: 100), new(2, 0, 15, Weight: 50, StdDev: 10) };
        Assert.That(Scaffold(contigs, links, combinatorialConstraints: true, alignOverlaps: false),
            Is.EqualTo(Scaffold(contigs, links, alignOverlaps: false)));
    }
}
