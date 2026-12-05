// ASSEMBLY-OLC-001 — opt-in OLC terminal-branch (tip) pruning (R4-WP11b, A21-42).
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md (R4-WP11b). TestSpec: tests/TestSpecs/ASSEMBLY-OLC-001.md
// Sources: Langmead OLC notes p.26 (dead-end branches pruned), Myers 2005, SGA assemble.cpp:73 trimLengthThreshold = 300, SGTrimVisitor.
// Oracle: tools/review/oracles/B10/olc_tip_oracle.py (string_graph_oracle.py reduction + SGTrimVisitor, own greedy layout + consensus).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_OlcTipPruning_Tests
{
    private static IEnumerable<string> ResourceLines(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) yield return line;
    }

    private static AssemblyParameters P(int minOverlap) => new(MinOverlap: minOverlap, MinIdentity: 1.0, MinContigLength: 1);

    [Test]
    public void AssembleOLC_PruneTips_MatchesPythonOracle_160Cases()
    {
        int cases = 0, changed = 0, withPruned = 0;
        foreach (string line in ResourceLines("olc_tip_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            bool ds = c.GetProperty("ds").GetBoolean();
            int l = c.GetProperty("minOverlap").GetInt32(), tip = c.GetProperty("minTip").GetInt32();
            var expected = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var noPrune = c.GetProperty("noPrune").EnumerateArray().Select(x => x.GetString()!).ToList();

            var got = AssembleOLC(reads, P(l), ds, false, null, pruneTips: true, minTipLength: tip);
            Assert.That(got.Contigs.OrderBy(x => x, StringComparer.Ordinal).ToList(), Is.EqualTo(expected),
                $"case {cases}: {line}");
            Assert.That(got.AssembledReads, Is.EqualTo(c.GetProperty("assembled").GetInt32()), $"assembled, case {cases}");

            var off = AssembleOLC(reads, P(l), ds);
            Assert.That(off.Contigs.OrderBy(x => x, StringComparer.Ordinal).ToList(), Is.EqualTo(noPrune), $"default case {cases}");
            cases++;
            if (!expected.SequenceEqual(noPrune)) changed++;
            if (c.GetProperty("pruned").GetArrayLength() > 0) withPruned++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(100));
        Assert.That(withPruned, Is.GreaterThan(100));
        Assert.That(changed, Is.GreaterThan(100), "pruning must change the layout in the oracle corpus");
    }

    [Test]
    public void AssembleOLC_PruneTips_OffByDefault_NoPruningOfShortDeadEnds()
    {
        // Reads tile "g" with an extra read whose first base is wrong (a dead-end tip); the default (greedy_scs) keeps it.
        const string g = "ACGTTGCAAGCTTCGGATCCATGCAAGTCCGATTGACCTAGGCTAATCGGTACCGTAGTCAATGGCTAGCTTGAC";
        var reads = new List<string> { g[..30], g[18..48], g[36..66], "T" + g[19..40] };
        var off = AssembleOLC(reads, P(12));
        var on = AssembleOLC(reads, P(12), false, false, null, pruneTips: true, minTipLength: 300);
        Assert.That(off.Contigs.Count, Is.GreaterThanOrEqualTo(on.Contigs.Count));
        Assert.That(off.AssembledReads, Is.EqualTo(reads.Count));
    }

    [Test]
    public void AssembleOLC_PruneTips_InvalidLength_Throws()
    {
        var reads = new List<string> { "ACGTACGTACGTAAA", "ACGTACGTAAACCCG" };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleOLC(reads, P(5), false, false, null, pruneTips: true, minTipLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleOLC(reads, P(5), false, false, null, pruneTips: true, tipRounds: 0));
        Assert.DoesNotThrow(() => AssembleOLC(reads, P(5), false, false, null, pruneTips: false, minTipLength: 0));
    }

    [Test]
    public void AssembleOLC_PruneTips_DefaultsAreSgaValues()
    {
        Assert.That(OlcDefaultTipLength, Is.EqualTo(300));
        Assert.That(OlcDefaultTipRounds, Is.EqualTo(10));
    }

    [Test]
    public void AssembleOLC_PruneTips_EmptyAndSingleRead()
    {
        Assert.That(AssembleOLC(new List<string>(), P(5), false, false, null, pruneTips: true).Contigs, Is.Empty);
        // An isolated unit has a dead end and is shorter than 300: SGA SGTrimVisitor removes it (a unit of length >= minTipLength stays).
        var short12 = AssembleOLC(new List<string> { "ACGTACGTACGT" }, P(5), false, false, null, pruneTips: true);
        Assert.That(short12.Contigs, Is.Empty);
        Assert.That(short12.AssembledReads, Is.EqualTo(0));
        var kept = AssembleOLC(new List<string> { "ACGTACGTACGT" }, P(5), false, false, null, pruneTips: true, minTipLength: 12);
        Assert.That(kept.Contigs, Is.EqualTo(new[] { "ACGTACGTACGT" }));
    }
}
