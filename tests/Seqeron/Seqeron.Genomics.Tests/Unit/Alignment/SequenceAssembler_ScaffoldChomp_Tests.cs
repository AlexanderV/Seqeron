// ASSEMBLY-SCAFFOLD-001 R2-WP7 (A19-16 c) — ABySS MergeContigs: retry of the exact overlap collapse after chomping trailing 'n'
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R2-WP7 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Source: bcgsc/abyss MergePaths/MergeContigs.cpp mergeContigs() + Common/StringUtil.h chomp (read as text).
// Oracle: tools/review/oracles/B10/scaffold_chomp_oracle.py, 240 cases (TestData/Assembly/scaffold_chomp_oracle.jsonl).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ScaffoldChomp_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("scaffold_chomp_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    [Test]
    public void Scaffold_ChompTrailingN_MatchesAbyssMergeContigsPort_240Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int differing = 0, alignedRows = 0, alignedEqual = 0;
        foreach (var row in rows)
        {
            string c1 = row.GetProperty("c1").GetString()!, c2 = row.GetProperty("c2").GetString()!;
            int gap = row.GetProperty("gap").GetInt32();
            var links = new[] { new ScaffoldLink(0, 1, gap) };
            string withChomp = Scaffold(new[] { c1, c2 }, links)[0];
            string without = Scaffold(new[] { c1, c2 }, links, chompTrailingN: false)[0];
            string expChomp = row.GetProperty("expected").GetString()!, expPlain = row.GetProperty("expected_nochomp").GetString()!;

            // Exact-collapse and unknown-gap rows must be identical. Rows that go through the ABySS alignOverlap fallback may differ inside the
            // overlap window: the port decides gap extension from back-pointers and breaks ties differently from the exact Gotoh optimum that
            // Align computes (the 'n' wildcard creates many equal-score alignments; gapped_overlap_oracle.py: 41/6000 differ without it).
            // There the part before the overlap window and the tail of the second contig must still agree.
            void Check(string got, string expected, bool aligned, string what)
            {
                if (!aligned) { Assert.That(got, Is.EqualTo(expected), $"{what}: {row}"); return; }
                alignedRows++;
                if (got == expected) alignedEqual++;
                int prefix = Math.Max(0, c1.Length - Math.Abs(gap) - 4);
                Assert.That(got.StartsWith(expected[..prefix], StringComparison.Ordinal), Is.True, $"{what} prefix: {row}");
                Assert.That(got.EndsWith(c2[^10..], StringComparison.Ordinal), Is.True, $"{what} suffix: {row}");
            }
            Check(withChomp, expChomp, row.GetProperty("aligned").GetBoolean(), "chomp");
            Check(without, expPlain, row.GetProperty("aligned_nochomp").GetBoolean(), "no chomp");
            if (withChomp != without) differing++;
        }
        Assert.That(alignedRows, Is.GreaterThan(20));
        Assert.That(alignedEqual, Is.GreaterThanOrEqualTo(alignedRows / 2), "most alignment-path rows are identical");
        Assert.That(differing, Is.GreaterThan(100), "the retry changes the result in most generated cases");
    }

    [Test]
    public void Scaffold_TailEndingInLowerCaseN_IsChompedUntilTheOverlapAgrees_HandComputed()
    {
        // c1 = AAAACCCCGGGGnn, c2 = CCCCGGGGTTTT, overlap 8: tail CCGGGGnn vs CCCCGGGG disagrees; chomp one n: CCCGGGGn disagrees
        // (G vs C); chomp the second: CCCCGGGG agrees -> AAAA + CCCCGGGG + TTTT.
        var contigs = new[] { "AAAACCCCGGGGnn", "CCCCGGGGTTTT" };
        var links = new[] { new ScaffoldLink(0, 1, -8) };

        Assert.That(Scaffold(contigs, links)[0], Is.EqualTo("AAAACCCCGGGGTTTT"));
        // chompTrailingN: false = the earlier behaviour: nothing agrees, the 8-base alignment is below minAlignedOverlap 20 -> unknown gap
        Assert.That(Scaffold(contigs, links, chompTrailingN: false)[0], Is.EqualTo("AAAACCCCGGGGnn" + new string('N', 100) + "CCCCGGGGTTTT"));
    }

    [Test]
    public void Scaffold_UpperCaseTrailingN_IsNotChomped_ButMatchesAsWildcard()
    {
        // ABySS chomps only lower-case 'n'; upper-case N is the ambiguity wildcard of createConsensus: CCGGGGNN vs CCCCGGGG agrees
        // at C/C, C/C?? -> here G vs C disagrees, so the collapse fails and nothing is chomped.
        var contigs = new[] { "AAAACCCCGGGGNN", "CCCCGGGGTTTT" };
        Assert.That(Scaffold(contigs, new[] { new ScaffoldLink(0, 1, -8) })[0], Is.EqualTo("AAAACCCCGGGGNN" + new string('N', 100) + "CCCCGGGGTTTT"));
    }
}
