using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R1-WP28 (A16-1) tools: <c>find_marker_hits</c>, <c>window_masker_thresholds</c>, <c>filter_by_length</c>,
/// <c>sort_by_length</c>. Expected values are the sourced values of the core tests (compleasm / BLAST E-value
/// oracle, WindowMasker win_mask_gen_counts.cpp oracle, QUAST --min-contig, seqkit seq -m/-M) asserted through the wrapper.
/// </summary>
[TestFixture]
public class AssemblyUtilityToolsTests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    private const string Core = "TGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTAGTCAATATTCAACATTTGAATGCCAAACTATACC";

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    // ---- find_marker_hits ---------------------------------------------------------------------------------------------

    [Test]
    public void FindMarkerHits_Binding_ForwardHitGeometry()
    {
        // marker embedded at [3, 3 + |Core|) of a lower-case assembly: one full-length '+' hit, identity 1, coverage 1.
        var asm = new List<NamedSequence> { new("a", "ccc" + Core.ToLowerInvariant() + "ggg") };
        var hit = ChromosomeTools.FindMarkerHits(Core, asm).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.SequenceId, Is.EqualTo("a"));
            Assert.That(hit.Strand, Is.EqualTo('+'));
            Assert.That((hit.Start, hit.End), Is.EqualTo((3, 3 + Core.Length - 1)));
            Assert.That((hit.MarkerStart, hit.MarkerEnd), Is.EqualTo((0, Core.Length - 1)));
            Assert.That(hit.Identity, Is.EqualTo(1.0));
            Assert.That(hit.Coverage, Is.EqualTo(1.0));
            Assert.That(hit.EValue, Is.GreaterThan(0).And.LessThan(1e-10));
        });
    }

    [Test]
    public void FindMarkerHits_Binding_ReverseStrandKeepsForwardSequenceCoordinates()
    {
        var asm = new List<NamedSequence> { new("a", "ccc" + ReverseComplement(Core) + "ggg") };
        var hit = ChromosomeTools.FindMarkerHits(Core, asm).Items.Single(h => h.Strand == '-');
        Assert.Multiple(() =>
        {
            Assert.That((hit.Start, hit.End), Is.EqualTo((3, 3 + Core.Length - 1)));
            Assert.That((hit.MarkerStart, hit.MarkerEnd), Is.EqualTo((0, Core.Length - 1)));
            Assert.That(hit.Identity, Is.EqualTo(1.0));
        });
    }

    // Core/assess_completeness test: 15 substitutions (every 20 bp) in a 300-bp marker leave no exact 28-mer (no hit) but
    // 19-bp runs, so word 11 finds it with BLAST E = 3.38e-138 (sourced in AssessCompletenessTests); a tighter cut-off drops it.
    [Test]
    public void FindMarkerHits_SeedWordSizeAndMaxEValue_AreForwarded()
    {
        string marker = Rep("ACGTTGCAGGCTAACCTTAGGCATCGATCGGATTACAGGCCATTAGC", 7)[..300];
        var chars = marker.ToCharArray();
        for (int i = 0; i < 15; i++)
            chars[10 + 20 * i] = chars[10 + 20 * i] == 'A' ? 'T' : 'A';
        var asm = new List<NamedSequence> { new("scaf", Rep("T", 100) + new string(chars) + Rep("T", 100)) };

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FindMarkerHits(marker, asm).Items, Is.Empty);
            var hits = ChromosomeTools.FindMarkerHits(marker, asm, seedWordSize: 11).Items;
            Assert.That(hits.Select(h => h.EValue).Min(), Is.EqualTo(3.38e-138).Within(0.5).Percent);
            Assert.That(ChromosomeTools.FindMarkerHits(marker, asm, seedWordSize: 11, maxEValue: 1e-300).Items, Is.Empty);
        });
    }

    [Test]
    public void FindMarkerHits_Schema_ValidatesCorrectly()
    {
        var asm = new List<NamedSequence> { new("a", Core) };
        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => ChromosomeTools.FindMarkerHits(Core, asm));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindMarkerHits(null!, asm));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindMarkerHits(Core, null!));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindMarkerHits("", asm));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindMarkerHits(Core, asm, seedWordSize: 3));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FindMarkerHits(Core, asm, maxEValue: 0));
        });
    }

    // ---- window_masker_thresholds (Python oracle of win_mask_gen_counts.cpp, repeat_windowmasker_pct_oracle.py) ------------

    // Oracle cases of GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests: (seqs, k, percentiles) -> (t_low, t_extend, t_threshold, t_high).
    private static readonly object[][] Oracle =
    {
        new object[] { new[] { "TCAAAACCGGCGATATAATCGGTANAACACCTCCTTCGCGCGCTRAATATGTATGGTACATAYCTGAAACCACATCTANAATGCTGT", "AGGCCCTACTAATCGTGNAGAGACAAGNGCACCATTGTCGAAAACAGGGGGATTTAGAAGTGCCCCGTGCCCCGTGCCCCGTGCCCCGTCCATGATTGAGCTGTCGGGTGTACTTTAAATTCC" }, 4, new[] { 90.0, 95.0, 95.0, 99.8 }, new[] { 4, 4, 4, 6 } },
        new object[] { new[] { "GGCTCAGGGTCATAGGTGATCCACCTAGGAGACTAACTTCTAGAGCGAA" }, 15, new[] { 90.0, 99.0, 99.5, 99.8 }, new[] { 1, 1, 1, 1 } },
        new object[] { new[] { "GTCTCCCCACATATTTGAAACGGCCTATATCTAGGGCCGTTATATCTAGGGCCGTTATATCTAGGGCCGTCTAGATATAACGGCCCTAGATATACATATGGTATCGGGCGGTTCTCTTGAGGAGGTA" }, 4, new[] { 10.0, 50.0, 95.0, 100.0 }, new[] { 1, 1, 6, 14 } },
    };

    [TestCaseSource(nameof(Oracle))]
    public void WindowMaskerThresholds_Binding_MatchesWinMaskGenCountsOracle(string[] seqs, int k, double[] p, int[] expected)
    {
        var named = seqs.Select((s, i) => new NamedSequence($"s{i}", s)).ToList();
        var th = ChromosomeTools.WindowMaskerThresholds(named, k, p[0], p[1], p[2], p[3]);
        Assert.That(new[] { th.TLow, th.TExtend, th.TThreshold, th.THigh }, Is.EqualTo(expected));
        Assert.That(th.UseMinCount, Is.EqualTo((expected[0] + 1) / 2));
    }

    [Test]
    public void WindowMaskerThresholds_Schema_ValidatesCorrectly()
    {
        var seqs = new List<NamedSequence> { new("s", Rep("ACGTTGCA", 30)) };
        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => ChromosomeTools.WindowMaskerThresholds(seqs, 4));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerThresholds(null!));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.WindowMaskerThresholds(seqs, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.WindowMaskerThresholds(seqs, 4, thresholdPercentile: 101));
            // Core defaults -th 90,99,99.5,99.8 are applied.
            Assert.That(ChromosomeTools.WindowMaskerThresholds(seqs, 4),
                Is.EqualTo(ChromosomeTools.WindowMaskerThresholds(seqs, 4, 90, 99, 99.5, 99.8)));
            // A pattern ignores kmerSize.
            Assert.DoesNotThrow(() => ChromosomeTools.WindowMaskerThresholds(seqs, 0, pattern: "1101"));
        });
    }

    // ---- filter_by_length / sort_by_length (QUAST --min-contig, seqkit seq -m/-M; stable LINQ sort) ----------------------

    private static readonly List<NamedSequence> Mixed = new()
    {
        new("a", "ACGT"), new("b", "ACGTAC"), new("c", "AC"), new("d", "ACGTNN"), new("e", "A"),
    };

    [Test]
    public void FilterByLength_Binding_BoundsAreInclusive_AndOrderIsKept()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FilterByLength(Mixed).Items.Select(s => s.Id), Is.EqualTo(new[] { "a", "b", "c", "d", "e" }));
            Assert.That(ChromosomeTools.FilterByLength(Mixed, minLength: 4).Items.Select(s => s.Id), Is.EqualTo(new[] { "a", "b", "d" }));
            Assert.That(ChromosomeTools.FilterByLength(Mixed, 2, 4).Items.Select(s => s.Id), Is.EqualTo(new[] { "a", "c" }));
            Assert.That(ChromosomeTools.FilterByLength(Mixed, 5, 4).Items, Is.Empty, "min above max yields nothing");
            Assert.Throws<ArgumentException>(() => ChromosomeTools.FilterByLength(null!));
        });
    }

    [Test]
    public void SortByLength_Binding_IsStable_DescendingByDefault()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.SortByLength(Mixed).Items.Select(s => s.Id), Is.EqualTo(new[] { "b", "d", "a", "c", "e" }));
            Assert.That(ChromosomeTools.SortByLength(Mixed, descending: false).Items.Select(s => s.Id), Is.EqualTo(new[] { "e", "c", "a", "b", "d" }));
            Assert.Throws<ArgumentException>(() => ChromosomeTools.SortByLength(null!));
        });
    }
}
