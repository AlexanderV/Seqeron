// ONCO-SV-001 — templated insertion chains and cycles (gGnome tic).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Hadi et al. (2020) Cell 183:197-210; mskilab-org/gGnome @dc85a56 tic().
// Every expected event was produced by the original program: tools/review/oracles/B25/sv_gGnome_tic_oracle.R.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectTemplatedInsertions_Tests
{
    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2) => new(c1, p1, s1, c2, p2, s2);

    /// <summary>1:20 Mb → insertion 2:40,000,000-40,200,000 → insertion 3:60,000,000-60,100,000 (reversed) → 1:90 Mb.</summary>
    private static List<SomaticRearrangement> Chain() => new()
    {
        Sv("1", 20_000_000, '+', "2", 40_000_000, '-'),
        Sv("2", 40_200_000, '+', "3", 60_100_000, '+'),
        Sv("3", 60_000_000, '-', "1", 90_000_000, '-')
    };

    private static string Describe(TemplatedInsertionEvent e)
        => (e.IsCycle ? "cycle " : "chain ") + string.Join(" ", e.Junctions) + " | "
           + string.Join(" ", e.Insertions.Select(i => $"{i.Chromosome}:{i.Start}{(i.IsReversed ? "<" : ">")}{i.End}"));

    private static string[] Run(IReadOnlyList<SomaticRearrangement> svs, TemplatedInsertionOptions? options = null)
        => DetectTemplatedInsertions(svs, options).Select(Describe).ToArray();

    [Test]
    public void DetectTemplatedInsertions_Chain_GivesOrderedInsertions()
    {
        var chain = DetectTemplatedInsertions(Chain()).Single();
        Assert.Multiple(() =>
        {
            Assert.That(Describe(chain), Is.EqualTo("chain 0 1 2 | 2:40000000>40200000 3:60000000<60100000"));
            Assert.That(chain.InsertionChromosomeCount, Is.EqualTo(2));
        });
    }

    [Test]
    public void DetectTemplatedInsertions_ClosedWalk_IsACycle()
    {
        var svs = Chain();
        svs[0] = svs[0] with { Position1 = 90_300_000 }; // the chain returns to chromosome 1 next to its start
        Assert.That(Run(svs), Is.EqualTo(new[] { "cycle 0 1 2 | 2:40000000>40200000 3:60000000<60100000 1:90000000>90300000" }));
    }

    [Test]
    public void DetectTemplatedInsertions_TwoJunctionCycle()
    {
        var svs = new[] { Sv("1", 20_000_000, '-', "2", 40_000_000, '-'), Sv("1", 20_100_000, '+', "2", 40_300_000, '+') };
        Assert.That(Run(svs), Is.EqualTo(new[] { "cycle 0 1 | 2:40000000>40300000 1:20000000<20100000" }));
    }

    [Test]
    public void DetectTemplatedInsertions_OutwardFacingBreakends_AreNoInsertion()
    {
        var svs = Chain();
        svs[0] = svs[0] with { Strand2 = '+' };
        svs[1] = svs[1] with { Strand1 = '-' };
        Assert.That(Run(svs), Is.EqualTo(new[] { "chain 1 2 | 3:60000000<60100000" }), "the pair on chromosome 2 is dropped, the rest stays");
    }

    // max.insert is inclusive; a longer pair inside the cushion makes both junctions, and so the whole chain, unclean.
    [TestCase(40_500_000, 1)]
    [TestCase(40_500_001, 0)]
    [TestCase(40_999_999, 0)]
    public void DetectTemplatedInsertions_InsertLengthLimit(long right, int events)
    {
        var svs = Chain();
        svs[1] = svs[1] with { Position1 = right };
        Assert.That(DetectTemplatedInsertions(svs), Has.Count.EqualTo(events));
    }

    [Test]
    public void DetectTemplatedInsertions_InsertionBeyondTheCushion_LeavesTheRest()
    {
        var svs = Chain();
        svs[1] = svs[1] with { Position1 = 41_000_000 };
        Assert.That(Run(svs), Is.EqualTo(new[] { "chain 1 2 | 3:60000000<60100000" }));
    }

    // A third breakend closer than 1 Mb to an insertion discards the chain; at exactly 1 Mb it is another cluster.
    [TestCase(41_199_999, 0)]
    [TestCase(41_200_000, 1)]
    public void DetectTemplatedInsertions_Cushion(long position, int events)
    {
        var svs = Chain();
        svs.Add(Sv("2", position, '+', "7", 1_000_000, '+'));
        Assert.That(DetectTemplatedInsertions(svs), Has.Count.EqualTo(events));
    }

    [TestCase(10_000, '+', '-', 1)] // small deletion-like
    [TestCase(10_000, '-', '+', 1)] // small duplication-like
    [TestCase(10_001, '+', '-', 0)]
    [TestCase(10_000, '+', '+', 0)] // inversions are never "small"
    public void DetectTemplatedInsertions_SmallEvents_AreIgnored(long span, char s1, char s2, int events)
    {
        var svs = Chain();
        svs.Add(Sv("2", 40_050_000, s1, "2", 40_050_000 + span, s2));
        Assert.That(DetectTemplatedInsertions(svs), Has.Count.EqualTo(events));
    }

    [Test]
    public void DetectTemplatedInsertions_MinimumLength_CountsAPathOneLonger()
    {
        var cycle = Chain();
        cycle[0] = cycle[0] with { Position1 = 90_300_000 };
        var four = new TemplatedInsertionOptions { MinLength = 4 };
        Assert.That((Run(Chain(), four).Length, Run(cycle, four).Length), Is.EqualTo((1, 0)));
    }

    // Not from gGnome: there two breakends at one base are an insertion only when the '-' end comes first in the input.
    [Test]
    public void DetectTemplatedInsertions_OneBaseInsertion_DoesNotDependOnOrder()
    {
        var svs = Chain();
        svs[1] = svs[1] with { Position1 = 40_000_000 };
        string[] expected = { "chain 0 1 2 | 2:40000000>40000000 3:60000000<60100000" };
        Assert.Multiple(() =>
        {
            Assert.That(Run(svs), Is.EqualTo(expected));
            Assert.That(Run(new[] { svs[1], svs[0], svs[2] }), Is.EqualTo(new[] { "chain 1 0 2 | 2:40000000>40000000 3:60000000<60100000" }));
        });
    }

    [Test]
    public void DetectTemplatedInsertions_Contract()
    {
        Assert.Multiple(() =>
        {
            Assert.That(DetectTemplatedInsertions(Array.Empty<SomaticRearrangement>()), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => DetectTemplatedInsertions(null!));
            Assert.Throws<ArgumentException>(() => DetectTemplatedInsertions(new[] { Sv("", 1, '+', "1", 2, '-') }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectTemplatedInsertions(Chain(), new TemplatedInsertionOptions { CushionBp = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectTemplatedInsertions(Chain(), new TemplatedInsertionOptions { MinLength = 0 }));
        });
    }
}
