using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// CHROM-ANEU-001: arm-level and partial gains and losses (Taylor et al. 2018). Expected values:
/// tools/review/oracles/B19/aneu_arm_oracle.py, a search over all pairs of altered segments.
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_ArmLevelAneuploidy_Tests
{
    private const int BinSize = 10;

    /// <summary>One digit per bin, '.' for a bin without a state.</summary>
    private static List<ChromosomeAnalyzer.CopyNumberState> Bins(string copyNumbers, string chromosome = "chr1") =>
        copyNumbers.Select((c, i) => (c, i)).Where(x => x.c != '.')
            .Select(x => new ChromosomeAnalyzer.CopyNumberState(
                chromosome, x.i * BinSize, (x.i + 1) * BinSize - 1, x.c - '0', 0, x.c - '0'))
            .ToList();

    private static Dictionary<string, (int, int)> Centromere(int start, int end) => new() { ["chr1"] = (start, end) };

    private static string Describe(IEnumerable<ChromosomeAnalyzer.ArmLevelAneuploidy> events) =>
        string.Join(" ", events.Select(e => $"{e.Region},{e.Type},{e.Start},{e.End + 1},{e.CopyNumber}"));

    [TestCase("222222221111122", 50, 50, "q,PartialLoss,80,130,1 whole,PartialLoss,80,130,1", TestName = "Part of the long arm lost")]
    [TestCase("33332233332222222222", 100, 100, "p,Gain,0,100,3 whole,PartialGain,0,100,3", TestName = "Segments joined over exactly 20 %")]
    [TestCase("33322333222222222222", 100, 100, "p,PartialGain,0,30,3", TestName = "Segments not joined over 25 %")]
    [TestCase("33333333222222222222", 100, 100, "p,Gain,0,80,3 whole,PartialGain,0,80,3", TestName = "Exactly 80 % of the arm")]
    [TestCase("33333333333333333333", 95, 105, "p,Gain,0,95,3 q,Gain,105,200,3 whole,Gain,0,200,3", TestName = "Whole chromosome; the centromere bin is split")]
    [TestCase("11111111113333333333", 100, 100, "p,Loss,0,100,1 q,Gain,100,200,3 whole,PartialGain,100,200,3 whole,PartialLoss,0,100,1", TestName = "Isochromosome of the long arm")]
    [TestCase("22222222222222222222", 100, 100, "", TestName = "Euploid")]
    public void IdentifyArmLevelAneuploidy_Examples(string copies, int start, int end, string expected)
        => Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(Bins(copies), Centromere(start, end))), Is.EqualTo(expected));

    [Test]
    public void IdentifyArmLevelAneuploidy_RandomCases_MatchExhaustiveSearch()
    {
        using var stream = GetType().Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Aneuploidy.arm_level_cases.txt")!;
        using var reader = new StreamReader(stream);
        string[] cases = reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries);

        Assert.Multiple(() =>
        {
            Assert.That(cases, Has.Length.GreaterThan(50));
            foreach (string line in cases)
            {
                string[] f = line.Split('|');
                var events = ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(Bins(f[0]), Centromere(int.Parse(f[1]), int.Parse(f[2])));
                var expected = f[3].Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(e => e.Split(',')).ToList();

                Assert.That(Describe(events), Is.EqualTo(string.Join(" ", expected.Select(e => string.Join(",", e.Take(5))))), line);
                Assert.That(events.Select(e => e.Fraction), Is.EqualTo(expected.Select(e => int.Parse(e[5]) / double.Parse(e[6]))), line);
            }
        });
    }

    [Test]
    [Description("Regional changes of a depth profile, from depth to event")]
    public void IdentifyArmLevelAneuploidy_FromDepth()
    {
        var depth = Enumerable.Range(0, 20).Select(i => ("chr5", i * 1_000_000, i is >= 12 and < 17 ? 15.0 : 30.0));
        var states = ChromosomeAnalyzer.DetectAneuploidy(depth, 30.0);

        var events = ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, new Dictionary<string, (int, int)> { ["chr5"] = (5_000_000, 5_000_000) });

        Assert.That(events, Is.EqualTo(new[]
        {
            new ChromosomeAnalyzer.ArmLevelAneuploidy("chr5", "q", "PartialLoss", 12_000_000, 16_999_999, 1, 5 / 15.0),
            new ChromosomeAnalyzer.ArmLevelAneuploidy("chr5", "whole", "PartialLoss", 12_000_000, 16_999_999, 1, 0.25),
        }));
        Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states), Is.Empty);
    }

    [Test]
    public void IdentifyArmLevelAneuploidy_ExpectedCopies_DecideWhatIsAltered()
    {
        var x = Bins("1111", "chrX");
        var tetraploid = Bins("4444433333");

        Assert.Multiple(() =>
        {
            Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(x)), Is.EqualTo("whole,Loss,0,40,1"));
            Assert.That(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(x, expectedCopyNumbers: new Dictionary<string, int> { ["chrX"] = 1 }), Is.Empty);
            Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(tetraploid, expectedPloidyLevel: 4)),
                Is.EqualTo("whole,PartialLoss,50,100,3"));
        });
    }

    [Test]
    public void IdentifyArmLevelAneuploidy_Fractions_AreApplied()
    {
        var states = Bins("3332333222");      // 7 of 10 bins joined over one, 14 %

        Assert.Multiple(() =>
        {
            Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states)), Is.EqualTo("whole,PartialGain,0,70,3"));
            Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, armFraction: 0.7)), Is.EqualTo("whole,Gain,0,70,3"));
            Assert.That(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, partialFraction: 0.75), Is.Empty);
            Assert.That(Describe(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, maxInterruption: 0)), Is.EqualTo("whole,PartialGain,0,30,3"));
        });
    }

    [Test]
    [Description("States of unequal width count by length, their order does not matter, and the last int position is reached")]
    public void IdentifyArmLevelAneuploidy_Segments_CountByLength()
    {
        ChromosomeAnalyzer.CopyNumberState[] segments =
        [
            new("chr1", 2_000_000_000, int.MaxValue, 2, 0, 2),
            new("chr1", 0, 1_799_999_999, 4, 0, 4),
            new("chr1", 1_800_000_000, 1_999_999_999, 3, 0, 3),
        ];

        var call = ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(segments).Single();

        Assert.That(call, Is.EqualTo(new ChromosomeAnalyzer.ArmLevelAneuploidy(
            "chr1", "whole", "Gain", 0, 1_999_999_999, 4, 2_000_000_000 / 2_147_483_648.0)));
    }

    [Test]
    public void IdentifyArmLevelAneuploidy_InvalidInput_Throws()
    {
        var states = Bins("22");
        ChromosomeAnalyzer.CopyNumberState[] overlap = [new("c", 0, 10, 2, 0, 2), new("c", 10, 20, 2, 0, 2)];

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.IdentifyArmLevelAneuploidy([]), Is.Empty);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(null!), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(overlap), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy([new("c", 0, 10, -1, 0, 0)]), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy([new("c", 5, 4, 2, 0, 2)]), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, Centromere(10, 5)), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, expectedPloidyLevel: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, armFraction: 1.1), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, partialFraction: 0.9), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(states, maxInterruption: double.NaN), Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
