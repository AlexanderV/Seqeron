using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>CHROM-ALPHASAT-001 (B19): <see cref="DecomposeAlphaSatellite"/>.</summary>
[TestFixture]
public class ChromosomeAnalyzer_AlphaSatelliteMonomers_Tests
{
    private static AlphaSatelliteReferenceMonomer Monomer(string name, string sequence) =>
        new(name, "test", sequence, AlphaSatelliteBoxType.A);

    private static string Format(IEnumerable<AlphaSatelliteMonomer> monomers) =>
        string.Join(" ", monomers.Select(m => $"{m.Reference.Name}{(m.IsReverseStrand ? "'" : "")}:{m.Start}-{m.End}"));

    [Test]
    public void DecomposeAlphaSatellite_ConcatenatedMonomers_AreRecoveredWithStrand()
    {
        string j1 = AlphaSatelliteSlices.Consensus("J1"), w5 = AlphaSatelliteSlices.Consensus("W5");
        string m1 = AlphaSatelliteSlices.Consensus("M1");

        var monomers = DecomposeAlphaSatellite(j1 + DnaSequence.GetReverseComplementString(w5) + m1);

        int second = j1.Length, third = second + w5.Length;
        Assert.That(Format(monomers), Is.EqualTo($"J1:0-{second} W5':{second}-{third} M1:{third}-{third + m1.Length}"));
        Assert.That(monomers.Select(m => m.Identity), Is.All.EqualTo(100.0));
    }

    // Small enough to derive by hand (match +1, mismatch/insertion/deletion -1).
    [TestCase("ACGTTACGTT", "X:0-5 X:5-10", TestName = "Decompose_TwoCopies")]
    [TestCase("ACGTTACTT", "X:0-5 X:5-9", TestName = "Decompose_DeletionInSecondCopy")]
    [TestCase("ACGGTTACGTT", "X:0-6 X:6-11", TestName = "Decompose_InsertionInFirstCopy")]
    [TestCase("AACGTACGTT", "X':0-5 X:5-10", TestName = "Decompose_BothStrands")]
    public void DecomposeAlphaSatellite_SmallMonomer(string sequence, string expected)
    {
        var monomers = DecomposeAlphaSatellite(sequence, [Monomer("X", "ACGTT")], minIdentityPercent: 0);

        Assert.That(Format(monomers), Is.EqualTo(expected));
    }

    [Test]
    public void DecomposeAlphaSatellite_WithoutThreshold_TilesTheSequence()
    {
        foreach (string slice in new[] { "D22Z1", "ct_1_7", "mon_5_1" })
        {
            string sequence = AlphaSatelliteSlices.Get(slice);
            var monomers = DecomposeAlphaSatellite(sequence, minIdentityPercent: 0);

            Assert.That(monomers[0].Start, Is.Zero);
            Assert.That(monomers[^1].End, Is.EqualTo(sequence.Length));
            Assert.That(monomers.Skip(1).Select(m => m.Start), Is.EqualTo(monomers.SkipLast(1).Select(m => m.End)));
        }
    }

    // First monomers of the 0 % decomposition; tools/review/oracles/B19/monomer_decomposition.py.
    [TestCase("D11Z1", 
        "W2:0-93 W3:93-264 W4:264-434 W5:434-605 W1:605-773 W2:773-943 W3:943-1114 W4:1114-1284 W5:1284-1455 " +
        "W1:1455-1623 W2:1623-1793 W3:1793-1964")]
    [TestCase("D22Z1", 
        "D2':0-127 D1':127-298 D2':298-469 D1':469-636 D2':636-807 D1':807-978 D2':978-1149 D1':1149-1320 D2'" +
        ":1320-1491 D1':1491-1662 D2':1662-1833 D1':1833-2000")]
    public void DecomposeAlphaSatellite_Chm13_MatchesOracle(string slice, string expected)
    {
        var monomers = DecomposeAlphaSatellite(AlphaSatelliteSlices.Get(slice), minIdentityPercent: 0);

        Assert.That(Format(monomers.Take(12)), Is.EqualTo(expected));
    }

    [Test]
    public void DecomposeAlphaSatellite_OnlyN_HasNoMonomers() =>
        Assert.That(DecomposeAlphaSatellite(new string('N', 500)), Is.Empty);

    [Test]
    public void DecomposeAlphaSatellite_InvalidArguments()
    {
        Assert.Multiple(() =>
        {
            Assert.That(DecomposeAlphaSatellite(""), Is.Empty);
            Assert.That(DecomposeAlphaSatellite(null!), Is.Empty);
            Assert.Throws<ArgumentException>(() => DecomposeAlphaSatellite("ACGT", []));
            Assert.Throws<ArgumentException>(() => DecomposeAlphaSatellite("ACGT", [Monomer("X", "")]));
            // The decomposition keeps scores in 16-bit lanes: at most 16 000 bases per reference monomer.
            Assert.Throws<ArgumentException>(() => DecomposeAlphaSatellite("ACGT", [Monomer("X", new string('A', 16_001))]));
            Assert.DoesNotThrow(() => DecomposeAlphaSatellite("ACGT", [Monomer("X", new string('A', 16_000))]));
            Assert.Throws<ArgumentOutOfRangeException>(() => DecomposeAlphaSatellite("ACGT", null, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => DecomposeAlphaSatellite("ACGT", null, 101));
            Assert.Throws<ArgumentOutOfRangeException>(() => DecomposeAlphaSatellite("ACGT", null, double.NaN));
        });
    }
}
