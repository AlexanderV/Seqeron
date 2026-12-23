using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// B19 CHROM-KARYO-001 (b): every sequence fold of ChromosomeAnalyzer uses the canonical ASCII-only
/// <c>SequenceCase.ToUpperAscii</c>. The former <c>ToUpperInvariant</c> read U+017F 'ſ' as 'S' (strong base, IUPAC),
/// so two different symbols compared equal. ASCII lower case must still fold.
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_AsciiFold_Tests
{
    private const char LongS = 'ſ';

    private static string RandomDna(int length, int seed)
    {
        var rng = new Random(seed);
        return string.Concat(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]));
    }

    /// <summary>Puts <paramref name="symbol"/> at every <paramref name="step"/>-th position.</summary>
    private static string Mark(string dna, char symbol, int step)
    {
        var chars = dna.ToCharArray();
        for (int i = 0; i < chars.Length; i += step) chars[i] = symbol;
        return new string(chars);
    }

    // Contract only: the tandem-repeat finder never matches a symbol other than A, C, G and T, so 'S' was no evidence of a
    // repeat before either; the test pins that 'ſ' acts like N and that ASCII lower case is folded.
    [Test]
    public void AnalyzeCentromere_LongS_ActsLikeN_LowerCaseIsFolded()
    {
        string array = SyntheticSatellite.Array(4000);

        Assert.Multiple(() =>
        {
            Assert.That(AnalyzeCentromere("c", Mark(array, LongS, 100), windowSize: 2000),
                Is.EqualTo(AnalyzeCentromere("c", Mark(array, 'N', 100), windowSize: 2000)));
            Assert.That(AnalyzeCentromere("c", array.ToLowerInvariant(), windowSize: 2000).Length, Is.EqualTo(4000));
        });
    }

    [Test]
    public void FindHeterochromatinRegions_LongS_ActsLikeN_LowerCaseIsFolded()
    {
        string array = AlphaSatelliteSlices.Get("hsat1A_14_1");

        Assert.Multiple(() =>
        {
            Assert.That(FindHeterochromatinRegions(Mark(array, LongS, 30), 1000), Is.EqualTo(FindHeterochromatinRegions(Mark(array, 'N', 30), 1000)));
            Assert.That(FindHeterochromatinRegions(array.ToLowerInvariant(), 1000), Is.EqualTo(FindHeterochromatinRegions(array, 1000)).And.Not.Empty);
        });
    }

    // Two copies of a 171-bp monomer whose 18 marked positions (0, 10, …, 170) differ only by symbol:
    // self-similarity at period 171 is 1 for S/s and (171 − 18)/171 for S/ſ.
    [TestCase('s', 1.0, TestName = "DetectAlphaSatellite_AsciiLowerS_IsFoldedToS")]
    [TestCase(LongS, 153.0 / 171.0, TestName = "DetectAlphaSatellite_LongS_IsNotReadAsS")]
    public void DetectAlphaSatellite_Fold(char second, double expectedScore)
    {
        string monomer = RandomDna(171, 11);

        var result = DetectAlphaSatellite(Mark(monomer, 'S', 10) + Mark(monomer, second, 10));

        Assert.Multiple(() =>
        {
            Assert.That(result.BestPeriod, Is.EqualTo(171));
            Assert.That(result.PeriodicityScore, Is.EqualTo(expectedScore).Within(1e-12));
        });
    }

    // Monomers are compared with SequenceAligner.GlobalAlign, which folds with ToUpperInvariant (open B09 item). Symbols that
    // are no nucleotide code are therefore given to it as N: the 18 marked positions of the two monomers differ, the dimer
    // is a period-2 unit, and 153 of 171 positions equal the reference.
    [TestCase('s', 1, TestName = "DetectHigherOrderRepeat_AsciiLowerS_IsFoldedToS")]
    [TestCase(LongS, 2, TestName = "DetectHigherOrderRepeat_LongS_IsNotReadAsS")]
    public void DetectHigherOrderRepeat_Fold(char second, int expectedPeriod)
    {
        string monomer = RandomDna(171, 11);
        string unit = Mark(monomer, 'S', 10) + Mark(monomer, second, 10);

        Assert.That(DetectHigherOrderRepeat(unit + unit + unit).MonomersPerUnit, Is.EqualTo(expectedPeriod));
    }

    [TestCase('s', 100.0, TestName = "AssignSuprachromosomalFamily_AsciiLowerS_IsFoldedToS")]
    [TestCase(LongS, 100.0 * 153 / 171, TestName = "AssignSuprachromosomalFamily_LongS_IsNotReadAsS")]
    public void AssignSuprachromosomalFamily_Fold(char symbol, double expectedIdentity)
    {
        string monomer = RandomDna(171, 11);
        var reference = new[]
        {
            new AlphaSatelliteReferenceMonomer("ref", "acc", Mark(monomer, 'S', 10), AlphaSatelliteBoxType.A)
        };

        double identity = AssignSuprachromosomalFamily(Mark(monomer, symbol, 10), reference).MeanReferenceIdentity;

        Assert.That(identity, Is.EqualTo(expectedIdentity).Within(1e-9));
    }

    // Contract only: in these three methods 'S' itself is already a non-ACGT symbol, so the old fold gave the same
    // result; the tests pin that 'ſ' acts exactly like 'N'-class symbols and that ASCII lower case is folded.
    [Test]
    public void AnalyzeTelomeres_LongS_IsRejectedInMotif_AndBreaksTractLikeN()
    {
        string tract = RandomDna(300, 3) + string.Concat(Enumerable.Repeat("TTAGGG", 200));
        string withN = tract.Remove(900, 1).Insert(900, "N");
        string withLongS = tract.Remove(900, 1).Insert(900, LongS.ToString());

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnalyzeTelomeres("c", tract, "TTAGGſ"));
            Assert.That(AnalyzeTelomeres("c", withLongS), Is.EqualTo(AnalyzeTelomeres("c", withN)));
            Assert.That(AnalyzeTelomeres("c", tract.ToLowerInvariant(), "ttaggg"), Is.EqualTo(AnalyzeTelomeres("c", tract)));
        });
    }

    [Test]
    public void FindCenpBBoxes_LongS_NeverMatches_LowerCaseDoes()
    {
        const string box = "ttcgttggaaacggga"; // positions 1..16 of YTTCGTTGGAARCGGGA (R = A)
        Assert.Multiple(() =>
        {
            Assert.That(FindCenpBBoxes("aa" + "c" + box), Is.EqualTo(new[] { 2 }));
            Assert.That(FindCenpBBoxes("aa" + LongS + box), Is.Empty);
        });
    }

    [Test]
    public void PredictGBands_LongS_ActsLikeS_LowerCaseIsFolded()
    {
        string dna = RandomDna(4000, 5);
        IReadOnlyList<CytogeneticBand> Bands(string s) => PredictGBands("c", s, localWindow: 400, regionalWindow: 1600, step: 20);
        Assert.Multiple(() =>
        {
            Assert.That(Bands(Mark(dna, LongS, 10)), Is.EqualTo(Bands(Mark(dna, 'S', 10))));
            Assert.That(Bands(dna.ToLowerInvariant()), Is.EqualTo(Bands(dna)).And.Not.Empty);
        });
    }
}
