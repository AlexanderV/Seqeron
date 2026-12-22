// B04 reopened R6-WP1 (B04-R1, SequenceComplexity part): string.ToUpperInvariant / char.ToLowerInvariant applied to sequence
// characters were replaced by the canonical ASCII-only Seqeron.Genomics.Infrastructure.SequenceCase.ToUpperAscii / ToLowerAscii.
// Under the invariant culture (Unicode simple case mapping, UnicodeData.txt) U+017F LATIN SMALL LETTER LONG S upper-cases to
// U+0053 'S' and U+212A KELVIN SIGN lower-cases to U+006B 'k', so a non-ASCII letter silently became an ASCII sequence symbol.
// Nucleotide/IUPAC alphabets are ASCII (IUPAC-IUB 1970, NC-IUB 1985); a non-ASCII character is an unknown symbol, exactly like
// the ASCII placeholder '#'. Precedent: B10 SequenceAssembler_NonAsciiFold_R2WP2_Tests (F273).
// Expected values: independent Python computation from the definitions (exact code-point symbols), see B04.md F66:
//   LC("Sſ", m=2, a=2) = 1.0 (old fold "SS": 2/3); k-mer entropy("Sſ", k=1) = 1.0 bit (old: 0); DUST("SSSſ") = 0 (old: 1.0);
//   LZ76("SſS") = 3 (old "SSS": 2); normalised LZ("SſS") = 3/(3/log2 3) = log2 3 = 1.5849625007211563 (old 1.0566416671474375).
// One test per site of SequenceComplexity.cs; for ACGT-only kernels the 'ſ' input must equal the '#' input.
// The k-mer-counting kernels (LC, k-mer entropy, DUST score) also need KmerAnalyzer.CountKmersCore's fold (B04 for B06).

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class SequenceComplexity_NonAsciiFold_R6WP1_Tests
{
    private const char LongS = '\u017F';   // U+017F, invariant upper-case 'S'
    private const char Kelvin = '\u212A';  // U+212A, invariant lower-case 'k'
    private const double Log2Of3 = 1.5849625007211563;

    // :90 CalculateLinguisticComplexity(string, m, a): Sſ has two distinct symbols, V1 = 2, V2 = 1 -> 3/3 (old fold "SS" -> 2/3).
    [Test]
    public void LinguisticComplexity_FixedAlphabet_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateLinguisticComplexity("S" + LongS, 2, 2), Is.EqualTo(1.0).Within(1e-15));
            Assert.That(SequenceComplexity.CalculateLinguisticComplexity("S#", 2, 2), Is.EqualTo(1.0).Within(1e-15));
            Assert.That(SequenceComplexity.CalculateLinguisticComplexity("sS", 2, 2), Is.EqualTo(2.0 / 3).Within(1e-15), "ASCII case still folds");
            // Two distinct symbols do not fit a = 1 (old fold: 1 symbol, accepted).
            Assert.Throws<ArgumentException>(() => SequenceComplexity.CalculateLinguisticComplexity("S" + LongS, 2, 1));
        });
    }

    // :124 CalculateLinguisticComplexity(string, m): alphabet {A,C,G,T,S,ſ} = 6, LC = 1.0 (old: {A,C,G,T,S} = 5, 2/3).
    [Test]
    public void LinguisticComplexity_Default_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateLinguisticComplexity("S" + LongS), Is.EqualTo(1.0).Within(1e-15));
            Assert.That(SequenceComplexity.CalculateLinguisticComplexity("S#"), Is.EqualTo(1.0).Within(1e-15));
        });
    }

    // :217 CalculateShannonEntropy(string): counts A/C/G/T/U only; 'ſ' is excluded like '#' (passed before the fix too).
    [Test]
    public void ShannonEntropy_LongSIsExcludedLikePlaceholder()
    {
        Assert.That(SequenceComplexity.CalculateShannonEntropy("ACGT" + LongS + "aa"),
            Is.EqualTo(SequenceComplexity.CalculateShannonEntropy("ACGT#aa")));
    }

    // :304 CalculateKmerEntropy(string, k): "Sſ", k = 1 -> two equiprobable symbols = 1 bit (old: one symbol, 0).
    [Test]
    public void KmerEntropy_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateKmerEntropy("S" + LongS, 1), Is.EqualTo(1.0).Within(1e-15));
            Assert.That(SequenceComplexity.CalculateKmerEntropy("S#", 1), Is.EqualTo(1.0).Within(1e-15));
            Assert.That(SequenceComplexity.CalculateKmerEntropy("sS", 1), Is.EqualTo(0.0), "ASCII case still folds");
        });
    }

    // :356 CalculateKmerEntropy(string, k, correction, normalize): same tally, plug-in estimator.
    [Test]
    public void KmerEntropy_WithCorrection_LongSIsDistinctSymbol()
    {
        Assert.That(SequenceComplexity.CalculateKmerEntropy("S" + LongS, 1, KmerEntropyCorrection.None),
            Is.EqualTo(1.0).Within(1e-15));
    }

    // :479 CalculateWindowedComplexity(string): windows with a non-ACGTU symbol are skipped; 'ſ' == '#' (passed before).
    [Test]
    public void WindowedComplexity_LongSWindowIsSkippedLikePlaceholder()
    {
        string left = "ACGTACGTAC", right = "GGGGGGCCCC";
        var withLongS = SequenceComplexity.CalculateWindowedComplexity(left + LongS + right, 8, 1).ToList();
        var withHash = SequenceComplexity.CalculateWindowedComplexity(left + "#" + right, 8, 1).ToList();
        Assert.That(withLongS, Is.EqualTo(withHash));
    }

    // :611 FindLowComplexityRegions(string): a window with an undefined symbol is never flagged; 'ſ' == '#' (passed before).
    [Test]
    public void LowComplexityRegions_LongSWindowLikePlaceholder()
    {
        string run = new('A', 12);
        var withLongS = SequenceComplexity.FindLowComplexityRegions(run + LongS + run, 8, 1.0).ToList();
        var withHash = SequenceComplexity.FindLowComplexityRegions(run + "#" + run, 8, 1.0).ToList();
        Assert.That(withLongS, Is.EqualTo(withHash));
    }

    // :868 CalculateDustScore(string): triplets SSS, SSſ are distinct -> 0 (old fold "SSSS": 1/(2-1) = 1.0).
    [Test]
    public void DustScore_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateDustScore("SSS" + LongS), Is.EqualTo(0.0));
            Assert.That(SequenceComplexity.CalculateDustScore("SSS#"), Is.EqualTo(0.0));
            Assert.That(SequenceComplexity.CalculateDustScore("sssS"), Is.EqualTo(1.0), "ASCII case still folds");
        });
    }

    // :989 MaskLowComplexity: output is the upper-cased input; 'ſ' must be kept, not rewritten to 'S' (sdust splits on it like '#').
    [Test]
    public void MaskLowComplexity_LongSIsKeptAndSplitsLikePlaceholder()
    {
        string run = new('a', 20);
        string got = SequenceComplexity.MaskLowComplexity(run + LongS + run, maskChar: 'X');
        string hash = SequenceComplexity.MaskLowComplexity(run + "#" + run, maskChar: 'X');
        Assert.Multiple(() =>
        {
            Assert.That(got[20], Is.EqualTo(LongS));
            Assert.That(got.Remove(20, 1), Is.EqualTo(hash.Remove(20, 1)));
            Assert.That(hash[20], Is.EqualTo('#'));
        });
    }

    // :1053 FindDustIntervals, dustmasker engine: IUPAC DNA only; 'ſ' is not IUPAC 'S' and is rejected like '#'
    // (old fold: 'ſ' -> 'S' accepted as the IUPAC code S = C/G).
    [Test]
    public void FindLowComplexityIntervals_Dustmasker_LongSIsNotIupac()
    {
        string run = new('A', 20);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() =>
                SequenceComplexity.FindLowComplexityIntervals(run + "#" + run, engine: DustEngine.Dustmasker));
            Assert.Throws<ArgumentException>(() =>
                SequenceComplexity.FindLowComplexityIntervals(run + LongS + run, engine: DustEngine.Dustmasker));
            Assert.DoesNotThrow(() =>
                SequenceComplexity.FindLowComplexityIntervals(run + "s" + run, engine: DustEngine.Dustmasker));
        });
    }

    // :1085 ApplySdustMask soft mask: linker 2 joins [0,10) and [11,21) across the symbol at 10, so it lies inside the
    // soft-masked interval; the Kelvin sign must stay U+212A (old fold: 'k'), ASCII bases become lower case.
    [Test]
    public void MaskLowComplexity_SoftMask_KelvinSignIsNotLowerCasedToK()
    {
        string run = new('A', 10);
        string got = SequenceComplexity.MaskLowComplexity(run + Kelvin + run, linker: 2, softMask: true);
        string hash = SequenceComplexity.MaskLowComplexity(run + "#" + run, linker: 2, softMask: true);
        Assert.Multiple(() =>
        {
            Assert.That(hash, Is.EqualTo(new string('a', 10) + "#" + new string('a', 10)));
            Assert.That(got, Is.EqualTo(new string('a', 10) + Kelvin + new string('a', 10)));
        });
    }

    // :1767 CalculateLempelZivComplexity(string): LZ76 of S,ſ,S = 3 components (old fold "SSS": 2).
    [Test]
    public void LempelZiv_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateLempelZivComplexity("S" + LongS + "S"), Is.EqualTo(3));
            Assert.That(SequenceComplexity.CalculateLempelZivComplexity("S#S"), Is.EqualTo(3));
            Assert.That(SequenceComplexity.CalculateLempelZivComplexity("sSs"), Is.EqualTo(2), "ASCII case still folds");
        });
    }

    // :1794 CalculateNormalizedLempelZivComplexity(string): c = 3, b = 2, n = 3 -> 3 / (3 / log2 3) = log2 3.
    [Test]
    public void NormalizedLempelZiv_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateNormalizedLempelZivComplexity("S" + LongS + "S"), Is.EqualTo(Log2Of3).Within(1e-12));
            Assert.That(SequenceComplexity.CalculateNormalizedLempelZivComplexity("S#S"), Is.EqualTo(Log2Of3).Within(1e-12));
        });
    }

    // :1757 / :1785 DnaSequence overloads: DnaSequence admits only ACGT, so no non-ASCII input can reach them (passed before);
    // the ASCII fold must agree with the string overload.
    [Test]
    public void LempelZiv_DnaSequenceOverloads_AgreeWithStringOverload()
    {
        const string s = "acgtacgggttaacc";
        var dna = new DnaSequence(s);
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.CalculateLempelZivComplexity(dna), Is.EqualTo(SequenceComplexity.CalculateLempelZivComplexity(s)));
            Assert.That(SequenceComplexity.CalculateNormalizedLempelZivComplexity(dna),
                Is.EqualTo(SequenceComplexity.CalculateNormalizedLempelZivComplexity(s)));
        });
    }
}
