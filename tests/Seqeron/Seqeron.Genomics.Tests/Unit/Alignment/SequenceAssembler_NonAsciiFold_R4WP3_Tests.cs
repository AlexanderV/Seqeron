// B10 R4-WP3 (A21-19, F492): the remaining char.ToUpperInvariant / ToLowerInvariant sites on sequence characters were replaced by the
// ASCII-only SequenceCase.ToUpperAscii / ToLowerAscii (new additive string overload ToLowerAscii(string)). U+017F 'ſ' upper-cases to 'S'
// and U+212A KELVIN SIGN lower-cases to 'k' under the invariant culture; they are unknown residues, never S or K. One test per site
// (AdapterTrimming adapter sequence + Lowercase action, BlastProteinExtension.Codes, BlastUngappedKarlin.Compute, BlastCompositionAdjustment.FromLabel,
// EmbossSubstitutionMatrices.Parse, Plan7ProfileHmm residue lookup). Also the Gcd helper (BCL BigInteger.GreatestCommonDivisor).

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_NonAsciiFold_R4WP3_Tests
{
    private const char LongS = '\u017F';
    private const char Kelvin = '\u212A';

    [Test]
    public void SequenceCase_ToLowerAsciiString_FoldsAsciiOnly()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceCase.ToLowerAscii("ACGTK"), Is.EqualTo("acgtk"));
            Assert.That(SequenceCase.ToLowerAscii("AC" + Kelvin + "T"), Is.EqualTo("ac" + Kelvin + "t"), "Kelvin sign is not folded to k");
            Assert.Throws<ArgumentNullException>(() => SequenceCase.ToLowerAscii((string)null!));
        });
    }

    // SequenceAssembler.AdapterTrimming.cs CompiledAdapter: adapter sequence upper-casing -- 'ſ' used to become the IUPAC symbol S.
    [Test]
    public void AdapterSequence_LongS_IsNotIupacS()
    {
        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => TrimAdapters(["ACGTACGT"], [new AdapterSpec("ACGTs", AdapterType.Back)]), "control: ASCII s is IUPAC S");
            Assert.Throws<ArgumentException>(() => TrimAdapters(["ACGTACGT"], [new AdapterSpec("ACGT" + LongS, AdapterType.Back)]),
                "old fold: 'ſ' -> 'S' accepted as an IUPAC symbol");
            Assert.Throws<ArgumentException>(() => TrimAdapters(["ACGTACGT"], [new AdapterSpec("ACGT" + Kelvin, AdapterType.Back)]),
                "Kelvin sign is not IUPAC K");
        });
    }

    // AdapterAction.Lowercase (cutadapt --action=lowercase): the read is ASCII-upper-cased, the adapter region ASCII-lower-cased.
    [Test]
    public void LowercaseAction_AsciiOnly()
    {
        var r = TrimAdapters(["acgtgattcc"], [new AdapterSpec("ATTCC", AdapterType.Back)], errorRate: 0, adapterWildcards: false,
            action: AdapterAction.Lowercase)[0];
        Assert.That(r.Sequence, Is.EqualTo("ACGTGattcc"));
    }

    // BlastProteinExtension.Codes:144 -- 'ſ' is not S (code of S), it is the unknown residue X (NCBIstdaa 21).
    [Test]
    public void BlastProteinExtension_Codes_LongS_IsUnknown()
    {
        var s = BlastProteinExtension.Codes("s");
        var ls = BlastProteinExtension.Codes(LongS.ToString());
        Assert.Multiple(() =>
        {
            Assert.That(s[0], Is.Not.EqualTo(21));
            Assert.That(ls[0], Is.EqualTo(21), "old fold: 'ſ' -> 'S'");
        });
    }

    // BlastUngappedKarlin.Compute:53 -- a query of 'ſ' residues has no standard residue: Standard parameters; 's' residues are counted.
    [Test]
    public void BlastUngappedKarlin_Compute_LongSIsNotCounted()
    {
        var query = "ACDEFGHIKLMNPQRTVWY";
        var withS = BlastUngappedKarlin.Compute(query + "SSSSSSSSSS");
        var withLongS = BlastUngappedKarlin.Compute(query + new string(LongS, 10));
        var withX = BlastUngappedKarlin.Compute(query + "XXXXXXXXXX");
        Assert.Multiple(() =>
        {
            Assert.That(withLongS.Lambda, Is.EqualTo(withX.Lambda), "'ſ' is ambiguous like X");
            Assert.That(withLongS.Lambda, Is.Not.EqualTo(withS.Lambda));
        });
    }

    // BlastCompositionAdjustment.FromLabel:103 -- unknown letters map to X.
    [Test]
    public void BlastComposition_FromLabel_LongS_IsX()
    {
        Assert.Multiple(() =>
        {
            Assert.That(BlastCompositionAdjustment.FromLabel('s'), Is.EqualTo(BlastCompositionAdjustment.FromLabel('S')));
            Assert.That(BlastCompositionAdjustment.FromLabel(LongS), Is.EqualTo(BlastCompositionAdjustment.FromLabel('X')));
        });
    }

    // EmbossSubstitutionMatrices.Parse:94,100,110 -- a label 'ſ' is its own symbol (not an alias of S) and a lookup of 'ſ' misses the S label.
    [Test]
    public void EmbossMatrix_Parse_LongS_IsNotS()
    {
        var f = EmbossSubstitutionMatrices.Parse("A S\nA 5 -4\nS -4 5\n");
        Assert.Multiple(() =>
        {
            Assert.That(f('s', 'S'), Is.EqualTo(5));
            Assert.That(f(LongS, 'S'), Is.EqualTo(-4), "outside the matrix: minimum; old fold: 'ſ' -> 'S' = 5");
            Assert.That(f('S', LongS), Is.EqualTo(-4));
        });
        // a matrix whose label is the non-ASCII look-alike no longer collides with S (old: duplicate key overwritten)
        var g = EmbossSubstitutionMatrices.Parse("S " + LongS + "\nS 5 -4\n" + LongS + " -4 5\n");
        Assert.That(g('S', LongS), Is.EqualTo(-4));
    }

    // Plan7ProfileHmm.ResidueOf:1748 -- 'ſ' is not an amino-acid letter: scores like a non-letter, unlike S.
    [Test]
    public void Plan7_ResidueLookup_LongS_IsNotS()
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        using var stream = asm.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        using var reader = new StreamReader(stream);
        var hmm = Plan7ProfileHmm.Parse(reader.ReadToEnd());
        double s = hmm.HmmSearchBitScore("GSSSGSSSS");
        double longS = hmm.HmmSearchBitScore("GSSSG" + LongS + "SSS");
        double digit = hmm.HmmSearchBitScore("GSSSG1SSS");
        Assert.Multiple(() =>
        {
            Assert.That(longS, Is.EqualTo(digit), "'ſ' is an unknown residue");
            Assert.That(longS, Is.Not.EqualTo(s));
        });
    }

    [TestCase(12, 18, 6)]
    [TestCase(-12, 18, 6)]
    [TestCase(0, 5, 5)]
    [TestCase(7, 0, 7)]
    [TestCase(0, 0, 0)]
    [TestCase(17, 5, 1)]
    public void Gcd_MatchesDefinition(int a, int b, int expected)
        => Assert.That(BlastUngappedKarlin.Gcd(a, b), Is.EqualTo(expected));
}
