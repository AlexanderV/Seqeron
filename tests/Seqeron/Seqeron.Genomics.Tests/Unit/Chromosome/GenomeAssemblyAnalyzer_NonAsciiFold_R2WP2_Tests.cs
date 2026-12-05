// B10 R2-WP2 (A19-10, A19-11, F273/F274): AnchorExtension.cs Complement and Dnadiff.cs DnadiffComplement/IupacMask/CompareIupac/Load now share one
// ASCII-only IUPAC complement (SequenceCase.ToLowerAscii) and the dnadiff mask calls OverlapAlignment.IupacMask. The helpers are private
// literal ports (tigrinc.cc), so they are reached by reflection; behaviour for ASCII input is locked by the dnadiff / nucmer oracle tests.

using System.Reflection;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_NonAsciiFold_R2WP2_Tests
{
    private const char Kelvin = 'K';
    private const char LongS = 'ſ';
    private const BindingFlags Priv = BindingFlags.NonPublic | BindingFlags.Static;

    private static T Call<T>(string name, params object[] args)
        => (T)typeof(GenomeAssemblyAnalyzer).GetMethod(name, Priv)!.Invoke(null, args)!;

    // Shared complement: IUPAC pairs, default branch = ASCII lower-case only (dnadiff 'other', postnuc A-Z -> lower).
    [TestCase('A', 't')]
    [TestCase('g', 'c')]
    [TestCase('R', 'y')]
    [TestCase('K', 'm')]
    [TestCase('m', 'k')]
    [TestCase('B', 'v')]
    [TestCase('N', 'n')]
    [TestCase('*', '*')]
    [TestCase('x', 'x')]
    public void IupacComplementLower_AsciiTable(char input, char expected)
        => Assert.That(Call<char>("IupacComplementLower", input), Is.EqualTo(expected));

    // Old fold: ToLowerInvariant(U+212A) = 'k' -> complement 'm'; ToLowerInvariant stays 'ſ'. Both must pass through unchanged.
    [Test]
    public void IupacComplementLower_KelvinSignAndLongS_PassThrough()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Call<char>("IupacComplementLower", Kelvin), Is.EqualTo(Kelvin), "not 'm'");
            Assert.That(Call<char>("IupacComplementLower", LongS), Is.EqualTo(LongS), "not 's'");
        });
    }

    // AnchorExtension.cs:255 PostnucSeq.Complement (nested private type) goes through the same helper.
    [Test]
    public void PostnucComplement_KelvinSign_IsNotK()
    {
        var type = typeof(GenomeAssemblyAnalyzer).GetNestedType("PostnucSeq", BindingFlags.NonPublic)!;
        var complement = type.GetMethod("Complement", Priv)!;
        Assert.Multiple(() =>
        {
            Assert.That((char)complement.Invoke(null, new object[] { Kelvin })!, Is.EqualTo(Kelvin));
            Assert.That((char)complement.Invoke(null, new object[] { 'K' })!, Is.EqualTo('m'));
            Assert.That((char)complement.Invoke(null, new object[] { 'Q' })!, Is.EqualTo('q'), "A-Z other symbols are lower-cased");
        });
    }

    // Dnadiff.cs:517 Read_String: anything but an ASCII letter or '*' becomes 'x'; letters are lower-cased.
    [Test]
    public void DnadiffLoad_NonAsciiLetters_BecomeX()
    {
        var loaded = Call<char[]>("DnadiffLoad", "A" + Kelvin + LongS + "t*", false);
        Assert.That(new string(loaded, 1, 5), Is.EqualTo("axxt*"));
    }

    // Dnadiff.cs:534/545-546 tigrinc.cc CompareIUPAC: n/x wildcards, otherwise IUPAC sets intersect; 'ſ' vs 's' and the Kelvin sign vs 'k' do not.
    [Test]
    public void CompareIupac_NonAsciiLookAlikes_DoNotMatch()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Call<bool>("CompareIupac", 's', 'c'), Is.True);
            Assert.That(Call<bool>("CompareIupac", 'S', 'c'), Is.True);
            Assert.That(Call<bool>("CompareIupac", LongS, 'c'), Is.False, "old fold: 'ſ' -> 's' -> {C,G} ∩ {C}");
            Assert.That(Call<bool>("CompareIupac", Kelvin, 'g'), Is.False, "old fold: K -> 'k' -> {G,T} ∩ {G}");
            Assert.That(Call<bool>("CompareIupac", 'n', 'a'), Is.True);
            Assert.That(Call<bool>("CompareIupac", 'a', 't'), Is.False);
        });
    }

    // The literal tigrinc.cc table has neither n nor u (OverlapAlignment.IupacMask has N = 15, U = T): the wrapper keeps them 0.
    [Test]
    public void DnadiffIupacMask_SharedTable_KeepsLiteralNAndUZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Call<int>("IupacMask", 'r'), Is.EqualTo(5));
            Assert.That(Call<int>("IupacMask", 'v'), Is.EqualTo(7));
            Assert.That(Call<int>("IupacMask", 'n'), Is.EqualTo(0));
            Assert.That(Call<int>("IupacMask", 'u'), Is.EqualTo(0));
            Assert.That(Call<bool>("CompareIupac", 'u', 't'), Is.False);
        });
    }
}
