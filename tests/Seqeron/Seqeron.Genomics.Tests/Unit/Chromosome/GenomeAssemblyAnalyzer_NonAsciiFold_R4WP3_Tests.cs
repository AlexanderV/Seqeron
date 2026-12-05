// B10 R4-WP3 (A21-17, F491): Dnadiff IupacComplementLower now delegates to the canonical SequenceExtensions.GetComplementBase plus an ASCII
// lower-case fold ('u' stays 'u', non-IUPAC symbols unchanged). The helper is a private tigrinc.cc port, reached by reflection; the
// dnadiff / nucmer oracle tests lock the behaviour for ASCII input. Exhaustive equality against the previous literal switch.

using System.Reflection;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_NonAsciiFold_R4WP3_Tests
{
    private static readonly MethodInfo Method = typeof(GenomeAssemblyAnalyzer)
        .GetMethod("IupacComplementLower", BindingFlags.NonPublic | BindingFlags.Static)!;

    private static char Complement(char c) => (char)Method.Invoke(null, [c])!;

    // The pre-R4-WP3 literal switch (tigrinc.cc), kept here as the oracle.
    private static char Literal(char c) => (c is >= 'A' and <= 'Z' ? (char)(c + 32) : c) switch
    {
        'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', 'r' => 'y', 'y' => 'r', 's' => 's', 'w' => 'w',
        'm' => 'k', 'k' => 'm', 'b' => 'v', 'd' => 'h', 'h' => 'd', 'v' => 'b',
        var other => other,
    };

    [Test]
    public void IupacComplementLower_AllBmpCharacters_EqualTheLiteralTigrincTable()
    {
        for (int i = 0; i <= char.MaxValue; i++)
            Assert.That(Complement((char)i), Is.EqualTo(Literal((char)i)), $"U+{i:X4}");
    }

    [Test]
    public void IupacComplementLower_UStaysU_NStaysN_NonAsciiUnchanged()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Complement('u'), Is.EqualTo('u'));
            Assert.That(Complement('U'), Is.EqualTo('u'));
            Assert.That(Complement('N'), Is.EqualTo('n'));
            Assert.That(Complement('*'), Is.EqualTo('*'));
            Assert.That(Complement('K'), Is.EqualTo('K'), "Kelvin sign is not k");
            Assert.That(Complement('ſ'), Is.EqualTo('ſ'), "long s is not s");
        });
    }
}
