// MRNA-LINKER-001 / MRNA-SIGNAL-001 — independent checker (U8) break tests: inputs outside the TestSpec.
// Research-grade, alpha, not for clinical or diagnostic use.
// Source of expectation: Evidence Assumption 4 (standard-20 upper-case ASCII alphabet only; Unicode letters are not amino acids).
using Seqeron.Genomics.MolTools;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaConstruct_U8Break_Tests
{
    // U+017F LATIN SMALL LETTER LONG S upper-cases to 'S' and U+0131 DOTLESS I to 'I' under invariant casing;
    // neither is one of the 20 standard one-letter codes (Evidence Assumption 4), so both must be rejected.
    [TestCase("\u017F")]
    [TestCase("\u0131")]
    [TestCase("K\u212A")]
    public void Join_NonAsciiLookalikeLetters_Rejected(string bad)
    {
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL" + bad, "ALADGVQKV" }, new[] { "HH" }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "epitope");
        Assert.That(() => MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL", "ALADGVQKV" }, new[] { "H" + bad }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "linker");
        Assert.That(() => MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HH", "ALA" + bad, 9),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "kmers");
        Assert.That(() => MrnaSignal.Insert("NLV" + bad, MrnaSignal.Tpa),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "signal payload");
    }

    // Find must not match a non-ASCII look-alike of a catalogue entry.
    [Test]
    public void Find_NonAsciiLookalike_ReturnsNull()
    {
        Assert.That(MrnaLinkerLibrary.Find("\u017F\u017FL"), Is.Null, "long-s is not S");
    }
}
