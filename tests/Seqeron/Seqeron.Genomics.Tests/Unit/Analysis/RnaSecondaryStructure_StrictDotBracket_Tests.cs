using NUnit.Framework;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// Strict dot-bracket parsing (R12). Oracle: ViennaRNA 2.7.2 <c>RNA.ptable(s)</c> (vrna_ptable_from_string) returns
/// None for '())', '(]', '((' and 'A(a' and a pair table for '(())', '([)]'-free balanced input, '..'.
/// </summary>
[TestFixture]
public class RnaSecondaryStructure_StrictDotBracket_Tests
{
    [TestCase("())")]
    [TestCase("(]")]
    [TestCase("((")]
    [TestCase("A(a")]
    [TestCase(")(")]
    public void TryParseDotBracket_Unbalanced_ReturnsFalseAndNoPairs(string db)
    {
        Assert.Multiple(() =>
        {
            Assert.That(TryParseDotBracket(db, out var pairs), Is.False);
            Assert.That(pairs, Is.Empty);
            Assert.That(ValidateDotBracket(db), Is.False);
            Assert.Throws<ArgumentException>(() => ParseDotBracketStrict(db));
        });
    }

    [TestCase("(())", new[] { 1, 2, 0, 3 })]
    public void TryParseDotBracket_Balanced_EqualsParseDotBracket(string db, int[] _)
    {
        Assert.Multiple(() =>
        {
            Assert.That(TryParseDotBracket(db, out var pairs), Is.True);
            Assert.That(pairs, Is.EqualTo(ParseDotBracket(db)));
            Assert.That(pairs, Is.EqualTo(new[] { (1, 2), (0, 3) }));
            Assert.That(ParseDotBracketStrict(db), Is.EqualTo(pairs));
        });
    }

    [Test]
    public void TryParseDotBracket_Pseudoknot_And_NullEmpty()
    {
        Assert.Multiple(() =>
        {
            Assert.That(TryParseDotBracket("(([))]", out var pk), Is.True);
            Assert.That(pk, Is.EquivalentTo(new[] { (1, 3), (0, 4), (2, 5) }));
            Assert.That(TryParseDotBracket(null, out var n), Is.True);
            Assert.That(n, Is.Empty);
            Assert.That(TryParseDotBracket("", out var e), Is.True);
            Assert.That(e, Is.Empty);
        });
    }

    [Test]
    public void ParseDotBracket_BestEffort_StillSkipsUnmatched()
        => Assert.That(ParseDotBracket("())"), Is.EqualTo(new[] { (0, 1) }));
}
