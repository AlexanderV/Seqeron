namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, row R14: the seven edge cases of DEFINITIONS.md section 6 against the product, each named as in the S3.1 tests (the ones that belong to matching statistics and to collections, <c>ms[i] = 0</c> and the separator
/// in a pattern, are checked here in the form that the strand layer has: a length of zero is never a match, and the separator <c>#</c> has no complement in either alphabet).
/// </summary>
[TestFixture]
public class StrandEdgeCaseTests
{
    [Test]
    public void EdgeCase_TheEmptyQuery_GivesNoMatches_AndTheEmptyPatternGivesNHitsPerStrand()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("CAGAGA");
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            Assert.That(tree.FindMaximalExactMatches(string.Empty, 1, mode, StrandAlphabet.Dna), Is.Empty);
            Assert.That(tree.FindMaximalUniqueMatches(string.Empty, 1, mode, StrandAlphabet.Dna), Is.Empty);
        }

        Assert.That(tree.LongCount(string.Empty, StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(12));
    }

    [Test]
    public void EdgeCase_AQueryLongerThanTheText_IsAllowed()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("AC");
        var matches = tree.FindMaximalExactMatches("ACACACAC", 2, StrandMode.Forward, StrandAlphabet.Dna);
        Assert.That(matches, Has.Count.EqualTo(4));
        Assert.That(matches.All(m => m.Length == 2 && m.TextStart == 0), Is.True);
        Assert.That(tree.LongCount("ACACACAC", StrandMode.Both, StrandAlphabet.Dna), Is.Zero, "a pattern longer than the text is absent");
    }

    [Test]
    public void EdgeCase_ALengthOfZero_IsNeverAMatch()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTACGT");
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            var matches = tree.FindMaximalExactMatches("NNNNACNNN", 1, mode, StrandAlphabet.Dna);
            Assert.That(matches.All(m => m.Length >= 1), Is.True, "no match has the length 0");
        }

        Assert.That(tree.FindMaximalExactMatches("NNNN", 1, StrandMode.Both, StrandAlphabet.Dna), Is.Empty, "N is an ordinary letter that this text does not hold");
        Assert.That(tree.Exists("TTTT", StrandMode.Forward, StrandAlphabet.Dna), Is.False);
        Assert.That(tree.Locate("TTTT", StrandMode.Both, StrandAlphabet.Dna, 0, new StrandHit[4]), Is.Zero);
    }

    [Test]
    public void EdgeCase_ALetterWithoutAComplement_IsRefusedByName()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGT");
        var ex = Assert.Throws<ArgumentException>(() => tree.LongCount("ACXT", StrandMode.Both, StrandAlphabet.Dna));
        Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 2"));
        Assert.That(tree.LongCount("ACXT", StrandMode.Forward, StrandAlphabet.Dna), Is.Zero, "Forward needs no complement");
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.Complement('a'));
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.Complement('U'));
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Rna.Complement('T'));
    }

    [Test]
    public void EdgeCase_TheSeparatorInAPattern_IsRefusedByName_OnTheStrandsThatNeedTheComplement()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("AC#GT");
        Assert.That(tree.LongCount("C#G", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1), "searched as it is");
        foreach (StrandAlphabet alphabet in new[] { StrandAlphabet.Dna, StrandAlphabet.Rna })
        {
            var ex = Assert.Throws<ArgumentException>(() => tree.LongCount("C#G", StrandMode.Both, alphabet));
            Assert.That(ex!.Message, Does.Contain("'#'").And.Contain("U+0023").And.Contain("index 1"));
        }
    }

    [Test]
    public void EdgeCase_APalindrome_IsCountedTwice()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("GAATTCAGAATTC");
        var hits = new StrandHit[8];
        int n = tree.Locate("GAATTC", StrandMode.Both, StrandAlphabet.Dna, 0, hits);
        Assert.That(n, Is.EqualTo(4));
        Assert.That(tree.LongCount("GAATTC", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(tree.LongCount("GAATTC", StrandMode.Reverse, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(tree.LongCount("GAATTC", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(4));
        Assert.That(hits.Take(n).Select(h => h.TextStart).Order(), Is.EqualTo(new long[] { 0, 0, 7, 7 }), "every occurrence is a forward hit and a reverse hit at the same text interval");
    }

    [Test]
    public void EdgeCase_NAndIupacLetters_AreOrdinaryLetters()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACNGT");
        Assert.That(tree.LongCount("N", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        Assert.That(tree.LongCount("N", StrandMode.Reverse, StrandAlphabet.Dna), Is.EqualTo(1), "N is its own complement");
        using EsaSuffixTree ag = StrandSupport.Memory("AG");
        Assert.That(ag.LongCount("R", StrandMode.Both, StrandAlphabet.Dna), Is.Zero, "R is not a wildcard for A or G");
        Assert.That(StrandAlphabet.Dna.Complement('R'), Is.EqualTo('Y'));
        Assert.That(StrandAlphabet.Dna.Complement('N'), Is.EqualTo('N'));
    }
}
