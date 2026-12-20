// R16-WP1 (D1): the private reverse-complement / complement helpers of the assembler code (SpadesPathExtendPaths x2, BayesHammer,
// Spades Comp, IdbaCorrect Complement, VelvetGraph Complement, VelvetAlignmentReader) are one Core helper,
// SequenceExtensions.ComplementAcgt / ReverseComplementAcgt, with the non-ACGT rule as a parameter. The tests keep the
// code of the removed helpers verbatim and compare cell by cell (every char below U+0200 plus the documented non-ASCII
// fold cases: U+017F long s, U+212A Kelvin sign, which must NOT be treated as S / K / A / C / G / T).

using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceExtensions_ReverseComplementAcgt_R16WP1_Tests
{
    // ---- removed code, verbatim -------------------------------------------------------------------------------
    private static string LegacyN(string s)   // SpadesPathExtendPaths.ReverseComplement / Rc, BayesHammer.HammerRevComp
    {
        var c = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
            c[s.Length - 1 - i] = s[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' };
        return new string(c);
    }

    private static char LegacySpadesComp(char c) => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' };

    private static char LegacyIdbaComplement(char c) => c is 'A' or 'C' or 'G' or 'T' ? SequenceExtensions.GetComplementBase(c) : 'A';

    private static char LegacyVelvetComplement(char c) => c is 'A' or 'C' or 'G' or 'T' ? SequenceExtensions.GetComplementBase(c) : c;

    private static string LegacyVelvetAlignmentC(string s)   // VelvetAlignmentReader.ReverseComplementC
    {
        var chars = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            chars[i] = s[s.Length - 1 - i] switch
            {
                'A' or 'a' => 'T',
                'C' or 'c' => 'G',
                'G' or 'g' => 'C',
                'T' or 't' => 'A',
                _ => 'A',
            };
        }
        return new string(chars);
    }

    private static IEnumerable<char> AllChars() =>
        Enumerable.Range(0, 0x200).Select(i => (char)i).Concat(new[] { 'K', 'Ａ', 'ı', 'ſ', '￿' });

    [Test]
    public void ComplementAcgt_NonAcgtToA_EqualsSpadesAndIdbaHelpers_OnEveryChar()
    {
        foreach (char c in AllChars())
        {
            Assert.That(SequenceExtensions.ComplementAcgt(c, 'A'), Is.EqualTo(LegacySpadesComp(c)), $"Spades Comp U+{(int)c:X4}");
            Assert.That(SequenceExtensions.ComplementAcgt(c, 'A'), Is.EqualTo(LegacyIdbaComplement(c)), $"Idba Complement U+{(int)c:X4}");
        }
    }

    [Test]
    public void ComplementAcgt_PassThrough_EqualsVelvetGraphComplement_OnEveryChar()
    {
        foreach (char c in AllChars())
            Assert.That(SequenceExtensions.ComplementAcgt(c), Is.EqualTo(LegacyVelvetComplement(c)), $"U+{(int)c:X4}");
    }

    [Test]
    public void ReverseComplementAcgt_NonAcgtToN_EqualsPathExtendAndHammerHelpers()
    {
        var rng = new Random(20261216);
        string alphabet = "ACGTacgtNnRYKMSWBDHVU-*.ſKÀ";
        for (int trial = 0; trial < 500; trial++)
        {
            int len = rng.Next(0, 80);
            string s = new string(Enumerable.Range(0, len).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            Assert.That(SequenceExtensions.ReverseComplementAcgt(s, 'N'), Is.EqualTo(LegacyN(s)), s);
        }
        Assert.That(SequenceExtensions.ReverseComplementAcgt("ACGTN", 'N'), Is.EqualTo("NACGT"));
        Assert.That(SequenceExtensions.ReverseComplementAcgt("", 'N'), Is.EqualTo(""));
    }

    [Test]
    public void ReverseComplementAcgt_FoldCaseNonAcgtToA_EqualsVelvetAlignmentReaderHelper()
    {
        var rng = new Random(7);
        string alphabet = "ACGTacgtNnRYKMSWBDHVU-*.ſKÀ";
        for (int trial = 0; trial < 500; trial++)
        {
            int len = rng.Next(0, 80);
            string s = new string(Enumerable.Range(0, len).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            Assert.That(SequenceExtensions.ReverseComplementAcgt(s, 'A', foldCase: true), Is.EqualTo(LegacyVelvetAlignmentC(s)), s);
        }
    }

    [Test]
    public void ComplementAcgt_NonAsciiFold_LongSAndKelvinAreNeverACgtLetters()
    {
        // foldCase uses the ASCII-only fold: U+017F must not become 'S' (not an ACGT letter anyway) and U+212A not 'K'; a lower-case
        // ASCII acgt still folds. Under an invariant-culture fold the Kelvin sign would lower-case to 'k', never to a/c/g/t, so the
        // observable contract is "non-ACGT stays non-ACGT".
        Assert.That(SequenceExtensions.ComplementAcgt('ſ', 'N', foldCase: true), Is.EqualTo('N'));
        Assert.That(SequenceExtensions.ComplementAcgt('K', 'N', foldCase: true), Is.EqualTo('N'));
        Assert.That(SequenceExtensions.ComplementAcgt('a', 'N', foldCase: true), Is.EqualTo('T'));
        Assert.That(SequenceExtensions.ComplementAcgt('a', 'N', foldCase: false), Is.EqualTo('N'));
    }
}
