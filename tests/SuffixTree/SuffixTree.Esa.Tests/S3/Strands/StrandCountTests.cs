using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1 and the conventions (ADR-006 section 15.1, DEFINITIONS.md sections 3 and 6): <see cref="StrandSearch.LongCount"/> and <see cref="StrandSearch.Exists"/> of a pattern on <c>Forward</c>, <c>Reverse</c> and
/// <c>Both</c> against the S3.1 oracle on the generated strand cases (6,000 per alphabet in the default stage; the 10^5 are the Exhaustive category), in memory and over an opened container; the identity
/// count(Both) = count(p) + count(rc p); palindromes counted twice; the refusal of a letter without a complement before any hit; the empty pattern; N and the IUPAC letters as ordinary letters.
/// </summary>
[TestFixture]
public class StrandCountTests
{
    internal static readonly OracleStrandMode[] Modes = [OracleStrandMode.Forward, OracleStrandMode.Reverse, OracleStrandMode.Both];

    internal static (Tally Memory, Tally Container) RunCases(bool rna, ulong seed, int count, int stride, string stage, string definition, Action<Tally, StrandCase, EsaSuffixTree, OracleStrandMode, string> check)
    {
        var memory = new Tally();
        var container = new Tally();
        foreach (StrandCase c in StrandSupport.Cases(rna, seed, count))
        {
            using (EsaSuffixTree tree = StrandSupport.Memory(c.Text))
            {
                foreach (OracleStrandMode mode in Modes) check(memory, c, tree, mode, "memory");
            }

            if (c.Index % stride != 0) continue;
            using EsaSuffixTree? file = StrandSupport.Container(c.Text);
            if (file is null) continue;
            foreach (OracleStrandMode mode in Modes) check(container, c, file, mode, "container");
        }

        string alphabet = rna ? "Rna" : "Dna";
        StrandSupport.Report(definition, stage, alphabet, "memory", memory);
        StrandSupport.Report(definition, stage, alphabet, "container", container);
        return (memory, container);
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Count_EqualsOracle_OnStrandCases_DnaAndRna(bool rna)
    {
        (Tally memory, Tally container) = RunCases(rna, S3Seeds.Default, S3Cases.DefaultCases, StrandSupport.ContainerStride, "default", "count-exists", StrandSupport.CheckCount);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(3L * S3Cases.DefaultCases));
        Assert.That(container.Cases, Is.GreaterThan(0), "a subset of the cases also runs over an opened container");
    }

    [Test]
    public void CountBoth_IsCountPlusCountOfReverseComplement()
    {
        var tally = new Tally();
        foreach (bool rna in new[] { false, true })
        {
            StrandAlphabet alphabet = rna ? StrandAlphabet.Rna : StrandAlphabet.Dna;
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, 1500))
            {
                if (StrandSupport.FirstRefused(c.Alphabet, c.Pattern) >= 0) continue;
                using EsaSuffixTree tree = StrandSupport.Memory(c.Text);
                string rc = alphabet.ReverseComplement(c.Pattern);
                long forward = tree.LongCount(c.Pattern, StrandMode.Forward, alphabet);
                long reverse = tree.LongCount(c.Pattern, StrandMode.Reverse, alphabet);
                long both = tree.LongCount(c.Pattern, StrandMode.Both, alphabet);
                tally.Count(1, 1, 4);
                if (both != forward + tree.LongCount(rc, StrandMode.Forward, alphabet)) tally.Differ($"{c}: count(Both) {both} against count(p) + count(rc p)");
                if (both != forward + reverse) tally.Differ($"{c}: count(Both) {both} against Forward {forward} + Reverse {reverse}");
                if (reverse != tree.LongCount(rc, StrandMode.Forward, alphabet)) tally.Differ($"{c}: count(Reverse) {reverse} against the forward count of rc(p)");
            }
        }

        StrandSupport.Report("count-both-identity", "default", "Dna+Rna", "memory", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(2000));
    }

    [Test]
    public void Palindromes_AreCountedTwice()
    {
        const string text = "GAATTCAGAATTC", pattern = "GAATTC";
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        Assert.That(tree.LongCount(pattern, StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(tree.LongCount(pattern, StrandMode.Reverse, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(tree.LongCount(pattern, StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(4));
        using EsaSuffixTree rna = StrandSupport.Memory("GAAUUCAGAAUUC");
        Assert.That(rna.LongCount("GAAUUC", StrandMode.Both, StrandAlphabet.Rna), Is.EqualTo(4));
        // a pattern with a self-complementary middle letter: W, S and N are their own complements
        using EsaSuffixTree middle = StrandSupport.Memory("CAWTGCAWTG");
        Assert.That(middle.LongCount("CAWTG", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(4), "CAWTG is its own reverse complement (W pairs with itself)");
        // the generated palindromes: every occurrence counted once per strand
        var tally = new Tally();
        foreach (bool isRna in new[] { false, true })
        {
            foreach (StrandCase c in StrandSupport.Cases(isRna, S3Seeds.Default, 3000))
            {
                StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
                if (c.Pattern.Length == 0 || StrandSupport.FirstRefused(c.Alphabet, c.Pattern) >= 0 || alphabet.ReverseComplement(c.Pattern) != c.Pattern) continue;
                using EsaSuffixTree t = StrandSupport.Memory(c.Text);
                long forward = t.LongCount(c.Pattern, StrandMode.Forward, alphabet);
                tally.Count(1, 1, 2);
                if (t.LongCount(c.Pattern, StrandMode.Both, alphabet) != 2 * forward) tally.Differ($"{c}: the palindrome is not counted twice");
                if (t.LongCount(c.Pattern, StrandMode.Reverse, alphabet) != forward) tally.Differ($"{c}: a palindrome has as many reverse hits as forward hits");
            }
        }

        StrandSupport.Report("palindromes-twice", "default", "Dna+Rna", "memory", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(500), "the stream holds palindromic patterns");
    }

    [Test]
    public void TheEmptyPattern_FollowsTheLibrary_NHitsPerStrand_AndIsNotRefused()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTAC");
        foreach (StrandAlphabet alphabet in new[] { StrandAlphabet.Dna, StrandAlphabet.Rna })
        {
            Assert.That(tree.LongCount(string.Empty, StrandMode.Forward, alphabet), Is.EqualTo(6));
            Assert.That(tree.LongCount(string.Empty, StrandMode.Reverse, alphabet), Is.EqualTo(6));
            Assert.That(tree.LongCount(string.Empty, StrandMode.Both, alphabet), Is.EqualTo(12));
            Assert.That(tree.Exists(string.Empty, StrandMode.Both, alphabet), Is.True);
        }

        Assert.That(tree.LongCount(string.Empty, StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(tree.LongCount(string.Empty)), "the library's LongCount of the empty pattern is n");
        using EsaSuffixTree empty = StrandSupport.Memory(string.Empty);
        Assert.That(empty.LongCount(string.Empty, StrandMode.Both, StrandAlphabet.Dna), Is.Zero);
        Assert.That(empty.Exists(string.Empty, StrandMode.Both, StrandAlphabet.Dna), Is.False, "no hit: Exists is at least one hit, where TryFind of the empty pattern is true");
        Assert.That(empty.LongCount("A", StrandMode.Both, StrandAlphabet.Dna), Is.Zero);
    }

    [Test]
    public void NAndTheIupacLetters_AreOrdinaryLetters()
    {
        var dna = StrandAlphabet.Dna;
        using EsaSuffixTree withN = StrandSupport.Memory("ACNGT");
        Assert.That(withN.LongCount("N", StrandMode.Forward, dna), Is.EqualTo(1));
        Assert.That(withN.LongCount("N", StrandMode.Both, dna), Is.EqualTo(2), "N is self-complementary: one forward hit, one reverse hit");
        Assert.That(withN.LongCount("A", StrandMode.Both, dna), Is.EqualTo(2), "A on the forward strand, and T (its complement) at the end of the text");
        using EsaSuffixTree ag = StrandSupport.Memory("AG");
        Assert.That(ag.LongCount("R", StrandMode.Both, dna), Is.Zero, "R is not a wildcard for A or G");
        Assert.That(ag.LongCount("A", StrandMode.Forward, dna), Is.EqualTo(1));
        using EsaSuffixTree ary = StrandSupport.Memory("ARY");
        Assert.That(ary.LongCount("R", StrandMode.Both, dna), Is.EqualTo(2), "R forward at 1, and Y (its complement) at 2");
        Assert.That(ary.LongCount("Y", StrandMode.Reverse, dna), Is.EqualTo(1));
    }

    [Test]
    public void NothingIsCaseFolded_AndALetterWithoutAComplement_IsRefusedBeforeAnyHit()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTacgtXX");
        // Forward does not need the complement: the pattern is searched as it is
        Assert.That(tree.LongCount("acgt", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        Assert.That(tree.LongCount("X", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(tree.Exists("a", StrandMode.Forward, StrandAlphabet.Dna), Is.True);
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            // the pattern occurs on the forward strand, and is still refused: the refusal comes before any hit
            var ex = Assert.Throws<ArgumentException>(() => tree.LongCount("acgt", mode, StrandAlphabet.Dna));
            Assert.That(ex!.Message, Does.Contain("'a'").And.Contain("U+0061").And.Contain("index 0"));
            Assert.Throws<ArgumentException>(() => tree.Exists("AXA", mode, StrandAlphabet.Dna));
            Assert.Throws<ArgumentException>(() => tree.Locate("AC#", mode, StrandAlphabet.Dna, 0, new StrandHit[2]));
        }

        using EsaSuffixTree rna = StrandSupport.Memory("ACGUACGU");
        Assert.Throws<ArgumentException>(() => rna.LongCount("ACGT", StrandMode.Both, StrandAlphabet.Rna), "T has no complement in Rna");
        Assert.That(rna.LongCount("ACGU", StrandMode.Both, StrandAlphabet.Rna), Is.EqualTo(4), "ACGU is its own reverse complement");
        Assert.Throws<ArgumentException>(() => rna.LongCount("ACGU", StrandMode.Both, StrandAlphabet.Dna), "U has no complement in Dna");
    }

    [Test]
    public void ACodeUnitThatIsNotInTheText_MakesThePatternAbsent_InMemoryAndOverAContainer()
    {
        const string text = "ACGTACGTACGT";
        StrandAlphabet custom = StrandAlphabet.Create(new Dictionary<char, char> { ['A'] = 'T', ['T'] = 'A', ['C'] = 'G', ['G'] = 'C', ['\u0100'] = '\u0101', ['\u0101'] = '\u0100' });
        using EsaSuffixTree memory = StrandSupport.Memory(text);
        using EsaSuffixTree? file = StrandSupport.Container(text);
        Assert.That(file, Is.Not.Null);
        foreach (EsaSuffixTree tree in new[] { memory, file! })
        {
            Assert.That(tree.LongCount("AC\u0100", StrandMode.Forward, custom), Is.Zero);
            Assert.That(tree.LongCount("AC\u0100", StrandMode.Both, custom), Is.Zero, "the code unit and its complement are both absent");
            Assert.That(tree.LongCount("\u00FF", StrandMode.Forward, StrandAlphabet.Dna), Is.Zero);
            Assert.That(tree.Exists("\u0100", StrandMode.Both, custom), Is.False);
            Assert.That(tree.Locate("\u0100", StrandMode.Both, custom, 0, new StrandHit[3]), Is.Zero);
            Assert.That(tree.LongCount("\uFFFF", StrandMode.Forward, StrandAlphabet.Dna), Is.Zero);
        }
    }

    [Test]
    public void APatternLongerThanTheStackBuffer_IsComplementedThroughThePool_AndCounted()
    {
        // 700 letters: above the 256-letter stack buffer, so the pooled array is used for the reverse complement
        string unit = "ACGGTTCAGT";
        string text = string.Concat(Enumerable.Repeat(unit, 80));
        string pattern = string.Concat(Enumerable.Repeat(unit, 70));
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        string rc = StrandAlphabet.Dna.ReverseComplement(pattern);
        Assert.That(tree.LongCount(pattern, StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(11));
        Assert.That(tree.LongCount(pattern, StrandMode.Reverse, StrandAlphabet.Dna), Is.EqualTo(tree.LongCount(rc, StrandMode.Forward, StrandAlphabet.Dna)));
        Assert.That(tree.LongCount(pattern, StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(11 + tree.LongCount(rc, StrandMode.Forward, StrandAlphabet.Dna)));
        foreach (int length in new[] { 255, 256, 257, 300, 513 })
        {
            string p = text[..length];
            long expected = tree.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna) + tree.LongCount(StrandAlphabet.Dna.ReverseComplement(p), StrandMode.Forward, StrandAlphabet.Dna);
            Assert.That(tree.LongCount(p, StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(expected), $"length {length}");
        }
    }

    [Test]
    public void APatternOfTwoMillionLetters_IsComplementedThroughThePool_NotOnTheStack()
    {
        string text = new('A', 2_000_100);
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        string pattern = new('A', 2_000_000);
        Assert.That(tree.LongCount(pattern, StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(101));
        Assert.That(tree.LongCount(pattern, StrandMode.Reverse, StrandAlphabet.Dna), Is.Zero, "the reverse complement is T x 2,000,000, which the text does not hold");
        Assert.That(tree.LongCount(pattern, StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(101));
        Assert.That(tree.Exists(pattern, StrandMode.Both, StrandAlphabet.Dna), Is.True);
        Assert.That(tree.Locate(pattern, StrandMode.Both, StrandAlphabet.Dna, 100, new StrandHit[5]), Is.EqualTo(1));
        using EsaSuffixTree both = StrandSupport.Memory(new string('A', 1_000_100) + new string('T', 1_000_100));
        Assert.That(both.LongCount(new string('A', 1_000_000), StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(202));
    }

    [Test]
    public void APatternOfTwelveMillionLetters_IsComplementedThroughThePool_NotOnTheStack()
    {
        // 24 MB of letters: far above any stack, so a reverse complement built there would end the process; the text is short, so the pattern is absent and the search ends at once
        using EsaSuffixTree tree = StrandSupport.Memory("AACGTT");
        string pattern = new('A', 12_000_000);
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            Assert.That(tree.LongCount(pattern, mode, StrandAlphabet.Dna), Is.Zero, mode.ToString());
            Assert.That(tree.Exists(pattern, mode, StrandAlphabet.Dna), Is.False, mode.ToString());
            Assert.That(tree.Locate(pattern, mode, StrandAlphabet.Dna, 0, new StrandHit[2]), Is.Zero, mode.ToString());
        }

        string refused = new string('A', 11_999_999) + "X";
        var ex = Assert.Throws<ArgumentException>(() => tree.LongCount(refused, StrandMode.Both, StrandAlphabet.Dna));
        Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("index 11999999"));
    }

    [Test]
    public void TheExtensionMembers_CallOnTheInterface_AndOnTheTree()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("AACGTT");
        ISuffixIndexSearch index = tree;
        Assert.That(index.LongCount("ACG", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(2));
        Assert.That(index.Exists("ACG", StrandMode.Reverse, StrandAlphabet.Dna), Is.True);
        Assert.That(StrandSearch.LongCount(index, "ACG", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
        var hits = new StrandHit[4];
        Assert.That(index.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 0, hits), Is.EqualTo(2));
        Assert.That(hits[0], Is.EqualTo(new StrandHit(Strand.Forward, 1, 3, 1)));
        Assert.That(hits[1], Is.EqualTo(new StrandHit(Strand.Reverse, 2, 3, 1)));
        Assert.Throws<ArgumentNullException>(() => StrandSearch.LongCount(null!, "A", StrandMode.Forward, StrandAlphabet.Dna));
        Assert.Throws<ArgumentNullException>(() => tree.LongCount("A", StrandMode.Forward, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.LongCount("A", (StrandMode)7, StrandAlphabet.Dna));
    }

    [Test]
    public void ADisposedTree_ThrowsObjectDisposed_AsTheLibraryDoes()
    {
        EsaSuffixTree tree = StrandSupport.Memory("ACGT");
        tree.Dispose();
        Assert.Throws<ObjectDisposedException>(() => tree.LongCount("A", StrandMode.Both, StrandAlphabet.Dna));
        Assert.Throws<ObjectDisposedException>(() => tree.Exists("A", StrandMode.Forward, StrandAlphabet.Dna));
        Assert.Throws<ObjectDisposedException>(() => tree.Locate("A", StrandMode.Both, StrandAlphabet.Dna, 0, new StrandHit[1]));
        Assert.Throws<ObjectDisposedException>(() => tree.Locate("A", StrandMode.Forward, StrandAlphabet.Dna, 0, Span<StrandHit>.Empty), "an empty span touches the index all the same");
    }
}
