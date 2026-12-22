namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1: the complement tables of the product (<see cref="StrandAlphabet"/>: <c>Dna</c>, <c>Rna</c> and a custom alphabet) against the S3.1 oracle <see cref="OracleAlphabet"/> for every code unit, the
/// reverse complement over spans and strings, the refusal of a letter without a complement by name (the letter, its code and its index), and the refusal of a custom alphabet that is not an involution.
/// </summary>
[TestFixture]
public class StrandAlphabetTests
{
    [Test]
    public void Table_EqualsOracleTable_ForEveryCodeUnit_DnaAndRna()
    {
        long units = 0, withComplement = 0;
        foreach ((StrandAlphabet product, OracleAlphabet oracle) in new[] { (StrandAlphabet.Dna, OracleAlphabet.Dna), (StrandAlphabet.Rna, OracleAlphabet.Rna) })
        {
            for (int u = 0; u <= char.MaxValue; u++)
            {
                char c = (char)u;
                bool has = product.TryComplement(c, out char got);
                bool oracleHas = oracle.TryComplement(c, out char want);
                Assert.That(has, Is.EqualTo(oracleHas), $"{oracle.Name} U+{u:X4}");
                if (has)
                {
                    Assert.That(got, Is.EqualTo(want), $"{oracle.Name} U+{u:X4}");
                    Assert.That(product.Complement(c), Is.EqualTo(want), $"{oracle.Name} U+{u:X4}");
                    withComplement++;
                }

                units++;
            }
        }

        TestContext.Out.WriteLine($"S32-REPORT definition=complement-table stage=default codeUnits={units} withAComplement={withComplement} differences=0");
        Assert.That(units, Is.EqualTo(2L * 65536));
        Assert.That(withComplement, Is.EqualTo(30), "the 15 letters A C G T R Y K M B V D H S W N in each alphabet (T in Dna, U in Rna)");
    }

    [Test]
    public void TheNamesAndTheStaticInstances_AreStable()
    {
        Assert.That(StrandAlphabet.Dna.Name, Is.EqualTo("Dna"));
        Assert.That(StrandAlphabet.Rna.Name, Is.EqualTo("Rna"));
        StrandAlphabet first = StrandAlphabet.Dna;
        Assert.That(StrandAlphabet.Dna, Is.SameAs(first));
        Assert.That(StrandAlphabet.Rna, Is.Not.SameAs(first));
    }

    [TestCase('a')]
    [TestCase('t')]
    [TestCase('#')]
    [TestCase('X')]
    [TestCase('U')]
    [TestCase('\0')]
    [TestCase('\u00C9')]
    [TestCase('\uFFFF')]
    public void ALetterWithoutAComplement_IsRefusedByName(char letter)
    {
        var ex = Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.Complement(letter));
        Assert.That(ex!.Message, Does.Contain($"U+{(int)letter:X4}"), "the code of the letter");
        Assert.That(ex.Message, Does.Contain($"'{letter}'"), "the letter");
        Assert.That(StrandAlphabet.Dna.TryComplement(letter, out char none), Is.False);
        Assert.That(none, Is.EqualTo('\0'));
    }

    [Test]
    public void ALetterWithoutAComplement_IsRefusedByName_InAReverseComplement_WithItsFirstIndex()
    {
        // 'X' at index 2 and 'Z' at index 4: the first by index is named, never the one met first when reading from the end
        var ex = Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.ReverseComplement("ACXGZ"));
        Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 2"));
        Assert.That(ex.Message, Does.Not.Contain("'Z'"));

        var destination = new char[5];
        var span = Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.ReverseComplement("ACXGZ".AsSpan(), destination));
        Assert.That(span!.Message, Does.Contain("'X'").And.Contain("index 2"));
        Assert.That(StrandAlphabet.Dna.TryReverseComplement("ACXGZ".AsSpan(), destination), Is.False);
        Assert.That(StrandAlphabet.Dna.TryReverseComplement("XCGTA".AsSpan(), destination), Is.False, "a bad letter at index 0");
        Assert.That(StrandAlphabet.Dna.TryReverseComplement("ACGTN".AsSpan(), destination), Is.True);
        Assert.That(new string(destination), Is.EqualTo("NACGT"));
    }

    [Test]
    public void TheCaseIsNotFolded_AndTheOtherAlphabetsLettersAreRefused()
    {
        Assert.That(StrandAlphabet.Dna.TryComplement('a', out _), Is.False, "lower case has no complement in Dna");
        Assert.That(StrandAlphabet.Rna.TryComplement('T', out _), Is.False, "T has none in Rna");
        Assert.That(StrandAlphabet.Dna.TryComplement('U', out _), Is.False, "U has none in Dna");
        Assert.That(StrandAlphabet.Dna.TryComplement('#', out _), Is.False);
        Assert.That(StrandAlphabet.Rna.TryComplement('#', out _), Is.False);
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Rna.ReverseComplement("ACGT"));
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.ReverseComplement("ACGU"));
    }

    [Test]
    public void ReverseComplement_KnownAnswers_OverStringsAndSpans()
    {
        Assert.That(StrandAlphabet.Dna.ReverseComplement("ACGTRYKMBVDHSWN"), Is.EqualTo("NWSDHBVKMRYACGT"));
        Assert.That(StrandAlphabet.Rna.ReverseComplement("AUGC"), Is.EqualTo("GCAU"));
        Assert.That(StrandAlphabet.Dna.ReverseComplement(string.Empty), Is.Empty);
        Assert.That(StrandAlphabet.Dna.ReverseComplement("GAATTC"), Is.EqualTo("GAATTC"));
        var destination = new char[15];
        StrandAlphabet.Dna.ReverseComplement("ACGTRYKMBVDHSWN".AsSpan(), destination);
        Assert.That(new string(destination), Is.EqualTo("NWSDHBVKMRYACGT"));
        StrandAlphabet.Dna.ReverseComplement(ReadOnlySpan<char>.Empty, Span<char>.Empty);
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Dna.ReverseComplement("ACGT".AsSpan(), new char[3]), "a destination that is too short");
        Assert.Throws<ArgumentNullException>(() => StrandAlphabet.Dna.ReverseComplement((string)null!));
    }

    [Test]
    public void ReverseComplement_EqualsTheOracle_AndIsAnInvolution_OnTheGeneratedStrings()
    {
        var tally = new Tally();
        foreach (bool rna in new[] { false, true })
        {
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, S3Cases.DefaultCases))
            {
                StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
                foreach (string s in new[] { c.Text, c.Pattern })
                {
                    bool oracleRefuses = !StrandsByDefinition.TryReverseComplement(s, c.Alphabet, out string? want);
                    tally.Count(1, 1, s.Length);
                    try
                    {
                        string got = alphabet.ReverseComplement(s);
                        if (oracleRefuses) tally.Differ($"{c}: the product reverse-complemented '{s}' that the oracle refuses");
                        else if (!string.Equals(got, want, StringComparison.Ordinal)) tally.Differ($"{c}: rc of '{s}' is '{got}' against '{want}'");
                        else if (!string.Equals(alphabet.ReverseComplement(got), s, StringComparison.Ordinal)) tally.Differ($"{c}: rc is not an involution on '{s}'");
                    }
                    catch (ArgumentException e)
                    {
                        int bad = StrandSupport.FirstRefused(c.Alphabet, s);
                        if (!oracleRefuses) tally.Differ($"{c}: the product refuses '{s}' that the oracle reverse-complements");
                        else if (bad < 0 || !StrandSupport.NamesTheLetter(e.Message, s, bad)) tally.Differ($"{c}: the refusal of '{s}' does not name its first bad letter: {e.Message}");
                    }
                }
            }
        }

        StrandSupport.Report("complement-reverse-complement", "default", "Dna+Rna", "none", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(2L * 2 * S3Cases.DefaultCases));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- a custom alphabet

    [Test]
    public void ACustomAlphabet_AnInvolution_IsAccepted_AndComplementsByItsTable()
    {
        StrandAlphabet lower = StrandAlphabet.Create(new Dictionary<char, char> { ['a'] = 't', ['t'] = 'a', ['c'] = 'g', ['g'] = 'c', ['n'] = 'n' }, "lower");
        Assert.That(lower.Name, Is.EqualTo("lower"));
        Assert.That(lower.ReverseComplement("acgtn"), Is.EqualTo("nacgt"));
        Assert.That(lower.TryComplement('A', out _), Is.False, "nothing is case-folded");
        Assert.That(lower.TryComplement('n', out char n), Is.True);
        Assert.That(n, Is.EqualTo('n'));
        StrandAlphabet unnamed = StrandAlphabet.Create(new Dictionary<char, char> { ['x'] = 'y', ['y'] = 'x' });
        Assert.That(unnamed.Name, Is.Not.Empty);
        StrandAlphabet wide = StrandAlphabet.Create(new Dictionary<char, char> { ['\u03B1'] = '\u03B2', ['\u03B2'] = '\u03B1', ['\uFFFF'] = '\uFFFF' });
        Assert.That(wide.ReverseComplement("\u03B1\u03B2\uFFFF"), Is.EqualTo("\uFFFF\u03B1\u03B2"));
        Assert.That(wide.TryComplement('\u03B3', out _), Is.False);
    }

    [Test]
    public void ACustomAlphabet_ThatIsNotAnInvolution_IsRefusedByName()
    {
        var oneWay = Assert.Throws<ArgumentException>(() => StrandAlphabet.Create(new Dictionary<char, char> { ['A'] = 'T' }));
        Assert.That(oneWay!.Message, Does.Contain("'A'").And.Contain("'T'"), "the letter and its partner");
        var notBack = Assert.Throws<ArgumentException>(() => StrandAlphabet.Create(new Dictionary<char, char> { ['A'] = 'T', ['T'] = 'C', ['C'] = 'A' }));
        Assert.That(notBack!.Message, Does.Contain("'A'").And.Contain("'T'"));
        Assert.Throws<ArgumentException>(() => StrandAlphabet.Create(new Dictionary<char, char> { ['\0'] = 'a' }), "a letter whose partner has no entry, also when the letter is NUL");
        Assert.Throws<ArgumentNullException>(() => StrandAlphabet.Create(null!));
        Assert.That(StrandAlphabet.Create(new Dictionary<char, char>()).TryComplement('A', out _), Is.False, "an empty table is an involution that complements nothing");
    }

    [Test]
    public void ACustomAlphabet_MayComplementALetterToNul()
    {
        StrandAlphabet nul = StrandAlphabet.Create(new Dictionary<char, char> { ['a'] = '\0', ['\0'] = 'a' });
        Assert.That(nul.TryComplement('a', out char c), Is.True);
        Assert.That(c, Is.EqualTo('\0'));
        Assert.That(nul.Complement('a'), Is.EqualTo('\0'));
        Assert.That(nul.ReverseComplement("a\0"), Is.EqualTo("a\0"), "reversed, a\0 reads \0a, and each letter is complemented: \0 to a, a to \0");
        Assert.That(nul.ReverseComplement("aa"), Is.EqualTo("\0\0"));
        Assert.That(nul.TryComplement('b', out _), Is.False);
    }

    [Test]
    public void ACustomAlphabet_IsNotChangedByTheCallersDictionaryAfterwards()
    {
        var table = new Dictionary<char, char> { ['a'] = 'b', ['b'] = 'a' };
        StrandAlphabet alphabet = StrandAlphabet.Create(table);
        table['c'] = 'd';
        table['d'] = 'c';
        table.Remove('a');
        Assert.That(alphabet.TryComplement('c', out _), Is.False);
        Assert.That(alphabet.TryComplement('a', out char b), Is.True);
        Assert.That(b, Is.EqualTo('b'));
    }
}
