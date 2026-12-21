using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, D3: the complement tables, the reverse complement, the hits of a pattern on <c>Forward</c>, <c>Reverse</c> and <c>Both</c> (a literal scan of
/// rc(pattern) in the text) and the matches of a query on both strands (the existing definition-level code over rc(query)) against hand-computed answers
/// and against their twins (a table derived from the meaning of the IUPAC letters, a scan of rc(text) for the pattern, diagonal runs over (rc(text), query)).
/// </summary>
[TestFixture]
public class StrandTests
{
    private static string Hits(IReadOnlyList<OracleHit> hits) => string.Join(' ', hits.Select(h => $"{(h.Strand == OracleStrand.Forward ? 'F' : 'R')}{h.TextStart}/{h.StrandStart}"));

    // ---------------------------------------------------------------------------------------------------------------------------- the tables

    [TestCase('A', 'T')]
    [TestCase('C', 'G')]
    [TestCase('R', 'Y')]
    [TestCase('K', 'M')]
    [TestCase('B', 'V')]
    [TestCase('D', 'H')]
    [TestCase('S', 'S')]
    [TestCase('W', 'W')]
    [TestCase('N', 'N')]
    public void TheDnaTable_HasThePairs_InBothDirections(char a, char b)
    {
        Assert.That(OracleAlphabet.Dna.Complement(a), Is.EqualTo(b));
        Assert.That(OracleAlphabet.Dna.Complement(b), Is.EqualTo(a));
    }

    [Test]
    public void TheRnaTable_HasUInPlaceOfT()
    {
        Assert.That(OracleAlphabet.Rna.Complement('A'), Is.EqualTo('U'));
        Assert.That(OracleAlphabet.Rna.Complement('U'), Is.EqualTo('A'));
        Assert.That(OracleAlphabet.Rna.Complement('R'), Is.EqualTo('Y'));
        Assert.That(OracleAlphabet.Rna.TryComplement('T', out _), Is.False);
        Assert.That(OracleAlphabet.Dna.TryComplement('U', out _), Is.False);
    }

    [TestCase('a')]
    [TestCase('t')]
    [TestCase('#')]
    [TestCase('X')]
    [TestCase('U')]
    [TestCase('\0')]
    public void EdgeCase_ALetterWithoutAComplement_IsRefusedByName(char letter)
    {
        var ex = Assert.Throws<ArgumentException>(() => OracleAlphabet.Dna.Complement(letter));
        Assert.That(ex!.Message, Does.Contain($"U+{(int)letter:X4}"));
        Assert.That(OracleAlphabet.Dna.TryComplement(letter, out _), Is.False);
    }

    [Test]
    public void TheFirstLetterWithoutAComplement_ByIndex_IsTheOneNamed()
    {
        var ex = Assert.Throws<ArgumentException>(() => StrandsByDefinition.ReverseComplement("ACXGZ", OracleAlphabet.Dna));
        Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("index 2"));
        Assert.That(ex.Message, Does.Not.Contain("'Z'"));
    }

    [Test]
    public void TheDerivedTable_EqualsTheTable_ForEveryCodeUnit_OfBothAlphabets()
    {
        long checkedUnits = 0;
        foreach ((OracleAlphabet alphabet, bool rna) in new[] { (OracleAlphabet.Dna, false), (OracleAlphabet.Rna, true) })
        {
            for (int u = 0; u <= char.MaxValue; u++)
            {
                char c = (char)u;
                bool has = alphabet.TryComplement(c, out char got);
                bool derivedHas = IupacTwin.TryComplement(c, rna, out char derived);
                Assert.That(has, Is.EqualTo(derivedHas), $"{alphabet.Name} U+{u:X4}");
                if (has) Assert.That(got, Is.EqualTo(derived), $"{alphabet.Name} U+{u:X4}");
                checkedUnits++;
            }
        }

        Assert.That(checkedUnits, Is.EqualTo(2L * 65536));
    }

    [Test]
    public void ReverseComplement_KnownAnswers()
    {
        Assert.That(StrandsByDefinition.ReverseComplement("ACGTRYKMBVDHSWN", OracleAlphabet.Dna), Is.EqualTo("NWSDHBVKMRYACGT"));
        Assert.That(StrandsByDefinition.ReverseComplement("AUGC", OracleAlphabet.Rna), Is.EqualTo("GCAU"));
        Assert.That(StrandsByDefinition.ReverseComplement("", OracleAlphabet.Dna), Is.Empty);
        Assert.That(StrandsByDefinition.ReverseComplement("GAATTC", OracleAlphabet.Dna), Is.EqualTo("GAATTC"));
        Assert.That(IupacTwin.ReverseComplement("ACGTRYKMBVDHSWN", false), Is.EqualTo("NWSDHBVKMRYACGT"));
    }

    [Test]
    public void TheReverseComplement_IsAnInvolution_AndEqualsItsTwin_OnTheGeneratedStrings()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            foreach (string s in new[] { c.Text, c.Pattern })
            {
                bool refused = !StrandsByDefinition.TryReverseComplement(s, c.Alphabet, out string? rc);
                string? twin = IupacTwin.TryReverseComplement(s, c.Alphabet.Name == "Rna");
                tally.Count(1, 0, s.Length);
                if (refused != (twin is null)) tally.Differ($"{c}: refusal differs for '{s}'");
                else if (!refused && !string.Equals(rc, twin, StringComparison.Ordinal)) tally.Differ($"{c}: rc of '{s}' is '{rc}' against '{twin}'");
                else if (!refused && StrandsByDefinition.ReverseComplement(rc!, c.Alphabet) != s) tally.Differ($"{c}: rc is not an involution on '{s}'");
            }
        }

        S31Report.Print("D3a complement / rc", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the hits

    [Test]
    public void EdgeCase_APalindrome_IsCountedTwice()
    {
        const string text = "GAATTCAGAATTC", pattern = "GAATTC";
        var dna = OracleAlphabet.Dna;
        Assert.That(Hits(StrandsByDefinition.Locate(text, pattern, OracleStrandMode.Forward, dna)), Is.EqualTo("F0/0 F7/7"));
        Assert.That(Hits(StrandsByDefinition.Locate(text, pattern, OracleStrandMode.Reverse, dna)), Is.EqualTo("R0/7 R7/0"));
        Assert.That(Hits(StrandsByDefinition.Locate(text, pattern, OracleStrandMode.Both, dna)), Is.EqualTo("F0/0 F7/7 R0/7 R7/0"));
        Assert.That(StrandsByDefinition.Count(text, pattern, OracleStrandMode.Both, dna), Is.EqualTo(4));
    }

    [Test]
    public void TheReverseStrand_HasTheTextIntervalAndThePositionOnTheReverseStrand()
    {
        var hits = StrandsByDefinition.Locate("AACGTT", "ACG", OracleStrandMode.Both, OracleAlphabet.Dna);
        Assert.That(Hits(hits), Is.EqualTo("F1/1 R2/1"));
        Assert.That(StrandsByDefinition.ReverseStrandPosition(6, 2, 3), Is.EqualTo(1));
        Assert.That(StrandsByDefinition.ForwardQueryStart(6, 3, 3), Is.EqualTo(0));
    }

    [Test]
    public void EdgeCase_NAndIupacLetters_AreOrdinaryLetters()
    {
        var dna = OracleAlphabet.Dna;
        Assert.That(Hits(StrandsByDefinition.Locate("ACNGT", "N", OracleStrandMode.Both, dna)), Is.EqualTo("F2/2 R2/2"));
        Assert.That(Hits(StrandsByDefinition.Locate("ARY", "R", OracleStrandMode.Both, dna)), Is.EqualTo("F1/1 R2/0"));
        Assert.That(StrandsByDefinition.Count("AG", "R", OracleStrandMode.Both, dna), Is.Zero, "R is not a wildcard for A or G");
    }

    [Test]
    public void TheEmptyPattern_HasNHitsPerStrand()
    {
        var dna = OracleAlphabet.Dna;
        Assert.That(StrandsByDefinition.Count("ACGT", "", OracleStrandMode.Forward, dna), Is.EqualTo(4));
        Assert.That(StrandsByDefinition.Count("ACGT", "", OracleStrandMode.Both, dna), Is.EqualTo(8));
        Assert.That(StrandsByDefinition.Count("", "", OracleStrandMode.Both, dna), Is.Zero);
    }

    [Test]
    public void TheComplement_IsNeededOnlyForReverseAndBoth()
    {
        var dna = OracleAlphabet.Dna;
        Assert.That(Hits(StrandsByDefinition.Locate("AXA", "X", OracleStrandMode.Forward, dna)), Is.EqualTo("F1/1"));
        var ex = Assert.Throws<ArgumentException>(() => StrandsByDefinition.Locate("AXA", "X", OracleStrandMode.Both, dna));
        Assert.That(ex!.Message, Does.Contain("'X'"));
        Assert.Throws<ArgumentException>(() => StrandsByDefinition.Locate("AXA", "X", OracleStrandMode.Reverse, dna));
    }

    [Test]
    public void TheHitsOnTheStrands_EqualTheTwin_AndTheSumIdentityHolds_OnTheGeneratedCases()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckHits(tally, c);
        }

        S31Report.Print("D3b strand hits", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    internal static void CheckHits(Tally tally, StrandCase c)
    {
        foreach (OracleStrandMode mode in Enum.GetValues<OracleStrandMode>())
        {
            string? defError = null, twinError = null;
            IReadOnlyList<OracleHit>? def = null, twin = null;
            try { def = StrandsByDefinition.Locate(c.Text, c.Pattern, mode, c.Alphabet); }
            catch (ArgumentException e) { defError = e.Message; }
            try { twin = StrandsTwin.Locate(c.Text, c.Pattern, mode, c.Alphabet); }
            catch (ArgumentException e) { twinError = e.Message; }
            tally.Count(1, 1, (def?.Count ?? 0) * 3L);
            if ((defError is null) != (twinError is null)) tally.Differ($"{c} {mode}: refusal differs ('{defError}' against '{twinError}')");
            else if (def is not null && !def.SequenceEqual(twin!)) tally.Differ($"{c} {mode}: {Hits(def)} against the twin {Hits(twin!)}");
        }

        if (!StrandsByDefinition.TryReverseComplement(c.Pattern, c.Alphabet, out string? rc)) return;
        long both = StrandsByDefinition.Count(c.Text, c.Pattern, OracleStrandMode.Both, c.Alphabet);
        long sum = StrandsByDefinition.Count(c.Text, c.Pattern, OracleStrandMode.Forward, c.Alphabet) + StrandsByDefinition.Count(c.Text, rc!, OracleStrandMode.Forward, c.Alphabet);
        if (both != sum) tally.Differ($"{c}: count(Both) {both} against count(p) + count(rc p) {sum}");
        if (c.Pattern.Length > 0 && rc == c.Pattern && both != 2 * StrandsByDefinition.Count(c.Text, c.Pattern, OracleStrandMode.Forward, c.Alphabet))
            tally.Differ($"{c}: a palindrome is not counted twice");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the matches of a query

    private static string Matches(IReadOnlyList<StrandMatch> l) => string.Join(' ', l.Select(m => $"{(m.Strand == OracleStrand.Forward ? 'F' : 'R')}({m.TextStart},{m.QueryStart},{m.Length}|{m.ForwardQueryStart})"));

    [Test]
    public void KnownAnswer_TheMatchesOfAQuery_OnBothStrands()
    {
        var dna = OracleAlphabet.Dna;
        var mems = StrandsByDefinition.Mems("TTTACGT", "ACGAAA", 3, OracleStrandMode.Both, dna);
        Assert.That(Matches(mems), Is.EqualTo("F(3,0,3|0) R(0,0,3|3) R(4,3,3|0)"));
        Assert.That(Matches(StrandsTwin.Mems("TTTACGT", "ACGAAA", 3, OracleStrandMode.Both, dna)), Is.EqualTo("F(3,0,3|0) R(0,0,3|3) R(4,3,3|0)"));
    }

    [Test]
    public void AQueryLetterWithoutAComplement_IsRefusedByName_OnTheReverseStrand()
    {
        var dna = OracleAlphabet.Dna;
        Assert.That(StrandsByDefinition.Mems("ACGT", "ACXT", 1, OracleStrandMode.Forward, dna), Is.Not.Empty);
        var ex = Assert.Throws<ArgumentException>(() => StrandsByDefinition.Mems("ACGT", "ACXT", 1, OracleStrandMode.Both, dna));
        Assert.That(ex!.Message, Does.Contain("'X'"));
    }

    [Test]
    public void TheForwardMems_EqualTheExistingDefinitionCode()
    {
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 600))
        {
            var viaTwin = StrandsTwin.Mems(c.Text, c.Query, c.MinLength, OracleStrandMode.Forward, OracleAlphabet.Dna);
            var existing = SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(c.Text), c.Query, c.MinLength);
            Assert.That(viaTwin.Select(m => (m.TextStart, m.QueryStart, m.Length)), Is.EqualTo(existing.Select(m => (m.PositionInText, m.PositionInQuery, m.Length))), c.ToString());
        }
    }

    [Test]
    public void TheMatchesOfAQuery_EqualTheDiagonalRunTwin_OnTheGeneratedCases()
    {
        var tally = new Tally();
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, S3Cases.DefaultCases))
        {
            CheckMatches(tally, c);
        }

        S31Report.Print("D3c strand matches", "default", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(5000));
    }

    internal static void CheckMatches(Tally tally, StrandCase c)
    {
        foreach (OracleStrandMode mode in Enum.GetValues<OracleStrandMode>())
        {
            for (int kind = 0; kind < 3; kind++)
            {
                IReadOnlyList<StrandMatch>? def = null, twin = null;
                bool defRefused = false, twinRefused = false;
                try { def = Run(false, kind, c, mode); }
                catch (ArgumentException) { defRefused = true; }
                try { twin = Run(true, kind, c, mode); }
                catch (ArgumentException) { twinRefused = true; }
                tally.Count(1, 1, (def?.Count ?? 0) * 4L);
                if (defRefused != twinRefused) tally.Differ($"{c} {mode} kind {kind}: refusal differs");
                else if (def is not null && !def.SequenceEqual(twin!)) tally.Differ($"{c} {mode} kind {kind}: {Matches(def)} against the twin {Matches(twin!)}");
            }
        }
    }

    private static IReadOnlyList<StrandMatch> Run(bool twin, int kind, StrandCase c, OracleStrandMode mode)
    {
        if (kind == 0)
            return twin ? StrandsTwin.Mems(c.Text, c.Query, c.MinLength, mode, c.Alphabet) : StrandsByDefinition.Mems(c.Text, c.Query, c.MinLength, mode, c.Alphabet);
        MumUniqueness u = kind == 1 ? MumUniqueness.Both : MumUniqueness.Reference;
        return twin ? StrandsTwin.Mums(c.Text, c.Query, c.MinLength, u, mode, c.Alphabet) : StrandsByDefinition.Mums(c.Text, c.Query, c.MinLength, u, mode, c.Alphabet);
    }
}
