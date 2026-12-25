using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Seeds;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, the fix round (defect F1): the separator of a collection may be a letter of the complement table (R and Y, K and M, B and V, D and H, and the self-complementary S, W and N), so that the reverse complement of a pattern or of a query may hold the
/// separator. The count family (count, locate, list the documents, count the documents) gives such a reverse strand no hit and no refusal, and the four members agree with the oracle (which scans each document alone); a pattern that holds the separator is still refused by name.
/// The walks (matching statistics, MEMs, MUMs, seeds) refuse by name a query that holds the separator letter on a strand that they search; a legacy collection has no separator and nothing changes.
/// </summary>
[TestFixture]
public class CollectionSeparatorLetterTests
{
    private static readonly StrandAlphabet Dna = StrandAlphabet.Dna;

    /// <summary>The letters of the complement table that a separator may be: the pairs R/Y, K/M, B/V, D/H and the self-complementary S, W and N.</summary>
    private const string TableLetters = "RYKMBVDHSWN";

    private static char ComplementOf(char letter)
    {
        Assert.That(Dna.TryComplement(letter, out char c), Is.True, $"'{letter}' is a letter of the complement table");
        return c;
    }

    /// <summary>The same collection in memory and in a container, both separated by <paramref name="separator"/>.</summary>
    private static (MemoryCollection Memory, ContainerCollection Container) Both(TempDir dir, string[] docs, char separator, string tag)
        => (MemoryCollection.Of(docs, separator), ContainerCollection.Of(dir, docs, separator, 1, tag));

    private static string Where(string form, char separator, string pattern, StrandMode mode) => $"{form}, separator '{separator}', pattern '{pattern}', {mode}";

    /// <summary>The four members on one pattern: the count, the hits located by pages of three, the documents listed and the documents counted.</summary>
    private static void AssertFourMembers(CollectionIndex index, string pattern, StrandMode mode, long count, int[] documents, string where)
    {
        Assert.That(index.LongCount(pattern, mode, Dna), Is.EqualTo(count), where + ": LongCount");
        Assert.That(CollectionChecks.LocateAll(index, pattern, mode, Dna, 3), Has.Count.EqualTo(count), where + ": Locate");
        var buffer = new long[documents.Length + 2];
        int n = index.ListDocuments(pattern, mode, Dna, 0, buffer);
        Assert.That(buffer.AsSpan(0, n).ToArray().Order(), Is.EqualTo(documents.Select(d => (long)d)), where + ": ListDocuments");
        Assert.That(index.CountDocuments(pattern, mode, Dna), Is.EqualTo(documents.Length), where + ": CountDocuments");
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the count family

    [Test]
    public void F1_AReverseComplementThatIsTheSeparator_HasNoHit_AndIsNotRefused_InTheFourMembers_InMemoryAndInAContainer()
    {
        using var dir = new TempDir();
        (MemoryCollection memory, ContainerCollection container) = Both(dir, ["ACGT", "ACGT", "ACGT"], 'R', "sepR");
        using (memory)
        using (container)
        {
            foreach ((string form, CollectionIndex index) in new[] { ("memory", memory.Index), ("container", container.Index) })
            {
                // the reverse complement of Y is R, of YA it is TR: the text holds the separator after each ACGT, and that is not a hit
                foreach ((string pattern, StrandMode mode) in new[]
                {
                    ("Y", StrandMode.Reverse), ("Y", StrandMode.Both), ("Y", StrandMode.Forward), ("YA", StrandMode.Reverse), ("YA", StrandMode.Both), ("AY", StrandMode.Both), ("AY", StrandMode.Reverse),
                    ("TYA", StrandMode.Reverse), ("TYA", StrandMode.Both),   // the reverse complement TRA holds the separator in the middle, between two documents
                    ("YAC", StrandMode.Reverse), ("YAC", StrandMode.Both),   // the reverse complement GTR holds it at its end
                })
                {
                    AssertFourMembers(index, pattern, mode, 0, [], Where(form, 'R', pattern, mode));
                }

                // a palindrome is found on both strands, the rule is unchanged
                AssertFourMembers(index, "ACGT", StrandMode.Forward, 3, [0, 1, 2], Where(form, 'R', "ACGT", StrandMode.Forward));
                AssertFourMembers(index, "ACGT", StrandMode.Reverse, 3, [0, 1, 2], Where(form, 'R', "ACGT", StrandMode.Reverse));
                AssertFourMembers(index, "ACGT", StrandMode.Both, 6, [0, 1, 2], Where(form, 'R', "ACGT", StrandMode.Both));
                AssertFourMembers(index, "AC", StrandMode.Both, 6, [0, 1, 2], Where(form, 'R', "AC", StrandMode.Both));
            }
        }
    }

    [Test]
    public void F1_TheForwardPart_IsKept_WhenTheReverseComplementHoldsTheSeparator()
    {
        // CY occurs once, in document 0; its reverse complement RG holds the separator and would be found at the border before document 1 (which starts with G)
        string[] docs = ["ACYGT", "GTYGA"];
        using var dir = new TempDir();
        (MemoryCollection memory, ContainerCollection container) = Both(dir, docs, 'R', "keepR");
        using (memory)
        using (container)
        {
            foreach ((string form, CollectionIndex index) in new[] { ("memory", memory.Index), ("container", container.Index) })
            {
                AssertFourMembers(index, "CY", StrandMode.Forward, 1, [0], Where(form, 'R', "CY", StrandMode.Forward));
                AssertFourMembers(index, "CY", StrandMode.Both, 1, [0], Where(form, 'R', "CY", StrandMode.Both));
                AssertFourMembers(index, "CY", StrandMode.Reverse, 0, [], Where(form, 'R', "CY", StrandMode.Reverse));
                List<CollectionHit> hits = CollectionChecks.LocateAll(index, "CY", StrandMode.Both, Dna, 1);
                Assert.That(hits.Select(h => (h.Document, h.Offset, h.Strand)), Is.EqualTo(new[] { (0L, 1L, Strand.Forward) }), form);
            }
        }
    }

    [Test]
    public void F1_AComplementLetterThatIsTheSeparator_HasNoReverseHit_ForEveryPairOfTheTable_AndTheForwardHitsStay()
    {
        using var dir = new TempDir();
        foreach (char separator in TableLetters)
        {
            char k = ComplementOf(separator);
            if (k == separator) continue;
            // k stands twice in document 0, once in document 1 and in none of the others; the text holds the separator after each document
            string[] docs = [$"AC{k}GT{k}", $"{k}GA", "ACGT", "TT"];
            (MemoryCollection memory, ContainerCollection container) = Both(dir, docs, separator, "pair" + separator);
            using (memory)
            using (container)
            {
                foreach ((string form, CollectionIndex index) in new[] { ("memory", memory.Index), ("container", container.Index) })
                {
                    string pattern = k.ToString();
                    AssertFourMembers(index, pattern, StrandMode.Forward, 3, [0, 1], Where(form, separator, pattern, StrandMode.Forward));
                    AssertFourMembers(index, pattern, StrandMode.Both, 3, [0, 1], Where(form, separator, pattern, StrandMode.Both));
                    AssertFourMembers(index, pattern, StrandMode.Reverse, 0, [], Where(form, separator, pattern, StrandMode.Reverse));
                    // a longer pattern that holds the letter and whose reverse complement holds the separator
                    AssertFourMembers(index, "C" + k, StrandMode.Reverse, 0, [], Where(form, separator, "C" + k, StrandMode.Reverse));
                    AssertFourMembers(index, k + "G", StrandMode.Both, 2, [0, 1], Where(form, separator, k + "G", StrandMode.Both));
                }
            }
        }
    }

    [Test]
    public void TheFourMembers_EqualTheOracle_ForASeparatorThatIsALetterOfTheComplementTable_InMemoryAndInAContainer_OnAllModes()
    {
        string[][] documentSets =
        [
            ["ACGT", "ACGT", "ACGT"],
            ["ACGTYRKMSWNBVDHA", "TTGACCA", "", "GGATCCAAYC", "ACGT", "GAATTC"],
        ];
        var tally = new Tally();
        using var dir = new TempDir();
        int round = 0;
        foreach (char separator in TableLetters)
        {
            foreach (string[] baseDocs in documentSets)
            {
                string[] docs = CollectionStreams.Sanitize(baseDocs, separator);
                string[] patterns =
                [
                    .. CollectionStreams.SeparatorPatterns(docs, separator, 0),
                    .. TableLetters.Select(c => c.ToString()),
                    "ACGT", "GAATTC", "AC", "GT", "CC", $"A{ComplementOf(separator)}", $"{ComplementOf(separator)}A", $"{separator}A",
                ];
                string where = $"separator '{separator}'";
                using (MemoryCollection mc = MemoryCollection.Of(docs, separator))
                {
                    CollectionChecks.CountAndLocate(tally, mc.Index, mc.Layout, patterns, 0, where + " [memory]");
                    CollectionChecks.ListingAndCounting(tally, mc.Index, mc.Layout, patterns, 0, where + " [memory]");
                }

                using ContainerCollection cc = ContainerCollection.Of(dir, docs, separator, round++, "ora" + round);
                CollectionChecks.CountAndLocate(tally, cc.Index, cc.Layout, patterns, 0, where + " [container]");
                CollectionChecks.ListingAndCounting(tally, cc.Index, cc.Layout, patterns, 0, where + " [container]");
            }
        }

        Assert.That(tally.Cases, Is.GreaterThan(1_000), "the patterns were compared");
        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    [Test]
    public void TheFourMembers_EqualTheOracle_ForASeparatorThatIsALetterOfTheComplementTable_OnRnaToo()
    {
        var tally = new Tally();
        foreach (char separator in "RYKMSWNBVDH")
        {
            string[] docs = CollectionStreams.Sanitize(["ACGUYRKMSWNBVDHA", "UUGACCA", "", "GGAUCCAAYC", "ACGU"], separator);
            StrandAlphabet rna = StrandAlphabet.Rna;
            Assert.That(rna.TryComplement(separator, out char k), Is.True);
            string[] patterns = [separator.ToString(), k.ToString(), "A" + k, k + "A", "G" + k + "G", "CG" + separator, "ACGU", "U"];
            using MemoryCollection mc = MemoryCollection.Of(docs, separator);
            CollectionChecks.CountAndLocate(tally, mc.Index, mc.Layout, patterns, 1, $"RNA separator '{separator}'");
            CollectionChecks.ListingAndCounting(tally, mc.Index, mc.Layout, patterns, 1, $"RNA separator '{separator}'");
        }

        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    [Test]
    public void APatternThatHoldsTheSeparator_IsStillRefusedByName_ForEveryLetterOfTheTable_InTheFourMembers_OnEveryMode()
    {
        using var dir = new TempDir();
        foreach (char separator in TableLetters)
        {
            string[] docs = CollectionStreams.Sanitize(["ACGT", "GGAC", "TT"], separator);
            (MemoryCollection memory, ContainerCollection container) = Both(dir, docs, separator, "ref" + separator);
            using (memory)
            using (container)
            {
                foreach ((string form, CollectionIndex index) in new[] { ("memory", memory.Index), ("container", container.Index) })
                {
                    string pattern = "A" + separator + "C";
                    foreach (StrandMode mode in CollectionChecks.Modes)
                    {
                        var hits = new CollectionHit[2];
                        var documents = new long[4];
                        foreach (Action call in new Action[]
                        {
                            () => index.LongCount(pattern, mode, Dna),
                            () => index.Locate(pattern, mode, Dna, 0, hits),
                            () => index.ListDocuments(pattern, mode, Dna, 0, documents),
                            () => index.CountDocuments(pattern, mode, Dna),
                        })
                        {
                            ArgumentException e = Assert.Throws<ArgumentException>(() => call())!;
                            Assert.That(e.ParamName, Is.EqualTo("pattern"), Where(form, separator, pattern, mode));
                            Assert.That(e.Message, Does.Contain($"'{separator}'").And.Contain("index 1"), Where(form, separator, pattern, mode));
                        }
                    }
                }
            }
        }
    }

    [Test]
    public void ASelfComplementarySeparator_IsRefusedInAPattern_SoItsReverseComplementIsNeverReached()
    {
        // for S, W and N the reverse complement of a pattern holds the separator exactly when the pattern does: the pattern is refused by name, on the reverse strand too
        using var dir = new TempDir();
        foreach (char separator in "SWN")
        {
            using ContainerCollection cc = ContainerCollection.Of(dir, ["ACGT", "ACGT"], separator, 2, "self" + separator);
            foreach (StrandMode mode in CollectionChecks.Modes)
            {
                ArgumentException e = Assert.Throws<ArgumentException>(() => cc.Index.LongCount(separator.ToString(), mode, Dna))!;
                Assert.That(e.ParamName, Is.EqualTo("pattern"));
                Assert.That(e.Message, Does.Contain($"'{separator}'").And.Contain("index 0"));
            }

            Assert.That(cc.Index.LongCount("ACGT", StrandMode.Both, Dna), Is.EqualTo(4), "the palindrome is counted on both strands");
        }
    }

    [Test]
    public void ThePaletteOfTheSeparators_ReachesTheLetterOfTheComplementTable_InTheDefaultAndInTheExhaustiveStreams()
    {
        string seen = new([.. Enumerable.Range(0, CollectionStreams.Separators.Length).Select(i => CollectionStreams.SeparatorOf(i)).Distinct().Order()]);
        Assert.That(seen, Is.EqualTo(new string([.. TableLetters.Append('#').Order()])), "every letter of the table is a separator of some case, and the letter that no table knows is one too");
        foreach (char separator in TableLetters)
        {
            string[] docs = CollectionStreams.Sanitize(["ACGTYRKMSWNBVDH"], separator);
            Assert.That(docs.Single(), Does.Not.Contain(separator), $"the documents of a case do not hold the separator '{separator}'");
            string[] patterns = CollectionStreams.SeparatorPatterns(docs, separator, 0);
            Assert.That(patterns, Does.Contain(separator.ToString()), "a pattern is the separator");
            Assert.That(patterns, Does.Contain(ComplementOf(separator).ToString()), "a pattern is the complement of the separator");
            Assert.That(CollectionStreams.SeparatorQueries(docs, separator, 0), Does.Contain(separator.ToString()), "a query is the separator");
            Assert.That(CollectionStreams.SeparatorQueries(docs, separator, 0), Does.Contain(ComplementOf(separator).ToString()), "a query is the complement of the separator");
        }
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the walks

    [Test]
    public void TheWalks_RefuseAQueryThatHoldsTheSeparator_OnEachStrandThatTheyWalk_ByName_WithTheLetterTheIndexAndTheStrand()
    {
        var tally = new Tally();
        using var dir = new TempDir();
        foreach (char separator in TableLetters)
        {
            char k = ComplementOf(separator);
            string[] docs = CollectionStreams.Sanitize(["ACGTYRKMSWNBVDHAC", "GTACCA", "ACGT", "TTGA"], separator);
            (MemoryCollection memory, ContainerCollection container) = Both(dir, docs, separator, "walk" + separator);
            using (memory)
            using (container)
            {
                foreach ((string form, CollectionIndex index, CollectionLayout layout) in new[] { ("memory", memory.Index, memory.Layout), ("container", container.Index, container.Layout) })
                {
                    string withSeparator = "AC" + separator + "GT", withComplement = "AC" + k + "GT";
                    foreach (StrandMode mode in CollectionChecks.Modes)
                    {
                        // a query that holds the separator letter: refused on the forward strand (Forward, Both); on the reverse strand when the letter is its own complement (Reverse)
                        string? expectedSeparator = mode == StrandMode.Reverse ? (k == separator ? "reverse" : null) : "forward";
                        // a query that holds the complement of the separator: its reverse complement holds the separator (Reverse, Both); Forward walks it as it is, and a self-complementary letter is the case above
                        string? expectedComplement = k == separator ? expectedSeparator : (mode == StrandMode.Forward ? null : "reverse");
                        Assert.That(CollectionChecks.WalkRefusal(separator, withSeparator, mode, Dna), Is.EqualTo(expectedSeparator), $"{form} '{separator}' {withSeparator} {mode}");
                        Assert.That(CollectionChecks.WalkRefusal(separator, withComplement, mode, Dna), Is.EqualTo(expectedComplement), $"{form} '{separator}' {withComplement} {mode}");
                        foreach ((string query, string? expected) in new[] { (withSeparator, expectedSeparator), (withComplement, expectedComplement) })
                        {
                            if (expected is not null) CollectionChecks.ExpectWalksRefused(tally, index, separator, query, 2, mode, Dna, expected, $"{form} '{separator}'");
                        }
                    }

                    CollectionChecks.Walks(tally, index, layout, [withSeparator, withComplement, "ACGT", "GTAC", $"{k}", $"{separator}"], 0, 3, $"{form} '{separator}'");
                }
            }
        }

        Assert.That(tally.Cases, Is.GreaterThan(100));
        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    [Test]
    public void F1_AWalkOfAQueryThatCrossesTheBorder_IsRefusedBeforeAnyMatch_InEveryMember()
    {
        string[] docs = ["ACGT", "ACGT", "TTGA"];
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        var tally = new Tally();
        CollectionChecks.ExpectWalksRefused(tally, mc.Index, '#', "GT#AC", 2, StrandMode.Forward, Dna, "forward", "F1 b, Forward");
        CollectionChecks.ExpectWalksRefused(tally, mc.Index, '#', "GT#AC", 2, StrandMode.Both, Dna, "complement", "F1 b, Both: '#' has no complement, which is refused first");
        Assert.That(tally.Cases, Is.EqualTo(2));
        Assert.That(tally.Differences, Is.Zero, tally.First);

        // the message names the letter, where it stands and the strand
        var ms = new MsStrandListSink([]);
        ArgumentException e = Assert.Throws<ArgumentException>(() => mc.Index.StreamMatchingStatistics("GT#AC", StrandMode.Forward, Dna, ref ms))!;
        Assert.That(e.ParamName, Is.EqualTo("query"));
        Assert.That(e.Message, Does.Contain("'#'").And.Contain("index 2").And.Contain("forward strand"));

        // the reverse strand: a separator R, the query holds Y at index 2 whose complement is R
        using MemoryCollection r = MemoryCollection.Of(["ACGT", "ACGT", "TTGA"], 'R');
        var sink = new MatchCountSink();
        e = Assert.Throws<ArgumentException>(() => r.Index.FindMaximalExactMatches("ACYGT", 3, StrandMode.Reverse, Dna, ref sink))!;
        Assert.That(e.ParamName, Is.EqualTo("query"));
        Assert.That(e.Message, Does.Contain("'Y'").And.Contain("index 2").And.Contain("reverse strand").And.Contain("'R'"));
        e = Assert.Throws<ArgumentException>(() => r.Index.FindMaximalUniqueMatches("ACYGT", 3, StrandMode.Both, Dna, MumUniqueness.Both, ref sink))!;
        Assert.That(e.Message, Does.Contain("'Y'").And.Contain("index 2").And.Contain("reverse strand"));
        e = Assert.Throws<ArgumentException>(() => r.Index.FindMaximalUniqueMatches("ARYGT", 3, StrandMode.Both, Dna, MumUniqueness.Both, ref sink))!;
        Assert.That(e.Message, Does.Contain("'R'").And.Contain("index 1").And.Contain("forward strand"), "Both: the forward strand is checked first");
        Assert.That(sink.Matches, Is.Zero, "nothing was walked");

        // two occurrences of the letter: the first is named, in every walk
        e = Assert.Throws<ArgumentException>(() => r.Index.FindMaximalExactMatches("ARCRG", 3, StrandMode.Forward, Dna, ref sink))!;
        Assert.That(e.Message, Does.Contain("'R'").And.Contain("index 1").And.Contain("forward strand"));
        e = Assert.Throws<ArgumentException>(() => r.Index.FindMaximalUniqueMatches("AYCYG", 3, StrandMode.Reverse, Dna, MumUniqueness.Reference, ref sink))!;
        Assert.That(e.Message, Does.Contain("'Y'").And.Contain("index 1").And.Contain("reverse strand"));
        var statistics = new MsStrandListSink([]);
        e = Assert.Throws<ArgumentException>(() => r.Index.StreamMatchingStatistics("AYCYG", StrandMode.Both, Dna, ref statistics))!;
        Assert.That(e.Message, Does.Contain("'Y'").And.Contain("index 1").And.Contain("reverse strand"));
        e = Assert.Throws<ArgumentException>(() => r.Index.StreamMatchingStatistics("RCRG", StrandMode.Forward, Dna, ref statistics))!;
        Assert.That(e.Message, Does.Contain("'R'").And.Contain("index 0").And.Contain("forward strand"), "a query that starts with the separator");
        e = Assert.Throws<ArgumentException>(() => r.Index.StreamMatchingStatistics("ACGR", StrandMode.Both, Dna, ref statistics))!;
        Assert.That(e.Message, Does.Contain("'R'").And.Contain("index 3").And.Contain("forward strand"), "a query that ends with the separator");
    }

    [Test]
    public void TheWalks_DoNotRefuse_AQueryThatHoldsTheComplementOfTheSeparator_OnTheForwardStrand_AndEqualTheOracle()
    {
        // Forward walks the query as it is: Y is a letter of the documents, and R is only the separator
        string[] docs = ["ACYGT", "GTYAC", "TTYGA"];
        using MemoryCollection mc = MemoryCollection.Of(docs, 'R');
        var tally = new Tally();
        CollectionChecks.Walks(tally, mc.Index, mc.Layout, ["ACY", "CYG", "GTYAC", "YYY", "ACYGTYAC"], 0, 2, "queries with Y over the separator R");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(0));
        foreach (string query in new[] { "ACY", "GTYAC" })
        {
            var events = new List<StrandMatchingStatistic>();
            var sink = new MsStrandListSink(events);
            mc.Index.StreamMatchingStatistics(query, StrandMode.Forward, Dna, ref sink);
            Assert.That(events, Has.Count.EqualTo(query.Length), query + ": the walk went through");
        }
    }

    [Test]
    public void TheChecksOfAWalk_AreInTheOrder_NullAlphabet_Mode_Complement_Separator_ThenTheLegacyRefusal()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGT", "GGAC", "TTYA"], 'R');
        var ms = new MsStrandListSink([]);
        var seedSink = new SeedListSink([]);
        Assert.That(Assert.Throws<ArgumentNullException>(() => mc.Index.StreamMatchingStatistics("ARY", StrandMode.Both, null!, ref ms))!.ParamName, Is.EqualTo("alphabet"), "a null alphabet first");
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => mc.Index.StreamMatchingStatistics("ARY", (StrandMode)7, Dna, ref ms))!.ParamName, Is.EqualTo("mode"), "then the mode");
        ArgumentException e = Assert.Throws<ArgumentException>(() => mc.Index.StreamMatchingStatistics("YZ", StrandMode.Reverse, Dna, ref ms))!;
        Assert.That(e.Message, Does.Contain("'Z'").And.Contain("complement"), "then the complement: Y would be refused for the separator, but Z has no complement and is met first in the order of the checks");
        var found = new MatchCountSink();
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            Assert.That(Assert.Throws<ArgumentException>(() => mc.Index.StreamMatchingStatistics("YZ", mode, Dna, ref ms))!.Message, Does.Contain("'Z'").And.Contain("complement"), $"{mode}: statistics");
            Assert.That(Assert.Throws<ArgumentException>(() => mc.Index.FindMaximalExactMatches("YZ", 1, mode, Dna, ref found))!.Message, Does.Contain("'Z'").And.Contain("complement"), $"{mode}: MEM");
            Assert.That(Assert.Throws<ArgumentException>(() => mc.Index.FindMaximalUniqueMatches("YZ", 1, mode, Dna, MumUniqueness.Both, ref found))!.Message, Does.Contain("'Z'").And.Contain("complement"), $"{mode}: MUM");
            Assert.That(Assert.Throws<ArgumentException>(() => mc.Index.CreateSeedFinder(new SeedOptions(1)).Find("YZ", mode, Dna, ref seedSink))!.Message, Does.Contain("'Z'").And.Contain("complement"), $"{mode}: seeds");
        }

        e = Assert.Throws<ArgumentException>(() => mc.Index.StreamMatchingStatistics("AY", StrandMode.Reverse, Dna, ref ms))!;
        Assert.That(e.Message, Does.Contain("'Y'").And.Contain("index 1").And.Contain("reverse strand"), "then the separator");
        e = Assert.Throws<ArgumentException>(() => mc.Index.StreamMatchingStatistics("RZ", StrandMode.Forward, Dna, ref ms))!;
        Assert.That(e.Message, Does.Contain("'R'").And.Contain("index 0").And.Contain("forward strand"), "Forward needs no complement: Z is no refusal, the separator is");

        // a legacy collection has no separator: the argument errors that exist stay, then the legacy refusal; no refusal for a letter
        using MemoryCollection legacy = MemoryCollection.Of(["ACGT", "GGAC", "TTYA"], null);
        foreach (StrandMode mode in CollectionChecks.Modes)
        {
            Assert.Throws<NotSupportedException>(() => legacy.Index.StreamMatchingStatistics("ARY", mode, Dna, ref ms), $"{mode}: the container is what is refused, not a letter of the query");
        }

        e = Assert.Throws<ArgumentException>(() => legacy.Index.StreamMatchingStatistics("YZ", StrandMode.Reverse, Dna, ref ms))!;
        Assert.That(e.ParamName, Is.EqualTo("query"));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the seed finder of the collection

    [Test]
    public void CreateSeedFinder_ReturnsTheFinderOfTheCollection_ASealedPublicClassWithTheOptionsAndTheTwoFinds()
    {
        System.Reflection.MethodInfo create = typeof(CollectionIndex).GetMethod(nameof(CollectionIndex.CreateSeedFinder))!;
        Type finder = create.ReturnType;
        Assert.That(finder.Name, Is.EqualTo("CollectionSeedFinder"), "the seeds of a collection are found by a finder of the collection");
        Assert.That(finder.IsPublic && finder.IsSealed, Is.True);
        Assert.That(finder.Namespace, Is.EqualTo("SuffixTree.Esa"));
        Assert.That(finder.GetProperty("Options")?.PropertyType, Is.EqualTo(typeof(SeedOptions)));
        Assert.That(finder.GetMethods().Count(m => m.Name == "Find" && m.IsGenericMethodDefinition), Is.EqualTo(2), "Find(query, ref sink) and Find(query, mode, alphabet, ref sink)");
        Assert.That(typeof(CollectionIndex).GetMethods().Count(m => m.Name == nameof(CollectionIndex.Locate)), Is.GreaterThanOrEqualTo(3), "the seeds are located by the collection");
    }

    [Test]
    public void TheSeedFinderOfTheCollection_RefusesAQueryThatHoldsTheSeparator_OnTheStrandsItSearches_AndKeepsTheOtherChecks()
    {
        using MemoryCollection mc = MemoryCollection.Of(["ACGT", "ACGT", "TTGA"], '#');
        var finder = mc.Index.CreateSeedFinder(new SeedOptions(2));
        var seeds = new SeedListSink([]);
        ArgumentException e = Assert.Throws<ArgumentException>(() => finder.Find("GT#AC", StrandMode.Forward, Dna, ref seeds))!;
        Assert.That(e.ParamName, Is.EqualTo("query"));
        Assert.That(e.Message, Does.Contain("'#'").And.Contain("index 2").And.Contain("forward strand"));
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            e = Assert.Throws<ArgumentException>(() => finder.Find("GT#AC", mode, Dna, ref seeds))!;
            Assert.That(e.ParamName, Is.EqualTo("query"));
            Assert.That(e.Message, Does.Contain("'#'").And.Contain("complement"), $"{mode}: the letter that no table knows is refused for its complement first");
        }

        Assert.That(Assert.Throws<ArgumentException>(() => finder.Find("GT#AC", ref seeds))!.ParamName, Is.EqualTo("query"), "the forward-only Find checks the forward strand");
        Assert.That(Assert.Throws<ArgumentNullException>(() => finder.Find("GTAC", StrandMode.Both, null!, ref seeds))!.ParamName, Is.EqualTo("alphabet"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => finder.Find("GTAC", (StrandMode)9, Dna, ref seeds))!.ParamName, Is.EqualTo("mode"));
        Assert.That(Assert.Throws<ArgumentException>(() => finder.Find("GTZ#", StrandMode.Reverse, Dna, ref seeds))!.Message, Does.Contain("'Z'").And.Contain("complement"), "the complement is checked before the separator");

        // the letter that a reverse complement turns into the separator: R and Y
        using MemoryCollection r = MemoryCollection.Of(["ACGT", "ACGT", "TTGA"], 'R');
        var finderR = r.Index.CreateSeedFinder(new SeedOptions(2) { MinOccurrences = 2 });
        Assert.That(finderR.Options.MinLength, Is.EqualTo(2));
        Assert.That(finderR.Options.MinOccurrences, Is.EqualTo(2), "the options are those of the finder of S3.5");
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            Assert.That(Assert.Throws<ArgumentException>(() => finderR.Find("YZ", mode, Dna, ref seeds))!.Message, Does.Contain("'Z'").And.Contain("complement"), $"{mode}: the complement is checked before the separator");
            Assert.That(Assert.Throws<ArgumentNullException>(() => finderR.Find("ACGT", mode, null!, ref seeds))!.ParamName, Is.EqualTo("alphabet"), $"{mode}: a null alphabet");
        }

        ArgumentException reverse = Assert.Throws<ArgumentException>(() => finderR.Find("ACYGT", StrandMode.Reverse, Dna, ref seeds))!;
        Assert.That(reverse.Message, Does.Contain("'Y'").And.Contain("index 2").And.Contain("reverse strand"));
        Assert.That(Assert.Throws<ArgumentException>(() => finderR.Find("ACYGT", StrandMode.Both, Dna, ref seeds))!.Message, Does.Contain("reverse strand"));
        Assert.That(seeds.List, Is.Empty, "nothing was found by a refused call");

        // the forward-only Find searches the forward strand only: the query is not refused for the letter whose complement is the separator
        finderR.Find("ACYGT", ref seeds);
        finderR.Find("ACYGT", StrandMode.Forward, Dna, ref seeds);
        Assert.That(seeds.List.Count, Is.EqualTo(2 * SmemByDefinition.Hits(r.Layout.Text, "ACYGT", 2).Count), "the two calls found the seeds of the oracle");
    }

    [Test]
    public void TheSeedFinderOfTheCollection_IsGatedLikeTheCollection_ADisposedTreeIsRefusedBeforeAnyArgument()
    {
        var mc = MemoryCollection.Of(["ACGT", "GGAC"], '#');
        var finder = mc.Index.CreateSeedFinder(new SeedOptions(2));
        var seeds = new SeedListSink([]);
        finder.Find("ACGT", StrandMode.Both, Dna, ref seeds);
        Assert.That(seeds.List, Is.Not.Empty);
        mc.Dispose();
        Assert.Throws<ObjectDisposedException>(() => finder.Find("ACGT", StrandMode.Both, Dna, ref seeds));
        Assert.Throws<ObjectDisposedException>(() => finder.Find("ACGT", ref seeds));
        Assert.Throws<ObjectDisposedException>(() => finder.Find("AC#GT", StrandMode.Both, null!, ref seeds), "the gate comes before the arguments, as in the members of the collection");
        Assert.Throws<ObjectDisposedException>(() => finder.Find("AC#GT", ref seeds));
        Assert.Throws<ObjectDisposedException>(() => mc.Index.CreateSeedFinder(new SeedOptions(2)));
    }

    [Test]
    public void TheSeedsOfTheCollection_AreLocated_ByTheCollection_AndEqualTheOracle_ForEverySeparatorOfTheTable()
    {
        var tally = new Tally();
        using var dir = new TempDir();
        foreach (char separator in TableLetters)
        {
            string[] docs = CollectionStreams.Sanitize(["ACGTYRKMSWNBVDHAC", "GTACCA", "ACGT", "TTGA"], separator);
            (MemoryCollection memory, ContainerCollection container) = Both(dir, docs, separator, "seed" + separator);
            using (memory)
            using (container)
            {
                string[] queries = ["ACGT", "GTAC", "TTGAC", "CCAAC", .. CollectionStreams.SeparatorQueries(docs, separator, 0)];
                CollectionChecks.Walks(tally, memory.Index, memory.Layout, queries, 0, 2, $"seeds '{separator}' [memory]");
                CollectionChecks.Walks(tally, container.Index, container.Layout, queries, 0, 3, $"seeds '{separator}' [container]");
            }
        }

        Assert.That(tally.Differences, Is.Zero, tally.First);
    }

    // ---------------------------------------------------------------------------------------------------------------------------- a legacy collection

    [Test]
    public void ALegacyCollection_HasNoSeparator_ANoLetterIsRefused_AndTheReverseStrandIsSearchedOverTheWholeText()
    {
        // R and Y are letters of the documents: nothing is refused, the counts are those of the border-filtered scan of each document
        string[] docs = ["ARCR", "GRRY", "CRYR", "CYRA"];
        var tally = new Tally();
        using var dir = new TempDir();
        using MemoryCollection mc = MemoryCollection.Of(docs, null);
        using ContainerCollection cc = ContainerCollection.Of(dir, docs, null, 5, "legacyR");
        string[] patterns = ["R", "Y", "RY", "YR", "AY", "YC", "#", "R#", "#R", "ARC", "GY", "RR", "YA"];
        CollectionChecks.CountAndLocate(tally, mc.Index, mc.Layout, patterns, 0, "legacy [memory]");
        CollectionChecks.ListingAndCounting(tally, mc.Index, mc.Layout, patterns, 0, "legacy [memory]");
        CollectionChecks.CountAndLocate(tally, cc.Index, cc.Layout, patterns, 0, "legacy [container]");
        CollectionChecks.ListingAndCounting(tally, cc.Index, cc.Layout, patterns, 0, "legacy [container]");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        foreach (CollectionIndex index in new[] { mc.Index, cc.Index })
        {
            Assert.That(index.IsLegacy, Is.True);
            Assert.That(index.LongCount("R", StrandMode.Forward, Dna), Is.EqualTo(7));
            Assert.That(index.LongCount("Y", StrandMode.Forward, Dna), Is.EqualTo(3));
            Assert.That(index.LongCount("Y", StrandMode.Reverse, Dna), Is.EqualTo(7), "the reverse complement of Y is R: the letters R of the documents, none refused and none dropped");
            Assert.That(index.LongCount("R", StrandMode.Reverse, Dna), Is.EqualTo(3));
            Assert.That(index.LongCount("#", StrandMode.Forward, Dna), Is.Zero, "a legacy collection has no separator letter: no refusal of '#'");
        }
    }

    [Test]
    public void ALegacyCollection_RefusesTheWalksAsBefore_WhateverTheLettersOfTheQuery()
    {
        using MemoryCollection legacy = MemoryCollection.Of(["ACGT", "GGAC", "TTYA"], null);
        var ms = new MsStrandListSink([]);
        var sink = new MatchCountSink();
        var seeds = new SeedListSink([]);
        foreach (string query in new[] { "ACGT", "ARY", "A#C", "RYRY" })
        {
            Assert.Throws<NotSupportedException>(() => legacy.Index.StreamMatchingStatistics(query, StrandMode.Forward, Dna, ref ms), query);
            Assert.Throws<NotSupportedException>(() => legacy.Index.FindMaximalExactMatches(query, 1, StrandMode.Forward, Dna, ref sink), query);
            Assert.Throws<NotSupportedException>(() => legacy.Index.FindMaximalUniqueMatches(query, 1, StrandMode.Forward, Dna, MumUniqueness.Both, ref sink), query);
        }

        Assert.Throws<NotSupportedException>(() => legacy.Index.CreateSeedFinder(new SeedOptions(2)));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- the members that read the text without the letters

    [Test]
    public void KCommon_TheCountingPass_AndTheDocumentMap_DoNotSeeTheSeparatorLetter_ForEverySeparatorOfTheTable()
    {
        var tally = new Tally();
        using var dir = new TempDir();
        int round = 0;
        foreach (char separator in TableLetters)
        {
            // the documents hold the complement of the separator and every other letter of the table: the border is not told by its letter
            string[] docs = CollectionStreams.Sanitize(["ACGTYRKMSWNBVDHAC", "GTACGTYRKMSWNBVDH", "TTYRKMACGT", "ACGTYRKM"], separator);
            using MemoryCollection mc = MemoryCollection.Of(docs, separator);
            CollectionChecks.KCommon(tally, mc.Index, docs, againstCore: true, $"k-common, separator '{separator}' [memory]");
            using ContainerCollection cc = ContainerCollection.Of(dir, docs, separator, round++, "kcl" + round);
            CollectionChecks.KCommon(tally, cc.Index, docs, againstCore: false, $"k-common, separator '{separator}' [container]");
            foreach (string pattern in new[] { "ACGT", "YR", "KM", "TY", "C" }.Where(p => !p.Contains(separator)))
            {
                long forward = mc.Index.LongCount(pattern, StrandMode.Forward, Dna);
                if (CollectionsByDefinition.Hits(mc.Layout, pattern, OracleStrandMode.Forward, OracleAlphabet.Dna).Count != forward) tally.Differ($"separator '{separator}' pattern '{pattern}': the forward count {forward} differs from the oracle");
                if (cc.Index.CountDocuments(pattern, StrandMode.Forward, Dna) != mc.Index.CountDocuments(pattern, StrandMode.Forward, Dna)) tally.Differ($"separator '{separator}' pattern '{pattern}': the container counts other documents than the memory");
            }
        }

        Assert.That(tally.Differences, Is.Zero, tally.First);
    }
}
