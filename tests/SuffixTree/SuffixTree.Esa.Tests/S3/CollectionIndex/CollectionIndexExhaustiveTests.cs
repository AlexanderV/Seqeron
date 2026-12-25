using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>Work package S3.7 at the counts of the rows: 10^5 collections for each correctness test of the plan, the recorded corpus at every setting, the one collection of 60,000 documents against <c>FindLongestCommonSubstrings</c>, the allocation test at 10^5 calls, the 10^4 round trip of containers.</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: 10^5 collections for each correctness test of CollectionIndex, the corpus at every setting, 60,000 documents against FindLongestCommonSubstrings, 10^4 containers (work package S3.7); run with --filter Category=Exhaustive")]
public class CollectionIndexExhaustiveTests
{
    private const int Cases = 100_000;

    [Test]
    public void CountLocate_EqualTheOracle_DocumentOffsetStrand_At1e5() => CollectionStreams.CountAndLocate(Cases, S3Seeds.Exhaustive, "exhaustive", 500);

    [Test]
    public void MsMemMumSmem_PerDocument_EqualTheOracle_At1e5() => CollectionStreams.Walks(Cases, S3Seeds.Exhaustive, "exhaustive", 1_000);

    [Test]
    public void Listing_AndCounting_EqualTheOracle_At1e5() => CollectionStreams.Listing(Cases, S3Seeds.Exhaustive, "exhaustive", 500);

    [Test]
    public void KCommon_EqualsTheOracle_AndFindLongestCommonSubstrings_At1e5() => CollectionStreams.KCommon(Cases, S3Seeds.Exhaustive, "exhaustive", 500);

    [Test]
    public void CountLocate_EqualTheOracle_WithASeparatorThatIsALetterOfTheComplementTable_At1e5() => CollectionStreams.CountAndLocate(Cases, S3Seeds.Exhaustive + 3, "exhaustive-letters", 500, CollectionStreams.TableLetters);

    [Test]
    public void Listing_AndCounting_EqualTheOracle_WithASeparatorThatIsALetterOfTheComplementTable_At1e5() => CollectionStreams.Listing(Cases, S3Seeds.Exhaustive + 3, "exhaustive-letters", 500, CollectionStreams.TableLetters);

    [Test]
    public void MsMemMumSmem_PerDocument_EqualTheOracle_WithASeparatorThatIsALetterOfTheComplementTable_At1e5() => CollectionStreams.Walks(Cases, S3Seeds.Exhaustive + 3, "exhaustive-letters", 1_000, CollectionStreams.TableLetters);

    [Test]
    public void KCommon_EqualsTheOracle_WithASeparatorThatIsALetterOfTheComplementTable_At1e5() => CollectionStreams.KCommon(Cases, S3Seeds.Exhaustive + 3, "exhaustive-letters", 500, CollectionStreams.TableLetters);

    [Test]
    public void RecordedCorpus_OneToThreeReferences_Anchors_AtEverySetting() => CollectionCorpus.Anchors(exhaustive: true, "exhaustive");

    [Test]
    public void LegacyContainer_CountLocate_EqualTheBorderFilterOracle_At1e5() => CollectionStreams.LegacyCountLocate(Cases, S3Seeds.Exhaustive, "exhaustive", 500);

    [Test]
    public void KCommon_At60000Documents_EqualsFindLongestCommonSubstrings()
    {
        var rng = new SplitMix64(0x5337_6000UL);
        string[] docs = [.. Enumerable.Range(0, 60_000).Select(_ => S3Random.Word(rng, "ACGT", rng.NextInt(13)))];
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        KCommonSubstrings k = mc.Index.KCommon();
        Assert.That(k.Documents, Is.EqualTo(60_000));
        foreach (int q in new[] { 1, 2, 3, 30_000, 59_999, 60_000 })
        {
            IReadOnlyList<string> core = global::SuffixTree.SuffixTree.FindLongestCommonSubstrings(docs, q);
            Assert.That(k.Substrings(q), Is.EqualTo(core), $"q = {q}");
            Assert.That(k.Length(q), Is.EqualTo(core.Count == 0 ? 0 : core[0].Length), $"l({q})");
        }
    }

    [Test]
    public void ACollectionOfMoreDocumentsThanTheLocatorCaches_AnswersThroughTheMapsOwnSearch()
    {
        // 4,194,304 empty documents and one of ACGT after them: the text is that many separators and the letters; the lookup of a document goes through the map, not the table of the locator
        const int Empties = 1 << 22;
        string[] docs = new string[Empties + 1];
        Array.Fill(docs, string.Empty, 0, Empties);
        docs[Empties] = "ACGT";
        using MemoryCollection mc = MemoryCollection.Of(docs, '#');
        CollectionIndex index = mc.Index;
        Assert.That(index.Documents.Count, Is.EqualTo(Empties + 1L));
        Assert.That(index.LongCount("ACG", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(2));
        List<CollectionHit> hits = CollectionChecks.LocateAll(index, "ACG", StrandMode.Both, StrandAlphabet.Dna, 1);
        Assert.That(hits.Select(h => (h.Document, h.Offset, h.Strand, h.StrandOffset)).Order(), Is.EqualTo(new[] { (Empties + 0L, 0L, Strand.Forward, 0L), (Empties + 0L, 1L, Strand.Reverse, 0L) }.Order()));
        var listed = new long[4];
        Assert.That(index.ListDocuments("CGT", StrandMode.Both, StrandAlphabet.Dna, 0, listed), Is.EqualTo(1));
        Assert.That(listed[0], Is.EqualTo(Empties));
    }

    [Test]
    public void TheAllocationTest_At1e5Calls_InFiveWindows() => CollectionAllocationTests.Run(100_000, 5, allModes: true);

    [Test]
    public void Generated10000Collections_ContainersAnswerLikeTheMemoryForm()
    {
        using var dir = new TempDir();
        var tally = new Tally();
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Exhaustive + 1, 10_000, 60))
        {
            if (!c.Documents.Any(d => d.Length > 0)) continue;
            char letter = CollectionStreams.SeparatorOf(c.Index);
            string[] documents = CollectionStreams.Sanitize(c.Documents, letter);
            foreach (char? separator in new char?[] { letter, null })
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, documents, separator, (int)c.Index, "rt" + c.Index);
                using MemoryCollection mc = MemoryCollection.Of(documents, separator);
                string[] patterns = [.. c.Patterns, .. CollectionStreams.ExtraPatterns(documents, 0), .. CollectionStreams.SeparatorPatterns(documents, letter, 0)];
                CollectionChecks.CountAndLocate(tally, cc.Index, cc.Layout, patterns, 0, c + " " + separator);
                CollectionChecks.ListingAndCounting(tally, cc.Index, cc.Layout, patterns, 0, c + " " + separator);
                foreach (string p in patterns.Where(p => !p.Contains('#') && !p.Contains('Z') && !p.Contains(letter)))
                {
                    Assert.That(CollectionChecks.LocateAll(cc.Index, p, StrandMode.Both, StrandAlphabet.Dna, 5), Is.EqualTo(CollectionChecks.LocateAll(mc.Index, p, StrandMode.Both, StrandAlphabet.Dna, 5)), $"{c} {separator} '{p}': the container and the memory form give the same hits in the same order");
                }
            }
        }

        CollectionChecks.Report("ContainerRoundTrip", "exhaustive", "container", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
    }
}
