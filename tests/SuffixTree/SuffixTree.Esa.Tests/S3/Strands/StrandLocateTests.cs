namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1 and the registered row R15: <see cref="StrandSearch.Locate"/> against the S3.1 oracle (the hits as sets per strand, their strands and coordinates, the order of the groups: forward, then reverse), in memory and over an
/// opened container; and the paging (every <c>skip</c> and every span length equals one call, the pages enumerate every hit once, a negative <c>skip</c>, an empty span, a <c>skip</c> beyond the count).
/// </summary>
[TestFixture]
public class StrandLocateTests
{
    [TestCase(false)]
    [TestCase(true)]
    public void Locate_EqualsOracle_HitsStrandsAndCoordinates(bool rna)
    {
        (Tally memory, Tally container) = StrandCountTests.RunCases(rna, S3Seeds.Default, S3Cases.DefaultCases, StrandSupport.ContainerStride, "default", "locate", StrandSupport.CheckLocate);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(2L * S3Cases.DefaultCases), "the cases with a refused pattern are compared by the count test");
        Assert.That(container.Cases, Is.GreaterThan(0), "a subset of the cases also runs over an opened container");
    }

    [Test]
    public void TheHitsOfAReverseStrandPattern_HaveTheTextIntervalAndThePositionOnTheReverseStrand()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("AACGTT");
        var hits = new StrandHit[4];
        Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 0, hits), Is.EqualTo(2));
        Assert.That(hits[0], Is.EqualTo(new StrandHit(Strand.Forward, 1, 3, 1)));
        Assert.That(hits[1], Is.EqualTo(new StrandHit(Strand.Reverse, 2, 3, 1)), "the text interval [2, 5) of CGT, and the position of ACG on the reverse strand: 6 - (2 + 3) = 1");
        const string palindromeText = "GAATTCAGAATTC";
        using EsaSuffixTree palindromes = StrandSupport.Memory(palindromeText);
        var all = new StrandHit[8];
        int n = palindromes.Locate("GAATTC", StrandMode.Both, StrandAlphabet.Dna, 0, all);
        Assert.That(n, Is.EqualTo(4));
        Assert.That(all.Take(n).Where(h => h.Strand == Strand.Forward).Select(h => (h.TextStart, h.StrandStart)).Order(), Is.EqualTo(new[] { (0L, 0L), (7L, 7L) }));
        Assert.That(all.Take(n).Where(h => h.Strand == Strand.Reverse).Select(h => (h.TextStart, h.StrandStart)).Order(), Is.EqualTo(new[] { (0L, 7L), (7L, 0L) }));
        Assert.That(all.Take(n).All(h => h.Length == 6), Is.True);
    }

    [Test]
    public void TheEmptyPattern_HasNHitsPerStrand_WithTheStrandStartNMinusP()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTA");
        var hits = new StrandHit[12];
        Assert.That(tree.Locate(string.Empty, StrandMode.Both, StrandAlphabet.Dna, 0, hits), Is.EqualTo(10));
        Assert.That(hits.Take(5).Select(h => (h.Strand, h.TextStart, h.Length, h.StrandStart)).OrderBy(h => h.TextStart),
            Is.EqualTo(Enumerable.Range(0, 5).Select(p => (Strand.Forward, (long)p, 0, (long)p))));
        Assert.That(hits.Skip(5).Take(5).Select(h => (h.Strand, h.TextStart, h.Length, h.StrandStart)).OrderBy(h => h.TextStart),
            Is.EqualTo(Enumerable.Range(0, 5).Select(p => (Strand.Reverse, (long)p, 0, 5L - p))));
    }

    [Test]
    public void BothIsTheForwardHitsThenTheReverseHits_WhateverTheEnginesOrderWithinAStrand()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTACGTTACGACGT");
        var hits = new StrandHit[32];
        int n = tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 0, hits);
        Assert.That(n, Is.GreaterThan(4));
        int firstReverse = Array.FindIndex(hits, 0, n, h => h.Strand == Strand.Reverse);
        Assert.That(firstReverse, Is.GreaterThan(0));
        Assert.That(hits.Take(firstReverse).All(h => h.Strand == Strand.Forward), Is.True);
        Assert.That(hits.Skip(firstReverse).Take(n - firstReverse).All(h => h.Strand == Strand.Reverse), Is.True);
        Assert.That(tree.Locate("ACG", StrandMode.Forward, StrandAlphabet.Dna, 0, hits), Is.EqualTo(firstReverse));
        Assert.That(tree.Locate("ACG", StrandMode.Reverse, StrandAlphabet.Dna, 0, hits), Is.EqualTo(n - firstReverse));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- paging (R15)

    private static StrandHit[] Whole(EsaSuffixTree tree, string pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        long count = tree.LongCount(pattern, mode, alphabet);
        var whole = new StrandHit[count + 2];
        int n = tree.Locate(pattern, mode, alphabet, 0, whole);
        Assert.That(n, Is.EqualTo(count));
        return whole[..n];
    }

    [TestCase("ACGTACGTTACGACGTAACGTT", "ACG")]
    [TestCase("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "AAA")]
    [TestCase("GAATTCAGAATTCGAATTCGAATTCAAGAATTC", "GAATTC")]
    [TestCase("ACGT", "ACGT")]
    [TestCase("ACGTTT", "AAA")]
    [TestCase("ACGT", "")]
    public void EverySkipAndEverySpanLength_EqualsOneCall(string text, string pattern)
    {
        using EsaSuffixTree memory = StrandSupport.Memory(text);
        using EsaSuffixTree? file = StrandSupport.Container(text);
        foreach (EsaSuffixTree tree in new[] { memory, file! })
        {
            foreach (StrandMode mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
            {
                StrandHit[] whole = Whole(tree, pattern, mode, StrandAlphabet.Dna);
                foreach (int length in new[] { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 64, 257 })
                {
                    var page = new StrandHit[length];
                    for (long skip = 0; skip <= whole.Length + 2; skip++)
                    {
                        int n = tree.Locate(pattern, mode, StrandAlphabet.Dna, skip, page);
                        long expected = Math.Min(length, Math.Max(0, whole.Length - skip));
                        Assert.That(n, Is.EqualTo(expected), $"{mode} skip {skip} length {length}");
                        Assert.That(page.Take(n), Is.EqualTo(whole.Skip((int)Math.Min(skip, whole.Length)).Take(n)), $"{mode} skip {skip} length {length}");
                    }
                }
            }
        }
    }

    [Test]
    public void PagesTakenOneAfterTheOther_EnumerateEveryHitOnce_AndEqualTheOracle()
    {
        var tally = new Tally();
        foreach (bool rna in new[] { false, true })
        {
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, 1200))
            {
                if (StrandSupport.FirstRefused(c.Alphabet, c.Pattern) >= 0) continue;
                using EsaSuffixTree tree = StrandSupport.Memory(c.Text);
                StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
                IReadOnlyList<OracleHit> oracle = StrandsByDefinition.Locate(c.Text, c.Pattern, OracleStrandMode.Both, c.Alphabet);
                int pageLength = 1 + (int)(c.Index % 5);
                var collected = new List<StrandHit>();
                var page = new StrandHit[pageLength];
                long skip = 0;
                int n;
                do
                {
                    n = tree.Locate(c.Pattern, StrandMode.Both, alphabet, skip, page);
                    collected.AddRange(page.Take(n));
                    skip += pageLength;
                }
                while (n == pageLength);

                tally.Count(1, 1, collected.Count);
                string? difference = StrandSupport.Compare([.. collected], oracle);
                if (difference is not null) tally.Differ($"{c} pages of {pageLength}: {difference}");
            }
        }

        StrandSupport.Report("locate-paging", "default", "Dna+Rna", "memory", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(1500));
    }

    [Test]
    public void ANegativeSkip_IsRefused_AlsoForAnAbsentPattern_AnEmptySpanWritesNothing_ASkipBeyondTheCountWritesNothing()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTACGT");
        var hits = new StrandHit[4];
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, -1, new StrandHit[4]));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.Locate("TTTT", StrandMode.Forward, StrandAlphabet.Dna, -1, new StrandHit[4]), "also when the pattern is absent");
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.Locate("ACG", StrandMode.Reverse, StrandAlphabet.Dna, long.MinValue, new StrandHit[4]));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, -1, Span<StrandHit>.Empty), "also for an empty span, which touches no hit");
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.Locate(string.Empty, StrandMode.Forward, StrandAlphabet.Dna, -7, Span<StrandHit>.Empty));
        Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 0, Span<StrandHit>.Empty), Is.Zero);
        Assert.Throws<ArgumentException>(() => tree.Locate("ACX", StrandMode.Both, StrandAlphabet.Dna, 0, Array.Empty<StrandHit>()), "an empty span still refuses a letter without a complement");
        Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 4, hits), Is.Zero, "the count is 4 (2 forward, 2 reverse)");
        Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, long.MaxValue, hits), Is.Zero);
        Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 3, hits), Is.EqualTo(1));
        Assert.That(tree.Locate("TTTT", StrandMode.Both, StrandAlphabet.Dna, 0, hits), Is.Zero);
    }

    [Test]
    public void TheSkipOfTheSecondStrand_ContinuesAfterTheFirst_WithAndWithoutAForwardHit()
    {
        // the forward strand has no hit: skip 1 skips one reverse hit (a skip that is beyond the forward count must not be taken for the end)
        using EsaSuffixTree tree = StrandSupport.Memory("CGTCGTCGT");
        StrandHit[] whole = Whole(tree, "ACG", StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(whole, Has.Length.EqualTo(3));
        Assert.That(whole.All(h => h.Strand == Strand.Reverse), Is.True);
        var one = new StrandHit[1];
        for (int skip = 0; skip < 3; skip++)
        {
            Assert.That(tree.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, skip, one), Is.EqualTo(1));
            Assert.That(one[0], Is.EqualTo(whole[skip]), $"skip {skip}");
        }

        // two forward hits, then reverse: the page that straddles the border
        using EsaSuffixTree mixed = StrandSupport.Memory("ACGACGCGT");
        StrandHit[] all = Whole(mixed, "ACG", StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(all.Count(h => h.Strand == Strand.Forward), Is.EqualTo(2));
        Assert.That(all, Has.Length.EqualTo(3));
        var straddle = new StrandHit[2];
        Assert.That(mixed.Locate("ACG", StrandMode.Both, StrandAlphabet.Dna, 1, straddle), Is.EqualTo(2));
        Assert.That(straddle, Is.EqualTo(all.Skip(1).Take(2)));
    }

    [Test]
    public void ALongPagePastTheInternalChunk_IsOneCallsAnswer()
    {
        // 1.1 million hits per strand: more than the 2^20 hits that one call of the index widens at a time, so the answer is taken in chunks, and a page of it may start in any of them
        string text = string.Concat(Enumerable.Repeat("AT", 1_100_000));
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        var whole = new StrandHit[2_200_000 + 5];
        Assert.That(tree.Locate("A", StrandMode.Both, StrandAlphabet.Dna, 0, whole), Is.EqualTo(2_200_000));
        IReadOnlyList<OracleHit> oracle = StrandsByDefinition.Locate(text, "A", OracleStrandMode.Both, OracleAlphabet.Dna);
        Assert.That(StrandSupport.Compare(whole.AsSpan(0, 2_200_000), oracle), Is.Null);
        foreach ((long skip, int length) in new[] { (0L, 1_200_000), (1_000_000L, 100_000), (1_048_500L, 200), (1_099_500L, 1_000), (1_100_000L, 1_100_000), (2_199_999L, 10) })
        {
            var page = new StrandHit[length];
            int n = tree.Locate("A", StrandMode.Both, StrandAlphabet.Dna, skip, page);
            Assert.That(n, Is.EqualTo((int)Math.Min(length, 2_200_000 - skip)), $"skip {skip} length {length}");
            Assert.That(page.AsSpan(0, n).SequenceEqual(whole.AsSpan((int)skip, n)), Is.True, $"skip {skip} length {length}");
        }
    }
}
