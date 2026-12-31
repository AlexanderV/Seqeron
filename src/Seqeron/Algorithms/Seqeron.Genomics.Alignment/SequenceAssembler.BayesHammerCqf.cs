namespace Seqeron.Genomics.Alignment;

/// <summary>How <see cref="BayesHammerOptions.FilterSingletons"/> decides that a k-mer occurs once.</summary>
public enum BayesHammerSingletonFilter
{
    /// <summary>
    /// The default: the counting quotient filter of <c>spades-hammer</c> 3.15.5 (<c>KMerMultiplicityCounter</c>, <c>ext/src/gqf/gqf.c</c>). Occurrences are counted per
    /// fingerprint (the low bits of the XXH3-64 of the k-mer; their number follows from a HyperLogLog estimate of the distinct k-mers), so a k-mer that occurs once
    /// but shares its fingerprint with another occurrence is kept. The table is sized for one slot per k-mer while counters take about three, so for high-coverage
    /// data it over-fills, the 8-bit block offsets saturate and counts of frequent k-mers are lost; reproduced slot by slot.
    /// </summary>
    CountingQuotientFilter,

    /// <summary>Exact counts per k-mer (the earlier behaviour of the port).</summary>
    Exact,
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// The k-mers of the trimmed reads that the index is built from when singletons are filtered: every k-mer (read orientation) whose count is above one,
    /// together with its reverse complement (<c>HammerFilteringKMerSplitter</c> tests the read orientation only and pushes both strands).
    /// </summary>
    private static HashSet<ulong> HammerNonSingletons(IReadOnlyList<HammerRead> reads, BayesHammerOptions o)
    {
        var kmers = new List<ulong>();
        foreach (var r in reads)
        {
            var rr = r.Clone();
            if (rr.Trim(o.TrimQuality) < HammerK) continue;
            foreach (var (kmer, _, _) in HammerKmers(rr.Seq, rr.Qual)) kmers.Add(kmer);
        }

        var set = new HashSet<ulong>();
        if (kmers.Count == 0) return set;

        if (o.SingletonFilter == BayesHammerSingletonFilter.Exact)
        {
            var counts = new Dictionary<ulong, int>();
            foreach (ulong kmer in kmers)
            {
                System.Runtime.InteropServices.CollectionsMarshal.GetValueRefOrAddDefault(counts, kmer, out _)++;
                System.Runtime.InteropServices.CollectionsMarshal.GetValueRefOrAddDefault(counts, HammerRc(kmer), out _)++;
            }

            foreach (ulong kmer in kmers)
            {
                if (counts[kmer] <= 1) continue;
                set.Add(kmer);
                set.Add(HammerRc(kmer));
            }
        }
        else
        {
            var cqf = new SpadesCountingQuotientFilter(SpadesCountingQuotientFilter.QuotientBitsFor(kmers.SelectMany(k => new[] { HammerHash(k), HammerHash(HammerRc(k)) })));
            foreach (ulong kmer in kmers)
            {
                cqf.Add(HammerHash(kmer));
                cqf.Add(HammerHash(HammerRc(kmer)));
            }

            foreach (ulong kmer in kmers)
            {
                if (cqf.Count(HammerHash(kmer)) <= 1) continue;
                set.Add(kmer);
                set.Add(HammerRc(kmer));
            }
        }

        return set;
    }
}
