namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes --read-cov-threshold (construction.cpp CoverageFilter)

    /// <summary>
    /// <c>spades.py --read-cov-threshold</c> (<c>construction.read_cov_threshold</c>, stage <c>cqf_filter</c> of <c>common/stages/construction.cpp</c>, ablab/spades v3.15.5): the reads that enter
    /// the de Bruijn graph of a k (and its coverage) are those whose median multiplicity of (k+1)-mers is at least <paramref name="threshold"/>. Multiplicities are counted in the counting quotient
    /// filter of SPAdes over the reads and their reverse complements (only canonical (k+1)-mers, symmetric ntHash, counting stops at the threshold); every read is judged on its own, also a mate
    /// of a pair. Trusted contigs and the contigs of the previous k are not filtered, and the later stages (pair information, mismatch correction) see all reads.
    /// </summary>
    internal static IReadOnlyList<string> SpadesReadCoverageFilter(IReadOnlyList<string> reads, int k, int threshold)
    {
        if (threshold <= 0) return reads;
        int length = k + 1;
        var forward = new List<ulong[]>(reads.Count);        // one digest per window of every read
        var canonical = new List<bool[][]>(reads.Count);
        foreach (string read in reads)
        {
            var (digests, minimal, reverseMinimal) = SpadesSymmetricHashes(read, length);
            forward.Add(digests);
            canonical.Add(new[] { minimal, reverseMinimal });
        }

        // EstimateCardinalityUpperBound over the canonical (k+1)-mers of the reads and their reverse complements, then FillCoverageHistogram
        IEnumerable<ulong> Canonical()
        {
            for (int r = 0; r < forward.Count; r++)
            {
                var digests = forward[r];
                for (int i = 0; i < digests.Length; i++)
                    if (canonical[r][0][i]) yield return digests[i];
                for (int i = digests.Length - 1; i >= 0; i--)        // the reverse complement read: its windows in its own order, the same digests
                    if (canonical[r][1][i]) yield return digests[i];
            }
        }

        var cqf = new SpadesCountingQuotientFilter(SpadesCountingQuotientFilter.QuotientBitsFor(Canonical()));
        foreach (ulong digest in Canonical())
            if (cqf.Count(digest) < (ulong)threshold) cqf.Add(digest);

        var kept = new List<string>(reads.Count);
        for (int r = 0; r < reads.Count; r++)
        {
            var digests = forward[r];
            ulong median = 0;
            if (digests.Length > 0)
            {
                var multiplicities = new ulong[digests.Length];
                for (int i = 0; i < digests.Length; i++) multiplicities[i] = cqf.Count(digests[i]);
                Array.Sort(multiplicities);
                median = multiplicities[multiplicities.Length / 2];        // nth_element at n / 2
            }

            if (median >= (ulong)threshold) kept.Add(reads[r]);
        }

        return kept;
    }

    /// <summary>
    /// <c>SymmetricCyclicHash&lt;NDNASeqHash&gt;</c> (<c>adt/cyclichash.hpp</c>) of every window of <paramref name="length"/> nucleotides of an A/C/G/T read, with <c>IsMinimal</c> of the window and of its reverse complement.
    /// </summary>
    private static (ulong[] Digests, bool[] Minimal, bool[] ReverseMinimal) SpadesSymmetricHashes(string read, int length)
    {
        int n = read.Length - length + 1;
        if (n <= 0) return (Array.Empty<ulong>(), Array.Empty<bool>(), Array.Empty<bool>());
        ReadOnlySpan<ulong> seeds = [0x3c8bfbb395c60474UL, 0x3193c18562a02b4cUL, 0x20323ed082572324UL, 0x295549f54be24456UL];
        var codes = new byte[read.Length];
        for (int i = 0; i < read.Length; i++) codes[i] = (byte)(((read[i] >> 1) ^ (read[i] >> 2)) & 3);

        var digests = new ulong[n];
        var minimal = new bool[n];
        var reverseMinimal = new bool[n];
        ulong fwd = 0, rvs = 0;
        for (int i = 0; i < length; i++)
        {
            fwd = ulong.RotateLeft(fwd, 1) ^ seeds[codes[i]];
            rvs ^= ulong.RotateLeft(seeds[3 - codes[i]], i);
        }

        for (int start = 0; start < n; start++)
        {
            digests[start] = unchecked(fwd + rvs);
            int order = 0;        // the window against its reverse complement
            for (int i = 0; order == 0 && i < length; i++)
                order = codes[start + i] - (3 - codes[start + length - 1 - i]);
            minimal[start] = order <= 0;
            reverseMinimal[start] = order >= 0;
            if (start == n - 1) continue;
            int outgoing = codes[start], incoming = codes[start + length];
            fwd = ulong.RotateLeft(fwd, 1) ^ ulong.RotateLeft(seeds[outgoing], length) ^ seeds[incoming];
            rvs = ulong.RotateRight(rvs, 1) ^ ulong.RotateRight(seeds[3 - outgoing], 1) ^ ulong.RotateLeft(seeds[3 - incoming], length - 1);
        }

        return (digests, minimal, reverseMinimal);
    }

    #endregion
}
