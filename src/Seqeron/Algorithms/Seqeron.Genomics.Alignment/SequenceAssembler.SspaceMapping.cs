namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R19f (F1782-F1784, F1787): SSPACE-Basic read mapping as the script runs it: bowtie -v $gaps -m 1 on contig EDGES only
// (bin/PairingAndScaffolding.pl processContig / mapReadsWithBowtie / readBowtieOneThread / StoreResults / printResultsPairing), verified against the real
// sspace 2.1.1 + bowtie 1.3.1 (tools/review/oracles/B10/sspace_features_real_oracle.py). The Perl source ships in the apt package and was read as text.

/// <summary>The read-pair statistics of SSPACE's <c>.summaryfile.txt</c> ("READ PAIRS STATS") for one library.</summary>
/// <param name="PairsUsed">"Assembled pairs": pairs whose two mates map uniquely, duplicates (same <c>seq1:seq2</c>) once.</param>
/// <param name="SatisfiedWithinContigs">Pairs inside one contig facing each other at a distance within insert ± error.</param>
/// <param name="UnsatisfiedDistanceWithinContigs">Pairs inside one contig facing each other at a distance outside that window.</param>
/// <param name="IllogicalWithinContigs">Pairs inside one contig that do not face each other.</param>
/// <param name="SatisfiedAcrossContigs">Pairs across two contigs whose implied gap is at least −error·insert (the pairs that become links).</param>
/// <param name="UnsatisfiedAcrossContigs">Pairs across two contigs whose implied gap is smaller.</param>
/// <param name="InsertSizePairs">Pairs the insert size statistics are based on (the satisfied and unsatisfied facing pairs inside a contig).</param>
/// <param name="MeanInsertSize">Integer part of the mean observed insert size (0 when there is none).</param>
/// <param name="MedianInsertSize">Median observed insert size as SSPACE computes it (first size whose cumulative count reaches ⌊n/2⌋).</param>
public sealed record SspacePairingStatistics(
    int PairsUsed, int SatisfiedWithinContigs, int UnsatisfiedDistanceWithinContigs, int IllogicalWithinContigs,
    int SatisfiedAcrossContigs, int UnsatisfiedAcrossContigs, int InsertSizePairs, double MeanInsertSize, double MedianInsertSize)
{
    /// <summary>"Total satisfied".</summary>
    public int TotalSatisfied => SatisfiedWithinContigs + SatisfiedAcrossContigs;

    /// <summary>"unsatisfied".</summary>
    public int TotalUnsatisfied => UnsatisfiedDistanceWithinContigs + IllogicalWithinContigs + UnsatisfiedAcrossContigs;
}

/// <summary>Result of <see cref="SequenceAssembler.PlaceReadPairsSspace"/>.</summary>
/// <param name="Placements">The pairs whose two mates both align exactly once, in input order, as <see cref="ReadPairPlacement"/> (bases are the reads as sequenced).</param>
/// <param name="ReadsAligned">"Number of single reads found on contigs": reads with exactly one valid alignment.</param>
/// <param name="PairsFound">Pairs with both mates aligned (before the duplicate filter).</param>
public sealed record SspacePlacementResult(IReadOnlyList<SequenceAssembler.ReadPairPlacement> Placements, int ReadsAligned, int PairsFound);

internal sealed class SspacePairingCollector
{
    public int Both, OkContig, IzIssues, Illogical, OkPairs, ProblemPairs;
    private readonly SortedDictionary<double, int> _track = new();

    public void SameContig(double aStart, double aEnd, double bStart, double bEnd, double insert, double minAllowed)
    {
        double low = insert + minAllowed, up = insert - minAllowed;
        double pet;
        if (aStart > bStart && bStart < bEnd && aStart > aEnd) pet = aStart - bStart;
        else if (bStart > aStart && bStart > bEnd && aStart < aEnd) pet = bStart - aStart;
        else { Illogical++; return; }
        _track[pet] = _track.GetValueOrDefault(pet) + 1;
        if (pet >= low && pet <= up) OkContig++; else IzIssues++;
    }

    public SspacePairingStatistics ToStatistics()
    {
        int total = OkContig + IzIssues;
        int medianBin = total / 2;
        double sumX = 0, median = 0;
        long record = 0;
        foreach (var (size, count) in _track)
            for (int i = 0; i < count; i++)
            {
                record++;
                sumX += size;
                if (record >= medianBin && median == 0) median = size;
            }

        double mean = sumX > 0 && record > 0 ? Math.Truncate(sumX / record) : 0;
        return new SspacePairingStatistics(Both, OkContig, IzIssues, Illogical, OkPairs, ProblemPairs, total, mean, median);
    }
}

/// <summary>Exact Hamming-distance mapper with Bowtie 1's <c>-v n</c> semantics: every (reference, strand, offset) whose window has at most n mismatches and no reference character outside ACGT.</summary>
internal sealed class SspaceReadMapper
{
    private readonly IReadOnlyList<string> _refs;
    private readonly int[][] _bad;
    private readonly int _g;

    public SspaceReadMapper(IReadOnlyList<string> references, int mismatches)
    {
        _refs = references;
        _g = mismatches;
        _bad = new int[references.Count][];
        for (int r = 0; r < references.Count; r++)
        {
            string s = references[r];
            var prefix = new int[s.Length + 1];
            for (int i = 0; i < s.Length; i++)
                prefix[i + 1] = prefix[i] + (s[i] is 'A' or 'C' or 'G' or 'T' ? 0 : 1);
            _bad[r] = prefix;
        }
    }

    /// <summary>Number of valid alignments, counting stops at <paramref name="limit"/>.</summary>
    public int Count(string read, int limit) => Hits(read, limit).Count;

    /// <summary>The valid alignments (reference, 0-based offset, reverse strand), at most <paramref name="limit"/>.</summary>
    public List<(int Ref, int Offset, bool Reverse)> Hits(string read, int limit)
    {
        var hits = new List<(int, int, bool)>();
        if (read.Length == 0) return hits;
        for (int strand = 0; strand < 2; strand++)
        {
            bool reverse = strand == 1;
            string q = reverse ? SequenceAssembler.SspaceReverseComplement(read) : read;
            int pieces = _g + 1, plen = q.Length / pieces;
            if (plen == 0) continue;
            for (int r = 0; r < _refs.Count; r++)
            {
                string t = _refs[r];
                if (t.Length < q.Length) continue;
                HashSet<int>? seen = _g > 0 ? new HashSet<int>() : null;
                for (int pi = 0; pi < pieces; pi++)
                {
                    int ps = pi * plen, pl = pi == pieces - 1 ? q.Length - ps : plen;
                    var piece = q.AsSpan(ps, pl);
                    int from = 0;
                    while (from <= t.Length - pl)
                    {
                        int at = t.AsSpan(from).IndexOf(piece, StringComparison.Ordinal);
                        if (at < 0) break;
                        int occ = from + at;
                        from = occ + 1;
                        int offset = occ - ps;
                        if (offset < 0 || offset + q.Length > t.Length) continue;
                        if (seen is not null && !seen.Add(offset)) continue;
                        if (_bad[r][offset + q.Length] - _bad[r][offset] != 0) continue;
                        int mm = 0;
                        for (int i = 0; i < q.Length && mm <= _g; i++)
                            if (q[i] != t[offset + i]) mm++;
                        if (mm > _g) continue;
                        hits.Add((r, offset, reverse));
                        if (hits.Count >= limit) return hits;
                    }
                }
            }
        }

        return hits;
    }
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// Places read pairs exactly as SSPACE-Basic's pairing step does. (1) A pair is dropped when either mate contains an <c>N</c> (<c>readLibFiles.pl</c>). (2) Every contig longer than
    /// <c>2·(insert·(1+error)+200)+100</c> is replaced for the mapping by its first and last <c>insert·(1+error)+200</c> bases joined by <c>NNN</c> (<c>processContig</c>), so reads from the
    /// middle of a long contig never map and uniqueness is judged on the edges only. (3) Both strands are searched with at most <paramref name="maxMismatches"/> mismatches
    /// (<c>bowtie -v $gaps</c>, no gaps, quality ignored); a read that has more than one valid alignment is suppressed (<c>-m 1</c>). (4) A pair counts when both mates are placed
    /// (<c>readBowtieOneThread</c>); coordinates in the far edge are re-based to the contig (<c>StoreResults</c>, with its floating-point offset when the edge length is not integral).
    /// The duplicate pair filter and the link building are those of <see cref="BuildScaffoldLinks"/> (the placements carry the reads as sequenced).
    /// </summary>
    /// <param name="contigs">Contig sequences (upper-cased as SSPACE does; characters other than ACGT never match).</param>
    /// <param name="pairs">Mate 1 / mate 2 of every pair in the order of the library files.</param>
    /// <param name="insertSize">Library insert size.</param>
    /// <param name="insertSizeError">Library error fraction (<c>min_allowed = −error·insert</c>).</param>
    /// <param name="maxMismatches"><c>-g</c> (0-3).</param>
    /// <param name="edgesOnly">Map to the contig edges only as SSPACE does (default true).</param>
    public static SspacePlacementResult PlaceReadPairsSspace(
        IReadOnlyList<string> contigs, IReadOnlyList<(string Read1, string Read2)> pairs, double insertSize, double insertSizeError,
        int maxMismatches = 0, bool edgesOnly = true)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(pairs);
        if (!(insertSize > 0) || !double.IsFinite(insertSize)) throw new ArgumentOutOfRangeException(nameof(insertSize), insertSize, "Insert size must be positive.");
        if (!(insertSizeError >= 0) || !double.IsFinite(insertSizeError)) throw new ArgumentOutOfRangeException(nameof(insertSizeError), insertSizeError, "Insert size error must be ≥ 0.");
        if (maxMismatches < 0 || maxMismatches > 3) throw new ArgumentOutOfRangeException(nameof(maxMismatches), maxMismatches, "SSPACE -g must be between 0 and 3.");
        RequireNoNullReads(contigs, nameof(contigs));

        double minAllowed = -1 * (insertSizeError * insertSize);
        double upIz = insertSize - minAllowed;
        double lower = upIz + 200;
        double limit = lower * 2 + 100;
        double sub = lower * 2 + 3;
        var trimmed = new string[contigs.Count];
        var upper = new string[contigs.Count];
        for (int c = 0; c < contigs.Count; c++)
        {
            string s = contigs[c].ToUpperInvariant();
            upper[c] = s;
            trimmed[c] = edgesOnly && s.Length > limit
                ? string.Concat(s.AsSpan(0, (int)lower), "NNN", s.AsSpan((int)(s.Length - lower)))
                : s;
        }

        var mapper = new SspaceReadMapper(trimmed, maxMismatches);
        (int Contig, double Start, int Length, bool Reverse, string Seq)? Store(string read)
        {
            var hits = mapper.Hits(read, 2);
            if (hits.Count != 1) return null;
            var (r, offset, reverse) = hits[0];
            double start = offset;
            if (start > lower && upper[r].Length > limit)
                start = upper[r].Length - (sub - start);
            return (r, start, read.Length, reverse, read);
        }

        var placements = new List<ReadPairPlacement>();
        int aligned = 0, found = 0;
        foreach (var (read1, read2) in pairs)
        {
            ArgumentNullException.ThrowIfNull(read1);
            ArgumentNullException.ThrowIfNull(read2);
            string a = read1.ToUpperInvariant(), b = read2.ToUpperInvariant();
            if (a.Contains('N') || b.Contains('N')) continue;
            var m1 = Store(a);
            var m2 = Store(b);
            if (m1 is not null) aligned++;
            if (m2 is not null) aligned++;
            if (m1 is null || m2 is null) continue;
            found++;
            var (c1, s1, l1, r1, q1) = m1.Value;
            var (c2, s2, l2, r2, q2) = m2.Value;
            int i1 = (int)Math.Floor(s1), i2 = (int)Math.Floor(s2);
            placements.Add(new ReadPairPlacement(c1, i1, l1, r1, c2, i2, l2, r2, q1, q2, s1 - i1, s2 - i2));
        }

        return new SspacePlacementResult(placements, aligned, found);
    }
}
