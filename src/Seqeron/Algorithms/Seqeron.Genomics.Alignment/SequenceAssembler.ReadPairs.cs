namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Read-pair placement and end-to-end scaffold links (SSPACE-Basic)

    /// <summary>
    /// Places both mates of every read pair on the contigs with the Bowtie 2 placement model of
    /// <see cref="AlignRead"/> and returns the pairs whose two mates are placed, as <see cref="ReadPairPlacement"/> records
    /// (the input of <see cref="BuildScaffoldLinks"/>). This is the generic placement primitive; SSPACE's own mapping step is
    /// <see cref="PlaceReadPairsSspace"/>, which <see cref="BuildScaffoldLinksFromPairs"/> uses by default. SSPACE-Basic maps every library with
    /// <c>bowtie -v $gaps -m 1 … --suppress 6,7 -f</c> (<c>SSPACE_Basic.pl</c> v2.0, mapping step) and pairs only reads whose
    /// two mates both have an output line (<c>readBowtieOneThread</c>); <c>-m 1</c> suppresses every read with more than one
    /// valid alignment, so with <paramref name="uniqueOnly"/> (default) a mate is placed only when exactly one contig carries a valid
    /// alignment and that alignment has no second-best alignment (<see cref="ReadAlignment.SecondBestScore"/> null). With
    /// <paramref name="uniqueOnly"/> = false the best-scoring alignment is taken (ties: lower contig index).
    /// Index <c>i</c> of the result entries is not preserved: unplaced pairs are dropped.
    /// <para>The placement coordinates are the reference footprint of the alignment (<see cref="ReadAlignment.Position"/>,
    /// <see cref="ReadAlignment.ReferenceEnd"/>) and the mate bases are reported on the contig's forward strand
    /// (<c>Read1</c>/<c>Read2</c>, the strings SSPACE's duplicate-pair filter compares).</para>
    /// <para><b>Deviation:</b> the mapper is the repository's Bowtie 2 end-to-end/local model (Bowtie 2's heuristic search by default since R21b, <see cref="ReadPlacementOptions.Exhaustive"/> = the former exhaustive default), not Bowtie 1's
    /// <c>-v</c> Hamming mode; with <c>ScoreMin</c> chosen for zero edits it is the same set of alignments.</para>
    /// </summary>
    /// <param name="contigs">Contig sequences (non-empty).</param>
    /// <param name="pairs">Mate 1 / mate 2 sequences of every pair, in the library's own orientation as sequenced.</param>
    /// <param name="placement">Placement model (default: Bowtie 2 end-to-end defaults).</param>
    /// <param name="uniqueOnly">Bowtie <c>-m 1</c> (default true).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A contig is empty or a pair has a null mate.</exception>
    public static IReadOnlyList<ReadPairPlacement> PlaceReadPairs(
        IReadOnlyList<string> contigs, IReadOnlyList<(string Read1, string Read2)> pairs,
        ReadPlacementOptions? placement = null, bool uniqueOnly = true)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(pairs);
        var options = placement ?? ReadPlacementOptions.EndToEnd;
        options.Validate();
        var contexts = new PlacementContext[contigs.Count];
        for (int c = 0; c < contigs.Count; c++)
        {
            if (string.IsNullOrEmpty(contigs[c]))
                throw new ArgumentException("Contigs must be non-empty.", nameof(contigs));
            contexts[c] = new PlacementContext(contigs[c], useSeedIndex: true);
        }

        var result = new List<ReadPairPlacement>();
        int ordinal = -1;
        foreach (var (read1, read2) in pairs)
        {
            ordinal++;
            if (read1 is null || read2 is null)
                throw new ArgumentException("Pairs must not contain null mates.", nameof(pairs));
            string name = Bowtie2ReadName(null, ordinal); // both mates of pair i, as bowtie2 -1/-2
            if (PlaceMate(contexts, read1, name, options, uniqueOnly) is not { } m1 ||
                PlaceMate(contexts, read2, name, options, uniqueOnly) is not { } m2)
                continue;
            result.Add(new ReadPairPlacement(
                m1.Contig, m1.Start, m1.Length, m1.Reverse, m2.Contig, m2.Start, m2.Length, m2.Reverse,
                m1.Bases, m2.Bases));
        }

        return result;
    }

    private static (int Contig, int Start, int Length, bool Reverse, string Bases)? PlaceMate(
        PlacementContext[] contexts, string read, string readName, ReadPlacementOptions options, bool uniqueOnly)
    {
        if (read.Length == 0)
            return null;
        (int Contig, GappedHit Hit)? best = null;
        int hitContigs = 0;
        bool second = false;
        for (int c = 0; c < contexts.Length; c++)
        {
            if (PlaceReadGapped(contexts[c], read, null, 1, true, false, 0, options, out int? secondBest, out _, alwaysSecond: true, readName) is not { } hit)
                continue;
            hitContigs++;
            second |= secondBest is not null;
            if (best is null || hit.Score > best.Value.Hit.Score)
                best = (c, hit);
        }

        if (best is null || (uniqueOnly && (hitContigs > 1 || second)))
            return null;
        var (contig, h) = best.Value;
        string upper = SequenceExtensions.ToUpperAscii(read);
        return (contig, h.RefStart, h.RefEnd - h.RefStart, h.Reverse, h.Reverse ? ReverseComplement(upper) : upper);
    }

    /// <summary>
    /// End-to-end SSPACE-Basic scaffolding links from unaligned read pairs, as <c>sspace -x 0</c> computes them for one library:
    /// contigs shorter than <paramref name="minContigLength"/> (<c>-z</c>) are removed before the mapping, both mates of every pair are
    /// mapped by <see cref="PlaceReadPairsSspace"/> (<c>bowtie -v maxMismatches -m 1</c> on the contig edges, pairs with an N dropped)
    /// and the placements are fed to <see cref="BuildScaffoldLinks"/> (all its parameters keep their meaning). The indices of the
    /// returned links refer to <paramref name="contigs"/>. The result can be passed to
    /// <see cref="Scaffold(IReadOnlyList{string}, IReadOnlyList{ScaffoldLink}, char, int, bool)"/>.
    /// <para>Passing a <paramref name="placement"/> selects the generic mode instead: <see cref="PlaceReadPairs"/> with that model on the
    /// whole contigs (<see cref="ReadPlacementOptions.EndToEnd"/> = the Bowtie 2 end-to-end default used before,
    /// <see cref="ReadPlacementOptions.Exhaustive"/>, <see cref="ReadPlacementOptions.Bowtie1Exact"/> = exact matches on whole contigs), with
    /// <paramref name="minContigLength"/> applied to the placed pairs. SSPACE itself does not use these models.</para>
    /// </summary>
    /// <param name="contigs">Contig sequences (non-empty).</param>
    /// <param name="pairs">Mate 1 / mate 2 sequences of every read pair.</param>
    /// <param name="insertMean">Library insert size &gt; 0.</param>
    /// <param name="insertSd">Insert size standard deviation.</param>
    /// <param name="minLinks">SSPACE <c>-k</c>.</param>
    /// <param name="maxLinkRatio">SSPACE <c>-a</c>.</param>
    /// <param name="orientation">Library orientation.</param>
    /// <param name="minContigLength">SSPACE <c>-z</c>.</param>
    /// <param name="insertSizeError">SSPACE insert size error fraction (default <paramref name="insertSd"/>/<paramref name="insertMean"/>).</param>
    /// <param name="maximumLikelihoodGaps">GapEst maximum-likelihood gap size.</param>
    /// <param name="reportStdDev">Fill <see cref="ScaffoldLink.StdDev"/>.</param>
    /// <param name="placement">Null (default): the SSPACE mapping step. Otherwise the placement model of the generic mode.</param>
    /// <param name="uniqueOnly">Bowtie <c>-m 1</c> (default true). False is only possible with a <paramref name="placement"/> model; SSPACE always uses <c>-m 1</c>.</param>
    /// <param name="maxMismatches">SSPACE <c>-g</c> (0-3, default 0); SSPACE mapping only.</param>
    /// <exception cref="ArgumentException"><paramref name="uniqueOnly"/> is false without a placement model, or <paramref name="maxMismatches"/> is given with one; a contig is empty.</exception>
    public static IReadOnlyList<ScaffoldLink> BuildScaffoldLinksFromPairs(
        IReadOnlyList<string> contigs, IReadOnlyList<(string Read1, string Read2)> pairs,
        double insertMean, double insertSd, int minLinks = 5, double maxLinkRatio = 0.7,
        LibraryOrientation orientation = LibraryOrientation.FR, int minContigLength = 0,
        double? insertSizeError = null, bool maximumLikelihoodGaps = false, bool reportStdDev = false,
        ReadPlacementOptions? placement = null, bool uniqueOnly = true, int maxMismatches = 0)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(pairs);
        IReadOnlyList<ReadPairPlacement> placements;
        if (placement is null)
        {
            if (!uniqueOnly)
                throw new ArgumentException("SSPACE maps with bowtie -m 1; uniqueOnly = false needs a placement model.", nameof(uniqueOnly));
            if (!(insertMean > 0) || !double.IsFinite(insertMean))
                throw new ArgumentOutOfRangeException(nameof(insertMean), insertMean, "Insert size must be positive.");
            if (contigs.Any(string.IsNullOrEmpty))
                throw new ArgumentException("Contigs must be non-empty.", nameof(contigs));
            if (pairs.Any(p => p.Read1 is null || p.Read2 is null))
                throw new ArgumentException("Pairs must not contain null mates.", nameof(pairs));
            ArgumentOutOfRangeException.ThrowIfLessThan(minContigLength, 0);
            // SSPACE_Basic.pl removes the contigs below -z before the reads are mapped, so they take no part in -m 1 uniqueness.
            var kept = Enumerable.Range(0, contigs.Count).Where(i => contigs[i].Length >= minContigLength).ToArray();
            var mapped = PlaceReadPairsSspace(
                kept.Select(i => contigs[i]).ToList(), pairs, insertMean, insertSizeError ?? insertSd / insertMean, maxMismatches);
            placements = mapped.Placements.Select(p => p with { Contig1 = kept[p.Contig1], Contig2 = kept[p.Contig2] }).ToList();
        }
        else
        {
            if (maxMismatches != 0)
                throw new ArgumentException("maxMismatches (SSPACE -g) applies to the SSPACE mapping only.", nameof(maxMismatches));
            placements = PlaceReadPairs(contigs, pairs, placement, uniqueOnly);
        }

        return BuildScaffoldLinks(
            contigs.Select(c => c.Length).ToList(), placements, insertMean, insertSd, minLinks, maxLinkRatio,
            orientation, minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev);
    }

    #endregion
}
