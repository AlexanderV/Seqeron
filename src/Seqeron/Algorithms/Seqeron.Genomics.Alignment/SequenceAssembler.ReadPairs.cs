namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Read-pair placement and end-to-end scaffold links (SSPACE-Basic)

    /// <summary>
    /// Places both mates of every read pair on the contigs with the Bowtie 2 placement model of
    /// <see cref="AlignRead"/> and returns the pairs whose two mates are placed, as <see cref="ReadPairPlacement"/> records
    /// (the input of <see cref="BuildScaffoldLinks"/>). SSPACE-Basic maps every library with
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
        foreach (var (read1, read2) in pairs)
        {
            if (read1 is null || read2 is null)
                throw new ArgumentException("Pairs must not contain null mates.", nameof(pairs));
            if (PlaceMate(contexts, read1, options, uniqueOnly) is not { } m1 ||
                PlaceMate(contexts, read2, options, uniqueOnly) is not { } m2)
                continue;
            result.Add(new ReadPairPlacement(
                m1.Contig, m1.Start, m1.Length, m1.Reverse, m2.Contig, m2.Start, m2.Length, m2.Reverse,
                m1.Bases, m2.Bases));
        }

        return result;
    }

    private static (int Contig, int Start, int Length, bool Reverse, string Bases)? PlaceMate(
        PlacementContext[] contexts, string read, ReadPlacementOptions options, bool uniqueOnly)
    {
        if (read.Length == 0)
            return null;
        (int Contig, GappedHit Hit)? best = null;
        int hitContigs = 0;
        bool second = false;
        for (int c = 0; c < contexts.Length; c++)
        {
            if (PlaceReadGapped(contexts[c], read, null, 1, true, false, 0, options, out int? secondBest, out _, alwaysSecond: true) is not { } hit)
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
    /// End-to-end SSPACE-Basic scaffolding links from unaligned read pairs: both mates of every pair are placed on
    /// <paramref name="contigs"/> by <see cref="PlaceReadPairs"/> (Bowtie 2 placement model, unique placement as SSPACE's
    /// <c>bowtie -m 1</c>) and the placements are fed to <see cref="BuildScaffoldLinks"/> (all its parameters keep their meaning).
    /// The result can be passed to <see cref="Scaffold(IReadOnlyList{string}, IReadOnlyList{ScaffoldLink}, char, int, bool)"/>.
    /// </summary>
    /// <param name="contigs">Contig sequences.</param>
    /// <param name="pairs">Mate 1 / mate 2 sequences of every read pair.</param>
    /// <param name="insertMean">Library insert size &gt; 0.</param>
    /// <param name="insertSd">Insert size standard deviation.</param>
    /// <param name="minLinks">SSPACE <c>-k</c>.</param>
    /// <param name="maxLinkRatio">SSPACE <c>-a</c>.</param>
    /// <param name="orientation">Library orientation.</param>
    /// <param name="minContigLength">SSPACE <c>-z</c>.</param>
    /// <param name="insertSizeError">SSPACE insert size error fraction.</param>
    /// <param name="maximumLikelihoodGaps">GapEst maximum-likelihood gap size.</param>
    /// <param name="reportStdDev">Fill <see cref="ScaffoldLink.StdDev"/>.</param>
    /// <param name="placement">Placement model (default Bowtie 2 end-to-end).</param>
    /// <param name="uniqueOnly">Bowtie <c>-m 1</c> unique placement (default true).</param>
    public static IReadOnlyList<ScaffoldLink> BuildScaffoldLinksFromPairs(
        IReadOnlyList<string> contigs, IReadOnlyList<(string Read1, string Read2)> pairs,
        double insertMean, double insertSd, int minLinks = 5, double maxLinkRatio = 0.7,
        LibraryOrientation orientation = LibraryOrientation.FR, int minContigLength = 0,
        double? insertSizeError = null, bool maximumLikelihoodGaps = false, bool reportStdDev = false,
        ReadPlacementOptions? placement = null, bool uniqueOnly = true)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        var placements = PlaceReadPairs(contigs, pairs, placement, uniqueOnly);
        return BuildScaffoldLinks(
            contigs.Select(c => c.Length).ToList(), placements, insertMean, insertSd, minLinks, maxLinkRatio,
            orientation, minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev);
    }

    #endregion
}
