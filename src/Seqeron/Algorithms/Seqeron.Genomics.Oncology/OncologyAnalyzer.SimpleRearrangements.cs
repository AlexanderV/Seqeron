namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Simple inversions, inverted duplications and translocations (gGnome simple), ONCO-SV-001

    // Source: Hadi et al. (2020) Cell 183:197–210, methods text in bioRxiv 836296v2 ("Simple translocations, inverted duplications,
    // and inversions"), and github.com/mskilab-org/gGnome @dc85a56 (GPL-3), function simple(); nothing of it is copied. Reciprocal
    // translocations follow the text, not the program; see docs/algorithms/Oncology/Complex_Rearrangement_Classification.md §5.8.

    /// <summary>Classes of <see cref="DetectSimpleRearrangements"/>.</summary>
    public enum SimpleRearrangementType
    {
        /// <summary>Two overlapping inversion-like junctions, the left one +/+: the segment between them is inverted.</summary>
        Inversion,

        /// <summary>Two overlapping inversion-like junctions, the left one −/−: a segment is duplicated and inserted in inverse orientation.</summary>
        InvertedDuplication,

        /// <summary>A single junction, or a reciprocal pair, between two chromosomes without other translocations.</summary>
        Translocation
    }

    /// <summary>Settings of <see cref="DetectSimpleRearrangements"/>; the defaults are those of gGnome <c>simple()</c>.</summary>
    public sealed record SimpleRearrangementOptions
    {
        /// <summary>Padding on both sides of a translocation breakend; two breakends with touching padded intervals form one locus.</summary>
        public long ReciprocalPaddingBp { get; init; } = 10_000;

        /// <summary>No other kind of junction may lie, or span, within this distance of a translocation breakend.</summary>
        public long TranslocationPaddingBp { get; init; } = 1_000_000;
    }

    /// <summary>A simple rearrangement of one or two junctions.</summary>
    /// <param name="Type">Class.</param>
    /// <param name="Junctions">Input indices, ascending.</param>
    /// <param name="JunctionCopyNumber">Junction copy number (the higher one of a reciprocal translocation).</param>
    /// <param name="FlankCopyNumber">Copy number of the segments joined by an inversion or inverted duplication; null for a translocation.</param>
    public sealed record SimpleRearrangement(
        SimpleRearrangementType Type, IReadOnlyList<int> Junctions, double JunctionCopyNumber, int? FlankCopyNumber);

    /// <summary>
    /// Finds simple inversions, inverted duplications and translocations with the rules of gGnome <c>simple()</c> (Hadi et al. 2020).
    /// An inversion or inverted duplication is a pair of overlapping inversion-like junctions of opposite orientation with the same
    /// junction copy number and equal copy numbers of all joined segments, with no other junction in the region. A translocation is a
    /// single interchromosomal junction or a reciprocal pair, on two chromosomes without other interchromosomal breakends and with no
    /// other junction within 1 Mb.
    /// </summary>
    /// <remarks>
    /// Loose ends are not an input; the program does not look at them either, although the text of the paper excludes them.
    /// </remarks>
    /// <param name="segments">Integer copy-number segments of the genome, without overlaps.</param>
    /// <param name="rearrangements">Junctions, each with <see cref="SomaticRearrangement.JunctionCopyNumber"/>.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <returns>The events, ordered by their lowest junction index.</returns>
    /// <exception cref="ArgumentNullException">a list is null.</exception>
    /// <exception cref="ArgumentException">
    /// a segment or junction is invalid, segments overlap, or a junction has no finite copy number ≥ 0.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">a distance is negative.</exception>
    public static IReadOnlyList<SimpleRearrangement> DetectSimpleRearrangements(
        IReadOnlyList<TotalCopyNumberSegment> segments,
        IReadOnlyList<SomaticRearrangement> rearrangements,
        SimpleRearrangementOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new SimpleRearrangementOptions();
        if (options.ReciprocalPaddingBp < 0 || options.TranslocationPaddingBp < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), "Distances must be ≥ 0.");
        }

        var junctions = NormalizeCopyNumberedRearrangements(rearrangements);
        var profile = GroupCopyNumberSegments(segments);
        return FindInversionPairs(junctions, profile)
            .Concat(FindSimpleTranslocations(junctions, options))
            .OrderBy(e => e.Junctions[0]).ToList();
    }

    private static IEnumerable<SimpleRearrangement> FindInversionPairs(
        IndexedRearrangement[] junctions, Dictionary<string, TotalCopyNumberSegment[]> profile)
    {
        // '-' before '+' at one base: that base is then present twice.
        var candidates = junctions
            .Where(j => j.IsIntrachromosomal && j.Sv.Strand1 == j.Sv.Strand2)
            .Select(j => (Junction: j, Copies: SharedFlankCopyNumber(j)))
            .Where(c => c.Copies is not null)
            .OrderBy(c => c.Junction.Sv.Position1).ThenBy(c => c.Junction.Sv.Strand1 == '-' ? 0 : 1).ToArray();
        for (int i = 0; i < candidates.Length; i++)
        {
            var (left, copies) = candidates[i];
            for (int k = i + 1; k < candidates.Length && candidates[k].Junction.Sv.Position1 <= left.Sv.Position2; k++)
            {
                var right = candidates[k].Junction;
                if (candidates[k].Copies != copies
                    || left.Sv.Strand1 == right.Sv.Strand1
                    || !SameChromosome(left.Sv.Chromosome1, right.Sv.Chromosome1)
                    || left.Sv.JunctionCopyNumber != right.Sv.JunctionCopyNumber
                    || HasThirdJunction(left, right))
                {
                    continue;
                }

                yield return new SimpleRearrangement(
                    left.Sv.Strand1 == '+' ? SimpleRearrangementType.Inversion : SimpleRearrangementType.InvertedDuplication,
                    new[] { Math.Min(left.Index, right.Index), Math.Max(left.Index, right.Index) },
                    left.Sv.JunctionCopyNumber!.Value, copies);
            }
        }

        int? SharedFlankCopyNumber(IndexedRearrangement junction)
        {
            string chromosome = junction.Sv.Chromosome1;
            int? first = SegmentIndexAt(profile, chromosome, junction.Sv.Position1, junction.Sv.Strand1);
            int? second = SegmentIndexAt(profile, chromosome, junction.Sv.Position2, junction.Sv.Strand2);
            return first is { } a && second is { } b && profile[chromosome][a].TotalCopyNumber == profile[chromosome][b].TotalCopyNumber
                ? profile[chromosome][a].TotalCopyNumber
                : null;
        }

        bool HasThirdJunction(IndexedRearrangement left, IndexedRearrangement right)
        {
            long end = Math.Max(left.Sv.Position2, right.Sv.Position2);
            return junctions.Any(j => j.Index != left.Index && j.Index != right.Index
                                      && ShadowOverlaps(j, left.Sv.Chromosome1, left.Sv.Position1, end));
        }
    }

    private static IEnumerable<SimpleRearrangement> FindSimpleTranslocations(IndexedRearrangement[] junctions, SimpleRearrangementOptions options)
    {
        var translocations = junctions.Where(j => !j.IsIntrachromosomal).ToArray();
        var others = junctions.Where(j => j.IsIntrachromosomal).ToArray();
        var byChromosome = translocations.SelectMany(Breakends).ToLookup(b => b.Chromosome, StringComparer.OrdinalIgnoreCase);
        foreach (var junction in translocations.Where(HasNoOtherKindNearby))
        {
            if (!TryGetPartner(junction.Sv.Chromosome1, out var first) || !TryGetPartner(junction.Sv.Chromosome2, out var second) || first != second)
            {
                continue;
            }

            if (first is not { } partnerIndex)
            {
                yield return Describe(junction);
            }
            else if (junction.Index < partnerIndex && HasNoOtherKindNearby(junctions[partnerIndex]))
            {
                yield return Describe(junction, junctions[partnerIndex]);
            }

            // False when the chromosome has breakends of more than a single junction or reciprocal pair.
            bool TryGetPartner(string chromosome, out int? partner)
            {
                var ends = byChromosome[chromosome].OrderBy(b => b.Position).ToArray();
                partner = ends.Length == 2 ? ends[0].Junction + ends[1].Junction - junction.Index : null;
                return ends.Length == 1
                       || ends.Length == 2 && ends[0].Strand != ends[1].Strand
                       && ends[1].Position - ends[0].Position <= (2 * options.ReciprocalPaddingBp) + 1;
            }
        }

        bool HasNoOtherKindNearby(IndexedRearrangement junction) => !Breakends(junction).Any(b => others.Any(o => ShadowOverlaps(
            o, b.Chromosome, b.Position - options.TranslocationPaddingBp, b.Position + options.TranslocationPaddingBp)));

        static SimpleRearrangement Describe(params IndexedRearrangement[] members) => new(
            SimpleRearrangementType.Translocation, members.Select(m => m.Index).ToArray(), members.Max(m => m.Sv.JunctionCopyNumber!.Value), null);
    }

    /// <summary>
    /// True when the "shadow" of a junction (its span, or both breakends of an interchromosomal junction) overlaps the interval.
    /// </summary>
    private static bool ShadowOverlaps(IndexedRearrangement junction, string chromosome, long start, long end)
        => junction.IsIntrachromosomal
            ? SameChromosome(junction.Sv.Chromosome1, chromosome) && junction.Sv.Position1 <= end && start <= junction.Sv.Position2
            : Breakends(junction).Any(b => SameChromosome(b.Chromosome, chromosome) && b.Position >= start && b.Position <= end);

    #endregion
}
