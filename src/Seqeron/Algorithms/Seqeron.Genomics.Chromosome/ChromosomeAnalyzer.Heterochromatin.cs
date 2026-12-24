namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    #region Heterochromatin

    /// <summary>
    /// Sequence class of a constitutive-heterochromatin region. The human satellites are the families of the T2T-CHM13
    /// centromere annotation (Altemose et al. 2022, Science 376:eabl4178, PMC9233505).
    /// </summary>
    public enum HeterochromatinType
    {
        /// <summary>Alpha satellite, 171 bp (DNA of the centromeres).</summary>
        AlphaSatellite,

        /// <summary>Human satellite 1A, 42 bp.</summary>
        HumanSatellite1A,

        /// <summary>Human satellite 1B, about 3.6 kb.</summary>
        HumanSatellite1B,

        /// <summary>Human satellite 2, diverged (CATTC)n.</summary>
        HumanSatellite2,

        /// <summary>Human satellite 3, (CATTC)n.</summary>
        HumanSatellite3,

        /// <summary>Beta satellite, 68 bp.</summary>
        BetaSatellite,

        /// <summary>Gamma satellite, 220 bp.</summary>
        GammaSatellite,

        /// <summary>Other human satellites: Dfam HSAT4, HSAT5, CER, D20S16, ACRO1, SATR1, SATR2, SST1 and the families found in
        /// CHM13 (Hoyt et al. 2022, Science 376:eabk3112), and the 125-bp satellite DYZ19 of chromosome Y.</summary>
        OtherCentromericSatellite,

        /// <summary>Telomeric repeat at a sequence end.</summary>
        Telomere,

        /// <summary>Tandem-repeat array of none of the families above, only reported on request: satellites of other species, but
        /// also minisatellites, which need not be heterochromatic.</summary>
        UnclassifiedTandemRepeat
    }

    /// <summary>
    /// Region with a sequence of constitutive heterochromatin.
    /// </summary>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based end, exclusive.</param>
    /// <param name="Type">Sequence class.</param>
    /// <param name="RepeatLength">Bases of the region inside repeat copies of that class.</param>
    public readonly record struct HeterochromatinRegion(int Start, int End, HeterochromatinType Type, int RepeatLength)
    {
        /// <summary><c>End − Start</c>.</summary>
        public int Length => End - Start;

        /// <summary>Fraction of the region inside repeat copies.</summary>
        public double RepeatCoverage => RepeatLength / (double)Length;
    }

    /// <summary>
    /// Minimum percent identity for satellite 1A. Higher than <see cref="MinReferenceIdentityPercent"/>, because the AT-rich
    /// part of the satellite 1B unit is 65-72 % identical to it.
    /// </summary>
    private const double MinSatellite1AIdentityPercent = 72.5;

    /// <summary>
    /// Minimum fraction of a region inside its copies. In the satellite 1B unit (3.6 kb) and in some satellite 3 arrays single
    /// pieces resemble another satellite at regular distances; on CHM13 such regions have a coverage below 0.2, the correct ones
    /// one above 0.3.
    /// </summary>
    private const double MinRepeatCoverage = 0.3;

    /// <summary>Longest reference piece in bp. A longer consensus is cut: its pieces in a row are the same alignment.</summary>
    private const int MaxReferencePieceLength = 200;

    /// <summary>Sequence pieces decomposed at a time; at most one monomer is lost at a border.</summary>
    private const int DecompositionChunkLength = 500_000;

    /// <summary>Unit lengths of satellites, "from 5 bp to a few hundred bp" (Saksouk et al. 2015). The upper value is the
    /// recommended maximum of Tandem Repeats Finder.</summary>
    private const int MinSatellitePeriod = 5, MaxSatellitePeriod = 500;

    private static readonly Lazy<(string[] Sequences, HeterochromatinType[] Types)> SatelliteReference = new(LoadSatelliteReference);

    /// <summary>
    /// Finds the regions of constitutive heterochromatin that the sequence shows, and names each by its repeat.
    /// </summary>
    /// <remarks>
    /// <para>Definition: "In most organisms, the bulk of constitutive heterochromatin forms at pericentromeric regions and at
    /// telomeres, and these gene-poor areas are usually made of tandem repetitions, also named satellites, that vary in size
    /// from 5 bp to a few hundred bp" (Saksouk N, Simboeck E, Déjardin J (2015), Epigenetics Chromatin 8:3,
    /// PMC4363358). The position on the chromosome is not used.</para>
    /// <list type="number">
    /// <item>The sequence is split into copies of the alpha-satellite monomers
    /// (<see cref="LoadSuprachromosomalFamilyReference"/>) and the Dfam consensus sequences of the other satellites, on
    /// either strand, by the string decomposition behind <see cref="DecomposeAlphaSatellite"/>. Copies of at least 65 % identity
    /// (72.5 % for satellite 1A) count.</item>
    /// <item>Copies of one class up to <paramref name="maxGap"/> apart form a region. Regions with less than 30 % in copies are
    /// dropped.</item>
    /// <item>The telomeres are those of <see cref="AnalyzeTelomeres"/> with its default settings.</item>
    /// <item>With <paramref name="minUnclassifiedLength"/>, every tandem array of at least that length with units of 5-500 bp in the
    /// rest of the sequence is a region too
    /// (<see cref="RepeatFinder.FindApproximateTandemRepeats(string, TandemRepeatsFinderParameters, int)"/>).</item>
    /// </list>
    /// <para>Against the T2T annotation of the 19 CHM13 chromosomes that were not used to choose the limits, sensitivity and precision
    /// per base are at least 94 % and 98 % for alpha, beta and gamma satellite and satellites 1A, 2 and 3, 98 % and 91 % for satellite
    /// 1B, and 84 % and 80 % for the other satellites.</para>
    /// <para>Heterochromatin is a chromatin state. This method finds the DNA that carries constitutive heterochromatin; facultative
    /// heterochromatin and silenced transposons are not visible in a sequence, and the kinetochore part of an alpha-satellite
    /// array is not heterochromatic. For histone marks see <c>EpigeneticsAnalyzer</c>.</para>
    /// <para>Time grows with the sequence length: several minutes for a human chromosome.</para>
    /// </remarks>
    /// <param name="sequence">DNA sequence (case-insensitive). Null or empty → no regions.</param>
    /// <param name="minRepeatLength">Minimum bases inside repeat copies of a region; telomeres have their own minimum. The default 2 kb
    /// is calibrated on CHM13: it keeps the small gamma-satellite arrays, while most (CATTC)n and satellite 1B islands of chromosome
    /// arms stay below it.</param>
    /// <param name="maxGap">Largest distance in bp between neighbouring copies of a region. The default 5 kb is the merging distance
    /// of the T2T annotation of satellites 2 and 3.</param>
    /// <param name="minUnclassifiedLength">Also report tandem arrays of unknown families of at least this length in bp. Use it for
    /// other species, whose satellites are not among the human consensus sequences. Null: not searched.</param>
    /// <returns>Regions by start position. Regions of different classes can overlap where the repeats alternate.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minRepeatLength"/> or
    /// <paramref name="minUnclassifiedLength"/> &lt; 1, or <paramref name="maxGap"/> &lt; 0.</exception>
    public static IReadOnlyList<HeterochromatinRegion> FindHeterochromatinRegions(
        string sequence,
        int minRepeatLength = 2_000,
        int maxGap = 5_000,
        int? minUnclassifiedLength = null)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(minRepeatLength);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);
        if (minUnclassifiedLength < 1)
            throw new ArgumentOutOfRangeException(nameof(minUnclassifiedLength), minUnclassifiedLength, "Must be positive.");
        if (string.IsNullOrEmpty(sequence))
            return [];

        sequence = SequenceCase.ToUpperAscii(sequence);
        var regions = FindSatelliteCopies(sequence)
            .GroupBy(copy => copy.Type)
            .SelectMany(copies => MergeCopies(copies.Select(c => (c.Start, c.End)), copies.Key, minRepeatLength, maxGap))
            .Concat(FindTelomeres(sequence))
            .ToList();
        if (minUnclassifiedLength is { } minLength)
        {
            var arrays = FindTandemArrays(0, MaskRegions(sequence, regions), MinSatellitePeriod, MaxSatellitePeriod);
            regions.AddRange(MergeCopies(
                arrays.Where(a => a.End - a.Start >= minLength).Select(a => (a.Start, a.End)),
                HeterochromatinType.UnclassifiedTandemRepeat, minLength, maxGap: 0));
        }

        return regions.OrderBy(r => r.Start).ThenBy(r => r.End).ToList();
    }

    /// <summary>Satellite copies in sequence order, found in pieces of <paramref name="chunkLength"/>.</summary>
    internal static IEnumerable<(int Start, int End, HeterochromatinType Type)> FindSatelliteCopies(
        string upperSequence, int chunkLength = DecompositionChunkLength)
    {
        var (references, types) = SatelliteReference.Value;
        int chunks = (int)Math.Ceiling(upperSequence.Length / (double)chunkLength);
        return Enumerable.Range(0, chunks).AsParallel().AsOrdered().SelectMany(chunk =>
        {
            int offset = chunk * chunkLength;
            string piece = upperSequence.Substring(offset, Math.Min(chunkLength, upperSequence.Length - offset));
            return MonomerDecomposer.Decompose(piece, references)
                .Where(b => IsSatelliteCopy(Oriented(piece, b.Start, b.End, b.IsReverseStrand), references[b.Monomer], types[b.Monomer]))
                .Select(b =>
                {
                    // At a gap of the assembly a copy also covers some undetermined bases; they are not part of the repeat.
                    int start = b.Start, end = b.End;
                    while (start < end && !IsDetermined(piece[start])) start++;
                    while (start < end && !IsDetermined(piece[end - 1])) end--;
                    return (offset + start, offset + end, types[b.Monomer]);
                });
        });
    }

    private static bool IsDetermined(char upperBase) => upperBase is 'A' or 'C' or 'G' or 'T';

    private static bool IsSatelliteCopy(string copy, string reference, HeterochromatinType type)
    {
        double minIdentity = type == HeterochromatinType.HumanSatellite1A ? MinSatellite1AIdentityPercent : MinReferenceIdentityPercent;

        // Undetermined bases match nothing, also not those of a consensus.
        return copy.Count(c => c == 'N') <= (1 - minIdentity / 100) * copy.Length && PercentIdentity(copy, reference) >= minIdentity;
    }

    private static IEnumerable<HeterochromatinRegion> MergeCopies(
        IEnumerable<(int Start, int End)> copies, HeterochromatinType type, int minRepeatLength, int maxGap)
    {
        var union = new IntervalUnion();
        foreach (var (start, end) in copies)
            union.Add(start, end);

        return union.MergeWithin(maxGap)
            .Select(region => new HeterochromatinRegion(region.Start, region.End, type, region.Covered))
            .Where(region => region.RepeatLength >= minRepeatLength && region.RepeatCoverage >= MinRepeatCoverage);
    }

    private static IEnumerable<HeterochromatinRegion> FindTelomeres(string sequence)
    {
        var ends = AnalyzeTelomeres("", sequence);
        if (ends.Has5PrimeTelomere)
            yield return Telomere(0, ends.TelomereLength5Prime, ends.RepeatPurity5Prime);
        if (ends.Has3PrimeTelomere)
            yield return Telomere(sequence.Length - ends.TelomereLength3Prime, sequence.Length, ends.RepeatPurity3Prime);

        static HeterochromatinRegion Telomere(int start, int end, double purity) =>
            new(start, end, HeterochromatinType.Telomere, (int)Math.Round(purity * (end - start)));
    }

    private static string MaskRegions(string sequence, List<HeterochromatinRegion> regions) =>
        string.Create(sequence.Length, (sequence, regions), static (masked, state) =>
        {
            state.sequence.CopyTo(masked);
            foreach (var region in state.regions)
                masked[region.Start..region.End].Fill('N');
        });

    private static (string[] Sequences, HeterochromatinType[] Types) LoadSatelliteReference()
    {
        var pieces = LoadSuprachromosomalFamilyReference()
            .Select(r => (r.Sequence, Type: HeterochromatinType.AlphaSatellite))
            .ToList();
        foreach (var (_, values, sequence) in ReadReferenceResource("SatelliteReference.fasta"))
        {
            var type = Enum.Parse<HeterochromatinType>(values["type"]);
            int count = (sequence.Length + MaxReferencePieceLength - 1) / MaxReferencePieceLength;
            for (int i = 0; i < count; i++)
                pieces.Add((sequence[(i * sequence.Length / count)..((i + 1) * sequence.Length / count)], type));
        }

        return (pieces.Select(p => p.Sequence).ToArray(), pieces.Select(p => p.Type).ToArray());
    }

    #endregion
}
