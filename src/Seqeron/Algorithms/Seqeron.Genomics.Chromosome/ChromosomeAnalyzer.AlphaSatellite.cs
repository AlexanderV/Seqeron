namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    #region Alpha-satellite records

    /// <summary>
    /// Alpha-satellite (alphoid) detection result.
    /// </summary>
    /// <param name="IsAlphaSatellite">True when alpha-satellite monomers (blocks of the monomer decomposition at least
    /// 65 % identical to a reference consensus monomer, either strand) cover at least half of the sequence.</param>
    /// <param name="PeriodicityScore">Fraction of bases identical to the base <paramref name="BestPeriod"/> positions
    /// upstream, pairs with an N excluded; descriptive, not used for the call. Ungapped, so arrays whose monomers
    /// differ in length score below their monomer identity.</param>
    /// <param name="BestPeriod">Period (166-176 bp) with the highest self-similarity, or 0 when none was measured.</param>
    /// <param name="AtContent">Fraction of A/T among the A/C/G/T bases; descriptive, not used for the call.</param>
    /// <param name="CenpBBoxCount">Number of CENP-B box (17-bp) matches on both strands.</param>
    /// <param name="MonomerCount">Number of alpha-satellite monomers found.</param>
    /// <param name="MonomerCoverage">Fraction of the non-N sequence covered by those monomers.</param>
    /// <param name="MeanMonomerIdentity">Mean percent identity of those monomers to their closest reference consensus;
    /// NaN when there are none.</param>
    public readonly record struct AlphaSatelliteResult(
        bool IsAlphaSatellite,
        double PeriodicityScore,
        int BestPeriod,
        double AtContent,
        int CenpBBoxCount,
        int MonomerCount = 0,
        double MonomerCoverage = 0,
        double MeanMonomerIdentity = double.NaN);

    /// <summary>One monomer of an alpha-satellite array.</summary>
    /// <param name="Start">0-based start in the sequence.</param>
    /// <param name="End">0-based end, exclusive.</param>
    /// <param name="IsReverseStrand">True when the monomer matches the reverse complement of the reference.</param>
    /// <param name="Reference">Closest reference consensus monomer.</param>
    /// <param name="Identity">Percent identity to it (identical columns / alignment columns of the global alignment).</param>
    public readonly record struct AlphaSatelliteMonomer(
        int Start,
        int End,
        bool IsReverseStrand,
        AlphaSatelliteReferenceMonomer Reference,
        double Identity);

    /// <summary>
    /// Higher-order repeat (HOR) structure of an alpha-satellite array.
    /// A HOR is a block of <see cref="MonomersPerUnit"/> distinct ~171 bp monomers that is itself tandemly repeated:
    /// copies of the block are near-identical (inter-HOR) while the monomers within it are divergent (intra-HOR).
    /// McNulty SM, Sullivan BA (2018), PMC6121732: monomers "50-70% identical in sequence are arranged tandemly to form a
    /// HOR unit"; "HOR within a given array are 97-100% identical".
    /// </summary>
    /// <param name="HasHigherOrderStructure">True when the array repeats with a period of two or more monomers.</param>
    /// <param name="MonomersPerUnit">HOR period in monomers: the most frequent distance from a monomer to its next
    /// near-identical copy. 1 when there is no multi-monomer HOR.</param>
    /// <param name="HorUnitLengthBp">Length of one HOR unit in bp: for a decomposed alpha-satellite array the median
    /// distance between the starts of monomers one period apart, for an array split into fixed pieces
    /// <see cref="MonomersPerUnit"/> × monomer length.</param>
    /// <param name="HorCopyNumber">Number of complete units in the array (⌊<see cref="MonomerCount"/> /
    /// <see cref="MonomersPerUnit"/>⌋).</param>
    /// <param name="MonomerCount">Number of monomers the array was split into.</param>
    /// <param name="MeanInterHorIdentity">Mean percent identity between a monomer and its copy one period downstream, over
    /// the monomers whose next near-identical copy is at that distance. NaN when no period was found.</param>
    /// <param name="MeanIntraHorIdentity">Mean pairwise percent identity between the distinct monomers of the first unit
    /// (of all monomers when no period was found). NaN when the unit has a single monomer.</param>
    /// <param name="PeriodSupport">Fraction of the monomers with a possible copy one period downstream whose next
    /// near-identical copy is exactly there: ~1 for a regular array, lower when shorter or longer HOR variants are mixed
    /// in. 0 when no period was found.</param>
    public readonly record struct HorResult(
        bool HasHigherOrderStructure,
        int MonomersPerUnit,
        int HorUnitLengthBp,
        int HorCopyNumber,
        int MonomerCount,
        double MeanInterHorIdentity,
        double MeanIntraHorIdentity,
        double PeriodSupport = 0);

    /// <summary>
    /// Monomer A/B "box" type of an alpha-satellite monomer (McNulty &amp; Sullivan 2018, PMC6121732).
    /// B-type classes are those with the 17-bp CENP-B box (J2, D1, W1–W3, R1); A-type classes have the
    /// pJα box instead (J1, D2, W4, W5, M1, R2).
    /// </summary>
    public enum AlphaSatelliteBoxType
    {
        /// <summary>Neither type could be assigned (not an alpha-satellite monomer).</summary>
        None,
        /// <summary>A-type monomer (pJα box; J1, D2, W4, W5, M1, R2).</summary>
        A,
        /// <summary>B-type monomer (CENP-B box; J2, D1, W1–W3, R1).</summary>
        B
    }

    /// <summary>
    /// Suprachromosomal family (SF) of human alpha satellite, per the Shepelev/Alexandrov
    /// classification (Shepelev et al. 2009, PLOS Genet 5:e1000641; review McNulty &amp; Sullivan
    /// 2018, PMC6121732). SF1/SF2 are dimeric, SF3 pentameric, SF4 monomeric, SF5 irregular. Classes of the older (SF6-SF18) and
    /// archaic (SF01, SF02) families: Altemose et al. 2022, PMC9233505; Logsdon et al. 2024, PMC11062924. SF18 (Pa, Ta) has no
    /// member here because no reusable consensus of its classes is published.
    /// </summary>
    public enum SuprachromosomalFamily
    {
        /// <summary>Not assignable to a single SF.</summary>
        Unknown,
        /// <summary>SF1 (J1·J2) or SF2 (D1·D2): the answer for an A·B dimer when the reference monomers carry only an A/B box
        /// type and no family.</summary>
        Sf1OrSf2Dimeric,
        /// <summary>SF3 — pentameric (W1–W5) live family (e.g. HSA1, 11, 17, X).</summary>
        Sf3,
        /// <summary>SF4 — monomeric, single A-type (M1, also called Ga) class (e.g. acrocentric p-arms, HSA Y).</summary>
        Sf4,
        /// <summary>SF5 — irregular A/B (R1·R2) alternation (older "dead" pericentromeric layer).</summary>
        Sf5,
        /// <summary>SF1 — dimeric J1·J2 (e.g. HSA1, 3, 5, 6, 7, 10, 12, 16, 19).</summary>
        Sf1,
        /// <summary>SF2 — dimeric D1·D2 (e.g. HSA2, 4, 8, 9, 13, 14, 15, 18, 20, 21, 22).</summary>
        Sf2,
        /// <summary>SF6 — monomeric Ha class (V1, "yellow-striped" layer in Shepelev et al. 2009; also HORs of the HSA22 p-arm).</summary>
        Sf6,
        /// <summary>SF7 — monomeric Ka class.</summary>
        Sf7,
        /// <summary>SF8 — dimeric Oa·Na (H1·H2, "olive-green" layer).</summary>
        Sf8,
        /// <summary>SF9 — monomeric Ca class (H3, "red" layer).</summary>
        Sf9,
        /// <summary>SF10 — monomeric Ba class (H3, "red" layer).</summary>
        Sf10,
        /// <summary>SF11 — monomeric Ja class (H3, "red" layer).</summary>
        Sf11,
        /// <summary>SF12 — monomeric Aa class (H4, "grey" layer).</summary>
        Sf12,
        /// <summary>SF13 — monomeric Ia class (H4, "grey" layer).</summary>
        Sf13,
        /// <summary>SF14 — monomeric La class.</summary>
        Sf14,
        /// <summary>SF15 — monomeric Fa class.</summary>
        Sf15,
        /// <summary>SF16 — monomeric Ea class.</summary>
        Sf16,
        /// <summary>SF17 — monomeric Qa class.</summary>
        Sf17,
        /// <summary>SF01 — archaic SF1 (J3–J6), intermediate between SF5 and SF1 (e.g. HSA6 live array, HSA3).</summary>
        Sf01,
        /// <summary>SF02 — archaic SF2 (D3–D9), intermediate between SF5 and SF2 (e.g. HSA20).</summary>
        Sf02
    }

    /// <summary>
    /// One reference alpha-satellite consensus monomer.
    /// </summary>
    /// <param name="Name">Monomer name (e.g. "ALRb", "J1").</param>
    /// <param name="Accession">Database accession or source.</param>
    /// <param name="Sequence">Consensus nucleotide sequence (upper-case, may contain N).</param>
    /// <param name="BoxType">A/B box type of the consensus (A or B).</param>
    /// <param name="Family">Suprachromosomal family of the monomer class, or
    /// <see cref="SuprachromosomalFamily.Unknown"/> when the reference does not resolve it.</param>
    public readonly record struct AlphaSatelliteReferenceMonomer(
        string Name,
        string Accession,
        string Sequence,
        AlphaSatelliteBoxType BoxType,
        SuprachromosomalFamily Family = SuprachromosomalFamily.Unknown);

    /// <summary>
    /// Result of <see cref="AssignSuprachromosomalFamily(string,IReadOnlyList{AlphaSatelliteReferenceMonomer}?)"/>.
    /// </summary>
    /// <param name="IsAlphaSatellite">True when at least one monomer matched the reference above the identity
    /// threshold.</param>
    /// <param name="Family">The assigned suprachromosomal family (or
    /// <see cref="SuprachromosomalFamily.Unknown"/>).</param>
    /// <param name="MonomersPerUnit">The detected HOR period in monomers (1 = no HOR).</param>
    /// <param name="BoxTypePattern">A/B box type of the monomers of the first HOR unit, 5'→3' on the alpha-satellite
    /// strand.</param>
    /// <param name="BestReferenceName">Name of the reference monomer with the single best match
    /// across the array, or null when no monomer matched.</param>
    /// <param name="MeanReferenceIdentity">Mean best-match identity (%) to the reference set over
    /// the array's monomers; NaN when no monomers were assessed.</param>
    /// <param name="FamilySupport">Fraction of the matched monomers whose closest reference belongs to
    /// <paramref name="Family"/>; NaN when the family was not assigned from family-resolved references.</param>
    public readonly record struct SuprachromosomalFamilyResult(
        bool IsAlphaSatellite,
        SuprachromosomalFamily Family,
        int MonomersPerUnit,
        IReadOnlyList<AlphaSatelliteBoxType> BoxTypePattern,
        string? BestReferenceName,
        double MeanReferenceIdentity,
        double FamilySupport = double.NaN);

    #endregion

    #region Alpha-satellite monomers

    /// <summary>
    /// Minimum percent identity of a block to its reference consensus to count as an alpha-satellite monomer.
    /// Calibrated on CHM13v2.0: none of 7580 blocks from random DNA and from the other annotated centromeric sequences
    /// (HSat1-3, beta and gamma satellite, centromeric transition regions) exceeds 62.8 %.
    /// </summary>
    private const double MinReferenceIdentityPercent = 65.0;

    /// <summary>Minimum fraction of the sequence that alpha-satellite monomers must cover (majority).</summary>
    private const double MinMonomerCoverage = 0.5;

    /// <summary>Half-width (bp) of the period window scanned around the 171 bp monomer length.</summary>
    private const int MonomerPeriodTolerance = 5;

    private static readonly string CenpBBoxReverseConsensus = DnaSequence.GetReverseComplementString(CenpBBoxConsensus);

    /// <summary>
    /// Splits an alpha-satellite array into its monomers and names the closest reference consensus of each.
    /// </summary>
    /// <param name="sequence">DNA sequence (case-insensitive); either strand, monomers of any length.</param>
    /// <param name="reference">Reference consensus monomers; defaults to
    /// <see cref="LoadSuprachromosomalFamilyReference"/>.</param>
    /// <param name="minIdentityPercent">Blocks less identical than this to their reference are left out. The default 65
    /// separates alpha satellite from other DNA; 0 returns the complete decomposition.</param>
    /// <returns>Monomers in sequence order; empty for a null or empty sequence.</returns>
    /// <remarks>Exact solution of the string decomposition problem (Dvorkina, Bzikadze &amp; Pevzner 2020,
    /// doi:10.1093/bioinformatics/btaa454): monomer boundaries follow the sequence, so length differences between
    /// monomers (167-172 bp in human arrays) do not accumulate as they do when the array is cut every 171 bp. Time grows
    /// with sequence length × total reference length, memory with their sum.</remarks>
    /// <exception cref="ArgumentException">The reference set is empty or holds an empty sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minIdentityPercent"/> is outside [0, 100].</exception>
    public static IReadOnlyList<AlphaSatelliteMonomer> DecomposeAlphaSatellite(
        string sequence,
        IReadOnlyList<AlphaSatelliteReferenceMonomer>? reference = null,
        double minIdentityPercent = MinReferenceIdentityPercent)
    {
        var references = ValidateReference(reference);
        if (!(minIdentityPercent is >= 0 and <= 100))
            throw new ArgumentOutOfRangeException(nameof(minIdentityPercent), "Identity must be in [0, 100].");
        if (string.IsNullOrEmpty(sequence))
            return [];

        return Decompose(SequenceCase.ToUpperAscii(sequence), references)
            .Where(m => m.Identity >= minIdentityPercent)
            .ToList();
    }

    private static IReadOnlyList<AlphaSatelliteReferenceMonomer> ValidateReference(
        IReadOnlyList<AlphaSatelliteReferenceMonomer>? reference)
    {
        var references = reference ?? LoadSuprachromosomalFamilyReference();
        if (references.Count == 0)
            throw new ArgumentException("Reference monomer set must not be empty.", nameof(reference));
        if (references.Any(r => string.IsNullOrEmpty(r.Sequence)))
            throw new ArgumentException("A reference monomer must have a sequence.", nameof(reference));
        if (references.Any(r => r.Sequence.Length > MonomerDecomposer.MaxMonomerLength))
            throw new ArgumentException(
                $"A reference monomer must not be longer than {MonomerDecomposer.MaxMonomerLength} bases.", nameof(reference));
        return references;
    }

    private static List<AlphaSatelliteMonomer> Decompose(
        string upperSequence, IReadOnlyList<AlphaSatelliteReferenceMonomer> references)
    {
        var sequences = references.Select(r => SequenceCase.ToUpperAscii(r.Sequence)).ToList();
        var monomers = new List<AlphaSatelliteMonomer>();
        foreach (var block in MonomerDecomposer.Decompose(upperSequence, sequences))
        {
            string oriented = Oriented(upperSequence, block.Start, block.End, block.IsReverseStrand);
            monomers.Add(new AlphaSatelliteMonomer(
                block.Start, block.End, block.IsReverseStrand, references[block.Monomer],
                PercentIdentity(oriented, sequences[block.Monomer])));
        }

        return monomers;
    }

    private static string Oriented(string sequence, int start, int end, bool reverse)
    {
        string piece = sequence[start..end];
        return reverse ? DnaSequence.GetReverseComplementString(piece) : piece;
    }

    /// <summary>Identical columns / all columns of the global alignment, in percent. Symbols that are no nucleotide code
    /// are read as N, so that the aligner cannot fold one onto a nucleotide (U+017F 'ſ' to S).</summary>
    private static double PercentIdentity(string a, string b) =>
        SequenceAligner.CalculateStatistics(SequenceAligner.GlobalAlign(NucleotidesOnly(a), NucleotidesOnly(b))).Identity;

    private static string NucleotidesOnly(string upperSequence) => upperSequence.All(IupacHelper.IsNucleotideCode)
        ? upperSequence
        : string.Concat(upperSequence.Select(c => IupacHelper.IsNucleotideCode(c) ? c : 'N'));

    /// <summary>
    /// Tests whether a sequence is alpha satellite: at least half of it must decompose into monomers homologous to a
    /// human alpha-satellite consensus (<see cref="DecomposeAlphaSatellite"/>). Also reports the ~171 bp
    /// periodicity, the AT content and the number of CENP-B boxes.
    /// </summary>
    /// <param name="sequence">DNA sequence to test (case-insensitive, either strand).</param>
    /// <returns>An <see cref="AlphaSatelliteResult"/>; all-zero (NaN identity) for a null or empty sequence.</returns>
    /// <remarks>Periodicity and AT-richness are not evidence of alpha satellite by themselves: human satellite 1A
    /// (42-bp unit, 4 × 42 = 168) and satellite 3 (5-bp unit) are AT-rich and self-similar at 166-176 bp, while
    /// many genuine arrays are below 50 % ungapped self-similarity.</remarks>
    public static AlphaSatelliteResult DetectAlphaSatellite(string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            return new AlphaSatelliteResult(false, 0, 0, 0, 0);

        sequence = SequenceCase.ToUpperAscii(sequence);
        int atCount = sequence.Count(c => c is 'A' or 'T');
        int acgtCount = atCount + sequence.Count(c => c is 'C' or 'G');
        double atContent = acgtCount > 0 ? atCount / (double)acgtCount : 0;
        var (periodicity, period) = MeasureMonomerPeriodicity(sequence);
        int boxCount = FindCenpBBoxes(sequence).Count + FindReverseCenpBBoxes(sequence).Count;

        var monomers = Decompose(sequence, LoadSuprachromosomalFamilyReference())
            .Where(m => m.Identity >= MinReferenceIdentityPercent)
            .ToList();
        int informative = sequence.Length - sequence.Count(c => c == 'N');
        int covered = monomers.Sum(m => m.End - m.Start - sequence.AsSpan(m.Start, m.End - m.Start).Count('N'));
        double coverage = informative > 0 ? covered / (double)informative : 0;

        return new AlphaSatelliteResult(
            monomers.Count > 0 && coverage >= MinMonomerCoverage,
            periodicity, period, atContent, boxCount,
            monomers.Count, coverage, monomers.Count > 0 ? monomers.Average(m => m.Identity) : double.NaN);
    }

    /// <summary>Best ungapped self-similarity at 166-176 bp; pairs with an N are not compared.</summary>
    private static (double Score, int Period) MeasureMonomerPeriodicity(string sequence)
    {
        double bestScore = 0;
        int bestPeriod = 0;
        if (sequence.Length <= AlphaSatelliteMonomerLength + MonomerPeriodTolerance)
            return (bestScore, bestPeriod);

        for (int period = AlphaSatelliteMonomerLength - MonomerPeriodTolerance;
             period <= AlphaSatelliteMonomerLength + MonomerPeriodTolerance; period++)
        {
            int matches = 0, comparisons = 0;
            for (int i = period; i < sequence.Length; i++)
            {
                char current = sequence[i], upstream = sequence[i - period];
                if (current == 'N' || upstream == 'N')
                    continue;
                comparisons++;
                if (current == upstream)
                    matches++;
            }

            double score = comparisons > 0 ? matches / (double)comparisons : 0;
            if (score > bestScore)
            {
                bestScore = score;
                bestPeriod = period;
            }
        }

        return (bestScore, bestPeriod);
    }

    /// <summary>
    /// Finds the start positions (0-based) of all forward-strand CENP-B box matches in a sequence.
    /// The CENP-B box is the 17-bp consensus 5'-YTTCGTTGGAARCGGGA-3' (Masumoto et al. 1989), where
    /// Y = C/T and R = A/G; all other consensus positions must match exactly.
    /// </summary>
    /// <param name="sequence">DNA sequence to scan (case-insensitive).</param>
    /// <returns>0-based start indices of each match, in ascending order.</returns>
    /// <remarks>The box is not palindromic: an array on the reverse strand has its boxes at
    /// <see cref="FindReverseCenpBBoxes"/>.</remarks>
    public static IReadOnlyList<int> FindCenpBBoxes(string sequence) => FindMotifStarts(sequence, CenpBBoxConsensus);

    /// <summary>
    /// Finds the CENP-B boxes on the reverse strand: 0-based forward-strand start positions of the matches of the
    /// reverse complement 5'-TCCCGYTTCCAACGAAR-3', in ascending order.
    /// </summary>
    /// <param name="sequence">DNA sequence to scan (case-insensitive).</param>
    /// <returns>0-based start indices of each match, in ascending order.</returns>
    public static IReadOnlyList<int> FindReverseCenpBBoxes(string sequence) => FindMotifStarts(sequence, CenpBBoxReverseConsensus);

    private static List<int> FindMotifStarts(string sequence, string motif) =>
        MotifFinder.FindDegenerateMotif(sequence, motif, CancellationToken.None).Select(m => m.Position).ToList();

    #endregion

    #region Higher-order repeats

    /// <summary>Minimum percent identity between two monomers to be HOR copies of each other: HOR copies differ by less
    /// than 5 % (PMC11050224; "97-100% identical", PMC6121732).</summary>
    private const double InterHorMinIdentityPercent = 95.0;

    /// <summary>Minimum fraction of the monomers that must recur near-identically for the array to count as a HOR array
    /// (majority). CHM13v2.0: at most 5 % in monomeric arrays.</summary>
    private const double MinRecurringFraction = 0.5;

    private const int IdentityFilterKmer = 5;

    /// <summary>
    /// Detects higher-order repeat (HOR) structure in an alpha-satellite array. The period is the most frequent distance,
    /// in monomers, from a monomer to its next near-identical (≥ 95 %) copy - "HOR unit length is determined by where the
    /// next monomer shows nearly total sequence identity to the first monomer in the HOR" (McNulty &amp; Sullivan 2018,
    /// PMC6121732).
    /// </summary>
    /// <param name="sequence">Alpha-satellite array (case-insensitive, either strand).</param>
    /// <param name="monomerLength">Default 171: a sequence that is alpha satellite is cut at its real monomer boundaries
    /// (<see cref="DecomposeAlphaSatellite"/>); any other sequence, or any other value, is cut into consecutive pieces of
    /// this length, a trailing partial piece being ignored.</param>
    /// <returns>An <see cref="HorResult"/>. For fewer than two monomers, returns a no-structure result
    /// (period 1, copy number = monomer count, NaN identities).</returns>
    /// <remarks>At least half of the monomers that could recur must do so; a period longer than half of the array is not
    /// reported. Real arrays mix HOR variants with deleted or duplicated monomers; the dominant variant is reported
    /// and <see cref="HorResult.PeriodSupport"/> tells how dominant it is.</remarks>
    public static HorResult DetectHigherOrderRepeat(string sequence, int monomerLength = AlphaSatelliteMonomerLength)
    {
        if (monomerLength < 1)
            throw new ArgumentOutOfRangeException(nameof(monomerLength), "Monomer length must be positive.");

        if (string.IsNullOrEmpty(sequence))
            return new HorResult(false, 1, monomerLength, 0, 0, double.NaN, double.NaN);

        string upper = SequenceCase.ToUpperAscii(sequence);
        if (monomerLength == AlphaSatelliteMonomerLength)
        {
            var array = AlphaSatelliteArray(Decompose(upper, LoadSuprachromosomalFamilyReference()));
            int covered = array.Where(m => m.Identity >= MinReferenceIdentityPercent).Sum(m => m.End - m.Start);
            if (covered >= MinMonomerCoverage * upper.Length)
                return DetectHigherOrderRepeat(upper, array);
        }

        var pieces = new string[upper.Length / monomerLength];
        for (int i = 0; i < pieces.Length; i++)
            pieces[i] = upper.Substring(i * monomerLength, monomerLength);
        return DetectHigherOrderRepeat(pieces, period => period * monomerLength);
    }

    private static HorResult DetectHigherOrderRepeat(string upperSequence, List<AlphaSatelliteMonomer> array)
    {
        var monomers = array.Select(m => Oriented(upperSequence, m.Start, m.End, m.IsReverseStrand)).ToArray();
        return DetectHigherOrderRepeat(monomers, period => array.Count <= period
            ? array.Sum(m => m.End - m.Start)
            : (int)Math.Round(StatisticsHelper.Median(
                Enumerable.Range(0, array.Count - period)
                    .Select(i => (double)Math.Abs(array[i + period].Start - array[i].Start)).ToList())));
    }

    /// <summary>
    /// The array proper: blocks from the first to the last alpha-satellite monomer (partial monomers at the ends and
    /// flanking DNA are cut off, interruptions inside are kept), 5'→3' on the strand of the majority of monomers.
    /// </summary>
    private static List<AlphaSatelliteMonomer> AlphaSatelliteArray(List<AlphaSatelliteMonomer> blocks)
    {
        int first = blocks.FindIndex(m => m.Identity >= MinReferenceIdentityPercent);
        if (first < 0)
            return [];

        int last = blocks.FindLastIndex(m => m.Identity >= MinReferenceIdentityPercent);
        var array = blocks.GetRange(first, last - first + 1);
        if (array.Count(m => m.IsReverseStrand) * 2 > array.Count)
            array.Reverse();
        return array;
    }

    private static HorResult DetectHigherOrderRepeat(string[] monomers, Func<int, int> unitLength)
    {
        int count = monomers.Length;
        if (count < 2)
            return new HorResult(false, 1, unitLength(1), count, count, double.NaN, double.NaN);

        // 1) Distance from each monomer to its next near-identical copy, with the identity to that copy.
        var profiles = monomers
            .Select(m => m.Length < IdentityFilterKmer ? null : KmerAnalyzer.CountKmers(m, IdentityFilterKmer))
            .ToArray();
        var distance = new int[count];
        var copyIdentity = new double[count];
        for (int i = 0; i < count; i++)
        {
            for (int k = 1; k <= Math.Min(count / 2, count - 1 - i); k++)
            {
                if (!CanBeNearIdentical(monomers[i], monomers[i + k], profiles[i], profiles[i + k]))
                    continue;
                double identity = PercentIdentity(monomers[i], monomers[i + k]);
                if (identity < InterHorMinIdentityPercent)
                    continue;
                distance[i] = k;
                copyIdentity[i] = identity;
                break;
            }
        }

        // 2) The most frequent distance is the period (the shortest one on a tie), if most monomers recur at all.
        var mode = distance.Where(d => d > 0).GroupBy(d => d)
            .OrderByDescending(g => g.Count()).ThenBy(g => g.Key).FirstOrDefault();
        int period = mode?.Key ?? 1;
        int eligible = count - period;
        if (mode is null || distance.Take(eligible).Count(d => d > 0) < MinRecurringFraction * eligible)
        {
            return new HorResult(false, 1, unitLength(1), count, count, double.NaN, MeanPairwiseIdentity(monomers));
        }

        var support = Enumerable.Range(0, eligible).Where(i => distance[i] == period).ToList();
        return new HorResult(
            period >= 2, period, unitLength(period), count / period, count,
            support.Average(i => copyIdentity[i]),
            MeanPairwiseIdentity(monomers.AsSpan(0, period)),
            support.Count / (double)eligible);
    }

    /// <summary>q-gram lemma: strings within e edits share at least max(m, n) − q + 1 − q·e q-grams.</summary>
    private static int RequiredSharedKmers(int longerLength, int maxEdits) =>
        longerLength - IdentityFilterKmer + 1 - IdentityFilterKmer * maxEdits;

    /// <summary>
    /// Exact filter (<see cref="RequiredSharedKmers"/>): false only
    /// when the identity cannot reach <see cref="InterHorMinIdentityPercent"/>, so no alignment is needed.
    /// </summary>
    private static bool CanBeNearIdentical(
        string a, string b, Dictionary<string, int>? profileA, Dictionary<string, int>? profileB)
    {
        if (profileA is null || profileB is null)
            return true;

        // identity = matches / (matches + edits) and matches <= min(m, n).
        const double editsPerMatch = 100.0 / InterHorMinIdentityPercent - 1;
        int maxEdits = (int)Math.Floor(Math.Min(a.Length, b.Length) * editsPerMatch + 1e-9);
        int required = RequiredSharedKmers(Math.Max(a.Length, b.Length), maxEdits);
        if (required <= 0)
            return true;

        int shared = 0;
        foreach (var (kmer, n) in profileA)
        {
            if (profileB.TryGetValue(kmer, out int m))
                shared += Math.Min(n, m);
        }

        return shared >= required;
    }

    /// <summary>Mean percent identity over all pairs of distinct monomers; NaN for fewer than two.</summary>
    private static double MeanPairwiseIdentity(ReadOnlySpan<string> monomers)
    {
        double sum = 0;
        long pairs = 0;
        for (int i = 0; i < monomers.Length; i++)
        {
            for (int j = i + 1; j < monomers.Length; j++)
            {
                sum += PercentIdentity(monomers[i], monomers[j]);
                pairs++;
            }
        }

        return pairs > 0 ? sum / pairs : double.NaN;
    }

    #endregion

    #region Suprachromosomal-family assignment

    private static readonly Lazy<IReadOnlyList<AlphaSatelliteReferenceMonomer>> BundledReference =
        new(() => LoadReferenceResource("AlphaSatelliteReference.fasta"));

    private static readonly Lazy<IReadOnlyList<AlphaSatelliteReferenceMonomer>> FamilyReference =
        new(() => LoadReferenceResource("AlphaSatelliteFamilyReference.fasta"));

    /// <summary>
    /// Loads the bundled CC0 Dfam alpha-satellite consensus monomers (ALR, ALRa, ALRb). They resolve alpha-satellite
    /// identity and A-type vs B-type monomers, not the suprachromosomal family.
    /// Provenance + CC0 (public-domain) licence: see <c>Resources/README.md</c>.
    /// </summary>
    /// <returns>The three bundled reference consensus monomers.</returns>
    public static IReadOnlyList<AlphaSatelliteReferenceMonomer> LoadBundledAlphaSatelliteReference() => BundledReference.Value;

    /// <summary>
    /// Loads the bundled family-resolved consensus monomers, each with its A/B box type: J1, J2 (SF1), D2, D1 (SF2), W1-W5
    /// (SF3), M1, Ga (SF4), R2, R1 (SF5), four classes of SF01, seven of SF02, and Ha (SF6), Ka (SF7), Oa, Na (SF8), Ca (SF9),
    /// Ba (SF10), Ja (SF11), Aa (SF12), Ia (SF13), La (SF14), Fa (SF15), Ea (SF16), Qa (SF17). Ga and Ha-Qa are the published
    /// consensus monomers of Altemose et al. 2022 (CC BY 4.0), the others are derived from the CC0 T2T-CHM13v2.0 assembly;
    /// derivation, licences and validation: see <c>Resources/README.md</c>.
    /// </summary>
    /// <returns>The 37 consensus monomers.</returns>
    public static IReadOnlyList<AlphaSatelliteReferenceMonomer> LoadSuprachromosomalFamilyReference() => FamilyReference.Value;

    private static IReadOnlyList<AlphaSatelliteReferenceMonomer> LoadReferenceResource(string fileName) =>
        ReadReferenceResource(fileName)
            .Select(r => new AlphaSatelliteReferenceMonomer(
                r.Name,
                r.Values["acc"],
                r.Sequence,
                Enum.Parse<AlphaSatelliteBoxType>(r.Values["boxtype"]),
                r.Values.TryGetValue("family", out var family) ? Enum.Parse<SuprachromosomalFamily>(family) : SuprachromosomalFamily.Unknown))
            .ToList()
            .AsReadOnly();

    /// <summary>Records of an embedded reference: one header line ">NAME key=value ..." and one sequence line each.</summary>
    private static IEnumerable<(string Name, Dictionary<string, string> Values, string Sequence)> ReadReferenceResource(string fileName)
    {
        string resourceName = "Seqeron.Genomics.Chromosome.Resources." + fileName;
        using var stream = typeof(ChromosomeAnalyzer).Assembly.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Embedded satellite reference not found: {resourceName}");
        using var reader = new StreamReader(stream);
        while (reader.ReadLine() is { } header)
        {
            var fields = header[1..].Split(' ', StringSplitOptions.RemoveEmptyEntries);
            yield return (
                fields[0],
                fields.Skip(1).Select(f => f.Split('=', 2)).ToDictionary(f => f[0], f => f[1]),
                reader.ReadLine() ?? throw new InvalidOperationException($"{resourceName}: {fields[0]} has no sequence."));
        }
    }

    /// <summary>
    /// Assigns the suprachromosomal family (SF) of an alpha-satellite array.
    /// </summary>
    /// <param name="sequence">Alpha-satellite array or single monomer (case-insensitive, either strand).</param>
    /// <param name="reference">Reference consensus monomers; defaults to the bundled family-resolved set
    /// (<see cref="LoadSuprachromosomalFamilyReference"/>) when null.</param>
    /// <returns>A <see cref="SuprachromosomalFamilyResult"/>. For an empty sequence or a
    /// sequence that does not match the reference, returns a not-alpha-satellite result with
    /// <see cref="SuprachromosomalFamily.Unknown"/>.</returns>
    /// <remarks>
    /// <para>The array is split into monomers (<see cref="DecomposeAlphaSatellite"/>) and each is assigned to its closest
    /// consensus. A suprachromosomal family is defined by its monomer classes (Shepelev et al. 2009; McNulty &amp;
    /// Sullivan 2018, PMC6121732), so the family is that of the most monomers; a tie gives
    /// <see cref="SuprachromosomalFamily.Unknown"/>. HOR length does not define the family: SF1 HORs have 6, 8, 10 or more
    /// monomers and the SF3 arrays of HSA17 and HSAX have 16 and 12.</para>
    /// <para>Limits: SF01 and SF02 arrays hold monomers of the parental SF5 classes as well, so a piece of a few monomers can
    /// come out as SF5; an array of two families (SF1/SF01 in the HSA3 centromere) gets the one with more monomers; SF18 has
    /// no reference monomer. Pass the array of one layer: pericentromeric layers follow each other within tens of kb.</para>
    /// <para>With reference monomers that carry no family (such as <see cref="LoadBundledAlphaSatelliteReference"/>) only
    /// the A/B composition of the HOR unit is available: alternating A and B → SF1 or SF2, which cannot be separated and are
    /// subject to the <c>CHROM-CENT-001</c> limitation policy; three B followed by two A → SF3; anything else fits
    /// several families → <see cref="SuprachromosomalFamily.Unknown"/>.</para>
    /// </remarks>
    public static SuprachromosomalFamilyResult AssignSuprachromosomalFamily(
        string sequence,
        IReadOnlyList<AlphaSatelliteReferenceMonomer>? reference = null)
    {
        var references = ValidateReference(reference);
        if (string.IsNullOrEmpty(sequence))
            return NotAlphaSatellite(double.NaN);

        string upper = SequenceCase.ToUpperAscii(sequence);
        var blocks = Decompose(upper, references);
        double meanIdentity = blocks.Average(m => m.Identity);
        var array = AlphaSatelliteArray(blocks);
        if (array.Count == 0)
            return NotAlphaSatellite(meanIdentity);

        int period = DetectHigherOrderRepeat(upper, array).MonomersPerUnit;
        var boxTypes = array
            .Select(m => m.Identity >= MinReferenceIdentityPercent ? m.Reference.BoxType : AlphaSatelliteBoxType.None)
            .ToArray();
        var monomers = array.Where(m => m.Identity >= MinReferenceIdentityPercent).ToList();

        SuprachromosomalFamily family;
        double support = double.NaN;
        if (monomers.Any(m => m.Reference.Family != SuprachromosomalFamily.Unknown))
        {
            var ranked = monomers.GroupBy(m => m.Reference.Family).OrderByDescending(g => g.Count()).ToList();
            bool tie = ranked.Count > 1 && ranked[0].Count() == ranked[1].Count();
            family = tie ? SuprachromosomalFamily.Unknown : ranked[0].Key;
            support = ranked[0].Count() / (double)monomers.Count;
        }
        else
        {
            family = ClassifyByBoxTypes(boxTypes[..period]);
            if (family == SuprachromosomalFamily.Sf1OrSf2Dimeric)
                LimitationPolicy.Enforce("CHROM-CENT-001");
        }

        return new SuprachromosomalFamilyResult(
            true, family, period, boxTypes[..period], monomers.MaxBy(m => m.Identity).Reference.Name, meanIdentity, support);
    }

    private static SuprachromosomalFamilyResult NotAlphaSatellite(double meanIdentity) =>
        new(false, SuprachromosomalFamily.Unknown, 0, [], null, meanIdentity);

    /// <summary>
    /// Family from the A/B types alone, where they identify it: alternating dimers are SF1/SF2 (J1 A·J2 B, D2 A·D1 B) and
    /// B B B A A pentamers SF3 (W1-W5). Only A-type monomers fit SF4 and SF6, and any other mixture fits SF5 as well as
    /// SF2 and SF3 arrays with deleted or duplicated monomers.
    /// </summary>
    private static SuprachromosomalFamily ClassifyByBoxTypes(AlphaSatelliteBoxType[] unit)
    {
        if (unit.Length % 2 == 0 && RepeatsPattern(unit, "AB"))
            return SuprachromosomalFamily.Sf1OrSf2Dimeric;
        if (unit.Length % 5 == 0 && RepeatsPattern(unit, "BBBAA"))
            return SuprachromosomalFamily.Sf3;
        return SuprachromosomalFamily.Unknown;
    }

    /// <summary>True when the unit is the pattern repeated, starting at any phase.</summary>
    private static bool RepeatsPattern(AlphaSatelliteBoxType[] unit, string pattern) =>
        Enumerable.Range(0, pattern.Length).Any(phase =>
            unit.Select((type, i) => type.ToString() == pattern[(i + phase) % pattern.Length].ToString()).All(same => same));

    #endregion
}
