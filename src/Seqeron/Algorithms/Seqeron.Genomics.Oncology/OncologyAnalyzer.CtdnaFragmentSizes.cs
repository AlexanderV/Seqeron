namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region ctDNA fragment sizes (ONCO-CTDNA-001)

    /// <summary>
    /// Positions (bp) of the peaks of the 10 bp oscillation of cfDNA fragment sizes, averaged over the samples of
    /// Mouliere et al. (2018), <i>EMBO Mol. Med.</i> 10(12):e9323 (PMC6284385, Methods).
    /// </summary>
    public static IReadOnlyList<int> CtDnaOscillationMaxima { get; } = [81, 92, 102, 112, 122, 134, 144];

    /// <summary>Positions (bp) of the valleys of the 10 bp oscillation; same source as <see cref="CtDnaOscillationMaxima"/>.</summary>
    public static IReadOnlyList<int> CtDnaOscillationMinima { get; } = [84, 96, 106, 116, 126, 137, 148];

    /// <summary>Histogram of cfDNA fragment lengths with the summary statistics used in ctDNA fragment-size analysis.</summary>
    public sealed class CtDnaFragmentSizeDistribution
    {
        private readonly SortedDictionary<int, long> _counts;

        private CtDnaFragmentSizeDistribution(SortedDictionary<int, long> counts)
        {
            _counts = counts;
            TotalFragments = counts.Values.Sum();
            Mean = counts.Sum(c => (double)c.Key * c.Value) / TotalFragments;
            StandardDeviation = Math.Sqrt(counts.Sum(c => c.Value * (c.Key - Mean) * (c.Key - Mean)) / TotalFragments);
            Median = (LengthAtRank((TotalFragments - 1) / 2) + LengthAtRank(TotalFragments / 2)) / 2.0;
            long highest = counts.Values.Max();
            ModalLengths = [.. counts.Where(c => c.Value == highest).Select(c => c.Key)];
        }

        /// <summary>Builds the histogram from individual fragment lengths.</summary>
        /// <param name="lengths">Fragment lengths in bp (each ≥ 1).</param>
        /// <exception cref="ArgumentNullException"><paramref name="lengths"/> is null.</exception>
        /// <exception cref="ArgumentException">There is no fragment.</exception>
        /// <exception cref="ArgumentOutOfRangeException">A length is &lt; 1.</exception>
        public static CtDnaFragmentSizeDistribution FromLengths(IEnumerable<int> lengths)
        {
            ArgumentNullException.ThrowIfNull(lengths);
            return FromCounts(lengths.Select(length => KeyValuePair.Create(length, 1L)));
        }

        /// <summary>Builds the histogram from fragment counts per length; repeated lengths are added.</summary>
        /// <param name="counts">Pairs of length in bp (≥ 1) and number of fragments (≥ 0).</param>
        /// <exception cref="ArgumentNullException"><paramref name="counts"/> is null.</exception>
        /// <exception cref="ArgumentException">There is no fragment.</exception>
        /// <exception cref="ArgumentOutOfRangeException">A length is &lt; 1 or a count is negative.</exception>
        public static CtDnaFragmentSizeDistribution FromCounts(IEnumerable<KeyValuePair<int, long>> counts)
        {
            ArgumentNullException.ThrowIfNull(counts);
            var histogram = new SortedDictionary<int, long>();
            foreach ((int length, long count) in counts)
            {
                ArgumentOutOfRangeException.ThrowIfLessThan(length, 1);
                ArgumentOutOfRangeException.ThrowIfNegative(count);
                if (count > 0)
                {
                    histogram[length] = histogram.GetValueOrDefault(length) + count;
                }
            }

            return histogram.Count > 0
                ? new CtDnaFragmentSizeDistribution(histogram)
                : throw new ArgumentException("At least one fragment is required.", nameof(counts));
        }

        /// <summary>Number of fragments per observed length, ordered by length.</summary>
        public IReadOnlyDictionary<int, long> Counts => _counts;

        /// <summary>Number of fragments.</summary>
        public long TotalFragments { get; }

        /// <summary>Shortest fragment length.</summary>
        public int MinimumLength => _counts.Keys.First();

        /// <summary>Longest fragment length.</summary>
        public int MaximumLength => _counts.Keys.Last();

        /// <summary>Mean fragment length.</summary>
        public double Mean { get; }

        /// <summary>Median fragment length (mean of the two central values for an even count).</summary>
        public double Median { get; }

        /// <summary>Population standard deviation of the fragment lengths.</summary>
        public double StandardDeviation { get; }

        /// <summary>The most frequent length, or all of them when tied, in ascending order.</summary>
        public IReadOnlyList<int> ModalLengths { get; }

        /// <summary>Share of all fragments that have exactly this length (the peak "height" of Mouliere et al. 2018).</summary>
        /// <param name="length">Fragment length in bp.</param>
        public double Height(int length) => (double)_counts.GetValueOrDefault(length) / TotalFragments;

        /// <summary>Share P(minimum–maximum) of all fragments whose length lies in the range, both ends included.</summary>
        /// <param name="minimum">Shortest length.</param>
        /// <param name="maximum">Longest length (≥ minimum).</param>
        /// <exception cref="ArgumentOutOfRangeException">maximum &lt; minimum.</exception>
        public double Proportion(int minimum, int maximum) => (double)CountInRange(minimum, maximum) / TotalFragments;

        /// <summary>
        /// Ratio of the fragment counts of two ranges (ends included): ∞ when only the second range is empty, NaN when both are.
        /// </summary>
        /// <param name="numeratorMinimum">Shortest length of the first range.</param>
        /// <param name="numeratorMaximum">Longest length of the first range.</param>
        /// <param name="denominatorMinimum">Shortest length of the second range.</param>
        /// <param name="denominatorMaximum">Longest length of the second range.</param>
        /// <exception cref="ArgumentOutOfRangeException">A range is reversed.</exception>
        public double Ratio(int numeratorMinimum, int numeratorMaximum, int denominatorMinimum, int denominatorMaximum) =>
            (double)CountInRange(numeratorMinimum, numeratorMaximum) / CountInRange(denominatorMinimum, denominatorMaximum);

        /// <summary>
        /// Lengths y in the range whose height is the largest in [y − 2, y + 2] (Mouliere et al. 2018, PMC6284385).
        /// A tie within the window gives no maximum.
        /// </summary>
        /// <param name="minimum">First length examined. Default 75.</param>
        /// <param name="maximum">Last length examined. Default 150.</param>
        /// <exception cref="ArgumentOutOfRangeException">maximum &lt; minimum.</exception>
        public IReadOnlyList<int> LocalMaxima(int minimum = 75, int maximum = 150) => LocalExtrema(minimum, maximum, 1);

        /// <summary>Lengths whose height is the smallest in [y − 2, y + 2]; otherwise as <see cref="LocalMaxima"/>.</summary>
        /// <param name="minimum">First length examined. Default 75.</param>
        /// <param name="maximum">Last length examined. Default 150.</param>
        /// <exception cref="ArgumentOutOfRangeException">maximum &lt; minimum.</exception>
        public IReadOnlyList<int> LocalMinima(int minimum = 75, int maximum = 150) => LocalExtrema(minimum, maximum, -1);

        /// <summary>
        /// Amplitude of the 10 bp oscillation: the sum of the heights at the peak positions minus the sum at the valley
        /// positions (Mouliere et al. 2018, PMC6284385). The positions are averages over a set of samples with clear peaks;
        /// the defaults are the published ones.
        /// </summary>
        /// <param name="maxima">Peak positions; <c>null</c> uses <see cref="CtDnaOscillationMaxima"/>.</param>
        /// <param name="minima">Valley positions; <c>null</c> uses <see cref="CtDnaOscillationMinima"/>.</param>
        public double OscillationAmplitude(IReadOnlyList<int>? maxima = null, IReadOnlyList<int>? minima = null) =>
            (maxima ?? CtDnaOscillationMaxima).Sum(Height) - (minima ?? CtDnaOscillationMinima).Sum(Height);

        private long CountInRange(int minimum, int maximum)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(maximum, minimum);
            return _counts.Where(c => c.Key >= minimum && c.Key <= maximum).Sum(c => c.Value);
        }

        private List<int> LocalExtrema(int minimum, int maximum, int sign)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(maximum, minimum);
            const int HalfWindow = 2;
            var extrema = new List<int>();
            for (int length = minimum; length <= maximum; length++)
            {
                long center = sign * _counts.GetValueOrDefault(length);
                if (Enumerable.Range(1, HalfWindow).All(offset =>
                    center > sign * _counts.GetValueOrDefault(length - offset)
                    && center > sign * _counts.GetValueOrDefault(length + offset)))
                {
                    extrema.Add(length);
                }
            }

            return extrema;
        }

        private int LengthAtRank(long rank)
        {
            long cumulative = 0;
            foreach ((int length, long count) in _counts)
            {
                cumulative += count;
                if (cumulative > rank)
                {
                    return length;
                }
            }

            throw new ArgumentOutOfRangeException(nameof(rank), rank, "The rank exceeds the number of fragments.");
        }
    }

    /// <summary>
    /// Fragment-size features of a plasma sample. The first nine are those of Mouliere et al. (2018),
    /// <i>Sci. Transl. Med.</i> 10(466):eaat4921 (PMC6483061); P(a–b) is the share of fragments of a to b bp, ends included.
    /// A ratio is ∞ or NaN when its second range is empty.
    /// </summary>
    /// <param name="Proportion20To150">P(20–150): short fragments, the single feature with the highest AUC (0.819) in the study.</param>
    /// <param name="Proportion100To150">P(100–150).</param>
    /// <param name="Proportion160To180">P(160–180).</param>
    /// <param name="Proportion180To220">P(180–220).</param>
    /// <param name="Proportion250To320">P(250–320).</param>
    /// <param name="Ratio20To150Over160To180">P(20–150)/P(160–180).</param>
    /// <param name="Ratio100To150Over163To169">P(100–150)/P(163–169).</param>
    /// <param name="Ratio20To150Over180To220">P(20–150)/P(180–220).</param>
    /// <param name="OscillationAmplitude">Amplitude of the 10 bp oscillation at the published positions.</param>
    /// <param name="ShortToLongRatio">
    /// DELFI ratio of short (100–150) to long (151–220) fragments (Cristiano et al. 2019), here over all lengths supplied.
    /// The paper takes it per 5 Mb window after a GC correction; for its profile, pass the lengths of one window at a time.
    /// </param>
    public readonly record struct CtDnaFragmentSizeFeatures(
        double Proportion20To150,
        double Proportion100To150,
        double Proportion160To180,
        double Proportion180To220,
        double Proportion250To320,
        double Ratio20To150Over160To180,
        double Ratio100To150Over163To169,
        double Ratio20To150Over180To220,
        double OscillationAmplitude,
        double ShortToLongRatio);

    /// <summary>Computes the published fragment-size features of a plasma sample.</summary>
    /// <param name="sizes">Fragment lengths of the sample.</param>
    /// <returns>The features; no cancer classification is made (the trained models of the study are not published).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sizes"/> is null.</exception>
    public static CtDnaFragmentSizeFeatures CalculateCtDnaFragmentSizeFeatures(CtDnaFragmentSizeDistribution sizes)
    {
        ArgumentNullException.ThrowIfNull(sizes);
        return new CtDnaFragmentSizeFeatures(
            sizes.Proportion(20, 150),
            sizes.Proportion(100, 150),
            sizes.Proportion(160, 180),
            sizes.Proportion(180, 220),
            sizes.Proportion(250, 320),
            sizes.Ratio(20, 150, 160, 180),
            sizes.Ratio(100, 150, 163, 169),
            sizes.Ratio(20, 150, 180, 220),
            sizes.OscillationAmplitude(),
            sizes.Ratio(100, 150, 151, 220));
    }

    /// <summary>One read over a tracked locus for <see cref="CharacterizeInvarFragmentSizes"/> (row of the INVAR2 mutation table).</summary>
    /// <param name="SampleId">Sample (<c>SAMPLE_ID</c>).</param>
    /// <param name="Patient">Patient the sample comes from (<c>PATIENT</c>).</param>
    /// <param name="MutationPatient">Patient the tracked mutation belongs to (<c>PATIENT_MUTATION_BELONGS_TO</c>).</param>
    /// <param name="CaseOrControl">Sample group label (<c>CASE_OR_CONTROL</c>), e.g. <c>case</c>.</param>
    /// <param name="IsMutant">Whether the read carries the mutation (<c>MUTANT</c>).</param>
    /// <param name="FragmentLength">Fragment length in bp (<c>SIZE</c>).</param>
    public readonly record struct InvarSizedRead(
        string SampleId, string Patient, string MutationPatient, string CaseOrControl, bool IsMutant, int FragmentLength)
    {
        /// <summary>Locus-noise filter result (<c>LOCUS_NOISE.PASS</c>). Default <c>true</c>.</summary>
        public bool LocusNoisePass { get; init; } = true;

        /// <summary>Both-strands filter result (<c>BOTH_STRANDS.PASS</c>). Default <c>true</c>.</summary>
        public bool BothStrandsPass { get; init; } = true;

        /// <summary>Outlier filter result (<c>OUTLIER.PASS</c>). Default <c>true</c>.</summary>
        public bool OutlierPass { get; init; } = true;
    }

    /// <summary>Reads of one length in one sample, mutation set and allele (row of INVAR2 <c>size_characterisation.all.rds</c>).</summary>
    /// <param name="SampleId">Sample.</param>
    /// <param name="MutationPatient">Patient the tracked mutations belong to.</param>
    /// <param name="CaseOrControl">Sample group label.</param>
    /// <param name="IsPatientSpecific">Whether the mutations belong to the sample's own patient.</param>
    /// <param name="IsMutant">Mutant or wild-type reads.</param>
    /// <param name="FragmentLength">Fragment length in bp.</param>
    /// <param name="Total">Number of reads.</param>
    public readonly record struct InvarSampleFragmentSize(
        string SampleId, string MutationPatient, string CaseOrControl, bool IsPatientSpecific, bool IsMutant,
        int FragmentLength, long Total);

    /// <summary>Reads of one length in one group of samples (row of INVAR2 <c>size_characterisation.rds</c>).</summary>
    /// <param name="IsPatientSpecific">Whether the mutations belong to the sample's own patient.</param>
    /// <param name="CaseOrControl">Sample group label.</param>
    /// <param name="IsMutant">Mutant or wild-type reads.</param>
    /// <param name="FragmentLength">Fragment length in bp.</param>
    /// <param name="Count">Reads of this length.</param>
    /// <param name="Total">Reads of all lengths in the group.</param>
    public readonly record struct InvarFragmentSizeSummary(
        bool IsPatientSpecific, string CaseOrControl, bool IsMutant, int FragmentLength, long Count, long Total)
    {
        /// <summary>Count / Total.</summary>
        public double Proportion => (double)Count / Total;
    }

    /// <summary>Result of <see cref="CharacterizeInvarFragmentSizes"/>.</summary>
    /// <param name="PerSample">Read counts per sample, ordered by sample, mutation patient, allele and length.</param>
    /// <param name="Summary">Counts and proportions per group, ordered by group, allele and length.</param>
    public readonly record struct InvarSizeCharacterization(
        IReadOnlyList<InvarSampleFragmentSize> PerSample, IReadOnlyList<InvarFragmentSizeSummary> Summary);

    /// <summary>
    /// Fragment-size characterisation of the INVAR2 pipeline (nrlab-CRUK/INVAR2 <c>sizeCharacterisation.R</c>): reads that
    /// pass the locus-noise, both-strands and outlier filters are counted by length, per sample and per group of
    /// patient-specific or non-patient-specific mutations, case or control, mutant or wild-type.
    /// </summary>
    /// <param name="reads">The reads (one per mutation-table row).</param>
    /// <returns>Both tables; empty when no read passes.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A fragment length is &lt; 1.</exception>
    public static InvarSizeCharacterization CharacterizeInvarFragmentSizes(IEnumerable<InvarSizedRead> reads)
    {
        ArgumentNullException.ThrowIfNull(reads);

        var passing = new List<InvarSizedRead>();
        foreach (InvarSizedRead read in reads)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(read.FragmentLength, 1);
            if (read is { LocusNoisePass: true, BothStrandsPass: true, OutlierPass: true })
            {
                passing.Add(read);
            }
        }

        InvarSampleFragmentSize[] perSample = [.. passing
            .GroupBy(r => (r.SampleId, r.MutationPatient, r.CaseOrControl,
                IsPatientSpecific: string.Equals(r.Patient, r.MutationPatient, StringComparison.Ordinal),
                r.IsMutant, r.FragmentLength))
            .Select(g => new InvarSampleFragmentSize(
                g.Key.SampleId, g.Key.MutationPatient, g.Key.CaseOrControl, g.Key.IsPatientSpecific, g.Key.IsMutant,
                g.Key.FragmentLength, g.LongCount()))
            .OrderBy(r => r.SampleId, StringComparer.Ordinal)
            .ThenBy(r => r.MutationPatient, StringComparer.Ordinal)
            .ThenBy(r => r.IsMutant)
            .ThenBy(r => r.FragmentLength)];

        InvarFragmentSizeSummary[] summary = [.. perSample
            .GroupBy(r => (r.IsPatientSpecific, r.CaseOrControl, r.IsMutant))
            .OrderBy(g => g.Key.IsPatientSpecific)
            .ThenBy(g => g.Key.CaseOrControl, StringComparer.Ordinal)
            .ThenBy(g => g.Key.IsMutant)
            .SelectMany(group =>
            {
                long total = group.Sum(r => r.Total);
                return group.GroupBy(r => r.FragmentLength).OrderBy(g => g.Key).Select(g => new InvarFragmentSizeSummary(
                    group.Key.IsPatientSpecific, group.Key.CaseOrControl, group.Key.IsMutant, g.Key, g.Sum(r => r.Total), total));
            })];

        return new InvarSizeCharacterization(perSample, summary);
    }

    #endregion
}
