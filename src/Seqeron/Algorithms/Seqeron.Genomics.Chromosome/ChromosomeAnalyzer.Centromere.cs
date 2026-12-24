namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    #region Centromere Analysis

    /// <summary>
    /// Shorter repeats covering this fraction of a longer-period repeat describe the same array (Tandem Repeats Finder
    /// calls two repeats redundant from 90 % overlap).
    /// </summary>
    private const double SameArrayOverlap = 0.9;

    /// <summary>Longest tandem array expected in one alignment, in bp (CentroMiner <c>-r 3</c>, TRF <c>-l 3</c>). A longer array
    /// is found in pieces, which form one region.</summary>
    private const int MaxTandemArrayLength = 3_000_000;

    /// <summary>
    /// Centromere analysis result: the best <see cref="CentromereCandidate"/> and the chromosome class it implies.
    /// </summary>
    /// <param name="Chromosome">Chromosome name as given.</param>
    /// <param name="Start">0-based start of the region, or null when there is no candidate.</param>
    /// <param name="End">0-based end of the region, exclusive, or null when there is no candidate.</param>
    /// <param name="Length"><c>End − Start</c>, or 0.</param>
    /// <param name="CentromereType">Levan class for a centromere at the midpoint of the region, or "Unknown".</param>
    /// <param name="AlphaSatelliteContent">Fraction of the non-N bases of the region covered by human alpha-satellite
    /// monomers (<see cref="AlphaSatelliteResult.MonomerCoverage"/>): near 1 in a human alphoid array, 0 for the centromeric
    /// satellite of most other species.</param>
    /// <param name="IsAcrocentric">True when the class is "Acrocentric".</param>
    public readonly record struct CentromereResult(
        string Chromosome,
        int? Start,
        int? End,
        int Length,
        string CentromereType,
        double AlphaSatelliteContent,
        bool IsAcrocentric)
    {
        /// <summary>Fraction of the region covered by copies of the candidate repeat, of any species
        /// (<see cref="CentromereCandidate.RepeatCoverage"/>).</summary>
        public double TandemRepeatContent { get; init; }

        /// <summary>Length of the candidate repeat monomer in bp, or 0 when there is no candidate.</summary>
        public int MonomerLength { get; init; }
    }

    /// <summary>
    /// One candidate centromeric region: neighbouring arrays of one tandem-repeat family.
    /// </summary>
    /// <param name="Chromosome">Chromosome name as given.</param>
    /// <param name="Start">0-based start of the first array or copy.</param>
    /// <param name="End">0-based end of the last array or copy, exclusive.</param>
    /// <param name="Monomer">Consensus monomer of the longest array of the family, in the phase and on the strand in which
    /// it was found.</param>
    /// <param name="RepeatLength">Bases of the region inside arrays of the family or other copies of its monomer.</param>
    /// <param name="FamilyLength">Bases inside tandem arrays of the family on all analysed chromosomes: the abundance by which
    /// families are ranked.</param>
    public readonly record struct CentromereCandidate(
        string Chromosome,
        int Start,
        int End,
        string Monomer,
        int RepeatLength,
        long FamilyLength)
    {
        /// <summary><c>End − Start</c>.</summary>
        public int Length => End - Start;

        /// <summary>Fraction of the region covered by the repeat (<see cref="RepeatLength"/>).</summary>
        public double RepeatCoverage => RepeatLength / (double)Length;
    }

    /// <summary>
    /// Parameters of the centromere candidate search. The defaults are those of quarTeT CentroMiner (Lin et al. 2023,
    /// doi:10.1093/hr/uhad127).
    /// </summary>
    public sealed record CentromereSearchParameters
    {
        /// <summary>Shortest monomer considered (CentroMiner <c>-n</c>). Lower it for a short
        /// centromeric monomer, such as soybean (92 bp); Melters et al. (2013) use 50.</summary>
        public int MinPeriod { get; init; } = 100;

        /// <summary>Longest monomer considered, at most 2000 (CentroMiner <c>-m</c>). Raise it for species with a long
        /// centromeric monomer, such as cattle (1419 bp) or monkeyflower (728 bp).</summary>
        public int MaxPeriod { get; init; } = 200;

        /// <summary>Minimum identity of two monomers of one family, 0-1 (CentroMiner <c>-s</c>).</summary>
        public double MinMonomerIdentity { get; init; } = 0.8;

        /// <summary>Largest length difference in bp between two monomers of one family (CentroMiner <c>-d</c>).</summary>
        public int MaxPeriodDifference { get; init; } = 10;

        /// <summary>Largest gap in bp between two arrays of one region (CentroMiner <c>-g</c>).</summary>
        public int MaxGap { get; init; } = 50_000;

        /// <summary>Shortest region reported, in bp (CentroMiner <c>-l</c>).</summary>
        public int MinRegionLength { get; init; } = 100_000;

        internal void Validate()
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(MinPeriod, 1);
            ArgumentOutOfRangeException.ThrowIfLessThan(MaxPeriod, MinPeriod);
            ArgumentOutOfRangeException.ThrowIfGreaterThan(MaxPeriod, RepeatFinder.MaxApproximatePeriod);
            ArgumentOutOfRangeException.ThrowIfLessThan(MinMonomerIdentity, 0); // NaN sorts below every number
            ArgumentOutOfRangeException.ThrowIfGreaterThan(MinMonomerIdentity, 1);
            ArgumentOutOfRangeException.ThrowIfNegative(MaxPeriodDifference);
            ArgumentOutOfRangeException.ThrowIfNegative(MaxGap);
            ArgumentOutOfRangeException.ThrowIfLessThan(MinRegionLength, 1);
        }
    }

    /// <summary>An array of one tandem repeat: half-open coordinates and the consensus monomer.</summary>
    private readonly record struct TandemArray(int Chromosome, int Start, int End, string Monomer);

    /// <summary>
    /// Locates the centromere at the best candidate region of the chromosome and classifies the chromosome by the Levan,
    /// Fredga &amp; Sandberg (1964) arm-ratio nomenclature.
    /// </summary>
    /// <remarks>
    /// <para>The region is the first of <see cref="FindCentromereCandidates(string, string, CentromereSearchParameters?)"/>
    /// that is dense enough. Use that method for the other candidates, for monomers outside 100-200 bp, or to rank repeats by
    /// their abundance in a whole genome.</para>
    /// <para>The position of a centromere is set by CENP-A chromatin, not by the sequence (Mehta, Agarwal &amp; Ghosh 2010).
    /// The result is the array most likely to carry it; neocentromeres and centromeres without a tandem repeat are not
    /// found.</para>
    /// <para>Classification uses r = long arm / short arm about the region midpoint:
    /// r ≤ 1.7 metacentric, ≤ 3.0 submetacentric, &lt; 7.0 subtelocentric, otherwise acrocentric;
    /// telocentric when the short arm is 0.</para>
    /// </remarks>
    /// <param name="chromosomeName">Name copied into the result.</param>
    /// <param name="sequence">Chromosome sequence (case-insensitive). Null or empty → "Unknown".</param>
    /// <param name="windowSize">Shortest region reported, in bp; arrays up to half of it apart are one region.</param>
    /// <param name="minAlphaSatelliteContent">Minimum fraction of the region covered by the candidate repeat, alpha satellite
    /// or not (<see cref="CentromereResult.TandemRepeatContent"/>).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> ≤ 0.</exception>
    public static CentromereResult AnalyzeCentromere(
        string chromosomeName,
        string sequence,
        int windowSize = 100000,
        double minAlphaSatelliteContent = 0.3)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(windowSize);

        var parameters = new CentromereSearchParameters { MinRegionLength = windowSize, MaxGap = windowSize / 2 };
        var candidates = FindCentromereCandidates(chromosomeName, sequence, parameters)
            .Where(c => c.RepeatCoverage >= minAlphaSatelliteContent)
            .Take(1)
            .ToList();
        if (candidates.Count == 0)
            return new CentromereResult(chromosomeName, null, null, 0, "Unknown", 0, false);

        var best = candidates[0];
        string type = ClassifyChromosomeByArmRatio(
            CalculateArmRatio(best.Start + best.Length / 2, sequence.Length));
        return new CentromereResult(
            chromosomeName, best.Start, best.End, best.Length, type,
            DetectAlphaSatellite(sequence[best.Start..best.End]).MonomerCoverage,
            type == "Acrocentric")
        {
            TandemRepeatContent = best.RepeatCoverage,
            MonomerLength = best.Monomer.Length
        };
    }

    /// <summary>
    /// Candidate centromeric regions of one chromosome, best first; see
    /// <see cref="FindCentromereCandidates(IEnumerable{ValueTuple{string, string}}, CentromereSearchParameters?)"/>.
    /// </summary>
    public static IReadOnlyList<CentromereCandidate> FindCentromereCandidates(
        string chromosomeName,
        string sequence,
        CentromereSearchParameters? parameters = null) =>
        FindCentromereCandidates([(chromosomeName, sequence)], parameters);

    /// <summary>
    /// Candidate centromeric regions from the sequence alone: the arrays of the most abundant tandem repeats.
    /// </summary>
    /// <remarks>
    /// <para>Melters et al. (2013, doi:10.1186/gb-2013-14-1-r10) compared 282 species: in 38 of the 43 species
    /// with a known centromeric repeat it was the most abundant tandem repeat of the genome. The steps follow that study;
    /// clustering limits and region building are those of quarTeT CentroMiner (Lin et al. 2023).</para>
    /// <list type="number">
    /// <item>Tandem repeats are found with the Tandem Repeats Finder model
    /// (<see cref="RepeatFinder.FindApproximateTandemRepeats(string, TandemRepeatsFinderParameters, int)"/>, parameters
    /// 2 7 7 80 10 50). Of repeats describing the same array only the shortest monomer is kept, so a higher-order repeat
    /// counts as its monomer and a multiple of a short satellite is not a long one; then the period limits apply.</item>
    /// <item>Monomers are grouped into families, longest array first: a monomer joins the first family whose
    /// representative contains it, in any rotation and on either strand, with at least the given identity (1 − edits /
    /// monomer length).</item>
    /// <item>Arrays of a family that are close together form a region.</item>
    /// <item>Copies of the family monomer outside the arrays are added in every region and up to
    /// <see cref="CentromereSearchParameters.MaxGap"/> beyond it, with the same identity limit: single copies, and tandem copies too
    /// different from their neighbours for an array. A match that lies half or more in an array is not such a copy. CentroMiner searches the whole chromosome (BLASTN). Copies elsewhere are
    /// not used and do not count as abundance: pieces of Alu also occur in short tandem arrays, and all their dispersed copies
    /// outnumber the centromeric satellite.</item>
    /// <item>Regions are ordered by the abundance of their family on all given chromosomes, then by the bases covered by
    /// repeats.</item>
    /// </list>
    /// <para>Give all chromosomes of a genome together: a satellite that is large on one chromosome only then ranks behind the
    /// genome-wide one. The search takes minutes for tens of megabases, most of it in satellite arrays.</para>
    /// </remarks>
    /// <param name="chromosomes">Names and sequences (case-insensitive). Null or empty sequences give no candidates.</param>
    /// <param name="parameters">Search parameters; the defaults suit monomers of 100-200 bp.</param>
    /// <returns>Regions of at least <see cref="CentromereSearchParameters.MinRegionLength"/>, best first. Regions of different
    /// families can overlap.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range.</exception>
    public static IReadOnlyList<CentromereCandidate> FindCentromereCandidates(
        IEnumerable<(string Name, string Sequence)> chromosomes,
        CentromereSearchParameters? parameters = null)
    {
        ArgumentNullException.ThrowIfNull(chromosomes);
        parameters ??= new CentromereSearchParameters();
        parameters.Validate();

        var genome = chromosomes.Select(c => (c.Name, Bases: SequenceCase.ToUpperAscii(c.Sequence ?? ""))).ToList();
        var arrays = genome
            .SelectMany((c, index) => FindTandemArrays(index, c.Bases, parameters.MinPeriod, parameters.MaxPeriod))
            .ToList();

        return GroupByMonomer(arrays, parameters)
            .SelectMany(family => BuildRegions(genome, family, parameters))
            .OrderByDescending(region => region.FamilyLength)
            .ThenByDescending(region => region.RepeatLength)
            .ToList();
    }

    /// <summary>Arrays with a monomer in the period range; of repeats describing the same array only the shortest monomer.</summary>
    private static IEnumerable<TandemArray> FindTandemArrays(
        int chromosome, string sequence, int minPeriod, int maxPeriod)
    {
        var finder = new TandemRepeatsFinderParameters
        {
            MaxPeriod = maxPeriod,
            MaxRepeatLength = MaxTandemArrayLength
        };
        var shorter = new IntervalUnion();
        foreach (var repeat in RepeatFinder.FindApproximateTandemRepeats(sequence, finder).OrderBy(r => r.ConsensusSize))
        {
            int end = repeat.Start + repeat.SpanLength;
            if (shorter.CoveredLength(repeat.Start, end) >= SameArrayOverlap * repeat.SpanLength)
                continue;

            shorter.Add(repeat.Start, end);
            if (repeat.ConsensusSize >= minPeriod && repeat.ConsensusSize <= maxPeriod)
                yield return new TandemArray(chromosome, repeat.Start, end, repeat.Consensus);
        }
    }

    /// <summary>Greedy clustering, longest array first; the first array of a family is its representative.</summary>
    private static List<List<TandemArray>> GroupByMonomer(
        List<TandemArray> arrays, CentromereSearchParameters parameters)
    {
        var families = new List<List<TandemArray>>();
        foreach (var array in arrays
            .OrderByDescending(a => a.End - a.Start).ThenBy(a => a.Chromosome).ThenBy(a => a.Start))
        {
            string reverse = DnaSequence.GetReverseComplementString(array.Monomer);
            int maxEdits = MaxEdits(array.Monomer, parameters);
            var family = families.Find(f =>
            {
                string representative = f[0].Monomer;
                if (Math.Abs(representative.Length - array.Monomer.Length) > parameters.MaxPeriodDifference)
                    return false;

                // Two copies in a row contain every rotation of the monomer.
                string tandem = representative + representative;
                return ApproximateMatcher.FindEditEndPositions(tandem, array.Monomer, maxEdits).Any()
                    || ApproximateMatcher.FindEditEndPositions(tandem, reverse, maxEdits).Any();
            });
            if (family == null)
                families.Add([array]);
            else
                family.Add(array);
        }

        return families;
    }

    /// <summary>
    /// Copies of a monomer with at most <paramref name="maxEdits"/> edits, on either strand: the best of those that end
    /// less than half a monomer apart.
    /// </summary>
    private static IEnumerable<(int Start, int End)> FindMonomerCopies(string bases, string monomer, int maxEdits)
    {
        foreach (string pattern in new[] { monomer, DnaSequence.GetReverseComplementString(monomer) })
        {
            (int EndPosition, int Distance)? best = null;
            foreach (var match in ApproximateMatcher.FindEditEndPositions(bases, pattern, maxEdits))
            {
                if (best is { } previous && match.EndPosition - previous.EndPosition >= pattern.Length / 2)
                    yield return Copy(previous);
                else if (best?.Distance <= match.Distance)
                    continue;
                best = match;
            }

            if (best is { } last)
                yield return Copy(last);

            // The start is where the reversed monomer ends in the reversed sequence.
            (int, int) Copy((int EndPosition, int Distance) match)
            {
                int end = match.EndPosition + 1;
                int length = Math.Min(end, pattern.Length + match.Distance);
                string before = SequenceExtensions.ReverseSequence(bases.Substring(end - length, length));
                int start = ApproximateMatcher.FindEditEndPositions(before, SequenceExtensions.ReverseSequence(pattern), match.Distance)
                    .MinBy(m => m.Distance).EndPosition;
                return (end - 1 - start, end);
            }
        }
    }

    /// <summary>Largest number of edits between a monomer and another one of its family.</summary>
    private static int MaxEdits(string monomer, CentromereSearchParameters parameters) =>
        (int)Math.Floor((1 - parameters.MinMonomerIdentity) * monomer.Length + 1e-9);

    private static List<CentromereCandidate> BuildRegions(
        List<(string Name, string Bases)> genome, List<TandemArray> family, CentromereSearchParameters parameters)
    {
        string monomer = family[0].Monomer;
        var regions = new List<CentromereCandidate>();
        long familyLength = 0;
        foreach (var chromosome in family.GroupBy(a => a.Chromosome).OrderBy(g => g.Key))
        {
            var (name, bases) = genome[chromosome.Key];
            var union = new IntervalUnion();
            var arrayUnion = new IntervalUnion();
            foreach (var array in chromosome)
            {
                union.Add(array.Start, array.End);
                arrayUnion.Add(array.Start, array.End);
            }

            familyLength += union.Intervals.Sum(array => (long)(array.End - array.Start));

            foreach (var (regionStart, regionEnd, _) in Regions().ToList())
            {
                int from = Math.Max(0, regionStart - parameters.MaxGap);
                int to = (int)Math.Min(bases.Length, (long)regionEnd + parameters.MaxGap);
                foreach (var (start, end) in FindMonomerCopies(bases[from..to], monomer, MaxEdits(monomer, parameters)))
                {
                    // A match that lies mostly in an array is the array's last or first copy run into the flank, not a copy
                    // outside it (at the identity limit such a match can reach about a quarter of a monomer past the array).
                    if (2 * arrayUnion.CoveredLength(from + start, from + end) < end - start)
                        union.Add(from + start, from + end);
                }
            }

            regions.AddRange(Regions().Select(region =>
                new CentromereCandidate(name, region.Start, region.End, monomer, region.Covered, 0)));

            IEnumerable<(int Start, int End, int Covered)> Regions() =>
                union.MergeWithin(parameters.MaxGap).Where(r => r.End - r.Start >= parameters.MinRegionLength);
        }

        return regions.ConvertAll(region => region with { FamilyLength = familyLength });
    }

    /// <summary>Sorted disjoint half-open intervals.</summary>
    private sealed class IntervalUnion
    {
        private readonly List<(int Start, int End)> _intervals = [];

        internal IReadOnlyList<(int Start, int End)> Intervals => _intervals;

        /// <summary>Intervals at most <paramref name="maxGap"/> apart as one, with the bases covered.</summary>
        internal IEnumerable<(int Start, int End, int Covered)> MergeWithin(int maxGap)
        {
            (int Start, int End, int Covered) region = default;
            foreach (var (start, end) in _intervals)
            {
                if (region.Covered > 0 && start - region.End <= maxGap)
                {
                    region = (region.Start, end, region.Covered + end - start);
                    continue;
                }

                if (region.Covered > 0)
                    yield return region;
                region = (start, end, end - start);
            }

            if (region.Covered > 0)
                yield return region;
        }

        internal void Add(int start, int end)
        {
            int first = FirstEndingAtOrAfter(start), next = first;
            for (; next < _intervals.Count && _intervals[next].Start <= end; next++)
            {
                start = Math.Min(start, _intervals[next].Start);
                end = Math.Max(end, _intervals[next].End);
            }

            _intervals.RemoveRange(first, next - first);
            _intervals.Insert(first, (start, end));
        }

        internal int CoveredLength(int start, int end)
        {
            int covered = 0;
            for (int i = FirstEndingAtOrAfter(start); i < _intervals.Count && _intervals[i].Start < end; i++)
                covered += Math.Min(end, _intervals[i].End) - Math.Max(start, _intervals[i].Start);
            return covered;
        }

        private int FirstEndingAtOrAfter(int position)
        {
            int low = 0, high = _intervals.Count;
            while (low < high)
            {
                int middle = (low + high) / 2;
                if (_intervals[middle].End < position)
                    low = middle + 1;
                else
                    high = middle;
            }

            return low;
        }
    }

    #endregion
}
