namespace Seqeron.Genomics.Population;

public static partial class PopulationGeneticsAnalyzer
{
    #region Selection scans: nSL, iHH12, unphased iHS, XP-EHH

    // The statistics below reuse the canonical EHH machinery of the iHS section (CreateEhhStepper, ClassEhhStepper,
    // PairEhhStepper, IntegrateWithStepper): they differ from iHS only in which chromosomes are compared and in what
    // is integrated. Oracles: scikit-allel 1.3.13 (nsl, xpehh) and selscan 3.2.0 (unphased iHS, iHH12, XP-EHH, nSL).

    /// <summary>
    /// Number of segregating sites by length for a core SNP (Ferrer-Admetlla et al. 2014): the mean shared haplotype
    /// length of the chromosome pairs carrying each core allele, counted in SNPs.
    /// </summary>
    /// <param name="UnstandardizedNsl">ln(SL_derived / SL_ancestral) (Ferrer-Admetlla; scikit-allel <c>nsl</c> = log(nsl1 / nsl0)).
    /// Positive: longer shared haplotypes around the derived allele. NaN when undefined. Opposite in sign to
    /// <see cref="IhsResult.UnstandardizedIHS"/>, which follows Voight's ln(iHH_A / iHH_D).</param>
    /// <param name="SlAncestral">Mean shared length (SNPs, the core included once per direction) of pairs of ancestral chromosomes.</param>
    /// <param name="SlDerived">Mean shared length (SNPs, the core included once per direction) of pairs of derived chromosomes.</param>
    /// <param name="DerivedAlleleFrequency">Frequency of the derived allele among chromosomes with a known core allele.</param>
    public readonly record struct NslResult(
        double UnstandardizedNsl,
        double SlAncestral,
        double SlDerived,
        double DerivedAlleleFrequency);

    /// <summary>Which published program's nSL definition <see cref="CalculateNsl(IReadOnlyList{string}, int, NslOptions?)"/> follows.</summary>
    public enum NslConvention
    {
        /// <summary>scikit-allel <c>nsl</c>: SL = mean number of consecutive SNPs shared by the pairs of core-allele chromosomes,
        /// no cutoff, no gap handling, to the chromosome ends (SL = 2 + Σ EHH over the SNPs on each side).</summary>
        ScikitAllel,

        /// <summary>selscan <c>--nsl</c> (3.2.0): the trapezoid integral of the EHH curve against the SNP index (step 1, scaled
        /// by GapScale/gap across wide gaps), no EHH cutoff, up to <see cref="NslOptions.MaxExtend"/> SNPs or until every
        /// chromosome is unique; sites below the MAF filter are removed from the panel first. Needs marker positions.</summary>
        Selscan,
    }

    /// <summary>Parameters of the nSL computation.</summary>
    public sealed record NslOptions
    {
        /// <summary>The nSL is NaN unless the focal SNP's minor allele frequency exceeds this value
        /// (selscan default 0.05, kept at MAF = 0.05 there; scikit-allel leaves filtering to the caller, i.e. 0).
        /// With <see cref="NslConvention.Selscan"/> the filter is selscan's: a SNP is rejected only when its minor allele
        /// count is below MinMaf · N · (1 − 1e-9), i.e. MAF = MinMaf is kept.</summary>
        public double MinMaf { get; init; } = 0.05;

        /// <summary>Characters read as missing alleles; as in scikit-allel <c>nsl</c> a pair keeps sharing across a missing allele.
        /// Must not contain '0' or '1'. Not allowed in the data with <see cref="NslConvention.Selscan"/>.</summary>
        public string MissingAlleles { get; init; } = DefaultMissingAlleles;

        /// <summary>Definition of nSL (default scikit-allel).</summary>
        public NslConvention Convention { get; init; } = NslConvention.ScikitAllel;

        /// <summary>Selscan only (<c>--trunc-ok</c>): true integrates up to the chromosome end when neither
        /// <see cref="MaxExtend"/> nor uniqueness stopped the integration earlier; false gives NaN there.</summary>
        public bool IncludeEdges { get; init; }

        /// <summary>Selscan only (<c>--keep-low-freq</c>): true keeps SNPs below <see cref="MinMaf"/> in the haplotype panel
        /// (the focal SNP is still tested against <see cref="MinMaf"/>).</summary>
        public bool KeepLowFreq { get; init; }

        /// <summary>Selscan only (<c>--gap-scale</c>, default 20000): a step across a gap wider than this counts GapScale/gap instead of 1; null = off.</summary>
        public double? GapScale { get; init; } = 20000;

        /// <summary>Selscan only (<c>--max-gap</c>, default 200000): NaN when the integration crosses a wider gap; null = off.</summary>
        public double? MaxGap { get; init; } = 200000;

        /// <summary>Selscan only (<c>--max-extend-nsl</c>, default 100): the integration stops after this many SNPs on each side of
        /// the core (SNPs left after the MAF filter); null = off.</summary>
        public int? MaxExtend { get; init; } = 100;
    }

    /// <summary>
    /// nSL at a focal SNP from phased haplotypes, as scikit-allel <c>nsl</c>: for each core allele the mean, over pairs of
    /// chromosomes carrying it, of the number of consecutive SNPs the pair shares around the core (no EHH cutoff, no gap
    /// handling, up to the chromosome ends), summed over both directions with the core counted in each; nSL is
    /// ln(SL₁/SL₀). Equivalently SL = 2 + Σ over the SNPs on each side of EHH(k), the EHH of the core-carrying pairs
    /// at the k-th SNP away (<see cref="CalculateEhhDecay"/>).
    /// </summary>
    /// <param name="haplotypes">Phased haplotypes, one string per chromosome ('0' ancestral, '1' derived at the core; missing characters of
    /// <see cref="NslOptions.MissingAlleles"/> allowed at other markers). A chromosome whose core allele is missing is not used.</param>
    /// <param name="coreIndex">Index of the focal SNP.</param>
    /// <param name="options">See <see cref="NslOptions"/>; null = defaults.</param>
    /// <returns>NaN scores when fewer than two chromosomes carry an allele or the MAF filter rejects the SNP.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Haplotype lengths differ, the core is monomorphic or holds another symbol.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="coreIndex"/> or an option is out of range.</exception>
    public static NslResult CalculateNsl(IReadOnlyList<string> haplotypes, int coreIndex, NslOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        options ??= new NslOptions();
        if (!(options.MinMaf is >= 0 and <= 0.5))
            throw new ArgumentOutOfRangeException(nameof(options), "MinMaf must be in [0, 0.5].");
        ValidateMissingAlleleSymbols(options.MissingAlleles, nameof(options));
        if (options.Convention == NslConvention.Selscan)
            throw new ArgumentException("The selscan convention needs marker positions: use the overload with positions.", nameof(options));

        int length = ValidateHaplotypeStrings(haplotypes);
        if (coreIndex < 0 || coreIndex >= length)
            throw new ArgumentOutOfRangeException(nameof(coreIndex));

        var (ancestral, derived) = SplitCoreAlleles(haplotypes, coreIndex, options.MissingAlleles);
        double derivedFreq = (double)derived.Count / (ancestral.Count + derived.Count);
        double maf = (double)Math.Min(ancestral.Count, derived.Count) / (ancestral.Count + derived.Count);
        if (!(maf > options.MinMaf))
            return new NslResult(double.NaN, double.NaN, double.NaN, derivedFreq);

        double sl0 = SharedSiteLength(haplotypes, ancestral, coreIndex, length, options.MissingAlleles);
        double sl1 = SharedSiteLength(haplotypes, derived, coreIndex, length, options.MissingAlleles);
        double score = sl0 > 0 && sl1 > 0 ? Math.Log(sl1 / sl0) : double.NaN;
        return new NslResult(score, sl0, sl1, derivedFreq);
    }

    /// <summary>
    /// nSL at a focal SNP, as <see cref="CalculateNsl(IReadOnlyList{string}, int, NslOptions?)"/> but with marker positions, which
    /// the selscan convention (<see cref="NslOptions.Convention"/>) needs for its gap rules; with the scikit-allel convention the
    /// positions are validated and otherwise unused.
    /// </summary>
    /// <param name="haplotypes">Phased haplotypes, one string per chromosome. With the selscan convention every character is '0' or '1'
    /// (selscan reads complete data).</param>
    /// <param name="positions">Marker positions, strictly increasing, one per character.</param>
    /// <param name="coreIndex">Index of the focal SNP.</param>
    /// <param name="options">See <see cref="NslOptions"/>; null = scikit-allel convention, MinMaf 0.05.</param>
    /// <returns>With the selscan convention <see cref="NslResult.SlAncestral"/> and <see cref="NslResult.SlDerived"/> are the integrated EHH
    /// areas (selscan ihh0, ihh1) and the score is their natural-log ratio ln(ihh1/ihh0) (selscan prints log10); NaN when the SNP is
    /// removed by the MAF filter, either allele has a single chromosome, the integration crosses MaxGap or reaches the chromosome end
    /// without IncludeEdges, or an area is zero.</returns>
    /// <exception cref="ArgumentException">Inconsistent input; selscan convention: a character other than '0'/'1'; monomorphic core.</exception>
    public static NslResult CalculateNsl(
        IReadOnlyList<string> haplotypes, IReadOnlyList<int> positions, int coreIndex, NslOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new NslOptions();
        if (options.Convention == NslConvention.ScikitAllel)
        {
            ValidateScanPanel(haplotypes, positions, coreIndex, null);
            return CalculateNsl(haplotypes, coreIndex, options);
        }

        if (!(options.MinMaf is >= 0 and <= 0.5) || InvalidScanLimits(options.GapScale, options.MaxGap, options.MaxExtend))
            throw new ArgumentOutOfRangeException(nameof(options), "MinMaf must be in [0, 0.5] and the limits positive.");
        ValidateMissingAlleleSymbols(options.MissingAlleles, nameof(options));
        ValidateScanPanel(haplotypes, positions, coreIndex, null);
        RejectMissingAlleles(haplotypes, options.MissingAlleles);
        foreach (string h in haplotypes)
            foreach (char c in h)
                if (c is not ('0' or '1'))
                    throw new ArgumentException("The selscan convention reads alleles '0' and '1' only.", nameof(haplotypes));

        int n = haplotypes.Count;
        int markers = positions.Count;
        var ones = new int[markers];
        foreach (string h in haplotypes)
            for (int m = 0; m < markers; m++)
                if (h[m] == '1') ones[m]++;
        if (ones[coreIndex] == 0 || ones[coreIndex] == n)
            throw new ArgumentException("The focal SNP must be polymorphic (both ancestral and derived alleles present).", nameof(haplotypes));
        double freq = (double)ones[coreIndex] / n;
        var nan = new NslResult(double.NaN, double.NaN, double.NaN, freq);

        // selscan minor_allele_below(); the loader drops such sites from the panel unless --keep-low-freq.
        bool Below(int m) => Math.Min(ones[m], n - ones[m]) < options.MinMaf * n * (1.0 - 1e-9);
        if (Below(coreIndex))
            return nan;
        var kept = Enumerable.Range(0, markers).Where(m => options.KeepLowFreq || !Below(m)).ToList();
        int core = kept.IndexOf(coreIndex);
        var keptPositions = kept.Select(m => positions[m]).ToList();
        var panel = haplotypes.Select(h => new string(kept.Select(m => h[m]).ToArray())).ToList();

        var (ancestral, derived) = SplitCoreAlleles(panel, core, string.Empty);
        if (derived.Count == 1 || ancestral.Count == 1)
            return nan; // selscan: minor allele count = 1

        double areaDerived = 0, areaAncestral = 0;
        foreach (int step in new[] { -1, +1 })
        {
            var area = SelscanNslDirection(panel, keptPositions, core, step, derived, ancestral, options);
            if (area is null)
                return nan;
            areaDerived += area.Value.Derived;
            areaAncestral += area.Value.Ancestral;
        }

        double score = areaDerived > 0 && areaAncestral > 0 ? Math.Log(areaDerived / areaAncestral) : double.NaN;
        return new NslResult(score, areaAncestral, areaDerived, freq);
    }

    /// <summary>One direction of selscan's nSL integration (calc_ehh_unidirection with --nsl): null when the core is skipped.</summary>
    private static (double Derived, double Ancestral)? SelscanNslDirection(
        IReadOnlyList<string> panel, IReadOnlyList<int> positions, int core, int step,
        IReadOnlyList<int> derived, IReadOnlyList<int> ancestral, NslOptions options)
    {
        var stepperDerived = new ClassEhhStepper(panel, derived, string.Empty, removeMissing: false);
        var stepperAncestral = new ClassEhhStepper(panel, ancestral, string.Empty, removeMissing: false);
        double areaDerived = 0, areaAncestral = 0, prevDerived = 1, prevAncestral = 1;
        int previous = core, marker = core;

        while (true)
        {
            if (marker + step < 0 || marker + step >= positions.Count)
            {
                if (!options.IncludeEdges)
                    return null;
                break;
            }

            marker += step;
            double gap = Math.Abs((double)positions[marker] - positions[previous]);
            double distance = SelscanGapScale(options.GapScale, gap);
            if (options.MaxGap.HasValue && gap > options.MaxGap.Value)
                return null;
            previous = marker;

            double ehhDerived = stepperDerived.Step(marker), ehhAncestral = stepperAncestral.Step(marker);
            areaDerived += (prevDerived + ehhDerived) * 0.5 * distance;
            areaAncestral += (prevAncestral + ehhAncestral) * 0.5 * distance;
            prevDerived = ehhDerived;
            prevAncestral = ehhAncestral;

            if (stepperDerived.Sizes.Count == derived.Count && stepperAncestral.Sizes.Count == ancestral.Count)
                break; // every chromosome is unique
            if (options.MaxExtend.HasValue && Math.Abs(marker - core) >= options.MaxExtend.Value)
                break;
        }

        return (areaDerived, areaAncestral);
    }

    /// <summary>Mean shared suffix length (SNPs) of the pairs of <paramref name="carriers"/> on both sides of the core.</summary>
    private static double SharedSiteLength(
        IReadOnlyList<string> haplotypes, IReadOnlyList<int> carriers, int coreIndex, int markerCount, string missingAlleles)
    {
        if (carriers.Count < 2)
            return double.NaN;

        double total = 0;
        foreach (int step in new[] { +1, -1 })
        {
            var stepper = CreateEhhStepper(haplotypes, carriers, missingAlleles, MissingAlleleHandling.AssumeShared,
                coreIndex, markerCount, step);
            double side = 1; // the core SNP itself: every pair is identical there
            for (int marker = coreIndex + step; marker >= 0 && marker < markerCount; marker += step)
                side += stepper.Step(marker);
            total += side;
        }

        return total;
    }

    /// <summary>
    /// Integrated EHH of the two most frequent haplotypes merged, iHH12 (Torres et al. 2018; Garud et al. 2015 for
    /// H12), as computed by selscan <c>--ihh12</c>.
    /// </summary>
    /// <param name="Ihh12">Σ over both directions of the trapezoid area under EHH12 (selscan, natural units of the integration axis);
    /// NaN when EHH12 does not decay before a chromosome end (unless <see cref="IhsOptions.IncludeEdges"/>) or a gap exceeds
    /// <see cref="IhsOptions.MaxGap"/>.</param>
    /// <param name="DerivedAlleleFrequency">Frequency of the '1' core allele.</param>
    public readonly record struct Ihh12Result(double Ihh12, double DerivedAlleleFrequency);

    /// <summary>
    /// iHH12 at a focal SNP: EHH12(k) = [Σ_h C(n_h,2) − C(n₁,2) − C(n₂,2) + C(n₁+n₂,2)] / C(N,2), where n_h are the counts of the
    /// distinct haplotypes over the window from the core (the core allele included) to marker k of <b>all</b> N chromosomes and
    /// n₁ ≥ n₂ are the two largest counts (the two most frequent haplotypes treated as one). EHH12 is 1 at the core and
    /// integrated by the trapezoid rule, with selscan's stopping rules (cutoff, gap scaling, maximum gap, maximum extension).
    /// </summary>
    /// <param name="haplotypes">Phased haplotypes without missing alleles, one string per chromosome; any character is an allele symbol,
    /// the core must be '0' or '1'.</param>
    /// <param name="positions">Marker positions, strictly increasing.</param>
    /// <param name="coreIndex">Index of the focal SNP.</param>
    /// <param name="options">The <see cref="IhsOptions"/> members MinEhh, IncludeEdges, MinMaf (iHH12 is NaN unless MAF &gt; MinMaf; selscan keeps MAF = 0.05),
    /// GapScale, MaxGap and MaxExtend apply; MissingData and MissingAlleles do not (selscan reads complete 0/1 data). null = Voight defaults.</param>
    /// <param name="mapPositions">Optional genetic-map positions to integrate over.</param>
    /// <exception cref="ArgumentException">Inconsistent input, a missing character, or a core that is not '0'/'1'.</exception>
    public static Ihh12Result CalculateIhh12(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        int coreIndex,
        IhsOptions? options = null,
        IReadOnlyList<double>? mapPositions = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new IhsOptions();
        ValidateScanOptions(options);
        if (options.IsAccessible != null)
            throw new ArgumentException("An accessibility mask is defined for iHS and scikit-allel XP-EHH only.", nameof(options));
        var map = ValidateScanPanel(haplotypes, positions, coreIndex, mapPositions);
        RejectMissingAlleles(haplotypes, options.MissingAlleles);

        int ones = 0;
        foreach (string h in haplotypes)
        {
            if (h[coreIndex] == '1') ones++;
            else if (h[coreIndex] != '0')
                throw new ArgumentException("Core alleles must be '0' (ancestral) or '1' (derived).", nameof(haplotypes));
        }

        int n = haplotypes.Count;
        double freq = (double)ones / n;
        if (!(Math.Min(ones, n - ones) / (double)n > options.MinMaf))
            return new Ihh12Result(double.NaN, freq);
        if (n < 2)
            return new Ihh12Result(double.NaN, freq);

        var all = Enumerable.Range(0, n).ToList();
        double total = 0;
        foreach (int step in new[] { +1, -1 })
        {
            var stepper = new Ehh12Stepper(haplotypes, all);
            stepper.Step(coreIndex); // the core allele splits the sample in two groups; EHH12 = 1 there
            double area = IntegrateWithStepper(stepper, 1, positions, map, coreIndex, step, options);
            if (double.IsNaN(area))
                return new Ihh12Result(double.NaN, freq);
            total += area;
        }

        return new Ihh12Result(total, freq);
    }

    /// <summary>EHH12 of the whole sample over the window from the core to the current marker.</summary>
    private sealed class Ehh12Stepper : IEhhStepper
    {
        private readonly ClassEhhStepper _classes;
        private readonly int _count;

        public Ehh12Stepper(IReadOnlyList<string> haplotypes, IReadOnlyList<int> chromosomes)
        {
            _classes = new ClassEhhStepper(haplotypes, chromosomes, string.Empty, removeMissing: false);
            _count = chromosomes.Count;
        }

        public double Step(int marker)
        {
            _classes.Step(marker);
            int first = 0, second = 0;
            double sum = 0;
            foreach (int size in _classes.Sizes)
            {
                sum += Choose2(size);
                if (size > first) { second = first; first = size; }
                else if (size > second) second = size;
            }

            return (sum - Choose2(first) - Choose2(second) + Choose2(first + second)) / Choose2(_count);
        }
    }

    /// <summary>
    /// Result of the unphased iHS (selscan <c>--unphased</c>, multilocus genotypes): the integrated multilocus-genotype
    /// homozygosities of the two homozygous classes and of their complements.
    /// </summary>
    /// <param name="Score">The unphased iHS: the larger of ln(iHH₂/ciHH₂) and ln(iHH₀/ciHH₀) when that is the first, otherwise
    /// −ln(iHH₀/ciHH₀) (selscan; natural logarithm here, selscan prints log₁₀). NaN when undefined.</param>
    /// <param name="IhhDerived">iHH₂: integrated EHH of the individuals homozygous for the derived allele (genotype 2).</param>
    /// <param name="IhhAncestral">iHH₀: integrated EHH of the individuals homozygous for the ancestral allele (genotype 0).</param>
    /// <param name="CihhDerived">ciHH₂: integrated EHH of the individuals that are not derived homozygotes (genotypes 0 and 1).</param>
    /// <param name="CihhAncestral">ciHH₀: integrated EHH of the individuals that are not ancestral homozygotes (genotypes 1 and 2).</param>
    /// <param name="DerivedAlleleFrequency">Derived allele frequency (genotype sum / 2N).</param>
    public readonly record struct UnphasedIhsResult(
        double Score,
        double IhhDerived,
        double IhhAncestral,
        double CihhDerived,
        double CihhAncestral,
        double DerivedAlleleFrequency);

    /// <summary>Parameters of the unphased iHS (selscan defaults).</summary>
    public sealed record UnphasedIhsOptions
    {
        /// <summary>EHH cutoff: a genotype class stops integrating when its EHH is ≤ this (selscan <c>--cutoff</c>).</summary>
        public double MinEhh { get; init; } = 0.05;

        /// <summary>true: integrate up to a chromosome end (selscan <c>--trunc-ok</c>); false: NaN when EHH has not decayed.</summary>
        public bool IncludeEdges { get; init; }

        /// <summary>NaN unless the minor allele frequency is at least this (selscan <c>--maf</c>, kept at equality).</summary>
        public double MinMaf { get; init; } = 0.05;

        /// <summary>Gaps wider than this are rescaled by GapScale/gap (selscan <c>--gap-scale</c>); null = off.</summary>
        public double? GapScale { get; init; } = 20000;

        /// <summary>NaN when the integration crosses a gap wider than this (selscan <c>--max-gap</c>); null = off.</summary>
        public double? MaxGap { get; init; } = 200000;

        /// <summary>The integration stops at the first marker at least this far from the core (selscan <c>--max-extend</c>,
        /// default 1,000,000); null = off.</summary>
        public double? MaxExtend { get; init; } = 1000000;
    }

    /// <summary>
    /// Unphased iHS from multilocus genotypes (selscan <c>--ihs --unphased</c>; Szpiech &amp; Hernandez 2014; Voight et al. 2006).
    /// Individuals are grouped by their genotype string (0/1/2 = copies of the derived allele) over the window from the core.
    /// EHH of a genotype class is Σ_g n_g(n_g−1) / [n_c(n_c−1)] over the groups of that class; the integral is taken up to the
    /// cutoff separately for the two homozygous classes (iHH₀, iHH₂) and, over the whole run, for the complements
    /// (ciHH₀: not ancestral homozygotes, ciHH₂: not derived homozygotes).
    /// </summary>
    /// <param name="genotypes">One string per individual, one character per marker: '0', '1' or '2' (no missing data).</param>
    /// <param name="positions">Marker positions, strictly increasing.</param>
    /// <param name="coreIndex">Index of the focal SNP.</param>
    /// <param name="options">See <see cref="UnphasedIhsOptions"/>; null = selscan defaults.</param>
    /// <param name="mapPositions">Optional genetic-map positions to integrate over (gap rules use the physical positions).</param>
    /// <returns>NaN scores when the SNP fails the MAF/heterozygosity filters, is monomorphic, an area is zero, EHH does not decay
    /// before a chromosome end (unless IncludeEdges) or a gap exceeds MaxGap.</returns>
    /// <exception cref="ArgumentException">Inconsistent input or a character other than 0, 1, 2.</exception>
    public static UnphasedIhsResult CalculateUnphasedIHS(
        IReadOnlyList<string> genotypes,
        IReadOnlyList<int> positions,
        int coreIndex,
        UnphasedIhsOptions? options = null,
        IReadOnlyList<double>? mapPositions = null)
    {
        ArgumentNullException.ThrowIfNull(genotypes);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new UnphasedIhsOptions();
        if (!(options.MinEhh is >= 0 and < 1) || !(options.MinMaf is >= 0 and <= 0.5)
            || InvalidScanLimits(options.GapScale, options.MaxGap, options.MaxExtend))
            throw new ArgumentOutOfRangeException(nameof(options), "MinEhh must be in [0, 1), MinMaf in [0, 0.5], limits positive.");
        var map = ValidateScanPanel(genotypes, positions, coreIndex, mapPositions);
        foreach (string g in genotypes)
            foreach (char c in g)
                if (c is not ('0' or '1' or '2'))
                    throw new ArgumentException("Unphased genotypes are coded 0, 1 or 2 (copies of the derived allele); missing data is not defined.", nameof(genotypes));

        int n = genotypes.Count;
        var count = new int[3];
        foreach (string g in genotypes)
            count[g[coreIndex] - '0']++;
        double freq = (count[1] + 2.0 * count[2]) / (2.0 * n);
        var nan = new UnphasedIhsResult(double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, freq);

        // selscan: minor_allele_below(), then monomorphic / "too many hets" cores are skipped.
        double minor = Math.Min(count[1] + 2.0 * count[2], 2.0 * n - (count[1] + 2.0 * count[2]));
        if (minor < options.MinMaf * 2.0 * n * (1.0 - 1e-9))
            return nan;
        if (count[0] == n || count[1] == n || count[2] == n)
            return nan;
        if ((double)count[1] / n > 1 - options.MinMaf)
            return nan;

        var down = UnphasedDirection(genotypes, positions, map, coreIndex, -1, count, options);
        if (down is null)
            return nan;
        var up = UnphasedDirection(genotypes, positions, map, coreIndex, +1, count, options);
        if (up is null)
            return nan;

        double ihh2 = down[0] + up[0], ihh0 = down[1] + up[1], cihh2 = down[2] + up[2], cihh0 = down[3] + up[3];
        if (ihh2 == 0 || cihh2 == 0 || ihh0 == 0 || cihh0 == 0)
            return new UnphasedIhsResult(double.NaN, ihh2, ihh0, cihh2, cihh0, freq);

        double s2 = Math.Log(ihh2 / cihh2), s0 = Math.Log(ihh0 / cihh0);
        return new UnphasedIhsResult(s2 > s0 ? s2 : -s0, ihh2, ihh0, cihh2, cihh0, freq);
    }

    /// <summary>One direction of the selscan unphased integration: {iHH₂, iHH₀, ciHH₂, ciHH₀}, or null when the core is skipped.</summary>
    private static double[]? UnphasedDirection(
        IReadOnlyList<string> genotypes,
        IReadOnlyList<int> positions,
        IReadOnlyList<double> map,
        int coreIndex,
        int step,
        int[] coreCount,
        UnphasedIhsOptions options)
    {
        int n = genotypes.Count, markers = positions.Count;
        var chromosomes = Enumerable.Range(0, n).ToList();
        var stepper = new ClassEhhStepper(genotypes, chromosomes, string.Empty, removeMissing: false);
        stepper.Step(coreIndex); // groups = the genotype classes at the core

        // Core genotype of every individual, normalisers n(n-1) of the classes and of their complements.
        var core = new int[n];
        for (int i = 0; i < n; i++)
            core[i] = genotypes[i][coreIndex] - '0';
        var norm = new double[3];
        var normNot = new double[3];
        for (int k = 0; k < 3; k++)
        {
            norm[k] = (double)coreCount[k] * (coreCount[k] - 1);
            normNot[k] = (double)(n - coreCount[k]) * (n - coreCount[k] - 1);
        }

        double[] prevEhh = { 1, 1, 1 }, prevCehh = { 1, 1, 1 };
        double[] currEhh = { norm[0], norm[1], norm[2] };
        double[] ihh = new double[3], cihh = new double[3];
        int previous = coreIndex;
        int marker = coreIndex;

        while (true)
        {
            double e2 = norm[2] != 0 ? currEhh[2] / norm[2] : prevEhh[2];
            double e0 = norm[0] != 0 ? currEhh[0] / norm[0] : prevEhh[0];
            if (e2 <= options.MinEhh && e0 <= options.MinEhh)
                break;

            if (marker + step < 0 || marker + step >= markers)
            {
                if (!options.IncludeEdges)
                    return null;
                break;
            }

            marker += step;
            double gap = Math.Abs((double)positions[marker] - positions[previous]);
            double scale = SelscanGapScale(options.GapScale, gap);
            double distance = Math.Abs(map[marker] - map[previous]) * scale;
            if (options.MaxGap.HasValue && gap > options.MaxGap.Value)
                return null;
            previous = marker;

            stepper.Step(marker);
            var sizes = new Dictionary<int, int>();
            var groupCore = new Dictionary<int, int>();
            for (int i = 0; i < n; i++)
            {
                int cls = stepper.ClassOf(i);
                sizes[cls] = sizes.GetValueOrDefault(cls) + 1;
                groupCore[cls] = core[i];
            }

            double sum0 = 0, sum2 = 0, csum0 = 0, csum2 = 0;
            foreach (var (cls, size) in sizes)
            {
                double pairs = (double)size * (size - 1);
                switch (groupCore[cls])
                {
                    case 0: sum0 += pairs; csum2 += pairs; break;
                    case 1: csum2 += pairs; csum0 += pairs; break;
                    default: sum2 += pairs; csum0 += pairs; break;
                }
            }

            UnphasedArea(ref ihh[0], ref prevEhh[0], ref currEhh[0], sum0, norm[0], distance, options.MinEhh);
            UnphasedArea(ref ihh[2], ref prevEhh[2], ref currEhh[2], sum2, norm[2], distance, options.MinEhh);
            UnphasedComplementArea(ref cihh[0], ref prevCehh[0], csum0, normNot[0], distance);
            UnphasedComplementArea(ref cihh[2], ref prevCehh[2], csum2, normNot[2], distance);

            if (sizes.Count == n)
                break; // every individual has a unique multilocus genotype
            if (options.MaxExtend.HasValue && Math.Abs((double)positions[marker] - positions[coreIndex]) >= options.MaxExtend.Value)
                break;
        }

        return new[] { ihh[2], ihh[0], cihh[2], cihh[0] };
    }

    private static void UnphasedArea(ref double area, ref double prev, ref double curr, double sum, double norm, double distance, double cutoff)
    {
        if (!(prev > cutoff))
            return;

        curr = sum;
        if (norm != 0)
        {
            area += (curr / norm + prev) * 0.5 * distance;
            prev = curr / norm;
        }
        else
        {
            area += prev * 0.5 * distance;
            prev = 0; // fewer than two individuals: only the first two points are used (selscan)
        }
    }

    private static void UnphasedComplementArea(ref double area, ref double prev, double sum, double norm, double distance)
    {
        if (norm != 0)
        {
            area += (sum / norm + prev) * 0.5 * distance;
            prev = sum / norm;
        }
        else
        {
            area += prev * 0.5 * distance;
            prev = 0;
        }
    }

    /// <summary>Which definition of XP-EHH <see cref="ScanXpEhh"/> uses.</summary>
    public enum XpEhhMethod
    {
        /// <summary>
        /// scikit-allel <c>xpehh</c>: the unstandardized score is ln(iHH₁/iHH₂), the iHH of each population being the integral of
        /// its own EHH (homozygosity of the whole population sample over the window from the SNP, the SNP included) up to
        /// <see cref="XpEhhOptions.MinEhh"/> in that population.
        /// </summary>
        ScikitAllel = 0,

        /// <summary>
        /// selscan <c>--xpehh</c> (Sabeti et al. 2007): both populations are integrated over the same range, up to the point
        /// where the EHH of the pooled sample decays to <see cref="XpEhhOptions.MinEhh"/>.
        /// </summary>
        Selscan = 1,
    }

    /// <summary>Parameters of <see cref="ScanXpEhh"/>.</summary>
    public sealed record XpEhhOptions
    {
        /// <summary>Definition of XP-EHH.</summary>
        public XpEhhMethod Method { get; init; } = XpEhhMethod.ScikitAllel;

        /// <summary>EHH cutoff (scikit-allel <c>min_ehh</c>, selscan <c>--cutoff</c>).</summary>
        public double MinEhh { get; init; } = 0.05;

        /// <summary>Integrate to the chromosome edge when EHH has not decayed (scikit-allel <c>include_edges</c>, selscan <c>--trunc-ok</c>); otherwise NaN.</summary>
        public bool IncludeEdges { get; init; }

        /// <summary>Gaps wider than this are rescaled by GapScale/gap; null = off.</summary>
        public double? GapScale { get; init; } = 20000;

        /// <summary>NaN when a gap wider than this is crossed; null = off.</summary>
        public double? MaxGap { get; init; } = 200000;

        /// <summary>Stop at the first marker at least this far from the core (selscan <c>--max-extend</c>, 1,000,000 there); null = off.</summary>
        public double? MaxExtend { get; init; }

        /// <summary>Genome accessibility mask as <see cref="IhsOptions.IsAccessible"/> (scikit-allel <c>xpehh</c>
        /// <c>is_accessible</c>); <see cref="XpEhhMethod.ScikitAllel"/> only. null = off.</summary>
        public IReadOnlyList<bool>? IsAccessible
        {
            get => _isAccessible;
            init => _isAccessible = AccessibilityMask.Snapshot(value);
        }

        private readonly IReadOnlyList<bool>? _isAccessible;

        /// <summary>Missing alleles in the haplotypes (<see cref="XpEhhMethod.ScikitAllel"/> only; default: sharing continues as in scikit-allel).</summary>
        public MissingAlleleHandling MissingData { get; init; } = MissingAlleleHandling.AssumeShared;

        /// <summary>Characters read as missing alleles (<see cref="XpEhhMethod.ScikitAllel"/> only).</summary>
        public string MissingAlleles { get; init; } = DefaultMissingAlleles;
    }

    /// <summary>
    /// Unstandardized cross-population EHH (XP-EHH, Sabeti et al. 2007) at every marker: ln(iHH₁/iHH₂), positive when the
    /// haplotypes of population 1 are longer. See <see cref="XpEhhMethod"/> for the two published definitions
    /// (scikit-allel <c>xpehh</c>, selscan <c>--xpehh</c>).
    /// </summary>
    /// <param name="haplotypes1">Phased haplotypes of population 1, one string per chromosome, one character per marker.</param>
    /// <param name="haplotypes2">Phased haplotypes of population 2 (a different number of chromosomes is allowed).</param>
    /// <param name="positions">Marker positions, strictly increasing, shared by both populations.</param>
    /// <param name="options">See <see cref="XpEhhOptions"/>; null = scikit-allel defaults.</param>
    /// <param name="mapPositions">Optional genetic-map positions to integrate over.</param>
    /// <returns>One score per marker; NaN where undefined (an iHH is zero or NaN, a population has fewer than two chromosomes,
    /// the SNP is not variable in the pooled sample for selscan). scikit-allel returns ±∞ for a zero iHH; this method returns NaN.</returns>
    /// <exception cref="ArgumentException">Inconsistent input.</exception>
    public static IReadOnlyList<double> ScanXpEhh(
        IReadOnlyList<string> haplotypes1,
        IReadOnlyList<string> haplotypes2,
        IReadOnlyList<int> positions,
        XpEhhOptions? options = null,
        IReadOnlyList<double>? mapPositions = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes1);
        ArgumentNullException.ThrowIfNull(haplotypes2);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new XpEhhOptions();
        if (!(options.MinEhh is >= 0 and < 1) || InvalidScanLimits(options.GapScale, options.MaxGap, options.MaxExtend))
            throw new ArgumentOutOfRangeException(nameof(options), "MinEhh must be in [0, 1), limits positive.");
        if (!Enum.IsDefined(options.Method))
            throw new ArgumentOutOfRangeException(nameof(options), options.Method, "Unknown XP-EHH method.");
        ValidateMissingHandling(options.MissingData);
        ValidateMissingAlleleSymbols(options.MissingAlleles, nameof(options), allowDigits: true);
        if (haplotypes1.Count == 0 || haplotypes2.Count == 0)
            throw new ArgumentException("Each population needs at least one haplotype.");

        if (options.IsAccessible != null && options.Method == XpEhhMethod.Selscan)
            throw new ArgumentException("An accessibility mask is defined for the scikit-allel method only.", nameof(options));
        var map = ValidateScanPanel(haplotypes1, positions, 0, mapPositions);
        ValidateScanPanel(haplotypes2, positions, 0, null);
        ValidateAccessibility(options.IsAccessible, positions, nameof(options));

        var ihsOptions = new IhsOptions
        {
            MinEhh = options.MinEhh,
            IncludeEdges = options.IncludeEdges,
            MinMaf = 0,
            GapScale = options.GapScale,
            MaxGap = options.MaxGap,
            MaxExtend = options.MaxExtend,
            IsAccessible = options.IsAccessible,
            MissingData = options.MissingData,
            MissingAlleles = options.MissingAlleles,
        };

        var scores = new double[positions.Count];
        if (options.Method == XpEhhMethod.Selscan)
        {
            RejectMissingAlleles(haplotypes1, options.MissingAlleles);
            RejectMissingAlleles(haplotypes2, options.MissingAlleles);

            // selscan drops the sites that are monomorphic in the two populations combined before the scan: they take no
            // part in the haplotypes and in the distances between neighbouring markers (their own score is undefined).
            var kept = new List<int>();
            for (int m = 0; m < scores.Length; m++)
            {
                char first = haplotypes1[0][m];
                bool variable = haplotypes1.Any(h => h[m] != first) || haplotypes2.Any(h => h[m] != first);
                scores[m] = double.NaN;
                if (variable)
                    kept.Add(m);
            }

            string[] Restrict(IReadOnlyList<string> source) =>
                source.Select(h => new string(kept.Select(m => h[m]).ToArray())).ToArray();
            var hap1 = Restrict(haplotypes1);
            var hap2 = Restrict(haplotypes2);
            var keptPositions = kept.Select(m => positions[m]).ToArray();
            var keptMap = kept.Select(m => map[m]).ToArray();
            for (int k = 0; k < kept.Count; k++)
                scores[kept[k]] = SelscanXpEhhAt(hap1, hap2, keptPositions, keptMap, k, ihsOptions);
            return scores;
        }

        var all1 = Enumerable.Range(0, haplotypes1.Count).ToList();
        var all2 = Enumerable.Range(0, haplotypes2.Count).ToList();
        for (int m = 0; m < scores.Length; m++)
        {
            double ihh1 = WholeSampleIhh(haplotypes1, all1, positions, map, m, ihsOptions);
            double ihh2 = WholeSampleIhh(haplotypes2, all2, positions, map, m, ihsOptions);
            scores[m] = ihh1 > 0 && ihh2 > 0 && !double.IsNaN(ihh1) && !double.IsNaN(ihh2) ? Math.Log(ihh1 / ihh2) : double.NaN;
        }

        return scores;
    }

    /// <summary>iHH of the whole sample at <paramref name="core"/>: both directions of the integrated site-inclusive EHH (scikit-allel <c>ihh_scan</c>).</summary>
    private static double WholeSampleIhh(
        IReadOnlyList<string> haplotypes, IReadOnlyList<int> chromosomes, IReadOnlyList<int> positions,
        IReadOnlyList<double> map, int core, IhsOptions options)
    {
        if (chromosomes.Count < 2)
            return double.NaN;

        double total = 0;
        foreach (int step in new[] { +1, -1 })
        {
            // Origin one step behind the core so that the stepper's first step is the core marker itself.
            var stepper = CreateEhhStepper(haplotypes, chromosomes, options.MissingAlleles, options.MissingData,
                core - step, positions.Count, step);
            double start = stepper.Step(core);
            if (double.IsNaN(start))
                return double.NaN;
            if (start <= options.MinEhh)
                continue; // scikit-allel: homozygosity at the SNP already at the cutoff, area 0
            double area = IntegrateWithStepper(stepper, start, positions, map, core, step, options);
            if (double.IsNaN(area))
                return double.NaN;
            total += area;
        }

        return total;
    }

    /// <summary>selscan XP-EHH at one marker: ln(iHH₁/iHH₂), both integrated over the range where the pooled EHH exceeds the cutoff.</summary>
    private static double SelscanXpEhhAt(
        IReadOnlyList<string> haplotypes1, IReadOnlyList<string> haplotypes2, IReadOnlyList<int> positions,
        IReadOnlyList<double> map, int core, IhsOptions options)
    {
        if (haplotypes1.Count < 2 || haplotypes2.Count < 2)
            return double.NaN;

        // "No variation": every pooled chromosome carries the same allele at the SNP.
        char first = haplotypes1[0][core];
        if (haplotypes1.All(h => h[core] == first) && haplotypes2.All(h => h[core] == first))
            return double.NaN;

        var pooled = haplotypes1.Concat(haplotypes2).ToList();
        double ihh1 = 0, ihh2 = 0;
        foreach (int step in new[] { +1, -1 })
        {
            var s1 = new ClassEhhStepper(haplotypes1, Enumerable.Range(0, haplotypes1.Count).ToList(), string.Empty, false);
            var s2 = new ClassEhhStepper(haplotypes2, Enumerable.Range(0, haplotypes2.Count).ToList(), string.Empty, false);
            var sp = new ClassEhhStepper(pooled, Enumerable.Range(0, pooled.Count).ToList(), string.Empty, false);
            double prev1 = s1.Step(core), prev2 = s2.Step(core), pooledEhh = sp.Step(core);
            int previous = core, marker = core;
            while (!(pooledEhh <= options.MinEhh))
            {
                if (marker + step < 0 || marker + step >= positions.Count)
                {
                    if (!options.IncludeEdges)
                        return double.NaN;
                    break;
                }

                marker += step;
                double gap = Math.Abs((double)positions[marker] - positions[previous]);
                if (options.MaxGap.HasValue && gap > options.MaxGap.Value)
                    return double.NaN;
                double scale = SelscanGapScale(options.GapScale, gap);
                double distance = Math.Abs(map[marker] - map[previous]) * scale;
                previous = marker;

                double cur1 = s1.Step(marker), cur2 = s2.Step(marker);
                pooledEhh = sp.Step(marker);
                ihh1 += 0.5 * distance * (cur1 + prev1);
                ihh2 += 0.5 * distance * (cur2 + prev2);
                prev1 = cur1;
                prev2 = cur2;

                if (options.MaxExtend.HasValue && Math.Abs((double)positions[marker] - positions[core]) >= options.MaxExtend.Value)
                    break;
            }
        }

        return ihh1 > 0 && ihh2 > 0 ? Math.Log(ihh1 / ihh2) : double.NaN;
    }

    // ---- shared validation of the scan inputs ---------------------------------------------------------------

    private static void ValidateMissingAlleleSymbols(string? missingAlleles, string paramName, bool allowDigits = false)
    {
        if (missingAlleles is null || (!allowDigits && (missingAlleles.Contains('0') || missingAlleles.Contains('1'))))
            throw new ArgumentOutOfRangeException(paramName, "MissingAlleles must be a string without '0' and '1'.");
    }

    private static void ValidateScanOptions(IhsOptions options)
    {
        if (!(options.MinEhh is >= 0 and < 1) || !(options.MinMaf is >= 0 and <= 0.5)
            || InvalidScanLimits(options.GapScale, options.MaxGap, options.MaxExtend))
            throw new ArgumentOutOfRangeException(nameof(options), "MinEhh must be in [0, 1), MinMaf in [0, 0.5], limits positive.");
        ValidateMissingAlleleSymbols(options.MissingAlleles, nameof(options));
    }

    /// <summary>Checks equal lengths; returns that length.</summary>
    // A limit that is given must be positive (NaN is rejected too).
    private static bool InvalidScanLimits(double? gapScale, double? maxGap, double? maxExtend)
    {
        static bool Invalid(double? limit) => limit is { } value && !(value > 0);
        return Invalid(gapScale) || Invalid(maxGap) || Invalid(maxExtend);
    }

    // selscan: the factor min(1, gapScale/gap) applied to an inter-marker distance.
    private static double SelscanGapScale(double? gapScale, double gap) =>
        gapScale.HasValue ? Math.Min(1.0, gapScale.Value / gap) : 1.0;

    private static int ValidateHaplotypeStrings(IReadOnlyList<string> haplotypes, string paramName = "haplotypes")
    {
        if (haplotypes.Count == 0)
            throw new ArgumentException("At least one haplotype is required.", paramName);
        int length = haplotypes[0]?.Length ?? throw new ArgumentException("Haplotype strings cannot be null.", paramName);
        foreach (string h in haplotypes)
            if (h is null || h.Length != length)
                throw new ArgumentException("All haplotypes must have the same length.", paramName);
        return length;
    }

    /// <summary>Validates haplotypes/positions/core/map; returns the integration axis.</summary>
    private static IReadOnlyList<double> ValidateScanPanel(
        IReadOnlyList<string> haplotypes, IReadOnlyList<int> positions, int coreIndex, IReadOnlyList<double>? mapPositions)
    {
        if (haplotypes.Count == 0)
            throw new ArgumentException("At least one haplotype is required.", nameof(haplotypes));
        if (coreIndex < 0 || coreIndex >= positions.Count)
            throw new ArgumentOutOfRangeException(nameof(coreIndex));
        ValidateIncreasingPositions(positions);
        ValidateHaplotypeRows(haplotypes, positions.Count);
        return ValidateMapPositions(mapPositions, positions);
    }

    private static void ValidateIncreasingPositions(IReadOnlyList<int> positions)
    {
        for (int i = 1; i < positions.Count; i++)
            if (positions[i] <= positions[i - 1])
                throw new ArgumentException("Positions must be strictly increasing.", nameof(positions));
    }

    private static void ValidateHaplotypeRows(IReadOnlyList<string> haplotypes, int markerCount)
    {
        foreach (string h in haplotypes)
        {
            if (h is null)
                throw new ArgumentException("Haplotype strings cannot be null.", nameof(haplotypes));
            if (h.Length != markerCount)
                throw new ArgumentException("Each haplotype must have one allele per position.", nameof(haplotypes));
        }
    }

    // The genetic map when given (finite, non-decreasing), otherwise the physical positions.
    private static IReadOnlyList<double> ValidateMapPositions(
        IReadOnlyList<double>? mapPositions, IReadOnlyList<int> positions)
    {
        if (mapPositions is null)
            return new DoubleView(positions);
        if (mapPositions.Count != positions.Count)
            throw new ArgumentException("mapPositions must have one value per position.", nameof(mapPositions));
        for (int i = 0; i < mapPositions.Count; i++)
            if (double.IsNaN(mapPositions[i]) || double.IsInfinity(mapPositions[i]) || (i > 0 && mapPositions[i] < mapPositions[i - 1]))
                throw new ArgumentException("mapPositions must be finite and non-decreasing.", nameof(mapPositions));
        return mapPositions;
    }

    private static void RejectMissingAlleles(IReadOnlyList<string> haplotypes, string missingAlleles)
    {
        foreach (string h in haplotypes)
            foreach (char c in h)
                if (missingAlleles.Contains(c))
                    throw new ArgumentException("This statistic (selscan) is defined for complete haplotypes; a missing allele was found.", nameof(haplotypes));
    }

    /// <summary>Ancestral ('0') and derived ('1') carriers of the core; other core symbols that are not missing throw; a chromosome with a missing core is left out.</summary>
    private static (List<int> Ancestral, List<int> Derived) SplitCoreAlleles(
        IReadOnlyList<string> haplotypes, int coreIndex, string missingAlleles)
    {
        var ancestral = new List<int>();
        var derived = new List<int>();
        for (int h = 0; h < haplotypes.Count; h++)
        {
            char allele = haplotypes[h][coreIndex];
            if (allele == '0') ancestral.Add(h);
            else if (allele == '1') derived.Add(h);
            else if (!missingAlleles.Contains(allele))
                throw new ArgumentException("Core alleles must be '0' (ancestral), '1' (derived) or missing.", nameof(haplotypes));
        }

        if (ancestral.Count == 0 || derived.Count == 0)
            throw new ArgumentException("The focal SNP must be polymorphic (both ancestral and derived alleles present).", nameof(haplotypes));
        return (ancestral, derived);
    }

    #endregion
}
