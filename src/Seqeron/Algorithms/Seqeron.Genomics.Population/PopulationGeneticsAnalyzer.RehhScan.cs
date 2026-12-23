namespace Seqeron.Genomics.Population;

public static partial class PopulationGeneticsAnalyzer
{
    #region rehh scan: iHH, iES, inES, unphased data, Rsb and XP-EHH from EHHS

    // A port of the C code of rehh 3.2.3 (Gautier & Vitalis 2012; Klassmann & Gautier 2022): haplotypes.c (init_allele_hap,
    // init_site_hap, update_hap), homozygosity.c, calc_ehh.c, calc_ehhs.c, integrate.c, CALL_SCAN_HH.c and the R functions
    // ihh2ihs, ies2xpehh and ines2rsb. It is kept apart from the iHS code above because rehh integrates differently (the
    // area above a lower bound, a linearly interpolated last segment) and handles unphased data by individuals.

    /// <summary>Parameters of <see cref="ScanRehh"/> (rehh <c>scan_hh</c>, defaults as there).</summary>
    public sealed record RehhScanOptions
    {
        /// <summary>The calculation of a curve stops when fewer chromosomes than this remain (missing data).</summary>
        public int LimHaplo { get; init; } = 2;

        /// <summary>The calculation stops when fewer homozygous chromosomes than this remain (unphased data).</summary>
        public int LimHomoHaplo { get; init; } = 2;

        /// <summary>EHH stops being evaluated at this value.</summary>
        public double LimEhh { get; init; } = 0.05;

        /// <summary>EHHS stops being evaluated at this value.</summary>
        public double LimEhhs { get; init; } = 0.05;

        /// <summary>true: the chromosomes are phased. false: consecutive pairs of chromosomes (2i, 2i+1) are the two chromosomes of
        /// diploid individual i, EHH(S) is estimated over the individuals homozygous at the focal marker (Klassmann &amp; Gautier 2022).</summary>
        public bool Phased { get; init; } = true;

        /// <summary>true: first allele '0' (ancestral) and the most frequent derived allele; false: the major and the second-most frequent allele.</summary>
        public bool Polarized { get; init; } = true;

        /// <summary>Gaps wider than this are integrated as this width (position units); null = no scaling.</summary>
        public int? ScaleGap { get; init; }

        /// <summary>The integration stops at a gap wider than this; null = no limit.</summary>
        public int? MaxGap { get; init; }

        /// <summary>true: iHH, iES and inES are NaN when the curve has not decayed to its limit at the first or last marker, or crosses MaxGap.</summary>
        public bool DiscardIntegrationAtBorder { get; init; } = true;

        /// <summary>Lower y bound of the integrated EHH area; null = <see cref="LimEhh"/> (rehh; 0 for hapbin compatibility).</summary>
        public double? LowerEhhYBound { get; init; }

        /// <summary>Lower y bound of the integrated EHHS area; null = <see cref="LimEhhs"/>.</summary>
        public double? LowerEhhsYBound { get; init; }

        /// <summary>true: integrate the piecewise linear curve (the last segment down to the limit); false: a step function.</summary>
        public bool Interpolate { get; init; } = true;

        /// <summary>Characters read as missing alleles. Other characters must be digits '0'..'9' (allele codes).</summary>
        public string MissingAlleles { get; init; } = DefaultMissingAlleles;
    }

    /// <summary>One marker of a rehh scan.</summary>
    /// <param name="Position">Marker position.</param>
    /// <param name="FreqFirst">Frequency of the ancestral / major allele among the chromosomes without missing data.</param>
    /// <param name="FreqSecond">Frequency of the most frequent derived / second-most frequent allele.</param>
    /// <param name="NhaploFirst">Chromosomes evaluated at the focal marker for the first allele.</param>
    /// <param name="NhaploSecond">Chromosomes evaluated at the focal marker for the second allele.</param>
    /// <param name="IhhFirst">iHH of the first (ancestral / major) allele; NaN when discarded.</param>
    /// <param name="IhhSecond">iHH of the second (derived / minor) allele.</param>
    /// <param name="Ies">iES, the integral of EHHS (Sabeti et al. 2007 definition: homozygosity of all chromosomes).</param>
    /// <param name="Ines">inES, the integral of the normalized EHHS (Tang et al. 2007; equals <paramref name="Ies"/> for unphased data).</param>
    public readonly record struct RehhScanRow(
        int Position,
        double FreqFirst,
        double FreqSecond,
        int NhaploFirst,
        int NhaploSecond,
        double IhhFirst,
        double IhhSecond,
        double Ies,
        double Ines);

    /// <summary>
    /// Integrated EHH of both core alleles, iES and inES at every marker of a chromosome (rehh <c>scan_hh</c>).
    /// </summary>
    /// <param name="haplotypes">One string per chromosome (two consecutive ones per individual when <see cref="RehhScanOptions.Phased"/> is false),
    /// one character per marker: digits are alleles ('0' ancestral), the characters of <see cref="RehhScanOptions.MissingAlleles"/> are missing.</param>
    /// <param name="positions">Marker positions, strictly increasing.</param>
    /// <param name="options">See <see cref="RehhScanOptions"/>; null = rehh defaults.</param>
    /// <returns>One row per marker, in order.</returns>
    /// <exception cref="ArgumentException">Inconsistent input, an odd number of unphased chromosomes, or an allele that is not a digit.</exception>
    public static IReadOnlyList<RehhScanRow> ScanRehh(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        RehhScanOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new RehhScanOptions();
        if (options.LimHaplo < 2 || options.LimHomoHaplo < 2)
            throw new ArgumentOutOfRangeException(nameof(options), "LimHaplo and LimHomoHaplo must be at least 2.");
        if (!(options.LimEhh is >= 0 and <= 1) || !(options.LimEhhs is >= 0 and <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), "LimEhh and LimEhhs must lie between 0 and 1.");
        if (options.MaxGap is < 1 || options.ScaleGap is < 1)
            throw new ArgumentOutOfRangeException(nameof(options), "MaxGap and ScaleGap must be positive integers.");
        if (options.MissingAlleles is null)
            throw new ArgumentOutOfRangeException(nameof(options), "MissingAlleles cannot be null.");

        if (positions.Count == 0)
            throw new ArgumentException("At least one marker is required.", nameof(positions));
        ValidateScanPanel(haplotypes, positions, 0, null);
        if (!options.Phased && haplotypes.Count % 2 != 0)
            throw new ArgumentException("Unphased data needs an even number of chromosomes (two per individual).", nameof(haplotypes));

        int span = positions[^1] - positions[0] + 1;
        int maxGap = options.MaxGap ?? span;
        int scaleGap = options.ScaleGap ?? span;
        if (options.ScaleGap.HasValue && scaleGap > maxGap)
            throw new ArgumentException("ScaleGap has to be smaller than MaxGap in order to have an effect.", nameof(options));

        var data = RehhData.Parse(haplotypes, options.MissingAlleles);
        int markers = positions.Count;
        var rows = new RehhScanRow[markers];
        var x = positions.Select(p => (double)p).ToArray();
        double lowerEhh = options.LowerEhhYBound ?? options.LimEhh;
        double lowerEhhs = options.LowerEhhsYBound ?? options.LimEhhs;

        for (int j = 0; j < markers; j++)
        {
            var (first, second, freqFirst, freqSecond) = data.FocalAlleles(j, options.Polarized);

            var ehh = RehhCalcEhh(data, j, first, options, out int nHaploFirst);
            double ihhFirst = RehhIntegrate(x, ehh, j, options.LimEhh, scaleGap, maxGap, options.DiscardIntegrationAtBorder, lowerEhh, options.Interpolate);

            double[] ehhSecond = RehhCalcEhh(data, j, second, options, out int nHaploSecond);
            double ihhSecond = RehhIntegrate(x, ehhSecond, j, options.LimEhh, scaleGap, maxGap, options.DiscardIntegrationAtBorder, lowerEhh, options.Interpolate);

            RehhCalcEhhs(data, j, options, out double[] ehhs, out double[] nehhs);
            double ies = RehhIntegrate(x, ehhs, j, options.LimEhhs, scaleGap, maxGap, options.DiscardIntegrationAtBorder, lowerEhhs, options.Interpolate);
            double ines = RehhIntegrate(x, nehhs, j, options.LimEhhs, scaleGap, maxGap, options.DiscardIntegrationAtBorder, lowerEhhs, options.Interpolate);

            rows[j] = new RehhScanRow(positions[j], freqFirst, freqSecond, nHaploFirst, nHaploSecond, ihhFirst, ihhSecond, ies, ines);
        }

        return rows;
    }

    /// <summary>Chromosomes × markers matrix of allele codes (−1 = missing), the data model of rehh.</summary>
    private sealed class RehhData
    {
        public const int Missing = -1;
        public int[][] ByMarker = [];
        public int Chromosomes;
        public int Markers;

        public static RehhData Parse(IReadOnlyList<string> haplotypes, string missingAlleles)
        {
            int n = haplotypes.Count, m = haplotypes[0].Length;
            var byMarker = new int[m][];
            for (int j = 0; j < m; j++)
            {
                byMarker[j] = new int[n];
                for (int c = 0; c < n; c++)
                {
                    char ch = haplotypes[c][j];
                    if (missingAlleles.Contains(ch))
                        byMarker[j][c] = Missing;
                    else if (ch is >= '0' and <= '9')
                        byMarker[j][c] = ch - '0';
                    else
                        throw new ArgumentException($"Allele '{ch}' is not a digit and not a missing character.", nameof(haplotypes));
                }
            }

            return new RehhData { ByMarker = byMarker, Chromosomes = n, Markers = m };
        }

        /// <summary>rehh <c>scan_hh</c>: the two alleles evaluated at marker <paramref name="j"/> and their sample frequencies.</summary>
        public (int First, int Second, double FreqFirst, double FreqSecond) FocalAlleles(int j, bool polarized)
        {
            var counts = new int[10];
            int total = 0;
            foreach (int a in ByMarker[j])
            {
                if (a == Missing) continue;
                counts[a]++;
                total++;
            }

            int highest = 0;
            for (int a = 0; a < 10; a++)
                if (counts[a] > 0) highest = a;
            if (total == 0)
                return (0, 1, double.NaN, double.NaN);
            if (highest == 0)
                return (0, -2, 1.0, 0.0); // only the ancestral allele: no chromosome carries the second (absent) allele

            int first, second;
            if (polarized)
            {
                first = 0;
                second = 1;
                for (int a = 2; a <= highest; a++)
                    if (counts[a] > counts[second]) second = a; // which.max: the first of the largest
            }
            else
            {
                var order = Enumerable.Range(0, highest + 1).OrderByDescending(a => counts[a]).ToArray(); // stable, like R order(decreasing = TRUE)
                first = order[0];
                second = order[1];
            }

            return (first, second, (double)counts[first] / total, (double)counts[second] / total);
        }
    }

    /// <summary>The haplogroups of rehh (<c>hap</c>, <c>nbr_chr_with_hap</c>): chromosomes sharing the haplotype so far.</summary>
    private sealed class RehhGroups
    {
        private readonly RehhData _data;
        public List<List<int>> Groups { get; private set; } = new();

        public RehhGroups(RehhData data) => _data = data;

        public int TotalChromosomes => Groups.Sum(g => g.Count);

        /// <summary>init_allele_hap: the chromosomes carrying <paramref name="allele"/> at the focal marker (unphased: the individuals homozygous for it).</summary>
        public void InitAllele(int marker, int allele, bool phased)
        {
            Groups = new List<List<int>>();
            var column = _data.ByMarker[marker];
            if (!phased)
            {
                for (int i = 0; i < _data.Chromosomes - 1; i += 2)
                    if (column[i] == allele && column[i + 1] == allele)
                        Groups.Add(new List<int> { i, i + 1 });
                return;
            }

            var carriers = new List<int>();
            for (int c = 0; c < _data.Chromosomes; c++)
                if (column[c] == allele)
                    carriers.Add(c);
            if (carriers.Count > 0)
                Groups.Add(carriers);
        }

        /// <summary>init_site_hap: all chromosomes without missing data at the focal marker split by their allele (unphased: homozygous individuals).</summary>
        public void InitSite(int marker, bool phased)
        {
            Groups = new List<List<int>>();
            var column = _data.ByMarker[marker];
            if (!phased)
            {
                for (int i = 0; i < _data.Chromosomes - 1; i += 2)
                    if (column[i] != RehhData.Missing && column[i] == column[i + 1])
                        Groups.Add(new List<int> { i, i + 1 });
                return;
            }

            Groups.Add(Enumerable.Range(0, _data.Chromosomes).ToList());
            Update(marker);
        }

        /// <summary>update_hap: removes chromosomes missing at the marker and splits the groups by allele; groups of one chromosome never change.
        /// Returns true when the haplotype structure changed.</summary>
        public bool Update(int marker)
        {
            var column = _data.ByMarker[marker];
            bool changed = false;
            var next = new List<List<int>>(Groups.Count);
            foreach (var group in Groups)
            {
                if (group.Count == 1)
                {
                    next.Add(group);
                    continue;
                }

                var kept = group.Where(c => column[c] != RehhData.Missing).ToList();
                if (kept.Count != group.Count)
                    changed = true; // "pseudo" furcation
                if (kept.Count == 0)
                    continue; // the whole haplogroup is missing: removed (rehh's loop then mishandles the next group; documented semantics are used)

                var byAllele = new SortedDictionary<int, List<int>>();
                foreach (int c in kept)
                {
                    if (!byAllele.TryGetValue(column[c], out var list))
                        byAllele[column[c]] = list = new List<int>();
                    list.Add(c);
                }

                if (byAllele.Count > 1)
                    changed = true;
                next.AddRange(byAllele.Values);
            }

            Groups = next;
            return changed;
        }
    }

    /// <summary>rehh <c>homozygosity</c>: Σ n(n−1)/[N(N−1)] (phased) or 2(N − groups)/N (unphased: the fraction of chromosomes of intact individuals).</summary>
    private static double RehhHomozygosity(int totalChromosomes, int groupCount, IEnumerable<int> sizes, bool phased)
    {
        if (totalChromosomes <= 1)
            return 0;
        if (!phased)
            return (totalChromosomes - groupCount) * 2.0 / totalChromosomes;
        double sum = 0;
        foreach (int n in sizes)
            sum += n * (n - 1.0);
        return sum / (totalChromosomes * (totalChromosomes - 1.0));
    }

    /// <summary>rehh <c>calc_ehh</c>: the EHH curve of the chromosomes carrying <paramref name="allele"/> at <paramref name="focal"/> (0 where not evaluated).</summary>
    private static double[] RehhCalcEhh(RehhData data, int focal, int allele, RehhScanOptions o, out int chromosomesAtFocal)
    {
        var ehh = new double[data.Markers];
        var totals = new int[data.Markers];
        var groups = new RehhGroups(data);
        groups.InitAllele(focal, allele, o.Phased);
        totals[focal] = groups.TotalChromosomes;
        chromosomesAtFocal = totals[focal];

        int homo = o.Phased ? totals[focal] - groups.Groups.Count + 1 : (totals[focal] - groups.Groups.Count) * 2;
        if (homo < o.LimHomoHaplo || totals[focal] < o.LimHaplo)
            return ehh;

        ehh[focal] = 1.0;
        foreach (int end in new[] { 0, data.Markers - 1 })
        {
            groups.InitAllele(focal, allele, o.Phased);
            RehhExtendEhh(data, groups, focal, end, o, totals, ehh);
        }

        return ehh;
    }

    private static void RehhExtendEhh(RehhData data, RehhGroups groups, int focal, int end, RehhScanOptions o, int[] totals, double[] ehh)
    {
        int inc = focal <= end ? 1 : -1;
        for (int marker = focal + inc; marker != end + inc; marker += inc)
        {
            if (groups.Update(marker))
            {
                totals[marker] = groups.TotalChromosomes;
                if (totals[marker] < o.LimHaplo)
                    break;
                int homo = o.Phased ? totals[marker] - groups.Groups.Count + 1 : (totals[marker] - groups.Groups.Count) * 2;
                if (homo < o.LimHomoHaplo)
                    break;
                ehh[marker] = RehhHomozygosity(totals[marker], groups.Groups.Count, groups.Groups.Select(g => g.Count), o.Phased);
                if (ehh[marker] <= o.LimEhh)
                {
                    ehh[marker] = 0.0;
                    break;
                }
            }
            else
            {
                totals[marker] = totals[marker - inc];
                ehh[marker] = ehh[marker - inc];
            }
        }
    }

    /// <summary>rehh <c>calc_ehhs</c>: EHHS (Sabeti et al. 2007) and the normalised EHHS (Tang et al. 2007) at every marker around <paramref name="focal"/>.</summary>
    private static void RehhCalcEhhs(RehhData data, int focal, RehhScanOptions o, out double[] ehhs, out double[] nehhs)
    {
        ehhs = new double[data.Markers];
        nehhs = new double[data.Markers];
        var totals = new int[data.Markers];
        var groups = new RehhGroups(data);
        groups.InitSite(focal, o.Phased);
        totals[focal] = groups.TotalChromosomes;

        int homo = o.Phased ? totals[focal] - groups.Groups.Count + 1 : (totals[focal] - groups.Groups.Count) * 2;
        if (homo < o.LimHomoHaplo || totals[focal] < o.LimHaplo)
            return;

        nehhs[focal] = 1.0;
        ehhs[focal] = RehhHomozygosity(totals[focal], groups.Groups.Count, groups.Groups.Select(g => g.Count), o.Phased);
        foreach (int end in new[] { 0, data.Markers - 1 })
        {
            groups.InitSite(focal, o.Phased);
            int inc = focal <= end ? 1 : -1;
            for (int marker = focal + inc; marker != end + inc; marker += inc)
            {
                if (groups.Update(marker))
                {
                    totals[marker] = groups.TotalChromosomes;
                    if (totals[marker] < o.LimHaplo)
                        break;
                    int h = o.Phased ? totals[marker] - groups.Groups.Count + 1 : (totals[marker] - groups.Groups.Count) * 2;
                    if (h < o.LimHomoHaplo)
                        break;
                    ehhs[marker] = RehhHomozygosity(totals[marker], groups.Groups.Count, groups.Groups.Select(g => g.Count), o.Phased);
                    if (o.Phased)
                    {
                        // Homozygosity of the focal marker among the chromosomes that remain.
                        var focalCounts = new Dictionary<int, int>();
                        foreach (var g in groups.Groups)
                        {
                            int allele = data.ByMarker[focal][g[0]];
                            focalCounts[allele] = focalCounts.GetValueOrDefault(allele) + g.Count;
                        }

                        nehhs[marker] = ehhs[marker] / RehhHomozygosity(totals[marker], focalCounts.Count, focalCounts.Values, true);
                    }
                    else
                    {
                        nehhs[marker] = ehhs[marker]; // unphased: the homozygosity at the focal marker is 1
                    }

                    if (ehhs[marker] <= o.LimEhhs)
                    {
                        ehhs[marker] = 0.0;
                        if (nehhs[marker] <= o.LimEhhs)
                        {
                            nehhs[marker] = 0.0;
                            break;
                        }
                    }
                }
                else
                {
                    totals[marker] = totals[marker - inc];
                    nehhs[marker] = nehhs[marker - inc];
                    ehhs[marker] = ehhs[marker - inc];
                }
            }
        }
    }

    /// <summary>rehh <c>integrate</c> (integrate.c): area of a curve above <paramref name="lowerYBound"/> around marker <paramref name="mrk"/>.</summary>
    private static double RehhIntegrate(
        double[] x, double[] y, int mrk, double threshold, int scaleGap, int maxGap,
        bool discardIntegrationAtBorder, double lowerYBound, bool interpolate)
    {
        int n = y.Length;
        double area = 0.0;
        if (discardIntegrationAtBorder && (y[0] > threshold || y[n - 1] > threshold))
            return double.NaN;
        if (y[mrk] <= threshold)
            return area;

        for (int i = mrk; i > 0; i--)
        {
            double dx = x[i] - x[i - 1];
            if (dx > maxGap)
            {
                if (discardIntegrationAtBorder)
                    return double.NaN;
                break;
            }

            if (dx > scaleGap)
                dx = scaleGap;
            if (interpolate)
            {
                if (y[i - 1] > threshold)
                {
                    area += dx * ((y[i] + y[i - 1]) / 2 - lowerYBound);
                }
                else
                {
                    area += dx * (y[i] - lowerYBound) * (y[i] - lowerYBound) / (2 * y[i]);
                    break;
                }
            }
            else
            {
                area += dx * (y[i] - lowerYBound);
                if (y[i - 1] <= threshold)
                    break;
            }
        }

        for (int i = mrk; i < n - 1; i++)
        {
            double dx = x[i + 1] - x[i];
            if (dx > maxGap)
            {
                if (discardIntegrationAtBorder)
                    return double.NaN;
                break;
            }

            if (dx > scaleGap)
                dx = scaleGap;
            if (interpolate)
            {
                if (y[i + 1] > threshold)
                {
                    area += dx * ((y[i + 1] + y[i]) / 2 - lowerYBound);
                }
                else
                {
                    area += dx * (y[i] - lowerYBound) * (y[i] - lowerYBound) / (2 * y[i]);
                    break;
                }
            }
            else
            {
                area += dx * (y[i] - lowerYBound);
                if (y[i + 1] <= threshold)
                    break;
            }
        }

        return area;
    }

    /// <summary>
    /// Standardised iHS of a rehh scan (rehh <c>ihh2ihs</c>): ln(iHH_A/iHH_D) standardised within bins of the frequency of the derived (second) allele,
    /// with the mean and the sample standard deviation (N − 1) of each bin.
    /// </summary>
    /// <param name="scan">Rows of <see cref="ScanRehh"/>.</param>
    /// <param name="freqBin">Bin width (rehh default 0.025); a value ≥ 1 is a number of bins covering [minMaf, 1 − minMaf]. The interval must be covered by whole bins.</param>
    /// <param name="minMaf">Markers whose first or second allele frequency is ≤ this are dropped (rehh 0.05).</param>
    /// <param name="minNhaplo">When set, markers with fewer evaluated chromosomes for either allele are dropped.</param>
    /// <returns>One value per scan row; NaN for dropped markers, an undefined ratio (zero or NaN iHH) or a bin with fewer than two values or no spread.</returns>
    public static IReadOnlyList<double> StandardizeRehhIhs(
        IReadOnlyList<RehhScanRow> scan, double freqBin = 0.025, double minMaf = 0.05, int? minNhaplo = null)
    {
        ArgumentNullException.ThrowIfNull(scan);
        if (!(freqBin > 0) || double.IsNaN(freqBin))
            throw new ArgumentOutOfRangeException(nameof(freqBin), "Specify a size or number of frequency bins.");
        if (!(minMaf is >= 0 and < 0.5))
            throw new ArgumentOutOfRangeException(nameof(minMaf));
        if (minNhaplo is < 2)
            throw new ArgumentOutOfRangeException(nameof(minNhaplo), "minNhaplo must be an integer greater than 1.");

        if (freqBin >= 1)
            freqBin = (1 - 2 * minMaf) / Math.Round(freqBin);
        double nBin = (1 - 2 * minMaf) / freqBin;
        if (Math.Abs(nBin - Math.Round(nBin)) > 1e-6)
            throw new ArgumentException($"Cannot cover interval [{minMaf}, {1 - minMaf}] with bins of size {freqBin}.", nameof(freqBin));

        // R: seq(minMaf, 1 - minMaf, freqBin); cut(..., right = FALSE) gives the half-open bins [b_i, b_(i+1)).
        int breaks = (int)Math.Floor((1 - 2 * minMaf) / freqBin + 1e-10) + 1;
        var edges = Enumerable.Range(0, breaks).Select(i => minMaf + i * freqBin).ToArray();

        var result = new double[scan.Count];
        Array.Fill(result, double.NaN);
        var bins = new Dictionary<int, List<int>>();
        for (int i = 0; i < scan.Count; i++)
        {
            var r = scan[i];
            if (!(r.FreqFirst > minMaf && r.FreqSecond > minMaf))
                continue;
            if (minNhaplo.HasValue && !(r.NhaploFirst >= minNhaplo.Value && r.NhaploSecond >= minNhaplo.Value))
                continue;
            int bin = -1;
            for (int b = 0; b + 1 < edges.Length; b++)
                if (r.FreqSecond >= edges[b] && r.FreqSecond < edges[b + 1]) { bin = b; break; }
            if (bin < 0)
                continue;
            if (!bins.TryGetValue(bin, out var list))
                bins[bin] = list = new List<int>();
            list.Add(i);
        }

        foreach (var members in bins.Values)
        {
            var logs = members.Select(i => (Index: i, Value: Math.Log(scan[i].IhhFirst / scan[i].IhhSecond)))
                .Where(t => double.IsFinite(t.Value)).ToList();
            if (logs.Count < 2)
                continue;
            double mean = logs.Average(t => t.Value);
            double sd = Math.Sqrt(logs.Sum(t => (t.Value - mean) * (t.Value - mean)) / (logs.Count - 1));
            if (!(sd > 0))
                continue;
            foreach (var (index, value) in logs)
                result[index] = (value - mean) / sd;
        }

        return result;
    }

    /// <summary>Which pair of rehh scan columns <see cref="CompareRehhPopulations"/> contrasts.</summary>
    public enum RehhCrossPopulationStatistic
    {
        /// <summary>Rsb (Tang et al. 2007): ln(inES₁ / inES₂) (rehh <c>ines2rsb</c>).</summary>
        Rsb = 0,

        /// <summary>XP-EHH from iES (Sabeti et al. 2007): ln(iES₁ / iES₂) (rehh <c>ies2xpehh</c>).</summary>
        XpEhh = 1,
    }

    /// <summary>A marker present in both scans with the contrast of its integrals.</summary>
    /// <param name="Position">Marker position.</param>
    /// <param name="Unstandardized">ln of the ratio of the integrals (population 1 over population 2); NaN where undefined (zero or NaN integral).</param>
    /// <param name="Score">The log ratio minus its centre, over its standard deviation (N − 1), over all merged markers (rehh <c>standardize = TRUE</c>):
    /// the centre is the median for Rsb (<c>ines2rsb</c>) and the mean for XP-EHH (<c>ies2xpehh</c>); NaN where undefined.</param>
    /// <param name="PValue">Two-sided p-value 2Φ(−|Score|) (rehh <c>p.side = NA</c>); NaN where the score is undefined.</param>
    public readonly record struct RehhCrossPopulationRow(int Position, double Unstandardized, double Score, double PValue);

    /// <summary>
    /// Rsb or XP-EHH of two rehh scans (rehh <c>ines2rsb</c> / <c>ies2xpehh</c>): markers present in both are merged by position (in
    /// the order of <paramref name="scan1"/>); the log ratio of the integrals is standardised by its median (Rsb) or mean (XP-EHH) and the sample
    /// standard deviation over all merged markers.
    /// </summary>
    /// <param name="scan1">Scan of population 1.</param>
    /// <param name="scan2">Scan of population 2.</param>
    /// <param name="statistic">Rsb (inES) or XP-EHH (iES).</param>
    /// <param name="minNhaplo">When set, markers whose total number of evaluated chromosomes (both alleles) is below it are dropped from a scan first.</param>
    /// <exception cref="ArgumentException">The scans share no marker.</exception>
    public static IReadOnlyList<RehhCrossPopulationRow> CompareRehhPopulations(
        IReadOnlyList<RehhScanRow> scan1,
        IReadOnlyList<RehhScanRow> scan2,
        RehhCrossPopulationStatistic statistic = RehhCrossPopulationStatistic.Rsb,
        int? minNhaplo = null)
    {
        ArgumentNullException.ThrowIfNull(scan1);
        ArgumentNullException.ThrowIfNull(scan2);
        if (!Enum.IsDefined(statistic))
            throw new ArgumentOutOfRangeException(nameof(statistic));
        if (minNhaplo is < 2)
            throw new ArgumentOutOfRangeException(nameof(minNhaplo), "minNhaplo must be an integer greater than 1.");

        IEnumerable<RehhScanRow> Filter(IReadOnlyList<RehhScanRow> scan) =>
            minNhaplo.HasValue ? scan.Where(r => r.NhaploFirst + r.NhaploSecond >= minNhaplo.Value) : scan;
        if (Filter(scan1).GroupBy(r => r.Position).Any(g => g.Count() > 1) || Filter(scan2).GroupBy(r => r.Position).Any(g => g.Count() > 1))
            throw new ArgumentException("A scan contains duplicated positions.");

        var second = Filter(scan2).ToDictionary(r => r.Position);
        double Integral(RehhScanRow r) => statistic == RehhCrossPopulationStatistic.Rsb ? r.Ines : r.Ies;

        var merged = new List<(int Position, double Log)>();
        foreach (var r1 in Filter(scan1))
        {
            if (!second.TryGetValue(r1.Position, out var r2))
                continue;
            double log = Math.Log(Integral(r1) / Integral(r2));
            merged.Add((r1.Position, double.IsFinite(log) ? log : double.NaN));
        }

        if (merged.Count == 0)
            throw new ArgumentException("The scans share no marker.");

        var finite = merged.Where(m => !double.IsNaN(m.Log)).Select(m => m.Log).OrderBy(v => v).ToArray();
        double center = double.NaN, sd = double.NaN;
        if (finite.Length > 0)
        {
            // ines2rsb centres on the median, ies2xpehh on the mean.
            double median = finite.Length % 2 == 1
                ? finite[finite.Length / 2]
                : (finite[finite.Length / 2 - 1] + finite[finite.Length / 2]) / 2;
            center = statistic == RehhCrossPopulationStatistic.Rsb ? median : finite.Average();
        }

        if (finite.Length > 1)
        {
            double mean = finite.Average();
            sd = Math.Sqrt(finite.Sum(v => (v - mean) * (v - mean)) / (finite.Length - 1));
        }

        return merged.Select(m =>
        {
            double z = (m.Log - center) / sd;
            return new RehhCrossPopulationRow(m.Position, m.Log, z, double.IsFinite(z) ? TwoSidedNormalPValue(z) : double.NaN);
        }).ToList();
    }

    #endregion
}
