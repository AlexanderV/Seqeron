using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 / AIMER — SNP-independent imprinting-like allele-specific methylated region (AMR) caller from aligned
// bisulfite reads (Luo et al. 2024, Comput Struct Biotechnol J 23:566-576, "AIMER", doi:10.1016/j.csbj.2023.12.038).
// Implemented from the published description (Methods 2.3-2.5 + Supplementary Fig. S1):
//   get_bin        two-component Bernoulli mixture over the per-read CpG methylation counts of a bin, fitted by EM (<= 100 cycles);
//   bin_extension  valid bins (|diff| > 0.85, minor fraction > 0.3) chained when the gap is < 700 bp, filtered by mean |diff|,
//                  max CpG count and mean minor fraction, longest region kept;
//   get_amr        logistic regression on (diff score, length, CpG count, minor fraction), gene (TSS window), known-DMR and
//                  tissue-specific gene annotation / exclusion.
// The five regression coefficients of get_amr are NOT stated in the paper or its supplement (they exist only in the compiled
// get_amr module of the reference package), so they are a caller-supplied parameter (AimerLogisticModel); see LIMITATIONS.
public static partial class EpigeneticsAnalyzer
{
    #region AIMER types

    /// <summary>Methylated / unmethylated CpG calls of one read inside one bin (<c>M_x</c>, <c>U_x</c> of the AIMER model).</summary>
    public readonly record struct AimerReadCalls(int Methylated, int Unmethylated)
    {
        /// <summary>Number of CpGs called on the read (<c>l_x</c>).</summary>
        public int CpGs => Methylated + Unmethylated;
    }

    /// <summary>Result of the two-group EM of one bin.</summary>
    /// <param name="M1">Methylation level of group 1.</param>
    /// <param name="M2">Methylation level of group 2.</param>
    /// <param name="Alpha1">Proportion of group 1 (<c>α1</c>; <c>α2 = 1 − α1</c>).</param>
    /// <param name="LogLikelihood">Final log-likelihood Σ log p(x).</param>
    /// <param name="Iterations">EM cycles performed.</param>
    /// <param name="Responsibilities">E-step <c>Q(x,1)</c> of every read, in input order.</param>
    public sealed record AimerMixtureFit(
        double M1, double M2, double Alpha1, double LogLikelihood, int Iterations, IReadOnlyList<double> Responsibilities);

    /// <summary>
    /// One bin of <see cref="CallAimerBin"/> (columns of <c>AIMER get_bin</c>).
    /// </summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based exclusive end.</param>
    /// <param name="M1">Methylation level of group 1.</param>
    /// <param name="M2">Methylation level of group 2.</param>
    /// <param name="Group1Reads">Reads with <c>Q(x,1) &gt; 0.5</c>.</param>
    /// <param name="Group2Reads">The remaining reads.</param>
    /// <param name="AverageMethylation">Pooled methylation level Σ M / Σ l over all reads.</param>
    /// <param name="CpGCount">Number of CpGs of the reference inside the bin.</param>
    /// <param name="Alpha">EM mixing proportion α1.</param>
    public sealed record AimerBin(
        string Chromosome, int Start, int End, double M1, double M2, int Group1Reads, int Group2Reads,
        double AverageMethylation, int CpGCount, double Alpha)
    {
        /// <summary>Signed difference <c>m2 − m1</c> (the <c>diff</c> column).</summary>
        public double Diff => M2 - M1;

        /// <summary>Differential methylation level <c>|m1 − m2|</c> (the paper's diff_score).</summary>
        public double DiffScore => Math.Abs(M2 - M1);

        /// <summary>Fraction of the minor group, min(r1, r2) / (r1 + r2) (the <c>alpha1</c> column divided by 100).</summary>
        public double MinorFraction => Group1Reads + Group2Reads == 0
            ? 0.0
            : (double)Math.Min(Group1Reads, Group2Reads) / (Group1Reads + Group2Reads);
    }

    /// <summary>Options of <see cref="ExtendAimerBins"/>; the defaults are the values of the paper (Methods 2.4).</summary>
    public sealed record AimerExtensionOptions
    {
        /// <summary>A bin is valid when its diff score is greater than this (0.85).</summary>
        public double ValidDiffScore { get; init; } = 0.85;

        /// <summary>A bin is valid when its minor fraction is greater than this (0.3).</summary>
        public double ValidMinorFraction { get; init; } = 0.3;

        /// <summary>Valid bins whose distance (start − previous end) is at most this are joined (700 bp; the AIMER <c>-g</c> option).</summary>
        public int MaxGap { get; init; } = 700;

        /// <summary>Mean diff score of the extended region must be greater than this (0.9; <c>-d</c>).</summary>
        public double MinMeanDiffScore { get; init; } = 0.9;

        /// <summary>The largest CpG count of an included bin must be greater than this (10; <c>-c</c>).</summary>
        public int MinMaxCpGCount { get; init; } = 10;

        /// <summary>Mean minor fraction of the extended region must be greater than this (0.4; <c>-r</c>).</summary>
        public double MinMeanMinorFraction { get; init; } = 0.4;

        /// <summary>Keep only the longest region of every chromosome ("we select the longest bin as the candidate AMR").</summary>
        public bool LongestPerChromosome { get; init; } = true;
    }

    /// <summary>An extended region (columns of <c>AIMER bin_extension</c>).</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">0-based start of the first bin.</param>
    /// <param name="End">End of the last bin.</param>
    /// <param name="Score">Mean diff score of the merged bins.</param>
    /// <param name="MaxCpG">Largest CpG count of a merged bin.</param>
    /// <param name="Ratio">Mean minor fraction of the merged bins.</param>
    /// <param name="BinCount">Number of merged bins.</param>
    public sealed record AimerRegion(string Chromosome, int Start, int End, double Score, int MaxCpG, double Ratio, int BinCount)
    {
        /// <summary>Region length in bp (<c>End − Start</c>).</summary>
        public int Length => End - Start;
    }

    /// <summary>
    /// The logistic model of <c>AIMER get_amr</c>: <c>p = 1 / (1 + exp(−(Intercept + Score·diffScore + Length·length + CpG·maxCpG + Ratio·ratio)))</c>.
    /// The paper names the four predictors but publishes no coefficients, so they are supplied by the caller.
    /// </summary>
    public sealed record AimerLogisticModel(double Intercept, double Score, double Length, double CpG, double Ratio)
    {
        /// <summary>Probability that <paramref name="region"/> is an imprinting-like AMR.</summary>
        public double Probability(AimerRegion region)
        {
            ArgumentNullException.ThrowIfNull(region);
            double z = Intercept + Score * region.Score + Length * region.Length + CpG * region.MaxCpG + Ratio * region.Ratio;
            return StatisticsHelper.Sigmoid(z);
        }
    }

    /// <summary>A gene for the TSS annotation of <see cref="ScoreAimerRegions"/>.</summary>
    /// <param name="Name">Gene name.</param>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based exclusive end.</param>
    /// <param name="ReverseStrand"><c>true</c>: the TSS is <see cref="End"/> − 1.</param>
    public readonly record struct AimerGene(string Name, string Chromosome, int Start, int End, bool ReverseStrand);

    /// <summary>A known imprinted DMR (<c>chr, start, end, name</c> of the <c>-k</c> file).</summary>
    public readonly record struct AimerKnownDmr(string Chromosome, int Start, int End, string Name);

    /// <summary>An AMR of <see cref="ScoreAimerRegions"/> (columns of <c>AIMER get_amr</c>).</summary>
    /// <param name="Region">The extended region.</param>
    /// <param name="Probability">Logistic probability of being imprinting-like.</param>
    /// <param name="Genes">Genes whose TSS ± window overlaps the region.</param>
    /// <param name="KnownDmrs">Known imprinted DMRs overlapping the region.</param>
    /// <param name="Tissues">Tissues whose specific-gene list contains one of <paramref name="Genes"/>.</param>
    public sealed record AimerAmr(
        AimerRegion Region, double Probability, IReadOnlyList<string> Genes, IReadOnlyList<string> KnownDmrs, IReadOnlyList<string> Tissues);

    #endregion

    #region get_bin

    /// <summary>
    /// Fits the AIMER two-group mixture of one bin by EM (Methods 2.3). Read <c>x</c> with <c>M_x</c> methylated and <c>U_x</c> unmethylated
    /// CpGs has probability <c>p(x|j) = m_j^M_x (1 − m_j)^U_x</c> in group <c>j</c>, and <c>p(x) = α1 p(x|1) + α2 p(x|2)</c>.
    /// E-step <c>Q(x,j) = α_j p(x|j) / p(x)</c>; M-step <c>m_j = Σ Q(x,j) M_x / Σ Q(x,j) l_x</c>, <c>α1 = Σ Q(x,1) / |X|</c>.
    /// </summary>
    /// <param name="reads">Per-read CpG calls (reads without a CpG carry no information and give <c>Q = α1</c>).</param>
    /// <param name="m1Init">Initial <c>m1</c> (the paper starts from random parameters; the start is a parameter here, default 0.9).</param>
    /// <param name="m2Init">Initial <c>m2</c> (default 0.1).</param>
    /// <param name="alpha1Init">Initial <c>α1</c> (default 0.5).</param>
    /// <param name="maxIterations">Maximum number of EM cycles (100, Supplementary Fig. S1).</param>
    /// <param name="tolerance">Stop when the log-likelihood improves by less than this ("until convergence"; AIMER's tolerance is not published).</param>
    /// <remarks>
    /// Levels and α1 are kept inside [1e-9, 1 − 1e-9] so that the logarithms stay finite; EM converges to a local maximum, so the
    /// result depends on the start (the reference starts randomly; the same initial values are reproducible here).
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">No reads, a negative count, or an initial value outside (0, 1).</exception>
    public static AimerMixtureFit FitAimerBinMixture(
        IReadOnlyList<AimerReadCalls> reads,
        double m1Init = 0.9,
        double m2Init = 0.1,
        double alpha1Init = 0.5,
        int maxIterations = 100,
        double tolerance = 1e-6)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Count == 0)
            throw new ArgumentException("At least one read is required.", nameof(reads));
        if (reads.Any(r => r.Methylated < 0 || r.Unmethylated < 0))
            throw new ArgumentException("CpG counts must not be negative.", nameof(reads));
        if (!(m1Init > 0 && m1Init < 1) || !(m2Init > 0 && m2Init < 1) || !(alpha1Init > 0 && alpha1Init < 1))
            throw new ArgumentException("Initial m1, m2 and alpha1 must lie in (0, 1).");
        ArgumentOutOfRangeException.ThrowIfLessThan(maxIterations, 1);
        ArgumentGuard.ThrowIfNotFinite(tolerance);

        const double eps = 1e-9;
        static double Clamp(double v) => Math.Min(Math.Max(v, eps), 1 - eps);
        static double LogBernoulli(int m, int u, double level) =>
            (m > 0 ? m * Math.Log(level) : 0.0) + (u > 0 ? u * Math.Log(1 - level) : 0.0);

        double m1 = m1Init, m2 = m2Init, a1 = alpha1Init;
        int n = reads.Count;
        var q = new double[n];
        double previous = double.NegativeInfinity, logLik = double.NegativeInfinity;
        int iterations = 0;

        while (iterations < maxIterations)
        {
            iterations++;
            logLik = 0;
            double sumQ = 0, num1 = 0, den1 = 0, num2 = 0, den2 = 0;
            for (int i = 0; i < n; i++)
            {
                var r = reads[i];
                double l1 = Math.Log(a1) + LogBernoulli(r.Methylated, r.Unmethylated, m1);
                double l2 = Math.Log(1 - a1) + LogBernoulli(r.Methylated, r.Unmethylated, m2);
                logLik += StatisticsHelper.LogAddExp(l1, l2);
                q[i] = StatisticsHelper.Sigmoid(l1 - l2);
                sumQ += q[i];
                num1 += q[i] * r.Methylated;
                den1 += q[i] * r.CpGs;
                num2 += (1 - q[i]) * r.Methylated;
                den2 += (1 - q[i]) * r.CpGs;
            }

            if (den1 > 0) m1 = Clamp(num1 / den1);
            if (den2 > 0) m2 = Clamp(num2 / den2);
            a1 = Clamp(sumQ / n);

            if (Math.Abs(logLik - previous) < tolerance)
                break;
            previous = logLik;
        }

        return new AimerMixtureFit(m1, m2, a1, logLik, iterations, q);
    }

    /// <summary>
    /// Per-read CpG calls of one read inside <c>[start, end)</c>, through the Bismark-conformant caller
    /// (<see cref="CalculateMethylationFromBisulfite"/>): a methylated call is a read C (top strand) / G (bottom strand) at a reference CpG, an
    /// unmethylated call the converted base. Both strands' CpG cytosines count.
    /// </summary>
    /// <param name="reference">Forward reference.</param>
    /// <param name="read">The aligned bisulfite read.</param>
    /// <param name="start">0-based start of the bin.</param>
    /// <param name="end">0-based exclusive end of the bin.</param>
    public static AimerReadCalls CallAimerReadCpGs(string reference, BisulfiteRead read, int start, int end)
    {
        ArgumentNullException.ThrowIfNull(reference);
        int methylated = 0, unmethylated = 0;
        foreach (var site in CalculateMethylationFromBisulfite(reference, new[] { read }, new HashSet<MethylationType> { MethylationType.CpG }))
        {
            if (site.Position < start || site.Position >= end) continue;
            if (site.MethylationLevel >= 0.5) methylated++; else unmethylated++;
        }

        return new AimerReadCalls(methylated, unmethylated);
    }

    /// <summary>
    /// Builds one <c>get_bin</c> row: EM split of the reads of a bin and the derived columns. Returns <c>null</c> when the bin has too few
    /// reads (<c>-c</c>, default 10: <c>n &gt; 10</c>) or too few CpGs (paper: CpG count ≥ 5).
    /// </summary>
    /// <param name="chromosome">Chromosome name.</param>
    /// <param name="start">0-based start.</param>
    /// <param name="end">0-based exclusive end.</param>
    /// <param name="cpgCount">Number of CpGs of the reference in the bin (<c>cytosine_count_in_CG</c>).</param>
    /// <param name="reads">Per-read CpG calls of the reads assigned to the bin; reads without a CpG are dropped.</param>
    /// <param name="coverageCutoff">A bin needs more reads than this (10).</param>
    /// <param name="minCpGCount">A bin needs at least this many CpGs (5).</param>
    /// <param name="m1Init">EM start, see <see cref="FitAimerBinMixture"/>.</param>
    /// <param name="m2Init">EM start.</param>
    /// <param name="alpha1Init">EM start.</param>
    /// <remarks>
    /// The sliding of the 300-bp window along the genome and the exact rule that assigns reads to a bin are not specified by the paper and are
    /// left to the caller (the shipped example bins could not be reproduced from the published text, see the B15 report); this method
    /// is the per-bin computation.
    /// </remarks>
    public static AimerBin? CallAimerBin(
        string chromosome,
        int start,
        int end,
        int cpgCount,
        IEnumerable<AimerReadCalls> reads,
        int coverageCutoff = 10,
        int minCpGCount = 5,
        double m1Init = 0.9,
        double m2Init = 0.1,
        double alpha1Init = 0.5)
    {
        ArgumentNullException.ThrowIfNull(chromosome);
        ArgumentNullException.ThrowIfNull(reads);
        if (end <= start) throw new ArgumentException("end must be greater than start.");

        var informative = reads.Where(r => r.CpGs > 0).ToList();
        if (informative.Count <= coverageCutoff || cpgCount < minCpGCount)
            return null;

        var fit = FitAimerBinMixture(informative, m1Init, m2Init, alpha1Init);
        int g1 = 0;
        foreach (double qx in fit.Responsibilities)
            if (qx > 0.5) g1++;
        int g2 = informative.Count - g1;
        double pooled = (double)informative.Sum(r => r.Methylated) / informative.Sum(r => r.CpGs);
        return new AimerBin(chromosome, start, end, fit.M1, fit.M2, g1, g2, pooled, cpgCount, fit.Alpha1);
    }

    #endregion

    #region bin_extension

    /// <summary>
    /// Merges bins into longer regions (paper Methods 2.4, Fig. 1 right): valid bins (diff score &gt; 0.85 and minor fraction &gt; 0.3) are chained when
    /// the distance to the previous valid bin is at most <see cref="AimerExtensionOptions.MaxGap"/>; every bin lying between two chained valid
    /// bins (valid or not) belongs to the region. A region is kept when its mean diff score &gt; 0.9, the largest CpG count &gt; 10 and the mean
    /// minor fraction &gt; 0.4; the longest region of each chromosome is reported.
    /// </summary>
    /// <param name="bins">Bins of <see cref="CallAimerBin"/> (any order; they are sorted by chromosome and start).</param>
    /// <param name="options">Options; <c>null</c> = the paper's values.</param>
    /// <remarks>
    /// Checked against the shipped <c>test.AIMER.bin.bed → test.AIMER.extended.bed</c> of AIMER 0.1.1: 6 of 9 shipped regions are reproduced
    /// exactly (coordinates and the three rounded columns); the others differ in which boundary bins the reference package includes and in the
    /// thresholds of its example run, which the paper does not state (see the B15 report for the per-region table).
    /// </remarks>
    public static IReadOnlyList<AimerRegion> ExtendAimerBins(IEnumerable<AimerBin> bins, AimerExtensionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(bins);
        options ??= new AimerExtensionOptions();
        ArgumentGuard.ThrowIfNotFinite(options.ValidDiffScore);
        ArgumentGuard.ThrowIfNotFinite(options.ValidMinorFraction);
        ArgumentGuard.ThrowIfNotFinite(options.MinMeanDiffScore);
        ArgumentGuard.ThrowIfNotFinite(options.MinMeanMinorFraction);
        var result = new List<AimerRegion>();

        foreach (var chr in bins.GroupBy(b => b.Chromosome, StringComparer.Ordinal))
        {
            var list = chr.OrderBy(b => b.Start).ToList();
            var valid = new List<int>();
            for (int i = 0; i < list.Count; i++)
                if (list[i].DiffScore > options.ValidDiffScore && list[i].MinorFraction > options.ValidMinorFraction)
                    valid.Add(i);

            var candidates = new List<AimerRegion>();
            int k = 0;
            while (k < valid.Count)
            {
                int first = valid[k], last = first;
                k++;
                while (k < valid.Count && list[valid[k]].Start - list[last].End <= options.MaxGap)
                {
                    last = valid[k];
                    k++;
                }

                var group = list.GetRange(first, last - first + 1);
                double meanScore = group.Average(b => b.DiffScore);
                double meanRatio = group.Average(b => b.MinorFraction);
                int maxCpG = group.Max(b => b.CpGCount);
                if (meanScore > options.MinMeanDiffScore && maxCpG > options.MinMaxCpGCount && meanRatio > options.MinMeanMinorFraction)
                    candidates.Add(new AimerRegion(chr.Key, group[0].Start, group[^1].End, meanScore, maxCpG, meanRatio, group.Count));
            }

            if (options.LongestPerChromosome)
            {
                if (candidates.Count > 0)
                    result.Add(candidates.OrderByDescending(c => c.Length).First());
            }
            else
            {
                result.AddRange(candidates);
            }
        }

        return result;
    }

    #endregion

    #region get_amr

    /// <summary>
    /// Scores extended regions as imprinting-like AMRs (<c>AIMER get_amr</c>): logistic probability, optional gene annotation (the
    /// region overlaps <c>TSS ± tssWindow</c>), known imprinted DMR overlap, tissue-specific gene annotation and removal of regions annotated
    /// to the sample's own tissue. The output is ordered by decreasing probability.
    /// </summary>
    /// <param name="regions">Regions of <see cref="ExtendAimerBins"/>.</param>
    /// <param name="model">The logistic coefficients (not published; supplied by the caller).</param>
    /// <param name="genes">Genes for the TSS annotation, or <c>null</c>.</param>
    /// <param name="knownDmrs">Known imprinted DMRs, or <c>null</c>.</param>
    /// <param name="tissueGenes">Tissue → specific genes (needs <paramref name="genes"/>), or <c>null</c>.</param>
    /// <param name="excludedTissue">Drop regions whose annotated tissues include this one (needs <paramref name="tissueGenes"/>).</param>
    /// <param name="tssWindow">Half-width of the TSS window (3000, the <c>-t</c> default).</param>
    /// <remarks>
    /// The annotation semantics follow the AIMER README (columns Gene / Known / Tissue, <c>-t</c>, <c>-e</c>); no shipped output carries
    /// those columns, so they are locked by construction tests, not by a reference output.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="regions"/> or <paramref name="model"/> is null.</exception>
    public static IReadOnlyList<AimerAmr> ScoreAimerRegions(
        IEnumerable<AimerRegion> regions,
        AimerLogisticModel model,
        IEnumerable<AimerGene>? genes = null,
        IEnumerable<AimerKnownDmr>? knownDmrs = null,
        IReadOnlyDictionary<string, IReadOnlyCollection<string>>? tissueGenes = null,
        string? excludedTissue = null,
        int tssWindow = 3000)
    {
        ArgumentNullException.ThrowIfNull(regions);
        ArgumentNullException.ThrowIfNull(model);
        ArgumentOutOfRangeException.ThrowIfNegative(tssWindow);
        var geneList = genes?.ToList();
        var dmrList = knownDmrs?.ToList();
        var output = new List<AimerAmr>();

        foreach (var region in regions)
        {
            var geneNames = new List<string>();
            if (geneList is not null)
            {
                foreach (var g in geneList)
                {
                    if (!string.Equals(g.Chromosome, region.Chromosome, StringComparison.Ordinal)) continue;
                    int tss = g.ReverseStrand ? g.End - 1 : g.Start;
                    if (tss - tssWindow < region.End && region.Start <= tss + tssWindow && !geneNames.Contains(g.Name))
                        geneNames.Add(g.Name);
                }
            }

            var dmrNames = dmrList is null
                ? new List<string>()
                : dmrList.Where(d => string.Equals(d.Chromosome, region.Chromosome, StringComparison.Ordinal)
                                     && d.Start < region.End && region.Start < d.End)
                         .Select(d => d.Name).Distinct().ToList();

            var tissues = new List<string>();
            if (tissueGenes is not null)
            {
                foreach (var (tissue, list) in tissueGenes)
                    if (geneNames.Any(n => list.Contains(n, StringComparer.OrdinalIgnoreCase)))
                        tissues.Add(tissue);
            }

            if (excludedTissue is not null && tissues.Contains(excludedTissue, StringComparer.OrdinalIgnoreCase))
                continue;

            output.Add(new AimerAmr(region, model.Probability(region), geneNames, dmrNames, tissues));
        }

        return output.OrderByDescending(a => a.Probability).ToList();
    }

    #endregion
}
