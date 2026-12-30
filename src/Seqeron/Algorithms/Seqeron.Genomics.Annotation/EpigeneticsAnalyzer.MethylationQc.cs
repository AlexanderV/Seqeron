// methylKit 1.40.0 (Akalin et al. 2012, Genome Biol 13:R87) functions around calculateDiffMeth (audit R6-A6):
//   percMethylation, getCorrelation, clusterSamples, PCASamples, diffMethPerChr  (R/percMethylation.R, R/backbone.R,
//   R/clusterSamples.R, R/diffMeth.R). The plotting branches of the R functions are not reproduced; every function returns the
//   numbers the R function computes (or prints / plots) and nothing else. Oracle and cross-checks: B15.md F230-F232.

using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    /// <summary>One row of a methylKit <c>methylBase</c> (the <c>unite</c> result): a position with the methylated and unmethylated read counts of every sample.</summary>
    /// <param name="Chromosome">Chromosome name (<c>chr</c>).</param>
    /// <param name="Start">Start coordinate.</param>
    /// <param name="End">End coordinate.</param>
    /// <param name="Strand">Strand: '+', '-' or '*'.</param>
    /// <param name="NumCs">Methylated read count <c>numCs</c> of every sample (NaN = missing, as an <c>NA</c> introduced by <c>unite(min.per.group)</c>).</param>
    /// <param name="NumTs">Unmethylated read count <c>numTs</c> of every sample.</param>
    public sealed record MethylBaseSite(string Chromosome, long Start, long End, char Strand, IReadOnlyList<double> NumCs, IReadOnlyList<double> NumTs);

    /// <summary>A methylKit <c>methylBase</c> object reduced to what the QC functions read: sample ids and the united rows.</summary>
    /// <param name="SampleIds">Sample identifiers, in column order.</param>
    /// <param name="Sites">United rows; each carries one count per sample.</param>
    public sealed record MethylBase(IReadOnlyList<string> SampleIds, IReadOnlyList<MethylBaseSite> Sites);

    /// <summary>One row of a methylKit <c>methylDiff</c> (the <c>calculateDiffMeth</c> result).</summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Start">Start coordinate.</param>
    /// <param name="End">End coordinate.</param>
    /// <param name="Strand">Strand.</param>
    /// <param name="PValue">p-value of the test.</param>
    /// <param name="QValue">Adjusted p-value (NaN = NA).</param>
    /// <param name="MethDiff">Methylation difference in percent points (treatment − control, <c>meth.diff</c>).</param>
    public sealed record MethylDiffSite(string Chromosome, long Start, long End, char Strand, double PValue, double QValue, double MethDiff);

    /// <summary>Correlation coefficient of <c>getCorrelation</c> (<c>cor(method=)</c>).</summary>
    public enum MethylationCorrelationMethod
    {
        /// <summary>Pearson product-moment correlation (default).</summary>
        Pearson,
        /// <summary>Kendall's τ-b.</summary>
        Kendall,
        /// <summary>Spearman's ρ (Pearson correlation of the average ranks).</summary>
        Spearman,
    }

    /// <summary>The <c>dist</c> argument of <c>clusterSamples</c>.</summary>
    public enum SampleClusteringDistance
    {
        /// <summary><c>"correlation"</c> (default): 1 − |Pearson r| between the samples over all sites (<c>.dist.cor</c>).</summary>
        Correlation,
        /// <summary><c>"euclidean"</c> of the column-scaled matrix (<c>dist(scale(t(x)))</c>).</summary>
        Euclidean,
        /// <summary><c>"maximum"</c> of the scaled matrix.</summary>
        Maximum,
        /// <summary><c>"manhattan"</c> of the scaled matrix.</summary>
        Manhattan,
        /// <summary><c>"canberra"</c> of the scaled matrix.</summary>
        Canberra,
        /// <summary><c>"binary"</c> of the scaled matrix.</summary>
        Binary,
        /// <summary><c>"minkowski"</c> (p = 2) of the scaled matrix.</summary>
        Minkowski,
    }

    /// <summary>Result of <see cref="PercentMethylation"/>.</summary>
    /// <param name="SampleIds">Column names.</param>
    /// <param name="RowIds">Row names <c>chr.start.end</c> (null unless requested).</param>
    /// <param name="Percent">One row per site, one value per sample: 100 · numCs / (numCs + numTs) (NaN where the coverage is 0 or a count is missing).</param>
    public sealed record PercentMethylationMatrix(IReadOnlyList<string> SampleIds, IReadOnlyList<string>? RowIds, IReadOnlyList<double[]> Percent);

    /// <summary>One chromosome of <see cref="DiffMethPerChromosome"/>.</summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="NumberHyper">Sites with q &lt; cut-off and meth.diff ≥ difference cut-off.</param>
    /// <param name="PercentHyper">100 · hyper / all sites of the chromosome.</param>
    /// <param name="NumberHypo">Sites with q &lt; cut-off and meth.diff ≤ −difference cut-off.</param>
    /// <param name="PercentHypo">100 · hypo / all sites of the chromosome.</param>
    public sealed record ChromosomeDiffMethylation(string Chromosome, int NumberHyper, double PercentHyper, int NumberHypo, double PercentHypo);

    /// <summary>Result of <see cref="DiffMethPerChromosome"/>: the <c>diffMeth.per.chr</c> table and the <c>diffMeth.all</c> row.</summary>
    /// <param name="PerChromosome">One row per chromosome with at least one hyper or hypo site (all chromosomes when empty ones are kept), ordered by the number in the name, non-numeric names last.</param>
    /// <param name="NumberHyper">Hyper-methylated sites in the whole object.</param>
    /// <param name="PercentHyper">100 · hyper / all sites (also counting sites on chromosomes that have no row).</param>
    /// <param name="NumberHypo">Hypo-methylated sites in the whole object.</param>
    /// <param name="PercentHypo">100 · hypo / all sites.</param>
    public sealed record DiffMethPerChromosomeResult(
        IReadOnlyList<ChromosomeDiffMethylation> PerChromosome, int NumberHyper, double PercentHyper, int NumberHypo, double PercentHypo);

    /// <summary>Result of <see cref="PcaSamples"/> (R <c>prcomp</c> object plus <c>summary</c> importance).</summary>
    /// <param name="StandardDeviations">Standard deviation of every component (<c>sdev</c>); min(rows, columns) components.</param>
    /// <param name="ProportionOfVariance">Share of the total variance of every component (<c>summary(prcomp)$importance[2, ]</c>, unrounded).</param>
    /// <param name="CumulativeProportion">Cumulative share (<c>importance[3, ]</c>).</param>
    /// <param name="Rotation"><c>rotation[variable][component]</c>: variables are the sites when <c>transpose</c>, the samples otherwise. The sign of a component is arbitrary (largest absolute loading positive here).</param>
    /// <param name="Scores"><c>x[observation][component]</c>: observations are the samples when <c>transpose</c>, the sites otherwise.</param>
    public sealed record MethylationPca(
        IReadOnlyList<double> StandardDeviations, IReadOnlyList<double> ProportionOfVariance, IReadOnlyList<double> CumulativeProportion,
        IReadOnlyList<double[]> Rotation, IReadOnlyList<double[]> Scores);

    /// <summary>Result of <see cref="ClusterSamples"/>.</summary>
    /// <param name="Labels">Sample ids (the <c>labels</c> of the <c>hclust</c> object).</param>
    /// <param name="Tree">The <c>hclust</c> merge matrix, heights and leaf order.</param>
    /// <param name="Distances">The dissimilarities clustered (<c>dist</c> object, lower-triangle column order).</param>
    public sealed record SampleClustering(IReadOnlyList<string> Labels, RHierarchicalClustering.Result Tree, IReadOnlyList<double> Distances);

    /// <summary>
    /// methylKit <c>percMethylation(methylBase.obj, rowids)</c>: 100 · numCs / (numCs + numTs) for every site and sample
    /// (<c>R/percMethylation.R</c>). A site with coverage 0 gives NaN (R's 0/0).
    /// </summary>
    /// <param name="data">United methylation counts.</param>
    /// <param name="rowIds">Add the row names <c>chr.start.end</c> (<c>paste(chr, start, end, sep = ".")</c> of integer coordinates).</param>
    /// <exception cref="ArgumentNullException"><paramref name="data"/> is null.</exception>
    /// <exception cref="ArgumentException">A site does not carry one count per sample.</exception>
    public static PercentMethylationMatrix PercentMethylation(MethylBase data, bool rowIds = false)
    {
        ValidateMethylBase(data);
        var rows = data.Sites.Select(s => Enumerable.Range(0, data.SampleIds.Count)
            .Select(j => 100.0 * s.NumCs[j] / (s.NumCs[j] + s.NumTs[j])).ToArray()).ToList();
        var ids = rowIds
            ? data.Sites.Select(s => string.Create(CultureInfo.InvariantCulture, $"{s.Chromosome}.{s.Start}.{s.End}")).ToList()
            : null;
        return new PercentMethylationMatrix(data.SampleIds, ids, rows);
    }

    /// <summary>
    /// methylKit <c>getCorrelation(methylBase.obj, method)</c>: the matrix <c>cor(meth.mat, method = method, use = "na.or.complete")</c>
    /// of the per-site methylation fractions numCs / (numCs + numTs) between the samples (<c>R/backbone.R</c>; the R function prints
    /// it). Sites with a missing fraction in any sample are left out; no complete site gives NaN. A sample whose fractions are all
    /// equal has NaN correlations (R: NA with a warning).
    /// </summary>
    /// <param name="data">United methylation counts.</param>
    /// <param name="method">Pearson (default), Kendall or Spearman.</param>
    /// <returns>Samples × samples matrix, the diagonal 1 for a sample that varies.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="data"/> is null.</exception>
    /// <exception cref="ArgumentException">A site does not carry one count per sample.</exception>
    public static double[][] GetCorrelation(MethylBase data, MethylationCorrelationMethod method = MethylationCorrelationMethod.Pearson)
    {
        ValidateMethylBase(data);
        int samples = data.SampleIds.Count;
        var complete = data.Sites
            .Select(s => Enumerable.Range(0, samples).Select(j => s.NumCs[j] / (s.NumCs[j] + s.NumTs[j])).ToArray())
            .Where(r => r.All(v => !double.IsNaN(v)))
            .ToList();

        var columns = Enumerable.Range(0, samples).Select(j => complete.Select(r => r[j]).ToArray()).ToArray();
        if (method == MethylationCorrelationMethod.Spearman)
            columns = columns.Select(c => StatisticsHelper.AverageRanks(c)).ToArray();

        var result = new double[samples][];
        for (int a = 0; a < samples; a++)
        {
            result[a] = new double[samples];
            for (int b = 0; b < samples; b++)
            {
                if (complete.Count == 0)
                    result[a][b] = double.NaN;
                else if (method == MethylationCorrelationMethod.Kendall)
                    result[a][b] = StatisticsHelper.KendallTauB(columns[a], columns[b]);
                else
                    result[a][b] = StatisticsHelper.PearsonCorrelation(columns[a], columns[b]);
            }
        }

        return result;
    }

    /// <summary>
    /// methylKit <c>diffMethPerChr(methylDiff.obj, qvalue.cutoff, meth.cutoff, keep.empty.chrom)</c> (<c>R/diffMeth.R</c>): per chromosome
    /// the number and percentage of hyper-methylated (<c>qvalue &lt; qvalue.cutoff &amp; meth.diff &gt;= meth.cutoff</c>) and
    /// hypo-methylated (<c>qvalue &lt; qvalue.cutoff &amp; meth.diff &lt;= -meth.cutoff</c>) sites, the percentage being relative
    /// to all sites of the chromosome, and the same for the whole object (<c>diffMeth.all</c>, relative to all rows).
    /// </summary>
    /// <remarks>
    /// Chromosomes without a hyper or hypo site have no row unless <paramref name="keepEmptyChromosomes"/>; rows are ordered by
    /// <c>as.numeric(sub("chr", "", chr))</c> (stable, names that are not numbers — chrX, chrM — last, in the byte order of
    /// <c>merge</c>). A NaN q-value or difference counts as neither hyper nor hypo. The R function draws a bar plot when
    /// <c>plot = TRUE</c> and returns the two tables only when it is FALSE; this method always returns them.
    /// </remarks>
    /// <param name="sites">The <c>methylDiff</c> rows.</param>
    /// <param name="qvalueCutoff">q-value cut-off (strict, default 0.01).</param>
    /// <param name="methCutoff">Absolute methylation difference cut-off in percent points (inclusive, default 25).</param>
    /// <param name="keepEmptyChromosomes">List chromosomes with no hyper / hypo site with zeros.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    public static DiffMethPerChromosomeResult DiffMethPerChromosome(
        IReadOnlyList<MethylDiffSite> sites, double qvalueCutoff = 0.01, double methCutoff = 25, bool keepEmptyChromosomes = false)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var perChromosome = sites.GroupBy(s => s.Chromosome, StringComparer.Ordinal).ToDictionary(g => g.Key, g =>
        {
            int hyper = g.Count(s => s.QValue < qvalueCutoff && s.MethDiff >= methCutoff);
            int hypo = g.Count(s => s.QValue < qvalueCutoff && s.MethDiff <= -methCutoff);
            return (Total: g.Count(), Hyper: hyper, Hypo: hypo);
        });

        var rows = perChromosome
            .Where(kv => keepEmptyChromosomes || kv.Value.Hyper + kv.Value.Hypo > 0)
            .OrderBy(kv => kv.Key, StringComparer.Ordinal)
            .Select(kv => new ChromosomeDiffMethylation(
                kv.Key, kv.Value.Hyper, 100.0 * kv.Value.Hyper / kv.Value.Total, kv.Value.Hypo, 100.0 * kv.Value.Hypo / kv.Value.Total))
            .ToList();

        // order(as.numeric(sub("chr", "", chr))): stable, NA last.
        var ordered = rows.Select((r, i) => (Row: r, Index: i, Key: ChromosomeNumber(r.Chromosome)))
            .OrderBy(t => double.IsNaN(t.Key)).ThenBy(t => double.IsNaN(t.Key) ? 0 : t.Key).ThenBy(t => t.Index)
            .Select(t => t.Row).ToList();

        int hyperAll = ordered.Sum(r => r.NumberHyper), hypoAll = ordered.Sum(r => r.NumberHypo);
        return new DiffMethPerChromosomeResult(ordered, hyperAll, 100.0 * hyperAll / sites.Count, hypoAll, 100.0 * hypoAll / sites.Count);
    }

    private static double ChromosomeNumber(string chromosome)
    {
        int at = chromosome.IndexOf("chr", StringComparison.Ordinal);
        string text = (at < 0 ? chromosome : chromosome.Remove(at, 3)).Trim();
        return double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double v) && double.IsFinite(v) ? v : double.NaN;
    }

    /// <summary>
    /// methylKit <c>clusterSamples(methylBase.obj, dist, method, sd.filter, sd.threshold, filterByQuantile, plot = FALSE)</c>
    /// (<c>R/clusterSamples.R</c>): hierarchical clustering of the samples on the per-site methylation fractions. Sites with a missing
    /// count are removed; with <paramref name="sdFilter"/> the sites whose standard deviation over the samples is not above the
    /// <paramref name="sdThreshold"/> quantile (<paramref name="filterByQuantile"/>, <c>quantile(sds, sd.threshold)</c> type 7) or the
    /// value <paramref name="sdThreshold"/> are removed; the distance is 1 − |Pearson r| of the samples for
    /// <see cref="SampleClusteringDistance.Correlation"/>, else the R <c>dist</c> of the column-scaled (<c>scale</c>) sample × site
    /// matrix; then <c>hclust</c> with the given method (methylKit's default "ward" is R's <c>ward.D</c>).
    /// </summary>
    /// <param name="data">United methylation counts (at least two samples).</param>
    /// <param name="distance">Sample distance.</param>
    /// <param name="method">Agglomeration method (<c>hclust</c>).</param>
    /// <param name="sdFilter">Remove low-variation sites (default true).</param>
    /// <param name="sdThreshold">Quantile (default 0.5) or standard-deviation cut-off.</param>
    /// <param name="filterByQuantile">Interpret <paramref name="sdThreshold"/> as a quantile (default true).</param>
    /// <exception cref="ArgumentNullException"><paramref name="data"/> is null.</exception>
    /// <exception cref="ArgumentException">Fewer than two samples, a site with coverage 0 in a sample (R stops in <c>quantile</c> on the NaN standard deviation), no site left, or a non-finite dissimilarity (R: hclust stops).</exception>
    public static SampleClustering ClusterSamples(
        MethylBase data,
        SampleClusteringDistance distance = SampleClusteringDistance.Correlation,
        RHierarchicalClustering.Linkage method = RHierarchicalClustering.Linkage.WardD,
        bool sdFilter = true,
        double sdThreshold = 0.5,
        bool filterByQuantile = true)
    {
        var fractions = FilteredMethylationFractions(data, sdFilter, sdThreshold, filterByQuantile);
        int samples = data.SampleIds.Count;
        if (samples < 2)
            throw new ArgumentException("At least two samples are needed to cluster.", nameof(data));

        var columns = Enumerable.Range(0, samples).Select(j => fractions.Select(r => r[j]).ToArray()).ToArray();
        double[] dist;
        if (distance == SampleClusteringDistance.Correlation)
        {
            var lower = new List<double>();
            for (int a = 0; a < samples; a++)
            {
                for (int b = a + 1; b < samples; b++)
                    lower.Add(1.0 - Math.Abs(StatisticsHelper.PearsonCorrelation(columns[b], columns[a])));
            }

            dist = [.. lower];
        }
        else
        {
            dist = RHierarchicalClustering.Distances(ScaleColumns(columns), distance switch
            {
                SampleClusteringDistance.Euclidean => RHierarchicalClustering.DistanceMethod.Euclidean,
                SampleClusteringDistance.Maximum => RHierarchicalClustering.DistanceMethod.Maximum,
                SampleClusteringDistance.Manhattan => RHierarchicalClustering.DistanceMethod.Manhattan,
                SampleClusteringDistance.Canberra => RHierarchicalClustering.DistanceMethod.Canberra,
                SampleClusteringDistance.Binary => RHierarchicalClustering.DistanceMethod.Binary,
                _ => RHierarchicalClustering.DistanceMethod.Minkowski,
            });
        }

        return new SampleClustering(data.SampleIds, RHierarchicalClustering.Cluster(samples, dist, method), dist);
    }

    /// <summary>
    /// methylKit <c>PCASamples(methylBase.obj, scale, center, transpose, sd.filter, sd.threshold, filterByQuantile, obj.return = TRUE)</c>
    /// (<c>R/clusterSamples.R</c>): <c>prcomp</c> of the methylation-fraction matrix after the same site filter as
    /// <see cref="ClusterSamples"/>; with <paramref name="transpose"/> (default) the samples are the observations (<c>prcomp(t(x))</c>),
    /// otherwise the sites (the R function then plots the loadings of the samples).
    /// </summary>
    /// <remarks>
    /// R's <c>prcomp</c> stops on a constant column with <c>scale. = TRUE</c>; so does this method. Components are computed with
    /// <see cref="PrincipalComponents"/> (Jacobi SVD): the numbers equal LAPACK's up to the sign of each component and to rounding
    /// (≈1e-12); a component with zero variance (n − 1 samples span the centred data) has a standard deviation of 0 and zero scores
    /// and loadings, where R returns values of the order of 1e-16.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="data"/> is null.</exception>
    /// <exception cref="ArgumentException">As <see cref="ClusterSamples"/>, or <c>scale</c> with a constant column.</exception>
    public static MethylationPca PcaSamples(
        MethylBase data,
        bool scale = true,
        bool center = true,
        bool transpose = true,
        bool sdFilter = true,
        double sdThreshold = 0.5,
        bool filterByQuantile = true)
    {
        var fractions = FilteredMethylationFractions(data, sdFilter, sdThreshold, filterByQuantile);
        int samples = data.SampleIds.Count;
        // prcomp(t(x)): rows = samples; prcomp(x): rows = sites.
        double[][] observations = transpose
            ? Enumerable.Range(0, samples).Select(j => fractions.Select(r => r[j]).ToArray()).ToArray()
            : fractions;
        int n = observations.Length, p = n == 0 ? 0 : observations[0].Length;
        if (n < 2 || p == 0)
            throw new ArgumentException("PCA needs at least two observations and one variable.", nameof(data));

        if (scale)
        {
            for (int j = 0; j < p; j++)
            {
                double mean = center ? StatisticsHelper.RMean(observations.Select(r => r[j]).ToArray()) : 0.0;
                double sd = Math.Sqrt(observations.Sum(r => (r[j] - mean) * (r[j] - mean)) / (n - 1));
                if (sd == 0)
                    throw new ArgumentException("Cannot rescale a constant/zero column to unit variance (prcomp).", nameof(data));
                foreach (var r in observations) r[j] = (r[j] - mean) / sd + mean; // mean is added back so Compute() sees the same centred matrix
            }
        }

        var pca = PrincipalComponents.Compute(observations.Select(r => (IReadOnlyList<double>)r).ToList(), Math.Min(n, p), center);
        var sdev = pca.ExplainedVariance.Select(Math.Sqrt).ToArray();
        double total = pca.ExplainedVariance.Sum();
        var proportion = pca.ExplainedVariance.Select(v => v / total).ToArray();
        var cumulative = new double[proportion.Length];
        double running = 0;
        for (int k = 0; k < cumulative.Length; k++) cumulative[k] = running += proportion[k];

        var rotation = Enumerable.Range(0, p).Select(j => pca.Loadings.Select(l => l[j]).ToArray()).ToArray();
        return new MethylationPca(sdev, proportion, cumulative, rotation, pca.Scores);
    }

    // clusterSamples / PCASamples preamble: rows without NA counts, fractions, optional standard-deviation filter.
    private static double[][] FilteredMethylationFractions(MethylBase data, bool sdFilter, double sdThreshold, bool filterByQuantile)
    {
        ValidateMethylBase(data);
        int samples = data.SampleIds.Count;
        var fractions = data.Sites
            .Where(s => s.NumCs.All(v => !double.IsNaN(v)) && s.NumTs.All(v => !double.IsNaN(v)))
            .Select(s => Enumerable.Range(0, samples).Select(j => s.NumCs[j] / (s.NumCs[j] + s.NumTs[j])).ToArray())
            .ToArray();
        if (fractions.Length == 0)
            throw new ArgumentException("No site without a missing count.", nameof(data));
        if (fractions.Any(r => r.Any(double.IsNaN)))
            throw new ArgumentException("A site has coverage 0 in a sample: its methylation fraction is NaN (R stops in quantile / the row filter).", nameof(data));
        if (!sdFilter)
            return fractions;

        // rowSds: sqrt(Σ (x − rowMean)² / (n − 1)), NA when n ≤ 1.
        double[] sds = fractions.Select(r =>
        {
            if (r.Length <= 1) return double.NaN;
            double mean = r.Sum() / r.Length;
            return Math.Sqrt(r.Sum(v => (v - mean) * (v - mean)) / (r.Length - 1));
        }).ToArray();
        if (sds.Any(double.IsNaN))
            throw new ArgumentException("The standard deviation filter needs at least two samples.", nameof(data));
        double cutoff = filterByQuantile ? StatisticsHelper.SampleQuantileType7(sds, sdThreshold) : sdThreshold;
        return fractions.Where((_, i) => sds[i] > cutoff).ToArray();
    }

    // scale(): centre on the column mean (na.rm), divide by the column standard deviation; a constant column becomes NaN (0 / 0).
    private static IReadOnlyList<IReadOnlyList<double>> ScaleColumns(double[][] samplesBySite)
    {
        int n = samplesBySite.Length;
        int p = n == 0 ? 0 : samplesBySite[0].Length;
        var scaled = samplesBySite.Select(_ => new double[p]).ToArray();
        for (int j = 0; j < p; j++)
        {
            double mean = StatisticsHelper.RMean(samplesBySite.Select(r => r[j]).ToArray());
            double sd = Math.Sqrt(samplesBySite.Sum(r => (r[j] - mean) * (r[j] - mean)) / Math.Max(1, n - 1));
            for (int i = 0; i < n; i++) scaled[i][j] = (samplesBySite[i][j] - mean) / sd;
        }

        return scaled;
    }

    private static void ValidateMethylBase(MethylBase data)
    {
        ArgumentNullException.ThrowIfNull(data);
        ArgumentNullException.ThrowIfNull(data.SampleIds);
        ArgumentNullException.ThrowIfNull(data.Sites);
        foreach (var site in data.Sites)
        {
            if (site is null || site.NumCs is null || site.NumTs is null
                || site.NumCs.Count != data.SampleIds.Count || site.NumTs.Count != data.SampleIds.Count)
                throw new ArgumentException("Every site needs one numCs and one numTs per sample.", nameof(data));
        }
    }
}
