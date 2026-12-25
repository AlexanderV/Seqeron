using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    #region methylKit coverage pre-processing (filterByCoverage, normalizeCoverage)

    /// <summary>Statistic that sets the per-sample coverage scale of <see cref="NormalizeCoverage"/> (methylKit <c>method</c>).</summary>
    public enum CoverageNormalization
    {
        /// <summary>No normalisation (default).</summary>
        None,

        /// <summary>Scale to the sample with the largest <em>median</em> coverage (<c>method = "median"</c>, methylKit default).</summary>
        Median,

        /// <summary>Scale to the sample with the largest <em>mean</em> coverage (<c>method = "mean"</c>).</summary>
        Mean
    }

    /// <summary>
    /// methylKit <c>filterByCoverage</c> (Akalin et al. 2012; methylKit 1.40.0 <c>backbone.R</c>) for one sample: discards bases with
    /// coverage below a lower or at/above an upper cut-off. A percentile cut-off overrides the count cut-off of the same side
    /// (<c>lo.perc</c> over <c>lo.count</c>, <c>hi.perc</c> over <c>hi.count</c>); the percentile is R <c>quantile(coverage, perc/100)</c>
    /// (type 7) over the sample's covered bases. A base is kept when <c>coverage ≥ lo</c> and <c>coverage &lt; hi</c> (the upper
    /// bound is exclusive). With no cut-off the sites are returned unchanged; with any cut-off, sites of coverage 0 (not a methylKit
    /// base) are dropped and not counted in the percentile.
    /// </summary>
    /// <param name="sites">The sample's sites (order is kept).</param>
    /// <param name="loCount">Lower coverage cut-off, inclusive (<c>lo.count</c>).</param>
    /// <param name="loPerc">Lower coverage percentile in [0, 100] (<c>lo.perc</c>; overrides <paramref name="loCount"/>).</param>
    /// <param name="hiCount">Upper coverage cut-off, exclusive (<c>hi.count</c>).</param>
    /// <param name="hiPerc">Upper coverage percentile in [0, 100] (<c>hi.perc</c>; overrides <paramref name="hiCount"/>); the bases at the percentile are discarded too.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A percentile is outside [0, 100], a cut-off is not finite, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IReadOnlyList<MethylationSite> FilterByCoverage(
        IEnumerable<MethylationSite> sites,
        double? loCount = null,
        double? loPerc = null,
        double? hiCount = null,
        double? hiPerc = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        ValidateCoverageFilter(loCount, loPerc, hiCount, hiPerc);
        var list = sites.ToList();
        ValidateProfileSites(list);
        return ApplyCoverageFilter(list, loCount, loPerc, hiCount, hiPerc);
    }

    /// <summary>
    /// methylKit <c>normalizeCoverage</c> (methylKit 1.40.0 <c>normalizeCoverage.R</c>): scales the coverage of every sample towards
    /// the sample with the largest median (or mean) coverage. Per sample, <c>sc.fac = max(x)/x</c> with <c>x</c> the median/mean of
    /// the sample's coverage; then <c>coverage' = round(sc.fac · coverage)</c>, <c>numCs' = round(coverage' · numCs/coverage)</c> and
    /// <c>numTs' = round(coverage' · numTs/coverage)</c> with R's round-half-to-even. A returned site carries
    /// <c>Coverage = numCs' + numTs'</c> and <c>MethylationLevel = numCs'/Coverage</c> (the counts the later tiling sums;
    /// methylKit's own <c>coverage</c> column differs from <c>numCs' + numTs'</c> only where a rounding tie falls, and is never read downstream).
    /// Samples without covered sites are left out of the maximum and returned empty.
    /// </summary>
    /// <param name="samples">One site list per sample.</param>
    /// <param name="method">Median or mean coverage; <see cref="CoverageNormalization.None"/> returns the sites unchanged.</param>
    /// <exception cref="ArgumentNullException">An argument or a sample is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Unknown method, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IReadOnlyList<IReadOnlyList<MethylationSite>> NormalizeCoverage(
        IReadOnlyList<IEnumerable<MethylationSite>> samples,
        CoverageNormalization method = CoverageNormalization.Median)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown coverage normalisation.");
        var lists = new List<List<MethylationSite>>(samples.Count);
        foreach (var sample in samples)
        {
            if (sample is null)
                throw new ArgumentNullException(nameof(samples), "A sample is null.");
            var list = sample.ToList();
            ValidateProfileSites(list);
            lists.Add(list);
        }
        return ApplyCoverageNormalization(lists, method);
    }

    private static void ValidateCoverageFilter(double? loCount, double? loPerc, double? hiCount, double? hiPerc)
    {
        if (loCount is { } lc && !double.IsFinite(lc))
            throw new ArgumentOutOfRangeException(nameof(loCount), loCount, "The cut-off must be finite.");
        if (hiCount is { } hc && !double.IsFinite(hc))
            throw new ArgumentOutOfRangeException(nameof(hiCount), hiCount, "The cut-off must be finite.");
        if (loPerc is { } lp && !(lp >= 0.0 && lp <= 100.0))
            throw new ArgumentOutOfRangeException(nameof(loPerc), loPerc, "The percentile must lie in [0, 100].");
        if (hiPerc is { } hp && !(hp >= 0.0 && hp <= 100.0))
            throw new ArgumentOutOfRangeException(nameof(hiPerc), hiPerc, "The percentile must lie in [0, 100].");
    }

    // Shared by FilterByCoverage and the DMR pipeline (sites already validated).
    private static List<MethylationSite> ApplyCoverageFilter(
        List<MethylationSite> sites, double? loCount, double? loPerc, double? hiCount, double? hiPerc)
    {
        if (loCount is null && loPerc is null && hiCount is null && hiPerc is null)
            return sites;

        var covered = sites.Where(s => s.Coverage > 0).ToList();
        if (covered.Count == 0)
            return covered;

        double[]? coverages = null;
        double Percentile(double perc) =>
            StatisticsHelper.SampleQuantileType7(coverages ??= covered.Select(s => (double)s.Coverage).ToArray(), perc / 100.0);

        // methylKit: a percentile replaces the count cut-off of its side.
        double? lo = loPerc is { } lp ? Percentile(lp) : loCount;
        double? hi = hiPerc is { } hp ? Percentile(hp) : hiCount;
        return covered.Where(s => (lo is not { } l || s.Coverage >= l) && (hi is not { } h || s.Coverage < h)).ToList();
    }

    private static List<List<MethylationSite>> ApplyCoverageNormalization(List<List<MethylationSite>> samples, CoverageNormalization method)
    {
        if (method == CoverageNormalization.None)
            return samples;

        var scale = samples.Select(sample =>
        {
            var coverage = sample.Where(s => s.Coverage > 0).Select(s => (double)s.Coverage).ToList();
            if (coverage.Count == 0)
                return double.NaN;
            return method == CoverageNormalization.Median ? StatisticsHelper.Median(coverage) : coverage.Average();
        }).ToArray();
        double largest = scale.Where(x => !double.IsNaN(x)).DefaultIfEmpty(double.NaN).Max();

        var result = new List<List<MethylationSite>>(samples.Count);
        for (int i = 0; i < samples.Count; i++)
        {
            if (double.IsNaN(scale[i]))
            {
                result.Add(new List<MethylationSite>());
                continue;
            }

            double factor = largest / scale[i];
            var scaled = new List<MethylationSite>(samples[i].Count);
            foreach (var site in samples[i].Where(s => s.Coverage > 0))
            {
                int methylated = MethylatedReads(site);
                double fractionC = (double)methylated / site.Coverage;
                double fractionT = (double)(site.Coverage - methylated) / site.Coverage;
                double coverage = Math.Round(factor * site.Coverage, MidpointRounding.ToEven);
                int c = (int)Math.Round(coverage * fractionC, MidpointRounding.ToEven);
                int t = (int)Math.Round(coverage * fractionT, MidpointRounding.ToEven);
                scaled.Add(site with { Coverage = c + t, MethylationLevel = c + t == 0 ? 0.0 : (double)c / (c + t) });
            }
            result.Add(scaled);
        }
        return result;
    }

    #endregion
}
