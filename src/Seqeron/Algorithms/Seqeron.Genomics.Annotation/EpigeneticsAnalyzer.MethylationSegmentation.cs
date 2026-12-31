// methylKit 1.40.0 (Akalin et al. 2012, Genome Biol 13:R87) methSeg and methSeg2bed (audit R6-A6.3, R/methSeg.R): fastseg segmentation of
// the methylation (or methylation-difference) track of every chromosome, Gaussian-mixture grouping of the segments with mclust, optional
// joining of neighbouring segments of one group. The diagnostic plots of methSeg are not reproduced. Oracle: the real methylKit 1.28.0 with
// fastseg 1.48.0 and mclust 6.1.4 (tools/review/oracles/B15/methylkit_qc/methseg_oracle.R); cross-checks in B15.md F238-F239.

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    /// <summary>A site with a methylation score (the <c>meth</c> or <c>meth.diff</c> column of the GRanges methSeg takes).</summary>
    /// <param name="Chromosome">Chromosome (sequence) name.</param>
    /// <param name="Start">1-based start.</param>
    /// <param name="End">1-based end.</param>
    /// <param name="Score">Methylation percentage or difference (NaN = NA).</param>
    public sealed record MethSegSite(string Chromosome, long Start, long End, double Score);

    /// <summary>A segment of <see cref="MethSeg"/> (one row of the GRanges methSeg returns).</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">1-based start of the first site.</param>
    /// <param name="End">End of the last site.</param>
    /// <param name="Id">Score column name (<c>meth</c> or <c>meth.diff</c>).</param>
    /// <param name="NumMark">fastseg's <c>num.mark</c>: end row − start row (one less than the number of sites, as the GRanges branch of <c>fastseg()</c>).</param>
    /// <param name="SegMean">Mean score of the segment.</param>
    /// <param name="StartRow">First row within the chromosome (1-based).</param>
    /// <param name="EndRow">Last row within the chromosome.</param>
    /// <param name="SegGroup">Mixture component of the segment (1-based as text); null when there is nothing to group.</param>
    public sealed record MethylSegment(string Chromosome, long Start, long End, string Id, int NumMark, double SegMean, int StartRow, int EndRow, string? SegGroup);

    /// <summary>Options of <see cref="MethSeg"/> (the <c>...</c> arguments of <c>methSeg</c>, passed on to <c>fastseg</c> and <c>Mclust</c>).</summary>
    /// <param name="JoinNeighbours"><c>join.neighbours</c>: merge neighbouring segments of one group.</param>
    /// <param name="Type"><c>type</c> of fastseg: 1 (default) or 2.</param>
    /// <param name="Alpha"><c>alpha</c>: fraction in (0, 1) or integer count.</param>
    /// <param name="SegMedianT"><c>segMedianT</c>: null = median ± 1.5 sd.</param>
    /// <param name="MinSeg"><c>minSeg</c>.</param>
    /// <param name="Eps"><c>eps</c>: null = 0, the default of <c>fastseg()</c> (which methSeg calls; fastseg passes its explicit <c>eps = 0</c> on, so segmentGeneral's "missing eps = 0.75 quantile of |diff|" branch is never taken: B15.md F238).</param>
    /// <param name="Delta"><c>delta</c>.</param>
    /// <param name="MaxInt"><c>maxInt</c> (fastseg default 40).</param>
    /// <param name="CyberWeight"><c>cyberWeight</c>.</param>
    /// <param name="MclustGroups"><c>G</c> of Mclust (default 1..9).</param>
    /// <param name="MclustModels"><c>modelNames</c> of Mclust restricted to "E" / "V" (default both; the default of univariate data).</param>
    /// <param name="MclustSubset">1-based segments that initialise mclust (<c>initialization = list(subset = )</c>); R draws 2000 at random when there are more than 2000 segments, so this is required then.</param>
    public sealed record MethSegOptions(
        bool JoinNeighbours = false, int Type = 1, double Alpha = 0.05, IReadOnlyList<double>? SegMedianT = null, int MinSeg = 4, double? Eps = null,
        int Delta = 5, int MaxInt = 40, double CyberWeight = 10, IReadOnlyList<int>? MclustGroups = null, IReadOnlyList<string>? MclustModels = null,
        IReadOnlyList<int>? MclustSubset = null);

    /// <summary>
    /// methylKit <c>methSeg</c> of a <c>methylRaw</c> object: the score is <c>100 · numCs / coverage</c> of one sample of <paramref name="data"/>
    /// (coverage = numCs + numTs; 0/0 = NaN).
    /// </summary>
    /// <param name="data">United (or single-sample) counts.</param>
    /// <param name="sample">Zero-based sample.</param>
    /// <param name="options">Segmentation and grouping options.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="sample"/> is not a sample of <paramref name="data"/>.</exception>
    public static IReadOnlyList<MethylSegment> MethSegRaw(MethylBase data, int sample = 0, MethSegOptions? options = null)
    {
        ValidateMethylBase(data);
        if (sample < 0 || sample >= data.SampleIds.Count)
            throw new ArgumentOutOfRangeException(nameof(sample), sample, "No such sample.");
        var sites = data.Sites.Select(s => new MethSegSite(s.Chromosome, s.Start, s.End, 100.0 * s.NumCs[sample] / (s.NumCs[sample] + s.NumTs[sample]))).ToList();
        return MethSeg(sites, "meth", options);
    }

    /// <summary>methylKit <c>methSeg</c> of a <c>methylDiff</c> object: the score is <c>meth.diff</c>.</summary>
    /// <param name="sites">Sites of a calculateDiffMeth result.</param>
    /// <param name="options">Segmentation and grouping options.</param>
    public static IReadOnlyList<MethylSegment> MethSegDiff(IReadOnlyList<MethylDiffSite> sites, MethSegOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        return MethSeg(sites.Select(s => new MethSegSite(s.Chromosome, s.Start, s.End, s.MethDiff)).ToList(), "meth.diff", options);
    }

    /// <summary>
    /// methylKit <c>methSeg</c> (<c>R/methSeg.R</c>): sites are sorted by position when they are not (chromosomes keep their order of first
    /// appearance, as the sequence levels of the GRanges); chromosomes with fewer than two sites are dropped; every remaining chromosome is
    /// segmented by fastseg (<see cref="FastSegmentation.SegmentGeneral"/>, chromosomes in sorted order); the segments of all chromosomes are
    /// grouped by the BIC-best univariate Gaussian mixture of their mean scores (<see cref="UnivariateMclust"/>, 1..9 components, models E
    /// and V); with <see cref="MethSegOptions.JoinNeighbours"/> neighbouring segments of a group are merged (start = min, end = max, num.mark =
    /// sum, seg.mean = mean of the segment means) and keep the group of the first clustering (R's second clustering only draws a plot).
    /// </summary>
    /// <param name="sites">Scored sites (at least two).</param>
    /// <param name="id">Score column name reported in <see cref="MethylSegment.Id"/>.</param>
    /// <param name="options">Segmentation and grouping options.</param>
    /// <returns>Segments ordered by chromosome (sorted names) and start. One segment overall: group "1" (R warns and returns it).</returns>
    /// <exception cref="ArgumentException">Fewer than two sites, no chromosome with two sites, more than 2000 segments without a mixture subset, or no mixture could be fitted.</exception>
    public static IReadOnlyList<MethylSegment> MethSeg(IReadOnlyList<MethSegSite> sites, string id = "meth", MethSegOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        options ??= new MethSegOptions();
        if (sites.Count <= 1) throw new ArgumentException("segmentation requires at least two ranges.", nameof(sites));
        var levels = sites.Select(s => s.Chromosome).Distinct(StringComparer.Ordinal).ToList();
        var ordered = sites.Select((s, i) => (Site: s, Level: levels.IndexOf(s.Chromosome), Index: i))
            .OrderBy(t => t.Level).ThenBy(t => t.Site.Start).ThenBy(t => t.Site.End).ThenBy(t => t.Index).Select(t => t.Site).ToList();
        var byChromosome = ordered.GroupBy(s => s.Chromosome, StringComparer.Ordinal).Where(g => g.Count() > 1).ToDictionary(g => g.Key, g => g.ToList(), StringComparer.Ordinal);
        if (byChromosome.Count == 0) throw new ArgumentException("no chromosome has at least two ranges.", nameof(sites));

        var segments = new List<MethylSegment>();
        foreach (string chromosome in byChromosome.Keys.OrderBy(c => c, StringComparer.Ordinal))
        {
            var rows = byChromosome[chromosome];
            var result = FastSegmentation.SegmentGeneral(rows.Select(r => r.Score).ToArray(), options.Type, options.Alpha, options.SegMedianT, options.MinSeg,
                options.Eps ?? 0.0, options.Delta, options.MaxInt, options.CyberWeight);
            foreach (var s in result.FinalSegments)
                segments.Add(new MethylSegment(chromosome, rows[s.Start - 1].Start, rows[s.End - 1].End, id, s.End - s.Start, s.Mean, s.Start, s.End, null));
        }

        if (segments.Count == 1) return [segments[0] with { SegGroup = "1" }];

        var fit = UnivariateMclust.Mclust(segments.Select(s => s.SegMean).ToArray(), options.MclustGroups, options.MclustModels, options.MclustSubset)
                  ?? throw new ArgumentException("no mixture model could be fitted to the segment means.");
        for (int i = 0; i < segments.Count; i++)
            segments[i] = segments[i] with { SegGroup = fit.Classification[i].ToString(CultureInfo.InvariantCulture) };
        return options.JoinNeighbours ? JoinSegmentNeighbours(segments) : segments;
    }

    // joinSegmentNeighbours: per chromosome (in the order of appearance), runs of equal seg.group become one row (then unique()).
    private static List<MethylSegment> JoinSegmentNeighbours(List<MethylSegment> segments)
    {
        var joined = new List<MethylSegment>();
        foreach (var chromosome in segments.GroupBy(s => s.Chromosome, StringComparer.Ordinal))
        {
            var rows = chromosome.ToList();
            var result = new List<MethylSegment>();
            for (int i = 0; i < rows.Count;)
            {
                int j = i;
                while (j + 1 < rows.Count && rows[j + 1].SegGroup == rows[i].SegGroup) j++;
                var run = rows.GetRange(i, j - i + 1);
                var merged = run.Count == 1 ? run[0] : run[0] with
                {
                    Start = run.Min(r => r.Start),
                    End = run.Max(r => r.End),
                    NumMark = run.Sum(r => r.NumMark),
                    SegMean = StatisticsHelper.RMean(run.Select(r => r.SegMean).ToArray()),
                    StartRow = run.Min(r => r.StartRow),
                    EndRow = run.Max(r => r.EndRow),
                };
                if (!result.Contains(merged)) result.Add(merged);
                i = j + 1;
            }

            joined.AddRange(result);
        }

        return joined;
    }

    /// <summary>The default <c>trackLine</c> of <c>methSeg2bed</c>.</summary>
    public const string DefaultMethSegTrackLine = "track name='meth segments' description='meth segments' itemRgb=On";

    /// <summary>
    /// methylKit <c>methSeg2bed</c>: the BED text rtracklayer's <c>export.bed</c> writes for the segments: the track line, then per segment
    /// chromosome, start − 1, end, group (name), the segment mean (score, 15 significant digits), strand ".", thickStart, thickEnd and
    /// <c>itemRgb</c> = <c>rgb(colorRamp(c("gray", "green", "darkgreen"))((mean − min) / (max − min)))</c>. With <paramref name="colorRamp"/> false,
    /// or one segment, there are no name, thick and colour columns and <c>itemRgb=On</c> is dropped from the track line.
    /// </summary>
    /// <param name="segments">Segments of <see cref="MethSeg"/>.</param>
    /// <param name="trackLine">The track line (null = none; default <see cref="DefaultMethSegTrackLine"/>).</param>
    /// <param name="colorRamp">Colour the segments (default) or not (R <c>colramp = NULL</c>).</param>
    /// <exception cref="ArgumentException">No segment, or all segment means equal but non-zero (R: NaN colours).</exception>
    public static string MethSegToBed(IReadOnlyList<MethylSegment> segments, string? trackLine = DefaultMethSegTrackLine, bool colorRamp = true)
    {
        ArgumentNullException.ThrowIfNull(segments);
        if (segments.Count == 0) throw new ArgumentException("No segments.", nameof(segments));
        bool colour = colorRamp && segments.Count > 1;
        if (!colour && trackLine is not null)
            trackLine = trackLine.Replace("itemRgb=On", string.Empty, StringComparison.Ordinal);
        var text = new StringBuilder();
        if (trackLine is not null) text.Append(FormatTrackLine(trackLine)).Append('\n');
        double min = segments.Min(s => s.SegMean), max = segments.Max(s => s.SegMean);
        bool zeroMean = StatisticsHelper.RMean(segments.Select(s => s.SegMean).ToArray()) == 0;
        if (colour && !zeroMean && max == min) throw new ArgumentException("All segment means are equal: the colour scale is undefined.", nameof(segments));
        foreach (var s in segments)
        {
            long start0 = s.Start - 1;
            text.Append(s.Chromosome).Append('\t').Append(start0.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(s.End.ToString(CultureInfo.InvariantCulture)).Append('\t');
            text.Append(colour ? s.SegGroup ?? "." : ".").Append('\t').Append(FormatR15(s.SegMean)).Append("\t.");
            if (colour)
            {
                double score = zeroMean ? 0 : (s.SegMean - min) / (max - min);
                var (r, g, b) = ColorRampGrayGreenDarkgreen(score);
                text.Append('\t').Append(start0.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(s.End.ToString(CultureInfo.InvariantCulture))
                    .Append('\t').Append(r.ToString(CultureInfo.InvariantCulture)).Append(',').Append(g.ToString(CultureInfo.InvariantCulture)).Append(',').Append(b.ToString(CultureInfo.InvariantCulture));
            }

            text.Append('\n');
        }

        return text.ToString();
    }

    // colorRamp(c("gray", "green", "darkgreen")): linear in sRGB over the knots 0, 0.5, 1 ("gray" #BEBEBE, "green" #00FF00, "darkgreen" #006400);
    // rgb(, maxColorValue = 255) of the interpolated doubles.
    private static (int R, int G, int B) ColorRampGrayGreenDarkgreen(double x)
    {
        double[][] knots = [[190, 190, 190], [0, 255, 0], [0, 100, 0]];
        int segment = x < 0.5 ? 0 : 1;
        double t = (x - 0.5 * segment) / 0.5;
        int Channel(int c) => (int)(knots[segment][c] + t * (knots[segment + 1][c] - knots[segment][c]));
        return (Channel(0), Channel(1), Channel(2));
    }

    // rtracklayer writes the track line with double-quoted values and lower-case on / off.
    private static string FormatTrackLine(string line)
    {
        var parts = new List<string>();
        foreach (Match m in Regex.Matches(line, @"(\w+)=('[^']*'|""[^""]*""|\S+)"))
        {
            string value = m.Groups[2].Value;
            bool quoted = value.Length > 1 && (value[0] == '\'' || value[0] == '"');
            if (quoted) value = value[1..^1];
            else if (value.Equals("On", StringComparison.OrdinalIgnoreCase)) value = "on";
            else if (value.Equals("Off", StringComparison.OrdinalIgnoreCase)) value = "off";
            parts.Add(value.Any(char.IsWhiteSpace) ? $"{m.Groups[1].Value}=\"{value}\"" : $"{m.Groups[1].Value}={value}");
        }

        return line.StartsWith("track", StringComparison.Ordinal) ? "track " + string.Join(' ', parts) : string.Join(' ', parts);
    }

    // R's as.character / paste of a double: 15 significant digits, fixed unless scientific is shorter.
    private static string FormatR15(double value)
    {
        if (double.IsNaN(value)) return "NaN";
        if (double.IsInfinity(value)) return value > 0 ? "Inf" : "-Inf";
        if (value == 0) return "0";
        string sci = value.ToString("E14", CultureInfo.InvariantCulture);     // d.dddddddddddddde+XXX
        int ePos = sci.IndexOf('E', StringComparison.Ordinal);
        string mantissa = sci[..ePos].TrimEnd('0').TrimEnd('.');
        int exponent = int.Parse(sci[(ePos + 1)..], CultureInfo.InvariantCulture);
        string digits = mantissa.Replace("-", string.Empty, StringComparison.Ordinal).Replace(".", string.Empty, StringComparison.Ordinal);
        int significant = digits.Length;
        string sign = value < 0 ? "-" : string.Empty;
        string sciText = sign + mantissa.TrimStart('-') + "e" + (exponent < 0 ? "-" : "+") + Math.Abs(exponent).ToString("00", CultureInfo.InvariantCulture);
        int decimals = Math.Max(0, significant - 1 - exponent);
        string fixedText = Math.Abs(value).ToString("F" + decimals.ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        fixedText = sign + fixedText;
        return fixedText.Length <= sciText.Length ? fixedText : sciText;
    }
}
