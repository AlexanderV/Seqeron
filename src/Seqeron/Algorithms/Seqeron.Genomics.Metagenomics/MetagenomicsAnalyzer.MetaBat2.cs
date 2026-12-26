// MetaBAT 2 binning (META-BIN-001): a C# port of MetaBAT 2.15.
//
// Kang DD, Li F, Kirton E, Thomas A, Egan R, An H, Wang Z (2019). MetaBAT 2: an adaptive binning algorithm for
// robust and efficient genome reconstruction from metagenome assemblies. PeerJ 7:e7359.
// Reference implementation: berkeleylab/metabat 2.15, src/metabat2.cpp, metabat2.h, ranker.h.
//
// MetaBAT, Copyright (c) The Regents of the University of California, through Lawrence Berkeley National
// Laboratory (subject to receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved.
// Redistributed (as a port) under the MetaBAT BSD-style licence: redistribution and use in source and binary
// forms, with or without modification, are permitted provided that source redistributions retain the above
// copyright notice, this list of conditions and the disclaimer; binary redistributions reproduce them in the
// documentation; and neither the name of the University of California, Lawrence Berkeley National Laboratory,
// U.S. Dept. of Energy nor the names of its contributors is used to endorse derived products without specific
// prior written permission. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
// EXPRESS OR IMPLIED WARRANTIES ARE DISCLAIMED.

using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    #region MetaBAT 2 binning

    /// <summary>A contig with per-sample read depth, as in MetaBAT's depth table.</summary>
    /// <param name="ContigId">Unique contig identifier.</param>
    /// <param name="Sequence">Contig sequence.</param>
    /// <param name="MeanDepths">Mean base coverage in each sample (empty: composition-only binning).</param>
    /// <param name="DepthVariances">
    /// Variance of the base coverage in each sample (<c>jgi_summarize_bam_contig_depths</c>). Null for every
    /// contig: the variance is taken to equal the mean (MetaBAT <c>--cvExt</c>).
    /// </param>
    public readonly record struct MetaBatContig(
        string ContigId,
        string Sequence,
        IReadOnlyList<double> MeanDepths,
        IReadOnlyList<double>? DepthVariances = null);

    /// <summary>MetaBAT 2 parameters; defaults are those of <c>metabat2</c> 2.15.</summary>
    public sealed record MetaBat2Options
    {
        /// <summary>Minimum contig length for the graph (<c>-m</c>, ≥ 1500). Shorter contigs of ≥ 1000 bp can only be recruited.</summary>
        public int MinContig { get; init; } = 2500;

        /// <summary>Percentage of contigs that should be connected in the TNF graph (<c>--maxP</c>).</summary>
        public double MaxP { get; init; } = 95;

        /// <summary>Minimum edge score (<c>--minS</c>).</summary>
        public double MinS { get; init; } = 60;

        /// <summary>Maximum edges per node (<c>--maxEdges</c>).</summary>
        public int MaxEdges { get; init; } = 200;

        /// <summary>TNF probability cutoff in percent (<c>--pTNF</c>); 0 = estimate from the data.</summary>
        public double PTnf { get; init; }

        /// <summary>Disable recruitment of dissolved and short contigs (<c>--noAdd</c>).</summary>
        public bool NoAdd { get; init; }

        /// <summary>Minimum mean depth of a sample to count (<c>-x</c>).</summary>
        public double MinCV { get; init; } = 1;

        /// <summary>Minimum total effective mean depth of a contig (<c>--minCVSum</c>).</summary>
        public double MinCVSum { get; init; } = 1;

        /// <summary>Minimum total length of a reported bin (<c>-s</c>).</summary>
        public long MinClusterSize { get; init; } = 200_000;

        /// <summary>
        /// Seed of the C <c>rand()</c> sequence used to estimate the TNF cutoff (<c>--seed</c>). The default 1
        /// makes runs reproducible (<c>metabat2</c>'s own default, 0, seeds from the clock).
        /// </summary>
        public uint Seed { get; init; } = 1;
    }

    /// <summary>
    /// MetaBAT 2 result with the contigs left out of every bin, by the file in which <c>metabat2 --unbinned</c>
    /// writes them.
    /// </summary>
    /// <param name="Bins">The bins.</param>
    /// <param name="Unbinned">
    /// <c>*.unbinned.fa</c>: contigs of at least 1000 bp with usable depth that are in no bin (long ones first).
    /// </param>
    /// <param name="TooShort"><c>*.tooShort.fa</c>: contigs shorter than 1000 bp.</param>
    /// <param name="LowDepth">
    /// <c>*.lowDepth.fa</c>: contigs of at least 1000 bp rejected for their depth (total effective mean depth below
    /// <c>--minCVSum</c>, a mean above 1e7 or a variance above 1e14), in input order.
    /// </param>
    public sealed record MetaBat2Binning(
        IReadOnlyList<GenomeBin> Bins,
        IReadOnlyList<string> Unbinned,
        IReadOnlyList<string> TooShort,
        IReadOnlyList<string> LowDepth);

    private const int MetaBatTnfSize = 136;
    private const int MetaBatMinSmallContig = 1000;
    private const int MetaBatMinSamplesForCorrelation = 3;
    private const int MetaBatMinRecruitingClusterSize = 10;

    /// <summary>
    /// Bins contigs with MetaBAT 2 (Kang et al. 2019), ported from <c>metabat2</c> 2.15: length-dependent
    /// logistic tetranucleotide-frequency distance, abundance distance (overlap of normal depth distributions)
    /// and depth correlation combined into a sparse graph, partitioned by modified label propagation,
    /// recruitment of dissolved/short contigs (≥ 3 samples), and rescue of long singletons. The number of bins
    /// is determined by the data. Single-threaded and deterministic for a given <see cref="MetaBat2Options.Seed"/>.
    /// Short-contig recruitment behaves as <c>metabat2 -v</c>: without <c>-v</c> version 2.15 leaves the total
    /// short-contig length at 0 and so discards every short-contig recruitment.
    /// </summary>
    /// <param name="contigs">Contigs; every contig must have the same number of samples.</param>
    /// <param name="options">Parameters; null = MetaBAT defaults.</param>
    /// <returns>
    /// Bins of at least <see cref="MetaBat2Options.MinClusterSize"/> bp, numbered by their first contig;
    /// contigs keep input order (long ones first). <see cref="BinContigsMetaBat2WithUnbinned"/> also lists the
    /// contigs in no bin.
    /// <see cref="GenomeBin.Coverage"/> is the mean over contigs of the mean depth over samples.
    /// </returns>
    /// <exception cref="ArgumentNullException">A null argument, sequence or depth list.</exception>
    /// <exception cref="ArgumentException">Duplicate identifiers or inconsistent sample counts.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter or depth is out of range.</exception>
    public static IReadOnlyList<GenomeBin> BinContigsMetaBat2(
        IEnumerable<MetaBatContig> contigs,
        MetaBat2Options? options = null)
        => BinContigsMetaBat2WithUnbinned(contigs, options).Bins;

    /// <summary>
    /// <see cref="BinContigsMetaBat2"/> that also returns the contigs left out of every bin
    /// (<c>metabat2 --unbinned</c>).
    /// </summary>
    /// <param name="contigs">Contigs; every contig must have the same number of samples.</param>
    /// <param name="options">Parameters; null = MetaBAT defaults.</param>
    public static MetaBat2Binning BinContigsMetaBat2WithUnbinned(
        IEnumerable<MetaBatContig> contigs,
        MetaBat2Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        options ??= new MetaBat2Options();
        ValidateMetaBatOptions(options);

        var all = contigs.ToList();
        var (nSamples, meanOnly) = ValidateMetaBatContigs(all);

        double minS = options.MinS / 100;
        double maxP = options.MaxP / 100;
        double minCvSum = Math.Max(options.MinCV, options.MinCVSum);

        // Long contigs form the graph, contigs of 1000..MinContig bp can only be recruited.
        var large = new List<MetaBatContig>();
        var small = new List<MetaBatContig>();
        var tooShort = new List<string>();
        var lowDepth = new List<string>();
        foreach (var contig in all)
        {
            int length = contig.Sequence.Length;
            // MinContig ≥ 1500, so everything below 1000 bp is neither binned nor recruited.
            if (length < MetaBatMinSmallContig)
                tooShort.Add(contig.ContigId);
            else if (nSamples > 0 && !HasUsableDepth(contig, meanOnly, options.MinCV, minCvSum))
                lowDepth.Add(contig.ContigId);
            else if (length >= options.MinContig)
                large.Add(contig);
            else
                small.Add(contig);
        }

        int n = large.Count;
        // MetaBAT stores depths, variances and TNF in single precision.
        var abd = large.Select(c => ToSingle(c.MeanDepths)).ToArray();
        var abdVar = large.Select(c => ToSingle(meanOnly ? c.MeanDepths : c.DepthVariances!)).ToArray();
        var clusters = new Dictionary<int, List<int>>();

        if (n > 1)
        {
            var tnf = large.Select(c => MetaBatTnf(c.Sequence)).ToArray();
            var logSizes = large.Select(c => Math.Log10(Math.Min(c.Sequence.Length, 500000))).ToArray();
            double TnfSimilarity(int i, int j) => 1.0 - MetaBatTnfDistance(tnf[i], tnf[j], logSizes[i], logSizes[j]);

            var rand = new GlibcRandom(options.Seed);
            var membership = MetaBatPartition(n, TnfSimilarity, abd, abdVar, nSamples, options, maxP, minS, rand);
            if (membership is not null)
            {
                for (int i = 0; i < n; i++)
                {
                    if (!clusters.TryGetValue(membership[i], out var members))
                        clusters[membership[i]] = members = new List<int>();
                    members.Add(i);
                }

                Recruit(clusters, large, small, abd, meanOnly, nSamples, options);
            }
        }

        // Long contigs that are a bin on their own.
        var binned = clusters.Values.SelectMany(m => m).ToHashSet();
        for (int i = 0; i < n; i++)
        {
            if (large[i].Sequence.Length >= options.MinClusterSize && !binned.Contains(i))
                clusters[i] = new List<int> { i };
        }

        MetaBatContig Contig(int index) => index < n ? large[index] : small[index - n];

        var bins = new List<GenomeBin>();
        var inBin = new bool[n + small.Count];
        foreach (var members in clusters.Values.Select(m => m.Order().ToList()).OrderBy(m => m[0]))
        {
            if (members.Sum(i => (long)Contig(i).Sequence.Length) < options.MinClusterSize)
                continue;

            foreach (int i in members)
                inBin[i] = true;
            var records = members.Select(i => Contig(i)).Select(c =>
                (c.ContigId, c.Sequence, Coverage: c.MeanDepths.Count == 0 ? 0.0 : c.MeanDepths.Average())).ToList();
            bins.Add(CreateGenomeBin(bins.Count + 1, records));
        }

        var unbinned = Enumerable.Range(0, inBin.Length).Where(i => !inBin[i]).Select(i => Contig(i).ContigId).ToList();
        return new MetaBat2Binning(bins, unbinned, tooShort, lowDepth);
    }

    /// <summary>A parsed MetaBAT depth table (<c>jgi_summarize_bam_contig_depths</c>).</summary>
    /// <param name="SampleNames">Column names of the mean depths (the BAM names).</param>
    /// <param name="Rows">One row per contig, in file order.</param>
    public sealed record MetaBatDepthTable(
        IReadOnlyList<string> SampleNames,
        IReadOnlyList<MetaBatDepthRow> Rows);

    /// <summary>Depths of one contig.</summary>
    /// <param name="ContigId">Contig name up to the first blank (<c>trim_fasta_label</c>).</param>
    /// <param name="MeanDepths">Mean depth per sample.</param>
    /// <param name="DepthVariances">Depth variance per sample; null for a mean-only table.</param>
    public readonly record struct MetaBatDepthRow(
        string ContigId,
        IReadOnlyList<double> MeanDepths,
        IReadOnlyList<double>? DepthVariances);

    /// <summary>
    /// Reads a depth file as <c>metabat2 -a</c> does: tab separated with one header line. By default the layout of
    /// <c>jgi_summarize_bam_contig_depths</c>, <c>contigName contigLen totalAvgDepth (bam bam-var)*</c> (length and
    /// total are not used). With <paramref name="meanOnly"/> (<c>--cvExt</c>, third-party tables) the layout is
    /// <c>contigName depth*</c> and the variances are taken to equal the means.
    /// </summary>
    /// <param name="reader">Depth file content.</param>
    /// <param name="meanOnly">The table has no variance columns (<c>--cvExt</c>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">
    /// No data line, an unpaired mean/variance column, a line with another number of columns, a value that is not a
    /// finite non-negative number, or a repeated contig.
    /// </exception>
    public static MetaBatDepthTable ParseMetaBatDepthTable(TextReader reader, bool meanOnly = false)
    {
        ArgumentNullException.ThrowIfNull(reader);
        int fixedColumns = meanOnly ? 1 : 3;
        int step = meanOnly ? 1 : 2;

        string? header = reader.ReadLine();
        var rows = new List<MetaBatDepthRow>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        int columns = -1;
        int lineNumber = 1;
        string[] Fields(string line)
        {
            // std::getline: a trailing separator does not open another field.
            var fields = line.Split('\t');
            return fields.Length > 1 && fields[^1].Length == 0 ? fields[..^1] : fields;
        }

        for (string? line; (line = reader.ReadLine()) is not null;)
        {
            lineNumber++;
            var fields = Fields(line);
            if (columns < 0)
            {
                // The first data line fixes the number of samples.
                columns = fields.Length;
                if (columns < fixedColumns || (columns - fixedColumns) % step != 0)
                    throw new FormatException(
                        $"Depth table line {lineNumber}: {columns} columns do not form contigName"
                        + (meanOnly ? " followed by depths." : ", contigLen, totalAvgDepth and mean/variance pairs."));
            }

            if (fields[0].Length == 0)
                continue;
            if (fields.Length != columns)
                throw new FormatException($"Depth table line {lineNumber}: {fields.Length} columns, expected {columns}.");

            int blank = fields[0].AsSpan().IndexOfAny(' ', '\t');
            string id = blank < 0 ? fields[0] : fields[0][..blank];
            if (!seen.Add(id))
                throw new FormatException($"Depth table line {lineNumber}: contig '{id}' is repeated.");

            int samples = (columns - fixedColumns) / step;
            var means = new double[samples];
            var variances = meanOnly ? null : new double[samples];
            for (int s = 0; s < samples; s++)
            {
                means[s] = Value(fields[fixedColumns + s * step]);
                if (variances is not null)
                    variances[s] = Value(fields[fixedColumns + s * step + 1]);
            }

            rows.Add(new MetaBatDepthRow(id, means, variances));

            double Value(string text)
                => double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double v)
                   && v >= 0 && double.IsFinite(v)
                    ? v
                    : throw new FormatException($"Depth table line {lineNumber}: invalid depth '{text}'.");
        }

        if (rows.Count == 0)
            throw new FormatException("The depth table has no data line.");

        var names = Fields(header!);
        var sampleNames = Enumerable.Range(0, (columns - fixedColumns) / step)
            .Select(s => fixedColumns + s * step)
            .Select(i => i < names.Length ? names[i] : "")
            .ToList();
        return new MetaBatDepthTable(sampleNames, rows);
    }

    /// <summary>
    /// The contigs of an assembly with the depths of a depth table, as <c>metabat2 -i assembly -a depths</c> takes
    /// them: assembly order, names cut at the first blank, and contigs without a depth line left out. (<c>metabat2</c>
    /// additionally stops when the table is not in assembly order; here the assembly order is used.)
    /// </summary>
    /// <param name="assembly">Contig names (FASTA headers) and sequences.</param>
    /// <param name="depths">The depth table.</param>
    /// <exception cref="ArgumentNullException">An argument, id or sequence is null.</exception>
    public static IReadOnlyList<MetaBatContig> ToMetaBatContigs(
        IEnumerable<(string ContigId, string Sequence)> assembly,
        MetaBatDepthTable depths)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(depths);

        var rows = depths.Rows.ToDictionary(r => r.ContigId, StringComparer.Ordinal);
        var contigs = new List<MetaBatContig>();
        foreach (var (contigId, sequence) in assembly)
        {
            if (contigId is null || sequence is null)
                throw new ArgumentNullException(nameof(assembly), "Contig id and sequence must not be null.");
            int blank = contigId.AsSpan().IndexOfAny(' ', '\t');
            if (rows.TryGetValue(blank < 0 ? contigId : contigId[..blank], out var row))
                contigs.Add(new MetaBatContig(contigId, sequence, row.MeanDepths, row.DepthVariances));
        }

        return contigs;
    }

    private static void ValidateMetaBatOptions(MetaBat2Options o)
    {
        static void Require(bool ok, string name, object value, string rule)
        {
            if (!ok) throw new ArgumentOutOfRangeException(name, value, rule);
        }

        Require(o.MinContig >= 1500, nameof(o.MinContig), o.MinContig, "Must be ≥ 1500.");
        Require(o.MaxP > 0 && o.MaxP < 100, nameof(o.MaxP), o.MaxP, "Must lie in (0, 100).");
        Require(o.MinS > 1 && o.MinS < 100, nameof(o.MinS), o.MinS, "Must lie in (1, 100).");
        Require(o.MaxEdges >= 1, nameof(o.MaxEdges), o.MaxEdges, "Must be ≥ 1.");
        Require(o.PTnf >= 0 && o.PTnf < 100, nameof(o.PTnf), o.PTnf, "Must lie in [0, 100).");
        Require(o.MinCV >= 0, nameof(o.MinCV), o.MinCV, "Must be ≥ 0.");
        Require(o.MinCVSum >= 0, nameof(o.MinCVSum), o.MinCVSum, "Must be ≥ 0.");
        Require(o.MinClusterSize >= 0, nameof(o.MinClusterSize), o.MinClusterSize, "Must be ≥ 0.");
    }

    private static (int Samples, bool MeanOnly) ValidateMetaBatContigs(List<MetaBatContig> contigs)
    {
        var ids = new HashSet<string>(StringComparer.Ordinal);
        int samples = contigs.Count == 0 ? 0 : contigs[0].MeanDepths?.Count ?? 0;
        bool meanOnly = contigs.Count == 0 || contigs[0].DepthVariances is null;

        foreach (var c in contigs)
        {
            if (c.ContigId is null || c.Sequence is null || c.MeanDepths is null)
                throw new ArgumentNullException(nameof(contigs), "Contig id, sequence and depths must not be null.");
            if (!ids.Add(c.ContigId))
                throw new ArgumentException($"Duplicate contig id '{c.ContigId}'.", nameof(contigs));
            if (c.MeanDepths.Count != samples || (c.DepthVariances is null) != meanOnly
                || (c.DepthVariances is not null && c.DepthVariances.Count != samples))
                throw new ArgumentException(
                    $"Contig '{c.ContigId}': every contig needs the same number of depths and variances.", nameof(contigs));
            foreach (double d in c.MeanDepths) ThrowIfInvalidDepth(d, c.ContigId);
            foreach (double v in c.DepthVariances ?? Array.Empty<double>()) ThrowIfInvalidDepth(v, c.ContigId);
        }

        return (samples, meanOnly);
    }

    private static bool HasUsableDepth(MetaBatContig contig, bool meanOnly, double minCv, double minCvSum)
    {
        double sum = 0;
        for (int s = 0; s < contig.MeanDepths.Count; s++)
        {
            double mean = meanOnly ? contig.MeanDepths[s] : (float)contig.MeanDepths[s];
            if (mean > 1e7 || (!meanOnly && contig.DepthVariances![s] > 1e14))
                return false;
            if (mean >= minCv)
                sum += mean;
        }

        return sum >= minCvSum;
    }

    private static float[] ToSingle(IReadOnlyList<double> values)
    {
        var result = new float[values.Count];
        for (int i = 0; i < result.Length; i++) result[i] = (float)values[i];
        return result;
    }

    // The 136 strand-independent tetranucleotides in MetaBAT's column order (the distance is order-free
    // only up to single-precision rounding).
    private static readonly string[] MetaBatTetranucleotides = (
        "GGTA AGCC AAAA ACAT AGTC ACGA CATA CGAA AAGT CAAA CCAG GGAC ATTA GATC CCTC CTAA ACTA AGGC GCAA CCGC CGCC AAAC "
        + "ACTC ATCC GACC GAGA ATAG ATCA CAGA AGTA ATGA AAAT TTAA TATA AGTG AGCT CCAC GGCC ACCC GGGA GCGC ATAC CTGA TAGA "
        + "ATAT GTCA CTCC ACAA ACCT TAAA AACG CGAG AGGG ATCG ACGC TCAA CTAC CTCA GACA GGAA CTTC GCCC CTGC TGCA GGCA CACG "
        + "GAGC AACT CATG AATT ACAG AGAT ATAA CATC GCCA TCGA CACA CAAC AAGG AGCA ATGG ATTC GTGA ACCG GATA GCTA CGTC CCCG "
        + "AAGC CGTA GTAC AGGA AATG CACC CAGC CGGC ACAC CCGG CCGA CCCC TGAA AACA AGAG CCCA CGGA TACA ACCA ACGT GAAC GTAA "
        + "ATGC GTTA TCCA CAGG ACTG AAAG AAGA CAAG GCGA AACC ACGG CCAA CTTA AGAC AGCG GAAA AATC ATTG GCAC CCTA CGAC CTAG "
        + "AGAA CGCA CGCG AATA").Split(' ');

    /// <summary>L2-normalised counts of the 136 canonical tetranucleotides (NaN if the contig has none).</summary>
    private static float[] MetaBatTnf(string sequence)
    {
        var counts = KmerAnalyzer.CountKmers(sequence, 4, new KmerCountingOptions { AcgtOnly = true });
        var tnf = new float[MetaBatTnfSize];
        for (int i = 0; i < MetaBatTnfSize; i++)
        {
            string word = MetaBatTetranucleotides[i];
            string reverse = DnaSequence.GetReverseComplementString(word);
            int count = counts.GetValueOrDefault(word, 0);
            if (reverse != word) count += counts.GetValueOrDefault(reverse, 0);
            tnf[i] = count;
        }

        double norm = 0;
        for (int i = 0; i < tnf.Length; i++)
        {
            float square = tnf[i] * tnf[i];
            norm += square;
        }

        norm = Math.Sqrt(norm);
        for (int i = 0; i < tnf.Length; i++) tnf[i] = (float)(tnf[i] / norm);
        return tnf;
    }

    /// <summary>
    /// <c>cal_tnf_dist</c>: Euclidean TNF distance mapped to the probability that two contigs of these lengths
    /// come from different genomes, by MetaBAT's two empirically fitted logistic models.
    /// </summary>
    private static double MetaBatTnfDistance(float[] x, float[] y, double logSizeX, double logSizeY)
    {
        const double floorProb = 0.1;
        double floorPreProb = Math.Log((1.0 / floorProb) - 1.0);

        double d = 0;
        for (int i = 0; i < x.Length; i++)
        {
            float difference = x[i] - y[i];
            float square = difference * difference;
            d += square;
        }

        d = Math.Sqrt(d);

        double l11 = Math.Min(logSizeX, logSizeY), l21 = Math.Max(logSizeX, logSizeY);
        double l12 = l11 * l11, l13 = l12 * l11, l14 = l13 * l11, l15 = l14 * l11, l16 = l15 * l11, l17 = l16 * l11;
        double l22 = l21 * l21, l23 = l22 * l21, l24 = l23 * l21, l25 = l24 * l21, l26 = l25 * l21;

        double b = 46349.1624324381 + -76092.3748553155 * l11 + -639.918334183 * l21 + 53873.3933743949 * l12 + -156.6547554844 * l22 + -21263.6010657275 * l13
            + 64.7719132839 * l23 + 5003.2646455284 * l14 + -8.5014386744 * l24 + -700.5825500292 * l15 + 0.3968284526 * l25 + 54.037542743 * l16
            + -1.7713972342 * l17 + 474.0850141891 * l11 * l21 + -23.966597785 * l12 * l22 + 0.7800219061 * l13 * l23 + -0.0138723693 * l14 * l24
            + 0.0001027543 * l15 * l25;
        double c = -443565.465710869 + 718862.10804858 * l11 + 5114.1630934534 * l21 + -501588.206183097 * l12 + 784.4442123743 * l22 + 194712.394138513 * l13
            + -377.9645994741 * l23 + -45088.7863182741 * l14 + 50.5960513287 * l24 + 6220.3310639927 * l15 + -2.3670776453 * l25 + -473.269785487 * l16
            + 15.3213264134 * l17 + -3282.8510348085 * l11 * l21 + 164.0438603974 * l12 * l22 + -5.2778800755 * l13 * l23 + 0.0929379305 * l14 * l24
            + -0.0006826817 * l15 * l25;

        double preProb = -(b + c * d);
        double prob = preProb <= floorPreProb ? floorProb : 1.0 / (1 + Math.Exp(preProb));

        if (prob >= floorProb)
        {
            b = 6770.9351457442 + -5933.7589419767 * l11 + -2976.2879986855 * l21 + 3279.7524685865 * l12 + 1602.7544794819 * l22 + -967.2906583423 * l13
                + -462.0149190219 * l23 + 159.8317289682 * l14 + 74.4884405822 * l24 + -14.0267151808 * l15 + -6.3644917671 * l25 + 0.5108811613 * l16
                + 0.2252455343 * l26 + 0.965040193 * l12 * l22 + -0.0546309127 * l13 * l23 + 0.0012917084 * l14 * l24 + -1.14383e-05 * l15 * l25;
            c = 39406.5712626297 + -77863.1741143294 * l11 + 9586.8761567725 * l21 + 55360.1701572325 * l12 + -5825.2491611377 * l22 + -21887.8400068324 * l13
                + 1751.6803621934 * l23 + 5158.3764225203 * l14 + -290.1765894829 * l24 + -724.0348081819 * l15 + 25.364646181 * l25 + 56.0522105105 * l16
                + -0.9172073892 * l26 + -1.8470088417 * l17 + 449.4660736502 * l11 * l21 + -24.4141920625 * l12 * l22 + 0.8465834103 * l13 * l23
                + -0.0158943762 * l14 * l24 + 0.0001235384 * l15 * l25;
            preProb = -(b + c * d);
            prob = preProb <= floorPreProb ? 1.0 / (1 + Math.Exp(preProb)) : floorProb;
        }

        return prob;
    }

    /// <summary><c>gen_tnf_graph_sample</c>: TNF cutoff (per mille) at which a fraction maxP of contigs has an edge.</summary>
    private static int MetaBatEstimateTnfCutoff(
        int n, Func<int, int, double> similarity, double coverage, bool full, GlibcRandom rand)
    {
        int sample = full ? n : Math.Min(n, 2500);
        var index = Enumerable.Range(0, n).ToArray();
        for (int i = 0, left = n; i < sample; i++, left--)
        {
            int r = i + rand.Next() % left;
            (index[i], index[r]) = (index[r], index[i]);
        }

        // best[x]: highest sampled similarity that would connect node x of the shuffled matrix (as row x with
        // j > x, or as column x of a row < x).
        var best = new double[sample];
        Array.Fill(best, double.NegativeInfinity);
        for (int i = 0; i < sample; i++)
        {
            for (int j = i + 1; j < n; j++)
            {
                double s = similarity(index[i], index[j]);
                if (s > best[i]) best[i] = s;
                if (j < sample && s > best[j]) best[j] = s;
            }
        }

        int p = 999, pp = 1000;
        double previousCoverage = 0;
        while (p > 700)
        {
            double cutoff = p / 1000.0;
            double cov = (double)best.Count(s => s >= cutoff) / sample;

            if (cov >= coverage)
            {
                if (cov - coverage > coverage - previousCoverage)
                    p = pp;
                break;
            }

            pp = p;
            previousCoverage = cov;
            if (p > 990) p -= rand.Next() % 3 + 1;
            else if (p > 900) p -= rand.Next() % 3 + 3;
            else p -= rand.Next() % 3 + 9;
        }

        return p;
    }

    /// <summary>Steps 1-4 of MetaBAT: cluster label of every long contig, or null when the TNF graph is empty.</summary>
    private static int[]? MetaBatPartition(
        int n, Func<int, int, double> similarity, float[][] abd, float[][] abdVar, int nSamples,
        MetaBat2Options options, double maxP, double minS, GlibcRandom rand)
    {
        // 1. TNF cutoff (per mille).
        double pTnf = options.PTnf;
        if (pTnf < 1.0)
        {
            if (n <= 25000)
            {
                pTnf = MetaBatEstimateTnfCutoff(n, similarity, maxP, true, rand);
            }
            else
            {
                for (int i = 0; i < 10; i++)
                {
                    pTnf += Math.Max(MetaBatEstimateTnfCutoff(n, similarity, maxP, false, rand), 700.0);
                    if (i == 1 && pTnf / 2 < 701)
                    {
                        pTnf = 700.0;
                        break;
                    }

                    if (i == 9)
                        pTnf /= 10.0;
                }
            }
        }
        else
        {
            pTnf *= 10;
        }

        // 2. TNF graph: up to maxEdges best neighbours per node; an edge is taken from its lower node.
        double cutoff = pTnf / 1000.0;
        bool HasDepth(int i) => abd[i].Any(m => m > 1);
        var from = new List<int>();
        var to = new List<int>();
        var tnfScore = new List<double>();
        var heap = new List<(int Node, double Score)>();
        Func<(int Node, double Score), (int Node, double Score), bool> greater = (a, b) => a.Score > b.Score;
        for (int i = 0; i < n; i++)
        {
            heap.Clear();
            for (int j = 0; j < n; j++)
            {
                if (i == j || (nSamples > 0 && !HasDepth(i) && !HasDepth(j)))
                    continue;
                double s = similarity(i, j);
                if (s > cutoff && (heap.Count < options.MaxEdges || s > heap[0].Score))
                {
                    if (heap.Count == options.MaxEdges)
                        LibStdCxx.PopHeap(heap, greater);
                    LibStdCxx.PushHeap(heap, (j, s), greater);
                }
            }

            while (heap.Count > 0)
            {
                var (node, score) = heap[0];
                if (i < node)
                {
                    from.Add(i);
                    to.Add(node);
                    tnfScore.Add(score);
                }

                LibStdCxx.PopHeap(heap, greater);
            }
        }

        int nEdges = tnfScore.Count;
        if (nEdges == 0)
            return null;

        // 3. Composite edge score.
        var score3 = nSamples > 0
            ? MetaBatCompositeScores(from, to, tnfScore, abd, abdVar, nSamples, options.MinCV)
            : tnfScore.ToArray();

        // 4. Add edges from the best one down, running label propagation each time another tenth of maxP of the
        //    nodes has been reached.
        var order = Enumerable.Range(0, nEdges).ToArray();
        LibStdCxx.Sort(order, (a, b) => score3[a] > score3[b]);

        var membership = Enumerable.Range(0, n).ToArray();
        var nodeOrder = new List<int>();
        var connected = new bool[n];
        var incidence = Enumerable.Range(0, n).Select(_ => new List<(int Other, double Score)>()).ToArray();
        int graphEdges = 0;
        int step = 1;
        bool exhausted = false;
        for (int i = 0; i < nEdges && !exhausted; i++)
        {
            int ii = to[order[i]], jj = from[order[i]];
            if (membership[ii] != membership[jj])
            {
                foreach (int node in new[] { ii, jj })
                {
                    if (!connected[node])
                    {
                        connected[node] = true;
                        nodeOrder.Add(node);
                    }
                }

                double s = score3[order[i]];
                if (s > minS)
                {
                    incidence[ii].Add((jj, s));
                    incidence[jj].Add((ii, s));
                    graphEdges++;
                }
                else
                {
                    exhausted = true; // every remaining edge is weaker
                }
            }

            if (graphEdges > 0 && ((double)nodeOrder.Count / n >= maxP / 10 * step || exhausted || i == nEdges - 1))
            {
                MetaBatLabelPropagation(incidence, membership, nodeOrder);
                if (++step > 10)
                    break;
            }
        }

        return membership;
    }

    /// <summary>
    /// Geometric combination of the abundance score (1 − mean abundance distance), the TNF score and (≥ 3
    /// samples) the depth correlation, the latter two first mapped onto the abundance-score distribution by rank.
    /// </summary>
    private static double[] MetaBatCompositeScores(
        List<int> from, List<int> to, List<double> tnfScore, float[][] abd, float[][] abdVar,
        int nSamples, double minCv)
    {
        int nEdges = tnfScore.Count;
        var abundance = new double[nEdges];
        var counted = new int[nEdges];
        for (int e = 0; e < nEdges; e++)
        {
            int r1 = to[e], r2 = from[e];
            for (int s = 0; s < nSamples; s++)
            {
                double m1 = abd[r1][s], m2 = abd[r2][s];
                if (m1 > minCv || m2 > minCv)
                {
                    abundance[e] += 1.0 - MetaBatAbundanceDistance(m1, abdVar[r1][s], m2, abdVar[r2][s]);
                    counted[e]++;
                }
            }

            abundance[e] /= counted[e];
        }

        var distribution = abundance.ToArray();
        Array.Sort(distribution);
        double Quantile(double rank) => distribution[(int)rank - 1];

        var tnfRank = RankValues(tnfScore.ToArray(), TieRank.Min);

        double[]? correlationRank = null;
        if (nSamples >= MetaBatMinSamplesForCorrelation)
        {
            var correlation = new double[nEdges];
            for (int e = 0; e < nEdges; e++)
                correlation[e] = MetaBatDepthCorrelation(abd[to[e]], abd[from[e]]);
            correlationRank = RankValues(correlation, TieRank.Max);
        }

        var score = new double[nEdges];
        for (int e = 0; e < nEdges; e++)
        {
            double tnf = Quantile(tnfRank[e]);
            double weight = 1.0 / (1 + counted[e]);
            double combined = Math.Pow(abundance[e], 1.0 - weight) * Math.Pow(tnf, weight);
            score[e] = correlationRank is null
                ? combined
                : Math.Pow(combined * Quantile(correlationRank[e]), 1.0 / 2.0);
        }

        return score;
    }

    /// <summary>
    /// <c>cal_abd_dist</c>: non-shared area of the normal distributions N(mean, max(variance, 1)) of two
    /// contigs' depths in one sample, clamped to [1e-6, 1 − 1e-6].
    /// </summary>
    private static double MetaBatAbundanceDistance(double m1, double var1, double m2, double var2)
    {
        double d = 0;
        m1 = Math.Max(m1, 1e-6);
        m2 = Math.Max(m2, 1e-6);
        if (m1 != m2)
        {
            double sd1 = Math.Sqrt(var1 < 1 ? 1 : var1), sd2 = Math.Sqrt(var2 < 1 ? 1 : var2);
            double v1 = sd1 * sd1, v2 = sd2 * sd2;
            double k1, k2;
            if (Math.Abs(v2 - v1) < 1e-4)
            {
                k1 = k2 = (m1 + m2) / 2;
            }
            else
            {
                double root = Math.Sqrt(v1 * v2 * ((m1 - m2) * (m1 - m2) - 2 * (v1 - v2) * Math.Log(Math.Sqrt(v2 / v1))));
                k1 = (root - m1 * v2 + m2 * v1) / (v1 - v2);
                k2 = (root + m1 * v2 - m2 * v1) / (v2 - v1);
            }

            if (k1 > k2)
                (k1, k2) = (k2, k1);

            var (p, q) = v1 > v2 ? ((m2, sd2), (m1, sd1)) : ((m1, sd1), (m2, sd2));
            static double Cdf((double Mean, double Sd) normal, double x)
                => 0.5 * StatisticsHelper.Erfc(-(x - normal.Mean) / (normal.Sd * Math.Sqrt(2.0)));

            d = k1 == k2
                ? Math.Abs(Cdf(p, k1) - Cdf(q, k1))
                : Math.Abs(Cdf(p, k2) - Cdf(p, k1) + Cdf(q, k1) - Cdf(q, k2));
        }

        return Math.Min(Math.Max(d, 1e-6), 1.0 - 1e-6);
    }

    /// <summary>
    /// <c>cal_abd_corr</c>: Pearson correlation by the reference's running-mean update. Its rounding decides the
    /// <c>≥</c> tests of recruitment (tied rank profiles), so it is not replaced by
    /// <see cref="StatisticsHelper.PearsonCorrelation"/>, which gives the same value up to rounding.
    /// </summary>
    private static double MetaBatDepthCorrelation(float[] x, float[] y)
    {
        double sumXX = 0, sumYY = 0, sumXY = 0, meanX = 0, meanY = 0;
        for (int i = 0; i < x.Length; i++)
        {
            double m1 = x[i], m2 = y[i];
            if (i == 0)
            {
                meanX = m1;
                meanY = m2;
                continue;
            }

            double ratio = i / (i + 1.0);
            double dx = m1 - meanX, dy = m2 - meanY;
            sumXX += dx * dx * ratio;
            sumYY += dy * dy * ratio;
            sumXY += dx * dy * ratio;
            meanX += dx / (i + 1.0);
            meanY += dy / (i + 1.0);
        }

        return sumXY / (Math.Sqrt(sumXX) * Math.Sqrt(sumYY));
    }

    private enum TieRank { Average, Min, Max }

    /// <summary>1-based ranks with the given tie rule (MetaBAT <c>ranker.h</c>).</summary>
    private static double[] RankValues(double[] values, TieRank ties)
    {
        var order = Enumerable.Range(0, values.Length).OrderBy(i => values[i]).ToArray();
        var ranks = new double[values.Length];
        for (int start = 0, end; start < values.Length; start = end)
        {
            end = start + 1;
            while (end < values.Length && values[order[start]] == values[order[end]])
                end++;
            double rank = ties switch
            {
                TieRank.Min => start + 1,
                TieRank.Max => end,
                _ => (start + 1 + end) / 2.0,
            };
            for (int k = start; k < end; k++)
                ranks[order[k]] = rank;
        }

        return ranks;
    }

    /// <summary>
    /// MetaBAT's label propagation: each node, in the given order, takes the neighbour label whose edges are most
    /// significant under Fisher's method (χ² CDF of −2 Σ ln(1 − score) with 2·count degrees of freedom, i.e.
    /// P(count, −Σ ln(1 − score))).
    /// </summary>
    private static void MetaBatLabelPropagation(
        List<(int Other, double Score)>[] incidence, int[] membership, List<int> nodeOrder)
    {
        var visited = new Dictionary<int, HashSet<int>>();
        var blacklist = new HashSet<int>();
        var labels = new LibStdCxx.UnorderedKeys();
        var sums = new Dictionary<int, (double LogSum, int Count)>();

        int leastLeft = int.MaxValue, attempt = 0;
        bool running = true;
        while (running)
        {
            running = false;
            int left = 0;
            foreach (int v in nodeOrder)
            {
                labels.Clear();
                sums.Clear();
                foreach (var (other, score) in incidence[v])
                {
                    int label = membership[other];
                    if (!sums.TryGetValue(label, out var sum))
                        labels.Add(label);
                    sums[label] = (sum.LogSum + Math.Log(1.0 - score), sum.Count + 1);
                }

                if (sums.Count == 0)
                    continue;

                // First maximum in the iteration order of the reference's std::unordered_map.
                int best = -1;
                double bestScore = 0;
                foreach (int label in labels)
                {
                    var (logSum, count) = sums[label];
                    double x = -logSum;
                    double significance = double.IsPositiveInfinity(x) ? 1.0 : StatisticsHelper.RegularizedGammaP(count, x);
                    if (best < 0 || bestScore < significance)
                    {
                        best = label;
                        bestScore = significance;
                    }
                }

                if (membership[v] == best || blacklist.Contains(v))
                    continue;

                membership[v] = best;
                if (!visited.TryGetValue(v, out var seen))
                    visited[v] = seen = new HashSet<int>();
                if (seen.Add(best))
                {
                    left++;
                    running = true;
                }
                else
                {
                    blacklist.Add(v); // cycling between labels
                }
            }

            if (left < leastLeft)
            {
                leastLeft = left;
                attempt = 0;
            }
            else if (++attempt >= 10)
            {
                break;
            }
        }
    }

    /// <summary>
    /// Dissolves bins below the minimum size and, with ≥ 3 samples, recruits their contigs and the short contigs
    /// into bins of ≥ 10 contigs by Spearman correlation of depth (unique best bin, within the reference's 10 % /
    /// 15 % limits). Short contigs have index ≥ <paramref name="large"/>.Count.
    /// </summary>
    private static void Recruit(
        Dictionary<int, List<int>> clusters, List<MetaBatContig> large, List<MetaBatContig> small,
        float[][] abd, bool meanOnly, int nSamples, MetaBat2Options options)
    {
        var leftovers = new List<int>();
        foreach (var (label, members) in clusters.ToList())
        {
            if (members.Sum(i => (long)large[i].Sequence.Length) < options.MinClusterSize)
            {
                leftovers.AddRange(members);
                clusters.Remove(label);
            }
        }

        if (options.NoAdd || nSamples < MetaBatMinSamplesForCorrelation || (leftovers.Count == 0 && small.Count == 0))
            return;

        static float[] Ranks(float[] row)
            => RankValues(Array.ConvertAll(row, v => (double)v), TieRank.Average).Select(r => (float)r).ToArray();

        int n = large.Count;
        var ranked = abd.Select(Ranks).ToArray();
        var smallRanked = small.Select(c => Ranks(ToSingle(c.MeanDepths))).ToArray();

        long binnedSize = clusters.Values.Sum(m => m.Sum(i => (long)large[i].Sequence.Length));

        var candidates = new List<(int Label, List<int> Members, double MeanCorrelation)>();
        foreach (var (label, members) in clusters)
        {
            int size = members.Count;
            if (size < MetaBatMinRecruitingClusterSize)
                continue;
            double sum = 0;
            for (int i = 0; i < size; i++)
                for (int j = i + 1; j < size; j++)
                    sum += MetaBatDepthCorrelation(ranked[members[i]], ranked[members[j]]);
            candidates.Add((label, members, sum / (size * (size - 1L) / 2)));
        }

        // The single bin whose members correlate with the profile at least as well as with each other; else -1.
        int BestCluster(float[] profile)
        {
            int best = -1;
            foreach (var (label, members, threshold) in candidates)
            {
                double sum = 0;
                int i = 0;
                for (; i < MetaBatMinRecruitingClusterSize; i++)
                    sum += MetaBatDepthCorrelation(ranked[members[i]], profile);
                if (sum / MetaBatMinRecruitingClusterSize < threshold)
                    continue;
                for (; i < members.Count; i++)
                    sum += MetaBatDepthCorrelation(ranked[members[i]], profile);
                if (sum / members.Count >= threshold)
                {
                    if (best > -1)
                        return -1;
                    best = label;
                }
            }

            return best;
        }

        var recruitedLarge = leftovers.Select(i => (Label: BestCluster(ranked[i]), Index: i))
            .Where(r => r.Label > -1).ToList();
        var recruitedSmall = smallRanked.Select((profile, s) => (Label: BestCluster(profile), Index: n + s))
            .Where(r => r.Label > -1).ToList();

        long added = recruitedLarge.Sum(r => (long)large[r.Index].Sequence.Length);
        if (added > 0 && (double)added / binnedSize < 0.10)
        {
            foreach (var (label, index) in recruitedLarge)
                clusters[label].Add(index);
        }

        added = recruitedSmall.Sum(r => (long)small[r.Index - n].Sequence.Length);
        long smallSize = small.Sum(c => (long)c.Sequence.Length);
        if (added > 0 && (double)added / smallSize < 0.15)
        {
            foreach (var (label, index) in recruitedSmall)
                clusters[label].Add(index);
        }
    }

    /// <summary>glibc <c>srand</c>/<c>rand</c> (TYPE_3 additive feedback), so a seed means what it means to MetaBAT.</summary>
    private sealed class GlibcRandom
    {
        private readonly uint[] _state = new uint[34];
        private int _position;

        public GlibcRandom(uint seed)
        {
            var r = new uint[344];
            int word = seed == 0 ? 1 : unchecked((int)seed);
            r[0] = (uint)word;
            for (int i = 1; i < 31; i++)
            {
                long next = 16807L * (word % 127773) - 2836L * (word / 127773);
                if (next < 0) next += 2147483647;
                word = (int)next;
                r[i] = (uint)word;
            }

            for (int i = 31; i < 34; i++) r[i] = r[i - 31];
            for (int i = 34; i < 344; i++) r[i] = unchecked(r[i - 31] + r[i - 3]);
            Array.Copy(r, 310, _state, 0, 34);
        }

        public int Next()
        {
            uint value = unchecked(_state[(_position + 3) % 34] + _state[(_position + 31) % 34]);
            _state[_position] = value;
            _position = (_position + 1) % 34;
            return (int)(value >> 1);
        }
    }

    /// <summary>
    /// The orderings of the GNU C++ library on which MetaBAT's results depend when scores tie: <c>std::sort</c>,
    /// <c>std::priority_queue</c> and the iteration order of <c>std::unordered_map</c> with integer keys.
    /// </summary>
    private static class LibStdCxx
    {
        public static void PushHeap<T>(List<T> heap, T value, Func<T, T, bool> less)
        {
            heap.Add(value);
            SiftUp(heap.Count - 1, 0, value, i => heap[i], (i, v) => heap[i] = v, less);
        }

        public static void PopHeap<T>(List<T> heap, Func<T, T, bool> less)
        {
            T value = heap[^1];
            heap.RemoveAt(heap.Count - 1);
            if (heap.Count > 0)
                AdjustHeap(0, heap.Count, value, i => heap[i], (i, v) => heap[i] = v, less);
        }

        private static void SiftUp<T>(int hole, int top, T value, Func<int, T> get, Action<int, T> set, Func<T, T, bool> less)
        {
            int parent = (hole - 1) / 2;
            while (hole > top && less(get(parent), value))
            {
                set(hole, get(parent));
                hole = parent;
                parent = (hole - 1) / 2;
            }

            set(hole, value);
        }

        private static void AdjustHeap<T>(int hole, int length, T value, Func<int, T> get, Action<int, T> set, Func<T, T, bool> less)
        {
            int top = hole, child = hole;
            while (child < (length - 1) / 2)
            {
                child = 2 * (child + 1);
                if (less(get(child), get(child - 1)))
                    child--;
                set(hole, get(child));
                hole = child;
            }

            if ((length & 1) == 0 && child == (length - 2) / 2)
            {
                child = 2 * (child + 1);
                set(hole, get(child - 1));
                hole = child - 1;
            }

            SiftUp(hole, top, value, get, set, less);
        }

        /// <summary><c>std::sort</c>: introsort (threshold 16) followed by insertion sort.</summary>
        public static void Sort(int[] a, Func<int, int, bool> less)
        {
            int n = a.Length;
            if (n < 2)
                return;
            IntroSort(a, 0, n, 2 * System.Numerics.BitOperations.Log2((uint)n), less);

            int guarded = Math.Min(n, 16);
            for (int i = 1; i < guarded; i++)
            {
                if (less(a[i], a[0]))
                {
                    int value = a[i];
                    Array.Copy(a, 0, a, 1, i);
                    a[0] = value;
                }
                else
                {
                    Insert(a, i, less);
                }
            }

            for (int i = guarded; i < n; i++)
                Insert(a, i, less);
        }

        private static void Insert(int[] a, int last, Func<int, int, bool> less)
        {
            int value = a[last];
            while (less(value, a[last - 1]))
            {
                a[last] = a[last - 1];
                last--;
            }

            a[last] = value;
        }

        private static void IntroSort(int[] a, int first, int last, int depth, Func<int, int, bool> less)
        {
            while (last - first > 16)
            {
                if (depth == 0)
                {
                    HeapSort(a, first, last - first, less);
                    return;
                }

                depth--;
                int mid = first + (last - first) / 2;
                MoveMedianToFirst(a, first, first + 1, mid, last - 1, less);

                int low = first + 1, high = last;
                while (true)
                {
                    while (less(a[low], a[first])) low++;
                    high--;
                    while (less(a[first], a[high])) high--;
                    if (low >= high)
                        break;
                    (a[low], a[high]) = (a[high], a[low]);
                    low++;
                }

                IntroSort(a, low, last, depth, less);
                last = low;
            }
        }

        private static void MoveMedianToFirst(int[] a, int result, int x, int y, int z, Func<int, int, bool> less)
        {
            // The median of a[x], a[y], a[z], with std::__move_median_to_first's comparison order.
            bool ascending = less(a[x], a[y]);
            int low = ascending ? x : y, high = ascending ? y : x;
            int median;
            if (less(a[high], a[z]))
                median = high;
            else if (less(a[low], a[z]))
                median = z;
            else
                median = low;
            (a[result], a[median]) = (a[median], a[result]);
        }

        private static void HeapSort(int[] a, int first, int length, Func<int, int, bool> less)
        {
            int Get(int i) => a[first + i];
            void Set(int i, int v) => a[first + i] = v;

            for (int parent = (length - 2) / 2; parent >= 0; parent--)
                AdjustHeap(parent, length, Get(parent), Get, Set, less);

            while (length > 1)
            {
                length--;
                int value = Get(length);
                Set(length, Get(0));
                AdjustHeap(0, length, value, Get, Set, less);
            }
        }

        /// <summary>Key iteration order of <c>std::unordered_map&lt;size_t, T&gt;</c> (identity hash, load factor 1).</summary>
        public sealed class UnorderedKeys : IEnumerable<int>
        {
            // Bucket counts the prime rehash policy passes through when elements are inserted one by one.
            private static readonly int[] BucketCounts =
            {
                13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061, 712697, 1447153,
            };

            private sealed class Node
            {
                public int Key;
                public Node? Next;
            }

            private readonly Node _head = new();
            private Node?[] _buckets = new Node?[1];
            private int _count, _growth, _nextResize;

            public void Clear()
            {
                _head.Next = null;
                _buckets = new Node?[1];
                _count = _growth = _nextResize = 0;
            }

            /// <summary>Inserts a key that is not yet present.</summary>
            public void Add(int key)
            {
                if (_count + 1 > _nextResize)
                    Rehash(BucketCounts[_growth++]);

                var node = new Node { Key = key };
                int bucket = key % _buckets.Length;
                if (_buckets[bucket] is { } previous)
                {
                    node.Next = previous.Next;
                    previous.Next = node;
                }
                else
                {
                    node.Next = _head.Next;
                    _head.Next = node;
                    if (node.Next is not null)
                        _buckets[node.Next.Key % _buckets.Length] = node;
                    _buckets[bucket] = _head;
                }

                _count++;
            }

            private void Rehash(int size)
            {
                var buckets = new Node?[size];
                var p = _head.Next;
                _head.Next = null;
                int firstBucket = 0;
                while (p is not null)
                {
                    var next = p.Next;
                    int bucket = p.Key % size;
                    if (buckets[bucket] is { } previous)
                    {
                        p.Next = previous.Next;
                        previous.Next = p;
                    }
                    else
                    {
                        p.Next = _head.Next;
                        _head.Next = p;
                        buckets[bucket] = _head;
                        if (p.Next is not null)
                            buckets[firstBucket] = p;
                        firstBucket = bucket;
                    }

                    p = next;
                }

                _buckets = buckets;
                _nextResize = size;
            }

            public IEnumerator<int> GetEnumerator()
            {
                for (var p = _head.Next; p is not null; p = p.Next)
                    yield return p.Key;
            }

            System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();
        }
    }

    #endregion
}
