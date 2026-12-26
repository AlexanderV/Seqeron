using System.Globalization;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

// MaxBin 2.2.7 (Wu, Simmons & Singer 2016, Bioinformatics 32:605): port of the pipeline of run_MaxBin.pl and _getmarker.pl (seed selection
// from single-copy marker genes, recursive re-binning, bin filtering and ordering) and of the core program src/ (EManager.cpp,
// Profiler.cpp, kmerMap.cpp, NormalDistribution.cpp, AbundanceLoader.cpp).
// MaxBin, Copyright (c) 2013, The Regents of the University of California, through Lawrence Berkeley National Laboratory (subject to
// receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved. BSD-3-Clause-LBNL.
public static partial class MetagenomicsAnalyzer
{
    /// <summary>A contig with its abundance (mean coverage) in every sample, as the <c>-abund</c> files of MaxBin give it.</summary>
    /// <param name="ContigId">Unique identifier without white space.</param>
    /// <param name="Sequence">Nucleotide sequence.</param>
    /// <param name="Abundance">Abundance per sample (finite, ≥ 0); the same number of samples for every contig.</param>
    public sealed record MaxBinContig(string ContigId, string Sequence, IReadOnlyList<double> Abundance);

    /// <summary>One domain line of the <c>hmmsearch --domtblout</c> table of the marker genes against the predicted proteins.</summary>
    /// <param name="GeneName">Target name, <c>&lt;contig&gt;_&lt;start&gt;_&lt;end&gt;_&lt;+|-&gt;</c> (the FragGeneScan protein names MaxBin parses).</param>
    /// <param name="MarkerName">Query (marker profile) name.</param>
    /// <param name="ModelLength">Query length <c>qlen</c>.</param>
    /// <param name="HmmFrom"><c>hmm from</c>.</param>
    /// <param name="HmmTo"><c>hmm to</c>.</param>
    public sealed record MaxBinMarkerHit(string GeneName, string MarkerName, int ModelLength, int HmmFrom, int HmmTo);

    /// <summary>Parameters of <see cref="BinContigsMaxBin"/>; defaults are those of <c>run_MaxBin.pl</c> 2.2.7.</summary>
    public sealed record MaxBinOptions
    {
        /// <summary><c>-min_contig_length</c>: shorter contigs are set aside.</summary>
        public int MinContigLength { get; init; } = 1000;

        /// <summary><c>-max_iteration</c> of the EM algorithm.</summary>
        public int MaxIterations { get; init; } = 50;

        /// <summary><c>-prob_threshold</c>: a contig is binned when its largest bin probability exceeds it (the code default is 0.5).</summary>
        public double ProbabilityThreshold { get; init; } = 0.5;

        /// <summary>Bins with fewer A/C/G/T bases go to the unbinned contigs (<c>$MIN_BIN_SIZE</c>).</summary>
        public int MinBinSize { get; init; } = 100000;

        /// <summary>Number of marker genes of the set (107, or 40 for <c>-markerset 40</c>); divisor of the marker completeness.</summary>
        public int MarkerCount { get; init; } = 107;
    }

    /// <summary>One MaxBin bin.</summary>
    /// <param name="Bin">The bin; <see cref="GenomeBin.Coverage"/> is the mean contig abundance over members and samples.</param>
    /// <param name="Abundance">Abundance of the bin per sample estimated by the EM algorithm (the values of the <c>.summary</c> file).</param>
    /// <param name="MarkerCompleteness">Fraction of the marker set found on the bin's contigs (0–1; the wrapper's completeness column).</param>
    /// <param name="GenomeSize">Number of A/C/G/T bases.</param>
    /// <param name="GcPercent">GC percentage of those bases.</param>
    public sealed record MaxBinBin(
        GenomeBin Bin, IReadOnlyList<double> Abundance, double MarkerCompleteness, long GenomeSize, double GcPercent);

    /// <summary>Result of <see cref="BinContigsMaxBin"/>.</summary>
    /// <param name="Bins">Bins ordered as MaxBin numbers them (decreasing abundance in the first sample), ids <c>bin.1</c>, <c>bin.2</c>, …</param>
    /// <param name="Unbinned">Contigs of the <c>.noclass</c> file.</param>
    /// <param name="TooShort">Contigs of the <c>.tooshort</c> file.</param>
    public sealed record MaxBinBinning(
        IReadOnlyList<MaxBinBin> Bins, IReadOnlyList<string> Unbinned, IReadOnlyList<string> TooShort);

    private const double MaxBinCoverageCutoff = 0.4;
    private const int MaxBinRecursionMax = 5;
    private const double MaxBinMinAbundance = 0.0001;
    private const double MaxBinVerySmall = 1e-20;
    private const int MaxBinStableCount = 5;

    private static readonly Regex MaxBinGeneName = new(
        @"([A-Za-z0-9._:;'""`=~!@#$%^&*(){}\[\]\\/?<>\-|]+)_[0-9]+_[0-9]+_[+\-]$",
        RegexOptions.CultureInvariant | RegexOptions.Compiled, TimeSpan.FromSeconds(5));

    private static readonly Dictionary<string, int> MaxBinKmerIndex = BuildMaxBinKmerIndex();

    /// <summary>
    /// Bins contigs as MaxBin 2.2.7 does: seed contigs are chosen from the single-copy marker-gene hits, an EM algorithm assigns every
    /// contig by the product of its tetranucleotide-distance and Poisson coverage probabilities, every bin whose median marker number
    /// exceeds 1 is binned again (at most 5 levels), small bins are dissolved and the rest ordered by abundance.
    /// </summary>
    /// <remarks>
    /// <para>MaxBin obtains <paramref name="markerHits"/> from two third-party programs: FragGeneScan (GPL; not ported) predicts proteins
    /// and <c>hmmsearch --cut_tc</c> searches the marker profiles. Supply their <c>--domtblout</c> lines
    /// (<see cref="ParseHmmsearchDomtblout"/>), or proteins of a gene caller through <see cref="FindMaxBinMarkerHits"/>; with another
    /// gene caller the hits, and therefore the seeds, can differ from MaxBin's.</para>
    /// <para>Where MaxBin's outcome depends on Perl hash order (two marker genes with the same count and model length, two contigs of the
    /// same length as fallback seeds) the first one in hit respectively input order is taken. MaxBin computes probabilities in 80-bit
    /// floating point; here they are doubles with a separate binary exponent, so only values equal to about 16 digits can be ordered
    /// differently. Contigs that MaxBin would drop from every output file (a re-binned bin whose run writes no result) are returned as
    /// unbinned.</para>
    /// </remarks>
    /// <param name="contigs">The contigs with their abundances.</param>
    /// <param name="markerHits">Marker-gene domain hits in table order.</param>
    /// <param name="options">Parameters; null = MaxBin defaults.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException">An argument, id, sequence or abundance list is null.</exception>
    /// <exception cref="ArgumentException">Duplicate or white-space ids, or contigs with different or zero numbers of samples.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An abundance or parameter is out of range.</exception>
    /// <exception cref="InvalidOperationException">The marker hits give no two seed contigs: the data cannot be binned (MaxBin stops).</exception>
    public static MaxBinBinning BinContigsMaxBin(
        IEnumerable<MaxBinContig> contigs,
        IEnumerable<MaxBinMarkerHit> markerHits,
        MaxBinOptions? options = null,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(markerHits);
        options ??= new MaxBinOptions();
        ValidateMaxBinOptions(options);
        var all = ValidateMaxBinContigs(contigs);
        var hits = markerHits.ToList();

        var tooShort = all.Where(c => c.Sequence.Length < options.MinContigLength).Select(c => c.ContigId).ToList();
        var kept = all.Where(c => c.Sequence.Length >= options.MinContigLength).ToList();
        if (kept.Count == 0)
            return new MaxBinBinning(Array.Empty<MaxBinBin>(), Array.Empty<string>(), tooShort);

        var profiles = new double[kept.Count][];
        var excluded = new bool[kept.Count];
        for (int i = 0; i < kept.Count; i++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            (profiles[i], excluded[i]) = MaxBinTetranucleotideProfile(kept[i].Sequence, cancellationToken);
        }

        var abundance = kept.Select(c => c.Abundance.Select(a => Math.Max(a, MaxBinMinAbundance)).ToArray()).ToArray();
        var data = new MaxBinData(kept, profiles, excluded, abundance, options);

        // The queue of run_MaxBin.pl: entry 0 is the whole data set, every core run appends its bins.
        var queue = new List<MaxBinNode> { new(Enumerable.Range(0, kept.Count).ToArray(), Array.Empty<double>(), 0) { Reclassified = true } };
        var unbinned = new List<int>();
        for (int current = 0; current < queue.Count; current++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var node = queue[current];
            bool root = current == 0;
            var seeds = SelectMaxBinSeeds(data, node.Members, hits, maxEffort: false);
            if (root)
            {
                seeds ??= SelectMaxBinSeeds(data, node.Members, hits, maxEffort: true);
                if (seeds is null)
                    throw new InvalidOperationException("Marker gene search reveals that the dataset cannot be binned (no marker gene on any contig).");
            }
            else if (node.Level - 1 >= MaxBinRecursionMax || seeds is null)
            {
                continue;
            }

            node.Reclassified = true;
            var run = RunMaxBinEm(data, node.Members, seeds, cancellationToken);
            if (run is null)
            {
                if (root)
                    throw new InvalidOperationException("The marker genes give fewer than two seed contigs: the dataset cannot be binned.");
                unbinned.AddRange(node.Members);
                continue;
            }

            unbinned.AddRange(run.Value.Unclassified);
            foreach (var (members, binAbundance) in run.Value.Bins)
                queue.Add(new MaxBinNode(members, binAbundance, node.Level + 1));
        }

        var final = new List<MaxBinNode>();
        foreach (var node in queue)
        {
            if (node.Reclassified)
                continue;
            if (MaxBinBaseCounts(data, node.Members).All < options.MinBinSize)
                unbinned.AddRange(node.Members);
            else
                final.Add(node);
        }

        // The wrapper sorts on the abundance printed with four decimals (stable for equal values).
        var ordered = final
            .OrderByDescending(n => double.Parse(n.Abundance[0].ToString("F4", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture))
            .ToList();
        return new MaxBinBinning(
            BuildMaxBinBins(data, ordered, hits),
            unbinned.Select(i => kept[i].ContigId).ToList(),
            tooShort);
    }

    /// <summary>
    /// Parses the domain lines of a <c>hmmsearch --domtblout</c> table (lines starting with <c>#</c> are comments) into the hits
    /// <see cref="BinContigsMaxBin"/> takes.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="domtblout"/> is null.</exception>
    /// <exception cref="FormatException">A line has fewer than 17 fields or a non-integer <c>qlen</c> / <c>hmm</c> coordinate.</exception>
    public static IReadOnlyList<MaxBinMarkerHit> ParseHmmsearchDomtblout(string domtblout)
    {
        ArgumentNullException.ThrowIfNull(domtblout);
        var hits = new List<MaxBinMarkerHit>();
        using var reader = new StringReader(domtblout);
        while (reader.ReadLine() is { } line)
        {
            if (line.Length == 0 || line[0] == '#')
                continue;
            var field = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (field.Length < 17
                || !int.TryParse(field[5], NumberStyles.Integer, CultureInfo.InvariantCulture, out int length) || length <= 0
                || !int.TryParse(field[15], NumberStyles.Integer, CultureInfo.InvariantCulture, out int from)
                || !int.TryParse(field[16], NumberStyles.Integer, CultureInfo.InvariantCulture, out int to))
                throw new FormatException($"Not a hmmsearch --domtblout line: '{line}'.");
            hits.Add(new MaxBinMarkerHit(field[0], field[3], length, from, to));
        }

        return hits;
    }

    /// <summary>
    /// The <c>hmmsearch</c> step of MaxBin with the library's HMMER port: every marker profile against the predicted proteins, with the
    /// profile's trusted cutoffs (<c>--cut_tc</c>, the 107-gene set) or an E-value (<c>-E 1e-3</c>, the 40-gene set).
    /// </summary>
    /// <param name="genes">Predicted proteins named <c>&lt;contig&gt;_&lt;start&gt;_&lt;end&gt;_&lt;+|-&gt;</c>.</param>
    /// <param name="markers">The marker profiles (MaxBin's <c>marker.hmm</c> or <c>bacar_marker.hmm</c>, read with <see cref="Plan7ProfileHmm.ParseAll"/>).</param>
    /// <param name="useTrustedCutoffs">true = <c>--cut_tc</c>; false = <c>-E 1e-3</c>.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <returns>The reported domains, profile by profile in the order of <paramref name="markers"/>.</returns>
    public static IReadOnlyList<MaxBinMarkerHit> FindMaxBinMarkerHits(
        IReadOnlyList<(string GeneName, string ProteinSequence)> genes,
        IEnumerable<Plan7ProfileHmm> markers,
        bool useTrustedCutoffs = true,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(markers);
        var searchOptions = useTrustedCutoffs
            ? new Plan7ProfileHmm.HmmSearchOptions(Cutoff: Plan7ProfileHmm.ModelCutoff.Trusted)
            : new Plan7ProfileHmm.HmmSearchOptions(E: 1e-3);
        var targets = genes.Select(g => (g.GeneName, g.ProteinSequence)).ToList();
        var hits = new List<MaxBinMarkerHit>();
        foreach (var marker in markers)
        {
            cancellationToken.ThrowIfCancellationRequested();
            foreach (var hit in marker.HmmSearch(targets, searchOptions).Hits)
            {
                hits.AddRange(hit.Domains.Where(d => d.Reported)
                    .Select(d => new MaxBinMarkerHit(hit.Name, marker.Name, marker.Length, d.Hit.HmmFrom, d.Hit.HmmTo)));
            }
        }

        return hits;
    }

    private sealed record MaxBinData(
        IReadOnlyList<MaxBinContig> Contigs, double[][] Profiles, bool[] Excluded, double[][] Abundance, MaxBinOptions Options);

    private sealed record MaxBinNode(int[] Members, double[] Abundance, int Level)
    {
        public bool Reclassified { get; set; }
    }

    private static void ValidateMaxBinOptions(MaxBinOptions options)
    {
        if (options.MinContigLength < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinContigLength, "MinContigLength must be ≥ 1.");
        if (options.MaxIterations < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxIterations, "MaxIterations must be ≥ 1.");
        if (!(options.ProbabilityThreshold >= 0 && options.ProbabilityThreshold < 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.ProbabilityThreshold, "ProbabilityThreshold must be in [0, 1).");
        if (options.MinBinSize < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinBinSize, "MinBinSize must be ≥ 0.");
        if (options.MarkerCount < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MarkerCount, "MarkerCount must be ≥ 1.");
    }

    private static List<MaxBinContig> ValidateMaxBinContigs(IEnumerable<MaxBinContig> contigs)
    {
        var all = contigs.ToList();
        var ids = new HashSet<string>(StringComparer.Ordinal);
        int samples = -1;
        foreach (var contig in all)
        {
            if (contig is null || contig.ContigId is null || contig.Sequence is null || contig.Abundance is null)
                throw new ArgumentNullException(nameof(contigs), "A contig, its id, sequence or abundance list is null.");
            if (contig.ContigId.Length == 0 || contig.ContigId.Any(char.IsWhiteSpace) || !ids.Add(contig.ContigId))
                throw new ArgumentException($"Contig ids must be unique and free of white space: '{contig.ContigId}'.", nameof(contigs));
            if (samples < 0)
                samples = contig.Abundance.Count;
            if (contig.Abundance.Count != samples || samples == 0)
                throw new ArgumentException($"Contig '{contig.ContigId}': every contig needs the same, non-zero number of abundances.", nameof(contigs));
            foreach (double a in contig.Abundance)
                ThrowIfInvalidDepth(a, contig.ContigId);
        }

        return all;
    }

    // kmerMap(4, symmetric): nucleotides numbered A=0, T=1, C=2, G=3; a tetranucleotide and its reverse complement share the entry,
    // entries numbered in the order of the smaller code (136 entries).
    private static Dictionary<string, int> BuildMaxBinKmerIndex()
    {
        const string bases = "ATCG";
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        int entries = 0;
        var kmer = new char[4];
        for (int code = 0; code < 256; code++)
        {
            for (int j = 3, rest = code; j >= 0; j--, rest /= 4)
                kmer[j] = bases[rest % 4];
            string forward = new(kmer);
            if (index.ContainsKey(forward))
                continue;
            index[forward] = entries;
            index[DnaSequence.GetReverseComplementString(forward)] = entries;
            entries++;
        }

        return index;
    }

    private static (double[] Profile, bool AllN) MaxBinTetranucleotideProfile(string sequence, CancellationToken cancellationToken)
    {
        var profile = new double[136];
        long total = 0;
        foreach (var (kmer, count) in KmerAnalyzer.CountKmers(
            sequence, 4, new KmerCountingOptions { Canonical = true }, cancellationToken))
        {
            profile[MaxBinKmerIndex[kmer]] += count;
            total += count;
        }

        if (total > 0)
        {
            for (int i = 0; i < profile.Length; i++)
                profile[i] /= total;
        }

        // Profiler: a sequence whose every window starts with N is left out of the EM algorithm.
        int windows = sequence.Length - 3;
        bool allN = windows > 0 && sequence.AsSpan(0, windows).IndexOfAnyExcept('N', 'n') < 0;
        return (profile, allN);
    }

    // gethmmmarker of _getmarker.pl: per marker gene the distinct contigs with a hit covering ≥ 40 % of the model; the marker whose
    // contig number is the median (of equals the shortest model) gives the seeds. null = "-1" (cannot seed).
    private static List<int>? SelectMaxBinSeeds(
        MaxBinData data, int[] members, IReadOnlyList<MaxBinMarkerHit> hits, bool maxEffort)
    {
        var byName = members.ToDictionary(i => data.Contigs[i].ContigId, i => i, StringComparer.Ordinal);
        var counts = new List<int>();                                   // @queryseqnum: one entry per flushed block
        var entries = new Dictionary<string, (int Block, int ModelLength, List<int> Seeds)>(StringComparer.Ordinal);
        var order = new List<string>();
        var blocks = new List<List<int>>();
        string current = "";
        int modelLength = 0;
        var seen = new HashSet<int>();
        var block = new List<int>();

        void Flush()
        {
            if (block.Count == 0)
                return;
            if (!entries.ContainsKey(current))
                order.Add(current);
            entries[current] = (blocks.Count, modelLength, block);
            blocks.Add(block);
            counts.Add(block.Count);
        }

        foreach (var hit in hits)
        {
            var match = MaxBinGeneName.Match(hit.GeneName);
            if (!match.Success || !byName.TryGetValue(match.Groups[1].Value, out int contig))
                continue;
            string marker = MaxBinMarkerAlias(hit.MarkerName);
            if (current != marker)
            {
                Flush();
                current = marker;
                modelLength = hit.ModelLength;
                block = new List<int>();
                seen = new HashSet<int>();
            }

            if ((double)(hit.HmmTo - hit.HmmFrom) / hit.ModelLength >= MaxBinCoverageCutoff && seen.Add(contig))
                block.Add(contig);
        }

        Flush();
        if (entries.Count == 0)
            return null;

        int median;
        if (maxEffort)
        {
            var descending = counts.OrderByDescending(c => c).ToList();
            int middle = counts.Count / 2;
            median = descending[middle];
            if (median == 1)
            {
                for (int j = middle; j >= 0; j--)
                {
                    if (descending[j] > median)
                    {
                        median = descending[j];
                        break;
                    }
                }
            }
        }
        else
        {
            median = counts.OrderBy(c => c).ElementAt(counts.Count / 2);
        }

        if (median <= 1 && !maxEffort)
            return null;

        int shortest = 999999;
        string chosen = median <= 1 ? current : "";
        foreach (string marker in order)
        {
            var entry = entries[marker];
            if (entry.Seeds.Count == median && shortest > entry.ModelLength)
            {
                shortest = entry.ModelLength;
                chosen = marker;
            }
        }

        var chosenSeeds = entries.TryGetValue(chosen, out var found) ? found.Seeds : blocks[0];
        if (median > 1)
            return chosenSeeds;

        // Only single-contig markers: that contig and the longest (or second longest) contig of the set.
        var longest = members.OrderByDescending(i => data.Contigs[i].Sequence.Length).Take(2).ToList();
        var seeds = new List<int> { chosenSeeds[0] };
        if (longest[0] != chosenSeeds[0])
            seeds.Add(longest[0]);
        else if (longest.Count > 1)
            seeds.Add(longest[1]);
        return seeds;
    }

    private static string MaxBinMarkerAlias(string marker) => marker switch
    {
        "TIGR00388" => "TIGR00389",
        "TIGR00471" => "TIGR00472",
        "TIGR00408" => "TIGR00409",
        "TIGR02386" => "TIGR02387",
        _ => marker,
    };

    // A positive value beyond the range of double (the 80-bit long double of MaxBin): Mantissa × 2^Exponent.
    private readonly record struct MaxBinProbability(double Mantissa, int Exponent)
    {
        public static MaxBinProbability Of(double value)
        {
            if (!double.IsFinite(value) || value == 0)
                return new MaxBinProbability(value, 0);
            int exponent = Math.ILogB(value);
            return new MaxBinProbability(Math.ScaleB(value, -exponent), exponent);
        }

        public MaxBinProbability Times(double factor)
        {
            var product = Of(Mantissa * factor);
            return product with { Exponent = product.Mantissa == 0 ? 0 : product.Exponent + Exponent };
        }

        public double ScaledBy(int exponent) => Math.ScaleB(Mantissa, Exponent - exponent);
    }

    // EManager::run / run_EM / classify for one contig set. null = fewer than two seeds (no output files).
    private static (List<(int[] Members, double[] Abundance)> Bins, List<int> Unclassified)? RunMaxBinEm(
        MaxBinData data, int[] members, IReadOnlyList<int> seedContigs, CancellationToken cancellationToken)
    {
        if (seedContigs.Count <= 1)
            return null;

        var seedSet = seedContigs.ToHashSet();
        var seedOrder = members.Where(seedSet.Contains).ToArray();     // seeds are numbered in contig order
        int k = seedOrder.Length, n = members.Length, samples = data.Abundance[0].Length;
        var estimated = members.Where(i => !data.Excluded[i]).ToArray();
        var seedProfile = seedOrder.Select(i => (double[])data.Profiles[i].Clone()).ToArray();
        var seedAbundance = seedOrder.Select(i => (double[])data.Abundance[i].Clone()).ToArray();

        var probability = new MaxBinProbability[data.Contigs.Count][];
        var assigned = new int[data.Contigs.Count];                     // seq_bin starts at 0
        var distance = new double[k];
        var abundanceProbability = new double[k];
        int stable = 0;

        for (int iteration = 0; iteration < data.Options.MaxIterations && stable < MaxBinStableCount; iteration++)
        {
            int changed = 0;
            foreach (int i in estimated)
            {
                cancellationToken.ThrowIfCancellationRequested();
                double sum = 0;
                for (int j = 0; j < k; j++)
                {
                    distance[j] = MaxBinDistanceProbability(MaxBinEuclidean(data.Profiles[i], seedProfile[j]));
                    if (distance[j] < MaxBinVerySmall)
                        distance[j] = MaxBinVerySmall;
                    sum += distance[j];
                }

                var product = new MaxBinProbability[k];
                for (int j = 0; j < k; j++)
                    product[j] = MaxBinProbability.Of(distance[j] / sum);

                for (int s = 0; s < samples; s++)
                {
                    double total = 0;
                    for (int j = 0; j < k; j++)
                    {
                        abundanceProbability[j] = MaxBinPoisson(data.Abundance[i][s], seedAbundance[j][s]);
                        if (abundanceProbability[j] < MaxBinVerySmall)
                            abundanceProbability[j] = MaxBinVerySmall;
                        total += abundanceProbability[j];
                    }

                    for (int j = 0; j < k; j++)
                        product[j] = product[j].Times(abundanceProbability[j] / total);
                }

                int best = NormalizeMaxBinRow(product);
                probability[i] = product;
                if (assigned[i] != best)
                {
                    changed++;
                    assigned[i] = best;
                }
            }

            stable = changed == 0 ? stable + 1 : 0;
            for (int j = 0; j < k; j++)
                MaximizeMaxBinSeed(data, estimated, probability, j, seedProfile[j], seedAbundance[j]);
        }

        // classify
        var bins = new List<int>[k];
        for (int j = 0; j < k; j++)
            bins[j] = new List<int>();
        var unclassified = new List<int>();
        for (int m = 0; m < n; m++)
        {
            int i = members[m];
            int bin = -1;
            double max = 0;
            if (probability[i] is { } row)
            {
                for (int j = 0; j < k; j++)
                {
                    double p = row[j].ScaledBy(0);
                    if (p > max)
                    {
                        max = p;
                        bin = j;
                    }
                }
            }

            if (max <= data.Options.ProbabilityThreshold)
                unclassified.Add(i);
            else
                bins[bin].Add(i);
        }

        var result = new List<(int[] Members, double[] Abundance)>();
        for (int j = 0; j < k; j++)
        {
            if (bins[j].Count > 0)
                result.Add((bins[j].ToArray(), seedAbundance[j]));
        }

        return (result, unclassified);
    }

    // Divides the row by its sum and returns the first index of the largest probability (-1: none above 0).
    private static int NormalizeMaxBinRow(MaxBinProbability[] row)
    {
        int top = int.MinValue;
        foreach (var p in row)
        {
            if (p.Mantissa > 0)
                top = Math.Max(top, p.Exponent);
        }

        if (top == int.MinValue)
            top = 0;
        double sum = 0;
        foreach (var p in row)
            sum += p.ScaledBy(top);

        int best = -1;
        var max = new MaxBinProbability(0, 0);
        for (int j = 0; j < row.Length; j++)
        {
            var quotient = MaxBinProbability.Of(row[j].Mantissa / sum);
            row[j] = quotient with { Exponent = quotient.Mantissa > 0 ? quotient.Exponent + row[j].Exponent - top : 0 };
            var p = row[j];
            if (p.Mantissa > 0 && (best < 0 || p.Exponent > max.Exponent || (p.Exponent == max.Exponent && p.Mantissa > max.Mantissa)))
            {
                max = p;
                best = j;
            }
        }

        return best;
    }

    // threadfunc_M: length × probability weighted means of abundances and tetranucleotide profiles. Both are ratios, so the weights
    // are scaled by the largest binary exponent of the column.
    private static void MaximizeMaxBinSeed(
        MaxBinData data, int[] estimated, MaxBinProbability[][] probability, int seed, double[] profile, double[] abundance)
    {
        int top = int.MinValue;
        foreach (int i in estimated)
        {
            if (probability[i][seed].Mantissa > 0)
                top = Math.Max(top, probability[i][seed].Exponent);
        }

        if (top == int.MinValue)
            top = 0;
        Array.Clear(profile);
        Array.Clear(abundance);
        double total = 0;
        foreach (int i in estimated)
        {
            var p = probability[i][seed];
            if (double.IsNaN(p.Mantissa))
                continue;
            double length = data.Contigs[i].Sequence.Length;
            double weight = length * p.ScaledBy(top);
            for (int s = 0; s < abundance.Length; s++)
                abundance[s] += data.Abundance[i][s] * weight;
            total += weight;
            var own = data.Profiles[i];
            for (int d = 0; d < profile.Length; d++)
                profile[d] += own[d] * weight;
        }

        for (int d = 0; d < profile.Length; d++)
            profile[d] = total == 0 ? 0 : profile[d] / total;
        for (int s = 0; s < abundance.Length; s++)
            abundance[s] /= total;
    }

    private static double MaxBinEuclidean(double[] a, double[] b)
    {
        double sum = 0;
        for (int i = 0; i < a.Length; i++)
        {
            double d = a[i] - b[i];
            sum += d * d;
        }

        return Math.Sqrt(sum);
    }

    // P(intra) / (P(intra) + P(inter)) of the two normal distributions of tetranucleotide distances fixed in estimate_normaldistr.
    private static double MaxBinDistanceProbability(double distance)
    {
        const double pi = 3.1415926;                                    // NormalDistribution.cpp
        static double Density(double x, double mean, double sd) =>
            (1 / (sd * Math.Sqrt(2 * pi))) * Math.Exp(-0.5 * Math.Pow((x - mean) / sd, 2));

        double intra = Density(distance, 0, 0.01037897 / 2);
        double inter = Density(distance, 0.0676654, 0.03419337);
        return intra / (inter + intra);
    }

    // get_prob_abund: Poisson probability of the (continuous) abundance.
    private static double MaxBinPoisson(double abundance, double lambda) =>
        lambda == 0 || abundance == 0
            ? 0
            : Math.Exp((abundance * Math.Log(lambda)) - StatisticsHelper.LogGamma(abundance + 1.0) - lambda);

    private static (long All, long Gc) MaxBinBaseCounts(MaxBinData data, IReadOnlyList<int> members)
    {
        long all = 0, gc = 0;
        foreach (int i in members)
        {
            foreach (char c in data.Contigs[i].Sequence)
            {
                switch (c)
                {
                    case 'C' or 'G' or 'c' or 'g':
                        gc++;
                        all++;
                        break;
                    case 'A' or 'T' or 'a' or 't':
                        all++;
                        break;
                }
            }
        }

        return (all, gc);
    }

    // getBinInfo and countmarker (the completeness column of the .summary file).
    private static List<MaxBinBin> BuildMaxBinBins(MaxBinData data, List<MaxBinNode> nodes, IReadOnlyList<MaxBinMarkerHit> hits)
    {
        var binOf = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int b = 0; b < nodes.Count; b++)
        {
            foreach (int i in nodes[b].Members)
                binOf[data.Contigs[i].ContigId] = b;
        }

        var found = nodes.Select(_ => new HashSet<string>(StringComparer.Ordinal)).ToList();
        foreach (var hit in hits)
        {
            var match = MaxBinGeneName.Match(hit.GeneName);
            if (match.Success && binOf.TryGetValue(match.Groups[1].Value, out int b)
                && (double)(hit.HmmTo - hit.HmmFrom) / hit.ModelLength >= MaxBinCoverageCutoff)
                found[b].Add(MaxBinMarkerAlias(hit.MarkerName));
        }

        return nodes.Select((node, b) =>
        {
            var members = node.Members
                .Select(i => (data.Contigs[i].ContigId, data.Contigs[i].Sequence, data.Contigs[i].Abundance.Average()))
                .ToList();
            var (all, gc) = MaxBinBaseCounts(data, node.Members);
            return new MaxBinBin(
                CreateGenomeBin(b + 1, members),
                node.Abundance.ToList(),
                (double)found[b].Count / data.Options.MarkerCount,
                all,
                all == 0 ? 0 : (double)gc / all * 100);
        }).ToList();
    }
}
