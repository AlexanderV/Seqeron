using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Analysis.Tools;

/// <summary>
/// MCP tools wrapping <c>Seqeron.Genomics.Analysis</c>.
/// </summary>
[McpServerToolType]
public partial class AnalysisTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private AnalysisTools() { }

    private static DnaSequence RequireDna(string sequence, string paramName)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", paramName);
        if (!DnaSequence.TryCreate(sequence, out var dna) || dna is null)
            throw new ArgumentException("Invalid DNA sequence", paramName);
        return dna;
    }

    #region KmerAnalyzer

    [McpServerTool(Name = "count_kmers", Title = "k-mers — Count All", ReadOnly = true)]
    [Description("Counts every k-mer (substring of length k) occurrence in a sequence. Returns k-mer → count. Optional Jellyfish modes: acgtOnly skips windows containing a non-ACGT symbol; canonical keys each k-mer by min(k-mer, reverse complement) (jellyfish count -C, implies acgtOnly).")]
    public static KmerCountsResult CountKmers(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length (>0).")] int k,
        [Description("Canonical counting (jellyfish count -C): key = lexicographically smaller of the k-mer and its reverse complement; implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip every window containing a symbol other than A/C/G/T (case-insensitive), as Jellyfish does. Default false (all symbols counted literally).")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        var counts = KmerAnalyzer.CountKmers(sequence, k, new KmerCountingOptions(canonical, acgtOnly));
        return new KmerCountsResult(counts);
    }

    [McpServerTool(Name = "kmer_spectrum", Title = "k-mers — Spectrum", ReadOnly = true)]
    [Description("Frequency-of-frequencies: for each occurrence count, how many distinct k-mers reach that count. Optional Jellyfish modes (canonical = count -C, acgtOnly) and jellyfish histo options (low/high/increment/full) that add a binned 'histogram' (counts above high pooled in the last bin).")]
    public static KmerSpectrumResult KmerSpectrum(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Canonical counting (jellyfish count -C); implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip windows containing a non-ACGT symbol (Jellyfish convention). Default false.")] bool acgtOnly = false,
        [Description("jellyfish histo -l/--low (default 1). Setting any histo option fills 'histogram'.")] long? low = null,
        [Description("jellyfish histo -h/--high (default 10000); counts above it go to the last (cap) bin.")] long? high = null,
        [Description("jellyfish histo -i/--increment, bucket width (default 1).")] long? increment = null,
        [Description("jellyfish histo -f/--full: also list empty bins. Default false.")] bool full = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        var options = new KmerCountingOptions(canonical, acgtOnly);
        var spectrum = KmerAnalyzer.GetKmerSpectrum(sequence, k, options);
        if (low is null && high is null && increment is null && !full)
            return new KmerSpectrumResult(spectrum);

        IReadOnlyList<KmerHistogramBin> rows;
        try
        {
            rows = KmerAnalyzer.GetKmerHistogram(
                sequence, k, options,
                low ?? KmerAnalyzer.JellyfishHistoDefaultLow,
                high ?? KmerAnalyzer.JellyfishHistoDefaultHigh,
                increment ?? 1,
                full);
        }
        catch (ArgumentOutOfRangeException ex)
        {
            throw new ArgumentException(ex.Message, ex.ParamName, ex);
        }

        return new KmerSpectrumResult(spectrum, rows.Select(r => new KmerHistogramRow(r.Bin, r.Frequency)).ToArray());
    }

    [McpServerTool(Name = "most_frequent_kmers", Title = "k-mers — Most Frequent", ReadOnly = true)]
    [Description("Returns all k-mers tied for the maximum occurrence count. Optional Jellyfish modes: canonical pools each k-mer with its reverse complement under min(k-mer, reverse complement) (top of jellyfish count -C + dump; implies acgtOnly); acgtOnly skips windows containing a non-ACGT symbol.")]
    public static KmerListResult MostFrequentKmers(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Canonical counting (jellyfish count -C): a k-mer and its reverse complement are one entry keyed by the lexicographically smaller; implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip every window containing a symbol other than A/C/G/T (case-insensitive), as Jellyfish/kPAL do. Default false.")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        var kmers = KmerAnalyzer.FindMostFrequentKmers(sequence, k, new KmerCountingOptions(canonical, acgtOnly)).ToArray();
        return new KmerListResult(kmers);
    }

    [McpServerTool(Name = "kmer_frequencies", Title = "k-mers — Normalized Frequencies", ReadOnly = true)]
    [Description("Normalized k-mer counts (each value in [0,1], summing to 1): count / number of counted windows. Optional modes: acgtOnly (kPAL / Jellyfish profile: windows containing a non-ACGT symbol are skipped) and canonical (jellyfish count -C counts, implies acgtOnly).")]
    public static KmerFrequenciesResult KmerFrequencies(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Canonical k-mers min(k-mer, reverse complement) (jellyfish count -C); implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip every window containing a symbol other than A/C/G/T (case-insensitive), as kPAL/Jellyfish do. Default false.")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        var freq = KmerAnalyzer.GetKmerFrequencies(sequence, k, new KmerCountingOptions(canonical, acgtOnly));
        return new KmerFrequenciesResult(freq);
    }

    [McpServerTool(Name = "kmer_distance", Title = "k-mers — Euclidean Distance", ReadOnly = true)]
    [Description("Euclidean distance between k-mer frequency vectors of two sequences. 0 means identical k-mer composition. Optional metric: euclidean (default, frequencies), squared_euclidean_counts (Blaisdell d_E), manhattan, chebyshev, canberra (frequencies), cosine, d2 (count inner product, a similarity), d2star / d2shepherd (background-adjusted d2* / d2S dissimilarities in [0,1], Reinert et al. 2009 / Song et al. 2014; Markov background of order markovOrder fitted to each sequence; k <= 12; bothStrands = CAFE -R), jensen_shannon (JS divergence, base 2, frequencies), euclidean_counts, ev (spaced -d EV evolutionary distance, Morgenstern et al. 2015, with the contiguous pattern 1^k; bothStrands = spaced's reverse-complement mode).")]
    public static KmerDistanceResult KmerDistance(
        [Description("First sequence.")] string seq1,
        [Description("Second sequence.")] string seq2,
        [Description("k-mer length.")] int k,
        [Description("Metric: euclidean (default), squared_euclidean_counts, manhattan, chebyshev, canberra, cosine, d2, d2star, d2shepherd (alias d2s), jensen_shannon (alias js), euclidean_counts, ev (alias evolutionary).")] string metric = "euclidean",
        [Description("Background Markov order r (0 <= r < k) for d2star/d2shepherd, or -1 to choose each sequence's order by BIC; default 0 (i.i.d. letters). Must be 0 for the other metrics.")] int markovOrder = 0,
        [Description("d2star/d2shepherd: CAFE -R both-strand mode (count of w + count of its reverse complement, background probability averaged over w and its reverse complement); ev: spaced's reverse-complement mode (seq1 on both strands). Default false.")] bool bothStrands = false)
    {
        if (string.IsNullOrEmpty(seq1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq1));
        if (string.IsNullOrEmpty(seq2))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq2));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        return new KmerDistanceResult(KmerAnalyzer.KmerDistance(seq1, seq2, k, KmerAnalyzer.ParseDistanceMetric(metric), markovOrder, bothStrands));
    }

    [McpServerTool(Name = "kmer_d2_statistics", Title = "k-mers — D2* / D2S Statistics", ReadOnly = true)]
    [Description("Background-adjusted word-match statistics of two DNA sequences: raw D2* and D2S (Reinert et al. 2009), their dissimilarities d2* and d2S in [0,1] (Song et al. 2014; CAFE D2star/D2shepp), the Markov orders used for each sequence, and each sequence's BIC for orders 0..min(k-1, 10) (Schwarz 1978; the criterion of markovOrder = -1). ACGT windows only, case-insensitive; k <= 12. Optional bothStrands = CAFE -R.")]
    public static KmerD2StatisticsResult KmerD2Statistics(
        [Description("First DNA sequence.")] string seq1,
        [Description("Second DNA sequence.")] string seq2,
        [Description("Word length k (1..12).")] int k,
        [Description("Background Markov order r (0 <= r < k), or -1 to choose each sequence's order by BIC. Default 0.")] int markovOrder = 0,
        [Description("CAFE -R both-strand mode (count of w + count of its reverse complement; background averaged over both). Default false.")] bool bothStrands = false)
    {
        if (string.IsNullOrEmpty(seq1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq1));
        if (string.IsNullOrEmpty(seq2))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq2));

        var stats = KmerAnalyzer.BackgroundAdjustedD2(seq1, seq2, k, markovOrder, bothStrands);
        int maxOrder = KmerAnalyzer.AutoMarkovOrderLimit(k);
        double[] Bic(string s) => KmerAnalyzer.MarkovOrderBics(s, maxOrder);
        return new KmerD2StatisticsResult(
            stats.D2Star, stats.D2Shepherd, stats.D2StarDistance, stats.D2ShepherdDistance,
            stats.MarkovOrder1, stats.MarkovOrder2, Bic(seq1), Bic(seq2));
    }

    [McpServerTool(Name = "spaced_word_distance", Title = "k-mers — Spaced-Word Distance", ReadOnly = true)]
    [Description("Multiple-pattern spaced-word distance (Leimeister et al. 2014): for each binary pattern (e.g. 11011; '1' = match position, '0' = don't care; all patterns of equal weight) count the spaced words of both sequences, compute the word-vector distance, and average over the patterns. metric: euclidean (default, relative frequencies, as the paper), jensen_shannon (JS divergence base 2, = spaced -d JS), euclidean_counts (= spaced -d EU), or manhattan / chebyshev / canberra / cosine / squared_euclidean_counts / d2; or ev (= spaced -d EV, the evolutionary distance of Morgenstern et al. 2015 from spaced-word match counts, Jukes-Cantor corrected; 1.2 when undefined; patterns must have equal length; always read as spaced does). Single strand by default (spaced -r). acgtOnly = the spaced program's reader and word rule: non-letter characters (gaps, '*', digits) are deleted, words with a non-ACGT symbol at a match position are dropped (frequencies stay count / number of windows). bothStrands = spaced's default reverse-complement mode: seq1 (first FASTA record) is counted on both strands, seq2 on its forward strand only, so the value depends on the argument order.")]
    public static KmerDistanceResult SpacedWordDistance(
        [Description("First sequence (both strands when bothStrands is true).")] string seq1,
        [Description("Second sequence (forward strand).")] string seq2,
        [Description("Binary patterns over {0,1}, each starting and ending with 1, all with the same number of 1s, e.g. [\"11011\", \"10111\", \"11101\"].")] string[] patterns,
        [Description("Per-pattern metric: euclidean (default), jensen_shannon (alias js), euclidean_counts, squared_euclidean_counts, manhattan, chebyshev, canberra, cosine, d2; or ev (alias evolutionary) = spaced -d EV.")] string metric = "euclidean",
        [Description("The spaced program's reader and word rule: delete non-letter characters (gaps, '*', digits), drop spaced words with a symbol other than A/C/G/T at a match position. Default false (literal words; ev always uses the spaced rule).")] bool acgtOnly = false,
        [Description("spaced's default reverse-complement mode (spaced without -r): seq1 counted on both strands vs seq2 forward. Default false (= spaced -r).")] bool bothStrands = false)
    {
        RequireItems(patterns);
        if (string.IsNullOrEmpty(seq1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq1));
        if (string.IsNullOrEmpty(seq2))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq2));

        return new KmerDistanceResult(KmerAnalyzer.SpacedWordDistance(
            seq1, seq2, patterns, KmerAnalyzer.ParseDistanceMetric(metric), new KmerCountingOptions(AcgtOnly: acgtOnly), bothStrands));
    }

    [McpServerTool(Name = "kmer_jaccard", Title = "k-mers — Jaccard Similarity / Mash Distance / Containment", ReadOnly = true)]
    [Description("Exact k-mer Jaccard index |A∩B|/|A∪B| of the two distinct k-mer sets (fraction in [0,1]), the Mash distance -ln(2J/(1+J))/k and the exact containment indices |A∩B|/|A| and |A∩B|/|B| (sourmash compare --containment). Set canonical=true for Mash/sourmash k-mers (strand-collapsed, non-ACGT windows skipped). sketchSize > 0 estimates J from Mash bottom-s MinHash sketches (MurmurHash3, seed 42; = mash dist -s sketchSize) and adds sharedHashes/sketchDenominator (Mash x/s) and the Mash p-value. scaled = S in 1..4294967295 (exclusive with sketchSize; requires canonical=true, as sourmash DNA hashing is always canonical and skips non-ACGT k-mers) uses sourmash FracMinHash sketches (keep hashes <= 2^64/S; = sourmash MinHash(n=0, scaled=S)): jaccard, containments (sourmash contained_by, bias-corrected), maxContainment (max_containment), sharedHashes and the union size in sketchDenominator; trackAbundance=true adds angularSimilarity (sourmash track_abundance=True, angular_similarity) and weightedContainmentSeq1InSeq2/weightedContainmentSeq2InSeq1 (sourmash contained_by_weighted).")]
    public static KmerJaccardResult KmerJaccard(
        [Description("First sequence.")] string seq1,
        [Description("Second sequence.")] string seq2,
        [Description("k-mer length (1..32 when sketchSize > 0, as mash -k).")] int k,
        [Description("Canonical k-mers min(w, revcomp(w)) as Mash/sourmash/jellyfish -C (implies acgtOnly). With sketchSize > 0, false = mash -n.")] bool canonical = false,
        [Description("Skip k-mers containing a non-ACGT symbol (Mash -n / Jellyfish convention).")] bool acgtOnly = false,
        [Description("0 (default) = exact sets; > 0 = Mash MinHash sketch size s (Mash default 1000). Jaccard/mashDistance are then sketch estimates; containment stays exact.")] int sketchSize = 0,
        [Description("0 (default) = no FracMinHash; 1..4294967295 = sourmash scaled factor S (sourmash default 1000; 1 = all hashes, exact). Requires canonical=true (sourmash DNA k-mers are always canonical; non-ACGT k-mers skipped as sourmash force=True). Not combinable with sketchSize.")] long scaled = 0,
        [Description("With scaled > 0: track k-mer abundances (sourmash track_abundance=True) and return angularSimilarity (sourmash angular_similarity, 1 - 2*acos(cos)/pi of the abundance vectors) and the weighted containments (sourmash contained_by_weighted, abundance-weighted fraction of each sketch shared with the other). Default false.")] bool trackAbundance = false)
    {
        if (string.IsNullOrEmpty(seq1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq1));
        if (string.IsNullOrEmpty(seq2))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(seq2));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        if (sketchSize < 0)
            throw new ArgumentException("sketchSize must be >= 0", nameof(sketchSize));
        if (sketchSize > 0 && k > KmerAnalyzer.MaxMashKmerSize)
            throw new ArgumentException($"k must be <= {KmerAnalyzer.MaxMashKmerSize} when sketchSize > 0", nameof(k));
        if (scaled < 0 || scaled > KmerAnalyzer.MaxSourmashScaled)
            throw new ArgumentException($"scaled must be in 0..{KmerAnalyzer.MaxSourmashScaled}", nameof(scaled));
        if (scaled > 0 && sketchSize > 0)
            throw new ArgumentException("sketchSize and scaled are mutually exclusive (Mash bottom-s vs sourmash FracMinHash)", nameof(scaled));
        if (scaled > 0 && !canonical)
            throw new ArgumentException("scaled > 0 requires canonical=true (sourmash DNA FracMinHash hashes canonical k-mers only)", nameof(canonical));
        if (trackAbundance && scaled == 0)
            throw new ArgumentException("trackAbundance requires scaled > 0 (sourmash FracMinHash)", nameof(trackAbundance));

        if (scaled > 0)
        {
            var frac = KmerAnalyzer.CompareFracMinHashSketches(
                KmerAnalyzer.CreateFracMinHashSketch(seq1, k, scaled, trackAbundance: trackAbundance),
                KmerAnalyzer.CreateFracMinHashSketch(seq2, k, scaled, trackAbundance: trackAbundance));
            return new KmerJaccardResult(frac.Jaccard, KmerAnalyzer.MashDistanceFromJaccard(frac.Jaccard, k),
                frac.ContainmentAInB, frac.ContainmentBInA, frac.SharedHashes, frac.UnionHashes, MaxContainment: frac.MaxContainment,
                AngularSimilarity: frac.AngularSimilarity,
                WeightedContainmentSeq1InSeq2: frac.WeightedContainmentAInB,
                WeightedContainmentSeq2InSeq1: frac.WeightedContainmentBInA);
        }

        var options = new KmerCountingOptions(Canonical: canonical, AcgtOnly: acgtOnly || sketchSize > 0);
        double containment12 = KmerAnalyzer.ContainmentIndex(seq1, seq2, k, options);
        double containment21 = KmerAnalyzer.ContainmentIndex(seq2, seq1, k, options);
        if (sketchSize == 0)
        {
            return new KmerJaccardResult(
                KmerAnalyzer.JaccardSimilarity(seq1, seq2, k, options),
                KmerAnalyzer.MashDistance(seq1, seq2, k, options),
                containment12,
                containment21);
        }

        var cmp = KmerAnalyzer.CompareMinHashSketches(
            KmerAnalyzer.CreateMinHashSketch(seq1, k, sketchSize, canonical),
            KmerAnalyzer.CreateMinHashSketch(seq2, k, sketchSize, canonical));
        return new KmerJaccardResult(cmp.Jaccard, cmp.Distance, containment12, containment21,
            cmp.SharedHashes, cmp.Denominator, cmp.PValue);
    }

    [McpServerTool(Name = "unique_kmers", Title = "k-mers — Unique (Singletons)", ReadOnly = true)]
    [Description("k-mers that occur exactly once in the sequence (Jellyfish \"Unique\", count == 1; not the distinct k-mers), in lexicographic order. Optional canonical (jellyfish count -C + dump -L 1 -U 1) / acgtOnly modes.")]
    public static KmerListResult UniqueKmers(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Canonical k-mers min(k-mer, reverse complement) (jellyfish count -C); implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip windows containing a non-ACGT symbol (Jellyfish convention). Default false.")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        var kmers = KmerAnalyzer.FindUniqueKmers(sequence, k, new KmerCountingOptions(canonical, acgtOnly)).ToArray();
        return new KmerListResult(kmers);
    }

    [McpServerTool(Name = "kmers_with_min_count", Title = "k-mers — Min-Count Filter", ReadOnly = true)]
    [Description("k-mers occurring at least minCount (and, if given, at most maxCount) times — jellyfish dump -L/-U — sorted by count descending, ties by k-mer. Optional canonical (count -C) / acgtOnly modes.")]
    public static KmersWithMinCountResult KmersWithMinCount(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Minimum occurrence count (inclusive).")] int minCount,
        [Description("Optional maximum occurrence count (inclusive, >= 0); omit for no upper bound.")] int? maxCount = null,
        [Description("Canonical k-mers min(k-mer, reverse complement) (jellyfish count -C); implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip windows containing a non-ACGT symbol (Jellyfish convention). Default false.")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));

        if (maxCount < 0)
            throw new ArgumentException("maxCount must be non-negative", nameof(maxCount));

        var items = KmerAnalyzer.FindKmersWithMinCount(
                sequence, k, minCount, maxCount ?? int.MaxValue, new KmerCountingOptions(canonical, acgtOnly))
            .Select(t => new KmerCountItem(t.Kmer, t.Count))
            .ToArray();
        return new KmersWithMinCountResult(items);
    }

    /// <summary>Maximum result size of <c>generate_all_kmers</c> (4^10: DNA k ≤ 10).</summary>
    public const long MaxGeneratedKmers = 1_048_576;

    [McpServerTool(Name = "generate_all_kmers", Title = "k-mers — Enumerate Alphabet Space", ReadOnly = true)]
    [Description("Enumerate the entire k-mer space for an alphabet (default \"ACGT\"). Result size = alphabet.Length^k, at most 1,048,576 (4^10) k-mers.")]
    public static KmerListResult GenerateAllKmers(
        [Description("k-mer length (>0).")] int k,
        [Description("Alphabet (default \"ACGT\").")] string alphabet = "ACGT")
    {
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        if (string.IsNullOrEmpty(alphabet))
            throw new ArgumentException("Alphabet cannot be null or empty", nameof(alphabet));

        // |Σ|^k is materialised as one array: refuse it above the cap before enumerating (DNA k >= 16 would
        // exceed the maximum .NET array length and crash the server).
        long size = 1;
        for (int i = 0; i < k && size <= MaxGeneratedKmers; i++)
            size *= alphabet.Length;
        if (size > MaxGeneratedKmers)
            throw new ArgumentException(
                $"alphabet.Length^k = {alphabet.Length}^{k} exceeds the maximum of {MaxGeneratedKmers:N0} k-mers per call", nameof(k));

        var kmers = KmerAnalyzer.GenerateAllKmers(k, alphabet).ToArray();
        return new KmerListResult(kmers);
    }

    [McpServerTool(Name = "find_clumps", Title = "k-mers — Find Clumps", ReadOnly = true)]
    [Description("Finds k-mers that occur at least minOccurrences times within any sliding window of size windowSize. Bioinformatics Algorithms Ch. 1.")]
    public static KmerListResult FindClumps(
        [Description("Sequence to scan.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Sliding window size (>= k).")] int windowSize,
        [Description("Minimum occurrences within a window (>0).")] int minOccurrences)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        if (windowSize < k)
            throw new ArgumentException("Window size must be at least k", nameof(windowSize));
        if (minOccurrences <= 0)
            throw new ArgumentException("Minimum occurrences must be positive", nameof(minOccurrences));

        var kmers = KmerAnalyzer.FindClumps(sequence, k, windowSize, minOccurrences).ToArray();
        return new KmerListResult(kmers);
    }

    [McpServerTool(Name = "find_clump_windows", Title = "k-mers — Clump Windows", ReadOnly = true)]
    [Description("(L, t)-clump k-mers with the windows in which they form clumps: for each k-mer, the maximal runs of consecutive 0-based window starts i such that sequence[i..i+windowSize-1] holds at least minOccurrences occurrences (run [first, last] covers sequence[first..last+windowSize-1]). Same k-mer set as find_clumps; ordered by first qualifying window, then k-mer. Bioinformatics Algorithms Ch. 1 / Rosalind BA1E.")]
    public static KmerClumpWindowsResult FindClumpWindows(
        [Description("Sequence to scan.")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("Sliding window size L (>= k).")] int windowSize,
        [Description("Minimum occurrences t within a window (>0).")] int minOccurrences)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        if (windowSize < k)
            throw new ArgumentException("Window size must be at least k", nameof(windowSize));
        if (minOccurrences <= 0)
            throw new ArgumentException("Minimum occurrences must be positive", nameof(minOccurrences));

        var clumps = KmerAnalyzer.FindClumpWindows(sequence, k, windowSize, minOccurrences)
            .Select(c => new KmerClumpItem(
                c.Kmer,
                c.FirstWindowStart,
                c.WindowRuns.Select(r => new ClumpWindowRunItem(r.FirstWindowStart, r.LastWindowStart)).ToArray()))
            .ToArray();
        return new KmerClumpWindowsResult(clumps);
    }

    [McpServerTool(Name = "kmer_positions", Title = "k-mers — Find Positions", ReadOnly = true)]
    [Description("Zero-based positions of all (overlapping) occurrences of a k-mer.")]
    public static KmerPositionsResult KmerPositions(
        [Description("Sequence to scan.")] string sequence,
        [Description("k-mer to locate.")] string kmer)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (string.IsNullOrEmpty(kmer))
            throw new ArgumentException("k-mer cannot be null or empty", nameof(kmer));

        var positions = KmerAnalyzer.FindKmerPositions(sequence, kmer).ToArray();
        return new KmerPositionsResult(positions);
    }

    [McpServerTool(Name = "count_kmers_both_strands", Title = "k-mers — Count Both Strands", ReadOnly = true)]
    [Description("k-mer counts on the forward strand combined with counts on the reverse-complement strand (kPAL balance: count[w] = forward[w] + forward[revcomp(w)], palindromes doubled). acgtOnly = kPAL counting: accepts sequences with N/IUPAC symbols and skips every window containing a non-ACGT symbol on both strands. For strand-collapsed canonical counts use count_kmers with canonical=true (jellyfish count -C).")]
    public static KmerCountsResult CountKmersBothStrands(
        [Description("DNA sequence (A/C/G/T only unless acgtOnly is true).")] string sequence,
        [Description("k-mer length.")] int k,
        [Description("kPAL / Jellyfish window rule: allow any symbols and skip windows containing a non-ACGT symbol. Default false (the sequence must be A/C/G/T).")] bool acgtOnly = false)
    {
        if (!acgtOnly)
        {
            var dna = RequireDna(sequence, nameof(sequence));
            return new KmerCountsResult(KmerAnalyzer.CountKmersBothStrands(dna, k));
        }

        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        return new KmerCountsResult(KmerAnalyzer.CountKmersBothStrands(sequence, k, new KmerCountingOptions(AcgtOnly: true)));
    }

    [McpServerTool(Name = "analyze_kmers", Title = "k-mers — Aggregate Statistics", ReadOnly = true)]
    [Description("Aggregate k-mer statistics (Jellyfish stats fields): total, distinct (uniqueKmers/distinctKmers), singleton (count-1) k-mers, min/max/mean count, and Shannon entropy; optional Jellyfish -L/-U count filters and canonical (count -C) / acgtOnly modes.")]
    public static AnalyzeKmersResult AnalyzeKmers(
        [Description("Sequence to analyze.")] string sequence,
        [Description("k-mer length (>0).")] int k,
        [Description("Ignore k-mers with count below this value (Jellyfish stats -L; default 0).")] int lowerCount = 0,
        [Description("Ignore k-mers with count above this value (Jellyfish stats -U; default unbounded).")] int upperCount = int.MaxValue,
        [Description("Canonical k-mers min(k-mer, reverse complement) (jellyfish count -C); implies acgtOnly. Default false.")] bool canonical = false,
        [Description("Skip windows containing a non-ACGT symbol (Jellyfish convention). Default false.")] bool acgtOnly = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (k <= 0)
            throw new ArgumentException("k must be positive", nameof(k));
        if (lowerCount < 0)
            throw new ArgumentException("lowerCount must be non-negative", nameof(lowerCount));
        if (upperCount < 0)
            throw new ArgumentException("upperCount must be non-negative", nameof(upperCount));

        var s = KmerAnalyzer.AnalyzeKmers(sequence, k, new KmerCountingOptions(canonical, acgtOnly), lowerCount, upperCount);
        return new AnalyzeKmersResult(
            s.TotalKmers, s.UniqueKmers, s.MaxCount, s.MinCount, s.AverageCount, s.Entropy)
        {
            DistinctKmers = s.DistinctKmers,
            SingletonKmers = s.SingletonKmers,
        };
    }

    #endregion

    #region SequenceStatistics

    [McpServerTool(Name = "hydrophobicity_profile", Title = "Protein — Hydrophobicity Profile", ReadOnly = true)]
    [Description("Sliding-window amino-acid scale profile for a protein sequence (ExPASy ProtScale / Biopython protein_scale), Kyte-Doolittle hydropathy by default. Optional scale selects a Biopython 1.88 ProtParamData table: KyteDoolittle (kd, default), HoppWoods (hw, hydrophilicity), Emini (em, surface fractional probability), Janin (ja, transfer energy) or Flexibility (Flex, Vihinen B-values). Optional edgeWeight (linear weight of the window edges, ProtScale 'relative weight of the window edges'), convention (Standard | Biopython line-for-line protein_scale), strict (reject symbols without a scale value), normalizeScale (ProtScale 0..1 scale normalisation) and weightModel (ProtScale Linear | Exponential weight variation). Defaults reproduce the unweighted Kyte-Doolittle mean.")]
    public static DoubleProfileResult HydrophobicityProfile(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Sliding window size (default 9).")] int windowSize = 9,
        [Description("Relative weight of the window edges in [0, 1], linear in between with the centre weighted 1 (Biopython protein_scale edge). Default 1 = unweighted; < 1 needs an odd window in the Standard convention.")] double edgeWeight = 1.0,
        [Description("Window convention (case-insensitive): 'Standard' (default; per-position weights, unknown residue contributes 0 and keeps its weight) or 'Biopython' (line-for-line Biopython 1.88 protein_scale: even windows count residue W/2 twice, a pair with an unknown residue is dropped; window >= 2).")] string convention = "Standard",
        [Description("true: throw when the sequence contains a symbol without a scale value (Biopython gravy KeyError). Default false.")] bool strict = false,
        [Description("true: min-max normalise the selected scale to 0..1 before profiling (ExPASy ProtScale 'normalize the scale from 0 to 1'). Default false.")] bool normalizeScale = false,
        [Description("Residue scale (case-insensitive): 'KyteDoolittle' (default, kd), 'HoppWoods' (hw), 'Emini' (em), 'Janin' (ja) or 'Flexibility' (flex) — Biopython 1.88 Bio.SeqUtils.ProtParamData tables; the Biopython keys are accepted as aliases.")] string scale = "KyteDoolittle",
        [Description("ExPASy ProtScale weight variation model for edgeWeight < 1 (case-insensitive): 'Linear' (default) or 'Exponential' (ProtScale exponential model; Standard convention only).")] string weightModel = "Linear")
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");

        var windowConvention = ParseExactEnumName<SequenceStatistics.HydropathyWindowConvention>(convention, nameof(convention), "window convention");
        var weightVariation = ParseExactEnumName<SequenceStatistics.HydropathyWeightModel>(weightModel, nameof(weightModel), "weight variation model");
        var residueScale = ResolveProteinScale(scale);
        // Kyte-Doolittle is the options' default scale (Scale = null), so the default path is unchanged.
        IReadOnlyDictionary<char, double>? customScale =
            ReferenceEquals(residueScale, ProteinScales.KyteDoolittle) ? null : residueScale;
        var values = windowConvention == SequenceStatistics.HydropathyWindowConvention.Standard && !strict && !normalizeScale && customScale is null
            && weightVariation == SequenceStatistics.HydropathyWeightModel.Linear
            ? SequenceStatistics.CalculateHydrophobicityProfile(proteinSequence, windowSize, edgeWeight)
            : SequenceStatistics.CalculateHydrophobicityProfile(proteinSequence, windowSize, edgeWeight,
                new SequenceStatistics.HydrophobicityProfileOptions
                {
                    Convention = windowConvention,
                    Strict = strict,
                    NormalizeScale = normalizeScale,
                    Scale = customScale,
                    WeightModel = weightVariation,
                });
        return new DoubleProfileResult(values.ToArray());
    }

    // Scale name (or Biopython ProtParamData key) → shipped read-only table (B03 F52).
    private static IReadOnlyDictionary<char, double> ResolveProteinScale(string? scale) =>
        scale?.ToUpperInvariant() switch
        {
            "KYTEDOOLITTLE" or "KD" => ProteinScales.KyteDoolittle,
            "HOPPWOODS" or "HW" => ProteinScales.HoppWoods,
            "EMINI" or "EM" => ProteinScales.Emini,
            "JANIN" or "JA" => ProteinScales.Janin,
            "FLEXIBILITY" or "FLEX" => ProteinScales.Flexibility,
            _ => throw new ArgumentException(
                $"Unknown scale '{scale}'. Expected one of: KyteDoolittle (kd), HoppWoods (hw), Emini (em), Janin (ja), Flexibility (flex).",
                nameof(scale)),
        };

    [McpServerTool(Name = "dinucleotide_frequencies", Title = "Sequence — Dinucleotide Frequencies", ReadOnly = true)]
    [Description("Normalized adjacent-dinucleotide frequencies f_XY = count(XY) / (number of overlapping dinucleotides whose two symbols are both in A,T,G,C,U), case-insensitive (seqinr count(seq, 2, freq = TRUE)). Pairs containing N, IUPAC codes or gaps are excluded from count and denominator, so the denominator is N-1 only when every base is in the alphabet. Frequencies sum to 1.")]
    public static DinucleotideFrequenciesResult DinucleotideFrequencies(
        [Description("Nucleotide sequence.")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var freq = SequenceStatistics.CalculateDinucleotideFrequencies(sequence);
        return new DinucleotideFrequenciesResult(new Dictionary<string, double>(freq));
    }

    [McpServerTool(Name = "dinucleotide_ratios", Title = "Sequence — Dinucleotide Obs/Exp Ratios", ReadOnly = true)]
    [Description("Dinucleotide relative abundance (Karlin odds ratio) rho_XY = f_XY / (f_X * f_Y) for each occurring dinucleotide: single-strand rho (default, = seqinr rho / EMBOSS compseq Obs/Exp) or Karlin's strand-symmetrized genomic-signature rho* (strandSymmetric=true; sequence + its reverse complement). rho > 1 over-, < 1 under-represented. This is not the Gardiner-Garden & Frommer CpG O/E used for CpG-island calling (that normalizes by window length; see the annotation server's CpG-island tools). Optional includeRepresentation adds Karlin's class per dinucleotide (rho <= 0.78 under, >= 1.23 over). Only observed dinucleotides are returned unless includeAbsent is set: then every unobserved dinucleotide whose two bases occur is added with rho = 0 (seqinr rho reports 0; class UnderRepresented, e.g. CG of a CpG-free sequence); a dinucleotide containing an absent base has an undefined ratio (seqinr NaN) and is still omitted.")]
    public static DinucleotideRatiosResult DinucleotideRatios(
        [Description("Nucleotide sequence (case-insensitive; symbols outside A/C/G/T/U are excluded, U too when strandSymmetric).")] string sequence,
        [Description("true: Karlin strand-symmetrized rho* over the sequence and its reverse complement (alphabet A/C/G/T); false (default): single-strand rho over A/C/G/T/U.")] bool strandSymmetric = false,
        [Description("true: also return Karlin's representation class (UnderRepresented rho <= 0.78, Normal, OverRepresented rho >= 1.23) for every returned dinucleotide. Default false (field omitted).")] bool includeRepresentation = false,
        [Description("true: also return rho = 0 for every unobserved dinucleotide whose two bases occur in the sequence (rho*: A/T when A+T > 0, C/G when C+G > 0), as seqinr rho does; dinucleotides with an absent base (undefined 0/0) stay omitted. Default false (observed dinucleotides only).")] bool includeAbsent = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        // includeAbsent = false is exactly the 2-argument overload (unchanged default path).
        var ratios = SequenceStatistics.CalculateDinucleotideRatios(sequence, strandSymmetric, includeAbsent);
        return new DinucleotideRatiosResult(new Dictionary<string, double>(ratios))
        {
            Representation = includeRepresentation
                ? SequenceStatistics.ClassifyDinucleotideRatios(sequence, strandSymmetric, includeAbsent)
                    .ToDictionary(kv => kv.Key, kv => kv.Value.ToString())
                : null,
        };
    }

    [McpServerTool(Name = "codon_frequencies", Title = "DNA — Codon Frequencies", ReadOnly = true)]
    [Description("Codon usage frequencies over non-overlapping in-frame triplets in the specified reading frame. Input is DNA or RNA, case-insensitive: U is read as T and codons are reported in DNA spelling; triplets containing any other symbol (N, IUPAC codes, gaps) are skipped without shifting the frame; a trailing partial triplet is ignored. Optional normalization (EMBOSS cusp columns): Total (default; count/total, Kazusa CUTG), PerThousand (count/total x 1000, cusp 'Frequency') or PerAminoAcid (count / count of its synonymous family, stops one '*' family, cusp 'Fraction'); the families follow the NCBI genetic code genetic_code (default 1 = Standard, as cusp). Only observed codons are returned.")]
    public static CodonFrequenciesResult CodonFrequencies(
        [Description("DNA or RNA coding sequence (case-insensitive; U read as T).")] string dnaSequence,
        [Description("Reading frame: 0, 1, or 2 (default 0).")] int readingFrame = 0,
        [Description("Output normalisation (case-insensitive): 'Total' (default; count / total counted codons), 'PerThousand' (x 1000, EMBOSS cusp Frequency column) or 'PerAminoAcid' (count / total of the codons encoding the same amino acid under genetic_code, stop codons one family; EMBOSS cusp Fraction column).")] string normalization = "Total",
        [Description("NCBI translation table number defining the synonymous codon families and stop codons used by normalization = PerAminoAcid (default 1 = Standard, identical to omitting it; e.g. 2 = vertebrate mitochondrial, 11 = bacterial/plastid). Must be one of the NCBI gc.prt tables (1-6, 9-16, 21-33); validated for every normalization.")] int genetic_code = 1)
    {
        if (string.IsNullOrEmpty(dnaSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(dnaSequence));
        if (readingFrame is < 0 or > 2)
            throw new ArgumentException("Reading frame must be 0, 1, or 2", nameof(readingFrame));

        var mode = ParseExactEnumName<SequenceStatistics.CodonFrequencyNormalization>(normalization, nameof(normalization));
        var code = ResolveGeneticCode(genetic_code);
        var freq = mode == SequenceStatistics.CodonFrequencyNormalization.Total
            ? SequenceStatistics.CalculateCodonFrequencies(dnaSequence, readingFrame)
            : SequenceStatistics.CalculateCodonFrequencies(dnaSequence, readingFrame, mode, code);
        return new CodonFrequenciesResult(new Dictionary<string, double>(freq));
    }

    // Exact (case-insensitive) enum member name; Enum.TryParse alone would also accept numeric strings.
    // The error names the parameter by `label` (default: paramName) and lists `expected` (default:
    // Enum.GetNames<TEnum>() in declaration order).
    private static TEnum ParseExactEnumName<TEnum>(string? value, string paramName, string? label = null, string? expected = null)
        where TEnum : struct, Enum
    {
        foreach (var member in Enum.GetValues<TEnum>())
        {
            if (string.Equals(member.ToString(), value, StringComparison.OrdinalIgnoreCase))
                return member;
        }

        throw new ArgumentException(
            $"Unknown {label ?? paramName} '{value}'. Expected one of: {expected ?? string.Join(", ", Enum.GetNames<TEnum>())}.", paramName);
    }

    // NCBI translation table number → GeneticCode; same contract and error as the MolTools
    // codon tools' genetic_code parameter (FIN-B02 WP15).
    private static GeneticCode ResolveGeneticCode(int genetic_code) =>
        GeneticCode.GetByTableNumberOrThrow(genetic_code, nameof(genetic_code));

    [McpServerTool(Name = "predict_chou_fasman", Title = "Protein — Chou-Fasman Propensities", ReadOnly = true)]
    [Description("Propensity profile, not an assignment: mean Chou-Fasman (1978) helix Pa / sheet Pb / turn Pt parameters over each sliding window (windowSize 1 = per-residue propensities). Residues without parameters are skipped; a window with none emits no item. For the discrete per-residue H/E/T/C Chou-Fasman prediction use chou_fasman_assign.")]
    public static PredictChouFasmanResult PredictChouFasman(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Sliding window size (default 7).")] int windowSize = 7)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");

        var items = SequenceStatistics
            .PredictSecondaryStructure(proteinSequence, windowSize)
            .Select(t => new ChouFasmanItem(t.Helix, t.Sheet, t.Turn))
            .ToArray();
        return new PredictChouFasmanResult(items);
    }

    [McpServerTool(Name = "chou_fasman_assign", Title = "Protein — Chou-Fasman Secondary Structure", ReadOnly = true)]
    [Description("Discrete Chou & Fasman (1978) secondary-structure assignment: one state per residue, H (alpha-helix), E (beta-strand), T (beta-turn) or C (coil). Helix nucleation >= 4 formers in 6, sheet >= 3 in 5, tetrapeptide extension while mean >= 1.00, acceptance <Pa> > 1.03 / <Pb> > 1.05, overlap by mean propensity, beta-turn p(t) > 7.5e-5 overrides H/E. ruleSet 'Standard' (default; former = P > 1.00) or 'Graded1978' (Chou & Fasman 1978 graded former/breaker classes with half-counted weak formers, breaker limit and Pro/Arg/Trp boundary rules). Non-standard residues stay C. Q3 accuracy ~50-60%.")]
    public static ChouFasmanAssignResult ChouFasmanAssign(
        [Description("Protein sequence, one-letter code (case-insensitive).")] string proteinSequence,
        [Description("Nucleation rule set (case-insensitive): 'Standard' (default) or 'Graded1978'.")] string ruleSet = "Standard")
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var rules = ParseExactEnumName<SequenceStatistics.ChouFasmanRuleSet>(ruleSet, nameof(ruleSet), "Chou-Fasman rule set");
        return new ChouFasmanAssignResult(
            SequenceStatistics.PredictSecondaryStructureChouFasman(proteinSequence, rules));
    }

    [McpServerTool(Name = "gc_content_profile", Title = "Sequence — GC Content Profile", ReadOnly = true)]
    [Description("GC content in sliding windows along the sequence: percentage [0,100] by default or a fraction [0,1] with fraction=true. Optional ambiguityMode (remove|ignore|weighted) applies Biopython gc_fraction IUPAC handling per window; optional includePartialWindow also scores the trailing windows shorter than windowSize (Biopython GC_skew-style range(0, len, step) slicing).")]
    public static DoubleProfileResult GcContentProfile(
        [Description("Nucleotide sequence.")] string sequence,
        [Description("Window size (default 100).")] int windowSize = 100,
        [Description("Step size (default 1).")] int stepSize = 1,
        [Description("Report each window as a fraction in [0,1] (Biopython gc_fraction) instead of a percentage. Default false.")] bool fraction = false,
        [Description("Optional Biopython gc_fraction ambiguous mode per window (case-insensitive): remove (S counts as GC, S/W in the denominator, other codes dropped), ignore (denominator = window length), weighted (codes add their mean GC, N = 0.5). Omit for the default counting: (G+C)/(A+C+G+T+U), every other symbol excluded.")] string? ambiguityMode = null,
        [Description("true: after the complete windows, also score every further start k*stepSize < length on the truncated trailing slice. Default false (complete windows only).")] bool includePartialWindow = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (stepSize < 1)
            throw new ArgumentOutOfRangeException(nameof(stepSize), "Step size must be at least 1");

        IEnumerable<double> values;
        if (ambiguityMode is null)
        {
            values = includePartialWindow
                ? SequenceStatistics.CalculateGcContentProfile(sequence, windowSize, stepSize, fraction, includePartialWindow: true)
                : SequenceStatistics.CalculateGcContentProfile(sequence, windowSize, stepSize, fraction);
        }
        else
        {
            var mode = ParseGcAmbiguityMode(ambiguityMode, nameof(ambiguityMode));
            values = SequenceStatistics.CalculateGcContentProfile(
                sequence, windowSize, stepSize, fraction, mode, includePartialWindow);
        }

        return new DoubleProfileResult(values.ToArray());
    }

    [McpServerTool(Name = "entropy_profile", Title = "Sequence — Shannon Entropy Profile", ReadOnly = true)]
    [Description("Shannon entropy (bits) in sliding windows along the sequence: letter entropy by default (every case-folded letter is its own symbol: N/IUPAC codes distinct, T and U not merged, non-letters ignored), or k-mer (block) entropy of the overlapping k-mers of each window with k. Optional includePartialWindow also scores the trailing windows shorter than windowSize (Biopython-style range(0, len, step) slicing).")]
    public static DoubleProfileResult EntropyProfile(
        [Description("Sequence to analyze.")] string sequence,
        [Description("Window size (default 50).")] int windowSize = 50,
        [Description("Step size (default 1).")] int stepSize = 1,
        [Description("Optional k-mer length (>= 1): entropy of the overlapping k-mers of each (upper-cased) window, every k-substring a symbol; a window shorter than k scores 0. Omit for letter (Shannon) entropy.")] int? k = null,
        [Description("true: after the complete windows, also score every further start k*stepSize < length on the truncated trailing slice. Default false.")] bool includePartialWindow = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (stepSize < 1)
            throw new ArgumentOutOfRangeException(nameof(stepSize), "Step size must be at least 1");
        if (k is < 1)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be at least 1");

        IEnumerable<double> values;
        if (k is int kmer)
            values = SequenceStatistics.CalculateEntropyProfile(sequence, windowSize, stepSize, kmer, includePartialWindow);
        else if (includePartialWindow)
            values = SequenceStatistics.CalculateEntropyProfile(sequence, windowSize, stepSize, includePartialWindow: true);
        else
            values = SequenceStatistics.CalculateEntropyProfile(sequence, windowSize, stepSize);

        return new DoubleProfileResult(values.ToArray());
    }

    #endregion

    #region GenomicAnalyzer

    [McpServerTool(Name = "find_repeats", Title = "Genome — Repeated Substrings", ReadOnly = true)]
    [Description("All repeated substrings of length >= minLength in a DNA sequence, with their positions.")]
    public static FindRepeatsResult FindRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat length.")] int minLength)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        if (minLength < 1)
            throw new ArgumentOutOfRangeException(nameof(minLength), "Minimum repeat length must be at least 1");

        var items = GenomicAnalyzer.FindRepeats(dna, minLength)
            .Select(r => new RepeatItem(r.Sequence, r.Positions.ToArray(), r.Length, r.Count))
            .ToArray();
        return new FindRepeatsResult(items);
    }

    [McpServerTool(Name = "find_tandem_repeats", Title = "Genome — Tandem Repeats", ReadOnly = true)]
    [Description("Consecutive repeating units (e.g., ATGATGATG) of unit-length >= minUnitLength repeated >= minRepetitions times.")]
    public static FindTandemRepeatsResult FindTandemRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat-unit length (default 2).")] int minUnitLength = 2,
        [Description("Minimum number of repetitions (default 2).")] int minRepetitions = 2)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = GenomicAnalyzer.FindTandemRepeats(dna, minUnitLength, minRepetitions)
            .Select(t => new TandemRepeatItem(t.Unit, t.Position, t.Repetitions, t.TotalLength))
            .ToArray();
        return new FindTandemRepeatsResult(items);
    }

    [McpServerTool(Name = "find_motif", Title = "Genome — Find Motif (Suffix Tree)", ReadOnly = true)]
    [Description("All exact occurrences of a motif (case-insensitive) in a DNA sequence via suffix tree.")]
    public static MotifPositionsResult FindMotif(
        [Description("DNA sequence.")] string sequence,
        [Description("Motif to locate.")] string motif)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        if (string.IsNullOrEmpty(motif))
            throw new ArgumentException("Motif cannot be null or empty", nameof(motif));

        var positions = GenomicAnalyzer.FindMotif(dna, motif);
        return new MotifPositionsResult(positions.ToArray());
    }

    [McpServerTool(Name = "find_known_motifs", Title = "Genome — Search Known Motif Set", ReadOnly = true)]
    [Description("Search for a user-provided set of motifs simultaneously. Only motifs with at least one hit are returned.")]
    public static FindKnownMotifsResult FindKnownMotifs(
        [Description("DNA sequence.")] string sequence,
        [Description("Set of motifs to search.")] string[] motifs)
    {
        RequireItems(motifs);
        var dna = RequireDna(sequence, nameof(sequence));
        if (motifs is null)
            throw new ArgumentException("Motifs cannot be null", nameof(motifs));

        var raw = GenomicAnalyzer.FindKnownMotifs(dna, motifs);
        var matches = new Dictionary<string, int[]>(raw.Count);
        foreach (var kvp in raw)
            matches[kvp.Key] = kvp.Value.ToArray();
        return new FindKnownMotifsResult(matches);
    }

    [McpServerTool(Name = "find_common_regions", Title = "Genome — Common Regions", ReadOnly = true)]
    [Description("All common regions between two DNA sequences with length >= minLength.")]
    public static FindCommonRegionsResult FindCommonRegions(
        [Description("First DNA sequence.")] string sequence1,
        [Description("Second DNA sequence.")] string sequence2,
        [Description("Minimum common-region length.")] int minLength)
    {
        var dna1 = RequireDna(sequence1, nameof(sequence1));
        var dna2 = RequireDna(sequence2, nameof(sequence2));
        var items = GenomicAnalyzer.FindCommonRegions(dna1, dna2, minLength)
            .Select(r => new CommonRegionItem(r.Sequence, r.PositionInFirst, r.PositionInSecond, r.Length))
            .ToArray();
        return new FindCommonRegionsResult(items);
    }

    [McpServerTool(Name = "find_open_reading_frames", Title = "Genome — Open Reading Frames", ReadOnly = true)]
    [Description("ORFs in all 6 frames (3 forward + 3 reverse-complement) starting ATG and ending TAA/TAG/TGA.")]
    public static FindOpenReadingFramesResult FindOpenReadingFrames(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum ORF length in nucleotides (default 100).")] int minLength = 100)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        if (minLength < 1)
            throw new ArgumentOutOfRangeException(nameof(minLength), "Minimum ORF length must be at least 1");

        var items = GenomicAnalyzer.FindOpenReadingFrames(dna, minLength)
            .Select(o => new OrfItem(
                o.Sequence, o.Position, o.Frame, o.IsReverseComplement, o.Length, o.CodonCount))
            .ToArray();
        return new FindOpenReadingFramesResult(items);
    }

    #endregion

    #region RepeatFinder

    [McpServerTool(Name = "find_microsatellites", Title = "Repeats — Microsatellites (STR)", ReadOnly = true)]
    [Description("Short Tandem Repeats (STRs): 1-6 bp motif units repeated consecutively. Optional MISA per-unit-size thresholds (default 1-10 2-6 3-5 4-5 5-5 6-5, or a custom misa.ini definition with any unit sizes, e.g. 7-10 bp units) and MISA compound microsatellites (types c / c*).")]
    public static FindMicrosatellitesResult FindMicrosatellites(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum unit length (default 1).")] int minUnitLength = 1,
        [Description("Maximum unit length (default 6).")] int maxUnitLength = 6,
        [Description("Minimum number of repeats (default 3); ignored when misaThresholds is true.")] int minRepeats = 3,
        [Description("Use the MISA default minimum copies per unit length (1-10 2-6 3-5 4-5 5-5 6-5) for the unit lengths minUnitLength..maxUnitLength within 1-6 instead of minRepeats (default false).")] bool misaThresholds = false,
        [Description("When >= 0, also chain the reported STRs into MISA compound microsatellites with at most this many interrupting bases (MISA default 100); default -1 = no compounds.")] int maxCompoundInterruption = -1,
        [Description("Use misa.pl's regex scan (leftmost greedy match resumed after each match; non-primitive matches consumed then rejected) instead of maximal primitive runs, reproducing misa.pl's SSR list exactly (default false).")] bool misaScan = false,
        [Description("Optional custom MISA definition in misa.ini 'def' syntax: unit size-minimum copies pairs, any unit size, e.g. \"1-10 2-6 3-5 4-5 5-5 6-5 7-5 8-5\". When given, only these unit sizes are searched with these thresholds (minUnitLength, maxUnitLength, minRepeats are ignored; cannot be combined with misaThresholds). Default null.")] string? misaDefinition = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        List<global::Seqeron.Genomics.Analysis.MicrosatelliteResult> found;
        if (misaDefinition is not null)
        {
            if (misaThresholds)
                throw new ArgumentException("misaDefinition cannot be combined with misaThresholds.", nameof(misaDefinition));
            var definition = global::Seqeron.Genomics.Analysis.RepeatFinder.ParseMisaDefinition(misaDefinition);
            found = global::Seqeron.Genomics.Analysis.RepeatFinder.FindMicrosatellites(
                sequence, definition,
                misaScan
                    ? global::Seqeron.Genomics.Analysis.MicrosatelliteScanMode.MisaRegex
                    : global::Seqeron.Genomics.Analysis.MicrosatelliteScanMode.MaximalRuns).ToList();
        }
        else if (misaScan)
        {
            var map = misaThresholds
                ? MisaThresholdsForRange(minUnitLength, maxUnitLength)
                : UniformThresholdsForRange(minUnitLength, maxUnitLength, minRepeats, sequence.Length);
            found = map.Count == 0
                ? []
                : global::Seqeron.Genomics.Analysis.RepeatFinder.FindMicrosatellites(
                    sequence, map, global::Seqeron.Genomics.Analysis.MicrosatelliteScanMode.MisaRegex).ToList();
        }
        else
        {
            found = misaThresholds
                ? global::Seqeron.Genomics.Analysis.RepeatFinder.FindMicrosatellites(
                    sequence, MisaThresholdsForRange(minUnitLength, maxUnitLength)).ToList()
                : global::Seqeron.Genomics.Analysis.RepeatFinder
                    .FindMicrosatellites(sequence, minUnitLength, maxUnitLength, minRepeats).ToList();
        }

        var items = found.Select(ToMicrosatelliteItem).ToArray();

        CompoundMicrosatelliteItem[]? compounds = null;
        if (maxCompoundInterruption >= 0)
        {
            compounds = global::Seqeron.Genomics.Analysis.RepeatFinder
                .AssembleCompoundMicrosatellites(sequence, found, maxCompoundInterruption)
                .Select(c => new CompoundMicrosatelliteItem(
                    c.Start, c.End, c.Length, c.MisaType, c.Notation,
                    c.Components.Select(ToMicrosatelliteItem).ToArray()))
                .ToArray();
        }

        return new FindMicrosatellitesResult(items) { Compounds = compounds };
    }

    private static MicrosatelliteItem ToMicrosatelliteItem(global::Seqeron.Genomics.Analysis.MicrosatelliteResult m) =>
        new(m.Position, m.RepeatUnit, m.RepeatCount, m.TotalLength, m.RepeatType.ToString());

    /// <summary>MISA default thresholds (<c>RepeatFinder.MisaDefaultMinRepeats</c>) restricted to [min, max].</summary>
    private static Dictionary<int, int> MisaThresholdsForRange(int minUnitLength, int maxUnitLength)
    {
        if (minUnitLength < 1 || maxUnitLength < minUnitLength)
            throw new ArgumentOutOfRangeException(nameof(minUnitLength), "Invalid unit-length bounds.");
        var map = global::Seqeron.Genomics.Analysis.RepeatFinder.MisaDefaultMinRepeats
            .Where(kv => kv.Key >= minUnitLength && kv.Key <= maxUnitLength)
            .ToDictionary(kv => kv.Key, kv => kv.Value);
        if (map.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(minUnitLength), "MISA thresholds cover unit lengths 1-6 only.");
        return map;
    }

    /// <summary>
    /// One threshold per unit length in [min, max] for the MISA scan, capped at the longest unit whose
    /// <paramref name="minRepeats"/> copies fit the sequence (longer units can never match).
    /// </summary>
    private static Dictionary<int, int> UniformThresholdsForRange(int minUnitLength, int maxUnitLength, int minRepeats, int length)
    {
        if (minUnitLength < 1 || maxUnitLength < minUnitLength)
            throw new ArgumentOutOfRangeException(nameof(minUnitLength), "Invalid unit-length bounds.");
        if (minRepeats < 2)
            throw new ArgumentOutOfRangeException(nameof(minRepeats), "minRepeats must be at least 2.");
        var map = new Dictionary<int, int>();
        for (long p = minUnitLength; p <= Math.Min(maxUnitLength, length / minRepeats); p++)
            map[(int)p] = minRepeats;
        return map;
    }

    [McpServerTool(Name = "find_inverted_repeats", Title = "Repeats — Inverted Repeats / Hairpins", ReadOnly = true)]
    [Description("Sequences whose two arms are reverse-complement of each other (hairpin candidates). Maximal stems (EMBOSS palindrome); optional mismatches (palindrome -nummismatches), maximum arm length (-maxpallen) and G-U wobble pairs.")]
    public static FindInvertedRepeatsResult FindInvertedRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum arm length (default 4, >= 1).")] int minArmLength = 4,
        [Description("Maximum loop length (default 50).")] int maxLoopLength = 50,
        [Description("Minimum loop length (default 3).")] int minLoopLength = 3,
        [Description("Maximum mismatched pairs inside a stem (default 0 = exact; EMBOSS palindrome -nummismatches).")] int maxMismatches = 0,
        [Description("Maximum arm length (default 2147483647 = unbounded; EMBOSS palindrome -maxpallen: longer stems are not reported and not split).")] int maxArmLength = int.MaxValue,
        [Description("Allow G-U (G-T) wobble pairs (default false = Watson-Crick only).")] bool allowWobble = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindInvertedRepeats(sequence, minArmLength, maxLoopLength, minLoopLength, maxMismatches, maxArmLength, allowWobble)
            .Select(r => new InvertedRepeatItem(
                r.LeftArmStart, r.RightArmStart, r.ArmLength, r.LoopLength,
                r.LeftArm, r.RightArm, r.Loop, r.CanFormHairpin, r.TotalLength)
            { Mismatches = r.Mismatches })
            .ToArray();
        return new FindInvertedRepeatsResult(items);
    }

    [McpServerTool(Name = "find_direct_repeats", Title = "Repeats — Direct Repeats", ReadOnly = true)]
    [Description("Exact direct repeats reported as maximal repeated pairs (left- and right-maximal; MUMmer repeat-match -f, Gusfield 1997 §7.12): each pair of identical copies once at its full extent, sorted by (firstPosition, secondPosition). Only A/C/G/T match (case-insensitive; N/IUPAC never match). Filters: minLength <= length <= maxLength (a maximal repeat longer than maxLength is dropped, not split into shorter windows) and spacing = second - first - length >= minSpacing (negative admits overlapping copies).")]
    public static FindDirectRepeatsResult FindDirectRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat length (default 5).")] int minLength = 5,
        [Description("Maximum repeat length (default 50).")] int maxLength = 50,
        [Description("Minimum spacing between the two copies (default 1).")] int minSpacing = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindDirectRepeats(sequence, minLength, maxLength, minSpacing)
            .Select(r => new DirectRepeatItem(
                r.FirstPosition, r.SecondPosition, r.RepeatSequence, r.Length, r.Spacing))
            .ToArray();
        return new FindDirectRepeatsResult(items);
    }

    [McpServerTool(Name = "tandem_repeat_summary", Title = "Repeats — Tandem Repeat Summary", ReadOnly = true)]
    [Description("Aggregate statistics across all microsatellites in a DNA sequence, incl. counts per unit size (any size) and MISA repeat-type classes (motif rotations + reverse complement, e.g. AC/GT). N and other IUPAC codes are accepted (case-insensitive) and never form or extend a microsatellite, as in find_microsatellites; the percentage uses the full length (N included) as denominator. Optional custom misa.ini definition (misaDefinition) and misa.pl regex scan (misaScan) reproducing misa.pl's .statistics counts.")]
    public static TandemRepeatSummaryResult TandemRepeatSummary(
        [Description("DNA sequence (A/C/G/T plus IUPAC codes such as N; case-insensitive).")] string sequence,
        [Description("Minimum number of repeats (default 3); ignored when misaThresholds is true.")] int minRepeats = 3,
        [Description("Use the MISA default minimum copies per unit length (1-10 2-6 3-5 4-5 5-5 6-5) instead of minRepeats (default false).")] bool misaThresholds = false,
        [Description("When 0-4, also count STRs per Krait standard motif at this level (Du et al. 2018; 2 = rotations + reverse complement); default -1 = not reported.")] int standardMotifLevel = -1,
        [Description("Use misa.pl's regex scan (leftmost greedy match resumed after each match; non-primitive matches consumed then rejected) instead of maximal primitive runs, so the counts equal misa.pl's .statistics (default false).")] bool misaScan = false,
        [Description("Optional custom MISA definition in misa.ini 'def' syntax: unit size-minimum copies pairs, any unit size, e.g. \"1-10 2-6 3-5 4-5 5-5 6-5 7-5 8-5\". When given, these thresholds replace minRepeats (cannot be combined with misaThresholds); countsByUnitLength then has one entry per defined size (misa.pl .statistics 'Distribution to different repeat type classes'). Default null.")] string? misaDefinition = null)
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        if (standardMotifLevel is < -1 or > 4)
            throw new ArgumentOutOfRangeException(nameof(standardMotifLevel), "standardMotifLevel must be -1 (off) or 0-4.");
        if (misaDefinition is not null && misaThresholds)
            throw new ArgumentException("misaDefinition cannot be combined with misaThresholds.", nameof(misaDefinition));
        if (!misaThresholds && misaDefinition is null && minRepeats < 2)
            throw new ArgumentOutOfRangeException(nameof(minRepeats), "minRepeats must be at least 2.");

        var scanMode = misaScan
            ? global::Seqeron.Genomics.Analysis.MicrosatelliteScanMode.MisaRegex
            : global::Seqeron.Genomics.Analysis.MicrosatelliteScanMode.MaximalRuns;
        IReadOnlyDictionary<int, int> map;
        if (misaDefinition is not null)
            map = global::Seqeron.Genomics.Analysis.RepeatFinder.ParseMisaDefinition(misaDefinition);
        else if (misaThresholds)
            map = global::Seqeron.Genomics.Analysis.RepeatFinder.MisaDefaultMinRepeats;
        else
            map = Enumerable.Range(1, 6).ToDictionary(p => p, _ => minRepeats);
        var s = global::Seqeron.Genomics.Analysis.RepeatFinder.GetTandemRepeatSummary(dna, map, scanMode);
        var ssrs = global::Seqeron.Genomics.Analysis.RepeatFinder.FindMicrosatellites(dna, map, scanMode).ToList();
        var canonical = global::Seqeron.Genomics.Analysis.RepeatFinder.GetCanonicalMotifFrequencies(ssrs);
        MicrosatelliteItem? longest = s.LongestRepeat is { } lr
            ? new MicrosatelliteItem(lr.Position, lr.RepeatUnit, lr.RepeatCount, lr.TotalLength, lr.RepeatType.ToString())
            : null;
        return new TandemRepeatSummaryResult(
            s.TotalRepeats,
            s.TotalRepeatBases,
            s.PercentageOfSequence,
            s.MononucleotideRepeats,
            s.DinucleotideRepeats,
            s.TrinucleotideRepeats,
            s.TetranucleotideRepeats,
            longest,
            s.MostFrequentUnit)
        {
            PentanucleotideRepeats = s.PentanucleotideRepeats,
            HexanucleotideRepeats = s.HexanucleotideRepeats,
            CountsByUnitLength = new Dictionary<int, int>(s.CountsByUnitLength),
            CanonicalMotifCounts = new Dictionary<string, int>(canonical),
            StandardMotifCounts = standardMotifLevel >= 0
                ? new Dictionary<string, int>(global::Seqeron.Genomics.Analysis.RepeatFinder.GetStandardMotifFrequencies(ssrs, standardMotifLevel))
                : null,
        };
    }

    [McpServerTool(Name = "find_palindromes", Title = "Repeats — Palindromes (Restriction Sites)", ReadOnly = true)]
    [Description("Sequences identical to their reverse complement (restriction-site candidates). minLength must be even and >= 4.")]
    public static FindPalindromesResult FindPalindromes(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum palindrome length, even, >= 4 (default 4).")] int minLength = 4,
        [Description("Maximum palindrome length (default 12).")] int maxLength = 12)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindPalindromes(sequence, minLength, maxLength)
            .Select(p => new PalindromeItem(p.Position, p.Sequence, p.Length))
            .ToArray();
        return new FindPalindromesResult(items);
    }

    [McpServerTool(Name = "find_inverted_repeats_scored", Title = "Repeats — Scored Inverted Repeats (einverted)", ReadOnly = true)]
    [Description("Gapped, mismatch-tolerant inverted repeats scored like EMBOSS einverted (Durbin & Thierry-Mieg 1993): local alignment of the sequence against its reverse complement, +matchScore per Watson-Crick pair, mismatchScore otherwise, -gapPenalty per gap; repeats scoring >= threshold are reported in einverted order with both alignment rows. Coordinates 0-based inclusive.")]
    public static FindInvertedRepeatsScoredResult FindInvertedRepeatsScored(
        [Description("DNA sequence (case-insensitive; symbols other than A/C/G/T never pair).")] string sequence,
        [Description("Gap penalty (>= 0, default 12 = einverted -gap).")] int gapPenalty = 12,
        [Description("Minimum reported score (>= 0, default 50 = einverted -threshold).")] int threshold = 50,
        [Description("Score of a Watson-Crick pair (>= 0, default 3 = einverted -match).")] int matchScore = 3,
        [Description("Score of any other pair (<= 0, default -4 = einverted -mismatch).")] int mismatchScore = -4,
        [Description("Maximum extent from the repeat start to the end of its inverted copy (>= 2, default 2000 = einverted -maxrepeat).")] int maxRepeatLength = 2000)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindInvertedRepeatsScored(sequence, gapPenalty, threshold, matchScore, mismatchScore, maxRepeatLength)
            .Select(r => new ScoredInvertedRepeatItem(
                r.LeftArmStart, r.LeftArmEnd, r.RightArmStart, r.RightArmEnd, r.Score, r.Matches, r.Mismatches, r.Gaps,
                r.LeftArmAlignment, r.MatchLine, r.RightArmAlignment,
                r.LeftArmLength, r.RightArmLength, r.LoopLength, r.PercentMatches))
            .ToArray();
        return new FindInvertedRepeatsScoredResult(items);
    }

    [McpServerTool(Name = "find_reverse_complement_repeats", Title = "Repeats — Reverse-Complement Repeat Pairs", ReadOnly = true)]
    [Description("Maximal exact reverse-complement repeat pairs (MUMmer repeat-match reverse lines / Vmatch -p): copy 2 at SecondPosition equals the reverse complement of copy 1. Filters minLength <= length <= maxLength and spacing = secondPosition - firstPosition - length >= minSpacing (negative admits overlap). Only A/C/G/T pair. Sorted by (firstPosition, secondPosition, length).")]
    public static FindReverseComplementRepeatsResult FindReverseComplementRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat length (default 5, >= 2).")] int minLength = 5,
        [Description("Maximum repeat length (default 50, >= minLength).")] int maxLength = 50,
        [Description("Minimum number of bases between the copies (default 1; negative admits overlap).")] int minSpacing = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindReverseComplementRepeats(sequence, minLength, maxLength, minSpacing)
            .Select(r => new ReverseComplementRepeatItem(
                r.FirstPosition, r.SecondPosition, r.RepeatSequence, r.SecondSequence, r.Length, r.Spacing))
            .ToArray();
        return new FindReverseComplementRepeatsResult(items);
    }

    [McpServerTool(Name = "find_approximate_direct_repeats", Title = "Repeats — k-Mismatch Direct Repeats (REPuter/Vmatch -h)", ReadOnly = true)]
    [Description("All maximal k-mismatch (Hamming) direct repeats (REPuter / Vmatch -h k). excludeContained=true drops repeats contained in a k-mismatch repeat on another diagonal (= vmatch -h k -allmax). Non-ACGT symbols are mismatches. reporting='bestPerSeed' gives Vmatch's default output (vmatch -h k without -allmax: one E-value-best extension per exact seed); vmatchCompatible=true reproduces stock Vmatch's seed shortcut. Sorted by (firstPosition, secondPosition, length).")]
    public static FindApproximateDirectRepeatsResult FindApproximateDirectRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat length (default 10; >= 2 and > maxMismatches).")] int minLength = 10,
        [Description("Maximum Hamming distance k between the copies (default 1, >= 0).")] int maxMismatches = 1,
        [Description("Maximum repeat length (default 2147483647 = unbounded).")] int maxLength = int.MaxValue,
        [Description("Minimum number of bases between the copies (default 1; negative admits overlap).")] int minSpacing = 1,
        [Description("Drop repeats contained in a k-mismatch repeat on another diagonal (Vmatch -allmax; default false).")] bool excludeContained = false,
        [Description("'allMaximal' (default): every maximal repeat; 'bestPerSeed': Vmatch's default output without -allmax, one E-value-best extension per exact seed (rows may repeat; maxMismatches >= 1; excludeContained ignored).")] string reporting = "allMaximal",
        [Description("Reproduce stock Vmatch's left-extension seed shortcut (default false = complete extension); changes only bestPerSeed output for Hamming.")] bool vmatchCompatible = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindApproximateDirectRepeats(sequence, minLength, maxMismatches, maxLength, minSpacing, excludeContained,
                ParseDegenerateReporting(reporting), vmatchCompatible)
            .Select(r => new ApproximateDirectRepeatItem(
                r.FirstPosition, r.SecondPosition, r.Length, r.Mismatches, r.Spacing, r.FirstCopy, r.SecondCopy))
            .ToArray();
        return new FindApproximateDirectRepeatsResult(items);
    }

    [McpServerTool(Name = "find_degenerate_repeats", Title = "Repeats — Degenerate Repeats (Vmatch -h/-e, -p)", ReadOnly = true)]
    [Description("All maximal degenerate repeats with at most k differences (Kurtz et al. 2000 REPuter / Vmatch): distance 'edit' (k-differences, Vmatch -e, default) or 'hamming' (k-mismatches, Vmatch -h); reverseComplement=true gives palindromic repeats (Vmatch -p). Copies may differ in length under edit distance. reporting='bestPerSeed' gives Vmatch's default output (no -allmax: one best match per exact seed by E-value, identity, length); vmatchCompatible=true reproduces stock Vmatch 2.3.1 exactly (its left-extension seed shortcut). Sorted by (firstPosition, secondPosition, firstLength, secondLength, distance).")]
    public static FindDegenerateRepeatsResult FindDegenerateRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum length of each instance (Vmatch -l; default 10, >= 2, > maxDifferences).")] int minLength = 10,
        [Description("Maximum distance k (default 1, >= 1).")] int maxDifferences = 1,
        [Description("'edit' (default, unit-cost edit distance) or 'hamming'.")] string distance = "edit",
        [Description("false (default): direct repeats; true: palindromic / reverse-complement repeats (Vmatch -p).")] bool reverseComplement = false,
        [Description("Maximum length of each instance (default 2147483647 = unbounded).")] int maxLength = int.MaxValue,
        [Description("Minimum spacing = secondPosition - firstPosition - firstLength (default 1; -2147483648 returns the complete Vmatch set).")] int minSpacing = 1,
        [Description("'allMaximal' (default, Vmatch -allmax): every maximal match; 'bestPerSeed': Vmatch's default output, one best match per exact seed by E-value, identity, length (rows may repeat).")] string reporting = "allMaximal",
        [Description("Reproduce stock Vmatch 2.3.1 exactly, including its left-extension seed shortcut that drops some maximal edit-distance matches (default false = definition-complete).")] bool vmatchCompatible = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        var metric = (distance ?? "edit").ToLowerInvariant() switch
        {
            "edit" => global::Seqeron.Genomics.Analysis.ApproximateRepeatDistance.Edit,
            "hamming" => global::Seqeron.Genomics.Analysis.ApproximateRepeatDistance.Hamming,
            _ => throw new ArgumentException("distance must be 'edit' or 'hamming'", nameof(distance)),
        };

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindDegenerateRepeats(sequence, minLength, maxDifferences, metric, reverseComplement, maxLength, minSpacing,
                ParseDegenerateReporting(reporting), vmatchCompatible)
            .Select(r => new DegenerateRepeatItem(
                r.FirstPosition, r.FirstLength, r.SecondPosition, r.SecondLength, r.Distance, r.Spacing,
                r.FirstCopy, r.SecondCopy, r.IsReverseComplement))
            .ToArray();
        return new FindDegenerateRepeatsResult(items);
    }

    private static global::Seqeron.Genomics.Analysis.DegenerateRepeatReporting ParseDegenerateReporting(string? reporting) =>
        (reporting ?? "allMaximal").Trim().ToLowerInvariant() switch
        {
            "allmaximal" or "allmax" or "all" => global::Seqeron.Genomics.Analysis.DegenerateRepeatReporting.AllMaximal,
            "bestperseed" or "best" => global::Seqeron.Genomics.Analysis.DegenerateRepeatReporting.BestPerSeed,
            _ => throw new ArgumentException("reporting must be 'allMaximal' or 'bestPerSeed'", nameof(reporting)),
        };

    [McpServerTool(Name = "find_supermaximal_repeats", Title = "Repeats — Supermaximal Repeats", ReadOnly = true)]
    [Description("Supermaximal repeats (Gusfield 1997 §7.12.1; Vmatch -supermax): maximal repeats not contained in any other maximal repeat, each with all its 0-based occurrences. Only A/C/G/T match. Ordered by first occurrence, then length.")]
    public static FindSupermaximalRepeatsResult FindSupermaximalRepeats(
        [Description("DNA sequence.")] string sequence,
        [Description("Minimum repeat length (default 5, >= 1).")] int minLength = 5)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = global::Seqeron.Genomics.Analysis.RepeatFinder
            .FindSupermaximalRepeats(sequence, minLength)
            .Select(r => new SupermaximalRepeatItem(r.Sequence, r.Length, r.Positions.ToArray()))
            .ToArray();
        return new FindSupermaximalRepeatsResult(items);
    }

    [McpServerTool(Name = "find_approximate_tandem_repeats", Title = "Repeats — Approximate Tandem Repeats (TRF)", ReadOnly = true)]
    [Description("Approximate (imperfect) tandem repeats with the Tandem Repeats Finder model (Benson 1999; trf File Match Mismatch Delta PM PI Minscore MaxPeriod [-l] [-r] [-f]). Defaults = TRF recommended 2 7 7 80 10 50 500. Returns TRF's .dat columns (0-based start, span, period, copies, consensus, % matches / indels, score, base %, entropy) plus the alignment rows and optional flanks. examineUpToMaxPeriodOnly=true examines candidate distances only up to maxPeriod (faster for short periods; recommended weights required) instead of TRF's MAXDISTANCE.")]
    public static FindApproximateTandemRepeatsResult FindApproximateTandemRepeats(
        [Description("Sequence (case-insensitive; any non-A/C/G/T symbol never matches).")] string sequence,
        [Description("Minimum reported period (>= 1, default 1; library option applied after redundancy elimination).")] int minPeriod = 1,
        [Description("TRF MaxPeriod (1-2000, default 500).")] int maxPeriod = 500,
        [Description("TRF Minscore (>= 1, default 50).")] int minScore = 50,
        [Description("TRF Match weight (>= 1, default 2).")] int matchWeight = 2,
        [Description("TRF Mismatch penalty (>= 1, default 7).")] int mismatchPenalty = 7,
        [Description("TRF Delta (indel penalty, >= 1, default 7).")] int indelPenalty = 7,
        [Description("TRF PM, match probability in percent (80 or 75; default 80).")] int matchProbability = 80,
        [Description("TRF PI, indel probability in percent (1-100, default 10).")] int indelProbability = 10,
        [Description("TRF -l: maximum tandem-repeat length in bp (>= 1, default 2000000).")] int maxRepeatLength = 2_000_000,
        [Description("Redundancy elimination (default true; TRF -r turns it off).")] bool eliminateRedundancy = true,
        [Description("TRF -f: flanking-sequence length to report on each side (>= 0, default 0 = none; TRF -f uses 500).")] int flankLength = 0,
        [Description("Examine candidate distances only up to maxPeriod (library legacy mode; default false = TRF MAXDISTANCE). Requires the recommended weights/PM/PI and default -l/-r/-f/table.")] bool examineUpToMaxPeriodOnly = false,
        [Description(ApparentSizeTableDescription)] string? apparentSizeTable = null,
        [Description(ApparentSizeTableKindDescription)] string apparentSizeTableKind = "apparent",
        [Description("Extra output text: 'json' (default, items only), 'dat' (TRF -d data file: program header, Sequence/Parameters block, rows), 'ngs' (TRF -ngs block: @name + rows with 50-bp flanks) or 'html' (TRF repeat-table HTML pages, 120 rows per page, in htmlPages, plus the .N.txt.html alignment pages they link to, in alignmentPages). Rows follow TRF 4.10.0 byte for byte (order, truncation, %.1f/%.2f).")] string format = "json",
        [Description("Sequence description printed in dat/ngs/html output (TRF prints the FASTA header after '>', keeping only its first 199 characters; pass the truncated name for parity; default 'sequence'). Also the HTML file prefix.")] string sequenceName = "sequence")
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        string outputFormat = (format ?? "json").Trim().ToLowerInvariant();
        if (outputFormat is not ("json" or "dat" or "ngs" or "html"))
            throw new ArgumentException("format must be 'json', 'dat', 'ngs' or 'html'", nameof(format));
        ArgumentNullException.ThrowIfNull(sequenceName);
        var table = ParseApparentSizeTable(apparentSizeTable, apparentSizeTableKind);

        IEnumerable<global::Seqeron.Genomics.Analysis.ApproximateTandemRepeatResult> found;
        int reportedCount = 0;
        var parameters = TrfParameters(maxPeriod, minScore, matchWeight, mismatchPenalty, indelPenalty,
            matchProbability, indelProbability, maxRepeatLength, eliminateRedundancy, flankLength) with { ApparentSizeTable = table };
        if (examineUpToMaxPeriodOnly)
        {
            var defaults = global::Seqeron.Genomics.Analysis.TandemRepeatsFinderParameters.Recommended;
            if (matchWeight != defaults.MatchWeight || mismatchPenalty != defaults.MismatchPenalty
                || indelPenalty != defaults.IndelPenalty || matchProbability != defaults.MatchProbability
                || indelProbability != defaults.IndelProbability || maxRepeatLength != defaults.MaxRepeatLength
                || eliminateRedundancy != defaults.EliminateRedundancy || flankLength != defaults.FlankLength
                || table is not null)
                throw new ArgumentException(
                    "examineUpToMaxPeriodOnly uses the TRF recommended weights 2 7 7 80 10, default -l/-r/-f and the exact apparent-size table; leave those parameters at their defaults",
                    nameof(examineUpToMaxPeriodOnly));
            found = global::Seqeron.Genomics.Analysis.RepeatFinder.FindApproximateTandemRepeats(sequence, minPeriod, maxPeriod, minScore);
        }
        else
        {
            found = global::Seqeron.Genomics.Analysis.RepeatFinder.FindApproximateTandemRepeats(sequence, parameters, out reportedCount, minPeriod);
        }

        var repeats = found.ToList();
        int? outputCount = examineUpToMaxPeriodOnly ? null : reportedCount;
        var items = repeats
            .Select(r => new ApproximateTandemRepeatItem(
                r.Start, r.SpanLength, r.Period, r.ConsensusSize, r.Consensus, r.CopyNumber,
                r.PercentMatches, r.PercentIndels, r.AlignmentScore)
            {
                PercentA = r.PercentA,
                PercentC = r.PercentC,
                PercentG = r.PercentG,
                PercentT = r.PercentT,
                Entropy = r.Entropy,
                EntropyTrf = r.EntropyTrf,
                AlignedSequence = r.AlignedSequence,
                AlignedConsensus = r.AlignedConsensus,
                LeftFlank = r.LeftFlank,
                RightFlank = r.RightFlank,
                CopyMatches = r.CopyMatches,
                CopyMismatches = r.CopyMismatches,
                CopyIndels = r.CopyIndels,
                OutputIndex = r.OutputIndex,
                OutputCount = r.OutputCount,
                DetectionPosition = r.DetectionPosition,
                DetectionDistance = r.DetectionDistance,
            })
            .ToArray();

        return outputFormat switch
        {
            "dat" => new FindApproximateTandemRepeatsResult(items)
            {
                Formatted = global::Seqeron.Genomics.Analysis.RepeatFinder.FormatTrfDatFileHeader()
                    + global::Seqeron.Genomics.Analysis.RepeatFinder.FormatTrfDatLines(sequence, repeats, sequenceName, parameters),
            },
            "ngs" => new FindApproximateTandemRepeatsResult(items)
            {
                Formatted = global::Seqeron.Genomics.Analysis.RepeatFinder.FormatTrfDatLines(
                    sequence, repeats, sequenceName, parameters, global::Seqeron.Genomics.Analysis.TrfDatLayout.Ngs),
            },
            "html" => new FindApproximateTandemRepeatsResult(items)
            {
                HtmlPages = global::Seqeron.Genomics.Analysis.RepeatFinder
                    .FormatTrfHtmlTables(sequence, repeats, sequenceName, parameters, sequenceName)
                    .Select(p => new TrfHtmlPageItem(p.FileName, p.Html))
                    .ToArray(),
                AlignmentPages = global::Seqeron.Genomics.Analysis.RepeatFinder
                    .FormatTrfAlignmentPages(sequence, repeats, sequenceName, parameters, sequenceName, outputCount)
                    .Select(p => new TrfHtmlPageItem(p.FileName, p.Html))
                    .ToArray(),
            },
            _ => new FindApproximateTandemRepeatsResult(items),
        };
    }

    private const string ApparentSizeTableDescription =
        "Optional apparent-size table for TRF's apparent-size detection criterion: 2001 comma/space-separated integers for distances d = 0..2000 (entry 0 ignored). Empty = the exact table the library computes. Supplying TRF 4.10.0's own waitdata80/waitdata75 array (tr30dat.c, with apparentSizeTableKind='trfWaitingTimes'; not shipped, AGPL) reproduces TRF's output bit for bit. Applies to the given matchProbability.";

    private const string ApparentSizeTableKindDescription =
        "How apparentSizeTable is expressed: 'apparent' (default; y(d), each in 0..max(d,20)-1) or 'trfWaitingTimes' (TRF waitdata w(d); y = max(d,20) - w - 1).";

    /// <summary>Parses the optional MCP apparent-size table argument (null / blank = exact table).</summary>
    private static int[]? ParseApparentSizeTable(string? table, string? kind)
    {
        if (string.IsNullOrWhiteSpace(table))
            return null;
        var tokens = table.Split([',', ' ', '\t', '\n', '\r', ';'], StringSplitOptions.RemoveEmptyEntries);
        var values = new int[tokens.Length];
        for (int i = 0; i < tokens.Length; i++)
        {
            if (!int.TryParse(tokens[i], System.Globalization.NumberStyles.Integer, System.Globalization.CultureInfo.InvariantCulture, out values[i]))
                throw new ArgumentException($"apparentSizeTable entry '{tokens[i]}' is not an integer", nameof(table));
        }

        return (kind ?? "apparent").Trim().ToLowerInvariant() switch
        {
            "apparent" => values,
            "trfwaitingtimes" => global::Seqeron.Genomics.Analysis.TandemRepeatsFinderParameters.ApparentSizeTableFromWaitingTimes(values),
            _ => throw new ArgumentException("apparentSizeTableKind must be 'apparent' or 'trfWaitingTimes'", nameof(kind)),
        };
    }

    [McpServerTool(Name = "mask_approximate_tandem_repeats", Title = "Repeats — Mask Tandem Repeats (TRF -m)", ReadOnly = true)]
    [Description("TRF masked sequence (trf ... -m): every position inside a reported Tandem Repeats Finder repeat becomes N, or lower case with softMask. Same TRF parameters as find_approximate_tandem_repeats (defaults 2 7 7 80 10 50 500). Positions outside repeats keep the input characters.")]
    public static MaskApproximateTandemRepeatsResult MaskApproximateTandemRepeats(
        [Description("Sequence (case-insensitive; any non-A/C/G/T symbol never matches).")] string sequence,
        [Description("TRF MaxPeriod (1-2000, default 500).")] int maxPeriod = 500,
        [Description("TRF Minscore (>= 1, default 50).")] int minScore = 50,
        [Description("TRF Match weight (>= 1, default 2).")] int matchWeight = 2,
        [Description("TRF Mismatch penalty (>= 1, default 7).")] int mismatchPenalty = 7,
        [Description("TRF Delta (indel penalty, >= 1, default 7).")] int indelPenalty = 7,
        [Description("TRF PM in percent (80 or 75; default 80).")] int matchProbability = 80,
        [Description("TRF PI in percent (1-100, default 10).")] int indelProbability = 10,
        [Description("TRF -l: maximum tandem-repeat length in bp (>= 1, default 2000000).")] int maxRepeatLength = 2_000_000,
        [Description("Redundancy elimination (default true; TRF -r turns it off).")] bool eliminateRedundancy = true,
        [Description("Soft-mask: lower-case repeat positions instead of writing N (default false).")] bool softMask = false,
        [Description(ApparentSizeTableDescription)] string? apparentSizeTable = null,
        [Description(ApparentSizeTableKindDescription)] string apparentSizeTableKind = "apparent")
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var parameters = TrfParameters(maxPeriod, minScore, matchWeight, mismatchPenalty, indelPenalty,
            matchProbability, indelProbability, maxRepeatLength, eliminateRedundancy, 0)
            with { ApparentSizeTable = ParseApparentSizeTable(apparentSizeTable, apparentSizeTableKind) };
        var masked = global::Seqeron.Genomics.Analysis.RepeatFinder.MaskApproximateTandemRepeats(sequence, parameters, softMask);
        return new MaskApproximateTandemRepeatsResult(masked);
    }

    private static global::Seqeron.Genomics.Analysis.TandemRepeatsFinderParameters TrfParameters(
        int maxPeriod, int minScore, int matchWeight, int mismatchPenalty, int indelPenalty,
        int matchProbability, int indelProbability, int maxRepeatLength, bool eliminateRedundancy, int flankLength) =>
        new()
        {
            MatchWeight = matchWeight,
            MismatchPenalty = mismatchPenalty,
            IndelPenalty = indelPenalty,
            MatchProbability = matchProbability,
            IndelProbability = indelProbability,
            MinScore = minScore,
            MaxPeriod = maxPeriod,
            MaxRepeatLength = maxRepeatLength,
            EliminateRedundancy = eliminateRedundancy,
            FlankLength = flankLength,
        };

    [McpServerTool(Name = "tandem_repeat_bernoulli_statistics", Title = "Repeats — TRF Bernoulli Statistics (PM/PI)", ReadOnly = true)]
    [Description("Estimates the Tandem Repeats Finder Bernoulli-model parameters of a tandem-repeat tract (Benson 1999): PM (match probability) and PI (indel probability) between ADJACENT copies, from TRF's wraparound alignment and consensus realignment; equals TRF's % matches / % indels for the same region. Flags whether PM >= expectedMatchProbability.")]
    public static TandemRepeatBernoulliStatisticsResult TandemRepeatBernoulliStatistics(
        [Description("The tandem-repeat tract (>= 2 x period symbols; case-insensitive).")] string repeatTract,
        [Description("Candidate period of the tract (1-2000).")] int period,
        [Description("PM the tract is compared with (default 0.80, Benson 1999).")] double expectedMatchProbability = 0.80)
    {
        if (string.IsNullOrEmpty(repeatTract))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(repeatTract));

        var s = global::Seqeron.Genomics.Analysis.RepeatFinder
            .ComputeBernoulliStatistics(repeatTract, period, expectedMatchProbability);
        return new TandemRepeatBernoulliStatisticsResult(
            s.Period, s.AdjacentCopyPairs, s.BernoulliTrials, s.Matches, s.Mismatches, s.Indels,
            s.MatchProbability, s.IndelProbability, s.PercentMatches, s.PercentIndels,
            s.ExpectedMatches, s.MeetsExpectedMatchProbability);
    }

    [McpServerTool(Name = "standardize_repeat_motif", Title = "Repeats — Canonical / Standard Motif", ReadOnly = true)]
    [Description("Repeat-motif standardization: the MISA repeat-type class (misa.pl .statistics 'considering sequence complementary', e.g. CA -> AC/GT) and the Krait standard motif at level 0-4 (Du et al. 2018: 0 = motif, 1 = + rotations, 2 = + reverse-complement rotations (default; the MISA grouping), 3 = + complement, 4 = + reverse).")]
    public static StandardizeRepeatMotifResult StandardizeRepeatMotif(
        [Description("Repeat unit of A/C/G/T (case-insensitive).")] string motif,
        [Description("Krait standardization level 0-4 (default 2).")] int level = 2)
    {
        if (string.IsNullOrEmpty(motif))
            throw new ArgumentException("Motif cannot be null or empty", nameof(motif));

        var canonical = global::Seqeron.Genomics.Analysis.RepeatFinder.GetCanonicalMotifClass(motif);
        var standard = global::Seqeron.Genomics.Analysis.RepeatFinder.GetStandardMotif(motif, level);
        return new StandardizeRepeatMotifResult(canonical, standard, level);
    }

    #endregion

    #region MotifFinder

    [McpServerTool(Name = "find_exact_motif", Title = "Motifs — Exact Match (DNA)", ReadOnly = true)]
    [Description("Exact-match motif positions in a DNA sequence via suffix tree.")]
    public static MotifPositionsResult FindExactMotif(
        [Description("DNA sequence to search.")] string sequence,
        [Description("Motif pattern.")] string motif)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        if (string.IsNullOrEmpty(motif))
            throw new ArgumentException("Motif cannot be null or empty", nameof(motif));

        var positions = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindExactMotif(dna, motif)
            .ToArray();
        return new MotifPositionsResult(positions);
    }

    [McpServerTool(Name = "find_degenerate_motif", Title = "Motifs — Degenerate (IUPAC)", ReadOnly = true)]
    [Description("Motif search with IUPAC ambiguity codes (N, R, Y, S, W, K, M, B, D, H, V) in the motif. The sequence may carry IUPAC codes too (case-insensitive) but is matched literally, as Biopython Bio.SeqUtils.nt_search: a sequence N or other ambiguity code matches no motif position, not even a motif N.")]
    public static FindDegenerateMotifResult FindDegenerateMotif(
        [Description("DNA sequence: A/C/G/T plus IUPAC ambiguity codes (case-insensitive); ambiguity codes in the sequence never match.")] string sequence,
        [Description("IUPAC motif pattern.")] string motif)
    {
        // Review 2026-09 register R11 (B05): the sequence is no longer forced through the ACGT-only
        // DnaSequence, so an N-containing contig is scanned instead of rejected. Pure-ACGT input takes the
        // same ScanDegenerate path over the same upper-cased string as before (identical output); a
        // character outside the 15 IUPAC DNA codes is still rejected, with its symbol and position.
        RequireIupacDnaSymbols(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindDegenerateMotif(sequence, motif ?? string.Empty, CancellationToken.None)
            .Select(m => new MotifMatchItem(m.Position, m.MatchedSequence, m.Pattern, m.Score))
            .ToArray();
        return new FindDegenerateMotifResult(items);
    }

    [McpServerTool(Name = "create_pwm", Title = "Motifs — Build PWM", ReadOnly = true)]
    [Description("Build a log-odds Position Weight Matrix (4×L; rows A,C,G,T) from aligned, equal-length DNA sequences (Biopython counts.normalize(pseudocounts).log_odds(background)): scalar pseudocount, per-base pseudocounts, or JASPAR pseudocounts √N·q[b]; optional background.")]
    public static PwmResult CreatePwm(
        [Description("Aligned DNA sequences of equal length.")] string[] sequences,
        [Description("Pseudocount added to every cell (default 0.25); ignored when pseudocounts or jasparPseudocounts is given.")] double pseudocount = 0.25,
        [Description("Optional per-base pseudocounts A,C,G,T (finite, >= 0).")] double[]? pseudocounts = null,
        [Description("Optional background probabilities A,C,G,T (normalised; uniform when omitted).")] double[]? background = null,
        [Description("Use the JASPAR pseudocounts √N·q[b] (Biopython Bio.motifs.jaspar.calculate_pseudocounts) against the background (default false).")] bool jasparPseudocounts = false)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required.", nameof(sequences));
        if (pseudocount < 0)
            throw new ArgumentOutOfRangeException(nameof(pseudocount), "Pseudocount must be non-negative.");
        if (pseudocounts is not null && pseudocounts.Length != 4)
            throw new ArgumentException("pseudocounts must have 4 values (A,C,G,T).", nameof(pseudocounts));
        if (pseudocounts is not null && jasparPseudocounts)
            throw new ArgumentException("Give either pseudocounts or jasparPseudocounts, not both.", nameof(pseudocounts));
        if (background is not null && background.Length != 4)
            throw new ArgumentException("Background must have 4 values (A,C,G,T).", nameof(background));

        global::Seqeron.Genomics.Analysis.PositionWeightMatrix pwm;
        if (jasparPseudocounts)
            pwm = global::Seqeron.Genomics.Analysis.MotifFinder.CreatePwmWithJasparPseudocounts(sequences, background);
        else if (pseudocounts is not null)
            pwm = global::Seqeron.Genomics.Analysis.MotifFinder.CreatePwm(sequences, pseudocounts, background);
        else if (background is not null)
            pwm = global::Seqeron.Genomics.Analysis.MotifFinder.CreatePwm(sequences, pseudocount, background);
        else
            pwm = global::Seqeron.Genomics.Analysis.MotifFinder.CreatePwm(sequences, pseudocount);
        var jagged = MatrixToJagged(pwm.Matrix, 4, pwm.Length);
        return new PwmResult(jagged, pwm.Length, pwm.Consensus, pwm.MaxScore, pwm.MinScore);
    }

    [McpServerTool(Name = "scan_with_pwm", Title = "Motifs — Scan with PWM", ReadOnly = true)]
    [Description("Scan a DNA sequence with a 4×L Position Weight Matrix; rows = A,C,G,T. Returns matches scoring at or above threshold.")]
    public static ScanWithPwmResult ScanWithPwm(
        [Description("DNA sequence to scan.")] string sequence,
        [Description("Position Weight Matrix: matrix is jagged 4×L (rows A,C,G,T), length is L.")] PwmInput pwm,
        [Description("Minimum score threshold (default 0.0).")] double threshold = 0.0)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        ArgumentNullException.ThrowIfNull(pwm);
        var matrix2d = JaggedToMatrix(pwm.Matrix, 4, pwm.Length);
        var pwmObj = new global::Seqeron.Genomics.Analysis.PositionWeightMatrix(matrix2d, pwm.Length);
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .ScanWithPwm(dna, pwmObj, threshold)
            .Select(m => new MotifMatchItem(m.Position, m.MatchedSequence, m.Pattern, m.Score))
            .ToArray();
        return new ScanWithPwmResult(items);
    }

    [McpServerTool(Name = "generate_consensus", Title = "Motifs — IUPAC Consensus", ReadOnly = true)]
    [Description("IUPAC consensus sequence from aligned equal-length DNA sequences: bases above the per-position inclusion threshold (default >25%) form the NC-IUB symbol; if none passes, the tied most frequent bases.")]
    public static ConsensusResult GenerateConsensus(
        [Description("Aligned DNA sequences of equal length.")] string[] sequences,
        [Description("Per-base inclusion threshold in [0, 1]: a base is included when its count is strictly greater than threshold × n (default 0.25).")] double inclusionThreshold = 0.25)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (double.IsNaN(inclusionThreshold) || inclusionThreshold < 0 || inclusionThreshold > 1)
            throw new ArgumentOutOfRangeException(nameof(inclusionThreshold), "inclusionThreshold must be in [0, 1].");

        var consensus = inclusionThreshold == 0.25
            ? global::Seqeron.Genomics.Analysis.MotifFinder.GenerateConsensus(sequences)
            : global::Seqeron.Genomics.Analysis.MotifFinder.GenerateConsensus(sequences, inclusionThreshold);
        return new ConsensusResult(consensus);
    }

    [McpServerTool(Name = "discover_motifs", Title = "Motifs — De Novo Discovery", ReadOnly = true)]
    [Description("Overrepresented k-mers (de novo motif discovery) in a DNA sequence.")]
    public static DiscoverMotifsResult DiscoverMotifs(
        [Description("DNA sequence.")] string sequence,
        [Description("k-mer length (default 6).")] int k = 6,
        [Description("Minimum occurrence count (default 2).")] int minCount = 2)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .DiscoverMotifs(dna, k, minCount)
            .Select(m => new DiscoveredMotifItem(m.Sequence, m.Count, m.Positions.ToArray(), m.Enrichment))
            .ToArray();
        return new DiscoverMotifsResult(items);
    }

    [McpServerTool(Name = "find_shared_motifs", Title = "Motifs — Shared Across Sequences", ReadOnly = true)]
    [Description("k-mers present in at least minSequences of the input DNA sequences.")]
    public static FindSharedMotifsResult FindSharedMotifs(
        [Description("DNA sequences.")] string[] sequences,
        [Description("k-mer length (default 6).")] int k = 6,
        [Description("Minimum sequences containing the motif (default 2).")] int minSequences = 2)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));

        var dnaList = sequences
            .Select(s => RequireDna(s, nameof(sequences)))
            .ToList();
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindSharedMotifs(dnaList, k, minSequences)
            .Select(m => new SharedMotifItem(m.Sequence, m.SequenceIndices.ToArray(), m.Prevalence))
            .ToArray();
        return new FindSharedMotifsResult(items);
    }

    [McpServerTool(Name = "find_regulatory_elements", Title = "Motifs — Regulatory Elements", ReadOnly = true)]
    [Description("Scan for built-in regulatory motifs (TATA, CAAT, GC-box, Kozak, Shine-Dalgarno, poly(A), E-box, AP-1, NF-κB, CREB).")]
    public static FindRegulatoryElementsResult FindRegulatoryElements(
        [Description("DNA sequence.")] string sequence)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindRegulatoryElements(dna)
            .Select(r => new RegulatoryElementItem(r.Name, r.Position, r.Sequence, r.Pattern, r.Description))
            .ToArray();
        return new FindRegulatoryElementsResult(items);
    }

    [McpServerTool(Name = "generate_cavener_consensus", Title = "Motifs — Cavener Degenerate Consensus", ReadOnly = true)]
    [Description("Degenerate IUPAC consensus of aligned equal-length DNA sequences by the Cavener (1987) rules (TRANSFAC / Biopython degenerate_consensus): single base if > 50% and > 2× the second; else two-base code if the top two exceed 75%; else three-base code if the fourth base is absent; else N.")]
    public static ConsensusResult GenerateCavenerConsensus(
        [Description("Aligned DNA sequences of equal length over A/C/G/T (case-insensitive, no gaps).")] string[] sequences)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));

        var consensus = global::Seqeron.Genomics.Analysis.MotifFinder
            .GenerateCavenerConsensus(sequences);
        return new ConsensusResult(consensus);
    }

    [McpServerTool(Name = "generate_emboss_consensus", Title = "Motifs — EMBOSS cons Consensus", ReadOnly = true)]
    [Description("Scoring-matrix plurality consensus of an alignment, identical to EMBOSS 6.6.0 'cons' (EDNAFULL for nucleotides, EBLOSUM62 for proteins; N/X where no residue reaches the plurality; lower case at or below setcase). Gaps '-', '.', '~' allowed. residueType 'auto' decides the type from the first sequence like cons; padRaggedRows pads shorter rows with trailing gaps like cons (ajSeqsetFill).")]
    public static ConsensusResult GenerateEmbossConsensus(
        [Description("At least two aligned sequences (DNA or protein); equal length unless padRaggedRows.")] string[] sequences,
        [Description("Residue type: 'nucleotide' (default, EDNAFULL, no-consensus N), 'protein' (EBLOSUM62, no-consensus X) or 'auto' (decided from the first sequence as the cons program does).")] string residueType = "nucleotide",
        [Description("Minimum positive-match weight for a consensus residue (cons -plurality); default half the total sequence weight.")] double? plurality = null,
        [Description("Required number of identical residues at a position (cons -identity, default 0 = off).")] int identity = 0,
        [Description("Positive-match weight at or below which the residue is written in lower case (cons -setcase); default half the total sequence weight.")] double? setcase = null,
        [Description("Optional per-sequence weights (one per sequence, finite, >= 0; default 1.0 each).")] double[]? weights = null,
        [Description("Pad rows shorter than the longest with trailing '-' gaps (cons ajSeqsetFill) instead of rejecting unequal lengths (default false).")] bool padRaggedRows = false)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length < 2)
            throw new ArgumentException("At least two sequences are required", nameof(sequences));
        var type = (residueType ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "nucleotide" => global::Seqeron.Genomics.Analysis.ConsensusResidueType.Nucleotide,
            "protein" => global::Seqeron.Genomics.Analysis.ConsensusResidueType.Protein,
            "auto" => global::Seqeron.Genomics.Analysis.ConsensusResidueType.Auto,
            _ => throw new ArgumentException("residueType must be 'nucleotide', 'protein' or 'auto'", nameof(residueType)),
        };

        var consensus = global::Seqeron.Genomics.Analysis.MotifFinder.GenerateEmbossConsensus(
            sequences, padRaggedRows, type, (float?)plurality, identity, (float?)setcase,
            weights?.Select(w => (float)w).ToArray());
        return new ConsensusResult(consensus);
    }

    [McpServerTool(Name = "generate_decipher_consensus", Title = "Motifs — DECIPHER Consensus", ReadOnly = true)]
    [Description("Consensus with Bioconductor DECIPHER ConsensusSequence semantics (DNA, RNA or protein): at each position the least frequent characters are dropped while they represent less than 'threshold' of the sequences and the rest are encoded with an IUPAC degeneracy code (DNA/RNA) or B/Z/J/X (protein); noConsensusChar where the consensus carries less than minInformation. Gaps '-'/'.', masks '+'.")]
    public static ConsensusResult GenerateDecipherConsensus(
        [Description("Aligned sequences (unequal lengths allowed, as in DECIPHER).")] string[] sequences,
        [Description("Sequence type: 'dna' (default), 'rna' or 'protein'.")] string sequenceType = "dna",
        [Description("Fraction of sequence information that may be lost at a position, in [0, 1) (default 0.05).")] double threshold = 0.05,
        [Description("Split IUPAC degeneracy codes between their residues (default true).")] bool ambiguity = true,
        [Description("Single character from the alphabet for positions without consensus (default '+').")] string noConsensusChar = "+",
        [Description("Minimum fraction of information in (0, 1]; default 1 - threshold.")] double? minInformation = null,
        [Description("DECIPHER includeNonLetters (default false: gaps/masks are counted; true: they are left out, as DECIPHER's own examples show).")] bool includeNonLetters = false,
        [Description("Count leading/trailing gaps (default false).")] bool includeTerminalGaps = false)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (noConsensusChar is null || noConsensusChar.Length != 1)
            throw new ArgumentException("noConsensusChar must be exactly one character", nameof(noConsensusChar));
        var type = (sequenceType ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "dna" => global::Seqeron.Genomics.Analysis.DecipherSequenceType.Dna,
            "rna" => global::Seqeron.Genomics.Analysis.DecipherSequenceType.Rna,
            "protein" or "aa" => global::Seqeron.Genomics.Analysis.DecipherSequenceType.AminoAcid,
            _ => throw new ArgumentException("sequenceType must be 'dna', 'rna' or 'protein'", nameof(sequenceType)),
        };

        var consensus = global::Seqeron.Genomics.Analysis.MotifFinder.GenerateDecipherConsensus(
            sequences, type, threshold, ambiguity, noConsensusChar[0], minInformation,
            includeNonLetters, includeTerminalGaps);
        return new ConsensusResult(consensus);
    }

    [McpServerTool(Name = "generate_dumb_consensus", Title = "Motifs — Majority (dumb) Consensus", ReadOnly = true)]
    [Description("Majority-threshold consensus with Biopython SummaryInfo.dumb_consensus semantics: per column the most frequent non-gap residue is emitted if it is unique and its fraction of the non-gap residues is >= threshold, otherwise the ambiguous symbol. Any alphabet, case-sensitive.")]
    public static ConsensusResult GenerateDumbConsensus(
        [Description("Aligned sequences of equal length.")] string[] sequences,
        [Description("Required fraction of non-gap residues (Biopython default 0.7).")] double threshold = 0.7,
        [Description("Single-character symbol for columns without consensus (default 'X').")] string ambiguous = "X",
        [Description("When true, a column with a single non-gap residue gives the ambiguous symbol (default false).")] bool requireMultiple = false)
    {
        RequireItems(sequences);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (ambiguous is null || ambiguous.Length != 1)
            throw new ArgumentException("Ambiguous must be exactly one character", nameof(ambiguous));
        if (double.IsNaN(threshold))
            throw new ArgumentOutOfRangeException(nameof(threshold), "Threshold cannot be NaN.");

        var consensus = global::Seqeron.Genomics.Analysis.MotifFinder
            .GenerateDumbConsensus(sequences, threshold, ambiguous[0], requireMultiple);
        return new ConsensusResult(consensus);
    }

    [McpServerTool(Name = "scan_with_pwm_both_strands", Title = "Motifs — Scan with PWM (Both Strands)", ReadOnly = true)]
    [Description("Scan both strands of a DNA sequence with a 4×L PWM (rows A,C,G,T), as Biopython pssm.search(both=True): minus strand scored with the reverse-complement PWM over the same windows. Returns hits with score >= threshold, ordered by forward window start, '+' before '-'.")]
    public static ScanWithPwmBothStrandsResult ScanWithPwmBothStrands(
        [Description("DNA sequence to scan.")] string sequence,
        [Description("Position Weight Matrix: matrix is jagged 4×L (rows A,C,G,T), length is L.")] PwmInput pwm,
        [Description("Minimum score threshold (inclusive, default 0.0).")] double threshold = 0.0)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var pwmObj = RequirePwm(pwm);
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .ScanWithPwmBothStrands(dna, pwmObj, threshold)
            .Select(m => new PwmStrandMatchItem(m.Position, m.BiopythonPosition, m.Strand.ToString(), m.MatchedSequence, m.Pattern, m.Score))
            .ToArray();
        return new ScanWithPwmBothStrandsResult(items);
    }

    [McpServerTool(Name = "pwm_score_thresholds", Title = "Motifs — PWM Score Thresholds", ReadOnly = true)]
    [Description("Score thresholds of a PWM from its discretised score distribution (Biopython Bio.motifs.thresholds.ScoreDistribution): background false-positive-rate threshold, motif false-negative-rate threshold, balanced threshold (FNR = FPR × rateProportion) and the patser threshold (log2 FPR = −information content).")]
    public static PwmScoreThresholdsResult PwmScoreThresholds(
        [Description("Position Weight Matrix: matrix is jagged 4×L (rows A,C,G,T), finite cells, length is L.")] PwmInput pwm,
        [Description("Optional background probabilities A,C,G,T (uniform when omitted).")] double[]? background = null,
        [Description("Grid points per motif position (Biopython default 1000).")] int precision = 1000,
        [Description("Target background false-positive rate in [0,1] (default 0.01).")] double fpr = 0.01,
        [Description("Target motif false-negative rate in [0,1] (default 0.1).")] double fnr = 0.1,
        [Description("Balanced threshold rate proportion FNR/FPR (default 1.0).")] double rateProportion = 1.0)
    {
        var pwmObj = RequirePwm(pwm);
        if (pwmObj.Matrix.Cast<double>().Any(w => !double.IsFinite(w)))
            throw new ArgumentException("PWM cells must be finite.", nameof(pwm));
        if (background is not null && background.Length != 4)
            throw new ArgumentException("Background must have 4 values (A,C,G,T).", nameof(background));
        if (precision < 1)
            throw new ArgumentOutOfRangeException(nameof(precision), "Precision must be >= 1.");
        RequireRates(fpr, fnr);

        return ToThresholdsResult(pwmObj.ScoreDistribution(background, precision), fpr, fnr, rateProportion);
    }

    [McpServerTool(Name = "pwm_score_pvalue", Title = "Motifs — Exact PWM Score P-value", ReadOnly = true)]
    [Description("Exact p-value of a PWM score, P(S >= score) for a random background word, or the exact score threshold of a p-value (smallest word score t with P(S >= t) <= pValue) — Touzet & Varré 2007 TFM-Pvalue successive refinement of integer-rounded matrices, with the undecided band resolved by enumeration. Background: i.i.d. (background) or an order-m Markov chain from an RSAT (m+1)-mer frequency table (markovFrequencies; MACRO-APE-style DP over score × last m letters). Optional TFM-Pvalue search options (initialGranularity, maxGranularity, decreaseFactor), work budgets and an exhaustive mode that always returns an exact value. Give exactly one of score / pValue.")]
    public static PwmScorePValueResult PwmScorePValue(
        [Description("Position Weight Matrix: matrix is jagged 4×L (rows A,C,G,T), finite cells, length is L.")] PwmInput pwm,
        [Description("Score threshold: returns P(S >= score). Omit when pValue is given.")] double? score = null,
        [Description("Target p-value in [0,1]: returns the exact score threshold. Omit when score is given.")] double? pValue = null,
        [Description("Optional i.i.d. background probabilities A,C,G,T (uniform when omitted). Not with markovFrequencies.")] double[]? background = null,
        [Description("Optional Markov background: (m+1)-mer -> frequency table (RSAT -bgfile oligos format; order m = word length - 1, <= 10), word probability P(prefix)·∏P(b | last m letters).")] Dictionary<string, double>? markovFrequencies = null,
        [Description("RSAT pseudo-frequency in [0,1] for markovFrequencies (default 0.01).")] double markovPseudoFrequency = 0.01,
        [Description("markovFrequencies are strand-insensitive pair frequencies (RSAT 2str; default false).")] bool markovStrandInsensitive = false,
        [Description("TFM-Pvalue initial granularity (rounding step of the first integer matrix, default 0.1).")] double initialGranularity = 0.1,
        [Description("TFM-Pvalue maximal (finest) granularity; omitted = limited only by g·Σmax|W| <= 2^40.")] double? maxGranularity = null,
        [Description("TFM-Pvalue granularity decrease factor between refinements (> 1, default 10).")] double decreaseFactor = 10,
        [Description("Maximum DP states per column before a scale is abandoned (default 2097152 = 2^21).")] int maxStates = 1 << 21,
        [Description("Maximum size of an exact suffix-score set used for pruning (default 1048576 = 2^20).")] int maxSuffixSet = 1 << 20,
        [Description("Exhaustive mode: resolve an unresolved band by unbounded enumeration, so the result is always exact (default false).")] bool exhaustive = false)
    {
        RequireItems(markovFrequencies);
        var pwmObj = RequirePwm(pwm);
        if (pwmObj.Matrix.Cast<double>().Any(w => !double.IsFinite(w)))
            throw new ArgumentException("PWM cells must be finite.", nameof(pwm));
        if (background is not null && background.Length != 4)
            throw new ArgumentException("Background must have 4 values (A,C,G,T).", nameof(background));
        if (background is not null && markovFrequencies is not null)
            throw new ArgumentException("Give either background or markovFrequencies, not both.", nameof(markovFrequencies));
        RequireScoreOrPValue(score, pValue);
        var options = PValueOptions(initialGranularity, maxGranularity, decreaseFactor, maxStates, maxSuffixSet, exhaustive);

        global::Seqeron.Genomics.Analysis.PwmPValueResult r;
        if (markovFrequencies is not null)
        {
            if (markovFrequencies.Count == 0)
                throw new ArgumentException("markovFrequencies must not be empty.", nameof(markovFrequencies));
            var model = global::Seqeron.Genomics.Analysis.OligoBackgroundModel.MarkovFromOligoFrequencies(
                markovFrequencies, markovPseudoFrequency, markovStrandInsensitive);
            r = score.HasValue
                ? global::Seqeron.Genomics.Analysis.MotifFinder.PwmMarkovScorePValue(pwmObj, score.Value, model, options)
                : global::Seqeron.Genomics.Analysis.MotifFinder.PwmMarkovScoreThresholdForPValue(pwmObj, pValue!.Value, model, options);
        }
        else
        {
            r = score.HasValue
                ? global::Seqeron.Genomics.Analysis.MotifFinder.PwmScorePValue(pwmObj, score.Value, background, options)
                : global::Seqeron.Genomics.Analysis.MotifFinder.PwmScoreThresholdForPValue(pwmObj, pValue!.Value, background, options);
        }

        return ToPValueResult(r);
    }

    private static void RequireRates(double fpr, double fnr)
    {
        if (!(fpr >= 0 && fpr <= 1))
            throw new ArgumentOutOfRangeException(nameof(fpr), "fpr must be in [0, 1].");
        if (!(fnr >= 0 && fnr <= 1))
            throw new ArgumentOutOfRangeException(nameof(fnr), "fnr must be in [0, 1].");
    }

    // DNA and any-alphabet thresholds share one DTO mapping (MotifFinder's PwmScoreDistribution).
    private static PwmScoreThresholdsResult ToThresholdsResult(
        global::Seqeron.Genomics.Analysis.PwmScoreDistribution d, double fpr, double fnr, double rateProportion)
    {
        double balanced = d.ThresholdBalanced(rateProportion, out double balancedRate);
        return new PwmScoreThresholdsResult(
            d.MinScore, d.Step, d.PointCount, d.MeanScore,
            d.ThresholdFpr(fpr), d.ThresholdFnr(fnr), balanced, balancedRate, d.ThresholdPatser());
    }

    private static void RequireScoreOrPValue(double? score, double? pValue)
    {
        if (score.HasValue == pValue.HasValue)
            throw new ArgumentException("Give exactly one of score or pValue.", nameof(score));
        if (score.HasValue && !double.IsFinite(score.Value))
            throw new ArgumentOutOfRangeException(nameof(score), "Score must be finite.");
        if (pValue.HasValue && !(pValue.Value >= 0 && pValue.Value <= 1))
            throw new ArgumentOutOfRangeException(nameof(pValue), "pValue must be in [0, 1].");
    }

    private static global::Seqeron.Genomics.Analysis.PwmPValueOptions PValueOptions(
        double initialGranularity, double? maxGranularity, double decreaseFactor, int maxStates, int maxSuffixSet, bool exhaustive)
        => new()
        {
            InitialGranularity = initialGranularity,
            MaxGranularity = maxGranularity,
            DecreaseFactor = decreaseFactor,
            MaxStates = maxStates,
            MaxSuffixSet = maxSuffixSet,
            Exhaustive = exhaustive,
        };

    private static PwmScorePValueResult ToPValueResult(global::Seqeron.Genomics.Analysis.PwmPValueResult r)
    {
        bool aboveMax = double.IsPositiveInfinity(r.Score);
        return new PwmScorePValueResult(aboveMax ? null : r.Score, aboveMax, r.PValue,
            r.PValueLowerBound, r.PValueUpperBound, r.IsExact, r.Granularity);
    }

    [McpServerTool(Name = "alphabet_pwm_score_pvalue", Title = "Motifs — Exact PWM P-value (Any Alphabet / Protein)", ReadOnly = true)]
    [Description("Build a PWM over an arbitrary alphabet (protein, RNA, …) from aligned instances (as create_alphabet_pwm; use a positive pseudocount so every cell is finite) and return the exact p-value of a score, P(S >= score) for a random i.i.d. background word, or the exact score threshold of a p-value (smallest word score t with P(S >= t) <= pValue) — the Touzet & Varré 2007 TFM-Pvalue engine of pwm_score_pvalue with K rows. Give exactly one of score / pValue.")]
    public static PwmScorePValueResult AlphabetPwmScorePValue(
        [Description("Aligned instances of equal length that define the motif.")] string[] sequences,
        [Description("Alphabet in row order, distinct symbols ignoring case (e.g. ACDEFGHIKLMNPQRSTVWY).")] string alphabet,
        [Description("Score threshold: returns P(S >= score). Omit when pValue is given.")] double? score = null,
        [Description("Target p-value in [0,1]: returns the exact score threshold. Omit when score is given.")] double? pValue = null,
        [Description("Pseudocount per cell (default 0.5; must make every cell finite); ignored when pseudocounts is given.")] double pseudocount = 0.5,
        [Description("Optional per-symbol pseudocounts in alphabet order.")] double[]? pseudocounts = null,
        [Description("Optional background in alphabet order (log-odds and word distribution; uniform when omitted).")] double[]? background = null,
        [Description("Skip symbols outside the alphabet when counting the instances (default false).")] bool ignoreUnknownSymbols = false,
        [Description("TFM-Pvalue initial granularity (default 0.1).")] double initialGranularity = 0.1,
        [Description("TFM-Pvalue maximal (finest) granularity; omitted = limited only by g·Σmax|W| <= 2^40.")] double? maxGranularity = null,
        [Description("Granularity decrease factor (> 1, default 10).")] double decreaseFactor = 10,
        [Description("Maximum DP states per column (default 2^21).")] int maxStates = 1 << 21,
        [Description("Maximum suffix-score set size (default 2^20).")] int maxSuffixSet = 1 << 20,
        [Description("Exhaustive mode: always exact (default false).")] bool exhaustive = false)
    {
        RequireItems(sequences);
        var pwm = BuildAlphabetPwm(sequences, alphabet, pseudocount, pseudocounts, background, ignoreUnknownSymbols);
        if (pwm.GetMatrix().Cast<double>().Any(w => !double.IsFinite(w)))
            throw new ArgumentException("PWM cells must be finite: use a positive pseudocount.", nameof(pseudocount));
        RequireScoreOrPValue(score, pValue);
        var options = PValueOptions(initialGranularity, maxGranularity, decreaseFactor, maxStates, maxSuffixSet, exhaustive);
        var r = score.HasValue
            ? global::Seqeron.Genomics.Analysis.MotifFinder.AlphabetPwmScorePValue(pwm, score.Value, background, options)
            : global::Seqeron.Genomics.Analysis.MotifFinder.AlphabetPwmScoreThresholdForPValue(pwm, pValue!.Value, background, options);
        return ToPValueResult(r);
    }

    [McpServerTool(Name = "alphabet_pwm_score_thresholds", Title = "Motifs — PWM Score Thresholds (Any Alphabet / Protein)", ReadOnly = true)]
    [Description("Build a PWM over an arbitrary alphabet (protein, RNA, …) from aligned instances (as create_alphabet_pwm; positive pseudocount) and return the score thresholds of its discretised score distribution — Biopython pssm.distribution(background, precision) (Bio.motifs.thresholds.ScoreDistribution, which iterates the PSSM's own alphabet): background false-positive-rate, motif false-negative-rate, balanced (FNR = FPR × rateProportion) and patser thresholds.")]
    public static PwmScoreThresholdsResult AlphabetPwmScoreThresholds(
        [Description("Aligned instances of equal length that define the motif.")] string[] sequences,
        [Description("Alphabet in row order, distinct symbols ignoring case (e.g. ACDEFGHIKLMNPQRSTVWY).")] string alphabet,
        [Description("Pseudocount per cell (default 0.5; must make every cell finite); ignored when pseudocounts is given.")] double pseudocount = 0.5,
        [Description("Optional per-symbol pseudocounts in alphabet order.")] double[]? pseudocounts = null,
        [Description("Optional background in alphabet order (uniform when omitted).")] double[]? background = null,
        [Description("Skip symbols outside the alphabet when counting the instances (default false).")] bool ignoreUnknownSymbols = false,
        [Description("Grid points per motif position (Biopython default 1000).")] int precision = 1000,
        [Description("Target background false-positive rate in [0,1] (default 0.01).")] double fpr = 0.01,
        [Description("Target motif false-negative rate in [0,1] (default 0.1).")] double fnr = 0.1,
        [Description("Balanced threshold rate proportion FNR/FPR (default 1.0).")] double rateProportion = 1.0)
    {
        RequireItems(sequences);
        var pwm = BuildAlphabetPwm(sequences, alphabet, pseudocount, pseudocounts, background, ignoreUnknownSymbols);
        if (pwm.GetMatrix().Cast<double>().Any(w => !double.IsFinite(w)))
            throw new ArgumentException("PWM cells must be finite: use a positive pseudocount.", nameof(pseudocount));
        if (precision < 1)
            throw new ArgumentOutOfRangeException(nameof(precision), "Precision must be >= 1.");
        RequireRates(fpr, fnr);

        return ToThresholdsResult(pwm.ScoreDistribution(background, precision), fpr, fnr, rateProportion);
    }

    [McpServerTool(Name = "find_promoter_elements_by_matrix", Title = "Motifs — Promoter Elements (Bucher Matrices)", ReadOnly = true)]
    [Description("Scan a DNA sequence with the four Bucher (1990) promoter weight matrices (TATA box, cap/Inr, CCAAT box, GC box). cutoff \"fpr\" (default): JASPAR POLII log2-odds matrices (POL012.1, POL002.1, POL004.1, POL003.1) at the score threshold with the given background false-positive rate. cutoff \"native\": Bucher's own weight matrices and optimised cut-offs from the EPD promoter-element pages (TATA -8.16, cap -3.75, CCAAT -4.54, GC -4.90; hits with score >= cut-off, as EPD SSA FindM), optionally restricted to EPD's preferred region relative to a given TSS. CCAAT and GC boxes optionally on both strands.")]
    public static FindPromoterElementsByMatrixResult FindPromoterElementsByMatrix(
        [Description("DNA sequence.")] string sequence,
        [Description("Background false-positive rate per window and strand, in [0,1] (default 0.001; cutoff \"fpr\" only).")] double falsePositiveRate = 0.001,
        [Description("Scan the orientation-independent CCAAT / GC boxes on both strands (default true).")] bool bothStrands = true,
        [Description("Threshold rule: \"fpr\" (default, JASPAR log2-odds at the false-positive rate) or \"native\" (Bucher's native weights and optimised cut-offs, EPD).")] string cutoff = "fpr",
        [Description("Optional 0-based index of the transcription start site (+1 nucleotide) for cutoff \"native\": keep only hits in EPD's preferred region (TATA position 0 in -36..-20, cap +1..+5, CCAAT whole motif in -212..-57, GC position 0 in -164..+1; TSS = +1, no 0).")] int? transcriptionStartSite = null)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        bool native = (cutoff ?? "fpr").Trim().ToLowerInvariant() switch
        {
            "fpr" => false,
            "native" => true,
            _ => throw new ArgumentException("cutoff must be \"fpr\" or \"native\".", nameof(cutoff)),
        };
        if (!native && transcriptionStartSite is not null)
            throw new ArgumentException("transcriptionStartSite requires cutoff \"native\".", nameof(transcriptionStartSite));
        if (!(falsePositiveRate >= 0 && falsePositiveRate <= 1))
            throw new ArgumentOutOfRangeException(nameof(falsePositiveRate), "falsePositiveRate must be in [0, 1].");

        IEnumerable<global::Seqeron.Genomics.Analysis.PromoterMatrixHit> hits;
        if (!native)
            hits = global::Seqeron.Genomics.Analysis.MotifFinder.FindPromoterElementsByMatrix(dna, falsePositiveRate, bothStrands);
        else if (transcriptionStartSite is int tss)
            hits = global::Seqeron.Genomics.Analysis.MotifFinder.FindPromoterElementsByNativeCutoff(dna, tss, bothStrands);
        else
            hits = global::Seqeron.Genomics.Analysis.MotifFinder.FindPromoterElementsByNativeCutoff(dna, bothStrands);
        var items = hits
            .Select(h => new PromoterMatrixHitItem(h.Name, h.MatrixId, h.Position, h.Strand.ToString(), h.Sequence, h.Score, h.Threshold))
            .ToArray();
        return new FindPromoterElementsByMatrixResult(items);
    }

    private static global::Seqeron.Genomics.Analysis.AlphabetPositionWeightMatrix BuildAlphabetPwm(
        string[] sequences, string alphabet, double pseudocount, double[]? pseudocounts, double[]? background, bool ignoreUnknownSymbols)
    {
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required.", nameof(sequences));
        if (string.IsNullOrEmpty(alphabet))
            throw new ArgumentException("Alphabet is required (e.g. ACDEFGHIKLMNPQRSTVWY).", nameof(alphabet));
        if (pseudocounts is not null && pseudocounts.Length != alphabet.Length)
            throw new ArgumentException("pseudocounts must have one value per alphabet symbol.", nameof(pseudocounts));
        if (background is not null && background.Length != alphabet.Length)
            throw new ArgumentException("background must have one value per alphabet symbol.", nameof(background));

        return pseudocounts is not null
            ? global::Seqeron.Genomics.Analysis.MotifFinder.CreateAlphabetPwm(sequences, alphabet, pseudocounts, background, ignoreUnknownSymbols)
            : global::Seqeron.Genomics.Analysis.MotifFinder.CreateAlphabetPwm(sequences, alphabet, pseudocount, background, ignoreUnknownSymbols);
    }

    [McpServerTool(Name = "create_alphabet_pwm", Title = "Motifs — Build PWM (Any Alphabet / Protein)", ReadOnly = true)]
    [Description("Build a log-odds position weight matrix over an arbitrary alphabet (protein, RNA, gapped DNA, …) from aligned instances — Biopython motifs.create(instances, alphabet).counts.normalize(pseudocounts).log_odds(background): K×L matrix (rows in alphabet order), consensus / anticonsensus, max / min score, mean / std of the background score. Case-insensitive. Matrix cells and MinScore are null where the value is −∞ (unseen symbol with zero pseudocount).")]
    public static AlphabetPwmResult CreateAlphabetPwm(
        [Description("Aligned instances of equal length.")] string[] sequences,
        [Description("Alphabet in row order, distinct symbols ignoring case (e.g. ACDEFGHIKLMNPQRSTVWY for protein).")] string alphabet,
        [Description("Pseudocount added to every cell (default 0 = Biopython pseudocounts=None); ignored when pseudocounts is given.")] double pseudocount = 0.0,
        [Description("Optional per-symbol pseudocounts in alphabet order (finite, >= 0).")] double[]? pseudocounts = null,
        [Description("Optional background probabilities in alphabet order (> 0, normalised; uniform when omitted). Also used for mean/std.")] double[]? background = null,
        [Description("Skip symbols outside the alphabet (gaps, X) when counting, as Biopython (default false: reject them).")] bool ignoreUnknownSymbols = false)
    {
        RequireItems(sequences);
        var pwm = BuildAlphabetPwm(sequences, alphabet, pseudocount, pseudocounts, background, ignoreUnknownSymbols);
        var m = pwm.GetMatrix();
        var rows = new double?[alphabet.Length][];
        for (int a = 0; a < alphabet.Length; a++)
        {
            rows[a] = new double?[pwm.Length];
            for (int j = 0; j < pwm.Length; j++)
                rows[a][j] = FiniteOrNull(m[a, j]);
        }

        return new AlphabetPwmResult(pwm.Alphabet, rows, pwm.Length, pwm.Consensus, pwm.Anticonsensus,
            FiniteOrNull(pwm.MaxScore), FiniteOrNull(pwm.MinScore), pwm.Mean(background), pwm.Std(background));
    }

    [McpServerTool(Name = "scan_with_alphabet_pwm", Title = "Motifs — Scan with PWM (Any Alphabet / Protein)", ReadOnly = true)]
    [Description("Build a PWM over an arbitrary alphabet from aligned instances (as create_alphabet_pwm) and score every window of a sequence (Biopython pssm.calculate rule: Σ log-odds, NaN when the window holds a symbol outside the alphabet) plus the forward hits with score >= threshold (Biopython search(both=False)). Scores are null when not finite; InvalidWindows lists the NaN windows (any other null is −∞).")]
    public static ScanWithAlphabetPwmResult ScanWithAlphabetPwm(
        [Description("Sequence to scan (case-insensitive).")] string sequence,
        [Description("Aligned instances of equal length that define the motif.")] string[] sequences,
        [Description("Alphabet in row order (e.g. ACDEFGHIKLMNPQRSTVWY).")] string alphabet,
        [Description("Minimum hit score, finite (default 0.0).")] double threshold = 0.0,
        [Description("Pseudocount per cell (default 0); ignored when pseudocounts is given.")] double pseudocount = 0.0,
        [Description("Optional per-symbol pseudocounts in alphabet order.")] double[]? pseudocounts = null,
        [Description("Optional background in alphabet order (uniform when omitted).")] double[]? background = null,
        [Description("Skip symbols outside the alphabet when counting the instances (default false).")] bool ignoreUnknownSymbols = false)
    {
        RequireItems(sequences);
        ArgumentNullException.ThrowIfNull(sequence);
        if (!double.IsFinite(threshold))
            throw new ArgumentOutOfRangeException(nameof(threshold), "threshold must be finite.");
        var pwm = BuildAlphabetPwm(sequences, alphabet, pseudocount, pseudocounts, background, ignoreUnknownSymbols);

        double[] scores = global::Seqeron.Genomics.Analysis.MotifFinder.CalculateAlphabetPwmScores(sequence, pwm);
        var hits = global::Seqeron.Genomics.Analysis.MotifFinder.ScanWithAlphabetPwm(sequence, pwm, threshold)
            .Select(h => new MotifMatchItem(h.Position, h.MatchedSequence, h.Pattern, h.Score))
            .ToArray();
        var invalid = Enumerable.Range(0, scores.Length).Where(i => double.IsNaN(scores[i])).ToArray();
        return new ScanWithAlphabetPwmResult(pwm.Consensus, pwm.Length,
            scores.Select(FiniteOrNull).ToArray(), invalid, hits);
    }

    [McpServerTool(Name = "find_sigma70_promoters", Title = "Promoters — σ70 −35/−10 Consensus Pairing", ReadOnly = true)]
    [Description("Pair bacterial σ70 −35 and −10 boxes (Harley & Reynolds 1987: TTGACA / TATAAT, spacer 15–21 bp, 17 ± 1 in 92 % of promoters): every −35 hexamer within maxMismatches35 of TTGACA followed after a minSpacer…maxSpacer spacer by a −10 hexamer within maxMismatches10 of TATAAT, with mismatch counts and |spacer − 17|. 0-based forward-strand coordinates; optional minus strand.")]
    public static FindSigma70PromotersResult FindSigma70Promoters(
        [Description("DNA sequence.")] string sequence,
        [Description("Maximum mismatches of the −35 box to TTGACA, 0–6 (default 2).")] int maxMismatches35 = 2,
        [Description("Maximum mismatches of the −10 box to TATAAT, 0–6 (default 2).")] int maxMismatches10 = 2,
        [Description("Minimum spacer length (default 15).")] int minSpacer = 15,
        [Description("Maximum spacer length (default 21).")] int maxSpacer = 21,
        [Description("Also scan the reverse-complement strand (default false).")] bool bothStrands = false)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindSigma70Promoters(dna, maxMismatches35, maxMismatches10, minSpacer, maxSpacer, bothStrands)
            .Select(c => new Sigma70CandidateItem(c.Strand.ToString(), c.Minus35Start, c.Minus35, c.Minus10Start, c.Minus10,
                c.Spacer, c.Mismatches35, c.Mismatches10, c.TotalMismatches, c.SpacerDeviation))
            .ToArray();
        return new FindSigma70PromotersResult(items);
    }

    [McpServerTool(Name = "predict_sigma70_promoters", Title = "Promoters — σ70 Promoter Calculator", ReadOnly = true)]
    [Description("σ70 promoter prediction with the Promoter Calculator v1.0 (La Fleur, Hossain & Salis 2022, Nat Commun 13:5159; port of the authors' reference code): for every TSS the minimum-ΔG configuration UP · −35 · spacer (15–20) · −10 · discriminator (6–10) · ITR (20), its free-energy terms and predicted transcription rate K·exp(−β·ΔG_total). Needs >= 78 nt; TSS uses the reference convention (minus strand: first transcribed base at Tss − 1). Best = the prediction with the lowest ΔG_total.")]
    public static PredictSigma70PromotersResult PredictSigma70Promoters(
        [Description("DNA sequence (A/C/G/T).")] string sequence,
        [Description("Also predict on the reverse-complement strand (default true).")] bool bothStrands = true,
        [Description("Use the reference in-vitro β instead of E. coli MG1655 (default false).")] bool inVitro = false)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder.PredictSigma70Promoters(dna, bothStrands, inVitro)
            .Select(p => new Sigma70PredictionItem(p.Strand.ToString(), p.Tss, p.PromoterSequence, p.Up, p.Minus35, p.Spacer,
                p.Minus10, p.Discriminator, p.Itr, p.UpStart, p.Minus35Start, p.SpacerStart, p.Minus10Start, p.DiscriminatorStart,
                p.DeltaGTotal, p.DeltaG10, p.DeltaG35, p.DeltaGDiscriminator, p.DeltaGItr, p.DeltaGExtended10, p.DeltaGSpacer,
                p.DeltaGUp, p.DeltaGBind, p.TranscriptionRate))
            .ToArray();
        Sigma70PredictionItem? best = items.Length == 0 ? null : items.MinBy(p => p.DeltaGTotal);
        return new PredictSigma70PromotersResult(items, best);
    }

    [McpServerTool(Name = "find_regulatory_elements_both_strands", Title = "Motifs — Regulatory Elements (Both Strands)", ReadOnly = true)]
    [Description("Strand-annotated scan of the built-in regulatory library: every element on the given strand, plus the orientation-independent elements (CAAT box, GC box, NF-κB; AP-1 / E-box / CREB are self-complementary) rescanned on the minus strand. Positions are 0-based forward-strand window starts.")]
    public static FindRegulatoryElementsBothStrandsResult FindRegulatoryElementsBothStrands(
        [Description("DNA sequence.")] string sequence)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.MotifFinder
            .FindRegulatoryElements(dna, bothStrands: true)
            .Select(r => new StrandedRegulatoryElementItem(r.Name, r.Position, r.Sequence, r.Pattern, r.Description, r.Strand.ToString()))
            .ToArray();
        return new FindRegulatoryElementsBothStrandsResult(items);
    }

    [McpServerTool(Name = "oligo_analysis", Title = "Motifs — RSAT oligo-analysis Significance", ReadOnly = true)]
    [Description("RSAT oligo-analysis over-representation of the k-mers of one DNA sequence (or a set with extraSequences): occurrences, expected frequency under a background model (equiprobable, input Bernoulli, given Bernoulli, input Markov order m, Markov table, or lexicon), observed/expected ratio and binomial significance occ_P / occ_E / occ_sig; single strand or reverse-complement pairs (-2str); overlapping or non-overlapping (-noov) counts. RSAT options: z-scores with the expected variance and overlap coefficient (-return zscore), pseudo-frequency on expected frequencies (-pseudo), degenerate words with one N or one IUPAC code (-oneN / -onedeg), calibration tables with negative-binomial / Poisson P-values (-calibN / -calib1); protein or free-text input with sequenceType (-seqtype prot|other).")]
    public static OligoAnalysisResultDto OligoAnalysis(
        [Description("DNA sequence.")] string sequence,
        [Description("Oligonucleotide length k (>= 1, default 6).")] int k = 6,
        [Description("Occurrence threshold (RSAT -lth occ, default 2).")] int minCount = 2,
        [Description("Background model: 'input' (default, Bernoulli from input), 'equiprobable', 'bernoulli' (needs residueFrequencies), 'markov' (order markovOrder from input), 'markov_table' (needs oligoFrequencies) or 'lexicon' (RSAT -lexicon, k >= 2).")] string background = "input",
        [Description("Markov order for background 'markov' (>= 0, <= k-2 when > 0; default 1).")] int markovOrder = 1,
        [Description("Residue probabilities A,C,G,T for background 'bernoulli'.")] double[]? residueFrequencies = null,
        [Description("(m+1)-mer frequency table for background 'markov_table' (RSAT -bgfile oligos).")] Dictionary<string, double>? oligoFrequencies = null,
        [Description("Pseudo-frequency in [0,1] for background 'markov_table' (default 0.01).")] double pseudoFrequency = 0.01,
        [Description("The 'markov_table' frequencies are strand-insensitive pair frequencies (default false).")] bool strandInsensitive = false,
        [Description("Strands: 'single' (-1str, default) or 'both' (-2str, reverse-complement pairs).")] string strands = "single",
        [Description("Count overlapping occurrences (-ovlp, default true); false = -noov.")] bool countOverlapping = true,
        [Description("Additional DNA sequences analysed together with 'sequence' (RSAT multi-sequence input; positions carry sequenceIndices, 0 = 'sequence').")] string[]? extraSequences = null,
        [Description("Also report RSAT z-scores: expectedVariance, overlapCoefficient, zScore (-return zscore). Default false.")] bool zscore = false,
        [Description("RSAT -pseudo: pseudo-frequency psi in [0,1] on the expected frequencies, exp_freq = (1 - psi)·exp_freq + psi / possibleOligos per strand (default 0 = off).")] double expectedFrequencyPseudo = 0,
        [Description("Degenerate words: 'none' (default), 'oneN' (-oneN, one N per word) or 'onedeg' (-onedeg, one IUPAC code R Y W S M K H B V D N per word).")] string degenerate = "none",
        [Description("RSAT calibration table text (-calibN / -calib1; RSAT fit-distribution layout: word [id] mean sd variance ...). When given, P-values use a negative binomial (mean < variance) or Poisson fitted to the table.")] string? calibrationTable = null,
        [Description("Calibration mode: 'set' (-calibN, default) or 'sequence' (-calib1, mean and variance multiplied by the number of sequences).")] string calibrationMode = "set",
        [Description("RSAT -seqtype: 'dna' (default), 'protein' (20-amino-acid alphabet; windows with other residues such as X or * are discarded) or 'other' (any text; alphabet = the observed residues). Protein / other: single strand, no degenerate words or calibration, background input / equiprobable / markov / lexicon; case and white space are folded.")] string sequenceType = "dna")
    {
        RequireItems(extraSequences);
        RequireItems(oligoFrequencies);
        var seqType = (sequenceType ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "dna" => global::Seqeron.Genomics.Analysis.OligoSequenceType.Dna,
            "protein" or "prot" => global::Seqeron.Genomics.Analysis.OligoSequenceType.Protein,
            "other" => global::Seqeron.Genomics.Analysis.OligoSequenceType.Other,
            _ => throw new ArgumentException("sequenceType must be 'dna', 'protein' or 'other'.", nameof(sequenceType)),
        };
        if (seqType != global::Seqeron.Genomics.Analysis.OligoSequenceType.Dna)
            return OligoAnalysisResidueAlphabet(sequence, k, minCount, background, markovOrder, strands, countOverlapping,
                extraSequences, zscore, expectedFrequencyPseudo, degenerate, calibrationTable, seqType);

        var dna = RequireDna(sequence, nameof(sequence));
        if (k < 1)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be >= 1.");
        var bg = ToOligoBackground(background, markovOrder, residueFrequencies, oligoFrequencies, pseudoFrequency, strandInsensitive);
        var mode = ToOligoStrandMode(strands);
        var degeneracy = ToOligoDegeneracy(degenerate);
        if (!(expectedFrequencyPseudo >= 0 && expectedFrequencyPseudo <= 1))
            throw new ArgumentOutOfRangeException(nameof(expectedFrequencyPseudo), "expectedFrequencyPseudo must be in [0, 1].");

        bool extended = (extraSequences is { Length: > 0 }) || zscore || expectedFrequencyPseudo > 0
                        || degeneracy != global::Seqeron.Genomics.Analysis.OligoDegeneracy.None || calibrationTable is not null
                        || ReferenceEquals(bg, global::Seqeron.Genomics.Analysis.OligoBackgroundModel.Lexicon);
        if (!extended)
        {
            var r = global::Seqeron.Genomics.Analysis.MotifFinder.DiscoverMotifs(dna, k, minCount, bg, mode, countOverlapping);
            var items = r.Motifs
                .Select(m => new OligoMotifItem(
                    m.Sequence, m.ReverseComplement, m.Count, m.Positions.ToArray(),
                    m.ExpectedFrequency, m.ExpectedOccurrences, FiniteOrNull(m.Ratio),
                    m.OccurrenceProbability, m.OccurrenceEValue, m.OccurrenceSignificance))
                .ToArray();
            return new OligoAnalysisResultDto(items, r.OligoLength, StrandName(r.Strands), r.CountOverlapping,
                r.TotalOccurrences, r.TestedPatterns, FiniteOrNull(r.PossibleOligos));
        }

        var dnaList = new List<DnaSequence> { dna };
        foreach (var extra in extraSequences ?? Array.Empty<string>())
            dnaList.Add(RequireDna(extra, nameof(extraSequences)));
        global::Seqeron.Genomics.Analysis.OligoCalibration? calibration = null;
        if (calibrationTable is not null)
        {
            var calMode = (calibrationMode ?? string.Empty).Trim().ToLowerInvariant() switch
            {
                "set" => global::Seqeron.Genomics.Analysis.OligoCalibrationMode.PerSet,
                "sequence" => global::Seqeron.Genomics.Analysis.OligoCalibrationMode.PerSequence,
                _ => throw new ArgumentException("calibrationMode must be 'set' or 'sequence'.", nameof(calibrationMode)),
            };
            try
            {
                calibration = global::Seqeron.Genomics.Analysis.OligoCalibration.Parse(calibrationTable, calMode);
            }
            catch (FormatException e)
            {
                throw new ArgumentException(e.Message, nameof(calibrationTable), e);
            }
        }

        var report = global::Seqeron.Genomics.Analysis.MotifFinder.AnalyzeOligos(dnaList, k,
            new global::Seqeron.Genomics.Analysis.OligoAnalysisOptions
            {
                MinCount = minCount,
                Background = bg,
                Strands = mode,
                CountOverlapping = countOverlapping,
                PseudoFrequency = expectedFrequencyPseudo,
                Degeneracy = degeneracy,
                Calibration = calibration,
            });
        // Patterns without a valid expected frequency (RSAT "NA", not tested) are omitted.
        var extendedItems = ToOligoMotifItems(report, zscore, includeVariance: zscore || calibration is not null);
        return new OligoAnalysisResultDto(extendedItems, report.OligoLength, StrandName(report.Strands), report.CountOverlapping,
            report.TotalOccurrences, report.TestedPatterns, FiniteOrNull(report.PossibleOligos))
        {
            SequenceCount = report.SequenceCount,
            Degenerate = DegeneracyName(degeneracy) ?? "none",
        };
    }

    // oligo_analysis with sequenceType 'protein' / 'other' (RSAT -seqtype prot|other): MotifFinder.AnalyzeOligoStrings.
    private static OligoAnalysisResultDto OligoAnalysisResidueAlphabet(
        string sequence, int k, int minCount, string background, int markovOrder, string strands, bool countOverlapping,
        string[]? extraSequences, bool zscore, double expectedFrequencyPseudo, string degenerate, string? calibrationTable,
        global::Seqeron.Genomics.Analysis.OligoSequenceType seqType)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (k < 1)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be >= 1.");
        if (!(expectedFrequencyPseudo >= 0 && expectedFrequencyPseudo <= 1))
            throw new ArgumentOutOfRangeException(nameof(expectedFrequencyPseudo), "expectedFrequencyPseudo must be in [0, 1].");
        string type = seqType == global::Seqeron.Genomics.Analysis.OligoSequenceType.Protein ? "protein" : "other";
        if (calibrationTable is not null)
            throw new ArgumentException($"Calibration tables are DNA word tables; not available for sequenceType '{type}'.", nameof(calibrationTable));
        if (!string.Equals((degenerate ?? "none").Trim(), "none", StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException($"Degenerate words use IUPAC nucleotide codes; not available for sequenceType '{type}'.", nameof(degenerate));
        var bgName = (background ?? string.Empty).Trim().ToLowerInvariant();
        if (bgName is not ("input" or "equiprobable" or "markov" or "lexicon"))
            throw new ArgumentException($"sequenceType '{type}' supports background 'input', 'equiprobable', 'markov' or 'lexicon'.", nameof(background));
        var bg = ToOligoBackground(bgName, markovOrder, null, null, 0.01, false);
        var mode = ToOligoStrandMode(strands);
        if (mode == global::Seqeron.Genomics.Analysis.OligoStrandMode.Both)
            throw new ArgumentException($"sequenceType '{type}' counts a single strand (RSAT -seqtype {type}).", nameof(strands));

        var list = new List<string> { sequence };
        foreach (var extra in extraSequences ?? Array.Empty<string>())
        {
            if (extra is null)
                throw new ArgumentException("extraSequences cannot contain null.", nameof(extraSequences));
            list.Add(extra);
        }

        var report = global::Seqeron.Genomics.Analysis.MotifFinder.AnalyzeOligoStrings(list, k,
            new global::Seqeron.Genomics.Analysis.OligoAnalysisOptions
            {
                MinCount = minCount,
                Background = bg,
                CountOverlapping = countOverlapping,
                PseudoFrequency = expectedFrequencyPseudo,
                SequenceType = seqType,
            });
        // Single strand only (checked above), so every ReverseComplement is null.
        var items = ToOligoMotifItems(report, zscore, includeVariance: zscore);
        return new OligoAnalysisResultDto(items, report.OligoLength, StrandName(report.Strands), report.CountOverlapping,
            report.TotalOccurrences, report.TestedPatterns, FiniteOrNull(report.PossibleOligos))
        {
            SequenceCount = report.SequenceCount,
            Degenerate = "none",
            SequenceType = type,
            AlphabetSize = report.AlphabetSize,
        };
    }

    [McpServerTool(Name = "dyad_analysis", Title = "Motifs — RSAT dyad-analysis (Spaced Dyads)", ReadOnly = true)]
    [Description("RSAT dyad-analysis: over-represented spaced dyads M1 n{s} M2 (two monads of length m separated by s unspecified residues, s in [minSpacing, maxSpacing]) in DNA sequences — any dyad, direct repeats (dr), inverted repeats (ir) or both (rep); expected frequency from the input monad frequencies (or a monad / dyad frequency table), expected occurrences, z-score, and binomial significance occ_P / occ_E / occ_sig over the T_s possible positions. RSAT defaults: m = 3, spacing 0-20, both strands, non-overlapping counts.")]
    public static DyadAnalysisResultDto DyadAnalysis(
        [Description("DNA sequences.")] string[] sequences,
        [Description("Monad length m (RSAT -l, >= 1, default 3).")] int monadLength = 3,
        [Description("Minimal spacing (>= 0, default 0).")] int minSpacing = 0,
        [Description("Maximal spacing (>= minSpacing, default 20).")] int maxSpacing = 20,
        [Description("Dyad type: 'any' (default), 'dr' (direct repeats), 'ir' (inverted repeats) or 'rep' (both).")] string dyadType = "any",
        [Description("Strands: 'both' (-2str, default; reverse-complement pairs) or 'single' (-1str).")] string strands = "both",
        [Description("Count overlapping occurrences (-ovlp); default false = RSAT -noov.")] bool countOverlapping = false,
        [Description("Occurrence threshold (RSAT -lth occ, default 1); <= 0 tests every combination of observed monads (RSAT without a threshold).")] int minCount = 1,
        [Description("Background: 'monads' (default, input monad frequencies), 'monad_table' (needs monadFrequencies, RSAT -mncf) or 'dyad_table' (needs dyadFrequencies, RSAT -expfreq).")] string background = "monads",
        [Description("Monad -> expected frequency, for background 'monad_table'.")] Dictionary<string, double>? monadFrequencies = null,
        [Description("Dyad (RSAT notation, e.g. 'acgn{4}tta') -> expected single-strand frequency, for background 'dyad_table'.")] Dictionary<string, double>? dyadFrequencies = null)
    {
        RequireItems(sequences);
        RequireItems(monadFrequencies);
        RequireItems(dyadFrequencies);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (monadLength < 1)
            throw new ArgumentOutOfRangeException(nameof(monadLength), "monadLength must be >= 1.");
        if (minSpacing < 0 || maxSpacing < minSpacing)
            throw new ArgumentOutOfRangeException(nameof(maxSpacing), "Spacings must satisfy 0 <= minSpacing <= maxSpacing.");
        var dnaList = sequences.Select(s => RequireDna(s, nameof(sequences))).ToList();
        var type = (dyadType ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "any" => global::Seqeron.Genomics.Analysis.DyadType.Any,
            "dr" => global::Seqeron.Genomics.Analysis.DyadType.DirectRepeat,
            "ir" => global::Seqeron.Genomics.Analysis.DyadType.InvertedRepeat,
            "rep" => global::Seqeron.Genomics.Analysis.DyadType.Repeat,
            _ => throw new ArgumentException("dyadType must be 'any', 'dr', 'ir' or 'rep'.", nameof(dyadType)),
        };
        var bg = (background ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "monads" => global::Seqeron.Genomics.Analysis.DyadBackgroundModel.Monads,
            "monad_table" => monadFrequencies is { Count: > 0 }
                ? global::Seqeron.Genomics.Analysis.DyadBackgroundModel.MonadFrequencies(monadFrequencies)
                : throw new ArgumentException("Background 'monad_table' requires monadFrequencies.", nameof(monadFrequencies)),
            "dyad_table" => dyadFrequencies is { Count: > 0 }
                ? global::Seqeron.Genomics.Analysis.DyadBackgroundModel.DyadFrequencies(dyadFrequencies)
                : throw new ArgumentException("Background 'dyad_table' requires dyadFrequencies.", nameof(dyadFrequencies)),
            _ => throw new ArgumentException("Background must be 'monads', 'monad_table' or 'dyad_table'.", nameof(background)),
        };

        var r = global::Seqeron.Genomics.Analysis.MotifFinder.AnalyzeDyads(dnaList, new global::Seqeron.Genomics.Analysis.DyadAnalysisOptions
        {
            MonadLength = monadLength,
            MinSpacing = minSpacing,
            MaxSpacing = maxSpacing,
            Type = type,
            Strands = ToOligoStrandMode(strands),
            CountOverlapping = countOverlapping,
            MinCount = minCount,
            Background = bg,
        });
        var items = r.Dyads.Select(d => new DyadItem(
                d.Pattern, d.FirstMonad, d.Spacing, d.SecondMonad, d.ReverseComplement, d.Occurrences, d.Overlaps,
                d.Positions.Select(p => p.SequenceIndex).ToArray(), d.Positions.Select(p => p.Position).ToArray(),
                d.ObservedFrequency, FiniteOrNull(d.ExpectedFrequency), FiniteOrNull(d.ExpectedOccurrences),
                FiniteOrNull(d.ExpectedVariance), d.OverlapCoefficient, FiniteOrNull(d.ZScore), d.Ratio,
                FiniteOrNull(d.OccurrenceProbability), FiniteOrNull(d.OccurrenceEValue), FiniteOrNull(d.OccurrenceSignificance),
                d.IsDirectRepeat, d.IsReversePalindrome, d.ExpectedFromMonads))
            .ToArray();
        var spacings = r.Spacings.Select(s => new DyadSpacingItem(s.Spacing, s.PossiblePositions, s.Occurrences, s.Overlaps)).ToArray();
        return new DyadAnalysisResultDto(items, r.MonadLength, r.MinSpacing, r.MaxSpacing, dyadType!.Trim().ToLowerInvariant(),
            StrandName(r.Strands), r.CountOverlapping, r.SequenceCount, r.MonadOccurrences, spacings, r.TestedPatterns,
            FiniteOrNull(r.PossibleDyads));
    }

    [McpServerTool(Name = "shared_motifs_significance", Title = "Motifs — Shared Motifs Significance (RSAT)", ReadOnly = true)]
    [Description("RSAT oligo-analysis matching-sequence statistics: k-mers (or reverse-complement pairs) present in at least minSequences of the input DNA sequences, with expected matching sequences exp_ms and binomial significance ms_P / ms_E / ms_sig under a background model; optionally degenerate words with one N or one IUPAC code (-oneN / -onedeg).")]
    public static SharedMotifSignificanceResult SharedMotifsSignificance(
        [Description("DNA sequences.")] string[] sequences,
        [Description("Word length k (>= 1, default 6).")] int k = 6,
        [Description("Matching-sequence quorum (RSAT -lth mseq, >= 1, default 2).")] int minSequences = 2,
        [Description("Background model: 'input' (default), 'equiprobable', 'bernoulli' (needs residueFrequencies), 'markov' (order markovOrder) or 'markov_table' (needs oligoFrequencies).")] string background = "input",
        [Description("Markov order for background 'markov' (default 1).")] int markovOrder = 1,
        [Description("Residue probabilities A,C,G,T for background 'bernoulli'.")] double[]? residueFrequencies = null,
        [Description("(m+1)-mer frequency table for background 'markov_table'.")] Dictionary<string, double>? oligoFrequencies = null,
        [Description("Pseudo-frequency in [0,1] for background 'markov_table' (default 0.01).")] double pseudoFrequency = 0.01,
        [Description("The 'markov_table' frequencies are strand-insensitive pair frequencies (default false).")] bool strandInsensitive = false,
        [Description("Strands: 'single' (default) or 'both' (reverse-complement pairs).")] string strands = "single",
        [Description("Degenerate words: 'none' (default), 'oneN' (-oneN, one N per word) or 'onedeg' (-onedeg, one IUPAC code R Y W S M K H B V D N per word); a sequence matches a degenerate word when one of its k-mers matches it.")] string degenerate = "none")
    {
        RequireItems(sequences);
        RequireItems(oligoFrequencies);
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (k < 1)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be >= 1.");
        if (minSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(minSequences), "minSequences must be >= 1.");
        var degeneracy = ToOligoDegeneracy(degenerate);

        var dnaList = sequences.Select(s => RequireDna(s, nameof(sequences))).ToList();
        var bg = ToOligoBackground(background, markovOrder, residueFrequencies, oligoFrequencies, pseudoFrequency, strandInsensitive);
        var mode = ToOligoStrandMode(strands);

        var r = degeneracy == global::Seqeron.Genomics.Analysis.OligoDegeneracy.None
            ? global::Seqeron.Genomics.Analysis.MotifFinder.FindSharedMotifs(dnaList, k, minSequences, bg, mode)
            : global::Seqeron.Genomics.Analysis.MotifFinder.FindSharedMotifs(dnaList, k, minSequences, bg, mode, 0.0, degeneracy);
        var items = r.Motifs
            .Select(m => new SharedMotifSignificanceItem(
                m.Sequence, m.ReverseComplement, m.SequenceIndices.ToArray(), m.Prevalence,
                m.ExpectedFrequency, m.ExpectedMatchingSequences, m.MatchingSequenceProbability,
                FiniteOrNull(m.MatchingSequenceEValue), FiniteOrNull(m.MatchingSequenceSignificance)))
            .ToArray();
        return new SharedMotifSignificanceResult(items, r.OligoLength, StrandName(r.Strands), r.SequenceCount,
            r.PossiblePositions, FiniteOrNull(r.PossibleOligos))
        {
            Degenerate = DegeneracyName(degeneracy),
        };
    }

    private static global::Seqeron.Genomics.Analysis.PositionWeightMatrix RequirePwm(PwmInput pwm)
    {
        if (pwm is null)
            throw new ArgumentException("PWM is required.", nameof(pwm));
        if (pwm.Length < 1)
            throw new ArgumentException("PWM length must be >= 1.", nameof(pwm));
        var matrix2d = JaggedToMatrix(pwm.Matrix, 4, pwm.Length);
        return new global::Seqeron.Genomics.Analysis.PositionWeightMatrix(matrix2d, pwm.Length);
    }

    private static global::Seqeron.Genomics.Analysis.OligoBackgroundModel ToOligoBackground(
        string background, int markovOrder, double[]? residueFrequencies,
        Dictionary<string, double>? oligoFrequencies, double pseudoFrequency, bool strandInsensitive)
    {
        switch ((background ?? string.Empty).Trim().ToLowerInvariant())
        {
            case "input":
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.BernoulliFromInput;
            case "equiprobable":
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.Equiprobable;
            case "bernoulli":
                if (residueFrequencies is null || residueFrequencies.Length != 4)
                    throw new ArgumentException("Background 'bernoulli' requires 4 residueFrequencies (A,C,G,T).", nameof(residueFrequencies));
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.Bernoulli(residueFrequencies);
            case "markov":
                if (markovOrder < 0)
                    throw new ArgumentOutOfRangeException(nameof(markovOrder), "markovOrder must be >= 0.");
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.MarkovFromInput(markovOrder);
            case "lexicon":
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.Lexicon;
            case "markov_table":
                if (oligoFrequencies is null || oligoFrequencies.Count == 0)
                    throw new ArgumentException("Background 'markov_table' requires oligoFrequencies.", nameof(oligoFrequencies));
                return global::Seqeron.Genomics.Analysis.OligoBackgroundModel.MarkovFromOligoFrequencies(
                    oligoFrequencies, pseudoFrequency, strandInsensitive);
            default:
                throw new ArgumentException(
                    "Background must be 'input', 'equiprobable', 'bernoulli', 'markov', 'markov_table' or 'lexicon'.", nameof(background));
        }
    }

    private static global::Seqeron.Genomics.Analysis.OligoDegeneracy ToOligoDegeneracy(string degenerate)
        => (degenerate ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "none" => global::Seqeron.Genomics.Analysis.OligoDegeneracy.None,
            "onen" => global::Seqeron.Genomics.Analysis.OligoDegeneracy.OneN,
            "onedeg" => global::Seqeron.Genomics.Analysis.OligoDegeneracy.OneDegenerate,
            _ => throw new ArgumentException("degenerate must be 'none', 'oneN' or 'onedeg'.", nameof(degenerate)),
        };

    private static string? DegeneracyName(global::Seqeron.Genomics.Analysis.OligoDegeneracy degeneracy) => degeneracy switch
    {
        global::Seqeron.Genomics.Analysis.OligoDegeneracy.OneN => "oneN",
        global::Seqeron.Genomics.Analysis.OligoDegeneracy.OneDegenerate => "onedeg",
        _ => null,
    };

    // AnalyzeOligos / AnalyzeOligoStrings rows → DTO; rows without a valid expected frequency (RSAT "NA", not tested) are omitted.
    private static OligoMotifItem[] ToOligoMotifItems(
        global::Seqeron.Genomics.Analysis.OligoAnalysisReport report, bool zscore, bool includeVariance)
        => report.Patterns
            .Where(p => p.FittedDistribution != global::Seqeron.Genomics.Analysis.OligoFittedDistribution.None)
            .Select(p => new OligoMotifItem(
                p.Pattern, p.ReverseComplement, p.Occurrences, p.Positions.Select(o => o.Position).ToArray(),
                p.ExpectedFrequency, p.ExpectedOccurrences, FiniteOrNull(p.Ratio),
                p.OccurrenceProbability, p.OccurrenceEValue, p.OccurrenceSignificance)
            {
                SequenceIndices = p.Positions.Select(o => o.SequenceIndex).ToArray(),
                Overlaps = p.Overlaps,
                ObservedFrequency = p.ObservedFrequency,
                ExpectedVariance = includeVariance ? FiniteOrNull(p.ExpectedVariance) : null,
                OverlapCoefficient = zscore ? FiniteOrNull(p.OverlapCoefficient) : null,
                ZScore = zscore ? FiniteOrNull(p.ZScore) : null,
                FittedDistribution = p.FittedDistribution.ToString(),
                LexiconSegmentation = p.LexiconSegmentation is { } seg ? $"{seg.Prefix}|{seg.Suffix}" : null,
            })
            .ToArray();

    private static global::Seqeron.Genomics.Analysis.OligoStrandMode ToOligoStrandMode(string strands)
        => (strands ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "single" => global::Seqeron.Genomics.Analysis.OligoStrandMode.Single,
            "both" => global::Seqeron.Genomics.Analysis.OligoStrandMode.Both,
            _ => throw new ArgumentException("Strands must be 'single' or 'both'.", nameof(strands)),
        };

    private static string StrandName(global::Seqeron.Genomics.Analysis.OligoStrandMode mode)
        => mode == global::Seqeron.Genomics.Analysis.OligoStrandMode.Both ? "both" : "single";

    // JSON has no representation for ±∞ / NaN; such values (beyond the double range) map to null.
    private static double? FiniteOrNull(double value) => double.IsFinite(value) ? value : null;

    private static double[][] MatrixToJagged(double[,] matrix, int rows, int cols)
    {
        var result = new double[rows][];
        for (int r = 0; r < rows; r++)
        {
            var row = new double[cols];
            for (int c = 0; c < cols; c++) row[c] = matrix[r, c];
            result[r] = row;
        }
        return result;
    }

    private static double[,] JaggedToMatrix(double[][] jagged, int rows, int cols)
    {
        if (jagged is null || jagged.Length != rows)
            throw new ArgumentException($"Matrix must have {rows} rows.", nameof(jagged));
        if (cols < 0)
            throw new ArgumentException($"PWM length must not be negative, got {cols}.", nameof(jagged));
        var result = new double[rows, cols];
        for (int r = 0; r < rows; r++)
        {
            var row = jagged[r];
            if (row is null || row.Length != cols)
                throw new ArgumentException($"Row {r} must have length {cols}.", nameof(jagged));
            for (int c = 0; c < cols; c++) result[r, c] = row[c];
        }
        return result;
    }

    #endregion

    #region ProteinMotifFinder

    [McpServerTool(Name = "find_protein_motifs", Title = "Protein — Common Motifs (PROSITE)", ReadOnly = true)]
    [Description("Scan a protein sequence against the built-in PROSITE-style motif catalog (N-glycosylation, kinase phosphorylation sites, ATP/GTP P-loop, EF-hand, zinc finger, leucine zipper, NLS, NES, SIM, WW, SH3, etc.).")]
    public static FindProteinMotifsResult FindProteinMotifs(
        [Description("Protein sequence.")] string proteinSequence)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindCommonMotifs(proteinSequence)
            .Select(m => new ProteinMotifMatchItem(m.Start, m.End, m.Sequence, m.MotifName, m.Pattern, m.Score, m.EValue))
            .ToArray();
        return new FindProteinMotifsResult(items);
    }

    [McpServerTool(Name = "find_motif_by_pattern", Title = "Protein — Find Motif by Regex", ReadOnly = true)]
    [Description("Find all (overlapping) regex pattern matches in a protein sequence; hits inside the previous hit are dropped unless allowIncludes is set.")]
    public static FindProteinMotifsResult FindMotifByPattern(
        [Description("Protein sequence.")] string proteinSequence,
        [Description(".NET regex pattern.")] string regexPattern,
        [Description("Motif display name (default \"Custom\").")] string motifName = "Custom",
        [Description("Pattern identifier (default empty).")] string patternId = "",
        [Description("ps_scan -v: continue after the end of a hit instead of one residue after its start (default false).")] bool noOverlaps = false,
        [Description("ps_scan -i: also report hits that lie entirely inside the previous hit (default false).")] bool allowIncludes = false)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (string.IsNullOrEmpty(regexPattern))
            throw new ArgumentException("Regex pattern cannot be null or empty", nameof(regexPattern));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindMotifByPattern(proteinSequence, regexPattern, noOverlaps, allowIncludes, motifName, patternId)
            .Select(m => new ProteinMotifMatchItem(m.Start, m.End, m.Sequence, m.MotifName, m.Pattern, m.Score, m.EValue))
            .ToArray();
        return new FindProteinMotifsResult(items);
    }

    [McpServerTool(Name = "find_motif_by_prosite", Title = "Protein — Find Motif by PROSITE Pattern", ReadOnly = true)]
    [Description("Scan a protein sequence with a PROSITE pattern as ps_scan / ScanProsite does (B/Z ambiguity codes; options -g, -v, -i, -x).")]
    public static FindProteinMotifsResult FindMotifByProsite(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("PROSITE-format pattern.")] string prositePattern,
        [Description("Motif display name (default \"Custom\").")] string motifName = "Custom",
        [Description("ps_scan -g: ranges (n,m) take as few residues as possible (default false).")] bool nonGreedy = false,
        [Description("ps_scan -v: continue after the end of a hit instead of one residue after its start (default false).")] bool noOverlaps = false,
        [Description("ps_scan -i: also report hits that lie entirely inside the previous hit (default false).")] bool allowIncludes = false,
        [Description("ps_scan -x: how many X of the sequence may lie on positions that accept specific residues; negative = no limit (default 0).")] int maxUnknownResidues = 0)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (string.IsNullOrEmpty(prositePattern))
            throw new ArgumentException("PROSITE pattern cannot be null or empty", nameof(prositePattern));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindMotifByProsite(proteinSequence, prositePattern,
                new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeScanOptions(
                    nonGreedy, noOverlaps, allowIncludes, maxUnknownResidues),
                motifName)
            .Select(m => new ProteinMotifMatchItem(m.Start, m.End, m.Sequence, m.MotifName, m.Pattern, m.Score, m.EValue))
            .ToArray();
        return new FindProteinMotifsResult(items);
    }

    [McpServerTool(Name = "scan_prosite_database", Title = "Protein — Scan with a PROSITE Data File", ReadOnly = true)]
    [Description("Scan a protein sequence against the patterns and generalized profiles of a prosite.dat file on the server's disk, as ps_scan.pl -d does. The file is not bundled (PROSITE is CC BY-NC-ND 4.0; download it from ftp.expasy.org/databases/prosite). Set skipFrequent=true for functional annotation: it leaves out motifs that match almost any protein. Pattern hits are in hits, profile (domain) hits with raw and normalized score, level and alignment in profileHits. Set evaluatorPath to rate pattern hits with the mini-profiles of evaluator.dat (ps_scan -b). Positions are 0-based inclusive.")]
    public static ScanPrositeDatabaseResult ScanPrositeDatabase(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Path of the PROSITE data file (prosite.dat format); must exist.")] string databasePath,
        [Description("ps_scan -s: leave out entries flagged SKIP-FLAG=TRUE (frequent, unspecific motifs), also when named in accessions (default false, as ps_scan).")] bool skipFrequent = false,
        [Description("ps_scan -p: scan only these PROSITE accessions, e.g. [\"PS00028\", \"PS50002\"]. Default: all entries.")] string[]? accessions = null,
        [Description("ps_scan -g: ranges (n,m) take as few residues as possible (default false).")] bool nonGreedy = false,
        [Description("ps_scan -v: continue after the end of a hit instead of one residue after its start (default false).")] bool noOverlaps = false,
        [Description("ps_scan -i: also report hits that lie entirely inside the previous hit (default false).")] bool allowIncludes = false,
        [Description("ps_scan -x: how many X of the sequence may lie on positions that accept specific residues; negative = no limit. Default: option not given (a hit that runs over such an X is dropped; with 0 the shorter hit without X is found).")] int? maxUnknownResidues = null,
        [Description("Scan the profile entries too (default true; false = ps_scan -r). All profiles of PROSITE take a few seconds per protein.")] bool scanProfiles = true,
        [Description("ps_scan -l: lowest cut-off level of the profile hits. 0 = the hits PROSITE counts (default), -1 = also weak ones.")] int profileLevel = 0,
        [Description("Adjust the levels of profile hits by the repeat and competition rules of PROSITE (default true; false = ps_scan --nopp).")] bool postProcessProfiles = true,
        [Description("ps_scan -b: path of the PROSITE file evaluator.dat. Each pattern hit of a specific pattern that has a mini-profile gets levelTag \"(0)\" (confirmed by the mini-profile) or \"(-1)\" (not confirmed). Default: hits are not evaluated.")] string? evaluatorPath = null,
        [Description("ps_scan -f: scan these accessions together with every entry that post-processing (PP) lines link to them, and report only these (and accessions).")] string[]? postProcessingAccessions = null,
        [Description("ps_scan -a: apply the repeat rules also to profiles with cut-off text '!' (weak hits count beside a strong one, or when all scores add up to the cut-off); default false.")] bool repeatRulesForAllProfiles = false)
    {
        RequireItems(accessions);
        RequireItems(postProcessingAccessions);
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (string.IsNullOrWhiteSpace(databasePath))
            throw new ArgumentException("databasePath cannot be null or empty", nameof(databasePath));
        if (!File.Exists(databasePath))
            throw new ArgumentException($"PROSITE data file not found: '{databasePath}'", nameof(databasePath));

        List<global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeEntry> entries;
        using (var reader = new StreamReader(databasePath))
            entries = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.ReadPrositeEntries(reader).ToList();
        if (entries.Count == 0)
            throw new ArgumentException($"No PROSITE entries in '{databasePath}'", nameof(databasePath));

        global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeEvaluator? evaluator = null;
        if (evaluatorPath is not null)
        {
            if (!File.Exists(evaluatorPath))
                throw new ArgumentException($"PROSITE evaluator file not found: '{evaluatorPath}'", nameof(evaluatorPath));
            using var evaluatorReader = new StreamReader(evaluatorPath);
            evaluator = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeEvaluator.Load(evaluatorReader);
        }

        // Requested accessions may name both kinds of entries; each scan accepts only its own.
        var profileAccessions = entries
            .Where(e => e.Type == global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeEntryType.Profile)
            .Select(e => e.Accession)
            .ToHashSet();
        string[] followed = postProcessingAccessions ?? [];
        IReadOnlyList<string> group = followed.Length > 0
            ? global::Seqeron.Genomics.Analysis.ProteinMotifFinder.FindPrositePostProcessingGroup(entries, followed)
            : [];
        var unknown = group.Except(entries.Select(e => e.Accession)).ToArray();
        if (unknown.Length > 0)
            throw new ArgumentException($"PROSITE entries not found: {string.Join(", ", unknown)}", nameof(postProcessingAccessions));

        bool selected = accessions is { Length: > 0 } || followed.Length > 0;
        string[] requestedProfiles = (accessions ?? []).Concat(group).Where(profileAccessions.Contains).Distinct().ToArray();
        string[] requestedPatterns = (accessions ?? []).Concat(followed).Where(a => !profileAccessions.Contains(a)).Distinct().ToArray();
        if (!scanProfiles && requestedProfiles.Length > 0)
            throw new ArgumentException($"PROSITE profiles requested with scanProfiles=false: {string.Join(", ", requestedProfiles)}", nameof(accessions));

        PrositeDatabaseHitItem[] hits = [];
        int patternsScanned = 0, patternsSkipped = 0;
        if (!selected || requestedPatterns.Length > 0)
        {
            var options = new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeDatabaseScanOptions(
                skipFrequent, requestedPatterns, nonGreedy, noOverlaps, allowIncludes, maxUnknownResidues)
            {
                Evaluator = evaluator,
                EvaluatorLevel = profileLevel,
            };
            var candidates = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
                .SelectPrositePatterns(entries, options with { SkipFrequentMotifs = false });
            var scanned = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.SelectPrositePatterns(entries, options);
            var byAccession = scanned.DistinctBy(e => e.Accession).ToDictionary(e => e.Accession);
            patternsScanned = scanned.Count;
            patternsSkipped = candidates.Count - scanned.Count;
            hits = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
                .FindPrositeEntryMatches(proteinSequence, entries, options)
                .Select(m =>
                {
                    var entry = byAccession[m.Pattern];
                    return new PrositeDatabaseHitItem(m.Start, m.End, m.Sequence, m.Pattern, m.MotifName,
                        entry.Description, entry.Documentation, entry.SkipFlag, m.Score, m.EValue)
                    {
                        LevelTag = m.LevelTag,
                    };
                })
                .ToArray();
        }

        PrositeProfileHitItem[] profileHits = [];
        int profilesScanned = 0;
        if (scanProfiles && (!selected || requestedProfiles.Length > 0))
        {
            var profiles = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.LoadPrositeProfiles(entries, requestedProfiles, skipFrequent);
            var byAccession = profiles.DistinctBy(p => p.Entry.Accession).ToDictionary(p => p.Entry.Accession, p => p.Entry);
            profilesScanned = profiles.Count;
            profileHits = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
                .FindPrositeProfileMatches(proteinSequence, profiles,
                    new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PrositeProfileDatabaseScanOptions(profileLevel, postProcessProfiles, skipFrequent, accessions)
                    {
                        RepeatRulesForAllProfiles = repeatRulesForAllProfiles,
                        PostProcessingAccessions = followed,
                    })
                .Select(h =>
                {
                    var entry = byAccession[h.Accession];
                    var m = h.Match;
                    return new PrositeProfileHitItem(m.Start, m.End, proteinSequence[m.Start..(m.End + 1)], h.Accession, h.Id,
                        entry.Description, entry.Documentation, entry.SkipFlag, m.RawScore, m.NormalizedScore, h.Level, h.LevelTag,
                        m.ProfileStart, m.ProfileEnd, m.Alignment);
                })
                .ToArray();
        }

        int profilesNotScanned = (selected ? requestedProfiles.Length : profileAccessions.Count) - profilesScanned;
        return new ScanPrositeDatabaseResult(
            entries.Count, patternsScanned, patternsSkipped, profilesNotScanned, hits, profilesScanned, profileHits);
    }

    [McpServerTool(Name = "scan_prosite_profile", Title = "Protein — Search with a PROSITE Generalized Profile", ReadOnly = true)]
    [Description("Search a sequence with one generalized profile that you supply as text (a pftools .prf file or a PROSITE MATRIX entry), as pfsearch/pfscan do. Returns the disjoint matches at or above a cut-off with raw and normalized score, level and alignment. No post-processing rules (use scan_prosite_database for ps_scan behaviour). Positions are 0-based inclusive, profile positions 1-based.")]
    public static ScanPrositeProfileResult ScanPrositeProfile(
        [Description("Sequence to search, in the alphabet of the profile (usually protein).")] string sequence,
        [Description("Text of one profile entry: its MA lines (content from column 6), with ID/AC/DE lines and the closing // if present.")] string profileText,
        [Description("pfscan -C: cut-off level whose score selects the matches (default 0; -1 adds weak matches in PROSITE profiles).")] int level = 0,
        [Description("pfsearch -M: normalization mode to use; it needs a cut-off at level 0. Default: the one with the highest priority.")] int? normalizationMode = null,
        [Description("pfscan -r: use raw scores; matches get no normalized score (default false).")] bool useRawScores = false,
        [Description("pfsearch -u: report only the best match (default false).")] bool bestOnly = false,
        [Description("pfsearch -C with an integer: select matches with at least this raw score instead of using level.")] int? rawCutOff = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (string.IsNullOrWhiteSpace(profileText))
            throw new ArgumentException("profileText cannot be null or empty", nameof(profileText));

        var profile = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.ReadPrositeProfile(profileText);
        var matches = profile.Profile
            .FindMatches(sequence, new global::Seqeron.Genomics.Analysis.PrositeProfileScanOptions(
                level, normalizationMode, useRawScores, bestOnly, rawCutOff))
            .Select(m => new PrositeProfileMatchItem(m.Start, m.End, sequence[m.Start..(m.End + 1)], m.RawScore,
                m.NormalizedScore, m.Level, m.LevelText, m.ProfileStart, m.ProfileEnd, m.Alignment))
            .ToArray();
        return new ScanPrositeProfileResult(
            profile.Entry.Accession, profile.Entry.Id, profile.Entry.Description, profile.Profile.Length,
            profile.Profile.IsCircular, matches);
    }

    [McpServerTool(Name = "prosite_to_regex", Title = "Protein — PROSITE → Regex", ReadOnly = true)]
    [Description("Translate a PROSITE pattern string to a .NET regex string.")]
    public static PrositeRegexResult PrositeToRegex(
        [Description("PROSITE-format pattern.")] string prositePattern,
        [Description("True: translate the ambiguity codes B (N or D) and Z (Q or E) as ps_scan does; this is the regex find_motif_by_prosite uses by default. False (default): letters are literal.")] bool matchAmbiguityCodes = false)
    {
        if (string.IsNullOrEmpty(prositePattern))
            throw new ArgumentException("PROSITE pattern cannot be null or empty", nameof(prositePattern));

        var regex = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .ConvertPrositeToRegex(prositePattern, matchAmbiguityCodes);
        return new PrositeRegexResult(regex);
    }

    [McpServerTool(Name = "prosite_expected_matches", Title = "Protein — Expected Random Matches of a PROSITE Pattern", ReadOnly = true)]
    [Description("Expected number of random matches of a PROSITE pattern in a given number of residues (Swiss-Prot composition), the statistic ScanProsite prints for a user pattern. A large value means that a hit alone is weak evidence.")]
    public static PrositeExpectedMatchesResult PrositeExpectedMatches(
        [Description("PROSITE-format pattern.")] string prositePattern,
        [Description("Number of residues searched, >= 0 (default 50000000, as ScanProsite; use the protein length for one protein). Run time grows with this number when the pattern has a Kleene star (*).")] int residueCount = 50_000_000)
    {
        if (string.IsNullOrEmpty(prositePattern))
            throw new ArgumentException("PROSITE pattern cannot be null or empty", nameof(prositePattern));

        return new PrositeExpectedMatchesResult(
            global::Seqeron.Genomics.Analysis.ProteinMotifFinder.ExpectedRandomMatches(prositePattern, residueCount));
    }

    [McpServerTool(Name = "predict_signal_peptide", Title = "Protein — Signal Peptide (von Heijne)", ReadOnly = true)]
    [Description("von Heijne (1986) weight-matrix signal-peptide cleavage-site prediction (EMBOSS sigcleave). Scans the whole chain by default; set searchLength=40 (original paper) to decide whether a protein has a signal peptide.")]
    public static SignalPeptideResult PredictSignalPeptide(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Score against the prokaryotic matrix instead of the default eukaryotic one.")] bool prokaryote = false,
        [Description("Acceptance threshold for isLikelySignalPeptide (default 3.5; PSORT uses 7.5 with the prokaryotic matrix).")] double minWeight = 3.5,
        [Description("Last position that may be the first mature residue; 40 = von Heijne (1986). Default: whole chain, as sigcleave.")] int? searchLength = null,
        [Description("Replacement of a zero count at positions -3 and -1: false (default) = 1e-10 (von Heijne 1987, sigcleave), true = 1/N (von Heijne 1986).")] bool originalZeroCounts = false,
        [Description("Also score sites with fewer than 13 upstream residues exactly as EMBOSS sigcleave 6.6.0 does (default false). Only to reproduce its report: residue 1 is scored as position -13, so the values do not measure a cleavage site.")] bool truncatedWindows = false)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var sp = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .PredictSignalPeptide(proteinSequence,
                new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.SignalPeptideScanOptions(
                    prokaryote, minWeight, searchLength ?? int.MaxValue, originalZeroCounts, truncatedWindows));
        if (sp is null)
            return new SignalPeptideResult(false, 0, 0.0, "", "", false);
        var v = sp.Value;
        return new SignalPeptideResult(true, v.CleavagePosition, v.Score, v.SignalSequence, v.WindowSequence, v.IsLikelySignalPeptide);
    }

    [McpServerTool(Name = "find_signal_peptide_cleavage_sites", Title = "Protein — All Signal-Peptide Cleavage Sites", ReadOnly = true)]
    [Description("Every signal-peptide cleavage site that scores at least minWeight by the von Heijne weight matrix, best first (the EMBOSS sigcleave report). Use it to see alternative sites; predict_signal_peptide returns only the best one.")]
    public static FindSignalPeptideCleavageSitesResult FindSignalPeptideCleavageSites(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Score against the prokaryotic matrix instead of the default eukaryotic one.")] bool prokaryote = false,
        [Description("Lowest score of a reported site (default 3.5; PSORT uses 7.5 with the prokaryotic matrix).")] double minWeight = 3.5,
        [Description("Last position that may be the first mature residue; 40 = von Heijne (1986). Default: whole chain, as sigcleave.")] int? searchLength = null,
        [Description("Replacement of a zero count at positions -3 and -1: false (default) = 1e-10 (von Heijne 1987, sigcleave), true = 1/N (von Heijne 1986).")] bool originalZeroCounts = false,
        [Description("Also score sites with fewer than 13 upstream residues exactly as EMBOSS sigcleave 6.6.0 does (default false). Only to reproduce its report: residue 1 is scored as position -13, so the values do not measure a cleavage site.")] bool truncatedWindows = false)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindSignalPeptideCleavageSites(proteinSequence,
                new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.SignalPeptideScanOptions(
                    prokaryote, minWeight, searchLength ?? int.MaxValue, originalZeroCounts, truncatedWindows))
            .Select(s => new SignalPeptideCleavageSiteItem(s.CleavagePosition, s.Score, s.SignalSequence, s.WindowSequence))
            .ToArray();
        return new FindSignalPeptideCleavageSitesResult(items);
    }

    [McpServerTool(Name = "predict_transmembrane_helices", Title = "Protein — Transmembrane Helices (Kyte-Doolittle / TopPred)", ReadOnly = true)]
    [Description("Transmembrane helix prediction: Kyte-Doolittle hydropathy windows (default), or TopPred (von Heijne 1992), which also ranks membrane topologies by the positive-inside rule.")]
    public static PredictTransmembraneHelicesResult PredictTransmembraneHelices(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Kyte-Doolittle sliding window size (default 19).")] int windowSize = 19,
        [Description("Kyte-Doolittle hydropathy threshold; a window mean must be greater (default 1.6).")] double threshold = 1.6,
        [Description("'kyte-doolittle' (default) or 'toppred'; toppred uses its own parameters and ignores windowSize and threshold.")] string method = "kyte-doolittle",
        [Description("TopPred only: true for a eukaryotic protein (the N-terminal charge always counts).")] bool eukaryote = false,
        [Description("TopPred only: score from which a segment is certain (default 1.0).")] double certainCutoff = 1.0,
        [Description("TopPred only: score above which a segment is a candidate (default 0.6).")] double putativeCutoff = 0.6,
        [Description("TopPred only: length of the fully weighted window core (default 11).")] int coreWindow = 11,
        [Description("TopPred only: length of each triangular window flank (default 5); 0 = rectangular window. A segment is coreWindow + 2 * wedgeWindow residues long.")] int wedgeWindow = 5,
        [Description("TopPred only: fewest residues between two segments (default 2).")] int minSegmentSpacing = 2,
        [Description("TopPred only: longest loop whose Lys+Arg content counts for the orientation (default 60).")] int criticalLoopLength = 60,
        [Description("TopPred only: hydrophobicity scale 'GES' (default), 'GVH' (von Heijne 1992) or 'KD' (Kyte-Doolittle). The default cutoffs are for GES.")] string scale = "GES",
        [Description("TopPred only: most topologies returned (default 16, as TopPred; at most 1024 exist). topologyCount gives the number found.")] int maxTopologies = 16)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (string.Equals(method, "toppred", StringComparison.OrdinalIgnoreCase))
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(maxTopologies, 1);
            return PredictMembraneTopology(
                proteinSequence,
                new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.MembraneTopologyOptions
                {
                    Eukaryote = eukaryote,
                    CertainCutoff = certainCutoff,
                    PutativeCutoff = putativeCutoff,
                    CoreWindow = coreWindow,
                    WedgeWindow = wedgeWindow,
                    MinSegmentSpacing = minSegmentSpacing,
                    CriticalLoopLength = criticalLoopLength,
                    Scale = ResolveTopPredScale(scale),
                },
                maxTopologies);
        }

        if (!string.Equals(method, "kyte-doolittle", StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException("Method must be 'kyte-doolittle' or 'toppred'", nameof(method));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .PredictTransmembraneHelices(proteinSequence, windowSize, threshold)
            .Select(t => new RegionScoreItem(t.Start, t.End, t.Score))
            .ToArray();
        return new PredictTransmembraneHelicesResult(items);
    }

    // Names of the scale files shipped with TopPred (GES-scale, GVH-scale, KD-scale).
    private static IReadOnlyDictionary<char, double> ResolveTopPredScale(string? scale) =>
        scale?.ToUpperInvariant() switch
        {
            "GES" => ProteinScales.GoldmanEngelmanSteitz,
            "GVH" => ProteinScales.VonHeijne1992,
            "KD" => ProteinScales.KyteDoolittle,
            _ => throw new ArgumentException("Scale must be 'GES', 'GVH' or 'KD'", nameof(scale)),
        };

    private static PredictTransmembraneHelicesResult PredictMembraneTopology(
        string proteinSequence, global::Seqeron.Genomics.Analysis.ProteinMotifFinder.MembraneTopologyOptions options, int maxTopologies)
    {
        var prediction = global::Seqeron.Genomics.Analysis.ProteinMotifFinder.PredictMembraneTopology(proteinSequence, options);

        var topologies = prediction.Topologies
            .Take(maxTopologies)
            .Select(t => new MembraneTopologyItem(
                ToItems(t.Segments),
                t.Loops.Select(l => new MembraneLoopItem(l.Start, l.End, l.LysArgCount, l.Side.ToString())
                {
                    CytExtDistance = l.CytExtDistance,
                }).ToArray(),
                t.ChargeBias,
                t.NTerminus.ToString(),
                t.CytExtDifference,
                t.NTerminalChargeDifference,
                t.Probability))
            .ToArray();
        return new PredictTransmembraneHelicesResult(ToItems(prediction.CandidateSegments), topologies)
        {
            TopologyCount = prediction.Topologies.Count,
            TopologiesTruncated = prediction.Topologies.Count > topologies.Length,
        };

        static RegionScoreItem[] ToItems(IEnumerable<global::Seqeron.Genomics.Analysis.ProteinMotifFinder.MembraneSegment> segments) =>
            segments.Select(s => new RegionScoreItem(s.Start, s.End, s.Score)
            {
                IsCertain = s.IsCertain,
                Probability = s.Probability,
            }).ToArray();
    }

    [McpServerTool(Name = "predict_coiled_coils", Title = "Protein — Coiled-Coils (COILS)", ReadOnly = true)]
    [Description("Coiled-coil regions by the COILS method (Lupas 1991): heptad residue frequencies in a sliding window, converted to a probability per residue. Score = highest probability in the region.")]
    public static PredictCoiledCoilsResult PredictCoiledCoils(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Window size: 14, 21 or 28 (default 28).")] int windowSize = 28,
        [Description("Lowest coiled-coil probability of a region's residues (default 0.5).")] double threshold = 0.5,
        [Description("Residue-frequency matrix: 'MTIDK' (default) or 'MTK' (the 1991 paper).")] string matrix = "MTIDK",
        [Description("True: weight the core positions a and d 2.5 times (ncoils -w); rejects charged or Gln-rich sequences without a hydrophobic core.")] bool weightCorePositions = false,
        [Description("True: score each window in all seven registers (as EMBOSS pepcoil); predicts more and longer regions.")] bool scoreAllRegisters = false)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var options = CreateCoiledCoilOptions(windowSize, matrix, weightCorePositions, scoreAllRegisters) with { Threshold = threshold };
        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .PredictCoiledCoils(proteinSequence, options)
            .Select(t => new RegionScoreItem(t.Start, t.End, t.Score))
            .ToArray();
        return new PredictCoiledCoilsResult(items);
    }

    [McpServerTool(Name = "coiled_coil_profile", Title = "Protein — Coiled-Coil Profile per Residue (COILS)", ReadOnly = true)]
    [Description("COILS score, coiled-coil probability and heptad position (a-g) of every residue, the per-residue output of ncoils. Use it to plot the prediction or to read the heptad register; predict_coiled_coils returns the regions above a probability threshold.")]
    public static CoiledCoilProfileResult CoiledCoilProfile(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Window size: 14, 21 or 28 (default 28).")] int windowSize = 28,
        [Description("Residue-frequency matrix: 'MTIDK' (default) or 'MTK' (the 1991 paper).")] string matrix = "MTIDK",
        [Description("True: weight the core positions a and d 2.5 times (ncoils -w).")] bool weightCorePositions = false,
        [Description("True: score each window in all seven registers (as EMBOSS pepcoil).")] bool scoreAllRegisters = false)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .PredictCoiledCoilProfile(proteinSequence, CreateCoiledCoilOptions(windowSize, matrix, weightCorePositions, scoreAllRegisters))
            .Select(r => new CoiledCoilResidueItem(r.Position, r.HeptadPosition.ToString(), r.Score, r.Probability))
            .ToArray();
        return new CoiledCoilProfileResult(items);
    }

    private static global::Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilOptions CreateCoiledCoilOptions(
        int windowSize, string? matrix, bool weightCorePositions, bool scoreAllRegisters)
    {
        if (windowSize is not (14 or 21 or 28))
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be 14, 21 or 28");

        return new global::Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilOptions
        {
            Matrix = matrix?.ToUpperInvariant() switch
            {
                "MTIDK" => global::Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilMatrix.Mtidk,
                "MTK" => global::Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilMatrix.Mtk,
                _ => throw new ArgumentException("Matrix must be 'MTIDK' or 'MTK'", nameof(matrix)),
            },
            WindowSize = windowSize,
            WeightCorePositions = weightCorePositions,
            ScoreAllRegisters = scoreAllRegisters,
        };
    }

    [McpServerTool(Name = "find_protein_low_complexity_regions", Title = "Protein — Low-Complexity Regions", ReadOnly = true)]
    [Description("Low-complexity regions in a protein by the two-stage SEG algorithm (Wootton & Federhen 1993/1996; the regions NCBI segmasker masks): windows with Shannon entropy <= K1 trigger, windows <= K2 extend, then each raw segment is reduced to its lowest-probability subsequence. Coordinates are 0-based inclusive; complexity is the entropy (bits/residue) of the whole region.")]
    public static FindProteinLowComplexityRegionsResult FindProteinLowComplexityRegions(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Sliding window size W (default 12).")] int windowSize = 12,
        [Description("Trigger complexity K1 in bits/residue (default 2.2).")] double triggerComplexity = 2.2,
        [Description("Extension complexity K2 in bits/residue (default 2.5).")] double extensionComplexity = 2.5,
        [Description("Trim limit in residues (seg -t): 50 as BLAST+ (default), 100 as the stand-alone seg program.")] int maxTrim = 50,
        [Description("Most non-standard symbols (X, B, Z, U, *, ...) in an evaluated window: 2 as BLAST+ (default), -1 = no limit as the stand-alone seg program.")] int maxNonStandardResidues = 2,
        [Description("Minimum length of a high-complexity segment (seg -m, default 0); shorter ones are merged into the adjacent regions. Ignored when mergeOverlaps is false.")] int minHighComplexityLength = 0,
        [Description("False: report overlapping segments one by one (seg -o). Default true: merge them.")] bool mergeOverlaps = true,
        [Description("Program to reproduce exactly where SEG implementations disagree: 'none' (default, keeps every segment), 'segmasker' (BLAST+, loses some left-trim segments) or 'seg' (the stand-alone program; its defaults also need maxTrim 100 and maxNonStandardResidues -1).")] string compatibility = "none")
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (maxTrim < 0)
            throw new ArgumentOutOfRangeException(nameof(maxTrim), "Trim limit must be at least 0");
        if (maxNonStandardResidues < -1)
            throw new ArgumentOutOfRangeException(nameof(maxNonStandardResidues), "Limit on non-standard residues must be at least -1");
        if (minHighComplexityLength < 0)
            throw new ArgumentOutOfRangeException(nameof(minHighComplexityLength), "Minimum high-complexity length must be at least 0");

        var options = new global::Seqeron.Genomics.Alignment.SegOptions
        {
            Window = windowSize,
            Locut = triggerComplexity,
            Hicut = extensionComplexity,
            MaxTrim = maxTrim,
            MaxNonStandardResidues = maxNonStandardResidues < 0 ? null : maxNonStandardResidues,
            MinHighComplexityLength = minHighComplexityLength,
            MergeOverlaps = mergeOverlaps,
            Compatibility = compatibility?.ToLowerInvariant() switch
            {
                "none" => global::Seqeron.Genomics.Alignment.SegCompatibility.None,
                "segmasker" => global::Seqeron.Genomics.Alignment.SegCompatibility.BlastPlus,
                "seg" => global::Seqeron.Genomics.Alignment.SegCompatibility.NcbiSeg,
                _ => throw new ArgumentException("Compatibility must be 'none', 'segmasker' or 'seg'", nameof(compatibility)),
            },
        };

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindLowComplexityRegions(proteinSequence, options)
            .Select(t => new ProteinLowComplexityItem(t.Start, t.End, t.Complexity))
            .ToArray();
        return new FindProteinLowComplexityRegionsResult(items);
    }

    [McpServerTool(Name = "find_protein_domains", Title = "Protein — Common Domains", ReadOnly = true)]
    [Description("Detect common protein domains with EXACT PROSITE patterns: zinc finger C2H2 (PS00028), WD-repeats (PS00678), protein kinase ATP-binding region (PS00107), ATP/GTP-binding P-loop / Walker A (PS00017). Profile-only domains (SH3 PS50002, PDZ PS50106) have no pattern: use find_protein_domains_hmm for SH3, PDZ and WD40, and hmmsearch with a Pfam profile for any other family.")]
    public static FindProteinDomainsResult FindProteinDomains(
        [Description("Protein sequence.")] string proteinSequence)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var items = global::Seqeron.Genomics.Analysis.ProteinMotifFinder
            .FindDomains(proteinSequence)
            .Select(d => new ProteinDomainItem(d.Name, d.Accession, d.Start, d.End, d.Score, d.Description))
            .ToArray();
        return new FindProteinDomainsResult(items);
    }

    [McpServerTool(Name = "find_protein_domains_hmm", Title = "Protein — SH3 / PDZ / WD40 Domains (Pfam HMM)", ReadOnly = true)]
    [Description("Find SH3 (PF00018), PDZ (PF00595) and WD40 (PF00400) domains with the bundled Pfam profile HMMs, as hmmsearch --cut_ga does: every domain with its envelope, bit score and E-value. More sensitive than the PROSITE patterns of find_protein_domains. For other families give their profile to hmmsearch.")]
    public static FindProteinDomainsHmmResult FindProteinDomainsHmm(
        [Description("Protein sequence.")] string proteinSequence,
        [Description("Lowest bit score of the protein and of each domain, for all three families (hmmsearch -T and --domT). Default: the curated Pfam gathering (GA) cutoffs of each family.")] double? minBitScore = null,
        [Description("Number of sequences searched, Z >= 0 (default 1). It scales the E-values and does not change which domains are reported.")] double databaseSize = 1)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(proteinSequence));

        var hits = minBitScore is { } threshold
            ? global::Seqeron.Genomics.Analysis.ProteinMotifFinder.FindDomainHitsByHmm(proteinSequence, databaseSize, threshold)
            : global::Seqeron.Genomics.Analysis.ProteinMotifFinder.FindDomainHitsByHmm(proteinSequence, databaseSize);
        return new FindProteinDomainsHmmResult(hits
            .Select(h => new ProteinDomainHmmItem(h.Name, h.Accession, h.Start, h.End, h.Score, h.EValue, h.Description))
            .ToArray());
    }

    [McpServerTool(Name = "hmmsearch", Title = "Protein — Search Sequences with HMMER3 Profiles", ReadOnly = true)]
    [Description("Search protein sequences with one or more HMMER3 profile HMMs, e.g. from Pfam (hmmsearch 3.4 with its options and defaults). Returns per profile the reported sequences, best first, and their domains with bit scores, E-values and envelope / alignment / profile coordinates (1-based inclusive, as HMMER).")]
    public static HmmSearchToolResult HmmSearch(
        [Description("Text of a HMMER3 ASCII profile file (amino acids, calibrated); may hold several profiles, each ending with //.")] string hmmText,
        [Description("Protein sequences to search: { name, sequence }.")] HmmSearchTargetInput[] targets,
        [Description("Model cutoffs instead of all E-value and score thresholds: 'none' (default), 'ga' (--cut_ga, gathering, as Pfam), 'tc' (--cut_tc) or 'nc' (--cut_nc). The profile must have that line.")] string cutoff = "none",
        [Description("Highest E-value of a reported sequence (-E, default 10).")] double maxEValue = 10,
        [Description("Lowest bit score of a reported sequence (-T); replaces maxEValue.")] double? minScore = null,
        [Description("Highest conditional E-value of a reported domain (--domE, default 10).")] double maxDomainEValue = 10,
        [Description("Lowest bit score of a reported domain (--domT); replaces maxDomainEValue.")] double? minDomainScore = null,
        [Description("Highest E-value of an included sequence (--incE, default 0.01).")] double inclusionEValue = 0.01,
        [Description("Lowest bit score of an included sequence (--incT); replaces inclusionEValue.")] double? inclusionScore = null,
        [Description("Highest conditional E-value of an included domain (--incdomE, default 0.01).")] double inclusionDomainEValue = 0.01,
        [Description("Lowest bit score of an included domain (--incdomT); replaces inclusionDomainEValue.")] double? inclusionDomainScore = null,
        [Description("Database size for the E-values (-Z). Default: number of targets.")] double? z = null,
        [Description("Domain search space for the conditional E-values (--domZ). Default: number of reported sequences.")] double? domZ = null,
        [Description("True: switch off all acceleration filters (--max); slower, finds a few more weak hits.")] bool noFilters = false,
        [Description("P-value limit of the MSV filter (--F1, default 0.02).")] double f1 = 0.02,
        [Description("P-value limit of the Viterbi filter (--F2, default 0.001).")] double f2 = 1e-3,
        [Description("P-value limit of the Forward filter (--F3, default 0.00001).")] double f3 = 1e-5,
        [Description("False: no composition bias filter (--nobias).")] bool biasFilter = true,
        [Description("False: no score correction for biased composition (--nonull2).")] bool null2 = true)
    {
        RequireItems(targets);
        if (string.IsNullOrWhiteSpace(hmmText))
            throw new ArgumentException("Profile text cannot be null or empty", nameof(hmmText));
        if (targets is null || targets.Length == 0)
            throw new ArgumentException("At least one target sequence is required", nameof(targets));
        if (targets.Any(t => string.IsNullOrEmpty(t?.Sequence)))
            throw new ArgumentException("Target sequences cannot be null or empty", nameof(targets));
        foreach (double? positive in new[] { maxEValue, maxDomainEValue, inclusionEValue, inclusionDomainEValue, z, domZ })
        {
            if (positive is not (null or > 0))
                throw new ArgumentOutOfRangeException(nameof(maxEValue), "E-value limits, z and domZ must be greater than 0");
        }

        var options = new Plan7ProfileHmm.HmmSearchOptions(
            maxEValue, minScore, maxDomainEValue, minDomainScore,
            inclusionEValue, inclusionScore, inclusionDomainEValue, inclusionDomainScore,
            z, domZ,
            cutoff?.ToUpperInvariant() switch
            {
                "NONE" => Plan7ProfileHmm.ModelCutoff.None,
                "GA" => Plan7ProfileHmm.ModelCutoff.Gathering,
                "TC" => Plan7ProfileHmm.ModelCutoff.Trusted,
                "NC" => Plan7ProfileHmm.ModelCutoff.Noise,
                _ => throw new ArgumentException("Cutoff must be 'none', 'ga', 'tc' or 'nc'", nameof(cutoff)),
            },
            noFilters ? Plan7ProfileHmm.Plan7SearchOptions.Max : new Plan7ProfileHmm.Plan7SearchOptions(true, f1, f2, f3, biasFilter),
            null2);
        var database = targets.Select(t => (t.Name ?? string.Empty, t.Sequence)).ToArray();

        using var reader = new StringReader(hmmText);
        return new HmmSearchToolResult(Plan7ProfileHmm.ParseAll(reader)
            .Select(hmm =>
            {
                var result = hmm.HmmSearch(database, options);
                return new HmmSearchProfileItem(
                    hmm.Name, hmm.Accession, hmm.Description, hmm.Length, result.Z, result.DomZ, result.Hits.Select(ToItem).ToArray());
            })
            .ToArray());

        static HmmSearchHitItem ToItem(Plan7ProfileHmm.HmmSearchHit hit)
        {
            var domains = hit.Domains
                .Where(d => d.Reported)
                .Select(d => new HmmSearchDomainItem(
                    d.Hit.Envelope.EnvelopeStart, d.Hit.Envelope.EnvelopeEnd,
                    d.Hit.AlignmentStart, d.Hit.AlignmentEnd,
                    d.Hit.HmmFrom, d.Hit.HmmTo,
                    d.Hit.Envelope.BitScore, d.Hit.Envelope.BiasBits,
                    d.ConditionalEValue, d.IndependentEValue, d.Included,
                    d.Hit.StatePath, d.Hit.AlignedTarget))
                .ToArray();
            return new HmmSearchHitItem(
                hit.Name, hit.EValue, hit.Hit.BitScore, hit.Hit.BiasBits, hit.Included, domains, hit.Domains.Count - domains.Length);
        }
    }

    [McpServerTool(Name = "hmmalign", Title = "Protein — Align Sequences to a HMMER3 Profile", ReadOnly = true)]
    [Description("Align protein sequences to one HMMER3 profile HMM, e.g. a Pfam family (hmmalign 3.4): every sequence gets its whole-sequence optimal-accuracy alignment with 1-based inclusive sequence and profile coordinates, M/I/D state path, posterior probability codes and the residues in the profile's match columns. No score or threshold: use hmmsearch to decide whether a sequence belongs to the family.")]
    public static HmmAlignToolResult HmmAlign(
        [Description("Text of a HMMER3 ASCII profile file (amino acids) holding exactly one profile.")] string hmmText,
        [Description("Protein sequences to align: { name, sequence }.")] HmmSearchTargetInput[] sequences)
    {
        RequireItems(sequences);
        if (string.IsNullOrWhiteSpace(hmmText))
            throw new ArgumentException("Profile text cannot be null or empty", nameof(hmmText));
        if (sequences is null || sequences.Length == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (sequences.Any(s => string.IsNullOrEmpty(s?.Sequence)))
            throw new ArgumentException("Sequences cannot be null or empty", nameof(sequences));

        using var reader = new StringReader(hmmText);
        var profiles = Plan7ProfileHmm.ParseAll(reader).Take(2).ToArray();
        if (profiles.Length != 1) // hmmalign.c: "HMM file %s does not contain just one HMM"
            throw new ArgumentException("The profile text must hold exactly one profile", nameof(hmmText));

        var hmm = profiles[0];
        return new HmmAlignToolResult(hmm.Name, hmm.Accession, hmm.Description, hmm.Length, sequences
            .Select(s => new HmmAlignItem(
                s.Name ?? string.Empty,
                hmm.AlignSequence(s.Sequence) is { } a
                    ? new HmmAlignment(
                        a.AlignmentStart, a.AlignmentEnd, a.HmmFrom, a.HmmTo,
                        a.StatePath, a.AlignedTarget, a.PosteriorProbabilities, a.MatchColumns)
                    : null))
            .ToArray());
    }

    #endregion

    #region SequenceComplexity

    [McpServerTool(Name = "windowed_complexity", Title = "Complexity — Sliding Window (DNA)", ReadOnly = true)]
    [Description("Sliding-window Shannon entropy (bits) + linguistic complexity (word lengths 1..lcMaxWordLength) for a DNA sequence. IUPAC codes (e.g. N) are accepted; windows containing a non-ACGT symbol are skipped (BBDuk convention).")]
    public static WindowedComplexityResult WindowedComplexity(
        [Description("DNA sequence (A/C/G/T + IUPAC codes).")] string sequence,
        [Description("Window size (default 64).")] int windowSize = 64,
        [Description("Step size (default 10).")] int stepSize = 10,
        [Description("Per-window linguistic-complexity word-length cap (default 6; >= windowSize gives the all-length LC).")] int lcMaxWordLength = 6)
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .CalculateWindowedComplexity(dna, windowSize, stepSize, lcMaxWordLength)
            .Select(p => new ComplexityPointItem(p.Position, p.ShannonEntropy, p.LinguisticComplexity, p.WindowStart, p.WindowEnd))
            .ToArray();
        return new WindowedComplexityResult(items);
    }

    [McpServerTool(Name = "find_low_complexity_regions", Title = "Complexity — Low-Complexity Regions (DNA)", ReadOnly = true)]
    [Description("Low-complexity DNA regions = union of low-entropy sliding windows. method 'shannon' (default): per-base Shannon entropy in bits < entropyThreshold. method 'bbduk': exactly what `bbduk.sh entropy=<entropyThreshold> entropymask=t entropywindow=<windowSize> entropyk=<entropyK>` masks (k-mer entropy normalised to 0-1; BBDuk defaults window 50, k 5). Windows containing N/IUPAC codes are never flagged.")]
    public static FindLowComplexityRegionsResult FindLowComplexityRegions(
        [Description("DNA sequence (A/C/G/T + IUPAC codes).")] string sequence,
        [Description("Window size (default 64; BBDuk's entropywindow default is 50).")] int windowSize = 64,
        [Description("Entropy threshold: bits for 'shannon' (default 1.0); BBDuk entropy cutoff in [0,1] for 'bbduk'.")] double entropyThreshold = 1.0,
        [Description("'shannon' (default) or 'bbduk'.")] string method = "shannon",
        [Description("k-mer length for method 'bbduk' (BBDuk entropyk, 1-15, default 5).")] int entropyK = 5)
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        IEnumerable<global::Seqeron.Genomics.Analysis.LowComplexityRegion> regions = (method ?? "shannon").ToLowerInvariant() switch
        {
            "shannon" => global::Seqeron.Genomics.Analysis.SequenceComplexity
                .FindLowComplexityRegions(dna, windowSize, entropyThreshold),
            "bbduk" => global::Seqeron.Genomics.Analysis.SequenceComplexity
                .FindLowEntropyRegionsBbduk(dna, entropyThreshold, windowSize, entropyK),
            _ => throw new ArgumentException("method must be 'shannon' or 'bbduk'", nameof(method)),
        };
        var items = regions
            .Select(r => new DnaLowComplexityItem(r.Start, r.End, r.Length, r.MinEntropy, r.Sequence))
            .ToArray();
        return new FindLowComplexityRegionsResult(items);
    }

    [McpServerTool(Name = "dust_score", Title = "Complexity — DUST Score", ReadOnly = true)]
    [Description("DUST low-complexity score of a DNA sequence (Morgulis et al. 2006; the score thresholded by NCBI dustmasker and lh3/sdust): sum over triplets of c(c-1)/2 divided by (number of triplets - 1). Higher = lower complexity; > 2.0 is dustmasker's default masking level.")]
    public static DustScoreResult DustScore(
        [Description("DNA sequence.")] string sequence,
        [Description("Word size; must be 3 (DUST is defined for triplets only). Kept for compatibility.")] int wordSize = 3)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (wordSize != 3)
            throw new ArgumentOutOfRangeException(nameof(wordSize), "The DUST score is defined for triplets only (word size 3)");

        var score = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .CalculateDustScore(sequence, wordSize);
        return new DustScoreResult(score);
    }

    [McpServerTool(Name = "mask_low_complexity", Title = "Complexity — Mask Low-Complexity Regions (SDUST)", ReadOnly = true)]
    [Description("Mask low-complexity regions of a DNA sequence with the symmetric DUST algorithm (SDUST; Morgulis et al. 2006, identical to lh3/sdust): every perfect interval of at most windowSize bases whose DUST score exceeds the threshold is masked. N and other IUPAC codes are accepted; each maximal A/C/G/T run is scanned independently (sdust's documented contract: \"N effectively breaks input into pieces of independent sequences\"; sdust's code itself carries its scoring window across N). Optional dustmasker linker merge and soft (lower-case) masking. engine='dustmasker' reproduces NCBI dustmasker 2.12.0 output exactly (symdust core, IUPAC scanned as bases, long/terminal N runs masked).")]
    public static MaskLowComplexityResult MaskLowComplexity(
        [Description("DNA sequence (A/C/G/T plus IUPAC codes such as N; case-insensitive).")] string sequence,
        [Description("SDUST window length in bases (default 64, >= 3).")] int windowSize = 64,
        [Description("DUST score threshold; intervals scoring strictly above it are masked (default 2.0 = dustmasker level 20).")] double threshold = 2.0,
        [Description("Mask character (default 'N'; ignored when softMask is true).")] char maskChar = 'N',
        [Description("dustmasker linker: merge masked intervals separated by fewer than linker unmasked bases (1-32, default 1 = sdust/dustmasker default).")] int linker = 1,
        [Description("Soft-mask: lower-case masked bases, upper-case the rest (dustmasker -outfmt fasta). Default false.")] bool softMask = false,
        [Description("DUST engine: 'sdust' (default; lh3/sdust port, non-ACGT symbols split the scan) or 'dustmasker' (exact NCBI dustmasker 2.12.0 parity: IUPAC codes scanned as bases, only N runs longer than the window plus leading/trailing N runs cut the scan and are masked; window 8-64, 10*threshold an integer 2-64).")] string engine = "sdust")
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        var dustEngine = global::Seqeron.Genomics.Analysis.SequenceComplexity.ParseDustEngine(engine);
        var masked = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .MaskLowComplexity(dna, windowSize, threshold, maskChar, linker, softMask, dustEngine);
        return new MaskLowComplexityResult(masked);
    }

    // Accepts A/C/G/T + IUPAC ambiguity codes (N, R, Y, …) for tools whose algorithm handles them (sdust).
    private static string RequireIupacDna(string sequence, string paramName)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", paramName);
        if (!global::Seqeron.Genomics.Core.SequenceExtensions.IsValidIupacDna(sequence.AsSpan()))
            throw new ArgumentException("Invalid DNA sequence (A/C/G/T and IUPAC codes only)", paramName);
        return sequence;
    }

    // As RequireIupacDna, naming the first offending symbol and its 0-based position (SequenceExtensions.IndexOfInvalidIupacDna).
    private static void RequireIupacDnaSymbols(string sequence, string paramName)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", paramName);
        int bad = sequence.AsSpan().IndexOfInvalidIupacDna();
        if (bad >= 0)
            throw new ArgumentException($"Invalid IUPAC DNA symbol '{sequence[bad]}' at position {bad}", paramName);
    }

    [McpServerTool(Name = "compression_ratio", Title = "Complexity — Compression Ratio", ReadOnly = true)]
    [Description("Estimate sequence repetitiveness as the normalized Lempel-Ziv complexity c/(n/log_b(n)). Lower values indicate more repetitive/less complex sequences.")]
    public static CompressionRatioResult CompressionRatio(
        [Description("Sequence.")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var ratio = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .EstimateCompressionRatio(sequence);
        return new CompressionRatioResult(ratio);
    }

    [McpServerTool(Name = "find_low_complexity_intervals", Title = "Complexity — SDUST Low-Complexity Intervals", ReadOnly = true)]
    [Description("SDUST low-complexity intervals (Morgulis et al. 2006; lh3/sdust native output, dustmasker -outfmt interval with end+1) as 0-based half-open [start, end) pairs in ascending order — the intervals that mask_low_complexity masks. N and other IUPAC codes split the scan into independent ACGT runs. Optional dustmasker linker merge. engine='dustmasker' returns exactly NCBI dustmasker 2.12.0 -outfmt interval (end+1), including masked N runs longer than the window and leading/trailing N runs.")]
    public static FindLowComplexityIntervalsResult FindLowComplexityIntervals(
        [Description("DNA sequence (A/C/G/T plus IUPAC codes such as N; case-insensitive).")] string sequence,
        [Description("SDUST window length in bases (default 64, >= 3).")] int windowSize = 64,
        [Description("DUST score threshold; intervals scoring strictly above it are reported (default 2.0 = dustmasker level 20).")] double threshold = 2.0,
        [Description("dustmasker linker: merge intervals separated by fewer than linker unmasked bases (1-32, default 1 = sdust/dustmasker default).")] int linker = 1,
        [Description("DUST engine: 'sdust' (default; lh3/sdust port, non-ACGT symbols split the scan) or 'dustmasker' (exact NCBI dustmasker 2.12.0 parity: IUPAC codes scanned as bases, only N runs longer than the window plus leading/trailing N runs cut the scan and are masked; window 8-64, 10*threshold an integer 2-64).")] string engine = "sdust")
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        var dustEngine = global::Seqeron.Genomics.Analysis.SequenceComplexity.ParseDustEngine(engine);
        var items = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .FindLowComplexityIntervals(dna, windowSize, threshold, linker, dustEngine)
            .Select(p => new ComplexityIntervalItem(p.Start, p.End, p.End - p.Start))
            .ToArray();
        return new FindLowComplexityIntervalsResult(items);
    }

    [McpServerTool(Name = "longdust_score", Title = "Complexity — Longdust Score", ReadOnly = true)]
    [Description("Longdust complexity score of a whole sequence (Li & Li 2025, lh3/longdust): S_L(x) = sum_t log c_x(t)! - f(l(x)/4^k) over the k-mers t of x, the k-mer generalisation of the DUST score. Higher = lower complexity; longdust calls x low-complexity when S_L(x) - T*l(x) > 0 (T = 0.6), l(x) = |x| - k + 1. k-mers containing non-ACGT symbols are not counted but still count in l.")]
    public static LongdustScoreResult LongdustScore(
        [Description("DNA sequence (A/C/G/T plus IUPAC codes; case-insensitive).")] string sequence,
        [Description("k-mer length (1-14, default 7 = longdust -k).")] int k = 7,
        [Description("Optional genome GC fraction in (0, 1) for longdust's GC correction (-g); omit for uniform base composition.")] double? gcContent = null)
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        var score = global::Seqeron.Genomics.Analysis.SequenceComplexity.CalculateLongdustScore(dna, k, gcContent);
        return new LongdustScoreResult(score, Math.Max(0, dna.Length - k + 1));
    }

    [McpServerTool(Name = "find_longdust_regions", Title = "Complexity — Longdust Low-Complexity Regions", ReadOnly = true)]
    [Description("Low-complexity regions with longdust (Li & Li 2025; port of lh3/longdust 1.4-r97), the k-mer generalisation of SDUST for long windows (STRs, VNTRs, satellites). Returns 0-based half-open [start, end) intervals (longdust BED output), by default the union over both strands. Defaults = longdust -k7 -w5000 -t0.6 -e50 -b3.")]
    public static FindLongdustRegionsResult FindLongdustRegions(
        [Description("DNA sequence (A/C/G/T plus IUPAC codes; case-insensitive).")] string sequence,
        [Description("k-mer length (-k, 1-14, default 7).")] int k = 7,
        [Description("Window size in k-mers (-w, 1-65534, default 5000).")] int windowSize = 5000,
        [Description("Score threshold T per k-mer (-t, > 0, default 0.6).")] double threshold = 0.6,
        [Description("X-drop length (-e, >= 0, default 50; 0 disables X-drop).")] int xdropLength = 50,
        [Description("Minimum count of the current k-mer in the window before a search starts (-b, >= 2, default 3).")] int minStartCount = 3,
        [Description("Scan the forward strand only (-f; default false = union of both strands).")] bool forwardOnly = false,
        [Description("Guaranteed O(Lw) mode with one forward pass (-a; default false).")] bool approximate = false,
        [Description("Optional genome GC fraction in (0, 1) for GC correction (-g); omit = off.")] double? gcContent = null)
    {
        var dna = RequireIupacDna(sequence, nameof(sequence));
        var items = global::Seqeron.Genomics.Analysis.SequenceComplexity
            .FindLongdustRegions(dna, k, windowSize, threshold, xdropLength, minStartCount, forwardOnly, approximate, gcContent)
            .Select(p => new ComplexityIntervalItem(p.Start, p.End, p.End - p.Start))
            .ToArray();
        return new FindLongdustRegionsResult(items);
    }

    [McpServerTool(Name = "lempel_ziv_complexity", Title = "Complexity — Lempel-Ziv (LZ76) Complexity", ReadOnly = true)]
    [Description("Raw Lempel-Ziv (1976) complexity c = number of components of the exhaustive history (Kaspar-Schuster scan, antropy _lz_complexity) and the normalized value c/(n/log_b(n)) (Zhang et al. 2009; antropy lziv_complexity(normalize=True); = compression_ratio). Input is upper-cased; any symbol alphabet.")]
    public static LempelZivComplexityResult LempelZivComplexity(
        [Description("Sequence (any symbols; case-insensitive).")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var raw = global::Seqeron.Genomics.Analysis.SequenceComplexity.CalculateLempelZivComplexity(sequence);
        var normalized = global::Seqeron.Genomics.Analysis.SequenceComplexity.CalculateNormalizedLempelZivComplexity(sequence);
        return new LempelZivComplexityResult(raw, normalized);
    }

    #endregion

    #region ComparativeGenomics

    private static global::Seqeron.Genomics.Analysis.ComparativeGenomics.Gene ToGene(GeneInput g)
        => new(g.Id, g.GenomeId, g.Start, g.End, g.Strand, g.Sequence);

    private static IReadOnlyList<global::Seqeron.Genomics.Analysis.ComparativeGenomics.Gene> ToGenes(GeneInput[]? genes)
        => (genes ?? Array.Empty<GeneInput>()).Select(ToGene).ToList();

    private static SyntenicBlockItem MapBlock(global::Seqeron.Genomics.Analysis.ComparativeGenomics.SyntenicBlock b)
        => new(b.Genome1Id, b.Start1, b.End1, b.Genome2Id, b.Start2, b.End2, b.IsInverted, b.GeneCount, b.Identity, b.Score, b.EValue);

    private static OrthologPairItem MapOrtholog(global::Seqeron.Genomics.Analysis.ComparativeGenomics.OrthologPair o)
        => new(o.Gene1Id, o.Gene2Id, o.Identity, o.Coverage, o.AlignmentLength);

    private static RearrangementEventItem MapRearrangement(global::Seqeron.Genomics.Analysis.ComparativeGenomics.RearrangementEvent e)
        => new(e.Type.ToString(), e.GenomeId, e.Position, e.Length, e.TargetPosition);

    [McpServerTool(Name = "find_syntenic_blocks", Title = "Comparative — Syntenic Blocks", ReadOnly = true)]
    [Description("MCScanX collinear (syntenic) blocks between two genomes from orthologous gene pairs: DP chaining, score cutoff 50×minBlockSize and E-value test. Anchors: orthologMap (one partner per genome-1 gene) or anchorPairs (many-to-many, as MCScanX reads its homology input). Gene start coordinates are required; genomeId names the chromosome. Block identity is null (the anchors carry no identities). For duplicated segments inside one genome (MCScanX -b 1) use find_collinear_blocks_within_genome of the Chromosome server.")]
    public static FindSyntenicBlocksResult FindSyntenicBlocks(
        [Description("Genes of genome 1.")] GeneInput[] genome1Genes,
        [Description("Genes of genome 2.")] GeneInput[] genome2Genes,
        [Description("Mapping from genome1 gene id to genome2 gene id (omit when anchorPairs is given).")] Dictionary<string, string>? orthologMap = null,
        [Description("MCScanX MATCH_SIZE: chain-score cutoff is 50 × this (default 5).")] int minBlockSize = 5,
        [Description("MCScanX MAX_GAPS: maximum intervening genes between anchors (default 25).")] int maxGap = 25,
        [Description("MCScanX E_VALUE: keep blocks with E-value below this (default 1e-5).")] double maxEValue = 1e-5,
        [Description("Many-to-many anchors (gene1Id, gene2Id); a gene may occur in several pairs, unknown ids are ignored. Give this or orthologMap.")] GenePairInput[]? anchorPairs = null,
        [Description("MCScanX OVERLAP_WINDOW: matches sharing a gene within this many genes are collapsed to one anchor (default 5).")] int overlapWindow = 5,
        [Description("Also return a one-line-per-block text rendering (default false).")] bool includeVisualization = false)
    {
        RequireItems(genome1Genes);
        RequireItems(genome2Genes);
        RequireItems(anchorPairs);
        RequireItems(orthologMap);
        if (anchorPairs is not null && orthologMap is { Count: > 0 })
            throw new ArgumentException("Give either orthologMap or anchorPairs, not both", nameof(anchorPairs));

        var pairs = anchorPairs is not null
            ? anchorPairs.Select(p => (p.Gene1Id, p.Gene2Id))
            : (orthologMap ?? new Dictionary<string, string>()).Select(kv => (kv.Key, kv.Value));
        var blocks = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .FindSyntenicBlocksFromAnchorPairs(ToGenes(genome1Genes), ToGenes(genome2Genes), pairs,
                minBlockSize, maxGap, maxEValue, overlapWindow)
            .ToList();
        var visualization = includeVisualization
            ? global::Seqeron.Genomics.Analysis.ComparativeGenomics.VisualizeSynteny(blocks)
            : null;
        return new FindSyntenicBlocksResult(blocks.Select(MapBlock).ToArray(), visualization);
    }

    [McpServerTool(Name = "find_orthologs", Title = "Comparative — Orthologs (Best-Hit)", ReadOnly = true)]
    [Description("Ortholog pairs between two genomes as reciprocal best hits. method 'kmer' (default): 5-mer Jaccard ranking (alignment-free; suited to closely related sequences, not diverged proteins). 'protein_alignment' (amino acids, BLASTP scoring) and 'nucleotide_alignment' (BLASTN) rank by bit score with E-value and coverage filters, as find_reciprocal_best_hits. For in-paralogs use find_inparanoid_groups. Requires Gene.sequence populated.")]
    public static FindOrthologsResult FindOrthologs(
        [Description("Genes of genome 1 (with sequence).")] GeneInput[] genome1Genes,
        [Description("Genes of genome 2 (with sequence).")] GeneInput[] genome2Genes,
        [Description("Minimum 5-mer Jaccard identity, method 'kmer' only (default 0.3).")] double minIdentity = 0.3,
        [Description("Minimum coverage (default 0.5).")] double minCoverage = 0.5,
        [Description("'kmer' (default), 'protein_alignment' or 'nucleotide_alignment'.")] string method = "kmer",
        [Description("Maximum E-value, alignment methods only (default 1e-6).")] double maxEValue = 1e-6,
        [Description("BLASTP -comp_based_stats (0-3, default 2), method 'protein_alignment' only.")] int compositionBasedStatistics = 2,
        [Description("BLASTN DUST soft masking of the query, method 'nucleotide_alignment' only (default true).")] bool dust = true,
        [Description("Protein search, method 'protein_alignment' only: 'blastp_sw_tback' (default), 'blastp' or 'exhaustive'.")] string searchAlgorithm = "blastp_sw_tback")
        => new(FindReciprocalBestHits(genome1Genes, genome2Genes, minIdentity, minCoverage, method, maxEValue,
            compositionBasedStatistics, dust, searchAlgorithm: searchAlgorithm).Items);

    [McpServerTool(Name = "find_paralogs", Title = "Comparative — Paralogs (Mutual Best Hits)", ReadOnly = true)]
    [Description("Within-genome paralog pairs: genes that are each other's best 5-mer Jaccard hit inside the same genome. Reports only the closest mutual relative and cannot separate in-paralogs from out-paralogs (use find_inparanoid_groups with a second species). Requires Gene.sequence populated; gene ids unique.")]
    public static FindParalogsResult FindParalogs(
        [Description("Genes of one genome (with sequence).")] GeneInput[] genes,
        [Description("Minimum 5-mer Jaccard identity (default 0.3).")] double minIdentity = 0.3,
        [Description("Minimum coverage (default 0.5).")] double minCoverage = 0.5)
    {
        RequireItems(genes);
        return new(global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .FindParalogs(ToGenes(genes), minIdentity, minCoverage)
            .Select(MapOrtholog)
            .ToArray());
    }

    [McpServerTool(Name = "search_homology_hits", Title = "Comparative — Homology Search (All Hits)", ReadOnly = true)]
    [Description("Search of every query gene against a database of genes, returning all hits (bit score, E-value, lengths, spans, identities, columns). method 'protein' (default): as blastp (BLOSUM62, 11+k gaps, composition-based statistics), searchAlgorithm 'blastp_sw_tback' (default: word-seeded, Smith-Waterman final alignment, blastp -use_sw_tback), 'blastp' (word-seeded, X-drop, every HSP) or 'exhaustive' (every pair aligned by Smith-Waterman; slow). 'nucleotide': heuristic, word-seeded (11-mers), as blastn -task blastn (+2/-3, gap 5/2, both strands, DUST). The hits feed find_reciprocal_best_hits (method 'hits') and find_inparanoid_groups.")]
    public static SearchHomologyHitsResult SearchHomologyHits(
        [Description("Query genes (with sequence).")] GeneInput[] queries,
        [Description("Database genes (with sequence).")] GeneInput[] database,
        [Description("'protein' (default) or 'nucleotide'.")] string method = "protein",
        [Description("Maximum E-value (BLAST default 10).")] double maxEValue = 10.0,
        [Description("BLASTP -comp_based_stats (0-3, default 2), method 'protein' only.")] int compositionBasedStatistics = 2,
        [Description("BLASTN DUST soft masking of the query, method 'nucleotide' only (default true).")] bool dust = true,
        [Description("Protein search, method 'protein' only: 'blastp_sw_tback' (default), 'blastp' or 'exhaustive'.")] string searchAlgorithm = "blastp_sw_tback")
    {
        RequireItems(queries);
        RequireItems(database);
        var algorithm = ParseProteinSearchAlgorithm(searchAlgorithm);
        var hits = method switch
        {
            "protein" => global::Seqeron.Genomics.Analysis.ComparativeGenomics.SearchProteinHits(
                ToGenes(queries), ToGenes(database), maxEValue,
                (global::Seqeron.Genomics.Alignment.BlastCompositionAdjustment.Mode)compositionBasedStatistics, algorithm),
            "nucleotide" => global::Seqeron.Genomics.Analysis.ComparativeGenomics.SearchNucleotideHits(
                ToGenes(queries), ToGenes(database), maxEValue, dust),
            _ => throw new ArgumentException($"Unknown method '{method}': expected 'protein' or 'nucleotide'.", nameof(method)),
        };
        return new SearchHomologyHitsResult(hits.Select(MapHit).ToArray());
    }

    private static HomologyHitItem MapHit(global::Seqeron.Genomics.Analysis.ComparativeGenomics.HomologyHit h)
        => new(h.QueryId, h.SubjectId, h.BitScore, h.EValue, h.QueryLength, h.SubjectLength,
            h.QueryMatchSpan, h.SubjectMatchSpan, h.QueryMatchLength, h.SubjectMatchLength,
            h.Identities, h.AlignmentColumns, h.QueryStart, h.SubjectStart);

    private static global::Seqeron.Genomics.Analysis.ComparativeGenomics.ProteinSearchAlgorithm ParseProteinSearchAlgorithm(string searchAlgorithm)
        => searchAlgorithm switch
        {
            "blastp_sw_tback" => global::Seqeron.Genomics.Analysis.ComparativeGenomics.ProteinSearchAlgorithm.BlastpSmithWaterman,
            "blastp" => global::Seqeron.Genomics.Analysis.ComparativeGenomics.ProteinSearchAlgorithm.Blastp,
            "exhaustive" => global::Seqeron.Genomics.Analysis.ComparativeGenomics.ProteinSearchAlgorithm.Exhaustive,
            _ => throw new ArgumentException(
                $"Unknown searchAlgorithm '{searchAlgorithm}': expected 'blastp_sw_tback', 'blastp' or 'exhaustive'.", nameof(searchAlgorithm)),
        };

    private static IReadOnlyList<global::Seqeron.Genomics.Analysis.ComparativeGenomics.HomologyHit> ToHits(HomologyHitItem[] hits)
        => hits.Select(h => new global::Seqeron.Genomics.Analysis.ComparativeGenomics.HomologyHit(
            h.QueryId, h.SubjectId, h.BitScore, h.EValue, h.QueryLength, h.SubjectLength,
            h.QueryMatchSpan, h.SubjectMatchSpan, h.QueryMatchLength, h.SubjectMatchLength,
            h.Identities, h.AlignmentColumns)
        {
            QueryStart = h.QueryStart,
            SubjectStart = h.SubjectStart,
        }).ToList();

    [McpServerTool(Name = "find_inparanoid_groups", Title = "Comparative — InParanoid Ortholog Groups", ReadOnly = true)]
    [Description("InParanoid ortholog groups with in-paralogs and confidence values for two proteomes (Remm et al. 2001; rules and defaults of InParanoid 4.1), optionally with an outgroup. By default the four searches are run here (InParanoid's two-pass BLASTP settings, database size 5,000,000, word-seeded blastp, non-overlapping HSPs of a pair summed). Alternatively pass all four hit lists (hitsAB, hitsBA, hitsAA, hitsBB, per query in decreasing score order, e.g. from search_homology_hits or BLASTP; HSPs with queryStart and subjectStart are summed per pair as InParanoid does); the gene sequences are then not needed. Bootstrap values are not computed.")]
    public static FindInParanoidGroupsResult FindInParanoidGroups(
        [Description("Proteins of species A (sequence = amino acids; list order breaks ties).")] GeneInput[] speciesA,
        [Description("Proteins of species B.")] GeneInput[] speciesB,
        [Description("Outgroup proteins (built-in search only).")] GeneInput[]? outgroup = null,
        [Description("Precomputed hits A→B.")] HomologyHitItem[]? hitsAB = null,
        [Description("Precomputed hits B→A.")] HomologyHitItem[]? hitsBA = null,
        [Description("Precomputed hits A→A, including self hits.")] HomologyHitItem[]? hitsAA = null,
        [Description("Precomputed hits B→B, including self hits.")] HomologyHitItem[]? hitsBB = null,
        [Description("Precomputed hits A→outgroup (with precomputed hits only).")] HomologyHitItem[]? hitsAOutgroup = null,
        [Description("Precomputed hits B→outgroup (with precomputed hits only).")] HomologyHitItem[]? hitsBOutgroup = null,
        [Description("Minimum bit score (default 40).")] double bitScoreCutoff = 40,
        [Description("Minimum fraction of both sequences covered by the match span (default 0.5).")] double sequenceOverlapCutoff = 0.5,
        [Description("Minimum fraction of both sequences covered by aligned segments (default 0.25).")] double segmentCoverageCutoff = 0.25,
        [Description("Minimum in-paralog confidence (default 0.05).")] double confidenceCutoff = 0.05,
        [Description("Groups are merged above this confidence (default 0.5).")] double groupOverlapCutoff = 0.5,
        [Description("Score difference treated as equal (default 0).")] double greyZone = 0,
        [Description("A seed pair is rejected when an outgroup hit beats it by more than this many bits (default 50).")] double outgroupCutoff = 50,
        [Description("InParanoid $blast_two_passes for the built-in search (default true).")] bool twoPassBlast = true,
        [Description("Built-in search: 'blastp' (default, every HSP, as InParanoid), 'blastp_sw_tback' or 'exhaustive'.")] string searchAlgorithm = "blastp")
    {
        RequireItems(speciesA);
        RequireItems(speciesB);
        RequireItems(outgroup);
        RequireItems(hitsAB);
        RequireItems(hitsBA);
        RequireItems(hitsAA);
        RequireItems(hitsBB);
        RequireItems(hitsAOutgroup);
        RequireItems(hitsBOutgroup);
        if (speciesA is null || speciesA.Length == 0)
            throw new ArgumentException("Species A must contain at least one protein", nameof(speciesA));
        if (speciesB is null || speciesB.Length == 0)
            throw new ArgumentException("Species B must contain at least one protein", nameof(speciesB));

        var options = new global::Seqeron.Genomics.Analysis.ComparativeGenomics.InParanoidOptions
        {
            BitScoreCutoff = bitScoreCutoff,
            SequenceOverlapCutoff = sequenceOverlapCutoff,
            SegmentCoverageCutoff = segmentCoverageCutoff,
            ConfidenceCutoff = confidenceCutoff,
            GroupOverlapCutoff = groupOverlapCutoff,
            GreyZone = greyZone,
            OutgroupCutoff = outgroupCutoff,
            TwoPassBlast = twoPassBlast,
            SearchAlgorithm = ParseProteinSearchAlgorithm(searchAlgorithm),
        };

        var precomputed = new[] { hitsAB, hitsBA, hitsAA, hitsBB };
        IReadOnlyList<global::Seqeron.Genomics.Analysis.ComparativeGenomics.InParanoidGroup> groups;
        if (precomputed.All(h => h is null))
        {
            if (hitsAOutgroup is not null || hitsBOutgroup is not null)
                throw new ArgumentException("Outgroup hits need hitsAB, hitsBA, hitsAA and hitsBB", nameof(hitsAOutgroup));
            groups = global::Seqeron.Genomics.Analysis.ComparativeGenomics.FindInParanoidGroups(
                ToGenes(speciesA), ToGenes(speciesB), options, outgroup is null ? null : ToGenes(outgroup));
        }
        else
        {
            if (precomputed.Any(h => h is null))
                throw new ArgumentException("Give all of hitsAB, hitsBA, hitsAA and hitsBB, or none", nameof(hitsAB));
            if (outgroup is not null)
                throw new ArgumentException("With precomputed hits pass hitsAOutgroup / hitsBOutgroup instead of outgroup", nameof(outgroup));
            groups = global::Seqeron.Genomics.Analysis.ComparativeGenomics.FindInParanoidGroupsFromHits(
                speciesA.Select(g => g.Id).ToList(), speciesB.Select(g => g.Id).ToList(),
                ToHits(hitsAB!), ToHits(hitsBA!), ToHits(hitsAA!), ToHits(hitsBB!), options,
                hitsAOutgroup is null ? null : ToHits(hitsAOutgroup),
                hitsBOutgroup is null ? null : ToHits(hitsBOutgroup));
        }

        static InParalogItem[] Members(IReadOnlyList<global::Seqeron.Genomics.Analysis.ComparativeGenomics.InParalog> members)
            => members.Select(m => new InParalogItem(m.GeneId, m.Confidence)).ToArray();

        return new FindInParanoidGroupsResult(groups
            .Select(g => new InParanoidGroupItem(g.Score, g.SeedA, g.SeedB, Members(g.MembersA), Members(g.MembersB)))
            .ToArray());
    }

    [McpServerTool(Name = "find_reciprocal_best_hits", Title = "Comparative — Reciprocal Best Hits", ReadOnly = true)]
    [Description("Reciprocal best hits (RBH) between two genomes: a pair is returned only when each gene is the other's best hit. method 'kmer' (default): alignment-free 5-mer Jaccard ranking, for closely related coding sequences. method 'protein_alignment': Moreno-Hagelsieb & Latimer (2008) - amino-acid sequences, Smith-Waterman BLOSUM62, best hit by bit score then E-value, E-value and coverage filters. method 'nucleotide_alignment': the same rules on nucleotide sequences aligned as BLASTN (-task blastn, +2/-3, gap 5/2, both strands, DUST). method 'hits': the same rules on precomputed hits1To2 / hits2To1 (BLAST output or search_homology_hits). Otherwise requires Gene.sequence populated; gene ids unique within a genome.")]
    public static FindReciprocalBestHitsResult FindReciprocalBestHits(
        [Description("Genes of genome 1 (with sequence; not used by method 'hits').")] GeneInput[]? genome1Genes = null,
        [Description("Genes of genome 2 (with sequence; not used by method 'hits').")] GeneInput[]? genome2Genes = null,
        [Description("Minimum 5-mer Jaccard identity, method 'kmer' only (default 0.3).")] double minIdentity = 0.3,
        [Description("Minimum coverage of at least one of the two sequences (default 0.5).")] double minCoverage = 0.5,
        [Description("'kmer' (default), 'protein_alignment', 'nucleotide_alignment' or 'hits'.")] string method = "kmer",
        [Description("Maximum E-value, alignment methods and 'hits' only (default 1e-6).")] double maxEValue = 1e-6,
        [Description("BLASTP -comp_based_stats of the protein search, method 'protein_alignment' only: 0 plain BLOSUM62, 1 composition-based statistics, 2 conditional compositional matrix adjustment (default, as blastp), 3 unconditional adjustment.")] int compositionBasedStatistics = 2,
        [Description("BLASTN DUST filtering of the query (soft mask), method 'nucleotide_alignment' only (default true, as blastn).")] bool dust = true,
        [Description("Precomputed hits of genome-1 queries against genome 2, method 'hits' only.")] HomologyHitItem[]? hits1To2 = null,
        [Description("Precomputed hits of genome-2 queries against genome 1, method 'hits' only.")] HomologyHitItem[]? hits2To1 = null,
        [Description("Protein search, method 'protein_alignment' only: 'blastp_sw_tback' (default; word-seeded blastp with Smith-Waterman final alignment), 'blastp' (X-drop) or 'exhaustive'.")] string searchAlgorithm = "blastp_sw_tback")
    {
        RequireItems(genome1Genes);
        RequireItems(genome2Genes);
        RequireItems(hits1To2);
        RequireItems(hits2To1);
        if (method == "hits")
        {
            if (hits1To2 is null || hits2To1 is null)
                throw new ArgumentException("Method 'hits' needs hits1To2 and hits2To1", nameof(hits1To2));
            return new FindReciprocalBestHitsResult(global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindOrthologsFromHits(ToHits(hits1To2), ToHits(hits2To1), maxEValue, minCoverage)
                .Select(MapOrtholog)
                .ToArray());
        }

        if (hits1To2 is not null || hits2To1 is not null)
            throw new ArgumentException("hits1To2 / hits2To1 are used by method 'hits' only", nameof(method));
        if (genome1Genes is null || genome2Genes is null)
            throw new ArgumentException($"Method '{method}' needs genome1Genes and genome2Genes", nameof(genome1Genes));

        var genes1 = ToGenes(genome1Genes);
        var genes2 = ToGenes(genome2Genes);
        var pairs = method switch
        {
            "kmer" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindReciprocalBestHits(genes1, genes2, minIdentity, minCoverage),
            "protein_alignment" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindOrthologsByAlignment(genes1, genes2, maxEValue, minCoverage,
                    (global::Seqeron.Genomics.Alignment.BlastCompositionAdjustment.Mode)compositionBasedStatistics,
                    ParseProteinSearchAlgorithm(searchAlgorithm)),
            "nucleotide_alignment" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindOrthologsByNucleotideAlignment(genes1, genes2, maxEValue, minCoverage, dust),
            _ => throw new ArgumentException(
                $"Unknown method '{method}': expected 'kmer', 'protein_alignment', 'nucleotide_alignment' or 'hits'.", nameof(method)),
        };
        return new FindReciprocalBestHitsResult(pairs.Select(MapOrtholog).ToArray());
    }

    [McpServerTool(Name = "detect_rearrangements", Title = "Comparative — Rearrangements", ReadOnly = true)]
    [Description("Rearrangement breakpoints between two gene orders (genomeId names the chromosome): inversion / transposition boundaries for one linear chromosome, plus translocation, fusion and fission for multichromosomal or circular genomes; also returns the breakpoint distance n - a - e/2 (Tannier et al. 2009). With includeUnsharedGenes it appends deletion / insertion events: runs of consecutive genes without an ortholog. Duplications are not reported.")]
    public static DetectRearrangementsResult DetectRearrangements(
        [Description("Genes of genome 1.")] GeneInput[] genome1Genes,
        [Description("Genes of genome 2.")] GeneInput[] genome2Genes,
        [Description("Mapping from genome1 gene id to genome2 gene id (one-to-one).")] Dictionary<string, string> orthologMap,
        [Description("genomeId values that are circular chromosomes (default: all linear).")] string[]? circularChromosomes = null,
        [Description("Also report runs of genes without an ortholog as Deletion (genome 1 only) / Insertion (genome 2 only) events (default false).")] bool includeUnsharedGenes = false)
    {
        RequireItems(genome1Genes);
        RequireItems(genome2Genes);
        RequireItems(circularChromosomes);
        RequireItems(orthologMap);
        if (genome1Genes is null || genome1Genes.Length == 0)
            throw new ArgumentException("Genome 1 must contain at least one gene", nameof(genome1Genes));
        if (genome2Genes is null || genome2Genes.Length == 0)
            throw new ArgumentException("Genome 2 must contain at least one gene", nameof(genome2Genes));
        if (orthologMap is null)
            throw new ArgumentException("Ortholog map cannot be null", nameof(orthologMap));

        var genes1 = ToGenes(genome1Genes);
        var genes2 = ToGenes(genome2Genes);
        var events = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .DetectRearrangements(genes1, genes2, orthologMap, circularChromosomes);
        if (includeUnsharedGenes)
        {
            events = events.Concat(global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindUnsharedGeneSegments(genes1, genes2, orthologMap, circularChromosomes));
        }

        var items = events.Select(MapRearrangement).ToArray();
        var distance = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .CalculateBreakpointDistance(genes1, genes2, orthologMap, circularChromosomes);
        return new DetectRearrangementsResult(items, distance);
    }

    [McpServerTool(Name = "dcj_distance", Title = "Comparative — DCJ Distance", ReadOnly = true)]
    [Description("Double-cut-and-join (DCJ) distance d = N - (C + I/2) between two signed genomes with any number of linear and circular chromosomes (Yancopoulos et al. 2005; Bergeron, Mixtacki & Stoye 2006), optionally with one optimal sorting scenario. genomeId names the chromosome. Genes without an ortholog are removed from both genomes first and no insertion / deletion is counted, unless countIndels is true: then the DCJ-indel distance (Braga, Willing & Stoye 2011) is returned, where inserting or deleting one contiguous segment of unshared genes costs one operation (no duplicated genes).")]
    public static DcjDistanceResult DcjDistance(
        [Description("Genes of genome 1, in chromosomal order.")] GeneInput[] genome1Genes,
        [Description("Genes of genome 2, in chromosomal order.")] GeneInput[] genome2Genes,
        [Description("Mapping from genome1 gene id to genome2 gene id (one-to-one).")] Dictionary<string, string> orthologMap,
        [Description("genomeId values that are circular chromosomes (default: all linear).")] string[]? circularChromosomes = null,
        [Description("Also return one optimal sorting scenario from genome 1 to genome 2 (default false).")] bool includeScenario = false,
        [Description("Count segment insertions and deletions of genes without an ortholog: DCJ-indel distance (default false).")] bool countIndels = false)
    {
        RequireItems(genome1Genes);
        RequireItems(genome2Genes);
        RequireItems(circularChromosomes);
        RequireItems(orthologMap);
        if (genome1Genes is null || genome1Genes.Length == 0)
            throw new ArgumentException("Genome 1 must contain at least one gene", nameof(genome1Genes));
        if (genome2Genes is null || genome2Genes.Length == 0)
            throw new ArgumentException("Genome 2 must contain at least one gene", nameof(genome2Genes));
        if (orthologMap is null)
            throw new ArgumentException("Ortholog map cannot be null", nameof(orthologMap));

        var genes1 = ToGenes(genome1Genes);
        var genes2 = ToGenes(genome2Genes);
        var distance = countIndels
            ? global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .CalculateDcjIndelDistance(genes1, genes2, orthologMap, circularChromosomes)
            : global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .CalculateDcjDistance(genes1, genes2, orthologMap, circularChromosomes);
        DcjOperationItem[]? scenario = null;
        if (includeScenario)
        {
            var operations = countIndels
                ? global::Seqeron.Genomics.Analysis.ComparativeGenomics
                    .SortByDcjIndel(genes1, genes2, orthologMap, circularChromosomes)
                : global::Seqeron.Genomics.Analysis.ComparativeGenomics
                    .SortByDcj(genes1, genes2, orthologMap, circularChromosomes);
            scenario = operations.Select(MapDcjOperation).ToArray();
        }

        return new DcjDistanceResult(distance, scenario);
    }

    private static DcjOperationItem MapDcjOperation(global::Seqeron.Genomics.Analysis.ComparativeGenomics.DcjOperation o)
        => new(
            o.Type.ToString(),
            o.Cut.ToArray(),
            o.Joined.ToArray(),
            o.Genome
                .Select(c => new DcjChromosomeItem(
                    c.Genes.Select(g => new DcjGeneItem(g.GeneId, g.Strand.ToString())).ToArray(), c.IsCircular))
                .ToArray(),
            o.Segment?.Select(g => new DcjGeneItem(g.GeneId, g.Strand.ToString())).ToArray());

    [McpServerTool(Name = "compare_genomes", Title = "Comparative — Full Comparison", ReadOnly = true)]
    [Description("Two-genome comparison: ortholog pairs, MCScanX syntenic blocks, breakpoint rearrangements, core/genome-specific gene counts (Tettelin) and the fraction of collinear genes. Block identity is the mean identity of its ortholog pairs (5-mer Jaccard for 'kmer', alignment identity for the alignment methods).")]
    public static CompareGenomesResult CompareGenomes(
        [Description("Genes of genome 1.")] GeneInput[] genome1Genes,
        [Description("Genes of genome 2.")] GeneInput[] genome2Genes,
        [Description("Minimum 5-mer Jaccard similarity of a 'kmer' reciprocal best hit (default 0.3); not used by the other methods.")] double minOrthologIdentity = 0.3,
        [Description("MCScanX MATCH_SIZE for synteny blocks (default 5); blocks also need E-value below syntenyMaxEValue.")] int minSyntenicBlockSize = 5,
        [Description("Ortholog detection: 'kmer' (default; alignment-free RBH, closely related nucleotide genes), 'alignment' (protein sequences: Smith-Waterman bit-score RBH), 'nucleotide_alignment' (nucleotide sequences: BLASTN bit-score RBH, DUST) or 'pairs' (use orthologPairs).")] string orthologMethod = "kmer",
        [Description("genomeId values that are circular chromosomes (default: all linear).")] string[]? circularChromosomes = null,
        [Description("BLASTP -comp_based_stats of the protein search, orthologMethod 'alignment' only: 0 plain BLOSUM62, 1 composition-based statistics, 2 conditional compositional matrix adjustment (default, as blastp), 3 unconditional adjustment.")] int compositionBasedStatistics = 2,
        [Description("Minimum coverage of an ortholog pair, computed orthologs only (default 0.5).")] double minCoverage = 0.5,
        [Description("Maximum E-value of an ortholog hit, alignment methods only (default 1e-6).")] double maxEValue = 1e-6,
        [Description("BLASTN DUST soft masking, orthologMethod 'nucleotide_alignment' only (default true).")] bool dust = true,
        [Description("MCScanX MAX_GAPS: maximum intervening genes between synteny anchors (default 25).")] int maxGap = 25,
        [Description("MCScanX E_VALUE of a syntenic block (default 1e-5).")] double syntenyMaxEValue = 1e-5,
        [Description("MCScanX OVERLAP_WINDOW for anchor collapsing (default 5).")] int overlapWindow = 5,
        [Description("Ortholog pairs to use with orthologMethod 'pairs', one-to-one or many-to-many (e.g. from InParanoid groups). Block identity is null when a pair has no identity.")] OrthologPairInput[]? orthologPairs = null,
        [Description("Protein search, orthologMethod 'alignment' only: 'blastp_sw_tback' (default), 'blastp' or 'exhaustive'.")] string searchAlgorithm = "blastp_sw_tback")
    {
        RequireItems(genome1Genes);
        RequireItems(genome2Genes);
        RequireItems(circularChromosomes);
        RequireItems(orthologPairs);
        if (genome1Genes is null || genome1Genes.Length == 0)
            throw new ArgumentException("Genome 1 must contain at least one gene", nameof(genome1Genes));
        if (genome2Genes is null || genome2Genes.Length == 0)
            throw new ArgumentException("Genome 2 must contain at least one gene", nameof(genome2Genes));

        var genes1 = ToGenes(genome1Genes);
        var genes2 = ToGenes(genome2Genes);
        IEnumerable<global::Seqeron.Genomics.Analysis.ComparativeGenomics.OrthologPair> orthologs = orthologMethod switch
        {
            "kmer" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindReciprocalBestHits(genes1, genes2, minOrthologIdentity, minCoverage),
            "alignment" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindOrthologsByAlignment(genes1, genes2, maxEValue, minCoverage,
                    (global::Seqeron.Genomics.Alignment.BlastCompositionAdjustment.Mode)compositionBasedStatistics,
                    ParseProteinSearchAlgorithm(searchAlgorithm)),
            "nucleotide_alignment" => global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .FindOrthologsByNucleotideAlignment(genes1, genes2, maxEValue, minCoverage, dust),
            "pairs" => (orthologPairs ?? throw new ArgumentException(
                    "orthologMethod 'pairs' needs orthologPairs", nameof(orthologPairs)))
                .Select(p => new global::Seqeron.Genomics.Analysis.ComparativeGenomics.OrthologPair(
                    p.Gene1Id, p.Gene2Id, p.Identity ?? 0, p.Coverage ?? 0, p.AlignmentLength ?? 0)),
            _ => throw new ArgumentException(
                "orthologMethod must be 'kmer', 'alignment', 'nucleotide_alignment' or 'pairs'", nameof(orthologMethod))
        };
        if (orthologPairs is not null && orthologMethod != "pairs")
            throw new ArgumentException("orthologPairs is used by orthologMethod 'pairs' only", nameof(orthologPairs));

        var r = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .CompareGenomes(genes1, genes2, orthologs, minSyntenicBlockSize, circularChromosomes,
                maxGap, syntenyMaxEValue, overlapWindow);
        // A block identity is the mean of its pair identities; without them for every pair it is not defined.
        bool identitiesKnown = orthologPairs is null || orthologPairs.All(p => p.Identity is not null);
        return new CompareGenomesResult(
            r.SyntenicBlocks.Select(b => identitiesKnown ? MapBlock(b) : MapBlock(b) with { Identity = null }).ToArray(),
            r.Orthologs.Select(MapOrtholog).ToArray(),
            r.Rearrangements.Select(MapRearrangement).ToArray(),
            r.OverallSynteny,
            r.ConservedGenes,
            r.GenomeSpecificGenes1,
            r.GenomeSpecificGenes2);
    }

    [McpServerTool(Name = "find_conserved_genes", Title = "Comparative — Conserved Genes (Tettelin 2005)", ReadOnly = true)]
    [Description("Tettelin et al. (2005) gene conservation of strain A in strain B from FASTA results the caller computed: a gene is conserved if ssearch (protein vs B proteins), fasta (gene DNA vs B genome DNA) or tfasty (protein vs B genome DNA) reports one alignment with >= 50% identity over >= 50% of the protein / gene length. Inputs are the queries of strain A and the three tabular (-m 8) outputs. The ssearch search can instead be run here by giving strain B's proteins (otherProteins), and the fasta and tfasty searches by giving strain B's genome sequences (otherGenome).")]
    public static FindConservedGenesResult FindConservedGenes(
        [Description("Predicted proteins of strain A (sequence = amino acids).")] GeneInput[] proteins,
        [Description("Predicted ORFs of strain A (sequence = DNA), same ids as their proteins.")] GeneInput[] genes,
        [Description("-m 8 output of 'ssearch36 -m 8 A.faa B.faa' (default empty: no hits).")] string proteinVsProteins = "",
        [Description("-m 8 output of 'fasta36 -m 8 A.genes.fna B.genome.fna' (default empty).")] string geneVsGenome = "",
        [Description("-m 8 output of 'tfasty36 -m 8 A.faa B.genome.fna' (default empty).")] string proteinVsGenome = "",
        [Description("Minimum percent identity of an alignment (default 50).")] double minPercentIdentity = 50.0,
        [Description("Minimum fraction of the query protein / gene length covered (default 0.5).")] double minCoverage = 0.5,
        [Description("Predicted proteins of strain B (sequence = amino acids): runs the ssearch36 search (BLOSUM50, gaps 10/2, E() <= 10) natively and adds its alignments to proteinVsProteins (default null: not run).")] GeneInput[]? otherProteins = null,
        [Description("DNA sequences of strain B's genome (chromosomes / contigs): runs natively the fasta36 DNA search of the genes (both strands, +5/-4, gaps 12/4, E() < 2) and the tfasty36 search of the proteins (both strands translated, BLOSUM50, gaps 12/2, frameshift 20, E() < 2) and adds their alignments to geneVsGenome and proteinVsGenome (default null: not run).")] GeneInput[]? otherGenome = null)
    {
        RequireItems(proteins);
        RequireItems(genes);
        RequireItems(otherProteins);
        RequireItems(otherGenome);
        if (proteins is null || genes is null || proteins.Length + genes.Length == 0)
            throw new ArgumentException("Proteins or genes of strain A are required", nameof(proteins));

        var results = global::Seqeron.Genomics.Analysis.ComparativeGenomics.FindConservedGenesFromAlignments(
            ToGenes(proteins),
            ToGenes(genes),
            global::Seqeron.Genomics.Analysis.ComparativeGenomics.ParseFastaTabularAlignments(proteinVsProteins ?? ""),
            global::Seqeron.Genomics.Analysis.ComparativeGenomics.ParseFastaTabularAlignments(geneVsGenome ?? ""),
            global::Seqeron.Genomics.Analysis.ComparativeGenomics.ParseFastaTabularAlignments(proteinVsGenome ?? ""),
            minPercentIdentity,
            minCoverage,
            otherProteins is null ? null : ToGenes(otherProteins),
            otherGenome: otherGenome is null ? null : ToGenes(otherGenome));

        var items = results
            .Select(r => new GeneConservationItem(
                r.GeneId,
                r.Conserved,
                Enum.GetValues<global::Seqeron.Genomics.Analysis.ComparativeGenomics.ConservationSearches>()
                    .Where(f => f != 0 && r.Searches.HasFlag(f))
                    .Select(f => f.ToString())
                    .ToArray()))
            .ToArray();
        return new FindConservedGenesResult(items, items.Count(i => i.Conserved));
    }

    [McpServerTool(Name = "reversal_distance", Title = "Comparative — Reversal Distance", ReadOnly = true)]
    [Description("Exact reversal (inversion) distance between two gene orders of one linear chromosome (default) or one circular chromosome (circular=true: rotations and reflections are the same genome). Unsigned (default): NP-hard, solved by branch and bound with Caprara's alternating-cycle LP bound, fails with bounds when too large. signed=true: Hannenhalli-Pevzner distance for strand-signed gene ids. Optionally one optimal sorting scenario.")]
    public static ReversalDistanceResult ReversalDistance(
        [Description("Permutation 1 (gene ids in order).")] int[] permutation1,
        [Description("Permutation 2 (same genes as permutation1).")] int[] permutation2,
        [Description("Treat the sign of each non-zero id as the gene's strand (default false).")] bool signed = false,
        [Description("Both genomes are one circular chromosome (default false).")] bool circular = false,
        [Description("Also return one optimal sorting scenario from permutation1 to permutation2 (default false).")] bool includeScenario = false,
        [Description("Unsigned only: return lowerBound / upperBound / isExact of the budgeted search (and the breakpoint bound ceil(b/2)) instead of failing when the distance is not proven; distance is then the upper bound (default false).")] bool boundsOnly = false,
        [Description("Search budget of boundsOnly (>= 0; default: the library budget; 0 returns the root LP bound and a heuristic upper bound).")] long? maxSearchNodes = null)
    {
        if (permutation1 is null)
            throw new ArgumentException("Permutation cannot be null", nameof(permutation1));
        if (permutation2 is null)
            throw new ArgumentException("Permutation cannot be null", nameof(permutation2));
        if (permutation1.Length != permutation2.Length)
            throw new ArgumentException("Permutations must have the same length", nameof(permutation2));
        if (maxSearchNodes is not null && !boundsOnly)
            throw new ArgumentException("maxSearchNodes is used with boundsOnly only", nameof(maxSearchNodes));
        if (boundsOnly)
        {
            if (signed || includeScenario)
                throw new ArgumentException("boundsOnly applies to the unsigned distance without a scenario", nameof(boundsOnly));
            var bounds = maxSearchNodes is long nodes
                ? global::Seqeron.Genomics.Analysis.ComparativeGenomics
                    .CalculateReversalDistanceBounds(permutation1, permutation2, nodes, circular)
                : global::Seqeron.Genomics.Analysis.ComparativeGenomics
                    .CalculateReversalDistanceBounds(permutation1, permutation2, circular: circular);
            return new ReversalDistanceResult(
                bounds.UpperBound, null, bounds.LowerBound, bounds.UpperBound, bounds.IsExact,
                global::Seqeron.Genomics.Analysis.ComparativeGenomics
                    .CalculateReversalDistanceLowerBound(permutation1, permutation2, circular));
        }

        if (includeScenario && !signed)
        {
            var reversals = global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .SortByReversals(permutation1, permutation2, circular)
                .Select(r => new ReversalItem(r.Start, r.End, r.Genome.ToArray()))
                .ToArray();
            return new ReversalDistanceResult(reversals.Length, reversals);
        }

        var distance = signed
            ? global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .CalculateSignedReversalDistance(permutation1, permutation2, circular)
            : global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .CalculateReversalDistance(permutation1, permutation2, circular);
        var scenario = includeScenario
            ? global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .SortBySignedReversals(permutation1, permutation2, circular)
                .Select(r => new ReversalItem(r.Start, r.End, r.Genome.ToArray()))
                .ToArray()
            : null;
        return new ReversalDistanceResult(distance, scenario);
    }

    [McpServerTool(Name = "find_conserved_clusters", Title = "Comparative — Conserved Gene Clusters", ReadOnly = true)]
    [Description("Gene clusters conserved in all genomes, as lists of ortholog-group IDs. maxGap=0 (default): all common intervals (contiguous in every genome). maxGap>0: gene teams, i.e. maximal sets whose members are at most maxGap other genes apart in every genome. genomeId names the chromosome; chromosomes listed in circularChromosomes continue from the last gene to the first.")]
    public static FindConservedClustersResult FindConservedClusters(
        [Description("Genes per genome (one array per genome).")] GeneInput[][] genomes,
        [Description("Mapping from gene id to ortholog-group id.")] Dictionary<string, string> orthologGroups,
        [Description("Minimum cluster size (default 3).")] int minClusterSize = 3,
        [Description("Maximum number of other genes between neighbouring cluster members (default 0 = contiguous).")] int maxGap = 0,
        [Description("genomeId values that are circular chromosomes (default: all linear).")] string[]? circularChromosomes = null)
    {
        RequireItems(genomes);
        RequireItems(circularChromosomes);
        RequireItems(orthologGroups);
        if (genomes is null || genomes.Length == 0)
            throw new ArgumentException("At least one genome is required", nameof(genomes));
        if (orthologGroups is null)
            throw new ArgumentException("Ortholog groups map cannot be null", nameof(orthologGroups));

        var genomeLists = genomes
            .Select(ToGenes)
            .ToList();
        var clusters = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .FindConservedClusters(genomeLists, orthologGroups, minClusterSize, maxGap, circularChromosomes)
            .Select(c => c.ToArray())
            .ToArray();
        return new FindConservedClustersResult(clusters);
    }

    [McpServerTool(Name = "calculate_ani", Title = "Comparative — Average Nucleotide Identity (ANI)", ReadOnly = true)]
    [Description("Average Nucleotide Identity, ANIb (Goris et al. 2007, as pyani): genome 1 is cut into fragments, each searched in genome 2 with a BLASTN-style search (both strands); identities of matches passing the cut-offs are averaged. Draft genomes: give the contigs / replicons (every query record is fragmented on its own, all reference records form the database) instead of one sequence.")]
    public static AniResult CalculateAni(
        [Description("Genome 1 sequence (query, fragmented); or use genome1Contigs.")] string? genome1Sequence = null,
        [Description("Genome 2 sequence (reference); or use genome2Contigs.")] string? genome2Sequence = null,
        [Description("Fragment size (default 1020).")] int fragmentSize = 1020,
        [Description("Identity over the fragment length a match must exceed (0-1, default 0.3).")] double minFragmentIdentity = 0.30,
        [Description("Minimum fraction of the fragment that must align (0-1, default 0.7).")] double minAlignableFraction = 0.70,
        [Description("Gapped search (default true); false = ungapped BLASTN.")] bool gapped = true,
        [Description("Average both directions (1->2 and 2->1), default false.")] bool reciprocal = false,
        [Description("Genome 1 as contigs / replicons (instead of genome1Sequence).")] string[]? genome1Contigs = null,
        [Description("Genome 2 as contigs / replicons (instead of genome2Sequence).")] string[]? genome2Contigs = null)
    {
        RequireItems(genome1Contigs);
        RequireItems(genome2Contigs);
        if (genome1Contigs is null && string.IsNullOrEmpty(genome1Sequence))
            throw new ArgumentException("Genome 1 sequence cannot be null or empty", nameof(genome1Sequence));
        if (genome2Contigs is null && string.IsNullOrEmpty(genome2Sequence))
            throw new ArgumentException("Genome 2 sequence cannot be null or empty", nameof(genome2Sequence));
        if (genome1Contigs is not null && !string.IsNullOrEmpty(genome1Sequence))
            throw new ArgumentException("Give genome1Sequence or genome1Contigs, not both", nameof(genome1Contigs));
        if (genome2Contigs is not null && !string.IsNullOrEmpty(genome2Sequence))
            throw new ArgumentException("Give genome2Sequence or genome2Contigs, not both", nameof(genome2Contigs));
        if (fragmentSize <= 0)
            throw new ArgumentException("Fragment size must be positive", nameof(fragmentSize));

        double ani;
        if (genome1Contigs is null && genome2Contigs is null)
        {
            ani = reciprocal
                ? global::Seqeron.Genomics.Analysis.ComparativeGenomics.CalculateReciprocalAni(
                    genome1Sequence!, genome2Sequence!, fragmentSize, minFragmentIdentity, minAlignableFraction, gapped)
                : global::Seqeron.Genomics.Analysis.ComparativeGenomics.CalculateANI(
                    genome1Sequence!, genome2Sequence!, fragmentSize, minFragmentIdentity, minAlignableFraction, gapped);
        }
        else
        {
            string[] records1 = genome1Contigs ?? [genome1Sequence!];
            string[] records2 = genome2Contigs ?? [genome2Sequence!];
            ani = reciprocal
                ? global::Seqeron.Genomics.Analysis.ComparativeGenomics.CalculateReciprocalAniForContigs(
                    records1, records2, fragmentSize, minFragmentIdentity, minAlignableFraction, gapped)
                : global::Seqeron.Genomics.Analysis.ComparativeGenomics.CalculateAniForContigs(
                    records1, records2, fragmentSize, minFragmentIdentity, minAlignableFraction, gapped);
        }

        return new AniResult(ani);
    }

    [McpServerTool(Name = "generate_dot_plot", Title = "Comparative — Dot Plot", ReadOnly = true)]
    [Description("Dot plot of two sequences. Default: word-match plot (EMBOSS dottup) - 0-based start pairs of exactly matching words, ignoring case; words with N (nucleotide) or X (protein) are skipped. With windowSize: windowed-score plot (EMBOSS dotmatcher, EDNAFULL / EBLOSUM62) - diagonal segments whose sliding-window score reaches the threshold; points is then empty.")]
    public static GenerateDotPlotResult GenerateDotPlot(
        [Description("Sequence 1.")] string sequence1,
        [Description("Sequence 2.")] string sequence2,
        [Description("Word size (default 10).")] int wordSize = 10,
        [Description("Step size (default 1).")] int stepSize = 1,
        [Description("Window length of the dotmatcher mode (dotmatcher default 10); omit for the word-match plot.")] int? windowSize = null,
        [Description("Minimum window score in the dotmatcher mode (default 23).")] int threshold = 23)
    {
        if (string.IsNullOrEmpty(sequence1))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence1));
        if (string.IsNullOrEmpty(sequence2))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence2));

        if (windowSize is int window)
        {
            var segments = global::Seqeron.Genomics.Analysis.ComparativeGenomics
                .GenerateWindowedDotPlot(sequence1, sequence2, window, threshold)
                .Select(s => new DotPlotSegmentItem(s.X, s.Y, s.Length))
                .ToArray();
            return new GenerateDotPlotResult([], segments);
        }

        var points = global::Seqeron.Genomics.Analysis.ComparativeGenomics
            .GenerateDotPlot(sequence1, sequence2, wordSize, stepSize)
            .Select(p => new DotPlotPoint(p.x, p.y))
            .ToArray();
        return new GenerateDotPlotResult(points);
    }

    #endregion

    #region DisorderPredictor

    [McpServerTool(Name = "predict_disorder", Title = "Disorder — TOP-IDP Prediction", ReadOnly = true)]
    [Description("TOP-IDP disorder prediction (Campen 2008): per-residue scores plus contiguous IDR regions; each region carries scoreMargin (mean TOP-IDP score minus the 0.542 cut-off) and flavor (MobiDB-lite 3.0 / Das-Pappu disorder flavor, Necci 2020) — the sourced classification; regionType is the flavor name. No unsourced confidence is computed (the former per-region confidence and 0.25-cut-off composition labels were retired). Works under every limitation mode.")]
    public static PredictDisorderResult PredictDisorder(
        [Description("Protein sequence (single-letter amino acids).")] string sequence,
        [Description("Sliding window size (default 21).")] int windowSize = 21,
        [Description("Disorder threshold on TOP-IDP normalized score (default 0.542).")] double disorderThreshold = 0.542,
        [Description("Minimum length for a reported disordered region (default 1: Campen 2008 defines no minimum, every maximal run of disordered residues is a region; MobiDB-lite uses 20).")] int minRegionLength = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var r = DisorderPredictor.PredictDisorder(sequence, windowSize, disorderThreshold, minRegionLength);
        var residues = r.ResiduePredictions
            .Select(p => new DisorderResiduePredictionItem(p.Position, p.Residue, p.DisorderScore, p.IsDisordered))
            .ToArray();
        var regions = r.DisorderedRegions
            .Select(g => new DisorderRegionItem(g.Start, g.End, g.MeanScore, g.RegionType, g.ScoreMargin, g.Flavor.ToString()))
            .ToArray();
        return new PredictDisorderResult(r.Sequence, residues, regions, r.OverallDisorderContent, r.MeanDisorderScore);
    }

    [McpServerTool(Name = "predict_low_complexity_seg", Title = "Disorder — SEG Low-Complexity Regions", ReadOnly = true)]
    [Description("SEG algorithm (Wootton & Federhen 1993/1996, as the original seg program, options -t -m -o) for low-complexity protein regions: trigger K1, extension K2, probability-minimising trim; 0-based inclusive segments. Each segment carries the Shannon entropy of its composition (bits/residue, the complexity= value of the seg header). Same algorithm and complexity value as find_protein_low_complexity_regions with the seg defaults.")]
    public static PredictLowComplexitySegResult PredictLowComplexitySeg(
        [Description("Protein sequence.")] string sequence,
        [Description("Trigger window length (default 12).")] int triggerWindow = 12,
        [Description("K1 trigger entropy threshold in bits (default 2.2).")] double triggerThreshold = 2.2,
        [Description("K2 extension entropy threshold in bits (default 2.5).")] double extensionThreshold = 2.5,
        [Description("Minimum reported region length (default 1).")] int minLength = 1,
        [Description("Trim limit in residues (seg -t, default 100); 0 or 1 switch the trim off.")] int maxTrim = 100,
        [Description("False: report overlapping segments one by one (seg -o). Default true: merge them.")] bool mergeOverlaps = true,
        [Description("Minimum length of a high-complexity segment (seg -m, default 0); shorter ones are merged into the adjacent regions. Ignored when mergeOverlaps is false.")] int minHighComplexityLength = 0)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (triggerWindow < 1)
            throw new ArgumentOutOfRangeException(nameof(triggerWindow), "Window size must be at least 1");
        if (maxTrim < 0)
            throw new ArgumentOutOfRangeException(nameof(maxTrim), "Trim limit must be at least 0");
        if (minHighComplexityLength < 0)
            throw new ArgumentOutOfRangeException(nameof(minHighComplexityLength), "Minimum high-complexity length must be at least 0");

        var options = global::Seqeron.Genomics.Alignment.SegOptions.NcbiSeg with
        {
            Window = triggerWindow,
            Locut = triggerThreshold,
            Hicut = extensionThreshold,
            MaxTrim = maxTrim,
            MergeOverlaps = mergeOverlaps,
            MinHighComplexityLength = minHighComplexityLength,
        };
        var items = DisorderPredictor
            .PredictLowComplexityRegions(sequence, options, minLength)
            .Select(t => new SegRegionItem(t.Start, t.End, t.Complexity))
            .ToArray();
        return new PredictLowComplexitySegResult(items);
    }

    [McpServerTool(Name = "predict_morfs", Title = "Disorder — MoRF Prediction", ReadOnly = true)]
    [Description("Predicts Molecular Recognition Features as ordered dips (smoothed TOP-IDP disorder < 0.5) flanked by disorder on both sides, 10-70 residues (Cheng/Oldfield dip definition, Mohan 2006 length band; heuristic, not a trained predictor).")]
    public static PredictMorfsResult PredictMorfs(
        [Description("Protein sequence.")] string sequence,
        [Description("Minimum MoRF length (default 10, Mohan 2006).")] int minLength = 10,
        [Description("Maximum MoRF length (default 70, Mohan 2006).")] int maxLength = 70)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = DisorderPredictor
            .PredictMoRFs(sequence, minLength, maxLength)
            .Select(t => new MorfItem(t.Start, t.End, t.Score))
            .ToArray();
        return new PredictMorfsResult(items);
    }

    [McpServerTool(Name = "classify_disorder_flavor", Title = "Disorder — Region Flavor (MobiDB-lite)", ReadOnly = true)]
    [Description("MobiDB-lite 3.0 disorder flavor of a whole region's sequence (Necci 2020; Das & Pappu 2013 charge classes): Polyampholyte, PositivePolyelectrolyte, NegativePolyelectrolyte, CysteineRich, ProlineRich, GlycineRich, Polar or WeaklyCharged.")]
    public static ClassifyDisorderFlavorResult ClassifyDisorderFlavor(
        [Description("Amino-acid sequence of the region.")] string regionSequence)
    {
        if (string.IsNullOrEmpty(regionSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(regionSequence));

        return new ClassifyDisorderFlavorResult(DisorderPredictor.ClassifyRegionFlavorMobiDbLite(regionSequence).ToString());
    }

    [McpServerTool(Name = "disorder_flavor_subregions", Title = "Disorder — Flavor Sub-regions (MobiDB-lite)", ReadOnly = true)]
    [Description("MobiDB-lite disorder-flavor sub-regions (7-residue window, morphology, runs >= 10; release V3 or V4) inside disordered regions. Without disorderedRegions the TOP-IDP regions of predict_disorder of at least 20 residues (MobiDB-lite's IDR minimum) are used (the MobiDB-lite consensus itself is predict_mobidb_lite_consensus); wholeSequence annotates every residue. The low-complexity track defaults to SEG (12, 2.2, 2.5).")]
    public static DisorderFlavorSubregionsResult DisorderFlavorSubregions(
        [Description("Protein sequence.")] string sequence,
        [Description("Disordered regions, 0-based inclusive; default: TOP-IDP regions of at least 20 residues.")] DisorderSpanItem[]? disorderedRegions = null,
        [Description("Per-residue low-complexity mask, same length as the sequence; default: SEG.")] bool[]? lowComplexityMask = null,
        [Description("Annotate the whole sequence (MobiDB-lite --featuresOutsideIdr); not together with disorderedRegions.")] bool wholeSequence = false,
        [Description("MobiDB-lite release whose 7-residue windowing is followed: V4 (4.0 / current main, default) or V3 (3.0).")] string release = "V4")
    {
        RequireItems(disorderedRegions);
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (wholeSequence && disorderedRegions is not null)
            throw new ArgumentException("Give either disorderedRegions or wholeSequence, not both.", nameof(wholeSequence));

        var regions = wholeSequence
            ? new[] { new DisorderSpanItem(0, sequence.Length - 1) }
            : disorderedRegions ?? DisorderPredictor.PredictDisorderRegions(sequence, minRegionLength: DisorderPredictor.MobiDbLiteMinRegionLength).DisorderedRegions
                .Select(r => new DisorderSpanItem(r.Start, r.End))
                .ToArray();
        var items = DisorderPredictor
            .PredictFlavorSubregionsMobiDbLite(sequence, regions.Select(r => (r.Start, r.End)), lowComplexityMask, ParseMobiDbLiteRelease(release))
            .Select(r => new DisorderFlavorSubregionItem(r.Start, r.End, r.Flavor.ToString()))
            .ToArray();
        return new DisorderFlavorSubregionsResult(regions, items);
    }

    private const string Iupred2aDataVariable = "SEQERON_IUPRED2A_DATA";

    private const string Iupred2aDirectoryDescription =
        "Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable " + Iupred2aDataVariable + ".";

    private static DisorderPredictor.Iupred2aParameters LoadIupred2a(string? parametersDirectory) =>
        LoadWithDirectory(parametersDirectory, Iupred2aDataVariable, "The IUPred2A parameter tables", nameof(parametersDirectory),
            DisorderPredictor.Iupred2aParameters.LoadFromDirectory);

    [McpServerTool(Name = "predict_iupred2_long", Title = "Disorder — IUPred2 Long", ReadOnly = true)]
    [Description("IUPred2 (long) per-residue disorder probability (energy estimation, IUPred2A iupred2a_lib). Needs the caller's licensed IUPred2A parameter tables.")]
    public static ResidueScoresResult PredictIupred2Long(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null,
        [Description("IUPred2A new_smoothing: an extra +-15 residue moving average of the energy profile (default false).")] bool newSmoothing = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new ResidueScoresResult(DisorderPredictor.PredictIupred2Long(sequence, LoadIupred2a(parametersDirectory), newSmoothing));
    }

    [McpServerTool(Name = "predict_iupred2_short", Title = "Disorder — IUPred2 Short", ReadOnly = true)]
    [Description("IUPred2 (short) per-residue disorder probability for short disordered segments (IUPred2A iupred2a_lib mode 'short': neighbourhood 1-25, padded smoothing). Needs the caller's licensed IUPred2A tables including iupred2_short_energy_matrix and short_histogram.")]
    public static ResidueScoresResult PredictIupred2Short(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new ResidueScoresResult(DisorderPredictor.PredictIupred2Short(sequence, LoadIupred2a(parametersDirectory)));
    }

    [McpServerTool(Name = "predict_iupred2_glob", Title = "Disorder — IUPred2 Globular Domains", ReadOnly = true)]
    [Description("IUPred2 'glob' mode: per-residue disorder probability plus the globular domains (smoothed energy > 0.3, merged across gaps < 45, length >= 35; 0-based inclusive). Needs the caller's licensed IUPred2A tables.")]
    public static IupredGlobToolResult PredictIupred2Glob(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return ToGlobResult(DisorderPredictor.PredictIupred2Glob(sequence, LoadIupred2a(parametersDirectory)));
    }

    private static IupredGlobToolResult ToGlobResult(DisorderPredictor.IupredGlobResult r) =>
        new(r.Scores, r.Domains.Select(d => new DisorderSpanItem(d.Start, d.End)).ToArray());

    private static DisorderPredictor.Iupred3Smoothing ParseIupred3Smoothing(string smoothing) =>
        Enum.TryParse<DisorderPredictor.Iupred3Smoothing>(smoothing, ignoreCase: true, out var value) && Enum.IsDefined(value)
            ? value
            : throw new ArgumentException("smoothing must be None, Medium or Strong.", nameof(smoothing));

    [McpServerTool(Name = "predict_iupred3", Title = "Disorder — IUPred3", ReadOnly = true)]
    [Description("IUPred3 (Erdos & Dosztanyi 2021) per-residue disorder probability: mode Long, Short or Glob, post-smoothing None, Medium (Savitzky-Golay window 19, order 5; the server default) or Strong (moving average 11). Needs the caller's licensed IUPred2A/IUPred3 tables.")]
    public static ResidueScoresResult PredictIupred3(
        [Description("Protein sequence.")] string sequence,
        [Description("Mode: Long (default), Short or Glob.")] string mode = "Long",
        [Description("Smoothing: None, Medium (default) or Strong.")] string smoothing = "Medium",
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (!Enum.TryParse<DisorderPredictor.Iupred3Mode>(mode, ignoreCase: true, out var m) || !Enum.IsDefined(m))
            throw new ArgumentException("mode must be Long, Short or Glob.", nameof(mode));

        return new ResidueScoresResult(DisorderPredictor.PredictIupred3(
            sequence, LoadIupred2a(parametersDirectory), m, ParseIupred3Smoothing(smoothing)));
    }

    [McpServerTool(Name = "predict_iupred3_glob", Title = "Disorder — IUPred3 Globular Domains", ReadOnly = true)]
    [Description("IUPred3 glob mode: smoothed per-residue scores plus the globular domains of the unsmoothed glob profile (0-based inclusive). Needs the caller's licensed tables.")]
    public static IupredGlobToolResult PredictIupred3Glob(
        [Description("Protein sequence.")] string sequence,
        [Description("Smoothing: None, Medium (default) or Strong.")] string smoothing = "Medium",
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return ToGlobResult(DisorderPredictor.PredictIupred3Glob(sequence, LoadIupred2a(parametersDirectory), ParseIupred3Smoothing(smoothing)));
    }

    [McpServerTool(Name = "predict_iupred3_redox", Title = "Disorder — IUPred3 Redox-Sensitive Regions", ReadOnly = true)]
    [Description("IUPred3 redox mode: the long-disorder profile with cysteines read as serine (reduced state) and the redox-sensitive regions where that profile exceeds the oxidised profile (0-based inclusive). Needs the caller's licensed tables.")]
    public static IupredRedoxToolResult PredictIupred3Redox(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var parameters = LoadIupred2a(parametersDirectory);
        var regions = DisorderPredictor.PredictIupred3RedoxRegions(sequence, parameters)
            .Select(r => new DisorderSpanItem(r.Start, r.End)).ToArray();
        return new IupredRedoxToolResult(DisorderPredictor.PredictIupred3Redox(sequence, parameters), regions);
    }

    private const string Mc2DataVariable = "SEQERON_MC2_DATA";
    private const string MetapredictDataVariable = "SEQERON_METAPREDICT_DATA";
    private const string Iupred1DataVariable = "SEQERON_IUPRED1_DATA";
    private const string DisEmblDataVariable = "SEQERON_DISEMBL_DATA";
    private const string EspritzDataVariable = "SEQERON_ESPRITZ_DATA";

    private static string? ResolveDirectory(string? given, string variable) =>
        string.IsNullOrWhiteSpace(given) ? Environment.GetEnvironmentVariable(variable) : given;

    private static T LoadWithDirectory<T>(string? given, string variable, string what, string parameterName, Func<string, T> load)
    {
        string? directory = ResolveDirectory(given, variable);
        if (string.IsNullOrWhiteSpace(directory))
            throw new ArgumentException($"{what} is third-party licensed and not bundled: give {parameterName} or set {variable} on the server.", parameterName);
        try
        {
            return load(directory);
        }
        catch (Exception e) when (e is FileNotFoundException or DirectoryNotFoundException or FormatException)
        {
            throw new ArgumentException($"{what} not usable under '{directory}': {e.Message}", parameterName, e);
        }
    }

    [McpServerTool(Name = "predict_morfchibi", Title = "Disorder — MoRFchibi 2.0", ReadOnly = true)]
    [Description("MoRFchibi 2.0 (MC2, Malhis & Gsponer) per-residue MoRF propensity: ensemble of four convolutional networks with prior correction and 5-point smoothing, evaluated in single precision as the PyTorch reference. Needs the caller's clone of github.com/NawarMalhis/MC2 (Models/MM0-3.cnn, Stuff/P.tsv, LNPPI.tsv, priors.tsv; no licence, not bundled).")]
    public static ResidueScoresResult PredictMoRFchibi(
        [Description("Protein sequence; the first residue must be a standard amino acid.")] string sequence,
        [Description("Server-side MC2 directory; default: environment variable " + Mc2DataVariable + ".")] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var parameters = LoadWithDirectory(parametersDirectory, Mc2DataVariable, "MoRFchibi 2.0 parameters", nameof(parametersDirectory),
            DisorderPredictor.MoRFchibiParameters.LoadFromDirectory);
        return new ResidueScoresResult(DisorderPredictor.PredictMoRFchibi(sequence, parameters));
    }

    [McpServerTool(Name = "predict_disorder_metapredict", Title = "Disorder — metapredict BiLSTM", ReadOnly = true)]
    [Description("metapredict (Emenecker, Griffith & Holehouse 2021; V2 2022; V3 2024) per-residue consensus-disorder score: one-hot bidirectional LSTM (V1 5x1, V2 10x2, V3 52x2 + LayerNorm) with a linear read-out, clipped to [0,1] (higher = more disordered; default thresholds V1 0.42, V2/V3 0.5). Needs the caller's network file from the metapredict PyPI package (metapredict/backend/networks; the weights are not bundled).")]
    public static MetapredictResult PredictDisorderMetapredict(
        [Description("Protein sequence of the 20 standard amino acids (case-insensitive).")] string sequence,
        [Description("Network generation: V1, V2 or V3 (default).")] string version = "V3",
        [Description("Server-side path to the network file, or to a directory holding it (a metapredict checkout/install root also works); default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Clip the scores to [0,1] as metapredict does (default); false returns the raw regression output.")] bool normalized = true)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (!Enum.TryParse<DisorderPredictor.MetapredictVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
            throw new ArgumentException($"Unknown metapredict version '{version}': use V1, V2 or V3.", nameof(version));

        var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict network", nameof(networkPath),
            p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
        return new MetapredictResult(DisorderPredictor.PredictMetapredict(sequence, network, normalized), network.DefaultThreshold);
    }

    [McpServerTool(Name = "predict_disorder_domains", Title = "Disorder — metapredict domain decomposition", ReadOnly = true)]
    [Description("metapredict predict_disorder_domains: splits a per-residue disorder score into disordered regions (IDRs) and folded domains (0-based, half-open, complementary): cubic Savitzky-Golay smoothing (window 2 x minimumIdrSize), threshold, closing of gaps up to gapClosure, removal of IDRs shorter than minimumIdrSize, relaxed re-evaluation (0.75 / 0.35 / 0.25 x threshold) of folded gaps shorter than minimumFoldedDomain / 35 / 20. Give either 'scores' (any predictor; predict_disorder_domains_from_external_scores) or 'sequence' (the metapredict network score rounded to 4 decimals, network file from networkPath / " + MetapredictDataVariable + ").")]
    public static DisorderDomainsToolResult PredictDisorderDomains(
        [Description("Protein sequence of the 20 standard amino acids: scores come from the metapredict network. Exactly one of sequence / scores.")] string? sequence = null,
        [Description("Per-residue disorder scores from any predictor. Exactly one of sequence / scores.")] double[]? scores = null,
        [Description("Network generation for the sequence mode: V1, V2 or V3 (default).")] string version = "V3",
        [Description("Server-side path to the metapredict network file or directory (sequence mode); default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Score above which a residue can belong to an IDR, in [0,1]; default: 0.5 for scores, the network's own (V1 0.42, V2/V3 0.5) for a sequence.")] double? disorderThreshold = null,
        [Description("Shortest possible IDR, also the smoothing window / 2 (default 12).")] int minimumIdrSize = 12,
        [Description("Gaps shorter than this are re-evaluated with the relaxed threshold (default 50).")] int minimumFoldedDomain = 50,
        [Description("Largest gap between two disordered stretches that is closed (default 10).")] int gapClosure = 10,
        [Description("Scores mode only: use minimumFoldedDomain instead of the fixed 35 / 20 residue limits of the relaxed re-evaluation.")] bool overrideFoldedDomainMinSize = false)
    {
        if (string.IsNullOrEmpty(sequence) == (scores is null))
            throw new ArgumentException("Give exactly one of sequence or scores.", nameof(sequence));

        DisorderPredictor.DisorderDomainsResult result;
        double threshold;
        if (scores is not null)
        {
            threshold = disorderThreshold ?? 0.5;
            result = DisorderPredictor.PredictDisorderDomains(scores, threshold, minimumIdrSize, minimumFoldedDomain, gapClosure, overrideFoldedDomainMinSize);
        }
        else
        {
            if (overrideFoldedDomainMinSize)
                throw new ArgumentException("overrideFoldedDomainMinSize applies to the scores mode only (metapredict's predict_disorder_domains has no such option).", nameof(overrideFoldedDomainMinSize));
            if (!Enum.TryParse<DisorderPredictor.MetapredictVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
                throw new ArgumentException($"Unknown metapredict version '{version}': use V1, V2 or V3.", nameof(version));
            var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict network", nameof(networkPath),
                p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
            threshold = disorderThreshold ?? network.DefaultThreshold;
            result = DisorderPredictor.PredictMetapredictDomains(sequence!, network, threshold, minimumIdrSize, minimumFoldedDomain, gapClosure);
        }
        return new DisorderDomainsToolResult(result.Scores, result.SmoothedScores,
            result.Disordered.Select(d => new DisorderSpanItem(d.Start, d.End)).ToArray(),
            result.Folded.Select(d => new DisorderSpanItem(d.Start, d.End)).ToArray(), threshold);
    }

    [McpServerTool(Name = "predict_plddt", Title = "pLDDT — metapredict predict_pLDDT", ReadOnly = true)]
    [Description("metapredict predict_pLDDT: per-residue predicted AlphaFold2 pLDDT from sequence (one-hot bidirectional LSTM regressor: V1 'alphaPredict' 100 x 2, V2 29 x 1 + LayerNorm), on the 0-100 scale by default, clipped; returnDecimals gives the 0-1 fraction, asDisorderScore the inverse rescaled disorder score 1 - (pLDDT - plddtBase) / (plddtTop - plddtBase). Needs the caller's network file from the metapredict PyPI package (backend/ppLDDT/networks; the weights are not bundled).")]
    public static PlddtResult PredictPlddt(
        [Description("Protein sequence of the 20 standard amino acids (case-insensitive).")] string sequence,
        [Description("Network generation: V1 or V2 (default).")] string version = "V2",
        [Description("Server-side path to the network file, or to a directory holding it (a metapredict checkout/install root also works); default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Return the 0-1 fraction instead of the 0-100 pLDDT scale.")] bool returnDecimals = false,
        [Description("Return the disorder score derived from pLDDT (implies returnDecimals).")] bool asDisorderScore = false,
        [Description("pLDDT fraction mapped to disorder 1 (default 0.35).")] double plddtBase = 0.35,
        [Description("pLDDT fraction mapped to disorder 0 (default 0.95).")] double plddtTop = 0.95,
        [Description("Clip to the valid range as metapredict does (default); false returns the unclipped values.")] bool normalized = true,
        [Description("Round to 4 decimals in single precision as metapredict's default round_values=True (default false: full precision).")] bool roundValues = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (!Enum.TryParse<DisorderPredictor.PlddtVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
            throw new ArgumentException($"Unknown pLDDT network version '{version}': use V1 or V2.", nameof(version));

        var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict pLDDT network", nameof(networkPath),
            p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
        string scale = returnDecimals ? "pLDDT fraction 0-1" : "pLDDT 0-100";
        if (asDisorderScore) scale = "disorder score 0-1";
        return new PlddtResult(DisorderPredictor.PredictPlddt(sequence, network, returnDecimals, asDisorderScore, plddtBase, plddtTop, normalized, roundValues), scale);
    }

    [McpServerTool(Name = "predict_foldindex", Title = "Disorder — FoldIndex (Uversky charge-hydropathy)", ReadOnly = true)]
    [Description("FoldIndex (Uversky, Gillespie & Fink 2000; Prilusky et al. 2005) per-residue charge-hydropathy score of the window centred on each residue: 2.785 x <H> - |<R>| - 1.151 with <H> the mean Kyte-Doolittle hydropathy rescaled to 0-1 and <R> the mean net charge at pH 7 (K, R +1; D, E -1); negative = natively unfolded. Default window 51 as the server and Sherlocc; null where the window does not fit. sherloccRounding reproduces sherlocc.pl exactly (three-decimal tables and means).")]
    public static FoldIndexToolResult PredictFoldIndex(
        [Description("Protein sequence of the 20 standard amino acids (case-insensitive).")] string sequence,
        [Description("Window size (default 51); an even window has one more residue on the left of the centre, as Sherlocc.")] int window = 51,
        [Description("Reproduce sherlocc.pl: hydropathy table, window means and value rounded to three decimals (default false: unrounded formula).")] bool sherloccRounding = false,
        [Description("Shortest reported unfolded region in residues (default 1; Sherlocc's conservative intervals are longer than 25, i.e. 26).")] int minimumUnfoldedLength = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var result = DisorderPredictor.PredictFoldIndex(sequence, window, sherloccRounding, minimumUnfoldedLength);
        return new FoldIndexToolResult(result.Window, result.Scores.Select(v => double.IsNaN(v) ? (double?)null : v).ToArray(),
            result.Unfolded.Select(d => new DisorderSpanItem(d.Start, d.End)).ToArray());
    }

    [McpServerTool(Name = "predict_compositional_bias_flps", Title = "Compositional bias — fLPS (Harrison 2017)", ReadOnly = true)]
    [Description("fLPS (Harrison 2017, BMC Bioinformatics 18:476; port of fLPS.c, BSD-3): low-probability subsequences of single-residue (SINGLE), multiple-residue (MULTIPLE, merged) and whole-sequence (WHOLE) compositional bias with binomial P-values against a background composition (SCOP domains, equal 0.05 or a user composition), windows 15-500 by default (-m, -M), P-value threshold 1e-3 (-t). Accepts one sequence or FASTA text (several records); only the letters ACDEFGHIKLMNPQRSTVWXY count, other characters are dropped as in fLPS; input is curtailed to 20,000 characters. output: short (default), long or masked reproduces the program's text. Out-of-range windows / thresholds are replaced by the defaults as fLPS does.")]
    public static CompositionalBiasToolResult PredictCompositionalBiasFlps(
        [Description("Protein sequence or FASTA text (several records allowed).")] string sequence,
        [Description("Output format of 'output': short (default), long or masked.")] string outputFormat = "short",
        [Description("Minimum window (fLPS -m, 5-1000, default 15).")] int minWindow = 15,
        [Description("Maximum window (fLPS -M, 5-1000, default 500).")] int maxWindow = 500,
        [Description("Binomial P-value threshold (fLPS -t, > 0, at most 0.001; default 0.001).")] double pValueThreshold = 1e-3,
        [Description("Background composition: domains (default), equal, or user (then userComposition is required).")] string background = "domains",
        [Description("For background=user: composition file text, one 'residue frequency' per line (as the COMPOSITION.awk output); residues not listed keep the domain frequency.")] string? userComposition = null,
        [Description("Only SINGLE biases (fLPS -s): no merging, no WHOLE (default false).")] bool singleResidueOnly = false,
        [Description("Header and footer lines in 'output' (fLPS -d, default false).")] bool headerFooter = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        var format = outputFormat?.Trim().ToLowerInvariant() switch
        {
            "short" => DisorderPredictor.CompositionalBiasFormat.Short,
            "long" => DisorderPredictor.CompositionalBiasFormat.Long,
            "masked" => DisorderPredictor.CompositionalBiasFormat.Masked,
            _ => throw new ArgumentException($"Unknown output format '{outputFormat}': use short, long or masked.", nameof(outputFormat)),
        };
        var bg = background?.Trim().ToLowerInvariant() switch
        {
            "domains" => DisorderPredictor.CompositionalBiasBackground.Domains,
            "equal" => DisorderPredictor.CompositionalBiasBackground.Equal,
            "user" => DisorderPredictor.CompositionalBiasBackground.User,
            _ => throw new ArgumentException($"Unknown background '{background}': use domains, equal or user.", nameof(background)),
        };
        if (bg == DisorderPredictor.CompositionalBiasBackground.User && string.IsNullOrWhiteSpace(userComposition))
            throw new ArgumentException("background=user requires userComposition.", nameof(userComposition));
        if (!(pValueThreshold > 0))
            throw new ArgumentOutOfRangeException(nameof(pValueThreshold), "The P-value threshold must be above 0.");

        var options = new DisorderPredictor.FlpsOptions(minWindow, maxWindow, pValueThreshold, bg,
            bg == DisorderPredictor.CompositionalBiasBackground.User ? DisorderPredictor.ParseCompositionalBiasComposition(userComposition!) : null,
            singleResidueOnly);
        var results = DisorderPredictor.DetectCompositionalBiasFasta(sequence, options);

        static CompositionalBiasRegionItem[] Items(IEnumerable<DisorderPredictor.CompositionalBiasRegion> regions) => regions
            .Select(r => new CompositionalBiasRegionItem(r.Start, r.End, r.ResidueCount, r.Log10PValue, r.PValue, r.Signature, r.SumLog10PValue,
                r.CoreStart, r.CoreEnd, r.Core, r.NTermContext, r.Sequence, r.CTermContext))
            .ToArray();
        return new CompositionalBiasToolResult(
            results.Select(r => new CompositionalBiasSequenceItem(r.Name, r.Length, Items(r.Single), Items(r.Multiple), Items(r.Whole))).ToArray(),
            DisorderPredictor.FormatCompositionalBias(results, format, headerFooter));
    }

    [McpServerTool(Name = "predict_isunstruct", Title = "Disorder — IsUnstruct (Ising model)", ReadOnly = true)]
    [Description("IsUnstruct 2.02 (Lobanov & Galzitskaya 2011): probability that each residue is unstructured from an exact one-dimensional Ising-chain partition function (residue-specific energies, state-change coupling, terminus terms, 171 expression-tag / linker patterns scored as structured-to-be-excluded). 'unstructured' is probability > 0.5 as the program's 'U'. patterns: all (default), hisTagOnly, none (program option -use_pattern 2 / 1 / 0).")]
    public static IsUnstructToolResult PredictIsUnstruct(
        [Description("Protein sequence (whitespace skipped, upper-cased; characters other than the 20 amino acids count as the unknown residue).")] string sequence,
        [Description("Pattern option: all (default), hisTagOnly or none.")] string patterns = "all")
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        var option = patterns?.Trim().ToLowerInvariant() switch
        {
            "all" => DisorderPredictor.IsUnstructPatterns.All,
            "histagonly" => DisorderPredictor.IsUnstructPatterns.HisTagOnly,
            "none" => DisorderPredictor.IsUnstructPatterns.None,
            _ => throw new ArgumentException($"Unknown patterns '{patterns}': use all, hisTagOnly or none.", nameof(patterns)),
        };
        var r = DisorderPredictor.PredictIsUnstruct(sequence, option);
        return new IsUnstructToolResult(r.Probabilities, r.InPattern, r.Probabilities.Select(p => p > 0.5).ToArray());
    }

    [McpServerTool(Name = "predict_dynamine", Title = "Protein dynamics — DynaMine", ReadOnly = true)]
    [Description("DynaMine (Cilia et al. 2013, 2014): backbone and side-chain S2 order parameters (rigid > 0.8, flexible < 0.69 for the backbone; low values mark disorder) and the PPII, coil, sheet and helix propensities of every residue from the sequence alone, as the additive window models (bias + per-offset, per-amino-acid corrections) of the b2bTools 3.0.9 wheel. The window follows the reference (more than 51 residues: 51; 25-51: 25; 19-24: 19; otherwise the largest odd size up to the length; fewer than 5 residues: no prediction). type: all (default), backbone, sidechain, ppII, coil, sheet or helix.")]
    public static DynaMineToolResult PredictDynaMine(
        [Description("Protein sequence of at least 5 residues (whitespace skipped, upper-cased; characters other than the 20 amino acids count as the unknown residue X).")] string sequence,
        [Description("Prediction type: all (default), backbone, sidechain, ppII, coil, sheet or helix.")] string type = "all",
        [Description("Window size instead of the automatic one (a size of the model table, e.g. 5-25 odd, 38 for ppII/coil/sheet/helix, 51).")] int? forceWindow = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        string key = type?.Trim() ?? string.Empty;
        IEnumerable<DisorderPredictor.DynaMineType> types;
        if (key.Equals("all", StringComparison.OrdinalIgnoreCase))
            types = Enum.GetValues<DisorderPredictor.DynaMineType>();
        else if (Enum.TryParse<DisorderPredictor.DynaMineType>(key, ignoreCase: true, out var one) && Enum.IsDefined(one))
            types = [one];
        else
            throw new ArgumentException($"Unknown type '{type}': use all, backbone, sidechain, ppII, coil, sheet or helix.", nameof(type));
        return new DynaMineToolResult(types.Select(t =>
        {
            var r = DisorderPredictor.PredictDynaMine(sequence, t, forceWindow);
            return new DynaMineTrackItem(t.ToString(), r.Window, r.Values);
        }).ToArray());
    }

    [McpServerTool(Name = "predict_ronn", Title = "Disorder — RONN (bio-basis-function networks)", ReadOnly = true)]
    [Description("RONN (Yang, Thomson, McNeil & Esnouf 2005): probability that each residue is natively disordered, from ten bio-basis-function networks that compare every 19-residue window with ~330 prototype fragments (BLOSUM62-like similarity) and convert the network output to a posterior with the disorder prior. Numerics and the ten prototype databases are those of BioJava JRONN (single precision). A residue is disordered when its score rounded to two decimals is above 0.5; regions are maximal runs of such residues.")]
    public static RonnToolResult PredictRonn(
        [Description("Protein sequence of at least 20 residues (whitespace skipped, upper-cased; letters A-Y; B, J, O, U and X read as alanine as in the reference; Z and other characters are rejected).")] string sequence,
        [Description("Prior probability of disorder, strictly between 0 and 1 (default 0.53 as JRONN).")] double disorderPrior = 0.53)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        var r = DisorderPredictor.PredictRonn(sequence, (float)disorderPrior);
        return new RonnToolResult(r.Scores, r.Disordered, r.Regions.Select(d => new DisorderSpanItem(d.Start, d.End)).ToArray());
    }

    [McpServerTool(Name = "predict_metapredict_all", Title = "metapredict — predict_all (V1-V3 disorder + V1-V2 pLDDT)", ReadOnly = true)]
    [Description("metapredict predict_all: the disorder networks V1, V2 and V3 and the pLDDT regressors V1 and V2 (0-1 fractions) of one sequence in one call, clipped and rounded to 4 decimals in single precision as the reference. Needs the caller's metapredict installation or checkout root (all five network files: backend/networks and backend/ppLDDT/networks; the weights are not bundled).")]
    public static MetapredictAllToolResult PredictMetapredictAll(
        [Description("Protein sequence of the 20 standard amino acids (case-insensitive).")] string sequence,
        [Description("Server-side path to a metapredict install / checkout root (or a directory holding the five network files); default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Round to 4 decimals as metapredict does (default); false returns full precision.")] bool roundValues = true)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var networks = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict networks", nameof(networkPath),
            DisorderPredictor.MetapredictNetworkSet.LoadFromPath);
        var r = DisorderPredictor.PredictMetapredictAll(sequence, networks, roundValues);
        return new MetapredictAllToolResult(r.PlddtV1, r.PlddtV2, r.DisorderV1, r.DisorderV2, r.DisorderV3);
    }

    [McpServerTool(Name = "percent_disorder", Title = "Disorder — metapredict percent_disorder", ReadOnly = true)]
    [Description("metapredict percent_disorder: the percentage of residues that are disordered (0-100, rounded to 3 decimals), either the fraction with a (4-decimal rounded) score at or above the threshold (mode 'threshold', default) or the fraction inside the IDRs of the domain decomposition (mode 'disorder_domains'). Default threshold: the network's own (V1 0.42, V2/V3 0.5). Needs the caller's network file (the weights are not bundled).")]
    public static PercentDisorderToolResult PercentDisorder(
        [Description("Protein sequence of the 20 standard amino acids (case-insensitive).")] string sequence,
        [Description("Network generation: V1, V2 or V3 (default).")] string version = "V3",
        [Description("Server-side path to the network file or directory; default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Disorder threshold in [0,1]; default: the network's own.")] double? disorderThreshold = null,
        [Description("'threshold' (default) or 'disorder_domains'.")] string mode = "threshold")
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (!Enum.TryParse<DisorderPredictor.MetapredictVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
            throw new ArgumentException($"Unknown metapredict version '{version}': use V1, V2 or V3.", nameof(version));
        var m = (mode ?? "").Trim().Replace("_", "").Replace("-", "");
        if (!Enum.TryParse<DisorderPredictor.PercentDisorderMode>(m, ignoreCase: true, out var pm) || !Enum.IsDefined(pm))
            throw new ArgumentException($"Unknown mode '{mode}': use 'threshold' or 'disorder_domains'.", nameof(mode));

        var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict network", nameof(networkPath),
            p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
        double threshold = disorderThreshold ?? network.DefaultThreshold;
        return new PercentDisorderToolResult(DisorderPredictor.PercentDisorder(sequence, network, threshold, pm), threshold,
            pm == DisorderPredictor.PercentDisorderMode.Threshold ? "threshold" : "disorder_domains");
    }

    private static (string Header, string Sequence)[] ReadProteinFastaRecords(string fasta)
    {
        if (string.IsNullOrWhiteSpace(fasta))
            throw new ArgumentException("FASTA text cannot be null or empty", nameof(fasta));
        return FastaParser.Parse(fasta, new FastaReadOptions { Alphabet = SequenceAlphabet.Any, PreserveCase = true })
            .Select(r => (r.Header, r.Sequence)).ToArray();
    }

    private static DisorderPredictor.InvalidSequenceAction ParseInvalidSequenceAction(string? action)
    {
        var a = (action ?? "").Trim().Replace("_", "").Replace("-", "");
        if (!Enum.TryParse<DisorderPredictor.InvalidSequenceAction>(a, ignoreCase: true, out var parsed) || !Enum.IsDefined(parsed))
            throw new ArgumentException($"Unknown invalidSequenceAction '{action}': use ignore, fail, remove, convert, convert-ignore or convert-remove.", nameof(action));
        return parsed;
    }

    private static MetapredictFastaResult FastaResult(IReadOnlyList<DisorderPredictor.MetapredictFastaRecord> records, string scale) =>
        new(records.Select(r => new MetapredictFastaItem(r.Header, r.Sequence, r.Scores)).ToArray(), scale);

    [McpServerTool(Name = "predict_disorder_metapredict_fasta", Title = "Disorder — metapredict predict_disorder_fasta", ReadOnly = true)]
    [Description("metapredict predict_disorder_fasta on FASTA text: the per-residue disorder score of every record (header = the whole line after '>'), rounded to 4 decimals as the reference. Non-standard residues are handled as protfasta read_fasta(invalid_sequence_action) does: 'convert' (default) maps B to N, U to C, X to G, Z to Q and deletes '*', '-' and blanks; a duplicate header, an empty record or a residue that stays invalid is an error. Needs the caller's network file (the weights are not bundled).")]
    public static MetapredictFastaResult PredictDisorderMetapredictFasta(
        [Description("FASTA text of protein records.")] string fasta,
        [Description("Network generation: V1, V2 or V3 (default).")] string version = "V3",
        [Description("Server-side path to the network file or directory; default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("Clip the scores to [0,1] as metapredict does (default).")] bool normalized = true,
        [Description("protfasta invalid_sequence_action: ignore, fail, remove, convert (default), convert-ignore or convert-remove.")] string invalidSequenceAction = "convert")
    {
        var records = ReadProteinFastaRecords(fasta);
        var action = ParseInvalidSequenceAction(invalidSequenceAction);
        if (!Enum.TryParse<DisorderPredictor.MetapredictVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
            throw new ArgumentException($"Unknown metapredict version '{version}': use V1, V2 or V3.", nameof(version));
        var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict network", nameof(networkPath),
            p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
        try
        {
            return FastaResult(DisorderPredictor.PredictMetapredictFasta(records, network, normalized, action), "disorder score 0-1");
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, nameof(fasta), e);
        }
    }

    [McpServerTool(Name = "predict_plddt_fasta", Title = "pLDDT — metapredict predict_pLDDT_fasta", ReadOnly = true)]
    [Description("metapredict predict_pLDDT_fasta on FASTA text: the predicted pLDDT (0-100, clipped, rounded to 4 decimals as the reference) of every record (header = the whole line after '>'); non-standard residues as protfasta read_fasta(invalid_sequence_action) (default convert). Needs the caller's pLDDT network file (the weights are not bundled).")]
    public static MetapredictFastaResult PredictPlddtFasta(
        [Description("FASTA text of protein records.")] string fasta,
        [Description("Network generation: V1 or V2 (default).")] string version = "V2",
        [Description("Server-side path to the network file or directory; default: environment variable " + MetapredictDataVariable + ".")] string? networkPath = null,
        [Description("protfasta invalid_sequence_action: ignore, fail, remove, convert (default), convert-ignore or convert-remove.")] string invalidSequenceAction = "convert")
    {
        var records = ReadProteinFastaRecords(fasta);
        var action = ParseInvalidSequenceAction(invalidSequenceAction);
        if (!Enum.TryParse<DisorderPredictor.PlddtVersion>(version?.Trim(), ignoreCase: true, out var v) || !Enum.IsDefined(v))
            throw new ArgumentException($"Unknown pLDDT network version '{version}': use V1 or V2.", nameof(version));
        var network = LoadWithDirectory(networkPath, MetapredictDataVariable, "metapredict pLDDT network", nameof(networkPath),
            p => DisorderPredictor.MetapredictNetwork.LoadFromPath(p, v));
        try
        {
            return FastaResult(DisorderPredictor.PredictPlddtFasta(records, network, action), "pLDDT 0-100");
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, nameof(fasta), e);
        }
    }

    [McpServerTool(Name = "predict_espritz", Title = "Disorder — ESpritz (D / N / X)", ReadOnly = true)]
    [Description("ESpritz (Walsh 2012) per-residue disorder score: mean over the flavour's ensemble of the BRNN 3.01 second-stage disorder probability (D = DisProt, N = NMR, X = X-ray), with the MobiDB-lite threshold of the flavour (D 0.5072, N 0.3089, X 0.1434) and the per-residue state (score > threshold). Needs the caller's copy of the ESpritz files (MobiDB-lite bin/ESpritz: model_definition/ensembleD|N|X, models, atchley; third-party, not bundled).")]
    public static EspritzResult PredictEspritz(
        [Description("Protein sequence (case-insensitive); letters other than the 20 amino acids are encoded as zero vectors.")] string sequence,
        [Description("Flavour: D (default), N or X.")] string flavor = "D",
        [Description("Server-side ESpritz directory; default: environment variable " + EspritzDataVariable + ".")] string? espritzDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (!Enum.TryParse<DisorderPredictor.EspritzFlavor>(flavor?.Trim(), ignoreCase: true, out var f) || !Enum.IsDefined(f) || int.TryParse(flavor, out _))
            throw new ArgumentException($"Unknown ESpritz flavor '{flavor}': use D, N or X.", nameof(flavor));

        var ensemble = LoadWithDirectory(espritzDirectory, EspritzDataVariable, "ESpritz files", nameof(espritzDirectory),
            d => DisorderPredictor.EspritzEnsemble.LoadFromDirectory(d, f));
        return new EspritzResult(f.ToString(), DisorderPredictor.PredictEspritz(sequence, ensemble),
            DisorderPredictor.EspritzThreshold(f), DisorderPredictor.PredictEspritzStates(sequence, f, ensemble));
    }

    private const string PsipredDataVariable = "SEQERON_PSIPRED_DATA";
    private const string DisopredDataVariable = "SEQERON_DISOPRED_DATA";
    private const string DisopredLibraryVariable = "SEQERON_DISOPRED_LIB";

    [McpServerTool(Name = "predict_efoldmine", Title = "Folding — EFoldMine early-folding residues", ReadOnly = true)]
    [Description("EFoldMine (Raimondi 2017) per-residue early-folding probability from the sequence alone: DynaMine backbone / helix / sheet / coil / side-chain predictions, windowed over +-2 residues, through the RBF support-vector classifier of the b2bTools wheel (sklearn SVC, Platt probabilities from the LIBSVM pairwise coupling); calls at the reference threshold 0.169. Needs at least 7 residues. The tables are bundled (GPL-3, see Resources/DisoMine/NOTICE.md).")]
    public static EFoldMineToolResult PredictEFoldMine(
        [Description("Protein sequence of at least 7 residues (case-insensitive; letters other than the 20 amino acids read as X in DynaMine).")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var scores = DisorderPredictor.PredictEFoldMine(sequence);
        double threshold = DisorderPredictor.EFoldMineThreshold;
        return new EFoldMineToolResult(scores, threshold, scores.Select(v => v >= threshold).ToArray());
    }

    [McpServerTool(Name = "predict_psipred_single", Title = "Secondary structure — PSIPRED 4.1 (single sequence)", ReadOnly = true)]
    [Description("PSIPRED 4.1 secondary structure (Jones 1999) of one sequence as runpsipred_single runs it: seq2mtx pseudo-profile (BLOSUM62 x 100), the three first-pass networks averaged by confidence, then psipass2: states C / H / E and the three probabilities (three decimals) per residue. 5 to 9999 letters. Needs the caller's copy of the PSIPRED data/ directory (weights.dat, weights.dat2, weights.dat3, weights_p2.dat; GPL-3, 18 MB, not bundled).")]
    public static PsipredToolResult PredictPsipredSingle(
        [Description("Protein sequence of 5 to 9999 letters (case-insensitive).")] string sequence,
        [Description("Server-side PSIPRED data directory; default: environment variable " + PsipredDataVariable + ".")] string? psipredDirectory = null,
        [Description("psipass2 iteration count (default 1, as runpsipred_single).")] int iterations = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var networks = LoadWithDirectory(psipredDirectory, PsipredDataVariable, "PSIPRED weight files", nameof(psipredDirectory),
            DisorderPredictor.PsipredNetworks.LoadFromDirectory);
        var r = DisorderPredictor.PredictPsipred(sequence, networks, iterations);
        return new PsipredToolResult(r.Sequence, r.States, r.Coil, r.Helix, r.Strand);
    }

    [McpServerTool(Name = "predict_disomine", Title = "Disorder — DisoMine (b2bTools)", ReadOnly = true)]
    [Description("DisoMine (Orlando 2022) per-residue disorder probability: for every residue the 54 values of a +-4 window of DynaMine backbone and side-chain, EFoldMine and PSIPRED (single sequence) features through the bidirectional GRU of the b2bTools wheel, clipped to [0,1] (higher = more disordered). At least 20 letters A-Z. The network and EFoldMine tables are bundled (GPL-3); PSIPRED needs the caller's data/ directory (weights.dat, .dat2, .dat3, weights_p2.dat).")]
    public static ResidueScoresResult PredictDisoMine(
        [Description("Protein sequence of at least 20 letters A-Z (case-insensitive).")] string sequence,
        [Description("Server-side PSIPRED data directory; default: environment variable " + PsipredDataVariable + ".")] string? psipredDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var networks = LoadWithDirectory(psipredDirectory, PsipredDataVariable, "PSIPRED weight files", nameof(psipredDirectory),
            DisorderPredictor.PsipredNetworks.LoadFromDirectory);
        return new ResidueScoresResult(DisorderPredictor.PredictDisoMine(sequence, networks));
    }

    [McpServerTool(Name = "predict_disopred3", Title = "Disorder — DISOPRED 3.1 (disorder + protein binding)", ReadOnly = true)]
    [Description("DISOPRED 3.1 (Jones & Cozzetto 2015): DISOPRED2 linear classifiers, window neural network and nearest-neighbour library combined by a second network (disorder score, call), and the LIBSVM protein-binding model within the disordered regions. Input is a PSI-BLAST makemat profile (profile) or, when none is given, the single-sequence seq2mtx profile of the sequence (at least 14 residues; a degraded input, the programs were trained on three-iteration profiles). Needs the caller's DISOPRED distribution (data/ directory and dso_lib library; restricted licence, not bundled).")]
    public static Disopred3ToolResult PredictDisopred3(
        [Description("Protein sequence (at least 14 letters); ignored when profile is given.")] string? sequence = null,
        [Description("Optional PSI-BLAST profile text (makemat -P layout: length, sequence, 12 header lines, one 26-column row per residue).")] string? profile = null,
        [Description("Server-side DISOPRED data/ directory; default: environment variable " + DisopredDataVariable + ".")] string? dataDirectory = null,
        [Description("Server-side dso_lib directory; default: environment variable " + DisopredLibraryVariable + ".")] string? libraryDirectory = null,
        [Description("False-positive rate 1-10 (%) of the DISOPRED2 call (default 5); the combined score does not depend on it.")] int falsePositiveRate = 5,
        [Description("Run the protein-binding step (default true).")] bool proteinBinding = true)
    {
        if (string.IsNullOrWhiteSpace(profile) && string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("Give a sequence or a PSI-BLAST profile", nameof(sequence));
        if (falsePositiveRate is < 1 or > 10)
            throw new ArgumentOutOfRangeException(nameof(falsePositiveRate), "falsePositiveRate must be 1 to 10");

        DisorderPredictor.Disopred3Profile parsed;
        try
        {
            parsed = string.IsNullOrWhiteSpace(profile)
                ? DisorderPredictor.Disopred3Profile.FromSequence(sequence!)
                : DisorderPredictor.Disopred3Profile.Parse(profile);
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, nameof(profile), e);
        }

        string? library = ResolveDirectory(libraryDirectory, DisopredLibraryVariable);
        if (string.IsNullOrWhiteSpace(library))
            throw new ArgumentException($"The DISOPRED nearest-neighbour library (dso_lib) is third-party licensed and not bundled: give libraryDirectory or set {DisopredLibraryVariable} on the server.", nameof(libraryDirectory));
        var data = LoadWithDirectory(dataDirectory, DisopredDataVariable, "DISOPRED data files", nameof(dataDirectory),
            d => DisorderPredictor.Disopred3Data.Load(d, library));
        var r = DisorderPredictor.PredictDisopred3(parsed, data, falsePositiveRate, proteinBinding);
        return new Disopred3ToolResult(r.Sequence, r.Disopred2Score, r.Disopred2SmoothedScore, r.Disopred2Disordered, r.NeuralNetworkScore, r.NearestNeighbourScore,
            r.DisorderScore, r.Disordered, r.ProteinBindingScore, r.ProteinBindingStates);
    }

    [McpServerTool(Name = "predict_globplot", Title = "Disorder — GlobPlot", ReadOnly = true)]
    [Description("GlobPlot (Linding 2003) disorder score as run by MobiDB-lite: Russell/Linding propensity running sum differentiated by a TISEAN Savitzky-Golay filter (+-10); positive = disorder. Empty scores for a 1-residue sequence.")]
    public static ResidueScoresResult PredictGlobPlot(
        [Description("Protein sequence.")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new ResidueScoresResult(DisorderPredictor.PredictGlobPlot(sequence) ?? Array.Empty<double>());
    }

    [McpServerTool(Name = "predict_iupred1", Title = "Disorder — IUPred 1.0 (MobiDB-lite member)", ReadOnly = true)]
    [Description("IUPred 1.0 long or short as run by MobiDB-lite (iupred_string), 4-decimal scores. Needs the caller's IUPred 1.0 files ss, histo, ss_casp, histo_casp (e.g. MobiDB-lite bin/IUPred; academic licence, not bundled).")]
    public static ResidueScoresResult PredictIupred1(
        [Description("Protein sequence.")] string sequence,
        [Description("Use the short variant (default false = long).")] bool shortMode = false,
        [Description("Server-side IUPred 1.0 directory; default: environment variable " + Iupred1DataVariable + ".")] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var parameters = LoadWithDirectory(parametersDirectory, Iupred1DataVariable, "IUPred 1.0 files", nameof(parametersDirectory),
            DisorderPredictor.Iupred1Parameters.LoadFromDirectory);
        return new ResidueScoresResult(DisorderPredictor.PredictIupred1(sequence, parameters, shortMode));
    }

    [McpServerTool(Name = "predict_disembl", Title = "Disorder — DisEMBL (MobiDB-lite members)", ReadOnly = true)]
    [Description("DisEMBL 1.4 hot loops and REM465 scores as run by MobiDB-lite (neural networks + Savitzky-Golay 8, clipped at 0). Needs the caller's DisEMBL source headers russel.h, bfactor.h, missing.h (GPL, not bundled).")]
    public static DisEmblToolResult PredictDisEmbl(
        [Description("Protein sequence.")] string sequence,
        [Description("Server-side DisEMBL source directory; default: environment variable " + DisEmblDataVariable + ".")] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var parameters = LoadWithDirectory(parametersDirectory, DisEmblDataVariable, "DisEMBL headers", nameof(parametersDirectory),
            DisorderPredictor.DisEmblParameters.LoadFromDirectory);
        var (hotLoops, remark465) = DisorderPredictor.PredictDisEmbl(sequence, parameters);
        return new DisEmblToolResult(hotLoops ?? Array.Empty<double>(), remark465 ?? Array.Empty<double>());
    }

    private static DisorderPredictor.MobiDbLiteRelease ParseMobiDbLiteRelease(string release) =>
        Enum.TryParse<DisorderPredictor.MobiDbLiteRelease>(release, ignoreCase: true, out var value) && Enum.IsDefined(value)
            ? value
            : throw new ArgumentException("release must be V3 or V4.", nameof(release));

    [McpServerTool(Name = "predict_mobidb_lite_consensus", Title = "Disorder — MobiDB-lite Consensus", ReadOnly = true)]
    [Description("MobiDB-lite long-disorder consensus: >= 5 of 8 predictors (DisEMBL hot loops and REM465, ESpritz-D/-N/-X, GlobPlot, IUPred long/short) agree, morphology (3), merge of long IDRs, regions >= 20, flavor sub-regions. GlobPlot is always computed; IUPred 1.0 and DisEMBL when their directories are given or the server variables are set; ESpritz-D/-N/-X when the caller's ESpritz directory (MobiDB-lite bin/ESpritz: model_definition, models, atchley) is given or the server variable is set; every score vector can be supplied. Without all eight, force = true is required.")]
    public static MobiDbLiteConsensusToolResult PredictMobiDbLiteConsensus(
        [Description("Protein sequence.")] string sequence,
        [Description("ESpritz-D per-residue scores (threshold 0.5072).")] double[]? espritzD = null,
        [Description("ESpritz-N per-residue scores (threshold 0.3089).")] double[]? espritzN = null,
        [Description("ESpritz-X per-residue scores (threshold 0.1434).")] double[]? espritzX = null,
        [Description("Override the DisEMBL hot-loops scores (threshold 0.086).")] double[]? disemblHotLoops = null,
        [Description("Override the DisEMBL REM465 scores (threshold 0.5).")] double[]? disemblRem465 = null,
        [Description("Override the IUPred 1.0 long scores (threshold 0.5).")] double[]? iupredLong = null,
        [Description("Override the IUPred 1.0 short scores (threshold 0.5).")] double[]? iupredShort = null,
        [Description("Override the GlobPlot scores (threshold 0).")] double[]? globplot = null,
        [Description("Server-side IUPred 1.0 directory; default: environment variable " + Iupred1DataVariable + " (optional).")] string? iupred1Directory = null,
        [Description("Server-side DisEMBL source directory; default: environment variable " + DisEmblDataVariable + " (optional).")] string? disEmblDirectory = null,
        [Description("Server-side ESpritz directory (MobiDB-lite bin/ESpritz: model_definition/ensembleD|N|X, models, atchley); default: environment variable " + EspritzDataVariable + " (optional).")] string? espritzDirectory = null,
        [Description("Use the available subset of predictors (MobiDB-lite --force).")] bool force = false,
        [Description("Agreement threshold (default 0.625 = 5/8).")] double threshold = DisorderPredictor.MobiDbLiteConsensusThreshold,
        [Description("Round scores to 3 decimals before thresholding (MobiDB-lite --round).")] bool roundScores = false,
        [Description("Per-residue low-complexity mask for the sub-regions; default: SEG.")] bool[]? lowComplexityMask = null,
        [Description("MobiDB-lite release for the sub-regions: V4 (default) or V3.")] string release = "V4")
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var scores = new Dictionary<DisorderPredictor.MobiDbLitePredictor, IReadOnlyList<double>?>();
        string? iuDir = ResolveDirectory(iupred1Directory, Iupred1DataVariable);
        string? deDir = ResolveDirectory(disEmblDirectory, DisEmblDataVariable);
        string? esDir = ResolveDirectory(espritzDirectory, EspritzDataVariable);
        DisorderPredictor.EspritzEnsemble? Esp(DisorderPredictor.EspritzFlavor f, double[]? given) =>
            string.IsNullOrWhiteSpace(esDir) || given is not null
                ? null
                : LoadWithDirectory(esDir, EspritzDataVariable, "ESpritz files", nameof(espritzDirectory), d => DisorderPredictor.EspritzEnsemble.LoadFromDirectory(d, f));
        var computed = DisorderPredictor.ComputeMobiDbLiteMemberScores(
            sequence,
            string.IsNullOrWhiteSpace(iuDir) ? null : LoadWithDirectory(iuDir, Iupred1DataVariable, "IUPred 1.0 files", nameof(iupred1Directory), DisorderPredictor.Iupred1Parameters.LoadFromDirectory),
            string.IsNullOrWhiteSpace(deDir) ? null : LoadWithDirectory(deDir, DisEmblDataVariable, "DisEMBL headers", nameof(disEmblDirectory), DisorderPredictor.DisEmblParameters.LoadFromDirectory),
            Esp(DisorderPredictor.EspritzFlavor.D, espritzD), Esp(DisorderPredictor.EspritzFlavor.N, espritzN), Esp(DisorderPredictor.EspritzFlavor.X, espritzX));
        foreach (var kv in computed) scores[kv.Key] = kv.Value;
        void Override(DisorderPredictor.MobiDbLitePredictor p, double[]? given) { if (given is not null) scores[p] = given; }
        Override(DisorderPredictor.MobiDbLitePredictor.EspritzD, espritzD);
        Override(DisorderPredictor.MobiDbLitePredictor.EspritzN, espritzN);
        Override(DisorderPredictor.MobiDbLitePredictor.EspritzX, espritzX);
        Override(DisorderPredictor.MobiDbLitePredictor.DisEmblHotLoops, disemblHotLoops);
        Override(DisorderPredictor.MobiDbLitePredictor.DisEmblRem465, disemblRem465);
        Override(DisorderPredictor.MobiDbLitePredictor.IupredLong, iupredLong);
        Override(DisorderPredictor.MobiDbLitePredictor.IupredShort, iupredShort);
        Override(DisorderPredictor.MobiDbLitePredictor.GlobPlot, globplot);

        var result = DisorderPredictor.PredictMobiDbLiteConsensus(
            sequence, scores, force, threshold, roundScores, lowComplexityMask, ParseMobiDbLiteRelease(release));
        return new MobiDbLiteConsensusToolResult(
            result.Agreement, result.PredictorsUsed, result.States,
            result.Regions.Select(r => new DisorderSpanItem(r.Start, r.End)).ToArray(),
            result.Subregions.Select(r => new DisorderFlavorSubregionItem(r.Start, r.End, r.Flavor.ToString())).ToArray());
    }

    [McpServerTool(Name = "predict_anchor2", Title = "Disorder — ANCHOR2 Binding Profile", ReadOnly = true)]
    [Description("ANCHOR2 (Meszaros 2018) per-residue probability of a disordered binding region. Needs the caller's licensed IUPred2A parameter tables.")]
    public static ResidueScoresResult PredictAnchor2(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new ResidueScoresResult(DisorderPredictor.PredictAnchor2(sequence, LoadIupred2a(parametersDirectory)));
    }

    [McpServerTool(Name = "predict_morfs_anchor2", Title = "Disorder — ANCHOR2 Binding Regions", ReadOnly = true)]
    [Description("Disordered binding regions: maximal runs with ANCHOR2 probability > 0.5 (0-based inclusive; score = mean probability). Needs the caller's licensed IUPred2A parameter tables.")]
    public static PredictMorfsResult PredictMorfsAnchor2(
        [Description("Protein sequence.")] string sequence,
        [Description(Iupred2aDirectoryDescription)] string? parametersDirectory = null,
        [Description("Minimum reported run length (default 1; ANCHOR2 publishes no length filter).")] int minLength = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        var items = DisorderPredictor
            .PredictMoRFsAnchor2(sequence, LoadIupred2a(parametersDirectory), minLength)
            .Select(t => new MorfItem(t.Start, t.End, t.Score))
            .ToArray();
        return new PredictMorfsResult(items);
    }

    [McpServerTool(Name = "disorder_propensity", Title = "Disorder — TOP-IDP Propensity", ReadOnly = true)]
    [Description("Returns the TOP-IDP propensity value for a single amino acid (Campen 2008); 0 (a placeholder, not a scale value) for anything but the 20 standard residues.")]
    public static DisorderPropensityResult DisorderPropensity(
        [Description("Single amino acid letter (length-1 string).")] string aminoAcid)
    {
        return new DisorderPropensityResult(DisorderPredictor.GetDisorderPropensity(RequireChar(aminoAcid, nameof(aminoAcid))));
    }

    [McpServerTool(Name = "is_disorder_promoting", Title = "Disorder — Is Promoting Residue", ReadOnly = true)]
    [Description("Whether an amino acid is in Dunker's disorder-promoting set {A, R, G, Q, S, P, E, K} (Dunker 2001).")]
    public static IsDisorderPromotingResult IsDisorderPromoting(
        [Description("Single amino acid letter (length-1 string).")] string aminoAcid)
    {
        return new IsDisorderPromotingResult(DisorderPredictor.IsDisorderPromoting(RequireChar(aminoAcid, nameof(aminoAcid))));
    }

    #endregion

    #region GcSkewCalculator

    [McpServerTool(Name = "gc_skew", Title = "GC Skew — Whole Sequence", ReadOnly = true)]
    [Description("Whole-sequence GC skew = (G - C) / (G + C). Range [-1, 1]; 0 if no G/C.")]
    public static GcSkewResult GcSkew(
        [Description("DNA sequence.")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new GcSkewResult(GcSkewCalculator.CalculateGcSkew(sequence));
    }

    [McpServerTool(Name = "windowed_gc_skew", Title = "GC Skew — Sliding Window", ReadOnly = true)]
    [Description("Sliding-window GC skew along a sequence; each point reports center position and window bounds.")]
    public static WindowedGcSkewResult WindowedGcSkew(
        [Description("DNA sequence.")] string sequence,
        [Description("Window size in bp (default 1000).")] int windowSize = 1000,
        [Description("Step size in bp (default 100).")] int stepSize = 100,
        [Description("Also emit trailing partial window(s) truncated at the sequence end (default false). With stepSize == windowSize this matches Biopython GC_skew.")] bool includePartialWindow = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (stepSize < 1)
            throw new ArgumentOutOfRangeException(nameof(stepSize), "Step size must be at least 1");

        var items = GcSkewCalculator
            .CalculateWindowedGcSkew(sequence, windowSize, stepSize, includePartialWindow)
            .Select(p => new GcSkewPointItem(p.Position, p.GcSkew, p.WindowStart, p.WindowEnd))
            .ToArray();
        return new WindowedGcSkewResult(items);
    }

    [McpServerTool(Name = "cumulative_gc_skew", Title = "GC Skew — Cumulative", ReadOnly = true)]
    [Description("Cumulative GC skew along the sequence — minimum approximates origin and maximum approximates terminus of replication.")]
    public static CumulativeGcSkewResult CumulativeGcSkew(
        [Description("DNA sequence.")] string sequence,
        [Description("Window size (default 1000).")] int windowSize = 1000,
        [Description("Also include the trailing partial window in the running sum (default false; true matches Biopython GC_skew).")] bool includePartialWindow = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");

        var items = GcSkewCalculator
            .CalculateCumulativeGcSkew(sequence, windowSize, includePartialWindow)
            .Select(p => new CumulativeGcSkewPointItem(p.Position, p.GcSkew, p.CumulativeGcSkew))
            .ToArray();
        return new CumulativeGcSkewResult(items);
    }

    [McpServerTool(Name = "at_skew", Title = "AT Skew — Whole Sequence", ReadOnly = true)]
    [Description("Whole-sequence AT skew = (A - T) / (A + T). Range [-1, 1]; 0 if no A/T.")]
    public static AtSkewResult AtSkew(
        [Description("DNA sequence.")] string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));

        return new AtSkewResult(GcSkewCalculator.CalculateAtSkew(sequence));
    }

    [McpServerTool(Name = "predict_replication_origin", Title = "GC Skew — Predict Origin/Terminus", ReadOnly = true)]
    [Description("Predicts replication origin and terminus from cumulative GC skew extrema (per-base #G-#C walk, Rosalind BA1F). Also returns ALL minimizing/maximizing prefix indices. Optional windowSize switches to Grigoriev's windowed cumulative skew (window centres; linear only). Optional skewIndexWindow adds the SkewIT Skew Index (skewi.py). Best on complete circular bacterial genomes.")]
    public static PredictReplicationOriginResult PredictReplicationOrigin(
        [Description("DNA sequence (ideally complete circular genome).")] string sequence,
        [Description("Treat the input as a circular chromosome: prefix index n is the same junction as 0, positions reported mod n in [0, n-1] (default false = linear, positions in [0, n]). Not combinable with windowSize.")] bool circular = false,
        [Description("Optional Grigoriev (1998) window in bp (>= 1): origin/terminus = centre (start + windowSize/2) of the first adjacent non-overlapping complete window with the minimum/maximum running sum of (G-C)/(G+C); skews are those cumulative values. Omit (default) for the per-base walk. With a window, originPositions/terminusPositions are empty (they are per-base prefix indices); circular=true is rejected.")] int? windowSize = null,
        [Description("Optional SkewIT window k in bp (>= 1; SkewIT default 20000): adds skewIndex, the Lu & Salzberg 2020 Skew Index in (0, 1] exactly as skewi.py, or null when skewi.py reports none (e.g. fewer than 13 windows). Omit to skip.")] int? skewIndexWindow = null)
    {
        var dna = RequireDna(sequence, nameof(sequence));
        if (windowSize is < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 1");
        if (skewIndexWindow is < 1)
            throw new ArgumentOutOfRangeException(nameof(skewIndexWindow), "Skew index window must be at least 1");
        if (windowSize is not null && circular)
            throw new ArgumentException(
                "circular is not supported with windowSize (the windowed Grigoriev prediction is linear)", nameof(circular));

        double? skewIndex = skewIndexWindow is { } k ? GcSkewCalculator.CalculateSkewIndex(dna, k) : null;

        if (windowSize is { } w)
        {
            var rw = GcSkewCalculator.PredictReplicationOrigin(dna, w);
            return new PredictReplicationOriginResult(
                rw.PredictedOrigin, rw.PredictedTerminus, rw.OriginSkew, rw.TerminusSkew, rw.IsSignificant)
            {
                SkewIndex = skewIndex,
            };
        }

        var r = GcSkewCalculator.PredictReplicationOrigin(dna, circular);
        return new PredictReplicationOriginResult(
            r.PredictedOrigin, r.PredictedTerminus, r.OriginSkew, r.TerminusSkew, r.IsSignificant)
        {
            OriginPositions = GcSkewCalculator.FindMinimumSkewPositions(dna, circular).ToArray(),
            TerminusPositions = GcSkewCalculator.FindMaximumSkewPositions(dna, circular).ToArray(),
            SkewIndex = skewIndex,
        };
    }

    [McpServerTool(Name = "analyze_gc_content", Title = "GC — Comprehensive Analysis", ReadOnly = true)]
    [Description("Comprehensive GC report: overall GC content, GC/AT skew, content/skew variances, and windowed GC profiles. GC content is a percentage [0,100] by default, or a fraction [0,1] with fraction=true. Optional ambiguity (remove|ignore|weighted) applies Biopython gc_fraction IUPAC handling to the GC content and accepts IUPAC DNA input.")]
    public static AnalyzeGcContentResult AnalyzeGcContent(
        [Description("DNA sequence (A/C/G/T; IUPAC codes allowed when ambiguity is set).")] string sequence,
        [Description("Window size (default 1000).")] int windowSize = 1000,
        [Description("Step size (default 100).")] int stepSize = 100,
        [Description("Report overall and windowed GC content (and its variance) as a fraction in [0,1] (Biopython gc_fraction) instead of a percentage. Default false.")] bool fraction = false,
        [Description("Optional Biopython gc_fraction ambiguous mode for the overall and windowed GC content (case-insensitive): remove (Biopython default: S counts as GC, S/W in the denominator, other codes dropped; GGSW -> 0.75), ignore (denominator = length), weighted (codes add their mean GC, N = 0.5). Input may then contain IUPAC codes ACGTRYSWKMBDHVN. Skews are unchanged (G/C and A/T only). Omit for the default strict-DNA counting.")] string? ambiguity = null)
    {
        GcAnalysisResult r;
        if (ambiguity is null)
        {
            var dna = RequireDna(sequence, nameof(sequence));
            r = GcSkewCalculator.AnalyzeGcContent(dna, windowSize, stepSize, fraction);
        }
        else
        {
            var mode = ParseGcAmbiguityMode(ambiguity);
            if (string.IsNullOrEmpty(sequence))
                throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
            int bad = sequence.AsSpan().IndexOfInvalidIupacDna();
            if (bad >= 0)
                throw new ArgumentException(
                    $"Invalid IUPAC DNA symbol '{sequence[bad]}' at position {bad}", nameof(sequence));
            r = GcSkewCalculator.AnalyzeGcContent(sequence, windowSize, stepSize, fraction, mode);
        }

        var skewPoints = r.WindowedGcSkew
            .Select(p => new GcSkewPointItem(p.Position, p.GcSkew, p.WindowStart, p.WindowEnd))
            .ToArray();
        var contentPoints = r.WindowedGcContent
            .Select(p => new GcContentPointItem(p.Position, p.GcContent, p.WindowStart, p.WindowEnd))
            .ToArray();
        return new AnalyzeGcContentResult(
            r.OverallGcContent, r.OverallGcSkew, r.OverallAtSkew,
            r.GcContentVariance, r.GcSkewVariance,
            skewPoints, contentPoints, r.SequenceLength);
    }

    // Exact (case-insensitive) GcAmbiguityMode name (numeric strings and comma lists rejected);
    // the documented error lists the modes in lower case (analyze_gc_content / gc_content_profile).
    private static SequenceExtensions.GcAmbiguityMode ParseGcAmbiguityMode(string ambiguity, string paramName = "ambiguity") =>
        ParseExactEnumName<SequenceExtensions.GcAmbiguityMode>(ambiguity, paramName, "ambiguity mode", "remove, ignore, weighted");

    #endregion

    #region RnaSecondaryStructure

    private static char RequireChar(string s, string param)
    {
        if (string.IsNullOrEmpty(s) || s.Length != 1)
            throw new ArgumentException("Expected a single character (length-1 string).", param);
        return s[0];
    }

    private static void RequireSequence(string? sequence, string param)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", param);
    }

    private static BasePairItem ToItem(RnaSecondaryStructure.BasePair bp) =>
        new(bp.Position1, bp.Position2, bp.Base1, bp.Base2, bp.Type.ToString());

    // A JSON array may carry null elements; reject them as an argument error rather than a NullReferenceException.
    private static void RequirePairElement(object? pair)
    {
        if (pair is null)
            throw new ArgumentException("Base pairs cannot contain a null element");
    }

    private static RnaSecondaryStructure.BasePair FromItem(BasePairItem b)
    {
        RequirePairElement(b);
        var t = b.Type switch
        {
            "WatsonCrick" => RnaSecondaryStructure.BasePairType.WatsonCrick,
            "Wobble" => RnaSecondaryStructure.BasePairType.Wobble,
            "NonCanonical" => RnaSecondaryStructure.BasePairType.NonCanonical,
            _ => throw new ArgumentException($"Unknown base pair type: {b.Type}", nameof(b))
        };
        return new RnaSecondaryStructure.BasePair(b.Position1, b.Position2, b.Base1, b.Base2, t);
    }

    private static StemItem ToItem(RnaSecondaryStructure.Stem s) =>
        new(s.Start5Prime, s.End5Prime, s.Start3Prime, s.End3Prime, s.Length,
            s.BasePairs.Select(ToItem).ToArray(), s.FreeEnergy);

    private static LoopItem ToItem(RnaSecondaryStructure.Loop l) =>
        new(l.Type.ToString(), l.Start, l.End, l.Size, l.Sequence);

    private static StemLoopItem ToItem(RnaSecondaryStructure.StemLoop sl) =>
        new(sl.Start, sl.End, ToItem(sl.Stem), ToItem(sl.Loop), sl.TotalFreeEnergy, sl.DotBracketNotation);

    private static PseudoknotItem ToItem(RnaSecondaryStructure.Pseudoknot p) =>
        new(p.Start1, p.End1, p.Start2, p.End2, p.CrossingPairs.Select(ToItem).ToArray());

    [McpServerTool(Name = "can_pair", Title = "RNA — Can Pair", ReadOnly = true)]
    [Description("Whether two RNA bases form a Watson-Crick (A-U, G-C) or wobble (G-U) pair. Case-insensitive; DNA T is read as U (A-T and G-T pair); any other character never pairs.")]
    public static CanPairResult CanPair(
        [Description("First RNA base (length-1 string).")] string base1,
        [Description("Second RNA base (length-1 string).")] string base2)
    {
        return new CanPairResult(RnaSecondaryStructure.CanPair(RequireChar(base1, nameof(base1)), RequireChar(base2, nameof(base2))));
    }

    [McpServerTool(Name = "base_pair_type", Title = "RNA — Base-Pair Type", ReadOnly = true)]
    [Description("Classification of an RNA base-pair candidate: WatsonCrick, Wobble, or null if bases cannot pair.")]
    public static BasePairTypeResult BasePairType(
        [Description("First RNA base (length-1 string).")] string base1,
        [Description("Second RNA base (length-1 string).")] string base2)
    {
        var t = RnaSecondaryStructure.GetBasePairType(RequireChar(base1, nameof(base1)), RequireChar(base2, nameof(base2)));
        return new BasePairTypeResult(t?.ToString());
    }

    [McpServerTool(Name = "rna_complement_base", Title = "RNA — Complement Base", ReadOnly = true)]
    [Description("Returns the RNA complement of a single base, as Biopython complement_rna: A→U, U→A, G↔C, DNA T→A; IUPAC ambiguity codes are complemented (R↔Y, K↔M, B↔V, D↔H; S, W, N unchanged). Case-insensitive, upper-case output for recognized codes; other characters pass through.")]
    public static RnaComplementBaseResult RnaComplementBase(
        [Description("RNA base (length-1 string).")] string @base)
    {
        return new RnaComplementBaseResult(RnaSecondaryStructure.GetComplement(RequireChar(@base, nameof(@base))));
    }

    [McpServerTool(Name = "find_stem_loops", Title = "RNA — Find Stem-Loops", ReadOnly = true)]
    [Description("Enumerates hairpin stem-loop candidates (one per hairpin loop) with stem, loop, and Turner 2004 free energy of the isolated stem-loop (ViennaRNA eval_structure counterpart). DNA T is read as U; non-ACGU symbols never pair.")]
    public static FindStemLoopsResult FindStemLoops(
        [Description("RNA sequence.")] string rnaSequence,
        [Description("Minimum stem length (default 3).")] int minStemLength = 3,
        [Description("Minimum loop size (default 3).")] int minLoopSize = 3,
        [Description("Maximum loop size (default 10).")] int maxLoopSize = 10,
        [Description("Allow G-U wobble pairs in the stem (default true).")] bool allowWobble = true,
        [Description("0 (default) = perfect stems only; > 0 = the stem is the minimum-free-energy unbranched chain and may contain bulges/internal loops of up to this many unpaired nucleotides.")] int maxInternalLoopSize = 0,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        var items = RnaSecondaryStructure
            .FindStemLoops(rnaSequence, minStemLength, minLoopSize, maxLoopSize, allowWobble, maxInternalLoopSize, temperature)
            .Select(ToItem)
            .ToArray();
        return new FindStemLoopsResult(items);
    }

    [McpServerTool(Name = "stem_energy", Title = "RNA — Stem Energy", ReadOnly = true)]
    [Description("Free energy of an RNA stem (Turner 2004 nearest-neighbor stacking + AU/GU terminal penalties).")]
    public static StemEnergyResult StemEnergy(
        [Description("RNA sequence containing the stem.")] string sequence,
        [Description("Base pairs forming the stem (5' → 3' order).")] BasePairItem[] basePairs,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        RequireItems(basePairs);
        RequireSequence(sequence, nameof(sequence));
        if (basePairs is null)
            throw new ArgumentException("Base pairs cannot be null", nameof(basePairs));

        var bps = basePairs.Select(FromItem).ToArray();
        return new StemEnergyResult(RnaSecondaryStructure.CalculateStemEnergy(sequence, bps, temperature));
    }

    [McpServerTool(Name = "terminal_mismatch_energy", Title = "RNA — Terminal Mismatch Energy", ReadOnly = true)]
    [Description("Closing-pair × first-mismatch terminal stacking energy (Turner 2004, exterior/multibranch helix ends; unknown mismatch base = max over A/C/G/U as in ViennaRNA).")]
    public static TerminalMismatchEnergyResult TerminalMismatchEnergy(
        [Description("Closing pair 5' base (length-1 string).")] string closingBase5,
        [Description("Closing pair 3' base (length-1 string).")] string closingBase3,
        [Description("5' mismatch base (length-1 string).")] string mismatch5,
        [Description("3' mismatch base (length-1 string).")] string mismatch3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        return new TerminalMismatchEnergyResult(RnaSecondaryStructure.GetTerminalMismatchEnergy(
            RequireChar(closingBase5, nameof(closingBase5)),
            RequireChar(closingBase3, nameof(closingBase3)),
            RequireChar(mismatch5, nameof(mismatch5)),
            RequireChar(mismatch3, nameof(mismatch3)),
            temperature));
    }

    [McpServerTool(Name = "dangling_end_energy", Title = "RNA — Dangling-End Energy", ReadOnly = true)]
    [Description("5' or 3' dangling-end stacking energy for an RNA helix end (Turner 2004; 3' dangle sits 3' of closingBase5, 5' dangle 5' of closingBase3; unknown base = max over A/C/G/U as in ViennaRNA).")]
    public static DanglingEndEnergyResult DanglingEndEnergy(
        [Description("Closing pair 5' base (length-1 string).")] string closingBase5,
        [Description("Closing pair 3' base (length-1 string).")] string closingBase3,
        [Description("Dangling base (length-1 string).")] string danglingBase,
        [Description("True for 3' dangle, false for 5' dangle.")] bool is3Prime,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        return new DanglingEndEnergyResult(RnaSecondaryStructure.GetDanglingEndEnergy(
            RequireChar(closingBase5, nameof(closingBase5)),
            RequireChar(closingBase3, nameof(closingBase3)),
            RequireChar(danglingBase, nameof(danglingBase)),
            is3Prime,
            temperature));
    }

    [McpServerTool(Name = "hairpin_loop_energy", Title = "RNA — Hairpin Loop Energy", ReadOnly = true)]
    [Description("Free energy of an RNA hairpin loop (Turner 2004 with special tri/tetra/hexaloops, terminal mismatch, all-C and special-GU adjustments).")]
    public static HairpinLoopEnergyResult HairpinLoopEnergy(
        [Description("Loop sequence (residues between the closing pair).")] string loopSequence,
        [Description("Closing pair 5' base (length-1 string).")] string closingBase5,
        [Description("Closing pair 3' base (length-1 string).")] string closingBase3,
        [Description("Apply special G-U closure bonus (default false).")] bool specialGUClosure = false,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        return new HairpinLoopEnergyResult(RnaSecondaryStructure.CalculateHairpinLoopEnergy(
            loopSequence ?? string.Empty,
            RequireChar(closingBase5, nameof(closingBase5)),
            RequireChar(closingBase3, nameof(closingBase3)),
            specialGUClosure,
            temperature));
    }

    [McpServerTool(Name = "internal_loop_energy", Title = "RNA — Internal Loop Energy", ReadOnly = true)]
    [Description("Free energy of a generic RNA internal loop (Turner 2004; uses 1×1 lookup table when n1=n2=1).")]
    public static InternalLoopEnergyResult InternalLoopEnergy(
        [Description("Unpaired bases on the 5' side.")] int n1,
        [Description("Unpaired bases on the 3' side.")] int n2,
        [Description("Outer closing pair 5' base.")] string closingBase5_1,
        [Description("Outer closing pair 3' base.")] string closingBase3_1,
        [Description("Inner closing pair 5' base.")] string closingBase5_2,
        [Description("Inner closing pair 3' base.")] string closingBase3_2,
        [Description("First unpaired base adjacent to outer closing pair.")] string mismatch5_1,
        [Description("Last unpaired base adjacent to outer closing pair.")] string mismatch3_1,
        [Description("First unpaired base adjacent to inner closing pair.")] string mismatch5_2,
        [Description("Last unpaired base adjacent to inner closing pair.")] string mismatch3_2,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        return new InternalLoopEnergyResult(RnaSecondaryStructure.CalculateInternalLoopEnergy(
            n1, n2,
            RequireChar(closingBase5_1, nameof(closingBase5_1)),
            RequireChar(closingBase3_1, nameof(closingBase3_1)),
            RequireChar(closingBase5_2, nameof(closingBase5_2)),
            RequireChar(closingBase3_2, nameof(closingBase3_2)),
            RequireChar(mismatch5_1, nameof(mismatch5_1)),
            RequireChar(mismatch3_1, nameof(mismatch3_1)),
            RequireChar(mismatch5_2, nameof(mismatch5_2)),
            RequireChar(mismatch3_2, nameof(mismatch3_2)),
            temperature));
    }

    [McpServerTool(Name = "bulge_loop_energy", Title = "RNA — Bulge Loop Energy", ReadOnly = true)]
    [Description("Free energy of an RNA bulge loop (Turner 2004 / NNDB: initiation, n=1 stacking, special-C bonus, degeneracy entropy from numStates; n>1 AU/GU closure penalties).")]
    public static BulgeLoopEnergyResult BulgeLoopEnergy(
        [Description("Number of unpaired bases in the bulge (>= 1).")] int bulgeSize,
        [Description("Bulged base (length-1 string).")] string bulgedBase,
        [Description("5' base of the pair on the 5' side.")] string pair5_base1,
        [Description("3' base of the pair on the 5' side.")] string pair5_base2,
        [Description("5' base of the pair on the 3' side.")] string pair3_base1,
        [Description("3' base of the pair on the 3' side.")] string pair3_base2,
        [Description("Number of equivalent states for degeneracy entropy (default 1).")] int numStates = 1,
        [Description("Strand of the bulge: true = between pair5_base1 and pair3_base1 (5' strand), false = between pair3_base2 and pair5_base2 (3' strand). Needed for the NNDB special-C rule (bulged C adjacent to a paired C on its strand); omitted = the bonus applies only if it holds on both strands.")] bool? bulgeOn5PrimeStrand = null,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        return new BulgeLoopEnergyResult(RnaSecondaryStructure.CalculateBulgeLoopEnergy(
            bulgeSize,
            RequireChar(bulgedBase, nameof(bulgedBase)),
            RequireChar(pair5_base1, nameof(pair5_base1)),
            RequireChar(pair5_base2, nameof(pair5_base2)),
            RequireChar(pair3_base1, nameof(pair3_base1)),
            RequireChar(pair3_base2, nameof(pair3_base2)),
            numStates,
            bulgeOn5PrimeStrand,
            temperature));
    }

    [McpServerTool(Name = "multibranch_loop_energy", Title = "RNA — Multibranch Loop Energy", ReadOnly = true)]
    [Description("Free energy of an RNA multibranch loop. Without unpairedBetweenHelices: the linear Turner 2004 dynamic-programming model used by the MFE/partition-function engines, 9.3 + 0*unpaired - 0.9*helices (+ stackingEnergy). With unpairedBetweenHelices: the NNDB Turner 2004 efn2 model, 9.25 + 0.91*min(2, average asymmetry) - 0.63*helices + 3.14 strain (3-way, < 2 unpaired) (+ stackingEnergy).")]
    public static MultibranchLoopEnergyResult MultibranchLoopEnergy(
        [Description("Number of helices in the loop, the closing helix included (>= 3).")] int numHelices,
        [Description("Total unpaired nucleotides in the loop.")] int numUnpaired,
        [Description("Strain flag of the NNDB efn2 model; only valid with unpairedBetweenHelices, where it must match the derived strain (3-way loop with < 2 unpaired). Default false.")] bool hasStrain = false,
        [Description("Pre-computed optimal stacking/dangling end energy (default 0).")] double stackingEnergy = 0.0,
        [Description("Optional NNDB efn2 input: unpaired nucleotides between consecutive helices, read 5'->3' around the loop starting after the closing pair (length = numHelices, sum = numUnpaired).")] int[]? unpairedBetweenHelices = null,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); a, b, c rescaled with their enthalpies; the NNDB efn2 model (unpairedBetweenHelices) rescales its 9.25 / 0.91 / -0.63 / 3.14 terms with the NNDB enthalpies 38.9 / 12.9 / -11.9 / 27.1 kcal/mol.")] double temperature = 310.15)
    {
        if (unpairedBetweenHelices is null)
            return new MultibranchLoopEnergyResult(RnaSecondaryStructure.CalculateMultibranchLoopEnergy(
                numHelices, numUnpaired, hasStrain, stackingEnergy, temperature));

        if (unpairedBetweenHelices.Length != numHelices)
            throw new ArgumentException("unpairedBetweenHelices must have one entry per helix (numHelices).", nameof(unpairedBetweenHelices));
        if (unpairedBetweenHelices.Sum() != numUnpaired)
            throw new ArgumentException("unpairedBetweenHelices must sum to numUnpaired.", nameof(unpairedBetweenHelices));
        if (hasStrain != (numHelices == 3 && numUnpaired < 2))
            throw new ArgumentException("hasStrain must equal the NNDB strain condition (3-way loop with fewer than 2 unpaired nucleotides).", nameof(hasStrain));
        return new MultibranchLoopEnergyResult(RnaSecondaryStructure.CalculateMultibranchLoopEnergy(
            unpairedBetweenHelices, stackingEnergy, temperature));
    }

    [McpServerTool(Name = "flush_coaxial_stacking", Title = "RNA — Flush Coaxial Stacking", ReadOnly = true)]
    [Description("Flush coaxial stacking energy of two RNA helices with no intervening unpaired bases (NNDB Turner 2004: the helical WC/GU stack of pair (base5_1,base3_1) followed by pair (base5_2,base3_2)).")]
    public static FlushCoaxialStackingResult FlushCoaxialStacking(
        [Description("5' base of first helix end.")] string base5_1,
        [Description("3' base of first helix end.")] string base3_1,
        [Description("5' base of second helix end.")] string base5_2,
        [Description("3' base of second helix end.")] string base3_2,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); the helical stack is rescaled with its enthalpy.")] double temperature = 310.15)
    {
        return new FlushCoaxialStackingResult(RnaSecondaryStructure.CalculateFlushCoaxialStacking(
            RequireChar(base5_1, nameof(base5_1)),
            RequireChar(base3_1, nameof(base3_1)),
            RequireChar(base5_2, nameof(base5_2)),
            RequireChar(base3_2, nameof(base3_2)),
            temperature));
    }

    [McpServerTool(Name = "mismatch_coaxial_stacking", Title = "RNA — Mismatch Coaxial Stacking", ReadOnly = true)]
    [Description("Mismatch-mediated coaxial stacking energy (NNDB Turner 2004): terminal mismatch - 2.1, plus -0.4 / -0.2 when the mismatch could form a Watson-Crick / G-U pair.")]
    public static MismatchCoaxialStackingResult MismatchCoaxialStacking(
        [Description("Closing pair 5' base.")] string closingBase5,
        [Description("Closing pair 3' base.")] string closingBase3,
        [Description("5' mismatch base.")] string mismatch5,
        [Description("3' mismatch base.")] string mismatch3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); terminal mismatch (NNDB dH), the -2.1 stack (dH -8.46 kcal/mol) rescaled, the -0.4 / -0.2 bonuses (dH = dG) fixed.")] double temperature = 310.15)
    {
        return new MismatchCoaxialStackingResult(RnaSecondaryStructure.CalculateMismatchCoaxialStacking(
            RequireChar(closingBase5, nameof(closingBase5)),
            RequireChar(closingBase3, nameof(closingBase3)),
            RequireChar(mismatch5, nameof(mismatch5)),
            RequireChar(mismatch3, nameof(mismatch3)),
            temperature));
    }

    private static RnaEnergyParameters ParseEnergyModel(string model) => model?.ToLowerInvariant() switch
    {
        "turner2004" => RnaEnergyParameters.Turner2004,
        "turner1999" => RnaEnergyParameters.Turner1999,
        _ => throw new ArgumentException($"Unknown energy model '{model}'; expected turner2004 or turner1999.", nameof(model)),
    };

    [McpServerTool(Name = "minimum_free_energy", Title = "RNA — Minimum Free Energy (Zuker)", ReadOnly = true)]
    [Description("Zuker-style minimum free energy (Turner 2004 by default, see model; O(n³)). Returns kcal/mol.")]
    public static MinimumFreeEnergyResult MinimumFreeEnergy(
        [Description("RNA sequence.")] string rnaSequence,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C). Every parameter of the selected set is rescaled with its enthalpy, dG(T) = dH - (dH - dG37)*T/310.15 (ViennaRNA md.temperature).")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        return new MinimumFreeEnergyResult(RnaSecondaryStructure.CalculateMinimumFreeEnergy(rnaSequence, ParseEnergyModel(model), minLoopSize, temperature));
    }

    [McpServerTool(Name = "rna_structure_energy", Title = "RNA — Structure Free Energy (eval)", ReadOnly = true)]
    [Description("Nearest-neighbour free energy (kcal/mol, Turner 2004 by default, see model) of a given pseudoknot-free dot-bracket structure, loop by loop with the same model as minimum_free_energy (ViennaRNA RNAeval -d2 counterpart).")]
    public static RnaStructureEnergyResult RnaStructureEnergy(
        [Description("RNA sequence (T read as U, case-insensitive).")] string rnaSequence,
        [Description("Dot-bracket structure of the same length using only '(', ')' and '.'.")] string dotBracket,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); parameters of the selected set rescaled with their enthalpies.")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));
        if (dotBracket is null)
            throw new ArgumentException("Structure cannot be null", nameof(dotBracket));

        return new RnaStructureEnergyResult(RnaSecondaryStructure.CalculateFreeEnergy(rnaSequence, dotBracket, ParseEnergyModel(model), temperature));
    }

    [McpServerTool(Name = "rna_mfe_structure", Title = "RNA — MFE Secondary Structure (fold)", ReadOnly = true)]
    [Description("Minimum-free-energy secondary structure (Zuker DP traceback, Turner 2004 by default (see model), dangles d2; ViennaRNA RNAfold counterpart): dot-bracket, base pairs and MFE (kcal/mol, equals minimum_free_energy). T read as U, case-insensitive.")]
    public static RnaMfeStructureResult RnaMfeStructure(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); parameters of the selected set rescaled with their enthalpies.")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        var s = RnaSecondaryStructure.PredictStructureMfe(rnaSequence, ParseEnergyModel(model), minLoopSize, temperature);
        return new RnaMfeStructureResult(s.Sequence, s.DotBracket, s.BasePairs.Select(ToItem).ToArray(), s.MinimumFreeEnergy);
    }

    [McpServerTool(Name = "rna_pseudoknot_structure", Title = "RNA — Pseudoknot Structure (pknotsRG class)", ReadOnly = true)]
    [Description("MFE structure that may contain canonical H-type pseudoknots (Reeder & Giegerich 2004 pknotsRG class csr-PK as implemented by pknotsRG-mfe: knot helices of minimum energy, optionally with one 1-nt bulge (relaxedHelices, default true), pseudoknot initiation 9.0, 0.3 per unpaired knot-loop nt, 6.0 for a knot used as a multiloop/knot-loop component) over the Turner 2004 d2 model. allowNestedKnots=false: at most one knot in the exterior loop; true: the full recursive grammar (several knots, knots in multiloops and in knot loops). Exact optimum of that space, never above the pseudoknot-free MFE; crossing helices use bracket families () [] {} ... T read as U, case-insensitive. O(n^4) time.")]
    public static RnaPseudoknotStructureResult RnaPseudoknotStructure(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("true (default): full recursive grammar; false: at most one knot in the exterior loop.")] bool allowNestedKnots = true,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("true (default, as pknotsRG-mfe): knot helices may contain one unpaired nucleotide (1-nt bulge, 'relaxed csr-PK'); false: strict bulge-free helices.")] bool relaxedHelices = true)
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        var s = allowNestedKnots
            ? RnaSecondaryStructure.PredictStructurePseudoknotRecursive(rnaSequence, minLoopSize, temperature, relaxedHelices)
            : RnaSecondaryStructure.PredictStructurePseudoknot(rnaSequence, minLoopSize, temperature, relaxedHelices);
        return new RnaPseudoknotStructureResult(
            s.Sequence, s.DotBracket,
            s.BasePairs.Select(p => ToItem(new RnaSecondaryStructure.BasePair(p.Position1, p.Position2,
                s.Sequence[p.Position1], s.Sequence[p.Position2],
                RnaSecondaryStructure.GetBasePairType(s.Sequence[p.Position1], s.Sequence[p.Position2])
                    ?? RnaSecondaryStructure.BasePairType.NonCanonical))).ToArray(),
            s.FreeEnergy, s.HasPseudoknot);
    }

    [McpServerTool(Name = "rna_partition_function", Title = "RNA — Partition Function (McCaskill)", ReadOnly = true)]
    [Description("McCaskill equilibrium partition function (Turner 2004 by default, see model; ViennaRNA RNAfold -p, dangles d2): Z, ensemble free energy -RT ln Z, base-pair probabilities (pairs with probability >= minProbability), per-base unpaired probabilities, MFE structure and its Boltzmann probability, ensemble diversity (mean base-pair distance) and centroid structure. Temperature rescales every Turner parameter with its enthalpy; matrices are scaled per nucleotide (pf_scale) so long sequences do not overflow. T read as U, case-insensitive; N/IUPAC never pair.")]
    public static RnaPartitionFunctionResult RnaPartitionFunction(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("Report only base pairs with probability >= this value (default 0.001; 0 lists every pair with P > 0).")] double minProbability = 0.001,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));
        if (!(minProbability >= 0 && minProbability <= 1))
            throw new ArgumentOutOfRangeException(nameof(minProbability), "minProbability must be in [0,1].");

        var r = RnaSecondaryStructure.CalculatePartitionFunction(rnaSequence, ParseEnergyModel(model), minLoopSize, temperature);
        var pairs = r.BasePairProbabilities
            .Where(kv => kv.Value >= minProbability)
            .OrderBy(kv => kv.Key.I).ThenBy(kv => kv.Key.J)
            .Select(kv => new PairProbabilityItem(kv.Key.I, kv.Key.J, kv.Value))
            .ToArray();
        return new RnaPartitionFunctionResult(
            double.IsFinite(r.PartitionFunction) ? r.PartitionFunction : null,
            r.LogPartitionFunction,
            r.EnsembleFreeEnergy,
            pairs,
            r.UnpairedProbabilities.ToArray(),
            r.MfeStructure,
            r.MfeFreeEnergy,
            r.MfeProbability,
            r.EnsembleDiversity,
            r.CentroidStructure,
            r.Temperature);
    }

    [McpServerTool(Name = "rna_region_accessibility", Title = "RNA — Region Accessibility (Unpaired Probability)", ReadOnly = true)]
    [Description("Probability that a contiguous region of RNA is entirely unpaired in the equilibrium ensemble (McCaskill partition function, Turner 2004 by default, see model): Z_open / Z, where Z_open sums the structures in which no base of the region pairs. Equals ViennaRNA RNAplfold -u for window and span >= sequence length (whole-sequence ensemble); for the sliding-window local average (W, L < n) use rna_windowed_accessibility. Also returns the opening energy -RT ln P (kcal/mol, Kertesz 2007). The joint probability is not the product of per-base unpaired probabilities. windowEnd is the 0-based inclusive last position, windowLength the number of nucleotides (the region [windowEnd-windowLength+1, windowEnd] must lie in the sequence). T read as U, case-insensitive; N/IUPAC never pair.")]
    public static RnaRegionAccessibilityResult RnaRegionAccessibility(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("0-based inclusive index of the last nucleotide of the region.")] int windowEnd,
        [Description("Region length in nucleotides (>= 1; TargetScan uses 14).")] int windowLength,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        var parameters = ParseEnergyModel(model);
        double p = RnaSecondaryStructure.CalculateRegionUnpairedProbability(rnaSequence, parameters, windowEnd, windowLength, minLoopSize, temperature);
        double g = RnaSecondaryStructure.CalculateRegionOpeningEnergy(rnaSequence, parameters, windowEnd, windowLength, minLoopSize, temperature);
        return new RnaRegionAccessibilityResult(
            windowEnd - windowLength + 1, windowEnd, windowLength, p,
            double.IsFinite(g) ? g : null, temperature);
    }

    [McpServerTool(Name = "rna_windowed_accessibility", Title = "RNA — Windowed Accessibility (RNAplfold)", ReadOnly = true)]
    [Description("RNAplfold local partition function (Bernhart et al. 2006; ViennaRNA RNAplfold -W -L -u, RNA.pfl_fold_up / pfl_fold), Turner 2004 by default (see model): for every position y and every u = 1..maxUnpairedLength the probability that the u-nucleotide region ending at y (0-based inclusive) is entirely unpaired, averaged over all windows of size W that contain it, with pairs spanning at most L nucleotides (the _lunp table; TargetScan uses W = 80, L = 40, u = 14 and reads u = 14). Also returns the window-averaged base-pair probabilities >= pairProbabilityCutoff (the _dp table). Not a mean over independent window folds. W larger than the sequence is set to its length, L larger than W to W; W = L = n equals rna_region_accessibility. Entries with u > y + 1 do not fit and are null. T read as U, case-insensitive; N/IUPAC never pair.")]
    public static RnaWindowedAccessibilityResult RnaWindowedAccessibility(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("Window size W >= 2 (RNAplfold -W; TargetScan 80).")] int windowSize = 80,
        [Description("Maximum base-pair span L >= 2 (RNAplfold -L; TargetScan 40); values above W are set to W.")] int maxBasePairSpan = 40,
        [Description("Largest region length u (RNAplfold -u; 1 <= u <= W; TargetScan 14 within 20).")] int maxUnpairedLength = 14,
        [Description("Report only window-averaged base pairs with probability >= this value (default 0.01 like RNAplfold -c; 1 or more lists none at P < 1; 0 lists every pair with P > 0).")] double pairProbabilityCutoff = 0.01,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));
        if (maxUnpairedLength < 1)
            throw new ArgumentOutOfRangeException(nameof(maxUnpairedLength), "maxUnpairedLength must be at least 1.");
        if (!(pairProbabilityCutoff >= 0))
            throw new ArgumentOutOfRangeException(nameof(pairProbabilityCutoff), "pairProbabilityCutoff must be >= 0.");

        var r = RnaSecondaryStructure.CalculateWindowedPartition(
            rnaSequence, ParseEnergyModel(model), windowSize, maxBasePairSpan, maxUnpairedLength, minLoopSize, temperature);
        var pairs = r.BasePairProbabilities
            .Where(kv => kv.Value >= pairProbabilityCutoff)
            .OrderBy(kv => kv.Key.I).ThenBy(kv => kv.Key.J)
            .Select(kv => new PairProbabilityItem(kv.Key.I, kv.Key.J, kv.Value))
            .ToArray();
        return new RnaWindowedAccessibilityResult(
            r.WindowSize, r.MaxBasePairSpan, r.MaxUnpairedLength, r.Temperature,
            r.UnpairedProbabilities.Select(row => row.Select(v => double.IsNaN(v) ? (double?)null : v).ToArray()).ToArray(),
            pairs);
    }

    [McpServerTool(Name = "predict_rna_structure", Title = "RNA — Predict Secondary Structure", ReadOnly = true)]
    [Description("Stem-loop assembly: the lowest-free-energy set of non-overlapping hairpin stem-loops (perfect stems ≥ minStemLength, loops minLoopSize..maxLoopSize) — dot-bracket, base pairs, stem-loops and the structure's free energy (kcal/mol). No multiloops or interior loops: for the true MFE fold use rna_mfe_structure.")]
    public static PredictRnaStructureResult PredictRnaStructure(
        [Description("RNA sequence.")] string rnaSequence,
        [Description("Minimum stem length (default 3).")] int minStemLength = 3,
        [Description("Minimum loop size (default 3).")] int minLoopSize = 3,
        [Description("Maximum loop size (default 10).")] int maxLoopSize = 10,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C); Turner 2004 parameters rescaled with their enthalpies.")] double temperature = 310.15)
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));

        var s = RnaSecondaryStructure.PredictStructure(rnaSequence, minStemLength, minLoopSize, maxLoopSize, temperature);
        return new PredictRnaStructureResult(
            s.Sequence,
            s.DotBracket,
            s.BasePairs.Select(ToItem).ToArray(),
            s.StemLoops.Select(ToItem).ToArray(),
            s.Pseudoknots.Select(ToItem).ToArray(),
            s.MinimumFreeEnergy);
    }

    [McpServerTool(Name = "detect_pseudoknots", Title = "RNA — Detect Pseudoknots", ReadOnly = true)]
    [Description("Identifies pseudoknots as crossing base pairs: i < i' < j < j' for pairs (i,j) and (i',j').")]
    public static DetectPseudoknotsResult DetectPseudoknots(
        [Description("Base pairs to inspect for crossings.")] BasePairItem[] basePairs)
    {
        RequireItems(basePairs);
        var bps = (basePairs ?? Array.Empty<BasePairItem>()).Select(FromItem).ToArray();
        var items = RnaSecondaryStructure.DetectPseudoknots(bps).Select(ToItem).ToArray();
        return new DetectPseudoknotsResult(items);
    }

    [McpServerTool(Name = "pseudoknot_orders", Title = "RNA — Pseudoknot Orders / Dot-Bracket-Letter", ReadOnly = true)]
    [Description("Pseudoknot order of every base pair (0 = nested layer; biotite/Smit et al. 2008 iterated maximum nested subset, Antczak et al. 2018 orders) with the dot-bracket-letter string by order (() [] {} <> Aa …) and the ViennaRNA vrna_db_from_ptable rendering. minimumLayers is the exact minimum number of nested layers (chromatic number of the crossing graph; the order count is only an upper bound) with a layer per pair in minimumLayerAssignment; exponential worst case (NP-complete for k >= 4). Rejects self-pairs, out-of-range positions and a position used by two pairs.")]
    public static PseudoknotOrdersResult PseudoknotOrders(
        [Description("Base pairs (0-based positions, either orientation).")] BasePairItem[] basePairs,
        [Description("Structure length (number of positions); every position must be < length.")] int length)
    {
        RequireItems(basePairs);
        var bps = (basePairs ?? Array.Empty<BasePairItem>()).Select(FromItem).ToArray();
        // Rendered first: it validates every position against length, so an error names [0, length).
        var viennaRna = RnaSecondaryStructure.ToDotBracket(length, bps.Select(b => (b.Position1, b.Position2)));
        var orders = RnaSecondaryStructure.AssignPseudoknotOrders(bps).ToArray();
        return new PseudoknotOrdersResult(
            orders,
            RnaSecondaryStructure.ToDotBracketByPseudoknotOrder(length, bps),
            viennaRna,
            RnaSecondaryStructure.MinimumPseudoknotLayers(bps),
            RnaSecondaryStructure.AssignMinimumPseudoknotLayers(bps).ToArray());
    }

    [McpServerTool(Name = "parse_dot_bracket", Title = "RNA — Parse Dot-Bracket", ReadOnly = true)]
    [Description("Parses dot-bracket notation into a list of base-pair coordinates (0-based, opening index first, in closing order). Supports the ()/[]/{}/<> bracket families and the A-Z/a-z letter pairs (Aa ... Zz) as 30 independent pseudoknot systems; every other symbol is unpaired. By default parsing is best-effort: an unmatched closer is ignored and an unclosed opener yields no pair. With strict=true unbalanced input (e.g. '())', '(]', '((') is rejected like ViennaRNA vrna_ptable_from_string, which returns no pair table. Null or empty input is rejected at this MCP layer (the library itself returns an empty pair list for an empty structure).")]
    public static ParseDotBracketResult ParseDotBracket(
        [Description("Dot-bracket secondary-structure string.")] string dotBracket,
        [Description("false (default): best-effort parse that skips unmatched symbols; true: reject unbalanced input (ArgumentException), as vrna_ptable_from_string.")] bool strict = false)
    {
        if (string.IsNullOrEmpty(dotBracket))
            throw new ArgumentException("Dot-bracket string cannot be null or empty", nameof(dotBracket));

        var pairs = (strict
                ? RnaSecondaryStructure.ParseDotBracketStrict(dotBracket)
                : RnaSecondaryStructure.ParseDotBracket(dotBracket))
            .Select(t => new BasePairCoord(t.Position1, t.Position2))
            .ToArray();
        return new ParseDotBracketResult(pairs);
    }

    [McpServerTool(Name = "validate_dot_bracket", Title = "RNA — Validate Dot-Bracket", ReadOnly = true)]
    [Description("Validates a dot-bracket string: every closing symbol must match an earlier unmatched opener of the SAME family, and no opener may be left unclosed. Each bracket family ()/[]/{}/<> and each A-Z/a-z letter pair is balanced independently, so (] is invalid although the counts agree. Null or empty input is rejected at this MCP layer (the library itself accepts an empty structure as valid).")]
    public static ValidateDotBracketResult ValidateDotBracket(
        [Description("Dot-bracket secondary-structure string.")] string dotBracket)
    {
        if (string.IsNullOrEmpty(dotBracket))
            throw new ArgumentException("Dot-bracket string cannot be null or empty", nameof(dotBracket));

        return new ValidateDotBracketResult(RnaSecondaryStructure.ValidateDotBracket(dotBracket));
    }

    [McpServerTool(Name = "rna_to_dot_bracket", Title = "RNA — Base Pairs to Dot-Bracket", ReadOnly = true)]
    [Description("Renders a base-pair set (pseudoknots allowed) as dot-bracket(-letter) notation, the inverse of parse_dot_bracket: families are assigned as ViennaRNA 2.7.2 vrna_db_from_ptable (repeated 5'→3' passes over () [] {} <> Aa … Zz). Pairs are 0-based position tuples in either orientation. Rejects self-pairs, positions outside [0, length), a position used by two pairs and structures needing more than 30 families (ViennaRNA would silently drop the excess pairs).")]
    public static RnaToDotBracketResult RnaToDotBracket(
        [Description("Base pairs as 0-based positions (either orientation).")] BasePairCoord[] basePairs,
        [Description("Structure length (number of positions); every position must be < length.")] int length)
    {
        RequireItems(basePairs);
        var pairs = (basePairs ?? Array.Empty<BasePairCoord>())
            .Select(b => { RequirePairElement(b); return (b.Position1, b.Position2); });
        return new RnaToDotBracketResult(RnaSecondaryStructure.ToDotBracket(length, pairs));
    }

    [McpServerTool(Name = "rna_structure_probability", Title = "RNA — Boltzmann Structure Probability", ReadOnly = true)]
    [Description("Boltzmann probability of one structure in the ensemble: p(S) = exp((G_ensemble - E_S)/RT) with G_ensemble = -RT ln Z (McCaskill 1990; ViennaRNA pr_structure / vrna_pr_energy), RT = 1.98717e-3 * T kcal/mol. Take structureEnergy from rna_structure_energy (or rna_mfe_structure) and ensembleEnergy from rna_partition_function (ensembleFreeEnergy), both at the same temperature.")]
    public static RnaStructureProbabilityResult RnaStructureProbability(
        [Description("Free energy of the structure (kcal/mol).")] double structureEnergy,
        [Description("Ensemble free energy -RT ln Z (kcal/mol).")] double ensembleEnergy,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15)
    {
        double p = RnaSecondaryStructure.CalculateStructureProbability(structureEnergy, ensembleEnergy, temperature);
        if (!double.IsFinite(p)) // JSON has no infinity or NaN
            throw new ArgumentException("The probability exp((ensembleEnergy - structureEnergy)/RT) is not a finite number.");
        return new RnaStructureProbabilityResult(p);
    }

    [McpServerTool(Name = "rna_window_mfe", Title = "RNA — Minimum Free Energy of Every Window", ReadOnly = true)]
    [Description("Minimum free energy (kcal/mol, Turner 2004 by default (see model), dangles d2) of every window of a sequence in one pass: windows (start, length) with start = 0, step, 2*step, ... and minWindow <= length <= maxWindow inside the sequence; each energy equals rna_mfe_structure of that window (ViennaRNA RNAfold of the window). Ordered by start then length. At most maxWindows windows are returned (truncated = true when more exist). T read as U, case-insensitive.")]
    public static RnaWindowMfeResult RnaWindowMfe(
        [Description("RNA sequence (T read as U, case-insensitive; other characters never pair).")] string rnaSequence,
        [Description("Shortest window length (>= 1).")] int minWindow,
        [Description("Longest window length (below minWindow yields no windows).")] int maxWindow,
        [Description("Distance between consecutive window starts (>= 1; default 1).")] int step = 1,
        [Description("Minimum hairpin loop size (default 3; values <3 are clamped).")] int minLoopSize = 3,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("Maximum number of windows returned (>= 1; default 1000).")] int maxWindows = 1000,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));
        ArgumentOutOfRangeException.ThrowIfLessThan(maxWindows, 1);

        var windows = RnaSecondaryStructure
            .CalculateWindowMfe(rnaSequence, ParseEnergyModel(model), minWindow, maxWindow, step, minLoopSize, temperature)
            .Take((int)Math.Min(maxWindows + 1L, int.MaxValue))
            .Select(w => new RnaWindowMfeItem(w.Start, w.Length, w.FreeEnergy))
            .ToArray();
        return new RnaWindowMfeResult(windows.Take(maxWindows).ToArray(), windows.Length > maxWindows);
    }

    [McpServerTool(Name = "rna_loop_energy", Title = "RNA — Loop Free Energy by Positions", ReadOnly = true)]
    [Description("Free energy (kcal/mol, Turner 2004 by default (see model)) of the single degree-2 loop closed by the base pair (i, j): the hairpin loop when p = q = -1, otherwise the stack, bulge or interior loop between (i, j) and the inner pair (p, q) with i < p < q < j (0-based). Same term as the MFE evaluator (ViennaRNA eval_hp_loop / eval_int_loop), including the closing pair's terminal AU/GU penalty for a hairpin; a hairpin of fewer than 3 nucleotides returns the sentinel 100. Both pairs must be canonical (A-U, G-C, G-U). T read as U, case-insensitive.")]
    public static RnaLoopEnergyResult RnaLoopEnergy(
        [Description("RNA sequence (the loop and its neighbouring bases are read from it).")] string rnaSequence,
        [Description("0-based 5' position of the closing pair.")] int i,
        [Description("0-based 3' position of the closing pair (> i).")] int j,
        [Description("0-based 5' position of the inner pair, or -1 (with q = -1) for a hairpin loop.")] int p = -1,
        [Description("0-based 3' position of the inner pair, or -1 (with p = -1) for a hairpin loop.")] int q = -1,
        [Description("Absolute temperature in Kelvin (default 310.15 = 37 °C).")] double temperature = 310.15,
        [Description("Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules).")] string model = "turner2004")
    {
        RequireSequence(rnaSequence, nameof(rnaSequence));
        return new RnaLoopEnergyResult(RnaSecondaryStructure.CalculateLoopEnergy(rnaSequence, ParseEnergyModel(model), i, j, p, q, temperature));
    }

    [McpServerTool(Name = "generate_random_rna", Title = "RNA — Generate Random Sequence", ReadOnly = true)]
    [Description("Random RNA sequence over A, C, G, U of the given length with the target GC fraction (G and C each gcContent/2, A and U each (1-gcContent)/2). With a seed the output is deterministic (System.Random(seed)); without one it is non-deterministic.")]
    public static GenerateRandomRnaResult GenerateRandomRna(
        [Description("Sequence length (>= 0).")] int length,
        [Description("Target GC fraction in [0, 1] (default 0.5).")] double gcContent = 0.5,
        [Description("Optional seed for reproducible output; omit for a non-deterministic sequence.")] int? seed = null)
    {
        return new GenerateRandomRnaResult(seed is { } s
            ? RnaSecondaryStructure.GenerateRandomRna(length, new Random(s), gcContent)
            : RnaSecondaryStructure.GenerateRandomRna(length, gcContent));
    }

    [McpServerTool(Name = "find_rna_inverted_repeats", Title = "RNA — Find Inverted Repeats", ReadOnly = true)]
    [Description("Finds maximal antiparallel complementary regions (potential RNA hairpin stems; A·U, G·C and G·U wobble by default, optional interior mismatches). Same stem model as DNA find_inverted_repeats (shared engine); coordinates 0-based inclusive.")]
    public static FindRnaInvertedRepeatsResult FindRnaInvertedRepeats(
        [Description("RNA sequence.")] string sequence,
        [Description("Minimum arm length (default 4, >= 1).")] int minLength = 4,
        [Description("Minimum spacing between arms (default 3).")] int minSpacing = 3,
        [Description("Maximum spacing between arms (default 100).")] int maxSpacing = 100,
        [Description("Maximum interior mismatches per stem (default 0 = perfect stems).")] int maxMismatches = 0,
        [Description("Count G·U wobble pairs as stem pairs (default true); false = Watson-Crick A·U/G·C only.")] bool allowWobble = true)
    {
        RequireSequence(sequence, nameof(sequence));

        var items = RnaSecondaryStructure
            .FindInvertedRepeats(sequence, minLength, minSpacing, maxSpacing, maxMismatches, allowWobble)
            .Select(t => new FindRnaInvertedRepeatsItem(t.Start1, t.End1, t.Start2, t.End2, t.Length))
            .ToArray();
        return new FindRnaInvertedRepeatsResult(items);
    }

    #endregion
}
