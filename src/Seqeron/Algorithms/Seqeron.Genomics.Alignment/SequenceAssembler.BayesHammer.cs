namespace Seqeron.Genomics.Alignment;

/// <summary>Numbering of the BayesHammer k-mers (<see cref="BayesHammerOptions.KmerOrder"/>).</summary>
public enum BayesHammerKmerOrder
{
    /// <summary>The numbering of the earlier port: ascending 2-bit order (A &lt; C &lt; G &lt; T), the smaller strand of a k-mer drives its Hamming neighbourhood.</summary>
    Ascending = 0,

    /// <summary>
    /// The default: the numbering of <c>spades-hammer</c> 3.15.5. The index is a segmented minimal perfect hash (<c>count_numfiles</c> = 16 buckets, bucket = <c>XXH3_64bits(word) * 16 &gt;&gt; 64</c>,
    /// inside a bucket the <c>boomphf</c> rank), and <c>TauOneKMerHamClusterer</c> processes the strand whose <c>XXH3_64bits</c> is not larger than its reverse complement's.
    /// </summary>
    SpadesIndex = 1,
}

/// <summary>
/// Options of <see cref="SequenceAssembler.CorrectReadsBayesHammer(IReadOnlyList{string}, IReadOnlyList{string?}?, BayesHammerOptions?)"/>;
/// the defaults are <c>configs/hammer/config.info</c> of SPAdes v3.15.5 as the <c>spades.py</c> pipeline writes it (one iteration:
/// <c>general_max_iterations = options_storage.ITERATIONS = 1</c>).
/// </summary>
public sealed record BayesHammerOptions
{
    /// <summary>Numbering of the k-mers, which orders the Hamming components and the ties of equal-count k-mers; default <see cref="BayesHammerKmerOrder.SpadesIndex"/>.</summary>
    public BayesHammerKmerOrder KmerOrder { get; init; } = BayesHammerKmerOrder.SpadesIndex;

    /// <summary><c>input_qvoffset</c> (33 or 64, any value 0..255 is accepted); <c>null</c> = determined from the first read file as <c>determine_offset</c> does
    /// (a quality character below ';' means 33, above 'K' means 64, first 10000 reads, otherwise an <see cref="ArgumentException"/>).</summary>
    public int? QualityOffset { get; init; }

    /// <summary><c>input_trim_quality</c> (4): reads are trimmed from both ends of 'N' and of bases with Phred ≤ this value.</summary>
    public int TrimQuality { get; init; } = 4;

    /// <summary><c>count_filter_singletons</c> (default 0; <c>spades.py</c> sets it for <c>--meta</c> and <c>--large-genome</c>): k-mers occurring once (both strands together) are not indexed.</summary>
    public bool FilterSingletons { get; init; }

    /// <summary>How singletons are recognised when <see cref="FilterSingletons"/> is set; default <see cref="BayesHammerSingletonFilter.CountingQuotientFilter"/> (as <c>spades-hammer</c>).</summary>
    public BayesHammerSingletonFilter SingletonFilter { get; init; }

    /// <summary><c>bayes_singleton_threshold</c> (0.995).</summary>
    public double SingletonThreshold { get; init; } = 0.995;

    /// <summary><c>bayes_nonsingleton_threshold</c> (0.9).</summary>
    public double NonSingletonThreshold { get; init; } = 0.9;

    /// <summary><c>bayes_use_hamming_dist</c> (0): assign k-mers to the nearest centre by Hamming distance instead of likelihood (the reference keeps the stale likelihood in this mode; reproduced).</summary>
    public bool UseHammingDistance { get; init; }

    /// <summary><c>bayes_hammer_mode</c> (0): one cluster per Hamming component, every centre is solid.</summary>
    public bool HammerMode { get; init; }

    /// <summary><c>bayes_initial_refine</c> (1).</summary>
    public bool InitialRefine { get; init; } = true;

    /// <summary><c>correct_use_threshold</c> (1): a k-mer whose centre quality exceeds <see cref="CorrectThreshold"/> is solid as well.</summary>
    public bool UseCorrectThreshold { get; init; } = true;

    /// <summary><c>correct_threshold</c> (0.98).</summary>
    public double CorrectThreshold { get; init; } = 0.98;

    /// <summary><c>expand_max_iterations</c> (25): solid k-mer expansion stops when fewer than 10 k-mers changed.</summary>
    public int ExpandMaxIterations { get; init; } = 25;

    /// <summary><c>general_max_iterations</c> (1 in the SPAdes pipeline, 1 in <c>config.info</c>); further iterations run on the corrected reads and stop when no read changed.</summary>
    public int MaxIterations { get; init; } = 1;

    /// <summary>Phred value used for every base of a read given without quality (BayesHammer requires FASTQ; this value is an extension, default 40).</summary>
    public int DefaultQuality { get; init; } = 40;
}

/// <summary>One input library of <see cref="SequenceAssembler.CorrectReadsBayesHammerLibraries"/>: mate files in pair order plus unpaired reads.</summary>
public sealed record BayesHammerLibrary(
    IReadOnlyList<string> LeftReads, IReadOnlyList<string?>? LeftQualities, IReadOnlyList<string> RightReads, IReadOnlyList<string?>? RightQualities,
    IReadOnlyList<string>? SingleReads = null, IReadOnlyList<string?>? SingleQualities = null)
{
    /// <summary>Merged reads of the library (<c>--merged</c> / <c>--pe&lt;#&gt;-m</c>): corrected one by one like single reads and kept as merged reads (<c>hammer_tools.cpp</c> <c>CorrectAllReads</c>).</summary>
    public IReadOnlyList<string>? MergedReads { get; init; }

    /// <summary>Phred strings of <see cref="MergedReads"/>.</summary>
    public IReadOnlyList<string?>? MergedQualities { get; init; }
}

/// <summary>A library of <see cref="SequenceAssembler.AssembleDeBruijnSpadesCorrectedLibraries"/>: its reads and, for a paired-end library, its insert-size layout (<c>null</c> = single-end).</summary>
public sealed record SpadesHammerLibrary(BayesHammerLibrary Reads, SpadesPairedLibrary? Library = null);

/// <summary>Counters of the last BayesHammer iteration (<c>main.cpp</c>/<c>CorrectAllReads</c> log lines).</summary>
public sealed record BayesHammerStatistics(
    int IndexedKmers, int SolidKmers, int NonReadCenters, int ExpansionIterations,
    long ChangedReads, long ChangedNucleotides, long UncorrectedNucleotides, long TotalNucleotides, int Iterations);

/// <summary>
/// Corrected dataset of one library: <see cref="LeftReads"/>/<see cref="RightReads"/> are the pairs whose both mates survived, <see cref="SingleReads"/> are
/// the mates whose partner failed (in pair order) followed by the corrected single reads. Reads are the trimmed, corrected sequences
/// (the reference writes the trimmed ends back as N, which no k-mer of the next stage uses).
/// </summary>
public sealed record BayesHammerResult(
    IReadOnlyList<string> LeftReads, IReadOnlyList<string> RightReads, IReadOnlyList<string> SingleReads,
    IReadOnlyList<int> PairIndices, BayesHammerStatistics Statistics)
{
    /// <summary>Left, right, single and then merged reads, trimmed.</summary>
    public IReadOnlyList<string> GetAllReads() => LeftReads.Concat(RightReads).Concat(SingleReads).Concat(MergedReads).ToList();

    /// <summary>The corrected merged reads of the library (<see cref="BayesHammerLibrary.MergedReads"/>).</summary>
    public IReadOnlyList<string> MergedReads { get; init; } = Array.Empty<string>();

    /// <summary>Merged reads as hammer writes them (N-padded to the input length).</summary>
    public IReadOnlyList<string> PaddedMergedReads { get; init; } = Array.Empty<string>();

    /// <summary>Quality lines of <see cref="PaddedMergedReads"/>.</summary>
    public IReadOnlyList<string> PaddedMergedQualities { get; init; } = Array.Empty<string>();

    /// <summary>All reads in SPAdes dataset order as hammer writes them (N-padded): the input of the assembly stage, where the position of a base in its read counts for the pair information (F2704).</summary>
    internal IReadOnlyList<string> GetAllPaddedReads() => PaddedLeftReads.Concat(PaddedRightReads).Concat(PaddedSingleReads).Concat(PaddedMergedReads).ToList();

    /// <summary>Left mates as hammer writes them (<c>Read::print</c>): the trimmed bases come back as 'N' so that every read keeps its input length; empty when not recorded.</summary>
    public IReadOnlyList<string> PaddedLeftReads { get; init; } = Array.Empty<string>();

    /// <summary>Right mates as hammer writes them (N-padded to the input length).</summary>
    public IReadOnlyList<string> PaddedRightReads { get; init; } = Array.Empty<string>();

    /// <summary>Unpaired reads as hammer writes them (N-padded to the input length).</summary>
    public IReadOnlyList<string> PaddedSingleReads { get; init; } = Array.Empty<string>();

    /// <summary>Quality lines of <see cref="PaddedLeftReads"/> in the input offset, as hammer writes them: the input qualities, the trimmed positions as <c>offset + 2</c>.
    /// Sequence and quality line together are the FASTQ records of <c>spades.py --only-error-correction</c> (<c>corrected/*.cor.fastq</c>).</summary>
    public IReadOnlyList<string> PaddedLeftQualities { get; init; } = Array.Empty<string>();

    /// <summary>Quality lines of <see cref="PaddedRightReads"/>.</summary>
    public IReadOnlyList<string> PaddedRightQualities { get; init; } = Array.Empty<string>();

    /// <summary>Quality lines of <see cref="PaddedSingleReads"/>.</summary>
    public IReadOnlyList<string> PaddedSingleQualities { get; init; } = Array.Empty<string>();
}

public static partial class SequenceAssembler
{
    #region SPAdes BayesHammer read error correction

    /// <summary>
    /// BayesHammer (Nikolenko, Korobeynikov, Alekseyev 2013, BMC Genomics 14 Suppl 1:S7), ported from SPAdes v3.15.5 <c>assembler/src/projects/hammer</c>
    /// (text: <c>main.cpp</c>, <c>kmer_data.cpp</c>, <c>valid_kmer_generator.hpp</c>, <c>hamcluster.cpp</c> <c>TauOneKMerHamClusterer</c>,
    /// <c>kmer_cluster.cpp</c>, <c>expander.cpp</c>, <c>read_corrector.cpp</c>, <c>hammer_tools.cpp</c>, <c>kmer_stat.hpp</c>, <c>config_struct_hammer.cpp</c>,
    /// <c>configs/hammer/config.info</c>) for a set of single reads. SPAdes runs it by default in <c>spades.py</c> (stage
    /// <c>error_correction_stage.py</c>, skipped only for <c>--only-assembler</c>, <c>--isolate</c>, <c>--rna</c>); it is opt-in before <see cref="AssembleDeBruijnSpades"/> here
    /// (<see cref="AssembleDeBruijnSpadesCorrected"/>) because that method models <c>spades-core</c> (= <c>--only-assembler</c>).
    /// <list type="number">
    /// <item><description><b>k-mer statistics</b> (k = 21): every k-mer of every read (both strands) after the trimming of 'N' and Phred ≤ 4 ends gets its count, the float product
    /// of its error probabilities <c>1 − Π P(base correct)</c> (quality-derived: Phred &lt; 3 → 0.75 error) and the saturating 6-bit sum of the Phred values per position.</description></item>
    /// <item><description><b>Hamming graph</b> (tau 1): components of k-mers at Hamming distance 1, sets of ≥ 2500 k-mers are locked at the end of a 65536-k-mer chunk.</description></item>
    /// <item><description><b>Bayesian subclustering</b> of every component: l-means with centres by consensus, log-likelihood from the position qualities, BIC
    /// <c>logL − nparams·ln(N)/2</c> over l = 1..block (stop at the estimated maximum); a centre is solid when its quality exceeds 0.995 and the cluster quality 0.9
    /// (or the centre quality 0.98); a single k-mer is solid above 0.995.</description></item>
    /// <item><description><b>Expansion</b>: a read fully covered by solid k-mers makes all its k-mers solid, repeated until fewer than 10 change (≤ 25 rounds).</description></item>
    /// <item><description><b>Correction</b>: the longest solid stretch is extended to the right and (on the reverse complement) to the left by a best-first search
    /// (<c>std::priority_queue</c> with libstdc++ heap order, penalties −1/−2 for non-solid k-mers, −5/−1 for a substitution by quality ≥ 20, size cap 100·log2(len)+1,
    /// penalty floor −0.15·len, at most one substitution per 8 bases per path). Reads without any solid k-mer or shorter than 21 are dropped from the dataset.</description></item>
    /// </list>
    /// <para><b>k-mer numbering</b>: that of the reference index (<see cref="BayesHammerKmerOrder.SpadesIndex"/>, default; it decides the ties of equal-count k-mers, the order of the
    /// independent components and the strand whose Hamming neighbourhood is visited); <see cref="BayesHammerKmerOrder.Ascending"/> is the earlier 2-bit order.</para>
    /// <para><b>Declared deviations</b> (single thread, no files): reads are processed in dataset order on one thread (reference: OpenMP, racy expansion), non-ACGT characters are 'N' and lower case is upper-cased, <c>tau &gt; 1</c> (<c>KMerHamClusterer</c>) is not ported (the pipeline never sets it).</para>
    /// </summary>
    /// <param name="reads">Reads (one library of single reads).</param>
    /// <param name="qualities">Phred+33/64 quality strings, one per read (<c>null</c> or a null element = <see cref="BayesHammerOptions.DefaultQuality"/> for every base).</param>
    /// <param name="options">Options; <c>null</c> = SPAdes defaults.</param>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">Quality count/length mismatch, a quality below the offset or above Phred 93, undeterminable offset, invalid options.</exception>
    public static BayesHammerResult CorrectReadsBayesHammer(
        IReadOnlyList<string> reads, IReadOnlyList<string?>? qualities = null, BayesHammerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return CorrectReadsBayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, reads, qualities, options);
    }

    /// <summary>
    /// BayesHammer on a paired library (left/right mate files in pair order) plus optional single reads; see
    /// <see cref="CorrectReadsBayesHammer(IReadOnlyList{string}, IReadOnlyList{string?}?, BayesHammerOptions?)"/>. Both mates of a pair that survive stay a pair;
    /// a surviving mate of a failed partner moves to the single reads (<c>CorrectPairedReadFiles</c>).
    /// </summary>
    public static BayesHammerResult CorrectReadsBayesHammer(
        IReadOnlyList<string> leftReads, IReadOnlyList<string?>? leftQualities,
        IReadOnlyList<string> rightReads, IReadOnlyList<string?>? rightQualities,
        IReadOnlyList<string>? singleReads = null, IReadOnlyList<string?>? singleQualities = null, BayesHammerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(leftReads);
        ArgumentNullException.ThrowIfNull(rightReads);
        if (leftReads.Count != rightReads.Count)
            throw new ArgumentException("Pair of read files contain unequal amount of reads.", nameof(rightReads));
        return CorrectReadsBayesHammerLibrary(leftReads, leftQualities, rightReads, rightQualities, singleReads ?? Array.Empty<string>(), singleQualities, options);
    }

    /// <summary>
    /// <see cref="AssembleDeBruijnSpades"/> after BayesHammer: <c>spades.py</c>'s default order (error correction, then assembly). The corrected reads
    /// (<see cref="BayesHammerResult.GetAllReads"/>) are the assembly input; without any read both stages return their empty result.
    /// This overload treats every read as a single read; a paired library is forwarded by <see cref="AssembleDeBruijnSpadesCorrectedPaired"/>.
    /// </summary>
    public static AssemblyResult AssembleDeBruijnSpadesCorrected(
        IReadOnlyList<string> reads, IReadOnlyList<string?>? qualities, IReadOnlyList<int>? kSizes, BayesHammerOptions? hammerOptions = null,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false, int minContigLength = 0, SpadesSimplificationOptions? options = null,
        SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null, bool disableRepeatResolution = false,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool? mismatchCorrection = null, bool outputFiles = false, string? assemblyGraph = null)
    {
        // --isolate implies --only-assembler (options_parser: the error correction stage is not run)
        var assemblyReads = reads;
        if (mode is not (SpadesAssemblyMode.Isolate or SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral))
        {
            ArgumentNullException.ThrowIfNull(reads);
            (var correctedReads, contigLibraries) = CorrectSpadesDatasetReads(new[] { new BayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, reads, qualities) },
                contigLibraries, SpadesHammerOptionsFor(mode, hammerOptions));
            assemblyReads = correctedReads[0].GetAllPaddedReads();
        }

        var raw = mode is SpadesAssemblyMode.Isolate or SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral ? null : new SpadesCorrectorDataset(reads, Array.Empty<SpadesPairedLibrary>());
        return AssembleSpadesPipeline(assemblyReads, kSizes, coverageBound, meanCoverage, careful, minContigLength, options, null, null, mode, coverageCutoff, disableRepeatResolution, mismatchCorrection, raw, contigLibraries, outputFiles, assemblyGraph);
    }

    /// <summary>
    /// <see cref="AssembleDeBruijnSpadesCorrected"/> for a paired-end library: BayesHammer on the left/right mates (+ optional single reads) and the assembly of the corrected dataset with the library forwarded
    /// to <see cref="AssembleDeBruijnSpades"/> (the pairs whose both mates survived stay a pair, <see cref="BayesHammerResult.LeftReads"/>[i] with <see cref="BayesHammerResult.RightReads"/>[i]; a mate whose partner was dropped is a
    /// single read), as <c>spades.py</c> hands the corrected <c>*.00.0_0.cor.fastq</c> mate files and the unpaired remainder of the library to <c>spades-core</c> (<c>corrected.yaml</c>), so that the gap closer sees the corrected pairs.
    /// </summary>
    /// <param name="leftReads">Left mates.</param>
    /// <param name="leftQualities">Phred strings of the left mates (<c>null</c> = default quality).</param>
    /// <param name="rightReads">Right mates (same count as <paramref name="leftReads"/>).</param>
    /// <param name="rightQualities">Phred strings of the right mates.</param>
    /// <param name="kSizes">k sizes of the assembly; <c>null</c> = <c>-k auto</c> (<see cref="SpadesAutoKSizes"/>).</param>
    /// <param name="library">Insert size, deviation and orientation of the library; its <see cref="SpadesPairedLibrary.Pairs"/> must be <c>null</c> (the pairs are the corrected mates).</param>
    /// <param name="singleReads">Unpaired reads of the library.</param>
    /// <param name="singleQualities">Their quality strings.</param>
    /// <param name="hammerOptions">BayesHammer options; <c>null</c> = SPAdes defaults.</param>
    /// <param name="coverageBound">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="meanCoverage">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="careful">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="minContigLength">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="options">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="mode">See <see cref="AssembleDeBruijnSpades"/>; <see cref="SpadesAssemblyMode.Isolate"/>, <see cref="SpadesAssemblyMode.Rna"/> and <see cref="SpadesAssemblyMode.RnaViral"/> skip BayesHammer (<c>--isolate</c>, <c>--rna</c> and <c>--rnaviral</c> imply <c>--only-assembler</c>).</param>
    /// <param name="coverageCutoff">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <exception cref="ArgumentNullException">A mandatory argument is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="library"/> carries explicit pairs, or the mate counts differ.</exception>
    public static AssemblyResult AssembleDeBruijnSpadesCorrectedPaired(
        IReadOnlyList<string> leftReads, IReadOnlyList<string?>? leftQualities, IReadOnlyList<string> rightReads, IReadOnlyList<string?>? rightQualities,
        IReadOnlyList<int>? kSizes, SpadesPairedLibrary library, IReadOnlyList<string>? singleReads = null, IReadOnlyList<string?>? singleQualities = null,
        BayesHammerOptions? hammerOptions = null, double? coverageBound = null, double? meanCoverage = null, bool careful = false, int minContigLength = 0,
        SpadesSimplificationOptions? options = null, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        bool disableRepeatResolution = false,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool? mismatchCorrection = null, bool outputFiles = false,
        IReadOnlyList<string>? mergedReads = null, IReadOnlyList<string?>? mergedQualities = null, string? assemblyGraph = null)
    {
        ArgumentNullException.ThrowIfNull(library);
        if (library.MergedReadIndices != null)
            throw new ArgumentException("The merged reads of a corrected library are passed as mergedReads: MergedReadIndices must be null.", nameof(library));
        if (library.Pairs != null)
            throw new ArgumentException("The pairs of a corrected library are its surviving mates: Pairs must be null.", nameof(library));
        ArgumentNullException.ThrowIfNull(leftReads);
        ArgumentNullException.ThrowIfNull(rightReads);
        if (leftReads.Count != rightReads.Count)
            throw new ArgumentException("Pair of read files contain unequal amount of reads.", nameof(rightReads));
        // the input dataset: what the assembler gets with --isolate (= --only-assembler), and what the mismatch corrector always gets
        var input = leftReads.Concat(rightReads).Concat(singleReads ?? Array.Empty<string>()).Concat(mergedReads ?? Array.Empty<string>()).ToList();
        int inputMerged = mergedReads?.Count ?? 0;
        var inputLibrary = library with
        {
            Pairs = Enumerable.Range(0, leftReads.Count).Select(i => (i, leftReads.Count + i)).ToList(),
            SingleReadIndices = Enumerable.Range(2 * leftReads.Count, input.Count - 2 * leftReads.Count - inputMerged).ToList(),
            MergedReadIndices = inputMerged > 0 ? Enumerable.Range(input.Count - inputMerged, inputMerged).ToList() : null,
        };
        if (mode is SpadesAssemblyMode.Isolate or SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral)
            return AssembleDeBruijnSpades(input, kSizes, coverageBound, meanCoverage, careful, minContigLength, options, inputLibrary, null, mode, coverageCutoff, disableRepeatResolution,
                mismatchCorrection, contigLibraries, outputFiles);

        var (hammerResults, correctedContigLibraries) = CorrectSpadesDatasetReads(new[]
        {
            new BayesHammerLibrary(leftReads, leftQualities, rightReads, rightQualities, singleReads, singleQualities) { MergedReads = mergedReads, MergedQualities = mergedQualities },
        }, contigLibraries, SpadesHammerOptionsFor(mode, hammerOptions));
        var corrected = hammerResults[0];
        contigLibraries = correctedContigLibraries;
        int pairCount = corrected.LeftReads.Count;
        var pairs = Enumerable.Range(0, pairCount).Select(i => (i, pairCount + i)).ToList();
        var all = corrected.GetAllPaddedReads();
        int keptMerged = corrected.MergedReads.Count;
        var orphans = Enumerable.Range(2 * pairCount, all.Count - 2 * pairCount - keptMerged).ToList();
        return AssembleSpadesPipeline(all, kSizes, coverageBound, meanCoverage, careful, minContigLength, options,
            library with { Pairs = pairs, SingleReadIndices = orphans, MergedReadIndices = keptMerged > 0 ? Enumerable.Range(all.Count - keptMerged, keptMerged).ToList() : null }, null, mode, coverageCutoff, disableRepeatResolution, mismatchCorrection,
            new SpadesCorrectorDataset(input, new[] { inputLibrary }), contigLibraries, outputFiles, assemblyGraph);
    }

    /// <summary>
    /// The read error correction stage of <c>spades.py</c> over one dataset: <c>error_correction_stage.py</c> keeps the libraries of <c>LONG_READS_TYPES</c> out of it, which leaves the
    /// <c>tslr</c> libraries in: their reads enter the k-mer index and are corrected (returned in <c>Contigs</c>). A <c>path-extend-contigs</c> library is refused (its FASTA file cannot be corrected).
    /// </summary>
    private static (IReadOnlyList<BayesHammerResult> Libraries, IReadOnlyList<SpadesContigLibrary>? ContigLibraries) CorrectSpadesDatasetReads(
        IReadOnlyList<BayesHammerLibrary> libraries, IReadOnlyList<SpadesContigLibrary>? contigLibraries, BayesHammerOptions? options)
    {
        if (contigLibraries?.Any(l => l?.Type == SpadesContigLibraryType.PathExtendContigs) ?? false)
            throw new ArgumentException("spades.py: to run read error correction, reads should be in FASTQ format (a path-extend-contigs file must be FASTA): use it without BayesHammer (--only-assembler / --isolate).", nameof(contigLibraries));
        var tslr = Enumerable.Range(0, contigLibraries?.Count ?? 0).Where(i => contigLibraries![i]?.Type == SpadesContigLibraryType.Tslr).ToList();
        if (tslr.Count == 0) return (CorrectReadsBayesHammerLibraries(libraries, options), contigLibraries);

        var all = libraries.Concat(tslr.Select(i => new BayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, contigLibraries![i].Contigs, contigLibraries[i].Qualities))).ToList();
        var corrected = CorrectReadsBayesHammerLibraries(all, options);
        var contigs = contigLibraries!.ToList();
        for (int j = 0; j < tslr.Count; j++)
            contigs[tslr[j]] = contigs[tslr[j]] with { Contigs = corrected[libraries.Count + j].SingleReads, Qualities = null };
        return (corrected.Take(libraries.Count).ToList(), contigs);
    }

    /// <summary>
    /// <see cref="AssembleDeBruijnSpadesCorrectedPaired"/> for several libraries (<c>spades.py --pe1-* --pe2-* -s ...</c>, hammer on): BayesHammer over all libraries at once
    /// (<see cref="CorrectReadsBayesHammerLibraries"/>: one global k-mer index), then the corrected dataset is assembled with every paired library
    /// forwarded in order (the first as <c>pairedLibrary</c>, the others as <c>additionalPairedLibraries</c>); the reads of a library are its surviving pairs (left mates, right mates) followed by its unpaired reads.
    /// A library without <see cref="SpadesHammerLibrary.Library"/> holds unpaired reads of <c>-s</c> (they join the first paired-end library, if there is one); a library whose
    /// <see cref="SpadesHammerLibrary.Library"/> is <see cref="SpadesPairedLibrary.Unpaired"/> (with any index list, e.g. an empty one: its reads are the library's) stays a library of its own (<c>--s&lt;i&gt;</c>).
    /// </summary>
    /// <exception cref="ArgumentException">A paired library carries explicit pairs, or has no mates; a library with mates has none.</exception>
    public static AssemblyResult AssembleDeBruijnSpadesCorrectedLibraries(
        IReadOnlyList<SpadesHammerLibrary> libraries, IReadOnlyList<int>? kSizes, BayesHammerOptions? hammerOptions = null,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false, int minContigLength = 0,
        SpadesSimplificationOptions? options = null, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        bool disableRepeatResolution = false,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool? mismatchCorrection = null, bool outputFiles = false, string? assemblyGraph = null)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        foreach (var l in libraries)
        {
            ArgumentNullException.ThrowIfNull(l);
            if (l.Library?.Pairs != null)
                throw new ArgumentException("The pairs of a corrected library are its surviving mates: Pairs must be null.", nameof(libraries));
            if (l.Library?.MergedReadIndices != null)
                throw new ArgumentException("The merged reads of a corrected library are BayesHammerLibrary.MergedReads: MergedReadIndices must be null.", nameof(libraries));
            if (l.Library == null && l.Reads.MergedReads is { Count: > 0 })
                throw new ArgumentException("Merged reads need their library (SpadesPairedLibrary).", nameof(libraries));
            if ((l.Library == null || l.Library.Type == SpadesLibraryType.SingleReads) && l.Reads.LeftReads.Count > 0)
                throw new ArgumentException("A library with mate reads needs a SpadesPairedLibrary.", nameof(libraries));
        }

        // the input dataset: what the assembler gets with --isolate (= --only-assembler), and what the mismatch corrector always gets
        var input = new List<string>();
        var inputLibraries = new List<SpadesPairedLibrary>();
        foreach (var l in libraries)
        {
            if (l.Reads.LeftReads.Count != l.Reads.RightReads.Count)
                throw new ArgumentException("Pair of read files contain unequal amount of reads.", nameof(libraries));
            int start = input.Count, n = l.Reads.LeftReads.Count;
            input.AddRange(l.Reads.LeftReads); input.AddRange(l.Reads.RightReads); input.AddRange(l.Reads.SingleReads ?? Array.Empty<string>());
            int singleEnd = input.Count;
            input.AddRange(l.Reads.MergedReads ?? Array.Empty<string>());
            if (l.Library?.Type == SpadesLibraryType.SingleReads)
                inputLibraries.Add(SpadesPairedLibrary.Unpaired(Enumerable.Range(start, singleEnd - start).ToList()) with { MergedReadIndices = input.Count > singleEnd ? Enumerable.Range(singleEnd, input.Count - singleEnd).ToList() : null });
            else if (l.Library != null)
                inputLibraries.Add(l.Library with { Pairs = Enumerable.Range(0, n).Select(j => (start + j, start + n + j)).ToList(), SingleReadIndices = Enumerable.Range(start + 2 * n, singleEnd - start - 2 * n).ToList(), MergedReadIndices = input.Count > singleEnd ? Enumerable.Range(singleEnd, input.Count - singleEnd).ToList() : null });
        }

        if (mode is SpadesAssemblyMode.Isolate or SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral)
            return AssembleDeBruijnSpades(input, kSizes, coverageBound, meanCoverage, careful, minContigLength, options,
                inputLibraries.Count > 0 ? inputLibraries[0] : null, inputLibraries.Count > 1 ? inputLibraries.Skip(1).ToList() : null, mode, coverageCutoff, disableRepeatResolution,
                mismatchCorrection, contigLibraries, outputFiles);

        var all = new List<string>();
        var paired = new List<SpadesPairedLibrary>();
        var (corrected, correctedContigLibraries) = CorrectSpadesDatasetReads(libraries.Select(l => l.Reads).ToList(), contigLibraries, SpadesHammerOptionsFor(mode, hammerOptions));
        contigLibraries = correctedContigLibraries;
        for (int i = 0; i < libraries.Count; i++)
        {
            int start = all.Count, n = corrected[i].LeftReads.Count;
            all.AddRange(corrected[i].GetAllPaddedReads());
            if (libraries[i].Library?.Type == SpadesLibraryType.SingleReads)
            {
                int keptOfSingle = corrected[i].MergedReads.Count;
                paired.Add(SpadesPairedLibrary.Unpaired(Enumerable.Range(start, all.Count - start - keptOfSingle).ToList())
                    with { MergedReadIndices = keptOfSingle > 0 ? Enumerable.Range(all.Count - keptOfSingle, keptOfSingle).ToList() : null });
            }
            else if (libraries[i].Library != null)
            {
                int kept = corrected[i].MergedReads.Count;
                paired.Add(libraries[i].Library! with
                {
                    Pairs = Enumerable.Range(0, n).Select(j => (start + j, start + n + j)).ToList(),
                    SingleReadIndices = Enumerable.Range(start + 2 * n, all.Count - start - 2 * n - kept).ToList(),
                    MergedReadIndices = kept > 0 ? Enumerable.Range(all.Count - kept, kept).ToList() : null,
                });
            }
        }

        return AssembleSpadesPipeline(all, kSizes, coverageBound, meanCoverage, careful, minContigLength, options,
            paired.Count > 0 ? paired[0] : null, paired.Count > 1 ? paired.Skip(1).ToList() : null, mode, coverageCutoff, disableRepeatResolution, mismatchCorrection,
            new SpadesCorrectorDataset(input, inputLibraries), contigLibraries, outputFiles, assemblyGraph);
    }

    private const int HammerK = 21;
    private const ulong HammerMask = (1UL << (2 * HammerK)) - 1;
    /// <summary><c>main.cpp</c>: <c>quality_rprobs[q] = q &lt; 3 ? 0.75 : 10^(−q/10)</c>, <c>quality_probs = 1 − rprobs</c>, and their logarithms.</summary>
    private static class HammerTables
    {
        public static readonly double[] Prob = new double[256];
        public static readonly double[] LogProb = new double[256];
        public static readonly double[] RevLogProb = new double[256];
        public static readonly double Log3 = Math.Log(3);

        static HammerTables()
        {
            for (int q = 0; q < 256; q++)
            {
                double rprob = q < 3 ? 0.75 : Math.Pow(10.0, -q / 10.0);
                double prob = 1 - rprob;
                Prob[q] = prob;
                LogProb[q] = Math.Log(prob);
                RevLogProb[q] = Math.Log(rprob);
            }
        }
    }

    private sealed class HammerRead
    {
        public string Seq;
        public int[] Qual;
        /// <summary><c>Read::ltrim_</c> and <c>initial_size_ - rtrim_</c>: the bases cut from the left / right end; <c>Read::print</c> writes them back as 'N' (quality Phred 2).</summary>
        public int LeftTrim, RightTrim;
        public HammerRead(string seq, int[] qual) { Seq = seq; Qual = qual; }

        public HammerRead Clone() => new(Seq, Qual) { LeftTrim = LeftTrim, RightTrim = RightTrim };

        /// <summary>The read as <c>Read::print</c> writes it to the corrected file: 'N' x ltrim, the sequence, 'N' x (initial_size - rtrim).</summary>
        public string Padded() => new string('N', LeftTrim) + Seq + new string('N', RightTrim);

        /// <summary>
        /// <c>Read::trimNsAndBadQuality</c> with <c>Read::trimLeftRight</c>: the left end is erased first and the right test then compares the last good position of the untrimmed
        /// read with the shortened length, so after a left trim of <c>L</c> bases a bad right tail of at most <c>2L</c> bases is kept (reproduced).
        /// </summary>
        public int Trim(int threshold)
        {
            int n = Seq.Length, start = 0;
            while (start < n && !(Seq[start] != 'N' && Qual[start] > threshold)) start++;
            int end = n - 1;
            while (end > -1 && !(Seq[end] != 'N' && Qual[end] > threshold)) end--;
            if (start >= n || end < 0 || end < start)
            {
                Seq = string.Empty;
                Qual = Array.Empty<int>();
                return 0;
            }

            int kept = n - start;
            if (end - start + 1 < kept && end < kept - start - 1)
            {
                RightTrim += n - 1 - end;
                kept = end - start + 1;
            }

            LeftTrim += start;
            Seq = Seq.Substring(start, kept);
            Qual = Qual[start..(start + kept)];
            return Seq.Length;
        }

        /// <summary>The quality line <c>Read::print</c> writes with <see cref="Padded"/>: <c>offset + 2</c> at the trimmed positions.</summary>
        public string PaddedQuality(int offset)
        {
            var q = new char[LeftTrim + Qual.Length + RightTrim];
            Array.Fill(q, (char)(offset + 2));
            for (int i = 0; i < Qual.Length; i++) q[LeftTrim + i] = (char)(Qual[i] + offset);
            return new string(q);
        }

        /// <summary>The read as the next hammer iteration reads it back from the corrected file: the trimmed bases are 'N' with Phred 2.</summary>
        public HammerRead Reread()
        {
            var q = new int[LeftTrim + Qual.Length + RightTrim];
            Array.Fill(q, 2);
            Qual.CopyTo(q, LeftTrim);
            return new HammerRead(Padded(), q);
        }
    }

    private sealed class HammerStat
    {
        public uint Count;
        public float TotalQual = 1.0f;
        public readonly byte[] Qual = new byte[HammerK];
        public bool Good;
    }

    private static int HammerDig(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

    private static bool HammerIsNucl(char c) => c is 'A' or 'C' or 'G' or 'T';

    private static string HammerRevComp(string s) => SequenceExtensions.ReverseComplementAcgt(s, 'N');

    private static ulong HammerEncode(string s, int start)
    {
        ulong v = 0;
        for (int i = 0; i < HammerK; i++)
            v = (v << 2) | (uint)HammerDig(s[start + i]);
        return v;
    }

    private static ulong HammerRc(ulong kmer) => ReverseBitPairs(~kmer) >> (64 - 2 * HammerK);

    /// <summary><c>count_numfiles</c> of <c>configs/hammer/config.info</c>: the number of segments of the k-mer index.</summary>
    private const int HammerIndexSegments = 16;

    /// <summary><c>Seq::GetHash</c> and the 64-bit word of a k-mer as the reference stores it (nucleotide <c>i</c> in bits <c>2*i</c>): XXH3-64 and XXH3-128 of that word.</summary>
    private static ulong HammerWord(ulong kmer) => ReverseBitPairs(kmer) >> (64 - 2 * HammerK);

    private static ulong HammerHash(ulong kmer)
    {
        Span<byte> bytes = stackalloc byte[8];
        System.Buffers.Binary.BinaryPrimitives.WriteUInt64LittleEndian(bytes, HammerWord(kmer));
        return SpadesKmerIndexOrder.Xxh3_64(bytes);
    }

    /// <summary>The k-mers (2-bit, ascending on input) in the order of their index numbers (<c>KMerIndex::seq_idx</c>): segment, then the minimal perfect hash rank.</summary>
    private static ulong[] HammerIndexOrder(ulong[] sorted)
    {
        var members = new List<ulong>[HammerIndexSegments];
        var hashes = new List<(ulong, ulong)>[HammerIndexSegments];
        for (int s = 0; s < HammerIndexSegments; s++) { members[s] = new(); hashes[s] = new(); }
        Span<byte> bytes = stackalloc byte[8];
        foreach (ulong kmer in sorted)
        {
            System.Buffers.Binary.BinaryPrimitives.WriteUInt64LittleEndian(bytes, HammerWord(kmer));
            int s = (int)Math.BigMul(SpadesKmerIndexOrder.Xxh3_64(bytes), (ulong)HammerIndexSegments, out _);
            members[s].Add(kmer);
            hashes[s].Add(SpadesKmerIndexOrder.Xxh3_128(bytes));
        }

        // the segments are independent: their minimal perfect hashes are built in parallel
        var parts = new ulong[HammerIndexSegments][];
        Parallel.For(0, HammerIndexSegments, s =>
        {
            var positions = SpadesKmerIndexOrder.MphfPositions(System.Runtime.InteropServices.CollectionsMarshal.AsSpan(hashes[s]));
            var keys = members[s].ToArray();
            Array.Sort(positions, keys);
            parts[s] = keys;
        });

        var res = new ulong[sorted.Length];
        int at = 0;
        foreach (var keys in parts)
        {
            keys.CopyTo(res, at);
            at += keys.Length;
        }

        return res;
    }

    private static int HammerBase(ulong kmer, int i) => (int)((kmer >> (2 * (HammerK - 1 - i))) & 3);

    private static ulong HammerShift(ulong kmer, int c) => ((kmer << 2) | (uint)c) & HammerMask;

    /// <summary><c>ValidKMerGenerator&lt;21&gt;</c> with <c>bad_quality_threshold</c> 2: (k-mer, gen.pos() after Next, correct probability).</summary>
    private static List<(ulong Kmer, int Pos, double Prob)> HammerKmers(string seq, int[] qual)
    {
        var res = new List<(ulong Kmer, int Pos, double Prob)>();
        HammerKmers(seq, qual, res);
        return res;
    }

    /// <summary><see cref="HammerKmers(string, int[])"/> into a reused list.</summary>
    private static void HammerKmers(string seq, int[] qual, List<(ulong Kmer, int Pos, double Prob)> res)
    {
        res.Clear();
        int n = seq.Length;
        int Q(int p) => p >= n ? 2 : qual[p];
        int pos = 0;
        while (pos < n && Q(pos) < 2) pos++;
        int end = n;
        while (end > pos && Q(end - 1) < 2) end--;
        ulong kmer = 0;
        double cp = 1.0;
        bool first = true;
        while (true)
        {
            bool hasMore = true;
            if (pos + HammerK > end)
                hasMore = false;
            else if (first || !HammerIsNucl(seq[pos + HammerK - 1]))
            {
                cp = 1.0;
                int sh = pos, i = pos;
                for (; i < n; i++)
                {
                    if (i == HammerK + sh) break;
                    cp *= HammerTables.Prob[Q(i)];
                    if (!HammerIsNucl(seq[i]))
                    {
                        sh = i + 1;
                        cp = 1.0;
                    }
                }

                if (i == HammerK + sh)
                {
                    kmer = HammerEncode(seq, sh);
                    pos = sh + 1;
                }
                else
                    hasMore = false;
            }
            else
            {
                kmer = HammerShift(kmer, HammerDig(seq[pos + HammerK - 1]));
                cp *= HammerTables.Prob[Q(pos + HammerK - 1)];
                cp /= HammerTables.Prob[Q(pos - 1)];
                pos++;
            }

            first = false;
            if (!hasMore) return;
            res.Add((kmer, pos, cp));
        }
    }

    /// <summary>Open-addressing table of k-mers (at most 42 bits, so all ones marks a free slot) with an int value each.</summary>
    private sealed class HammerTable
    {
        private const ulong Free = ulong.MaxValue;
        private ulong[] _keys;
        private int[] _values;
        private int _shift;

        public int Count { get; private set; }

        public HammerTable(int expected)
        {
            int size = (int)System.Numerics.BitOperations.RoundUpToPowerOf2((uint)Math.Max(16L, Math.Min(1L << 30, 2L * expected)));
            _keys = new ulong[size];
            Array.Fill(_keys, Free);
            _values = new int[size];
            _shift = 64 - System.Numerics.BitOperations.Log2((uint)size);
        }

        private int Slot(ulong key)
        {
            int mask = _keys.Length - 1, slot = (int)((key * 0x9E3779B97F4A7C15UL) >> _shift);
            while (true)
            {
                ulong at = _keys[slot];
                if (at == key || at == Free) return slot;
                slot = (slot + 1) & mask;
            }
        }

        public int Get(ulong key)
        {
            int slot = Slot(key);
            return _keys[slot] == key ? _values[slot] : -1;
        }

        public void Set(ulong key, int value)
        {
            int slot = Slot(key);
            bool added = _keys[slot] != key;
            _keys[slot] = key;
            _values[slot] = value;
            if (!added || 2L * ++Count <= _keys.Length) return;
            var (keys, values) = (_keys, _values);
            _keys = new ulong[checked(2 * keys.Length)];
            Array.Fill(_keys, Free);
            _values = new int[_keys.Length];
            _shift--;
            for (int i = 0; i < keys.Length; i++)
            {
                if (keys[i] == Free) continue;
                int to = Slot(keys[i]);
                _keys[to] = keys[i];
                _values[to] = values[i];
            }
        }

        public ulong[] Keys()
        {
            var result = new ulong[Count];
            int n = 0;
            foreach (ulong key in _keys)
                if (key != Free) result[n++] = key;
            return result;
        }
    }

    private sealed class HammerData
    {
        public readonly ulong[] Kmers;
        private readonly HammerTable _index;
        public readonly HammerStat[] Stats;
        public readonly List<(ulong Kmer, HammerStat Stat)> Extra = new();

        public HammerData(ulong[] indexed)
        {
            Kmers = indexed;
            _index = new HammerTable(indexed.Length);
            Stats = new HammerStat[indexed.Length];
            for (int i = 0; i < indexed.Length; i++)
            {
                _index.Set(indexed[i], i);
                Stats[i] = new HammerStat();
            }
        }

        public int Idx(ulong k) => _index.Get(k);

        // the clusters are processed in parallel: the list of added k-mers is locked (its entries are only used by the cluster that added them)
        public HammerStat Stat(int i)
        {
            if (i < Kmers.Length) return Stats[i];
            lock (Extra) return Extra[i - Kmers.Length].Stat;
        }

        public ulong Kmer(int i)
        {
            if (i < Kmers.Length) return Kmers[i];
            lock (Extra) return Extra[i - Kmers.Length].Kmer;
        }

        public int PushBack(ulong k, HammerStat s)
        {
            lock (Extra)
            {
                Extra.Add((k, s));
                return Kmers.Length + Extra.Count - 1;
            }
        }
    }

    private sealed class HammerDsu
    {
        private readonly int[] _par, _size, _aux;

        public HammerDsu(int n)
        {
            _par = new int[n];
            _size = new int[n];
            _aux = new int[n];
            for (int i = 0; i < n; i++) { _par[i] = i; _size[i] = 1; }
        }

        public int Find(int x)
        {
            int r = x;
            while (_par[r] != r) r = _par[r];
            while (x != r) { int nx = _par[x]; _par[x] = r; x = nx; }
            return r;
        }

        public void Unite(int x, int y)
        {
            x = Find(x);
            y = Find(y);
            if (x == y) return;
            int xs = _size[x], ys = _size[y], xa = _aux[x], ya = _aux[y];
            if (xs > ys || (xs == ys && x > y))
            {
                (x, y) = (y, x);
                (xs, ys) = (ys, xs);
                (xa, ya) = (ya, xa);
            }

            _par[x] = y;
            _aux[x] = xa;
            _size[y] = xs + ys;
            _aux[y] = ya;
        }

        public int SetSize(int i) => _size[Find(i)];
        public int RootAux(int i) => _aux[Find(i)];
        public void SetRootAux(int i, int v) => _aux[Find(i)] = v;
    }

    private sealed class HammerExpanded
    {
        public readonly int[] S = new int[HammerK];
        public readonly double[] Lp = new double[4 * HammerK];
        public readonly uint Count;

        public HammerExpanded(ulong kmer, HammerStat st)
        {
            for (int i = 0; i < HammerK; i++)
            {
                S[i] = HammerBase(kmer, i);
                int q = st.Qual[i];
                for (int j = 0; j < 4; j++)
                    Lp[4 * i + j] = j != S[i] ? HammerTables.RevLogProb[q] - HammerTables.Log3 : HammerTables.LogProb[q];
            }

            Count = st.Count;
        }

        public double LogL(int[] center)
        {
            double res = 0;
            for (int i = 0; i < HammerK; i++) res += Lp[4 * i + center[i]];
            return res;
        }

        public uint HamDist(int[] k, uint tau = HammerK)
        {
            uint d = 0;
            for (int i = 0; i < HammerK; i++)
                if (S[i] != k[i] && ++d > tau) return d;
            return d;
        }
    }

    private sealed class HammerCenter
    {
        public int[] C = new int[HammerK];
        public long N;
        public HammerCenter Copy() => new() { C = (int[])C.Clone(), N = N };
    }

    private static int[] HammerConsensus(List<HammerExpanded> kmers, int[]? mask, int val)
    {
        if (kmers.Count == 1) return (int[])kmers[0].S.Clone();
        var scores = new ulong[4 * HammerK];
        for (int j = 0; j < kmers.Count; j++)
        {
            if (mask != null && mask[j] != val) continue;
            for (int i = 0; i < HammerK; i++) scores[4 * i + kmers[j].S[i]] += kmers[j].Count;
        }

        var res = new int[HammerK];
        for (int i = 0; i < HammerK; i++)
        {
            int best = 0;
            for (int b = 1; b < 4; b++)
                if (scores[4 * i + b] > scores[4 * i + best]) best = b;
            res[i] = best;
        }

        return res;
    }

    private static double HammerBic(List<HammerCenter> centers, int[] indices, List<HammerExpanded> kmers)
    {
        int bs = indices.Length, cl = centers.Count;
        if (bs == 0) return double.NegativeInfinity;
        double loglik = 0;
        uint total = 0;
        for (int i = 0; i < bs; i++)
        {
            loglik += kmers[i].Count * kmers[i].LogL(centers[indices[i]].C);
            total = unchecked(total + kmers[i].Count);
        }

        ulong nparams = (ulong)((cl - 1) + cl * HammerK + 2 * cl * HammerK);
        return loglik - (double)nparams * Math.Log((double)total) / 2.0;
    }

    private static double HammerLMeans(int l, List<HammerExpanded> kmers, int[] indices, List<HammerCenter> centers, BayesHammerOptions o)
    {
        while (centers.Count < l) centers.Add(new HammerCenter());
        if (centers.Count > l) centers.RemoveRange(l, centers.Count - l);
        if (l == 1)
        {
            centers[0].C = HammerConsensus(kmers, null, 0);
            centers[0].N = kmers.Count;
            Array.Clear(indices);
            return HammerBic(centers, indices, kmers);
        }

        double totalLike = 0;
        if (o.InitialRefine)
        {
            centers[l - 1].C = (int[])kmers[l - 1].S.Clone();
            for (int i = 0; i < kmers.Count; i++)
            {
                int cidx = indices[i];
                uint cdist = kmers[i].HamDist(centers[cidx].C, HammerK);
                uint mdist = kmers[i].HamDist(centers[l - 1].C, cdist);
                if (mdist < cdist)
                {
                    indices[i] = l - 1;
                    cidx = l - 1;
                }

                totalLike += kmers[i].LogL(centers[cidx].C);
            }
        }
        else
        {
            for (int j = 0; j < l; j++) centers[j].C = (int[])kmers[j].S.Clone();
            for (int i = 0; i < kmers.Count; i++)
            {
                uint mdist = HammerK;
                int cidx = 0;
                for (int j = 0; j < l; j++)
                {
                    uint cd = kmers[i].HamDist(centers[j].C, mdist);
                    if (cd < mdist) { mdist = cd; cidx = j; }
                }

                indices[i] = cidx;
                totalLike += kmers[i].LogL(centers[cidx].C);
            }
        }

        bool changed = true, improved = true;
        var loglike = new double[l];
        var dists = new uint[l];
        while (changed && improved)
        {
            changed = false;
            var changedCenter = new bool[l];
            for (int j = 0; j < l; j++) centers[j].N = 0;
            double curlik = 0;
            for (int i = 0; i < kmers.Count; i++)
            {
                int newInd = 0;
                if (o.UseHammingDistance)
                {
                    for (int j = 0; j < l; j++) dists[j] = kmers[i].HamDist(centers[j].C);
                    for (int j = 1; j < l; j++) if (dists[j] < dists[newInd]) newInd = j;
                }
                else
                {
                    for (int j = 0; j < l; j++) loglike[j] = kmers[i].LogL(centers[j].C);
                    for (int j = 1; j < l; j++) if (loglike[j] > loglike[newInd]) newInd = j;
                }

                curlik += loglike[newInd];
                if (indices[i] != newInd)
                {
                    changed = true;
                    changedCenter[indices[i]] = true;
                    changedCenter[newInd] = true;
                    indices[i] = newInd;
                }

                centers[indices[i]].N++;
            }

            improved = curlik > totalLike;
            if (improved) totalLike = curlik;
            for (int j = 0; j < l; j++)
                if (changedCenter[j]) centers[j].C = HammerConsensus(kmers, indices, j);
        }

        for (int j = 0; j < l; j++) centers[j].C = HammerConsensus(kmers, indices, j);
        return HammerBic(centers, indices, kmers);
    }

    private static void HammerSubclusterSingle(HammerData data, List<int> block, BayesHammerOptions o, List<List<int>> vec, ref int newKmers)
    {
        int orig = block.Count;
        if (orig == 0) return;
        uint cntthr = Math.Max(10u, data.Stat(block[0]).Count / 10);
        int maxcls = 0;
        foreach (int b in block) if (data.Stat(b).Count > cntthr) maxcls++;
        int maxgcnt = 0;
        foreach (int b in block)
        {
            float cq = 1 - data.Stat(b).TotalQual;
            if ((double)cq > o.SingletonThreshold || (o.UseCorrectThreshold && (double)cq > o.CorrectThreshold)) maxgcnt++;
        }

        maxcls = Math.Min(maxcls, maxgcnt) + 1;
        var kmers = new List<HammerExpanded>(orig);
        foreach (int b in block) kmers.Add(new HammerExpanded(data.Kmer(b), data.Stat(b)));
        double bestLike = double.NegativeInfinity;
        List<HammerCenter> bestCenters = new();
        var indices = new int[orig];
        var bestIndices = new int[orig];
        int maxL = o.HammerMode ? 1 : orig;
        var centers = new List<HammerCenter>();
        for (int l = 1; l <= maxL; l++)
        {
            double cur = HammerLMeans(l, kmers, indices, centers, o);
            if (cur > bestLike)
            {
                bestLike = cur;
                bestCenters = centers.Select(c => c.Copy()).ToList();
                Array.Copy(indices, bestIndices, orig);
            }
            else if (l >= maxcls)
                break;
        }

        const int NoCenter = -1;
        var cic = new int[bestCenters.Count];
        Array.Fill(cic, NoCenter);
        for (int i = 0; i < orig; i++)
            if (kmers[i].HamDist(bestCenters[bestIndices[i]].C) == 0) cic[bestIndices[i]] = i;

        bool found = true;
        while (found)
        {
            found = false;
            for (int k = 0; k < bestCenters.Count; k++)
            {
                if (found) break;
                if (bestCenters[k].N == 0) continue;
                if (cic[k] != NoCenter) continue;
                for (int s = 0; s < bestCenters.Count; s++)
                {
                    if (s == k || cic[s] == NoCenter) continue;
                    int dist = 0;
                    for (int i = 0; i < HammerK; i++) if (bestCenters[k].C[i] != bestCenters[s].C[i]) dist++;
                    if (dist == 0)
                    {
                        for (int i = 0; i < orig; i++)
                            if (indices[i] == k) { indices[i] = s; bestCenters[s].N++; }
                        bestCenters[k].N = 0;
                        found = true;
                        break;
                    }
                }
            }
        }

        for (int k = 0; k < bestCenters.Count; k++)
        {
            if (bestCenters[k].N == 0) continue;
            var v = new List<int>();
            if (bestCenters[k].N == 1)
            {
                for (int i = 0; i < orig; i++)
                    if (indices[i] == k) { v.Add(block[i]); break; }
            }
            else
            {
                for (int i = 0; i < orig; i++)
                {
                    if (bestIndices[i] != k) continue;
                    if (cic[k] == i) v.Insert(0, block[i]);
                    else v.Add(block[i]);
                }

                if (cic[k] == NoCenter)
                {
                    ulong nk = 0;
                    foreach (int d in bestCenters[k].C) nk = (nk << 2) | (uint)d;
                    int ni = data.Idx(nk);
                    if (ni == -1)
                    {
                        ni = data.PushBack(nk, new HammerStat { Good = true });
                        newKmers++;
                    }

                    v.Insert(0, ni);
                }
            }

            vec.Add(v);
        }
    }

    private static void HammerProcessCluster(HammerData data, List<int> cls, BayesHammerOptions o, ref int newKmers)
    {
        if (cls.Count == 1)
        {
            var s = data.Stat(cls[0]);
            float q = 1 - s.TotalQual;
            if ((double)q > o.SingletonThreshold) s.Good = true;
            else s.Good = o.UseCorrectThreshold && (double)q > o.CorrectThreshold;
            return;
        }

        var blocks = new List<List<int>>();
        HammerSubclusterSingle(data, cls, o, blocks, ref newKmers);
        foreach (var cb in blocks)
        {
            if (cb.Count == 0) continue;
            var center = data.Stat(cb[0]);
            double cq = 1 - center.TotalQual;
            double clq = 1;
            if (cb.Count > 1)
            {
                for (int j = 1; j < cb.Count; j++) clq *= data.Stat(cb[j]).TotalQual;
                clq = 1 - clq;
            }

            if ((cq > o.SingletonThreshold && clq > o.NonSingletonThreshold) || o.HammerMode) center.Good = true;
            else center.Good = o.UseCorrectThreshold && cq > o.CorrectThreshold;
        }
    }

    private static List<List<int>> HammerHammingClusters(HammerData data, BayesHammerKmerOrder order)
    {
        int n = data.Kmers.Length;
        var uf = new HammerDsu(n);
        // The neighbour look-ups only read the index: they are done in parallel for a block of k-mers, the unions afterwards in the k-mer order
        const int Block = 64 * 1024, Neighbours = 3 * HammerK;
        var found = new (int Forward, int Reverse)[Math.Min(n, Block) * Neighbours];
        var count = new int[Math.Min(n, Block)];
        var reverse = new int[count.Length];
        for (int start = 0; start < n;)
        {
            int first = start, end = Math.Min(start + Block, n);
            Parallel.For(first, end, idx =>
            {
                int at = idx - first;
                count[at] = 0;
                ulong kmer = data.Kmers[idx], kr = HammerRc(kmer);
                if (order == BayesHammerKmerOrder.SpadesIndex ? HammerHash(kmer) > HammerHash(kr) : kmer > kr) return;
                int rckidx = -1;
                for (int k = 0; k < HammerK; k++)
                {
                    int shift = 2 * (HammerK - 1 - k);
                    int c = (int)((kmer >> shift) & 3);
                    for (int nc = 0; nc < 4; nc++)
                    {
                        if (nc == c) continue;
                        ulong cand = (kmer & ~(3UL << shift)) | ((ulong)nc << shift);
                        int cidx = data.Idx(cand);
                        if (cidx == -1) continue;
                        if (rckidx == -1) rckidx = data.Idx(kr);
                        found[at * Neighbours + count[at]++] = (cidx, data.Idx(HammerRc(cand)));
                    }
                }

                reverse[at] = rckidx;
            });

            for (int idx = start; idx < end; idx++)
            {
                int at = idx - start;
                for (int j = 0; j < count[at]; j++)
                {
                    var (cidx, rccidx) = found[at * Neighbours + j];
                    if (uf.RootAux(idx) != 3 && uf.RootAux(cidx) != 3)
                    {
                        uf.Unite(idx, cidx);
                        uf.Unite(reverse[at], rccidx);
                    }
                }
            }

            for (int idx = start; idx < end; idx++)
            {
                if (uf.SetSize(idx) < 2500) continue;
                if (uf.RootAux(idx) != 3) uf.SetRootAux(idx, 3);
            }

            start = end;
        }

        // the clusters in ascending order of their root, the members ascending
        var root = new int[n];
        var size = new int[n];
        for (int x = 0; x < n; x++)
        {
            root[x] = uf.Find(x);
            size[root[x]]++;
        }

        var lists = new List<int>[n];
        for (int x = 0; x < n; x++)
            (lists[root[x]] ??= new List<int>(size[root[x]])).Add(x);
        return lists.Where(l => l != null).ToList();
    }

    /// <summary>Per read that the expander looks at (at least k nucleotides after trimming): the index of the k-mer starting at every position, else -1. The reads and the index do not change between the expansion rounds.</summary>
    private static int[]?[] HammerReadKmers(HammerData data, List<HammerRead> reads, BayesHammerOptions o)
    {
        var result = new int[]?[reads.Count];
        Parallel.For(0, reads.Count, () => new List<(ulong Kmer, int Pos, double Prob)>(), (r, _, kmers) =>
        {
            var rr = reads[r].Clone();
            int sz = rr.Trim(o.TrimQuality);
            if (sz < HammerK) return kmers;
            var kidx = new int[sz];
            Array.Fill(kidx, -1);
            HammerKmers(rr.Seq, rr.Qual, kmers);
            foreach (var (kmer, pos, _) in kmers)
            {
                int idx = data.Idx(kmer);
                if (idx != -1) kidx[pos - 1] = idx;
            }

            result[r] = kidx;
            return kmers;
        }, _ => { });
        return result;
    }

    /// <summary>One expansion round, read by read in order (a k-mer marked good by a read counts for the following reads).</summary>
    private static int HammerExpand(HammerData data, int[]?[] readKmers)
    {
        int changed = 0;
        foreach (var kidx in readKmers)
        {
            if (kidx == null) continue;
            // every position must be covered by a good k-mer
            int covered = 0;
            for (int j = 0; j < kidx.Length && j <= covered; j++)
            {
                if (kidx[j] != -1 && data.Stats[kidx[j]].Good) covered = j + HammerK;
            }

            if (covered < kidx.Length) continue;
            foreach (int idx in kidx)
            {
                if (idx == -1) continue;
                var st = data.Stats[idx];
                if (!st.Good) { changed++; st.Good = true; }
            }
        }

        return changed;
    }

    /// <summary>The k-mer statistics of <c>FillKMerData</c>. Chunk by chunk the occurrences are extracted in parallel and then merged in parallel, every k-mer by one thread and in read order.</summary>
    private static void HammerFill(HammerData data, List<HammerRead> reads, BayesHammerOptions o)
    {
        const int Chunk = 8192;
        int partitions = Math.Max(1, Math.Min(64, Environment.ProcessorCount));
        var trimmed = new HammerRead[Math.Min(Chunk, reads.Count)];
        var found = new List<(int Forward, int Reverse, int Start, float Prob)>[trimmed.Length];
        for (int i = 0; i < found.Length; i++) found[i] = new();
        for (int start = 0; start < reads.Count; start += Chunk)
        {
            int first = start, length = Math.Min(Chunk, reads.Count - start);
            Parallel.For(0, length, () => new List<(ulong Kmer, int Pos, double Prob)>(), (i, _, kmers) =>
            {
                found[i].Clear();
                var rr = reads[first + i].Clone();
                trimmed[i] = rr;
                if (rr.Trim(o.TrimQuality) < HammerK) return kmers;
                HammerKmers(rr.Seq, rr.Qual, kmers);
                foreach (var (kmer, pos, cp) in kmers)
                    found[i].Add((data.Idx(kmer), data.Idx(HammerRc(kmer)), pos - 1, (float)(1 - cp)));
                return kmers;
            }, _ => { });

            Parallel.For(0, partitions, part =>
            {
                for (int i = 0; i < length; i++)
                {
                    int[] qual = trimmed[i].Qual;
                    foreach (var (forward, reverse, at, prob) in found[i])
                    {
                        if (forward != -1 && forward % partitions == part) HammerMerge(data.Stats[forward], qual, at, false, prob);
                        if (reverse != -1 && reverse % partitions == part) HammerMerge(data.Stats[reverse], qual, at, true, prob);
                    }
                }
            });
        }
    }

    private sealed class HammerState
    {
        public int Pos;
        public string S;
        public double Pen;
        public ulong Last;
        public ushort[] CPos;
        public HammerState(int pos, string s, double pen, ulong last, ushort[] cpos) { Pos = pos; S = s; Pen = pen; Last = last; CPos = cpos; }
    }

    /// <summary>Penalty of extending by a k-mer that is in the index: 0 if solid, else 1 (quality ≥ 20) or 2.</summary>
    private static double HammerExtensionPenalty(bool good, int quality)
    {
        if (good) return 0.0;
        return quality >= 20 ? 1.0 : 2.0;
    }

    private static double HammerSubstitutionPenalty(int quality) => quality >= 20 ? 5.0 : 1.0;

    private static bool HammerStateLess(HammerState a, HammerState b) => a.Pen < b.Pen || (a.Pen == b.Pen && a.Pos < b.Pos);

    private static void HammerPush(List<HammerState> h, HammerState x)
    {
        h.Add(x);
        LibstdcxxSort.PushHeap(h, HammerStateLess);
    }

    private static void HammerPop(List<HammerState> h)
    {
        LibstdcxxSort.PopHeap(h, HammerStateLess);
        h.RemoveAt(h.Count - 1);
    }

    private static void HammerFlush(List<HammerState> corr, List<HammerState> cand, long sizeLimit)
    {
        if (cand.Count == 0) return;
        if (corr.Count > sizeLimit)
            HammerPush(corr, cand[0]);
        else
            while (cand.Count > 0)
            {
                HammerPush(corr, cand[0]);
                HammerPop(cand);
            }

        cand.Clear();
    }

    private static string HammerCorrectRight(HammerData data, string seq, int[] qual, int rightPos, long[] ctr)
    {
        int n = seq.Length;
        var corr = new List<HammerState>();
        var cand = new List<HammerState>();
        long sizeThr = (long)(100 * Math.Log2(n - rightPos)) + 1;
        double penThr = -(double)(n - rightPos) * 15.0 / 100;
        const int posThr = 8;
        HammerPush(corr, new HammerState(rightPos, seq, 0.0, HammerEncode(seq, rightPos - HammerK + 1), NewCPos()));
        while (corr.Count > 0)
        {
            var cur = corr[0];
            HammerPop(corr);
            int pos = cur.Pos + 1;
            if (pos == n) return cur.S;
            char c = cur.S[pos];
            bool extended = false;
            if (HammerIsNucl(c))
            {
                ulong last = HammerShift(cur.Last, HammerDig(c));
                int idx = data.Idx(last);
                if (idx != -1)
                {
                    var kd = data.Stats[idx];
                    HammerPush(cand, new HammerState(pos, cur.S, cur.Pen - HammerExtensionPenalty(kd.Good, qual[pos]), last, NewCPos()));
                    if (kd.Good && qual[pos] >= 20) extended = true;
                }
                else
                    HammerPush(cand, new HammerState(pos, cur.S, cur.Pen - (qual[pos] >= 20 ? 2.0 : 3.0), last, NewCPos()));
            }

            if (extended) { HammerFlush(corr, cand, sizeThr); continue; }
            if (cur.Pen < penThr) { HammerFlush(corr, cand, sizeThr); continue; }
            if (unchecked((ulong)pos - cur.CPos[0]) < posThr) { HammerFlush(corr, cand, sizeThr); continue; }
            var cpos = new ushort[4];
            Array.Copy(cur.CPos, 1, cpos, 0, 3);
            cpos[3] = unchecked((ushort)pos);
            for (int cc = 0; cc < 4; cc++)
            {
                char ncc = "ACGT"[cc];
                if (c == ncc) continue;
                ulong last = HammerShift(cur.Last, cc);
                int idx = data.Idx(last);
                if (idx == -1) continue;
                if (data.Stats[idx].Good)
                {
                    var arr = cur.S.ToCharArray();
                    arr[pos] = ncc;
                    double pen = cur.Pen - (HammerIsNucl(c) ? HammerSubstitutionPenalty(qual[pos]) : 0.0);
                    HammerPush(cand, new HammerState(pos, new string(arr), pen, last, (ushort[])cpos.Clone()));
                }
            }

            HammerFlush(corr, cand, sizeThr);
        }

        ctr[0] += n - rightPos;
        return seq;

        static ushort[] NewCPos() => new ushort[] { 0xFFFF, 0xFFFF, 0xFFFF, 0xFFFF };
    }

    /// <summary>ctr = {uncorrected, total, changedReads, changedNucleotides}.</summary>
    private static bool HammerCorrectOne(HammerData data, HammerRead rd, long[] ctr)
    {
        string seq = rd.Seq;
        int[] qual = rd.Qual;
        int n = seq.Length;
        ulong lleft = ulong.MaxValue, lright = ulong.MaxValue;
        ulong solid = 0, left = 0, right = 0;
        foreach (var (kmer, pos, _) in HammerKmers(seq, qual))
        {
            ulong rp = (ulong)(pos - 1);
            int idx = data.Idx(kmer);
            if (idx != -1 && data.Stats[idx].Good)
            {
                if (rp != unchecked(right - HammerK + 2)) { left = rp; right = left + HammerK - 1; }
                else right++;
                if (right - left + 1 > solid) { lleft = left; lright = right; solid = right - left + 1; }
            }
        }

        ctr[1] += n;
        if (solid != 0 && solid != (ulong)n)
        {
            string newseq = HammerCorrectRight(data, seq, qual, (int)lright, ctr);
            var rq = (int[])qual.Clone();
            Array.Reverse(rq);
            newseq = HammerRevComp(HammerCorrectRight(data, HammerRevComp(newseq), rq, n - 1 - (int)lleft, ctr));
            int corrected = 0;
            for (int i = 0; i < n; i++) if (seq[i] != newseq[i]) corrected++;
            if (corrected > 0) { ctr[2]++; ctr[3] += corrected; }
            rd.Seq = newseq;
            return true;
        }

        return solid == (ulong)n;
    }

    private static List<HammerRead> HammerMakeReads(IReadOnlyList<string> reads, IReadOnlyList<string?>? quals, int offset, BayesHammerOptions o, string name)
    {
        if (quals != null && quals.Count != reads.Count)
            throw new ArgumentException("The number of quality strings must equal the number of reads.", name);
        var res = new List<HammerRead>(reads.Count);
        for (int i = 0; i < reads.Count; i++)
        {
            string raw = reads[i] ?? string.Empty;
            var sb = new char[raw.Length];
            for (int j = 0; j < raw.Length; j++)
            {
                char c = SequenceCase.ToUpperAscii(raw[j]);
                sb[j] = c is 'A' or 'C' or 'G' or 'T' ? c : 'N';
            }

            var q = new int[raw.Length];
            string? qs = quals?[i];
            if (qs == null)
                Array.Fill(q, o.DefaultQuality);
            else
            {
                if (qs.Length != raw.Length)
                    throw new ArgumentException($"Quality string {i} has length {qs.Length}, the read has {raw.Length}.", name);
                for (int j = 0; j < qs.Length; j++)
                {
                    int v = qs[j] - offset;
                    if (v < 0 || v > 93)
                        throw new ArgumentException($"Quality character {j} of read {i} is outside Phred 0..93 for offset {offset}.", name);
                    q[j] = v;
                }
            }

            res.Add(new HammerRead(new string(sb), q));
        }

        return res;
    }

    private static int HammerDetermineOffset(IReadOnlyList<string?>? quals)
    {
        if (quals == null || quals.All(q => q == null)) return -2;
        int count = 0;
        foreach (string? q in quals)
        {
            if (q == null) continue;
            if (count++ >= 10000) break;
            foreach (char ch in q)
            {
                if (ch < ';') return 33;
                if (ch > 'K') return 64;
            }
        }

        return -1;
    }

    private static BayesHammerResult CorrectReadsBayesHammerLibrary(
        IReadOnlyList<string> leftReads, IReadOnlyList<string?>? leftQ, IReadOnlyList<string> rightReads, IReadOnlyList<string?>? rightQ,
        IReadOnlyList<string> singleReads, IReadOnlyList<string?>? singleQ, BayesHammerOptions? options)
        => CorrectLibraries(new[] { new BayesHammerLibrary(leftReads, leftQ, rightReads, rightQ, singleReads, singleQ) }, options)[0];

    /// <summary>
    /// BayesHammer over several libraries (<c>spades.py --pe1-* --pe2-* -s ...</c>): the k-mer index, the Hamming components, the subclusters and the expansion are
    /// built once over the reads of EVERY library (<c>hammer/main.cpp</c>: one <c>KMerData</c> over <c>Globals::input_filenames</c>), so a k-mer seen in one library supports the correction
    /// of another; the correction, the pair/unpaired bookkeeping and the iterations then run per library file. The quality offset is detected from the first library that has reads.
    /// </summary>
    /// <returns>One result per input library (same order); each carries the statistics of the whole run.</returns>
    public static IReadOnlyList<BayesHammerResult> CorrectReadsBayesHammerLibraries(IReadOnlyList<BayesHammerLibrary> libraries, BayesHammerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        foreach (var lib in libraries)
        {
            ArgumentNullException.ThrowIfNull(lib);
            ArgumentNullException.ThrowIfNull(lib.LeftReads);
            ArgumentNullException.ThrowIfNull(lib.RightReads);
            if (lib.LeftReads.Count != lib.RightReads.Count)
                throw new ArgumentException("Pair of read files contain unequal amount of reads.", nameof(libraries));
        }

        return CorrectLibraries(libraries, options);
    }

    private sealed class HammerLibState
    {
        public List<HammerRead> Left = new(), Right = new(), Single = new(), Merged = new();
        public List<int> LeftIdx = new();
    }

    private static IReadOnlyList<BayesHammerResult> CorrectLibraries(IReadOnlyList<BayesHammerLibrary> libraries, BayesHammerOptions? options)
    {
        var o = options ?? new BayesHammerOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(o.TrimQuality);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaxIterations, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(o.ExpandMaxIterations);
        if (o.DefaultQuality < 0 || o.DefaultQuality > 93)
            throw new ArgumentException("DefaultQuality must be within Phred 0..93.", nameof(options));
        if (double.IsNaN(o.SingletonThreshold) || double.IsNaN(o.NonSingletonThreshold) || double.IsNaN(o.CorrectThreshold))
            throw new ArgumentException("Thresholds must not be NaN.", nameof(options));
        if (!Enum.IsDefined(o.KmerOrder))
            throw new ArgumentOutOfRangeException(nameof(options), o.KmerOrder, "Unknown k-mer order.");

        int offset;
        if (o.QualityOffset.HasValue)
        {
            offset = o.QualityOffset.Value;
            if (offset < 0 || offset > 255) throw new ArgumentException("QualityOffset must be within 0..255.", nameof(options));
        }
        else
        {
            // the offset of the first library with reads (its first file: left mates, else single reads)
            var firstLib = libraries.FirstOrDefault(l => l.LeftReads.Count > 0 || (l.MergedReads?.Count ?? 0) > 0 || (l.SingleReads?.Count ?? 0) > 0);
            IReadOnlyList<string?>? first = null;
            if (firstLib is not null)
            {
                var unpaired = (firstLib.MergedReads?.Count ?? 0) > 0 ? firstLib.MergedQualities : firstLib.SingleQualities;
                first = firstLib.LeftReads.Count > 0 ? firstLib.LeftQualities : unpaired;
            }
            offset = HammerDetermineOffset(first);
            if (offset == -1) throw new ArgumentException("Failed to determine the PHRED offset; specify QualityOffset.", nameof(options));
            if (offset == -2) offset = 33;
        }

        var libs = new List<HammerLibState>();
        foreach (var l in libraries)
        {
            var st = new HammerLibState
            {
                Left = HammerMakeReads(l.LeftReads, l.LeftQualities, offset, o, nameof(l.LeftQualities)),
                Right = HammerMakeReads(l.RightReads, l.RightQualities, offset, o, nameof(l.RightQualities)),
                Single = HammerMakeReads(l.SingleReads ?? Array.Empty<string>(), l.SingleQualities, offset, o, nameof(l.SingleQualities)),
                Merged = HammerMakeReads(l.MergedReads ?? Array.Empty<string>(), l.MergedQualities, offset, o, nameof(l.MergedQualities)),
            };
            st.LeftIdx = Enumerable.Range(0, st.Left.Count).ToList();
            libs.Add(st);
        }

        BayesHammerStatistics stats = new(0, 0, 0, 0, 0, 0, 0, 0, 0);
        for (int it = 0; it < o.MaxIterations; it++)
        {
            if (it > 0)
            {
                foreach (var l in libs)
                {
                    l.Left = l.Left.Select(r => r.Reread()).ToList();
                    l.Right = l.Right.Select(r => r.Reread()).ToList();
                    l.Single = l.Single.Select(r => r.Reread()).ToList();
                    l.Merged = l.Merged.Select(r => r.Reread()).ToList();
                }
            }

            var flat = new List<HammerRead>();
            foreach (var l in libs) { flat.AddRange(l.Left); flat.AddRange(l.Right); flat.AddRange(l.Merged); flat.AddRange(l.Single); }        // dataset.reads() order
            // BuildKMerIndex
            ulong[] sorted;
            if (o.FilterSingletons)
            {
                sorted = HammerNonSingletons(flat, o).ToArray();
            }
            else
            {
                var distinct = new HammerTable(1 << 16);
                var kmers = new List<(ulong Kmer, int Pos, double Prob)>();
                foreach (var r in flat)
                {
                    var rr = r.Clone();
                    if (rr.Trim(o.TrimQuality) < HammerK) continue;
                    HammerKmers(rr.Seq, rr.Qual, kmers);
                    foreach (var (kmer, _, _) in kmers)
                    {
                        distinct.Set(kmer, 0);
                        distinct.Set(HammerRc(kmer), 0);
                    }
                }

                sorted = distinct.Keys();
            }

            Array.Sort(sorted);
            var data = new HammerData(o.KmerOrder == BayesHammerKmerOrder.SpadesIndex ? HammerIndexOrder(sorted) : sorted);

            HammerFill(data, flat, o);

            foreach (var st in data.Stats) st.Good = false;

            // Hamming clusters + Bayesian subclustering
            int newKmers = 0;
            var clusters = HammerHammingClusters(data, o.KmerOrder);
            // each cluster only touches its own k-mers
            Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(clusters, loadBalance: true), () => 0, (cls, _, added) =>
            {
                LibstdcxxSort.Sort(cls, (a, b) => data.Stat(a).Count > data.Stat(b).Count);
                HammerProcessCluster(data, cls, o, ref added);
                return added;
            }, added => Interlocked.Add(ref newKmers, added));

            // Expander
            int expIters = 0;
            var readKmers = o.ExpandMaxIterations > 0 ? HammerReadKmers(data, flat, o) : Array.Empty<int[]?>();
            for (int e = 0; e < o.ExpandMaxIterations; e++)
            {
                int ch = HammerExpand(data, readKmers);
                expIters++;
                if (ch < 10) break;
            }

            int solidCount = data.Stats.Count(s => s.Good);
            var ctr = new long[4];
            // the reads are corrected independently (the k-mer data is only read)
            (bool Ok, HammerRead Read)[] Run(List<HammerRead> lst)
            {
                var res = new (bool, HammerRead)[lst.Count];
                Parallel.For(0, lst.Count, () => new long[4], (i, _, local) =>
                {
                    var rr = lst[i].Clone();
                    rr.Trim(o.TrimQuality);
                    bool ok = rr.Seq.Length >= HammerK && HammerCorrectOne(data, rr, local);
                    res[i] = (ok, rr);
                    return local;
                }, local =>
                {
                    lock (ctr)
                        for (int j = 0; j < ctr.Length; j++) ctr[j] += local[j];
                });
                return res;
            }

            foreach (var l in libs)
            {
                var lres = Run(l.Left);
                var rres = Run(l.Right);
                var newLeft = new List<HammerRead>();
                var newRight = new List<HammerRead>();
                var unp = new List<HammerRead>();
                var newIdx = new List<int>();
                for (int i = 0; i < lres.Length; i++)
                {
                    if (lres[i].Ok && rres[i].Ok)
                    {
                        newLeft.Add(lres[i].Read);
                        newRight.Add(rres[i].Read);
                        newIdx.Add(l.LeftIdx[i]);
                    }
                    else
                    {
                        if (lres[i].Ok) unp.Add(lres[i].Read);
                        if (rres[i].Ok) unp.Add(rres[i].Read);
                    }
                }

                l.Merged = Run(l.Merged).Where(x => x.Ok).Select(x => x.Read).ToList();
                var sres = Run(l.Single).Where(x => x.Ok).Select(x => x.Read).ToList();
                l.Left = newLeft;
                l.Right = newRight;
                l.LeftIdx = newIdx;
                l.Single = unp.Concat(sres).ToList();
            }

            stats = new BayesHammerStatistics(sorted.Length, solidCount, newKmers, expIters, ctr[2], ctr[3], ctr[0], ctr[1], it + 1);
            if (ctr[2] < 1) break;
        }

        return libs.Select(l => new BayesHammerResult(l.Left.Select(r => r.Seq).ToList(), l.Right.Select(r => r.Seq).ToList(),
            l.Single.Select(r => r.Seq).ToList(), l.LeftIdx, stats)
        {
            PaddedLeftReads = l.Left.Select(r => r.Padded()).ToList(),
            PaddedRightReads = l.Right.Select(r => r.Padded()).ToList(),
            PaddedSingleReads = l.Single.Select(r => r.Padded()).ToList(),
            PaddedLeftQualities = l.Left.Select(r => r.PaddedQuality(offset)).ToList(),
            PaddedRightQualities = l.Right.Select(r => r.PaddedQuality(offset)).ToList(),
            PaddedSingleQualities = l.Single.Select(r => r.PaddedQuality(offset)).ToList(),
            MergedReads = l.Merged.Select(r => r.Seq).ToList(),
            PaddedMergedReads = l.Merged.Select(r => r.Padded()).ToList(),
            PaddedMergedQualities = l.Merged.Select(r => r.PaddedQuality(offset)).ToList(),
        }).ToList();
    }

    /// <summary>Adds one occurrence: the qualities of the k nucleotides from <paramref name="start"/> (6 bits each), reversed for the reverse complement.</summary>
    private static void HammerMerge(HammerStat lhs, int[] qual, int start, bool reversed, float prob)
    {
        lhs.Count++;
        lhs.TotalQual *= prob;
        for (int i = 0; i < HammerK; i++)
        {
            int q = qual[start + (reversed ? HammerK - 1 - i : i)] & 63;
            lhs.Qual[i] = (byte)Math.Min(63, lhs.Qual[i] + q);
        }
    }

    #endregion
}
