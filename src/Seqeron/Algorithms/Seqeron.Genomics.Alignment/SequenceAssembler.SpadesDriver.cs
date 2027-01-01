namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The assembly mode of <c>spades.py</c> that selects the extra config files of <c>spades_iteration_stage.py</c> (<c>mode_config_mapping</c>): <c>--sc</c> adds <c>mda_mode.info</c>, <c>--isolate</c> adds <c>isolate_mode.info</c>
/// (which is <c>careful_mode.info</c> and <c>--only-assembler</c>). <c>--corona</c> is <see cref="RnaViral"/> and <c>--bio</c> is <see cref="Meta"/> followed by the HMM stage (<see cref="SequenceAssembler.AssembleDeBruijnSpadesHmm"/>).
/// </summary>
public enum SpadesAssemblyMode
{
    /// <summary>No mode option: the base <c>simplification.info</c> / <c>pe_params.info</c> (the previous behaviour of this port).</summary>
    Default = 0,

    /// <summary><c>--sc</c> (MDA single-cell data): <c>mda_mode.info</c> (tip clipper, EC remover, final tip clipper / bulge remover, relative-coverage component remover, complex bulge remover, hidden EC remover and
    /// topology simplification switched on, initial cleaning of the main conditions off) and its <c>de</c> / <c>pe</c> parameters; <c>--sc --careful</c> adds <c>careful_mda_mode.info</c>. The default k list stays <c>21,33,55</c> (<c>auto_K_allowed</c> is false).</summary>
    SingleCell = 1,

    /// <summary><c>--isolate</c> (high-coverage isolate / multi-cell data): <c>isolate_mode.info</c> = <c>careful_mode.info</c> without the mismatch corrector; implies <c>--only-assembler</c> (this port's assembler never runs BayesHammer on its own).</summary>
    Isolate = 2,

    /// <summary><c>--plasmid</c> (plasmidSPAdes): <c>plasmid_mode.info</c>: the plasmid k list, the <c>ChromosomeRemoval</c> stage after the simplification of the last k and the plasmid rules of
    /// path extension (<see cref="SequenceAssembler.AssembleDeBruijnSpadesPlasmid"/>, which also returns the <c>_component_N</c> contig names).</summary>
    Plasmid = 3,

    /// <summary><c>--meta</c> (metaSPAdes): <c>mda_mode.info</c> then <c>meta_mode.info</c>; k list 21,33,55; no k-mer coverage model; the meta simplification (preliminary and main), two-step repeat resolution
    /// (the first-phase contigs feed the second), and the meta pair-info / path-extension parameters. Input: exactly one paired-end library, optionally one PacBio or Nanopore library; no <c>--careful</c> / <c>--cov-cutoff</c>.</summary>
    Meta = 4,

    /// <summary><c>--rna</c> (rnaSPAdes): <c>mda_mode.info</c> then <c>rna_mode.info</c>; k list from the read length (<see cref="SequenceAssembler.SpadesRnaAutoKSizes"/>); no BayesHammer and no k-mer coverage model;
    /// the poly-A/T removers, the RNA simplification and the multi-path isoform extension (<see cref="SequenceAssembler.AssembleDeBruijnSpadesRna"/> also returns the gene / isoform names, the filtered
    /// transcript sets and takes <c>--ss</c>). Input: paired-end and unpaired reads, trusted / untrusted contigs; no mate pairs and no <c>--careful</c>.</summary>
    Rna = 5,

    /// <summary><c>--rnaviral</c> (rnaviralSPAdes, viral assembly from RNA-seq): <c>mda_mode.info</c> + <c>meta_mode.info</c> + <c>rnaviral_mode.info</c> (<c>two_step_rr false</c>, <c>subspecies_br</c> with
    /// <c>min_identity</c> 0.9, <c>final_br</c> off); the RNA initial cleaning followed by the ordinary one; k list from the read length (<see cref="SequenceAssembler.SpadesRnaViralAutoKSizes"/>);
    /// no BayesHammer, no k-mer coverage model; the meta pair-info / distance-estimation / path-extension parameters, single reads used. No <c>--careful</c> / <c>--cov-cutoff</c>.</summary>
    RnaViral = 6,

    /// <summary><c>--truseq</c> (moleculo / TruSeq barcode assemblies): <c>moleculo_mode.info</c> (tip clipper, low-coverage bulge and erroneous-connection removers, relative-coverage component remover,
    /// complex bulge remover, hidden EC remover) and its <c>pe</c> parameters with the long-edge paired-end extender; k list 21,33,45,55 (77, 99, 127 by read length); <c>--only-assembler</c>.
    /// The result is that of the assembly stages: the TruSeq post-processing of <c>spades.py</c> 3.15.5 cannot run (it needs a file no stage writes).</summary>
    Moleculo = 7,

    /// <summary><c>--metaplasmid</c> (metaplasmidSPAdes): the metaSPAdes configuration with <c>plasmid_mode.info</c> and <c>metaplasmid_mode.info</c>; circular sequences collected while the coverage cutoff rises
    /// (<see cref="SequenceAssembler.AssembleDeBruijnSpadesMetaPlasmid"/>, which also returns the records and their names).</summary>
    MetaPlasmid = 8,

    /// <summary><c>--metaviral</c> (metaviralSPAdes): as <see cref="MetaPlasmid"/> with <c>metaviral_mode.info</c> (<c>subspecies_br</c> at <c>min_identity</c> 0.7, linear and linear-with-repeat sequences).</summary>
    MetaViral = 9,

    /// <summary><c>--large-genome</c> (hidden option of <c>spades.py</c>): <c>large_genome_mode.info</c> only sets <c>scaffolding_mode old_pe_2015</c>, the value <c>pe_params.info</c> already has, so the
    /// assembly stages equal <see cref="Default"/>; BayesHammer runs with <c>count_filter_singletons</c> (<c>options_parser.py</c>), as with <c>--meta</c>. Not combinable with another mode.</summary>
    LargeGenome = 10,
}

/// <summary>The <c>--cov-cutoff</c> option of <c>spades.py</c>: <c>off</c> (default), <c>auto</c> (the low threshold of the k-mer coverage model) or a positive coverage value.</summary>
public readonly record struct SpadesCoverageCutoff
{
    private SpadesCoverageCutoff(bool enabled, double value) { Enabled = enabled; Value = value; }

    /// <summary><c>--cov-cutoff off</c> (default): <c>use_coverage_threshold false</c>.</summary>
    public static SpadesCoverageCutoff Off => default;

    /// <summary><c>--cov-cutoff auto</c>: <c>use_coverage_threshold true</c>, <c>coverage_threshold 0.0</c> (the trusted bound of the coverage model is used when it converged).</summary>
    public static SpadesCoverageCutoff Auto => new(true, 0.0);

    /// <summary><c>--cov-cutoff X</c>: every edge with coverage ≤ X is removed after simplification.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="value"/> is not a positive finite number (<c>options_parser.cov_cutoff</c>: "should be a positive float number, or 'auto', or 'off'").</exception>
    public static SpadesCoverageCutoff Of(double value)
    {
        if (!(value > 0.0) || double.IsInfinity(value))
            throw new ArgumentOutOfRangeException(nameof(value), value, "The coverage cutoff must be a positive float number (or 'auto', or 'off').");
        return new SpadesCoverageCutoff(true, value);
    }

    /// <summary>True for <c>auto</c> and a value.</summary>
    public bool Enabled { get; }

    /// <summary>The <c>coverage_threshold</c> (0 for <c>auto</c> and <c>off</c>).</summary>
    public double Value { get; }

    /// <summary>Parses the command-line value: <c>auto</c>, <c>off</c> or a positive float (invariant culture).</summary>
    /// <exception cref="ArgumentException">Any other text.</exception>
    public static SpadesCoverageCutoff Parse(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        string t = text.Trim();
        if (t == "auto") return Auto;
        if (t == "off") return Off;
        if (double.TryParse(t, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double v) && v > 0.0 && !double.IsInfinity(v))
            return Of(v);
        throw new ArgumentException($"wrong value {text} (should be a positive float number, or 'auto', or 'off')", nameof(text));
    }

    /// <summary><c>prepare_config_spades</c>: <c>use_coverage_threshold</c> / <c>coverage_threshold</c> of <paramref name="options"/>.</summary>
    public SpadesSimplificationOptions ApplyTo(SpadesSimplificationOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        return options with { UseCoverageThreshold = Enabled, CoverageThreshold = Enabled ? Value : options.CoverageThreshold };
    }
}

public static partial class SequenceAssembler
{
    #region SPAdes driver defaults (-k auto, --cov-cutoff, --sc, --isolate, --disable-rr)

    /// <summary>The k lists of <c>options_storage.py</c> (3.15.5).</summary>
    private static readonly int[] SpadesKMersShort = { 21, 33, 55 };
    private static readonly int[] SpadesKMers150 = { 21, 33, 55, 77 };
    private static readonly int[] SpadesKMers250 = { 21, 33, 55, 77, 99, 127 };
    /// <summary><c>enable_truseq_mode</c> replaces the three lists.</summary>
    private static readonly int[] SpadesKMersTruseqShort = { 21, 33, 45, 55 };
    private static readonly int[] SpadesKMersTruseq150 = { 21, 33, 45, 55, 77 };
    private static readonly int[] SpadesKMersTruseq250 = { 21, 33, 45, 55, 77, 99, 127 };

    /// <summary>The number of reads of a file that <c>support.get_max_reads_length</c> inspects (<c>num_checked = 10 ** 4</c>).</summary>
    private const int SpadesReadLengthSample = 10000;

    /// <summary>
    /// The <c>-k auto</c> k list of <c>spades.py</c> (the default when no <c>-k</c> is given): <c>options_storage.K_MERS_SHORT</c> = 21,33,55; with an estimated read length of at least 150 <c>K_MERS_150</c> = 21,33,55,77 and
    /// of at least 250 <c>K_MERS_250</c> = 21,33,55,77,99,127 (<c>auto_K_allowed</c>; <c>--sc</c> keeps the short list); then every k that is not smaller than the read length is dropped
    /// (<c>spades_stage.generateK</c>: <c>RL &lt;= max(K)</c> → <c>k &lt; RL</c>). Verified against the installed <c>spades.py</c> on 40 datasets with read lengths 40-260.
    /// </summary>
    /// <param name="readLength">The estimated maximal read length (<see cref="SpadesEstimatedReadLength"/>).</param>
    /// <param name="singleCell"><c>--sc</c>: the length-dependent long lists are not used.</param>
    /// <returns>Strictly increasing odd k values; empty when every k is ≥ the read length (reads of 21 bases or fewer).</returns>
    public static IReadOnlyList<int> SpadesAutoKSizes(int readLength, bool singleCell = false)
    {
        int[] current = SpadesKMersShort;
        if (!singleCell)
        {
            if (readLength >= 250) current = SpadesKMers250;
            else if (readLength >= 150) current = SpadesKMers150;
        }

        return readLength <= current[^1] ? current.Where(k => k < readLength).ToArray() : current;
    }

    /// <summary>
    /// The <c>-k auto</c> k list of <c>spades.py --rnaviral</c> (<c>spades_stage.generateK_for_rnaviral</c>): the rnaSPAdes pair (<see cref="SpadesRnaAutoKSizes"/>), with 33 (<c>K_MERS_RNA[0]</c>) put in front when
    /// its smallest k is 55 and then 21 when the smallest k is larger than 21.
    /// </summary>
    /// <param name="readLength">The read length of <see cref="SpadesRnaReadLength"/>.</param>
    public static IReadOnlyList<int> SpadesRnaViralAutoKSizes(int readLength)
    {
        var k = SpadesRnaAutoKSizes(readLength).ToList();
        if (k.Min() == SpadesRnaMaxLowerK) k.Insert(0, 33);
        if (k.Min() > 21) k.Insert(0, 21);
        return k;
    }

    /// <summary>The <c>-k auto</c> list of <c>spades.py --truseq</c> (<c>enable_truseq_mode</c>): as <see cref="SpadesAutoKSizes"/> with the lists 21,33,45,55 / …,77 / …,99,127.</summary>
    public static IReadOnlyList<int> SpadesMoleculoAutoKSizes(int readLength)
    {
        int[] current = SpadesKMersTruseqShort;
        if (readLength >= 250) current = SpadesKMersTruseq250;
        else if (readLength >= 150) current = SpadesKMersTruseq150;
        return readLength <= current[^1] ? current.Where(k => k < readLength).ToArray() : current;
    }

    /// <summary>
    /// The k list <c>spades.py</c> actually uses: <paramref name="requested"/> = <c>null</c> is <c>-k auto</c> (<see cref="SpadesAutoKSizes"/>); an explicit list (<c>-k 21,33,55</c>) loses its members that are not
    /// smaller than the read length (<c>generateK</c>), and is sorted.
    /// </summary>
    public static IReadOnlyList<int> SpadesDriverKSizes(IReadOnlyList<int>? requested, int readLength, bool singleCell = false)
    {
        if (requested == null) return SpadesAutoKSizes(readLength, singleCell);
        var sorted = requested.OrderBy(k => k).ToArray();
        return sorted.Length > 0 && readLength <= sorted[^1] ? sorted.Where(k => k < readLength).ToArray() : sorted;
    }

    /// <summary>
    /// The read length <c>spades.py</c> estimates before choosing the k list (<c>support.get_primary_max_reads_length</c>): the maximum over the files of the paired-end, single and high-quality mate-pair libraries of the
    /// longest of the first 10,000 reads of each file; the mate-pair (<c>--mp</c>) libraries are not read, files of merged reads are ignored (<see cref="SpadesPairedLibrary.MergedReadIndices"/>). A library contributes its two mate files (the first mates, the second mates); the reads that belong to no library are one single-read file.
    /// </summary>
    /// <param name="reads">The reads (consecutive mates for a library without explicit pairs).</param>
    /// <param name="libraries">The paired libraries over <paramref name="reads"/> (may be empty or null).</param>
    public static int SpadesEstimatedReadLength(IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary>? libraries = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        int best = 0;
        var inLibrary = new bool[reads.Count];
        int Sample(IEnumerable<int> indices)
        {
            int max = 0;
            foreach (int i in indices.Take(SpadesReadLengthSample))
                max = Math.Max(max, reads[i]?.Length ?? 0);
            return max;
        }

        foreach (var library in libraries ?? Array.Empty<SpadesPairedLibrary>())
        {
            if (library.Type == SpadesLibraryType.SingleReads)
            {
                var own = (library.SingleReadIndices ?? Array.Empty<int>()).Where(i => i >= 0 && i < reads.Count).ToList();
                foreach (int i in own.Concat(library.MergedReadIndices ?? Array.Empty<int>()))
                    if (i >= 0 && i < reads.Count) inLibrary[i] = true;
                best = Math.Max(best, Sample(own));
                continue;
            }

            IEnumerable<(int, int)> pairs = library.Pairs ?? Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1));
            var list = pairs.Where(p => p.Item1 >= 0 && p.Item2 >= 0 && p.Item1 < reads.Count && p.Item2 < reads.Count).ToList();
            foreach (var (a, b) in list) { inLibrary[a] = true; inLibrary[b] = true; }
            // spades_stage.generateK: get_primary_max_reads_length ignores the "merged reads" files
            foreach (int i in library.MergedReadIndices ?? Array.Empty<int>())
                if (i >= 0 && i < reads.Count) inLibrary[i] = true;
            // and reads only the libraries used in the construction (paired-end, single, hq-mate-pairs), not those of --mp
            if (library.Type == SpadesLibraryType.MatePairs)
            {
                foreach (int i in library.SingleReadIndices ?? Array.Empty<int>())
                    if (i >= 0 && i < reads.Count) inLibrary[i] = true;
                continue;
            }

            best = Math.Max(best, Math.Max(Sample(list.Select(p => p.Item1)), Sample(list.Select(p => p.Item2))));
        }

        best = Math.Max(best, Sample(Enumerable.Range(0, reads.Count).Where(i => !inLibrary[i])));
        return best;
    }

    private static IReadOnlyList<int> ResolveSpadesKSizes(IReadOnlyList<int>? kSizes, IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries, SpadesAssemblyMode mode)
    {
        if (kSizes != null) return kSizes;
        // the RNA k lists are derived from the read length and kept as they are: without nucleotides spades-core stops on the first k
        bool rnaList = mode is SpadesAssemblyMode.Rna or SpadesAssemblyMode.RnaViral;
        if (rnaList && reads.Count > 0 && reads.All(r => SpadesLongestValidRead(r).Length == 0))
            throw new ArgumentException(SpadesNoReadLength(0), nameof(reads));
        int readLength = SpadesEstimatedReadLength(reads, libraries);
        // auto_K_allowed is false for --sc and --meta; --rna, --rnaviral and --plasmid have their own k lists
        var auto = mode switch
        {
            SpadesAssemblyMode.Rna => SpadesRnaAutoKSizes(SpadesRnaReadLength(reads, libraries)),
            SpadesAssemblyMode.RnaViral => SpadesRnaViralAutoKSizes(SpadesRnaReadLength(reads, libraries)),
            SpadesAssemblyMode.Plasmid or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral => SpadesPlasmidAutoKSizes(readLength),
            SpadesAssemblyMode.Moleculo => SpadesMoleculoAutoKSizes(readLength),
            _ => SpadesAutoKSizes(readLength, mode is SpadesAssemblyMode.SingleCell or SpadesAssemblyMode.Meta),
        };
        if (auto.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "-k auto: the reads are not longer than the smallest k (21); no k size is left.");
        if (rnaList && auto.Any(k => k < 3))
            throw new ArgumentOutOfRangeException(nameof(reads), "-k auto: the read length is too short for an RNA k size (about half the read length; at least 3 is needed).");
        return auto;
    }

    /// <summary>The effective simplification options of a driver call: the explicit <paramref name="options"/>, else the mode preset; <c>--cov-cutoff</c> is applied on top.</summary>
    private static SpadesSimplificationOptions ResolveSpadesOptions(SpadesSimplificationOptions? options, SpadesAssemblyMode mode, SpadesCoverageCutoff? cutoff, bool careful)
    {
        var resolved = options ?? SpadesSimplificationOptions.ForMode(mode, careful);
        return cutoff is { } c ? c.ApplyTo(resolved) : resolved;
    }

    #endregion
}
