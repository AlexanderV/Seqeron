using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R19d, F1700-F1729) - the cutadapt read-processing pipeline for single-end and paired-end reads: unconditional cutting (-u/-U), --nextseq-trim,
// quality trimming (-q/-Q), adapter removal (-a/-g/-b for read 1, -A/-G/-B for read 2, --pair-adapters), -l, --trim-n, and the filters in cutadapt's order
// (-m, -M, --max-n, --max-ee, --max-aer, --discard-casava, --discard-trimmed / --discard-untrimmed) with --pair-filter any|both|first.
// Source (text of the installed apt package cutadapt 4.4, read only): cutadapt/cli.py PipelineMaker.make (modifier order, `-m`/`-M` length pairs, the untrimmed pair-filter
// override), pipeline.py Pipeline._set_output / PairedEndPipeline (filter order), steps.py PairedEndFilter (pair modes), predicates.py (TooShort, TooLong, TooManyN,
// TooManyExpectedErrors, DiscardTrimmed, DiscardUntrimmed), modifiers.py (UnconditionalCutter, QualityTrimmer, NextseqQualityTrimmer, AdapterCutter, PairedAdapterCutter,
// Shortener, NEndTrimmer). Oracle: tools/review/oracles/B10/cutadapt44_paired_oracle.py (real cutadapt 4.4, outputs and --json read counts).
// Demultiplexing ({name}, {name1}/{name2}), the side outputs and --info-file/--rest-file/--wildcard-file: SequenceAssembler.CutadaptDemux.cs (B10 R25b).
// R26b (F2451-F2453), from the text of cutadapt 5.2: --poly-a (modifiers.py PolyATrimmer, poly-T heads on read 2), --revcomp (ReverseComplementer and
// PairedReverseComplementer), -x/-y (PrefixSuffixAdder), --rename (Renamer / PairedEndRenamer, tokenizer.py), the record-name check of paired input (dnaio 1.2.5
// record_names_match) and the statistics report (SequenceAssembler.CutadaptReport.cs). cutadapt 4.4 differences are opt-in (Cutadapt44Scoring, Cutadapt44Index,
// Cutadapt44PolyA). Oracle: tools/review/oracles/B10/cutadapt44_report_oracle.py.
// R27b (F2550-F2557), from the text of cutadapt v5.2: -L, --length-tag (LengthTagModifier), --strip-suffix (SuffixRemover), -z/--zero-cap (ZeroCapper),
// --discard-casava (CasavaFiltered), --max-aer (TooHighAverageErrorRate), --info-file-paired (PairedInfoFileWriter), expected_errors.h. Options that do not change the
// records and are therefore not modelled: -j/--cores, --buffer-size (runners.py: chunks are written back in input order), --compression-level/-Z, --fasta, --quiet,
// --debug. Oracle: tools/review/oracles/B10/cutadapt_r27b_oracle.py.
public static partial class SequenceAssembler
{
    /// <summary>One sequencing read: name, bases and (for FASTQ) the quality characters.</summary>
    /// <param name="Name">Read name (kept as is; used for the interleaved pairing check).</param>
    /// <param name="Sequence">Bases.</param>
    /// <param name="Quality">Quality characters (same length as <paramref name="Sequence"/>) or <c>null</c> for FASTA.</param>
    public readonly record struct SequencingRead(string Name, string Sequence, string? Quality = null);

    /// <summary>cutadapt <c>--pair-filter</c>: which reads of a pair must meet a filtering criterion for the pair to be discarded.</summary>
    public enum CutadaptPairFilter
    {
        /// <summary>The pair is discarded if any read meets the criterion (default).</summary>
        Any,
        /// <summary>The pair is discarded if both reads meet it.</summary>
        Both,
        /// <summary>The pair is discarded if the first read meets it.</summary>
        First,
    }

    /// <summary>Options of <see cref="RunCutadaptPipeline"/>; <c>*1</c> = read 1 (<c>-a -g -b -m -M -u -q</c>), <c>*2</c> = read 2 (<c>-A -G -B -U -Q</c> and the second part of <c>-m/-M</c>).</summary>
    public sealed record CutadaptPipelineOptions
    {
        /// <summary>Adapters of read 1 (from <see cref="ParseAdapters"/> / <see cref="AdapterSpec"/>).</summary>
        public IReadOnlyList<IAdapterSpec> Adapters1 { get; init; } = Array.Empty<IAdapterSpec>();
        /// <summary>Adapters of read 2 (<c>-A -G -B</c>).</summary>
        public IReadOnlyList<IAdapterSpec> Adapters2 { get; init; } = Array.Empty<IAdapterSpec>();
        /// <summary><c>-e</c>.</summary>
        public double ErrorRate { get; init; } = 0.1;
        /// <summary><c>-O</c>.</summary>
        public int MinOverlap { get; init; } = 3;
        /// <summary><c>--times</c>.</summary>
        public int Times { get; init; } = 1;
        /// <summary><c>--no-indels</c> = false.</summary>
        public bool Indels { get; init; } = true;
        /// <summary><c>-N</c> = false.</summary>
        public bool AdapterWildcards { get; init; } = true;
        /// <summary><c>--match-read-wildcards</c>.</summary>
        public bool ReadWildcards { get; init; }
        /// <summary><c>--action</c> (trim, retain, mask, lowercase, none; crop is not combinable with pairs here).</summary>
        public AdapterAction Action { get; init; } = AdapterAction.Trim;
        /// <summary>cutadapt's k-mer pre-filter (default, as the tool).</summary>
        public bool KmerHeuristic { get; init; } = true;
        /// <summary><c>--pair-adapters</c>: the i-th adapter of read 1 is only used together with the i-th adapter of read 2; both must match.</summary>
        public bool PairAdapters { get; init; }
        /// <summary><c>-u</c> values (at most two, not both on the same end): positive = bases removed from the start of read 1, negative = from the end.</summary>
        public IReadOnlyList<int> Cut1 { get; init; } = Array.Empty<int>();
        /// <summary><c>-U</c> values for read 2.</summary>
        public IReadOnlyList<int> Cut2 { get; init; } = Array.Empty<int>();
        /// <summary><c>--nextseq-trim</c> cutoff (both reads).</summary>
        public int? NextSeqTrim { get; init; }
        /// <summary><c>-q FRONT,BACK</c> (read 1; a single value is BACK).</summary>
        public (int Front, int Back)? QualityCutoff1 { get; init; }
        /// <summary><c>-Q</c>; null = same as <see cref="QualityCutoff1"/> (cutadapt copies the read 1 trimmer).</summary>
        public (int Front, int Back)? QualityCutoff2 { get; init; }
        /// <summary><c>--quality-base</c>.</summary>
        public int QualityBase { get; init; } = PhredAsciiOffset;
        /// <summary><c>-l/--length</c>: keep the first N bases (N &lt; 0: the last |N|) of every read.</summary>
        public int? Length { get; init; }
        /// <summary><c>-L</c>: <see cref="Length"/> for read 2 only (paired input); null = the same as <c>-l</c>.</summary>
        public int? Length2 { get; init; }
        /// <summary><c>--length-tag TAG</c>: in read names that contain TAG, replace the number after it with the trimmed length. As cutadapt, TAG is also used as the
        /// regular expression <c>\bTAG[0-9]*\b</c>.</summary>
        public string? LengthTag { get; init; }
        /// <summary><c>--strip-suffix</c> (repeatable, applied in order): removed from the end of read names that end with it. As cutadapt, an empty suffix empties the name.</summary>
        public IReadOnlyList<string> StripSuffixes { get; init; } = Array.Empty<string>();
        /// <summary><c>-z/--zero-cap</c>: quality characters below <see cref="QualityBase"/> (negative qualities) become quality 0. Needs qualities.</summary>
        public bool ZeroCap { get; init; }
        /// <summary><c>--trim-n</c>: remove flanking N.</summary>
        public bool TrimN { get; init; }
        /// <summary><c>-m</c>: minimum length of read 1 (single-end: the only one).</summary>
        public int? MinLength1 { get; init; }
        /// <summary><c>-m LEN1:LEN2</c> second value (null = no filter on read 2).</summary>
        public int? MinLength2 { get; init; }
        /// <summary><c>-M</c> for read 1.</summary>
        public int? MaxLength1 { get; init; }
        /// <summary><c>-M LEN1:LEN2</c> second value.</summary>
        public int? MaxLength2 { get; init; }
        /// <summary><c>--max-n</c>: a value &lt; 1 is a proportion of the read length, otherwise a count.</summary>
        public double? MaxN { get; init; }
        /// <summary><c>--max-ee</c>.</summary>
        public double? MaxExpectedErrors { get; init; }
        /// <summary><c>--max-average-error-rate</c> / <c>--max-aer</c> (strictly between 0 and 1): expected errors divided by the read length; ignored without qualities.
        /// As cutadapt 5.2, the reads it removes are not listed among the filters of the report.</summary>
        public double? MaxAverageErrorRate { get; init; }
        /// <summary><c>--discard-casava</c>: discard reads that failed the CASAVA filter (the header part after the first space has <c>:Y:</c> at positions 1-3).</summary>
        public bool DiscardCasava { get; init; }
        /// <summary><c>--discard-trimmed</c>.</summary>
        public bool DiscardTrimmed { get; init; }
        /// <summary><c>--discard-untrimmed</c>.</summary>
        public bool DiscardUntrimmed { get; init; }
        /// <summary><c>--pair-filter</c> (default any).</summary>
        public CutadaptPairFilter PairFilter { get; init; } = CutadaptPairFilter.Any;
        /// <summary>cutadapt's adapter index for anchored adapters (<c>false</c> = <c>--no-index</c>). <c>null</c> (default) = on, as the tool.</summary>
        public bool? AdapterIndex { get; init; }
        /// <summary>Build the index as cutadapt 4.4 does (only above five anchored adapters, at most two errors, an ambiguous affix goes to the first adapter).</summary>
        public bool Cutadapt44Index { get; init; }
        /// <summary><c>--revcomp</c>: search the reverse complement too (single-end) or the swapped pair (paired) and keep the orientation with the higher total score.</summary>
        public bool ReverseComplement { get; init; }
        /// <summary><c>--poly-a</c>: trim poly-A tails after adapter removal; for pairs, poly-A tails of read 1 and poly-T heads of read 2.</summary>
        public bool PolyA { get; init; }
        /// <summary><c>--poly-a</c> as cutadapt 4.4: no minimum tail length of 3, and read 2 is trimmed like read 1.</summary>
        public bool Cutadapt44PolyA { get; init; }
        /// <summary><c>-x/--prefix</c>: added to the read name; <c>{name}</c> = name of the last adapter match or <c>no_adapter</c>.</summary>
        public string? Prefix { get; init; }
        /// <summary><c>-y/--suffix</c>: appended to the read name, same placeholders.</summary>
        public string? Suffix { get; init; }
        /// <summary><c>--rename</c> template (not with <see cref="Prefix"/>/<see cref="Suffix"/>): <c>{header} {id} {comment} {cut_prefix} {cut_suffix} {adapter_name}
        /// {match_sequence} {rc}</c>; for pairs <c>{rn}</c> and <c>{r1.x}</c>/<c>{r2.x}</c> instead of <c>{rc}</c>.</summary>
        public string? Rename { get; init; }
        /// <summary><c>--gc-content</c> / 100, used for the expected counts of the report.</summary>
        public double GcContent { get; init; } = 0.5;
        /// <summary>Match as cutadapt 4.4 does instead of 5.x: leading adapter deletions are not penalised in the score (this decides which of several adapters
        /// wins for anchored and non-internal 5' adapters with indels), and with error rates of 1 or more the k-mer pre-filter lets through the reads 4.4 aligns
        /// (its shift-or finder matches empty k-mers, the 5.x shift-and finder does not). Default false.</summary>
        public bool Cutadapt44Scoring { get; init; }
        /// <summary><c>-o</c>: output path or template; <c>{name}</c> (with <c>{name}</c> in <c>-p</c> for pairs) demultiplexes by the adapter of read 1,
        /// <c>{name1}</c> and <c>{name2}</c> in both paths demultiplex combinatorially. The paths are only used as keys of <see cref="CutadaptPipelineResult.Files"/>.</summary>
        public string? Output { get; init; }
        /// <summary><c>-p</c>: output path or template of read 2.</summary>
        public string? PairedOutput { get; init; }
        /// <summary><c>--untrimmed-output</c>: reads without adapter go there instead of the output (when demultiplexing: instead of the <c>unknown</c> file).</summary>
        public string? UntrimmedOutput { get; init; }
        /// <summary><c>--untrimmed-paired-output</c>.</summary>
        public string? UntrimmedPairedOutput { get; init; }
        /// <summary><c>--too-short-output</c> (used with <c>-m</c>).</summary>
        public string? TooShortOutput { get; init; }
        /// <summary><c>--too-short-paired-output</c>.</summary>
        public string? TooShortPairedOutput { get; init; }
        /// <summary><c>--too-long-output</c> (used with <c>-M</c>).</summary>
        public string? TooLongOutput { get; init; }
        /// <summary><c>--too-long-paired-output</c>.</summary>
        public string? TooLongPairedOutput { get; init; }
        /// <summary><c>--info-file</c> (read 1 of pairs): fill <see cref="CutadaptPipelineResult.InfoText"/>.</summary>
        public bool WriteInfo { get; init; }
        /// <summary><c>--info-file-paired</c>: with <see cref="WriteInfo"/>, also fill <see cref="CutadaptPipelineResult.PairedInfoText"/> with the info file of read 2
        /// (as cutadapt, nothing is written without <c>--info-file</c>). Paired input only.</summary>
        public bool WriteInfoPaired { get; init; }
        /// <summary><c>--rest-file</c>: fill <see cref="CutadaptPipelineResult.RestText"/>.</summary>
        public bool WriteRest { get; init; }
        /// <summary><c>--wildcard-file</c>: fill <see cref="CutadaptPipelineResult.WildcardText"/>.</summary>
        public bool WriteWildcards { get; init; }
    }

    /// <summary>Read counts of <see cref="RunCutadaptPipeline"/> (pairs for paired input), as the <c>read_counts</c> of cutadapt's JSON report.</summary>
    public sealed record CutadaptPipelineCounts(int Input, int Output, int WithAdapter1, int WithAdapter2, int TooShort, int TooLong, int TooManyN,
        int TooManyExpectedErrors, int DiscardedTrimmed, int DiscardedUntrimmed)
    {
        /// <summary>Reads (pairs) removed by <c>--max-aer</c>.</summary>
        public int TooHighAverageErrorRate { get; init; }
        /// <summary>Reads (pairs) removed by <c>--discard-casava</c>.</summary>
        public int CasavaFiltered { get; init; }
    }

    /// <summary>Surviving reads (read 2 is <c>null</c> for single-end input) and the counts. When demultiplexing, <see cref="Reads"/> holds every read written to
    /// one of the demultiplexed files (the untrimmed ones included), in input order.</summary>
    public sealed record CutadaptPipelineResult(IReadOnlyList<(SequencingRead Read1, SequencingRead? Read2)> Reads, CutadaptPipelineCounts Counts)
    {
        /// <summary>Every file cutadapt would write, by path: the records in order (files without records included). Filled for the paths given in the options.</summary>
        public IReadOnlyDictionary<string, IReadOnlyList<SequencingRead>> Files { get; init; } = new Dictionary<string, IReadOnlyList<SequencingRead>>();
        /// <summary>The <c>--info-file</c> text (<see cref="CutadaptPipelineOptions.WriteInfo"/>).</summary>
        public string? InfoText { get; init; }
        /// <summary>The <c>--info-file-paired</c> text of read 2 (<see cref="CutadaptPipelineOptions.WriteInfoPaired"/>).</summary>
        public string? PairedInfoText { get; init; }
        /// <summary>The <c>--rest-file</c> text (<see cref="CutadaptPipelineOptions.WriteRest"/>).</summary>
        public string? RestText { get; init; }
        /// <summary>The <c>--wildcard-file</c> text (<see cref="CutadaptPipelineOptions.WriteWildcards"/>).</summary>
        public string? WildcardText { get; init; }
        /// <summary>The statistics of cutadapt's report (<see cref="CutadaptStatistics.FullReport"/>, <see cref="CutadaptStatistics.MinimalReport"/>,
        /// <see cref="CutadaptStatistics.ToJson"/>).</summary>
        public CutadaptStatistics Statistics { get; init; } = new();
    }

    /// <summary>
    /// Runs the cutadapt pipeline (see the file header for the order of the steps) over single-end reads (<paramref name="reads2"/> = null) or read pairs.
    /// </summary>
    /// <param name="reads1">Reads (read 1 of every pair).</param>
    /// <param name="reads2">Read 2 of every pair, same count and order, or null for single-end input.</param>
    /// <param name="options">Options; null = no processing.</param>
    /// <exception cref="ArgumentException">Read names of a pair do not match, an invalid <c>--rename</c> template or <c>--rename</c> with <c>-x/-y</c>, <c>--revcomp</c> with <c>--pair-adapters</c>, counts differ, <c>--pair-adapters</c> with unequal or no adapters / <c>--times</c> &gt; 1, read 2 options on single-end input, a bad cut specification, qualities missing for quality options, or a quality character below the base.</exception>
    public static CutadaptPipelineResult RunCutadaptPipeline(IReadOnlyList<SequencingRead> reads1, IReadOnlyList<SequencingRead>? reads2, CutadaptPipelineOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads1);
        var o = options ?? new CutadaptPipelineOptions();
        bool paired = reads2 is not null;
        if (paired && reads2!.Count != reads1.Count)
            throw new ArgumentException("Read 1 and read 2 must contain the same number of reads.", nameof(reads2));
        if (!paired && (o.Adapters2.Count > 0 || o.Cut2.Count > 0 || o.QualityCutoff2 is not null || o.MinLength2 is not null || o.MaxLength2 is not null || o.Length2 is not null || o.WriteInfoPaired))
            throw new ArgumentException("Read 2 options (-A/-G/-B, -U, -Q, -L, --info-file-paired, the second -m/-M length) need paired input.", nameof(options));
        if (o.PairAdapters)
        {
            if (!paired) throw new ArgumentException("Option --pair-adapters can only be used when trimming paired-end reads.", nameof(options));
            if (o.Times != 1) throw new ArgumentException("--pair-adapters cannot be used with --times", nameof(options));
            if (o.Adapters1.Count != o.Adapters2.Count)
                throw new ArgumentException($"--pair-adapters: The number of adapters to trim from R1 and R2 must be the same. Given: {o.Adapters1.Count} for R1, {o.Adapters2.Count} for R2", nameof(options));
            if (o.Adapters1.Count == 0) throw new ArgumentException("--pair-adapters: No adapters given", nameof(options));
            if (o.Action == AdapterAction.Crop) throw new ArgumentException("--pair-adapters: the 'crop' action is not available for pairs.", nameof(options));
        }

        CheckCuts(o.Cut1);
        CheckCuts(o.Cut2);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.Times, 1);
        if (!(o.GcContent >= 0.0 && o.GcContent <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), "GC content must be between 0 and 1.");
        if (o.ReverseComplement && o.PairAdapters)
            throw new ArgumentException("Cannot use --revcomp with --pair-adapters", nameof(options));
        if (o.MaxN is double n0 && !(n0 >= 0.0))
            throw new ArgumentOutOfRangeException(nameof(options), "--max-n must not be negative.");
        if (o.MaxAverageErrorRate is double aer && !(aer > 0.0 && aer < 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), $"max_error_rate must be between 0.0 and 1.0, got {aer.ToString(System.Globalization.CultureInfo.InvariantCulture)}.");
        var lengthTag = string.IsNullOrEmpty(o.LengthTag) ? null : new CutadaptLengthTag(o.LengthTag);
        ArgumentNullException.ThrowIfNull(o.StripSuffixes);
        if (o.StripSuffixes.Any(s => s is null))
            throw new ArgumentException("--strip-suffix values must not be null.", nameof(options));
        var renamer = CutadaptRenamer.Create(o, paired);
        var sink = CutadaptSink.Create(o, paired);
        bool useIndex = !o.PairAdapters && (o.AdapterIndex ?? true);
        ICompiledAdapter[]? Compile(IReadOnlyList<IAdapterSpec> specs, bool index) => specs.Count == 0 ? null
            : CompileAdapters(specs, o.ErrorRate, o.MinOverlap, o.Indels, o.AdapterWildcards, o.ReadWildcards, o.KmerHeuristic, index, o.Cutadapt44Scoring, o.Cutadapt44Index);
        var c1 = Compile(o.Adapters1, useIndex);
        var c2 = Compile(o.Adapters2, useIndex);
        if (!o.PairAdapters && o.Action is AdapterAction.Retain or AdapterAction.Crop && o.Times > 1)
            throw new ArgumentException("'retain' and 'crop' cannot be combined with times > 1");
        // "-q 0" is no trimmer at all (cli.py make_quality_trimmers), which the report distinguishes
        (int Front, int Back)? Effective((int Front, int Back)? q) => q is { Front: 0, Back: 0 } ? null : q;
        var q1 = Effective(o.QualityCutoff1);
        var q2 = Effective(o.QualityCutoff2 ?? (paired ? o.QualityCutoff1 : null));

        // cli.py: when only one read has adapters, --discard-untrimmed looks at the pair as "both reads untrimmed"
        var untrimmedMode = paired && (o.Adapters1.Count == 0 || o.Adapters2.Count == 0) && (o.DiscardUntrimmed || o.UntrimmedOutput is not null) ? CutadaptPairFilter.Both : o.PairFilter;

        var (names1, names2) = CutadaptAdapterNames(o.Adapters1, o.Adapters2);
        // statistics are per command-line adapter, not per entry of the regrouped search list
        AdapterCollector[] Collectors(IReadOnlyList<IAdapterSpec> specs, IReadOnlyList<string> names)
            => Compile(specs, false) is { } plain ? plain.Select((c, k) => new AdapterCollector(names[k], c)).ToArray() : Array.Empty<AdapterCollector>();
        var collectors1 = Collectors(o.Adapters1, names1);
        var collectors2 = Collectors(o.Adapters2, names2);

        int n = reads1.Count;
        var output = new List<(SequencingRead, SequencingRead?)>();
        int tooHighAer = 0, casava = 0;
        int with1 = 0, with2 = 0, tooShort = 0, tooLong = 0, tooManyN = 0, tooManyEe = 0, discTrimmed = 0, discUntrimmed = 0, reverseComplemented = 0, written = 0;
        long bases1 = 0, bases2 = 0, written1 = 0, written2 = 0, qualityTrimmed1 = 0, qualityTrimmed2 = 0;
        var polyA1 = o.PolyA ? new Dictionary<int, int>() : null;
        var polyA2 = o.PolyA && paired ? new Dictionary<int, int>() : null;
        bool hasQualities = n > 0 && reads1[0].Quality is not null;

        void Count(AdapterCollector[] collectors, CutResult? cut, bool reversed, ref int with)
        {
            if (cut is not { Matches.Count: > 0 } c) return;
            with++;
            for (int m = 0; m < c.Matches.Count; m++)
            {
                var collector = collectors[c.Matches[m].AdapterIndex];
                collector.Add(c.Matches[m], c.Searched[m]);
                if (reversed) collector.ReverseComplemented++;
            }
        }

        for (int i = 0; i < n; i++)
        {
            var r1 = reads1[i];
            var r2 = paired ? reads2![i] : default;
            ArgumentNullException.ThrowIfNull(r1.Name);
            ArgumentNullException.ThrowIfNull(r1.Sequence);
            if (paired)
            {
                ArgumentNullException.ThrowIfNull(r2.Name);
                ArgumentNullException.ThrowIfNull(r2.Sequence);
                // dnaio paired readers
                if (!RecordNamesMatch(r1.Name, r2.Name))
                    throw new ArgumentException($"Reads are improperly paired: '{r1.Name}' and '{r2.Name}'.", nameof(reads2));
            }

            bases1 += r1.Sequence.Length;
            if (paired) bases2 += r2.Sequence.Length;
            var info1 = new CutadaptReadInfo();
            var info2 = new CutadaptReadInfo();
            var original1 = r1;
            var original2 = r2;
            // --action lowercase upper-cases the read object in place, which the info file sees when no earlier step made a copy of the read
            // (--revcomp on pairs runs each cutter on both reads)
            bool searched1 = c1 is not null || (paired && o.ReverseComplement && c2 is not null);
            bool searched2 = paired && (c2 is not null || (o.ReverseComplement && c1 is not null));
            if (o.Action == AdapterAction.Lowercase && !o.PairAdapters)
            {
                if (searched1 && !o.Cut1.Any(c => c != 0) && o.NextSeqTrim is null && q1 is null)
                    original1 = r1 with { Sequence = SequenceCase.ToUpperAscii(r1.Sequence) };
                if (searched2 && !o.Cut2.Any(c => c != 0) && o.NextSeqTrim is null && q2 is null)
                    original2 = r2 with { Sequence = SequenceCase.ToUpperAscii(r2.Sequence) };
            }

            // modifiers in cutadapt order, each applied to read 1 then read 2
            r1 = Cut(r1, o.Cut1, info1);
            if (paired) r2 = Cut(r2, o.Cut2, info2);
            int before1 = r1.Sequence.Length, before2 = paired ? r2.Sequence.Length : 0;
            if (o.NextSeqTrim is int ns)
            {
                r1 = NextSeq(r1, ns, o.QualityBase);
                if (paired) r2 = NextSeq(r2, ns, o.QualityBase);
            }

            if (q1 is { } qa) r1 = QualityTrim(r1, qa.Front, qa.Back, o.QualityBase);
            if (paired && q2 is { } qb) r2 = QualityTrim(r2, qb.Front, qb.Back, o.QualityBase);
            qualityTrimmed1 += before1 - r1.Sequence.Length;
            if (paired) qualityTrimmed2 += before2 - r2.Sequence.Length;

            CutResult? cut1 = null, cut2 = null;
            if (o.PairAdapters)
            {
                var best = BestAdapterPair(c1!, c2!, r1.Sequence, r2.Sequence);
                if (best is { } bp)
                {
                    if (o.Action == AdapterAction.Lowercase && !o.Cut1.Any(c => c != 0) && o.NextSeqTrim is null && q1 is null)
                        original1 = r1 with { Sequence = SequenceCase.ToUpperAscii(r1.Sequence) };
                    if (o.Action == AdapterAction.Lowercase && !o.Cut2.Any(c => c != 0) && o.NextSeqTrim is null && q2 is null)
                        original2 = r2 with { Sequence = SequenceCase.ToUpperAscii(r2.Sequence) };
                    cut1 = ApplyOne(c1![bp], bp, r1, o.Action);
                    cut2 = ApplyOne(c2![bp], bp, r2, o.Action);
                    r1 = cut1.Value.Read;
                    r2 = cut2.Value.Read;
                    Count(collectors1, cut1, false, ref with1);
                    Count(collectors2, cut2, false, ref with2);
                }
            }
            else if (o.ReverseComplement && (c1 is not null || c2 is not null))
            {
                bool reversed;
                if (!paired)
                {
                    // modifiers.py ReverseComplementer
                    var forward = AdapterCut(c1!, r1, o);
                    var reverse = AdapterCut(c1!, ReverseComplementRead(r1), o);
                    reversed = Score(reverse) > Score(forward);
                    cut1 = reversed ? reverse : forward;
                    r1 = cut1.Value.Read;
                }
                else
                {
                    // modifiers.py PairedReverseComplementer: the same adapters on the swapped pair
                    CutResult? As(ICompiledAdapter[]? c, SequencingRead r) => c is null ? null : AdapterCut(c, r, o);
                    var forward1 = As(c1, r1);
                    var forward2 = As(c2, r2);
                    var swapped1 = As(c1, r2);
                    var swapped2 = As(c2, r1);
                    reversed = Score(swapped1) + Score(swapped2) > Score(forward1) + Score(forward2);
                    cut1 = reversed ? swapped1 : forward1;
                    cut2 = reversed ? swapped2 : forward2;
                    var (kept1, kept2) = reversed ? (r2, r1) : (r1, r2);
                    r1 = cut1?.Read ?? kept1;
                    r2 = cut2?.Read ?? kept2;
                }

                info1.IsReverseComplement = info2.IsReverseComplement = reversed;
                if (reversed)
                {
                    reverseComplemented++;
                    if (o.Rename is null)
                    {
                        r1 = r1 with { Name = r1.Name + " rc" };
                        if (paired) r2 = r2 with { Name = r2.Name + " rc" };
                    }
                }

                Count(collectors1, cut1, reversed, ref with1);
                Count(collectors2, cut2, reversed, ref with2);
            }
            else
            {
                if (c1 is not null)
                {
                    cut1 = AdapterCut(c1, r1, o);
                    r1 = cut1.Value.Read;
                    Count(collectors1, cut1, false, ref with1);
                }

                if (paired && c2 is not null)
                {
                    cut2 = AdapterCut(c2, r2, o);
                    r2 = cut2.Value.Read;
                    Count(collectors2, cut2, false, ref with2);
                }
            }

            info1.Take(cut1);
            info2.Take(cut2);
            var matches1 = info1.Matches;
            var matches2 = info2.Matches;
            int m1 = matches1?.Count ?? 0, m2 = matches2?.Count ?? 0;

            if (o.PolyA)
            {
                // modifiers.py PolyATrimmer: the histogram counts every read, also with length 0
                int minLength = o.Cutadapt44PolyA ? 0 : PolyAMinLength;
                int index = PolyATrimIndex(r1.Sequence, false, minLength);
                polyA1![r1.Sequence.Length - index] = polyA1.GetValueOrDefault(r1.Sequence.Length - index) + 1;
                r1 = SubRead(r1, 0, index);
                if (paired)
                {
                    bool head = !o.Cutadapt44PolyA;
                    index = PolyATrimIndex(r2.Sequence, head, minLength);
                    int removed = head ? index : r2.Sequence.Length - index;
                    polyA2![removed] = polyA2.GetValueOrDefault(removed) + 1;
                    r2 = head ? SubRead(r2, index, r2.Sequence.Length) : SubRead(r2, 0, index);
                }
            }

            // cli.py make_shortener: -L alone shortens read 2 only, -l alone both
            if (o.Length is int len) r1 = Shorten(r1, len);
            if (paired && (o.Length2 ?? o.Length) is int len2) r2 = Shorten(r2, len2);

            if (o.TrimN)
            {
                r1 = TrimFlankingN(r1);
                if (paired) r2 = TrimFlankingN(r2);
            }

            // cli.py modifiers_applying_to_both_ends_if_paired: --trim-n, --length-tag, --strip-suffix, -x/-y, --zero-cap
            if (lengthTag is not null)
            {
                r1 = lengthTag.Apply(r1);
                if (paired) r2 = lengthTag.Apply(r2);
            }

            if (o.StripSuffixes.Count > 0)
            {
                r1 = StripSuffixes(r1, o.StripSuffixes);
                if (paired) r2 = StripSuffixes(r2, o.StripSuffixes);
            }

            if (!string.IsNullOrEmpty(o.Prefix) || !string.IsNullOrEmpty(o.Suffix))
            {
                r1 = AddPrefixSuffix(r1, o, info1, names1);
                if (paired) r2 = AddPrefixSuffix(r2, o, info2, names2);
            }

            if (o.ZeroCap)
            {
                r1 = ZeroCap(r1, o.QualityBase);
                if (paired) r2 = ZeroCap(r2, o.QualityBase);
            }

            if (renamer is not null)
                (r1, r2) = renamer.Apply(r1, r2, info1, info2, names1, names2);

            // --rest-file, --info-file, --wildcard-file see every read 1 before the filters
            sink.Report(o, r1, original1, matches1, info1);
            if (paired) sink.ReportPaired(r2, original2, matches2, info2);

            // filters (cli.py make_pipeline_from_args): -m, -M, --max-n, --max-ee, --max-aer, --discard-casava, then the demultiplexer or --discard-trimmed / --discard-untrimmed / --untrimmed-output; the first one that fires consumes the pair
            if (Filtered(paired, o.PairFilter, o.MinLength1 is int a ? r1.Sequence.Length < a : null, paired && o.MinLength2 is int b ? r2.Sequence.Length < b : null))
            { tooShort++; sink.Write(o.TooShortOutput, o.TooShortPairedOutput, r1, r2); continue; }
            if (Filtered(paired, o.PairFilter, o.MaxLength1 is int a2 ? r1.Sequence.Length > a2 : null, paired && o.MaxLength2 is int b2 ? r2.Sequence.Length > b2 : null))
            { tooLong++; sink.Write(o.TooLongOutput, o.TooLongPairedOutput, r1, r2); continue; }
            if (o.MaxN is double maxN && Filtered(paired, o.PairFilter, TooManyN(r1.Sequence, maxN), paired ? TooManyN(r2.Sequence, maxN) : null)) { tooManyN++; continue; }
            if (o.MaxExpectedErrors is double maxEe && r1.Quality is not null
                && Filtered(paired, o.PairFilter, ExpectedErrors(r1.Quality) > maxEe, paired ? ExpectedErrors(r2.Quality ?? string.Empty) > maxEe : null)) { tooManyEe++; continue; }
            if (o.MaxAverageErrorRate is double maxAer && r1.Quality is not null
                && Filtered(paired, o.PairFilter, TooHighAverageErrorRate(r1, maxAer), paired ? TooHighAverageErrorRate(r2, maxAer) : null)) { tooHighAer++; continue; }
            if (o.DiscardCasava && Filtered(paired, o.PairFilter, CasavaFailed(r1.Name), paired ? CasavaFailed(r2.Name) : null)) { casava++; continue; }
            if (sink.Demultiplexing)
            {
                if (!sink.Demultiplex(r1, r2, matches1, matches2, out bool untrimmedDiscarded))
                {
                    if (untrimmedDiscarded) discUntrimmed++;
                    continue;
                }
            }
            else
            {
                if (o.DiscardTrimmed && Filtered(paired, o.PairFilter, m1 > 0, paired ? m2 > 0 : null)) { discTrimmed++; continue; }
                if ((o.DiscardUntrimmed || o.UntrimmedOutput is not null) && Filtered(paired, untrimmedMode, m1 == 0, paired ? m2 == 0 : null))
                { discUntrimmed++; sink.Write(o.UntrimmedOutput, o.UntrimmedPairedOutput, r1, r2); continue; }
                sink.Write(o.Output, o.PairedOutput, r1, r2);
            }

            output.Add((r1, paired ? r2 : null));
            written++;
            written1 += r1.Sequence.Length;
            if (paired) written2 += r2.Sequence.Length;
        }

        var filtered = new Dictionary<string, int>(StringComparer.Ordinal);
        if (o.MinLength1 is not null || o.MinLength2 is not null) filtered["too_short"] = tooShort;
        if (o.MaxLength1 is not null || o.MaxLength2 is not null) filtered["too_long"] = tooLong;
        if (o.MaxN is not null) filtered["too_many_n"] = tooManyN;
        if (o.MaxExpectedErrors is not null && hasQualities) filtered["too_many_expected_errors"] = tooManyEe;
        if (o.MaxAverageErrorRate is not null && hasQualities) filtered["too_high_average_error_rate"] = tooHighAer;
        if (o.DiscardCasava) filtered["casava_filtered"] = casava;
        if (o.DiscardTrimmed && !sink.Demultiplexing) filtered["discard_trimmed"] = discTrimmed;
        // steps.py: the (non-combinatorial) demultiplexer is itself the "discarded as untrimmed" filter, also when it discards nothing
        if (sink.Demultiplexing ? !sink.Combinatorial : o.DiscardUntrimmed || o.UntrimmedOutput is not null) filtered["discard_untrimmed"] = discUntrimmed;

        bool quality1 = o.NextSeqTrim is not null || q1 is not null;
        bool quality2 = paired && (o.NextSeqTrim is not null || q2 is not null);
        var statistics = new CutadaptStatistics
        {
            Paired = paired, Reads = n, BasePairs1 = bases1, BasePairs2 = bases2,
            WithAdapter1 = c1 is null ? null : with1,
            WithAdapter2 = c2 is null || !paired ? null : with2,
            ReverseComplemented = o.ReverseComplement && (c1 is not null || c2 is not null) ? reverseComplemented : null,
            Filtered = filtered, Written = written, WrittenBasePairs1 = written1, WrittenBasePairs2 = written2,
            QualityTrimmed1 = quality1 ? qualityTrimmed1 : null, QualityTrimmed2 = quality2 ? qualityTrimmed2 : null,
            PolyATrimmedLengths1 = polyA1, PolyATrimmedLengths2 = polyA2,
            Adapters1 = collectors1.Select(c => c.Build(n, o.GcContent)).ToArray(),
            Adapters2 = collectors2.Select(c => c.Build(n, o.GcContent)).ToArray(),
        };
        var counts = new CutadaptPipelineCounts(n, output.Count, with1, with2, tooShort, tooLong, tooManyN, tooManyEe, discTrimmed, discUntrimmed)
        {
            TooHighAverageErrorRate = tooHighAer,
            CasavaFiltered = casava,
        };
        return sink.Result(new CutadaptPipelineResult(output, counts) { Statistics = statistics });
    }

    /// <summary>What the modifiers record about one read for the later steps (cutadapt <c>ModificationInfo</c>).</summary>
    private sealed class CutadaptReadInfo
    {
        public string CutPrefix = "", CutSuffix = "";
        public bool? IsReverseComplement;
        public List<AdapterMatch>? Matches;
        public List<string>? Searched;

        public void Take(CutResult? cut) => (Matches, Searched) = (cut?.Matches, cut?.Searched);
    }

    private readonly record struct CutResult(SequencingRead Read, List<AdapterMatch> Matches, List<string> Searched);

    private static int Score(CutResult? cut) => cut?.Matches.Sum(m => m.Score) ?? 0;

    // dnaio SequenceRecord.reverse_complement: the sequence as in TrimAdapters --revcomp, the qualities reversed
    private static SequencingRead ReverseComplementRead(SequencingRead r)
        => r with { Sequence = ReverseComplementKeepCase(r.Sequence), Quality = r.Quality is null ? null : string.Concat(r.Quality.Reverse()) };

    // modifiers.py PrefixSuffixAdder
    private static SequencingRead AddPrefixSuffix(SequencingRead r, CutadaptPipelineOptions o, CutadaptReadInfo info, IReadOnlyList<string> names)
    {
        string adapter = info.Matches is { Count: > 0 } m ? names[m[^1].AdapterIndex] : "no_adapter";
        string Fill(string? t) => (t ?? "").Replace("{name}", adapter, StringComparison.Ordinal);
        return r with { Name = Fill(o.Prefix) + r.Name + Fill(o.Suffix) };
    }

    // dnaio 1.2.5 _core.pyx record_names_match / record_ids_match: the ids (up to the first space or tab) are equal, a trailing 1, 2 or 3 of both ignored
    private static bool RecordNamesMatch(string header1, string header2)
    {
        int id = header1.AsSpan().IndexOfAny(' ', '\t');
        if (id < 0) id = header1.Length;
        if (header2.Length < id || (header2.Length > id && header2[id] is not (' ' or '\t')))
            return false;
        if (id > 0 && header1[id - 1] is >= '1' and <= '3' && header2[id - 1] is >= '1' and <= '3')
            id--;
        return header1.AsSpan(0, id).SequenceEqual(header2.AsSpan(0, id));
    }

    /// <summary>modifiers.py <c>Renamer</c> / <c>PairedEndRenamer</c> (<c>--rename</c>).</summary>
    private sealed class CutadaptRenamer
    {
        private static readonly string[] Variables = { "header", "id", "comment", "cut_prefix", "cut_suffix", "adapter_name", "rc", "match_sequence" };
        private readonly List<(bool Variable, string Text)> _tokens;
        private readonly bool _paired;

        private CutadaptRenamer(List<(bool, string)> tokens, bool paired) => (_tokens, _paired) = (tokens, paired);

        public static CutadaptRenamer? Create(CutadaptPipelineOptions o, bool paired)
        {
            if (string.IsNullOrEmpty(o.Rename)) return null;
            if (!string.IsNullOrEmpty(o.Prefix) || !string.IsNullOrEmpty(o.Suffix))
                throw new ArgumentException("Option --rename cannot be combined with --prefix (-x) or --suffix (-y)", nameof(o));
            if (o.Rename == "{header}") return null;
            string template = o.Rename.Replace("\\t", "\t", StringComparison.Ordinal);
            var allowed = new HashSet<string>(Variables, StringComparer.Ordinal);
            if (paired)
            {
                allowed.Remove("rc");
                allowed.Add("rn");
                foreach (string v in Variables.Where(v => v is not ("id" or "rc")))
                {
                    allowed.Add("r1." + v);
                    allowed.Add("r2." + v);
                }
            }

            // tokenizer.py tokenize_braces
            var tokens = new List<(bool, string)>();
            foreach (string part in Regex.Split(template, @"(\{[^}]*\})"))
            {
                if (part.Length == 0) continue;
                bool variable = part.StartsWith('{') && part.EndsWith('}');
                string value = variable ? part[1..^1] : part;
                if (value.Contains('{') || value.Contains('}'))
                    throw new ArgumentException($"Error in template '{template}': Unexpected '{(value.Contains('{') ? '{' : '}')}' encountered", nameof(o));
                if (variable && !allowed.Contains(value))
                    throw new ArgumentException($"Error in template: Variable '{value}' not recognized", nameof(o));
                tokens.Add((variable, value));
            }

            return new CutadaptRenamer(tokens, paired);
        }

        public (SequencingRead, SequencingRead) Apply(SequencingRead r1, SequencingRead r2, CutadaptReadInfo info1, CutadaptReadInfo info2,
            IReadOnlyList<string> names1, IReadOnlyList<string> names2)
        {
            if (!_paired)
                return (r1 with { Name = Format(1, r1.Name, info1, names1, default) }, r2);
            if (!RecordNamesMatch(r1.Name, r2.Name))
                throw new ArgumentException($"Input read IDs not identical: '{r1.Name}' != '{r2.Name}'");
            var both = (r1.Name, info1, names1, r2.Name, info2, names2);
            string name1 = Format(1, r1.Name, info1, names1, both), name2 = Format(2, r2.Name, info2, names2, both);
            if (!RecordNamesMatch(name1, name2))
                throw new ArgumentException($"After renaming R1 and R2, their IDs are no longer identical: '{ParseName(name1).Id}' != '{ParseName(name2).Id}'. Original read ID: '{ParseName(r1.Name).Id}'.");
            return (r1 with { Name = name1 }, r2 with { Name = name2 });
        }

        // str.split(maxsplit=1) on ASCII white space
        private static (string Id, string Comment) ParseName(string name)
        {
            static bool Space(char c) => c is ' ' or (>= '\t' and <= '\r') or (>= '\u001c' and <= '\u001f');
            int start = 0;
            while (start < name.Length && Space(name[start])) start++;
            int stop = start;
            while (stop < name.Length && !Space(name[stop])) stop++;
            int rest = stop;
            while (rest < name.Length && Space(name[rest])) rest++;
            return start < stop && rest < name.Length ? (name[start..stop], name[rest..]) : (name, "");
        }

        private static string Value(string variable, string header, CutadaptReadInfo info, IReadOnlyList<string> names)
        {
            var last = info.Matches is { Count: > 0 } m ? m[^1] : (AdapterMatch?)null;
            return variable switch
            {
                "header" => header,
                "id" => ParseName(header).Id,
                "comment" => ParseName(header).Comment,
                "cut_prefix" => info.CutPrefix,
                "cut_suffix" => info.CutSuffix,
                "adapter_name" => last is { } a ? names[a.AdapterIndex] : "no_adapter",
                "rc" => info.IsReverseComplement == true ? "rc" : "",
                _ => last is { } b ? MatchSequence(b, info.Searched![^1]) : "",
            };
        }

        // adapters.py SingleMatch / LinkedMatch.match_sequence
        private static string MatchSequence(AdapterMatch m, string searched)
        {
            if (m.Type != AdapterType.Linked)
                return CutadaptSink.Slice(searched, m.ReadStart, m.ReadStop);
            var front = m.Parts!.Where(p => p.Removed5Prime).Select(p => (AdapterMatch?)p).FirstOrDefault();
            var back = m.Parts!.Where(p => !p.Removed5Prime).Select(p => (AdapterMatch?)p).FirstOrDefault();
            string rest = front is { } f ? searched[f.ReadStop..] : searched;
            return (front is { } x ? CutadaptSink.Slice(searched, x.ReadStart, x.ReadStop) : "") + "," + (back is { } y ? CutadaptSink.Slice(rest, y.ReadStart, y.ReadStop) : "");
        }

        private string Format(int readNumber, string header, CutadaptReadInfo info, IReadOnlyList<string> names,
            (string Header1, CutadaptReadInfo Info1, IReadOnlyList<string> Names1, string Header2, CutadaptReadInfo Info2, IReadOnlyList<string> Names2) both)
        {
            var result = new System.Text.StringBuilder();
            foreach (var (variable, text) in _tokens)
            {
                if (!variable) result.Append(text);
                else if (text == "rn") result.Append(readNumber);
                else if (text.StartsWith("r1.", StringComparison.Ordinal)) result.Append(Value(text[3..], both.Header1, both.Info1, both.Names1));
                else if (text.StartsWith("r2.", StringComparison.Ordinal)) result.Append(Value(text[3..], both.Header2, both.Info2, both.Names2));
                else result.Append(Value(text, header, info, names));
            }

            return result.ToString();
        }
    }

    // steps.py PairedEndFilter: with both predicates 'any'/'both'/'first'; a missing predicate 2 (null) leaves the decision to read 1 and a missing predicate 1 to read 2.
    private static bool Filtered(bool paired, CutadaptPairFilter mode, bool? p1, bool? p2)
    {
        if (!paired) return p1 == true;
        if (p2 is null) return p1 == true;
        if (p1 is null) return p2 == true;
        return mode switch
        {
            CutadaptPairFilter.Any => p1.Value || p2.Value,
            CutadaptPairFilter.Both => p1.Value && p2.Value,
            _ => p1.Value,
        };
    }

    private static void CheckCuts(IReadOnlyList<int> cuts)
    {
        if (cuts.Count > 2) throw new ArgumentException("You cannot remove bases from more than two ends.");
        if (cuts.Count == 2 && (long)cuts[0] * cuts[1] > 0) throw new ArgumentException("You cannot remove bases from the same end twice.");
    }

    // modifiers.py UnconditionalCutter (the removed part is remembered for --rename)
    private static SequencingRead Cut(SequencingRead r, IReadOnlyList<int> cuts, CutadaptReadInfo info)
    {
        foreach (int c in cuts)
        {
            int length = r.Sequence.Length;
            if (c > 0)
            {
                int start = Math.Min(c, length);
                info.CutPrefix = r.Sequence[..start];
                r = SubRead(r, start, length);
            }
            else if (c < 0)
            {
                int stop = (int)Math.Max(0, (long)length + c);
                info.CutSuffix = r.Sequence[stop..];
                r = SubRead(r, 0, stop);
            }
        }

        return r;
    }

    private static SequencingRead SubRead(SequencingRead r, int start, int stop)
        => r with { Sequence = r.Sequence[start..stop], Quality = r.Quality?[start..stop] };

    // qualtrim.pyx works on character - base, which may be negative (old Solexa files, --quality-base 64). Only differences between cutoff and quality enter the
    // algorithms, so the character codes are passed with the base added to the cutoffs.
    private static byte[] QualityCharacters(SequencingRead r)
    {
        if (r.Quality is null) throw new ArgumentException($"Read '{r.Name}' has no qualities; quality options need FASTQ input.");
        var d = new byte[r.Quality.Length];
        for (int i = 0; i < d.Length; i++)
        {
            char c = r.Quality[i];
            if (c > 127) throw new ArgumentException($"Quality data of read '{r.Name}' is not ASCII.");
            d[i] = (byte)c;
        }

        return d;
    }

    private static SequencingRead NextSeq(SequencingRead r, int cutoff, int qualityBase)
        => SubRead(r, 0, NextSeqTrimIndex(r.Sequence, QualityCharacters(r), cutoff + qualityBase));

    private static SequencingRead QualityTrim(SequencingRead r, int front, int back, int qualityBase)
    {
        var (start, stop) = QualityTrimIndex(QualityCharacters(r), front + qualityBase, back + qualityBase);
        return SubRead(r, start, stop);
    }

    // modifiers.py SuffixRemover, applied once per --strip-suffix in command-line order (name[:-0] is the empty string)
    private static SequencingRead StripSuffixes(SequencingRead r, IReadOnlyList<string> suffixes)
    {
        string name = r.Name;
        foreach (string suffix in suffixes)
            if (name.EndsWith(suffix, StringComparison.Ordinal))
                name = suffix.Length == 0 ? "" : name[..^suffix.Length];
        return r with { Name = name };
    }

    // modifiers.py ZeroCapper
    private static SequencingRead ZeroCap(SequencingRead r, int qualityBase)
    {
        if (r.Quality is null) throw new ArgumentException($"Read '{r.Name}' has no qualities; --zero-cap needs FASTQ input.");
        if (qualityBase is < 0 or > 127) throw new ArgumentOutOfRangeException(nameof(qualityBase));
        char zero = (char)qualityBase;
        if (!r.Quality.Any(c => c < zero)) return r;
        return r with { Quality = string.Create(r.Quality.Length, (r.Quality, zero), static (span, state) => { for (int i = 0; i < span.Length; i++) span[i] = state.Quality[i] < state.zero ? state.zero : state.Quality[i]; }) };
    }

    /// <summary>
    /// modifiers.py <c>LengthTagModifier</c> (<c>--length-tag</c>): when the tag occurs literally in the name, <c>re.sub(r"\b" + tag + r"[0-9]*\b", tag + str(len), name)</c>.
    /// The tag is a Python pattern (<c>(?P&lt;name&gt;…)</c>, <c>(?P=name)</c> and Python's group numbering are translated to .NET) and, with the length appended, a Python
    /// replacement template (<c>re/_parser.py</c> <c>parse_template</c>): <c>\1</c>…<c>\99</c>, <c>\g&lt;n&gt;</c>, <c>\g&lt;name&gt;</c>, octal <c>\0oo</c> / <c>\ooo</c> and the control
    /// escapes, so that a group reference directly before the length takes its first digit, as in cutadapt.
    /// </summary>
    private sealed class CutadaptLengthTag
    {
        private readonly string _tag;
        private readonly Regex _regex;
        private readonly List<string> _groups; // Python group n is _groups[n - 1]: the .NET group name or number.

        public CutadaptLengthTag(string tag)
        {
            _tag = tag;
            _groups = PythonGroups(tag);
            _regex = new Regex(@"\b" + ToDotNetPattern(tag, _groups) + @"[0-9]*\b", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
        }

        public SequencingRead Apply(SequencingRead r)
        {
            if (!r.Name.Contains(_tag, StringComparison.Ordinal)) return r;
            var template = ParseTemplate(_tag + r.Sequence.Length.ToString(System.Globalization.CultureInfo.InvariantCulture));
            string name = _regex.Replace(r.Name, m => string.Concat(template.Select(part => part.Group switch
            {
                null => part.Literal,
                "0" => m.Value,
                var g => m.Groups[g].Value, // an unmatched group expands to the empty string
            })));
            // cutadapt's writer (dnaio) takes ASCII names only, so an octal escape above 0o177 ends the run.
            if (!System.Text.Ascii.IsValid(name) && System.Text.Ascii.IsValid(r.Name))
                throw new ArgumentException("--length-tag: the replacement puts a non-ASCII character into the read name.");
            return r with { Name = name };
        }

        // The capturing groups of a Python pattern in the order of their opening parentheses.
        private static List<string> PythonGroups(string pattern)
        {
            var groups = new List<string>();
            int unnamed = 0;
            bool inClass = false;
            int i = -1;
            while (++i < pattern.Length)
            {
                char c = pattern[i];
                if (c == '\\') { i++; continue; }
                if (inClass) { inClass = c != ']'; continue; }
                if (c == '[')
                {
                    inClass = true;
                    if (i + 1 < pattern.Length && pattern[i + 1] == '^') i++;
                    if (i + 1 < pattern.Length && pattern[i + 1] == ']') i++; // a leading ']' is a member
                    continue;
                }

                if (c != '(') continue;
                if (i + 1 >= pattern.Length || pattern[i + 1] != '?')
                {
                    groups.Add((++unnamed).ToString(System.Globalization.CultureInfo.InvariantCulture));
                    continue;
                }

                var named = Regex.Match(pattern[i..], @"^\(\?P?<([^\W\d]\w*)>", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
                if (named.Success) groups.Add(named.Groups[1].Value);
            }

            return groups;
        }

        private static string ToDotNetPattern(string pattern, List<string> groups)
        {
            var s = new System.Text.StringBuilder(pattern.Length);
            bool inClass = false;
            int i = -1;
            while (++i < pattern.Length)
            {
                char c = pattern[i];
                if (c == '\\' && i + 1 < pattern.Length)
                {
                    var number = Regex.Match(pattern[(i + 1)..], "^[1-9][0-9]?", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
                    bool octal = Regex.IsMatch(pattern[(i + 1)..], "^[0-7]{3}", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
                    if (!inClass && number.Success && !octal && int.Parse(number.Value, System.Globalization.CultureInfo.InvariantCulture) <= groups.Count)
                    {
                        s.Append(@"\k<").Append(groups[int.Parse(number.Value, System.Globalization.CultureInfo.InvariantCulture) - 1]).Append('>');
                        i += number.Length;
                    }
                    else
                    {
                        s.Append(c).Append(pattern[++i]);
                    }

                    continue;
                }

                if (inClass)
                {
                    inClass = c != ']';
                }
                else if (c == '[')
                {
                    inClass = true;
                    s.Append(c);
                    if (i + 1 < pattern.Length && pattern[i + 1] == '^') s.Append(pattern[++i]);
                    if (i + 1 < pattern.Length && pattern[i + 1] == ']') s.Append(@"\").Append(pattern[++i]);
                    continue;
                }
                else if (string.CompareOrdinal(pattern, i, "(?P<", 0, 4) == 0)
                {
                    s.Append("(?<");
                    i += 3;
                    continue;
                }
                else if (string.CompareOrdinal(pattern, i, "(?P=", 0, 4) == 0 && pattern.IndexOf(')', i) is int end and > 0)
                {
                    s.Append(@"\k<").Append(pattern[(i + 4)..end]).Append('>');
                    i = end;
                    continue;
                }

                s.Append(c);
            }

            return s.ToString();
        }

        // re/_parser.py parse_template: literals (Group null) and group references (0 = the whole match).
        private List<(string? Group, string Literal)> ParseTemplate(string source)
        {
            var parts = new List<(string?, string)>();
            var literal = new System.Text.StringBuilder();
            void AddGroup(long index)
            {
                if (index > _groups.Count) throw Bad($"invalid group reference {index}");
                if (literal.Length > 0) parts.Add((null, literal.ToString()));
                literal.Clear();
                parts.Add((index == 0 ? "0" : _groups[(int)index - 1], string.Empty));
            }

            static bool Digit(string t, int at) => at < t.Length && char.IsAsciiDigit(t[at]);
            static bool Octal(string t, int at) => at < t.Length && t[at] is >= '0' and <= '7';

            int i = 0;
            while (i < source.Length)
            {
                if (source[i] != '\\') { literal.Append(source[i++]); continue; }
                if (i + 1 >= source.Length) throw Bad("bad escape (end of pattern)");
                char c = source[i + 1];
                i += 2;
                if (c == 'g')
                {
                    int close = i < source.Length && source[i] == '<' ? source.IndexOf('>', i + 1) : -1;
                    if (close < 0 || close == i + 1) throw Bad("missing group name in \\g<...>");
                    string name = source[(i + 1)..close];
                    i = close + 1;
                    int named = _groups.IndexOf(name);
                    if (named >= 0 && !char.IsAsciiDigit(name[0])) AddGroup(named + 1);
                    else if (long.TryParse(name, System.Globalization.NumberStyles.Integer, System.Globalization.CultureInfo.InvariantCulture, out long number) && number >= 0) AddGroup(number);
                    else throw Bad($"unknown group name '{name}'");
                }
                else if (c == '0')
                {
                    int value = 0;
                    for (int k = 0; k < 2 && Octal(source, i); k++) value = value * 8 + (source[i++] - '0');
                    literal.Append((char)value);
                }
                else if (char.IsAsciiDigit(c))
                {
                    int number = c - '0';
                    if (Digit(source, i))
                    {
                        char second = source[i++];
                        if (c <= '7' && second <= '7' && Octal(source, i))
                        {
                            int value = (number * 64) + ((second - '0') * 8) + (source[i++] - '0');
                            if (value > 255) throw Bad("octal escape value outside of range 0-0o377");
                            literal.Append((char)value);
                            continue;
                        }

                        number = number * 10 + (second - '0');
                    }

                    AddGroup(number);
                }
                else
                {
                    int escape = "\\abfnrtv".IndexOf(c);
                    if (escape >= 0) literal.Append("\\\a\b\f\n\r\t\v"[escape]);
                    else if (char.IsAsciiLetter(c)) throw Bad($"bad escape \\{c}");
                    else literal.Append('\\').Append(c);
                }
            }

            if (literal.Length > 0) parts.Add((null, literal.ToString()));
            return parts;

            static ArgumentException Bad(string what) => new($"--length-tag: {what} in the tag followed by the length.");
        }
    }

    private static SequencingRead Shorten(SequencingRead r, int length)
        => length >= 0 ? SubRead(r, 0, Math.Min(length, r.Sequence.Length)) : SubRead(r, Math.Max(0, r.Sequence.Length + length), r.Sequence.Length);

    // modifiers.py NEndTrimmer: ^N+ and N+$ (case-sensitive: lower-case n stays)
    private static SequencingRead TrimFlankingN(SequencingRead r)
    {
        string s = r.Sequence;
        int start = 0, stop = s.Length;
        while (start < stop && s[start] == 'N') start++;
        while (stop > start && s[stop - 1] == 'N') stop--;
        return SubRead(r, start, stop);
    }

    private static CutResult AdapterCut(ICompiledAdapter[] adapters, SequencingRead r, CutadaptPipelineOptions o)
    {
        var searched = new List<string>();
        var (sequence, matches, from, to) = RunRoundsWithInterval(adapters, r.Sequence, o.Times, o.Action, searched);
        // lowercase upper-cases the whole read first; the length never changes there, so the interval is the whole read
        return new CutResult(r with { Sequence = sequence, Quality = r.Quality is null ? null : r.Quality[from..to] }, matches, searched);
    }

    // modifiers.py PairedAdapterCutter._find_best_match_pair: the pair with the highest summed score, then the fewest summed errors, then the first
    private static int? BestAdapterPair(ICompiledAdapter[] a1, ICompiledAdapter[] a2, string s1, string s2)
    {
        int? best = null;
        int bestScore = 0, bestErrors = 0;
        for (int i = 0; i < a1.Length; i++)
        {
            var m1 = a1[i].MatchRound(s1, i);
            if (m1 is null) continue;
            var m2 = a2[i].MatchRound(s2, i);
            if (m2 is null) continue;
            int score = m1.Value.Match.Score + m2.Value.Match.Score, errors = m1.Value.Match.Errors + m2.Value.Match.Errors;
            if (best is null || score > bestScore || (score == bestScore && errors < bestErrors))
            {
                best = i; bestScore = score; bestErrors = errors;
            }
        }

        return best;
    }

    private static CutResult ApplyOne(ICompiledAdapter adapter, int index, SequencingRead r, AdapterAction action)
    {
        var searched = new List<string>();
        var (sequence, matches, from, to) = RunRoundsWithInterval(new[] { adapter }, r.Sequence, 1, action, searched);
        for (int m = 0; m < matches.Count; m++) matches[m] = matches[m] with { AdapterIndex = index };
        return new CutResult(r with { Sequence = sequence, Quality = r.Quality is null ? null : r.Quality[from..to] }, matches, searched);
    }

    // predicates.py TooManyN
    private static bool TooManyN(string sequence, double cutoff)
    {
        int n = 0;
        foreach (char c in sequence) if (c is 'N' or 'n') n++;
        if (cutoff < 1.0) return sequence.Length != 0 && (double)n / sequence.Length > cutoff;
        return n > cutoff;
    }

    // predicates.py TooHighAverageErrorRate
    private static bool TooHighAverageErrorRate(SequencingRead r, double cutoff)
        => r.Sequence.Length != 0 && ExpectedErrors(r.Quality ?? string.Empty) / r.Sequence.Length > cutoff;

    // predicates.py CasavaFiltered: name.partition(" ")[2][1:4] == ":Y:"
    private static bool CasavaFailed(string name)
    {
        int space = name.IndexOf(' ');
        return space >= 0 && name.AsSpan(space + 1) is { Length: >= 4 } right && right[1..4] is ":Y:";
    }

    // qualtrim.pyx expected_errors (base 33 whatever --quality-base says): expected_errors.h sums into four accumulators, four values per step, the rest into the
    // first one; the order decides the last bits and therefore reads exactly at a threshold.
    private static double ExpectedErrors(string quality)
    {
        // expected_errors.h SCORE_TO_ERROR_RATE lists the doubles 10^(-q/10), q = 0..93: the Core conversion, bit for bit (tested).
        static double P(char c)
            => c is >= (char)33 and <= (char)126 ? QualitySequence.PhredToErrorProbability((byte)(c - 33)) : throw new ArgumentException($"Not a valid phred value {(int)c} for character {c}");
        double e0 = 0.0, e1 = 0.0, e2 = 0.0, e3 = 0.0;
        int i = 0;
        for (; i < quality.Length - 3; i += 4)
        {
            e0 += P(quality[i]);
            e1 += P(quality[i + 1]);
            e2 += P(quality[i + 2]);
            e3 += P(quality[i + 3]);
        }

        for (; i < quality.Length; i++) e0 += P(quality[i]);
        return e0 + e1 + e2 + e3;
    }

    /// <summary>
    /// Splits an interleaved read list (cutadapt <c>--interleaved</c>: read 1 and read 2 of a pair follow each other) into the two read lists.
    /// Names must match pairwise (dnaio <c>record_names_match</c>: the part before the first space or tab, a trailing 1, 2 or 3 of both ignored).
    /// </summary>
    /// <exception cref="ArgumentException">Odd number of reads or names of a pair differ.</exception>
    public static (IReadOnlyList<SequencingRead> Reads1, IReadOnlyList<SequencingRead> Reads2) DeinterleaveReads(IReadOnlyList<SequencingRead> interleaved)
    {
        ArgumentNullException.ThrowIfNull(interleaved);
        if (interleaved.Count % 2 != 0) throw new ArgumentException("Interleaved input contains an odd number of reads.", nameof(interleaved));
        var a = new List<SequencingRead>(interleaved.Count / 2);
        var b = new List<SequencingRead>(interleaved.Count / 2);
        for (int i = 0; i < interleaved.Count; i += 2)
        {
            if (!RecordNamesMatch(interleaved[i].Name, interleaved[i + 1].Name))
                throw new ArgumentException($"Reads are improperly paired: '{interleaved[i].Name}' and '{interleaved[i + 1].Name}'.", nameof(interleaved));
            a.Add(interleaved[i]);
            b.Add(interleaved[i + 1]);
        }

        return (a, b);
    }

    /// <summary>Interleaves two read lists (read 1 of a pair, then read 2) for cutadapt's interleaved output.</summary>
    public static IReadOnlyList<SequencingRead> InterleaveReads(IReadOnlyList<SequencingRead> reads1, IReadOnlyList<SequencingRead> reads2)
    {
        ArgumentNullException.ThrowIfNull(reads1);
        ArgumentNullException.ThrowIfNull(reads2);
        if (reads1.Count != reads2.Count) throw new ArgumentException("Read 1 and read 2 must contain the same number of reads.", nameof(reads2));
        var result = new List<SequencingRead>(reads1.Count * 2);
        for (int i = 0; i < reads1.Count; i++) { result.Add(reads1[i]); result.Add(reads2[i]); }
        return result;
    }
}
