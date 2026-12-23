using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R19d, F1700-F1729) - the cutadapt read-processing pipeline for single-end and paired-end reads: unconditional cutting (-u/-U), --nextseq-trim,
// quality trimming (-q/-Q), adapter removal (-a/-g/-b for read 1, -A/-G/-B for read 2, --pair-adapters), -l, --trim-n, and the filters in cutadapt's order
// (-m, -M, --max-n, --max-ee, --discard-trimmed / --discard-untrimmed) with --pair-filter any|both|first.
// Source (text of the installed apt package cutadapt 4.4, read only): cutadapt/cli.py PipelineMaker.make (modifier order, `-m`/`-M` length pairs, the untrimmed pair-filter
// override), pipeline.py Pipeline._set_output / PairedEndPipeline (filter order), steps.py PairedEndFilter (pair modes), predicates.py (TooShort, TooLong, TooManyN,
// TooManyExpectedErrors, DiscardTrimmed, DiscardUntrimmed), modifiers.py (UnconditionalCutter, QualityTrimmer, NextseqQualityTrimmer, AdapterCutter, PairedAdapterCutter,
// Shortener, NEndTrimmer). Oracle: tools/review/oracles/B10/cutadapt44_paired_oracle.py (real cutadapt 4.4, outputs and --json read counts).
// Demultiplexing ({name}, {name1}/{name2}), the side outputs and --info-file/--rest-file/--wildcard-file: SequenceAssembler.CutadaptDemux.cs (B10 R25b).
// Not ported: --poly-a (4.4 and 5.2 differ, see F1364), --revcomp for pairs (cutadapt refuses it), renaming.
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
        /// <summary><c>--discard-trimmed</c>.</summary>
        public bool DiscardTrimmed { get; init; }
        /// <summary><c>--discard-untrimmed</c>.</summary>
        public bool DiscardUntrimmed { get; init; }
        /// <summary><c>--pair-filter</c> (default any).</summary>
        public CutadaptPairFilter PairFilter { get; init; } = CutadaptPairFilter.Any;
        /// <summary>cutadapt's adapter index for more than five anchored adapters (<c>false</c> = <c>--no-index</c>). <c>null</c> (default): on when demultiplexing
        /// (as the tool), off otherwise.</summary>
        public bool? AdapterIndex { get; init; }
        /// <summary>Score alignments as cutadapt 4.4 does (leading adapter deletions are not penalised) instead of the 5.x scoring of the port; this decides which of
        /// several adapters wins for anchored and non-internal 5' adapters with indels. Default false.</summary>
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
        /// <summary><c>--rest-file</c>: fill <see cref="CutadaptPipelineResult.RestText"/>.</summary>
        public bool WriteRest { get; init; }
        /// <summary><c>--wildcard-file</c>: fill <see cref="CutadaptPipelineResult.WildcardText"/>.</summary>
        public bool WriteWildcards { get; init; }
    }

    /// <summary>Read counts of <see cref="RunCutadaptPipeline"/> (pairs for paired input), as the <c>read_counts</c> of cutadapt's JSON report.</summary>
    public sealed record CutadaptPipelineCounts(int Input, int Output, int WithAdapter1, int WithAdapter2, int TooShort, int TooLong, int TooManyN,
        int TooManyExpectedErrors, int DiscardedTrimmed, int DiscardedUntrimmed);

    /// <summary>Surviving reads (read 2 is <c>null</c> for single-end input) and the counts. When demultiplexing, <see cref="Reads"/> holds every read written to
    /// one of the demultiplexed files (the untrimmed ones included), in input order.</summary>
    public sealed record CutadaptPipelineResult(IReadOnlyList<(SequencingRead Read1, SequencingRead? Read2)> Reads, CutadaptPipelineCounts Counts)
    {
        /// <summary>Every file cutadapt would write, by path: the records in order (files without records included). Filled for the paths given in the options.</summary>
        public IReadOnlyDictionary<string, IReadOnlyList<SequencingRead>> Files { get; init; } = new Dictionary<string, IReadOnlyList<SequencingRead>>();
        /// <summary>The <c>--info-file</c> text (<see cref="CutadaptPipelineOptions.WriteInfo"/>).</summary>
        public string? InfoText { get; init; }
        /// <summary>The <c>--rest-file</c> text (<see cref="CutadaptPipelineOptions.WriteRest"/>).</summary>
        public string? RestText { get; init; }
        /// <summary>The <c>--wildcard-file</c> text (<see cref="CutadaptPipelineOptions.WriteWildcards"/>).</summary>
        public string? WildcardText { get; init; }
    }

    /// <summary>
    /// Runs the cutadapt pipeline (see the file header for the order of the steps) over single-end reads (<paramref name="reads2"/> = null) or read pairs.
    /// </summary>
    /// <param name="reads1">Reads (read 1 of every pair).</param>
    /// <param name="reads2">Read 2 of every pair, same count and order, or null for single-end input.</param>
    /// <param name="options">Options; null = no processing.</param>
    /// <exception cref="ArgumentException">Counts differ, <c>--pair-adapters</c> with unequal or no adapters / <c>--times</c> &gt; 1, read 2 options on single-end input, a bad cut specification, qualities missing for quality options, or a quality character below the base.</exception>
    public static CutadaptPipelineResult RunCutadaptPipeline(IReadOnlyList<SequencingRead> reads1, IReadOnlyList<SequencingRead>? reads2, CutadaptPipelineOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads1);
        var o = options ?? new CutadaptPipelineOptions();
        bool paired = reads2 is not null;
        if (paired && reads2!.Count != reads1.Count)
            throw new ArgumentException("Read 1 and read 2 must contain the same number of reads.", nameof(reads2));
        if (!paired && (o.Adapters2.Count > 0 || o.Cut2.Count > 0 || o.QualityCutoff2 is not null || o.MinLength2 is not null || o.MaxLength2 is not null))
            throw new ArgumentException("Read 2 options (-A/-G/-B, -U, -Q, the second -m/-M length) need paired input.", nameof(options));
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
        var sink = CutadaptSink.Create(o, paired);
        bool useIndex = !o.PairAdapters && (o.AdapterIndex ?? sink.Demultiplexing);
        var c1 = o.Adapters1.Count > 0 ? CompileAdapters(o.Adapters1, o.ErrorRate, o.MinOverlap, o.Indels, o.AdapterWildcards, o.ReadWildcards, o.KmerHeuristic, useIndex, o.Cutadapt44Scoring) : null;
        var c2 = o.Adapters2.Count > 0 ? CompileAdapters(o.Adapters2, o.ErrorRate, o.MinOverlap, o.Indels, o.AdapterWildcards, o.ReadWildcards, o.KmerHeuristic, useIndex, o.Cutadapt44Scoring) : null;
        if (!o.PairAdapters && o.Action is AdapterAction.Retain or AdapterAction.Crop && o.Times > 1)
            throw new ArgumentException("'retain' and 'crop' cannot be combined with times > 1");
        var q1 = o.QualityCutoff1;
        var q2 = o.QualityCutoff2 ?? (paired ? o.QualityCutoff1 : null);

        // cli.py: when only one read has adapters, --discard-untrimmed looks at the pair as "both reads untrimmed"
        var untrimmedMode = paired && (o.Adapters1.Count == 0 || o.Adapters2.Count == 0) && (o.DiscardUntrimmed || o.UntrimmedOutput is not null) ? CutadaptPairFilter.Both : o.PairFilter;

        int n = reads1.Count;
        var output = new List<(SequencingRead, SequencingRead?)>();
        int with1 = 0, with2 = 0, tooShort = 0, tooLong = 0, tooManyN = 0, tooManyEe = 0, discTrimmed = 0, discUntrimmed = 0;
        for (int i = 0; i < n; i++)
        {
            var r1 = reads1[i];
            var r2 = paired ? reads2![i] : default;
            List<AdapterMatch>? matches1 = null, matches2 = null;
            var original1 = r1;
            // --action lowercase upper-cases the read object in place, which the info file sees when no earlier step made a copy of read 1
            if (o.Action == AdapterAction.Lowercase && !o.PairAdapters && c1 is not null && !o.Cut1.Any(c => c != 0) && o.NextSeqTrim is null && q1 is null)
                original1 = r1 with { Sequence = SequenceCase.ToUpperAscii(r1.Sequence) };
            // modifiers in cutadapt order, each applied to read 1 then read 2
            r1 = Cut(r1, o.Cut1);
            if (paired) r2 = Cut(r2, o.Cut2);
            if (o.NextSeqTrim is int ns)
            {
                r1 = NextSeq(r1, ns, o.QualityBase);
                if (paired) r2 = NextSeq(r2, ns, o.QualityBase);
            }

            if (q1 is { } qa) r1 = QualityTrim(r1, qa.Front, qa.Back, o.QualityBase);
            if (paired && q2 is { } qb) r2 = QualityTrim(r2, qb.Front, qb.Back, o.QualityBase);

            if (o.PairAdapters)
            {
                sink.Searched = r1.Sequence;
                var best = BestAdapterPair(c1!, c2!, r1.Sequence, r2.Sequence);
                if (best is { } bp)
                {
                    if (o.Action == AdapterAction.Lowercase && !o.Cut1.Any(c => c != 0) && o.NextSeqTrim is null && q1 is null)
                        original1 = r1 with { Sequence = SequenceCase.ToUpperAscii(r1.Sequence) };
                    r1 = ApplyOne(c1![bp], r1, o.Action, out matches1);
                    r2 = ApplyOne(c2![bp], r2, o.Action, out matches2);
                    with1++; with2++;
                    for (int m = 0; m < matches1.Count; m++) matches1[m] = matches1[m] with { AdapterIndex = bp };
                    for (int m = 0; m < matches2.Count; m++) matches2[m] = matches2[m] with { AdapterIndex = bp };
                }
            }
            else
            {
                if (c1 is not null)
                {
                    sink.Searched = r1.Sequence;
                    r1 = AdapterCut(c1, r1, o, out matches1);
                    if (matches1.Count > 0) with1++;
                }

                if (paired && c2 is not null) { r2 = AdapterCut(c2, r2, o, out matches2); if (matches2.Count > 0) with2++; }
            }

            int m1 = matches1?.Count ?? 0, m2 = matches2?.Count ?? 0;

            if (o.Length is int len)
            {
                r1 = Shorten(r1, len);
                if (paired) r2 = Shorten(r2, len);
            }

            if (o.TrimN)
            {
                r1 = TrimFlankingN(r1);
                if (paired) r2 = TrimFlankingN(r2);
            }

            // --rest-file, --info-file, --wildcard-file see every read 1 before the filters
            sink.Report(o, r1, original1, matches1);

            // filters (pipeline.py _set_output): -m, -M, --max-n, --max-ee, then the demultiplexer or --discard-trimmed / --discard-untrimmed / --untrimmed-output; the first one that fires consumes the pair
            if (Filtered(paired, o.PairFilter, o.MinLength1 is int a ? r1.Sequence.Length < a : null, paired && o.MinLength2 is int b ? r2.Sequence.Length < b : null))
            { tooShort++; sink.Write(o.TooShortOutput, o.TooShortPairedOutput, r1, r2); continue; }
            if (Filtered(paired, o.PairFilter, o.MaxLength1 is int a2 ? r1.Sequence.Length > a2 : null, paired && o.MaxLength2 is int b2 ? r2.Sequence.Length > b2 : null))
            { tooLong++; sink.Write(o.TooLongOutput, o.TooLongPairedOutput, r1, r2); continue; }
            if (o.MaxN is double maxN && Filtered(paired, o.PairFilter, TooManyN(r1.Sequence, maxN), paired ? TooManyN(r2.Sequence, maxN) : null)) { tooManyN++; continue; }
            if (o.MaxExpectedErrors is double maxEe && r1.Quality is not null
                && Filtered(paired, o.PairFilter, ExpectedErrors(r1.Quality) > maxEe, paired ? ExpectedErrors(r2.Quality ?? string.Empty) > maxEe : null)) { tooManyEe++; continue; }
            if (sink.Demultiplexing)
            {
                if (!sink.Demultiplex(r1, r2, matches1, matches2, out bool untrimmedDiscarded))
                {
                    if (untrimmedDiscarded) discUntrimmed++;
                    continue;
                }

                output.Add((r1, paired ? r2 : null));
                continue;
            }

            if (o.DiscardTrimmed && Filtered(paired, o.PairFilter, m1 > 0, paired ? m2 > 0 : null)) { discTrimmed++; continue; }
            if ((o.DiscardUntrimmed || o.UntrimmedOutput is not null) && Filtered(paired, untrimmedMode, m1 == 0, paired ? m2 == 0 : null))
            { discUntrimmed++; sink.Write(o.UntrimmedOutput, o.UntrimmedPairedOutput, r1, r2); continue; }
            output.Add((r1, paired ? r2 : null));
            sink.Write(o.Output, o.PairedOutput, r1, r2);
        }

        return sink.Result(new CutadaptPipelineResult(output, new CutadaptPipelineCounts(n, output.Count, with1, with2, tooShort, tooLong, tooManyN, tooManyEe, discTrimmed, discUntrimmed)));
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

    private static SequencingRead Cut(SequencingRead r, IReadOnlyList<int> cuts)
    {
        foreach (int c in cuts)
        {
            if (c > 0) r = SubRead(r, Math.Min(c, r.Sequence.Length), r.Sequence.Length);
            else if (c < 0) r = SubRead(r, 0, Math.Max(0, r.Sequence.Length + c));
        }

        return r;
    }

    private static SequencingRead SubRead(SequencingRead r, int start, int stop)
        => r with { Sequence = r.Sequence[start..stop], Quality = r.Quality?[start..stop] };

    private static byte[] DecodeQualities(SequencingRead r, int qualityBase)
    {
        if (r.Quality is null) throw new ArgumentException($"Read '{r.Name}' has no qualities; quality options need FASTQ input.");
        var d = new byte[r.Quality.Length];
        for (int i = 0; i < d.Length; i++)
        {
            int q = r.Quality[i] - qualityBase;
            if (q < 0 || q > 255) throw new ArgumentException($"Quality character at position {i} of read '{r.Name}' is below the quality base {qualityBase}.");
            d[i] = (byte)q;
        }

        return d;
    }

    private static SequencingRead NextSeq(SequencingRead r, int cutoff, int qualityBase)
        => SubRead(r, 0, NextSeqTrimIndex(r.Sequence, DecodeQualities(r, qualityBase), cutoff));

    private static SequencingRead QualityTrim(SequencingRead r, int front, int back, int qualityBase)
    {
        var (start, stop) = QualityTrimIndex(DecodeQualities(r, qualityBase), front, back);
        return SubRead(r, start, stop);
    }

    private static SequencingRead Shorten(SequencingRead r, int length)
        => length >= 0 ? SubRead(r, 0, Math.Min(length, r.Sequence.Length)) : SubRead(r, Math.Max(0, r.Sequence.Length + length), r.Sequence.Length);

    // modifiers.py NEndTrimmer: ^[Nn]+ and [Nn]+$
    private static SequencingRead TrimFlankingN(SequencingRead r)
    {
        string s = r.Sequence;
        int start = 0, stop = s.Length;
        while (start < stop && s[start] is 'N' or 'n') start++;
        while (stop > start && s[stop - 1] is 'N' or 'n') stop--;
        return SubRead(r, start, stop);
    }

    private static SequencingRead AdapterCut(ICompiledAdapter[] adapters, SequencingRead r, CutadaptPipelineOptions o, out List<AdapterMatch> found)
    {
        var (sequence, matches, from, to) = RunRoundsWithInterval(adapters, r.Sequence, o.Times, o.Action);
        found = matches;
        // lowercase upper-cases the whole read first; the length never changes there, so the interval is the whole read
        return r with { Sequence = sequence, Quality = r.Quality is null ? null : r.Quality[from..to] };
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

    private static SequencingRead ApplyOne(ICompiledAdapter adapter, SequencingRead r, AdapterAction action, out List<AdapterMatch> found)
    {
        var (sequence, matches, from, to) = RunRoundsWithInterval(new[] { adapter }, r.Sequence, 1, action);
        found = matches;
        return r with { Sequence = sequence, Quality = r.Quality is null ? null : r.Quality[from..to] };
    }

    // predicates.py TooManyN
    private static bool TooManyN(string sequence, double cutoff)
    {
        int n = 0;
        foreach (char c in sequence) if (c is 'N' or 'n') n++;
        if (cutoff < 1.0) return sequence.Length != 0 && (double)n / sequence.Length > cutoff;
        return n > cutoff;
    }

    // qualtrim.pyx expected_errors: sum of 10^(-Q/10) with dnaio's Phred+33 qualities
    private static double ExpectedErrors(string quality)
    {
        double e = 0.0;
        foreach (char c in quality) e += Math.Pow(10.0, -(c - 33) / 10.0);
        return e;
    }

    /// <summary>
    /// Splits an interleaved read list (cutadapt <c>--interleaved</c>: read 1 and read 2 of a pair follow each other) into the two read lists.
    /// Names must match pairwise (dnaio <c>record_names_match</c>: the part before the first whitespace, a trailing <c>/1</c> or <c>/2</c> ignored).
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
            if (PairBaseName(interleaved[i].Name) != PairBaseName(interleaved[i + 1].Name))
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

    private static string PairBaseName(string name)
    {
        var m = Regex.Match(name, @"^\S*");
        string w = m.Value;
        return w.EndsWith("/1", StringComparison.Ordinal) || w.EndsWith("/2", StringComparison.Ordinal) ? w[..^2] : w;
    }
}
