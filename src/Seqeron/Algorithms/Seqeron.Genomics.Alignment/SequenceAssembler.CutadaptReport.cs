using System.Globalization;
using System.Text;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R26b, F2453) - cutadapt's statistics report (--report full|minimal and the --json statistics) of RunCutadaptPipeline.
// Source (text of cutadapt 5.2, read only): report.py Statistics.collect / as_json, full_report, minimal_report, histogram_rows, ErrorRanges, AdjacentBaseStatistics,
// poly_a_report, format_filter_report; adapters.py EndStatistics (random_match_probabilities), *AdapterStatistics.add_match; statistics.py ReadLengthStatistics.
public static partial class SequenceAssembler
{
    /// <summary>One row of a "removed sequences" histogram: removed length, number of reads, number expected by chance and the counts per number of errors.</summary>
    public sealed record CutadaptTrimmedLength(int Length, int Count, double Expected, int MaxErrors, IReadOnlyList<int> ErrorCounts);

    /// <summary>Statistics of one end (5' or 3') of an adapter (cutadapt <c>EndStatistics</c>).</summary>
    /// <param name="Type">cutadapt <c>descriptive_identifier</c>, e.g. <c>regular_three_prime</c>.</param>
    /// <param name="Sequence">Adapter as searched (upper case, U as T, I as N).</param>
    /// <param name="ErrorRate">Maximum error rate.</param>
    /// <param name="Indels">Indels allowed.</param>
    /// <param name="AllowedErrorLengths">Entry i = the length up to which i errors are allowed; null for anchored adapters.</param>
    /// <param name="AllowedErrors">Errors allowed for the whole adapter (effective length).</param>
    /// <param name="AdjacentBases">Bases preceding the removed 3' adapter (keys A, C, G, T and "" = none/other); all zero for a 5' end.</param>
    /// <param name="DominantAdjacentBase">Base preceding more than 80 % of at least 20 matches (cutadapt warns), else null.</param>
    /// <param name="TrimmedLengths">Histogram of the removed lengths, ascending.</param>
    public sealed record CutadaptEndStatistics(string Type, string Sequence, double ErrorRate, bool Indels, IReadOnlyList<int>? AllowedErrorLengths, int AllowedErrors,
        IReadOnlyDictionary<string, int> AdjacentBases, string? DominantAdjacentBase, IReadOnlyList<CutadaptTrimmedLength> TrimmedLengths)
    {
        /// <summary>Number of trimmed reads at this end.</summary>
        public int Matches => TrimmedLengths.Sum(r => r.Count);
    }

    /// <summary>Statistics of one adapter. <see cref="FivePrime"/>/<see cref="ThreePrime"/> are null for an end the adapter type does not have.</summary>
    public sealed record CutadaptAdapterStatistics(string Name, bool Linked, string Description, int MinOverlap, int? MinOverlapBack, int ReverseComplemented,
        CutadaptEndStatistics? FivePrime, CutadaptEndStatistics? ThreePrime)
    {
        /// <summary>Reads trimmed with this adapter (both ends).</summary>
        public int TotalMatches => (FivePrime?.Matches ?? 0) + (ThreePrime?.Matches ?? 0);
    }

    /// <summary>
    /// The statistics cutadapt reports for a run (<see cref="CutadaptPipelineResult.Statistics"/>). Counts are reads for single-end and pairs for paired input;
    /// a filter that was not requested is null, as is every value of a step that did not run.
    /// </summary>
    public sealed record CutadaptStatistics
    {
        /// <summary>Paired input.</summary>
        public bool Paired { get; init; }
        /// <summary>Reads (pairs) processed.</summary>
        public int Reads { get; init; }
        /// <summary>Input bases of read 1 and read 2.</summary>
        public long BasePairs1 { get; init; }
        /// <summary>Input bases of read 2.</summary>
        public long BasePairs2 { get; init; }
        /// <summary>Reads with an adapter (read 1); null when no adapter was searched in read 1.</summary>
        public int? WithAdapter1 { get; init; }
        /// <summary>Reads with an adapter (read 2).</summary>
        public int? WithAdapter2 { get; init; }
        /// <summary>Reads that were reverse-complemented; null without <c>--revcomp</c>.</summary>
        public int? ReverseComplemented { get; init; }
        /// <summary>Filtered reads by cutadapt filter name (too_short, too_long, too_many_n, too_many_expected_errors, too_high_average_error_rate, casava_filtered, discard_trimmed,
        /// discard_untrimmed). cutadapt 5.2 (report.py FILTERS) has no entry for too_high_average_error_rate, so the reports omit it.</summary>
        public IReadOnlyDictionary<string, int> Filtered { get; init; } = new Dictionary<string, int>();
        /// <summary>Reads (pairs) written by the final step.</summary>
        public int Written { get; init; }
        /// <summary>Bases of the written read 1.</summary>
        public long WrittenBasePairs1 { get; init; }
        /// <summary>Bases of the written read 2.</summary>
        public long WrittenBasePairs2 { get; init; }
        /// <summary>Bases removed by quality trimming (<c>--nextseq-trim</c>, <c>-q</c>), read 1.</summary>
        public long? QualityTrimmed1 { get; init; }
        /// <summary>Bases removed by quality trimming, read 2.</summary>
        public long? QualityTrimmed2 { get; init; }
        /// <summary><c>--poly-a</c>: removed length → number of reads (read 1, including length 0).</summary>
        public IReadOnlyDictionary<int, int>? PolyATrimmedLengths1 { get; init; }
        /// <summary><c>--poly-a</c>: the same for read 2 (poly-T heads).</summary>
        public IReadOnlyDictionary<int, int>? PolyATrimmedLengths2 { get; init; }
        /// <summary>Adapters of read 1, in command-line order.</summary>
        public IReadOnlyList<CutadaptAdapterStatistics> Adapters1 { get; init; } = Array.Empty<CutadaptAdapterStatistics>();
        /// <summary>Adapters of read 2.</summary>
        public IReadOnlyList<CutadaptAdapterStatistics> Adapters2 { get; init; } = Array.Empty<CutadaptAdapterStatistics>();

        private static readonly (string Name, string Description)[] Filters =
        {
            ("too_short", "that were too short"), ("too_long", "that were too long"), ("too_many_n", "with too many N"),
            ("too_many_expected_errors", "with too many exp. errors"), ("casava_filtered", "failed CASAVA filter"),
            ("discard_trimmed", "discarded as trimmed"), ("discard_untrimmed", "discarded as untrimmed"),
        };

        private static long? Sum(long? a, long? b) => a is null || b is null ? a ?? b : a + b;
        private static long? Bases(IReadOnlyDictionary<int, int>? lengths) => lengths?.Sum(kv => (long)kv.Key * kv.Value);
        private static string PolyATitle(bool paired, int which)
        {
            if (!paired) return "Poly-A";
            return which == 0 ? "R1 poly-A" : "R2 poly-A";
        }

        private static string AdapterPrefix(bool paired, int which)
        {
            if (!paired) return "";
            return which == 0 ? "First read: " : "Second read: ";
        }

        private static string Number(long v) => v.ToString("N0", CultureInfo.InvariantCulture).PadLeft(13);
        private static string Percent(double part, double whole) => (whole == 0 ? 0.0 : part / whole * 100.0).ToString("F1", CultureInfo.InvariantCulture) + "%";

        /// <summary>cutadapt's full report (the text printed after a run, <c>--report=full</c>), without the header lines that name the program version and the command.
        /// The "expect" column uses <see cref="CutadaptPipelineOptions.GcContent"/>.</summary>
        public string FullReport()
        {
            if (Reads == 0) return "No reads processed!";
            var s = new StringBuilder();
            s.Append("\n=== Summary ===\n\n");
            if (Paired)
            {
                s.Append("Total read pairs processed:      ").Append(Number(Reads)).Append('\n');
                if (WithAdapter1 is int w1) s.Append("  Read 1 with adapter:           ").Append(Number(w1)).Append(" (").Append(Percent(w1, Reads)).Append(")\n");
                if (WithAdapter2 is int w2) s.Append("  Read 2 with adapter:           ").Append(Number(w2)).Append(" (").Append(Percent(w2, Reads)).Append(")\n");
            }
            else
            {
                s.Append("Total reads processed:           ").Append(Number(Reads)).Append('\n');
                if (WithAdapter1 is int w) s.Append("Reads with adapters:             ").Append(Number(w)).Append(" (").Append(Percent(w, Reads)).Append(")\n");
            }

            if (ReverseComplemented is int rc) s.Append("Reverse-complemented:            ").Append(Number(rc)).Append(" (").Append(Percent(rc, Reads)).Append(")\n");
            string pairs = Paired ? "Pairs" : "Reads";
            var filters = Filters.Where(f => Filtered.ContainsKey(f.Name)).ToList();
            if (filters.Count > 0)
            {
                s.Append("\n== Read fate breakdown ==\n");
                foreach (var (name, description) in filters)
                    s.Append(pairs).Append(' ').Append((description + ":").PadRight(27)).Append(Number(Filtered[name])).Append(" (").Append(Percent(Filtered[name], Reads)).Append(")\n");
            }

            long total = BasePairs1 + BasePairs2;
            s.Append(pairs).Append(" written (passing filters): ").Append(Number(Written)).Append(" (").Append(Percent(Written, Reads)).Append(")\n\n");
            s.Append("Total basepairs processed: ").Append(Number(total)).Append(" bp\n");
            void PerRead(long a, long b) => s.Append("  Read 1: ").Append(Number(a)).Append(" bp\n").Append("  Read 2: ").Append(Number(b)).Append(" bp\n");
            void Trimmed(string label, long? one, long? two)
            {
                if (Sum(one, two) is not long sum) return;
                s.Append(label).Append(Number(sum)).Append(" bp (").Append(Percent(sum, total)).Append(")\n");
                if (!Paired) return;
                if (one is long a) s.Append("  Read 1: ").Append(Number(a)).Append(" bp\n");
                if (two is long b) s.Append("  Read 2: ").Append(Number(b)).Append(" bp\n");
            }

            if (Paired) PerRead(BasePairs1, BasePairs2);
            Trimmed("Quality-trimmed:           ", QualityTrimmed1, QualityTrimmed2);
            Trimmed("Poly-A-trimmed:            ", Bases(PolyATrimmedLengths1), Bases(PolyATrimmedLengths2));
            long written = WrittenBasePairs1 + WrittenBasePairs2;
            s.Append("Total written (filtered):  ").Append(Number(written)).Append(" bp (").Append(Percent(written, total)).Append(")\n");
            if (Paired) PerRead(WrittenBasePairs1, WrittenBasePairs2);
            s.Append('\n');

            bool warning = false;
            for (int which = 0; which < 2; which++)
            {
                foreach (var a in which == 0 ? Adapters1 : Adapters2)
                    AppendAdapter(s, a, AdapterPrefix(Paired, which), ref warning);
                var polyA = which == 0 ? PolyATrimmedLengths1 : PolyATrimmedLengths2;
                if (polyA is not null)
                {
                    s.Append("=== ").Append(PolyATitle(Paired, which)).Append(" trimmed ===\n\nlength\tcount\n");
                    foreach (var (length, count) in polyA.OrderBy(kv => kv.Key))
                        s.Append(length).Append('\t').Append(count).Append('\n');
                    s.Append("\n\n");
                }
            }

            if (warning)
                s.Append("WARNING:\n    One or more of your adapter sequences may be incomplete.\n    Please see the detailed output above.\n");
            return s.ToString().TrimEnd();
        }

        private void AppendAdapter(StringBuilder s, CutadaptAdapterStatistics a, string extra, ref bool warning)
        {
            int front = a.FivePrime?.Matches ?? 0, back = a.ThreePrime?.Matches ?? 0, total = front + back;
            s.Append("=== ").Append(extra).Append("Adapter ").Append(a.Name).Append(" ===\n\n");
            if (a.Linked)
                s.Append("Sequence: ").Append(a.FivePrime!.Sequence).Append("...").Append(a.ThreePrime!.Sequence).Append("; Type: linked; Length: ")
                    .Append(a.FivePrime.Sequence.Length).Append('+').Append(a.ThreePrime.Sequence.Length)
                    .Append("; 5' trimmed: ").Append(front).Append(" times; 3' trimmed: ").Append(back).Append(" times");
            else
            {
                var end = (a.FivePrime ?? a.ThreePrime)!;
                s.Append("Sequence: ").Append(end.Sequence).Append("; Type: ").Append(a.Description).Append("; Length: ").Append(end.Sequence.Length)
                    .Append("; Trimmed: ").Append(total).Append(" times");
            }

            if (ReverseComplemented is null) s.Append('\n');
            else s.Append("; Reverse-complemented: ").Append(a.ReverseComplemented).Append(" times\n");
            if (total == 0)
            {
                s.Append('\n');
                return;
            }

            static string Errors(CutadaptEndStatistics e)
            {
                if (e.AllowedErrorLengths is not { } l)
                    return "No. of allowed errors: " + e.AllowedErrors.ToString(CultureInfo.InvariantCulture) + "\n";
                var t = new StringBuilder("No. of allowed errors:\n");
                int previous = 1;
                for (int i = 0; i + 1 < l.Count; i++)
                {
                    t.Append(previous).Append('-').Append(l[i]).Append(" bp: ").Append(i).Append("; ");
                    previous = l[i] + 1;
                }

                if (previous == l[^1]) t.Append(previous);
                else t.Append(previous).Append('-').Append(l[^1]);
                return t.Append(" bp: ").Append(l.Count - 1).Append('\n').ToString();
            }

            static string Histogram(CutadaptEndStatistics e)
            {
                var t = new StringBuilder("length\tcount\texpect\tmax.err\terror counts\n");
                foreach (var r in e.TrimmedLengths)
                    t.Append(r.Length).Append('\t').Append(r.Count).Append('\t').Append(r.Expected.ToString("F1", CultureInfo.InvariantCulture)).Append('\t')
                        .Append(r.MaxErrors).Append('\t').Append(string.Join(' ', r.ErrorCounts)).Append('\n');
                return t.Append('\n').ToString();
            }

            void Line(string text) => s.Append(text).Append('\n');
            if (a.Linked)
            {
                Line("");
                Line($"Minimum overlap: {a.MinOverlap}+{a.MinOverlapBack}");
                Line(Errors(a.FivePrime!));
                Line(Errors(a.ThreePrime!));
                Line("Overview of removed sequences at 5' end");
                Line(Histogram(a.FivePrime!));
                Line("");
                Line("Overview of removed sequences at 3' end");
                Line(Histogram(a.ThreePrime!));
            }
            else if (a.FivePrime is not null && a.ThreePrime is not null)
            {
                Line($"{front} times, it overlapped the 5' end of a read");
                Line($"{back} times, it overlapped the 3' end or was within the read");
                Line("");
                Line($"Minimum overlap: {a.MinOverlap}");
                Line(Errors(a.FivePrime));
                Line("Overview of removed sequences (5')");
                Line(Histogram(a.FivePrime));
                Line("");
                Line("Overview of removed sequences (3' or within)");
                Line(Histogram(a.ThreePrime));
            }
            else
            {
                var end = (a.FivePrime ?? a.ThreePrime)!;
                Line("");
                if (end.AllowedErrorLengths is not null) Line($"Minimum overlap: {a.MinOverlap}");
                Line(Errors(end));
                if (a.ThreePrime is not null)
                {
                    warning |= end.DominantAdjacentBase is not null;
                    Line(AdjacentBasesText(end));
                }

                Line("Overview of removed sequences");
                Line(Histogram(end));
            }
        }

        private static string AdjacentBasesText(CutadaptEndStatistics end)
        {
            int total = end.AdjacentBases.Values.Sum();
            if (total == 0) return "";
            var t = new StringBuilder("Bases preceding removed adapters:\n");
            foreach (string b in AdjacentBaseKeys)
                t.Append("  ").Append(b.Length == 0 ? "none/other" : b).Append(": ").Append(Percent(end.AdjacentBases[b], total)).Append('\n');
            if (end.DominantAdjacentBase is { } warn)
                t.Append("WARNING:\n    The adapter is preceded by '").Append(warn).Append("' extremely often.\n")
                    .Append("    The provided adapter sequence could be incomplete at its 5' end.\n    Ignore this warning when trimming primers.\n");
            return t.ToString();
        }

        /// <summary>cutadapt's two-line tab-separated report (<c>--report=minimal</c>): the column names and the values.</summary>
        public string MinimalReport()
        {
            bool warn = Adapters1.Concat(Adapters2).Any(a => !a.Linked && a.FivePrime is null && a.ThreePrime?.DominantAdjacentBase is not null);
            int Get(string name) => Filtered.GetValueOrDefault(name);
            var header = new List<string> { "status", "in_reads", "in_bp", "too_short", "too_long", "too_many_n", "out_reads", "w/adapters", "qualtrim_bp", "out_bp" };
            var fields = new List<object> { warn ? "WARN" : "OK", Reads, BasePairs1 + BasePairs2, Get("too_short"), Get("too_long"), Get("too_many_n"), Written,
                WithAdapter1 ?? 0, QualityTrimmed1 ?? 0, WrittenBasePairs1 };
            if (Paired)
            {
                header.AddRange(new[] { "w/adapters2", "qualtrim2_bp", "out2_bp" });
                fields.AddRange(new object[] { WithAdapter2 ?? 0, QualityTrimmed2 ?? 0, WrittenBasePairs2 });
            }

            return string.Join('\t', header) + "\n" + string.Join('\t', fields.Select(f => Convert.ToString(f, CultureInfo.InvariantCulture)));
        }

        /// <summary>The statistics part of cutadapt's <c>--json</c> report (<c>read_counts</c>, <c>basepair_counts</c>, <c>adapters_read1/2</c>,
        /// <c>poly_a_trimmed_read1/2</c>); the run description (tag, versions, command line, input paths) is not included.</summary>
        public string ToJson()
        {
            using var buffer = new MemoryStream();
            using (var w = new Utf8JsonWriter(buffer, new JsonWriterOptions { Indented = true, Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping }))
            {
                void Num(string name, long? v)
                {
                    if (v is long x) w.WriteNumber(name, x);
                    else w.WriteNull(name);
                }

                w.WriteStartObject();
                w.WriteStartObject("read_counts");
                w.WriteNumber("input", Reads);
                w.WriteStartObject("filtered");
                foreach (var (name, _) in Filters)
                    Num(name, Filtered.TryGetValue(name, out int v) ? v : null);
                w.WriteEndObject();
                w.WriteNumber("output", Written);
                Num("reverse_complemented", ReverseComplemented);
                Num("read1_with_adapter", WithAdapter1);
                Num("read2_with_adapter", Paired ? WithAdapter2 : null);
                w.WriteEndObject();
                w.WriteStartObject("basepair_counts");
                w.WriteNumber("input", BasePairs1 + BasePairs2);
                w.WriteNumber("input_read1", BasePairs1);
                Num("input_read2", Paired ? BasePairs2 : null);
                Num("quality_trimmed", Sum(QualityTrimmed1, QualityTrimmed2));
                Num("quality_trimmed_read1", QualityTrimmed1);
                Num("quality_trimmed_read2", QualityTrimmed2);
                Num("poly_a_trimmed", Sum(Bases(PolyATrimmedLengths1), Bases(PolyATrimmedLengths2)));
                Num("poly_a_trimmed_read1", Bases(PolyATrimmedLengths1));
                Num("poly_a_trimmed_read2", Bases(PolyATrimmedLengths2));
                w.WriteNumber("output", WrittenBasePairs1 + WrittenBasePairs2);
                w.WriteNumber("output_read1", WrittenBasePairs1);
                Num("output_read2", Paired ? WrittenBasePairs2 : null);
                w.WriteEndObject();

                void Adapters(string name, IReadOnlyList<CutadaptAdapterStatistics> list)
                {
                    w.WriteStartArray(name);
                    foreach (var a in list)
                    {
                        w.WriteStartObject();
                        w.WriteString("name", a.Name);
                        w.WriteNumber("total_matches", a.TotalMatches);
                        Num("on_reverse_complement", ReverseComplemented is > 0 ? a.ReverseComplemented : null);
                        w.WriteBoolean("linked", a.Linked);
                        End("five_prime_end", a.FivePrime);
                        End("three_prime_end", a.ThreePrime);
                        w.WriteEndObject();
                    }

                    w.WriteEndArray();
                }

                void End(string name, CutadaptEndStatistics? e)
                {
                    if (e is null) { w.WriteNull(name); return; }
                    w.WriteStartObject(name);
                    w.WriteString("type", e.Type);
                    w.WriteString("sequence", e.Sequence);
                    w.WriteNumber("error_rate", e.ErrorRate);
                    w.WriteBoolean("indels", e.Indels);
                    if (e.AllowedErrorLengths is null) w.WriteNull("error_lengths");
                    else
                    {
                        w.WriteStartArray("error_lengths");
                        foreach (int l in e.AllowedErrorLengths) w.WriteNumberValue(l);
                        w.WriteEndArray();
                    }

                    w.WriteNumber("matches", e.Matches);
                    if (e.AdjacentBases.Values.Sum() == 0) w.WriteNull("adjacent_bases");
                    else
                    {
                        w.WriteStartObject("adjacent_bases");
                        foreach (string b in AdjacentBaseKeys) w.WriteNumber(b, e.AdjacentBases[b]);
                        w.WriteEndObject();
                    }

                    if (e.DominantAdjacentBase is null) w.WriteNull("dominant_adjacent_base");
                    else w.WriteString("dominant_adjacent_base", e.DominantAdjacentBase);
                    w.WriteStartArray("trimmed_lengths");
                    foreach (var r in e.TrimmedLengths)
                    {
                        w.WriteStartObject();
                        w.WriteNumber("len", r.Length);
                        w.WriteNumber("expect", double.Parse(r.Expected.ToString("F1", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture));
                        w.WriteStartArray("counts");
                        foreach (int c in r.ErrorCounts) w.WriteNumberValue(c);
                        w.WriteEndArray();
                        w.WriteEndObject();
                    }

                    w.WriteEndArray();
                    w.WriteEndObject();
                }

                void PolyA(string name, IReadOnlyDictionary<int, int>? lengths)
                {
                    if (lengths is null) { w.WriteNull(name); return; }
                    w.WriteStartArray(name);
                    foreach (var (length, count) in lengths.OrderBy(kv => kv.Key))
                    {
                        w.WriteStartObject();
                        w.WriteNumber("len", length);
                        w.WriteNumber("count", count);
                        w.WriteEndObject();
                    }

                    w.WriteEndArray();
                }

                Adapters("adapters_read1", Adapters1);
                if (Paired) Adapters("adapters_read2", Adapters2);
                else w.WriteNull("adapters_read2");
                PolyA("poly_a_trimmed_read1", PolyATrimmedLengths1);
                PolyA("poly_a_trimmed_read2", PolyATrimmedLengths2);
                w.WriteEndObject();
            }

            return Encoding.UTF8.GetString(buffer.ToArray());
        }
    }

    private const int MaxReportedErrorLengths = 1_000_000;

    private static readonly string[] AdjacentBaseKeys = { "A", "C", "G", "T", "" };

    /// <summary>adapters.py <c>EndStatistics</c>: what was removed at one end of one adapter.</summary>
    private sealed class EndCollector
    {
        private readonly CompiledAdapter _adapter;
        private readonly SortedDictionary<int, SortedDictionary<int, int>> _errors = new();
        private readonly Dictionary<string, int> _adjacent = AdjacentBaseKeys.ToDictionary(b => b, _ => 0);

        public EndCollector(CompiledAdapter adapter) => _adapter = adapter;

        // *AdapterStatistics.add_match: the removed length; for a 3' end also the base preceding the match
        public void Add(AdapterMatch m, string searched)
        {
            int length = m.Removed5Prime ? m.ReadStop : searched.Length - m.ReadStart;
            if (!_errors.TryGetValue(length, out var counts))
                _errors[length] = counts = new SortedDictionary<int, int>();
            counts[m.Errors] = counts.GetValueOrDefault(m.Errors) + 1;
            if (m.Removed5Prime) return;
            string adjacent = CutadaptSink.Slice(searched, m.ReadStart - 1, m.ReadStart);
            _adjacent[_adjacent.ContainsKey(adjacent) ? adjacent : ""]++;
        }

        public CutadaptEndStatistics Build(long reads, double gcContent)
        {
            string sequence = _adapter.Sequence;
            double rate = _adapter.MaxErrorRate;
            // EndStatistics.random_match_probabilities (the adapter is read from the 3' end for 5' adapter classes)
            string oriented = _adapter.Type is AdapterType.Front or AdapterType.NonInternalFront or AdapterType.AnchoredFront
                ? string.Concat(sequence.Reverse()) : sequence;
            string gcBases = _adapter.HasWildcards ? "CGRYSKMBDHVN" : "GC";
            var probabilities = new double[oriented.Length + 1];
            probabilities[0] = 1.0;
            for (int i = 0; i < oriented.Length; i++)
                probabilities[i + 1] = probabilities[i] * ((gcBases.Contains(oriented[i]) ? gcContent : 1.0 - gcContent) / 2.0);

            bool partial = _adapter.Type is not (AdapterType.AnchoredBack or AdapterType.AnchoredFront);
            int effective = _adapter.EffectiveLength;
            IReadOnlyList<int>? errorLengths = null;
            if (partial)
            {
                // report.py ErrorRanges
                // one entry per allowed error: cutadapt runs out of memory on an absurd count (F2840)
                if (rate * effective > MaxReportedErrorLengths)
                    throw new ArgumentException(
                        $"The error rate {rate.ToString(CultureInfo.InvariantCulture)} is too large for the report, which lists one length per allowed error (at most {MaxReportedErrorLengths}).");
                var l = new List<int>();
                for (int e = 1; e <= (int)(rate * effective); e++) l.Add((int)(e / rate) - 1);
                if (l.Count == 0 || l[^1] < effective) l.Add(effective);
                errorLengths = l;
            }

            var rows = _errors.Select(kv =>
            {
                int max = kv.Value.Keys.Max();
                return new CutadaptTrimmedLength(kv.Key, kv.Value.Values.Sum(), reads * probabilities[Math.Max(0, Math.Min(sequence.Length, kv.Key))],
                    (int)(rate * Math.Min(kv.Key, effective)), Enumerable.Range(0, max + 1).Select(e => kv.Value.GetValueOrDefault(e)).ToArray());
            }).ToArray();

            // report.py AdjacentBaseStatistics: warn when one base precedes more than 80 % of at least 20 matches
            int total = _adjacent.Values.Sum();
            string? dominant = total >= 20 ? AdjacentBaseKeys.LastOrDefault(b => b.Length > 0 && 1.0 * _adjacent[b] / total > 0.8) : null;
            string type = _adapter.Type switch
            {
                AdapterType.Back => _adapter.Rightmost ? "rightmost_three_prime" : "regular_three_prime",
                AdapterType.Front => _adapter.Rightmost ? "rightmost_five_prime" : "regular_five_prime",
                AdapterType.Anywhere => "anywhere",
                AdapterType.NonInternalBack => "noninternal_three_prime",
                AdapterType.NonInternalFront => "noninternal_five_prime",
                AdapterType.AnchoredBack => "anchored_three_prime",
                _ => "anchored_five_prime",
            };
            return new CutadaptEndStatistics(type, sequence, rate, _adapter.Indels, errorLengths, (int)(rate * effective),
                new Dictionary<string, int>(_adjacent), dominant, rows);
        }
    }

    /// <summary>adapters.py <c>SingleAdapterStatistics</c> / <c>AnywhereAdapterStatistics</c> / <c>LinkedAdapterStatistics</c> of one adapter.</summary>
    private sealed class AdapterCollector
    {
        private readonly string _name, _description;
        private readonly CompiledAdapter _first;
        private readonly CompiledAdapter? _back;
        private readonly bool _linked;
        private readonly EndCollector? _five, _three;
        public int ReverseComplemented;

        public AdapterCollector(string name, ICompiledAdapter compiled)
        {
            _name = name;
            if (compiled is CompiledLinked linked)
            {
                (_linked, _first, _back) = (true, linked.Front, linked.Back);
                (_five, _three) = (new EndCollector(linked.Front), new EndCollector(linked.Back));
                _description = "linked";
                return;
            }

            var a = (CompiledAdapter)compiled;
            _first = a;
            if (a.Type is AdapterType.Anywhere)
                (_five, _three) = (new EndCollector(a), new EndCollector(a));
            else if (a.Type is AdapterType.Front or AdapterType.NonInternalFront or AdapterType.AnchoredFront)
                _five = new EndCollector(a);
            else
                _three = new EndCollector(a);
            _description = a.Type switch
            {
                AdapterType.Back => a.Rightmost ? "rightmost 3'" : "regular 3'",
                AdapterType.Front => a.Rightmost ? "rightmost 5'" : "regular 5'",
                AdapterType.Anywhere => "variable 5'/3'",
                AdapterType.NonInternalBack => "non-internal 3'",
                AdapterType.NonInternalFront => "non-internal 5'",
                AdapterType.AnchoredBack => "anchored 3'",
                _ => "anchored 5'",
            };
        }

        public void Add(AdapterMatch m, string searched)
        {
            if (_linked)
            {
                // LinkedAdapterStatistics.add_match: the 3' part was searched in the read after the 5' part was removed
                string current = searched;
                foreach (var part in m.Parts!)
                {
                    (part.Removed5Prime ? _five! : _three!).Add(part, current);
                    if (part.Removed5Prime) current = current[part.ReadStop..];
                }

                return;
            }

            (m.Removed5Prime ? _five! : _three!).Add(m, searched);
        }

        public CutadaptAdapterStatistics Build(long reads, double gcContent)
            => new(_name, _linked, _description, _first.MinimumOverlap, _back?.MinimumOverlap, ReverseComplemented, _five?.Build(reads, gcContent), _three?.Build(reads, gcContent));
    }
}
