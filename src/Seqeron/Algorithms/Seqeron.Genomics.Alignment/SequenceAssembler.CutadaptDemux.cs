using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R25b, F2341-F2343) - cutadapt demultiplexing, side outputs and the info / rest / wildcard files of RunCutadaptPipeline.
// Source (text of the installed apt package cutadapt 4.4, read only): cli.py open_output_files / open_demultiplex_out / open_combinatorial_out / determine_demultiplex_mode /
// complain_about_duplicate_paths / check_arguments, steps.py Demultiplexer / PairedDemultiplexer / CombinatorialDemultiplexer / RestFileWriter / InfoFileWriter /
// WildcardFileWriter, adapters.py get_info_records / rest / wildcards / _generate_adapter_name. Oracle: tools/review/oracles/B10/cutadapt44_demux_oracle.py.
public static partial class SequenceAssembler
{
    /// <summary>
    /// The adapter names cutadapt uses for <c>{name}</c> / <c>{name1}</c> / <c>{name2}</c> and in the info file: the specification's name, else consecutive numbers
    /// starting with 1 over the unnamed adapters of read 1 and then of read 2.
    /// </summary>
    public static (IReadOnlyList<string> Names1, IReadOnlyList<string> Names2) CutadaptAdapterNames(
        IReadOnlyList<IAdapterSpec> adapters1, IReadOnlyList<IAdapterSpec>? adapters2 = null)
    {
        ArgumentNullException.ThrowIfNull(adapters1);
        int next = 1;
        List<string> Name(IReadOnlyList<IAdapterSpec> list) => list.Select(a => a?.Name ?? (next++).ToString(System.Globalization.CultureInfo.InvariantCulture)).ToList();
        var first = Name(adapters1);
        return (first, Name(adapters2 ?? Array.Empty<IAdapterSpec>()));
    }

    private sealed class CutadaptSink
    {
        private readonly Dictionary<string, List<SequencingRead>> _files = new(StringComparer.Ordinal);
        private Dictionary<string, (string Path1, string? Path2)>? _byName;
        private Dictionary<(string?, string?), (string Path1, string Path2)>? _combinatorial;
        private (string Path1, string? Path2)? _untrimmed;
        private IReadOnlyList<string> _names1 = [], _names2 = [];
        private IReadOnlyList<IAdapterSpec> _adapters1 = [];
        private StringBuilder? _info, _info2, _rest, _wildcards;
        private bool _paired;

        public bool Demultiplexing => _byName is not null || _combinatorial is not null;

        public bool Combinatorial => _combinatorial is not null;

        private void Open(string path)
        {
            if (!_files.ContainsKey(path)) _files[path] = [];
        }

        public static CutadaptSink Create(CutadaptPipelineOptions o, bool paired)
        {
            var sink = new CutadaptSink { _paired = paired, _adapters1 = o.Adapters1 };
            (sink._names1, sink._names2) = CutadaptAdapterNames(o.Adapters1, o.Adapters2);
            if (o.WriteInfo) sink._info = new StringBuilder();
            // cli.py: --info-file-paired is only used together with --info-file
            if (o.WriteInfo && o.WriteInfoPaired) sink._info2 = new StringBuilder();
            if (o.WriteRest) sink._rest = new StringBuilder();
            if (o.WriteWildcards) sink._wildcards = new StringBuilder();

            if (!paired && (o.PairedOutput ?? o.UntrimmedPairedOutput ?? o.TooShortPairedOutput ?? o.TooLongPairedOutput) is not null)
                throw new ArgumentException("Paired output options need paired input.", nameof(o));
            if (paired && o.PairedOutput is not null && o.Output is null)
                throw new ArgumentException("When you use -p or --paired-output, you must also use the -o option.", nameof(o));
            if (paired && o.Output is not null && o.PairedOutput is null)
                throw new ArgumentException("Paired input with -o needs -p (a second output file); interleave the result otherwise.", nameof(o));
            if (paired)
                foreach (var (a, b, name) in new[] { (o.UntrimmedOutput, o.UntrimmedPairedOutput, "untrimmed"), (o.TooShortOutput, o.TooShortPairedOutput, "too-short"), (o.TooLongOutput, o.TooLongPairedOutput, "too-long") })
                    if (a is null != b is null)
                        throw new ArgumentException($"When trimming paired-end data, you must use either none or both of the --{name}-output/--{name}-paired-output options.", nameof(o));
            if (o.MinLength1 is null && o.MinLength2 is null && (o.TooShortOutput ?? o.TooShortPairedOutput) is not null)
                throw new ArgumentException("When --too-short-output or --too-short-paired-output are used, a minimum length must be provided with -m/--minimum-length", nameof(o));
            if (o.MaxLength1 is null && o.MaxLength2 is null && (o.TooLongOutput ?? o.TooLongPairedOutput) is not null)
                throw new ArgumentException("When --too-long-output or --too-long-paired-output are used, a maximum length must be provided with -M/--maximum-length", nameof(o));
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (string? path in new[] { o.TooShortOutput, o.TooShortPairedOutput, o.TooLongOutput, o.TooLongPairedOutput, o.UntrimmedOutput, o.UntrimmedPairedOutput, o.Output, o.PairedOutput })
                if (path is not null && !seen.Add(path))
                    throw new ArgumentException($"Path {path} specified more than once as an output file. This is not supported at the moment.", nameof(o));
            if ((o.DiscardTrimmed ? 1 : 0) + (o.DiscardUntrimmed ? 1 : 0) + (o.UntrimmedOutput is not null ? 1 : 0) > 1)
                throw new ArgumentException("Only one of the --discard-trimmed, --discard-untrimmed and --untrimmed-output options can be used at the same time.", nameof(o));

            // determine_demultiplex_mode
            bool demux = o.Output is not null && o.Output.Contains("{name}", StringComparison.Ordinal);
            if (o.PairedOutput is not null && demux != o.PairedOutput.Contains("{name}", StringComparison.Ordinal))
                throw new ArgumentException("When demultiplexing paired-end data, \"{name}\" must appear in both output file names (-o and -p)", nameof(o));
            bool Both(string? p) => p is not null && p.Contains("{name1}", StringComparison.Ordinal) && p.Contains("{name2}", StringComparison.Ordinal);
            bool combinatorial = Both(o.Output) && Both(o.PairedOutput);
            if (demux && combinatorial)
                throw new ArgumentException("You cannot combine {name} with {name1} and {name2}", nameof(o));
            if (demux || combinatorial)
            {
                if (o.DiscardTrimmed)
                    throw new ArgumentException("Do not use --discard-trimmed when demultiplexing.", nameof(o));
                if (combinatorial && o.PairAdapters)
                    throw new ArgumentException("With --pair-adapters, you can only use {name} in your output file name template, not {name1} and {name2} (no combinatorial demultiplexing).", nameof(o));
                if (combinatorial && (o.UntrimmedOutput ?? o.UntrimmedPairedOutput) is not null)
                    throw new ArgumentException("Combinatorial demultiplexing (with {name1} and {name2}) cannot be combined with --untrimmed-output or --untrimmed-paired-output", nameof(o));
                if (sink._names1.Concat(sink._names2).Any(n => n == "unknown"))
                    throw new ArgumentException("An adapter named 'unknown' would share its file with the untrimmed reads.", nameof(o));
            }

            if (demux)
            {
                sink._byName = new Dictionary<string, (string, string?)>(StringComparer.Ordinal);
                foreach (string name in sink._names1)
                    sink._byName[name] = (o.Output!.Replace("{name}", name, StringComparison.Ordinal), o.PairedOutput?.Replace("{name}", name, StringComparison.Ordinal));
                if (!o.DiscardUntrimmed)
                    sink._untrimmed = (o.UntrimmedOutput ?? o.Output!.Replace("{name}", "unknown", StringComparison.Ordinal),
                        o.PairedOutput is null ? null : o.UntrimmedPairedOutput ?? o.PairedOutput.Replace("{name}", "unknown", StringComparison.Ordinal));
                foreach (var (p1, p2) in sink._byName.Values.Concat(sink._untrimmed is { } u ? new[] { u } : []))
                {
                    sink.Open(p1);
                    if (p2 is not null) sink.Open(p2);
                }
            }
            else if (combinatorial)
            {
                sink._combinatorial = new Dictionary<(string?, string?), (string, string)>();
                var keys = sink._names1.SelectMany(a => sink._names2.Select(b => ((string?)a, (string?)b))).ToList();
                if (!o.DiscardUntrimmed)
                {
                    keys.Add((null, null));
                    keys.AddRange(sink._names2.Select(b => ((string?)null, (string?)b)));
                    keys.AddRange(sink._names1.Select(a => ((string?)a, (string?)null)));
                }

                foreach (var key in keys)
                {
                    string Fill(string template) => template.Replace("{name1}", key.Item1 ?? "unknown", StringComparison.Ordinal).Replace("{name2}", key.Item2 ?? "unknown", StringComparison.Ordinal);
                    var paths = (Fill(o.Output!), Fill(o.PairedOutput!));
                    sink._combinatorial[key] = paths;
                    sink.Open(paths.Item1);
                    sink.Open(paths.Item2);
                }
            }
            else
            {
                foreach (string? p in new[] { o.Output, o.PairedOutput, o.UntrimmedOutput, o.UntrimmedPairedOutput })
                    if (p is not null) sink.Open(p);
            }

            if (o.MinLength1 is not null || o.MinLength2 is not null)
                foreach (string? p in new[] { o.TooShortOutput, o.TooShortPairedOutput })
                    if (p is not null) sink.Open(p);
            if (o.MaxLength1 is not null || o.MaxLength2 is not null)
                foreach (string? p in new[] { o.TooLongOutput, o.TooLongPairedOutput })
                    if (p is not null) sink.Open(p);
            return sink;
        }

        public void Write(string? path1, string? path2, SequencingRead read1, SequencingRead read2)
        {
            if (path1 is not null && _files.TryGetValue(path1, out var f1)) f1.Add(read1);
            if (_paired && path2 is not null && _files.TryGetValue(path2, out var f2)) f2.Add(read2);
        }

        // steps.py Demultiplexer / PairedDemultiplexer / CombinatorialDemultiplexer: the adapter of the last match
        public bool Demultiplex(SequencingRead read1, SequencingRead read2, List<AdapterMatch>? matches1, List<AdapterMatch>? matches2, out bool untrimmedDiscarded)
        {
            untrimmedDiscarded = false;
            string? name1 = matches1 is { Count: > 0 } ? _names1[matches1[^1].AdapterIndex] : null;
            if (_combinatorial is not null)
            {
                string? name2 = matches2 is { Count: > 0 } ? _names2[matches2[^1].AdapterIndex] : null;
                if (!_combinatorial.TryGetValue((name1, name2), out var paths)) return false;
                Write(paths.Path1, paths.Path2, read1, read2);
                return true;
            }

            if (name1 is not null)
            {
                var (p1, p2) = _byName![name1];
                Write(p1, p2, read1, read2);
                return true;
            }

            if (_untrimmed is { } u)
            {
                Write(u.Path1, u.Path2, read1, read2);
                return true;
            }

            untrimmedDiscarded = true;
            return false;
        }

        // Python slicing s[start:stop] (negative indices count from the end, out of range clamps)
        public static string Slice(string s, int start, int? stop = null)
        {
            int n = s.Length;
            int a = start < 0 ? Math.Max(0, n + start) : Math.Min(start, n);
            int e = stop ?? n;
            int b = e < 0 ? Math.Max(0, n + e) : Math.Min(e, n);
            return b > a ? s[a..b] : "";
        }

        private static (string Sequence, string? Quality) Trimmed((string Sequence, string? Quality) read, AdapterMatch m)
        {
            int start = m.Removed5Prime ? m.ReadStop : 0;
            int? stop = m.Removed5Prime ? null : m.ReadStart;
            return (Slice(read.Sequence, start, stop), read.Quality is null ? null : Slice(read.Quality, start, stop));
        }

        public void Report(CutadaptPipelineOptions o, SequencingRead read, SequencingRead original, List<AdapterMatch>? matches, CutadaptReadInfo info)
        {
            if (_info is null && _rest is null && _wildcards is null) return;
            if (matches is not { Count: > 0 })
            {
                if (_info is not null) Info(_info, _names1, read, original, matches, info);
                return;
            }

            // the sequence the last match was found in (match.sequence)
            string searched = info.Searched![^1];

            var last = matches[^1];
            if (_rest is not null)
            {
                if (last.Type == AdapterType.Linked)
                    throw new NotSupportedException("cutadapt's --rest-file fails with linked adapters (LinkedMatch has no rest).");
                string rest = last.Removed5Prime ? Slice(searched, 0, last.ReadStart) : Slice(searched, last.ReadStop);
                if (rest.Length > 0) _rest.Append(rest).Append(' ').Append(read.Name).Append('\n');
            }

            if (_wildcards is not null)
            {
                if (last.Type == AdapterType.Linked)
                    throw new NotSupportedException("cutadapt's --wildcard-file fails with linked adapters (LinkedMatch has no wildcards).");
                string adapter = NormalizedAdapter(_adapters1[last.AdapterIndex]);
                for (int i = 0; i < last.AdapterStop - last.AdapterStart; i++)
                    if (adapter[last.AdapterStart + i] == 'N' && last.ReadStart + i < searched.Length)
                    {
                        int at = last.ReadStart + i;
                        _wildcards.Append(searched[at < 0 ? searched.Length + at : at]);
                    }

                _wildcards.Append(' ').Append(read.Name).Append('\n');
            }

            if (_info is not null) Info(_info, _names1, read, original, matches, info);
        }

        // steps.py PairedInfoFileWriter: the same writer for read 2 (--info-file-paired)
        public void ReportPaired(SequencingRead read2, SequencingRead original2, List<AdapterMatch>? matches2, CutadaptReadInfo info2)
        {
            if (_info2 is not null) Info(_info2, _names2, read2, original2, matches2, info2);
        }

        // steps.py InfoFileWriter
        private static void Info(StringBuilder output, IReadOnlyList<string> names, SequencingRead read, SequencingRead original, List<AdapterMatch>? matches, CutadaptReadInfo info)
        {
            if (matches is not { Count: > 0 })
            {
                // a read without match is written as it is now (after the modifiers), a read with matches from the original read
                output.Append(read.Name).Append("\t-1\t").Append(read.Sequence).Append('\t').Append(read.Quality ?? "").Append('\n');
                return;
            }

            // the original read, reverse-complemented when the matches were found on the reverse complement; last column 1 / 0 with --revcomp
            if (info.IsReverseComplement == true) original = ReverseComplementRead(original);
            string rc = info.IsReverseComplement switch { null => "", true => "1", false => "0" };
            (string Sequence, string? Quality) current = (original.Sequence, original.Quality);
            foreach (var match in matches)
            {
                string name = names[match.AdapterIndex];
                if (match.Type == AdapterType.Linked)
                {
                    var part = current;
                    foreach (var m in match.Parts!)
                    {
                        string suffix = m.Removed5Prime ? ";1" : ";2";
                        Record(output, read.Name, part, m, name + suffix, rc);
                        part = Trimmed(part, m);
                    }

                    current = part;
                }
                else
                {
                    Record(output, read.Name, current, match, name, rc);
                    current = Trimmed(current, match);
                }
            }
        }

        private static void Record(StringBuilder output, string readName, (string Sequence, string? Quality) read, AdapterMatch m, string adapterName, string rc)
        {
            string q = read.Quality ?? "";
            output.Append(readName).Append('\t').Append(m.Errors).Append('\t').Append(m.ReadStart).Append('\t').Append(m.ReadStop).Append('\t')
                .Append(Slice(read.Sequence, 0, m.ReadStart)).Append('\t').Append(Slice(read.Sequence, m.ReadStart, m.ReadStop)).Append('\t').Append(Slice(read.Sequence, m.ReadStop)).Append('\t')
                .Append(adapterName).Append('\t');
            if (q.Length > 0)
                output.Append(Slice(q, 0, m.ReadStart)).Append('\t').Append(Slice(q, m.ReadStart, m.ReadStop)).Append('\t').Append(Slice(q, m.ReadStop));
            else
                output.Append("\t\t");
            output.Append('\t').Append(rc).Append('\n');
        }

        private static string NormalizedAdapter(IAdapterSpec spec)
            => SequenceCase.ToUpperAscii(((AdapterSpec)spec).Sequence).Replace('U', 'T').Replace('I', 'N');

        public CutadaptPipelineResult Result(CutadaptPipelineResult result) => result with
        {
            Files = _files.ToDictionary(kv => kv.Key, kv => (IReadOnlyList<SequencingRead>)kv.Value, StringComparer.Ordinal),
            InfoText = _info?.ToString(),
            PairedInfoText = _info2?.ToString(),
            RestText = _rest?.ToString(),
            WildcardText = _wildcards?.ToString(),
        };
    }
}
