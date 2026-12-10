using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

#pragma warning disable S108, S3358

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The progress log of the <c>minimap2</c> program (<c>[M::mm_idx_gen::0.002*2.33] collected minimizers</c>, <c>[M::main] Real time: 0.004 sec; CPU: 0.009 sec; Peak RSS: 0.003 GB</c>, ...) carries the wall-clock time, the CPU / wall-clock ratio, the CPU time and the peak
/// memory of the run, which differ from run to run (of the program and of this port). <see cref="Normalize"/> replaces exactly those numbers (and, for the index of a part without minimizers, the occurrence limit that the program reads from uninitialised memory) so that two logs
/// can be compared as text, the way the CPU footer of a T-Coffee library is ignored.
/// </summary>
public static partial class Minimap2Log
{
    [GeneratedRegex(@"\[M::(\w+)::\d+\.\d{3}\*\d+\.\d{2}\]")]
    private static partial Regex StampRegex();

    [GeneratedRegex(@"Real time: \d+\.\d{3} sec; CPU: \d+\.\d{3} sec; Peak RSS: \d+\.\d{3} GB")]
    private static partial Regex FooterRegex();

    // the QT line of --print-qname: "QT<TAB>name<TAB>thread<TAB>seconds"
    [GeneratedRegex(@"^QT\t([^\t\n]*)\t(\d+)\t\d+\.\d{6}$", RegexOptions.Multiline)]
    private static partial Regex QtRegex();

    /// <summary>
    /// The log with the volatile numbers replaced: <c>[M::stage::T*C]</c> for every <c>[M::stage::&lt;seconds&gt;*&lt;cpu/real&gt;]</c> stamp, <c>Real time: T sec; CPU: T sec; Peak RSS: M GB</c> for the last line, <c>QT\tname\tthread\tT</c> for every <c>QT</c> line of <c>--print-qname</c> (the seconds of the query), and <c>mid_occ = H</c> for every <c>mid_occ</c> line of a run whose
    /// first index part has no minimizer (<c>distinct minimizers: 0</c>): <c>mm_idx_cal_max_occ</c> then reads the first element of an empty, never written array (valgrind: "Conditional jump or move depends on uninitialised value(s)"), and the value is 10 or 1000000 depending on the
    /// state of the allocator (the same command line gives either one on different runs); it has no effect on the output because the index holds no minimizer.
    /// </summary>
    /// <param name="stderr">The standard error of a run.</param>
    public static string Normalize(string stderr)
    {
        ArgumentNullException.ThrowIfNull(stderr);
        string text = QtRegex().Replace(FooterRegex().Replace(StampRegex().Replace(stderr, "[M::$1::T*C]"), "Real time: T sec; CPU: T sec; Peak RSS: M GB"), "QT\t$1\t$2\tT");
        var lines = text.Split('\n');
        int firstMidOcc = Array.FindIndex(lines, l => l.StartsWith("[M::mm_mapopt_update::T*C] mid_occ = ", StringComparison.Ordinal));
        if (firstMidOcc < 0)
            return text;
        int stat = Array.FindIndex(lines, firstMidOcc, l => l.StartsWith("[M::mm_idx_stat::T*C] distinct minimizers: ", StringComparison.Ordinal));
        if (stat < 0 || !lines[stat].StartsWith("[M::mm_idx_stat::T*C] distinct minimizers: 0 (", StringComparison.Ordinal))
            return text;
        for (int i = 0; i < lines.Length; i++)
            if (lines[i].StartsWith("[M::mm_mapopt_update::T*C] mid_occ = ", StringComparison.Ordinal))
                lines[i] = "[M::mm_mapopt_update::T*C] mid_occ = H";
        return string.Join('\n', lines);
    }
}

public static partial class Minimap2Program
{
    private sealed class Clock
    {
        private readonly Stopwatch watch = Stopwatch.StartNew();
        private readonly TimeSpan cpu0 = Environment.CpuUsage.TotalTime;

        internal double Real => Math.Max(watch.Elapsed.TotalSeconds, 1e-6);

        internal double Cpu => Math.Max((Environment.CpuUsage.TotalTime - cpu0).TotalSeconds, 0);

        // the "<real>*<cpu / real>" of "[M::stage::0.002*2.33]"
        internal string Stamp()
        {
            double real = Real;
            return CFormat.Fixed(real, 3) + "*" + CFormat.Fixed(Cpu / real, 2);
        }
    }

    // the %f of the program's printf on a double that may be NaN (0 / 0 on x86: "-nan") or infinite
    private static string C(double value, int decimals) => double.IsNaN(value) ? "-nan" : CFormat.Fixed(value, decimals);

    private static string Log(Clock clock, string stage, string text) => "[M::" + stage + "::" + clock.Stamp() + "] " + text + "\n";

    // ---------------------------------------------------------------------------------------------------- the sequence readers of bseq.c

    // mm_bseq_file_t over the records kseq returns for a file: mm_bseq_read3 (mini-batches, the lookahead of the fragment mode, the carried record) and the reading of mm_bseq_read_frag2
    private sealed class BseqReader(IReadOnlyList<MinimapQuery?> events)
    {
        private int pos;
        private bool touched;
        private MinimapQuery? carry;

        // kseq_read: 0 = a record, -1 = the end, -2 = a malformed record (the next call goes on after it)
        internal int Read(out MinimapQuery? record)
        {
            touched = true;
            if (pos < events.Count)
            {
                record = events[pos++];
                return record is null ? -2 : 0;
            }

            record = null;
            return -1;
        }

        // mm_bseq_eof: the stream is at its end (a stream that has not been read yet is not)
        internal bool Eof => touched && pos >= events.Count && carry is null;

        private static void KseqToBseq(MinimapQuery r, StringBuilder warnings)
        {
            if (r.Name.Length == 0)
                warnings.Append("[WARNING]\u001b[1;31m empty sequence name in the input.\u001b[0m\n");
        }

        // mm_bseq_read3
        internal List<MinimapQuery> ReadBatch(long chunkSize, bool fragMode, StringBuilder warnings)
        {
            var a = new List<MinimapQuery>();
            long size = 0;
            if (carry is not null)
            {
                a.Add(carry);
                size = carry.Sequence.Length;
                carry = null;
            }

            int ret;
            MinimapQuery? rec;
            while ((ret = Read(out rec)) >= 0)
            {
                KseqToBseq(rec!, warnings);
                a.Add(rec!);
                size += rec!.Sequence.Length;
                if (size >= chunkSize)
                {
                    if (fragMode && a[^1].Sequence.Length < 1_000_000)
                    {
                        while ((ret = Read(out rec)) >= 0)
                        {
                            KseqToBseq(rec!, warnings);
                            if (Minimap2Chaining.QnameSame(rec!.Name, a[^1].Name))
                            {
                                a.Add(rec);
                            }
                            else
                            {
                                carry = rec;
                                break;
                            }
                        }
                    }

                    break;
                }
            }

            if (ret < -1)
            {
                if (a.Count > 0)
                    warnings.Append("[WARNING]\u001b[1;31m failed to parse the FASTA/FASTQ record next to '").Append(a[^1].Name).Append("'. Continue anyway.\u001b[0m\n");
                else
                    warnings.Append("[WARNING]\u001b[1;31m failed to parse the first FASTA/FASTQ record. Continue anyway.\u001b[0m\n");
            }

            return a;
        }

        // mm_bseq_read_frag2: one record of every file per round
        internal static List<MinimapQuery> ReadFrag2(IReadOnlyList<BseqReader> readers, long chunkSize, StringBuilder warnings)
        {
            var a = new List<MinimapQuery>();
            long size = 0;
            while (true)
            {
                int nRead = 0;
                var row = new MinimapQuery?[readers.Count];
                for (int i = 0; i < readers.Count; i++)
                    if (readers[i].Read(out row[i]) >= 0)
                        ++nRead;
                if (nRead < readers.Count)
                {
                    if (nRead > 0)
                        warnings.Append("[W::mm_bseq_read_frag2]\u001b[1;31m query files have different number of records; extra records skipped.\u001b[0m\n");
                    break;
                }

                foreach (var r in row)
                {
                    KseqToBseq(r!, warnings);
                    a.Add(r!);
                    size += r!.Sequence.Length;
                }

                if (size >= chunkSize)
                    break;
            }

            return a;
        }
    }

    // one mini-batch of the query reader: its records, the warnings its reading printed (before its "mapped" line) and its fragments (records of one name in the fragment mode)
    private sealed record QueryBatch(List<MinimapQuery> Records, string Warnings, List<List<MinimapQuery>> Fragments);

    // the batches of the query pipelines of a run: the mapping pass (a pipeline per file, or one over all files in the fragment mode) or the merge pass of --split-prefix (one pipeline over all files)
    private static List<List<QueryBatch>> ReadQueryPasses(IReadOnlyList<IReadOnlyList<MinimapQuery?>> reads, bool onePipeline, bool fragFlag, long chunkSize)
    {
        var passes = new List<List<QueryBatch>>();
        var groups = onePipeline ? [Enumerable.Range(0, reads.Count).ToList()] : Enumerable.Range(0, reads.Count).Select(i => new List<int> { i }).ToList();
        foreach (var group in groups)
        {
            var readers = group.Select(i => new BseqReader(reads[i])).ToList();
            bool fragMode = group.Count > 1 || fragFlag;
            var batches = new List<QueryBatch>();
            while (true)
            {
                var warnings = new StringBuilder();
                var records = readers.Count > 1 ? BseqReader.ReadFrag2(readers, chunkSize, warnings) : readers[0].ReadBatch(chunkSize, fragMode, warnings);
                if (records.Count == 0)
                {
                    // the call that finds the end (and may print a warning) belongs to no batch; its warning follows the last batch
                    if (warnings.Length > 0)
                        batches.Add(new QueryBatch([], warnings.ToString(), []));
                    break;
                }

                var fragments = new List<List<MinimapQuery>>();
                for (int i = 1, j = 0; i <= records.Count; ++i)
                {
                    if (i == records.Count || !fragMode || !Minimap2Chaining.QnameSame(records[i - 1].Name, records[i].Name))
                    {
                        fragments.Add(records.GetRange(j, i - j));
                        j = i;
                    }
                }

                batches.Add(new QueryBatch(records, warnings.ToString(), fragments));
            }

            passes.Add(batches);
        }

        return passes;
    }

    // ---------------------------------------------------------------------------------------------------- the program

    // one part of the index as the mapping stage uses it
    private sealed class IndexPartData
    {
        internal required string[] Targets { get; init; }
        internal required string?[] Names { get; init; }
        internal required Minimap2Chaining.SeedIndex Seeds { get; init; }
        internal required int K { get; init; }
        internal required int W { get; init; }
        internal required bool Hpc { get; init; }
        internal required bool NoSeq { get; init; }
        internal MinimapIndexPart? Part { get; init; }
        internal required (int Distinct, int Singletons, ulong Occurrences) Stat { get; init; }
    }

    // one entry of the temporary file of --split-prefix: the hits of one read (mm_err_fwrite of n_reg, rep_len, frag_gap, the hits and their extra data)
    private sealed record SplitEntry(List<Minimap2Chaining.Reg> Regs, int RepLen, int FragGap, int MidOcc);

    private static Minimap2RunResult Execute(Parsed p, string[] argv, List<string> positional, byte[]? indexBytes, string refText, IReadOnlyDictionary<string, string> files, Clock clock)
    {
        var o = p.Map;
        var oo = p.Out;
        var sb = new StringBuilder();
        var err = p.WarningText;
        bool v3 = p.Verbose >= 3;
        MemoryStream? dump = p.DumpFile is null ? null : new MemoryStream();
        Minimap2RunResult Result(int exit) => new(sb.ToString(), err.ToString(), exit)
        {
            BinaryFiles = dump is null ? new Dictionary<string, byte[]>() : new Dictionary<string, byte[]> { [p.DumpFile!] = dump.ToArray() },
        };

        // the program computes the output with every secondary hit present and filters them when printing (--secondary=no)
        // mm_mapopt_update: the transcript-strand options switch the splice mode on
        var debug = new MmDebug(err, p.DbgFlag, p.CapKalloc);
        var mapOptions = o with { OutputSecondary = true, SplitPrefix = p.SplitPrefix, Splice = o.Splice || o.SpliceForward || o.SpliceReverse, Debug = debug.Active ? debug : null };
        oo = oo with { NoSecondary = !o.OutputSecondary, ReadGroup = p.Rg };
        string[] cl = argv.Skip(1).ToArray();
        // the flag word of an index built from sequences (main.c: -H, --idx-no-seq, and no sequences when nothing needs them)
        int idxFlag = (o.Seed.HomopolymerCompressed ? MinimapIndexPart.FlagHpc : 0) | (p.IdxNoSeq || (p.DumpFile is null && !o.Cigar) ? MinimapIndexPart.FlagNoSeq : 0);

        // ------------------------------------------------------------------ the index reader (mm_idx_reader_read)
        string? junc = null, alt = null;
        if (p.JuncBed is not null)
            files.TryGetValue(p.JuncBed, out junc);
        if (p.AltList is not null)
            files.TryGetValue(p.AltList, out alt);
        BseqReader? refReader = null;
        int idxPos = 0;
        bool firstPart = true;
        bool ReaderEof() => indexBytes is not null ? idxPos >= indexBytes.Length : refReader!.Eof;
        int midOcc = o.Seed.MidOcc;
        List<MinimapQuery>? recordsOfPart = null;
        if (indexBytes is null)
        {
            refReader = new BseqReader(ReadEvents(refText));
        }

        IndexPartData? ReadPart()
        {
            if (indexBytes is not null)
            {
                var loaded = MinimapIndexPart.Load(indexBytes, ref idxPos);
                if (loaded is null)
                {
                    idxPos = indexBytes.Length;      // the program does not read on: whatever follows is not a part
                    return null;
                }

                if (p.Verbose >= 2 && (loaded.K != o.Seed.KmerSize || loaded.W != o.Seed.WindowSize || (loaded.Flag & MinimapIndexPart.FlagHpc) != (idxFlag & MinimapIndexPart.FlagHpc)))
                    err.Append("[WARNING]\u001b[1;31m Indexing parameters (-k, -w or -H) overridden by parameters used in the prebuilt index.\u001b[0m\n");
                var seedOptions = mapOptions with { Seed = mapOptions.Seed with { MidOcc = midOcc, KmerSize = loaded.K, WindowSize = loaded.W, HomopolymerCompressed = (loaded.Flag & MinimapIndexPart.FlagHpc) != 0 } };
                var targets = loaded.Targets();
                var seeds = Minimap2Chaining.CreateSeedIndexFromTable(loaded.ToSeedIndex(), seedOptions);
                return new IndexPartData { Targets = targets, Names = loaded.Names(), Seeds = seeds, K = loaded.K, W = loaded.W, Hpc = seedOptions.Seed.HomopolymerCompressed, NoSeq = loaded.NoSeq, Part = loaded, Stat = Minimap2Chaining.SeedIndexStat(seeds) };
            }

            // mm_idx_gen: nothing more to read
            if (!firstPart && refReader!.Eof)
                return null;
            long batchSize = p.BatchSize, miniChunk = Math.Min(50_000_000L, batchSize), sumLen = 0;
            var recs = new List<MinimapQuery>();
            var warnings = new StringBuilder();
            while (sumLen <= batchSize)
            {
                var batch = refReader!.ReadBatch(miniChunk, false, warnings);
                if (batch.Count == 0)
                    break;
                foreach (var r in batch)
                {
                    sumLen += r.Sequence.Length;
                    recs.Add(r);
                    if (p.Verbose >= 2 && r.Sequence.Length == 0)
                        warnings.Append("[WARNING] the length database sequence '").Append(r.Name).Append("' is 0\n");
                }
            }

            err.Append(warnings);
            recordsOfPart = recs;
            string[] partTargets = [.. recs.Select(r => r.Sequence)];
            string?[] partNames = [.. recs.Select(r => (string?)r.Name)];
            var partOptions = mapOptions with { Seed = mapOptions.Seed with { MidOcc = midOcc } };
            var builtSeeds = Minimap2Chaining.CreateSeedIndex(partTargets, partOptions);
            if (v3)
            {
                err.Append(Log(clock, "mm_idx_gen", "collected minimizers"));
                err.Append(Log(clock, "mm_idx_gen", "sorted minimizers"));
            }

            var partIndex = dump is null ? null : MinimapIndexPart.Build(partNames, partTargets, Minimap2Chaining.SeedIndexTable(builtSeeds), o.Seed.WindowSize, o.Seed.KmerSize, p.BucketBits, idxFlag);
            return new IndexPartData
            {
                Targets = partTargets, Names = partNames, Seeds = builtSeeds, K = o.Seed.KmerSize, W = o.Seed.WindowSize, Hpc = o.Seed.HomopolymerCompressed, NoSeq = (idxFlag & MinimapIndexPart.FlagNoSeq) != 0, Part = partIndex,
                Stat = Minimap2Chaining.SeedIndexStat(builtSeeds),
            };
        }

        // ------------------------------------------------------------------ the queries
        string[] queryFiles0 = [.. positional.Skip(1)];
        var queryFiles = queryFiles0.ToList();
        // a query file that cannot be opened stops the program after the files before it (fragment mode: before anything is mapped)
        string? missing = queryFiles.FirstOrDefault(f => !files.ContainsKey(f));
        if (missing is not null)
        {
            int firstBad = queryFiles.IndexOf(missing);
            queryFiles = o.FragmentMode ? [] : queryFiles.Take(firstBad).ToList();
        }

        bool withQual = oo.Sam && !oo.NoQuality;
        List<MinimapQuery> Prepare(IReadOnlyList<MinimapQuery> reads) => [.. reads.Select(q => withQual || q.Quality is null ? q : q with { Quality = null })];
        var perFileReads = new List<IReadOnlyList<MinimapQuery?>>();
        foreach (string f in queryFiles)
            perFileReads.Add([.. ReadEvents(files[f]).Select(r => r is null ? null : Prepare([r])[0])]);
        if (perFileReads.Count == 0)
            perFileReads.Add([]);

        // map_file_frag: one file at a time unless the fragment mode is on; n files = n segments in the fragment mode
        var passes = ReadQueryPasses(perFileReads, o.FragmentMode, o.FragmentMode, p.MiniBatchSize);
        var perPartEntries = new List<List<SplitEntry>>();
        var ridShift = new List<int>();
        int shift = 0;
        var allNames = new List<string?>();
        var allLengths = new List<int>();
        int nParts = 0;

        while (true)
        {
            AlignmentCancellation.ThrowIfRequested();
            var data = ReadPart();
            if (data is null)
                break;
            ++nParts;
            if (dump is not null)
                dump.Write(data.Part!.Dump());
            if (o.Cigar && data.NoSeq)
            {
                err.Append("[ERROR] the prebuilt index doesn't contain sequences.\n");
                return Result(1);
            }

            string[] targets = data.Targets;
            string?[] names = data.Names;
            int[] lengths = [.. targets.Select(t => t.Length)];
            allNames.AddRange(names);
            allLengths.AddRange(lengths);
            if (oo.Sam && nParts == 1)
            {
                bool eof = ReaderEof();
                bool withSq = eof && !p.SplitPrefix;
                var rgCheck = Minimap2Chaining.ParseReadGroupChecked(p.Rg, out string? rgError);
                if (rgCheck is null)
                {
                    // the header is printed without the read group line, then the program stops
                    sb.Append(Minimap2Chaining.FormatSamHeader(names, lengths, p.Rg, cl, withSq));
                    err.Append(p.Verbose >= 1 ? rgError + "\n" : "");
                    return Result(1);
                }

                sb.Append(Minimap2Chaining.FormatSamHeader(names, lengths, p.Rg, cl, withSq));
                if (!eof && !p.SplitPrefix && p.Verbose >= 2)
                    err.Append("[WARNING]\u001b[1;31m For a multi-part index, no @SQ lines will be outputted. Please use --split-prefix.\u001b[0m\n");
            }

            if (v3)
                err.Append(Log(clock, "main", "loaded/built the index for " + targets.Length.ToString(CultureInfo.InvariantCulture) + " target sequence(s)"));
            // mm_mapopt_update (main.c calls it when there is a query file): mid_occ from the first part
            if (positional.Count > 1)
            {
                if (midOcc <= 0)
                    midOcc = Minimap2Chaining.SeedIndexMidOcc(data.Seeds);
                if (v3)
                    err.Append(Log(clock, "mm_mapopt_update", "mid_occ = " + midOcc.ToString(CultureInfo.InvariantCulture)));
            }

            if (v3)
            {
                var (n, n1, sum) = data.Stat;
                long len = lengths.Sum(l => (long)l);
                err.Append("[M::mm_idx_stat] kmer size: ").Append(data.K).Append("; skip: ").Append(data.W).Append("; is_hpc: ").Append(data.Hpc ? 1 : 0).Append("; #seq: ").Append(targets.Length).Append('\n');
                err.Append(Log(clock, "mm_idx_stat", "distinct minimizers: " + n.ToString(CultureInfo.InvariantCulture) + " (" + C(100.0 * n1 / n, 2) + "% are singletons); average occurrences: " + C((double)sum / n, 3) + "; average spacing: "
                    + (sum == 0 && len > 0 ? "inf" : C((double)len / sum, 3)) + "; total length: " + len.ToString(CultureInfo.InvariantCulture)));
            }

            var partOptions = mapOptions with { Seed = mapOptions.Seed with { MidOcc = midOcc, KmerSize = data.K, WindowSize = data.W, HomopolymerCompressed = data.Hpc } };
            var mi = Minimap2Chaining.CreateIndex(targets, names, partOptions, junc, alt);
            // mm_idx_bed_read / mm_idx_alt_read name the targets (the warning is for duplicates) and read the files
            bool indexedNames = false;
            bool hasDuplicates = names.Distinct().Count() != names.Length;
            if (p.JuncBed is not null)
            {
                indexedNames = true;
                if (hasDuplicates && p.Verbose >= 2)
                    err.Append("[WARNING] some database sequences have identical sequence names\n");
            }

            if (p.AltList is not null && alt is not null)
            {
                if (!indexedNames && hasDuplicates && p.Verbose >= 2)
                    err.Append("[WARNING] some database sequences have identical sequence names\n");
                if (v3)
                    err.Append("[M::mm_idx_alt_read] found ").Append(mi.NAlt.ToString(CultureInfo.InvariantCulture)).Append(" ALT contigs\n");
            }

            ridShift.Add(shift);
            shift += targets.Length;
            if (positional.Count > 1)
            {
                var entries = new List<SplitEntry>();
                foreach (var pass in passes)
                {
                    foreach (var batch in pass)
                    {
                        AlignmentCancellation.ThrowIfRequested();
                        err.Append(batch.Warnings);
                        if (batch.Records.Count > 0)
                            debug.BeginBatch();
                        foreach (var frag in batch.Fragments)
                        {
                            AlignmentCancellation.ThrowIfRequested();
                            var fr = Minimap2Chaining.MapFragmentRegsWithIndex(mi, data.Seeds, [.. frag.Select(q => q.Sequence)], partOptions, names, frag[0].Name, [.. frag.Select(q => q.Name)]);
                            if (p.SplitPrefix)
                            {
                                for (int i = 0; i < frag.Count; i++)
                                    entries.Add(new SplitEntry(fr.Regs[i], fr.RepLens[i], fr.FragGap, fr.MidOcc));
                            }
                            else
                            {
                                var result = Minimap2Chaining.ToResultWithIndex(fr, partOptions);
                                sb.Append(Minimap2Chaining.FormatFragment(frag, result, names, lengths, targets, oo, o.Seed.QueryStrand));
                            }
                        }

                        debug.EndBatch();
                        if (v3 && batch.Records.Count > 0)
                            err.Append(Log(clock, "worker_pipeline", "mapped " + batch.Records.Count.ToString(CultureInfo.InvariantCulture) + " sequences"));
                    }
                }

                perPartEntries.Add(entries);
                if (missing is not null)
                    break;
            }

            firstPart = false;
        }

        _ = recordsOfPart;
        if (p.SplitPrefix && positional.Count > 1 && nParts > 0)
        {
            // mm_split_merge: the reads are read again (n_fp = the number of query files: more than one file means fragments of one read of every file) and merged with the stored hits in the order of storage
            if (oo.Sam)
                for (int i = 0; i < allNames.Count; i++)
                    sb.Append("@SQ\tSN:").Append(allNames[i]).Append("\tLN:").Append(allLengths[i].ToString(CultureInfo.InvariantCulture)).Append('\n');
            var mergePasses = ReadQueryPasses(perFileReads, perFileReads.Count > 1 || o.FragmentMode, o.FragmentMode, p.MiniBatchSize);
            int k = 0;
            string[] noTargets = [];
            foreach (var pass in mergePasses)
            {
                foreach (var batch in pass)
                {
                    err.Append(batch.Warnings);
                    foreach (var frag in batch.Fragments)
                    {
                        int[] qlens = [.. frag.Select(q => q.Sequence.Length)];
                        var partFr = new List<Minimap2Chaining.FragRegs>();
                        foreach (var entries in perPartEntries)
                        {
                            var regs = new List<Minimap2Chaining.Reg>[frag.Count];
                            var reps = new int[frag.Count];
                            int gap = 0, mid = 0;
                            for (int i = 0; i < frag.Count; i++)
                            {
                                var e = entries[k + i];
                                regs[i] = e.Regs;
                                reps[i] = e.RepLen;
                                gap = e.FragGap;
                                mid = e.MidOcc;
                            }

                            partFr.Add(new Minimap2Chaining.FragRegs { Regs = regs, RepLens = reps, FragGap = gap, MidOcc = mid });
                        }

                        k += frag.Count;
                        var merged = Minimap2Chaining.MergeParts(partFr, ridShift, qlens, mapOptions);
                        sb.Append(Minimap2Chaining.FormatFragment(frag, Minimap2Chaining.ToResultWithIndex(merged, mapOptions), [.. allNames], [.. allLengths], noTargets, oo, o.Seed.QueryStrand));
                    }

                    if (v3 && batch.Records.Count > 0)
                        err.Append(Log(clock, "worker_pipeline", "mapped " + batch.Records.Count.ToString(CultureInfo.InvariantCulture) + " sequences"));
                }
            }
        }

        if (missing is not null)
        {
            err.Append(p.Verbose >= 1 ? "ERROR: failed to open file '" + missing + "': No such file or directory\n" : "").Append("ERROR: failed to map the query file\n");
            return Result(1);
        }

        if (v3)
        {
            err.Append("[M::main] Version: ").Append(Version).Append('\n');
            err.Append("[M::main] CMD:");
            foreach (string a in argv)
                err.Append(' ').Append(a);
            double peak = Process.GetCurrentProcess().PeakWorkingSet64 / 1024.0 / 1024.0 / 1024.0;
            err.Append("\n[M::main] Real time: ").Append(CFormat.Fixed(clock.Real, 3)).Append(" sec; CPU: ").Append(CFormat.Fixed(clock.Cpu, 3)).Append(" sec; Peak RSS: ").Append(CFormat.Fixed(peak, 3)).Append(" GB\n");
        }

        return Result(0);
    }
}
