using System.Buffers.Binary;
using System.Diagnostics;
using System.Globalization;
using System.Security.Cryptography;
using System.Text;
using Microsoft.Win32.SafeHandles;
using SuffixTree;
using SuffixTree.Esa;
using SuffixTree.Esa.Bench.Links;
using SuffixTree.Indexing;

// The engine step of the S2 hand-off package (work package S2.16). See EngineGate.csproj for what it is and why it lives here.
//   EngineGate <container> <text file> [--seed 20261122] [--lengths 12,20,32] [--present 300] [--absent 200] [--cap 1000] [--nav 60] [--ranks 1000] [--pairs 200] [--subtrees 40] [--subtree-max 2000000]
//              [--walk auto|full|sample|none] [--walk-limit 1000000000] [--traverse auto|yes|no] [--traverse64 yes|no] [--label L]
// Opens the container with SuffixIndexFactory.OpenIndex (Header validation, Checked access), builds the query set of the S1 step (HandoffQuerySet: the same seed, lengths and counts give the same set and the same set SHA-256),
// adds the queries of its own (the longest repeated substring, the prefixes that name the subtrees it walks), runs ONE rolling-hash pass over the text (the oracle: exact counts and the first <cap> positions), and compares.
// Nothing is materialised: pages of at most 65,536 positions, one block of text, a bounded stack. Rows go to stdout as `R<TAB>engine<TAB>metric<TAB>value<TAB>unit<TAB>notes`; exit code 0 = every answer equals the oracle
// (or is the documented refusal), 3 = a mismatch or an unexpected exception, 2 = usage.
// S2.18: the whole tree is also walked in ONE call by the 64-bit traversal of the long surface (EsaSuffixTree.TraverseLong, a visitor whose numbers are long), whatever the size of the container (up to 2^36 symbols): nodes, leaves, the deepest
// internal node and the sum of all edge lengths, compared with the header (nodes, LRS depth, n + 1 leaves) and, where the walk by GetChildren is full, with the walk (the independent oracle). The traversal holds no table of n entries (a stack of at most
// the tree's height, 2^24 frames at most; a tree that needs more is refused by name and reported as `refused`).
static class Program
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static string label = "engine";

    private static void Row(string metric, object value, string unit = "", string notes = "") => Console.WriteLine($"R\tengine\t{metric}\t{Convert.ToString(value, Inv)}\t{unit}\t{label} {notes}".TrimEnd());

    private static string Sec(long start) => ((Stopwatch.GetTimestamp() - start) / (double)Stopwatch.Frequency).ToString("R", Inv);

    // ------------------------------------------------------------------------------------------------ the bookkeeping of the checks
    private static readonly SortedDictionary<string, long> Checks = [];
    private static readonly SortedDictionary<string, long> Mismatches = [];
    private static readonly List<string> Details = [];
    private static long Refused32;

    private static void Ok(string op) => Checks[op] = Checks.GetValueOrDefault(op) + 1;

    private static void Expect(string op, bool good, Func<string> detail)
    {
        Ok(op);
        if (good) return;
        Mismatches[op] = Mismatches.GetValueOrDefault(op) + 1;
        if (Details.Count < 10) Details.Add($"{op}: {detail()}");
    }

    private static void Unexpected(string op, Exception e)
    {
        Ok(op);
        Mismatches[op] = Mismatches.GetValueOrDefault(op) + 1;
        if (Details.Count < 10) Details.Add($"{op}: unexpected {e.GetType().Name}: {e.Message.Replace('\t', ' ').Replace('\n', ' ')}");
    }

    // ------------------------------------------------------------------------------------------------ the container, read by this program only (ADR-003: the header page and the section table)
    private sealed record Layout(long N, long Nodes, long LrsDepth, long LrsRank, int PosWidth, int Minor, long SaOffset, long SaLength);

    private static Layout ReadLayout(SafeFileHandle file)
    {
        var page = new byte[4096];
        if (RandomAccess.Read(file, page, 0) != 4096) throw new InvalidDataException("shorter than the header page");
        ReadOnlySpan<byte> p = page;
        if (!p[..8].SequenceEqual(new byte[] { 0x89, (byte)'S', (byte)'E', (byte)'S', (byte)'A', 0x0D, 0x0A, 0x1A })) throw new InvalidDataException("not a SESA container");
        long n = BinaryPrimitives.ReadInt64LittleEndian(p[16..]), nodes = BinaryPrimitives.ReadInt64LittleEndian(p[24..]), toff = BinaryPrimitives.ReadInt64LittleEndian(p[40..]);
        int count = BinaryPrimitives.ReadInt32LittleEndian(p[48..]), width = BinaryPrimitives.ReadInt32LittleEndian(p[72..]), minor = BinaryPrimitives.ReadUInt16LittleEndian(p[10..]);
        long lrsDepth = BinaryPrimitives.ReadInt64LittleEndian(p[56..]), lrsRank = BinaryPrimitives.ReadInt64LittleEndian(p[64..]);
        for (int i = 0; i < count; i++)
        {
            ReadOnlySpan<byte> e = p[(int)(toff + (64 * i))..];
            if (BinaryPrimitives.ReadInt32LittleEndian(e) == 3) return new Layout(n, nodes, lrsDepth, lrsRank, width, minor, BinaryPrimitives.ReadInt64LittleEndian(e[8..]), BinaryPrimitives.ReadInt64LittleEndian(e[16..]));
        }
        throw new InvalidDataException("no suffix array section");
    }

    private sealed class Files(SafeFileHandle container, SafeFileHandle text, Layout layout)
    {
        /// <summary>SA[rank] straight from the container's bytes (4 or 5 bytes, little endian).</summary>
        internal long Sa(long rank)
        {
            Span<byte> b = stackalloc byte[8];
            b.Clear();
            int w = layout.PosWidth;
            if (RandomAccess.Read(container, b[..w], layout.SaOffset + (w * rank)) != w) throw new EndOfStreamException($"the suffix array ended before the rank {rank}");
            return (long)BinaryPrimitives.ReadUInt64LittleEndian(b);
        }

        internal int ReadText(long pos, byte[] buffer)
        {
            long n = layout.N;
            int count = (int)Math.Max(0, Math.Min(buffer.Length, n - pos));
            return count == 0 ? 0 : RandomAccess.Read(text, buffer.AsSpan(0, count), pos);
        }

        internal byte[] Text(long pos, int length)
        {
            var b = new byte[length];
            int done = 0;
            while (done < length)
            {
                int got = RandomAccess.Read(text, b.AsSpan(done), pos + done);
                if (got <= 0) throw new EndOfStreamException($"the text ended at {pos + done}");
                done += got;
            }
            return b;
        }

        /// <summary>The length of the common prefix of the suffixes at two positions, by direct comparison of the text (blocks of 4 KiB), at most <paramref name="cap"/>.</summary>
        internal long CommonPrefix(long a, long b, long cap)
        {
            if (a == b) return layout.N - a;
            var x = new byte[4096];
            var y = new byte[4096];
            long done = 0;
            while (done < cap)
            {
                int gx = ReadText(a + done, x), gy = ReadText(b + done, y);
                int m = Math.Min(gx, gy);
                if (m == 0) return done;
                int i = x.AsSpan(0, m).CommonPrefixLength(y.AsSpan(0, m));
                done += i;
                if (i < m) return done;
                if (gx != gy) return done;
            }
            return Math.Min(done, cap);
        }

        internal (long Lo, long Hi) Range(byte[] query) => SaSearch.Range(query, layout.N, Sa, ReadText);
    }

    // ------------------------------------------------------------------------------------------------ a sampler of the process's own anonymous memory
    private sealed class OwnRss : IDisposable
    {
        private readonly Thread _thread;
        private volatile bool _stop;
        internal long PeakKb;

        internal OwnRss()
        {
            _thread = new Thread(() =>
            {
                while (!_stop)
                {
                    try
                    {
                        foreach (string line in File.ReadLines("/proc/self/status"))
                        {
                            if (!line.StartsWith("RssAnon:", StringComparison.Ordinal)) continue;
                            long kb = long.Parse(line.Split(':')[1].Trim().Split(' ')[0], Inv);
                            if (kb > PeakKb) PeakKb = kb;
                            break;
                        }
                    }
                    catch (Exception e) when (e is IOException or FormatException or UnauthorizedAccessException)
                    {
                        return;
                    }
                    Thread.Sleep(50);
                }
            })
            { IsBackground = true };
            _thread.Start();
        }

        public void Dispose()
        {
            _stop = true;
            _thread.Join(1000);
        }
    }

    private static long VisibleMemoryBytes()
    {
        long total = 0;
        try
        {
            foreach (string line in File.ReadLines("/proc/meminfo"))
            {
                if (line.StartsWith("MemTotal:", StringComparison.Ordinal)) total = long.Parse(line.Split(':')[1].Trim().Split(' ')[0], Inv) * 1024;
            }
            foreach (string cg in new[] { "/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes" })
            {
                if (File.Exists(cg) && long.TryParse(File.ReadAllText(cg).Trim(), NumberStyles.Integer, Inv, out long lim) && lim > 0 && lim < total) total = lim;
            }
        }
        catch (Exception e) when (e is IOException or FormatException or UnauthorizedAccessException)
        {
            // no /proc (a platform without it): unknown, the caller treats 0 as "unknown, do not run the walk that needs memory"
        }
        return total;
    }

    // ------------------------------------------------------------------------------------------------ the counting visitor of Traverse (32-bit events)
    private sealed class StatsVisitor : ISuffixTreeVisitor
    {
        internal long Nodes, Leaves, Internal, MaxInternalDepth;

        public void VisitNode(int startIndex, int endIndex, int leafCount, int childCount, int depth)
        {
            Nodes++;
            if (endIndex == -1)
            {
                Leaves++;
                return;
            }

            Internal++;
            long strDepth = (long)depth + (endIndex - startIndex);
            if (strDepth > MaxInternalDepth) MaxInternalDepth = strDepth;
        }

        public void EnterBranch(int key)
        {
        }

        public void ExitBranch()
        {
        }
    }

    // ------------------------------------------------------------------------------------------------ the counting visitor of TraverseLong (64-bit events, S2.18)
    private sealed class StatsVisitor64(long textLength) : ISuffixTreeLongVisitor
    {
        internal long Nodes, Leaves, Internal, MaxInternalDepth, EdgeSum, Enters, Exits;

        public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth)
        {
            Nodes++;
            if (endIndex == -1)
            {
                Leaves++;
                EdgeSum += textLength - startIndex + 1; // the suffix and its terminator, less the depth of the parent (startIndex = suffix start + parent depth)
                return;
            }

            Internal++;
            EdgeSum += endIndex - startIndex;
            long strDepth = depth + (endIndex - startIndex);
            if (strDepth > MaxInternalDepth) MaxInternalDepth = strDepth;
        }

        public void EnterBranch(int key) => Enters++;

        public void ExitBranch() => Exits++;
    }

    // ------------------------------------------------------------------------------------------------ main
    private static int Main(string[] args)
    {
        if (args.Length < 2)
        {
            Console.Error.WriteLine("usage: EngineGate <container> <text file> [--seed S] [--lengths 12,20,32] [--present 300] [--absent 200] [--cap 1000] [--nav 60] [--ranks 1000] [--pairs 200] [--subtrees 40] [--subtree-max 2000000] [--walk auto|full|sample|none] [--walk-limit N] [--traverse auto|yes|no] [--traverse64 yes|no] [--label L]");
            return 2;
        }
        string container = args[0], textPath = args[1];
        var o = new Dictionary<string, string>();
        for (int i = 2; i + 1 < args.Length; i += 2) o[args[i].TrimStart('-')] = args[i + 1];
        label = o.GetValueOrDefault("label", "engine");
        ulong seed = ulong.Parse(o.GetValueOrDefault("seed", "20261122"), Inv);
        int[] lengths = [.. o.GetValueOrDefault("lengths", "12,20,32").Split(',', StringSplitOptions.RemoveEmptyEntries).Select(x => int.Parse(x, Inv))];
        int present = int.Parse(o.GetValueOrDefault("present", "300"), Inv), absent = int.Parse(o.GetValueOrDefault("absent", "200"), Inv), cap = int.Parse(o.GetValueOrDefault("cap", "1000"), Inv);
        int navCount = int.Parse(o.GetValueOrDefault("nav", "60"), Inv), rankCount = int.Parse(o.GetValueOrDefault("ranks", "1000"), Inv), pairCount = int.Parse(o.GetValueOrDefault("pairs", "200"), Inv);
        int subtrees = int.Parse(o.GetValueOrDefault("subtrees", "40"), Inv);
        long subtreeMax = long.Parse(o.GetValueOrDefault("subtree-max", "2000000"), Inv), walkLimit = long.Parse(o.GetValueOrDefault("walk-limit", "1000000000"), Inv);
        string walkMode = o.GetValueOrDefault("walk", "auto"), traverseMode = o.GetValueOrDefault("traverse", "auto"), traverse64Mode = o.GetValueOrDefault("traverse64", "yes");
        long wall = Stopwatch.GetTimestamp();
        using var rss = new OwnRss();
        try
        {
            return Run(container, textPath, seed, lengths, present, absent, cap, navCount, rankCount, pairCount, subtrees, subtreeMax, walkLimit, walkMode, traverseMode, traverse64Mode, wall, rss);
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            Row("e_result", "FAIL", "", $"{e.GetType().Name}: {e.Message.Replace('\t', ' ').Replace('\n', ' ')}");
            Row("e_status", "error", "", e.GetType().Name);
            return 3;
        }
    }

    private static int Run(string container, string textPath, ulong seed, int[] lengths, int present, int absent, int cap, int navCount, int rankCount, int pairCount, int subtrees, long subtreeMax, long walkLimit, string walkMode, string traverseMode, string traverse64Mode, long wall, OwnRss rss)
    {
        using SafeFileHandle cf = File.OpenHandle(container, FileMode.Open, FileAccess.Read, FileShare.ReadWrite);
        using SafeFileHandle tf = File.OpenHandle(textPath, FileMode.Open, FileAccess.Read, FileShare.ReadWrite);
        Layout layout = ReadLayout(cf);
        long n = layout.N;
        long textBytes = RandomAccess.GetLength(tf);
        Row("e_input_length", $"{textBytes} bytes in the text file, {n} symbols in the container", "", textBytes == n ? "equal" : "NOT EQUAL");
        if (textBytes != n)
        {
            Row("e_result", "FAIL", "", "the text file is not the text of the container");
            Row("e_status", "fail");
            return 3;
        }
        if (layout.PosWidth is not (4 or 5)) throw new NotSupportedException($"POS_WIDTH {layout.PosWidth} is not read by this program");
        var files = new Files(cf, tf, layout);
        Row("e_container", $"n {n}, POS_WIDTH {layout.PosWidth}, format minor {layout.Minor}, header node count {layout.Nodes}, LRS depth {layout.LrsDepth} at rank {layout.LrsRank}", "");

        // the engine: the long surface
        long t = Stopwatch.GetTimestamp();
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(container, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        Row("e_open_s", Sec(t), "s", "SuffixIndexFactory.OpenIndex at the level Header, access Checked");
        Expect("open", tree.TextLength == n, () => $"TextLength {tree.TextLength}, header {n}");
        Expect("open", tree.NodeCountLong == layout.Nodes, () => $"NodeCountLong {tree.NodeCountLong}, header {layout.Nodes}");
        Expect("open", tree.Root == new IndexLocus(0, n, 0, 0) || tree.Count(tree.Root) == n, () => $"Root {tree.Root}");
        var support = new Dictionary<IndexOperation, IndexSupport>();
        foreach (IndexOperation op in Enum.GetValues<IndexOperation>())
        {
            support[op] = tree.Support(op);
            Row($"e_support_{op}", support[op], "", tree.SupportNote(op) ?? "");
        }

        // the set: the S1 set (the same code), then the queries of this program
        long alphaRead = Math.Min(n, 1 << 20);
        byte[] alphabet = HandoffQuerySet.AlphabetOf(files.Text(0, (int)alphaRead));
        IReadOnlyList<HandoffQuery> baseSet = HandoffQuerySet.Build(n, files.Text, alphabet, lengths, present, absent, seed);
        var queries = new List<HandoffQuery>(baseSet);
        string setSha = SetHash(baseSet);
        Row("e_total", baseSet.Count, "queries", $"the S1 set: lengths {string.Join(',', lengths)}, {present} cut from the text and {absent} random per length, seed {seed}, alphabet of {alphabet.Length} letters");
        Row("e_set_sha256", setSha, "", "SHA-256 of the lengths, origins and bytes of the S1 set: equal to q_set_sha256 of `sesa handoff queries` for the same text and parameters");

        // the longest repeated substring, asked first: it joins the oracle's pass as one more query
        string? lrs = null;
        string lrsNote = "";
        t = Stopwatch.GetTimestamp();
        try
        {
            lrs = tree.LongestRepeatedSubstring();
        }
        catch (NotSupportedException e)
        {
            lrsNote = e.Message.Replace('\t', ' ').Replace('\n', ' ');
            Expect("lrs", layout.LrsDepth > IndexLimits.MaxString, () => $"LongestRepeatedSubstring refused although the LRS has {layout.LrsDepth} symbols (at most {IndexLimits.MaxString} fit a string): {lrsNote}");
        }
        int lrsIndex = -1;
        if (lrs is not null)
        {
            Row("e_lrs_s", Sec(t), "s");
            Expect("lrs", lrs.Length == layout.LrsDepth, () => $"length {lrs.Length}, header LRS depth {layout.LrsDepth}");
            if (lrs.Length > 0 && lrs.Length <= 1_000_000)
            {
                lrsIndex = queries.Count;
                queries.Add(new HandoffQuery(lrsIndex, true, -1, Encoding.Latin1.GetBytes(lrs)));
            }
        }
        Row("e_lrs_length", lrs?.Length.ToString(Inv) ?? "refused", "symbols", lrsNote);
        Row("e_lrs_header_depth", layout.LrsDepth, "symbols");

        // the subtrees to walk: for present queries the shortest prefix whose count is at most subtreeMax and that ends at an explicit node (the prefix is extended along its edge with the query's own symbols while the count
        // does not change), found by the engine, then checked by the oracle (the prefix joins the pass)
        var subtreeQueries = new List<(int Index, IndexLocus Locus, int Length)>();
        var prefixSeen = new HashSet<string>();
        foreach (HandoffQuery q in baseSet.Where(x => x.Present).Take(subtrees * 4))
        {
            if (subtreeQueries.Count >= subtrees) break;
            IndexLocus loc = tree.Root;
            for (int len = 1; len <= q.Bytes.Length; len++)
            {
                if (!tree.TryExtendRight(loc, q.Bytes[len - 1], out loc)) break;
                if (len < 4 || tree.Count(loc) > subtreeMax) continue;
                if (!tree.IsExplicitNode(loc)) continue;
                string key = Encoding.Latin1.GetString(q.Bytes, 0, len);
                if (prefixSeen.Add(key))
                {
                    int idx = queries.Count;
                    queries.Add(new HandoffQuery(idx, true, -1, q.Bytes[..len]));
                    subtreeQueries.Add((idx, loc, len));
                }

                break;
            }
        }

        // the oracle: ONE pass over the text
        t = Stopwatch.GetTimestamp();
        ScanResult oracle;
        using (var stream = new FileStream(textPath, FileMode.Open, FileAccess.Read, FileShare.ReadWrite, 1 << 20, FileOptions.SequentialScan)) oracle = RollingScan.Run(stream, queries, cap);
        Row("e_oracle_scan_s", Sec(t), "s", $"one pass over {n} symbols, {queries.Select(q => q.Bytes.Length).Distinct().Count()} lengths, {queries.Count} queries");
        Row("e_oracle_hits_total", baseSet.Sum(q => oracle.Counts[q.Index]), "occurrences", "of the queries of the S1 set together: equal to q_oracle_hits_total of the S1 step");
        Expect("oracle", baseSet.All(q => !q.Present || oracle.Counts[q.Index] > 0), () => "a query cut from the text was not found by the scan");

        // count, exists, locate, paging, the 32-bit members
        t = Stopwatch.GetTimestamp();
        foreach (HandoffQuery q in baseSet)
        {
            try
            {
                CheckQuery(tree, files, q, oracle, cap, n);
            }
            catch (Exception e) when (e is not OutOfMemoryException)
            {
                Unexpected("count", e);
            }
        }
        Row("e_queries_s", Sec(t), "s", "count, exists, locate with paging and the 32-bit members of every query of the S1 set");

        // the longest repeated substring against the oracle and the text
        if (lrsIndex >= 0)
        {
            Expect("lrs", oracle.Counts[lrsIndex] >= 2, () => $"the LRS of {lrs!.Length} symbols occurs {oracle.Counts[lrsIndex]} time(s) in the text");
            Expect("lrs", tree.LongCount(lrs!) == oracle.Counts[lrsIndex], () => $"LongCount of the LRS {tree.LongCount(lrs!)}, the oracle {oracle.Counts[lrsIndex]}");
        }
        // the header's LRS rank is the left boundary of the interval of the deepest internal node: the suffixes at the ranks LrsRank and LrsRank + 1 share exactly LrsDepth symbols
        if (layout.LrsDepth > 0 && layout.LrsRank >= 1 && layout.LrsRank < n)
        {
            long lcpDirect = files.CommonPrefix(files.Sa(layout.LrsRank), files.Sa(layout.LrsRank + 1), layout.LrsDepth + 2);
            Expect("lrs", lcpDirect == layout.LrsDepth, () => $"the suffixes at the ranks {layout.LrsRank} and {layout.LrsRank + 1} (read from the container) share {lcpDirect} symbols in the text, the header says {layout.LrsDepth}");
            Expect("lrs", tree.LcpAt(layout.LrsRank + 1) == layout.LrsDepth, () => $"LcpAt({layout.LrsRank + 1}) = {tree.LcpAt(layout.LrsRank + 1)}, header LRS depth {layout.LrsDepth}");
        }

        Navigation(tree, files, baseSet, oracle, support, layout, navCount, rankCount, pairCount, seed, n);
        TraverseStatistics(tree, layout, n, traverseMode);
        Wide64? wide = Traverse64Statistics(tree, layout, n, traverse64Mode);
        WalkResult? fullWalk = Walk(tree, files, layout, queries, oracle, subtreeQueries, walkMode, walkLimit, n, support);
        CompareTraversalWithWalk(wide, fullWalk);

        // the report
        foreach (string op in Checks.Keys.Union(Mismatches.Keys))
        {
            Row($"e_op_{op}_checks", Checks.GetValueOrDefault(op), "checks");
            Row($"e_op_{op}_mismatches", Mismatches.GetValueOrDefault(op), "mismatches");
        }
        long mismatches = Mismatches.Values.Sum();
        Row("e_int32_refused", Refused32, "calls", "32-bit members that refused by name above the 32-bit surface (REPORTED; within it a refusal is a mismatch)");
        Row("e_checks_total", Checks.Values.Sum(), "checks");
        Row("e_mismatches_total", mismatches, "mismatches");
        Row("e_rssanon_peak_mb", (rss.PeakKb * 1024.0 / 1e6).ToString("R", Inv), "MB", "this program's own RssAnon, polled every 50 ms; REPORTED, not the gate of the build (320 MB)");
        Row("e_seconds", Sec(wall), "s", "the whole step");
        foreach (string d in Details) Row("e_mismatch", d);
        string status = mismatches == 0 ? "ok" : "fail";
        Row("e_status", status);
        Row("e_result", mismatches == 0 ? "PASS" : "FAIL", "", mismatches == 0 ? "every answer equals the oracle's or is the documented refusal" : $"{mismatches} answers differ");
        return mismatches == 0 ? 0 : 3;
    }

    private static string SetHash(IReadOnlyList<HandoffQuery> queries)
    {
        using var sha = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        Span<byte> head = stackalloc byte[13];
        foreach (HandoffQuery q in queries)
        {
            BinaryPrimitives.WriteInt32LittleEndian(head, q.Bytes.Length);
            BinaryPrimitives.WriteInt64LittleEndian(head[4..], q.Origin);
            head[12] = q.Present ? (byte)1 : (byte)0;
            sha.AppendData(head);
            sha.AppendData(q.Bytes);
        }
        return Convert.ToHexStringLower(sha.GetHashAndReset());
    }

    // ------------------------------------------------------------------------------------------------ one query: count, exists, locate, paging, 32-bit members
    private static void CheckQuery(EsaSuffixTree tree, Files files, HandoffQuery q, ScanResult oracle, int cap, long n)
    {
        string s = Encoding.Latin1.GetString(q.Bytes);
        long truth = oracle.Counts[q.Index];
        string who = $"len {q.Bytes.Length} {(q.Present ? "cut at " + q.Origin : "absent")}";
        long count = tree.LongCount(s);
        Expect("count", count == truth, () => $"{who}: LongCount {count}, the text has {truth}");
        Expect("exists", tree.Contains(s) == truth > 0, () => $"{who}: Contains {tree.Contains(s)}, the text has {truth}");
        bool found = tree.TryFind(s, out IndexLocus locus);
        Expect("exists", found == truth > 0, () => $"{who}: TryFind {found}, the text has {truth}");
        if (found) Expect("count", tree.Count(locus) == truth && locus.Length == q.Bytes.Length, () => $"{who}: Count(locus) {tree.Count(locus)}, locus length {locus.Length}, the text has {truth}");
        if (truth <= int.MaxValue)
        {
            // the 32-bit member: within the 32-bit surface (n <= 2,147,483,590) it must answer; above it, the contract says "answers when the answer is a 32-bit number, NotSupportedException that names the 64-bit member otherwise",
            // so a refusal is accepted and counted (int32_refused), a wrong answer or another exception is not
            try
            {
                int c32 = tree.CountOccurrences(s);
                Expect("int32", c32 == truth, () => $"{who}: CountOccurrences {c32}, the text has {truth}");
            }
            catch (NotSupportedException e) when (n > IndexLimits.MaxFacadeText)
            {
                Refused32++;
                Ok("int32");
                _ = e;
            }
        }

        var page = new long[65_536];
        int first = tree.Locate(s, 0, page);
        Expect("locate", first == Math.Min(truth, page.Length), () => $"{who}: the first page has {first} positions, the text has {truth}");
        for (int i = 0; i < Math.Min(first, 16); i++)
        {
            long at = page[i];
            Expect("locate", files.Text(at, q.Bytes.Length).AsSpan().SequenceEqual(q.Bytes), () => $"{who}: position {at} of the first page does not hold the pattern");
        }

        if (truth <= cap)
        {
            // every page size gives the same positions; the pages concatenated are the oracle's list
            foreach (int pageSize in new[] { 1, 7, 65_536 })
            {
                var all = new List<long>();
                var buf = new long[pageSize];
                long skip = 0;
                int got;
                while ((got = tree.Locate(s, skip, buf)) > 0)
                {
                    for (int i = 0; i < got; i++) all.Add(buf[i]);
                    skip += got;
                }
                all.Sort();
                Expect("paging", all.SequenceEqual(oracle.Positions[q.Index]), () => $"{who}: pages of {pageSize} gave {all.Count} positions, the text has {oracle.Positions[q.Index].Count}");
            }

            Expect("paging", tree.Locate(s, truth, page) == 0 && tree.Locate(s, truth + 5, page) == 0 && tree.Locate(s, long.MaxValue, page) == 0, () => $"{who}: a page at or beyond the count is not empty");
            var viaEnum = tree.EnumerateOccurrences(s).Take(50).ToList();
            var viaPage = new long[Math.Min(truth, 50)];
            if (viaPage.Length > 0) tree.Locate(s, 0, viaPage);
            Expect("enumerate", viaEnum.SequenceEqual(viaPage), () => $"{who}: EnumerateOccurrences and the first page differ");
            try
            {
                IReadOnlyList<int> all32 = tree.FindAllOccurrences(s);
                var sorted = all32.Select(x => (long)x).OrderBy(x => x).ToList();
                Expect("int32", sorted.SequenceEqual(oracle.Positions[q.Index]), () => $"{who}: FindAllOccurrences gave {sorted.Count} positions, the text has {oracle.Positions[q.Index].Count}");
            }
            catch (NotSupportedException e) when (n > IndexLimits.MaxFacadeText)
            {
                // documented: above the 32-bit surface the member answers when the answer is a 32-bit list and refuses by name otherwise (a position above int.MaxValue is no answer of the 32-bit surface)
                Refused32++;
                Ok("int32");
                _ = e;
            }
        }
        else
        {
            // more occurrences than the oracle lists: the first page and a page from the middle hold positions at which the pattern really stands
            long mid = truth / 2;
            int got = tree.Locate(s, mid, page.AsSpan(0, 16));
            Expect("locate", got == Math.Min(16, truth - mid), () => $"{who}: the page at {mid} has {got} positions");
            for (int i = 0; i < got; i++)
            {
                long at = page[i];
                Expect("locate", files.Text(at, q.Bytes.Length).AsSpan().SequenceEqual(q.Bytes), () => $"{who}: position {at} does not hold the pattern");
            }
        }
    }

    // ------------------------------------------------------------------------------------------------ navigation, ranks, LCP, LCA, suffix links
    private static void Navigation(EsaSuffixTree tree, Files files, IReadOnlyList<HandoffQuery> set, ScanResult oracle, Dictionary<IndexOperation, IndexSupport> support, Layout layout, int navCount, int rankCount, int pairCount, ulong seed, long n)
    {
        long t = Stopwatch.GetTimestamp();
        var children = new IndexLocus[1024];
        foreach (HandoffQuery q in set.Where(x => x.Present).Take(navCount))
        {
            IndexLocus loc = tree.Root;
            // the descent, symbol by symbol: the count of every prefix is the width of its range in the suffix array that the container holds
            for (int len = 1; len <= q.Bytes.Length; len++)
            {
                bool ok = tree.TryExtendRight(loc, q.Bytes[len - 1], out loc);
                Expect("descent", ok, () => $"a prefix of {len} symbols of a query cut from the text is not extended (cut at {q.Origin})");
                if (!ok) break;
                (long lo, long hi) = files.Range(q.Bytes[..len]);
                Expect("descent", tree.Count(loc) == hi - lo && loc.Length == len && loc.Lo == lo && loc.Hi == hi - 1, () => $"prefix {len} of the query cut at {q.Origin}: locus {loc}, the suffix array has the ranks [{lo}, {hi - 1}]");
            }

            // up and down: the parent of the locus, and the child of the parent that starts with the same symbol, is the locus again
            if (!tree.IsExplicitNode(loc)) continue;
            if (loc.Length == 0) continue;
            if (!tree.TryParent(loc, out IndexLocus parent))
            {
                Expect("parent_child", false, () => $"an explicit node {loc} has no parent");
                continue;
            }

            Expect("parent_child", parent.Length < loc.Length && parent.Lo <= loc.Lo && parent.Hi >= loc.Hi, () => $"parent {parent} of {loc}");
            int symbol = tree.EdgeSymbol(loc, 0);
            // the edge of an explicit node starts with the symbol at the parent's depth
            Expect("parent_child", symbol == q.Bytes[(int)parent.Length], () => $"EdgeSymbol(node, 0) = {symbol}, the query has {q.Bytes[(int)parent.Length]} at the parent's depth {parent.Length}");
            bool down = tree.TryChild(parent, symbol, out IndexLocus again);
            Expect("parent_child", down && again == loc, () => $"TryChild(parent, {symbol}) = {(down ? again.ToString() : "none")}, the node is {loc}");
            int kids = tree.GetChildren(parent, children);
            Expect("parent_child", kids >= 2 || parent.Length == 0, () => $"the parent {parent} has {kids} children");
            if (kids <= children.Length)
            {
                long sum = 0;
                bool contains = false;
                for (int i = 0; i < kids; i++)
                {
                    sum += tree.Count(children[i]);
                    contains |= children[i] == loc;
                }
                Expect("parent_child", contains && sum == tree.Count(parent), () => $"children of {parent}: the node is among them {contains}, their counts sum to {sum}, the parent has {tree.Count(parent)}");
            }

            // the suffix link: the node's string without its first symbol (direct, from the text)
            if (support[IndexOperation.SuffixLink] != IndexSupport.Unsupported)
            {
                bool linked = tree.TrySuffixLink(loc, out IndexLocus link);
                if (loc.Length <= 100_000 && linked)
                {
                    byte[] shorter = q.Bytes.Length >= loc.Length ? q.Bytes[1..(int)loc.Length] : [];
                    (long lo, long hi) = files.Range(shorter);
                    Expect("suffix_link", link.Length == loc.Length - 1 && link.Lo == lo && link.Hi == hi - 1, () => $"suffix link of {loc} is {link}, the string without its first symbol has the ranks [{lo}, {hi - 1}]");
                }
                else
                {
                    Expect("suffix_link", linked || loc.Length == 1, () => $"explicit node {loc} has no suffix link");
                }
            }
            else
            {
                Expect("suffix_link", ThrowsNotSupported(() => tree.TrySuffixLink(loc, out _)), () => "the suffix link is Unsupported but the call did not throw NotSupportedException");
            }
        }

        // ranks: SuffixAt, RankOf, LcpAt against the container's own suffix array and the text
        ulong state = seed ^ 0xD1B54A32D192ED03UL;
        ulong Next()
        {
            unchecked
            {
                state += 0x9E3779B97F4A7C15UL;
                ulong z = state;
                z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
                z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
                return z ^ (z >> 31);
            }
        }

        var ranks = new List<long> { 0, 1, 2, n - 1, n };
        for (int i = 0; i < rankCount; i++) ranks.Add((long)(Next() % (ulong)(n + 1)));
        foreach (long r in ranks.Where(x => x >= 0 && x <= n))
        {
            long sa = files.Sa(r);
            Expect("suffixat", tree.SuffixAt(r) == sa, () => $"SuffixAt({r}) = {tree.SuffixAt(r)}, the container holds {sa}");
            long lcpDirect = r >= 2 ? files.CommonPrefix(files.Sa(r - 1), sa, 100_000_000) : 0;
            Expect("lcpat", tree.LcpAt(r) == lcpDirect, () => $"LcpAt({r}) = {tree.LcpAt(r)}, the suffixes at the ranks {r - 1} and {r} share {lcpDirect} symbols in the text");
            if (support[IndexOperation.InverseSuffixArrayAccess] != IndexSupport.Unsupported) Expect("rankof", tree.RankOf(sa) == r, () => $"RankOf({sa}) = {tree.RankOf(sa)}, the rank is {r}");
            else if (r == ranks[0]) Expect("rankof", ThrowsNotSupported(() => tree.RankOf(sa)), () => "RankOf is Unsupported at this size but the call did not throw NotSupportedException");
        }

        for (int i = 0; i < pairCount; i++)
        {
            long a = (long)(Next() % (ulong)(n + 1)), b = (long)(Next() % (ulong)(n + 1));
            if (a == b) continue;
            long lcp = files.CommonPrefix(files.Sa(Math.Min(a, b)), files.Sa(Math.Max(a, b)), 100_000_000);
            // lcp of two ranks is the minimum of the LCP array between them, which for suffixes in order equals the common prefix of the two suffixes themselves
            if (support[IndexOperation.Lcp] != IndexSupport.Unsupported) Expect("lcp", tree.Lcp(a, b) == lcp, () => $"Lcp({a}, {b}) = {tree.Lcp(a, b)}, the two suffixes share {lcp} symbols");
            if (support[IndexOperation.Lca] != IndexSupport.Unsupported && Math.Min(a, b) >= 1)
            {
                IndexLocus l = tree.Lca(a, b);
                Expect("lca", l.Length == lcp && l.Lo <= Math.Min(a, b) && l.Hi >= Math.Max(a, b), () => $"Lca({a}, {b}) = {l}, the two suffixes share {lcp} symbols");
            }
        }

        Row("e_navigation_s", Sec(t), "s", $"{navCount} descents, {ranks.Count} ranks, {pairCount} pairs");
    }

    private static bool ThrowsNotSupported(Action call)
    {
        try
        {
            call();
            return false;
        }
        catch (NotSupportedException)
        {
            return true;
        }
    }

    // ------------------------------------------------------------------------------------------------ Traverse: the statistics of the whole tree, or the documented refusal
    private static void TraverseStatistics(EsaSuffixTree tree, Layout layout, long n, string mode)
    {
        long t = Stopwatch.GetTimestamp();
        string status;
        string note = "";
        if (n + 1 > int.MaxValue || n > IndexLimits.MaxFacadeText)
        {
            // the 32-bit visitor cannot be told n + 1 leaves: the member refuses by name, never a wrapped number (OpenIndexLargeTests)
            try
            {
                tree.Traverse(new StatsVisitor());
                Expect("traverse", false, () => "Traverse ran on a text above 2^31 symbols with a 32-bit visitor");
                status = "fail";
            }
            catch (NotSupportedException e)
            {
                Expect("traverse", true, () => "");
                status = "refused";
                note = e.Message.Replace('\t', ' ').Replace('\n', ' ');
            }
        }
        else
        {
            long need = 4 * n;
            long memory = VisibleMemoryBytes();
            if (mode == "no" || (mode == "auto" && (memory == 0 || need > memory / 4)))
            {
                status = "skipped";
                note = mode == "no" ? "--traverse no" : $"Traverse holds a table of 4 bytes a symbol ({need} bytes) and the memory visible is {memory} bytes: more than a quarter";
            }
            else
            {
                var v = new StatsVisitor();
                tree.Traverse(v);
                Expect("traverse", v.Nodes == layout.Nodes, () => $"Traverse visited {v.Nodes} nodes, the header says {layout.Nodes}");
                Expect("traverse", v.Leaves == n + 1, () => $"Traverse visited {v.Leaves} leaves, the text has {n + 1} suffixes with the empty one");
                Expect("traverse", v.MaxInternalDepth == layout.LrsDepth, () => $"the deepest internal node of Traverse has {v.MaxInternalDepth} symbols, the header LRS depth is {layout.LrsDepth}");
                status = "ok";
                Row("e_traverse_nodes", v.Nodes, "nodes");
                Row("e_traverse_leaves", v.Leaves, "nodes");
                Row("e_traverse_depth", v.MaxInternalDepth, "symbols");
            }
        }

        Row("e_traverse_status", status, "", note);
        Row("e_traverse_s", Sec(t), "s");
    }

    // ------------------------------------------------------------------------------------------------ TraverseLong (S2.18): the whole tree in one call, at 64 bits, at any size
    private sealed record Wide64(long Nodes, long Leaves, long Internal, long Depth, long EdgeSum);

    /// <summary>
    /// Walks the whole tree with the 64-bit visitor and compares the counts with the header: the nodes (the header's node count), the leaves (n + 1), the deepest internal node (the header's LRS depth), and the enters and exits (one each for every node but the root).
    /// The traversal holds a stack of at most the height of the tree and no table of n entries; a tree that needs more than its 2^24 frames is <see cref="NotSupportedException"/> by name: the status is then `refused` with the message, and the checker accepts it
    /// only for a tree whose LRS depth is at least 2^24 - 1 (fewer open levels cannot occur below that depth).
    /// </summary>
    private static Wide64? Traverse64Statistics(EsaSuffixTree tree, Layout layout, long n, string mode)
    {
        long t = Stopwatch.GetTimestamp();
        string status;
        string note = "";
        Wide64? result = null;
        if (mode == "no")
        {
            status = "skipped";
            note = "--traverse64 no";
        }
        else
        {
            var v = new StatsVisitor64(n);
            try
            {
                tree.TraverseLong(v);
                Expect("traverse64", v.Nodes == layout.Nodes, () => $"TraverseLong visited {v.Nodes} nodes, the header says {layout.Nodes}");
                Expect("traverse64", v.Leaves == n + 1, () => $"TraverseLong visited {v.Leaves} leaves, the text has {n + 1} suffixes with the empty one");
                Expect("traverse64", v.MaxInternalDepth == layout.LrsDepth, () => $"the deepest internal node of TraverseLong has {v.MaxInternalDepth} symbols, the header LRS depth is {layout.LrsDepth}");
                Expect("traverse64", v.Enters == v.Nodes - 1 && v.Exits == v.Enters, () => $"TraverseLong entered {v.Enters} and left {v.Exits} branches for {v.Nodes} nodes");
                status = "ok";
                result = new Wide64(v.Nodes, v.Leaves, v.Internal, v.MaxInternalDepth, v.EdgeSum);
                Row("e_traverse64_nodes", v.Nodes, "nodes");
                Row("e_traverse64_leaves", v.Leaves, "nodes");
                Row("e_traverse64_depth", v.MaxInternalDepth, "symbols");
                Row("e_traverse64_edge_sum", v.EdgeSum, "symbols");
            }
            catch (NotSupportedException e)
            {
                status = "refused";
                note = e.Message.Replace('\t', ' ').Replace('\n', ' ');
            }
            catch (Exception e) when (e is InvalidDataException)
            {
                Unexpected("traverse64", e);
                status = "fail";
                note = e.Message.Replace('\t', ' ').Replace('\n', ' ');
            }
        }

        Row("e_traverse64_status", status, "", note);
        Row("e_traverse64_s", Sec(t), "s");
        return result;
    }

    /// <summary>Where both the 64-bit traversal and the full walk by GetChildren ran, they are two independent walks of the same tree and must agree on everything they count.</summary>
    private static void CompareTraversalWithWalk(Wide64? wide, WalkResult? walk)
    {
        if (wide is null || walk is null) return;
        Expect("traverse64", wide.Nodes == walk.Nodes, () => $"TraverseLong visited {wide.Nodes} nodes, the walk by GetChildren {walk.Nodes}");
        Expect("traverse64", wide.Leaves == walk.Leaves, () => $"TraverseLong visited {wide.Leaves} leaves, the walk {walk.Leaves}");
        Expect("traverse64", wide.Internal == walk.Internal, () => $"TraverseLong visited {wide.Internal} internal nodes, the walk {walk.Internal}");
        Expect("traverse64", wide.Depth == walk.MaxDepth, () => $"the deepest internal node of TraverseLong has {wide.Depth} symbols, the walk's has {walk.MaxDepth}");
        Expect("traverse64", wide.EdgeSum == walk.EdgeSum, () => $"the edges of TraverseLong add up to {wide.EdgeSum} symbols, the walk's to {walk.EdgeSum}");
    }

    // ------------------------------------------------------------------------------------------------ the walk over the long navigation members: the whole tree, or the subtrees that the oracle counted
    private sealed record WalkResult(long Nodes, long Leaves, long Internal, long MaxDepth, long Checks, long Bad, long EdgeSum);

    /// <summary>Walks the subtree of an explicit node through the long navigation members. The hot loop keeps plain counters (no closure per check); a failed check writes its detail and counts.</summary>
    private static WalkResult WalkSubtree(EsaSuffixTree tree, IndexLocus top, bool deep)
    {
        long nodes = 0, leaves = 0, internalNodes = 0, maxDepth = 0, checks = 0, bad = 0, visited = 0, edges = 0;
        var stack = new Stack<IndexLocus>();
        stack.Push(top);
        var buf = new IndexLocus[1024];

        void Bad(string detail)
        {
            bad++;
            if (Details.Count < 10) Details.Add("walk: " + detail);
        }

        while (stack.Count > 0)
        {
            IndexLocus node = stack.Pop();
            nodes++;
            long count = tree.Count(node);
            if (node.Lo == node.Hi)
            {
                // a single rank: a leaf (the terminator child of the root, rank 0, counts no occurrence of a non-empty string and is a leaf all the same)
                leaves++;
                continue;
            }

            internalNodes++;
            if (node.Length > maxDepth) maxDepth = node.Length;
            int kids = tree.GetChildren(node, buf);
            if (kids > buf.Length)
            {
                buf = new IndexLocus[kids];
                kids = tree.GetChildren(node, buf);
            }

            checks++;
            if (kids < 2 && !(node.Length == 0 && kids >= 1)) Bad($"the internal node {node} has {kids} children");
            long sum = 0;
            int previous = int.MinValue;
            for (int i = 0; i < kids; i++)
            {
                IndexLocus c = buf[i];
                sum += tree.Count(c);
                edges += c.Length - node.Length;
                int first = tree.EdgeSymbol(c, 0);
                checks++;
                if (!(c.Length > node.Length && c.Lo >= node.Lo && c.Hi <= node.Hi && first > previous)) Bad($"child {c} of {node}: depth, range or order of the first symbols ({previous} then {first}) is wrong");
                previous = first;
                if (deep && (visited++ & 15) == 0)
                {
                    checks += 2;
                    if (!(tree.TryChild(node, first, out IndexLocus again) && again == c)) Bad($"TryChild({node}, {first}) is not the child {c}");
                    if (!(tree.TryParent(c, out IndexLocus up) && up == node)) Bad($"TryParent({c}) is not {node}");
                }

                stack.Push(c);
            }

            checks++;
            if (sum != count) Bad($"the counts of the children of {node} sum to {sum}, the node has {count}");
        }

        return new WalkResult(nodes, leaves, internalNodes, maxDepth, checks, bad, edges);
    }

    private static void AddWalk(WalkResult w)
    {
        Checks["walk"] = Checks.GetValueOrDefault("walk") + w.Checks;
        if (w.Bad > 0) Mismatches["walk"] = Mismatches.GetValueOrDefault("walk") + w.Bad;
    }

    private static WalkResult? Walk(EsaSuffixTree tree, Files files, Layout layout, IReadOnlyList<HandoffQuery> queries, ScanResult oracle, List<(int Index, IndexLocus Locus, int Length)> subtrees, string mode, long limit, long n, Dictionary<IndexOperation, IndexSupport> support)
    {
        long t = Stopwatch.GetTimestamp();
        bool full = mode == "full" || (mode == "auto" && layout.Nodes <= limit);
        WalkResult? fullResult = null;
        if (mode == "none")
        {
            Row("e_walk_mode", "none", "", "--walk none");
            return null;
        }

        if (full)
        {
            WalkResult w = WalkSubtree(tree, tree.Root, deep: false);
            AddWalk(w);
            Expect("walk", w.Nodes == layout.Nodes, () => $"the walk visited {w.Nodes} nodes, the header says {layout.Nodes}");
            Expect("walk", w.Leaves == n + 1, () => $"the walk found {w.Leaves} leaves, the text has {n + 1} suffixes");
            Expect("walk", w.MaxDepth == layout.LrsDepth, () => $"the deepest internal node has {w.MaxDepth} symbols, the header LRS depth is {layout.LrsDepth}");
            Row("e_walk_mode", "full", "", "every node of the tree through GetChildren");
            Row("e_walk_nodes", w.Nodes, "nodes");
            Row("e_walk_leaves", w.Leaves, "nodes");
            Row("e_walk_depth", w.MaxDepth, "symbols");
            Row("e_walk_edge_sum", w.EdgeSum, "symbols");
            fullResult = w;
        }
        else
        {
            long nodes = 0, leaves = 0;
            foreach ((int index, IndexLocus locus, int length) in subtrees)
            {
                long truth = oracle.Counts[index];
                Expect("walk", tree.Count(locus) == truth && locus.Length == length, () => $"the subtree of a prefix of {length} symbols: Count {tree.Count(locus)}, the oracle {truth}");
                WalkResult w = WalkSubtree(tree, locus, deep: true);
                AddWalk(w);
                Expect("walk", w.Leaves == truth, () => $"the subtree of a prefix of {length} symbols has {w.Leaves} leaves in the walk, the oracle counts {truth} occurrences");
                nodes += w.Nodes;
                leaves += w.Leaves;
            }

            Row("e_walk_mode", "sample", "", $"{subtrees.Count} subtrees of prefixes, each checked against the oracle's count of the prefix (the whole tree has {layout.Nodes} nodes, above the limit {limit})");
            Row("e_walk_nodes", nodes, "nodes");
            Row("e_walk_leaves", leaves, "nodes");
        }

        Row("e_walk_s", Sec(t), "s");
        return fullResult;
    }
}
