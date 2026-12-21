using System.Diagnostics;
using System.Globalization;
using System.Security.Cryptography;
using SuffixTree;
using SuffixTree.Esa;
using SuffixTree.Indexing;

// TraverseProbe (work package S2.18). See TraverseProbe.csproj for what it is.
//   TraverseProbe <container> <open|t32|t64|walk> [--label L] [--hash yes|no]
// Rows go to stdout as `R<TAB>probe<TAB>metric<TAB>value<TAB>unit<TAB>label`. Exit code 0 = the walk ended, 3 = an exception, 2 = usage.
// The counting visitor counts nodes, leaves, internal nodes, the deepest internal node (its string depth), the sum of all edge lengths (an internal node: end - start; a leaf: n - start + 1) and the deepest nesting of
// EnterBranch / ExitBranch (the height H of the tree: the open frames of the 64-bit traversal never exceed it); with --hash yes (the default) it also hashes the events (SHA-256 of a binary encoding that is the same for the
// 32-bit and the 64-bit visitor: a byte N then five 64-bit numbers, a byte E then a 32-bit key, a byte X), so that two traversals of one tree can be told equal by one line.
// RssAnon is read from /proc/self/status by a thread every 10 ms: `rssanon_open_mb` when the container is open and before the walk, `rssanon_peak_mb` the largest value from the start of the walk.
static class Program
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static string label = "probe";

    private static void Row(string metric, object value, string unit = "") => Console.WriteLine($"R\tprobe\t{metric}\t{Convert.ToString(value, Inv)}\t{unit}\t{label}");

    private sealed class OwnRss : IDisposable
    {
        private readonly Thread _thread;
        private volatile bool _stop;
        private long _peakKb;

        internal OwnRss()
        {
            _thread = new Thread(() =>
            {
                while (!_stop)
                {
                    long kb = Read();
                    if (kb > Interlocked.Read(ref _peakKb)) Interlocked.Exchange(ref _peakKb, kb);
                    Thread.Sleep(10);
                }
            }) { IsBackground = true };
            _thread.Start();
        }

        private static readonly byte[] Status = new byte[16384];
        private static readonly byte[] Key = "RssAnon:"u8.ToArray();

        /// <summary>RssAnon in kB from /proc/self/status, read into a buffer that is reused and parsed by hand: the sampler makes no garbage (a sampler that allocates grows the heap that it measures).</summary>
        internal static long Read()
        {
            try
            {
                using Microsoft.Win32.SafeHandles.SafeFileHandle handle = File.OpenHandle("/proc/self/status");
                int got = RandomAccess.Read(handle, Status, 0);
                int at = Status.AsSpan(0, got).IndexOf(Key);
                if (at < 0) return 0;
                long value = 0;
                for (int i = at + Key.Length; i < got && Status[i] != (byte)'\n'; i++)
                    if (Status[i] is >= (byte)'0' and <= (byte)'9') value = (value * 10) + (Status[i] - (byte)'0');
                return value;
            }
            catch (IOException)
            {
                return 0;
            }
        }

        internal long PeakKb => Interlocked.Read(ref _peakKb);

        internal void ResetPeak() => Interlocked.Exchange(ref _peakKb, Read());

        public void Dispose()
        {
            _stop = true;
            _thread.Join();
        }
    }

    private sealed class Counts
    {
        private readonly IncrementalHash? _hash;
        private readonly byte[] _buffer = new byte[1 << 16];
        private int _used;
        private readonly long _n;
        internal long Nodes, Leaves, Internal, Deepest, EdgeSum, Enters, Exits, Height, Open;

        internal Counts(long n, bool hash)
        {
            _n = n;
            _hash = hash ? IncrementalHash.CreateHash(HashAlgorithmName.SHA256) : null;
        }

        private void Put(byte kind, long a, long b, long c, long d, long e, int count)
        {
            if (_hash is null) return;
            if (_used + 1 + (8 * count) > _buffer.Length) Flush();
            _buffer[_used++] = kind;
            if (count > 0) Number(a);
            if (count > 1) Number(b);
            if (count > 2) Number(c);
            if (count > 3) Number(d);
            if (count > 4) Number(e);
        }

        private void Number(long x)
        {
            BitConverter.TryWriteBytes(_buffer.AsSpan(_used), x);
            _used += 8;
        }

        private void Flush()
        {
            _hash!.AppendData(_buffer.AsSpan(0, _used));
            _used = 0;
        }

        internal void Node(long start, long end, long leaves, long children, long depth)
        {
            Nodes++;
            if (end == -1)
            {
                Leaves++;
                EdgeSum += _n - start + 1;
            }
            else
            {
                Internal++;
                EdgeSum += end - start;
                long sd = depth + (end - start);
                if (sd > Deepest) Deepest = sd;
            }

            Put((byte)'N', start, end, leaves, children, depth, 5);
        }

        internal void Enter(int key)
        {
            Enters++;
            if (++Open > Height) Height = Open;
            Put((byte)'E', key, 0, 0, 0, 0, 1);
        }

        internal void Exit()
        {
            Exits++;
            Open--;
            Put((byte)'X', 0, 0, 0, 0, 0, 0);
        }

        internal string Sha256()
        {
            if (_hash is null) return "off";
            Flush();
            return Convert.ToHexString(_hash.GetHashAndReset()).ToLowerInvariant();
        }
    }

    private sealed class Visitor32(Counts c) : ISuffixTreeVisitor
    {
        public void VisitNode(int startIndex, int endIndex, int leafCount, int childCount, int depth) => c.Node(startIndex, endIndex, leafCount, childCount, depth);

        public void EnterBranch(int key) => c.Enter(key);

        public void ExitBranch() => c.Exit();
    }

#if !NO_T64
    private sealed class Visitor64(Counts c) : ISuffixTreeLongVisitor
    {
        public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => c.Node(startIndex, endIndex, leafCount, childCount, depth);

        public void EnterBranch(int key) => c.Enter(key);

        public void ExitBranch() => c.Exit();
    }
#endif

    private static int Main(string[] args)
    {
        if (args.Length < 2)
        {
            Console.Error.WriteLine("usage: TraverseProbe <container> <open|t32|t64|walk> [--label L] [--hash yes|no]");
            return 2;
        }

        string container = args[0], mode = args[1];
        var o = new Dictionary<string, string>();
        for (int i = 2; i + 1 < args.Length; i += 2) o[args[i].TrimStart('-')] = args[i + 1];
        label = o.GetValueOrDefault("label", mode);
        bool hash = o.GetValueOrDefault("hash", "yes") == "yes" && mode != "walk"; // the walk does not know the occurrences: its events are not those of Traverse
        try
        {
            using var rss = new OwnRss();
            long t0 = Stopwatch.GetTimestamp();
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(container, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
            double openSeconds = Seconds(t0);
            long n = tree.TextLength;
            Row("n", n, "symbols");
            Row("open_s", openSeconds, "s");
            Row("header_nodes", tree.NodeCountLong, "nodes");
            GC.Collect();
            GC.WaitForPendingFinalizers();
            rss.ResetPeak();
            Row("rssanon_open_mb", OwnRss.Read() / 1000.0, "MB");
            if (mode == "open")
            {
                Row("rssanon_peak_mb", rss.PeakKb / 1000.0, "MB");
                return 0;
            }

            var counts = new Counts(n, hash);
            long t1 = Stopwatch.GetTimestamp();
            switch (mode)
            {
                case "t32":
                    tree.Traverse(new Visitor32(counts));
                    break;
#if !NO_T64
                case "t64":
                    tree.TraverseLong(new Visitor64(counts));
                    break;
#endif
                case "walk":
                    Walk(tree, counts);
                    break;
                default:
                    Console.Error.WriteLine($"unknown mode {mode}");
                    return 2;
            }

            Row("traverse_s", Seconds(t1), "s");
            Row("nodes", counts.Nodes, "nodes");
            Row("leaves", counts.Leaves, "nodes");
            Row("internal", counts.Internal, "nodes");
            Row("depth", counts.Deepest, "symbols");
            Row("edge_sum", counts.EdgeSum, "symbols");
            Row("enters", counts.Enters, "events");
            Row("exits", counts.Exits, "events");
            Row("height", counts.Height, "levels");
            Row("events_sha256", counts.Sha256());
            Row("rssanon_peak_mb", rss.PeakKb / 1000.0, "MB");
            Row("result", counts.Nodes == tree.NodeCountLong && counts.Leaves == (n == 0 ? 0 : n + 1) ? "ok" : "MISMATCH");
            return 0;
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            Row("result", "FAIL", $"{e.GetType().Name}: {e.Message.Replace('\t', ' ').Replace('\n', ' ')}");
            return 3;
        }
    }

    private static double Seconds(long start) => (Stopwatch.GetTimestamp() - start) / (double)Stopwatch.Frequency;

    /// <summary>The walk by GetChildren: a stack of the pending siblings (the children are pushed in reverse, so that the events are those of Traverse; only the counts and the order of the nodes matter here, not the occurrences).</summary>
    private static void Walk(EsaSuffixTree tree, Counts counts)
    {
        long n = tree.TextLength;
        ISuffixTreeNavigation nav = tree;
        var stack = new Stack<(IndexLocus Node, long ParentDepth)>();
        stack.Push((tree.Root, -1));
        var buffer = new IndexLocus[1024];
        while (stack.Count > 0)
        {
            (IndexLocus node, long parentDepth) = stack.Pop();
            bool root = parentDepth < 0;
            if (!root && node.Lo == node.Hi)
            {
                counts.Node(n + 1 - (node.Length - parentDepth), -1, 1, 0, parentDepth); // the start that makes the leaf's edge, n - start + 1, the length of the suffix and its terminator less the depth of the parent
                counts.Enters++;
                counts.Exits++;
                continue;
            }

            int kids = nav.GetChildren(node, buffer);
            if (kids > buffer.Length)
            {
                buffer = new IndexLocus[kids];
                kids = nav.GetChildren(node, buffer);
            }

            if (root) counts.Node(0, 0, n + 1, kids, 0);
            else
            {
                counts.Node(0, node.Length - parentDepth, node.Hi - node.Lo + 1, kids, parentDepth);
                counts.Enters++;
                counts.Exits++;
            }

            for (int i = kids - 1; i >= 0; i--) stack.Push((buffer[i], node.Length));
        }
    }
}
