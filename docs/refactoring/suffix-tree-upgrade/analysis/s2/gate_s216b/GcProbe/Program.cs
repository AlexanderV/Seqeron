// S2.16b measurement driver (rows B1, B6b, B7). Outside src/ and apps/: it adds no member to the product. It loads the Bench of a PUBLISHED build by reflection (as abapp and LocateProbe do), runs its entry point in this
// process and, beside it, samples the counters of the collector (they allocate nothing that matters: a row of text a sample) so that the garbage that nothing collects can be seen in the time series of the allocation counters.
// What the process holds in its mappings (the part of the GC reservation that is resident, the C library's heap, the arenas) is read from OUTSIDE by smaps_sampler.py (the anchor file names an address inside the managed
// heap): the reading of /proc/self/smaps in this process allocated more garbage than the builder under study at 10^7 symbols, so it is not done here.
//
//   usage:  dotnet GcProbe.dll --bench <SuffixTree.Esa.Bench.dll> --out <series.tsv> [--interval-ms 50] [--collect-at-markers] [--collect-every-ms N] [--ticks <ticks.tsv>] -- <the Bench's arguments>
//   (<series>.anchor holds the address of a pinned byte array inside the managed heap, for smaps_sampler.py)
//   example: dotnet GcProbe.dll --bench bin/bench/SuffixTree.Esa.Bench.dll --out run.series.tsv -- sesa resume build --input t.txt --work w --threads 4 --psi false --resume false --markers true --label x
//
//   --out               the series: one row every --interval-ms (default 50): wall clock (unix ms), the phase (the last marker the Bench printed), RssAnon of /proc/self/status, GC.GetTotalMemory(false),
//                       GC.GetTotalAllocatedBytes(false), the collections of generations 0, 1, 2, the total pause (ms), the collections that GarbageBound forced (read by reflection of this driver),
//                       the heap size, the committed bytes and the fragmentation of the last collection (GC.GetGCMemoryInfo)
//   <series>.markers    the marker lines the Bench prints ("M<TAB>name<TAB>seconds", --markers true) with the wall clock of the moment they were printed (the series is cut at them)
//   --collect-at-markers   a PROBE of the cause, never a setting: force GC.Collect(2, Aggressive) when a marker is printed (the garbage of a phase is dropped at its boundary, from outside the build)
//   --collect-every-ms N   a PROBE of the cause: force the same collection every N ms from a thread of this driver (the ideal bound)
//   --ticks FILE        the runtime's allocation ticks (an EventListener, GC keyword, verbose) summed by phase and type: which types the garbage is made of (the listener costs time: not a timed run)
//
// The Bench's own rows and markers go to stdout as always. A run of this driver is a measurement of the product through its public entry point; nothing here is shipped.
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Diagnostics.Tracing;
using System.Globalization;
using System.Reflection;
using System.Runtime;
using System.Runtime.InteropServices;
using System.Runtime.Loader;
using System.Text;
using Microsoft.Win32.SafeHandles;

namespace GcProbe;

internal static class Program
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static volatile string _phase = "init";
    private static long _forcedByProbe;
    private static Func<long>? _forced;

    private static int Main(string[] args)
    {
        string? bench = null, outPath = null, ticksPath = null;
        int interval = 50, every = 0;
        bool atMarkers = false;
        int i = 0;
        for (; i < args.Length && args[i] != "--"; i++)
        {
            switch (args[i])
            {
                case "--bench": bench = args[++i]; break;
                case "--out": outPath = args[++i]; break;
                case "--interval-ms": interval = int.Parse(args[++i], Inv); break;
                case "--collect-at-markers": atMarkers = true; break;
                case "--collect-every-ms": every = int.Parse(args[++i], Inv); break;
                case "--ticks": ticksPath = args[++i]; break;
                default: Console.Error.WriteLine($"unknown option {args[i]}"); return 2;
            }
        }
        if (bench is null || outPath is null || i >= args.Length) { Console.Error.WriteLine("usage: GcProbe --bench <dll> --out <series.tsv> [--interval-ms 50] [--collect-at-markers] [--collect-every-ms N] [--ticks FILE] -- <Bench arguments>"); return 2; }
        string[] benchArgs = args[(i + 1)..];
        string benchDir = Path.GetDirectoryName(Path.GetFullPath(bench))!;
        AssemblyLoadContext.Default.Resolving += (_, name) =>
        {
            string candidate = Path.Combine(benchDir, name.Name + ".dll");
            return File.Exists(candidate) ? AssemblyLoadContext.Default.LoadFromAssemblyPath(candidate) : null;
        };
        Assembly asm = Assembly.LoadFrom(Path.GetFullPath(bench));
        MethodInfo entry = asm.EntryPoint ?? throw new InvalidOperationException("the Bench has no entry point");
        BindForced(benchDir);

        using var markers = new StreamWriter(outPath + ".markers", append: false, new UTF8Encoding(false));
        TextWriter original = Console.Out;
        Console.SetOut(new StampingWriter(original, markers, atMarkers));
        using var ticks = ticksPath is null ? null : new TickListener();

        var stop = new ManualResetEventSlim(false);
        Thread sampler = new(() => Sample(outPath, interval, stop)) { IsBackground = true, Name = "gcprobe-sampler" };
        sampler.Start();
        Thread? collector = null;
        if (every > 0)
        {
            collector = new Thread(() =>
            {
                while (!stop.Wait(every)) Force();
            })
            { IsBackground = true, Name = "gcprobe-collector" };
            collector.Start();
        }
        int rc;
        try
        {
            object? result = entry.Invoke(null, [benchArgs]);
            rc = result is int r ? r : 0;
        }
        catch (TargetInvocationException e)
        {
            Console.Error.WriteLine(e.InnerException);
            rc = 1;
        }
        _phase = "end";
        Thread.Sleep(interval * 2);
        stop.Set();
        sampler.Join();
        collector?.Join();
        original.Flush();
        Console.Error.WriteLine($"GCPROBE forced_by_probe={Interlocked.Read(ref _forcedByProbe)} forced_by_bound={_forced?.Invoke() ?? -1} gc0={GC.CollectionCount(0)} gc1={GC.CollectionCount(1)} gc2={GC.CollectionCount(2)} pause_ms={GC.GetTotalPauseDuration().TotalMilliseconds.ToString("F1", Inv)} allocated={GC.GetTotalAllocatedBytes(false)}");
        if (ticks is not null) ticks.Write(ticksPath!);
        return rc;
    }

    /// <summary>The collection a probe forces (the one GarbageBound makes: blocking, compacting, Aggressive).</summary>
    private static void Force()
    {
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        Interlocked.Increment(ref _forcedByProbe);
    }

    /// <summary>Reads GarbageBound.Shared.Forced by reflection (internal members of the product: a read of the driver, no member is added for it); -1 when the head has no such member.</summary>
    private static void BindForced(string benchDir)
    {
        try
        {
            Assembly esa = AssemblyLoadContext.Default.LoadFromAssemblyPath(Path.Combine(benchDir, "SuffixTree.Esa.dll"));
            Type? t = esa.GetType("SuffixTree.Esa.External.GarbageBound");
            PropertyInfo? shared = t?.GetProperty("Shared", BindingFlags.Static | BindingFlags.NonPublic | BindingFlags.Public);
            PropertyInfo? forced = t?.GetProperty("Forced", BindingFlags.Instance | BindingFlags.NonPublic | BindingFlags.Public);
            if (shared is null || forced is null) return;
            _forced = () => Convert.ToInt64(forced.GetValue(shared.GetValue(null)), Inv);
        }
        catch (Exception e) when (e is IOException or BadImageFormatException or FileLoadException or TargetInvocationException)
        {
            Console.Error.WriteLine($"GCPROBE: GarbageBound not readable: {e.Message}");
        }
    }

    private static readonly byte[] StatusBuffer = new byte[16384];

    private static void Sample(string path, int interval, ManualResetEventSlim stop)
    {
        // an address inside the GC reservation, for the outside sampler (the pinned array stays where it is)
        byte[] anchor = GC.AllocateArray<byte>(256, pinned: true);
        File.WriteAllText(path + ".anchor", ((ulong)(nint)Marshal.UnsafeAddrOfPinnedArrayElement(anchor, 0)).ToString("x", Inv) + "\n");
        using var w = new StreamWriter(path, append: false, new UTF8Encoding(false));
        w.WriteLine("t_unix_ms\tphase\trssanon_kb\ttotal_memory\tallocated\tgc0\tgc1\tgc2\tpause_ms\tforced_by_bound\tlast_heap_size\tlast_committed\tlast_fragmented\tlast_gc_index");
        var line = new StringBuilder(256);
        while (true)
        {
            bool last = stop.IsSet;
            line.Clear();
            GCMemoryInfo info = GC.GetGCMemoryInfo(GCKind.Any);
            line.Append(DateTimeOffset.UtcNow.ToUnixTimeMilliseconds()).Append('\t').Append(_phase).Append('\t').Append(ReadRssAnonKb()).Append('\t')
                .Append(GC.GetTotalMemory(false)).Append('\t').Append(GC.GetTotalAllocatedBytes(false)).Append('\t')
                .Append(GC.CollectionCount(0)).Append('\t').Append(GC.CollectionCount(1)).Append('\t').Append(GC.CollectionCount(2)).Append('\t')
                .Append((long)GC.GetTotalPauseDuration().TotalMilliseconds).Append('\t').Append(_forced?.Invoke() ?? -1).Append('\t')
                .Append(info.HeapSizeBytes).Append('\t').Append(info.TotalCommittedBytes).Append('\t').Append(info.FragmentedBytes).Append('\t').Append(info.Index);
            w.WriteLine(line);
            if (last) break;
            stop.Wait(interval);
            GC.KeepAlive(anchor);
        }
    }

    /// <summary>RssAnon of /proc/self/status read into one reused buffer (no string is made).</summary>
    private static long ReadRssAnonKb()
    {
        using SafeFileHandle h = File.OpenHandle("/proc/self/status");
        int n = RandomAccess.Read(h, StatusBuffer, 0);
        ReadOnlySpan<byte> s = StatusBuffer.AsSpan(0, n);
        int at = s.IndexOf("RssAnon:"u8);
        if (at < 0) return -1;
        long v = 0;
        for (int k = at + 8; k < s.Length; k++)
        {
            byte c = s[k];
            if (c >= (byte)'0' && c <= (byte)'9') v = (v * 10) + (c - (byte)'0');
            else if (v > 0) break;
        }
        return v;
    }

    /// <summary>Stdout of the Bench, line by line: the marker lines are stamped with the wall clock into the markers file and move the phase; with <c>collectAtMarkers</c> the heap is collected when one is printed.</summary>
    private sealed class StampingWriter(TextWriter inner, TextWriter markers, bool collectAtMarkers) : TextWriter
    {
        private readonly StringBuilder _line = new();
        private readonly object _gate = new();

        public override Encoding Encoding => inner.Encoding;

        public override void Write(char value)
        {
            lock (_gate)
            {
                if (value == '\n')
                {
                    string text = _line.ToString().TrimEnd('\r');
                    _line.Clear();
                    Line(text);
                }
                else _line.Append(value);
            }
        }

        public override void Write(string? value)
        {
            if (value is null) return;
            foreach (char c in value) Write(c);
        }

        public override void Write(char[] buffer, int index, int count)
        {
            for (int k = 0; k < count; k++) Write(buffer[index + k]);
        }

        public override void Flush() => inner.Flush();

        private void Line(string text)
        {
            if (text.StartsWith("M\t", StringComparison.Ordinal))
            {
                string name = text.Split('\t')[1];
                markers.WriteLine(DateTimeOffset.UtcNow.ToUnixTimeMilliseconds().ToString(Inv) + "\t" + text);
                markers.Flush();
                if (collectAtMarkers) Force();
                _phase = name;
            }
            inner.WriteLine(text);
            inner.Flush();
        }
    }

    /// <summary>Sums the allocation ticks of the runtime by phase and type (GCAllocationTick_V4: about every 100 KB of small-object allocation).</summary>
    private sealed class TickListener : EventListener
    {
        private readonly ConcurrentDictionary<(string Phase, string Type, string Kind), long> _bytes = new();

        protected override void OnEventSourceCreated(EventSource source)
        {
            if (source.Name == "Microsoft-Windows-DotNETRuntime") EnableEvents(source, EventLevel.Verbose, (EventKeywords)0x1);
        }

        protected override void OnEventWritten(EventWrittenEventArgs e)
        {
            if (e.EventName is null || !e.EventName.StartsWith("GCAllocationTick", StringComparison.Ordinal) || e.Payload is null || e.PayloadNames is null) return;
            long amount = 0;
            string type = "?", kind = "small";
            for (int k = 0; k < e.PayloadNames.Count; k++)
            {
                switch (e.PayloadNames[k])
                {
                    case "AllocationAmount64": amount = Convert.ToInt64(e.Payload[k], Inv); break;
                    case "TypeName": type = e.Payload[k]?.ToString() ?? "?"; break;
                    case "AllocationKind": kind = Convert.ToInt32(e.Payload[k], Inv) == 0 ? "small" : "large"; break;
                }
            }
            _bytes.AddOrUpdate((_phase, type, kind), amount, (_, old) => old + amount);
        }

        internal void Write(string path)
        {
            using var w = new StreamWriter(path, append: false, new UTF8Encoding(false));
            w.WriteLine("phase\tkind\ttype\tbytes");
            foreach (var row in _bytes.OrderBy(r => r.Key.Phase, StringComparer.Ordinal).ThenByDescending(r => r.Value))
            {
                w.WriteLine(string.Join('\t', row.Key.Phase, row.Key.Kind, row.Key.Type, row.Value.ToString(Inv)));
            }
        }
    }
}
