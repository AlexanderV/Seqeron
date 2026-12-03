using System.Diagnostics;
using SuffixTree.Esa;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Bench;

/// <summary>
/// Work package S2.9: the whole in-memory tree of <see cref="EsaSuffixTreeFactory"/> (SA-IS, the LCP kernel, the child table, the statistics) from a string or from a packed text that was made from the file without one, with the memory rows of the gate: the time of the build,
/// <c>VmHWM</c> before the build, at its peak and after it, the resident set and the managed heap that the tree retains once the source is released (the tree of a string shares the string, so its source cannot be released: the string stays in its row, as in the 12.00 B/char of the
/// ADR; the packed text is disposed and the tree keeps its own share).
/// </summary>
internal static class InMemoryCommands
{
    internal static void Run(string[] args)
    {
        string? input = null;
        string form = "";
        long generate = 0;
        for (int i = 0; i < args.Length; i += 2)
        {
            string value = i + 1 < args.Length ? args[i + 1] : throw new ArgumentException($"option {args[i]} needs a value");
            switch (args[i])
            {
                case "--input": input = value; break;
                case "--text": form = value is "string" or "packed" ? value : throw new ArgumentException("--text is string or packed"); break;
                case "--generate": generate = long.Parse(value, System.Globalization.CultureInfo.InvariantCulture); break;
                default: throw new ArgumentException($"unknown option '{args[i]}'");
            }
        }
        if ((input is null && generate == 0) || form.Length == 0) throw new ArgumentException("--input (or --generate <n> with --text packed) and --text are required");
        if (generate > 0 && form != "packed") throw new ArgumentException("--generate makes a packed text: a string cannot hold a text that long");

        long baseline = Process.StatusBytes("VmRSS");
        Emit.Row("inmem", "rss_baseline", baseline, "bytes", "VmRSS of the process before anything is loaded (the runtime)");
        string? text = null;
        PackedDnaText? packed = null;
        long n;
        if (form == "string")
        {
            text = Pipeline.LoadText(input!);
            n = text.Length;
        }
        else if (generate > 0)
        {
            // pseudo-random DNA (SplitMix-style hash of the position), made chunk by chunk: no string exists
            packed = PackedDnaText.Create(generate, (span, start) =>
            {
                for (int i = 0; i < span.Length; i++)
                {
                    ulong z = (ulong)(start + i) + 0x9E3779B97F4A7C15UL;
                    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
                    z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
                    span[i] = "ACGT"[(int)((z ^ (z >> 31)) & 3)];
                }
            });
            n = packed.Length;
        }
        else
        {
            packed = Pipeline.LoadPacked(input!);
            n = packed.Length;
        }
        long hwmLoad = Process.StatusBytes("VmHWM");
        Emit.Row("inmem", "input_chars", n, "chars");
        Emit.Row("inmem", "hwm_after_load", hwmLoad, "bytes", form == "string" ? "the string: 2 B/char" : "the packed text: no string was made");

        long allocated0 = GC.GetTotalAllocatedBytes(precise: true);
        long start = Stopwatch.GetTimestamp();
        EsaSuffixTree tree = form == "string" ? EsaSuffixTreeFactory.CreateEsa(text!) : EsaSuffixTreeFactory.CreateEsa(packed!);
        double seconds = (Stopwatch.GetTimestamp() - start) / (double)Stopwatch.Frequency;
        long allocated = GC.GetTotalAllocatedBytes(precise: true) - allocated0;
        long hwmBuild = Process.StatusBytes("VmHWM");
        Emit.Row("inmem", "build_s", seconds, "s", "EsaSuffixTreeFactory.CreateEsa: prepare (string) or nothing (packed) + SA-IS + LCP + child table + statistics, cold JIT");
        Emit.Row("inmem", "hwm_after_build", hwmBuild, "bytes", "VmHWM of the process after the build");
        Emit.Row("inmem", "hwm_build_bytes_per_char", (hwmBuild - baseline) / (double)n, "bytes/char", "(VmHWM - runtime baseline) / n: the peak of the build, source included");
        Emit.Row("inmem", "hwm_build_bytes_per_char_with_runtime", hwmBuild / (double)n, "bytes/char", "VmHWM / n: the figure of the S1 gate (24 B/char), runtime included");
        Emit.Row("inmem", "gc_allocated_bytes_per_char", allocated / (double)n, "bytes/char", "managed allocation during the build");
        Emit.Row("inmem", "leaf_count", tree.LeafCount, "count");

        packed?.Dispose(); // the tree keeps its own share of the packed memory
        for (int i = 0; i < 3; i++)
        {
            GC.Collect(2, GCCollectionMode.Forced, blocking: true, compacting: true);
            GC.WaitForPendingFinalizers();
        }
        long managed = GC.GetTotalMemory(forceFullCollection: true);
        long rssAfter = Process.StatusBytes("VmRSS");
        long nativeBytes = form == "packed" ? PackedTextBytes(tree) : 0;
        Emit.Row("inmem", "managed_retained", managed, "bytes", "GC.GetTotalMemory after full collections, the tree alive" + (form == "string" ? " (the string is part of it: the tree shares it)" : ""));
        Emit.Row("inmem", "managed_retained_bytes_per_char", managed / (double)n, "bytes/char", form == "string" ? "SA 4 + LCP 1 + CHILD 4 + the string 2 + PreparedText 1 = 12" : "SA 4 + LCP 1 + CHILD 4 = 9, the packed text is outside the heap");
        Emit.Row("inmem", "native_text_bytes", nativeBytes, "bytes", "the packed payload that the tree holds (0 for a string)");
        Emit.Row("inmem", "retained_bytes_per_char", (managed + nativeBytes) / (double)n, "bytes/char", "managed + native: the gate says 9.25 for a packed text, 12.00 for a string");
        Emit.Row("inmem", "rss_after_release", rssAfter, "bytes", "VmRSS with the source released and the tree alive");
        Emit.Row("inmem", "rss_retained_bytes_per_char", (rssAfter - baseline) / (double)n, "bytes/char", "(VmRSS - runtime baseline) / n");
        Emit.Row("inmem", "count_check", tree.CountOccurrences("ACGT"), "count", "keeps the tree alive and answers a query");
        GC.KeepAlive(text);
        tree.Dispose();
    }

    private static long PackedTextBytes(EsaSuffixTree tree)
    {
        EsaText text = tree.Index.TextView;
        return text.IsPacked ? PackedTextFormat.TotalBytes(text.Length, text.Reader.Bits) : 0;
    }
}
