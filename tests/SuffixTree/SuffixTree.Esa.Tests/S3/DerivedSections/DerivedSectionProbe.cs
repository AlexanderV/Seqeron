// The code of the measurements of work package S3.8 that needs no test framework: it is compiled into the test project (the [Explicit] tests of DerivedCostTests call it) and into the plain probe analysis/s3/s38/probe (the figures of rows R3, R4, R6 and R18 are read in a
// process that is not a test host). It reuses the input maker, the cell and the peak sampler of the probe of S3.6.
using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>The measurements of rows R3, R4, R6 and R18 of S3.8 in one process.</summary>
internal static class DerivedProbes
{
    private static double Seconds(Action action)
    {
        long t0 = Stopwatch.GetTimestamp();
        action();
        return Stopwatch.GetElapsedTime(t0).TotalSeconds;
    }

    /// <summary>Row R3: the time of each writer on a container built without the sections, per symbol (DOCARRAY first, as the row says, then DOCCOUNT and DOCBITS, reported).</summary>
    internal static (double DocArrayNsPerSymbol, double DocCountNsPerSymbol, double DocBitsNsPerSymbol) BuildCost(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "build38");
        _ = cell.Build("b", '#');
        (string target, _) = cell.Paths("b");
        long text = new FileInfo(target).Length;
        log(string.Create(CultureInfo.InvariantCulture, $"S38-BUILD-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes} container_bytes={text}"));
        double a = 0, c = 0, b = 0;
        long arrayBytes = 0, countBytes = 0, bitsBytes = 0;
        a = Seconds(() => arrayBytes = EsaDerivedSections.AddDocArraySection(target, fsync: false)) / n * 1e9;
        c = Seconds(() => countBytes = EsaDerivedSections.AddDocCountSection(target, fsync: false)) / n * 1e9;
        b = Seconds(() => bitsBytes = EsaDerivedSections.AddDocBitsSection(target, fsync: false)) / n * 1e9;
        log(string.Create(CultureInfo.InvariantCulture, $"S38-BUILD n={n} r={records} docarray_ns_per_symbol={a:F1} docarray_bytes={arrayBytes} doccount_ns_per_symbol={c:F1} doccount_bytes={countBytes} docbits_ns_per_symbol={b:F2} docbits_bytes={bitsBytes}"));
        return (a, c, b);
    }

    /// <summary>Patterns cut from the text whose interval has between half and twice <paramref name="wanted"/> occurrences, up to 20 (the maker of the probe of S3.7).</summary>
    private static List<string> PatternsOf(EsaSuffixTree tree, CollectionIndex index, long n, long wanted, SplitMix64 rng)
    {
        var found = new List<string>();
        long length = Math.Max(1, (long)Math.Round(Math.Log(n / (double)wanted, 4)));
        for (int tries = 0; tries < 20_000 && found.Count < 20; tries++)
        {
            int m = (int)Math.Max(1, length + rng.NextInt(3) - 1);
            long at = (long)(rng.Next() % (ulong)(n - m));
            var buffer = new char[m];
            ((ISuffixIndex)tree).Text.CopyTo(at, buffer);
            if (Array.IndexOf(buffer, '#') >= 0) continue;
            long count = index.LongCount(buffer, StrandMode.Forward, StrandAlphabet.Dna);
            if (count >= wanted / 2 && count <= wanted * 2) found.Add(new string(buffer));
        }

        return found;
    }

    /// <summary>Row R4 (a): <c>ListDocuments</c> per occurrence through the section <c>DOCARRAY</c> against the same call on the same collection without it (A and B alternating, 2 warm-ups, 5 timed rounds), per size of interval; the third figure is the call with the descent taken out.</summary>
    internal static List<(long Target, double Ns, double ScanNs)> Listing(long n, long records, Action<string> log)
    {
        var cells = new List<(long, double, double)>();
        using var cell = new CollectionCell(n, records, "list38");
        _ = cell.Build("l", '#');
        (string plain, _) = cell.Paths("l");
        string withArray = plain + ".array";
        File.Copy(plain, withArray);
        _ = EsaDerivedSections.AddDocArraySection(withArray, fsync: false);
        using EsaSuffixTree a = SuffixIndexFactory.OpenIndex(withArray, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        using EsaSuffixTree b = SuffixIndexFactory.OpenIndex(plain, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex with = CollectionIndex.Open(a), without = CollectionIndex.Open(b);
        log(string.Create(CultureInfo.InvariantCulture, $"S38-LIST-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes} sections_with={with.Sections} sections_without={without.Sections}"));
        var rng = new SplitMix64(0x5338_3001UL + (ulong)records);
        var listed = new long[records + 1];
        foreach (long wanted in new long[] { 10, 1_000, 100_000, 10_000_000 })
        {
            if (wanted > n / 6)
            {
                log($"S38-LIST n={n} r={records} target={wanted} skipped=the text is too short");
                continue;
            }

            List<string> patterns = PatternsOf(a, with, n, wanted, rng);
            if (patterns.Count == 0)
            {
                log($"S38-LIST n={n} r={records} target={wanted} skipped=no pattern of that size");
                continue;
            }

            long occurrences = patterns.Sum(p => with.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna));
            long sink = 0;
            var viaArray = new List<double>();
            var viaSlice = new List<double>();
            var descent = new List<double>();
            for (int round = 0; round < 7; round++)
            {
                long t0 = Stopwatch.GetTimestamp();
                foreach (string p in patterns) sink += with.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
                double arrayNs = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
                t0 = Stopwatch.GetTimestamp();
                foreach (string p in patterns) sink += without.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
                double sliceNs = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
                t0 = Stopwatch.GetTimestamp();
                foreach (string p in patterns) sink += with.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna);
                double descentNs = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
                if (round < 2) continue;
                viaArray.Add(arrayNs / occurrences);
                viaSlice.Add(sliceNs / occurrences);
                descent.Add(Math.Max(0, arrayNs - descentNs) / occurrences);
            }

            int wrong = 0;
            var shared = new long[records + 1];
            foreach (string p in patterns)
            {
                int g1 = with.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
                int g2 = without.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, shared);
                if (g1 != g2 || !listed.AsSpan(0, g1).SequenceEqual(shared.AsSpan(0, g2)) || with.CountDocuments(p, StrandMode.Forward, StrandAlphabet.Dna) != g1) wrong++;
            }

            viaArray.Sort();
            viaSlice.Sort();
            descent.Sort();
            double median = viaArray[viaArray.Count / 2], scan = descent[descent.Count / 2];
            log(string.Create(CultureInfo.InvariantCulture, $"S38-LIST n={n} r={records} target={wanted} patterns={patterns.Count} occurrences={occurrences} median_ns_per_occurrence={median:F1} min_ns={viaArray[0]:F1} max_ns={viaArray[^1]:F1} slice_form_median_ns={viaSlice[viaSlice.Count / 2]:F1} without_descent_median_ns={scan:F1} wrong={wrong} sink={sink}"));
            cells.Add((wanted, median, scan));
        }

        File.Delete(withArray);
        return cells;
    }

    /// <summary>Row R4 (b): <c>DocumentOf(position)</c> through <c>DOCBITS</c> against the binary search of the same map without it, alternating in one process, and a null (the first twice).</summary>
    internal static (double BitsNs, double SearchNs, double NullRatio) DocumentOfCost(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "docof38");
        _ = cell.Build("d", '#');
        (string plain, _) = cell.Paths("d");
        string withBits = plain + ".bits";
        File.Copy(plain, withBits);
        _ = EsaDerivedSections.AddDocBitsSection(withBits, fsync: false);
        using EsaSuffixTree a = SuffixIndexFactory.OpenIndex(withBits, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        using EsaSuffixTree b = SuffixIndexFactory.OpenIndex(plain, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        DocumentMap bits = DocumentMap.Of(a)!, search = DocumentMap.Of(b)!;
        long total = bits.TextLength;
        const int Calls = 1_000_000;
        var positions = new long[Calls];
        var rng = new SplitMix64(0x5338_0002UL);
        for (int i = 0; i < Calls; i++) positions[i] = (long)(rng.Next() % (ulong)total);
        long sink = 0;
        var viaBits = new List<double>();
        var viaSearch = new List<double>();
        var nulls = new List<double>();
        var withOffset = new List<double>();
        for (int round = 0; round < 9; round++)
        {
            long t0 = Stopwatch.GetTimestamp();
            for (int i = 0; i < Calls; i++) sink += bits.DocumentOf(positions[i]);
            double x = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
            t0 = Stopwatch.GetTimestamp();
            for (int i = 0; i < Calls; i++) sink += search.DocumentOf(positions[i]);
            double y = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
            t0 = Stopwatch.GetTimestamp();
            for (int i = 0; i < Calls; i++) sink += bits.DocumentOf(positions[i]);
            double z = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
            t0 = Stopwatch.GetTimestamp();
            for (int i = 0; i < Calls; i++) sink += bits.DocumentOf(positions[i], out long offset) + offset;
            double w = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
            if (round < 2) continue;
            viaBits.Add(x);
            viaSearch.Add(y);
            nulls.Add(z / x);
            withOffset.Add(w);
        }

        int wrong = 0;
        for (int i = 0; i < 100_000; i++)
        {
            long d1 = bits.DocumentOf(positions[i], out long o1), d2 = search.DocumentOf(positions[i], out long o2);
            if (d1 != d2 || o1 != o2) wrong++;
        }

        viaBits.Sort();
        viaSearch.Sort();
        nulls.Sort();
        withOffset.Sort();
        double bitsNs = viaBits[viaBits.Count / 2], searchNs = viaSearch[viaSearch.Count / 2], nullRatio = nulls[nulls.Count / 2];
        log(string.Create(CultureInfo.InvariantCulture, $"S38-DOCOF n={total} r={records} bits_median_ns={bitsNs:F1} bits_min_ns={viaBits[0]:F1} bits_max_ns={viaBits[^1]:F1} search_median_ns={searchNs:F1} null_ratio={nullRatio:F3} bits_with_offset_median_ns={withOffset[withOffset.Count / 2]:F1} wrong={wrong} sink={sink}"));
        File.Delete(withBits);
        return (bitsNs, searchNs, nullRatio);
    }

    /// <summary>Row R4 (c): the time of a stored count read, each of 200 patterns once (cold: a fresh process on pages that the script dropped from the page cache) and again (warm).</summary>
    internal static (double ColdNs, double WarmNs) StoredCountCost(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "count38");
        _ = cell.Build("c", '#');
        (string target, _) = cell.Paths("c");
        _ = EsaDerivedSections.AddDocCountSection(target, fsync: false);
        string[] patterns;
        using (EsaSuffixTree prep = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header }))
        {
            CollectionIndex index = CollectionIndex.Open(prep);
            var rng = new SplitMix64(0x5338_0003UL);
            var found = new List<string>();
            foreach (long wanted in new long[] { 10, 1_000, 100_000 })
            {
                if (wanted <= n / 6) found.AddRange(PatternsOf(prep, index, n, wanted, rng).Take(70));
            }

            patterns = [.. found.Take(200)];
        }

        if (Environment.GetEnvironmentVariable("S38_DROP_CACHE_FILE") is { Length: > 0 } flag) File.WriteAllText(flag, target); // the script drops the page cache of the container when it sees this file, then removes it
        for (int wait = 0; wait < 600 && Environment.GetEnvironmentVariable("S38_DROP_CACHE_FILE") is { Length: > 0 } f && File.Exists(f); wait++) Thread.Sleep(100);
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex cold = CollectionIndex.Open(tree);
        var coldNs = new double[patterns.Length];
        long sink = 0;
        for (int i = 0; i < patterns.Length; i++)
        {
            long t0 = Stopwatch.GetTimestamp();
            sink += cold.CountDocuments(patterns[i], StrandMode.Forward, StrandAlphabet.Dna);
            coldNs[i] = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
        }

        var warmNs = new double[patterns.Length];
        for (int i = 0; i < patterns.Length; i++)
        {
            long t0 = Stopwatch.GetTimestamp();
            sink += cold.CountDocuments(patterns[i], StrandMode.Forward, StrandAlphabet.Dna);
            warmNs[i] = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
        }

        Array.Sort(coldNs);
        Array.Sort(warmNs);
        double coldMedian = coldNs[coldNs.Length / 2], warmMedian = warmNs[warmNs.Length / 2];
        log(string.Create(CultureInfo.InvariantCulture, $"S38-COUNT n={n} r={records} patterns={patterns.Length} cold_median_ns={coldMedian:F0} cold_min_ns={coldNs[0]:F0} cold_max_ns={coldNs[^1]:F0} warm_median_ns={warmMedian:F0} sink={sink}"));
        return (coldMedian, warmMedian);
    }

    /// <summary>Row R6 (b): the peak of RssAnon of each build and of each read above the RssAnon before it, by the peak sampler (one open handle, one buffer, every 10 ms: it allocates nothing).</summary>
    internal static List<(string What, double AboveMb)> Memory(long n, long records, Action<string> log)
    {
        var results = new List<(string, double)>();
        using var cell = new CollectionCell(n, records, "mem38");
        _ = cell.Build("m", '#');
        (string target, _) = cell.Paths("m");
        using var sampler = new CollectionPeakSampler();
        foreach ((string name, Func<long> build) in new (string, Func<long>)[]
        {
            ("DOCBITS build", () => EsaDerivedSections.AddDocBitsSection(target, fsync: false)),
            ("DOCARRAY build", () => EsaDerivedSections.AddDocArraySection(target, fsync: false)),
            ("DOCCOUNT build", () => EsaDerivedSections.AddDocCountSection(target, fsync: false)),
        })
        {
            GC.Collect();
            double before = sampler.ReadKb() * 1024.0 / 1e6;
            sampler.Start();
            long t0 = Stopwatch.GetTimestamp();
            long bytes = build();
            double seconds = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            (double peak, long samples) = sampler.Stop();
            results.Add((name, peak - before));
            log(string.Create(CultureInfo.InvariantCulture, $"S38-MEM n={n} r={records} what=\"{name}\" seconds={seconds:F2} bytes={bytes} before_mb={before:F1} peak_mb={peak:F1} peak_above_mb={peak - before:F1} samples={samples}"));
        }

        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex index = CollectionIndex.Open(tree);
        DocumentMap map = index.Documents;
        var rng = new SplitMix64(0x5338_0004UL);
        var listed = new long[records + 1];
        List<string> patterns = [];
        foreach (long wanted in new long[] { 10, 1_000, 100_000 })
        {
            if (wanted <= n / 6) patterns.AddRange(PatternsOf(tree, index, n, wanted, rng).Take(10));
        }

        GC.Collect();
        double open = sampler.ReadKb() * 1024.0 / 1e6;
        sampler.Start();
        long sink = 0;
        foreach (string p in patterns)
        {
            sink += index.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
            sink += index.CountDocuments(p, StrandMode.Both, StrandAlphabet.Dna);
        }

        long total = map.TextLength;
        for (int i = 0; i < 1_000_000; i++) sink += map.DocumentOf((long)(rng.Next() % (ulong)total));
        (double readPeak, long readSamples) = sampler.Stop();
        results.Add(("reads (ListDocuments, CountDocuments, DocumentOf)", readPeak - open));
        log(string.Create(CultureInfo.InvariantCulture, $"S38-MEM n={n} r={records} what=\"reads\" open_mb={open:F1} peak_mb={readPeak:F1} peak_above_mb={readPeak - open:F1} samples={readSamples} sections={index.Sections} sink={sink}"));
        return results;
    }
}
