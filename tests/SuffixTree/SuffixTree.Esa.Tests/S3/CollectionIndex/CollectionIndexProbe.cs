// The code of the measurements of work package S3.7 that needs no test framework: it is compiled into the test project (the [Explicit] tests of CollectionCostTests and CollectionMemoryTests call it) and into the plain console program
// analysis/s3/s37/probe (the figures of rows R3, R4 and R18 are read in a process that is not a test host). It reuses the input maker, the cell and the peak sampler of the probe of S3.6.
using System.Diagnostics;
using System.Globalization;
using ProductMatch = SuffixTree.Esa.StrandMatch;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>Row R3: the time of <c>ListDocuments</c> per occurrence over intervals of about 10, 10^3, 10^5 and 10^7 occurrences (2 warm-ups, 5 timed rounds), the answers checked once against a listing by <c>DocumentOf</c> and a hash set, and the stored count of the same pattern against the number listed.</summary>
internal static class ListingProbe
{
    internal static List<(long Target, double Ns)> Run(long n, long records, Action<string> log)
    {
        var cells = new List<(long, double)>();
        using var cell = new CollectionCell(n, records, "list37");
        _ = cell.Build("l", '#');
        (string target, _) = cell.Paths("l");
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex index = CollectionIndex.Open(tree);
        DocumentMap map = index.Documents;
        log(string.Create(CultureInfo.InvariantCulture, $"S37-LIST-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes}"));
        var rng = new SplitMix64(0x5337_3001UL + (ulong)records);
        var listed = new long[records + 1];
        foreach (long wanted in new long[] { 10, 1_000, 100_000, 10_000_000 })
        {
            if (wanted > n / 6)
            {
                log($"S37-LIST n={n} r={records} target={wanted} skipped=the text is too short");
                continue;
            }

            List<string> patterns = PatternsOf(tree, index, n, wanted, rng);
            if (patterns.Count == 0)
            {
                log($"S37-LIST n={n} r={records} target={wanted} skipped=no pattern of that size");
                continue;
            }

            long occurrences = patterns.Sum(p => index.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna));
            long sink = 0;
            var rounds = new List<double>();
            var scanRounds = new List<double>();
            for (int round = 0; round < 7; round++)
            {
                long t0 = Stopwatch.GetTimestamp();
                foreach (string p in patterns) sink += index.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
                double list = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
                t0 = Stopwatch.GetTimestamp();
                foreach (string p in patterns) sink += index.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna);
                double descent = Stopwatch.GetElapsedTime(t0).TotalNanoseconds;
                if (round < 2) continue;
                rounds.Add(list / occurrences);
                scanRounds.Add(Math.Max(0, list - descent) / occurrences);
            }

            int wrong = 0;
            foreach (string p in patterns.Take(3))
            {
                int got = index.ListDocuments(p, StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
                var expected = new HashSet<long>();
                var positions = new long[Math.Min(index.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna), 2_000_000)];
                int count = tree.Locate(p, 0, positions);
                for (int i = 0; i < count; i++) expected.Add(map.DocumentOf(positions[i]));
                if (positions.Length >= index.LongCount(p, StrandMode.Forward, StrandAlphabet.Dna) && (expected.Count != got || !listed.Take(got).ToHashSet().SetEquals(expected))) wrong++;
            }

            rounds.Sort();
            scanRounds.Sort();
            double median = rounds[rounds.Count / 2];
            log(string.Create(CultureInfo.InvariantCulture, $"S37-LIST n={n} r={records} target={wanted} patterns={patterns.Count} occurrences={occurrences} median_ns_per_occurrence={median:F1} min_ns={rounds[0]:F1} max_ns={rounds[^1]:F1} scan_only_median_ns={scanRounds[scanRounds.Count / 2]:F1} rounds=5 wrong={wrong} sink={sink}"));
            cells.Add((wanted, median));
        }

        return cells;
    }

    /// <summary>Patterns cut from the text of the first document-letters whose interval has about <paramref name="wanted"/> occurrences (between half and twice), up to 20.</summary>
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
}

/// <summary>Rows R4 (a) and (b): the time of the colour-counting pass per symbol, and the peak of RssAnon above the RssAnon after the open (the sampler of S3.6 that allocates nothing), in a plain process.</summary>
internal static class CountingProbe
{
    internal static (double NsPerSymbol, double PeakAboveOpenMb) Run(long n, long records, Action<string> log, bool alsoKCommon)
    {
        using var cell = new CollectionCell(n, records, "count37");
        _ = cell.Build("c", '#');
        (string target, _) = cell.Paths("c");
        using var sampler = new CollectionPeakSampler();
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex index = CollectionIndex.Open(tree);
        GC.Collect();
        double afterOpen = sampler.ReadKb() * 1024.0 / 1e6;
        log(string.Create(CultureInfo.InvariantCulture, $"S37-COUNT-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes} after_open_rssanon_mb={afterOpen:F1} counting_bytes={CollectionIndex.CountingBytes(n, records)} max_r_at_n={CollectionIndex.MaxCountingDocuments(n)}"));
        sampler.Start();
        long t0 = Stopwatch.GetTimestamp();
        index.PrepareCounting();
        double seconds = Stopwatch.GetElapsedTime(t0).TotalSeconds;
        (double peak, long samples) = sampler.Stop();
        double above = peak - afterOpen;
        log(string.Create(CultureInfo.InvariantCulture, $"S37-COUNT n={n} r={records} pass_seconds={seconds:F2} ns_per_symbol={seconds / n * 1e9:F1} peak_rssanon_mb={peak:F1} peak_above_open_mb={above:F1} samples={samples}"));
        var rng = new SplitMix64(0x5337_3002UL);
        long sink = 0;
        long q0 = Stopwatch.GetTimestamp();
        for (int i = 0; i < 100_000; i++)
        {
            long at = (long)(rng.Next() % (ulong)(n - 8));
            var buffer = new char[6];
            ((ISuffixIndex)tree).Text.CopyTo(at, buffer);
            if (Array.IndexOf(buffer, '#') >= 0) continue;
            sink += index.CountDocuments(buffer, StrandMode.Forward, StrandAlphabet.Dna);
        }

        log(string.Create(CultureInfo.InvariantCulture, $"S37-COUNT-READ n={n} r={records} reads=100000 ns_per_read={Stopwatch.GetElapsedTime(q0).TotalNanoseconds / 100_000:F0} sink={sink}"));
        if (alsoKCommon)
        {
            GC.Collect();
            sampler.Start();
            long k0 = Stopwatch.GetTimestamp();
            KCommonSubstrings k = CollectionIndex.Open(tree).KCommon();
            double ks = Stopwatch.GetElapsedTime(k0).TotalSeconds;
            (double kpeak, _) = sampler.Stop();
            log(string.Create(CultureInfo.InvariantCulture, $"S37-KCOMMON n={n} r={records} seconds={ks:F2} ns_per_symbol={ks / n * 1e9:F1} peak_rssanon_mb={kpeak:F1} peak_above_open_mb={kpeak - afterOpen:F1} l_1={k.Length(1)} l_r={k.Length(records)}"));
        }

        return (seconds / n * 1e9, above);
    }

    /// <summary>Row R4 (d): the k-common pass alone in a fresh process (no counting pass before it: an instance keeps its counts, which the figure must not include): the time per symbol and the peak of RssAnon above the RssAnon after the open.</summary>
    internal static (double NsPerSymbol, double PeakAboveOpenMb) RunKCommon(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "count37");
        _ = cell.Build("c", '#');
        (string target, _) = cell.Paths("c");
        using var sampler = new CollectionPeakSampler();
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex index = CollectionIndex.Open(tree);
        GC.Collect();
        double afterOpen = sampler.ReadKb() * 1024.0 / 1e6;
        sampler.Start();
        long k0 = Stopwatch.GetTimestamp();
        KCommonSubstrings k = index.KCommon();
        double seconds = Stopwatch.GetElapsedTime(k0).TotalSeconds;
        (double peak, long samples) = sampler.Stop();
        log(string.Create(CultureInfo.InvariantCulture, $"S37-KCOMMON n={n} r={records} seconds={seconds:F2} ns_per_symbol={seconds / n * 1e9:F1} peak_rssanon_mb={peak:F1} peak_above_open_mb={peak - afterOpen:F1} samples={samples} l_1={k.Length(1)} l_r={k.Length(records)}"));
        return (seconds / n * 1e9, peak - afterOpen);
    }
}

/// <summary>Row R18: the walks per document keep the cost of the walks: the MEM walk through <see cref="CollectionIndex"/> against the same walk of the strand layer (A the member, B the collection, A' the null: alternating, 2 warm-ups and 5 timed rounds), and the bytes allocated per call of each.</summary>
internal static class WalkCostProbe
{
    private struct StrandCount : IStrandMatchSink
    {
        internal long Matches;

        public void Add(in ProductMatch match) => Matches += match.Length;
    }

    private struct CollectionCount : ICollectionMatchSink
    {
        internal long Matches;

        public void Add(in CollectionMatch match) => Matches += match.Length + match.Document;
    }

    internal static double Run(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "walk37");
        _ = cell.Build("w", '#');
        (string target, _) = cell.Paths("w");
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        CollectionIndex index = CollectionIndex.Open(tree);
        var rng = new SplitMix64(0x5337_3003UL);
        const int QueryLength = 100_000;
        var query = new char[QueryLength];
        ((ISuffixIndex)tree).Text.CopyTo((long)(rng.Next() % (ulong)(n - QueryLength - 1)), query);
        for (int i = 0; i < query.Length; i++)
        {
            if (query[i] == '#') query[i] = 'A';
            else if (rng.NextInt(100) == 0) query[i] = "ACGT"[rng.NextInt(4)];
        }

        const int MinLength = 19;
        var a = new List<double>();
        var b = new List<double>();
        var nul = new List<double>();
        long sinkA = 0, sinkB = 0;
        for (int round = 0; round < 7; round++)
        {
            long t0 = Stopwatch.GetTimestamp();
            var sa = new StrandCount();
            tree.FindMaximalExactMatches(query, MinLength, StrandMode.Both, StrandAlphabet.Dna, ref sa);
            double ta = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            t0 = Stopwatch.GetTimestamp();
            var sb = new CollectionCount();
            index.FindMaximalExactMatches(query, MinLength, StrandMode.Both, StrandAlphabet.Dna, ref sb);
            double tb = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            t0 = Stopwatch.GetTimestamp();
            var sn = new StrandCount();
            tree.FindMaximalExactMatches(query, MinLength, StrandMode.Both, StrandAlphabet.Dna, ref sn);
            double tn = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            sinkA += sa.Matches + sn.Matches;
            sinkB += sb.Matches;
            if (round < 2) continue;
            a.Add(ta);
            b.Add(tb);
            nul.Add(tn);
        }

        a.Sort();
        b.Sort();
        nul.Sort();
        double ratio = b[b.Count / 2] / a[a.Count / 2];
        log(string.Create(CultureInfo.InvariantCulture, $"S37-WALK n={n} r={records} query={QueryLength} min={MinLength} member_s={a[a.Count / 2]:F4} collection_s={b[b.Count / 2]:F4} null_s={nul[nul.Count / 2]:F4} ratio={ratio:F3} null_ratio={nul[nul.Count / 2] / a[a.Count / 2]:F3} sinks={sinkA}/{sinkB}"));
        return ratio;
    }
}
