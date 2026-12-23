// ASSEMBLY-DBG-001 R10b/R11-WP13 (F920-F929) - SPAdes paired stages: the PairInfoCount stage (insert size estimation + raw paired index), several paired-end libraries of the gap closer,
// the per-k configuration of the spades.py driver, BayesHammer + paired library forwarding.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R11-WP13 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (projects/spades/{pair_info_count.cpp,gap_closer.cpp,pipeline.cpp}, common/paired_info/{is_counter.hpp,insert_size_refiner.hpp,
//         pair_info_filler.hpp,paired_info_buffer.hpp,concurrent_pair_info_buffer.hpp}, common/assembly_graph/core/basic_graph_stats.hpp, common/modules/alignment/sequence_mapper.hpp,
//         configs/debruijn/{config.info,distance_estimation.info}) and spades_pipeline/{stages/spades_iteration_stage.py,options_storage.py} of the installed spades 3.15.5, read as text.
// Oracles: tools/review/oracles/B10/spades_pairinfo_oracle.py (independent transcription of PairInfoCount over the spades_oracle.py graph, spades_r11_pairinfo_oracle.jsonl) and
//          tools/review/oracles/B10/spades_paired_real.py (the real spades 3.15.5 binary, `--only-assembler`: before_rr.fasta, final.lib_data, spades.log counters; spades_r11_real_oracle.jsonl).

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR11_Tests
{
    internal static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    internal static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>
    /// The reads of a row from genome + specs. Oracle rows: <c>specs</c> = [[start, strand, [[offset, base], ...]], ...]; real-binary rows: <c>reads</c> = start * 2 + strand and sparse <c>edits</c>
    /// (<c>spades_paired_real.py materialize</c>): genome[start, start + rl) with substitutions, reverse-complemented for strand 1.
    /// </summary>
    internal static List<string> Reads(JsonElement row)
    {
        string genome = row.GetProperty("genome").GetString()!;
        int rl = row.GetProperty("readLength").GetInt32();
        var reads = new List<string>();
        string Make(int start, int strand, JsonElement? edits)
        {
            var seg = genome.Substring(start, rl).ToCharArray();
            if (edits is { } list)
                foreach (var edit in list.EnumerateArray())
                    seg[edit[0].GetInt32()] = edit[1].GetString()![0];
            string read = new(seg);
            return strand == 1 ? Rc(read) : read;
        }

        if (row.TryGetProperty("specs", out var specs))
        {
            foreach (var spec in specs.EnumerateArray())
                reads.Add(Make(spec[0].GetInt32(), spec[1].GetInt32(), spec[2]));
            return reads;
        }

        var editMap = row.GetProperty("edits");
        int i = 0;
        foreach (var code in row.GetProperty("reads").EnumerateArray())
        {
            int c = code.GetInt32();
            reads.Add(Make(c >> 1, c & 1, editMap.TryGetProperty(i.ToString(), out var e) ? e : null));
            i++;
        }

        return reads;
    }

    private static SpadesLibraryOrientation Orientation(string o) => o switch
    {
        "fr" => SpadesLibraryOrientation.ForwardReverse,
        "rf" => SpadesLibraryOrientation.ReverseForward,
        "ff" => SpadesLibraryOrientation.ForwardForward,
        _ => SpadesLibraryOrientation.ReverseReverse,
    };

    /// <summary>Libraries of an oracle row (explicit <c>pairs</c>) or of a real-binary row (<c>idx</c> = pair numbers, reads 2j and 2j + 1).</summary>
    internal static List<SpadesPairedLibrary> Libraries(JsonElement row)
    {
        var libs = new List<SpadesPairedLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            string orientation = l.TryGetProperty("orient", out var o) ? o.GetString()! : l.GetProperty("orientation").GetString()!;
            List<(int, int)> pairs;
            if (l.TryGetProperty("idx", out var idx))
            {
                var numbers = idx.EnumerateArray().Select(j => j.GetInt32()).ToList();
                if (numbers.Count == 2) numbers = Enumerable.Range(numbers[0], numbers[1] - numbers[0]).ToList();      // [a, b) pair range
                pairs = numbers.Select(j => (2 * j, 2 * j + 1)).ToList();
            }
            else
            {
                pairs = l.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList();
            }

            libs.Add(new SpadesPairedLibrary(l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(), Orientation(orientation), pairs));
        }

        return libs;
    }

    internal static int[] Ks(JsonElement row) => row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToArray();

    private static string Canonical(string s) => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s);

    private static string[] CanonicalSorted(IEnumerable<string> contigs) => contigs.Select(Canonical).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    // ---- F920-F924: PairInfoCount against the independent transcription (20 rows, 28 libraries)
    [Test]
    public void PairInfo_OracleRows_MatchTranscription()
    {
        int rows = 0, libraries = 0, points = 0, multiK = 0, orientations = 0;
        foreach (var row in ResourceRows("spades_r11_pairinfo_oracle.jsonl"))
        {
            var reads = Reads(row);
            var libs = Libraries(row);
            var got = AssembleDeBruijnSpadesPairInfo(reads, Ks(row), libs, null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });
            Assert.That(got.Assembly.Contigs.ToArray(), Is.EqualTo(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToArray()), $"row {rows} contigs");
            Assert.That(got.MinEdgeLengthForEstimation, Is.EqualTo(row.GetProperty("minEdge").GetInt32()), $"row {rows} edge length bound");
            var edgeIndex = row.GetProperty("edges").EnumerateArray().Select((x, i) => (x.GetString()!, i)).ToDictionary(t => t.Item1, t => t.i);
            Assert.That(got.Edges.Select(e => e.Sequence).OrderBy(s => s, StringComparer.Ordinal).ToArray(), Is.EqualTo(edgeIndex.Keys.OrderBy(s => s, StringComparer.Ordinal).ToArray()), $"row {rows} edges");
            var expected = row.GetProperty("expected").EnumerateArray().ToList();
            Assert.That(got.Libraries, Has.Count.EqualTo(expected.Count));
            for (int li = 0; li < expected.Count; li++)
            {
                var e = expected[li];
                var lib = got.Libraries[li];
                string where = $"row {rows} library {li}";
                Assert.That(lib.TotalPairs, Is.EqualTo(e.GetProperty("total").GetInt64()), where + " total");
                Assert.That(lib.MappedPairs, Is.EqualTo(e.GetProperty("mapped").GetInt64()), where + " mapped");
                Assert.That(lib.NegativePairs, Is.EqualTo(e.GetProperty("negative").GetInt64()), where + " negative");
                Assert.That(lib.DistinctEdgePairs, Is.EqualTo(e.GetProperty("distinct").GetInt64()), where + " distinct edge pairs");
                Assert.That(lib.Usable, Is.EqualTo(e.GetProperty("usable").GetBoolean()), where + " usable");
                if (!lib.Usable) continue;
                var est = e.GetProperty("estimate");
                Assert.That(lib.Estimate!.Mean, Is.EqualTo(est.GetProperty("mean").GetDouble()).Within(1e-9), where + " mean");
                Assert.That(lib.Estimate.Deviation, Is.EqualTo(est.GetProperty("deviation").GetDouble()).Within(1e-9), where + " deviation");
                Assert.That(lib.Estimate.Median, Is.EqualTo(est.GetProperty("median").GetDouble()), where + " median");
                Assert.That(lib.Estimate.MedianAbsoluteDeviation, Is.EqualTo(est.GetProperty("mad").GetDouble()), where + " mad");
                Assert.That(lib.Estimate.LeftQuantile, Is.EqualTo(est.GetProperty("left").GetDouble()), where + " left quantile");
                Assert.That(lib.Estimate.RightQuantile, Is.EqualTo(est.GetProperty("right").GetDouble()), where + " right quantile");
                Assert.That(lib.Estimate.Distribution.OrderBy(kv => kv.Key).Select(kv => (kv.Key, kv.Value)).ToArray(),
                    Is.EqualTo(est.GetProperty("dist").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt64())).ToArray()), where + " distribution");
                var seqIndex = got.Edges.ToDictionary(x => x.Id, x => edgeIndex[x.Sequence]);
                var actual = lib.RawIndex.Select(p => (seqIndex[p.First], seqIndex[p.Second], p.Distance, p.Weight)).OrderBy(t => t).ToArray();
                var raw = e.GetProperty("raw").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32(), p[2].GetInt32(), p[3].GetDouble())).OrderBy(t => t).ToArray();
                Assert.That(actual, Is.EqualTo(raw), where + " raw paired index");
                points += raw.Length;
                libraries++;
            }

            if (Ks(row).Length > 1) multiK++;
            if (libs.Any(l => l.Orientation != SpadesLibraryOrientation.ForwardReverse)) orientations++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(20));
        Assert.That(libraries, Is.GreaterThanOrEqualTo(25));
        Assert.That(points, Is.GreaterThanOrEqualTo(3000));
        Assert.That(multiK, Is.GreaterThanOrEqualTo(4));
        Assert.That(orientations, Is.GreaterThanOrEqualTo(4));
    }

    // ---- F920-F922: the insert size block of final.lib_data and the spades.log counters of the real binary
    [Test]
    public void PairInfo_RealBinaryRows_MatchInsertSizeBlockAndLogCounters()
    {
        int checkedLibraries = 0;
        foreach (var row in ResourceRows("spades_r11_real_oracle.jsonl").Where(r => r.GetProperty("mode").GetString() == "ins"))
        {
            var libs = Libraries(row);
            var got = AssembleDeBruijnSpadesPairInfo(Reads(row), Ks(row), libs, null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });
            string id = $"real row {row.GetProperty("id").GetInt32()}";
            Assert.That(CanonicalSorted(got.Assembly.Contigs), Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), id + " before_rr");
            var log = row.GetProperty("log");
            Assert.That(got.MinEdgeLengthForEstimation, Is.EqualTo(log.GetProperty("min_edge_length").GetInt32()), id + " Min edge length for estimation");
            var data = row.GetProperty("libData").EnumerateArray().ToList();
            var aligned = log.GetProperty("aligned").EnumerateArray().ToList();
            var edgePairs = log.GetProperty("edge_pairs").EnumerateArray().Select(x => x.GetInt32()).ToList();
            Assert.That(got.Libraries, Has.Count.EqualTo(data.Count), id);
            for (int li = 0; li < data.Count; li++)
            {
                var lib = got.Libraries[li];
                var d = data[li];
                Assert.That(lib.Usable, Is.True, id);
                var est = lib.Estimate!;
                // final.lib_data prints 6 significant digits
                Assert.That(est.Mean, Is.EqualTo(d.GetProperty("mean").GetDouble()).Within(1e-3), $"{id} lib {li} insert size mean");
                Assert.That(est.Deviation, Is.EqualTo(d.GetProperty("deviation").GetDouble()).Within(1e-3), $"{id} lib {li} deviation");
                Assert.That(est.Median, Is.EqualTo(d.GetProperty("median").GetDouble()), $"{id} lib {li} median");
                Assert.That(est.MedianAbsoluteDeviation, Is.EqualTo(d.GetProperty("mad").GetDouble()), $"{id} lib {li} mad");
                Assert.That(est.LeftQuantile, Is.EqualTo(d.GetProperty("left_quantile").GetDouble()), $"{id} lib {li} left quantile");
                Assert.That(est.RightQuantile, Is.EqualTo(d.GetProperty("right_quantile").GetDouble()), $"{id} lib {li} right quantile");
                var dist = d.GetProperty("distribution").EnumerateObject().Select(p => (int.Parse(p.Name), p.Value.GetInt64())).OrderBy(t => t.Item1).ToArray();
                Assert.That(est.Distribution.OrderBy(kv => kv.Key).Select(kv => (kv.Key, kv.Value)).ToArray(), Is.EqualTo(dist), $"{id} lib {li} distribution");
                Assert.That(lib.MappedPairs, Is.EqualTo(aligned[li][0].GetInt64()), $"{id} lib {li} paired reads aligned to long edges");
                // "Edge pairs" is a HyperLogLog estimate in SPAdes (exact for the small cardinalities of these rows within a few percent)
                Assert.That(lib.DistinctEdgePairs, Is.EqualTo(edgePairs[li]).Within(Math.Max(1, edgePairs[li] / 10)), $"{id} lib {li} edge pairs");
                checkedLibraries++;
            }
        }

        Assert.That(checkedLibraries, Is.GreaterThanOrEqualTo(7));
    }

    // ---- F925-F927: several paired-end libraries and the per-k driver configuration against the real before_rr.fasta
    [Test]
    public void GapCloser_RealBinaryRows_MatchBeforeRr()
    {
        int rows = 0, multiLibrary = 0, multiK = 0, closed = 0;
        foreach (var row in ResourceRows("spades_r11_real_oracle.jsonl").Where(r => r.GetProperty("mode").GetString() == "gap"))
        {
            var libs = Libraries(row);
            var got = AssembleDeBruijnSpades(Reads(row), Ks(row), null, null, false, 0, new SpadesSimplificationOptions { CorrectMismatches = true }, libs[0], libs.Skip(1).ToList(), disableRepeatResolution: true);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), $"real row {row.GetProperty("id").GetInt32()}");
            var noLibrary = AssembleDeBruijnSpades(Reads(row), Ks(row), null, null, false, 0, new SpadesSimplificationOptions { CorrectMismatches = true }, disableRepeatResolution: true);
            if (row.GetProperty("log").GetProperty("filled").EnumerateArray().Any(x => x.GetInt32() > 0) && !got.Contigs.SequenceEqual(noLibrary.Contigs)) closed++;
            if (libs.Count > 1) multiLibrary++;
            if (Ks(row).Length > 1) multiK++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(20));
        Assert.That(multiLibrary, Is.GreaterThanOrEqualTo(8), "rows with two libraries");
        Assert.That(multiK, Is.GreaterThanOrEqualTo(3));
        Assert.That(closed, Is.GreaterThanOrEqualTo(15), "rows where the real gap closer filled a gap and the library changes the contigs");
    }

    // ---- F926: spades.py enables the gap closer only for the last k (or k >= 55) and the mismatch correction only for the last k; the flag restores the earlier every-k behaviour
    [Test]
    public void DriverIterationSettings_RowsWhereThePerKConfigurationDecidesTheContigs_MatchRealBinary()
    {
        // F1220: with the numbering of spades-core as the default the single row of the R11 corpus no longer separates the two configurations; the nine rows of
        // spades_r15_driver_real.jsonl (real spades 3.15.5, `-k 21,33`, one library, 1 % errors, coverage holes: spades_paired_real.py seeds 15001 / 15002) are those where the every-k configuration gives other contigs
        int differs = 0, rows = 0;
        foreach (var row in ResourceRows("spades_r11_real_oracle.jsonl").Where(r => r.GetProperty("mode").GetString() == "driver").Concat(ResourceRows("spades_r15_driver_real.jsonl")))
        {
            rows++;
            var libs = Libraries(row);
            var reads = Reads(row);
            var expected = CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!));
            var driver = AssembleDeBruijnSpades(reads, Ks(row), null, null, false, 0, new SpadesSimplificationOptions { CorrectMismatches = true }, libs[0], libs.Skip(1).ToList(), disableRepeatResolution: true);
            Assert.That(driver.Contigs.ToArray(), Is.EqualTo(expected), $"driver row {row.GetProperty("id").GetInt32()}");
            var everyK = AssembleDeBruijnSpades(reads, Ks(row), null, null, false, 0,
                new SpadesSimplificationOptions { CorrectMismatches = true, DriverIterationSettings = false }, libs[0], libs.Skip(1).ToList(), disableRepeatResolution: true);
            if (!everyK.Contigs.SequenceEqual(expected)) differs++;
        }

        Assert.That(rows, Is.EqualTo(10));
        Assert.That(differs, Is.GreaterThanOrEqualTo(9), "rows where applying the gap closer / mismatch correction at every k gives other contigs than the real binary");
    }

    [Test]
    public void DriverIterationSettings_SingleK_IsInsensitiveToTheFlag()
    {
        foreach (var row in ResourceRows("spades_r11_real_oracle.jsonl").Where(r => Ks(r).Length == 1).Take(6))
        {
            var libs = Libraries(row);
            var reads = Reads(row);
            var a = AssembleDeBruijnSpades(reads, Ks(row), null, null, false, 0, new SpadesSimplificationOptions { DriverIterationSettings = true }, libs[0], libs.Skip(1).ToList(), disableRepeatResolution: true);
            var b = AssembleDeBruijnSpades(reads, Ks(row), null, null, false, 0, new SpadesSimplificationOptions { DriverIterationSettings = false }, libs[0], libs.Skip(1).ToList(), disableRepeatResolution: true);
            Assert.That(a.Contigs.ToArray(), Is.EqualTo(b.Contigs.ToArray()), "the last k is every k: nothing to switch");
        }
    }

    // ---- F927: BayesHammer + paired library
    [Test]
    public void CorrectedPaired_ForwardsTheLibraryToTheAssembly()
    {
        // two segments of a 500 base genome overlapping by 12 bases (k = 15: gap 3), two spanning pairs: the gap closer closes the gap only when the corrected pairs reach it
        var rng = new Random(790);
        string genome = new(Enumerable.Range(0, 500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        const int rl = 50;
        var left = new List<string>();
        var right = new List<string>();
        void Add(int s, int t) { left.Add(genome.Substring(s, rl)); right.Add(Rc(genome.Substring(t - rl, rl))); }
        for (int s = 0; s + 100 <= 250; s += 5) Add(s, s + 100);
        for (int s = 238; s + 100 <= 500; s += 5) Add(s, s + 100);
        for (int i = 0; i < 2; i++) Add(188 + i, 238 + 100 + i * 2);
        var library = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        var hammer = new BayesHammerOptions();
        var with = AssembleDeBruijnSpadesCorrectedPaired(left, null, right, null, new[] { 15 }, library, null, null, hammer, 0.0, 0.0, false, 0, options, disableRepeatResolution: true);
        var corrected = CorrectReadsBayesHammer(left, null, right, null, null, null, hammer);
        var manual = AssembleDeBruijnSpades(corrected.GetAllReads(), new[] { 15 }, 0.0, 0.0, false, 0, options,
            library with { Pairs = Enumerable.Range(0, corrected.LeftReads.Count).Select(i => (i, corrected.LeftReads.Count + i)).ToList() }, disableRepeatResolution: true);
        Assert.That(with.Contigs.ToArray(), Is.EqualTo(manual.Contigs.ToArray()), "the corrected pairs are (left[i], right[i]) of the corrected dataset");
        var unpaired = AssembleDeBruijnSpades(corrected.GetAllReads(), new[] { 15 }, 0.0, 0.0, false, 0, options, disableRepeatResolution: true);
        Assert.That(unpaired.Contigs.Count, Is.GreaterThanOrEqualTo(with.Contigs.Count), "without the library the gap stays open (or is closed by chance)");
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesCorrectedPaired(left, null, right, null, new[] { 15 }, library with { Pairs = new[] { (0, 1) } }, disableRepeatResolution: true));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpadesCorrectedPaired(left, null, right.Take(3).ToList(), null, new[] { 15 }, library, disableRepeatResolution: true));
    }

    [Test]
    public void CorrectedPaired_RealBinaryRows_MatchTheFullSpadesPyPipeline()
    {
        // spades.py WITHOUT --only-assembler: BayesHammer (--phred-offset 33, constant Phred 40) and then spades-core; the contigs before the repeat resolution
        int rows = 0;
        foreach (var row in ResourceRows("spades_r11_real_oracle.jsonl").Where(r => r.GetProperty("mode").GetString() == "hammer"))
        {
            var libs = Libraries(row);
            var reads = Reads(row);
            var left = libs[0].Pairs!.Select(p => reads[p.Read1]).ToList();
            var right = libs[0].Pairs!.Select(p => reads[p.Read2]).ToList();
            var got = AssembleDeBruijnSpadesCorrectedPaired(left, null, right, null, Ks(row), libs[0] with { Pairs = null }, disableRepeatResolution: true);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), $"hammer row {row.GetProperty("id").GetInt32()}");
            rows++;
        }

        Assert.That(rows, Is.EqualTo(4));
    }

    // ---- hand-derived PairInfoCount facts
    private static (string Genome, List<string> Reads) PairedGenome(int length, int insert, int rl, int step, int seed)
    {
        var rng = new Random(seed);
        string genome = new(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + insert <= length; s += step)
        {
            reads.Add(genome.Substring(s, rl));
            reads.Add(Rc(genome.Substring(s + insert - rl, rl)));
        }

        return (genome, reads);
    }

    [Test]
    public void PairInfo_UniformInsertSize_EstimatesTheInsertSizeExactly()
    {
        // a unique 1500 base genome, fragments of exactly 300 bases every 3 bases, 100 base mates: insert size = start2 - start1 + |read2| = 200 + 100 = 300 for every pair
        var (genome, reads) = PairedGenome(1500, 300, 100, 3, 5);
        var result = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(300, 10) }, 0.0, 0.0);
        var lib = result.Libraries.Single();
        Assert.That(result.Assembly.Contigs, Is.EqualTo(new[] { Canonical(genome) }));
        Assert.That(lib.Usable, Is.True);
        Assert.That(lib.Estimate!.Mean, Is.EqualTo(300.0));
        Assert.That(lib.Estimate.Deviation, Is.EqualTo(0.0));
        Assert.That(lib.Estimate.Median, Is.EqualTo(300.0));
        Assert.That(lib.Estimate.MedianAbsoluteDeviation, Is.EqualTo(0.0));
        Assert.That((lib.Estimate.LeftQuantile, lib.Estimate.RightQuantile), Is.EqualTo((300.0, 300.0)));
        Assert.That(lib.Estimate.Distribution, Is.EqualTo(new Dictionary<int, long> { [300] = lib.MappedPairs }));
        Assert.That(lib.MappedPairs, Is.EqualTo(lib.TotalPairs), "every pair lies on the single long edge");
        Assert.That(lib.NegativePairs, Is.EqualTo(0));
        Assert.That(result.MinEdgeLengthForEstimation, Is.EqualTo(1500 - 21), "N50 of the edge lengths: one edge per strand of 1500 - k k-mers");
        // one edge pair (the edge and itself) plus the conjugate: all points at distance start-to-start of the mates; the weights sum to the number of pairs, twice (point + conjugate point)
        Assert.That(lib.RawIndex.Sum(p => p.Weight), Is.EqualTo(2.0 * lib.MappedPairs).Within(1e-9));
    }

    [Test]
    public void PairInfo_FilterThresholdZero_KeepsEveryPoint_AndRawThresholdDropsRareEdgePairs()
    {
        var (_, reads) = PairedGenome(1500, 300, 100, 3, 5);
        // 2 pairs joining the two ends of the genome with a bogus mate: edge pair (e, e) has many pairs; a single stray pair (e', e) is rare
        var rng = new Random(9);
        reads.Add(new string(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray()));
        reads.Add(reads[0]);
        var lib = new[] { new SpadesPairedLibrary(300, 10) };
        var none = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, lib, 0.0, 0.0, false, null, new SpadesPairInfoOptions { RawFilterThreshold = 0 });
        var filtered = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, lib, 0.0, 0.0);
        Assert.That(none.Libraries[0].RawIndex.Sum(p => p.Weight), Is.GreaterThanOrEqualTo(filtered.Libraries[0].RawIndex.Sum(p => p.Weight)));
        Assert.That(filtered.Libraries[0].RawIndex.All(p => p.Weight > 0), Is.True);
    }

    [Test]
    public void PairInfo_NoPairOnALongEdge_IsNotUsable()
    {
        // mates of different strands of two unrelated genomes: nothing lies on one edge
        var rng = new Random(3);
        string a = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string b = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 100 <= 600; s += 4)
        {
            reads.Add(a.Substring(s, 100));
            reads.Add(Rc(b.Substring(600 - 100 - s, 100)));
        }

        var result = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(300, 10) }, 0.0, 0.0);
        var lib = result.Libraries.Single();
        Assert.That(lib.Usable, Is.False);
        Assert.That(lib.Estimate, Is.Null);
        Assert.That(lib.RawIndex, Is.Empty);
        Assert.That(lib.MappedPairs, Is.EqualTo(0));
    }

    [Test]
    public void PairInfo_ReadsShorterThanK_AreMappedWithBwa_AndLeaveAnUnusableLibraryWithoutGraph()
    {
        // R19a (F1452): ChooseProperMapper maps a paired-end library of reads shorter than k with the BWA-mem mapper (the port threw NotSupportedException before); 40-base reads at k = 41
        // give no (k+1)-mer, so there is no edge to map on and the library is unusable (the mapped-pair counts of a real graph are in SequenceAssembler_DeBruijnSpadesR19a_Tests)
        var (_, reads) = PairedGenome(800, 300, 100, 5, 6);
        var info = AssembleDeBruijnSpadesPairInfo(reads.Select(r => r[..40]).ToList(), new[] { 41 }, new[] { new SpadesPairedLibrary(300, 10) }, 0.0, 0.0);
        Assert.That(info.Edges, Is.Empty);
        Assert.That(info.Libraries.Single().Usable, Is.False);
        Assert.That(info.Libraries.Single().MappedPairs, Is.Zero);
    }

    [Test]
    public void PairInfo_Arguments_AreValidated()
    {
        var reads = new List<string> { "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGT" };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesPairInfo(new List<string> { "ACGT" }, null, Array.Empty<SpadesPairedLibrary>()), "R16-WP10: kSizes = null is -k auto; reads of 21 bases or fewer leave no k");
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 11 }, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 10 }, Array.Empty<SpadesPairedLibrary>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 11 }, new[] { new SpadesPairedLibrary(-1) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesPairInfo(reads, new[] { 11 }, Array.Empty<SpadesPairedLibrary>(), pairOptions: new SpadesPairInfoOptions { RawFilterThreshold = -1 }));
        var empty = AssembleDeBruijnSpadesPairInfo(Array.Empty<string>(), new[] { 11 }, Array.Empty<SpadesPairedLibrary>());
        Assert.That(empty.Edges, Is.Empty);
        Assert.That(empty.Libraries, Is.Empty);
        var (genome, genomeReads) = PairedGenome(600, 300, 100, 3, 7);
        var noLibrary = AssembleDeBruijnSpadesPairInfo(genomeReads, new[] { 21 }, Array.Empty<SpadesPairedLibrary>(), 0.0, 0.0);
        Assert.That(noLibrary.Libraries, Is.Empty);
        Assert.That(noLibrary.Edges.Select(e => e.Sequence), Is.EquivalentTo(new[] { genome, Rc(genome) }), "one edge per strand");
    }

    [Test]
    public void AssembleDeBruijnSpades_AdditionalLibraries_AreValidated()
    {
        var reads = new List<string> { "ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGT" };
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, new[] { 11 }, additionalPairedLibraries: new SpadesPairedLibrary[] { null! }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 11 }, additionalPairedLibraries: new[] { new SpadesPairedLibrary(100, 0, SpadesLibraryOrientation.ForwardReverse, new[] { (0, 5) }) }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, new[] { 11 }, additionalPairedLibraries: new[] { new SpadesPairedLibrary(100) }, disableRepeatResolution: true));
    }
}
