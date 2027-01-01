// ASSEMBLY-DBG-001 R13-WP1 (F1000-F1019) - SPAdes DistanceEstimation: GraphDistanceFinder, DistanceEstimator, PairInfoWeightChecker / PairInfoFilter, RefinePairedInfo, PairInfoImprover
// (RemoveContradictional + FillMissing over SplitPathConstructor), SmoothingDistanceEstimator (DataDivider, WeightDEWrapper, PeakFinder with FFT smoothing), and the F1000 raw paired index distance defect.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R13-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (projects/spades/distance_estimation.cpp, common/paired_info/{distance_estimation.{hpp,cpp},pair_info_filters.hpp,pair_info_improver.hpp,
//         split_path_constructor.hpp,smoothing_distance_estimation.{hpp,cpp},data_divider.hpp,peak_finder.hpp,weights.hpp,pair_info_bounds.hpp,paired_info.hpp,paired_info_buffer.hpp,
//         index_point.hpp,histogram.hpp,pair_info_filler.hpp}, common/io/reads/paired_read.hpp, common/math/xmath.h, common/assembly_graph/{paths/path_processor.hpp,paths/path_utils.hpp,dijkstra/*},
//         common/pipeline/graph_pack.cpp (InitRRIndices), configs/debruijn/{distance_estimation.info,config.info,pe_params.info}), read as text.
// Oracles: tools/review/oracles/B10/spades_de_oracle.py (independent transcription of the stage; `synth` rows = spades_r13_de_synth_oracle.jsonl: random graphs / libraries / raw indices) and the real
//          spades 3.15.5 binary (`spades.py --only-assembler --checkpoints all`: spades.log counters + the saved clustered / scaffolding indices; spades_r13_de_real.jsonl).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR13_Tests
{
    // ------------------------------------------------------------------ helpers
    /// <summary>The <see cref="SpadesPairInfoResult"/> of a synthetic-row: edges (index = id), one usable library with the given raw index.</summary>
    internal static SpadesPairInfoResult Build(IReadOnlyList<string> seqs, IReadOnlyList<double> cov, int k, double mean, double deviation, int readLength,
        IReadOnlyDictionary<int, long> distribution, IEnumerable<(int, int, int, double)> raw)
    {
        var index = seqs.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i);
        var edges = seqs.Select((s, i) => new SpadesGraphEdge(i, index[R11.Rc(s)], s, s.Length - k, cov[i])).ToList();
        var est = new SpadesInsertSizeEstimate(mean, deviation, mean, 0, mean - deviation, mean + deviation, distribution);
        var points = raw.Select(r => new SpadesRawPairedPoint(r.Item1, r.Item2, r.Item3, r.Item4)).ToList();
        var lib = new SpadesLibraryPairInfo(0, true, est, 0, 0, 0, 0, points) { ReadLength = readLength };
        return new SpadesPairInfoResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), edges, 0, new[] { lib });
    }

    internal static SpadesPairInfoResult BuildRow(JsonElement row)
    {
        var lib = row.GetProperty("lib");
        var dist = lib.GetProperty("dist").EnumerateObject().ToDictionary(p => int.Parse(p.Name), p => p.Value.GetInt64());
        return Build(row.GetProperty("edges").EnumerateArray().Select(x => x.GetString()!).ToList(), row.GetProperty("cov").EnumerateArray().Select(x => x.GetDouble()).ToList(),
            row.GetProperty("k").GetInt32(), lib.GetProperty("mean").GetDouble(), lib.GetProperty("deviation").GetDouble(), lib.GetProperty("readLength").GetInt32(), dist,
            row.GetProperty("raw").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32(), p[2].GetInt32(), p[3].GetDouble())));
    }

    internal static void AssertPoints(IReadOnlyList<SpadesClusteredPoint> actual, JsonElement expected, double weightTolerance, string where)
    {
        var exp = expected.EnumerateArray().Select(p => (First: p[0].GetInt32(), Second: p[1].GetInt32(), D: p[2].GetDouble(), W: p[3].GetDouble(), V: p[4].GetDouble())).ToList();
        Assert.That(actual, Has.Count.EqualTo(exp.Count), where + " number of points");
        for (int i = 0; i < exp.Count; i++)
        {
            Assert.That((actual[i].First, actual[i].Second), Is.EqualTo((exp[i].First, exp[i].Second)), $"{where} point {i} edges");
            Assert.That(actual[i].Distance, Is.EqualTo(exp[i].D).Within(1e-3), $"{where} point {i} distance");
            Assert.That(actual[i].Weight, Is.EqualTo(exp[i].W).Within(Math.Max(1e-6, weightTolerance * Math.Abs(exp[i].W))), $"{where} point {i} weight");
            Assert.That(actual[i].Variance, Is.EqualTo(exp[i].V).Within(1e-3), $"{where} point {i} variance");
        }
    }

    /// <summary>A linear chain of edges (consecutive edges overlap by k) of the given lengths over a random genome, both strands.</summary>
    private static (List<string> Seqs, List<double> Cov, int K, List<int> Forward) Chain(int k, int[] lengths, int seed)
    {
        var rng = new Random(seed);
        int total = lengths.Sum() + k;
        string genome = new(Enumerable.Range(0, total).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var fwd = new List<string>();
        int pos = 0;
        foreach (int l in lengths)
        {
            fwd.Add(genome.Substring(pos, l + k));
            pos += l;
        }

        var all = fwd.Concat(fwd.Select(R11.Rc)).ToList();
        return (all, all.Select(_ => 20.0).ToList(), k, Enumerable.Range(0, fwd.Count).ToList());
    }

    private static IEnumerable<(int, int, int, double)> Both(SpadesPairInfoResult info, int e1, int e2, int d, double w)
    {
        // an entry and its conjugate entry (conj e2, conj e1, d - len(e1) + len(e2)), as the raw index stores them
        var e = info.Edges.ToDictionary(x => x.Id);
        yield return (e1, e2, d, w);
        yield return (e[e2].Conjugate, e[e1].Conjugate, d - e[e1].Length + e[e2].Length, w);
    }

    private static Dictionary<int, long> Gauss(double mean, double sd)
        => Enumerable.Range((int)(mean - 4 * sd), (int)(8 * sd) + 1).ToDictionary(x => x, x => (long)Math.Max(1, 200 * Math.Exp(-((x - mean) * (x - mean)) / (2 * sd * sd))));

    // ------------------------------------------------------------------ F1001-F1012: the stage against the independent transcription
    [Test]
    public void DistanceEstimation_SyntheticRows_MatchTranscription()
    {
        int rows = 0, withImprover = 0, withContradictional = 0, withScaffolding = 0, withLongEdge = 0;
        foreach (var row in R11.ResourceRows("spades_r13_de_synth_oracle.jsonl"))
        {
            var info = BuildRow(row);
            var got = EstimateSpadesDistances(info).Libraries.Single();
            var exp = row.GetProperty("expected");
            string where = $"row {row.GetProperty("id").GetInt32()}";
            var f = exp.GetProperty("clusteredFilter");
            Assert.That((got.ClusteredIndexSizeBeforeFilter, got.ClusteredIndexSizeAfterFilter), Is.EqualTo((f[0].GetInt32(), f[1].GetInt32())), where + " clustered filter counters");
            var imp = exp.GetProperty("improver").EnumerateArray().Select(x => (x[0].GetInt32(), x[1].GetInt32())).ToArray();
            Assert.That(got.ImproverStats.ToArray(), Is.EqualTo(imp), where + " improver stats");
            Assert.That(got.ClusteredIndexSize, Is.EqualTo(exp.GetProperty("clusteredSize").GetInt32()), where + " clustered size");
            AssertPoints(got.Clustered, exp.GetProperty("clustered"), 1e-6, where + " clustered");
            var sf = exp.GetProperty("scaffoldingFilter");
            Assert.That((got.ScaffoldingIndexSizeBeforeFilter, got.ScaffoldingIndexSizeAfterFilter), Is.EqualTo((sf[0].GetInt32(), sf[1].GetInt32())), where + " scaffolding filter counters");
            AssertPoints(got.Scaffolding, exp.GetProperty("scaffolding"), 1e-6, where + " scaffolding");
            if (imp.Any(x => x.Item1 > 0)) withImprover++;
            if (imp.Any(x => x.Item2 > 0)) withContradictional++;
            if (got.Scaffolding.Any(p => p.First != p.Second || p.Weight > 0)) withScaffolding++;
            if (info.Edges.Any(e => e.Length >= 8000)) withLongEdge++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(40));
        Assert.That(withImprover, Is.GreaterThanOrEqualTo(8), "rows where FillMissing added points");
        Assert.That(withContradictional, Is.GreaterThanOrEqualTo(2), "rows where RemoveContradictional removed points");
        Assert.That(withScaffolding, Is.GreaterThanOrEqualTo(20), "rows with scaffolding points");
        Assert.That(withLongEdge, Is.GreaterThanOrEqualTo(8));
    }

    // ------------------------------------------------------------------ F1001-F1012 + F1000: the stage on the graphs / reads of the real binary
    [Test]
    public void DistanceEstimation_RealBinaryRows_MatchLogCountersAndSavedIndices()
    {
        int rows = 0, libraries = 0, improverActive = 0, scaffoldingPoints = 0;
        foreach (var row in R11.ResourceRows("spades_r13_de_real.jsonl"))
        {
            var libs = R11.Libraries(row);
            var got = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), libs, null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });
            string id = $"real row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()})";
            var log = row.GetProperty("log");
            var sizes = log.GetProperty("index_sizes").EnumerateArray().Select(x => (x[0].GetInt32(), x[1].GetInt32())).ToList();
            var improver = log.GetProperty("improver").EnumerateArray().Select(x => (x[0].GetInt32(), x[1].GetInt32())).ToList();
            var extender = log.GetProperty("extender_index").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var cl = row.GetProperty("savedClustered").EnumerateArray().ToList();
            var scf = row.GetProperty("savedScaffolding").EnumerateArray().ToList();
            Assert.That(got.Libraries, Has.Count.EqualTo(sizes.Count / 2), id + " usable libraries");
            for (int i = 0; i < got.Libraries.Count; i++)
            {
                var d = got.Libraries[i];
                string w = $"{id} library {d.Library}";
                Assert.That((d.ClusteredIndexSizeBeforeFilter, d.ClusteredIndexSizeAfterFilter), Is.EqualTo(sizes[2 * i]), w + " clustered library index size before/after the filter");
                Assert.That((d.ScaffoldingIndexSizeBeforeFilter, d.ScaffoldingIndexSizeAfterFilter), Is.EqualTo(sizes[2 * i + 1]), w + " scaffolding library index size before/after the filter");
                Assert.That(d.ImproverStats.ToArray(), Is.EqualTo(new[] { improver[2 * i], improver[2 * i + 1] }), w + " Paired info stats");
                Assert.That(d.ClusteredIndexSize, Is.EqualTo(extender[2 * i]), w + " Creating extender; library index size");
                AssertSameSet(d.Clustered, got.PairInfo.Edges, cl[d.Library], w + " saved clustered index", improver[2 * i].Item1 == 0);
                AssertSameSet(d.Scaffolding, got.PairInfo.Edges, scf[d.Library], w + " saved scaffolding index", true);
                if (improver[2 * i].Item1 > 0 || improver[2 * i].Item2 > 0) improverActive++;
                scaffoldingPoints += d.Scaffolding.Count(p => p.First != p.Second || p.Weight > 0);
                libraries++;
            }

            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(24));
        Assert.That(libraries, Is.GreaterThanOrEqualTo(28));
        Assert.That(improverActive, Is.GreaterThanOrEqualTo(5), "rows where the real PairInfoImprover added points");
        Assert.That(scaffoldingPoints, Is.GreaterThanOrEqualTo(4), "real scaffolding points of edge pairs without a connecting path");
    }

    /// <summary>
    /// The saved index of SPAdes stores one histogram per pair of conjugate pairs: the set of (gap, weight) of the model equals the stored one (gap = distance - length(first edge), identical for a pair and its
    /// conjugate). The weight of a point that <c>FillMissing</c> adds can differ when two split paths produce intersecting points of different weight: the first one processed wins and the order is that of
    /// SPAdes' edge ids (declared deviation), so the weights are compared only when the improver added nothing; the gaps always.
    /// </summary>
    private static void AssertSameSet(IReadOnlyList<SpadesClusteredPoint> mine, IReadOnlyList<SpadesGraphEdge> edges, JsonElement saved, string where, bool strictWeights)
    {
        var length = edges.ToDictionary(e => e.Id, e => e.Length);
        var m = mine.Select(p => (Gap: p.Distance - length[p.First], p.Weight)).OrderBy(t => t.Gap).ThenBy(t => t.Weight).ToList();
        var r = saved.EnumerateArray().Select(p => (Gap: p[0].GetDouble(), Weight: p[1].GetDouble())).OrderBy(t => t.Gap).ThenBy(t => t.Weight).ToList();
        bool Same((double Gap, double Weight) a, (double Gap, double Weight) b) =>
            Math.Abs(a.Gap - b.Gap) < 1e-2 && (!strictWeights || Math.Abs(a.Weight - b.Weight) <= 1e-3 * Math.Max(1.0, Math.Abs(b.Weight)));
        foreach (var x in r) Assert.That(m.Any(y => Same(y, x)), Is.True, $"{where}: stored point (gap {x.Gap}, weight {x.Weight}) is missing");
        foreach (var y in m) Assert.That(r.Any(x => Same(y, x)), Is.True, $"{where}: modelled point (gap {y.Gap}, weight {y.Weight}) is not stored");
        Assert.That(m.Count, Is.InRange(r.Count, 2 * r.Count), where + " number of entries (a pair and its conjugate share one histogram; a self-conjugate pair is stored once)");
        if (!strictWeights)
            Assert.That(m.Select(t => Math.Round(t.Gap, 1)).Distinct().Count(), Is.EqualTo(r.Select(t => Math.Round(t.Gap, 1)).Distinct().Count()), where + " distinct gaps");
    }

    // ------------------------------------------------------------------ F1000: the raw paired index distance
    [Test]
    public void RawIndex_DistanceIsMeasuredWithPairedReadDistance_NotInsertSize()
    {
        // a single edge, every pair on it: SPAdes' point is (e, e, 0) for a fragment of exactly the mean insert size - the raw distance is insert - |read2| + ... = start1 - start2 + (insert - |read2|)
        var rng = new Random(5);
        string genome = new(Enumerable.Range(0, 900).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        foreach (int start in Enumerable.Range(0, 60).Select(i => i * 10))
        {
            reads.Add(genome.Substring(start, 60));
            reads.Add(R11.Rc(genome.Substring(start + 140, 60)));        // insert 200 (read1 start .. read2 end)
        }

        var info = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(200, 5) }, 0.0, 0.0, false, new SpadesSimplificationOptions { CorrectMismatches = true });        // coverage below the model's limit (F3900)
        var lib = info.Libraries.Single();
        Assert.That(lib.Usable, Is.True);
        Assert.That(lib.RawIndex.All(p => p.First == p.Second), Is.True);
        Assert.That(lib.RawIndex.Select(p => p.Distance).Distinct().ToArray(), Is.EqualTo(new[] { 0 }), "mates of one 200 bp fragment on one edge: distance 0 (not the read length)");
    }

    // ------------------------------------------------------------------ hand-built graphs: each step of the stage on a chain A -> B -> C
    [Test]
    public void Chain_PointsNearThePathLength_ClusterAtTheGraphDistance()
    {
        var (seqs, cov, k, _) = Chain(15, new[] { 300, 100, 300 }, 1);
        var probe = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        // A=0, B=1, C=2: the distance from the start of A to the start of C is 300 + 100 = 400; points 395..405 cluster there
        var raw = new List<(int, int, int, double)>();
        for (int d = 395; d <= 405; d++) raw.AddRange(Both(probe, 0, 2, d, 1.0));
        var info = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), raw);
        var got = EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ImprovePairedInfo = false }).Libraries.Single();
        var p = got.Clustered.Single(x => x.First == 0 && x.Second == 2);
        Assert.That(p.Distance, Is.EqualTo(400.0));
        Assert.That(p.Weight, Is.EqualTo(11.0), "all 11 points lie within 2 * deviation of the only path length");
        Assert.That(got.Clustered.Count(x => x.First != x.Second || x.Weight > 0), Is.EqualTo(2), "the point and its conjugate (5 -> 3 at the same gap)");
    }

    [Test]
    public void Chain_LightClusters_AreRemovedByTheWeightFilterUnlessThresholdIsZero()
    {
        var (seqs, cov, k, _) = Chain(15, new[] { 300, 100, 300 }, 2);
        var probe = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        var info = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Both(probe, 0, 2, 400, 1.0));
        var strict = EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ImprovePairedInfo = false }).Libraries.Single();
        Assert.That(strict.Clustered, Is.Empty, "weight 1 < clustered_filter_threshold 2 (the initial (e, e, 0, 0) points go too)");
        Assert.That(strict.ClusteredIndexSizeBeforeFilter, Is.EqualTo(info.Edges.Count + 2), "one (e, e, 0, 0) per edge plus the point and its conjugate");
        var loose = EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ImprovePairedInfo = false, ClusteredFilterThreshold = 0 }).Libraries.Single();
        Assert.That(loose.ClusteredIndexSizeAfterFilter, Is.EqualTo(info.Edges.Count + 2));
    }

    [Test]
    public void Chain_PointsFartherThanMaxDistanceFromEveryPathLength_AreNotAttached()
    {
        var (seqs, cov, k, _) = Chain(15, new[] { 300, 100, 300 }, 3);
        var probe = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        // 5 points of weight 3, 150 away from the only path length 400 (max_distance = 2 * 20 = 40): no forward distance in [min - 40, max + 40], nothing is estimated
        var raw = Enumerable.Range(0, 5).SelectMany(i => Both(probe, 0, 2, 550 + i, 3.0)).ToList();
        var got = EstimateSpadesDistances(Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), raw), new SpadesDistanceEstimationOptions { ImprovePairedInfo = false, ClusteredFilterThreshold = 0 }).Libraries.Single();
        Assert.That(got.Clustered.Any(x => x.First != x.Second), Is.False);
    }

    [Test]
    public void Chain_ImproverAddsTheMissingPointOfTheSplitPath()
    {
        var (seqs, cov, k, _) = Chain(15, new[] { 300, 100, 300 }, 4);
        var probe = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        var info = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Enumerable.Range(0, 5).SelectMany(i => Both(probe, 0, 2, 400, 3.0)));
        var without = EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ImprovePairedInfo = false }).Libraries.Single();
        var with = EstimateSpadesDistances(info).Libraries.Single();
        Assert.That(without.Clustered.Any(x => x.First == 0 && x.Second == 1), Is.False);
        var added = with.Clustered.Single(x => x.First == 0 && x.Second == 1);
        Assert.That(added.Distance, Is.EqualTo(300.0), "A -> C implies A -> B: the common part of the paths is the edge B (SplitPathConstructor)");
        Assert.That(with.ImproverStats[0].Missing, Is.GreaterThan(0));
        Assert.That(with.ImproverStats.Select(s => s.Contradictional), Is.All.EqualTo(0));
    }

    [Test]
    public void GapPairs_FillTheScaffoldingIndex_AndOnlyThem()
    {
        // two edges without a connecting path: the clustered estimator has nothing to attach the points to, the scaffolding estimator finds the peak of the smoothed histogram
        var rng = new Random(7);
        string a = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string b = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        int k = 15;
        var seqs = new List<string> { a, b, R11.Rc(a), R11.Rc(b) };
        var probe = Build(seqs, new double[] { 20, 20, 20, 20 }, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        var raw = new List<(int, int, int, double)>();
        for (int d = 640; d <= 700; d += 4) raw.AddRange(Both(probe, 0, 1, d, 3.0 + (d % 3)));
        var got = EstimateSpadesDistances(Build(seqs, new double[] { 20, 20, 20, 20 }, k, 400, 20, 50, Gauss(400, 20), raw)).Libraries.Single();
        Assert.That(got.Clustered.Any(p => p.First != p.Second), Is.False, "no path between the two edges: nothing in the clustered index");
        var s = got.Scaffolding.Where(p => p.First == 0 && p.Second == 1).ToList();
        Assert.That(s, Has.Count.EqualTo(1));
        Assert.That(s[0].Distance, Is.InRange(640, 700));
        Assert.That(s[0].Weight, Is.GreaterThan(0));
        Assert.That(got.Scaffolding.Count(p => p.First == 3 && p.Second == 2 && p.Distance == s[0].Distance), Is.EqualTo(1), "the conjugate pair (conj b, conj a) of equal edge lengths carries the same distance");
        var off = EstimateSpadesDistances(Build(seqs, new double[] { 20, 20, 20, 20 }, k, 400, 20, 50, Gauss(400, 20), raw), new SpadesDistanceEstimationOptions { ScaffoldingIndex = false }).Libraries.Single();
        Assert.That(off.Scaffolding, Is.Empty);
    }

    [Test]
    public void UnusableLibraries_AreSkipped_AndInvalidOptionsRejected()
    {
        var (seqs, cov, k, _) = Chain(15, new[] { 300, 100, 300 }, 5);
        var info = Build(seqs, cov, k, 400, 20, 50, Gauss(400, 20), Array.Empty<(int, int, int, double)>());
        var unusable = info with { Libraries = new[] { info.Libraries[0] with { Usable = false, Estimate = null } } };
        Assert.That(EstimateSpadesDistances(unusable).Libraries, Is.Empty);
        Assert.That(EstimateSpadesDistances(info with { Edges = Array.Empty<SpadesGraphEdge>() }).Libraries, Is.Empty);
        Assert.Throws<ArgumentNullException>(() => EstimateSpadesDistances(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ClusteredFilterThreshold = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { MaxDistanceCoefficient = -1 }));
        // F5802: insert size + deviation below k + 2: the VERIFY of PairInfoPathLengthUpperBound is compiled out of release builds (the bound wraps around), the stage runs
        var tooShort = Build(seqs, cov, k, 10, 2, 50, Gauss(10, 2), Array.Empty<(int, int, int, double)>());
        Assert.That(EstimateSpadesDistances(tooShort).Libraries, Has.Count.EqualTo(1));
    }

    [Test]
    public void ConjugateSymmetry_AndDeterminism_OnTheSyntheticRows()
    {
        foreach (var row in R11.ResourceRows("spades_r13_de_synth_oracle.jsonl").Take(20))
        {
            var info = BuildRow(row);
            var a = EstimateSpadesDistances(info).Libraries.Single();
            var b = EstimateSpadesDistances(info).Libraries.Single();
            Assert.That(a.Clustered, Is.EqualTo(b.Clustered));
            Assert.That(a.Scaffolding, Is.EqualTo(b.Scaffolding));
            var edge = info.Edges.ToDictionary(e => e.Id);
            foreach (var index in new[] { a.Clustered, a.Scaffolding })
            {
                foreach (var p in index)
                {
                    int c1 = edge[p.Second].Conjugate, c2 = edge[p.First].Conjugate;
                    double d = p.Distance - edge[p.First].Length + edge[p.Second].Length;
                    Assert.That(index.Any(q => q.First == c1 && q.Second == c2 && Math.Abs(q.Distance - d) < 1e-3 && Math.Abs(q.Weight - p.Weight) < 1e-6 * Math.Max(1, p.Weight)), Is.True,
                        $"row {row.GetProperty("id").GetInt32()}: conjugate of ({p.First},{p.Second},{p.Distance})");
                }
            }
        }
    }
}
