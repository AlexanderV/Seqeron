// ASSEMBLY-DBG-001 R15c (F1280-F1299) - SPAdes PathExtend with high-quality mate-pair libraries (--hqmp): raw unfiltered paired index, unique-edge storages (ScaffoldingUniqueEdgeAnalyzer,
// CoverageUniformityAnalyzer), ExtensionChooser2015 over the mate-pair connection condition, one mate-pair ScaffoldingPathExtender per library and storage (unique edges of decreasing length),
// UsedUniqueStorage and the MatePairGapCloser of the path polisher.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R15c addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/path_extend/{pipeline/{launcher.cpp,extenders_logic.cpp,launch_support.*},path_extender.hpp,path_extenders.cpp,paired_library.hpp,
//         scaffolder2015/{extension_chooser2015.*,connection_condition2015.*,path_polisher.*}}, common/assembly_graph/graph_support/{scaff_supplementary.*,coverage_uniformity_analyzer.*},
//         common/paired_info/{paired_info.hpp,paired_info_buffer.hpp,index_point.hpp}, projects/spades/{pair_info_count,distance_estimation,gap_closer}.cpp, configs/debruijn/pe_params.info), read as text.
// Oracles: tools/review/oracles/B10/spades_pe_oracle.py (independent transcription of the mate-pair part: spades_r15c_mp_oracle.jsonl = random graphs with a paired-end and one or two hq-mate-pair libraries)
//          and the real spades 3.15.5 binary (`spades.py --only-assembler -t 1 --hqmp1-*`, tools/review/oracles/B10/spades_mp_real.py: spades_r15c_mp_real.jsonl, final contigs.fasta, scaffolds.fasta and the
//          unique-edge storage counters of spades.log).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR15c_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    private static List<SpadesPairedLibrary> Libs(JsonElement row, bool asPairedEnd = false)
    {
        var libs = new List<SpadesPairedLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            var idx = l.GetProperty("idx").EnumerateArray().Select(j => j.GetInt32()).ToList();
            var pairs = Enumerable.Range(idx[0], idx[1] - idx[0]).Select(j => (2 * j, 2 * j + 1)).ToList();
            var type = !asPairedEnd && l.TryGetProperty("type", out var typeName) && typeName.GetString() == "hqmp" ? SpadesLibraryType.HighQualityMatePairs : SpadesLibraryType.PairedEnd;
            var orientation = l.GetProperty("orient").GetString() switch
            {
                "rf" => SpadesLibraryOrientation.ReverseForward,
                "ff" => SpadesLibraryOrientation.ForwardForward,
                "rr" => SpadesLibraryOrientation.ReverseReverse,
                _ => SpadesLibraryOrientation.ForwardReverse,
            };
            libs.Add(new SpadesPairedLibrary(l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(), orientation, pairs, type));
        }

        return libs;
    }

    // ------------------------------------------------------------------ real binary rows
    [Test]
    public void MatePairs_RealBinaryRows_ContigsScaffoldsAndUniqueStoragesEqual_AndEveryKnobMatters()
    {
        var variants = new (string Name, SpadesPathExtendOptions Options)[]
        {
            ("one storage series step", new SpadesPathExtendOptions { UniqueLengthStep = 100000 }),
            ("no graph connectivity bonus", new SpadesPathExtendOptions { GraphConnectivityMaxEdges = 0 }),
            ("relative weight cutoff 1", new SpadesPathExtendOptions { RelativeWeightCutoff = 1.0 }),
            ("no uniqueness analyser", new SpadesPathExtendOptions { UniquenessAnalyser = false }),
            ("no scaffolding", new SpadesPathExtendOptions { Scaffolding = false }),
            ("polisher gap 0", new SpadesPathExtendOptions { MaxPolisherGap = 0 }),
        };
        var changed = variants.ToDictionary(v => v.Name, _ => 0);
        int rows = 0, withN = 0, rf = 0, fr = 0, twoMate = 0, multiK = 0, joined = 0, storages = 0;
        foreach (var row in R11.ResourceRows("spades_r15c_mp_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()})";
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantScaffolds = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            var res = ExtendSpadesPaths(dist);
            Assert.That(CanonicalSorted(dist.PairInfo.Assembly.Contigs), Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), id + " before_rr");
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(want), id + " contigs.fasta");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(wantScaffolds), id + " scaffolds.fasta");
            Assert.That(res.Contigs.Select(c => c.Sequence.Length), Is.EqualTo(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!.Length)), id + " contig order by length");

            // "With length cutoff: C, median long edge coverage: M, ... Unique edges quantity: N, unique edges length L, total edges length T" of every storage, in the order of the log
            var log = row.GetProperty("log").GetProperty("unique").EnumerateArray().Select(u => (Cut: u[0].GetInt32(), N: u[2].GetInt32(), L: u[3].GetInt64(), T: u[4].GetInt64())).ToList();
            var len = res.Distances.PairInfo.Edges.ToDictionary(e => e.Id, e => (long)e.Length);
            long total = len.Values.Sum();
            Assert.That(res.UniqueEdgeStorages.Select(u => (Cut: u.MinLength, N: u.Edges.Count, L: u.Edges.Sum(e => len[e]), T: total)).ToList(), Is.EqualTo(log), id + " unique-edge storages");
            Assert.That(row.GetProperty("log").GetProperty("mp_extenders").GetInt32(), Is.EqualTo(res.UniqueEdgeStorages.Count * row.GetProperty("libs").EnumerateArray().Count(l => l.GetProperty("type").GetString() == "hqmp")), id + " mate-pair extenders");
            storages += log.Count;

            // the mate-pair libraries are not part of the DistanceEstimation
            Assert.That(dist.Libraries.Select(l => l.Library), Is.EqualTo(row.GetProperty("libs").EnumerateArray().Select((l, i) => (l, i)).Where(t => t.l.GetProperty("type").GetString() == "pe").Select(t => t.i)), id + " libraries of the DistanceEstimation");

            foreach (var (name, options) in variants)
            {
                var other = ExtendSpadesPaths(dist, options);
                if (!CanonicalSorted(other.Scaffolds.Select(c => c.Sequence)).SequenceEqual(wantScaffolds) || !CanonicalSorted(other.Contigs.Select(c => c.Sequence)).SequenceEqual(want)) changed[name]++;
            }

            if (res.Scaffolds.Any(s => s.Sequence.Contains('N'))) withN++;
            var hq = row.GetProperty("libs").EnumerateArray().Where(l => l.GetProperty("type").GetString() == "hqmp").ToList();
            if (hq.Count > 1) twoMate++;
            if (hq.Any(l => l.GetProperty("orient").GetString() == "rf")) rf++;
            if (hq.Any(l => l.GetProperty("orient").GetString() == "fr")) fr++;
            if (R11.Ks(row).Length > 1) multiK++;
            if (res.Contigs.Count < row.GetProperty("beforeRr").GetArrayLength()) joined++;
            rows++;
        }

        TestContext.Out.WriteLine("mutations changing the output of real rows: " + string.Join("; ", changed.Select(kv => $"{kv.Key} {kv.Value}/{rows}")));
        Assert.That(rows, Is.EqualTo(22));
        Assert.That(joined, Is.EqualTo(rows), "rows where the mate pairs joined edges (fewer contigs than before_rr)");
        Assert.That(withN, Is.GreaterThanOrEqualTo(15), "rows whose scaffolds hold a stretch of N (a mate-pair gap)");
        Assert.That(rf, Is.GreaterThanOrEqualTo(12));
        Assert.That(fr, Is.GreaterThanOrEqualTo(2));
        Assert.That(twoMate, Is.GreaterThanOrEqualTo(3));
        Assert.That(multiK, Is.GreaterThanOrEqualTo(2));
        Assert.That(storages, Is.GreaterThanOrEqualTo(150), "storages of the series of decreasing lengths compared with the log");
        // mutations: measured on the 22 rows (the graph bonus, the relative cutoff, the scaffolding switch and the rc rule change none of them: exercised by the oracle rows and the hand-derived units)
        Assert.That(changed["one storage series step"], Is.GreaterThanOrEqualTo(10), "the storages of decreasing lengths");
        Assert.That(changed["no uniqueness analyser"], Is.GreaterThanOrEqualTo(1), "the main unique length without the mate-pair insert size");
        Assert.That(changed["polisher gap 0"], Is.GreaterThanOrEqualTo(15), "the MatePairGapCloser / DijkstraGapCloser");
    }

    [Test]
    public void MatePairs_RealBinaryRow_WithTheLibrariesAsPairedEnd_DiffersFromTheMatePairRun()
    {
        // the same reads with the hq-mate-pair library declared paired-end: filtered raw index, DistanceEstimation of the library, SimpleExtender / ScaffoldingPathExtender instead of the mate-pair extender
        int differ = 0, rows = 0, rawMore = 0;
        foreach (var row in R11.ResourceRows("spades_r15c_mp_real.jsonl").Take(5))
        {
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), Libs(row, asPairedEnd: true), null, null, false, KmerIndexOptions);
            var want = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            if (!CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)).SequenceEqual(want)) differ++;
            Assert.That(res.UniqueEdgeStorages, Is.Empty, "no mate-pair library: no unique-edge storage");

            var asMate = AssembleDeBruijnSpadesPairInfo(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
            var asPe = AssembleDeBruijnSpadesPairInfo(R11.Reads(row), R11.Ks(row), Libs(row, asPairedEnd: true), null, null, false, KmerIndexOptions);
            for (int i = 0; i < asMate.Libraries.Count; i++)
            {
                Assert.That(asMate.Libraries[i].Estimate!.Mean, Is.EqualTo(asPe.Libraries[i].Estimate!.Mean), "the insert size estimation is the same for both types");
                Assert.That(asMate.Libraries[i].RawIndex.Count, Is.GreaterThanOrEqualTo(asPe.Libraries[i].RawIndex.Count), "the raw filter (more than 2 pairs per edge pair) applies to paired-end libraries only");
                if (asMate.Libraries[i].RawIndex.Count > asPe.Libraries[i].RawIndex.Count) rawMore++;
            }

            rows++;
        }

        Assert.That(differ, Is.GreaterThanOrEqualTo(1));
        Assert.That(rawMore, Is.GreaterThanOrEqualTo(1), "edge pairs linked by at most 2 read pairs are kept for a mate-pair library");
        Assert.That(rows, Is.EqualTo(5));
    }

    // ------------------------------------------------------------------ oracle rows: PathExtend alone on random graphs with a paired-end and mate-pair libraries
    private static SpadesDistanceEstimationResult FromCase(JsonElement c)
    {
        var seqs = c.GetProperty("seqs").EnumerateArray().Select(x => x.GetString()!).ToList();
        var cov = c.GetProperty("covs").EnumerateArray().Select(x => x.GetDouble()).ToList();
        int k = c.GetProperty("k").GetInt32();
        var index = seqs.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i);
        var flanks = c.TryGetProperty("flanks", out var fl) && fl.ValueKind == JsonValueKind.Array ? fl.EnumerateArray().Select(x => (double?)x.GetDouble()).ToList() : null;
        var edges = seqs.Select((s, i) => new SpadesGraphEdge(i, index[R11.Rc(s)], s, s.Length - k, cov[i]) { FlankingCoverage = flanks?[i] }).ToList();
        static SpadesInsertSizeEstimate Estimate(JsonElement e)
        {
            var d = e.GetProperty("dist").EnumerateArray().ToDictionary(p => p[0].GetInt32(), p => p[1].GetInt64());
            return new SpadesInsertSizeEstimate(e.GetProperty("mean").GetDouble(), e.GetProperty("deviation").GetDouble(), 0, 0, e.GetProperty("left").GetDouble(), e.GetProperty("right").GetDouble(), d);
        }

        var pairLibs = new List<SpadesLibraryPairInfo>();
        var dist = new List<SpadesLibraryDistances>();
        int li = 0;
        foreach (var l in c.GetProperty("libs").EnumerateArray())
        {
            pairLibs.Add(new SpadesLibraryPairInfo(li, true, Estimate(l.GetProperty("est")), 0, 0, 0, 0, Array.Empty<SpadesRawPairedPoint>())
            {
                ReadLength = l.GetProperty("readLength").GetInt32(),
                TotalNucleotides = l.GetProperty("nucl").GetInt64(),
                Type = SpadesLibraryType.PairedEnd,
            });
            SpadesClusteredPoint[] Pts(string name) => l.GetProperty(name).EnumerateArray().Select(p => new SpadesClusteredPoint(p[0].GetInt32(), p[1].GetInt32(), p[2].GetDouble(), p[3].GetDouble(), p[4].GetDouble())).ToArray();
            dist.Add(new SpadesLibraryDistances(li, Pts("clustered"), Pts("scaffolding"), 0, 0, 0, 0, Array.Empty<(int, int)>(), 0));
            li++;
        }

        foreach (var m in c.GetProperty("mp").EnumerateArray())
        {
            var est = m.GetProperty("est");
            bool usable = est.ValueKind == JsonValueKind.Object;
            var raw = m.GetProperty("raw").EnumerateArray().Select(p => new SpadesRawPairedPoint(p[0].GetInt32(), p[1].GetInt32(), p[2].GetInt32(), p[3].GetDouble())).ToArray();
            pairLibs.Add(new SpadesLibraryPairInfo(li, usable, usable ? Estimate(est) : null, 0, 0, 0, 0, raw)
            {
                ReadLength = m.GetProperty("readLength").GetInt32(),
                TotalNucleotides = m.GetProperty("nucl").GetInt64(),
                Type = SpadesLibraryType.HighQualityMatePairs,
            });
            li++;
        }

        var pair = new SpadesPairInfoResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), edges, 0, pairLibs);
        return new SpadesDistanceEstimationResult(pair, dist);
    }

    [Test]
    public void MatePairs_OracleRows_EqualPythonTranscription()
    {
        int rows = 0, withN = 0, multiEdge = 0, gapPaths = 0, unusable = 0, twoMate = 0, withUnique = 0;
        var knobs = new (string Name, SpadesPathExtendOptions Options, int Expected)[]
        {
            ("no graph connectivity bonus", new SpadesPathExtendOptions { GraphConnectivityMaxEdges = 0 }, 8),
            ("relative weight cutoff 1", new SpadesPathExtendOptions { RelativeWeightCutoff = 1.0 }, 20),
            ("no uniqueness analyser", new SpadesPathExtendOptions { UniquenessAnalyser = false }, 24),
            ("one storage series step", new SpadesPathExtendOptions { UniqueLengthStep = 100000 }, 18),
            ("polisher gap 0", new SpadesPathExtendOptions { MaxPolisherGap = 0 }, 7),
            ("nonuniform variation 0.5", new SpadesPathExtendOptions { NonuniformCoverageVariation = 0.5 }, 17),
        };
        var knobChanged = knobs.ToDictionary(k => k.Name, _ => 0);
        foreach (var row in R11.ResourceRows("spades_r15c_mp_oracle.jsonl"))
        {
            var input = FromCase(row.GetProperty("case"));
            var got = ExtendSpadesPaths(input);
            var exp = row.GetProperty("expected");
            var wantC = CanonicalSorted(exp.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantS = CanonicalSorted(exp.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            foreach (var (name, options, _) in knobs)
            {
                var other = ExtendSpadesPaths(input, options);
                if (!CanonicalSorted(other.Contigs.Select(c => c.Sequence)).SequenceEqual(wantC) || !CanonicalSorted(other.Scaffolds.Select(c => c.Sequence)).SequenceEqual(wantS)) knobChanged[name]++;
            }

            string id = $"synthetic row {row.GetProperty("id").GetInt32()}";
            Assert.That(CanonicalSorted(got.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(exp.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))), id + " contigs");
            Assert.That(CanonicalSorted(got.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(exp.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!))), id + " scaffolds");
            var conj = input.PairInfo.Edges.ToDictionary(e => e.Id, e => e.Conjugate);
            string Key(IReadOnlyList<int> edges, IReadOnlyList<int> gaps)
            {
                string a = string.Join(",", edges.Select((e, i) => $"{e}:{gaps[i]}"));
                var re = edges.Reverse().Select(e => conj[e]).ToList();
                var rg = new List<int> { 0 };
                for (int i = edges.Count - 1; i > 0; i--) rg.Add(gaps[i]);
                string b = string.Join(",", re.Select((e, i) => $"{e}:{rg[i]}"));
                return string.CompareOrdinal(a, b) <= 0 ? a : b;
            }

            var wantPaths = exp.GetProperty("paths").EnumerateArray().Select(p => Key(p[0].EnumerateArray().Select(x => x.GetInt32()).ToList(), p[1].EnumerateArray().Select(x => x.GetInt32()).ToList())).OrderBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(got.Scaffolds.Select(p => Key(p.Edges, p.Gaps)).OrderBy(x => x, StringComparer.Ordinal).ToList(), Is.EqualTo(wantPaths), id + " paths (edges and gaps)");
            if (got.Scaffolds.Any(s => s.Sequence.Contains('N'))) withN++;
            multiEdge += got.Scaffolds.Count(s => s.Edges.Count > 1);
            gapPaths += got.Scaffolds.Count(s => s.Gaps.Skip(1).Any(g => g != 0));
            var mp = row.GetProperty("case").GetProperty("mp").EnumerateArray().ToList();
            if (mp.Count > 1) twoMate++;
            if (mp.Any(m => m.GetProperty("est").ValueKind != JsonValueKind.Object)) unusable++;
            if (got.UniqueEdgeStorages.Any(u => u.Edges.Count > 0)) withUnique++;
            rows++;
        }

        Assert.That(rows, Is.EqualTo(30));
        // the Python transcription run with the same knob changes (spades_pe_oracle.py launch(case, opts)) changes the output of the same number of rows
        foreach (var (name, _, expected) in knobs) Assert.That(knobChanged[name], Is.EqualTo(expected), name);
        Assert.That(withN, Is.GreaterThanOrEqualTo(15));
        Assert.That(multiEdge, Is.GreaterThanOrEqualTo(30));
        Assert.That(gapPaths, Is.GreaterThanOrEqualTo(15));
        Assert.That(unusable, Is.GreaterThanOrEqualTo(1), "a mate-pair library whose insert size could not be estimated (zero quantiles, no raw index)");
        Assert.That(twoMate, Is.GreaterThanOrEqualTo(5));
        Assert.That(withUnique, Is.GreaterThanOrEqualTo(20), "rows with a non-empty unique-edge storage");
    }

    // ------------------------------------------------------------------ hand-derived units (k = 5)
    internal const string V0 = "ACGTA", V1 = "GATCC", V2 = "TTGCA", V3 = "CAGGT", V4 = "AGCTT", V5 = "GGTAC", V6 = "CCATG", V7 = "TGACA";

    internal static PeCore.PeGraph Build(out Dictionary<string, int> id, params (string Name, string S, string E, int Len, double Cov)[] edges)
    {
        var rng = new Random(11);
        var seqs = edges.Select(e => (e.Name, e.Cov, Seq: e.S + new string(Enumerable.Range(0, e.Len - 5).Select(_ => "ACGT"[rng.Next(4)]).ToArray()) + e.E)).ToList();
        var all = seqs.SelectMany(t => new[] { (Seq: t.Seq, t.Cov), (Seq: R11.Rc(t.Seq), t.Cov) }).OrderBy(x => x.Seq, StringComparer.Ordinal).ToList();
        var idx = all.Select((x, i) => (x.Seq, i)).ToDictionary(t => t.Seq, t => t.i);
        var list = all.Select((x, i) => new SpadesGraphEdge(i, idx[R11.Rc(x.Seq)], x.Seq, x.Seq.Length - 5, x.Cov)).ToList();
        id = seqs.ToDictionary(t => t.Name, t => idx[t.Seq]);
        return new PeCore.PeGraph(new SpadesDeGraph(list));
    }

    private static PeExtend.PeLib RawLib(PeCore.PeGraph g, int mean, double deviation, params (int From, int To, int D, double W)[] points)
    {
        var est = new SpadesInsertSizeEstimate(mean, deviation, mean, 0, mean - 2 * deviation, mean + 2 * deviation, new Dictionary<int, long> { [mean] = 10 });
        // every point is stored with its conjugate point (d - length(e1) + length(e2)), as the raw index is
        var all = new List<SpadesClusteredPoint>();
        foreach (var (a, b, d, w) in points)
        {
            all.Add(new SpadesClusteredPoint(a, b, d, w, 0));
            all.Add(new SpadesClusteredPoint(g.Conj(b), g.Conj(a), d - g.Length(a) + g.Length(b), w, 0));
        }

        return new PeExtend.PeLib(g, est, 100, all, 1000, 0);
    }

    [Test]
    public void UniqueEdgeStorage_LongEdgesWithTheCoverageOfTheMedianOfTheLongEdges()
    {
        // A, B, C are long (> 2000), D is short; sorted by (coverage, length) A A' B B' C C' = 3000 3000 2500 2500 2600 2600 with coverage 30 31 100: half of 16200 is reached
        // after the third element, the analyzer takes coverages[3] (31): unique = coverage strictly within (15.5, 46.5): A and B, not the high-coverage C nor the short D
        var g = Build(out var id, ("A", V0, V1, 3000, 30), ("B", V1, V2, 2500, 31), ("C", V2, V3, 2600, 100), ("D", V3, V4, 600, 30));
        var storage = PeMate.FillUniqueEdgeStorage(g, 2000, 0.5);
        Assert.That(storage.Edges, Is.EquivalentTo(new[] { id["A"], g.Conj(id["A"]), id["B"], g.Conj(id["B"]) }));
        Assert.That(storage.MinLength, Is.EqualTo(2000));
        Assert.That(storage.IsUnique(id["C"]), Is.False);
        Assert.That(storage.IsUnique(id["D"]), Is.False);
    }

    [Test]
    public void UniqueEdgeStorage_TheCoverageBoundsAreExclusive_AndTheLengthBoundIsInclusive()
    {
        // coverage 15 (E), 30 (A and B), 45 (F): the median is 30 (index of the sorted list: 5 of 8), the bounds 15 and 45 are not unique; an edge of exactly the cutoff length is unique
        var g = Build(out var id, ("E", V0, V1, 2100, 15), ("B", V1, V2, 2500, 30), ("A", V2, V3, 3000, 30), ("F", V3, V4, 2100, 45), ("X", V4, V5, 2000, 30));
        var storage = PeMate.FillUniqueEdgeStorage(g, 2000, 0.5);
        Assert.That(storage.IsUnique(id["A"]), Is.True);
        Assert.That(storage.IsUnique(id["B"]), Is.True);
        Assert.That(storage.IsUnique(id["E"]), Is.False, "coverage 15 = 30 * (1 - 0.5) is not within the open interval");
        Assert.That(storage.IsUnique(id["F"]), Is.False, "coverage 45 = 30 * (1 + 0.5) is not within the open interval");
        Assert.That(storage.IsUnique(id["X"]), Is.True, "length 2000 >= cutoff 2000 (the median is taken over edges longer than the cutoff, the storage over edges of at least the cutoff)");
        Assert.That(storage.IsUnique(g.Conj(id["A"])), Is.True);
    }

    [Test]
    public void CoverageUniformity_TheMedianIsTheElementBeforeTheHalfLength_TheAnalyzerTakesTheNextOne()
    {
        // X (2000, coverage 10) and Y (1000, coverage 20), both strands: sorted [10 10 20 20], half of 6000 = 3000 is passed after two elements
        var g = Build(out var id, ("X", V0, V1, 2000, 10), ("Y", V1, V2, 1000, 20));
        Assert.That(PeMate.CountMedianCoverage(g, 500), Is.EqualTo(10.0), "CoverageUniformityAnalyzer: coverages[i - 1]");
        Assert.That(PeMate.CountMedianCoverage(g, 5000), Is.EqualTo(-1.0), "no edge longer than the bound");
        // near the median 10 (open interval (5, 15)): X is 4000 of 6000
        Assert.That(PeMate.UniformityFraction(g, 500, 0.5, 10.0), Is.EqualTo(4000.0 / 6000.0).Within(1e-12));
        Assert.That(PeMate.UniformityFraction(g, 5000, 0.5, 10.0), Is.EqualTo(0.0), "no long edge: 0");
        // ScaffoldingUniqueEdgeAnalyzer::SetCoverageBasedCutoff takes coverages[i] (the next element, 20): Y is within (10, 30), X (coverage 10) is not
        var storage = PeMate.FillUniqueEdgeStorage(g, 500, 0.5);
        Assert.That(storage.Edges, Is.EquivalentTo(new[] { id["Y"], g.Conj(id["Y"]) }));
    }

    private static (PeCore.PeGraph G, Dictionary<string, int> Id, PeMate.UniqueStorage Unique) Chain()
    {
        // A (3000) -> R (200) -> B (3000); A -> Z (4100) -> D (3000); A, B, D are unique (D starts 4100 after the end vertex of A, beyond twice the unique length 2000)
        var g = Build(out var id, ("A", V0, V1, 3000, 30), ("R", V1, V2, 200, 60), ("B", V2, V3, 3000, 30), ("Z", V1, V4, 4100, 30), ("D", V4, V5, 3000, 30));
        var unique = new PeMate.UniqueStorage { MinLength = 2000 };
        foreach (string n in new[] { "A", "B", "D" })
        {
            unique.Edges.Add(id[n]);
            unique.Edges.Add(g.Conj(id[n]));
        }

        return (g, id, unique);
    }

    [Test]
    public void ExtensionChooser2015_UniqueNextEdge_GapFromTheMedianDistance_AndTheBackwardCheck()
    {
        var (g, id, unique) = Chain();
        // A -> B at distance 3200 (gap 200), 5 pairs; A -> D at distance 3200 with 2 pairs: 2 * 2 = 4 > 5 is false, D is dropped
        var lib = RawLib(g, 3000, 100, (id["A"], id["B"], 3200, 5), (id["A"], id["D"], 3200, 2));
        var chooser = new PeMate.ExtensionChooser2015(g, new PeMate.PairedLibConnectionCondition(g, lib), unique, 2.0, false);
        var path = new PeCore.PePath(g);
        path.PushBack(id["A"]);
        var result = chooser.Filter(path, new List<(int, int)>());
        Assert.That(result, Is.EqualTo(new[] { (id["B"], 200) }));

        // two pairs: the absolute threshold is 2 and the weight 1 does not pass (A -> D with one pair)
        var weak = RawLib(g, 3000, 100, (id["A"], id["B"], 3200, 1));
        Assert.That(new PeMate.ExtensionChooser2015(g, new PeMate.PairedLibConnectionCondition(g, weak), unique, 2.0, false).Filter(path, new List<(int, int)>()), Is.Empty);

        // a gap below k + 10 is raised to k + 10 = 15 (gap 5)
        var close = RawLib(g, 3000, 100, (id["A"], id["B"], 3005, 4));
        Assert.That(new PeMate.ExtensionChooser2015(g, new PeMate.PairedLibConnectionCondition(g, close), unique, 2.0, false).Filter(path, new List<(int, int)>()), Is.EqualTo(new[] { (id["B"], 15) }));

        // the edges after the last unique edge of the path shorten the gap: path A R, last unique A, LengthAt(0) - length(A) = 200
        var longer = new PeCore.PePath(g);
        longer.PushBack(id["A"]);
        longer.PushBack(id["R"]);
        Assert.That(chooser.Filter(longer, new List<(int, int)>()), Is.EqualTo(new[] { (id["B"], 15) }), "gap 200 - 200 = 0, raised to 15");

        // backward check: conj(B) has a heavier alternative (another unique edge) than A: not the best continuation of both -> nothing
        var rival = RawLib(g, 3000, 100, (id["A"], id["B"], 3200, 5), (id["D"], id["B"], 3200, 9));
        Assert.That(new PeMate.ExtensionChooser2015(g, new PeMate.PairedLibConnectionCondition(g, rival), unique, 2.0, false).Filter(path, new List<(int, int)>()), Is.Empty);

        // a path without a unique edge has no continuation
        var noUnique = new PeCore.PePath(g);
        noUnique.PushBack(id["R"]);
        Assert.That(chooser.Filter(noUnique, new List<(int, int)>()), Is.Empty);
    }

    [Test]
    public void ExtensionChooser2015_TheGraphConnectedCandidateCountsTwice()
    {
        var (g, id, unique) = Chain();
        // weights: A -> B 3, A -> D 2 (as ExtensionChooser2015 sees them); B is reachable from the end of A within 2 * 2000 (through R), D is not (it starts after the 4100 of Z)
        var lib = RawLib(g, 3000, 100, (id["A"], id["B"], 3200, 3), (id["A"], id["D"], 3200, 2));
        var cond = new PeMate.PairedLibConnectionCondition(g, lib);
        var path = new PeCore.PePath(g);
        path.PushBack(id["A"]);
        // without the bonus 2 * 2 = 4 > 3 keeps the weaker candidate as well: two candidates, no unique continuation
        var plain = new PeMate.ExtensionChooser2015(g, cond, unique, 2.0, false).Filter(path, new List<(int, int)>());
        Assert.That(plain.Select(x => x.Item1), Is.EquivalentTo(new[] { id["B"], id["D"] }));
        // with the bonus B counts 6 and D (2 * 2 = 4 > 6 is false) is dropped
        var bonus = new PeMate.ExtensionChooser2015(g, cond, unique, 2.0, true).Filter(path, new List<(int, int)>());
        Assert.That(bonus, Is.EqualTo(new[] { (id["B"], 200) }));
        var connected = new PeMate.AssemblyGraphConnectionCondition(g, 4000, unique).ConnectedWith(id["A"]);
        Assert.That(connected, Is.EquivalentTo(new[] { id["B"] }), "D starts at distance 4100, the bound is exclusive for the vertex distance");
        // a bound shorter than R: no vertex but the end of A itself is reached, and no unique edge starts there
        Assert.That(new PeMate.AssemblyGraphConnectionCondition(g, 100, unique).ConnectedWith(id["A"]), Is.Empty);
        Assert.That(new PeMate.AssemblyGraphConnectionCondition(g, 4000, unique).ConnectedWith(id["R"]), Is.EquivalentTo(new[] { id["B"] }), "a non-unique edge: release SPAdes only prints its VERIFY_MSG and goes on");
    }

    [Test]
    public void UsedUniqueStorage_AUniqueEdgeIsUsedOnce_AndARepeatedPrefixMarksTheCycle()
    {
        var (g, id, unique) = Chain();
        var used = new PeMate.UsedUniqueStorage(unique, g);
        Assert.That(used.UniqueCheckEnabled, Is.True);
        var p1 = new PeCore.PePath(g);
        p1.PushBack(id["A"]);
        Assert.That(used.TryUseEdge(p1, id["R"], new PeCore.Gap(0)), Is.True, "a non-unique edge is always added");
        Assert.That(used.TryUseEdge(p1, id["B"], new PeCore.Gap(0)), Is.True);
        Assert.That(used.IsUsed(id["B"]), Is.True);
        Assert.That(used.IsUsed(g.Conj(id["B"])), Is.True, "the conjugate is used as well");
        Assert.That(used.IsUsed(id["R"]), Is.False, "only unique edges are recorded");
        var p2 = new PeCore.PePath(g);
        p2.PushBack(id["A"]);
        Assert.That(used.TryUseEdge(p2, id["B"], new PeCore.Gap(0)), Is.False, "B is unique and used by another path");
        Assert.That(p2.Size, Is.EqualTo(1));
        Assert.That(p2.IsCycle, Is.False);
        // the same path tries to use a unique edge it has used: the prefix A equals the suffix A -> cycle
        used.Insert(id["A"], p2.Id);
        Assert.That(used.TryUseEdge(p2, id["A"], new PeCore.Gap(0)), Is.False);
        Assert.That(p2.IsCycle, Is.True);
        Assert.That(new PeMate.UsedUniqueStorage(new PeMate.UniqueStorage(), g).UniqueCheckEnabled, Is.False, "an empty storage disables the check");
    }

    [Test]
    public void MatePairGapCloser_FollowsTheEdgesThatTheMatePairsOfTheLastUniqueEdgePrefer()
    {
        // A (unique) ... gap 500 ... T; between them V1 -> {X, Y} -> V5/V6 -> {X2, Y2} -> V7 (the start of T)
        var g = Build(out var id, ("A", V0, V1, 3000, 30), ("X", V1, V5, 100, 30), ("Y", V1, V6, 100, 30), ("X2", V5, V7, 50, 30), ("Y2", V6, V7, 50, 30), ("T", V7, V3, 3000, 30));
        var unique = new PeMate.UniqueStorage { MinLength = 2000 };
        foreach (string n in new[] { "A", "T" })
        {
            unique.Edges.Add(id[n]);
            unique.Edges.Add(g.Conj(id[n]));
        }

        PeCore.PePath Gapped(int gap)
        {
            var p = new PeCore.PePath(g);
            p.PushBack(id["A"]);
            p.PushBack(id["T"], new PeCore.Gap(gap, 0, 0, false));
            return p;
        }

        // 100 pairs A -> X, 10 pairs A -> Y: 100 / 100 = 1.0 > 10 / 100 * 5 = 0.5: X is chosen, then its only successor X2 (the end vertex of X has a single candidate)
        var lib = RawLib(g, 3000, 100, (id["A"], id["X"], 3000, 100), (id["A"], id["Y"], 3000, 10));
        var closer = new PeMate.MatePairGapCloser(g, 1000, lib, unique);
        var closed = closer.CloseGaps(Gapped(500));
        Assert.That(closed.Edges, Is.EqualTo(new[] { id["A"], id["X"], id["X2"], id["T"] }));
        Assert.That(closed.Gaps.Select(x => x.Value), Is.EqualTo(new[] { 0, 0, 0, 350 }), "gap 500 - (100 + 50)");
        Assert.That(closed.Gaps[3].IsFinal, Is.False);

        // no preference (100 against 30: 1.0 > 0.3 * 5 = 1.5 is false): nothing is inserted and the gap keeps its size
        var even = RawLib(g, 3000, 100, (id["A"], id["X"], 3000, 100), (id["A"], id["Y"], 3000, 30));
        var kept = new PeMate.MatePairGapCloser(g, 1000, even, unique).CloseGaps(Gapped(500));
        Assert.That(kept.Edges, Is.EqualTo(new[] { id["A"], id["T"] }));
        Assert.That(kept.Gaps[1].Value, Is.EqualTo(500));

        // a gap of at most k + 10 is left alone, and so is a final gap
        Assert.That(closer.CloseGaps(Gapped(15)).Edges, Is.EqualTo(new[] { id["A"], id["T"] }));
        var final = new PeCore.PePath(g);
        final.PushBack(id["A"]);
        final.PushBack(id["T"], new PeCore.Gap(500));
        Assert.That(closer.CloseGaps(final).Edges, Is.EqualTo(new[] { id["A"], id["T"] }));

        // the paths between the ends are longer than the bound of the polisher: nothing is closed
        Assert.That(new PeMate.MatePairGapCloser(g, 120, lib, unique).CloseGaps(Gapped(500)).Edges, Is.EqualTo(new[] { id["A"], id["T"] }));

        // a gap smaller than the inserted edges: gap 120 - 150 < k + 10 and the last inserted edge ends at the start of the target: the gap becomes 0
        var small = closer.CloseGaps(Gapped(120));
        Assert.That(small.Edges, Is.EqualTo(new[] { id["A"], id["X"], id["X2"], id["T"] }));
        Assert.That(small.Gaps[3].Value, Is.EqualTo(0));
    }

    // ------------------------------------------------------------------ path filtration (CleanPaths)
    private static string Vertex(int i)
    {
        // distinct 5-mers that are not the reverse complement of each other (an odd length is never its own reverse complement)
        const string bases = "ACGT";
        int v = i * 37 + 11;
        var c = new char[5];
        for (int j = 0; j < 5; j++) { c[j] = bases[v % 4]; v /= 4; }
        return new string(c);
    }

    [Test]
    public void PathFiltration_LengthCutoff_IsMaxOfTheRelativeAndTheAbsoluteLengthMinusK()
    {
        Assert.That(PeResolve.LengthCutoff(110, 1.3, 100, 5), Is.EqualTo(125), "max(int(1.3 * 100) - 5, 110 - 5)");
        Assert.That(PeResolve.LengthCutoff(110, 1.0, 100, 5), Is.EqualTo(105), "the absolute length wins");
        Assert.That(PeResolve.LengthCutoff(0, 0.0, 100, 5), Is.EqualTo(0), "never negative");
        Assert.That(PeResolve.LengthCutoff(85, 1.05, 100, 5), Is.EqualTo(100), "int(1.05 * 100) = 105");
        Assert.That(SpadesPathFiltration.Default, Is.EqualTo(new SpadesPathFiltration("default", 110, 1.3, 130, 4, 1.5, 140, 1.6, 2)));
        Assert.That(SpadesPathFiltration.Soft.MinCoverage, Is.EqualTo(1));
        Assert.That(SpadesPathFiltration.Hard.RelativeIsolatedCutoff, Is.EqualTo(2.0));
    }

    [Test]
    public void PathFiltration_CleanPaths_EachOfTheThreeConditions()
    {
        // the preset "default" of rna_mode.info, k = 5, read length 100: cutoffs 125 (min_length), 155 (low covered), 145 (isolated)
        var edges = new List<(string Name, string S, string E, int Len, double Cov)>();
        int vtx = 0;
        void Isolated(string name, int len, double cov) => edges.Add((name, Vertex(vtx++), Vertex(vtx++), len, cov));
        Isolated("short", 125, 50);         // length 125 <= 125: removed
        Isolated("kept", 126, 50);          // 126 > 125, coverage high: kept
        Isolated("lowcov", 150, 1.5);       // 150 <= 155 and every coverage <= 2: removed
        Isolated("lowcovKept", 150, 2.5);   // coverage above 2: kept
        Isolated("iso", 140, 3.9);          // isolated, <= 145, coverage <= 4: removed
        Isolated("isoKept", 140, 4.5);      // coverage above 4: kept
        string joinStart = Vertex(vtx++), joinMid = Vertex(vtx++), joinEnd = Vertex(vtx++);
        edges.Add(("before", joinStart, joinMid, 500, 50));
        edges.Add(("notIso", joinMid, joinEnd, 140, 3.9));       // an edge enters its start: not isolated: kept
        var g = Build(out var id, edges.ToArray());
        var paths = new PeCore.PeContainer();
        foreach (var e in edges) paths.Create(g, new[] { id[e.Name] });
        PeResolve.CleanPaths(g, paths, SpadesPathFiltration.Default, 100);
        var left = paths.Data.Select(d => d.P.At(0)).ToHashSet();
        Assert.That(left, Is.EquivalentTo(new[] { "kept", "lowcovKept", "isoKept", "before", "notIso" }.Select(n => id[n])));
        Assert.That(paths.Data.All(d => d.C.Size == 1 && d.C.At(0) == g.Conj(d.P.At(0))), Is.True, "the conjugate path goes with its path");
        Assert.That(paths.Data.Select(d => d.P.Length), Is.Ordered.Descending, "sorted by length");
        // a looser preset keeps more: soft removes the 125 edge only (cutoff 100)
        var soft = new PeCore.PeContainer();
        foreach (var e in edges) soft.Create(g, new[] { id[e.Name] });
        PeResolve.CleanPaths(g, soft, SpadesPathFiltration.Soft, 100);
        Assert.That(soft.Data.Count, Is.EqualTo(edges.Count), "soft: minimal length 100, low covered 130 / coverage 1, isolated 120 / coverage 2: nothing here is that short and weak");
    }

    [Test]
    public void PathFiltration_DefaultCleansTheFinalPaths_OtherPresetsReturnTheirCopy()
    {
        // a row of the real mate-pair corpus: the preset "default" with an absolute length above every path removes everything; "hard" leaves the result alone and returns a copy
        var row = R11.ResourceRows("spades_r15c_mp_real.jsonl").First();
        var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
        var plain = ExtendSpadesPaths(dist);
        var huge = new SpadesPathFiltration("default", 100000, 0.0, 0, 0, 0.0, 0, 0.0, 0);
        var cleaned = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { PathFiltrations = new[] { huge } });
        Assert.That(plain.Scaffolds, Is.Not.Empty);
        Assert.That(cleaned.Scaffolds, Is.Empty, "no path left: scaffolds.fasta is not written");
        Assert.That(CanonicalSorted(cleaned.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(dist.PairInfo.Assembly.Contigs)),
            "no path left: final_contigs.fasta = OutputEdgeSequences, the canonical edges of the graph (before_rr.fasta)");
        var hardOnly = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { PathFiltrations = new[] { huge with { Name = "hard" } } });
        Assert.That(hardOnly.Scaffolds.Select(x => x.Sequence), Is.EqualTo(plain.Scaffolds.Select(x => x.Sequence)));
        Assert.That(hardOnly.FilteredPaths.Keys, Is.EquivalentTo(new[] { "hard" }));
        Assert.That(hardOnly.FilteredPaths["hard"], Is.Empty);
        Assert.That(plain.FilteredPaths, Is.Empty);
    }

    [Test]
    public void PathFiltration_RealBinaryRows_FinalContigsAndScaffoldsEqual()
    {
        // spades_pe_variants_real.py: spades-core re-run on the generated config with path_cleaning_presets patched (the presets exist only in rna_mode.info); the synthetic presets isolate one condition each
        var presets = new Dictionary<string, SpadesPathFiltration>
        {
            ["filter_default"] = SpadesPathFiltration.Default,
            ["filter_hard"] = SpadesPathFiltration.Hard,
            ["filter_soft"] = SpadesPathFiltration.Soft,
            ["filter_len"] = new SpadesPathFiltration("default", 1500, 0.0, 0, 0, 0.0, 0, 0.0, 0),
            ["filter_low"] = new SpadesPathFiltration("default", 0, 0.0, 0, 0, 0.0, 2500, 0.0, 24),
            ["filter_iso"] = new SpadesPathFiltration("default", 0, 0.0, 2500, 1000, 0.0, 0, 0.0, 0),
        };
        var changed = presets.Keys.ToDictionary(k => k, _ => 0);
        int rows = 0;
        foreach (var row in R11.ResourceRows("spades_r15c_filter_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()})";
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
            var variants = row.GetProperty("variants");
            List<string> Want(string name, string what) => CanonicalSorted(variants.GetProperty(name).GetProperty(what).EnumerateArray().Select(x => x.GetString()!));
            var baseRes = ExtendSpadesPaths(dist);
            Assert.That(CanonicalSorted(baseRes.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want("base", "contigs")), id + " base contigs");
            Assert.That(CanonicalSorted(baseRes.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want("base", "scaffolds")), id + " base scaffolds");
            foreach (var (name, preset) in presets)
            {
                var res = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { PathFiltrations = new[] { preset } });
                Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want(name, "contigs")), $"{id} {name} contigs");
                Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want(name, "scaffolds")), $"{id} {name} scaffolds");
                if (!Want(name, "scaffolds").SequenceEqual(Want("base", "scaffolds")) || !Want(name, "contigs").SequenceEqual(Want("base", "contigs"))) changed[name]++;
            }

            rows++;
        }

        Assert.That(rows, Is.EqualTo(7));
        // the presets other than "default" leave the contigs alone (their cleaned copy is a separate file), the default and the three synthetic presets change some rows
        Assert.That(changed["filter_hard"] + changed["filter_soft"], Is.EqualTo(0));
        Assert.That(changed["filter_default"], Is.GreaterThanOrEqualTo(1));
        Assert.That(changed["filter_len"], Is.GreaterThanOrEqualTo(3), "LengthPathCondition");
        Assert.That(changed["filter_low"], Is.GreaterThanOrEqualTo(2), "CoveragePathCondition");
        Assert.That(changed["filter_iso"], Is.GreaterThanOrEqualTo(2), "IsolatedPathCondition");
    }

    // ------------------------------------------------------------------ API
    [Test]
    public void MateLibraries_WithoutAPairedEndLibrary_AreResolved_AndTheTypeIsValidated()
    {
        // a mate-pair library alone (SPAdes then maps the single reads of the library as well: HasOnlyMP)
        var g = Build(out _, ("A", V0, V1, 3000, 30), ("B", V1, V2, 2500, 30));
        var edges = g.Edges.Select(e => new SpadesGraphEdge(e, g.Conj(e), g.Sequence(e), g.Length(e), g.Coverage(e))).ToList();
        var mate = new SpadesLibraryPairInfo(0, true, new SpadesInsertSizeEstimate(3000, 100, 3000, 0, 2900, 3100, new Dictionary<int, long> { [3000] = 5 }), 0, 0, 0, 0, Array.Empty<SpadesRawPairedPoint>())
        { ReadLength = 100, TotalNucleotides = 1000, Type = SpadesLibraryType.HighQualityMatePairs };
        var onlyMate = new SpadesDistanceEstimationResult(new SpadesPairInfoResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), edges, 0, new[] { mate }), Array.Empty<SpadesLibraryDistances>());
        // an empty raw index and no single-read paths: every canonical edge stays a path of its own (R27a: HasOnlyMP datasets are no longer refused)
        Assert.That(CanonicalSorted(ExtendSpadesPaths(onlyMate).Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence))));

        var reads = new[] { new string('A', 60), new string('C', 60) };
        var bad = new SpadesPairedLibrary(300, 10, SpadesLibraryOrientation.ForwardReverse, null, (SpadesLibraryType)7);
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 21 }, null, null, false, 0, null, bad));
        Assert.That(new SpadesPairedLibrary(300).Type, Is.EqualTo(SpadesLibraryType.PairedEnd), "the default type of a library");
        Assert.That(new SpadesPathExtendOptions().UniqueLengthUpperBound, Is.EqualTo(2000));
        Assert.That(new SpadesPathExtendOptions().UniqueLengthLowerBound, Is.EqualTo(500));
        Assert.That(new SpadesPathExtendOptions().UniqueLengthStep, Is.EqualTo(300));
        Assert.That(new SpadesPathExtendOptions().UniqueCoverageVariation, Is.EqualTo(0.5));
        Assert.That(new SpadesPathExtendOptions().NonuniformCoverageVariation, Is.EqualTo(50));
        Assert.That(new SpadesPathExtendOptions().UniformityFractionThreshold, Is.EqualTo(0.8));
        Assert.That(new SpadesPathExtendOptions().RelativeWeightCutoff, Is.EqualTo(2.0));
        Assert.That(new SpadesPathExtendOptions().GraphConnectivityMaxEdges, Is.EqualTo(200000));
    }
}
