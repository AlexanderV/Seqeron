// ASSEMBLY-DBG-001 R14 (F1120-F1159) - SPAdes RepeatResolution / PathExtend for paired-end libraries on top of the DistanceEstimation indices
// (SimpleExtender over the clustered index, ScaffoldingPathExtender over the scaffolding index with SSW / Hamming gap fixing, loop-resolving extender, Deduplicate, OverlapRemover, PathPolisher, LoopTraverser,
// scaffold output and the broken-scaffold contigs).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R14 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/path_extend/{pipeline/{launcher.cpp,extenders_logic.cpp,launch_support.*},path_extender.hpp,path_extenders.cpp,loop_detector.cpp,pe_utils.hpp,
//         extension_chooser.hpp,weight_counter.hpp,ideal_pair_info.hpp,paired_library.hpp,pe_resolver.cpp,overlap_remover.*,path_deduplicator.hpp,loop_traverser.*,gap_analyzer.*,overlap_analysis.hpp,
//         scaffolder2015/path_polisher.*}, common/assembly_graph/{paths/bidirectional_path*.*,paths/path_processor.hpp,paths/bidirectional_path_io/*,dijkstra/*,graph_support/scaff_supplementary.*},
//         projects/spades/{repeat_resolving,contig_output_stage}.cpp, ext/src/ssw/{ssw.c,ssw_cpp.cpp}, configs/debruijn/{pe_params.info,config.info}), read as text.
// Oracles: tools/review/oracles/B10/spades_pe_oracle.py + spades_ssw_oracle.py (independent transcription; spades_r14_pe_oracle.jsonl = the random graphs of the DistanceEstimation oracle corpus,
//          spades_r14_ssw_oracle.jsonl = random alignment pairs) and the real spades 3.15.5 binary (`spades.py --only-assembler`: final contigs.fasta and scaffolds.fasta; spades_r14_pe_real.jsonl, spades_r13_de_real.jsonl).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR14_Tests
{
    private static string Canonical(string s)
    {
        string r = new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());
        return string.CompareOrdinal(s, r) <= 0 ? s : r;
    }

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static SpadesPathExtendResult Run(JsonElement row)
        => AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });

    // ------------------------------------------------------------------ the stage on the graphs / reads of the real binary
    private static SpadesDistanceEstimationResult Distances(JsonElement row)
        => AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });

    /// <summary>
    /// The result of the DistanceEstimation stage with the edge ids of the real binary (<c>edgeOrder</c> = [id, sequence] of the canonical edges of <c>assembly_graph_after_simplification.gfa</c>, the conjugate has id + 1):
    /// SPAdes breaks the ties of PathExtend by its own ids (canonical strand of a pair, order of equal-length paths) and the edge numbering of the port differs from it (declared deviation).
    /// </summary>
    private static SpadesDistanceEstimationResult WithSpadesEdgeIds(SpadesDistanceEstimationResult d, JsonElement edgeOrder)
    {
        var bySeq = d.PairInfo.Edges.ToDictionary(e => e.Sequence);
        var map = new Dictionary<int, int>();
        var edges = new List<SpadesGraphEdge>();
        foreach (var p in edgeOrder.EnumerateArray())
        {
            int id = p[0].GetInt32();
            string seq = p[1].GetString()!;
            var a = bySeq[seq];
            var b = bySeq[R11.Rc(seq)];
            if (a.Id == b.Id)
            {
                map[a.Id] = id;
                edges.Add(a with { Id = id, Conjugate = id });
                continue;
            }

            map[a.Id] = id;
            map[b.Id] = id + 1;
            edges.Add(a with { Id = id, Conjugate = id + 1 });
            edges.Add(b with { Id = id + 1, Conjugate = id });
        }

        Assert.That(edges, Has.Count.EqualTo(d.PairInfo.Edges.Count), "the graph of the port has the edges of the real graph");
        SpadesClusteredPoint[] Remap(IReadOnlyList<SpadesClusteredPoint> pts) => pts.Select(p => p with { First = map[p.First], Second = map[p.Second] }).ToArray();
        return d with
        {
            PairInfo = d.PairInfo with { Edges = edges },
            Libraries = d.Libraries.Select(l => l with { Clustered = Remap(l.Clustered), Scaffolding = Remap(l.Scaffolding) }).ToList(),
        };
    }

    [Test]
    public void PathExtend_RealBinaryRows_FinalContigsAndScaffoldsEqual()
    {
        int rows = 0, withGaps = 0, resolved = 0, twoLibraries = 0, loops = 0, portIdsEqual = 0, sortedIdsEqual = 0;
        foreach (var row in R11.ResourceRows("spades_r14_pe_real.jsonl"))
        {
            var dist = Distances(row);
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()} #{row.GetProperty("mode").GetString()})";
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantScaffolds = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            var res = ExtendSpadesPaths(WithSpadesEdgeIds(dist, row.GetProperty("edgeOrder")));
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(want), id + " contigs.fasta (SPAdes edge ids)");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(wantScaffolds), id + " scaffolds.fasta (SPAdes edge ids)");
            Assert.That(res.Contigs.Select(c => c.Sequence.Length), Is.EqualTo(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!.Length)), id + " contig order by length");
            // F1220: the default numbering of the port is the one of spades-core, so the real ids are not needed (F1124 / F1129 deviation gone)
            var own = ExtendSpadesPaths(dist);
            if (CanonicalSorted(own.Contigs.Select(c => c.Sequence)).SequenceEqual(want) && CanonicalSorted(own.Scaffolds.Select(c => c.Sequence)).SequenceEqual(wantScaffolds)) portIdsEqual++;
            var sortedDist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false,
                new SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.SortedSequence });
            var sorted = ExtendSpadesPaths(sortedDist);
            if (CanonicalSorted(sorted.Contigs.Select(c => c.Sequence)).SequenceEqual(want) && CanonicalSorted(sorted.Scaffolds.Select(c => c.Sequence)).SequenceEqual(wantScaffolds)) sortedIdsEqual++;
            if (res.Scaffolds.Any(s => s.Sequence.Contains('N'))) withGaps++;
            if (res.Contigs.Count < row.GetProperty("beforeRr").GetArrayLength()) resolved++;
            if (row.GetProperty("libs").GetArrayLength() > 1) twoLibraries++;
            if (row.GetProperty("mode").GetString() == "tan") loops++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(30));
        Assert.That(withGaps, Is.GreaterThanOrEqualTo(8), "rows whose scaffolds hold a stretch of N");
        Assert.That(resolved, Is.GreaterThanOrEqualTo(10), "rows where repeat resolution joined edges (fewer contigs than before_rr)");
        Assert.That(twoLibraries, Is.GreaterThanOrEqualTo(3));
        Assert.That(loops, Is.GreaterThanOrEqualTo(8), "tandem repeat rows (short loops resolved by paired info and coverage)");
        Assert.That(portIdsEqual, Is.EqualTo(rows), "rows equal with the default edge ids (the numbering of spades-core)");
        // the earlier numbering (an explicit mode) differs only where SPAdes breaks ties by its ids (31/33 rows, F1124)
        Assert.That(sortedIdsEqual, Is.GreaterThanOrEqualTo(rows - 3).And.LessThan(rows), "rows equal with the SortedSequence numbering");
    }

    [Test]
    public void PathExtend_RealBinaryRows_WithTheDefaultEdgeNumbering_NeedNoRemapping()
    {
        // F1160 / F1220: the default numbering is the one of spades-core, so the ties of PathExtend are broken by the same ids: the tandem rows (loops) and every third other row equal the real files
        int rows = 0, equal = 0;
        foreach (var row in R11.ResourceRows("spades_r14_pe_real.jsonl").Where(r => r.GetProperty("mode").GetString() == "tan" || r.GetProperty("id").GetInt32() % 3 == 0))
        {
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantScaffolds = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            if (CanonicalSorted(res.Contigs.Select(c => c.Sequence)).SequenceEqual(want) && CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)).SequenceEqual(wantScaffolds)) equal++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(15));
        Assert.That(equal, Is.EqualTo(rows));
    }

    [Test]
    public void PathExtend_RealBinaryRowsOfTheDistanceEstimationCorpus_FinalContigsEqual()
    {
        int rows = 0, differ = 0, scaffolded = 0;
        var report = new List<string>();
        foreach (var row in R11.ResourceRows("spades_r13_de_real.jsonl"))
        {
            string mode = row.GetProperty("mode").GetString()!;
            int id = row.GetProperty("id").GetInt32();
            int modulus = mode switch { "rr" => 5, "ins" => 3, _ => 2 };
            if (id % modulus != 0) continue;
            var res = Run(row);
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            rows++;
            if (!CanonicalSorted(res.Contigs.Select(c => c.Sequence)).SequenceEqual(want))
            {
                differ++;
                report.Add($"row {id} ({mode}): got [{string.Join(",", res.Contigs.Select(x => x.Sequence.Length))}] want [{string.Join(",", want.Select(x => x.Length))}]");
            }

            if (res.Scaffolds.Any(s => s.Sequence.Contains('N')) || res.Scaffolds.Any(s => s.Edges.Count > 1 && s.Gaps.Skip(1).Any(g => g != 0))) scaffolded++;
        }

        Assert.That(differ, Is.Zero, string.Join("\n", report));
        Assert.That(rows, Is.GreaterThanOrEqualTo(10));
        Assert.That(scaffolded, Is.GreaterThanOrEqualTo(3), "rows with gap-joined paths");
    }

    // ------------------------------------------------------------------ PathExtend alone, on the indices of the DistanceEstimation oracle (random graphs)
    private static SpadesDistanceEstimationResult FromCase(JsonElement c)
    {
        var seqs = c.GetProperty("seqs").EnumerateArray().Select(x => x.GetString()!).ToList();
        var cov = c.GetProperty("covs").EnumerateArray().Select(x => x.GetDouble()).ToList();
        int k = c.GetProperty("k").GetInt32();
        var index = seqs.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i);
        var flanks = c.TryGetProperty("flanks", out var fl) && fl.ValueKind == JsonValueKind.Array ? fl.EnumerateArray().Select(x => (double?)x.GetDouble()).ToList() : null;
        var edges = seqs.Select((s, i) => new SpadesGraphEdge(i, index[R11.Rc(s)], s, s.Length - k, cov[i]) { FlankingCoverage = flanks?[i] }).ToList();
        var pairLibs = new List<SpadesLibraryPairInfo>();
        var dist = new List<SpadesLibraryDistances>();
        int li = 0;
        foreach (var l in c.GetProperty("libs").EnumerateArray())
        {
            var e = l.GetProperty("est");
            var d = e.GetProperty("dist").EnumerateArray().ToDictionary(p => p[0].GetInt32(), p => p[1].GetInt64());
            var est = new SpadesInsertSizeEstimate(e.GetProperty("mean").GetDouble(), e.GetProperty("deviation").GetDouble(), 0, 0, e.GetProperty("left").GetDouble(), e.GetProperty("right").GetDouble(), d);
            pairLibs.Add(new SpadesLibraryPairInfo(li, true, est, 0, 0, 0, 0, Array.Empty<SpadesRawPairedPoint>())
            {
                ReadLength = l.GetProperty("readLength").GetInt32(),
                TotalNucleotides = l.GetProperty("nucl").GetInt64(),
            });
            SpadesClusteredPoint[] Pts(string name) => l.GetProperty(name).EnumerateArray().Select(p => new SpadesClusteredPoint(p[0].GetInt32(), p[1].GetInt32(), p[2].GetDouble(), p[3].GetDouble(), p[4].GetDouble())).ToArray();
            dist.Add(new SpadesLibraryDistances(li, Pts("clustered"), Pts("scaffolding"), 0, 0, 0, 0, Array.Empty<(int, int)>(), 0));
            li++;
        }

        var pair = new SpadesPairInfoResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), edges, 0, pairLibs);
        return new SpadesDistanceEstimationResult(pair, dist);
    }

    [Test]
    public void PathExtend_OracleRows_EqualPythonTranscription()
    {
        int rows = 0, withN = 0, resolvedPaths = 0, gapPaths = 0;
        foreach (var row in R11.ResourceRows("spades_r14_pe_oracle.jsonl"))
        {
            var input = FromCase(row.GetProperty("case"));
            var got = ExtendSpadesPaths(input);
            var exp = row.GetProperty("expected");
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
            resolvedPaths += got.Scaffolds.Count(s => s.Edges.Count > 1);
            gapPaths += got.Scaffolds.Count(s => s.Gaps.Skip(1).Any(g => g != 0));
            rows++;
        }

        Assert.That(rows, Is.EqualTo(40));
        Assert.That(withN, Is.GreaterThanOrEqualTo(6), "rows with N-filled gaps");
        Assert.That(resolvedPaths, Is.GreaterThanOrEqualTo(40), "multi-edge paths");
        Assert.That(gapPaths, Is.GreaterThanOrEqualTo(8), "paths with a non-zero gap (scaffolding / loop traversal / polisher)");
    }

    // ------------------------------------------------------------------ SSW local alignment (ext/src/ssw)
    [Test]
    public void Ssw_RandomPairs_EqualPythonTranscription()
    {
        int rows = 0, aligned = 0;
        foreach (var row in R11.ResourceRows("spades_r14_ssw_oracle.jsonl"))
        {
            var a = SpadesSsw.Align(row.GetProperty("query").GetString()!, row.GetProperty("ref").GetString()!);
            var e = row.GetProperty("expected");
            string id = $"pair {row.GetProperty("id").GetInt32()}";
            if (e.ValueKind == JsonValueKind.Null)
            {
                Assert.That(a, Is.Null, id);
            }
            else
            {
                Assert.That(a, Is.Not.Null, id);
                Assert.That((a!.Value.Score, a.Value.QueryBegin, a.Value.QueryEnd, a.Value.RefBegin, a.Value.RefEnd, a.Value.Matches),
                    Is.EqualTo((e.GetProperty("score").GetInt32(), e.GetProperty("query_begin").GetInt32(), e.GetProperty("query_end").GetInt32(), e.GetProperty("ref_begin").GetInt32(),
                        e.GetProperty("ref_end").GetInt32(), e.GetProperty("matches").GetInt32())), id);
                aligned++;
            }

            rows++;
        }

        Assert.That(rows, Is.EqualTo(400));
        Assert.That(aligned, Is.GreaterThanOrEqualTo(300));
    }

    [TestCase("ACGTACGTAC", "ACGTACGTAC", 10, 0, 9, 0, 9, 10)]
    [TestCase("TTTTTACGGTCAGT", "ACGGTCAGTCCCCC", 9, 5, 13, 0, 8, 9)]
    [TestCase("GGGACGTTTTTGGG", "ACGTAAAAAGGG", 4, 3, 6, 0, 3, 4)]
    public void Ssw_Known(string query, string reference, int score, int qb, int qe, int rb, int re, int matches)
    {
        var a = SpadesSsw.Align(query, reference);
        Assert.That(a, Is.Not.Null);
        Assert.That((a!.Value.Score, a.Value.QueryBegin, a.Value.QueryEnd, a.Value.RefBegin, a.Value.RefEnd, a.Value.Matches), Is.EqualTo((score, qb, qe, rb, re, matches)));
    }

    [Test]
    public void Ssw_NoSimilarity_ReturnsNull()
    {
        Assert.That(SpadesSsw.Align("AAAA", "CCCC"), Is.Null);
        Assert.That(SpadesSsw.Align("", "ACGT"), Is.Null);
        Assert.That(SpadesSsw.Align("ACGT", ""), Is.Null);
    }

    // ------------------------------------------------------------------ gap analyzers
    private static PeCore.PeGraph Graph(params string[] seqs)
    {
        int k = 5;
        var all = seqs.SelectMany(s => new[] { s, R11.Rc(s) }).Distinct().OrderBy(s => s, StringComparer.Ordinal).ToList();
        var idx = all.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i);
        var edges = all.Select((s, i) => new SpadesGraphEdge(i, idx[R11.Rc(s)], s, s.Length - k, 10.0)).ToList();
        return new PeCore.PeGraph(new SpadesDeGraph(edges));
    }

    [Test]
    public void HammingGapAnalyzer_FindsThePlantedOverlap_ShortestSixIsNotPreferred()
    {
        // left ends with 12 bases that start the right edge
        string core = "ACGTTGCAGTCA";
        string left = "GATTACAGGCTAGGATC" + core, right = core + "TTGACCGATAGGCA";
        var g = Graph(left, right);
        int l = g.Edges.First(e => g.Sequence(e) == left), r = g.Edges.First(e => g.Sequence(e) == right);
        var h = new SpadesGapAnalyzers.HammingGapAnalyzer(g, 0.7, 6, 200);
        var fixedGap = h.FixGap(l, r, -10);
        Assert.That(fixedGap, Is.Not.Null);
        Assert.That(fixedGap!.Value.Estimated, Is.EqualTo(-12));
        Assert.That((fixedGap.Value.LeftTrim, fixedGap.Value.RightTrim), Is.EqualTo((0u, 0u)));
        // no overlap at all: identity of every window below 0.7 -> invalid description
        string unrelated = "TTTTTTTTTTTTTTTTTTTTTTT";
        var g2 = Graph(left, unrelated);
        int l2 = g2.Edges.First(e => g2.Sequence(e) == left), r2 = g2.Edges.First(e => g2.Sequence(e) == unrelated);
        Assert.That(new SpadesGapAnalyzers.HammingGapAnalyzer(g2, 0.7, 6, 200).FixGap(l2, r2, 10), Is.Null);
    }

    private const string LeftFlank = "GATTACAGGCTAGGATCCTTAGGACTTAGCTAGG", OverlapCore = "ACGTTGCAGTCATGCCAGTA", RightFlank = "CTTAGGACCATAGGATCCGATTTGCA";

    [TestCase("exact", 0, -20)]
    [TestCase("substitution", 1, -20)]
    [TestCase("insertion", 2, -21)]
    [TestCase("deletion", 3, -19)]
    public void LaGapAnalyzer_FindsTheOverlap_OfTheLocalAlignment(string name, int variant, int expectedOverlap)
    {
        // hand-derived: the optimal local alignment spans the whole planted overlap (score 20 / 16 / 16 / 15 beats any exact part of 10), identity 20/20, 19/20, 20/21, 19/19 >= 0.9;
        // the aligned reference span is the estimated overlap and nothing has to be trimmed on either edge
        string core = OverlapCore;
        string rightCore = variant switch
        {
            1 => core[..10] + (core[10] == 'A' ? 'C' : 'A') + core[11..],
            2 => core[..10] + "T" + core[10..],
            3 => core[..10] + core[11..],
            _ => core,
        };
        string left = LeftFlank + core, right = rightCore + RightFlank;
        var g = Graph(left, right);
        int l = g.Edges.First(e => g.Sequence(e) == left), r = g.Edges.First(e => g.Sequence(e) == right);
        var la = new SpadesGapAnalyzers.LaGapAnalyzer(g, 10, 0.5, 5);
        var fixedGap = la.FixGap(l, r, -20);
        Assert.That(fixedGap, Is.Not.Null, name);
        Assert.That(fixedGap!.Value, Is.EqualTo((expectedOverlap, 0u, 0u)), name);
    }

    [Test]
    public void LaGapAnalyzer_RejectsLowIdentityAndNoOverlap()
    {
        string lowIdentity = new(OverlapCore.Select((c, i) => i % 3 == 0 ? (c == 'A' ? 'C' : 'A') : c).ToArray());
        foreach (string right in new[] { lowIdentity + RightFlank, RightFlank + RightFlank })
        {
            string left = LeftFlank + OverlapCore;
            var g = Graph(left, right);
            int l = g.Edges.First(e => g.Sequence(e) == left), r = g.Edges.First(e => g.Sequence(e) == right);
            Assert.That(new SpadesGapAnalyzers.LaGapAnalyzer(g, 10, 0.5, 5).FixGap(l, r, -20), Is.Null);
        }
    }

    [Test]
    public void CompositeGapAnalyzer_FarGapsPass_NegativeGapWithoutOverlapIsRejected_NearGapGetsTheArtificialGap()
    {
        string left = "GATTACAGGCTAGGATCGGATCC", right = "TTGACCGATAGGCATTGACCA";
        var g = Graph(left, right);
        int l = g.Edges.First(e => g.Sequence(e) == left), r = g.Edges.First(e => g.Sequence(e) == right);
        var comp = new SpadesGapAnalyzers.CompositeGapAnalyzer(new List<SpadesGapAnalyzers.IGapAnalyzer> { new SpadesGapAnalyzers.HammingGapAnalyzer(g, 0.7, 6, 200) }, 20, -60, 10);
        Assert.That(comp.FixGap(l, r, 500), Is.EqualTo((500, 0u, 0u)), "estimated gap above may_overlap_threshold is kept");
        Assert.That(comp.FixGap(l, r, 3), Is.EqualTo((10, 0u, 0u)), "no overlap found: max(gap, artificial_gap)");
        Assert.That(comp.FixGap(l, r, -100), Is.Null, "estimated overlap below must_overlap_threshold");
    }

    // ------------------------------------------------------------------ PathPolisher / DijkstraGapCloser (no real or random row exercises it: hand-derived)
    private static string Mid(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    /// <summary>Edges v_s + random middle + v_e of the given k-mer length (k = 5: length = 5 + |middle|); both strands.</summary>
    private static PeCore.PeGraph Bubbles(out Dictionary<string, int> id, params (string Name, string S, string E, int Len)[] edges)
    {
        var rng = new Random(7);
        var seqs = edges.Select(e => (e.Name, Seq: e.S + Mid(rng, e.Len - 5) + e.E)).ToList();
        var all = seqs.SelectMany(t => new[] { t.Seq, R11.Rc(t.Seq) }).OrderBy(x => x, StringComparer.Ordinal).ToList();
        var idx = all.Select((x, i) => (x, i)).ToDictionary(t => t.x, t => t.i);
        var list = all.Select((x, i) => new SpadesGraphEdge(i, idx[R11.Rc(x)], x, x.Length - 5, 10.0)).ToList();
        id = seqs.ToDictionary(t => t.Name, t => idx[t.Seq]);
        return new PeCore.PeGraph(new SpadesDeGraph(list));
    }

    private static PeCore.PePath GappedPath(PeCore.PeGraph g, int first, int second, int gap)
    {
        var p = new PeCore.PePath(g);
        p.PushBack(first);
        p.PushBack(second, new PeCore.Gap(gap, 0, 0, false));
        return p;
    }

    private const string V0 = "ACGTA", V1 = "GATCC", V2 = "TTGCA", V3 = "CAGGT", V4 = "AGCTT", V5 = "GGTAC";

    [Test]
    public void DijkstraGapCloser_UniquePath_ClosesTheGapWithTheGraphEdges()
    {
        var g = Bubbles(out var id, ("A", V0, V1, 50), ("B", V1, V2, 40), ("C", V2, V3, 60));
        var closed = new PeResolve.DijkstraGapCloser(g, 1000).CloseGaps(GappedPath(g, id["A"], id["C"], 100));
        Assert.That(closed.Edges, Is.EqualTo(new[] { id["A"], id["B"], id["C"] }));
        Assert.That(closed.Gaps.Select(x => x.Value), Is.EqualTo(new[] { 0, 0, 0 }));
        // a final gap is left alone
        var finalGap = new PeCore.PePath(g);
        finalGap.PushBack(id["A"]);
        finalGap.PushBack(id["C"], new PeCore.Gap(100));
        Assert.That(new PeResolve.DijkstraGapCloser(g, 1000).CloseGaps(finalGap).Edges, Is.EqualTo(new[] { id["A"], id["C"] }));
        // beyond the bound of the polisher nothing is closed
        Assert.That(new PeResolve.DijkstraGapCloser(g, 30).CloseGaps(GappedPath(g, id["A"], id["C"], 100)).Edges, Is.EqualTo(new[] { id["A"], id["C"] }));
    }

    [Test]
    public void DijkstraGapCloser_Bubble_KeepsTheGap_CommonPrefixIsInserted_BridgeEdgeIsInserted()
    {
        // A -> {B1, B2} -> C: two paths, no common prefix, no edge of 300+ in all of them: the gap stays
        var g = Bubbles(out var id, ("A", V0, V1, 50), ("B1", V1, V2, 20), ("B2", V1, V2, 25), ("C", V2, V3, 60));
        var kept = new PeResolve.DijkstraGapCloser(g, 1000).CloseGaps(GappedPath(g, id["A"], id["C"], 100));
        Assert.That(kept.Edges, Is.EqualTo(new[] { id["A"], id["C"] }));
        Assert.That(kept.Gaps[1].Value, Is.EqualTo(100));

        // A -> P -> {B1, B2} -> C: the common prefix P is inserted, the gap after it is max(k + 10, shortest rest) = max(15, 20)
        var g2 = Bubbles(out var id2, ("A", V0, V1, 50), ("P", V1, V4, 30), ("B1", V4, V2, 20), ("B2", V4, V2, 25), ("C", V2, V3, 60));
        var prefix = new PeResolve.DijkstraGapCloser(g2, 1000).CloseGaps(GappedPath(g2, id2["A"], id2["C"], 100));
        Assert.That(prefix.Edges, Is.EqualTo(new[] { id2["A"], id2["P"], id2["C"] }));
        Assert.That(prefix.Gaps[1].Value, Is.EqualTo(0));
        Assert.That(prefix.Gaps[2].Value, Is.EqualTo(20));
        Assert.That(prefix.Gaps[2].IsFinal, Is.False);

        // A -> {X1, X2} -> D (400) -> {Y1, Y2} -> C: the bridge D is inserted with the shortest flanks (20 and 30), at least k + 10
        var g3 = Bubbles(out var id3, ("A", V0, V1, 50), ("X1", V1, V4, 20), ("X2", V1, V4, 25), ("D", V4, V5, 400), ("Y1", V5, V2, 30), ("Y2", V5, V2, 35), ("C", V2, V3, 60));
        var bridged = new PeResolve.DijkstraGapCloser(g3, 1000).CloseGaps(GappedPath(g3, id3["A"], id3["C"], 100));
        Assert.That(bridged.Edges, Is.EqualTo(new[] { id3["A"], id3["D"], id3["C"] }));
        Assert.That(bridged.Gaps.Select(x => x.Value), Is.EqualTo(new[] { 0, 20, 30 }));
    }

    // ------------------------------------------------------------------ API
    [Test]
    public void ExtendSpadesPaths_Guards_AndEmptyInputs()
    {
        Assert.Throws<ArgumentNullException>(() => ExtendSpadesPaths(null!));
        var empty = AssembleDeBruijnSpadesPathExtend(Array.Empty<string>(), new[] { 21 }, new[] { new SpadesPairedLibrary(300, 10) });
        Assert.That(empty.Contigs, Is.Empty);
        Assert.That(empty.Scaffolds, Is.Empty);
    }

    [Test]
    public void PathExtend_NoScaffolding_HasNoGaps_OnTheCoverageGapRows()
    {
        foreach (var row in R11.ResourceRows("spades_r14_pe_real.jsonl").Where(r => r.GetProperty("mode").GetString() == "gap").Take(4))
        {
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true }, null, null,
                new SpadesPathExtendOptions { Scaffolding = false });
            Assert.That(res.Scaffolds.All(s => !s.Sequence.Contains('N')), Is.True);
            Assert.That(res.Scaffolds.All(s => s.Gaps.All(g => g == 0)), Is.True);
        }
    }

    [Test]
    public void PathExtend_ScaffoldingFindsTheOverlapOfAGappedGenome()
    {
        // the first gap row of the real corpus: scaffolding joins two contigs that overlap by less than k; without it they stay apart
        var row = R11.ResourceRows("spades_r14_pe_real.jsonl").First(r => r.GetProperty("mode").GetString() == "gap" && r.GetProperty("scaffolds").EnumerateArray().Any(x => x.GetString()!.Contains('N')));
        var withScaffolding = Run(row);
        var without = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true }, null, null,
            new SpadesPathExtendOptions { Scaffolding = false });
        Assert.That(withScaffolding.Scaffolds.Count, Is.LessThan(without.Scaffolds.Count));
        Assert.That(withScaffolding.Scaffolds.Any(s => s.Sequence.Contains('N')), Is.True);
        Assert.That(withScaffolding.Contigs.Count, Is.GreaterThanOrEqualTo(withScaffolding.Scaffolds.Count));
    }
}
