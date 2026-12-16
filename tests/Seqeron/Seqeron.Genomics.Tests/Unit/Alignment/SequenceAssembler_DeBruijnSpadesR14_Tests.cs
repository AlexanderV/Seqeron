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
    [Test]
    public void PathExtend_RealBinaryRows_FinalContigsAndScaffoldsEqual()
    {
        int rows = 0, withGaps = 0, resolved = 0, twoLibraries = 0;
        foreach (var row in R11.ResourceRows("spades_r14_pe_real.jsonl"))
        {
            var res = Run(row);
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()} #{row.GetProperty("mode").GetString()})";
            var want = CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
            var wantScaffolds = CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!));
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(want), id + " contigs.fasta");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(wantScaffolds), id + " scaffolds.fasta");
            Assert.That(res.Contigs.Select(c => c.Sequence.Length), Is.EqualTo(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!.Length)), id + " contig order by length");
            var before = row.GetProperty("beforeRr").GetArrayLength();
            if (res.Scaffolds.Any(s => s.Sequence.Contains('N'))) withGaps++;
            if (res.Contigs.Count < before) resolved++;
            if (row.GetProperty("libs").GetArrayLength() > 1) twoLibraries++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(24));
        Assert.That(withGaps, Is.GreaterThanOrEqualTo(8), "rows whose scaffolds hold a stretch of N");
        Assert.That(resolved, Is.GreaterThanOrEqualTo(10), "rows where repeat resolution joined edges (fewer contigs than before_rr)");
        Assert.That(twoLibraries, Is.GreaterThanOrEqualTo(3));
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
            if (mode == "rr" && id % 2 == 1) continue;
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
        Assert.That(rows, Is.GreaterThanOrEqualTo(24));
        Assert.That(scaffolded, Is.GreaterThanOrEqualTo(4), "rows with gap-joined paths");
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
    public void PathExtend_NoScaffolding_HasNoGapsAndNoLoopTraversal()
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
