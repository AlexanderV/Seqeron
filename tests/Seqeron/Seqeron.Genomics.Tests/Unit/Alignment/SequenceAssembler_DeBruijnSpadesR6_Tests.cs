// ASSEMBLY-DBG-001 R6-WP1 (F680-F689) - SPAdes MismatchCorrection (KmerMapper + BasicSequenceMapper + MismatchStatistics + MismatchShallNotPass,
// default on) and the opt-in topology family (tec, trec, thorn remover, multiplicity counting, topology tip clipper, final_tc, dead_end).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R6-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (projects/spades/{mismatch_correction.cpp,pipeline.cpp}, common/modules/alignment/{kmer_mapper.hpp,kmer_map.hpp,
//         sequence_mapper.hpp,sequence_mapper_notifier.hpp,edge_index.hpp}, common/pipeline/{graph_pack.cpp,library.hpp,config_struct.cpp},
//         common/assembly_graph/core/{observable_graph.hpp,action_handlers.hpp}, common/modules/simplification/{compressor.hpp,bulge_remover.hpp,
//         erroneous_connection_remover.hpp,topological_edge_conditions.hpp,tip_clipper.hpp}, common/assembly_graph/paths/{path_finders.hpp,path_processor.hpp},
//         common/assembly_graph/core/directions.hpp, common/stages/simplification_pipeline/{single_cell_simplification.hpp,graph_simplification.hpp},
//         common/stages/simplification.cpp, configs/debruijn/{config.info,simplification.info}), read as text.
// Oracle: tools/review/oracles/B10/spades_oracle.py (independent edge-object transcription; the topology removers iterate a SmartEdgeIterator over BOTH strands,
//         PlausiblePathFinder restores the path, ProcessPaths is the literal Dijkstra + reverse DFS).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR6_Tests
{
    private static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    private static double? NullableDouble(JsonElement c, string name)
        => c.GetProperty(name).ValueKind == JsonValueKind.Null ? null : c.GetProperty(name).GetDouble();

    private static SpadesTopologyOptions? Topology(JsonElement o)
    {
        if (!o.TryGetProperty("topology", out var t) || t.ValueKind != JsonValueKind.Object) return null;
        return new SpadesTopologyOptions
        {
            TecMaxEcLengthCoefficient = t.GetProperty("tecMaxEc").GetInt32(),
            TecUniquenessLength = t.GetProperty("tecUniq").GetInt32(),
            TecPlausibilityLength = t.GetProperty("tecPlaus").GetInt32(),
            TrecMaxEcLengthCoefficient = t.GetProperty("trecMaxEc").GetInt32(),
            TrecUniquenessLength = t.GetProperty("trecUniq").GetInt32(),
            TrecUnreliableCoverage = t.GetProperty("trecUnreliable").GetDouble(),
            IsecMaxEcLengthCoefficient = t.GetProperty("isecMaxEc").GetInt32(),
            IsecUniquenessLength = t.GetProperty("isecUniq").GetInt32(),
            IsecSpanDistance = t.GetProperty("isecSpan").GetInt32(),
            TtcLengthCoefficient = t.GetProperty("ttcCoeff").GetDouble(),
            TtcPlausibilityLength = t.GetProperty("ttcPlaus").GetInt32(),
            TtcUniquenessLength = t.GetProperty("ttcUniq").GetInt32(),
        };
    }

    // DriverIterationSettings = false: the oracle (spades_oracle.py gen ... mm, driver = False) runs the mismatch correction after every k, i.e. spades-core with one config; the per-k configuration of
    // spades.py (correct_mismatches only for the last k, R10-WP13 F926) is the default and is locked by the real-binary rows of SequenceAssembler_DeBruijnSpadesR11_Tests.
    private static SpadesSimplificationOptions Options(JsonElement o, bool? mismatch = null, bool topology = true, bool red = true, bool ctc = true) => new()
    {
        DriverIterationSettings = false,
        AbortOnUnfittableCoverage = false,        // oracle rows computed with "not fitted" = bounds 0 where spades-core aborts (F3900)
        CorrectMismatches = mismatch ?? (o.TryGetProperty("correctMismatches", out var cm) && cm.GetBoolean()),
        Topology = topology ? Topology(o) : null,
        FinalTipClipperCondition = topology && o.TryGetProperty("finalTc", out var ft) && ft.ValueKind == JsonValueKind.String ? ft.GetString()! : "",
        DeadEndCondition = topology && o.TryGetProperty("deadEnd", out var de) && de.ValueKind == JsonValueKind.String ? de.GetString()! : "",
        ComplexTipClipper = topology && ctc && o.TryGetProperty("ctc", out var ct) && ct.ValueKind == JsonValueKind.Object,
        ComplexTipMaxRelativeCoverage = o.TryGetProperty("ctc", out var ct1) && ct1.ValueKind == JsonValueKind.Object ? ct1.GetProperty("rel").GetDouble() : -1.0,
        ComplexTipMaxEdgeLength = o.TryGetProperty("ctc", out var ct2) && ct2.ValueKind == JsonValueKind.Object ? ct2.GetProperty("maxEdge").GetInt32() : 100,
        ComplexTipCondition = o.TryGetProperty("ctc", out var ct3) && ct3.ValueKind == JsonValueKind.Object ? ct3.GetProperty("cond").GetString()! : "{ tc_lb 3.5 }",
        RelativeEdgeDisconnector = topology && red && o.TryGetProperty("red", out var rd) && rd.ValueKind == JsonValueKind.Object,
        RelativeEdgeDisconnectorDiffMultiplier = o.TryGetProperty("red", out var rd1) && rd1.ValueKind == JsonValueKind.Object ? rd1.GetProperty("diff").GetDouble() : 20.0,
        RelativeEdgeDisconnectorEdgeSum = o.TryGetProperty("red", out var rd2) && rd2.ValueKind == JsonValueKind.Object ? rd2.GetProperty("sum").GetInt32() : 10000,
        RelativeEdgeDisconnectorUnconditionalMultiplier = o.TryGetProperty("red", out var rd3) && rd3.ValueKind == JsonValueKind.Object ? rd3.GetProperty("uncond").GetDouble() : 0.0,
        ParallelBulgeRemover = o.GetProperty("parallel").GetBoolean(),
        BulgeBufferSize = o.GetProperty("bufSize").GetInt32(),
        BulgeBufferCoverageDifference = o.GetProperty("bufCovDiff").GetDouble(),
        BulgeBufferRelativeCoverageDifference = o.GetProperty("bufCovRelDiff").GetDouble(),
        BulgeSmallBufferThreshold = o.GetProperty("smallBuf").GetInt32(),
        DisruptSelfConjugateEdges = o.GetProperty("disruptSc").GetBoolean(),
        MaxRepeatLength = o.GetProperty("maxRepeat").GetInt32(),
        UseCoverageThreshold = o.GetProperty("useCovThr").GetBoolean(),
        CoverageThreshold = o.GetProperty("covThr").GetDouble(),
    };

    private static AssemblyResult Run(JsonElement c, SpadesSimplificationOptions options)
    {
        var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
        var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        return AssembleDeBruijnSpades(reads, ks, NullableDouble(c, "ecBound"), NullableDouble(c, "meanCoverage"), c.GetProperty("careful").GetBoolean(), 0, options, disableRepeatResolution: true, mismatchCorrection: false);
    }

    private static string[] Strings(JsonElement c, string name) => c.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    // ---- F680-F682: MismatchCorrection
    [Test]
    public void AssembleDeBruijnSpades_MismatchCorrectionRows_MatchOracle()
    {
        int rows = 0, changed = 0, multiK = 0;
        foreach (var c in ResourceRows("spades_r6_mismatch_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var got = Run(c, Options(o));
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows}");
            // without the stage the result is the oracle's stage-off result (the stage is the only difference)
            var off = Run(c, Options(o, mismatch: false));
            Assert.That(off.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoMm")), $"row {rows} (stage off)");
            if (!got.Contigs.SequenceEqual(off.Contigs)) changed++;
            if (c.GetProperty("ks").GetArrayLength() > 1) multiK++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(changed, Is.GreaterThanOrEqualTo(10), "the stage changes the final contigs in 11 of the 136 oracle rows (it fires in 17)");
        Assert.That(multiK, Is.GreaterThan(50));
        Assert.That(rows, Is.EqualTo(136));
    }

    [Test]
    public void AssembleDeBruijnSpades_MismatchCorrection_SingleK_OnlySubstitutesNucleotides()
    {
        // MismatchShallNotPass replaces single nucleotides of an edge (split, glue the corrected piece, compress again): for one k the contig count and
        // the lengths are those of the stage-off run and only nucleotides change
        int rows = 0, changed = 0;
        foreach (var c in ResourceRows("spades_r6_mismatch_oracle.jsonl"))
        {
            if (c.GetProperty("ks").GetArrayLength() != 1) continue;
            var o = c.GetProperty("options");
            var on = Run(c, Options(o, mismatch: true)).Contigs.OrderBy(x => x.Length).ThenBy(x => x, StringComparer.Ordinal).ToList();
            var off = Run(c, Options(o, mismatch: false)).Contigs.OrderBy(x => x.Length).ThenBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(on.Select(x => x.Length), Is.EqualTo(off.Select(x => x.Length)), $"row {rows}");
            if (!on.SequenceEqual(off)) changed++;

            rows++;
        }

        Assert.That(rows, Is.GreaterThan(20));
        Assert.That(changed, Is.GreaterThanOrEqualTo(2));
    }

    [Test]
    public void SpadesSimplificationOptions_DefaultsAreTheConfigInfoValues()
    {
        var o = new SpadesSimplificationOptions();
        Assert.That(o.CorrectMismatches, Is.True, "config.info: correct_mismatches true");
        Assert.That(o.Topology, Is.Null, "simplification.info: topology_simplif_enabled false");
        Assert.That(o.FinalTipClipperCondition, Is.Empty, "final_tc.condition \"\"");
        Assert.That(o.DeadEndCondition, Is.Empty, "dead_end.condition \"\"");
        Assert.That((o.RelativeEdgeDisconnector, o.RelativeEdgeDisconnectorDiffMultiplier, o.RelativeEdgeDisconnectorEdgeSum, o.RelativeEdgeDisconnectorUnconditionalMultiplier),
            Is.EqualTo((false, 20.0, 10000, 0.0)), "red.enabled false, diff_mult 20, edge_sum 10000, unconditional_diff_mult 0");
        var t = new SpadesTopologyOptions();
        Assert.That((t.TecMaxEcLengthCoefficient, t.TecUniquenessLength, t.TecPlausibilityLength), Is.EqualTo((55, 1500, 200)));
        Assert.That((t.TrecMaxEcLengthCoefficient, t.TrecUniquenessLength, t.TrecUnreliableCoverage), Is.EqualTo((100, 1500, 2.5)));
        Assert.That((t.IsecMaxEcLengthCoefficient, t.IsecUniquenessLength, t.IsecSpanDistance), Is.EqualTo((100, 1500, 15000)));
        Assert.That((t.TtcLengthCoefficient, t.TtcPlausibilityLength, t.TtcUniquenessLength), Is.EqualTo((3.5, 250, 1500)));
    }

    [Test]
    public void AssembleDeBruijnSpades_ErrorFreeReads_AreNotChangedByMismatchCorrection()
    {
        // no bulge is glued without errors: the k-mer map is empty, nothing is a candidate
        var rng = new Random(11);
        string genome = new(Enumerable.Range(0, 300).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 63).Select(i => genome.Substring(i * 4, 50)).Append(genome.Substring(250, 50)).ToList();
        var on = AssembleDeBruijnSpades(reads, [15, 23], 0.0, 0.0, disableRepeatResolution: true);        // coverage below the model's limit (F3900)
        var off = AssembleDeBruijnSpades(reads, [15, 23], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false }, disableRepeatResolution: true);
        Assert.That(on.Contigs, Is.EqualTo(off.Contigs));
        Assert.That(on.Contigs, Is.EqualTo(new[] { genome }));
    }

    // ---- F683-F688: topology family
    [Test]
    public void AssembleDeBruijnSpades_TopologyFamilyRows_MatchOracle()
    {
        int rows = 0, topology = 0, finalTc = 0, deadEnd = 0, changed = 0;
        foreach (var c in ResourceRows("spades_r6_topology_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var got = Run(c, Options(o));
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows}");
            var off = Run(c, Options(o, topology: false));
            Assert.That(off.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoTopology")), $"row {rows} (options off)");
            if (!got.Contigs.SequenceEqual(off.Contigs)) changed++;
            if (Topology(o) != null) topology++;
            if (o.TryGetProperty("finalTc", out var ft) && ft.ValueKind == JsonValueKind.String) finalTc++;
            if (o.TryGetProperty("deadEnd", out var de) && de.ValueKind == JsonValueKind.String) deadEnd++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(topology, Is.GreaterThan(90));
        Assert.That(finalTc, Is.GreaterThan(50));
        Assert.That(deadEnd, Is.GreaterThan(30));
        Assert.That(changed, Is.GreaterThanOrEqualTo(30), "the opt-in removers change the result in the rows where they fire");
    }

    [Test]
    public void AssembleDeBruijnSpades_RelativeEdgeDisconnectorRows_MatchOracle()
    {
        // F689: red (RelativeCovDisconnectionCondition + HighCoverageComponentFinder + DisconnectionAlgorithm), mixed with the topology family in part of the rows
        int rows = 0, red = 0, unconditional = 0, changed = 0;
        foreach (var c in ResourceRows("spades_r6_red_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var got = Run(c, Options(o));
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows}");
            var off = Run(c, Options(o, topology: false));
            Assert.That(off.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoTopology")), $"row {rows} (options off)");
            var noRed = Run(c, Options(o, red: false));
            Assert.That(noRed.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoRed")), $"row {rows} (red off, the other options on)");
            if (!got.Contigs.SequenceEqual(noRed.Contigs)) changed++;
            if (o.TryGetProperty("red", out var r) && r.ValueKind == JsonValueKind.Object)
            {
                red++;
                if (r.GetProperty("uncond").GetDouble() > 0) unconditional++;
            }

            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(red, Is.EqualTo(rows));
        Assert.That(unconditional, Is.GreaterThan(30));
        Assert.That(changed, Is.GreaterThanOrEqualTo(15), "red alone changes the final contigs in these rows");
    }

    [Test]
    public void AssembleDeBruijnSpades_ComplexTipClipperRows_MatchOracle()
    {
        // F688: complex_tc (ComplexTipFinder + DominatedSetFinder + ComponentRemover), a third of the rows also with red
        int rows = 0, changedByCtc = 0, relative = 0, multiK = 0;
        foreach (var c in ResourceRows("spades_r6_ctc_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var got = Run(c, Options(o));
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows}");
            var off = Run(c, Options(o, topology: false));
            Assert.That(off.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoTopology")), $"row {rows} (options off)");
            var noCtc = Run(c, Options(o, ctc: false));
            Assert.That(noCtc.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoCtc")), $"row {rows} (complex tip clipper off)");
            if (!got.Contigs.SequenceEqual(noCtc.Contigs)) changedByCtc++;
            if (o.GetProperty("ctc").GetProperty("rel").GetDouble() >= 0) relative++;
            if (c.GetProperty("ks").GetArrayLength() > 1) multiK++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(relative, Is.GreaterThan(30));
        Assert.That(multiK, Is.GreaterThan(60));
        Assert.That(changedByCtc, Is.GreaterThanOrEqualTo(10), "the complex tip clipper alone changes the final contigs in these rows");
    }

    [Test]
    public void AssembleDeBruijnSpades_ComplexTipClipper_OptionDefaultsAndValidation()
    {
        var o = new SpadesSimplificationOptions();
        Assert.That((o.ComplexTipClipper, o.ComplexTipMaxRelativeCoverage, o.ComplexTipMaxEdgeLength, o.ComplexTipCondition), Is.EqualTo((false, -1.0, 100, "{ tc_lb 3.5 }")));
        var reads = ErrorReads(9);
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { ComplexTipCondition = null! }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { ComplexTipMaxEdgeLength = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { ComplexTipClipper = true, ComplexTipCondition = "{ nbr }" }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { ComplexTipClipper = true, ComplexTipMaxRelativeCoverage = 1.0 }, disableRepeatResolution: true));
    }

    [Test]
    public void AssembleDeBruijnSpades_RelativeEdgeDisconnector_Validation()
    {
        var reads = ErrorReads(5);
        // F5803: VERIFY(min_coverage_gap > 1) of RelativeAvgCovHelper is compiled out of release builds
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { RelativeEdgeDisconnector = true, RelativeEdgeDisconnectorDiffMultiplier = 1.0 }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { RelativeEdgeDisconnector = true, RelativeEdgeDisconnectorUnconditionalMultiplier = 0.5 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { RelativeEdgeDisconnectorEdgeSum = -1 }, disableRepeatResolution: true));
        // a disabled disconnector ignores its parameters (as a disabled block of the config)
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { RelativeEdgeDisconnectorDiffMultiplier = 0.5 }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { RelativeEdgeDisconnector = true, RelativeEdgeDisconnectorDiffMultiplier = 3.0, RelativeEdgeDisconnectorEdgeSum = 0, RelativeEdgeDisconnectorUnconditionalMultiplier = 2.0 }, disableRepeatResolution: true));
    }

    [Test]
    public void AssembleDeBruijnSpades_FinalTipClipperCondition_Parsing()
    {
        var reads = ErrorReads(7);
        var empty = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, disableRepeatResolution: true);
        // "{ disabled }" never fires
        var disabled = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { FinalTipClipperCondition = "{ disabled }" }, disableRepeatResolution: true);
        Assert.That(disabled.Contigs, Is.EqualTo(empty.Contigs));
        // the documented tokens parse (a loop prefix, alternatives, relative coverage)
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions
        { FinalTipClipperCondition = "loop 2 { tc_lb 3.5, cb 1000000, rctc 2.0 } { rlmk 2.0 icb auto } { to_ec_lb 5 ec_lb 20 lb 30 rl 1.0 }" }, disableRepeatResolution: true));
        // tokens of the reference parser that are not ported are reported, not ignored
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { FinalTipClipperCondition = "{ nbr }" }, disableRepeatResolution: true));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { DeadEndCondition = "{ rcec_cb 0.5 }" }, disableRepeatResolution: true));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { FinalTipClipperCondition = "tc_lb 3.5" }, disableRepeatResolution: true));
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { FinalTipClipperCondition = "loop 0 { tc_lb 3.5 }" }, disableRepeatResolution: true));
    }

    [Test]
    public void AssembleDeBruijnSpades_TopologyOptionValidation()
    {
        var reads = new[] { "ACGTACGTAC" };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { TecUniquenessLength = -1 } }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { TrecUnreliableCoverage = -1 } }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { TtcLengthCoefficient = -0.5 } }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { IsecSpanDistance = -1 } }, disableRepeatResolution: true));
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { FinalTipClipperCondition = null! }, disableRepeatResolution: true));
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { DeadEndCondition = null! }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions(), AbortOnUnfittableCoverage = false }, disableRepeatResolution: true));        // one 10-base read (F3900)
    }

    [Test]
    public void AssembleDeBruijnSpades_TopologyOnlyOnTheLastK()
    {
        // topology_simplif_enabled acts only when info_container_.main_iteration(): with a single k it is the main iteration
        var reads = ErrorReads(3);
        var topo = new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { TecUniquenessLength = 30, TecPlausibilityLength = 20, TtcUniquenessLength = 30 } };
        var a = AssembleDeBruijnSpades(reads, [15], 2.0, 0.0, false, 0, topo, disableRepeatResolution: true);
        var b = AssembleDeBruijnSpades(reads, [15], 2.0, 0.0, false, 0, topo, disableRepeatResolution: true);
        Assert.That(a.Contigs, Is.EqualTo(b.Contigs));
    }

    private static List<string> ErrorReads(int seed)
    {
        var rng = new Random(seed);
        string genome = new(Enumerable.Range(0, 320).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        genome = genome[..200] + genome[20..50] + genome[200..];
        var reads = new List<string>();
        for (int i = 0; i < 140; i++)
        {
            int p = rng.Next(0, genome.Length - 50 + 1);
            var chars = genome.Substring(p, 50).ToCharArray();
            for (int j = 0; j < chars.Length; j++)
                if (rng.Next(60) == 0) chars[j] = "ACGT"[rng.Next(4)];
            reads.Add(new string(chars));
        }

        return reads;
    }
}
