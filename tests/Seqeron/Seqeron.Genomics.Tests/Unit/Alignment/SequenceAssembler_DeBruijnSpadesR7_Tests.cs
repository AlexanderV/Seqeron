// ASSEMBLY-DBG-001 R7-WP1 (F700-F709) - the max-flow EC remover (mfec, last member of FinalRemoveErroneousEdges), the relative coverage component remover (rcc)
// and the complex bulge remover (cbr) of the SPAdes post simplification (opt-in options with the simplification.info defaults).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R7-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/simplification/{mf_ec_remover.hpp,relative_coverage_remover.hpp,complex_bulge_remover.hpp},
//         common/modules/simplification/dominated_set_finder.hpp (via the complex tip clipper), common/assembly_graph/dijkstra/{dijkstra_helper.hpp,length_calculator.hpp,
//         vertex_process_checker.hpp,dijkstra_algorithm.hpp}, common/assembly_graph/components/{splitters.hpp,graph_component.hpp}, common/assembly_graph/core/{observable_graph.hpp,
//         coverage.hpp,graph_iterators.hpp,action_handlers.hpp}, common/assembly_graph/graph_support/{detail_coverage.hpp,comparators.hpp,parallel_processing.hpp},
//         common/adt/queue_iterator.hpp, common/sequence/range.hpp, common/stages/simplification.cpp, common/stages/simplification_pipeline/{graph_simplification.hpp,
//         single_cell_simplification.hpp}, configs/debruijn/{simplification.info,careful_mode.info}), read as text.
// Oracle: tools/review/oracles/B10/spades_oracle.py (gen7; independent transcription with real handler dispatch for the projection of a complex bulge).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR7_Tests
{
    private static List<JsonElement> ResourceRows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static double? NullableDouble(JsonElement c, string name)
        => c.GetProperty(name).ValueKind == JsonValueKind.Null ? null : c.GetProperty(name).GetDouble();

    private static bool Has(JsonElement o, string name, out JsonElement value)
        => o.TryGetProperty(name, out value) && value.ValueKind == JsonValueKind.Object;

    private static SpadesTopologyOptions? Topology(JsonElement o, bool mfec)
    {
        if (!Has(o, "topology", out var t)) return null;
        bool hasMfec = mfec && Has(t, "mfec", out _);
        var m = hasMfec ? t.GetProperty("mfec") : default;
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
            MaxFlowEcRemover = hasMfec,
            MfecMaxEcLengthCoefficient = hasMfec ? m.GetProperty("maxEc").GetInt32() : 30,
            MfecUniquenessLength = hasMfec ? m.GetProperty("uniq").GetInt32() : 1500,
            MfecPlausibilityLength = hasMfec ? m.GetProperty("plaus").GetInt32() : 200,
        };
    }

    private static SpadesSimplificationOptions Options(JsonElement o, bool cbr = true, bool rcc = true, bool mfec = true) => new()
    {
        CorrectMismatches = o.TryGetProperty("correctMismatches", out var cm) && cm.GetBoolean(),
        Topology = Topology(o, mfec),
        RelativeCoverageEcRemover = o.GetProperty("rcec").GetBoolean(),
        RelativeCoverageEcMaxLength = o.GetProperty("rcecMaxLength").GetInt32(),
        RelativeCoverageEcRatio = o.GetProperty("rcecRatio").GetDouble(),
        ComplexTipClipper = Has(o, "ctc", out _),
        ComplexTipMaxRelativeCoverage = Has(o, "ctc", out var ct1) ? ct1.GetProperty("rel").GetDouble() : -1.0,
        ComplexTipMaxEdgeLength = Has(o, "ctc", out var ct2) ? ct2.GetProperty("maxEdge").GetInt32() : 100,
        ComplexTipCondition = Has(o, "ctc", out var ct3) ? ct3.GetProperty("cond").GetString()! : "{ tc_lb 3.5 }",
        RelativeEdgeDisconnector = Has(o, "red", out _),
        RelativeEdgeDisconnectorDiffMultiplier = Has(o, "red", out var rd1) ? rd1.GetProperty("diff").GetDouble() : 20.0,
        RelativeEdgeDisconnectorEdgeSum = Has(o, "red", out var rd2) ? rd2.GetProperty("sum").GetInt32() : 10000,
        RelativeEdgeDisconnectorUnconditionalMultiplier = Has(o, "red", out var rd3) ? rd3.GetProperty("uncond").GetDouble() : 0.0,
        RelativeCoverageComponentRemover = rcc && Has(o, "rcc", out _),
        RelativeCoverageComponentGap = Has(o, "rcc", out var rc1) ? rc1.GetProperty("gap").GetDouble() : 5.0,
        RelativeCoverageComponentLengthCoefficient = Has(o, "rcc", out var rc2) ? rc2.GetProperty("lenCoeff").GetDouble() : 2.0,
        RelativeCoverageComponentLengthWithTipsCoefficient = Has(o, "rcc", out var rc3) ? rc3.GetProperty("tipCoeff").GetDouble() : 3.0,
        RelativeCoverageComponentMaxVertexCount = Has(o, "rcc", out var rc4) ? rc4.GetProperty("maxVertex").GetInt32() : 30,
        RelativeCoverageComponentMaxEcLengthCoefficient = Has(o, "rcc", out var rc5) ? rc5.GetProperty("maxEc").GetInt32() : 30,
        RelativeCoverageComponentMaxCoverageCoefficient = Has(o, "rcc", out var rc6) ? rc6.GetProperty("maxCovCoeff").GetDouble() : 2.0,
        ComplexBulgeRemover = cbr && Has(o, "cbr", out _),
        ComplexBulgeMaxRelativeLength = Has(o, "cbr", out var cb1) ? cb1.GetProperty("maxRel").GetDouble() : 5.0,
        ComplexBulgeMaxLengthDifference = Has(o, "cbr", out var cb2) ? cb2.GetProperty("maxDiff").GetInt32() : 5,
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
        return AssembleDeBruijnSpades(reads, ks, NullableDouble(c, "ecBound"), NullableDouble(c, "meanCoverage"), c.GetProperty("careful").GetBoolean(), 0, options);
    }

    private static string[] Strings(JsonElement c, string name) => c.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    private sealed record Tally(int Rows, int Fired, int Changed, int MultiK, int Careful);

    /// <summary>Runs a corpus with everything on and with the feature under test off (the other options stay on) against the oracle.</summary>
    private static Tally RunCorpus(string resource, string kind, string feature, Func<JsonElement, SpadesSimplificationOptions> off)
    {
        int rows = 0, fired = 0, changed = 0, multiK = 0, careful = 0;
        foreach (var c in ResourceRows(resource))
        {
            var o = c.GetProperty("options");
            Assert.That(c.GetProperty("kind").GetString(), Is.EqualTo(kind));
            var got = Run(c, Options(o));
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows}");
            var noFeature = Run(c, off(o));
            Assert.That(noFeature.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNo" + feature)), $"row {rows} ({feature} off, the other options on)");
            if (c.GetProperty("fires").GetProperty(kind).GetInt32() > 0) fired++;
            if (!got.Contigs.SequenceEqual(noFeature.Contigs)) changed++;
            if (c.GetProperty("ks").GetArrayLength() > 1) multiK++;
            if (c.GetProperty("careful").GetBoolean()) careful++;
            rows++;
        }

        return new Tally(rows, fired, changed, multiK, careful);
    }

    // ---- F700-F703: complex bulge remover
    [Test]
    public void AssembleDeBruijnSpades_ComplexBulgeRemoverRows_MatchOracle()
    {
        var t = RunCorpus("spades_r7_cbr_oracle.jsonl", "cbr", "Cbr", o => Options(o, cbr: false));
        Assert.That(t.Rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(t.Fired, Is.GreaterThanOrEqualTo(60), "the oracle fires cbr in these rows");
        Assert.That(t.Changed, Is.GreaterThanOrEqualTo(50), "cbr alone changes the final contigs");
        Assert.That(t.MultiK, Is.GreaterThan(40));
        Assert.That(t.Careful, Is.GreaterThan(5));
    }

    // ---- F704-F706: relative coverage component remover
    [Test]
    public void AssembleDeBruijnSpades_RelativeCoverageComponentRemoverRows_MatchOracle()
    {
        var t = RunCorpus("spades_r7_rcc_oracle.jsonl", "rcc", "Rcc", o => Options(o, rcc: false));
        Assert.That(t.Rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(t.Fired, Is.GreaterThanOrEqualTo(20), "the oracle fires rcc in these rows");
        Assert.That(t.Changed, Is.GreaterThanOrEqualTo(15), "rcc alone changes the final contigs");
        Assert.That(t.MultiK, Is.GreaterThan(30));
    }

    // ---- F707-F709: max-flow EC remover
    [Test]
    public void AssembleDeBruijnSpades_MaxFlowEcRemoverRows_MatchOracle()
    {
        var t = RunCorpus("spades_r7_mfec_oracle.jsonl", "mfec", "Mfec", o => Options(o, mfec: false));
        Assert.That(t.Rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(t.Fired, Is.GreaterThanOrEqualTo(50), "the oracle fires mfec in these rows");
        Assert.That(t.Changed, Is.GreaterThanOrEqualTo(40), "mfec alone changes the final contigs");
        Assert.That(t.MultiK, Is.GreaterThan(30));
    }

    [Test]
    public void AssembleDeBruijnSpades_R7Options_DefaultsAreTheSimplificationInfoValues()
    {
        var o = new SpadesSimplificationOptions();
        Assert.That((o.RelativeCoverageComponentRemover, o.RelativeCoverageComponentGap, o.RelativeCoverageComponentLengthCoefficient,
            o.RelativeCoverageComponentLengthWithTipsCoefficient, o.RelativeCoverageComponentMaxVertexCount, o.RelativeCoverageComponentMaxEcLengthCoefficient,
            o.RelativeCoverageComponentMaxCoverageCoefficient),
            Is.EqualTo((false, 5.0, 2.0, 3.0, 30, 30, 2.0)), "rcc: enabled false, coverage_gap 5, max_length_coeff 2.0, max_length_with_tips_coeff 3.0, max_vertex_cnt 30, max_ec_length_coefficient 30, max_coverage_coeff 2.0");
        Assert.That((o.ComplexBulgeRemover, o.ComplexBulgeMaxRelativeLength, o.ComplexBulgeMaxLengthDifference), Is.EqualTo((false, 5.0, 5)),
            "cbr: enabled false, max_relative_length 5., max_length_difference 5");
        var t = new SpadesTopologyOptions();
        Assert.That((t.MaxFlowEcRemover, t.MfecMaxEcLengthCoefficient, t.MfecUniquenessLength, t.MfecPlausibilityLength), Is.EqualTo((false, 30, 1500, 200)),
            "mfec: enabled false, max_ec_length_coefficient 30, uniqueness_length 1500, plausibility_length 200");
    }

    [Test]
    public void AssembleDeBruijnSpades_R7Options_Validation()
    {
        var reads = TwoAlleleReads(1);
        void Run(SpadesSimplificationOptions o, params int[] ks) => _ = AssembleDeBruijnSpades(reads, ks, 0.0, 0.0, false, 0, o);
        // RelativeCovComponentFinder: VERIFY(math::gr(min_coverage_gap, 1.)), VERIFY(tip_allowing_length_bound >= length_bound)
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { RelativeCoverageComponentRemover = true, RelativeCoverageComponentGap = 1.0 }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { RelativeCoverageComponentRemover = true, RelativeCoverageComponentLengthCoefficient = 4.0, RelativeCoverageComponentLengthWithTipsCoefficient = 2.0 }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { RelativeCoverageComponentRemover = true, RelativeCoverageComponentMaxVertexCount = -1 }, 15));
        Assert.DoesNotThrow(() => Run(new SpadesSimplificationOptions { RelativeCoverageComponentRemover = true, RelativeCoverageComponentMaxCoverageCoefficient = -1.0 }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { ComplexBulgeRemover = true, ComplexBulgeMaxRelativeLength = -1.0 }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { ComplexBulgeRemover = true, ComplexBulgeMaxLengthDifference = -1 }, 15));
        Assert.DoesNotThrow(() => Run(new SpadesSimplificationOptions { ComplexBulgeRemover = true, ComplexBulgeMaxRelativeLength = 0.0 }, 15));
        // MaxFlowECRemover constructor: VERIFY(uniqueness_length >= plausibility_length), VERIFY(plausibility_length > max_ec_length) with max_ec_length = k + coefficient
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecUniquenessLength = 100, MfecPlausibilityLength = 200 } }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecMaxEcLengthCoefficient = 190 } }, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecUniquenessLength = -1 } }, 15));
        // the check concerns the last k (the only one with the topology block)
        Assert.DoesNotThrow(() => Run(new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecMaxEcLengthCoefficient = 180 } }, 11));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new SpadesSimplificationOptions { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecMaxEcLengthCoefficient = 180 } }, 11, 25));
        // disabled by default: invalid values are not looked at
        Assert.DoesNotThrow(() => Run(new SpadesSimplificationOptions { RelativeCoverageComponentGap = 0.5, ComplexBulgeMaxLengthDifference = -1 }, 15));
    }

    // Four haplotypes of a 230 base genome that differ in two clusters of SNPs (positions 100/104/108): windows of 40 bases every 3 bases, alternately forward and reverse strand,
    // k = 15, ec bound 0, mean coverage 0. The values are those of the independent oracle (spades_oracle.py, python 3, hand-built case seed 69).
    private static readonly string[] Haplotypes =
    [
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTGTCACAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTGTCTCAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTCTCACAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTCTCTCAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
    ];

    private static readonly string[] ExpectedWithoutCbr =
    [
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATT",
        "ATCAATCTGATTCTCACAGAACGCAGCG",
        "ATCAATCTGATTCTCTCAGAACGCAGCG",
        "ATCAATCTGATTGTCACAGAACGCAGCG",
        "ATCAATCTGATTGTCTCAGAACGCAGCG",
        "CAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGAC",
        "CGAATCAATCTGATTCTC",
        "CGAATCAATCTGATTGTC",
        "TATCGCTGCGTTCTGAGA",
        "TATCGCTGCGTTCTGTGA",
    ];

    private static readonly string[] ExpectedWithCbr =
    [
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTGTCTCAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGAC",
    ];

    private static List<string> HaplotypeReads()
    {
        var reads = new List<string>();
        foreach (string h in Haplotypes)
            for (int i = 0; i + 40 <= h.Length; i += 3)
                reads.Add((i / 3) % 2 == 0 ? h.Substring(i, 40) : Rc(h.Substring(i, 40)));
        return reads;
    }

    [Test]
    public void AssembleDeBruijnSpades_ComplexBulgeRemover_ProjectsFourHaplotypesOntoOnePath()
    {
        // the simple bulge remover cannot resolve the complex bubble (ten contigs remain); cbr projects it onto the skeleton tree (the best covered alternatives)
        // and the post simplification compresses the result into one contig
        var reads = HaplotypeReads();
        Assert.That(reads.Count, Is.EqualTo(256));
        var plain = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false });
        Assert.That(plain.Contigs.ToArray(), Is.EqualTo(ExpectedWithoutCbr));
        var withCbr = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false, ComplexBulgeRemover = true });
        Assert.That(withCbr.Contigs.ToArray(), Is.EqualTo(ExpectedWithCbr));
        Assert.That(withCbr.Contigs.Count, Is.EqualTo(1));
        Assert.That(withCbr.LongestContig, Is.EqualTo(229));
        // the contig is the haplotype 1 (the alternative with both alleles of the second cluster) up to the last (k+1)-mer
        Assert.That(Haplotypes[1], Does.StartWith(withCbr.Contigs[0]));
        // a search length that cannot hold the component (k * 0.5) leaves the graph alone
        var tooShort = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false, ComplexBulgeRemover = true, ComplexBulgeMaxRelativeLength = 0.5 });
        Assert.That(tooShort.Contigs.ToArray(), Is.EqualTo(ExpectedWithoutCbr));
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>Two-allele reads (clean) for the option validation tests.</summary>
    private static List<string> TwoAlleleReads(int seed)
    {
        var rng = new Random(seed);
        string g0 = new(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < 200; i++)
        {
            string r = g0.Substring(rng.Next(0, g0.Length - 50 + 1), 50);
            reads.Add(rng.Next(2) == 0 ? r : Rc(r));
        }

        return reads;
    }
}
