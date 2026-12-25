// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R30a (F2700-F2709) - SPAdes: coverage-model arithmetic, vertex ids, corrector / assembly inputs after BayesHammer, amb_de, scaffold graph.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R30a); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (kmer_coverage_model.cpp, construction.cpp PHMCoverageFiller, coverage_hash_map_builder.hpp, graph_core.hpp / id_distributor.cpp, compressor.hpp,
//         correction_stage.py, hammer_tools.cpp, pair_info_filters.hpp AmbiguousPairInfoChecker, pair_info_improver.hpp, scaffold_graph{,_constructor,_visualizer}.cpp), Boost.Math 1.83 (erf.hpp, zeta.hpp), read as text.
// Oracle: the apt spades 3.15.5 binary (tools/review/oracles/B10/spades_r30a_*_real.py, spades_edgeids_real.py with GAPS=1) and boost::math itself (spades_r30a_boost_vectors.cpp).

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR30a_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> sequences) => sequences.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static int[] Ints(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetInt32()).ToArray();

    private static SpadesPairedLibrary Mates(int start, int count, double insert, SpadesLibraryType type = SpadesLibraryType.PairedEnd)
        => new(insert, 10, type == SpadesLibraryType.PairedEnd ? SpadesLibraryOrientation.ForwardReverse : SpadesLibraryOrientation.ReverseForward, Type: type)
        {
            Pairs = Enumerable.Range(0, count).Select(i => (start + i, start + count + i)).ToList(),
        };

    [Test]
    public void BeforeRr_RealBinaryRows_FormerMisses_AreEqual()
    {
        // the 8 rows of the 795-run corpus that differed (F2700 palindromes counted twice, F2701 valley in the last bin, F2702 Boost arithmetic) and a paired row that needs the Debian NLopt rule
        var rows = R11.ResourceRows("spades_r30a_beforerr_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(9));
        foreach (var row in rows)
        {
            var reads = Strings(row, "reads");
            var ks = row.TryGetProperty("ks", out _) ? Ints(row, "ks") : new[] { row.GetProperty("k").GetInt32() };
            var library = row.TryGetProperty("paired", out var insert) ? Mates(0, reads.Count / 2, insert.GetDouble()) : null;
            var options = row.TryGetProperty("system27", out _) ? new SpadesSimplificationOptions { CorrectMismatches = true, CoverageModelStopRule = SpadesNloptStopRule.System27 } : null;
            var got = AssembleDeBruijnSpades(reads, ks, options: options, pairedLibrary: library, disableRepeatResolution: true).Contigs;
            Assert.That(CanonicalSorted(got), Is.EqualTo(CanonicalSorted(Strings(row, "before_rr"))), $"seed {row.GetProperty("seed")}");
        }
    }

    [Test]
    public void CorrectedCareful_RealBinaryRows_ContigsAreEqual()
    {
        // spades.py --careful -1 -2 -s with BayesHammer: the corrector reads the input dataset (F2703), spades-core the N-padded corrected reads (F2704)
        var rows = R11.ResourceRows("spades_r30a_careful_hammer_real.jsonl");
        Assert.That(rows.Count(r => !Strings(r, "contigs").SequenceEqual(Strings(r, "core_contigs"))), Is.GreaterThanOrEqualTo(5), "corpus guard: rows changed by the corrector");
        Assert.That(rows.Count(r => r.GetProperty("insert").ValueKind != JsonValueKind.Null), Is.GreaterThanOrEqualTo(4), "corpus guard: rows with 5'-trimmed reads");
        foreach (var row in rows)
        {
            var library = new SpadesPairedLibrary(row.GetProperty("ins").GetDouble(), 10);
            var got = AssembleDeBruijnSpadesCorrectedPaired(Strings(row, "left"), Strings(row, "lq"), Strings(row, "right"), Strings(row, "rq"), Ints(row, "k"), library,
                Strings(row, "single"), Strings(row, "sq"), careful: true).Contigs;
            Assert.That(CanonicalSorted(got), Is.EqualTo(CanonicalSorted(Strings(row, "contigs"))), $"seed {row.GetProperty("seed")}");

            if (row.GetProperty("insert").ValueKind == JsonValueKind.Null) continue;
            var corrected = CorrectReadsBayesHammer(Strings(row, "left"), Strings(row, "lq"), Strings(row, "right"), Strings(row, "rq"), Strings(row, "single"), Strings(row, "sq"));
            var reads = corrected.PaddedLeftReads.Concat(corrected.PaddedRightReads).Concat(corrected.PaddedSingleReads).ToList();
            int pairs = corrected.LeftReads.Count;
            var info = AssembleDeBruijnSpadesPairInfo(reads, Ints(row, "k"), new[] { library with
            {
                Pairs = Enumerable.Range(0, pairs).Select(i => (i, pairs + i)).ToList(), SingleReadIndices = Enumerable.Range(2 * pairs, reads.Count - 2 * pairs).ToList(),
            } }, careful: true);
            var estimate = info.Libraries[0].Estimate!;
            Assert.That(estimate.Mean, Is.EqualTo(row.GetProperty("insert")[0].GetDouble()).Within(5e-4), $"seed {row.GetProperty("seed")}: insert size of the log");
            Assert.That(estimate.Deviation, Is.EqualTo(row.GetProperty("insert")[1].GetDouble()).Within(5e-4), $"seed {row.GetProperty("seed")}: deviation of the log");
        }
    }

    [Test]
    public void AmbiguousPairInfoFilter_RealBinaryRows_ContigsAndScaffoldsEqualWithTheSwitchOnAndOff()
    {
        var rows = R11.ResourceRows("spades_r30a_ambde_real.jsonl");
        Assert.That(rows.Count(r => !CanonicalSorted(Strings(r, "contigs_on")).SequenceEqual(CanonicalSorted(Strings(r, "contigs_off")))), Is.GreaterThanOrEqualTo(8), "corpus guard: the switch changes the result");
        foreach (var row in rows)
        {
            var left = Strings(row, "r1");
            var reads = left.Concat(Strings(row, "r2")).ToList();
            var libraries = new[] { Mates(0, left.Count, row.GetProperty("ins").GetDouble()) };
            foreach (bool on in new[] { true, false })
            {
                var got = AssembleDeBruijnSpadesPathExtend(reads, Ints(row, "k"), libraries, distanceOptions: new SpadesDistanceEstimationOptions { AmbiguousPairInfoFilter = on });
                string suffix = on ? "on" : "off";
                Assert.That(CanonicalSorted(got.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(Strings(row, "contigs_" + suffix))), $"seed {row.GetProperty("seed")} {suffix}: contigs");
                Assert.That(CanonicalSorted(got.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(Strings(row, "scaffolds_" + suffix))), $"seed {row.GetProperty("seed")} {suffix}: scaffolds");
            }
        }
    }

    [Test]
    public void ScaffoldGraph_RealBinaryRows_DataAndDotFilesAreEqual()
    {
        // paired-end, two libraries, high-quality mate pairs (unique-edge storage filled) and use_graph_connectivity
        var rows = R11.ResourceRows("spades_r30a_scaffgraph_real.jsonl");
        Assert.That(rows.Count(r => r.GetProperty("libs").GetArrayLength() == 2), Is.GreaterThanOrEqualTo(5), "corpus guard: two libraries");
        Assert.That(rows.Count(r => r.GetProperty("conn").GetBoolean()), Is.GreaterThanOrEqualTo(3), "corpus guard: graph connectivity");
        foreach (var row in rows)
        {
            var reads = new List<string>();
            var libraries = new List<SpadesPairedLibrary>();
            foreach (var library in row.GetProperty("libs").EnumerateArray())
            {
                var left = Strings(library, "r1");
                libraries.Add(Mates(reads.Count, left.Count, library.GetProperty("ins").GetDouble(),
                    library.TryGetProperty("type", out _) ? SpadesLibraryType.HighQualityMatePairs : SpadesLibraryType.PairedEnd));
                reads.AddRange(left);
                reads.AddRange(Strings(library, "r2"));
            }

            var options = row.TryGetProperty("system27", out var s) && s.GetBoolean() ? new SpadesSimplificationOptions { CorrectMismatches = true, CoverageModelStopRule = SpadesNloptStopRule.System27 } : null;
            var got = AssembleDeBruijnSpadesPathExtend(reads, Ints(row, "k"), libraries, options: options,
                pathExtendOptions: new SpadesPathExtendOptions { ScaffoldGraph = new SpadesScaffoldGraphOptions { UseGraphConnectivity = row.GetProperty("conn").GetBoolean() } });
            Assert.That(got.ScaffoldGraph, Is.Not.Null, $"seed {row.GetProperty("seed")}");
            Assert.That(got.ScaffoldGraph!.ToData(), Is.EqualTo(row.GetProperty("data").GetString()), $"seed {row.GetProperty("seed")}: scaffold_graph.data");
            Assert.That(got.ScaffoldGraph.ToDot(), Is.EqualTo(row.GetProperty("dot").GetString()), $"seed {row.GetProperty("seed")}: scaffold_graph_single.dot");
        }
    }

    [Test]
    public void VertexIdOrder_RealBinaryGapRows_FinalEdgeIdsEqualTheGfaSegmentIds()
    {
        // several merges of one CompressAllVertices after the gap closer: the vertex ids decide which merge allocates its edge ids first (F2707)
        var rows = R11.ResourceRows("spades_r30a_edgeids_gaps_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(9));
        foreach (var row in rows)
        {
            var real = row.GetProperty("real").EnumerateArray().Select(x => (Id: x[0].GetInt32(), Seq: Canonical(x[1].GetString()!))).OrderBy(x => x.Id).ToList();
            var port = SpadesFinalEdgeIds(R11.Reads(row), R11.Ks(row), R11.Libraries(row)).Select(e => (e.Id, Seq: Canonical(e.Seq))).OrderBy(x => x.Id).ToList();
            Assert.That(port, Is.EqualTo(real), $"row {row.GetProperty("id")}");
        }
    }

    private static T Boost<T>(string name) where T : Delegate
        => typeof(SequenceAssembler).GetNestedType("SpadesBoostMath", BindingFlags.NonPublic)!.GetMethod(name)!.CreateDelegate<T>();

    private static double D(ulong bits) => BitConverter.UInt64BitsToDouble(bits);

    [Test]
    public void ComplexBulgeRemover_RealBinaryRows_ContigsEqualWithTheSwitchOnAndOff()
    {
        // real spades.py with cbr.enabled: the rows where the remover changes before_rr (spades_r30a_cbr_real.py)
        var rows = R11.ResourceRows("spades_r30a_cbr_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(17));
        foreach (var row in rows)
        {
            foreach (bool on in new[] { false, true })
            {
                var options = new SpadesSimplificationOptions
                {
                    ComplexBulgeRemover = on,
                    ComplexBulgeMaxRelativeLength = row.GetProperty("maxRel").GetDouble(),
                    ComplexBulgeMaxLengthDifference = row.GetProperty("maxDiff").GetInt32(),
                };
                var got = AssembleDeBruijnSpades(Strings(row, "reads"), Ints(row, "ks"), options: options, disableRepeatResolution: true, mismatchCorrection: false).Contigs;
                Assert.That(CanonicalSorted(got), Is.EqualTo(CanonicalSorted(Strings(row, on ? "on" : "off"))), $"row {row.GetProperty("id")}, cbr {on}");
            }
        }
    }

    [Test]
    public void Erfc_EqualsBoostBitForBit()
    {
        // 19 of 200,000 random arguments stay 1 ulp away: glibc's x87 expl, which Boost calls, is not correctly rounded there (and subnormal results round twice)
        var erfc = Boost<Func<double, double>>("Erfc");
        ulong[,] rows =
        {
        { 0xc00999999999999aUL, 0x3ffffff9ae78d8c2UL },
        { 0xbffb333333333333UL, 0x3fffbd9b105c3a3eUL },
        { 0xbfd3333333333333UL, 0x3ff5420e22077a84UL },
        { 0x3d719799812dea11UL, 0x3fefffffffffd84cUL },
        { 0x3fd0000000000000UL, 0x3fe728558ee694fcUL },
        { 0x3ff3333333333333UL, 0x3fb6f5a9c2697cc5UL },
        { 0x400461fe5b0590ccUL, 0x3f34996fbe406e00UL },
        { 0x400ad5deadbdabbeUL, 0x3ec19683b34ffcdcUL },
        { 0x401044398e2c8873UL, 0x3e430b0b107fb93aUL },
        { 0x4015c1615c39e92aUL, 0x3d105923bf619708UL },
        { 0x402f701c7806136dUL, 0x295a7ced8410e59bUL },
        { 0x4038f39ac67580ceUL, 0x077435b8ec4b5a7cUL },
        { 0x403e000000000000UL, 0x0000000000000000UL },
        { 0xc01c000000000000UL, 0x4000000000000000UL },
        };
        for (int i = 0; i < rows.GetLength(0); i++)
            Assert.That(BitConverter.DoubleToUInt64Bits(erfc(D(rows[i, 0]))), Is.EqualTo(rows[i, 1]), $"erfc({D(rows[i, 0]):R})");
    }

    [Test]
    public void Zeta_EqualsBoostBitForBit()
    {
        var zeta = Boost<Func<double, double>>("Zeta");
        ulong[,] rows =
        {
        { 0x4004000000000000UL, 0x3ff576bb579e4b7bUL },
        { 0x400a31f16c3463e2UL, 0x3ff27d48b0650483UL },
        { 0x4009fb84ca73f70aUL, 0x3ff28d376017b76bUL },
        { 0x4010000000000000UL, 0x3ff151322ac7d848UL },
        { 0x4011a668a3934cd2UL, 0x3ff0f061fa6e21c4UL },
        { 0x401cfddcb809fbb9UL, 0x3ff01c99e11b2f29UL },
        { 0x402314b9051e2972UL, 0x3ff0059fae10adc1UL },
        { 0x402d000000000000UL, 0x3ff0002d622956ebUL },
        { 0x4034400000000000UL, 0x3ff00000d75401e6UL },
        { 0x4044400000000000UL, 0x3ff0000000000b50UL },
        { 0x404c800000000000UL, 0x3ff0000000000000UL },
        { 0x412e848100000000UL, 0x3ff0000000000000UL },
        { 0x4480f0cf064dd592UL, 0x3ff0000000000000UL },
        };
        for (int i = 0; i < rows.GetLength(0); i++)
            Assert.That(BitConverter.DoubleToUInt64Bits(zeta(D(rows[i, 0]))), Is.EqualTo(rows[i, 1]), $"zeta({D(rows[i, 0]):R})");
    }

    [Test]
    public void SkewNormalPdf_EqualsBoostBitForBit()
    {
        var pdf = Boost<Func<double, double, double, double, double>>("SkewNormalPdf");
        ulong[,] rows =
        {
        { 0x3ff0000000000000UL, 0x4008000000000000UL, 0x4011ca8c154c985fUL, 0x0000000000000000UL, 0x3fb4c0fcab994273UL },
        { 0x4014000000000000UL, 0x4026000000000000UL, 0x4022c28f5c28f5c3UL, 0xbfe199999999999aUL, 0x3fa6a0c368eecae2UL },
        { 0x4049000000000000UL, 0x402440d7a8f881afUL, 0x4029e5f1e41698b1UL, 0xc012dac2504db585UL, 0x356fa3d45e9000f3UL },
        { 0x4051c00000000000UL, 0x4050ef3e2257de7dUL, 0x40231d6fced907acUL, 0xc004704189d8e083UL, 0x3f8ee8c28429c147UL },
        { 0x4028000000000000UL, 0x4010000000000000UL, 0x40027ae147ae147bUL, 0x42224daddf843333UL, 0x3f4c2478b8033172UL },
        { 0x4008000000000000UL, 0x4028000000000000UL, 0x4008000000000000UL, 0x4004000000000000UL, 0x3c9b2c69f3bcc601UL },
        };
        for (int i = 0; i < rows.GetLength(0); i++)
            Assert.That(BitConverter.DoubleToUInt64Bits(pdf(D(rows[i, 0]), D(rows[i, 1]), D(rows[i, 2]), D(rows[i, 3]))), Is.EqualTo(rows[i, 4]), $"pdf row {i}");
    }
}
