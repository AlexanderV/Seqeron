// ASSEMBLY-DBG-001 F5800-F5803, ASSEMBLY-STRINGGRAPH-001 F5804 - repeated (k+1)-mers in the gap closer index, VERIFYs that release builds compile out, adjacency order of sga assemble.
// Sources (read as text): ablab/spades v3.15.5 common/utils/verify.hpp (VERIFY = assert), projects/spades/gap_closer.cpp, common/paired_info/pair_info_bounds.hpp,
//   common/assembly_graph/paths/path_utils.hpp, projects/spades/pipeline.cpp; jts/sga SGA/assemble.cpp and StringGraph/SGVisitors.cpp.
// Oracle: the apt spades 3.15.5 (-t 1) and sga 0.10.15: tools/review/oracles/B10/spades_p29_real.py -> TestData/Assembly/spades_f5800_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F5800); TestSpecs: tests/TestSpecs/ASSEMBLY-DBG-001.md, ASSEMBLY-STRINGGRAPH-001.md

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesSgaAudit22_F5800_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f5800_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases(string kind, string prefix)
        => Rows.Where(r => r.GetProperty("kind").GetString() == kind && r.GetProperty("name").GetString()!.StartsWith(prefix, StringComparison.Ordinal))
            .Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealTool_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    /// <summary>The port's options for the configuration value changed in the reference run.</summary>
    private static SpadesSimplificationOptions? Options(string? cfg, SpadesAssemblyMode mode)
    {
        if (cfg == null) return null;
        var o = SpadesSimplificationOptions.ForMode(mode);
        return cfg switch
        {
            "gap" => o with { GapCloser = o.GapCloser with { BeforeSimplify = true } },
            "red" => o with { RelativeEdgeDisconnectorDiffMultiplier = 0.5 },
            "redu" => o with { RelativeEdgeDisconnectorUnconditionalMultiplier = 0.5 },
            "rccg" => o with { RelativeCoverageComponentGap = 0.5 },
            "rcct" => o with { RelativeCoverageComponentLengthWithTipsCoefficient = 0.5 },
            "mfecu" => o with { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecUniquenessLength = 100, MfecPlausibilityLength = 200 } },
            "mfecp" => o with { Topology = new SpadesTopologyOptions { MaxFlowEcRemover = true, MfecUniquenessLength = 1500, MfecPlausibilityLength = 20 } },
            _ => throw new ArgumentOutOfRangeException(nameof(cfg), cfg, "unknown configuration")
        };
    }

    private static void AssertFilesEqualSpades(string name)
    {
        var row = Row(name);
        var r1 = row.GetProperty("r1").EnumerateArray().Select(x => x.GetString()!).ToList();
        var r2 = row.GetProperty("r2").EnumerateArray().Select(x => x.GetString()!).ToList();
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        var mode = Enum.Parse<SpadesAssemblyMode>(row.GetProperty("mode").GetString()!);
        var pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList();
        var library = new SpadesPairedLibrary(300, 10, SpadesLibraryOrientation.ForwardReverse, pairs);

        var result = AssembleDeBruijnSpades(reads, new[] { row.GetProperty("k").GetInt32() }, pairedLibrary: library, mode: mode, outputFiles: true,
            options: Options(row.GetProperty("cfg").GetString(), mode));

        Assert.Multiple(() =>
        {
            foreach (var file in row.GetProperty("files").EnumerateObject())
                Assert.That(result.SpadesFiles!.Files.GetValueOrDefault(file.Name), Is.EqualTo(file.Value.GetString()), file.Name);
        });
    }

    [TestCaseSource(nameof(Cases), new object[] { "spades", "gap_index" })]
    public void GapCloserIndex_KPlusOneMerMetTwice_IsNotIndexed(string name) => AssertFilesEqualSpades(name);

    [TestCaseSource(nameof(Cases), new object[] { "spades", "gap_closer_k" })]
    public void PairedLibrary_KNotAboveMinimalIntersection_ClosesNoGapAndDoesNotThrow(string name) => AssertFilesEqualSpades(name);

    [TestCaseSource(nameof(Cases), new object[] { "spades", "short_insert" })]
    public void PairedLibrary_InsertSizeNotAboveKPlusTwo_IsEstimatedWithWrappedBounds(string name) => AssertFilesEqualSpades(name);

    [TestCaseSource(nameof(Cases), new object[] { "spades", "config_" })]
    public void ConfigurationValuesExcludedByVerify_RunAsInReleaseSpades(string name) => AssertFilesEqualSpades(name);

    [TestCaseSource(nameof(Cases), new object[] { "sga", "sga_" })]
    public void SgaAssemble_ResolveSmallRepeats_KeepsTheAdjacencyOrderWithoutTransitiveReduction(string name)
    {
        var row = Row(name);

        var result = AssembleSgaAsqg(row.GetProperty("asqg").GetString()!, 0, 128, true, 0, 150, 0, row.GetProperty("d").GetDouble(), row.GetProperty("g").GetDouble(),
            row.GetProperty("indel").GetInt32(), row.GetProperty("rs").GetInt32());

        Assert.Multiple(() =>
        {
            Assert.That(result.GraphAsqg.Split('\n', StringSplitOptions.RemoveEmptyEntries).Where(l => !l.StartsWith("HT", StringComparison.Ordinal)),
                Is.EqualTo(row.GetProperty("graph").EnumerateArray().Select(x => x.GetString()!)));
            Assert.That(result.ContigsFasta, Is.EqualTo(row.GetProperty("contigs").GetString()));
        });
    }
}
