// ASSEMBLY-DBG-001 P27 (F5600-F5601) - SPAdes thresholds on (near-)degenerate coverage histograms: math::eq / ls / gr / ge / le and the NLopt of the binary.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (P27); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/math/xmath.h, stages/simplification.cpp, modules/coverage_model/kmer_coverage_model.cpp), read as text.
// Oracle: the apt spades 3.15.5 binary, system NLopt 2.7.1 (tools/review/oracles/B10/spades_p27_real.py; nlshim.c = spades_p27_nlopt_shim.c traces the fit).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesThresholds_F5600_Tests
{
    private static List<JsonElement> Rows() => R11.ResourceRows("spades_f5600_real.jsonl");

    private static JsonElement Row(string name) => Rows().Single(r => r.GetProperty("name").GetString() == name);

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static AssemblyResult Assemble(JsonElement row)
    {
        var reads = Reads(row);
        int n = row.GetProperty("npairs").GetInt32(), m = row.GetProperty("nmerged").GetInt32(), s = row.GetProperty("nsingle").GetInt32();
        var library = new SpadesPairedLibrary(350, Pairs: Enumerable.Range(0, n).Select(i => (2 * i, 2 * i + 1)).ToList())
        {
            MergedReadIndices = m > 0 ? Enumerable.Range(2 * n, m).ToList() : null,
            SingleReadIndices = s > 0 ? Enumerable.Range(2 * n + m, s).ToList() : null,
        };
        var mode = Enum.Parse<SpadesAssemblyMode>(row.GetProperty("mode").GetString()!);
        return AssembleDeBruijnSpades(reads, row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToList(),
            options: SpadesSimplificationOptions.ForMode(mode), pairedLibrary: library, mode: mode, outputFiles: true);
    }

    private static readonly string[] RowNames = ["repro_f1", "repro_f2", "mg_g4", "mg_d3", "mg_v_fxt100", "mg_di", "mg_v_fxmass"];

    [TestCaseSource(nameof(RowNames))]
    public void RealBinaryRows_DefaultOptions_ResultFilesAreByteIdentical(string name)
    {
        // repro_f1 / mg_g4 / mg_d3: a fitted mean of 10 that is 1 ULP below the activation coverage (F5600); the others: flat likelihoods on which the
        // x-tolerance of NLopt 2.7.1 and of the bundled NLopt end the Nelder-Mead at different points (F5601)
        var row = Row(name);
        var files = Assemble(row).SpadesFiles!.Files;
        Assert.Multiple(() =>
        {
            foreach (var expected in row.GetProperty("files").EnumerateObject())
                Assert.That(files[expected.Name], Is.EqualTo(expected.Value.GetString()), expected.Name);
        });
    }

    [Test]
    public void FittedMeanOneUlpBelowActivationCoverage_IsNotLessThanIt()
    {
        // spades.log of the row: "Fitted mean coverage: 10", EC threshold 10, init cleaning not disabled. The NLopt result of the binary (shim trace)
        // is u = 10.000000000000002, sd = 4.78e-15, shape -217.5: mean = 9.999999999999998, which math::ls(mean, 10) treats as 10
        var row = Row("repro_f1");
        var fit = FitSpadesKmerCoverageModel(SpadesKmerCoverageHistogram(Reads(row), 55));
        Assert.Multiple(() =>
        {
            Assert.That(fit.Converged, Is.True);
            Assert.That(fit.EstimatedMean, Is.EqualTo(Math.BitDecrement(10.0)));
            Assert.That(fit.EcBound, Is.EqualTo(10));
        });
    }

    [Test]
    public void FlatLikelihood_DefaultIsTheNloptOfTheBinary_BundledStaysExplicit()
    {
        // k = 55 of the row: spades.log "Fitted mean coverage: 5", preliminary threshold 5, EC threshold 3; the bundled NLopt stops a few evaluations
        // earlier with a mean of at least 5, where (size_t)(mean - valley) / 2 steps to 1
        var histogram = SpadesKmerCoverageHistogram(Reads(Row("repro_f2")), 55);
        var binary = FitSpadesKmerCoverageModel(histogram);
        var bundled = FitSpadesKmerCoverageModel(histogram, stopRule: SpadesNloptStopRule.Bundled);
        Assert.Multiple(() =>
        {
            Assert.That(new SpadesSimplificationOptions().CoverageModelStopRule, Is.EqualTo(SpadesNloptStopRule.System27));
            Assert.That(binary.EcBound, Is.EqualTo(3));
            Assert.That(binary.EstimatedMean, Is.EqualTo(5).Within(5e-6).And.LessThan(5));
            Assert.That(bundled.EcBound, Is.EqualTo(4));
            Assert.That(bundled.EstimatedMean, Is.GreaterThanOrEqualTo(5).And.LessThan(5.00005));
        });
    }
}
