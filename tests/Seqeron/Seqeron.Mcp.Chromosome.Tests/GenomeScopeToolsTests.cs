using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-4): <c>fit_genomescope_model</c> delegates to GenomeAssemblyAnalyzer.FitGenomeScopeModel.
/// Reference values: tools/review/oracles/B10/genomescope_fit_oracle.py (scipy bounded least squares over the GenomeScope 2.0
/// model transcribed from model_functions.R) on a simulated diploid spectrum (L 5e5, het 0.005, d 0.1, kmercov 30, bias 0.8).
/// </summary>
[TestFixture]
public class GenomeScopeToolsTests
{
    private static readonly long[] Frequencies = [124539,50886,20491,8231,3546,1376,579,218,116,84,88,129,206,370,526,722,1069,1467,1946,2217,2848,3486,3875,4368,4639,5203,5319,5382,5538,5550,5223,5287,5021,4601,4433,4271,4069,4185,4062,4247,4310,4738,5317,5884,6438,7205,8235,9126,9934,10819,11584,12703,13442,14172,14390,15185,15418,15600,15612,15767,15104,14999,14548,13692,13231,12501,11719,10669,9961,9154,8231,7470,6692,6004,5387,4621,4168,3574,3232,2852,2380,2072,1806,1639,1414,1249,1085,969,889,796,700,687,675,641,604,628,639,651,639,638,805,703,744,805,814,894,896,1035,934,1001,959,1044,1087,1016,1155,1108,1190,1155,1088,1064,1102,1141,1086,1012,1038,1003,946,880,873,802,783,754,745,712,616,568,516,491,450,426,382,342,320,252,250,233,200,187,159,141,10];

    private static List<KmerHistogramBin> Histogram()
        => Frequencies.Select((f, i) => new KmerHistogramBin(i + 1, f)).ToList();

    [Test]
    public void FitGenomeScopeModel_Binding_MatchesPythonOracle()
    {
        var r = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21);
        Assert.Multiple(() =>
        {
            Assert.That(r.KmerCoverage, Is.EqualTo(30.009584907720164).Within(30.0 * 2e-4));
            Assert.That(r.Heterozygosity, Is.EqualTo(0.004999424845752302).Within(2e-4));
            Assert.That(r.Repetitiveness, Is.EqualTo(0.10000446459400625).Within(2e-3));
            Assert.That(r.GenomeSize, Is.EqualTo(546310.0947551257).Within(546310.0 * 1e-3));
            Assert.That(r.RepeatFraction, Is.EqualTo(97317.52677280469 / 546310.0947551257).Within(5e-3));
            Assert.That(r.ErrorRate, Is.EqualTo(0.0005112146540308116).Within(0.0005112 * 5e-3));
            Assert.That(r.Ploidy, Is.EqualTo(2));
        });
    }

    [Test]
    public void FitGenomeScopeModel_Topology_DelegatesAndIsReported()
    {
        // ploidy 2 topology 1 is the same model as topology 0 (predict2_0 calls predict2_1): identical fit, topology echoed.
        var t0 = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21);
        var t1 = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, topology: 1);
        Assert.Multiple(() =>
        {
            Assert.That(t0.Topology, Is.EqualTo(0));
            Assert.That(t1.Topology, Is.EqualTo(1));
            Assert.That(t1.KmerCoverage, Is.EqualTo(t0.KmerCoverage).Within(1e-9));
            Assert.That(t1.GenomeSize, Is.EqualTo(t0.GenomeSize).Within(1e-6));
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, topology: 2));
    }

    [Test]
    public void FitGenomeScopeModel_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel(null!, 21));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel(Histogram(), 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, 7));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel([], 21));
    }

    [Test]
    public void FitGenomeScopeModel_MinpackOptimizer_MatchesNlsLmTranscription()
    {
        // R2-WP8: optimizer 'minpack' = MINPACK lmdif with nlsLM's clamped bounds. Oracle: tools/review/oracles/B10/genomescope_minpack_oracle.py
        // (numpy transcription of lmdif + nls_lm.c) on this spectrum: kmercov 30.00958490879732, d 0.10000446462966056, het 0.00499942485663725,
        // genome size 546310.0947353372, error rate 0.0005112146540464657.
        var r = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, optimizer: "minpack");
        Assert.Multiple(() =>
        {
            Assert.That(r.KmerCoverage, Is.EqualTo(30.00958490879732).Within(30.0 * 1e-4));
            Assert.That(r.Repetitiveness, Is.EqualTo(0.10000446462966056).Within(2e-3 * 0.1));
            Assert.That(r.Heterozygosity, Is.EqualTo(0.00499942485663725).Within(2e-4));
            Assert.That(r.GenomeSize, Is.EqualTo(546310.0947353372).Within(546310.0 * 1e-3));
            Assert.That(r.ErrorRate, Is.EqualTo(0.0005112146540464657).Within(0.0005112 * 5e-3));
        });
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, optimizer: "gradient-descent"));
    }

    [Test]
    public void FitGenomeScopeModel_DefaultOptimizer_IsMinpackLikeNlsLM_AndBoundedLmRemainsSelectable()
    {
        // R10-WP2 (A22-3a): GenomeScope runs minpack.lm::nlsLM, so 'minpack' is the default; 'boundedLm' (the former default) is explicit.
        var def = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21);
        var minpack = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, optimizer: "minpack");
        var lm = ChromosomeTools.FitGenomeScopeModel(Histogram(), 21, optimizer: "boundedLm");
        Assert.Multiple(() =>
        {
            Assert.That(def.KmerCoverage, Is.EqualTo(minpack.KmerCoverage));
            Assert.That(def.Deviance, Is.EqualTo(minpack.Deviance));
            Assert.That(def.GenomeSize, Is.EqualTo(minpack.GenomeSize));
            Assert.That(lm.KmerCoverage, Is.EqualTo(minpack.KmerCoverage).Within(30.0 * 1e-3));
            Assert.That(lm.GenomeSize, Is.EqualTo(minpack.GenomeSize).Within(546310.0 * 5e-3));
        });
    }
}
