namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, row R4: the build of a collection against the build of the same records without a separator (cell: <c>S36_N</c> symbols in <c>S36_R</c> records of the benchmark inputs; A, B and the null A' alternate in one process:
/// 2 warm-up rounds, 7 timed). The registered figure is the median over 3 fresh processes (<c>analysis/s3/s36/run_cost.sh</c>).
/// </summary>
[TestFixture]
[Explicit("Measurement of row R4 of S3.6 (the build of a collection of S36_N symbols in S36_R records against the separator-free build): the benchmark inputs and minutes of build; run with SEQERON_BENCH_DIR=<dir> S36_N=<symbols> S36_R=<records> --filter FullyQualifiedName~CollectionBuildCostTests")]
public class CollectionBuildCostTests
{
    [Test]
    public void SeparatedBuild_AtMost1_05TimesTheSeparatorFreeBuild()
    {
        long n = ProbeEnv.Number("S36_N", 10_000_000), r = ProbeEnv.Number("S36_R", 1_000);
        (double ratio, _) = BuildCostProbe.Run(n, r, TestContext.Out.WriteLine);
        Assert.That(ratio, Is.LessThanOrEqualTo(1.05), $"n = {n}, r = {r}: the build of the collection against the separator-free build");
    }
}

/// <summary>
/// Work package S3.6, row R5: the peak of RssAnon of the build of a collection container, of opening it at the Structure level and of 10^6 calls of the document map, by the sampler that allocates nothing. The registered figure is
/// read in a plain process (<c>analysis/s3/s36/probe</c> runs this code outside a test host, <c>run_memory.sh</c>); the explicit test prints the figure of the test host and asserts the same number.
/// </summary>
[TestFixture]
[Explicit("Measurement of row R5 of S3.6 (RssAnon of a collection of S36_N symbols in S36_R records: build, open at Structure, 10^6 document queries): the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> S36_N=<symbols> S36_R=<records> --filter FullyQualifiedName~CollectionMemoryTests")]
public class CollectionMemoryTests
{
    [Test]
    public void RssAnon_AtMost320MB()
    {
        long n = ProbeEnv.Number("S36_N", 10_000_000), r = ProbeEnv.Number("S36_R", 1_000);
        foreach ((string phase, double peak, _, _) in MemoryProbe.Run(n, r, TestContext.Out.WriteLine, Environment.GetEnvironmentVariable("S36_LEVEL") ?? "Structure"))
        {
            Assert.That(peak, Is.LessThanOrEqualTo(320.0), $"n = {n}, r = {r}, phase {phase}: the peak RssAnon of this process");
        }
    }
}
