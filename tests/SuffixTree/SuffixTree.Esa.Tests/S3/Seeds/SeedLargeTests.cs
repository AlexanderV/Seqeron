using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.S3.Ms;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>S3.5 (category <c>Large</c>, explicit): the seed finder refuses a container above the stated n of the matching statistics by name, before anything is walked (the sparse container of the S3.4 refusal).</summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class SeedLargeTests : LargeFixtureBase
{
    [Test]
    public void AboveTheStatedN_TheSeedFinderRefusesByName_OverASparseContainer()
    {
        long n = MatchingStatistics.MaxHeapPyramidSymbols + 1;
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, 0, psi: true, rmq: false);
        string path = WriteContainer("seed-limit", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        var options = new SeedOptions(3);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => _ = new SeedFinder(tree, options))!;
        TestContext.Out.WriteLine("S35-REPORT definition=limit-refusal message=" + e.Message);
        Assert.That(e.Message, Does.Contain(n.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("IncludeRmq"));
        Assert.Throws<NotSupportedException>(() => SeedStream.Create(tree, options));
    }
}
