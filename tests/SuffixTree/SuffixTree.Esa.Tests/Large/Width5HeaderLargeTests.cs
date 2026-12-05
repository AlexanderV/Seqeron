using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.7, the rules of the header level that only a text of more than 2^32 - 2 symbols can reach (category <c>Large</c>, explicit): the 32-bit LCP codec (3) holds the values up to 2^32 - 2 and no escape, so a container whose longest repeat is
/// longer (<c>LRS_DEPTH</c> above 2^32 - 2: the text <c>a^n</c> for n above 2^32 - 1) must carry the 64-bit codec 4 (ADR-005 section 6); at exactly 2^32 - 2 the codec 3 is still the codec of the container. The shells are the sparse containers of work package S2.1
/// (the header page and the table are those of a real container, the sections are holes), opened at the <c>Header</c> level, which reads no payload.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class Width5HeaderLargeTests : LargeFixtureBase
{
    private const long TwoTo32 = 1L << 32;

    private string Shell(long n, int lcpCodec)
    {
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f) with { LcpCodec = lcpCodec };
        return WriteContainer("u32", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
    }

    [TestCase(TwoTo32 - 1, true)]
    [TestCase(TwoTo32, false)]
    [TestCase(TwoTo32 + 10, false)]
    public void TheLcpCodec3_HoldsADepthUpToTwoToThe32Minus2_AndNoMore(long n, bool accepted)
    {
        string path = Shell(n, lcpCodec: 3);
        var options = new EsaOpenOptions { Validation = EsaValidationLevel.Header };
        if (accepted)
        {
            using SesaFile file = SesaFile.Open(path, options);
            Assert.That((file.Header.TextLength, file.Header.LrsDepth, file.Header.PosWidth), Is.EqualTo((n, n - 1, 5)), "LRS_DEPTH = 2^32 - 2: the largest value that codec 3 holds");
            return;
        }
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => SesaFile.Open(path, options).Dispose())!;
        Assert.That(e.Message, Does.Contain($"LRS_DEPTH is {n - 1}").And.Contain("LCP codec 3").And.Contain("codec 4"));
    }

    [TestCase(TwoTo32 - 1)]
    [TestCase(TwoTo32)]
    [TestCase(TwoTo32 + 10)]
    public void TheLcpCodec4_IsTheCodecOfAnyDepth(long n)
    {
        using SesaFile file = SesaFile.Open(Shell(n, lcpCodec: 4), new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        Assert.That((file.Header.LrsDepth, file.Parsed.LcpKind), Is.EqualTo((n - 1, LcpKind.U64)));
    }
}
