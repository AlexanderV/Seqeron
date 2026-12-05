using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.5c, the gaps that the mutant audit of S2.5 found in the RMQ writer and the layout (mutants R06, R11, R15, R17 of <c>make_s25_mutants.py</c>): no test had an LCP array of 8 bits with escapes in a container that carries the RMQ
/// section, so the resolution of an escape from the overflow list (R06), the pairing of the escapes with the pairs of the list (R11) and the placement of the RMQ section behind the overflow list (R15) were never run; and the alignment of an RMQ
/// section of 1 MiB or more (R17) needs a text of about 8.4 million symbols, so it is pinned on the arithmetic of <see cref="SesaLayout"/> alone.
/// </summary>
[TestFixture]
public class RmqWriterEscapeTests
{
    /// <summary>
    /// A text whose LCP array is 8 bits wide with escapes (16 x escapes of 255 or more at most n: ADR-002 section 4) and which has a block of 32 consecutive LCP entries that are all 255 or more: a unit of 300 symbols that occurs 100 times
    /// among random gaps of 1,500 symbols (180,000 symbols, about 4,600 escapes); the suffixes that start in the first 46 symbols of a copy share 255 symbols or more with the same suffix of the other copies and are adjacent in the suffix array, 100 ranks in a row, so an aligned block of 32 lies inside them.
    /// </summary>
    private static string TextWithEscapingBlocks()
    {
        string unit = StringFamilies.RandomDna(300, 77);
        var sb = new StringBuilder();
        for (int copy = 0; copy < 100; copy++)
        {
            sb.Append(StringFamilies.RandomDna(1_500, 1_000 + (ulong)copy));
            sb.Append(unit);
        }
        return sb.ToString();
    }

    [Test]
    public void TheRmqSection_OfAnLcpArrayOf8BitsWithEscapes_ResolvesTheEscapesFromTheOverflowList_AndSitsBehindIt()
    {
        string text = TextWithEscapingBlocks();
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, text);
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        string target = Path.Combine(outDir, "t.sesa");
        _ = SesaBuilder.Build(input, target, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludeRmq = true, IncludePsi = true });
        SesaOracle f = SesaOracle.Read(target);
        OracleSection lcpSection = f.Get(SesaFormat.KindLcp);
        Assert.That(lcpSection.Codec, Is.EqualTo(1), "the LCP array has 8 bits");
        Assert.That(lcpSection.Param0, Is.GreaterThan(0), "and escapes: the overflow list exists");
        OracleSection overflow = f.Get(SesaFormat.KindLcpOverflow);
        OracleSection rmq = f.Get(SesaFormat.KindRmq);
        Assert.That(rmq.Offset, Is.GreaterThanOrEqualTo(overflow.Offset + overflow.Length), "the RMQ section lies behind the overflow list, not inside it");
        Assert.That(rmq.Offset % (rmq.Length >= 1 << 20 ? 4096 : 64), Is.Zero);

        int[] lcp = EsaIndex.Build(text).Lcp.ToArray();
        byte[] expected = SesaTestFile.RmqBytes(lcp, SesaFormat.RmqFanout);
        Assert.That(rmq.Length, Is.EqualTo(expected.Length));
        byte[] actual = f.File.AsSpan((int)rmq.Offset, (int)rmq.Length).ToArray();
        Assert.That(actual, Is.EqualTo(expected), "the bytes of the section are the levels of the definition");
        int escaping = 0;
        for (int b = 0; b < (lcp.Length + SesaFormat.RmqFanout - 1) / SesaFormat.RmqFanout; b++)
        {
            if (BitConverter.ToUInt32(actual, 4 * b) >= 255) escaping++;
        }
        Assert.That(escaping, Is.GreaterThan(0), "a block whose minimum is itself an escape: the writer must take its value from the overflow list");
    }

    [Test]
    public void TheRmqSection_OfThatContainer_IsAcceptedAtEveryLevel_AndTheLinksComeFromIt()
    {
        string text = TextWithEscapingBlocks();
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, text);
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        string target = Path.Combine(outDir, "t.sesa");
        _ = SesaBuilder.Build(input, target, new SesaBuildOptions { Threads = 2, Fsync = false, MeasureRss = false, IncludeRmq = true, IncludePsi = true });
        EsaIndex memory = EsaIndex.Build(text);
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            using SesaFile file = SesaFile.Open(target, new EsaOpenOptions { Validation = level, Access = EsaAccessMode.Checked, NavigationInPlaceFrom = 0 });
            EsaIndex index = EsaIndex.FromFile(file);
            EsaNavigationPack pack = index.Navigation;
            Assert.That(pack.PayloadBytes, Is.EqualTo(0), "PSI and the pyramid are read where they lie");
            EsaNavigator nav = memory.CreateNavigator();
            int seen = 0;
            var queue = new Queue<EsaNode>();
            var kids = new List<EsaNode>();
            queue.Enqueue(nav.Root);
            while (queue.Count > 0 && seen < 400)
            {
                EsaNode node = queue.Dequeue();
                nav.GetChildren(node, kids);
                foreach (EsaNode kid in kids.Where(k => !k.IsLeaf))
                {
                    queue.Enqueue(kid);
                    Assert.That(pack.SuffixLink(kid), Is.EqualTo(memory.Navigation.SuffixLink(kid)), $"{level} link of node at rank {kid.Lb}");
                    seen++;
                }
            }
            Assert.That(seen, Is.GreaterThan(100));
        }
    }

    // ------------------------------------------------------------------------------------------ the placement, on the arithmetic alone

    private static PackedTextInfo Info(long n, int sigma, int bits) => new(n, bits, [.. Enumerable.Range(0, sigma).Select(i => (byte)i)], [.. Enumerable.Range(0, sigma).Select(i => i == 0 ? n - Math.Max(0, sigma - 1) : 1L)], new string('0', 64));

    [TestCase(1_000L, 0L)]
    [TestCase(1_000L, 7L)]
    [TestCase(100_000_000L, 0L)]
    [TestCase(100_000_000L, 7L)]
    [TestCase(100_000_000L, 1_001L)]
    [TestCase(8_400_000L, 3L)]
    public void TheRmqSection_StartsAtTheFirstOffsetBehindTheOverflowListThatItsOwnSizeAligns(long n, long overflowCount)
    {
        SesaPlan plan = SesaLayout.Plan(Info(n, 4, 2), psi: true, rmq: true);
        SesaTail tail = SesaLayout.PlaceTail(plan, LcpKind.U8, overflowCount);
        long behind = overflowCount > 0 ? tail.OverflowOffset + tail.OverflowLength : plan.LcpOffset + tail.LcpLength;
        Assert.That(tail.RmqLength, Is.EqualTo(RmqWriter.LengthFor(n + 1)));
        long alignment = tail.RmqLength >= SesaFormat.LargeSectionBytes ? SesaFormat.LargeAlignment : SesaFormat.SmallAlignment;
        long expected = (behind + alignment - 1) / alignment * alignment;
        Assert.That(tail.RmqOffset, Is.EqualTo(expected), $"n {n}, {overflowCount} escapes: the section of {tail.RmqLength} bytes is aligned to {alignment}");
        Assert.That(tail.RmqOffset % alignment, Is.Zero);
        Assert.That(tail.FinalLength, Is.EqualTo(tail.RmqOffset + tail.RmqLength), "the file ends with the RMQ section");
        if (overflowCount > 0) Assert.That(tail.RmqOffset, Is.GreaterThanOrEqualTo(tail.OverflowOffset + tail.OverflowLength), "behind the overflow list, not inside it");
    }

    [Test]
    public void TheRmqSection_OfAnRmqLargerThan1MiB_StartsOnAPage()
    {
        SesaPlan plan = SesaLayout.Plan(Info(100_000_000, 4, 2), psi: true, rmq: true);
        // 7 escapes: the overflow list ends 56 bytes behind a 64-byte aligned offset, so that the end of the previous section is never a multiple of 4096
        SesaTail tail = SesaLayout.PlaceTail(plan, LcpKind.U8, 7);
        Assert.That(tail.RmqLength, Is.GreaterThan(SesaFormat.LargeSectionBytes));
        Assert.That(tail.RmqOffset % 4096, Is.Zero, "a section of 1 MiB or more starts at a multiple of 4096");
        Assert.That((tail.OverflowOffset + tail.OverflowLength) % 4096, Is.Not.Zero, "the case is not trivially aligned");
    }
}
