using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, registered rows R7 (c) and (d): the stated n above which <c>ms[]</c> over a container without the RMQ section is <c>Unsupported</c> by name (the n, the limit and the remedy), the note for a container built without PSI above
/// <c>PackHeapLimit</c>, and the container that carries the RMQ section (read in place: no heap pyramid). The public path over a sparse container above the limit is in <c>MsLargeTests</c> (category <c>Large</c>: the file is a hole).
/// </summary>
[TestFixture]
public class MsLimitsTests
{
    private const long PackHeapLimit = 1L << 28;

    [Test]
    public void AboveTheStatedN_IsUnsupportedByName()
    {
        long limit = MatchingStatistics.MaxHeapPyramidSymbols;
        Assert.That(limit, Is.GreaterThan(50_000_000), "the stated n is above the smallest measured cell");
        Assert.That(limit, Is.LessThanOrEqualTo(10_000_000_000), "and is a figure of this machine's gate, not a placeholder");
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MsLimits.Ensure(limit + 1, hasPsi: true, hasRmq: false, wideForm: false, mapped: true))!;
        Assert.That(e.Message, Does.Contain((limit + 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(limit.ToString(System.Globalization.CultureInfo.InvariantCulture)), "it names the n and the limit");
        Assert.That(e.Message, Does.Contain("RMQ").And.Contain("IncludeRmq").And.Contain("AddRmqSection"), "and the remedy: the option of the builder and the writer of the section for the container of a resumable build");
        Assert.DoesNotThrow(() => MsLimits.Ensure(limit, hasPsi: true, hasRmq: false, wideForm: false, mapped: true), "the stated n itself holds");
        Assert.DoesNotThrow(() => MsLimits.Ensure(limit * 3, hasPsi: true, hasRmq: true, wideForm: false, mapped: true), "the RMQ section carries the pyramid: no limit of the heap");
        Assert.DoesNotThrow(() => MsLimits.Ensure(limit * 3, hasPsi: true, hasRmq: false, wideForm: false, mapped: false), "an index in memory is not a container: A1 is the gate of the queries of a container");
    }

    [Test]
    public void TheWideForm_HasItsOwnStatedN_BelowTheNarrowOne()
    {
        long narrow = MatchingStatistics.MaxHeapPyramidSymbols, wide = MatchingStatistics.MaxHeapPyramidSymbolsWide;
        Assert.That(wide, Is.LessThan(narrow), "0.25 bytes per symbol against 0.13: the wide pyramid costs more");
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MsLimits.Ensure(wide + 1, hasPsi: true, hasRmq: false, wideForm: true, mapped: true))!;
        Assert.That(e.Message, Does.Contain((wide + 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(wide.ToString(System.Globalization.CultureInfo.InvariantCulture)));
        Assert.DoesNotThrow(() => MsLimits.Ensure(wide, hasPsi: true, hasRmq: false, wideForm: true, mapped: true));
        Assert.That(wide, Is.LessThan(3_000_000_000), "a text of 3 x 10^9 symbols needs the RMQ section");
    }

    [Test]
    public void AContainerBuiltWithoutPsi_AbovePackHeapLimit_IsUnsupportedByName_WithTheNoteOfS25()
    {
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MsLimits.Ensure(PackHeapLimit + 1, hasPsi: false, hasRmq: true, wideForm: false, mapped: true))!;
        Assert.That(e.Message, Does.Contain((PackHeapLimit + 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("PackHeapLimit").And.Contain(PackHeapLimit.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("PSI"));
        Assert.DoesNotThrow(() => MsLimits.Ensure(PackHeapLimit, hasPsi: false, hasRmq: true, wideForm: false, mapped: true));
        Assert.DoesNotThrow(() => MsLimits.Ensure(PackHeapLimit + 1, hasPsi: false, hasRmq: true, wideForm: false, mapped: false), "an index in memory has the inverse suffix array of its own build");
    }

    [Test]
    public void AContainerWithoutPsi_BelowTheLimit_GivesTheSameEvents_ThroughTheInverseSuffixArray()
    {
        foreach (string text in new[] { "banana", "ACGTACGTTTGACGT", string.Concat(Enumerable.Repeat("abc", 30)) })
        {
            using EsaSuffixTree memory = MsRun.Memory(text);
            using EsaSuffixTree noPsi = SesaTestFile.FileTree(text, psi: false, longEntry: true);
            foreach (string query in new[] { text, "xban" + text[2..], text[1..] + "ab" })
            {
                foreach (MsVariant v in MsRun.Variants)
                {
                    if (!MsRun.Applies(noPsi, v)) continue;
                    Assert.That(MsRun.Events(noPsi, query, v), Is.EqualTo(MsRun.Events(memory, query, MsVariant.Public)), $"{text} / {query} [{v}]");
                }
            }
        }
    }

    [Test]
    public void AContainerWithTheRmqSection_ReadsThePyramidInPlace_AndGivesTheSameEvents()
    {
        foreach (string text in new[] { "banana", "ACGTACGTTTGACGT", string.Concat(Enumerable.Repeat("abc", 60)) })
        {
            using EsaSuffixTree memory = MsRun.Memory(text);
            string path = Path.Combine(Path.GetTempPath(), "ms-rmq-" + Guid.NewGuid().ToString("N") + ".sesa");
            try
            {
                File.WriteAllBytes(path, SesaTestFile.Image(LcpChildCase.Of(text), psi: true, rmq: true));
                using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
                foreach (string query in new[] { text, "xban" + text[2..], text[1..] + "ab" })
                {
                    foreach (MsVariant v in MsRun.Variants)
                    {
                        if (!MsRun.Applies(tree, v)) continue;
                        Assert.That(MsRun.Events(tree, query, v), Is.EqualTo(MsRun.Events(memory, query, MsVariant.Public)), $"{text} / {query} [{v}]");
                    }
                }

                Assert.That(tree.Index.Navigation.Ranges.LevelBytes, Is.Zero, "the pyramid is the RMQ section where it lies: nothing on the heap");
            }
            finally
            {
                File.Delete(path);
            }
        }
    }

    [Test]
    public void TheStatedLimits_AreNotAboveTheLargestMeasuredCellThatHolds_AndTheWideOneIsBelowTheNarrowOne()
    {
        // the registered rule of row R7 (c): the stated n is the rounded line, never above the largest measured n that holds: 5 x 10^8 (217.9 MB, three processes) for the 32-bit form, 10^8 (179.5 MB) for the wide form
        Assert.That(MatchingStatistics.MaxHeapPyramidSymbols, Is.LessThanOrEqualTo(500_000_000));
        Assert.That(MatchingStatistics.MaxHeapPyramidSymbolsWide, Is.LessThanOrEqualTo(100_000_000));
        Assert.That(MatchingStatistics.MaxHeapPyramidSymbolsWide, Is.LessThan(MatchingStatistics.MaxHeapPyramidSymbols), "a heap pyramid of the wide form costs more per symbol");
        Assert.That(MatchingStatistics.MaxHeapPyramidSymbolsWide, Is.GreaterThan(10_000_000));
    }
}
