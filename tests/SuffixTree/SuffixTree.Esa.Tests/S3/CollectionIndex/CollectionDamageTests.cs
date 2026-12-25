using System.Buffers.Binary;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, rows R7 and R9: a container that is damaged where the passes read it (a suffix array entry that is no position of the text, opened at the Header level, which does not read the section) is refused by name, never an out-of-range read: the counting pass and the k-common pass,
/// on a text that the pass reads on the thread of its own (65,536 symbols and more) and on one that it reads itself, and the locate of a pattern.
/// </summary>
[TestFixture]
public class CollectionDamageTests
{
    private static string Damaged(SampledCell cell, long rank, uint value, string directory)
    {
        byte[] image = File.ReadAllBytes(cell.Target);
        OracleSection sa = SesaOracle.FromBytes(image).Get(3);
        BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan((int)(sa.Offset + (4 * rank)), 4), value);
        string path = Path.Combine(directory, "damaged.sesa");
        File.WriteAllBytes(path, image);
        return path;
    }

    [TestCase(200_000L, true, 0x7FFF_FFF0L)]
    [TestCase(20_000L, false, 0x7FFF_FFF0L)]
    [TestCase(200_000L, true, -1L)]
    [TestCase(20_000L, false, -1L)]
    public void ASuffixArrayEntryThatIsNoPosition_IsRefusedByName_ByTheCountingPassAndTheKCommonPass(long n, bool pipeline, long entry)
    {
        using var cell = new SampledCell(n, 40, 0x5337_5001UL);
        using var dir = new TempDir();
        long textLength;
        using (EsaSuffixTree whole = CollectionSupport.Open(cell.Target)) textLength = whole.Index.TextLength;
        long value = entry < 0 ? textLength : entry;
        string path = Damaged(cell, n / 2, (uint)value, dir.Path);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        Assert.That(n >= (1 << 16), Is.EqualTo(pipeline), "the cell reads on the thread of its own exactly when the text has 65,536 symbols or more");
        CollectionIndex index = CollectionIndex.Open(tree);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => index.PrepareCounting())!;
        Assert.That(e.Message, Does.Contain("no position").And.Contain($"holds {value} at rank {n / 2},").And.Contain($"text of {textLength} symbols").And.Contain("damaged"), e.Message);
        Assert.Throws<InvalidDataException>(() => index.KCommon());
        Assert.Throws<InvalidDataException>(() => index.PrepareCounting(), "the failure is repeated: nothing half built is kept");
        using EsaSuffixTree whole2 = CollectionSupport.Open(cell.Target);
        CollectionIndex intact = CollectionIndex.Open(whole2);
        intact.PrepareCounting();
        Assert.That(intact.CountDocuments("ACGTA", StrandMode.Forward, StrandAlphabet.Dna), Is.GreaterThanOrEqualTo(0));
    }

    [Test]
    public void ASuffixArrayEntryThatIsASeparator_IsRefusedByName_WhenAHitIsMappedToItsDocument_AndNotWhenOnlyTheSliceIsCounted()
    {
        using var cell = new SampledCell(20_000, 40, 0x5337_5002UL);
        long lo, hi, separatorAt;
        using (EsaSuffixTree whole = CollectionSupport.Open(cell.Target))
        {
            Assert.That(whole.Index.TryMatch("A", out lo, out hi), Is.True);
            var text = new char[2_000];
            Assert.That(((ISuffixIndex)whole).Text.CopyTo(0, text), Is.EqualTo(text.Length));
            separatorAt = Array.IndexOf(text, '#');
            Assert.That(separatorAt, Is.GreaterThan(0), "the first 2,000 letters hold a border of the 40 documents");
        }

        using var dir = new TempDir();
        long rank = lo + ((hi - lo) / 2);
        string path = Damaged(cell, rank, (uint)separatorAt, dir.Path);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        CollectionIndex index = CollectionIndex.Open(tree);
        Assert.That(index.LongCount("A", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(hi - lo + 1), "the slice is counted from the intervals: no position is read");
        var hits = new CollectionHit[hi - lo + 1];
        foreach (Action call in new Action[]
        {
            () => index.Locate("A", StrandMode.Forward, StrandAlphabet.Dna, 0, hits),
            () => index.ListDocuments("A", StrandMode.Forward, StrandAlphabet.Dna, 0, new long[64]),
        })
        {
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => call())!;
            Assert.That(e.Message, Does.Contain("is not a letter of a document").And.Contain($"text position {separatorAt}").And.Contain("damaged"), e.Message);
        }
    }

    [Test]
    public void AFirstLIndexOutsideItsInterval_IsRefusedByName_WhereTheStoredCountReadsIt()
    {
        using var cell = new SampledCell(20_000, 40, 0x5337_5003UL);
        using var dir = new TempDir();
        int checkedPatterns = 0;
        using EsaSuffixTree whole = CollectionSupport.Open(cell.Target);
        CollectionIndex intact = CollectionIndex.Open(whole);
        EsaIndex index = whole.Index;
        var text = new char[8_000];
        Assert.That(((ISuffixIndex)whole).Text.CopyTo(0, text), Is.EqualTo(text.Length));
        OracleSection child = SesaOracle.FromBytes(File.ReadAllBytes(cell.Target)).Get(6);
        Assert.That((child.ElemWidth, child.Codec), Is.EqualTo((4, 2)), "the child table of a container of this size: 4-byte cells, tagged");
        for (int at = 0; at + 7 <= text.Length && checkedPatterns < 3; at++)
        {
            // a pattern inside the edge to an interval of two leaves (its label is longer than the pattern); the two values that no first l-index of [lo, hi] can have (lo and hi + 1)
            string pattern = new(text, at, 7);
            if (pattern.Contains('#') || !index.TryMatch(pattern, out long lo, out long hi) || hi != lo + 1 || index.Lcp[hi] <= pattern.Length) continue;
            long after = hi + 1 <= index.TextLength ? index.Lcp[hi + 1] : -1;
            bool lastChild = after < index.Lcp[lo];
            long cellAt = lastChild ? lo : hi;
            long expected = intact.CountDocuments(pattern, StrandMode.Forward, StrandAlphabet.Dna);
            foreach (long value in new[] { lo, hi + 1 })
            {
                byte[] image = File.ReadAllBytes(cell.Target);
                BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan((int)(child.Offset + (4 * cellAt)), 4), (uint)value);
                string path = Path.Combine(dir.Path, $"child-{checkedPatterns}-{value}.sesa");
                File.WriteAllBytes(path, image);
                using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
                CollectionIndex damaged = CollectionIndex.Open(tree);
                damaged.PrepareCounting();
                InvalidDataException e = Assert.Throws<InvalidDataException>(() => damaged.CountDocuments(pattern, StrandMode.Forward, StrandAlphabet.Dna), $"{pattern} [{lo}, {hi}] with the first l-index {value}: the intact container says {expected}")!;
                Assert.That(e.Message, Does.Contain("damaged"), "refused by name: by the child table that finds the interval (its message), or by the stored count (the first l-index and the interval): " + e.Message);
            }

            checkedPatterns++;
        }

        Assert.That(checkedPatterns, Is.EqualTo(3), "three patterns of 7 letters whose interval has two leaves and a longer label were found in 8,000 letters");
    }
}
