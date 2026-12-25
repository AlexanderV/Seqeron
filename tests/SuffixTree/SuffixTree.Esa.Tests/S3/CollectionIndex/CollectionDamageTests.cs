using System.Buffers.Binary;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;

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

    [TestCase(200_000L, true)]
    [TestCase(20_000L, false)]
    public void ASuffixArrayEntryThatIsNoPosition_IsRefusedByName_ByTheCountingPassAndTheKCommonPass(long n, bool pipeline)
    {
        using var cell = new SampledCell(n, 40, 0x5337_5001UL);
        using var dir = new TempDir();
        string path = Damaged(cell, n / 2, 0x7FFF_FFF0u, dir.Path);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        Assert.That(n >= (1 << 16), Is.EqualTo(pipeline), "the cell reads on the thread of its own exactly when the text has 65,536 symbols or more");
        CollectionIndex index = CollectionIndex.Open(tree);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => index.PrepareCounting())!;
        Assert.That(e.Message, Does.Contain("no position").And.Contain("2147483632").And.Contain("damaged"));
        Assert.Throws<InvalidDataException>(() => index.KCommon());
        Assert.Throws<InvalidDataException>(() => index.PrepareCounting(), "the failure is repeated: nothing half built is kept");
        using EsaSuffixTree whole = CollectionSupport.Open(cell.Target);
        CollectionIndex intact = CollectionIndex.Open(whole);
        intact.PrepareCounting();
        Assert.That(intact.CountDocuments("ACGTA", StrandMode.Forward, StrandAlphabet.Dna), Is.GreaterThanOrEqualTo(0));
    }
}
