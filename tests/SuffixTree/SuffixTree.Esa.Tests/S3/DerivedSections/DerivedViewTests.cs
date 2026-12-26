using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, rows R7 and R8: the readers of the three sections at their boundaries and on damaged payloads, over memory the test owns (the same readers that <see cref="CollectionIndex"/> and <see cref="DocumentMap"/> attach): the range of every index, the refusal of a value that is not
/// a document or a count above r by name (a reader of a container opened at the Header level meets the payload with nothing checked), and the exact edges of the packed entries.
/// </summary>
[TestFixture]
public unsafe class DerivedViewTests
{
    private static byte[] Pinned(byte[] bytes)
    {
        byte[] pinned = GC.AllocateArray<byte>(bytes.Length, pinned: true);
        bytes.CopyTo(pinned, 0);
        return pinned;
    }

    [Test]
    public void ADocArrayView_RefusesAValueThatIsNoDocument_ByName_OnEveryRead()
    {
        foreach (int r in new[] { 3, 5, 6, 7, 9 })
        {
            int w = PackedOracle.ArrayWidth(r);
            long top = (1L << w) - 1;
            for (long bad = r; bad <= top; bad++)
            {
                long[] values = [0, 1 % r, bad, 0, 1 % r];
                byte[] payload = Pinned(PackedOracle.Pack(values, w));
                fixed (byte* p = payload)
                {
                    var view = new DocArrayView(p, values.Length, r);
                    InvalidDataException get = Assert.Throws<InvalidDataException>(() => view.Get(2))!;
                    Assert.That(get.Message, Does.Contain("DOCARRAY").And.Contain($"document {bad}").And.Contain("rank 2"), $"r = {r}, value {bad}");
                    var buffer = new uint[5];
                    InvalidDataException copy = Assert.Throws<InvalidDataException>(() => view.CopyTo(0, buffer))!;
                    Assert.That(copy.Message, Does.Contain("DOCARRAY").And.Contain("rank 2"));
                    Assert.DoesNotThrow(() => view.CopyTo(3, buffer.AsSpan(0, 2)), "the entries after the bad one are read");
                    Assert.That(view.Get(0), Is.Zero);
                }
            }
        }
    }

    [Test]
    public void ADocArrayView_ChecksTheRangeOfEveryIndex_ByParamName()
    {
        long[] values = [2, 0, 1, 2, 1, 0, 2];
        byte[] payload = Pinned(PackedOracle.Pack(values, 2));
        fixed (byte* p = payload)
        {
            var view = new DocArrayView(p, values.Length, 3);
            Assert.That((view.Ranks, view.Width), Is.EqualTo((7L, 2)));
            Assert.That(Enumerable.Range(0, 7).Select(i => view.Get(i)), Is.EqualTo(values));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.Get(-1))!.ParamName, Is.EqualTo("rank"));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.Get(7))!.ParamName, Is.EqualTo("rank"));
            var all = new uint[7];
            view.CopyTo(0, all);
            Assert.That(all, Is.EqualTo(values.Select(v => (uint)v)));
            var last = new uint[2];
            view.CopyTo(5, last);
            Assert.That(last, Is.EqualTo(new uint[] { 0, 2 }), "the last two entries: a range that ends exactly at the end is inside");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.CopyTo(6, last))!.ParamName, Is.EqualTo("first"));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.CopyTo(-1, last))!.ParamName, Is.EqualTo("first"));
            view.CopyTo(7, []);
            view.CopyTo(0, all.AsSpan(0, 1));
            Assert.That(all[0], Is.EqualTo(2u));
        }
    }

    [Test]
    public void ADocCountView_ChecksTheRange_AndRefusesACountAboveR_ByName()
    {
        long[] values = [0, 1, 4, 2, 0, 3, 4];
        int w = PackedOracle.CountWidth(4);
        byte[] payload = Pinned(PackedOracle.Pack([.. values, 5], w)); // one entry more than the view says: the entry 7 (value 5) is past its range
        fixed (byte* p = payload)
        {
            var view = new DocCountView(p, values.Length, 4);
            Assert.That(view.Entries, Is.EqualTo(7));
            Assert.That(Enumerable.Range(0, 7).Select(i => view.Get(i)), Is.EqualTo(values), "a count equal to r is a count");
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.Get(-1))!.ParamName, Is.EqualTo("index"));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => view.Get(7))!.ParamName, Is.EqualTo("index"));
            var wide = new DocCountView(p, values.Length + 1, 4);
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => wide.Get(7))!;
            Assert.That(e.Message, Does.Contain("DOCCOUNT").And.Contain("count 5").And.Contain("entry 7").And.Contain("4 documents"));
        }
    }

    [Test]
    public void ADocBitsView_RefusesAVectorThatGivesNoDocument_ByName()
    {
        // a vector without the start 0: the position 0 has no document before it
        using var dir = new TempDir();
        CollectionLayout layout = CollectionSupport.Layout(["ACG", "T"]);
        byte[] good = DerivedOracle.DocBits(layout);
        byte[] none = Pinned((byte[])good.Clone());
        none[0] &= 0xFE;
        fixed (byte* p = none)
        {
            var view = new DocBitsView(p, layout.Text.Length, 2);
            Assert.That(view.Rank(0), Is.Zero);
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => view.Colour(0))!;
            Assert.That(e.Message, Does.Contain("DOCBITS").And.Contain("position 0").And.Contain("document -1"));
        }

        // the good vector read as the vector of one document: the start of the second one gives a document number that is no document
        byte[] more = Pinned((byte[])good.Clone());
        fixed (byte* p = more)
        {
            var view = new DocBitsView(p, layout.Text.Length, 1);
            Assert.That(view.Colour(0), Is.Zero);
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => view.Colour(4))!;
            Assert.That(e.Message, Does.Contain("DOCBITS").And.Contain("document 1").And.Contain("1 documents"));
        }

        // the good vector: the exact answers at every position, the separator included
        byte[] fine = Pinned(good);
        fixed (byte* p = fine)
        {
            var view = new DocBitsView(p, layout.Text.Length, 2);
            Assert.That(Enumerable.Range(0, layout.Text.Length).Select(i => view.Colour(i)), Is.EqualTo(new long[] { 0, 0, 0, -1, 1 }));
            Assert.That((view.TextLength, view.Documents), Is.EqualTo((5L, 2L)));
            Assert.That(Enumerable.Range(0, layout.Text.Length + 2).Select(i => view.Rank(i)), Is.EqualTo(new long[] { 1, 1, 1, 1, 2, 2, 2 }));
        }
    }

    [Test]
    public void ADocumentOf_OverAVectorWithTooManyStarts_AtTheHeaderLevel_IsRefusedByName()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "GTACGT", "TTACGA"];
        IngestBuild.Built built = DerivedBuild.Of(dir, docs, '#', CollectionSections.DocBits, tag: "b");
        byte[] image = built.Container;
        OracleSection s = SesaOracle.FromBytes(image).Get(DerivedKinds.DocBits);
        image[(int)s.Offset + 1] |= 0x01; // a start at position 8 that no document has: the last letters belong to a fourth document
        string path = dir.File("bits.sesa");
        File.WriteAllBytes(path, image);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        DocumentMap map = DocumentMap.Of(tree)!;
        long last = map.TextLength - 1;
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => map.DocumentOf(last))!;
        Assert.That(e.Message, Does.Contain("DOCBITS"));
        Assert.That(map.DocumentOf(2), Is.Zero, "the first document is still the first");
    }

    [Test]
    public void TheDocBitsPass_RefusesStartsThatDoNotIncreaseStrictly_ByName()
    {
        // the legacy form shares a start between an empty document and the next one: a bit vector cannot hold it
        using MemoryCollection legacy = MemoryCollection.Of(["AC", string.Empty, "GT"], null);
        DocumentMap map = legacy.Index.Documents;
        byte[] payload = GC.AllocateArray<byte>((int)DerivedLayout.BitsLength(map.TextLength), pinned: true);
        fixed (byte* p = payload)
        {
            nint at = (nint)p;
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => DerivedPasses.DocBits(map, map.TextLength, (byte*)at))!;
            Assert.That(e.Message, Does.Contain("strictly").And.Contain("document 2"));
        }
    }

    [Test]
    public void TheDocArrayPass_RefusesASuffixArrayThatHoldsNoPosition_ByName_AndLeavesTheContainer()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "GTACGT"];
        IngestBuild.Built built = CollectionSupport.Build(dir, docs, '#', tag: "s");
        SesaOracle o = SesaOracle.FromBytes(built.Container);
        OracleSection sa = o.Get(3);
        foreach (long wrong in new[] { o.TextLen + 1, o.TextLen + 1000 })
        {
            byte[] image = (byte[])built.Container.Clone();
            System.Buffers.Binary.BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan((int)sa.Offset + 4), (uint)wrong); // rank 1 holds a number that is no position of the text
            string path = dir.File("sa" + wrong + ".sesa");
            File.WriteAllBytes(path, image);
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => EsaDerivedSections.AddDocArraySection(path, fsync: false))!;
            Assert.That(e.Message, Does.Contain("suffix array").And.Contain(wrong.ToString(System.Globalization.CultureInfo.InvariantCulture)));
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(image), "the container is as it was");
            Assert.That(Directory.EnumerateFiles(dir.Path).Where(x => x.Contains(".stage") || x.Contains(".bak")), Is.Empty);
        }
    }

    [Test]
    public void ADocumentOf_WithAnOffsetThatIsBeforeTheStart_AtTheHeaderLevel_IsRefusedByName()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "GTACGT", "TTACGA"]; // the starts are 0, 7 and 14; the separators stand at 6 and 13
        IngestBuild.Built built = DerivedBuild.Of(dir, docs, '#', CollectionSections.DocBits, tag: "o");
        byte[] image = built.Container;
        OracleSection s = SesaOracle.FromBytes(image).Get(DerivedKinds.DocBits);
        image[(int)s.Offset + 1] = (byte)((image[(int)s.Offset + 1] & ~(1 << 6)) | (1 << 5)); // the bit of 14 is cleared and the bit of 13 is set: the popcount is 3 and position 13 looks like a letter of the third document, one before its start
        string path = dir.File("offset.sesa");
        File.WriteAllBytes(path, image);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        DocumentMap map = DocumentMap.Of(tree)!;
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => map.DocumentOf(13, out _))!;
        Assert.That(e.Message, Does.Contain("DOCBITS").And.Contain("position 13").And.Contain("document 2"));
        Assert.That(map.DocumentOf(13), Is.EqualTo(2L), "without the offset the vector alone answers: the check that needs the table is the one that sees the damage");
    }

    [Test]
    public void AListing_OverAContainerOpenedAtTheHeaderLevel_NeverReadsOutsideItsMarks()
    {
        // the Header level does not look at the payloads: a DOCARRAY entry that is not a document must be refused by name where the listing reads it, never turn into a read outside the stamp array
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "GTACGT", "TTACGA"];
        IngestBuild.Built built = DerivedBuild.Of(dir, docs, '#', CollectionSections.DocArray, tag: "h");
        byte[] image = built.Container;
        OracleSection s = SesaOracle.FromBytes(image).Get(DerivedKinds.DocArray);
        int w = (int)s.Param0;
        Assert.That(w, Is.EqualTo(2), "three documents: two bits an entry, the value 3 is not a document");
        for (int rank = 0; rank <= SesaOracle.FromBytes(image).TextLen; rank++)
        {
            for (int b = 0; b < w; b++)
            {
                long bit = ((long)rank * w) + b;
                image[(int)s.Offset + (int)(bit >> 3)] |= (byte)(1 << (int)(bit & 7));
            }
        }

        string path = dir.File("damaged.sesa");
        File.WriteAllBytes(path, image);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        CollectionIndex index = CollectionIndex.Open(tree);
        var listed = new long[8];
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => index.ListDocuments("AC", StrandMode.Forward, StrandAlphabet.Dna, 0, listed))!;
        Assert.That(e.Message, Does.Contain("DOCARRAY"));
    }
}
