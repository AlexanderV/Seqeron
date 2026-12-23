using System.Buffers.Binary;
using System.Text.Json;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, deliverable B and rows R7 (b), R8, R18: the optional section <c>COLLECTION</c> (kind 16) and container format 1.2. The bytes of the section are pinned from hand computation; the version word is 1.2 exactly when the
/// section is present; the reader refuses a damaged section by name at the Sections level (the CRC, the shape of the entry, the payload against the entry, DOCMAP) and at the Structure level (the letter stands exactly before every
/// start but the first and nowhere else); an independent Python parser of the section (<c>analysis/s3/s36/collection_section.py</c>, no line of the product) gives the same verdict and the same facts as the reader.
/// </summary>
[TestFixture]
public class CollectionSectionTests
{
    // entry field offsets inside the 64-byte table entry
    private const int FlagsAt = 4, LengthAt = 16, CountAt = 24, ElemWidthAt = 32, CodecAt = 36, Param0At = 40, Param1At = 48, CrcAt = 56;

    private static readonly string[] Known = ["AB", "", "C", "BAB"];

    private static byte[] Image(string[]? docs = null, char sep = CollectionSupport.Sep, int v = 3)
    {
        using var dir = new TempDir();
        return CollectionSupport.Build(dir, docs ?? Known, sep, v: v).Container;
    }

    private static void Set(byte[] image, int kind, int field, long value, int bytes)
    {
        OracleSection s = SesaOracle.FromBytes(image).Get(kind);
        Span<byte> at = image.AsSpan(128 + (64 * s.Index) + field, bytes);
        if (bytes == 8) BinaryPrimitives.WriteInt64LittleEndian(at, value);
        else BinaryPrimitives.WriteInt32LittleEndian(at, (int)value);
    }

    private static InvalidDataException Refused(byte[] image, EsaValidationLevel level)
    {
        using var dir = new TempDir();
        string path = dir.File("x.sesa");
        File.WriteAllBytes(path, image);
        return Assert.Throws<InvalidDataException>(() => CollectionSupport.Open(path, level).Dispose())!;
    }

    private static void Opens(byte[] image, EsaValidationLevel level)
    {
        using var dir = new TempDir();
        string path = dir.File("x.sesa");
        File.WriteAllBytes(path, image);
        CollectionSupport.Open(path, level).Dispose();
    }

    [Test]
    public void TheBytes_OfTheSection_ArePinned()
    {
        // hand computation (ADR-006 6.1 as registered for S3.6): documents AB, (empty), C, BAB with '#' (0x23): the text is AB##C#BAB, r = 4; the payload is
        // u16 1, u16 0, u32 0x23, u64 4 = 01 00 | 00 00 | 23 00 00 00 | 04 00 00 00 00 00 00 00
        byte[] image = Image();
        SesaOracle o = SesaOracle.FromBytes(image);
        OracleSection c = o.Get(CollectionSupport.KindCollection);
        Assert.That(Convert.ToHexString(o.Payload(c)), Is.EqualTo("01000000230000000400000000000000"));
        Assert.That((c.Flags, c.Length, c.Count, c.ElemWidth, c.Codec, c.Param0, c.Param1, c.Reserved), Is.EqualTo((2, 16L, 4L, 0, 1, 0x23L, 0L, 0u)), "the entry: HAS_CRC, REQUIRED clear, 16 bytes, COUNT = documents, no elements, codec 1, PARAM0 = the letter");
        Assert.That(c.Crc, Is.EqualTo(SesaOracle.Crc32cBitwise(o.Payload(c))), "the CRC-32C of the payload, by the definition");
        Assert.That(c.Offset % 64, Is.Zero, "64-byte aligned");
        Assert.That(Convert.ToHexString(o.Payload(CollectionSupport.KindCollection)), Is.EqualTo(Convert.ToHexString(CollectionSupport.SectionPayload('#', 4))), "the helper of the tests writes the same layout");
        Assert.That(o.VersionMinor, Is.EqualTo(2), "format 1.2");

        // one document: the letter is not in the text, the section is there all the same
        byte[] one = Image(["ABC"]);
        SesaOracle p = SesaOracle.FromBytes(one);
        Assert.That(Convert.ToHexString(p.Payload(CollectionSupport.KindCollection)), Is.EqualTo("01000000230000000100000000000000"));
        Assert.That(p.Sigma, Is.EqualTo(3), "ABC: the letter '#' is not in the alphabet of a collection of one document");

        // another letter
        Assert.That(Convert.ToHexString(SesaOracle.FromBytes(Image(Known, '|')).Payload(CollectionSupport.KindCollection)), Is.EqualTo("010000007C0000000400000000000000"));
    }

    [Test]
    public void TheSection_FollowsDocMap_PrecedesSa_AndEveryOtherSectionIsTheSectionOfTheContainerOfTheText()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "", "GGT", "TTTACG", "A"];
        var sep = CollectionSupport.Build(dir, docs, '#', v: 2, tag: "a");
        CollectionLayout layout = CollectionSupport.Layout(docs);
        var plain = IngestBuild.FromText(dir, System.Text.Encoding.Latin1.GetBytes(layout.Text), SesaRun.Tiny(2), "b");
        SesaOracle a = SesaOracle.FromBytes(plain.Container), b = SesaOracle.FromBytes(sep.Container);
        List<OracleSection> sb = b.Sections;
        int at = sb.FindIndex(s => s.Kind == CollectionSupport.KindCollection);
        Assert.That(sb[at - 1].Kind, Is.EqualTo(14), "COLLECTION follows DOCMAP");
        Assert.That(sb[at + 1].Kind, Is.EqualTo(3), "and precedes SA");
        Assert.That(b.SectionCount, Is.EqualTo(a.SectionCount + 2), "two sections more than the container of the same text");
        foreach (OracleSection s in a.Sections)
        {
            OracleSection t = sb.Single(x => x.Kind == s.Kind);
            Assert.That((t.Flags, t.Length, t.Count, t.ElemWidth, t.Codec, t.Param0, t.Param1, t.Crc), Is.EqualTo((s.Flags, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc)), $"the entry of section {s.Kind}");
            Assert.That(b.Payload(t).AsSpan().SequenceEqual(a.Payload(s)), Is.True, $"the payload of section {s.Kind}");
        }

        Assert.That(b.TextSha256, Is.EqualTo(a.TextSha256), "the text of the collection is the text with its separators");
        Assert.That(b.Sigma, Is.EqualTo(a.Sigma));
        Assert.That(b.HeaderCrc, Is.EqualTo(b.ExpectedHeaderCrc()));
    }

    [Test]
    public void TheVersion_IsOneTwo_ExactlyWhenTheSectionIsThere()
    {
        using var dir = new TempDir();
        string[] docs = ["ACG", "TT", "A"];
        Assert.That(SesaOracle.FromBytes(CollectionSupport.Build(dir, docs, '#', tag: "a").Container).VersionMinor, Is.EqualTo(2));
        Assert.That(SesaOracle.FromBytes(CollectionSupport.Build(dir, docs, null, tag: "b").Container).VersionMinor, Is.EqualTo(1), "a record table and no separator: 1.1 as before");
        Assert.That(SesaOracle.FromBytes(CollectionSupport.Build(dir, docs, null, table: false, tag: "c").Container).VersionMinor, Is.EqualTo(0), "no table: 1.0 as before");
        Assert.That(SesaOracle.FromBytes(IngestBuild.FromFasta(dir, [], CollectionSupport.Options('#'), SesaRun.Tiny(1), "d").Container).VersionMinor, Is.EqualTo(0), "no record, no table, no section: the container of the empty text, 1.0");
    }

    [Test]
    public void ASectionOf12_NeedsAVersionWordOf12_AndALaterMinorIsOpened()
    {
        byte[] image = Image();
        // 1.2 container whose version word says 1.1 or 1.0: damage at the Header level
        foreach (ushort minor in new ushort[] { 0, 1 })
        {
            byte[] bad = (byte[])image.Clone();
            BinaryPrimitives.WriteUInt16LittleEndian(bad.AsSpan(10), minor);
            SesaTestFile.ResealHeader(bad);
            InvalidDataException e = Refused(bad, EsaValidationLevel.Header);
            Assert.That(e.Message, Does.Contain("1.2").Or.Contain("version"), $"minor {minor}");
        }

        // a 1.2 word without the section is a later minor and is opened as the major version says, whatever it uses (the S2.7 test ALaterMinor_IsOpened_WhateverItUses_AtEveryLevel pins it: the reader is not asked for a feature of a minor above 1.1)
        using var dir = new TempDir();
        byte[] noSection = CollectionSupport.Build(dir, Known, null, tag: "n").Container;
        BinaryPrimitives.WriteUInt16LittleEndian(noSection.AsSpan(10), 2);
        SesaTestFile.ResealHeader(noSection);
        Opens(noSection, EsaValidationLevel.Structure);

        // a later minor is opened as the major version says
        byte[] later = (byte[])image.Clone();
        BinaryPrimitives.WriteUInt16LittleEndian(later.AsSpan(10), 3);
        SesaTestFile.ResealHeader(later);
        Opens(later, EsaValidationLevel.Structure);
    }

    [Test]
    public void ADamagedSection_IsRefusedByName_AtTheSectionsLevel()
    {
        int refused = 0;
        void Case(string what, Action<byte[]> damage, bool reseal, string expect)
        {
            byte[] image = Image();
            damage(image);
            if (reseal) SesaTestFile.Reseal(image);
            else SesaTestFile.ResealHeader(image);
            InvalidDataException e = Refused(image, EsaValidationLevel.Sections);
            Assert.That(e.Message, Does.Contain("COLLECTION").IgnoreCase.And.Contain(expect).IgnoreCase, what);
            refused++;
        }

        int KPayload() => (int)SesaOracle.FromBytes(Image()).Get(CollectionSupport.KindCollection).Offset;
        int payloadAt = KPayload();
        Case("a payload byte flipped, the CRC of the table left as it was", i => i[payloadAt + 12] ^= 1, reseal: false, "CRC");
        Case("the version of the payload is 2", i => i[payloadAt] = 2, reseal: true, "version");
        Case("the flags of the payload are 1", i => i[payloadAt + 2] = 1, reseal: true, "flags");
        Case("the letter of the payload differs from PARAM0", i => i[payloadAt + 4] = (byte)'A', reseal: true, "separator");
        Case("the letter of the payload and PARAM0 are 0x20", i => { i[payloadAt + 4] = 0x20; Set(i, 16, Param0At, 0x20, 8); }, reseal: true, "separator");
        Case("the letter is 0x7F", i => { i[payloadAt + 4] = 0x7F; Set(i, 16, Param0At, 0x7F, 8); }, reseal: true, "separator");
        Case("the number of documents of the payload differs from COUNT", i => i[payloadAt + 8] = 5, reseal: true, "documents");
        Case("COUNT and the payload say 5 documents, DOCMAP lists 4", i => { i[payloadAt + 8] = 5; Set(i, 16, CountAt, 5, 8); }, reseal: true, "DOCMAP");
        Case("COUNT and the payload say 0 documents", i => { i[payloadAt + 8] = 0; Set(i, 16, CountAt, 0, 8); }, reseal: true, "documents");
        Case("ELEM_WIDTH is 4", i => Set(i, 16, ElemWidthAt, 4, 4), reseal: true, "ELEM_WIDTH");
        Case("the codec is 2", i => Set(i, 16, CodecAt, 2, 4), reseal: true, "codec");
        Case("PARAM1 is 1", i => Set(i, 16, Param1At, 1, 8), reseal: true, "PARAM1");
        Case("the CRC flag is clear (and the CRC field zero, as a table without CRC has it)", i => { Set(i, 16, FlagsAt, 0, 4); Set(i, 16, CrcAt, 0, 4); }, reseal: false, "HAS_CRC");
        Case("the length is 24", i => Set(i, 16, LengthAt, 24, 8), reseal: true, "LENGTH");
        Case("a DOCMAP that is not there (its kind is 99)", i => Set(i, 14, 0, 99, 4), reseal: true, "DOCMAP");
        Case("a second section of kind 16 (BUILD_INFO becomes one)", i => Set(i, 11, 0, 16, 4), reseal: true, "twice");
        Case("REQUIRED is set on the section", i => Set(i, 16, FlagsAt, 3, 4), reseal: true, "REQUIRED");
        Assert.That(refused, Is.EqualTo(17));
    }

    [Test]
    public void ADamagedSection_IsRefusedByName_AtTheStructureLevel()
    {
        int refused = 0;
        byte[] baseImage = Image();
        SesaOracle o = SesaOracle.FromBytes(baseImage);
        int docAt = (int)o.Get(14).Offset;
        int textAt = (int)o.Get(1).Offset;
        int countsAt = (int)o.Get(13).Offset;
        int bits = (int)o.Get(1).Param0;
        // the text is AB##C#BAB; the letters of the alphabet are # A B C (0..3, 2 bits): the separators are at 2, 3 and 5
        void Case(string what, Action<byte[]> damage, string expect)
        {
            byte[] image = (byte[])baseImage.Clone();
            damage(image);
            SesaTestFile.Reseal(image);
            Opens(image, EsaValidationLevel.Sections); // the Sections level is satisfied: it is the content that is wrong
            InvalidDataException e = Refused(image, EsaValidationLevel.Structure);
            Assert.That(e.Message, Does.Contain(expect).IgnoreCase, what);
            refused++;
        }

        Case("the start of document 2 moved by one", i => i[docAt + 8] += 1, "COLLECTION");
        Case("two documents with the same start (start 2 = start 1)", i => i[docAt + 8] = i[docAt + 4], "COLLECTION");
        Case("the letter of the section is A (entry and payload): it stands nowhere before a start", i => { i[(int)o.Get(16).Offset + 4] = (byte)'A'; Set(i, 16, Param0At, 'A', 8); }, "COLLECTION");
        Case("the symbol at the separator before document 3 is another letter (position 5 becomes symbol 1)", i => SetSymbol(i, textAt, bits, 5, 1), "COLLECTION");
        Case("the count of the separator symbol in COUNTS is 4, not 3 (and the count of B is 2, so that the counts still sum to the length of the text)", i => { i[countsAt] = 4; i[countsAt + 16] = 2; }, "COLLECTION");
        Assert.That(refused, Is.EqualTo(5));

        // an extra separator letter inside a document, COUNTS and SHA left: the letter is no longer "nowhere else"; refused by the pass over the arrays (the counts of the text) at least
        byte[] extra = (byte[])baseImage.Clone();
        SetSymbol(extra, textAt, bits, 0, 0);
        SesaTestFile.Reseal(extra);
        Assert.That(Refused(extra, EsaValidationLevel.Structure).Message, Is.Not.Empty);
    }

    [Test]
    public void TheLetterAndTheCounts_OfTheSection_AreCheckedAgainstTheText_InBothDirections()
    {
        int refused = 0;
        void Refuses(string what, byte[] image, string expect)
        {
            SesaTestFile.Reseal(image);
            Opens(image, EsaValidationLevel.Sections);
            InvalidDataException e = Refused(image, EsaValidationLevel.Structure);
            Assert.That(e.Message, Does.Contain(expect).IgnoreCase, what);
            refused++;
        }

        // two documents and a letter that is not a letter of the text: the alphabet must hold it
        byte[] two = Image(["AC", "GT"]);
        int at2 = (int)SesaOracle.FromBytes(two).Get(16).Offset;
        two[at2 + 4] = (byte)'Z';
        Set(two, 16, Param0At, 'Z', 8);
        Refuses("the letter Z is not in the alphabet of a collection of two documents", two, "alphabet");

        // one document whose text holds the letter of the section: the text holds no separator
        byte[] one = Image(["ACG"]);
        int at1 = (int)SesaOracle.FromBytes(one).Get(16).Offset;
        one[at1 + 4] = (byte)'C';
        Set(one, 16, Param0At, 'C', 8);
        Refuses("one document and a text that holds the letter", one, "one document");

        // the first two documents start at the same position
        byte[] same = Image();
        int docAt = (int)SesaOracle.FromBytes(same).Get(14).Offset;
        same[docAt + 4] = same[docAt];
        Refuses("document 1 starts where document 0 starts", same, "COLLECTION");

        // fewer separators in COUNTS than documents - 1 (the counts still sum to the length of the text)
        byte[] fewer = Image();
        int countsAt = (int)SesaOracle.FromBytes(fewer).Get(13).Offset;
        fewer[countsAt] = 2;
        fewer[countsAt + 16] = 4;
        Refuses("COUNTS says two separators, a collection of four documents holds three", fewer, "separator");

        // COUNTS is not there: the text is scanned, and a text with one separator too many is refused by the section's own check
        foreach (bool extra in new[] { false, true })
        {
            byte[] noCounts = Image();
            SesaOracle o = SesaOracle.FromBytes(noCounts);
            Set(noCounts, 13, 0, 99, 4);
            if (extra) SetSymbol(noCounts, (int)o.Get(1).Offset, (int)o.Get(1).Param0, 0, 0);
            SesaTestFile.Reseal(noCounts);
            if (!extra)
            {
                Opens(noCounts, EsaValidationLevel.Structure);
                continue;
            }

            Assert.That(Refused(noCounts, EsaValidationLevel.Structure).Message, Does.Contain("COLLECTION").And.Contain("separator letters"), "four separators in the text of a collection of four documents");
            refused++;
        }

        Assert.That(refused, Is.EqualTo(5));
    }

    [Test]
    public void TheSection_IsRefusedByName_ForEveryWrongLengthAndDirection()
    {
        void Refuses(string what, Action<byte[]> damage, string expect)
        {
            byte[] image = Image();
            damage(image);
            SesaTestFile.Reseal(image);
            Assert.That(Refused(image, EsaValidationLevel.Sections).Message, Does.Contain("COLLECTION").IgnoreCase.And.Contain(expect).IgnoreCase, what);
        }

        int at = (int)SesaOracle.FromBytes(Image()).Get(16).Offset;
        Refuses("a section of 8 bytes (the 8 bytes after it are zero, as the gaps between sections are)", i => { Set(i, 16, LengthAt, 8, 8); Array.Clear(i, at + 8, 8); }, "LENGTH");
        Refuses("the payload version is 0", i => i[at] = 0, "version");
        Refuses("the payload letter is below the letter of the entry", i => i[at + 4] = (byte)'!', "separator");
        Refuses("the payload counts fewer documents than the entry", i => i[at + 8] = 3, "documents");
        Refuses("ELEM_WIDTH is 1", i => Set(i, 16, ElemWidthAt, 1, 4), "ELEM_WIDTH");
        Refuses("ELEM_WIDTH is 2", i => Set(i, 16, ElemWidthAt, 2, 4), "ELEM_WIDTH");
        Refuses("the codec is 0", i => Set(i, 16, CodecAt, 0, 4), "codec");
        Refuses("PARAM1 is 2", i => Set(i, 16, Param1At, 2, 8), "PARAM1");
        Refuses("the entry says COUNT 3 and DOCMAP lists 4 (the payload agrees with the entry)", i => { i[at + 8] = 3; Set(i, 16, CountAt, 3, 8); }, "DOCMAP");
        Refuses("COUNT 5, the payload 5, DOCMAP lists 4 (the larger number)", i => { i[at + 8] = 5; Set(i, 16, CountAt, 5, 8); }, "DOCMAP");

        // the entry says 4, the payload and DOCMAP say 3 (a container of three documents whose entry COUNT was raised): the two copies of the number must agree
        byte[] three = Image(["AB", "", "C"]);
        Set(three, 16, CountAt, 4, 8);
        SesaTestFile.Reseal(three);
        Assert.That(Refused(three, EsaValidationLevel.Sections).Message, Does.Contain("COLLECTION").And.Contain("documents").And.Contain("COUNT"), "the payload is smaller than the entry");
    }

    [Test]
    public void ADocMapWhoseFirstStartIsNotZero_OpenedAtTheHeaderLevel_NeverGivesADocumentToAPositionBeforeIt()
    {
        using var dir = new TempDir();
        byte[] image = CollectionSupport.Build(dir, ["ACGTACGTACGTACGT", "TT"], '#').Container;
        int docAt = (int)SesaOracle.FromBytes(image).Get(14).Offset;
        image[docAt] = 3; // the first document starts at 3, leaves 13 letters before the next start: positions 0, 1 and 2 belong to no document
        SesaTestFile.Reseal(image);
        string path = dir.File("damaged.sesa");
        File.WriteAllBytes(path, image);
        using EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Header);
        DocumentMap map = DocumentMap.Of(tree)!;
        for (long p = 0; p < 3; p++) Assert.That(map.DocumentOf(p, out long o), Is.EqualTo(-1), $"position {p}: no document owns it (offset {o})");
        Assert.That(map.DocumentOf(3), Is.EqualTo(0));

        // and a start that leaves no room for its document is damage that Length names
        byte[] tight = CollectionSupport.Build(dir, ["ACGT", "TT"], '#', tag: "t").Container;
        int docAt2 = (int)SesaOracle.FromBytes(tight).Get(14).Offset;
        tight[docAt2] = 9;
        SesaTestFile.Reseal(tight);
        string path2 = dir.File("tight.sesa");
        File.WriteAllBytes(path2, tight);
        using EsaSuffixTree tree2 = CollectionSupport.Open(path2, EsaValidationLevel.Header);
        DocumentMap map2 = DocumentMap.Of(tree2)!;
        Assert.Throws<InvalidDataException>(() => map2.Length(0));
    }

    private static void SetSymbol(byte[] image, int textAt, int bits, int position, int symbol)
    {
        for (int j = 0; j < bits; j++)
        {
            long bit = ((long)position * bits) + j;
            int index = textAt + (int)(bit >> 3), shift = 7 - (int)(bit & 7);
            int wanted = (symbol >> (bits - 1 - j)) & 1;
            image[index] = (byte)((image[index] & ~(1 << shift)) | (wanted << shift));
        }
    }

    [Test]
    public void ATableThatRecordsAZeroLength_IsAccepted_ByTheStructureLevel()
    {
        using var dir = new TempDir();
        foreach (string[] docs in new[] { new[] { "", "AC" }, ["AC", ""], ["", "", ""], ["AC", "", "", "G"], [""], ["", ""] })
        {
            var built = CollectionSupport.Build(dir, docs, '#', tag: $"z{docs.Length}{docs[0].Length}");
            using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
            DocumentMap? map = DocumentMap.Of(tree);
            Assert.That(map!.Count, Is.EqualTo(docs.Length));
            for (int k = 0; k < docs.Length; k++) Assert.That(map.Length(k), Is.EqualTo(docs[k].Length), $"[{string.Join("|", docs)}] document {k}");
        }
    }

    [Test]
    public void PythonParser_AgreesWithTheReader() => RunPythonComparison(40, S3Seeds.Default, "default");

    internal static void RunPythonComparison(int collections, ulong seed, string stage)
    {
        string script = Path.Combine(CollectionSupport.AnalysisDirectory(), "collection_section.py");
        using var dir = new TempDir();
        int valid = 0, damaged = 0, agreed = 0;
        var damages = new List<(string What, Func<byte[], string[], byte[]> Make)>
        {
            ("start moved", (i, d) => { SesaOracle o = SesaOracle.FromBytes(i); i[(int)o.Get(14).Offset + 4] += 1; SesaTestFile.Reseal(i); return i; }),
            ("letter changed in the section", (i, d) => { SesaOracle o = SesaOracle.FromBytes(i); i[(int)o.Get(16).Offset + 4] = (byte)'A'; Set(i, 16, Param0At, 'A', 8); SesaTestFile.Reseal(i); return i; }),
            ("payload bit flipped", (i, d) => { SesaOracle o = SesaOracle.FromBytes(i); i[(int)o.Get(16).Offset + 12] ^= 1; return i; }),
            ("version word 1.1", (i, d) => { BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1); SesaTestFile.ResealHeader(i); return i; }),
            ("a letter of the text replaced by the separator", (i, d) =>
            {
                string text = CollectionSupport.Layout(d).Text;
                int at = text.IndexOfAny(text.Where(c => c != '#').Distinct().ToArray());
                SesaOracle o = SesaOracle.FromBytes(i);
                SetSymbol(i, (int)o.Get(1).Offset, (int)o.Get(1).Param0, at, 0); // symbol 0 is the first letter of the alphabet: '#' when the text has two documents or more
                SesaTestFile.Reseal(i);
                return i;
            }),
        };

        int n = 0;
        foreach (string[] docs in CollectionSupport.Collections(seed, collections, 40))
        {
            byte[] image = Image(docs, v: n);
            string path = dir.File($"c{n}.sesa");
            File.WriteAllBytes(path, image);
            JsonElement j = RunParser(script, path);
            using (EsaSuffixTree tree = CollectionSupport.Open(path))
            {
                DocumentMap map = DocumentMap.Of(tree)!;
                Assert.That(j.GetProperty("valid").GetBoolean(), Is.True, $"collection {n}: {j}");
                Assert.That(j.GetProperty("separator").GetInt32(), Is.EqualTo(map.Separator!.Value), $"collection {n}: the letter");
                Assert.That(j.GetProperty("documents").GetInt64(), Is.EqualTo(map.Count));
                Assert.That(j.GetProperty("minor").GetInt32(), Is.EqualTo(2));
                Assert.That(j.GetProperty("starts").EnumerateArray().Select(x => x.GetInt64()).ToArray(), Is.EqualTo(Enumerable.Range(0, (int)map.Count).Select(k => map.Start(k)).ToArray()), $"collection {n}: the starts");
                Assert.That(j.GetProperty("lengths").EnumerateArray().Select(x => x.GetInt64()).ToArray(), Is.EqualTo(Enumerable.Range(0, (int)map.Count).Select(k => map.Length(k)).ToArray()), $"collection {n}: the lengths");
                Assert.That(j.GetProperty("names").EnumerateArray().Select(x => x.GetString()).ToArray(), Is.EqualTo(Enumerable.Range(0, (int)map.Count).Select(k => map.Name(k)).ToArray()), $"collection {n}: the names");
                OracleSection s = SesaOracle.FromBytes(image).Get(CollectionSupport.KindCollection);
                Assert.That((j.GetProperty("offset").GetInt64(), j.GetProperty("length").GetInt64(), j.GetProperty("crc").GetInt64()), Is.EqualTo((s.Offset, s.Length, (long)s.Crc)));
            }

            valid++;
            agreed++;
            if (n % 2 == 0)
            {
                int pick = (n / 2) % damages.Count;
                bool needsTwo = pick is 0 or 4; // a start to move and a separator letter to put into the text: two documents and a letter that is not one
                if (needsTwo && (docs.Length < 2 || CollectionSupport.Layout(docs).Text.All(c => c == '#'))) pick = 2;
                (string what, Func<byte[], string[], byte[]> make) = damages[pick];
                byte[] bad = make((byte[])image.Clone(), docs);
                string badPath = dir.File($"b{n}.sesa");
                File.WriteAllBytes(badPath, bad);
                JsonElement k = RunParser(script, badPath);
                bool pythonValid = k.GetProperty("valid").GetBoolean();
                bool readerOpens;
                try
                {
                    CollectionSupport.Open(badPath, EsaValidationLevel.Structure).Dispose();
                    readerOpens = true;
                }
                catch (InvalidDataException)
                {
                    readerOpens = false;
                }

                Assert.That(pythonValid, Is.EqualTo(readerOpens), $"collection {n}, damage '{what}': the parser says valid={pythonValid} ({k}), the reader opens={readerOpens}");
                Assert.That(pythonValid, Is.False, $"collection {n}, damage '{what}' is damage");
                damaged++;
                agreed++;
                File.Delete(badPath);
            }

            File.Delete(path);
            n++;
        }

        Assert.That(valid, Is.EqualTo(collections));
        TestContext.Out.WriteLine($"S36-PYTHON stage={stage} containers={valid} damaged={damaged} agreed={agreed} disagreements=0");
    }

    private static JsonElement RunParser(string script, string path)
    {
        (int exit, string output, string error) = CollectionSupport.Python([script, path]);
        Assert.That(exit, Is.EqualTo(0), error + output);
        return JsonDocument.Parse(output).RootElement.Clone();
    }
}
