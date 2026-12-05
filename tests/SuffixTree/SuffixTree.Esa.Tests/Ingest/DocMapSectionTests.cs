using System.Buffers.Binary;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.External.Frozen;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The DOCMAP section of the container (work package S2.11, test (e)): the round trip of names, starts and lengths, the damage corpus (every byte of the section and of its table entry, the fields one by one, each refused at the level that must see it and never accepted, never
/// a crash), a reader that does not know kind 14 (the frozen reader of format 1.0), and the version word: minor 1 exactly when the section is there.
/// </summary>
[TestFixture]
public sealed unsafe class DocMapSectionTests
{
    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static readonly byte[] s_fasta = Encoding.UTF8.GetBytes(">alpha\nACGTACGTAC\nGT\n>\n>béta ✓ \U0001F9EC\r\nTTGGCCAA\r\n\r\n>empty\n>delta\nAACC\n>");

    private static SesaBuildOptions Opts(int v = 3) => SesaRun.Tiny(v) with { MeasureRss = false };

    private static byte[] Container(string tag = "") => ContainerOf(s_fasta, new FastaOptions(), tag);

    private static byte[] ContainerOf(byte[] fasta, FastaOptions options, string tag)
    {
        using var dir = new TempDir();
        return IngestBuild.FromFasta(dir, fasta, options, Opts(), tag).Container;
    }

    // ------------------------------------------------------------------------------------------------ the round trip

    [Test]
    public void TheNamesStartsAndLengths_RoundTrip_ThroughTheReader_AtEveryLevel()
    {
        using var dir = new TempDir();
        IngestBuild.Built built = IngestBuild.FromFasta(dir, s_fasta, new FastaOptions(), Opts());
        FastaParse expected = FastaReference.Parse(s_fasta, new FastaOptions());
        Assert.That(expected.Records.Select(r => r.NameText), Is.EqualTo(new[] { "alpha", "", "béta ✓ \U0001F9EC", "empty", "delta", "" }), "the fixture: an empty name, a multi-byte name, an empty record, an empty last record");
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            using SesaFile file = SesaFile.Open(built.Target, new EsaOpenOptions { Validation = level, WorkDirectory = dir.Path });
            DocMapReader reader = DocMapReader.Open(file) ?? throw new AssertionException("no DOCMAP");
            Assert.That((reader.Count, reader.TextLength), Is.EqualTo(((long)expected.Records.Count, (long)expected.Text.Length)), level.ToString());
            for (int i = 0; i < expected.Records.Count; i++)
            {
                Assert.That((reader.Name(i), reader.Start(i), reader.Length(i)), Is.EqualTo((expected.Records[i].NameText, expected.Records[i].Start, expected.Records[i].Length)), $"{level} record {i}");
                Assert.That(reader.NameBytes(i).ToArray(), Is.EqualTo(expected.Records[i].Name), $"{level} name bytes of {i}");
            }
        }
    }

    [Test]
    public void AContainerWithoutARecordTable_HasNoDocMapReader()
    {
        using var dir = new TempDir();
        IngestBuild.Built text = IngestBuild.FromText(dir, B("mississippi"), Opts());
        using SesaFile file = SesaFile.Open(text.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = dir.Path });
        Assert.That(DocMapReader.Open(file), Is.Null);
    }

    [Test]
    public void TheReader_RefusesAnIndexOutsideTheTable_WithoutReadingOutsideIt()
    {
        using var dir = new TempDir();
        IngestBuild.Built built = IngestBuild.FromFasta(dir, s_fasta, new FastaOptions(), Opts());
        using SesaFile file = SesaFile.Open(built.Target, new EsaOpenOptions());
        DocMapReader reader = DocMapReader.Open(file)!;
        foreach (long bad in new[] { -1L, reader.Count, reader.Count + 1, long.MaxValue, long.MinValue })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Start(bad), $"Start({bad})");
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Length(bad), $"Length({bad})");
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.NameBytes(bad), $"NameBytes({bad})");
            Assert.Throws<ArgumentOutOfRangeException>(() => reader.Name(bad), $"Name({bad})");
        }
    }

    [Test]
    public void AMillionRecords_AreWrittenAndRead_AndTheStructureLevelPasses()
    {
        const int records = 1_000_000;
        var ms = new MemoryStream(records * 12);
        for (int i = 0; i < records; i++)
        {
            ms.Write(Encoding.ASCII.GetBytes($">c{i}\n"));
            ms.WriteByte((byte)"ACGT"[(i * 7) % 4]);
            ms.WriteByte((byte)'\n');
        }
        using var dir = new TempDir();
        var options = new SesaBuildOptions { MeasureRss = false, Fsync = false, Threads = 4 };
        IngestBuild.Built built = IngestBuild.FromFasta(dir, ms.ToArray(), new FastaOptions(), options);
        Assert.That(built.Result.N, Is.EqualTo(records));
        Assert.That((built.Result.DocMapRecords, built.Result.DocMapBytes), Is.EqualTo(((long)records, DocMapOracle.Length(records, Enumerable.Range(0, records).Sum(i => 1L + i.ToString(System.Globalization.CultureInfo.InvariantCulture).Length), 4))));
        using SesaFile file = SesaFile.Open(built.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = dir.Path });
        DocMapReader reader = DocMapReader.Open(file)!;
        Assert.That(reader.Count, Is.EqualTo(records));
        foreach (int i in new[] { 0, 1, 9, 10, 99_999, 500_000, 999_998, 999_999 })
        {
            Assert.That((reader.Name(i), reader.Start(i), reader.Length(i)), Is.EqualTo(($"c{i}", (long)i, 1L)), $"record {i}");
        }
        long sum = 0;
        for (long i = 0; i < reader.Count; i++) sum += reader.Length(i);
        Assert.That(sum, Is.EqualTo(records), "the lengths add up to the text");
        reader.Verify();
    }

    // ------------------------------------------------------------------------------------------------ the layout at width 5 (defined, read, not written)

    [Test]
    public void TheLayoutAtWidth5_IsReadByTheReader_ThreeBytesOfPaddingEndThePayload()
    {
        var records = new List<FastaRecord> { new(B("a"), 0, 3), new(B(""), 3, 0), new(Encoding.UTF8.GetBytes("éè"), 3, 5_000_000_000L), new(B("last"), 5_000_000_003L, 7) };
        long textLength = 5_000_000_010L;
        byte[] payload = DocMapOracle.Encode(records, 5);
        Assert.That(payload, Has.Length.EqualTo((5 * 9) + 9 + 3), "nine numbers of five bytes, nine bytes of names, three bytes of padding");
        Assert.That(payload.AsSpan(payload.Length - 3).ToArray(), Is.EqualTo(new byte[3]));
        var entry = new SesaSection(SesaFormat.KindDocMap, SesaFormat.FlagHasCrc, 4096, payload.Length, records.Count, 5, 1, 9, 0, 0);
        fixed (byte* p = payload)
        {
            DocMapReader reader = DocMapReader.Create(p, entry, textLength, 5);
            Assert.That(reader.Count, Is.EqualTo(4));
            for (int i = 0; i < records.Count; i++) Assert.That((reader.NameBytes(i).ToArray(), reader.Start(i), reader.Length(i)), Is.EqualTo((records[i].Name, records[i].Start, records[i].Length)), $"record {i}");
            reader.Verify();
        }
        payload[^1] = 1;
        fixed (byte* p = payload)
        {
            DocMapReader reader = DocMapReader.Create(p, entry, textLength, 5);
            Assert.Throws<InvalidDataException>(reader.Verify, "the padding is zero");
        }
    }

    // ------------------------------------------------------------------------------------------------ the version word

    [Test]
    public void TheMinorVersion_IsOneExactlyWhenTheSectionIsThere()
    {
        using var dir = new TempDir();
        Assert.That(SesaOracle.FromBytes(IngestBuild.FromFasta(dir, s_fasta, new FastaOptions(), Opts(), "a").Container).VersionMinor, Is.EqualTo(1));
        Assert.That(SesaOracle.FromBytes(IngestBuild.FromFasta(dir, s_fasta, new FastaOptions { RecordTable = false }, Opts(), "b").Container).VersionMinor, Is.Zero);
        Assert.That(SesaOracle.FromBytes(IngestBuild.FromText(dir, B("ACGT"), Opts(), "c").Container).VersionMinor, Is.Zero);
    }

    [Test]
    public void AContainerThatSaysMinor1_WithoutAFeature_IsRefusedAtTheHeader_AsDamage()
    {
        using var dir = new TempDir();
        byte[] image = IngestBuild.FromFasta(dir, s_fasta, new FastaOptions { RecordTable = false }, Opts(), "a").Container;
        BinaryPrimitives.WriteUInt16LittleEndian(image.AsSpan(10), 1);
        SesaTestFile.ResealHeader(image);
        Assert.That(Open(image, EsaValidationLevel.Header), Does.StartWith("InvalidDataException"), "minor 1 and no feature of 1.1");
    }

    [Test]
    public void AContainerWithTheSection_ThatSaysMinor0_IsReadAsTheReaderOf10ReadsIt_TheSectionIsIgnoredByIt()
    {
        byte[] image = Container("a");
        BinaryPrimitives.WriteUInt16LittleEndian(image.AsSpan(10), 0);
        SesaTestFile.ResealHeader(image);
        Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"));
        Assert.That(Open(image, EsaValidationLevel.Sections), Is.EqualTo("ok"), "the section is still the section: the 1.1 reader checks it whatever the word says");
    }

    [Test]
    public void TheFrozenReaderOf10_OpensTheContainer_AndIgnoresTheSection()
    {
        byte[] image = Container("a");
        fixed (byte* p = image)
        {
            Frozen10Parsed old = Sesa10HeaderReader.Parse(p, image.Length);
            SesaParsed now = SesaHeaderReader.Parse(p, image.Length);
            Assert.That(old.Sections.Select(s => s.Kind), Does.Contain(SesaFormat.KindDocMap), "the table lists the section");
            Assert.That(now.Sections.Select(s => (s.Kind, s.Offset, s.Length)), Is.EqualTo(old.Sections.Select(s => (s.Kind, s.Offset, s.Length))));
            Assert.That((old.Header.TextLength, old.Header.Sigma, old.Header.FileSize), Is.EqualTo((now.Header.TextLength, now.Header.Sigma, now.Header.FileSize)));
            Assert.That(old.Bits, Is.EqualTo(now.Bits));
            Assert.That(new string(old.Letters), Is.EqualTo(new string(now.Letters)));
        }
    }

    [Test]
    public void TheContainerOfAFasta_AnswersQueriesAsTheContainerOfTheCleanedText()
    {
        using var dir = new TempDir();
        byte[] fasta = Encoding.ASCII.GetBytes(">x\nACGTTGCAAGCT\nGGATCCA\n>y\nTTGACA\nACGTACGT\n");
        FastaOptions options = new();
        IngestBuild.Built a = IngestBuild.FromFasta(dir, fasta, options, Opts(), "f");
        IngestBuild.Built b = IngestBuild.FromText(dir, IngestBuild.Cleaned(fasta, options), Opts(), "t");
        using EsaSuffixTree withTable = EsaSuffixTreeFactory.Open(a.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = dir.Path });
        using EsaSuffixTree plain = EsaSuffixTreeFactory.Open(b.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = dir.Path });
        foreach (string pattern in new[] { "A", "AC", "ACGT", "TTG", "GATCC", "CAACG", "GCTGGA", "TGACAACGT", "X", "TT" })
        {
            Assert.That(withTable.CountOccurrences(pattern), Is.EqualTo(plain.CountOccurrences(pattern)), pattern);
            Assert.That(withTable.FindAllOccurrences(pattern).OrderBy(x => x), Is.EqualTo(plain.FindAllOccurrences(pattern).OrderBy(x => x)), pattern);
        }
        Assert.That(withTable.CountOccurrences("GCTGGA"), Is.EqualTo(1), "a match may cross the border of two records (ADR-005 section 4.2)");
    }

    // ------------------------------------------------------------------------------------------------ the damage corpus

    /// <summary>Opens the image at <paramref name="level"/>: "ok", or the type name and the message of what refused it.</summary>
    private static string Open(byte[] image, EsaValidationLevel level)
    {
        using var dir = new TempDir();
        string path = dir.File("d.sesa");
        File.WriteAllBytes(path, image);
        try
        {
            using SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = level, WorkDirectory = dir.Path });
            try
            {
                if (DocMapReader.Open(file) is { } reader)
                {
                    // the accessors never fail with anything but InvalidDataException, whatever the table says
                    for (long i = 0; i < Math.Min(reader.Count, 64); i++)
                    {
                        _ = reader.Name(i);
                        _ = reader.Start(i);
                        _ = reader.Length(i);
                    }
                }
            }
            catch (InvalidDataException)
            {
                // a damaged table that this level did not see: it is refused when it is read
            }
            return "ok";
        }
        catch (Exception e) when (e is InvalidDataException or NotSupportedException)
        {
            return e.GetType().Name + ": " + e.Message;
        }
    }

    private static (OracleSection Doc, int PayloadAt) Doc(byte[] image)
    {
        OracleSection d = SesaOracle.FromBytes(image).Get(14);
        return (d, (int)d.Offset);
    }

    private static byte[] Damaged(Action<byte[], OracleSection> damage, bool seal)
    {
        byte[] image = Container("d");
        OracleSection doc = SesaOracle.FromBytes(image).Get(14);
        damage(image, doc);
        if (seal) SesaTestFile.Reseal(image);
        return image;
    }

    [Test]
    public void EveryByteOfTheSection_UnsealedFlip_IsRefusedByTheCrc_AtTheSectionsLevel_AndNotBeforeAndNeverAccepted()
    {
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        Assert.That(doc.Length, Is.GreaterThan(60), "the fixture has a table of some size");
        foreach (byte mask in new byte[] { 0x01, 0x80, 0xFF })
        {
            for (int at = 0; at < doc.Length; at++)
            {
                byte[] image = (byte[])clean.Clone();
                image[doc.Offset + at] ^= mask;
                Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"), $"payload byte {at} ^ {mask:X2}: the Header level does not read the payload");
                Assert.That(Open(image, EsaValidationLevel.Sections), Does.StartWith("InvalidDataException").And.Contain("CRC"), $"payload byte {at} ^ {mask:X2}");
                Assert.That(Open(image, EsaValidationLevel.Structure), Does.StartWith("InvalidDataException"), $"payload byte {at} ^ {mask:X2}");
            }
        }
    }

    [Test]
    public void EveryByteOfTheTableEntry_UnsealedFlip_IsRefusedAtTheHeader_ByTheHeaderCrc()
    {
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        for (int at = 0; at < 64; at++)
        {
            foreach (byte mask in new byte[] { 0x01, 0x80 })
            {
                byte[] image = (byte[])clean.Clone();
                image[128 + (64 * doc.Index) + at] ^= mask;
                Assert.That(Open(image, EsaValidationLevel.Header), Does.StartWith("InvalidDataException").And.Contain("CRC"), $"entry byte {at} ^ {mask:X2}");
            }
        }
    }

    public static IEnumerable<TestCaseData> SealedEntryDamage()
    {
        // (name, field offset in the entry, bytes, "add" or "set", the number, who refuses: 0 the Header level, 1 the Sections level and not the Header level, 2 the Sections level at the latest)
        yield return new TestCaseData("COUNT one more", 24, 8, "add", 1L, 1);
        yield return new TestCaseData("COUNT one less", 24, 8, "add", -1L, 1);
        yield return new TestCaseData("COUNT zero", 24, 8, "set", 0L, 1);
        yield return new TestCaseData("COUNT huge", 24, 8, "set", long.MaxValue / 8, 1);
        yield return new TestCaseData("COUNT negative", 24, 8, "set", -1L, 0);
        yield return new TestCaseData("ELEM_WIDTH 5", 32, 4, "set", 5L, 1);
        yield return new TestCaseData("ELEM_WIDTH 8", 32, 4, "set", 8L, 1);
        yield return new TestCaseData("ELEM_WIDTH 0", 32, 4, "set", 0L, 1);
        yield return new TestCaseData("CODEC 2", 36, 4, "set", 2L, 1);
        yield return new TestCaseData("CODEC 0", 36, 4, "set", 0L, 1);
        yield return new TestCaseData("PARAM0 one more", 40, 8, "add", 1L, 1);
        yield return new TestCaseData("PARAM0 one less", 40, 8, "add", -1L, 1);
        yield return new TestCaseData("PARAM0 negative", 40, 8, "set", -1L, 1);
        yield return new TestCaseData("PARAM1 one", 48, 8, "set", 1L, 1);
        yield return new TestCaseData("LENGTH one more", 16, 8, "add", 1L, 2);
        yield return new TestCaseData("LENGTH one less (truncated)", 16, 8, "add", -1L, 1);
        yield return new TestCaseData("LENGTH zero", 16, 8, "set", 0L, 1);
        yield return new TestCaseData("FLAGS: no CRC (and a CRC field that is not zero)", 4, 4, "set", 0L, 0);
        yield return new TestCaseData("FLAGS: REQUIRED", 4, 4, "set", 3L, 0);
        yield return new TestCaseData("KIND 11 (BUILD_INFO twice)", 0, 4, "set", 11L, 0);
        yield return new TestCaseData("a second DOCMAP (the BUILD_INFO entry made kind 14)", -1, 4, "set", 14L, 1);
        yield return new TestCaseData("FLAGS: no CRC and a CRC field that is zero", -2, 4, "set", 0L, 1);
        yield return new TestCaseData("OFFSET moved up by 64", 8, 8, "add", 64L, 2);
    }

    private static long Field(OracleSection d, int offset) => offset switch
    {
        0 => d.Kind,
        4 => d.Flags,
        8 => d.Offset,
        16 => d.Length,
        24 => d.Count,
        32 => d.ElemWidth,
        36 => d.Codec,
        40 => d.Param0,
        48 => d.Param1,
        _ => throw new ArgumentOutOfRangeException(nameof(offset), offset, "not a field of the entry"),
    };

    [TestCaseSource(nameof(SealedEntryDamage))]
    public void ADamagedEntry_SealedSoThatTheChecksumsPass_IsRefusedAtTheLevelThatMustSeeIt(string name, int field, int bytes, string op, long number, int level)
    {
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        byte[] image = (byte[])clean.Clone();
        if (field == -1)
        {
            // the entry of BUILD_INFO becomes a second DOCMAP: two sections of kind 14 (the Header level knows no duplicate of a kind above 13)
            OracleSection info = SesaOracle.FromBytes(clean).Get(11);
            BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(128 + (64 * info.Index)), 14);
            SesaTestFile.ResealHeader(image);
            Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"), name);
            Assert.That(Open(image, EsaValidationLevel.Sections), Does.StartWith("InvalidDataException").And.Contain("twice"), name);
            Assert.That(Open(image, EsaValidationLevel.Structure), Does.StartWith("InvalidDataException"), name);
            return;
        }
        if (field == -2)
        {
            // no CRC flag and a zero CRC field: nothing for the Header level to object to; the entry of a record table must have its CRC
            BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(128 + (64 * doc.Index) + 4), 0);
            BinaryPrimitives.WriteUInt32LittleEndian(image.AsSpan(128 + (64 * doc.Index) + 56), 0);
            SesaTestFile.ResealHeader(image);
            Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"), name);
            Assert.That(Open(image, EsaValidationLevel.Sections), Does.StartWith("InvalidDataException").And.Contain("CRC"), name);
            return;
        }
        long v = op == "add" ? Field(doc, field) + number : number;
        Span<byte> at = image.AsSpan(128 + (64 * doc.Index) + field, bytes);
        if (bytes == 8) BinaryPrimitives.WriteInt64LittleEndian(at, v);
        else BinaryPrimitives.WriteInt32LittleEndian(at, (int)v);
        SesaTestFile.ResealHeader(image); // the entry changed, the payload did not: only the header CRC is made to fit
        string atHeader = Open(image, EsaValidationLevel.Header);
        string atSections = Open(image, EsaValidationLevel.Sections);
        string atStructure = Open(image, EsaValidationLevel.Structure);
        if (level == 0) Assert.That(atHeader, Does.StartWith("InvalidDataException").Or.StartWith("NotSupportedException"), $"{name}: refused by the Header level (field, layout, flags, duplicate kind)");
        else if (level == 1) Assert.That(atHeader, Is.EqualTo("ok"), $"{name}: the Header level does not look at the entry of DOCMAP, as it does not at the entry of RMQ");
        if (level != 0) Assert.That(atSections, Does.StartWith("InvalidDataException"), $"{name}: the Sections level checks the entry");
        Assert.That(atStructure, Does.StartWith("InvalidDataException").Or.StartWith("NotSupportedException"), $"{name}: and so does the Structure level");
    }

    [Test]
    public void ASectionWhoseKindIsChangedToAnUnknownOptionalKind_IsNoDocMap_AndTheContainerOpens()
    {
        byte[] image = Container("c");
        OracleSection doc = SesaOracle.FromBytes(image).Get(14);
        BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(128 + (64 * doc.Index)), 15);
        SesaTestFile.ResealHeader(image);
        Assert.That(Open(image, EsaValidationLevel.Structure), Is.EqualTo("ok"), "an optional section of a kind that is not known is ignored: the table is gone, nothing is damaged");
        using var dir = new TempDir();
        string path = dir.File("k.sesa");
        File.WriteAllBytes(path, image);
        using SesaFile file = SesaFile.Open(path, new EsaOpenOptions());
        Assert.That(DocMapReader.Open(file), Is.Null);
    }

    [Test]
    public void ACrcFieldOfTheEntry_SealedSoThatTheHeaderPasses_IsRefusedAtTheSectionsLevel()
    {
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        byte[] image = (byte[])clean.Clone();
        image[128 + (64 * doc.Index) + 56] ^= 0x10;
        SesaTestFile.ResealHeader(image);
        Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"));
        Assert.That(Open(image, EsaValidationLevel.Sections), Does.StartWith("InvalidDataException").And.Contain("CRC"));
    }

    public static IEnumerable<TestCaseData> SealedPayloadDamage()
    {
        // the payload: r starts, r + 1 offsets of the names, the names. Fixture: r = 6, the text has 24 letters, the starts are 0 12 12 20 20 24.
        yield return new TestCaseData("the first start is not 0", (Action<byte[], int, long>)((p, at, r) => Put(p, at, 4, 1)));
        yield return new TestCaseData("a start decreases", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * 4), 4, 9)));
        yield return new TestCaseData("a start decreases below its predecessor by a wrap", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * 3), 4, 0xFFFFFFFF)));
        yield return new TestCaseData("the last start is past the text", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)(r - 1)), 4, 25)));
        yield return new TestCaseData("a start is past the text and the next ones too", (Action<byte[], int, long>)((p, at, r) => { for (long i = 4; i < r; i++) Put(p, at + (4 * (int)i), 4, 50); }));
        yield return new TestCaseData("the first name offset is not 0", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)r), 4, 1)));
        yield return new TestCaseData("a name offset decreases", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)(r + 3)), 4, 2)));
        yield return new TestCaseData("a name offset is past the name area", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)(r + 2)), 4, 0xFFFFFFF0)));
        yield return new TestCaseData("the last name offset is not the size of the name area (more)", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)(2 * r)), 4, Get(p, at + (4 * (int)(2 * r)), 4) + 1)));
        yield return new TestCaseData("the last name offset is not the size of the name area (less)", (Action<byte[], int, long>)((p, at, r) => Put(p, at + (4 * (int)(2 * r)), 4, Get(p, at + (4 * (int)(2 * r)), 4) - 1)));
        yield return new TestCaseData("a name is not valid UTF-8 (a lead byte alone)", (Action<byte[], int, long>)((p, at, r) => p[at + (4 * (int)((2 * r) + 1))] = 0xFF));
        yield return new TestCaseData("a name is not valid UTF-8 (a multi-byte letter cut)", (Action<byte[], int, long>)((p, at, r) => p[at + (4 * (int)((2 * r) + 1)) + 5 + 2] = (byte)'x'));
    }

    private static void Put(byte[] image, int at, int bytes, long value)
    {
        for (int j = 0; j < bytes; j++) image[at + j] = (byte)(value >> (8 * j));
    }

    private static long Get(byte[] image, int at, int bytes)
    {
        long v = 0;
        for (int j = bytes - 1; j >= 0; j--) v = (v << 8) | image[at + j];
        return v;
    }

    [TestCaseSource(nameof(SealedPayloadDamage))]
    public void ADamagedPayload_SealedSoThatEveryChecksumPasses_IsSeenByTheStructureLevelOnly(string name, Action<byte[], int, long> damage)
    {
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        List<FastaRecord> table = IngestBuild.RecordsOf(clean);
        Assert.That(table.Count, Is.EqualTo(6));
        byte[] image = (byte[])clean.Clone();
        damage(image, (int)doc.Offset, doc.Count);
        SesaTestFile.Reseal(image);
        Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"), $"{name}: the checksums pass");
        Assert.That(Open(image, EsaValidationLevel.Sections), Is.EqualTo("ok"), $"{name}: and so does the entry");
        Assert.That(Open(image, EsaValidationLevel.Structure), Does.StartWith("InvalidDataException"), $"{name}: the Structure level refuses");
    }

    [Test]
    public void TheDamageThatAFlipOfAFieldOfTheReaderCanDo_NeverEscapesAsAnythingButInvalidData_AtAnyLevel()
    {
        // every sealed single-byte change of the payload: whatever the level says, the answer is "ok" or a damage verdict; nothing else (no crash, no other exception, no huge allocation)
        byte[] clean = Container("c");
        OracleSection doc = SesaOracle.FromBytes(clean).Get(14);
        for (int at = 0; at < doc.Length; at++)
        {
            foreach (byte value in new byte[] { 0x00, 0x7F, 0xFF })
            {
                byte[] image = (byte[])clean.Clone();
                image[doc.Offset + at] = value;
                SesaTestFile.Reseal(image);
                foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
                {
                    string verdict = Open(image, level);
                    Assert.That(verdict, Is.EqualTo("ok").Or.StartWith("InvalidDataException"), $"byte {at} := {value:X2}, {level}");
                }
            }
        }
    }

    [Test]
    public void ATruncatedFile_IsRefusedAtTheHeader()
    {
        byte[] clean = Container("c");
        foreach (int cut in new[] { 1, 17, 64, 4096 })
        {
            Assert.That(Open(clean[..^cut], EsaValidationLevel.Header), Does.StartWith("InvalidDataException"), $"cut {cut}");
        }
    }

    [Test]
    public void AByteInTheGapAfterTheSection_IsSeenByTheSectionsLevel()
    {
        byte[] image = Container("c");
        OracleSection doc = SesaOracle.FromBytes(image).Get(14);
        long end = doc.Offset + doc.Length;
        OracleSection next = SesaOracle.FromBytes(image).Sections.Where(s => s.Offset >= end).OrderBy(s => s.Offset).First();
        Assert.That(next.Offset, Is.GreaterThan(end), "the fixture has a gap behind the section (81 bytes of payload, sections start at multiples of 64)");
        image[end] = 1;
        SesaTestFile.Reseal(image);
        Assert.That(Open(image, EsaValidationLevel.Header), Is.EqualTo("ok"));
        Assert.That(Open(image, EsaValidationLevel.Sections), Does.StartWith("InvalidDataException").And.Contain("not zero"));
    }

    // ------------------------------------------------------------------------------------------------ the entry

    [Test]
    public void TheEntry_IsOptional_HasTheCrc_AndSaysWhatTheLayoutIs()
    {
        byte[] image = Container("c");
        SesaOracle o = SesaOracle.FromBytes(image);
        OracleSection doc = o.Get(14);
        List<FastaRecord> table = DocMapOracle.Decode(o.Payload(doc), doc.Count, 4, doc.Param0, o.TextLen);
        Assert.That((doc.Flags, doc.ElemWidth, doc.Codec, doc.Param1), Is.EqualTo((2, 4, 1, 0L)), "HAS_CRC, REQUIRED clear, POS_WIDTH, codec 1");
        Assert.That(doc.Count, Is.EqualTo(table.Count));
        Assert.That(doc.Param0, Is.EqualTo(table.Sum(r => (long)r.Name.Length)), "PARAM0 is the size of the name area");
        Assert.That(doc.Length, Is.EqualTo((4 * ((2 * doc.Count) + 1)) + doc.Param0));
        Assert.That(doc.Offset % 64, Is.Zero);
        SesaOracle.FromBytes(image).AssertConforms("docmap", true, SesaFormat.ChildCodecTagged, minor: 1);
    }
}
