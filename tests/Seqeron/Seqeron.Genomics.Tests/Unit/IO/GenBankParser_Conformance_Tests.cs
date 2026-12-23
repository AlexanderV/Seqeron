using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// PARSE-GENBANK-001 conformance (review 2026-09, B20). Sources: GenBank release notes 3.4
/// (ftp.ncbi.nlm.nih.gov/genbank/gbrel.txt), INSDC Feature Table Definition 3.4. Oracle: Biopython 1.89
/// (SeqIO "genbank", SeqFeature.Location.fromstring / extract / translate).
/// </summary>
[TestFixture]
public class GenBankParser_Conformance_Tests
{
    // 30 bases: AAACCCGGGT TTACGTACGT GACTGACTGA
    private const string Seq30 = "AAACCCGGGTTTACGTACGTGACTGACTGA";

    private static string Record(string features, string sequence = Seq30, string topology = "linear",
        string header = "") =>
        $"LOCUS       CONF                    {sequence.Length} bp    DNA     {topology,-8} BCT 01-JAN-2020\n" +
        header +
        "FEATURES             Location/Qualifiers\n" + features +
        "ORIGIN      5' end of mature rRNA.\n" +
        $"        1 {sequence.ToLowerInvariant()}\n" +
        "//\n";

    private static string Cds(string location, params string[] qualifiers) =>
        $"     CDS             {location}\n" +
        string.Concat(qualifiers.Select(q => $"                     {q}\n"));

    // Biopython: Location.fromstring(location, 30).extract(Seq30).
    [TestCase("join(complement(4..6),10..12)", "GGGTTT")]
    [TestCase("complement(join(1..3,7..9))", "CCCTTT")]
    [TestCase("join(complement(7..9),complement(1..3))", "CCCTTT")]
    [TestCase("join(1..3,7..9)", "AAAGGG")]
    [TestCase("3^4", "")]
    [TestCase("(2.4)..(8.9)", "AACCCGGG")]
    [TestCase("one-of(1,4)..6", "AAACCC")]
    public void ExtractSequence_HonoursPerSegmentStrandsAndSiteForms(string location, string expected)
    {
        var record = GenBankParser.Parse(Record("")).Single();

        GenBankParser.ExtractSequence(record, GenBankParser.ParseLocation(location)).Should().Be(expected);
    }

    [Test]
    public void ParseLocation_RemoteReference_DoesNotLeakAccessionDigitsIntoTheSpan()
    {
        var location = GenBankParser.ParseLocation("join(1..3,J00194.1:5..14)");

        location.Parts.Should().Equal((1, 3), (5, 14));
        location.Segments[1].Accession.Should().Be("J00194");
        location.Segments[1].Version.Should().Be(1);

        var record = GenBankParser.Parse(Record("")).Single();
        GenBankParser.ResolveLocationSequence(record, location, (_, _) => Seq30).Should().Be("AAACCGGGTTTAC");
    }

    [TestCase("join(1..3,order(5..6,8..9))")]
    [TestCase("complement(complement(1..3))")]
    [TestCase("123^456")]
    [TestCase("join(1..3,5..6")]
    [TestCase("gap()")]
    [TestCase("99999999999..3")]
    public void ParseLocation_Malformed_HasNoSegments(string location)
    {
        var parsed = GenBankParser.ParseLocation(location);

        parsed.Parts.Should().BeEmpty();
        parsed.Segments.Should().BeEmpty();
        parsed.RawLocation.Should().Be(location);
    }

    [Test]
    public void CircularRecord_SpanAcrossTheOrigin_IsReadThroughIt_LinearRecordRejectsIt()
    {
        var circular = GenBankParser.Parse(Record("     misc_feature    complement(28..3)\n", topology: "circular")).Single();
        var linear = GenBankParser.Parse(Record("     misc_feature    complement(28..3)\n")).Single();

        // Biopython: join{[0:3](-), [27:30](-)} -> "TTTTCA".
        var location = circular.Features[0].Location;
        location.Parts.Should().BeEquivalentTo(new[] { (28, 30), (1, 3) });
        GenBankParser.ExtractSequence(circular, location).Should().Be("TTTTCA");

        linear.Features[0].Location.Parts.Should().BeEmpty();
        GenBankParser.ExtractSequence(linear, linear.Features[0].Location).Should().BeEmpty();
    }

    [Test]
    public void Features_WrappedLocationAndRepeatedQualifiers_AreNotTruncatedOrOverwritten()
    {
        var record = GenBankParser.Parse(Record(
            "     CDS             join(1..3,\n" +
            "                     7..9,13..15)\n" +
            "                     /db_xref=\"GI:1\"\n" +
            "                     /db_xref=\"GeneID:2\"\n" +
            "                     /note=\"first line\n" +
            "                     /not=a qualifier\"\n" +
            "                     /pseudo\n")).Single();

        var cds = record.Features.Single();
        cds.Location.RawLocation.Should().Be("join(1..3,7..9,13..15)");
        cds.Location.Parts.Should().Equal((1, 3), (7, 9), (13, 15));
        cds.QualifierValues["db_xref"].Should().Equal("GI:1", "GeneID:2");
        cds.Qualifiers["note"].Should().Be("first line /not=a qualifier");
        cds.Qualifiers["pseudo"].Should().Be("true");
    }

    private const string Header =
        "DEFINITION  A definition that wraps onto a second\n" +
        "            line.\n" +
        "ACCESSION   U00001 U00002\n" +
        "            U00003\n" +
        "VERSION     U00001.2  GI:1293613\n" +
        "DBLINK      BioProject: PRJNA1\n" +
        "            BioSample: SAMN2\n" +
        "KEYWORDS    Indian Ocean, South; 5S ribosomal\n" +
        "            RNA.\n" +
        "SOURCE      mouse\n" +
        "  ORGANISM  An organism with a very long name that wraps\n" +
        "            onto the next line\n" +
        "            Eukaryota; Metazoa;\n" +
        "            Mus.\n" +
        "REFERENCE   1  (bases 1 to 10; 20 to 30)\n" +
        "  CONSRTM   The Genome Consortium\n" +
        "  TITLE     Direct Submission\n" +
        "  JOURNAL   Unpublished\n" +
        "  REMARK    checked\n" +
        "COMMENT     line one\n" +
        "            line two\n";

    [Test]
    public void Header_IsParsedPerReleaseNotes()
    {
        var record = GenBankParser.Parse("NCBI release file preamble\n\n" + Record("", header: Header)).Single();

        record.Definition.Should().Be("A definition that wraps onto a second line");
        record.Accession.Should().Be("U00001");
        record.Accessions.Should().Equal("U00001", "U00002", "U00003");
        record.Version.Should().Be("U00001.2");
        record.GenInfoIdentifier.Should().Be("1293613");
        record.DbLinks.Should().Equal("BioProject: PRJNA1", "BioSample: SAMN2");
        record.Keywords.Should().Equal("Indian Ocean, South", "5S ribosomal RNA");
        record.SourceName.Should().Be("mouse");
        record.Organism.Should().Be("An organism with a very long name that wraps onto the next line");
        record.Taxonomy.Should().Be("Eukaryota; Metazoa; Mus");
        record.Comment.Should().Be("line one\nline two");
        record.Sequence.Should().Be(Seq30, "the text on the ORIGIN line is not sequence");
        var reference = record.References.Single();
        (reference.BaseFrom, reference.BaseTo, reference.BaseRange).Should().Be((1, 10, "bases 1 to 10; 20 to 30"));
        reference.Consortium.Should().Be("The Genome Consortium");
        reference.Remark.Should().Be("checked");
    }

    // Biopython: SeqFeature(type="CDS", qualifiers).translate(sequence).
    [TestCase("ATGATATGAAGA", "1..12", "2", "1", "MMW")]
    [TestCase("CCGTGAAATTTTAG", "1..14", "11", "3", "MKF")]
    [TestCase("GTGAAATAG", "1..9", "11", "1", "MK")]
    [TestCase("TTGAAATAG", "1..9", "1", "1", "MK")]
    // Incomplete 5' end: the first codon is read literally (as in INSDC /translation).
    [TestCase("GTGAAATAG", "<1..9", "11", "1", "VK")]
    // On the complementary strand ">" marks the 5' end.
    [TestCase("CTATTTCAC", "complement(1..>9)", "11", "1", "VK")]
    [TestCase("CTATTTCAC", "complement(<1..9)", "11", "1", "MK")]
    public void TranslateCDS_UsesTranslTableAndCodonStart(
        string sequence, string location, string table, string codonStart, string expected)
    {
        var record = GenBankParser.Parse(Record(
            Cds(location, $"/transl_table={table}", $"/codon_start={codonStart}"), sequence)).Single();

        GenBankParser.TranslateCDS(record, record.Features[0]).Should().Be(expected);
    }

    [Test]
    public void TranslateCDS_TranslExcept_IsAppliedOnlyOnRequest()
    {
        // ATG TGA AAA TA(a): TGA read as selenocysteine, and the stop completed by polyadenylation.
        var record = GenBankParser.Parse(Record(
            Cds("1..11", "/transl_except=(pos:4..6,aa:Sec)", "/transl_except=(pos:10..11,aa:TERM)"),
            "ATGTGAAAATA")).Single();
        var cds = record.Features[0];

        GenBankParser.TranslateCDS(record, cds).Should().Be("M*K");
        GenBankParser.TranslateCDS(record, cds, applyTranslationExceptions: true).Should().Be("MUK");
    }

    [Test]
    public void TranslateCDS_UnknownTableThrows_RemoteLocationGivesNull()
    {
        var record = GenBankParser.Parse(Record(
            Cds("1..9", "/transl_table=99") + Cds("join(1..3,J00194.1:1..6)"))).Single();

        var act = () => GenBankParser.TranslateCDS(record, record.Features[0]);

        act.Should().Throw<ArgumentException>();
        GenBankParser.TranslateCDS(record, record.Features[1]).Should().BeNull();
    }

    [Test]
    public void ToGenBankString_RoundTripsEveryParsedField()
    {
        var text = Record(Cds("join(complement(4..6),10..12)",
            "/codon_start=1", "/note=\"an \"\"escaped\"\" quote and a value long enough to be wrapped onto",
            "a second line of the feature table\"", "/db_xref=\"a:1\"", "/db_xref=\"b:2\"", "/pseudo"),
            header: Header);
        var original = GenBankParser.Parse(text).Single();

        var written = GenBankParser.ToGenBankString(original);
        var reread = GenBankParser.Parse(written).Single();

        written.Split('\n')[0].TrimEnd().Should().Be(
            "LOCUS       CONF                      30 bp    DNA     linear   BCT 01-JAN-2020");
        written.Split('\n').Should().OnlyContain(l => l.TrimEnd().Length <= 80);
        written.Should().Contain("DEFINITION  A definition that wraps onto a second line.")
            .And.Contain("/codon_start=1\n".ReplaceLineEndings()).And.Contain("                     /pseudo");
        reread.Should().BeEquivalentTo(original);
    }

    [Test]
    public void SequenceIO_GenBank_UsesTheSameParserAndKeepsTheLocation()
    {
        var text = Record(Cds("join(complement(4..6),10..12)", "/db_xref=\"a:1\"", "/db_xref=\"b:2\""), header: Header);

        var record = SequenceIO.ParseGenBankString(text).Single();
        var again = SequenceIO.ParseGenBankString(SequenceIO.ToGenBank(record)).Single();

        foreach (var parsed in new[] { record, again })
        {
            parsed.Features[0].Location.Should().Be("join(complement(4..6),10..12)");
            parsed.Features[0].QualifierValues["db_xref"].Should().Equal("a:1", "b:2");
            parsed.References.Should().ContainSingle();
            parsed.Sequence.Should().Be(Seq30);
        }
    }

    [Test]
    public void ProteinRecord_KeepsItsLengthUnit()
    {
        const string text =
            "LOCUS       NP_1                       3 aa            linear   ROD 01-JAN-2020\n" +
            "ORIGIN      \n        1 mkv\n//\n";

        var record = GenBankParser.Parse(text).Single();

        record.LengthUnit.Should().Be("aa");
        record.MoleculeType.Should().BeEmpty();
        GenBankParser.ToGenBankString(record).Should().StartWith("LOCUS       NP_1                       3 aa ");
    }
}
