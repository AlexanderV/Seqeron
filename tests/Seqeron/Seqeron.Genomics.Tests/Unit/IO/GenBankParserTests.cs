namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class GenBankParserTests
{
    #region Sample GenBank Data

    private const string SimpleGenBankRecord = @"LOCUS       TEST001                  100 bp    DNA     linear   UNK 01-JAN-2024
DEFINITION  Test sequence for unit testing.
ACCESSION   TEST001
VERSION     TEST001.1
KEYWORDS    test; genomics; parser.
SOURCE      Homo sapiens
  ORGANISM  Homo sapiens
            Eukaryota; Metazoa; Chordata; Vertebrata.
FEATURES             Location/Qualifiers
     gene            1..50
                     /gene=""testGene""
                     /note=""Test gene feature""
     CDS             10..40
                     /gene=""testGene""
                     /translation=""MKLLVV""
                     /product=""test protein""
ORIGIN      
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac
       51 gcgcgcgcgc gcgcgcgcgc gcgcgcgcgc gcgcgcgcgc gcgcgcgcgc
//";

    private const string MinimalRecord = @"LOCUS       MINIMAL                   20 bp    DNA     linear   UNK
ORIGIN      
        1 acgtacgtac gtacgtacgt
//";

    private const string ComplexFeaturesRecord = @"LOCUS       COMPLEX                  200 bp    DNA     circular BCT 15-MAR-2024
DEFINITION  Complex test sequence with multiple features.
ACCESSION   COMPLEX001
VERSION     COMPLEX001.1
FEATURES             Location/Qualifiers
     gene            complement(1..100)
                     /gene=""revGene""
     CDS             join(1..50,60..100)
                     /gene=""splitGene""
                     /product=""split protein""
     misc_feature    complement(join(150..170,180..200))
                     /note=""complex location""
ORIGIN      
        1 aaaaaaaaaa aaaaaaaaaa aaaaaaaaaa aaaaaaaaaa aaaaaaaaaa
       51 cccccccccc cccccccccc cccccccccc cccccccccc cccccccccc
      101 gggggggggg gggggggggg gggggggggg gggggggggg gggggggggg
      151 tttttttttt tttttttttt tttttttttt tttttttttt tttttttttt
//";

    #endregion

    #region Basic Parsing Tests

    [Test]
    public void Parse_ValidRecord_ReturnsOneRecord()
    {
        var records = GenBankParser.Parse(SimpleGenBankRecord).ToList();

        Assert.That(records.Count, Is.EqualTo(1));
    }

    [Test]
    public void ParseFile_NonexistentFile_Throws()
    {
        // B20 F75: a missing file is an error (Biopython raises FileNotFoundError), not an empty result.
        Assert.Throws<FileNotFoundException>(() => GenBankParser.ParseFile("nonexistent.gb").ToList());
    }

    [Test]
    public void Parse_EmptyContent_ReturnsEmpty()
    {
        var records = GenBankParser.Parse("").ToList();

        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_NullContent_ReturnsEmpty()
    {
        var records = GenBankParser.Parse(null!).ToList();

        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_MinimalRecord_ParsesSuccessfully()
    {
        var records = GenBankParser.Parse(MinimalRecord).ToList();

        Assert.That(records.Count, Is.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(records[0].Locus, Is.EqualTo("MINIMAL"));
            Assert.That(records[0].SequenceLength, Is.EqualTo(20));
            Assert.That(records[0].Sequence, Is.EqualTo("ACGTACGTACGTACGTACGT"));
        });
    }

    #endregion

    #region LOCUS Line Tests

    [Test]
    public void Parse_LocusLine_ExtractsAllFields()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.Multiple(() =>
        {
            Assert.That(record.Locus, Is.EqualTo("TEST001"));
            Assert.That(record.SequenceLength, Is.EqualTo(100));
            Assert.That(record.MoleculeType, Is.EqualTo("DNA"));
            Assert.That(record.Topology, Is.EqualTo("linear"));
            Assert.That(record.Division, Is.EqualTo("UNK"));
            Assert.That(record.Date, Is.Not.Null);
            Assert.That(record.Date!.Value, Is.EqualTo(new System.DateTime(2024, 1, 1, 0, 0, 0, System.DateTimeKind.Unspecified)));
        });
    }

    [Test]
    public void Parse_CircularTopology_ParsesCorrectly()
    {
        var record = GenBankParser.Parse(ComplexFeaturesRecord).First();

        Assert.That(record.Topology, Is.EqualTo("circular"));
    }

    #endregion

    #region Metadata Tests

    [Test]
    public void Parse_Definition_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Definition, Is.EqualTo("Test sequence for unit testing"));
    }

    [Test]
    public void Parse_Accession_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Accession, Is.EqualTo("TEST001"));
    }

    [Test]
    public void Parse_Version_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Version, Is.EqualTo("TEST001.1"));
    }

    [Test]
    public void Parse_Keywords_ParsesMultiple()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Keywords.Count, Is.EqualTo(3));
        Assert.That(record.Keywords, Is.EqualTo(new[] { "test", "genomics", "parser" }));
    }

    [Test]
    public void Parse_Keywords_EmptyPeriod_ReturnsEmpty()
    {
        // Evidence: NCBI — "." means no keywords assigned
        var content = @"LOCUS       NOKW001                   10 bp    DNA     linear   UNK
KEYWORDS    .
ORIGIN      
        1 acgtacgtac
//";
        var record = GenBankParser.Parse(content).First();

        Assert.That(record.Keywords, Is.Empty);
    }

    [Test]
    public void Parse_Organism_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Organism, Is.EqualTo("Homo sapiens"));
    }

    [Test]
    public void Parse_Taxonomy_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Taxonomy, Is.EqualTo("Eukaryota; Metazoa; Chordata; Vertebrata"));
    }

    #endregion

    #region Feature Tests

    [Test]
    public void Parse_Features_ExtractsAll()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Features.Count, Is.EqualTo(2));
        Assert.That(record.Features[0].Key, Is.EqualTo("gene"));
        Assert.That(record.Features[1].Key, Is.EqualTo("CDS"));
    }

    [Test]
    public void Parse_GeneFeature_HasCorrectLocation()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var gene = record.Features.First(f => f.Key == "gene");

        Assert.Multiple(() =>
        {
            Assert.That(gene.Location.Start, Is.EqualTo(1));
            Assert.That(gene.Location.End, Is.EqualTo(50));
        });
    }

    [Test]
    public void Parse_CDSFeature_HasQualifiers()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        Assert.Multiple(() =>
        {
            Assert.That(cds.Qualifiers.ContainsKey("gene"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("translation"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("product"), Is.True);
        });
    }

    [Test]
    public void Parse_Qualifier_EscapedDoubleQuote_Unescaped()
    {
        // INSDC Feature Table Definition: a literal double quote inside a
        // free-text quoted qualifier value is encoded as two consecutive quotes ("").
        // The parser must collapse "" -> " when unquoting the value.
        var gb = @"LOCUS       QUOTE001                  20 bp    DNA     linear   UNK
FEATURES             Location/Qualifiers
     source          1..20
                     /note=""he said """"hi""""""
ORIGIN
        1 acgtacgtac gtacgtacgt
//";
        var record = GenBankParser.Parse(gb).First();
        var source = record.Features.First(f => f.Key == "source");

        Assert.That(source.Qualifiers["note"], Is.EqualTo("he said \"hi\""));
    }

    [Test]
    public void Parse_Qualifier_NoEscapedQuotes_ValueUnchanged()
    {
        // A quoted value with no embedded "" pairs is returned verbatim (outer quotes stripped).
        var gb = @"LOCUS       QUOTE002                  20 bp    DNA     linear   UNK
FEATURES             Location/Qualifiers
     source          1..20
                     /note=""plain value""
ORIGIN
        1 acgtacgtac gtacgtacgt
//";
        var record = GenBankParser.Parse(gb).First();
        var source = record.Features.First(f => f.Key == "source");

        Assert.That(source.Qualifiers["note"], Is.EqualTo("plain value"));
    }

    #endregion

    #region Sequence Tests

    [Test]
    public void Parse_Sequence_ExtractsAndNormalizes()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.That(record.Sequence.Length, Is.EqualTo(100));
        Assert.That(record.Sequence, Does.StartWith("ACGTACGT"));
        Assert.That(record.Sequence.All(char.IsUpper), Is.True);
    }

    [Test]
    public void Parse_Sequence_RemovesNumbersAndSpaces()
    {
        var record = GenBankParser.Parse(MinimalRecord).First();

        Assert.That(record.Sequence, Is.EqualTo("ACGTACGTACGTACGTACGT"));
        Assert.That(record.Sequence, Does.Not.Contain(" "));
        Assert.That(record.Sequence, Does.Not.Match(@"\d"));
    }

    #endregion

    #region Location Parsing Tests

    [Test]
    public void ParseLocation_SimpleRange_ParsesCorrectly()
    {
        var location = GenBankParser.ParseLocation("100..200");

        Assert.That(location.Start, Is.EqualTo(100));
        Assert.That(location.End, Is.EqualTo(200));
        Assert.That(location.IsComplement, Is.False);
        Assert.That(location.IsJoin, Is.False);
    }

    [Test]
    public void ParseLocation_Complement_DetectsStrand()
    {
        var location = GenBankParser.ParseLocation("complement(100..200)");

        Assert.Multiple(() =>
        {
            Assert.That(location.Start, Is.EqualTo(100));
            Assert.That(location.End, Is.EqualTo(200));
            Assert.That(location.IsComplement, Is.True);
            Assert.That(location.IsJoin, Is.False);
        });
    }

    [Test]
    public void ParseLocation_Join_ExtractsParts()
    {
        var location = GenBankParser.ParseLocation("join(1..50,60..100,120..150)");

        Assert.That(location.IsJoin, Is.True);
        Assert.That(location.Parts.Count, Is.EqualTo(3));
        Assert.That(location.Start, Is.EqualTo(1)); // Min of all parts
        Assert.That(location.End, Is.EqualTo(150)); // Max of all parts
    }

    [Test]
    public void ParseLocation_ComplementJoin_DetectsBoth()
    {
        var location = GenBankParser.ParseLocation("complement(join(1..50,60..100))");

        Assert.Multiple(() =>
        {
            Assert.That(location.IsComplement, Is.True);
            Assert.That(location.IsJoin, Is.True);
            Assert.That(location.Parts.Count, Is.EqualTo(2));
            Assert.That(location.Start, Is.EqualTo(1));
            Assert.That(location.End, Is.EqualTo(100));
        });
    }

    [Test]
    public void ParseLocation_SinglePosition_ParsesCorrectly()
    {
        var location = GenBankParser.ParseLocation("42");

        Assert.That(location.Start, Is.EqualTo(42));
        Assert.That(location.End, Is.EqualTo(42));
    }

    #endregion

    #region Utility Method Tests

    [Test]
    public void GetCDS_ReturnsOnlyCDSFeatures()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var cdsFeatures = GenBankParser.GetCDS(record).ToList();

        Assert.That(cdsFeatures.Count, Is.EqualTo(1));
        Assert.That(cdsFeatures[0].Key, Is.EqualTo("CDS"));
    }

    [Test]
    public void GetGenes_ReturnsOnlyGeneFeatures()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var genes = GenBankParser.GetGenes(record).ToList();

        Assert.That(genes.Count, Is.EqualTo(1));
        Assert.That(genes[0].Key, Is.EqualTo("gene"));
    }

    [Test]
    public void GetQualifier_ExistingQualifier_ReturnsValue()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        Assert.That(GenBankParser.GetQualifier(cds, "product"), Is.EqualTo("test protein"));
    }

    [Test]
    public void GetQualifier_NonExistent_ReturnsNull()
    {
        // Test GetQualifier with a mock feature
        var mockQualifiers = new Dictionary<string, string> { ["test"] = "value" };
        var mockFeature = new GenBankParser.Feature("test", default, mockQualifiers);

        var value = GenBankParser.GetQualifier(mockFeature, "nonexistent");

        Assert.That(value, Is.Null);
    }

    [Test]
    public void ExtractSequence_SimpleLocation_ExtractsCorrectly()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();
        var location = new GenBankParser.Location(1, 10, false, false, false,
            false, false, System.Array.Empty<(int, int)>(), "1..10");

        var sequence = GenBankParser.ExtractSequence(record, location);

        Assert.That(sequence.Length, Is.EqualTo(10));
        Assert.That(sequence, Is.EqualTo("ACGTACGTAC"));
    }

    #endregion

    #region Multiple Records Tests

    private const string MultipleRecords = @"LOCUS       REC1                      10 bp    DNA     linear   UNK
ORIGIN      
        1 aaaaaaaaaa
//
LOCUS       REC2                      10 bp    DNA     linear   UNK
ORIGIN      
        1 cccccccccc
//
LOCUS       REC3                      10 bp    DNA     linear   UNK
ORIGIN      
        1 gggggggggg
//";

    [Test]
    public void Parse_MultipleRecords_ParsesAll()
    {
        var records = GenBankParser.Parse(MultipleRecords).ToList();

        Assert.That(records.Count, Is.EqualTo(3));
        Assert.That(records[0].Locus, Is.EqualTo("REC1"));
        Assert.That(records[1].Locus, Is.EqualTo("REC2"));
        Assert.That(records[2].Locus, Is.EqualTo("REC3"));
    }

    [Test]
    public void Parse_MultipleRecords_EachHasCorrectSequence()
    {
        var records = GenBankParser.Parse(MultipleRecords).ToList();

        Assert.That(records[0].Sequence, Is.EqualTo("AAAAAAAAAA"));
        Assert.That(records[1].Sequence, Is.EqualTo("CCCCCCCCCC"));
        Assert.That(records[2].Sequence, Is.EqualTo("GGGGGGGGGG"));
    }

    #endregion

    #region GenBank Division Tests (NCBI-documented)

    // Evidence: NCBI documents 18 GenBank divisions
    private const string BacterialRecord = @"LOCUS       ECOLI001                  50 bp    DNA     linear   BCT 15-FEB-2024
DEFINITION  Escherichia coli test sequence.
ACCESSION   ECOLI001
ORIGIN      
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat
//";

    private const string ViralRecord = @"LOCUS       VIRUS001                  50 bp    RNA     linear   VRL 15-FEB-2024
DEFINITION  Test virus sequence.
ACCESSION   VIRUS001
ORIGIN      
        1 augcaugcau gcaugcaugc augcaugcau gcaugcaugc augcaugcau
//";

    private const string PlantRecord = @"LOCUS       PLANT001                  50 bp    DNA     circular PLN 15-FEB-2024
DEFINITION  Plant chloroplast test sequence.
ACCESSION   PLANT001
ORIGIN      
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat
//";

    [Test]
    public void Parse_BacterialDivision_ParsesDivisionCode()
    {
        var record = GenBankParser.Parse(BacterialRecord).First();

        Assert.That(record.Division, Is.EqualTo("BCT"));
    }

    [Test]
    public void Parse_ViralDivision_ParsesDivisionAndRna()
    {
        var record = GenBankParser.Parse(ViralRecord).First();

        Assert.Multiple(() =>
        {
            Assert.That(record.Division, Is.EqualTo("VRL"));
            Assert.That(record.MoleculeType, Is.EqualTo("RNA"));
        });
    }

    [Test]
    public void Parse_PlantCircular_ParsesTopologyAndDivision()
    {
        var record = GenBankParser.Parse(PlantRecord).First();

        Assert.Multiple(() =>
        {
            Assert.That(record.Division, Is.EqualTo("PLN"));
            Assert.That(record.Topology, Is.EqualTo("circular"));
        });
    }

    #endregion

    #region Date Parsing Tests (NCBI format: DD-MMM-YYYY)

    private const string RecordWithDate = @"LOCUS       DATED001                  20 bp    DNA     linear   UNK 21-JUN-1999
DEFINITION  Record with standard date format.
ACCESSION   DATED001
ORIGIN      
        1 acgtacgtac gtacgtacgt
//";

    private const string RecordWithShortDate = @"LOCUS       DATED002                  20 bp    DNA     linear   UNK 21-JUN-99
DEFINITION  Record with short year date format.
ACCESSION   DATED002
ORIGIN      
        1 acgtacgtac gtacgtacgt
//";

    [Test]
    public void Parse_StandardDateFormat_ParsesDate()
    {
        var record = GenBankParser.Parse(RecordWithDate).First();

        Assert.That(record.Date, Is.Not.Null);
        if (record.Date.HasValue)
        {
            Assert.Multiple(() =>
            {
                Assert.That(record.Date.Value.Day, Is.EqualTo(21));
                Assert.That(record.Date.Value.Month, Is.EqualTo(6)); // June
                Assert.That(record.Date.Value.Year, Is.EqualTo(1999));
            });
        }
    }

    [Test]
    public void Parse_ShortYearDateFormat_ParsesDate()
    {
        var record = GenBankParser.Parse(RecordWithShortDate).First();

        Assert.That(record.Date, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(record.Date!.Value.Day, Is.EqualTo(21));
            Assert.That(record.Date!.Value.Month, Is.EqualTo(6));
            Assert.That(record.Date!.Value.Year, Is.EqualTo(1999));
        });
    }

    #endregion

    #region Partial Location Tests (INSDC: < and > syntax)

    [Test]
    public void ParseLocation_Partial5Prime_DetectsPartial()
    {
        // Evidence: INSDC 3.4.2.1 — "<n..m" indicates partial at 5' end
        var location = GenBankParser.ParseLocation("<1..206");

        Assert.Multiple(() =>
        {
            Assert.That(location.Start, Is.EqualTo(1));
            Assert.That(location.End, Is.EqualTo(206));
            Assert.That(location.Is5PrimePartial, Is.True, "Should detect 5' partial");
            Assert.That(location.Is3PrimePartial, Is.False, "3' should not be partial");
        });
    }

    [Test]
    public void ParseLocation_Partial3Prime_DetectsPartial()
    {
        // Evidence: INSDC 3.4.2.1 — "n..>m" indicates partial at 3' end
        var location = GenBankParser.ParseLocation("4821..>5028");

        Assert.Multiple(() =>
        {
            Assert.That(location.Start, Is.EqualTo(4821));
            Assert.That(location.End, Is.EqualTo(5028));
            Assert.That(location.Is5PrimePartial, Is.False, "5' should not be partial");
            Assert.That(location.Is3PrimePartial, Is.True, "Should detect 3' partial");
        });
    }

    [Test]
    public void ParseLocation_BothEndsPartial_DetectsBoth()
    {
        // Evidence: INSDC allows both ends to be partial
        var location = GenBankParser.ParseLocation("<100..>200");

        Assert.Multiple(() =>
        {
            Assert.That(location.Start, Is.EqualTo(100));
            Assert.That(location.End, Is.EqualTo(200));
            Assert.That(location.Is5PrimePartial, Is.True, "Should detect 5' partial");
            Assert.That(location.Is3PrimePartial, Is.True, "Should detect 3' partial");
        });
    }

    [Test]
    public void ParseLocation_NoPartial_BothFalse()
    {
        var location = GenBankParser.ParseLocation("100..200");

        Assert.Multiple(() =>
        {
            Assert.That(location.Is5PrimePartial, Is.False);
            Assert.That(location.Is3PrimePartial, Is.False);
        });
    }

    [Test]
    public void ParseLocation_Order_DetectsOperator()
    {
        // Evidence: INSDC 3.4.2.2 — order() indicates elements in specified order without implying join
        var location = GenBankParser.ParseLocation("order(1..50,60..100,120..150)");

        Assert.Multiple(() =>
        {
            Assert.That(location.IsOrder, Is.True, "Should detect order() operator");
            Assert.That(location.IsJoin, Is.False, "order() is not join()");
            Assert.That(location.Parts.Count, Is.EqualTo(3));
            Assert.That(location.Start, Is.EqualTo(1));
            Assert.That(location.End, Is.EqualTo(150));
        });
    }

    #endregion

    #region Qualifier Parsing Tests

    private const string RecordWithQualifiers = @"LOCUS       QUAL001                  100 bp    DNA     linear   UNK 01-JAN-2024
DEFINITION  Record with detailed qualifiers.
ACCESSION   QUAL001
FEATURES             Location/Qualifiers
     CDS             1..99
                     /gene=""testGene""
                     /product=""test protein""
                     /note=""This is a test note""
                     /codon_start=1
                     /translation=""MKLLVVPQRS""
                     /db_xref=""GeneID:12345""
ORIGIN      
        1 atgaaactac tagtagttcc tcaaagaagt atgaaactac tagtagttcc tcaaagaagt
       61 atgaaactac tagtagttcc tcaaagaagt atgaaactac
//";

    [Test]
    public void Parse_CDSWithQualifiers_ExtractsAllQualifiers()
    {
        var record = GenBankParser.Parse(RecordWithQualifiers).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        Assert.Multiple(() =>
        {
            Assert.That(cds.Qualifiers.ContainsKey("gene"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("product"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("note"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("codon_start"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("translation"), Is.True);
            Assert.That(cds.Qualifiers.ContainsKey("db_xref"), Is.True);
        });
    }

    [Test]
    public void Parse_CDSQualifierValues_ExtractsCorrectValues()
    {
        var record = GenBankParser.Parse(RecordWithQualifiers).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        Assert.Multiple(() =>
        {
            Assert.That(GenBankParser.GetQualifier(cds, "gene"), Is.EqualTo("testGene"));
            Assert.That(GenBankParser.GetQualifier(cds, "product"), Is.EqualTo("test protein"));
            Assert.That(GenBankParser.GetQualifier(cds, "codon_start"), Is.EqualTo("1"));
        });
    }

    // Multi-line qualifier values. Per INSDC Feature Table Definition, a qualifier
    // value that occupies more than one line is wrapped with continuation lines
    // beginning at column 22; the value is reconstructed by direct concatenation of
    // the wrapped fragments (no space inserted at the wrap point). For /translation
    // (Biopython remove_space_keys), ALL whitespace is removed so the amino-acid
    // string reassembles exactly.
    private const string RecordWithWrappedQualifiers = @"LOCUS       WRAP001                  100 bp    DNA     linear   UNK 01-JAN-2024
DEFINITION  Record with wrapped qualifier values.
ACCESSION   WRAP001
FEATURES             Location/Qualifiers
     CDS             1..99
                     /note=""This is a long descriptive note that does not fit on a
                     single physical line of the flat file.""
                     /translation=""MKLLVVPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRS
                     TVWYACDEFGHIKLMNPQR""
ORIGIN
        1 atgaaactac tagtagttcc tcaaagaagt atgaaactac tagtagttcc tcaaagaagt
       61 atgaaactac tagtagttcc tcaaagaagt atgaaactac
//";

    [Test]
    public void Parse_MultiLineTranslation_ReassemblesWithoutSpuriousSpace()
    {
        var record = GenBankParser.Parse(RecordWithWrappedQualifiers).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        // The amino-acid string must contain no spaces and must join exactly at the
        // wrap point: "...GHIKLMNPQRS" + "TVWYACDEFG..." -> "...GHIKLMNPQRSTVWYACDEFG..."
        var translation = GenBankParser.GetQualifier(cds, "translation");
        Assert.That(translation, Is.EqualTo(
            "MKLLVVPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQR"));
    }

    [Test]
    public void Parse_MultiLineFreeText_ConcatenatesWithoutInsertedSpace()
    {
        var record = GenBankParser.Parse(RecordWithWrappedQualifiers).First();
        var cds = record.Features.First(f => f.Key == "CDS");

        // GenBank wraps free text at word boundaries; the first fragment ends with a
        // space, so direct concatenation yields a single space at the wrap point
        // (INSDC: no EXTRA space is inserted by the parser).
        var note = GenBankParser.GetQualifier(cds, "note");
        Assert.That(note, Is.EqualTo(
            "This is a long descriptive note that does not fit on a single physical line of the flat file."));
    }

    #endregion

    #region Reference Parsing Tests

    // Evidence: NCBI GenBank format requires specific column alignment (12 chars for field names)
    // Reference fields start with subfield names indented to column 12
    private const string RecordWithReferences = @"LOCUS       REF001                   100 bp    DNA     linear   UNK 01-JAN-2024
DEFINITION  Record with references.
ACCESSION   REF001
REFERENCE   1  (bases 1 to 100)
  AUTHORS   Smith,J. and Jones,K.
  TITLE     A test publication
  JOURNAL   Test Journal 10 (1), 1-10 (2024)
  PUBMED    12345678
REFERENCE   2  (bases 1 to 50)
  AUTHORS   Brown,M.
  TITLE     Direct Submission
  JOURNAL   Submitted (01-JAN-2024)
ORIGIN      
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat
       51 gcatgcatgc gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat
//";

    [Test]
    public void Parse_RecordWithReferences_ParsesReferenceCount()
    {
        var record = GenBankParser.Parse(RecordWithReferences).First();

        Assert.That(record.References.Count, Is.EqualTo(2));
    }

    [Test]
    public void Parse_Reference_ExtractsFields()
    {
        var record = GenBankParser.Parse(RecordWithReferences).First();
        var firstRef = record.References[0];

        Assert.Multiple(() =>
        {
            Assert.That(firstRef.Number, Is.EqualTo(1));
            Assert.That(firstRef.Authors, Is.EqualTo("Smith,J. and Jones,K."));
            Assert.That(firstRef.Title, Is.EqualTo("A test publication"));
            Assert.That(firstRef.Journal, Is.EqualTo("Test Journal 10 (1), 1-10 (2024)"));
        });
    }

    [Test]
    public void Parse_Reference_ExtractsPubMed()
    {
        // Evidence: NCBI Sample Record shows PUBMED subfield with PubMed identifier
        var record = GenBankParser.Parse(RecordWithReferences).First();

        Assert.That(record.References.Count, Is.GreaterThanOrEqualTo(1), "Should parse at least one reference");
        Assert.That(record.References[0].PubMed, Is.EqualTo("12345678"), "First reference should have PubMed ID");
    }

    #endregion

    #region Sequence Validation Tests

    // INSDC 7.4.1 defines the full set of valid IUPAC nucleotide base codes.
    private const string IupacNucleotideCodes = "ACGTMRWSYKVHDBN";

    [Test]
    public void Parse_Sequence_ContainsOnlyValidIupacBases()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        // Evidence: INSDC 7.4.1 — valid bases are A,C,G,T plus IUPAC ambiguity codes M,R,W,S,Y,K,V,H,D,B,N
        Assert.That(record.Sequence.All(c => IupacNucleotideCodes.Contains(c)), Is.True,
            "Sequence should contain only valid IUPAC nucleotide base codes");
    }

    [Test]
    public void Parse_Sequence_LengthMatchesLocus()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        // Evidence: LOCUS line declares sequence length
        Assert.That(record.Sequence.Length, Is.EqualTo(record.SequenceLength),
            "Actual sequence length should match declared length in LOCUS");
    }

    [Test]
    public void Parse_Sequence_NoWhitespaceOrNumbers()
    {
        var record = GenBankParser.Parse(SimpleGenBankRecord).First();

        Assert.Multiple(() =>
        {
            Assert.That(record.Sequence, Does.Not.Contain(" "));
            Assert.That(record.Sequence, Does.Not.Contain("\n"));
            Assert.That(record.Sequence, Does.Not.Contain("\t"));
            Assert.That(record.Sequence.Any(char.IsDigit), Is.False);
        });
    }

    // Evidence: INSDC 7.4.1 — real GenBank sequences may contain IUPAC ambiguity codes
    private const string RecordWithAmbiguity = @"LOCUS       AMBIG001                  20 bp    DNA     linear   SYN 01-JAN-2024
DEFINITION  Test sequence with IUPAC ambiguity codes.
ACCESSION   AMBIG001
ORIGIN      
        1 acgtnrywsm kvhdbacgtn
//";

    [Test]
    public void Parse_SequenceWithAmbiguityCodes_PreservesIupacBases()
    {
        // Evidence: INSDC 7.4.1 — valid IUPAC nucleotide base codes include ambiguity characters
        var record = GenBankParser.Parse(RecordWithAmbiguity).First();

        Assert.Multiple(() =>
        {
            Assert.That(record.Sequence.Length, Is.EqualTo(20));
            Assert.That(record.Sequence, Is.EqualTo("ACGTNRYWSMKVHDBACGTN"));
            Assert.That(record.Sequence.All(c => IupacNucleotideCodes.Contains(c)), Is.True,
                "All characters should be valid IUPAC codes");
        });
    }

    #endregion

    #region Empty/Minimal Record Edge Cases

    private const string RecordWithoutFeatures = @"LOCUS       NOFEAT001                 20 bp    DNA     linear   UNK 01-JAN-2024
DEFINITION  Record without features section.
ACCESSION   NOFEAT001
ORIGIN      
        1 acgtacgtac gtacgtacgt
//";

    [Test]
    public void Parse_RecordWithoutFeatures_ReturnsEmptyFeaturesList()
    {
        var record = GenBankParser.Parse(RecordWithoutFeatures).First();

        Assert.That(record.Features, Is.Not.Null);
        Assert.That(record.Features.Count, Is.EqualTo(0));
    }

    [Test]
    public void Parse_WhitespaceOnlyContent_ReturnsEmpty()
    {
        var records = GenBankParser.Parse("   \n\t  ").ToList();

        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_NoLocusLine_ReturnsEmpty()
    {
        var records = GenBankParser.Parse("Some random text without LOCUS").ToList();

        Assert.That(records, Is.Empty);
    }

    #endregion
}
