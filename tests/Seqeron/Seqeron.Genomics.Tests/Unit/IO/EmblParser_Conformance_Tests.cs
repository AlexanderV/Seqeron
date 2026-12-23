namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// PARSE-EMBL-001 conformance: EMBL User Manual (Release 143) and INSDC Feature Table Definition.
/// Expected values were cross-checked with Biopython 1.89 <c>SeqIO.parse(..., "embl")</c>.
/// </summary>
[TestFixture]
public class EmblParser_Conformance_Tests
{
    private const string Record = """
        ID   X56734; SV 1; linear; mRNA; STD; PLN; 40 BP.
        XX
        AC   X56734; S46826;
        AC   Y00001; X00001-X00005;
        XX
        PR   Project:PRJNA60715;
        XX
        DT   12-SEP-1991 (Rel. 29, Created)
        DT   25-NOV-2005 (Rel. 85, Last updated, Version 11)
        XX
        DE   Trifolium repens mRNA for non-cyanogenic
        DE   beta-glucosidase
        XX
        KW   beta-glucosidase; Trifolium sp.; linamarase
        KW   white clover.
        XX
        OS   Bacillus sp.
        OC   Bacteria; Firmicutes; Bacillales;
        OC   Bacillus.
        OG   Plasmid pUC8
        XX
        RN   [5]
        RC   revised
        RP   1-10, 21-40
        RX   DOI; 10.1007/BF00039495.
        RX   PUBMED; 1907511.
        RG   Genome Consortium
        RA   Oxtoby E., Dunn M.A.;
        RT   "Nucleotide sequence of the "cyanogenic"
        RT   beta-glucosidase from "clover"";
        RL   Plant Mol. Biol. 17(2):209-219(1991).
        XX
        RN   [6]
        RA   Hughes M.A.;
        RT   ;
        RL   Submitted (19-NOV-1990) to the INSDC.
        XX
        DR   MGI; 98599; Tcrb-V4.
        DR   EuropePMC; PMC99098; 11752244.
        XX
        CC   First comment line
        CC   second comment line
        XX
        FH   Key             Location/Qualifiers
        FH
        FT   CDS             join(1..10,
        FT                   21..40)
        FT                   /db_xref="GOA:P26204"
        FT                   /db_xref="InterPro:IPR001360"
        FT                   /experiment="experimental evidence, no additional details
        FT                   recorded"
        FT                   /note="see
        FT                   /tmp/path and ""quoted"" text"
        FT                   /pseudo
        FT                   /translation="MD
        FT                   FI"
        FT   misc_feature    complement(5^6)
        XX
        SQ   Sequence 40 BP; 10 A; 10 C; 10 G; 10 T; 0 other;
             aaaaaaaaaa cccccccccc gggggggggg tttttttttt                              40
        //
        """;

    private static EmblParser.EmblRecord Parse() => EmblParser.Parse(Record).Single();

    [Test]
    public void Header_AllLineTypes()
    {
        var r = Parse();

        Assert.Multiple(() =>
        {
            Assert.That(r.Accession, Is.EqualTo("X56734"));
            Assert.That(r.EntryName, Is.EqualTo("X56734"));
            Assert.That(r.SequenceVersion, Is.EqualTo("1"));
            Assert.That(r.Accessions, Is.EqualTo(new[] { "X56734", "S46826", "Y00001", "X00001-X00005" }));
            Assert.That(r.Description, Is.EqualTo("Trifolium repens mRNA for non-cyanogenic beta-glucosidase"));
            Assert.That(r.Keywords, Is.EqualTo(new[] { "beta-glucosidase", "Trifolium sp.", "linamarase", "white clover" }));
            Assert.That(r.Organism, Is.EqualTo("Bacillus sp."), "OS has no terminating full stop (3.4.7)");
            Assert.That(r.OrganismClassification, Is.EqualTo(new[] { "Bacteria", "Firmicutes", "Bacillales", "Bacillus" }));
            Assert.That(r.Organelle, Is.EqualTo("Plasmid pUC8"));
            Assert.That(r.Project, Is.EqualTo("Project:PRJNA60715"));
            Assert.That(r.Dates, Has.Count.EqualTo(2));
            Assert.That(r.Comment, Is.EqualTo("First comment line\nsecond comment line"));
            Assert.That(r.DatabaseReferences[0], Is.EqualTo(new EmblParser.DatabaseReference("MGI", "98599", "Tcrb-V4")));
            Assert.That(r.DatabaseReferences[1].SecondaryId, Is.EqualTo("11752244"));
            Assert.That(r.Sequence, Is.EqualTo("AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTT"));
            Assert.That(r.AdditionalFields.Keys, Is.EquivalentTo(new[] { "PR", "DT", "OG", "DR", "CC" }),
                "sequence data lines are not an additional field");
        });
    }

    [Test]
    public void References_TitleQuotesAndCrossReferences()
    {
        var refs = Parse().References;

        Assert.Multiple(() =>
        {
            Assert.That(refs, Has.Count.EqualTo(2));
            Assert.That(refs[0].Number, Is.EqualTo(5));
            Assert.That(refs[0].Title,
                Is.EqualTo("Nucleotide sequence of the \"cyanogenic\" beta-glucosidase from \"clover\""));
            Assert.That(refs[0].PubMed, Is.EqualTo("1907511"));
            Assert.That(refs[0].Doi, Is.EqualTo("10.1007/BF00039495"));
            Assert.That(refs[0].Agricola, Is.Null);
            Assert.That(refs[0].Group, Is.EqualTo("Genome Consortium"));
            Assert.That(refs[0].Comment, Is.EqualTo("revised"));
            Assert.That(refs[0].Positions, Is.EqualTo("1-10, 21-40"));
            Assert.That(refs[1].Title, Is.Empty, "a lone ';' means no title (3.4.10.7)");
        });
    }

    [Test]
    public void Features_WrappedLocationRepeatedAndContinuedQualifiers()
    {
        var r = Parse();
        var cds = r.Features[0];

        Assert.Multiple(() =>
        {
            Assert.That(cds.Location.RawLocation, Is.EqualTo("join(1..10,21..40)"));
            Assert.That(cds.QualifierValues["db_xref"], Is.EqualTo(new[] { "GOA:P26204", "InterPro:IPR001360" }));
            Assert.That(cds.Qualifiers["db_xref"], Is.EqualTo("InterPro:IPR001360"));
            Assert.That(cds.Qualifiers["experiment"],
                Is.EqualTo("experimental evidence, no additional details recorded"));
            Assert.That(cds.Qualifiers["note"], Is.EqualTo("see /tmp/path and \"quoted\" text"));
            Assert.That(cds.Qualifiers["pseudo"], Is.EqualTo("true"));
            Assert.That(cds.Qualifiers["translation"], Is.EqualTo("MDFI"));
            Assert.That(EmblParser.ExtractSequence(r, cds.Location), Is.EqualTo("AAAAAAAAAAGGGGGGGGGGTTTTTTTTTT"));

            var site = r.Features[1].Location;
            Assert.That(site.IsBetween, Is.True);
            Assert.That(site.IsComplement, Is.True);
            Assert.That((site.Start, site.End), Is.EqualTo((5, 6)));
            Assert.That(EmblParser.ExtractSequence(r, site), Is.Empty);
        });
    }

    [TestCase("join(complement(4..6),1..3)", false, "CCGAAA")]
    [TestCase("join(complement(4..6),complement(1..3))", true, "CCGTTT")]
    [TestCase("complement(join(1..3,4..6))", true, "CCGTTT")]
    public void Location_PerSegmentStrand_AsBiopython(string location, bool complement, string expected)
    {
        var record = EmblParser.Parse(
            "ID   T; SV 1; linear; genomic DNA; STD; UNC; 6 BP.\nSQ   Sequence 6 BP;\n     aaacgg  6\n//").Single();
        var parsed = EmblParser.ParseLocation(location);

        Assert.That(parsed.IsComplement, Is.EqualTo(complement));
        Assert.That(EmblParser.ExtractSequence(record, parsed), Is.EqualTo(expected));
    }

    [Test]
    public void Location_AcrossTheOriginOfACircularMolecule()
    {
        const string circular =
            "ID   C; SV 1; circular; genomic DNA; STD; PRO; 10 BP.\nFH   Key             Location/Qualifiers\n" +
            "FT   gene            9..2\nSQ   Sequence 10 BP;\n     acgtacgtgg  10\n//";
        var r = EmblParser.Parse(circular).Single();

        Assert.That(EmblParser.ExtractSequence(r, r.Features[0].Location), Is.EqualTo("GGAC"));
    }

    // Pre-2006 and patent-protein ID layouts (Biopython EmblScanner).
    [TestCase("SC10H5 standard; DNA; PRO; 4870 BP.", "SC10H5", "DNA", "", "PRO", 4870, "bp")]
    [TestCase("BSUB9999   standard; circular DNA; PRO; 4214630 BP.", "BSUB9999", "DNA", "circular", "PRO", 4214630, "bp")]
    [TestCase("DI500001       STANDARD;      PRT;   111 AA.", "DI500001", "", "", "", 111, "aa")]
    [TestCase("NRP_AX000635; PRT; NR1; 15 SQ", "NRP_AX000635", "PRT", "", "NR1", 0, "bp")]
    [TestCase("A00022; SV 1; linear; protein; PRT; SYN; 14 AA.", "A00022", "protein", "linear", "SYN", 14, "aa")]
    public void IdLine_Layouts(string id, string name, string molecule, string topology, string division,
        int length, string unit)
    {
        var r = EmblParser.Parse($"ID   {id}\nXX\n//").Single();

        Assert.Multiple(() =>
        {
            Assert.That(r.EntryName, Is.EqualTo(name));
            Assert.That(r.MoleculeType, Is.EqualTo(molecule));
            Assert.That(r.Topology, Is.EqualTo(topology));
            Assert.That(r.TaxonomicDivision, Is.EqualTo(division));
            Assert.That(r.SequenceLength, Is.EqualTo(length));
            Assert.That(r.LengthUnit, Is.EqualTo(unit));
        });
    }

    [Test]
    public void PreTwoThousandSix_AccessionComesFromAcLine_VersionFromSvLine()
    {
        var r = EmblParser.Parse(
            "ID   SC10H5 standard; DNA; PRO; 4870 BP.\nAC   AL031232;\nSV   AL031232.1\n//").Single();

        Assert.That((r.Accession, r.EntryName, r.SequenceVersion), Is.EqualTo(("AL031232", "SC10H5", "1")));
    }

    [Test]
    public void ConRecord_ConstructLinesAreJoined()
    {
        var r = EmblParser.Parse(
            "ID   AL1; SV 2; circular; genomic DNA; CON; PRO; 20 BP.\nCO   join(Z1.1:1..10,\nCO   gap(10))\n//").Single();

        Assert.That(r.Construct, Is.EqualTo("join(Z1.1:1..10,gap(10))"));
        Assert.That(EmblParser.ToGenBank(r).AdditionalFields["CONTIG"], Is.EqualTo(r.Construct));
    }

    [Test]
    public void Parse_IgnoresPreambleAndByteOrderMark_AndHandlesCrLfAndSeveralRecords()
    {
        var text = "\uFEFFID   A1; SV 1; linear; DNA; STD; UNC; 4 BP.\r\nSQ   Sequence 4 BP;\r\n     acgt 4\r\n//\r\n" +
                   "release header\r\nID   A2; SV 1; linear; DNA; STD; UNC; 2 BP.\r\nSQ   Sequence 2 BP;\r\n     ac 2\r\n//\r\n";

        Assert.That(EmblParser.Parse(text).Select(r => (r.Accession, r.Sequence)),
            Is.EqualTo(new[] { ("A1", "ACGT"), ("A2", "AC") }));
        Assert.That(EmblParser.Parse("preamble\n" + text.TrimStart('\uFEFF')).Count(), Is.EqualTo(2));
    }

    [Test]
    public void ToGenBank_UsesGenBankVocabulary_AndRoundTrips()
    {
        var gb = EmblParser.ToGenBank(Parse());
        var again = GenBankParser.Parse(GenBankParser.ToGenBankString(gb)).Single();

        Assert.Multiple(() =>
        {
            Assert.That(gb.Version, Is.EqualTo("X56734.1"));
            Assert.That(gb.Date, Is.EqualTo(new DateTime(2005, 11, 25, 0, 0, 0, DateTimeKind.Unspecified)));
            Assert.That(gb.References[0].PubMed, Is.EqualTo("1907511"));
            Assert.That(gb.References[0].BaseRange, Is.EqualTo("bases 1 to 10; 21 to 40"));
            Assert.That(again.Accessions, Is.EqualTo(Parse().Accessions));
            Assert.That(again.Sequence, Is.EqualTo(Parse().Sequence));
            Assert.That(again.Features[0].QualifierValues["db_xref"], Has.Count.EqualTo(2));
            Assert.That(again.DbLinks, Is.EqualTo(new[] { "BioProject: PRJNA60715" }));
        });
    }

    // Biopython 1.89 GenBank writer: _get_data_division / molecule_type shortening.
    [TestCase("genomic DNA", "HUM", "DNA", "PRI")]
    [TestCase("unassigned DNA", "MUS", "DNA", "ROD")]
    [TestCase("viral cRNA", "PRO", "cRNA", "BCT")]
    [TestCase("transcribed RNA", "FUN", "RNA", "PLN")]
    [TestCase("mRNA", "TGN", "mRNA", "UNK")]
    public void ToGenBank_MapsMoleculeTypeAndDivision(string molecule, string division, string gbMolecule, string gbDivision)
    {
        var r = EmblParser.Parse($"ID   T; SV 1; linear; {molecule}; STD; {division}; 4 BP.\n//").Single();
        var gb = EmblParser.ToGenBank(r);

        Assert.That((gb.MoleculeType, gb.Division), Is.EqualTo((gbMolecule, gbDivision)));
    }

    [Test]
    public void SequenceIO_UsesTheSameParser()
    {
        var r = SequenceIO.ParseEmblString(Record).Single();

        Assert.Multiple(() =>
        {
            Assert.That(r.Id, Is.EqualTo("X56734"));
            Assert.That(r.Features, Has.Count.EqualTo(2));
            Assert.That(r.Features[0].Location, Is.EqualTo("join(1..10,21..40)"));
            Assert.That(r.Features[0].QualifierValues["db_xref"], Has.Count.EqualTo(2));
            Assert.That(r.References, Has.Count.EqualTo(2));
            Assert.That(r.References[0].PubMed, Is.EqualTo("1907511"));
            Assert.That(r.Metadata["MoleculeType"], Is.EqualTo("mRNA"));
            Assert.That(r.Metadata["Division"], Is.EqualTo("PLN"));
        });
    }
}
