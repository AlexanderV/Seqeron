// HLA-DB-001 — hla.dat (EMBL) reader, CDS join / translation, cross-file consistency and database assembly
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M32-M46, S2 (hla.dat part), S9, S12, C1; INV-8, INV-9, INV-10)
// Source: IPD-IMGT/HLA release 3.66.0 hla.dat and Manual (https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/) — IMGT-9: EMBL entries,
//         `FT` key at column 6 / text at column 22, CDS = join(...) over several FT lines with `<`/`>` partial markers, multi-line
//         /translation, /pseudo, /partial, /codon_start, stubs `ID ...; 0 BP.` without CDS, 47 622 entries = 47 424 live + 198 stubs;
//         IMGT-8 hla_nuc / hla_prot FASTA (1098 nt = 366 codons; 47 176 translations = 47 176 protein records);
//         NCBI standard genetic code (translation table 1, GC-1) — https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
// Fixtures: SYNTHETIC hla.dat (7 entries) and FASTA files under TestData/Hla/ (Appendix A: CDS and exon arithmetic, SQ counts).
// Research-grade, alpha, not for clinical or diagnostic use.

using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Dat_Tests
{
    private static HlaDatEntry Entry(IEnumerable<HlaDatEntry> entries, string id) => entries.Single(e => e.AlleleId == id);

    private static List<HlaDatEntry> ParseDatText(string text)
    {
        using var reader = new StringReader(text);
        return HlaAlleleDatabase.ParseDat(reader).ToList();
    }

    private static string[] Qualifier(HlaDatFeature feature, string name) =>
        feature.Qualifiers.Where(q => q.Key == name).Select(q => q.Value).ToArray();

    /// <summary>A reader that serves a fixed prefix and then fails, to prove that ParseDat does not read ahead of what it yields (S9).</summary>
    private sealed class FailingAfterReader(string prefix) : TextReader
    {
        private int _position;

        public override int Peek() => _position < prefix.Length ? prefix[_position] : throw new IOException("stream broken after the first entry");

        public override int Read() => _position < prefix.Length ? prefix[_position++] : throw new IOException("stream broken after the first entry");
    }

    #region ParseDat(TextReader) — inventory, header, stubs

    // M32 - 7 entries in file order; the two stubs have DeclaredLength 0, no sequence, no CDS; 5 live.
    [Test]
    public void ParseDat_Fixture_InventoryAndStubs()
    {
        List<HlaDatEntry> entries = FixtureDat();

        Assert.Multiple(() =>
        {
            Assert.That(entries.Select(e => e.AlleleId), Is.EqualTo(new[] { "HLA99001", "HLA99002", "HLA99011", "HLA99012", "HLA99009", "HLA99900", "HLA99901" }),
                "seven entries in file order (Appendix A, IMGT-9)");
            Assert.That(entries.Count(e => e.IsStub), Is.EqualTo(2), "two stubs (CORNER-2)");
            Assert.That(entries.Count(e => !e.IsStub), Is.EqualTo(5), "five live entries");
            foreach (HlaDatEntry stub in entries.Where(e => e.AlleleId is "HLA99900" or "HLA99901"))
            {
                Assert.That(stub.IsStub, Is.True, $"{stub.AlleleId}: `0 BP.` means stub (CORNER-2, INV-10)");
                Assert.That(stub.DeclaredLength, Is.EqualTo(0), $"{stub.AlleleId}: declared length 0 (INV-10)");
                Assert.That(stub.Sequence, Is.Empty, $"{stub.AlleleId}: no sequence");
                Assert.That(stub.Cds, Is.Null, $"{stub.AlleleId}: no CDS (INV-10)");
                Assert.That(HlaAlleleDatabase.TranslateCds(stub), Is.Null, $"{stub.AlleleId}: nothing to translate");
            }
        });
    }

    // M33 - the free-text description of a stub: the second DE line is kept; the one-line `2011)` form is not misread as a name.
    [Test]
    public void ParseDat_Stubs_KeepFreeTextDescription()
    {
        List<HlaDatEntry> entries = FixtureDat();

        Assert.Multiple(() =>
        {
            Assert.That(Entry(entries, "HLA99900").Description, Does.Contain("Sequence shown to be identical to A*90:01:01:02N (July 2001)"),
                "two DE lines, the second is a free-text note (IMGT-9, CORNER-2)");
            Assert.That(Entry(entries, "HLA99901").Description, Is.EqualTo("2011)"), "a DE that is only the tail of a sentence (IMGT-9, CORNER-2)");
        });
    }

    // M34 - ID/SV/DE and the SQ block of HLA99001 and HLA99002: base counts equal the SQ header, upper-cased (A8).
    [Test]
    public void ParseDat_LiveEntries_HeaderAndSequenceCounts()
    {
        List<HlaDatEntry> entries = FixtureDat();
        HlaDatEntry a = Entry(entries, "HLA99001");
        HlaDatEntry n = Entry(entries, "HLA99002");

        Assert.Multiple(() =>
        {
            Assert.That(a.SequenceVersion, Is.EqualTo(2), "`ID ...; SV 2;` (IMGT-9)");
            Assert.That(a.DeclaredLength, Is.EqualTo(685), "`685 BP.` (IMGT-9)");
            Assert.That(a.Sequence, Has.Length.EqualTo(685), "SQ block length equals the ID length (IMGT-9)");
            Assert.That(CountOf(a.Sequence, 'A'), Is.EqualTo(185), "SQ header: 185 A (Appendix A)");
            Assert.That(CountOf(a.Sequence, 'C'), Is.EqualTo(156), "SQ header: 156 C (Appendix A)");
            Assert.That(CountOf(a.Sequence, 'G'), Is.EqualTo(155), "SQ header: 155 G (Appendix A)");
            Assert.That(CountOf(a.Sequence, 'T'), Is.EqualTo(189), "SQ header: 189 T (Appendix A)");
            Assert.That(a.Sequence.Count(c => !"ACGT".Contains(c)), Is.EqualTo(0), "0 other, and upper case (ASSUMPTION A8: hla.dat is lower case)");
            Assert.That(a.Description, Is.EqualTo("HLA-A*90:01:01:01, Human MHC Class I sequence"), "DE line (IMGT-9)");
            Assert.That(a.AlleleQualifier, Is.EqualTo("HLA-A*90:01:01:01"), "/allele qualifier of the CDS (IMGT-9)");
            Assert.That(CountOf(n.Sequence, 'A'), Is.EqualTo(187), "HLA99002 SQ header: 187 A (Appendix A)");
            Assert.That(CountOf(n.Sequence, 'C'), Is.EqualTo(155), "HLA99002 SQ header: 155 C");
            Assert.That(CountOf(n.Sequence, 'G'), Is.EqualTo(155), "HLA99002 SQ header: 155 G");
            Assert.That(CountOf(n.Sequence, 'T'), Is.EqualTo(188), "HLA99002 SQ header: 188 T");
        });
    }

    // C1 - the sequence version of the ID line (SV HLA99001.2) per entry.
    [Test]
    public void ParseDat_SequenceVersion_PerEntry()
    {
        List<HlaDatEntry> entries = FixtureDat();

        Assert.Multiple(() =>
        {
            Assert.That(Entry(entries, "HLA99001").SequenceVersion, Is.EqualTo(2), "SV HLA99001.2 (Evidence C1)");
            Assert.That(Entry(entries, "HLA99009").SequenceVersion, Is.EqualTo(1), "SV HLA99009.1 (Evidence C1)");
            Assert.That(Entry(entries, "HLA99012").SequenceVersion, Is.EqualTo(1), "SV HLA99012.1 (Evidence C1)");
        });
    }

    #endregion

    #region GetCdsSequence / TranslateCds

    // M35 - CDS join from feature locations: six segments, the 213-nt string of Appendix A, equal to the hla_nuc record (INV-9).
    [Test]
    public void GetCdsSequence_JoinOfSixExons_EqualsNucRecord()
    {
        HlaDatEntry entry = Entry(FixtureDat(), "HLA99001");
        HlaSequenceRecord nuc = FixtureFasta(NucleotideFastaFile).Single(r => r.AlleleId == "HLA99001");

        string cds = HlaAlleleDatabase.GetCdsSequence(entry);

        Assert.Multiple(() =>
        {
            Assert.That(entry.Cds, Is.Not.Null, "CDS feature present");
            Assert.That(entry.Cds!.Segments.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (13, 45), (142, 186), (261, 296), (399, 437), (518, 547), (646, 675) }),
                "join(13..45,142..186,261..296,399..437,518..547,646..675) (Appendix A)");
            Assert.That(entry.Cds.Segments.Select(s => s.End - s.Start + 1), Is.EqualTo(new[] { 33, 45, 36, 39, 30, 30 }),
                "exon lengths 33,45,36,39,30,30 (Appendix A)");
            Assert.That(cds, Is.EqualTo(Cds1), "the 213-nt CDS (Appendix A: 70 codons + TAA)");
            Assert.That(cds, Does.StartWith("ATGAAAACT").And.EndWith("GATCCTTAA"), "begins ATG, ends TAA (Appendix A)");
            Assert.That(cds, Is.EqualTo(nuc.Sequence), "INV-9: GetCdsSequence equals the hla_nuc record of the same AlleleID (IMGT-8)");
            Assert.That(cds.Length % 3, Is.EqualTo(0), "a complete CDS is a multiple of 3 (INV-9)");
        });
    }

    // M36 - the real location of HLA00001 written over two FT lines parses to eight segments summing to 1098 nt = 366 codons.
    [Test]
    public void ParseDat_RealLocationOverTwoFtLines_EightSegments()
    {
        string sequence = string.Concat(Enumerable.Repeat("acgt", 801)).Substring(0, 3203);
        string text = DatEntry(
            "HLA90000",
            sequence,
            [
                "FT   source          1..3203",
                "FT   CDS             join(301..373,504..773,1015..1290,1870..2145,2248..2364,",
                "FT                   2807..2839,2982..3029,3199..3203)",
                "FT                   /codon_start=1",
            ]);
        (int Start, int End)[] expected =
            [(301, 373), (504, 773), (1015, 1290), (1870, 2145), (2248, 2364), (2807, 2839), (2982, 3029), (3199, 3203)];

        HlaDatEntry entry = ParseDatText(text).Single();
        string cds = HlaAlleleDatabase.GetCdsSequence(entry);

        Assert.Multiple(() =>
        {
            Assert.That(entry.Cds!.Segments.Select(s => (s.Start, s.End)), Is.EqualTo(expected),
                "location of A*01:01:01:01 (HLA00001) verbatim from hla.dat 3.66.0 (IMGT-9)");
            Assert.That(entry.Cds.Segments.Select(s => s.End - s.Start + 1), Is.EqualTo(new[] { 73, 270, 276, 276, 117, 33, 48, 5 }),
                "73+270+276+276+117+33+48+5 (Appendix A)");
            Assert.That(cds, Has.Length.EqualTo(1098), "sum 1098 = hla_nuc length = 366 codons (IMGT-8, Appendix A)");
            Assert.That(cds, Is.EqualTo(string.Concat(expected.Select(r => sequence.Substring(r.Start - 1, r.End - r.Start + 1)).Select(s => s.ToUpperInvariant()))),
                "the CDS is the upper-case concatenation of the segments of the sequence (IMGT-9, ASSUMPTION A8)");
        });
    }

    // M37 - multi-line /translation, the standard genetic code and the hla_prot record agree (INV-8, GC-1).
    [Test]
    public void TranslateCds_Hla99001_EqualsTranslationAndProteinRecord()
    {
        HlaDatEntry entry = Entry(FixtureDat(), "HLA99001");
        HlaSequenceRecord protein = FixtureFasta(ProteinFastaFile).Single(r => r.AlleleId == "HLA99001");

        string? translated = HlaAlleleDatabase.TranslateCds(entry);

        Assert.Multiple(() =>
        {
            Assert.That(translated, Is.EqualTo(Peptide1), "70 aa; the TAA stop is not part of the protein (Appendix A, GC-1)");
            Assert.That(entry.Translation, Is.EqualTo(Peptide1), "/translation over two FT lines (45 + 25 aa) joined (IMGT-9)");
            Assert.That(protein.Sequence, Is.EqualTo(Peptide1), "hla_prot record (IMGT-8)");
        });
    }

    // M38 - the null allele: TCT (Ser) -> TAA at CDS nt 58-60, the protein stops after 19 residues (CORNER-4).
    [Test]
    public void GetCdsSequence_NullAllele_DiffersOnlyAtCodon20()
    {
        HlaDatEntry entry = Entry(FixtureDat(), "HLA99002");
        HlaSequenceRecord nuc = FixtureFasta(NucleotideFastaFile).Single(r => r.AlleleId == "HLA99002");
        string expected = Cds1.Remove(57, 3).Insert(57, "TAA");

        string cds = HlaAlleleDatabase.GetCdsSequence(entry);

        Assert.Multiple(() =>
        {
            Assert.That(Cds1.Substring(57, 3), Is.EqualTo("TCT"), "precondition: codon 20 of HLA99001 is TCT (Ser), Appendix A");
            Assert.That(cds, Is.EqualTo(expected), "CDS nt 58-60 TCT -> TAA, everything else equal to HLA99001 (Appendix A)");
            Assert.That(cds, Is.EqualTo(nuc.Sequence), "INV-9: equals the hla_nuc record");
            Assert.That(HlaAlleleDatabase.TranslateCds(entry), Is.EqualTo(NullAllelePeptide), "translation stops at the premature TAA: 19 aa (GC-1)");
            Assert.That(entry.Translation, Is.EqualTo(NullAllelePeptide), "/translation of the null allele (IMGT-8: real A*01:01:01:02N = 200 aa)");
        });
    }

    // M39 - partial CDS: `<`/`>` markers, /codon_start=2 drops one nucleotide, translation has no stop; a complete CDS has neither flag.
    [Test]
    public void ParseDat_PartialCds_FlagsCodonStartAndTranslation()
    {
        List<HlaDatEntry> entries = FixtureDat();
        HlaDatEntry partial = Entry(entries, "HLA99011");
        HlaDatEntry complete = Entry(entries, "HLA99001");

        Assert.Multiple(() =>
        {
            Assert.That(partial.Cds!.IsPartial5, Is.True, "`<1` marks a 5' partial CDS (IMGT-9, CORNER-11)");
            Assert.That(partial.Cds.IsPartial3, Is.True, "`>97` marks a 3' partial CDS (IMGT-9, CORNER-11)");
            Assert.That(partial.Cds.CodonStart, Is.EqualTo(2), "/codon_start=2 (IMGT-9: real join(<1..270,271..546) with /codon_start=3)");
            Assert.That(partial.Cds.Segments.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (1, 46), (59, 97) }), "markers are not part of the numbers");
            Assert.That(HlaAlleleDatabase.GetCdsSequence(partial), Has.Length.EqualTo(85), "46 + 39 = 85 nt (Appendix A)");
            Assert.That(HlaAlleleDatabase.TranslateCds(partial), Is.EqualTo(PartialPeptide), "drop 1 nt, 28 codons, no stop (Appendix A)");
            Assert.That(complete.Cds!.IsPartial5, Is.False, "a complete CDS has no 5' marker");
            Assert.That(complete.Cds.IsPartial3, Is.False, "a complete CDS has no 3' marker");
        });
    }

    // M40 - /pseudo entry: no translation, CDS spans 101 nt of a 120-nt sequence.
    [Test]
    public void ParseDat_PseudoEntry_FlagAndNoTranslation()
    {
        List<HlaDatEntry> entries = FixtureDat();
        HlaDatEntry pseudo = Entry(entries, "HLA99012");

        Assert.Multiple(() =>
        {
            Assert.That(pseudo.Cds!.IsPseudo, Is.True, "/pseudo (IMGT-9: 1224 entries, translation missing for 248, CORNER-11)");
            Assert.That(pseudo.Translation, Is.Null, "no /translation for a pseudogene entry (CORNER-11)");
            Assert.That(HlaAlleleDatabase.GetCdsSequence(pseudo), Has.Length.EqualTo(101), "join(1..60,80..120) = 60 + 41 (Appendix A)");
            Assert.That(pseudo.DeclaredLength, Is.EqualTo(120), "ID length 120 (Appendix A)");
            Assert.That(Entry(entries, "HLA99001").Cds!.IsPseudo, Is.False, "HLA99001 is not a pseudogene entry");
        });
    }

    // M41 - MICA-style entry: DE and /allele carry no `HLA-` (CORNER-1); CDS 30 + 33 nt; translation of 20 aa.
    [Test]
    public void ParseDat_MicaEntry_NoHlaPrefix()
    {
        HlaDatEntry mica = Entry(FixtureDat(), "HLA99009");

        Assert.Multiple(() =>
        {
            Assert.That(mica.Description, Is.EqualTo("MICA*090:01, Human MHC Class I chain-related gene"), "MICA names carry no `HLA-` (CORNER-1)");
            Assert.That(mica.AlleleQualifier, Is.EqualTo("MICA*090:01"), "/allele without prefix (CORNER-1)");
            Assert.That(mica.Cds!.Segments.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (8, 37), (52, 84) }), "join(8..37,52..84) (Appendix A)");
            Assert.That(HlaAlleleDatabase.GetCdsSequence(mica), Is.EqualTo(MicaCds), "63 nt = 30 + 33 (Appendix A)");
            Assert.That(HlaAlleleDatabase.TranslateCds(mica), Is.EqualTo(MicaPeptide), "20 aa (Appendix A, GC-1)");
        });
    }

    #endregion

    #region ParseDat — features and tolerance

    // M42 - feature keys, exon/intron coordinates and numbers, repeated qualifier values, the unknown key `misc_feature` tolerated.
    [Test]
    public void ParseDat_Features_KeysCoordinatesQualifiers()
    {
        HlaDatEntry entry = Entry(FixtureDat(), "HLA99001");
        IReadOnlyList<HlaDatFeature> features = entry.Features;
        string[] expectedKeys = ["source", "UTR", "UTR", "CDS", "misc_feature", "exon", "exon", "exon", "exon", "exon", "exon", "intron", "intron", "intron", "intron", "intron"];
        (int Start, int End)[] exons = [(13, 45), (142, 186), (261, 296), (399, 437), (518, 547), (646, 675)];
        (int Start, int End)[] introns = [(46, 141), (187, 260), (297, 398), (438, 517), (548, 645)];

        List<HlaDatFeature> exonFeatures = features.Where(f => f.Key == "exon").ToList();
        List<HlaDatFeature> intronFeatures = features.Where(f => f.Key == "intron").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(features.Select(f => f.Key), Is.EqualTo(expectedKeys), "feature keys in file order (Appendix A, IMGT-9)");
            Assert.That(exonFeatures.Select(f => (f.Start, f.End)), Is.EqualTo(exons), "exons 1..6 at 13..45 ... 646..675 (Appendix A)");
            Assert.That(exonFeatures.Select(f => Qualifier(f, "number")[0]), Is.EqualTo(new[] { "1", "2", "3", "4", "5", "6" }), "exon /number 1..6 (IMGT-9)");
            Assert.That(intronFeatures.Select(f => (f.Start, f.End)), Is.EqualTo(introns), "introns 1..5 (Appendix A)");
            Assert.That(intronFeatures.Select(f => Qualifier(f, "number")[0]), Is.EqualTo(new[] { "1", "2", "3", "4", "5" }), "intron /number 1..5 (IMGT-9)");
            Assert.That(Qualifier(features[0], "cell_line"), Is.EqualTo(new[] { "SYN-1", "SYN-2" }), "a repeated qualifier keeps both values in order (IMGT-11)");
            Assert.That(features[0].Start, Is.EqualTo(1), "source 1..685: start");
            Assert.That(features[0].End, Is.EqualTo(685), "source 1..685: end");
        });
    }

    // S2 - an unknown FT key with an unknown (repeated) qualifier does not change any other part of any entry.
    [Test]
    public void ParseDat_UnknownKeyAndQualifier_Tolerated()
    {
        string original = Text(DatFile);
        string modified = original.Replace(
            "FT   misc_feature    3..7\nFT                   /note=\"unknown key, tolerated\"\n",
            "FT   foo             3..7\nFT                   /bar=\"x\"\nFT                   /bar=\"y\"\n");
        Assert.That(modified, Is.Not.EqualTo(original), "precondition: the fixture misc_feature block was replaced");

        List<HlaDatEntry> baseline = ParseDatText(original);
        List<HlaDatEntry> changed = ParseDatText(modified);

        Assert.Multiple(() =>
        {
            Assert.That(changed.Select(e => e.AlleleId), Is.EqualTo(baseline.Select(e => e.AlleleId)), "same entries (IMGT-11, CORNER-12)");
            for (int i = 0; i < baseline.Count; i++)
            {
                Assert.That(changed[i].Sequence, Is.EqualTo(baseline[i].Sequence), $"{baseline[i].AlleleId}: sequence unchanged");
                Assert.That(changed[i].Translation, Is.EqualTo(baseline[i].Translation), $"{baseline[i].AlleleId}: translation unchanged");
                if (baseline[i].Translation is not null)
                    Assert.That(HlaAlleleDatabase.TranslateCds(changed[i]), Is.EqualTo(HlaAlleleDatabase.TranslateCds(baseline[i])), $"{baseline[i].AlleleId}: translated CDS unchanged");
            }

            HlaDatFeature foo = changed[0].Features.Single(f => f.Key == "foo");
            Assert.That(Qualifier(foo, "bar"), Is.EqualTo(new[] { "x", "y" }), "the unknown qualifier is kept (IMGT-11)");
        });
    }

    // M43 - INV-8: every live entry with a /translation has an hla_prot record with the same AlleleID and the same protein; HLA99012 has neither.
    [Test]
    public void CrossFile_TranslationsEqualProteinRecords()
    {
        List<HlaDatEntry> entries = FixtureDat();
        List<HlaSequenceRecord> proteins = FixtureFasta(ProteinFastaFile);
        List<HlaDatEntry> withTranslation = entries.Where(e => e.Translation is not null).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(withTranslation.Select(e => e.AlleleId), Is.EquivalentTo(new[] { "HLA99001", "HLA99002", "HLA99011", "HLA99009" }),
                "four live entries have a /translation (Appendix A)");
            Assert.That(proteins, Has.Count.EqualTo(withTranslation.Count), "INV-8: number of protein records = number of entries with a /translation (IMGT-9: 47 176 = 47 176)");
            foreach (HlaDatEntry e in withTranslation)
            {
                Assert.That(proteins.Single(p => p.AlleleId == e.AlleleId).Sequence, Is.EqualTo(e.Translation), $"{e.AlleleId}: hla_prot record = /translation (INV-8, IMGT-8)");
                Assert.That(HlaAlleleDatabase.TranslateCds(e), Is.EqualTo(e.Translation), $"{e.AlleleId}: standard-code translation of the CDS = /translation (INV-8, GC-1)");
            }

            Assert.That(proteins.Any(p => p.AlleleId == "HLA99012"), Is.False, "the pseudogene entry has no protein record (CORNER-11)");
        });
    }

    // S9 - ParseDat is lazy: the first entry is yielded before the rest of the input is read; a failure later surfaces only on advancing.
    [Test]
    public void ParseDat_IsLazy_FirstEntryBeforeFailure()
    {
        string text = Text(DatFile);
        string firstEntry = text.Substring(0, text.IndexOf("\n//\n", StringComparison.Ordinal) + 4);
        using var reader = new FailingAfterReader(firstEntry);
        using IEnumerator<HlaDatEntry> iterator = HlaAlleleDatabase.ParseDat(reader).GetEnumerator();

        bool first = iterator.MoveNext();
        string? firstId = first ? iterator.Current.AlleleId : null;

        Assert.Multiple(() =>
        {
            Assert.That(first, Is.True, "the first entry is returned without reading further (S9: 353 MB file, IMGT-9)");
            Assert.That(firstId, Is.EqualTo("HLA99001"), "first entry");
            Assert.Throws<IOException>(() => iterator.MoveNext(), "the reader failure surfaces only when advancing");
        });
    }

    #endregion

    #region ParseDat — malformed input (ASSUMPTION A6)

    private const string TinySequence = "atgaaaactgcc";

    private static readonly string[] TinyFeatures =
    [
        "FT   source          1..12",
        "FT   CDS             1..12",
        "FT                   /codon_start=1",
    ];

    // M44 - an entry without its final `//` is never returned silently.
    [Test]
    public void ParseDat_MissingTerminator_Throws()
    {
        string text = DatEntry("HLA90001", TinySequence, TinyFeatures, terminator: null);

        var ex = Assert.Throws<FormatException>(() => ParseDatText(text), "a truncated entry (no `//`) is a format error (IMGT-9, ASSUMPTION A6)");

        Assert.That(ex!.Message, Does.Match(@"(?i)\bline \d+\b"), "the message names a line");
    }

    // M44 - a non-numeric location coordinate.
    [Test]
    public void ParseDat_BadLocation_ThrowsWithLineNumber()
    {
        string text = DatEntry("HLA90002", TinySequence, ["FT   source          1..12", "FT   CDS             join(1..x)"]);

        var ex = Assert.Throws<FormatException>(() => ParseDatText(text), "`join(1..x)` is not a location (IMGT-9, ASSUMPTION A6)");

        AssertNamesLine(ex!, 14, "bad CDS location (the CDS feature is on line 14: 12 header lines, source on 13)");
    }

    // M44 - an ID line without the `; SV n;` field.
    [Test]
    public void ParseDat_IdLineWithoutSequenceVersion_ThrowsWithLineNumber()
    {
        string text = DatEntry("HLA90003", TinySequence, TinyFeatures).Replace("; SV 1;", ";");

        var ex = Assert.Throws<FormatException>(() => ParseDatText(text), "the ID line must carry `SV <n>` (IMGT-9, ASSUMPTION A6)");

        AssertNamesLine(ex!, 1, "ID line");
    }

    #endregion

    #region Build(...) — database assembly

    // M45 - assembly from every fixture file: a complete record, a partial record without a nuc record, an ungrouped record without sequences.
    [Test]
    public void Build_Fixture_RecordsCarryTheirSequencesAndGroups()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        bool found1 = db.TryGetAllele("HLA99001", out HlaAlleleRecord? full);
        bool found11 = db.TryGetAllele("HLA99011", out HlaAlleleRecord? partial);
        bool found6 = db.TryGetAllele("HLA99006", out HlaAlleleRecord? bare);

        Assert.Multiple(() =>
        {
            Assert.That(found1 && found11 && found6, Is.True, "all three ids are in Allelelist (Appendix A)");
            Assert.That(full!.Protein, Has.Length.EqualTo(70), "protein 70 aa (hla_prot)");
            Assert.That(full.Cds, Has.Length.EqualTo(213), "CDS 213 nt (hla_nuc)");
            Assert.That(full.Genomic, Has.Length.EqualTo(685), "genomic 685 nt (hla_gen)");
            Assert.That(full.GGroup, Is.EqualTo("A*90:01:01G"), "G group (Appendix A)");
            Assert.That(full.PGroup, Is.EqualTo("A*90:01P"), "P group (Appendix A)");
            Assert.That(full.IsPartial, Is.False, "complete CDS");
            Assert.That(partial!.IsPartial, Is.True, "`<`/`>` CDS (CORNER-11)");
            Assert.That(partial.Cds, Is.Null, "no hla_nuc record for HLA99011 (Appendix A)");
            Assert.That(partial.Protein, Is.EqualTo(PartialPeptide), "the protein of HLA99011 comes from the hla_prot record (28 aa)");
            Assert.That(bare!.Protein, Is.Null, "HLA99006 has no sequence in any file (Appendix A)");
            Assert.That(bare.Cds, Is.Null, "no CDS");
            Assert.That(bare.Genomic, Is.Null, "no genomic sequence");
            Assert.That(bare.GGroup, Is.Null, "ungrouped (Appendix A)");
            Assert.That(bare.PGroup, Is.Null, "ungrouped (Appendix A)");
        });
    }

    // M46 - 14 records, the two stubs are reported and produce no record.
    [Test]
    public void Build_Fixture_StubsAreReportedAndHaveNoRecord()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.Multiple(() =>
        {
            Assert.That(db.Records, Has.Count.EqualTo(14), "one record per Allelelist row (Appendix A)");
            Assert.That(db.StubIds, Is.EquivalentTo(new[] { "HLA99900", "HLA99901" }), "stubs are reported (IMGT-9, CORNER-2)");
            Assert.That(db.Records.Select(r => r.AlleleId), Does.Not.Contain("HLA99900").And.Not.Contain("HLA99901"), "stubs are not in Allelelist and give no record (CORNER-2)");
        });
    }

    // M46 - a duplicated AlleleID or a duplicated name is an error.
    [Test]
    public void Build_DuplicateAlleleIdOrName_Throws()
    {
        IReadOnlyList<HlaAlleleListEntry> duplicateId = ParseList("AlleleID,Allele\nHLA99001,A*90:01:01:01\nHLA99001,A*90:01:02\n");
        IReadOnlyList<HlaAlleleListEntry> duplicateName = ParseList("AlleleID,Allele\nHLA99001,A*90:01:01:01\nHLA99002,A*90:01:01:01\n");
        HlaGroupLine[] none = [];

        Assert.Multiple(() =>
        {
            Assert.Throws<FormatException>(() => HlaAlleleDatabase.Build(duplicateId, none, none), "duplicate AlleleID (ASSUMPTION A6)");
            Assert.Throws<FormatException>(() => HlaAlleleDatabase.Build(duplicateName, none, none), "duplicate name (ASSUMPTION A6)");
        });
    }

    // S12 - a dat entry whose id is in Allelelist but declares 0 BP is flagged as a stub; the record exists with null sequences (not an error).
    [Test]
    public void Build_ListedAlleleWithStubDatEntry_RecordHasNoSequences()
    {
        string stubText = Text(DatFile);
        int start = stubText.IndexOf("ID   HLA99900;", StringComparison.Ordinal);
        string stubEntry = stubText.Substring(start, stubText.IndexOf("\n//\n", start, StringComparison.Ordinal) + 4 - start).Replace("HLA99900", "HLA99001");
        HlaGroupLine[] none = [];

        HlaAlleleDatabase db = HlaAlleleDatabase.Build(ParseList("AlleleID,Allele\nHLA99001,A*90:01:01:01\n"), none, none, dat: ParseDatText(stubEntry));

        bool found = db.TryGetAllele("HLA99001", out HlaAlleleRecord? record);
        Assert.Multiple(() =>
        {
            Assert.That(found, Is.True, "the listed allele keeps its record");
            Assert.That(record!.Protein, Is.Null, "no protein from a stub");
            Assert.That(record.Cds, Is.Null, "no CDS from a stub");
            Assert.That(record.Genomic, Is.Null, "no genomic sequence from a stub");
            Assert.That(db.StubIds, Does.Contain("HLA99001"), "the 0 BP entry is flagged a stub (CORNER-2)");
        });
    }

    #endregion
}
