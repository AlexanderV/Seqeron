// HLA-DB-001 — IPD-IMGT/HLA release header, Allelelist.txt, hla_nom.txt and md5checksum.txt readers
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M1-M7, M25-M27, M52-M54, S2, S3, S13, C3)
// Source: IPD-IMGT/HLA release 3.66.0 README / wmda README (https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ ;
//         https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/) — IMGT-1 release_version / versioning, IMGT-2 six `#` lines,
//         IMGT-4 Allelelist.txt `AlleleID,Allele`, IMGT-6 hla_nom.txt six `;` fields.
//         hla.alleles.org "Naming Alleles" (https://hla.alleles.org/pages/nomenclature/naming_alleles/) — WHO-4 expression suffixes.
//         py-ard 2.4.6 log "Version: 3660" (PYARD-1).
// Fixtures: SYNTHETIC files under TestData/Hla/ (generator tools/review/oracles/B29/hla_db_fixture_oracle.py).
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Security.Cryptography;
using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;
using HlaSuffix = Seqeron.Genomics.Oncology.OncologyAnalyzer.HlaExpressionSuffix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_ReleaseAndLists_Tests
{
    private static string SuffixLetter(HlaSuffix suffix) => suffix switch
    {
        HlaSuffix.None => string.Empty,
        HlaSuffix.Null => "N",
        HlaSuffix.Low => "L",
        HlaSuffix.Secreted => "S",
        HlaSuffix.Cytoplasm => "C",
        HlaSuffix.Aberrant => "A",
        HlaSuffix.Questionable => "Q",
        _ => throw new ArgumentOutOfRangeException(nameof(suffix)),
    };

    private static HlaReleaseInfo ReleaseOf(string version, string date)
    {
        string text = $"# file: release_version.txt\n# date: {date}\n# version: {version}\n# origin: synthetic\n# repository: synthetic\n# author: synthetic";
        using var reader = new StringReader(text);
        return HlaAlleleDatabase.ParseReleaseHeader(reader);
    }

    #region ParseReleaseHeader(TextReader)

    // M1 - release_version.txt: six `#` lines, no final newline; version 3.99.0 -> release number 3990 (INV-1).
    [Test]
    public void ParseReleaseHeader_FixtureWithoutFinalNewline_ReadsAllSixKeys()
    {
        using StreamReader reader = Open(ReleaseVersionFile);

        HlaReleaseInfo info = HlaAlleleDatabase.ParseReleaseHeader(reader);

        Assert.Multiple(() =>
        {
            Assert.That(info.Version, Is.EqualTo("IPD-IMGT/HLA 3.99.0"), "`# version:` value (IMGT-1, fixture Appendix A)");
            Assert.That(info.ReleaseNumber, Is.EqualTo(3990), "release = major*1000 + minor*10 + patch = 3990 (IMGT-1 README Versioning, INV-1)");
            Assert.That(info.Date, Is.EqualTo(new DateOnly(2099, 1, 1)), "`# date:` value 2099-01-01 (fixture)");
            Assert.That(info.Header.Keys, Is.EquivalentTo(new[] { "file", "date", "version", "origin", "repository", "author" }),
                "the six header keys of every IMGT list file (IMGT-2)");
        });
    }

    // M2 - real release numbers: 3.66.0 -> 3660 (py-ard log "Version: 3660"), 3.44.0 -> 3440 (README "3.44.0 2021-04-20").
    [Test]
    public void ReleaseNumber_RealVersions_Map()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ReleaseOf("IPD-IMGT/HLA 3.66.0", "2026-10-14").ReleaseNumber, Is.EqualTo(3660),
                "3.66.0 -> 3660 (IMGT-1 README Versioning; PYARD-1 log `Version: 3660`)");
            Assert.That(ReleaseOf("IPD-IMGT/HLA 3.44.0", "2021-04-20").ReleaseNumber, Is.EqualTo(3440),
                "3.44.0 -> 3440 (IMGT-1 README: 3.44.0 = 3440)");
            Assert.That(ReleaseOf("IPD-IMGT/HLA 3.66.0", "2026-10-14").Date, Is.EqualTo(new DateOnly(2026, 10, 14)),
                "release date of 3.66.0 is 2026-10-14 (Evidence release_version.txt)");
        });
    }

    // S2 - an additional `# disclaimer:` header line (files under development, wmda README) is tolerated and kept in Header.
    [Test]
    public void ParseAlleleList_ExtraHeaderLine_ParsedIdenticallyAndKept()
    {
        string withDisclaimer = Text(AlleleListFile).Replace("AlleleID,Allele\n", "# disclaimer: synthetic under-development note\nAlleleID,Allele\n");
        using var reader = new StringReader(withDisclaimer);

        IReadOnlyList<HlaAlleleListEntry> entries = HlaAlleleDatabase.ParseAlleleList(reader, out HlaReleaseInfo? release);

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(14), "a 7th `#` line does not change the 14 data rows (IMGT-11, CORNER-12)");
            Assert.That(release, Is.Not.Null, "header present");
            Assert.That(release!.Version, Is.EqualTo("IPD-IMGT/HLA 3.99.0"), "known keys still read (CORNER-12)");
            Assert.That(release.Header.Keys.Any(k => string.Equals(k, "disclaimer", StringComparison.OrdinalIgnoreCase)), Is.True,
                "the unknown header key is kept in Header (S2)");
        });
    }

    #endregion

    #region ParseAlleleList(TextReader, out HlaReleaseInfo?)

    // M3 - Allelelist.txt: six `#` lines are read into `release`, data starts after the `AlleleID,Allele` row, 14 entries.
    [Test]
    public void ParseAlleleList_Fixture_HeaderAndCount()
    {
        using StreamReader reader = Open(AlleleListFile);

        IReadOnlyList<HlaAlleleListEntry> entries = HlaAlleleDatabase.ParseAlleleList(reader, out HlaReleaseInfo? release);

        Assert.Multiple(() =>
        {
            Assert.That(release, Is.Not.Null, "Allelelist.txt carries the six `#` lines (IMGT-2)");
            Assert.That(release!.Version, Is.EqualTo("IPD-IMGT/HLA 3.99.0"), "version line of the fixture (IMGT-2)");
            Assert.That(release.Header, Has.Count.EqualTo(6), "exactly six header lines (IMGT-2)");
            Assert.That(entries, Has.Count.EqualTo(14), "14 data rows after the `AlleleID,Allele` row (Appendix A, IMGT-4)");
            Assert.That(entries.Select(e => e.AlleleId), Does.Not.Contain("AlleleID"), "the column-title row is not an entry (IMGT-4)");
        });
    }

    // M4 - first rows and suffix counts; INV-2 names round-trip.
    [Test]
    public void ParseAlleleList_Fixture_RowsAndSuffixCounts()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = FixtureAlleleList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].AlleleId, Is.EqualTo("HLA99001"), "row 1 id (Appendix A)");
            Assert.That(entries[0].Name, Is.EqualTo("A*90:01:01:01"), "row 1 name (Appendix A)");
            Assert.That(entries[0].Allele.Gene, Is.EqualTo("A"), "gene of row 1");
            Assert.That(entries[0].Allele.Fields, Is.EqualTo(new[] { "90", "01", "01", "01" }), "four fields of row 1 (WHO-1)");
            Assert.That(entries[0].Allele.Suffix, Is.EqualTo(HlaSuffix.None), "row 1 has no suffix");
            Assert.That(entries[1].AlleleId, Is.EqualTo("HLA99002"), "row 2 id");
            Assert.That(entries[1].Name, Is.EqualTo("A*90:01:01:02N"), "row 2 name");
            Assert.That(entries[1].Allele.Suffix, Is.EqualTo(HlaSuffix.Null), "N = null allele (WHO-4)");
            Assert.That(entries.Count(e => e.Allele.Suffix == HlaSuffix.Null), Is.EqualTo(1), "one N row (HLA99002)");
            Assert.That(entries.Count(e => e.Allele.Suffix == HlaSuffix.Low), Is.EqualTo(1), "one L row (HLA99005)");
            Assert.That(entries.Count(e => e.Allele.Suffix == HlaSuffix.Questionable), Is.EqualTo(1), "one Q row (HLA99008)");
            Assert.That(entries.Count(e => e.Allele.Suffix == HlaSuffix.None), Is.EqualTo(11), "the other 11 rows have no suffix (Appendix A)");
        });
    }

    // INV-2 - the parsed allele reproduces the Allelelist text: Gene*Fields joined by ':' + suffix letter.
    [Test]
    public void ParseAlleleList_Fixture_NamesRoundTrip()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = FixtureAlleleList();

        Assert.Multiple(() =>
        {
            foreach (HlaAlleleListEntry e in entries)
            {
                string rebuilt = e.Allele.Gene + "*" + string.Join(":", e.Allele.Fields) + SuffixLetter(e.Allele.Suffix);
                Assert.That(rebuilt, Is.EqualTo(e.Name), $"INV-2: {e.AlleleId} name must round-trip through Gene/Fields/Suffix (IMGT-4)");
            }
        });
    }

    // M5 - real suffix letters: N (A*01:01:01:02N), L (A*24:02:01:02L), Q (A*01:248Q), L on three fields (A*01:01:38L).
    [Test]
    public void ParseAlleleList_RealSuffixNames_NullLowQuestionable()
    {
        const string csv = "AlleleID,Allele\nHLA90001,A*01:01:01:02N\nHLA90002,A*24:02:01:02L\nHLA90003,A*01:248Q\nHLA90004,A*01:01:38L\n";

        IReadOnlyList<HlaAlleleListEntry> entries = ParseList(csv);

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Allele.Suffix, Is.EqualTo(HlaSuffix.Null), "A*01:01:01:02N -> N (IMGT-7 member, WHO-4)");
            Assert.That(entries[0].Allele.Fields, Is.EqualTo(new[] { "01", "01", "01", "02" }), "fields of A*01:01:01:02N");
            Assert.That(entries[1].Allele.Suffix, Is.EqualTo(HlaSuffix.Low), "A*24:02:01:02L -> L (WHO-4)");
            Assert.That(entries[2].Allele.Suffix, Is.EqualTo(HlaSuffix.Questionable), "A*01:248Q -> Q (IMGT-7 member 01:248Q)");
            Assert.That(entries[3].Allele.Suffix, Is.EqualTo(HlaSuffix.Low), "A*01:01:38L -> L (IMGT-7 member 01:01:38L)");
        });
    }

    // M6 - S, C and A suffixes; the letters X and G (G/P are group codes) are not allele suffixes.
    [Test]
    public void ParseAlleleList_SecretedCytoplasmAberrant_AreRecognised()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = ParseList("AlleleID,Allele\nHLA90010,A*90:10S\nHLA90011,A*90:11C\nHLA90012,A*90:12A\n");

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Allele.Suffix, Is.EqualTo(HlaSuffix.Secreted), "S = secreted (WHO-4)");
            Assert.That(entries[1].Allele.Suffix, Is.EqualTo(HlaSuffix.Cytoplasm), "C = cytoplasm (ONCO-HLA-001 Evidence)");
            Assert.That(entries[2].Allele.Suffix, Is.EqualTo(HlaSuffix.Aberrant), "A = aberrant (ONCO-HLA-001 Evidence)");
        });
    }

    [TestCase("A*90:03X", TestName = "ParseAlleleList_InvalidSuffixX_Throws")]
    [TestCase("A*90:03G", TestName = "ParseAlleleList_GroupCodeG_IsNotAnAlleleName_Throws")]
    [TestCase("A*90:03P", TestName = "ParseAlleleList_GroupCodeP_IsNotAnAlleleName_Throws")]
    public void ParseAlleleList_InvalidSuffix_Throws(string name)
    {
        // M6 - X is not a defined suffix; G and P are group codes (WHO-4, ONCO-HLA-001 parser contract).
        Assert.Throws<FormatException>(() => ParseList($"AlleleID,Allele\nHLA90013,{name}\n"),
            $"'{name}' is not a WHO allele name (WHO-4: only N, L, S, C, A, Q)");
    }

    // M7 - names in list form and unusual shapes (no `HLA-`): one-field MICA/HFE, long fields, a null allele with long fields.
    [Test]
    public void ParseAlleleList_UnusualShapes_AllAccepted()
    {
        const string csv =
            "AlleleID,Allele\nHLA90021,HFE*002\nHLA90022,MICA*008\nHLA90023,A*01:1040\nHLA90024,C*02:254N\nHLA90025,A*02:1040:01\nHLA90026,DRB1*15:01:01:01\n";

        IReadOnlyList<HlaAlleleListEntry> entries = ParseList(csv);

        Assert.Multiple(() =>
        {
            Assert.That(entries.Select(e => e.Name), Is.EqualTo(new[] { "HFE*002", "MICA*008", "A*01:1040", "C*02:254N", "A*02:1040:01", "DRB1*15:01:01:01" }),
                "names are kept as listed, without `HLA-` (IMGT-4, CORNER-1)");
            Assert.That(entries.Select(e => e.Allele.Fields.Count), Is.EqualTo(new[] { 1, 1, 2, 2, 3, 4 }),
                "field counts 1,1,2,2,3,4 (CORNER-7: one-field MICA/HFE names)");
            Assert.That(entries[0].Allele.Fields, Is.EqualTo(new[] { "002" }), "HFE*002 -> field `002` (CORNER-7)");
            Assert.That(entries[2].Allele.Fields, Is.EqualTo(new[] { "01", "1040" }), "A*01:1040 -> long second field (CORNER-8)");
            Assert.That(entries[3].Allele.Suffix, Is.EqualTo(HlaSuffix.Null), "C*02:254N -> null allele (IMGT-7 retained-name example)");
            Assert.That(entries[3].Allele.Fields, Is.EqualTo(new[] { "02", "254" }), "C*02:254N fields (CORNER-8)");
        });
    }

    // S3 - a pre-3.32.0 style list without `#` lines is parsed and `release` is null.
    [Test]
    public void ParseAlleleList_WithoutHeader_ReleaseIsNull()
    {
        using var reader = new StringReader("AlleleID,Allele\nHLA99001,A*90:01:01:01\nHLA99006,A*90:03\n");

        IReadOnlyList<HlaAlleleListEntry> entries = HlaAlleleDatabase.ParseAlleleList(reader, out HlaReleaseInfo? release);

        Assert.Multiple(() =>
        {
            Assert.That(release, Is.Null, "no `#` lines -> no release info (CORNER-12, IMGT-2: older files have no header)");
            Assert.That(entries, Has.Count.EqualTo(2), "the rows are still read");
        });
    }

    // S13 - non-HLA genes of the database (TAP1, MICB): accepted, and no `HLA-` in Name.
    [Test]
    public void ParseAlleleList_NonHlaGenes_AcceptedWithoutPrefix()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = ParseList("AlleleID,Allele\nHLA90031,TAP1*01:01:01\nHLA90032,MICB*004:01\n");

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Name, Is.EqualTo("TAP1*01:01:01"), "TAP1 has no `HLA-` prefix (IMGT-4, CORNER-1)");
            Assert.That(entries[0].Allele.Gene, Is.EqualTo("TAP1"), "gene TAP1");
            Assert.That(entries[1].Name, Is.EqualTo("MICB*004:01"), "MICB has no `HLA-` prefix (CORNER-1)");
            Assert.That(entries[1].Allele.Fields, Is.EqualTo(new[] { "004", "01" }), "MICB first field has three digits (CORNER-7)");
        });
    }

    // Delegate smoke (ONCO-HLA-001 parser reused, ASSUMPTION A4): list-form names with long fields parse through OncologyAnalyzer.
    [Test]
    public void OncologyAnalyzer_ParseHlaAllele_ListFormLongFields_Parses()
    {
        OncologyAnalyzer.HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("A*01:1040");

        Assert.Multiple(() =>
        {
            Assert.That(allele.Gene, Is.EqualTo("A"), "list-form name parses without `HLA-` (IMGT-4, A4)");
            Assert.That(allele.Fields, Is.EqualTo(new[] { "01", "1040" }), "four-digit second field (CORNER-8)");
            Assert.That(allele.Name, Is.EqualTo("HLA-A*01:1040"), "HlaAllele.Name is always prefixed for HLA genes (ONCO-HLA-001)");
        });
    }

    #endregion

    #region ParseNomenclature(TextReader, out HlaReleaseInfo?)

    // M25 - hla_nom.txt allele rows: locus `A*`, deleted/renamed row with its six fields.
    [Test]
    public void ParseNomenclature_Fixture_AlleleRows()
    {
        using StreamReader reader = Open(NomenclatureFile);

        IReadOnlyList<HlaNomenclatureLine> lines = HlaAlleleDatabase.ParseNomenclature(reader, out HlaReleaseInfo? release);

        Assert.Multiple(() =>
        {
            Assert.That(release, Is.Not.Null, "hla_nom.txt has the six `#` lines (IMGT-2)");
            Assert.That(lines, Has.Count.EqualTo(5), "5 data lines (Appendix A fixture)");
            Assert.That(lines[2].Locus, Is.EqualTo("A*"), "allele rows carry the locus with `*` (IMGT-6)");
            Assert.That(lines[2].Name, Is.EqualTo("90:01:01:02N"), "line 3 name");
            Assert.That(lines[2].DateAssigned, Is.EqualTo(new DateOnly(2005, 4, 29)), "assigned 20050429 (yyyyMMdd, IMGT-6)");
            Assert.That(lines[2].DateDeleted, Is.Null, "not deleted");
            Assert.That(lines[2].IsAlleleRow, Is.True, "locus `A*` is an allele row (IMGT-6)");
            Assert.That(lines[3].Name, Is.EqualTo("9005N"), "line 4 legacy name (IMGT-6 real line A*;0105N;19990216;20010717;01:04:01:01N;Sequence identical)");
            Assert.That(lines[3].DateAssigned, Is.EqualTo(new DateOnly(1999, 2, 16)), "assigned 19990216");
            Assert.That(lines[3].DateDeleted, Is.EqualTo(new DateOnly(2001, 7, 17)), "deleted 20010717");
            Assert.That(lines[3].IdenticalOrRenamedTo, Is.EqualTo("90:01:01:02N"), "identical-to field");
            Assert.That(lines[3].Reason, Is.EqualTo("Sequence identical"), "reason field");
        });
    }

    // M26 - antigen rows (bare locus): not allele rows; deleted/renamed antigen row.
    [Test]
    public void ParseNomenclature_Fixture_AntigenRows()
    {
        using StreamReader reader = Open(NomenclatureFile);

        IReadOnlyList<HlaNomenclatureLine> lines = HlaAlleleDatabase.ParseNomenclature(reader, out _);

        Assert.Multiple(() =>
        {
            Assert.That(lines[0].IsAlleleRow, Is.False, "bare locus `A` is an antigen row (IMGT-6 real line A;1;19680101;;;)");
            Assert.That(lines[0].DateDeleted, Is.Null, "line 1 has no deletion date");
            Assert.That(lines[0].IdenticalOrRenamedTo, Is.Null, "empty field -> null");
            Assert.That(lines[4].IsAlleleRow, Is.False, "bare locus `Cw` (IMGT-6 real line Cw;11;...)");
            Assert.That(lines[4].DateDeleted, Is.EqualTo(new DateOnly(1991, 11, 14)), "deleted 19911114");
            Assert.That(lines[4].IdenticalOrRenamedTo, Is.EqualTo("1"), "renamed-to `1`");
            Assert.That(lines[4].Reason, Is.EqualTo("Sequence error"), "reason");
        });
    }

    // C3 - a deleted legacy six-digit name is kept verbatim.
    [Test]
    public void ParseNomenclature_LegacySixDigitName_KeptVerbatim()
    {
        using var reader = new StringReader("A*;020116;19871121;19911114;02:01:16;Sequence error\n");

        IReadOnlyList<HlaNomenclatureLine> lines = HlaAlleleDatabase.ParseNomenclature(reader, out _);

        Assert.That(lines[0].Name, Is.EqualTo("020116"), "legacy names are not converted (Evidence C3, IMGT-6)");
    }

    // M27 - exactly six `;` fields and a yyyyMMdd date: 5 fields, 7 fields and a dashed date throw with the line number (header = 6 lines).
    [TestCase("A*;90:01:01:01;19890801;;", TestName = "ParseNomenclature_FiveFields_Throws")]
    [TestCase("A*;90:01:01:01;19890801;;;;", TestName = "ParseNomenclature_SevenFields_Throws")]
    [TestCase("A*;90:01:01:01;2005-04-29;;;", TestName = "ParseNomenclature_DashedDate_Throws")]
    public void ParseNomenclature_Malformed_ThrowsWithLineNumber(string bad)
    {
        string text = Header6(NomenclatureFile) + bad + "\n";

        var ex = Assert.Throws<FormatException>(() =>
        {
            using var reader = new StringReader(text);
            HlaAlleleDatabase.ParseNomenclature(reader, out _);
        }, "IMGT-6: a hla_nom.txt line has exactly six `;` fields and an 8-digit date");

        AssertNamesLine(ex!, 7, bad);
    }

    #endregion

    #region ParseChecksumFile / VerifyChecksum

    // M52 - md5checksum.txt of the fixture: 10 entries with the Appendix A digests.
    [Test]
    public void ParseChecksumFile_Fixture_TenEntries()
    {
        using StreamReader reader = Open(ChecksumFile);

        IReadOnlyDictionary<string, string> checksums = HlaAlleleDatabase.ParseChecksumFile(reader);

        Assert.Multiple(() =>
        {
            Assert.That(checksums, Has.Count.EqualTo(10), "ten `MD5 (name) = hash` lines (Appendix A)");
            Assert.That(checksums["release_version.txt"], Is.EqualTo("9236ff64fe2ff90fbe6aab4e82f28a4d"), "Appendix A md5 of release_version.txt");
            Assert.That(checksums["hla_prot_pseudo.fasta"], Is.EqualTo("e44835c33c93e531bb68968640fb603e"), "Appendix A md5 of hla_prot_pseudo.fasta");
            Assert.That(checksums["Allelelist.txt"], Is.EqualTo("aaf7d0eb163dad36dafc40ad0234ec6b"), "Appendix A md5 of Allelelist.txt");
        });
    }

    // M53 - every embedded fixture verifies; one flipped byte does not; an unlisted name does not.
    [Test]
    public void VerifyChecksum_FixtureStreams_TrueFlippedByteFalseUnlistedFalse()
    {
        IReadOnlyDictionary<string, string> checksums;
        using (StreamReader reader = Open(ChecksumFile))
            checksums = HlaAlleleDatabase.ParseChecksumFile(reader);

        Assert.Multiple(() =>
        {
            foreach (string name in ChecksummedFiles)
            {
                using Stream stream = OracleData.Open(name);
                Assert.That(HlaAlleleDatabase.VerifyChecksum(name, stream, checksums), Is.True,
                    $"{name} must match its md5checksum.txt line (Evidence M14 / Appendix A)");

                using var copy = new MemoryStream();
                using (Stream again = OracleData.Open(name))
                    again.CopyTo(copy);
                byte[] bytes = copy.ToArray();
                bytes[0] ^= 0x01;
                using var flipped = new MemoryStream(bytes);
                Assert.That(HlaAlleleDatabase.VerifyChecksum(name, flipped, checksums), Is.False,
                    $"{name} with one flipped bit must not verify");
            }

            using var unlisted = new MemoryStream(new byte[] { 1, 2, 3 });
            Assert.That(HlaAlleleDatabase.VerifyChecksum("README.SYNTHETIC.txt", unlisted, checksums), Is.False,
                "a name absent from md5checksum.txt does not verify");
        });
    }

    // M54 - the real line `MD5 (Allelelist.txt) = a12bfb4e...`; a 31-hex or non-hex digest is malformed.
    [Test]
    public void ParseChecksumFile_RealLine_NameAndLowerCaseHash()
    {
        using var reader = new StringReader("MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c178\n");

        IReadOnlyDictionary<string, string> checksums = HlaAlleleDatabase.ParseChecksumFile(reader);

        Assert.Multiple(() =>
        {
            Assert.That(checksums, Has.Count.EqualTo(1), "one line, one entry");
            Assert.That(checksums["Allelelist.txt"], Is.EqualTo("a12bfb4eba8525ce89884c5bb944c178"),
                "Evidence M14: md5 of IPD-IMGT/HLA 3.66.0 Allelelist.txt");
        });
    }

    [TestCase("MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c17", TestName = "ParseChecksumFile_31HexDigits_Throws")]
    [TestCase("MD5 (Allelelist.txt) = g12bfb4eba8525ce89884c5bb944c178", TestName = "ParseChecksumFile_NonHexDigit_Throws")]
    public void ParseChecksumFile_MalformedDigest_Throws(string line)
    {
        // M54 - an md5 digest is 32 hexadecimal characters (RFC 1321 / md5sum format, IMGT-1).
        Assert.Throws<FormatException>(() =>
        {
            using var reader = new StringReader(line + "\n");
            HlaAlleleDatabase.ParseChecksumFile(reader);
        }, "a digest that is not 32 hex characters is rejected");
    }

    // C6 - property: the md5 of any seeded random byte array verifies against its own digest line; one flipped bit does not.
    [Test]
    public void VerifyChecksum_RandomBytes_VerifiesAgainstOwnDigest()
    {
        var rng = new Random(20261223);
        Assert.Multiple(() =>
        {
            for (int round = 0; round < 20; round++)
            {
                byte[] bytes = new byte[1 + rng.Next(5000)];
                rng.NextBytes(bytes);
                string digest = Md5Hex(bytes);
                using var reader = new StringReader($"MD5 (random.bin) = {digest}\n");
                IReadOnlyDictionary<string, string> checksums = HlaAlleleDatabase.ParseChecksumFile(reader);

                using var same = new MemoryStream(bytes);
                Assert.That(HlaAlleleDatabase.VerifyChecksum("random.bin", same, checksums), Is.True,
                    $"round {round}: md5 of the bytes equals its own digest (design, RFC 1321)");

                byte[] changed = (byte[])bytes.Clone();
                changed[rng.Next(changed.Length)] ^= 0x10;
                using var other = new MemoryStream(changed);
                Assert.That(HlaAlleleDatabase.VerifyChecksum("random.bin", other, checksums), Is.False,
                    $"round {round}: one changed bit changes the md5");
            }
        });
    }

    // S4790 (weak hash): MD5 is the digest the IPD-IMGT/HLA md5checksum.txt file lists, not a security choice.
#pragma warning disable S4790
    private static string Md5Hex(byte[] bytes) => Convert.ToHexString(MD5.HashData(bytes)).ToLowerInvariant();
#pragma warning restore S4790

    #endregion
}
