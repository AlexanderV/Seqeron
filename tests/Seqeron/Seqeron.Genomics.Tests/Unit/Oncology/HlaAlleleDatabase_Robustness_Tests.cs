// HLA-DB-001 — input conventions of every reader: LF/CRLF, null readers, reader-only architecture
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (S1, S14; §2 "Input conventions"; INV-12, INV-13; ASSUMPTIONS A6, A7)
// Source: IPD-IMGT/HLA release files are LF text (IMGT-3; ASSUMPTION A7: a caller may have re-saved them with CRLF);
//         IPD-IMGT/HLA licence CC BY-ND — no download, no bundled data, caller-supplied readers only (CORNER-14, INV-13).
// Fixtures: SYNTHETIC files under TestData/Hla/ (the CRLF variant is produced here by `Replace("\n", "\r\n")`).
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.RegularExpressions;
using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Robustness_Tests
{
    #region Projections of every parser result to a comparable string

    private static string ProjectRelease(string text)
    {
        using var reader = new StringReader(text);
        HlaReleaseInfo info = HlaAlleleDatabase.ParseReleaseHeader(reader);
        return $"{info.Version}|{info.ReleaseNumber}|{info.Date}|{string.Join(",", info.Header.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Key + "=" + kv.Value))}";
    }

    private static string ProjectAlleleList(string text)
    {
        using var reader = new StringReader(text);
        IReadOnlyList<HlaAlleleListEntry> entries = HlaAlleleDatabase.ParseAlleleList(reader, out HlaReleaseInfo? release);
        return $"{release?.Version}|" + string.Join(";", entries.Select(e => $"{e.AlleleId},{e.Name},{e.Allele.Gene},{string.Join(":", e.Allele.Fields)},{e.Allele.Suffix}"));
    }

    private static string ProjectGroups(string text)
    {
        using var reader = new StringReader(text);
        IReadOnlyList<HlaGroupLine> lines = HlaAlleleDatabase.ParseGroupFile(reader, out HlaReleaseInfo? release);
        return $"{release?.Version}|" + string.Join(";", lines.Select(l => $"{l.Gene}|{string.Join("/", l.Members)}|{l.GroupCode}"));
    }

    private static string ProjectNomenclature(string text)
    {
        using var reader = new StringReader(text);
        IReadOnlyList<HlaNomenclatureLine> lines = HlaAlleleDatabase.ParseNomenclature(reader, out HlaReleaseInfo? release);
        return $"{release?.Version}|" + string.Join(";", lines.Select(l => $"{l.Locus}|{l.Name}|{l.DateAssigned}|{l.DateDeleted}|{l.IdenticalOrRenamedTo}|{l.Reason}|{l.IsAlleleRow}"));
    }

    private static string ProjectFasta(string text)
    {
        using var reader = new StringReader(text);
        return string.Join(";", HlaAlleleDatabase.ParseFasta(reader).Select(r => $"{r.AlleleId}|{r.Name}|{r.DeclaredLength}|{r.Sequence}"));
    }

    private static string ProjectDat(string text)
    {
        using var reader = new StringReader(text);
        return string.Join(
            ";",
            HlaAlleleDatabase.ParseDat(reader).Select(e =>
                $"{e.AlleleId}|{e.SequenceVersion}|{e.DeclaredLength}|{e.Description}|{e.AlleleQualifier}|{e.IsStub}|{e.Translation}|{e.Sequence}|" +
                (e.Cds is null ? "nocds" : $"{string.Join(",", e.Cds.Segments.Select(s => $"{s.Start}..{s.End}"))}/{e.Cds.CodonStart}/{e.Cds.IsPartial5}/{e.Cds.IsPartial3}/{e.Cds.IsPseudo}") +
                $"|{(e.Cds is null ? "-" : HlaAlleleDatabase.GetCdsSequence(e))}|{(e.Translation is null ? "-" : HlaAlleleDatabase.TranslateCds(e))}|" +
                string.Join(",", e.Features.Select(f => $"{f.Key}:{f.Start}..{f.End}:{string.Join("+", f.Qualifiers.Select(q => q.Key + "=" + q.Value))}"))));
    }

    private static string ProjectChecksums(string text)
    {
        using var reader = new StringReader(text);
        return string.Join(";", HlaAlleleDatabase.ParseChecksumFile(reader).OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Key + "=" + kv.Value));
    }

    #endregion

    #region S1 — CRLF tolerance (INV-12)

    // S1 - each fixture text with CRLF line ends gives the same parse as the LF text (records, counts, translations; FT text is not shifted by `\r`).
    [TestCase(ReleaseVersionFile, TestName = "CrlfEqualsLf_ReleaseHeader")]
    [TestCase(AlleleListFile, TestName = "CrlfEqualsLf_AlleleList")]
    [TestCase(GroupGFile, TestName = "CrlfEqualsLf_GroupG")]
    [TestCase(GroupPFile, TestName = "CrlfEqualsLf_GroupP")]
    [TestCase(NomenclatureFile, TestName = "CrlfEqualsLf_Nomenclature")]
    [TestCase(ProteinFastaFile, TestName = "CrlfEqualsLf_ProteinFasta")]
    [TestCase(NucleotideFastaFile, TestName = "CrlfEqualsLf_NucleotideFasta")]
    [TestCase(GenomicFastaFile, TestName = "CrlfEqualsLf_GenomicFasta")]
    [TestCase(DatFile, TestName = "CrlfEqualsLf_Dat")]
    [TestCase(ChecksumFile, TestName = "CrlfEqualsLf_Checksums")]
    public void Parse_CrlfEqualsLf(string fileName)
    {
        string lf = Text(fileName);
        string crlf = ToCrlf(lf);
        Assert.That(crlf, Does.Contain("\r\n"), "precondition: the CRLF variant has CRLF line ends");

        Func<string, string> project = fileName switch
        {
            ReleaseVersionFile => ProjectRelease,
            AlleleListFile => ProjectAlleleList,
            GroupGFile or GroupPFile => ProjectGroups,
            NomenclatureFile => ProjectNomenclature,
            ProteinFastaFile or NucleotideFastaFile or GenomicFastaFile => ProjectFasta,
            DatFile => ProjectDat,
            _ => ProjectChecksums,
        };

        Assert.That(project(crlf), Is.EqualTo(project(lf)),
            $"{fileName}: CRLF input is tolerated and parses identically to LF (INV-12, ASSUMPTION A7; IMGT-3 specifies LF only)");
    }

    // S1 - the LF projection is not empty (guards the comparison above against a vacuous equality of two empty parses).
    [Test]
    public void Parse_Projections_AreNotVacuous()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProjectAlleleList(Text(AlleleListFile)), Does.Contain("HLA99014,HFE*902"), "the list projection holds the last row");
            Assert.That(ProjectDat(Text(DatFile)), Does.Contain("HLA99001|2|685|HLA-A*90:01:01:01, Human MHC Class I sequence"), "the dat projection holds entry 1");
            Assert.That(ProjectGroups(Text(GroupGFile)), Does.Contain("90:01:01G"), "the group projection holds the first code");
        });
    }

    #endregion

    #region Null readers

    // Input conventions: a null reader is an ArgumentNullException for every parser (a lazy parser may raise it when enumerated).
    [Test]
    public void Parsers_NullReader_ThrowArgumentNullException()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseReleaseHeader((TextReader)null!), "ParseReleaseHeader");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseAlleleList(null!, out _), "ParseAlleleList");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseGroupFile(null!, out _), "ParseGroupFile");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseNomenclature(null!, out _), "ParseNomenclature");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseFasta(null!).ToList(), "ParseFasta");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseDat(null!).ToList(), "ParseDat");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ParseChecksumFile(null!), "ParseChecksumFile");
        });
    }

    #endregion

    #region S14 — reader-only architecture (INV-13)

    private static string? FindSourceFile()
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir != null; dir = dir.Parent)
        {
            string candidate = Path.Combine(dir.FullName, "src", "Seqeron", "Algorithms", "Seqeron.Genomics.Oncology", "HlaAlleleDatabase.cs");
            if (File.Exists(candidate)) return candidate;
        }

        return null;
    }

    // S14 - a static scan of HlaAlleleDatabase.cs: no network, no clock, no environment, no directory walking, no file writing.
    // (A path overload of ParseReleaseHeader may open a file for reading: the TestSpec lists it, so File reads are not forbidden here.)
    [Test]
    public void HlaAlleleDatabaseSource_UsesNoNetworkClockEnvironmentOrFileWrites()
    {
        string? path = FindSourceFile();
        Assert.That(path, Is.Not.Null, "src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.cs must exist (TestSpec §2)");
        string source = File.ReadAllText(path!);
        string[] forbidden =
        [
            @"\bHttpClient\b", @"\bWebClient\b", @"\bHttpWebRequest\b", @"\bWebRequest\b", @"\bSocket\b", @"\bTcpClient\b",
            @"\bDateTime(Offset)?\.(Now|UtcNow|Today)\b", @"\bEnvironment\.GetEnvironmentVariable\b", @"\bEnvironment\.CurrentDirectory\b",
            @"\bDirectory\.", @"\bDirectoryInfo\b", @"\bFile\.(Write|Append|Delete|Create|Move|Copy|Replace)", @"\bFileMode\.(Create|Append|Truncate|CreateNew|OpenOrCreate)\b",
        ];

        Assert.Multiple(() =>
        {
            foreach (string pattern in forbidden)
                Assert.That(Regex.IsMatch(source, pattern), Is.False,
                    $"INV-13 / CORNER-14: the reader must not use `{pattern}` (caller-supplied readers only, no download, no clock)");
        });
    }

    #endregion
}
