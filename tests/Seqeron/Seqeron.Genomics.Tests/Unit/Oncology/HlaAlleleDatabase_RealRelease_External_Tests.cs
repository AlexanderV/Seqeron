// HLA-DB-001 — external data: the real IPD-IMGT/HLA 3.66.0 release files (X1-X8)
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md ("Dataset: IMGT/HLA 3.66.0 release (not committed)", key points IMGT-4, IMGT-7, IMGT-8,
//           IMGT-9, PYARD-2, PYARD-3, PSEUDO, MHCF-2; Evidence M2, M5, M6, M7, M14, S8)
// TestSpec: tests/TestSpecs/HLA-DB-001.md §4.4 (X1-X8)
// Source: IPD-IMGT/HLA release 3.66.0 (2026-10-14) https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ ; https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/ ;
//         py-ard 2.4.6 https://pypi.org/project/py-ard/ ; MHCflurry 2.5.45 allele_sequences.csv (Apache-2.0) https://github.com/openvax/mhcflurry
// Oracle: tools/review/oracles/B29/hla_db_oracle.py (py-ard 2.4.6 + own parsers + Biopython 1.89) — its jsonl.gz output is NOT committed
//         (derived from CC BY-ND data, lead's licence call); the expected values below are single facts quoted from the Evidence.
// Research-grade, alpha, not for clinical or diagnostic use.
//
// HAND-OFF (TestSpec §4.4): these tests need the real release files, which are never committed (CC BY-ND, CORNER-14). Download and, where
// the release ships a zip, extract the files (Allelelist.txt, hla_nom_g.txt, hla_nom_p.txt, hla_prot.fasta, hla.dat, md5checksum.txt),
// keep them anywhere below one directory (files are located by name, recursively), then
//     export SEQERON_IMGTHLA_DIR=<release directory>
//     export SEQERON_IMGTHLA_ORACLE=<hla_db_oracle.jsonl.gz>            (X5 only: produced by the oracle script above)
//     export SEQERON_MHCFLURRY_PAN_DIR=<...>/models.combined            (X7b only: its allele_sequences.csv, release 20200610)
//     dotnet test --filter "Category=RequiresExternalData&FullyQualifiedName~HlaAlleleDatabase"
// Without the variables every test here is reported INCONCLUSIVE through Assume.That (never Assert.Ignore, never a silent pass).

using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;
using HlaSuffix = Seqeron.Genomics.Oncology.OncologyAnalyzer.HlaExpressionSuffix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("RequiresExternalData")]
public class HlaAlleleDatabase_RealRelease_External_Tests
{
    private const string DirVariable = "SEQERON_IMGTHLA_DIR";
    private const string OracleVariable = "SEQERON_IMGTHLA_ORACLE";
    private const string PanDirVariable = "SEQERON_MHCFLURRY_PAN_DIR";

    private const string Reason =
        "external data: set SEQERON_IMGTHLA_DIR to a directory holding the IPD-IMGT/HLA 3.66.0 release files " +
        "(see the HAND-OFF block at the top of this file; the files are CC BY-ND and never committed)";

    private static string RequireFile(string name)
    {
        string? directory = Environment.GetEnvironmentVariable(DirVariable);
        Assume.That(string.IsNullOrEmpty(directory), Is.False, Reason);
        Assume.That(Directory.Exists(directory!), Is.True, Reason);
        string? path = Directory.EnumerateFiles(directory!, name, SearchOption.AllDirectories).FirstOrDefault();
        Assume.That(path, Is.Not.Null, $"{Reason}; file {name} not found below {directory}");
        return path!;
    }

    private static IReadOnlyList<HlaAlleleListEntry> ReadList(out HlaReleaseInfo? release)
    {
        using var reader = new StreamReader(RequireFile("Allelelist.txt"));
        return HlaAlleleDatabase.ParseAlleleList(reader, out release);
    }

    private static IReadOnlyList<HlaGroupLine> ReadGroups(string fileName)
    {
        using var reader = new StreamReader(RequireFile(fileName));
        return HlaAlleleDatabase.ParseGroupFile(reader, out _);
    }

    private static List<HlaSequenceRecord> ReadProteins()
    {
        using var reader = new StreamReader(RequireFile("hla_prot.fasta"));
        return HlaAlleleDatabase.ParseFasta(reader).ToList();
    }

    private static HlaAlleleDatabase BuildGroupDatabase() =>
        HlaAlleleDatabase.Build(ReadList(out _), ReadGroups("hla_nom_g.txt"), ReadGroups("hla_nom_p.txt"));

    private static bool HasNullMember(HlaGroupLine line) => line.Members.Any(m => m.EndsWith('N'));

    // X1 - Allelelist.txt 3.66.0: 47 424 names, all parsed, field and suffix distributions, release identity, md5.
    [Test]
    public void X1_AlleleList_Real366_CountsFieldsSuffixesAndMd5()
    {
        string path = RequireFile("Allelelist.txt");
        using var reader = new StreamReader(path);

        IReadOnlyList<HlaAlleleListEntry> entries = HlaAlleleDatabase.ParseAlleleList(reader, out HlaReleaseInfo? release);

        var checksums = new Dictionary<string, string> { ["Allelelist.txt"] = "a12bfb4eba8525ce89884c5bb944c178" };
        bool md5Matches;
        using (FileStream stream = File.OpenRead(path))
            md5Matches = HlaAlleleDatabase.VerifyChecksum("Allelelist.txt", stream, checksums);
        Assert.Multiple(() =>
        {
            Assert.That(release?.Version, Is.EqualTo("IPD-IMGT/HLA 3.66.0"), "release 3.66.0 (Evidence IMGT-1)");
            Assert.That(entries, Has.Count.EqualTo(47424), "47 424 names, none unparsed (IMGT-4; a failure would have thrown FormatException)");
            Assert.That(entries.GroupBy(e => e.Allele.Fields.Count).ToDictionary(g => g.Key, g => g.Count()),
                Is.EqualTo(new Dictionary<int, int> { [1] = 312, [2] = 26354, [3] = 11297, [4] = 9461 }),
                "field counts 1/2/3/4 = 312 / 26 354 / 11 297 / 9 461 (Evidence M2)");
            Assert.That(entries.GroupBy(e => e.Allele.Suffix).ToDictionary(g => g.Key, g => g.Count()),
                Is.EqualTo(new Dictionary<HlaSuffix, int>
                {
                    [HlaSuffix.None] = 44883,
                    [HlaSuffix.Null] = 2072,
                    [HlaSuffix.Questionable] = 460,
                    [HlaSuffix.Low] = 7,
                    [HlaSuffix.Secreted] = 2,
                }),
                "suffix none 44 883, N 2072, Q 460, L 7, S 2 (Evidence M2)");
            Assert.That(md5Matches, Is.True, "md5 a12bfb4eba8525ce89884c5bb944c178 (Evidence M14)");
        });
    }

    // X2 - group files 3.66.0: line counts, coded groups, three-field G / two-field P codes, N members in G only.
    [Test]
    public void X2_GroupFiles_Real366_CodesAndNullMembers()
    {
        IReadOnlyList<HlaGroupLine> g = ReadGroups("hla_nom_g.txt");
        IReadOnlyList<HlaGroupLine> p = ReadGroups("hla_nom_p.txt");
        List<HlaGroupLine> gCoded = g.Where(l => l.GroupCode is not null).ToList();
        List<HlaGroupLine> pCoded = p.Where(l => l.GroupCode is not null).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(g, Has.Count.EqualTo(27830), "hla_nom_g.txt: 27 830 data lines (IMGT-7)");
            Assert.That(gCoded, Has.Count.EqualTo(793), "793 coded G groups (IMGT-7)");
            Assert.That(gCoded.All(l => l.GroupCode!.EndsWith('G') && l.GroupCode.Split(':').Length == 3), Is.True, "all G codes are three-field `...G` (IMGT-7)");
            Assert.That(pCoded, Has.Count.EqualTo(1580), "hla_nom_p.txt: 1580 coded P groups (IMGT-7)");
            Assert.That(pCoded.All(l => l.GroupCode!.EndsWith('P') && l.GroupCode.Split(':').Length == 2), Is.True, "all P codes are two-field `...P` (IMGT-7)");
            Assert.That(gCoded.Count(HasNullMember), Is.EqualTo(162), "162 coded G lines contain an N member (IMGT-7, CORNER-4)");
            Assert.That(p.Count(HasNullMember), Is.EqualTo(0), "0 P lines contain an N member (IMGT-7, CORNER-4)");
        });
    }

    // X3 - real G/P values quoted from the Evidence (M5, M6; py-ard 2.4.6 agrees).
    [TestCase("A*02:01:01:01", "A*02:01:01G", "A*02:01P", TestName = "X3_RealGroups_A0201")]
    [TestCase("B*07:02:01:01", "B*07:02:01G", null, TestName = "X3_RealGroups_B0702_GOnly")]
    [TestCase("DRB1*15:01:01:01", "DRB1*15:01:01G", null, TestName = "X3_RealGroups_DRB1_1501_GOnly")]
    [TestCase("C*07:02:01:03", "C*07:02:01G", null, TestName = "X3_RealGroups_C0702_GOnly")]
    [TestCase("A*01:01:01:02N", "A*01:01:01G", null, TestName = "X3_RealGroups_NullAlleleHasGOnly")]
    [TestCase("A*24:02:01:02L", null, "A*24:02P", TestName = "X3_RealGroups_LowAlleleHasPOnly")]
    public void X3_RealGroupValues(string name, string? expectedG, string? expectedP)
    {
        HlaAlleleDatabase db = BuildGroupDatabase();

        Assert.Multiple(() =>
        {
            if (expectedG is not null)
                Assert.That(db.GetGGroup(name), Is.EqualTo(expectedG), $"{name}: G group (Evidence M5, IMGT-7)");
            if (expectedP is not null)
                Assert.That(db.GetPGroup(name), Is.EqualTo(expectedP), $"{name}: P group (Evidence M6, IMGT-7)");
            if (name == "A*01:01:01:02N")
                Assert.That(db.GetPGroup(name), Is.Null, "the null allele has no P group (IMGT-7, CORNER-4)");
        });
    }

    // X4 - retained group names: the file code, not the one py-ard recomputes from the first member (PYARD-3).
    [TestCase("C*02:254N", "C*02:10:01G", TestName = "X4_RetainedGroup_C02254N")]
    [TestCase("DPA1*02:07:01:01", "DPA1*02:07:01G", TestName = "X4_RetainedGroup_DPA1_020701")]
    public void X4_RetainedGroupNames_AreReadFromTheFile(string name, string expected)
    {
        HlaAlleleDatabase db = BuildGroupDatabase();

        Assert.That(db.GetGGroup(name), Is.EqualTo(expected),
            $"{name}: the group retains its original name (wmda README retention rule); py-ard would rebuild C*02:02:37G / DPA1*02:02:21G (IMGT-7, PYARD-3)");
    }

    // X5 - differential against the oracle rows: own-parse G/P codes equal the lookups; r2/r3 equal the reductions where the name is shortened.
    [Test]
    public void X5_OracleSample_GroupsAndReductionsAgree()
    {
        string? oracle = Environment.GetEnvironmentVariable(OracleVariable);
        Assume.That(string.IsNullOrEmpty(oracle), Is.False, $"{Reason}; also set {OracleVariable} to the oracle jsonl.gz");
        Assume.That(File.Exists(oracle!), Is.True, $"{OracleVariable} does not point to a file");
        HlaAlleleDatabase db = BuildGroupDatabase();
        var rows = new List<JsonElement>();
        using (var gz = new GZipStream(File.OpenRead(oracle!), CompressionMode.Decompress))
        using (var reader = new StreamReader(gz))
        {
            string? line;
            while ((line = reader.ReadLine()) is not null)
            {
                JsonElement row = JsonDocument.Parse(line).RootElement.Clone();
                if (row.GetProperty("kind").GetString() == "reduction") rows.Add(row);
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows.Count, Is.GreaterThanOrEqualTo(400), "the oracle sample holds 400 random + 6 named alleles (Evidence S8)");
            foreach (JsonElement row in rows)
            {
                string allele = row.GetProperty("allele").GetString()!;
                int nFields = row.GetProperty("n_fields").GetInt32();
                string? gOwn = row.GetProperty("G_own").GetString();
                string? pOwn = row.GetProperty("P_own").GetString();
                Assert.That(db.GetGGroup(allele), Is.EqualTo(gOwn), $"{allele}: G group equals the oracle's own parse of hla_nom_g.txt (IMGT-7)");
                Assert.That(db.GetPGroup(allele), Is.EqualTo(pOwn), $"{allele}: P group equals the oracle's own parse of hla_nom_p.txt (IMGT-7)");
                if (nFields > 2)
                    Assert.That(HlaAlleleDatabase.ReduceResolution(allele, 2), Is.EqualTo(row.GetProperty("r2").GetString()), $"{allele}: two-field reduction (WHO-2)");
                if (nFields > 3)
                    Assert.That(HlaAlleleDatabase.ReduceResolution(allele, 3), Is.EqualTo(row.GetProperty("r3").GetString()), $"{allele}: three-field reduction (WHO-3)");
            }
        });
    }

    // X6 - hla.dat 3.66.0 streamed: entries, stubs, id set equals Allelelist, translations = protein records, the real HLA00001 entry.
    [Test]
    public void X6_Dat_Real366_EntriesStubsAndHla00001()
    {
        IReadOnlyList<HlaAlleleListEntry> list = ReadList(out _);
        int proteinRecords = ReadProteins().Count;
        int entries = 0, stubs = 0, translations = 0;
        var liveIds = new HashSet<string>();
        HlaDatEntry? first = null;
        using (var reader = new StreamReader(RequireFile("hla.dat")))
        {
            foreach (HlaDatEntry e in HlaAlleleDatabase.ParseDat(reader))
            {
                entries++;
                if (e.IsStub) stubs++;
                else liveIds.Add(e.AlleleId);
                if (e.Translation is not null) translations++;
                if (e.AlleleId == "HLA00001") first = e;
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(entries, Is.EqualTo(47622), "47 622 entries (IMGT-9)");
            Assert.That(stubs, Is.EqualTo(198), "198 stubs (IMGT-9, CORNER-2)");
            Assert.That(liveIds.Count, Is.EqualTo(47424), "47 424 live entries");
            Assert.That(liveIds.SetEquals(list.Select(e => e.AlleleId)), Is.True, "live AlleleIDs = Allelelist exactly (IMGT-9)");
            Assert.That(translations, Is.EqualTo(47176), "47 176 translations (IMGT-9)");
            Assert.That(proteinRecords, Is.EqualTo(translations), "47 176 translations = hla_prot records (IMGT-8, INV-8)");
            Assert.That(first, Is.Not.Null, "HLA00001 (A*01:01:01:01) present");
            Assert.That(first!.DeclaredLength, Is.EqualTo(3503), "SQ 3503 BP (IMGT-9)");
            Assert.That(first.Sequence, Has.Length.EqualTo(3503), "sequence length");
            Assert.That(first.Sequence.Count(c => c == 'A'), Is.EqualTo(666), "666 A (IMGT-9 SQ line)");
            Assert.That(first.Sequence.Count(c => c == 'C'), Is.EqualTo(1012), "1012 C");
            Assert.That(first.Sequence.Count(c => c == 'G'), Is.EqualTo(1070), "1070 G");
            Assert.That(first.Sequence.Count(c => c == 'T'), Is.EqualTo(755), "755 T");
            Assert.That(first.Cds!.Segments[0].Start, Is.EqualTo(301), "first exon starts at 301 (IMGT-9)");
            Assert.That(first.Cds.Segments[^1].End, Is.EqualTo(3203), "last exon ends at 3203 (IMGT-9)");
            Assert.That(HlaAlleleDatabase.GetCdsSequence(first), Has.Length.EqualTo(1098), "CDS 1098 nt (IMGT-8: 366 codons)");
            Assert.That(first.Translation, Has.Length.EqualTo(365), "protein 365 aa (IMGT-9)");
            Assert.That(first.Translation, Does.StartWith("MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFF"), "protein start (IMGT-9)");
            Assert.That(HlaAlleleDatabase.TranslateCds(first), Is.EqualTo(first.Translation), "standard-code translation = /translation (INV-8, GC-1)");
        });
    }

    private static string TwoFieldName(string name)
    {
        Match m = Regex.Match(name, @"^([A-Za-z0-9]+)\*(\d+(?::\d+){0,3})[NLSCAQ]?$");
        return m.Success ? m.Groups[1].Value + "*" + string.Join(":", m.Groups[2].Value.Split(':').Take(2)) : string.Empty;
    }

    // X7 - pseudosequences of real proteins: the five reference alleles of the Evidence, derived against A*02:01:01:01 (signal peptide 24 aa).
    [TestCase("A*02:01", "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA", TestName = "X7_RealPseudosequence_A0201")]
    [TestCase("A*01:01", "YFAMYQENMAHTDANTLYGIIYDRDYTWVARVYRGYA", TestName = "X7_RealPseudosequence_A0101")]
    [TestCase("B*07:02", "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA", TestName = "X7_RealPseudosequence_B0702")]
    [TestCase("C*07:02", "YDSGYREKYRQADVSNLYGLRSDDSYTLAALAYTWYA", TestName = "X7_RealPseudosequence_C0702")]
    [TestCase("E*01:01", "YHSMYRESADTIFVNTLYGLWHEEFYSSAEQAYTWYA", TestName = "X7_RealPseudosequence_E0101")]
    public void X7_RealPseudosequences(string twoFieldName, string expected)
    {
        List<HlaSequenceRecord> proteins = ReadProteins();
        string reference = proteins.First(r => r.Name == "A*02:01:01:01").Sequence;
        string protein = proteins.First(r => TwoFieldName(r.Name) == twoFieldName).Sequence;

        string result = HlaAlleleDatabase.DerivePseudosequence(protein, reference);

        Assert.That(result, Is.EqualTo(expected),
            $"HLA-{twoFieldName}: 37-residue pseudosequence of the mhcflurry 2020 table, derived by alignment to A*02:01 (Evidence PSEUDO, MHCF-2)");
    }

    // X7b - the 11 594 class I A/B/C/E/F/G alleles of allele_sequences.csv: 11 141 exact, 448 differ only where the 2020 table has X, 5 differ at partial edges.
    [Test]
    public void X7b_MhcflurryTable_ExactAndGapOnlyCounts()
    {
        string? panDirectory = Environment.GetEnvironmentVariable(PanDirVariable);
        Assume.That(string.IsNullOrEmpty(panDirectory), Is.False, $"{Reason}; also set {PanDirVariable} (allele_sequences.csv of the pan release 20200610)");
        string tablePath = Path.Combine(panDirectory!, "allele_sequences.csv");
        Assume.That(File.Exists(tablePath), Is.True, $"{tablePath} not found");
        List<HlaSequenceRecord> proteins = ReadProteins();
        string reference = proteins.First(r => r.Name == "A*02:01:01:01").Sequence;
        var firstByTwoFields = new Dictionary<string, string>();
        foreach (HlaSequenceRecord r in proteins)
        {
            string key = TwoFieldName(r.Name);
            if (key.Length > 0) firstByTwoFields.TryAdd(key, r.Sequence);
        }

        int total = 0, exact = 0, gapOnly = 0, different = 0;
        foreach (string line in File.ReadLines(tablePath))
        {
            if (line.StartsWith('#') || line.StartsWith("allele,", StringComparison.Ordinal)) continue;
            string[] parts = line.Trim().Split(',');
            string allele = parts[0];
            string gene = allele.Length > 4 ? allele.Substring(4).Split('*')[0] : string.Empty;
            if (!allele.StartsWith("HLA-", StringComparison.Ordinal) || gene is not ("A" or "B" or "C" or "E" or "F" or "G")) continue;
            if (!firstByTwoFields.TryGetValue(allele.Substring(4), out string? protein) || protein.Length < 30) continue;
            string table = parts[1];
            string derived = HlaAlleleDatabase.DerivePseudosequence(protein, reference);
            total++;
            if (derived == table) exact++;
            else if (Enumerable.Range(0, table.Length).All(i => table[i] == 'X' || table[i] == derived[i])) gapOnly++;
            else different++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(total, Is.EqualTo(11594), "11 594 class I A/B/C/E/F/G alleles with an IMGT protein (Evidence PSEUDO)");
            // The Evidence counts (11 141 exact / 448 gap-only / 5 different) come from the Biopython 1.89 PairwiseAligner, which returns the
            // first of several equally scoring alignments. For one partial null-allele protein (A*11:137:01N, 117 aa, tail DAX) the optimal
            // alignments tie; Biopython puts the residue at mature position 114 in a gap, this implementation aligns it, and that residue
            // is the one the MHCflurry table itself holds (YYAMYQENVAQTDVDTLYGIIYDRD...). The table is the reference, so that allele is
            // exact here: 11 142 exact and 4 different (the other four of the 5 are unchanged; e.g. C*03:23 differs from the table in both).
            Assert.That(exact, Is.EqualTo(11142), "11 142 exact = the Evidence's 11 141 + A*11:137 (tie broken towards the MHCflurry table; see comment above)");
            Assert.That(gapOnly, Is.EqualTo(448), "448 differ only where the 2020 table has X (Evidence PSEUDO)");
            Assert.That(different, Is.EqualTo(4), "4 differ at partial protein edges = the Evidence's 5 minus A*11:137 (see comment above)");
        });
    }

    // X8 - every downloaded file that the release md5checksum.txt lists verifies (at least Allelelist.txt must be among them).
    [Test]
    public void X8_ReleaseMd5RoundTrip()
    {
        string checksumPath = RequireFile("md5checksum.txt");
        IReadOnlyDictionary<string, string> checksums;
        using (var reader = new StreamReader(checksumPath))
            checksums = HlaAlleleDatabase.ParseChecksumFile(reader);
        string directory = Environment.GetEnvironmentVariable(DirVariable)!;
        var verified = new List<string>();

        Assert.Multiple(() =>
        {
            foreach (string name in checksums.Keys)
            {
                // The release lists md5checksum.txt itself with the digest of an empty file (d41d8cd98f00b204e9800998ecf8427e, observed in
                // 3.66.0): a file cannot contain its own digest, so that line is no check of the downloaded file.
                if (name == "md5checksum.txt") continue;
                string? path = Directory.EnumerateFiles(directory, name, SearchOption.AllDirectories).FirstOrDefault();
                if (path is null) continue;
                using FileStream stream = File.OpenRead(path);
                Assert.That(HlaAlleleDatabase.VerifyChecksum(name, stream, checksums), Is.True, $"{name} verifies against the release md5checksum.txt (IMGT-1)");
                verified.Add(name);
            }

            Assert.That(verified, Does.Contain("Allelelist.txt"), "Allelelist.txt is listed and present (Evidence S7)");
        });
    }
}
