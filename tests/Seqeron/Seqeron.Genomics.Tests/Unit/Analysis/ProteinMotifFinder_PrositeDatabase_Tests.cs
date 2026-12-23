// PROTMOTIF-PROSITE-001 — scan against the entries of a PROSITE data file
// Oracle: ps_scan.pl 1.91 run as a program on TestData/Prosite/prosite_excerpt.dat
//         (tools/review/oracles/B14/prosite_database_ps_scan_oracle.py).
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Tests of <see cref="ReadPrositeEntries"/>, <see cref="SelectPrositePatterns"/> and <see cref="FindPrositeEntryMatches"/>.
/// </summary>
[TestFixture]
public class ProteinMotifFinder_PrositeDatabase_Tests
{
    private static IReadOnlyList<PrositeEntry> Read(string text) => ReadPrositeEntries(new StringReader(text)).ToList();

    private static readonly string ExcerptText = OracleData.ReadAllText("prosite_excerpt.dat");

    private static readonly IReadOnlyList<PrositeEntry> Excerpt = Read(ExcerptText);

    #region Reader

    [Test]
    public void ReadPrositeEntries_Excerpt_ReturnsEntriesInFileOrder()
    {
        Assert.That(Excerpt.Select(e => e with { Matrix = "" }), Is.EqualTo(new PrositeEntry[]
        {
            new("PS00001", "ASN_GLYCOSYLATION", PrositeEntryType.Pattern, "N-glycosylation site.", "N-{P}-[ST]-{P}", "PDOC00001", true, ""),
            new("PS00016", "RGD", PrositeEntryType.Pattern, "Cell attachment sequence.", "R-G-D", "PDOC00016", true, ""),
            new("PS00028", "ZINC_FINGER_C2H2_1", PrositeEntryType.Pattern, "Zinc finger C2H2 type domain signature.",
                "C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H", "PDOC00028", false, ""),
            new("PS00267", "TACHYKININ", PrositeEntryType.Pattern, "Tachykinin family signature.", "F-[IVFY]-G-[LM]-M-[G>]", "PDOC00240", false, ""),
            new("SYN00001", "SYN_PROFILE", PrositeEntryType.Profile, "Synthetic profile entry.", "", "", true, ""),
            new("SYN00002", "SYN_RANGE", PrositeEntryType.Pattern, "Synthetic range on a residue position.", "A-C(1,3)", "", false, "A?EP?"),
            new("SYN00003", "SYN_MULTILINE", PrositeEntryType.Pattern, "Synthetic pattern that continues on a second line.",
                "[DN]-x(2,4)-[QE]-K", "", false, "??E??"),
            new("SYN00004", "SYN_NTERM", PrositeEntryType.Pattern, "Synthetic N-terminal pattern.", "<M-x(0,2)-K", "", true, ""),
        }));
    }

    [Test]
    public void ReadPrositeEntries_ProfileLines_AreKept()
    {
        var entry = Read("ID   T; MATRIX.\nAC   T00001;\nMA   /M: M=1;\nMA      /I: MI=0;\nPP   /COMPETES_HIT_WITH: T00002(4);\nPP   /DEMOTED_BY: T00003;\n//\n").Single();

        Assert.Multiple(() =>
        {
            Assert.That(entry.Matrix, Is.EqualTo("/M: M=1;\n/I: MI=0;\n"));
            Assert.That(entry.PostProcessing, Is.EqualTo("/COMPETES_HIT_WITH: T00002(4);\n/DEMOTED_BY: T00003;"));
            Assert.That(Excerpt.Where(e => e.Matrix.Length > 0).Select(e => e.Accession), Is.EqualTo(new[] { "SYN00001" }));
        });
    }

    [Test]
    public void ReadPrositeEntries_WindowsLineEndings_GiveTheSameEntries() =>
        Assert.That(Read(ExcerptText.ReplaceLineEndings("\r\n")), Is.EqualTo(Excerpt));

    [TestCase("")]
    [TestCase("CC   header only\n//\n\n")]
    public void ReadPrositeEntries_NoEntries_ReturnsNothing(string text) => Assert.That(Read(text), Is.Empty);

    // RULE entries existed in old releases (ps_scan: "Unknown prosite entry type").
    [Test]
    public void ReadPrositeEntries_OtherEntryType_IsKeptButNotScanned()
    {
        var entries = Read("ID   OLD_RULE; RULE.\nAC   PS00013;\nDE   Old rule.\n//\n");

        Assert.Multiple(() =>
        {
            Assert.That(entries.Single().Type, Is.EqualTo(PrositeEntryType.Other));
            Assert.That(SelectPrositePatterns(entries), Is.Empty);
        });
    }

    [TestCase("ID   T; PATTERN.\nAC   T00001;\nPA   R-G-D.\n", "T00001", TestName = "ReadPrositeEntries_Truncated_Throws")]
    [TestCase("ID   T; PATTERN.\nPA   R-G-D.\n//\n", "AC line", TestName = "ReadPrositeEntries_NoAccession_Throws")]
    [TestCase("AC   T00001;\nPA   R-G-D.\n//\n", "ID line", TestName = "ReadPrositeEntries_NoId_Throws")]
    [TestCase("PA   R-G-D.\n//\n", "ID and AC", TestName = "ReadPrositeEntries_OnlyPattern_Throws")]
    [TestCase("ID   T; PATTERN.\nAC   T00001;\n//\n", "PA line", TestName = "ReadPrositeEntries_NoPattern_Throws")]
    [TestCase("ID   T; MATRIX.\nAC   T00001;\n//\n", "MA line", TestName = "ReadPrositeEntries_NoProfile_Throws")]
    [TestCase("ID   T PATTERN.\nAC   T00001;\n//\n", "without entry type", TestName = "ReadPrositeEntries_NoType_Throws")]
    public void ReadPrositeEntries_Malformed_Throws(string text, string expectedMessage) =>
        Assert.That(() => Read(text), NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains(expectedMessage));

    #endregion

    #region Scan

    private static IEnumerable<TestCaseData> PsScanRuns() =>
        OracleData.ReadLines("prosite_database_ps_scan_oracle.tsv").Select(line =>
        {
            string[] fields = line.Split('\t');
            return new TestCaseData(fields[0], fields[1], fields[2]).SetArgDisplayNames($"[{fields[0]}]", fields[1]);
        });

    [TestCaseSource(nameof(PsScanRuns))]
    public void FindPrositeEntryMatches_EqualsPsScan(string psScanOptions, string protein, string expected)
    {
        var hits = FindPrositeEntryMatches(protein, Excerpt, ParseOptions(psScanOptions))
            .Select(m => $"{m.Pattern}:{m.Start + 1}-{m.End + 1}");

        Assert.That(string.Join(" ", hits), Is.EqualTo(expected));
    }

    private static PrositeDatabaseScanOptions ParseOptions(string commandLine)
    {
        string[] words = commandLine.Split(' ');
        var accessions = words.Select((w, i) => (w, i)).Where(t => t.w == "-p").Select(t => words[t.i + 1]).ToList();
        int x = Array.IndexOf(words, "-x");
        return new PrositeDatabaseScanOptions(
            SkipFrequentMotifs: words.Contains("-s"),
            Accessions: accessions,
            NonGreedy: words.Contains("-g"),
            NoOverlaps: words.Contains("-v"),
            AllowIncludes: words.Contains("-i"),
            MaxUnknownResidues: x < 0 ? null : int.Parse(words[x + 1], System.Globalization.CultureInfo.InvariantCulture));
    }

    // Apart from the name and the accession a hit is the hit of the pattern itself.
    [Test]
    public void FindPrositeEntryMatches_Hit_CarriesEntryIdentityAndPatternStatistics()
    {
        const string protein = "YKCPECGKSFSQSSNLQKHQRTHTGEKP";
        var expected = FindMotifByProsite(protein, "C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H").Single();

        Assert.That(FindPrositeEntryMatches(protein, Excerpt),
            Is.EqualTo(new[] { expected with { MotifName = "ZINC_FINGER_C2H2_1", Pattern = "PS00028" } }));
    }

    [TestCase("")]
    [TestCase(null)]
    public void FindPrositeEntryMatches_NoSequence_ReturnsNothing(string? protein) =>
        Assert.That(FindPrositeEntryMatches(protein!, Excerpt), Is.Empty);

    // ps_scan.pl -p PS99999: "Prosite entry [PS99999] not found in specified prosite file(s)"
    [Test]
    public void FindPrositeEntryMatches_UnknownAccession_ThrowsAtCallTime() =>
        Assert.That(() => FindPrositeEntryMatches("RGD", Excerpt, new(Accessions: ["PS00016", "PS99999"])),
            NUnit.Framework.Throws.ArgumentException.With.Message.Contains("not found: PS99999"));

    // ps_scan.pl -r -p SYN00001: "ERROR: profile(s) specified with -p or -f option, but -r (do not scan profile) option used"
    [Test]
    public void FindPrositeEntryMatches_ProfileAccession_Throws() =>
        Assert.That(() => FindPrositeEntryMatches("RGD", Excerpt, new(Accessions: ["SYN00001"])),
            NUnit.Framework.Throws.ArgumentException.With.Message.Contains("SYN00001"));

    [Test]
    public void FindPrositeEntryMatches_MalformedPattern_NamesTheEntry()
    {
        var entries = Read("ID   BAD; PATTERN.\nAC   T00001;\nPA   A-?-C.\n//\n");

        Assert.That(() => FindPrositeEntryMatches("AAC", entries), NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains("T00001"));
    }

    [Test]
    public void SelectPrositePatterns_LeavesOutProfilesAndFlaggedEntries()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SelectPrositePatterns(Excerpt).Select(e => e.Accession),
                Is.EqualTo(new[] { "PS00001", "PS00016", "PS00028", "PS00267", "SYN00002", "SYN00003", "SYN00004" }));
            Assert.That(SelectPrositePatterns(Excerpt, new(SkipFrequentMotifs: true)).Select(e => e.Accession),
                Is.EqualTo(new[] { "PS00028", "PS00267", "SYN00002", "SYN00003" }));
        });
    }

    #endregion
}
