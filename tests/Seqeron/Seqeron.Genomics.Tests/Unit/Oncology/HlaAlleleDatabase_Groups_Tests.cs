// HLA-DB-001 — hla_nom_g.txt / hla_nom_p.txt group files, G/P lookup, reduction to a group, typing resolution, allele lookup
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M13-M24, S4-S6; INV-5, INV-6, INV-7)
// Source: IPD-IMGT/HLA wmda README (https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/README.md): "hla_nom_g.txt" /
//         "hla_nom_p.txt" three `;` fields, empty code = ungrouped, group retention rule — IMGT-7;
//         hla.alleles.org "G groups" (https://hla.alleles.org/pages/p&g_groups/g_groups/) — WHO-G;
//         py-ard 2.4.6 (https://pypi.org/project/py-ard/) — PYARD-2 (ungrouped -> unchanged), PYARD-3 (name recomputed from the first
//         member is wrong when that member left the group).
// Fixtures: SYNTHETIC hla_nom_g.txt / hla_nom_p.txt / Allelelist.txt under TestData/Hla/ (Appendix A "Groups").
// Research-grade, alpha, not for clinical or diagnostic use.

using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;
using HlaSuffix = Seqeron.Genomics.Oncology.OncologyAnalyzer.HlaExpressionSuffix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Groups_Tests
{
    private static IReadOnlyList<HlaGroupLine> ParseGroups(string text, out HlaReleaseInfo? release)
    {
        using var reader = new StringReader(text);
        return HlaAlleleDatabase.ParseGroupFile(reader, out release);
    }

    #region ParseGroupFile(TextReader, out HlaReleaseInfo?)

    // M13 - hla_nom_g.txt fixture: 10 lines, mixed 4 / 4+N / 3-field members of one group, a retained-name group.
    [Test]
    public void ParseGroupFile_FixtureG_LinesMembersAndCodes()
    {
        using StreamReader reader = Open(GroupGFile);

        IReadOnlyList<HlaGroupLine> lines = HlaAlleleDatabase.ParseGroupFile(reader, out HlaReleaseInfo? release);

        Assert.Multiple(() =>
        {
            Assert.That(release, Is.Not.Null, "the six `#` lines are read (IMGT-2)");
            Assert.That(release!.Header, Has.Count.EqualTo(6), "six header lines (IMGT-2)");
            Assert.That(lines, Has.Count.EqualTo(10), "10 data lines (Appendix A Groups)");
            Assert.That(lines[0].Gene, Is.EqualTo("A"), "Gene is written without `*` (TestSpec §2)");
            Assert.That(lines[0].Members, Is.EqualTo(new[] { "90:01:01:01", "90:01:01:02N", "90:01:02" }),
                "mixed four-field / four-field+N / three-field members in file order (IMGT-7, CORNER-3)");
            Assert.That(lines[0].GroupCode, Is.EqualTo("90:01:01G"), "the code is the third field (IMGT-7)");
            Assert.That(lines[7].Gene, Is.EqualTo("B"), "line 8 is the B group");
            Assert.That(lines[7].Members, Is.EqualTo(new[] { "91:02:01Q", "91:03:01" }), "members of the retained-name group (Appendix A)");
            Assert.That(lines[7].GroupCode, Is.EqualTo("91:01:01G"), "code of the group whose first member left (CORNER-5)");
        });
    }

    // M14 - an empty third field means the allele belongs to no multi-allele group.
    [Test]
    public void ParseGroupFile_EmptyCode_IsUngrouped()
    {
        IReadOnlyList<HlaGroupLine> lines = ParseGroups("A*;90:03;\n", out _);

        Assert.Multiple(() =>
        {
            Assert.That(lines[0].GroupCode, Is.Null, "the code field is EMPTY for ungrouped alleles (IMGT-7, CORNER-3)");
            Assert.That(lines[0].Members, Is.EqualTo(new[] { "90:03" }), "one member");
        });
    }

    // M15 - real lines: `A*;01:23:01/01:23:02;01:23P` and `A*;01:01:02;` (wmda README, IMGT-7).
    [Test]
    public void ParseGroupFile_RealLines_SlashMembersAndEmptyCode()
    {
        IReadOnlyList<HlaGroupLine> lines = ParseGroups("A*;01:23:01/01:23:02;01:23P\nA*;01:01:02;\n", out _);

        Assert.Multiple(() =>
        {
            Assert.That(lines[0].Members, Is.EqualTo(new[] { "01:23:01", "01:23:02" }), "slash-separated members (IMGT-7)");
            Assert.That(lines[0].GroupCode, Is.EqualTo("01:23P"), "P group code (IMGT-7)");
            Assert.That(lines[1].Members, Is.EqualTo(new[] { "01:01:02" }), "single ungrouped member (IMGT-7)");
            Assert.That(lines[1].GroupCode, Is.Null, "empty code (IMGT-7)");
        });
    }

    // M16 - a very long line (the real file has lines of 5855 characters, CORNER-13) is parsed without truncation.
    [Test]
    public void ParseGroupFile_LongLine_NoTruncation()
    {
        const int count = 487;
        string[] members = Enumerable.Range(0, count).Select(i => $"90:{i / 99 + 1:D2}:{i % 99 + 1:D2}:01").ToArray();
        // 5 (`DRB*;`) + 487 x 11 (members) + 486 (`/`) + 7 (`;90:01P`) = 5855. The first version used `DRB1*;` and counted 5856, one more
        // than the longest real line (Evidence CORNER-13: 5855); the gene symbol is not asserted, so the shorter one restores the arithmetic.
        string line = "DRB*;" + string.Join("/", members) + ";90:01P";
        Assert.That(line, Has.Length.EqualTo(5855), "precondition: the generated line is as long as the longest real line (CORNER-13)");

        IReadOnlyList<HlaGroupLine> lines = ParseGroups(line + "\n", out _);

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Count.EqualTo(1), "one line");
            Assert.That(lines[0].Members, Has.Count.EqualTo(count), "member count equals the generated count (IMGT-3, CORNER-13)");
            Assert.That(lines[0].Members[count - 1], Is.EqualTo(members[count - 1]), "last member intact (no truncation)");
            Assert.That(lines[0].GroupCode, Is.EqualTo("90:01P"), "code after the long member list");
        });
    }

    // M17 - three fields exactly and a non-empty member list: 2 fields, 4 fields and an empty member list throw with the line number.
    [TestCase("A*;90:01:01:01", TestName = "ParseGroupFile_TwoFields_Throws")]
    [TestCase("A*;90:01:01:01;90:01P;extra", TestName = "ParseGroupFile_FourFields_Throws")]
    [TestCase("A*;;90:01P", TestName = "ParseGroupFile_EmptyMemberList_Throws")]
    public void ParseGroupFile_Malformed_ThrowsWithLineNumber(string bad)
    {
        string text = Header6(GroupGFile) + bad + "\n";

        var ex = Assert.Throws<FormatException>(() => ParseGroups(text, out _),
            "IMGT-7: a group line has three `;` fields and at least one member (ASSUMPTION A6)");

        AssertNamesLine(ex!, 7, bad);
    }

    #endregion

    #region GetGGroup / GetPGroup / GetGroupMembers

    // M18 - G group lookup on the built fixture database; the null allele is a G member (INV-6).
    [TestCase("A*90:01:01:01", "A*90:01:01G", TestName = "GetGGroup_FourFieldMember")]
    [TestCase("A*90:01:01:02N", "A*90:01:01G", TestName = "GetGGroup_NullAlleleIsAGMember")]
    [TestCase("A*90:01:02", "A*90:01:01G", TestName = "GetGGroup_ThreeFieldMemberOfTheSameGroup")]
    [TestCase("A*90:02:01:02L", "A*90:02:01G", TestName = "GetGGroup_LowExpressionMember")]
    [TestCase("A*90:03", null, TestName = "GetGGroup_Ungrouped_IsNull")]
    [TestCase("MICA*090:01", null, TestName = "GetGGroup_MicaUngrouped_IsNull")]
    public void GetGGroup_ReadsTheCodeFromTheFile(string name, string? expected)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.GetGGroup(name), Is.EqualTo(expected),
            $"G group of {name} (IMGT-7, CORNER-3, CORNER-4, INV-5, INV-6; Appendix A Groups)");
    }

    // M19 - P group lookup: alleles with a P group; the null allele has none (absent from hla_nom_p.txt).
    [TestCase("A*90:01:01:01", "A*90:01P", TestName = "GetPGroup_FourFieldMember")]
    [TestCase("A*90:01:02", "A*90:01P", TestName = "GetPGroup_ThreeFieldMember")]
    [TestCase("A*90:02:01:02L", "A*90:02P", TestName = "GetPGroup_LowExpressionMember")]
    [TestCase("B*91:03:01", "B*91:01P", TestName = "GetPGroup_BMember")]
    [TestCase("A*90:01:01:02N", null, TestName = "GetPGroup_NullAllele_IsNull")]
    [TestCase("A*90:03", null, TestName = "GetPGroup_Ungrouped_IsNull")]
    public void GetPGroup_ReadsTheCodeFromTheFile(string name, string? expected)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.GetPGroup(name), Is.EqualTo(expected),
            $"P group of {name} (IMGT-7: N alleles are members of G groups and never of P groups; CORNER-4, INV-6)");
    }

    // M20 - the code is read from the file, never recomputed from the first listed member (retention rule, PYARD-3, CORNER-5).
    [Test]
    public void GroupCodes_AreReadNotRecomputed_RetainedNameGroup()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.Multiple(() =>
        {
            Assert.That(db.GetGGroup("B*91:02:01Q"), Is.EqualTo("B*91:01:01G"),
                "the group keeps the name of the member that left (README retention rule); recomputing from the first listed member would give B*91:02:01G");
            Assert.That(db.GetGGroup("B*91:03:01"), Is.EqualTo("B*91:01:01G"),
                "second member of the retained-name group (IMGT-7)");
            Assert.That(db.GetPGroup("B*91:02:01Q"), Is.Null, "B*91:02:01Q is ungrouped in P (Appendix A)");
            Assert.That(db.GetPGroup("B*91:01:01:01"), Is.EqualTo("B*91:01P"), "P group of the first B allele (Appendix A)");
        });
    }

    // M21 - members as full list names in file order, N excluded from the P group, unknown code empty, both directions agree (INV-7).
    [Test]
    public void GetGroupMembers_FileOrderAndBothDirections()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        IReadOnlyList<string> gMembers = db.GetGroupMembers("A*90:01:01G");
        IReadOnlyList<string> pMembers = db.GetGroupMembers("A*90:01P");
        IReadOnlyList<string> unknown = db.GetGroupMembers("A*99:99:99G");

        Assert.Multiple(() =>
        {
            Assert.That(gMembers, Is.EqualTo(new[] { "A*90:01:01:01", "A*90:01:01:02N", "A*90:01:02" }), "G members in file order incl. the N allele (IMGT-7)");
            Assert.That(pMembers, Is.EqualTo(new[] { "A*90:01:01:01", "A*90:01:02" }), "P members in file order, N excluded (IMGT-7, CORNER-4)");
            Assert.That(unknown, Is.Empty, "an unknown code has no members");
            Assert.That(gMembers.Select(m => db.GetGGroup(m)), Has.All.EqualTo("A*90:01:01G"), "every member's G group equals the code (INV-7)");
            Assert.That(pMembers.Select(m => db.GetPGroup(m)), Has.All.EqualTo("A*90:01P"), "every member's P group equals the code (INV-7)");
        });
    }

    // INV-5 / INV-7 - sweep: every returned code is the literal third field of a file line whose member list contains the allele,
    // and membership equals the set of alleles that report the code.
    [Test]
    public void GroupLookup_FixtureSweep_CodesAreFileCodesAndMembershipAgrees()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();
        IReadOnlyList<HlaGroupLine> gLines, pLines;
        using (StreamReader reader = Open(GroupGFile))
            gLines = HlaAlleleDatabase.ParseGroupFile(reader, out _);
        using (StreamReader reader = Open(GroupPFile))
            pLines = HlaAlleleDatabase.ParseGroupFile(reader, out _);

        Assert.Multiple(() =>
        {
            foreach (HlaAlleleListEntry e in FixtureAlleleList())
            {
                string? g = db.GetGGroup(e.Name);
                if (g is not null)
                {
                    HlaGroupLine? line = gLines.FirstOrDefault(l => l.GroupCode is not null && l.Gene + "*" + l.GroupCode == g);
                    Assert.That(line, Is.Not.Null, $"INV-5: code {g} of {e.Name} is the third field of a G line");
                    Assert.That(FullMembers(line!), Does.Contain(e.Name), $"INV-5: that line lists {e.Name}");
                }

                string? p = db.GetPGroup(e.Name);
                if (p is not null)
                {
                    HlaGroupLine? line = pLines.FirstOrDefault(l => l.GroupCode is not null && l.Gene + "*" + l.GroupCode == p);
                    Assert.That(line, Is.Not.Null, $"INV-5: code {p} of {e.Name} is the third field of a P line");
                    Assert.That(FullMembers(line!), Does.Contain(e.Name), $"INV-5: that line lists {e.Name}");
                }
            }

            foreach (HlaGroupLine l in gLines.Where(gl => gl.GroupCode is not null))
            {
                string code = l.Gene + "*" + l.GroupCode;
                string[] expected = FullMembers(l);
                Assert.That(db.GetGroupMembers(code), Is.EqualTo(expected), $"INV-7: members of {code} are the file members");
                Assert.That(FixtureAlleleList().Where(e => db.GetGGroup(e.Name) == code).Select(e => e.Name), Is.EquivalentTo(expected),
                    $"INV-7: the alleles that report {code} are its members");
            }
        });
    }

    // INV-6 - the null allele has a G group and never a P group.
    [Test]
    public void NullAlleles_HaveGGroupAndNeverPGroup()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        foreach (HlaAlleleListEntry e in FixtureAlleleList().Where(x => x.Allele.Suffix == HlaSuffix.Null))
        {
            Assert.Multiple(() =>
            {
                Assert.That(db.GetGGroup(e.Name), Is.Not.Null, $"{e.Name}: N alleles are G members (IMGT-7, CORNER-4)");
                Assert.That(db.GetPGroup(e.Name), Is.Null, $"{e.Name}: N alleles never have a P group (IMGT-7, CORNER-4)");
            });
        }
    }

    // S6 - lookups tolerate case, `HLA-` prefix and surrounding whitespace (ASSUMPTION A1).
    [Test]
    public void GetGGroup_CaseAndPrefixTolerant()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.GetGGroup("hla-a*90:01:01:02n"), Is.EqualTo("A*90:01:01G"),
            "lower-case, prefixed name resolves like the canonical one (ASSUMPTION A1)");
    }

    #endregion

    #region ReduceToGroup / ResolveTyping

    // M22 - reduction to a group: grouped -> the code, ungrouped (and the N allele for P) -> the allele itself (py-ard behaviour, A5).
    [TestCase("A*90:01:01:01", HlaGroupKind.G, "A*90:01:01G", TestName = "ReduceToGroup_G_Grouped")]
    [TestCase("A*90:01:01:02N", HlaGroupKind.G, "A*90:01:01G", TestName = "ReduceToGroup_G_NullAllele")]
    [TestCase("A*90:03", HlaGroupKind.G, "A*90:03", TestName = "ReduceToGroup_G_UngroupedIsItself")]
    [TestCase("B*91:02:01Q", HlaGroupKind.G, "B*91:01:01G", TestName = "ReduceToGroup_G_RetainedNameGroup")]
    [TestCase("A*90:01:01:01", HlaGroupKind.P, "A*90:01P", TestName = "ReduceToGroup_P_Grouped")]
    [TestCase("A*90:01:01:02N", HlaGroupKind.P, "A*90:01:01:02N", TestName = "ReduceToGroup_P_NullAlleleIsItself")]
    [TestCase("A*90:03", HlaGroupKind.P, "A*90:03", TestName = "ReduceToGroup_P_UngroupedIsItself")]
    [TestCase("B*91:02:01Q", HlaGroupKind.P, "B*91:02:01Q", TestName = "ReduceToGroup_P_UngroupedQuestionableIsItself")]
    public void ReduceToGroup_Policy(string name, HlaGroupKind kind, string expected)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.ReduceToGroup(name, kind), Is.EqualTo(expected),
            $"{name} reduced to {kind} (PYARD-2: an allele that belongs to no group is returned unchanged; ASSUMPTION A5)");
    }

    // S4 - typing resolution (ambiguity): distinct codes in input order; second and later members inherit the gene.
    [TestCase("A*90:01:01:01/90:02:01:01", HlaGroupKind.G, new[] { "A*90:01:01G", "A*90:02:01G" }, TestName = "ResolveTyping_G_TwoGroups")]
    [TestCase("A*90:01:01:01/90:01:02", HlaGroupKind.G, new[] { "A*90:01:01G" }, TestName = "ResolveTyping_G_SameGroupDeduplicated")]
    [TestCase("A*90:01:01:01/90:03", HlaGroupKind.G, new[] { "A*90:01:01G", "A*90:03" }, TestName = "ResolveTyping_G_UngroupedKeptAsItself")]
    [TestCase("A*90:01:01:02N/90:02:01:01", HlaGroupKind.G, new[] { "A*90:01:01G", "A*90:02:01G" }, TestName = "ResolveTyping_G_NullAlleleMember")]
    [TestCase("A*90:01:01:01/90:02:01:01", HlaGroupKind.P, new[] { "A*90:01P", "A*90:02P" }, TestName = "ResolveTyping_P_TwoGroups")]
    [TestCase("A*90:01:01:01/90:01:02", HlaGroupKind.P, new[] { "A*90:01P" }, TestName = "ResolveTyping_P_SameGroupDeduplicated")]
    [TestCase("A*90:01:01:01/90:03", HlaGroupKind.P, new[] { "A*90:01P", "A*90:03" }, TestName = "ResolveTyping_P_UngroupedKeptAsItself")]
    [TestCase("A*90:01:01:02N/90:02:01:01", HlaGroupKind.P, new[] { "A*90:01:01:02N", "A*90:02P" }, TestName = "ResolveTyping_P_NullAlleleIsItself")]
    public void ResolveTyping_AmbiguousTyping(string typing, HlaGroupKind kind, string[] expected)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.ResolveTyping(typing, kind), Is.EqualTo(expected),
            $"'{typing}' as {kind} groups (Evidence S4, hand computed from the fixture; ASSUMPTION A5)");
    }

    // S5 - typing errors: blank -> ArgumentException, empty alternative -> FormatException, unknown allele -> KeyNotFoundException.
    [Test]
    public void ResolveTyping_Malformed_Throws()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => db.ResolveTyping(string.Empty, HlaGroupKind.G), "empty typing (ASSUMPTION A6)");
            Assert.Throws<FormatException>(() => db.ResolveTyping("A*90:01:01:01//90:02", HlaGroupKind.G), "empty alternative between `//` (ASSUMPTION A6)");
            Assert.Throws<KeyNotFoundException>(() => db.ResolveTyping("A*99:99", HlaGroupKind.G), "allele not in the database (ASSUMPTION A6)");
        });
    }

    #endregion

    #region TryGetAllele / Find

    // M23 - lookup by name, id, prefix, case and padding returns the same record (A1).
    [TestCase("A*90:01:01:01", TestName = "TryGetAllele_ByListName")]
    [TestCase("HLA-A*90:01:01:01", TestName = "TryGetAllele_ByPrefixedName")]
    [TestCase("hla-a*90:01:01:01", TestName = "TryGetAllele_ByLowerCaseName")]
    [TestCase(" A*90:01:01:01 ", TestName = "TryGetAllele_ByPaddedName")]
    [TestCase("HLA99001", TestName = "TryGetAllele_ByAlleleId")]
    public void TryGetAllele_Variants_ReturnRecordOfHla99001(string query)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        bool found = db.TryGetAllele(query, out HlaAlleleRecord? record);

        Assert.Multiple(() =>
        {
            Assert.That(found, Is.True, $"'{query}' resolves (ASSUMPTION A1, IMGT-4)");
            Assert.That(record!.AlleleId, Is.EqualTo("HLA99001"), "the record of A*90:01:01:01");
            Assert.That(record.Allele.Gene, Is.EqualTo("A"), "parsed gene");
            Assert.That(record.GGroup, Is.EqualTo("A*90:01:01G"), "record G group");
            Assert.That(record.PGroup, Is.EqualTo("A*90:01P"), "record P group");
        });
    }

    // M23 - MICA has no `HLA-` in the database; a prefixed query still finds it (CORNER-1).
    [TestCase("MICA*090:01", TestName = "TryGetAllele_MicaListName")]
    [TestCase("HLA-MICA*090:01", TestName = "TryGetAllele_MicaPrefixedName")]
    public void TryGetAllele_Mica_ReturnsRecordOfHla99009(string query)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        bool found = db.TryGetAllele(query, out HlaAlleleRecord? record);

        Assert.Multiple(() =>
        {
            Assert.That(found, Is.True, $"'{query}' resolves (CORNER-1)");
            Assert.That(record!.AlleleId, Is.EqualTo("HLA99009"), "the MICA record");
            Assert.That(record.Allele.Gene, Is.EqualTo("MICA"), "parsed gene");
        });
    }

    // M23 - Find returns the same record as TryGetAllele and null on a miss.
    [Test]
    public void Find_ReturnsRecordOrNull()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.Multiple(() =>
        {
            Assert.That(db.Find("A*90:01:01:01")?.AlleleId, Is.EqualTo("HLA99001"), "hit");
            Assert.That(db.Find("A*99:99"), Is.Null, "miss");
        });
    }

    // M24 - exact full-name matching only: a truncation is not an allele; unknown ids and names miss.
    [TestCase("A*90:01", TestName = "TryGetAllele_TwoFieldTruncation_Misses")]
    [TestCase("A*99:99", TestName = "TryGetAllele_UnknownName_Misses")]
    [TestCase("HLA99999", TestName = "TryGetAllele_UnknownId_Misses")]
    public void TryGetAllele_Misses_ReturnFalse(string query)
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.That(db.TryGetAllele(query, out _), Is.False,
            $"'{query}' is not a full allele name or id of the database (IMGT-7 members are full names, INV-5)");
    }

    // M24 - blank and null queries are argument errors.
    [Test]
    public void TryGetAllele_EmptyAndNull_Throw()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => db.TryGetAllele(string.Empty, out _), "empty query (M24)");
            Assert.Throws<ArgumentNullException>(() => db.TryGetAllele(null!, out _), "null query (M24)");
        });
    }

    // S7 - the suffix is exposed on the parsed allele of the record.
    [Test]
    public void TryGetAllele_NullAllele_ExposesSuffix()
    {
        HlaAlleleDatabase db = BuildFixtureDatabase();

        bool found = db.TryGetAllele("A*90:01:01:02N", out HlaAlleleRecord? record);

        Assert.Multiple(() =>
        {
            Assert.That(found, Is.True, "present in the list");
            Assert.That(record!.Allele.Suffix, Is.EqualTo(HlaSuffix.Null), "N is exposed separately (WHO-4)");
        });
    }

    #endregion
}
