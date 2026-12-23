// ONCO-ACTION-001 — tumour-type specific actionability (OncoKB level-combination rules)
// Evidence: docs/Evidence/ONCO-ACTION-001-Evidence.md   TestSpec: tests/TestSpecs/ONCO-ACTION-001.md
// Expected values: the published unit tests of oncokb/oncokb @d9ef663 (EvidenceUtilsTest, TumorTypeUtilsTest,
// LevelUtilsTest, IndicatorUtilsTest), test_fda.tsv, oncokb-annotator test_AnnotatorCore.py, and the rules in LevelUtils,
// EvidenceUtils, IndicatorUtils and process_clinical_data. Tumour types: excerpt of OncoTree 2025_10_03
// (github.com/cBioPortal/oncotree, CC BY 4.0).

using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;
using Level = Seqeron.Genomics.Oncology.OncologyAnalyzer.OncoKbLevel;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_TumorTypeActionability_Tests
{
    // code|name|main type|tissue|parent|level
    private const string OncoTreeExcerpt = """
        TISSUE|Tissue||||0
        LYMPH|Lymphoid|Lymphatic Cancer|Lymphoid|TISSUE|1
        LNM|Lymphoid Neoplasm|Lymphatic Cancer, NOS|Lymphoid|LYMPH|2
        NHL|Non-Hodgkin Lymphoma|Non-Hodgkin Lymphoma|Lymphoid|LNM|3
        MBN|Mature B-Cell Neoplasms|Mature B-Cell Neoplasms|Lymphoid|NHL|4
        DLBCLNOS|Diffuse Large B-Cell Lymphoma, NOS|Mature B-Cell Neoplasms|Lymphoid|MBN|5
        ABC|Activated B-cell Type|Mature B-Cell Neoplasms|Lymphoid|DLBCLNOS|6
        SOFT_TISSUE|Soft Tissue|Soft Tissue Cancer|Soft Tissue|TISSUE|1
        LIPO|Liposarcoma|Soft Tissue Sarcoma|Soft Tissue|SOFT_TISSUE|2
        DDLS|Dedifferentiated Liposarcoma|Soft Tissue Sarcoma|Soft Tissue|LIPO|3
        HEAD_NECK|Head and Neck|Head and Neck Cancer|Head and Neck|TISSUE|1
        HNMUCM|Head and Neck Mucosal Melanoma|Melanoma|Head and Neck|HEAD_NECK|2
        EYE|Eye|Eye Cancer|Eye|TISSUE|1
        OM|Ocular Melanoma|Melanoma|Eye|EYE|2
        UM|Uveal Melanoma|Melanoma|Eye|OM|3
        CM|Conjunctival Melanoma|Melanoma|Eye|OM|3
        BOWEL|Bowel|Bowel Cancer|Bowel|TISSUE|1
        ARMM|Anorectal Mucosal Melanoma|Melanoma|Bowel|BOWEL|2
        COADREAD|Colorectal Adenocarcinoma|Colorectal Cancer|Bowel|BOWEL|2
        READ|Rectal Adenocarcinoma|Colorectal Cancer|Bowel|COADREAD|3
        COAD|Colon Adenocarcinoma|Colorectal Cancer|Bowel|COADREAD|3
        SKIN|Skin|Skin Cancer|Skin|TISSUE|1
        MEL|Melanoma|Melanoma|Skin|SKIN|2
        SKLMM|Lentigo Maligna Melanoma|Melanoma|Skin|MEL|3
        ACRM|Acral Melanoma|Melanoma|Skin|MEL|3
        SKCM|Cutaneous Melanoma|Melanoma|Skin|MEL|3
        DESM|Desmoplastic Melanoma|Melanoma|Skin|MEL|3
        SKCN|Congenital Nevus|Melanoma|Skin|MEL|3
        SPZM|Spitzoid Melanoma|Melanoma|Skin|MEL|3
        MUP|Melanoma of Unknown Primary|Melanoma|Skin|MEL|3
        BLADDER|Bladder/Urinary Tract|Bladder/Urinary Tract Cancer|Bladder/Urinary Tract|TISSUE|1
        URMM|Mucosal Melanoma of the Urethra|Melanoma|Bladder/Urinary Tract|BLADDER|2
        BRAIN|CNS/Brain|CNS/Brain Cancer|CNS/Brain|TISSUE|1
        PCNSMT|Primary CNS Melanocytic Tumors|Primary CNS Melanocytic Tumors|CNS/Brain|BRAIN|2
        PCNSM|Primary CNS Melanoma|Melanoma|CNS/Brain|PCNSMT|3
        LUNG|Lung|Lung Cancer|Lung|TISSUE|1
        LNET|Lung Neuroendocrine Tumor|Non-Small Cell Lung Cancer|Lung|LUNG|2
        SCLC|Small Cell Lung Cancer|Small Cell Lung Cancer|Lung|LNET|3
        NSCLC|Non-Small Cell Lung Cancer|Non-Small Cell Lung Cancer|Lung|LUNG|2
        LUSC|Lung Squamous Cell Carcinoma|Non-Small Cell Lung Cancer|Lung|NSCLC|3
        LUAD|Lung Adenocarcinoma|Non-Small Cell Lung Cancer|Lung|NSCLC|3
        MYELOID|Myeloid|Blood Cancer|Myeloid|TISSUE|1
        MNM|Myeloid Neoplasm|Blood Cancer, NOS|Myeloid|MYELOID|2
        HDCN|Histiocytic and Dendritic Cell Neoplasms|Histiocytosis|Myeloid|MNM|3
        IDCS|Interdigitating Dendritic Cell Sarcoma|Soft Tissue Sarcoma|Myeloid|HDCN|4
        MPN|Myeloproliferative Neoplasms|Myeloproliferative Neoplasms|Myeloid|MNM|3
        CML|Chronic Myelogenous Leukemia|Myeloproliferative Neoplasms|Myeloid|MPN|4
        CMLBCRABL1|Chronic Myeloid Leukemia, BCR-ABL1+|Myeloproliferative Neoplasms|Myeloid|CML|5
        VULVA|Vulva/Vagina|Vulvar/Vaginal Cancer|Vulva/Vagina|TISSUE|1
        VMM|Mucosal Melanoma of the Vulva/Vagina|Melanoma|Vulva/Vagina|VULVA|2
        STOMACH|Esophagus/Stomach|Esophageal/Stomach Cancer|Esophagus/Stomach|TISSUE|1
        ESMM|Mucosal Melanoma of the Esophagus|Melanoma|Esophagus/Stomach|STOMACH|2
        """;

    private static readonly OncoTree Tree = OncoTree.Parse(JsonSerializer.Serialize(
        OncoTreeExcerpt.Split('\n', StringSplitOptions.TrimEntries).Select(line =>
        {
            var f = line.Split('|').Select(v => v.Length == 0 ? null : v).ToArray();
            return new { code = f[0], name = f[1], mainType = f[2], tissue = f[3], parent = f[4], level = int.Parse(f[5]!) };
        })));

    private static OncoTreeTumorType Type(string name) => Tree.FindByName(name) ?? throw new ArgumentException(name);

    private static OncoTreeTumorType MainType(string name) => Tree.FindMainType(name) ?? throw new ArgumentException(name);

    private static CuratedTherapyEvidence Row(Level level, OncoTreeTumorType type, params string[] therapies) =>
        new(level, new[] { type }, therapies.Select(t => new CuratedTherapy(t.Split('+'))).ToArray()) { Alterations = new[] { "V600E" } };

    private static string Assess(OncoTreeTumorType? type, params CuratedTherapyEvidence[] rows) =>
        Text(AssessTumorTypeActionability("BRAF", "V600E", rows, type));

    private static string Text(TumorTypeActionability result) =>
        string.Join("; ", result.Therapies.Select(t => $"{t.Level.ToString().Replace("Level", "")}: {t.Therapy.Name}"));

    #region OncoTree relations (TumorTypeUtilsTest)

    [TestCase("LIPO", "Liposarcoma, M:Soft Tissue Sarcoma, M:All Solid Tumors, M:All Tumors")]
    [TestCase("DDLS", "Dedifferentiated Liposarcoma, M:Soft Tissue Sarcoma, Liposarcoma, M:All Solid Tumors, M:All Tumors")]
    [TestCase("NSCLC", "Non-Small Cell Lung Cancer, M:Non-Small Cell Lung Cancer, M:All Solid Tumors, M:All Tumors")]
    [TestCase("Chronic Myeloid Leukemia, BCR-ABL1+", "Chronic Myeloid Leukemia, BCR-ABL1+, M:Myeloproliferative Neoplasms, Chronic Myelogenous Leukemia, Myeloproliferative Neoplasms, M:All Liquid Tumors, M:All Tumors")]
    [TestCase("All Liquid Tumors", "M:All Liquid Tumors, M:All Tumors")]
    [TestCase("All Solid Tumors", "M:All Solid Tumors, M:All Tumors")]
    [TestCase("All Tumors", "M:All Tumors")]
    [TestCase("Small Cell Lung Cancer", "Small Cell Lung Cancer, M:Small Cell Lung Cancer, M:All Solid Tumors, M:All Tumors")]
    [TestCase("mel", "Melanoma, M:Melanoma, M:All Solid Tumors, M:All Tumors")]
    public void BroaderTypes_MatchOncoKbUnitTests(string name, string expected) =>
        Assert.That(Names(Type(name).BroaderTypes()), Is.EqualTo(expected));

    [TestCase("Melanoma", "M:Melanoma, M:All Solid Tumors, M:All Tumors")]
    [TestCase("Soft Tissue Sarcoma", "M:Soft Tissue Sarcoma, M:All Tumors", Description = "mixed main type")]
    public void BroaderTypes_OfMainType_MatchOncoKbUnitTests(string mainType, string expected) =>
        Assert.That(Names(MainType(mainType).BroaderTypes()), Is.EqualTo(expected));

    [Test]
    public void CoveredTypes_OfSubtype_AreItsDescendants() => Assert.That(
        SortedNames(Type("MEL")),
        Is.EqualTo("Acral Melanoma, Congenital Nevus, Cutaneous Melanoma, Desmoplastic Melanoma, Lentigo Maligna Melanoma, Melanoma, Melanoma of Unknown Primary, Spitzoid Melanoma"));

    [Test]
    public void CoveredTypes_OfMainType_AreAllItsSubtypes() => Assert.That(
        SortedNames(MainType("Melanoma")),
        Is.EqualTo("Acral Melanoma, Anorectal Mucosal Melanoma, Congenital Nevus, Conjunctival Melanoma, Cutaneous Melanoma, Desmoplastic Melanoma, Head and Neck Mucosal Melanoma, Lentigo Maligna Melanoma, M:Melanoma, Melanoma, Melanoma of Unknown Primary, Mucosal Melanoma of the Esophagus, Mucosal Melanoma of the Urethra, Mucosal Melanoma of the Vulva/Vagina, Ocular Melanoma, Primary CNS Melanoma, Spitzoid Melanoma, Uveal Melanoma"));

    // The child is compared with its own parent, so below NHL the B-cell node (another main type) is skipped, its children are not.
    [Test]
    public void CoveredTypes_ComparesMainTypeOfEachChildWithItsParent()
    {
        var covered = Type("NHL").CoveredTypes();

        Assert.Multiple(() =>
        {
            Assert.That(covered, Does.Not.Contain(Type("MBN")));
            Assert.That(covered, Does.Contain(Type("DLBCLNOS")).And.Contain(Type("ABC")));
        });
    }

    [Test]
    public void CoveredTypes_OfGroups_SplitByFormAndShareMixedMainTypes()
    {
        var solid = Tree.AllSolidTumors.CoveredTypes();
        var liquid = Tree.AllLiquidTumors.CoveredTypes();
        var mixed = MainType("Soft Tissue Sarcoma");

        Assert.Multiple(() =>
        {
            Assert.That(mixed.Form, Is.EqualTo(TumorForm.Mixed), "IDCS is myeloid, LIPO is soft tissue.");
            Assert.That(solid.Intersect(liquid), Is.EqualTo(new[] { mixed }));
            // "All Tumors" = itself + both groups with their members, the mixed main type counted once.
            Assert.That(Tree.AllTumors.CoveredTypes(), Has.Count.EqualTo(solid.Count + liquid.Count));
        });
    }

    [Test]
    public void OncoTree_FindByName_PrefersCodeThenSubtypeThenMainType() => Assert.Multiple(() =>
    {
        Assert.That(Type("luad").Name, Is.EqualTo("Lung Adenocarcinoma"));
        Assert.That(Type("Non-Small Cell Lung Cancer").Code, Is.EqualTo("NSCLC"));
        Assert.That(Type("Colorectal Cancer").Code, Is.Null);
        Assert.That(Tree.FindByName("no such tumour"), Is.Null);
        Assert.That(Tree.FindByName("TISSUE"), Is.Null, "The root is not a tumour type.");
    });

    [Test]
    public void OncoTree_Parse_ReadsPublishedNestedLayout()
    {
        const string json = """
            {"TISSUE":{"code":"TISSUE","name":"Tissue","mainType":null,"tissue":null,"parent":null,"level":0,"children":{
              "LUNG":{"code":"LUNG","name":"Lung","mainType":"Lung Cancer","tissue":"Lung","parent":"TISSUE","level":1,"children":{
                "NSCLC":{"code":"NSCLC","name":"Non-Small Cell Lung Cancer","mainType":"Non-Small Cell Lung Cancer","tissue":"Lung","parent":"LUNG","level":2,"children":{}}}}}}}
            """;

        var tree = OncoTree.Parse(json);

        Assert.That(tree.Subtypes.Select(t => t.Code), Is.EqualTo(new[] { "LUNG", "NSCLC" }));
        Assert.That(tree.FindByName("NSCLC")!.Parent!.Code, Is.EqualTo("LUNG"));
    }

    [TestCase("not json")]
    [TestCase("3")]
    [TestCase("""[{"code":"A"}]""")]
    [TestCase("""[{"code":"A","name":"A","mainType":"M","tissue":"Lung","parent":null,"level":1},{"code":"A","name":"B","mainType":"M","tissue":"Lung","parent":null,"level":1}]""")]
    public void OncoTree_Parse_RejectsInvalidDocuments(string json) =>
        Assert.Throws<FormatException>(() => OncoTree.Parse(json));

    private static string Names(IEnumerable<OncoTreeTumorType> types) =>
        string.Join(", ", types.Select(t => t.Subtype ?? "M:" + t.MainType));

    private static string SortedNames(OncoTreeTumorType type) =>
        string.Join(", ", type.CoveredTypes().Select(t => t.Subtype ?? "M:" + t.MainType).Order(StringComparer.Ordinal));

    #endregion

    #region Same therapy: highest level (EvidenceUtilsTest.testKeepHighestLevelForSameTreatments)

    [Test]
    public void SameTherapy_PublishedCases()
    {
        var type = Type("MEL");
        var v1 = Row(Level.Level1, type, "Vemurafenib");
        var d1 = Row(Level.Level1, type, "Dabrafenib");
        var combination = Row(Level.Level1, type, "Vemurafenib+Dabrafenib");
        var both2 = Row(Level.Level2, type, "Vemurafenib", "Dabrafenib");

        Assert.Multiple(() =>
        {
            Assert.That(Assess(type, v1, d1), Is.EqualTo("1: Dabrafenib; 1: Vemurafenib"), "1,2");
            Assert.That(Assess(type, v1, d1, combination), Is.EqualTo("1: Dabrafenib; 1: Vemurafenib; 1: Vemurafenib+Dabrafenib"), "1,2,3");
            Assert.That(Assess(type, v1, both2), Is.EqualTo("1: Vemurafenib; 2: Dabrafenib"), "1,4");
            Assert.That(Assess(type, Row(Level.Level3A, type, "Vemurafenib"), both2), Is.EqualTo("2: Dabrafenib; 2: Vemurafenib"), "4");
        });
    }

    [TestCase(Level.Level1, Level.R1, "R1: Vemurafenib")]
    [TestCase(Level.Level2, Level.R1, "R1: Vemurafenib")]
    [TestCase(Level.Level2, Level.R2, "2: Vemurafenib; R2: Vemurafenib")]
    [TestCase(Level.Level4, Level.R2, "4: Vemurafenib; R2: Vemurafenib")]
    public void SameTherapy_SensitivityAndResistance_PublishedCases(Level sensitive, Level resistance, string expected)
    {
        var type = Type("MEL");

        Assert.That(Assess(type, Row(sensitive, type, "Vemurafenib"), Row(resistance, type, "Vemurafenib")), Is.EqualTo(expected));
    }

    // Published case: 3A in another tumour type, 4 in the assessed type; the row of the assessed type is preferred.
    [Test]
    public void SameTherapy_RowOfAssessedTumorType_IsPreferredOverHigherLevel() => Assert.That(
        Assess(Type("NSCLC"), Row(Level.Level3A, Type("MEL"), "Vemurafenib"), Row(Level.Level4, Type("NSCLC"), "Vemurafenib")),
        Is.EqualTo("4: Vemurafenib"));

    // evidencesMatchingCancerType keeps only the resistance row when the sensitivity row is curated for the main type.
    [Test]
    public void SameTherapy_R2WithSensitivityOfBroaderTumorType_ReportsR2Only()
    {
        var main = MainType("Non-Small Cell Lung Cancer");

        Assert.That(Assess(Type("LUAD"), Row(Level.Level1, main, "Osimertinib"), Row(Level.R2, main, "Osimertinib")), Is.EqualTo("R2: Osimertinib"));
    }

    // getOnlyHighestLevelEvidences: sensitivity for the exact alteration wins over R1 for a broader one.
    [TestCase("Oncogenic Mutations", "", "1: DrugA", Description = "R1 only for the broader alteration")]
    [TestCase("V600E", "", "R1: DrugA", Description = "R1 for the same alteration")]
    [TestCase("V600E/K601E", "V600E", "R1: DrugA", Description = "R1 row falls under the sensitivity alteration")]
    public void SameTherapy_R1ForBroaderAlteration_LosesToExactSensitivity(string alteration, string broader, string expected)
    {
        var type = Type("MEL");
        var resistance = Row(Level.R1, type, "DrugA") with { Alterations = new[] { alteration }, BroaderAlterations = broader.Split('/') };

        Assert.That(Assess(type, Row(Level.Level1, type, "DrugA"), resistance), Is.EqualTo(expected));
        Assert.That(
            Text(AssessTumorTypeActionability("BRAF", "p.V600E", new[] { Row(Level.Level1, type, "DrugA"), resistance }, type)),
            Is.EqualTo(expected), "HGVS prefix");
    }

    [Test]
    public void SameTherapy_DrugOrderDoesNotMatterWhenMerging() => Assert.That(
        Assess(Type("MEL"), Row(Level.Level1, Type("MEL"), "Dabrafenib+Trametinib"), Row(Level.Level2, Type("MEL"), "Trametinib+Dabrafenib")),
        Is.EqualTo("1: Dabrafenib+Trametinib"));

    #endregion

    #region Tumour type matching and propagation

    [TestCase(Level.Level1, TumorForm.Solid, TumorForm.Solid, Level.Level3B)]
    [TestCase(Level.Level2, TumorForm.Solid, TumorForm.Solid, Level.Level3B)]
    [TestCase(Level.Level3A, TumorForm.Solid, TumorForm.Solid, Level.Level3B)]
    [TestCase(Level.Level4, TumorForm.Solid, TumorForm.Solid, Level.None)]
    [TestCase(Level.R1, TumorForm.Solid, TumorForm.Solid, Level.None)]
    [TestCase(Level.R2, TumorForm.Solid, TumorForm.Solid, Level.None)]
    [TestCase(Level.Level1, TumorForm.Solid, TumorForm.Liquid, Level.None)]
    [TestCase(Level.Level1, TumorForm.Liquid, TumorForm.Solid, Level.None)]
    [TestCase(Level.Level1, TumorForm.Liquid, TumorForm.Liquid, Level.None)]
    [TestCase(Level.Level1, TumorForm.Mixed, TumorForm.Mixed, Level.None)]
    [TestCase(Level.Level1, TumorForm.Unknown, TumorForm.Unknown, Level.None)]
    public void GetDefaultPropagationLevel_FollowsLevelUtils(Level level, TumorForm evidence, TumorForm tumor, Level expected) =>
        Assert.That(GetDefaultPropagationLevel(level, evidence, tumor), Is.EqualTo(expected));

    [TestCase("LUAD", "1: DrugA", Description = "descendant of the curated type")]
    [TestCase("SKCM", "3B: DrugA", Description = "another solid tumour")]
    [TestCase("CML", "", Description = "liquid tumour")]
    [TestCase("All Tumors", "", Description = "unknown tumour type")]
    public void Level1InNsclc_ByTumorType(string tumor, string expected) =>
        Assert.That(Assess(Type(tumor), Row(Level.Level1, MainType("Non-Small Cell Lung Cancer"), "DrugA")), Is.EqualTo(expected));

    [Test]
    public void ExcludedTumorType_NeitherMatchesNorPropagates()
    {
        var row = Row(Level.Level1, Tree.AllSolidTumors, "DrugA") with { ExcludedTumorTypes = new[] { MainType("Colorectal Cancer") } };

        Assert.Multiple(() =>
        {
            Assert.That(Assess(Type("COAD"), row with { SolidPropagationLevel = Level.Level3B }), Is.Empty);
            Assert.That(Assess(Type("LUAD"), row), Is.EqualTo("1: DrugA"));
        });
    }

    [Test]
    public void CuratedPropagationLevel_ReplacesDefault()
    {
        var row = Row(Level.Level1, Type("NSCLC"), "DrugA");

        Assert.Multiple(() =>
        {
            Assert.That(Assess(Type("MEL"), row with { SolidPropagationLevel = Level.None }), Is.Empty);
            Assert.That(Assess(Type("MEL"), row with { SolidPropagationLevel = Level.Level4 }), Is.EqualTo("4: DrugA"));
            Assert.That(Assess(Type("CML"), row with { LiquidPropagationLevel = Level.Level3B }), Is.EqualTo("3B: DrugA"));
            Assert.That(Assess(MainType("Soft Tissue Sarcoma"), row with { LiquidPropagationLevel = Level.Level4 }), Is.EqualTo("4: DrugA"), "mixed type uses the liquid level");
        });
    }

    // IndicatorUtilsTest: KRAS Q61K in Colorectal Cancer — highest sensitive 3B, highest resistance R1.
    [Test]
    public void SensitivityElsewhereAndResistanceHere_Gives3BAndR1()
    {
        var crc = MainType("Colorectal Cancer");
        var result = AssessTumorTypeActionability(
            "KRAS", "Q61K", new[] { Row(Level.Level1, Type("NSCLC"), "DrugA"), Row(Level.R1, crc, "Cetuximab") }, crc);

        Assert.Multiple(() =>
        {
            Assert.That(result.Assessment.HighestSensitiveLevel, Is.EqualTo(Level.Level3B));
            Assert.That(result.Assessment.HighestResistanceLevel, Is.EqualTo(Level.R1));
            Assert.That(result.Assessment.HighestCombinedLevel, Is.EqualTo(Level.R1));
            Assert.That(result.Therapies.Select(t => t.FdaLevel), Is.EqualTo(new[] { FdaEvidenceLevel.Level2, FdaEvidenceLevel.Level3 }));
        });
        Assert.That(Assess(Type("LUAD"), Row(Level.R1, crc, "Cetuximab"), Row(Level.R2, crc, "DrugA")), Is.Empty, "resistance is not propagated");
    }

    [Test]
    public void SeveralRowsAt3B_CuratedLevelThenMostFrequentTumorTypeDecides()
    {
        var mel2 = Row(Level.Level2, Type("MEL"), "DrugA");
        var nsclc1 = Row(Level.Level1, Type("NSCLC"), "DrugA");
        var sarcoma1 = Row(Level.Level1, Type("LIPO"), "DrugA");
        CuratedTherapyEvidence Source(params CuratedTherapyEvidence[] rows) =>
            AssessTumorTypeActionability("BRAF", "V600E", rows, Type("COAD")).Therapies.Single(t => t.Therapy.Name == "DrugA").Evidence;

        Assert.Multiple(() =>
        {
            Assert.That(Source(mel2, nsclc1), Is.SameAs(nsclc1), "Level 1 before Level 2");
            Assert.That(Source(nsclc1, sarcoma1), Is.SameAs(sarcoma1), "equal frequency: by name, Liposarcoma first");
            Assert.That(Source(nsclc1, sarcoma1, Row(Level.Level1, Type("NSCLC"), "DrugB")), Is.SameAs(nsclc1), "NSCLC occurs twice");
        });
    }

    [Test]
    public void WithoutTumorType_AllRowsKeepTheirLevel() => Assert.That(
        Assess(null, Row(Level.Level4, Type("MEL"), "DrugA"), Row(Level.R1, Type("COAD"), "DrugA"), Row(Level.Level1, Type("NSCLC"), "DrugA")),
        Is.EqualTo("R1: DrugA; 1: DrugA; 4: DrugA"));

    [Test]
    public void Therapies_OrderedByLevelPriorityAndName()
    {
        var type = Type("MEL");
        var row = new CuratedTherapyEvidence(Level.Level1, new[] { type },
            new CuratedTherapy("A"), new CuratedTherapy("C") { Priority = 2 }, new CuratedTherapy("D") { Priority = 1 });

        Assert.That(Assess(type, Row(Level.Level2, type, "0"), row, Row(Level.R2, type, "X")), Is.EqualTo("1: D; 1: C; 1: A; 2: 0; R2: X"));
    }

    // test_cancer_type_treatments_highest_level.tsv: KIT N505I, GIST — Imatinib; Sunitinib; Regorafenib; Ripretinib.
    [Test]
    public void KitInhibitors_KeepOncoKbOrder()
    {
        var type = Type("LIPO");
        var rows = new[] { Row(Level.Level1, type, "Ripretinib", "Regorafenib", "Sunitinib", "Imatinib") };

        Assert.That(
            Text(AssessTumorTypeActionability("KIT", "N505I", rows, type)),
            Is.EqualTo("1: Imatinib; 1: Sunitinib; 1: Regorafenib; 1: Ripretinib"));
    }

    [Test]
    public void AssessTumorTypeActionability_InvalidInput_Throws()
    {
        var type = Type("MEL");

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AssessTumorTypeActionability("G", "A", null!, type));
            Assert.Throws<ArgumentNullException>(() => Assess(type, (CuratedTherapyEvidence)null!));
            Assert.Throws<ArgumentException>(() => Assess(type, Row(Level.Level3B, type, "D")), "3B is not curated");
            Assert.Throws<ArgumentException>(() => Assess(type, Row(Level.Level1, type, "D") with { SolidPropagationLevel = Level.Level2 }));
            Assert.Throws<ArgumentException>(() => _ = new CuratedTherapy());
            Assert.Throws<ArgumentException>(() => _ = new CuratedTherapy("A", " "));
        });
    }

    // IndicatorUtils.processQuerySomatic, special case "KRAS wildtype": treatments and levels are removed unless the tumour
    // type belongs to the main type Colorectal Cancer. No published test; expectations derived from the source.
    [TestCase("KRAS", "Wildtype", "READ", "1: Cetuximab")]
    [TestCase("NRAS", "KRAS WILDTYPE", "M:Colorectal Cancer", "1: Cetuximab")]
    [TestCase("KRAS", "Wildtype", "MEL", "")]
    [TestCase("NRAS", "wildtype", "All Solid Tumors", "")]
    [TestCase("KRAS", "Wildtype", "ARMM", "", Description = "bowel, but main type Melanoma")]
    [TestCase("KRAS", "Wildtype", null, "", Description = "no tumour type")]
    [TestCase("HRAS", "Wildtype", "MEL", "3B: Cetuximab")]
    [TestCase("KRAS", "G12C", "MEL", "3B: Cetuximab")]
    public void AssessTumorTypeActionability_RasWildtype_OnlyInColorectalCancer(
        string gene, string alteration, string? tumorType, string expected)
    {
        var type = tumorType is null ? null : tumorType.StartsWith("M:", StringComparison.Ordinal) ? MainType(tumorType[2..]) : Type(tumorType);

        var result = AssessTumorTypeActionability(gene, alteration, new[] { Row(Level.Level1, MainType("Colorectal Cancer"), "Cetuximab") }, type);

        Assert.That(Text(result), Is.EqualTo(expected));
        Assert.That(result.Assessment.IsActionable, Is.EqualTo(expected.Length > 0));
    }

    #endregion

    #region FDA, diagnostic and prognostic levels

    // FdaAlterationUtils.convertToFdaLevel; test_fda.tsv: "Level 1, 2 should be mapped to FDA Level 2; 3, 4 to FDA Level 3".
    [TestCase(Level.Level1, FdaEvidenceLevel.Level2)]
    [TestCase(Level.Level2, FdaEvidenceLevel.Level2)]
    [TestCase(Level.R1, FdaEvidenceLevel.Level2)]
    [TestCase(Level.Level3A, FdaEvidenceLevel.Level3)]
    [TestCase(Level.Level3B, FdaEvidenceLevel.Level3)]
    [TestCase(Level.Level4, FdaEvidenceLevel.Level3)]
    [TestCase(Level.R2, FdaEvidenceLevel.Level3)]
    [TestCase(Level.None, FdaEvidenceLevel.None)]
    public void ToFdaEvidenceLevel_FollowsOncoKb(Level level, FdaEvidenceLevel expected) =>
        Assert.That(ToFdaEvidenceLevel(level), Is.EqualTo(expected));

    [Test]
    public void DiagnosticImplications_OnlyCoveringRows_HighestLevel()
    {
        CuratedImplication<OncoKbDiagnosticLevel> Dx(OncoKbDiagnosticLevel level, OncoTreeTumorType type) => new(level, new[] { type });
        var cml3 = Dx(OncoKbDiagnosticLevel.Dx3, Type("CML"));
        var mpn2 = Dx(OncoKbDiagnosticLevel.Dx2, MainType("Myeloproliferative Neoplasms"));
        var mel1 = Dx(OncoKbDiagnosticLevel.Dx1, Type("MEL"));
        var unleveled = Dx(OncoKbDiagnosticLevel.None, Type("CML"));

        var cml = AssessDiagnosticImplications(new[] { mpn2, mel1, cml3, unleveled }, Type("CML"));

        Assert.Multiple(() =>
        {
            Assert.That(cml.HighestLevel, Is.EqualTo(OncoKbDiagnosticLevel.Dx2), "Dx1 belongs to melanoma");
            Assert.That(cml.Implications, Is.EqualTo(new[] { cml3, mpn2 }), "most specific tumour type first");
            Assert.That(AssessDiagnosticImplications(new[] { mpn2, mel1 }, null).HighestLevel, Is.EqualTo(OncoKbDiagnosticLevel.Dx1));
            Assert.That(AssessDiagnosticImplications(new[] { mel1 }, Type("LUAD")).HighestLevel, Is.EqualTo(OncoKbDiagnosticLevel.None));
        });
    }

    [Test]
    public void PrognosticImplications_ExcludedTumorTypeIsIgnored()
    {
        var row = new CuratedImplication<OncoKbPrognosticLevel>(OncoKbPrognosticLevel.Px1, new[] { Tree.AllLiquidTumors })
        {
            ExcludedTumorTypes = new[] { Type("CML") }
        };
        var px3 = new CuratedImplication<OncoKbPrognosticLevel>(OncoKbPrognosticLevel.Px3, new[] { Type("CML") });

        Assert.Multiple(() =>
        {
            Assert.That(AssessPrognosticImplications(new[] { row, px3 }, Type("CMLBCRABL1")).HighestLevel, Is.EqualTo(OncoKbPrognosticLevel.Px3));
            Assert.That(AssessPrognosticImplications(new[] { row, px3 }, Type("MPN")).HighestLevel, Is.EqualTo(OncoKbPrognosticLevel.Px1));
        });
    }

    #endregion

    #region Sample level (oncokb-annotator process_clinical_data)

    [Test]
    public void AssessSampleActionability_CombinesVariants()
    {
        static ActionabilityAssessment Variant(string gene, string change, params TherapyAssociation[] associations) =>
            AssessActionability(new[] { new VariantActionabilityInput(gene, change, associations) })[0];
        var braf = Variant("BRAF", "V600E", new("Vemurafenib", Level.Level1), new("DrugX", Level.R2));
        var kras = Variant("KRAS", "G12D", new TherapyAssociation("Cetuximab", Level.R1), new("Unleveled", Level.None));
        var tp53 = Variant("TP53", "R175H");

        var sample = AssessSampleActionability(new AnnotatedSampleVariant[]
        {
            new(braf), new(braf), new(kras, OncoKbDiagnosticLevel.Dx3, OncoKbPrognosticLevel.Px2),
            new(tp53, OncoKbDiagnosticLevel.Dx2)
        });

        Assert.Multiple(() =>
        {
            Assert.That(sample.HighestLevel, Is.EqualTo(Level.R1));
            Assert.That(sample.HighestSensitiveLevel, Is.EqualTo(Level.Level1));
            Assert.That(sample.HighestResistanceLevel, Is.EqualTo(Level.R1));
            Assert.That(sample.HighestDiagnosticLevel, Is.EqualTo(OncoKbDiagnosticLevel.Dx2));
            Assert.That(sample.HighestPrognosticLevel, Is.EqualTo(OncoKbPrognosticLevel.Px2));
            Assert.That(sample.SensitiveVariantCount, Is.EqualTo(1), "a repeated variant counts once");
            Assert.That(sample.ResistanceVariantCount, Is.EqualTo(2));
            Assert.That(sample.DiagnosticVariantCount, Is.EqualTo(2));
            Assert.That(sample.PrognosticVariantCount, Is.EqualTo(1));
            Assert.That(sample.VariantCount, Is.EqualTo(4));
            Assert.That(sample.TherapiesByLevel.Keys, Is.EquivalentTo(new[] { Level.Level1, Level.R1, Level.R2 }));
            Assert.That(sample.TherapiesByLevel[Level.R1], Is.EqualTo(new[] { new SampleTherapy("Cetuximab", "KRAS G12D") }));
        });
    }

    // Expected values: output of the unmodified oncokb-annotator (77521cd2) process_clinical_data for the same tables,
    // tools/review/oracles/B25/action_annotator_sample_oracle.py, sample S1.
    [Test]
    public void AssessSampleActionability_VariantLists_MatchAnnotator()
    {
        static AnnotatedSampleVariant Variant(
            string gene, string change, Oncogenicity oncogenic, GermlinePathogenicity pathogenic, params TherapyAssociation[] therapies) =>
            new(AssessActionability(new[] { new VariantActionabilityInput(gene, change, therapies) })[0])
            {
                Oncogenicity = oncogenic,
                Pathogenicity = pathogenic
            };
        static AnnotatedSampleVariant Fusion(string geneA, string geneB, Oncogenicity oncogenic, params TherapyAssociation[] therapies) =>
            Variant(geneA, geneB, oncogenic, GermlinePathogenicity.Unknown, therapies) with { VariantName = GetStructuralVariantName(geneA, geneB) };
        const GermlinePathogenicity NoGermline = GermlinePathogenicity.Unknown;

        var sample = AssessSampleActionability(new[]
        {
            Variant("BRAF", "V600E", Oncogenicity.Oncogenic, NoGermline, new("DrugA", Level.Level1), new("DrugB", Level.Level1)),
            Variant("KRAS", "G12C", Oncogenicity.LikelyOncogenic, NoGermline, new TherapyAssociation("DrugC", Level.R1)),
            Variant("EGFR", "T790M", Oncogenicity.Resistance, NoGermline, new TherapyAssociation("DrugD", Level.R1)),
            Variant("TP53", "R175H", Oncogenicity.PredictedOncogenic, NoGermline),
            Variant("BRAF", "V600E", Oncogenicity.Oncogenic, NoGermline, new TherapyAssociation("DrugA", Level.Level1)),
            Variant("BRCA1", "E23fs", Oncogenicity.Unknown, GermlinePathogenicity.Pathogenic),
            Variant("BRCA2", "K3326*", Oncogenicity.LikelyNeutral, GermlinePathogenicity.LikelyBenign),
            Variant("ATM", "V2424G", Oncogenicity.Inconclusive, GermlinePathogenicity.LikelyPathogenic),
            Variant("MYC", "Amplification", Oncogenicity.Unknown, NoGermline),
            Fusion("EML4", "ALK", Oncogenicity.Oncogenic, new TherapyAssociation("DrugE", Level.Level1)),
            Fusion("EGFR", "EGFR", Oncogenicity.LikelyOncogenic, new TherapyAssociation("DrugF", Level.Level3B)),
            Fusion("egfr", "EGFR", Oncogenicity.LikelyOncogenic, new TherapyAssociation("DrugF", Level.Level3B))
        });

        Assert.Multiple(() =>
        {
            Assert.That(sample.OncogenicVariants, Is.EqualTo(new[]
            {
                "BRAF V600E", "KRAS G12C", "TP53 R175H", "BRAF V600E", "EML4-ALK fusion", "EGFR intragenic deletion", "egfr-EGFR fusion"
            }));
            Assert.That(sample.GermlinePathogenicVariants, Is.EqualTo(new[] { "BRCA1 E23fs", "ATM V2424G" }));
            Assert.That(sample.ResistanceVariants, Is.EqualTo(new[] { "EGFR T790M" }));
            Assert.That(sample.SensitiveVariantCount, Is.EqualTo(4));
            Assert.That(sample.ResistanceVariantCount, Is.EqualTo(2));
            Assert.That(sample.VariantCount, Is.EqualTo(12));
            Assert.That(sample.TherapiesByLevel[Level.Level3B], Is.EqualTo(new[]
            {
                new SampleTherapy("DrugF", "EGFR intragenic deletion"), new SampleTherapy("DrugF", "egfr-EGFR fusion")
            }));
        });
    }

    [Test]
    public void AssessSampleActionability_ReportedFusionName_IsUsedVerbatim()
    {
        // Annotator column FUSION; oracle sample S2: "KIF5B-RET", and one row that is both oncogenic and germline pathogenic.
        static ActionabilityAssessment None(string gene, string change) =>
            AssessActionability(new[] { new VariantActionabilityInput(gene, change, Array.Empty<TherapyAssociation>()) })[0];

        var sample = AssessSampleActionability(new AnnotatedSampleVariant[]
        {
            new(None("PTEN", "R130*")) { Oncogenicity = Oncogenicity.LikelyOncogenic, Pathogenicity = GermlinePathogenicity.LikelyPathogenic },
            new(None("RET", "")) { Oncogenicity = Oncogenicity.Oncogenic, VariantName = "KIF5B-RET" }
        });

        Assert.That(sample.OncogenicVariants, Is.EqualTo(new[] { "PTEN R130*", "KIF5B-RET" }));
        Assert.That(sample.GermlinePathogenicVariants, Is.EqualTo(new[] { "PTEN R130*" }));
        Assert.That(sample.ResistanceVariants, Is.Empty);
    }

    [TestCase(null, "ALK")]
    [TestCase("EML4", " ")]
    public void GetStructuralVariantName_MissingGene_Throws(string? geneA, string? geneB) =>
        Assert.Catch<ArgumentException>(() => GetStructuralVariantName(geneA!, geneB!));

    [Test]
    public void AssessSampleActionability_NoVariants_IsEmpty()
    {
        var sample = AssessSampleActionability(Array.Empty<AnnotatedSampleVariant>());

        Assert.That(sample.HighestLevel, Is.EqualTo(Level.None));
        Assert.That(sample.TherapiesByLevel, Is.Empty);
        Assert.Throws<ArgumentNullException>(() => AssessSampleActionability(null!));
    }

    #endregion
}
