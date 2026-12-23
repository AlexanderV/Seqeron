// ONCO-ACTION-001 — matching an alteration to curated alterations (OncoKB rules, audit A11)
// Evidence: docs/Evidence/ONCO-ACTION-001-Evidence.md   TestSpec: tests/TestSpecs/ONCO-ACTION-001.md
// Expected values: the published tests of oncokb/oncokb @d9ef663 — FindRelevantAlterationsTest,
// FindRelevantAlterationsIndependentTest, AlterationUtilsTest, HotspotUtilsTest — unless a test says otherwise.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_AlterationMatching_Tests
{
    #region Published table of relevant alterations

    // The published table runs against the licensed OncoKB database. Here each gene has the alterations its rows name; the
    // effects are those the table states or implies (O oncogenic, R resistance, N likely neutral, I inconclusive, V unknown
    // significance); KIT V654 is a hotspot, as the comment of its row says. ABL1, PIK3CA, MSH2 and SMARCB1 also have entries that must not be found.
    private static readonly Dictionary<string, string[]> PublishedCatalog = new()
    {
        ["MSH2"] = new[]
        {
            "Truncating Mutations"
        },
        ["BRAF"] = new[]
        {
            "Fusions", "L597", "O:L597P", "O:L597Q", "O:L597R", "O:L597S", "O:L597V", "Oncogenic Mutations",
            "Oncogenic Mutations {excluding V600}", "O:PAPSS1::BRAF Fusion", "V600", "V600 {excluding V600E; V600K}", "O:V600A",
            "O:V600D", "O:V600E", "O:V600G", "O:V600K", "O:V600L", "O:V600M", "O:V600R", "O:VK600EI"
        },
        ["SMARCB1"] = new[]
        {
            "Truncating Mutations"
        },
        ["EGFR"] = new[]
        {
            "729_761del", "762_823ins", "762_823ins {excluding A763_Y764insFQEA}", "O:A750_E758del", "O:A750_E758delinsP",
            "O:A750_I759delinsGN", "O:A763_Y764insFQEA", "O:A763insLQEA", "O:A767_S768insASV", "O:A767_V769dup",
            "O:C-terminal domain", "O:D770_N771insD", "O:D770_N771insG", "O:D770_N771insGF", "O:D770_N771insGL",
            "O:D770_N771insNPG", "O:D770_N771insSVD", "O:D770_N771insVDSVDNP", "O:D770_N771insY", "O:D770_P772dup",
            "O:D770delinsGY", "O:E746_A750del", "O:E746_A750delinsQ", "O:E746_S752delinsA", "O:E746_S752delinsI",
            "O:E746_S752delinsV", "O:E746_T751delinsA", "O:E746_T751delinsL", "O:E746_T751delinsVA", "O:K745_A750del",
            "O:Kinase Domain Duplication", "O:L747_A750del", "O:L747_A750delinsP", "O:L747_E749del", "O:L747_K754delinsATSPE",
            "O:L747_P753del", "O:L747_P753delinsS", "O:L747_S752del", "O:L747_T751del", "O:L747_T751delinsP",
            "Oncogenic Mutations", "O:S768I", "S768T", "O:S768_D770dup", "O:S768_V769insSVD", "O:S768_V769insVAS", "O:V769L",
            "V769M", "O:V769_D770insASV", "O:V769_D770insGVV", "O:Y764_D770dup", "O:vII", "O:vIII", "O:vIV"
        },
        ["ALK"] = new[]
        {
            "R:G1202R", "Oncogenic Mutations"
        },
        ["FLT3"] = new[]
        {
            "R:N676D", "N676K", "N676S", "Oncogenic Mutations"
        },
        ["ABL1"] = new[]
        {
            "BCR::ABL1 Fusion", "Fusions", "T315", "T315A", "T315I"
        },
        ["PIK3R1"] = new[]
        {
            "KCTD16::PIK3R1 Fusion", "Truncating Mutations"
        },
        ["TP53"] = new[]
        {
            "Oncogenic Mutations", "O:Truncating Mutations"
        },
        ["MET"] = new[]
        {
            "O:963_1010splice", "O:981_1028splice", "Oncogenic Mutations", "O:X1010_splice"
        },
        ["MAP2K4"] = new[]
        {
            "Deletion", "R304*", "Truncating Mutations"
        },
        ["NF1"] = new[]
        {
            "O:1_2772trunc", "Oncogenic Mutations"
        },
        ["FGFR3"] = new[]
        {
            "O:*807Rext*141", "O:*807Wext*101", "Oncogenic Mutations"
        },
        ["RNF43"] = new[]
        {
            "N:G659fs*41", "Truncating Mutations"
        },
        ["MED12"] = new[]
        {
            "34_68del", "34_68mis", "O:G44D", "O:G44S", "O:Truncating Mutations"
        },
        ["NOTCH1"] = new[]
        {
            "O:2375_2555trunc", "Oncogenic Mutations", "O:Q2405Rfs*17"
        },
        ["CALR"] = new[]
        {
            "O:309_417trunc", "Oncogenic Mutations"
        },
        ["PDGFRA"] = new[]
        {
            "814_852mis", "O:D842H", "O:D842I", "O:D842N", "O:D842V", "O:D842Y", "O:D842_I843delinsIM", "Oncogenic Mutations"
        },
        ["MAP2K1"] = new[]
        {
            "O:E41_F53del", "O:E41_L54del", "O:E51_Q58del", "O:F53_Q58del", "O:F53_Q58delinsL", "O:L42_K57del",
            "Oncogenic Mutations"
        },
        ["KIT"] = new[]
        {
            "O:Amplification", "I669_T670delinsMI", "K509Nfs*2", "Oncogenic Mutations", "O:T670I", "V654A"
        },
        ["PIK3CA"] = new[]
        {
            "Truncating Mutations"
        },
        ["BRCA2"] = new[]
        {
            "O:Deletion", "E3002D", "O:E3002K", "V:L2106I", "L2106P", "Oncogenic Mutations", "I:R2659G",
            "O:Truncating Mutations", "Variants of Unknown Significance", "N:Y3035C"
        }
    };

    [TestCase("MSH2", "", "")]
    [TestCase("BRAF", "V600E", "V600E, V600A, V600D, V600G, V600K, V600L, V600M, V600R, VK600EI, V600, Oncogenic Mutations")]
    [TestCase("SMARCB1", "R374Q", "")]
    [TestCase("EGFR", "S768I", "S768I, S768T, Oncogenic Mutations")]
    [TestCase("EGFR", "S768_V769delinsIL", "S768I, V769L, S768T, V769M, Oncogenic Mutations")]
    [TestCase("ALK", "G1202R", "G1202R, Oncogenic Mutations")]
    [TestCase("FLT3", "N676D", "N676D, N676K, N676S, Oncogenic Mutations")]
    [TestCase("ALK", "G1202E", "G1202R")]
    [TestCase("BRAF", "PAPSS1::BRAF Fusion",
        "PAPSS1::BRAF Fusion, Fusions, Oncogenic Mutations, Oncogenic Mutations {excluding V600}")]
    [TestCase("BRAF", "PAPSS1-BRAF Fusion",
        "PAPSS1::BRAF Fusion, Fusions, Oncogenic Mutations, Oncogenic Mutations {excluding V600}")]
    [TestCase("BRAF", "V600R",
        "V600R, V600A, V600D, V600E, V600G, V600K, V600L, V600M, VK600EI, V600, Oncogenic Mutations, " +
        "V600 {excluding V600E; V600K}")]
    [TestCase("BRAF", "L597S",
        "L597S, L597P, L597Q, L597R, L597V, L597, Oncogenic Mutations, Oncogenic Mutations {excluding V600}")]
    [TestCase("EGFR", "Y764_D770dup",
        "Y764_D770dup, 762_823ins, A767_V769dup, S768_D770dup, A767_S768insASV, S768_V769insSVD, S768_V769insVAS, " +
        "V769_D770insASV, V769_D770insGVV, D770delinsGY, A763_Y764insFQEA, D770_N771insD, D770_N771insG, " +
        "D770_N771insGF, D770_N771insGL, D770_N771insNPG, D770_N771insSVD, D770_N771insVDSVDNP, D770_N771insY, " +
        "D770_P772dup, Oncogenic Mutations, 762_823ins {excluding A763_Y764insFQEA}")]
    [TestCase("EGFR", "A763_Y764insFQEA", "A763_Y764insFQEA, 762_823ins, A763insLQEA, Y764_D770dup, Oncogenic Mutations")]
    [TestCase("ABL1", "ABL1::BCR fusion", "BCR::ABL1 Fusion, Fusions")]
    [TestCase("ABL1", "BCR::ABL1 fusion", "BCR::ABL1 Fusion, Fusions")]
    [TestCase("ABL1", "ABL1-BCR fusion", "BCR::ABL1 Fusion, Fusions")]
    [TestCase("ABL1", "BCR-ABL1 fusion", "BCR::ABL1 Fusion, Fusions")]
    [TestCase("PIK3R1", "KCTD16::PIK3R1 fusion", "KCTD16::PIK3R1 Fusion, Truncating Mutations")]
    [TestCase("TP53", "X33_splice", "Truncating Mutations, Oncogenic Mutations")]
    [TestCase("MET", "X1010_splice", "X1010_splice, 963_1010splice, 981_1028splice, Oncogenic Mutations")]
    [TestCase("MET", "X1010splice", "X1010_splice, 963_1010splice, 981_1028splice, Oncogenic Mutations")]
    [TestCase("MAP2K4", "R304*", "R304*, Truncating Mutations")]
    [TestCase("NF1", "L1340_Q1341delinsF*", "1_2772trunc, Oncogenic Mutations")]
    [TestCase("FGFR3", "*807Wext*101", "*807Wext*101, *807Rext*141, Oncogenic Mutations")]
    [TestCase("EGFR", "E746_A750del",
        "E746_A750del, E746_A750delinsQ, E746_T751delinsA, E746_T751delinsL, E746_T751delinsVA, K745_A750del, " +
        "E746_S752delinsA, E746_S752delinsI, E746_S752delinsV, 729_761del, L747_A750del, L747_A750delinsP, " +
        "L747_T751del, L747_T751delinsP, L747_S752del, L747_P753del, L747_P753delinsS, L747_K754delinsATSPE, " +
        "L747_E749del, A750_E758del, A750_E758delinsP, A750_I759delinsGN, Oncogenic Mutations")]
    [TestCase("EGFR", "E746_A750delinsQ",
        "E746_A750delinsQ, E746_A750del, E746_T751delinsA, E746_T751delinsL, E746_T751delinsVA, K745_A750del, " +
        "E746_S752delinsA, E746_S752delinsI, E746_S752delinsV, 729_761del, L747_A750del, L747_A750delinsP, " +
        "L747_T751del, L747_T751delinsP, L747_S752del, L747_P753del, L747_P753delinsS, L747_K754delinsATSPE, " +
        "L747_E749del, A750_E758del, A750_E758delinsP, A750_I759delinsGN, Oncogenic Mutations")]
    [TestCase("RNF43", "G659Vfs*41", "G659fs*41")]
    [TestCase("RNF43", "G700fs*41", "Truncating Mutations")]
    [TestCase("RNF43", "*700fs*41", "")]
    [TestCase("RNF43", "*700fs*?", "")]
    [TestCase("EGFR", "vIII", "vIII, Oncogenic Mutations")]
    [TestCase("EGFR", "CTD", "C-terminal domain, Oncogenic Mutations")]
    [TestCase("EGFR", "vIV", "vIV, C-terminal domain, Oncogenic Mutations")]
    [TestCase("EGFR", "vIVa", "C-terminal domain, Oncogenic Mutations")]
    [TestCase("EGFR", "vIVb", "C-terminal domain, Oncogenic Mutations")]
    [TestCase("EGFR", "vIVc", "C-terminal domain, Oncogenic Mutations")]
    [TestCase("MED12", "G44S", "G44S, G44D, 34_68mis")]
    [TestCase("MED12", "G44D", "G44D, G44S, 34_68mis")]
    [TestCase("MED12", "G44*", "Truncating Mutations")]
    [TestCase("MED12", "38_40del", "34_68del")]
    [TestCase("NOTCH1", "Q2405Rfs*17", "Q2405Rfs*17, 2375_2555trunc, Oncogenic Mutations")]
    [TestCase("CALR", "K385Nfs*47", "309_417trunc, Oncogenic Mutations")]
    [TestCase("PDGFRA", "D842I", "D842I, D842H, D842N, D842Y, D842_I843delinsIM, 814_852mis, Oncogenic Mutations")]
    [TestCase("PDGFRA", "D842V", "D842V, D842H, D842I, D842N, D842Y, D842_I843delinsIM, 814_852mis, Oncogenic Mutations")]
    [TestCase("MAP2K1", "E41_F53del",
        "E41_F53del, E41_L54del, L42_K57del, E51_Q58del, F53_Q58del, F53_Q58delinsL, Oncogenic Mutations")]
    [TestCase("KIT", "K509Nfs*2", "K509Nfs*2")]
    [TestCase("MED12", "Q1836Lfs*57", "Truncating Mutations")]
    [TestCase("PIK3CA", "*1069Ffs*5", "")]
    [TestCase("MED12", "A34*", "Truncating Mutations")]
    [TestCase("BRCA2", "Deletion", "Deletion, Oncogenic Mutations")]
    [TestCase("MAP2K4", "Deletion", "Deletion")]
    [TestCase("EGFR", "KDD", "Kinase Domain Duplication, Oncogenic Mutations")]
    [TestCase("EGFR", "Kinase Domain Duplication", "Kinase Domain Duplication, Oncogenic Mutations")]
    [TestCase("EGFR", "C-terminal domain", "C-terminal domain, Oncogenic Mutations")]
    [TestCase("EGFR", "vII", "vII, Oncogenic Mutations")]
    [TestCase("ABL1", "T315I", "T315I")]
    [TestCase("KIT", "V654G", "V654A, Oncogenic Mutations")]
    [TestCase("KIT", "T670A", "T670I, I669_T670delinsMI, Oncogenic Mutations")]
    [TestCase("KIT", "Amplification", "Amplification")]
    [TestCase("BRAF", "A600E", "")]
    [TestCase("BRCA2", "L2106I", "L2106I, L2106P, Variants of Unknown Significance")]
    [TestCase("BRCA2", "R2659G", "R2659G")]
    [TestCase("BRCA2", "E3002K", "E3002K, E3002D, Oncogenic Mutations")]
    [TestCase("BRCA2", "Y3035C", "Y3035C")]
    [TestCase("BRCA2", "E790*", "Truncating Mutations, Oncogenic Mutations")]
    [TestCase("BRCA2", "E10000A", "Variants of Unknown Significance")]
    public void MatchAlteration_PublishedTable(string gene, string alteration, string expected)
    {
        var curated = Curate(gene, PublishedCatalog[gene]);
        var match = Match(gene == "KIT" ? curated with { Hotspots = new[] { Residue("V654") } } : curated, alteration);

        // As in the published test, entries with an exclusion clause are listed last.
        var names = match.Relevant.Select(c => c.Alteration.Alteration).ToArray();
        var listed = names.Where(n => !n.Contains("exclud")).Concat(names.Where(n => n.Contains("exclud")));
        Assert.That(string.Join(", ", listed), Is.EqualTo(expected));
    }

    private static CuratedGene Curate(string gene, params string[] entries) => new(gene, entries.Select(e => Entry(gene, e)).ToArray());

    private static CuratedAlteration Entry(string gene, string entry)
    {
        bool hasEffect = entry.Length > 1 && entry[1] == ':' && "ORNIV".Contains(entry[0]);
        return new CuratedAlteration(ParseProteinAlteration(gene, hasEffect ? entry[2..] : entry))
        {
            Oncogenicity = !hasEffect ? null : entry[0] switch
            {
                'O' => Oncogenicity.Oncogenic,
                'R' => Oncogenicity.Resistance,
                'N' => Oncogenicity.LikelyNeutral,
                'I' => Oncogenicity.Inconclusive,
                _ => null
            },
            IsUnknownSignificance = hasEffect && entry[0] == 'V'
        };
    }

    private static AlterationMatch Match(CuratedGene gene, string alteration, string? consequence = null) =>
        MatchAlteration(ParseProteinAlteration(gene.Symbol, alteration, consequence: consequence), gene);

    private static string Names(IEnumerable<CuratedAlteration> entries) =>
        string.Join(", ", entries.Select(c => c.Alteration.Alteration));

    #endregion

    #region Exact matches (FindRelevantAlterationsIndependentTest, AlterationUtilsTest)

    [Test]
    public void MatchAlteration_UsesTheEntriesOfTheAssembly()
    {
        var v600E = ParseProteinAlteration("BRAF", "V600E");
        var grch37 = new CuratedAlteration(v600E) { ReferenceGenomes = new[] { ReferenceGenome.GRCh37 } };
        var only37 = new CuratedGene("BRAF", new[] { grch37 });

        Assert.That(MatchAlteration(v600E, only37, ReferenceGenome.GRCh37).Relevant, Has.Count.EqualTo(1));
        Assert.That(MatchAlteration(v600E, only37, ReferenceGenome.GRCh38).Relevant, Is.Empty);
        Assert.That(
            MatchAlteration(v600E, only37 with { Alterations = new[] { grch37, new CuratedAlteration(v600E) } }, ReferenceGenome.GRCh38).Relevant,
            Has.Count.EqualTo(1));
    }

    [Test]
    public void MatchAlteration_SeparatesGermlineAndSomaticEntries()
    {
        var alteration = ParseProteinAlteration("BRCA2", "E3002K");
        var gene = new CuratedGene("BRCA2", new[] { new CuratedAlteration(alteration) { IsGermline = true } });

        Assert.That(MatchAlteration(alteration, gene).Matched, Is.Null);
        Assert.That(MatchAlteration(alteration, gene, isGermline: true).Matched, Is.Not.Null);
    }

    [TestCase("splice_region_variant", 1)]
    [TestCase("splice_donor_variant", 1)]
    [TestCase("missense_mutation", 0)]
    public void MatchAlteration_RequiresARelatedConsequence(string consequence, int expected) =>
        Assert.That(Match(Curate("MET", "X1010_splice"), "X1010_splice", consequence).Relevant, Has.Count.EqualTo(expected));

    [Test]
    public void MatchAlteration_SameNameOtherConsequence_FallsBackToTheConsequence()
    {
        var gene = Curate("PIK3R1", "W583del", "Truncating Mutations");

        Assert.That(Names(Match(gene, "W583del", "splice_region_variant").Relevant), Is.EqualTo("Truncating Mutations"));
        Assert.That(Names(Match(gene, "W583del").Relevant), Is.EqualTo("W583del"));
    }

    [TestCase("V105_R108delVGNR", "V105_R108del")]
    [TestCase("V105_R108del", "V105_R108delVGNR")]
    public void MatchAlteration_DeletionWithOrWithoutResidues(string curated, string alteration)
    {
        var match = Match(Curate("PIK3CA", curated), alteration);

        Assert.That(match.Matched!.Alteration.Alteration, Is.EqualTo(curated));
        Assert.That(match.Relevant, Has.Count.EqualTo(1));
    }

    // testGetRevertFusions; the last row (swapped entry also curated) follows AlterationUtils.getAlterations.
    [TestCase("BRAF::MKRN1 Fusion", "", "BRAF::MKRN1 Fusion")]
    [TestCase("BRAF::MKRN1 Fusion", "MKRN1::BRAF Fusion", "MKRN1::BRAF Fusion")]
    [TestCase("BRAF-MKRN1 fusion", "MKRN1::BRAF Fusion", "MKRN1::BRAF Fusion")]
    [TestCase("BRAF::MKRN1", "MKRN1::BRAF", "MKRN1::BRAF")]
    [TestCase("BRAF::MKRN1 Fusion", "BRAF::MKRN1 Fusion|MKRN1::BRAF Fusion", "BRAF::MKRN1 Fusion, MKRN1::BRAF Fusion")]
    public void MatchAlteration_FusionWithSwappedPartners(string alteration, string curated, string expected)
    {
        var entries = curated.Split('|', StringSplitOptions.RemoveEmptyEntries);
        var names = Names(Match(Curate("BRAF", entries), alteration).Relevant);

        Assert.That(names, Is.EqualTo(entries.Length == 0 ? string.Empty : expected));
    }

    #endregion

    #region Exclusion clauses (testGetRelevantAlterationsForExclusion, testGetRelevantAlterationsWhenAltHasExclusion)

    [TestCase("V600E", "V600E, V600K, V600_V601delinsEB, V600")]
    [TestCase("V600K", "V600K, V600E, V600_V601delinsEB, V600_V601delinsEB {excluding V600E}, V600, V600 {excluding V600E}")]
    public void MatchAlteration_ExcludedAlterations(string alteration, string expected)
    {
        var gene = Curate(
            "BRAF", "V600E", "V600K", "V600", "V600 {excluding V600E}", "V600_V601delinsEB",
            "V600_V601delinsEB {excluding V600E}", "V600_V601delinsEB {excluding V600}");

        Assert.That(Names(Match(gene, alteration).Relevant), Is.EqualTo(expected));
    }

    [TestCase("AKAP9::BRAF Fusion", "AKAP9::BRAF Fusion, Fusions")]
    [TestCase("AGAP3::BRAF Fusion", "AGAP3::BRAF Fusion, Fusions {excluding AKAP9::BRAF Fusion; FAM131B::BRAF Fusion}, Fusions")]
    [TestCase("FAM131B::BRAF Fusion", "FAM131B::BRAF Fusion, Fusions")]
    public void MatchAlteration_ExcludedFusions(string alteration, string expected)
    {
        var gene = Curate(
            "BRAF", "AKAP9::BRAF Fusion", "AGAP3::BRAF Fusion", "FAM131B::BRAF Fusion", "Fusions",
            "Fusions {excluding AKAP9::BRAF Fusion; FAM131B::BRAF Fusion}");

        Assert.That(Names(Match(gene, alteration).Relevant), Is.EqualTo(expected));
    }

    [TestCase("AKAP9::BRAF Fusion")]
    [TestCase("Fusions {excluding AKAP9::BRAF Fusion}")]
    public void MatchAlteration_AlterationWithClause(string alteration)
    {
        var gene = Curate("BRAF", "AKAP9::BRAF Fusion", "Fusions {excluding AKAP9::BRAF Fusion}");

        Assert.That(Names(Match(gene, alteration).Relevant), Is.EqualTo(alteration));
    }

    #endregion

    #region Alternative alleles (testRemoveAlternativeAllele, testGetMissenseProteinChangesFromComplexProteinChange)

    [TestCase("V600E", "V600G|Oncogenic Mutations", "Oncogenic Mutations")]
    [TestCase("V600E", "V600G|V600E", "V600E")]
    [TestCase("V600E", "V600G|Oncogenic Mutations|V600E", "Oncogenic Mutations, V600E")]
    [TestCase("V600E", "V600_V601delinsEK", "V600_V601delinsEK")]
    [TestCase("V600E", "V599_V600delinsKE", "V599_V600delinsKE")]
    [TestCase("V600E", "V599_V600delinsKK", "")]
    [TestCase("V600E", "VK600EI", "VK600EI")]
    [TestCase("V600K", "VK600EI", "")]
    [TestCase("V599_V600delinsKE", "V600E", "V600E")]
    [TestCase("V599_V600delinsKE", "V600E|V600R|Oncogenic Mutations", "V600E, Oncogenic Mutations")]
    [TestCase("V599_V600delinsKE", "V600E|V600", "V600E, V600")]
    [TestCase("V599_V600delinsKE", "V600E|V600|VK600EI", "V600E, V600, VK600EI")]
    public void WithoutAlternativeAlleles_MatchesPublishedTest(string alteration, string relevant, string expected)
    {
        var entries = Curate("BRAF", relevant.Split('|')).Alterations;

        Assert.That(Names(WithoutAlternativeAlleles(ParseProteinAlteration("BRAF", alteration), entries)), Is.EqualTo(expected));
    }

    [TestCase("S768_V769delinsIL", "768I, 769L")]
    [TestCase("SV768IL", "S768I, V769L")]
    [TestCase("S768_V769delinsILA", "")]
    [TestCase("SV768ILA", "")]
    [TestCase("S768_V769delinsI", "")]
    [TestCase("SV768I", "")]
    public void SplitIntoSubstitutions_MatchesPublishedTest(string alteration, string expected) =>
        Assert.That(
            string.Join(", ", SplitIntoSubstitutions(ParseProteinAlteration("EGFR", alteration)).Select(s => s.Alteration)),
            Is.EqualTo(expected));

    [Test]
    public void FindOverlapping_SortsByOverlapThenLength()
    {
        // testSortAlterationsByTheRange: 8-8 before 8-9 before 0-10 for the search 8-8.
        var entries = Curate("GENE", "0_10mis", "8_9mis", "A8C").Alterations;

        Assert.That(Names(FindOverlapping(entries, "missense_variant", 8, 8)), Is.EqualTo("A8C, 8_9mis, 0_10mis"));
    }

    [TestCase("D842I", "")]
    [TestCase("D842V", "D842I")]
    public void MatchAlteration_PdgfraD842V_IsNoAlternativeAllele(string alteration, string expected) =>
        Assert.That(
            Names(Match(Curate("PDGFRA", "O:D842V", "D842I"), alteration).AlternativeAlleles), Is.EqualTo(expected));

    #endregion

    #region Hotspots (HotspotUtilsTest, rows of hotspots_v2_and_3d.txt)

    private static readonly Dictionary<string, CancerHotspot[]> Hotspots = new()
    {
        ["AKT1"] = new[] { Residue("E17"), Residue("L52"), Residue("Q79"), Residue("W80"), Residue("E40"), Indel("65-77") },
        ["BRAF"] = new[] { Residue("V600"), Residue("L485"), Splice("X327"), Indel("592-604"), Indel("486-494") },
        ["EGFR"] = new[] { Residue("L747"), Residue("E709"), Indel("745-759"), Indel("764-774"), Indel("709-710") },
        ["MET"] = new[] { Splice("X1010"), Residue("D1010") },
        ["TP53"] = new[] { Splice("X307"), Splice("X331") },
        ["MYD88"] = new[] { Residue("M232") },
        ["ANKRD11"] = new[] { Residue("K369") },
        ["PIK3CA"] = new[] { Residue("H1047"), Residue("G1049"), Indel("110-114") },
        ["PIK3R1"] = new[] { Indel("439-470") }
    };

    private static CancerHotspot Residue(string residue) => new(residue, CancerHotspotType.SingleResidue);

    private static CancerHotspot Indel(string residues) => new(residues, CancerHotspotType.InFrameIndel);

    private static CancerHotspot Splice(string residue) => new(residue, CancerHotspotType.SpliceSite);

    [TestCase("AKT1", "E17K", true)]
    [TestCase("AKT1", "E17*", false)]
    [TestCase("AKT1", "P68_C77dup", true)]
    [TestCase("AKT1", "P65_C77dup", true)]
    [TestCase("AKT1", "P60_C65dup", true)]
    [TestCase("AKT1", "P60_C80dup", true)]
    [TestCase("AKT1", "P76_C80dup", true)]
    [TestCase("AKT1", "P76_C80delinsS", true)]
    [TestCase("AKT1", "P76_C77delinsSFG", true)]
    [TestCase("EGFR", "L747Rfs*13", false)]
    [TestCase("MET", "X1010splice", true)]
    [TestCase("PIK3CA", "979_1068mis", false)]
    [TestCase("TP53", "A307_L308insASFLS", false)]
    [TestCase("BRAF", "V600", true)]
    [TestCase("BRAF", "T599", false)]
    [TestCase("BRAF", "V600E", true)]
    [TestCase("BRAF", "A600E", false)]
    [TestCase("BRAF", "L485_P490del", true)]
    [TestCase("EGFR", "745_759del", true)]
    [TestCase("EGFR", "745_759ins", true)]
    [TestCase("EGFR", "746_759del", true)]
    [TestCase("EGFR", "746_759ins", true)]
    [TestCase("EGFR", "744_759del", false)]
    [TestCase("EGFR", "744_759ins", false)]
    [TestCase("PIK3R1", "K459del", true)]
    [TestCase("BRAF", "Amplification", false)]
    public void IsCancerHotspot_MatchesPublishedTest(string gene, string alteration, bool expected) =>
        Assert.That(IsCancerHotspot(ParseProteinAlteration(gene, alteration), Hotspots[gene]), Is.EqualTo(expected));

    [TestCase("BRAF", "V600E", true)]
    [TestCase("ANKRD11", "K369R", true)]
    [TestCase("MYD88", "M232T", false)]
    public void IsCancerHotspot_OnGrch38(string gene, string alteration, bool expected)
    {
        var parsed = ParseProteinAlteration(gene, alteration);

        Assert.That(IsCancerHotspot(parsed, Hotspots[gene], ReferenceGenome.GRCh37), Is.True);
        Assert.That(IsCancerHotspot(parsed, Hotspots[gene], ReferenceGenome.GRCh38), Is.EqualTo(expected));
    }

    [Test]
    public void CancerHotspot_WithoutPosition_Throws() =>
        Assert.Throws<ArgumentException>(() => new CancerHotspot("abc", CancerHotspotType.SingleResidue));

    #endregion

    // The rest has no published test without the database: the expectations are derived by hand from the source named.

    #region Inferred effect (IndicatorUtils.getOncogenicity, getPathogenicity and the hotspot rules of processQuery)

    [TestCase("O:V600E", "V600E", Oncogenicity.Oncogenic)] // curated
    [TestCase("N:V600E|O:V600K", "V600E", Oncogenicity.LikelyNeutral)] // curated wins over the allele
    [TestCase("O:V600K", "V600E", Oncogenicity.LikelyOncogenic)] // an allele gives at most likely oncogenic
    [TestCase("R:V600K", "V600E", Oncogenicity.Unknown)] // resistance is not taken over from an allele
    [TestCase("O:598_602mis", "V600E", Oncogenicity.Oncogenic)] // another relevant entry
    [TestCase("I:598_602mis|N:590_610mis", "V600E", Oncogenicity.LikelyNeutral)] // the highest rank
    [TestCase("V:V600E|O:V600K", "V600E", Oncogenicity.LikelyOncogenic)] // a VUS takes the effect of an allele
    [TestCase("O:Amplification", "Gain", Oncogenicity.Oncogenic)]
    [TestCase("V600K", "V600E", Oncogenicity.Unknown)]
    [TestCase("V600K", "Oncogenic Mutations", Oncogenicity.Oncogenic)]
    public void MatchAlteration_InfersTheEffect(string curated, string alteration, Oncogenicity expected) =>
        Assert.That(Match(Curate("BRAF", curated.Split('|')), alteration).Oncogenicity, Is.EqualTo(expected));

    [Test]
    public void MatchAlteration_OnHotspot()
    {
        static AlterationMatch OnHotspot(params string[] curated) =>
            Match(Curate("BRAF", curated) with { Hotspots = new[] { Residue("V600") } }, "V600E");

        Assert.Multiple(() =>
        {
            var uncurated = OnHotspot("Oncogenic Mutations");
            Assert.That(uncurated.IsHotspot, Is.True);
            Assert.That(uncurated.Oncogenicity, Is.EqualTo(Oncogenicity.LikelyOncogenic));
            Assert.That(Names(uncurated.Relevant), Is.EqualTo("Oncogenic Mutations"));

            // An uncurated variant is capped, a curated one is not; an assessed neutral effect stays.
            Assert.That(OnHotspot("O:598_602mis").Oncogenicity, Is.EqualTo(Oncogenicity.LikelyOncogenic));
            Assert.That(OnHotspot("O:V600E").Oncogenicity, Is.EqualTo(Oncogenicity.Oncogenic));
            Assert.That(OnHotspot("N:V600E").Oncogenicity, Is.EqualTo(Oncogenicity.LikelyNeutral));
        });
    }

    [Test]
    public void MatchAlteration_CuratedUnknownOnHotspot_IsLikelyOncogenic()
    {
        var gene = new CuratedGene("BRAF", new[]
        {
            new CuratedAlteration(ParseProteinAlteration("BRAF", "V600E")) { Oncogenicity = Oncogenicity.Unknown },
            Entry("BRAF", "Oncogenic Mutations")
        });

        Assert.That(Match(gene, "V600E").Oncogenicity, Is.EqualTo(Oncogenicity.Unknown));
        Assert.That(Names(Match(gene, "V600E").Relevant), Is.EqualTo("V600E"));

        var onHotspot = Match(gene with { Hotspots = new[] { Residue("V600") } }, "V600E");
        Assert.That(onHotspot.Oncogenicity, Is.EqualTo(Oncogenicity.LikelyOncogenic));
        Assert.That(Names(onHotspot.Relevant), Is.EqualTo("V600E, Oncogenic Mutations"));
    }

    [Test]
    public void MatchAlteration_Pathogenicity()
    {
        static CuratedAlteration Germline(string alteration, GermlinePathogenicity? pathogenicity) =>
            new(ParseProteinAlteration("BRCA2", alteration)) { IsGermline = true, Pathogenicity = pathogenicity };
        var gene = new CuratedGene("BRCA2", new[]
        {
            Germline("Truncating Mutations", GermlinePathogenicity.LikelyPathogenic),
            Germline("Pathogenic Variants", null),
            Germline("E3002K", GermlinePathogenicity.Benign)
        });

        var truncating = MatchAlteration(ParseProteinAlteration("BRCA2", "E790*"), gene, isGermline: true);
        var benign = MatchAlteration(ParseProteinAlteration("BRCA2", "E3002K"), gene, isGermline: true);
        Assert.Multiple(() =>
        {
            Assert.That(truncating.Pathogenicity, Is.EqualTo(GermlinePathogenicity.LikelyPathogenic));
            Assert.That(Names(truncating.Relevant), Is.EqualTo("Truncating Mutations, Pathogenic Variants"));
            Assert.That(benign.Pathogenicity, Is.EqualTo(GermlinePathogenicity.Benign));
            Assert.That(Names(benign.Relevant), Is.EqualTo("E3002K"));
        });
    }

    #endregion

    #region Effect on the protein function (IndicatorUtils.getMutationEffect)

    // Entries "name=effect"; without "=" nothing is curated, "=VUS" is an entry of the list of unknown significance.
    private static CuratedGene WithEffects(string gene, string entries) => new(gene, entries.Split('|').Select(entry =>
    {
        var parts = entry.Split('=');
        bool isVus = parts.Length > 1 && parts[1] == "VUS";
        return new CuratedAlteration(ParseProteinAlteration(gene, parts[0]))
        {
            FunctionEffect = parts.Length > 1 && !isVus ? Enum.Parse<ProteinFunctionEffect>(parts[1]) : null,
            IsUnknownSignificance = isVus
        };
    }).ToArray());

    // MainUtilsTest.testSetToAlternativeAlleleMutationEffect: what one alternative allele passes on.
    [TestCase("Neutral", ProteinFunctionEffect.Unknown)]
    [TestCase("LikelyNeutral", ProteinFunctionEffect.Unknown)]
    [TestCase("Inconclusive", ProteinFunctionEffect.Unknown)]
    [TestCase("GainOfFunction", ProteinFunctionEffect.LikelyGainOfFunction)]
    [TestCase("LikelyGainOfFunction", ProteinFunctionEffect.LikelyGainOfFunction)]
    [TestCase("LossOfFunction", ProteinFunctionEffect.LikelyLossOfFunction)] // same rule, not in the published test
    [TestCase("SwitchOfFunction", ProteinFunctionEffect.LikelySwitchOfFunction)]
    [TestCase("Unknown", ProteinFunctionEffect.Unknown)] // declared: the reference fails here
    public void MatchAlteration_FunctionEffect_OfOneAllele(string effect, ProteinFunctionEffect expected) =>
        Assert.That(Match(WithEffects("BRAF", $"V600K={effect}"), "V600E").FunctionEffect, Is.EqualTo(expected));

    // Expected values: action_mutation_effect_oracle.py (transcription of getMutationEffect).
    [TestCase("V600E=GainOfFunction|V600K=LossOfFunction", "V600E", ProteinFunctionEffect.GainOfFunction)] // curated
    [TestCase("V600E=Inconclusive|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.Inconclusive)] // curated, even inconclusive
    [TestCase("V600E=Unknown|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.LikelyGainOfFunction)]
    [TestCase("V600E=VUS|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.LikelyGainOfFunction)]
    [TestCase("V600G=LikelyGainOfFunction|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.LikelyGainOfFunction)] // agree
    [TestCase("V600G=Unknown|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.LikelyGainOfFunction)]
    [TestCase("V600G=LossOfFunction|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.Unknown)] // disagree
    [TestCase("V600G=Inconclusive|V600K=GainOfFunction", "V600E", ProteinFunctionEffect.Unknown)] // disagree
    [TestCase("V600K=Neutral|598_602mis=LossOfFunction", "V600E", ProteinFunctionEffect.LossOfFunction)] // unchanged from a range
    [TestCase("598_602mis=Inconclusive|590_610mis=Neutral", "V600E", ProteinFunctionEffect.Neutral)]
    [TestCase("598_602mis=LikelyNeutral|590_610mis=GainOfFunction", "V600E", ProteinFunctionEffect.LikelyNeutral)] // the first
    [TestCase("598_602mis=Unknown|590_610mis=Inconclusive", "V600E", ProteinFunctionEffect.Inconclusive)] // the last
    [TestCase("598_602mis=Inconclusive|590_610mis=Unknown", "V600E", ProteinFunctionEffect.Unknown)]
    [TestCase("598_602mis=Inconclusive|590_610mis", "V600E", ProteinFunctionEffect.Unknown)]
    [TestCase("598_602mis=Inconclusive|590_610mis=VUS", "V600E", ProteinFunctionEffect.Inconclusive)]
    [TestCase("V600E=VUS", "V600E", ProteinFunctionEffect.Unknown)]
    [TestCase("V600|V600E=GainOfFunction", "V600", ProteinFunctionEffect.Unknown)] // a residue takes nothing from its alleles
    [TestCase("Truncating Mutations=LikelyLossOfFunction", "Q257*", ProteinFunctionEffect.LikelyLossOfFunction)]
    public void MatchAlteration_InfersTheFunctionEffect(string curated, string alteration, ProteinFunctionEffect expected) =>
        Assert.That(Match(WithEffects("BRAF", curated), alteration).FunctionEffect, Is.EqualTo(expected));

    [Test]
    public void MatchAlteration_FunctionEffect_OnHotspotOnly_IsUnknown()
    {
        // HotspotUtils.getMutationEffect sets the known effect to Unknown, whatever the hotspot.
        var match = Match(Curate("BRAF", "Oncogenic Mutations") with { Hotspots = new[] { Residue("V600") } }, "V600E");

        Assert.That(match.Oncogenicity, Is.EqualTo(Oncogenicity.LikelyOncogenic));
        Assert.That(match.FunctionEffect, Is.EqualTo(ProteinFunctionEffect.Unknown));
    }

    [TestCase("E3002K", ProteinFunctionEffect.LossOfFunction)]
    [TestCase("E3002D", ProteinFunctionEffect.Unknown)]
    public void MatchAlteration_FunctionEffect_Germline_IsOnlyTheCuratedOne(string alteration, ProteinFunctionEffect expected)
    {
        // IndicatorUtils.processQueryGermline
        var gene = new CuratedGene("BRCA2", new[]
        {
            new CuratedAlteration(ParseProteinAlteration("BRCA2", "E3002K"))
            {
                IsGermline = true, FunctionEffect = ProteinFunctionEffect.LossOfFunction
            }
        });

        Assert.That(
            MatchAlteration(ParseProteinAlteration("BRCA2", alteration), gene, isGermline: true).FunctionEffect, Is.EqualTo(expected));
    }

    #endregion

    #region Ranges and categories (AlterationBoImpl)

    [TestCase("G22D", false, "1_33nontrunc, 1_33mut")] // not truncating
    [TestCase("A22*", false, "1_33mut, Truncating Mutations")]
    [TestCase("A22*", true, "Truncating Mutations")] // truncating in an oncogene: no other range
    public void MatchAlteration_RangesOfAnyVariant(string alteration, bool isOncogeneOnly, string expected)
    {
        // The two rows of FindRelevantAlterationsTest that are commented out there, and the oncogene rule.
        var nonTruncating = new CuratedAlteration(
            ParseProteinAlteration("MED12", "1_33nontrunc", consequence: "non_truncating_variant"));
        var gene = new CuratedGene("MED12", new[] { Entry("MED12", "Truncating Mutations"), Entry("MED12", "1_33mut"), nonTruncating })
        {
            IsOncogeneOnly = isOncogeneOnly
        };

        Assert.That(Names(Match(gene, alteration).Relevant), Is.EqualTo(expected));
    }

    [TestCase("Deletion", "Truncating Mutations")]
    [TestCase("Loss", "Truncating Mutations")]
    [TestCase("W24=", "")]
    public void MatchAlteration_DeletionWithoutEntry_CountsAsTruncating(string alteration, string expected) =>
        Assert.That(Names(Match(Curate("TP53", "Truncating Mutations"), alteration).Relevant), Is.EqualTo(expected));

    private static CuratedGene FunctionGene()
    {
        static CuratedAlteration With(string alteration, Oncogenicity? oncogenicity, ProteinFunctionEffect? effect) =>
            new(ParseProteinAlteration("BRAF", alteration)) { Oncogenicity = oncogenicity, FunctionEffect = effect };
        return new CuratedGene("BRAF", new[]
        {
            With("V600E", Oncogenicity.Oncogenic, ProteinFunctionEffect.GainOfFunction),
            With("V600K", Oncogenicity.LikelyOncogenic, ProteinFunctionEffect.LikelyGainOfFunction),
            With("D594G", Oncogenicity.LikelyOncogenic, ProteinFunctionEffect.LossOfFunction),
            With("K601T", Oncogenicity.LikelyNeutral, ProteinFunctionEffect.LikelySwitchOfFunction),
            With("T529I", Oncogenicity.Resistance, null),
            With("R719*", null, null),
            With("PAPSS1::BRAF Fusion", Oncogenicity.LikelyOncogenic, null),
            With("Gain-of-function Mutations", null, null)
        });
    }

    [TestCase("Oncogenic Mutations", "V600E, V600K, D594G, T529I, PAPSS1::BRAF Fusion")]
    [TestCase("Oncogenic Mutations {excluding V600E}", "V600K, D594G, T529I, PAPSS1::BRAF Fusion")]
    [TestCase("Oncogenic Mutations {excluding V600}", "D594G, T529I, PAPSS1::BRAF Fusion")]
    [TestCase("Gain-of-function Mutations", "V600E, V600K")]
    [TestCase("loss-of-function mutations", "D594G")]
    [TestCase("Switch-of-function Mutations", "K601T")]
    [TestCase("Truncating Mutations", "R719*")]
    [TestCase("Fusions", "PAPSS1::BRAF Fusion")]
    [TestCase("V600E", "")]
    public void FindCategoryMembers_ListsTheEntries(string category, string expected) =>
        Assert.That(Names(FindCategoryMembers(ParseProteinAlteration("BRAF", category), FunctionGene())), Is.EqualTo(expected));

    [TestCase("V600E", "V600E, V600K, Gain-of-function Mutations")]
    [TestCase("D594G", "D594G")]
    public void MatchAlteration_AddsTheFunctionCategory(string alteration, string expected) =>
        Assert.That(Names(Match(FunctionGene(), alteration).Relevant), Is.EqualTo(expected));

    #endregion

    #region Evidence of a matched alteration (EvidenceUtils.getRelevantEvidences, TagEvidenceMatcher)

    private static CuratedTherapyEvidence Row(string drug, params string[] alterations) =>
        new(OncoKbLevel.Level1, Array.Empty<OncoTreeTumorType>(), new CuratedTherapy(drug)) { Alterations = alterations };

    [Test]
    public void SelectEvidence_LeavesOutAlternativeAlleles()
    {
        var gene = Curate("BRAF", "O:V600E", "O:V600K", "V600", "V600 {excluding V600E}", "Oncogenic Mutations", "BCR::BRAF Fusion");
        var evidence = new[]
        {
            Row("a", "V600E"), Row("b", "V600K"), Row("c", "V600"), Row("d", "V600 {excluding V600E}"),
            Row("e", "Oncogenic Mutations"), Row("f", "p.V600E", "V600K"), Row("g")
        };

        var match = Match(gene, "p.V600E");
        var result = AssessTumorTypeActionability(match, evidence, null);

        Assert.Multiple(() =>
        {
            Assert.That(match.Relevant.Select(c => c.Alteration.Alteration), Does.Contain("V600K"));
            Assert.That(match.RelevantForTherapy.Select(c => c.Alteration.Alteration), Does.Not.Contain("V600K"));
            Assert.That(result.Therapies.Select(t => t.Therapy.Name), Is.EqualTo(new[] { "a", "c", "e", "f" }));
        });
    }

    [Test]
    public void SelectEvidence_ByTag()
    {
        var gene = Curate("EGFR", "O:D770_N771insSVD", "Oncogenic Mutations", "O:V769L");
        var tag = new AlterationTag(762, 823) { Consequences = new[] { "inframe_insertion" }, Oncogenicities = new[] { Oncogenicity.Oncogenic } };
        var evidence = new[] { Row("drug") with { Tags = new[] { tag } } };

        int Selected(string alteration, params CuratedTherapyEvidence[] rows) =>
            SelectEvidence(Match(gene, alteration), rows.Length == 0 ? evidence : rows).Count;

        Assert.Multiple(() =>
        {
            Assert.That(Selected("D770_N771insSVD"), Is.EqualTo(1));
            Assert.That(Selected("V769L"), Is.Zero, "another consequence");
            Assert.That(Selected("V769L", Row("drug") with { Tags = new[] { new AlterationTag(762, 823) } }), Is.EqualTo(1));
            Assert.That(Selected("V769M"), Is.Zero, "likely oncogenic only");
            Assert.That(Selected("D761_E762insEAFQ"), Is.Zero, "partly outside");
            Assert.That(
                Selected("H888_P889insV", Row("drug") with { Tags = new[] { new AlterationTag(1, 1000) } }), Is.Zero, "nothing is known");
        });
    }

    [TestCase("Wildtype", "Wildtype", false)] // the rule applies: no tumour type
    [TestCase("WT", "Wildtype", true)] // only the name that was asked for counts
    [TestCase("WT", "WT", true)]
    public void AssessTumorTypeActionability_RasWildtype_LooksAtTheQuery(string query, string curatedName, bool hasTherapy)
    {
        var entry = new CuratedAlteration(ParseProteinAlteration("KRAS", "WT") with { Name = curatedName });
        var match = Match(new CuratedGene("KRAS", new[] { entry }), query);

        Assert.That(match.Matched, Is.SameAs(entry));
        Assert.That(
            AssessTumorTypeActionability(match, new[] { Row("Cetuximab", "WT") }, null).Therapies, Has.Count.EqualTo(hasTherapy ? 1 : 0));
    }

    #endregion

    [Test]
    public void MatchAlteration_InvalidInput_Throws()
    {
        var gene = Curate("BRAF", "V600E");
        var alteration = ParseProteinAlteration("BRAF", "V600E");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MatchAlteration(null!, gene));
            Assert.Throws<ArgumentNullException>(() => MatchAlteration(alteration, null!));
            Assert.Throws<ArgumentException>(() => MatchAlteration(ParseProteinAlteration("KIT", "V600E"), gene));
            Assert.Throws<ArgumentNullException>(() => FindCategoryMembers(null!, gene));
            Assert.Throws<ArgumentNullException>(() => SelectEvidence(null!, Array.Empty<CuratedTherapyEvidence>()));
            Assert.Throws<ArgumentNullException>(() => SelectEvidence(MatchAlteration(alteration, gene), null!));
            Assert.Throws<ArgumentNullException>(() => IsCancerHotspot(null!, Array.Empty<CancerHotspot>()));
            Assert.Throws<ArgumentNullException>(() => new CuratedAlteration(null!));
        });
    }
}
