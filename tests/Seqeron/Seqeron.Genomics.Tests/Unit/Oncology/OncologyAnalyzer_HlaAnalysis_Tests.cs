// ONCO-HLA-001 — HLA nomenclature parsing + allele-specific HLA LOH (LOHHLA)
// Evidence: docs/Evidence/ONCO-HLA-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-HLA-001.md
// Source: Marsh SGE et al. (2010). Tissue Antigens 75(4):291–455 (WHO HLA Nomenclature; hla.alleles.org "Naming Alleles").
//         McGranahan N et al. (2017). Cell 171(6):1259–1271 (LOHHLA): allele CN < 0.5 => loss; allelic imbalance paired-t p < 0.01.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_HlaAnalysis_Tests
{
    #region ParseHlaAllele

    // M1 — hla.alleles.org: two-field name HLA-A*02:01 (minimum valid; F1=type, F2=protein).
    [Test]
    public void ParseHlaAllele_TwoFieldName_ParsesGeneAndFields()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*02:01");

        Assert.Multiple(() =>
        {
            Assert.That(allele.Gene, Is.EqualTo("A"), "Gene token between 'HLA-' and '*' is A.");
            Assert.That(allele.Fields, Is.EqualTo(new[] { "02", "01" }), "Two colon-separated digit fields, verbatim with leading zeros.");
            Assert.That(allele.AlleleGroup, Is.EqualTo("02"), "Field 1 is the allele group / type.");
            Assert.That(allele.Protein, Is.EqualTo("01"), "Field 2 is the specific HLA protein.");
            Assert.That(allele.Suffix, Is.EqualTo(HlaExpressionSuffix.None), "No trailing expression suffix.");
            Assert.That(allele.Name, Is.EqualTo("HLA-A*02:01"), "Normalized name round-trips the input (INV-02).");
        });
    }

    // M2 — three-field name HLA-B*07:02:01 (F3 = synonymous coding substitutions).
    [Test]
    public void ParseHlaAllele_ThreeFieldName_ParsesAllThreeFields()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-B*07:02:01");

        Assert.Multiple(() =>
        {
            Assert.That(allele.Gene, Is.EqualTo("B"), "Gene is B.");
            Assert.That(allele.Fields, Is.EqualTo(new[] { "07", "02", "01" }), "Three fields per WHO nomenclature (type:protein:synonymous).");
            Assert.That(allele.Suffix, Is.EqualTo(HlaExpressionSuffix.None), "No suffix.");
        });
    }

    // M3 — four-field name HLA-C*07:02:01:03 (F4 = non-coding differences; max field count).
    [Test]
    public void ParseHlaAllele_FourFieldName_ParsesAllFourFields()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-C*07:02:01:03");

        Assert.Multiple(() =>
        {
            Assert.That(allele.Gene, Is.EqualTo("C"), "Gene is C.");
            Assert.That(allele.Fields, Is.EqualTo(new[] { "07", "02", "01", "03" }), "Four fields (type:protein:synonymous:non-coding) is the maximum.");
            Assert.That(allele.Name, Is.EqualTo("HLA-C*07:02:01:03"), "Round-trips four fields (INV-02).");
        });
    }

    // M4 — expression suffix HLA-A*24:02:01:02L (L = Low cell-surface expression per hla.alleles.org).
    [Test]
    public void ParseHlaAllele_WithExpressionSuffix_ParsesSuffix()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*24:02:01:02L");

        Assert.Multiple(() =>
        {
            Assert.That(allele.Fields, Is.EqualTo(new[] { "24", "02", "01", "02" }), "Suffix letter is stripped before field splitting.");
            Assert.That(allele.Suffix, Is.EqualTo(HlaExpressionSuffix.Low), "Trailing 'L' maps to Low cell-surface expression.");
            Assert.That(allele.Name, Is.EqualTo("HLA-A*24:02:01:02L"), "Normalized name re-appends the suffix (INV-02).");
        });
    }

    // M4b — every WHO expression suffix {N,L,S,C,A,Q} maps to its documented status and round-trips
    // in the normalized Name. Letters/meanings verbatim from hla.alleles.org "Assigning Suffixes":
    // N=Null(not expressed), L=Low cell-surface, S=Secreted (soluble, not on surface),
    // C=Cytoplasm (not on surface), A=Aberrant (doubt whether expressed), Q=Questionable.
    [TestCase("HLA-A*01:01:01:02N", HlaExpressionSuffix.Null)]
    [TestCase("HLA-A*24:02:01:02L", HlaExpressionSuffix.Low)]
    [TestCase("HLA-B*44:02:01:02S", HlaExpressionSuffix.Secreted)]
    [TestCase("HLA-A*01:01:01:01C", HlaExpressionSuffix.Cytoplasm)]
    [TestCase("HLA-A*01:01:01:01A", HlaExpressionSuffix.Aberrant)]
    [TestCase("HLA-A*32:11Q", HlaExpressionSuffix.Questionable)]
    public void ParseHlaAllele_EachExpressionSuffix_MapsAndRoundTrips(string name, HlaExpressionSuffix expected)
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele(name);

        Assert.Multiple(() =>
        {
            Assert.That(allele.Suffix, Is.EqualTo(expected), "Suffix letter maps to the WHO expression status.");
            Assert.That(allele.Name, Is.EqualTo(name), "Normalized Name re-appends the suffix verbatim (INV-02).");
        });
    }

    // M4c — the suffix letter is matched case-insensitively (lowercase 'l' => Low).
    [Test]
    public void ParseHlaAllele_LowercaseSuffix_MapsCaseInsensitively()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*24:02:01:02l");

        Assert.That(allele.Suffix, Is.EqualTo(HlaExpressionSuffix.Low), "Suffix is matched case-insensitively.");
    }

    // M5 — the IPD-IMGT/HLA release files write the names of HLA genes without 'HLA-'. One name of every such gene
    // of Allelelist.txt 3.66.0; the official name has the prefix (hla.alleles.org "Naming Alleles").
    [TestCase("A*01:01:01:02N")]
    [TestCase("B*07:02:01:01")]
    [TestCase("C*01:02:01:01")]
    [TestCase("E*01:01:01:01")]
    [TestCase("F*01:01:01:01")]
    [TestCase("G*01:01:01:01")]
    [TestCase("H*01:01:01:01")]
    [TestCase("J*01:01:01:01")]
    [TestCase("K*01:01:01:01")]
    [TestCase("L*01:01:01:01")]
    [TestCase("N*01:01:01:01")]
    [TestCase("P*01:01:01:01")]
    [TestCase("R*01:01:01:01")]
    [TestCase("S*01:01:01:01")]
    [TestCase("T*01:01:01:01")]
    [TestCase("U*01:01:01:01")]
    [TestCase("V*01:01:01:01")]
    [TestCase("W*01:01:01:01")]
    [TestCase("Y*01:01")]
    [TestCase("DRA*01:01:01:01")]
    [TestCase("DRB1*01:01:01:01")]
    [TestCase("DRB2*01:01")]
    [TestCase("DRB3*01:01:02:01")]
    [TestCase("DRB4*01:01:01:01")]
    [TestCase("DRB5*01:01:01:01")]
    [TestCase("DRB6*01:01")]
    [TestCase("DRB7*01:01:01")]
    [TestCase("DRB8*01:01")]
    [TestCase("DRB9*01:01:01:01")]
    [TestCase("DQA1*01:01:01:01")]
    [TestCase("DQA2*01:01:01:01")]
    [TestCase("DQB1*02:01:01:01")]
    [TestCase("DQB2*01:01:01:01")]
    [TestCase("DOA*01:01:01:01")]
    [TestCase("DOB*01:01:01:01")]
    [TestCase("DMA*01:01:01:01")]
    [TestCase("DMB*01:01:01:01")]
    [TestCase("DPA1*01:03:01:01")]
    [TestCase("DPA2*01:01:01:01")]
    [TestCase("DPB1*01:01:01:01")]
    [TestCase("DPB2*01:01:01")]
    public void ParseHlaAllele_DatabaseNameWithoutPrefix_GetsPrefix(string name)
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele(name);

        Assert.Multiple(() =>
        {
            Assert.That(allele.Name, Is.EqualTo("HLA-" + name));
            Assert.That(allele, Is.EqualTo(OncologyAnalyzer.ParseHlaAllele("HLA-" + name)));
            Assert.That(OncologyAnalyzer.ParseHlaAllele(" " + name.ToLowerInvariant() + " "), Is.EqualTo(allele));
        });
    }

    // M5b — without the prefix only genes of the database are HLA names; all other rules still hold.
    [TestCase("CYP2D6*04:01")]
    [TestCase("ZZ*01:01")]
    [TestCase("DRB*01:01")]
    [TestCase("Cw*07:02")]
    [TestCase("A*02")]
    [TestCase("A*2:01")]
    [TestCase("A*02:01X")]
    [TestCase("HLA*A*02:01")]
    [TestCase("-A*02:01")]
    public void ParseHlaAllele_NotADatabaseNameWithoutPrefix_ThrowsFormatException(string name)
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.ParseHlaAllele(name), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(OncologyAnalyzer.TryParseHlaAllele(name, out _), Is.False);
        });
    }

    // M6 — single field HLA-A*02 is incomplete (two-field minimum: "at least a four digit name").
    [Test]
    public void ParseHlaAllele_SingleField_ThrowsFormatException()
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele("HLA-A*02"), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "All alleles receive at least a four-digit (two-field) name; one field is invalid.");
    }

    // M7 — five fields exceeds the four-field maximum.
    [Test]
    public void ParseHlaAllele_FiveFields_ThrowsFormatException()
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele("HLA-A*02:01:01:01:01"), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "WHO nomenclature allows up to four fields; five is invalid.");
    }

    // M8 — trailing letter outside {N,L,S,C,A,Q} is not a valid expression suffix.
    [Test]
    public void ParseHlaAllele_InvalidSuffix_ThrowsFormatException()
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele("HLA-A*02:01X"), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "'X' is not in the allowed expression-status suffix set {N,L,S,C,A,Q}.");
    }

    // M8b — a non-numeric field is invalid (fields are digit groups).
    [Test]
    public void ParseHlaAllele_NonNumericField_ThrowsFormatException()
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele("HLA-A*0A:01"), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "HLA fields must be digit groups; '0A' contains a letter.");
    }

    // M8c — the gene/field separator '*' is mandatory and must bound a gene and a field block:
    // missing '*', empty gene ('HLA-*...'), and empty field block ('HLA-A*') are all invalid.
    [TestCase("HLA-A02:01")]    // no '*' at all
    [TestCase("HLA-*02:01")]    // '*' present but gene token empty
    [TestCase("HLA-A*")]        // '*' present but field block empty
    public void ParseHlaAllele_MissingOrEmptyGeneFieldSeparator_ThrowsFormatException(string name)
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele(name), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "WHO nomenclature requires a gene and a field block separated by '*'.");
    }

    // C2 — lowercase gene/prefix is normalized to upper-case.
    [Test]
    public void ParseHlaAllele_LowercaseGene_NormalizesToUpper()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("hla-a*02:01");

        Assert.That(allele.Gene, Is.EqualTo("A"), "Gene name is upper-cased; the 'HLA-' prefix is matched case-insensitively.");
    }

    // S3 — null / empty / whitespace are rejected by argument validation.
    [Test]
    public void ParseHlaAllele_NullEmptyOrWhitespace_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.ParseHlaAllele(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(),
                "Null name is an ArgumentNullException.");
            Assert.That(() => OncologyAnalyzer.ParseHlaAllele(""), NUnit.Framework.Throws.TypeOf<ArgumentException>(),
                "Empty name is an ArgumentException.");
            Assert.That(() => OncologyAnalyzer.ParseHlaAllele("   "), NUnit.Framework.Throws.TypeOf<ArgumentException>(),
                "Whitespace-only name is an ArgumentException.");
        });
    }

    // M15 — Marsh 2010: "a single leading zero must be added to all fields containing the values 1–9, but beyond that
    // no leading zeros are allowed"; no name of IPD-IMGT/HLA 3.66.0 violates it.
    [TestCase("HLA-A*2:01")]
    [TestCase("HLA-A*02:1")]
    [TestCase("HLA-A*002:01")]
    [TestCase("HLA-A*02:001")]
    [TestCase("HLA-A*02:00")]
    [TestCase("HLA-A*0201")]    // pre-2010 four-digit name
    public void ParseHlaAllele_WronglyPaddedField_ThrowsFormatException(string name)
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele(name), NUnit.Framework.Throws.TypeOf<FormatException>());
    }

    // M15b — fields above 99 are three or four digits long (both names are in IPD-IMGT/HLA 3.66.0 style: DPB1*104:01).
    [TestCase("HLA-DPB1*104:01")]
    [TestCase("HLA-A*01:01:01:100")]
    [TestCase("HLA-DPB1*1000:01")]
    public void ParseHlaAllele_FieldAbove99_IsAccepted(string name)
    {
        Assert.That(OncologyAnalyzer.ParseHlaAllele(name).Name, Is.EqualTo(name));
    }

    // M16 — the gene symbol is a letter followed by letters/digits; "Cw" was replaced by "C" in April 2010
    // (hla.alleles.org: Cw*0103 -> C*01:03).
    [TestCase("HLA-1*02:01")]
    [TestCase("HLA-A B*02:01")]
    [TestCase("HLA-HLA-A*02:01")]
    [TestCase("HLA-\u03A9*02:01")]
    [TestCase("HLA-Cw*07:02")]
    public void ParseHlaAllele_MalformedGeneSymbol_ThrowsFormatException(string name)
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele(name), NUnit.Framework.Throws.TypeOf<FormatException>());
    }

    // M17 — MICA/MICB/HFE names have a three-digit first field that may stand alone, and these genes and TAP1/TAP2
    // carry no HLA- prefix (IPD-IMGT/HLA 3.66.0 Allelelist.txt).
    [TestCase("MICA*002:01:13Q", "MICA*002:01:13Q", 3)]
    [TestCase("MICA*005", "MICA*005", 1)]
    [TestCase("HFE*001:01:01", "HFE*001:01:01", 3)]
    [TestCase("TAP1*01:01", "TAP1*01:01", 2)]
    [TestCase("hla-mica*008:01", "MICA*008:01", 2)]
    public void ParseHlaAllele_GeneWithoutHlaPrefix_UsesOfficialName(string name, string expected, int fieldCount)
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele(name);

        Assert.Multiple(() =>
        {
            Assert.That(allele.Name, Is.EqualTo(expected));
            Assert.That(allele.Fields, Has.Count.EqualTo(fieldCount));
            Assert.That(allele.Protein, Is.EqualTo(fieldCount == 1 ? "" : allele.Fields[1]));
        });
    }

    [TestCase("MICA*08:01")]
    [TestCase("MICA*0008:01")]
    [TestCase("TAP1*01")]
    public void ParseHlaAllele_MalformedNameOfGeneWithoutPrefix_ThrowsFormatException(string name)
    {
        Assert.That(() => OncologyAnalyzer.ParseHlaAllele(name), NUnit.Framework.Throws.TypeOf<FormatException>());
    }

    // M18 — two parses of one name are the same allele; every component takes part in the comparison.
    [Test]
    public void HlaAllele_Equality_IsByValue()
    {
        HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*24:02:01:02L");

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.ParseHlaAllele("hla-a*24:02:01:02l"), Is.EqualTo(allele));
            Assert.That(OncologyAnalyzer.ParseHlaAllele("hla-a*24:02:01:02l").GetHashCode(), Is.EqualTo(allele.GetHashCode()));
            foreach (string other in new[] { "HLA-B*24:02:01:02L", "HLA-A*24:02:01:02", "HLA-A*24:02:01L", "HLA-A*24:02:01:03L" })
            {
                Assert.That(OncologyAnalyzer.ParseHlaAllele(other), Is.Not.EqualTo(allele), other);
            }

            Assert.That(default(HlaAllele), Is.Not.EqualTo(allele));
        });
    }

    #endregion

    #region ParseHlaAlleleGroup

    // M19 — P follows two fields, G three (hla.alleles.org "P Groups", "G Groups"); names from hla_nom_p/_g.txt 3.66.0.
    [TestCase("HLA-A*01:01P", HlaAlleleGroupKind.P, 2)]
    [TestCase("HLA-A*01:01:01G", HlaAlleleGroupKind.G, 3)]
    public void ParseHlaAlleleGroup_ValidCode_ParsesAndRoundTrips(string name, HlaAlleleGroupKind kind, int fieldCount)
    {
        HlaAlleleGroup group = OncologyAnalyzer.ParseHlaAlleleGroup(name);

        Assert.Multiple(() =>
        {
            Assert.That(group.Kind, Is.EqualTo(kind));
            Assert.That(group.Gene, Is.EqualTo("A"));
            Assert.That(group.Fields, Has.Count.EqualTo(fieldCount));
            Assert.That(group.Name, Is.EqualTo(name));
            Assert.That(OncologyAnalyzer.TryParseHlaAlleleGroup(name, out HlaAlleleGroup again), Is.True);
            Assert.That(again, Is.EqualTo(group));
            Assert.That(again.GetHashCode(), Is.EqualTo(group.GetHashCode()));
            Assert.That(OncologyAnalyzer.TryParseHlaAllele(name, out _), Is.False, "A group code is not an allele name.");
        });
    }

    // M19b — hla_nom_p.txt / hla_nom_g.txt write the codes without 'HLA-' (3.66.0: A*;…;01:01P, A*;…;01:01:01G).
    [TestCase("A*01:01P", HlaAlleleGroupKind.P)]
    [TestCase("DRB1*01:01P", HlaAlleleGroupKind.P)]
    [TestCase("A*01:01:01G", HlaAlleleGroupKind.G)]
    [TestCase("DPB1*01:01:01G", HlaAlleleGroupKind.G)]
    public void ParseHlaAlleleGroup_DatabaseCodeWithoutPrefix_GetsPrefix(string name, HlaAlleleGroupKind kind)
    {
        HlaAlleleGroup group = OncologyAnalyzer.ParseHlaAlleleGroup(name);

        Assert.Multiple(() =>
        {
            Assert.That(group.Kind, Is.EqualTo(kind));
            Assert.That(group.Name, Is.EqualTo("HLA-" + name));
            Assert.That(group, Is.EqualTo(OncologyAnalyzer.ParseHlaAlleleGroup("HLA-" + name)));
        });
    }

    [TestCase("HLA-A*01:01:01P")]
    [TestCase("HLA-A*01:01G")]
    [TestCase("HLA-A*01:01:01:01G")]
    [TestCase("HLA-A*01:01:01g")]    // the letter is upper case
    [TestCase("HLA-A*01:01")]
    [TestCase("HLA-A*01:01N")]
    [TestCase("CYP2D6*01:01P")]
    public void ParseHlaAlleleGroup_Malformed_ThrowsFormatException(string name)
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.ParseHlaAlleleGroup(name), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(OncologyAnalyzer.TryParseHlaAlleleGroup(name, out HlaAlleleGroup group), Is.False);
            Assert.That(group, Is.EqualTo(default(HlaAlleleGroup)));
        });
    }

    [Test]
    public void ParseHlaAlleleGroup_NullOrBlank_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.ParseHlaAlleleGroup(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
            Assert.That(() => OncologyAnalyzer.ParseHlaAlleleGroup(" "), NUnit.Framework.Throws.TypeOf<ArgumentException>());
            Assert.That(OncologyAnalyzer.TryParseHlaAlleleGroup(null, out _), Is.False);
        });
    }

    #endregion

    #region TryParseHlaAllele (delegate — smoke)

    // S1 — TryParse returns true and the parsed allele for a valid name (delegates to ParseHlaAllele).
    [Test]
    public void TryParseHlaAllele_ValidName_ReturnsTrue()
    {
        bool ok = OncologyAnalyzer.TryParseHlaAllele("HLA-A*02:01", out HlaAllele allele);

        Assert.Multiple(() =>
        {
            Assert.That(ok, Is.True, "Valid name parses successfully.");
            Assert.That(allele.Gene, Is.EqualTo("A"), "Out value is populated from the delegate.");
        });
    }

    // S2 — TryParse returns false and default for an invalid name (no throw).
    [Test]
    public void TryParseHlaAllele_InvalidName_ReturnsFalse()
    {
        bool ok = OncologyAnalyzer.TryParseHlaAllele("bad", out HlaAllele allele);

        Assert.Multiple(() =>
        {
            Assert.That(ok, Is.False, "Invalid name returns false instead of throwing.");
            Assert.That(allele, Is.EqualTo(default(HlaAllele)), "Out value is default on failure.");
        });
    }

    // S2b — TryParse returns false for null (no throw).
    [Test]
    public void TryParseHlaAllele_Null_ReturnsFalse()
    {
        bool ok = OncologyAnalyzer.TryParseHlaAllele(null, out _);

        Assert.That(ok, Is.False, "Null name returns false rather than throwing.");
    }

    #endregion

    #region DetectHlaLoh

    // M9 — LOHHLA: allele 2 CN 0.30 < 0.5 with significant imbalance (p=0.001 < 0.01) => LOH, lose allele 2.
    [Test]
    public void DetectHlaLoh_Allele2LowWithSignificantImbalance_CallsLohOnAllele2()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 1.8, "HLA-A*11:01", 0.30, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.True, "CN(allele2)=0.30 < 0.5 and p=0.001 < 0.01 => HLA LOH (McGranahan 2017).");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.Allele2), "The sub-0.5-copy allele (allele 2) is the lost allele (INV-04).");
            Assert.That(result.AllelicImbalanceSignificant, Is.True, "p=0.001 < 0.01 => significant imbalance.");
        });
    }

    // M10 — symmetric: allele 1 CN 0.10 < 0.5, p=0.0005 < 0.01 => LOH, lose allele 1.
    [Test]
    public void DetectHlaLoh_Allele1LowWithSignificantImbalance_CallsLohOnAllele1()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 0.10, "HLA-A*11:01", 1.50, 0.0005));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.True, "CN(allele1)=0.10 < 0.5 and p=0.0005 < 0.01 => HLA LOH.");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.Allele1), "Allele 1 is the lost allele (INV-04).");
        });
    }

    // M11 — both alleles CN >= 0.5 => heterozygous retained, no LOH.
    [Test]
    public void DetectHlaLoh_BothAllelesRetained_NoLoh()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 1.10, "HLA-A*11:01", 0.90, 0.30));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.False, "Both CN >= 0.5 => no allele lost => no LOH.");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.None), "No lost allele.");
        });
    }

    // M12 — over-calling guard: CN 0.40 < 0.5 but p=0.05 >= 0.01 => NOT LOH.
    [Test]
    public void DetectHlaLoh_LowCopyButNonSignificantImbalance_NoLoh()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 1.60, "HLA-A*11:01", 0.40, 0.05));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.False, "p=0.05 >= 0.01 => imbalance not significant => no LOH (explicit LOHHLA over-calling guard).");
            Assert.That(result.AllelicImbalanceSignificant, Is.False, "p=0.05 is not below the 0.01 threshold.");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.None), "No LOH call despite low copy number.");
        });
    }

    // M13 — boundary: CN exactly 0.5 is retained (strict '< 0.5').
    [Test]
    public void DetectHlaLoh_CopyNumberExactlyHalf_NoLoh()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 1.50, "HLA-A*11:01", 0.50, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.False, "CN=0.5 is NOT < 0.5; the threshold is strict (INV-05).");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.None), "No allele is below 0.5.");
        });
    }

    // M14 — boundary: p exactly 0.01 is not significant (strict 'p < 0.01').
    [Test]
    public void DetectHlaLoh_PValueExactlyThreshold_NoLoh()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 1.70, "HLA-A*11:01", 0.40, 0.01));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.False, "p=0.01 is NOT < 0.01; the threshold is strict (INV-05).");
            Assert.That(result.AllelicImbalanceSignificant, Is.False, "p=0.01 is not below 0.01.");
        });
    }

    // C1 — both alleles < 0.5 with significant imbalance => homozygous loss, not allele-specific LOH (ASM-01).
    [Test]
    public void DetectHlaLoh_BothAllelesLost_ReportsHomozygousLossNotLoh()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 0.20, "HLA-A*11:01", 0.30, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.IsLoh, Is.False, "Both CN < 0.5 is homozygous deletion, not allele-specific LOH (Evidence assumption ASM-01).");
            Assert.That(result.LostAllele, Is.EqualTo(HlaLostAllele.Both), "Both homologs below threshold => Both.");
        });
    }

    // C1b — the p < 0.01 guard keeps LOH calls from noise; a homozygous loss is no LOH call and two alleles lost alike
    // show no imbalance, so Both is reported at any p and the flag carries the significance (ASM-01).
    [TestCase(0.01)]
    [TestCase(0.05)]
    [TestCase(1.0)]
    public void DetectHlaLoh_BothAllelesLostWithoutSignificantImbalance_ReportsHomozygousLoss(double pValue)
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 0.20, "HLA-A*11:01", 0.20, pValue));

        Assert.That(result, Is.EqualTo(new HlaLohResult(false, HlaLostAllele.Both, false)));
    }

    // S4 — LOHHLA's raw copy number of an allele without tumour reads is (ρ − 1)/ρ < 0; it is the clearest loss.
    // −0.2182… and 2.4296… are LOHHLA's own output for the "allele 2 nearly absent" locus (hla_lohhla_oracle.R).
    [Test]
    public void DetectHlaLoh_NegativeRawCopyNumber_IsLoss()
    {
        HlaLohResult result = OncologyAnalyzer.DetectHlaLoh(
            new HlaAlleleCopyNumber("HLA-A*02:01", 2.4296166432912578, "HLA-A*11:01", -0.21830823716888242, 2.5689e-39));

        Assert.That(result, Is.EqualTo(new HlaLohResult(true, HlaLostAllele.Allele2, true)));
    }

    // S4b — a copy number that is not a number is rejected.
    [TestCase(double.NaN)]
    [TestCase(double.NegativeInfinity)]
    [TestCase(double.PositiveInfinity)]
    public void DetectHlaLoh_NonFiniteCopyNumber_ThrowsArgumentException(double copyNumber)
    {
        Assert.That(() => OncologyAnalyzer.DetectHlaLoh(
                new HlaAlleleCopyNumber("HLA-A*02:01", copyNumber, "HLA-A*11:01", 1.0, 0.001)),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    // S5 — p value outside [0,1] is rejected.
    [Test]
    public void DetectHlaLoh_PValueOutOfRange_ThrowsArgumentException()
    {
        Assert.That(() => OncologyAnalyzer.DetectHlaLoh(
                new HlaAlleleCopyNumber("HLA-A*02:01", 1.0, "HLA-A*11:01", 0.30, 1.5)),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "Allelic-imbalance p value must be in [0, 1].");
    }

    #endregion
}
