// HLA-DB-001 — WHO resolution reduction of HLA allele names (2..4 fields)
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M8-M12, S7, S8, C5; INV-3, INV-4)
// Source: hla.alleles.org "Naming Alleles" — WHO-1..3 field structure, WHO-4 expression suffixes
//         (https://hla.alleles.org/pages/nomenclature/naming_alleles/);
//         py-ard 2.4.6 `exon` / `lgx` reductions (PYARD-2, https://pypi.org/project/py-ard/): A*02:01:01:01 -> A*02:01:01 / A*02:01,
//         the `lgx` reduction drops the suffix (A*01:01:01:02N -> A*01:01);
//         IPD-IMGT/HLA Allelelist.txt 3.66.0 (names with one field: MICA, MICB, HFE — CORNER-7).
// ASSUMPTION A2 (TestSpec §6): a reduction that shortens the name drops the expression suffix, a reduction that does not
//         shorten it returns the name unchanged including the suffix. No source mandates either policy.
// Research-grade, alpha, not for clinical or diagnostic use.

using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;
using HlaSuffix = Seqeron.Genomics.Oncology.OncologyAnalyzer.HlaExpressionSuffix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Reduction_Tests
{
    #region ReduceResolution(string, int)

    // M8 - four-field names reduce to their first three and two fields (WHO-1..3); the real A*02:01:01:01 equals py-ard exon / lgx.
    [TestCase("A*90:01:01:01", 3, "A*90:01:01", TestName = "ReduceResolution_FourFieldsTo3_Synthetic")]
    [TestCase("A*90:01:01:01", 2, "A*90:01", TestName = "ReduceResolution_FourFieldsTo2_Synthetic")]
    [TestCase("A*02:01:01:01", 3, "A*02:01:01", TestName = "ReduceResolution_RealA0201To3_MatchesPyArdExon")]
    [TestCase("A*02:01:01:01", 2, "A*02:01", TestName = "ReduceResolution_RealA0201To2_MatchesPyArdLgx")]
    public void ReduceResolution_FieldPrefix(string name, int fields, string expected)
    {
        Assert.That(HlaAlleleDatabase.ReduceResolution(name, fields), Is.EqualTo(expected),
            $"{name} at {fields} fields is the field prefix (WHO-1..3, PYARD-2)");
    }

    // M9 - short names are never padded or changed: a request for more fields than the name has returns the name.
    [TestCase("A*90:03", 2, "A*90:03", TestName = "ReduceResolution_TwoFieldName_At2")]
    [TestCase("A*90:03", 3, "A*90:03", TestName = "ReduceResolution_TwoFieldName_At3")]
    [TestCase("A*90:03", 4, "A*90:03", TestName = "ReduceResolution_TwoFieldName_At4")]
    [TestCase("A*90:01:02", 2, "A*90:01", TestName = "ReduceResolution_ThreeFieldName_At2")]
    [TestCase("A*90:01:02", 3, "A*90:01:02", TestName = "ReduceResolution_ThreeFieldName_At3")]
    [TestCase("A*90:01:02", 4, "A*90:01:02", TestName = "ReduceResolution_ThreeFieldName_At4")]
    [TestCase("HFE*902", 2, "HFE*902", TestName = "ReduceResolution_OneFieldHfe_ReturnsItself")]
    [TestCase("MICA*090:01", 2, "MICA*090:01", TestName = "ReduceResolution_MicaTwoFields_ReturnsItself")]
    [TestCase("HFE*002", 2, "HFE*002", TestName = "ReduceResolution_RealOneFieldHfe_ReturnsItself")]
    public void ReduceResolution_ShortNames_Unchanged(string name, int fields, string expected)
    {
        Assert.That(HlaAlleleDatabase.ReduceResolution(name, fields), Is.EqualTo(expected),
            $"{name} at {fields} fields: a two-field reduction of a name with at most that many fields is the name itself (CORNER-7)");
    }

    // M10 - suffix policy A2: dropped when the reduction shortens the name, kept when it does not (py-ard lgx drops it).
    [TestCase("A*90:01:01:02N", 2, "A*90:01", TestName = "ReduceResolution_NullAlleleTo2_DropsSuffix")]
    [TestCase("A*90:01:01:02N", 3, "A*90:01:01", TestName = "ReduceResolution_NullAlleleTo3_DropsSuffix")]
    [TestCase("A*90:01:01:02N", 4, "A*90:01:01:02N", TestName = "ReduceResolution_NullAlleleTo4_NotShortened_KeepsSuffix")]
    [TestCase("A*90:02:01:02L", 2, "A*90:02", TestName = "ReduceResolution_LowAlleleTo2_DropsSuffix")]
    [TestCase("B*91:02:01Q", 2, "B*91:02", TestName = "ReduceResolution_QuestionableTo2_DropsSuffix")]
    [TestCase("B*91:02:01Q", 3, "B*91:02:01Q", TestName = "ReduceResolution_QuestionableTo3_NotShortened_KeepsSuffix")]
    [TestCase("A*01:01:01:02N", 2, "A*01:01", TestName = "ReduceResolution_RealNullTo2_MatchesPyArdLgx")]
    [TestCase("A*24:02:01:02L", 2, "A*24:02", TestName = "ReduceResolution_RealLowTo2_MatchesPyArdLgx")]
    public void ReduceResolution_SuffixPolicy(string name, int fields, string expected)
    {
        Assert.That(HlaAlleleDatabase.ReduceResolution(name, fields), Is.EqualTo(expected),
            $"{name} at {fields} fields (ASSUMPTION A2: suffix iff the name is not shortened; CORNER-6, PYARD-2 lgx)");
    }

    // M11 - the prefix style of the input is preserved: `HLA-` stays, list form stays without it; the HlaAllele overload keeps ONCO-HLA-001 Name.
    [Test]
    public void ReduceResolution_PrefixedName_KeepsPrefix()
    {
        Assert.Multiple(() =>
        {
            Assert.That(HlaAlleleDatabase.ReduceResolution("HLA-A*90:01:01:01", 2), Is.EqualTo("HLA-A*90:01"),
                "the HLA- prefix of the input is preserved (ASSUMPTION A1)");
            Assert.That(HlaAlleleDatabase.ReduceResolution("A*90:01:01:01", 2), Is.EqualTo("A*90:01"),
                "list form stays list form (ASSUMPTION A1)");
        });
    }

    // M11 - HlaAllele overload: Name `HLA-A*90:01`, fields 90,01.
    [Test]
    public void ReduceResolution_HlaAlleleOverload_ReturnsReducedAllele()
    {
        OncologyAnalyzer.HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*90:01:01:01");

        OncologyAnalyzer.HlaAllele reduced = HlaAlleleDatabase.ReduceResolution(allele, 2);

        Assert.Multiple(() =>
        {
            Assert.That(reduced.Name, Is.EqualTo("HLA-A*90:01"), "HlaAllele.Name always carries `HLA-` for HLA genes (ONCO-HLA-001)");
            Assert.That(reduced.Fields, Is.EqualTo(new[] { "90", "01" }), "first two fields (WHO-2)");
            Assert.That(reduced.Gene, Is.EqualTo("A"), "gene unchanged");
        });
    }

    // M12 - argument contract: fields outside 2..4 (WHO-3: minimum two fields, maximum four).
    [TestCase(1, TestName = "ReduceResolution_OneField_Throws")]
    [TestCase(5, TestName = "ReduceResolution_FiveFields_Throws")]
    [TestCase(0, TestName = "ReduceResolution_ZeroFields_Throws")]
    [TestCase(-1, TestName = "ReduceResolution_NegativeFields_Throws")]
    public void ReduceResolution_FieldsOutsideTwoToFour_Throws(int fields)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => HlaAlleleDatabase.ReduceResolution("A*90:01:01:01", fields),
            $"{fields} fields is outside 2..4 (WHO-3)");
        Assert.Throws<ArgumentOutOfRangeException>(
            () => HlaAlleleDatabase.ReduceResolution(OncologyAnalyzer.ParseHlaAllele("A*90:01:01:01"), fields),
            $"{fields} fields is outside 2..4 for the HlaAllele overload too (WHO-3)");
    }

    // M12 - name contract: null -> ArgumentNullException, blank -> ArgumentException, unparsable -> FormatException (ONCO-HLA-001).
    [Test]
    public void ReduceResolution_BadNames_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.ReduceResolution((string)null!, 2), "null name");
            Assert.Throws<ArgumentException>(() => HlaAlleleDatabase.ReduceResolution(string.Empty, 2), "empty name");
            Assert.Throws<ArgumentException>(() => HlaAlleleDatabase.ReduceResolution("   ", 2), "blank name");
            Assert.Throws<FormatException>(() => HlaAlleleDatabase.ReduceResolution("A90:01", 2), "missing `*` is not a WHO name");
            Assert.Throws<FormatException>(() => HlaAlleleDatabase.ReduceResolution("A*90:01:01:01G", 2), "a G group code is not an allele name");
        });
    }

    #endregion

    #region Invariants (INV-3, INV-4) over the fixture names

    // S7 - the suffix is exposed separately; a shortening reduction has suffix None (A2, WHO-4).
    [Test]
    public void SuffixProperty_NullAllele_ReducedHasNone()
    {
        OncologyAnalyzer.HlaAllele allele = OncologyAnalyzer.ParseHlaAllele("A*90:01:01:02N");

        OncologyAnalyzer.HlaAllele reduced = HlaAlleleDatabase.ReduceResolution(allele, 2);

        Assert.Multiple(() =>
        {
            Assert.That(allele.Suffix, Is.EqualTo(HlaSuffix.Null), "N is parsed into the Suffix property (WHO-4)");
            Assert.That(reduced.Suffix, Is.EqualTo(HlaSuffix.None), "the shortened two-field name has no suffix (ASSUMPTION A2)");
        });
    }

    // S8 - idempotence and composition over the 14 fixture names x fields 2..4 (INV-3, WHO-1..3).
    [Test]
    public void ReduceResolution_FixtureNames_IdempotentAndComposable()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = FixtureAlleleList();

        Assert.Multiple(() =>
        {
            foreach (HlaAlleleListEntry e in entries)
            {
                for (int k = 2; k <= 4; k++)
                {
                    string once = HlaAlleleDatabase.ReduceResolution(e.Name, k);
                    Assert.That(HlaAlleleDatabase.ReduceResolution(once, k), Is.EqualTo(once), $"{e.Name} at {k}: reduction is idempotent (INV-3)");
                }

                string via3 = HlaAlleleDatabase.ReduceResolution(HlaAlleleDatabase.ReduceResolution(e.Name, 3), 2);
                Assert.That(via3, Is.EqualTo(HlaAlleleDatabase.ReduceResolution(e.Name, 2)),
                    $"{e.Name}: Reduce(Reduce(n,3),2) == Reduce(n,2) (INV-3)");
            }
        });
    }

    // INV-3 - the reduced fields are a prefix of the allele's fields and never more than min(k, fieldCount).
    [Test]
    public void ReduceResolution_FixtureNames_FieldsArePrefix()
    {
        IReadOnlyList<HlaAlleleListEntry> entries = FixtureAlleleList();

        Assert.Multiple(() =>
        {
            foreach (HlaAlleleListEntry e in entries)
            {
                for (int k = 2; k <= 4; k++)
                {
                    OncologyAnalyzer.HlaAllele reduced = HlaAlleleDatabase.ReduceResolution(e.Allele, k);
                    int expectedCount = Math.Min(k, e.Allele.Fields.Count);
                    Assert.That(reduced.Fields, Is.EqualTo(e.Allele.Fields.Take(expectedCount).ToArray()),
                        $"{e.Name} at {k}: first min(k, fieldCount) fields (INV-3)");
                }
            }
        });
    }

    // C5 - seeded property: random valid names x k never lengthen, keep the fields as prefix, and drop the suffix iff shortened (INV-3, INV-4).
    [Test]
    public void ReduceResolution_RandomNames_NeverLengthens()
    {
        string[] genes = ["A", "B", "C", "DRB1", "DQB1"];
        string[] suffixes = ["", "", "", "N", "L", "Q"];
        var rng = new Random(20261224);
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 300; i++)
            {
                int fieldCount = 2 + rng.Next(3);
                string fields = string.Join(":", Enumerable.Range(0, fieldCount).Select(_ => (1 + rng.Next(99)).ToString("D2")));
                string name = genes[rng.Next(genes.Length)] + "*" + fields + suffixes[rng.Next(suffixes.Length)];
                OncologyAnalyzer.HlaAllele allele = OncologyAnalyzer.ParseHlaAllele(name);
                int k = 2 + rng.Next(3);

                OncologyAnalyzer.HlaAllele reduced = HlaAlleleDatabase.ReduceResolution(allele, k);

                Assert.That(reduced.Fields.Count, Is.EqualTo(Math.Min(k, fieldCount)), $"{name} at {k}: never lengthens (INV-3)");
                Assert.That(reduced.Fields, Is.EqualTo(allele.Fields.Take(reduced.Fields.Count).ToArray()), $"{name} at {k}: prefix (INV-3)");
                HlaSuffix expectedSuffix = k >= fieldCount ? allele.Suffix : HlaSuffix.None;
                Assert.That(reduced.Suffix, Is.EqualTo(expectedSuffix), $"{name} at {k}: suffix retained iff not shortened (ASSUMPTION A2, INV-4)");
            }
        });
    }

    #endregion
}
