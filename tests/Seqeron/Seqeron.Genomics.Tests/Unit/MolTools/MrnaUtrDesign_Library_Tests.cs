// MRNA-UTR-001 - published UTR library (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-UTR-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-UTR-001.md
// Oracle:   tools/review/oracles/B32/mrna_utr_oracle.py (TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz)
// Source: WHO INN 11889 (BNT162b2 sequence document) https://berthub.eu/articles/11889.doc
//         Moderna mRNA-1273 3.2.S.1.2 (UK FOI 22/1004) https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf
//         GenBank PP544446.1 / PP544445.1; RefSeq NM_000558.5, NM_000517.6, NM_000518.5, NM_001130.6; NC_012920.1
//         Xia X (2021) Vaccines 9:734. https://doi.org/10.3390/vaccines9070734
//         Orlandini von Niessen AG et al. (2019) Mol Ther 27:824. https://doi.org/10.1016/j.ymthe.2018.12.011

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaUtrDesign_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_Library_Tests
{
    private static UtrElement Get(string id) =>
        MrnaUtrDesign.Find(id) ?? throw new AssertionException($"library element {id} missing");

    #region Library / Find

    // M1 - BNT162b2 UTRs equal the WHO INN 11889 rows (52 nt 5'UTR, 295 nt 3'UTR).
    [Test]
    public void Bnt162b2Utrs_EqualOracleRows()
    {
        UtrElement u5 = Get("BNT162b2_5UTR"), u3 = Get("BNT162b2_3UTR");

        Assert.That(u5.Sequence, Is.EqualTo(Rows.ElementSeq("BNT162b2_5UTR")), "E9/D1: 5'UTR = WHO INN 11889 positions 3-54");
        Assert.That(u3.Sequence, Is.EqualTo(Rows.ElementSeq("BNT162b2_3UTR")), "E9/D1: 3'UTR = WHO INN 11889 positions 3880-4174");
        Assert.That(u5.Sequence, Has.Length.EqualTo(52), "E9: 5'UTR 52 nt");
        Assert.That(u3.Sequence, Has.Length.EqualTo(295), "E9: 3'UTR 295 nt");
        Assert.That(u5.Sequence, Does.StartWith("GAATAAAC").And.EndWith("CCACC"), "TestSpec M1: 5'UTR GAATAAAC...CCACC");
        Assert.That(u5.Part, Is.EqualTo(UtrPart.FivePrime));
        Assert.That(u3.Part, Is.EqualTo(UtrPart.ThreePrime));
    }

    // M2 - library 5'UTR and the 290-nt prefix of the 3'UTR equal the flanks of the GenBank vaccine records.
    [TestCase("PP544446.1")]
    [TestCase("PP544445.1")]
    public void Bnt162b2Utrs_MatchGenBankRecordFlanks(string accession)
    {
        JsonElement cc = Rows.ById("crosscheck", accession);

        Assert.That(cc.GetProperty("utr5_equals_who").GetBoolean(), Is.True, $"{accession}: record 5' flank equals WHO 5'UTR (oracle crosscheck)");
        Assert.That(cc.GetProperty("utr5_len").GetInt32(), Is.EqualTo(Get("BNT162b2_5UTR").Sequence.Length), $"{accession}: 5'UTR length");
        Assert.That(cc.GetProperty("utr3_prefix_equals_who").GetBoolean(), Is.True, $"{accession}: record 3' flank equals WHO 3'UTR prefix (oracle)");
        Assert.That(cc.GetProperty("utr3_prefix_len_equal").GetInt32(), Is.EqualTo(290), $"{accession}: 290 nt compared");
        Assert.That(Get("BNT162b2_3UTR").Sequence.Length - 5, Is.EqualTo(cc.GetProperty("utr3_record_len_after_second_stop").GetInt32()),
            $"{accession}: record ends 5 nt before the WHO 3'UTR end (E11)");
    }

    // M3 - AES [6,142) 136 nt, 134/136 identities vs NM_001130.6; mtRNR1 [142,281) 139 nt, 139/139 vs NC_012920.1.
    [Test]
    public void Bnt162b2ThreePrimeUtr_Segments_AesAndMtRnr1()
    {
        UtrElement u3 = Get("BNT162b2_3UTR");
        UtrSegment aes = u3.Segments.Single(s => s.Reference == "NM_001130.6");
        UtrSegment mt = u3.Segments.Single(s => s.Reference == "NC_012920.1");
        JsonElement aesRow = Rows.ById("alignment", "BNT162b2_3UTR_vs_AES");
        JsonElement mtRow = Rows.ById("alignment", "BNT162b2_3UTR_vs_mtRNR1");

        Assert.That((aes.Start, aes.End), Is.EqualTo((6, 142)), "E12 pt 3/E14: AES segment [6,142)");
        Assert.That(aes.End - aes.Start, Is.EqualTo(136), "E9 pt 1: 136 nt");
        Assert.That(aes.Identities, Is.EqualTo(134), "E14 pt 2: 134/136 identities (two substitutions)");
        Assert.That(aes.AlignedLength, Is.EqualTo(136));
        Assert.That((mt.Start, mt.End), Is.EqualTo((142, 281)), "E13 pt 1: mtRNR1 segment [142,281)");
        Assert.That(mt.Identities, Is.EqualTo(139), "E14: 139/139");
        Assert.That(mt.AlignedLength, Is.EqualTo(139));
        Assert.That(aes.Start, Is.EqualTo(aesRow.GetProperty("q_start").GetInt32()), "oracle alignment q_start");
        Assert.That(aes.End, Is.EqualTo(aesRow.GetProperty("q_end").GetInt32()), "oracle alignment q_end");
        Assert.That(aes.Identities, Is.EqualTo(aesRow.GetProperty("identities").GetInt32()), "oracle identities");
        Assert.That(mt.Start, Is.EqualTo(mtRow.GetProperty("q_start").GetInt32()), "oracle alignment q_start");
        Assert.That(mt.End, Is.EqualTo(mtRow.GetProperty("q_end").GetInt32()), "oracle alignment q_end");
        Assert.That(mt.Identities, Is.EqualTo(mtRow.GetProperty("identities").GetInt32()), "oracle identities");
        Assert.That(u3.Sequence.Substring(aes.Start, aes.End - aes.Start), Is.EqualTo(Rows.Str(aesRow, "seq")),
            "the aligned query block is the 3'UTR slice");
    }

    // M4 - mRNA-1273 UTRs: 56 nt and 116 nt; 3'UTR starts TAATAG and has no ATG (Moderna 3.2.S.1.2).
    [Test]
    public void Mrna1273Utrs_EqualOracleRows()
    {
        UtrElement u5 = Get("mRNA-1273_5UTR"), u3 = Get("mRNA-1273_3UTR");

        Assert.That(u5.Sequence, Is.EqualTo(Rows.ElementSeq("mRNA-1273_5UTR")), "E10: positions 3-58");
        Assert.That(u3.Sequence, Is.EqualTo(Rows.ElementSeq("mRNA-1273_3UTR")), "E10: positions 3881-3996");
        Assert.That(u5.Sequence, Has.Length.EqualTo(56), "E10 pt 1: 56 nt");
        Assert.That(u3.Sequence, Has.Length.EqualTo(116), "E10 pt 2: 116 nt");
        Assert.That(u3.Sequence, Does.StartWith("TAATAG"), "E10: two stop codons added at the 3'UTR start");
        Assert.That(u3.Sequence, Does.Not.Contain("ATG"), "E10: one AUG removed from the HBA1-derived 3'UTR");
    }

    // M5 - globin UTRs equal the RefSeq rows; lengths 37/111, 37/110, 50/134; HBA1 5'UTR == HBA2 5'UTR; ATG positions.
    [Test]
    public void GlobinUtrs_EqualRefSeqRows_AndLengths()
    {
        (string Id, int Len)[] expected =
        [
            ("HBA1_5UTR", 37), ("HBA1_3UTR", 111), ("HBA2_5UTR", 37), ("HBA2_3UTR", 110), ("HBB_5UTR", 50), ("HBB_3UTR", 134)
        ];
        foreach ((string id, int len) in expected)
        {
            Assert.That(Get(id).Sequence, Is.EqualTo(Rows.ElementSeq(id)), $"{id}: RefSeq row (E14)");
            Assert.That(Get(id).Sequence, Has.Length.EqualTo(len), $"{id}: length (E14)");
        }
        Assert.That(Get("HBA1_5UTR").Sequence, Is.EqualTo(Get("HBA2_5UTR").Sequence), "E14: HBA1 and HBA2 share the 5'UTR");
        Assert.That(Get("HBA1_3UTR").Sequence.IndexOf("ATG", StringComparison.Ordinal), Is.EqualTo(18), "E14 pt 3: HBA1 3'UTR ATG at 18");
        Assert.That(Get("HBB_3UTR").Sequence.IndexOf("ATG", StringComparison.Ordinal), Is.EqualTo(76), "E14: HBB 3'UTR ATG at 76");
    }

    // M5 / D1 - every 3'UTR ATG position equals the oracle utr3_aug row (0-based).
    [Test]
    public void ThreePrimeUtrs_AtgPositions_EqualOracle()
    {
        foreach (string id in Rows.ThreePrimeIds)
        {
            int[] expected = Rows.ById("utr3_aug", id).GetProperty("aug_positions").EnumerateArray().Select(e => e.GetInt32()).ToArray();
            string s = Get(id).Sequence;
            int[] actual = Enumerable.Range(0, s.Length - 2).Where(i => string.CompareOrdinal(s, i, "ATG", 0, 3) == 0).ToArray();

            Assert.That(actual, Is.EqualTo(expected), $"{id}: ATG positions (oracle utr3_aug)");
        }
    }

    // M6 / INV-1 / INV-2 - hygiene: ACGT only, non-empty Source, unique Id, ten elements, segments inside the element.
    [Test]
    public void Library_Hygiene()
    {
        IReadOnlyList<UtrElement> lib = MrnaUtrDesign.Library;

        Assert.That(lib, Has.Count.EqualTo(10), "TestSpec M6: 5 five-prime + 5 three-prime; BLOCKED hBg/2hBg are absent");
        Assert.That(lib.Count(e => e.Part == UtrPart.FivePrime), Is.EqualTo(5));
        Assert.That(lib.Count(e => e.Part == UtrPart.ThreePrime), Is.EqualTo(5));
        Assert.That(lib.Select(e => e.Id).Distinct(StringComparer.OrdinalIgnoreCase).Count(), Is.EqualTo(10), "unique ids");
        foreach (UtrElement e in lib)
        {
            Assert.That(e.Sequence, Does.Match("^[ACGT]+$"), $"{e.Id}: DNA alphabet ACGT only (INV-1)");
            Assert.That(e.Source, Is.Not.Empty, $"{e.Id}: Source citation (INV-1)");
            Assert.That(e.Sequence, Is.EqualTo(Rows.ElementSeq(e.Id)), $"{e.Id}: equals the oracle row (INV-1)");
            foreach (UtrSegment s in e.Segments)
            {
                Assert.That(s.Start, Is.GreaterThanOrEqualTo(0), $"{e.Id}/{s.Name}: start (INV-2)");
                Assert.That(s.End, Is.LessThanOrEqualTo(e.Sequence.Length), $"{e.Id}/{s.Name}: end (INV-2)");
                Assert.That(s.Start, Is.LessThan(s.End), $"{e.Id}/{s.Name}: non-empty (INV-2)");
                Assert.That(s.AlignedLength, Is.EqualTo(s.End - s.Start), $"{e.Id}/{s.Name}: aligned length (INV-2)");
                Assert.That(s.Identities, Is.LessThanOrEqualTo(s.AlignedLength), $"{e.Id}/{s.Name}: identities (INV-2)");
            }
        }
    }

    // M6 - Find is case-insensitive; an unknown id (and the BLOCKED hBg element) is null.
    [Test]
    public void Find_CaseInsensitive_UnknownIsNull()
    {
        Assert.That(MrnaUtrDesign.Find("bnt162b2_5utr"), Is.Not.Null, "case-insensitive lookup");
        Assert.That(MrnaUtrDesign.Find("BNT162B2_5UTR")!.Id, Is.EqualTo("BNT162b2_5UTR"));
        Assert.That(MrnaUtrDesign.Find("does-not-exist"), Is.Null);
        Assert.That(MrnaUtrDesign.Find("hBg_3UTR"), Is.Null, "Evidence BLOCKED table: hBg of Holtkamp/Orlandini is not in the library");
        Assert.That(MrnaUtrDesign.Find("2hBg_3UTR"), Is.Null, "Evidence BLOCKED table: 2hBg");
    }

    #endregion

    #region Cross-checks

    // S4 - WHO vs plasmid record: second stop TGA, 5'UTR equal, 290 nt equal.
    [Test]
    public void WhoVsPlasmid_CrossCheckRows()
    {
        foreach (JsonElement r in Rows.OfKind("crosscheck"))
        {
            string id = Rows.Str(r, "id");
            Assert.That(Rows.Str(r, "second_stop"), Is.EqualTo("TGA"), $"{id}: second stop codon TGA (E11)");
            Assert.That(r.GetProperty("utr5_equals_who").GetBoolean(), Is.True, $"{id}: 5'UTR equal (E11)");
            Assert.That(r.GetProperty("utr3_prefix_len_equal").GetInt32(), Is.EqualTo(290), $"{id}: 290 nt equal (E11)");
        }
    }

    // S5 - HBA1 -> mRNA-1273 3'UTR: an ATG is removed; 108/110 identities in the oracle alignment.
    [Test]
    public void Hba1To1273_AugRemoved()
    {
        Assert.That(Get("HBA1_3UTR").Sequence, Does.Contain("ATG"), "E14: HBA1 3'UTR has an ATG");
        Assert.That(Get("mRNA-1273_3UTR").Sequence, Does.Not.Contain("ATG"), "E10 pt 2: removed in mRNA-1273");
        JsonElement row = Rows.ById("alignment", "mRNA-1273_3UTR_vs_HBA1_3UTR");
        Assert.That(row.GetProperty("identities").GetInt32(), Is.EqualTo(108), "E10/E14: 108/110 identities (oracle alignment)");
        Assert.That(row.GetProperty("aligned_len").GetInt32(), Is.EqualTo(110), "E10/E14: 110 aligned columns");
    }

    #endregion

    #region Immutability

    // S8 - the library is read-only and repeated calls are equal.
    [Test]
    public void Library_IsReadOnly_AndStable()
    {
        Assert.That(MrnaUtrDesign.Library, Is.Not.InstanceOf<List<UtrElement>>(), "exposed as IReadOnlyList");
        Assert.That(MrnaUtrDesign.Library.Select(e => e.Sequence), Is.EqualTo(MrnaUtrDesign.Library.Select(e => e.Sequence).ToArray()));
        Assert.That(Get("BNT162b2_3UTR").Segments, Is.Not.InstanceOf<List<UtrSegment>>(), "segments exposed read-only");
    }

    #endregion
}
