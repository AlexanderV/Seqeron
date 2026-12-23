// MRNA-SIGNAL-001 — Signal peptide and MITD insertion around an epitope string
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-SIGNAL-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-SIGNAL-001.md
// Oracle:   tools/review/oracles/B32/mrna_signal_oracle.py (independent of the C# code) -> TestData/MrnaSignal/mrna_signal_oracle.jsonl.gz
// Source: Kreiter S et al. (2008). J Immunol 180:309. https://doi.org/10.4049/jimmunol.180.1.309
//         Nature 2026, individualized mRNA vaccines (TNBC), Methods. https://doi.org/10.1038/s41586-025-10004-2
//         UniProtKB P00750 (tPA 1..22), P01661 (Ig kappa 1..20), P10321, P01889. https://rest.uniprot.org/
//         IPD-IMGT/HLA hla_prot.fasta. https://github.com/ANHIG/IMGTHLA
//         pSecTag2/Hygro manual (Thermo Fisher). https://assets.thermofisher.com/TFS-Assets/LSG/manuals/psectag2hygro_man.pdf
//         Vormehr M et al. (2015). J Immunol Res 2015:595363. https://doi.org/10.1155/2015/595363

using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.MolTools;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaSignal_Insert_Tests
{
    private const string OracleFile = "mrna_signal_oracle.jsonl";
    private const string Payload = "NLVPMVATVGILGFVFTL"; // NLVPMVATV (UniProt P06725 495..503) + GILGFVFTL (P03485 58..66), oracle epitope rows
    private const string MitdAa = "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA";

    private static readonly List<JsonElement> Rows = OracleData.ReadRows(OracleFile);

    private static JsonElement ElementRow(string id) =>
        Rows.Single(r => r.GetProperty("kind").GetString() == "element" && r.GetProperty("id").GetString() == id);

    private static IEnumerable<JsonElement> ConstructRows() =>
        Rows.Where(r => r.GetProperty("kind").GetString() == "construct");

    private static SignalElement SignalByName(string name) => name switch
    {
        "SEC" => MrnaSignal.Sec,
        "tPA" => MrnaSignal.Tpa,
        "IgKappa" => MrnaSignal.IgKappa,
        _ => throw new ArgumentOutOfRangeException(nameof(name), name, "unknown signal id in the oracle"),
    };

    public static IEnumerable<TestCaseData> OracleConstructs()
    {
        foreach (var r in ConstructRows())
        {
            string sig = r.GetProperty("signal").GetString()!;
            bool mitd = r.GetProperty("mitd").GetBoolean();
            yield return new TestCaseData(sig, mitd).SetName($"Insert_OracleConstruct_{sig}_Mitd{mitd}");
        }
    }

    private static JsonElement ConstructRow(string signal, bool mitd) =>
        ConstructRows().Single(r => r.GetProperty("signal").GetString() == signal && r.GetProperty("mitd").GetBoolean() == mitd);

    #region Elements (M1-M4, M14, C1, C3)

    // M1 - tPA signal peptide = UniProt P00750 SIGNAL 1..22
    [Test]
    public void Tpa_IsUniProtP00750Signal_1_22()
    {
        var row = ElementRow("tPA");
        Assert.That(MrnaSignal.Tpa.AminoAcids, Is.EqualTo(row.GetProperty("aa").GetString()).And.EqualTo("MDAMKRGLCCVLLLCGAVFVSP"),
            "UniProt P00750 SIGNAL 1..22 (oracle row tPA)");
        Assert.That(MrnaSignal.Tpa.AminoAcids, Has.Length.EqualTo(22), "UniProt P00750 SIGNAL 1..22 spans 22 residues");
        Assert.That(MrnaSignal.Tpa.Name, Is.EqualTo("tPA"), "Evidence element table name");
    }

    // M2 - Ig kappa leader = UniProt P01661 SIGNAL 1..20
    [Test]
    public void IgKappa_IsUniProtP01661Signal_1_20()
    {
        var row = ElementRow("IgKappa");
        Assert.That(MrnaSignal.IgKappa.AminoAcids, Is.EqualTo(row.GetProperty("aa").GetString()).And.EqualTo("METDTLLLWVLLLWVPGSTG"),
            "UniProt P01661 SIGNAL 1..20 (oracle row IgKappa)");
        Assert.That(MrnaSignal.IgKappa.AminoAcids, Has.Length.EqualTo(20), "UniProt P01661 SIGNAL 1..20 spans 20 residues");
        Assert.That(MrnaSignal.IgKappa.Name, Is.EqualTo("IgKappa"), "Evidence element table name");
    }

    // M3 - SEC = HLA-C signal 1..24 + GS as printed in Nature 2026 Methods
    [Test]
    public void Sec_IsPublishedSecretorySignal()
    {
        var row = ElementRow("SEC");
        Assert.That(MrnaSignal.Sec.AminoAcids, Is.EqualTo(row.GetProperty("aa").GetString()).And.EqualTo("MRVMAPRTLILLLSGALALTETWAGS"),
            "Nature 2026 Methods (ref. 10 = Kreiter 2008); IMGT/HLA HLA-C 1..24 + GS (oracle row SEC)");
        Assert.That(MrnaSignal.Sec.AminoAcids, Has.Length.EqualTo(26), "24-residue HLA-C signal + the two residues GS (Evidence A2)");
        Assert.That(MrnaSignal.Sec.AminoAcids[24..], Is.EqualTo(row.GetProperty("tail_gs").GetString()).And.EqualTo("GS"),
            "oracle row SEC tail_gs: the trailing GS is retained");
        Assert.That(MrnaSignal.Sec.Name, Is.EqualTo("SEC"), "Evidence element table name");
    }

    // M4 - MITD = HLA-B*15:01 residues 308..362 as printed in Nature 2026 Methods
    [Test]
    public void Mitd_IsPublished55ResidueTraffickingDomain()
    {
        var row = ElementRow("MITD");
        Assert.That(MrnaSignal.Mitd.AminoAcids, Is.EqualTo(row.GetProperty("aa").GetString()).And.EqualTo(MitdAa),
            "Nature 2026 Methods; IMGT/HLA B*15:01 308..362 (oracle row MITD)");
        Assert.That(MrnaSignal.Mitd.AminoAcids, Has.Length.EqualTo(55),
            "oracle row MITD length = 362 - 308 + 1");
        Assert.That(row.GetProperty("length").GetInt32(), Is.EqualTo(55), "oracle row MITD length field");
    }

    // M14 - SignalPeptides = [tPA, IgKappa, SEC] in this order
    [Test]
    public void SignalPeptides_ListsTpaIgKappaSec_InOrder()
    {
        Assert.That(MrnaSignal.SignalPeptides.Select(s => s.Name), Is.EqualTo(new[] { "tPA", "IgKappa", "SEC" }),
            "Evidence element table order tPA, IgKappa, SEC");
        Assert.That(MrnaSignal.SignalPeptides.Select(s => s.AminoAcids),
            Is.EqualTo(new[] { ElementRow("tPA").GetProperty("aa").GetString(), ElementRow("IgKappa").GetProperty("aa").GetString(), ElementRow("SEC").GetProperty("aa").GetString() }),
            "oracle element rows");
    }

    // INV-6 - the element strings contain only the 20 standard amino acids, no '*'
    [Test]
    public void Elements_ContainOnlyStandardAminoAcids()
    {
        foreach (var e in MrnaSignal.SignalPeptides.Append(MrnaSignal.Mitd))
        {
            Assert.That(e.AminoAcids.All("ACDEFGHIKLMNPQRSTVWY".Contains), Is.True,
                $"INV-6: {e.Name} holds only the 20 standard amino-acid letters (Evidence element table)");
            Assert.That(e.Source, Is.Not.Null.And.Not.Empty, $"{e.Name} carries its source");
        }
    }

    // C1 - MITD placement in HLA-B: 308..362, TM segment (UniProt P01889 TRANSMEM 310..333) = MITD residues 3..26
    [Test]
    public void Mitd_PlacementInHlaB_MatchesOracle()
    {
        var row = ElementRow("MITD");
        int start = row.GetProperty("b1501_start").GetInt32();
        int end = row.GetProperty("b1501_end").GetInt32();
        Assert.That(start, Is.EqualTo(308), "oracle: MITD found at B*15:01 residue 308");
        Assert.That(end, Is.EqualTo(row.GetProperty("b1501_len").GetInt32()).And.EqualTo(362), "oracle: MITD ends at the HLA-B C terminus (length 362)");
        Assert.That(MrnaSignal.Mitd.AminoAcids, Has.Length.EqualTo(end - start + 1), "MITD length = 362 - 308 + 1 = 55");
        var tm = row.GetProperty("uniprot_P01889_transmem");
        Assert.That(tm[0].GetInt32() - start + 1, Is.EqualTo(3), "UniProt P01889 TRANSMEM 310..333: first TM residue is MITD residue 3");
        Assert.That(tm[1].GetInt32() - start + 1, Is.EqualTo(26), "UniProt P01889 TRANSMEM 310..333: last TM residue is MITD residue 26");
    }

    // C3 - element strings are unchanged after calls (determinism / immutability)
    [Test]
    public void Elements_AreUnchanged_AfterInsertCalls()
    {
        string tpa = MrnaSignal.Tpa.AminoAcids, ig = MrnaSignal.IgKappa.AminoAcids, sec = MrnaSignal.Sec.AminoAcids, mitd = MrnaSignal.Mitd.AminoAcids;
        _ = MrnaSignal.Insert(Payload, MrnaSignal.Tpa);
        _ = MrnaSignal.Insert("A", MrnaSignal.IgKappa, addMitd: false);
        _ = MrnaSignal.Insert(Payload.ToLowerInvariant(), MrnaSignal.Sec);
        Assert.That((MrnaSignal.Tpa.AminoAcids, MrnaSignal.IgKappa.AminoAcids, MrnaSignal.Sec.AminoAcids, MrnaSignal.Mitd.AminoAcids),
            Is.EqualTo((tpa, ig, sec, mitd)), "C3: calls do not change the published element strings");
    }

    #endregion

    #region Insert(string, SignalElement, bool) - oracle constructs (M5-M9)

    // M5 SEC+MITD, M6 tPA+MITD, M7 IgKappa+MITD, M8 the three with addMitd=false:
    // protein, length and 1-based inclusive spans equal the oracle rows (plain string concatenation, Kreiter 2008 / Nature 2026)
    [TestCaseSource(nameof(OracleConstructs))]
    public void Insert_MatchesOracleConstruct(string signal, bool addMitd)
    {
        var row = ConstructRow(signal, addMitd);
        var c = MrnaSignal.Insert(row.GetProperty("payload").GetString()!, SignalByName(signal), addMitd);

        Assert.That(c.Protein, Is.EqualTo(row.GetProperty("protein").GetString()), "oracle construct row: signal + payload [+ MITD]");
        Assert.That(c.Protein, Has.Length.EqualTo(row.GetProperty("length").GetInt32()), "oracle construct row length (INV-2)");
        Assert.That(c.SignalPeptideLength, Is.EqualTo(row.GetProperty("signal_length").GetInt32()), "oracle signal_length (A3: element length)");
        Assert.That(c.PayloadStart, Is.EqualTo(row.GetProperty("payload_start").GetInt32()), "oracle payload_start (1-based)");
        Assert.That(c.PayloadEnd, Is.EqualTo(row.GetProperty("payload_start").GetInt32() + row.GetProperty("payload").GetString()!.Length - 1),
            "payload_start + payload length - 1 (INV-3)");
        if (addMitd)
        {
            Assert.That(c.MitdStart, Is.EqualTo(row.GetProperty("mitd_start").GetInt32()), "oracle mitd_start (1-based)");
            Assert.That(c.MitdEnd, Is.EqualTo(row.GetProperty("length").GetInt32()), "MitdEnd = protein length (INV-3)");
        }
        else
        {
            Assert.That(row.GetProperty("mitd_start").ValueKind, Is.EqualTo(JsonValueKind.Null), "oracle: no MITD start when mitd=false");
            Assert.That(c.MitdStart, Is.Null, "addMitd=false: MitdStart is null (oracle mitd_start null)");
            Assert.That(c.MitdEnd, Is.Null, "addMitd=false: MitdEnd is null (oracle mitd_start null)");
        }
    }

    // M5-M8 literal anchors (oracle numbers written out): lengths and spans
    [TestCase("SEC", true, 99, 27, 44, 45, 99)]
    [TestCase("tPA", true, 95, 23, 40, 41, 95)]
    [TestCase("IgKappa", true, 93, 21, 38, 39, 93)]
    [TestCase("SEC", false, 44, 27, 44, null, null)]
    [TestCase("tPA", false, 40, 23, 40, null, null)]
    [TestCase("IgKappa", false, 38, 21, 38, null, null)]
    public void Insert_LiteralOracleNumbers(string signal, bool addMitd, int length, int pStart, int pEnd, int? mStart, int? mEnd)
    {
        var c = MrnaSignal.Insert(Payload, SignalByName(signal), addMitd);
        Assert.That(c.Protein, Has.Length.EqualTo(length), "oracle construct row length (TestSpec M5-M8)");
        Assert.That((c.PayloadStart, c.PayloadEnd), Is.EqualTo((pStart, pEnd)), "oracle payload span (TestSpec M5-M8)");
        Assert.That((c.MitdStart, c.MitdEnd), Is.EqualTo((mStart, mEnd)), "oracle MITD span (TestSpec M5-M8)");
    }

    // M9 / INV-1 / INV-2 / INV-3 / INV-4 - order and bookkeeping on every construct
    [Test]
    public void Insert_Order_SignalFirst_MitdLast_ContiguousSpans()
    {
        foreach (var sig in MrnaSignal.SignalPeptides)
            foreach (bool mitd in new[] { true, false })
            {
                var c = MrnaSignal.Insert(Payload, sig, mitd);
                string ctx = $"{sig.Name}, addMitd={mitd}";
                Assert.That(c.Protein, Does.StartWith(sig.AminoAcids), $"INV-1 signal first (Kreiter 2008; Vormehr 2015): {ctx}");
                Assert.That(c.SignalPeptideLength, Is.EqualTo(sig.AminoAcids.Length), $"signal span 1..L (INV-3): {ctx}");
                Assert.That(c.PayloadStart, Is.EqualTo(sig.AminoAcids.Length + 1), $"payload starts right after the signal (INV-3): {ctx}");
                Assert.That(c.PayloadEnd, Is.EqualTo(sig.AminoAcids.Length + Payload.Length), $"payload ends after n residues (INV-3): {ctx}");
                Assert.That(c.Protein.Substring(c.PayloadStart - 1, c.PayloadEnd - c.PayloadStart + 1), Is.EqualTo(Payload), $"INV-4: {ctx}");
                Assert.That(c.Protein, Has.Length.EqualTo(sig.AminoAcids.Length + Payload.Length + (mitd ? 55 : 0)), $"INV-2: {ctx}");
                if (mitd)
                {
                    Assert.That(c.Protein, Does.EndWith(MrnaSignal.Mitd.AminoAcids), $"INV-1 MITD last (Kreiter 2008; Vormehr 2015): {ctx}");
                    Assert.That(c.MitdStart, Is.EqualTo(c.PayloadEnd + 1), $"MITD directly after the payload, disjoint (INV-3): {ctx}");
                    Assert.That(c.MitdEnd, Is.EqualTo(c.Protein.Length), $"MITD ends at the protein end (INV-3): {ctx}");
                }
                else
                {
                    Assert.That(c.Protein, Does.EndWith(Payload), $"no MITD: payload is last: {ctx}");
                }
            }
    }

    // addMitd defaults to true (signature in TestSpec section 2: addMitd = true)
    [Test]
    public void Insert_DefaultAddMitd_IsTrue()
    {
        var c = MrnaSignal.Insert(Payload, MrnaSignal.Sec);
        Assert.That(c.Protein, Is.EqualTo(ConstructRow("SEC", true).GetProperty("protein").GetString()),
            "TestSpec section 2: Insert(epitopeString, signalPeptide, addMitd = true); oracle row SEC mitd=true");
    }

    #endregion

    #region Insert - validation (M10-M13)

    // M10 - null payload / null signal
    [Test]
    public void Insert_NullPayload_ThrowsArgumentNull()
    {
        Assert.Throws<ArgumentNullException>(() => MrnaSignal.Insert(null!, MrnaSignal.Sec), "TestSpec M10: null payload (contract)");
    }

    [Test]
    public void Insert_NullSignal_ThrowsArgumentNull()
    {
        Assert.Throws<ArgumentNullException>(() => MrnaSignal.Insert(Payload, null!), "TestSpec M10: null signal (contract)");
    }

    // M11 - empty payload: the construct is leader-antigen-MITD, so an antigen is required (Kreiter 2008)
    [Test]
    public void Insert_EmptyPayload_ThrowsArgument()
    {
        Assert.Throws<ArgumentException>(() => MrnaSignal.Insert("", MrnaSignal.Sec),
            "Kreiter 2008: construct = leader - antigen - MITD; an empty antigen is invalid");
    }

    // M12 - residues outside the 20 standard amino-acid letters (INV-6)
    [TestCase("NLV*PM", TestName = "Insert_StopSymbol_Throws")]
    [TestCase("NLVXPM", TestName = "Insert_X_Throws")]
    [TestCase("NLV PM", TestName = "Insert_Whitespace_Throws")]
    [TestCase("NLVBPM", TestName = "Insert_B_Throws")]
    public void Insert_NonStandardResidue_ThrowsArgument(string payload)
    {
        Assert.Throws<ArgumentException>(() => MrnaSignal.Insert(payload, MrnaSignal.Tpa),
            $"INV-6: '{payload}' has a character outside the 20 standard amino-acid letters");
    }

    // M13 - lower case accepted and upper-cased
    [Test]
    public void Insert_LowerCasePayload_EqualsUpperCase()
    {
        var lower = MrnaSignal.Insert("nlvpmvatv", MrnaSignal.Sec);
        var upper = MrnaSignal.Insert("NLVPMVATV", MrnaSignal.Sec);
        Assert.That(lower.Protein, Is.EqualTo(upper.Protein), "TestSpec M13: lower case is accepted and upper-cased (contract)");
        Assert.That(lower.Protein, Is.EqualTo(MrnaSignal.Sec.AminoAcids + "NLVPMVATV" + MitdAa),
            "INV-1 with the oracle element strings");
        Assert.That((lower.PayloadStart, lower.PayloadEnd), Is.EqualTo((27, 35)), "26-residue SEC, 9-residue payload: 27..35 (INV-3)");
    }

    #endregion

    #region SHOULD (S1-S4)

    // S1 - pSecTag2 vector leader (nt 905-967) translates to the UniProt Ig kappa signal + D
    [Test]
    public void PSecTag2Leader_TranslatesToIgKappaPlusD()
    {
        var row = ElementRow("IgKappaPSecTag2");
        string protein = Translator.Translate(row.GetProperty("nt").GetString()!).Sequence;
        Assert.That(protein, Is.EqualTo(MrnaSignal.IgKappa.AminoAcids + "D").And.EqualTo(row.GetProperty("aa").GetString()),
            "pSecTag2/Hygro manual leader nt translated (oracle row IgKappaPSecTag2): 21 aa = UniProt 1..20 + D");
    }

    // S2 - the von Heijne predictor finds a signal peptide in each signal-bearing oracle construct (consistency; cleavage site not asserted)
    [TestCaseSource(nameof(OracleConstructs))]
    public void PredictSignalPeptide_OnConstructs_IsLikelySignal(string signal, bool addMitd)
    {
        string protein = ConstructRow(signal, addMitd).GetProperty("protein").GetString()!;
        var sp = ProteinMotifFinder.PredictSignalPeptide(protein, ProteinMotifFinder.SignalPeptideScanOptions.VonHeijne1986);
        Assert.That(sp, Is.Not.Null, $"Evidence cross-check: a signal peptide is predicted for {signal} (mitd={addMitd})");
        Assert.That(sp!.Value.IsLikelySignalPeptide, Is.True, $"Evidence cross-check (von Heijne 1986): {signal} leader is likely a signal peptide");
    }

    // S3 - the payload alone has no signal peptide (Evidence: B2M mature -5.00 style negative)
    [Test]
    public void PredictSignalPeptide_OnPayloadAlone_IsNotSignal()
    {
        var sp = ProteinMotifFinder.PredictSignalPeptide(Payload, ProteinMotifFinder.SignalPeptideScanOptions.VonHeijne1986);
        Assert.That(sp?.IsLikelySignalPeptide ?? false, Is.False, "Evidence: an 18-aa antigen string with no leader is not a signal peptide");
    }

    // S4 - single-residue payload: boundary
    [Test]
    public void Insert_SingleResiduePayload_SpansExact()
    {
        var c = MrnaSignal.Insert("A", MrnaSignal.IgKappa);
        Assert.That(c.Protein, Is.EqualTo(MrnaSignal.IgKappa.AminoAcids + "A" + MitdAa), "INV-1 with a 1-residue payload");
        Assert.That((c.PayloadStart, c.PayloadEnd, c.MitdStart, c.MitdEnd), Is.EqualTo((21, 21, 22, 76)),
            "20 + 1 + 55 = 76; payload 21..21, MITD 22..76 (INV-3)");
    }

    // S5 (XML-doc disclaimer) is a code-review item per the TestSpec; no runtime test.

    #endregion

    #region COULD (C2)

    // C2 - payload independence: INV-1..INV-4 for random payloads of length 1..200 (fixed seed)
    [Test]
    public void Insert_RandomPayloads_SatisfyInvariants()
    {
        const string aa = "ACDEFGHIKLMNPQRSTVWY";
        var rng = new Random(20261223);
        for (int n = 1; n <= 200; n++)
        {
            string payload = new(Enumerable.Range(0, n).Select(_ => aa[rng.Next(aa.Length)]).ToArray());
            var sig = MrnaSignal.SignalPeptides[n % 3];
            var c = MrnaSignal.Insert(payload, sig);
            string ctx = $"n={n}, {sig.Name}";
            Assert.That(c.Protein, Is.EqualTo(sig.AminoAcids + payload + MitdAa), $"INV-1: {ctx}");
            Assert.That(c.Protein, Has.Length.EqualTo(sig.AminoAcids.Length + n + 55), $"INV-2: {ctx}");
            Assert.That((c.PayloadStart, c.PayloadEnd), Is.EqualTo((sig.AminoAcids.Length + 1, sig.AminoAcids.Length + n)), $"INV-3: {ctx}");
            Assert.That(c.Protein.Substring(c.PayloadStart - 1, n), Is.EqualTo(payload), $"INV-4: {ctx}");
            Assert.That((c.MitdStart, c.MitdEnd), Is.EqualTo((sig.AminoAcids.Length + n + 1, c.Protein.Length)), $"INV-3 MITD: {ctx}");
        }
    }

    #endregion
}
