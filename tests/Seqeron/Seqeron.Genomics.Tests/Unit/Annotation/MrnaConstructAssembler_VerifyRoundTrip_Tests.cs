// MRNA-ASSEMBLE-001 - Round-trip translation check of a CDS against the planned protein (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Oracle:   tools/review/oracles/B32/mrna_assemble_oracle.py (independent Python / Biopython 1.89; no C# output is an expected value)
//           -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Source: Biopython 1.89 Seq.translate(cds=True) / to_stop (reference implementation, messages recorded verbatim in the corpus row negative_controls).
//         https://pypi.org/project/biopython/1.89/
//         WHO INN 11889 (two tandem stop codons 3874-3879). https://berthub.eu/articles/11889.doc
//         NEOANTIGEN_VACCINE_GAP_ANALYSIS item 74: translating the construct gives exactly the planned epitopes.
// Rules R4 (CDS shape) and R7 (round trip, never repaired) of the Evidence file.

using static Seqeron.Genomics.Tests.Unit.Annotation.MrnaConstructAssembler_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_VerifyRoundTrip_Tests
{
    private static JsonCase Case(string label) =>
        new(OfKind("negative_controls").Single().GetProperty("cases").EnumerateArray().Single(c => c.GetProperty("label").GetString() == label));

    private readonly struct JsonCase(System.Text.Json.JsonElement row)
    {
        public string Cds => row.GetProperty("cds").GetString()!;
        public string ToStop => row.GetProperty("toStop").GetString()!;
        public string Full => row.GetProperty("full").GetString()!;
        public string? Error => row.GetProperty("error").GetString();
    }

    private static string BaseProtein => OfKind("negative_controls").Single().GetProperty("baseProtein").GetString()!;

    private static RoundTripReport Verify(string label) => MrnaConstructAssembler.VerifyRoundTrip(Case(label).Cds, BaseProtein);

    private static IEnumerable<string> Codes(RoundTripReport r) => r.Issues.Select(i => i.Code);

    #region VerifyRoundTrip(cds, plannedProtein, epitopeSpans) - valid inputs (M3, M5)

    // M3 / D3 - the valid control (arbitrary first-codon back-translation of MKLVAAGGSKR + TGA): matches, no issue.
    [Test]
    public void VerifyRoundTrip_ValidCds_MatchesWithoutIssue()
    {
        var c = Case("valid");
        var r = MrnaConstructAssembler.VerifyRoundTrip(c.Cds, BaseProtein);
        Assert.Multiple(() =>
        {
            Assert.That(r.TranslatedToStop, Is.EqualTo(c.ToStop).And.EqualTo("MKLVAAGGSKR"), "oracle toStop (Biopython translate(to_stop=True))");
            Assert.That(r.TranslatedFull, Is.EqualTo(c.Full), "oracle full translation MKLVAAGGSKR*");
            Assert.That(r.Matches, Is.True, "R7: translation = planned protein");
            Assert.That(r.StartsWithAtg, Is.True, "R4");
            Assert.That(r.FrameOk, Is.True, "36 nt = 12 codons");
            Assert.That(r.StopCodonCount, Is.EqualTo(1), "one terminal TGA");
            Assert.That(r.InternalStopIndex, Is.Null, "no stop before the terminal run");
            Assert.That(r.Issues, Is.Empty, "no issue");
            Assert.That(r.IsValid, Is.True, "valid");
            Assert.That(c.Error, Is.Null, "Biopython translate(cds=True) accepts it too (S6 pt 1)");
        });
    }

    // M5 / D3 - synonymous change at codon 2 (AAA -> AAG, both Lys) keeps the round trip.
    [Test]
    public void VerifyRoundTrip_SynonymousSwap_StillMatches()
    {
        var c = Case("synonymous_swap");
        var r = MrnaConstructAssembler.VerifyRoundTrip(c.Cds, BaseProtein);
        Assert.Multiple(() =>
        {
            Assert.That(c.Cds, Is.Not.EqualTo(Case("valid").Cds), "the nucleotide sequence did change");
            Assert.That(r.TranslatedToStop, Is.EqualTo(c.ToStop), "oracle toStop = unchanged protein");
            Assert.That(r.Matches, Is.True, "D3: synonymous change keeps the round trip");
            Assert.That(r.Issues, Is.Empty, "no issue");
        });
    }

    // M3 / S1 pt 4 - the WHO two-stop ending TGATGA is valid for the unit (no stop BEFORE the terminal run) although Biopython cds=True rejects it (corner case 1).
    [Test]
    public void VerifyRoundTrip_TwoTandemStops_AreOneTerminalRun()
    {
        var r = MrnaConstructAssembler.VerifyRoundTrip("ATGAAATGATGA", "MK");
        Assert.Multiple(() =>
        {
            Assert.That(r.Matches, Is.True, "MK");
            Assert.That(r.StopCodonCount, Is.EqualTo(2), "terminal run TGA TGA");
            Assert.That(r.InternalStopIndex, Is.Null, "the first TGA is part of the terminal run");
            Assert.That(r.IsValid, Is.True, "Evidence corner case 1");
            Assert.That(r.TranslatedFull, Is.EqualTo("MK**"), "hand");
            Assert.That(Bnt.GetProperty("biopythonCdsCheckTwoStops").GetString(), Does.Contain("Extra in frame stop codon 'TGA' found."), "S6 pt 1: Biopython refuses the same ending");
        });
    }

    // M3 - the real WHO CDS (1273 codons + TGATGA) verifies against the WHO protein; spans cut the whole protein.
    [Test]
    public void VerifyRoundTrip_Bnt162b2Cds_MatchesWhoProtein()
    {
        var bnt = Bnt;
        string protein = Str(bnt, "protein");
        var r = MrnaConstructAssembler.VerifyRoundTrip(Str(bnt, "cds"), protein, [(0, 16), (16, protein.Length)]);
        Assert.Multiple(() =>
        {
            Assert.That(protein, Has.Length.EqualTo(1273), "WHO: 1273 residues");
            Assert.That(r.Matches, Is.True, "round trip of the published CDS");
            Assert.That(r.StopCodonCount, Is.EqualTo(2), "WHO 3874-3879");
            Assert.That(r.RecoveredEpitopes, Is.EqualTo(new[] { protein[..16], protein[16..] }), "pieces cut at the spans");
            Assert.That(r.IsValid, Is.True, "valid");
        });
    }

    // M3 - epitopes cut from the translation at the reported spans equal the planned epitopes (W1).
    [Test]
    public void VerifyRoundTrip_WithSpans_RecoversThePlannedEpitopes()
    {
        var row = Worked(W1);
        var r = MrnaConstructAssembler.VerifyRoundTrip(Str(row, "cds"), Str(row, "plannedProtein"), Spans(row, "epitopeSpansInProtein"));
        Assert.Multiple(() =>
        {
            Assert.That(r.RecoveredEpitopes, Is.EqualTo(Strs(row, "epitopes")), "INV-1: epitopes at the spans = planned epitopes");
            Assert.That(r.Matches, Is.True, "round trip");
            Assert.That(r.TranslatedToStop, Is.EqualTo(Str(row, "translateToStop")), "oracle");
        });
    }

    #endregion

    #region VerifyRoundTrip - failure detection (M4, D3)

    // M4 - non-synonymous codon 2 (AAA Lys -> GAA Glu): protein MELVAAGGSKR vs MKLVAAGGSKR.
    [Test]
    public void VerifyRoundTrip_NonSynonymousCodon_IsProteinMismatch()
    {
        var c = Case("nonsynonymous_codon2");
        var r = Verify("nonsynonymous_codon2");
        Assert.Multiple(() =>
        {
            Assert.That(r.TranslatedToStop, Is.EqualTo("MELVAAGGSKR").And.EqualTo(c.ToStop), "oracle toStop");
            Assert.That(r.Matches, Is.False, "protein differs");
            Assert.That(Codes(r), Does.Contain("PROTEIN_MISMATCH"), "issue code");
            Assert.That(r.IsValid, Is.False, "an Error, never repaired (R7)");
            Assert.That(c.Error, Is.Null, "Biopython cds=True does NOT see this (it only checks shape): the unit's plan check is stricter");
        });
    }

    // M4 - internal TAA at codon index 4: to-stop protein MKLV, Biopython: "Extra in frame stop codon 'TAA' found."
    [Test]
    public void VerifyRoundTrip_InternalStop_ReportedAtCodonIndex()
    {
        var c = Case("internal_stop_codon5");
        var r = Verify("internal_stop_codon5");
        Assert.Multiple(() =>
        {
            Assert.That(r.TranslatedToStop, Is.EqualTo("MKLV").And.EqualTo(c.ToStop), "oracle toStop");
            Assert.That(r.TranslatedFull, Is.EqualTo(c.Full).And.EqualTo("MKLV*AGGSKR*"), "oracle full");
            Assert.That(r.InternalStopIndex, Is.EqualTo(4), "hand: codons ATG AAA CTA GTA | TAA -> index 4 (0-based)");
            Assert.That(Codes(r), Does.Contain("INTERNAL_STOP"), "issue code");
            Assert.That(r.IsValid, Is.False, "invalid");
            Assert.That(c.Error, Does.Contain("Extra in frame stop codon 'TAA' found."), "Biopython refusal for the same input (corpus)");
        });
    }

    // M4 - GTG first codon (Val, not a start): Biopython "First codon 'GTG' is not a start codon". TTG: Biopython accepts, the unit requires ATG (S6 pt 2).
    [TestCase("no_start_GTG", "First codon 'GTG' is not a start codon")]
    [TestCase("start_TTG_biopython_accepts", null)]
    public void VerifyRoundTrip_NonAtgStart_IsNoStartAtg(string label, string? biopythonMessage)
    {
        var c = Case(label);
        var r = Verify(label);
        Assert.Multiple(() =>
        {
            Assert.That(r.StartsWithAtg, Is.False, $"{label}: R4 requires ATG");
            Assert.That(Codes(r), Does.Contain("NO_START_ATG"), $"{label}: issue code");
            Assert.That(r.IsValid, Is.False, $"{label}: invalid");
            if (biopythonMessage is null)
                Assert.That(c.Error, Is.Null, "S6 pt 2: TTG is a table-1 start for Biopython (corpus: error = null), the unit is stricter");
            else
                Assert.That(c.Error, Does.Contain(biopythonMessage), "Biopython message (corpus)");
        });
    }

    // M4 - one nucleotide deleted (35 nt): NOT_MULTIPLE_OF_THREE; Biopython "Sequence length 35 is not a multiple of three".
    [Test]
    public void VerifyRoundTrip_Frameshift_IsNotMultipleOfThree()
    {
        var c = Case("frame_shift_delete_nt");
        var r = Verify("frame_shift_delete_nt");
        Assert.Multiple(() =>
        {
            Assert.That(c.Cds, Has.Length.EqualTo(35), "D3: 36 - 1 nt");
            Assert.That(r.FrameOk, Is.False, "length 35");
            Assert.That(Codes(r), Does.Contain("NOT_MULTIPLE_OF_THREE"), "issue code");
            Assert.That(r.IsValid, Is.False, "invalid");
            Assert.That(c.Error, Does.Contain("Sequence length 35 is not a multiple of three"), "Biopython message (corpus)");
        });
    }

    // M4 - terminal stop removed: NO_TERMINAL_STOP; Biopython "Final codon 'AGA' is not a stop codon".
    [Test]
    public void VerifyRoundTrip_NoTerminalStop_IsReported()
    {
        var c = Case("no_terminal_stop");
        var r = Verify("no_terminal_stop");
        Assert.Multiple(() =>
        {
            Assert.That(r.StopCodonCount, Is.Zero, "no stop codon");
            Assert.That(r.TranslatedToStop, Is.EqualTo(c.ToStop), "oracle toStop (the protein itself is intact)");
            Assert.That(Codes(r), Does.Contain("NO_TERMINAL_STOP"), "issue code");
            Assert.That(r.IsValid, Is.False, "invalid");
            Assert.That(c.Error, Does.Contain("Final codon 'AGA' is not a stop codon"), "Biopython message (corpus)");
        });
    }

    // Consistency with the reference implementation: whenever Biopython refuses the shape, the unit's report is invalid too.
    [Test]
    public void VerifyRoundTrip_EveryBiopythonRefusal_IsAlsoInvalidHere()
    {
        var cases = OfKind("negative_controls").Single().GetProperty("cases").EnumerateArray().ToList();
        Assert.That(cases, Has.Count.EqualTo(8), "D3: eight controls");
        foreach (var row in cases)
        {
            string label = row.GetProperty("label").GetString()!;
            bool biopythonRefuses = row.GetProperty("error").ValueKind != System.Text.Json.JsonValueKind.Null;
            var r = MrnaConstructAssembler.VerifyRoundTrip(row.GetProperty("cds").GetString()!, BaseProtein);
            if (biopythonRefuses)
                Assert.That(r.IsValid, Is.False, $"{label}: Biopython refuses ({row.GetProperty("error").GetString()}), so must the unit");
        }
    }

    // The corpus' start / stop codon lists of the standard table (S6 pt 2) are what the rule R4 text refers to.
    [Test]
    public void OracleNegativeControls_RecordTheStandardTableCodonSets()
    {
        var row = OfKind("negative_controls").Single();
        Assert.Multiple(() =>
        {
            Assert.That(row.GetProperty("startCodonsTable1").EnumerateArray().Select(e => e.GetString()), Is.EquivalentTo(new[] { "TTG", "CTG", "ATG" }), "S6 pt 2");
            Assert.That(row.GetProperty("stopCodonsTable1").EnumerateArray().Select(e => e.GetString()), Is.EquivalentTo(new[] { "TAA", "TAG", "TGA" }), "S6 pt 2");
        });
    }

    #endregion

    #region VerifyRoundTrip - argument contracts

    [Test]
    public void VerifyRoundTrip_NullArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => MrnaConstructAssembler.VerifyRoundTrip(null!, "MK"), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null cds");
            Assert.That(() => MrnaConstructAssembler.VerifyRoundTrip("ATGAAATGA", null!), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null protein");
        });
    }

    [Test]
    public void VerifyRoundTrip_SpanOutsideProtein_Throws() =>
        Assert.That(() => MrnaConstructAssembler.VerifyRoundTrip("ATGAAATGA", "MK", [(0, 5)]),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "an epitope span must lie inside the planned protein (0-based, end-exclusive)");

    #endregion
}
