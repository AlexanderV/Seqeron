using NUnit.Framework;
using Seqeron.Mcp.MolTools.Models;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-ASSEMBLE-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Expected values are hand computations from the Evidence rules R1-R11 (Schubert & Kohlbacher 2016 Fig. 2 epitopes, tPA UniProtKB P00750 1..22,
// MITD Nature 2026 Methods, WHO INN 11889 element lengths); the oracle corpus is exercised by the unit tests of the algorithm project.
[TestFixture]
public class MrnaConstructAssemblerToolsTests
{
    private static readonly string[] Epitopes = { "KLLEEVLLL", "ALADGVQKV", "SVASTTTGV" };
    private static readonly string[] Linkers = { "HDH", "HH" };
    private const string Tpa = "MDAMKRGLCCVLLLCGAVFVSP";
    private const string Mitd = "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA";

    #region mrna_construct_assemble

    [Test]
    public void MrnaConstructAssemble_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, signal_peptide: "tPA"));
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_assemble(new[] { "NLVPMVATV" }, cap: "arca", five_prime_utr: "HBA1_5UTR", three_prime_utr: "HBA1_3UTR"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Array.Empty<string>()));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, "GS"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, new[] { "HH" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, signal_peptide: "bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, cap: "bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, cap: "trinucleotide"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, five_prime_utr: "nope"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, five_prime_utr: "BNT162b2_3UTR"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, five_prime_utr: "BNT162b2_5UTR", five_prime_utr_sequence: "GCC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, codon_mode: "bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, codon_mode: "supplied"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, forbidden_enzymes: new[] { "NoSuchEnzymeI" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, stop_codons: new[] { "ATG" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, modified_nucleoside: "bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(new[] { "KLLEEVLLX" }));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, modified_uridine_fraction: 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, junction_k: new[] { 0 }));
    }

    // Hand computation (W1 of the TestSpec): 22 + 9 + 3 + 9 + 2 + 9 + 55 = 109 residues, CDS 3 x 109 + 3 = 330 nt,
    // transcript 1 (leader A) + 52 (5'UTR) + 330 + 295 (3'UTR) + 110 (poly(A)) = 788 nt, template 17 + 788 + 1 + 7 = 813 nt (WHO INN 11889 lengths).
    [Test]
    public void MrnaConstructAssemble_Binding_W1HandValues()
    {
        var r = MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, signal_peptide: "tPA");
        Assert.Multiple(() =>
        {
            Assert.That(r.PlannedProtein, Is.EqualTo(Tpa + "KLLEEVLLLHDHALADGVQKVHHSVASTTTGV" + Mitd), "R1: signal + payload + MITD");
            Assert.That(r.PlannedProtein, Has.Length.EqualTo(109));
            Assert.That(r.EpitopeSpans.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (22, 31), (34, 43), (45, 54) }));
            Assert.That(r.LinkerSpans.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (31, 34), (43, 45) }));
            Assert.That(r.Leader, Is.EqualTo("A"), "R3: AG initiator, 5'UTR starts G");
            Assert.That(r.Cds, Has.Length.EqualTo(330));
            Assert.That(r.Cds, Does.StartWith("ATG"));
            Assert.That(r.TranscriptDna, Has.Length.EqualTo(788));
            Assert.That(r.TranscriptRna, Is.EqualTo(r.TranscriptDna.Replace('T', 'U')));
            Assert.That(r.Template, Has.Length.EqualTo(813));
            Assert.That(r.PolyAEndInTemplate, Is.EqualTo(805));
            Assert.That(r.Template, Does.EndWith("CGAAGAGC"), "R6: spacer C + reverse complement of the BspQI site");
            Assert.That((r.Layout.Leader.Start, r.Layout.Leader.End, r.Layout.FivePrimeUtr.End, r.Layout.Cds.End, r.Layout.ThreePrimeUtr.End, r.Layout.PolyA.End),
                Is.EqualTo((0, 1, 53, 383, 678, 788)));
            Assert.That(r.RoundTrip.Matches, Is.True, "R7");
            Assert.That(r.RoundTrip.RecoveredEpitopes, Is.EqualTo(Epitopes));
            Assert.That(r.Linearization.Enzyme, Is.EqualTo("BspQI"));
            Assert.That(r.Linearization.SiteCount, Is.EqualTo(1), "R6: unique site");
            Assert.That(r.Linearization.ExtraBases, Is.EqualTo(0), "R6: scarless run-off");
            Assert.That(r.Tail.Length, Is.EqualTo(110));
            Assert.That(r.Cap.IsCompatible, Is.True);
            Assert.That(r.Junctions, Has.Count.EqualTo(21), "R9: 11 + 10 windows at k = 9");
            Assert.That(r.FivePrimeUtr.UpstreamAugs, Is.Empty, "R10");
            Assert.That(r.Issues.Where(i => i.Severity == "Error"), Is.Empty);
            Assert.That(r.IsValid, Is.True);
        });
    }

    [Test]
    public void MrnaConstructAssemble_Binding_SuppliedCdsAndTandemStops()
    {
        // MKR + TGA TGA: hand-built supplied CDS (ATG AAA CGT), tandem stop ending as in WHO INN 11889 positions 3874-3879.
        var r = MolToolsTools.mrna_construct_assemble(new[] { "MKR" }, add_mitd: false, codon_mode: "supplied", supplied_cds: "ATGAAACGT", stop_codons: new[] { "TGA", "TGA" });
        Assert.Multiple(() =>
        {
            Assert.That(r.Cds, Is.EqualTo("ATGAAACGTTGATGA"));
            Assert.That(r.PlannedProtein, Is.EqualTo("MKR"));
            Assert.That(r.RoundTrip.StopCodonCount, Is.EqualTo(2));
            Assert.That(r.IsValid, Is.True);
        });
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_assemble(new[] { "MKR" }, add_mitd: false, codon_mode: "supplied", supplied_cds: "ATGAAGGGT"),
            "a supplied CDS that does not translate to the plan is refused, never repaired (R7)");
    }

    [Test]
    public void MrnaConstructAssemble_Binding_ForbiddenSiteInFixedUtrIsAnError()
    {
        // R8: XhoI CTCGAG starts the BNT162b2 3'UTR (0-based 0) and SpeI ACTAGT lies at 6 of its 5'UTR (WHO INN 11889).
        var r = MolToolsTools.mrna_construct_assemble(Epitopes, Linkers, signal_peptide: "tPA", forbidden_enzymes: new[] { "XhoI", "SpeI" });
        Assert.Multiple(() =>
        {
            Assert.That(r.Issues.Count(i => i.Code == "SITE_IN_FIXED_ELEMENT" && i.Severity == "Error"), Is.EqualTo(2));
            Assert.That(r.Sites.Select(s => (s.Enzyme, s.Element, s.Position)), Is.EquivalentTo(new[] { ("SpeI", "5'UTR", 6), ("XhoI", "3'UTR", 0) }));
            Assert.That(r.IsValid, Is.False);
        });
    }

    #endregion

    #region mrna_construct_verify_round_trip

    [Test]
    public void MrnaConstructVerifyRoundTrip_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_verify_round_trip("ATGAAATGA", "MK"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_verify_round_trip("", "MK"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_verify_round_trip("ATGAAATGA", ""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_verify_round_trip("ATGAAXTGA", "MK"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_verify_round_trip("ATGAAATGA", "MK", new[] { new SpanDto(0, 5) }));
    }

    [Test]
    public void MrnaConstructVerifyRoundTrip_Binding_HandValues()
    {
        var two = MolToolsTools.mrna_construct_verify_round_trip("ATGAAATGATGA", "MK", new[] { new SpanDto(1, 2) });
        Assert.Multiple(() =>
        {
            Assert.That(two.Matches, Is.True);
            Assert.That(two.StopCodonCount, Is.EqualTo(2), "TGA TGA is one terminal run");
            Assert.That(two.TranslatedFull, Is.EqualTo("MK**"));
            Assert.That(two.RecoveredEpitopes, Is.EqualTo(new[] { "K" }));
            Assert.That(two.IsValid, Is.True);
        });

        var internalStop = MolToolsTools.mrna_construct_verify_round_trip("ATGAAATAAGCATGA", "MKA");
        Assert.Multiple(() =>
        {
            Assert.That(internalStop.InternalStopIndex, Is.EqualTo(2), "codons ATG AAA TAA: index 2");
            Assert.That(internalStop.Issues.Select(i => i.Code), Does.Contain("INTERNAL_STOP"));
            Assert.That(internalStop.IsValid, Is.False);
        });

        Assert.That(MolToolsTools.mrna_construct_verify_round_trip("ATGAAATG", "MK").Issues.Select(i => i.Code), Does.Contain("NOT_MULTIPLE_OF_THREE"));
        Assert.That(MolToolsTools.mrna_construct_verify_round_trip("TTGAAATGA", "LK").Issues.Select(i => i.Code), Does.Contain("NO_START_ATG"), "TTG is no ATG");
        Assert.That(MolToolsTools.mrna_construct_verify_round_trip("ATGAAAAGA", "MK").Issues.Select(i => i.Code), Does.Contain("NO_TERMINAL_STOP"));
        Assert.That(MolToolsTools.mrna_construct_verify_round_trip("ATGGAATGA", "MK").Issues.Select(i => i.Code), Does.Contain("PROTEIN_MISMATCH"), "GAA = Glu");
    }

    #endregion

    #region mrna_construct_junction_screen

    [Test]
    public void MrnaConstructJunctionScreen_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_junction_screen(Epitopes, Linkers));
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_junction_screen(new[] { "NLVPMVATV" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_junction_screen(Array.Empty<string>()));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_junction_screen(Epitopes, Linkers, "GS"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_junction_screen(Epitopes, new[] { "HH" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_junction_screen(new[] { "AAAX", "CCCC" }, uniform_linker: "G"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_construct_junction_screen(Epitopes, Linkers, k: new[] { 0 }));
    }

    // R9 count = max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1): (L,S,R,k) = (9,3,9,9) -> 13 - 1 - 1 = 11 and (9,2,9,9) -> 12 - 1 - 1 = 10 (Evidence D4).
    [Test]
    public void MrnaConstructJunctionScreen_Binding_HandCounts()
    {
        var r = MolToolsTools.mrna_construct_junction_screen(Epitopes, Linkers);
        Assert.Multiple(() =>
        {
            Assert.That(r.Count, Is.EqualTo(21), "11 windows at junction 0 + 10 at junction 1");
            Assert.That(r.Junctions.Count(j => j.Junction == 0), Is.EqualTo(11));
            Assert.That(r.Junctions.Count(j => j.Junction == 1), Is.EqualTo(10));
            Assert.That(r.Junctions.Where(j => j.Junction == 0).OrderBy(j => j.Start).First(), Is.EqualTo(new MrnaJunctionKmerDto(0, 1, 9, "LLEEVLLLH", false)), "hand: starts one residue into KLLEEVLLL");
        });

        // W4 of the TestSpec: without spacers the window FGHIKLMNP recreates the third planned epitope and is flagged.
        var w4 = MolToolsTools.mrna_construct_junction_screen(new[] { "ACDEFGHIK", "LMNPQRSTV", "FGHIKLMNP" }, new[] { "None", "" });
        Assert.That(w4.Junctions.Where(j => j.InPlannedEpitope).Select(j => (j.Peptide, j.Start)), Is.EqualTo(new[] { ("FGHIKLMNP", 4) }));
        Assert.That(w4.FlaggedCount, Is.EqualTo(1));
        Assert.That(MolToolsTools.mrna_construct_junction_screen(new[] { "NLVPMVATV" }).Count, Is.Zero, "N = 1: no junction");
    }

    #endregion

    #region mrna_construct_gc_report

    [Test]
    public void MrnaConstructGcReport_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_construct_gc_report("GCGCATAT", 4));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_gc_report("", 4));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_gc_report("GCGC", 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_gc_report("GCGC", 2, 0.7, 0.3));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_construct_gc_report("GCXC", 2));
    }

    // GCGCATAT, window 4: GCGC 1.0, CGCA 0.75, GCAT 0.5, CATA 0.25, ATAT 0.0 -> min 0, max 1, global 0.5.
    [Test]
    public void MrnaConstructGcReport_Binding_HandWindows()
    {
        var r = MolToolsTools.mrna_construct_gc_report("GCGCATAT", 4, 0.1, 0.9);
        Assert.Multiple(() =>
        {
            Assert.That(r.GlobalGc, Is.EqualTo(0.5).Within(1e-12));
            Assert.That(r.MinWindowGc, Is.Zero.Within(1e-12));
            Assert.That(r.MaxWindowGc, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(r.Breach, Is.True);
        });
        Assert.That(MolToolsTools.mrna_construct_gc_report("GCGCATAT", 1000).Breach, Is.False, "one window = whole sequence, 0.5 inside 0.3..0.7");
    }

    #endregion
}
