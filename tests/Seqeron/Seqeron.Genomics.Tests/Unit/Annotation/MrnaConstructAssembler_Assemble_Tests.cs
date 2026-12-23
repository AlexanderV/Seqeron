// MRNA-ASSEMBLE-001 - Full mRNA construct assembly from a planned epitope list (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Oracle:   tools/review/oracles/B32/mrna_assemble_oracle.py (independent Python / Biopython 1.89 re-assembly; no C# output is an expected value)
//           -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Source: WHO INN 11889 (BNT162b2, tozinameran), element table and sequence. https://berthub.eu/articles/11889.doc
//         GenBank PP544446.1 (BNT162b2 plasmid). https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1
//         Nature (2026) individualized mRNA vaccines, Methods. https://doi.org/10.1038/s41586-025-10004-2
//         Schubert B, Kohlbacher O (2016) Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
//         Biopython 1.89 Seq.translate / Bio.Restriction. https://pypi.org/project/biopython/1.89/
// Expected values are oracle rows or hand computations written next to the test (R1-R13 of the Evidence file).
// ASSUMPTION (A1-A8 of the Evidence) tests carry [Category("Assumption")].

using static Seqeron.Genomics.Tests.Unit.Annotation.MrnaConstructAssembler_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_Assemble_Tests
{
    private static readonly string[] W1Epitopes = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"];
    private static readonly string[] W1Linkers = ["HDH", "HH"];

    private static MrnaConstruct AssembleW1(Func<MrnaConstructOptions, MrnaConstructOptions>? edit = null)
    {
        var o = SuppliedOptions(Worked(W1));
        return MrnaConstructAssembler.Assemble(W1Epitopes, edit is null ? o : edit(o));
    }

    #region Assemble - BNT162b2 reproduction (M1, M15)

    // M1 - the published parts (leader A, 5'UTR, supplied CDS with TGATGA, 3'UTR, A30-linker-A70) give WHO positions 2..4284 exactly
    // (1 + 52 + 3825 + 295 + 110 = 4283 nt; WHO INN 11889 element table; R3, R5).
    [Test]
    public void Assemble_Bnt162b2Parts_ReproducesWhoTranscriptAndOffsets()
    {
        var bnt = Bnt;
        var c = AssembleSupplied(Wb);

        Assert.Multiple(() =>
        {
            Assert.That(c.TranscriptDna, Is.EqualTo(Str(bnt, "transcriptDna")), "oracle bnt162b2_reference.transcriptDna (WHO INN 11889 positions 2..4284)");
            Assert.That(c.TranscriptDna, Has.Length.EqualTo(1 + 52 + 3825 + 295 + 110), "hand sum of the WHO element lengths = 4283");
            Assert.That(c.TranscriptRna, Is.EqualTo(c.TranscriptDna.Replace('T', 'U')), "RNA spelling of the same transcript");
            Assert.That(c.Leader, Is.EqualTo("A"), "WHO: position 2 = A, 5'UTR (3-54) starts GAA (R3)");
            Assert.That(c.Cds, Is.EqualTo(Str(bnt, "cds")), "oracle CDS 55-3879 (3825 nt)");
            Assert.That(c.Cds, Does.EndWith("TGATGA"), "WHO stop codons 3874-3879 are two tandem stops");
            Assert.That(c.StartMethionineAdded, Is.False, "the planned protein already starts with M (signal MFVF...)");
            var offsets = bnt.GetProperty("offsets");
            Assert.That(Tup(c.Layout.Leader), Is.EqualTo(Rng(offsets, "leader")), "WHO: leader [0,1)");
            Assert.That(Tup(c.Layout.FivePrimeUtr), Is.EqualTo(Rng(offsets, "utr5")), "WHO 3-54 -> [1,53)");
            Assert.That(Tup(c.Layout.Cds), Is.EqualTo(Rng(offsets, "cds")), "WHO 55-3879 -> [53,3878)");
            Assert.That(Tup(c.Layout.ThreePrimeUtr), Is.EqualTo(Rng(offsets, "utr3")), "WHO 3880-4174 -> [3878,4173)");
            Assert.That(Tup(c.Layout.PolyA), Is.EqualTo(Rng(offsets, "polyA")), "WHO 4175-4284 -> [4173,4283)");
        });
    }

    // INV-3 - Layout spans are contiguous, start at 0 and end at the transcript length; CDS-internal spans follow the planned protein.
    [Test]
    public void Assemble_Layout_IsContiguousAndCdsInternalsFollowThePlan()
    {
        var c = AssembleSupplied(W1);
        var l = c.Layout;
        var row = Worked(W1);
        int signalNt = 3 * Str(row, "signal").Length;
        Assert.Multiple(() =>
        {
            Assert.That(l.Leader.Start, Is.Zero, "INV-3: starts at 0");
            Assert.That(l.FivePrimeUtr.Start, Is.EqualTo(l.Leader.End), "INV-3 contiguity leader|5'UTR");
            Assert.That(l.Cds.Start, Is.EqualTo(l.FivePrimeUtr.End), "INV-3 contiguity 5'UTR|CDS");
            Assert.That(l.ThreePrimeUtr.Start, Is.EqualTo(l.Cds.End), "INV-3 contiguity CDS|3'UTR");
            Assert.That(l.PolyA.Start, Is.EqualTo(l.ThreePrimeUtr.End), "INV-3 contiguity 3'UTR|poly(A)");
            Assert.That(l.PolyA.End, Is.EqualTo(c.TranscriptDna.Length), "INV-3: ends at the transcript length");
            Assert.That(Tup(l.Signal!.Value), Is.EqualTo((l.Cds.Start, l.Cds.Start + signalNt)), "hand: signal = first 22 codons of the CDS");
            Assert.That(l.Epitopes, Has.Count.EqualTo(3), "three epitopes");
            Assert.That(Tup(l.Epitopes[0]), Is.EqualTo((l.Cds.Start + 3 * 22, l.Cds.Start + 3 * 31)), "hand: epitope 1 = protein [22,31) x 3 nt");
            Assert.That(Tup(l.Linkers[0]), Is.EqualTo((l.Cds.Start + 3 * 31, l.Cds.Start + 3 * 34)), "hand: linker HDH = protein [31,34) x 3 nt");
            Assert.That(Tup(l.Stops), Is.EqualTo((l.Cds.End - 3, l.Cds.End)), "one terminal stop codon");
            Assert.That(l.Mitd, Is.Not.Null, "MITD requested");
            Assert.That(l.Mitd!.Value.End, Is.EqualTo(l.Stops.Start), "MITD directly precedes the stop");
            Assert.That(c.TranscriptDna.Substring(l.Stops.Start, 3), Is.EqualTo("TGA"), "the terminal codon is the stop");
        });
    }

    // M15 - assembled T7 + leader + 5'UTR + CDS + 3'UTR[0..290) vs the independent plasmid record PP544446.1: Hamming distance 1 at 1604 (record IUPAC K).
    [Test]
    public void Assemble_Bnt162b2Prefix_AgreesWithGenBankRecordExceptOneIupacPosition()
    {
        var bnt = Bnt;
        var c = AssembleSupplied(Wb);
        string excerpt = Str(bnt, "recordExcerpt");
        string mine = c.Template[..excerpt.Length];

        var diffs = Enumerable.Range(0, excerpt.Length).Where(i => mine[i] != excerpt[i]).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(excerpt, Has.Length.EqualTo(4185), "oracle: 17 + 1 + 52 + 3825 + 290 (S2 pt 1)");
            Assert.That(diffs, Is.EqualTo(new[] { 1604 }), "S2 pt 1: a single differing position, index 1604");
            Assert.That(mine[1604], Is.EqualTo('T'), "assembled base (WHO)");
            Assert.That(excerpt[1604], Is.EqualTo('K'), "record: IUPAC K = G/T (PP544446.1)");
            var oracleDiff = bnt.GetProperty("assembledVsRecordDiffs")[0];
            Assert.That(oracleDiff[0].GetInt32(), Is.EqualTo(1604), "oracle row records the same index");
        });
    }

    #endregion

    #region Assemble - planned protein, spans, CDS shape (M2, M3, M6, S1)

    // M2 - W1: protein = tPA + KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV + MITD, 109 aa, spans from the hand computation (Schubert 2016 Fig. 2; R1).
    [Test]
    public void Assemble_SchubertDatasetA_PlannedProteinAndSpans()
    {
        var c = AssembleSupplied(W1);
        var row = Worked(W1);
        string expected = MrnaSignal.Tpa.AminoAcids + "KLLEEVLLLHDHALADGVQKVHHSVASTTTGV" + MrnaSignal.Mitd.AminoAcids;
        Assert.Multiple(() =>
        {
            Assert.That(c.PlannedProtein, Is.EqualTo(expected), "hand: signal + epitopes joined by HDH / HH + MITD (S5 Fig. 2, S3 pt 2)");
            Assert.That(c.PlannedProtein, Is.EqualTo(Str(row, "plannedProtein")), "oracle plannedProtein");
            Assert.That(c.PlannedProtein, Has.Length.EqualTo(22 + 9 + 3 + 9 + 2 + 9 + 55), "hand: 109 residues");
            Assert.That(c.EpitopeSpans.Select(Tup), Is.EqualTo(new[] { (22, 31), (34, 43), (45, 54) }), "hand: epitope spans in the protein [22,31) [34,43) [45,54)");
            Assert.That(c.LinkerSpans.Select(Tup), Is.EqualTo(new[] { (31, 34), (43, 45) }), "hand: linker spans [31,34) [43,45)");
            Assert.That(c.EpitopeSpans.Select(Tup), Is.EqualTo(Spans(row, "epitopeSpansInProtein")), "oracle epitopeSpansInProtein");
            Assert.That(c.LinkerSpans.Select(Tup), Is.EqualTo(Spans(row, "linkerSpansInProtein")), "oracle linkerSpansInProtein");
        });
    }

    // M3 - round trip on every worked example, supplied CDS: Translate(CDS, toFirstStop) = planned protein = oracle translateToStop; full = protein + '*' per stop.
    [TestCase(W1)]
    [TestCase(W2)]
    [TestCase(W3)]
    [TestCase(W4)]
    [TestCase(Wb)]
    public void Assemble_Supplied_RoundTripEqualsOracleTranslation(string name)
    {
        var row = Worked(name);
        var c = AssembleSupplied(name);
        string stars = new('*', Strs(row, "stops").Count);
        Assert.Multiple(() =>
        {
            Assert.That(Protein(c.Cds, toFirstStop: true), Is.EqualTo(Str(row, "translateToStop")), $"{name}: Translator vs oracle translateToStop (Biopython)");
            Assert.That(Protein(c.Cds, toFirstStop: true), Is.EqualTo(c.PlannedProtein), $"{name}: INV-1 translation = planned protein");
            Assert.That(Protein(c.Cds, toFirstStop: false), Is.EqualTo(Str(row, "translateFull")), $"{name}: oracle translateFull");
            Assert.That(Protein(c.Cds, toFirstStop: false), Is.EqualTo(c.PlannedProtein + stars), $"{name}: full translation = protein + one '*' per stop");
            Assert.That(c.Cds, Is.EqualTo(Str(row, "cds")), $"{name}: supplied CDS + stops = oracle CDS");
            Assert.That(c.RoundTrip.Matches, Is.True, $"{name}: RoundTrip.Matches");
            Assert.That(c.RoundTrip.RecoveredEpitopes, Is.EqualTo(Strs(row, "epitopes")), $"{name}: recovered epitopes = input in order (INV-1)");
            Assert.That(c.IsValid, Is.True, $"{name}: no Error issue");
        });
    }

    // M3 - same, designed codons (CodonOptimizer path): the exact codons are not asserted (A6), the translation is.
    [TestCase(W1)]
    [TestCase(W2)]
    [TestCase(W3)]
    [TestCase(W4)]
    public void Assemble_Designed_RoundTripEqualsOracleProtein(string name)
    {
        var row = Worked(name);
        var c = AssembleDesigned(name);
        Assert.Multiple(() =>
        {
            Assert.That(Protein(c.Cds, toFirstStop: true), Is.EqualTo(Str(row, "translateToStop")), $"{name}: designed CDS translates to the oracle protein");
            Assert.That(c.PlannedProtein, Is.EqualTo(Str(row, "plannedProtein")), $"{name}: planned protein = oracle");
            Assert.That(c.Cds, Does.StartWith("ATG"), $"{name}: R4 ATG start");
            Assert.That(Protein(c.Cds, toFirstStop: false).TrimEnd('*').Contains('*'), Is.False, $"{name}: no in-frame stop before the terminal run");
            Assert.That(c.RoundTrip.Matches, Is.True, $"{name}: RoundTrip.Matches");
            Assert.That(c.RoundTrip.RecoveredEpitopes, Is.EqualTo(Strs(row, "epitopes")), $"{name}: recovered epitopes");
        });
    }

    // M6 - CDS length = 3|P| + 3 x stops: W1 3x109+3 = 330, W2 3x182+3 = 549, W3 3x86+6 = 264 (hand, D2); begins ATG; no stop before the terminal run.
    [TestCase(W1, 109, 1, 330)]
    [TestCase(W2, 182, 1, 549)]
    [TestCase(W3, 86, 2, 264)]
    public void Assemble_CdsShape_LengthStartAndNoEarlyStop(string name, int proteinLength, int stops, int cdsLength)
    {
        var row = Worked(name);
        foreach (var c in new[] { AssembleSupplied(name), AssembleDesigned(name) })
        {
            Assert.Multiple(() =>
            {
                Assert.That(c.PlannedProtein, Has.Length.EqualTo(proteinLength), $"{name}: hand |P|");
                Assert.That(c.Cds, Has.Length.EqualTo(3 * proteinLength + 3 * stops), $"{name}: R4 length = 3|P| + 3 x stops");
                Assert.That(c.Cds, Has.Length.EqualTo(cdsLength), $"{name}: hand CDS length");
                Assert.That(c.Cds, Has.Length.EqualTo(row.GetProperty("cdsLength").GetInt32()), $"{name}: oracle cdsLength");
                Assert.That(c.Cds, Does.StartWith("ATG"), $"{name}: R4 ATG");
                Assert.That(Protein(c.Cds, toFirstStop: true), Has.Length.EqualTo(proteinLength), $"{name}: first stop is the terminal one");
                Assert.That(c.RoundTrip.StopCodonCount, Is.EqualTo(stops), $"{name}: terminal stop run length");
            });
        }
    }

    // M13 / R1 - N = 1: no linker, no junction; W3 lengths from D2 (|P| 86, transcript 1 + 52 + 264 + 295 + 110 = 722).
    [Test]
    public void Assemble_SingleEpitope_HasNoLinkerAndNoJunction()
    {
        var c = AssembleSupplied(W3);
        Assert.Multiple(() =>
        {
            Assert.That(c.LinkerSpans, Is.Empty, "N = 1: no linker (R1)");
            Assert.That(c.EpitopeSpans.Select(Tup), Is.EqualTo(new[] { (22, 31) }), "hand: tPA 22 + NLVPMVATV");
            Assert.That(c.Junctions, Is.Empty, "N = 1: no junction (S5)");
            Assert.That(c.TranscriptDna, Has.Length.EqualTo(722), "hand: 1 + 52 + 264 + 295 + 110");
            Assert.That(c.Cds, Does.EndWith("TGATGA"), "two stop codons");
        });
    }

    // S1 / A1 - without a signal the planned protein gets a start Met unless the first epitope already begins with M.
    [Test]
    [Category("Assumption")]
    public void Assemble_NoSignal_PrependsStartMethionineOnlyWhenNeeded()
    {
        var plain = MrnaConstructAssembler.Assemble(["ACDEF"], new MrnaConstructOptions { AddMitd = false });
        var withM = MrnaConstructAssembler.Assemble(["MCDEF"], new MrnaConstructOptions { AddMitd = false });
        Assert.Multiple(() =>
        {
            Assert.That(plain.PlannedProtein, Is.EqualTo("MACDEF"), "A1: M + payload");
            Assert.That(plain.StartMethionineAdded, Is.True, "A1: the added M is reported");
            Assert.That(plain.EpitopeSpans.Select(Tup), Is.EqualTo(new[] { (1, 6) }), "hand: epitope shifted by the added M");
            Assert.That(withM.PlannedProtein, Is.EqualTo("MCDEF"), "A1: no extra M");
            Assert.That(withM.StartMethionineAdded, Is.False, "A1: nothing added");
            Assert.That(Protein(plain.Cds, toFirstStop: true), Is.EqualTo("MACDEF"), "round trip of the prepended protein");
        });
    }

    #endregion

    #region Assemble - leader, template, linearisation (M7, M8, M9)

    // M7 - leader rule R3: BNT 5'UTR + AG analogue -> "A" (S1 pt 9); HBA1 5'UTR + ARCA -> "G" (S3 pt 3); UTR already starting AG -> empty.
    [Test]
    public void Assemble_LeaderRule_ShortestPrefixOfTheInitiator()
    {
        string[] epitopes = ["NLVPMVATV"];
        var bntUtr = MrnaUtrDesign.Find("BNT162b2_5UTR")!;
        var hba1 = MrnaUtrDesign.Find("HBA1_5UTR")!;
        var agUtr = new UtrElement("ag-start", UtrPart.FivePrime, "AGCCACCACC", "hand case: already starts with the initiator", Array.Empty<UtrSegment>());

        var a = MrnaConstructAssembler.Assemble(epitopes, new MrnaConstructOptions { FivePrimeUtr = bntUtr, Cap = MrnaTailCap.Bnt162b2Analogue });
        var b = MrnaConstructAssembler.Assemble(epitopes, new MrnaConstructOptions { FivePrimeUtr = hba1, Cap = MrnaTailCap.Arca });
        var d = MrnaConstructAssembler.Assemble(epitopes, new MrnaConstructOptions { FivePrimeUtr = agUtr, Cap = MrnaTailCap.CleanCapAG });
        Assert.Multiple(() =>
        {
            Assert.That(a.Leader, Is.EqualTo("A"), "R3: WHO 5'UTR GAA... + AG initiator -> leader A");
            Assert.That(a.TranscriptRna, Does.StartWith("AG"), "initiator AG");
            Assert.That(a.Cap.IsCompatible, Is.True, "cap analogue compatible");
            Assert.That(b.Leader, Is.EqualTo("G"), "R3: HBA1 5'UTR ACUC... + ARCA (G) -> leader G");
            Assert.That(b.TranscriptRna, Does.StartWith("G"), "initiator G");
            Assert.That(b.Cap.IsCompatible, Is.True, "cap analogue compatible");
            Assert.That(d.Leader, Is.Empty, "R3: UTR already starts with AG -> empty leader");
            Assert.That(d.TranscriptRna, Does.StartWith("AG"), "initiator AG");
            Assert.That(d.Cap.IsCompatible, Is.True, "cap analogue compatible");
        });
    }

    // INV-4 / S8 - a trinucleotide with a pyrimidine first nucleotide: leader CG in front of a C-starting UTR; low-capping warning kept in Cap.Issues.
    [Test]
    public void Assemble_PyrimidineFirstTrinucleotide_KeepsCappingWarning()
    {
        var utr = new UtrElement("c-start", UtrPart.FivePrime, "CCACCACC", "hand case", Array.Empty<UtrSegment>());
        var c = MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { FivePrimeUtr = utr, Cap = MrnaTailCap.Trinucleotide('C', with2OMe: true) });
        Assert.Multiple(() =>
        {
            Assert.That(c.Leader, Is.EqualTo("CG"), "R3: neither C nor CC... starts with CG, so the whole initiator is the leader");
            Assert.That(c.TranscriptRna, Does.StartWith("CGCCACC"), "leader + 5'UTR");
            Assert.That(c.Cap.IsCompatible, Is.True, "initiator present");
            Assert.That(c.Cap.Issues.Select(i => i.Code), Does.Contain("LOW_CAPPING_PYRIMIDINE_FIRST"), "MRNA-TAIL-CAP-001 warning is attached unmodified");
        });
    }

    // S8 - CleanCap AG and the BNT162b2 analogue need AG, ARCA needs G.
    [TestCase("CleanCapAG", "BNT162b2_5UTR", "A")]
    [TestCase("Bnt162b2Analogue", "BNT162b2_5UTR", "A")]
    [TestCase("Arca", "HBA1_5UTR", "G")]
    [TestCase("Arca", "BNT162b2_5UTR", "")]
    public void Assemble_CapVariants_LeaderFollowsTheRequiredInitiator(string cap, string utrId, string leader)
    {
        CapAnalogue analogue = cap switch
        {
            "CleanCapAG" => MrnaTailCap.CleanCapAG,
            "Bnt162b2Analogue" => MrnaTailCap.Bnt162b2Analogue,
            _ => MrnaTailCap.Arca
        };
        var c = MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { FivePrimeUtr = MrnaUtrDesign.Find(utrId), Cap = analogue });
        Assert.Multiple(() =>
        {
            Assert.That(c.Leader, Is.EqualTo(leader), $"{cap} + {utrId}: R3 (BNT 5'UTR starts G, so ARCA needs no leader)");
            Assert.That(c.TranscriptRna, Does.StartWith(analogue.RequiredInitiator), "INV-4: transcript starts with the required initiator");
            Assert.That(c.Cap.IsCompatible, Is.True, "compatible");
        });
    }

    // M8 - template = T7 core (17) + transcript + C + GAAGAGC; lengths 813 / 843 / 4308; poly(A) end 805 / 835 / 4300; T7 once forward, none reverse.
    [TestCase(W1, 813, 805)]
    [TestCase(W2, 843, 835)]
    [TestCase(Wb, 4308, 4300)]
    public void Assemble_Template_Geometry(string name, int templateLength, int polyAEnd)
    {
        var row = Worked(name);
        var c = AssembleSupplied(name);
        Assert.Multiple(() =>
        {
            Assert.That(c.Template, Is.EqualTo(Str(row, "template")), $"{name}: oracle template");
            Assert.That(c.Template, Has.Length.EqualTo(templateLength), $"{name}: hand 17 + transcript + 1 + 7");
            Assert.That(c.PolyAEndInTemplate, Is.EqualTo(polyAEnd), $"{name}: INV-5 17 + transcript length");
            Assert.That(c.PolyAEndInTemplate, Is.EqualTo(row.GetProperty("polyAEndInTemplate").GetInt32()), $"{name}: oracle polyAEndInTemplate");
            Assert.That(c.Template, Does.StartWith(MrnaTailCap.T7Promoter + c.TranscriptDna[..1]), $"{name}: T7 core directly in front of the transcript");
            Assert.That(c.Template[(c.PolyAEndInTemplate)..], Is.EqualTo("CGAAGAGC"), $"{name}: spacer C + reverse complement of the BspQI site (R6)");
            Assert.That(Count(c.Template, MrnaTailCap.T7Promoter), Is.EqualTo(row.GetProperty("t7Count").GetInt32()).And.EqualTo(1), $"{name}: T7 core once forward");
            Assert.That(Count(c.Template, Rc(MrnaTailCap.T7Promoter)), Is.EqualTo(row.GetProperty("t7CountReverse").GetInt32()).And.Zero, $"{name}: no reverse T7 core");
        });
    }

    // M9 / INV-6 - BspQI and SapI: one site, scarless run-off at the poly(A) end (oracle top cut 802, ovhg -3, run-off 805 for W1; 4297/-3/4300 for WB).
    [TestCase(W1, "BspQI")]
    [TestCase(W1, "SapI")]
    [TestCase(W2, "BspQI")]
    [TestCase(W2, "SapI")]
    [TestCase(Wb, "BspQI")]
    [TestCase(Wb, "SapI")]
    public void Assemble_Linearization_UniqueTypeIisSiteGivesScarlessRunOff(string name, string enzyme)
    {
        var row = Worked(name);
        var o = SuppliedOptions(row) with { LinearizationEnzyme = enzyme };
        var c = MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), o);
        var oracle = row.GetProperty("linearization").GetProperty(enzyme);
        int topCut = oracle.GetProperty("topCut").GetInt32();
        int ovhg = oracle.GetProperty("ovhg").GetInt32();
        var again = MrnaIvtTemplate.AssessLinearization(c.Template, c.PolyAEndInTemplate, enzyme, circular: false);
        Assert.Multiple(() =>
        {
            Assert.That(c.Template, Is.EqualTo(Str(row, "template")), $"{name}/{enzyme}: oracle template (same site for both enzymes)");
            Assert.That(c.Linearization.Enzyme, Is.EqualTo(enzyme), $"{name}: assessed enzyme");
            Assert.That(c.Linearization.SiteCount, Is.EqualTo(oracle.GetProperty("sites").GetInt32()).And.EqualTo(1), $"{name}/{enzyme}: unique site (oracle sites)");
            Assert.That(c.Linearization.Status, Is.EqualTo(LinearizationStatus.Eligible), $"{name}/{enzyme}: eligible");
            Assert.That(c.Linearization.ExtraBases, Is.EqualTo(oracle.GetProperty("extraBases").GetInt32()).And.Zero, $"{name}/{enzyme}: scarless");
            Assert.That(c.Linearization.RunOffEnd, Is.EqualTo(oracle.GetProperty("runOffEnd").GetInt32()), $"{name}/{enzyme}: oracle run-off end");
            Assert.That(topCut - ovhg, Is.EqualTo(c.PolyAEndInTemplate), $"{name}/{enzyme}: run-off end = top cut - ovhg = poly(A) end (Biopython geometry, S6 pt 4)");
            Assert.That(c.Linearization.RunOffEnd, Is.EqualTo(again.RunOffEnd), "INV-6: equals AssessLinearization on the template (linear)");
            Assert.That(c.IsValid, Is.True, $"{name}/{enzyme}: no Error");
        });
    }

    // S9 - another type IIS enzyme: exactly one site; the assessment is attached; extra bases > 0 is a Warning that names the number.
    [TestCase("BsaI")]
    [TestCase("BsmBI")]
    [Category("Assumption")]
    public void Assemble_OtherTypeIisEnzyme_OneSiteAndExtraBasesWarning(string enzyme)
    {
        var c = AssembleW1(o => o with { LinearizationEnzyme = enzyme });
        Assert.Multiple(() =>
        {
            Assert.That(c.Linearization.Enzyme, Is.EqualTo(enzyme), "A5: assessment attached");
            Assert.That(c.Linearization.SiteCount, Is.EqualTo(1), "A5: exactly one site in the template");
            Assert.That(c.Linearization.IsTypeIIS, Is.True, "type IIS");
            if (c.Linearization.ExtraBases is > 0)
                Assert.That(c.Issues.Any(i => i.Severity == IssueSeverity.Warning && i.Message.Contains(c.Linearization.ExtraBases.Value.ToString(System.Globalization.CultureInfo.InvariantCulture))),
                    Is.True, "extra bases > 0 -> Warning naming the number (A5)");
        });
    }

    // C1 - non-type-IIS enzyme placed directly after the tail: EcoRI leaves 5 extra bases (MRNA-IVT-001 row T5 geometry) and a Warning.
    [Test]
    [Category("Assumption")]
    public void Assemble_EcoRiAfterTail_FiveExtraBasesAndWarning()
    {
        var c = AssembleW1(o => o with { LinearizationEnzyme = "EcoRI" });
        Assert.Multiple(() =>
        {
            Assert.That(c.Linearization.SiteCount, Is.EqualTo(1), "A5: one EcoRI site after the tail");
            Assert.That(c.Linearization.ExtraBases, Is.EqualTo(5), "MRNA-IVT-001 row T5: run-off 5 nt past the poly(A) for EcoRI");
            Assert.That(c.Issues.Any(i => i.Severity == IssueSeverity.Warning && i.Message.Contains('5')), Is.True, "Warning with the number");
        });
    }

    #endregion

    #region Assemble - restriction, uORF, GC screens (M10, M11, S2)

    // M10(a) - fixed elements: XhoI at 0 of the BNT 3'UTR and SpeI at 6 of its 5'UTR cannot be recoded -> Error issues (S1 pt 8, oracle xhoSiteInUtr3 / speSiteInUtr5).
    [Test]
    public void Assemble_ForbiddenSitesInFixedUtrs_AreErrorsNamingElementAndPosition()
    {
        var bnt = Bnt;
        int xho = bnt.GetProperty("xhoSiteInUtr3")[0].GetInt32();
        int spe = bnt.GetProperty("speSiteInUtr5")[0].GetInt32();
        var c = AssembleW1(o => o with { ForbiddenEnzymes = ["XhoI", "SpeI"] });
        var hits = c.Issues.Where(i => i.Code == "SITE_IN_FIXED_ELEMENT").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(hits, Has.Count.EqualTo(2), "one issue per fixed-element site (oracle: one XhoI in 3'UTR, one SpeI in 5'UTR)");
            Assert.That(hits.All(h => h.Severity == IssueSeverity.Error), Is.True, "R8: Error");
            var x = hits.Single(h => h.Message.Contains("XhoI"));
            var s = hits.Single(h => h.Message.Contains("SpeI"));
            Assert.That(x.Message, Does.Contain("3'UTR").And.Contain(xho.ToString(System.Globalization.CultureInfo.InvariantCulture)), "XhoI in the 3'UTR at 0-based position 0");
            Assert.That(s.Message, Does.Contain("5'UTR").And.Contain(spe.ToString(System.Globalization.CultureInfo.InvariantCulture)), "SpeI in the 5'UTR at 0-based position 6");
            Assert.That(xho, Is.Zero, "oracle position of XhoI");
            Assert.That(spe, Is.EqualTo(6), "oracle position of SpeI");
            Assert.That(c.IsValid, Is.False, "INV-13: an Error issue makes the construct invalid");
        });
    }

    // M10(c) - [BsaI, EcoRI, HindIII] on W1: the oracle counts are 0 in the insert -> no site issue.
    [Test]
    public void Assemble_ForbiddenEnzymesWithNoSite_ProduceNoSiteIssue()
    {
        var row = Worked(W1);
        var counts = row.GetProperty("enzymeCountsInsert");
        var c = AssembleW1(o => o with { ForbiddenEnzymes = ["BsaI", "EcoRI", "HindIII"] });
        Assert.Multiple(() =>
        {
            foreach (string e in new[] { "BsaI", "EcoRI", "HindIII" })
                Assert.That(counts.GetProperty(e).GetInt32(), Is.Zero, $"oracle enzymeCountsInsert[{e}]");
            Assert.That(c.Issues.Where(i => i.Code.StartsWith("SITE_", StringComparison.Ordinal)), Is.Empty, "INV-7: no site, no issue");
            Assert.That(c.IsValid, Is.True, "valid");
        });
    }

    // M10(b) - W4: the arbitrary back-translation has one EcoRI site (oracle count 1); the designed CDS must be recoded without changing the protein (R4, R8).
    [Test]
    public void Assemble_DesignedCds_AvoidsForbiddenSiteTheArbitraryBackTranslationHas()
    {
        var row = Worked(W4);
        Assert.That(row.GetProperty("enzymeCountsInsert").GetProperty("EcoRI").GetInt32(), Is.EqualTo(1), "oracle: the arbitrary back-translation contains EcoRI");
        var c = MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), DesignedOptions(row) with { ForbiddenEnzymes = ["EcoRI"] });
        Assert.Multiple(() =>
        {
            Assert.That(c.TranscriptDna, Does.Not.Contain("GAATTC"), "EcoRI GAATTC (palindrome) absent from the insert");
            Assert.That(Protein(c.Cds, toFirstStop: true), Is.EqualTo(Str(row, "translateToStop")), "synonymous recoding only: protein unchanged");
            Assert.That(c.Issues.Where(i => i.Code.StartsWith("SITE_", StringComparison.Ordinal)), Is.Empty, "the site was designed away, no issue left");
            Assert.That(c.IsValid, Is.True, "valid");
        });
    }

    // INV-7 - the linearisation enzyme recognition site (both strands) is never in the insert of a designed CDS.
    [Test]
    public void Assemble_DesignedCds_NeverContainsTheLinearizationSite()
    {
        foreach (string name in new[] { W1, W2, W4 })
        {
            var c = AssembleDesigned(name);
            Assert.Multiple(() =>
            {
                Assert.That(c.TranscriptDna, Does.Not.Contain("GCTCTTC"), $"{name}: BspQI / SapI site, top strand");
                Assert.That(c.TranscriptDna, Does.Not.Contain("GAAGAGC"), $"{name}: BspQI / SapI site, bottom strand");
                Assert.That(Count(c.Template, "GCTCTTC") + Count(c.Template, "GAAGAGC"), Is.EqualTo(1), $"{name}: exactly the terminal site");
            });
        }
    }

    // M11 - uORF-free: no ATG in leader + 5'UTR for every library 5'UTR (oracle upstreamAtgInLeaderAndUtr5 = 0 for the BNT UTR).
    [Test]
    public void Assemble_LibraryFivePrimeUtrs_AreUorfFree()
    {
        var row = Worked(W1);
        Assert.That(row.GetProperty("upstreamAtgInLeaderAndUtr5").GetInt32(), Is.Zero, "oracle: BNT162b2 leader + 5'UTR has no ATG");
        foreach (var utr in MrnaUtrDesign.Library.Where(u => u.Part == UtrPart.FivePrime))
        {
            var c = AssembleW1(o => o with { FivePrimeUtr = utr });
            Assert.Multiple(() =>
            {
                Assert.That((c.Leader + utr.Sequence).Contains("ATG"), Is.False, $"{utr.Id}: INV-8 leader + 5'UTR has no ATG");
                Assert.That(c.FivePrimeUtr.UpstreamAugs, Is.Empty, $"{utr.Id}: no upstream AUG reported");
            });
        }
    }

    // M11 - an inserted upstream ATG is reported (R10).
    [Test]
    public void Assemble_InsertedUpstreamAtg_IsReported()
    {
        var hba1 = MrnaUtrDesign.Find("HBA1_5UTR")!;
        string bad = hba1.Sequence.Insert(10, "ATG");
        var utr = hba1 with { Id = "HBA1_5UTR+ATG", Sequence = bad };
        var c = AssembleW1(o => o with { FivePrimeUtr = utr });
        Assert.Multiple(() =>
        {
            Assert.That(c.FivePrimeUtr.UpstreamAugs, Is.Not.Empty, "INV-8: the inserted AUG is in FivePrimeUtr.UpstreamAugs");
            Assert.That(c.Issues.Any(i => i.Code == "UPSTREAM_AUG" && i.Severity >= IssueSeverity.Warning), Is.True, "Warning or Error issue UPSTREAM_AUG");
        });
    }

    // M11 - Kozak context of the CDS AUG (-6..-1, AUG, +4, +5) equals the oracle: W1 GCCACCAUGGA, W2 CCCACCAUGAG (hand: last 6 nt of leader + 5'UTR, AUG, first two codon-2 nt).
    [TestCase(W1, "GCCACCAUGGA")]
    [TestCase(W2, "CCCACCAUGAG")]
    [TestCase(W3, "GCCACCAUGGA")]
    [TestCase(W4, "CCCACCAUGGA")]
    [TestCase(Wb, "GCCACCAUGUU")]
    public void Assemble_KozakContext_EqualsOracle(string name, string context)
    {
        var c = AssembleSupplied(name);
        Assert.Multiple(() =>
        {
            Assert.That(Str(Worked(name), "kozakContext"), Is.EqualTo(context), $"{name}: oracle kozakContext");
            Assert.That(c.FivePrimeUtr.Kozak.Context, Is.EqualTo(context), $"{name}: Kozak context of the CDS AUG");
        });
    }

    // S2 - GC breach is a Warning only: W1 window-50 range [0.36, 0.60] (oracle) vs caller bounds [0.40, 0.60]; defaults 0.30..0.70 enclose WB (0.38..0.66).
    [Test]
    [Category("Assumption")]
    public void Assemble_GcBoundsBreach_IsAWarningOnly()
    {
        var row = Worked(W1);
        var win = row.GetProperty("cdsGcWindow50");
        var tight = AssembleW1(o => o with { GcWindow = 50, GcMin = 0.40, GcMax = 0.60 });
        var wb = AssembleSupplied(Wb);
        Assert.Multiple(() =>
        {
            Assert.That(win[0].GetDouble(), Is.LessThan(0.40), "oracle: W1 minimum window GC below the bound");
            Assert.That(tight.Gc.MinWindowGc, Is.EqualTo(win[0].GetDouble()).Within(1e-12), "oracle cdsGcWindow50 min");
            Assert.That(tight.Gc.MaxWindowGc, Is.EqualTo(win[1].GetDouble()).Within(1e-12), "oracle cdsGcWindow50 max");
            Assert.That(tight.Gc.GlobalGc, Is.EqualTo(row.GetProperty("cdsGc").GetDouble()).Within(1e-12), "oracle cdsGc 0.4667");
            Assert.That(tight.Gc.Breach, Is.True, "R11: breach flag");
            Assert.That(tight.Issues.Any(i => i.Severity == IssueSeverity.Warning && i.Code == "GC_OUT_OF_RANGE"), Is.True, "R11: Warning");
            Assert.That(tight.IsValid, Is.True, "R11: never an Error, never a rewrite");
            Assert.That(wb.Gc.Breach, Is.False, "A2: defaults 0.30..0.70 enclose the published 0.38..0.66");
            Assert.That(wb.Gc.MinWindowGc, Is.EqualTo(Bnt.GetProperty("cdsGcWindow50")[0].GetDouble()).Within(1e-12), "WHO CDS window minimum 0.38");
            Assert.That(wb.Gc.MaxWindowGc, Is.EqualTo(Bnt.GetProperty("cdsGcWindow50")[1].GetDouble()).Within(1e-12), "WHO CDS window maximum 0.66");
            Assert.That(wb.Gc.GlobalGc, Is.EqualTo(Bnt.GetProperty("gcCds").GetDouble()).Within(1e-12), "WHO CDS GC 0.5697");
        });
    }

    #endregion

    #region Assemble - attached reports, modified nucleosides (M14, INV-9)

    private static void AssertImmunostimEquals(ImmunostimReport actual, ImmunostimReport expected, string label)
    {
        Assert.Multiple(() =>
        {
            Assert.That(actual.Uridines, Is.EqualTo(expected.Uridines), $"{label}: uridine profile");
            Assert.That(actual.Risk, Is.EqualTo(expected.Risk), $"{label}: risk");
            Assert.That(actual.RigI5pppRisk, Is.EqualTo(expected.RigI5pppRisk), $"{label}: RIG-I flag (capped)");
            Assert.That(actual.DsRna.Structure, Is.EqualTo(expected.DsRna.Structure), $"{label}: fold");
            Assert.That(actual.Cpg.CgCount, Is.EqualTo(expected.Cpg.CgCount), $"{label}: CpG count");
            Assert.That(actual.Motifs.Select(m => (m.Motif, m.Start)), Is.EqualTo(expected.Motifs.Select(m => (m.Motif, m.Start))), $"{label}: motifs");
        });
    }

    // M14 - reports are attached unmodified: Immunostim = MrnaImmunostim.Analyze(TranscriptRna, {f, capped}); tail = AnalyzeTail; cap compatible; f recorded.
    [Test]
    public void Assemble_W1_ReportsAreTheDelegatesOwnOutput()
    {
        var c = AssembleSupplied(W1);
        var row = Worked(W1);
        var expected = MrnaImmunostim.Analyze(c.TranscriptRna, new ImmunostimOptions(0.0, true));
        var tail = MrnaTailCap.AnalyzeTail(Str(row, "polyARna"));
        Assert.Multiple(() =>
        {
            AssertImmunostimEquals(c.Immunostim, expected, "W1");
            Assert.That(c.Immunostim.Uridines.Uridines, Is.EqualTo(row.GetProperty("uridinesInTranscript").GetInt32()), "oracle uridinesInTranscript");
            Assert.That(c.Tail.Length, Is.EqualTo(tail.Length).And.EqualTo(110), "S1 pt 6: A30 + linker + A70 = 110");
            Assert.That(c.Tail.ARuns, Is.EqualTo(tail.ARuns), "AnalyzeTail A runs 30, 70");
            Assert.That(c.Tail.NonAElements.Select(e => e.Sequence), Is.EqualTo(tail.NonAElements.Select(e => e.Sequence)), "the 10-nt linker");
            Assert.That(c.Cap.IsCompatible, Is.True, "AG cap, AG initiator");
            Assert.That(c.ModifiedUridineFraction, Is.Zero, "S3 pt 4: uridine mRNA, f = 0 recorded");
        });
    }

    // M14 - WB with f = 1 (m1Psi, WHO legend): Immunostim computed with f = 1, no unmodified uridine left, f recorded.
    [Test]
    public void Assemble_Bnt162b2WithFullModification_RecordsFractionAndPassesItOn()
    {
        var row = Worked(Wb);
        var o = SuppliedOptions(row) with { ModifiedUridineFraction = 1.0, ModifiedNucleoside = ModifiedNucleoside.N1MethylPseudouridine };
        var c = MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), o);
        var expected = MrnaImmunostim.Analyze(c.TranscriptRna, new ImmunostimOptions(1.0, true));
        Assert.Multiple(() =>
        {
            AssertImmunostimEquals(c.Immunostim, expected, "WB");
            Assert.That(c.ModifiedUridineFraction, Is.EqualTo(1.0), "R12: recorded");
            Assert.That(c.Immunostim.Uridines.UnmodifiedUridines, Is.Zero, "hand: U x (1 - 1) = 0");
            Assert.That(c.Immunostim.Uridines.Uridines, Is.EqualTo(Bnt.GetProperty("uridinesInTranscript").GetInt32()).And.EqualTo(801), "oracle: 801 U in the WHO transcript (S1 pt 8)");
            Assert.That(c.Modifications, Has.Count.EqualTo(801), "INV-9: f = 1 marks every uridine");
            Assert.That(c.TranscriptRna.Replace("U", "").Length + 801, Is.EqualTo(c.TranscriptRna.Length), "sequence stays A/C/G/U (R12)");
            Assert.That(c.Cds, Is.EqualTo(Str(row, "cds")), "modification never changes the sequence");
        });
    }

    // INV-9 - count = round-half-away(f x parent bases); positions are uridines of the transcript.
    [TestCase(0.5)]
    [TestCase(0.25)]
    public void Assemble_PartialModification_CountIsRoundHalfAwayOfFractionTimesParentBases(double f)
    {
        var row = Worked(W3);
        var o = SuppliedOptions(row) with { ModifiedUridineFraction = f, ModifiedNucleoside = ModifiedNucleoside.Pseudouridine };
        var c = MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), o);
        int uridines = row.GetProperty("uridinesInTranscript").GetInt32();
        int expected = (int)Math.Round(f * uridines, MidpointRounding.AwayFromZero);
        Assert.Multiple(() =>
        {
            Assert.That(c.Modifications, Has.Count.EqualTo(expected), $"W3 f={f}: round-half-away({f} x {uridines})");
            Assert.That(c.Modifications.All(m => c.TranscriptRna[m.Position] == 'U'), Is.True, "every modification sits on a uridine");
            Assert.That(c.Modifications.Select(m => m.Position).Distinct().Count(), Is.EqualTo(c.Modifications.Count), "one modification per position");
            Assert.That(c.ModifiedUridineFraction, Is.EqualTo(f), "recorded");
        });
    }

    #endregion

    #region Assemble - options: stops, linkers, signals, determinism (S3, S4, S5, S7)

    // S3 - stop codon list: [TGA, TGA] -> TGATGA (WHO 3874-3879), [TGA] -> TGA, [TAA] -> TAA; protein unchanged.
    [TestCase("TGA,TGA", "TGATGA")]
    [TestCase("TGA", "TGA")]
    [TestCase("TAA", "TAA")]
    [TestCase("TAG,TAA", "TAGTAA")]
    public void Assemble_StopCodonOption_DeterminesTheTerminalRun(string stops, string endsWith)
    {
        var c = AssembleW1(o => o with { StopCodons = stops.Split(',') });
        Assert.Multiple(() =>
        {
            Assert.That(c.Cds, Does.EndWith(endsWith), "S1 pt 4: terminal stop run as requested");
            Assert.That(c.PlannedProtein, Is.EqualTo(Str(Worked(W1), "plannedProtein")), "protein unchanged");
            Assert.That(c.Cds, Has.Length.EqualTo(3 * 109 + endsWith.Length), "R4 length");
            Assert.That(c.RoundTrip.StopCodonCount, Is.EqualTo(stops.Split(',').Length), "stop run length");
        });
    }

    // S4 - linker spellings: "None" and "" are the same spacer; uniform = per-junction list when equal.
    [Test]
    public void Assemble_LinkerSpellings_GiveTheSameProteinWhenEffectiveLinkersAreEqual()
    {
        string[] e = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"];
        var none = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { Linkers = ["None", "None"], AddMitd = false });
        var empty = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { Linkers = ["", ""], AddMitd = false });
        var uniform = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { UniformLinker = "HH", AddMitd = false });
        var perJunction = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { Linkers = ["HH", "HH"], AddMitd = false });
        Assert.Multiple(() =>
        {
            Assert.That(none.PlannedProtein, Is.EqualTo("MKLLEEVLLLALADGVQKVSVASTTTGV"), "hand: M + three epitopes without spacers (spacer length 0 legal, S5)");
            Assert.That(empty.PlannedProtein, Is.EqualTo(none.PlannedProtein), "\"None\" == \"\"");
            Assert.That(empty.Cds.Length, Is.EqualTo(none.Cds.Length), "same CDS length");
            Assert.That(uniform.PlannedProtein, Is.EqualTo("MKLLEEVLLLHHALADGVQKVHHSVASTTTGV"), "hand: uniform HH");
            Assert.That(perJunction.PlannedProtein, Is.EqualTo(uniform.PlannedProtein), "uniform = per-junction list");
        });
    }

    // A3 - default uniform linker (GGGGS)2 for three epitopes: protein = M-start + e1 GGGGSGGGGS e2 GGGGSGGGGS e3.
    [Test]
    [Category("Assumption")]
    public void Assemble_DefaultLinker_IsTheGlySerFlexibleTenMer()
    {
        var c = MrnaConstructAssembler.Assemble(["NLVPMVATV", "GILGFVFTL"], new MrnaConstructOptions { SignalPeptide = MrnaSignal.Tpa, AddMitd = false });
        Assert.That(c.PlannedProtein, Is.EqualTo(MrnaSignal.Tpa.AminoAcids + "NLVPMVATV" + "GGGGSGGGGS" + "GILGFVFTL"), "A3: default linker (GGGGS)2");
    }

    // S7 - signal variants with and without MITD: protein = signal + payload [+ MITD]; spans shift by the signal length.
    [TestCase("tPA", true)]
    [TestCase("tPA", false)]
    [TestCase("IgKappa", true)]
    [TestCase("IgKappa", false)]
    [TestCase("SEC", true)]
    [TestCase("SEC", false)]
    public void Assemble_SignalVariants_ProteinAndSpansFollowMrnaSignal(string signalName, bool mitd)
    {
        var signal = MrnaSignal.SignalPeptides.Single(s => s.Name == signalName);
        var c = MrnaConstructAssembler.Assemble(W1Epitopes, new MrnaConstructOptions { Linkers = W1Linkers, SignalPeptide = signal, AddMitd = mitd });
        string expected = signal.AminoAcids + "KLLEEVLLLHDHALADGVQKVHHSVASTTTGV" + (mitd ? MrnaSignal.Mitd.AminoAcids : "");
        int s0 = signal.AminoAcids.Length;
        Assert.Multiple(() =>
        {
            Assert.That(c.PlannedProtein, Is.EqualTo(expected), $"{signalName}/{mitd}: signal N-terminal, MITD C-terminal (R1)");
            Assert.That(c.EpitopeSpans.Select(Tup), Is.EqualTo(new[] { (s0, s0 + 9), (s0 + 12, s0 + 21), (s0 + 23, s0 + 32) }), $"{signalName}: hand spans shifted by the signal length {s0}");
            Assert.That(Protein(c.Cds, toFirstStop: true), Is.EqualTo(expected), "round trip");
            Assert.That(c.StartMethionineAdded, Is.False, "the signal starts with M");
        });
    }

    // S5 / INV-11 - determinism: two designed runs are identical.
    [Test]
    public void Assemble_Designed_IsDeterministic()
    {
        foreach (string name in new[] { W1, W2 })
        {
            var a = AssembleDesigned(name);
            var b = AssembleDesigned(name);
            Assert.Multiple(() =>
            {
                Assert.That(b.Cds, Is.EqualTo(a.Cds), $"{name}: CDS");
                Assert.That(b.Template, Is.EqualTo(a.Template), $"{name}: template");
                Assert.That(b.PlannedProtein, Is.EqualTo(a.PlannedProtein), $"{name}: protein");
                Assert.That(b.EpitopeSpans.Select(Tup), Is.EqualTo(a.EpitopeSpans.Select(Tup)), $"{name}: spans");
                Assert.That(b.Issues.Select(i => i.Code), Is.EqualTo(a.Issues.Select(i => i.Code)), $"{name}: issue codes in order");
                Assert.That(a.Cds, Does.StartWith("ATG"), $"{name}: ATG start");
            });
        }
    }

    // C2 - joint codon/structure design for a short protein round-trips; longer than MrnaCodonStructure.MaxDesignLength (4000 nt) is a documented refusal.
    [Test]
    public void Assemble_JointStructure_ShortProteinRoundTripsAndLongOneIsRefused()
    {
        var shortC = MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { SignalPeptide = MrnaSignal.Tpa, AddMitd = false, CodonMode = CodonMode.JointStructure, JointLambda = 0.0 });
        string longEpitope = string.Concat(Enumerable.Repeat("NLVPMVATV", MrnaCodonStructure.MaxDesignLength / 27 + 20));
        Assert.Multiple(() =>
        {
            Assert.That(Protein(shortC.Cds, toFirstStop: true), Is.EqualTo(MrnaSignal.Tpa.AminoAcids + "NLVPMVATV"), "MRNA-CODON-STRUCT-001 path keeps the protein");
            Assert.That(shortC.RoundTrip.Matches, Is.True, "round trip");
            Assert.That(() => MrnaConstructAssembler.Assemble([longEpitope], new MrnaConstructOptions { CodonMode = CodonMode.JointStructure, AddMitd = false }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "coding sequence > MaxDesignLength: refusal of MrnaCodonStructure.Design");
        });
    }

    // C3 - metamorphic: (a) reversing epitopes together with their linkers mirrors the spans; (b) appending a copy of the last epitope changes only the end of the protein.
    [Test]
    public void Assemble_Metamorphic_PermutationAndAppendLawsHold()
    {
        string[] e = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"];
        var fwd = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { Linkers = ["HDH", "HH"], SignalPeptide = MrnaSignal.Tpa, AddMitd = false });
        var rev = MrnaConstructAssembler.Assemble(e.Reverse().ToArray(), new MrnaConstructOptions { Linkers = ["HH", "HDH"], SignalPeptide = MrnaSignal.Tpa, AddMitd = false });
        var longer = MrnaConstructAssembler.Assemble([.. e, e[2]], new MrnaConstructOptions { Linkers = ["HDH", "HH", "AA"], SignalPeptide = MrnaSignal.Tpa, AddMitd = false });
        Assert.Multiple(() =>
        {
            Assert.That(rev.EpitopeSpans.Select(s => s.End - s.Start), Is.EqualTo(fwd.EpitopeSpans.Select(s => s.End - s.Start).Reverse()), "R1: epitope lengths mirror");
            Assert.That(rev.LinkerSpans.Select(s => s.End - s.Start), Is.EqualTo(fwd.LinkerSpans.Select(s => s.End - s.Start).Reverse()), "R1: linker lengths mirror");
            Assert.That(rev.PlannedProtein, Is.EqualTo(MrnaSignal.Tpa.AminoAcids + "SVASTTTGV" + "HH" + "ALADGVQKV" + "HDH" + "KLLEEVLLL"), "hand: reversed order and linkers");
            Assert.That(longer.PlannedProtein, Is.EqualTo(fwd.PlannedProtein + "AA" + "SVASTTTGV"), "R1: only the end of the protein changes");
            Assert.That(longer.EpitopeSpans.Take(3).Select(Tup), Is.EqualTo(fwd.EpitopeSpans.Select(Tup)), "earlier spans unchanged");
        });
    }

    #endregion

    #region Assemble - epitope-order extension point (S6, INV-12)

    private sealed class FixedOrderer(params int[] order) : IEpitopeOrderer
    {
        public IReadOnlyList<int> Order(IReadOnlyList<string> epitopes) => order;
    }

    // S6 / INV-12 - null orderer = given order; an orderer's permutation is used and the round trip holds for that order (A8).
    [Test]
    [Category("Assumption")]
    public void Assemble_Orderer_UsesThePermutationAndKeepsTheRoundTrip()
    {
        string[] e = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"];
        var given = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { UniformLinker = "GS", SignalPeptide = MrnaSignal.Tpa, AddMitd = false });
        var reversed = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { UniformLinker = "GS", SignalPeptide = MrnaSignal.Tpa, AddMitd = false, Orderer = new FixedOrderer(2, 1, 0) });
        var identity = MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { UniformLinker = "GS", SignalPeptide = MrnaSignal.Tpa, AddMitd = false, Orderer = new FixedOrderer(0, 1, 2) });
        Assert.Multiple(() =>
        {
            Assert.That(given.UsedOrder, Is.EqualTo(new[] { 0, 1, 2 }), "A8: null orderer = given order");
            Assert.That(given.PlannedProtein, Is.EqualTo("MDAMKRGLCCVLLLCGAVFVSP" + "KLLEEVLLL" + "GS" + "ALADGVQKV" + "GS" + "SVASTTTGV"), "hand: given order");
            Assert.That(reversed.UsedOrder, Is.EqualTo(new[] { 2, 1, 0 }), "the permutation is recorded");
            Assert.That(reversed.PlannedProtein, Is.EqualTo("MDAMKRGLCCVLLLCGAVFVSP" + "SVASTTTGV" + "GS" + "ALADGVQKV" + "GS" + "KLLEEVLLL"), "hand: reversed order");
            Assert.That(reversed.EpitopeSpans.Select(Tup), Is.EqualTo(new[] { (22, 31), (33, 42), (44, 53) }), "hand: spans of the reversed order");
            Assert.That(reversed.RoundTrip.RecoveredEpitopes, Is.EqualTo(new[] { "SVASTTTGV", "ALADGVQKV", "KLLEEVLLL" }), "INV-1 holds for the used order");
            Assert.That(Protein(reversed.Cds, toFirstStop: true), Is.EqualTo(reversed.PlannedProtein), "round trip");
            Assert.That(reversed.Junctions.Count, Is.EqualTo(given.Junctions.Count), "R9: 2 x 10 windows at k = 9 either way");
            Assert.That(identity.PlannedProtein, Is.EqualTo(given.PlannedProtein), "identity orderer = given order");
        });
    }

    [TestCase(new[] { 0, 0, 1 })]
    [TestCase(new[] { 0, 1 })]
    [TestCase(new[] { 0, 1, 2, 3 })]
    [TestCase(new[] { 0, 1, 3 })]
    [TestCase(new[] { -1, 0, 1 })]
    public void Assemble_InvalidPermutation_Throws(int[] permutation)
    {
        string[] e = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"];
        Assert.That(() => MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { UniformLinker = "GS", Orderer = new FixedOrderer(permutation) }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "R13: duplicate, short, long or out-of-range index is not a permutation");
    }

    #endregion

    #region Assemble - argument contracts (M16)

    // M16 - documented exceptions, no partial result (R1; MRNA-LINKER-001 / MRNA-IMMUNOSTIM-001 contracts).
    [Test]
    public void Assemble_NullEpitopes_Throws() =>
        Assert.That(() => MrnaConstructAssembler.Assemble(null!), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null list");

    [Test]
    public void Assemble_EmptyEpitopeList_Throws() =>
        Assert.That(() => MrnaConstructAssembler.Assemble([]), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "R1: at least one epitope");

    [TestCase(1)]
    [TestCase(3)]
    [TestCase(0)]
    public void Assemble_LinkerCountNotNMinusOne_Throws(int linkerCount)
    {
        string[] e = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"]; // N = 3 -> N - 1 = 2 linkers
        var linkers = Enumerable.Repeat("HH", linkerCount).ToList();
        Assert.That(() => MrnaConstructAssembler.Assemble(e, new MrnaConstructOptions { Linkers = linkers }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "R1: N epitopes need exactly N-1 linkers");
    }

    [TestCase("KLLEEVLLX")]
    [TestCase("KLLEE*LLL")]
    [TestCase("KLLEEUVLL")]
    [TestCase("KLLEEVLL1")]
    public void Assemble_ResidueOutsideTheTwentyStandard_Throws(string bad) =>
        Assert.That(() => MrnaConstructAssembler.Assemble([bad]), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "MRNA-LINKER-001: only the 20 standard residues");

    [Test]
    public void Assemble_SuppliedModeWithoutCds_Throws() =>
        Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { CodonMode = CodonMode.Supplied }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "CodonMode.Supplied needs SuppliedCds");

    // M16 - a supplied CDS that does not translate to the plan is refused (never repaired, R7); D3 non-synonymous codon 2.
    [Test]
    public void Assemble_SuppliedCdsThatDoesNotTranslateToThePlan_Throws()
    {
        var row = Worked(W3);
        string cds = Str(row, "cdsBody");
        string corrupted = cds[..(3 * 23)] + (cds.Substring(3 * 23, 3) == "GAA" ? "AAA" : "GAA") + cds[(3 * 23 + 3)..];
        Assert.That(() => MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), SuppliedOptions(row) with { SuppliedCds = corrupted }),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "R7: protein mismatch in the first epitope codon");
    }

    [Test]
    public void Assemble_UnknownEnzyme_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { ForbiddenEnzymes = ["NoSuchEnzymeI"] }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "unknown forbidden enzyme");
            Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { LinearizationEnzyme = "NoSuchEnzymeI" }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "unknown linearisation enzyme");
        });
    }

    [TestCase(double.NaN)]
    [TestCase(-0.01)]
    [TestCase(1.01)]
    [TestCase(double.PositiveInfinity)]
    public void Assemble_ModifiedFractionOutsideZeroOne_Throws(double f) =>
        Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { ModifiedUridineFraction = f }),
            NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(), "MRNA-IMMUNOSTIM-001 / MRNA-MODNUC-001: f in [0, 1]");

    [TestCase(0)]
    [TestCase(-3)]
    public void Assemble_JunctionKBelowOne_Throws(int k) =>
        Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV", "GILGFVFTL"], new MrnaConstructOptions { JunctionK = [k] }),
            NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(), "k >= 1");

    [Test]
    public void Assemble_StopCodonListInvalid_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { StopCodons = [] }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty stop list");
            Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { StopCodons = ["ATG"] }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "S3: ATG is not a stop codon");
            Assert.That(() => MrnaConstructAssembler.Assemble(["NLVPMVATV"], new MrnaConstructOptions { StopCodons = ["TGA", "TG"] }),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "S3: a stop codon has three nucleotides");
        });
    }

    #endregion

    // INV-13 - IsValid iff no Error issue (checked over the worked examples and the fixed-site case).
    [Test]
    public void Assemble_IsValid_IffNoErrorIssue()
    {
        var all = new[] { AssembleSupplied(W1), AssembleSupplied(W2), AssembleSupplied(Wb), AssembleW1(o => o with { ForbiddenEnzymes = ["XhoI"] }) };
        foreach (var c in all)
            Assert.That(c.IsValid, Is.EqualTo(c.Issues.All(i => i.Severity != IssueSeverity.Error)), "INV-13");
        Assert.That(all[^1].IsValid, Is.False, "the XhoI-in-3'UTR case has an Error");
    }

    #region U8 independent check (B32 U8g)

    // U8g F1 - a non-ASCII look-alike (U+017F long s upper-cases to 'S' under ToUpperInvariant) is rejected and the message quotes the character the caller wrote,
    // not its case-folded image (a message "Character 'S' is not A, C, G, T or U" misleads). Same for the standalone checks.
    [Test]
    public void NonAsciiLookAlike_IsRejectedAndQuotedAsWritten()
    {
        const string longS = "\u017F";
        string body = AssembleW1().Cds[..^3];
        var supplied = Assert.Throws<ArgumentException>(() => MrnaConstructAssembler.Assemble(W1Epitopes,
            SuppliedOptions(Worked(W1)) with { SuppliedCds = body[..5] + longS + body[6..] }));
        var tail = Assert.Throws<ArgumentException>(() => MrnaConstructAssembler.Assemble(W1Epitopes, SuppliedOptions(Worked(W1)) with { PolyATail = "AAA" + longS }));
        var gc = Assert.Throws<ArgumentException>(() => MrnaConstructAssembler.AnalyzeGc("GC" + longS + "C", 2, 0.3, 0.7));
        var rt = Assert.Throws<ArgumentException>(() => MrnaConstructAssembler.VerifyRoundTrip("ATGAAA" + longS + "GA", "MK"));
        Assert.Multiple(() =>
        {
            Assert.That(supplied!.Message, Does.Contain(longS), "supplied CDS");
            Assert.That(tail!.Message, Does.Contain(longS), "poly(A) tail");
            Assert.That(gc!.Message, Does.Contain(longS), "AnalyzeGc");
            Assert.That(rt!.Message, Does.Contain(longS), "VerifyRoundTrip");
        });
    }

    // U8g F2 - AssessStability with a coding sequence shorter than the 14-nt AUP_init window throws ArgumentOutOfRangeException (documented) and does so BEFORE
    // the immunostimulation fold is spent: the failing call must cost less than a complete assembly of the same transcript (a 1 100 nt 3'UTR makes the fold dominant;
    // before the fix the failing call folded the transcript, filled the memo and threw afterwards, so the later complete assembly was the cheaper one).
    [Test]
    public void AssessStability_ShortCds_FailsBeforeTheImmunostimFold()
    {
        var rng = new Random(20261223);
        var utr3 = new UtrElement("custom", UtrPart.ThreePrime, new string(Enumerable.Range(0, 1100).Select(_ => "ACGT"[rng.Next(4)]).ToArray()), "test", Array.Empty<UtrSegment>());
        var options = new MrnaConstructOptions { AddMitd = false, ThreePrimeUtr = utr3, CodonMode = CodonMode.Supplied, SuppliedCds = "ATGGCT" };
        string[] epitopes = ["A"];

        var sw = System.Diagnostics.Stopwatch.StartNew();
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaConstructAssembler.Assemble(epitopes, options with { AssessStability = true }));
        TimeSpan failing = sw.Elapsed;
        sw.Restart();
        var complete = MrnaConstructAssembler.Assemble(epitopes, options);
        TimeSpan full = sw.Elapsed;

        Assert.Multiple(() =>
        {
            Assert.That(complete.Stability, Is.Null);
            Assert.That(failing, Is.LessThan(full), "the failing call must not fold the transcript");
        });
    }

    #endregion

    // sanity of the corpus shape used by every test above: the five worked examples plus one reference, negative-control, formula and enzyme row.
    [Test]
    public void OracleCorpus_HasTheDocumentedRowKinds()
    {
        var kinds = OfKind("worked_example").Select(r => r.GetProperty("name").GetString()).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(kinds, Is.EquivalentTo(new[] { W1, W2, W3, W4, Wb }), "TestSpec header: five worked examples");
            foreach (string kind in new[] { "bnt162b2_reference", "negative_controls", "junction_count_formula", "enzyme_sites" })
                Assert.That(OfKind(kind).Count(), Is.EqualTo(1), $"one {kind} row");
            Assert.That(OfKind("junction_count_formula").Single().GetProperty("cases").GetArrayLength(), Is.EqualTo(24), "D4: 24 formula cases");
            Assert.That(Bnt.GetProperty("whoLength").GetInt32(), Is.EqualTo(4284), "WHO sequence length");
        });
    }
}
