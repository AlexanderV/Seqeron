using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ProteinMotifFinderTests
{
    // Signal Peptide tests moved to ProteinMotifFinder_DomainPrediction_Tests.cs (PROTMOTIF-DOMAIN-001)

    #region Transmembrane Prediction Tests

    [Test]
    public void PredictTransmembraneHelices_HydrophobicStretch_FindsHelix()
    {
        // 20+ hydrophobic amino acids
        string protein = "AAAA" + new string('L', 22) + "EEEE";
        var helices = PredictTransmembraneHelices(protein, windowSize: 19, threshold: 1.0).ToList();

        Assert.That(helices, Has.Count.EqualTo(1), "Single TM helix expected");
        Assert.That(helices[0].Start, Is.EqualTo(0));
        Assert.That(helices[0].End, Is.EqualTo(29));
        Assert.That(helices[0].Score, Is.EqualTo(3.8).Within(0.01));
    }

    [Test]
    public void PredictTransmembraneHelices_NoHydrophobic_ReturnsEmpty()
    {
        string protein = new string('E', 50);
        var helices = PredictTransmembraneHelices(protein).ToList();

        Assert.That(helices, Is.Empty);
    }

    [Test]
    public void PredictTransmembraneHelices_MultipleTM_FindsAll()
    {
        // Multi-pass membrane protein: 3 TM segments separated by loops
        string loop = "EEEEEEEEEEE";
        string tm = new string('L', 22);
        string protein = tm + loop + tm + loop + tm;

        var helices = PredictTransmembraneHelices(protein, threshold: 1.0).ToList();

        Assert.That(helices, Has.Count.EqualTo(3), "Three TM helices expected");
        Assert.Multiple(() =>
        {
            Assert.That(helices[0].Start, Is.EqualTo(0));
            Assert.That(helices[1].Start, Is.EqualTo(26));
            Assert.That(helices[2].Start, Is.EqualTo(59));
        });
    }

    [Test]
    public void PredictTransmembraneHelices_ShortSequence_ReturnsEmpty()
    {
        var helices = PredictTransmembraneHelices("LLLLL").ToList();
        Assert.That(helices, Is.Empty);
    }

    #endregion

    #region Disorder Prediction Tests

    // The TOP-IDP scale and region rules are those of DisorderPredictor (DISORDER-PRED-001 / DISORDER-REGION-001).
    [Test]
    public void PredictDisorderedRegions_EqualsDisorderPredictor()
    {
        string protein = "LLLLVVVV" + "PEKSPEKSPPEKSPEKS" + "LLLLVVVV";
        var reference = DisorderPredictor.PredictDisorderRegions(protein);

        var regions = PredictDisorderedRegions(protein).ToList();

        Assert.That(regions, Has.Count.EqualTo(1));
        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(reference.DisorderedRegions.Select(r => (r.Start, r.End))));
        Assert.That(regions[0].Score, Is.EqualTo(reference.ResiduePredictions.Max(r => r.DisorderScore)));
    }

    [Test]
    public void PredictDisorderedRegions_Ordered_ReturnsEmpty()
    {
        // Order-promoting: I, V, L, W, F
        string protein = new string('I', 30) + new string('V', 30);
        var regions = PredictDisorderedRegions(protein, threshold: 0.6).ToList();

        Assert.That(regions, Is.Empty);
    }

    [Test]
    public void PredictDisorderedRegions_ShortSequence_IsOneRun()
    {
        // Campen 2008 defines no minimum region length (R3-A7.3): 4 prolines (normalised score 1.0) are one disordered run.
        var regions = PredictDisorderedRegions("PPPP").ToList();
        Assert.That(regions, Is.EqualTo(new[] { (0, 3, 1.0) }));
    }

    #endregion

    // Coiled-coil prediction tests moved to the canonical file
    // ProteinMotifFinder_PredictCoiledCoils_Tests.cs (PROTMOTIF-CC-001). The previous tests here
    // encoded the now-removed fabricated position-weight table and are superseded.

    // Low-complexity-region tests moved to the canonical file
    // ProteinMotifFinder_FindLowComplexityRegions_Tests.cs (PROTMOTIF-LC-001). The previous tests here
    // encoded an invented "dominant single-AA frequency" rule (now removed in favour of the SEG
    // Wootton & Federhen complexity measure) and are superseded.

    // Domain Finding tests moved to ProteinMotifFinder_DomainPrediction_Tests.cs (PROTMOTIF-DOMAIN-001)

    // Case sensitivity tests moved to ProteinMotifFinder_DomainPrediction_Tests.cs (PROTMOTIF-DOMAIN-001)

    #region Integration Tests

    [Test]
    public void FullWorkflow_AnalyzeProtein()
    {
        // A sample protein with multiple features
        string protein = "MKRLLLLLLLLLLLLLLLLLLASAG" + // Signal peptide
                        "NFTAAAA" +                      // N-glycosylation
                        "SARK" +                         // PKC site
                        "RGDAAA" +                       // Cell attachment
                        new string('L', 22) +            // TM helix
                        "EEEEE";

        var motifs = FindCommonMotifs(protein).ToList();
        // Signal-peptide prediction is covered by PROTMOTIF-SP-001
        // (ProteinMotifFinder_PredictSignalPeptide_Tests.cs).

        Assert.Multiple(() =>
        {
            // 94 = PROSITE ps_scan reference (scanPattern, default greedy/overlaps/no-includes):
            // NES1 21, SIM1 34, SIM2 34, PS00001/PS00005/PS00008/PS00016/PS00029 1 each. Before the
            // 2026-09 fix, 4 NES hits lying entirely inside another NES hit were also reported.
            Assert.That(motifs, Has.Count.EqualTo(94), "Total motifs including NES, SUMO, glycosylation, PKC, RGD, leucine zipper");
            Assert.That(motifs.Any(m => m.MotifName == "RGD"), Is.True, "RGD cell attachment motif");
            Assert.That(motifs.Any(m => m.MotifName == "ASN_GLYCOSYLATION"), Is.True, "N-glycosylation site");
        });
    }

    [Test]
    public void FullWorkflow_LargeProtein()
    {
        // Generate a deterministic 500-residue protein (seed=42)
        var random = new Random(42);
        var aas = "ACDEFGHIKLMNPQRSTVWY";
        var protein = new string(Enumerable.Range(0, 500)
            .Select(_ => aas[random.Next(aas.Length)]).ToArray());

        var motifs = FindCommonMotifs(protein).ToList();
        var tm = PredictTransmembraneHelices(protein).ToList();
        var disorder = PredictDisorderedRegions(protein).ToList();
        var domains = FindDomains(protein).ToList();
        // Signal-peptide prediction is covered by PROTMOTIF-SP-001
        // (ProteinMotifFinder_PredictSignalPeptide_Tests.cs).

        Assert.Multiple(() =>
        {
            // ps_scan: PS00001 1, PS00004 1, PS00005 5, PS00006 7, PS00008 3, NES1 4, SIM1 2, SIM2 2.
            Assert.That(motifs, Has.Count.EqualTo(25), "Deterministic motif count for seed=42");
            Assert.That(tm, Is.Empty, "No TM helices in random sequence");
            // TOP-IDP, window 21, cutoff 0.542, every maximal run (Campen defines no minimum length, R3-A7.3); recomputed in Python with
            // a port of System.Random(42) (the runs of at least 5 residues are 44-56, 276-286, 289-320).
            Assert.That(disorder.Select(d => (d.Start, d.End)), Is.EqualTo(new[]
            {
                (41, 42), (44, 56), (59, 61), (140, 141), (153, 154), (276, 286), (289, 320), (480, 482), (496, 499)
            }));
            Assert.That(domains, Is.Empty, "No domains in random sequence");
        });
    }

    #endregion
}

