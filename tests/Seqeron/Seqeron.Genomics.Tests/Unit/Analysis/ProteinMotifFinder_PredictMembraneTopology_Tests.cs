// PROTMOTIF-TM-001 — membrane topology (TopPred)
// Evidence: docs/Evidence/PROTMOTIF-TM-001-Evidence.md
// Source:   von Heijne G (1992) J Mol Biol 225:487-494; expected values printed by TopPred 1.10 (GES scale, defaults).
// Oracle:   tools/review/oracles/B14/membrane_topology_toppred_oracle.py

using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>UniProt sequences shared by the PROTMOTIF-TM-001 tests.</summary>
internal static class MembraneProteinSequences
{
    /// <summary>P02945 BACR_HALSA.</summary>
    internal const string Bacteriorhodopsin =
        "MLELLPTAVEGVSQAQITGRPEWIWLALGTALMGLGTLYFLVKGMGVSDPDAKKFYAITTLVPAIAFTMYLSMLLGYGLTMVPFGGEQNP" +
        "IYWARYADWLFTTPLLLLDLALLVDADQGTILALVGADGIMIGTGLVGALTKVYSYRFVWWAISTAAMLYILYVLFFGFTSKAESMRPEV" +
        "ASTFKVLRNVTVVLWSAYPVVWLIGSEGAGIVPLNIETLLFMVLDVSAKVGFGLILLRSRAIFGEAEAPEPSAGDGAAATSD";

    /// <summary>P07550 ADRB2_HUMAN.</summary>
    internal const string Beta2AdrenergicReceptor =
        "MGQPGNGSAFLLAPNGSHAPDHDVTQERDEVWVVGMGIVMSLIVLAIVFGNVLVITAIAKFERLQTVTNYFITSLACADLVMGLAVVPFG" +
        "AAHILMKMWTFGNFWCEFWTSIDVLCVTASIETLCVIAVDRYFAITSPFKYQSLLTKNKARVIILMVWIVSGLTSFLPIQMHWYRATHQE" +
        "AINCYANETCCDFFTNQAYAIASSIVSFYVPLVIMVFVYSRVFQEAKRQLQKIDKSEGRFHVQNLSQVEQDGRTGHGLRRSSKFCLKEHK" +
        "ALKTLGIIMGTFTLCWLPFFIVNIVHVIQDNLIRKEVYILLNWIGYVNSGFNPLIYCRSPDFRIAFQELLCLRRSSLKAYGNGYSSNGNT" +
        "GEQSGYHVEQEKENKLLCEDLPGTEDFVGHQGTVPSDNIDSQGRNCSTNDSLL";

    /// <summary>P0AEX9 MALE_ECOLI, a periplasmic protein with a signal peptide.</summary>
    internal const string MaltoseBindingProtein =
        "MKIKTGARILALSALTTMMFSASALAKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAH" +
        "DRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEP" +
        "YFTWPLIAADGGYAFKYENGKYDIKDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNIDTSKVNYGV" +
        "TVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNKDKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIP" +
        "QMSAFWYAVRTAVINAASGRQTVDEALKDAQTRITK";

    /// <summary>P69905 HBA_HUMAN.</summary>
    internal const string HemoglobinAlpha =
        "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAH" +
        "KLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";
}

[TestFixture]
[Category("PROTMOTIF-TM-001")]
public class ProteinMotifFinder_PredictMembraneTopology_Tests
{
    private const double PrintedScore = 0.0005 + 1e-9;   // TopPred prints scores with 3 decimals
    private const double PrintedValue = 0.005 + 1e-9;    // and distances and probabilities with 2

    private static int[] Starts(MembraneTopology topology) => topology.Segments.Select(s => s.Start + 1).ToArray();

    [Test]
    public void Bacteriorhodopsin_CandidateSegments_MatchTopPred()
    {
        var segments = PredictMembraneTopology(MembraneProteinSequences.Bacteriorhodopsin).CandidateSegments;

        (int Start, double Score, bool Certain)[] expected =
        [
            (22, 1.869, true), (57, 1.941, true), (96, 0.901, false), (119, 1.345, true),
            (151, 2.056, true), (189, 1.331, true), (217, 0.871, false),
        ];
        Assert.Multiple(() =>
        {
            Assert.That(segments.Select(s => (s.Start + 1, s.IsCertain)), Is.EqualTo(expected.Select(e => (e.Start, e.Certain))));
            Assert.That(segments.Select(s => s.Score), Is.EqualTo(expected.Select(e => e.Score)).Within(PrintedScore));
            Assert.That(segments.Select(s => s.End - s.Start + 1), Is.All.EqualTo(21));
        });
    }

    // Seven helices with the N-terminus outside is the known fold of bacteriorhodopsin.
    [Test]
    public void Bacteriorhodopsin_Topologies_MatchTopPred()
    {
        var topologies = PredictMembraneTopology(MembraneProteinSequences.Bacteriorhodopsin).Topologies;

        Assert.Multiple(() =>
        {
            Assert.That(topologies.Select(t => t.ChargeBias), Is.EqualTo(new[] { -5, 3, -2, 0 }));
            Assert.That(topologies.Select(t => t.NTerminus), Is.EqualTo(new[]
            {
                MembraneSide.Extracytoplasmic, MembraneSide.Cytoplasmic, MembraneSide.Extracytoplasmic, MembraneSide.Undecided,
            }));
            Assert.That(topologies.Select(t => t.Probability), Is.EqualTo(new[] { 0.68, 0.68, 1.00, 0.75 }).Within(PrintedValue));
            Assert.That(topologies.Select(t => t.Segments.Count), Is.EqualTo(new[] { 7, 6, 5, 6 }));
        });
    }

    [Test]
    public void Bacteriorhodopsin_LoopsOfBestTopology_MatchTopPred()
    {
        var loops = PredictMembraneTopology(MembraneProteinSequences.Bacteriorhodopsin).Topologies[0].Loops;

        const MembraneSide Out = MembraneSide.Extracytoplasmic, In = MembraneSide.Cytoplasmic;
        Assert.Multiple(() =>
        {
            Assert.That(loops.Select(l => (l.Start + 1, l.End + 1, l.LysArgCount, l.Side)), Is.EqualTo(new[]
            {
                (1, 21, 1, Out), (43, 56, 3, In), (78, 95, 1, Out), (117, 118, 0, In),
                (140, 150, 2, Out), (172, 188, 4, In), (210, 216, 0, Out), (238, 262, 2, In),
            }));
            Assert.That(loops.Select(l => l.CytExtDistance),
                Is.EqualTo(new[] { 0.17, 0.86, 0.93, -0.62, 1.28, 0.45, 0.77, -0.30 }).Within(PrintedValue));
        });
    }

    // Loops 97-150 and 221-273 count, the 119-residue tail 295-413 (> 60) does not: its composition gives DCYTEXT.
    [Test]
    public void Beta2AdrenergicReceptor_MatchesTopPred()
    {
        var topologies = PredictMembraneTopology(MembraneProteinSequences.Beta2AdrenergicReceptor).Topologies;

        Assert.Multiple(() =>
        {
            Assert.That(topologies, Has.Count.EqualTo(2));
            Assert.That(Starts(topologies[0]), Is.EqualTo(new[] { 31, 76, 151, 200, 274 }));
            Assert.That(topologies[0].ChargeBias, Is.EqualTo(18));
            Assert.That(topologies[0].CytExtDifference, Is.EqualTo(-0.49).Within(PrintedValue));
            Assert.That(topologies[0].NTerminalChargeDifference, Is.EqualTo(-5));
            Assert.That(Starts(topologies[1]), Is.EqualTo(new[] { 31, 76, 110, 151, 200, 274 }));
            Assert.That(topologies[1].ChargeBias, Is.EqualTo(-16));
            Assert.That(topologies[1].CytExtDifference, Is.EqualTo(0.49).Within(PrintedValue));
        });
    }

    // TopPred cannot tell a signal peptide from a helix; both proteins are soluble.
    [Test]
    public void SolubleProteins_MatchTopPred()
    {
        var malE = PredictMembraneTopology(MembraneProteinSequences.MaltoseBindingProtein);
        var hemoglobin = PredictMembraneTopology(MembraneProteinSequences.HemoglobinAlpha);

        Assert.Multiple(() =>
        {
            Assert.That(malE.CandidateSegments.Select(s => (s.Start + 1, s.IsCertain)), Is.EqualTo(new[] { (8, true) }));
            Assert.That(malE.Topologies[0].ChargeBias, Is.EqualTo(3));
            Assert.That(hemoglobin.CandidateSegments.Select(s => (s.Start + 1, s.IsCertain)), Is.EqualTo(new[] { (101, false) }));
            Assert.That(hemoglobin.CandidateSegments[0].Probability, Is.EqualTo((0.900 - 0.6) / 0.4).Within(0.002));
        });
    }

    // Residue 2 is Leu, so the prokaryotic rule gives no N-terminal charge; toppred -e adds one. The seven-helix
    // bias goes from -5 to -4 and the six-helix bias from 3 to 4; the latter ranks first (more probable segments).
    [Test]
    public void Eukaryote_AlwaysCountsTheNTerminalCharge()
    {
        var topology = PredictMembraneTopology(
            MembraneProteinSequences.Bacteriorhodopsin, new MembraneTopologyOptions { Eukaryote = true }).Topologies[0];

        Assert.That((topology.ChargeBias, topology.Segments.Count), Is.EqualTo((4, 6)));
    }

    // Trapezoid 1..5, 6 x 11, 5..1 over (5 + 1)(11 + 5) = 96: a single Ile (3.1) in Gly (1.0) at the window centre.
    [Test]
    public void Score_IsTheTrapezoidMean()
    {
        string sequence = new string('G', 10) + "I" + new string('G', 10);

        var segment = PredictMembraneTopology(sequence).CandidateSegments.Single();

        Assert.That(segment.Score, Is.EqualTo(1.0 + 6 * 2.1 / 96).Within(1e-12));
    }

    [Test]
    public void WedgeZero_IsTheRectangularKyteDoolittleWindow()
    {
        var options = new MembraneTopologyOptions
        {
            CoreWindow = 19, WedgeWindow = 0, PutativeCutoff = 1.6, CertainCutoff = 1.6,
            Scale = ProteinPhysicochemistry.KyteDoolittle,
        };

        var topology = PredictMembraneTopology(MembraneProteinSequences.Bacteriorhodopsin, options);

        // Peaks of the Biopython profile (see PredictTransmembraneHelices_Bacteriorhodopsin_MatchesBiopythonProfile).
        Assert.That(topology.CandidateSegments.Max(s => s.Score), Is.EqualTo(2.115789).Within(1e-6));
        Assert.That(topology.CandidateSegments.Select(s => s.IsCertain), Is.All.True);
    }

    // A putative segment at the very N-terminus (KKK in its outer flank) that is left out of the membrane belongs to
    // the first loop with all its residues.
    [Test]
    public void SkippedTerminalSegment_CountsAllItsLysArg()
    {
        const string Tail = "KKKLLLLLLLLLLLLLLLLLL";
        string sequence = Tail + "GSGSGSGS" + new string('L', 21) + "GSGSGS";
        var options = new MembraneTopologyOptions { CertainCutoff = 2.75 };

        var prediction = PredictMembraneTopology(sequence, options);
        var skipped = prediction.Topologies.Single(t => t.Segments.Count == 1 && t.Segments[0].IsCertain);

        Assert.That(prediction.CandidateSegments[0].IsCertain, Is.False);
        Assert.That(skipped.Loops[0].LysArgCount, Is.EqualTo(3));
        Assert.That(skipped.ChargeBias, Is.EqualTo(3), "residue 2 is Lys: no N-terminal charge");
    }

    [Test]
    public void ElevenPutativeSegments_GiveNoTopologies_AsTopPred()
    {
        // toppred: "too many putative segments to calculate best topologies"
        string unit = new string('A', 9) + "SSS" + new string('A', 9) + "DDDDD";
        string Repeat(int n) => string.Concat(Enumerable.Repeat(unit, n));

        var ten = PredictMembraneTopology(Repeat(10), new MembraneTopologyOptions { CertainCutoff = 5 });
        var eleven = PredictMembraneTopology(Repeat(11), new MembraneTopologyOptions { CertainCutoff = 5 });

        Assert.Multiple(() =>
        {
            Assert.That(ten.CandidateSegments, Has.Count.EqualTo(10));
            Assert.That(ten.Topologies, Has.Count.EqualTo((1 << 10) - 1), "every non-empty subset");
            Assert.That(eleven.CandidateSegments, Has.Count.EqualTo(11));
            Assert.That(eleven.Topologies, Is.Empty);
        });
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("LLLLLLLLLLLLLLLLLLLL", Description = "20 residues, one below the full window")]
    [TestCase("DDDDDDDDDDDDDDDDDDDDDDDDDDDDDD")]
    public void NothingToPredict_ReturnsEmpty(string? sequence)
    {
        var prediction = PredictMembraneTopology(sequence!);

        Assert.That(prediction.CandidateSegments, Is.Empty);
        Assert.That(prediction.Topologies, Is.Empty);
    }

    [Test]
    public void LowerCaseInput_GivesTheSameResult()
    {
        string sequence = MembraneProteinSequences.Bacteriorhodopsin;

        Assert.That(PredictMembraneTopology(sequence.ToLowerInvariant()).CandidateSegments,
            Is.EqualTo(PredictMembraneTopology(sequence).CandidateSegments));
    }

    // A window longer than the sequence predicts nothing, also when core + 2·wedge exceeds int.MaxValue.
    [TestCase(int.MaxValue, 5)]
    [TestCase(11, int.MaxValue)]
    [TestCase(int.MaxValue, int.MaxValue)]
    [TestCase(1, 1_073_741_824)] // 2·wedge wraps to int.MinValue
    public void HugeWindow_ReturnsEmpty(int core, int wedge)
    {
        var options = new MembraneTopologyOptions { CoreWindow = core, WedgeWindow = wedge };

        var prediction = PredictMembraneTopology(MembraneProteinSequences.Bacteriorhodopsin, options);

        Assert.That(prediction.CandidateSegments, Is.Empty);
        Assert.That(prediction.Topologies, Is.Empty);
    }

    // The weight sum (q + 1)(n + q) exceeds int.MaxValue here; the window mean of a constant profile is that constant.
    [Test]
    public void LongWindow_WeightSumDoesNotOverflow()
    {
        var options = new MembraneTopologyOptions { CoreWindow = 50_000, WedgeWindow = 50_000 };

        var segment = PredictMembraneTopology(new string('I', 150_000), options).CandidateSegments[0];

        Assert.That(segment.Score, Is.EqualTo(3.1).Within(1e-9));
    }

    // Same limits as the toppred command line.
    [Test]
    public void OptionsOutsideTopPredRange_Throw()
    {
        MembraneTopologyOptions[] invalid =
        [
            new() { CoreWindow = -1 }, new() { WedgeWindow = -1 }, new() { CoreWindow = 0, WedgeWindow = 0 },
            new() { CertainCutoff = 0.5 }, new() { CertainCutoff = double.NaN }, new() { MinSegmentSpacing = 0 },
            new() { CriticalLoopLength = 0 },
        ];

        Assert.Multiple(() =>
        {
            foreach (var options in invalid)
                Assert.Throws<ArgumentOutOfRangeException>(() => PredictMembraneTopology("L", options), options.ToString());
        });
    }
}
