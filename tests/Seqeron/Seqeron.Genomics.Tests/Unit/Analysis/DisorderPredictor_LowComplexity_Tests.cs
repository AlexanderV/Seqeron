// DISORDER-LC-001 — Low-Complexity Region Detection in Protein Sequences (SEG)
// Evidence: docs/Evidence/DISORDER-LC-001-Evidence.md
// TestSpec: tests/TestSpecs/DISORDER-LC-001.md
// Source: Wootton J.C., Federhen S. (1993). Comput. Chem. 17(2):149-163;
//         seg.c / genwin.c of the original program (Debian ncbi-seg 0.0.20000620, the numeric oracle);
//         NCBI BLAST blast_seg.c (kSegWindow=12, kSegLocut=2.2, kSegHicut=2.5);
//         GCG/NCBI seg help (complexity = Shannon entropy, bits/residue, max log2(20)=4.322).
using System.Globalization;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// DISORDER-LC-001: Low-Complexity Region Detection (SEG).
/// Complexity H = -Σ pᵢ·log₂(pᵢ) over the window composition (bits/residue).
/// Defaults: triggerWindow W=12, K1=2.2, K2=2.5.
/// </summary>
[TestFixture]
public class DisorderPredictor_LowComplexity_Tests
{
    // Human p53, UniProt P04637 (393 aa).
    private const string P53 =
        "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD";

    private static (int, int)[] Spans(IEnumerable<(int Start, int End, double Complexity)> regions) =>
        regions.Select(r => (r.Start, r.End)).ToArray();

    #region PredictLowComplexityRegions — MUST

    // M1 — Homopolymer ≥ W: each 12-window has H=0 ≤ K1=2.2 → one segment over whole run.
    [Test]
    public void PredictLowComplexityRegions_PolyQ26_SingleRegionWholeSequence()
    {
        string polyQ = new string('Q', 26);

        var regions = DisorderPredictor.PredictLowComplexityRegions(polyQ).ToList();

        Assert.That(regions, Has.Count.EqualTo(1),
            "26-residue homopolymer: every window has entropy 0 ≤ K1, so exactly one merged segment is expected");
        Assert.Multiple(() =>
        {
            Assert.That(regions[0].Start, Is.EqualTo(0), "segment must start at index 0");
            Assert.That(regions[0].End, Is.EqualTo(25), "segment must span to the last index (0-based inclusive)");
            Assert.That(regions[0].Complexity, Is.EqualTo(0.0).Within(1e-12), "poly-Q: entropy 0 (seg header complexity=0.00)");
        });
    }

    // M2 — Max-complexity sequence: each 12-window has ≥12 distinct residues,
    // H ≥ log₂(12) ≈ 3.585 bits > K2=2.5 → no segment triggers or extends.
    [Test]
    public void PredictLowComplexityRegions_AllTwentyAminoAcidsTwice_NoRegions()
    {
        string complex = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"; // 40 AA

        var regions = DisorderPredictor.PredictLowComplexityRegions(complex).ToList();

        Assert.That(regions, Is.Empty,
            "every 12-window has ≥12 distinct residues (H ≈ 3.585 bits > K2=2.5), so no low-complexity region exists");
    }

    // M3 — Four residue types × 3 each in a 12-window: H = 2.0 bits ≤ K1=2.2 → triggers.
    [Test]
    public void PredictLowComplexityRegions_FourTypesEntropy2_TriggersOneRegion()
    {
        string fourTypes = "AAACCCDDDEEE"; // L=12, H = -4·(0.25·log₂0.25) = 2.0 bits

        var regions = DisorderPredictor.PredictLowComplexityRegions(fourTypes).ToList();

        Assert.That(regions, Has.Count.EqualTo(1),
            "window entropy 2.0 bits ≤ K1=2.2 → exactly one triggered segment");
        Assert.Multiple(() =>
        {
            Assert.That(regions[0].Start, Is.EqualTo(0), "segment starts at 0");
            Assert.That(regions[0].End, Is.EqualTo(11), "segment ends at last index 11");
        });
    }

    // M4 — Same input, strict K1=0.5: H=2.0 > 0.5 → no trigger.
    [Test]
    public void PredictLowComplexityRegions_FourTypesEntropy2_StrictTrigger_NoRegions()
    {
        string fourTypes = "AAACCCDDDEEE"; // H = 2.0 bits

        var regions = DisorderPredictor.PredictLowComplexityRegions(
            fourTypes, triggerThreshold: 0.5).ToList();

        Assert.That(regions, Is.Empty,
            "with K1=0.5, window entropy 2.0 bits > 0.5 → nothing triggers");
    }

    // M5 — Two-residue block 12×A + 12×L: each window has at most two types,
    // H ≤ log₂(2)=1.0 bits ≤ K1=2.2 → single merged segment over [0,23].
    [Test]
    public void PredictLowComplexityRegions_DipeptideBlock_SingleMergedRegion()
    {
        string sequence = new string('A', 12) + new string('L', 12); // 24 AA

        var regions = DisorderPredictor.PredictLowComplexityRegions(sequence).ToList();

        Assert.That(regions, Has.Count.EqualTo(1),
            "every window has ≤2 residue types (H ≤ 1.0 bit ≤ K1), so spans merge into one segment");
        Assert.Multiple(() =>
        {
            Assert.That(regions[0].Start, Is.EqualTo(0), "merged segment starts at 0");
            Assert.That(regions[0].End, Is.EqualTo(23), "merged segment ends at last index 23");
        });
    }

    // M6 — Two homopolymer runs separated by a max-complexity spacer. `seg -l` (ncbi-seg 0.0.20000620) reports
    // 1-20 and 81-100: the raw K2 contigs are trimmed back to the minimal-P0 sub-segments, i.e. the two runs.
    [Test]
    public void PredictLowComplexityRegions_TwoRunsWithHighComplexitySpacer_TwoRegions()
    {
        string sequence = new string('Q', 20) + string.Concat(Enumerable.Repeat("ACDEFGHIKLMNPQRSTVWY", 3)) + new string('A', 20);

        var regions = DisorderPredictor.PredictLowComplexityRegions(sequence).ToList();

        Assert.That(regions, Is.EqualTo(new[] { (0, 19, 0.0), (80, 99, 0.0) }));
    }

    // M7 / M8 (R5-A3) — the former unsourced "X-rich" / "X/Y-rich" dominant-residue label is replaced by the seg header value: Complexity =
    // Shannon entropy (bits/residue) of the whole segment (`seg -l` prints complexity=%4.2f). Poly-A: 0; 12xA + 12xL: exactly 1 bit.
    [Test]
    public void PredictLowComplexityRegions_ComplexityIsTheSegmentEntropy()
    {
        var polyA = DisorderPredictor.PredictLowComplexityRegions(new string('A', 20)).ToList();
        var dipeptide = DisorderPredictor.PredictLowComplexityRegions(new string('A', 12) + new string('L', 12)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(polyA, Has.Count.EqualTo(1), "homopolymer → one segment");
            Assert.That(polyA[0].Complexity, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(dipeptide, Has.Count.EqualTo(1), "one merged segment");
            Assert.That(dipeptide[0].Complexity, Is.EqualTo(1.0).Within(1e-12), "A = L = 12 of 24 residues: H = 1 bit");
        });
    }

    // R5-A3 oracle: the unmodified ncbi-seg 0.0.20000620 `seg <file> 12 2.2 2.5 -l` (compiled from seg.c / genwin.c, gcc -O2) prints
    // `>name(b-e) complexity=%4.2f (12/2.20/2.50)` for each segment; 12 sequences (homopolymer, runs around a spacer, dipeptide, random
    // mosaics of 2-5 residue pools), 30 segments: start / end equal, Complexity equal to the printed value within its rounding (0.005).
    private static readonly (string Sequence, (int Start, int End, double Complexity)[] Segments)[] SegHeaderOracle =
    [
        ("QQQQQQQQQQQQQQQQQQQQQQQQQQ", new (int, int, double)[] { (0, 25, 0.00) }),
        ("QQQQQQQQQQQQQQQQQQQQACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAAAAAAAAAAAAAAAAAAAA", new (int, int, double)[] { (0, 19, 0.00), (80, 99, 0.00) }),
        ("ALALALALALALALALALALALALALALALALALALALAL", new (int, int, double)[] { (0, 39, 1.00) }),
        ("AAAAAAAALLLLLLLLACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYGGSGGSGGSGSGGGSGGSSGGSG", new (int, int, double)[] { (0, 16, 1.00), (56, 78, 0.93) }),
        ("HTHRVTWRVHVHTTHRHVHVVVRRHRMRWHTILSADRKQVDKMITEPAAADDAPPPPADEEAEEAPADEACRSGVHRTHFQPEPQHAKWLAHGPYFFCFFFCCCCCCFFFCFCFCCFCCCCVHPSYDQCEECTKIPKQYSLTGDFISVYYDKHHADKQRIC", new (int, int, double)[] { (0, 30, 2.33), (45, 69, 1.94), (95, 120, 0.98) }),
        ("GGLGLLGGGLLLGGGLGLLGGGLLGGLLGLGASWAYPPWAYDDDEKQMPWRRRVDTTALYDSAISYYSSSYYYSYYYSYSSYSYSSSYYSSYERSKHQPTSMYRMDCKYCKWNLWAFHRRKRIARHHKAHRKIRHHAAIIIIHKHRKKHKKHRKIIIAKAHEHIPDLVMKANTDCRMVQKSAHD", new (int, int, double)[] { (0, 30, 0.99), (64, 91, 1.00), (117, 163, 2.39) }),
        ("GFFMMFCGMFFVFGFFFVVMFGVGFFVFMGMFCFCPAVCTPVWESDGDVRQPKISSFMQSTMEHQYAKFACHFIMLMLMLMLMLMMLLLLLLMLMMLLLLLLLLMMLMMLLMLLLMMTMTHDSEACVYTWSFHGEHGGLEFRRRRRRFRFFFFRRRRRFFFFDPWYHTWMKKEGPFMVNQGPHGDMLSEANY", new (int, int, double)[] { (0, 34, 2.10), (74, 116, 0.97), (140, 161, 0.99) }),
        ("KKIKIIKKIIKIIIIKKKIIKIIKKKKKIKIIKIKKIKIKKKKKKKKKKKAAIWCGQPCMPCWMDIQSKICTERFIYECERHCECCNHNCHNEHEECRNHNNHHHNNNEHEEENECAKKQAYCEIVKDDGVINSSNMMMYSMYYSYYMYMSSYYSSMYSYSMYYMSMYSSYSYYMMYMSDLSMLFINMNEMRWYKRTLRMIPTIDNNANPWPHWNPVF", new (int, int, double)[] { (0, 49, 0.96), (77, 115, 2.17), (136, 178, 1.57) }),
        ("DGGRGRGRDGRDGRRDRGDGDRGDGGRRGGRRDGRGDRDDDDDDRGDDDYCQNAPDRVATNAEQQFIGPGMHPQTLKCSLELFGCWWSWMWMCMMWCWSCWSMMCSCCVDSIPCHFPTTKCIASNRIQYGQGMFKTFYVTVVVTCCTFFTCTVFVTFVTFFVCCCFTCFTCTVTFFRAPSILWERAHYFLPVLMPVDKH", new (int, int, double)[] { (0, 48, 1.58), (84, 107, 1.97), (135, 175, 2.10) }),
        ("EMEMMEEEPPPMPPMMMPPPEPEMMPPPPEQQDMQTFHFPSMQYAPYMIYTAKMRLMRLLMRRMLRLRMLRRRMRRMHWAHDFISWQMMDNKRERFIWVVVDVKGMYFEALNIGDYYVDGYYDDGYDGDYVYVYVGGYDDGDVDDVDQQEWETMTTQQAMCLYQPYMLWDIERITPCSETI", new (int, int, double)[] { (0, 29, 1.55), (53, 76, 1.53), (113, 146, 1.95) }),
        ("NIINPPPIPNPDIDPDIPNNNIDIPDPNDDDNINIIDPIDDNPIIIIELMKQFMRQDGILEHKGITLKEEYETITITTTYYITEYEEEYTEETIITIGDVNMSCTLTTVGYGEYQIRVYSIKIYKSKIYYYSIIIKKKISYISSYIKYSKKYYISYYSKIKYKKYCAIQTFDPVLSQDCYILKEVIQRDINLMYHCGPWCM", new (int, int, double)[] { (0, 46, 1.98), (68, 96, 1.96), (118, 164, 1.98) }),
        ("PRRPPRRHRPRPRHPPPPPHHRPRHPPRRHPPYATGKTPWHKENCFNFIEAMPRDPMKTCIIPISCCCISSCCIISCCICSIPSSSHFCASWALDHVNENIKDQEPSCSPMLSKIGPHSGNITDMLFKFLKFLLAKLKKFFFKKKAKKSLLAKKFASFFAALALFKFLLLLFSKLSNSAFYHKIKIITAVPAIVSVDYVMKNEAMHPGH", new (int, int, double)[] { (0, 31, 1.49), (59, 85, 1.85), (125, 175, 2.20) }),
    ];

    [Test]
    public void PredictLowComplexityRegions_ComplexityEqualsSegHeaderValue()
    {
        int segments = 0;
        foreach (var (sequence, expected) in SegHeaderOracle)
        {
            var actual = DisorderPredictor.PredictLowComplexityRegions(sequence).ToArray();
            Assert.That(actual.Select(r => (r.Start, r.End)), Is.EqualTo(expected.Select(e => (e.Start, e.End))), sequence);
            for (int i = 0; i < expected.Length; i++)
                Assert.That(actual[i].Complexity, Is.EqualTo(expected[i].Complexity).Within(0.005 + 1e-9), $"{sequence} segment {i}");
            segments += expected.Length;
        }

        Assert.That(segments, Is.EqualTo(30));
    }

    // M9 — Custom trigger window W=4: with a smaller window AAACCCDDDEEE still triggers
    // everywhere (each length-4 window has H ≤ 1.0 ≤ K1=2.2: AAAC/ACCC → 0.811 bits,
    // AACC → 1.0 bit) → one segment (0,11). Locks the triggerWindow parameter.
    [Test]
    public void PredictLowComplexityRegions_CustomTriggerWindow4_OneRegion()
    {
        string fourTypes = "AAACCCDDDEEE"; // length-4 windows: H ∈ {0.811, 1.0} ≤ K1

        var regions = DisorderPredictor.PredictLowComplexityRegions(
            fourTypes, triggerWindow: 4).ToList();

        Assert.That(regions, Has.Count.EqualTo(1),
            "every length-4 window has H ≤ 1.0 bit ≤ K1=2.2 → one segment");
        Assert.Multiple(() =>
        {
            Assert.That(regions[0].Start, Is.EqualTo(0), "starts at 0");
            Assert.That(regions[0].End, Is.EqualTo(11), "ends at 11");
        });
    }

    // M10 — Extension threshold K2. ncbi-seg `seg 12 2.2 2.5` → 11-22; `seg 12 2.2 2.2` → 1-9 and 11-22.
    [Test]
    public void PredictLowComplexityRegions_CustomExtensionThreshold_ChangesSegments()
    {
        const string sequence = "PTPPPMPMPQEDEDDDDDEDDE";

        Assert.Multiple(() =>
        {
            Assert.That(Spans(DisorderPredictor.PredictLowComplexityRegions(sequence)), Is.EqualTo(new[] { (10, 21) }));
            Assert.That(Spans(DisorderPredictor.PredictLowComplexityRegions(sequence, extensionThreshold: 2.2)),
                Is.EqualTo(new[] { (0, 8), (10, 21) }));
        });
    }

    // M11 — Probability-minimising trim on human p53 (P04637): `seg -l` reports exactly 63-89 (1-based),
    // the proline-rich region; the untrimmed contig of the former implementation was 66-99.
    [Test]
    public void PredictLowComplexityRegions_HumanP53_ProlineRichRegion_MatchesSeg()
    {
        var regions = DisorderPredictor.PredictLowComplexityRegions(P53).ToList();

        Assert.That(Spans(regions), Is.EqualTo(new[] { (62, 88) }));
    }

    // M12 — seg merges overlapping segments only: adjacent ones are reported separately (ncbi-seg: 1-14, 15-44).
    [Test]
    public void PredictLowComplexityRegions_AdjacentSegments_StaySeparate()
    {
        var regions = DisorderPredictor.PredictLowComplexityRegions("WWWWKCFCCWKFWCDTDDTDTTDTDTDTTTFFFFFFFFFFFFFF");

        Assert.That(Spans(regions), Is.EqualTo(new[] { (0, 13), (14, 43) }));
    }

    // M13 — Non-standard residues keep their position and do not enter the composition; a window of the input
    // holding '-' is not evaluated (ncbi-seg: 1-22, 1-12, 1-14).
    [TestCase("QQQQQQQQXXXXXXQQQQQQQQ", 0, 21)]
    [TestCase("XXXXXXXXXXXX", 0, 11)]
    [TestCase("QQQQQQQQQQQQQQ-QQQQQQ", 0, 13)]
    public void PredictLowComplexityRegions_NonStandardResidues_AsSeg(string sequence, int start, int end)
    {
        Assert.That(Spans(DisorderPredictor.PredictLowComplexityRegions(sequence)), Is.EqualTo(new[] { (start, end) }));
    }

    [Test]
    public void PredictLowComplexityRegions_NonPositiveWindow_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", triggerWindow: 0), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", triggerWindow: -12), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => BlastSeg.FindSegmentsNcbiSeg(new byte[4], maxTrim: -1), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    // Differential lock against the original program: 300 seeded random sequences (default and non-default
    // window / K1 / K2 / maxTrim, homopolymers, biased mosaics, short repeats, X * - and BZU).
    [Test]
    public void PredictLowComplexityRegions_EqualsNcbiSegOnOracleCorpus()
    {
        using var stream = typeof(DisorderPredictor_LowComplexity_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Disorder.ncbi_seg_oracle.tsv")!;
        using var reader = new System.IO.StreamReader(stream);

        int cases = 0;
        var mismatches = new List<string>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            int window = int.Parse(f[0], CultureInfo.InvariantCulture), maxTrim = int.Parse(f[3], CultureInfo.InvariantCulture);
            double k1 = double.Parse(f[1], CultureInfo.InvariantCulture), k2 = double.Parse(f[2], CultureInfo.InvariantCulture);
            var actual = maxTrim == 100
                ? Spans(DisorderPredictor.PredictLowComplexityRegions(f[4], window, k1, k2))
                : BlastSeg.FindSegmentsNcbiSeg(BlastCompositionAdjustment.Encode(f[4]), window, k1, k2, maxTrim).ToArray();
            cases++;
            if (string.Join(";", actual.Select(s => $"{s.Item1}-{s.Item2}")) != f[5])
                mismatches.Add(line);
        }

        Assert.That(cases, Is.EqualTo(300));
        Assert.That(mismatches, Is.Empty);
    }

    // R2-A14 — SegOptions overload: the options of `seg` (-t trim limit, -m minimum high-complexity length, -o overlapping segments)
    // against the original program on the 300 sequences of the corpus (200 merge runs with -m 1/5/20/50, 100 -o runs).
    [Test]
    public void PredictLowComplexityRegions_SegOptions_EqualsNcbiSegOnOptionsCorpus()
    {
        using var stream = typeof(DisorderPredictor_LowComplexity_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Disorder.ncbi_seg_options_oracle.tsv")!;
        using var reader = new System.IO.StreamReader(stream);

        int cases = 0, overlapRuns = 0, mergeRunsWithMinHigh = 0, overlapping = 0;
        var mismatches = new List<string>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#')) continue;
            var f = line.Split('\t');
            bool overlapMode = f[4] == "overlap";
            var options = SegOptions.NcbiSeg with
            {
                Window = int.Parse(f[0], CultureInfo.InvariantCulture),
                Locut = double.Parse(f[1], CultureInfo.InvariantCulture),
                Hicut = double.Parse(f[2], CultureInfo.InvariantCulture),
                MaxTrim = int.Parse(f[3], CultureInfo.InvariantCulture),
                MergeOverlaps = !overlapMode,
                MinHighComplexityLength = int.Parse(f[5], CultureInfo.InvariantCulture),
            };
            var actual = Spans(DisorderPredictor.PredictLowComplexityRegions(f[6], options));
            cases++;
            if (overlapMode) overlapRuns++;
            else if (options.MinHighComplexityLength > 0) mergeRunsWithMinHigh++;
            if (overlapMode && actual.Zip(actual.Skip(1), (a, b) => b.Item1 <= a.Item2).Any(x => x)) overlapping++;
            if (string.Join(";", actual.Select(s => $"{s.Item1}-{s.Item2}")) != f[7])
                mismatches.Add(line);
        }

        Assert.Multiple(() =>
        {
            Assert.That(cases, Is.EqualTo(300));
            Assert.That(overlapRuns, Is.EqualTo(100));
            Assert.That(mergeRunsWithMinHigh, Is.GreaterThan(100), "the corpus must exercise seg -m");
            Assert.That(overlapping, Is.GreaterThan(0), "the corpus must contain -o runs whose segments overlap");
            Assert.That(mismatches, Is.Empty);
        });
    }

    // R2-A14 — the default-option overload is the SegOptions overload at SegOptions.NcbiSeg (maxTrim 100, merge on).
    [TestCase(P53)]
    [TestCase("QQQQQQQQQQQQQQQQQQQQACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAAAAAAAAAAAAAAAAAAAA")]
    [TestCase("qqqqqqqqqqqqXXqqqqqqqqqqqq")]
    public void PredictLowComplexityRegions_SegOptionsNcbiSeg_EqualsWindowOverload(string sequence)
    {
        Assert.Multiple(() =>
        {
            Assert.That(DisorderPredictor.PredictLowComplexityRegions(sequence, SegOptions.NcbiSeg),
                Is.EqualTo(DisorderPredictor.PredictLowComplexityRegions(sequence)));
            Assert.That(DisorderPredictor.PredictLowComplexityRegions(sequence, SegOptions.NcbiSeg with { Window = 15, Locut = 2.0, Hicut = 2.4 }, 20),
                Is.EqualTo(DisorderPredictor.PredictLowComplexityRegions(sequence, 15, 2.0, 2.4, 20)));
        });
    }

    // R2-A14 — one algorithm, two entry points: the type-labelled overload and B14's entropy-reporting
    // ProteinMotifFinder.FindLowComplexityRegions return the same spans for the same options.
    [TestCase(SegCompatibility.None)]
    [TestCase(SegCompatibility.BlastPlus)]
    [TestCase(SegCompatibility.NcbiSeg)]
    public void PredictLowComplexityRegions_SegOptions_SameSpansAsProteinMotifFinder(SegCompatibility compatibility)
    {
        var options = new SegOptions { Compatibility = compatibility, MergeOverlaps = false };
        Assert.That(
            Spans(DisorderPredictor.PredictLowComplexityRegions(P53, options)),
            Is.EqualTo(Seqeron.Genomics.Analysis.ProteinMotifFinder.FindLowComplexityRegions(P53, options).Select(r => (r.Start, r.End)).ToArray()));
    }

    // R2-A14 — options are validated eagerly (before enumeration), as the other overload validates the window.
    [Test]
    public void PredictLowComplexityRegions_SegOptions_InvalidArguments_ThrowOnCall()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions(null!, SegOptions.NcbiSeg), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", (SegOptions)null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", SegOptions.NcbiSeg with { Window = 0 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", SegOptions.NcbiSeg with { MaxTrim = -1 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => DisorderPredictor.PredictLowComplexityRegions("QQQQ", SegOptions.NcbiSeg with { MinHighComplexityLength = -1 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion

    #region PredictLowComplexityRegions — SHOULD / Corner

    // S1 — minLength filter removes a segment shorter than the threshold.
    [Test]
    public void PredictLowComplexityRegions_MinLengthAboveSegmentLength_FiltersRegion()
    {
        string seq = new string('Q', 12); // segment length 12

        var regions = DisorderPredictor.PredictLowComplexityRegions(seq, minLength: 15).ToList();

        Assert.That(regions, Is.Empty,
            "segment length 12 < minLength 15 → filtered out");
    }

    // S2 — Sequence shorter than W: no full trigger window.
    [Test]
    public void PredictLowComplexityRegions_ShorterThanWindow_Empty()
    {
        string seq = "QQQQQQ"; // 6 < W=12

        var regions = DisorderPredictor.PredictLowComplexityRegions(seq).ToList();

        Assert.That(regions, Is.Empty,
            "sequence shorter than the trigger window has no full window → empty");
    }

    // S3 — Exactly window length: one window at index 0.
    [Test]
    public void PredictLowComplexityRegions_ExactlyWindowLengthHomopolymer_OneRegion()
    {
        string exact = new string('Q', 12);

        var regions = DisorderPredictor.PredictLowComplexityRegions(exact).ToList();

        Assert.That(regions, Has.Count.EqualTo(1), "one full window at index 0 triggers");
        Assert.Multiple(() =>
        {
            Assert.That(regions[0].Start, Is.EqualTo(0), "starts at 0");
            Assert.That(regions[0].End, Is.EqualTo(11), "ends at 11 (window length 12, 0-based)");
            Assert.That(regions[0].Complexity, Is.EqualTo(0.0).Within(1e-12), "poly-Q entropy 0");
        });
    }

    // S4 — Case-insensitivity: lowercase and uppercase give identical segments.
    [Test]
    public void PredictLowComplexityRegions_LowercaseInput_SameAsUppercase()
    {
        var lower = DisorderPredictor.PredictLowComplexityRegions(new string('q', 26)).ToList();
        var upper = DisorderPredictor.PredictLowComplexityRegions(new string('Q', 26)).ToList();

        Assert.That(lower, Has.Count.EqualTo(upper.Count), "same region count regardless of case");
        Assert.Multiple(() =>
        {
            Assert.That(lower[0].Start, Is.EqualTo(upper[0].Start), "same start");
            Assert.That(lower[0].End, Is.EqualTo(upper[0].End), "same end");
            Assert.That(lower[0].Complexity, Is.EqualTo(upper[0].Complexity), "same complexity (upper-cased)");
        });
    }

    // C1 — Empty string.
    [Test]
    public void PredictLowComplexityRegions_EmptyString_Empty()
    {
        var regions = DisorderPredictor.PredictLowComplexityRegions("").ToList();
        Assert.That(regions, Is.Empty, "empty input (length 0 < W) → empty");
    }

    // Null input → ArgumentNullException on enumeration.
    [Test]
    public void PredictLowComplexityRegions_Null_Throws()
    {
        Assert.That(() => DisorderPredictor.PredictLowComplexityRegions(null!).ToList(),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(),
            "null sequence must raise ArgumentNullException");
    }

    #endregion

    #region Invariants

    // C2 / INV-01 — boundaries are valid for any input.
    [TestCase("QQQQQQQQQQQQQQQQQQQQQQQQQQ")]
    [TestCase("AAACCCDDDEEEAAACCCDDDEEE")]
    [TestCase("QQQQQQQQQQQQACDEFGHIKLMNQQQQQQQQQQQQQ")]
    public void PredictLowComplexityRegions_AnyInput_ValidBoundaries(string sequence)
    {
        var regions = DisorderPredictor.PredictLowComplexityRegions(sequence).ToList();

        foreach (var r in regions)
        {
            Assert.Multiple(() =>
            {
                Assert.That(r.Start, Is.GreaterThanOrEqualTo(0), "INV-01: Start ≥ 0");
                Assert.That(r.End, Is.LessThan(sequence.Length), "INV-01: End < sequence length");
                Assert.That(r.Start, Is.LessThanOrEqualTo(r.End), "INV-01: Start ≤ End");
                Assert.That(r.Complexity, Is.GreaterThanOrEqualTo(0.0).And.LessThanOrEqualTo(Math.Log2(20) + 1e-12), "Complexity is an entropy in [0, log2 20]");
            });
        }
    }

    // C3 / INV-02 — segments are ordered and non-overlapping.
    [TestCase("QQQQQQQQQQQQQQQQQQQQQQQQQQ")]
    [TestCase("AAAAALLLLLAAAAALLLLLAAAAALLLLLL")]
    public void PredictLowComplexityRegions_AnyInput_NoOverlap(string sequence)
    {
        var regions = DisorderPredictor.PredictLowComplexityRegions(sequence)
            .OrderBy(r => r.Start).ToList();

        for (int i = 1; i < regions.Count; i++)
        {
            Assert.That(regions[i].Start, Is.GreaterThan(regions[i - 1].End),
                $"INV-02: region {i} must not overlap region {i - 1}");
        }
    }

    #endregion
}
