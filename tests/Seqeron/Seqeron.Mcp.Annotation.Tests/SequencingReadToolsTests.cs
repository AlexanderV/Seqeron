using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>B15 audit A16/A18/A26: MCP bindings of the paired-end / M-bias calling, over-conversion and callpeak APIs.</summary>
[TestFixture]
public class SequencingReadToolsTests
{
    private const string Reference = "ACGTACGTAC";

    [Test]
    public void MethylationFromBisulfite_ReadPair_CountsOverlapOnce()
    {
        // Mates cover the same CpGs; Bismark --no_overlap (default) takes read 1 only for the shared positions.
        var pair = new BisulfiteReadPairDto(new BisulfiteReadDto(Reference, 0), new BisulfiteReadDto(Reference, 0));
        var pairs = new[] { pair };

        var deduplicated = AnnotationTools.MethylationFromBisulfite(Reference, readPairs: pairs).Sites;
        var doubled = AnnotationTools.MethylationFromBisulfite(Reference, readPairs: pairs, includeOverlap: true).Sites;

        Assert.That(deduplicated.Select(s => (s.Position, s.Coverage)), Is.EqualTo(new[] { (1, 1), (5, 1) }));
        Assert.That(doubled.Select(s => (s.Position, s.Coverage)), Is.EqualTo(new[] { (1, 2), (5, 2) }));
    }

    [Test]
    public void MethylationFromBisulfite_TrimmingAndQuality_Delegate()
    {
        var read = new BisulfiteReadDto(Reference, 0, Qualities: "I#IIIIIIII");
        Assert.That(AnnotationTools.MethylationFromBisulfite(Reference, new[] { read }, ignoreFivePrime: 2).Sites.Select(s => s.Position),
            Is.EqualTo(new[] { 5 }));
        Assert.That(AnnotationTools.MethylationFromBisulfite(Reference, new[] { read }, minBaseQuality: 20).Sites.Select(s => s.Position),
            Is.EqualTo(new[] { 5 }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(
            Reference, new[] { read }, readPairs: new[] { new BisulfiteReadPairDto(read, read) }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(Reference));
    }

    [Test]
    public void BisulfiteMBias_ReportsTrimmedReadPositions()
    {
        var table = AnnotationTools.BisulfiteMBias(Reference, new[] { new BisulfiteReadDto("ACGTATGTAC", 0) }).Positions;
        Assert.That(table.Where(r => r.Methylated + r.Unmethylated > 0).Select(r => (r.ReadNumber, r.Context, r.Position, r.Methylated, r.Unmethylated)),
            Is.EquivalentTo(new[] { (1, "CpG", 2, 1, 0), (1, "CpG", 6, 0, 1) }));
    }

    [Test]
    public void SimulateBisulfiteConversion_FullOverConversion_ConvertsProtectedCytosine()
    {
        var result = AnnotationTools.SimulateBisulfiteConversion("ACGCGT", new List<int> { 1 }, methylatedConversionRate: 1.0);
        Assert.That(result.Converted, Is.EqualTo("ATGTGT"));
    }

    [Test]
    public void CallPeaks_LonePile_GivesMacsPeakAndTrack()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadIntervalDto("chr1", 1000, 1036)).ToList();
        var result = AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100,
            noLambda: true, keepAllDuplicates: true, includeTrack: true);

        var peak = result.Peaks.Single();
        Assert.That((peak.Start, peak.End, peak.Summit, peak.Pileup), Is.EqualTo((1000, 1100, 1050, 3.0)));
        // -log10 scipy.stats.poisson.sf(3, 0.1) = 5.414897
        Assert.That(peak.PValueScore, Is.EqualTo(5.414897).Within(1e-4));
        Assert.That(result.TreatmentTotal, Is.EqualTo(3));
        Assert.That(result.Track, Is.Not.Empty);
        Assert.That(AnnotationTools.CallPeaks(reads, noModel: true).Track, Is.Null);
        Assert.Throws<InvalidOperationException>(() => AnnotationTools.CallPeaks(reads));
    }

    [Test]
    public void CallPeaks_BroadAndCutoffAnalysis_Delegate()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadIntervalDto("chr1", 1000, 1036)).ToList();
        var result = AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100,
            noLambda: true, keepAllDuplicates: true, broad: true, broadCutoff: 0.5, cutoffAnalysis: true);

        var broad = result.BroadPeaks!.Single();
        Assert.That((broad.Start, broad.End, broad.ThickStart, broad.ThickEnd), Is.EqualTo((1000, 1100, 1000, 1100)));
        Assert.That(broad.BlockSizes, Is.EqualTo(new[] { 100 }));
        // MACS3 lists, descending, only the cutoffs 0.3, 0.6, ... below the peak's p-score 5.41 that still give a peak
        Assert.That(result.CutoffAnalysis![0].PValueScore, Is.EqualTo(5.4).Within(1e-9));
        Assert.That(result.CutoffAnalysis.Select(r => r.PValueScore), Is.Ordered.Descending);
        Assert.That(result.CutoffAnalysis.All(r => r.PeakCount == 1 && r.TotalLength == 100), Is.True);
        Assert.That(result.UsedTreatmentTotal, Is.EqualTo(3));
        Assert.That(AnnotationTools.CallPeaks(reads, noModel: true, noLambda: true, effectiveGenomeSize: 3000, keepAllDuplicates: true).BroadPeaks, Is.Null);
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, noLambda: true, broad: true, callSummits: true));
    }

    // R5-A5: outputFiles returns the macs3 file texts of EpigeneticsAnalyzer.PeakCallingResult.OutputFiles (byte-equality with macs3 3.1.0 is locked in
    // EpigeneticsAnalyzer_PeakCallingFiles_Tests); the tool only chooses the name, the recorded command line / files and the kernel.
    [Test]
    public void CallPeaks_OutputFiles_DelegateToTheFormatters()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadIntervalDto("chr1", 1000, 1036)).ToList();
        var result = AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100, noLambda: true, keepAllDuplicates: true,
            includeTrack: true, outputFiles: true, name: "run", commandLine: "callpeak -t a.bed -n run", treatmentFileNames: ["a.bed"]);

        var library = EpigeneticsAnalyzer.CallPeaks(reads.Select(r => new EpigeneticsAnalyzer.ReadInterval(r.Chromosome, r.Start, r.End, r.ReverseStrand)), null,
            new EpigeneticsAnalyzer.PeakCallingOptions { EffectiveGenomeSize = 3000, NoModel = true, ExtensionSize = 100, NoLambda = true, KeepDuplicates = null, IncludeTrack = true });
        var expected = library.OutputFiles("run", new EpigeneticsAnalyzer.PeakCallingRunInfo("callpeak -t a.bed -n run", ["a.bed"])).ToDictionary(f => f.FileName, f => f.Text);

        Assert.That(result.Files, Is.EqualTo(expected));
        Assert.That(result.Files!.Keys, Is.EquivalentTo(new[] { "run_peaks.xls", "run_peaks.narrowPeak", "run_summits.bed", "run_treat_pileup.bdg", "run_control_lambda.bdg" }));
        Assert.That(result.Files["run_peaks.narrowPeak"], Does.StartWith("chr1\t1000\t1100\trun_peak_1\t"));
        Assert.That(result.Files["run_peaks.xls"], Does.Contain("# ChIP-seq file = ['a.bed']\n# control file = None\n"));
        Assert.That(AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100, noLambda: true, keepAllDuplicates: true).Files, Is.Null);
        Assert.That(AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100, noLambda: true, keepAllDuplicates: true,
            outputFiles: true).Files!.Keys, Does.Contain("NA_peaks.xls"), "the macs3 default name is NA");
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallPeaks(reads, noModel: true, modelDotKernel: "sse2"));
    }

    // macs3 callpeak --ratio / --SPMR: 3 treatment reads vs 1 control read, so the treatment is scaled to the control (pile 3 x 1/ratio).
    [Test]
    public void CallPeaks_RatioAndSpmr_Delegate()
    {
        var treatment = Enumerable.Range(0, 3).Select(_ => new ReadIntervalDto("chr1", 1000, 1036)).ToList();
        var control = new[] { new ReadIntervalDto("chr1", 1000, 1036) };
        double MaxTreatment(double? ratio = null, bool spmr = false) =>
            AnnotationTools.CallPeaks(treatment, control, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100, pValueCutoff: 0.5,
                keepAllDuplicates: true, includeTrack: true, ratio: ratio, spmr: spmr).Track!.Max(s => s.Treatment);

        Assert.That(MaxTreatment(), Is.EqualTo(1.0).Within(1e-6));              // library-size ratio 3
        Assert.That(MaxTreatment(ratio: 1.5), Is.EqualTo(2.0).Within(1e-6));    // 3 / 1.5
        Assert.That(MaxTreatment(spmr: true), Is.EqualTo(1.0 / 1e-6).Within(1.0)); // control depth 1e-6 million reads
        Assert.Throws<ArgumentOutOfRangeException>(() => MaxTreatment(ratio: 0));
    }

    [Test]
    public void ParseAlignmentReads_Bed_Bedpe_Sam()
    {
        var bed = AnnotationTools.ParseAlignmentReads("chr1\t100\t136\tr1\t0\t+\nchr1\t300\t340\tr2\t0\t-\n", "BED");
        Assert.That(bed.Reads, Is.EqualTo(new[] { new ReadIntervalDto("chr1", 100, 136), new ReadIntervalDto("chr1", 300, 340, true) }));
        Assert.That((bed.TagSize, bed.PairedEnd), Is.EqualTo((38, false)));

        var bedpe = AnnotationTools.ParseAlignmentReads("chr1\t100\t300\nchr1\t200\t450\n", "BEDPE");
        Assert.That((bedpe.PairedEnd, bedpe.Count, bedpe.TagSize), Is.EqualTo((true, 2, 225)));

        var sam = AnnotationTools.ParseAlignmentReads("@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\n", "SAM");
        Assert.That(sam.Reads.Single(), Is.EqualTo(new ReadIntervalDto("chr1", 100, 104)));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ParseAlignmentReads("x", "BAM"));
    }

    [Test]
    public void ParseAlignmentReads_ElandBowtieAndBampeFormats_DelegateToTheParsers()
    {
        const string seq = "ACGTACGTAC"; // 10
        var eland = AnnotationTools.ParseAlignmentReads($"# h\na\t{seq}\tU0\t1\t0\t0\tchr1.fa\t100\tF\nb\t{seq}\tU1\t0\t1\t0\tchr1.fa\t200\tR\nc\t{seq}\tNM\n", "eland");
        Assert.That(eland.Reads, Is.EqualTo(new[] { new ReadIntervalDto("chr1", 99, 109), new ReadIntervalDto("chr1", 199, 209, true) }));
        Assert.That((eland.TagSize, eland.PairedEnd), Is.EqualTo((10, false)));

        var multi = AnnotationTools.ParseAlignmentReads($"a\t{seq}\t1:0:0\tchr2.fa:50F0\nb\t{seq}\t2:0:0\tchr2.fa:5F0,chr2.fa:9R1\n", "ELANDMULTI");
        Assert.That(multi.Reads.Single(), Is.EqualTo(new ReadIntervalDto("chr2", 49, 59)));

        string head = "M\t1\t1\t1\t1\t1\t0\t1\t" + seq + "\tIIIIIIIIII\t";
        var export = AnnotationTools.ParseAlignmentReads(head + "chr3\tctg\t300\tR\n", "ELANDEXPORT");
        Assert.That(export.Reads.Single(), Is.EqualTo(new ReadIntervalDto("chr3", 299, 309, true)));

        var bowtie = AnnotationTools.ParseAlignmentReads($"r\t-\tchr4\t40\t{seq}\tIIIIIIIIII\t0\t\n", "BOWTIE");
        Assert.That(bowtie.Reads.Single(), Is.EqualTo(new ReadIntervalDto("chr4", 40, 50, true)));

        var bampe = AnnotationTools.ParseAlignmentReads(
            $"r\t99\tchr1\t101\t60\t10M\t=\t251\t160\t{seq}\t*\nr\t147\tchr1\t251\t60\t10M\t=\t101\t-160\t{seq}\t*\n", "BAMPE");
        Assert.That(bampe.Reads.Single(), Is.EqualTo(new ReadIntervalDto("chr1", 100, 260)));
        Assert.That((bampe.PairedEnd, bampe.TagSize, bampe.Count), Is.EqualTo((true, 160, 1)));
    }

    [Test]
    public void CompareBedGraphs_Fe_Subtract_AndErrors()
    {
        const string t = "chr1\t0\t10\t4\nchr1\t10\t30\t1\n", c = "chr1\t0\t20\t1\nchr1\t20\t30\t3\n";
        var fe = AnnotationTools.CompareBedGraphs(t, c, "FE", 1.0);
        Assert.That(fe.Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (0, 10, 2.5), (10, 20, 1.0), (20, 30, 0.5) }));
        Assert.That(AnnotationTools.CompareBedGraphs(t, c, "subtract").Select(r => r.Value), Is.EqualTo(new[] { 3.0, 0.0, -2.0 }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CompareBedGraphs(t, c, "bogus"));
    }

    [Test]
    public void RefinePeakSummits_DelegatesToLibrary()
    {
        var reads = new[] { 480, 490, 490, 500, 505 }.Select(x => new ReadIntervalDto("chr1", x, x + 36))
            .Concat(new[] { 560, 570, 575, 580, 590 }.Select(x => new ReadIntervalDto("chr1", x, x + 36, true))).ToList();
        var summits = AnnotationTools.RefinePeakSummits(reads, "chr1\t450\t650\tpeak1\n", 50, 1.0);
        var expected = EpigeneticsAnalyzer.RefinePeakSummits(
            reads.Select(r => new EpigeneticsAnalyzer.ReadInterval(r.Chromosome, r.Start, r.End, r.ReverseStrand)),
            [new EpigeneticsAnalyzer.PeakRegion("chr1", 450, 650, "peak1")], 50, 1.0).Single();
        Assert.That(summits.Single(), Is.EqualTo(new RefinedSummitDto("chr1", expected.Position, "peak1_R", expected.Score)));
    }

    // A small ATAC-like BEDPE set: nucleosome-free fragments at 8 centres flanked by mono-nucleosomal ones, plus background.
    private static string SimulatedBedpe()
    {
        var rng = new Random(20261226);
        var lines = new List<string>();
        void Add(double centre, double length, double spread)
        {
            int len = Math.Max(20, (int)length);
            int mid = (int)(centre + ((rng.NextDouble() + rng.NextDouble() + rng.NextDouble() - 1.5) * spread));
            int start = Math.Max(0, mid - (len / 2));
            lines.Add($"chr1\t{start}\t{start + len}");
        }

        for (int k = 0; k < 8; k++)
        {
            double c = 6000 + (k * 7000);
            for (int i = 0; i < 70; i++) Add(c, 50 + (rng.NextDouble() * 30), 160);
            for (int i = 0; i < 30; i++) Add(c, 190 + (rng.NextDouble() * 40), 260);
            for (int i = 0; i < 25; i++) { Add(c - 350, 190 + (rng.NextDouble() * 40), 80); Add(c + 350, 190 + (rng.NextDouble() * 40), 80); }
            for (int i = 0; i < 8; i++) Add(c, 390 + (rng.NextDouble() * 40), 500);
            for (int i = 0; i < 3; i++) Add(c, 590 + (rng.NextDouble() * 40), 500);
        }

        for (int i = 0; i < 400; i++) Add(rng.Next(1000, 61000), new[] { 50, 190, 390, 600 }[rng.Next(4)] + (rng.NextDouble() * 20), 0);
        return string.Join('\n', lines.OrderBy(_ => rng.Next()));
    }

    [Test]
    public void CallHmmRatac_DelegatesToLibrary_AndReturnsOracleShapedOutputs()
    {
        string bedpe = SimulatedBedpe();
        var r = AnnotationTools.CallHmmRatac(bedpe, "BEDPE", lowerCutoff: 3, upperCutoff: 30, includeLikelihoods: true);
        var expected = EpigeneticsAnalyzer.CallHmmRatac(EpigeneticsAnalyzer.ParseBedpeFragments(bedpe),
            new EpigeneticsAnalyzer.HmmRatacOptions { LowerCutoff = 3, UpperCutoff = 30 });
        Assert.Multiple(() =>
        {
            Assert.That(r.AccessibleRegions, Is.Not.Empty);
            Assert.That(r.AccessibleRegions!.Select(a => (a.Chromosome, a.Start, a.End, a.Summit)),
                Is.EqualTo(expected.AccessibleRegions.Select(a => (a.Chromosome, a.Start, a.End, a.Summit))));
            Assert.That(r.NarrowPeak, Is.EqualTo(expected.ToNarrowPeak()));
            Assert.That(r.ModelJson, Is.EqualTo(expected.Model.ToJson()));
            Assert.That(r.FragmentMeans, Is.EqualTo(expected.FragmentMeans));
            Assert.That(r.FragmentCount, Is.EqualTo(expected.FragmentCount));
            Assert.That(r.CutoffAnalysis, Is.EqualTo(expected.CutoffAnalysis).And.StartWith("score\tnpeaks\tlpeaks\tavelpeak"));
            Assert.That(r.States!.Select(s => s.State).Distinct().Order(), Is.EqualTo(new[] { "nuc", "open" }));
            Assert.That(r.Likelihoods!.Open, Is.Not.Empty);
            Assert.That(r.TrainingRegions, Is.Not.Empty);
            Assert.That(r.ModelConverged, Is.Not.Null);
        });

        // a given model skips training; background runs are optional
        var again = AnnotationTools.CallHmmRatac(bedpe, "BEDPE", modelJson: r.ModelJson, lowerCutoff: 3, upperCutoff: 30, includeBackgroundStates: true);
        Assert.Multiple(() =>
        {
            Assert.That(again.NarrowPeak, Is.EqualTo(r.NarrowPeak));
            Assert.That(again.ModelConverged, Is.Null);
            Assert.That(again.TrainingRegions, Is.Empty);
            Assert.That(again.States!.Any(s => s.State == "bg"), Is.True);
        });
    }

    [Test]
    public void CallHmmRatac_CutoffAnalysisOnly_FragAndErrors()
    {
        string bedpe = SimulatedBedpe();
        var only = AnnotationTools.CallHmmRatac(bedpe, cutoffAnalysisOnly: true, cutoffAnalysisSteps: 20);
        Assert.That(only.CutoffAnalysis, Is.EqualTo(EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(EpigeneticsAnalyzer.ParseBedpeFragments(bedpe),
            new EpigeneticsAnalyzer.HmmRatacOptions { CutoffAnalysisSteps = 20 })));
        Assert.That(only.States, Is.Null);

        // FRAG input: every BEDPE fragment is one line with a count of 2
        string frag = string.Join('\n', bedpe.Split('\n').Select((l, i) => $"{l}\tBC{i % 3}\t2"));
        var counted = AnnotationTools.CallHmmRatac(frag, "frag", cutoffAnalysisOnly: true);
        Assert.That(counted.CutoffAnalysis, Is.EqualTo(EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(EpigeneticsAnalyzer.ParseFragFragments(frag), new EpigeneticsAnalyzer.HmmRatacOptions())));

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.CallHmmRatac(null!));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(bedpe, "BAM"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(bedpe, hmmType: "lstm"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(bedpe, prescanCutoff: 1));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(frag, "FRAG", removeDuplicates: true));
        });
    }

    // ---- R6-A1: binary BAM input of parse_alignment_reads (decoded by IO/BamReader; the rules of macs3 callpeak -f BAM / BAMPE)

    private static string BamBase64(string sam) => Convert.ToBase64String(Seqeron.Genomics.IO.BamWriter.FromSamText(sam));

    [Test]
    public void ParseAlignmentReads_Bam_ReadsTheBinaryFileWithTheMacs3BamRules()
    {
        // 10 records of 20 bases come first (an unmapped one counts for the tag size), then a reverse read 5S10M2D6M (reference span 18) at POS 101,
        // a forward read, a secondary alignment (dropped) and a reference name ending in .fa (kept as it is in BAM).
        string seq = new('A', 20), qual = new('I', 20);
        string sam = "@SQ\tSN:chr1.fa\tLN:1000\nu\t4\t*\t0\t0\t*\t*\t0\t0\t" + seq + "\t" + qual + "\n"
            + string.Concat(Enumerable.Range(0, 8).Select(i => $"p{i}\t0\tchr1.fa\t{10 + i}\t60\t20M\t*\t0\t0\t{seq}\t{qual}\n"))
            + $"rev\t16\tchr1.fa\t101\t60\t5S10M2D6M\t*\t0\t0\t{new string('C', 21)}\t{new string('I', 21)}\n"
            + $"sec\t256\tchr1.fa\t50\t60\t20M\t*\t0\t0\t{seq}\t{qual}\n";
        var result = AnnotationTools.ParseAlignmentReads("", "BAM", BamBase64(sam));
        Assert.Multiple(() =>
        {
            Assert.That(result.TagSize, Is.EqualTo(20));   // mean l_seq of the first 10 records: nine of 20 and the unmapped 20
            Assert.That(result.PairedEnd, Is.False);
            Assert.That(result.Count, Is.EqualTo(9));
            Assert.That(result.Reads[0], Is.EqualTo(new ReadIntervalDto("chr1.fa", 9, 29)));
            // 5' end = 0-based POS 100 + 10 + 2 + 6 = 118; interval [118 - 21, 118)
            Assert.That(result.Reads[^1], Is.EqualTo(new ReadIntervalDto("chr1.fa", 97, 118, true)));
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.ParseAlignmentReads("", "BAM"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ParseAlignmentReads("", "BED", BamBase64(sam)));
    }

    [Test]
    public void CallHmmRatac_Bampe_BinaryFileGivesTheSameFragmentsAsBedpe()
    {
        // every BEDPE fragment as the first mate of a proper pair (flag 99, POS = left + 1, TLEN = length): the MACS3 BAMPE rule gives back [left, right)
        string bedpe = SimulatedBedpe();
        var sam = new System.Text.StringBuilder("@SQ\tSN:chr1\tLN:100000\n");
        int i = 0;
        foreach (var f in bedpe.Split('\n').Select(l => l.Split('\t')))
            sam.Append($"f{i++}\t99\tchr1\t{int.Parse(f[1]) + 1}\t60\t4M\t=\t{int.Parse(f[1]) + 1}\t{int.Parse(f[2]) - int.Parse(f[1])}\tACGT\tIIII\n");
        string bam = BamBase64(sam.ToString());
        var binary = AnnotationTools.CallHmmRatac(format: "BAMPE", bamBase64: bam, cutoffAnalysisOnly: true, cutoffAnalysisSteps: 20);
        var text = AnnotationTools.CallHmmRatac(bedpe, cutoffAnalysisOnly: true, cutoffAnalysisSteps: 20);
        Assert.That(binary.CutoffAnalysis, Is.EqualTo(text.CutoffAnalysis));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(format: "BAMPE"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallHmmRatac(bedpe, "BEDPE", bamBase64: bam));
    }

    [Test]
    public void ParseAlignmentReads_Bampe_BinaryAndSamTextGiveTheSameFragments()
    {
        const string sam = "@SQ\tSN:chr1\tLN:1000\n"
            + "q1\t99\tchr1\t101\t60\t4M\t=\t301\t204\tACGT\tIIII\nq1\t147\tchr1\t301\t60\t4M\t=\t101\t-204\tACGT\tIIII\n"
            + "q2\t83\tchr1\t501\t60\t4M\t=\t401\t-104\tACGT\tIIII\nq2\t163\tchr1\t401\t60\t4M\t=\t501\t104\tACGT\tIIII\n";
        var binary = AnnotationTools.ParseAlignmentReads("", "BAMPE", BamBase64(sam));
        var text = AnnotationTools.ParseAlignmentReads(sam, "BAMPE");
        Assert.That(binary.Reads, Is.EqualTo(text.Reads));
        Assert.That(binary.Reads, Is.EqualTo(new[] { new ReadIntervalDto("chr1", 100, 304), new ReadIntervalDto("chr1", 400, 504) }));
        Assert.That((binary.PairedEnd, binary.TagSize), Is.EqualTo((true, 154)));
    }
}
