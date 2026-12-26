using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.IO;
using GeneModels = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionGeneAnnotation;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;
using Junction = Seqeron.Genomics.Oncology.OncologyAnalyzer.StarChimericJunction;
using Options = Seqeron.Genomics.Oncology.OncologyAnalyzer.StarFusionPredictOptions;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-FUSION-001 (B23 A2-6): STAR-Fusion from the lines of <c>Chimeric.out.junction</c> to the candidates of <c>DetectFusions</c>. The expected values of <c>starfusion_predict_oracle.txt.gz</c> are the output of the unmodified scripts
/// (TestData/Oncology/gen_starfusion_predict.py): map_chimeric_reads_to_genes, handle_multimapping_reads, predict, append_breakpoint_junction_info.pl and the filters up to the final table.
/// </summary>
[TestFixture]
[Category("ONCO-FUSION-001")]
public class OncologyAnalyzer_StarFusionPredict_Tests
{
    private static readonly Lazy<List<StarFusionPredictOracle>> Cases = new(() => Load("predict")), ChainCases = new(() => Load("chain"));

    private static List<StarFusionPredictOracle> Load(string name)
    {
        using Stream raw = typeof(OncologyAnalyzer_StarFusionPredict_Tests).Assembly.GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Oncology.starfusion_{name}_oracle.txt.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        return StarFusionPredictOracle.Load(ReadLines(reader));
    }

    private static readonly Lazy<ILookup<string, (string Case, IReadOnlyList<string> Expected, IReadOnlyList<string> Actual)>> Comparisons = new(() =>
        Cases.Value.SelectMany(c => c.Compare().Select(x => (c.Name, Item: x))).ToLookup(x => x.Item.Kind, x => (x.Name, x.Item.Expected, x.Item.Actual)));

    private static IEnumerable<string> ReadLines(TextReader reader)
    {
        while (reader.ReadLine() is { } line)
        {
            yield return line;
        }
    }

    // A small annotation: every exon is one line "gene contig strand start end".
    private static GeneModels Genes(params string[] exons) => OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', exons.Select(e => e.Split(' ')).Select(e =>
        $"{e[1]}\ttest\texon\t{e[3]}\t{e[4]}\t.\t{e[2]}\t.\tgene_id \"ID_{e[0]}\"; transcript_id \"T_{e[0]}\"; gene_name \"{e[0].Split('/')[0]}\";")), GffParser.GffFormat.GTF));

    // The file format in one line; columns 8, 9 and 15 to 20 are not read.
    private static string Line(int columns, string read = "r1", string group = "GRPundef") => string.Join('\t', new[]
    {
        "chr1", "201", "+", "chr2", "299", "+", "1", "0", "0", read, "161", "40M30S", "300", "40S30M", "1", "150", "100", "140", "140", "0", group, "ACGT", "TTTT"
    }.Take(columns));

    private static readonly GeneModels TwoGenes = Genes("A chr1 + 101 200", "B chr2 + 300 400");

    private static Junction Parse(string line) => OncologyAnalyzer.ReadStarChimericJunctions([line]).Junctions.Single();

    #region The original scripts

    [TestCase("spans", TestName = "Oracle_GeneSpans")]
    [TestCase("fragments, skipped lines", TestName = "Oracle_FragmentTotalAndSkippedLines")]
    [TestCase("hits", TestName = "Oracle_GenesOfTheSegments")]
    [TestCase("removed reads", TestName = "Oracle_ReadsRemovedByHandleMultimappingReads")]
    [TestCase("candidates", TestName = "Oracle_PreliminaryCandidatesWithBreakpointBases")]
    [TestCase("final table", TestName = "Oracle_FinalTableAfterDetectFusions")]
    [TestCase("scores", TestName = "Oracle_ScoresOfTheFinalFusions")]
    public void Compare_WithTheOriginalScripts_HasNoDifference(string kind)
    {
        Assert.That(Comparisons.Value[kind].Count(), Is.EqualTo(Cases.Value.Count));
        Assert.Multiple(() =>
        {
            foreach ((string name, IReadOnlyList<string> expected, IReadOnlyList<string> actual) in Comparisons.Value[kind])
            {
                Assert.That(actual, Is.EqualTo(expected), $"case {name}");
            }
        });
    }

    // WP29: the same chain with FusionAnnotator in it. AnnotateFusion gives the tags to the annotation filter, and the table of similar genes comes from the same library.
    [Test]
    public void Oracle_ChainWithFusionAnnotator()
    {
        int removed = 0;
        Assert.Multiple(() =>
        {
            Assert.That(ChainCases.Value, Has.Count.EqualTo(20));
            foreach (StarFusionPredictOracle c in ChainCases.Value)
            {
                Assert.That(c.HasAnnotationLibrary, Is.True);
                foreach ((string kind, IReadOnlyList<string> expected, IReadOnlyList<string> actual) in c.Compare())
                {
                    Assert.That(actual, Is.EqualTo(expected), $"case {c.Name}, {kind}");
                }

                GeneModels annotation = c.BuildAnnotation();
                IReadOnlyList<Candidate> candidates = OncologyAnalyzer.PredictStarFusionCandidates(OncologyAnalyzer.ReadStarChimericJunctions(c.JunctionLines).Junctions, annotation, c.Options).Candidates;
                removed += c.Detect(candidates, annotation, c.Fragments, applyAnnotationFilter: false).Count - (c.Table.Count - 1);
            }
        });
        Assert.That(removed, Is.GreaterThan(4), "fusions that only the annotation filter removes");
    }

    // What the stored cases must contain for the tests above to mean something.
    [Test]
    public void Oracle_CoversTheBranchesOfTheScripts()
    {
        List<StarFusionPredictOracle> cases = Cases.Value;
        string[] reasons = [.. cases.SelectMany(c => c.Failed)], candidates = [.. cases.SelectMany(c => c.Preliminary)], final = [.. cases.SelectMany(c => c.Table.Skip(1))];
        int Rows(IEnumerable<string> rows, string text) => rows.Count(r => r.Contains(text, StringComparison.Ordinal));
        Assert.Multiple(() =>
        {
            Assert.That(cases, Has.Count.EqualTo(40));
            Assert.That(candidates, Has.Length.GreaterThan(400));
            Assert.That(final, Has.Length.GreaterThan(40));
            foreach (string reason in new[] { "only Pct (0.00%)", "only Pct (50.00%)", "selfie", "genes overlap on the genome", "seq_similar overlap", "Fails mulitmapper homology congruence" })
            {
                Assert.That(Rows(reasons, reason), Is.Positive, reason);
            }

            foreach (string type in new[] { "\tONLY_REF_SPLICE\t", "\tINCL_NON_REF_SPLICE\t", "\tNO_JUNCTION_READS_IDENTIFIED\t" })
            {
                Assert.That(Rows(candidates, type), Is.Positive, type);
                Assert.That(Rows(final, type), Is.Positive, "final table: " + type);
            }

            Assert.That(cases.Count(c => c.Contigs.ContainsKey("chr1") && c.Contigs.ContainsKey("1")), Is.GreaterThan(2), "genomes with chr1 and 1");
            Assert.That(cases.Sum(c => OncologyAnalyzer.ReadStarChimericJunctions(c.JunctionLines).SkippedLines), Is.Positive);
        });
    }

    // STAR without --outSAMattrRGline writes the header with 21 names and lines without the last column: the same evidence as GRPundef.
    [Test]
    public void PredictStarFusionCandidates_LinesWithoutReadGroupColumn_EqualGrpUndef()
    {
        int compared = 0;
        foreach (StarFusionPredictOracle c in Cases.Value)
        {
            string[][] lines = [.. c.JunctionLines.Select(l => l.Split('\t'))];
            if (lines[0].Length != 21 || lines.Any(l => l.Length == 21 && l[0] != "chr_donorA" && l[20] != "GRPundef"))
            {
                continue;
            }

            OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions(lines.Select((l, i) => string.Join('\t', i > 0 && l.Length == 21 ? l[..20] : l)));
            Assert.That(file.Junctions, Has.All.Property(nameof(Junction.ReadGroup)).Null);
            Assert.That(StarFusionPredictOracle.CandidateTexts(OncologyAnalyzer.PredictStarFusionCandidates(file.Junctions, c.BuildAnnotation(), c.Options)), Is.EqualTo(c.Preliminary), c.Name);
            compared++;
        }

        Assert.That(compared, Is.GreaterThan(5));
    }

    // The example line of the STAR manual, quoted in the scripts, with the hg19 exons BCR e14 (chr22:23632526-23632600) and ABL1 e2 (chr9:133729451-133729624). Expected: output of the first three scripts for this line and these exons.
    [Test]
    public void PredictStarFusionCandidates_ExampleOfTheStarManual_IsBcrAbl1()
    {
        Junction read = Parse("chr22\t23632601\t+\tchr9\t133729450\t+\t1\t0\t0\tSINATRA-0006:3:3:6387:56650\t23632554\t47M29S\t133729451\t47S29M40p76M");
        GeneModels annotation = Genes("BCR chr22 + 23632526 23632600", "ABL1 chr9 + 133729451 133729624");
        Candidate c = OncologyAnalyzer.PredictStarFusionCandidates([read], annotation).Candidates.Single();
        Assert.Multiple(() =>
        {
            Assert.That((c.Gene5Prime, c.Gene3Prime, c.SplitReads5Prime, c.SplitReads3Prime, c.DiscordantMates), Is.EqualTo(("BCR", "ABL1", 1, 0, 0)));
            Assert.That((c.LeftBreakpoint, c.RightBreakpoint, c.LeftGene, c.RightGene), Is.EqualTo(("chr22:23632600:+", "chr9:133729451:+", "BCR^ID_BCR", "ABL1^ID_ABL1")));
            Assert.That((c.NonReferenceSplice, c.LargeAnchorSupport, c.NoJunctionReadsIdentified), Is.EqualTo((false, true, false)));
            Assert.That(c.JunctionReadIds, Is.EqualTo(new[] { "SINATRA-0006:3:3:6387:56650" }));
            Assert.That(c.SpanningFragmentIds, Is.Empty);
            Assert.That((c.LeftBreakDinuc, c.RightBreakDinuc, c.LeftBreakEntropy, c.RightBreakEntropy), Is.EqualTo(((string?)null, (string?)null, (double?)null, (double?)null)), "no reference sequence");
        });
    }

    #endregion

    #region ReadStarChimericJunctions

    [TestCase(14, null)]
    [TestCase(15, "1")]
    [TestCase(20, null)]
    [TestCase(21, "sampleA")]
    public void ReadStarChimericJunctions_KnownNumberOfColumns_IsRead(int columns, string? group)
    {
        OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions([Line(columns, group: "sampleA")]);
        Assert.That(file.Junctions, Is.EqualTo(new[] { new Junction("chr1", 201, '+', "chr2", 299, '+', 1, "r1", 161, "40M30S", 300, "40S30M", group) }));
        Assert.That((file.SkippedLines, file.TotalFragments), Is.EqualTo((0, (long?)null)));
    }

    [Test]
    public void ReadStarChimericJunctions_OtherNumberOfColumns_IsSkippedAndCounted()
    {
        int[] columns = [1, 13, 16, 17, 19, 22, 23];
        OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions(columns.Select(c => Line(c)).Append(Line(21)));
        Assert.That((file.Junctions.Count, file.SkippedLines), Is.EqualTo((1, columns.Length)));
    }

    // get_num_total_rnaseq_frags reads the last line only.
    [TestCase("# Nreads 123456\tNreadsUnique 100000\tNreadsMulti 23456", 123456L)]
    [TestCase("# Nreads 123456\tNreadsUnique 100000\tNreadsMulti 23456\r", 123456L)]
    [TestCase("# Nreads 0\tNreadsUnique 0\tNreadsMulti 0", 0L)]
    [TestCase("# Nreads 123456 NreadsUnique 100000 NreadsMulti 23456", null)]
    [TestCase("# Nreads x\tNreadsUnique 100000\tNreadsMulti 23456", null)]
    [TestCase("# 2.7.11b   STAR --runThreadN 8", null)]
    public void ReadStarChimericJunctions_LastLine_GivesTheFragmentTotal(string last, long? expected)
    {
        const string Earlier = "# Nreads 7\tNreadsUnique 7\tNreadsMulti 0";
        Assert.That(OncologyAnalyzer.ReadStarChimericJunctions([Line(21), Earlier, last]).TotalFragments, Is.EqualTo(expected));
        Assert.That(OncologyAnalyzer.ReadStarChimericJunctions([last, Line(21)]).TotalFragments, Is.Null, "not the last line");
    }

    [Test]
    public void ReadStarChimericJunctions_WindowsLineEndsAndEmptyLines_AreAccepted()
    {
        OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions([Line(21) + "\r", "", "\r", Line(20) + "\r"]);
        Assert.That(file.Junctions.Select(j => j.ReadGroup), Is.EqualTo(new[] { "GRPundef", null }));
        Assert.That(file.SkippedLines, Is.Zero);
        Assert.That(OncologyAnalyzer.ReadStarChimericJunctions([]).Junctions, Is.Empty);
    }

    // The original stops as well when the header does not have 21 columns.
    [Test]
    public void ReadStarChimericJunctions_HeaderWithOtherNumberOfColumns_Throws()
    {
        string header = "chr_donorA\tbrkpt_donorA" + string.Concat(Enumerable.Repeat("\tx", 19));
        Assert.That(OncologyAnalyzer.ReadStarChimericJunctions([header, Line(21)]).Junctions, Has.Count.EqualTo(1));
        var error = Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadStarChimericJunctions(["# comment", header[..^2]]));
        Assert.That(error!.Message, Does.Contain("Line 2").And.Contain("20 columns"));
    }

    [TestCase(1, "12x")]
    [TestCase(1, "")]
    [TestCase(1, "99999999999999999999")]
    [TestCase(2, ".")]
    [TestCase(4, "1.5")]
    [TestCase(5, "++")]
    [TestCase(6, "3000000000")]
    [TestCase(10, " 161")]
    [TestCase(12, "abc")]
    public void ReadStarChimericJunctions_MalformedField_NamesTheLine(int column, string value)
    {
        string[] fields = Line(21).Split('\t');
        fields[column] = value;
        var error = Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadStarChimericJunctions([Line(21), string.Join('\t', fields)]));
        Assert.That(error!.Message, Does.StartWith("Line 2: ").And.Contain($"'{value}'"));
    }

    #endregion

    #region PredictStarFusionCandidates: arguments and options

    [Test]
    public void NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ReadStarChimericJunctions(null!));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStarFusionCandidates(null!, TwoGenes));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStarFusionCandidates([], null!));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.GetFusionGeneSpans(null!));
    }

    // A3-5: NullReferenceException before
    [Test]
    public void NullElements_Throw()
    {
        OncologyAnalyzer.StarChimericJunction valid = Parse(Line(21));
        Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ReadStarChimericJunctions([Line(21), null!]))!.ParamName, Is.EqualTo("lines"));
        foreach (OncologyAnalyzer.StarChimericJunction junction in new[] { default, valid with { DonorChromosome = null! }, valid with { AcceptorChromosome = null! }, valid with { ReadName = null! }, valid with { DonorCigar = null! }, valid with { AcceptorCigar = null! } })
        {
            Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCandidates([valid, junction], TwoGenes))!.ParamName, Is.EqualTo("junctions"));
        }
    }

    [Test]
    public void PredictStarFusionCandidates_NoJunctions_IsEmpty()
    {
        OncologyAnalyzer.StarFusionPrediction prediction = OncologyAnalyzer.PredictStarFusionCandidates([], TwoGenes);
        Assert.That((prediction.Candidates.Count, prediction.RemovedReads.Count), Is.EqualTo((0, 0)));
    }

    [TestCase(0, 5)]
    [TestCase(101, 5)]
    [TestCase(50, -1)]
    public void PredictStarFusionCandidates_OptionOutOfRange_Throws(int percent, int fuzz) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21))], TwoGenes, new Options(MinPctMultimapping: percent, SpanningFuzz: fuzz)));

    // `$pct_paired_gene_mappings <= $min_pct_multimapping_to_genes`: at 100 nothing passes.
    [TestCase(1, 1)]
    [TestCase(99, 1)]
    [TestCase(100, 0)]
    public void PredictStarFusionCandidates_MinPctMultimapping_IsExclusive(int percent, int candidates)
    {
        OncologyAnalyzer.StarFusionPrediction prediction = OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21))], TwoGenes, new Options(MinPctMultimapping: percent));
        Assert.That(prediction.Candidates, Has.Count.EqualTo(candidates));
        Assert.That(prediction.RemovedReads, Is.EqualTo(candidates > 0 ? Array.Empty<(string, string)>() : [("r1", "only Pct (100.00%) of alignments had paired gene anchors")]));
    }

    [TestCase("")]
    [TestCase("40")]
    [TestCase("M")]
    [TestCase("40X")]
    [TestCase("40m")]
    [TestCase("-5M")]
    [TestCase("30S")]
    [TestCase("40M-")]
    [TestCase("99999999999M")]
    public void PredictStarFusionCandidates_MalformedCigar_Throws(string cigar)
    {
        var error = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21)) with { DonorCigar = cigar }], TwoGenes));
        Assert.That(error!.Message, Does.Contain($"'{cigar}'").And.Contain("r1"));
    }

    [Test]
    public void PredictStarFusionCandidates_ReferenceCallbackFails_Throws()
    {
        var unknown = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21))], TwoGenes, new Options((c, _, _) => c == "chr1" ? "ACGT" : null)));
        Assert.That(unknown!.Message, Does.Contain("chr2"));
        var unknownInIndex = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21))], TwoGenes, new Options((c, _, _) => c == "chr1" ? "ACGT" : throw new KeyNotFoundException())));
        Assert.That(unknownInIndex!.Message, Is.EqualTo(unknown.Message), "IndexedFasta.Fetch");
        var tooLong = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21))], TwoGenes, new Options((_, _, _) => new string('A', 18))));
        Assert.That(tooLong!.Message, Does.Contain("18 bases for chr1:186-202"));
    }

    // Contig names are compared as they are, like in the original: a genome joined from two species can have chr1 and 1.
    [Test]
    public void PredictStarFusionCandidates_OtherContigName_HasNoGene()
    {
        OncologyAnalyzer.StarFusionPrediction prediction = OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21)) with { DonorChromosome = "1" }], TwoGenes);
        Assert.That(prediction.Candidates, Is.Empty);
        Assert.That(prediction.RemovedReads, Is.EqualTo(new[] { ("r1", "only Pct (0.00%) of alignments had paired gene anchors") }));
    }

    #endregion

    #region Limits: every expected value is the output of the first three scripts for this input

    // An exon that contains another one of the same end as the highest end so far: the search for the first exon that can overlap must not start behind the longer one (it missed genes of 12 of 52 512 alignments in 749 generated cases, e.g. case 1050).
    [Test]
    public void PredictStarFusionCandidates_ShortExonInsideALongOne_BothAreFound()
    {
        GeneModels annotation = Genes("LONG chr1 + 101 200", "SHORT chr1 + 150 160", "MORE chr1 + 500 600", "B chr2 + 300 400");
        // the donor segment covers 199 to 238: only the last base pair of LONG
        IReadOnlyList<Candidate> found = OncologyAnalyzer.PredictStarFusionCandidates([Parse(Line(21)) with { DonorIntronBase = 239, DonorStart = 199 }], annotation).Candidates;
        Assert.That(found.Select(c => c.Gene5Prime), Is.EqualTo(new[] { "LONG" }));
    }

    private static OncologyAnalyzer.StarFusionPrediction Predict(GeneModels annotation, Options options, params string[] lines) =>
        OncologyAnalyzer.PredictStarFusionCandidates(OncologyAnalyzer.ReadStarChimericJunctions(lines.Select(l => l.Replace(' ', '\t'))).Junctions, annotation, options);

    // $MAX_PCT_LOCUS_OVERLAP: exactly half of the shorter gene is allowed.
    [TestCase(151, null)]
    [TestCase(150, "Contains selfie, homology, or repeat match (genes overlap on the genome (51 of shorter len): A, B).")]
    public void OverlapOfTheGenes_AboveHalfOfTheShorterOne_RemovesTheRead(int startOfB, string? reason)
    {
        OncologyAnalyzer.StarFusionPrediction prediction = Predict(Genes("A chr1 + 101 200", $"B chr1 + {startOfB} 400"), new Options(), "chr1 131 + chr1 299 + 1 0 0 r1 105 26M30S 300 30S30M");
        Assert.That(prediction.RemovedReads, Is.EqualTo(reason is null ? Array.Empty<(string, string)>() : [("r1", reason)]));
        Assert.That(prediction.Candidates, Has.Count.EqualTo(reason is null ? 1 : 0));
    }

    // Blocks: A 161-200, B 300-329. A common end base alone is no overlap.
    [TestCase("A", 200, 250, false)]
    [TestCase("A", 199, 250, true)]
    [TestCase("A", 50, 161, false)]
    [TestCase("A", 50, 162, true)]
    [TestCase("B", 329, 350, false)]
    [TestCase("B", 328, 350, true)]
    [TestCase("B", 250, 300, false)]
    [TestCase("B", 250, 301, true)]
    public void SimilarRegion_OverlappingABlock_RemovesTheRead(string gene, long start, long end, bool removed)
    {
        (long, long)[] region = [(start, end)], elsewhere = [(9000, 9001)];
        var options = new Options(SimilarRegions: (a, b) => (a, b) == ("A", "B") ? new OncologyAnalyzer.StarSimilarRegions(gene == "A" ? region : elsewhere, gene == "A" ? elsewhere : region) : null);
        OncologyAnalyzer.StarFusionPrediction prediction = Predict(TwoGenes, options, "chr1 201 + chr2 299 + 1 0 0 r1 161 40M30S 300 40S30M");
        string block = gene == "A" ? "161-200" : "300-329";
        Assert.That(prediction.RemovedReads, Is.EqualTo(removed
            ? [("r1", $"Contains selfie, homology, or repeat match (alignment in seq-similar region between genes: A/B seq_similar overlap on {gene}: align[{start}-{end}] overlaps seqSimRegion[{block}]).")]
            : Array.Empty<(string, string)>()));
    }

    // $FUZZ_DISTANCE = 5: the fragment "s" ends 5 or 6 bases behind the left breakpoint 170, or begins 5 or 6 bases before the right breakpoint 320.
    [TestCase("chr1 176 + chr2 299 + -1 0 0 s 136 40M30S 300 40S30M", 300, 1)]
    [TestCase("chr1 177 + chr2 299 + -1 0 0 s 137 40M30S 300 40S30M", 300, 0)]
    [TestCase("chr1 160 + chr2 314 + -1 0 0 s 120 40M30S 315 40S30M", 320, 1)]
    [TestCase("chr1 160 + chr2 313 + -1 0 0 s 120 40M30S 314 40S30M", 320, 0)]
    public void SpanningFragment_BeyondTheBreakpoint_CountsUpToFiveBases(string fragment, long right, int expected)
    {
        Candidate c = Predict(TwoGenes, new Options(), $"chr1 171 + chr2 {right - 1} + 1 0 0 j 131 40M30S {right} 40S30M", fragment).Candidates.Single();
        Assert.That((c.SplitReads5Prime, c.DiscordantMates, c.RightBreakpoint), Is.EqualTo((1, expected, $"chr2:{right}:+")));
    }

    // A fragment with two alignments in one gene pair: the last one is compared with the breakpoint.
    [TestCase(136, 150, 0)]
    [TestCase(150, 136, 1)]
    public void SpanningFragment_WithTwoPlaces_TheLastOneCounts(int first, int second, int expected)
    {
        string Fragment(int start) => $"chr1 {start + 40} + chr2 299 + -1 0 0 r {start} 40M30S 300 40S30M";
        Assert.That(Predict(TwoGenes, new Options(), "chr1 171 + chr2 299 + 1 0 0 j 131 40M30S 300 40S30M", Fragment(first), Fragment(second)).Candidates.Single().DiscordantMates, Is.EqualTo(expected));
    }

    // One identifier with exons on both strands that end at the same base: the first one that the search tree returns gives the strand (the fusion needs "+"). The tree gets the exons by start, end, strand and gene, not in the order of the file.
    [TestCase("A chr1 + 101 200|A chr1 - 120 200", "A")]
    [TestCase("A chr1 - 101 200|A chr1 + 120 200", null)]
    [TestCase("A chr1 - 101 200|A chr1 + 101 200", "A")]
    [TestCase("Z chr1 + 101 200|Z chr1 - 101 200|C chr1 - 101 200", "Z")]
    [TestCase("C chr1 - 101 200|A chr1 - 101 200|A chr1 + 101 200", null)]
    public void GeneOnBothStrands_EquallyNearExons_TheOrderOfTheTreeDecides(string exons, string? gene)
    {
        GeneModels annotation = Genes([.. exons.Split('|'), "B chr2 + 300 400"]);
        Assert.That(Predict(annotation, new Options(), "chr1 201 + chr2 299 + 1 0 0 r1 161 40M30S 300 40S30M").Candidates.Select(c => c.Gene5Prime), Is.EqualTo(gene is null ? Array.Empty<string>() : [gene]));
    }

    // Set::IntervalTree 0.12: intervals 1 to n inserted in ascending order, `fetch` of all of them.
    [Test]
    public void RankInTree_EqualsTheOrderOfSetIntervalTree()
    {
        static int[] Order(int count)
        {
            int[] rank = OncologyAnalyzer.StarExonIndex.RankInTree(count);
            return [.. Enumerable.Range(1, count).OrderBy(i => rank[i - 1])];
        }

        Assert.That(Order(0), Is.Empty);
        Assert.That(Order(1), Is.EqualTo(new[] { 1 }));
        Assert.That(Order(3), Is.EqualTo(new[] { 2, 1, 3 }));
        Assert.That(Order(5), Is.EqualTo(new[] { 2, 1, 4, 3, 5 }));
        Assert.That(Order(12), Is.EqualTo(new[] { 4, 2, 1, 3, 8, 6, 5, 7, 10, 9, 11, 12 }));

        // $h = ($h * 31 + $_ + $k++) % 1000003 over the lists for n = 1 to 300, 5000 and 100000 ($k starts at 0 for every list)
        long hash = 0;
        foreach (int count in Enumerable.Range(1, 300).Append(5_000).Append(100_000))
        {
            hash = Order(count).Select((value, k) => value + (long)k).Aggregate(hash, (h, x) => (h * 31 + x) % 1_000_003);
        }

        Assert.That(hash, Is.EqualTo(329295));
    }

    #endregion

    #region Bases at the breakpoint

    /// <summary>One read that joins the last base of A at <paramref name="left"/> to the first base of B at <paramref name="right"/>; the contigs "a" and "b" hold one gene each.</summary>
    private static Candidate Join(string a, long left, bool leftForward, string b, long right, bool rightForward)
    {
        var read = new Junction("a", leftForward ? left + 1 : left - 1, leftForward ? '+' : '-', "b", rightForward ? right - 1 : right + 1, rightForward ? '+' : '-', 0, "r",
            leftForward ? Math.Max(1, left - 7) : left, $"{(leftForward ? left - Math.Max(1, left - 7) + 1 : 8)}M", rightForward ? right : Math.Max(1, right - 7), $"{(rightForward ? 8 : right - Math.Max(1, right - 7) + 1)}M");
        GeneModels annotation = Genes($"A a {(leftForward ? '+' : '-')} 1 {a.Length}", $"B b {(rightForward ? '+' : '-')} 1 {b.Length}");
        return OncologyAnalyzer.PredictStarFusionCandidates([read], annotation, new Options((contig, start, end) =>
        {
            Assert.That(start, Is.Positive);
            string bases = contig == "a" ? a : b;
            return start > bases.Length ? "" : bases[((int)start - 1)..(int)Math.Min(end, bases.Length)];
        })).Candidates.Single();
    }

    // append_breakpoint_junction_info.pl reads 15 exonic and 2 intronic bases with samtools: `faidx c:0-16` returns no base (exit code 0, so the script goes on), `faidx c:-1-15` fails ("Coordinates must be > 0") and stops the script.
    // Here both give the values of the first. The last case: at the end of the contig `substr($subseq, -2)` takes the last two bases that exist.
    [TestCase("ACGTACGTACGTACGGTTTT", 15, "GT", 1.9899)]
    [TestCase("ACGTACGTACGTACGGTTTT", 14, "", 0)]
    [TestCase("ACGTACGTACGTACGGTTTT", 13, "", 0)]
    [TestCase("ACGTACGTACGTACGGTTTT", 2, "", 0)]
    [TestCase("ACGTACGTACGTACGT", 15, "GT", 1.9899)]
    public void BreakpointBases_ExonAtTheStartOfTheContig(string contig, long breakpoint, string dinucleotide, double entropy)
    {
        Candidate c = Join(contig, breakpoint, true, "CCCCCCCCAGACGTACGTACGTACGTACGT", 11, true);
        Assert.That((c.LeftBreakDinuc, c.RightBreakDinuc), Is.EqualTo((dinucleotide, "AG")));
        Assert.That(c.LeftBreakEntropy, Is.EqualTo(entropy).Within(0.00005));
        Assert.That(c.RightBreakEntropy, Is.EqualTo(1.9899).Within(0.00005), "4, 4, 4 and 3 of the 15 bases");

        // The mirror image: the right gene on the reverse strand
        Candidate mirror = Join("CCCCCCCCACACGTACGTACGTACGTACGT", 11, false, contig, breakpoint, false);
        Assert.That((mirror.LeftBreakDinuc, mirror.RightBreakDinuc), Is.EqualTo(("GT", DnaSequence.GetReverseComplementString(dinucleotide))));
        Assert.That(mirror.RightBreakEntropy, Is.EqualTo(entropy).Within(0.00005));
    }

    [TestCase(3, "AG", 1.9899)]
    [TestCase(2, "", 0)]
    [TestCase(1, "", 0)]
    public void BreakpointBases_IntronAtTheStartOfTheContig(long breakpoint, string dinucleotide, double entropy)
    {
        string contig = "AG"[..(int)(breakpoint - 1)] + "ACGTACGTACGTACGTACGTACGT";
        Candidate c = Join("ACGTACGTACGTACGTGTTTTTTT", 16, true, contig, breakpoint, true);
        Assert.That((c.LeftBreakDinuc, c.RightBreakDinuc), Is.EqualTo(("GT", dinucleotide)));
        Assert.That(c.RightBreakEntropy, Is.EqualTo(entropy).Within(0.00005));
        Candidate mirror = Join(contig, breakpoint, false, "ACGTACGTACGTACGTCTTTTTTT", 16, false);
        Assert.That((mirror.LeftBreakDinuc, mirror.RightBreakDinuc), Is.EqualTo((DnaSequence.GetReverseComplementString(dinucleotide), "AG")));
        Assert.That(mirror.LeftBreakEntropy, Is.EqualTo(entropy).Within(0.00005));
    }

    #endregion

    #region Gene spans

    // Gene_overlap_check.pm keeps the last line with a symbol; the lines of gtf_to_gene_spans.pl are in the random order of a Perl hash. Here the order is that of the annotation.
    [Test]
    public void GetFusionGeneSpans_SymbolOfTwoGenes_HasTheSpanOfTheLastOne()
    {
        IReadOnlyDictionary<string, OncologyAnalyzer.GeneSpan> spans = OncologyAnalyzer.GetFusionGeneSpans(Genes("S/1 chr1 + 10 20", "T chr3 - 5 9", "S/2 chr2 - 30 40", "S/1 chr1 + 50 60"));
        Assert.That(spans, Is.EquivalentTo(new Dictionary<string, OncologyAnalyzer.GeneSpan>
        {
            ["S"] = new("chr2", 30, 40), ["ID_S/1"] = new("chr1", 10, 60), ["ID_S/2"] = new("chr2", 30, 40), ["T"] = new("chr3", 5, 9), ["ID_T"] = new("chr3", 5, 9)
        }));
    }

    // gtf_to_gene_spans.pl (executed): one identifier on two contigs is one gene with the contig of its last exon record.
    [Test]
    public void GetFusionGeneSpans_IdentifierOnTwoContigs_HasTheContigOfTheLastExonRecord()
    {
        static string Exon(string contig, int start, int end, string transcript) => $"{contig}\tx\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"a\"; transcript_id \"{transcript}\"; gene_name \"A\";\n";
        OncologyAnalyzer.FusionGeneAnnotation annotation = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(Exon("chr1", 100, 200, "x") + Exon("chr2", 300, 400, "y") + Exon("chr1", 500, 600, "x"), GffParser.GffFormat.GTF));
        Assert.That(OncologyAnalyzer.GetFusionGeneSpans(annotation)["A"], Is.EqualTo(new OncologyAnalyzer.GeneSpan("chr1", 100, 600)));
    }

    // The keys and symbols that gtf_to_exon_gene_records.pl and gtf_to_gene_spans.pl (ctat-genome-lib-builder, executed) give these lines: the first attribute counts whose name ends with gene_name, an empty one is none.
    [TestCase("""gene_id "G"; transcript_id "T"; ref_gene_id "E"; ref_gene_name "REF";""", "REF")]
    [TestCase("""gene_id "G"; transcript_id "T"; gene_name "";""", "G")]
    [TestCase("""gene_id "G"; transcript_id "T"; ref_gene_name "REF"; gene_name "OWN";""", "REF")]
    [TestCase("""gene_id "G"; transcript_id "T"; gene_name ""; ref_gene_name "REF";""", "REF")]
    [TestCase("""gene_id "G"; transcript_id "T"; gene_name "OWN"; gene_name "SECOND";""", "OWN")]
    public void GeneSymbol_IsTheFirstAttributeThatEndsWithGeneName(string attributes, string symbol)
    {
        OncologyAnalyzer.FusionGeneAnnotation annotation = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse($"chr1\tx\texon\t11\t90\t.\t+\t.\t{attributes}", GffParser.GffFormat.GTF));
        var span = new OncologyAnalyzer.GeneSpan("chr1", 11, 90);
        Assert.That(OncologyAnalyzer.GetFusionGeneSpans(annotation), Is.EquivalentTo(new Dictionary<string, OncologyAnalyzer.GeneSpan> { [symbol] = span, ["G"] = span }));
        OncologyAnalyzer.StarGeneHit hit = OncologyAnalyzer.MapStarAlignment(new("chr1", 91, '+', "chr2", 5, '+', 1, "r", 61, "30M", 6, "30M"), new OncologyAnalyzer.StarExonIndex(annotation)).Left.Hits.Single();
        Assert.That((hit.Gene, hit.Symbol), Is.EqualTo((symbol == "G" ? "G" : symbol + "^G", symbol)));
    }

    #endregion

    #region F98: the score of a candidate without junction reads

    // score_fusion of util/STAR-Fusion.filter, executed for J = 0, S = 7: 3.5 for NO_JUNCTION_READS_IDENTIFIED and INCL_NON_REF_SPLICE, 7 for ONLY_REF_SPLICE.
    [TestCase(true, 3.5)]
    [TestCase(false, 7)]
    public void DetectFusions_NoJunctionReadsIdentified_HalvesTheScore(bool noJunctionReads, double expected)
    {
        var candidate = new Candidate("IGH", "CRLF2", 0, 0, 7, LeftBreakpoint: "chr14:1", RightBreakpoint: "chrX:5", NoJunctionReadsIdentified: noJunctionReads);
        Assert.That(OncologyAnalyzer.DetectFusions([candidate]).Single().Score, Is.EqualTo(expected));
    }

    // min_novel_junction_support is asked of INCL_NON_REF_SPLICE only.
    [Test]
    public void DetectFusions_NoJunctionReadsIdentified_IsNotANovelJunction()
    {
        var thresholds = new OncologyAnalyzer.FusionDetectionThresholds(MinJunctionReads: 0);
        var candidate = new Candidate("A", "B", 0, 0, 7, NoJunctionReadsIdentified: true);
        Assert.That(OncologyAnalyzer.DetectFusions([candidate], thresholds), Has.Count.EqualTo(1));
        Assert.That(OncologyAnalyzer.DetectFusions([candidate with { NonReferenceSplice = true }], thresholds), Is.Empty);
    }

    // The path of the user: junction lines to calls.
    [Test]
    public void PredictStarFusionCandidates_SpanningFragmentsOnly_IsMarkedAndScoredLikeTheOriginal()
    {
        GeneModels annotation = Genes("IGH chr1 + 101 200", "CRLF2 chr2 + 300 400");
        IEnumerable<Junction> fragments = Enumerable.Range(1, 7).Select(i => Parse(Line(21, "r" + i.ToString(CultureInfo.InvariantCulture))) with { JunctionType = -1, DonorStart = 150 - i });
        Candidate c = OncologyAnalyzer.PredictStarFusionCandidates(fragments, annotation, new Options((_, start, end) => new string('A', (int)(end - start + 1)))).Candidates.Single();
        Assert.That((c.NoJunctionReadsIdentified, c.NonReferenceSplice, c.DiscordantMates, c.LeftBreakpoint, c.RightBreakpoint), Is.EqualTo((true, false, 7, "chr1:200", "chr2:300")));
        Assert.That((c.LeftBreakDinuc, c.RightBreakDinuc, c.LeftBreakEntropy, c.RightBreakEntropy, c.LargeAnchorSupport), Is.EqualTo(("?", "?", (double?)null, (double?)null, (bool?)false)));
        Assert.That(OncologyAnalyzer.DetectFusions([c]).Single().Score, Is.EqualTo(3.5));
        Candidate withoutReference = OncologyAnalyzer.PredictStarFusionCandidates(fragments, annotation).Candidates.Single();
        Assert.That((withoutReference.LeftBreakDinuc, withoutReference.RightBreakDinuc), Is.EqualTo(((string?)null, (string?)null)));
    }

    #endregion
}
