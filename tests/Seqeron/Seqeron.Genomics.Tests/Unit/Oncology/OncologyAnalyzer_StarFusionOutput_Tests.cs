using Seqeron.Genomics.IO;
using Call = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCall;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;
using CodingEffect = Seqeron.Genomics.Oncology.OncologyAnalyzer.StarFusionCodingEffect;
using CodingOptions = Seqeron.Genomics.Oncology.OncologyAnalyzer.StarFusionCodingEffectOptions;
using GeneModels = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionGeneAnnotation;
using Library = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionAnnotationLibrary;
using OutputOptions = Seqeron.Genomics.Oncology.OncologyAnalyzer.StarFusionOutputOptions;
using PfamHit = Seqeron.Genomics.Oncology.OncologyAnalyzer.PfamDomainHit;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-FUSION-001 (B23 WP29): the output tables of STAR-Fusion with the annotations of FusionAnnotator and the coding effect. The expected values of the tests <c>Oracle_*</c> are the output of the unmodified scripts
/// (TestData/Oncology/gen_starfusion_output.py); the complete table after all filters is compared in <see cref="OncologyAnalyzer_StarFusionTable_Tests"/> and <see cref="OncologyAnalyzer_StarFusionPredict_Tests"/>.
/// </summary>
[TestFixture]
[Category("ONCO-FUSION-001")]
public class OncologyAnalyzer_StarFusionOutput_Tests
{
    private static readonly Lazy<List<StarFusionOutputOracle>> AnnotatorCases = new(() => Load("annotator")), CodingCases = new(() => Load("coding_effect"));

    private static readonly Lazy<ILookup<string, (string Case, IReadOnlyList<string> Expected, IReadOnlyList<string> Actual)>> Tables = new(() =>
        CodingCases.Value.SelectMany(c => c.CompareTables().Select(x => (c.Name, Item: x))).ToLookup(x => x.Item.Kind, x => (x.Name, x.Item.Expected, x.Item.Actual)));

    private static List<StarFusionOutputOracle> Load(string suite) =>
        StarFusionOutputOracle.Load(typeof(OncologyAnalyzer_StarFusionOutput_Tests).Assembly.GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Oncology.starfusion_{suite}_oracle.txt.gz")!);

    #region The original scripts

    [Test]
    public void Oracle_AnnotationsOfFusionAnnotator() => Assert.Multiple(() =>
    {
        foreach (StarFusionOutputOracle c in AnnotatorCases.Value)
        {
            Assert.That(c.Annotate(), Is.EqualTo(c["NAME"]), $"case {c.Name}");
        }
    });

    [TestCase("full", TestName = "Oracle_FullTable_ReadAndWrittenAgain")]
    [TestCase("abridged", TestName = "Oracle_AbridgedTable")]
    [TestCase("header", TestName = "Oracle_HeaderWithCodingEffect")]
    [TestCase("best effect", TestName = "Oracle_BestCodingEffect")]
    [TestCase("all effects", TestName = "Oracle_AllCodingEffects")]
    public void Compare_WithTheOriginalScripts_HasNoDifference(string kind)
    {
        Assert.That(Tables.Value[kind].Count(), Is.EqualTo(CodingCases.Value.Count));
        Assert.Multiple(() =>
        {
            foreach ((string name, IReadOnlyList<string> expected, IReadOnlyList<string> actual) in Tables.Value[kind])
            {
                Assert.That(actual, Is.EqualTo(expected), $"case {name}");
            }
        });
    }

    // Real genes: Ensembl 116 models and GRCh38. Breakpoints at the ends of exons 2, 6, 13, 14, 15, 17, 18 and 20 of EML4 (ENST00000318522) and at the start of exon 20 of ALK.
    [Test]
    public void Oracle_Eml4Alk_ExonFusions()
    {
        StarFusionOutputOracle oracle = Load("eml4_alk").Single();
        Assert.Multiple(() =>
        {
            foreach ((string kind, IReadOnlyList<string> expected, IReadOnlyList<string> actual) in oracle.CompareTables())
            {
                Assert.That(actual, Is.EqualTo(expected), kind);
            }

            Assert.That(oracle["ALL"], Has.Count.EqualTo(48));
            Assert.That(oracle["FULL"].Skip(1).Zip(oracle["BEST"], (row, best) => row.Split('\t')[^1] + " " + best.Split('\t')[5]), Is.EqualTo(new[]
            {
                "E2;A20 INFRAME", "E6;A20 INFRAME", "E13;A20 INFRAME", "E14;A20 FRAMESHIFT", "E15;A20 FRAMESHIFT", "E17;A20 FRAMESHIFT", "E18;A20 INFRAME", "E20;A20 INFRAME"
            }));
        });
    }

    // What the stored cases must contain for the tests above to mean something.
    [Test]
    public void Oracle_CoversTheBranchesOfTheScripts()
    {
        string[] names = [.. AnnotatorCases.Value.SelectMany(c => c["NAME"])], effects = [.. CodingCases.Value.SelectMany(c => c["ALL"])], best = [.. CodingCases.Value.SelectMany(c => c["BEST"])];
        Assert.Multiple(() =>
        {
            Assert.That((AnnotatorCases.Value.Count, CodingCases.Value.Count), Is.EqualTo((100, 100)));
            foreach (string text in new[] { "NEIGHBORS_OVERLAP:", "NEIGHBORS[", "LOCAL_REARRANGEMENT:+", "LOCAL_REARRANGEMENT:-", "LOCAL_INVERSION:", "SELFIE", "BLASTPAIR:", "INTERCHROMOSOMAL[", "INTRACHROMOSOMAL[", "(recip)", ";;", "::" })
            {
                Assert.That(names.Count(n => n.Contains(text, StringComparison.Ordinal)), Is.GreaterThan(9), text);
            }

            Assert.That(names.Count(n => n.EndsWith("\t.", StringComparison.Ordinal)), Is.GreaterThan(20), "without annotations");
            Assert.That(names.Count(n => !n.Contains('\t')), Is.GreaterThan(20), "names that cannot be read");
            foreach (string text in new[] { "\tINFRAME\t", "\tFRAMESHIFT\t", "-PARTIAL|~", "~|", "^", "X", "*", "|+|", "|-|" })
            {
                Assert.That(effects.Count(n => n.Contains(text, StringComparison.Ordinal)), Is.GreaterThan(9), text);
            }

            Assert.That(best.Count(n => n.EndsWith("\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.", StringComparison.Ordinal)), Is.InRange(100, best.Length / 2), "without an effect");
        });
    }

    #endregion

    #region WriteStarFusionOutput

    private static readonly Candidate Fusion = new("BCR", "ABL1", 2, 1, 4, LargeAnchorSupport: true, LeftBreakpoint: "chr22:23632600:+", RightBreakpoint: "chr9:133729451:+", LeftGene: "BCR^ENSG1", RightGene: "ABL1^ENSG2",
        JunctionReadIds: ["b", "C", "a"], SpanningFragmentIds: ["s2", "s10", "s1", "s3"], LeftBreakDinuc: "GT", RightBreakDinuc: "AG", LeftBreakEntropy: 1.9219, RightBreakEntropy: 1.8892, Annotations: "Mitelman");

    private static Call CallOf(Candidate c, double j = 2.5, double s = 3.625, double ffpm = 0.0613) =>
        new(c.Gene5Prime, c.Gene3Prime, c.SplitReads5Prime + c.SplitReads3Prime, c.DiscordantMates, 7, OncologyAnalyzer.FusionReadingFrame.Unknown, Ffpm: ffpm, LeftBreakpoint: c.LeftBreakpoint, RightBreakpoint: c.RightBreakpoint,
            EstimatedJunctionReads: j, EstimatedSpanningFragments: s, Candidate: c);

    private static Dictionary<string, string> Row(Call call, OutputOptions? options = null)
    {
        IReadOnlyList<string> lines = StarFusionOutputOracle.Write([call], options);
        Assert.That(lines, Has.Count.EqualTo(2));
        string[] names = lines[0].Split('\t'), values = lines[1].Split('\t');
        Assert.That(values, Has.Length.EqualTo(names.Length), "DelimParser stops when a line has another number of columns");
        return names.Zip(values).ToDictionary(x => x.First, x => x.Second, StringComparer.Ordinal);
    }

    [Test]
    public void WriteStarFusionOutput_OneCall_IsTheLineOfTheOriginal() => Assert.That(StarFusionOutputOracle.Write([CallOf(Fusion)]), Is.EqualTo(new[]
    {
        "#FusionName\tJunctionReadCount\tSpanningFragCount\test_J\test_S\tSpliceType\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tJunctionReads\tSpanningFrags\tLargeAnchorSupport\tFFPM\tLeftBreakDinuc\tLeftBreakEntropy\tRightBreakDinuc\tRightBreakEntropy\tannots",
        "BCR--ABL1\t3\t4\t2.50\t3.62\tONLY_REF_SPLICE\tBCR^ENSG1\tchr22:23632600:+\tABL1^ENSG2\tchr9:133729451:+\tC,a,b\ts1,s10,s2,s3\tYES_LDAS\t0.0613\tGT\t1.9219\tAG\t1.8892\tMitelman",
    }));

    // perl -e 'printf("%.2f\n", x)' and print x
    [TestCase(0.125, "0.12")]
    [TestCase(0.375, "0.38")]
    [TestCase(2.675, "2.67")]
    [TestCase(1.005, "1.00")]
    [TestCase(0, "0.00")]
    [TestCase(1234567.895, "1234567.90")]
    [TestCase(0.005, "0.01")]
    [TestCase(0.995, "0.99")]
    [TestCase(-0.375, "-0.38")]
    public void WriteStarFusionOutput_EstimatedReads_AreRoundedLikeSprintf(double value, string expected)
    {
        Dictionary<string, string> row = Row(CallOf(Fusion, value, value));
        Assert.That((row["est_J"], row["est_S"]), Is.EqualTo((expected, expected)));
    }

    [TestCase(0.1 + 0.2, "0.3")]
    [TestCase(12, "12")]
    [TestCase(0.0001, "0.0001")]
    [TestCase(0.00001, "1e-05")]
    [TestCase(1234.5678 + 0.1111, "1234.6789")]
    [TestCase(1e15, "1e+15")]
    public void WriteStarFusionOutput_Ffpm_IsPrintedLikeAPerlNumber(double value, string expected) => Assert.That(Row(CallOf(Fusion, ffpm: value))["FFPM"], Is.EqualTo(expected));

    [Test]
    public void WriteStarFusionOutput_MissingValues_AreWrittenAsTheOriginalDoes()
    {
        Dictionary<string, string> row = Row(CallOf(new Candidate("A", "B", 0, 0, 2, NoJunctionReadsIdentified: true, NonReferenceSplice: true), double.NaN, double.NaN, double.NaN), new OutputOptions(IncludeFfpm: true));
        Assert.That(string.Join(' ', row.Values), Is.EqualTo("A--B 0 2 NA NA NO_JUNCTION_READS_IDENTIFIED A  B  . . NO_LDAS NA ? NA ? NA ."));
        Assert.That(Row(CallOf(Fusion with { NonReferenceSplice = true }))["SpliceType"], Is.EqualTo("INCL_NON_REF_SPLICE"));
    }

    // DelimParser::Writer::write_row
    [Test]
    public void WriteStarFusionOutput_TabsAndLineBreaks_BecomeSpaces()
    {
        Dictionary<string, string> row = Row(CallOf(Fusion with { Annotations = "x\ty\nz", JunctionReadIds = ["r\t1"] }));
        Assert.That((row["annots"], row["JunctionReads"]), Is.EqualTo(("x y z", "r 1")));
    }

    [TestCase(null, double.NaN, false)]
    [TestCase(null, 0.5, true)]
    [TestCase(false, 0.5, false)]
    [TestCase(true, double.NaN, true)]
    public void WriteStarFusionOutput_FfpmColumn_NeedsAFragmentTotal(bool? include, double ffpm, bool expected)
    {
        IReadOnlyList<string> lines = StarFusionOutputOracle.Write([CallOf(Fusion, ffpm: double.NaN), CallOf(Fusion, ffpm: ffpm)], new OutputOptions(IncludeFfpm: include));
        Assert.That(lines.Select(l => l.Split('\t').Length), Is.All.EqualTo(expected ? 19 : 18));
        Assert.That(lines[0].Split('\t').Contains("FFPM"), Is.EqualTo(expected));
    }

    [TestCase(null, 19)]
    [TestCase(true, 19)]
    [TestCase(false, 18)]
    public void WriteStarFusionOutput_NoCalls_WritesTheHeader(bool? includeFfpm, int columns) =>
        Assert.That(StarFusionOutputOracle.Write([], new OutputOptions(IncludeFfpm: includeFfpm)).Single().Split('\t'), Has.Length.EqualTo(columns));

    [Test]
    public void WriteStarFusionOutput_CodingEffects_HaveOneLineEach()
    {
        var effect = new CodingEffect("T1", 6, "T2", 7, 15, true, "m", "acGT", "TX", "SH2|1-2|1", ".");
        IReadOnlyList<string> lines = StarFusionOutputOracle.Write([CallOf(Fusion), CallOf(Fusion with { Gene5Prime = "X" })],
            new OutputOptions(Abridged: true, CodingEffects: call => call.Gene5Prime == "X" ? [] : [effect, effect with { LeftCdsId = "T3", IsInFrame = false }]));
        Assert.That(lines.Select(l => string.Join(' ', l.Split('\t')[17..])), Is.EqualTo(new[]
        {
            "CDS_LEFT_ID CDS_LEFT_RANGE CDS_RIGHT_ID CDS_RIGHT_RANGE PROT_FUSION_TYPE FUSION_MODEL FUSION_CDS FUSION_TRANSL PFAM_LEFT PFAM_RIGHT",
            "T1 1-6 T2 7-15 INFRAME m acGT TX SH2|1-2|1 .",
            "T3 1-6 T2 7-15 FRAMESHIFT m acGT TX SH2|1-2|1 .",
            ". . . . . . . . . ."
        }));
        Assert.That(lines.Select(l => l.Split('\t')[0]), Is.EqualTo(new[] { "#FusionName", "BCR--ABL1", "BCR--ABL1", "X--ABL1" }));
    }

    [Test]
    public void WriteStarFusionOutput_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.WriteStarFusionOutput(null!, []));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.WriteStarFusionOutput(TextWriter.Null, null!));
        var error = Assert.Throws<ArgumentException>(() => OncologyAnalyzer.WriteStarFusionOutput(TextWriter.Null, [CallOf(Fusion), CallOf(Fusion) with { Candidate = null }]));
        Assert.That(error!.ParamName, Is.EqualTo("calls"));
    }

    #endregion

    #region AnnotateFusion

    // Every exon is one line "gene contig strand start end".
    private static GeneModels Genes(params string[] exons) => OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', exons.Select(e => e.Split(' ')).Select(e =>
        $"{e[1]}\ttest\texon\t{e[3]}\t{e[4]}\t.\t{e[2]}\t.\tgene_id \"ID_{e[0]}\"; transcript_id \"T_{e[0]}\"; gene_name \"{e[0]}\";")), GffParser.GffFormat.GTF));

    // Output of FusionAnnotator for these genes: exon records with gene_name, gene A at 1000-2000. The limit of the distance is inclusive.
    [TestCase("+ 1000 2000", "+ 2100 3000", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100]")]
    [TestCase("- 1000 2000", "- 2100 3000", "INTRACHROMOSOMAL[chr1:0.00Mb];LOCAL_REARRANGEMENT:-:[100]")]
    [TestCase("+ 2100 3000", "+ 1000 2000", "INTRACHROMOSOMAL[chr1:0.00Mb];LOCAL_REARRANGEMENT:+:[100]")]
    [TestCase("- 2100 3000", "- 1000 2000", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100]")]
    [TestCase("+ 1000 2000", "- 2100 3000", "INTRACHROMOSOMAL[chr1:0.00Mb];LOCAL_INVERSION:+:-:[100]")]
    [TestCase("- 1000 2000", "+ 1500 3000", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS_OVERLAP:-:+:[500]")]
    [TestCase("+ 1000 2000", "+ 2000 3000", "INTRACHROMOSOMAL[chr1:0.00Mb]")]
    [TestCase("+ 1000 2000", "+ 102000 103000", "INTRACHROMOSOMAL[chr1:0.10Mb];NEIGHBORS[100000]")]
    [TestCase("+ 1000 2000", "+ 102001 103000", "INTRACHROMOSOMAL[chr1:0.10Mb]")]
    public void AnnotateFusion_TwoGenesOfOneContig_DescribesTheirPosition(string a, string b, string expected) =>
        Assert.That(OncologyAnalyzer.AnnotateFusion("A--B", OncologyAnalyzer.BuildFusionAnnotationLibrary(Genes("A chr1 " + a, "B chr1 " + b))), Is.EqualTo(expected));

    // Output of FusionAnnotator for A at 1000-2000 and B at 2100-3000. An empty entry of a list is dropped at the end only, and two empty ones count as the same gene.
    [TestCase(",A--,B", "SELFIE;INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100]")]
    [TestCase(",A--B", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100]")]
    [TestCase("A,--B,,", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100]")]
    [TestCase("A,,B--C", ".")]
    [TestCase(",--B", ".")]
    [TestCase("A,B--B", "INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS[100];SELFIE;INTRACHROMOSOMAL[chr1:0.00Mb];NEIGHBORS_OVERLAP:+:+:[900]")]
    public void AnnotateFusion_ListsOfGenes_AreCombined(string name, string expected) =>
        Assert.That(OncologyAnalyzer.AnnotateFusion(name, OncologyAnalyzer.BuildFusionAnnotationLibrary(Genes("A chr1 + 1000 2000", "B chr1 + 2100 3000"))), Is.EqualTo(expected));

    [Test]
    public void AnnotateFusion_WithoutTables_FindsNothingButSelfies()
    {
        Library empty = OncologyAnalyzer.BuildFusionAnnotationLibrary(null);
        Assert.That(OncologyAnalyzer.AnnotateFusion("A--B", empty), Is.EqualTo("."));
        Assert.That(OncologyAnalyzer.AnnotateFusion("A--A", empty), Is.EqualTo("SELFIE"));
        Assert.That(OncologyAnalyzer.AnnotateFusion("A-B", empty), Is.Null);
        Assert.That(OncologyAnalyzer.AnnotateFusion("", empty), Is.Null);
    }

    // The original splits "contig:start-end:strand" at the colons and writes INTRACHROMOSOMAL[HLA:0.00Mb];LOCAL_INVERSION:1000-2000:2100-3000:[1] for these genes.
    [Test]
    public void AnnotateFusion_ContigNameWithColon_IsNotCut() =>
        Assert.That(OncologyAnalyzer.AnnotateFusion("A--B", OncologyAnalyzer.BuildFusionAnnotationLibrary(Genes("A HLA:1 + 1000 2000", "B HLA:1 + 2100 3000"))), Is.EqualTo("INTRACHROMOSOMAL[HLA:1:0.00Mb];NEIGHBORS[100]"));

    [Test]
    public void BuildFusionAnnotationLibrary_KeyPairs_LastLineCountsAndADotIsNone()
    {
        Library library = OncologyAnalyzer.BuildFusionAnnotationLibrary(null, ["A--B\tfirst\t{\"x\":1}", "A--B\tsecond\t.", "A--B\t.", "B\tOncogene\r", "C--D", "D\t0"]);
        Assert.That((library.GetSimpleAnnotation("A--B"), library.GetComplexAnnotation("A--B")), Is.EqualTo(("second", (string?)null)), "a line without the third column removes it");
        Assert.That((library.GetSimpleAnnotation("B"), library.GetSimpleAnnotation("C--D"), library.GetSimpleAnnotation("D")), Is.EqualTo(("Oncogene", (string?)null, (string?)null)));
        Assert.That(OncologyAnalyzer.AnnotateFusion("A--B", library), Is.EqualTo("Oncogene;second"));
        Assert.That(OncologyAnalyzer.BuildFusionAnnotationLibrary(null, ["A--B\ts\t{\"x\":1}"]).GetComplexAnnotation("A--B"), Is.EqualTo("{\"x\":1}"));
    }

    [Test]
    public void BuildFusionAnnotationLibrary_BlastPairs_NeedAQuarterOfOneGene()
    {
        const string Header = "#query_gene_acc\ttarget_gene_acc\tavg_per_id\tmin_Evalue\tpct_query_len\tpct_target_len";
        string[] lines = [Header, "A\tB\t98.20\t0.0\t25\t1", "C\tD\t99.00\t1e-9\t24.9\t24.99", "E\tF\t70.00\t1e-9\t3\t90"];
        Library library = OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, lines);
        Assert.That((library.GetBlastPair("A", "B"), library.GetBlastPair("B", "A")), Is.EqualTo(("{A|B|pID:98.20|E:0.0}", "{A|B|pID:98.20|E:0.0}")));
        Assert.That((library.AreGenesSimilar("A", "B"), library.AreGenesSimilar("D", "C"), library.AreGenesSimilar("F", "E"), library.AreGenesSimilar("A", "F")), Is.EqualTo((true, false, true, false)));
        Assert.That(OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, lines, 24.99).AreGenesSimilar("C", "D"), Is.True);
        Assert.Throws<FormatException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, lines[1..]));
        Assert.Throws<FormatException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, [Header, "A\tB\t98.20\t0.0\t25"]));
        Assert.Throws<FormatException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, [Header, "A\tB\t98.20\t0.0\t25\tx"]));
    }

    [Test]
    public void AnnotateFusion_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.AnnotateFusion("A--B", OncologyAnalyzer.BuildFusionAnnotationLibrary(null), -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, minPctOverlap: -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, minPctOverlap: double.NaN));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.AnnotateFusion(null!, OncologyAnalyzer.BuildFusionAnnotationLibrary(null)));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.AnnotateFusion("A--B", null!));
        Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, [null!]))!.ParamName, Is.EqualTo("keyPairLines"));
        Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BuildFusionAnnotationLibrary(null, null, [null!]))!.ParamName, Is.EqualTo("blastPairLines"));
    }

    // The driver runs FusionAnnotator before filter_by_annotation_rules.pl, which removes fusions with an excluded tag.
    [Test]
    public void DetectFusions_FusionAnnotator_GivesTheTagsToTheAnnotationFilter()
    {
        Library library = OncologyAnalyzer.BuildFusionAnnotationLibrary(Genes("A chr1 + 100 200", "B chr2 + 300 400", "C chr3 + 100 200", "D chr3 + 900 1000"), ["A--B\tMitelman", "C--D\tBodyMap"]);
        Candidate good = new("A", "B", 5, 0, 5, LeftBreakpoint: "chr1:200:+", RightBreakpoint: "chr2:300:+", JunctionReadIds: ["1", "2", "3", "4", "5"], SpanningFragmentIds: ["6", "7", "8", "9", "x"]);
        Candidate normal = good with { Gene5Prime = "C", Gene3Prime = "D", LeftBreakpoint = "chr3:200:+", RightBreakpoint = "chr3:900:+", JunctionReadIds = ["a", "b", "c", "d", "e"], SpanningFragmentIds = ["f", "g", "h", "i", "j"] };
        Candidate known = normal with { Gene5Prime = "E", Gene3Prime = "F", LeftBreakpoint = "chr4:1:+", RightBreakpoint = "chr5:1:+", JunctionReadIds = ["k", "l", "m", "n", "o"], SpanningFragmentIds = ["p", "q", "r", "s", "t"], Annotations = "mine" };
        var asked = new List<string>();
        string? Annotate(string name)
        {
            asked.Add(name);
            return OncologyAnalyzer.AnnotateFusion(name, library);
        }

        Assert.That(OncologyAnalyzer.DetectFusions([good, normal, known]).Select(c => c.Candidate!.Value.Annotations), Is.EquivalentTo(new[] { null, null, "mine" }), "default: as before");
        IReadOnlyList<Call> calls = OncologyAnalyzer.DetectFusions([good, normal, known], null, new OncologyAnalyzer.FusionFilterOptions(FusionAnnotator: Annotate));
        Assert.That(calls.Select(c => (c.Gene5Prime, c.Candidate!.Value.Annotations)), Is.EquivalentTo(new[] { ("A", "Mitelman;INTERCHROMOSOMAL[chr1--chr2]"), ("E", "mine") }));
        Assert.That(calls.Select(c => (c.EstimatedJunctionReads, c.EstimatedSpanningFragments)), Is.All.EqualTo((5.0, 5.0)), "the estimates stay");
        Assert.That(asked, Is.EquivalentTo(new[] { "A--B", "C--D" }), "fusions without annotations only");

        IReadOnlyList<Call> all = OncologyAnalyzer.DetectFusions([good, normal, known], null, new OncologyAnalyzer.FusionFilterOptions(ApplyAnnotationFilter: false, FusionAnnotator: Annotate));
        Assert.That(all.Select(c => c.Candidate!.Value.Annotations), Is.EquivalentTo(new[] { "Mitelman;INTERCHROMOSOMAL[chr1--chr2]", "BodyMap;INTRACHROMOSOMAL[chr3:0.00Mb];NEIGHBORS[700]", "mine" }));
    }

    #endregion

    #region PredictStarFusionCodingEffects

    // The expected values of this region are the output of build_prot_info_db.pl, index_pfam_domain_info.pl and fusion_to_coding_region_effect.pl for the same genes, where the text does not say otherwise.
    // L: ATGGCT-GCAGCCTAA = M A A A stop, R: ATGTGG-TGTGATTAG = M W C D stop, both with exons 1-6 and 11-19. RM is R on the reverse strand of chr3, exons 21-29 and 34-39.
    // S lacks one base of its first codon: GG-ATG-TGG-TGT-GAT-TAG. TIE has two reading frames of 18 bases, from base 3 and from base 7. W has isoforms on two contigs.
    private static readonly Dictionary<string, string> Genome = new(StringComparer.Ordinal)
    {
        ["chr1"] = "ATGGCTGTAGGCAGCCTAAC",
        ["chr2"] = "ATGTGGGTAGTGTGATTAGC",
        ["chr3"] = new string('G', 20) + "CTAATCACACTACCCACATG",
        ["chr5"] = "GGATGTGGTGTGATTAG",
        ["chr6"] = "ATGGCTTAAG",
        ["chr7"] = "CCATGGCTTAAG",
        ["chr8"] = "CAGTAGATGAGAGCATTTGAGCAA",
    };

    private static readonly GeneModels CodingGenes = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', new[]
    {
        "L chr1 + 1-6,11-19 T1", "L chr1 + 1-6,11-19 T2", "R chr2 + 1-6,11-19 T3", "RM chr3 - 21-29,34-39 T4", "S chr5 + 1-17 T5", "W chr6 + 1-9 T6", "W chr7 + 3-11 T7", "W chr6 + 1-9 T8", "TIE chr8 + 1-24 T9"
    }.Select(t => t.Split(' ')).SelectMany(t => t[3].Split(',').Select(e => e.Split('-')).SelectMany(e => new[] { "exon", "CDS" }.Select(kind =>
        $"{t[1]}\ttest\t{kind}\t{e[0]}\t{e[1]}\t.\t{t[2]}\t.\tgene_id \"ID_{t[0]}\"; transcript_id \"{t[4]}\"; gene_name \"{t[0]}\";")))), GffParser.GffFormat.GTF));

    private static string? Bases(string contig, long start, long end) => Genome.TryGetValue(contig, out string? bases) ? bases[((int)start - 1)..(int)end] : null;

    private static IReadOnlyList<CodingEffect> Predict(string left, string leftBreakpoint, string right, string rightBreakpoint, CodingOptions? options = null) =>
        OncologyAnalyzer.PredictStarFusionCodingEffects(CallOf(new Candidate(left, right, 1, 0, 0, LeftBreakpoint: leftBreakpoint, RightBreakpoint: rightBreakpoint)), CodingGenes, Bases, options);

    private static readonly CodingEffect InFrame = new("T1", 6, "T3", 7, 15, true, "chr1|+|[0]1-6[2]<==>chr2|+|[0]11-19[2]", "atggctTGTGATTAG", "MACD*");

    [Test]
    public void PredictStarFusionCodingEffects_JunctionAtExonEnds_JoinsTheCodingSequences()
    {
        Assert.That(Predict("L", "chr1:6:+", "R", "chr2:11:+"), Is.EqualTo(new[] { InFrame, InFrame with { LeftCdsId = "T2" } }), "equally good isoforms in the order of the annotation");
        Assert.That(Predict("L", "chr1:6:+", "RM", "chr3:29:-")[0], Is.EqualTo(InFrame with { RightCdsId = "T4", Model = "chr1|+|[0]1-6[2]<==>chr3|-|[2]21-29[0]" }));
        Assert.That(Predict("L", "chr1:5:+", "R", "chr2:11:+")[0], Is.EqualTo(InFrame with { LeftCdsEnd = 5, IsInFrame = false, Model = "chr1|+|[0]1-5[1]<==>chr2|+|[0]11-19[2]", FusionCds = "atggcTGTGATTAG", FusionProtein = "MAVI" }));
    }

    [Test]
    public void PredictStarFusionCodingEffects_IncompleteFirstCodon_KeepsTheReadingFrame()
    {
        Assert.That(Predict("S", "chr5:8:+", "S", "chr5:9:+").Single(), Is.EqualTo(new CodingEffect("T5", 8, "T5", 9, 17, true, "chr5|+|[1]1-8[2]<==>chr5|+|[0]9-17[2]", "ggatgtggTGTGATTAG", "MWCD*")));
        Assert.That(Predict("S", "chr5:7:+", "R", "chr2:11:+").Single(), Is.EqualTo(InFrame with { LeftCdsId = "T5", LeftCdsEnd = 7, IsInFrame = false, Model = "chr5|+|[1]1-7[1]<==>chr2|+|[0]11-19[2]", FusionCds = "ggatgtgTGTGATTAG", FusionProtein = "MCVI" }));
    }

    // Of two longest reading frames the later one counts. It begins behind base 3, so the isoform is left out.
    [Test]
    public void PredictStarFusionCodingEffects_TwoLongestReadingFrames_TheLaterOneCounts() => Assert.That(Predict("TIE", "chr8:20:+", "R", "chr2:11:+"), Is.Empty);

    // The isoforms of the first contig count for the identifier, and the contig of the breakpoint is not compared. The symbol leads to the last contig, in the original to a random one (T7 or T6 and T8, depending on PERL_HASH_SEED).
    [TestCase("W^ID_W", "chr6:6:+", "T6 1-6, T8 1-6")]
    [TestCase("W^ID_W", "chr7:8:+", "T6 1-8, T8 1-8")]
    [TestCase("W", "chr7:8:+", "T7 1-6")]
    public void PredictStarFusionCodingEffects_GeneOnTwoContigs_TheIdentifierDecides(string gene, string breakpoint, string expected) =>
        Assert.That(string.Join(", ", Predict(gene, breakpoint, "R", "chr2:11:+").Select(e => $"{e.LeftCdsId} 1-{e.LeftCdsEnd}")), Is.EqualTo(expected));

    // STAR-Fusion writes "chr1:6" for a fusion with spanning fragments only. The original joins both complete coding sequences here (1-15 with 1-15, MAAA*MWCD*).
    [Test]
    public void PredictStarFusionCodingEffects_BreakpointWithoutStrand_HasTheStrandOfItsGene()
    {
        Assert.That(Predict("L", "chr1:6", "R", "chr2:11")[0], Is.EqualTo(InFrame));
        Assert.That(Predict("L", "chr1:6", "RM", "chr3:29")[0].RightCdsId, Is.EqualTo("T4"));
    }

    [TestCase("GONE", "chr1:6:+", "R", "chr2:11:+")]
    [TestCase("L", "chr1:6:+", "GONE", "chr2:11:+")]
    [TestCase("L", "chr1:7:+", "R", "chr2:11:+")]
    [TestCase("L", "chr1:6:+", "R", "chr2:20:+")]
    [TestCase("L", "chr1:x:+", "R", "chr2:11:+")]
    [TestCase("L", "chr1", "R", "chr2:11:+")]
    [TestCase("L", null, "R", "chr2:11:+")]
    [TestCase("L", "chr1:1:+", "R", "chr2:11:+")] // the first base of the CDS: nothing before it
    [TestCase("L", "chr1:6:+", "R", "chr2:19:+")] // the last one: nothing behind it
    public void PredictStarFusionCodingEffects_NoCodingPart_IsEmpty(string left, string? leftBreakpoint, string right, string rightBreakpoint) => Assert.That(Predict(left, leftBreakpoint!, right, rightBreakpoint), Is.Empty);

    // ---- the same calls by the rules of Arriba and AGFusion

    private static OncologyAnalyzer.FusionTranscriptResolution? Resolve(string left, string? leftBreakpoint, string right, string? rightBreakpoint, bool noJunctionReads = false) =>
        OncologyAnalyzer.ResolveFusionTranscripts(CallOf(new Candidate(left, right, 1, 0, 0, NoJunctionReadsIdentified: noJunctionReads, LeftBreakpoint: leftBreakpoint, RightBreakpoint: rightBreakpoint)), CodingGenes, new OncologyAnalyzer.FusionTranscriptOptions(Bases));

    private static string Transcripts(OncologyAnalyzer.FusionTranscriptResolution? resolution) => string.Join(", ", resolution!.Pairs.Select(p => $"{p.FivePrime.TranscriptId}+{p.ThreePrime?.TranscriptId}"));

    // Exons 1-6 of L and 11-19 of R, as in the test of the coding effect. The reverse strand of the 3' part means that the part lies below the breakpoint.
    [TestCase("R", "chr2:11:+", "T1+T3, T2+T3")]
    [TestCase("RM", "chr3:29:-", "T1+T4, T2+T4")]
    [TestCase("RM", "3:29:-", "T1+T4, T2+T4")] // contig names are compared without chr
    public void ResolveFusionTranscripts_CallOfStarFusion_ReadsTheBreakpointsFromTheText(string right, string rightBreakpoint, string expected)
    {
        OncologyAnalyzer.FusionTranscriptResolution? resolution = Resolve("L", "chr1:6:+", right, rightBreakpoint);
        Assert.Multiple(() =>
        {
            Assert.That(Transcripts(resolution), Is.EqualTo(expected));
            Assert.That(resolution!.IsJunctionExact, Is.True);
            Assert.That(resolution.Pairs.Select(p => p.FusionCdna), Is.All.EqualTo("ATGGCTTGTGATTAG"));
        });
    }

    // STAR-Fusion gives no strand to a fusion with spanning fragments only: that of the gene counts, and no frame is given.
    [Test]
    public void ResolveFusionTranscripts_CallWithoutJunctionReads_HasTheStrandOfTheGeneAndNoFrame()
    {
        OncologyAnalyzer.FusionTranscriptResolution? resolution = Resolve("L", "chr1:6", "RM", "chr3:29", noJunctionReads: true);
        Assert.Multiple(() =>
        {
            Assert.That(Transcripts(resolution), Is.EqualTo("T1+T4, T2+T4"));
            Assert.That(resolution!.IsJunctionExact, Is.False);
            Assert.That(resolution.Pairs.Select(p => p.FusionCdna), Is.All.EqualTo("ATGGCTTGTGATTAG"));
            Assert.That(resolution.Pairs.Select(p => p.FrameStatus), Is.All.EqualTo(OncologyAnalyzer.BreakpointFrameStatus.NotPredicted));
        });
    }

    // Here the contig of the breakpoint decides, for the identifier as well as for the symbol.
    [TestCase("W^ID_W", "chr6:6:+", "T6+T3, T8+T3")]
    [TestCase("W^ID_W", "chr7:8:+", "T7+T3")]
    [TestCase("W", "chr6:6:+", "T6+T3, T8+T3")]
    [TestCase("W", "chr7:8:+", "T7+T3")]
    public void ResolveFusionTranscripts_CallWithGeneOnTwoContigs_TheContigDecides(string gene, string breakpoint, string expected) => Assert.That(Transcripts(Resolve(gene, breakpoint, "R", "chr2:11:+")), Is.EqualTo(expected));

    [Test]
    public void ResolveFusionTranscripts_CallWithTheOtherStrandTranscribed_HasNoPairs() => Assert.That(Resolve("L", "chr1:6:-", "R", "chr2:11:+")!.Pairs, Is.Empty);

    [TestCase("GONE", "chr1:6:+", "R", "chr2:11:+")]
    [TestCase("L", "chr1:6:+", "GONE", "chr2:11:+")]
    [TestCase("L", "chr2:6:+", "R", "chr2:11:+")] // no L on chr2
    [TestCase("L", "chr1:x:+", "R", "chr2:11:+")]
    [TestCase("L", "chr1", "R", "chr2:11:+")]
    [TestCase("L", null, "R", "chr2:11:+")]
    [TestCase("L", "chr1:6:+", "R", null)]
    public void ResolveFusionTranscripts_CallWithoutGeneModelOrPosition_IsNull(string left, string? leftBreakpoint, string right, string? rightBreakpoint) => Assert.That(Resolve(left, leftBreakpoint, right, rightBreakpoint), Is.Null);

    [Test]
    public void ResolveFusionTranscripts_CallWithoutAnnotation_Throws() => Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ResolveFusionTranscripts(CallOf(Fusion), null!));

    [Test]
    public void PredictStarFusionCodingEffects_InvalidArguments_Throw()
    {
        Call call = CallOf(new Candidate("L", "R", 1, 0, 0, LeftBreakpoint: "chr1:6:+", RightBreakpoint: "chr2:11:+"));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStarFusionCodingEffects(call, null!, Bases));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStarFusionCodingEffects(call, CodingGenes, null!));
        Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCodingEffects(call, CodingGenes, (c, a, b) => c == "chr1" ? Bases(c, a, b) : null))!.Message, Does.Contain("chr2"));
        Assert.That(Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCodingEffects(call, CodingGenes, (c, a, b) => c == "chr1" ? Bases(c, a, b) : throw new KeyNotFoundException()))!.Message, Does.Contain("chr2"), "IndexedFasta.Fetch");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStarFusionCodingEffects(call, CodingGenes, (_, _, _) => "ACGT"));
        Assert.That(OncologyAnalyzer.PredictStarFusionCodingEffects(call with { Candidate = null }, CodingGenes, Bases)[0], Is.EqualTo(InFrame), "without a candidate the symbols of the call count");
    }

    // The breakpoints lie behind base 6 = amino acid 2 of the left protein and before base 7 = amino acid 3 of the right one.
    [Test]
    public void PredictStarFusionCodingEffects_PfamDomains_AreComparedInBasesUnlessConverted()
    {
        var domains = new Dictionary<string, IReadOnlyList<PfamHit>>(StringComparer.Ordinal)
        {
            ["T1"] = [new PfamHit("Late", 2, 5, "1e-5"), new PfamHit("Early", 1, 2, "0.1"), new PfamHit("Behind", 3, 4, "2")],
            ["T3"] = [new PfamHit("Both", 2, 5, "3"), new PfamHit("Kept", 3, 4, "4"), new PfamHit("Lost", 1, 2, "5")],
            ["T5"] = [new PfamHit("First", 1, 1, "6"), new PfamHit("Second", 2, 2, "7"), new PfamHit("Third", 3, 3, "8")],
        };
        CodingEffect original = Predict("L", "chr1:6:+", "R", "chr2:11:+", new CodingOptions(domains))[0], converted = Predict("L", "chr1:6:+", "R", "chr2:11:+", new CodingOptions(domains, ConvertDomainPositions: true))[0];
        Assert.That((original.LeftDomains, original.RightDomains), Is.EqualTo(("Early|1-2|0.1^Late|2-5|1e-5^Behind|3-4|2", ".")));
        Assert.That((converted.LeftDomains, converted.RightDomains), Is.EqualTo(("Early|1-2|0.1", "Both-PARTIAL|~3-5|3^Kept|3-4|4")));

        // base 5: the second codon of the left part is not complete; bases 8 and 9 lie in the third codon of the right protein, so the fourth is the first complete one
        Assert.That(Predict("L", "chr1:5:+", "R", "chr2:11:+", new CodingOptions(domains, true))[0].LeftDomains, Is.EqualTo("."));
        foreach (int position in new[] { 12, 13, 14 })
        {
            Assert.That(Predict("L", "chr1:6:+", "R", $"chr2:{position}:+", new CodingOptions(domains, true))[0].RightDomains, Is.EqualTo("Both-PARTIAL|~4-5|3"), $"{position}");
        }

        // amino acid 1 of S begins at base 3: base 7 lies in the second codon, base 9 is the start of the third
        Assert.That(Predict("S", "chr5:7:+", "S", "chr5:9:+", new CodingOptions(domains, true)).Select(e => (e.LeftDomains, e.RightDomains)), Is.EqualTo(new[] { ("First|1-1|6", "Third|3-3|8") }));
    }

    [Test]
    public void ReadPfamDomainTable_ReadsTheColumnsOfTheOriginal()
    {
        const string Line = "SH2   PF00017.27  77 T1  -  158  3.8e-42  142.7   0.0   1   1   2.8e-46   4.5e-42  142.4   0.0     1   115     12     126     9   122 0.99 A family";
        IReadOnlyDictionary<string, IReadOnlyList<PfamHit>> domains = OncologyAnalyzer.ReadPfamDomainTable(["# comment", "", Line, "SH2 PF00017.27 77 cut", Line.Replace("SH2", "SH3", StringComparison.Ordinal), Line.Replace(" T1", " T2", StringComparison.Ordinal), "#" + Line]);
        Assert.That(domains["T1"], Is.EqualTo(new[] { new PfamHit("SH2", 12, 126, "2.8e-46"), new PfamHit("SH3", 12, 126, "2.8e-46") }));
        Assert.That(domains.Keys, Is.EquivalentTo(new[] { "T1", "T2" }));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ReadPfamDomainTable(null!));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ReadPfamDomainTable([null!]));
        Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadPfamDomainTable([Line.Replace(" 126 ", " x ", StringComparison.Ordinal)]));
    }

    /// <summary>Expected: <c>parse_pfam</c> of <c>index_pfam_domain_info.pl</c>, executed on the same lines. Perl's <c>split</c> drops empty fields at the end of a line, but keeps the one before leading white space.</summary>
    [Test]
    public void ReadPfamDomainTable_CountsTheColumnsAsPerlDoes()
    {
        const string Columns21 = "SH2 PF00017.27 77 T1 - 158 3.8e-42 142.7 0.0 1 1 2.8e-46 4.5e-42 142.4 0.0 1 115 12 126 9 122", Columns22 = Columns21 + " 0.99";
        string withoutWord = string.Join(' ', Enumerable.Repeat("-", 22));
        IReadOnlyDictionary<string, IReadOnlyList<PfamHit>> domains = OncologyAnalyzer.ReadPfamDomainTable(
            [Columns22, Columns21, Columns21 + " ", Columns21 + " \t  ", " " + Columns21, " " + Columns22.Replace("SH2", "LEAD", StringComparison.Ordinal), withoutWord, Columns22 + "  ", "\t" + Columns21.Replace("T1", "T9", StringComparison.Ordinal) + " \t", "   #" + Columns22]);
        Assert.That(domains.Keys, Is.EquivalentTo(new[] { "T1", "77" }));
        Assert.That(domains["T1"], Is.EqualTo(new[] { new PfamHit("SH2", 12, 126, "2.8e-46"), new PfamHit("SH2", 12, 126, "2.8e-46") }));
        Assert.That(domains["77"], Is.EqualTo(Enumerable.Repeat(new PfamHit("", 115, 12, "1"), 4)));
    }

    #endregion
}
