namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP116, R15-16): <see cref="BaliScore.Score"/> (bali_score 3.01: SP and TC, Thompson et al. 1999) and <see cref="BaliScore.ColumnScore"/> (bali_score 4.0: CS of the core blocks).
/// The expected scores are counted by hand from the definitions on two sequences; the byte-for-byte comparison with the real programs is the Docker hand-off
/// docs/Validation/review-2026-09/handoff/R15-16-msa-scorers.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class BaliScore_Tests
{
    private const string MsfHeader = "PileUp\n\n MSF: 5  Type: P  Check: 0 ..\n\n Name: a  Len: 5  Check: 0  Weight: 1.00\n Name: b  Len: 5  Check: 0  Weight: 1.00\n\n//\n\n";
    private const string Reference = "PileUp\n\n MSF: 4  Type: P  Check: 0 ..\n\n Name: a  Len: 4  Check: 0  Weight: 1.00\n Name: b  Len: 4  Check: 0  Weight: 1.00\n\n//\n\na  ACGT\nb  ACGT\n\n";

    // test columns A/A, C/C, G/-, -/G, T/T: three of the four reference pairs and three of the four columns of the first sequence are right
    private const string Test = MsfHeader + "a  ACG.T\nb  AC.GT\n\n";

    private static string Xml(string features, string columnScore = "") =>
        "<?xml version=\"1.0\"?>\n<macsim>\n<alignment>\n"
        + Sequence("a", features) + Sequence("b", features)
        + columnScore
        + "</alignment>\n</macsim>\n";

    private static string Sequence(string name, string features) =>
        "<sequence seq-type=\"Protein\">\n<seq-name>" + name + "</seq-name>\n<feature-table>\n" + features + "</feature-table>\n<seq-data>ACGT</seq-data>\n</sequence>\n";

    private const string Block = "<feature>\n<ftype>BLOCK</ftype>\n<fstart>1</fstart>\n<fstop>4</fstop>\n<fcolor>0</fcolor>\n<fnote>core</fnote>\n</feature>\n";

    [Test]
    public void Score_MsfReference_HandCountedSumOfPairsAndColumnScore()
    {
        var r = BaliScore.Score(Reference, Test);
        Assert.Multiple(() =>
        {
            Assert.That((r.SumOfPairs, r.TotalColumn, r.CoreBlocks), Is.EqualTo((0.75, 0.75, false)));
            Assert.That(r.Stdout, Is.EqualTo("Using GCG format reference alignment\n\nComparing test alignment in test_aln\nwith reference alignment in ref_aln\n\n\tSP score= 0.750\n\n\tTC score= 0.750\nauto test_aln 0.750 0.750\n"));
        });
    }

    [Test]
    public void Score_XmlReferenceWithCoreBlocks_CountsOnlyTheCoreColumns()
    {
        // core columns 1, 2 and 4: the wrongly aligned G column does not count
        string xml = Xml("", "<column-score>\n<colsco-name>coreblock</colsco-name>\n<colsco-data>1 1 0 1 </colsco-data>\n</column-score>\n");
        var r = BaliScore.Score(xml, Test);
        Assert.Multiple(() =>
        {
            Assert.That((r.SumOfPairs, r.TotalColumn, r.CoreBlocks), Is.EqualTo((1.0, 1.0, true)));
            Assert.That(r.Stdout, Does.StartWith("Using XML format reference alignment\n").And.Contain("Using core blocks defined in ref_aln\n"));
        });
    }

    [Test]
    public void Score_Verbose_ListsTheTestAlignmentWithTheColumnResults()
    {
        var r = BaliScore.Score(Reference, Test, verbose: true);
        Assert.That(r.Stdout, Does.Contain("                   a   ACG-T\n                   b   AC-GT\n\n\n                       110.1\n"));
    }

    [Test]
    public void ColumnScore_CoreBlock_HandCounted()
    {
        const string fasta = ">a\nACG-T\n>b\nAC-GT\n";
        var overall = BaliScore.ColumnScore(Xml(Block), fasta);
        var blocks = BaliScore.ColumnScore(Xml(Block), Test, mode: BaliColumnScoreMode.Blocks);
        var reliable = BaliScore.ColumnScore(Xml(Block), fasta, mode: BaliColumnScoreMode.Reliable);
        Assert.Multiple(() =>
        {
            Assert.That(overall.ColumnScore, Is.EqualTo(0.75));
            Assert.That(overall.Stdout, Is.EqualTo("\nComparing test alignment in test_aln\nwith reference alignment in ref_aln\n\n\tCS score= 0.750\n"));
            Assert.That(overall.Blocks, Is.EqualTo(new[] { new BaliScoreBlock(0, "a", 0, 3, 4, 100, 1.0, 0, 0.75) }));
            Assert.That(blocks.Stdout, Is.EqualTo("\nComparing test alignment in test_aln\nwith reference alignment in ref_aln\n\nBCS 0 a 0 3 4 100 1.00 0 0.75\n"));
            Assert.That(reliable.Stdout, Does.StartWith("Using XML format reference alignment\n").And.EndWith("\n\tCS score= 0.750\n"));
        });
    }

    [Test]
    public void ColumnScore_SequenceWithSeqerr_TakesNoPartInTheReliableForm()
    {
        const string error = "<feature>\n<ftype>SEQERR</ftype>\n<fstart>1</fstart>\n<fstop>1</fstop>\n</feature>\n";
        string xml = "<?xml version=\"1.0\"?>\n<macsim>\n<alignment>\n" + Sequence("a", Block) + Sequence("b", Block + error) + "</alignment>\n</macsim>\n";
        var r = BaliScore.ColumnScore(xml, Test, mode: BaliColumnScoreMode.Reliable);
        Assert.Multiple(() =>
        {
            Assert.That(r.Blocks, Is.Empty);
            Assert.That(r.ColumnScore, Is.Zero);
        });
    }

    [Test]
    public void Programs_RefuseWhatTheyCannotScore()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Assert.Throws<ArgumentException>(() => BaliScore.Score("no alignment\n", Test))!.Message, Is.EqualTo("Error: no sequences in ref_aln"));
            Assert.That(Assert.Throws<ArgumentException>(() => BaliScore.Score(Reference, "nothing\n"))!.Message, Is.EqualTo("Error: no sequences in test_aln"));
            Assert.That(Assert.Throws<ArgumentException>(() => BaliScore.Score(Reference, Test.Replace("b  AC", "c  AC", StringComparison.Ordinal)))!.Message, Is.EqualTo("Error: sequence b not found in test aln test_aln"));
            Assert.That(Assert.Throws<ArgumentException>(() => BaliScore.ColumnScore(Reference, Test))!.Message, Is.EqualTo("Bad format in reference aln file [ref_aln]"));
            Assert.That(Assert.Throws<ArgumentException>(() => BaliScore.ColumnScore(Xml(Block), ">a\nACGT\n"))!.Message, Is.EqualTo("Error: 2 sequences in ref_aln and 1 in test_aln"));
            Assert.Throws<ArgumentException>(() => BaliScore.ColumnScore("<?xml version=\"1.0\"?>\n<macsim>\n<alignment>", Test));
            Assert.Throws<ArgumentOutOfRangeException>(() => BaliScore.ColumnScore(Xml(Block), Test, mode: (BaliColumnScoreMode)7));
            Assert.Throws<ArgumentNullException>(() => BaliScore.Score(null!, Test));
        });
    }
}
