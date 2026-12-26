using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

// B09 WP116 (R15-16): accuracy of a multiple alignment against a reference alignment (MsaAccuracy) and the BAliBASE scoring programs (BaliScore).
public partial class AlignmentTools
{
    private static double? Finite(double value) => double.IsFinite(value) ? value : null;

    [McpServerTool(Name = "msa_accuracy", Title = "Alignment - Accuracy of an MSA against a reference alignment (SP / Q, TC, modeler, SPFN / SPFP)", ReadOnly = true)]
    [Description("Compares a test multiple alignment with a reference alignment of the same sequences: sum-of-pairs score (= Q score of Edgar 2004 = FastSP SP-Score), modeler score, SPFN and SPFP (Mirarab & Warnow 2011), the total-column score in two definitions (totalColumn: all residues of a reference column are in one test column - BAliBASE, qscore, MUSCLE; exactTotalColumn: the test column holds exactly these residues - FastSP) and the FastSP compression factors, with the underlying counts of residue pairs and columns. Rows are equal-length strings; gap characters - . ~ ?; rows are paired by name when both name lists are given, else by position; residues compare without case. Lower-case letters can be treated as unaligned in the reference (qscore / MUSCLE convention, FastSP -mlr) or in the test alignment (FastSP -ml). A score whose denominator is zero is null. VERIFICATION: hand-computed cases; Q and TC equal MUSCLE 5.1 -qscore on 600 committed cases.")]
    public static MsaAccuracyResultDto MsaAccuracyScores(
        [Description("Rows of the reference alignment (equal length).")] string[] referenceRows,
        [Description("Rows of the alignment to evaluate (equal length; the same sequences).")] string[] testRows,
        [Description("Names of the reference rows (unique); give both name lists or neither.")] string[]? referenceNames = null,
        [Description("Names of the test rows (unique).")] string[]? testNames = null,
        [Description("Lower-case letters of the reference are aligned to nothing.")] bool referenceLowercaseUnaligned = false,
        [Description("Lower-case letters of the test alignment are aligned to nothing.")] bool testLowercaseUnaligned = false,
        CancellationToken cancellationToken = default)
    {
        var r = MsaAccuracy.Compare(referenceRows, testRows, referenceNames, testNames, new MsaAccuracyOptions { ReferenceLowercaseUnaligned = referenceLowercaseUnaligned, TestLowercaseUnaligned = testLowercaseUnaligned }, cancellationToken);
        return new MsaAccuracyResultDto(r.SequenceCount, r.ReferenceLength, r.TestLength, r.SharedHomologies, r.ReferenceHomologies, r.TestHomologies, r.ReferenceAlignedColumns, r.TestAlignedColumns,
            r.ReferenceSingletonColumns, r.TestSingletonColumns, r.ReferenceUnalignedResidues, r.TestUnalignedResidues, r.CorrectColumns, r.ExactlyCorrectColumns,
            Finite(r.SumOfPairs), Finite(r.Modeler), Finite(r.Spfn), Finite(r.Spfp), Finite(r.TotalColumn), Finite(r.ExactTotalColumn), Finite(r.CompressionNaive), Finite(r.Compression));
    }

    [McpServerTool(Name = "bali_score", Title = "Alignment - BAliBASE bali_score 3.01 (SP and TC)", ReadOnly = true)]
    [Description("The BAliBASE scoring program bali_score 3.01 (Thompson, Plewniak & Poch 1999): SP and TC of a test alignment in GCG MSF form against a reference in BAliBASE XML or GCG MSF form, with the program's standard output and error messages. With the core blocks of an XML reference (column score 'coreblock') only those columns count, else the columns with fewer than 20 % gaps (at least one). Sequences are paired by name without case. TC is truncated to whole percents as in the program. VERIFICATION: written after the program's behaviour, checked on hand-computed cases; the byte comparison with the program is pending (hand-off R15-16-msa-scorers).")]
    public static BaliScoreResultDto BaliScoreSumOfPairs(
        [Description("Text of the reference alignment (BAliBASE XML or MSF).")] string reference,
        [Description("Text of the alignment to score (MSF).")] string test,
        [Description("The reference file name the output names.")] string referenceName = "ref_aln",
        [Description("The test file name the output names.")] string testName = "test_aln",
        [Description("The program's -v listing of the test alignment with the column results.")] bool verbose = false,
        CancellationToken cancellationToken = default)
    {
        var r = BaliScore.Score(reference, test, referenceName, testName, verbose, cancellationToken);
        return new BaliScoreResultDto(Finite(r.SumOfPairs), r.TotalColumn, r.CoreBlocks, r.Stdout);
    }

    [McpServerTool(Name = "bali_column_score", Title = "Alignment - BAliBASE bali_score 4.0 (column score of the core blocks)", ReadOnly = true)]
    [Description("The programs of BAliBASE bali_score 4.0 (rv100): the column score CS of the core blocks, which a BAliBASE XML reference gives as BLOCK features of its sequences; the test alignment is MSF or FASTA. mode 'overall' = bali_score, 'reliable' = bali_score_reliable (sequences with a SEQERR feature take no part), 'blocks' = bali_score_block (one line per core block: block, first sequence, start, end, length, percentage of sequences, conservation from Gonnet PAM250 distances, percentage of predicted disorder, block column score). The result carries the program's standard output. VERIFICATION: written after the programs' behaviour, checked on hand-computed cases; the byte comparison with the programs is pending (hand-off R15-16-msa-scorers).")]
    public static BaliColumnScoreResultDto BaliColumnScore(
        [Description("Text of the BAliBASE XML reference alignment.")] string reference,
        [Description("Text of the alignment to score (MSF or FASTA).")] string test,
        [Description("overall, reliable or blocks.")] string mode = "overall",
        [Description("The reference file name the output names.")] string referenceName = "ref_aln",
        [Description("The test file name the output names.")] string testName = "test_aln",
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(mode);
        var program = mode.ToUpperInvariant() switch
        {
            "OVERALL" => BaliColumnScoreMode.Overall,
            "RELIABLE" => BaliColumnScoreMode.Reliable,
            "BLOCKS" => BaliColumnScoreMode.Blocks,
            _ => throw new ArgumentException($"Unknown mode '{mode}'. Supported: overall, reliable, blocks.", nameof(mode)),
        };
        var r = BaliScore.ColumnScore(reference, test, referenceName, testName, program, cancellationToken);
        return new BaliColumnScoreResultDto(r.ColumnScore, [.. r.Blocks], r.Stdout);
    }
}
