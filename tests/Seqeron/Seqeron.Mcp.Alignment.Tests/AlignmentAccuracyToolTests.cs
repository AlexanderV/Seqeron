using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>msa_accuracy, bali_score, bali_column_score (B09 WP116, R15-16): the tools delegate to MsaAccuracy and BaliScore; the oracle comparisons live in the library tests.</summary>
[TestFixture]
public class AlignmentAccuracyToolTests
{
    private const string Msf = "PileUp\n\n MSF: 5  Type: P  Check: 0 ..\n\n Name: a  Len: 5  Check: 0  Weight: 1.00\n Name: b  Len: 5  Check: 0  Weight: 1.00\n\n//\n\na  ACG.T\nb  AC.GT\n\n";

    [Test]
    public void MsaAccuracy_CountsAndScores_NullForEmptyDenominators()
    {
        var r = AlignmentTools.MsaAccuracyScores(["AC-GT", "ACAGT", "A--GT"], ["ACG-T", "ACAGT", "A-G-T"]);
        var empty = AlignmentTools.MsaAccuracyScores(["A-", "-C"], ["A-", "-C"]);
        Assert.Multiple(() =>
        {
            Assert.That((r.SharedHomologies, r.ReferenceHomologies, r.TestHomologies), Is.EqualTo((8L, 10L, 10L)));
            Assert.That((r.SumOfPairs, r.Modeler, r.TotalColumn, r.ExactTotalColumn), Is.EqualTo(((double?)0.8, (double?)0.8, (double?)0.75, (double?)0.75)));
            Assert.That((empty.SumOfPairs, empty.Modeler, empty.TotalColumn, empty.CompressionNaive), Is.EqualTo(((double?)null, (double?)null, (double?)null, (double?)1.0)));
            Assert.Throws<ArgumentException>(() => AlignmentTools.MsaAccuracyScores(["AC"], ["AG"]));
            Assert.Throws<ArgumentNullException>(() => AlignmentTools.MsaAccuracyScores(null!, ["A"]));
        });
    }

    [Test]
    public void BaliScore_MsfReference_ScoresAndOutput()
    {
        const string reference = "PileUp\n\n MSF: 4  Type: P  Check: 0 ..\n\n Name: a  Len: 4  Check: 0  Weight: 1.00\n Name: b  Len: 4  Check: 0  Weight: 1.00\n\n//\n\na  ACGT\nb  ACGT\n\n";
        var r = AlignmentTools.BaliScoreSumOfPairs(reference, Msf);
        Assert.Multiple(() =>
        {
            Assert.That((r.SumOfPairs, r.TotalColumn, r.CoreBlocks), Is.EqualTo(((double?)0.75, 0.75, false)));
            Assert.That(r.Stdout, Does.EndWith("auto test_aln 0.750 0.750\n"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BaliScoreSumOfPairs("none\n", Msf));
            Assert.Throws<ArgumentNullException>(() => AlignmentTools.BaliScoreSumOfPairs(null!, Msf));
        });
    }

    [Test]
    public void BaliColumnScore_CoreBlockOfAnXmlReference()
    {
        const string block = "<feature-table>\n<feature>\n<ftype>BLOCK</ftype>\n<fstart>1</fstart>\n<fstop>4</fstop>\n<fcolor>0</fcolor>\n<fnote>core</fnote>\n</feature>\n</feature-table>\n<seq-data>ACGT</seq-data>\n</sequence>\n";
        const string reference = "<?xml version=\"1.0\"?>\n<macsim>\n<alignment>\n<sequence>\n<seq-name>a</seq-name>\n" + block + "<sequence>\n<seq-name>b</seq-name>\n" + block + "</alignment>\n</macsim>\n";
        var r = AlignmentTools.BaliColumnScore(reference, Msf);
        var blocks = AlignmentTools.BaliColumnScore(reference, ">a\nACG-T\n>b\nAC-GT\n", "Blocks");
        Assert.Multiple(() =>
        {
            Assert.That(r.ColumnScore, Is.EqualTo(0.75));
            Assert.That(r.Blocks, Has.Length.EqualTo(1));
            Assert.That(blocks.Stdout, Does.EndWith("BCS 0 a 0 3 4 100 1.00 0 0.75\n"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BaliColumnScore(reference, Msf, "all"));
            Assert.Throws<ArgumentNullException>(() => AlignmentTools.BaliColumnScore(reference, Msf, null!));
        });
    }
}
