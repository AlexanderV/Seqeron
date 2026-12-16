using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B09 WP114 (F493, R15-14a): <c>fasta_shuffle_significance</c>. Truth: the installed FASTA 36.3.8i <c>ssearch36 -T 1 -q a.fa b.fa</c> under libfaketime frozen at a whole second (<c>tv_usec</c> 0, seed 1):
/// <c>Lambda= 0.2493;  K=0.2892</c>, <c>s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11</c>; the 372 oracle rows are in the library test (fasta_prss_oracle.jsonl.gz).
/// </summary>
[TestFixture]
public class FastaShuffleSignificanceToolTests
{
    private const string Query = "MKVLAAGIVGLLLAQPSHAEQ";
    private const string Library = "MKVLAGGIVGLLLAEPSHSEQKLLTT";

    [Test]
    public void FastaShuffleSignificance_EqualsSsearch36_ForTheFrozenWholeSecond()
    {
        var r = AlignmentTools.FastaShuffleSignificance(Query, Library);
        Assert.That(r.StatisticsLine, Is.EqualTo("Statistics: (shuffled [500]) MLE statistics: Lambda= 0.2493;  K=0.2892"));
        Assert.That(r.ScoreLine, Is.EqualTo(" s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11"));
        Assert.That((r.Score, r.Shuffles, r.Seed, r.Matrix, r.GapOpen, r.GapExtend), Is.EqualTo((115, 500, 1, "BL50", 10, 2)));
    }

    [Test]
    public void FastaShuffleSignificance_IsReproducible_AndTheSeedChangesTheEstimate()
    {
        var a = AlignmentTools.FastaShuffleSignificance(Query, Library, "BL62", 11, 1, 100, 123456);
        var b = AlignmentTools.FastaShuffleSignificance(Query, Library, "bl62", 11, 1, 100, 123456);
        Assert.That(b, Is.EqualTo(a));
        Assert.That(a.Seed, Is.EqualTo(57921));
        Assert.That(AlignmentTools.FastaShuffleSignificance(Query, Library, "BL62", 11, 1, 100, 7).Lambda, Is.Not.EqualTo(a.Lambda));
    }

    [Test]
    public void FastaShuffleSignificance_RefusesWhatTheProgramDoesDifferently()
    {
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, "MKV"));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, shuffles: 5));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, "BLOSUM45"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, microseconds: 1000000));
    }
}
