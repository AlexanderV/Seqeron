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
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, zStatistics: 6));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, zStatistics: 11));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, "BL62", 1, 1, zStatistics: 3), "gap pair without Altschul/Gish parameters (valgrind: uninitialised memory)");
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, "BLOSUM45"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, microseconds: 1000000));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, shuffleWindow: -1));
    }

    [Test]
    public void FastaShuffleSignificance_OtherBranches_AreReported()
    {
        // WP114e: fewer than 10 shuffles and -z 3 give the Altschul/Gish parameters, -z 0 the unscaled normal statistics, a library below 10 residues falls back to unscaled normal statistics
        var few = AlignmentTools.FastaShuffleSignificance(Query, Library, shuffles: 5);
        Assert.That((few.Branch, few.StatisticsLine), Is.EqualTo(("AltschulGish", few.StatisticsLine)));
        Assert.That(few.StatisticsLine, Does.StartWith("Statistics: Altschul/Gish params: n0: 21 Lambda:"));
        var z3 = AlignmentTools.FastaShuffleSignificance(Query, Library, zStatistics: 3);
        Assert.That(z3.StatisticsLine, Is.EqualTo(few.StatisticsLine));
        var z0 = AlignmentTools.FastaShuffleSignificance(Query, Library, zStatistics: 0);
        Assert.That((z0.Branch, z0.ZStatistics), Is.EqualTo(("UnscaledNormal", 0)));
        Assert.That(z0.StatisticsLine, Does.StartWith("Statistics: (shuffled [500]) Unscaled statistics: mu="));
        var windowed = AlignmentTools.FastaShuffleSignificance(Query, Library, shuffleWindow: 5);
        Assert.That(windowed.StatisticsLine, Does.StartWith("Statistics: (shuffled [500], win: 5)"));
        Assert.That(windowed.ShuffleWindow, Is.EqualTo(5));
    }
}
