using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B09 WP114 (F493, R15-14a) and WP114e2 (R15-14d2 / R15-14d3): <c>fasta_shuffle_significance</c>. Truth: the installed FASTA 36.3.8i <c>ssearch36 -T 1 -q a.fa b.fa</c> under libfaketime frozen at a whole second (<c>tv_usec</c> 0, seed 1):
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
        Assert.That(b with { Hits = null }, Is.EqualTo(a with { Hits = null }));
        Assert.That(b.Hits, Is.EqualTo(a.Hits));
        Assert.That(a.Seed, Is.EqualTo(57921));
        Assert.That(AlignmentTools.FastaShuffleSignificance(Query, Library, "BL62", 11, 1, 100, 7).Lambda, Is.Not.EqualTo(a.Lambda));
    }

    [Test]
    public void FastaShuffleSignificance_RefusesWhatTheProgramDoesDifferently()
    {
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, shuffles: 1, zStatistics: 21), "-z 21 with -k 1 reads behind an array in the program (valgrind: invalid read)");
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

    private const string DnaQuery = "ACGTACGTTAGCTAGCTAGGATCGATCGATTTAGCGCGATATCGATAGCTAGCT";
    private const string DnaLibrary = "TTTACGTACGTTAGCTAGCTAGGATCGATCGATTAGCGCGATATCGATAGCTAGCTAAAA";

    [Test]
    public void FastaShuffleSignificance_Nucleotide_EqualsSsearch36Dash_n_ForTheFrozenClock()
    {
        // ssearch36 -T 1 -q -n -k 100 q.fa l.fa under libfaketime 2026-01-01 00:00:00.123456
        var r = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, nucleotide: true);
        Assert.That(r.Nucleotide, Is.True);
        Assert.That(r.StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1835;  K=0.1556"));
        Assert.That(r.ParametersLine, Is.EqualTo("Parameters: +5/-4 matrix (5:-4), open/ext: -12/-4"));
        Assert.That((r.Matrix, r.GapOpen, r.GapExtend, r.Score), Is.EqualTo(("+5/-4", 12, 4, 249)));
        Assert.That(r.Hits!.Select(h => (h.Strand, h.Score, h.ScoreLine)), Is.EqualTo(new[]
        {
            ("forward", 249, " s-w opt: 249  Z-score: 353.2  bits: 68.6 E(1): 7.3e-18"),
            ("reverse", 81, "rev-comp s-w opt:  81  Z-score: 112.9  bits: 24.1 E(1): 0.00018"),
        }));
    }

    [Test]
    public void FastaShuffleSignificance_Nucleotide_OptionsStrandsMatricesAndStatisticsFlags()
    {
        var fwd = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, nucleotide: true, strands: "forward");
        Assert.That(fwd.StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1701;  K=0.06049"));
        Assert.That(fwd.Hits, Has.Length.EqualTo(1));
        var rev = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, nucleotide: true, strands: "reverse");
        Assert.That(rev.Hits![0].Strand, Is.EqualTo("reverse"));
        Assert.That(rev.ScoreLine, Is.EqualTo("rev-comp s-w opt:  81  Z-score: 124.2  bits: 26.2 E(1): 4.1e-05"));
        var mm = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, nucleotide: true, matchScore: 3, mismatchScore: -2);
        Assert.That(mm.ParametersLine, Is.EqualTo("Parameters: DNA matrix (3:-2), open/ext: -12/-4"));
        var bl62 = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, "BL62", shuffles: 100, microseconds: 123456, zStatistics: 2, nucleotide: true);
        Assert.That(bl62.StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1426;  K= 32.62"));
        var z6 = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, zStatistics: 6, nucleotide: true);
        Assert.That(z6.Branch, Is.EqualTo("MaximumLikelihoodComposition"));
        Assert.That(z6.StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE-2 statistics: a0= 16.5810;  a1=-1.2211; a2=0.4002; b1=0.6331\n  ave Lamdba: 0.1835"));
        Assert.That(z6.Composition, Is.EqualTo(9.04101).Within(1e-5));
        Assert.That(z6.Entropy, Is.EqualTo(0.08004).Within(1e-5));
        var none = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, zStatistics: -1, nucleotide: true);
        Assert.That((none.Branch, none.StatisticsLine, none.ScoreLine), Is.EqualTo(("NoStatistics", string.Empty, " s-w opt: 249")));
        var second = AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, shuffles: 100, microseconds: 123456, zStatistics: 31, nucleotide: true);
        Assert.That(second.StatisticsLine, Does.EndWith("\n Statistics E2: "));
        Assert.That(second.ScoreLine, Does.EndWith(" E2():    1"));
    }

    [Test]
    public void FastaShuffleSignificance_Nucleotide_RefusesBadArguments_AndKeepsTheProteinPathUnchanged()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, nucleotide: true, strands: "both,reverse"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(DnaQuery, DnaLibrary, nucleotide: true, matchScore: 3), "-r needs both numbers");
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, rna: true), "the nucleotide options need nucleotide = true");
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, strands: "forward"));
        var protein = AlignmentTools.FastaShuffleSignificance(Query, Library);
        Assert.That((protein.Nucleotide, protein.ParametersLine, protein.Hits!.Length), Is.EqualTo((false, (string?)null, 1)));
    }
}
