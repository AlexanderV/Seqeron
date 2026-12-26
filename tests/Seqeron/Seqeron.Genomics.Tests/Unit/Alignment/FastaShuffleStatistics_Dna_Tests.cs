using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114e2, rows R15-14d2 / R15-14d3): worked examples of the nucleotide PRSS search and the statistics options. Truth: the installed FASTA 36.3.8i
/// <c>ssearch36 -T 1 -q -n [options] q.fa l.fa</c> under libfaketime frozen at <c>2026-01-01 00:00:00.123456</c> (seed 57921); the 21 residues of every protein matrix and the parameters lines were read from the program.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class FastaShuffleStatistics_Dna_Tests
{
    private const string Query = "ACGTACGTTAGCTAGCTAGGATCGATCGATTTAGCGCGATATCGATAGCTAGCT";
    private const string Library = "TTTACGTACGTTAGCTAGCTAGGATCGATCGATTAGCGCGATATCGATAGCTAGCTAAAA";
    private static readonly int Seed = FastaShuffleStatistics.SeedFromMicroseconds(123456);

    private static FastaShuffleStatistics.NucleotideEstimate Run(FastaShuffleStatistics.NucleotideOptions options) =>
        FastaShuffleStatistics.RunNucleotide(Query, Library, options, Seed, Seed);

    private static void AssertPrinted(FastaShuffleStatistics.NucleotideEstimate e, string statistics, string parameters, params string[] scoreLines)
    {
        Assert.That(e.Hits[0].StatisticsLine, Is.EqualTo(statistics));
        Assert.That("Parameters: " + e.Parameters, Is.EqualTo(parameters));
        Assert.That(e.Hits.Select(h => h.ScoreLine), Is.EqualTo(scoreLines));
    }

    private const string Default = "Parameters: +5/-4 matrix (5:-4), open/ext: -12/-4";

    [Test]
    public void BothStrands_AreScoredAndShareOneFit()
    {
        var e = Run(new FastaShuffleStatistics.NucleotideOptions { Shuffles = 100 });
        AssertPrinted(e, "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1835;  K=0.1556", Default,
            " s-w opt: 249  Z-score: 353.2  bits: 68.6 E(1): 7.3e-18", "rev-comp s-w opt:  81  Z-score: 112.9  bits: 24.1 E(1): 0.00018");
        Assert.That(e.Hits.Select(h => h.ReverseStrand), Is.EqualTo(new[] { false, true }));
    }

    [Test]
    public void ForwardOnly_ReverseOnly_AndRna_SelectTheStrands()
    {
        AssertPrinted(Run(new() { Shuffles = 100, Strands = FastaShuffleStatistics.NucleotideStrands.Forward }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1701;  K=0.06049", Default,
            " s-w opt: 249  Z-score: 334.6  bits: 65.2 E(1): 7.9e-17");
        AssertPrinted(Run(new() { Shuffles = 100, Strands = FastaShuffleStatistics.NucleotideStrands.Reverse }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1979;  K=0.1161", Default,
            "rev-comp s-w opt:  81  Z-score: 124.2  bits: 26.2 E(1): 4.1e-05");
        AssertPrinted(Run(new() { Shuffles = 100, Rna = true }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1618;  K= 0.223", Default,
            " s-w opt: 249  Z-score: 308.2  bits: 60.3 E(1): 2.3e-15");
    }

    [Test]
    public void MatchMismatch_RenamesTheMatrix_AndFewShuffles_UseTheMeasuredAltschulGishParameters()
    {
        AssertPrinted(Run(new() { Shuffles = 100, Match = 3, Mismatch = -2 }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.2964;  K=0.1931", "Parameters: DNA matrix (3:-2), open/ext: -12/-4",
            " s-w opt: 143  Z-score: 325.7  bits: 63.5 E(1): 2.5e-16", "rev-comp s-w opt:  45  Z-score: 99.3  bits: 21.6 E(1): 0.001");
        AssertPrinted(Run(new() { Shuffles = 5 }), "Statistics: Altschul/Gish params: n0: 54 Lambda: 0.192 K: 0.177 H: 0.360", Default,
            " s-w opt: 249  Z-score: 374.5  bits: 72.5 E(1): 4.7e-19", "rev-comp s-w opt:  81  Z-score: 123.0  bits: 26.0 E(1): 4.8e-05");
    }

    [Test]
    public void StatisticsFlags_UnscaledMlComposition_ShuffledScan_ShuffledTop_NoStatistics_AndSecondSet()
    {
        AssertPrinted(Run(new() { Shuffles = 100, ZFlag = 0 }), "Statistics: (shuffled [100]) Unscaled statistics: mu= 36.8900  var=39.4524; Lambda= 0.5117", Default,
            " s-w opt: 249  Z-score: 387.7  bits: 75.0 E(1): 8.7e-20", "rev-comp s-w opt:  81  Z-score: 120.2  bits: 25.5 E(1): 6.9e-05");
        var z6 = Run(new() { Shuffles = 100, ZFlag = 6 });
        AssertPrinted(z6, "Statistics: (shuffled [100]) MLE-2 statistics: a0= 16.5810;  a1=-1.2211; a2=0.4002; b1=0.6331\n  ave Lamdba: 0.1835", Default,
            " s-w opt: 249 comp: 9.04101 H: 0.08004  Z-score: 337.3  bits: 65.7 E(1): 5.6e-17", "rev-comp s-w opt:  81 comp: 8.60886 H: 0.08774  Z-score: 112.9  bits: 24.1 E(1): 0.00018");
        Assert.That(z6.Hits[0].Branch, Is.EqualTo(FastaShuffleStatistics.StatisticsBranch.MaximumLikelihoodComposition));
        AssertPrinted(Run(new() { Shuffles = 100, ZFlag = 13 }), "Statistics: Altschul/Gish params: n0: 54 Lambda: 0.192 K: 0.177 H: 0.360", Default,
            " s-w opt: 249  Z-score: 374.5  bits: 72.5 E(1): 4.7e-19", "rev-comp s-w opt:  81  Z-score: 123.0  bits: 26.0 E(1): 4.8e-05");
        AssertPrinted(Run(new() { Shuffles = 100, ZFlag = 24 }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1835;  K=0.1556", Default,
            " s-w opt: 249  Z-score: 353.2  bits: 68.6 E(1): 7.3e-18", "rev-comp s-w opt:  81  Z-score: 112.9  bits: 24.1 E(1): 0.00018");
        var none = Run(new() { Shuffles = 100, ZFlag = -1 });
        AssertPrinted(none, string.Empty, Default, " s-w opt: 249", "rev-comp s-w opt:  81");
        Assert.That(none.Hits[0].Branch, Is.EqualTo(FastaShuffleStatistics.StatisticsBranch.NoStatistics));
        AssertPrinted(Run(new() { Shuffles = 100, ZFlag = 31 }), "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1835;  K=0.1556\n Statistics E2: ", Default,
            " s-w opt: 249  Z-score: 353.2  bits: 68.6 E(1): 7.3e-18 E2():    1", "rev-comp s-w opt:  81  Z-score: 112.9  bits: 24.1 E(1): 0.00018 E2():    1");
    }

    [Test]
    public void ProteinMatrixReadAsNucleotideMatrix_TakesTheFirstSixteenRows_AndKeepsTheDnaGapCosts()
    {
        var expected = new (string Name, string Printed, string Extremes)[]
        {
            ("BL50", "BL50", "13:-5"), ("BL62", "BL62", "9:-4"), ("BL80", "BL80", "9:-5"), ("P250", "PAM250", "12:-6"), ("OPT5", "OPTIMA5", "20:-9"), ("VT200", "VTM200", "12:-6"), ("VT160", "VT160", "13:-7"), ("P120", "PAM120", "9:-7"),
            ("VT120", "VT120", "9:-7"), ("VT80", "VT80", "10:-9"), ("MD40", "MD40", "16:-16"), ("VT40", "VT40", "11:-13"), ("MD20", "MD20", "17:-20"), ("VT20", "VT20", "11:-16"), ("MD10", "MD10", "17:-23"), ("VT10", "VT10", "11:-20"),
        };
        foreach (var (name, printed, extremes) in expected)
            Assert.That(Run(new() { Shuffles = 5, ProteinMatrix = name }).Parameters, Is.EqualTo($"{printed} matrix ({extremes}), open/ext: -12/-4"), name);
        Assert.That(Run(new() { Shuffles = 100, ProteinMatrix = "BL62", ZFlag = 2 }).Hits[0].StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1426;  K= 32.62"));
        // -z 1 with this matrix calls calc_thresh with the Karlin parameters of the matrix, which the program leaves uninitialised (valgrind): refused
        Assert.Throws<NotSupportedException>(() => Run(new() { Shuffles = 100, ProteinMatrix = "BL62" }));
        Assert.That(Run(new() { Shuffles = 5, ProteinMatrix = "BL62", GapOpen = 7 }).Parameters, Is.EqualTo("BL62 matrix (9:-4), open/ext: -7/-4"));
        Assert.That(Run(new() { Shuffles = 5, GapExtend = 2 }).Parameters, Is.EqualTo("+5/-4 matrix (5:-4), open/ext: -12/-2"));
    }

    [Test]
    public void ProteinMatrixExtremes_OfTheNcbiAlphabetTable_EqualTheParametersLineOfTheProgram()
    {
        // ssearch36 -s MATRIX prints (h:l) over the 28 codes of the NCBI alphabet, with the rows of U, O, J derived from C, K, I / L and the measured row of the stop character
        var expected = new (string Name, int High, int Low)[]
        {
            ("BL50", 15, -5), ("BL62", 11, -4), ("BL80", 11, -6), ("P250", 17, -8), ("OPT5", 22, -9), ("VT200", 15, -6), ("VT160", 16, -7), ("P120", 12, -8), ("VT120", 11, -7), ("VT80", 12, -9), ("MD40", 18, -23), ("VT40", 12, -13),
            ("MD20", 18, -29), ("VT20", 12, -16), ("MD10", 18, -34), ("VT10", 12, -20),
        };
        foreach (var (name, high, low) in expected)
        {
            var (_, l, h) = FastaShuffleStatistics.ProteinNcbiTable(FastaBuiltInMatrices.Get(name));
            Assert.That((h, l), Is.EqualTo((high, low)), name);
        }
    }

    [Test]
    public void Reader_AndComplement_FollowTheProgram()
    {
        // nascii: P -> R (6), Q -> Y (7), '-' -> N, lower case = upper case, '*' ';' '>' end the sequence, other characters are skipped
        Assert.That(FastaNucleotideScoring.Encode("ac-gtPQ*AC"), Is.EqualTo(new[] { 1, 2, 16, 3, 4, 6, 7 }));
        Assert.That(FastaNucleotideScoring.Encode("a c\ng 1t"), Is.EqualTo(new[] { 1, 2, 3, 4 }));
        Assert.That(FastaNucleotideScoring.Encode("AC;GT"), Is.EqualTo(new[] { 1, 2 }));
        // the complement of X is the program's code 0 (its complement table is filled for codes 1 .. 16 only), the one of N is N
        Assert.That(FastaNucleotideScoring.ReverseComplement([1, 2, FastaNucleotideScoring.XCode]), Is.EqualTo(new[] { 0, 3, 4 }));
        Assert.That(FastaNucleotideScoring.ReverseComplement([16, 5, 6]), Is.EqualTo(new[] { 7, 1, 16 }));
    }

    [Test]
    public void DefaultMatrix_IsTheMeasuredTable_AndRnaMakesItAsymmetric()
    {
        var dna = FastaNucleotideScoring.Default(false);
        Assert.That((dna.High, dna.Low, dna.Name), Is.EqualTo((5, -4, "+5/-4")));
        Assert.That(dna.Table[1, 1], Is.EqualTo(5));       // A:A
        Assert.That(dna.Table[1, 2], Is.EqualTo(-4));      // A:C
        Assert.That(dna.Table[4, 5], Is.EqualTo(5));       // T:U
        Assert.That(dna.Table[1, 6], Is.EqualTo(2));       // A:R
        Assert.That(dna.Table[1, 16], Is.EqualTo(-1));     // A:N
        Assert.That(dna.Table[1, FastaNucleotideScoring.XCode], Is.EqualTo(-1));
        var rna = FastaNucleotideScoring.Default(true);
        Assert.That(rna.Table.Cast<int>().SequenceEqual(dna.Table.Cast<int>()), Is.False, "the RNA matrix differs from the DNA matrix");
        Assert.That(rna.Table[1, 3], Is.Not.EqualTo(rna.Table[3, 1]), "and is not symmetric");
        var mm = FastaNucleotideScoring.FromMatchMismatch(3, -2, false);
        Assert.That((mm.High, mm.Low, mm.Name), Is.EqualTo((3, -2, "DNA")));
    }

    [Test]
    public void Refusals_AndArgumentChecks()
    {
        Assert.Throws<NotSupportedException>(() => Run(new() { Shuffles = 2, ZFlag = 21 }), "-z 21 .. with -k 1 / 2 reads behind an array (valgrind: invalid read, segmentation fault)");
        Assert.Throws<NotSupportedException>(() => Run(new() { Shuffles = 1, ZFlag = 40 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { Shuffles = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { Window = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { GapOpen = -1 }));
        Assert.Throws<ArgumentException>(() => Run(new() { Match = 3 }), "-r needs both numbers");
        Assert.Throws<ArgumentException>(() => Run(new() { Match = 3, Mismatch = -2, ProteinMatrix = "BL62" }), "one scoring source");
        Assert.Throws<NotSupportedException>(() => Run(new() { ProteinMatrix = "BLOSUM45" }));
        Assert.Throws<ArgumentException>(() => FastaShuffleStatistics.RunNucleotide("", Library, new(), Seed, Seed));
        Assert.Throws<NotSupportedException>(() => Run(new() { Match = 300, Mismatch = -300 }), "scores spanning more than 255: fatal error of the 8-bit kernel");
    }

    [Test]
    public void SecondFlag_SelectsTheStatisticsOfShuffledScores_ForFlag20()
    {
        // -z 20,2 (maximum likelihood) and -z 20,0 (unscaled) take the second flag; outside 1 .. 6 the program takes 2, and 3 is replaced by 2
        string ml = "Statistics: (shuffled [100]) MLE statistics: Lambda= 0.1835;  K=0.1556";
        Assert.That(Run(new() { Shuffles = 100, ZFlag = 20, ZFlag2 = 2 }).Hits[0].StatisticsLine, Is.EqualTo(ml));
        Assert.That(Run(new() { Shuffles = 100, ZFlag = 20, ZFlag2 = 3 }).Hits[0].StatisticsLine, Is.EqualTo(ml));
        Assert.That(Run(new() { Shuffles = 100, ZFlag = 20, ZFlag2 = 9 }).Hits[0].StatisticsLine, Is.EqualTo(ml));
        Assert.That(Run(new() { Shuffles = 100, ZFlag = 20 }).Hits[0].Branch, Is.EqualTo(FastaShuffleStatistics.StatisticsBranch.UnscaledNormal));
    }

    [Test]
    public void EmptyLibrary_IsProcessed_LikeTheProgram()
    {
        // a library that starts with '*' has no residues: the program prints the unscaled statistics (mu 50, var 10) and no hit
        var e = FastaShuffleStatistics.RunNucleotide(Query, "*", new() { Shuffles = 100 }, Seed, Seed);
        Assert.That(e.Hits[0].LibraryLength, Is.EqualTo(0));
    }
}
