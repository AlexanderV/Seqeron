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

    // WP114f (R15-14e): a library of several sequences. Truth: ssearch36 36.3.8i, `ssearch36 -T 1 -q [-n] -k 100 ... query.fa library.fa` under libfaketime frozen at a whole second (seed 1);
    // the 3000 and more oracle rows per group are in the library tests (FastaShuffleStatistics_Library_Oracle_Tests).
    private const string LibQuery = "RVRRTWHGTSYGERLFDVCYPRYGYATDCC";

    private static readonly string[] LibNames = ["lib0 sample", "lib1 sample", "lib2 sample", "lib3 sample", "lib4 sample", "lib5 sample", "lib6 sample", "lib7 sample", "lib8 sample", "lib9 sample", "lib10 sample", "lib11 sample"];

    private static readonly string[] LibResidues =
    [
        "IYARMRWHTILSADRKQVDKMITLADWEPELPDAAHHCSPPQDWHKMDL",
        "AQEFIEACRSGVHRTHFQPEPQHAKWLAHGPYWECFHRKAYMLPDDDHWIAYNNYRFWSWFPGFLIY",
        "HGVHPSYDQCEECTKIPKQYSLTGDFISVYYDKHHADKQRICCGLNTWFDNFRMTW",
        "WCASNRTWHGTSYGERLFDVCYPRYGYATLCAYDSDLMFDDRVNCFMNDSDQASWAYPPWAYDDDE",
        "QMPWRRRVDTTALYDSAIESYSKANLFYHTGMRSIMPKHQHHPIWMHFFSNCDKGER",
        "KHQPTSMYRMDCKYCKWNLWAFPRHAKIFCEREVNDHHSKGASVCGIKNVTTYGPIDQPFRRHAPVWTMRMHEEHIPDLVMKANT",
        "CRMVQKSAHDQCGVMFSFTTRSWDIRTVLVGTTVK",
        "PYHLFVTKWSHQVETAYPAVCTPVWESDGDVRQPKISSFMQSTMEHQYAKFACHFIALMNIYSE",
        "WETYKRTWHGTSYGERLFDVCYPRYGYATHTQAPQTYGVHVHTHVYWFINGMYMHHHEFIFDKPEQQVFHPAEHWNNETMTHDSEACVYTWSFHGEHGGLEWCFRDEMPRQT",
        "QHYNACHGQRNNPHYGETAMDPWYHTWMKKEGPFMVNQGPHGDMLSEANYCIKLMHPWGVDPTSHEPWAE",
        "IKRPTCHPAEKKKMVVTQTWERDVYCPGPSGSVYYCQS",
        "LTPYLNTLSKVLLAAIWCGQPCMPCWMDIQSKICTERFIYECYQREHCNTFENRFQRYKWQNTFLFISETLTYNKKYW",
    ];

    private static string LibFasta(string[] names, string[] residues) => string.Concat(names.Select((n, i) => ">" + n + "\n" + residues[i] + "\n"));

    [Test]
    public void FastaShuffleSignificance_LibraryOfSeveralSequences_EqualsSsearch36()
    {
        var r = AlignmentTools.FastaShuffleSignificance(LibQuery, LibFasta(LibNames, LibResidues), shuffles: 100, histogram: true);
        Assert.That(r.Library, Is.Not.Null);
        var lib = r.Library!;
        Assert.That(r.StatisticsLine, Is.EqualTo("Statistics: (shuffled [100]) MLE statistics: Lambda= 0.2698;  K=0.5698"));
        Assert.That((r.Score, r.QueryLength, r.LibraryLength, r.Branch), Is.EqualTo((191, 30, 66, "MaximumLikelihood")));
        Assert.That(lib.Block, Does.Contain("      777 residues in    12 sequences"));
        Assert.That(lib.Block, Does.Contain(" statistics sampled from 12 (12) to 100 sequences"));
        Assert.That((lib.SampledFrom, lib.SampledOf, lib.SampledTo, lib.ListEntries, lib.ECutoff, lib.Listed), Is.EqualTo((12L, 12, 100L, 12L, 10.0, 11)));
        var names = lib.Hits.Take(4).Select(h => h.Name).ToArray();
        Assert.That(names, Is.EqualTo(new[] { "lib3 sample", "lib8 sample", "lib11 sample", "lib0 sample" }));
        Assert.That(lib.Hits[0].ScoreLine, Is.EqualTo(" s-w opt: 191  Z-score: 392.5  bits: 75.2 E(12): 5.6e-19"));
        Assert.That(lib.Hits[1].ScoreLine, Is.EqualTo(" s-w opt: 185  Z-score: 375.8  bits: 72.8 E(12): 4.8e-18"));
        Assert.That(lib.Hits[2].ScoreLine, Is.EqualTo(" s-w opt:  35  Z-score: 63.0  bits: 14.4 E(12):  1.2"));
        Assert.That(lib.Hits.Select(h => h.Length).Take(3), Is.EqualTo(new[] { 66, 112, 78 }));
        Assert.That(r.Hits, Is.Null, "the per-strand list of the single pair is not part of a library result");
    }

    [Test]
    public void FastaShuffleSignificance_LibraryOptions_RangeDatabaseSizeAndECutoff()
    {
        var r = AlignmentTools.FastaShuffleSignificance(LibQuery, LibFasta(LibNames, LibResidues), shuffles: 100, zStatistics: 21, range: "30-80", databaseSize: 500, eCutoff: 3);
        var lib = r.Library!;
        Assert.That(lib.Block, Does.Contain(" statistics sampled from 10 (10) to 100 sequences"));
        Assert.That((lib.ListEntries, lib.ECutoff, lib.Listed), Is.EqualTo((500L, 3.0, 1)));
        Assert.That(lib.Hits[0].Name, Is.EqualTo("lib3 sample"));
        Assert.That(lib.Hits[0].Listed, Is.True);
        Assert.That(lib.Hits[0].ScoreLine, Does.StartWith(" s-w opt: 191  Z-score: 392.5  bits: 75.2 E(500): 2.3e-17"));
        Assert.That(lib.Hits.All(h => h.Length is >= 30 and <= 80), Is.True, "-M 30-80 scores only the library sequences of that length");
    }

    [Test]
    public void FastaShuffleSignificance_NucleotideLibrary_ScoresBothStrands()
    {
        const string q = "CTTGTCTCCAAGTACCCATTTAGTAGACAAATCGTTCCAT";
        string fasta = string.Concat(
            ">d0\nACCAATTCGCTGGTTGTTGAACTATACGACCGGGGCACACTGCACTCAGTTCCCATTTAGAGGATCCTAGCCTAGCTACGCGTTTGCGCA\n",
            ">d1\nCAGGCTGTCCCATACATCAAGCGGTTCCCCTCAAATTATCCGGACTCGGTAAGGGCAGCGAGTAAATATTTTACAATACGTTTCTTGTCAATCTGCTGCTTTGTACGC\n",
            ">d2\nTCACAGTTACCTCCAAGTACCCATTTAGTAGACAAATCGTTCGGCGAAGGCCCGTCTTTTTGCTGACCAGGAAATTTCACAGCTGAGCCTAGCTTCCTAAATCCATTTGCGCGGGAAACACGGGACATG\n",
            ">d3\nTCAACGGTCCTAGCCAGCAGTTCTAGACAGTCTGAGCGATCCTCCGTGACTCGGCATACACGGACCTTTCCGCTTCTTGATCAGTGCCCTCTAAGTCTCTAAGCTGTGTTAGAGGTACGAGCCCGAGCCCTTCAGGACCGAGTAAAC\n",
            ">d4\nTTGTAGCGTTTCTCATCAGTCCAGGGGCATCCCACCCACATAACCAACCACCTATGGGTATATTCAAGTGCGGGTGTGAAGATGCCGGTAGTCAGTATCGCATGGTCATCCACCCGACTCGTCGCGTCGGCGAACG\n",
            ">d5\nTCTAGGCCAACTCTCCTTGCGAACGATTTGTCTACTAAATGGGTACTTGGTACAACTATAAGACGTGTTAGGATGTGGGCGGCCAGCAGACGCAAACGCCGCCACGTGGCTTGACGGCGTCATTCCTATTA\n",
            ">d6\nTCAAAGCAATATGTTTGCGCGACCTGGGTAGAACCTGTGCTGCGGTTCGCCCACGTTGCGAAGACCACTTTGCTCAGTTCGTTGCAGGGGTAGCCCAGCCCGAAATCCTTGTACCCTTCTTGACCAAGAATGTTGATAGCGTAGATTTTTG\n",
            ">d7\nATCAGCTGGTCTTGCGGGGTAAGAATTGTGTCGACCACGTTTACATTCTCCGCACCAGTCATGAGACTTTGAGTGAACATTGTAGAGGGCACCAGCTCAAGTAGTTTGATGCGCACTTCAATGACCGACCTCCGTGACC\n"
        );
        var r = AlignmentTools.FastaShuffleSignificance(q, fasta, shuffles: 100, nucleotide: true, eCutoff: 5);
        var lib = r.Library!;
        Assert.That(r.ParametersLine, Is.EqualTo("Parameters: +5/-4 matrix (5:-4), open/ext: -12/-4"));
        Assert.That(lib.Hits[0].Name, Is.EqualTo("d2"));
        Assert.That(lib.Hits[0].ScoreLine, Is.EqualTo(" s-w opt: 162  Z-score: 242.4  bits: 48.8 E(8): 8.6e-11"));
        Assert.That((lib.Listed, lib.Hits[2].Name, lib.Hits[2].ScoreLine), Is.EqualTo((4, "d0", " s-w opt:  58  Z-score: 81.2  bits: 18.4 E(8): 0.12")));
        Assert.That(lib.Hits[1], Has.Property("Strand").EqualTo("reverse"));
        Assert.That(lib.Hits[1].Name, Is.EqualTo("d5"));
    }

    [Test]
    public void FastaShuffleSignificance_LibraryOptions_RequireAFastaLibrary()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, eCutoff: 3));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, Library, histogram: true));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(Query, ">only\nACGT\n", nucleotide: false, strands: "forward"));
    }

    private const string ReportQuery = ">query\nMKVLAAGIVGLLLAQPSHAEQ\n";
    private const string ReportLibrary = ">library\nMKVLAGGIVGLLLAEPSHSEQKLLTT\n";

    [Test]
    public void FastaShuffleSignificance_ReportOptions_ReturnThePrintedReportOfSsearch36()
    {
        // B09 WP114g (R15-14f): `ssearch36 -T 1 -m 8 query.fa library.fa` under the frozen clock printed exactly this line (microseconds 0)
        var tab = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8");
        Assert.That(tab.Report, Is.EqualTo("query\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t5.6e-11\t43.2\n"));
        Assert.That((tab.ReportErrors, tab.ReportExitCode), Is.EqualTo(("", 0)));

        var summary = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 9c -E 1000");
        Assert.That(summary.Report, Does.StartWith("# ssearch36 -T 1 -m 9c -E 1000 query.fa library.fa\nSSEARCH performs a Smith-Waterman search\n version 36.3.8i Nov, 2022\n"));
        Assert.That(summary.Report, Does.Contain("Statistics: (shuffled [500]) MLE statistics: Lambda= 0.2493;  K=0.2892\n"));
        Assert.That(summary.Report, Does.Contain("library                                                      (  26)  115 43.2 5.6e-11\t0.857 1.000  115   21    1   21    1   21    1   21    1   26   0   0   0\t=21\n"));
    }

    [Test]
    public void FastaShuffleSignificance_ReportOptions_AreSplitLikeACommandLine_AndRefuseWhatTheProgramDoesNot()
    {
        var quoted = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8 -E \"10 0.1\"");
        Assert.That(quoted.Report, Does.StartWith("query\tlibrary\t"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8 -E \"10"));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-w 8"), "-w below 22 writes before its buffer (the program aborts)");
    }

    [Test]
    public void FastaShuffleSignificance_ReportOptions_NowGiveLavHtmlBlastAndOutputFiles()
    {
        // WP114n: formats of the program that used to be refused
        var lav = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 11");
        Assert.That(lav.Report, Does.Contain("#:lav\n\nd {\n"));
        Assert.That(lav.Report, Does.Contain(" s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11\n"));
        var html = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 6");
        Assert.That(html.Report, Does.Contain("<!-- ALIGN_START \"library\" -->"));
        var blast = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m BB -E 1000");
        Assert.That(blast.Report, Does.Contain("Query= query\nLength=21\n"));
        var files = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m \"F9c out.txt\" -E 1000");
        Assert.That(files.ReportFiles, Is.Not.Null);
        Assert.That(files.ReportFiles!["out.txt"], Does.StartWith("# ssearch36 -T 1 -m \"F9c out.txt\" -E 1000 query.fa library.fa\nSSEARCH performs a Smith-Waterman search\n"));
        Assert.That(tabOnly("-m 8").ReportFiles, Is.Null);

        FastaShuffleSignificanceResult tabOnly(string options) => AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: options);
    }

    [Test]
    public void FastaShuffleSignificance_ReportOptions_ReadSubsetsAndLibraryTypes()
    {
        var subset = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8", librarySubset: "5-20");
        Assert.That(subset.Report, Does.StartWith("query\tlibrary\t81.25\t16\t3\t0\t5\t20\t5\t20\t"));
        var qsubset = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8", querySubset: "5-20");
        Assert.That(qsubset.Report, Does.StartWith("query\tlibrary\t"));
        const string pir = "ENTRY           P00001      #type complete\nTITLE           library\nORGANISM        #formal_name Homo sapiens\nSEQUENCE\n                  5        10        15        20        25        30\n      1 M K V L A G G I V G L L L A E P S H S E Q K L L T T\n///\n";
        var typed = AlignmentTools.FastaShuffleSignificance(ReportQuery, pir, reportOptions: "-m 8", libraryType: 2);
        Assert.That(typed.Report, Does.StartWith("query\tP00001\t85.71\t21\t3\t0\t1\t21\t1\t21\t"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m 8", libraryType: 10));
    }

    // B09 WP114o (rows R15-14f / R15-14l): -S with lower-case residues, two outputs naming one file, a library subset behind the end of a sequence; values measured from ssearch36 36.3.8i
    [Test]
    public void FastaShuffleSignificance_ReportOptions_ExtendedAlphabetSameFileAndSubsetBehindTheEnd()
    {
        var lower = AlignmentTools.FastaShuffleSignificance(ReportQuery, ">library\nMKVLAGGIVGLLLAEPSHSEQKLLtt\n", reportOptions: "-S -m 8");
        Assert.That(lower.Report, Is.EqualTo("query\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t6.4e-11\t43.0\n"));
        var same = AlignmentTools.FastaShuffleSignificance(ReportQuery, ReportLibrary, reportOptions: "-m \"F8C f.txt\" -m \"F8 f.txt\"");
        Assert.That(same.ReportFiles!["f.txt"], Has.Length.EqualTo(404));   // 413 with the program name /usr/bin/ssearch36 of the oracle runs
        Assert.That(same.ReportFiles["f.txt"], Does.StartWith("query\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t5.6e-11\t43.2\n\0\0\0"));
        const string library = ">library\nMKVLAGGIVGLLLAEPSHSEQKLLTT\n>short\nMKVLAAG\n>third\nMKVLAGGIVGLLLAEPSHSEQKLLTTGGGG\n";
        var behind = AlignmentTools.FastaShuffleSignificance(ReportQuery, library, reportOptions: "-m 8", librarySubset: "10-");
        Assert.That(behind.Report, Is.EqualTo("query\tlibrary\t83.33\t12\t2\t0\t10\t21\t10\t21\t1.1e-06\t29.3\nquery\tthird\t83.33\t12\t2\t0\t10\t21\t10\t21\t1.3e-06\t29.3\n"));
        Assert.Throws<NotSupportedException>(() => AlignmentTools.FastaShuffleSignificance(ReportQuery, ">short\nMKV\n>short2\nMKVLA\n>third\nMKVLAGGIVGLLLAEPSHSEQKLLTTGGGG\n", reportOptions: "-m 8", librarySubset: "10-"), "the program writes before its buffer (valgrind: invalid write)");
    }
}
