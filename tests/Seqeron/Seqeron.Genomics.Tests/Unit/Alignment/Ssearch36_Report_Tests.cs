using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114g, R15-14f / R15-14l): the printed report of <c>ssearch36</c>; known answers measured from the installed program (<c>ssearch36 -T 1 -m 8 query.fa library.fa</c> under the frozen clock, microseconds 0)
/// and the refusals (the program dies, never ends, or the path is not ported).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class Ssearch36_Report_Tests
{
    private const string Query = ">query\nMKVLAAGIVGLLLAQPSHAEQ\n";
    private const string Library = ">library\nMKVLAGGIVGLLLAEPSHSEQKLLTT\n";

    private static Ssearch36Result Run(string query, string library, params string[] options)
    {
        var argv = new List<string> { "ssearch36", "-T", "1" };
        argv.AddRange(options);
        argv.Add("query.fa");
        argv.Add("library.fa");
        return Ssearch36Report.Run(new Ssearch36Request { Argv = argv, Files = new Dictionary<string, string> { ["query.fa"] = query, ["library.fa"] = library }, Microseconds = 0 });
    }

    [Test]
    public void Tabular_PrintsTheLineOfTheProgram()
    {
        var r = Run(Query, Library, "-m", "8");
        Assert.That(r.StdOut, Is.EqualTo("query\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t5.6e-11\t43.2\n"));
        Assert.That((r.StdErr, r.ExitCode), Is.EqualTo(("", 0)));
    }

    [Test]
    public void FastaTabularWithCode_PrintsTheCodeColumn()
    {
        var r = Run(Query, Library, "-m", "9c", "-E", "1000");
        Assert.That(r.StdOut, Does.Contain("The best scores are:"));
        Assert.That(r.StdOut, Does.Contain("\t=21\n"));
        Assert.That(r.StdOut, Does.EndWith("\nFunction used was SSEARCH [36.3.8i Nov, 2022]\n"));
    }

    [Test]
    public void CoordinateComment_OffsetsTheLibraryCoordinates_OfTheFirstPieceOnly()
    {
        // the @C:n comment of a title is read by the library reader (agetlib): the coordinates of the alignment start at n
        var plain = Run(Query, Library, "-m", "8");
        var shifted = Run(Query, ">library @C:100\nMKVLAGGIVGLLLAEPSHSEQKLLTT\n", "-m", "8");
        Assert.That(plain.StdOut, Does.Contain("\t1\t21\t1\t21\t"));
        Assert.That(shifted.StdOut, Does.Contain("\t1\t21\t100\t120\t"));
    }

    [Test]
    public void NarrowLine_IsRefused_BecauseTheProgramWritesBeforeItsBuffer()
    {
        Assert.Throws<NotSupportedException>(() => Run(Query, Library, "-w", "8"));
    }

    // known answers measured from ssearch36 36.3.8i (B09 WP114n, row R15-14f): HTML, lav, BLAST, output files, the -m F warning
    [Test]
    public void Lav_PrintsTheLavHeaderAndTheAlignment()
    {
        var r = Run(Query, Library, "-m", "11");
        Assert.That(r.StdOut, Does.StartWith("# ssearch36 -T 1 -m 11 query.fa library.fa\n#:lav\n\nd {\n   \"ssearch36 -T 1 -m 11 query.fa library.fa\"\n}\ns {\n   \"query\" 1 21 \n   \"library\" 1 26\n}\nh {\n   \"query - 21 aa\"\n   \"library\"\n}\n s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11\n"));
    }

    [Test]
    public void Html_WrapsTheReportInPreAndAlignMarkers()
    {
        var r = Run(Query, Library, "-m", "6");
        Assert.That(r.StdOut, Does.StartWith("# ssearch36 -T 1 -m 6 query.fa library.fa\n<pre>\nSSEARCH performs a Smith-Waterman search\n"));
        Assert.That(r.StdOut, Does.Contain("<!-- ALIGN_START \"library\" -->\n"));
        Assert.That(r.StdOut, Does.Contain("<font color=\"darkred\">E(1): 5.6e-11</font>"));
    }

    [Test]
    public void BlastReport_PrintsTheBlastBlocks()
    {
        var r = Run(Query, Library, "-m", "BB", "-E", "1000");
        Assert.That(r.StdOut, Does.StartWith("SSEARCH 36.3.8i Nov, 2022\n\nReference: T. F. Smith and M. S. Waterman"));
        Assert.That(r.StdOut, Does.Contain("Query= query\nLength=21\n"));
        Assert.That(r.StdOut, Does.Contain("\nLambda      K     H\n  0.209   0.107   0.335\n"));
        Assert.That(r.StdOut, Does.EndWith("Matrix: BL50\nGap Penalties: Existence: -10, Extension: -2\n"));
    }

    [Test]
    public void OutputFile_OfMinusM_F_IsReturned_AndAMissingFileNameIsAWarning()
    {
        var file = Run(Query, Library, "-m", "F9c out.txt", "-E", "1000");
        Assert.That(file.OutputFiles, Does.ContainKey("out.txt"));
        Assert.That(file.OutputFiles["out.txt"], Does.StartWith("# ssearch36 -T 1 -m \"F9c out.txt\" -E 1000 query.fa library.fa\nSSEARCH performs a Smith-Waterman search\n"));
        Assert.That(file.StdOut, Does.Contain("library                                            (  26)  115 43.2 5.6e-11\n"));
        var none = Run(Query, Library, "-m", "F");
        Assert.That(none.StdErr, Is.EqualTo("*** Warning [doinit.c:803] -m F missing file name: F\n"));
        Assert.That(none.OutputFiles, Is.Empty);
        Assert.That(none.StdOut, Does.StartWith("# ssearch36 -T 1 -m F query.fa library.fa\nSSEARCH performs a Smith-Waterman search\n"));
    }

    [Test]
    public void StatisticsMethod6_PrintsTheWarningOncePerThresholdCall()
    {
        // E1_to_s does not know method 6: it prints the warning and returns 999; min() evaluates its first argument a second time when it is the smaller one (the hit scores 115 < 999: once, then the preload pass of -m 8C and showbest)
        var r = Run(Query, Library, "-z", "6", "-E", "1000", "-m", "8C");
        Assert.That(r.StdErr, Is.EqualTo("*** Warning [scaleswn.c:2828] statistics method: 6 not yet supported ***\n*** Warning [scaleswn.c:2828] statistics method: 6 not yet supported ***\n"));
    }

    [Test]
    public void MatrixName_WithAnOffset_PrintsTheKarlinMessage_AndAMissingFileFallsBackToBl50WithTwoWarnings()
    {
        var offset = Run(Query, Library, "-s", "BL50+2", "-m", "8");
        Assert.That(offset.StdErr, Is.EqualTo(" (karlin lambda) non-negative expected score: 0.862\n"));
        Assert.That(offset.StdOut, Is.EqualTo("query\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t1.2e-08\t35.4\n"));
        var missing = Run(Query, Library, "-s", "nonexist.mat", "-m", "8");
        Assert.That(missing.StdErr, Is.EqualTo("*** Warning [apam.c:88] - cannot open scoring matrix file nonexist.mat\n"));
        Assert.That(missing.StdOut, Is.EqualTo("*** Warning [apam.c:87] - cannot open scoring matrix file nonexist.mat\nquery\tlibrary\t85.71\t21\t3\t0\t1\t21\t1\t21\t5.6e-11\t43.2\n"));
    }

    [Test]
    public void HyphenInAProteinQuery_StopsWithValidateParams_RcOne()
    {
        var r = Run(">query\nMKVLA-AGIVGLL\n", Library, "-m", "8");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.StdOut, Is.Empty);
        Assert.That(r.StdErr, Is.EqualTo(" *** ERROR [initfa.c:2920] (validate_params) - aa0[5] = -[45 > 28] out of range\n *** ERROR [comp_lib9.c:926] - validate_params() failed:\n --  ssearch36 -T 1 -m 8 query.fa library.fa\n"));
    }

    [Test]
    public void LibrarySubset_ComesFromTheNameOfTheLibraryFile()
    {
        var argv = new List<string> { "ssearch36", "-T", "1", "-m", "8", "query.fa", "library.fa:5-20" };
        var r = Ssearch36Report.Run(new Ssearch36Request { Argv = argv, Files = new Dictionary<string, string> { ["query.fa"] = Query, ["library.fa"] = Library }, Microseconds = 0 });
        Assert.That(r.StdOut, Is.EqualTo("query\tlibrary\t81.25\t16\t3\t0\t5\t20\t5\t20\t1.3e-08\t34.6\n"));
    }

    [Test]
    public void ShowMoreThanTheLibraryHas_InSummaryFormats_IsRefused_BecauseTheProgramReadsBehindItsList()
    {
        Assert.Throws<NotSupportedException>(() => Run(Query, Library, "-m", "8C", "-b", "=4"));
        Assert.DoesNotThrow(() => Run(Query, Library, "-m", "0", "-b", "=4"));
    }

    [Test]
    public void LowerCaseWithExtendedAlphabet_IsRefused_UpperCaseIsNot()
    {
        Assert.Throws<NotSupportedException>(() => Run(Query, ">library\nMKVLAGGIVGLLLAEPSHSEQKLLtt\n", "-S"));
        Assert.DoesNotThrow(() => Run(Query, Library, "-S"));
        Assert.DoesNotThrow(() => Run(Query, ">library\nMKVLAGGIVGLLLAEPSHSEQKLLtt\n"));
    }

    [Test]
    public void ReaderLengthWithoutRoomForTheOverlap_IsRefused_OnlyWhenASequenceNeedsAContinuation()
    {
        string longLibrary = ">library\n" + new string('A', 120) + "MKVLAGGIVGLLLAEPSHSEQKLLTT" + new string('G', 120) + "\n";
        Assert.Throws<NotSupportedException>(() => Run(Query, longLibrary, "-N", "160"));
        Assert.DoesNotThrow(() => Run(Query, Library, "-N", "100"));
        Assert.DoesNotThrow(() => Run(Query, longLibrary, "-N", "200"));
    }

    [Test]
    public void ArgvIsPrinted_ForTheSummaryFormats()
    {
        var r = Run(Query, Library, "-m", "9c", "-E", "1000");
        Assert.That(r.StdOut, Does.StartWith("# ssearch36 -T 1 -m 9c -E 1000 query.fa library.fa\n"));
    }
}
