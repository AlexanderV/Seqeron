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

    [TestCase("-w", "8", TestName = "NarrowLine")]
    [TestCase("-m", "6", TestName = "Html")]
    [TestCase("-m", "11", TestName = "Lav")]
    [TestCase("-m", "BB", TestName = "BlastReport")]
    public void NotPortedOrFatalOptions_AreRefused(string option, string value)
    {
        Assert.Throws<NotSupportedException>(() => Run(Query, Library, option, value));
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
