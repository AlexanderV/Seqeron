// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Emboss.SequenceFormats;
using Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112c (F482 - F486): the plplot output devices of the graph programs (-graph / -xygraph / -plot). The byte-for-byte comparison with the installed programs is the oracle test
/// (<see cref="EmbossPrograms_Oracle_Tests"/>, the sets &lt;program&gt;.plot); these are the checks that can be done by hand: the number format of the PDF driver, the image and file formats of the gd driver, the escape
/// sequences of the Tektronix drivers, the refusals (undefined behaviour of the reference) and the messages of the programs.
/// </summary>
[TestFixture]
public class EmbossPlplotDevices_Tests
{
    private static readonly DateTime Clock = new(2001, 9, 9, 1, 46, 40, DateTimeKind.Utc);

    private const string FontDirectory = "/usr/share/EMBOSS";

    private static Dictionary<string, string> WithFonts(Dictionary<string, string> files)
    {
        foreach (string name in new[] { "plxtnd5.fnt", "plstnd5.fnt" })
        {
            string path = Path.Combine(FontDirectory, name);
            if (!File.Exists(path))
                Assert.Ignore("The Hershey font files of the installed plplot library (owner decision O-16) are not on this machine.");
            files[name] = Encoding.Latin1.GetString(File.ReadAllBytes(path));
        }

        return files;
    }

    private static Dictionary<string, string> DotFiles() => new()
    {
        ["a.fa"] = ">a\nACGTACGTTGCAACGTTGCAAGCTAGCTAGGATCCATCGATCGATTTACGCGATATCGCGATAGC\n",
        ["b.fa"] = ">b\nGCTAGCTAGGATCCATCGATCGATTTACGCGATATCGCGATAGCACGTACGTTGCAACGTTGCAA\n",
    };

    private static EmbossRunResult Dottup(string device, string? stdin = null, string? display = null, bool fonts = true, params string[] more)
    {
        var args = new List<string> { "-asequence", "a.fa", "-bsequence", "b.fa", "-wordsize", "6", "-graph", device };
        args.AddRange(more);
        var files = DotFiles();
        if (fonts)
            WithFonts(files);
        return EmbossAnyProgramRunner.Run("dottup", args, files, new EmbossRunEnvironment(Clock, null, null) { Stdin = stdin, Display = display });
    }

    [TestCase(0f, "0")]
    [TestCase(1f, "1")]
    [TestCase(-1f, "-1")]
    [TestCase(0.5f, "0.5")]
    [TestCase(-2.25f, "-2.25")]
    [TestCase(100f, "100")]
    [TestCase(0.001f, "0.001")]
    [TestCase(40000f, "32767")]
    [TestCase(-40000f, "-32767")]
    public void PdfDriver_FormatsRealsLikeHpdfFToA(float value, string expected)
        => Assert.That(PlPdfDriver.Real(value), Is.EqualTo(expected));

    [Test]
    public void GdImage_HorizontalLine_SetsExactlyTheRunOfPixels()
    {
        var image = new GdImage(10, 5);
        int white = image.ColorAllocate(255, 255, 255);
        int red = image.ColorAllocate(255, 0, 0);
        Assert.That(white, Is.EqualTo(0), "the first colour allocated is the background");
        image.Line(2, 3, 7, 3, red);
        for (int x = 0; x < 10; x++)
            Assert.That(image.GetPixel(x, 3), Is.EqualTo(x is >= 2 and <= 7 ? red : white), $"pixel {x},3");
        Assert.That(image.GetPixel(4, 2), Is.EqualTo(white));
    }

    [Test]
    public void GdImage_Png_HasTheChunksOfLibpngInOrder()
    {
        var image = new GdImage(640, 480);          // more than 16384 bytes of rows: libpng keeps the window of the compression
        image.ColorAllocate(255, 255, 255);
        int c = image.ColorAllocate(0, 0, 255);
        image.Line(0, 0, 639, 479, c);
        byte[] png = image.ToPng(9);
        Assert.That(png.Take(8).ToArray(), Is.EqualTo(new byte[] { 0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A }));
        var chunks = new List<string>();
        int p = 8;
        while (p < png.Length)
        {
            int len = (png[p] << 24) | (png[p + 1] << 16) | (png[p + 2] << 8) | png[p + 3];
            chunks.Add(Encoding.ASCII.GetString(png, p + 4, 4));
            p += 12 + len;
        }

        Assert.That(p, Is.EqualTo(png.Length));
        Assert.That(chunks, Is.EqualTo(new[] { "IHDR", "PLTE", "pHYs", "IDAT", "IEND" }));
    }

    [Test]
    public void GdImage_Gif_IsGif87aWithATrailer()
    {
        var image = new GdImage(20, 20);
        image.ColorAllocate(255, 255, 255);
        int c = image.ColorAllocate(0, 0, 0);
        image.Line(1, 1, 18, 18, c);
        byte[] gif = image.ToGif();
        Assert.That(Encoding.ASCII.GetString(gif, 0, 6), Is.EqualTo("GIF87a"));
        Assert.That(gif[^1], Is.EqualTo((byte)0x3B));
    }

    [Test]
    public void Programs_WithAPlplotDevice_NeedTheHersheyFontFiles()
    {
        // the font files are third-party data (owner decision O-16): a run without them says so instead of drawing something else
        var e = Assert.Throws<NotSupportedException>(() => Dottup("png", fonts: false));
        Assert.That(e!.Message, Does.Contain("O-16"));
    }

    [Test]
    public void X11_WithoutADisplay_StopsLikeTheReference()
    {
        var r = Dottup("x11", fonts: false);
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Can't open display\n"));
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void X11_WithADisplay_DrawsNothingAndWritesNothing()
    {
        var r = Dottup("xwindows", display: ":0");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Stderr, Is.Empty);
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void Png_WritesTheFamilyFileAndReportsIt()
    {
        var r = Dottup("png");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Is.EqualTo("Created dottup.1.png\n"));
        Assert.That(r.Files.Keys, Is.EqualTo(new[] { "dottup.1.png" }));
        Assert.That(r.Files["dottup.1.png"][1..4], Is.EqualTo("PNG"));
    }

    [Test]
    public void Gif_WritesTheFamilyFile()
    {
        var r = Dottup("gif");
        Assert.That(r.Files["dottup.1.gif"], Does.StartWith("GIF87a"));
    }

    [Test]
    public void Pdf_IsAnUncompressedHaruDocument()
    {
        var r = Dottup("pdf");
        string pdf = r.Files["dottup.pdf"];
        Assert.That(pdf, Does.StartWith("%PDF-1.3\n"));
        Assert.That(pdf, Does.Contain("Haru Free PDF Library 2.3.0"));
        Assert.That(pdf, Does.Contain("/Root 1 0 R"));
        Assert.That(pdf, Does.EndWith("%%EOF\n"));
    }

    [Test]
    public void Postscript_AliasesGiveTheSameFile()
    {
        var ps = Dottup("ps");
        var alias = Dottup("postscript");
        Assert.That(alias.Files["dottup.ps"], Is.EqualTo(ps.Files["dottup.ps"]));
        Assert.That(ps.Files["dottup.ps"], Does.StartWith("%!PS-Adobe-2.0 EPSF-2.0"));
        Assert.That(Dottup("colourps").Files["dottup.ps"], Is.EqualTo(Dottup("cps").Files["dottup.ps"]));
    }

    [Test]
    public void Tek_WritesTheTerminalCodesToTheStandardOutput_AndWaitsForALineFeed()
    {
        var r = Dottup("tek", stdin: "\n\n\n");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Files, Is.Empty);
        // after the page: alpha mode, bell, vector mode, then the screen is cleared
        Assert.That(r.Stdout, Does.Contain("\u001f\u0007\u001d"));
        Assert.That(r.Stdout, Does.EndWith("\u001b\f").Or.Contain("\u001b\f"));
    }

    [Test]
    public void Tek_QuitKey_AbortsTheProgram()
    {
        var r = Dottup("tekt", stdin: "Q\n");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.Contain("Program aborted"));
    }

    [Test]
    public void Tek_EndOfInput_IsRefused_BecauseTheReferenceLoopsWithoutEnd()
    {
        WithFonts([]); // outside Assert.Throws: an Ignore thrown inside it would count as a failure
        Assert.Throws<InvalidOperationException>(() => Dottup("xterm", stdin: ""));
    }

    [Test]
    public void Tek_LocateMode_WithAnEmptyReportLine_IsRefused()
    {
        WithFonts([]); // outside Assert.Throws: an Ignore thrown inside it would count as a failure
        Assert.Throws<InvalidOperationException>(() => Dottup("tek", stdin: "L\naO_LE\n\u001b\n\n\n"));
    }

    [Test]
    public void Tek_LocateMode_ReportsThePositionOfTheCursor()
    {
        var r = Dottup("tek", stdin: "LaO_LE\n\u001b\n\n\n");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Does.Contain("\u001b\u001a"), "the GIN mode is entered");
    }

    [Test]
    public void Plotcon_WithAFileDevice_ReportsTheFileOnce()
    {
        var files = WithFonts(new Dictionary<string, string> { ["in.fa"] = ">a\nACDEFGHIKLMNPQRSTVWYACDEFGHIK\n>b\nACDEFGHIKLMNPQRSTVWYACDEFGHIK\n>c\nACDEFGHIRLMNPQRSTVWYACDEFGHIK\n" });
        var r = EmbossAnyProgramRunner.Run("plotcon", ["-sequences", "in.fa", "-winsize", "4", "-graph", "png"], files, new EmbossRunEnvironment(Clock, null, null));
        Assert.That(r.Stdout, Is.EqualTo("Created plotcon.1.png\n"));
    }
}
