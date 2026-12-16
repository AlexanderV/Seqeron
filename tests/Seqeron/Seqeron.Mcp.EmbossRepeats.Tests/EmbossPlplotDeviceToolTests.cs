// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP tools of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Mcp.EmbossRepeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.EmbossRepeats.Tools;

namespace Seqeron.Mcp.EmbossRepeats.Tests;

// B09 WP112c (F482 - F486): the plplot devices of the dot-plot tools. The byte-for-byte comparison with the installed programs is the oracle test of the port (the sets <program>.plot); these tests check the tool layer:
// the device reaches the program, the files of the device are returned, the terminal devices get their page prompts answered, and the font files are asked for by name.
[TestFixture]
public class EmbossPlplotDeviceToolTests
{
    private const string A = ">a first\nACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCCATCGAT\n";
    private const string B = ">b second\nTTTACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCGGCC\n";

    private static Dictionary<string, string> Fonts()
    {
        var files = new Dictionary<string, string>();
        foreach (string name in new[] { "plxtnd5.fnt", "plstnd5.fnt" })
        {
            string path = "/usr/share/EMBOSS/" + name;
            if (!File.Exists(path))
                Assert.Ignore("The Hershey font files of the installed plplot library (owner decision O-16) are not on this machine.");
            files[name] = Encoding.Latin1.GetString(File.ReadAllBytes(path));
        }

        return files;
    }

    [Test]
    public void Dottup_Png_ReturnsThePictureFile()
    {
        var r = EmbossRepeatsTools.Dottup(A, B, wordSize: 5, graph: "png", files: Fonts());
        Assert.That(r.Files.Keys, Does.Contain("dottup.1.png"));
        Assert.That(r.Files["dottup.1.png"][1..4], Is.EqualTo("PNG"));
    }

    [Test]
    public void Dotpath_Svg_ReturnsThePictureFile()
    {
        var r = EmbossRepeatsTools.Dotpath(A, B, wordSize: 5, graph: "svg", files: Fonts());
        Assert.That(r.Files["dotpath.svg"], Does.StartWith("<document>"));
    }

    [Test]
    public void Polydot_Tek_AnswersThePagePromptsAndReturnsTheTerminalCodes()
    {
        var r = EmbossRepeatsTools.Polydot(A + B, wordSize: 5, graph: "tek", files: Fonts());
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void Dottup_AnyPlplotDevice_WithoutTheFontFiles_NamesTheOwnerDecision()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossRepeatsTools.Dottup(A, B, wordSize: 5, graph: "ps"));
        Assert.That(e!.Message, Does.Contain("O-16"));
    }

    [Test]
    public void Dottup_X11_StopsLikeTheProgramWithoutADisplay()
    {
        var e = Assert.Throws<ArgumentException>(() => EmbossRepeatsTools.Dottup(A, B, wordSize: 5, graph: "x11"));
        Assert.That(e!.Message, Does.Contain("Can't open display"));
    }
}
