// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/xwin.c; LGPL): what a program observes of the <c>xwin</c> device (the window itself is not drawn).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144, S1186 // the port keeps the control flow and the typing of the C sources
namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>
/// The window device (<c>x11</c>, <c>xwindows</c>): the program opens the display at the start of the graph (<c>XOpenDisplay</c>; <c>Can't open display</c> and <c>exit(1)</c> when it fails), draws in a window and waits for the key that advances the page. A program writes nothing
/// of it on its output streams: the drawing is not kept, the waits for the keys end (see <see cref="EmbossRunEnvironment.Display"/>).
/// </summary>
internal sealed class PlXwinDriver : PlDriver
{
    public override string DevName => "xwin";

    public override void Init(PlStream pls)
    {
        if (string.IsNullOrEmpty(pls.Display))
            pls.ExitProcess("Can't open display\n");
        pls.Termin = 1;
        pls.Color = 1;
        pls.DevFill0 = true;
        pls.DevFill1 = true;
        pls.Graphx = 1;
        int w = pls.Xlength > 0 ? pls.Xlength : 1440, h = pls.Ylength > 0 ? pls.Ylength : 900;
        pls.PSetpxl(3.1496f, 3.1496f);
        pls.PSetphy(0, w - 1, 0, h - 1);
    }

    public override void Line(PlStream pls, int x1, int y1, int x2, int y2)
    {
    }

    public override void Polyline(PlStream pls, short[] x, short[] y, int n)
    {
    }

    public override void Eop(PlStream pls)
    {
    }

    public override void Bop(PlStream pls) => pls.Page++;

    public override void Tidy(PlStream pls)
    {
    }

    public override void State(PlStream pls, int op)
    {
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
    }
}
