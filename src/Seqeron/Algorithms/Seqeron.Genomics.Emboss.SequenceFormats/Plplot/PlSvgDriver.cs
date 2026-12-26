// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/svg.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The SVG driver (<c>svg</c>).</summary>
internal sealed class PlSvgDriver : PlDriver
{
    private const int DefaultX = 720, DefaultY = 540, Dpi = 90;
    private int _canvasX, _canvasY, _indent;
    private PlOut _f = null!;

    public override string DevName => "svg";

    public override void Init(PlStream pls)
    {
        pls.Termin = 0;
        pls.Color = 1;
        pls.Width = 1;
        pls.Bytecnt = 0;
        pls.DevText = true;
        pls.DevUnicode = true;
        pls.Page = 0;
        pls.DevFill0 = true;
        pls.DevFill1 = true;
        pls.PSetpxl((float)(Dpi / 25.4), (float)(Dpi / 25.4));
        if (pls.Xlength <= 0 || pls.Ylength <= 0)
        {
            _canvasX = DefaultX;
            _canvasY = DefaultY;
            pls.PSetphy(0, DefaultX, 0, DefaultY);
        }
        else
        {
            _canvasX = pls.Xlength;
            _canvasY = pls.Ylength;
            pls.PSetphy(0, pls.Xlength, 0, pls.Ylength);
        }

        pls.OpenFile();
        _f = pls.OutFile!;
        _indent = 0;
        Open("document>");
    }

    public override void Bop(PlStream pls)
    {
        pls.Page++;
        Open("svg");
        AttrValue("xmlns", "http://www.w3.org/2000/svg");
        AttrValue("version", "1.1");
        AttrValues("width", $"{(int)((double)_canvasX / Dpi * 2.54)}cm");
        AttrValues("height", $"{(int)((double)_canvasY / Dpi * 2.54)}cm");
        AttrValues("viewBox", $"0 0 {_canvasX} {_canvasY}");
        General(">\n");
        Open("rect");
        AttrValues("x", "0");
        AttrValues("y", "0");
        AttrValues("width", _canvasX.ToString(System.Globalization.CultureInfo.InvariantCulture));
        AttrValues("height", _canvasY.ToString(System.Globalization.CultureInfo.InvariantCulture));
        AttrValue("stroke", "none");
        FillBackgroundColor(pls);
        OpenEnd();
        Open("g");
        AttrValues("transform", $"matrix(1 0 0 -1 0 {_canvasY})");
        General(">\n");
    }

    public override void Line(PlStream pls, int x1a, int y1a, int x2a, int y2a)
    {
        Open("polyline");
        StrokeWidth(pls);
        StrokeColor(pls);
        AttrValue("fill", "none");
        AttrValues("points", $"{x1a},{y1a} {x2a},{y2a}");
        OpenEnd();
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts) => PolyLine(pls, xa, ya, npts, false);

    public override void Eop(PlStream pls)
    {
        Close("g");
        Close("svg");
    }

    public override void Tidy(PlStream pls) => Close("document");

    public override void State(PlStream pls, int op)
    {
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        switch (op)
        {
            case PlStream.PlescFill:
                PolyLine(pls, pls.DevX, pls.DevY, pls.DevNpts, true);
                break;
            case PlStream.PlescHasText:
                ProcStr(pls, text!);
                break;
        }
    }

    private void PolyLine(PlStream pls, short[] xa, short[] ya, int npts, bool fill)
    {
        Open("polyline");
        StrokeWidth(pls);
        StrokeColor(pls);
        if (fill)
            FillColor(pls);
        else
            AttrValue("fill", "none");
        Indent();
        _f.Put("points=\"");
        for (int i = 0; i < npts; i++)
        {
            _f.Put($"{xa[i]},{ya[i]} ");
            if ((i + 1) % 10 == 0)
            {
                _f.Put("\n");
                Indent();
            }
        }

        _f.Put("\"/>\n");
        _indent -= 2;
    }

    private void ProcStr(PlStream pls, PlEscText args)
    {
        short upDown = 0;
        short totalTags = 1;
        short ucs4Len = (short)args.UnicodeLen;
        short lastOffset = 0;
        float[] t = args.Xform;
        int[] ucs4 = args.Unicode;
        if (ucs4Len == 0)
        {
            pls.Stdout.Append("Non unicode string passed to SVG driver, ignoring\n");
            return;
        }

        char esc = pls.Gesc();
        uint fci = pls.Fci;
        double ftHt = 1.5 * pls.ChrHt * Dpi / 25.4;
        Open("g");
        AttrValues("transform", "matrix(" + CFormat.Fixed(t[0], 6) + " " + CFormat.Fixed(t[2], 6) + " " + CFormat.Fixed(-t[1], 6) + " " + CFormat.Fixed(-t[3], 6) + " " + args.X.ToString(System.Globalization.CultureInfo.InvariantCulture) + " " + ((int)(args.Y - 0.3 * ftHt + 0.5)).ToString(System.Globalization.CultureInfo.InvariantCulture) + ")");
        General(">\n");
        Open("text");
        AttrValue("dominant-baseline", "no-change");
        AttrValue("x", "0");
        AttrValue("y", "0");
        FillColor(pls);
        AttrValue("xml:space", "preserve");
        AttrValues("font-size", ((int)ftHt).ToString(System.Globalization.CultureInfo.InvariantCulture));
        if (args.Just < 0.33)
            AttrValue("text-anchor", "start");
        else if (args.Just > 0.66)
            AttrValue("text-anchor", "end");
        else
            AttrValue("text-anchor", "middle");
        _f.Put(">");
        SpecifyFont(fci);
        int i = 0;
        while (i < ucs4Len)
        {
            uint u = (uint)ucs4[i];
            if (u < PlStream.FciMark)
            {
                if (u != (uint)esc)
                {
                    WriteUnicode(u);
                    i++;
                    continue;
                }

                i++;
                if ((uint)ucs4[i] == (uint)esc)
                {
                    WriteUnicode((uint)ucs4[i]);
                    i++;
                    continue;
                }

                if ((uint)ucs4[i] == 'u')
                {
                    totalTags++;
                    upDown++;
                    _f.Put($"<tspan dy=\"{DesiredOffset(upDown, ftHt) - lastOffset}\" font-size=\"{(int)(ftHt * Math.Pow(0.8, Math.Abs(upDown)))}\">");
                    lastOffset = DesiredOffset(upDown, ftHt);
                }

                if ((uint)ucs4[i] == 'd')
                {
                    totalTags++;
                    upDown--;
                    _f.Put($"<tspan dy=\"{DesiredOffset(upDown, ftHt) - lastOffset}\" font-size=\"{(int)(ftHt * Math.Pow(0.8, Math.Abs(upDown)))}\">");
                    lastOffset = DesiredOffset(upDown, ftHt);
                }

                i++;
            }
            else
            {
                SpecifyFont(u);
                totalTags++;
                i++;
            }
        }

        for (i = 0; i < totalTags; i++)
            _f.Put("</tspan>");
        _f.Put("\n");
        Close("text");
        Close("g");
    }

    private void Open(string tag)
    {
        Indent();
        _f.Put("<" + tag + "\n");
        _indent += 2;
    }

    private void OpenEnd()
    {
        Indent();
        _f.Put("/>\n");
        _indent -= 2;
    }

    private void AttrValue(string attribute, string value)
    {
        Indent();
        _f.Put(attribute + "=\"" + value + "\"\n");
    }

    private void AttrValues(string attribute, string value)
    {
        Indent();
        _f.Put(attribute + "=\"" + value + "\"\n");
    }

    private void Close(string tag)
    {
        _indent -= 2;
        Indent();
        _f.Put(tag.Length > 0 ? "</" + tag + ">\n" : "/>\n");
    }

    private void General(string text)
    {
        Indent();
        _f.Put(text);
    }

    private void Indent()
    {
        for (short i = 0; i < _indent; i++)
            _f.Put(" ");
    }

    private void StrokeWidth(PlStream pls)
    {
        Indent();
        _f.Put($"stroke-width=\"{pls.Width}\"\n");
    }

    private void StrokeColor(PlStream pls)
    {
        Indent();
        _f.Put("stroke=\"#" + Hex(pls.CurColor.R) + Hex(pls.CurColor.G) + Hex(pls.CurColor.B) + "\"\n");
    }

    private void FillColor(PlStream pls)
    {
        Indent();
        _f.Put("fill=\"#" + Hex(pls.CurColor.R) + Hex(pls.CurColor.G) + Hex(pls.CurColor.B) + "\"\n");
    }

    private void FillBackgroundColor(PlStream pls)
    {
        Indent();
        _f.Put("fill=\"#" + Hex(pls.Cmap0[0].R) + Hex(pls.Cmap0[0].G) + Hex(pls.Cmap0[0].B) + "\"\n");
    }

    private static string Hex(int val) => val < 16 ? "0" + ((byte)val).ToString("X") : ((byte)val).ToString("X");

    private void WriteUnicode(uint ch) => _f.Put("&#x" + ch.ToString("x") + ";");

    private static short DesiredOffset(short level, double ftHt)
    {
        if (level > 0)
            return (short)(-level * ftHt * Math.Pow(0.6, Math.Abs(level)));
        if (level < 0)
            return (short)(level * ftHt * Math.Pow(0.6, Math.Abs(level)));
        return 0;
    }

    private void SpecifyFont(uint ch)
    {
        _f.Put("<tspan ");
        if ((ch & 0x00F) == 0x000)
            _f.Put("font-family=\"sans-serif\" ");
        else if ((ch & 0x00F) == 0x001)
            _f.Put("font-family=\"serif\" ");
        else if ((ch & 0x00F) == 0x002)
            _f.Put("font-family=\"mono-space\" ");
        else if ((ch & 0x00F) == 0x003)
            _f.Put("font-family=\"cursive\" ");
        else if ((ch & 0x00F) == 0x004)
            _f.Put("font-family=\"sans-serif\" ");
        if ((ch & 0x0F0) == 0x000)
            _f.Put("font-style=\"normal\" ");
        else if ((ch & 0x0F0) == 0x010)
            _f.Put("font-style=\"italic\" ");
        else if ((ch & 0x0F0) == 0x020)
            _f.Put("font-style=\"oblique\" ");
        if ((ch & 0xF00) == 0x000)
            _f.Put("font-weight=\"normal\">");
        else if ((ch & 0xF00) == 0x100)
            _f.Put("font-weight=\"bold\">");
    }
}
