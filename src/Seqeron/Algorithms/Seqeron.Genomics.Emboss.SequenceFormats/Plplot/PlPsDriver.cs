// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/ps.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450 // the port keeps the control flow and the typing of the C sources
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The devices of the library by name (<c>plsdev</c>: a device name is matched to the start of the name of a driver; the table of EMBOSS has the exact names).</summary>
internal static class PlDrivers
{
    /// <summary>The driver of the device <paramref name="name"/> (<c>ps</c>, <c>psc</c>, ...); null for a device that is not ported.</summary>
    public static PlDriver? Create(string name) => name switch
    {
        "ps" => new PlPsDriver(false),
        "psc" => new PlPsDriver(true),
        "svg" => new PlSvgDriver(),
        "plmeta" => new PlMetaDriver(),
        "pdf" => new PlPdfDriver(),
        "xwin" => new PlXwinDriver(),
        "png" => new PlGdDriver(false),
        "gif" => new PlGdDriver(true),
        "tekt" or "tek4107t" or "xterm" => new PlTekDriver(name),
        "hp7470" or "hp7580" or "lj_hpgl" => new PlHpglDriver(name),
        _ => null,
    };
}

/// <summary>The PostScript driver (<c>ps</c>: monochrome, <c>psc</c>: colour; the options text, color and hrshsym keep their defaults).</summary>
internal sealed class PlPsDriver(bool colour) : PlDriver
{
    private const int LineLength = 78, Enlarge = 5, XSize = 540, YSize = 720, XOffset = 32, YOffset = 32, MinWidth = 1, MaxWidth = 30, DefWidth = 3;
    private const int XpsSize = Enlarge * XSize, YpsSize = Enlarge * YSize, Psx = XpsSize - 1, Psy = YpsSize - 1;
    private const int Orientation = 3;
    private const double Pi = 3.1415926535897932384;

    // PSDev
    private int _xold = PlStream.PlUndefined, _yold = PlStream.PlUndefined;
    private int _xmin, _xmax, _ymin, _ymax, _llx, _lly, _urx, _ury, _ptcnt;

    public override string DevName => colour ? "psc" : "ps";

    private static string Fmt(double v, int d) => CFormat.Fixed(v, d);

    private static double Trm(double a) => Math.Abs(a) < 5.0e-4 ? 0.0 : a;

    private static string Ctime(DateTime t)
        => t.ToString("ddd MMM ", CultureInfo.InvariantCulture) + t.Day.ToString(CultureInfo.InvariantCulture).PadLeft(2) + t.ToString(" HH:mm:ss yyyy", CultureInfo.InvariantCulture);

    public override void Init(PlStream pls)
    {
        pls.Color = colour ? 1 : 0;
        float pxlx = (float)(YpsSize / 256.0);
        float pxly = (float)(XpsSize / 192.0);
        pls.DevText = true;
        pls.DevUnicode = true;
        pls.DevHrshsym = true;
        pls.DevFill0 = true;
        pls.FamInit();
        pls.OpenFile();
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        pls.PSetpxl(pxlx, pxly);
        _llx = XpsSize;
        _lly = YpsSize;
        _urx = 0;
        _ury = 0;
        _ptcnt = 0;
        _xmin = 0;
        _ymin = 0;
        _xmax = Psy;
        _ymax = Psx;
        pls.PSetphy(_xmin, _xmax, _ymin, _ymax);
        var o = pls.OutFile!;
        o.Put("%!PS-Adobe-2.0 EPSF-2.0\n");
        o.Put("%%BoundingBox:         \n");
        o.Put(new string('%', 27) + "\n");
        o.Put("%%Title: PLplot Graph\n");
        o.Put("%%Creator: PLplot Version " + PlStream.Version + "\n");
        o.Put("%%CreationDate: " + Ctime(pls.Now) + "\n");
        o.Put("%%Pages: (atend)\n");
        o.Put("%%EndComments\n\n");
        o.Put("/PSSave save def\n");
        o.Put("/PSDict 200 dict def\n");
        o.Put("PSDict begin\n");
        o.Put("/@restore /restore load def\n");
        o.Put("/restore\n");
        o.Put("   {vmstatus pop\n");
        o.Put("    dup @VMused lt {pop @VMused} if\n");
        o.Put("    exch pop exch @restore /@VMused exch def\n");
        o.Put("   } def\n");
        o.Put("/@pri\n");
        o.Put("   {\n");
        o.Put("    ( ) print\n");
        o.Put("    (                                       ) cvs print\n");
        o.Put("   } def\n");
        o.Put("/@copies\n");
        o.Put("   {\n");
        o.Put("    /#copies exch def\n");
        o.Put("   } def\n");
        o.Put("/@start\n");
        o.Put("   {\n");
        o.Put("    vmstatus pop /@VMused exch def pop\n");
        o.Put("   } def\n");
        o.Put("/@end\n");
        o.Put("   {flush\n");
        o.Put("    end\n");
        o.Put("    PSSave restore\n");
        o.Put("   } def\n");
        o.Put("/bop\n");
        o.Put("   {\n");
        o.Put("    /SaveImage save def\n");
        o.Put("   } def\n");
        o.Put("/eop\n");
        o.Put("   {\n");
        o.Put("    showpage\n");
        o.Put("    SaveImage restore\n");
        o.Put("   } def\n");
        o.Put("/@line\n");
        o.Put("   {0 setlinecap\n");
        o.Put("    0 setlinejoin\n");
        o.Put("    1 setmiterlimit\n");
        o.Put("   } def\n");
        o.Put("/@hsize   {/hs exch def} def\n");
        o.Put("/@vsize   {/vs exch def} def\n");
        o.Put("/@hoffset {/ho exch def} def\n");
        o.Put("/@voffset {/vo exch def} def\n");
        o.Put($"/lw {(pls.Width < MinWidth ? DefWidth : pls.Width > MaxWidth ? MaxWidth : pls.Width)} def\n");
        o.Put("/@SetPlot\n");
        o.Put("   {\n");
        o.Put("    ho vo translate\n");
        o.Put("    XScale YScale scale\n");
        o.Put("    lw setlinewidth\n");
        o.Put("   } def\n");
        o.Put("/XScale\n");
        o.Put($"   {{hs {YpsSize} div}} def\n");
        o.Put("/YScale\n");
        o.Put($"   {{vs {XpsSize} div}} def\n");
        o.Put("/M {moveto} def\n");
        o.Put("/D {lineto} def\n");
        o.Put("/A {0.5 0 360 arc} def\n");
        o.Put("/S {stroke} def\n");
        o.Put("/Z {stroke newpath} def\n");
        o.Put("/F {fill} def\n");
        o.Put("/C {setrgbcolor} def\n");
        o.Put("/G {setgray} def\n");
        o.Put("/W {setlinewidth} def\n");
        o.Put("/SF {selectfont} def\n");
        o.Put("/R {rotate} def\n");
        o.Put("/SW {stringwidth 2 index mul exch 2 index mul exch rmoveto pop} bind def\n");
        const int xmin = -XOffset * Enlarge, ymin = -XOffset * Enlarge, xmax = Psx + XOffset * Enlarge, ymax = Psy + XOffset * Enlarge;
        o.Put($"/B {{Z {xmin} {ymin} M {xmin} {ymax} D {xmax} {ymax} D {xmax} {ymin} D {xmin} {ymin} closepath}} def\n");
        o.Put("/CL {newpath M D D D closepath clip} def\n");
        o.Put("end\n\n");
        o.Put("PSDict begin\n");
        o.Put("@start\n");
        o.Put("1 @copies\n");
        o.Put("@line\n");
        o.Put($"{YSize} @hsize\n");
        o.Put($"{XSize} @vsize\n");
        o.Put($"{YOffset} @hoffset\n");
        o.Put($"{XOffset} @voffset\n");
        o.Put("@SetPlot\n\n");
    }

    public override void Line(PlStream pls, int x1a, int y1a, int x2a, int y2a)
    {
        int xx1 = x1a, yy1 = y1a, xx2 = x2a, yy2 = y2a;
        PlStream.RotPhy(Orientation, _xmin, _ymin, _xmax, _ymax, ref xx1, ref yy1);
        PlStream.RotPhy(Orientation, _xmin, _ymin, _xmax, _ymax, ref xx2, ref yy2);
        var o = pls.OutFile!;
        string outbuf;
        if (xx1 == _xold && yy1 == _yold && _ptcnt < 40)
        {
            if (pls.Linepos + 12 > LineLength)
            {
                o.Put((byte)'\n');
                pls.Linepos = 0;
            }
            else
            {
                o.Put((byte)' ');
            }

            outbuf = $"{xx2} {yy2} D";
            _ptcnt++;
            pls.Linepos += 12;
        }
        else
        {
            o.Put(" Z\n");
            pls.Linepos = 0;
            outbuf = xx1 == xx2 && yy1 == yy2 ? $"{xx1} {yy1} A" : $"{xx1} {yy1} M {xx2} {yy2} D";
            _llx = Math.Min(_llx, xx1);
            _lly = Math.Min(_lly, yy1);
            _urx = Math.Max(_urx, xx1);
            _ury = Math.Max(_ury, yy1);
            _ptcnt = 1;
            pls.Linepos += 24;
        }

        _llx = Math.Min(_llx, xx2);
        _lly = Math.Min(_lly, yy2);
        _urx = Math.Max(_urx, xx2);
        _ury = Math.Max(_ury, yy2);
        o.Put(outbuf);
        pls.Bytecnt += 1 + outbuf.Length;
        _xold = xx2;
        _yold = yy2;
    }

    public override void Eop(PlStream pls) => pls.OutFile!.Put(" S\neop\n");

    public override void Bop(PlStream pls)
    {
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        if (pls.Termin == 0)
            pls.GetFam();
        pls.Page++;
        var o = pls.OutFile!;
        o.Put(pls.Family != 0 ? $"%%Page: {pls.Page} 1\n" : $"%%Page: {pls.Page} {pls.Page}\n");
        o.Put("bop\n");
        if (pls.Color != 0 && (pls.Cmap0[0].R != 0xFF || pls.Cmap0[0].G != 0xFF || pls.Cmap0[0].B != 0xFF))
        {
            float r = pls.Cmap0[0].R / 255.0f, g = pls.Cmap0[0].G / 255.0f, b = pls.Cmap0[0].B / 255.0f;
            o.Put($"B {Fmt(r, 4)} {Fmt(g, 4)} {Fmt(b, 4)} C F\n");
        }

        pls.Linepos = 0;
        State(pls, PlStream.PlStateColor0);
        State(pls, PlStream.PlStateWidth);
    }

    public override void Tidy(PlStream pls)
    {
        var o = pls.OutFile!;
        o.Put("\n%%Trailer\n");
        _llx /= Enlarge;
        _lly /= Enlarge;
        _urx /= Enlarge;
        _ury /= Enlarge;
        _llx += XOffset;
        _lly += YOffset;
        _urx += XOffset;
        _ury += YOffset;
        _urx += 1;
        _ury += 1;
        o.Put(pls.Family != 0 ? "%%Pages: 1\n" : $"%%Pages: {pls.Page}\n");
        o.Put("@end\n");
        o.Rewind();
        o.Put("%!PS-Adobe-2.0 EPSF-2.0\n");
        o.Put($"%%BoundingBox: {_llx} {_lly} {_urx} {_ury}\n");
    }

    public override void State(PlStream pls, int op)
    {
        var o = pls.OutFile!;
        switch (op)
        {
            case PlStream.PlStateWidth:
            {
                int width = pls.Width < MinWidth ? DefWidth : pls.Width > MaxWidth ? MaxWidth : pls.Width;
                o.Put($" S\n{width} W");
                _xold = PlStream.PlUndefined;
                _yold = PlStream.PlUndefined;
                break;
            }

            case PlStream.PlStateColor0:
            case PlStream.PlStateColor1:
                if (op == PlStream.PlStateColor0 && pls.Color == 0)
                {
                    o.Put(" S\n" + Fmt(pls.Icol0 != 0 ? 0.0 : 1.0, 4) + " G");
                    break;
                }

                if (pls.Color != 0)
                {
                    float r = pls.CurColor.R / 255.0f, g = pls.CurColor.G / 255.0f, b = pls.CurColor.B / 255.0f;
                    o.Put($" S\n{Fmt(r, 4)} {Fmt(g, 4)} {Fmt(b, 4)} C");
                }
                else
                {
                    float r = pls.CurColor.R / 255.0f;
                    o.Put(" S\n" + Fmt(1.0 - r, 4) + " G");
                }

                break;
        }

        if (_xold != PlStream.PlUndefined && _yold != PlStream.PlUndefined)
            o.Put($" {_xold} {_yold} M \n");
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        switch (op)
        {
            case PlStream.PlescFill:
                FillPolygon(pls);
                break;
            case PlStream.PlescHasText:
                ProcStr(pls, text!);
                break;
        }
    }

    private void FillPolygon(PlStream pls)
    {
        var o = pls.OutFile!;
        o.Put(" Z\n");
        for (int n = 0; n < pls.DevNpts; n++)
        {
            int x = pls.DevX[n], y = pls.DevY[n];
            PlStream.RotPhy(Orientation, _xmin, _ymin, _xmax, _ymax, ref x, ref y);
            string outbuf;
            if (n == 0)
            {
                outbuf = $"{x} {y} M";
                _llx = Math.Min(_llx, x);
                _lly = Math.Min(_lly, y);
                _urx = Math.Max(_urx, x);
                _ury = Math.Max(_ury, y);
                o.Put(outbuf);
                pls.Bytecnt += outbuf.Length;
                continue;
            }

            if (pls.Linepos + 21 > LineLength)
            {
                o.Put((byte)'\n');
                pls.Linepos = 0;
            }
            else
            {
                o.Put((byte)' ');
            }

            pls.Bytecnt++;
            outbuf = $"{x} {y} D";
            _llx = Math.Min(_llx, x);
            _lly = Math.Min(_lly, y);
            _urx = Math.Max(_urx, x);
            _ury = Math.Max(_ury, y);
            o.Put(outbuf);
            pls.Bytecnt += outbuf.Length;
            pls.Linepos += 21;
        }

        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        o.Put(" F ");
    }

    // plfci-type1.h: the font of a font characterization integer (family, style, weight)
    private static readonly string[][] Families =
    [
        ["Helvetica", "Times-Roman", "Courier", "Times-Roman", "Symbol"],
        ["Helvetica-Oblique", "Times-Italic", "Courier-Oblique", "Times-Italic", "Symbol"],
        ["Helvetica-Oblique", "Times-Italic", "Courier-Oblique", "Times-Italic", "Symbol"],
        ["Helvetica-Bold", "Times-Bold", "Courier-Bold", "Times-Bold", "Symbol"],
        ["Helvetica-BoldOblique", "Times-BoldItalic", "Courier-BoldOblique", "Times-BoldItalic", "Symbol"],
        ["Helvetica-BoldOblique", "Times-BoldItalic", "Courier-BoldOblique", "Times-BoldItalic", "Symbol"],
    ];

    private static string? FontName(uint fci)
    {
        if ((fci & 0x7FFFF000) != 0)
            return null;
        int family = (int)(fci & 0xf), style = (int)((fci >> 4) & 0xf), weight = (int)((fci >> 8) & 0xf);
        if (family > 4 || style > 2 || weight > 1)
            return null;
        return Families[weight * 3 + style][family];
    }

    private static int Unicode2Type1(int index, int[] lookup)
    {
        int jlo = -1, jhi = lookup.Length / 2;
        while (jhi - jlo > 1)
        {
            int jmid = (jlo + jhi) / 2;
            if (index > lookup[jmid * 2])
                jlo = jmid;
            else if (index < lookup[jmid * 2])
                jhi = jmid;
            else
                return lookup[jmid * 2 + 1];
        }

        return 32;
    }

    private void ProcStr(PlStream pls, PlEscText args)
    {
        if (args.UnicodeLen <= 0)
            return;
        var o = pls.OutFile!;
        float[] t = args.Xform;
        const float fontFactor = 1.4f;
        char esc = pls.Gesc();
        uint fci = pls.Fci | PlStream.FciMark;
        string font = FontName(fci) ?? throw new PlExitException("proc_str: FCI inconsistent with Type1Lookup; internal PLplot error");
        int[] lookup = font == "Symbol" ? PlplotTables.UnicodeToSymbol : PlplotTables.UnicodeToStandard;
        var fonts = new List<string>();
        var curStr = new List<byte>();
        for (int j = 0; j < args.UnicodeLen; j++)
        {
            uint u = (uint)args.Unicode[j];
            if ((u & PlStream.FciMark) != 0)
            {
                string f = FontName(u) ?? throw new PlExitException("proc_str: string-supplied FCI inconsistent with Type1Lookup;");
                fonts.Add(f);
                lookup = f == "Symbol" ? PlplotTables.UnicodeToSymbol : PlplotTables.UnicodeToStandard;
                curStr.Add((byte)esc);
                curStr.Add((byte)'f');
                curStr.Add((byte)'f');
            }
            else
            {
                curStr.Add((byte)Unicode2Type1((int)u, lookup));
            }
        }

        curStr.Add(0);
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        float ftHt = (float)(pls.ChrHt * 72.0 / 25.4);
        float theta = (float)(Math.Acos(t[0]) * 180.0 / Pi);
        if (t[2] < 0.0)
            theta *= -1.0f;
        float cs = (float)Math.Cos(theta * Pi / 180.0);
        float sn = (float)Math.Sin(theta * Pi / 180.0);
        float[] tt = [t[0] * cs + t[2] * sn, t[1] * cs + t[3] * sn, -t[0] * sn + t[2] * cs, -t[1] * sn + t[3] * cs];
        float offset;
        if (args.Base == 2)
            offset = (float)(Enlarge * ftHt / 2.0);
        else if (args.Base == 1)
            offset = 0.0f;
        else
            offset = (float)(-Enlarge * ftHt / 2.0);
        theta = (float)(theta - 90.0 * pls.DioRot);
        args.Y = (int)(args.Y + offset * Math.Cos(theta * Pi / 180.0));
        args.X = (int)(args.X - offset * Math.Sin(theta * Pi / 180.0));
        int ax = args.X, ay = args.Y;
        PlStream.RotPhy(Orientation, _xmin, _ymin, _xmax, _ymax, ref ax, ref ay);
        args.X = ax;
        args.Y = ay;
        theta += 90.0f;
        int[] clipx = new int[4], clipy = new int[4];
        clipx[0] = pls.ClpXmi;
        clipx[2] = pls.ClpXma;
        clipy[0] = pls.ClpYmi;
        clipy[2] = pls.ClpYma;
        clipx[1] = clipx[2];
        clipy[1] = clipy[0];
        clipx[3] = clipx[0];
        clipy[3] = clipy[2];
        pls.Difilt(clipx, clipy, 4, out _, out _, out _, out _);
        for (int c = 0; c < 4; c++)
            PlStream.RotPhy(Orientation, _xmin, _ymin, _xmax, _ymax, ref clipx[c], ref clipy[c]);
        o.Put($" gsave {clipx[0]} {clipy[0]} {clipx[1]} {clipy[1]} {clipx[2]} {clipy[2]} {clipx[3]} {clipy[3]} CL\n");
        o.Put($" {args.X} {args.Y} M\n");
        o.Put($"gsave {Fmt(Trm(theta), 3)} R\n");
        // esc_purge
        var str = new List<byte>();
        {
            int s = 0;
            while (curStr[s] != 0)
            {
                if (curStr[s] != esc)
                {
                    str.Add(curStr[s++]);
                    continue;
                }

                s++;
                if (curStr[s] == esc)
                {
                    str.Add(curStr[s++]);
                    continue;
                }

                if (curStr[s++] == 'f')
                    s++;
            }
        }

        o.Put($"/{font} {Fmt(Trm(fontFactor * Enlarge * ftHt), 3)} SF\n");
        o.Put($"{Fmt(Trm(-args.Just), 3)} (");
        int i = 0;
        while (i < str.Count)
        {
            if (str[i] == '(' || str[i] == ')' || str[i] == '\\')
                o.Put("\\" + (char)str[i]);
            else
                o.Put(str[i]);
            i++;
        }

        o.Put(") SW\n");
        float scale = 1.0f, up = 0.0f;
        int cur = 0, f2 = 0;
        do
        {
            var strp = new List<byte>();
            if (curStr[cur] == esc)
            {
                cur++;
                if (curStr[cur] == esc)
                {
                    strp.Add(curStr[cur++]);
                }
                else if (curStr[cur] == 'f')
                {
                    cur++;
                    if (curStr[cur++] != 'f')
                        throw new PlExitException("proc_str, internal PLplot logic error;wrong escf escape sequence");
                    font = fonts[f2++];
                    continue;
                }
                else
                {
                    switch (curStr[cur++])
                    {
                        case (byte)'d':
                        case (byte)'D':
                            scale = up > 0.0 ? (float)(scale * 1.25) : (float)(scale * 0.8);
                            up = (float)(up - fontFactor * Enlarge * ftHt / 2.0);
                            break;
                        case (byte)'u':
                        case (byte)'U':
                            scale = up < 0.0 ? (float)(scale * 1.25) : (float)(scale * 0.8);
                            up = (float)(up + fontFactor * Enlarge * ftHt / 2.0);
                            break;
                        case (byte)'+':
                        case (byte)'-':
                        case (byte)'b':
                        case (byte)'B':
                            pls.Warn("'+', '-', and 'b/B' text escape sequences not processed.");
                            break;
                    }
                }
            }

            while (curStr[cur] != 0 && curStr[cur] != esc)
            {
                if (curStr[cur] == '(' || curStr[cur] == ')' || curStr[cur] == '\\')
                    strp.Add((byte)'\\');
                strp.Add(curStr[cur++]);
            }

            string text = Encoding.Latin1.GetString([.. strp]);
            if (Math.Abs(up) < 0.001)
                up = 0.0f;
            o.Put($"/{font} [{Fmt(Trm(tt[0] * fontFactor * Enlarge * ftHt * scale), 3)} {Fmt(Trm(tt[2] * fontFactor * Enlarge * ftHt * scale), 3)} {Fmt(Trm(tt[1] * fontFactor * Enlarge * ftHt * scale), 3)} {Fmt(Trm(tt[3] * fontFactor * Enlarge * ftHt * scale), 3)} 0 0] SF\n");
            if (up != 0.0)
                o.Put($"gsave {Fmt(Trm(up * tt[1]), 3)} {Fmt(Trm(up * tt[3]), 3)} rmoveto\n");
            o.Put($"({text}) show\n");
            if (up != 0.0)
                o.Put($"grestore ({text}) stringwidth rmoveto\n");
        }
        while (curStr[cur] != 0);
        o.Put("grestore\n");
        o.Put("grestore\n");
        cs = (float)Math.Cos(theta / 180.0 * Pi);
        sn = (float)Math.Sin(theta / 180.0 * Pi);
        float l1 = -i * args.Just;
        float l2 = (float)(i * (1.0 - args.Just));
        l1 = (float)(l1 * 0.6);
        l2 = (float)(l2 * 0.6);
        _llx = (int)Math.Min(_llx, args.X + (Math.Min(l1 * cs, l2 * cs) - 1.5) * fontFactor * ftHt * Enlarge);
        _lly = (int)Math.Min(_lly, args.Y + (Math.Min(l1 * sn, l2 * sn) - 1.5) * fontFactor * ftHt * Enlarge);
        _urx = (int)Math.Max(_urx, args.X + (Math.Max(l1 * cs, l2 * cs) + 1.5) * fontFactor * ftHt * Enlarge);
        _ury = (int)Math.Max(_ury, args.Y + (Math.Max(l1 * sn, l2 * sn) + 1.5) * fontFactor * ftHt * Enlarge);
    }
}
