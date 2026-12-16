// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/plmeta.c and the writers of pdfutils.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The PLplot native meta-file driver (<c>plmeta</c>).</summary>
internal sealed class PlMetaDriver : PlDriver
{
    private const int PixelsX = 32768, PixelsY = 24576;
    private const int Initialize = 1, CloseCode = 2, LineCode = 9, LineTo = 10, Escape = 11, PolylineCode = 13, ChangeState = 15, Bop0 = 16;
    private int _xold = PlStream.PlUndefined, _yold = PlStream.PlUndefined, _xmin, _xmax, _ymin, _ymax;
    private float _pxlx, _pxly;
    private long _lpOffset, _indexOffset;
    private bool _notFirst;

    public override string DevName => "plmeta";

    // pdf_wr_*: the little-endian writers of the library
    private static void Wr1(PlOut o, int b) => o.Put((byte)b);

    private static void Wr2(PlOut o, int s)
    {
        o.Put((byte)(s & 0xFF));
        o.Put((byte)((s & 0xFF00) >> 8));
    }

    private static void Wr4(PlOut o, uint s)
    {
        o.Put((byte)(s & 0xFF));
        o.Put((byte)((s & 0xFF00) >> 8));
        o.Put((byte)((s & 0xFF0000) >> 16));
        o.Put((byte)((s & 0xFF000000) >> 24));
    }

    private static void WrHeader(PlOut o, string header)
    {
        for (int i = 0; i < 79 && i < header.Length; i++)
            o.Put((byte)header[i]);
        o.Put((byte)'\n');
    }

    private static void WrIeeef(PlOut o, float f)
    {
        if (f == 0.0)
        {
            Wr4(o, 0);
            return;
        }

        Wr4(o, (uint)BitConverter.SingleToInt32Bits(f));
    }

    public override void Init(PlStream pls)
    {
        pls.Color = 1;
        pls.DevFill0 = true;
        pls.DevFill1 = true;
        pls.FamInit();
        pls.OpenFile();
        var o = pls.OutFile!;
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        _xmin = 0;
        _xmax = PixelsX - 1;
        _ymin = 0;
        _ymax = PixelsY - 1;
        _pxlx = (float)((double)PixelsX / (PixelsX / 128.0));
        _pxly = (float)((double)PixelsY / (PixelsY / 128.0));
        pls.PSetpxl(_pxlx, _pxly);
        pls.PSetphy(_xmin, _xmax, _ymin, _ymax);
        WriteFileHeader(pls);
        State(pls, PlStream.PlStateCmap0);
        State(pls, PlStream.PlStateCmap1);
        Wr1(o, Initialize);
    }

    private void WriteFileHeader(PlStream pls)
    {
        var o = pls.OutFile!;
        WrHeader(o, "PLPLOT");
        WrHeader(o, "2005a");
        _indexOffset = o.Position;
        WrHeader(o, "pages");
        Wr2(o, 0);
        WrHeader(o, "xmin");
        Wr2(o, _xmin);
        WrHeader(o, "xmax");
        Wr2(o, _xmax);
        WrHeader(o, "ymin");
        Wr2(o, _ymin);
        WrHeader(o, "ymax");
        Wr2(o, _ymax);
        WrHeader(o, "pxlx");
        WrIeeef(o, _pxlx);
        WrHeader(o, "pxly");
        WrIeeef(o, _pxly);
        WrHeader(o, "xdpi");
        WrIeeef(o, pls.Xdpi);
        WrHeader(o, "ydpi");
        WrIeeef(o, pls.Ydpi);
        WrHeader(o, "xlength");
        Wr2(o, pls.Xlength);
        WrHeader(o, "ylength");
        Wr2(o, pls.Ylength);
        WrHeader(o, "xoffset");
        Wr2(o, pls.Xoffset);
        WrHeader(o, "yoffset");
        Wr2(o, pls.Yoffset);
        WrHeader(o, "");
    }

    public override void Line(PlStream pls, int xx1, int yy1, int xx2, int yy2)
    {
        var o = pls.OutFile!;
        if (xx1 == _xold && yy1 == _yold)
        {
            Wr1(o, LineTo);
            Wr2(o, xx2);
            Wr2(o, yy2);
        }
        else
        {
            Wr1(o, LineCode);
            Wr2(o, xx1);
            Wr2(o, yy1);
            Wr2(o, xx2);
            Wr2(o, yy2);
        }

        _xold = xx2;
        _yold = yy2;
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts)
    {
        var o = pls.OutFile!;
        Wr1(o, PolylineCode);
        Wr2(o, npts);
        for (int i = 0; i < npts; i++)
            Wr2(o, xa[i]);
        for (int i = 0; i < npts; i++)
            Wr2(o, ya[i]);
        _xold = xa[npts - 1];
        _yold = ya[npts - 1];
    }

    public override void Eop(PlStream pls) => Wr1(pls.OutFile!, 5);

    public override void Bop(PlStream pls)
    {
        var o = pls.OutFile!;
        long ppOffset = _lpOffset;
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        UpdatePrevPagehdr(o);
        pls.Bytecnt = (int)o.Length;
        pls.GetFam();
        pls.Page++;
        WritePageInfo(pls, ppOffset);
    }

    private void WritePageInfo(PlStream pls, long ppOffset)
    {
        var o = pls.OutFile!;
        long cpOffset = o.Position;
        UpdateIndex(pls, o, cpOffset);
        int c;
        if (_notFirst)
        {
            c = 6;
        }
        else
        {
            c = Bop0;
            _notFirst = true;
        }

        Wr1(o, c);
        Wr2(o, pls.Page);
        Wr4(o, (uint)ppOffset);
        Wr4(o, 0);
        _lpOffset = cpOffset;
        State(pls, PlStream.PlStateColor0);
    }

    private void UpdatePrevPagehdr(PlOut o)
    {
        long cpOffset = o.Position;
        if (_lpOffset > 0)
        {
            o.Position = _lpOffset + 7;
            Wr4(o, (uint)cpOffset);
            o.Position = cpOffset;
        }
    }

    private void UpdateIndex(PlStream pls, PlOut o, long cpOffset)
    {
        if (_indexOffset > 0)
        {
            o.Position = _indexOffset;
            WrHeader(o, "pages");
            Wr2(o, pls.Page);
            o.Position = cpOffset;
        }
    }

    public override void Tidy(PlStream pls) => Wr1(pls.OutFile!, CloseCode);

    public override void State(PlStream pls, int op)
    {
        var o = pls.OutFile!;
        Wr1(o, ChangeState);
        Wr1(o, op);
        switch (op)
        {
            case PlStream.PlStateWidth:
                Wr2(o, pls.Width);
                break;
            case PlStream.PlStateColor0:
                Wr2(o, (short)pls.Icol0);
                if (pls.Icol0 == -1)
                {
                    Wr1(o, pls.CurColor.R);
                    Wr1(o, pls.CurColor.G);
                    Wr1(o, pls.CurColor.B);
                }

                break;
            case PlStream.PlStateColor1:
                Wr2(o, pls.Icol1);
                break;
            case PlStream.PlStateFill:
                Wr1(o, pls.Patt);
                break;
            case PlStream.PlStateCmap0:
                Wr2(o, pls.Ncol0);
                for (int i = 0; i < pls.Ncol0; i++)
                {
                    Wr1(o, pls.Cmap0[i].R);
                    Wr1(o, pls.Cmap0[i].G);
                    Wr1(o, pls.Cmap0[i].B);
                }

                break;
            case PlStream.PlStateCmap1:
                Wr2(o, pls.Ncol1);
                for (int i = 0; i < pls.Ncol1; i++)
                {
                    Wr1(o, pls.Cmap1[i].R);
                    Wr1(o, pls.Cmap1[i].G);
                    Wr1(o, pls.Cmap1[i].B);
                }

                break;
        }
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        var o = pls.OutFile!;
        Wr1(o, Escape);
        Wr1(o, op);
        if (op == PlStream.PlescFill)
        {
            Wr2(o, pls.DevNpts);
            for (int i = 0; i < pls.DevNpts; i++)
                Wr2(o, pls.DevX[i]);
            for (int i = 0; i < pls.DevNpts; i++)
                Wr2(o, pls.DevY[i]);
            _xold = PlStream.PlUndefined;
            _yold = PlStream.PlUndefined;
        }
    }
}
