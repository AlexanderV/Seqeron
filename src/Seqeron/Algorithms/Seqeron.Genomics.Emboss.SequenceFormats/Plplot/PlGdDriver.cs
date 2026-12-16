// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/gd.c; LGPL): the png and gif devices, every page is a file of the family (name.1.png, name.2.png, ...).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources
namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The png and gif devices (libgd): palette images of the colours of the maps 0 and 1; the freetype text of the library is not built into the installed programs (the text is drawn with the Hershey fonts).</summary>
internal sealed class PlGdDriver(bool gif) : PlDriver
{
    private const int PixelsX = 32768, PixelsY = 24576, NColours = GdImage.MaxColors, PlRgbColor = -1;
    private GdImage? _im;
    private int _pngx, _pngy, _colour, _totcol, _ncol1, _scale;

    public override string DevName => gif ? "gif" : "png";

    public override void Init(PlStream pls)
    {
        pls.Termin = 0;
        pls.Icol0 = 1;
        pls.Bytecnt = 0;
        pls.Page = 0;
        pls.DevFill0 = true;
        pls.Family = 1;
        pls.Color = 1;
        pls.FamInit();
        pls.OpenFile();
        _im = null;
        _colour = 1;
        _totcol = 0;
        if (!gif && (pls.DevCompression <= 0 || pls.DevCompression > 99))
            pls.DevCompression = 90;
        if (pls.Ncol1 + pls.Ncol0 > NColours)
            throw new InvalidOperationException("The colour maps have more than 256 colours: the library draws a true-colour image, which is not ported.");
        if (pls.Xlength <= 0 || pls.Ylength <= 0)
            pls.Spage(0.0f, 0.0f, 800, 600, 0, 0);
        pls.Graphx = 1;
        _pngx = pls.Xlength - 1;
        _pngy = pls.Ylength - 1;
        _scale = _pngx > _pngy ? PixelsX / _pngx : PixelsY / _pngy;
        if (pls.Xdpi <= 0)
            pls.Spage((float)(4.0 * 25.4), (float)(4.0 * 25.4), 0, 0, 0, 0);
        else
            pls.Ydpi = pls.Xdpi;
        pls.PSetpxl((float)((double)(_scale * pls.Xdpi) / 25.4), (float)((double)(_scale * pls.Ydpi) / 25.4));
        pls.PSetphy(0, _scale * _pngx, 0, _scale * _pngy);
    }

    public override void Line(PlStream pls, int x1a, int y1a, int x2a, int y2a)
    {
        int xx1 = x1a / _scale, yy1 = y1a / _scale;
        int xx2 = x2a / _scale, yy2 = y2a / _scale;
        yy1 = _pngy - yy1;
        yy2 = _pngy - yy2;
        _im!.Line(xx1, yy1, xx2, yy2, _colour);
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts)
    {
        for (int i = 0; i < npts - 1; i++)
            Line(pls, xa[i], ya[i], xa[i + 1], ya[i + 1]);
    }

    public override void Bop(PlStream pls)
    {
        pls.GetFam();
        pls.Famadv = 1;
        pls.Page++;
        // the image of a page: a palette image (the number of the colours of the two maps is 256 or less)
        _im = new GdImage(pls.Xlength, pls.Ylength);
        SetCmap(pls);
        State(pls, PlStream.PlStateWidth);
    }

    public override void Eop(PlStream pls)
    {
        if (pls.Family != 0 || pls.Page == 1)
        {
            byte[] data = gif ? _im!.ToGif() : _im!.ToPng(pls.DevCompression > 9 ? pls.DevCompression / 10 : pls.DevCompression);
            pls.OutFile!.Put(data);
            _im = null;
        }
    }

    public override void Tidy(PlStream pls) => pls.OutFile = null;

    public override void State(PlStream pls, int op)
    {
        switch (op)
        {
            case PlStream.PlStateWidth:
                _im!.SetThickness(pls.Width);
                break;
            case PlStream.PlStateColor0:
                if (pls.Icol0 == PlRgbColor)
                {
                    if (_totcol < NColours)
                    {
                        _im!.ColorAllocate(pls.CurColor.R, pls.CurColor.G, pls.CurColor.B);
                        _colour = _totcol;
                        _totcol++;
                    }
                }
                else
                {
                    _colour = pls.Icol0;
                }

                break;
            case PlStream.PlStateColor1:
                if (_ncol1 < pls.Ncol1)
                {
                    float pos = _ncol1 * ((float)pls.Icol1 / (pls.Ncol1 > 0 ? pls.Ncol1 : 1));
                    _colour = pls.Ncol0 + (int)pos;
                }
                else
                {
                    _colour = pls.Ncol0 + pls.Icol1;
                }

                break;
            case PlStream.PlStateCmap0:
            case PlStream.PlStateCmap1:
                if (_im is not null && pls.Color != 0)
                    SetCmap(pls);
                break;
        }
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        if (op == PlStream.PlescFill && pls.DevNpts >= 1)
        {
            int n = pls.DevNpts;
            var xs = new int[n];
            var ys = new int[n];
            for (int i = 0; i < n; i++)
            {
                xs[i] = pls.DevX[i] / _scale;
                ys[i] = _pngy - (pls.DevY[i] / _scale);
            }

            _im!.FilledPolygon(xs, ys, n, _colour);
        }
    }

    private void SetCmap(PlStream pls)
    {
        int ncol1 = pls.Ncol1;
        int ncol0 = pls.Ncol0;
        if (_im is not null)
        {
            for (int i = 0; i < 256; i++)
                _im.ColorDeallocate(i);
        }

        if (ncol0 > NColours / 2)
        {
            pls.Warn("Too many colours in cmap0.");
            ncol0 = NColours / 2;
            pls.Ncol0 = ncol0;
        }

        _totcol = 0;
        int totalColours = ncol0 + ncol1;
        if (totalColours > NColours)
        {
            totalColours = NColours;
            ncol1 = totalColours - ncol0;
            if (ncol1 <= 0)
                pls.Exit("Problem setting colourmap in PNG or JPEG driver.");
        }

        _ncol1 = ncol1;
        if (ncol0 > 0 && _im is not null)
        {
            for (int i = 0; i < ncol0; i++)
            {
                _im.ColorAllocate(pls.Cmap0[i].R, pls.Cmap0[i].G, pls.Cmap0[i].B);
                ++_totcol;
            }
        }

        if (ncol1 > 0 && _im is not null)
        {
            for (int i = 0; i < ncol1; i++)
            {
                PlColor c;
                if (ncol1 < pls.Ncol1)
                {
                    float pos = i > 0 ? pls.Ncol1 * ((float)i / ncol1) : 0;
                    c = pls.ColInterp((int)pos, pls.Ncol1);
                }
                else
                {
                    c = pls.ColInterp(i, ncol1);
                }

                _im.ColorAllocate(c.R, c.G, c.B);
                ++_totcol;
            }
        }
    }
}
