// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (plline.c, plsym.c, plbox.c, pldtik.c, pltick.c, plcore.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450 // the port keeps the control flow and the typing of the C sources
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

internal sealed partial class PlStream
{
    private readonly int[] _xline = new int[PlMaxPoly], _yline = new int[PlMaxPoly];

    // ---- lines (plline.c)
    internal void PMovPhy(int x, int y)
    {
        CurrX = x;
        CurrY = y;
    }

    internal void PDraPhy(int x, int y)
    {
        _xline[0] = CurrX;
        _xline[1] = x;
        _yline[0] = CurrY;
        _yline[1] = y;
        Pllclp(_xline, _yline, 2);
    }

    internal void PMovWor(float x, float y)
    {
        CurrX = WcPcx(x);
        CurrY = WcPcy(y);
    }

    internal void PDraWor(float x, float y)
    {
        _xline[0] = CurrX;
        _xline[1] = WcPcx(x);
        _yline[0] = CurrY;
        _yline[1] = WcPcy(y);
        Pllclp(_xline, _yline, 2);
    }

    internal void PDraPhyPoly(int[] x, int[] y, int n)
    {
        for (int ib = 0; ib < n; ib += PlMaxPoly - 1)
        {
            int ilim = Math.Min(PlMaxPoly, n - ib);
            for (int i = 0; i < ilim; i++)
            {
                _xline[i] = x[ib + i];
                _yline[i] = y[ib + i];
            }

            Pllclp(_xline, _yline, ilim);
        }
    }

    internal void PDraWorPoly(float[] x, float[] y, int n)
    {
        for (int ib = 0; ib < n; ib += PlMaxPoly - 1)
        {
            int ilim = Math.Min(PlMaxPoly, n - ib);
            for (int i = 0; i < ilim; i++)
            {
                _xline[i] = WcPcx(x[ib + i]);
                _yline[i] = WcPcy(y[ib + i]);
            }

            Pllclp(_xline, _yline, ilim);
        }
    }

    private void Pllclp(int[] x, int[] y, int npts) => PllClp(x, y, npts, ClpXmi, ClpXma, ClpYmi, ClpYma, Genlin);

    /// <summary><c>pljoin</c>.</summary>
    internal void Join(float x1, float y1, float x2, float y2)
    {
        PMovWor(x1, y1);
        PDraWor(x2, y2);
    }

    /// <summary><c>plline</c>.</summary>
    internal void Line(int n, float[] x, float[] y)
    {
        if (Level < 3)
        {
            Abort("plline: Please set up window first");
            return;
        }

        PDraWorPoly(x, y, n);
    }

    private void Genlin(short[] x, short[] y, int npts)
    {
        // plstyl(0, ...) at plinit: no program of the port sets a line style (nms stays 0)
        if (npts == 2)
            PLine(x, y);
        else
            PPolyline(x, y, npts);
    }

    private static bool Inside(int ix, int iy, int xmin, int xmax, int ymin, int ymax) => ix >= xmin && ix <= xmax && iy >= ymin && iy <= ymax;

    internal void PllClp(int[] x, int[] y, int npts, int xmin, int xmax, int ymin, int ymax, Action<short[], short[], int> draw)
    {
        int iclp = 0;
        var xclp = new short[npts + 2];
        var yclp = new short[npts + 2];
        for (int i = 0; i < npts - 1; i++)
        {
            int xx1 = x[i], xx2 = x[i + 1], yy1 = y[i], yy2 = y[i + 1];
            bool drawable = Inside(xx1, yy1, xmin, xmax, ymin, ymax) && Inside(xx2, yy2, xmin, xmax, ymin, ymax);
            if (!drawable)
                drawable = !ClipLine(ref xx1, ref yy1, ref xx2, ref yy2, xmin, xmax, ymin, ymax);
            if (drawable)
            {
                if (iclp == 0)
                {
                    xclp[iclp] = (short)xx1;
                    yclp[iclp] = (short)yy1;
                    iclp++;
                    xclp[iclp] = (short)xx2;
                    yclp[iclp] = (short)yy2;
                }
                else if (xx1 == xclp[iclp] && yy1 == yclp[iclp])
                {
                    iclp++;
                    xclp[iclp] = (short)xx2;
                    yclp[iclp] = (short)yy2;
                }
                else
                {
                    if (iclp + 1 >= 2)
                        draw(xclp, yclp, iclp + 1);
                    iclp = 0;
                    xclp[iclp] = (short)xx1;
                    yclp[iclp] = (short)yy1;
                    iclp++;
                    xclp[iclp] = (short)xx2;
                    yclp[iclp] = (short)yy2;
                }
            }
        }

        if (iclp + 1 >= 2)
            draw(xclp, yclp, iclp + 1);
        CurrX = x[npts - 1];
        CurrY = y[npts - 1];
    }

    private static bool ClipLine(ref int px1, ref int py1, ref int px2, ref int py2, int xmin, int xmax, int ymin, int ymax)
    {
        double dydx = 0, dxdy = 0;
        if ((px1 <= xmin && px2 <= xmin) || (px1 >= xmax && px2 >= xmax) || (py1 <= ymin && py2 <= ymin) || (py1 >= ymax && py2 >= ymax))
            return true;
        bool flipx = false, flipy = false;
        if (px2 < px1)
        {
            px1 = 2 * xmin - px1;
            px2 = 2 * xmin - px2;
            xmax = 2 * xmin - xmax;
            (xmin, xmax) = (xmax, xmin);
            flipx = true;
        }

        if (py2 < py1)
        {
            py1 = 2 * ymin - py1;
            py2 = 2 * ymin - py2;
            ymax = 2 * ymin - ymax;
            (ymin, ymax) = (ymax, ymin);
            flipy = true;
        }

        int dx = px2 - px1, dy = py2 - py1;
        if (dx != 0 && dy != 0)
        {
            dydx = dy / (double)dx;
            dxdy = 1.0 / dydx;
        }

        if (px1 < xmin)
        {
            if (dx != 0 && dy != 0)
                py1 += Round((xmin - px1) * dydx);
            px1 = xmin;
        }

        if (py1 < ymin)
        {
            if (dx != 0 && dy != 0)
                px1 += Round((ymin - py1) * dxdy);
            py1 = ymin;
        }

        if (px1 >= xmax || py1 >= ymax)
            return true;
        if (py2 > ymax)
        {
            if (dx != 0 && dy != 0)
                px2 -= Round((py2 - ymax) * dxdy);
            py2 = ymax;
        }

        if (px2 > xmax)
        {
            if (dx != 0 && dy != 0)
                py2 -= Round((px2 - xmax) * dydx);
            px2 = xmax;
        }

        if (flipx)
        {
            px1 = 2 * xmax - px1;
            px2 = 2 * xmax - px2;
        }

        if (flipy)
        {
            py1 = 2 * ymax - py1;
            py2 = 2 * ymax - py2;
        }

        return false;
    }

    private static int Circulation(int[] x, int[] y, int npts)
    {
        float xproduct = 0.0f;
        int direction = 0;
        for (int i = 0; i < npts - 1; i++)
        {
            float xx1 = x[i], xx2 = x[i + 1], yy1 = y[i], yy2 = y[i + 1], xx3, yy3;
            if (i < npts - 2)
            {
                xx3 = x[i + 2];
                yy3 = y[i + 2];
            }
            else
            {
                xx3 = x[0];
                yy3 = y[0];
            }

            xproduct = xproduct + (xx2 - xx1) * (yy3 - yy2) - (yy2 - yy1) * (xx3 - xx2);
        }

        if (xproduct > 0.0) direction = 1;
        if (xproduct < 0.0) direction = -1;
        return direction;
    }

    private static int PointInPolygon(int n, int[] x, int[] y, int xp, int yp)
    {
        int count = 0;
        float xpp = xp, ypp = yp;
        float xmax = x[0], xout = x[0], yout = y[0];
        for (int i = 0; i < n; i++)
        {
            if (xout > x[i]) xout = x[i];
            if (xmax < x[i]) xmax = x[i];
        }

        xout = xout - (xmax - xout);
        float xvp = xpp - xout, yvp = ypp - yout;
        for (int i = 0; i < n; i++)
        {
            float xx1 = x[i], yy1 = y[i], xx2, yy2;
            if (i < n - 1)
            {
                xx2 = x[i + 1];
                yy2 = y[i + 1];
            }
            else
            {
                xx2 = x[0];
                yy2 = y[0];
            }

            if (xx1 == xx2 && yy1 == yy2)
                continue;
            float xv1 = xx1 - xout, yv1 = yy1 - yout, xv2 = xx2 - xout, yv2 = yy2 - yout;
            float inprod1 = xv1 * yvp - yv1 * xvp;
            float inprod2 = xv2 * yvp - yv2 * xvp;
            if (inprod1 * inprod2 >= 0.0)
                continue;
            float xvv = xx2 - xx1, yvv = yy2 - yy1;
            xv1 = xpp - xx1;
            yv1 = ypp - yy1;
            xv2 = xout - xx1;
            yv2 = yout - yy1;
            inprod1 = xv1 * yvv - yv1 * xvv;
            inprod2 = xv2 * yvv - yv2 * xvv;
            if (inprod1 * inprod2 >= 0.0)
                continue;
            count++;
        }

        return count % 2;
    }

    /// <summary><c>plP_plfclp</c>: the polygon clipped to the box (the points of the box that the clipped outline needs are added).</summary>
    internal void PlfClp(int[] x, int[] y, int npts, int xmin, int xmax, int ymin, int ymax, Action<short[], short[], int> draw)
    {
        int iclp = 0;
        var xclp = new short[2 * npts + 8];
        var yclp = new short[2 * npts + 8];
        bool crossedXmin1 = false, crossedXmax1 = false, crossedYmin1 = false, crossedYmax1 = false;
        bool crossedXmin2, crossedXmax2, crossedYmin2, crossedYmax2;
        bool crossedUp = false, crossedDown = false, crossedLeft = false, crossedRight = false;
        if (npts < 3)
            return;
        int insideLb = PointInPolygon(npts, x, y, xmin, ymin);
        int insideLu = PointInPolygon(npts, x, y, xmin, ymax);
        int insideRb = PointInPolygon(npts, x, y, xmax, ymin);
        int insideRu = PointInPolygon(npts, x, y, xmax, ymax);
        void Add(int px, int py)
        {
            xclp[iclp] = (short)px;
            yclp[iclp] = (short)py;
            iclp++;
        }

        for (int i = 0; i < npts - 1; i++)
        {
            int xx1 = x[i], xx2 = x[i + 1], yy1 = y[i], yy2 = y[i + 1];
            bool drawable = Inside(xx1, yy1, xmin, xmax, ymin, ymax) && Inside(xx2, yy2, xmin, xmax, ymin, ymax);
            if (!drawable)
                drawable = !ClipLine(ref xx1, ref yy1, ref xx2, ref yy2, xmin, xmax, ymin, ymax);
            if (!drawable)
                continue;
            crossedXmin2 = xx1 == xmin;
            crossedXmax2 = xx1 == xmax;
            crossedYmin2 = yy1 == ymin;
            crossedYmax2 = yy1 == ymax;
            crossedLeft = crossedLeft || crossedXmin2;
            crossedRight = crossedRight || crossedXmax2;
            crossedDown = crossedDown || crossedYmin2;
            crossedUp = crossedUp || crossedYmax2;
            if (iclp == 0)
            {
                Add(xx1, yy1);
                Add(xx2, yy2);
            }
            else if (xx1 == xclp[iclp - 1] && yy1 == yclp[iclp - 1])
            {
                Add(xx2, yy2);
            }
            else
            {
                xclp[iclp + 1] = (short)xx2;
                yclp[iclp + 1] = (short)yy2;
                xclp[iclp + 2] = (short)xx1;
                yclp[iclp + 2] = (short)yy1;
                if (((crossedXmin1 && crossedXmax2) || (crossedXmin2 && crossedXmax1)) && insideLu != 0)
                {
                    if (crossedXmin1) { Add(xmin, ymax); Add(xmax, ymax); }
                    else { Add(xmax, ymax); Add(xmin, ymax); }
                }
                else if (((crossedXmin1 && crossedXmax2) || (crossedXmin2 && crossedXmax1)) && insideLb != 0)
                {
                    if (crossedXmin1) { Add(xmin, ymin); Add(xmax, ymin); }
                    else { Add(xmax, ymin); Add(xmin, ymin); }
                }
                else if (((crossedYmin1 && crossedYmax2) || (crossedYmin2 && crossedYmax1)) && insideLb != 0)
                {
                    if (crossedYmin1) { Add(xmin, ymin); Add(xmin, ymax); }
                    else { Add(xmin, ymax); Add(xmin, ymin); }
                }
                else if (((crossedYmin1 && crossedYmax2) || (crossedYmin2 && crossedYmax1)) && insideRb != 0)
                {
                    if (crossedYmin1) { Add(xmax, ymin); Add(xmax, ymax); }
                    else { Add(xmax, ymax); Add(xmax, ymin); }
                }
                else if ((crossedXmin1 && crossedYmin2) || (crossedYmin1 && crossedXmin2))
                    Add(xmin, ymin);
                else if ((crossedXmax1 && crossedYmin2) || (crossedYmin1 && crossedXmax2))
                    Add(xmax, ymin);
                else if ((crossedXmin1 && crossedYmax2) || (crossedYmax1 && crossedXmin2))
                    Add(xmin, ymax);
                else if ((crossedXmax1 && crossedYmax2) || (crossedYmax1 && crossedXmax2))
                    Add(xmax, ymax);
                Add(xx1, yy1);
                Add(xx2, yy2);
            }

            crossedXmin1 = xx2 == xmin;
            crossedXmax1 = xx2 == xmax;
            crossedYmin1 = yy2 == ymin;
            crossedYmax1 = yy2 == ymax;
        }

        if (iclp == 0)
        {
            int xmin1 = x[0], xmax1 = x[0], ymin1 = y[0], ymax1 = y[0];
            for (int i = 1; i < npts; i++)
            {
                if (x[i] < xmin1) xmin1 = x[i];
                if (x[i] > xmax1) xmax1 = x[i];
                if (y[i] < ymin1) ymin1 = y[i];
                if (y[i] > ymax1) ymax1 = y[i];
            }

            if (xmin1 <= xmin && xmax1 >= xmax && ymin1 <= ymin && ymax1 >= ymax)
            {
                Add(xmin, ymin);
                Add(xmin, ymax);
                Add(xmax, ymax);
                Add(xmax, ymin);
                draw(xclp, yclp, iclp);
                return;
            }
        }

        if (iclp >= 2)
        {
            int dir = Circulation(x, y, npts);
            int x0 = xclp[0], xl = xclp[iclp - 1], y0 = yclp[0], yl = yclp[iclp - 1];
            if (x0 == xmin && xl == xmax)
            {
                if (dir > 0) { Add(xmax, ymax); Add(xmin, ymax); }
                else { Add(xmax, ymin); Add(xmin, ymin); }
            }
            else if (x0 == xmax && xl == xmin)
            {
                if (dir > 0) { Add(xmin, ymin); Add(xmax, ymin); }
                else { Add(xmin, ymax); Add(xmax, ymax); }
            }
            else if (y0 == ymin && yl == ymax)
            {
                if (dir > 0) { Add(xmin, ymax); Add(xmin, ymin); }
                else { Add(xmax, ymax); Add(xmax, ymin); }
            }
            else if (y0 == ymax && yl == ymin)
            {
                if (dir > 0) { Add(xmax, ymin); Add(xmax, ymax); }
                else { Add(xmin, ymin); Add(xmin, ymax); }
            }
            else if ((x0 == xmin && yl == ymin && dir < 0) || (y0 == ymin && xl == xmin && dir > 0))
                Add(xmin, ymin);
            else if (x0 == xmin && yl == ymin && dir > 0)
            {
                Add(xmax, ymin); Add(xmax, ymax); Add(xmin, ymax);
            }
            else if (y0 == ymin && xl == xmin && dir < 0)
            {
                Add(xmin, ymax); Add(xmax, ymax); Add(xmax, ymin);
            }
            else if ((x0 == xmax && yl == ymin && dir > 0) || (y0 == ymin && xl == xmax && dir < 0))
                Add(xmax, ymin);
            else if (y0 == ymin && xl == xmax && dir > 0)
            {
                Add(xmax, ymax); Add(xmin, ymax); Add(xmin, ymin);
            }
            else if (x0 == xmax && yl == ymin && dir < 0)
            {
                Add(xmin, ymin); Add(xmin, ymax); Add(xmax, ymax);
            }
            else if ((x0 == xmax && yl == ymax && dir < 0) || (y0 == ymax && xl == xmax && dir > 0))
                Add(xmax, ymax);
            else if (x0 == xmax && yl == ymax && dir > 0)
            {
                Add(xmin, ymax); Add(xmin, ymin); Add(xmax, ymin);
            }
            else if (y0 == ymax && xl == xmax && dir < 0)
            {
                Add(xmax, ymin); Add(xmin, ymin); Add(xmin, ymax);
            }
            else if ((x0 == xmin && yl == ymax && dir > 0) || (y0 == ymax && xl == xmin && dir < 0))
                Add(xmin, ymax);
            else if (y0 == ymax && xl == xmin && dir > 0)
            {
                Add(xmin, ymin); Add(xmax, ymin); Add(xmax, ymax);
            }
            else if (x0 == xmin && yl == ymax && dir < 0)
            {
                Add(xmax, ymax); Add(xmin, ymax); Add(xmin, ymin);
            }
        }

        if ((crossedLeft ? 1 : 0) + (crossedRight ? 1 : 0) + (crossedDown ? 1 : 0) + (crossedUp ? 1 : 0) == 1 && insideLb + insideRb + insideLu + insideRu == 4)
        {
            int dir = Circulation(x, y, npts);
            int[] xlim = [xmin, xmax, xmax, xmin];
            int[] ylim = [ymin, ymin, ymax, ymax];
            int insert, incr;
            if (dir > 0)
            {
                incr = 1;
                insert = 0 * (crossedLeft ? 1 : 0) + 1 * (crossedDown ? 1 : 0) + 2 * (crossedRight ? 1 : 0) + 3 * (crossedUp ? 1 : 0);
            }
            else
            {
                incr = -1;
                insert = 3 * (crossedLeft ? 1 : 0) + 2 * (crossedUp ? 1 : 0) + 1 * (crossedRight ? 1 : 0) + 0 * (crossedDown ? 1 : 0);
            }

            for (int i = 0; i < 4; i++)
            {
                Add(xlim[insert], ylim[insert]);
                insert += incr;
                if (insert > 3) insert = 0;
                if (insert < 0) insert = 3;
            }
        }

        if (iclp >= 3)
            draw(xclp, yclp, iclp);
    }

    /// <summary><c>plfill</c>.</summary>
    internal void Fill(int n, float[] x, float[] y)
    {
        if (Level < 3)
        {
            Abort("plfill: Please set up window first");
            return;
        }

        if (n < 3)
        {
            Abort("plfill: Not enough points in object");
            return;
        }

        if (n > PlMaxPoly - 1)
        {
            Warn("plfill: too many points in polygon");
            n = PlMaxPoly;
        }

        var xpoly = new int[PlMaxPoly];
        var ypoly = new int[PlMaxPoly];
        for (int i = 0; i < n; i++)
        {
            xpoly[i] = WcPcx(x[i]);
            ypoly[i] = WcPcy(y[i]);
        }

        if (x[0] != x[n - 1] || y[0] != y[n - 1])
        {
            n++;
            xpoly[n - 1] = WcPcx(x[0]);
            ypoly[n - 1] = WcPcy(y[0]);
        }

        PlfClp(xpoly, ypoly, n, ClpXmi, ClpXma, ClpYmi, ClpYma, PFill);
    }

    // plfill_soft (plfill.c): the polygon is filled with the lines of the pattern (the software fill of a device without hardware fills)
    private struct FillPoint
    {
        public int X, Y;
    }

    private readonly List<int> _fillBuffer = [];

    private static void FillTran(ref int a, ref int b, float c, float d)
    {
        int ta = a, tb = b;
        a = (int)Math.Floor((double)(ta * c + tb * d + 0.5));
        b = (int)Math.Floor((double)(tb * c - ta * d + 0.5));
    }

    private void FillAddCoord(int xp1, int yp1)
    {
        _fillBuffer.Add(xp1);
        _fillBuffer.Add(yp1);
    }

    private void FillBuildList(int xp1, int yp1, int xp2, int yp2, int xp3, int yp3, int dinc)
    {
        int minY, maxY;
        int dx = xp2 - xp1;
        int dy = yp2 - yp1;
        if (dy == 0)
        {
            if (yp2 > yp3 && yp2 % dinc == 0)
                FillAddCoord(xp2, yp2);
            return;
        }

        int cstep;
        if (dy > 0)
        {
            cstep = 1;
            minY = yp1;
            maxY = yp2;
        }
        else
        {
            cstep = -1;
            minY = yp2;
            maxY = yp1;
        }

        int nstep = yp3 > yp2 ? 1 : -1;
        if (yp3 == yp2)
            nstep = 0;
        int ploty = minY / dinc * dinc;
        if (ploty < minY)
            ploty += dinc;
        for (; ploty <= maxY; ploty += dinc)
        {
            if (ploty == yp1)
                continue;
            if (ploty == yp2)
            {
                if (cstep == -nstep)
                    continue;
                if (yp2 == yp3 && yp1 > yp2)
                    continue;
            }

            int plotx = (int)(xp1 + Math.Floor((double)(ploty - yp1) * dx / dy + 0.5));
            FillAddCoord(plotx, ploty);
        }
    }

    private void FillSoft(short[] x, short[] y, int n)
    {
        const double dtor = 0.0174533;
        for (int k = 0; k < Nps; k++)
        {
            _fillBuffer.Clear();
            double temp = dtor * Inclin[k] * 0.1;
            float si = (float)(Math.Sin(temp) * Ypmm);
            float ci = (float)(Math.Cos(temp) * Xpmm);
            temp = Math.Sqrt((double)(si * si + ci * ci));
            si = (float)(si / temp);
            ci = (float)(ci / temp);
            float a = Ypmm * (ci < 0 ? -ci : ci);
            float b = Xpmm * (si < 0 ? -si : si);
            int dinc = (int)(Delta[k] * Math.Sqrt((double)(a * a + b * b)) / 1000.0);
            if (dinc < 0)
                dinc = -dinc;
            if (dinc == 0)
                dinc = 1;
            int xp1 = x[n - 2], yp1 = y[n - 2];
            FillTran(ref xp1, ref yp1, ci, si);
            int xp2 = x[n - 1], yp2 = y[n - 1];
            FillTran(ref xp2, ref yp2, ci, si);
            for (int i = 0; i < n; i++)
            {
                int xp3 = x[i], yp3 = y[i];
                FillTran(ref xp3, ref yp3, ci, si);
                FillBuildList(xp1, yp1, xp2, yp2, xp3, yp3, dinc);
                xp1 = xp2;
                yp1 = yp2;
                xp2 = xp3;
                yp2 = yp3;
            }

            int count = _fillBuffer.Count / 2;
            var points = new FillPoint[count];
            for (int i = 0; i < count; i++)
                points[i] = new FillPoint { X = _fillBuffer[2 * i], Y = _fillBuffer[(2 * i) + 1] };
            Array.Sort(points, (p, q) => p.Y != q.Y ? (p.Y < q.Y ? -1 : 1) : p.X < q.X ? -1 : p.X > q.X ? 1 : 0);
            for (int i = 0; i < count; i++)
            {
                _fillBuffer[2 * i] = points[i].X;
                _fillBuffer[(2 * i) + 1] = points[i].Y;
            }

            int bufferleng = _fillBuffer.Count;
            int pos = 0;
            while (pos < bufferleng)
            {
                xp1 = _fillBuffer[pos];
                yp1 = _fillBuffer[pos + 1];
                pos += 2;
                xp2 = xp1;
                yp2 = yp1;
                FillTran(ref xp1, ref yp1, ci, -si);
                PMovPhy(xp1, yp1);
                if (pos >= bufferleng)
                    throw new InvalidOperationException("plfill_soft pairs the crossings of the polygon with the lines of the pattern and reads the second crossing of an odd number of them behind the buffer (valgrind: invalid read): the reference program has no defined result.");
                xp1 = _fillBuffer[pos];
                yp1 = _fillBuffer[pos + 1];
                pos += 2;
                if (yp2 != yp1)
                {
                    Stderr.Append("plfill: oh oh we are lost\n");
                    for (int j = 0; j < bufferleng; j += 2)
                        Stderr.Append("plfill: ").Append(_fillBuffer[j]).Append(' ').Append(_fillBuffer[j + 1]).Append('\n');
                    continue;
                }

                FillTran(ref xp1, ref yp1, ci, -si);
                PDraPhy(xp1, yp1);
            }
        }
    }

    // ---- error bars and ticks (pltick.c, plerr)
    internal void XTik(int x, int y, int below, int above)
    {
        PDraPhy(x, y);
        if (below != 0)
            PDraPhy(x, y - below);
        if (above != 0)
            PDraPhy(x, y + above);
        PDraPhy(x, y);
    }

    internal void YTik(int x, int y, int left, int right)
    {
        PDraPhy(x, y);
        if (left != 0)
            PDraPhy(x - left, y);
        if (right != 0)
            PDraPhy(x + right, y);
        PDraPhy(x, y);
    }

    /// <summary><c>plerrx</c>.</summary>
    internal void Errx(int n, float[] xmin, float[] xmax, float[] y)
    {
        if (Level < 3)
        {
            Abort("plerrx: Please set up window first");
            return;
        }

        for (int i = 0; i < n; i++)
        {
            int yminor = (int)Math.Max(1.0, MinHt * Ypmm);
            PMovWor(xmin[i], y[i]);
            XTik(WcPcx(xmin[i]), WcPcy(y[i]), yminor, yminor);
            PDraWor(xmax[i], y[i]);
            XTik(WcPcx(xmax[i]), WcPcy(y[i]), yminor, yminor);
        }
    }

    /// <summary><c>plerry</c>.</summary>
    internal void Erry(int n, float[] x, float[] ymin, float[] ymax)
    {
        if (Level < 3)
        {
            Abort("plerry: Please set up window first");
            return;
        }

        for (int i = 0; i < n; i++)
        {
            int xminor = (int)Math.Max(1.0, MinHt * Xpmm);
            PMovWor(x[i], ymin[i]);
            YTik(WcPcx(x[i]), WcPcy(ymin[i]), xminor, xminor);
            PDraWor(x[i], ymax[i]);
            YTik(WcPcx(x[i]), WcPcy(ymax[i]), xminor, xminor);
        }
    }

    // ---- the Hershey font (plsym.c)
    private short[] _fntlkup = [], _fntindx = [];
    private sbyte[] _fntbffr = [];
    private int _numberfonts, _numberchars, _indxleng;
    private const int StLen = 250, PlMaxStr = 300;
    private readonly sbyte[] _xygrid = new sbyte[StLen];
    private readonly short[] _symbolBuffer = new short[PlMaxStr];

    /// <summary><c>plfntld(1)</c>: the extended Hershey font from the file <c>plxtnd5.fnt</c> of the files of the run (owner decision O-16: the font is not part of the port).</summary>
    internal void LoadFont()
    {
        byte[]? file = null;
        foreach (var kv in RunFiles)
        {
            if (kv.Key == "plxtnd5.fnt" || kv.Key.EndsWith("/plxtnd5.fnt", StringComparison.Ordinal))
            {
                file = Encoding.Latin1.GetBytes(kv.Value);
                break;
            }
        }

        if (file is null)
            throw new NotSupportedException("The plplot library draws with the Hershey font file plxtnd5.fnt, which is third-party data that is not part of the port (owner decision O-16): the files of the run must hold it (plxtnd5.fnt).");
        int p = 0;
        short Rd() { short v = (short)(file[p] | (file[p + 1] << 8)); p += 2; return v; }
        short bffrleng = Rd();
        _numberfonts = bffrleng / 256;
        _numberchars = bffrleng & 0xff;
        int n = _numberfonts * _numberchars;
        _fntlkup = new short[n];
        for (int i = 0; i < n; i++)
            _fntlkup[i] = Rd();
        _indxleng = Rd();
        _fntindx = new short[_indxleng];
        for (int i = 0; i < _indxleng; i++)
            _fntindx[i] = Rd();
        bffrleng = Rd();
        _fntbffr = new sbyte[2 * bffrleng];
        for (int i = 0; i < 2 * bffrleng; i++)
            _fntbffr[i] = (sbyte)file[p++];
    }

    private int Cvec(int ch, out sbyte[]? xygr)
    {
        xygr = null;
        ch--;
        if (ch < 0 || ch >= _indxleng)
            return 0;
        int ib = _fntindx[ch] - 2;
        if (ib == -2)
            return 0;
        int k = 0;
        sbyte x, y;
        do
        {
            ib++;
            x = _fntbffr[2 * ib];
            y = _fntbffr[2 * ib + 1];
            _xygrid[k++] = x;
            _xygrid[k++] = y;
        }
        while ((x != 64 || y != 64) && k <= StLen - 2);
        if (k == StLen - 1)
        {
            _xygrid[k] = 64;
            _xygrid[k] = 64;
        }

        xygr = _xygrid;
        return 1;
    }

    private const string FontTypes = "nris";
    private const string GreekMnemonic = "ABGDEZYHIKLMNCOPRSTUFXQWabgdezyhiklmncoprstufxqw";

    private static int StrPos(string str, int chr) => chr < 0 || chr > 255 ? -1 : str.IndexOf((char)chr, StringComparison.Ordinal);

    private void Deco(out int length, byte[] text)
    {
        int ifont = Cfont, j = 0, lentxt = text.Length;
        length = 0;
        char esc = Gesc();
        if (ifont > _numberfonts)
            ifont = 1;
        while (j < lentxt)
        {
            if (length >= PlMaxStr)
                return;
            int ch = (sbyte)text[j++];
            if (ch < 0 || ch > 175)
                ch = 32;
            if (ch == esc && lentxt - j >= 1)
            {
                byte test = text[j++];
                if (test == esc)
                    _symbolBuffer[length++] = _fntlkup[(ifont - 1) * _numberchars + ch];
                else if (test == 'u' || test == 'U')
                    _symbolBuffer[length++] = -1;
                else if (test == 'd' || test == 'D')
                    _symbolBuffer[length++] = -2;
                else if (test == 'b' || test == 'B')
                    _symbolBuffer[length++] = -3;
                else if (test == '+')
                    _symbolBuffer[length++] = -4;
                else if (test == '-')
                    _symbolBuffer[length++] = -5;
                else if (test == '(')
                {
                    _symbolBuffer[length] = 0;
                    while (j < lentxt && '0' <= text[j] && text[j] <= '9')
                    {
                        _symbolBuffer[length] = (short)(_symbolBuffer[length] * 10 + text[j] - '0');
                        j++;
                    }

                    length++;
                    if (j < lentxt && text[j] == ')')
                        j++;
                }
                else if (test == 'f' || test == 'F')
                {
                    test = j < lentxt ? text[j] : (byte)0;
                    j++;
                    ifont = 1 + StrPos(FontTypes, char.IsAsciiLetterUpper((char)test) ? char.ToLowerInvariant((char)test) : test);
                    if (ifont == 0 || ifont > _numberfonts)
                        ifont = 1;
                }
                else if (test == 'g' || test == 'G')
                {
                    test = j < lentxt ? text[j] : (byte)0;
                    j++;
                    int ig = StrPos(GreekMnemonic, test) + 1;
                    _symbolBuffer[length++] = _fntlkup[(ifont - 1) * _numberchars + 127 + ig];
                }
            }
            else
            {
                _symbolBuffer[length++] = _fntlkup[(ifont - 1) * _numberchars + ch];
            }
        }
    }

    private static byte[] Bytes(string text) => Encoding.UTF8.GetBytes(text);

    /// <summary><c>plstrl</c>: the length of the text in millimetres.</summary>
    internal float Strl(string text)
    {
        Gchr(out _, out float ht);
        float dscale = (float)(0.05 * ht);
        float scale = dscale;
        float width = 0.0f, xorg = 0.0f;
        int level = 0;
        Deco(out int length, Bytes(text));
        for (int i = 0; i < length; i++)
        {
            int ch = _symbolBuffer[i];
            if (ch == -1)
            {
                level++;
                scale = (float)(dscale * Math.Pow(0.75, Math.Abs(level)));
            }
            else if (ch == -2)
            {
                level--;
                scale = (float)(dscale * Math.Pow(0.75, Math.Abs(level)));
            }
            else if (ch == -3)
            {
                xorg -= width * scale;
            }
            else if (ch == -4 || ch == -5)
            {
            }
            else if (Cvec(ch, out var g) != 0)
            {
                width = g![3] - g[2];
                xorg += width * scale;
            }
        }

        return xorg;
    }

    private void Str(int baseVal, float[] xform, int refx, int refy, string text)
    {
        Gchr(out _, out float ht);
        float dscale = (float)(0.05 * ht);
        float scale = dscale;
        float width = 0.0f, xorg = 0.0f, yorg = 0.0f;
        int level = 0, oline = 0, uline = 0;
        int style = Nms;
        Nms = 0;
        Deco(out int length, Bytes(text));
        var symbol = (short[])_symbolBuffer.Clone();
        for (int i = 0; i < length; i++)
        {
            int ch = symbol[i];
            if (ch == -1)
            {
                level++;
                yorg = (float)(yorg + 16.0 * scale);
                scale = (float)(dscale * Math.Pow(0.75, Math.Abs(level)));
            }
            else if (ch == -2)
            {
                level--;
                scale = (float)(dscale * Math.Pow(0.75, Math.Abs(level)));
                yorg = (float)(yorg - 16.0 * scale);
            }
            else if (ch == -3)
                xorg -= width * scale;
            else if (ch == -4)
                oline = oline == 0 ? 1 : 0;
            else if (ch == -5)
                uline = uline == 0 ? 1 : 0;
            else if (Cvec(ch, out var g) != 0)
                PlChar(g!, xform, baseVal, oline, uline, refx, refy, scale, Xpmm, Ypmm, ref xorg, ref yorg, out width);
        }

        Nms = style;
    }

    private void PlChar(sbyte[] vxygrid, float[] xform, int baseVal, int oline, int uline, int refx, int refy, float scale, float xpmm, float ypmm, ref float xorg, ref float yorg, out float width)
    {
        int xbase = vxygrid[2];
        width = vxygrid[3] - xbase;
        int ybase, ydisp;
        if (baseVal == 0)
        {
            ybase = 0;
            ydisp = vxygrid[0];
        }
        else
        {
            ybase = vxygrid[0];
            ydisp = 0;
        }

        int k = 4;
        bool penup = true;
        var llx = new int[StLen];
        var lly = new int[StLen];
        int l = 0;
        float x, y;
        int lx, ly;
        for (; ; )
        {
            int cx = vxygrid[k++];
            int cy = vxygrid[k++];
            if (cx == 64 && cy == 64)
            {
                if (l != 0)
                {
                    PDraPhyPoly(llx, lly, l);
                    l = 0;
                }

                break;
            }

            if (cx == 64 && cy == 0)
            {
                if (l != 0)
                {
                    PDraPhyPoly(llx, lly, l);
                    l = 0;
                }

                penup = true;
            }
            else
            {
                x = xorg + (cx - xbase) * scale;
                y = yorg + (cy - ybase) * scale;
                lx = refx + Round(xpmm * (xform[0] * x + xform[1] * y));
                ly = refy + Round(ypmm * (xform[2] * x + xform[3] * y));
                if (penup)
                {
                    if (l != 0)
                    {
                        PDraPhyPoly(llx, lly, l);
                        l = 0;
                    }

                    llx[l] = lx;
                    lly[l++] = ly;
                    PMovPhy(lx, ly);
                    penup = false;
                }
                else
                {
                    llx[l] = lx;
                    lly[l++] = ly;
                }
            }
        }

        if (oline != 0)
        {
            x = xorg;
            y = (float)(yorg + (30 + ydisp) * scale);
            lx = refx + Round(xpmm * (xform[0] * x + xform[1] * y));
            ly = refy + Round(ypmm * (xform[2] * x + xform[3] * y));
            PMovPhy(lx, ly);
            x = xorg + width * scale;
            lx = refx + Round(xpmm * (xform[0] * x + xform[1] * y));
            ly = refy + Round(ypmm * (xform[2] * x + xform[3] * y));
            PDraPhy(lx, ly);
        }

        if (uline != 0)
        {
            x = xorg;
            y = (float)(yorg + (-5 + ydisp) * scale);
            lx = refx + Round(xpmm * (xform[0] * x + xform[1] * y));
            ly = refy + Round(ypmm * (xform[2] * x + xform[3] * y));
            PMovPhy(lx, ly);
            x = xorg + width * scale;
            lx = refx + Round(xpmm * (xform[0] * x + xform[1] * y));
            ly = refy + Round(ypmm * (xform[2] * x + xform[3] * y));
            PDraPhy(lx, ly);
        }

        xorg = xorg + width * scale;
    }

    // ---- symbols
    private void Hrsh(int ch, int x, int y)
    {
        if (DevText && DevUnicode && !DevHrshsym)
            throw new PlExitException("plhrsh: the symbols of a device that draws them as text are not ported");
        Hrsh2(ch, x, y);
    }

    private void Hrsh2(int ch, int x, int y)
    {
        bool penup = true;
        float scale = (float)(0.05 * SymHt);
        if (Cvec(ch, out var v) == 0)
        {
            PMovPhy(x, y);
            return;
        }

        int style = Nms;
        Nms = 0;
        float xscale = scale * Xpmm, yscale = scale * Ypmm;
        int k = 4;
        var llx = new int[StLen];
        var lly = new int[StLen];
        int l = 0;
        for (; ; )
        {
            int cx = v![k++];
            int cy = v[k++];
            if (cx == 64 && cy == 64)
            {
                if (l != 0)
                {
                    PDraPhyPoly(llx, lly, l);
                    l = 0;
                }

                PMovPhy(x, y);
                Nms = style;
                return;
            }
            else if (cx == 64 && cy == 0)
            {
                penup = true;
            }
            else if (penup)
            {
                if (l != 0)
                {
                    PDraPhyPoly(llx, lly, l);
                    l = 0;
                }

                llx[l] = Round(x + xscale * cx);
                lly[l++] = Round(y + yscale * cy);
                PMovPhy(llx[l - 1], lly[l - 1]);
                penup = false;
            }
            else
            {
                llx[l] = Round(x + xscale * cx);
                lly[l++] = Round(y + yscale * cy);
            }
        }
    }

    /// <summary><c>plpoin</c>.</summary>
    internal void Poin(int n, float[] x, float[] y, int code)
    {
        if (Level < 3)
        {
            Abort("plpoin: Please set up window first");
            return;
        }

        if (code < -1 || code > 127)
        {
            Abort("plpoin: Invalid code");
            return;
        }

        if (code == -1)
        {
            for (int i = 0; i < n; i++)
                Join(x[i], y[i], x[i], y[i]);
            return;
        }

        int ifont = Cfont;
        if (ifont > _numberfonts)
            ifont = 1;
        int sym = _fntlkup[(ifont - 1) * _numberchars + code];
        for (int i = 0; i < n; i++)
            Hrsh(sym, WcPcx(x[i]), WcPcy(y[i]));
    }

    // ---- text (plsym.c plmtex, plptex; plcore.c plP_text)
    private static int StIndex(string str1, string str2) => str1.IndexOf(str2, StringComparison.Ordinal);

    private static bool StSearch(string str, char chr) => str.Contains(chr, StringComparison.Ordinal) || str.Contains(char.ToUpperInvariant(chr), StringComparison.Ordinal);

    /// <summary><c>plmtex</c>.</summary>
    internal void Mtex(string side, float disp, float pos, float just, string text)
    {
        if (Level < 2)
        {
            Abort("plmtex: Please set up viewport first");
            return;
        }

        int clpxmi = ClpXmi, clpxma = ClpXma, clpymi = ClpYmi, clpyma = ClpYma;
        ClpXmi = SppXmi;
        ClpXma = SppXma;
        ClpYmi = SppYmi;
        ClpYma = SppYma;
        bool vert;
        float xdv, ydv, dispx, dispy;
        if (StIndex(side, "BV") != -1 || StIndex(side, "bv") != -1)
        {
            vert = true;
            xdv = VpdXmi + (VpdXma - VpdXmi) * pos;
            ydv = VpdYmi;
            dispx = 0;
            dispy = -disp;
        }
        else if (StIndex(side, "TV") != -1 || StIndex(side, "tv") != -1)
        {
            vert = true;
            xdv = VpdXmi + (VpdXma - VpdXmi) * pos;
            ydv = VpdYma;
            dispx = 0;
            dispy = disp;
        }
        else if (StSearch(side, 'b'))
        {
            vert = false;
            xdv = VpdXmi + (VpdXma - VpdXmi) * pos;
            ydv = VpdYmi;
            dispx = 0;
            dispy = -disp;
        }
        else if (StSearch(side, 't'))
        {
            vert = false;
            xdv = VpdXmi + (VpdXma - VpdXmi) * pos;
            ydv = VpdYma;
            dispx = 0;
            dispy = disp;
        }
        else if (StIndex(side, "LV") != -1 || StIndex(side, "lv") != -1)
        {
            vert = false;
            xdv = VpdXmi;
            ydv = VpdYmi + (VpdYma - VpdYmi) * pos;
            dispx = -disp;
            dispy = 0;
        }
        else if (StIndex(side, "RV") != -1 || StIndex(side, "rv") != -1)
        {
            vert = false;
            xdv = VpdXma;
            ydv = VpdYmi + (VpdYma - VpdYmi) * pos;
            dispx = disp;
            dispy = 0;
        }
        else if (StSearch(side, 'l'))
        {
            vert = true;
            xdv = VpdXmi;
            ydv = VpdYmi + (VpdYma - VpdYmi) * pos;
            dispx = -disp;
            dispy = 0;
        }
        else if (StSearch(side, 'r'))
        {
            vert = true;
            xdv = VpdXma;
            ydv = VpdYmi + (VpdYma - VpdYmi) * pos;
            dispx = disp;
            dispy = 0;
        }
        else
        {
            ClpXmi = clpxmi;
            ClpXma = clpxma;
            ClpYmi = clpymi;
            ClpYma = clpyma;
            return;
        }

        float[] xform = vert ? [0.0f, -1.0f, 1.0f, 0.0f] : [1.0f, 0.0f, 0.0f, 1.0f];
        Gchr(out _, out float chrht);
        float shift = just == 0.0 ? 0.0f : Strl(text) * just;
        float xmm = DcMmx(xdv) + dispx * chrht;
        float ymm = DcMmy(ydv) + dispy * chrht;
        float refxmm = xmm - shift * xform[0];
        float refymm = ymm - shift * xform[2];
        int x = MmPcx(xmm), y = MmPcy(ymm), refx = MmPcx(refxmm), refy = MmPcy(refymm);
        PText(0, just, xform, x, y, refx, refy, text);
        ClpXmi = clpxmi;
        ClpXma = clpxma;
        ClpYmi = clpymi;
        ClpYma = clpyma;
    }

    /// <summary><c>plptex</c>.</summary>
    internal void Ptex(float wx, float wy, float dx, float dy, float just, string text)
    {
        if (Level < 3)
        {
            Abort("plptex: Please set up window first");
            return;
        }

        if (dx == 0.0 && dy == 0.0)
        {
            dx = 1.0f;
            dy = 0.0f;
        }

        float cc = WmXscl * dx;
        float ss = WmYscl * dy;
        float diag = (float)Math.Sqrt(cc * cc + ss * ss);
        cc /= diag;
        ss /= diag;
        float[] xform = [cc, -ss, ss, cc];
        float xdv = WcDcx(wx), ydv = WcDcy(wy);
        float dispx = 0.0f, dispy = 0.0f;
        Gchr(out _, out float chrht);
        float shift = just == 0.0 ? 0.0f : Strl(text) * just;
        float xmm = DcMmx(xdv) + dispx * chrht;
        float ymm = DcMmy(ydv) + dispy * chrht;
        float refxmm = xmm - shift * xform[0];
        float refymm = ymm - shift * xform[2];
        int x = MmPcx(xmm), y = MmPcy(ymm), refx = MmPcx(refxmm), refy = MmPcy(refymm);
        PText(0, just, xform, x, y, refx, refy, text);
    }

    private static int Text2Num(string text, int at, char end, out uint num)
    {
        int bse = 10, i = 0;
        num = 0;
        if (at + 1 < text.Length && text[at + 1] == 'x')
        {
            bse = 16;
            i = 2;
        }

        while (at + i < text.Length && text[at + i] != end)
        {
            char c = text[at + i];
            num = (uint)(num * bse + (char.IsAsciiDigit(c) ? c - 48 : char.ToUpperInvariant(c) - 65 + 10));
            i++;
        }

        return i;
    }

    private static void Hex2Fci(int hexdigit, int hexpower, ref uint fci)
    {
        hexpower &= 0x7;
        fci &= ~(0xfu << (4 * hexpower));
        fci |= (uint)(hexdigit & 0xf) << (4 * hexpower);
    }

    private static int Text2Fci(string text, int at, out int hexdigit, out int hexpower)
    {
        (string, int, int)[] lookup =
        [
            ("<sans-serif/>", 0, 0), ("<serif/>", 1, 0), ("<monospace/>", 2, 0), ("<script/>", 3, 0), ("<symbol/>", 4, 0),
            ("<upright/>", 0, 1), ("<italic/>", 1, 1), ("<oblique/>", 2, 1), ("<medium/>", 0, 2), ("<bold/>", 1, 2),
        ];
        foreach (var (name, digit, power) in lookup)
        {
            if (string.CompareOrdinal(text, at, name, 0, name.Length) == 0)
            {
                hexdigit = digit;
                hexpower = power;
                return name.Length;
            }
        }

        hexdigit = 0;
        hexpower = 0xf;
        return 0;
    }

    private int HersheyToUnicodeIndex(uint hershey)
    {
        int jlo = -1, jhi = PlplotTables.HersheyToUnicode.Length / 3;
        while (jhi - jlo > 1)
        {
            int jmid = (jlo + jhi) / 2;
            uint v = (uint)PlplotTables.HersheyToUnicode[jmid * 3];
            if (hershey > v)
                jlo = jmid;
            else if (hershey < v)
                jhi = jmid;
            else
                return jmid;
        }

        return -1;
    }

    /// <summary><c>plP_text</c>: a device with text of its own gets the text as unicode with the font changes of the escape sequences; the others get it drawn with the Hershey font.</summary>
    internal void PText(int baseVal, float just, float[] xform, int x, int y, int refx, int refy, string text)
    {
        if (DevText)
        {
            var args = new PlEscText { Base = baseVal, Just = just, Xform = xform, X = x, Y = y, RefX = refx, RefY = refy };
            if (DevUnicode)
            {
                var buf = new List<int>();
                char esc = Gesc();
                uint fci = Fci | FciMark;
                byte[] s = Bytes(text);
                string str = Encoding.Latin1.GetString(s);
                int len = s.Length;
                int j = 0;
                for (int i = 0; i < len; i++)
                {
                    bool skip = false;
                    if (str[i] == esc)
                    {
                        char next = i + 1 < len ? str[i + 1] : '\0';
                        switch (next)
                        {
                            case '(':
                            {
                                i += 2 + Text2Num(str, i + 2, ')', out uint code);
                                int idx = HersheyToUnicodeIndex(code);
                                uint fcisave = fci;
                                Hex2Fci(4, 0, ref fci);
                                Set(buf, j++, (int)fci);
                                Set(buf, j++, idx >= 0 ? PlplotTables.HersheyToUnicode[idx * 3 + 1] : throw new PlExitException("plP_text: the Hershey code of the escape sequence is not in the table"));
                                if (buf[j - 1] == esc)
                                    Set(buf, j++, esc);
                                fci = fcisave;
                                Set(buf, j, (int)fci);
                                skip = true;
                                break;
                            }

                            case '[':
                            {
                                i += 2 + Text2Num(str, i + 2, ']', out uint code);
                                uint fcisave = fci;
                                Hex2Fci(4, 0, ref fci);
                                Set(buf, j++, (int)fci);
                                Set(buf, j++, (int)code);
                                if (buf[j - 1] == esc)
                                    Set(buf, j++, esc);
                                fci = fcisave;
                                Set(buf, j, (int)fci);
                                skip = true;
                                break;
                            }

                            case '<':
                                if (i + 2 < len && '0' <= str[i + 2] && str[i + 2] <= '9')
                                {
                                    i += 2 + Text2Num(str, i + 2, '>', out uint code);
                                    if ((code & FciMark) != 0)
                                    {
                                        fci = code;
                                    }
                                    else
                                    {
                                        Hex2Fci((int)((code >> 4) & 0xf), (int)(code & 0x7), ref fci);
                                    }

                                    Set(buf, j, (int)fci);
                                    skip = true;
                                }
                                else
                                {
                                    i += Text2Fci(str, i + 1, out int hexdigit, out int hexpower);
                                    if (hexpower < 7)
                                    {
                                        Hex2Fci(hexdigit, hexpower, ref fci);
                                        Set(buf, j, (int)fci);
                                        skip = true;
                                    }
                                }

                                break;
                            case 'f':
                            case 'F':
                            {
                                char kind = i + 2 < len ? str[i + 2] : '\0';
                                uint f = FciMark;
                                bool ok = true;
                                if (kind == 'n') Hex2Fci(0, 0, ref f);
                                else if (kind == 'r') Hex2Fci(1, 0, ref f);
                                else if (kind == 'i') { Hex2Fci(1, 1, ref f); Hex2Fci(1, 0, ref f); }
                                else if (kind == 's') Hex2Fci(3, 0, ref f);
                                else ok = false;
                                if (ok)
                                {
                                    fci = f;
                                    i += 2;
                                    Set(buf, j, (int)fci);
                                    skip = true;
                                }
                                else
                                {
                                    fci = 0;      // PL_FCI_IMPOSSIBLE stays in the variable of the library
                                }

                                break;
                            }

                            case 'g':
                            case 'G':
                            {
                                uint fcisave = fci;
                                Hex2Fci(4, 0, ref fci);
                                Set(buf, j++, (int)fci);
                                int ig = i + 2 < len ? StrPos(GreekMnemonic, str[i + 2]) : -1;
                                if (ig >= 0)
                                {
                                    if (ig >= 24)
                                        ig = ig + 100 - 24;
                                    int idx = HersheyToUnicodeIndex((uint)(ig + 527));
                                    Set(buf, j++, idx >= 0 ? PlplotTables.HersheyToUnicode[idx * 3 + 1] : throw new PlExitException("plP_text: the Hershey code of the escape sequence is not in the table"));
                                }
                                else
                                {
                                    Set(buf, j++, 0);
                                }

                                i += 2;
                                skip = true;
                                fci = fcisave;
                                Set(buf, j, (int)fci);
                                break;
                            }
                        }
                    }

                    if (!skip)
                    {
                        int unichar = Utf8ToUcs4(s, ref i, text);
                        Set(buf, j, unichar);
                        if (buf[j] == esc && i + 1 < len && str[i + 1] == esc)
                        {
                            i++;
                            Set(buf, ++j, esc);
                        }
                    }

                    j++;
                }

                if (j > 0)
                {
                    args.Unicode = [.. buf];
                    args.UnicodeLen = j;
                }
                else
                {
                    return;
                }
            }

            PEsc(PlescHasText, args);
        }
        else
        {
            Str(baseVal, xform, refx, refy, text);
        }
    }

    private static void Set(List<int> buf, int at, int value)
    {
        while (buf.Count <= at)
            buf.Add(0);
        buf[at] = value;
    }

    // utf8_to_ucs4: i is the index of the first byte; on return the index of the last byte read
    private static int Utf8ToUcs4(byte[] s, ref int i, string text)
    {
        byte first = s[i];
        int cnt;
        uint ch;
        if ((first & 0x80) == 0x00) { ch = (uint)(first & 0x7F); cnt = 0; }
        else if ((first & 0xE0) == 0xC0) { ch = (uint)(first & 0x1F); cnt = 1; }
        else if ((first & 0xF0) == 0xE0) { ch = (uint)(first & 0x0F); cnt = 2; }
        else if ((first & 0xF8) == 0xF0) { ch = (uint)(first & 0x07); cnt = 3; }
        else if ((first & 0xFC) == 0xF8) { ch = (uint)(first & 0x03); cnt = 4; }
        else if ((first & 0xFE) == 0xFC) { ch = (uint)(first & 0x01); cnt = 5; }
        else
            throw new PlExitException("UTF-8 string is malformed: " + text);
        int p = i + 1;
        while (cnt > 0)
        {
            if (p >= s.Length || (s[p] & 0xC0) != 0x80)
                throw new PlExitException("UTF-8 string is malformed: " + text);
            ch = (ch << 6) | (uint)(s[p] & 0x3F);
            p++;
            cnt--;
        }

        i = p - 1;
        return (int)ch;
    }

    // ---- axes (plbox.c, pldtik.c)
    private static readonly float[] XLog = [0.301030f, 0.477121f, 0.602060f, 0.698970f, 0.778151f, 0.845098f, 0.903090f, 0.954243f];

    private void GetVpw(out float xmi, out float xma, out float ymi, out float yma)
    {
        float vpwxmin = VpwXmi, vpwxmax = VpwXma, vpwymin = VpwYmi, vpwymax = VpwYma;
        xmi = vpwxmax > vpwxmin ? vpwxmin : vpwxmax;
        xma = vpwxmax > vpwxmin ? vpwxmax : vpwxmin;
        ymi = vpwymax > vpwymin ? vpwymin : vpwymax;
        yma = vpwymax > vpwymin ? vpwymax : vpwymin;
    }

    private static bool Betw(float ix, float ia, float ib) => ia <= ib ? ix >= ia && ix <= ib : ix >= ib && ix <= ia;

    /// <summary><c>plbox</c> (the options of <c>ajGraphicsPlenv</c>: b c t s i m n g; the axis through zero, the logarithmic axes and the fixed point labels are not used by the programs).</summary>
    internal void Box(string xopt, float xtick, int nxsub, string yopt, float ytick, int nysub)
    {
        if (Level < 3)
        {
            Abort("plbox: Please set up window first");
            return;
        }

        int lxmin = ClpXmi, lxma = ClpXma, lymin = ClpYmi, lyma = ClpYma;
        ClpXmi = PhyXmi;
        ClpXma = PhyXma;
        ClpYmi = PhyYmi;
        ClpYma = PhyYma;
        foreach (char c in "alfhd")
        {
            if (StSearch(xopt, c) || StSearch(yopt, c))
                throw new PlExitException($"plbox: the option '{c}' is not used by the programs of the port");
        }

        int vppxmi = VppXmi, vppxma = VppXma, vppymi = VppYmi, vppyma = VppYma;
        bool lbx = StSearch(xopt, 'b'), lcx = StSearch(xopt, 'c'), lgx = StSearch(xopt, 'g'), lix = StSearch(xopt, 'i'), lsx = StSearch(xopt, 's'), ltx = StSearch(xopt, 't');
        bool lby = StSearch(yopt, 'b'), lcy = StSearch(yopt, 'c'), lgy = StSearch(yopt, 'g'), liy = StSearch(yopt, 'i'), lsy = StSearch(yopt, 's'), lty = StSearch(yopt, 't');
        int xmajor = Math.Max(Round(MajHt * Ypmm), 1);
        int ymajor = Math.Max(Round(MajHt * Xpmm), 1);
        int xminor = Math.Max(Round(MinHt * Ypmm), 1);
        int yminor = Math.Max(Round(MinHt * Xpmm), 1);
        int nxsub1 = nxsub, nysub1 = nysub;
        float xtick1 = xtick, ytick1 = ytick;
        GetVpw(out float vpwxmi, out float vpwxma, out float vpwymi, out float vpwyma);
        if (ltx || lgx)
            Dtik(vpwxmi, vpwxma, ref xtick1, ref nxsub1);
        if (lty || lgy)
            Dtik(vpwymi, vpwyma, ref ytick1, ref nysub1);
        int i1x, i2x, i3x, i4x, i1y, i2y, i3y, i4y;
        if (lix)
        {
            i1x = xminor; i2x = 0; i3x = xmajor; i4x = 0;
        }
        else
        {
            i1x = 0; i2x = xminor; i3x = 0; i4x = xmajor;
        }

        if (liy)
        {
            i1y = yminor; i2y = 0; i3y = ymajor; i4y = 0;
        }
        else
        {
            i1y = 0; i2y = yminor; i3y = 0; i4y = ymajor;
        }

        float tp, tn, temp;
        if (lbx)
        {
            PMovPhy(vppxmi, vppymi);
            if (ltx)
            {
                tp = (float)(xtick1 * Math.Floor(vpwxmi / xtick1));
                for (; ; )
                {
                    tn = tp + xtick1;
                    if (lsx)
                    {
                        for (int i = 1; i <= nxsub1 - 1; i++)
                        {
                            temp = tp + i * xtick1 / nxsub1;
                            if (Betw(temp, vpwxmi, vpwxma))
                                XTik(WcPcx(temp), vppymi, i1x, i2x);
                        }
                    }

                    if (!Betw(tn, vpwxmi, vpwxma))
                        break;
                    XTik(WcPcx(tn), vppymi, i3x, i4x);
                    tp = tn;
                }
            }

            PDraPhy(vppxma, vppymi);
        }

        if (lcy)
        {
            PMovPhy(vppxma, vppymi);
            if (lty)
            {
                tp = (float)(ytick1 * Math.Floor(vpwymi / ytick1));
                for (; ; )
                {
                    tn = tp + ytick1;
                    if (lsy)
                    {
                        for (int i = 1; i <= nysub1 - 1; i++)
                        {
                            temp = tp + i * ytick1 / nysub1;
                            if (Betw(temp, vpwymi, vpwyma))
                                YTik(vppxma, WcPcy(temp), i2y, i1y);
                        }
                    }

                    if (!Betw(tn, vpwymi, vpwyma))
                        break;
                    YTik(vppxma, WcPcy(tn), i4y, i3y);
                    tp = tn;
                }
            }

            PDraPhy(vppxma, vppyma);
        }

        if (lcx)
        {
            PMovPhy(vppxma, vppyma);
            if (ltx)
            {
                tp = (float)(xtick1 * (Math.Floor(vpwxma / xtick1) + 1));
                for (; ; )
                {
                    tn = tp - xtick1;
                    if (lsx)
                    {
                        for (int i = nxsub1 - 1; i >= 1; i--)
                        {
                            temp = tn + i * xtick1 / nxsub1;
                            if (Betw(temp, vpwxmi, vpwxma))
                                XTik(WcPcx(temp), vppyma, i2x, i1x);
                        }
                    }

                    if (!Betw(tn, vpwxmi, vpwxma))
                        break;
                    XTik(WcPcx(tn), vppyma, i4x, i3x);
                    tp = tn;
                }
            }

            PDraPhy(vppxmi, vppyma);
        }

        if (lby)
        {
            PMovPhy(vppxmi, vppyma);
            if (lty)
            {
                tp = (float)(ytick1 * (Math.Floor(vpwyma / ytick1) + 1));
                for (; ; )
                {
                    tn = tp - ytick1;
                    if (lsy)
                    {
                        for (int i = nysub1 - 1; i >= 1; i--)
                        {
                            temp = tn + i * ytick1 / nysub1;
                            if (Betw(temp, vpwymi, vpwyma))
                                YTik(vppxmi, WcPcy(temp), i1y, i2y);
                        }
                    }

                    if (!Betw(tn, vpwymi, vpwyma))
                        break;
                    YTik(vppxmi, WcPcy(tn), i3y, i4y);
                    tp = tn;
                }
            }

            PDraPhy(vppxmi, vppymi);
        }

        GridBox(xopt, xtick1, yopt, ytick1);
        LabelBox(xopt, xtick1, yopt, ytick1);
        ClpXmi = lxmin;
        ClpXma = lxma;
        ClpYmi = lymin;
        ClpYma = lyma;
    }

    private void GridBox(string xopt, float xtick1, string yopt, float ytick1)
    {
        bool lgx = StSearch(xopt, 'g'), lgy = StSearch(yopt, 'g');
        float tspace = 0.1f;
        GetVpw(out float vpwxmi, out float vpwxma, out float vpwymi, out float vpwyma);
        float tn, tcrit;
        if (lgx)
        {
            for (tn = (float)(xtick1 * Math.Floor(vpwxmi / xtick1)); tn <= vpwxma; tn += xtick1)
            {
                tcrit = xtick1 * tspace;
                if (Betw(tn, vpwxmi + tcrit, vpwxma - tcrit))
                    Join(tn, vpwymi, tn, vpwyma);
            }
        }

        if (lgy)
        {
            for (tn = (float)(ytick1 * Math.Floor(vpwymi / ytick1)); tn <= vpwyma; tn += ytick1)
            {
                tcrit = ytick1 * tspace;
                if (Betw(tn, vpwymi + tcrit, vpwyma - tcrit))
                    Join(vpwxmi, tn, vpwxma, tn);
            }
        }
    }

    private void LabelBox(string xopt, float xtick1, string yopt, float ytick1)
    {
        bool lix = StSearch(xopt, 'i'), lmx = StSearch(xopt, 'm'), lnx = StSearch(xopt, 'n'), ltx = StSearch(xopt, 't');
        bool liy = StSearch(yopt, 'i'), lmy = StSearch(yopt, 'm'), lny = StSearch(yopt, 'n'), lty = StSearch(yopt, 't'), lvy = StSearch(yopt, 'v');
        GetVpw(out float vpwxmi, out float vpwxma, out float vpwymi, out float vpwyma);
        float vpwxmin = VpwXmi, vpwxmax = VpwXma, vpwymin = VpwYmi, vpwymax = VpwYma;
        float pos, tn, tp, offset, height;
        if ((lmx || lnx) && ltx)
        {
            Dprec(vpwxmi, vpwxma, xtick1, false, out int xmode, out int xprec, Xdigmax, out int xscale);
            tp = (float)(xtick1 * (1.0 + Math.Floor(vpwxmi / xtick1)));
            for (tn = tp; Betw(tn, vpwxmi, vpwxma); tn += xtick1)
            {
                string str = Form(tn, xscale, xprec);
                height = lix ? 1.75f : 1.5f;
                pos = vpwxmax > vpwxmin ? (tn - vpwxmi) / (vpwxma - vpwxmi) : (vpwxma - tn) / (vpwxma - vpwxmi);
                if (lnx)
                    Mtex("b", height, pos, 0.5f, str);
                if (lmx)
                    Mtex("t", height, pos, 0.5f, str);
            }

            Xdigits = 2;
            if (xmode != 0)
            {
                pos = 1.0f;
                height = 3.2f;
                string str = $"(x10#u{xscale}#d)";
                if (lnx)
                    Mtex("b", height, pos, 0.5f, str);
                if (lmx)
                    Mtex("t", height, pos, 0.5f, str);
            }
        }

        if ((lmy || lny) && lty)
        {
            Dprec(vpwymi, vpwyma, ytick1, false, out int ymode, out int yprec, Ydigmax, out int yscale);
            int ydigits = 0;
            tp = (float)(ytick1 * (1.0 + Math.Floor(vpwymi / ytick1)));
            for (tn = tp; Betw(tn, vpwymi, vpwyma); tn += ytick1)
            {
                string str = Form(tn, yscale, yprec);
                pos = vpwymax > vpwymin ? (tn - vpwymi) / (vpwyma - vpwymi) : (vpwyma - tn) / (vpwyma - vpwymi);
                if (lny)
                {
                    if (lvy)
                    {
                        height = liy ? 1.0f : 0.5f;
                        Mtex("lv", height, pos, 1.0f, str);
                    }
                    else
                    {
                        height = liy ? 1.75f : 1.5f;
                        Mtex("l", height, pos, 0.5f, str);
                    }
                }

                if (lmy)
                {
                    if (lvy)
                    {
                        height = liy ? 1.0f : 0.5f;
                        Mtex("rv", height, pos, 0.0f, str);
                    }
                    else
                    {
                        height = liy ? 1.75f : 1.5f;
                        Mtex("r", height, pos, 0.5f, str);
                    }
                }

                ydigits = Math.Max(ydigits, str.Length);
            }

            if (!lvy)
                ydigits = 2;
            Ydigits = ydigits;
            if (ymode != 0)
            {
                string str = $"(x10#u{yscale}#d)";
                offset = 0.02f;
                height = 2.0f;
                if (lny)
                {
                    pos = 0.0f - offset;
                    Mtex("t", height, pos, 1.0f, str);
                }

                if (lmy)
                {
                    pos = 1.0f + offset;
                    Mtex("t", height, pos, 0.0f, str);
                }
            }
        }
    }

    private string Form(float value, int scale, int prec)
    {
        if (Setpre != 0)
            prec = Precis;
        if (scale != 0)
            value = (float)(value / Math.Pow(10.0, scale));
        double scale2 = Math.Pow(10.0, prec);
        value = (float)(Math.Floor(value * scale2 + .5) / scale2);
        return CFormat.Fixed(value, prec);
    }

    internal static void Dtik(float vmin, float vmax, ref float tick, ref int nsubt)
    {
        float t1 = (float)Math.Log10(Math.Abs(vmax - vmin));
        int np = (int)(float)Math.Floor(t1);
        t1 -= np;
        float t2;
        int ns;
        if (t1 > 0.7781512503)
        {
            t2 = 2.0f;
            ns = 4;
        }
        else if (t1 > 0.4771212549)
        {
            t2 = 1.0f;
            ns = 5;
        }
        else if (t1 > 0.1760912591)
        {
            t2 = 5.0f;
            ns = 5;
            np--;
        }
        else
        {
            t2 = 2.0f;
            ns = 4;
            np--;
        }

        float tickReasonable = (float)(t2 * Math.Pow(10.0, np));
        if (tick == 0)
        {
            tick = (float)(t2 * Math.Pow(10.0, np));
        }
        else
        {
            tick = Math.Abs(tick);
            if (tick < 1.0e-4 * tickReasonable)
                throw new PlExitException("pldtik: magnitude of specified tick spacing is much too small");
        }

        if (nsubt == 0)
            nsubt = ns;
        nsubt = Math.Abs(nsubt);
    }

    internal static void Dprec(float vmin, float vmax, float tick, bool lf, out int mode, out int prec, int digmax, out int scale)
    {
        mode = 0;
        scale = 0;
        prec = 0;
        if (digmax == 0)
            digmax = 5;
        float chosen = Math.Abs(vmax) >= Math.Abs(vmin) ? vmax : vmin;
        float notchosen = Math.Abs(vmax) >= Math.Abs(vmin) ? vmin : vmax;
        float vmod, t0;
        int msd, notmsd;
        if (Math.Abs(chosen) > 0.0)
        {
            vmod = Math.Abs(chosen);
            t0 = (float)Math.Log10(vmod);
            msd = (int)(float)Math.Floor(t0);
        }
        else
        {
            vmod = 1.0f;
            t0 = (float)Math.Log10(vmod);
            msd = (int)(float)Math.Floor(t0);
        }

        if (Math.Abs(notchosen) > 0.0)
            notmsd = (int)(float)Math.Floor((float)Math.Log10(Math.Abs(notchosen)));
        else
            notmsd = msd;
        int digmin, digfix;
        if (msd >= 0)
        {
            digmin = msd + 1;
            digfix = 6;
            if (digmax > 0)
                digfix = Math.Min(digmax, 6);
        }
        else
        {
            digmin = -msd + 2;
            digfix = 4;
            if (digmax > 0)
                digfix = Math.Min(digmax, 4);
        }

        if (chosen < 0.0 || (notchosen < 0.0 && (notmsd == msd || msd <= 0)))
            digmin++;
        if (digmin > digfix && !lf)
        {
            mode = 1;
            scale = msd;
        }

        double funval = Math.Floor(Math.Log10(Math.Abs(tick)));
        int np = (int)funval;
        if (mode != 0)
            prec = msd - np;
        else
            prec = Math.Max(-np, 0);
        if (mode == 0 && digmax > 0 && !lf)
        {
            if (t0 < 0.0)
            {
                if (digmax - 2 - prec < 0)
                {
                    mode = 1;
                    scale = msd;
                }
            }
            else
            {
                prec = Math.Max(Math.Min(prec, digmax - msd - 1), 0);
            }
        }

        if (mode != 0)
        {
            prec = msd - np;
            prec = Math.Max(Math.Min(prec, Math.Max(digmax - 1, 3)), 0);
        }
    }

    // ---- start and end (plcore.c plinit, plend)
    /// <summary><c>plinit</c>.</summary>
    internal void Init()
    {
        if (Level != 0)
            End();
        if (!DevInitialized)
        {
            DevInitialized = true;
            Driver = PlDrivers.Create(DevName) ?? throw new PlExitException("Requested device " + DevName + " not available");
        }

        if (Cmap0.Length == 0)
            Scmap0n();
        if (Cmap1.Length == 0)
            Scmap1n(0);
        PInit();
        PBop();
        Level = 1;
        if (Aspect > 0.0)
        {
            float lx = PhyXlen / Xpmm, ly = PhyYlen / Ypmm;
            CaspFactor = (float)Math.Sqrt((lx / ly) / Aspect);
        }
        else if (FreeAspect && Math.Abs(Math.Cos(DioRot * Math.PI / 2.0)) <= 1.0e-5)
        {
            float lx = PhyXlen / Xpmm, ly = PhyYlen / Ypmm;
            CaspFactor = (float)Math.Sqrt((lx / ly) / (ly / lx));
        }
        else
        {
            CaspFactor = 1.0f;
        }

        Cfont = 1;
        LoadFont();
        PSubpInit();
        if (Xdigmax == 0)
            Xdigmax = 4;
        if (Ydigmax == 0)
            Ydigmax = 4;
        PEsc(PlescGraph, null);
        Col1();
        Nms = 0;
        ClpXmi = PhyXmi;
        ClpXma = PhyXma;
        ClpYmi = PhyYmi;
        ClpYma = PhyYma;
        float llx = PhyXlen / Xpmm, lly = PhyYlen / Ypmm;
        AspDev = llx / lly;
        DiIni();
        PSetpxl(Xpmm * CaspFactor, Ypmm / CaspFactor);
    }

    // plcol(1): plcol0(1)
    private void Col1() => Col0(1);

    /// <summary><c>plend</c> (<c>plend1</c> of the stream).</summary>
    internal void End()
    {
        if (Level > 0)
        {
            PEop();
            PTidy();
            Level = 0;
        }

        // plend1 frees the names and zeroes the stream: a second GetOutfiles finds no file
        FileName = null;
        BaseName = null;
        Ext = null;
        Member = 0;
        Family = 0;
    }
}
