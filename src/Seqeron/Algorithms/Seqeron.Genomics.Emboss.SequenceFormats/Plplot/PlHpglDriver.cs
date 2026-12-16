// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/hpgl.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The HPGL drivers: <c>hp7470</c>, <c>hp7580</c> and <c>lj_hpgl</c> (the same functions, other limits and other start of the file).</summary>
internal sealed class PlHpglDriver(string device) : PlDriver
{
    private const int MinWidth = 1, MaxWidth = 10, DefWidth = 1;
    private static readonly int[] HColMap = [6, 1, 2, 3, 4, 5, 6, 7, 8, 4, 4, 8, 8, 5, 5, 7];
    private int _xold = PlStream.PlUndefined, _yold = PlStream.PlUndefined;

    public override string DevName => device;

    public override void Init(PlStream pls)
    {
        int xmin, xmax, ymin, ymax;
        switch (device)
        {
            case "hp7470":
                pls.Color = 1;
                (xmin, xmax, ymin, ymax) = (0, 10299, 0, 7649);
                break;
            case "hp7580":
                pls.Color = 1;
                (xmin, xmax, ymin, ymax) = (-4500, 4500, -2790, 2790);
                break;
            default:
                (xmin, xmax, ymin, ymax) = (0, 11000, 500, 7700);
                break;
        }

        if (pls.Width == 0)
            pls.Width = 1;
        pls.FamInit();
        pls.OpenFile();
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        pls.PSetpxl(40.0f, 40.0f);
        pls.PSetphy(xmin, xmax, ymin, ymax);
        var o = pls.OutFile!;
        switch (device)
        {
            case "hp7470":
                o.Put("\u001b.I200;;17:\u001b.N;19:\u001b.M;;;10:IN;\n");
                break;
            case "hp7580":
                o.Put("\u001b.I200;;17:\u001b.N;19:\u001b.M;;;10:IN;\n");
                o.Put("RO90;IP;SP4;PA;\n");
                break;
            default:
                o.Put("\u001b*T300R\u001b%1B;\u001b.I200;;17:\u001b.N;19:\u001b.M;;;10:IN;\n");
                o.Put("RO90;IP;PW 0.2;SP 1;PA;");
                break;
        }
    }

    public override void Line(PlStream pls, int x1a, int y1a, int x2a, int y2a)
    {
        var o = pls.OutFile!;
        if (x1a != _xold || y1a != _yold)
        {
            string s = $"PU{x1a} {y1a};";
            o.Put(s);
            pls.Bytecnt += s.Length;
        }

        string t = $"PD{x2a} {y2a}\n";
        o.Put(t);
        pls.Bytecnt += t.Length;
        _xold = x2a;
        _yold = y2a;
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts)
    {
        var o = pls.OutFile!;
        if (xa[0] != _xold || ya[0] != _yold)
        {
            string s = $"PU{xa[0]} {ya[0]};";
            o.Put(s);
            pls.Bytecnt += s.Length;
        }

        for (int i = 1; i < npts; i++)
        {
            string t = $"PD{xa[i]} {ya[i]}\n";
            o.Put(t);
            pls.Bytecnt += t.Length;
        }

        _xold = xa[npts - 1];
        _yold = ya[npts - 1];
    }

    public override void Eop(PlStream pls)
    {
    }

    public override void Bop(PlStream pls)
    {
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        pls.OutFile!.Put("PG;\n");
        if (pls.Termin == 0)
            pls.GetFam();
        pls.Page++;
    }

    public override void Tidy(PlStream pls) => pls.OutFile!.Put("SP0\n");

    public override void State(PlStream pls, int op)
    {
        switch (op)
        {
            case PlStream.PlStateWidth:
            case PlStream.PlStateColor0:
            {
                int width = pls.Width < MinWidth ? DefWidth : pls.Width > MaxWidth ? MaxWidth : pls.Width;
                if (pls.Icol0 < 0 || pls.Icol0 > 15)
                    pls.Stderr.Append("\nInvalid pen selection.");
                else
                    pls.OutFile!.Put($"SP{HColMap[pls.Icol0]} {width}\n");
                break;
            }
        }
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
    }
}
