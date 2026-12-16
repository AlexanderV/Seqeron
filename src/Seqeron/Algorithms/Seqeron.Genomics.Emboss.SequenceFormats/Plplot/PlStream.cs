// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (plcore.c, plctrl.c, plsdef.c, plpage.c, plvpor.c, plwind.c, plcvt.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450 // the port keeps the control flow and the typing of the C sources
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>A colour of the colour map (<c>PLColor</c>).</summary>
internal struct PlColor
{
    public int R, G, B;
}

/// <summary>The text a driver draws (<c>EscText</c>).</summary>
internal sealed class PlEscText
{
    public int Base;
    public float Just;
    public float[] Xform = new float[4];
    public int X, Y, RefX, RefY;
    public int[] Unicode = [];
    public int UnicodeLen;
    public int UnicodeChar;
    public int FontFace;
}

/// <summary>An output file of the library (<c>FILE *</c> opened with <c>"wb+"</c>): a growing buffer that can be rewound and overwritten (the PostScript driver does).</summary>
internal sealed class PlOut
{
    private readonly MemoryStream _ms = new();

    public void Put(byte b) => _ms.WriteByte(b);

    public void Put(string latin1)
    {
        foreach (char c in latin1)
            _ms.WriteByte((byte)c);
    }

    public void Put(byte[] bytes) => _ms.Write(bytes, 0, bytes.Length);

    public void Rewind() => _ms.Position = 0;

    public long Position
    {
        get => _ms.Position;
        set => _ms.Position = value;
    }

    public long Length => _ms.Length;

    public byte[] ToArray() => _ms.ToArray();

    /// <summary>The bytes as a string of Latin-1 characters (how the files of a run are returned).</summary>
    public string Latin1() => Encoding.Latin1.GetString(_ms.GetBuffer(), 0, (int)_ms.Length);
}

/// <summary>The driver of a device (<c>PLDispatchTable</c>).</summary>
internal abstract class PlDriver
{
    /// <summary><c>pl_DevName</c>.</summary>
    public abstract string DevName { get; }

    public abstract void Init(PlStream pls);

    public abstract void Line(PlStream pls, int x1, int y1, int x2, int y2);

    public virtual void Polyline(PlStream pls, short[] x, short[] y, int n)
    {
        for (int i = 0; i < n - 1; i++)
            Line(pls, x[i], y[i], x[i + 1], y[i + 1]);
    }

    public abstract void Eop(PlStream pls);

    public abstract void Bop(PlStream pls);

    public abstract void Tidy(PlStream pls);

    public abstract void State(PlStream pls, int op);

    public abstract void Esc(PlStream pls, int op, PlEscText? text);
}

/// <summary>The program died in the library (<c>plexit</c>: the message is on the error stream, the status is 1).</summary>
internal sealed class PlExitException(string message) : Exception(message);

/// <summary>
/// The plplot stream of the program (<c>PLStream</c>; ajax uses the one stream 0) and the functions of the library the graph code calls. PLFLT is a <c>float</c> (<c>PL_DOUBLE</c> is not defined in the EMBOSS build) and
/// the arithmetic keeps the types of the C source (a float operation stays float, an expression with a double constant is double).
/// </summary>
internal sealed partial class PlStream
{
    // the macros of plplotP.h
    internal const int PlMaxPoly = 256, PlMaxWindows = 64, PlUndefined = -9999999;
    internal const int PlStateWidth = 1, PlStateColor0 = 2, PlStateColor1 = 3, PlStateFill = 4, PlStateCmap0 = 5, PlStateCmap1 = 6;
    internal const int PlescFill = 9, PlescHasText = 20, PlescGraph = 8, PlescText = 7, PlescDash = 19, PlescClear = 18, PlescSwin = 14, PlescDi = 10;
    internal const uint FciMark = 0x80000000;
    internal const string Version = "5.7.2e";

    private static int Round(double a) => a < 0 ? (int)(a - .5) : (int)(a + .5);

    // streams of the run
    internal readonly StringBuilder Stdout = new();
    internal readonly StringBuilder Stderr = new();
    internal readonly Dictionary<string, PlOut> Files = [];
    internal readonly List<string> FileOrder = [];
    internal IReadOnlyDictionary<string, string> RunFiles = new Dictionary<string, string>();
    internal IReadOnlyCollection<string>? ExistingDirectories;
    internal DateTime Now = DateTime.UtcNow;
    /// <summary>The variable <c>DISPLAY</c> of the run; null or empty = <c>XOpenDisplay</c> fails.</summary>
    internal string? Display;

    internal string? Stdin;
    internal int StdinPos;
    internal PlOut? OutFile;
    internal bool OutIsStdout;

    // the state
    internal int Level;
    private int _pageStatus = 2;       // AT_EOP
    internal PlDriver Driver = null!;
    internal string DevName = "";
    internal bool DevText, DevUnicode, DevHrshsym, DevFill0, DevFill1, DevDash, DevSwin, DevDi, DevClear, DevInitialized;
    internal int Color, Page, Family, Member, Finc, Fflen, Bytemax, Bytecnt, Linepos, Termin, Famadv;
    internal string? FileName, BaseName, Ext;
    internal object? Dev;
    internal int Width, Icol0, Patt, Nms, Nps, Cfont = 1;
    internal PlColor[] Cmap0 = [];
    internal PlColor[] Cmap1 = [];
    internal int Ncol1, Ncp1, Icol1;
    private readonly float[] _cp1H = new float[256], _cp1L = new float[256], _cp1S = new float[256], _cp1P = new float[256];
    private readonly int[] _cp1Rev = new int[256];
    internal int Ncol0;
    internal PlColor CurColor;
    internal float Xdpi, Ydpi;
    internal int Xlength, Ylength, Xoffset, Yoffset;
    internal bool PageSet;
    internal int Nsubx, Nsuby, Cursub;
    internal int PhyXmi, PhyXma, PhyYmi, PhyYma, PhyXlen, PhyYlen;
    internal float Xpmm, Ypmm, Umx, Umy;
    internal float SpdXmi, SpdXma, SpdYmi, SpdYma;
    internal int SppXmi, SppXma, SppYmi, SppYma;
    internal float VpdXmi, VpdXma, VpdYmi, VpdYma;
    internal int VppXmi, VppXma, VppYmi, VppYma;
    internal int ClpXmi, ClpXma, ClpYmi, ClpYma;
    internal float VpwXmi, VpwXma, VpwYmi, VpwYma;
    internal float WpXscl, WpXoff, WpYscl, WpYoff;
    internal float WmXscl, WmXoff, WmYscl, WmYoff;
    internal float WdXscl, WdXoff, WdYscl, WdYoff;
    internal float ChrDef, ChrHt, SymDef, SymHt, MajDef, MajHt, MinDef, MinHt;
    internal int CurrX, CurrY;
    internal char Esc = '\0';
    internal uint Fci = FciMark;
    internal int Xdigmax, Xdigits, Ydigmax, Ydigits;
    internal int Setpre, Precis;
    internal float DioRot, Aspect, AspDev, AspOri, CaspFactor = 1;
    internal float Mar, Jx, Jy;
    internal bool FreeAspect;
    internal int DiFilt;
    internal const int PldiMap = 0x01, PldiOri = 0x02, PldiPlt = 0x04, PldiDev = 0x08;
    internal float DioXax, DioXay, DioXb, DioYax, DioYay, DioYb;
    internal float DidXax, DidXb, DidYay, DidYb;
    internal int DiClpXmi, DiClpXma, DiClpYmi, DiClpYma;
    internal int DevNpts, DevCompression;
    internal short[] DevX = [], DevY = [];
    internal int[] Inclin = new int[2], Delta = new int[2];
    private readonly (float dxmi, float dxma, float dymi, float dyma, float wxmi, float wxma, float wymi, float wyma)[] _win = new (float, float, float, float, float, float, float, float)[PlMaxWindows];
    private int _nplwin;
    internal string DevicePrompt = "";
    private bool _warnedFill;
    internal float OriginalChrht, OriginalChrdef;
    internal int Mark0, Space0;

    // the PLStream of the library is cleared; plsdev names the device
    public PlStream(string devName)
    {
        DevName = devName;
    }

    // the mode of the terminal devices (TEXT_MODE 0, GRAPHICS_MODE 1), the sub-type of the device, the flag that stops the pause at the end of a page and the debug flag of the stream
    internal int Graphx, DevMinor, Debug;
    internal bool Nopause;

    /// <summary><c>plgra</c>.</summary>
    internal void Gra()
    {
        if (Level > 0)
            PEsc(PlescGraph, null);
    }

    /// <summary><c>pltext</c>.</summary>
    internal void Text()
    {
        if (Level > 0)
            PEsc(PlescText, null);
    }

    internal void Warn(string message)
    {
        bool wasGfx = false;
        if (Graphx == 1)
        {
            wasGfx = true;
            Text();
        }

        Stderr.Append("\n*** PLPLOT WARNING ***\n");
        if (message.Length > 0)
            Stderr.Append(message).Append('\n');
        if (wasGfx)
            Gra();
    }

    internal void Abort(string message)
    {
        Stderr.Append("\n*** PLPLOT ERROR ***\n");
        if (message.Length > 0)
            Stderr.Append(message).Append(", aborting operation\n");
    }

    // ---- coordinate conversions (plcvt.c)
    internal int DcPcx(float x) => Round(PhyXmi + PhyXlen * x);
    internal int DcPcy(float y) => Round(PhyYmi + PhyYlen * y);
    internal int MmPcx(float x) => Round(PhyXmi + Xpmm * x);
    internal int MmPcy(float y) => Round(PhyYmi + Ypmm * y);
    internal int WcPcx(float x) => Round(WpXoff + WpXscl * x);
    internal int WcPcy(float y) => Round(WpYoff + WpYscl * y);
    internal float PcDcx(int x) => (float)((x - PhyXmi) / (double)PhyXlen);
    internal float PcDcy(int y) => (float)((y - PhyYmi) / (double)PhyYlen);
    internal float MmDcx(float x) => x * Xpmm / Math.Abs(PhyXma - PhyXmi);
    internal float MmDcy(float y) => y * Ypmm / Math.Abs(PhyYma - PhyYmi);
    internal float WcDcx(float x) => WdXoff + WdXscl * x;
    internal float WcDcy(float y) => WdYoff + WdYscl * y;
    internal float ScDcx(float x) => SpdXmi + (SpdXma - SpdXmi) * x;
    internal float ScDcy(float y) => SpdYmi + (SpdYma - SpdYmi) * y;
    internal float DcMmx(float x) => x * Math.Abs(PhyXma - PhyXmi) / Xpmm;
    internal float DcMmy(float y) => y * Math.Abs(PhyYma - PhyYmi) / Ypmm;
    internal float DcScx(float x) => (x - SpdXmi) / (SpdXma - SpdXmi);
    internal float DcScy(float y) => (y - SpdYmi) / (SpdYma - SpdYmi);

    // ---- the drivers' entry points (plcore.c)
    private void PInit()
    {
        _pageStatus = 2;
        Driver.Init(this);
    }

    internal void PEop()
    {
        if (_pageStatus == 2)
            return;
        _pageStatus = 2;
        Driver.Eop(this);
    }

    internal void PBop()
    {
        PSubpInit();
        if (_pageStatus == 0)
            return;
        _pageStatus = 0;
        _nplwin = 0;
        Driver.Bop(this);
    }

    internal void PTidy()
    {
        Driver.Tidy(this);
        OutFile = null;
    }

    internal void PState(int op) => Driver.State(this, op);

    internal void PEsc(int op, PlEscText? text)
    {
        if (op == PlescHasText && DevUnicode && DiFilt != 0 && text is not null)
        {
            var xs = new int[] { text.X };
            var ys = new int[] { text.Y };
            Difilt(xs, ys, 1, out _, out _, out _, out _);
            text.X = xs[0];
            text.Y = ys[0];
        }

        Driver.Esc(this, op, text);
    }

    /// <summary><c>c_plcalc_world</c>: the world coordinates of a position in the device coordinates (the last window of the page that contains it).</summary>
    internal bool CalcWorld(float rx, float ry, out float wx, out float wy)
    {
        int lastwin = _nplwin - 1;
        int firstwin = Math.Max(_nplwin - PlMaxWindows, 0);
        for (int i = lastwin; i >= firstwin; i--)
        {
            var w = _win[i % PlMaxWindows];
            if (rx >= w.dxmi && rx <= w.dxma && ry >= w.dymi && ry <= w.dyma)
            {
                wx = w.wxmi + ((rx - w.dxmi) * (w.wxma - w.wxmi) / (w.dxma - w.dxmi));
                wy = w.wymi + ((ry - w.dymi) * (w.wyma - w.wymi) / (w.dyma - w.dymi));
                return true;
            }
        }

        wx = 0f;
        wy = 0f;
        return false;
    }

    private void PSwin(float dxmi, float dxma, float dymi, float dyma, float wxmi, float wxma, float wymi, float wyma)
    {
        ref var w = ref _win[_nplwin++ % PlMaxWindows];
        w.dxmi = dxmi;
        w.dxma = dxma;
        w.dymi = dymi;
        w.dyma = dyma;
        if (DiFilt != 0)
        {
            var xs = new int[] { DcPcx(w.dxmi), DcPcx(w.dxma) };
            var ys = new int[] { DcPcy(w.dymi), DcPcy(w.dyma) };
            Difilt(xs, ys, 2, out _, out _, out _, out _);
            w.dxmi = PcDcx(xs[0]);
            w.dxma = PcDcx(xs[1]);
            w.dymi = PcDcy(ys[0]);
            w.dyma = PcDcy(ys[1]);
        }

        w.wxmi = wxmi;
        w.wxma = wxma;
        w.wymi = wymi;
        w.wyma = wyma;
        if (DevSwin)
            Driver.Esc(this, PlescSwin, null);
    }

    internal void PLine(short[] x, short[] y)
    {
        _pageStatus = 1;
        if (DiFilt != 0)
        {
            var xs = new int[] { x[0], x[1] };
            var ys = new int[] { y[0], y[1] };
            Difilt(xs, ys, 2, out int cxmi, out int cxma, out int cymi, out int cyma);
            PllClp(xs, ys, 2, cxmi, cxma, cymi, cyma, GrLine);
        }
        else
        {
            GrLine(x, y, 2);
        }
    }

    internal void PPolyline(short[] x, short[] y, int npts)
    {
        _pageStatus = 1;
        if (DiFilt != 0)
        {
            var xs = new int[npts];
            var ys = new int[npts];
            for (int i = 0; i < npts; i++)
            {
                xs[i] = x[i];
                ys[i] = y[i];
            }

            Difilt(xs, ys, npts, out int cxmi, out int cxma, out int cymi, out int cyma);
            PllClp(xs, ys, npts, cxmi, cxma, cymi, cyma, GrPolyline);
        }
        else
        {
            GrPolyline(x, y, npts);
        }
    }

    internal void PFill(short[] x, short[] y, int npts)
    {
        _pageStatus = 1;
        if (Patt == 0 && !DevFill0)
        {
            if (!_warnedFill)
            {
                Warn("Driver does not support hardware solid fills, switching to software fill.\n");
                _warnedFill = true;
            }

            Patt = 8;
            Psty(Patt);
        }

        if (DevFill1)
            Patt = -Math.Abs(Patt);
        if (Patt > 0)
        {
            FillSoft(x, y, npts);
        }
        else if (DiFilt != 0)
        {
            var xs = new int[npts];
            var ys = new int[npts];
            for (int i = 0; i < npts; i++)
            {
                xs[i] = x[i];
                ys[i] = y[i];
            }

            Difilt(xs, ys, npts, out int cxmi, out int cxma, out int cymi, out int cyma);
            PlfClp(xs, ys, npts, cxmi, cxma, cymi, cyma, GrFill);
        }
        else
        {
            GrFill(x, y, npts);
        }
    }

    private void GrLine(short[] x, short[] y, int npts) => Driver.Line(this, x[0], y[0], x[1], y[1]);

    private void GrPolyline(short[] x, short[] y, int npts) => Driver.Polyline(this, x, y, npts);

    private void GrFill(short[] x, short[] y, int npts)
    {
        DevNpts = npts;
        DevX = x;
        DevY = y;
        Driver.Esc(this, PlescFill, null);
    }

    // ---- the device independent filter (plcore.c difilt)
    internal void Difilt(int[] xs, int[] ys, int npts, out int clpxmi, out int clpxma, out int clpymi, out int clpyma)
    {
        if ((DiFilt & PldiOri) != 0)
        {
            for (int i = 0; i < npts; i++)
            {
                int x = (int)(DioXax * xs[i] + DioXay * ys[i] + DioXb);
                int y = (int)(DioYax * xs[i] + DioYay * ys[i] + DioYb);
                xs[i] = x;
                ys[i] = y;
            }
        }

        if ((DiFilt & PldiDev) != 0)
        {
            for (int i = 0; i < npts; i++)
            {
                xs[i] = (int)(DidXax * xs[i] + DidXb);
                ys[i] = (int)(DidYay * ys[i] + DidYb);
            }

            clpxmi = DiClpXmi;
            clpxma = DiClpXma;
            clpymi = DiClpYmi;
            clpyma = DiClpYma;
        }
        else
        {
            clpxmi = PhyXmi;
            clpxma = PhyXma;
            clpymi = PhyYmi;
            clpyma = PhyYma;
        }
    }

    private void SetDefDidev()
    {
        Mar = 0;
        Aspect = 0;
        Jx = 0;
        Jy = 0;
    }

    private void CalcDidev()
    {
        if ((DiFilt & PldiDev) == 0)
            return;
        float lx = PhyXlen / Xpmm;
        float ly = PhyYlen / Ypmm;
        float aspdev = lx / ly;
        float aspect = (DiFilt & PldiOri) != 0 ? AspOri : Aspect;
        if (aspect <= 0)
            aspect = AspDev;
        Mar = Mar > 0.5 ? 0.5f : Mar;
        Mar = Mar < 0.0 ? 0.0f : Mar;
        Jx = Jx > 0.5 ? 0.5f : Jx;
        Jx = Jx < -0.5 ? -0.5f : Jx;
        Jy = Jy > 0.5 ? 0.5f : Jy;
        Jy = Jy < -0.5 ? -0.5f : Jy;
        float xlen = aspect < aspdev ? aspect / aspdev : 1.0f;
        float ylen = aspect < aspdev ? 1.0f : aspdev / aspect;
        xlen = (float)(xlen * (1.0 - 2.0 * Mar));
        ylen = (float)(ylen * (1.0 - 2.0 * Mar));
        float xmin = (float)((1.0 - xlen) * (0.5 + Jx));
        float xmax = xmin + xlen;
        float ymin = (float)((1.0 - ylen) * (0.5 + Jy));
        float ymax = ymin + ylen;
        int pxmin = DcPcx(xmin), pxmax = DcPcx(xmax), pymin = DcPcy(ymin), pymax = DcPcy(ymax);
        int pxlen = Math.Max(1, pxmax - pxmin), pylen = Math.Max(1, pymax - pymin);
        DidXax = (float)(pxlen / (double)PhyXlen);
        DidYay = (float)(pylen / (double)PhyYlen);
        DidXb = pxmin - DidXax * PhyXmi;
        DidYb = pymin - DidYay * PhyYmi;
        DiClpXmi = (int)(DidXax * PhyXmi + DidXb);
        DiClpXma = (int)(DidXax * PhyXma + DidXb);
        DiClpYmi = (int)(DidYay * PhyYmi + DidYb);
        DiClpYma = (int)(DidYay * PhyYma + DidYb);
    }

    private void CalcDiori()
    {
        if ((DiFilt & PldiOri) == 0)
            return;
        float xx0 = (PhyXma + PhyXmi) / 2.0f;
        float yy0 = (PhyYma + PhyYmi) / 2.0f;
        float r11 = (float)Math.Cos(DioRot * Math.PI / 2.0);
        float r21 = (float)Math.Sin(DioRot * Math.PI / 2.0);
        float r12 = -r21;
        float r22 = r11;
        float cost = Math.Abs(r11);
        float sint = Math.Abs(r21);
        float aspect = Aspect;
        if (aspect == 0)
            aspect = AspDev;
        AspOri = FreeAspect ? aspect : (aspect * cost + sint) / (aspect * sint + cost);
        if ((DiFilt & PldiDev) == 0)
        {
            DiFilt |= PldiDev;
            SetDefDidev();
        }

        CalcDidev();
        float lx = PhyXlen;
        float ly = PhyYlen;
        DioXax = r11;
        DioXay = r21 * (lx / ly);
        DioXb = (float)((1.0 - r11) * xx0 - r21 * yy0 * (lx / ly));
        DioYax = r12 * (ly / lx);
        DioYay = r22;
        DioYb = (float)((1.0 - r22) * yy0 - r12 * xx0 * (ly / lx));
    }

    private void DiIni()
    {
        if (Level < 1)
            return;
        if ((DiFilt & PldiOri) != 0)
            CalcDiori();
        else
            DioRot = 0;
        if ((DiFilt & PldiDev) != 0)
            CalcDidev();
        else
            SetDefDidev();
    }

    /// <summary><c>plsdiori</c> (<c>plsori</c>).</summary>
    internal void SetOri(float rot)
    {
        DioRot = rot;
        if (rot == 0)
        {
            DiFilt &= ~PldiOri;
            DiIni();
            return;
        }

        DiFilt |= PldiOri;
        DiIni();
    }

    // ---- the pages and the viewports (plpage.c, plvpor.c, plwind.c)
    internal void PSubpInit()
    {
        if (Nsubx <= 0)
            Nsubx = 1;
        if (Nsuby <= 0)
            Nsuby = 1;
        Cursub = 0;
        float scale = (float)(0.5 * ((PhyXma - PhyXmi) / Xpmm + (PhyYma - PhyYmi) / Ypmm) / 200.0);
        if (DiFilt != 0)       // sic: "plsc->difilt && PLDI_ORI"
        {
            double theta = 0.5 * Math.PI * DioRot;
            float rat = (PhyXma - PhyXmi) / Xpmm / ((PhyYma - PhyYmi) / Ypmm);
            rat = (float)Math.Max(rat, 1.0 / rat);
            rat = (float)(Math.Abs(Math.Cos(theta)) + rat * Math.Abs(Math.Sin(theta)));
            scale /= rat;
        }

        if (Nsuby > 1)
            scale = (float)(scale / Math.Sqrt(Nsuby));
        float sizeChr = 4.0f, sizeSym = 4.0f, sizeMaj = 3.0f, sizeMin = 1.5f;
        ChrDef = ChrHt = sizeChr * scale;
        SymDef = SymHt = sizeSym * scale;
        MajDef = MajHt = sizeMaj * scale;
        MinDef = MinHt = sizeMin * scale;
    }

    private void PSetsub()
    {
        int ix = (Cursub - 1) % Nsubx;
        int iy = Nsuby - (Cursub - 1) / Nsubx;
        SpdXmi = (float)ix / Nsubx;
        SpdXma = (float)(ix + 1) / Nsubx;
        SpdYmi = (float)(iy - 1) / Nsuby;
        SpdYma = (float)iy / Nsuby;
        SppXmi = DcPcx(SpdXmi);
        SppXma = DcPcx(SpdXma);
        SppYmi = DcPcy(SpdYmi);
        SppYma = DcPcy(SpdYma);
        ClpXmi = SppXmi;
        ClpXma = SppXma;
        ClpYmi = SppYmi;
        ClpYma = SppYma;
    }

    /// <summary><c>pladv</c>.</summary>
    internal void Adv(int page)
    {
        if (Level < 1)
        {
            Abort("pladv: Please call plinit first");
            return;
        }

        if (page > 0 && page <= Nsubx * Nsuby)
        {
            Cursub = page;
        }
        else if (page == 0)
        {
            if (Cursub >= Nsubx * Nsuby)
            {
                PEop();
                PBop();
                Cursub = 1;
            }
            else
            {
                Cursub++;
            }
        }
        else
        {
            Abort("pladv: Invalid subpage number");
            return;
        }

        PSetsub();
    }

    /// <summary><c>plssub</c>.</summary>
    internal void Ssub(int nx, int ny)
    {
        if (nx > 0)
            Nsubx = nx;
        if (ny > 0)
            Nsuby = ny;
        if (Level > 0)
            PSubpInit();
    }

    /// <summary><c>plvsta</c>.</summary>
    internal void Vsta()
    {
        if (Level < 1)
        {
            Abort("plvsta: Please call plinit first");
            return;
        }

        float lb = (float)(8.0 * ChrHt), rb = (float)(5.0 * ChrHt), tb = (float)(5.0 * ChrHt), bb = (float)(5.0 * ChrHt);
        float xmin = DcScx(MmDcx(DcMmx(SpdXmi) + lb));
        float xmax = DcScx(MmDcx(DcMmx(SpdXma) - rb));
        float ymin = DcScy(MmDcy(DcMmy(SpdYmi) + tb));
        float ymax = DcScy(MmDcy(DcMmy(SpdYma) - bb));
        Vpor(xmin, xmax, ymin, ymax);
    }

    /// <summary><c>plvpor</c>.</summary>
    internal void Vpor(float xmin, float xmax, float ymin, float ymax)
    {
        if (Level < 1)
        {
            Abort("plvpor: Please call plinit first");
            return;
        }

        if (xmin >= xmax || ymin >= ymax)
        {
            Abort("plvpor: Invalid limits");
            return;
        }

        if (Cursub <= 0 || Cursub > Nsubx * Nsuby)
        {
            Abort("plvpor: Please call pladv or plenv to go to a subpage");
            return;
        }

        VpdXmi = SpdXmi + (SpdXma - SpdXmi) * xmin;
        VpdXma = SpdXmi + (SpdXma - SpdXmi) * xmax;
        VpdYmi = SpdYmi + (SpdYma - SpdYmi) * ymin;
        VpdYma = SpdYmi + (SpdYma - SpdYmi) * ymax;
        VppXmi = DcPcx(VpdXmi);
        VppXma = DcPcx(VpdXma);
        VppYmi = DcPcy(VpdYmi);
        VppYma = DcPcy(VpdYma);
        ClpXmi = Math.Max(VppXmi, PhyXmi);
        ClpXma = Math.Min(VppXma, PhyXma);
        ClpYmi = Math.Max(VppYmi, PhyYmi);
        ClpYma = Math.Min(VppYma, PhyYma);
        Level = 2;
    }

    /// <summary><c>plwind</c>.</summary>
    internal void Wind(float xmin, float xmax, float ymin, float ymax)
    {
        if (Level < 2)
        {
            Abort("plwind: Please set up viewport first");
            return;
        }

        if (xmin == xmax)
        {
            Warn("plwind: Invalid window limits in x.");
            xmin--;
            xmax++;
        }

        if (ymin == ymax)
        {
            Warn("plwind: Invalid window limits in y.");
            ymin--;
            ymax++;
        }

        float dx = (float)((xmax - xmin) * 1.0e-5);
        float dy = (float)((ymax - ymin) * 1.0e-5);
        VpwXmi = xmin - dx;
        VpwXma = xmax + dx;
        VpwYmi = ymin - dy;
        VpwYma = ymax + dy;
        dx = VpwXma - VpwXmi;
        dy = VpwYma - VpwYmi;
        WpXscl = (VppXma - VppXmi) / dx;
        WpXoff = (xmax * VppXmi - xmin * VppXma) / dx;
        WpYscl = (VppYma - VppYmi) / dy;
        WpYoff = (ymax * VppYmi - ymin * VppYma) / dy;
        float mmxmi = DcMmx(VpdXmi), mmxma = DcMmx(VpdXma), mmymi = DcMmy(VpdYmi), mmyma = DcMmy(VpdYma);
        WmXscl = (mmxma - mmxmi) / dx;
        WmXoff = (xmax * mmxmi - xmin * mmxma) / dx;
        WmYscl = (mmyma - mmymi) / dy;
        WmYoff = (ymax * mmymi - ymin * mmyma) / dy;
        WdXscl = WmXscl * Xpmm / (PhyXma - PhyXmi);
        WdXoff = WmXoff * Xpmm / (PhyXma - PhyXmi);
        WdYscl = WmYscl * Ypmm / (PhyYma - PhyYmi);
        WdYoff = WmYoff * Ypmm / (PhyYma - PhyYmi);
        PSwin(VpdXmi, VpdXma, VpdYmi, VpdYma, VpwXmi, VpwXma, VpwYmi, VpwYma);
        Level = 3;
    }

    // ---- the settings (plsdef.c, plctrl.c)
    internal void Schr(float def, float scale)
    {
        if (def != 0.0)
            ChrDef = def;
        ChrHt = scale * ChrDef;
    }

    internal void Wid(int width)
    {
        if (width != Width && width >= 0)
        {
            Width = width;
            if (Level > 0)
                PState(PlStateWidth);
        }
    }

    internal void Psty(int patt)
    {
        if (Level < 1)
        {
            Abort("plpsty: Please call plinit first");
            return;
        }

        if (patt > 8)
        {
            Abort("plpsty: Invalid pattern");
            return;
        }

        if (patt != Patt)
        {
            Patt = patt;
            if (Level > 0)
                PState(PlStateFill);
        }

        if (patt > 0)
        {
            int[][] inc = [[0, 0], [900, 0], [450, 0], [-450, 0], [300, 0], [-300, 0], [0, 900], [450, -450]];
            int[][] del = [[2000, 0], [2000, 0], [2000, 0], [2000, 0], [2000, 0], [2000, 0], [2000, 2000], [2000, 2000]];
            int[] nlines = [1, 1, 1, 1, 1, 1, 2, 2];
            Nps = nlines[patt - 1];
            for (int i = 0; i < nlines[patt - 1]; i++)
            {
                Inclin[i] = inc[patt - 1][i];
                Delta[i] = del[patt - 1][i];
            }
        }
    }

    internal void Col0(int icol0)
    {
        if (Level < 1)
        {
            Abort("plcol0: Please call plinit first");
            return;
        }

        if (icol0 < 0 || icol0 >= Ncol0)
        {
            Abort("plcol0: Invalid color map entry: " + icol0);
            return;
        }

        Icol0 = icol0;
        CurColor = Cmap0[icol0];
        PState(PlStateColor0);
    }

    internal void Scol0(int icol0, int r, int g, int b)
    {
        if (Cmap0.Length == 0)
            Scmap0n();
        if (icol0 < 0 || icol0 >= Ncol0)
        {
            Abort("plscol0: Illegal color table value: " + icol0);
            return;
        }

        if (r < 0 || r > 255 || g < 0 || g > 255 || b < 0 || b > 255)
        {
            Abort($"plscol0: Invalid RGB color: {r}, {g}, {b}");
            return;
        }

        Cmap0[icol0] = new PlColor { R = r, G = g, B = b };
        if (Level > 0)
            PState(PlStateCmap0);
    }

    private void Scmap0n()
    {
        Ncol0 = 16;
        Cmap0 = new PlColor[16];
        int[][] def =
        [
            [0, 0, 0], [255, 0, 0], [255, 255, 0], [0, 255, 0], [127, 255, 212], [255, 192, 203], [245, 222, 179], [190, 190, 190],
            [165, 42, 42], [0, 0, 255], [138, 43, 226], [0, 255, 255], [64, 224, 208], [255, 0, 255], [250, 128, 114], [255, 255, 255],
        ];
        for (int i = 0; i < 16; i++)
            Cmap0[i] = new PlColor { R = def[i][0], G = def[i][1], B = def[i][2] };
    }

    /// <summary><c>plscmap1n</c> (the number of colours of the map 1 is 128: the default map is the blue to red ramp of <c>plcmap1_def</c>).</summary>
    internal void Scmap1n(int ncol1)
    {
        if (ncol1 > 0 && Ncol1 == ncol1)
            return;
        int ncol;
        if (Ncol1 <= 0 && ncol1 <= 0)
            ncol = 128;
        else if (ncol1 <= 0)
            ncol = Ncol1;
        else
            ncol = ncol1;
        Cmap1 = new PlColor[ncol];
        Ncol1 = ncol;
        if (Ncp1 == 0)
            Cmap1Def();
        else
            Cmap1Calc();
    }

    private void Cmap1Def()
    {
        float[] i = [0, 0.44f, 0.50f, 0.50f, 0.56f, 1];
        float[] h = new float[6], l = new float[6], s = new float[6];
        float midpt = 0f, vertex = 0f;
        if (Cmap0.Length != 0)
            vertex = (float)((Cmap0[0].R + (float)Cmap0[0].G + (float)Cmap0[0].B) / 3.0 / 255.0);
        if (vertex < 0.5)
        {
            vertex = 0.01f;
            midpt = 0.10f;
        }
        else
        {
            vertex = 0.99f;
            midpt = 0.90f;
        }

        h[0] = 260;
        h[1] = 260;
        h[2] = 260;
        h[3] = 0;
        h[4] = 0;
        h[5] = 0;
        l[0] = 0.5f;
        l[1] = midpt;
        l[2] = vertex;
        l[3] = vertex;
        l[4] = midpt;
        l[5] = 0.5f;
        for (int k = 0; k < 6; k++)
            s[k] = 1;
        Scmap1l(6, i, h, l, s);
        if (Level > 0)
            PState(PlStateCmap1);
    }

    // c_plscmap1l with itype 0 (hue, lightness, saturation) and no reversal
    private void Scmap1l(int npts, float[] pos, float[] h, float[] l, float[] s)
    {
        if (Cmap1.Length == 0)
            Scmap1n(0);
        Ncp1 = npts;
        for (int n = 0; n < npts; n++)
        {
            _cp1H[n] = h[n];
            _cp1L[n] = l[n];
            _cp1S[n] = s[n];
            _cp1P[n] = pos[n];
            _cp1Rev[n] = 0;
        }

        Cmap1Calc();
    }

    private static float HlsValue(double n1, double n2, double hue)
    {
        while (hue >= 360.0)
            hue -= 360.0;
        while (hue < 0.0)
            hue += 360.0;
        float val;
        if (hue < 60.0)
            val = (float)(n1 + ((n2 - n1) * hue / 60.0));
        else if (hue < 180.0)
            val = (float)n2;
        else if (hue < 240.0)
            val = (float)(n1 + ((n2 - n1) * (240.0 - hue) / 60.0));
        else
            val = (float)n1;
        return val;
    }

    private static void HlsRgb(float h, float l, float s, out float r, out float g, out float b)
    {
        float m1, m2;
        if (l <= .5)
            m2 = (float)(l * (s + 1.0));
        else
            m2 = l + s - (l * s);
        m1 = (2 * l) - m2;
        r = HlsValue(m1, m2, h + 120.0);
        g = HlsValue(m1, m2, h);
        b = HlsValue(m1, m2, h - 120.0);
    }

    private void Cmap1Calc()
    {
        for (int n = 0; n < Ncp1 - 1; n++)
        {
            if (_cp1P[n] == _cp1P[n + 1])
                continue;
            float dp = _cp1P[n + 1] - _cp1P[n];
            float dh = _cp1H[n + 1] - _cp1H[n];
            float dl = _cp1L[n + 1] - _cp1L[n];
            float ds = _cp1S[n + 1] - _cp1S[n];
            if (_cp1Rev[n] != 0)
                dh = dh > 0 ? dh - 360 : dh + 360;
            for (int i = 0; i < Ncol1; i++)
            {
                float p = (float)(i / (Ncol1 - 1.0));
                if (p < _cp1P[n] || p > _cp1P[n + 1])
                    continue;
                float delta = (p - _cp1P[n]) / dp;
                float h = _cp1H[n] + (dh * delta);
                float l = _cp1L[n] + (dl * delta);
                float s = _cp1S[n] + (ds * delta);
                while (h >= 360.0)
                    h -= 360.0f;
                while (h < 0.0)
                    h += 360.0f;
                HlsRgb(h, l, s, out float r, out float g, out float b);
                Cmap1[i] = new PlColor { R = Math.Max(0, Math.Min(255, (int)(256.0 * r))), G = Math.Max(0, Math.Min(255, (int)(256.0 * g))), B = Math.Max(0, Math.Min(255, (int)(256.0 * b))) };
            }
        }

        if (Level > 0)
            PState(PlStateCmap1);
    }

    /// <summary><c>plspage</c>.</summary>
    internal void Spage(float xp, float yp, int xleng, int yleng, int xoff, int yoff)
    {
        if (Level > 0)
            Warn("calling plspage() after plinit() may give unpredictable results");
        if (xp != 0)
            Xdpi = xp;
        if (yp != 0)
            Ydpi = yp;
        if (xleng != 0)
            Xlength = xleng;
        if (yleng != 0)
            Ylength = yleng;
        if (xoff != 0)
            Xoffset = xoff;
        if (yoff != 0)
            Yoffset = yoff;
        PageSet = true;
    }

    internal void Gpage(out float xp, out float yp, out int xleng, out int yleng, out int xoff, out int yoff)
    {
        xp = Xdpi;
        yp = Ydpi;
        xleng = Xlength;
        yleng = Ylength;
        xoff = Xoffset;
        yoff = Yoffset;
    }

    internal void Gchr(out float def, out float ht)
    {
        def = ChrDef;
        ht = ChrHt;
    }

    internal char Gesc()
    {
        if (Esc == '\0')
            Esc = '#';
        return Esc;
    }

    /// <summary><c>plcol_interp</c>: the colour of the map 1 at the position <paramref name="i"/> of <paramref name="ncol"/>.</summary>
    internal PlColor ColInterp(int i, int ncol)
    {
        float x = (float)((double)(i * (Ncol1 - 1)) / (double)(ncol - 1));
        int il = (int)x;
        int ir = il + 1;
        float delta = x - il;
        if (ir > Ncol1 || il < 0)
        {
            Stderr.Append("Invalid color\n");
            return default;
        }

        if (ir == Ncol1 || delta == 0.0f)
            return Cmap1[il];
        return new PlColor
        {
            R = (byte)(((1.0 - delta) * Cmap1[il].R) + (delta * Cmap1[ir].R)),
            G = (byte)(((1.0 - delta) * Cmap1[il].G) + (delta * Cmap1[ir].G)),
            B = (byte)(((1.0 - delta) * Cmap1[il].B) + (delta * Cmap1[ir].B)),
        };
    }

    internal void PSetpxl(float xpmm, float ypmm)
    {
        Xpmm = xpmm;
        Ypmm = ypmm;
        Umx = 1000.0f / Xpmm;
        Umy = 1000.0f / Ypmm;
    }

    internal void PSetphy(int xmin, int xmax, int ymin, int ymax)
    {
        if (xmin > xmax || ymin > ymax)
            Exit("plP_setphy: device minima must not exceed maxima");
        PhyXmi = xmin;
        PhyXma = xmax;
        PhyYmi = ymin;
        PhyYma = ymax;
        PhyXlen = xmax - xmin;
        PhyYlen = ymax - ymin;
    }

    private bool _exiting;

    /// <summary><c>exit(status)</c> of a driver: the text was written on the error stream, the library does not run <c>plend</c> and does not print the line of <c>plexit</c>.</summary>
    internal void ExitProcess(string stderrText)
    {
        Stderr.Append(stderrText);
        throw new PlExitException(stderrText);
    }

    internal void Exit(string message)
    {
        if (message.Length > 0)
            Stderr.Append("\n*** PLPLOT ERROR ***\n").Append(message).Append('\n');
        if (!_exiting)
        {
            _exiting = true;
            End();                               // plend
        }

        Stderr.Append("Program aborted\n");
        throw new PlExitException(message);
    }

    /// <summary><c>plRotPhy</c>.</summary>
    internal static void RotPhy(int orient, int xmin, int ymin, int xmax, int ymax, ref int px, ref int py)
    {
        int x = px, y = py;
        switch (orient % 4)
        {
            case 1:
                px = xmin + (y - ymin);
                py = ymin + (xmax - x);
                break;
            case 2:
                px = xmin + (xmax - x);
                py = ymin + (ymax - y);
                break;
            case 3:
                px = xmin + (ymax - y);
                py = ymin + (x - xmin);
                break;
        }
    }

    // ---- the output file names and files (plctrl.c)
    internal void PxSfnam(string fnam, string ext)
    {
        OutFile = null;
        FileName = fnam + ext;
        BaseName = fnam;
        Ext = ext;
    }

    internal void FamInit()
    {
        if (Family != 0)
        {
            Bytecnt = 0;
            if (Member == 0)
                Member = 1;
            if (Finc == 0)
                Finc = 1;
            if (Fflen == 0)
                Fflen = 1;
            if (Bytemax == 0)
                Bytemax = 1000000 * 1000;
        }
    }

    private void GetMember()
    {
        string suffix = Member.ToString(System.Globalization.CultureInfo.InvariantCulture).PadLeft(Fflen, '0');
        int at = BaseName!.IndexOf("%n", StringComparison.Ordinal);
        FileName = at < 0 ? BaseName + "." + suffix + Ext : BaseName[..at] + suffix + BaseName[(at + 2)..];
    }

    internal void GetFam()
    {
        if (Family != 0 && (Bytecnt > Bytemax || Famadv != 0))
        {
            PTidy();
            Member += Finc;
            Famadv = 0;
            PInit();
            PSetpxl(Xpmm * CaspFactor, Ypmm / CaspFactor);
        }
    }

    /// <summary><c>plOpenFile</c>: the output file of the stream (a name in a directory that does not exist is tried eleven times).</summary>
    internal void OpenFile()
    {
        int i = 0;
        while (OutFile is null)
        {
            if (Family != 0 && BaseName is not null)
                GetMember();
            if (FileName == "-")
            {
                OutIsStdout = true;
                break;
            }

            if (Family != 0 && BaseName is not null)
                GetMember();
            if (i++ > 10)
                Exit("Too many tries.");
            string name = FileName!;
            int slash = name.LastIndexOf('/');
            if (slash >= 0 && !(ExistingDirectories?.Contains(name[..slash]) ?? true))
            {
                Stderr.Append("Can't open ").Append(name).Append(".\n");
                continue;
            }

            OutFile = new PlOut();
            Files[name] = OutFile;
            if (!FileOrder.Contains(name))
                FileOrder.Add(name);
        }
    }
}
