// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/pdf.c; LGPL) and of the output of the PDF library it links (libharu 2.3.0), written from the observed output of the installed programs.
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>
/// The PDF driver (<c>pdf</c>): every page is a content stream (not compressed) with the operators of the drawing, the document is written at the end with the cross-reference table of the library.
/// </summary>
internal sealed class PlPdfDriver : PlDriver
{
    private const int Dpi = 144;
    private const float PageWidth = 841.89f, PageHeight = 595.276f;
    private readonly List<StringBuilder> _pages = [];
    private PlOut _file = null!;
    private StringBuilder _page = null!;

    public override string DevName => "pdf";

    public override void Init(PlStream pls)
    {
        pls.Termin = 0;
        pls.Color = 1;
        pls.Width = 1;
        pls.Bytecnt = 0;
        pls.Page = 0;
        pls.DevText = false;
        pls.DevUnicode = true;
        pls.DevFill0 = true;
        pls.DevFill1 = true;
        pls.Graphx = 1;
        pls.PSetpxl((float)(Dpi / 25.4), (float)(Dpi / 25.4));
        int canvasX, canvasY;
        if (pls.Xlength <= 0 || pls.Ylength <= 0)
        {
            canvasX = (int)(Dpi * 11.69);
            canvasY = (int)(Dpi * 8.27);
        }
        else
        {
            canvasX = pls.Xlength;
            canvasY = pls.Ylength;
        }

        pls.PSetphy(0, canvasX, 0, canvasY);
        pls.OpenFile();
        _file = pls.OutFile!;
    }

    public override void Bop(PlStream pls)
    {
        pls.Page++;
        _page = new StringBuilder();
        _pages.Add(_page);
        // HPDF_Page_Concat( 72.0f/DPI, 0, 0, 72.0f/DPI, 0, 0 )
        float scale = 72.0f / Dpi;
        _page.Append(Real(scale)).Append(" 0 0 ").Append(Real(scale)).Append(" 0 0 cm\n");
        Op3('f', "rg", pls.Cmap0[0].R / 255.0, pls.Cmap0[0].G / 255.0, pls.Cmap0[0].B / 255.0);
        float width = PageWidth * Dpi / 72.0f;
        float height = PageHeight * Dpi / 72.0f;
        MoveTo(0f, 0f);
        LineTo(width, 0f);
        LineTo(width, height);
        LineTo(0f, height);
        _page.Append("f\n");
    }

    public override void Line(PlStream pls, int x1a, int y1a, int x2a, int y2a)
    {
        SetLineWidth(pls.Width);
        _page.Append("1 J\n");
        Op3('s', "RG", pls.CurColor.R / 255.0, pls.CurColor.G / 255.0, pls.CurColor.B / 255.0);
        _page.Append("1 j\n");
        MoveTo(x1a, y1a);
        LineTo(x2a, y2a);
        _page.Append("S\n");
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts) => PolyLine(pls, xa, ya, npts, false);

    public override void Eop(PlStream pls)
    {
    }

    public override void Tidy(PlStream pls)
    {
        var o = new StringBuilder();
        var offsets = new List<int>();
        void Begin(StringBuilder sb)
        {
            offsets.Add(sb.Length);
            sb.Append(offsets.Count).Append(" 0 obj\n");
        }

        o.Append("%PDF-1.3\n%·¾­ª\n");
        Begin(o);
        o.Append("<<\n/Type /Catalog\n/Pages 2 0 R\n>>\nendobj\n");
        Begin(o);
        o.Append("<<\n/Type /Pages\n/Kids [ ");
        for (int i = 0; i < _pages.Count; i++)
            o.Append(4 + (3 * i)).Append(" 0 R ");
        o.Append("]\n/Count ").Append(_pages.Count).Append("\n>>\nendobj\n");
        Begin(o);
        o.Append("<<\n/Producer (Haru Free PDF Library 2.3.0)\n>>\nendobj\n");
        for (int i = 0; i < _pages.Count; i++)
        {
            int n = 4 + (3 * i);
            Begin(o);
            o.Append("<<\n/Type /Page\n/MediaBox [ 0 0 ").Append(Real(PageWidth)).Append(' ').Append(Real(PageHeight)).Append(" ]\n/Contents ").Append(n + 1)
                .Append(" 0 R\n/Resources <<\n/ProcSet [ /PDF /Text /ImageB /ImageC /ImageI ]\n>>\n/Parent 2 0 R\n>>\nendobj\n");
            Begin(o);
            o.Append("<<\n/Length ").Append(n + 2).Append(" 0 R\n>>\nstream\r\n").Append(_pages[i]).Append("\nendstream\nendobj\n");
            Begin(o);
            o.Append(_pages[i].Length).Append("\nendobj\n");
        }

        int xref = o.Length;
        o.Append("xref\n0 ").Append(offsets.Count + 1).Append("\n0000000000 65535 f\r\n");
        foreach (int off in offsets)
            o.Append(off.ToString("D10", CultureInfo.InvariantCulture)).Append(" 00000 n\r\n");
        o.Append("trailer\n<<\n/Root 1 0 R\n/Info 3 0 R\n/Size ").Append(offsets.Count + 1).Append("\n>>\nstartxref\n").Append(xref).Append("\n%%EOF\n");
        _file.Put(o.ToString());
        pls.OutFile = null;
    }

    public override void State(PlStream pls, int op)
    {
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        if (op == PlStream.PlescFill)
            PolyLine(pls, pls.DevX, pls.DevY, pls.DevNpts, true);
    }

    private void PolyLine(PlStream pls, short[] xa, short[] ya, int npts, bool fill)
    {
        SetLineWidth(pls.Width);
        _page.Append("1 J\n1 j\n");
        Op3('s', "RG", pls.CurColor.R / 255.0, pls.CurColor.G / 255.0, pls.CurColor.B / 255.0);
        Op3('f', "rg", pls.CurColor.R / 255.0, pls.CurColor.G / 255.0, pls.CurColor.B / 255.0);
        MoveTo(xa[0], ya[0]);
        for (int i = 1; i < npts; i++)
            LineTo(xa[i], ya[i]);
        _page.Append(fill ? "B\n" : "S\n");
    }

    private void SetLineWidth(int width) => _page.Append(Real(width)).Append(" w\n");

    private void Op3(char kind, string op, double r, double g, double b)
        => _page.Append(Real((float)r)).Append(' ').Append(Real((float)g)).Append(' ').Append(Real((float)b)).Append(' ').Append(op).Append('\n');

    private void MoveTo(float x, float y) => _page.Append(Real(x)).Append(' ').Append(Real(y)).Append(" m\n");

    private void LineTo(float x, float y) => _page.Append(Real(x)).Append(' ').Append(Real(y)).Append(" l\n");

    /// <summary><c>HPDF_FToA</c>: five decimals, the trailing zeros are removed, the values are limited to +-32767.</summary>
    internal static string Real(float val)
    {
        if (val > 32767f)
            val = 32767f;
        else if (val < -32767f)
            val = -32767f;
        var s = new StringBuilder();
        if (val < 0f)
        {
            s.Append('-');
            val = -val;
        }

        int intVal = (int)((double)val + 0.000005);
        float frac = val - intVal;
        float f2 = (float)((double)frac + 0.000005);
        int fpart = (int)(f2 * 100000.0f);
        s.Append(intVal.ToString(CultureInfo.InvariantCulture)).Append('.');
        s.Append(fpart.ToString("D5", CultureInfo.InvariantCulture));
        int end = s.Length;
        while (end > 0 && s[end - 1] == '0')
            end--;
        if (end > 0 && s[end - 1] == '.')
            end--;
        s.Length = end;
        return s.ToString();
    }
}
