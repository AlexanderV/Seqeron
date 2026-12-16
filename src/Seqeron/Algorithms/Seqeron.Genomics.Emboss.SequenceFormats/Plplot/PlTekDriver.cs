// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 plplot library (drivers/tek.c; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144 // the port keeps the control flow and the typing of the C sources
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>
/// The Tektronix drivers that write to the terminal: <c>tekt</c> (4010), <c>tek4107t</c> (4105/4107) and <c>xterm</c>. They write their escape sequences on the standard output and, after every page, wait for a line feed on the
/// standard input (<c>WaitForPage</c>).
/// </summary>
internal sealed class PlTekDriver(string device) : PlDriver
{
    private const int TekX = 1023, TekY = 779;
    private const int Tek4010 = 0, Tek4107 = 2, Xterm = 3;
    private int _xold = PlStream.PlUndefined, _yold = PlStream.PlUndefined, _curColor, _minor;
    private bool _exitEventLoop, _locateMode;

    public override string DevName => device;

    private static void Out(PlStream pls, string s) => pls.Stdout.Append(s);

    private static int Put(PlStream pls, string s)
    {
        pls.Stdout.Append(s);
        return s.Length;
    }

    public override void Init(PlStream pls)
    {
        switch (device)
        {
            case "xterm":
                _minor = Xterm;
                pls.Termin = 1;
                break;
            case "tekt":
                pls.Termin = 1;
                _minor = Tek4010;
                break;
            default:
                pls.Termin = 1;
                _minor = Tek4107;
                pls.Color = 1;
                pls.DevFill0 = true;
                break;
        }

        pls.DevMinor = _minor;
        pls.Graphx = 0;
        _curColor = 1;
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        pls.PSetpxl(4.771f, 4.653f);
        pls.PSetphy(0, TekX, 0, TekY);
        // tty_setup and tty_cbreak are empty in the installed build (no termios support): nothing is written to the standard error
        if (_minor == Tek4107)
        {
            pls.Graphx = 1;
            Out(pls, "\u001b%!0");
            Out(pls, "\u001bKN1");
            Out(pls, "\u001bLZ");
            Out(pls, "\u001bML1");
        }
        else
        {
            Graph(pls);
        }

        if ((pls.Color & 0x01) != 0)
        {
            Out(pls, "\u001bTM111");
            SetCmap(pls);
        }

        Out(pls, "\u001d");
        Out(pls, "\u001b\f");
    }

    public override void Line(PlStream pls, int xx1, int yy1, int xx2, int yy2)
    {
        Graph(pls);
        if (xx1 != _xold || yy1 != _yold)
        {
            pls.Bytecnt += Put(pls, "\u001d");
            Vector(pls, xx1, yy1);
        }

        Vector(pls, xx2, yy2);
        _xold = xx2;
        _yold = yy2;
    }

    public override void Polyline(PlStream pls, short[] xa, short[] ya, int npts)
    {
        short x = xa[0], y = ya[0];
        Graph(pls);
        if (x != _xold || y != _yold)
        {
            pls.Bytecnt += Put(pls, "\u001d");
            Vector(pls, x, y);
        }

        for (int i = 1; i < npts; i++)
            Vector(pls, xa[i], ya[i]);
        _xold = xa[npts - 1];
        _yold = ya[npts - 1];
    }

    public override void Eop(PlStream pls)
    {
        Graph(pls);
        if (pls.Termin != 0 && !pls.Nopause)
            WaitForPage(pls);
        Out(pls, "\u001b\f");
    }

    public override void Bop(PlStream pls)
    {
        _xold = PlStream.PlUndefined;
        _yold = PlStream.PlUndefined;
        pls.Page++;
        if ((pls.Color & 0x01) != 0)
            SetCmap(pls);
    }

    public override void Tidy(PlStream pls) => Text(pls);

    public override void State(PlStream pls, int op)
    {
        switch (op)
        {
            case PlStream.PlStateColor0:
                if (pls.Color != 0)
                {
                    int icol0 = pls.Icol0;
                    Graph(pls);
                    if (icol0 != -1)
                    {
                        _curColor = icol0;
                        pls.Bytecnt += Put(pls, "\u001bML" + (char)(icol0 + '0'));
                    }
                }

                break;
            case PlStream.PlStateColor1:
                if (pls.Color != 0)
                {
                    Graph(pls);
                    int ncol1 = Math.Min(16 - pls.Ncol0, pls.Ncol1);
                    if (ncol1 < 1)
                        break;
                    int icol1 = pls.Ncol0 + (pls.Icol1 * (ncol1 - 1) / (pls.Ncol1 - 1));
                    _curColor = icol1;
                    pls.Bytecnt += Put(pls, "\u001bML" + (char)(icol1 + '0'));
                }

                break;
            case PlStream.PlStateCmap0:
            case PlStream.PlStateCmap1:
                if ((pls.Color & 0x01) != 0)
                    SetCmap(pls);
                break;
        }
    }

    public override void Esc(PlStream pls, int op, PlEscText? text)
    {
        switch (op)
        {
            case PlStream.PlescText:
                Text(pls);
                break;
            case PlStream.PlescGraph:
                Graph(pls);
                break;
            case PlStream.PlescFill:
                FillPolygon(pls);
                break;
        }
    }

    private void FillPolygon(PlStream pls)
    {
        if (pls.DevNpts < 1)
            return;
        Graph(pls);
        string fillcol = EncodeInt(-_curColor);
        string firstpoint = EncodeVector(pls.DevX[0], pls.DevY[0]);
        pls.Bytecnt += Put(pls, "\u001bMP" + fillcol);
        if (pls.Debug != 0)
            pls.Bytecnt += Put(pls, "\u001bLP" + firstpoint + "1");
        else
            pls.Bytecnt += Put(pls, "\u001bLP" + firstpoint + "0");
        pls.Bytecnt += Put(pls, "\u001d");
        for (int i = 1; i < pls.DevNpts; i++)
            Vector(pls, pls.DevX[i], pls.DevY[i]);
        pls.Bytecnt += Put(pls, "\u001bLE");
    }

    private void Text(PlStream pls)
    {
        if (pls.Termin != 0 && pls.Graphx == 1)
        {
            pls.Graphx = 0;
            switch (_minor)
            {
                case Xterm:
                    Out(pls, "\u001b\u0003");
                    break;
                case Tek4107:
                    Out(pls, "\u001bLV1");
                    Out(pls, "\u001b%!1");
                    break;
                default:
                    Out(pls, "\u001f");
                    break;
            }
        }
    }

    private void Graph(PlStream pls)
    {
        if (pls.Termin != 0 && pls.Graphx == 0)
        {
            pls.Graphx = 1;
            switch (_minor)
            {
                case Xterm:
                    Out(pls, "\u001b[?38h");
                    break;
                case Tek4107:
                    Out(pls, "\u001b%!0");
                    Out(pls, "\u001b\f");
                    Out(pls, "\u001bLV0");
                    break;
            }
        }
    }

    private static string EncodeInt(int i)
    {
        var c = new StringBuilder();
        bool negative = false;
        if (i > 0)
        {
            if ((i & 0x7C00) != 0)
                c.Append((char)(((i >> 10) & 0x1F) | 0x40));
            if ((i & 0x03F0) != 0)
                c.Append((char)(((i >> 4) & 0x3F) | 0x40));
        }
        else
        {
            i = -i;
            negative = true;
        }

        int last = (i & 0x000F) != 0 ? (i & 0x0F) | 0x20 : 0x20;
        if (!negative)
            last |= 0x10;
        c.Append((char)last);
        return c.ToString();
    }

    private static string EncodeVector(int x, int y)
        => new([(char)((y >> 5) + 0x20), (char)((y & 0x1f) + 0x60), (char)((x >> 5) + 0x20), (char)((x & 0x1f) + 0x40)]);

    private static void Vector(PlStream pls, int x, int y) => pls.Bytecnt += Put(pls, EncodeVector(x, y));

    private static void SColor(PlStream pls, int icol, int r, int g, int b)
        => pls.Bytecnt += Put(pls, "\u001bTG14" + EncodeInt(icol) + EncodeInt(100 * r / 255) + EncodeInt(100 * g / 255) + EncodeInt(100 * b / 255));

    private void SetCmap(PlStream pls)
    {
        int ncol1 = Math.Min(16 - pls.Ncol0, pls.Ncol1);
        Graph(pls);
        for (int i = 0; i < pls.Ncol0; i++)
            SColor(pls, i, pls.Cmap0[i].R, pls.Cmap0[i].G, pls.Cmap0[i].B);
        if (ncol1 > 0)
            throw new InvalidOperationException("The colours of the map 1 of a terminal with more than 16 colours are not drawn by the programs.");
    }

    // WaitForPage: the bell and the mode, then the events (LookupEvent, then LocateEH or InputEH) until a line feed
    private void WaitForPage(PlStream pls)
    {
        Out(pls, "\u001f");
        Out(pls, "\u0007");
        Out(pls, "\u001d");
        while (!_exitEventLoop)
        {
            int keysym;
            float dX = 0f, dY = 0f;
            if (_locateMode)
            {
                bool exhausted = pls.Stdin is null || pls.StdinPos >= pls.Stdin.Length;
                keysym = GetCursor(pls, out dX, out dY);
                if ((exhausted || _minor == Xterm) && pls.CalcWorld(dX, dY, out _, out _))
                    throw new InvalidOperationException("The locator mode of the Tektronix driver gets no report of the terminal (the input has ended or the driver is xterm) and reads the position 0,0 in the window again and again: the reference program prints the position without end and does not return.");
            }
            else
                keysym = GetChar(pls);
            if (_locateMode)
                LocateEh(pls, keysym, dX, dY);
            else
                InputEh(pls, keysym);
        }

        _exitEventLoop = false;
    }

    // getchar on the standard input; the end of the input is -1 and a page cannot end any more
    private static int GetChar(PlStream pls)
    {
        if (pls.Stdin is null || pls.StdinPos >= pls.Stdin.Length)
            return -1;
        return pls.Stdin[pls.StdinPos++] & 0xFF;
    }

    private static void EndOfInput()
        => throw new InvalidOperationException("The Tektronix driver waits at the end of the page for a line feed on the standard input and the input has ended: the reference program does not return (it reads the end of the input again and again).");

    private void InputEh(PlStream pls, int keysym)
    {
        switch (keysym)
        {
            case -1:
                EndOfInput();
                break;
            case 0x0A:
                _exitEventLoop = true;
                break;
            case 'Q':
                pls.Nopause = true;
                pls.Exit("");
                break;
            case 'L':
                _locateMode = true;
                break;
        }
    }

    // GetCursor: in GIN mode the terminal answers with a character and four or five position characters, a line feed ends the report
    private int GetCursor(PlStream pls, out float dX, out float dY)
    {
        const int MaxGin = 10;
        dX = 0f;
        dY = 0f;
        if (pls.Termin == 0 || _minor == Xterm)
            return 0;
        Graph(pls);
        Out(pls, "\u001b\u001a");
        var input = new int[MaxGin];
        int i = 0;
        while (++i < MaxGin)
        {
            int c = GetChar(pls);
            input[i - 1] = c == -1 ? -1 : c;
            if (c == '\n')
                break;
        }

        // an empty report line (the line feed that follows the 'L' of the page prompt): the terminator is the first byte and decode_gin measures the length of the uninitialised rest of the buffer (valgrind: "Conditional jump or move depends on uninitialised value")
        if (i == 1)
            throw new InvalidOperationException("The locator mode of the Tektronix driver reads an empty report line: the reference program measures an uninitialised buffer of its stack and the result is not defined.");
        input[i - 1] = 0;
        int keysym = (sbyte)(byte)(input[0] & 0xFF);
        if (input[0] == -1)
            keysym = -1;
        int lc = 0;
        while (1 + lc < MaxGin && input[1 + lc] != 0)
            lc++;
        // the characters of the report are bytes; the end of the input (-1) is the byte 0xFF
        int B(int k) => input[1 + k] & 0xFF;
        if (lc == 4)
        {
            int x = ((B(0) & 0x1f) << 5) + (B(1) & 0x1f);
            int y = ((B(2) & 0x1f) << 5) + (B(3) & 0x1f);
            dX = (float)(x / (double)TekX);
            dY = (float)(y / (double)TekY);
        }
        else if (lc == 5)
        {
            int y = ((B(0) & 0x1f) << 7) + ((B(2) & 0x1f) << 2) + ((B(1) & 0x06) >> 2);
            int x = ((B(3) & 0x1f) << 7) + ((B(4) & 0x1f) << 2) + (B(1) & 0x03);
            dX = (float)(x / (double)(TekX << 2));
            dY = (float)(y / (double)(TekY << 2));
        }

        Out(pls, "\u001d");
        return keysym;
    }

    private void LocateEh(PlStream pls, int keysym, float dX, float dY)
    {
        if (keysym == 0x1B)
        {
            _locateMode = false;
            return;
        }

        if (pls.CalcWorld(dX, dY, out float wX, out float wY))
        {
            pls.Text();
            var ci = System.Globalization.CultureInfo.InvariantCulture;
            if (keysym >= 0x20 && keysym < 0x7F)
                Out(pls, wX.ToString("F6", ci) + " " + wY.ToString("F6", ci) + " " + (char)keysym + "\n");
            else
                Out(pls, wX.ToString("F6", ci) + " " + wY.ToString("F6", ci) + "\n");
            pls.Gra();
        }
        else
        {
            _locateMode = false;
        }
    }
}
