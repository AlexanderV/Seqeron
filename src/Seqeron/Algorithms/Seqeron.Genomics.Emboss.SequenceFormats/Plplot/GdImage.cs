// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the parts of the GD library (libgd 2.3.3) that the png and gif devices of the EMBOSS 6.6.0 plot library use on a palette image (BSD-like licence of libgd; the port is written from the behaviour of the installed library and compared with it byte for byte).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450, S4144, S2234, S1117, S1479 // the port keeps the control flow and the typing of the C sources
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>A palette image of the GD library (<c>gdImageCreate</c>): the colours, the lines and filled polygons of the drivers, and the PNG and GIF writers.</summary>
internal sealed class GdImage
{
    internal const int MaxColors = 256;
    private readonly byte[] _pixels;
    private readonly int[] _red = new int[MaxColors], _green = new int[MaxColors], _blue = new int[MaxColors];
    private readonly bool[] _open = new bool[MaxColors];
    private int _thick = 1;

    public GdImage(int sx, int sy)
    {
        if (sx <= 0 || sy <= 0)
            throw new InvalidOperationException("The image has no pixels (the library refuses an empty image).");
        Sx = sx;
        Sy = sy;
        _pixels = new byte[checked(sx * sy)];
        Array.Fill(_open, true);
    }

    public int Sx { get; }

    public int Sy { get; }

    public int ColorsTotal { get; private set; }

    public int GetPixel(int x, int y) => _pixels[(y * Sx) + x];

    public int ColorAllocate(int r, int g, int b)
    {
        int ct = -1;
        for (int i = 0; i < ColorsTotal; i++)
        {
            if (_open[i])
            {
                ct = i;
                break;
            }
        }

        if (ct == -1)
        {
            ct = ColorsTotal;
            if (ct == MaxColors)
                return -1;
            ColorsTotal++;
        }

        _red[ct] = r;
        _green[ct] = g;
        _blue[ct] = b;
        _open[ct] = false;
        return ct;
    }

    public void ColorDeallocate(int color)
    {
        if (color >= MaxColors || color < 0)
            return;
        _open[color] = true;
    }

    public void SetThickness(int thickness) => _thick = thickness;

    public void SetPixel(int x, int y, int color)
    {
        if (x >= 0 && x < Sx && y >= 0 && y < Sy)
            _pixels[(y * Sx) + x] = (byte)color;
    }

    private static int ClipOneDimension(ref int x0, ref int y0, ref int x1, ref int y1, int mindim, int maxdim)
    {
        double m;
        if (x0 < mindim)
        {
            if (x1 < mindim)
                return 0;
            m = (y1 - y0) / (double)(x1 - x0);
            y0 -= (int)(m * (x0 - mindim));
            x0 = mindim;
            if (x1 > maxdim)
            {
                y1 = (int)(y1 + (m * (maxdim - x1)));
                x1 = maxdim;
            }

            return 1;
        }

        if (x0 > maxdim)
        {
            if (x1 > maxdim)
                return 0;
            m = (y1 - y0) / (double)(x1 - x0);
            y0 += (int)(m * (maxdim - x0));
            x0 = maxdim;
            if (x1 < mindim)
            {
                y1 -= (int)(m * (x1 - mindim));
                x1 = mindim;
            }

            return 1;
        }

        if (x1 > maxdim)
        {
            m = (y1 - y0) / (double)(x1 - x0);
            y1 += (int)(m * (maxdim - x1));
            x1 = maxdim;
            return 1;
        }

        if (x1 < mindim)
        {
            m = (y1 - y0) / (double)(x1 - x0);
            y1 -= (int)(m * (x1 - mindim));
            x1 = mindim;
            return 1;
        }

        return 1;
    }

    private void FilledHRectangle(int x1, int y1, int x2, int y2, int color)
    {
        if (x1 == x2 && y1 == y2)
        {
            SetPixel(x1, y1, color);
            return;
        }

        if (x1 > x2)
            (x1, x2) = (x2, x1);
        if (y1 > y2)
            (y1, y2) = (y2, y1);
        if (x1 < 0)
            x1 = 0;
        if (x2 >= Sx)
            x2 = Sx - 1;
        if (y1 < 0)
            y1 = 0;
        if (y2 >= Sy)
            y2 = Sy - 1;
        for (int x = x1; x <= x2; x++)
        {
            for (int y = y1; y <= y2; y++)
                SetPixel(x, y, color);
        }
    }

    private void HLine(int y, int x1, int x2, int col)
    {
        if (_thick > 1)
        {
            int thickhalf = _thick >> 1;
            FilledHRectangle(x1, y - thickhalf, x2, y + _thick - thickhalf - 1, col);
        }
        else
        {
            if (x2 < x1)
                (x1, x2) = (x2, x1);
            for (; x1 <= x2; x1++)
                SetPixel(x1, y, col);
        }
    }

    private void VLine(int x, int y1, int y2, int col)
    {
        if (_thick > 1)
        {
            int thickhalf = _thick >> 1;
            FilledHRectangle(x - thickhalf, y1, x + _thick - thickhalf - 1, y2, col);
        }
        else
        {
            if (y2 < y1)
                (y1, y2) = (y2, y1);
            for (; y1 <= y2; y1++)
                SetPixel(x, y1, col);
        }
    }

    public void Line(int x1, int y1, int x2, int y2, int color)
    {
        if (ClipOneDimension(ref x1, ref y1, ref x2, ref y2, 0, Sx - 1) == 0)
            return;
        if (ClipOneDimension(ref y1, ref x1, ref y2, ref x2, 0, Sy - 1) == 0)
            return;
        int thick = _thick;
        int dx = Math.Abs(x2 - x1);
        int dy = Math.Abs(y2 - y1);
        if (dx == 0)
        {
            VLine(x1, y1, y2, color);
            return;
        }

        if (dy == 0)
        {
            HLine(y1, x1, x2, color);
            return;
        }

        int wid, w, wstart, x, y, d, incr1, incr2, ydirflag, xdirflag, xend, yend;
        if (dy <= dx)
        {
            double ac = Math.Cos(Math.Atan2(dy, dx));
            wid = ac != 0 ? (int)(thick / ac) : 1;
            if (wid == 0)
                wid = 1;
            d = (2 * dy) - dx;
            incr1 = 2 * dy;
            incr2 = 2 * (dy - dx);
            if (x1 > x2)
            {
                x = x2;
                y = y2;
                ydirflag = -1;
                xend = x1;
            }
            else
            {
                x = x1;
                y = y1;
                ydirflag = 1;
                xend = x2;
            }

            wstart = y - (wid / 2);
            for (w = wstart; w < wstart + wid; w++)
                SetPixel(x, w, color);
            if (((y2 - y1) * ydirflag) > 0)
            {
                while (x < xend)
                {
                    x++;
                    if (d < 0)
                    {
                        d += incr1;
                    }
                    else
                    {
                        y++;
                        d += incr2;
                    }

                    wstart = y - (wid / 2);
                    for (w = wstart; w < wstart + wid; w++)
                        SetPixel(x, w, color);
                }
            }
            else
            {
                while (x < xend)
                {
                    x++;
                    if (d < 0)
                    {
                        d += incr1;
                    }
                    else
                    {
                        y--;
                        d += incr2;
                    }

                    wstart = y - (wid / 2);
                    for (w = wstart; w < wstart + wid; w++)
                        SetPixel(x, w, color);
                }
            }
        }
        else
        {
            double asin = Math.Sin(Math.Atan2(dy, dx));
            wid = asin != 0 ? (int)(thick / asin) : 1;
            if (wid == 0)
                wid = 1;
            d = (2 * dx) - dy;
            incr1 = 2 * dx;
            incr2 = 2 * (dx - dy);
            if (y1 > y2)
            {
                y = y2;
                x = x2;
                yend = y1;
                xdirflag = -1;
            }
            else
            {
                y = y1;
                x = x1;
                yend = y2;
                xdirflag = 1;
            }

            wstart = x - (wid / 2);
            for (w = wstart; w < wstart + wid; w++)
                SetPixel(w, y, color);
            if (((x2 - x1) * xdirflag) > 0)
            {
                while (y < yend)
                {
                    y++;
                    if (d < 0)
                    {
                        d += incr1;
                    }
                    else
                    {
                        x++;
                        d += incr2;
                    }

                    wstart = x - (wid / 2);
                    for (w = wstart; w < wstart + wid; w++)
                        SetPixel(w, y, color);
                }
            }
            else
            {
                while (y < yend)
                {
                    y++;
                    if (d < 0)
                    {
                        d += incr1;
                    }
                    else
                    {
                        x--;
                        d += incr2;
                    }

                    wstart = x - (wid / 2);
                    for (w = wstart; w < wstart + wid; w++)
                        SetPixel(w, y, color);
                }
            }
        }
    }

    public void FilledPolygon(int[] px, int[] py, int n, int c)
    {
        if (n <= 0)
            return;
        var polyInts = new int[n];
        int miny = py[0], maxy = py[0];
        for (int i = 1; i < n; i++)
        {
            if (py[i] < miny)
                miny = py[i];
            if (py[i] > maxy)
                maxy = py[i];
        }

        if (n > 1 && miny == maxy)
        {
            int xa = px[0], xb = px[0];
            for (int i = 1; i < n; i++)
            {
                if (px[i] < xa)
                    xa = px[i];
                else if (px[i] > xb)
                    xb = px[i];
            }

            Line(xa, miny, xb, miny, c);
            return;
        }

        int pmaxy = maxy;
        if (miny < 0)
            miny = 0;
        if (maxy >= Sy)
            maxy = Sy - 1;
        for (int y = miny; y <= maxy; y++)
        {
            int ints = 0;
            for (int i = 0; i < n; i++)
            {
                int ind1, ind2;
                if (i == 0)
                {
                    ind1 = n - 1;
                    ind2 = 0;
                }
                else
                {
                    ind1 = i - 1;
                    ind2 = i;
                }

                int y1 = py[ind1], y2 = py[ind2], x1, x2;
                if (y1 < y2)
                {
                    x1 = px[ind1];
                    x2 = px[ind2];
                }
                else if (y1 > y2)
                {
                    y2 = py[ind1];
                    y1 = py[ind2];
                    x2 = px[ind1];
                    x1 = px[ind2];
                }
                else
                {
                    continue;
                }

                if (y >= y1 && y < y2)
                    polyInts[ints++] = (int)((float)((y - y1) * (x2 - x1)) / (float)(y2 - y1) + 0.5 + x1);
                else if (y == pmaxy && y == y2)
                    polyInts[ints++] = x2;
            }

            Array.Sort(polyInts, 0, ints);
            for (int i = 0; i < ints - 1; i += 2)
                Line(polyInts[i], y, polyInts[i + 1], y, c);
        }
    }

    // ---- PNG (gd_png.c with libpng 1.6 and zlib 1.3)

    private static readonly uint[] CrcTable = MakeCrcTable();

    private static uint[] MakeCrcTable()
    {
        var t = new uint[256];
        for (uint n = 0; n < 256; n++)
        {
            uint c = n;
            for (int k = 0; k < 8; k++)
                c = (c & 1) != 0 ? 0xedb88320u ^ (c >> 1) : c >> 1;
            t[n] = c;
        }

        return t;
    }

    private static void Chunk(List<byte> o, string type, ReadOnlySpan<byte> data)
    {
        uint len = (uint)data.Length;
        o.Add((byte)(len >> 24));
        o.Add((byte)(len >> 16));
        o.Add((byte)(len >> 8));
        o.Add((byte)len);
        uint crc = 0xffffffffu;
        foreach (char ch in type)
        {
            o.Add((byte)ch);
            crc = CrcTable[(crc ^ (byte)ch) & 0xff] ^ (crc >> 8);
        }

        foreach (byte b in data)
        {
            o.Add(b);
            crc = CrcTable[(crc ^ b) & 0xff] ^ (crc >> 8);
        }

        crc ^= 0xffffffffu;
        o.Add((byte)(crc >> 24));
        o.Add((byte)(crc >> 16));
        o.Add((byte)(crc >> 8));
        o.Add((byte)crc);
    }

    /// <summary><c>gdImagePngPtrEx</c> for a palette image: the level 1 to 9 of the compression (the drivers pass 9); libpng writes the data of the image in chunks of 8192 bytes.</summary>
    public byte[] ToPng(int level)
    {
        if (level < 4 || level > 9)
            throw new InvalidOperationException("Only the compression levels 4 to 9 of the deflate library are ported.");
        // the colours that are open (deallocated) are removed from the palette and the pixels are renumbered
        var mapping = new int[MaxColors];
        Array.Fill(mapping, -1);
        int colors = 0;
        for (int i = 0; i < ColorsTotal; i++)
        {
            if (!_open[i])
                mapping[i] = colors++;
        }

        int depth = colors <= 2 ? 1 : colors <= 4 ? 2 : colors <= 16 ? 4 : 8;
        var o = new List<byte>(Sx * Sy / 4) { 0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a };
        var ihdr = new byte[13];
        ihdr[0] = (byte)(Sx >> 24);
        ihdr[1] = (byte)(Sx >> 16);
        ihdr[2] = (byte)(Sx >> 8);
        ihdr[3] = (byte)Sx;
        ihdr[4] = (byte)(Sy >> 24);
        ihdr[5] = (byte)(Sy >> 16);
        ihdr[6] = (byte)(Sy >> 8);
        ihdr[7] = (byte)Sy;
        ihdr[8] = (byte)depth;
        ihdr[9] = 3;
        Chunk(o, "IHDR", ihdr);
        var plte = new byte[colors * 3];
        for (int i = 0; i < ColorsTotal; i++)
        {
            if (mapping[i] < 0)
                continue;
            plte[mapping[i] * 3] = (byte)_red[i];
            plte[(mapping[i] * 3) + 1] = (byte)_green[i];
            plte[(mapping[i] * 3) + 2] = (byte)_blue[i];
        }

        Chunk(o, "PLTE", plte);
        // the resolution of the image is 96 dots per inch: 96 / 0.0254 = 3780 dots per metre
        Chunk(o, "pHYs", [0x00, 0x00, 0x0e, 0xc4, 0x00, 0x00, 0x0e, 0xc4, 0x01]);
        int rowBytes = ((Sx * depth) + 7) / 8;
        var raw = new byte[(rowBytes + 1) * Sy];
        int pos = 0;
        for (int y = 0; y < Sy; y++)
        {
            raw[pos++] = 0;
            for (int x = 0; x < Sx; x++)
            {
                int v = mapping[_pixels[(y * Sx) + x]];
                if (v < 0)
                    throw new InvalidOperationException("A pixel has a colour that is not allocated: the PNG writer of the library fails (Wrote palette index exceeding num_palette).");
                if (depth == 8)
                    raw[pos + x] = (byte)v;
                else
                    raw[pos + ((x * depth) / 8)] |= (byte)(v << (8 - depth - ((x * depth) % 8)));
            }

            pos += rowBytes;
        }

        if (raw.Length <= 16384)
            throw new InvalidOperationException("The PNG writer of the reference library shortens the window of the compression for an image of 16384 bytes or less; the devices draw images of 640 x 480 pixels or more.");
        byte[] deflated = EmbossZlibDeflate.Compress(raw, level);
        int flevel = level >= 7 ? 3 : level == 6 ? 2 : 1;
        int header = (0x78 << 8) | (flevel << 6);
        header += 31 - (header % 31);
        var z = new List<byte>(deflated.Length + 6) { (byte)(header >> 8), (byte)header };
        z.AddRange(deflated);
        uint a = 1, b = 0;
        foreach (byte v in raw)
        {
            a = (a + v) % 65521;
            b = (b + a) % 65521;
        }

        uint adler = (b << 16) | a;
        z.Add((byte)(adler >> 24));
        z.Add((byte)(adler >> 16));
        z.Add((byte)(adler >> 8));
        z.Add((byte)adler);
        var zArr = z.ToArray();
        for (int off = 0; off < zArr.Length; off += 8192)
            Chunk(o, "IDAT", zArr.AsSpan(off, Math.Min(8192, zArr.Length - off)));
        Chunk(o, "IEND", []);
        return [.. o];
    }

    // ---- GIF (gd_gif_out.c)

    private sealed class GifState
    {
        public int NBits, MaxCode, GInitBits, ClearCode, EofCode, FreeEnt, CurBits, ACount;
        public long CurAccum;
        public bool ClearFlg;
        public readonly long[] HTab = new long[5003];
        public readonly int[] CodeTab = new int[5003];
        public readonly byte[] Accum = new byte[256];
        public List<byte> Out = [];
    }

    private static readonly int[] Masks = [0x0000, 0x0001, 0x0003, 0x0007, 0x000F, 0x001F, 0x003F, 0x007F, 0x00FF, 0x01FF, 0x03FF, 0x07FF, 0x0FFF, 0x1FFF, 0x3FFF, 0x7FFF, 0xFFFF];

    /// <summary><c>gdImageGifPtr</c>: the palette (a power of two of colours) and the LZW stream of the library.</summary>
    public byte[] ToGif()
    {
        int colors = ColorsTotal;
        int bpp = colors <= 2 ? 1 : colors <= 4 ? 2 : colors <= 8 ? 3 : colors <= 16 ? 4 : colors <= 32 ? 5 : colors <= 64 ? 6 : colors <= 128 ? 7 : 8;
        var st = new GifState();
        var o = st.Out;
        int colorMapSize = 1 << bpp;
        int initCodeSize = bpp <= 1 ? 2 : bpp;
        foreach (char c in "GIF87a")
            o.Add((byte)c);
        o.Add((byte)Sx);
        o.Add((byte)(Sx >> 8));
        o.Add((byte)Sy);
        o.Add((byte)(Sy >> 8));
        o.Add((byte)(0x80 | ((bpp - 1) << 4) | (bpp - 1)));
        o.Add(0);
        o.Add(0);
        for (int i = 0; i < colorMapSize; i++)
        {
            o.Add((byte)_red[i]);
            o.Add((byte)_green[i]);
            o.Add((byte)_blue[i]);
        }

        o.Add((byte)',');
        o.Add(0);
        o.Add(0);
        o.Add(0);
        o.Add(0);
        o.Add((byte)Sx);
        o.Add((byte)(Sx >> 8));
        o.Add((byte)Sy);
        o.Add((byte)(Sy >> 8));
        o.Add(0);
        o.Add((byte)initCodeSize);
        GifCompress(initCodeSize + 1, st);
        o.Add(0);
        o.Add((byte)';');
        return [.. o];
    }

    private void GifCompress(int initBits, GifState s)
    {
        const int hsize = 5003, maxbits = 12, maxmaxcode = 1 << maxbits;
        s.GInitBits = initBits;
        s.CurBits = 0;
        s.CurAccum = 0;
        s.ClearFlg = false;
        s.NBits = initBits;
        s.MaxCode = (1 << s.NBits) - 1;
        s.ClearCode = 1 << (initBits - 1);
        s.EofCode = s.ClearCode + 1;
        s.FreeEnt = s.ClearCode + 2;
        s.ACount = 0;
        long next = 0, total = (long)Sx * Sy;
        int NextPixel() => next >= total ? -1 : _pixels[next++];
        int ent = NextPixel();
        int hshift = 0;
        for (long fcode0 = hsize; fcode0 < 65536L; fcode0 *= 2L)
            ++hshift;
        hshift = 8 - hshift;
        Array.Fill(s.HTab, -1L);
        GifOutput(s, s.ClearCode);
        int c;
        while ((c = NextPixel()) != -1)
        {
            long fcode = ((long)c << maxbits) + ent;
            int i = (c << hshift) ^ ent;
            bool nomatch = false;
            if (s.HTab[i] == fcode)
            {
                ent = s.CodeTab[i];
                continue;
            }

            if (s.HTab[i] < 0)
            {
                nomatch = true;
            }
            else
            {
                int disp = hsize - i;
                if (i == 0)
                    disp = 1;
                while (true)
                {
                    if ((i -= disp) < 0)
                        i += hsize;
                    if (s.HTab[i] == fcode)
                    {
                        ent = s.CodeTab[i];
                        break;
                    }

                    if (s.HTab[i] > 0)
                        continue;
                    nomatch = true;
                    break;
                }
            }

            if (!nomatch)
                continue;
            GifOutput(s, ent);
            ent = c;
            if (s.FreeEnt < maxmaxcode)
            {
                s.CodeTab[i] = s.FreeEnt++;
                s.HTab[i] = fcode;
            }
            else
            {
                Array.Fill(s.HTab, -1L);
                s.FreeEnt = s.ClearCode + 2;
                s.ClearFlg = true;
                GifOutput(s, s.ClearCode);
            }
        }

        GifOutput(s, ent);
        GifOutput(s, s.EofCode);
    }

    private static void GifOutput(GifState s, int code)
    {
        const int maxbits = 12, maxmaxcode = 1 << maxbits;
        s.CurAccum &= Masks[s.CurBits];
        if (s.CurBits > 0)
            s.CurAccum |= (long)code << s.CurBits;
        else
            s.CurAccum = code;
        s.CurBits += s.NBits;
        while (s.CurBits >= 8)
        {
            CharOut(s, (int)(s.CurAccum & 0xff));
            s.CurAccum >>= 8;
            s.CurBits -= 8;
        }

        if (s.FreeEnt > s.MaxCode || s.ClearFlg)
        {
            if (s.ClearFlg)
            {
                s.NBits = s.GInitBits;
                s.MaxCode = (1 << s.NBits) - 1;
                s.ClearFlg = false;
            }
            else
            {
                ++s.NBits;
                s.MaxCode = s.NBits == maxbits ? maxmaxcode : (1 << s.NBits) - 1;
            }
        }

        if (code == s.EofCode)
        {
            while (s.CurBits > 0)
            {
                CharOut(s, (int)(s.CurAccum & 0xff));
                s.CurAccum >>= 8;
                s.CurBits -= 8;
            }

            FlushChar(s);
        }
    }

    private static void CharOut(GifState s, int c)
    {
        s.Accum[s.ACount++] = (byte)c;
        if (s.ACount >= 254)
            FlushChar(s);
    }

    private static void FlushChar(GifState s)
    {
        if (s.ACount > 0)
        {
            s.Out.Add((byte)s.ACount);
            for (int i = 0; i < s.ACount; i++)
                s.Out.Add(s.Accum[i]);
            s.ACount = 0;
        }
    }
}
