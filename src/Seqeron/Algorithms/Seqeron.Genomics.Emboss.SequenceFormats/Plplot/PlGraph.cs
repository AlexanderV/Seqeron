// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (ajgraph.c: the calls of the library to plplot; LGPL).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3358, S927, S3604, CA1805, S3871, S2325, S127, S1264, S1871, S4143, S108, S1854, S1905, S3776, S107, S1066, S1121, S1481, S2589, S3626, S1125, S1172, S125, S1144, CA1823, IDE0051, IDE0052, S4487, CS0414, S2933, S1450 // the port keeps the control flow and the typing of the C sources
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats.Plplot;

/// <summary>The flags of a graph (<c>AJGRAPH_*</c> of ajgraph.h).</summary>
internal static class GraphFlags
{
    public const int XBottom = 0x0001, YLeft = 0x0002, XTop = 0x0004, YRight = 0x0008, XTick = 0x0010, YTick = 0x0020, XLabel = 0x0040, YLabel = 0x0080, Title = 0x0100, JoinPoints = 0x0200, Overlap = 0x0400,
        YNumlabelLeft = 0x0800, YInvertTick = 0x1000, YGrid = 0x2000, XNumlabelAbove = 0x4000, XInvertTick = 0x8000, XGrid = 0x10000, CirclePoints = 0x20000, Subtitle = 0x40000, Gaps = 0x80000;

    /// <summary><c>GRAPH_XY</c>.</summary>
    public const int Xy = XBottom + YLeft + XTop + YRight + XTick + YTick + YLabel + JoinPoints + XLabel + Title + Subtitle + Overlap;
}

/// <summary>
/// The drawing of a graph on a plplot device as <c>ajgraph.c</c> does it (<c>ajGraphOpenWin</c>, <c>ajGraphicsDrawpos...</c>, <c>GraphxyGeneral</c>, <c>GraphClose</c>): the library keeps its state in statics
/// (the colour, the character scale, the white background), here in the object of the one graph of the run.
/// </summary>
internal sealed class PlGraph
{
    private const int MaxCol = 15;
    private static readonly float FltMin = BitConverter.Int32BitsToSingle(0x00800000);
    private readonly PlStream _pls;
    private readonly string _device, _ext;
    private bool _ready;
    private string _graphBasename = "", _graphExtension = "";
    private int _currentFg;
    private readonly bool _currentBgWhite = true;
    private float _charSize = 4.0f, _charScale = 1.0f;

    /// <summary>The plplot device name of a graph device (<c>graphType[].Device</c>) and its extension; null when the device is not drawn by this port.</summary>
    public static bool Supports(string device) => PlDrivers.Create(device) is not null;

    public PlGraph(string device, string ext)
    {
        _device = device;
        _ext = ext;
        _pls = new PlStream(device);
    }

    public PlStream Stream => _pls;

    /// <summary>The files the stream wrote, by name (Latin-1: one character a byte).</summary>
    public IReadOnlyDictionary<string, string> OutputFiles()
    {
        var d = new Dictionary<string, string>();
        foreach (string name in _pls.FileOrder)
            d[name] = _pls.Files[name].Latin1();
        return d;
    }

    private void Fore()
    {
        int colour = _currentFg;
        if (_currentBgWhite)
        {
            if (colour == 0)
                colour = MaxCol;
            else if (colour == MaxCol)
                colour = 0;
        }

        _pls.Col0(colour);
    }

    private void Back()
    {
        if (_currentBgWhite)
        {
            _pls.Scol0(0, 255, 255, 255);
            _pls.Scol0(MaxCol, 0, 0, 0);
        }
    }

    private void Init()
    {
        if (!_ready)
            _pls.Init();
        _ready = true;
        float fold = SetCharscale(0.0f);
        SetCharscale(fold);
    }

    /// <summary><c>ajGraphicsSetCharscale</c>.</summary>
    public float SetCharscale(float scale)
    {
        float old = _charScale;
        if (scale != 0)
        {
            _charScale = scale;
            _pls.Schr(0.0f, scale);
        }

        return old;
    }

    /// <summary><c>ajGraphicsSetFgcolour</c>.</summary>
    public int SetFgcolour(int colour)
    {
        int col = colour;
        while (col > MaxCol)
            col -= MaxCol + 1;
        if (col < 0)
            return _currentFg;
        int old = _currentFg;
        _currentFg = col;
        Fore();
        return old;
    }

    /// <summary><c>ajGraphicsGetCharsize</c>: plgchr (the default height and the height of the characters).</summary>
    public (float Height, float Scale) GetCharsize()
    {
        _pls.Gchr(out float def, out float ht);
        return (def, ht);
    }

    /// <summary><c>ajGraphGetParamsPage</c> (the length and the height of the page: the size of the device of the table when plplot has none yet).</summary>
    public (int Width, int Height) GetParamsPage((int Width, int Height) tableSize)
    {
        _pls.Gpage(out _, out _, out int xl, out int yl, out _, out _);
        if (xl == 0)
            xl = tableSize.Width;
        if (yl == 0)
            yl = tableSize.Height;
        return (xl, yl);
    }

    /// <summary>The text the library printed on the error stream since the last call.</summary>
    public string TakeStderr()
    {
        string t = _pls.Stderr.ToString();
        _pls.Stderr.Clear();
        return t;
    }

    /// <summary>The text the library printed on the standard output since the last call.</summary>
    public string TakeStdout()
    {
        string t = _pls.Stdout.ToString();
        _pls.Stdout.Clear();
        return t;
    }

    /// <summary><c>ajGraphicsSetPagesize</c>.</summary>
    public void SetPagesize(int width, int height) => _pls.Spage(0.0f, 0.0f, width, height, 0, 0);

    /// <summary><c>ajGraphicsSetPortrait</c>.</summary>
    public void SetPortrait(bool set) => _pls.SetOri(set ? 1 : 0);

    /// <summary><c>GraphSetName</c> (the devices with a file): the name of the output file, once, before the stream is initialised.</summary>
    public void SetName(string outputFile)
    {
        if (_ext == "null" || _ready)
            return;
        _pls.PxSfnam(outputFile, _ext);
        _graphBasename = outputFile;
        _graphExtension = _ext.StartsWith('.') ? _ext[1..] : _ext;
    }

    /// <summary><c>ajGraphOpenWin</c> after the device is set and the file named: the colours, <c>plinit</c>, the page, the titles and the window.</summary>
    public void OpenWin(string outputFile, string title, string subtitle, int flags, float xmin, float xmax, float ymin, float ymax)
    {
        SetName(outputFile);
        Back();
        Init();
        Fore();
        _pls.Adv(0);
        LabelTitle((flags & GraphFlags.Title) != 0 ? title : "", (flags & GraphFlags.Subtitle) != 0 ? subtitle : "");
        _pls.Vpor(0.0f, 1.0f, 0.0f, 1.0f);
        _pls.Wind(xmin, xmax, ymin, ymax);
    }

    private static string KeepRange(string s, int max, int keep) => s.Length > max ? s[..Math.Min(s.Length, keep)] + "..." : s;

    private void LabelTitle(string title, string subtitle)
    {
        string t = KeepRange(title, 55, 56);
        _pls.Vsta();
        if (t.Length > 0)
        {
            float fold = SetCharscale(1.0f);
            _pls.Mtex("t", 4.0f, 0.5f, 0.5f, t);
            SetCharscale(fold);
        }

        t = KeepRange(subtitle, 95, 96);
        if (t.Length > 0)
        {
            float fold = SetCharscale(1.0f);
            SetCharscale(0.5f);
            _pls.Mtex("t", 5.0f, 0.5f, 0.5f, t);
            SetCharscale(fold);
        }
    }

    /// <summary><c>ajGraphNewpage</c> (a page of the same window: the title, the colour and the scale are set again).</summary>
    public void Newpage(string title, string subtitle, int flags, bool windowSet, float xstart, float xend, float ystart, float yend, bool resetDefaults)
    {
        _pls.Adv(0);
        if (resetDefaults)
        {
            SetFgcolour(0);
            SetCharscale(1.0f);
            return;
        }

        int cold = SetFgcolour(0);
        float fold = SetCharscale(0.0f);
        LabelTitle((flags & GraphFlags.Title) != 0 ? title : " ", (flags & GraphFlags.Subtitle) != 0 ? subtitle : " ");
        _pls.Vpor(0.0f, 1.0f, 0.0f, 1.0f);
        if (windowSet)
            _pls.Wind(xstart, xend, ystart, yend);
        else
            _pls.Wind(0.0f, 480.0f, 0.0f, 640.0f);
        SetFgcolour(cold);
        SetCharscale(fold);
    }

    // ---- the drawing calls
    public void Line(float x, float y, float x2, float y2) => _pls.Join(x, y, x2, y2);

    public void Rect(float x, float y, float x2, float y2)
        => _pls.Line(5, [x, x, x2, x2, x], [y, y2, y2, y, y]);

    public void RectFill(float x, float y, float x2, float y2)
        => _pls.Fill(4, [x, x, x2, x2], [y, y2, y2, y]);

    public void Text(float x, float y, float dx, float dy, float just, string txt) => _pls.Ptex(x, y, dx, dy, just, txt);

    /// <summary><c>ajGraphicsDrawposTextAtstart</c>.</summary>
    public void TextAtstart(float x, float y, string txt) => Text(x, y, 1.0f, 0.0f, 0.0f, txt);

    /// <summary><c>ajGraphicsDrawposTextAtmid</c>.</summary>
    public void TextAtmid(float x, float y, string txt) => Text(x, y, 1.0f, 0.0f, 0.5f, txt);

    /// <summary><c>ajGraphicsDrawposTextAtend</c>.</summary>
    public void TextAtend(float x, float y, string txt) => Text(x, y, 1.0f, 0.0f, 1.0f, txt);

    /// <summary><c>ajGraphicsDrawposTextAtlineJustify</c>.</summary>
    public void TextAtlineJustify(float x, float y, float x2, float y2, string txt, float just) => Text(x, y, x2 - x, y2 - y, just, txt);

    // ---- the XY graph (GraphxyGeneral)
    private void Plenv(float xmin, float xmax, float ymin, float ymax, int flags)
    {
        _pls.Adv(0);
        _pls.Vsta();
        _pls.Wind(xmin, xmax, ymin, ymax);
        var xopt = new StringBuilder();
        var yopt = new StringBuilder();
        if ((flags & GraphFlags.XBottom) != 0) xopt.Append('b');
        if ((flags & GraphFlags.YLeft) != 0) yopt.Append('b');
        if ((flags & GraphFlags.XTop) != 0) xopt.Append('c');
        if ((flags & GraphFlags.YRight) != 0) yopt.Append('c');
        if ((flags & GraphFlags.XTick) != 0)
        {
            xopt.Append("ts");
            if ((flags & GraphFlags.XInvertTick) != 0) xopt.Append('i');
            xopt.Append((flags & GraphFlags.XNumlabelAbove) != 0 ? 'm' : 'n');
        }

        if ((flags & GraphFlags.YTick) != 0)
        {
            yopt.Append("ts");
            if ((flags & GraphFlags.YInvertTick) != 0) yopt.Append('i');
            yopt.Append((flags & GraphFlags.YNumlabelLeft) != 0 ? 'm' : 'n');
        }

        if ((flags & GraphFlags.XGrid) != 0) xopt.Append('g');
        if ((flags & GraphFlags.YGrid) != 0) yopt.Append('g');
        _pls.Box(xopt.Length == 0 ? " " : xopt.ToString(), 0.0f, 0, yopt.Length == 0 ? " " : yopt.ToString(), 0.0f, 0);
    }

    private void SetLabels(string? x, string? y, string? title, string? subtitle)
    {
        _pls.Mtex("t", 2.5f, 0.5f, 0.5f, title ?? "");
        _pls.Mtex("b", 3.2f, 0.5f, 0.5f, x ?? "");
        _pls.Mtex("l", 5.0f, 0.5f, 0.5f, y ?? "");
        float fold = SetCharscale(0.0f);
        SetCharscale(fold / 2.0f);
        _pls.Mtex("t", 1.5f, 0.5f, 0.5f, subtitle ?? "");
        SetCharscale(fold);
    }

    /// <summary>One set of points of an XY graph as the drawing needs it.</summary>
    internal sealed record XyData(float[] X, float[] Y, float MinX, float MaxX, float MinY, float MaxY, int Colour, string Title, string Subtitle, string Xaxis, string Yaxis, IReadOnlyList<EmbossGraphObject> Objects);

    private void ArrayLine(float[] x, float[] y, int n)
    {
        _pls.Line(n, x, y);
    }

    private void ArrayGaps(float[] x, float[] y, int n)
    {
        for (int i = 1; i < n; i++)
        {
            if (x[i] != FltMin && x[i - 1] != FltMin && y[i] != FltMin && y[i - 1] != FltMin)
                _pls.Join(x[i - 1], y[i - 1], x[i], y[i]);
        }
    }

    private void DataDraw(IReadOnlyList<EmbossGraphObject> objects)
    {
        foreach (var o in objects)
        {
            int temp = SetFgcolour(o.Colour);
            switch (o.Kind)
            {
                case "Rectangle":
                    Rect(o.X1, o.Y1, o.X2, o.Y2);
                    break;
                case "Filled Rectangle":
                    RectFill(o.X1, o.Y1, o.X2, o.Y2);
                    break;
                case "Text":
                    TextAtstart(o.X1, o.Y1, o.Text);
                    break;
                case "Line":
                    Line(o.X1, o.Y1, o.X2, o.Y2);
                    break;
            }

            SetFgcolour(temp);
        }
    }

    /// <summary><c>GraphxyGeneral</c> (<c>closeit</c>: the files are listed and the stream is closed by the caller).</summary>
    public string XyGeneral(string title, string subtitle, string? xaxis, string? yaxis, int flags, float xstart, float xend, float ystart, float yend, IReadOnlyList<XyData> graphs, IReadOnlyList<EmbossGraphObject> mainObjects, string program, DateTime today)
    {
        string titleText = title;
        string defaultTitle = $"{program} ({today.Day:00}/{today.Month:00}/{today.Year % 100:00})";
        if ((flags & GraphFlags.Overlap) != 0)
        {
            Back();
            Init();
            Fore();
            if (graphs.Count > 0)
            {
                xstart = graphs[0].MinX;
                xend = graphs[0].MaxX;
                ystart = graphs[0].MinY;
                yend = graphs[0].MaxY;
            }

            Plenv(xstart, xend, ystart, yend, flags);
            if ((flags & GraphFlags.Title) != 0 && titleText.Length <= 1)
                titleText += defaultTitle;
            SetLabels((flags & GraphFlags.XLabel) != 0 ? xaxis : null, (flags & GraphFlags.YLabel) != 0 ? yaxis : null, (flags & GraphFlags.Title) != 0 ? titleText : null, (flags & GraphFlags.Subtitle) != 0 ? subtitle : null);
            foreach (var g in graphs)
            {
                int old = SetFgcolour(g.Colour);
                if ((flags & GraphFlags.CirclePoints) != 0)
                    _pls.Poin(g.X.Length, g.X, g.Y, 9);
                if ((flags & GraphFlags.JoinPoints) != 0)
                {
                    if ((flags & GraphFlags.Gaps) != 0)
                        ArrayGaps(g.X, g.Y, g.X.Length);
                    else
                        ArrayLine(g.X, g.Y, g.X.Length);
                }

                SetFgcolour(old);
            }

            DataDraw(mainObjects);
        }
        else
        {
            Back();
            Init();
            Fore();
            _pls.Adv(0);
            _pls.Ssub(1, graphs.Count);
            if ((flags & GraphFlags.Title) != 0 && titleText.Length <= 1)
                titleText += defaultTitle;
            foreach (var g in graphs)
            {
                Plenv(g.MinX, g.MaxX, g.MinY, g.MaxY, flags);
                string gtitle = g.Title.Length == 0 && (flags & GraphFlags.Title) != 0 ? titleText : g.Title;
                string gsub = g.Subtitle.Length == 0 && (flags & GraphFlags.Subtitle) != 0 ? subtitle : g.Subtitle;
                SetLabels((flags & GraphFlags.XLabel) != 0 ? g.Xaxis : null, (flags & GraphFlags.YLabel) != 0 ? g.Yaxis : null, (flags & GraphFlags.Title) != 0 ? gtitle : null, (flags & GraphFlags.Subtitle) != 0 ? gsub : null);
                int old = SetFgcolour(g.Colour);
                if ((flags & GraphFlags.CirclePoints) != 0)
                    _pls.Poin(g.X.Length, g.X, g.Y, 9);
                if ((flags & GraphFlags.JoinPoints) != 0)
                {
                    if ((flags & GraphFlags.Gaps) != 0)
                        ArrayGaps(g.X, g.Y, g.X.Length);
                    else
                        ArrayLine(g.X, g.Y, g.X.Length);
                }

                SetFgcolour(old);
                DataDraw(g.Objects);
            }
        }

        return titleText;
    }

    /// <summary><c>GraphClose</c>: "Created name" for the output file, then <c>plend</c>. The standard output of the run is in the stream (the devices that draw on it).</summary>
    public void Close()
    {
        // ajGraphicsGetOutfiles: plgfam gives the member (0 = a single file, named by plgfnam)
        if (_pls.Member != 0)
        {
            for (int j = 1; j <= _pls.Member; j++)
                _pls.Stdout.Append("Created ").Append(_graphBasename).Append('.').Append(j).Append('.').Append(_graphExtension).Append('\n');
        }
        else if (_pls.FileName is { Length: > 0 } name)
            _pls.Stdout.Append("Created ").Append(name).Append('\n');

        _pls.End();
    }
}
