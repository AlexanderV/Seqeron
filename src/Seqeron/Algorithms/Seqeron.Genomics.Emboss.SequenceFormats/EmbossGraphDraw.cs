// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using Seqeron.Genomics.Emboss.SequenceFormats.Plplot;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The graph of an ACD <c>graph</c> item (<c>AjPGraph</c> drawn with <c>ajGraphOpenWin</c> and <c>ajGraphicsDrawpos...</c>; the dot-plot programs <c>dottup</c>, <c>dotpath</c>, <c>polydot</c>; B09 WP110c, F427): the device is checked as
/// <c>ajGraphSetDevicetype</c> does (an exact name or a unique prefix of one among the devices that have an open function), and the devices that write text are ported: <c>data</c> (the file <c>NAME1.dat</c> of the drawing calls:
/// <c>GraphSetWin</c>, <c>ajGraphicsDrawposLine</c>, ...) and the ones that draw nothing (<c>none</c>, <c>null</c>, <c>text</c>). The devices that draw with plplot (<c>ps</c>, <c>png</c>, <c>svg</c>, ...) need the drivers of that library and are refused
/// (R15-12). The XY graph of the other ACD item type is <see cref="EmbossGraphXy"/>.
/// </summary>
public sealed class EmbossGraphDraw
{
    private readonly string _program;
    private readonly bool _data;
    private StringBuilder? _file;
    private string _fileName = "";
    private readonly List<string> _created = [];
    private readonly Dictionary<string, string> _files = [];
    private float _charscale = 1.0f;
    private int _colour;
    private int _num;
    private float _xmin, _xmax, _ymin, _ymax;
    private EmbossFeatureReadContext? _context;
    private bool _warnedFill;

    private EmbossGraphDraw(string program, bool data)
    {
        _program = program;
        _data = data;
        OutputFile = program;
    }

    /// <summary>The title, the description, the subtitle and the base of the output file names (<c>GraphNewPlplot</c>: the program name).</summary>
    public string Title = "", Desc = "", Subtitle = "", OutputFile;

    /// <summary>The labels of the axes (<c>ajGraphGetXlabelC</c> / <c>ajGraphGetYlabelC</c>); null = never set.</summary>
    public string? Xaxis, Yaxis;

    /// <summary>The directories that exist where the program runs; null = all.</summary>
    public IReadOnlyCollection<string>? ExistingDirectories { get; set; }

    /// <summary>The files the graph wrote, by name.</summary>
    public IReadOnlyDictionary<string, string> Files => _files;

    /// <summary>What closing the graph printed on the standard output (<c>Created name</c>).</summary>
    public string Stdout { get; private set; } = "";

    /// <summary>
    /// <c>acdSetGraph</c> of a value: the device name must be one of the devices with an open function; an unknown or ambiguous name dumps the devices and is an error of the ACD.
    /// </summary>
    /// <returns>The graph; null when the value is refused (the messages are in <paramref name="context"/>).</returns>
    /// <exception cref="InvalidOperationException">The device draws with plplot.</exception>
    public static EmbossGraphDraw? Create(string program, string value, EmbossFeatureReadContext context)
    {
        int j = EmbossGraphXy.FindDevice(value, true, context);
        if (j < 0)
        {
            EmbossGraphXy.DumpDevices(context);
            context.Error($"Invalid graph value '{value}'");
            return null;
        }

        string kind = EmbossGraphXy.KindOf(j);
        var graph = new EmbossGraphDraw(program, kind == "data") { _kind = kind };
        if (graph.NeedsPlplot && PlGraph.Supports(kind))
            graph._plot = new PlGraph(kind, EmbossGraphXy.ExtensionOf(kind));
        return graph;
    }

    private PlGraph? _plot;

    /// <summary>The files of the run (the Hershey font files <c>plxtnd5.fnt</c> and <c>plstnd5.fnt</c> of the plplot library are among them: owner decision O-16).</summary>
    public IReadOnlyDictionary<string, string> RunFiles { get; set; } = new Dictionary<string, string>();

    private void Settle(EmbossFeatureReadContext context)
    {
        if (_plot is null)
            return;
        _context = context;
        _plot.Stream.RunFiles = RunFiles;
        _plot.Stream.ExistingDirectories = ExistingDirectories;
        _plot.Stream.Stdin = EmbossRunEnvironment.Current.Stdin;
        _plot.Stream.Display = EmbossRunEnvironment.Current.Display;
    }

    // plplot stops the program (plexit): the standard output and the files so far, the messages of the library, status 1
    private T Guard<T>(Func<T> call)
    {
        try
        {
            return call();
        }
        catch (PlExitException)
        {
            Flush();
            Stdout += _plot!.TakeStdout();
            throw new EmbossGraphAbortException(Stdout, EmbossRunResult.Join(_context?.Messages ?? []), _plot.OutputFiles());
        }
        finally
        {
            Flush();
        }
    }

    private void Guard(Action call) => Guard(() =>
    {
        call();
        return 0;
    });

    // the messages the library printed on the error stream
    private void Flush()
    {
        if (_plot is null || _context is null)
            return;
        string text = _plot.TakeStderr();
        if (text.Length > 0)
            _context.Messages.Add(text.EndsWith('\n') ? text[..^1] : text);
    }

    private string _kind = "";

    /// <summary>The device draws with plplot (the program cannot be run).</summary>
    public bool NeedsPlplot => _kind is not ("data" or "none");

    /// <summary>The device is drawn by the plplot port (the drivers that are ported).</summary>
    public bool IsPlot => _plot is not null;

    /// <summary><c>ajGraphSetOutdirS</c>: the directory is put in front of the output file name.</summary>
    public void SetOutdir(string dir)
    {
        OutputFile = EmbossGraphXy.WithOutdir(OutputFile, dir);
    }

    /// <summary><c>ajGraphSetOutfileS</c>.</summary>
    public void SetOutfile(string name)
    {
        if (name.Length > 0)
            OutputFile = name;
    }

    /// <summary><c>ajGraphAppendTitleS</c>: a graph without a title is titled "description of what".</summary>
    public void AppendTitle(string what)
    {
        if (Title.Length > 0)
            return;
        Title = Desc.Length > 0 ? $"{Desc} of {what}" : $"{_program} of {what}";
    }

    // ajFmtPrintF("%f") of a float or a double: 6 decimals (cvt_f: sprintf, then ajFmtPutd pads the digits after the sign with zeros to the precision: a nan / inf of the glibc text becomes "000nan" / "-000inf")
    private static string F(double v)
    {
        if (!double.IsNaN(v) && !double.IsInfinity(v))
            return CFormat.Fixed(v, 6);
        string sign = double.IsNegative(v) ? "-" : "";
        return sign + "000" + (double.IsNaN(v) ? "nan" : "inf");
    }

    /// <summary>
    /// <c>ajGraphOpenWin</c>: opens the output (the file <c>NAME1.dat</c> of the data device; a directory that does not exist is an error of the library and the drawing goes nowhere), gives an untitled graph the name of the program and an
    /// unsubtitled one the date, and writes the title, the subtitle and the window.
    /// </summary>
    /// <exception cref="InvalidOperationException">The device draws with plplot.</exception>
    public void OpenWin(float xmin, float xmax, float ymin, float ymax, EmbossFeatureReadContext context, DateTime runDate)
    {
        if (NeedsPlplot && _plot is null)
            throw new InvalidOperationException($"The graph device '{_kind}' draws with plplot (the driver of the device is not ported: use -graph data, none or a ported device).");
        _context = context;
        _xmin = xmin;
        _xmax = xmax;
        _ymin = ymin;
        _ymax = ymax;
        if (_data)
        {
            _num = 1;
            _fileName = OutputFile + "1.dat";
            if (EmbossGraphXy.OpenOutput(_fileName, ExistingDirectories, context))
            {
                _file = new StringBuilder();
                _created.Add(_fileName);
            }
        }

        if (Title.Length == 0)
            Title = _program;
        if (Subtitle.Length == 0)
            Subtitle = EmbossDates.Report(runDate);
        if (_plot is not null)
        {
            Settle(context);
            _plot.Stream.Now = runDate;
            Guard(() => _plot.OpenWin(OutputFile, Title, Subtitle, GraphFlags.Xy, xmin, xmax, ymin, ymax));
            return;
        }

        if (_file is null)
            return;
        _file.Append("##Maintitle ").Append(Title).Append('\n');
        _file.Append("##Subtitle ").Append(Subtitle).Append('\n');
        _file.Append("##Graphic\n##Screen x1 ").Append(F(xmin)).Append(" y1 ").Append(F(ymin)).Append(" x2 ").Append(F(xmax)).Append(" y2 ").Append(F(ymax)).Append('\n');
    }

    /// <summary><c>ajGraphicsSetCharscale</c>: a scale of 0 changes nothing.</summary>
    /// <returns>The scale before.</returns>
    public float SetCharscale(float scale)
    {
        if (_plot is not null)
            return Guard(() => _plot.SetCharscale(scale));
        float old = _charscale;
        if (scale != 0)
            _charscale = scale;
        return old;
    }

    /// <summary><c>ajGraphicsGetCharsize</c>: the default height of a character and the current scale (the data device keeps both in the library: 4.0 and the scale set so far).</summary>
    public (float Height, float Scale) GetCharsize() => _plot is not null ? Guard(() => _plot.GetCharsize()) : (4.0f, _charscale);

    /// <summary><c>ajGraphGetParamsPage</c>: the width and the height of the page of the device (<c>data</c>: 960 x 768; the null devices have none: 0 x 0).</summary>
    public (int Width, int Height) GetParamsPage()
    {
        if (_plot is not null)
            return Guard(() => _plot.GetParamsPage(EmbossGraphXy.PageSizeOf(_kind)));
        return _data ? (960, 768) : (0, 0);
    }

    /// <summary><c>ajGraphicsSetPortrait</c> (<c>plsori</c>): the data device and the null devices keep nothing.</summary>
    public void SetPortrait(bool set)
    {
        if (_plot is not null)
            Guard(() => _plot.SetPortrait(set));
    }

    /// <summary>
    /// <c>ajGraphNewpage</c> (<c>GraphDatafileNext</c> of the data device): the file is closed and the next one, <c>NAME</c> + the number + <c>.dat</c>, is opened; it starts with the window of the graph. A directory that does not exist is an error of the
    /// library and what is drawn next goes nowhere. The null devices draw nothing.
    /// </summary>
    public void NewPage()
    {
        if (_plot is not null)
        {
            Guard(() => _plot.Newpage(Title, Subtitle, GraphFlags.Xy, true, _xmin, _xmax, _ymin, _ymax, false));
            return;
        }

        if (!_data || _context is null)
            return;
        if (_file is not null)
            _files[_fileName] = _file.ToString();
        _file = null;
        _num++;
        _fileName = OutputFile + _num.ToString(System.Globalization.CultureInfo.InvariantCulture) + ".dat";
        if (!EmbossGraphXy.OpenOutput(_fileName, ExistingDirectories, _context))
            return;
        _created.Add(_fileName);
        _file = new StringBuilder();
        _file.Append("##Graphic\n##Screen x1 ").Append(F(_xmin)).Append(" y1 ").Append(F(_ymin)).Append(" x2 ").Append(F(_xmax)).Append(" y2 ").Append(F(_ymax)).Append('\n');
    }

    /// <summary>
    /// <c>ajGraphicsDrawposRectFill</c>: the data device writes <c>Shaded Rectangle</c>; the first fill on a null device makes plplot warn that the driver has no hardware fills (the warning is on the standard error).
    /// </summary>
    public void RectFill(double x, double y, double x2, double y2)
    {
        if (_plot is not null)
        {
            Guard(() => _plot.RectFill((float)x, (float)y, (float)x2, (float)y2));
            return;
        }

        if (_data)
        {
            _file?.Append("Shaded Rectangle x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append('\n');
            return;
        }

        if (!_warnedFill && _context is not null)
        {
            _warnedFill = true;
            _context.Messages.Add("\n*** PLPLOT WARNING ***\nDriver does not support hardware solid fills, switching to software fill.\n");
        }
    }

    /// <summary><c>ajGraphicsSetFgcolour</c>: the colour the next objects are drawn in; the colour before.</summary>
    public int SetFgcolour(int colour)
    {
        if (_plot is not null)
            return Guard(() => _plot.SetFgcolour(colour));
        int old = _colour;
        int col = colour;
        while (col > 15)
            col -= 16;                                  // a colour past the last starts again at the first
        if (col < 0)
            return old;
        _colour = col;
        return old;
    }

    /// <summary><c>ajGraphicsDrawposLine</c>.</summary>
    public void Line(double x, double y, double x2, double y2)
    {
        if (_plot is not null)
            Guard(() => _plot.Line((float)x, (float)y, (float)x2, (float)y2));
        else
            _file?.Append("Line x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append('\n');
    }

    /// <summary><c>ajGraphicsDrawposRect</c>.</summary>
    public void Rect(double x, double y, double x2, double y2)
    {
        if (_plot is not null)
            Guard(() => _plot.Rect((float)x, (float)y, (float)x2, (float)y2));
        else
            _file?.Append("Rectangle x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append('\n');
    }

    /// <summary><c>ajGraphicsDrawposTextAtstart</c>.</summary>
    public void TextAtstart(double x, double y, string text)
    {
        if (_plot is not null)
            Guard(() => _plot.TextAtstart((float)x, (float)y, text));
        else
            Text("Text1", x, y, text);
    }

    /// <summary><c>ajGraphicsDrawposTextAtmid</c>.</summary>
    public void TextAtmid(double x, double y, string text)
    {
        if (_plot is not null)
            Guard(() => _plot.TextAtmid((float)x, (float)y, text));
        else
            Text("Text2", x, y, text);
    }

    /// <summary><c>ajGraphicsDrawposTextAtend</c>.</summary>
    public void TextAtend(double x, double y, string text)
    {
        if (_plot is not null)
            Guard(() => _plot.TextAtend((float)x, (float)y, text));
        else
            Text("Text3", x, y, text);
    }

    private void Text(string kind, double x, double y, string text)
        => _file?.Append(kind).Append(" x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" colour ").Append(_colour).Append(" size ").Append(F(_charscale)).Append(' ').Append(text).Append('\n');

    /// <summary><c>ajGraphicsDrawposTextAtlineJustify</c> (the justification of the library call is 0.5 for the programs: the call of the C code is <c>ajGraphicsDrawposTextAtlineJustify(x, y, x2, y2, text, just)</c>).</summary>
    public void TextAtlineJustify(double x, double y, double x2, double y2, string text, float just = 0.5f)
    {
        if (_plot is not null)
            Guard(() => _plot.TextAtlineJustify((float)x, (float)y, (float)x2, (float)y2, text, just));
        else
            _file?.Append("Textline x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append(" size ").Append(F(_charscale)).Append(' ').Append(text).Append('\n');
    }

    /// <summary><c>ajGraphicsClose</c>: the file is closed and "Created name" is printed for every file the graph opened (the standard output).</summary>
    public void Close()
    {
        if (_plot is not null)
        {
            Guard(() => _plot.Close());
            Stdout += _plot.TakeStdout();
            foreach (var (name, content) in _plot.OutputFiles())
                _files[name] = content;
            return;
        }

        if (_file is not null)
            _files[_fileName] = _file.ToString();
        var sb = new StringBuilder();
        foreach (string f in _created)
            sb.Append("Created ").Append(f).Append('\n');
        _created.Clear();
        _file = null;
        Stdout += sb.ToString();
    }
}
