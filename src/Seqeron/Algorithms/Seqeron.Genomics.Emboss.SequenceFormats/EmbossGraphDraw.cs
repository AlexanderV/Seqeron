// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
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
        return new EmbossGraphDraw(program, kind == "data") { _kind = kind };
    }

    private string _kind = "";

    /// <summary>The device draws with plplot (the program cannot be run).</summary>
    public bool NeedsPlplot => _kind is not ("data" or "none");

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

    // ajFmtPrintF("%f") of a float or a double: 6 decimals
    private static string F(double v) => CFormat.Fixed(v, 6);

    /// <summary>
    /// <c>ajGraphOpenWin</c>: opens the output (the file <c>NAME1.dat</c> of the data device; a directory that does not exist is an error of the library and the drawing goes nowhere), gives an untitled graph the name of the program and an
    /// unsubtitled one the date, and writes the title, the subtitle and the window.
    /// </summary>
    /// <exception cref="InvalidOperationException">The device draws with plplot.</exception>
    public void OpenWin(float xmin, float xmax, float ymin, float ymax, EmbossFeatureReadContext context, DateTime runDate)
    {
        if (NeedsPlplot)
            throw new InvalidOperationException($"The graph device '{_kind}' draws with plplot (the graph is not ported: use -graph data or none).");
        if (_data)
        {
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
        if (_file is null)
            return;
        _file.Append("##Maintitle ").Append(Title).Append('\n');
        _file.Append("##Subtitle ").Append(Subtitle).Append('\n');
        _file.Append("##Graphic\n##Screen x1 ").Append(F(xmin)).Append(" y1 ").Append(F(ymin)).Append(" x2 ").Append(F(xmax)).Append(" y2 ").Append(F(ymax)).Append('\n');
    }

    /// <summary><c>ajGraphicsSetCharscale</c>.</summary>
    public void SetCharscale(float scale)
    {
        if (scale != 0)
            _charscale = scale;
    }

    /// <summary><c>ajGraphicsSetFgcolour</c>: the colour the next objects are drawn in; the colour before.</summary>
    public int SetFgcolour(int colour)
    {
        int old = _colour;
        if (colour is >= 0 and <= 15)
            _colour = colour;
        return old;
    }

    /// <summary><c>ajGraphicsDrawposLine</c>.</summary>
    public void Line(double x, double y, double x2, double y2)
        => _file?.Append("Line x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append('\n');

    /// <summary><c>ajGraphicsDrawposRect</c>.</summary>
    public void Rect(double x, double y, double x2, double y2)
        => _file?.Append("Rectangle x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append('\n');

    /// <summary><c>ajGraphicsDrawposTextAtstart</c>.</summary>
    public void TextAtstart(double x, double y, string text) => Text("Text1", x, y, text);

    /// <summary><c>ajGraphicsDrawposTextAtmid</c>.</summary>
    public void TextAtmid(double x, double y, string text) => Text("Text2", x, y, text);

    /// <summary><c>ajGraphicsDrawposTextAtend</c>.</summary>
    public void TextAtend(double x, double y, string text) => Text("Text3", x, y, text);

    private void Text(string kind, double x, double y, string text)
        => _file?.Append(kind).Append(" x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" colour ").Append(_colour).Append(" size ").Append(F(_charscale)).Append(' ').Append(text).Append('\n');

    /// <summary><c>ajGraphicsDrawposTextAtlineJustify</c>.</summary>
    public void TextAtlineJustify(double x, double y, double x2, double y2, string text)
        => _file?.Append("Textline x1 ").Append(F(x)).Append(" y1 ").Append(F(y)).Append(" x2 ").Append(F(x2)).Append(" y2 ").Append(F(y2)).Append(" colour ").Append(_colour).Append(" size ").Append(F(_charscale)).Append(' ').Append(text).Append('\n');

    /// <summary><c>ajGraphicsClose</c>: the file is closed and "Created name" is printed for every file the graph opened (the standard output).</summary>
    public void Close()
    {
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
