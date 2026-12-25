// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Runtime.CompilerServices;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>The program stopped as the library does ("Died: ..."): <see cref="Exception.Message"/> is the text of the last line, <see cref="Errors"/> the lines printed before it.</summary>
public sealed class EmbossFeatureDiedException(string message, IReadOnlyList<string> errors) : Exception(message)
{
    public IReadOnlyList<string> Errors { get; } = errors;

    /// <summary>What the program had written to its output before it died (the tables it had read and written before the one that ends it).</summary>
    public string Output { get; init; } = "";
}

/// <summary>The databases a feature input may name: the files of the run and the definitions of the databases.</summary>
/// <param name="Files">The files of the run by name (the files of a database directory are listed from them).</param>
/// <param name="Definitions">The definitions of databases (the text of <c>.embossrc</c>); null = those of the configuration of the run (<see cref="EmbossRunEnvironment.Configuration"/>).</param>
public sealed record EmbossFeatureDatabases(IReadOnlyDictionary<string, string> Files, IReadOnlyList<string>? Definitions = null)
{
    private EmbossNames? _names;
    private bool _read;

    /// <summary>The run the databases are asked in (what their servers answer, the hosts that do not resolve); null = the run of the caller.</summary>
    public EmbossRunEnvironment? Run { get; init; }

    // the definitions, read once for the inputs of a run as the sequence input reads them (ajNamInit: an error of them stops the program before anything is read)
    internal EmbossNames? Names(EmbossFeatureReadContext context)
    {
        if (_read)
            return _names;
        _read = true;
        _names = Definitions is null ? EmbossRunEnvironment.Current.Configuration : null;
        if (_names is not null)
            return _names;
        _names = EmbossNames.ParseWithStandard(name => Files.TryGetValue(name, out string? t) ? t : null, EmbossSeqall.ConfigName, [.. Definitions ?? []]);
        if (_names is not null)
        {
            context.Messages.AddRange(_names.Messages);
            if (_names.ErrorCount > 0)
                throw new EmbossFeatureDiedException("Died: Error(s) in configuration files", [.. context.Messages]);
        }

        return _names;
    }
}

/// <summary>
/// The <c>features</c> / <c>featuresall</c> input of an ACD program (<c>acdSetFeatures</c> of <c>ajacd.c</c>, <c>feattabinQryProcess</c> / <c>ajQuerystrParse*</c> of <c>ajfeatread.c</c> / <c>ajquery.c</c>): the value is a file name with an optional <c>format::</c>
/// prefix and <c>[begin:end:r]</c> range suffix (the <c>-fformat</c> qualifier is set on the wrong field of the input object and has no effect), the tables are read from it one after the other, the first with the range
/// <c>-fbegin</c> / <c>-fend</c> applied. A5-8c3e, B09 F241. The value may name a database (<c>db:id</c>) with a feature access method (<c>das</c>, <c>chado</c>, <c>gcg</c>, <c>embossgcg</c>) or a text method, or an
/// <c>http://</c> / <c>ftp://</c> address (the reply given by the run); a table is returned when its sequence name matches the query (<c>feattabinQueryMatch</c>). B09 WP113f.
/// </summary>
public sealed class EmbossFeatureInput
{
    // the state of the one table the input reads into (see EmbossFeatureStream.TypeTouched)
    private readonly StrongBox<bool> _typeTouched = new();
    private static readonly Regex RegFmt = new("^([A-Za-z0-9-]*)::(.*)$", RegexOptions.CultureInvariant | RegexOptions.Singleline);
    private static readonly Regex RegRange = new(@"^(.*)[[](-?[0-9]*):(-?[0-9]*)(:(r)?)?[]]$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase);

    private static readonly Regex RegList = new("^(@|[Ll][Ii][Ss][Tt]:+)([^:].*)$", RegexOptions.CultureInvariant | RegexOptions.Singleline);
    private static readonly Regex RegSpecial = new("^(@|[Ll][Ii][Ss][Tt]:+|[Aa][Ss][Ii][Ss]:+)", RegexOptions.CultureInvariant);
    private static readonly Regex RegAsis = new("^[Aa][Ss][Ii][Ss]:+([^:].*)$", RegexOptions.CultureInvariant | RegexOptions.Singleline);

    private readonly Func<string, string?> _files;
    private readonly EmbossQueryEnv _env;
    private readonly EmbossTextin _textin = new();                    // feattabin->Input: the query object lives as long as the input (ajFeattabinClear clears it for every value of a list)
    private readonly EmbossFeatureReadContext _context;
    private readonly EmbossRunEnvironment? _run;
    private readonly List<(string Ufo, int Format)> _list = [];
    private readonly EmbossSeqFeatureTable? _first;
    private EmbossFeatureStream? _stream;
    private string _qry = "";
    private int _format;
    private int _depth;
    private int _expansions;
    private bool _firstReturned;

    /// <summary>The messages the library printed (<c>Warning: ...</c>, <c>Error: ...</c>) so far, in order.</summary>
    public IReadOnlyList<string> Errors => _context.Messages;

    /// <param name="value">The value of the <c>-features</c> parameter: a file, <c>format::file</c>, <c>file[begin:end:r]</c>, <c>@listfile</c> or <c>list::listfile</c> (the lines of a list file are values of the same kinds: <c>#</c> starts a comment, a line has one word).</param>
    /// <param name="files">The files by name: null when the file does not exist.</param>
    /// <param name="fbegin">The value of <c>-fbegin</c> (default 1).</param>
    /// <param name="fend">The value of <c>-fend</c> (default: the length of the first table).</param>
    /// <param name="context">The state of the feature library of the run.</param>
    /// <param name="parameter">The name of the ACD parameter (for the message of the program that dies).</param>
    /// <param name="attempts">How often the ACD asks for the value before it dies (2 for <c>featuresall</c>).</param>
    /// <param name="databases">The databases the value may name; null = files and addresses only.</param>
    /// <exception cref="EmbossFeatureDiedException">The value is no feature file ("Bad value for '-features' and no more retries"): the ACD asks twice, so every message of the reading is printed twice.</exception>
    public EmbossFeatureInput(string value, Func<string, string?> files, int fbegin, int? fend, EmbossFeatureReadContext context, string parameter = "features", int attempts = 2, EmbossFeatureDatabases? databases = null)
    {
        _context = context;
        _files = files;
        _run = databases?.Run;
        using var scope = EnterRun();
        _env = Environment(files, databases, context);
        for (int attempt = 0; attempt < attempts && _first is null; attempt++)
        {
            _qry = value;                                // ajFeattabinQryS
            _stream = null;
            _format = 0;
            _list.Clear();
            _first = ReadOrDie();
        }

        if (_first is null)
            throw new EmbossFeatureDiedException($"Died: {context.Program} terminated: Bad value for '-{parameter}' and no more retries", _context.Messages);
        int len = _first.Length;
        int end = fend ?? len;
        _first.Start = unchecked((uint)PositionOf(len, 1, fbegin));
        _first.End = unchecked((uint)PositionOf(len, (int)_first.Start, end));
    }

    // ajFatal of an access method (and the failed assertion of the library) ends the program: what the library had printed is in front of it
    private EmbossSeqFeatureTable? ReadOrDie()
    {
        try
        {
            return Read();
        }
        catch (EmbossFatalException e)
        {
            throw new EmbossFeatureDiedException(e.Message, [.. _context.Messages]);
        }
        catch (EmbossProgramFatalException e)
        {
            throw new EmbossFeatureDiedException(e.Message, [.. _context.Messages]);
        }
    }

    // ajFeattabinRead: the next table of the open file; when there is none (or no file yet) the next query of the list is processed, and so on
    private EmbossSeqFeatureTable? Read()
    {
        bool listdata = false;
        EmbossSeqFeatureTable? table;
        if (_stream is not null && !(_stream.IsMade && _list.Count > 0))
        {
            table = _stream.Next();
        }
        else if (_list.Count > 0)
        {
            listdata = true;
            Pop();
            if (!Process(_qry) && _list.Count == 0)
                return null;
            table = _stream?.Next();
        }
        else
        {
            if (!Process(_qry) && _list.Count == 0)
                return null;
            if (_list.Count > 0)
                listdata = true;
            table = _stream?.Next();
        }

        while (table is null && _list.Count > 0)
        {
            if (listdata)
                _context.Error($"Failed to read data data '{_qry}'");
            listdata = true;
            Pop();
            if (!Process(_qry))
                continue;
            table = _stream?.Next();
        }

        if (table is null && listdata)
            _context.Error($"Failed to read data data '{_qry}'");
        return table;
    }

    // what the query of an input asks: the files and, with databases, their definitions
    private static EmbossQueryEnv Environment(Func<string, string?> files, EmbossFeatureDatabases? databases, EmbossFeatureReadContext context)
    {
        if (databases is null)
            return new EmbossQueryEnv { Files = files };
        var names = databases.Names(context);
        var set = databases.Files;
        return new EmbossQueryEnv
        {
            Files = name => name == "stdin" ? EmbossRunEnvironment.Current.Stdin ?? "" : files(name),
            Names = names,
            IsDatabase = name => names?.IsDatabase(name) ?? false,
            IsServer = name => names?.IsServerName(name) ?? false,
            Directory = dir => EmbossSeqall.ListDirectory(set, dir),
            Matching = pattern => EmbossSeqall.Matching(set, pattern),
        };
    }

    private void Pop()
    {
        (_qry, _format) = _list[0];
        _list.RemoveAt(0);
    }

    // feattabinQryProcess: "format::" (not for a list or asis), "[begin:end:r]" range, "@list" / "list::", then ajQuerystrParseRead: a database, an address or a file ("asis::" is refused for features)
    private bool Process(string value)
    {
        string qry = value.Trim(' ', '\t', '\n');
        string named = "";
        if (!RegSpecial.IsMatch(qry))
        {
            var m = RegFmt.Match(qry);
            if (m.Success)
            {
                string name = m.Groups[1].Value.Length > 0 ? m.Groups[1].Value : "unknown";
                qry = m.Groups[2].Value;
                int f = EmbossFeatureFormats.Find(name);
                if (f >= 0)
                {
                    _format = f;
                    named = name;
                }
                else
                {
                    _context.Error($"Unknown input format '{name}'");
                    _context.Error($"Unknown input format '{name}'\n");
                }
            }
        }

        // the range of the query (ajQuerystrParseRange): the methods of a server ask for it
        int begin = 0, end = 0;
        var mr = RegRange.Match(qry);
        if (mr.Success)
        {
            qry = mr.Groups[1].Value;
            CStr.ToInt(mr.Groups[2].Value, out begin);
            CStr.ToInt(mr.Groups[3].Value, out end);
        }

        qry = qry.Trim(' ', '\t', '\n');
        var ml = RegList.Match(qry);
        if (ml.Success)
            return ListProcess(ml.Groups[2].Value);
        if (RegAsis.IsMatch(qry))
        {
            _context.Error("Unknown input format 'asis'");
            _context.Error($"asis:: not supported by datatype for '{qry}'");
            return false;
        }

        var textin = _textin;
        textin.Clear();
        (textin.Qry, textin.Formatstr) = (value, named);
        textin.Query.DataType = "features";
        textin.Query.Formatstr = named;
        (textin.Query.SeqinBegin, textin.Query.SeqinEnd) = (begin, end);
        var result = EmbossQueryParse.ParseRead(ref qry, textin, FormatFound, _env, _context);
        int format = EmbossFeatureFormats.Find(textin.Formatstr);
        if (format >= 0)
            _format = format;                                     // feattabinFormatSet: the format of the definition of a database
        return Open(result, textin.Query);
    }

    // feattabinformatFind
    private bool FormatFound(string format)
    {
        if (EmbossFeatureFormats.Find(format) >= 0)
            return true;
        if (format.Length > 0)
            _context.Error($"Unknown input format '{format}'");
        return false;
    }

    // the input of what the query has opened
    private bool Open(EmbossQueryParse.ReadResult result, EmbossQuery query)
    {
        Func<EmbossSeqFeatureTable, bool> match = table => Accepts(query, table.SeqId);
        if (result.Table is { } made)
        {
            if (EmbossFeatureFormats.Table[_format].Name != "chado")
            {
                // an access without a row has failed: the reader of another format finds nothing in an input that has no buffer
                _stream = null;
                return result.Ok
                    ? throw new InvalidOperationException("The reference program dies by a fault here: the reader of the format reads the lines of the input, and a CHADO database gives none.")
                    : false;
            }

            _stream = new EmbossFeatureStream(made, _format, _context) { TypeTouched = _typeTouched };
            return result.Ok;
        }

        // an access that fails after it has read a reply leaves the buffer: it is read when the list has more queries
        if (!result.Ok && result.Lines is null)
            return false;
        var (buffer, more) = Buffer(result, query);
        _stream = new EmbossFeatureStream(buffer, _format, _context)
        {
            TypeTouched = _typeTouched,
            Match = match,
            More = more,
            Chunk = result.Chunk is { } chunk
                ? () =>
                {
                    var next = chunk();
                    return next.Ok ? Buffer(next, query).Buffer : null;
                }
                : null,
        };
        return result.Ok;
    }

    // the buffer of a result of an access method and, for a method that is called again for every table (textin->Single), how to get the next one
    private static (EmbossFeatureLines Buffer, Func<EmbossFeatureLines, EmbossFeatureLines?>? More) Buffer(EmbossQueryParse.ReadResult result, EmbossQuery query)
    {
        Func<EmbossFeatureLines, EmbossFeatureLines?>? more = null;
        if (result.Next is { } following)
        {
            var next = following;
            more = old =>
            {
                var again = next();
                if (!again.Ok)
                    return null;
                next = again.Next ?? next;
                if (!again.Nofile)
                    return Buffer(again, query).Buffer;
                if (!again.Appends)
                    return Nofile(again.Lines ?? []);
                // gcg appends the lines of the next entry to the buffer that has no file
                return old.AllReadLinesHeld
                    ? throw new InvalidOperationException("The reference program dies by a fault here: the lines of the next entry are appended to a buffer whose lines have all been read, and the reader reads behind the read pointer.")
                    : Nofile([.. old.Unread, .. again.Lines ?? []]);
            };
        }

        if (result.Lines is { } loaded)
        {
            if (result.Nofile)
                return (Nofile(loaded), more);
            var (stripped, synthetic) = Stripped(loaded);
            return (EmbossFeatureLines.Loaded(stripped, result.LastLine.TrimEnd('\n'), synthetic), more);
        }

        if (result.HitTexts is { } hits)
        {
            int taken = 1;
            more = _ =>
            {
                if (taken < hits.Count)
                    return EmbossFeatureLines.FromText(hits[taken++]);
                return result.HitFault ? throw new InvalidOperationException(EmbossQueryParse.ReadResult.HitFaultMessage) : null;
            };
            return (EmbossFeatureLines.FromText(hits.Count > 0 ? hits[0] : ""), more);
        }

        long fpos = result.Offset > 0 ? result.Offset : query.Fpos;
        if (result.Texts is { Count: > 1 } texts)
        {
            // the files of a list are read one after the other (ajFilebuffNewListinList); an offset positions the first one
            var lines = new List<string>();
            var ends = new List<int>();
            for (int i = 0; i < texts.Count; i++)
            {
                string part = i == 0 && fpos > 0 ? texts[0][(int)Math.Min(fpos, texts[0].Length)..] : texts[i];
                lines.AddRange(EmbossSeqin.SplitLines(part).Select(l => l[..^1]));
                ends.Add(lines.Count);
            }

            return (new EmbossFeatureLines(lines) { FileEnds = ends, Missing = result.Missing }, more);
        }

        string text = result.Text ?? "";
        return (EmbossFeatureLines.FromText(fpos > 0 ? text[(int)Math.Min(fpos, text.Length)..] : text), more);
    }

    private static EmbossFeatureLines Nofile(IReadOnlyList<string> lines)
    {
        var (stripped, synthetic) = Stripped(lines);
        return EmbossFeatureLines.Nofile(stripped, synthetic);
    }

    // the readers take the lines without their line feed; the lines that have none are marked
    private static (List<string> Lines, HashSet<int> Synthetic) Stripped(IReadOnlyList<string> lines)
    {
        var synthetic = new HashSet<int>();
        var stripped = new List<string>(lines.Count);
        foreach (string line in lines)
        {
            if (line.EndsWith('\n'))
                stripped.Add(line[..^1]);
            else
            {
                synthetic.Add(stripped.Count);
                stripped.Add(line);
            }
        }

        return (stripped, synthetic);
    }

    // feattabinQueryMatch: the sequence name of a table against the fields id and acc (the query of a method that has searched is done)
    private static bool Accepts(EmbossQuery query, string name)
    {
        if (query.QryDone)
            return true;
        bool tested = false;
        foreach (var field in query.Fields)
        {
            if (field.Field == "id")
            {
                if (query.CaseId ? EmbossWild.Match(name, field.Wildquery) : EmbossWild.MatchCase(name, field.Wildquery))
                    return true;
                tested = true;
            }
            else if (field.Field == "acc" && EmbossWild.MatchCase(name, field.Wildquery))
            {
                return true;
            }
        }

        return !tested;
    }

    // feattabinListProcess: the words of the list file are queries that are appended to the pending ones; the first of them is processed
    private bool ListProcess(string listfile)
    {
        if (++_expansions > 2000)
            throw new InvalidOperationException("The reference program never stops here: a list file refers to itself (the depth check of the library sees only the nesting of one expansion, not the expansion of a list item read later).");
        if (++_depth > 16)
            throw new EmbossFeatureDiedException("Died: " + _context.Program + " terminated: Query list too deep", _context.Messages);
        try
        {
            string? text = _files(listfile);
            if (text is null)
            {
                _context.Error($"Failed to open list file '{listfile}'");
                return false;
            }

            var nodes = new List<(string Ufo, int Format)>();
            string[] lines = text.Split('\n');
            int count = lines.Length > 0 && lines[^1].Length == 0 ? lines.Length - 1 : lines.Length;
            for (int i = 0; i < count; i++)
            {
                string line = lines[i].TrimEnd('\r');
                int hash = line.IndexOf('#', StringComparison.Ordinal);
                if (hash >= 0)
                    line = line[..hash];
                int a = 0;
                while (a < line.Length && EmbossSeqFeatureTable.IsCSpace(line[a]))
                    a++;
                if (a >= line.Length)
                    continue;
                int b = a;
                while (b < line.Length && !EmbossSeqFeatureTable.IsCSpace(line[b]))
                    b++;
                int r = b;
                while (r < line.Length && EmbossSeqFeatureTable.IsCSpace(line[r]))
                    r++;
                if (r < line.Length)
                    _context.Error($"Bad record {i + 1} in list file '{listfile}'\n'{line}'");
                else
                    nodes.Add((line[a..b], _format));
            }

            _list.InsertRange(0, nodes);                  // ajListPushlist: the new queries go to the START of the pending ones
            if (_list.Count == 0)
                return false;
            Pop();
            return Process(_qry);
        }
        finally
        {
            _depth--;
        }
    }

    // ajFeattablePosII (unsigned: a negative result is a huge number, which is then cut to the length)
    private static int PositionOf(int ilen, int imin, int ipos)
    {
        uint jpos;
        if (ipos < 0)
            jpos = unchecked((uint)(ilen + ipos + 1));
        else
            jpos = ipos != 0 ? (uint)ipos : 1u;
        if (jpos > unchecked((uint)ilen))
            jpos = unchecked((uint)ilen);
        if (jpos < unchecked((uint)imin))
            jpos = unchecked((uint)imin);
        return unchecked((int)jpos);
    }

    /// <summary><c>ajFeattaballNext</c>: the next table (the first is the one the ACD read), or null.</summary>
    public EmbossSeqFeatureTable? Next()
    {
        if (!_firstReturned)
        {
            _firstReturned = true;
            return _first;
        }

        using var scope = EnterRun();
        return ReadOrDie();
    }

    private IDisposable? EnterRun() => _run is null ? null : EmbossRunEnvironment.Enter(_run);

    /// <summary>The state of the feature library the tables are read with.</summary>
    public EmbossFeatureReadContext Context => _context;
}

/// <summary>
/// The features of a sequence read from a separate file (<c>ajFeattableNewReadUfo</c> of <c>ajfeatread.c</c>, called by <c>seqReadFmt</c> when the sequence input has features, none came with the sequence and <c>-ufo</c>, <c>-fformat</c>
/// or <c>-fopenfile</c> name them): the UFO is <c>[format:]file</c>, the format of <c>-fformat</c> is used when the UFO has no prefix, the file is <c>-fopenfile</c> or <c>NAME.FORMAT</c> when the UFO names none; with no format every
/// format of the table is tried in turn. A5-8c3e, B09 F241.
/// </summary>
public static class EmbossFeatureUfo
{
    /// <summary>The table of the features, or null (no file, no features, a format that reads none).</summary>
    /// <param name="ufo">The UFO (<c>-ufo</c>), may be empty.</param>
    /// <param name="formatOption">The value of <c>-fformat</c>, null / empty = none.</param>
    /// <param name="fileOption">The value of <c>-fopenfile</c>, null / empty = none.</param>
    /// <param name="seqname">The name of the sequence (the name the file is taken from when nothing names it).</param>
    /// <param name="files">The files by name: null when the file does not exist.</param>
    /// <param name="context">The state of the feature library of the run.</param>
    public static EmbossSeqFeatureTable? Read(string ufo, string? formatOption, string? fileOption, string seqname, Func<string, string?> files, EmbossFeatureReadContext context)
    {
        var query = new EmbossFeatureQuery(formatOption, fileOption);
        query.AssignEmptySeqname(seqname);
        return query.Read(ufo, files, context);
    }

    // ajFeattableNewRead: blank lines are skipped, then the reader of the format reads the table
    internal static EmbossSeqFeatureTable? ReadTable(EmbossFeatureLines file, int format, string seqname, EmbossFeatureReadContext context)
    {
        string? line;
        while ((line = file.Next()) is not null)
        {
            if (!line.All(EmbossSeqFeatureTable.IsCSpace))
            {
                file.Clear(1);
                break;
            }
        }

        var table = new EmbossSeqFeatureTable(context) { SeqId = seqname };
        return EmbossFeatureFormats.Read(table, format, file) ? table : null;
    }
}

/// <summary>
/// The feature input object of a sequence input (<c>seqin-&gt;Ftquery</c>, an <c>AjPFeattabin</c>) as <c>ajFeattableNewReadUfo</c> uses it: the format name, the format, the file name and the sequence name are KEPT from one read to the next (the library assigns the
/// file name and the sequence name only when they are empty, and leaves the format of the last format it tried), so that the second sequence of a file is read with what the first one decided (B09 WP112d, F452).
/// </summary>
internal sealed class EmbossFeatureQuery(string? formatOption, string? fileOption)
{
    private static readonly System.Text.RegularExpressions.Regex RegFmt = new("^([A-Za-z0-9][A-Za-z0-9]+):+(.*)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant | System.Text.RegularExpressions.RegexOptions.Singleline);
    private static readonly System.Text.RegularExpressions.Regex RegFile = new("^(([A-Za-z]:)?[^:]+)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant | System.Text.RegularExpressions.RegexOptions.Singleline);

    private string _formatstr = formatOption ?? "";
    private string _filename = fileOption ?? "";
    private string _seqname = "";
    private int _format;

    /// <summary><c>ajStrAssignEmptyS(&amp;Ftquery-&gt;Seqname, Entryname)</c>.</summary>
    public void AssignEmptySeqname(string name)
    {
        if (_seqname.Length == 0)
            _seqname = name;
    }

    /// <summary>An embedded reader replaced the feature input object (<c>ajFeattabinNewSeqinSS</c>) and cleared it after reading (<c>ajFeattabinClear</c>): the names of the options are gone.</summary>
    public void ClearAfterEmbedded()
    {
        _formatstr = "";
        _filename = "";
        _seqname = "";
    }

    /// <summary><c>ajFeattableNewReadUfo</c>: the table of the features, or null (no file, no features, a format that reads none).</summary>
    public EmbossSeqFeatureTable? Read(string ufo, Func<string, string?> files, EmbossFeatureReadContext context)
    {
        string test = ufo;
        if (ufo.Length > 0)
        {
            var m = RegFmt.Match(ufo);
            if (m.Success)
            {
                _formatstr = m.Groups[1].Value.Length > 0 ? m.Groups[1].Value : "unknown";
                test = m.Groups[2].Value;
                int f = EmbossFeatureFormats.Find(_formatstr);
                if (f >= 0)
                {
                    _format = f;
                }
                else
                {
                    context.Error($"Unknown input feat format '{_formatstr}'");
                    context.Error($"unknown input feature table format '{_formatstr}'\nNO Features will be read in");
                }
            }
        }

        // featFormatSet
        if (_formatstr.Length > 0)
        {
            int f = EmbossFeatureFormats.Find(_formatstr);
            if (f >= 0)
                _format = f;
            else
                context.Error($"Unknown input feat format '{_formatstr}'");
        }

        var mf = RegFile.Match(test);
        if (mf.Success)
        {
            _filename = mf.Groups[1].Value;
        }
        else if (_seqname.Length > 0 && _formatstr.Length > 0)
        {
            if (_filename.Length == 0)
                _filename = _seqname + "." + _formatstr;
        }
        else
        {
            return null;
        }

        string? text = files(_filename);
        if (text is null)
            return null;
        var file = EmbossFeatureLines.FromText(text);
        if (_format != 0)
            return EmbossFeatureUfo.ReadTable(file, _format, _seqname, context);
        for (int i = 1; i < EmbossFeatureFormats.Table.Length; i++)
        {
            _format = i;
            var ret = EmbossFeatureUfo.ReadTable(file, i, _seqname, context);
            if (ret is not null)
                return ret;
            file.Reset();
        }

        return null;
    }
}
