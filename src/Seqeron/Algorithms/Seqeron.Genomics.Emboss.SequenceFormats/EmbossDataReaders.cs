// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2325, S1172
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.IO.Compression;

/// <summary><c>ajFilebuff</c> as the readers of the data inputs use it: the lines read are kept (until the buffer is set unbuffered), so a reader that fails can be followed by the next one from the start.</summary>
internal sealed class EmbossDataBuffer
{
    private readonly Queue<(string Name, EmbossLineFile? File)> _next;
    private EmbossLineFile _file;
    private readonly List<string> _kept = [];
    private int _pos;
    private bool _unbuffered;
    private string _last = "";

    /// <summary>The files in reading order: the next one is opened when a file has ended and no line is kept (<c>ajFileReopenNext</c>).</summary>
    public EmbossDataBuffer(IReadOnlyList<(string Name, EmbossLineFile? File)> files)
    {
        _next = new Queue<(string, EmbossLineFile?)>(files.Skip(1));
        (Name, _file) = (files[0].Name, files[0].File!);
    }

    /// <summary>The buffer of a reply of a server: every line is held, the end of the connection was found, the connection has no name.</summary>
    public EmbossDataBuffer(IReadOnlyList<string> loaded, string last)
    {
        _next = new Queue<(string, EmbossLineFile?)>();
        (Name, _file) = ("", new EmbossLineFile(""));
        _file.ReadToEnd();
        _kept.AddRange(loaded);
        _last = last;
        IsLoaded = true;
    }

    /// <summary>The name the messages print (<c>%F</c>).</summary>
    public string Name { get; private set; }

    /// <summary>The position in the file that is read (the text of the standard input that was consumed).</summary>
    public int Position => _file.Position;

    public bool IsBuffered => !_unbuffered;

    /// <summary>The buffer holds every line of a reply of a server.</summary>
    public bool IsLoaded { get; }

    /// <summary>The last file the reading went on to could not be opened (a null file of the list): the stream is closed, and the library dies when it closes the list.</summary>
    public bool StreamClosed { get; private set; }

    /// <summary>The last <paramref name="lines"/> lines that were taken from a loaded buffer are still to be read.</summary>
    public void GiveBack(int lines) => _pos = Math.Max(_pos - lines, 0);

    public bool IsEof => _file.IsEof;

    public bool IsEmpty => _pos >= _kept.Count && _file.IsEof && _next.Count == 0;

    /// <summary><c>ajFilebuffIsEnded</c>: the file has been read to its end and no line is kept.</summary>
    public bool IsEnded => IsEof && _kept.Count == 0;

    /// <summary>The bytes of the file that is read, one in each character.</summary>
    public string FileText => _file.Text;

    /// <summary>The reader of the blocks has read the file to its end.</summary>
    public void End()
    {
        _file.ReadToEnd();
        _next.Clear();
        _kept.Clear();
        _pos = 0;
    }

    public void SetUnbuffered() => _unbuffered = true;

    public void Reset() => _pos = 0;

    /// <summary><c>ajBuffreadLine</c>: the next line with its end of line; false at the end.</summary>
    public bool Read(out string line)
    {
        while (true)
        {
            if (_pos < _kept.Count)
            {
                line = _kept[_pos++];
                return true;
            }

            if (_file.Read(out line))
            {
                _last = line;
                if (!_unbuffered)
                {
                    _kept.Add(line);
                    _pos++;
                }

                return true;
            }

            if (_kept.Count > 0 || _next.Count == 0)
                return false;
            var (name, file) = _next.Dequeue();
            StreamClosed = file is null;
            EmbossRunEnvironment.Current.FileList.Set(this, StreamClosed);
            if (file is null)
                return false;                                   // freopen fails: the read finds the end; the next one goes on with the file that follows
            (Name, _file) = (name, file);
        }
    }

    /// <summary>All lines that are left are read; their number.</summary>
    public int ReadToEnd()
    {
        int count = 0;
        while (Read(out _))
            count++;
        return count;
    }

    /// <summary><c>ajFilebuffClear</c>: the lines read before the last <paramref name="lines"/> are dropped (-1: all); an unbuffered file can keep only the line read last.</summary>
    public void Clear(int lines)
    {
        int first = lines < 0 ? _kept.Count : Math.Max(_pos - lines, 0);
        if (_unbuffered && _pos == _kept.Count)
            first = _pos;
        _kept.RemoveRange(0, Math.Min(first, _kept.Count));
        _pos = 0;
        if (_unbuffered && _kept.Count == 0 && lines == 1)
            _kept.Add(_last);
    }
}

/// <summary>The entry a data reader found: the identifier the outputs are named after and what a query tests.</summary>
internal sealed class EmbossDataEntry
{
    public string Id = "", Name = "", Definition = "";

    /// <summary><c>obo-&gt;Db</c>: the prefix of the identifier of an ontology term, else the database it was read from.</summary>
    public string Db = "";

    /// <summary>The entry of a data resource catalogue file.</summary>
    public EmbossResource? Resource;
}

/// <summary>What the data readers need from the run.</summary>
internal sealed class EmbossDataEnvironment
{
    public required EmbossQueryEnv Query { get; init; }

    /// <summary>The messages of the library in their order (<c>Error: ...</c>, <c>Warning: ...</c>).</summary>
    public required EmbossFeatureReadContext Context { get; init; }

    /// <summary>The text of a file of the run; null when there is none.</summary>
    public required Func<string, string?> Files { get; init; }

    /// <summary>The names of the files that match a name with wildcards, in the order they are read.</summary>
    public required Func<string, IReadOnlyList<string>> Matching { get; init; }

    /// <summary>The length of the sequence a query reads (the ranges of a reference sequence); null when it cannot be read, which the reading has then reported.</summary>
    public required Func<string, long?> SequenceLength { get; init; }

    public string Stdin { get; init; } = "";

    public int StdinPosition;

    /// <summary>A buffer keeps the standard input open ("Standard input in use").</summary>
    public bool StdinOpen;
}

/// <summary>
/// One input of the ACD types <c>assembly</c>, <c>obo</c>, <c>refseq</c>, <c>resource</c>, <c>taxon</c>, <c>url</c>, <c>variation</c>, <c>text</c> and <c>xml</c> (<c>AjSTextin</c> with the reader of its type: <c>ajassemread.c</c>,
/// <c>ajoboread.c</c>, <c>ajrefseqread.c</c>, <c>ajresourceread.c</c>, <c>ajtaxread.c</c>, <c>ajurlread.c</c>, <c>ajvarread.c</c>, <c>ajtextread.c</c>, <c>ajxmlread.c</c>; B09 WP112y2). No program of the port reads the data:
/// what decides the messages, the success, the name of the entry and whether the reference dies by a fault is ported.
/// </summary>
internal sealed partial class EmbossDataInput
{
    private readonly EmbossDataEnvironment _env;
    private EmbossDataBuffer? _buffer;
    private readonly List<(string Qry, string Formatstr, int Format)> _list = [];
    private int _format, _records, _depth, _expansions;
    private bool _dataread, _datadone, _stdin, _commentKept;

    // the data resource catalogue entry of a url query (urlin->Resource)
    private EmbossResource? _queryResource;

    // the access method of a server or of an OBDA index is called again: for the next entry (textin->Single), for the next chunk of entries (textin->ChunkEntries)
    private Func<EmbossQueryParse.ReadResult>? _again, _chunk;

    // the entries an index has found (textin->Single): every read after the first takes the next one
    private IReadOnlyList<string>? _hits;
    private int _nextHit;
    private string _hitName = "";
    private bool _hitFault;
    private bool _rejected;                 // the parser has stopped in front of the end of the file: the end was not reached

    // the contigs of an assembly and the references it did not know: the object keeps them from one read to the next
    private readonly List<string> _contigs = [];
    private readonly HashSet<string> _ignored = new(StringComparer.Ordinal);

    public EmbossDataInput(string kind, EmbossDataEnvironment env)
    {
        Kind = kind;
        _env = env;
    }

    public string Kind { get; }

    public EmbossTextin Textin { get; } = new();

    public EmbossDataEntry Entry { get; private set; } = new();

    /// <summary>The <c>-swiss</c>, <c>-embl</c>, <c>-accession</c> and <c>-identifier</c> qualifiers of a url input.</summary>
    public bool Swiss, Embl;

    public string Accession = "", IdentifierTypes = "";

    /// <summary>The reference dies by a fault when it frees the data of the entry at its exit.</summary>
    public bool CrashAtExit { get; private set; }

    private bool IsUrl => Kind == "url";

    /// <summary><c>ajXxxinQryS</c>: the query of the next read; the list of pending queries and the format stay.</summary>
    public void SetQuery(string query)
    {
        CloseBuffer();
        Textin.Clear();
        Textin.Qry = query;
        _records = 0;
        _dataread = _datadone = _commentKept = false;
        _queryResource = null;
        Swiss = Embl = false;
        Accession = IdentifierTypes = "";
        Textin.Fpos = 0;
        Textin.Query.DataType = Kind == "text" ? "unknown" : Kind;         // the text reader leaves the type of its query open
    }

    private void CloseBuffer()
    {
        if (_buffer is { StreamClosed: true })                                 // the list of files of a database is closed
            throw new EmbossProgramFatalException(EmbossRunEnvironment.FileListFailure.Fatal());
        Consume();
        if (_stdin)
            _env.StdinOpen = false;
        _buffer = null;
        _stdin = false;
        _hits = null;
        _again = _chunk = null;
    }

    // what the buffer has read of the standard input is gone; the file stays open while the buffer exists
    private void Consume()
    {
        if (_stdin && _buffer is not null)
            _env.StdinPosition = _buffer.Position;
    }

    /// <summary><c>ajXxxinRead</c> / <c>ajXxxinLoad</c>: the query (or the next of a list file) is opened and read.</summary>
    /// <summary>The input object is deleted: its file is closed (<c>ajRefseqinDel</c>).</summary>
    public void Delete() => CloseBuffer();

    public bool Read()
    {
        bool fromList = false, ok;
        if (_buffer is not null)
        {
            ok = (_hits is null || NextHit()) && (_again is null || Access(_again)) && Load();
        }
        else if (_list.Count > 0)
        {
            fromList = true;
            Pop();
            if (!Process() && _list.Count == 0)
                return Done(false);
            ok = Load();
        }
        else
        {
            if (!Process() && _list.Count == 0)
                return Done(false);
            fromList = _list.Count > 0;
            ok = Load();
        }

        while (!ok && _list.Count > 0)
        {
            if (fromList)
                _env.Context.Error(Failure(true));
            fromList = true;
            Pop();
            if (!Process())
                continue;
            ok = Load();
        }

        if (!ok && fromList)
            _env.Context.Error(Failure(false));
        return Done(ok);
    }

    private bool Done(bool ok)
    {
        Consume();
        // the data of an assembly cannot be freed: the program dies at its exit
        CrashAtExit |= ok && Kind == "assembly";
        return ok;
    }

    private string Failure(bool more)
    {
        string what = Kind switch
        {
            "assembly" => "assembly data",
            "obo" => "obo term",
            "refseq" => "reference sequence data",
            "resource" => "data data",
            "taxon" => more ? "taxons" : "taxon",
            "url" => "url data",
            "variation" => "variation data",
            "text" => "text data",
            _ => "xml data",
        };
        return $"Failed to {(Kind == "variation" ? "load" : "read")} {what} '{Textin.Qry}'";
    }

    private void Pop()
    {
        var (query, formatstr, format) = _list[0];
        _list.RemoveAt(0);
        SetQuery(query);
        Textin.Formatstr = formatstr;
        _format = format;
    }

    // the access method is called again: it opens the next entry it has found
    private bool NextHit()
    {
        if (_nextHit >= _hits!.Count)
            return _hitFault ? throw new InvalidOperationException(EmbossQueryParse.ReadResult.HitFaultMessage) : false;
        _buffer = new EmbossDataBuffer([(_hitName, new EmbossLineFile(_hits[_nextHit++]))]);
        return true;
    }

    // the access method is called again and its file is opened
    private bool Access(Func<EmbossQueryParse.ReadResult> method)
    {
        var result = method();
        if (!result.Ok)
            return false;
        Open(result);
        return true;
    }

    /// <summary>The data of an access that has been made (<c>ajResourceinRead</c> of an input that is open already): the first entry that answers the query.</summary>
    public bool ReadAccessed(EmbossQueryParse.ReadResult result)
    {
        if (result.DbName is { } database)
            Textin.Db = database;
        FindFormat(Textin.Formatstr, out _format);
        Open(result);
        return Load();
    }

    // ajXxxinformatFind: a name of the type (any case) or an EDAM identifier it lists; the readers of every type but text report the other names
    private bool FindFormat(string format, out int index)
    {
        var (names, obo) = EmbossNamTables.InputFormats[Kind];
        if (format.Length == 0)                                     // no format is no unknown format
        {
            index = 0;
            return false;
        }

        for (index = 0; index < names.Length; index++)
        {
            if (string.Equals(names[index], format, StringComparison.OrdinalIgnoreCase) || (index < obo.Length && obo[index] == format && format != "0000"))
                return true;
        }

        index = 0;
        if (Kind != "text")
            _env.Context.Error($"Unknown input format '{format}'");
        return false;
    }

    // xxxinQryProcess
    private bool Process()
    {
        string query = Textin.Qry;
        EmbossQueryParse.ParseFormat(ref query, Textin, f => FindFormat(f, out _), _env.Context);
        if (EmbossQueryParse.ParseListfile(ref query))
            return ListProcess(query);
        try
        {
            return OpenQuery(query);
        }
        catch (EmbossProgramFatalException e) when (IsUrl)
        {
            // the url reader does not stop at the read error of a directory: the reference recurses until its stack overflows
            throw new InvalidOperationException("The reference program dies by a fault here: a directory is read as a url input.", e);
        }
    }

    // the access to a query that is no list file: the files of the query are opened
    private bool OpenQuery(string query)
    {
        EmbossQueryParse.ReadResult result;
        try
        {
            result = EmbossQueryParse.ParseRead(ref query, Textin, f => FindFormat(f, out _), _env.Query, _env.Context);
        }
        catch (EmbossProgramFatalException)
        {
            // the port reads a file where the query is parsed; the library opens it there (a directory opens) and finds the format once more before the first read fails
            if (Textin.Formatstr.Length > 0)
                FindFormat(Textin.Formatstr, out _);
            throw;
        }

        // an access that fails after it has read a reply leaves the buffer, which is read when the list has more queries
        if (!result.Ok && (result.Lines is null || _list.Count == 0))
            return false;
        _queryResource = Textin.Query.Resource;
        if (result.DbName is { } database)
            Textin.Db = database;                                       // textin->Db: set by the access methods that open a database
        if (Textin.Formatstr.Length > 0 && FindFormat(Textin.Formatstr, out int index))
            _format = index;
        Open(result);
        return result.Ok;
    }

    private void Open(EmbossQueryParse.ReadResult result)
    {
        CloseBuffer();
        (_again, _chunk) = (result.Next, result.Chunk);
        if (result.Lines is { } loaded && !result.Stream)
        {
            _buffer = new EmbossDataBuffer(loaded, result.LastLine);
            return;
        }

        var files = new List<(string, EmbossLineFile?)>();
        if (result.Lines is { } connection)
        {
            files.Add(("", new EmbossLineFile(string.Concat(connection))));       // an FTP address: the server has applied the offset, and the messages name no file
        }
        else if (result.Asis)
        {
            files.Add(("asis", new EmbossLineFile(result.Text ?? "")));
        }
        else if (result.HitTexts is { } hits)
        {
            if (hits.Count > 0)
            {
                files.Add((result.Filename, new EmbossLineFile(hits[0])));
                (_hits, _nextHit, _hitName, _hitFault) = (hits, 1, result.Filename, result.HitFault);
            }
        }
        else if ((result.PerFileNames || result.DbName is null or "") && result.Names is { } names)
        {
            // the files of a wildcard, each named as the messages print it; an offset positions the first one
            for (int i = 0; i < names.Count; i++)
            {
                string text = result.Texts![i];
                files.Add((names[i], result.Missing?.Contains(i) == true ? null : new EmbossLineFile(text, i == 0 ? (int)Math.Clamp(Textin.Query.Fpos, 0, text.Length) : 0)));
            }
        }
        else if (result.Texts is { } texts)
        {
            files.AddRange(texts.Select((t, i) => (result.Filename, result.Missing?.Contains(i) == true ? null : new EmbossLineFile(t))));
        }
        else if (result.DbName is null && result.Filename == "stdin")
        {
            files.Add(("stdin", new EmbossLineFile(_env.Stdin, _env.StdinPosition)));
            _stdin = _env.StdinOpen = true;
        }
        else if (result.Text is not null)
        {
            long offset = result.Offset > 0 ? result.Offset : Textin.Query.Fpos;
            files.Add((result.Filename, new EmbossLineFile(result.Text, (int)Math.Clamp(offset, 0, result.Text.Length))));
        }

        if (files.Count > 0)
            _buffer = new EmbossDataBuffer(files);
    }

    // xxxinListProcess: the words of the list file are queries that go to the start of the pending ones; the first of them is processed
    private bool ListProcess(string listfile)
    {
        if (++_expansions > 2000)
            throw new InvalidOperationException("The reference program never stops here: a list file refers to itself.");
        if (++_depth > 16)
            throw new EmbossAcdDieException(["Died: Query list too deep"]);
        try
        {
            string? text = listfile == "stdin" ? _env.Stdin[Math.Min(_env.StdinPosition, _env.Stdin.Length)..] : _env.Files(listfile);
            if (text is null)
            {
                _env.Context.Error($"Failed to open list file '{listfile}'");
                return false;
            }

            if (listfile == "stdin")
                _env.StdinPosition = _env.Stdin.Length;
            var nodes = new List<(string, string, int)>();
            var file = new EmbossLineFile(text);
            int record = 0;
            while (file.Read(out string line))
            {
                record++;
                line = line.TrimEnd('\n', '\r');
                int hash = line.IndexOf('#', StringComparison.Ordinal);
                if (hash >= 0)
                    line = line[..hash];
                var (word, rest) = Word(line);
                if (word.Length == 0)
                    continue;
                if (rest.Length > 0)
                    _env.Context.Error($"Bad record {record.ToString(CultureInfo.InvariantCulture)} in list file '{listfile}'\n'{line}'");
                else
                    nodes.Add((word, Textin.Formatstr, _format));
            }

            _list.InsertRange(0, nodes);
            if (_list.Count == 0)
                return false;
            Pop();
            return Process();
        }
        finally
        {
            _depth--;
        }
    }

    // ajStrExtractWord: the first word and what follows the white space behind it
    private static (string Word, string Tail) Word(string line)
    {
        int a = 0;
        while (a < line.Length && EmbossSeqFeatureTable.IsCSpace(line[a]))
            a++;
        int b = a;
        while (b < line.Length && !EmbossSeqFeatureTable.IsCSpace(line[b]))
            b++;
        int r = b;
        while (r < line.Length && EmbossSeqFeatureTable.IsCSpace(line[r]))
            r++;
        return (line[a..b], line[r..]);
    }

    // xxxinRead: blank lines are skipped; a format that was not named is found by trying the readers that are marked for it
    private bool Load()
    {
        if (IsUrl)
            return UrlRead();                              // the library reads the url even when its query could not be processed
        if (_buffer is not { } buffer)
            return false;
        bool more = buffer.IsBuffered;
        while (more)
        {
            more = buffer.Read(out string line);
            if (!IsWhite(line))
            {
                buffer.Clear(1);
                break;
            }
        }

        var names = EmbossNamTables.InputFormats[Kind].Names;
        if (_format == 0)
        {
            for (int i = 1; i < names.Length; i++)
            {
                if (!Tried(names[i]))
                    continue;
                var status = ReadFormat(buffer, i);
                if (status == Status.Ok)
                    return true;
                if (status == Status.Eof)
                    return false;
                Entry = new EmbossDataEntry();
                if (_format != 0)
                    break;
            }

            if (_format == 0)
                return false;
        }
        else
        {
            buffer.SetUnbuffered();
            var status = ReadFormat(buffer, _format);
            if (status == Status.Ok)
                return true;
            if (status == Status.Fail)
                return false;
            if (status == Status.Eof && _records > 0)
                _env.Context.Error($"Error reading file '{buffer.Name}' with format '{names[_format]}': end-of-file before end of data (read {_records.ToString(CultureInfo.InvariantCulture)} records)");
            Entry = new EmbossDataEntry();
        }

        if (_chunk is { } chunk && buffer.IsEmpty)
        {
            if (!Access(chunk) || _buffer is not { } refilled)
                return false;
            buffer = refilled;
        }

        while (!buffer.IsEmpty)
        {
            var status = ReadFormat(buffer, _format);
            if (status == Status.Ok)
                return true;
            if (status is Status.Fail or Status.Eof)
                return false;
            Entry = new EmbossDataEntry();
        }

        return false;
    }

    private static bool IsWhite(string line) => line.All(EmbossSeqFeatureTable.IsCSpace);

    private bool Tried(string format) => Kind switch
    {
        "assembly" => format is "sam" or "maf" or "bam",
        "obo" => format == "obo",
        "refseq" => format == "emblcon",
        "taxon" => format is "ncbi" or "taxonomy",
        "variation" => format is "vcf40" or "vcf41" or "vcf3",
        "text" => format is "text" or "xml" or "obo",
        "xml" => format == "xml",
        _ => false,                                              // drcat is not tried: a resource file without a format fails
    };

    private enum Status
    {
        Ok,
        NoMatch,
        Fail,
        Eof,
    }

    private Status ReadFormat(EmbossDataBuffer buffer, int format)
    {
        // the records of an assembly or of a variation are counted on while its data are being read
        bool continued = Kind is "assembly" or "variation" && _dataread;
        if (!continued)
            _records = 0;
        _rejected = false;
        string name = EmbossNamTables.InputFormats[Kind].Names[format];
        if (ReadEntry(buffer, name))
        {
            if (Entry.Db.Length == 0)
                Entry.Db = Textin.Db;                                   // ajStrAssignEmptyS of the database of the input
            _dataread = true;
            _format = format;
            Textin.Formatstr = name;
            return Matches() ? Status.Ok : Status.NoMatch;
        }

        if (!_rejected && !buffer.IsBuffered && buffer.IsEof)
            return Status.Eof;
        buffer.Reset();
        return Status.Fail;
    }

    private bool ReadEntry(EmbossDataBuffer buffer, string format) => Kind switch
    {
        "obo" => ReadObo(buffer),
        "resource" => ReadDrcat(buffer),
        "taxon" => format == "taxonomy" ? ReadAll(buffer) : ReadNcbi(buffer),
        "text" => ReadText(buffer, format),
        "xml" => ReadXml(buffer),
        "refseq" => ReadEmblcon(buffer),
        "variation" => format == "bcf" ? ReadBcf(buffer) : ReadVcf(buffer, format),
        "assembly" => format switch { "sam" => ReadSam(buffer), "maf" => ReadMaf(buffer), _ => ReadBam(buffer) },
        _ => false,
    };

    // xxxQueryMatch: the access method has not selected the entry, so the fields of the query are tested
    private bool Matches()
    {
        var query = Textin.Query;
        if (query.QryDone)
            return true;
        bool tested = false;
        foreach (var field in query.Fields)
        {
            string pattern = field.Wildquery;
            if (field.Field == "id")
            {
                if (Kind == "assembly" ? _contigs.Any(c => Wild(c, pattern)) : Wild(Entry.Id, pattern))
                    return true;
                tested = true;
            }

            if (Kind == "obo" && field.Field == "nam")
            {
                if (EmbossWild.MatchCase(Entry.Name, pattern))
                    return true;
                tested = true;
            }

            if (Kind != "assembly" && field.Field == "acc" && EmbossWild.MatchCase(Entry.Id, pattern))
                return true;
            if (Kind == "obo" && field.Field == "des")
            {
                if (Entry.Definition.Length == 0)
                    return false;
                if (EmbossWild.MatchWordCase(Entry.Definition, pattern))
                    return true;
                tested = true;
            }
        }

        return !tested;
    }

    private bool Wild(string text, string pattern) => Textin.Query.CaseId ? EmbossWild.Match(text, pattern) : EmbossWild.MatchCase(text, pattern);
}
