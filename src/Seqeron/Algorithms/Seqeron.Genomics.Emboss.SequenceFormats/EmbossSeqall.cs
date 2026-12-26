// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3776, S107, S1854

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The <c>seqall</c> input of an EMBOSS program: the ACD item (<c>acdSetSeqall</c>: the USA, the associated qualifiers <c>-sformat -sdbname -sid -iquery -ioffset -squick -scircular -supper -slower -sbegin -send -sreverse -snucleotide -sprotein</c>),
/// <c>ajSeqAllRead</c> / <c>ajSeqRead</c> (the USA of <c>seqinUsaProcess</c>: <c>format::</c> prefix, <c>[begin:end:r]</c> range, <c>list::</c> / <c>@</c> list files of <c>seqinListProcess</c>, queries on files, the text of <c>asis::</c>), the readers of
/// <see cref="EmbossSeqin"/> for every sequence of the file, <c>ajSeqallNext</c> (<c>ajSeqSetRange</c> / <c>ajSeqSetRangeRev</c>) and the messages of the library. A5-8c3g, B09 F248; the USA forms, ranges and queries A5-8c3h, B09 F255.
/// </summary>
public sealed class EmbossSeqall
{
    private sealed class UsaNode
    {
        public string Usa = "", Formatstr = "";
        public int Begin, End;
        public bool Rev, Features;
        public long Fpos;
    }

    private readonly EmbossFeatureReadContext _context;
    private readonly EmbossSeqinOptions _opt = new();
    private readonly EmbossTextin _textin = new();
    private readonly EmbossQueryEnv _env;
    private readonly IReadOnlyDictionary<string, string> _files;
    private List<UsaNode>? _usalist;
    private EmbossSeqin? _input;
    private EmbossSeqin? _closed;

    // the access method of an index (textin->Single): one entry per hit, from the offset of the hit in its file
    private Queue<string>? _hitTexts;
    private bool _hitFault;

    // the access method of a server or of an OBDA index, which gives one entry for every read (textin->Single)
    private Func<EmbossQueryParse.ReadResult>? _again;
    private int _depth;
    private readonly Dictionary<string, int> _expansions = [];
    private int _count;

    // the seqall object
    private int _begin, _end;
    private bool _rev;
    private EmbossSeq? _first;

    // the sequence object of the stream is one object that every read refills (ajSeqClear does not reset Offset and Offend: they stay from the sequence before; B09 WP61, F280)
    private EmbossSeq? _last;
    private bool _exhausted;
    private bool _set;                                  // the stream reads a set (ajSeqsetRead, ajSeqsetallRead)
    private int _openBegin, _openEnd;                   // the range of the input when its first entry is opened (a list: that of the first entry of the list)

    /// <summary><c>seqin-&gt;Input-&gt;Qry</c>: the USA being read (an entry of a list file has its own).</summary>
    internal string CurrentUsa => _textin.Qry;

    /// <summary>The USA being read when the input was opened: <c>ajSeqsetGetUsa</c> of a set, <c>ajSeqallGetUsa</c> of a stream in front of its second sequence.</summary>
    public string FirstUsa { get; private set; } = "";

    /// <summary>The name of the configuration file in the messages of the library (the generator of the oracles replaces the path of the work directory by this name).</summary>
    internal const string ConfigName = "<WORK>/.embossrc";

    private EmbossSeqall(EmbossFeatureReadContext context, IReadOnlyDictionary<string, string> files, EmbossNames? names)
    {
        _context = context;
        _files = files;
        _env = new EmbossQueryEnv
        {
            Files = name => StandardInput(files, name),
            Names = names,
            IsServer = name => names?.IsServerName(name) ?? false,
            Directory = dir => ListDirectory(files, dir),
            Matching = pattern => Matching(files, pattern),
        };
    }

    // the standard input of the run (-filter, a USA of stdin; empty when the run has none); a name is otherwise a file of the run
    private static string? StandardInput(IReadOnlyDictionary<string, string> files, string name)
    {
        if (name == "stdin")
            return EmbossRunEnvironment.Current.Stdin ?? "";
        return RunFileText(files, name);
    }

    // the text of a file of the run by the path the library opens ("./name" is the file "name" of the run, as the index files of a database in the directory "." are named)
    internal static string? RunFileText(IReadOnlyDictionary<string, string> files, string name)
        => InputText(files, name) ?? InputText(files, EmbossOutPath.Listed(name), name);

    // the text of an ACD infile item: ajFileNewInNamePathS gives a name without a path the current directory ("./name"), which is the name the file messages print; a wildcard stands for the first of its files
    internal static string? InfileText(IReadOnlyDictionary<string, string> files, string name)
    {
        if (IsWildName(name))
            return NamedFileText(files, name);
        return InputText(files, name, name.Contains('/', StringComparison.Ordinal) ? name : "./" + name)
            ?? InputText(files, EmbossOutPath.Listed(name), name);
    }

    // the text of an input file of the run; null when there is none. A directory opens as a file (fopen), and the first read of it ends the run
    internal static string? InputText(IReadOnlyDictionary<string, string> files, string name, string? printed = null)
    {
        if (files.TryGetValue(name, out string? text))
            return text;
        return DirectoryRead(files, name, printed) is { } fatal ? throw fatal : null;
    }

    /// <summary>
    /// The end of the run when a file that the program reads is a directory of the run <paramref name="files"/>: <c>fopen</c> opens a directory, and the first read of it is fatal (<c>ajfileio.c</c>);
    /// <paramref name="printed"/> is the name of the message when it is not <paramref name="name"/>.
    /// </summary>
    /// <returns>The exception of the fatal error; null when the name is no directory.</returns>
    public static EmbossProgramFatalException? DirectoryRead(IReadOnlyDictionary<string, string> files, string name, string? printed = null)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentNullException.ThrowIfNull(name);
        return name.Length > 0 && EmbossOutPath.IsDirectory(EmbossReportArgs.ExistingDirectories(files), name)
            ? EmbossProgramFatalException.UnreadableDirectory(printed ?? name)
            : null;
    }

    // ajFileNewInNameS / ajFilewildnameExists take a name as a wildcard when its last part holds '*' or '?' (directory names are taken as written)
    internal static bool IsWildName(string name) => name.AsSpan(name.LastIndexOf('/') + 1).IndexOfAny('*', '?') >= 0;

    // ajFileNewListinPathWild: the files and subdirectories a wildcard name stands for, each named by the directory of the pattern as written ("./" when it has none) and the name of the entry; the outputs that are open
    // are files of their directory too. The library lists the directory, so the order is the one of the file system: this port takes the ordinal order. Empty when the name is no wildcard or nothing matches
    internal static IReadOnlyList<string> Matching(IReadOnlyDictionary<string, string> files, string pattern)
    {
        if (!IsWildName(pattern))
            return [];
        int slash = pattern.LastIndexOf('/');
        string written = pattern[..(slash + 1)], name = pattern[(slash + 1)..];
        string directory = EmbossOutPath.Listed(written);
        if (directory.Length > 0 && !directory.EndsWith('/'))
            directory += "/";
        IEnumerable<string> keys = EmbossAcdArgs.CurrentRun is { } run ? files.Keys.Union(run.Disk.OutputNames, StringComparer.Ordinal) : files.Keys;
        string prefix = written.Length == 0 ? "./" : written;
        return [.. Entries(keys, directory, entry => EmbossWild.Match(entry, name)).Select(path => prefix + path[directory.Length..])];
    }

    /// <summary>
    /// The file <c>ajFileNewInNameS</c> opens for <paramref name="name"/> in the run <paramref name="files"/>: the first file a wildcard stands for (its directory as written, or "./", and the entry), else the name of a file or of
    /// a directory ("./name" is the file "name"); null when nothing can be opened.
    /// </summary>
    public static string? OpenedName(IReadOnlyDictionary<string, string> files, string name)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentNullException.ThrowIfNull(name);
        if (IsWildName(name))
            return Matching(files, name) is [var first, ..] ? first : null;
        bool there = files.ContainsKey(name) || files.ContainsKey(EmbossOutPath.Listed(name)) || EmbossOutPath.IsDirectory(EmbossReportArgs.ExistingDirectories(files), name);
        return there ? name : null;
    }

    /// <summary>
    /// <c>ajFileNewInNameS</c> of a file of the run <paramref name="files"/> that is read line by line (<c>ajReadline</c>: a list file, a pattern file, an infile, a feature table): the first of the files a wildcard stands for
    /// (<c>ajReadline</c> goes to no further file), else the file of the name ("./name" is the file "name"); <c>stdin</c> is the standard input of the run.
    /// </summary>
    /// <returns>The text of the file; null when it cannot be opened.</returns>
    /// <exception cref="EmbossProgramFatalException">The name is a directory: it opens, and the first read of it ends the run.</exception>
    public static string? NamedFileText(IReadOnlyDictionary<string, string> files, string name)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentNullException.ThrowIfNull(name);
        if (name == "stdin")
            return EmbossRunEnvironment.Current.Stdin ?? "";
        if (IsWildName(name))
            return Matching(files, name) is [var first, ..] ? RunFileText(files, first) ?? "" : null;
        return RunFileText(files, name);
    }

    // the entries of a directory that match a wildcard name (files and subdirectories, as the keys of the run name them), in ordinal order; "directory" is empty or ends in '/'
    internal static IEnumerable<string> Entries(IEnumerable<string> paths, string directory, Func<string, bool> matches)
        => paths
            .Where(key => key.StartsWith(directory, StringComparison.Ordinal))
            .Select(key => key.IndexOf('/', directory.Length) is var end && end < 0 ? key : key[..end])
            .Where(entry => matches(entry[directory.Length..]))
            .Distinct(StringComparer.Ordinal)
            .Order(StringComparer.Ordinal);

    // the names of the files of a directory (the keys of the files that have the directory as their path); null when no file lies in it
    internal static IReadOnlyList<string>? ListDirectory(IReadOnlyDictionary<string, string> files, string dir)
    {
        string prefix = dir == "." ? "" : dir + "/";
        List<string>? names = null;
        foreach (string key in files.Keys)
        {
            if (!key.StartsWith(prefix, StringComparison.Ordinal))
                continue;
            string rest = key[prefix.Length..];
            names ??= [];
            if (!rest.Contains('/'))
                names.Add(rest);
        }

        return names;
    }

    /// <summary>
    /// Opens the input and reads its first sequence (<c>acdSetSeqall</c>). Null: the program dies ("Unable to read sequence", the messages of the library are in <paramref name="context"/>; the caller adds the <c>Died:</c> line).
    /// </summary>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program never stops or dies by a fault.</exception>
    /// <param name="single">The input is an ACD <c>sequence</c> (<c>acdSetSeq</c>: <c>ajSeqRead</c>, one sequence, reversed at once) and not a <c>seqall</c> (<c>acdSetSeqall</c>: <c>ajSeqAllRead</c>).</param>
    /// <param name="storeText">The readers store the text of every entry (the ACD attribute <c>entry: Y</c> of <c>entret</c>).</param>
    /// <param name="definitions">The texts of the configuration files (<c>.embossrc</c>) that define databases for the USAs <c>db:id</c>; null = none.</param>
    public static EmbossSeqall? Open(string program, string spec, IReadOnlyDictionary<string, string> files, EmbossSequenceQualifiers q, bool features, EmbossFeatureReadContext context, string sequenceType = "gapany", bool single = false, IReadOnlyList<string>? definitions = null, bool storeText = false)
        => Open(program, spec, files, q, features, context, sequenceType, single, definitions, storeText, set: false);

    // the input of an ACD seqset or seqsetall: its reader keeps the range of an entry of a list file for every member
    internal static EmbossSeqall? OpenSet(string program, string spec, IReadOnlyDictionary<string, string> files, EmbossSequenceQualifiers q, bool features, EmbossFeatureReadContext context, string sequenceType)
        => Open(program, spec, files, q, features, context, sequenceType, single: false, definitions: null, storeText: false, set: true);

    private static EmbossSeqall? Open(string program, string spec, IReadOnlyDictionary<string, string> files, EmbossSequenceQualifiers q, bool features, EmbossFeatureReadContext context, string sequenceType, bool single, IReadOnlyList<string>? definitions, bool storeText, bool set)
    {
        context.Program = program;
        int reported = context.Messages.Count;
        // a command-line run has read its configuration files and printed their messages; a typed call gives the definitions
        EmbossNames? names = definitions is null ? EmbossRunEnvironment.Current.Configuration : null;
        bool read = names is not null;
        names ??= EmbossNames.ParseWithStandard(name => files.TryGetValue(name, out string? t) ? t : null, ConfigName, [.. definitions ?? []]);
        if (!read && names is not null)
        {
            context.Messages.AddRange(names.Messages);
            if (names.ErrorCount > 0)
            {
                // ajNamInit: the errors of the definitions stop the program before anything is read
                context.Messages.Add("Died: Error(s) in configuration files");
                context.Fatal = true;
                return null;
            }
        }

        var all = new EmbossSeqall(context, files, names) { _set = set };
        var o = all._opt;
        // ajSeqinUsa, then the associated qualifiers
        all._textin.Qry = spec;
        o.Features = features;
        all._textin.Formatstr = q.Format ?? "";
        o.Db = q.DbName ?? "";
        o.Entryname = q.EntryId ?? "";
        all._textin.QryFields = q.QueryFields ?? "";
        all._textin.Fpos = q.Offset;
        o.Circular = q.Circular;
        o.Minimal = q.Quick;
        o.Upper = q.Upper;
        o.Lower = q.Lower;
        // acdSetSeq reads the sequence before it looks at -sbegin / -send (they are put on the sequence afterwards: the feature input object has no range, so the feature table has none and ajFeattableTrimOff takes
        // the offset alone); acdSetSeqall gives them to the input before the read (the feature table has the range of the input)
        o.Begin = single ? 0 : q.Begin;
        o.End = single ? 0 : q.End;
        o.UfoGiven = !string.IsNullOrEmpty(q.FeaturesUfo);
        o.Ufo = q.FeaturesUfo ?? "";
        o.FeatFormat = q.FeaturesFormat ?? "";
        o.FeatFile = q.FeaturesFile ?? "";
        o.SequenceType = sequenceType;
        o.IsNuc = q.Nucleotide;
        o.IsProt = q.Protein;
        o.Query = all._textin.Query;
        o.StoreText = storeText;
        o.ObjectFormat = context.ObjectFormat;
        if (single)
        {
            // acdSetSeq: a feature file that no feature attribute asks for is ignored (acdSetSeqall, acdSetSeqset: the UFO turns the features on)
            if (o.Ufo.Length + o.FeatFormat.Length + o.FeatFile.Length > 0 && !o.Features)
                context.Warn("Feature table ignored");
        }
        else if (o.UfoGiven)
        {
            o.Features = true;
        }

        EmbossSeq? first;
        try
        {
            first = single ? all.ReadNext() : all.ReadFirst();
        }
        catch (EmbossFatalException e)
        {
            context.Messages.Add(e.Message);
            context.Fatal = true;
            return null;
        }
        catch (EmbossProgramFatalException e) when (context.Messages.Count > reported && EmbossAcdArgs.CurrentRun?.Holds(context) != true)
        {
            // what the opening has reported goes in front of the fatal message (ajFatal ends the run wherever the input is opened: on the command line and at a prompt)
            throw new EmbossProgramFatalException(string.Join('\n', context.Messages.Skip(reported).Append(e.Message)));
        }
        finally
        {
            context.ObjectFormat = o.ObjectFormat;
        }

        if (first is null)
        {
            context.Error($"Unable to read sequence '{spec}'");
            return null;
        }

        all.FirstUsa = all.CurrentUsa;
        if (single)
        {
            // acdSetSeq: the range comes with the sequence (the begin and end of the USA), -sbegin / -send replace it; a nucleotide sequence that is to be reversed is reversed at once
            if (q.Begin != 0)
                first.Begin = q.Begin;
            if (q.End != 0)
                first.End = q.End;
            if (first.Type == "N" && q.Reverse)
            {
                o.Rev = true;
                first.Rev = true;
            }

            if (first.Rev)
                EmbossSeqRange.ReverseDo(first);
            all._first = first;
            return all;
        }

        // now the begin, end and reverse options (ajSeqsetRead takes the range of a set before it reads the first entry)
        int begin = set ? all._openBegin : o.Begin, end = set ? all._openEnd : o.End;
        if (begin != 0)
            all._begin = begin;
        if (o.Begin != 0)
            first.Begin = o.Begin;
        if (end != 0)
            all._end = end;
        if (o.End != 0)
            first.End = o.End;

        if (first.Type == "N" && q.Reverse)
        {
            o.Rev = true;
            first.Rev = true;
            all._rev = true;
        }

        all._first = first;
        return all;
    }

    /// <summary><c>ajSeqallGetseqBegin</c>: the start position of the stream in <paramref name="seq"/> (the sequence read last), 1 when none was set.</summary>
    public int GetSeqBegin(EmbossSeq seq)
    {
        int begin = _begin != 0 ? _begin : seq.Begin;                     // the range of the stream, else the one of the sequence (after -sreverse it holds the reversed range)
        if (begin == 0)
            return 1;
        int jbegin = begin > 0 ? begin - 1 : begin;
        return 1 + EmbossInputSequence.PositionStart(seq.Seq.Length, 0, jbegin);
    }

    /// <summary><c>ajSeqallGetseqEnd</c>: the end position of the stream in <paramref name="seq"/>, its length when none was set.</summary>
    public int GetSeqEnd(EmbossSeq seq)
    {
        int end = _end != 0 ? _end : seq.End;
        if (end == 0)
            return seq.Seq.Length;
        int jend = end > 0 ? end - 1 : end;
        return 1 + EmbossInputSequence.PositionStart(seq.Seq.Length, GetSeqBegin(seq) - 1, jend);
    }

    /// <summary>The first sequence (the one the ACD read when it opened the input) without taking it.</summary>
    public EmbossSeq Peek() => _first ?? throw new InvalidOperationException("The first sequence was taken.");

    /// <summary><c>ajSeqallNext</c>: the next sequence with its range set (and reversed when it is to be), or null (the library reads it, and prints its messages, when it is asked).</summary>
    public EmbossSeq? Next()
    {
        EmbossSeq? seq;
        if (_count == 0)
        {
            _count = 1;
            seq = _first;
            _first = null;
        }
        else
        {
            if (_exhausted)
            {
                // ajSeqallNext cleared the input when the last read failed (ajSeqallClear): the next call reads from an empty USA
                _context.Error("Failed to open filename ''");
                return null;
            }

            seq = ReadNext();
            if (seq is null)
            {
                _exhausted = true;
                CloseInput();                                        // ajSeqallClear
                return null;
            }

            _count++;
            if (_last is not null)
            {
                if (seq.Offset == 0)
                    seq.Offset = _last.Offset;
                if (seq.Offend == 0)
                    seq.Offend = _last.Offend;
            }
        }

        if (_rev)
            EmbossSeqRange.SetRangeRev(seq!, _begin, _end);
        else
            EmbossSeqRange.SetRange(seq!, _begin, _end);
        _last = seq;
        return seq;
    }

    /// <summary>
    /// The next member of a <c>seqset</c> (<c>ajSeqsetRead</c>: every sequence is a new object, <c>ajSeqSetRange</c> with the range of the set; the reversal of the set is done afterwards, by <c>ajSeqsetReverse</c>): the first
    /// sequence is the one the ACD read when it opened the input.
    /// </summary>
    public bool MultiDone => _input?.Multidone ?? false;

    public EmbossSeq? NextMember(bool applyRange = true)
    {
        EmbossSeq? seq;
        if (_count == 0)
        {
            _count = 1;
            seq = _first;
            _first = null;
        }
        else
        {
            seq = ReadNext();
            if (seq is null)
                return null;
            _count++;
        }

        _input?.MarkFormatSet();                                                // ajSeqsetRead: seqinFormatSet on the next sequence object
        if (applyRange)
        {
            // ajSeqsetRead (ajSeqsetallRead does neither): the position of a list entry holds for one member, then the range of the set fills what a member has not
            if (_usalist is not null)
                ClearPos();
            EmbossSeqRange.SetRange(seq!, _begin, _end);
        }
        return seq;
    }

    // ---------------------------------------------------------------------------------------------------------------- ajSeqAllRead / ajSeqRead

    private bool UsalistAny => _usalist is { Count: > 0 };

    private UsaNode Pop()
    {
        var node = _usalist![0];
        _usalist.RemoveAt(0);
        return node;
    }

    private void ClearPos()
    {
        _opt.Rev = false;
        _opt.Begin = 0;
        _opt.End = 0;
    }

    // ajTextinClearNewfile
    private void ClearNewfile() => _textin.Fpos = 0;

    /// <summary>The list of files of the input is left with its stream closed: the library dies when it closes it.</summary>
    internal bool StreamClosed => _input?.StreamClosed ?? false;

    // ajTextinClear closes the file of the input
    private void CloseInput()
    {
        if (StreamClosed)
            throw new EmbossFatalException(EmbossRunEnvironment.FileListFailure.Fatal());
    }

    // ajSeqinUsa: the input is cleared (a new USA) and the query set
    private void SeqinUsa(string usa)
    {
        CloseInput();
        _textin.Clear();
        _closed = _input ?? _closed;                        // the sequence object is not cleared away with the input
        _input = null;
        _hitTexts = null;
        _again = null;
        _opt.Entryname = "";
        _opt.Rev = false;
        _opt.Begin = 0;
        _opt.End = 0;
        _textin.Fpos = 0;
        _opt.Db = "";
        _textin.Qry = usa;
    }

    private void UsaRestore(UsaNode node)
    {
        _opt.Begin = node.Begin;
        _opt.End = node.End;
        _opt.Rev = node.Rev;
        _textin.Fpos = node.Fpos;
        _opt.Features = node.Features;
        _textin.Formatstr = node.Formatstr;
    }

    private UsaNode UsaSave() => new() { Begin = _opt.Begin, End = _opt.End, Rev = _opt.Rev, Fpos = _textin.Fpos, Features = _opt.Features, Formatstr = _textin.Formatstr };

    // ajSeqAllRead: the first sequence
    private EmbossSeq? ReadFirst()
    {
        bool listdata = false;
        EmbossSeq? t = null;
        if (_input is null)
        {
            // ajSeqsetRead opens the input itself: the set is not read when that fails, also when a list has more entries (ajSeqRead goes on to them)
            if (!UsaProcess() && (_set || !UsalistAny))
                return null;
            (_openBegin, _openEnd) = (_opt.Begin, _opt.End);
            if (_set && _input is null)
                return ReadNext();                                  // ajSeqsetRead reads with ajSeqRead: without a buffer that goes to the next entry of the list, or processes the USA again
            if (UsalistAny)
                listdata = true;
            ClearNewfile();
        }

        bool ret = SeqRead(out t);
        if (ret)
        {
            if (_opt.Db.Length > 0)
                t!.Db = _opt.Db;
            if (_opt.Entryname.Length > 0)
                t!.Entryname = _opt.Entryname;
        }

        ret = RetryList(ref t, ret, ref listdata, true);
        if (!ret)
        {
            if (listdata)
                _context.Error($"Failed to read sequence '{_textin.Qry}'");
            return null;
        }

        // ajSeqAllRead clears the position of a list entry after the first sequence; a set clears it when it takes the member (NextMember: ajSeqsetRead does, ajSeqsetallRead does not)
        if (_usalist is not null && !_set)
            ClearPos();
        return t;
    }

    // ajSeqRead: the next sequence
    private EmbossSeq? ReadNext()
    {
        bool ret = false, listdata = false;
        EmbossSeq? t = null;
        if (_input is not null)
        {
            ret = SeqRead(out t);
        }
        else if (UsalistAny)
        {
            listdata = true;
            var node = Pop();
            SeqinUsa(node.Usa);
            UsaRestore(node);
            if (!UsaProcess() && !UsalistAny)
                return null;
            ClearNewfile();
            ret = SeqRead(out t);
        }
        else
        {
            if (!UsaProcess() && !UsalistAny)
                return null;
            if (UsalistAny)
                listdata = true;
            ClearNewfile();
            ret = SeqRead(out t);
        }

        ret = RetryList(ref t, ret, ref listdata, false);
        if (!ret)
        {
            if (listdata)
                _context.Error($"Failed to read sequence '{_textin.Qry}'");
            return null;
        }

        return t;
    }

    // the loop of ajSeqAllRead / ajSeqRead: a read failed but the list has more USAs
    private bool RetryList(ref EmbossSeq? t, bool ret, ref bool listdata, bool first)
    {
        while (!ret && UsalistAny)
        {
            if (first || listdata)
                _context.Error($"Failed to read sequence '{_textin.Qry}'");
            listdata = true;
            var node = Pop();
            SeqinUsa(node.Usa);
            UsaRestore(node);
            if (!UsaProcess())
                continue;
            ClearNewfile();
            ret = SeqRead(out t);
        }

        return ret;
    }

    // seqRead: the next sequence of the file that is open
    private bool SeqRead(out EmbossSeq? t)
    {
        t = null;
        if (_input is null)
            return false;
        if (_hitTexts is not null)
        {
            // seqRead with textin->Single: the access method is called again for the next hit; a hit that cannot be read ends the read
            if (_hitTexts.Count == 0)
                return _hitFault ? throw new InvalidOperationException(EmbossQueryParse.ReadResult.HitFaultMessage) : false;
            Func<string, string?> lookup = name => NamedFileText(_files, name);
            var hitInput = new EmbossSeqin(_hitTexts.Dequeue(), _opt, _context, lookup);
            hitInput.Continue(_input);                              // the input and the sequence object are those of the hit before
            _input = hitInput;
            t = hitInput.Next();
            if (t is null)
                _hitTexts.Clear();
            return t is not null;
        }

        if (_again is not null && _input.HasRead)
        {
            // seqRead with textin->Single: every read after the first calls the access method again
            var previous = _input;
            var result = _again();
            if (!result.Ok)
                return false;
            OpenInput(result);
            _input.Continue(previous);
        }

        t = _input.Next();
        return t is not null;
    }

    // ---------------------------------------------------------------------------------------------------------------- seqinUsaProcess

    private static bool FormatKnown(string format) => EmbossSeqin.FindFormat(format) >= 0;

    // seqinUsaProcess
    private bool UsaProcess()
    {
        string qrystr = _textin.Qry;
        EmbossQueryParse.ParseFormat(ref qrystr, _textin, FormatKnown, _context);
        EmbossQueryParse.ParseRange(ref qrystr, ref _opt.Begin, ref _opt.End, ref _opt.Rev);
        if (EmbossQueryParse.ParseListfile(ref qrystr))
            return ListProcess(qrystr);
        (_textin.Query.SeqinBegin, _textin.Query.SeqinEnd) = (_opt.Begin, _opt.End);
        EmbossQueryParse.ReadResult r;
        try
        {
            r = EmbossQueryParse.ParseRead(ref qrystr, _textin, FormatKnown, _env, _context);
        }
        catch (EmbossProgramFatalException)
        {
            // the port reads a file where the query is parsed; the library opens it there (a directory opens) and sets the format (with its message for an unknown one) before the first read fails
            _opt.Format = _textin.Formatstr.Length > 0 ? _textin.Formatstr : null;
            _opt.PrefixFormat = null;
            _ = new EmbossSeqin("", _opt, _context, _ => null);
            throw;
        }

        if (r.NoBuffer)
            return true;                                            // the access of a database for all its entries: it succeeds also when the list of its files opens nothing

        if (!r.Ok)
        {
            // an access that fails after it has read a reply leaves the buffer: ajSeqRead reads it when the list has more entries
            if (r.Lines is not null && UsalistAny)
                OpenInput(r);
            return false;
        }

        OpenInput(r);
        return true;
    }

    // the input of what the query has opened: it reads into the sequence object of the input before it
    private void OpenInput(EmbossQueryParse.ReadResult r)
    {
        var previous = _input ?? _closed;
        Open(r);
        if (previous is not null && _input is not null)
            _input.SameSequence(previous);
    }

    private void Open(EmbossQueryParse.ReadResult r)
    {
        // seqinFormatSet: the format named for the input (an unknown one is reported by the reader, which then tries the formats in turn)
        _opt.Format = _textin.Formatstr.Length > 0 ? _textin.Formatstr : null;
        _opt.PrefixFormat = null;
        _opt.Filename = r.Filename;
        string text = r.Text!;
        var texts = r.Texts is { Count: > 1 } several ? several : null;
        if (r.DbName is not null)
            _opt.Db = r.DbName;                                     // textAccessDirect: the sequences of a database carry its name
        long fpos = _textin.Query.Fpos;
        _opt.FullText = null;
        _opt.AsisText = r.Asis;
        if (!r.Asis && fpos > 0 && r.Lines is null)             // lines that are loaded are what the access method gave (the server applies the offset to an address): there is no file to read again
        {
            _opt.FullText = text;
            text = fpos < text.Length ? text[(int)fpos..] : "";
            if (texts is not null)
                texts = [text, .. texts.Skip(1)];                  // ajTextinAccessOffset positions the first file only
        }
        Func<string, string?> lookup = name => NamedFileText(_files, name);
        _hitTexts = null;
        _again = r.Next;
        if (r.Lines is { } loaded)
        {
            _input = EmbossSeqin.OfReply(loaded, r.LastLine, _opt, _context, lookup, r.Nofile);
            _input.Inseq = r.Inseq;
            _input.Fetch = r.Fetch;
            _input.GcgMethod = _textin.Query.Method == "gcg";
            return;
        }

        if (r.HitTexts is { } hits)
        {
            _hitTexts = new Queue<string>(hits);
            _hitFault = r.HitFault;
            _input = new EmbossSeqin("", _opt, _context, lookup);                                // the marker that the USA is processed; every hit has its own input
            return;
        }

        if (r.Offset > 0)
        {
            // the entry of an OBDA index: the file is positioned at it; a reader of bytes reads the file from its start
            _opt.FullText = text;
            text = text[(int)Math.Min(r.Offset, text.Length)..];
        }

        _input = texts is not null ? new EmbossSeqin(texts, _opt, _context, lookup) : new EmbossSeqin(text, _opt, _context, lookup);
        _input.SetMissing(r.Missing);
        if (texts is null && !r.Asis && fpos <= 0 && r.Offset == 0)
            EmbossAcdArgs.CurrentRun?.Disk.Read(r.Names is [var only] ? only : r.Filename, _input.Lines, text);
    }

    // seqinListProcess
    private bool ListProcess(string listfile)
    {
        _depth++;
        if (_depth > 16)
            throw new EmbossFatalException("\n   EMBOSS An error in ajseqread.c at line 17817:\nUSA List too deep");
        _usalist ??= [];
        // a list that names itself (directly or through another list) is expanded again and again: the reference program never stops and writes without end
        _expansions[listfile] = _expansions.GetValueOrDefault(listfile) + 1;
        if (_expansions[listfile] > 2000)
            throw new InvalidOperationException("The reference program never stops on this input: a list file names itself.");
        var list = new List<UsaNode>();
        string? text = NamedFileText(_files, listfile);
        if (text is null)
        {
            _context.Error($"Failed to open list file '{listfile}'");
            _depth--;
            return false;
        }

        var lines = text.Split('\n').ToList();
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        int recnum = 0;
        foreach (string raw in lines)
        {
            string line = raw;
            if (line.EndsWith('\r'))
                line = line[..^1];
            ++recnum;
            int hash = line.IndexOf('#');
            if (hash >= 0)
                line = line[..hash];
            int p = 0;
            while (p < line.Length && IsSpace(line[p]))
                p++;
            if (p >= line.Length)
                continue;
            int e = p;
            while (e < line.Length && !IsSpace(line[e]))
                e++;
            string token = line[p..e];
            int j = e;
            while (j < line.Length && IsSpace(line[j]))
                j++;
            string rest = j < line.Length ? line[j..] : "";
            if (rest.Length > 0)
            {
                _context.Error($"Bad record {recnum} in list file '{listfile}'\n'{line}'");
            }
            else if (token.Length > 0)
            {
                var node = UsaSave();
                node.Usa = token;
                list.Add(node);
            }
        }

        // ajListPushlist: the new entries go to the START of the list
        _usalist.InsertRange(0, list);

        // now try the first item on the list (this can descend recursively if it is also a list)
        bool ret = false;
        if (_usalist.Count > 0)
        {
            var node = Pop();
            SeqinUsa(node.Usa);
            UsaRestore(node);
            ret = UsaProcess();
        }

        _depth--;
        return ret;
    }

    private static bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';
}
