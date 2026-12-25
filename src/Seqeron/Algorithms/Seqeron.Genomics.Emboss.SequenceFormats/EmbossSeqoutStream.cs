// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>The sequence output qualifiers of an ACD <c>seqout</c> / <c>seqoutall</c> (B09 WP61, F280).</summary>
/// <param name="OutSeq">The value of the parameter (<c>-outseq</c>): a file name, optionally with a <c>format::</c> prefix; <c>stdout</c> writes to the output of the program.</param>
/// <param name="Format"><c>-osformat</c> (default <c>fasta</c>).</param>
/// <param name="Single"><c>-ossingle</c>: every sequence is written to a file of its own.</param>
/// <param name="Directory"><c>-osdirectory</c>.</param>
/// <param name="Extension"><c>-osextension</c> (the extension of the files of <c>-ossingle</c>).</param>
/// <param name="DbName"><c>-osdbname</c>.</param>
/// <param name="Name"><c>-osname</c> (no effect on the names of the sequences, measured on 6.6.0).</param>
/// <param name="ExistingDirectories">The directories that exist where the program runs (null: all).</param>
public sealed record EmbossOutseqOptions(string OutSeq = "stdout", string? Format = null, bool Single = false, string? Directory = null, string? Extension = null, string? DbName = null, string? Name = null, IReadOnlyCollection<string>? ExistingDirectories = null)
{
    /// <summary>The date of the run (the headers of some writers); null = now.</summary>
    public DateTime? RunDate { get; init; }

    /// <summary>The files of the place the program runs in (the directories and files that make <c>fopen</c> of the output file fail with ENOENT, ENOTDIR or EISDIR); null: only <see cref="ExistingDirectories"/> is used.</summary>
    public IReadOnlyDictionary<string, string>? Files { get; init; }

    /// <summary>The date of the clock (<c>ajTimeRefToday</c>, the headers of the set formats); null = <see cref="RunDate"/>.</summary>
    public DateTime? RefToday { get; init; }

    /// <summary>The command line of the run (the SAM writer prints it).</summary>
    public string CommandLine { get; init; } = "";

    /// <summary>The output has features (<c>features:$(feature)</c> of the ACD output: the <c>-feature</c> of the program): they are written into the sequence file or to a feature file (B09 WP112d, F452).</summary>
    public bool Features { get; init; }

    /// <summary><c>-oufo</c>: the UFO of the feature output (<c>format::file</c>); a value makes the features go to a feature file also for the formats that have features.</summary>
    public string? Ufo { get; init; }

    /// <summary><c>-offormat</c>: the format of the feature file (default gff).</summary>
    public string? FeatFormat { get; init; }

    /// <summary><c>-ofname</c>: the name of the feature file.</summary>
    public string? FeatName { get; init; }

    /// <summary><c>-ofdirectory</c>: the directory of the feature file.</summary>
    public string? FeatDirectory { get; init; }
}

/// <summary>
/// The sequence output of a program (<c>AjPSeqout</c> of an ACD <c>seqoutall</c>: <c>ajSeqoutWriteSeq</c> + <c>ajSeqoutClose</c> of <c>ajseqwrite.c</c>; B09 WP61, F280): the format found by name, the type check of the
/// ACD type of the output (<c>ajSeqTypeCheckS</c>), the default names of unnamed sequences, the formats that write a set when the output is closed, the files of <c>-ossingle</c>, the footer of the DAS formats, the
/// BGZF blocks of BAM, the warning "No sequences written to output file". The code is that of <c>EmbossSeqretPrograms</c> for the part that does not need a feature file.
/// </summary>
public sealed class EmbossSeqoutStream
{
    private readonly string _program;
    private readonly EmbossFeatureReadContext _context;
    private readonly EmbossOutseqOptions _o;
    private readonly string _outType;
    private readonly StringBuilder _seqOut = new();
    private readonly Dictionary<string, string> _singles = [];
    private readonly EmbossSeqWriteRun _run;
    private readonly EmbossSeqOutFormat? _format;
    private readonly string _formatName, _outName, _mainPath, _outDir;

    /// <summary>The file the stream wrote or will write (a non-single output exists once the stream is open).</summary>
    public string MainPath => _mainPath;
    private string? _lastSingle;
    private int _count, _written;
    private readonly EmbossSeqoutFeatures? _features;

    /// <summary>The output file could not be opened (the program dies).</summary>
    public bool OpenFailed { get; }

    // "format::file" (or "format:file") as the value of a sequence output
    internal static readonly System.Text.RegularExpressions.Regex UsaPrefix = new("^([A-Za-z0-9-]*)::?(.*)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant | System.Text.RegularExpressions.RegexOptions.Singleline);

    private static string PrefixFormat(System.Text.RegularExpressions.Match prefix) => prefix.Groups[1].Value.Length == 0 ? "unknown" : prefix.Groups[1].Value;

    /// <summary><c>ajSeqoutUsaProcess</c>: a "format::" prefix that names no output format is a value the library cannot write to, so no file is opened for it.</summary>
    internal static bool NamesNoFormat(string outseq) => UsaPrefix.Match(outseq) is { Success: true } prefix && EmbossSeqWrite.Find(PrefixFormat(prefix)) is null;

    /// <summary>The format of the output is the BAM writer.</summary>
    public bool IsBam => _format is { Writer: "Bam" };

    /// <param name="program">The program name.</param>
    /// <param name="context">The messages of the run.</param>
    /// <param name="options">The qualifiers.</param>
    /// <param name="outType">The ACD <c>type</c> of the output (<c>stopprotein</c> ...); null = the type of the first sequence input.</param>
    /// <param name="defaultFormat">The format of the output when no qualifier gives one (<c>fasta</c>).</param>
    public EmbossSeqoutStream(string program, EmbossFeatureReadContext context, EmbossOutseqOptions options, string? outType, string defaultFormat = "fasta")
    {
        _program = program;
        _context = context;
        _o = options;
        _outType = outType ?? context.InputType ?? "";                // acdInTypeSeq: an output with no type of its own takes the type of the first input
        _formatName = options.Format ?? defaultFormat;
        _outName = options.OutSeq;
        if (_outName.Length == 0)
        {
            // acdSetSeqout: an empty value is no USA
            context.Error("Output USA is required");
            OpenFailed = true;
            _run = new EmbossSeqWriteRun();
            _outDir = _mainPath = "";
            return;
        }

        // ajSeqoutUsaProcess: "format::file" names the output format (an empty format is "unknown")
        var um = UsaPrefix.Match(_outName);
        if (um.Success)
        {
            _formatName = PrefixFormat(um);
            _outName = um.Groups[2].Value;
        }

        _format = EmbossSeqWrite.Find(_formatName);
        if (um.Success && _format is null)
        {
            // ajSeqoutUsaProcess: a "format::" prefix that names no output format is a USA the library cannot write to (an unknown -osformat is only reported when the first sequence is written)
            context.Error($"Unable to write sequence to '{EmbossOutPath.FixDirectory(options.Directory)}{options.OutSeq}'");
            OpenFailed = true;
            _run = new EmbossSeqWriteRun();
            _outDir = _mainPath = "";
            return;
        }

        _run = new EmbossSeqWriteRun { NameMulti = context.NameMulti, RunDate = options.RunDate ?? DateTime.Now, RefToday = options.RefToday, Program = program, CommandLine = options.CommandLine, Setoutdb = options.DbName ?? "", FileName = _outName, StdoutPipe = !options.Single && _outName == "stdout" };
        // ajSeqoutOpen (at the start of the run, by acdSetSeqout): -osdirectory is the directory of the output file, too (not only of the files of -ossingle)
        _outDir = EmbossOutPath.FixDirectory(options.Directory);
        _mainPath = options.Single ? _outName : EmbossOutPath.Combine(_outDir, _outName);
        int openError = 0;
        if (!options.Single && _outName is not ("stdout" or "stderr"))
        {
            if (options.Files is not null)
            {
                openError = EmbossOutPath.OpenError(options.Files, _mainPath);
            }
            else if (EmbossOutPath.IsDirectory(options.ExistingDirectories, _mainPath))
            {
                openError = 21;
            }
            else if (!EmbossOutPath.DirectoryExists(options.ExistingDirectories, _mainPath))
            {
                openError = 2;
            }
        }

        if (openError != 0)
        {
            EmbossOutPath.OpenFailed(context, _outName, _outDir, options.OutSeq, openError);
            OpenFailed = true;
            return;
        }

        // the file is emptied now: an input of the same name reads what this stream writes (in whole blocks) from here on
        if (!options.Single)
        {
            EmbossAcdArgs.CurrentRun?.Disk.Open(_mainPath, () => EmbossRunDisk.Blocks(_seqOut));
            EmbossAcdArgs.CurrentRun?.Disk.Keep(_mainPath, _seqOut.ToString);
        }

        // ajSeqoutOpen: the feature output is set up when the sequence output is open
        if (options.Features)
        {
            _features = new EmbossSeqoutFeatures(program, context, options, _outName);
        }
    }

    private int _taken;

    // for each write: how many messages had been printed when its text came out (the output on the error stream is interleaved with the messages in the order of the run)
    private readonly List<(int Messages, int Offset)> _marks = [];

    /// <summary>The text the writers appended to the main output since the last call (a program that writes several outputs to one stream needs the order in which they were written).</summary>
    public string Take()
    {
        string text = _seqOut.ToString(_taken, _seqOut.Length - _taken);
        _taken = _seqOut.Length;
        return text;
    }

    /// <summary>The program dies: the message of <c>acdSetSeqout</c>.</summary>
    public EmbossSeqretOutput DiedOutput(string parameter = "outseq")
    {
        _context.Messages.Add($"Died: {_program} terminated: Bad value for '-{parameter}' with -auto defined");
        return new EmbossSeqretOutput("", "", 0, [.. _context.Messages]) { Died = true };
    }

    /// <summary><c>ajSeqoutWriteSeq</c>. A sequence that the format cannot write is reported and skipped.</summary>
    /// <exception cref="InvalidOperationException">The output is one on which the reference program dies by a fault.</exception>
    public void Write(EmbossSeq seq)
    {
        if (_format is null)
        {
            // ajSeqoutWriteSeq: the format is looked up when the first sequence is written (the message is printed once)
            if (_count++ == 0)
                _context.Error($"unknown output sequence format '{_formatName}'");
            return;
        }

        // ajSeqIsNuc / ajSeqIsProt: the type of the sequence, and for a sequence that has none the residues (the type of the object stays unset)
        bool isNuc = EmbossSeqType.IsNuc(seq.Type, seq.SeqText), isProt = EmbossSeqType.IsProt(seq.Type, seq.SeqText);
        if (!(isNuc && _format.Nucleotide) && !(isProt && _format.Protein))
        {
            string kind = isNuc ? "not supported for nucleotide sequences" : "not supported for protein sequences";
            if (!isNuc && !isProt)
                kind = "failed: unknown sequence type";
            _context.Error($"Sequence format '{_formatName}' {kind}");
            return;
        }

        int offset = _seqOut.Length;
        WriteMember(seq, _format);
        _marks.Add((_context.Messages.Count, offset));
    }

    /// <summary>
    /// <c>ajSeqoutWriteSet</c>: the members of a set are written one after the other (<c>seqsetClone</c>): an unknown format is reported at every call and the sequences are written as FASTA (format 0 of the table), the format is
    /// not asked whether it supports the kind of the sequence.
    /// </summary>
    public void WriteSet(IReadOnlyList<EmbossSeq> members)
    {
        var format = _format;
        if (format is null)
        {
            _context.Error($"unknown output sequence set format '{_formatName}'");
            format = EmbossSeqWrite.Find("fasta")!;
        }

        foreach (var seq in members)
        {
            int offset = _seqOut.Length;
            bool ok = WriteMember(seq, format, true);
            _marks.Add((_context.Messages.Count, offset));
            if (!ok)
                return;                                                // ajSeqoutWriteSet returns before seqDeclone and ajSeqoutFlush when the feature output fails
        }

        Flush(format);
    }

    // ajSeqoutFlush (the end of ajSeqoutWriteSet): a format that saves its sequences writes them now, then the clean-up of the format runs (the footer of a DAS file) without being reset: ajSeqoutClose runs it again
    private void Flush(EmbossSeqOutFormat format)
    {
        if (format is { Save: true } && _run.Saved.Count > 0 && !_o.Single)
        {
            _run.Count = _count;
            EmbossSeqWrite.WriteSaved(_seqOut, format, _run);
            _run.Saved.Clear();                                       // seqWriteListClear
        }

        AppendFooter(format);
    }

    // the clean-up of a DAS file: its footer is written to the file that is open (with -ossingle only the last file has it)
    private void AppendFooter(EmbossSeqOutFormat? format)
    {
        if (_written > 0 && format is not null && EmbossSeqWrite.Footer(format) is { Length: > 0 } footer)
        {
            if (_lastSingle is not null)
                _singles[_lastSingle] += footer;
            else if (!_o.Single)
                _seqOut.Append(footer);
        }
    }

    private bool WriteMember(EmbossSeq seq, EmbossSeqOutFormat format, bool set = false)
    {
        bool outSingle = _o.Single;
        if (format.Save)
        {
            // seqClone then seqWriteListAppend: the sequence (a copy cut to its range) is kept and the set is written when the output is closed
            _ = EmbossSeqRange.Cut(seq, out _, out _, out _);                                          // seqClone: the feature table is given the orientation and the range of the sequence
            var copy = EmbossSeqRange.CopyForList(seq);
            _ = seq.Fttable?.NewFtable();                                                              // seqWriteListAppend: listseq = ajSeqNewSeq(seq) copies the feature table (the tags are checked again, which can warn again)
            EmbossSeqRange.Trim(copy);
            if (outSingle && EmbossSeqWrite.WritesToNullFileDies(format, Math.Max(copy.Seq.Length, _run.Saved.Count == 0 ? 0 : _run.Saved.Max(x => x.Seq.Length))))
                throw new InvalidOperationException("A set format with -ossingle writes the saved list to a file that is not open (the reference program dies by a fault).");
            if (format.Writer is "Nexus" or "Msf" && copy.Seq.Length == 0)
                throw new InvalidOperationException("The nexus and msf writers die by a segmentation fault on a set that holds an empty sequence (measured on 6.6.0).");
            if (seq.Type.Length > 0)
                _run.OutType = seq.Type;
            EmbossSeqWrite.ListAppend(_run, new EmbossSeqSaved { Name = copy.Name, Desc = copy.Desc, Type = copy.Type, Seq = copy.SeqText, Weight = copy.Weight, Gene = seq.Genelist.Count > 0 ? seq.Genelist[0].Name : null }, seq.Entryname);
            if (_features?.Write(seq.Fttable, copy.Name, true) == true)                                 // seqWriteListAppend: the features of the sequence; when they are written seqDeclone clears the output object, the type of the set is then taken from its first sequence
                _run.OutType = "";
            _count++;
            _written++;
            return true;
        }

        if (!EmbossSeqWrite.IsPorted(format))
            throw new NotSupportedException($"The sequence output format '{format.Name}' is not written by this port.");
        bool local = _features is not null && _features.IsLocal(format);
        _run.UfoLocal = local;
        // ajSeqoutSetNameDefaultS: an unnamed sequence is called EMBOSS_001, EMBOSS_002 ... (EMBOSS with -ossingle: the file of every unnamed sequence has the same name)
        string name = seq.Name.Length > 0 ? seq.Name : _run.Carry?.Name ?? "";                     // the output object kept the name of the sequence before when its feature output failed
        if (name.Length == 0)
            name = _context.NameDefault.NextDefault("", !outSingle);
        string residues = EmbossSeqRange.Cut(seq, out int ibegin, out _, out _);                  // seqClone: the range of the sequence
        residues = EmbossSeqType.CheckS(residues, _outType);                                       // seqClone: ajSeqTypeCheckS of the output type
        var target = outSingle ? new StringBuilder() : _seqOut;
        var item = EmbossSeqWrite.Clone(seq, residues, ibegin, _run);
        item.Name = name;
        if (local)
            item.FeatureText = EmbossSeqoutFeatures.LocalText(format, seq, _o.RunDate ?? DateTime.Now, _program, _context);          // seqoutUfoLocal: the features go into the sequence file
        _run.Count = outSingle ? 0 : _count;
        _run.HeaderCount = _count;
        if (format.Writer == "Debug")
        {
            string ext = SingleExtension();
            string dirName = _o.Directory ?? "";
            if (dirName.Length > 0 && !dirName.EndsWith('/'))
                dirName += "/";
            _run.Debug = new EmbossSeqDebugInfo
            {
                Usa = _o.OutSeq, Ufo = _o.Ufo ?? "", InputFormat = seq.Formatstr, OutputFormat = _formatName, Filename = _outName, Directory = dirName, Entryname = seq.Entryname, Single = outSingle, Features = _o.Features,
                FileNameOpen = outSingle ? SequenceCase.ToLowerAscii(name + "." + ext) : _outName, Extension = ext, OutputType = _outType.Length > 0 ? _outType : "gapany",
            };
        }

        EmbossSeqWrite.Write(target, format, item, _run);
        if (outSingle)
        {
            string file = SequenceCase.ToLowerAscii(name + "." + SingleExtension());
            string path = EmbossOutPath.Combine(_outDir, file);
            int openError = 0;
            if (_o.Files is not null)
                openError = EmbossOutPath.OpenError(_o.Files, path);
            else if (!EmbossOutPath.DirectoryExists(_o.ExistingDirectories, path))
                openError = 2;
            if (openError != 0)
            {
                if (!EmbossOutPath.SingleOpenSurvives(format))
                    throw new InvalidOperationException("The directory of a file of -ossingle does not exist: the library warns and the reference program dies by a segmentation fault.");
                EmbossOutPath.SingleOpenFailed(_context, file, _outDir, openError);
            }
            else
            {
                _lastSingle = path;
                _singles[path] = target.ToString();
                EmbossAcdArgs.CurrentRun?.Disk.Keep(path, () => _singles[path]);
            }
        }

        _count++;
        _written++;
        // ajSeqoutWriteSeq: the features go to the feature file; when that fails the function returns before seqDeclone and the output object keeps the fields of the sequence for the next one
        if (_features is not null && !local && !_features.Write(seq.Fttable, name, false, set))
        {
            _run.Carry = item;
            return false;
        }

        return true;
    }

    // the extension of the files of -ossingle: -osextension, else the format as typed, else fasta (an empty value is not a value)
    private string SingleExtension()
    {
        if (_o.Extension is { Length: > 0 } extension)
            return extension;
        return _o.Format is { Length: > 0 } format ? format : "fasta";
    }

    /// <summary><c>ajSeqoutClose</c>: the sets, the BAM blocks and the footer are written, the warning for an empty output is printed.</summary>
    public EmbossSeqretOutput Close()
    {
        bool outSingle = _o.Single;
        _marks.Add((_context.Messages.Count, _seqOut.Length));
        if (_format is { Save: true } && _run.Saved.Count > 0 && !outSingle)
        {
            _run.Count = _count;                                       // ajSeqoutClose writes the saved list
            EmbossSeqWrite.WriteSaved(_seqOut, _format, _run);
        }

        // seqCleanBam: the BGZF blocks of a BAM file are written when the output is closed (with -ossingle into the only file the writer can use)
        if (_format is { Writer: "Bam" } && EmbossSeqWrite.FinishBam(_run) is { } bam)
        {
            if (_lastSingle is not null)
                _singles[_lastSingle] += bam;
            else
                _seqOut.Append(bam);
        }

        // seqCleanDasdna / seqCleanDasseq: the footer of a DAS file is written when the file that is open at the end of the run is closed (with -ossingle only the last file has it)
        AppendFooter(_format);

        if (_context.Fatal)
            return new EmbossSeqretOutput(_seqOut.ToString(), _features?.Text ?? "", _written, [.. _context.Messages]) { Died = true, SingleFiles = _singles, SequenceFileName = _mainPath, FeatureFileName = _features?.Path ?? "", FeatureOpened = _features?.Opened ?? false, StderrMarks = [.. _marks] };
        if (_count == 0 && !outSingle)                                 // with -ossingle there is no output file that stays empty: the files are opened for the sequences
            _context.Warn($"No sequences written to output file '{_outName.Replace("//", "/", StringComparison.Ordinal)}'");        // %F: the print name of the file ("//" once as "/")
        _features?.Close();                                            // ajFeattabOutDel
        // with -ossingle the main output file is never opened: no sequence written, no file
        return new EmbossSeqretOutput(_seqOut.ToString(), _features?.Text ?? "", _written, [.. _context.Messages]) { SingleFiles = _singles, SequenceFileName = outSingle && _singles.Count == 0 ? "" : _mainPath, FeatureFileName = _features?.Path ?? "", FeatureOpened = _features?.Opened ?? false, StderrMarks = [.. _marks] };
    }
}
