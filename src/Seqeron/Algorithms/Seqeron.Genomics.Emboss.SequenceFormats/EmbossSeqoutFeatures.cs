// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The feature output of a sequence output (<c>seqout</c> / <c>seqoutall</c> with <c>features:Y</c>: the part of <c>ajSeqoutOpen</c>, <c>ajSeqoutWriteSeq</c>, <c>seqWriteListAppend</c> and <c>ajFeattabOutDel</c>
/// that deals with <c>outseq-&gt;Ftquery</c>; the associated qualifiers <c>-oufo -offormat -ofname -ofdirectory</c>; B09 WP112d, F452).
/// The features of a sequence go into the sequence file when its format has features and no <c>-oufo</c> is given (<c>seqoutUfoLocal</c>); otherwise into a feature file of their own, opened when the first
/// sequence is written, in the feature format <c>-offormat</c> (default gff), named by <c>-ofname</c> or <c>-oufo</c> or, by default, from the name of the sequence file and the format as typed.
/// </summary>
internal sealed class EmbossSeqoutFeatures
{
    private readonly EmbossFeatureReadContext _context;
    private readonly string _program;
    private readonly string _ufo;
    private readonly string _directory;
    private readonly string _basename;
    private readonly IReadOnlyCollection<string>? _existing;
    private readonly DateTime _runDate;
    private readonly EmbossFeatureWriteState _state = new();
    private readonly StringBuilder _text = new();
    private readonly string _formatstr;
    private readonly string _filename;
    private readonly int _format;
    private bool _handle;
    private int _count;

    /// <summary>The path of the feature file: <c>-ofdirectory</c> and the name.</summary>
    public string Path => Normalize(_directory.Length == 0 || _filename.Contains('/', StringComparison.Ordinal) ? _filename : _directory + _filename);

    // the file the run wrote, as a listing of the work directory names it: no empty segments, no "." segments
    private static string Normalize(string path)
    {
        var parts = path.Split('/').Where((p, i) => p.Length > 0 && p != ".").ToList();
        return (path.StartsWith('/') ? "/" : "") + string.Join('/', parts);
    }

    /// <summary>The feature file was opened (it exists, empty or not).</summary>
    public bool Opened => _handle;

    /// <summary>The text of the feature file.</summary>
    public string Text => _text.ToString();

    /// <summary><c>ajSeqoutOpen</c> of an output with features: <c>ajFeattabOutSetBasename</c> and <c>ajFeattabOutSet</c> (<c>featoutUfoProcess</c>: the format and the name of the file).</summary>
    /// <param name="program">The program.</param>
    /// <param name="context">The messages of the run.</param>
    /// <param name="o">The qualifiers of the output.</param>
    /// <param name="filename">The file name of the sequence output (after the <c>format::</c> prefix).</param>
    public EmbossSeqoutFeatures(string program, EmbossFeatureReadContext context, EmbossOutseqOptions o, string filename)
    {
        _program = program;
        _context = context;
        _ufo = o.Ufo ?? "";
        _directory = EmbossOutPath.FixDirectory(o.FeatDirectory);
        _existing = o.ExistingDirectories;
        _runDate = o.RunDate ?? DateTime.Now;
        _basename = EmbossSeqin.FilenameTrimAll(filename);
        _formatstr = o.FeatFormat is { Length: > 0 } f ? f : "gff";           // ajFeatOutFormatDefault
        _filename = o.FeatName ?? "";

        // featoutUfoProcess
        string test = _ufo;
        bool fmtstat = false;
        if (_ufo.Length > 0)
        {
            var m = Regex.Match(_ufo, "^([A-Za-z0-9]*):+(.*)$", RegexOptions.CultureInvariant);
            if (m.Success)
            {
                fmtstat = true;
                _formatstr = m.Groups[1].Value.Length > 0 ? m.Groups[1].Value : "unknown";
                test = m.Groups[2].Value;
            }
        }

        if (!fmtstat && _formatstr.Length == 0)
            _formatstr = "gff";
        _format = EmbossReportWriter.FeatureFormatIndex(_formatstr);
        if (_format < 0)
        {
            _context.Error($"unknown output feature format '{_formatstr}' will write as gff3 instead\n");
            _format = 1;
        }

        var file = Regex.Match(test, "^([^:]+)$", RegexOptions.CultureInvariant);
        if (file.Success)
            _filename = file.Groups[1].Value;
        else if (_filename.Length == 0)
            _filename = (_basename.Length > 0 ? _basename : "unknown") + "." + _formatstr;
    }

    /// <summary><c>seqoutUfoLocal</c> together with the writer of the format: the features go into the sequence file (the format has features and no <c>-oufo</c> is given).</summary>
    public bool IsLocal(EmbossSeqOutFormat format) => _ufo.Length == 0 && format.Features;

    /// <summary>
    /// The feature text a format with features writes into the sequence file (<c>seqoutUfoLocal</c>): the feature table of the sequence in the feature format of the sequence format.
    /// </summary>
    /// <exception cref="InvalidOperationException">The writer takes a feature format the feature library does not have (genpept), or a feature table that does not exist (gff2, gff3 for a sequence without features): the reference program dies by a segmentation fault.</exception>
    public static string LocalText(EmbossSeqOutFormat outFormat, EmbossSeq seq, DateTime runDate, string program, EmbossFeatureReadContext context)
    {
        if (outFormat.Writer == "Genpept" || (outFormat.Writer is "Gff2" or "Gff3" && seq.Fttable is null))
            throw new InvalidOperationException("The writer takes a feature format the feature library does not have (genpept), or a feature table that does not exist (gff2, gff3 for a sequence without features): the reference program dies by a segmentation fault.");
        string fmt = EmbossSeqWrite.LocalFeatureFormat(outFormat, seq.Type == "P");
        if (seq.Fttable is not { } ftable)
            return "";
        if (outFormat.Writer is "Gff2" or "Gff3")
            ftable.SetType(seq.Type.StartsWith('P') ? "P" : "N");                    // seqWriteGff2 / seqWriteGff3: ajFeattableSetProt / ajFeattableSetNuc of the table by the type of the sequence (a table with a type keeps it)
        // the feature table of a PIR entry has no type (ajFeattableIsNuc is true for it) and the writer of refseqp refuses such a table without a message (measured)
        string? ftext = outFormat.Writer == "Refseqp" && seq.Formatstr is "nbrf" or "pir" ? null : EmbossReportWriter.WriteFeatureTable(ftable, fmt, runDate, program, context, new EmbossFeatureWriteState(), 0);
        if (ftext is null)
            context.Warn($"{EmbossSeqWrite.LocalFeatureWriterName(outFormat, seq.Type == "P")} features output failed UFO: ''");
        return ftext ?? "";
    }

    /// <summary>
    /// The feature table of a sequence that was written (<c>ajSeqoutWriteSeq</c>: open the feature file when the first sequence is written, <c>ajFeattableWriteUfo</c>) or saved for a set format (<c>seqWriteListAppend</c>; <paramref name="saved"/>).
    /// </summary>
    /// <param name="table">The feature table of the sequence (null: the sequence has none).</param>
    /// <param name="name">The name the sequence is written with.</param>
    /// <param name="saved">The sequence is saved for a set format.</param>
    /// <param name="set">The sequence is a member of a set written by <c>ajSeqoutWriteSet</c> (the warnings name that function).</param>
    /// <returns>False when the library gives up (<c>ajSeqoutWriteSeq</c> returns before <c>seqDeclone</c>): the output object keeps the fields of the sequence.</returns>
    public bool Write(EmbossSeqFeatureTable? table, string name, bool saved, bool set = false)
    {
        table?.SetDefname(name);
        if (!_handle)
        {
            // ajFeattabOutOpen: the name is known; an unknown format is reported again
            if (EmbossReportWriter.FeatureFormatIndex(_formatstr) < 0)
                _context.Error("unknown output feature format '" + _formatstr + "' will write as gff instead\n");
            string opened = EmbossOutPath.Combine(_directory, _filename);
            bool isDirectory = EmbossOutPath.IsDirectory(_existing, opened);
            if (isDirectory || !EmbossOutPath.DirectoryExists(_existing, opened))
            {
                _context.Warn($"Failed to open output file '{_filename}' in directory '{_directory}' {(isDirectory ? "error:21 'Is a directory'" : "error:2 'No such file or directory'")}");
                if (saved)
                    _context.Warn($"seqWriteListAppend features output failed to open UFO '{_ufo}'");
                else if (set)
                    _context.Warn($"ajSeqoutWriteSet features output failed to open UFO '{_ufo}'");
                else
                    _context.Warn($"ajSeqoutWriteSeq features output file open failed '{_directory}{_filename}'");
                return false;
            }

            _handle = true;
        }

        if (table is null)
            return true;                                               // ajFeattableWrite: no features to output
        string? text = EmbossReportWriter.WriteFeatureTable(table, EmbossReportWriter.FeatureFormatIndex(_formatstr) >= 0 ? _formatstr : EmbossReportWriter.FeatureFormatName(_format), _runDate, _program, _context, _state, _count);
        if (text is null)
        {
            if (saved)
                _context.Warn($"seqWriteListAppend features output failed UFO: '{_ufo}'");
            else if (set)
                _context.Warn($"ajSeqoutWriteSet features output failed UFO: '{_ufo}'");
            else
                _context.Warn($"ajSeqWriteSeq features output failed UFO: '{_ufo}'");
            return false;
        }

        _count++;
        _text.Append(text);
        return true;
    }

    /// <summary><c>ajFeattabOutDel</c> (the end of the program): an open feature file that holds no table is reported.</summary>
    public void Close()
    {
        if (_handle && _count == 0)
            _context.Warn($"No features written to output file '{_filename.Replace("//", "/", StringComparison.Ordinal)}'");          // %F: the name the file was opened with (not its directory)
    }
}
