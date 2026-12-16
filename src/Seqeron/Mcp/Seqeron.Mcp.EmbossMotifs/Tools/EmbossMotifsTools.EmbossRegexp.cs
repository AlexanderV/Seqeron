// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossMotifs.Tools;

public partial class EmbossMotifsTools
{
    [McpServerTool(Name = "preg", Title = "Protein — EMBOSS preg (regular expression search of protein sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 preg: the matches of a regular expression in protein sequences. The expression is a PCRE 7.9 expression (the library of the installed EMBOSS: classes, quantifiers, lazy and possessive items, anchors, alternation, groups, look-around, options; the pattern is put in upper case before it is compiled); it is searched with the DFA matcher (pcre_dfa_exec: all matches of the first start position that has one, the longest first; back references, \\K, \\C and conditions on groups are refused by that matcher and give no match; more than 14 matches at one start are not reported), then again behind the first character of the match. An expression PCRE refuses is reported with its message and offset and left out of the search. pattern is the expression, or patternFile the text of a file of expressions (one per line, or FASTA style with names; patternFormat simple | fasta, patternName the default name). The matches are the features of the report out.txt (default format seqtable; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on the rows of its oracle (standard output, error stream, exit status and written files byte for byte). B09 WP113, F489.")]
    public static EmbossProgramToolResult Preg(
        [Description("The text of the protein sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The regular expression (PCRE), searched in upper case; not used when patternFile is given.")] string? pattern = null,
        [Description("The text of a file of regular expressions: one per line (-pformat simple), or FASTA style, '>name' lines followed by the expression (-pformat fasta); default: the first line decides.")] string? patternFile = null,
        [Description("The format of the file of expressions (-pformat): simple or fasta.")] string? patternFormat = null,
        [Description("The default name of the expressions (-pname, default 'regex').")] string? patternName = null,
        [Description("The report format (-rformat, default seqtable): simple, embl, genbank, gff, gff3, pir, swiss, dasgff, debug, listfile, dbmotif, diffseq, draw, restrict, excel, feattable, motif, nametable, regions, seqtable, srs, summary, table, tagseq.")] string? reportFormat = null,
        [Description("Report qualifiers as typed on the command line: -raccshow -rdesshow -rusashow -norscoreshow -norstrandshow -rmaxall N -rmaxseq N (-rformat is the parameter reportFormat).")] string? reportQualifiers = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1, -slower1 -supper1 -sprotein1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA).")] IReadOnlyDictionary<string, string>? files = null) =>
        RunRegexp("preg", sequence, pattern, patternFile, patternFormat, patternName, reportFormat, reportQualifiers, sequenceFormat, qualifiers, files, cancellationToken);

    [McpServerTool(Name = "dreg", Title = "Nucleic — EMBOSS dreg (regular expression search of nucleotide sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 dreg: the matches of a regular expression in nucleotide sequences. The expression is a PCRE 7.9 expression (the library of the installed EMBOSS: classes, quantifiers, lazy and possessive items, anchors, alternation, groups, look-around, options; the pattern is put in upper case before it is compiled); it is searched with the DFA matcher (pcre_dfa_exec: all matches of the first start position that has one, the longest first; back references, \\K, \\C and conditions on groups are refused by that matcher and give no match; more than 14 matches at one start are not reported), then again behind the first character of the match. An expression PCRE refuses is reported with its message and offset and left out of the search. pattern is the expression, or patternFile the text of a file of expressions (one per line, or FASTA style with names; patternFormat simple | fasta, patternName the default name). The matches are the features of the report out.txt (default format seqtable; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on the rows of its oracle (standard output, error stream, exit status and written files byte for byte). B09 WP113, F489.")]
    public static EmbossProgramToolResult Dreg(
        [Description("The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The regular expression (PCRE), searched in upper case; not used when patternFile is given.")] string? pattern = null,
        [Description("The text of a file of regular expressions: one per line (-pformat simple), or FASTA style, '>name' lines followed by the expression (-pformat fasta); default: the first line decides.")] string? patternFile = null,
        [Description("The format of the file of expressions (-pformat): simple or fasta.")] string? patternFormat = null,
        [Description("The default name of the expressions (-pname, default 'regex').")] string? patternName = null,
        [Description("The report format (-rformat, default seqtable): simple, embl, genbank, gff, gff3, pir, swiss, dasgff, debug, listfile, dbmotif, diffseq, draw, restrict, excel, feattable, motif, nametable, regions, seqtable, srs, summary, table, tagseq.")] string? reportFormat = null,
        [Description("Report qualifiers as typed on the command line: -raccshow -rdesshow -rusashow -norscoreshow -norstrandshow -rmaxall N -rmaxseq N (-rformat is the parameter reportFormat).")] string? reportQualifiers = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1, -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA).")] IReadOnlyDictionary<string, string>? files = null) =>
        RunRegexp("dreg", sequence, pattern, patternFile, patternFormat, patternName, reportFormat, reportQualifiers, sequenceFormat, qualifiers, files, cancellationToken);

    private static EmbossProgramToolResult RunRegexp(string program, string sequence, string? pattern, string? patternFile, string? patternFormat, string? patternName, string? reportFormat, string? reportQualifiers,
        string? sequenceFormat, string? qualifiers, IReadOnlyDictionary<string, string>? files, CancellationToken cancellationToken)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        if (string.IsNullOrEmpty(pattern) && string.IsNullOrEmpty(patternFile))
            throw new ArgumentException("A regular expression (pattern) or a file of expressions (patternFile) is required", nameof(pattern));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        args.AddRange(["-sequence", SequenceSpec(null, sequence, "sequence.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (!string.IsNullOrEmpty(patternFile))
        {
            all["patterns.dat"] = patternFile;
            args.AddRange(["-pattern", "@patterns.dat"]);
        }
        else
        {
            args.AddRange(["-pattern", pattern!]);
        }

        if (!string.IsNullOrEmpty(patternFormat))
            args.AddRange(["-pformat", patternFormat]);
        if (!string.IsNullOrEmpty(patternName))
            args.AddRange(["-pname", patternName]);
        if (!string.IsNullOrEmpty(reportFormat))
            args.AddRange(["-rformat", reportFormat]);
        AddQualifierTokens(args, reportQualifiers);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram(program, args, all, nameof(sequence), "out.txt");
    }
}
