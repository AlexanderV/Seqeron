// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossMotifs.Tools;

public partial class EmbossMotifsTools
{
    [McpServerTool(Name = "showseq", Title = "Nucleic — EMBOSS showseq (a sequence with translations, features and restriction sites)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 showseq: the report out.txt shows every nucleotide sequence in blocks of width bases with the things of the display format one above the other (format 1 sequence only, 2 sequence with features, 3 pretty sequence, 4 one frame translation, 5 three frame translations, 6 six frame translations, 7 restriction enzyme map, 8 baroque, 0 the list things of the codes S sequence, B blank line, 1 2 3 -1 -2 -3 frame translations, T ticks, N tick numbers, C complement, F features, R and -R restriction sites, A annotation; ranges translate, revtranslate, uppercase, highlight (html colours), annotation); the features are filtered by source, type, sense, score, tag and value; the restriction sites are those of the enzymes (enzymes: all, a list or @file) of the enzyme file restrictionEnzymes (REBASE/embossre.enz as REBASEEXTRACT makes it) with the prototypes of restrictionEquivalents (embossre.equ) unless limit is false; methylation needs the methylation data file methylationData. Equals the installed program on 420 runs (every input format of seqret with features, ranges and range files, all formats and things, feature filters, restriction data files and options, the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F442.")]
    public static EmbossProgramToolResult Showseq(
        [Description("The text of the nucleotide sequence file (any input format of seqret; the features of the entry are shown by the things F), or a sequence as letters.")] string sequence,
        [Description("The display format (-format, default 2): 0 your own list things, 1 sequence only, 2 default sequence with features, 3 pretty sequence, 4 one frame translation, 5 three frame translations, 6 six frame translations, 7 restriction enzyme map, 8 baroque.")] string? format = null,
        [Description("The things to show with format 0 (-things, default B,N,T,S,A,F): S sequence, B blank line, 1 2 3 -1 -2 -3 frame translations, T ticks line, N number ticks line, C complement, F features, R and -R restriction sites, A annotation.")] string? things = null,
        [Description("Regions to translate (-translate, for example 4-57,78-94, or @file).")] string? translate = null,
        [Description("Regions to translate in the reverse direction (-revtranslate, for example 78-94,4-57).")] string? revtranslate = null,
        [Description("Regions to put in upper case (-uppercase).")] string? uppercase = null,
        [Description("Regions to colour with html (-highlight, for example 4-57 red 78-94 green).")] string? highlight = null,
        [Description("Regions to mark with a text (-annotation, for example 4-57 promoter region 78-94 first exon).")] string? annotation = null,
        [Description("The restriction enzymes (-enzymes): all (default), a comma separated list of names, or @file of names (the file is one of files).")] string? enzymes = null,
        [Description("The genetic code of the translations (-table; showseq reads it after it has made the translation table, so the code of the translations is always the standard code).")] string? table = null,
        [Description("The feature source to show (-sourcematch, default *; | separates the names).")] string? sourceMatch = null,
        [Description("The feature type to show (-typematch, default *).")] string? typeMatch = null,
        [Description("The sense of the features to show (-sensematch, -1 reverse, 0 any, 1 forward).")] int? senseMatch = null,
        [Description("The minimum score of the features to show (-minscore).")] float? minScore = null,
        [Description("The maximum score of the features to show (-maxscore).")] float? maxScore = null,
        [Description("The feature tag to show (-tagmatch, default *).")] string? tagMatch = null,
        [Description("The value of the feature tags to show (-valuematch, default *).")] string? valueMatch = null,
        [Description("Show only the matching tags (-stricttags).")] bool strictTags = false,
        [Description("Reformat the restriction sites in one line each (-flatreformat).")] bool flatReformat = false,
        [Description("The minimum number of cuts (-mincuts, default 1).")] int? minCuts = null,
        [Description("The maximum number of cuts (-maxcuts, default 2000000000).")] int? maxCuts = null,
        [Description("The minimum length of the recognition site (-sitelen, default 4).")] int? siteLength = null,
        [Description("Force the displayed enzymes to cut once (-single).")] bool single = false,
        [Description("Allow blunt cutters (-blunt, default true).")] bool blunt = true,
        [Description("Allow sticky cutters (-sticky, default true).")] bool sticky = true,
        [Description("Allow ambiguous matches (-ambiguity, default true).")] bool ambiguity = true,
        [Description("The sequence is a plasmid (-plasmid).")] bool plasmid = false,
        [Description("Use the methylation data (-methylation; the data file is methylationData).")] bool methylation = false,
        [Description("Only the enzymes with a commercial supplier (-commercial, default true).")] bool commercial = true,
        [Description("Use the prototypes of the equivalent enzymes (-limit, default true; needs restrictionEquivalents).")] bool limit = true,
        [Description("The minimum size of an ORF in the translations (-orfminsize).")] int? orfMinSize = null,
        [Description("Show the three letter amino acid codes (-threeletter).")] bool threeLetter = false,
        [Description("Number the sequence (-number).")] bool number = false,
        [Description("The number of nucleotides on a line (-width, default 60).")] int? width = null,
        [Description("The page length (-length, default 0: unlimited).")] int? length = null,
        [Description("The margin for the numbers (-margin, default 10).")] int? margin = null,
        [Description("Show the sequence name (-name, default true).")] bool name = true,
        [Description("Show the description (-description, default true).")] bool description = true,
        [Description("The number of the first base (-offset, default 1).")] int? offset = null,
        [Description("Write HTML (-html).")] bool html = false,
        [Description("The text of the enzyme file REBASE/embossre.enz (one enzyme per line: name, site, length of the site, number of cuts, 1 for blunt, four cut positions; a site in upper case has a commercial supplier).")] string? restrictionEnzymes = null,
        [Description("The text of the file REBASE/embossre.equ (the prototype of every equivalent enzyme: two names per line).")] string? restrictionEquivalents = null,
        [Description("The text of the methylation data file (-mfile; for example dam GmATC, one site per line).")] string? methylationData = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file of ranges or of enzyme names).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        args.AddRange(["-sequence", SequenceSpec(null, sequence, "sequence.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        static string Num(int v) => v.ToString(CultureInfo.InvariantCulture);
        void Text(string option, string? value)
        {
            if (!string.IsNullOrEmpty(value))
                args.AddRange([option, value]);
        }

        Text("-format", format);
        Text("-things", things);
        Text("-translate", translate);
        Text("-revtranslate", revtranslate);
        Text("-uppercase", uppercase);
        Text("-highlight", highlight);
        Text("-annotation", annotation);
        Text("-enzymes", enzymes);
        Text("-table", table);
        Text("-sourcematch", sourceMatch);
        Text("-typematch", typeMatch);
        if (senseMatch.HasValue)
            args.AddRange(["-sensematch", Num(senseMatch.Value)]);
        if (minScore.HasValue)
            args.AddRange(["-minscore", minScore.Value.ToString("R", CultureInfo.InvariantCulture)]);
        if (maxScore.HasValue)
            args.AddRange(["-maxscore", maxScore.Value.ToString("R", CultureInfo.InvariantCulture)]);
        Text("-tagmatch", tagMatch);
        Text("-valuematch", valueMatch);
        if (strictTags)
            args.Add("-stricttags");
        if (flatReformat)
            args.Add("-flatreformat");
        if (minCuts.HasValue)
            args.AddRange(["-mincuts", Num(minCuts.Value)]);
        if (maxCuts.HasValue)
            args.AddRange(["-maxcuts", Num(maxCuts.Value)]);
        if (siteLength.HasValue)
            args.AddRange(["-sitelen", Num(siteLength.Value)]);
        if (single)
            args.Add("-single");
        if (!blunt)
            args.Add("-noblunt");
        if (!sticky)
            args.Add("-nosticky");
        if (!ambiguity)
            args.Add("-noambiguity");
        if (plasmid)
            args.Add("-plasmid");
        if (methylation)
            args.Add("-methylation");
        if (!commercial)
            args.Add("-nocommercial");
        if (!limit)
            args.Add("-nolimit");
        if (orfMinSize.HasValue)
            args.AddRange(["-orfminsize", Num(orfMinSize.Value)]);
        if (threeLetter)
            args.Add("-threeletter");
        if (number)
            args.Add("-number");
        if (width.HasValue)
            args.AddRange(["-width", Num(width.Value)]);
        if (length.HasValue)
            args.AddRange(["-length", Num(length.Value)]);
        if (margin.HasValue)
            args.AddRange(["-margin", Num(margin.Value)]);
        if (!name)
            args.Add("-noname");
        if (!description)
            args.Add("-nodescription");
        if (offset.HasValue)
            args.AddRange(["-offset", Num(offset.Value)]);
        if (html)
            args.Add("-html");
        if (!string.IsNullOrEmpty(restrictionEnzymes))
            all["REBASE/embossre.enz"] = restrictionEnzymes;
        if (!string.IsNullOrEmpty(restrictionEquivalents))
            all["REBASE/embossre.equ"] = restrictionEquivalents;
        if (!string.IsNullOrEmpty(methylationData))
        {
            all["methylation.dat"] = methylationData;
            args.AddRange(["-mfile", "methylation.dat"]);
        }

        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("showseq", args, all, nameof(sequence), "out.txt");
    }
}
