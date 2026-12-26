// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The adapter between the ACD command line of the stream runner and the alignment writer (<see cref="EmbossAlignmentWriter"/>): <c>acdSetAlign</c> of an ACD item <c>align</c> (<c>-outfile</c>, its associated qualifiers
/// <c>-aformat -aextension -adirectory -aname -awidth -aaccshow -adesshow -ausashow -aglobal</c> and the default format of the program), the opening of the file and the writer (B09 WP63, F282).
/// </summary>
public static class EmbossAlignArgs
{
    /// <summary>
    /// What the program knows when the output is opened (<c>minseqs</c> / <c>maxseqs</c> of the ACD item, <c>Nmin</c> / <c>Nmax</c> of <c>ajAlignValid</c>) and when it writes (the header, the type of the sequences): the programs that give none keep the plain behaviour.
    /// The limits of 1 and <see cref="int.MaxValue"/> are the defaults of the ACD item.
    /// </summary>
    public sealed record AlignAdmission
    {
        public int MinSequences { get; init; } = 1;

        public int MaxSequences { get; init; } = int.MaxValue;

        /// <summary>The header (<c>ajAlignSetHeader</c>); null = never set.</summary>
        public string? Header { get; init; }

        /// <summary>The sequences are those of a set (they have no USA of their own).</summary>
        public bool TemporaryUsa { get; init; }

        /// <summary>The program sets no score, matrix or gap penalties.</summary>
        public bool UnsetStrings { get; init; }

        /// <summary>The program names a matrix without giving the alignment one (<c>ajAlignSetMatrixName</c>: <c>prophet</c>); null = it does not.</summary>
        public string? MatrixName { get; init; }
    }

    // the minimum and maximum number of sequences of the format table of ajalign.c (0 = no limit)
    internal static (int Min, int Max) FormatLimits(EmbossAlignFormat f) => f switch
    {
        EmbossAlignFormat.Markx0 or EmbossAlignFormat.Markx1 or EmbossAlignFormat.Markx2 or EmbossAlignFormat.Markx3 or EmbossAlignFormat.Markx10
            or EmbossAlignFormat.Match or EmbossAlignFormat.Pair or EmbossAlignFormat.Sam or EmbossAlignFormat.Score or EmbossAlignFormat.SrsPair => (2, 2),
        _ => (0, 0),
    };

    /// <summary>The alignment output of an open ACD item.</summary>
    /// <param name="Writer">The writer of the file.</param>
    /// <param name="File">The file name (with the directory).</param>
    /// <param name="Format">The format.</param>
    /// <param name="Options">What the command line decided (the qualifiers <c>-awidth -aaccshow -adesshow -ausashow -aglobal</c>, the format as typed): a program that builds its own writer takes them from here.</param>
    public sealed record Opened(EmbossAlignmentWriter Writer, string File, EmbossAlignFormat Format, EmbossAlignOptions Options);

    /// <summary>
    /// <c>acdSetAlign</c>: the associated qualifiers are read (a bad value dies), the format must exist ("Unknown alignment format"), the file is opened (<c>-outfile</c> as given, else <c>BASE.EXT</c> of <c>-aname</c> / the name of the first sequence and
    /// <c>-aextension</c> / the program name; <c>-adirectory</c> in front of a name that has none).
    /// </summary>
    /// <returns>The output; null when the program dies (the messages are in <paramref name="context"/>).</returns>
    public static Opened? Open(EmbossAcdArgs a, EmbossFeatureReadContext context, string master, string program, string defaultFormat, string baseName, DateTime runDate, IReadOnlyDictionary<string, string> files,
        SubstitutionMatrix? matrix, double? gapOpen, double? gapExtend, AlignAdmission? admission = null, IEmbossScoring? scoring = null)
    {
        admission ??= new AlignAdmission { MinSequences = 2, MaxSequences = 2 };      // the other programs state minseqs 2 / maxseqs 2 in their ACD: the limits of the formats hold
        string formatText = a.RawAssoc(master, "aformat") ?? defaultFormat;
        string typedFormat = formatText;
        if (formatText.Length == 0)
            formatText = "simple";                                                     // ajAlignValid: no format given: alignDefformat
        int? width = a.IntAssoc(master, "awidth");
        bool? accshow = a.BoolAssoc(master, "aaccshow"), desshow = a.BoolAssoc(master, "adesshow"), usashow = a.BoolAssoc(master, "ausashow"), global = a.BoolAssoc(master, "aglobal");
        string dir = EmbossOutPath.FixDirectory(a.RawAssoc(master, "adirectory"));  // acdSetAlign reads aformat, aextension, aname, adirectory before anything is checked
        string? given = a.OutputValue(master);
        string file;
        if (given is null)
        {
            string name = a.RawAssoc(master, "aname") is { Length: > 0 } n ? EmbossOutPath.FmtWord(n) : baseName;
            string ext = a.RawAssoc(master, "aextension") is { Length: > 0 } e ? e : program;
            file = name + "." + ext;
        }
        else
        {
            file = given;
        }

        if (file.Length == 0)
        {
            context.Error("Alignment file is required");
            return null;
        }

        if (!EmbossAlignmentWriter.TryParseFormat(formatText, out var format))
        {
            context.Error($"Unknown alignment format '{formatText}'");
            context.Messages.Add($"Died: Alignment option -{master}: Validation failed");
            context.Fatal = true;
            return null;
        }

        var (formatMin, formatMax) = FormatLimits(format);
        if (formatMin > 0 && admission.MinSequences < formatMin)
        {
            context.Error($"Alignment format {EmbossAlignmentWriter.FormatName(format)} specifies at least {formatMin} sequences, alignment has only {admission.MinSequences}");
            context.Messages.Add($"Died: Alignment option -{master}: Validation failed");
            context.Fatal = true;
            return null;
        }

        if (formatMax > 0 && admission.MaxSequences > formatMax)
        {
            context.Error($"Alignment format {EmbossAlignmentWriter.FormatName(format)} specifies at most {formatMax} sequences, alignment has {admission.MaxSequences}");
            context.Messages.Add($"Died: Alignment option -{master}: Validation failed");
            context.Fatal = true;
            return null;
        }

        // ajAlignValid: a width given below 10 is reset to 10 (no width: 50)
        int effectiveWidth = 0;
        if (width is { } w)
        {
            if (w < 10)
            {
                context.Warn($"Alignment width (-awidth={w.ToString(System.Globalization.CultureInfo.InvariantCulture)}) too narrow, reset to 10");
                w = 10;
            }

            effectiveWidth = w;
        }

        if (dir.Length > 0 && !file.Contains('/', StringComparison.Ordinal))
            file = dir + file;
        int openError = EmbossOutPath.OpenError(files, file);
        if (openError != 0)
        {
            context.Warn($"Failed to open output file '{file}' error:{openError} '{EmbossOutPath.ErrorText(openError)}'");
            context.Error($"Unable to open alignment file '{file}'");
            return null;
        }

        var options = new EmbossAlignOptions
        {
            Program = program,
            NameMulti = context.NameMulti,
            NameDefault = context.NameDefault,
            CommandLine = a.CommandLineEntries,
            RunDate = runDate,
            ReportFile = file,
            Width = effectiveWidth,
            Global = global ?? false,
            ShowAccession = accshow ?? false,
            ShowDescription = desshow ?? false,
            ShowUsa = usashow ?? false,
            Matrix = matrix,
            Scoring = scoring,
            MatrixName = admission.MatrixName,
            MatrixNameOnly = admission.MatrixName is not null,
            GapPenalty = gapOpen,
            ExtendPenalty = gapExtend,
            Header = admission.Header ?? "",
            HeaderIsSet = admission.Header is not null,
            FormatString = typedFormat.Length > 0 ? typedFormat : "simple",
            UnsetStrings = admission.UnsetStrings,
            TemporaryUsa = admission.TemporaryUsa,
            MinSequences = admission.MinSequences,
            MaxSequences = admission.MaxSequences,
        };
        a.NoteOpened(file);
        return new Opened(new EmbossAlignmentWriter(format, options), file, format, options);
    }
}
