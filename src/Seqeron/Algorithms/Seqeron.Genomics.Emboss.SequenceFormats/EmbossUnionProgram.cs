// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>A run of <c>union</c> (A5-8c3h, B09 F253).</summary>
/// <param name="Sequence">The value of <c>-sequence</c> (the USA).</param>
/// <param name="Files">The input files by name.</param>
/// <param name="Qualifiers">The sequence input qualifiers (<c>-sformat1</c>, <c>-slower1</c> ...).</param>
/// <param name="FindOverlap"><c>-findoverlap</c>: the bases by which a sequence overlaps the end of the one before are joined once.</param>
/// <param name="OverlapFile"><c>-overlapfile</c> is given: the overlap of every sequence is written to it.</param>
/// <param name="OutSeq"><c>-outseq</c>: the output file name, optionally with a <c>format::</c> prefix.</param>
/// <param name="OutSeqFormat"><c>-osformat2</c>: the sequence output format (default <c>fasta</c>).</param>
/// <param name="RunDate">The date of the run; null = now.</param>
public sealed record EmbossUnionRequest(string Sequence, IReadOnlyDictionary<string, string> Files, EmbossSequenceQualifiers? Qualifiers = null, bool FindOverlap = false, bool OverlapFile = false,
    string OutSeq = "stdout", string? OutSeqFormat = null, DateTime? RunDate = null)
{
    /// <summary><c>-osdbname</c> (<c>outseq-&gt;Setoutdb</c>): the database name that the writers put in front of the names or into the identifiers.</summary>
    public string? OutDbName { get; init; }

    /// <summary>The arguments of the command line of the run, which the SAM writer prints on its <c>@PG</c> line (<c>ajUtilGetCmdline</c>); null: empty.</summary>
    public string? CommandLine { get; init; }

    /// <summary><c>-feature</c>: the features of the sequences are read and joined into the features of the output (written to the feature file).</summary>
    public bool Feature { get; init; }

    /// <summary><c>-source</c>: a feature of the type source (source union, tag origid = the name of the sequence) is made for every sequence joined.</summary>
    public bool Source { get; init; }

    /// <summary><c>-offormat2</c>: the format of the feature file (default gff3).</summary>
    public string? OutFeatFormat { get; init; }

    /// <summary><c>-ossingle2</c>: every sequence is written to a file of its own, <c>name.extension</c> in lower case (union writes one sequence: one file, returned in <see cref="EmbossUnionOutput.SingleFiles"/>).</summary>
    public bool OutSingle { get; init; }

    /// <summary><c>-osdirectory2</c>: the directory of the output file (also of the sequence file that is not <c>-ossingle</c>).</summary>
    public string? OutDirectory { get; init; }

    /// <summary><c>-osextension2</c>: the extension of the default file name and of the file of <c>-ossingle</c>; default: the output format as typed.</summary>
    public string? OutExtension { get; init; }

    /// <summary><c>-osname2</c>: the base of the default file name (<see cref="DefaultOutSeq"/>).</summary>
    public string? OutName { get; init; }

    /// <summary>No <c>-outseq</c> is given: the file is <c>BASE.EXT</c> (the base of <see cref="OutName"/> or the name of the first sequence, lower case; the extension of <see cref="OutExtension"/> or the output format); <see cref="OutSeq"/> is not used.</summary>
    public bool DefaultOutSeq { get; init; }

    /// <summary><c>-ofdirectory2</c>: the directory of the feature file.</summary>
    public string? OutFeatDirectory { get; init; }

    /// <summary>The directories (without trailing slash) that exist where the program runs; a file whose directory is not among them cannot be opened. Null: every directory exists.</summary>
    public IReadOnlyCollection<string>? ExistingDirectories { get; init; }

    /// <summary><c>-ofname2</c>: the name of the feature file; null = the base name of <c>-outseq</c> (<c>ajFilenameTrimAll</c>) and the feature format as typed (<c>gff</c> by default).</summary>
    public string? OutFeatName { get; init; }
}

/// <summary>The output of <c>union</c>: the sequence file, the overlap file (one number per sequence read) and the messages of the library.</summary>
/// <param name="SequenceText">The text of the sequence output file.</param>
/// <param name="OverlapText">The text of the overlap file (empty without <c>-overlapfile</c>).</param>
/// <param name="Messages">What the library printed on its error stream, in order.</param>
public sealed record EmbossUnionOutput(string SequenceText, string OverlapText, IReadOnlyList<string> Messages)
{
    /// <summary>The text of the feature file (empty without <c>-feature</c>).</summary>
    public string FeatureText { get; init; } = "";

    /// <summary>The path of the feature file (<c>-ofdirectory2</c> and its name; empty without <c>-feature</c>).</summary>
    public string FeatureFileName { get; init; } = "";

    /// <summary>The program died ("Died: ...").</summary>
    public bool Died { get; init; }

    /// <summary>The path of the sequence output file (without <c>-ossingle</c>).</summary>
    public string SequenceFileName { get; init; } = "";

    /// <summary>The file written for <c>-ossingle2</c>, by path (<c>directory/name.extension</c>).</summary>
    public IReadOnlyDictionary<string, string> SingleFiles { get; init; } = new Dictionary<string, string>();
}

/// <summary><c>union</c> of EMBOSS 6.6.0 (<c>emboss/union.c</c>): the sequences of a file joined into one sequence that carries the name, description and type of the first.</summary>
public static class EmbossUnionProgram
{
    /// <summary>Runs <c>union</c>.</summary>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program does not stop or dies by a fault.</exception>
    /// <exception cref="NotSupportedException">The output format is not written by this port.</exception>
    public static EmbossUnionOutput Union(EmbossUnionRequest r)
    {
        ArgumentNullException.ThrowIfNull(r);
        var context = new EmbossFeatureReadContext { Program = "union" };
        var seqall = EmbossSeqall.Open("union", r.Sequence, r.Files, r.Qualifiers ?? EmbossSequenceQualifiers.None, r.Feature, context);
        if (seqall is null)
        {
            if (!context.Fatal)
                context.Messages.Add("Died: union terminated: Bad value for '-sequence' with -auto defined");
            return new EmbossUnionOutput("", "", [.. context.Messages]) { Died = true };
        }

        // acdSetSeqout: the output file is opened when the item is set, before the sequences are read; the default name is BASE.EXTENSION (-osname or the name of the first sequence, -osextension or the output format)
        string outName = r.OutSeq;
        if (r.DefaultOutSeq)
        {
            string baseName = r.OutName is { Length: > 0 } on ? EmbossOutPath.FmtWord(on) : EmbossOutPath.DefaultBaseName(seqall.Peek().Name, r.Sequence);
            outName = baseName + "." + (r.OutExtension is { Length: > 0 } oe ? oe : r.OutSeqFormat ?? "fasta");
        }

        // the sequence output and, with -feature, its feature output are the ones of every program with an ACD seqout (EmbossSeqoutStream, EmbossSeqoutFeatures)
        var options = new EmbossOutseqOptions(outName, r.OutSeqFormat, r.OutSingle, r.OutDirectory, r.OutExtension is { Length: > 0 } ? r.OutExtension : null, r.OutDbName, r.OutName, r.ExistingDirectories)
        {
            RunDate = r.RunDate ?? DateTime.Now,
            CommandLine = r.CommandLine ?? "",
            Features = r.Feature,
            FeatFormat = r.OutFeatFormat,
            FeatName = r.OutFeatName,
            FeatDirectory = r.OutFeatDirectory,
        };
        var stream = new EmbossSeqoutStream("union", context, options, null);
        if (stream.OpenFailed)
            return new EmbossUnionOutput("", "", stream.DiedOutput().Messages) { Died = true };
        var (o, overlapText) = Join(seqall, context, stream, r.Feature, r.Source, r.FindOverlap, r.OverlapFile);
        return new EmbossUnionOutput(o.SequenceText, overlapText, o.Messages) { Died = context.Fatal, FeatureText = o.FeatureText, FeatureFileName = o.FeatureFileName, SequenceFileName = o.SequenceFileName, SingleFiles = o.SingleFiles };
    }

    /// <summary>
    /// The body of <c>union.c</c> after the ACD has set its items (shared by <see cref="Union"/> and the command-line runner <see cref="EmbossSequencePrograms.Union"/>): the sequences of <paramref name="seqall"/> are joined and the one result is written to <paramref name="stream"/>.
    /// </summary>
    /// <returns>The closed sequence output and the text of the overlap file (one number per sequence read when <paramref name="overlapFile"/> is set).</returns>
    internal static (EmbossSeqretOutput Closed, string Overlap) Join(EmbossSeqall seqall, EmbossFeatureReadContext context, EmbossSeqoutStream stream, bool feature, bool source, bool findOverlap, bool overlapFile, bool refuseUndefined = false)
    {
        var overlapOut = new StringBuilder();
        var unistr = new StringBuilder();
        EmbossSeq? uniseq = null;
        string prev = "";
        long overlap = 0;
        bool first = true;
        EmbossSeq? seq;
        EmbossSeqFeatureTable? newTable = null;
        long offset = 0;
        while (EmbossSeqretPrograms.TryNext(seqall, context, out seq))            // a fatal error of a further sequence ends a run of the command line here
        {
            if (first)
            {
                _ = seq.Fttable?.NewFtable();                          // uniseq = ajSeqNewSeq(seq): a copy of the sequence with a copy of its feature table (the tags are checked again, which can warn again)
                uniseq = seq.Copy();
            }

            if (first && feature)
            {
                // ajFeattableNewSeq: a table of the type of the sequence, as long as the sequence is
                newTable = new EmbossSeqFeatureTable(context) { SeqId = seq.Name, Type = seq.Type == "P" ? "P" : "N", Length = seq.Seq.Length };
            }

            if (seq.Fttable is { } ranged && (seq.Begin != 0 || seq.End != 0))
                ranged.SetRange(seq.Begin, seq.End);                   // the table has the range of the sequence when ajSeqTrim cuts it (measured on union -feature -sbegin1: the features are shifted by twice the offset)
            EmbossSeqRange.Trim(seq);                                  // union.c: ajSeqTrim(seq)
            string residues = seq.SeqText;
            if (findOverlap)
            {
                if (!first)
                    overlap = GetOverlap(prev, residues);
                if (overlapFile)
                    overlapOut.Append(overlap.ToString(CultureInfo.InvariantCulture)).Append('\n');
            }

            if (feature)
            {
                var old = seq.Fttable?.NewFtable();
                EmbossSeqFeature? sourceFeature = null;
                if (source)
                {
                    sourceFeature = newTable!.Type == "P"
                        ? newTable.NewProt("union", "source", unistr.Length - (int)overlap + 1, unistr.Length + residues.Length - (int)overlap, 0f, EmbossLocationBits.None, null)
                        : newTable.NewNuc("union", "source", unistr.Length - (int)overlap + 1, unistr.Length + residues.Length - (int)overlap, 0f, '+', 0, 0, 0, 0, null, null, EmbossLocationBits.None, null);
                    if (sourceFeature is not null)
                        newTable.TagAdd(sourceFeature, "origid", seq.Name);
                }

                if (old is not null)
                    CopyFeatures(old, newTable!, offset - overlap, sourceFeature);
                offset += residues.Length - overlap;
            }

            // ajStrAppendSubS(&unistr, seq, overlap, len - 1): the positions are clipped into the string
            int len = residues.Length;
            int ibegin = Math.Min((int)overlap, len - 1);
            unistr.Append(residues, ibegin, len - ibegin);
            first = false;
            prev = residues;
            _ = seq.Fttable?.NewFtable();                              // prev_seq = ajSeqNewSeq(seq)
        }

        // ajSeqAssignSeqS(uniseq, unistr): the copy of the first sequence takes the joined residues (its range is the whole text) and, with -feature, the joined feature table; ajSeqoutWriteSeq writes it once
        var u = uniseq!;
        u.Seq = new StringBuilder(unistr.ToString());
        u.Begin = u.End = u.Offset = u.Offend = 0;
        u.Rev = u.Reversed = false;
        if (feature)
            u.Fttable = newTable;
        if (refuseUndefined && u.Accuracy is { } accuracy && u.Seq.Length > accuracy.Length)      // the command-line run refuses it (valgrind: status -11); the library call keeps the output the program happened to write (the older oracle rows)
            throw new InvalidOperationException("union: the copy of the first sequence (ajSeqNewSeq) keeps the quality values of the first sequence and takes the joined residues; ajSeqoutWriteSeq copies as many quality values as there are residues and reads past the end of the array (valgrind: invalid read of size 8 in memmove): the reference program has no defined result.");
        stream.Write(u);
        return (stream.Close(), overlapOut.ToString());
    }

    // union_CopyFeatures: copies of the features, the positions of the feature (not of the parts of its location) moved by the offset
    private static void CopyFeatures(EmbossSeqFeatureTable oldTable, EmbossSeqFeatureTable newTable, long offset, EmbossSeqFeature? sourceFeature)
    {
        foreach (var gf in oldTable.Features)
        {
            string type = TypeOf(gf);
            var copy = newTable.NewFeat(gf);
            if (copy.Start != 0)
                copy.Start += (int)offset;
            if (copy.End != 0)
                copy.End += (int)offset;
            if (copy.Start2 != 0)
                copy.Start2 += (int)offset;
            if (copy.End2 != 0)
                copy.End2 += (int)offset;
            if (sourceFeature is not null && type == TypeOf(sourceFeature) && copy.GetStart() == sourceFeature.GetStart() && copy.GetEnd() == sourceFeature.GetEnd()
                && gf.Tags.Any(t => string.Equals(t.Name, "origid", StringComparison.OrdinalIgnoreCase)))
                continue;                                               // the source features of an earlier union are not duplicated
            // ajFeattableAddNew
            if (!copy.Flags.HasFlag(EmbossLocationBits.RemoteId) && !copy.Flags.HasFlag(EmbossLocationBits.Label))
            {
                // the positions and the length are unsigned in the library: a start before the sequence (-1) is the largest length
                newTable.Length = unchecked((int)Math.Max((uint)newTable.Length, (uint)copy.Start));
                newTable.Length = unchecked((int)Math.Max((uint)newTable.Length, (uint)copy.End));
            }

            newTable.Groups++;
            copy.Group = newTable.Groups;
            if (copy.Subfeatures is not null)
            {
                foreach (var sub in copy.Subfeatures)
                    sub.Group = newTable.Groups;
            }

            newTable.Features.Add(copy);
        }
    }

    private static string TypeOf(EmbossSeqFeature gf) => EmbossFeatureVocab.TypeExternal((gf.Protein ? EmbossFeatureVocab.Protein : EmbossFeatureVocab.Dna).Types, gf.Type);

    // union_GetOverlap: the longest end of the first sequence that is the start of the second
    private static long GetOverlap(string first, string second)
    {
        int i = Math.Min(first.Length, second.Length);
        for (; i >= 0; --i)
        {
            if (string.CompareOrdinal(first, first.Length - i, second, 0, i) == 0)
                return i;
        }

        return 0;
    }
}
