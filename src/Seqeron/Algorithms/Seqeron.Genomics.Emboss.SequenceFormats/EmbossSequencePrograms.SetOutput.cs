// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125
using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>The programs of EMBOSS 6.6.0 that read sets of sequences and write them out with the feature output of the sequence output: <c>seqretsetall</c>, <c>sizeseq</c> and <c>splitsource</c> (B09 WP112j, F456).</summary>
public static partial class EmbossSequencePrograms
{
    // ---------------------------------------------------------------------------------------------------------------- seqretsetall

    /// <summary><c>seqretsetall</c>: every set of the input (<c>seqsetall</c>) is written as a set (<c>ajSeqoutWriteSet</c>).</summary>
    internal static EmbossRunResult Seqretsetall(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("seqretsetall");
        bool features;
        try
        {
            features = a.Bool("feature", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        ctx.InputType ??= "gapany";
        var sets = EmbossSeqset.ReadAll("seqretsetall", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", features);
        if (sets is null)
            return EmbossProgramBase.Died(ctx);
        a.SaveInput("", sets[0].Usa);                             // the file of the set names an output that is given no value (acdOutFilename)
        EmbossOutseqOptions outOptions;
        try
        {
            outOptions = a.Seqout("outseq", features, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("seqretsetall", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        foreach (var set in sets)
            stream.WriteSet(set.Seqs);
        return Finish(stream);
    }

    // ---------------------------------------------------------------------------------------------------------------- sizeseq

    /// <summary><c>sizeseq</c>: the sequences of the set sorted by their length without gaps (<c>ajSeqsetSortLen</c>), the shortest first or, with <c>-descending</c>, the longest first.</summary>
    internal static EmbossRunResult Sizeseq(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("sizeseq");
        bool features;
        try
        {
            features = a.Bool("feature", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        ctx.InputType ??= "gapany";
        var set = EmbossSeqset.Read("sizeseq", a.Raw("sequences") ?? "", files, a.Sequence("sequences"), ctx, "gapany", false, features);
        if (set is null)
            return EmbossProgramBase.Died(ctx, "sequences");
        a.SaveInput("", set.Usa);                                 // the file of the set names an output that is given no value (acdOutFilename)
        bool bigfirst;
        EmbossOutseqOptions outOptions;
        try
        {
            bigfirst = a.Bool("descending", false);
            outOptions = a.Seqout("outseq", features, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("sizeseq", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        var sorted = SortByLength(set.Seqs);
        if (bigfirst)
        {
            for (int i = sorted.Count; i > 0; i--)
                stream.Write(sorted[i - 1]);
        }
        else
        {
            foreach (var seq in sorted)
                stream.Write(seq);
        }

        return Finish(stream);
    }

    // ajSeqsetSortLen: the members ordered by the length without gaps (ajSortUintIncI of the indices: the Shell sort of the library, which keeps equal lengths in no particular order that the port has to share)
    private static List<EmbossSeq> SortByLength(List<EmbossSeq> members)
    {
        int n = members.Count;
        var lengths = new uint[n];
        var seqnum = new uint[n];
        for (int i = 0; i < n; i++)
        {
            lengths[i] = (uint)UngappedLength(members[i].SeqText);
            seqnum[i] = (uint)i;
        }

        EmbossRandom.SortUintIncI(lengths, seqnum, n);
        var result = new List<EmbossSeq>(n);
        for (int i = 0; i < n; i++)
            result.Add(members[(int)seqnum[i]]);
        return result;
    }

    // ajSeqGetLenUngapped: the characters that are not one of "-.~" (the C string ends at a NUL)
    private static int UngappedLength(string text)
    {
        int nul = text.IndexOf('\0');
        string s = nul >= 0 ? text[..nul] : text;
        int n = 0;
        foreach (char c in s)
        {
            if (c is not ('-' or '.' or '~'))
                n++;
        }

        return n;
    }

    // ---------------------------------------------------------------------------------------------------------------- splitsource

    private static readonly string[] SplitsourceTags = ["organism", "strain", "clone"];

    /// <summary><c>splitsource</c>: every <c>source</c> feature of a sequence gives a sequence of its own (named <c>name_count_begin-end</c>, the description starts with the tags organism, strain and clone of the feature).</summary>
    internal static EmbossRunResult Splitsource(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("splitsource");
        bool feature;
        try
        {
            feature = a.Bool("feature", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var all = EmbossProgramBase.Open("splitsource", a, files, ctx, "any", features: true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        EmbossOutseqOptions outOptions;
        try
        {
            outOptions = a.Seqout("outseq", feature, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("splitsource", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        uint count = 0;
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
        {
            EmbossSeqRange.Trim(seq);
            var old = seq.Fttable?.NewFtable()                           // ajSeqGetFeatCopy: the program takes the features of the copy at once
                ?? throw new InvalidOperationException("splitsource: a sequence without a feature table (a sequence of a format that has no features): the reference program dereferences the null table and dies by a segmentation fault.");
            string text = seq.SeqText;
            int begin = EmbossSeqRange.GetBegin(seq);
            foreach (var gf in old.Features)
            {
                if (EmbossFeatureVocab.TypeExternal((gf.Protein ? EmbossFeatureVocab.Protein : EmbossFeatureVocab.Dna).Types, gf.Type) != "source")                                  // ajStrMatchC(ajFeatGetType(gf), "source")
                    continue;
                // splitsource_MakeSubSeqName: the positions are unsigned
                int start = unchecked(gf.GetStart() - 1), end = unchecked(gf.GetEnd() - 1);
                string name = seq.Name + "_" + (++count).ToString(CultureInfo.InvariantCulture) + "_" + ((uint)(begin + start)).ToString(CultureInfo.InvariantCulture) + "-" + ((uint)(begin + end)).ToString(CultureInfo.InvariantCulture);
                var desc = new System.Text.StringBuilder();
                foreach (string tag in SplitsourceTags)
                {
                    if (EmbossReportWriter.FeatGetTag(gf, tag, 1) is { } value)
                        desc.Append(tag).Append("=\"").Append(value).Append("\" ");
                }

                desc.Append(seq.Desc);
                Chunk(stream, seq, text, start, end, name, desc.ToString(), feature, ctx);
            }
        }

        return Finish(stream);
    }
}
