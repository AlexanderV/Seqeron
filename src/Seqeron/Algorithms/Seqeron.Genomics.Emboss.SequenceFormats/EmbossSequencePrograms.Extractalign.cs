// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

public static partial class EmbossSequencePrograms
{
    /// <summary>
    /// <c>extractalign</c> of EMBOSS 6.6.0 (<c>emboss/extractalign.c</c>; B09 WP109, F410): the regions of every member of a sequence set (<c>aligned: Y</c>: the members are padded to the longest) joined into one sequence per member
    /// (<c>ajRangeStrExtract</c>), written as one output set. The default region is <c>$(sequence.begin)-$(sequence.end)</c> of the set.
    /// </summary>
    internal static EmbossRunResult Extractalign(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("extractalign");
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        IReadOnlyList<EmbossRangeElement> regions;
        EmbossOutseqOptions outOptions;
        try
        {
            set = EmbossSeqset.Read("extractalign", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequence");
            if (a.Raw("regions") is null)
            {
                // default: $(sequence.begin)-$(sequence.end): ajSeqsetGetBegin / ajSeqsetGetEnd of the set
                var q = a.Sequence("sequence");
                int len = set.Length;
                int begin = 1, end = len;
                if (q.Begin != 0)
                    begin = 1 + EmbossInputSequence.PositionStart(len, 0, Math.Max(q.Begin - 1, q.Begin < 0 ? q.Begin : 0));
                if (q.End != 0)
                    end = 1 + EmbossInputSequence.PositionStart(len, begin - 1, Math.Max(q.End - 1, q.End < 0 ? q.End : 0));
                regions = EmbossRangeSpec.Parse(begin.ToString(System.Globalization.CultureInfo.InvariantCulture) + "-" + end.ToString(System.Globalization.CultureInfo.InvariantCulture));
            }
            else
            {
                regions = EmbossProgramBase.Ranges(a, "regions", files);
            }

            outOptions = a.Seqout("outseq", set.Usa) with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("extractalign", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        foreach (var member in set.Seqs)
        {
            var copy = member.Copy();
            string text = copy.SeqText;
            string extracted;
            if (regions.Count == 0)
            {
                extracted = text;
            }
            else
            {
                // ajRangeStrExtract ignores the result of ajRangeElementGetValues: an element that is not a range (start or end below 1, start behind end) leaves the values of the one before it in place (0 before the first)
                var sb = new StringBuilder();
                uint st = 0, en = 0;
                foreach (var r in regions)
                {
                    if (r.Start >= 1 && r.End >= 1 && r.Start <= r.End)
                    {
                        st = (uint)r.Start;
                        en = (uint)r.End;
                    }

                    sb.Append(EmbossProgramBase.SubS(text, st - 1, en - 1));
                }

                extracted = sb.ToString();
            }

            EmbossProgramBase.AssignSeq(copy, extracted);
            stream.Write(copy);
        }

        return Finish(stream);
    }
}
