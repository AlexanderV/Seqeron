// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// <c>tranalign</c> of EMBOSS 6.6.0 (<c>emboss/tranalign.c</c>; B09 WP109, F414): the nucleotide sequences are aligned as the aligned protein sequences that guide them. For the n-th nucleotide sequence the n-th (gapped) protein of the set is
    /// looked for, without its gaps and ignoring case, in the translation of frame 1, 2 and 3 (the translation of <c>ajTrnSeqOrig</c>, dangling bases included); a guide that begins with M may also match from the second residue on when the codon
    /// before the match is a start codon of the table. The coding region is written with <c>---</c> for a gap of the guide and three bases for a residue. A guide that is not found gives the error "Guide protein sequence
    /// ... not found in nucleic sequence ..." and the sequence is left out; all gapped regions are written as one alignment set.
    /// </summary>
    /// <exception cref="InvalidOperationException">The output format is bam (the reference program crashes or hangs).</exception>
    /// <exception cref="InvalidOperationException">There are more nucleotide sequences than guide proteins: the reference program reports the error and then dies by a segmentation fault (a null guide sequence).</exception>
    internal static EmbossRunResult Tranalign(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("tranalign");
        var all = EmbossProgramBase.Open("tranalign", a, files, ctx, "nucleotide", "asequence");
        if (all is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        EmbossSeqset? protein;
        int table;
        EmbossOutseqOptions outOptions;
        try
        {
            protein = EmbossSeqset.Read("tranalign", a.Raw("bsequence") ?? "", files, a.Sequence("bsequence"), ctx, "gapprotein", aligned: true);
            if (protein is null)
                return EmbossProgramBase.Died(ctx, "bsequence");
            table = int.Parse(a.Menu("table", "0", EmbossTrn.TableCodes()), CultureInfo.InvariantCulture);
            outOptions = a.Seqout("outseq", all.Peek().Name, a.Raw("asequence") ?? "") with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("tranalign", ctx, outOptions, "gapnucleotide");
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        if (stream.IsBam)
            throw new InvalidOperationException("tranalign with the output format bam: the reference program dies by a segmentation fault or an invalid stdio handle (valgrind-confirmed) once the output is open.");
        var trn = EmbossTrn.New(table);
        var output = new List<EmbossSeq>();
        int count = 0;
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var nseq))
        {
            if (count >= protein.Seqs.Count)
            {
                ctx.Error($"No guide protein sequence available for nucleic sequence {nseq.Name}");
                throw new InvalidOperationException("tranalign has more nucleic sequences than guide proteins: the reference program dereferences the missing guide sequence and dies by a segmentation fault.");
            }

            var pseq = protein.Seqs[count++];
            string nucleic = nseq.SeqText, guide = pseq.SeqText;
            string degap = RemoveGap(guide);
            int pos = -1, frame;
            for (frame = 1; frame < 4; frame++)
            {
                string pep = trn.SeqOrig(nucleic, frame, false);
                pos = FindCase(pep, degap);
                // a START codon is translated as M by the table of the program only when the guide begins with an M
                if (pos == -1 && degap.Length > 1 && degap[0] is 'M' or 'm')
                {
                    pos = FindCase(pep, degap[1..]);
                    if (pos >= 1)
                    {
                        pos--;
                        string codon = EmbossProgramBase.SubS(nucleic, (long)pos * 3 + frame - 1, (long)pos * 3 + frame + 2);
                        if (trn.CodonType(codon.PadRight(3, '\0'), 0, out _) != 1)
                            pos = -1;
                    }
                    else
                    {
                        pos = -1;
                    }
                }

                if (pos != -1)
                    break;
            }

            if (pos == -1)
            {
                ctx.Error($"Guide protein sequence {pseq.Name} not found in nucleic sequence {nseq.Name}");
                continue;
            }

            var newseq = EmbossProgramBase.NewSeq(nseq.Name, nseq.Desc, "", "");
            newseq.SetNuc();
            EmbossProgramBase.AssignSeq(newseq, AddGaps(nucleic, guide, (long)pos * 3 + frame - 1));
            output.Add(newseq.Copy());
        }

        if (ctx.Fatal)
            return EmbossRunResults.From(stream.Close());
        stream.WriteSet(output);
        return EmbossRunResults.From(stream.Close());
    }

    // ajStrRemoveGap: everything but letters and '*' is dropped
    private static string RemoveGap(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
        {
            if (c is >= 'A' and <= 'Z' or >= 'a' and <= 'z' or '*')
                sb.Append(c);
        }

        return sb.ToString();
    }

    // ajStrFindCaseS: the first position of the (upper-cased) text in the (upper-cased) string, or -1
    private static int FindCase(string str, string text) => str.ToUpperInvariant().IndexOf(text.ToUpperInvariant(), StringComparison.Ordinal);

    // tranalign_AddGaps: three bases (ajStrAppendSubS clips at the end of the sequence) for a residue of the guide, "---" for a gap
    private static string AddGaps(string nucleic, string guide, long npos)
    {
        var sb = new StringBuilder();
        foreach (char c in guide)
        {
            if (c == '-')
            {
                sb.Append("---");
            }
            else
            {
                sb.Append(EmbossProgramBase.SubS(nucleic, npos, npos + 2));
                npos += 3;
            }
        }

        return sb.ToString();
    }
}
