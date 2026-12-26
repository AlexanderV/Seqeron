// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The <c>seqset</c> input of an EMBOSS program (<c>acdSetSeqset</c> / <c>ajSeqsetRead</c> of <c>ajseqread.c</c>, <c>ajSeqsetFromList</c>, <c>ajSeqsetReverse</c>; B09 WP62, F281): every sequence of the USA is read into a new object with the range of the set,
/// the set takes the type of its first sequence, and with <c>-sreverse</c> a nucleic set is reversed (every member, <c>ajSeqReverseDo</c>).
/// </summary>
public sealed class EmbossSeqset
{
    /// <summary>The members, in the order they were read.</summary>
    public List<EmbossSeq> Seqs { get; } = [];

    /// <summary>
    /// <c>ajSeqsetGetUsa</c>, the name an unnamed set gives the output files: the USA of the first entry read (<c>ajSeqsetRead</c>), for a set of <c>ajSeqsetallRead</c> that of the last entry read when the set was finished.
    /// </summary>
    public string Usa { get; private set; } = "";

    /// <summary>The range of the set (<c>-sbegin</c> / <c>-send</c>, or those of the USA).</summary>
    public int Begin, End;

    /// <summary><c>ajSeqsetIsNuc</c>: the set's type is N, or the first member holds nucleic residues.</summary>
    public bool IsNuc => Seqs.Count > 0 && EmbossSeqType.IsNucSet(Seqs[0].Type, Seqs[0].SeqText);

    /// <summary><c>ajSeqsetIsProt</c> (<c>$(sequence.protein)</c>, <c>acdprotein</c>): the type of the set (that of its first member) is P, else the set is not nucleic and its first member holds protein residues (a set whose reader says P is protein although its residues are nucleic).</summary>
    public bool IsProt => Seqs.Count > 0 && (Seqs[0].Type == "P" || (!IsNuc && EmbossSeqType.IsProt(Seqs[0].Type, Seqs[0].SeqText)));

    /// <summary>
    /// <c>acdSetSeqset</c>: reads the set; null when it cannot be read (the program dies with "Unable to read sequence", the messages of the library are in <paramref name="context"/>).
    /// </summary>
    public static EmbossSeqset? Read(string program, string spec, IReadOnlyDictionary<string, string> files, EmbossSequenceQualifiers q, EmbossFeatureReadContext context, string type, bool aligned = false, bool features = false)
    {
        int reported = context.Messages.Count;
        var all = EmbossSeqall.OpenSet(program, spec, files, q with { Reverse = false }, features, context, type);
        if (all is null)
            return null;
        var set = new EmbossSeqset { Usa = all.FirstUsa };
        EmbossSeq? seq;
        while ((seq = EmbossSeqretPrograms.TryNextMember(all, context)) is not null)
        {
            set.Seqs.Add(seq);
            if (all.MultiDone)                                                   // ajSeqsetRead: the first set of a format that holds several sets (the reader finished it)
                break;
        }

        if (context.Fatal)                                                       // a fatal error of a later entry ("USA List too deep") ends the program: there is no set
            return null;
        if (FailsToClose(all, context, reported))
            return null;
        if (aligned)
            set.Fill();
        if (q.Reverse && set.Seqs.Count > 0 && set.IsNuc)
        {
            foreach (var m in set.Seqs)
            {
                m.Rev = true;
                EmbossSeqRange.ReverseDo(m);
            }
        }

        return set;
    }

    // the input of a set is deleted when it is loaded: a list of files with a closed stream ends the run there
    private static bool FailsToClose(EmbossSeqall all, EmbossFeatureReadContext context, int reported)
    {
        if (!all.StreamClosed)
            return false;
        string fatal = EmbossRunEnvironment.FileListFailure.Fatal(set: true);
        if (EmbossAcdArgs.CurrentRun is not null)
            throw new EmbossProgramFatalException(string.Join('\n', context.Messages.Skip(reported).Append(fatal)));
        context.Messages.Add(fatal);
        context.Fatal = true;
        return true;
    }

    /// <summary>The length of the longest member (<c>seqset-&gt;Len</c>).</summary>
    public int Length => Seqs.Count == 0 ? 0 : Seqs.Max(s => s.Seq.Length);

    /// <summary><c>ajSeqsetFill</c> (the ACD attribute <c>aligned: Y</c>): every member shorter than the longest is padded with gaps.</summary>
    /// <returns>The largest number of gaps added to a member.</returns>
    public int Fill()
    {
        int len = Length, added = 0;
        foreach (var m in Seqs)
        {
            int n = len - m.Seq.Length;
            if (n <= 0)
                continue;
            m.Seq.Append('-', n);
            added = Math.Max(added, n);
        }

        return added;
    }

    /// <summary>
    /// <c>acdSetSeqsetall</c> / <c>ajSeqsetallRead</c>: the sets of the input: a new set is started when the reader of a format that holds several sets finishes one (<c>seqin-&gt;Multidone</c>), the others read the whole input as one set.
    /// Null when nothing can be read.
    /// </summary>
    public static List<EmbossSeqset>? ReadAll(string program, string spec, IReadOnlyDictionary<string, string> files, EmbossSequenceQualifiers q, EmbossFeatureReadContext context, string type, bool features)
    {
        int reported = context.Messages.Count;
        var all = EmbossSeqall.OpenSet(program, spec, files, q with { Reverse = false }, features, context, type);
        if (all is null)
            return null;
        var sets = new List<EmbossSeqset>();
        var current = new EmbossSeqset();
        EmbossSeq? seq;
        while ((seq = EmbossSeqretPrograms.TryNextMember(all, context, false)) is not null)
        {
            current.Seqs.Add(seq);
            if (all.MultiDone)
            {
                current.Usa = all.CurrentUsa;
                sets.Add(current);
                current = new EmbossSeqset();
            }
        }

        if (context.Fatal || FailsToClose(all, context, reported))
            return null;
        if (current.Seqs.Count > 0)
        {
            current.Usa = all.CurrentUsa;
            sets.Add(current);
        }
        if (q.Reverse && sets.Count > 0 && sets[0].IsNuc)
        {
            foreach (var set in sets)
            {
                foreach (var m in set.Seqs)
                {
                    m.Rev = true;
                    EmbossSeqRange.ReverseDo(m);
                }
            }
        }

        return sets;
    }
}
