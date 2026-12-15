// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// A <c>static ajint count</c> of the library that numbers the sequences a run leaves without a name (B09 WP111, F438). The library has TWO such counts and a run has one of each, in <see cref="EmbossFeatureReadContext"/>:
/// <list type="bullet">
/// <item><see cref="EmbossFeatureReadContext.NameMulti"/> - the count of <c>ajSeqSetNameMulti</c> (<c>ajseq.c</c>): used by the readers (<c>seqSetName</c>: a sequence the input leaves without a name) AND by
/// <c>seqWriteListAppend</c>, the writers of the set formats (msf, clustal, phylip, nexus, mega, selex, treecon, ...) and so by an alignment written in one of them; one count for the whole run.</item>
/// <item><see cref="EmbossFeatureReadContext.NameDefault"/> - the count of <c>ajSeqoutSetNameDefaultS</c> (<c>ajseqwrite.c</c>): the name of an output sequence that has none, used by the writers of the one-sequence formats
/// (fasta ...: the sequence outputs of the programs and the alignment formats fasta and a2m); NOT shared with the readers.</item>
/// </list>
/// </summary>
public sealed class EmbossNameCount
{
    /// <summary>The number of names generated so far (the static).</summary>
    public int Count { get; private set; }

    /// <summary>
    /// <c>ajSeqSetNameMulti(seq, setname)</c> for a sequence that has no name: <c>NAME</c> the first time (<c>setname</c> given and the count 0), <c>NAME_002</c>, <c>NAME_003</c> ... after, <c>EMBOSS_001</c> ... without a set name.
    /// </summary>
    /// <param name="setname">The name set by the caller (<c>outseq-&gt;Entryname</c>); empty = none.</param>
    public string Next(string setname)
    {
        if (setname.Length > 0)
        {
            if (Count != 0)
                return setname + "_" + (++Count).ToString("000", CultureInfo.InvariantCulture);
            Count++;
            return setname;
        }

        return "EMBOSS_" + (++Count).ToString("000", CultureInfo.InvariantCulture);
    }

    /// <summary><c>ajSeqoutSetNameDefaultS(seqout, multi, str)</c> for an output without a name: with <paramref name="multi"/> as <see cref="Next"/>; without it (<c>-ossingle</c>) <c>str</c>, or <c>EMBOSS</c> (the count still goes up).</summary>
    public string NextDefault(string str, bool multi)
    {
        if (str.Length > 0)
        {
            if (multi && Count != 0)
                return str + "_" + (++Count).ToString("000", CultureInfo.InvariantCulture);
            Count++;
            return str;
        }

        if (multi)
            return "EMBOSS_" + (++Count).ToString("000", CultureInfo.InvariantCulture);
        Count++;
        return "EMBOSS";
    }
}
