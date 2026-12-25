// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>A run of <c>seqret</c> (A5-8c3g, B09 F248).</summary>
/// <param name="Sequence">The value of <c>-sequence</c> (the USA): a file name with an optional <c>format::</c> prefix.</param>
/// <param name="Files">The input files by name.</param>
/// <param name="Qualifiers">The sequence input qualifiers (<c>-sformat1</c>, <c>-sbegin1</c> ...).</param>
/// <param name="Feature"><c>-feature</c>: the features of the sequences are read and written.</param>
/// <param name="FirstOnly"><c>-firstonly</c>: read one sequence and stop.</param>
/// <param name="OutSeq"><c>-outseq</c>: the sequence output file name, optionally with a <c>format::</c> prefix.</param>
/// <param name="OutSeqFormat"><c>-osformat2</c>: the sequence output format (default: <c>fasta</c>).</param>
/// <param name="OutFeat"><c>-ofname2</c>: the feature output file name (default: the name of the sequence output file with the extension of the feature format).</param>
/// <param name="OutFeatFormat"><c>-offormat2</c>: the feature output format (default <c>gff3</c>).</param>
/// <param name="RunDate">The date of the run (GFF headers); null = now.</param>
public sealed record EmbossSeqretRequest(string Sequence, IReadOnlyDictionary<string, string> Files, EmbossSequenceQualifiers? Qualifiers = null, bool Feature = false, bool FirstOnly = false,
    string OutSeq = "stdout", string? OutSeqFormat = null, string? OutFeat = null, string? OutFeatFormat = null, DateTime? RunDate = null)
{
    /// <summary><c>-ossingle</c>: every sequence is written to a file of its own (<c>name.extension</c>, lower case) instead of the file of <c>-outseq</c>. Null: the default of the program (no for seqret, yes for seqretsplit).</summary>
    public bool? OutSingle { get; init; }

    /// <summary><c>-osdirectory</c>: the directory of the files of <c>-ossingle</c>.</summary>
    public string? OutDirectory { get; init; }

    /// <summary><c>-osextension</c>: the extension of the files of <c>-ossingle</c> (default: the name of the output format as typed).</summary>
    public string? OutExtension { get; init; }

    /// <summary>The texts of the configuration files (<c>.embossrc</c>, <c>emboss.default</c>) that define the databases of the USAs <c>db:id</c> (<c>DBNAME name [ type: ... format: ... method: direct directory: ... filename: ... ]</c>, <c>SET name value</c>); the files of the databases are in <see cref="Files"/>.</summary>
    public IReadOnlyList<string>? Definitions { get; init; }

    /// <summary><c>-osname</c>: accepted; the library uses the names of the sequences (the value has no effect on seqret, measured on 6.6.0).</summary>
    public string? OutName { get; init; }

    /// <summary><c>-osdbname</c> (<c>outseq-&gt;Setoutdb</c>): the database name that the writers put in front of the names (<c>db:name</c>: fasta, fastq, gde) or into the identifiers (<c>gnl|db|name</c>: ncbi, gifasta).</summary>
    public string? OutDbName { get; init; }

    /// <summary>The arguments of the command line of the program run, which the SAM writer prints on its <c>@PG</c> line (<c>ajUtilGetCmdline</c>); null: built from the request.</summary>
    public string? CommandLine { get; init; }

    /// <summary>The directories (without trailing slash) that exist where the program runs; a file whose directory is not among them cannot be opened (the program dies). Null: every directory exists.</summary>
    public IReadOnlyCollection<string>? ExistingDirectories { get; init; }
}

/// <summary>
/// <c>seqret</c> of EMBOSS 6.6.0 (<c>emboss/seqret.c</c>): the sequences of a file read by the sequence readers of <c>ajseqread.c</c> (<see cref="EmbossSeqin"/>) and written by the sequence and feature writers.
/// </summary>
public static class EmbossSeqretPrograms
{
    /// <summary>Runs <c>seqret</c>.</summary>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program does not stop or dies by a fault (the library dereferences a null pointer).</exception>
    public static EmbossSeqretOutput Seqret(EmbossSeqretRequest r) => Run(r, "seqret", false);

    /// <summary>
    /// Runs <c>seqretsplit</c> (<c>emboss/seqretsplit.c</c>): <c>seqret</c> that writes every sequence to a file of its own by default (<c>-ossingle</c> is yes in its ACD) and gives a sequence whose name was used by an earlier one
    /// (any case) a new name <c>name.002</c>, <c>name.003</c> ... with the warning <c>Duplicate name 'x' changed to 'x.002'</c>.
    /// </summary>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program does not stop or dies by a fault.</exception>
    public static EmbossSeqretOutput Seqretsplit(EmbossSeqretRequest r) => Run(r, "seqretsplit", true);

    private static EmbossSeqretOutput Run(EmbossSeqretRequest r, string program, bool split)
    {
        ArgumentNullException.ThrowIfNull(r);
        ArgumentNullException.ThrowIfNull(r.Sequence);
        ArgumentNullException.ThrowIfNull(r.Files);
        bool outSingle = r.OutSingle ?? split;
        var context = new EmbossFeatureReadContext { Program = program, InputType = "gapany" };
        var seqall = EmbossSeqall.Open(program, r.Sequence, r.Files, r.Qualifiers ?? EmbossSequenceQualifiers.None, r.Feature, context, "gapany", false, r.Definitions);
        if (seqall is null)
            return Died(context);

        // acdSetSeqout (ajSeqoutOpen) at the start of the run: the sequence output and, with -feature, its feature output (the default feature format of the request is gff3, the name of the feature file -ofname)
        var options = new EmbossOutseqOptions(r.OutSeq, r.OutSeqFormat, outSingle, r.OutDirectory, r.OutExtension, r.OutDbName, r.OutName, r.ExistingDirectories)
        {
            RunDate = r.RunDate ?? DateTime.Now,
            CommandLine = r.CommandLine ?? "",
            Features = r.Feature,
            FeatFormat = r.OutFeatFormat ?? "gff3",
            FeatName = r.OutFeat,
        };
        var stream = new EmbossSeqoutStream(program, context, options, null);
        if (stream.OpenFailed)
            return stream.DiedOutput();
        return Copy(seqall, context, stream, split, r.FirstOnly);
    }

    /// <summary>The loop of <c>seqret.c</c> / <c>seqretsplit.c</c> after the ACD has set its items (shared with the command-line runner <see cref="EmbossSequencePrograms.Seqret"/>): every sequence is written to <paramref name="stream"/>.</summary>
    internal static EmbossSeqretOutput Copy(EmbossSeqall seqall, EmbossFeatureReadContext context, EmbossSeqoutStream stream, bool split, bool firstOnly)
    {
        var names = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        int nseqDup = 1;
        while (TryNext(seqall, context, out var seq))
        {
            if (split)
                nseqDup = SplitName(names, seq, nseqDup, context);                 // seqretsplit.c: the name is made unique before the sequence is written
            stream.Write(seq);
            if (firstOnly)
                break;
        }

        return stream.Close();
    }

    // seqretsplit_Name: a name that is in the table (any case) gets name.002, name.003 ... (the counter of the run grows with every duplicate); the name of the sequence is then put into the table
    private static int SplitName(HashSet<string> table, EmbossSeq seq, int nseq, EmbossFeatureReadContext context)
    {
        if (table.Contains(seq.Name))
        {
            nseq++;
            bool renamed = false;
            for (int i = 2; i <= nseq; i++)
            {
                string newname = seq.Name + "." + i.ToString("000", System.Globalization.CultureInfo.InvariantCulture);
                if (!table.Contains(newname))
                {
                    context.Warn($"Duplicate name '{seq.Name}' changed to '{newname}'");
                    seq.Name = newname;
                    renamed = true;
                    break;
                }
            }

            if (!renamed)
                context.Warn($"Unable to set new name for duplicate sequence number {nseq} '{seq.Name}'");
        }

        table.Add(seq.Name);
        return nseq;
    }

    // ajSeqallNext; a fatal error of the library (ajFatal) ends the program with its message
    public static bool TryNext(EmbossSeqall seqall, EmbossFeatureReadContext context, [System.Diagnostics.CodeAnalysis.NotNullWhen(true)] out EmbossSeq? seq)
    {
        try
        {
            seq = seqall.Next();
        }
        catch (Exception e) when (e is EmbossFatalException or EmbossProgramFatalException && EmbossAcdArgs.CurrentRun is not null)
        {
            throw new EmbossStreamFatalException(e.Message, context.Messages);
        }
        catch (EmbossFatalException e)
        {
            context.Messages.Add(e.Message);
            context.Fatal = true;
            seq = null;
        }

        return seq is not null;
    }

    // ajSeqRead of the next member of a set; a fatal error of the library ends the program with its message
    internal static EmbossSeq? TryNextMember(EmbossSeqall seqall, EmbossFeatureReadContext context, bool applyRange = true)
    {
        try
        {
            return seqall.NextMember(applyRange);
        }
        catch (EmbossFatalException e)
        {
            context.Messages.Add(e.Message);
            context.Fatal = true;
            return null;
        }
    }

    public static EmbossSeqretOutput Died(EmbossFeatureReadContext context, string parameter = "sequence")
    {
        if (!context.Fatal)
            context.Messages.Add($"Died: {context.Program} terminated: Bad value for '-{parameter}' with -auto defined");
        return new EmbossSeqretOutput("", "", 0, [.. context.Messages]) { Died = true };
    }

    // seqWriteFasta
    public static void WriteFasta(StringBuilder sb, EmbossSeq s, ref int unnamed, string sequenceType = "gapany")
    {
        // ajSeqoutSetNameDefaultS: a sequence with no name is called EMBOSS_001, EMBOSS_002, ... in the order of the unnamed sequences written
        string name = s.Name.Length > 0 ? s.Name : "EMBOSS_" + (++unnamed).ToString("000", System.Globalization.CultureInfo.InvariantCulture);
        sb.Append('>').Append(name);
        if (s.Sv.Length > 0)
            sb.Append(' ').Append(s.Sv);
        else if (s.Acc.Length > 0)
            sb.Append(' ').Append(s.Acc);
        if (s.Desc.Length > 0)
            sb.Append(' ').Append(s.Desc);
        sb.Append('\n');
        string seq = EmbossSeqRange.Cut(s, out _, out _, out _);                              // seqClone: the range of the sequence
        if (sequenceType == "any")
            seq = new string([.. seq.Where(c => char.IsAsciiLetter(c) || c == '*')]);          // seqClone: ajSeqTypeCheckS of the output type (the type of the input) removes the gaps and every other character
        for (int i = 0; i < seq.Length; i += 60)
            sb.Append(seq, i, Math.Min(60, seq.Length - i)).Append('\n');
    }
}
