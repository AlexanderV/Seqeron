// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

// The command-line runners of the programs that had only a library API (B09 WP112r, F462): seqret, seqretsplit, union, descseq, entret. Each reads the items of its ACD file in the order of the file
// (so that the first bad value stops the program as the library does) and calls the body of the library API (EmbossSeqretPrograms.Copy, EmbossUnionProgram.Join, EmbossDescseqPrograms.Rename, EmbossEntretProgram.Entries).
public static partial class EmbossSequencePrograms
{
    /// <summary><c>seqret</c>: the sequences of the input written in the format of <c>-outseq</c> (<c>-feature</c> reads and writes the features, <c>-firstonly</c> stops after the first sequence).</summary>
    internal static EmbossRunResult Seqret(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => SeqretProgram("seqret", false, a, files);

    /// <summary><c>seqretsplit</c>: <c>seqret</c> that writes a file for every sequence (<c>ossingle: Y</c> of its ACD file) and renames a duplicate name.</summary>
    internal static EmbossRunResult Seqretsplit(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => SeqretProgram("seqretsplit", true, a, files);

    private static EmbossRunResult SeqretProgram(string program, bool split, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context(program);
        bool feature;
        try
        {
            feature = a.Bool("feature", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var all = EmbossProgramBase.Open(program, a, files, ctx, "gapany", "sequence", false, feature);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        bool firstonly;
        EmbossOutseqOptions outOptions;
        try
        {
            firstonly = a.Bool("firstonly", false);
            outOptions = a.Seqout("outseq", feature, files);
            if (split && a.RawAssoc("outseq", "ossingle") is null)
                outOptions = outOptions with { Single = true };                     // ossingle: "Y" of the ACD file of seqretsplit
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream(program, ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        return Finish(stream, all, ctx, split, firstonly);
    }

    private static EmbossRunResult Finish(EmbossSeqoutStream stream, EmbossSeqall all, EmbossFeatureReadContext ctx, bool split, bool firstonly) =>
        EmbossRunResults.From(EmbossSeqretPrograms.Copy(all, ctx, stream, split, firstonly));

    /// <summary><c>union</c>: the sequences of the input joined into one sequence (with <c>-feature</c> and <c>-source</c> their features, with <c>-findoverlap</c> the overlap of each with the one before it joined once; <c>-overlapfile</c> lists the overlaps).</summary>
    internal static EmbossRunResult Union(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("union");
        bool feature;
        try
        {
            feature = a.Bool("feature", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var all = EmbossProgramBase.Open("union", a, files, ctx, "gapany", "sequence", false, feature);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        bool source, findoverlap;
        EmbossOutseqOptions outOptions;
        string? overlapName;
        EmbossSeqoutStream stream;
        try
        {
            source = a.Bool("source", false);
            findoverlap = a.Bool("findoverlap", false);
            outOptions = a.Seqout("outseq", feature, files);
            // acdSetSeqout opens the output when the item is processed: the file exists although a later item stops the program
            stream = new EmbossSeqoutStream("union", ctx, outOptions, null);
            if (stream.OpenFailed)
                return EmbossRunResults.From(stream.DiedOutput());
            if (!outOptions.Single)
                a.NoteOpened(stream.MainPath);
            // outfile overlapfile: nullok and nulldefault, so no value is no file; a value that was given and is empty makes the default name NAME.overlaps (acdSetOutfile)
            overlapName = a.Raw("overlapfile");
            if (overlapName is not null)
                overlapName = EmbossOutPath.OpenOutfile(a, "overlapfile", DefaultOutfile(a, files, "union", "sequence", all.Peek().Name, "overlaps"), files, false, true);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var (closed, overlap) = EmbossUnionProgram.Join(all, ctx, stream, feature, source, findoverlap, overlapName is not null, true);
        var result = EmbossRunResults.From(closed);
        if (!outOptions.Single && EmbossSharedOutputs.SameTarget(stream.MainPath, overlapName))
        {
            // two streams on one file: the overlaps are written while the sequences are read, the sequence at the end; the sequence output is closed first
            var shared = new EmbossSharedOutputs();
            int main = shared.Open(stream.MainPath), lines = shared.Open(overlapName);
            shared.Write(lines, overlap);
            shared.Write(main, EmbossProgramBase.FileKey(stream.MainPath) is { } key ? result.Files.GetValueOrDefault(key, "") : result.Stdout);
            if (main != lines)
                shared.Close(main);
            return shared.Apply(result with { Stdout = "" });
        }

        return overlapName is null ? result : WithOverlapFile(result, overlapName, overlap);
    }

    // the text of the overlap file is written to its file, or to the standard stream it names
    private static EmbossRunResult WithOverlapFile(EmbossRunResult result, string name, string text)
    {
        if (name is "stdout" or "/dev/stdout")
            return result with { Stdout = result.Stdout + text };
        if (name is "stderr" or "/dev/stderr")
            return result with { Stderr = result.Stderr + text };
        if (EmbossProgramBase.FileKey(name) is not { } key)
            return result;
        var files = new Dictionary<string, string>(result.Files);
        files[key] = files.GetValueOrDefault(key, "") + text;
        return result with { Files = files };
    }

    /// <summary><c>descseq</c>: the name and the description of the first sequence replaced (or appended to with <c>-append</c>) and the sequence written in the format of <c>-outseq</c>.</summary>
    internal static EmbossRunResult Descseq(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("descseq");
        var all = EmbossProgramBase.Open("descseq", a, files, ctx, "gapany", "sequence", true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string name, description;
        bool append;
        EmbossOutseqOptions outOptions;
        try
        {
            name = a.String("name", "");
            description = a.String("description", "");
            append = a.Bool("append", false);
            outOptions = a.Seqout("outseq", false, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("descseq", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        var seq = all.Next()!;
        EmbossDescseqPrograms.Rename(seq, name, description, append);
        stream.Write(seq);
        return EmbossRunResults.From(stream.Close());
    }

    /// <summary><c>entret</c>: the text of the entries of the input (the lines the reader read) written to <c>-outfile</c>.</summary>
    internal static EmbossRunResult Entret(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("entret");
        ctx.StoreText = true;
        var all = EmbossProgramBase.Open("entret", a, files, ctx, "any", "sequence", false, false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        bool firstonly;
        string outfile;
        try
        {
            firstonly = a.Bool("firstonly", false);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", DefaultOutfile(a, files, "entret", "sequence", all.Peek().Name), files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var (text, _) = EmbossEntretProgram.Entries(all, ctx, firstonly, outfile is "stderr" or "/dev/stderr", o => a.OutputWritten(outfile, o));
        if (ctx.Fatal)
            return DiedWithOutfile(EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }), outfile);
        return OutfileResult(ctx, outfile, text);
    }
}
