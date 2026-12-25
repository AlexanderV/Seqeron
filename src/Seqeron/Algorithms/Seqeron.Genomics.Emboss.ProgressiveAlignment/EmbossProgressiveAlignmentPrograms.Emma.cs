// SPDX-License-Identifier: GPL-3.0-or-later
// Port of EMBOSS 6.6.0 (application sources: emboss/emma.c, Copyright (C) Mark Faller; the GNU General Public License, version 2 or later) on the port of ClustalW 2.1 (LGPL-3.0-or-later).
// Part of Seqeron.Genomics.Emboss.ProgressiveAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S125
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Emboss.ProgressiveAlignment;

using Seqeron.Genomics.Analysis;

/// <summary>The EMBOSS 6.6.0 programs that run the multiple alignment of ClustalW (B09 WP110, F417).</summary>
public static partial class EmbossProgressiveAlignmentPrograms
{
    // ajSysArglistBuildC: "^[ \t]*(\"([^\"]*)\"|'([^']*)'|([^ \t]+))" applied again and again to the rest of the line; the argument is the first of the three groups that is not empty (an empty quoted text is an empty argument)
    private static readonly Regex ArgumentPattern = new("\\G[ \\t]*(\"([^\"]*)\"|'([^']*)'|([^ \\t]+))", RegexOptions.CultureInvariant);

    internal static List<string> SplitCommandLine(string line)
    {
        var args = new List<string>();
        int pos = 0;
        while (pos < line.Length && ArgumentPattern.Match(line, pos) is { Success: true } m)
        {
            args.Add(m.Groups[2].Length > 0 ? m.Groups[2].Value : m.Groups[3].Length > 0 ? m.Groups[3].Value : m.Groups[4].Value);
            pos += m.Length;
        }

        return args;
    }

    // acdSetInfile: the file must be there (it is a name of the files of the run); a name that is not given is no file unless the item must have one
    private static string? InFile(EmbossAcdArgs a, string name, IReadOnlyDictionary<string, string> files, bool nullOk)
    {
        string? given = a.RawOrDefault(name);
        if (string.IsNullOrEmpty(given))
        {
            if (!nullOk)
                throw a.Die(name, "Error: Input file is required");
            return null;
        }

        if (given != "/dev/null")
            given = EmbossSeqall.OpenedName(files, given) ?? throw a.Die(name, $"Error: Unable to open file '{given}' for input");     // a wildcard: the name of the first file it matches
        return given.Contains('/', StringComparison.Ordinal) ? given : "./" + given;      // ajFileGetPrintnameS of a file of the working directory
    }

    // the values of the list items (values: "b:blosum, p:pam, ..." delimiter ",")
    private const string ProteinMatrices = "b:blosum, p:pam, g:gonnet, i:id, o:own";
    private const string DnaMatrices = "i:iub, c:clustalw, o:own";

    private static string MatrixName(string code) => code switch
    {
        "b" => "blosum",
        "p" => "pam",
        "g" => "gonnet",
        "i" => "id",
        _ => "own",
    };

    private static string DnaMatrixName(string code) => code switch
    {
        "i" => "iub",
        "c" => "clustalw",
        _ => "own",
    };

    private static string Fixed3(float v) => CFormat.Fixed(v, 3);

    /// <summary>
    /// <c>emma</c>: the sequences are written to a temporary FASTA file named by the process id (<c>%08d</c> and a letter A, B, C), <c>clustalw</c> is run on it with the options of the program (the dendrogram of the guide tree in
    /// the file C, the alignment in the GCG (MSF) file B), the alignment is read back and written in the format of <c>-outseq</c>, the dendrogram is copied line by line to <c>-dendoutfile</c>, and the temporary files are removed
    /// (the alignment file stays when it cannot be read back). The text of <c>clustalw</c> is part of the standard output of the program: it is the ClustalW port (<see cref="ClustalWProgram.Execute"/>) that runs.
    /// </summary>
    internal static EmbossRunResult Emma(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var env = EmbossRunEnvironment.Current;
        var ctx = EmbossProgramBase.Context("emma");
        ctx.InputType ??= "gapany";

        var all = EmbossProgramBase.Open("emma", a, files, ctx, "gapany");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var firstSeq = all.Peek();
        bool protein = EmbossSeqType.IsProt(firstSeq.Type, firstSeq.SeqText);                      // $(sequence.protein): ajSeqIsProt of the first sequence
        bool onlyDend, dendReuse, slow, noPercent, endGaps, noRGap, noHGap;
        string? dendFile, pairwiseFile, matrixFile;
        string pwMatrix, pwDnaMatrix, matrix, dnaMatrix, hgapres;
        float pwGapOpen, pwGapExtend, gapOpen, gapExtend;
        int ktup, gapw, topDiags, window, gapDist, maxDiv;
        EmbossOutseqOptions outOptions;
        string dendOut;
        string baseName = EmbossOutPath.DefaultBaseName(firstSeq.Name, a.Raw("sequence") ?? "");
        try
        {
            onlyDend = a.Bool("onlydend", false);
            dendReuse = a.Bool("dendreuse", false);
            dendFile = InFile(a, "dendfile", files, nullOk: !dendReuse);
            slow = a.Bool("slowalign", true);
            pwMatrix = a.List("pwmatrix", "b", ProteinMatrices, 1, 1, ",")[0];
            pwDnaMatrix = a.List("pwdnamatrix", "i", DnaMatrices, 1, 1, ",")[0];
            pairwiseFile = InFile(a, "pairwisedatafile", files, nullOk: pwMatrix != "o");
            matrix = a.List("matrix", "b", ProteinMatrices, 1, 1, ",")[0];
            dnaMatrix = a.List("dnamatrix", "i", DnaMatrices, 1, 1, ",")[0];
            matrixFile = InFile(a, "mamatrixfile", files, nullOk: true);
            pwGapOpen = a.FloatClamped("pwgapopen", 10.0f, 0.0f, float.MaxValue, ctx);
            pwGapExtend = a.FloatClamped("pwgapextend", 0.1f, 0.0f, float.MaxValue, ctx);
            ktup = a.IntClamped("ktup", protein ? 1 : 2, 0, 4, ctx);
            gapw = a.IntClamped("gapw", protein ? 3 : 5, 0, int.MaxValue, ctx);
            topDiags = a.IntClamped("topdiags", protein ? 5 : 4, 0, int.MaxValue, ctx);
            window = a.IntClamped("window", protein ? 5 : 4, 0, int.MaxValue, ctx);
            noPercent = a.Bool("nopercent", false);
            gapOpen = a.FloatClamped("gapopen", 10.0f, 0.0f, float.MaxValue, ctx);
            gapExtend = a.FloatClamped("gapextend", 5.0f, 0.0f, float.MaxValue, ctx);
            endGaps = a.Bool("endgaps", true);
            gapDist = a.IntClamped("gapdist", 8, 0, int.MaxValue, ctx);
            noRGap = a.Bool("norgap", false);
            hgapres = a.String("hgapres", "GPSNDQEKR");
            noHGap = a.Bool("nohgap", false);
            maxDiv = a.IntClamped("maxdiv", 30, 0, 100, ctx);
            // the default file is NAME.EXTENSION (the name of the first sequence; the extension: -osextension, the ACD attribute "aln", an empty -osextension: the format) and the files of -ossingle have that extension (EmbossAcdArgs.Seqout)
            outOptions = a.Seqout("outseq", false, files);
            outOptions = outOptions with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        // an ACD file of the run may let the output be empty (nullok): the program then writes to no output object
        if (outOptions.OutSeq.Length == 0 && a.FileFlag("outseq", "nullok"))
            throw new InvalidOperationException("emma writes the alignment to the output it was not given (ajSeqoutWriteSet of a null pointer): the reference program dies by a segmentation fault.");

        var stream = new EmbossSeqoutStream("emma", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        string? seqFile = outOptions.Single || outOptions.OutSeq.Length == 0 ? null : SeqoutPath(outOptions);
        try
        {
            dendOut = EmbossOutPath.OpenOutfile(a, "dendoutfile", baseName + ".dnd", files);            // the errors 2, 20 and 21 of fopen
        }
        catch (EmbossAcdDieException e)
        {
            var died = EmbossProgramBase.Died(ctx, e);
            return IsFile(seqFile) ? died with { Files = new Dictionary<string, string> { [EmbossSequencePrograms.OutfileKey(seqFile!)] = "" } } : died;
        }

        // the temporary files: emma_getUniqueFileName is "%08d" of the process id and the letters A, B, C in the order they are asked for
        int pid = env.ProcessId ?? Environment.ProcessId;
        string Unique(char letter) => pid.ToString("D8", CultureInfo.InvariantCulture) + letter;
        string tmpIn = Unique('A');
        var fastaStream = new EmbossSeqoutStream("emma", ctx, new EmbossOutseqOptions(tmpIn) { RunDate = env.RunDate, RefToday = env.Now, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) }, "", "fasta");
        int count = 0;
        bool areProt = false;
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
        {
            if (count == 0)
                areProt = EmbossSeqType.IsProt(seq.Type, seq.SeqText);
            fastaStream.Write(seq);
            count++;
        }

        var written = fastaStream.Close();
        var work = new Dictionary<string, string>(files, StringComparer.Ordinal) { [tmpIn] = written.SequenceText };
        if (ctx.Fatal)
            return Opened(EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }), work, files, seqFile, dendOut);
        if (count < 2)
        {
            ctx.Messages.Add("\n   EMBOSS An error in emma.c at line 233:\nMultiple alignments need at least two sequences");                   // ajFatal
            return Opened(EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }), work, files, seqFile, dendOut);
        }

        string tmpAln = Unique('B');
        string? tmpTree = dendReuse ? null : Unique('C');
        var cmd = new StringBuilder();
        cmd.Append(" -infile=").Append(tmpIn).Append(" -outfile=").Append(tmpAln);
        if (onlyDend)
            cmd.Append(" -tree");
        else if (!dendReuse)
            cmd.Append(" -align");
        cmd.Append(areProt ? " -type=protein" : " -type=dna");
        cmd.Append(" -output=gcg");
        if (!dendReuse)
        {
            if (!slow)
            {
                cmd.Append(" -quicktree -ktuple=").Append(ktup.ToString(CultureInfo.InvariantCulture));
                cmd.Append(" -window=").Append(window.ToString(CultureInfo.InvariantCulture));
                cmd.Append(noPercent ? " -score=percent" : " -score=absolute");
                cmd.Append(" -topdiags=").Append(topDiags.ToString(CultureInfo.InvariantCulture));
                cmd.Append(" -pairgap=").Append(gapw.ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                cmd.Append(areProt ? " -pwmatrix=" : " -pwdnamatrix=");
                cmd.Append(pairwiseFile ?? (areProt ? MatrixName(pwMatrix) : DnaMatrixName(pwDnaMatrix)));
                cmd.Append(" -pwgapopen=").Append(Fixed3(pwGapOpen));
                cmd.Append(" -pwgapext=").Append(Fixed3(pwGapExtend));
            }
        }

        if (dendReuse)
            cmd.Append(" -usetree=").Append(dendFile);
        else
            cmd.Append(" -newtree=").Append(tmpTree);
        if (matrixFile is not null)
            cmd.Append(areProt ? " -matrix=" : " -pwmatrix=").Append(matrixFile);                    // a DNA run names the matrix file as the pairwise matrix (the program does)
        else if (areProt)
            cmd.Append(" -matrix=").Append(MatrixName(matrix));
        else
            cmd.Append(" -dnamatrix=").Append(DnaMatrixName(dnaMatrix));
        cmd.Append(" -gapopen=").Append(Fixed3(gapOpen));
        cmd.Append(" -gapext=").Append(Fixed3(gapExtend));
        cmd.Append(" -gapdist=").Append(gapDist.ToString(CultureInfo.InvariantCulture));
        cmd.Append(" -hgapresidues=").Append(hgapres);
        if (!endGaps)
            cmd.Append(" -endgaps");
        if (noRGap)
            cmd.Append(" -nopgap");
        if (noHGap)
            cmd.Append(" -nohgap");
        cmd.Append(" -maxdiv=").Append(maxDiv.ToString(CultureInfo.InvariantCulture));

        // the clustalw process (ajSysExecS: its output goes straight to the streams of the program, its exit status is not looked at)
        ClustalWExecution run;
        try
        {
            // the files the command line names: the name of the working directory is "./name", /dev/null is an empty file
            var visible = new Dictionary<string, string>(work, StringComparer.Ordinal);
            foreach (string? named in new[] { pairwiseFile, matrixFile, dendFile })
            {
                if (named is null)
                    continue;
                if (named == "/dev/null")
                    visible[named] = "";
                else if (named.StartsWith("./", StringComparison.Ordinal) && work.TryGetValue(named[2..], out string? text))
                    visible[named] = text;
                else if (!visible.ContainsKey(named) && EmbossSeqall.DirectoryRead(files, named) is not null)
                    visible[named] = "";                                                            // a directory: clustalw opens it and reads nothing
            }

            run = ClustalWProgram.Execute(SplitCommandLine(cmd.ToString()), visible, env.RunDate);
        }
        catch (NotSupportedException e)
        {
            throw new InvalidOperationException("clustalw has no defined result on this input: " + e.Message, e);
        }
        catch (ArgumentException e) when (e.ParamName == "files" && e.Message.Contains("ClustalW reads past the row", StringComparison.Ordinal))
        {
            throw new InvalidOperationException("clustalw dies while it reads the matrix file (a row with too few values): " + e.Message, e);
        }

        foreach (var (k, v) in run.Files)
            work[k] = v;
        int preMessages = ctx.Messages.Count;
        string seqStdout = "";
        EmbossSeqretOutput? seqToStderr = null;
        var outFiles = new Dictionary<string, string>(StringComparer.Ordinal);
        bool alignmentRead = false;
        if (!onlyDend)
        {
            // msf::B
            // ajSeqsetRead of the USA msf::B: a file that is not there is reported by the library (Failed to open filename), a file that holds no sequence is not
            var set = EmbossSeqset.Read("emma", "msf::" + tmpAln, work, EmbossSequenceQualifiers.None, ctx, "gapany");
            if (set is null || set.Seqs.Count == 0)
                ctx.Messages.RemoveAll(m => m == $"Error: Unable to read sequence 'msf::{tmpAln}'");
            if (set is not null && set.Seqs.Count > 0)
            {
                alignmentRead = true;
                stream.WriteSet(set.Seqs);
                var closed = stream.Close();
                if (closed.SequenceFileName is "stderr" or "/dev/stderr")
                    seqToStderr = closed;                                        // the alignment goes to the error stream, in the order of the messages
                var res = EmbossRunResults.From(closed);
                seqStdout = res.Stdout;
                foreach (var (k, v) in res.Files)
                    outFiles[k] = v;
            }
            else
            {
                ctx.Messages.Add("Problem writing out EMBOSS alignment file");
                ctx.Messages.Add($"Error: File 'msf::{tmpAln}' remove failed, error:2 'No such file or directory'");           // the USA prefix is still on the name when the file is removed
            }
        }

        var tree = new StringBuilder();
        if (tmpTree is not null && work.TryGetValue(tmpTree, out string? treeText))
        {
            foreach (string line in ReadLines(treeText))
                tree.Append(line).Append('\n');
            work.Remove(tmpTree);
        }

        work.Remove(tmpIn);
        if (!onlyDend && alignmentRead)
            work.Remove(tmpAln);
        // the dendrogram: the standard streams of the program (the file names stdout and stderr, and their devices), the null device or a file
        string stdout = run.Stdout + seqStdout + (dendOut is "stdout" or "/dev/stdout" ? tree.ToString() : "");
        string treeToStderr = dendOut is "stderr" or "/dev/stderr" ? tree.ToString() : "";
        if (IsFile(dendOut))
        {
            // the alignment is written and closed before the dendrogram is copied: a dendrogram in the file of the alignment covers its start
            string key = EmbossSequencePrograms.OutfileKey(dendOut);
            if (outFiles.TryGetValue(key, out string? alignment))
            {
                var shared = new EmbossSharedOutputs();
                int first = shared.Open(dendOut), second = shared.Open(dendOut);
                shared.Write(first, alignment);
                shared.Close(first);
                shared.Write(second, tree.ToString());
                outFiles[key] = shared.Result().Files[key];
            }
            else
            {
                outFiles[key] = tree.ToString();
            }
        }

        foreach (var (k, v) in work)
        {
            if (!files.TryGetValue(k, out string? original) || original != v)
                outFiles.TryAdd(k, v);
        }

        if (IsFile(seqFile))
            outFiles.TryAdd(EmbossSequencePrograms.OutfileKey(seqFile!), "");
        string tail = seqToStderr is null ? EmbossRunResult.Join(ctx.Messages.Skip(preMessages)) : EmbossRunResults.InterleaveStderr(seqToStderr, preMessages);
        string stderr = EmbossRunResult.Join(ctx.Messages.Take(preMessages)) + run.Stderr + tail + treeToStderr;
        return new EmbossRunResult(stdout, stderr, 0, outFiles);
    }

    // a sequence output file of the work directory (not the standard streams or the null device)
    private static bool IsFile(string? path) => path is not (null or "stdout" or "stderr" or "/dev/null" or "/dev/stdout" or "/dev/stderr");

    // the path of the main output of a sequence output
    private static string SeqoutPath(EmbossOutseqOptions o)
    {
        string name = o.OutSeq;
        var m = Regex.Match(name, "^([A-Za-z0-9-]*)::?(.*)$", RegexOptions.CultureInvariant | RegexOptions.Singleline);
        if (m.Success)
            name = m.Groups[2].Value;
        return name == "stdout" ? name : EmbossOutPath.Combine(EmbossOutPath.FixDirectory(o.Directory), name);
    }

    // ajReadlineTrim: the lines of a text without their line ends (a last line without one is a line as well)
    private static IEnumerable<string> ReadLines(string text)
    {
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos);
            string line = nl < 0 ? text[pos..] : text[pos..nl];
            pos = nl < 0 ? text.Length : nl + 1;
            yield return line.TrimEnd('\r');
        }
    }

    // a program that stops early leaves what it opened: the output files (empty) and the temporary file of the sequences
    private static EmbossRunResult Opened(EmbossRunResult died, Dictionary<string, string> work, IReadOnlyDictionary<string, string> files, string? seqFile, string dendOut)
    {
        var outFiles = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (k, v) in work)
        {
            if (!files.TryGetValue(k, out string? original) || original != v)
                outFiles[k] = v;
        }

        if (IsFile(seqFile))
            outFiles.TryAdd(EmbossSequencePrograms.OutfileKey(seqFile!), "");
        if (IsFile(dendOut))
            outFiles.TryAdd(EmbossSequencePrograms.OutfileKey(dendOut), "");
        return died with { Files = outFiles };
    }
}
