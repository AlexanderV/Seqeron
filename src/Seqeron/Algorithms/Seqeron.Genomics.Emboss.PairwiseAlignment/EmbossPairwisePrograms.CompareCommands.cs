// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms;

public static partial class EmbossPairwisePrograms
{
    // B09 WP112r4 (R15-12r4): the comparison programs megamerger, diffseq, distmat, est2genome and dotmatcher from their command line. Every program reads its ACD items in the order of its .acd file, trims the
    // sequences (ajSeqTrim) and calls the core of the library API (the same code as the public text API); the output files are opened as the items of the ACD open them.

    // the text of a report file and the result of a sequence output, together: the report goes to its file (or stream) in the order of the run, the sequence output has closed its own
    private static EmbossRunResult ReportAndSequences(EmbossFeatureReadContext ctx, string reportFile, string report, EmbossRunResult sequences, string sequenceFile)
    {
        var log = new OutLog(ctx);
        log.Add(0, report);
        var reported = EmbossProgramBase.LogResult(ctx, [reportFile], log, new EmbossSeqretOutput("", "", 0, []));
        var files = new Dictionary<string, string>(sequences.Files);
        foreach (var (name, text) in reported.Files)
            files[name] = text;
        string stdout = reported.Stdout + sequences.Stdout;
        if (EmbossSharedOutputs.SameTarget(reportFile, sequenceFile))
        {
            // two streams on one file: the report is written during the merge, the sequence at the end; the sequence output is closed first
            var shared = new EmbossSharedOutputs();
            int first = shared.Open(reportFile), second = shared.Open(sequenceFile);
            shared.Write(first, report);
            shared.Write(second, EmbossProgramBase.FileKey(sequenceFile) is { } key ? sequences.Files.GetValueOrDefault(key, "") : sequences.Stdout);
            if (second != first)
                shared.Close(second);
            var (together, written) = shared.Result();
            foreach (var (name, content) in written)
                files[name] = content;
            if (together.Length > 0)
                stdout = together;
        }

        // the sequence output on the error stream follows the messages (and the report text) printed so far
        string messages = EmbossRunResult.Join(ctx.Messages);
        string seqErr = sequences.Stderr.StartsWith(messages, StringComparison.Ordinal) ? sequences.Stderr[messages.Length..] : sequences.Stderr;
        return new EmbossRunResult(stdout, reported.Stderr + seqErr, reported.ExitCode, files);
    }

    /// <summary>
    /// <c>megamerger</c> (<c>emboss/megamerger.c</c>) from its command line: the ACD items in the order of <c>megamerger.acd</c> (<c>-asequence</c>, <c>-bsequence</c>, <c>-wordsize</c>, <c>-prefer</c>, the merged sequence <c>-outseq</c>,
    /// the report <c>-outfile</c>), then the program: both sequences are trimmed (<c>ajSeqTrim</c>), the word table of the first sequence is built (none: <c>ajFatal "No match found"</c>), the minimal match set is merged
    /// (<see cref="MegaMerge(string, string, int, bool, string, string, CancellationToken)"/>) and the merged sequence (named as the first sequence) and the report are written.
    /// </summary>
    internal static EmbossRunResult MegamergerCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("megamerger");
        var allA = EmbossProgramBase.Open("megamerger", a, files, ctx, "dna", "asequence", single: true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seqA = allA.Next()!;
        var allB = EmbossProgramBase.Open("megamerger", a, files, ctx, "dna", "bsequence", single: true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seqB = allB.Next()!;
        int wordsize;
        bool prefer;
        EmbossOutseqOptions outOptions;
        string outfile;
        EmbossSeqoutStream stream;
        try
        {
            wordsize = a.IntClamped("wordsize", 20, 2, int.MaxValue, ctx);
            prefer = a.Bool("prefer", false);
            outOptions = a.Seqout("outseq", seqA.Name, a.Raw("asequence") ?? "") with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
            stream = new EmbossSeqoutStream("megamerger", ctx, outOptions, null);
            if (stream.OpenFailed)
                return EmbossRunResults.From(stream.DiedOutput());
            try
            {
                outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(seqA.Name, a.Raw("asequence") ?? "") + ".megamerger", files);
            }
            catch (EmbossAcdDieException e)
            {
                var died = EmbossProgramBase.Died(ctx, e);
                return died with { Files = EmbossProgramBase.OpenedFiles(stream.MainPath) };
            }
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        EmbossSeqRange.Trim(seqA);
        EmbossSeqRange.Trim(seqB);
        MegaMergeResult merged;
        try
        {
            merged = MegaMerge(seqA.SeqText, seqB.SeqText, wordsize, prefer, seqA.Name, seqB.Name, CancellationToken.None);
        }
        catch (ArgumentException)
        {
            // embWordGetTable: the first sequence has no word table: ajFatal("No match found")
            var fatal = EmbossProgramBase.Fatal(ctx, "\n   EMBOSS An error in megamerger.c at line 71:\nNo match found\n");
            return fatal with { Files = EmbossProgramBase.OpenedFiles(outfile, stream.MainPath) };
        }

        // embWordBuildMatchTable: a second sequence shorter than the word is a warning of the library and no match
        if (seqB.SeqText.Length < wordsize)
            ctx.Warn($"ERROR: Sequence {UsaOf(seqB)} length {seqB.SeqText.Length.ToString(CultureInfo.InvariantCulture)} less than word length {wordsize.ToString(CultureInfo.InvariantCulture)}");
        if (merged.MergedSequence.Length == 0 && merged.Report.Length == 0)
        {
            var empty = EmbossRunResults.From(stream.Close());
            return ReportAndSequences(ctx, outfile, "", empty, stream.MainPath);
        }

        // the merged sequence is a copy of the first sequence with the merged residues (ajSeqNewSeq, ajSeqAssignSeqS)
        EmbossProgramBase.AssignSeq(seqA, merged.MergedSequence);
        stream.Write(seqA);
        var written = EmbossRunResults.From(stream.Close());
        return ReportAndSequences(ctx, outfile, merged.Report, written, stream.MainPath);
    }

    // the feature table of a sequence as the diffseq of the library reads it (ajSeqSetNuc / ajSeqSetProt, then the table cut with the sequence, then ajSeqGetFeatCopy)
    private static EmbossDiffseqPrograms.DiffseqSide DiffseqSideOf(EmbossSeq s, bool nucleotide)
    {
        var table = s.Fttable;
        if (table is not null)
        {
            if (s.Formatstr != "embl")
                table.SetType(nucleotide ? "N" : "P");
            table = table.NewFtable();
        }

        return new EmbossDiffseqPrograms.DiffseqSide(s.Name, UsaOf(s), s.Acc, s.Desc, s.SeqText, s.Offset, s.Reversed, table, nucleotide);
    }

    /// <summary>
    /// <c>diffseq</c> (<c>emboss/diffseq.c</c>) from its command line: the ACD items in the order of <c>diffseq.acd</c> (<c>-asequence</c> and <c>-bsequence</c> with their features, <c>-wordsize</c>, <c>-globaldifferences</c>, the report <c>-outfile</c>
    /// (default format <c>diffseq</c>, seven tags), the feature outputs <c>-aoutfeat</c> and <c>-boutfeat</c> named <c>NAME.diffgff</c>), then the program: both sequences are trimmed and compared (<see cref="EmbossDiffseqPrograms"/>: the one core of the library API).
    /// </summary>
    internal static EmbossRunResult DiffseqCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("diffseq");
        ctx.InputType ??= "any";
        var allA = EmbossProgramBase.Open("diffseq", a, files, ctx, "any", "asequence", single: true, features: true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seqA = allA.Next()!;
        bool protein = EmbossSeqType.IsProt(seqA.Type, seqA.SeqText);
        var allB = EmbossProgramBase.Open("diffseq", a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence", single: true, features: true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seqB = allB.Next()!;
        int wordsize;
        bool global;
        EmbossReportArgs.Opened? report = null;
        EmbossFeatout? out1 = null, out2 = null;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        Dictionary<string, string> Opened()
        {
            var opened = new Dictionary<string, string>();
            foreach (string file in new[] { report?.File ?? "stdout", out1?.File ?? "stdout", out2?.File ?? "stdout" })
                if (EmbossProgramBase.FileKey(file) is { } key)
                    opened[key] = "";
            return opened;
        }

        try
        {
            wordsize = a.IntClamped("wordsize", 10, 2, int.MaxValue, ctx);
            global = a.Bool("globaldifferences", false);
            report = EmbossReportArgs.Open(a, ctx, "outfile", "diffseq", "diffseq", EmbossDiffseqPrograms.Tags, 3, "", a.Raw("outfile"), EmbossOutPath.DefaultBaseName(seqA.Name, a.Raw("asequence") ?? ""), date, files);
            if (report is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            string saved = EmbossOutPath.DefaultBaseName("", a.Raw("asequence") ?? "");
            out1 = EmbossFeatout.Open(a, ctx, "aoutfeat", "diffseq", saved, files, date, defaultUfo: seqA.Name + ".diffgff");
            if (out1 is null)
                return EmbossProgramBase.Died(ctx, "aoutfeat") with { Files = Opened() };
            out2 = EmbossFeatout.Open(a, ctx, "boutfeat", "diffseq", saved, files, date, defaultUfo: seqB.Name + ".diffgff");
            if (out2 is null)
                return EmbossProgramBase.Died(ctx, "boutfeat") with { Files = Opened() };
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e) with { Files = Opened() };
        }

        EmbossSeqRange.Trim(seqA);
        EmbossSeqRange.Trim(seqB);
        var side1 = DiffseqSideOf(seqA, !protein);
        var side2 = DiffseqSideOf(seqB, !protein);
        var rq = EmbossReportArgs.Qualifiers(a, "outfile");
        // embWordBuildMatchTable: a second sequence shorter than the word is a warning of the library and no match (the word table of the first one is made: a first sequence shorter than the word has none, without a message)
        if (seqA.SeqText.Length >= wordsize && seqB.SeqText.Length < wordsize)
            ctx.Warn($"ERROR: Sequence {UsaOf(seqB)} length {seqB.SeqText.Length.ToString(CultureInfo.InvariantCulture)} less than word length {wordsize.ToString(CultureInfo.InvariantCulture)}");
        var c = EmbossDiffseqPrograms.Compute(side1, side2, wordsize, global, rq.ShowUsa, out1.Index, out2.Index, date, CancellationToken.None);
        if (c.Result is null)
        {
            out1.Close();
            out2.Close();
        }
        else
        {
            // ajFeattableWrite of both tables: a format that cannot write the table is an error of the writer
            if (c.FeatureText1 is null)
                out1.NotSupported(protein);
            else
                out1.Written();
            if (c.FeatureText2 is null)
                out2.NotSupported(protein);
            else
                out2.Written();
        }

        var options = report.Options with
        {
            Header = c.Header,
            Tail = c.Tail,
            FeatureLeftover = c.FeatureLeftover,
            TotalSequences = 2,
            TotalLength = side1.Residues.Length + side2.Residues.Length,
            AdditionalFiles = [new(out1.File, "Feature file for first sequence"), new(out2.File, "Feature file for second sequence")],
        };
        int before = ctx.Messages.Count;
        string text = EmbossReportArgs.Write(report with { Options = options }, [EmbossDiffseqPrograms.ReportTable(c, side1, options.Tags)], ctx, 2, side1.Residues.Length + side2.Residues.Length);
        // the feature files are written before the report
        string t1 = c.FeatureText1 ?? "", t2 = c.FeatureText2 ?? "";
        var more = new Dictionary<string, string>();
        var stdout = new StringBuilder();
        var stderrText = new StringBuilder();
        void Put(string file, string t)
        {
            if (file is "stdout" or "/dev/stdout")
                stdout.Append(t);
            else if (file == "stderr")
                stderrText.Append(t);
            else if (EmbossProgramBase.FileKey(file) is { } key)
                more[key] = more.GetValueOrDefault(key, "") + t;
        }

        Put(out1.File, t1);
        Put(out2.File, t2);

        var result = EmbossReportArgs.Result(ctx, report.File, text, more);
        string? together = null;
        if (EmbossSharedOutputs.AnyShared(report.File, out1.File, out2.File))
        {
            // outputs that name one file: the feature tables are written first, then the report, which is closed before the feature files
            var shared = new EmbossSharedOutputs();
            int main = shared.Open(report.File), first = shared.Open(out1.File), second = shared.Open(out2.File);
            shared.Write(first, t1);
            shared.Write(second, t2);
            shared.Write(main, text);
            if (main != first && main != second)
                shared.Close(main);
            result = shared.Apply(result);
            together = result.Stdout;
        }

        // the files are closed (ajFeattabOutDel) after the report: their warnings follow the report
        int closed = ctx.Messages.Count;
        out1.Close();
        out2.Close();
        string stderr = result.Stderr;
        if (stderrText.Length > 0)
        {
            int at = EmbossRunResult.Join(ctx.Messages.Take(before)).Length;
            stderr = stderr[..at] + stderrText + stderr[at..];
        }

        stderr += EmbossRunResult.Join(ctx.Messages.Skip(closed));
        result = result with { Stderr = stderr };
        return together is not null || stdout.Length == 0 ? result : result with { Stdout = stdout + result.Stdout };
    }

    /// <summary>
    /// <c>est2genome</c> (<c>emboss/est2genome.c</c>) from its command line: the ACD items in the order of <c>est2genome.acd</c> (<c>-estsequence</c> (a stream), <c>-genomesequence</c>, the scores and penalties, <c>-reverse</c>, <c>-usesplice</c>, <c>-mode</c>, <c>-best</c>,
    /// <c>-space</c>, <c>-shuffle</c>, <c>-seed</c>, <c>-outfile</c>, <c>-align</c>, <c>-width</c>), then the program (<see cref="EmbossEst2genomePrograms"/>: the one core of the library API).
    /// </summary>
    internal static EmbossRunResult Est2genomeCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("est2genome");
        var all = EmbossProgramBase.Open("est2genome", a, files, ctx, "dna", "estsequence");
        if (all is null)
            return EmbossProgramBase.Died(ctx, "estsequence");
        var allG = EmbossProgramBase.Open("est2genome", a, files, ctx, "dna", "genomesequence", single: true);
        if (allG is null)
            return EmbossProgramBase.Died(ctx, "genomesequence");
        var genome = allG.Next()!;
        EmbossEst2genomePrograms.Parameters p;
        string outfile;
        try
        {
            int match = a.Int("match", 1), mismatch = a.Int("mismatch", 1), gappenalty = a.Int("gappenalty", 2), intronpenalty = a.Int("intronpenalty", 40), splicepenalty = a.Int("splicepenalty", 20), minscore = a.Int("minscore", 30);
            bool reverse = a.Bool("reverse", false), usesplice = a.Bool("usesplice", true);
            string mode = a.List("mode", "both", "both:Both strands; forward:Forward strand only; reverse:Reverse strand only", 1, 1)[0];
            bool best = a.Bool("best", true);
            float space = a.Float("space", 10.0f);
            int shuffle = a.Int("shuffle", 0);
            _ = a.Int("seed", 20825);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("estsequence") ?? "") + ".est2genome", files);
            bool align = a.Bool("align", false);
            int width = a.Int("width", 50);
            p = new EmbossEst2genomePrograms.Parameters(match, mismatch, gappenalty, intronpenalty, splicepenalty, minscore, reverse, usesplice, mode, best, space, shuffle, align, width);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (p.Align && p.Width <= 0)
            throw new InvalidOperationException("est2genome -align with a width of 0 or less never ends (the alignment loop adds the width): the reference program has no defined result.");
        EmbossSeqRange.Trim(genome);
        var log = new OutLog(ctx);
        a.OutputWritten(outfile, () => log.Written(0));
        IEnumerable<EmbossEst2genomePrograms.Est> Stream()
        {
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var est))
            {
                EmbossSeqRange.Trim(est);
                yield return new EmbossEst2genomePrograms.Est(est.Name, est.Desc, est.SeqText, est.Offset, est.Offend);
            }
        }

        EmbossEst2genomePrograms.Core(p, genome.Name, genome.SeqText, genome.Offset, Stream(), ctx.Warn, text => log.Add(0, text));
        return ComposeOutputs(ctx, [outfile], log);
    }

    /// <summary>
    /// <c>distmat</c> (<c>emboss/distmat.c</c>) from its command line: the ACD items in the order of <c>distmat.acd</c> (<c>-sequence</c> (an aligned set of at least two sequences), <c>-nucmethod</c>, <c>-protmethod</c>, <c>-ambiguous</c>, <c>-gapweight</c>, <c>-position</c>,
    /// <c>-calculatea</c>, <c>-parametera</c>, <c>-outfile</c>), then the program: the codon position is checked (<c>ajFatal</c> "Choose base positions 1, 2, 3, 12, or 123"), then the number of sequences ("Insufficient sequences"), the matrix is calculated
    /// (<see cref="EmbossAlignmentStatistics.CalculateDistanceMatrix(IReadOnlyList{string}, MsaDistanceOptions)"/>: the one core of the library API) and written (<see cref="EmbossAlignmentStatistics.DistanceMatrixFile"/>).
    /// A combination the reference program leaves undefined (reads beyond a buffer, never ends) is refused with <see cref="InvalidOperationException"/>.
    /// </summary>
    internal static EmbossRunResult DistmatCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("distmat");
        ctx.InputType ??= "gapany";
        var set = EmbossSeqset.Read("distmat", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", aligned: true);
        if (set is null)
            return EmbossProgramBase.Died(ctx, "sequence");
        a.RecordSet("sequence", set);
        string nucMethod, protMethod;
        bool ambiguous, calculateA;
        float gapWeight, parameterA;
        int position;
        string outfile;
        try
        {
            nucMethod = a.List("nucmethod", "0", "0:Uncorrected; 1:Jukes-Cantor; 2:Kimura; 3:Tamura; 4:Tajima-Nei; 5:Jin-Nei Gamma", 1, 1)[0];
            protMethod = a.List("protmethod", "0", "0:Uncorrected; 1:Jukes-Cantor; 2:Kimura Protein;", 1, 1)[0];
            ambiguous = a.Bool("ambiguous", false);
            gapWeight = a.Float("gapweight", 0f);
            position = a.Int("position", 123);
            calculateA = a.Bool("calculatea", false);
            parameterA = a.Float("parametera", 1.0f);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName("", set.Usa) + ".distmat", files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var opened = outfile == "stdout" ? new Dictionary<string, string>() : new Dictionary<string, string> { [outfile] = "" };
        bool nuc = set.IsNuc;
        if (!nuc && !set.IsProt)
            return ComposeOutputs(ctx, [outfile], new OutLog(ctx));                  // neither nucleic nor protein: embExit() without a word
        if (!(position >= 1 && position <= 3 && nuc) && position != 123 && position != 12)
            return EmbossProgramBase.Fatal(ctx, "\n   EMBOSS An error in distmat.c at line 150:\nChoose base positions 1, 2, 3, 12, or 123") with { Files = opened };
        int nseqs = set.Seqs.Count;
        if (nseqs < 2)
            return EmbossProgramBase.Fatal(ctx, $"\n   EMBOSS An error in distmat.c at line 156:\nInsufficient sequences ({nseqs}) to create a matrix") with { Files = opened };
        int method = int.Parse(nuc ? nucMethod : protMethod, CultureInfo.InvariantCulture);
        var options = new MsaDistanceOptions
        {
            Method = (MsaDistanceMethod)method,
            ResidueType = nuc ? ConsensusResidueType.Nucleotide : ConsensusResidueType.Protein,
            GapWeight = gapWeight,
            Ambiguous = ambiguous,
            Position = position,
            CalculateA = calculateA,
            ParameterA = parameterA,
        };
        double[,] distances;
        try
        {
            distances = EmbossAlignmentStatistics.CalculateDistanceMatrix(set.Seqs.Select(s => s.SeqText).ToList(), options);
        }
        catch (NotSupportedException e)
        {
            throw new InvalidOperationException("distmat: " + e.Message, e);
        }

        var log = new OutLog(ctx);
        log.Add(0, EmbossAlignmentStatistics.DistanceMatrixFile(set.Seqs.Select(s => s.Name).ToList(), distances, method, options, nuc));
        return ComposeOutputs(ctx, [outfile], log);
    }

    // the tick gaps of the x axis of dotmatcher (the array acceptableticksx[]) and of the y axis (acceptableticks[])
    private static readonly uint[] DotmatcherTicksX = [1, 10, 50, 100, 500, 1000, 1500, 10000, 500000, 1000000, 5000000];
    private static readonly uint[] DotmatcherTicksY = [1, 10, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 15000, 500000, 1000000, 5000000];

    // the first index of the table whose entry times the 10 ticks is not below the length (the loop `while(table[i]*numbofticks < len) i++`: an unsigned product against an unsigned length)
    private static int DotmatcherTick(uint[] table, uint length)
    {
        int i = 0;
        while (unchecked(table[i] * 10u) < length)
        {
            i++;
            if (i >= table.Length)
                throw new InvalidOperationException("The loop that chooses the tick gap of dotmatcher runs past the end of its table (a sequence of more than 50 million residues): the reference program reads behind the array, so there is no defined result to equal.");
        }

        return i;
    }

    /// <summary>
    /// <c>dotmatcher</c> (<c>emboss/dotmatcher.c</c>) from its command line: the ACD items in the order of <c>dotmatcher.acd</c> (<c>-asequence</c>, <c>-bsequence</c> (nucleic when the first is), <c>-matrixfile</c>, <c>-windowsize</c>, <c>-threshold</c>, <c>-stretch</c>,
    /// the graphs <c>-graph</c> and <c>-xygraph</c>), then the program: the plot (<see cref="DotMatcher"/>: the one core of the library API, scanned over the whole length of the cut text) is drawn as lines of the graph (the data and null devices;
    /// a device that draws with plplot is refused with <see cref="InvalidOperationException"/>), in a box with ticks unless <c>-stretch</c> draws it on the non-proportional axes of the XY graph.
    /// </summary>
    internal static EmbossRunResult DotmatcherCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("dotmatcher");
        var allA = EmbossProgramBase.Open("dotmatcher", a, files, ctx, "any", "asequence", single: true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seq2 = allA.Next()!;
        bool protein = EmbossSeqType.IsProt(seq2.Type, seq2.SeqText);
        var allB = EmbossProgramBase.Open("dotmatcher", a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence", single: true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seq1 = allB.Next()!;
        SubstitutionMatrix matrix;
        int windowsize, ithresh;
        bool stretch;
        EmbossGraphDraw? graph;
        EmbossGraphXy? xygraph;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            string matrixName = a.Raw("matrixfile") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            if (matrixName.Length == 0)
            {
                ctx.Error("Matrix is required");
                throw a.Die("matrixfile");
            }

            var read = ReadMatrix(matrixName, files, ctx, real: false, out var fatal);
            if (fatal is not null)
                return fatal;
            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("matrixfile");
            }

            matrix = read.ToSubstitutionMatrix();
            windowsize = a.IntClamped("windowsize", 10, 3, int.MaxValue, ctx);
            ithresh = a.IntClamped("threshold", 23, 0, int.MaxValue, ctx);
            stretch = a.Bool("stretch", false);
            string usas = $"{UsaOf(seq2)} vs {UsaOf(seq1)}";
            graph = EmbossGraphArgs.OpenDraw(a, ctx, "dotmatcher", "graph", "", "Dotmatcher: " + usas, seq2.Name, seq1.Name, files);
            if (graph is null)
                return EmbossProgramBase.Died(ctx, "graph");
            xygraph = EmbossGraphArgs.Open(a, ctx, "dotmatcher", "xygraph", "", 1, EmbossOutPath.DefaultBaseName(seq2.Name, a.Raw("asequence") ?? ""), files, "Dotmatcher: " + usas, seq1.Name);
            if (xygraph is null)
                return EmbossProgramBase.Died(ctx, "xygraph");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        int b1 = EmbossSeqRange.GetBegin(seq1), b2 = EmbossSeqRange.GetBegin(seq2);
        int e1 = EmbossSeqRange.GetEnd(seq1), e2 = EmbossSeqRange.GetEnd(seq2);
        string full1 = seq1.SeqText, full2 = seq2.SeqText;
        uint len1 = (uint)full1.Length, len2 = (uint)full2.Length;
        float flen1 = len1, flen2 = len2;
        EmbossSeqRange.Trim(seq1);
        EmbossSeqRange.Trim(seq2);
        float thresh = ithresh;
        float max = len2 > flen1 ? len2 : flen1;
        float xmargin = max * 0.15f, ymargin = xmargin;
        string subtitle = $"(windowsize = {windowsize.ToString(CultureInfo.InvariantCulture)}, threshold = {CFormat.Fixed(thresh, 2)}  {date.ToString("dd/MM/yy", CultureInfo.InvariantCulture)})";
        if (!stretch)
        {
            if (graph.Subtitle.Length <= 1)
                graph.Subtitle = subtitle;
            graph.OpenWin(0.0f - ymargin, (max * 1.35f) + ymargin, 0.0f - xmargin, max + xmargin, ctx, date);
            graph.TextAtmid(flen1 * 0.5f, 0.0f - (xmargin / 2.0f), graph.Xaxis ?? "");
            graph.TextAtlineJustify(0.0f - (xmargin * 0.75f), flen2 * 0.5f, 0.0f - (xmargin * 0.75f), flen1, graph.Yaxis ?? "");
            graph.SetCharscale(0.5f);
        }

        // the scan covers the whole length of each sequence over the cut text
        var segments = DotMatcher.Plot(DotMatcher.ScannedText(full2, seq2.SeqText), DotMatcher.ScannedText(full1, seq1.SeqText), windowsize, ithresh, matrix);
        if (!stretch)
        {
            // every segment is drawn at once: the x axis is the second sequence (the C variables i / k: starti = Start2 - 1, startj = Start1 - 1)
            foreach (var s in segments)
                graph.Line((float)s.Start2, (float)s.Start1, (float)s.End2, (float)s.End1);
            graph.Rect(0.0, 0.0, flen1, flen2);
            int i = DotmatcherTick(DotmatcherTicksX, len1);
            float tickgap = DotmatcherTicksX[i <= 13 ? i : 10];
            float ticklen = xmargin * 0.1f;
            float onefifth = xmargin * 0.2f;
            if (len2 / len1 > 10)
            {
                graph.Line(0.0f, 0.0f, 0.0f, 0.0f - ticklen);
                graph.TextAtmid(0.0f, 0.0f - onefifth, (b1 - 1).ToString(CultureInfo.InvariantCulture));
                graph.Line(flen1, 0.0f, flen1, 0.0f - ticklen);
                graph.TextAtmid(flen1, 0.0f - onefifth, unchecked(len1 + (uint)b1 - 1).ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                for (float k2 = 0.0f; k2 < len1; k2 += tickgap)
                {
                    graph.Line(k2, 0.0f, k2, 0.0f - ticklen);
                    graph.TextAtmid(k2, 0.0f - onefifth, ((int)k2 + b1 - 1).ToString(CultureInfo.InvariantCulture));
                }
            }

            i = DotmatcherTick(DotmatcherTicksY, len2);
            tickgap = DotmatcherTicksY[i];
            ticklen = ymargin * 0.01f;
            onefifth = ymargin * 0.02f;
            if (len1 / len2 > 10)
            {
                graph.Line(0.0f, 0.0f, 0.0f - ticklen, 0.0f);
                graph.TextAtend(0.0f - onefifth, 0.0f, (b2 - 1).ToString(CultureInfo.InvariantCulture));
                graph.Line(0.0f, flen2, 0.0f - ticklen, flen2);
                graph.TextAtend(0.0f - onefifth, flen2, unchecked(len2 + (uint)b2 - 1).ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                for (float k2 = 0.0f; k2 < len2; k2 += tickgap)
                {
                    graph.Line(0.0f, k2, 0.0f - ticklen, k2);
                    graph.TextAtend(0.0f - onefifth, k2, ((int)k2 + b2 - 1).ToString(CultureInfo.InvariantCulture));
                }
            }

            graph.Close();
            return new EmbossRunResult(graph.Stdout, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>(graph.Files));
        }

        var gdata = new EmbossGraphData { Type = "2D Plot Float", Title = subtitle, X = [b1], Y = [b2], MinX = b1, MaxX = e1, MinY = b2, MaxY = e2 };
        gdata.SetTruescale(b1, e1, b2, e2);
        xygraph.Xaxis = seq1.Name;
        xygraph.Yaxis = seq2.Name;
        // ajListPush puts every line in front of the earlier ones: the graph lists them in the reverse order of the scan
        foreach (var s in segments.Reverse())
            xygraph.AddLine(s.Start2 + (float)b1 - 1, s.Start1 + (float)b2 - 1, s.End2 + (float)b1 - 1, s.End1 + (float)b2 - 1, 0);
        xygraph.Replace(gdata);
        xygraph.Display(ctx);
        string stdout = xygraph.Close();
        return new EmbossRunResult(stdout, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>(xygraph.Files));
    }
}
