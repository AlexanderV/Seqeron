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
    // B09 WP112r2 (R15-12r3): the pairwise aligners from their command line. Every program reads its ACD items in the order of its .acd file (the sequences first: the first one decides acdprotein, the type of the second), trims
    // the sequences (ajSeqTrim) and calls the aligner of the library; the report is written by the alignment writer of the SequenceFormats assembly.

    // the matrix item (datafile): a matrix of the library or a file; null when the program died (result)
    private static SubstitutionMatrix? ReadAlignerMatrix(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext ctx, bool protein, bool real, out IEmbossScoring? scoring, out EmbossRunResult? died)
    {
        scoring = null;
        died = null;
        try
        {
            string matrixName = a.Raw("datafile") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            var read = ReadMatrix(matrixName, files, ctx, real, out var fatal);
            if (fatal is not null)
            {
                died = fatal;
                return null;
            }

            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("datafile");
            }

            var (m, s) = WriterMatrix(read);
            scoring = s;
            return m;
        }
        catch (EmbossAcdDieException e)
        {
            died = EmbossProgramBase.Died(ctx, e);
            return null;
        }
    }

    private static EmbossSequenceView ViewOf(EmbossSeq s) => new(s.SeqText, s.Offset, s.Offend, s.Reversed, s.SeqText, 0, 0, EmbossSeqType.IsNuc(s.Type, s.SeqText), true);

    // EmbossPairAlignment.From + what the reader knows of the sequences: accession, description, USA
    // (stretcher and matcher build the sequences of the alignment with ajSeqNewRangeC and give them only a name and a USA: no accession, no description)
    private static EmbossPairAlignment RunnerPair(AlignmentResult r, EmbossSeq first, EmbossSeq second, bool keepDescription = true)
    {
        var pair = EmbossPairAlignment.From(r, first.Name, ViewOf(first), second.Name, ViewOf(second));
        return pair with
        {
            First = pair.First with { Accession = keepDescription ? first.Acc : "", Description = keepDescription ? first.Desc : "", Usa = UsaOf(first) },
            Second = pair.Second with { Accession = keepDescription ? second.Acc : "", Description = keepDescription ? second.Desc : "", Usa = UsaOf(second) },
        };
    }

    // the output of the alignment with the flags of the program (integer scores of stretcher / matcher, the default of -aglobal)
    // (the penalties of the header are the ones the program rounded: ajRoundFloat after the ACD)
    private static EmbossAlignmentWriter AlignerWriter(EmbossAcdArgs a, EmbossAlignArgs.Opened align, string program, float? gapopen = null, float? gapextend = null)
    {
        var lib = AlignOptions(program, null, null, null);
        var options = align.Options with
        {
            GapPenalty = align.Options.GapPenalty is not null && gapopen is { } go ? go : align.Options.GapPenalty,
            ExtendPenalty = align.Options.ExtendPenalty is not null && gapextend is { } ge ? ge : align.Options.ExtendPenalty,
            Global = a.BoolAssoc("outfile", "aglobal") ?? lib.Global,
            IntegerScores = lib.IntegerScores,
            IntegerMatrix = lib.IntegerMatrix,
            StatisticsSetByProgram = lib.StatisticsSetByProgram,
            RefSeq = lib.RefSeq,
        };
        return new EmbossAlignmentWriter(align.Format, options);
    }

    // the outputs of the run in the order the program wrote them (output 0 = the alignment, 1 = the error file) and the messages printed between
    private static EmbossRunResult ComposeOutputs(EmbossFeatureReadContext ctx, string[] dest, OutLog log) =>
        EmbossProgramBase.LogResult(ctx, dest, log, new EmbossSeqretOutput("", "", 0, []));

    // the single first sequence (asequence of needle / water / stretcher / matcher) and the type the second one has
    private static EmbossSeq? OpenFirst(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext ctx, out EmbossRunResult? died)
    {
        died = null;
        ctx.InputType ??= "any";
        var allA = EmbossProgramBase.Open(program, a, files, ctx, "any", "asequence", single: true);
        if (allA is null)
        {
            died = EmbossProgramBase.Died(ctx, "asequence");
            return null;
        }

        return allA.Next()!;
    }

    private static string BriefHeader(AlignmentResult r, EmbossSeq a, EmbossSeq b, SubstitutionMatrix matrix) =>
        SimilaritySubHeader(r.AlignedSequence1, r.AlignedSequence2, a.SeqText.Length, b.SeqText.Length, matrix);

    /// <summary><c>needle</c> (<c>emboss/needle.c</c>) from its command line: the global alignment of <c>-asequence</c> with every sequence of <c>-bsequence</c>.</summary>
    internal static EmbossRunResult NeedleCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => GlobalAligners("needle", a, files);

    /// <summary><c>water</c> (<c>emboss/water.c</c>) from its command line: the local alignment of <c>-asequence</c> with every sequence of <c>-bsequence</c>.</summary>
    internal static EmbossRunResult WaterCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => GlobalAligners("water", a, files);

    // needle and water: the same shell (two sequences, a stream of second sequences, the penalties, -brief) and the algorithm of the program
    private static EmbossRunResult GlobalAligners(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        bool needle = program == "needle";
        var ctx = EmbossProgramBase.Context(program);
        var seqA = OpenFirst(program, a, files, ctx, out var died);
        if (seqA is null)
            return died!;
        bool protein = EmbossSeqType.IsProt(seqA.Type, seqA.SeqText);
        var allB = EmbossProgramBase.Open(program, a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence");
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        SubstitutionMatrix? matrix;
        IEmbossScoring? scoring;
        float gapopen, gapextend, endopen = 10f, endextend = 0.5f;
        bool endweight = false, brief;
        EmbossAlignArgs.Opened? align;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            matrix = ReadAlignerMatrix(a, files, ctx, protein, real: true, out scoring, out died);
            if (matrix is null)
                return died!;
            gapopen = a.FloatClamped("gapopen", 10.0f, 0.0f, 100.0f, ctx);
            gapextend = a.FloatClamped("gapextend", 0.5f, 0.0f, 10.0f, ctx);
            if (needle)
            {
                endweight = a.Bool("endweight", false);
                endopen = a.FloatClamped("endopen", 10.0f, 0.0f, 100.0f, ctx);
                endextend = a.FloatClamped("endextend", 0.5f, 0.0f, 10.0f, ctx);
            }

            brief = a.Bool("brief", true);
            align = EmbossAlignArgs.Open(a, ctx, "outfile", program, "srspair", EmbossOutPath.DefaultBaseName(seqA.Name, a.Raw("asequence") ?? ""), date, files, matrix, gapopen, gapextend, scoring: scoring);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        EmbossSeqRange.Trim(seqA);
        gapopen = RoundFloat(gapopen, 8);
        gapextend = RoundFloat(gapextend, 8);
        var writer = AlignerWriter(a, align, program, gapopen, gapextend);
        var log = new OutLog(ctx);
        while (EmbossSeqretPrograms.TryNext(allB, ctx, out var seqB))
        {
            EmbossSeqRange.Trim(seqB);
            var r = needle
                ? NeedleAlignCore(seqA.SeqText, seqB.SeqText, matrix, gapopen, gapextend, endopen, endextend, endweight)
                : WaterAlignCore(seqA.SeqText, seqB.SeqText, matrix, gapopen, gapextend);
            if (r.AlignedSequence1.Length == 0)
                continue;                          // water: no alignment above 0
            var pair = RunnerPair(r, seqA, seqB);
            if (!brief)
                pair = pair with { ExtraSubHeader = BriefHeader(r, seqA, seqB, matrix) };
            writer.Write([pair]);
            log.Add(0, writer.Take());
        }

        writer.Close();
        log.Add(0, writer.Take());
        return ComposeOutputs(ctx, [align.File], log);
    }

    /// <summary><c>stretcher</c> (<c>emboss/stretcher.c</c>) from its command line.</summary>
    internal static EmbossRunResult StretcherCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => LinearAligners("stretcher", a, files);

    /// <summary><c>matcher</c> (<c>emboss/matcher.c</c>) from its command line.</summary>
    internal static EmbossRunResult MatcherCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => LinearAligners("matcher", a, files);

    // stretcher and matcher: two single sequences, an integer matrix, integer penalties
    private static EmbossRunResult LinearAligners(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        bool stretcher = program == "stretcher";
        var ctx = EmbossProgramBase.Context(program);
        var seqA = OpenFirst(program, a, files, ctx, out var died);
        if (seqA is null)
            return died!;
        bool protein = EmbossSeqType.IsProt(seqA.Type, seqA.SeqText);
        var allB = EmbossProgramBase.Open(program, a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence", single: true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seqB = allB.Next()!;
        SubstitutionMatrix? matrix;
        IEmbossScoring? scoring;
        int gapopen, gapextend, alternatives = 1;
        EmbossAlignArgs.Opened? align;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            matrix = ReadAlignerMatrix(a, files, ctx, protein, real: false, out scoring, out died);
            if (matrix is null)
                return died!;
            if (!stretcher)
                alternatives = a.IntClamped("alternatives", 1, 1, int.MaxValue, ctx);
            gapopen = a.IntClamped("gapopen", stretcher ? (protein ? 12 : 16) : (protein ? 14 : 16), 0, int.MaxValue, ctx);
            gapextend = a.IntClamped("gapextend", stretcher ? (protein ? 2 : 4) : 4, 0, int.MaxValue, ctx);
            align = EmbossAlignArgs.Open(a, ctx, "outfile", program, "markx0", EmbossOutPath.DefaultBaseName(seqA.Name, a.Raw("asequence") ?? ""), date, files, matrix, gapopen, gapextend, scoring: scoring);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        EmbossSeqRange.Trim(seqA);
        EmbossSeqRange.Trim(seqB);
        // ajSeqFmtUpper
        string upperA = seqA.SeqText.ToUpperInvariant(), upperB = seqB.SeqText.ToUpperInvariant();
        AssignUpper(seqA, upperA);
        AssignUpper(seqB, upperB);
        var writer = AlignerWriter(a, align, program);
        List<AlignmentResult> list;
        if (stretcher)
        {
            var (result, checkFailed) = StretcherAlignChecked(upperA, upperB, matrix, gapopen, gapextend);
            list = [result];
            if (checkFailed)
                ctx.Warn("stretcher CheckScore failed");
        }
        else
            list = MatcherAlignCore(matrix, upperA, upperB, alternatives, gapopen, gapextend);
        writer.Write([.. list.Select(r => RunnerPair(r, seqA, seqB, keepDescription: false))]);
        writer.Close();
        var log = new OutLog(ctx);
        log.Add(0, writer.Take());
        return ComposeOutputs(ctx, [align.File], log);
    }

    /// <summary><c>needleall</c> (<c>emboss/needleall.c</c>) from its command line: every sequence of <c>-asequence</c> (a set) against every sequence of <c>-bsequence</c>.</summary>
    internal static EmbossRunResult NeedleAllCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("needleall");
        ctx.InputType ??= "any";
        var setA = EmbossSeqset.Read("needleall", a.Raw("asequence") ?? "", files, a.Sequence("asequence"), ctx, "any");
        if (setA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        bool protein = setA.IsProt;
        var allB = EmbossProgramBase.Open("needleall", a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence");
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        SubstitutionMatrix? matrix;
        IEmbossScoring? scoring;
        float gapopen, gapextend, endopen, endextend, minscore;
        bool endweight, brief;
        EmbossAlignArgs.Opened? align;
        string errfile;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            matrix = ReadAlignerMatrix(a, files, ctx, protein, real: true, out scoring, out var died);
            if (matrix is null)
                return died!;
            gapopen = a.FloatClamped("gapopen", 10.0f, 0.0f, 100.0f, ctx);
            gapextend = a.FloatClamped("gapextend", 0.5f, 0.0f, 10.0f, ctx);
            endweight = a.Bool("endweight", false);
            endopen = a.FloatClamped("endopen", 10.0f, 0.0f, 100.0f, ctx);
            endextend = a.FloatClamped("endextend", 0.5f, 0.0f, 10.0f, ctx);
            minscore = a.FloatClamped("minscore", 0.0f, -10.0f, 100.0f, ctx);
            brief = a.Bool("brief", true);
            string fmtName = a.RawAssoc("outfile", "aformat") ?? "score";
            bool plain = EmbossAlignmentWriter.TryParseFormat(fmtName, out var parsed) && parsed is EmbossAlignFormat.Match or EmbossAlignFormat.Score;
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "needleall", "score", EmbossOutPath.DefaultBaseName("", a.Raw("asequence") ?? ""), date, files, plain ? null : matrix, plain ? null : (double)gapopen, plain ? null : (double)gapextend, scoring: plain ? null : scoring);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            errfile = EmbossOutPath.OpenOutfile(a, "errfile", "needleall.error", files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        foreach (var s in setA.Seqs)
            EmbossSeqRange.Trim(s);
        gapopen = RoundFloat(gapopen, 8);
        gapextend = RoundFloat(gapextend, 8);
        var writer = AlignerWriter(a, align, "needleall", gapopen, gapextend);
        bool showsSequences = align.Format is not (EmbossAlignFormat.Match or EmbossAlignFormat.Score);
        var log = new OutLog(ctx);
        a.OutputWritten(errfile, () => log.Written(1));
        while (EmbossSeqretPrograms.TryNext(allB, ctx, out var seqB))
        {
            EmbossSeqRange.Trim(seqB);
            foreach (var seqA in setA.Seqs)
            {
                var r = NeedleAlignCore(seqA.SeqText, seqB.SeqText, matrix, gapopen, gapextend, endopen, endextend, endweight);
                float score = (float)r.ExactScore;
                if (score > minscore)
                {
                    EmbossPairAlignment pair = showsSequences
                        ? RunnerPair(r, seqA, seqB)
                        : new EmbossPairAlignment(new EmbossAlignedSequence(seqA.Name, r.AlignedSequence1, Usa: "<null>::<null>"), new EmbossAlignedSequence(seqB.Name, r.AlignedSequence2, Usa: "<null>::<null>"), score);
                    if (!brief)
                        pair = pair with { ExtraSubHeader = BriefHeader(r, seqA, seqB, matrix) };
                    writer.Write([pair]);
                    log.Add(0, writer.Take());
                }
                else
                {
                    log.Add(1, string.Create(CultureInfo.InvariantCulture, $"Alignment score ({CFormat.Fixed(score, 1)}) is less than minimum score({CFormat.Fixed(minscore, 1)}) for sequences {seqA.Name} vs {seqB.Name}\n"));
                }
            }
        }

        writer.Close();
        log.Add(0, writer.Take());
        return ComposeOutputs(ctx, [align.File, errfile], log);
    }

    /// <summary><c>supermatcher</c> (<c>emboss/supermatcher.c</c>) from its command line: every sequence of <c>-asequence</c> (the queries) against the set <c>-bsequence</c> (the targets).</summary>
    internal static EmbossRunResult SupermatcherCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("supermatcher");
        ctx.InputType ??= "any";
        var allQ = EmbossProgramBase.Open("supermatcher", a, files, ctx, "any", "asequence");
        if (allQ is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var first = allQ.Peek();
        bool protein = EmbossSeqType.IsProt(first.Type, first.SeqText);
        var setT = EmbossSeqset.Read("supermatcher", a.Raw("bsequence") ?? "", files, a.Sequence("bsequence"), ctx, protein ? "stopprotein" : "nucleotide");
        if (setT is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        SubstitutionMatrix? matrix;
        IEmbossScoring? scoring;
        float gapopen, gapextend, minscore;
        int width, wordlen;
        EmbossAlignArgs.Opened? align;
        string errfile;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            matrix = ReadAlignerMatrix(a, files, ctx, protein, real: true, out scoring, out var died);
            if (matrix is null)
                return died!;
            minscore = a.FloatClamped("minscore", 0.0f, 0.0f, float.MaxValue, ctx);
            gapopen = a.FloatClamped("gapopen", 10.0f, 0.0f, 100.0f, ctx);
            gapextend = a.FloatClamped("gapextend", 0.5f, 0.0f, 10.0f, ctx);
            width = a.IntClamped("width", 16, 1, int.MaxValue, ctx);
            wordlen = a.IntClamped("wordlen", 6, 3, int.MaxValue, ctx);
            string fmtName = a.RawAssoc("outfile", "aformat") ?? "simple";
            bool plain = EmbossAlignmentWriter.TryParseFormat(fmtName, out var parsed) && parsed is EmbossAlignFormat.Match or EmbossAlignFormat.Score;
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "supermatcher", "simple", EmbossOutPath.DefaultBaseName(first.Name, a.Raw("asequence") ?? ""), date, files, plain ? null : matrix, plain ? null : (double)gapopen, plain ? null : (double)gapextend, scoring: plain ? null : scoring);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            errfile = EmbossOutPath.OpenOutfile(a, "errfile", "supermatcher.error", files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        gapopen = RoundFloat(gapopen, 8);
        gapextend = RoundFloat(gapextend, 8);
        foreach (var t in setT.Seqs)
            EmbossSeqRange.Trim(t);
        var targets = setT.Seqs.Select(t => new EmbossSequence(t.Name, t.SeqText, t.Desc)).ToList();
        var targetViews = setT.Seqs.Select(ViewOf).ToList();
        var writer = AlignerWriter(a, align, "supermatcher", gapopen, gapextend);
        var log = new OutLog(ctx);
        a.OutputWritten(errfile, () => log.Written(1));
        while (EmbossSeqretPrograms.TryNext(allQ, ctx, out var query))
        {
            EmbossSeqRange.Trim(query);
            var events = SupermatcherCore([new EmbossSequence(query.Name, query.SeqText, query.Desc)], targets, [ViewOf(query)], targetViews, matrix, gapopen, gapextend, wordlen, width, minscore, align.Format, out bool noWords);
            if (noWords && log.Segments.Count == 0 && !ctx.Messages.Contains("Error: no kmers found"))
                ctx.Error("no kmers found");
            foreach (var e in events)
            {
                if (e.Error is not null)
                {
                    log.Add(1, e.Error);
                    continue;
                }

                var pair = e.Pair!;
                var target = setT.Seqs[e.Target];
                if (align.Format is not (EmbossAlignFormat.Match or EmbossAlignFormat.Score))
                    pair = pair with
                    {
                        First = pair.First with { Accession = query.Acc, Usa = UsaOf(query) },
                        Second = pair.Second with { Accession = target.Acc, Usa = UsaOf(target) },
                    };
                writer.Write([pair]);
                log.Add(0, writer.Take());
            }
        }

        writer.Close();
        log.Add(0, writer.Take());
        return ComposeOutputs(ctx, [align.File, errfile], log);
    }
}
