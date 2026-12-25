// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.FeatureTools, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S107, S3776, S1854, S1066, S3358, S1125, S127, S1905
namespace Seqeron.Genomics.Emboss.FeatureTools;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The command-line programs of the feature family (<c>coderet.c</c>, <c>extractfeat.c</c>, <c>featreport.c</c>, <c>maskfeat.c</c>, <c>showfeat.c</c>, <c>twofeat.c</c> of EMBOSS 6.6.0; B09 WP112r): every program reads the items of its ACD file in the
/// order of the file (<see cref="EmbossAcdArgs"/>; the first sequence is read when its item is processed, the later values are checked after it), then runs the library API of the program (<see cref="EmbossCoderetProgram"/> ...) with them.
/// </summary>
internal static class EmbossFeatureToolsCommandPrograms
{
    // the result of a program whose log or report file is <paramref name="outfile"/>: the standard streams are the output when the file is one of them, the files the run wrote are added
    private static EmbossRunResult Result(EmbossFeatureReadContext ctx, IReadOnlyList<string> messages, bool died, string outfile, string text, IReadOnlyDictionary<string, string>? written)
    {
        var messageContext = EmbossProgramBase.Context("");
        messageContext.Messages.AddRange(EmbossProgramBase.ComposeMessages(messages));    // with the warnings of the items of the command line (the library call that made the messages did not see them)
        var result = EmbossProgramBase.OutfileResult(messageContext, outfile, text);
        string stdout = result.Stdout, stderr = result.Stderr;
        var files = new Dictionary<string, string>(result.Files);
        foreach (var (name, content) in written ?? new Dictionary<string, string>())
        {
            if (name is "stdout" or "/dev/stdout")
                stdout += content;
            else if (name is "stderr" or "/dev/stderr")
                stderr += content;
            else if (name != "/dev/null")
                files[EmbossProgramBase.FileKey(name) ?? name] = content;
        }

        return new EmbossRunResult(died ? "" : stdout, stderr, died ? 1 : 0, files);
    }

    private static EmbossRunResult Died(EmbossFeatureReadContext ctx, EmbossAcdDieException e) => EmbossProgramBase.Died(ctx, e);

    private static EmbossSeqoutQualifiersOf Quals(EmbossAcdArgs a, string master)
    {
        string? format = a.RawAssoc(master, "osformat") is { Length: > 0 } f ? f : null;
        bool isSingle = a.BoolAssoc(master, "ossingle") ?? false;
        foreach (string feature in new[] { "oufo", "offormat", "ofname", "ofdirectory" })
            _ = a.RawAssoc(master, feature);                                               // the feature output qualifiers of the item (no features are written: the values are read, a bad reference stops the program)
        return new EmbossSeqoutQualifiersOf(format, new EmbossSeqoutOptions(a.RawAssoc(master, "osname"), a.RawAssoc(master, "osextension"), a.RawAssoc(master, "osdirectory"), isSingle), a.RawAssoc(master, "osdbname"));
    }

    private sealed record EmbossSeqoutQualifiersOf(string? Format, EmbossSeqoutOptions Options, string? DbName);

    /// <summary><c>coderet</c>: the CDS, mRNA, translations and non-coding regions of the feature tables of the sequences.</summary>
    internal static EmbossRunResult Coderet(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("coderet");
        var all = EmbossProgramBase.Open("coderet", a, files, ctx, "dna", "seqall", false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx, "seqall");
        string spec = a.Raw("seqall") ?? "";
        string outfile = "";
        EmbossCoderetRequest request;
        try
        {
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(all.Peek().Name, spec) + ".coderet", files);
            string?[] values = new string?[4];
            var qualifiers = new EmbossSeqoutQualifiersOf[4];
            string[] items = ["cdsoutseq", "mrnaoutseq", "translationoutseq", "restoutseq"];
            string[] extensions = ["cds", "mrna", "prot", "noncoding"];
            string baseName = EmbossOutPath.DefaultBaseName(all.Peek().Name, spec);
            var existing = EmbossReportArgs.ExistingDirectories(files);
            bool stopped = false;
            for (int i = 0; i < 4; i++)
            {
                values[i] = a.Raw(items[i]);
                qualifiers[i] = Quals(a, items[i]);
                // acdSetSeqoutall opens the output when its item is processed: the file exists although a later item stops the program
                // (an output whose directory does not exist ends the program: the items after it are not processed)
                if (!stopped && EmbossCoderetProgram.OpenedPath(values[i], qualifiers[i].Format, baseName, extensions[i], qualifiers[i].Options) is { } opened)
                {
                    if (EmbossOutPath.DirectoryExists(existing, opened))
                        a.NoteOpened(opened);
                    else
                        stopped = true;
                }
            }

            request = new EmbossCoderetRequest(spec, files, a.Sequence("seqall"), values[0], values[1], values[2], values[3], qualifiers[0].Format, qualifiers[1].Format, qualifiers[2].Format, qualifiers[3].Format)
            {
                CdsOutDbName = qualifiers[0].DbName,
                MrnaOutDbName = qualifiers[1].DbName,
                TranslationOutDbName = qualifiers[2].DbName,
                RestOutDbName = qualifiers[3].DbName,
                CdsOptions = qualifiers[0].Options,
                MrnaOptions = qualifiers[1].Options,
                TranslationOptions = qualifiers[2].Options,
                RestOptions = qualifiers[3].Options,
                CommandLine = a.CommandLine,
                RunDate = EmbossRunEnvironment.Current.RunDate,
                ExistingDirectories = EmbossReportArgs.ExistingDirectories(files),
                LogFile = outfile,
            };
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var o = EmbossCoderetProgram.Coderet(request with { Written = text => a.OutputWritten(outfile, text), OutputOpened = a.OutputWritten });
        if (outfile is "stderr" && !o.Died)
        {
            // the log goes to the error stream as the loop writes it: the warnings of the closing of the sequence outputs come after it
            var before = o.Messages.Where(m => !m.StartsWith("Warning: No sequences written to output file", StringComparison.Ordinal)).ToList();
            var after = o.Messages.Where(m => m.StartsWith("Warning: No sequences written to output file", StringComparison.Ordinal)).ToList();
            var result = Result(ctx, before, false, outfile, o.Report, o.Files);
            return result with { Stderr = result.Stderr + EmbossRunResult.Join(after) };
        }

        return Result(ctx, o.Messages, o.Died, outfile, o.Died ? "" : o.Report, o.Files);
    }

    /// <summary><c>extractfeat</c>: the features of the sequences that pass the filters written as sequences.</summary>
    internal static EmbossRunResult Extractfeat(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("extractfeat");
        var all = EmbossProgramBase.Open("extractfeat", a, files, ctx, "any", "sequence", false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string spec = a.Raw("sequence") ?? "";
        EmbossExtractfeatRequest request;
        try
        {
            int before = a.Int("before", 0), after = a.Int("after", 0);
            string source = a.String("source", "*"), type = a.String("type", "*");
            int sense = a.Int("sense", 0);
            float minscore = a.Float("minscore", 0f), maxscore = a.Float("maxscore", 0f);
            string tag = a.String("tag", "*"), value = a.String("value", "*");
            bool join = a.Bool("join", false), featinname = a.Bool("featinname", false);
            string describe = a.String("describe", "");
            var outOptions = a.Seqout("outseq", false, files);
            var q = Quals(a, "outseq");
            request = new EmbossExtractfeatRequest(spec, files, a.Sequence("sequence"), before, after, join, featinname, describe, source, type, sense, minscore, maxscore, tag, value, outOptions.OutSeq, outOptions.Format)
            {
                OutDbName = outOptions.DbName,
                CommandLine = a.CommandLine,
                RunDate = EmbossRunEnvironment.Current.RunDate,
                OutSingle = outOptions.Single,
                OutDirectory = outOptions.Directory,
                OutExtension = outOptions.Extension,
                ExistingDirectories = EmbossReportArgs.ExistingDirectories(files),
                Keep = a.OutputWritten,
            };
            _ = q;
            if (!outOptions.Single)
                a.OutputOpens(EmbossOutPath.Combine(EmbossOutPath.FixDirectory(outOptions.Directory), EmbossProgramBase.SeqFileName(outOptions.OutSeq)));
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var o = EmbossExtractfeatProgram.Extractfeat(request);
        if (request.OutSingle == true && o.SingleFiles.Count == 0)
            o = o with { SequenceFileName = "" };                                             // -ossingle: a file for every sequence written, none without
        return EmbossRunResults.From(o);
    }

    /// <summary><c>maskfeat</c>: the regions of the features of the wanted types masked.</summary>
    internal static EmbossRunResult Maskfeat(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("maskfeat");
        var all = EmbossProgramBase.Open("maskfeat", a, files, ctx, "any", "sequence", false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string type;
        bool tolower;
        string maskchar;
        EmbossOutseqOptions outOptions;
        try
        {
            type = a.String("type", "repeat*");
            tolower = a.Bool("tolower", false);
            maskchar = a.StringChecked("maskchar", all.Peek().Type == "P" ? "X" : "N", 0, 1, null);        // acdprotein: the first sequence is not nucleotide
            outOptions = a.Seqout("outseq", false, files);
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("maskfeat", ctx, outOptions with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) }, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        if (!outOptions.Single)
            a.NoteOpened(stream.MainPath);
        return EmbossRunResults.From(EmbossMaskfeatPrograms.Run(all, ctx, stream, type, tolower, maskchar));
    }

    /// <summary><c>showfeat</c>: the features of the sequences shown as text or HTML.</summary>
    internal static EmbossRunResult Showfeat(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("showfeat");
        var all = EmbossProgramBase.Open("showfeat", a, files, ctx, "any", "sequence", false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string spec = a.Raw("sequence") ?? "";
        string outfile = "";
        EmbossShowfeatRequest request;
        try
        {
            string source = a.String("sourcematch", "*"), typematch = a.String("typematch", "*"), tagmatch = a.String("tagmatch", "*"), valuematch = a.String("valuematch", "*");
            string sort = a.Menu("sort", "start", "source", "start", "type", "nosort");
            bool join = a.Bool("joinfeatures", false);
            _ = EmbossProgramBase.Ranges(a, "annotation", files);
            string annotation = a.Raw("annotation") ?? "";
            bool html = a.Bool("html", false), id = a.Bool("id", true), description = a.Bool("description", true), scale = a.Bool("scale", true);
            int width = a.IntLimited("width", 60, 0, int.MaxValue, ctx);
            bool collapse = a.Bool("collapse", false), forward = a.Bool("forward", true), reverse = a.Bool("reverse", true), unknown = a.Bool("unknown", true), strand = a.Bool("strand", false);
            bool sourceshow = a.Bool("sourceshow", false), position = a.Bool("position", false), typeshow = a.Bool("typeshow", true), tagshow = a.Bool("tagshow", false), valueshow = a.Bool("valueshow", true), stricttags = a.Bool("stricttags", false);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(all.Peek().Name, spec) + ".showfeat", files);
            request = new EmbossShowfeatRequest(spec, files, a.Sequence("sequence"))
            {
                SourceMatch = source, TypeMatch = typematch, TagMatch = tagmatch, ValueMatch = valuematch, Sort = sort, JoinFeatures = join, Annotation = annotation, Html = html, Id = id, Description = description, Scale = scale, Width = width,
                Collapse = collapse, Forward = forward, Reverse = reverse, Unknown = unknown, Strand = strand, SourceShow = sourceshow, Position = position, TypeShow = typeshow, TagShow = tagshow, ValueShow = valueshow, StrictTags = stricttags,
            };
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var o = EmbossShowfeatProgram.Showfeat(request with { Written = text => a.OutputWritten(outfile, text) });
        return Result(ctx, o.Messages, o.Died, outfile, o.Died ? "" : o.Text, null);
    }

    // the result of a report program: a report on the error stream stands between the warnings printed before it and the one of the closing
    private static EmbossRunResult ReportResult(EmbossFeatureReadContext ctx, EmbossFeatureReportOutput o)
    {
        string file = o.ReportFile.Length > 0 ? o.ReportFile : "stdout";
        if (o.Died)
            return Result(ctx, o.Messages, true, file, "", null);
        var c2 = EmbossProgramBase.Context("");
        c2.Messages.AddRange(EmbossProgramBase.ComposeMessages(o.Messages));
        return EmbossReportArgs.Result(c2, file, o.Report);
    }

    private static EmbossReportQualifiers ReportQualifiers(EmbossAcdArgs a, string master) => EmbossReportArgs.Qualifiers(a, master);

    /// <summary><c>featreport</c>: the first feature table of a feature file reported for a sequence.</summary>
    internal static EmbossRunResult Featreport(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("featreport");
        var all = EmbossProgramBase.Open("featreport", a, files, ctx, "any", "sequence", true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string spec = a.Raw("sequence") ?? "";
        EmbossFeatreportRequest request;
        string? outfile;
        try
        {
            string features = a.Raw("features") ?? "";
            var fq = new EmbossFeatureInQualifiers(a.RawAssoc("features", "fformat"), a.RawAssoc("features", "fopenfile"), a.RawAssoc("features", "iquery"), a.IntAssoc("features", "ioffset") ?? 0, a.BoolAssoc("features", "fask") ?? false,
                a.IntAssoc("features", "fbegin"), a.IntAssoc("features", "fend"), a.BoolAssoc("features", "freverse") ?? false, a.BoolAssoc("features", "fcircular") ?? false);
            outfile = a.Raw("outfile");
            var report = new EmbossReportQualifiers(FeatureInput: fq);
            request = new EmbossFeatreportRequest(spec, features, files, a.Sequence("sequence"), report, 1, null, a.CommandLineEntries, EmbossRunEnvironment.Current.RunDate, outfile ?? "stdout")
            {
                LateReport = () => ReportQualifiers(a, "outfile"),
                LateMark = a.NoteReading,
                DefaultReportFile = outfile is null,
                ExistingDirectories = EmbossReportArgs.ExistingDirectories(files),
            };
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var o = EmbossFeatreportProgram.Featreport(request);
        if (o.ReportFile.Length > 0)
            a.NoteOpened(o.ReportFile);
        return ReportResult(ctx, o);
    }

    /// <summary><c>twofeat</c>: the pairs of features of two kinds that are in a given relation reported.</summary>
    internal static EmbossRunResult Twofeat(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("twofeat");
        var all = EmbossProgramBase.Open("twofeat", a, files, ctx, "any", "sequence", false, true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string spec = a.Raw("sequence") ?? "";
        EmbossTwofeatRequest request;
        try
        {
            string asource = a.String("asource", "*"), atype = a.String("atype", "*");
            string asense = a.Menu("asense", "0", "0", "+", "-");
            float aminscore = a.Float("aminscore", 0f), amaxscore = a.Float("amaxscore", 0f);
            string atag = a.String("atag", "*"), avalue = a.String("avalue", "*");
            string bsource = a.String("bsource", "*"), btype = a.String("btype", "*");
            string bsense = a.Menu("bsense", "0", "0", "+", "-");
            float bminscore = a.Float("bminscore", 0f), bmaxscore = a.Float("bmaxscore", 0f);
            string btag = a.String("btag", "*"), bvalue = a.String("bvalue", "*");
            string overlap = a.Menu("overlap", "A", "A", "O", "NO", "NW", "AW", "BW");
            int minrange = a.Int("minrange", 0), maxrange = a.Int("maxrange", 0);
            string rangetype = a.Menu("rangetype", "N", "N", "L", "R", "F");
            string sense = a.Menu("sense", "A", "A", "S", "O");
            string order = a.Menu("order", "A", "A", "AB", "BA");
            bool twoout = a.Bool("twoout", false);
            string typeout = a.String("typeout", "misc_feature");
            string? outfile = a.Raw("outfile");
            var report = ReportQualifiers(a, "outfile");
            request = new EmbossTwofeatRequest(spec, files, a.Sequence("sequence"), report, a.CommandLineEntries, EmbossRunEnvironment.Current.RunDate, outfile ?? "stdout")
            {
                ASource = asource, AType = atype, ASense = asense, AMinScore = aminscore, AMaxScore = amaxscore, ATag = atag, AValue = avalue,
                BSource = bsource, BType = btype, BSense = bsense, BMinScore = bminscore, BMaxScore = bmaxscore, BTag = btag, BValue = bvalue,
                Overlap = overlap, MinRange = minrange, MaxRange = maxrange, RangeType = rangetype, Sense = sense, Order = order, TwoOut = twoout, TypeOut = typeout,
                DefaultReportFile = outfile is null,
                ExistingDirectories = EmbossReportArgs.ExistingDirectories(files),
            };
        }
        catch (EmbossAcdDieException e)
        {
            return Died(ctx, e);
        }

        var o = EmbossTwofeatProgram.Twofeat(request);
        if (o.ReportFile.Length > 0)
            a.NoteOpened(o.ReportFile);
        return ReportResult(ctx, o);
    }
}
