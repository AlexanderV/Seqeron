// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using System.Globalization;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

internal static partial class EmbossRepeatCommandPrograms
{
    private static string Int2(long v) => v.ToString(CultureInfo.InvariantCulture);

    // the file of -origfile (an ACD outfile): a name of the work directory, or stdout / stderr
    private static string? OpenOrigfile(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string baseName, string extension, bool nullDefault)
    {
        string? raw = a.Raw("origfile");
        // nullok: an item that was not given is no file (etandem: nulldefault, a value that was given and is empty is the default name); equicktandem: not given is the default name, given and empty is no file
        if (nullDefault ? raw is null : raw is { Length: 0 })
            return null;
        return EmbossOutPath.OpenOutfile(a, "origfile", baseName + "." + extension, files, false, true);
    }

    // the report and -origfile; when they name one thing: the lines of -origfile are written while the repeats are found, the report behind them; the report is closed first
    private static EmbossRunResult Both(EmbossRunResult result, string reportFile, string report, string? origfile, string orig)
    {
        if (!EmbossSharedOutputs.SameTarget(reportFile, origfile))
            return WithOrigfile(result, origfile, orig);
        var shared = new EmbossSharedOutputs();
        int first = shared.Open(reportFile), second = shared.Open(origfile);
        shared.Write(second, orig);
        shared.Write(first, report);
        shared.Close(first);
        return shared.Apply(result);
    }

    private static EmbossRunResult WithOrigfile(EmbossRunResult result, string? origfile, string text)
    {
        if (origfile is null)
            return result;
        if (origfile is "stdout" or "/dev/stdout")
            return result with { Stdout = result.Stdout + text };
        if (origfile is "stderr" or "/dev/stderr")
            return result with { Stderr = result.Stderr + text };
        if (EmbossProgramBase.FileKey(origfile) is not { } key)
            return result;
        var files = new Dictionary<string, string>(result.Files) { [key] = text };
        return result with { Files = files };
    }

    /// <summary><c>etandem</c> (<c>emboss/etandem.c</c>): the tandem repeats of one nucleotide sequence of the unit sizes <c>-minrepeat</c> .. <c>-maxrepeat</c>, reported (<c>-outfile</c>, default format table) and listed in <c>-origfile</c>.</summary>
    internal static EmbossRunResult Etandem(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("etandem");
        var all = EmbossProgramBase.Open("etandem", a, files, ctx, "dna", "sequence", true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var seq = all.Next()!;
        int minrepeat, maxrepeat, threshold;
        bool mismatch, uniform;
        EmbossReportArgs.Opened? report;
        string? origfile;
        try
        {
            minrepeat = a.IntClamped("minrepeat", 10, 2, int.MaxValue, ctx);
            maxrepeat = a.IntClamped("maxrepeat", minrepeat, minrepeat, int.MaxValue, ctx);          // default and minimum $(minrepeat)
            threshold = a.Int("threshold", 20);
            mismatch = a.Bool("mismatch", false);
            uniform = a.Bool("uniform", false);
            string header = $"Threshold: {Int2(threshold)}\nMinrepeat: {Int2(minrepeat)}\nMaxrepeat: {Int2(maxrepeat)}\nMismatch: {(mismatch ? "Yes" : "No")}\nUniform: {(uniform ? "Yes" : "No")}\n";
            string baseName = EmbossOutPath.DefaultBaseName(seq.Name, a.Raw("sequence") ?? "");
            report = EmbossReportArgs.Open(a, ctx, "outfile", "etandem", "table", EmbossReportTagLists.TagList("etandem"), 0, header, a.Raw("outfile"), baseName, EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files, false, "tan", false, true);
            if (report is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            origfile = OpenOrigfile(a, files, baseName, "oldtan", true);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        string text = seq.Seq.ToString();
        var found = EmbossRepeatPrograms.FindTandemRepeatsEtandem(text, minrepeat, maxrepeat, threshold, mismatch, uniform);
        var table = EmbossRepeatReports.Etandem(ReportSequence(seq, all), found);
        string textOut = ReportText(report, table, ctx, seq);
        return Both(EmbossReportArgs.Result(ctx, report.File, textOut), report.File, textOut, origfile, EmbossRepeatReportPrograms.EtandemOriginal(table));
    }

    /// <summary><c>equicktandem</c> (<c>emboss/equicktandem.c</c>): the tandem repeats of one nucleotide sequence of the unit sizes up to <c>-maxrepeat</c> found by the diagonal scores of the sequence range.</summary>
    internal static EmbossRunResult Equicktandem(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("equicktandem");
        var all = EmbossProgramBase.Open("equicktandem", a, files, ctx, "dna", "sequence", true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var seq = all.Next()!;
        int maxrepeat, threshold;
        EmbossReportArgs.Opened? report;
        string? origfile;
        try
        {
            maxrepeat = a.Int("maxrepeat", 600);
            threshold = a.Int("threshold", 20);
            string header = $"Threshold: {Int2(threshold)}\nMaxrepeat: {Int2(maxrepeat)}\n";
            string baseName = EmbossOutPath.DefaultBaseName(seq.Name, a.Raw("sequence") ?? "");
            report = EmbossReportArgs.Open(a, ctx, "outfile", "equicktandem", "table", EmbossReportTagLists.TagList("equicktandem"), 0, header, a.Raw("outfile"), baseName, EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files, false, "qtan", false, true);
            if (report is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            origfile = OpenOrigfile(a, files, baseName, "oldqtan", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        int begin = all.GetSeqBegin(seq), end = all.GetSeqEnd(seq);
        string text = EmbossProgramBase.SubS(seq.SeqText, begin - 1, end - 1);
        // equicktandem.c: the unit sizes 1 .. maxrepeat are tried, so a -maxrepeat below 1 (an ACD file without a minimum) finds nothing
        IReadOnlyList<EmbossTandemRepeat> hits = maxrepeat < 1 ? [] : EmbossRepeatPrograms.FindTandemRepeatsEquicktandem(text, maxrepeat, threshold);
        if (begin > 1)
            hits = [.. hits.Select(h => h with { Position = h.Position + begin - 1 })];
        var table = EmbossRepeatReports.Equicktandem(ReportSequence(seq, all), hits);
        string textOut = ReportText(report, table, ctx, seq);
        return Both(EmbossReportArgs.Result(ctx, report.File, textOut), report.File, textOut, origfile, EmbossRepeatReportPrograms.EquicktandemOriginal(table));
    }

    // the report of the tandem programs: no footer, a table without a repeat is written all the same and the close does not warn (the writer of the library API, EmbossReportPrograms.Finish)
    private static string ReportText(EmbossReportArgs.Opened report, EmbossReport table, EmbossFeatureReadContext ctx, EmbossSeq seq) =>
        EmbossFeatureReports.Write(report.Options, [table], ctx, _ => (1, EmbossSeqRange.GetEnd(seq) - EmbossSeqRange.GetBegin(seq) + 1), out _);

    private static EmbossReportSequence ReportSequence(EmbossSeq seq, EmbossSeqall all) =>
        new(seq.Name, EmbossFeatureReports.MakeUsa(seq), seq.Acc, seq.Desc, seq.Seq.ToString(), EmbossSeqRange.GetBegin(seq), EmbossSeqRange.GetEnd(seq), seq.Offset, seq.Reversed, true);
}
