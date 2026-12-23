// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary><c>acdSetGraphxy</c> for the ACD item <c>xygraph</c> of a program (<c>-graph</c> and its associated qualifiers <c>-gdesc -gtitle -gsubtitle -gxtitle -gytitle -goutfile -gdirectory</c>; B09 WP63, F282).</summary>
public static class EmbossGraphArgs
{
    /// <summary>
    /// The graph of the item <paramref name="item"/>: the value is the device (default <c>x11</c>: the variable <c>EMBOSS_GRAPHICS</c> is not defined), then the title, description, subtitle, labels, the output file and its directory as <c>acdSetGraphxy</c> sets them.
    /// </summary>
    /// <returns>The graph; null when the program dies on the value (the messages are in <paramref name="context"/>).</returns>
    public static EmbossGraphXy? Open(EmbossAcdArgs a, EmbossFeatureReadContext context, string program, string item, string defaultDescription, int multi, string firstName, IReadOnlyDictionary<string, string> files,
        string? defaultTitle = null, string? defaultYtitle = null)
    {
        _ = a.BoolAssoc(item, "gprompt"); // the value is checked first (a bad Y/N value dies before the device is looked at)
        string value = a.Raw(item) ?? "x11";
        if (value.Length == 0)
        {
            context.Error("Graph is required");
            return null;
        }

        var graph = EmbossGraphXy.Create(program, value, multi, context);
        if (graph is null)
            return null;
        graph.Dataname = firstName;
        var l = Resolve(a, item, defaultDescription, defaultTitle, firstName, defaultYtitle);
        graph.Desc = l.Desc;
        if (l.Title is not null)
            graph.Title = l.Title;
        graph.InitialTitle = graph.Title;
        if (l.Subtitle is not null)
            graph.Subtitle = l.Subtitle;
        graph.Xaxis = l.Xtitle;
        if (l.Ytitle is not null)
            graph.Yaxis = l.Ytitle;
        if (l.Outfile is not null)
            graph.SetOutfile(l.Outfile);
        if (l.Outdir is not null)
            graph.SetOutdir(l.Outdir);
        graph.ExistingDirectories = EmbossReportArgs.ExistingDirectories(files);
        graph.RunFiles = files;
        return graph;
    }

    /// <summary>
    /// <c>acdSetGraph</c> for the ACD item <c>graph</c> of a program (the drawn graph of <c>ajGraphOpenWin</c>): the value is the device (default <c>x11</c>), then the description, title, subtitle, labels, output file and directory as the function sets them.
    /// </summary>
    /// <param name="defaultTitle">The <c>gtitle</c> attribute of the ACD item (the expression is expanded by the program); null when it has none.</param>
    /// <param name="defaultXtitle">The <c>gxtitle</c> attribute of the item, or the name of the input file when the item has <c>sequence: Y</c> and no such attribute; null for neither.</param>
    /// <param name="defaultYtitle">The <c>gytitle</c> attribute of the item; null when it has none.</param>
    /// <returns>The graph; null when the program dies on the value (the messages are in <paramref name="context"/>).</returns>
    /// <exception cref="InvalidOperationException">The device draws with plplot.</exception>
    public static EmbossGraphDraw? OpenDraw(EmbossAcdArgs a, EmbossFeatureReadContext context, string program, string item, string defaultDescription, string? defaultTitle, string? defaultXtitle, string? defaultYtitle,
        IReadOnlyDictionary<string, string> files)
    {
        _ = a.BoolAssoc(item, "gprompt"); // the value is checked first (a bad Y/N value dies before the device is looked at)
        string value = a.Raw(item) ?? "x11";
        if (value.Length == 0)
        {
            context.Error("Graph is required");
            return null;
        }

        var graph = EmbossGraphDraw.Create(program, value, context);
        if (graph is null)
            return null;
        var l = Resolve(a, item, defaultDescription, defaultTitle, defaultXtitle, defaultYtitle);
        graph.Desc = l.Desc;
        if (l.Title is not null)
            graph.Title = l.Title;
        if (l.Subtitle is not null)
            graph.Subtitle = l.Subtitle;
        graph.Xaxis = l.Xtitle;
        graph.Yaxis = l.Ytitle;
        if (l.Outfile is not null)
            graph.SetOutfile(l.Outfile);
        if (l.Outdir is not null)
            graph.SetOutdir(l.Outdir);
        graph.ExistingDirectories = EmbossReportArgs.ExistingDirectories(files);
        graph.RunFiles = files;
        return graph;
    }

    // the values of the associated qualifiers of the item (the value of the command line, else the attribute of the ACD item)
    private sealed record Labels(string Desc, string? Title, string? Subtitle, string? Xtitle, string? Ytitle, string? Outfile, string? Outdir);

    private static Labels Resolve(EmbossAcdArgs a, string item, string defaultDescription, string? defaultTitle, string? defaultXtitle, string? defaultYtitle)
    {
        string? Value(string qualifier) => a.RawAssoc(item, qualifier) ?? a.FileAssocDefault?.Invoke(item, qualifier);
        return new(Value("gdesc") ?? defaultDescription, Value("gtitle") ?? defaultTitle, Value("gsubtitle"), Value("gxtitle") ?? defaultXtitle, Value("gytitle") ?? defaultYtitle, Value("goutfile"), Value("gdirectory"));
    }
}
