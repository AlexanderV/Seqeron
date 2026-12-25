// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1643
using System.Globalization;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>A pattern of a regular expression list (<c>AjPPatternRegex</c>): the compiled expression is made when the list is read (<c>ajPatternRegexNewList</c>), a refused expression stays in the list without it.</summary>
/// <param name="name">The name of the pattern.</param>
/// <param name="pattern">The text of the expression.</param>
/// <param name="compiled">The compiled expression; null when the library refused it.</param>
public sealed class EmbossRegexEntry(string name, string pattern, EmbossPcre? compiled)
{
    /// <summary>The name of the pattern.</summary>
    public string Name { get; } = name;

    /// <summary>The text of the expression.</summary>
    public string Pattern { get; } = pattern;

    /// <summary>The compiled expression; null when the library refused it.</summary>
    public EmbossPcre? Compiled { get; } = compiled;
}

/// <summary>
/// The list of regular expressions of an ACD item of the type <c>regexp</c> (<c>acdSetRegexp</c>, <c>ajPatlistRegexRead</c>): <c>preg</c> and <c>dreg</c> search with it, and any program whose ACD file holds such an item reads it when the item is set
/// (B09 WP113, F489; WP112z2).
/// </summary>
public static class EmbossRegexpList
{
    /// <summary>The item as <c>acdSetAll</c> reads it (the value of the item: the command line or the reply).</summary>
    internal static void ReadValue(EmbossAcdArgs args, string item, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context)
        => _ = Read(args, args.Raw(item) ?? "", context, files, item);

    /// <summary><c>ajPatternRegexNewList</c>: an empty pattern is no entry; a name that is empty is <c>regex&lt;n&gt;</c> (n = the entries of the list + 1); the pattern is compiled (the library prints why it fails).</summary>
    private static void Add(List<EmbossRegexEntry> list, string name, string pattern, EmbossFeatureReadContext ctx)
    {
        if (pattern.Length == 0)
            return;
        if (name.Length == 0)
            name = "regex" + (list.Count + 1).ToString(CultureInfo.InvariantCulture);
        EmbossPcre? compiled = null;
        try
        {
            compiled = EmbossPcre.Compile(pattern);
        }
        catch (EmbossPcreException e)
        {
            ctx.Error($"Failed to compile regular expression '{pattern}' at position {e.Position.ToString(CultureInfo.InvariantCulture)}: {e.Message}");
        }

        list.Add(new EmbossRegexEntry(name, pattern, compiled));
    }

    /// <summary><c>acdSetRegexp</c> and <c>ajPatlistRegexRead</c> (upper case): the pattern item with <c>-pname</c> and <c>-pformat</c>; a pattern file is read from <paramref name="files"/>.</summary>
    public static List<EmbossRegexEntry> Read(EmbossAcdArgs a, string spec, EmbossFeatureReadContext ctx, IReadOnlyDictionary<string, string> files, string item = "pattern")
    {
        string patname = a.RawAssoc(item, "pname") ?? "", format = a.RawAssoc(item, "pformat") ?? "";
        string namestr = patname.Length > 0 ? patname : "regex";
        int ifmt = 0;
        if (format.Length > 0)
        {
            if (format.Equals("unknown", StringComparison.OrdinalIgnoreCase))
                ifmt = 0;
            else if (format.Equals("simple", StringComparison.OrdinalIgnoreCase))
                ifmt = 1;
            else if (format.Equals("fasta", StringComparison.OrdinalIgnoreCase))
                ifmt = 2;
            else
                ctx.Error($"Unrecognized regular expression file format '{format}'");
        }

        // the attributes upper and lower of the item change the case (the installed ACD files of preg and dreg set upper: Y)
        bool upper = !a.HasFileItem(item) || a.FileFlag(item, "upper"), lower = a.FileFlag(item, "lower");
        string Cased(string text)
        {
            if (lower)
                text = string.Create(text.Length, text, static (span, from) =>                  // ajStrFmtLower: tolower of the C locale (ASCII)
                {
                    for (int i = 0; i < span.Length; i++)
                        span[i] = from[i] is >= 'A' and <= 'Z' ? (char)(from[i] + 32) : from[i];
                });
            return upper ? EmbossStrOps.Upper(text) : text;
        }

        var list = new List<EmbossRegexEntry>();
        if (spec.Length == 0 || spec[0] != '@')
        {
            Add(list, namestr, Cased(spec), ctx);
            return list;
        }

        string path = spec[1..];
        string? text = EmbossSeqall.NamedFileText(files, path);
        if (text is null)
        {
            ctx.Error($"Unable to open regular expression file '{path}'");
            throw a.Die(item, $"Error: Bad regular expression pattern:\n   '{spec}'");
        }

        var lines = text.Split('\n').ToList();
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        for (int i = 0; i < lines.Count; i++)
            lines[i] = lines[i].TrimEnd('\r');
        if (ifmt == 0)
            ifmt = lines.Count > 0 && lines[0].StartsWith('>') ? 2 : 1;
        if (ifmt == 1)
        {
            uint npat = 0;
            foreach (string line in lines)
            {
                npat++;
                Add(list, namestr + npat.ToString(CultureInfo.InvariantCulture), Cased(line), ctx);
            }

            return list;
        }

        // the FASTA style: a line with a '>' anywhere is a header (its first character is cut); the text before the first header goes into the first pattern; the last pattern is added without case change and with the name of -pname
        string name = "", pat = "";
        uint n = 0;
        foreach (string line in lines)
        {
            if (line.Contains('>'))
            {
                n++;
                if (name.Length > 0)
                {
                    Add(list, name, Cased(pat), ctx);
                    name = "";
                    pat = "";
                }

                name = line[1..];
                if (name.Length == 0)
                    name = namestr + n.ToString(CultureInfo.InvariantCulture);
            }
            else
            {
                pat += line;
            }
        }

        if (name.Length == 0)
            name = patname;
        Add(list, name, pat, ctx);
        return list;
    }
}
