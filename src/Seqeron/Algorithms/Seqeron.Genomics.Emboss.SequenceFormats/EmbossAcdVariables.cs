// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text.RegularExpressions;


namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The variable references of a command-line value (<c>ajacd.c</c>: <c>acdVarResolve</c>, <c>acdVarSplit</c>, <c>acdGetAttr</c>, <c>acdFindItem</c>, <c>acdError</c>; B09 WP112n, F460). The ACD library resolves every value of an item
/// when it processes the item (<c>acdSetXxx</c> -> <c>acdReplyInit</c>): a reference <c>$(name)</c> or <c>$(name.attribute)</c> (the LAST one of the text first, then again) is looked up among the items of the program
/// (<c>acdFindItem</c>: the application, the general and associated qualifiers, <c>today</c>, the items and variables of the ACD file; the name in lower case, a trailing number is the number of the item; an exact name, else the one
/// item that has the text as its prefix, else <c>ambiguous item x (a,b)</c>). A name that is no item is <c>Failed to resolve variable 'x'</c>, an item that is processed LATER than the current one (or the current item itself) is
/// <c>Variable 'x' not yet defined</c>; both are <c>acdError</c>: <c>Error: File &lt;acd file&gt; line N: ...</c> (the line of the item being processed) and status 1, without a <c>Died:</c> line. The value of an item that is already
/// defined is its <c>ValStr</c> (<c>acdGetAttr</c>: boolean <c>Yes</c> / <c>No</c>, integer, float with three decimals, string, list code, the sequence as it was given; the program has read it when a later item is
/// processed: <see cref="EmbossAcdArgs"/> keeps the values), <c>$(name.begin)</c> ... the calculated attributes of a sequence, <c>$(name.isdefined)</c>, the variables <c>today</c> (<c>dd/mm/yy</c>) and <c>acdprotein</c> (the
/// <c>protein</c> attribute of the first sequence) and the functions <c>@(...)</c> (<see cref="EmbossAcdFunctions"/>) are resolved after the references (B09 WP112r, R15-12t). The attributes that the ACD file of the item
/// holds (<c>default</c>, <c>minimum</c> ...) are not ported: row R15-12t2 (<see cref="NotSupportedException"/>).
/// </summary>
internal static class EmbossAcdVariables
{
    private static readonly Regex Reference = new(@"^(.*)\$\(([a-zA-Z0-9_.]+)\)", RegexOptions.CultureInvariant);

    /// <summary>The directory of the installed ACD files of the reference programs (the messages name the file).</summary>
    public const string AcdDirectory = "/usr/share/EMBOSS/acd/";

    /// <summary>The text holds a variable or function reference (<c>$(</c> or <c>@(</c>).</summary>
    public static bool HasReference(string value) => value.Contains("$(", StringComparison.Ordinal) || value.Contains("@(", StringComparison.Ordinal);

    /// <summary><c>acdVarResolve</c> of the value of <paramref name="current"/>.</summary>
    /// <exception cref="EmbossAcdDieException">The reference cannot be resolved: the library's <c>acdError</c> and status 1.</exception>
    /// <exception cref="NotSupportedException">The value of the item is not available in the port (row R15-12t2).</exception>
    public static string Resolve(string program, AcdProfile profile, AcdItem current, string value, EmbossAcdArgs source, Action<string> warn)
    {
        string v = value;
        for (Match m = Reference.Match(v); m.Success; m = Reference.Match(v))
        {
            string token = m.Groups[2].Value;
            int dot = token.IndexOf('.', StringComparison.Ordinal);
            string name = dot > 0 ? token[..dot] : token;
            string attribute = dot > 0 ? token[(dot + 1)..] : "";
            string result = Attribute(program, profile, current, name, attribute, source);
            v = m.Groups[1].Value + result + v[(m.Index + m.Length)..];
        }

        for (Match f = Function.Match(v); f.Success; f = Function.Match(v))
        {
            string result = EmbossAcdFunctions.Resolve(f.Groups[2].Value, warn, source.NamedValue);
            v = f.Groups[1].Value + result + v[(f.Index + f.Length)..];
        }

        return v;
    }

    private static readonly Regex Function = new(@"^(.*)\@\(([^()]+)\)", RegexOptions.CultureInvariant);

    private static string Attribute(string program, AcdProfile profile, AcdItem current, string name, string attribute, EmbossAcdArgs source)
    {
        var messages = new List<string>();
        string lower = name.ToLowerInvariant();
        int number = 0;
        if (lower.Length > 0 && char.IsAsciiDigit(lower[^1]))
        {
            int k = lower.Length;
            while (k > 0 && char.IsAsciiDigit(lower[k - 1]))
                k--;
            if (k == 0)
                throw new NotSupportedException($"The variable '$({name})' is a number: the reference program reads in front of the string (undefined).");
            number = int.Parse(lower[k..], CultureInfo.InvariantCulture);
            lower = lower[..k];
        }

        // acdFindItem
        AcdProfile.AcdEntry? found = null;
        int index = -1;
        var ambiguous = new List<string>();
        for (int i = 0; i < profile.Order.Count; i++)
        {
            var entry = profile.Order[i];
            if (!entry.Name.StartsWith(lower, StringComparison.Ordinal) || (number != 0 && number != entry.PNum))
                continue;
            if (entry.Name == lower)
            {
                found = entry;
                index = i;
                ambiguous.Clear();
                break;
            }

            ambiguous.Add(entry.Name);
            found = entry;
            index = i;
        }

        if (found is not null && ambiguous.Count > 1)
        {
            messages.Add($"Warning: ambiguous item {lower} ({string.Join(',', ambiguous)})");
            found = null;
        }

        // the file the library read: the one of the run (EMBOSS_ACDROOT=acd/), else the one of the installation
        string file = source.FileOfRun is null ? AcdDirectory + program + ".acd" : AcdFile.Key(program);
        int line = profile.LineOf(current);
        if (found is null)
        {
            messages.Add($"Error: File {file} line {line}: Failed to resolve variable '{name}'\n");
            throw new EmbossAcdDieException(messages) { Exits = true };
        }

        // the value of an item is set when the library processes it (ValStr); the application, today, acdprotein and the variables of the ACD file are set from the start
        int here = profile.Order.ToList().FindIndex(e => ReferenceEquals(e.Item, current));
        if (found.Item is not null && index >= here)
        {
            messages.Add($"Error: File {file} line {line}: Variable '{name}' not yet defined\n");
            throw new EmbossAcdDieException(messages) { Exits = true };
        }

        if (found.Item is null)
            return Variable(program, profile, current, found.Name, attribute, source, name);

        string? valStr = source.ValStr(found.Item);
        if (valStr is null)
            throw new NotSupportedException($"The value of the item '{found.Name}' (a type or a default the port does not keep) is not available (B09 WP112r: row R15-12t2).");
        if (attribute.Length == 0)
            return valStr;
        if (source.Calculated(found.Item, attribute) is { } calculated)
            return calculated;
        if (attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return valStr.Length > 0 ? "Y" : "N";
        if (EmbossAcdAttributeNames.IsAttribute(found.Item.Type, attribute))
            throw new NotSupportedException($"The attribute '{attribute}' of the item '{found.Name}' is a value of the ACD file (B09 WP112r: row R15-12t2).");
        return "";
    }

    // the entries of acdList that are no items: the application (its name), today, acdprotein (a reference to the first sequence) and the variables of the ACD file
    private static string Variable(string program, AcdProfile profile, AcdItem current, string key, string attribute, EmbossAcdArgs source, string name)
    {
        string text;
        switch (key)
        {
            case "today":
                text = (EmbossRunEnvironment.Current.RunDate ?? DateTime.Now).ToString("dd/MM/yy", CultureInfo.InvariantCulture);
                break;
            case "acdprotein":
                {
                    var first = profile.Order.FirstOrDefault(e => e.Item is { Master: null } i && i.Type is "sequence" or "seqall" or "seqset" or "seqsetall" or "features");
                    if (first is null)
                        throw new NotSupportedException("$(acdprotein) of a program without a sequence input is not available (B09 WP112r: row R15-12t2).");
                    text = $"$({first.Name}.protein)";
                    break;
                }
            default:
                if (key == program)
                {
                    text = program;
                    break;
                }

                throw new NotSupportedException($"The variable '{key}' of the ACD file is not ported (B09 WP112r: row R15-12t2).");
        }

        if (attribute.Length == 0)
            return text;
        if (!attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return "";
        return text.Length > 0 ? "Y" : "N";
    }
}
