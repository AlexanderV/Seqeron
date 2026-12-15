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
/// defined (the substitution of its value or of a calculated attribute) and the functions <c>@(...)</c> need the processed values of the ACD items (row R15-12t): the port refuses them with <see cref="NotSupportedException"/>.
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
    /// <exception cref="NotSupportedException">The reference names an item that is already defined (row R15-12t).</exception>
    public static string Resolve(string program, AcdProfile profile, AcdItem current, string value)
    {
        string v = value;
        for (Match m = Reference.Match(v); m.Success; m = Reference.Match(v))
        {
            string token = m.Groups[2].Value;
            int dot = token.IndexOf('.', StringComparison.Ordinal);
            string name = dot > 0 ? token[..dot] : token;
            string result = Attribute(program, profile, current, name);
            v = m.Groups[1].Value + result + v[(m.Index + m.Length)..];
        }

        if (Function.IsMatch(v))
            throw new NotSupportedException("A function reference @(...) in a value (acdFunResolve: plus, minus, star, div, not, equal, notequal, greater, lesser, or, and, cond, oneof, case, filename, exists, value) is not ported (B09 WP112n, F460: row R15-12t).");
        return v;
    }

    private static readonly Regex Function = new(@"^(.*)\@\(([^()]+)\)", RegexOptions.CultureInvariant);

    private static string Attribute(string program, AcdProfile profile, AcdItem current, string name)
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

        string file = AcdDirectory + program + ".acd";
        int line = profile.LineOf(current);
        if (found is null)
        {
            messages.Add($"Error: File {file} line {line}: Failed to resolve variable '{name}'\n");
            throw new EmbossAcdDieException(messages);
        }

        // the value of an item is set when the library processes it (ValStr); the application, today, acdprotein and the variables of the ACD file are set from the start
        int here = profile.Order.ToList().FindIndex(e => ReferenceEquals(e.Item, current));
        if (found.Item is not null && index >= here)
        {
            messages.Add($"Error: File {file} line {line}: Variable '{name}' not yet defined\n");
            throw new EmbossAcdDieException(messages);
        }

        throw new NotSupportedException($"The variable '$({name})' names the item '{found.Name}', which is already defined: its value and the calculated attributes of the ACD items are not ported (B09 WP112n, F460: row R15-12t).");
    }
}
