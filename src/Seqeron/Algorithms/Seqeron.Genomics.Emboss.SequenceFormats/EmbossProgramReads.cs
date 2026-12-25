// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (the application sources carry the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The items the programs ask of their ACD file (<c>ajAcdGet*</c>): an ACD file of the run that lacks one of them, or declares it with another type, ends the program when it asks for it
/// (<c>acdGetValueNumC</c>: <c>ajDie</c>), after the library has set every item of the file (the files the outputs opened exist).
/// </summary>
internal static partial class EmbossProgramReads
{
    /// <summary>The death message of the first item of <paramref name="program"/> that the ACD file of the run does not give it; null = every item the program reads is there.</summary>
    public static string? Failure(string program, AcdFile acd, EmbossAcdArgs a)
    {
        if (!Table.TryGetValue(program, out string? reads))
            return null;
        foreach (string read in reads.Split(' ', StringSplitOptions.RemoveEmptyEntries))
        {
            string[] parts = read.Split(':');
            if ((parts.Length < 3 || Holds(parts[2], a)) && Failure(acd, parts[0], parts[1]) is { } message)
                return message;
        }

        return null;
    }

    // acdGetValueNumC: the number at the end of the name is the parameter number (acdTokenToLowerS); every entry of the list with the token (the sections are passed over) must be an item of the type
    private static string? Failure(AcdFile acd, string name, string type)
    {
        string token = name.TrimEnd('0', '1', '2', '3', '4', '5', '6', '7', '8', '9');
        int number = token.Length < name.Length ? int.Parse(name[token.Length..], System.Globalization.CultureInfo.InvariantCulture) : 0;
        bool found = false;
        foreach (var node in acd.List.Where(n => !n.IsStype && n.Token == token))
        {
            if (!node.IsQtype)
                return $"Died: Unknown qualifier '-{token}'";
            if (node.TypeName != type)
                return $"Died: Value for '-{token}' is not of type {type} (found type {node.TypeName})";
            if (node.PNum == number)
                return null;
            found |= number == 0;
        }

        return found ? null : $"Died: Qualifier '-{token}' not found";
    }

    // the condition of the program under which it makes the call
    private static bool Holds(string condition, EmbossAcdArgs a) => condition switch
    {
        "menu" => a.List("menu", "V", "F:fungi,I:insect,P:plant,V:vertebrate,O:other,C:Custom", 1, 1, ",")[0].StartsWith('C'),
        "dumpalign" => a.Bool("dumpalign", true),
        "dumpfeat" => a.Bool("dumpfeat", true),
        "vectors" => !a.Bool("readfile", true) || !string.IsNullOrEmpty(a.Raw("vectorsfile")),       // else "vectors file not found" comes first
        _ => throw new InvalidOperationException($"Unknown condition '{condition}' of a read."),
    };
}
