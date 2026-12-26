// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>Lookups in the tables of the ACD library (<c>acdFindType</c>, <c>acdFindAttr</c>, <c>acdFindAssoc</c>; B09 WP112u, F477).</summary>
internal static partial class EmbossAcdLibrary
{
    /// <summary>The keywords of the ACD language that are not items (<c>acdKeywords</c>): their attribute tables.</summary>
    internal static IReadOnlyList<AttrDef> KeywordAttributes(string keyword) => keyword switch
    {
        "application" => ApplAttrs,
        "variable" => VarAttrs,
        "relations" => RelAttrs,
        "section" => SecAttrs,
        "endsection" => EndsecAttrs,
        _ => [],
    };

    /// <summary>The attributes every item has (<c>acdAttrDef</c>), in the order of the library (<c>DEF_DEFAULT</c> ... <c>DEF_COMMENT</c>).</summary>
    internal static IReadOnlyList<AttrDef> DefaultAttributes => DefAttrs;

    /// <summary>The general qualifiers (<c>acdQualAppl</c>: <c>-auto -stdout ... -version</c>).</summary>
    internal static IReadOnlyList<QualDef> GeneralQualifiers => ApplQuals;

    /// <summary>The aliases of attribute names (<c>acdAttrAlias</c>).</summary>
    internal static string AttributeAlias(string name)
    {
        foreach (var (old, @new) in AttrAliasTable)
            if (old == name)
                return @new;
        return name;
    }

    internal static TypeDef? FindTypeExact(string name) => TypeTable.FirstOrDefault(t => t.Name == name);

    /// <summary>The type of an item by its name or an unambiguous abbreviation (<c>acdFindTypeC</c>); null when it is unknown or ambiguous.</summary>
    internal static TypeDef? FindType(string name, out List<string> ambiguous)
    {
        ambiguous = [];
        foreach (var t in TypeTable)
            if (t.Name == name)
                return t;
        var found = TypeTable.Where(t => t.Name.StartsWith(name, StringComparison.Ordinal)).ToList();
        ambiguous = [.. found.Select(t => t.Name)];
        return found.Count == 1 ? found[0] : null;
    }

    internal static IReadOnlyList<TypeDef> Types => TypeTable;

    /// <summary>The index of the attribute <paramref name="name"/> in <paramref name="table"/> (<c>acdFindAttr</c>: the exact name, else the only attribute that has it as its prefix); -1 when there is none or several (the library warns then).</summary>
    internal static int FindAttribute(IReadOnlyList<AttrDef> table, string name, List<string>? ambiguous = null)
    {
        for (int i = 0; i < table.Count; i++)
            if (table[i].Name == name)
                return i;
        int found = -1, count = 0;
        for (int i = 0; i < table.Count; i++)
        {
            if (table[i].Name.StartsWith(name, StringComparison.Ordinal))
            {
                count++;
                found = i;
                ambiguous?.Add(table[i].Name);
            }
        }

        return count == 1 ? found : -1;
    }
}
