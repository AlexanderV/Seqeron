// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>
/// One item of the ACD list of an EMBOSS program as <c>ajacd.c</c> sees it when it resolves a command-line qualifier: a parameter (<c>[-asequence]</c>), a standard / additional / advanced or general qualifier, or an
/// associated qualifier of a master item (<c>-sbegin1</c> belongs to <c>-asequence</c>; <see cref="PNum"/> = the number of the parameter it is tied to, 0 = unnumbered).
/// </summary>
public sealed class AcdItem(string name, int pnum, bool isParam, string type, AcdItem? master)
{
    public string Name { get; } = name;
    public int PNum { get; } = pnum;
    public bool IsParam { get; } = isParam;
    public string Type { get; } = type;

    /// <summary>The item this one is an associated qualifier of (<c>pa-&gt;Assoc</c>), or null.</summary>
    public AcdItem? Master { get; } = master;

    /// <summary>The associated qualifiers of this item in list order (<c>AssocQuals</c> ... while <c>Assoc</c>).</summary>
    public List<AcdItem> Assoc { get; } = [];

    public bool IsBoolean => Type is "boolean" or "toggle";

    /// <summary>A general qualifier (<c>-auto -stdout ... -version</c>: associated qualifiers of the application).</summary>
    public bool General { get; init; }
}

/// <summary>
/// The qualifier universe of one EMBOSS 6.6.0 program (<see cref="EmbossAcdProfiles"/>: read from <c>&lt;program&gt; -help -verbose</c>): the ACD list the command-line resolver matches a qualifier against.
/// </summary>
public sealed class AcdProfile
{
    /// <summary>All items in the order of <c>acdList</c>: the general qualifiers, then each parameter / qualifier preceded by its associated qualifiers.</summary>
    public IReadOnlyList<AcdItem> List { get; }

    /// <summary>The number of parameters (<c>acdNParam</c>).</summary>
    public int ParamCount { get; }

    /// <summary>The sequence-input parameters (type sequence / seqall / seqset) in parameter order.</summary>
    public IReadOnlyList<AcdItem> Inputs { get; }

    internal AcdProfile(string program, IReadOnlyList<AcdItem> list)
    {
        Program = program;
        List = list;
        ParamCount = list.Count(i => i.IsParam);
        Inputs = [.. list.Where(i => i.IsParam && i.Type is "sequence" or "seqall" or "seqset" or "seqsetall").OrderBy(i => i.PNum)];
    }

    public string Program { get; }

    /// <summary>One entry of <c>acdList</c> as <c>acdFindItem</c> and the variable resolution see it (B09 WP112n, F460): the application, the general qualifiers, <c>today</c>, the items of the ACD file in file order (the associated qualifiers of an item BEFORE it, <c>acdprotein</c> after the first sequence or features input) and the variables.</summary>
    internal sealed record AcdEntry(string Name, int PNum, AcdItem? Item);

    /// <summary>The items of <c>acdList</c> in processing order (<c>acdSetAll</c>).</summary>
    internal IReadOnlyList<AcdEntry> Order { get; init; } = [];

    /// <summary>The line of the ACD file of the application, the variables and the items (<c>acdError</c>: <c>File &lt;acd file&gt; line N: ...</c>; the line of the master for an associated qualifier, of the application for a general qualifier).</summary>
    internal IReadOnlyDictionary<string, int> Lines { get; init; } = new Dictionary<string, int>();

    /// <summary>The line of the ACD file that <c>acdError</c> names while <paramref name="item"/> is processed.</summary>
    internal int LineOf(AcdItem item)
    {
        string name = item.General ? Program : (item.Master ?? item).Name;
        return Lines.GetValueOrDefault(name);
    }

    /// <summary>The items of <c>acdList</c> that are no qualifiers (the application, the variables <c>today</c> and <c>acdprotein</c> and those of the ACD file): <c>acdTestQualC</c> counts them when it decides whether the next token names a qualifier.</summary>
    internal IReadOnlyList<string> Hidden { get; init; } = [];

    /// <summary>
    /// The attribute <c>nullok</c> of an item of a type that has it (<c>acdIsQual</c>: <c>-no&lt;name&gt;</c> gives the empty value instead of dying): true unless the ACD file of the program sets an expression that is false. The expressions
    /// of the ported programs (<c>nullok: "$(plot)"</c> ...) read other items: the value the command line gave them so far, else their default in the ACD file (B09 WP112l, F458).
    /// </summary>
    internal bool NullOk(AcdItem item, AcdCommandLine line)
    {
        bool B(string name, bool dflt)
        {
            var other = List.FirstOrDefault(i => i.Master is null && i.Name == name);
            return other is not null && line.Value(other) is { } v ? AcdCommandLine.TryToBool(v, out bool b) && b : dflt;
        }

        string V(string name, string dflt)
        {
            var other = List.FirstOrDefault(i => i.Master is null && i.Name == name);
            return other is not null && line.Value(other) is { } v ? v : dflt;
        }

        switch (Program + ":" + item.Name)
        {
            case "emma:dendfile": return !B("dendreuse", false);
            // nullok: "@(!$(usermatrix))" with usermatrix = $(pwmatrix) == o, the code of the list value (its code, its description or a prefix of one). mamatrixfile is always nullok: umamatrix compares the code with "own", which no code is
            case "emma:pairwisedatafile": return !IsOwnMatrix(V("pwmatrix", "b"));
            case "polydot:outfeat": return !B("dumpfeat", false);
            case "tcode:outfile": return B("plot", false);
            case "tfscan:custom": return V("menu", "V") != "C";
            case "wordmatch:outfile": return !B("dumpalign", true);
            case "wordmatch:aoutfeat":
            case "wordmatch:boutfeat": return !B("dumpfeat", true);
            default: return true;
        }
    }

    // the value of the list pwmatrix of emma means the code o: the code, or a prefix of the description that no other code starts with
    private static bool IsOwnMatrix(string value) => value.Length > 0 && "own".StartsWith(value, StringComparison.OrdinalIgnoreCase);

    /// <summary>Parses the table lines (<c>P name pnum type</c> | <c>Q name type</c> | <c>G name type</c> | <c>A master name pnum type</c>) of <see cref="EmbossAcdProfiles"/>.</summary>
    internal static AcdProfile Parse(string program, string table)
    {
        var general = new List<AcdItem>();
        var main = new List<AcdItem>();
        var byName = new Dictionary<string, AcdItem>(StringComparer.Ordinal);
        var hidden = new List<string>();
        var lines = new Dictionary<string, int>(StringComparer.Ordinal);
        var nameOrder = new List<string>();
        var tableLines = table.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        foreach (var line in tableLines)
        {
            var f = line.Split(' ');
            switch (f[0])
            {
                case "P":
                    var p = new AcdItem(f[1], int.Parse(f[2], System.Globalization.CultureInfo.InvariantCulture), true, f[3], null);
                    main.Add(p);
                    byName[p.Name] = p;
                    break;
                case "Q":
                    var q = new AcdItem(f[1], 0, false, f[2], null);
                    main.Add(q);
                    byName[q.Name] = q;
                    break;
                case "G":
                    general.Add(new AcdItem(f[1], 0, false, f[2], null) { General = true });
                    break;
                case "H":
                    hidden.Add(f[1]);
                    break;
                case "N":
                    lines[f[1]] = int.Parse(f[2], System.Globalization.CultureInfo.InvariantCulture);
                    nameOrder.Add(f[1]);
                    break;
            }
        }

        foreach (var line in tableLines)
        {
            var f = line.Split(' ');
            if (f[0] == "A")
            {
                var master = byName[f[1]];
                var item = new AcdItem(f[2], int.Parse(f[3], System.Globalization.CultureInfo.InvariantCulture), false, f[4], master);
                master.Assoc.Add(item);
            }
        }

        var list = new List<AcdItem>(general);
        foreach (var item in main)
        {
            list.AddRange(item.Assoc);                  // the associated qualifiers precede their master in acdList (measured: fuzznuc "-se" is ambiguous between "send,sequence")
            list.Add(item);
        }

        // acdList in processing order (acdNewAppl creates the general qualifiers before the application item): the general qualifiers, the application, today, then the items and variables of the ACD file (the associated qualifiers before their item; acdprotein behind the first sequence or features input)
        var order = new List<AcdEntry>();
        order.AddRange(general.Select(g => new AcdEntry(g.Name, 0, g)));
        order.Add(new AcdEntry(program, 0, null));
        order.Add(new AcdEntry("today", 0, null));
        bool proteinAdded = !hidden.Contains("acdprotein");
        foreach (string name in nameOrder.Skip(1))
        {
            if (byName.TryGetValue(name, out var owner))
            {
                order.AddRange(owner.Assoc.Select(a => new AcdEntry(a.Name, a.PNum, a)));
                order.Add(new AcdEntry(owner.Name, owner.PNum, owner));
                if (!proteinAdded && owner.Type is "sequence" or "seqall" or "seqset" or "seqsetall" or "features" or "featuresall")
                {
                    order.Add(new AcdEntry("acdprotein", 0, null));
                    proteinAdded = true;
                }
            }
            else
            {
                order.Add(new AcdEntry(name, 0, null));
            }
        }

        return new AcdProfile(program, list) { Hidden = hidden, Lines = lines, Order = order };
    }
}

public static partial class EmbossAcdProfiles
{
    private static readonly Dictionary<string, AcdProfile> Cache = new(StringComparer.Ordinal);

    /// <summary>The names of the programs with a profile (the 16 ported programs).</summary>
    internal static IEnumerable<string> Programs => Table.Select(t => t.Program);

    /// <summary>The names of the programs with a profile (for the tests of the ACD parser).</summary>
    internal static IEnumerable<string> ProgramNamesForTests => Programs;

    private static readonly string[] SequenceQualifierTable =
    [
        "sbegin integer", "send integer", "sreverse boolean", "sask boolean", "snucleotide boolean", "sprotein boolean", "slower boolean", "supper boolean", "scircular boolean", "squick boolean",
        "sformat string", "iquery string", "ioffset integer", "sdbname string", "sid string", "ufo string", "fformat string", "fopenfile string",
    ];

    /// <summary>A profile with the sequence inputs and the general qualifiers only (no program-specific qualifier): the universe of <see cref="EmbossSequenceQualifiers.Parse(string?, string)"/>, which has no program.</summary>
    internal static AcdProfile SequenceOnly(int inputs)
    {
        var sb = new System.Text.StringBuilder();
        foreach (var g in new[] { "auto", "stdout", "filter", "options", "debug", "verbose", "help", "warning", "error", "fatal", "die", "version" })
            sb.Append("G ").Append(g).Append(" boolean\n");
        var names = inputs == 1 ? new[] { "sequence" } : new[] { "asequence", "bsequence" };
        for (int i = 0; i < inputs; i++)
            sb.Append("P ").Append(names[i]).Append(' ').Append(i + 1).Append(" seqall\n");
        for (int i = 0; i < inputs; i++)
        {
            foreach (var q in SequenceQualifierTable)
            {
                var f = q.Split(' ');
                sb.Append("A ").Append(names[i]).Append(' ').Append(f[0]).Append(' ').Append(i + 1).Append(' ').Append(f[1]).Append('\n');
            }
        }

        return AcdProfile.Parse("sequence", sb.ToString());
    }

    private static readonly AsyncLocal<AcdProfile?> FromFile = new();

    /// <summary>The run of a program whose ACD file is among the files of the run (<c>acd/&lt;program&gt;.acd</c>, B09 WP112u): its profile is the one of that file, not the generated table.</summary>
    internal static IDisposable UseFile(AcdProfile profile)
    {
        var previous = FromFile.Value;
        FromFile.Value = profile;
        return new Restore(() => FromFile.Value = previous);
    }

    private sealed class Restore(Action action) : IDisposable
    {
        public void Dispose() => action();
    }

    /// <summary>The profile of <paramref name="program"/> (case-sensitive EMBOSS name).</summary>
    /// <exception cref="ArgumentException">No profile for this program.</exception>
    internal static AcdProfile Get(string program)
    {
        if (FromFile.Value is { } fromFile && string.Equals(fromFile.Program, program, StringComparison.Ordinal))
            return fromFile;
        lock (Cache)
        {
            if (Cache.TryGetValue(program, out var cached))
                return cached;
            foreach (var (name, items) in Table)
            {
                if (string.Equals(name, program, StringComparison.Ordinal))
                    return Cache[program] = AcdProfile.Parse(name, items);
            }
        }

        throw new ArgumentException($"No ACD profile for the EMBOSS program '{program}'.", nameof(program));
    }
}
