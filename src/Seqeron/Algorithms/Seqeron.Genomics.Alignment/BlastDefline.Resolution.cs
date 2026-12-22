using System.Globalization;

namespace Seqeron.Genomics.Alignment;

public static partial class BlastDefline
{
    /// <summary>
    /// The kinds of identifier that the object manager of the NCBI C++ toolkit (<c>seq_id_tree.cpp</c>, one tree per kind) compares with each other: every text identifier type (<c>gb emb dbj tpg tpe tpd ref sp tr pir prf gpp nat</c>)
    /// is one kind (the type is ignored), the others have a tree of their own.
    /// </summary>
    internal enum ObjectKind
    {
        Local,
        Gibbsq,
        Gibbmt,
        Gi,
        General,
        Pdb,
        Patent,
        Text,
    }

    /// <summary>
    /// An identifier as the object manager compares it (what <c>blastp</c> resolves a sequence by). <paramref name="Text"/> is the local string, the database of a general identifier, the PDB molecule, the patent
    /// country or the accession of a text identifier; <paramref name="Name"/> the tag of a general identifier, the PDB chain, the patent number or the name of a text identifier; <paramref name="Number"/> the number of
    /// a numeric identifier or the sequence number of a patent; <paramref name="Version"/> the version of a text identifier (0 = none); <paramref name="Tag"/> the type of a text identifier (<c>gb</c>, <c>tr</c>, ...).
    /// </summary>
    internal readonly record struct ObjectId(ObjectKind Kind, string Text, string Name, long Number, int Version, string Tag = "");

    internal static ObjectId LocalId(string text) => new(ObjectKind.Local, text, string.Empty, 0, 0);

    /// <summary>The general identifier <c>gnl|db|number</c> (what a <c>makeblastdb</c> database gives its subjects: <c>gnl|BL_ORD_ID|n</c>).</summary>
    internal static ObjectId GeneralId(string database, long tag) => new(ObjectKind.General, database, tag.ToString(CultureInfo.InvariantCulture), 0, 0);

    private static ObjectId ToObjectId(SeqId id)
    {
        switch (id.Type)
        {
            case Kind.Local:
                return LocalId(id.Acc);
            case Kind.Gibbsq:
                return new ObjectId(ObjectKind.Gibbsq, string.Empty, string.Empty, long.Parse(id.Acc, CultureInfo.InvariantCulture), 0, id.Tag.ToLowerInvariant());
            case Kind.Gibbmt:
                return new ObjectId(ObjectKind.Gibbmt, string.Empty, string.Empty, long.Parse(id.Acc, CultureInfo.InvariantCulture), 0);
            case Kind.Gi:
                return new ObjectId(ObjectKind.Gi, string.Empty, string.Empty, long.Parse(id.Acc, CultureInfo.InvariantCulture), 0);
            case Kind.General:
                return new ObjectId(ObjectKind.General, id.Acc, id.Name, 0, 0);
            case Kind.Pdb:
                return new ObjectId(ObjectKind.Pdb, id.Acc, id.Name.Trim(), 0, 0);
            case Kind.Patent:
                return new ObjectId(ObjectKind.Patent, id.Acc, id.Name, id.Version, 0);
            default:
                return new ObjectId(ObjectKind.Text, id.Acc, id.Name, 0, id.Version, id.Tag);
        }
    }

    // CSeq_id_Textseq_Info::ParseAcc: an accession is held packed (as prefix, digit count and number) when it ends in 2 - 12 digits behind a prefix of at most 4 characters (at most 9 significant digits)
    private static bool IsPackable(string accession)
    {
        int len = accession.Length, prefix = len, mostSignificant = -1;
        while (prefix > 0)
        {
            char c = accession[--prefix];
            if (c is >= '1' and <= '9')
                mostSignificant = prefix;
            else if (c != '0')
            {
                prefix++;
                break;
            }
        }

        if (mostSignificant < 0)
            return false;
        int digits = len - prefix, real = len - mostSignificant;
        return digits >= 2 && digits <= 12 && real <= 9 && digits * 2 >= prefix && prefix <= 4;
    }

    /// <summary>
    /// The key a packed text accession is filed under (<c>CSeq_id_Textseq_Info::ParseAcc</c>): the prefix (case-insensitive, up to the digits; zeros that follow a prefix of a long number belong to the prefix), the number of digits and the version when
    /// the identifier has one. The key does not contain the identifier type: gb, emb and dbj live in one tree, so the FIRST identifier the object manager meets under a key decides the type of every later identifier of that key (the report writes
    /// the identifier from its handle). Null when the identifier is not packed (another type, a name, an accession the packing does not take).
    /// </summary>
    internal static string? PackedKey(ObjectId id)
    {
        if (id.Kind != ObjectKind.Text || id.Tag is not ("gb" or "emb" or "dbj") || id.Name.Length != 0 || id.Text.Length == 0)
            return null;
        string acc = id.Text;
        int len = acc.Length, prefix = len, mostSignificant = -1;
        while (prefix > 0)
        {
            char c = acc[--prefix];
            if (c is >= '1' and <= '9')
                mostSignificant = prefix;
            else if (c != '0')
            {
                prefix++;
                break;
            }
        }

        if (mostSignificant < 0)
            return null;
        int digits = len - prefix, real = len - mostSignificant;
        if (digits < 2 || digits > 12 || real > 9 || digits * 2 < prefix || prefix > 4)
            return null;
        if (digits > 6 && real < digits)
        {
            digits = Math.Max(6, real);
            prefix = len - digits;
        }

        if (prefix > 7)
            return null;
        return string.Create(CultureInfo.InvariantCulture, $"{acc[..prefix].ToUpperInvariant()}|{digits}|{id.Version}");
    }

    /// <summary>
    /// What the object manager keeps of the identifiers the run registers: a handle keeps the spelling of the identifier registered FIRST (the subjects register in the order of the run, then the queries; the identifiers of a defline in the
    /// order of the defline), and the report writes every identifier it prints from its handle. Measured: the type of a packed gb / emb / dbj accession (all three share one tree and the packed key holds no type), the name of a named
    /// text identifier (case-insensitive), the country of a patent identifier (case-insensitive).
    /// </summary>
    internal sealed class Registrations
    {
        private readonly Dictionary<string, string> types = new(StringComparer.Ordinal);
        private readonly Dictionary<string, string> names = new(StringComparer.Ordinal);
        private readonly Dictionary<string, string> countries = new(StringComparer.Ordinal);

        public Registrations(IEnumerable<Parsed> inRegistrationOrder)
        {
            foreach (var sequence in inRegistrationOrder)
            {
                foreach (var id in sequence.Registered)
                {
                    if (PackedKey(id) is { } key)
                        types.TryAdd(key, id.Tag);
                    if (NamedKey(id) is { } named)
                        names.TryAdd(named, id.Name);
                    if (id.Kind == ObjectKind.Patent)
                        countries.TryAdd(PatentKey(id), id.Text);
                }
            }
        }

        private static string? NamedKey(ObjectId id)
        {
            if (id.Kind != ObjectKind.Text || id.Name.Length == 0)
                return null;
            string tree = id.Tag == "tr" ? "sp" : id.Tag;
            return string.Create(CultureInfo.InvariantCulture, $"{tree}|{id.Text.ToUpperInvariant()}|{id.Version}|{id.Name.ToUpperInvariant()}");
        }

        private static string PatentKey(ObjectId id) => string.Create(CultureInfo.InvariantCulture, $"{id.Text.ToUpperInvariant()}|{id.Name}|{id.Number}");

        /// <summary>The identifier string and the accession of a hit as the report writes them for the sequence it shows.</summary>
        public (string FastaId, string Accession) Spell(string fastaId, string accession, Parsed shown)
        {
            foreach (var id in shown.Registered)
            {
                if (PackedKey(id) is { } key && types.TryGetValue(key, out var tag) && tag != id.Tag)
                {
                    string text = id.Version > 0 ? string.Create(CultureInfo.InvariantCulture, $"{id.Text}.{id.Version}") : id.Text;
                    string old = $"{id.Tag}|{text}|";
                    int at = fastaId.StartsWith(old, StringComparison.Ordinal) ? 0 : fastaId.IndexOf("|" + old, StringComparison.Ordinal) + 1;
                    if (at > 0 || fastaId.StartsWith(old, StringComparison.Ordinal))
                        fastaId = string.Concat(fastaId.AsSpan(0, at), tag, fastaId.AsSpan(at + id.Tag.Length));
                }

                if (NamedKey(id) is { } named && names.TryGetValue(named, out var name) && !string.Equals(name, id.Name, StringComparison.Ordinal) && fastaId.EndsWith("|" + id.Name, StringComparison.Ordinal))
                {
                    fastaId = string.Concat(fastaId.AsSpan(0, fastaId.Length - id.Name.Length), name);
                    if (string.Equals(accession, id.Name, StringComparison.Ordinal))
                        accession = name;
                }

                if (id.Kind == ObjectKind.Patent && countries.TryGetValue(PatentKey(id), out var country) && !string.Equals(country, id.Text, StringComparison.Ordinal))
                {
                    string old = $"pat|{id.Text}|{id.Name}|{id.Number}";
                    if (fastaId.EndsWith(old, StringComparison.Ordinal))
                    {
                        fastaId = string.Concat(fastaId.AsSpan(0, fastaId.Length - old.Length), $"pat|{country}|{id.Name}|{id.Number}");
                        if (string.Equals(accession, $"{id.Text}{id.Name}_{id.Number}", StringComparison.Ordinal))
                            accession = $"{country}{id.Name}_{id.Number}";
                    }
                }
            }

            return (fastaId, accession);
        }
    }

    // a text identifier with an accession but no name is a packed handle; the packed handles of gb, emb and dbj live in one tree (so they are one handle), every other type has a tree of its own
    private static string StrictType(ObjectId id) => id.Name.Length == 0 && id.Text.Length > 0 && id.Tag != "tr" && IsPackable(id.Text) && id.Tag is "gb" or "emb" or "dbj" ? "gb" : id.Tag;

    // the trees the object manager searches together for the display of a sequence (weak matching)
    private static string DisplayGroup(string tag) => tag switch
    {
        "gb" or "emb" or "dbj" or "tpg" or "tpe" or "tpd" or "gpp" or "nat" => "gb",
        "sp" or "tr" => "sp",
        _ => tag,
    };

    private static bool SameNonText(ObjectId a, ObjectId b)
    {
        switch (a.Kind)
        {
            case ObjectKind.Local:
                return string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase);
            case ObjectKind.Gibbsq:
            case ObjectKind.Gibbmt:
            case ObjectKind.Gi:
                return a.Number == b.Number;
            case ObjectKind.General:
                return string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase) && string.Equals(a.Name, b.Name, StringComparison.OrdinalIgnoreCase);
            default:
                return a.Kind == ObjectKind.Pdb
                    ? a.Text == b.Text && a.Name == b.Name
                    : string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase) && a.Name == b.Name && a.Number == b.Number;
        }
    }

    /// <summary>
    /// Whether two identifiers are one handle of the object manager (<c>CSeq_id_Handle</c> equality, what a <c>blastp</c> search resolves the residues of a sequence by): the same kind and the same value, with these relaxations measured
    /// from the program: local strings, the database and tag of a general identifier and the country of a patent ignore case; a text identifier needs the same type (the packed accessions of gb, emb and dbj are one handle), accession (case-insensitive),
    /// version and name (case-insensitive); the PDB molecule and chain are case-sensitive.
    /// </summary>
    internal static bool SameHandle(ObjectId a, ObjectId b)
    {
        if (a.Kind != b.Kind)
            return false;
        if (a.Kind != ObjectKind.Text)
            return SameNonText(a, b);
        return a.Version == b.Version && StrictType(a) == StrictType(b)
            && string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase) && string.Equals(a.Name, b.Name, StringComparison.OrdinalIgnoreCase);
    }

    // the iteration of a query and the join of consecutive alignments of the hit list compare PDB identifiers by the molecule and read a blank chain as "any chain" (measured: pdb|2xyz| and pdb|2xyzZ are one sequence there and two for the search and
    // the hit of a query, and two for the lookup of a subject among the subjects named earlier, which are not consecutive)
    private static bool SamePdbMolecule(ObjectId a, ObjectId b) => a.Text == b.Text && (a.Name == b.Name || a.Name.Length == 0 || b.Name.Length == 0);

    /// <summary>
    /// Whether two queries are one sequence for the iteration of the report (<c>Iteration_query-ID</c>, title and length): the relation of <see cref="SameHandle"/> for every kind but the text identifiers, which match across the types
    /// of a tree group (gb emb dbj tpg tpe tpd gpp nat; sp tr), by accession (case-insensitive; both versions equal or one missing) or, when not both have an accession, by name.
    /// </summary>
    internal static bool SameIteration(ObjectId a, ObjectId b)
    {
        if (a.Kind != b.Kind)
            return false;
        if (a.Kind == ObjectKind.Pdb)
            return SamePdbMolecule(a, b);
        if (a.Kind != ObjectKind.Text)
            return SameNonText(a, b);
        if (DisplayGroup(a.Tag) != DisplayGroup(b.Tag))
            return false;
        // CTextseq_id::Match: the accessions when both have one, else the names (each with the versions when both have one)
        bool sameVersion = a.Version == 0 || b.Version == 0 || a.Version == b.Version;
        if (a.Text.Length > 0 && b.Text.Length > 0)
            return string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase) && sameVersion;
        return a.Name.Length > 0 && b.Name.Length > 0 && string.Equals(a.Name, b.Name, StringComparison.OrdinalIgnoreCase) && sameVersion;
    }

    /// <summary>
    /// Whether the report names the sequence registered under <paramref name="registered"/> for the subject that is looked up by <paramref name="asked"/> (<c>GetMatchingHandles</c> with weak matching: every text identifier type is searched):
    /// the relation of <see cref="SameHandle"/> for every kind but the text identifiers, which match by accession (case-insensitive) when the asked identifier has no version or the same version, or, when not both have an accession, by name.
    /// </summary>
    internal static bool SameHit(ObjectId asked, ObjectId registered)
    {
        if (asked.Kind != registered.Kind)
            return false;
        if (asked.Kind != ObjectKind.Text)
            return SameNonText(asked, registered);
        if (asked.Text.Length > 0 && registered.Text.Length > 0)
            return string.Equals(asked.Text, registered.Text, StringComparison.OrdinalIgnoreCase) && (asked.Version == 0 || asked.Version == registered.Version);
        return asked.Name.Length > 0 && registered.Name.Length > 0 && string.Equals(asked.Name, registered.Name, StringComparison.OrdinalIgnoreCase);
    }

    /// <summary>
    /// Whether two subjects are one sequence for the hit list of the report (<c>CSeq_id::CompareOrdered</c> equal): the same identifier type (<c>sp</c> and <c>tr</c> are one type), the same accession (case-insensitive) with the same version
    /// (both without a version, or both with one), the names counting only when there is no version; every other kind as <see cref="SameHandle"/>.
    /// </summary>
    internal static bool SameOrdered(ObjectId a, ObjectId b)
    {
        if (a.Kind != b.Kind)
            return false;
        if (a.Kind != ObjectKind.Text)
            return SameNonText(a, b);
        if (!string.Equals(a.Tag is "tr" ? "sp" : a.Tag, b.Tag is "tr" ? "sp" : b.Tag, StringComparison.Ordinal))
            return false;
        bool acc = a.Text.Length > 0 || b.Text.Length > 0;
        if (acc && !string.Equals(a.Text, b.Text, StringComparison.OrdinalIgnoreCase))
            return false;
        if (a.Version != b.Version)
            return false;
        return (acc && a.Version != 0) || string.Equals(a.Name, b.Name, StringComparison.OrdinalIgnoreCase);
    }

    /// <summary>The relations a sequence is looked up by: the residues of the search, the iteration of a query, the hit of a subject, the hit list of the subjects.</summary>
    internal enum Relation
    {
        Search,
        Iteration,
        Hit,
        Ordered,
    }

    /// <summary>
    /// The query a subject is read as when no query holds its very handle: among the queries that one of its identifiers matches (<see cref="SameHit"/>), the one that carries the same name as the subject has; else the last one (the object
    /// manager walks the matching handles in the order of their memory addresses, which no input determines: where several queries match, the choice is the one the program makes in most runs). The result is the first query of that handle,
    /// or the subject itself.
    /// </summary>
    internal static int ResolveMatching(IReadOnlyList<Parsed> sequences, int subject, int queries, IReadOnlyList<int> handleOwner)
    {
        var asked = sequences[subject].Asked;
        if (asked is null)
            return subject;
        int chosen = -1;
        bool named = false, viaHandle = false;
        int chosenRank = 0;
        for (int k = 0; k < queries; k++)
        {
            foreach (var id in sequences[k].Registered)
            {
                if (!SameHit(asked.Value, id))
                    continue;
                bool sameName = asked.Value.Name.Length > 0 && string.Equals(asked.Value.Name, id.Name, StringComparison.OrdinalIgnoreCase);
                int rank = MatchRank(id);
                // the same name first; then the rank of the matched identifier (see MatchRank; measured over every pair of types, in both orders, with and without unrelated sequences in the run); else the last
                if (chosen < 0 || (sameName && !named) || (sameName == named && rank >= chosenRank))
                {
                    chosen = k;
                    named = sameName;
                    chosenRank = rank;
                    viaHandle = sequences[k].Asked is { } handle && handle.Equals(id);
                }

                break;
            }
        }

        // a match through the identifier the query is looked up by reads the first query of that handle; a match through another identifier of the query names that query
        if (chosen < 0)
            return subject;
        return viaHandle ? handleOwner[chosen] : chosen;
    }

    // the rank of an identifier among the identifiers that match a subject (measured over every pair, in both orders, on runs whose answer does not change with the heap): a swiss-prot / trembl identifier and a text identifier that has both an
    // accession and a name or whose accession cannot be packed (an object that holds its own accession) win against one with a packed accession only, which wins against one that is matched by its name alone; of equal rank the later one wins
    private static int MatchRank(ObjectId id)
    {
        if (id.Kind != ObjectKind.Text)
            return 1;
        if (id.Text.Length == 0)
            return 0;
        return DisplayGroup(id.Tag) == "sp" || id.Name.Length > 0 || !IsPackable(id.Text) ? 2 : 1;
    }

    // the order of the identifier choices (CSeq_id::E_Choice) that CSeq_id::CompareOrdered compares first
    private static int ChoiceOrder(ObjectId id) => id.Kind switch
    {
        ObjectKind.Local => 1,
        ObjectKind.Gibbsq => 2,
        ObjectKind.Gibbmt => 3,
        ObjectKind.Patent => 9,
        ObjectKind.General => 11,
        ObjectKind.Gi => 12,
        ObjectKind.Pdb => 15,
        _ => id.Tag switch
        {
            "gb" => 5,
            "emb" => 6,
            "pir" => 7,
            "sp" or "tr" => 8,
            "ref" => 10,
            "dbj" => 13,
            "prf" => 14,
            "tpg" => 16,
            "tpe" => 17,
            "tpd" => 18,
            "gpp" => 19,
            _ => 20,
        },
    };

    /// <summary>A defined order of identifiers (<c>CSeq_id::CompareOrdered</c>): the identifier type, then the content, the accession (case-insensitive) before the version before the name.</summary>
    internal static int CompareOrdered(ObjectId a, ObjectId b)
    {
        int c = ChoiceOrder(a).CompareTo(ChoiceOrder(b));
        if (c != 0)
            return c;
        c = string.Compare(a.Text, b.Text, StringComparison.OrdinalIgnoreCase);
        if (c == 0)
            c = a.Number.CompareTo(b.Number);
        if (c == 0)
            c = a.Version.CompareTo(b.Version);
        return c != 0 ? c : string.Compare(a.Name, b.Name, StringComparison.OrdinalIgnoreCase);
    }

    /// <summary>
    /// The subject that the report names for <paramref name="subject"/> among the subjects <paramref name="first"/> .. <paramref name="end"/>: of those that hold its very handle among their identifiers (itself included), the one whose
    /// own identifier sorts lowest. Of equals the object manager takes the one whose registration comes first in its memory, which no input determines; measured on runs that move nothing else of the heap (an unrelated sequence in front of
    /// the subjects, behind them, of the queries): the second of them only when subjects of other kinds alone stand in front of the first one (see SecondOfEquals), else the first of them.
    /// </summary>
    internal static int ResolveHolder(IReadOnlyList<Parsed> sequences, int subject, int first, int end)
    {
        var asked = sequences[subject].Asked;
        if (asked is null)
            return subject;
        var tied = new List<int>();
        for (int k = first; k < end; k++)
        {
            if (sequences[k].Asked is not { } own || !(k == subject || sequences[k].Registered.Any(id => SameHandle(asked.Value, id))))
                continue;
            int order = tied.Count == 0 ? -1 : CompareOrdered(own, sequences[tied[0]].Asked!.Value);
            if (order < 0)
            {
                tied.Clear();
                tied.Add(k);
            }
            else if (order == 0)
                tied.Add(k);
        }

        // the second of the equals when subjects stand in front of the first one and none of them has an identifier of the kind below (a text identifier with an accession, a general one, a <c>gibbsq</c> one)
        bool others = false, kind = false;
        for (int k = first; k < tied[0]; k++)
        {
            if (sequences[k].Asked is { } own && SecondOfEquals(own, BlastMolecule.Unknown))
                kind = true;
            else
                others = true;
        }

        return tied.Count > 1 && others && !kind && SecondOfEquals(asked.Value, sequences[tied[0]].Molecule) ? tied[1] : tied[0];
    }

    // the identifiers whose equal holders the object manager resolves to the second one (measured, see ResolveHolder): a text identifier with an accession of two or more trailing digits (not a swiss-prot / trembl one), a general identifier
    // and a <c>gibbsq</c> one, of a sequence that is no nucleotide one
    private static bool SecondOfEquals(ObjectId id, BlastMolecule molecule)
    {
        if (molecule == BlastMolecule.Nucleotide)
            return false;
        switch (id.Kind)
        {
            case ObjectKind.General:
                return true;
            case ObjectKind.Gibbsq:
                return id.Tag == "gibbsq";
            case ObjectKind.Text:
                int digits = 0;
                while (digits < id.Text.Length && char.IsAsciiDigit(id.Text[id.Text.Length - 1 - digits]))
                    digits++;
                return digits >= 2 && id.Tag is not ("sp" or "tr" or "pir" or "prf");
            default:
                return false;
        }
    }

    /// <summary>The first sequence of <paramref name="sequences"/> (in the order the object manager registered them) that holds an identifier <paramref name="sequence"/> is looked up by, or the sequence itself.</summary>
    /// <param name="sequences">The sequences in registration order.</param>
    /// <param name="sequence">The index of the sequence that is looked up.</param>
    /// <param name="first">The first index of the scope that is searched (a search scope holds only the queries or only the subjects).</param>
    /// <param name="end">The end (exclusive) of the scope that is searched; a sequence that finds none in <c>[first, end)</c> is its own result.</param>
    /// <param name="relation">The relation the identifiers are compared by.</param>
    /// <param name="candidate">An optional filter of the indexes that are looked at.</param>
    internal static int ResolveIndex(IReadOnlyList<Parsed> sequences, int sequence, int first, int end, Relation relation, Func<int, bool>? candidate = null)
    {
        var asked = sequences[sequence].Asked;
        if (asked is null)
            return sequence;
        for (int k = first; k < end && (k != sequence || candidate is not null); k++)
        {
            if (k == sequence || (candidate is not null && !candidate(k)))
                continue;
            // the hit list compares a text identifier that has an accession with every identifier of the named subject, any other kind (a text identifier that has a name only included) only with the identifier the subject is looked up by (measured)
            bool askedOnly = relation == Relation.Ordered && (asked.Value.Kind != ObjectKind.Text || asked.Value.Text.Length == 0);
            foreach (var id in askedOnly && sequences[k].Asked is { } named ? [named] : sequences[k].Registered)
            {
                // the iteration matches the identifier a query is looked up by across the types of a tree group (SameIteration), every other identifier of the query only as the very same handle (measured: gb|ACC.1| of a query whose best identifier is another one is not matched by tpg|ACC| or gb|ACC|)
                if (relation switch { Relation.Search => SameHandle(asked.Value, id), Relation.Iteration => sequences[k].Asked is { } own && own.Equals(id) ? SameIteration(asked.Value, id) : SameHandle(asked.Value, id), Relation.Ordered => SameOrdered(asked.Value, id), _ => SameHit(asked.Value, id) })
                    return k;
            }
        }

        return sequence;
    }
}
