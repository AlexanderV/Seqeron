using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// What the FASTA reader of <c>blastp</c> makes of a defline: the sequence identifiers and the title that the XML report prints
/// (<c>Iteration_query-ID</c> / <c>Iteration_query-def</c>, <c>Hit_id</c> / <c>Hit_def</c> / <c>Hit_accession</c>). Without <c>-parse_deflines</c> the whole defline
/// is the title (white space squeezed) and the identifier is a local one (<c>Query_N</c>, the first word of a <c>-subject</c> sequence); with it
/// the first word is read as one or more NCBI sequence identifiers and the rest is the title ("unnamed protein product" when there is none).
/// The identifier grammar is that of <c>CSeq_id::ParseIDs</c> (NCBI C++ toolkit 2.12.0, <c>seqloc/Seq_id.cpp</c>): a three or four character tag before the first bar
/// (<c>lcl</c>, <c>gnl</c>, <c>gi</c>, <c>gb</c>, <c>emb</c>, <c>dbj</c>, <c>ref</c>, <c>sp</c>, <c>tr</c>, <c>pir</c>, <c>prf</c>, <c>gpp</c>, <c>pdb</c>; an unknown tag with two fields is a general identifier), otherwise a bare
/// word that is a local identifier unless it looks like a PDB or Swiss-Prot accession. Identifier types the engine does not model (patents, TPA, GIIM, bbs/bbm, named annotation) and bare
/// words that the accession table of the toolkit would classify are refused with <see cref="NotSupportedException"/>.
/// </summary>
public static class BlastDefline
{
    /// <summary>The identifier and the title of one defline.</summary>
    /// <param name="Label">The label of the best identifier (what <c>Iteration_query-ID</c> prints: the accession with its version, <c>db:tag</c>, <c>MOL_CHAIN</c>, the local string).</param>
    /// <param name="FastaId">All identifiers in FASTA form (what <c>Hit_id</c> prints), e.g. <c>gi|43960|ref|NP_043960.1|</c>.</param>
    /// <param name="Accession">The accession of the best identifier without version (what <c>Hit_accession</c> prints).</param>
    /// <param name="Title">The title.</param>
    public sealed record Parsed(string Label, string FastaId, string Accession, string Title);

    /// <summary>The title shown for a defline without a description under <c>-parse_deflines</c>.</summary>
    public const string NoTitle = "unnamed protein product";

    private enum Kind
    {
        NotSet,
        Local,
        Gi,
        General,
        Genbank,
        Embl,
        Ddbj,
        Other,
        Swissprot,
        Pir,
        Prf,
        Gpipe,
        Pdb,
        Unsupported,
    }

    private sealed class SeqId
    {
        public Kind Type;
        public string Tag = string.Empty; // the FASTA tag as printed (lower case); sp or tr for Swiss-Prot
        public string Acc = string.Empty; // accession / local string / gi number / database / pdb molecule
        public string Name = string.Empty; // name / general tag / pdb chain
        public int Version;
    }

    /// <summary>White space runs squeezed to one blank, ends trimmed.</summary>
    public static string Squeeze(string text)
    {
        var sb = new StringBuilder(text.Length);
        bool pendingSpace = false;
        foreach (char c in text)
        {
            if (char.IsWhiteSpace(c))
            {
                pendingSpace = sb.Length > 0;
                continue;
            }

            if (pendingSpace)
                sb.Append(' ');
            pendingSpace = false;
            sb.Append(c);
        }

        return sb.ToString();
    }

    /// <summary>The local identifier (<c>Query_N</c>) and the title of a sequence read without <c>-parse_deflines</c>.</summary>
    public static Parsed Unparsed(string defline, string localId) => new(localId, localId, localId, Squeeze(defline));

    /// <summary>The first word of a defline, the identifier of a <c>-subject</c> sequence read without <c>-parse_deflines</c> (<c>Hit_id</c>); the accession is <c>Subject_N</c>.</summary>
    public static Parsed UnparsedSubject(string defline, int ordinal)
    {
        string title = Squeeze(defline);
        int space = title.IndexOf(' ', StringComparison.Ordinal);
        string first = space < 0 ? title : title[..space];
        return new Parsed(first, first, $"Subject_{ordinal}", title);
    }

    /// <summary>A defline read with <c>-parse_deflines</c>.</summary>
    /// <exception cref="ArgumentException">The first word is not a valid sequence identifier (the program refuses it).</exception>
    /// <exception cref="NotSupportedException">An identifier form the engine does not model.</exception>
    public static Parsed Parse(string defline)
    {
        string text = Squeeze(defline);
        int space = text.IndexOf(' ', StringComparison.Ordinal);
        string word = space < 0 ? text : text[..space];
        string description = space < 0 ? string.Empty : text[(space + 1)..];
        if (word.Length == 0)
            throw new ArgumentException("Empty sequence identifier.");
        if (word[0] == '|')
            throw new ArgumentException($"'{word}' is not a valid local ID");
        var ids = ParseIds(word);
        var best = ids[0];
        int bestScore = BlastScore(best);
        foreach (var id in ids.Skip(1))
        {
            int s = BlastScore(id);
            if (s < bestScore)
            {
                best = id;
                bestScore = s;
            }
        }

        string title = description;
        if (title.Length == 0)
            title = best.Type == Kind.Pdb && best.Name.Length > 0 ? $"Chain {best.Name}" : NoTitle;
        return new Parsed(Label(best), string.Join('|', ids.Select(FastaString)), Accession(best), title);
    }

    // the type of a FASTA tag (CSeq_id::WhichInverseSeqId, case-insensitive)
    private static Kind Which(string tag) => tag.ToLowerInvariant() switch
    {
        "lcl" => Kind.Local,
        "gi" => Kind.Gi,
        "gnl" => Kind.General,
        "gb" => Kind.Genbank,
        "emb" => Kind.Embl,
        "dbj" => Kind.Ddbj,
        "ref" => Kind.Other,
        "sp" or "tr" => Kind.Swissprot,
        "pir" => Kind.Pir,
        "prf" => Kind.Prf,
        "gpp" => Kind.Gpipe,
        "pdb" => Kind.Pdb,
        "bbs" or "bbm" or "gim" or "gibbsq" or "nat" or "pat" or "pgp" or "tpg" or "tpe" or "tpd" => Kind.Unsupported,
        _ => Kind.NotSet,
    };

    // s_HasFastaTag: a bar after two or three characters with content after it
    private static bool HasFastaTag(string s) => (s.Length > 3 && s[2] == '|') || (s.Length > 4 && s[3] == '|');

    // CSeq_id::ParseIDs
    private static List<SeqId> ParseIds(string word)
    {
        var ids = new List<SeqId>();
        if (!HasFastaTag(word))
        {
            ids.Add(ParseBare(word));
            return ids;
        }

        var pieces = new List<string>(word.Split('|'));
        var type = Which(pieces[0]);
        string variantTag = pieces[0];
        if (type == Kind.NotSet)
        {
            if (pieces.Count == 2)
                type = Kind.General;
            variantTag = "gnl";
        }
        else
        {
            pieces.RemoveAt(0);
        }

        while (pieces.Count > 0)
        {
            var id = new SeqId();
            if (type != Kind.NotSet)
                type = ReadFields(id, pieces, type, variantTag);
            if (type == Kind.NotSet && pieces.Count > 0)
            {
                type = Which(pieces[0]);
                if (type == Kind.NotSet)
                    throw new ArgumentException($"Could not construct seq-id from '{word}'.");
            }

            if (type != Kind.NotSet && type != Kind.Unsupported && pieces.Count > 0)
            {
                variantTag = pieces[0];
                pieces.RemoveAt(0);
            }

            if (id.Type == Kind.NotSet)
                throw new ArgumentException($"Could not construct seq-id from '{word}'.");
            ids.Add(id);
        }

        return ids;
    }

    // CSeq_id::x_Init: reads the fields of one identifier from the front of the pieces and returns the type of the next identifier when a tag was met
    private static Kind ReadFields(SeqId id, List<string> pieces, Kind type, string variantTag)
    {
        if (type == Kind.Unsupported)
            throw new NotSupportedException($"The identifier type '{variantTag}' is not modelled by the engine (patent, TPA, GIIM, bbs/bbm and named-annotation identifiers).");
        int min, max;
        switch (type)
        {
            case Kind.Local:
            case Kind.Gi:
                min = max = 1;
                break;
            case Kind.General:
                min = max = 2;
                break;
            default:
                min = 1;
                max = 2;
                break;
        }

        var fields = new string[3] { string.Empty, string.Empty, string.Empty };
        Kind next = Kind.NotSet;
        for (int i = 0; i < max; i++)
        {
            if (pieces.Count == 0)
            {
                if (i >= min)
                    break;
                throw new ArgumentException($"Not enough fields for an identifier of type {type}.");
            }

            if (i >= min && pieces.Count > 1 && pieces[0].Length is 2 or 3 && (next = Which(pieces[0])) != Kind.NotSet)
            {
                var next2 = pieces[1].Length is 2 or 3 ? Which(pieces[1]) : Kind.NotSet;
                if (next2 == Kind.NotSet)
                    break;
                next = next2;
            }

            fields[i] = pieces[0];
            pieces.RemoveAt(0);
        }

        while (pieces.Count > 0 && pieces[0].Length == 0)
            pieces.RemoveAt(0);
        if (type == Kind.Pdb)
        {
            if (fields[0].Length < 4 || (fields[0].Length > 5 && (fields[1].Length > 0 || "|-_".IndexOf(fields[0][4], StringComparison.Ordinal) < 0)))
                throw new ArgumentException($"Malformatted PDB ID {fields[0]}");
            if (fields[0].Length > 4 && fields[1].Length == 0)
            {
                fields[1] = fields[0].Length > 5 ? fields[0][5..] : fields[0][4..];
                fields[0] = fields[0][..4];
            }
        }

        Fill(id, type, variantTag, fields[0].Trim(), fields[1]);
        return next;
    }

    private static void Fill(SeqId id, Kind type, string variantTag, string acc, string name)
    {
        id.Type = type;
        id.Tag = type == Kind.Swissprot ? variantTag.ToLowerInvariant() : TagOf(type);
        switch (type)
        {
            case Kind.Local:
                id.Acc = acc;
                break;
            case Kind.Gi:
                if (acc.Length == 0 || !acc.All(char.IsAsciiDigit))
                    throw new ArgumentException($"Negative, excessively large, or non-numeric GI {acc}");
                id.Acc = acc;
                break;
            case Kind.General:
            case Kind.Pdb:
                id.Acc = acc;
                id.Name = name.Trim();
                break;
            default:
                // text identifiers: accession with an optional version, name
                string a = acc;
                int dot = a.IndexOf('.', StringComparison.Ordinal);
                if (dot >= 0 && type is not Kind.Pir and not Kind.Prf)
                {
                    string v = a[(dot + 1)..];
                    if (!int.TryParse(v, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int ver) || ver <= 0)
                        throw new ArgumentException($"Version embedded in accession {a} is not a positive integer");
                    id.Version = ver;
                    a = a[..dot];
                }

                id.Acc = a;
                id.Name = name.Trim();
                break;
        }
    }

    private static string TagOf(Kind type) => type switch
    {
        Kind.Local => "lcl",
        Kind.Gi => "gi",
        Kind.General => "gnl",
        Kind.Genbank => "gb",
        Kind.Embl => "emb",
        Kind.Ddbj => "dbj",
        Kind.Other => "ref",
        Kind.Swissprot => "sp",
        Kind.Pir => "pir",
        Kind.Prf => "prf",
        Kind.Gpipe => "gpp",
        Kind.Pdb => "pdb",
        _ => string.Empty,
    };

    // a bare word (no tag): a PDB or Swiss-Prot accession by CSeq_id::x_IdentifyAccession, else a local identifier
    private static SeqId ParseBare(string word)
    {
        int dot = word.IndexOf('.', StringComparison.Ordinal);
        bool hasVersion = dot >= 0;
        string main = hasVersion ? word[..dot] : word;
        bool versionOk = !hasVersion || (dot < word.Length - 1 && word[(dot + 1)..].All(char.IsAsciiDigit));
        string upper = main.ToUpperInvariant();
        int digitPos = upper.AsSpan().IndexOfAnyInRange('0', '9');
        bool recognised = false;
        if (versionOk && digitPos >= 0)
        {
            int nonDigPos = -1;
            for (int i = digitPos; i < upper.Length; i++)
                if (!char.IsAsciiDigit(upper[i])) { nonDigPos = i; break; }
            int size = upper.Length;
            if (nonDigPos >= 0)
            {
                if (!hasVersion && digitPos == 0 && size >= 4 && nonDigPos < 5 && char.IsAsciiLetterOrDigit(upper[1]) && char.IsAsciiLetterOrDigit(upper[2]) && char.IsAsciiLetterOrDigit(upper[3]))
                {
                    if (size > 4 && size <= 17 && "|-_".Contains(upper[4], StringComparison.Ordinal) && (size <= 6 || char.IsAsciiLetterOrDigit(upper[5])))
                        return BarePdb(word);
                    if (size == 4)
                        return BarePdb(word);
                }

                if (digitPos == 1 && size == 6 && (upper[0] is 'O' or 'P' or 'Q' || char.IsAsciiLetter(upper[2])) && char.IsAsciiDigit(upper[1])
                    && char.IsAsciiLetterOrDigit(upper[2]) && char.IsAsciiLetterOrDigit(upper[3]) && char.IsAsciiLetterOrDigit(upper[4]) && char.IsAsciiDigit(upper[5]))
                    recognised = true;
                else if (digitPos == 1 && size == 10 && upper[0] is not ('O' or 'P' or 'Q') && char.IsAsciiLetter(upper[2]) && char.IsAsciiLetterOrDigit(upper[3]) && char.IsAsciiLetterOrDigit(upper[4])
                    && char.IsAsciiDigit(upper[5]) && char.IsAsciiLetter(upper[6]) && char.IsAsciiLetterOrDigit(upper[7]) && char.IsAsciiLetterOrDigit(upper[8]) && char.IsAsciiDigit(upper[9]))
                    recognised = true;
            }

            if (recognised)
            {
                var sp = new SeqId();
                Fill(sp, Kind.Swissprot, "sp", word, string.Empty);
                return sp;
            }

            // a letter prefix followed by five or more digits is an accession of the toolkit's table (GenBank, EMBL, DDBJ, RefSeq, ...), whose type decides the tag: not modelled
            if (digitPos >= 1 && digitPos <= 4 && upper[..digitPos].Replace("_", string.Empty, StringComparison.Ordinal).All(char.IsAsciiLetter) && upper[digitPos..].All(char.IsAsciiDigit) && upper.Length - digitPos >= 5)
                throw new NotSupportedException($"'{word}' would be read as an accession of the toolkit's accession table; its identifier type is not modelled by the engine.");
        }

        if (word.Contains(':', StringComparison.Ordinal))
            throw new NotSupportedException($"'{word}' contains ':'; raw identifiers of well-known databases (database:tag) are not modelled by the engine.");
        var local = new SeqId();
        Fill(local, Kind.Local, "lcl", word, string.Empty);
        return local;
    }

    private static SeqId BarePdb(string word)
    {
        string mol = word[..4];
        string chain = string.Empty;
        if (word.Length > 5)
            chain = word[5..];
        else if (word.Length == 5 && word[4] != '|')
            chain = word[4..];
        var id = new SeqId();
        Fill(id, Kind.Pdb, "pdb", mol, chain);
        return id;
    }

    // CSeq_id::BlastScore: lower is better (base score * 10, plus 4 without version, 3 without accession, 2 without name for text identifiers)
    private static int BlastScore(SeqId id)
    {
        int baseScore = id.Type switch
        {
            Kind.Other => 10,
            Kind.Swissprot => 20,
            Kind.Pir => 30,
            Kind.Pdb => 40,
            Kind.Genbank => 50,
            Kind.Embl => 60,
            Kind.Ddbj => 70,
            Kind.Gpipe => 120,
            Kind.Prf => 140,
            Kind.Gi => 160,
            Kind.General => 170,
            Kind.Local => 190,
            _ => 255,
        };
        int score = baseScore * 10;
        if (id.Type is Kind.Other or Kind.Swissprot or Kind.Pir or Kind.Genbank or Kind.Embl or Kind.Ddbj or Kind.Gpipe or Kind.Prf)
        {
            if (id.Version == 0)
                score += 4;
            if (id.Acc.Length == 0)
                score += 3;
            if (id.Name.Length == 0)
                score += 2;
        }

        return score;
    }

    private static string Label(SeqId id) => id.Type switch
    {
        Kind.Local => id.Acc,
        Kind.Gi => $"gi|{id.Acc}",
        Kind.General => $"{id.Acc}:{id.Name}",
        Kind.Pdb => id.Name.Trim().Length > 0 ? $"{id.Acc}_{id.Name.Trim()}" : id.Acc,
        _ => id.Version > 0 ? $"{id.Acc}.{id.Version}" : id.Acc,
    };

    private static string Accession(SeqId id) => id.Type switch
    {
        Kind.General => id.Name.Length > 0 ? id.Name : $"{id.Acc}:",
        Kind.Pdb => id.Name.Trim().Length > 0 ? $"{id.Acc}_{id.Name.Trim()}" : id.Acc,
        _ => id.Acc,
    };

    private static string FastaString(SeqId id) => id.Type switch
    {
        Kind.Local => id.Acc,
        Kind.Gi => $"gi|{id.Acc}",
        Kind.General => $"gnl|{id.Acc}|{id.Name}",
        Kind.Pdb => $"pdb|{id.Acc}|{(id.Name.Length == 0 ? " " : id.Name)}",
        _ => $"{id.Tag}|{(id.Version > 0 ? $"{id.Acc}.{id.Version}" : id.Acc)}|{id.Name}",
    };
}
