using System.Diagnostics.CodeAnalysis;
using System.Security.Cryptography;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Reader and lookup layer for the <b>IPD-IMGT/HLA</b> allele database files that the caller supplies (unit HLA-DB-001):
/// <c>release_version.txt</c>, <c>Allelelist.txt</c>, <c>wmda/hla_nom.txt</c>, <c>wmda/hla_nom_g.txt</c> and <c>hla_nom_p.txt</c>,
/// the three FASTA files, the EMBL flat file <c>hla.dat</c> and <c>md5checksum.txt</c>, plus WHO resolution reduction
/// (<see cref="ReduceResolution(string, int)"/>), G/P group lookup and an MHC-pocket pseudosequence derivation hook.
/// <para>
/// <b>Readers only.</b> Every parser takes a <see cref="TextReader"/> (or a stream for the digest); nothing is downloaded, bundled
/// or written. The IPD-IMGT/HLA data are licensed CC BY-ND, so the library never ships them and the caller cites the release
/// (see <see cref="HlaReleaseInfo"/>). Input is LF text; CRLF is tolerated. A malformed line raises
/// <see cref="FormatException"/> whose message contains <c>line N</c> (1-based).
/// </para>
/// <para>
/// <b>Group codes are read, never recomputed.</b> A G or P group keeps its original name when its first member later leaves the
/// group (wmda README), so <see cref="GetGGroup(string)"/> and <see cref="GetPGroup(string)"/> return the third field of the file
/// line that lists the allele. Null alleles (<c>N</c>) are members of G groups and never of P groups.
/// </para>
/// <para>
/// Research-grade, alpha, not for clinical or diagnostic use. Sources: IPD-IMGT/HLA release files, README, Manual and wmda README
/// (https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/); WHO Nomenclature Committee, "Naming Alleles" (hla.alleles.org); Robinson J et
/// al., Nucleic Acids Res 2020 and later releases (database citation required by its licence); O'Donnell TJ et al., MHCflurry 2.0,
/// Cell Syst 11(1):42-48 (2020) and Nielsen M et al., PLoS ONE 2(8):e796 (2007) for the pseudosequence positions. See
/// <c>docs/Evidence/HLA-DB-001-Evidence.md</c> and <c>docs/algorithms/Oncology/HLA_Allele_Database.md</c>.
/// </para>
/// </summary>
public sealed partial class HlaAlleleDatabase
{
    private const string HlaPrefix = "HLA-";

    private readonly List<HlaAlleleRecord> _records = [];
    private readonly Dictionary<string, HlaAlleleRecord> _byId = new(StringComparer.Ordinal);
    private readonly Dictionary<string, HlaAlleleRecord> _byName = new(StringComparer.Ordinal);
    private readonly Dictionary<string, string> _gOfMember = new(StringComparer.Ordinal);
    private readonly Dictionary<string, string> _pOfMember = new(StringComparer.Ordinal);
    private readonly Dictionary<string, IReadOnlyList<string>> _membersOfCode = new(StringComparer.Ordinal);
    private readonly HashSet<string> _knownNames = new(StringComparer.Ordinal);
    private readonly List<string> _stubIds = [];

    private HlaAlleleDatabase()
    {
    }

    /// <summary>The alleles of <c>Allelelist.txt</c> in file order, one record per row.</summary>
    public IReadOnlyList<HlaAlleleRecord> Records => _records;

    /// <summary>
    /// The accessions of the <c>hla.dat</c> entries that declare <c>0 BP.</c> (deleted-allele stubs without sequence or CDS),
    /// in file order. A stub that is absent from <c>Allelelist.txt</c> produces no record; one that is listed keeps its record
    /// without sequences.
    /// </summary>
    public IReadOnlyList<string> StubIds => _stubIds;

    #region Build

    /// <summary>
    /// Assembles the cross-file database: one <see cref="HlaAlleleRecord"/> per <c>Allelelist.txt</c> row, G and P groups from the
    /// two group files and, optionally, the protein / coding / genomic sequences and the <c>hla.dat</c> entries.
    /// A kind of sequence whose FASTA collection is supplied comes from that FASTA only (a record absent there stays null);
    /// when the collection is null the kind is filled from <c>hla.dat</c> (translation, joined CDS, SQ block). Stubs of
    /// <c>hla.dat</c> (<c>0 BP.</c>) are listed in <see cref="StubIds"/> and contribute no sequence.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="list">The rows of <c>Allelelist.txt</c>.</param>
    /// <param name="gGroups">The lines of <c>hla_nom_g.txt</c> (codes must end with <c>G</c>).</param>
    /// <param name="pGroups">The lines of <c>hla_nom_p.txt</c> (codes must end with <c>P</c>).</param>
    /// <param name="protein">The records of <c>hla_prot.fasta</c>, or null.</param>
    /// <param name="cds">The records of <c>hla_nuc.fasta</c>, or null.</param>
    /// <param name="genomic">The records of <c>hla_gen.fasta</c>, or null.</param>
    /// <param name="dat">The entries of <c>hla.dat</c>, or null.</param>
    /// <returns>The database.</returns>
    /// <exception cref="ArgumentNullException">A required collection is null.</exception>
    /// <exception cref="FormatException">An AlleleID or a name occurs twice, a member belongs to two coded groups of one file, a
    /// group code does not end with the letter of its file, or an AlleleID occurs twice in one sequence collection.</exception>
    public static HlaAlleleDatabase Build(
        IEnumerable<HlaAlleleListEntry> list,
        IEnumerable<HlaGroupLine> gGroups,
        IEnumerable<HlaGroupLine> pGroups,
        IEnumerable<HlaSequenceRecord>? protein = null,
        IEnumerable<HlaSequenceRecord>? cds = null,
        IEnumerable<HlaSequenceRecord>? genomic = null,
        IEnumerable<HlaDatEntry>? dat = null)
    {
        ArgumentNullException.ThrowIfNull(list);
        ArgumentNullException.ThrowIfNull(gGroups);
        ArgumentNullException.ThrowIfNull(pGroups);

        var db = new HlaAlleleDatabase();
        db.IndexGroups(gGroups, 'G', db._gOfMember);
        db.IndexGroups(pGroups, 'P', db._pOfMember);

        Dictionary<string, string>? proteinById = IndexSequences(protein, "protein");
        Dictionary<string, string>? cdsById = IndexSequences(cds, "coding");
        Dictionary<string, string>? genomicById = IndexSequences(genomic, "genomic");
        Dictionary<string, HlaDatEntry> liveDat = db.IndexDat(dat);

        foreach (HlaAlleleListEntry entry in list)
        {
            string key = NormalizeKey(entry.Name);
            liveDat.TryGetValue(entry.AlleleId, out HlaDatEntry? flat);
            var record = new HlaAlleleRecord(
                entry.AlleleId,
                entry.Name,
                entry.Allele,
                db._gOfMember.GetValueOrDefault(key),
                db._pOfMember.GetValueOrDefault(key),
                proteinById is null ? flat?.Translation : proteinById.GetValueOrDefault(entry.AlleleId),
                cdsById is null ? CdsOfDat(flat) : cdsById.GetValueOrDefault(entry.AlleleId),
                genomicById is null ? GenomicOfDat(flat) : genomicById.GetValueOrDefault(entry.AlleleId),
                flat is not null && IsPartialCds(flat));
            if (!db._byId.TryAdd(entry.AlleleId.ToUpperInvariant(), record))
            {
                throw new FormatException($"Duplicate AlleleID '{entry.AlleleId}' in the allele list.");
            }

            if (!db._byName.TryAdd(key, record))
            {
                throw new FormatException($"Duplicate allele name '{entry.Name}' in the allele list.");
            }

            db._knownNames.Add(key);
            db._records.Add(record);
        }

        return db;
    }

    private static string? CdsOfDat(HlaDatEntry? flat) => flat?.Cds is null ? null : GetCdsSequence(flat);

    private static string? GenomicOfDat(HlaDatEntry? flat) => flat is { Sequence.Length: > 0 } ? flat.Sequence : null;

    private static bool IsPartialCds(HlaDatEntry entry) =>
        entry.Cds is { IsPartial5: true } or { IsPartial3: true }
        || entry.Features.Any(f => f.Key == "CDS" && f.Qualifiers.Any(q => q.Key == "partial"));

    private static Dictionary<string, string>? IndexSequences(IEnumerable<HlaSequenceRecord>? records, string kind)
    {
        if (records is null)
        {
            return null;
        }

        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (HlaSequenceRecord r in records)
        {
            if (!map.TryAdd(r.AlleleId, r.Sequence))
            {
                throw new FormatException($"Duplicate AlleleID '{r.AlleleId}' in the {kind} sequence records.");
            }
        }

        return map;
    }

    private Dictionary<string, HlaDatEntry> IndexDat(IEnumerable<HlaDatEntry>? dat)
    {
        var live = new Dictionary<string, HlaDatEntry>(StringComparer.Ordinal);
        if (dat is null)
        {
            return live;
        }

        foreach (HlaDatEntry e in dat)
        {
            if (e.IsStub)
            {
                _stubIds.Add(e.AlleleId);
            }
            else if (!live.TryAdd(e.AlleleId, e))
            {
                throw new FormatException($"Duplicate AlleleID '{e.AlleleId}' in the hla.dat entries.");
            }
        }

        return live;
    }

    private void IndexGroups(IEnumerable<HlaGroupLine> lines, char letter, Dictionary<string, string> codeOfMember)
    {
        foreach (HlaGroupLine line in lines)
        {
            string gene = line.Gene.ToUpperInvariant();
            foreach (string member in line.Members)
            {
                _knownNames.Add(gene + "*" + member.ToUpperInvariant());
            }

            if (line.GroupCode is null)
            {
                continue;
            }

            if (!line.GroupCode.EndsWith(letter))
            {
                throw new FormatException($"Group code '{line.GroupCode}' of gene {line.Gene} does not end with '{letter}'.");
            }

            string code = line.Gene + "*" + line.GroupCode;
            var fullMembers = new List<string>(line.Members.Count);
            foreach (string member in line.Members)
            {
                fullMembers.Add(line.Gene + "*" + member);
                string memberKey = gene + "*" + member.ToUpperInvariant();
                if (!codeOfMember.TryAdd(memberKey, code))
                {
                    throw new FormatException($"Allele {memberKey} is a member of two {letter} groups ({codeOfMember[memberKey]} and {code}).");
                }
            }

            string codeKey = NormalizeKey(code);
            if (_membersOfCode.TryGetValue(codeKey, out IReadOnlyList<string>? existing))
            {
                fullMembers.InsertRange(0, existing);
            }

            _membersOfCode[codeKey] = fullMembers;
        }
    }

    #endregion

    #region Lookup

    /// <summary>
    /// Finds an allele by AlleleID (<c>HLA00001</c>) or by full name (<c>A*01:01:01:01</c>). The query is trimmed, compared
    /// case-insensitively and may carry the <c>HLA-</c> prefix (ASSUMPTION A1: IPD-IMGT/HLA list files never write it). Only a
    /// full name matches: a two-field truncation of a four-field name is not an allele.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="nameOrId">The AlleleID or allele name.</param>
    /// <param name="record">The record when found; otherwise null.</param>
    /// <returns>True when the allele is in the database.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="nameOrId"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="nameOrId"/> is empty or whitespace.</exception>
    public bool TryGetAllele(string nameOrId, [NotNullWhen(true)] out HlaAlleleRecord? record)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(nameOrId);
        string key = NormalizeKey(nameOrId);
        return _byId.TryGetValue(key, out record) || _byName.TryGetValue(key, out record);
    }

    /// <summary>The record of <see cref="TryGetAllele(string, out HlaAlleleRecord?)"/>, or null when the allele is unknown.</summary>
    /// <param name="nameOrId">The AlleleID or allele name.</param>
    /// <returns>The record or null.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="nameOrId"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="nameOrId"/> is empty or whitespace.</exception>
    public HlaAlleleRecord? Find(string nameOrId) => TryGetAllele(nameOrId, out HlaAlleleRecord? record) ? record : null;

    /// <summary>
    /// The G group of an allele as <c>GENE*code</c> exactly as written in <c>hla_nom_g.txt</c> (e.g. <c>A*02:01:01G</c>), or null when
    /// the allele belongs to no multi-allele G group or is not listed. A null (<c>N</c>) allele has a G group when the file lists it.
    /// The code is never recomputed from the first member (wmda README: a group keeps its original name).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="name">The full allele name (trimmed, case-insensitive, optional <c>HLA-</c>).</param>
    /// <returns>The code or null.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="name"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="name"/> is empty or whitespace.</exception>
    public string? GetGGroup(string name)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(name);
        return _gOfMember.GetValueOrDefault(NormalizeKey(name));
    }

    /// <summary>
    /// The P group of an allele as <c>GENE*code</c> exactly as written in <c>hla_nom_p.txt</c> (e.g. <c>A*02:01P</c>), or null. Null
    /// (<c>N</c>) alleles are never members of a P group.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="name">The full allele name (trimmed, case-insensitive, optional <c>HLA-</c>).</param>
    /// <returns>The code or null.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="name"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="name"/> is empty or whitespace.</exception>
    public string? GetPGroup(string name)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(name);
        return _pOfMember.GetValueOrDefault(NormalizeKey(name));
    }

    /// <summary>
    /// The members of a G or P group as <c>GENE*member</c> names in file order (the null alleles of a G group included).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="groupCode">The group code as returned by <see cref="GetGGroup(string)"/> / <see cref="GetPGroup(string)"/>.</param>
    /// <returns>The member names; empty when the code is unknown.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="groupCode"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="groupCode"/> is empty or whitespace.</exception>
    public IReadOnlyList<string> GetGroupMembers(string groupCode)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(groupCode);
        return _membersOfCode.TryGetValue(NormalizeKey(groupCode), out IReadOnlyList<string>? members) ? members : [];
    }

    /// <summary>
    /// Reduces an allele to its G or P group code; an allele without a group (and a null allele for P) is returned as itself,
    /// as py-ard does (ASSUMPTION A5). The result is in list form (upper-case, no <c>HLA-</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="name">The full allele name.</param>
    /// <param name="kind">G or P.</param>
    /// <returns>The group code, or the allele name.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="name"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="name"/> is empty or whitespace.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="kind"/> is not a defined value.</exception>
    /// <exception cref="KeyNotFoundException">The allele is neither in the list nor in a group file.</exception>
    public string ReduceToGroup(string name, HlaGroupKind kind)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(name);
        Dictionary<string, string> map = kind switch
        {
            HlaGroupKind.G => _gOfMember,
            HlaGroupKind.P => _pOfMember,
            _ => throw new ArgumentOutOfRangeException(nameof(kind), kind, "Group kind must be G or P."),
        };
        string key = NormalizeKey(name);
        if (map.TryGetValue(key, out string? code))
        {
            return code;
        }

        return _knownNames.Contains(key) ? key : throw new KeyNotFoundException($"Allele '{name.Trim()}' is not in the database.");
    }

    /// <summary>
    /// Resolves an ambiguous typing <c>A*02:01/02:02</c> (alternatives separated by <c>/</c>; an alternative without <c>*</c>
    /// inherits the gene of the one before it) to the distinct G or P groups of its alleles in input order
    /// (<see cref="ReduceToGroup(string, HlaGroupKind)"/> per alternative).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="typing">The typing string.</param>
    /// <param name="kind">G or P.</param>
    /// <returns>The distinct codes (or alleles without a group) in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="typing"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="typing"/> is empty or whitespace.</exception>
    /// <exception cref="FormatException">An alternative is empty, or the first alternative has no gene.</exception>
    /// <exception cref="KeyNotFoundException">An allele is not in the database.</exception>
    public IReadOnlyList<string> ResolveTyping(string typing, HlaGroupKind kind)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(typing);
        var result = new List<string>();
        string? gene = null;
        foreach (string raw in typing.Split('/'))
        {
            string token = raw.Trim();
            if (token.Length == 0)
            {
                throw new FormatException($"Typing '{typing}' has an empty alternative.");
            }

            int star = token.IndexOf('*');
            if (star > 0)
            {
                gene = token[..star];
            }
            else if (gene is null)
            {
                throw new FormatException($"The first alternative of typing '{typing}' has no gene ('GENE*fields' expected).");
            }
            else
            {
                token = gene + "*" + token;
            }

            string code = ReduceToGroup(token, kind);
            if (!result.Contains(code))
            {
                result.Add(code);
            }
        }

        return result;
    }

    // List form: trimmed, upper-case, without the HLA- prefix (IPD-IMGT/HLA list files never write it).
    private static string NormalizeKey(string text)
    {
        string key = text.Trim().ToUpperInvariant();
        return key.StartsWith(HlaPrefix, StringComparison.Ordinal) ? key[HlaPrefix.Length..] : key;
    }

    #endregion

    #region Resolution reduction

    /// <summary>
    /// Reduces an allele name to its first <paramref name="fields"/> colon-separated fields (WHO nomenclature: 2 = protein,
    /// 3 = synonymous coding, 4 = non-coding level; py-ard <c>lgx</c> / <c>exon</c>). A name with fewer fields is returned
    /// unchanged. Policy (ASSUMPTION A2): the expression suffix belongs to the specific allele, so a reduction that shortens
    /// the name drops it (<c>A*01:01:01:02N → A*01:01</c>) and one that does not shorten it keeps it. The <c>HLA-</c> prefix of
    /// the input is preserved.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alleleName">An allele name, with or without <c>HLA-</c>.</param>
    /// <param name="fields">The number of fields to keep, 2 to 4.</param>
    /// <returns>The reduced name.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alleleName"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="alleleName"/> is empty or whitespace.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fields"/> is outside 2..4.</exception>
    /// <exception cref="FormatException"><paramref name="alleleName"/> is not a WHO allele name (a G or P group code included).</exception>
    public static string ReduceResolution(string alleleName, int fields)
    {
        ArgumentNullException.ThrowIfNull(alleleName);
        ThrowIfFieldsOutOfRange(fields);
        OncologyAnalyzer.HlaAllele reduced = ReduceResolution(OncologyAnalyzer.ParseHlaAllele(alleleName), fields);
        bool prefixed = alleleName.TrimStart().StartsWith(HlaPrefix, StringComparison.OrdinalIgnoreCase);
        string body = reduced.Gene + "*" + string.Join(":", reduced.Fields) + SuffixText(reduced.Suffix);
        return prefixed ? HlaPrefix + body : body;
    }

    /// <summary>
    /// <see cref="ReduceResolution(string, int)"/> on a parsed allele: the first <paramref name="fields"/> fields, the suffix kept only
    /// when the name is not shortened.
    /// </summary>
    /// <param name="allele">The parsed allele.</param>
    /// <param name="fields">The number of fields to keep, 2 to 4.</param>
    /// <returns>The reduced allele.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fields"/> is outside 2..4.</exception>
    public static OncologyAnalyzer.HlaAllele ReduceResolution(OncologyAnalyzer.HlaAllele allele, int fields)
    {
        ThrowIfFieldsOutOfRange(fields);
        if (fields >= allele.Fields.Count)
        {
            return allele;
        }

        return new OncologyAnalyzer.HlaAllele(allele.Gene, allele.Fields.Take(fields).ToArray(), OncologyAnalyzer.HlaExpressionSuffix.None);
    }

    private static void ThrowIfFieldsOutOfRange(int fields)
    {
        if (fields is < 2 or > 4)
        {
            throw new ArgumentOutOfRangeException(nameof(fields), fields, "An HLA allele is reduced to 2, 3 or 4 fields (WHO nomenclature).");
        }
    }

    private static string SuffixText(OncologyAnalyzer.HlaExpressionSuffix suffix) => suffix switch
    {
        OncologyAnalyzer.HlaExpressionSuffix.Null => "N",
        OncologyAnalyzer.HlaExpressionSuffix.Low => "L",
        OncologyAnalyzer.HlaExpressionSuffix.Secreted => "S",
        OncologyAnalyzer.HlaExpressionSuffix.Cytoplasm => "C",
        OncologyAnalyzer.HlaExpressionSuffix.Aberrant => "A",
        OncologyAnalyzer.HlaExpressionSuffix.Questionable => "Q",
        _ => string.Empty,
    };

    #endregion

    #region Checksums

    /// <summary>
    /// Parses <c>md5checksum.txt</c>: lines <c>MD5 (file name) = 32 hex digits</c>. Digests are returned lower-case.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file.</param>
    /// <returns>File name → digest.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line does not match, a digest is not 32 hexadecimal characters, or a name occurs twice.</exception>
    public static IReadOnlyDictionary<string, string> ParseChecksumFile(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var lines = new NumberedReader(reader);
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            string text = line.Trim();
            if (text.Length == 0 || text[0] == '#')
            {
                continue;
            }

            System.Text.RegularExpressions.Match m = ChecksumLine().Match(text);
            if (!m.Success)
            {
                throw new FormatException($"line {lines.LineNumber}: expected 'MD5 (name) = <32 hex digits>' but found '{text}'.");
            }

            if (!map.TryAdd(m.Groups[1].Value, m.Groups[2].Value.ToLowerInvariant()))
            {
                throw new FormatException($"line {lines.LineNumber}: file '{m.Groups[1].Value}' is listed twice.");
            }
        }

        return map;
    }

    /// <summary>
    /// Computes the MD5 digest of <paramref name="content"/> (from its current position to its end) and compares it with the
    /// digest listed for <paramref name="fileName"/>. MD5 is the digest the IPD-IMGT/HLA <c>md5checksum.txt</c> lists, used here
    /// to detect a damaged download, not as a security measure.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fileName">The file name as listed.</param>
    /// <param name="content">The bytes of the file.</param>
    /// <param name="checksums">The result of <see cref="ParseChecksumFile(TextReader)"/>.</param>
    /// <returns>True when the name is listed and the digests are equal; false otherwise.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static bool VerifyChecksum(string fileName, Stream content, IReadOnlyDictionary<string, string> checksums)
    {
        ArgumentNullException.ThrowIfNull(fileName);
        ArgumentNullException.ThrowIfNull(content);
        ArgumentNullException.ThrowIfNull(checksums);
        if (!checksums.TryGetValue(fileName, out string? expected))
        {
            return false;
        }

#pragma warning disable CA5351, S4790 // MD5 is the digest listed by IPD-IMGT/HLA's md5checksum.txt (integrity of a download), not a security choice.
        byte[] hash = MD5.HashData(content);
#pragma warning restore CA5351, S4790
        return string.Equals(Convert.ToHexString(hash), expected, StringComparison.OrdinalIgnoreCase);
    }

    [System.Text.RegularExpressions.GeneratedRegex(@"^MD5 \((.+)\) = ([0-9A-Fa-f]{32})$", System.Text.RegularExpressions.RegexOptions.CultureInvariant)]
    private static partial System.Text.RegularExpressions.Regex ChecksumLine();

    #endregion
}
