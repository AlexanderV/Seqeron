// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066, S3358, S107     // the functions keep the control flow of ensbaseadaptor.c, enscoordsystem.c, ensseqregion.c, ensslice.c and their neighbours

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;

/// <summary>A column list and a table list as <c>baseadaptorFetchAllStatement</c> writes a statement of them.</summary>
internal sealed class EnsQuery(string columns, string from, string defaultCondition = "", string finalCondition = "")
{
    /// <summary>
    /// The query of a feature adaptor (<c>ensFeatureadaptorNew</c>) for a database of a collection of species: the tables of the sequence regions and coordinate systems join the list, and the condition keeps the rows of the species.
    /// </summary>
    public EnsQuery For(EnsDba dba, string primary)
    {
        if (!dba.Multispecies)
            return this;
        string species = string.Create(CultureInfo.InvariantCulture, $"{primary}.seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = coord_system.coord_system_id AND coord_system.species_id = {dba.Id}");
        return new EnsQuery(columns, from.Insert(from.IndexOf(')', StringComparison.Ordinal), ", seq_region, coord_system"), defaultCondition.Length > 0 ? $"{defaultCondition} AND {species}" : species, finalCondition);
    }

    public string Statement(string constraint = "")
    {
        var b = new StringBuilder("SELECT ").Append(columns).Append(" FROM ").Append(from);
        if (constraint.Length > 0)
        {
            b.Append(" WHERE ").Append(constraint);
            if (defaultCondition.Length > 0)
                b.Append(" AND ").Append(defaultCondition);
        }
        else if (defaultCondition.Length > 0)
        {
            b.Append(" WHERE ").Append(defaultCondition);
        }

        if (finalCondition.Length > 0)
            b.Append(' ').Append(finalCondition);
        return b.ToString();
    }
}

/// <summary><c>ensdatabaseadaptor.c</c>: a database of a species and group, and the object adaptors made for it at their first use. B09 WP113f.</summary>
internal sealed class EnsDba(EnsDbc connection, string species, EnsGroup group, bool multispecies, uint identifier, EnsSink sink)
{
    private EnsMeta? _meta;
    private EnsCoordsystems? _coordsystems;
    private EnsSeqregions? _seqregions;
    private EnsMetacoordinates? _metacoordinates;
    private EnsAssemblyExceptions? _exceptions;
    private EnsAssemblyMappers? _mappers;
    private Dictionary<uint, EnsAttributeType>? _attributeTypes;
    private HashSet<uint>? _analyses;
    private Dictionary<uint, uint>? _externalDatabases;
    private readonly Dictionary<string, string> _sequences = new(StringComparer.Ordinal);

    public EnsDbc Connection { get; } = connection;
    public string Species { get; } = species;
    public EnsGroup Group { get; } = group;
    public bool Multispecies { get; } = multispecies;
    public uint Id { get; } = identifier != 0 ? identifier : 1;
    public EmbossFeatureReadContext Context => sink.Context;

    /// <summary>The length of the longest exon as the exon adaptor has kept it (0: not asked yet, or none).</summary>
    public int ExonLength { get; set; }

    public void Warn(string message) => sink.Context.Warn(message);

    public List<string?[]> Rows(string statement) => Connection.Rows(statement);

    public string Escape(string value) => Connection.Escape(value);

    public EnsMeta Meta => _meta ??= new EnsMeta(this);

    public EnsCoordsystems Coordsystems => _coordsystems ??= new EnsCoordsystems(this);

    public EnsSeqregions Seqregions => _seqregions ??= new EnsSeqregions(this);

    public EnsMetacoordinates Metacoordinates => _metacoordinates ??= new EnsMetacoordinates(this);

    public EnsAssemblyExceptions Exceptions => _exceptions ??= new EnsAssemblyExceptions(this);

    public EnsAssemblyMappers Mappers => _mappers ??= new EnsAssemblyMappers(this);

    /// <summary><c>ensBaseadaptorFetchByIdentifier</c> of a table: the rows of the object of that identifier.</summary>
    /// <exception cref="EmbossFatalException">More than one object has the identifier.</exception>
    public static TObject? Single<TObject>(List<TObject> objects, string table, uint identifier)
        where TObject : class
    {
        if (objects.Count > 1)
            throw new EmbossFatalException($"\n   EMBOSS An error in ensbaseadaptor.c at line 1357:\nensBaseadaptorFetchByIdentifier got more than one object for constraint '{IdentifierConstraint(table, identifier)}'.\n");
        return objects.Count == 1 ? objects[0] : null;
    }

    public static string IdentifierConstraint(string table, uint identifier) => string.Create(CultureInfo.InvariantCulture, $"{table}.{table}_id = {identifier}");

    // ---- attribute types (ensattribute.c)

    private static readonly EnsQuery AttributeTypeQuery = new("attrib_type.attrib_type_id, attrib_type.code, attrib_type.description, attrib_type.name", "(attrib_type)");

    private List<EnsAttributeType> AttributeTypeRows(string constraint) =>
        [.. Rows(AttributeTypeQuery.Statement(constraint)).Select(r => new EnsAttributeType(EnsColumn.Uint(r, 0), EnsColumn.Str(r, 1)))];

    private string AttributeTypeCode(uint identifier)
    {
        if (identifier == 0)
            return "";
        if (_attributeTypes is null)
        {
            _attributeTypes = [];
            foreach (var type in AttributeTypeRows(""))
                _attributeTypes.TryAdd(type.Id, type);
        }

        if (!_attributeTypes.TryGetValue(identifier, out var found))
        {
            found = Single(AttributeTypeRows(IdentifierConstraint("attrib_type", identifier)), "attrib_type", identifier);
            if (found is not null)
                _attributeTypes[identifier] = found;
        }

        return found?.Code ?? "";
    }

    /// <summary>The attributes of an object of <c>seq_region_attrib</c>, <c>transcript_attrib</c> or <c>translation_attrib</c>.</summary>
    public List<EnsAttribute> Attributes(string table, string column, uint identifier)
    {
        var rows = Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT {table}.attrib_type_id, {table}.value FROM attrib_type, {table} WHERE attrib_type.attrib_type_id = {table}.attrib_type_id AND {table}.{column} = {identifier}"));
        var attributes = new List<EnsAttribute>(rows.Count);
        foreach (var row in rows)
            attributes.Add(new EnsAttribute(AttributeTypeCode(EnsColumn.Uint(row, 0)), EnsColumn.Str(row, 1)));
        return attributes;
    }

    // ---- analyses (ensanalysis.c): the object of an identifier is only looked up, a feature keeps nothing of it

    private static readonly EnsQuery AnalysisQuery = new(
        "analysis.analysis_id, analysis.created, analysis.logic_name, analysis.db, analysis.db_version, analysis.db_file, analysis.program, analysis.program_version, analysis.program_file, analysis.parameters, analysis.module, analysis.module_version, analysis.gff_source, analysis.gff_feature, analysis_description.description, analysis_description.display_label, analysis_description.displayable, analysis_description.web_data",
        "((analysis) LEFT JOIN analysis_description ON analysis.analysis_id = analysis_description.analysis_id) ");

    public void Analysis(uint identifier)
    {
        if (identifier == 0)
            return;
        if (_analyses is null)
            _analyses = [.. Rows(AnalysisQuery.Statement()).Select(r => EnsColumn.Uint(r, 0))];
        if (!_analyses.Contains(identifier)
            && Single([.. Rows(AnalysisQuery.Statement(IdentifierConstraint("analysis", identifier))).Select(r => new[] { EnsColumn.Uint(r, 0) })], "analysis", identifier) is { } found)
        {
            _analyses.Add(found[0]);
        }
    }

    // ---- external databases (ensexternaldatabase.c): read only for the errors of their rows

    private static readonly EnsQuery ExternalQuery = new(
        "external_db.external_db_id, external_db.db_name, external_db.db_release, external_db.db_display_name, external_db.secondary_db_name, external_db.secondary_db_table, external_db.description, external_db.priority, external_db.status, external_db.type",
        "(external_db)");

    private List<uint[]> ExternalRows(string constraint)
    {
        var found = new List<uint[]>();
        foreach (var row in Rows(ExternalQuery.Statement(constraint)))
        {
            string status = EnsColumn.Str(row, 8), type = EnsColumn.Str(row, 9);
            if (status is not ("KNOWNXREF" or "KNOWN" or "XREF" or "PRED" or "ORTH" or "PSEUDO"))
                throw new EmbossFatalException($"\n   EMBOSS An error in ensexternaldatabase.c at line 1712:\nexternaldatabaseadaptorFetchAllbyStatement encountered unexpected string '{status}' in the 'external_db.status' field.\n");
            if (type is not ("ARRAY" or "ALT_TRANS" or "ALT_GENE" or "MISC" or "LIT" or "PRIMARY_DB_SYNONYM" or "ENSEMBL" or "IGNORE"))
                throw new EmbossFatalException($"\n   EMBOSS An error in ensexternaldatabase.c at line 1719:\nexternaldatabaseadaptorFetchAllbyStatement encountered unexpected string '{type}' in the 'external_db.type' field.\n");
            found.Add([EnsColumn.Uint(row, 0)]);
        }

        return found;
    }

    public void ExternalDatabase(uint identifier)
    {
        if (identifier == 0)
            return;
        if (_externalDatabases is null)
        {
            _externalDatabases = [];
            foreach (var found in ExternalRows(""))
                _externalDatabases.TryAdd(found[0], found[0]);
        }

        if (!_externalDatabases.ContainsKey(identifier)
            && Single(ExternalRows(IdentifierConstraint("external_db", identifier)), "external_db", identifier) is { } row)
        {
            _externalDatabases[row[0]] = row[0];
        }
    }

    // ---- sequence (ensseqregion.c / enssequence.c)

    private const int ChunkBits = 18, SequenceLimit = 1 << 21;

    private List<string?[]> SequenceRows(uint start, uint length, uint seqregion) =>
        Rows(string.Create(CultureInfo.InvariantCulture, $"SELECT SUBSTRING(dna.sequence FROM {start} FOR {length}) FROM dna WHERE dna.seq_region_id = {seqregion}"));

    private static string UpperRows(List<string?[]> rows)
    {
        string sequence = "";
        foreach (var row in rows)
            sequence = EnsColumn.Str(row, 0).ToUpperInvariant();
        return sequence;
    }

    /// <summary><c>ensSequenceadaptorFetchSeqregionSubStr</c>: a short region is cut of chunks of 262144 bases, a long one is asked for as it is.</summary>
    public string SeqregionSubstring(uint seqregion, uint start, uint length)
    {
        if (length >= SequenceLimit)
            return UpperRows(SequenceRows(start, length, seqregion));
        uint first = (start - 1) >> ChunkBits, last = unchecked(start + length - 1) >> ChunkBits;
        var all = new StringBuilder();
        for (uint i = first; i <= last; i++)
        {
            string key = string.Create(CultureInfo.InvariantCulture, $"{seqregion}:{i}");
            if (!_sequences.TryGetValue(key, out string? chunk))
                _sequences[key] = chunk = UpperRows(SequenceRows((i << ChunkBits) + 1, 1u << ChunkBits, seqregion));
            all.Append(chunk);
            if (i == last)
                break;
        }

        uint posmin = (first << ChunkBits) + 1;
        return EnsText.Sub(all.ToString(), (long)start - posmin, (long)start - posmin + length - 1);
    }
}

/// <summary>The string functions of <c>ajstr.c</c> the sequences are cut with.</summary>
internal static class EnsText
{
    // ajStrAssignSubS: negative positions count from the end; the end is at least the start and at most the last character
    public static string Sub(string s, long first, long last)
    {
        long length = s.Length;
        long begin = first < 0 ? Math.Max(length + first, 0) : Math.Min(first, length - 1);
        long end = last < 0 ? length + last : Math.Min(last, length - 1);
        end = Math.Max(end, begin);
        return length == 0 || begin < 0 ? "" : s.Substring((int)begin, (int)(Math.Min(end, length - 1) - begin + 1));
    }

    // MAJSTRPOSI
    private static long Position(long length, long minimum, long position)
    {
        long p = position < 0 ? length + position : position;
        if (p >= length)
            p = length - 1;
        return p < minimum ? minimum : p;
    }

    // ajStrAppendSubS
    public static void AppendSub(StringBuilder b, string s, long first, long last)
    {
        if (s.Length == 0)
            return;
        long begin = Position(s.Length, 0, first);
        long end = Position(s.Length, begin, last);
        b.Append(s, (int)begin, (int)(end - begin + 1));
    }

    // ajStrCutRange: the characters from the first to the last position given are removed
    public static string CutRange(string s, long first, long last)
    {
        if (s.Length == 0)
            return s;
        long begin = Position(s.Length, 0, first);
        long end = Position(s.Length, begin, last) + 1;
        return string.Concat(s.AsSpan(0, (int)begin), s.AsSpan((int)end));
    }
}

/// <summary><c>ensmetainformation.c</c>: the rows of the table <c>meta</c>.</summary>
internal sealed class EnsMeta
{
    private readonly EnsDba _dba;
    private readonly List<(uint Id, uint Species, string Key, string Value)> _rows;

    public EnsMeta(EnsDba dba)
    {
        _dba = dba;
        _rows = [.. dba.Rows("SELECT meta.meta_id, meta.species_id, meta.meta_key, meta.meta_value FROM meta")
            .Select(r => (Id: EnsColumn.Uint(r, 0), Species: EnsColumn.Uint(r, 1) is var s && s != 0 ? s : 1, Key: EnsColumn.Str(r, 2), Value: EnsColumn.Str(r, 3)))
            .OrderBy(r => r.Id)];
        var seen = new HashSet<uint>();
        foreach (var row in _rows)
        {
            if (!seen.Add(row.Id))
                dba.Warn($"metainformationCacheInit got more than one Ensembl Meta-Information with identifier {row.Id}.\n");
        }
    }

    /// <summary><c>ensMetainformationadaptorFetchAllbyKey</c>: the values of the key that are those of the species (of any species for the keys of the database).</summary>
    public IEnumerable<string> Values(string key)
    {
        bool species = !(key.Equals("patch", StringComparison.OrdinalIgnoreCase) || key.Equals("schema_version", StringComparison.OrdinalIgnoreCase) || key.Equals("schema_type", StringComparison.OrdinalIgnoreCase));
        return _rows.Where(r => r.Key == key && (!species || r.Species == _dba.Id)).Select(r => r.Value);
    }
}

/// <summary>A coordinate system (<c>AjSEnsCoordsystem</c>).</summary>
internal sealed record EnsCoordsystem(uint Id, string Name, string Version, uint Rank, bool Default, bool Sequencelevel, bool Toplevel)
{
    // ensCoordsystemMatch
    public bool Matches(EnsCoordsystem other) =>
        ReferenceEquals(this, other)
        || (Id == other.Id && Name.Equals(other.Name, StringComparison.OrdinalIgnoreCase) && Version.Equals(other.Version, StringComparison.OrdinalIgnoreCase)
            && Default == other.Default && Sequencelevel == other.Sequencelevel && Toplevel == other.Toplevel && Rank == other.Rank);

    public string Key => $"{Name}:{Version}";

    public string Text => Version.Length > 0 ? Key : Name;
}

/// <summary><c>enscoordsystem.c</c>: the coordinate systems of a species, the mapping paths between them and the identifiers of the sequence regions of an earlier assembly.</summary>
internal sealed class EnsCoordsystems
{
    private sealed class Versions
    {
        public EmbossStrTable Order { get; } = new(0);
        public Dictionary<string, EnsCoordsystem> Map { get; } = new(StringComparer.Ordinal);
    }

    private readonly EnsDba _dba;
    private readonly SortedDictionary<uint, EnsCoordsystem> _byId = [];
    private readonly Dictionary<string, Versions> _byName = new(StringComparer.Ordinal);
    private readonly Dictionary<uint, EnsCoordsystem> _byRank = [];
    private readonly EmbossStrTable _pathOrder = new(0);
    private readonly Dictionary<string, List<EnsCoordsystem?>> _paths = new(StringComparer.Ordinal);
    private readonly Dictionary<uint, uint> _internal = [], _external = [];
    private readonly EnsCoordsystem? _seqlevel;
    private readonly EnsCoordsystem _toplevel = new(0, "toplevel", "", 0, false, false, true);

    public EnsCoordsystems(EnsDba dba)
    {
        _dba = dba;
        var defaults = new HashSet<uint>();
        var rows = dba.Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT coord_system.coord_system_id, coord_system.name, coord_system.version, coord_system.rank, coord_system.attrib FROM coord_system WHERE coord_system.species_id = {dba.Id}"));
        var read = rows.Select(New).ToList();
        foreach (var cs in read)
        {
            if (cs.Sequencelevel)
                _seqlevel = cs;
            if (_byId.TryGetValue(cs.Id, out var previous))
                dba.Warn($"coordsystemadaptorCacheInit got more than one Ensembl Coordinate System with (PRIMARY KEY) identifier {previous.Id}.\n");
            _byId[cs.Id] = cs;
            if (!_byName.TryGetValue(cs.Name, out var versions))
                _byName[cs.Name] = versions = new Versions();
            if (versions.Map.TryGetValue(cs.Version, out previous))
                dba.Warn($"coordsystemadaptorCacheInit got more than one Ensembl Coordinate System with (UNIQUE) name '{previous.Name}' and version '{previous.Version}' with identifiers {previous.Id} and {cs.Id}.\n");
            versions.Order.Put(cs.Version);
            versions.Map[cs.Version] = cs;
            if (_byRank.TryGetValue(cs.Rank, out previous))
                dba.Warn($"coordsystemadaptorCacheInit got more than one Ensembl Coordinate System with (UNIQUE) rank {previous.Rank} and identifiers {previous.Id} and {cs.Id}.\n");
            _byRank[cs.Rank] = cs;
            if (cs.Default && !defaults.Add(cs.Id))
                dba.Warn($"coordsystemadaptorCacheInit got more than one Ensembl Coordinate System with (PRIMARY KEY) identifier {cs.Id}.\n");
        }

        MappingpathInit();
        SeqregionMapInit();
    }

    // coordsystemadaptorFetchAllbyStatement / ensCoordsystemNewIni: a system that cannot be made ends the program at its first use
    private EnsCoordsystem New(string?[] row)
    {
        uint id = EnsColumn.Uint(row, 0), rank = EnsColumn.Uint(row, 3);
        string name = EnsColumn.Str(row, 1), version = EnsColumn.Str(row, 2);
        bool isDefault = false, seqlevel = false;
        foreach (string value in EnsColumn.Str(row, 4).Split(',', StringSplitOptions.RemoveEmptyEntries))
        {
            isDefault |= value.Equals("default_version", StringComparison.OrdinalIgnoreCase);
            seqlevel |= value.Equals("sequence_level", StringComparison.OrdinalIgnoreCase);
        }

        string? refused = null;
        if (name.Length == 0)
            refused = "ensCoordsystemNewIni name parameter must be provided for non-top-level Ensembl Coordinate System objects.\n";
        else if (name.Equals("toplevel", StringComparison.OrdinalIgnoreCase))
            refused = "ensCoordsystemNewIni name parameter cannot be 'toplevel' for non-top-level Ensembl Coordinate System objects.\n";
        else if (rank == 0)
            refused = "ensCoordsystemNewIni rank parameter must be non-zero for non-top-level Ensembl Coordinate System objects.\n";
        if (refused is not null)
        {
            _dba.Warn(refused);
            throw new InvalidOperationException("The reference program dies by a fault here: a row of the table 'coord_system' gives no coordinate system.");
        }

        return new EnsCoordsystem(id, name, version, rank, isDefault, seqlevel, false);
    }

    private void MappingpathInit()
    {
        foreach (string value in _dba.Meta.Values("assembly.mapping").ToList())
        {
            var keys = value.Split(['#', '|'], StringSplitOptions.RemoveEmptyEntries);
            if (keys.Length < 2)
            {
                _dba.Warn($"coordsystemadaptorMappingpathInit got the incorrectly formatted 'assembly.mapping' value '{value}' from the Ensembl Core 'meta' table.");
                continue;
            }

            var path = new List<EnsCoordsystem?>();
            foreach (string key in keys)
            {
                var parts = key.Split(':', StringSplitOptions.RemoveEmptyEntries);
                string name = parts.Length > 0 ? parts[0] : "", version = parts.Length > 1 ? parts[1] : "";
                if (ByName(name, version) is { } cs)
                    path.Add(cs);
                else
                    _dba.Warn($"coordsystemadaptorMappingpathInit could not load an Ensembl Coordinate System for name '{name}' and version '{version}', as specified in the Ensembl Core 'meta' table by '{value}'.");
            }

            if (value.Contains('#', StringComparison.Ordinal) && path.Count == 2)
                path.Insert(1, null);
            if (path.Count > 0 && path[0] is { } first && path[^1] is { } last)
            {
                string mapkey = $"{first.Key}|{last.Key}";
                if (!_paths.TryGetValue(mapkey, out var previous) || path.Count < previous.Count)
                    Store(mapkey, path);
            }
            else
            {
                _dba.Warn($"coordsystemadaptorMappingpathInit requires that both, first and last Ensembl Coordinate System objects of a mapping path are defined. See Ensembl Core 'meta.meta_value' '{value}'.");
            }
        }
    }

    private void Store(string key, List<EnsCoordsystem?> path)
    {
        _pathOrder.Put(key);
        _paths[key] = path;
    }

    private void SeqregionMapInit()
    {
        var tokens = _dba.Connection.Database.Split('_', StringSplitOptions.RemoveEmptyEntries);
        string build = tokens.Length < 2 ? "" : $"{tokens[^2]}_{tokens[^1]}";
        foreach (var row in _dba.Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT seq_region_mapping.internal_seq_region_id, seq_region_mapping.external_seq_region_id FROM mapping_set, seq_region_mapping, seq_region, coord_system WHERE mapping_set.schema_build = '{build}' AND mapping_set.mapping_set_id = seq_region_mapping.mapping_set_id AND seq_region_mapping.internal_seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = coord_system.coord_system_id AND coord_system.species_id = {_dba.Id}")))
        {
            uint inner = EnsColumn.Uint(row, 0), outer = EnsColumn.Uint(row, 1);
            _external.TryAdd(inner, outer);
            _internal.TryAdd(outer, inner);
        }
    }

    public uint Internal(uint external) => _internal.GetValueOrDefault(external, external);

    public uint External(uint inner) => _external.GetValueOrDefault(inner, inner);

    public EnsCoordsystem? ById(uint identifier) => identifier == 0 ? null : _byId.GetValueOrDefault(identifier);

    public EnsCoordsystem? Seqlevel => _seqlevel;

    /// <summary><c>ensCoordsystemadaptorFetchAll</c>: in the order of the ranks.</summary>
    public List<EnsCoordsystem> All() => [.. _byId.Values.OrderBy(c => c.Rank)];

    /// <summary><c>ensCoordsystemadaptorFetchByName</c>.</summary>
    public EnsCoordsystem? ByName(string name, string version)
    {
        if (name.Equals("seqlevel", StringComparison.OrdinalIgnoreCase))
            return _seqlevel;
        if (name.Equals("toplevel", StringComparison.OrdinalIgnoreCase))
            return _toplevel;
        if (!_byName.TryGetValue(name, out var versions))
            return null;
        return version.Length > 0 ? versions.Map.GetValueOrDefault(version) : versions.Order.Keys().Select(k => versions.Map[k]).FirstOrDefault(c => c.Default);
    }

    /// <summary><c>ensCoordsystemadaptorGetMappingpath</c>: the stored path, or one through a system both are mapped to.</summary>
    public List<EnsCoordsystem?>? Mappingpath(EnsCoordsystem cs1, EnsCoordsystem cs2)
    {
        if (_paths.TryGetValue($"{cs1.Key}|{cs2.Key}", out var path) && path.Count > 0)
            return path;
        if (_paths.TryGetValue($"{cs2.Key}|{cs1.Key}", out path) && path.Count > 0)
            return path;
        var mid1 = new HashSet<string>(StringComparer.Ordinal);
        var mid2 = new HashSet<string>(StringComparer.Ordinal);
        foreach (string key in _pathOrder.Keys().ToList())
        {
            var stored = _paths[key];
            if (stored.Count != 2)
                continue;
            if (Through(stored, cs1, cs2, mid2, mid1, (cs1, cs2), "uses an implicitmapping path", out var found))
                return found;
            if (Through(stored, cs2, cs1, mid1, mid2, (cs1, cs2), "uses an implicit mapping path", out found))
                return found;
        }

        return null;
    }

    // one side of the search: the other end of a path of one of the systems, when the other system reaches it too
    private bool Through(List<EnsCoordsystem?> stored, EnsCoordsystem from, EnsCoordsystem to, HashSet<string> others, HashSet<string> mine, (EnsCoordsystem First, EnsCoordsystem Second) call, string said,
        out List<EnsCoordsystem?>? found)
    {
        var (first, second) = call;
        found = null;
        EnsCoordsystem csp0 = stored[0]!, csp1 = stored[1]!;
        int match = -1;
        if (csp0.Matches(from))
            match = 1;
        if (csp1.Matches(from))
            match = 0;
        if (match < 0)
            return false;
        var mid = stored[match]!;
        if (!others.Contains(mid.Key))
        {
            mine.Add(mid.Key);
            return false;
        }

        found = [from, mid, to];
        Store($"{from.Key}|{to.Key}", found);
        // the message names the systems in the order of the call, whichever end the path starts at
        _dba.Warn($"ensCoordsystemadaptorGetMappingpath {said} between Ensembl Coordinate System objects '{first.Text}' and '{second.Text}'.\nAn explicit 'assembly.mapping' entry should be added to the Ensembl Core 'meta' table.\nExample: '{first.Text}|{mid.Text}|{second.Text}'\n");
        return true;
    }
}

/// <summary>A type of attributes (<c>AjSEnsAttributetype</c>): the identifier and the code.</summary>
internal sealed record EnsAttributeType(uint Id, string Code);

/// <summary>An attribute of a sequence region, transcript or translation: the code of its type and its value.</summary>
internal sealed record EnsAttribute(string Code, string Value)
{
    public bool Is(string code) => Code.Equals(code, StringComparison.OrdinalIgnoreCase);
}

/// <summary>A sequence region (<c>AjSEnsSeqregion</c>).</summary>
internal sealed class EnsSeqregion(EnsDba dba, uint id, EnsCoordsystem coordsystem, string name, int length)
{
    private List<EnsAttribute>? _attributes;

    public uint Id { get; } = id;
    public EnsCoordsystem Coordsystem { get; } = coordsystem;
    public string Name { get; } = name;
    public int Length { get; } = length;

    /// <summary>The attributes of the code.</summary>
    public IEnumerable<EnsAttribute> Attributes(string code) => (_attributes ??= dba.Attributes("seq_region_attrib", "seq_region_id", Id)).Where(a => a.Is(code));

    public bool Matches(EnsSeqregion other) =>
        ReferenceEquals(this, other)
        || ((Id == 0 || other.Id == 0 || Id == other.Id) && Coordsystem.Matches(other.Coordsystem) && Name == other.Name && Length == other.Length);
}

/// <summary><c>ensseqregion.c</c>: the sequence regions by identifier.</summary>
internal sealed class EnsSeqregions(EnsDba dba)
{
    private const string Columns = "SELECT seq_region.seq_region_id, seq_region.name, seq_region.coord_system_id, seq_region.length FROM ";
    private readonly Dictionary<uint, EnsSeqregion> _byId = [];
    private bool _locusReference;

    /// <summary>The region of the values, or null when they give none (<c>ensSeqregionNewIni</c>).</summary>
    public EnsSeqregion? New(uint id, EnsCoordsystem? coordsystem, string name, int length) =>
        coordsystem is null || name.Length == 0 || length <= 0 ? null : new EnsSeqregion(dba, id, coordsystem, name, length);

    public void Insert(EnsSeqregion? region)
    {
        if (region is not null)
            _byId.TryAdd(region.Id, region);
    }

    private List<EnsSeqregion?> Fetch(string statement)
    {
        var coordsystems = dba.Coordsystems;
        var found = new List<EnsSeqregion?>();
        foreach (var row in dba.Rows(statement))
        {
            uint id = EnsColumn.Uint(row, 0), csid = EnsColumn.Uint(row, 2);
            var cs = coordsystems.ById(csid);
            if (cs is null)
                dba.Warn($"seqregionadaptorFetchAllbyStatement got an Ensembl Sequence Region with identifier {id} that references a non-existent Ensembl Coordinate System with identifier {csid}.");
            found.Add(New(id, cs, EnsColumn.Str(row, 1), EnsColumn.Int(row, 3)));
        }

        return found;
    }

    public EnsSeqregion? ById(uint identifier)
    {
        if (identifier == 0)
            return null;
        if (_byId.TryGetValue(identifier, out var cached))
            return cached;
        var found = Fetch(string.Create(CultureInfo.InvariantCulture, $"{Columns}seq_region WHERE seq_region.seq_region_id = {identifier}"));
        if (found.Count > 1)
        {
            dba.Warn($"ensSeqregionadaptorFetchByIdentifier got more than one Ensembl Sequence Region for identifier {identifier}.\n");
            return null;
        }

        var region = found.Count == 1 ? found[0] : null;
        Insert(region);
        return region;
    }

    // ensSliceTypeFromSeqregion asks whether the region is a locus reference genomic one: their list is read once
    public void LocusReference()
    {
        if (_locusReference)
            return;
        _locusReference = true;
        string code = dba.Escape("LRG"), value = dba.Escape("1");
        foreach (var region in Fetch($"{Columns}attrib_type, seq_region_attrib, seq_region WHERE attrib_type.code = '{code}' AND attrib_type.attrib_type_id = seq_region_attrib.attrib_type_id AND seq_region_attrib.seq_region_id = seq_region.seq_region_id AND seq_region_attrib.value = '{value}'"))
            Insert(region);
    }
}

/// <summary>A slice (<c>AjSEnsSlice</c>): a part of a sequence region and its strand.</summary>
internal sealed class EnsSlice
{
    private bool? _circular;

    private EnsSlice(EnsDba dba, EnsSeqregion region, int start, int end, int strand) => (Dba, Seqregion, Start, End, Strand) = (dba, region, start, end, strand);

    public EnsDba Dba { get; }
    public EnsSeqregion Seqregion { get; }
    public int Start { get; }
    public int End { get; }
    public int Strand { get; }
    public EnsCoordsystem Coordsystem => Seqregion.Coordsystem;
    public uint SeqregionId => Seqregion.Id;
    public int SeqregionLength => Seqregion.Length;

    /// <summary><c>ensSliceNewIni</c>: null for a region of the top level or a strand that is no strand.</summary>
    public static EnsSlice? New(EnsDba dba, EnsSeqregion? region, int start, int end, int strand)
    {
        if (region is null || region.Coordsystem.Toplevel || strand is not (1 or -1))
            return null;
        dba.Seqregions.LocusReference();
        return new EnsSlice(dba, region, start, end, strand);
    }

    /// <summary><c>ensSliceadaptorFetchBySeqregionIdentifier</c>.</summary>
    /// <exception cref="EmbossFatalException">The start lies behind the end.</exception>
    public static EnsSlice? Fetch(EnsDba dba, uint seqregion, int start, int end, int strand)
    {
        if (seqregion == 0 || dba.Seqregions.ById(seqregion) is not { } region)
            return null;
        if (start == 0)
            start = 1;
        if (end == 0)
            end = region.Length;
        if (strand == 0)
            strand = 1;
        if (start > unchecked(end + 1))
            throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in ensslice.c at line 6061:\nensSliceadaptorFetchBySeqregionIdentifier requires the Slice start {start} to be less than or equal to the end {end} + 1 for Ensembl Sequence Region identifier {(int)seqregion}."));
        return New(dba, region, start, end, strand);
    }

    public bool Circular => _circular ??= Seqregion.Attributes("circular_seq").Any();

    /// <summary><c>ensSliceCalculateRegion</c>.</summary>
    public uint Region(int start, int end)
    {
        if (start <= end)
            return unchecked((uint)end - (uint)start + 1u);
        if (!Circular)
            throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in ensslice.c at line 1381:\nensSliceCalculateRegion cannot calculate the length of a region on a linear Ensembl Slice, where the start coordinate ({start}) is greater than the end coordinate ({end})."));
        return unchecked((uint)SeqregionLength - (uint)start + 1u + (uint)end);
    }

    public int Length => unchecked((int)Region(Start, End));

    public bool Matches(EnsSlice? other) =>
        other is not null && (ReferenceEquals(this, other) || (Seqregion.Matches(other.Seqregion) && Start == other.Start && End == other.End && Strand == other.Strand));

    /// <summary><c>ensSliceFetchSliceexpanded</c> without force: null when the ends cross on a linear region.</summary>
    public EnsSlice? Expanded(int five, int three)
    {
        var (sshift, eshift) = Strand > 0 ? (five, three) : (three, five);
        int start = unchecked(Start - sshift), end = unchecked(End + eshift), length = SeqregionLength;
        bool circular = Circular;
        if ((start <= 0 || start > length || end <= 0 || end > length) && circular)
        {
            if (start <= 0)
                start += length;
            if (start > length)
                start -= length;
            if (end <= 0)
                end += length;
            if (end > length)
                end -= length;
        }

        return start > end && !circular ? null : Fetch(Dba, SeqregionId, start, end, Strand);
    }
}

/// <summary><c>ensmetacoordinate.c</c>: the coordinate systems in which a table has features, and the length of its longest one.</summary>
internal sealed class EnsMetacoordinates
{
    private readonly EnsDba _dba;
    private readonly Dictionary<string, List<uint>> _byName = new(StringComparer.Ordinal);
    private readonly Dictionary<uint, Dictionary<string, int>> _lengths = [];

    public EnsMetacoordinates(EnsDba dba)
    {
        _dba = dba;
        string identifiers = string.Join(", ", dba.Coordsystems.All().Select(c => c.Id.ToString(CultureInfo.InvariantCulture)));
        foreach (var row in dba.Rows($"SELECT meta_coord.table_name, meta_coord.coord_system_id, meta_coord.max_length FROM meta_coord WHERE meta_coord.coord_system_id IN ({identifiers})"))
        {
            string name = EnsColumn.Str(row, 0).ToLowerInvariant();
            uint id = EnsColumn.Uint(row, 1);
            if (!_byName.TryGetValue(name, out var list))
                _byName[name] = list = [];
            list.Add(id);
            if (!_lengths.TryGetValue(id, out var table))
                _lengths[id] = table = new Dictionary<string, int>(StringComparer.Ordinal);
            table[name] = EnsColumn.Int(row, 2);
        }
    }

    /// <summary><c>ensMetacoordinateadaptorRetrieveAllCoordsystems</c>: in the reverse of the order of the rows.</summary>
    public List<EnsCoordsystem> Coordsystems(string table)
    {
        var found = new List<EnsCoordsystem>();
        if (!_byName.TryGetValue(table, out var list))
            return found;
        foreach (uint id in list)
        {
            found.Insert(0, _dba.Coordsystems.ById(id)
                ?? throw new EmbossFatalException($"\n   EMBOSS An error in ensmetacoordinate.c at line 564:\nensMetacoordinateadaptorRetrieveAllCoordsystems Ensembl Core 'meta_coord' table refers to non-existing Ensembl Coordinate System with identifier {id}\n"));
        }

        return found;
    }

    /// <summary><c>ensMetacoordinateadaptorRetrieveMaximumlength</c>.</summary>
    public int MaximumLength(EnsCoordsystem cs, string table)
    {
        if (!_lengths.TryGetValue(cs.Id, out var lengths))
            return 0;
        return lengths.TryGetValue(table, out int length)
            ? length
            : throw new InvalidOperationException($"The reference program dies by a fault here: the table 'meta_coord' has no row of '{table}' for the coordinate system {cs.Id}.");
    }
}

/// <summary>A row of <c>assembly_exception</c>: a part of a region that takes its sequence from another region.</summary>
internal sealed record EnsAssemblyException(uint ReferenceRegion, uint ReferenceStart, uint ReferenceEnd, bool PseudoAutosomal, uint ExceptionRegion, uint ExceptionStart, uint ExceptionEnd);

/// <summary><c>ensassemblyexception.c</c>: the exceptions of a species by reference region.</summary>
internal sealed class EnsAssemblyExceptions
{
    private readonly Dictionary<uint, List<EnsAssemblyException>> _byRegion = [];

    public EnsAssemblyExceptions(EnsDba dba)
    {
        foreach (var row in dba.Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT assembly_exception.assembly_exception_id, assembly_exception.seq_region_id, assembly_exception.seq_region_start, assembly_exception.seq_region_end, assembly_exception.exc_type, assembly_exception.exc_seq_region_id, assembly_exception.exc_seq_region_start, assembly_exception.exc_seq_region_end, assembly_exception.ori FROM assembly_exception, seq_region, coord_system WHERE seq_region.seq_region_id = assembly_exception.seq_region_id AND seq_region.coord_system_id = coord_system.coord_system_id AND coord_system.species_id = {dba.Id}")))
        {
            string type = EnsColumn.Str(row, 4);
            if (type is not ("HAP" or "PAR" or "PATCH_FIX" or "PATCH_NOVEL" or "HAP REF" or "PATCH_FIX REF" or "PATCH_NOVEL REF"))
                throw new EmbossFatalException($"\n   EMBOSS An error in ensassemblyexception.c at line 1639:\nassemblyexceptionadaptorFetchAllbyStatement got unexpected Assembly Exception type '{type}' from database.\n");
            uint region = EnsColumn.Uint(row, 1), other = EnsColumn.Uint(row, 5);
            if (region == 0 || other == 0)
                throw new InvalidOperationException("The reference program dies by a fault here: a row of the table 'assembly_exception' names no sequence region.");
            if (!_byRegion.TryGetValue(region, out var list))
                _byRegion[region] = list = [];
            list.Add(new EnsAssemblyException(region, EnsColumn.Uint(row, 2), EnsColumn.Uint(row, 3), type == "PAR", other, EnsColumn.Uint(row, 6), EnsColumn.Uint(row, 7)));
        }
    }

    public IReadOnlyList<EnsAssemblyException> Of(uint region) => _byRegion.TryGetValue(region, out var list) ? list : [];
}
