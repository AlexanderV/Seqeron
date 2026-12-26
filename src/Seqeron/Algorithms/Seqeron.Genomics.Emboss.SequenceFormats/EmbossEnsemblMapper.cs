// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066, S3358, S107     // the functions keep the control flow of ensmapper.c and ensassemblymapper.c

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;

/// <summary><c>ajTableuintNew</c> with values: a chained hash table of unsigned keys, whose keys come back in the order of its buckets.</summary>
internal sealed class EnsOidTable<TValue>
    where TValue : class
{
    private readonly Dictionary<uint, TValue> _values = [];
    private List<uint>?[] _buckets = new List<uint>?[EmbossStrTable.Primes[0]];

    public TValue? Get(uint key) => _values.GetValueOrDefault(key);

    public void Add(uint key, TValue value)
    {
        ulong minsize = (ulong)_values.Count / 8;
        if ((ulong)_buckets.Length < minsize)
            Resize(6 * minsize / 4);
        Insert(key);
        _values[key] = value;
    }

    private void Insert(uint key) => (_buckets[(key >> 2) % (uint)_buckets.Length] ??= []).Insert(0, key);

    private void Resize(ulong hint)
    {
        int i = 1;
        while (EmbossStrTable.Primes[i] <= hint)
            i++;
        ulong size = EmbossStrTable.Primes[i - 1];
        if (size == (ulong)_buckets.Length)
            return;
        var keys = Keys().ToList();
        _buckets = new List<uint>?[size];
        foreach (uint key in keys)
            Insert(key);
    }

    private IEnumerable<uint> Keys() => _buckets.Where(b => b is not null).SelectMany(b => b!);

    public IEnumerable<TValue> Values => Keys().Select(k => _values[k]);

    public void Clear()
    {
        _values.Clear();
        Array.Clear(_buckets);
    }
}

/// <summary>A result of a mapping (<c>AjSEnsMapperresult</c>): coordinates on another region, or a gap (<see cref="Start"/> and <see cref="End"/> of the gap).</summary>
internal sealed class EnsMapResult
{
    public bool Gap { get; private init; }
    public uint Oid { get; private init; }
    public int Start { get; set; }
    public int End { get; set; }
    public int Strand { get; private init; }
    public EnsCoordsystem? Coordsystem { get; private init; }
    public int Length => unchecked(End - Start + 1);

    public static EnsMapResult Missing(int start, int end) => new() { Gap = true, Start = start, End = end };

    public static EnsMapResult Coordinate(uint oid, int start, int end, int strand, EnsCoordsystem cs) =>
        new() { Oid = oid, Start = start, End = end, Strand = strand, Coordsystem = cs };
}

/// <summary><c>ensmapper.c</c>: pairs of equally long ranges of two coordinate systems.</summary>
internal sealed class EnsMapper(EnsCoordsystem source, EnsCoordsystem target)
{
    private sealed class Pair
    {
        public uint SourceOid, TargetOid;
        public int SourceStart, SourceEnd, TargetStart, TargetEnd, Orientation;
    }

    private readonly EnsOidTable<List<Pair>> _bySource = new(), _byTarget = new();
    private bool _sorted;

    public uint Count { get; private set; }

    public void Clear()
    {
        _bySource.Clear();
        _byTarget.Clear();
        Count = 0;
        _sorted = false;
    }

    /// <summary><c>ensMapperAddCoordinates</c>.</summary>
    /// <exception cref="EmbossFatalException">The two ranges differ in length.</exception>
    public void Add(uint sourceOid, int sourceStart, int sourceEnd, int orientation, uint targetOid, int targetStart, int targetEnd)
    {
        if (sourceOid == 0 || targetOid == 0)
            return;
        if (unchecked(sourceEnd - sourceStart) != unchecked(targetEnd - targetStart))
            throw new EmbossFatalException("\n   EMBOSS An error in ensmapper.c at line 4653:\nensMapperAddCoordinates cannot deal with mis-lengthed mappings so far.\n");
        var pair = new Pair { SourceOid = sourceOid, SourceStart = sourceStart, SourceEnd = sourceEnd, TargetOid = targetOid, TargetStart = targetStart, TargetEnd = targetEnd, Orientation = orientation };
        List(_bySource, sourceOid).Add(pair);
        List(_byTarget, targetOid).Add(pair);
        Count++;
        _sorted = false;
    }

    private static List<Pair> List(EnsOidTable<List<Pair>> table, uint oid)
    {
        if (table.Get(oid) is { } known)
            return known;
        var list = new List<Pair>();
        table.Add(oid, list);
        return list;
    }

    // mapperMapperpairsSort and mapperMapperpairsMerge: the lists are ordered and neighbouring pairs, taken two by two, are joined
    private void Sort()
    {
        foreach (var list in _bySource.Values)
            Order(list, p => p.SourceStart);
        foreach (var list in _byTarget.Values)
            Order(list, p => p.TargetStart);
        foreach (var list in _byTarget.Values)
        {
            int i = 0;
            while (i + 1 < list.Count)
            {
                Pair first = list[i], second = list[i + 1];
                bool delete = false;
                if (first.SourceOid == second.SourceOid && first.TargetStart == second.TargetStart)
                {
                    delete = true;
                }
                else if (first.SourceOid == second.SourceOid && first.Orientation == second.Orientation && first.TargetEnd == unchecked(second.TargetStart - 1))
                {
                    if (first.Orientation >= 0 && first.SourceEnd == unchecked(second.SourceStart - 1))
                    {
                        first.SourceEnd = second.SourceEnd;
                        first.TargetEnd = second.TargetEnd;
                        delete = true;
                    }
                    else if (first.Orientation < 0 && first.SourceStart == unchecked(second.SourceEnd + 1))
                    {
                        first.SourceStart = second.SourceStart;
                        first.TargetEnd = second.TargetEnd;
                        delete = true;
                    }
                }

                if (delete)
                {
                    list.RemoveAt(i + 1);
                    _bySource.Get(second.SourceOid)!.Remove(second);
                    i++;                                            // the joined pair is not compared again
                }
                else
                {
                    i += 2;
                }
            }

            Count = (uint)list.Count;
        }

        _sorted = true;
    }

    private static void Order(List<Pair> list, Func<Pair, int> key)
    {
        var ordered = list.OrderBy(key).ToList();
        list.Clear();
        list.AddRange(ordered);
    }

    /// <summary><c>ensMapperMap</c>: the ranges of the other side, and gaps where nothing is mapped.</summary>
    public List<EnsMapResult> Map(uint oid, int start, int end, int strand, bool fromSource)
    {
        var results = new List<EnsMapResult>();
        if (oid == 0)
            return results;
        if (start == unchecked(end + 1))
            return Insert(oid, start, end, strand, fromSource, false);
        if (!_sorted)
            Sort();
        var list = (fromSource ? _bySource : _byTarget).Get(oid);
        var other = fromSource ? target : source;
        if (list is null || list.Count == 0)
        {
            results.Add(EnsMapResult.Missing(start, end));
            return results;
        }

        int low = 0, high = list.Count - 1;
        while (high - low > 1)
        {
            int middle = (low + high) >> 1;
            if ((fromSource ? list[middle].SourceEnd : list[middle].TargetEnd) < start)
                low = middle;
            else
                high = middle;
        }

        int at = start;
        uint otherOid = 0;
        Pair? last = null;
        for (int i = low; i < list.Count; i++)
        {
            var p = list[i];
            var (from, to, toOid, toStart, toEnd) = fromSource
                ? (p.SourceStart, p.SourceEnd, p.TargetOid, p.TargetStart, p.TargetEnd)
                : (p.TargetStart, p.TargetEnd, p.SourceOid, p.SourceStart, p.SourceEnd);
            if (otherOid != 0 && otherOid != toOid)
            {
                if (from < start)
                    at = start;
            }
            else
            {
                otherOid = toOid;
            }

            if (to < start)
                continue;
            if (from > end)
                break;
            if (from > at)
            {
                results.Add(EnsMapResult.Missing(at, from - 1));
                at = from;
            }

            int s, e;
            unchecked
            {
                if (p.Orientation >= 0)
                {
                    s = toStart + (at - from);
                    e = end > to ? toEnd : toStart + (end - from);
                }
                else
                {
                    e = toEnd - (at - from);
                    s = end > to ? toStart : toEnd - (end - from);
                }
            }

            results.Add(EnsMapResult.Coordinate(toOid, s, e, p.Orientation * strand, other));
            last = p;
            at = unchecked(to + 1);
        }

        if (last is not null)
        {
            int to = fromSource ? last.SourceEnd : last.TargetEnd;
            if (to < end)
                results.Add(EnsMapResult.Missing(to + 1, end));
        }
        else
        {
            results.Add(EnsMapResult.Missing(at, end));
        }

        if (strand < 0)
            results.Reverse();
        return results;
    }

    /// <summary><c>ensMapperFastmap</c>: the range of the first pair that holds the whole region; nothing when none does.</summary>
    public List<EnsMapResult> Fastmap(uint oid, int start, int end, int strand, bool fromSource)
    {
        var results = new List<EnsMapResult>();
        if (oid == 0)
            return results;
        if (start == unchecked(end + 1))
            return Insert(oid, start, end, strand, fromSource, true);
        if (!_sorted)
            Sort();
        var list = (fromSource ? _bySource : _byTarget).Get(oid);
        var other = fromSource ? target : source;
        foreach (var p in list ?? [])
        {
            var (from, to, toOid, toStart, toEnd) = fromSource
                ? (p.SourceStart, p.SourceEnd, p.TargetOid, p.TargetStart, p.TargetEnd)
                : (p.TargetStart, p.TargetEnd, p.SourceOid, p.SourceStart, p.SourceEnd);
            if (start < from || end > to)
                continue;
            results.Add(p.Orientation >= 0
                ? EnsMapResult.Coordinate(toOid, unchecked(toStart + (start - from)), unchecked(toStart + (end - from)), strand, other)
                : EnsMapResult.Coordinate(toOid, unchecked(toEnd - (end - from)), unchecked(toEnd - (start - from)), -strand, other));
            break;
        }

        return results;
    }

    // mapperMapInsert: the two sides of the point between two bases
    private List<EnsMapResult> Insert(uint oid, int start, int end, int strand, bool fromSource, bool fastmap)
    {
        var results = new List<EnsMapResult>();
        var (lower, upper) = (end, start);                          // the two bases at the point, in their order
        var found = Map(oid, lower, upper, strand, fromSource);
        if (found.Count == 1)
        {
            (found[0].Start, found[0].End) = (found[0].End, found[0].Start);
            results.Add(found[0]);
        }
        else
        {
            if (found.Count != 2)
                throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in ensmapper.c at line 5599:\nmapperMapInsert got {found.Count} Ensembl Mapper Pair objects but expected only two.\n"));
            if (strand < 0)
                found.Reverse();
            var first = found[0];
            if (!first.Gap)
            {
                if (first.Strand * strand < 0)
                    first.End--;
                else
                    first.Start++;
                results.Add(first);
            }

            var second = found[1];
            if (!second.Gap)
            {
                if (second.Strand * strand < 0)
                    second.Start++;
                else
                    second.End++;
                if (strand < 0)
                    results.Insert(0, second);
                else
                    results.Add(second);
            }
        }

        if (fastmap && results.Count != 1)
            results.Clear();
        return results;
    }
}

/// <summary><c>ensMapperrangeregistryCheck</c>: the ranges of each region that have been registered.</summary>
internal sealed class EnsRangeRegistry
{
    private readonly Dictionary<uint, List<(int Start, int End)>> _ranges = [];

    public void Clear() => _ranges.Clear();

    /// <summary>Registers a range; <paramref name="gaps"/> receives the parts of it that were not registered before.</summary>
    public void Check(uint oid, int checkStart, int checkEnd, int start, int end, List<(int Start, int End)>? gaps)
    {
        if (start == 0 && end == 0)
            (start, end) = (checkStart, checkEnd);
        if (start > checkStart || end < checkEnd)
            return;
        if (!_ranges.TryGetValue(oid, out var list))
            _ranges[oid] = list = [];
        if (list.Count == 0)
        {
            list.Add((start, end));
            gaps?.Add((start, end));
            return;
        }

        int low = 0, high = list.Count - 1;
        while (high - low > 1)
        {
            int middle = (low + high) >> 1;
            if (list[middle].End < start)
                low = middle;
            else
                high = middle;
        }

        int gap = start, first = -1, last = -1, position = -1;
        for (int i = low; i < list.Count; i++)
        {
            var range = list[i];
            if (range.Start <= checkStart && range.End >= checkEnd)
                return;
            if (range.Start <= unchecked(end + 1) && range.End >= unchecked(start - 1))
            {
                if (first < 0)
                    first = i;
                last = i;
            }

            if (range.Start > start)
                gaps?.Add((gap, end < range.Start ? end : range.Start - 1));
            gap = start > range.End ? start : unchecked(range.End + 1);
            if (range.End >= end && position < 0)
            {
                position = i;
                break;
            }
        }

        if (gap <= end)
            gaps?.Add((gap, end));
        if (first >= 0)
        {
            var merged = (Math.Min(start, list[first].Start), Math.Max(end, list[last].End));
            list.RemoveRange(first, last - first + 1);
            list.Insert(first, merged);
        }
        else if (position >= 0)
        {
            list.Insert(position, (start, end));
        }
        else
        {
            list.Add((start, end));
        }
    }
}

/// <summary>An assembly mapper (<c>AjSEnsAssemblymapper</c>) between two coordinate systems.</summary>
internal abstract class EnsAssemblyMapper
{
    protected const uint Maximum = 1 << 11;
    protected const int ChunkBits = 20;

    /// <summary><c>ensAssemblymapperMapToSeqregion</c>.</summary>
    public abstract List<EnsMapResult> Map(EnsSeqregion region, int start, int end, int strand, EnsSeqregion? optional, bool fastmap);

    public List<EnsMapResult> MapSlice(EnsSlice slice, bool fastmap) => Map(slice.Seqregion, slice.Start, slice.End, slice.Strand, null, fastmap);
}

/// <summary>The mapper of two coordinate systems whose relation the table <c>assembly</c> holds (<c>AjSEnsGenericassemblymapper</c>).</summary>
internal sealed class EnsGenericAssemblyMapper(EnsDba dba, EnsAssemblyMappers adaptor, EnsCoordsystem assembled, EnsCoordsystem component) : EnsAssemblyMapper
{
    private readonly Dictionary<uint, HashSet<int>> _assembled = [];
    private readonly HashSet<uint> _component = [];
    private readonly EnsMapper _mapper = new(assembled, component);

    public override List<EnsMapResult> Map(EnsSeqregion region, int start, int end, int strand, EnsSeqregion? optional, bool fastmap)
    {
        bool fromAssembled;
        if (region.Coordsystem.Matches(component))
        {
            if (!_component.Contains(region.Id))
                RegisterComponent(region.Id);
            fromAssembled = false;
        }
        else if (region.Coordsystem.Matches(assembled))
        {
            RegisterAssembled(region.Id, start, end);
            fromAssembled = true;
        }
        else
        {
            throw new EmbossFatalException($"\n   EMBOSS An error in ensassemblymapper.c at line 1203:\nensGenericassemblymapperMap got an Ensembl Sequence Region, which Ensembl Coordinate System '{region.Coordsystem.Name}:{region.Coordsystem.Version}' is neither the assembled nor the component Ensembl Coordinate System of this Ensembl Generic Assembly Mapper.");
        }

        return fastmap ? _mapper.Fastmap(region.Id, start, end, strand, fromAssembled) : _mapper.Map(region.Id, start, end, strand, fromAssembled);
    }

    private void Chunk(uint region, int chunk)
    {
        if (!_assembled.TryGetValue(region, out var chunks))
            _assembled[region] = chunks = [];
        chunks.Add(chunk);
    }

    // ensAssemblymapperadaptorRegisterGenericAssembled: the chunks of 2^20 bases that have not been read
    private void RegisterAssembled(uint region, int start, int end)
    {
        if (region == 0)
            return;
        int first = start >> ChunkBits, last = end >> ChunkBits;
        if (start == unchecked(end + 1))
            (first, last) = (last, first);
        var ranges = new List<(int Start, int End)>();
        int from = int.MinValue, to = int.MinValue;
        void Flush()
        {
            if (from == int.MinValue)
                return;
            ranges.Add((from << ChunkBits, unchecked(((to + 1) << ChunkBits) - 1)));
            from = to = int.MinValue;
        }

        for (int i = first; i <= last; i++)
        {
            if (_assembled.TryGetValue(region, out var chunks) && chunks.Contains(i))
            {
                Flush();
            }
            else
            {
                if (from == int.MinValue)
                    from = i;
                to = i + 1;
                Chunk(region, i);
            }
        }

        Flush();
        if (ranges.Count == 0)
            return;
        if (_mapper.Count > Maximum)
        {
            _assembled.Clear();
            _component.Clear();
            _mapper.Clear();
            ranges = [(first << ChunkBits, unchecked(((last + 1) << ChunkBits) - 1))];
            for (int i = first; i <= last; i++)
                Chunk(region, i);
        }

        foreach (var (rangeStart, rangeEnd) in ranges)
        {
            foreach (var row in dba.Rows(string.Create(CultureInfo.InvariantCulture,
                $"SELECT assembly.cmp_start, assembly.cmp_end, assembly.cmp_seq_region_id, seq_region.name, seq_region.length, assembly.ori, assembly.asm_start, assembly.asm_end FROM assembly, seq_region WHERE assembly.asm_seq_region_id = {region} AND assembly.asm_end >= {rangeStart} AND assembly.asm_start <= {rangeEnd} AND assembly.cmp_seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = {component.Id}")))
            {
                uint other = EnsColumn.Uint(row, 2);
                if (_component.Contains(other) && !adaptor.Multiple(other))
                    continue;
                _component.Add(other);
                _mapper.Add(region, EnsColumn.Int(row, 6), EnsColumn.Int(row, 7), EnsColumn.Int(row, 5), other, EnsColumn.Int(row, 0), EnsColumn.Int(row, 1));
                dba.Seqregions.Insert(dba.Seqregions.New(other, component, EnsColumn.Str(row, 3), EnsColumn.Int(row, 4)));
            }
        }
    }

    // ensAssemblymapperadaptorRegisterGenericComponent
    private void RegisterComponent(uint region)
    {
        if (region == 0 || (_component.Contains(region) && !adaptor.Multiple(region)))
            return;
        var rows = dba.Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT assembly.asm_start, assembly.asm_end, assembly.asm_seq_region_id, seq_region.name, seq_region.length FROM assembly, seq_region WHERE assembly.cmp_seq_region_id = {region} AND assembly.asm_seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = {assembled.Id}"));
        if (rows.Count == 0)
        {
            _component.Add(region);
            return;
        }

        if (rows.Count > 1)
            throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in ensassemblymapper.c at line 6884:\nensAssemblymapperadaptorRegisterGenericComponent found multiple assembled Ensembl Sequence Region objects for the single component Ensembl Sequence Region with identifier {region}.\nRemember that multiple mappings require the '#' operator in Ensembl Core \"meta.meta_value\" entries with \"meta.meta_key\" = \"assembly.mapping\".\n"));
        foreach (var row in rows)
        {
            RegisterAssembled(EnsColumn.Uint(row, 2), EnsColumn.Int(row, 0), EnsColumn.Int(row, 1));
        }
    }
}

/// <summary>The mapper of two coordinate systems that are related through a third, or whose sequences are shared (<c>AjSEnsChainedassemblymapper</c>).</summary>
internal sealed class EnsChainedAssemblyMapper(EnsDba dba, EnsCoordsystem source, EnsCoordsystem? middle, EnsCoordsystem target) : EnsAssemblyMapper
{
    private const string AssembledToComponent = "SELECT assembly.cmp_start, assembly.cmp_end, assembly.cmp_seq_region_id, seq_region.name, seq_region.length, assembly.ori, assembly.asm_start, assembly.asm_end FROM assembly, seq_region WHERE assembly.asm_seq_region_id = {0} AND {1} <= assembly.asm_end AND {2} >= assembly.asm_start AND assembly.cmp_seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = {3}";
    private const string ComponentToAssembled = "SELECT assembly.asm_start, assembly.asm_end, assembly.asm_seq_region_id, seq_region.name, seq_region.length, assembly.ori, assembly.cmp_start, assembly.cmp_end FROM assembly, seq_region WHERE assembly.cmp_seq_region_id = {0} AND {1} <= assembly.cmp_end AND {2} >= assembly.cmp_start AND assembly.asm_seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = {3}";

    // the mappers "source" and "target" to "middle", and "source" to "target"
    private readonly EnsMapper _sourceMiddle = new(source, middle ?? target), _targetMiddle = new(target, middle ?? target), _sourceTarget = new(source, target);
    private readonly EnsRangeRegistry _sourceRanges = new(), _targetRanges = new();

    public override List<EnsMapResult> Map(EnsSeqregion region, int start, int end, int strand, EnsSeqregion? optional, bool fastmap)
    {
        bool insert = start == unchecked(end + 1);
        bool fromSource;
        if (region.Coordsystem.Matches(source))
            fromSource = true;
        else if (region.Coordsystem.Matches(target))
            fromSource = false;
        else
            throw new EmbossFatalException($"\n   EMBOSS An error in ensassemblymapper.c at line 2191:\nensChainedassemblymapperMap got an Ensembl Sequence Region, which Coordinate System '{region.Coordsystem.Name}:{region.Coordsystem.Version}' is neither the source nor the target Coordinate System of this Chained Assembly Mapper.");
        var (low, high) = insert ? (end, start) : (start, end);
        int from = (low >> ChunkBits) << ChunkBits, to = unchecked((((high >> ChunkBits) + 1) << ChunkBits) - 1);
        var registry = fromSource ? _sourceRanges : _targetRanges;
        var ranges = new List<(int Start, int End)>();
        registry.Check(region.Id, low, high, from, to, ranges);
        if (ranges.Count > 0)
        {
            if (_sourceMiddle.Count + _targetMiddle.Count + _sourceTarget.Count > Maximum)
            {
                _sourceMiddle.Clear();
                _targetMiddle.Clear();
                _sourceTarget.Clear();
                _sourceRanges.Clear();
                _targetRanges.Clear();
                ranges.Clear();
                registry.Check(region.Id, low, high, from, to, ranges);
            }

            Register(fromSource, region.Id, optional?.Id ?? 0, ranges);
        }

        return fastmap ? _sourceTarget.Fastmap(region.Id, start, end, strand, fromSource) : _sourceTarget.Map(region.Id, start, end, strand, fromSource);
    }

    private List<EnsCoordsystem?> Path(EnsCoordsystem from, EnsCoordsystem? to, string between, EnsCoordsystem? named)
    {
        var path = to is null ? null : dba.Coordsystems.Mappingpath(from, to);
        if (path is null || !(path.Count == 2 || (path.Count == 3 && path[1] is null)))
            throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in ensassemblymapper.c at line {(between == "source and middle" ? 5386 : 5669)}:\nensAssemblymapperadaptorRegisterChainedRegion unexpected mapping between {between} Ensembl Coordinate System objects '{from.Name}:{from.Version}' and '{named?.Name ?? "<null>"}:{named?.Version ?? "<null>"}'. Expected path length 2, but got length {path?.Count ?? 0}."));
        return path;
    }

    private static string Statement(string template, uint region, int start, int end, uint coordsystem) =>
        string.Format(CultureInfo.InvariantCulture, template, region, start, end, coordsystem);

    // ensAssemblymapperadaptorRegisterChainedRegion
    private void Register(bool fromSource, uint region, uint optional, List<(int Start, int End)> ranges)
    {
        var from = fromSource ? source : target;
        var to = fromSource ? target : source;
        var fromMiddle = fromSource ? _sourceMiddle : _targetMiddle;
        var toMiddle = fromSource ? _targetMiddle : _sourceMiddle;
        var registry = fromSource ? _sourceRanges : _targetRanges;
        var otherRegistry = fromSource ? _targetRanges : _sourceRanges;
        var path = Path(from, middle ?? to, "source and middle", middle);
        EnsCoordsystem assembled = path[0]!, component = path[^1]!;
        string toComponent = AssembledToComponent, toAssembled = ComponentToAssembled;
        if (optional != 0)
        {
            // the statements name a table alias "asm" they do not declare: a server refuses them
            var cs = dba.Seqregions.ById(optional)?.Coordsystem;
            if (cs is not null && assembled.Matches(cs))
                toAssembled += string.Create(CultureInfo.InvariantCulture, $" AND asm.asm_seq_region_id = {optional}");
            else if (cs is not null && component.Matches(cs))
                toComponent += string.Create(CultureInfo.InvariantCulture, $" AND asm.cmp_seq_region_id = {optional}");
            else
                dba.Warn("ensAssemblymapperadaptorRegisterChainedRegion got an optional Sequence Region, which is neither linked to the source nor target Coordinate System.");
        }

        string template = from.Matches(assembled) ? toComponent : toAssembled;
        var units = new List<(uint Oid, int Start, int End)>();
        var middleUnits = new List<(uint Oid, int Start, int End)>();
        var reached = middle ?? to;
        foreach (var (rangeStart, rangeEnd) in ranges)
        {
            foreach (var row in dba.Rows(Statement(template, region, rangeStart, rangeEnd, reached.Id)))
            {
                int middleStart = EnsColumn.Int(row, 0), middleEnd = EnsColumn.Int(row, 1), orientation = EnsColumn.Int(row, 5), start = EnsColumn.Int(row, 6), end = EnsColumn.Int(row, 7);
                uint other = EnsColumn.Uint(row, 2);
                if (middle is not null)
                    fromMiddle.Add(region, start, end, orientation, other, middleStart, middleEnd);
                else if (fromSource)
                    _sourceTarget.Add(region, start, end, orientation, other, middleStart, middleEnd);
                else
                    _sourceTarget.Add(other, middleStart, middleEnd, orientation, region, start, end);
                units.Add((region, start, end));
                middleUnits.Add((other, middleStart, middleEnd));
                dba.Seqregions.Insert(dba.Seqregions.New(other, reached, EnsColumn.Str(row, 3), EnsColumn.Int(row, 4)));
                if (start < rangeStart || end > rangeEnd)
                    registry.Check(region, start, end, start, end, null);
            }
        }

        if (middle is null)
        {
            foreach (var unit in middleUnits)
                otherRegistry.Check(unit.Oid, unit.Start, unit.End, unit.Start, unit.End, null);
            return;
        }

        path = Path(middle, to, "intermediate and target", to);
        template = middle.Matches(path[0]!) ? toComponent : toAssembled;
        foreach (var unit in middleUnits)
        {
            foreach (var row in dba.Rows(Statement(template, unit.Oid, unit.Start, unit.End, to.Id)))
            {
                int start = EnsColumn.Int(row, 0), end = EnsColumn.Int(row, 1), orientation = EnsColumn.Int(row, 5), middleStart = EnsColumn.Int(row, 6), middleEnd = EnsColumn.Int(row, 7);
                uint other = EnsColumn.Uint(row, 2);
                toMiddle.Add(other, start, end, orientation, unit.Oid, middleStart, middleEnd);
                dba.Seqregions.Insert(dba.Seqregions.New(other, to, EnsColumn.Str(row, 3), EnsColumn.Int(row, 4)));
                otherRegistry.Check(other, start, end, start, end, null);
            }
        }

        // assemblymapperadaptorBuildCombinedMapper
        foreach (var unit in units)
        {
            int sum = 0;
            foreach (var first in fromMiddle.Map(unit.Oid, unit.Start, unit.End, 1, true))
            {
                if (first.Gap)
                {
                    sum += first.Length;
                    continue;
                }

                foreach (var second in toMiddle.Map(first.Oid, first.Start, first.End, first.Strand, false))
                {
                    if (!second.Gap)
                    {
                        int start = unchecked(unit.Start + sum), end = unchecked(start + second.Length - 1);
                        if (fromSource)
                            _sourceTarget.Add(unit.Oid, start, end, second.Strand, second.Oid, second.Start, second.End);
                        else
                            _sourceTarget.Add(second.Oid, second.Start, second.End, second.Strand, unit.Oid, start, end);
                    }

                    sum += second.Length;
                }
            }
        }
    }
}

/// <summary><c>ensAssemblymapperadaptor</c> of a database: the mappers by mapping path and the regions that are mapped more than once.</summary>
internal sealed class EnsAssemblyMappers
{
    private readonly EnsDba _dba;
    private readonly HashSet<uint> _multiple = [];
    private readonly Dictionary<string, EnsAssemblyMapper> _byPath = new(StringComparer.Ordinal);

    public EnsAssemblyMappers(EnsDba dba)
    {
        _dba = dba;
        foreach (var row in dba.Rows(string.Create(CultureInfo.InvariantCulture,
            $"SELECT seq_region_attrib.seq_region_id FROM seq_region_attrib, attrib_type, seq_region, coord_system WHERE seq_region_attrib.attrib_type_id = attrib_type.attrib_type_id AND attrib_type.code = 'MultAssem' AND seq_region_attrib.seq_region_id = seq_region.seq_region_id AND seq_region.coord_system_id = coord_system.coord_system_id AND coord_system.species_id = {dba.Id}")))
        {
            uint identifier = EnsColumn.Uint(row, 0);
            if (!_multiple.Add(identifier))
                dba.Warn($"assemblymapperadaptorMultipleMappingsInit already cached Ensembl Sequence region with identifier {identifier}.\n");
        }
    }

    public bool Multiple(uint region) => region != 0 && _multiple.Contains(region);

    /// <summary><c>ensAssemblymapperadaptorFetchByCoordsystems</c>: null when no path relates the two systems.</summary>
    public EnsAssemblyMapper? Fetch(EnsCoordsystem cs1, EnsCoordsystem cs2)
    {
        var path = _dba.Coordsystems.Mappingpath(cs1, cs2);
        if (path is null || path.Count == 0)
            return null;
        string key = string.Concat(path.Select(c => string.Create(CultureInfo.InvariantCulture, $"{c?.Id ?? 0}:")));
        if (_byPath.TryGetValue(key, out var mapper))
            return mapper;
        if (path.Count == 2)
        {
            mapper = new EnsGenericAssemblyMapper(_dba, this, path[0]!, path[1]!);
            _byPath[key] = mapper;
        }
        else if (path.Count == 3)
        {
            mapper = new EnsChainedAssemblyMapper(_dba, path[0]!, path[1], path[2]!);
            _byPath[key] = mapper;
            _byPath[string.Concat(path.AsEnumerable().Reverse().Select(c => string.Create(CultureInfo.InvariantCulture, $"{c?.Id ?? 0}:")))] = mapper;
        }
        else
        {
            string what = path.Count == 1
                ? $"at line 4271:\nensAssemblymapperadaptorFetchByCoordsystems got an incorrect mapping path from Ensembl Core 'meta' table. Zero step mapping path defined between Ensembl Coordinate System objects '{cs1.Name}:{cs1.Version}' and '{cs2.Name}:{cs2.Version}'."
                : $"at line 4369:\nensAssemblymapperadaptorFetchByCoordsystems got incorrect mapping path of length {path.Count} defined between Ensembl Coordinate System objects '{cs1.Name}:{cs1.Version}' and '{cs2.Name}:{cs2.Version}'.";
            throw new EmbossFatalException($"\n   EMBOSS An error in ensassemblymapper.c {what}");
        }

        return mapper;
    }
}
