using System.Collections;
using System.Diagnostics.CodeAnalysis;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Chromosome sizes from a chromAlias bigBed, as <c>bedToBigBed -sizesIsChromAliasBb</c> (kent <c>bbiAlias.c</c>):
/// a name is looked up among the chromosomes of the file (a <c>chr</c> prefix that is not found is dropped), then in
/// its extra name indexes; the size is the end of the item found. The items written keep the name used in the BED
/// input, and <see cref="BigBedWriter"/> rejects a second name of a sequence already seen.
/// </summary>
public sealed class BigBedChromosomeAliases : IReadOnlyDictionary<string, long>
{
    private readonly Dictionary<string, (long Size, IReadOnlyList<string> Aliases)> _names = new(StringComparer.Ordinal);
    private readonly Dictionary<string, (long Size, IReadOnlyList<string> Aliases)> _native = new(StringComparer.Ordinal);

    private BigBedChromosomeAliases(BigBedReader reader)
    {
        var indexed = reader.GetIndexedFields();
        if (indexed.Count == 0)
            throw new InvalidDataException("A chromAlias bigBed needs at least one extra name index.");
        var fieldNames = reader.GetFieldNames();
        var columns = indexed.Select(f => fieldNames.ToList().IndexOf(f) - 3).ToArray();

        var items = reader.ReadItems().ToList();
        foreach (var chromosome in reader.Chromosomes)
        {
            var first = reader.Query(chromosome.Name, 0, 1).Take(1).ToList();
            if (first.Count > 0)
                _native[chromosome.Name] = (first[0].End, first[0].RestFields);
        }

        // kent tries the indexes from the last to the first.
        for (int i = columns.Length - 1; i >= 0; i--)
        {
            foreach (var item in items)
            {
                var values = item.RestFields;
                if (columns[i] >= 0 && columns[i] < values.Count)
                    _names.TryAdd(values[columns[i]], (item.End, values));
            }
        }
    }

    /// <summary>Reads the aliases of a chromAlias bigBed file.</summary>
    /// <exception cref="InvalidDataException">Not a bigBed, or it has no extra index.</exception>
    public static BigBedChromosomeAliases Open(string filePath)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        using var reader = BigBedReader.Open(filePath);
        return new BigBedChromosomeAliases(reader);
    }

    private bool TryFind(string name, out (long Size, IReadOnlyList<string> Aliases) entry) =>
        _native.TryGetValue(name, out entry)
        || (name.StartsWith("chr", StringComparison.Ordinal) && _native.TryGetValue(name[3..], out entry))
        || _names.TryGetValue(name, out entry);

    /// <summary>The alias columns of the sequence that <paramref name="name"/> names (empty when unknown).</summary>
    public IReadOnlyList<string> GetAliases(string name) =>
        TryFind(name, out var entry) ? entry.Aliases : Array.Empty<string>();

    /// <inheritdoc/>
    public bool TryGetValue(string key, [MaybeNullWhen(false)] out long value)
    {
        ArgumentNullException.ThrowIfNull(key);
        bool found = TryFind(key, out var entry);
        value = entry.Size;
        return found;
    }

    /// <inheritdoc/>
    public long this[string key] => TryGetValue(key, out long size) ? size : throw new KeyNotFoundException(key);

    /// <inheritdoc/>
    public bool ContainsKey(string key) => TryGetValue(key, out _);

    /// <summary>The chromosome names of the file and the indexed aliases.</summary>
    public IEnumerable<string> Keys => _native.Keys.Union(_names.Keys, StringComparer.Ordinal);

    /// <inheritdoc/>
    public IEnumerable<long> Values => Keys.Select(k => this[k]);

    /// <inheritdoc/>
    public int Count => Keys.Count();

    /// <inheritdoc/>
    public IEnumerator<KeyValuePair<string, long>> GetEnumerator() =>
        Keys.Select(k => KeyValuePair.Create(k, this[k])).GetEnumerator();

    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
}
