using System.Buffers.Binary;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// The iteration order of the keys of a <c>std::unordered_map</c> / <c>std::unordered_set</c> of the GNU C++ library (libstdc++) into which they are inserted one by one (unique keys, no erase, maximum load
/// factor 1). Reference programs built with g++ visit such containers in this order and their output depends on it; other C++ libraries order them differently.
/// All elements are in one list; a new element goes to the front of its bucket, or to the front of the list when its bucket is empty; more elements than buckets lead to the next prime of
/// <c>_Prime_rehash_policy</c> and a table that is filled in the order of the list (<c>bits/hashtable.h</c>: <c>_M_insert_bucket_begin</c>, <c>_M_rehash_aux</c>).
/// </summary>
/// <typeparam name="TKey">The key type.</typeparam>
public sealed class LibstdcxxUnorderedKeys<TKey>
{
    private const int End = -1, Empty = -2, BeforeBegin = -1; // links, and the element before the first one of a bucket

    private readonly Func<TKey, ulong> _hash;
    private readonly List<TKey> _keys = [];
    private readonly List<ulong> _hashes = [];
    private readonly List<int> _next = [];
    private int[] _before = [];      // bucket -> the element before its first one in the list
    private int _first = End, _size; // head of the list; bucket counts taken so far

    /// <summary>Creates an empty map with the given <c>std::hash</c> of the keys.</summary>
    /// <param name="hash">The hash function of the C++ container (the identity for integer keys).</param>
    public LibstdcxxUnorderedKeys(Func<TKey, ulong> hash)
    {
        ArgumentNullException.ThrowIfNull(hash);
        _hash = hash;
    }

    /// <summary>The keys in iteration order.</summary>
    public IEnumerable<TKey> Keys
    {
        get
        {
            for (int element = _first; element != End; element = _next[element])
                yield return _keys[element];
        }
    }

    /// <summary>Adds a key that is not yet present (presence is not checked).</summary>
    /// <param name="key">The key.</param>
    public void Add(TKey key)
    {
        int element = _keys.Count;
        _keys.Add(key);
        _hashes.Add(_hash(key));
        _next.Add(End);
        if (element + 1 > _before.Length)
            Rehash(LibstdcxxUnorderedKeys.BucketCounts[_size++]);

        int bucket = Bucket(element);
        if (_before[bucket] != Empty)
        {
            InsertAfter(_before[bucket], element);
            return;
        }

        _next[element] = _first;
        _first = element;
        if (_next[element] != End)
            _before[Bucket(_next[element])] = element;
        _before[bucket] = BeforeBegin;
    }

    /// <summary>Returns to the state of a newly constructed map (unlike <c>std::unordered_map::clear</c>, which keeps the bucket count).</summary>
    public void Reset()
    {
        _keys.Clear();
        _hashes.Clear();
        _next.Clear();
        _before = [];
        _first = End;
        _size = 0;
    }

    private int Bucket(int element) => (int)(_hashes[element] % (ulong)_before.Length);

    private void Rehash(int buckets)
    {
        _before = new int[buckets];
        Array.Fill(_before, Empty);
        int moved = _first, lastBucket = 0;
        _first = End;
        while (moved != End)
        {
            int following = _next[moved], bucket = Bucket(moved);
            if (_before[bucket] == Empty)
            {
                _next[moved] = _first;
                _first = moved;
                _before[bucket] = BeforeBegin;
                if (_next[moved] != End)
                    _before[lastBucket] = moved;
                lastBucket = bucket;
            }
            else
            {
                InsertAfter(_before[bucket], moved);
            }

            moved = following;
        }
    }

    private void InsertAfter(int previous, int element)
    {
        if (previous == BeforeBegin)
        {
            _next[element] = _first;
            _first = element;
        }
        else
        {
            _next[element] = _next[previous];
            _next[previous] = element;
        }
    }
}

/// <summary>Companion of <see cref="LibstdcxxUnorderedKeys{TKey}"/> for elements known by their hashes.</summary>
public static class LibstdcxxUnorderedKeys
{
    // Bucket counts that a std::unordered_map takes one after another when elements are inserted one by one (_Prime_rehash_policy; printed by a compiled program, g++ 13.3).
    internal static readonly int[] BucketCounts =
    [
        13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689, 24607243, 49969847, 101473717, 206062531, 418451333, 849749479,
        1725587117,
    ];

    /// <summary>The iteration order after inserting elements with these hashes one by one: the insertion numbers of the elements.</summary>
    /// <param name="hashes">The hash of every element, in insertion order.</param>
    public static int[] Order(IReadOnlyList<ulong> hashes)
    {
        ArgumentNullException.ThrowIfNull(hashes);
        var map = new LibstdcxxUnorderedKeys<int>(i => hashes[i]);
        for (int i = 0; i < hashes.Count; i++)
            map.Add(i);
        return [.. map.Keys];
    }
}

/// <summary><c>std::hash</c> of the GNU C++ library.</summary>
public static class LibstdcxxHash
{
    /// <summary>
    /// <c>std::hash&lt;std::string&gt;</c> of these bytes (<c>std::_Hash_bytes(ptr, len, 0xc70f6907)</c>, 64-bit): the MurmurHash64A variant of <c>libstdc++-v3/libsupc++/hash_bytes.cc</c>
    /// (multiplier <c>0xc6a4a7935bd1e995</c>, 8-byte blocks little-endian, the tail loaded as a little-endian integer of the remaining 1-7 bytes, final <c>shift_mix</c> ×2).
    /// </summary>
    /// <param name="bytes">The bytes of the string.</param>
    public static ulong Bytes(ReadOnlySpan<byte> bytes)
    {
        const ulong Mul = 0xc6a4a7935bd1e995UL;
        const ulong Seed = 0xc70f6907UL;
        unchecked
        {
            int aligned = bytes.Length & ~7;
            ulong hash = Seed ^ ((ulong)bytes.Length * Mul);
            for (int p = 0; p < aligned; p += 8)
            {
                ulong data = BinaryPrimitives.ReadUInt64LittleEndian(bytes[p..]) * Mul;
                data = (data ^ (data >> 47)) * Mul;
                hash = (hash ^ data) * Mul;
            }

            if (aligned < bytes.Length)
            {
                ulong data = 0;
                for (int i = bytes.Length - 1; i >= aligned; i--)
                    data = (data << 8) + bytes[i];
                hash = (hash ^ data) * Mul;
            }

            hash = (hash ^ (hash >> 47)) * Mul;
            return hash ^ (hash >> 47);
        }
    }
}
