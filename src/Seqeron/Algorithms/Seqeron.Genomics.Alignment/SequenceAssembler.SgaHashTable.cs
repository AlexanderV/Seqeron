using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SGA vertex table: google::sparse_hash_map<string, Vertex*, std::hash<string>> iteration order

    /// <summary>
    /// libstdc++ <c>std::hash&lt;std::string&gt;</c> (<c>std::_Hash_bytes(ptr, len, 0xc70f6907)</c>, 64-bit): the MurmurHash64A variant of <c>libstdc++-v3/libsupc++/hash_bytes.cc</c>
    /// (multiplier <c>0xc6a4a7935bd1e995</c>, 8-byte blocks little-endian, the tail loaded as a little-endian integer of the remaining 1-7 bytes, final <c>shift_mix</c> ×2).
    /// </summary>
    internal static ulong LibstdcxxStringHash(string key)
    {
        const ulong Mul = 0xc6a4a7935bd1e995UL;
        const ulong Seed = 0xc70f6907UL;
        byte[] b = Encoding.Latin1.GetBytes(key);
        int len = b.Length;
        int aligned = len & ~7;
        ulong hash = Seed ^ ((ulong)len * Mul);
        for (int p = 0; p < aligned; p += 8)
        {
            ulong data = BitConverter.ToUInt64(b, p);
            data *= Mul;
            data ^= data >> 47;
            data *= Mul;
            hash ^= data;
            hash *= Mul;
        }

        if ((len & 7) != 0)
        {
            ulong data = 0;
            for (int i = len - 1; i >= aligned; i--)
                data = (data << 8) + b[i];
            hash ^= data;
            hash *= Mul;
        }

        hash ^= hash >> 47;
        hash *= Mul;
        hash ^= hash >> 47;
        return hash;
    }

    /// <summary>
    /// Model of <c>google::sparse_hash_map&lt;std::string, Vertex*&gt;</c> as SGA's <c>Bigraph::m_vertices</c> uses it (<c>sparsehashtable.h</c>, <c>hashtable-common.h</c>): a power-of-two bucket array
    /// (32 at construction), quadratic probing (<c>bucknum += num_probes</c>), erase leaves a tombstone, an insert grows the table when the occupied buckets (tombstones included) would exceed
    /// 0.8 × buckets (<c>resize_delta</c>, rehash in bucket order into a table sized for the live elements), <c>clear()</c> keeps the bucket count, iteration visits the buckets in index order.
    /// The iteration order is what <c>Bigraph::visit</c>, <c>simplify</c>, <c>sweepVertices</c>, <c>renameVertices</c> and the FASTA output of <c>sga assemble</c> follow.
    /// </summary>
    private sealed class SgaHashVertexTable
    {
        private const int MinBuckets = 4;
        private const int DefaultBuckets = 32;
        private const float EnlargeFactor = 0.8f;   // HT_OCCUPANCY_PCT / 100.0f
        private const float ShrinkFactor = 0.32f;   // HT_EMPTY_PCT = int(0.4 * 80) = 32

        private enum State : byte { Empty, Present, Deleted }

        private State[] _state = [];
        private string[] _keys = [];
        private SgaVertex?[] _values = [];
        private int _buckets;
        private int _nonEmpty;
        private int _deleted;
        private int _enlargeThreshold;
        private int _shrinkThreshold;
        private bool _considerShrink;

        public SgaHashVertexTable()
        {
            Allocate(DefaultBuckets);
            ResetThresholds();
        }

        public int Count => _nonEmpty - _deleted;

        public int BucketCount => _buckets;

        private void Allocate(int buckets)
        {
            _buckets = buckets;
            _state = new State[buckets];
            _keys = new string[buckets];
            _values = new SgaVertex?[buckets];
            _nonEmpty = 0;
            _deleted = 0;
        }

        private void ResetThresholds()
        {
            _enlargeThreshold = (int)((float)_buckets * EnlargeFactor);
            _shrinkThreshold = (int)((float)_buckets * ShrinkFactor);
            _considerShrink = false;
        }

        /// <summary><c>sh_hashtable_settings::min_buckets</c>.</summary>
        private static int MinBucketsFor(int numElts, int wanted)
        {
            int sz = MinBuckets;
            while (sz < wanted || numElts >= (int)((float)sz * EnlargeFactor))
                sz *= 2;
            return sz;
        }

        /// <summary><c>find_position</c>: (bucket of the key or -1, bucket where it would be inserted or -1).</summary>
        private (int Found, int Insert) FindPosition(string key)
        {
            int mask = _buckets - 1;
            int probes = 0;
            int b = (int)(LibstdcxxStringHash(key) & (ulong)mask);
            int insertPos = -1;
            while (true)
            {
                if (_state[b] == State.Empty)
                    return (-1, insertPos == -1 ? b : insertPos);
                if (_state[b] == State.Deleted)
                {
                    if (insertPos == -1)
                        insertPos = b;
                }
                else if (string.Equals(_keys[b], key, StringComparison.Ordinal))
                    return (b, -1);
                probes++;
                b = (b + probes) & mask;
            }
        }

        /// <summary><c>move_from</c>: a new table of <paramref name="resizeTo"/> buckets holding the live elements of this one in bucket order.</summary>
        private void Rehash(int minBucketsWanted)
        {
            int resizeTo = MinBucketsFor(Count, minBucketsWanted);
            var oldState = _state;
            var oldKeys = _keys;
            var oldValues = _values;
            int oldBuckets = _buckets;
            Allocate(resizeTo);
            int mask = _buckets - 1;
            for (int i = 0; i < oldBuckets; i++)
            {
                if (oldState[i] != State.Present)
                    continue;
                int probes = 0;
                int b = (int)(LibstdcxxStringHash(oldKeys[i]) & (ulong)mask);
                while (_state[b] != State.Empty)
                {
                    probes++;
                    b = (b + probes) & mask;
                }

                _state[b] = State.Present;
                _keys[b] = oldKeys[i];
                _values[b] = oldValues[i];
                _nonEmpty++;
            }

            ResetThresholds();
        }

        /// <summary><c>maybe_shrink</c>.</summary>
        private void MaybeShrink()
        {
            int numRemain = _nonEmpty - _deleted;
            if (_shrinkThreshold > 0 && numRemain < _shrinkThreshold && _buckets > DefaultBuckets)
            {
                int sz = _buckets / 2;
                while (sz > DefaultBuckets && numRemain < (int)((float)sz * ShrinkFactor))
                    sz /= 2;
                Rehash(sz);
            }

            _considerShrink = false;
        }

        /// <summary><c>resize_delta</c>.</summary>
        private void ResizeDelta(int delta)
        {
            if (_considerShrink)
                MaybeShrink();
            if (_buckets >= MinBuckets && _nonEmpty + delta <= _enlargeThreshold)
                return;
            int neededSize = MinBucketsFor(_nonEmpty + delta, 0);
            if (neededSize <= _buckets)
                return;
            int resizeTo = MinBucketsFor(_nonEmpty - _deleted + delta, _buckets);
            if (resizeTo < neededSize)
            {
                int target = (int)((float)(resizeTo * 2) * ShrinkFactor);
                if (_nonEmpty - _deleted + delta >= target)
                    resizeTo *= 2;
            }

            Rehash(resizeTo);
        }

        /// <summary><c>insert</c>: false (and no change) when the key is present.</summary>
        public bool Add(string key, SgaVertex value)
        {
            ResizeDelta(1);
            var (found, ins) = FindPosition(key);
            if (found >= 0)
                return false;
            if (_state[ins] == State.Deleted)
                _deleted--;
            else
                _nonEmpty++;
            _state[ins] = State.Present;
            _keys[ins] = key;
            _values[ins] = value;
            return true;
        }

        public SgaVertex? Get(string key)
        {
            var (found, _) = FindPosition(key);
            return found >= 0 ? _values[found] : null;
        }

        /// <summary><c>erase(key)</c>: the bucket stays occupied by a tombstone.</summary>
        public void Remove(string key)
        {
            var (found, _) = FindPosition(key);
            if (found < 0)
                return;
            _state[found] = State.Deleted;
            _values[found] = null;
            _deleted++;
            _considerShrink = true;
        }

        /// <summary><c>clear()</c>: empties the table and keeps the bucket count.</summary>
        public void Clear()
        {
            Array.Clear(_state);
            Array.Clear(_keys);
            Array.Clear(_values);
            _nonEmpty = 0;
            _deleted = 0;
            ResetThresholds();
        }

        /// <summary>The live vertices in bucket order (a snapshot).</summary>
        public List<SgaVertex> Values()
        {
            var list = new List<SgaVertex>(Count);
            for (int i = 0; i < _buckets; i++)
                if (_state[i] == State.Present)
                    list.Add(_values[i]!);
            return list;
        }
    }

    /// <summary>Test hook: replays <c>i</c> (insert), <c>e</c> (erase) and <c>c</c> (clear) operations on the vertex hash-table model and returns the keys in iteration order with the final bucket count.</summary>
    internal static (IReadOnlyList<string> Order, int Buckets) ReplaySgaHashTable(IEnumerable<(char Op, string Key)> ops)
    {
        ArgumentNullException.ThrowIfNull(ops);
        var t = new SgaHashVertexTable();
        foreach (var (op, key) in ops)
        {
            if (op == 'i')
                t.Add(key, new SgaVertex { Id = key });
            else if (op == 'e')
                t.Remove(key);
            else if (op == 'c')
                t.Clear();
            else
                throw new ArgumentException($"Unknown operation '{op}'.", nameof(ops));
        }

        return (t.Values().Select(v => v.Id).ToList(), t.BucketCount);
    }

    /// <summary>
    /// The vertex collection of <see cref="SgaGraph"/>: ascending id order (std::map convention of the earlier ports, default) or the
    /// <c>google::sparse_hash_map</c> bucket order of the real <c>sga</c> (<see cref="SgaHashVertexTable"/>).
    /// </summary>
    private sealed class SgaVertexTable
    {
        private readonly SortedDictionary<string, SgaVertex>? _sorted;
        private readonly SgaHashVertexTable? _hash;

        public SgaVertexTable(bool hashOrder)
        {
            if (hashOrder)
                _hash = new SgaHashVertexTable();
            else
                _sorted = new SortedDictionary<string, SgaVertex>(StringComparer.Ordinal);
        }

        public bool TryAdd(string id, SgaVertex v) => _hash != null ? _hash.Add(id, v) : _sorted!.TryAdd(id, v);

        public SgaVertex? GetValueOrDefault(string id) => _hash != null ? _hash.Get(id) : _sorted!.GetValueOrDefault(id);

        public bool TryGetValue(string id, [System.Diagnostics.CodeAnalysis.NotNullWhen(true)] out SgaVertex? v)
        {
            v = GetValueOrDefault(id);
            return v != null;
        }

        public void Remove(string id)
        {
            if (_hash != null)
                _hash.Remove(id);
            else
                _sorted!.Remove(id);
        }

        /// <summary>The vertices in iteration order (a snapshot).</summary>
        public List<SgaVertex> Values() => _hash != null ? _hash.Values() : _sorted!.Values.ToList();

        public List<string> Keys() => Values().Select(v => v.Id).ToList();

        /// <summary><c>Bigraph::renameVertices(prefix)</c>: sequential names in iteration order, then the table is cleared (bucket count kept) and the vertices are inserted again in that order.</summary>
        public void Rename(string prefix)
        {
            var vs = Values();
            for (int i = 0; i < vs.Count; i++)
                vs[i].Id = prefix + i.ToString(System.Globalization.CultureInfo.InvariantCulture);
            if (_hash != null)
                _hash.Clear();
            else
                _sorted!.Clear();
            foreach (var v in vs)
                if (!TryAdd(v.Id, v))
                    throw new InvalidOperationException($"Duplicate vertex id '{v.Id}' while renaming.");
        }
    }

    #endregion
}
