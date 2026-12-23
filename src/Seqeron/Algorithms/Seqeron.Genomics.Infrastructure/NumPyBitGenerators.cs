using System.Numerics;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// NumPy <c>np.random.SeedSequence</c> (<c>numpy/random/bit_generator.pyx</c>, v2.5.3): hashes an entropy integer and a
/// spawn key into a 128-bit pool, from which seed words are generated and independent children are spawned.
/// </summary>
public sealed class NumPySeedSequence
{
    private const int PoolSize = 4;
    private const uint InitA = 0x43b0d7e5;
    private const uint MultA = 0x931e8875;
    private const uint InitB = 0x8b51f9dd;
    private const uint MultB = 0x58f38ded;
    private const uint MixMultL = 0xca01f9dd;
    private const uint MixMultR = 0x4973f715;
    private const int XShift = 16;
    private readonly uint[] _entropy;
    private readonly uint[] _spawnKey;
    private readonly uint[] _pool = new uint[PoolSize];
    private uint _childrenSpawned;

    /// <summary><c>SeedSequence(entropy, spawn_key=...)</c>.</summary>
    /// <param name="entropy">A non-negative integer of any size (an <c>int</c> converts implicitly).</param>
    /// <param name="spawnKey">Position in the tree of spawned sequences; empty for a root sequence.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="entropy"/> is negative.</exception>
    public NumPySeedSequence(BigInteger entropy, params uint[] spawnKey)
        : this(ToWords(entropy), spawnKey)
    {
    }

    private NumPySeedSequence(uint[] entropy, uint[] spawnKey)
    {
        ArgumentNullException.ThrowIfNull(spawnKey);
        _entropy = entropy;
        _spawnKey = (uint[])spawnKey.Clone();
        MixEntropy(AssembleEntropy());
    }

    /// <summary><c>SeedSequence([a, b, ...])</c>: entropy from several non-negative integers, in order.</summary>
    /// <exception cref="ArgumentOutOfRangeException">An integer is negative.</exception>
    public static NumPySeedSequence FromSequence(params BigInteger[] entropy)
    {
        ArgumentNullException.ThrowIfNull(entropy);
        return new NumPySeedSequence(entropy.SelectMany(ToWords).ToArray(), []);
    }

    /// <summary><c>generate_state(count, np.uint32)</c>.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="count"/> is negative.</exception>
    public uint[] GenerateState(int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        var state = new uint[count];
        uint hash = InitB;
        for (int i = 0; i < count; i++)
        {
            uint value = _pool[i % PoolSize] ^ hash;
            hash = unchecked(hash * MultB);
            value = unchecked(value * hash);
            state[i] = value ^ (value >> XShift);
        }

        return state;
    }

    /// <summary><c>generate_state(count, np.uint64)</c>: pairs of 32-bit words, low word first.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="count"/> is negative.</exception>
    public ulong[] GenerateState64(int count)
    {
        uint[] words = GenerateState(checked(count * 2));
        var state = new ulong[count];
        for (int i = 0; i < count; i++)
        {
            state[i] = ((ulong)words[(2 * i) + 1] << 32) | words[2 * i];
        }

        return state;
    }

    /// <summary>
    /// <c>spawn(count)</c>: children whose spawn key extends this one by a running index, which continues over calls.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="count"/> is negative.</exception>
    public NumPySeedSequence[] Spawn(int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        var children = new NumPySeedSequence[count];
        for (int i = 0; i < count; i++)
        {
            children[i] = new NumPySeedSequence(_entropy, [.. _spawnKey, _childrenSpawned++]);
        }

        return children;
    }

    // Little-endian 32-bit words; 0 is one zero word (_int_to_uint32_array).
    private static uint[] ToWords(BigInteger value)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(value, BigInteger.Zero);
        var words = new List<uint>();
        do
        {
            words.Add((uint)(value & uint.MaxValue));
            value >>= 32;
        }
        while (value > 0);

        return words.ToArray();
    }

    private uint[] AssembleEntropy()
    {
        if (_spawnKey.Length == 0)
        {
            return _entropy;
        }

        // Padding keeps a short entropy from colliding with the spawn key (NumPy >= 1.19).
        int padding = Math.Max(0, PoolSize - _entropy.Length);
        return [.. _entropy, .. new uint[padding], .. _spawnKey];
    }

    private void MixEntropy(uint[] entropy)
    {
        uint hash = InitA;
        for (int i = 0; i < PoolSize; i++)
        {
            _pool[i] = HashMix(i < entropy.Length ? entropy[i] : 0u, ref hash);
        }

        for (int source = 0; source < PoolSize; source++)
        {
            for (int target = 0; target < PoolSize; target++)
            {
                if (source != target)
                {
                    _pool[target] = Mix(_pool[target], HashMix(_pool[source], ref hash));
                }
            }
        }

        for (int source = PoolSize; source < entropy.Length; source++)
        {
            for (int target = 0; target < PoolSize; target++)
            {
                _pool[target] = Mix(_pool[target], HashMix(entropy[source], ref hash));
            }
        }
    }

    private static uint HashMix(uint value, ref uint hash)
    {
        unchecked
        {
            value ^= hash;
            hash *= MultA;
            value *= hash;
            return value ^ (value >> XShift);
        }
    }

    private static uint Mix(uint x, uint y)
    {
        uint result = unchecked((MixMultL * x) - (MixMultR * y));
        return result ^ (result >> XShift);
    }
}

/// <summary>A NumPy bit generator: the raw word stream under <c>np.random.Generator</c> and <c>RandomState</c>.</summary>
public abstract class NumPyBitGenerator
{
    private protected NumPyBitGenerator()
    {
    }

    /// <summary><c>next_uint64</c>.</summary>
    public abstract ulong NextUInt64();

    /// <summary><c>next_uint32</c>. The 64-bit generators return the low half first and buffer the high half.</summary>
    public abstract uint NextUInt32();

    /// <summary><c>next_double</c>: a uniform double in [0, 1) with 53 random bits.</summary>
    public abstract double NextDouble();
}

/// <summary>
/// NumPy <c>PCG64</c> (O'Neill 2014, XSL-RR output; the bit generator of <c>np.random.default_rng</c>) and
/// <c>PCG64DXSM</c> (<c>numpy/random/src/pcg64/pcg64.h</c>, v2.5.3).
/// </summary>
public sealed class NumPyPcg64 : NumPyBitGenerator
{
    private const ulong CheapMultiplier = 0xda942042e4dd58b5;
    private static readonly UInt128 DefaultMultiplier = new(2549297995355413924, 4865540595714422341);
    private readonly bool _dxsm;
    private readonly UInt128 _increment;
    private UInt128 _state;
    private uint? _buffered;

    /// <summary><c>PCG64(seed)</c>, or <c>PCG64DXSM(seed)</c> when <paramref name="dxsm"/> is set.</summary>
    public NumPyPcg64(NumPySeedSequence seed, bool dxsm = false)
    {
        ArgumentNullException.ThrowIfNull(seed);
        ulong[] words = seed.GenerateState64(4);
        _dxsm = dxsm;
        _increment = (new UInt128(words[2], words[3]) << 1) | UInt128.One;

        // srandom: both variants are seeded with the default multiplier; DXSM uses the cheap one only when stepping.
        _state = unchecked(((_increment + new UInt128(words[0], words[1])) * DefaultMultiplier) + _increment);
    }

    /// <inheritdoc/>
    public override ulong NextUInt64()
    {
        unchecked
        {
            if (_dxsm)
            {
                ulong high = (ulong)(_state >> 64);
                ulong low = (ulong)_state | 1;
                high ^= high >> 32;
                high *= CheapMultiplier;
                high ^= high >> 48;
                high *= low;
                _state = (_state * CheapMultiplier) + _increment;
                return high;
            }

            _state = (_state * DefaultMultiplier) + _increment;
            return BitOperations.RotateRight((ulong)(_state >> 64) ^ (ulong)_state, (int)(_state >> 122));
        }
    }

    /// <inheritdoc/>
    public override uint NextUInt32()
    {
        if (_buffered is { } high)
        {
            _buffered = null;
            return high;
        }

        ulong next = NextUInt64();
        _buffered = (uint)(next >> 32);
        return unchecked((uint)next);
    }

    /// <inheritdoc/>
    public override double NextDouble() => (NextUInt64() >> 11) * (1.0 / 9007199254740992.0);
}

/// <summary>NumPy <c>MT19937</c> (<c>numpy/random/_mt19937.pyx</c>, v2.5.3) on <see cref="MersenneTwister19937"/>.</summary>
public sealed class NumPyMt19937 : NumPyBitGenerator
{
    private readonly MersenneTwister19937 _twister;

    /// <summary><c>MT19937(seed)</c>: the state words come from the seed sequence.</summary>
    public NumPyMt19937(NumPySeedSequence seed)
    {
        ArgumentNullException.ThrowIfNull(seed);
        uint[] state = seed.GenerateState(MersenneTwister19937.StateLength);
        state[0] = 0x80000000u; // MSB is 1, assuring a non-zero initial state

        // NumPy sets pos to 623, the last loop index, so the first output is the tempered last seed word.
        _twister = MersenneTwister19937.FromState(state, MersenneTwister19937.StateLength - 1);
    }

    /// <summary>Legacy seeding of <c>np.random.seed(seed)</c> and <c>RandomState(seed)</c>.</summary>
    public NumPyMt19937(uint legacySeed)
    {
        _twister = MersenneTwister19937.FromSeed(legacySeed);
    }

    /// <inheritdoc/>
    public override ulong NextUInt64()
    {
        ulong high = _twister.NextUInt32();
        return (high << 32) | _twister.NextUInt32();
    }

    /// <inheritdoc/>
    public override uint NextUInt32() => _twister.NextUInt32();

    /// <inheritdoc/>
    public override double NextDouble()
    {
        uint a = _twister.NextUInt32() >> 5;
        uint b = _twister.NextUInt32() >> 6;
        return ((a * 67108864.0) + b) / 9007199254740992.0;
    }
}
