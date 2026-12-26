namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// glibc <c>srand(seed)</c> / <c>rand()</c> (<c>stdlib/random_r.c</c>, the default TYPE_3 additive feedback generator: 31 words seeded by the
/// minimal-standard multiplier 16807, 310 outputs discarded). The one copy used by every port of a C program that draws from <c>rand()</c>
/// (SGA preprocess, ABySS RResolver, MUMmer, MetaBAT). Example: seed 1 gives 1804289383, 846930886, 1681692777, ...
/// </summary>
public sealed class GlibcRandom
{
    private readonly uint[] _state = new uint[31];
    private int _front = 3, _rear;

    /// <summary><c>srand(seed)</c>; seed 0 is replaced by 1, as glibc does.</summary>
    public GlibcRandom(uint seed = 1)
    {
        int word = seed == 0 ? 1 : unchecked((int)seed);
        _state[0] = unchecked((uint)word);
        for (int i = 1; i < _state.Length; i++)
        {
            long next = 16807L * (word % 127773) - 2836L * (word / 127773);
            if (next < 0) next += 2147483647;
            word = (int)next;
            _state[i] = (uint)word;
        }

        for (int i = 0; i < 310; i++) Next();
    }

    /// <summary><c>rand()</c>: the next value in [0, 2147483647].</summary>
    public int Next()
    {
        uint value = unchecked(_state[_front] + _state[_rear]);
        _state[_front] = value;
        _front = (_front + 1) % _state.Length;
        _rear = (_rear + 1) % _state.Length;
        return (int)(value >> 1);
    }
}
