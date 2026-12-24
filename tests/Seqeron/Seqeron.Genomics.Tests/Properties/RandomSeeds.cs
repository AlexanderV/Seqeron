using FsCheck;
using FsCheck.Fluent;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>Properties of data that a <see cref="Random"/> generates from a seed; FsCheck reports the seed of a failure.</summary>
internal static class RandomSeeds
{
    private static readonly Arbitrary<int> Seeds = Gen.Choose(0, int.MaxValue).ToArbitrary();

    public static Property ForAll(Action<int> assertion) => Prop.ForAll(Seeds, assertion);
}
