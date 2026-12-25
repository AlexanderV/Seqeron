using System.Globalization;
using System.Numerics;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// NumPy random streams and reductions. Every expected value was produced by NumPy 2.5.3 (Python 3.13), except the
/// MT19937 check value, which is the one the C++ standard gives for std::mt19937 ([rand.predef]).
/// </summary>
[TestFixture]
public class NumPyRandom_Tests
{
    private static readonly TestCaseData[] Streams =
    [
        new TestCaseData(RandomStream.NumPyPcg64, new double[] { 0.6758313379812818, 0.21432320123825765, 0.3094520308816917 }, new long[] { 0, 6, 4, 93, 398, 92662, 7, 0 },
            new long[] { 0, 0, 2, 12, 8, 248, 100450 }, new long[] { 0, 4, 127, 3, 43, 0, 823 }, new[] { 3, 2, 2, 3, 2, 3, 1, 0 }, 0.6961189834824061),
        new TestCaseData(RandomStream.NumPyPcg64Dxsm, new double[] { 0.972729108809399, 0.2073509858989786, 0.10664431416482778 }, new long[] { 0, 6, 0, 93, 383, 92248, 7, 0 },
            new long[] { 0, 1, 6, 9, 9, 260, 99795 }, new long[] { 0, 2, 126, 0, 42, 0, 830 }, new[] { 1, 2, 1, 1, 3, 3, 2, 1 }, 0.6714680204900515),
        new TestCaseData(RandomStream.NumPyRandomState, new double[] { 0.5880145188953979, 0.6991087476815825, 0.18815196003850598 }, new long[] { 0, 4, 0, 88, 416, 92803, 7, 0 },
            new long[] { 0, 1, 5, 11, 9, 240, 100250 }, new long[] { 0, 2, 111, 2, 38, 0, 847 }, new[] { 2, 2, 3, 1, 0, 3, 3, 1 }, 0.9997413066863959),
    ];

    // One generator seeded with 2024: random() x 3, binomial, poisson, multinomial, choice, random(). The last value
    // shows that every sampler consumed as many draws as NumPy's.
    [TestCaseSource(nameof(Streams))]
    public void Samplers_OnOneStream_EqualNumPy(
        RandomStream stream, double[] uniforms, long[] binomials, long[] poissons, long[] multinomial, int[] choices, double last)
    {
        NumPyRandom random = NumPyRandom.Create(stream, 2024);
        long[] n = [0, 10, 40, 100, 1000, 250000, 7, 60];
        double[] p = [0.3, 0.5, 0.02, 0.9, 0.4, 0.37, 1.0, 0.0];
        double[] lambda = [0.0, 0.3, 4.0, 9.99, 10.0, 250.0, 100000.0];
        double[] weights = [0.0, 0.003, 0.12, 0.001, 0.04, 0.0, 0.836];

        Assert.Multiple(() =>
        {
            Assert.That(uniforms.Select(_ => random.NextDouble()), Is.EqualTo(uniforms));
            Assert.That(n.Zip(p, random.Binomial), Is.EqualTo(binomials));
            Assert.That(lambda.Select(random.Poisson), Is.EqualTo(poissons));
            Assert.That(random.Multinomial(1000, weights), Is.EqualTo(multinomial));
            Assert.That(choices.Select(_ => random.Choice([0.1, 0.2, 0.3, 0.4])), Is.EqualTo(choices));
            Assert.That(random.NextDouble(), Is.EqualTo(last));
        });
    }

    [Test]
    public void SeedSequence_StateAndSpawning_EqualNumPy()
    {
        var parent = new NumPySeedSequence(5);
        NumPySeedSequence[] children = [.. parent.Spawn(2), .. parent.Spawn(1)];

        Assert.Multiple(() =>
        {
            Assert.That(new NumPySeedSequence(2024).GenerateState(6), Is.EqualTo(new uint[] { 3345857025, 1283921739, 4213262152, 4260695837, 2075426088, 1665085283 }));
            Assert.That(new NumPySeedSequence(2024).GenerateState64(2),
                Is.EqualTo(new ulong[] { 5514401882974304769, 18299549282331608904 }));
            Assert.That(new NumPySeedSequence(2024, 0, 3).GenerateState(3), Is.EqualTo(new uint[] { 1441523996, 3706472785, 3111436293 }));
            Assert.That(new NumPySeedSequence((BigInteger.One << 100) + 7).GenerateState(3),
                Is.EqualTo(new uint[] { 1523537530, 7724331, 1975607920 }));
            Assert.That(NumPySeedSequence.FromSequence(2024, 1).GenerateState(2),
                Is.EqualTo(new uint[] { 4013653742, 3361204709 }));
            Assert.That(children.Select(child => child.GenerateState(1)[0]),
                Is.EqualTo(new uint[] { 803261128, 3767054407, 3210010690 }));
        });
    }

    [Test]
    public void RandomStateFromSeedSequence_EqualsNumPy()
        => Assert.That(NumPyRandom.RandomState(new NumPySeedSequence(9)).NextDouble(),
            Is.EqualTo(0.4999547129495966));

    [Test]
    public void MersenneTwister_TenThousandthWordOfSeed5489_IsTheStandardCheckValue()
    {
        MersenneTwister19937 twister = MersenneTwister19937.FromSeed(5489);
        uint word = 0;
        for (int i = 0; i < 10_000; i++)
        {
            word = twister.NextUInt32();
        }

        Assert.That(word, Is.EqualTo(4123659995u));
    }

    #region Stored numbers of NumPy and R (TestData/Oncology/numpy_random_oracle.py)

    private static IEnumerable<string[]> OracleLines(string kind)
    {
        using Stream raw = typeof(NumPyRandom_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.numpy_random_oracle.txt")!;
        using var reader = new StreamReader(raw);
        return reader.ReadToEnd().Split('\n').Select(line => line.Split('\t')).Where(fields => fields[0] == kind).ToArray();
    }

    private static IEnumerable<TestCaseData> States => OracleLines("STATE").Select(
        (f, i) => new TestCaseData(f[1], f[2], f[3], f[4]).SetArgDisplayNames(f[1], $"position {f[2]}", $"line {i}"));

    // The state of a running generator: RandomState.get_state() of NumPy, .Random.seed of R. The numbers after it are the
    // 1st to 5th, 624th, 625th, 699th and 700th, so every state is regenerated once or twice in between.
    [TestCaseSource(nameof(States))]
    public void MersenneTwisterFromState_ContinuesNumPyAndR(string program, string position, string state, string next)
    {
        uint[] words = [.. state.Split(',').Select(word => uint.Parse(word, CultureInfo.InvariantCulture))];
        MersenneTwister19937 twister = MersenneTwister19937.FromState(words, int.Parse(position, CultureInfo.InvariantCulture));
        Array.Clear(words); // the generator keeps its own copy
        uint[] drawn = [.. Enumerable.Range(0, 700).Select(_ => twister.NextUInt32())];
        double unit = program == "R" ? 2.3283064365386963e-10 : 1.0; // R MT_genrand

        Assert.That(new[] { 0, 1, 2, 3, 4, 623, 624, 698, 699 }.Select(i => drawn[i] * unit), Is.EqualTo(Numbers(next)));
    }

    [Test]
    public void MersenneTwisterFromState_DefaultPosition_RegeneratesFirst()
    {
        uint[] state = [.. Enumerable.Range(1, MersenneTwister19937.StateLength).Select(i => (uint)i * 2654435761u)];

        Assert.That(MersenneTwister19937.FromState(state).NextUInt32(),
            Is.EqualTo(MersenneTwister19937.FromState(state, MersenneTwister19937.StateLength).NextUInt32()));
    }

    [Test]
    public void MersenneTwisterFromState_InvalidState_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MersenneTwister19937.FromState(new uint[623]));
            Assert.Throws<ArgumentException>(() => MersenneTwister19937.FromState(new uint[625]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MersenneTwister19937.FromState(new uint[624], -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => MersenneTwister19937.FromState(new uint[624], 625));
            Assert.DoesNotThrow(() => MersenneTwister19937.FromState(new uint[624], 0));
        });
    }

    private static IEnumerable<TestCaseData> Draws => OracleLines("DRAW").Select(
        f => new TestCaseData(
            f[1] switch
            {
                "PCG64" => RandomStream.NumPyPcg64,
                "PCG64DXSM" => RandomStream.NumPyPcg64Dxsm,
                _ => RandomStream.NumPyRandomState,
            },
            int.Parse(f[2], CultureInfo.InvariantCulture),
            f[3..]).SetArgDisplayNames(f[1], f[2]));

    // One generator: integers below 12 bounds (32 and 64 bits, masked for RandomState, multiplied for Generator), choice
    // with replacement, shuffle, random(). The last number shows that all of them took as many words as in NumPy.
    [TestCaseSource(nameof(Draws))]
    public void BoundedIntegersChoiceAndShuffle_OnOneStream_EqualNumPy(RandomStream stream, int seed, string[] expected)
    {
        NumPyRandom random = NumPyRandom.Create(stream, seed);
        long[] bounds =
        [
            1, 2, 3, 6, 96, 1000, 1L << 31, 3 * (1L << 30), uint.MaxValue, 1L << 32, (1L << 32) + 1, 3 * (1L << 61), long.MaxValue,
        ];
        long[] integers = [.. bounds.SelectMany(bound => Enumerable.Range(0, 3).Select(_ => random.NextInteger(bound)))];
        int[] choices = [.. new[] { 1, 7, 96 }.SelectMany(n => random.Choice(n, n))];
        int[] order = [.. Enumerable.Range(0, 100)];
        random.Shuffle(order);

        Assert.Multiple(() =>
        {
            Assert.That(string.Join(',', integers), Is.EqualTo(expected[0]));
            Assert.That(string.Join(',', choices), Is.EqualTo(expected[1]));
            Assert.That(string.Join(',', order), Is.EqualTo(expected[2]));
            Assert.That(random.NextDouble(), Is.EqualTo(Numbers(expected[3])[0]));
        });
    }

    private static double[] Numbers(string list)
        => [.. list.Split(',').Select(number => double.Parse(number, CultureInfo.InvariantCulture))];

    #endregion

    // Each rejected argument is one for which RandomState and Generator of NumPy 2.5.3 raise ValueError, and each accepted
    // one is accepted by both. NumPy's largest Poisson mean is np.iinfo('l').max - np.sqrt(np.iinfo('l').max) * 10.
    [Test]
    public void Distributions_ArgumentChecks_AreThoseOfNumPy()
    {
        const double largestMean = 9.223372006484771e+18;
        static double Half() => 0.5;

        Assert.Multiple(() =>
        {
            foreach (double lambda in new[] { -1.0, -1e-300, double.NaN, double.PositiveInfinity, 1e19, Math.BitIncrement(largestMean) })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => NumPyDistributions.Poisson(lambda, Half), $"mean {lambda}");
            }

            Assert.That(NumPyDistributions.Poisson(largestMean, Half), Is.GreaterThan(9_223_372_000_000_000_000L));
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyDistributions.Binomial(-1, 0.5, Half));
            foreach (double p in new[] { -0.1, 1.1, double.NaN })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => NumPyDistributions.Binomial(5, p, Half), $"probability {p}");
                Assert.Throws<ArgumentException>(() => NumPyDistributions.Multinomial(3, [p, 0.2], new long[2], Half));
                Assert.Throws<ArgumentException>(() => NumPyDistributions.Multinomial(3, [0.2, p], new long[2], Half));
            }

            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyDistributions.Multinomial(-1, [1.0], new long[1], Half));
            Assert.Throws<ArgumentException>(() => NumPyDistributions.Multinomial(3, [], [], Half));
            Assert.Throws<ArgumentException>(() => NumPyDistributions.Multinomial(3, [0.5, 0.5], new long[3], Half));
            Assert.Throws<ArgumentException>(() => NumPyDistributions.Multinomial(3, [0.5, 0.5 + 2e-12, 0.0], new long[3], Half));
            Assert.DoesNotThrow(() => NumPyDistributions.Multinomial(3, [0.5, 0.5 + 9e-13, 0.0], new long[3], Half));
            Assert.DoesNotThrow(() => NumPyDistributions.Multinomial(3, [0.5, 0.9], new long[2], Half), "the last one is not summed");
            Assert.Throws<ArgumentNullException>(() => NumPyDistributions.Poisson(1.0, null!));
            Assert.Throws<ArgumentNullException>(() => NumPyDistributions.Binomial(1, 0.5, null!));
            Assert.Throws<ArgumentNullException>(() => NumPyDistributions.Multinomial(1, [1.0], new long[1], null!));
        });
    }

    // Outcomes that need no random number: Generator.binomial takes none, RandomState.binomial does (NumPy 1.16 behaviour).
    [Test]
    public void Distributions_CertainOutcomes_ConsumeAsNumPy()
    {
        int consumed = 0;
        double Uniform()
        {
            consumed++;
            return 0.5;
        }

        int Consumed(Action draw)
        {
            consumed = 0;
            draw();
            return consumed;
        }

        Assert.Multiple(() =>
        {
            Assert.That(Consumed(() => NumPyDistributions.Poisson(0.0, Uniform)), Is.Zero);
            Assert.That(Consumed(() => NumPyDistributions.Binomial(0, 0.5, Uniform)), Is.Zero);
            Assert.That(Consumed(() => NumPyDistributions.Binomial(7, 0.0, Uniform)), Is.Zero);
            Assert.That(Consumed(() => NumPyDistributions.Binomial(0, 0.5, Uniform, legacy: true)), Is.EqualTo(1));
            Assert.That(Consumed(() => NumPyDistributions.Binomial(7, 0.0, Uniform, legacy: true)), Is.EqualTo(1));
        });
    }

    // np.random.RandomState(seed).shuffle(np.arange(n)) (NumPy 2.5.3): Fisher-Yates from the end with random_interval(i).
    [Test]
    public void Shuffle_EqualsRandomStateShuffle()
    {
        var ten = Enumerable.Range(0, 10).ToArray();
        NumPyRandom.RandomState(7u).Shuffle(ten);
        var twelve = Enumerable.Range(0, 12).ToArray();
        NumPyRandom.RandomState(0u).Shuffle(twelve);
        var seeded = Enumerable.Range(0, 10).ToArray();
        NumPyRandom.RandomState(new NumPySeedSequence(5)).Shuffle(seeded);
        var thousand = Enumerable.Range(0, 1000).ToArray();
        NumPyRandom.RandomState(123u).Shuffle(thousand);

        Assert.Multiple(() =>
        {
            Assert.That(ten, Is.EqualTo(new[] { 8, 5, 0, 2, 1, 9, 7, 3, 6, 4 }));
            Assert.That(twelve, Is.EqualTo(new[] { 6, 11, 4, 10, 2, 8, 1, 7, 9, 3, 0, 5 }));
            Assert.That(seeded, Is.EqualTo(new[] { 5, 9, 3, 0, 4, 1, 7, 2, 6, 8 }));
            Assert.That(thousand.Take(12), Is.EqualTo(new[] { 131, 203, 50, 585, 138, 632, 328, 461, 924, 479, 195, 221 }));
            Assert.That(thousand.Zip(Enumerable.Range(0, 1000), (a, b) => (long)a * b).Sum(), Is.EqualTo(247982031L));
            // Generator.shuffle (default_rng) is supported since audit R2-A3.6 (BaumWelchHmm_Tests checks its values)
            Assert.DoesNotThrow(() => NumPyRandom.Create(RandomStream.NumPyPcg64, 1).Shuffle(new[] { 1, 2 }));
            Assert.DoesNotThrow(() => NumPyRandom.RandomState(1u).Shuffle(Array.Empty<int>()));
        });
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyRandom.Create(RandomStream.NumPyPcg64, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyRandom.Create(RandomStream.DotNet, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => _ = new NumPySeedSequence(-1));
            Assert.Throws<ArgumentException>(() => NumPyRandom.RandomState(1u).Choice([0.5, 0.4]));
            Assert.Throws<ArgumentException>(() => NumPyRandom.RandomState(1u).Choice([1.5, -0.5]));
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyRandom.RandomState(1u).NextInteger(0));
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyRandom.RandomState(1u).Choice(0, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => NumPyRandom.RandomState(1u).Choice(3, -1));
            Assert.That(NumPyRandom.RandomState(1u).Choice(3, 0), Is.Empty);
        });
    }

    // 300 values: NumPy adds blocks of up to 128 with 8 accumulators and halves longer arrays, so the last bits differ
    // from a running sum (here 1061.0009999999997).
    [Test]
    public void Reductions_EqualNumPy()
    {
        double[] values = new[]
        {
            155.0, 1.56, 30.5, 11.4, 12.8, 16.2, 2.66, 15.9, 8.46, 557.0, 25.2, 14.1, 15.2, 10.3, 6.99, 13.6, 32.5, 15.8, 52.3, 16.4, 20.6, 94.2, 34.6, 12.1, 16.7, 34.5, 139.0, 15.3, 15.7, 54.7, 8.28, 15.0, 48.5, 35.9, 22.0, 39.3, 1.19, 55.8, 7.69, 3.79, 26.5, 40.5, 12.9, 6.85, 20.6, 19.1, 81.9, 42.4, 24.4, 61.0, 16.4, 7.96, 36.0, 36.0, 16.2, 9.18, 25.3, 1.66, 40.0, 32.8, 3.9, 21.4, 7.66, 42.8, 2.63, 8.05, 40.8, 63.8, 2.32, 12.2, 27.9, 10.9, 98.6, 6.1, 28.6, 7.04, 81.9, 19.7, 13.8, 3.6, 108.0, 42.6, 42.7, 62.7, 28.5, 10.6, 9.02, 9.02, 79.0, 4.66, 11.1, 14.6, 25.1, 35.7, 5.76, 3.56, 20.0, 67.6, 42.8, 24.9, 14.6, 26.9, 15.7, 45.5, 9.08, 23.0, 18.0, 34.6, 25.1, 257.0, 89.9, 89.7, 2.61, 14.3, 10.9, 34.2, 2.06, 65.0, 58.4, 5.46, 7.55, 9.01, 21.0, 38.1, 156.0, 16.5, 43.3, 23.5, 117.0, 42.2, 78.9, 6.84, 16.6, 8.9, 90.5, 38.8, 14.8, 12.8, 32.6, 9.96, 7.92, 32.5, 236.0, 15.7, 11.5, 6.23, 5.29, 34.0, 47.0, 20.3, 28.0, 22.6, 23.1, 4.37, 12.7, 22.5, 9.18, 12.5, 8.85, 14.4, 47.1, 13.4, 17.2, 45.3, 38.3, 109.0, 2.48, 47.3, 12.4, 23.0, 46.4, 59.3, 56.8, 23.5, 100.0, 15.1, 17.4, 44.7, 11.6, 174.0, 55.7, 177.0, 19.6, 13.7, 23.7, 41.9, 11.2, 29.4, 19.8, 101.0, 10.4, 57.2, 10.6, 7.69, 9.87, 6.11, 23.3, 56.3, 23.7, 37.5, 103.0, 26.3, 24.4, 15.3, 4.02, 42.9, 3.47, 38.6, 19.8, 62.0, 18.8, 8.82, 28.7, 11.5, 16.8, 20.9, 17.6, 16.6, 8.74, 16.6, 2.37, 17.2, 6.06, 61.6, 71.5, 2.85, 23.2, 17.7, 7.05, 34.2, 12.7, 3.43, 15.4, 17.3, 22.3, 5.86, 37.2, 41.9, 6.39, 10.4, 18.5, 11.4, 115.0, 24.7, 7.31, 9.13, 19.0, 199.0, 16.8, 22.8, 33.6, 19.3, 196.0, 11.8, 42.3, 23.6, 37.4, 6.19, 118.0, 17.8, 20.8, 7.89, 9.68, 35.3, 53.9, 42.7, 67.3, 41.0, 20.7, 46.4, 36.4, 18.2, 41.5, 72.7, 25.4, 14.1, 41.2, 134.0, 16.3, 18.3, 17.5, 68.2, 3.2, 29.0, 66.2, 8.91, 89.0, 34.3, 11.6, 24.6, 4.33, 11.4, 125.0, 8.22, 127.0, 18.5, 54.3, 21.0, 2.14, 11.3
        }.Select(v => v * 0.1).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(NumPyReductions.Sum(values), Is.EqualTo(1061.0010000000002));
            Assert.That(NumPyReductions.Mean(values), Is.EqualTo(3.536670000000001));
            Assert.That(NumPyReductions.StandardDeviation(values), Is.EqualTo(4.8487526912701995));
        });
    }
}
