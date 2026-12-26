namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Runs a function on damaged text and tells apart results, documented exceptions and everything else.</summary>
internal static class TextFuzzing
{
    /// <summary>
    /// Runs the attempts 0, 1, … with a mutator of the same seed. An attempt may end with one of the documented exceptions; every other exception fails the test with the seed.
    /// </summary>
    /// <returns>The number of attempts that gave a result, so that a test can show that not all inputs were refused.</returns>
    public static int CountAccepted(int attempts, Action<Random, TextLineMutator> attempt, params Type[] documented)
    {
        int accepted = 0;
        for (int seed = 0; seed < attempts; seed++)
        {
            var random = new Random(seed);
            try
            {
                attempt(random, new TextLineMutator(random));
                accepted++;
            }
            catch (Exception e) when (e is not (AssertionException or MultipleAssertException) && Array.Exists(documented, t => t.IsInstanceOfType(e)))
            {
                // A documented refusal.
            }
            catch (Exception e) when (e is not (AssertionException or MultipleAssertException))
            {
                Assert.Fail($"Seed {seed}: {e}");
            }
        }

        return accepted;
    }
}
