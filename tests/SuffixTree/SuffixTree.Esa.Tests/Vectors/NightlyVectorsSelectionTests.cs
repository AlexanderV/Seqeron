using System.Reflection;
using SuffixTree.Esa.Tests.Builder;

namespace SuffixTree.Esa.Tests.Vectors;

/// <summary>
/// The job <c>vectors</c> of the deep workflow runs <c>dotnet test --filter "Category=Vectors"</c> with <c>SEQERON_BENCH_DIR</c> and with nothing else. NUnit selects an <c>[Explicit]</c> test when the filter names its category,
/// so a test of the Vectors category that needs a further variable is red in that job. The gate of work package S2.15 found seven such tests: <see cref="BenchFacadeIdentityTests"/> (it needs <c>ESA_BENCH_DLL</c>, and by its own
/// rule "a missing input is a failure, never a skip"). Work package S2.12 had put the class into the category and the category was not run again until the gate (S2.12b to S2.14b: "Vectors were not run, no kernel changed").
/// The class is run by name (its own <c>Explicit</c> message and the notes of S2.12 say how); it is not in the category.
/// </summary>
[TestFixture]
public sealed class NightlyVectorsSelectionTests
{
    private const string VectorsCategory = "Vectors";

    private static IEnumerable<string> CategoriesOf(Type type)
    {
        const BindingFlags all = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly;
        foreach (CategoryAttribute a in type.GetCustomAttributes<CategoryAttribute>(inherit: true)) yield return a.Name;
        foreach (MethodInfo method in type.GetMethods(all))
        {
            foreach (CategoryAttribute a in method.GetCustomAttributes<CategoryAttribute>(inherit: true)) yield return a.Name;
        }
    }

    [Test]
    public void TheBenchIdentityTests_AreNotSelectedByTheVectorsFilterOfTheNightlyJob()
    {
        Assert.That(CategoriesOf(typeof(BenchFacadeIdentityTests)), Does.Not.Contain(VectorsCategory),
            "the nightly job selects Category=Vectors without ESA_BENCH_DLL, and an Explicit test is selected by the category that the filter names: the class is red there");
    }

    [Test]
    public void TheBenchIdentityTests_StayExplicit_SoTheDefaultRunDoesNotBuildThe100MbpContainers()
    {
        Assert.That(typeof(BenchFacadeIdentityTests).GetCustomAttributes<ExplicitAttribute>(inherit: true), Is.Not.Empty);
    }
}
