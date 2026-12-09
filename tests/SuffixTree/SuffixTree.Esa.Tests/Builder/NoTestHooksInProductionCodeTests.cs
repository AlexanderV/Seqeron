using System.Reflection;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// No test hook in production code (work package S2.12b, item 1; the owner: "not acceptable"). Work package S2.12 had put three into the builder: a call after every counted operation of <c>IoCounters</c> (<c>Tick</c>), two calls inside <c>SesaBuildLock</c> (<c>afterOpen</c>,
/// <c>beforeRemove</c>) and the options seam of the public builder (<c>EsaBuildSeam</c> and <c>BuildWith</c>). The rule: nothing that a test can switch on and a caller cannot. This test looks at every type of the assembly, public or not, nested or not, and at every member and
/// every parameter, for the names of the three; the grep of the sources for the same names (<c>grep -rnw</c> over <c>src/</c> and <c>apps/</c>) is the gate of the package and says the same. What stays and is not a hook: the pure internal functions that production itself calls (the
/// mapping of the options and of the result of the public builder), the constructor parameters of a class (the interval of the progress sink), and the injection points of the internal builder that earlier packages made.
/// </summary>
[TestFixture]
public sealed class NoTestHooksInProductionCodeTests
{
    private static readonly string[] s_memberNames = ["Tick", "BuildWith", "_beforeRemove", "_afterOpen", "Observe", "Experiment"];
    private static readonly string[] s_parameterNames = ["afterOpen", "beforeRemove", "seam"];
    private static readonly string[] s_typeNames = ["EsaBuildSeam"];

    private static IEnumerable<Type> AllTypes()
    {
        foreach (Type type in typeof(EsaIndexBuilder).Assembly.GetTypes())
        {
            yield return type;
        }
    }

    [Test]
    public void NoTypeOfTheAssembly_IsATestSeam()
    {
        Assert.That(AllTypes().Select(t => t.Name).Where(n => s_typeNames.Contains(n)), Is.Empty);
    }

    [Test]
    public void NoMemberOfAnyTypeOfTheAssembly_IsATestHook()
    {
        const BindingFlags all = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly;
        var found = new List<string>();
        foreach (Type type in AllTypes())
        {
            foreach (MemberInfo member in type.GetMembers(all))
            {
                if (s_memberNames.Contains(member.Name)) found.Add($"{type.FullName}.{member.Name}");
            }
        }
        Assert.That(found, Is.Empty, "a member that exists for a test and that a caller cannot use");
    }

    [Test]
    public void NoParameterOfAnyMethodOrConstructorOfTheAssembly_IsATestSeam()
    {
        const BindingFlags all = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly;
        var found = new List<string>();
        foreach (Type type in AllTypes())
        {
            foreach (MethodBase method in type.GetMethods(all).Cast<MethodBase>().Concat(type.GetConstructors(all)))
            {
                foreach (ParameterInfo parameter in method.GetParameters())
                {
                    if (parameter.Name is { } name && s_parameterNames.Contains(name)) found.Add($"{type.FullName}.{method.Name}({name})");
                }
            }
        }
        Assert.That(found, Is.Empty, "a parameter that a test passes and a caller does not");
    }
}
