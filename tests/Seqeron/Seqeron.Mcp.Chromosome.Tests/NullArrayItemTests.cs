using System.Reflection;
using System.Runtime.CompilerServices;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// B10 P39: a null item, or a record with a null id / sequence / name, in an array argument of a Chromosome tool is reported as
/// an <see cref="ArgumentException"/> naming the item, never as a NullReferenceException or a dictionary-key error.
/// </summary>
[TestFixture]
public class NullArrayItemTests
{
    private static Type? ItemType(Type parameter)
    {
        if (parameter == typeof(string)) return null;
        if (parameter.IsArray) return parameter.GetElementType();
        return parameter.IsGenericType && parameter.GetGenericTypeDefinition() == typeof(IReadOnlyList<>) ? parameter.GetGenericArguments()[0] : null;
    }

    private static IEnumerable<TestCaseData> ArrayParameters()
        => from method in typeof(ChromosomeTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
           let tool = method.GetCustomAttribute<McpServerToolAttribute>()
           where tool is not null
           from parameter in method.GetParameters()
           let item = ItemType(parameter.ParameterType)
           where item is not null && item != typeof(int) && item != typeof(double)
           select new TestCaseData(method, parameter.Position).SetName($"{{m}}({tool.Name}.{parameter.Name})");

    private static void AssertRejected(MethodInfo method, int position, object? item)
    {
        var parameter = method.GetParameters()[position];
        var array = Array.CreateInstance(ItemType(parameter.ParameterType)!, 1);
        array.SetValue(item, 0);
        var arguments = method.GetParameters().Select(p => p.HasDefaultValue ? p.DefaultValue : null).ToArray();
        arguments[position] = array;

        var thrown = Assert.Throws<TargetInvocationException>(() => method.Invoke(null, arguments))!.InnerException!;
        Assert.That(thrown, Is.TypeOf<ArgumentException>(), thrown.ToString());
        Assert.That(thrown.Message, Does.Contain($"{parameter.Name}[0]").And.Contain("is null"));
    }

    [TestCaseSource(nameof(ArrayParameters))]
    public void NullItemOrBlankRecord_IsRejected(MethodInfo method, int position)
    {
        var item = ItemType(method.GetParameters()[position].ParameterType)!;
        if (!item.IsValueType)
            AssertRejected(method, position, null);
        // a record whose reference-typed fields are all null (MonomerSpan and KmerHistogramBin have none)
        if (item != typeof(string) && item != typeof(MonomerSpan) && item != typeof(KmerHistogramBin))
            AssertRejected(method, position, RuntimeHelpers.GetUninitializedObject(item));
    }

    [Test]
    public void NullRecordFields_AreNamed()
    {
        var ok = new NamedSequence("a", "ACGT");
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeTools.FindGaps(new[] { ok, new NamedSequence(null!, "NNN") }),
                Throws.ArgumentException.With.Message.Contains("sequences[1].id is null"));
            Assert.That(() => ChromosomeTools.CompareAssemblies(new[] { ok }, new[] { new NamedSequence("b", null!) }),
                Throws.ArgumentException.With.Message.Contains("assembly2[0].sequence is null"));
            Assert.That(() => ChromosomeTools.EvaluateAssemblyMetaQuast(new[] { new MetaReference("g", new NamedSequence[] { null! }) }, new[] { ok }),
                Throws.ArgumentException.With.Message.Contains("references[0].sequences[0] is null"));
        });
    }
}
