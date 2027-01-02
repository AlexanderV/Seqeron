using System.Reflection;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10 P41: a null item (or null value of a dictionary) in an array argument of a Alignment tool is reported as an
/// <see cref="ArgumentException"/> naming the item, never as a NullReferenceException.
/// </summary>
[TestFixture]
public class NullArrayItemTests
{
    private static Type? ItemType(ParameterInfo parameter)
    {
        var type = parameter.ParameterType;
        if (type == typeof(string) || !typeof(System.Collections.IEnumerable).IsAssignableFrom(type)) return null;
        var info = new NullabilityInfoContext().Create(parameter);
        var element = info.ElementType ?? info.GenericTypeArguments.LastOrDefault();
        var item = type.IsArray ? type.GetElementType()! : type.GetGenericArguments()[^1];
        // value-type items cannot be null; items declared nullable are meant to be null
        return item.IsValueType || element?.ReadState == NullabilityState.Nullable ? null : item;
    }

    private static IEnumerable<TestCaseData> ArrayParameters()
        => from type in typeof(AlignmentTools).Assembly.GetTypes()
           from method in type.GetMethods(BindingFlags.Public | BindingFlags.Static)
           let tool = method.GetCustomAttribute<McpServerToolAttribute>()
           where tool is not null
           from parameter in method.GetParameters()
           where ItemType(parameter) is not null
           select new TestCaseData(method, parameter.Position).SetName($"{{m}}({tool.Name}.{parameter.Name})");

    [TestCaseSource(nameof(ArrayParameters))]
    public void NullItem_IsRejected(MethodInfo method, int position)
    {
        var parameter = method.GetParameters()[position];
        var item = ItemType(parameter)!;
        object argument;
        if (parameter.ParameterType.IsGenericType && parameter.ParameterType.GetGenericArguments().Length == 2)
        {
            var map = (System.Collections.IDictionary)Activator.CreateInstance(
                typeof(Dictionary<,>).MakeGenericType(parameter.ParameterType.GetGenericArguments()))!;
            map.Add("a", null);
            argument = map;
        }
        else
        {
            argument = Array.CreateInstance(item, 1);
        }

        var arguments = method.GetParameters().Select(p => p.HasDefaultValue ? p.DefaultValue : null).ToArray();
        arguments[position] = argument;

        var thrown = Assert.Throws<TargetInvocationException>(() => method.Invoke(null, arguments))!.InnerException!;
        Assert.That(thrown, Is.TypeOf<ArgumentException>(), thrown.ToString());
        Assert.That(thrown.Message, Does.Contain(parameter.Name).And.Contain("is null"));
    }
}
