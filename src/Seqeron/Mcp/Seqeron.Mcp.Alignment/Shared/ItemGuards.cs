using System.Collections;
using System.Collections.Concurrent;
using System.Diagnostics.CodeAnalysis;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Text.Json;

namespace Seqeron.Mcp.Shared;

/// <summary>
/// The one check of array arguments, shared by the Alignment, Analysis and Chromosome servers: no item and no field of an
/// item that its type declares non-nullable (nested lists included) is null. A JSON <c>null</c> would otherwise surface as a
/// <see cref="NullReferenceException"/> or a dictionary-key error deep in the library.
/// </summary>
internal static class ItemGuards
{
    private static readonly ConcurrentDictionary<Type, Field[]> FieldsByType = new();

    private sealed record Field(PropertyInfo Property, string Name, bool ItemsNullable);

    /// <summary>A null list is left to the caller (required-argument check, or an omitted optional argument).</summary>
    public static void RequireItems(IEnumerable? items, [CallerArgumentExpression(nameof(items))] string parameter = "")
        => Check(items, parameter, parameter);

    private static void Check(IEnumerable? items, string path, string parameter)
    {
        if (items is null or string) return;
        if (items is IDictionary map)
        {
            foreach (DictionaryEntry entry in map)
            {
                if (entry.Value is null)
                    throw new ArgumentException($"{path}.{entry.Key} is null.", parameter);
                if (entry.Value is IEnumerable values)
                    Check(values, $"{path}.{entry.Key}", parameter);
            }

            return;
        }

        int index = 0;
        foreach (object? item in items)
        {
            string itemPath = $"{path}[{index++}]";
            if (item is null)
                throw new ArgumentException($"{itemPath} is null: items must not be null.", parameter);
            if (item is IEnumerable nested and not string)
                Check(nested, itemPath, parameter); // an array of arrays
            else
                CheckFields(item, itemPath, parameter);
        }
    }

    private static void CheckFields(object item, string path, string parameter)
    {
        foreach (var field in FieldsByType.GetOrAdd(item.GetType(), Describe))
        {
            object? value = field.Property.GetValue(item);
            if (value is null)
                throw new ArgumentException($"{path}.{field.Name} is null.", parameter);
            if (value is string)
                continue;
            if (value is not IEnumerable nested)
                CheckFields(value, $"{path}.{field.Name}", parameter);
            else if (!field.ItemsNullable)
                Check(nested, $"{path}.{field.Name}", parameter);
        }
    }

    // The settable (constructor / init) reference properties of a Seqeron type that are declared non-nullable.
    [UnconditionalSuppressMessage("Trimming", "IL2070", Justification = "The servers are not trimmed; the types are the library records the tools take.")]
    private static Field[] Describe(Type type)
    {
        if (type.Assembly.GetName().Name?.StartsWith("Seqeron.", StringComparison.Ordinal) != true) return [];
        var context = new NullabilityInfoContext();
        var fields = new List<Field>();
        foreach (var property in type.GetProperties(BindingFlags.Public | BindingFlags.Instance))
        {
            if (property.PropertyType.IsValueType || property.SetMethod is null || property.GetIndexParameters().Length > 0)
                continue;
            var info = context.Create(property);
            if (info.ReadState != NullabilityState.NotNull)
                continue;
            var element = info.ElementType ?? (info.GenericTypeArguments.Length == 1 ? info.GenericTypeArguments[0] : null);
            bool itemsNullable = element is { Type.IsValueType: true } or { ReadState: NullabilityState.Nullable };
            fields.Add(new Field(property, JsonNamingPolicy.CamelCase.ConvertName(property.Name), itemsNullable));
        }

        return [.. fields];
    }
}
