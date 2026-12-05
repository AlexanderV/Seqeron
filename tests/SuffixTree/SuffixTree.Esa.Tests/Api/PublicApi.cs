using System.Globalization;
using System.Reflection;
using System.Text;

namespace SuffixTree.Esa.Tests.Api;

/// <summary>
/// The public surface of an assembly as sorted text lines (work package S2.6, the snapshot of "additive only"): one line for every public or protected type (with its kind and modifiers), for every interface and base type it declares, and
/// for every public or protected member that it declares (constructor, method, property, field with the value of a constant, event, nested type), with the types written in full, the modifiers of the parameters and the defaults of the optional ones.
/// A member that changes its signature is a line that disappears and one that appears, so "no existing signature changed" is "every line of the frozen baseline is still there"; what is new is checked against a second list, so an addition is made on purpose.
/// Written from reflection over the compiled assembly (what a caller binds against), not from the source; the order of the lines is ordinal, so the text is the same on every machine.
/// </summary>
internal static class PublicApi
{
    private const BindingFlags Declared = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly;

    /// <summary>The lines of one assembly, sorted ordinally, without duplicates.</summary>
    internal static IReadOnlyList<string> Describe(Assembly assembly)
    {
        var lines = new SortedSet<string>(StringComparer.Ordinal);
        foreach (Type type in assembly.GetTypes())
        {
            if (!IsVisible(type)) continue;
            Add(lines, type);
        }
        return [.. lines];
    }

    /// <summary>The lines of several assemblies, each prefixed with its name.</summary>
    internal static IReadOnlyList<string> Describe(IEnumerable<Assembly> assemblies)
    {
        var all = new SortedSet<string>(StringComparer.Ordinal);
        foreach (Assembly assembly in assemblies)
            foreach (string line in Describe(assembly)) all.Add($"[{assembly.GetName().Name}] {line}");
        return [.. all];
    }

    private static bool IsVisible(Type type)
    {
        for (Type? t = type; t is not null; t = t.DeclaringType)
            if (!(t.IsPublic || t.IsNestedPublic || t.IsNestedFamily || t.IsNestedFamORAssem)) return false;
        return true;
    }

    private static bool IsExposed(MethodBase m) => m.IsPublic || m.IsFamily || m.IsFamilyOrAssembly;

    private static string Name(Type t) => t.ToString().Replace('+', '.');

    private static void Add(SortedSet<string> lines, Type type)
    {
        string kind = type.IsInterface ? "interface"
            : type.IsEnum ? "enum"
            : type.IsValueType ? "struct"
            : typeof(Delegate).IsAssignableFrom(type) ? "delegate"
            : "class";
        var modifiers = new List<string>();
        if (type.IsAbstract && type.IsSealed) modifiers.Add("static");
        else
        {
            if (type.IsAbstract && !type.IsInterface) modifiers.Add("abstract");
            if (type.IsSealed && !type.IsValueType && !type.IsEnum) modifiers.Add("sealed");
        }
        if (type.IsValueType && !type.IsEnum && type.GetCustomAttributesData().Any(a => a.AttributeType.Name == "IsReadOnlyAttribute")) modifiers.Add("readonly");
        string self = Name(type);
        lines.Add($"T {self} : {kind}{(modifiers.Count > 0 ? " " + string.Join(' ', modifiers) : string.Empty)}");
        if (type.BaseType is { } baseType && baseType != typeof(object) && baseType != typeof(ValueType) && baseType != typeof(Enum)) lines.Add($"B {self} : {Name(baseType)}");
        foreach (Type i in type.GetInterfaces()) lines.Add($"I {self} : {Name(i)}");
        foreach (ConstructorInfo c in type.GetConstructors(Declared).Where(IsExposed)) lines.Add($"C {self}{Params(c.GetParameters())}{Flags(c)}");
        foreach (MethodInfo m in type.GetMethods(Declared).Where(m => IsExposed(m) && !m.IsSpecialName))
            lines.Add($"M {self}.{m.Name}{Generic(m)}{Params(m.GetParameters())} : {Name(m.ReturnType)}{Flags(m)}");
        foreach (PropertyInfo p in type.GetProperties(Declared))
        {
            MethodInfo? get = p.GetMethod, set = p.SetMethod;
            if (!(get is not null && IsExposed(get)) && !(set is not null && IsExposed(set))) continue;
            string index = p.GetIndexParameters().Length > 0 ? Params(p.GetIndexParameters()) : string.Empty;
            string accessors = (get is not null && IsExposed(get) ? " get" : string.Empty) + (set is not null && IsExposed(set) ? (set.ReturnParameter.GetRequiredCustomModifiers().Any(x => x.Name == "IsExternalInit") ? " init" : " set") : string.Empty);
            lines.Add($"P {self}.{p.Name}{index} : {Name(p.PropertyType)} {{{accessors} }}{Flags(get ?? set!)}");
        }
        foreach (FieldInfo f in type.GetFields(Declared).Where(f => f.IsPublic || f.IsFamily || f.IsFamilyOrAssembly))
        {
            string value = f.IsLiteral ? " = " + Convert.ToString(f.GetRawConstantValue(), CultureInfo.InvariantCulture) : string.Empty;
            string flags = f.IsLiteral ? " const" : (f.IsStatic ? " static" : string.Empty) + (f.IsInitOnly ? " readonly" : string.Empty);
            lines.Add($"F {self}.{f.Name} : {Name(f.FieldType)}{value}{flags}");
        }
        foreach (EventInfo e in type.GetEvents(Declared))
            if (e.AddMethod is { } add && IsExposed(add)) lines.Add($"E {self}.{e.Name} : {Name(e.EventHandlerType!)}{Flags(add)}");
        foreach (Type nested in type.GetNestedTypes(BindingFlags.Public | BindingFlags.NonPublic))
            if (IsVisible(nested)) Add(lines, nested);
    }

    private static string Generic(MethodInfo m) => m.IsGenericMethodDefinition ? "<" + string.Join(", ", m.GetGenericArguments().Select(a => a.Name)) + ">" : string.Empty;

    private static string Flags(MethodBase m)
    {
        var f = new StringBuilder();
        if (m.IsStatic) f.Append(" static");
        if (m.IsAbstract) f.Append(" abstract");
        else if (m.IsVirtual && !m.IsFinal) f.Append(" virtual");
        return f.ToString();
    }

    private static string Params(ParameterInfo[] parameters)
    {
        var s = new StringBuilder("(");
        for (int i = 0; i < parameters.Length; i++)
        {
            ParameterInfo p = parameters[i];
            if (i > 0) s.Append(", ");
            if (p.IsIn) s.Append("in ");
            else if (p.IsOut) s.Append("out ");
            else if (p.ParameterType.IsByRef) s.Append("ref ");
            if (p.GetCustomAttributesData().Any(a => a.AttributeType.Name == "ParamArrayAttribute")) s.Append("params ");
            s.Append(Name(p.ParameterType.IsByRef ? p.ParameterType.GetElementType()! : p.ParameterType)).Append(' ').Append(p.Name);
            if (p.HasDefaultValue) s.Append(" = ").Append(p.RawDefaultValue is null ? "null" : Convert.ToString(p.RawDefaultValue, CultureInfo.InvariantCulture));
        }
        return s.Append(')').ToString();
    }
}
