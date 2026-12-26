// SPDX-License-Identifier: GPL-3.0-or-later
// Test of the MCP tool surface of the ported programs (Seqeron.Mcp.* servers), GPL-3.0-or-later.
using System.Reflection;
using System.Reflection.Emit;

namespace Seqeron.Mcp.ProgramReachability.Tests;

/// <summary>
/// The static call graph of the code of the MCP servers, read from the IL of the methods (no execution): which methods of other assemblies does a method of an MCP assembly call, take as a delegate (<c>ldftn</c>) or construct.
/// The walk goes through every method of an MCP assembly that is reached (helpers, lambdas, state machines) and stops at the first method of any other assembly, which is recorded as called.
/// </summary>
internal static class IlCallGraph
{
    private static readonly Dictionary<short, OpCode> OneByte = [];
    private static readonly Dictionary<short, OpCode> TwoByte = [];

    static IlCallGraph()
    {
        foreach (var field in typeof(OpCodes).GetFields(BindingFlags.Public | BindingFlags.Static))
        {
            if (field.GetValue(null) is not OpCode code)
                continue;
            if (code.Size == 1)
                OneByte[code.Value] = code;
            else
                TwoByte[code.Value] = code;
        }
    }

    /// <summary>The methods (and constructors) that the IL body of <paramref name="method"/> names as call, callvirt, newobj, ldftn, ldvirtftn or ldtoken operand.</summary>
    internal static IEnumerable<MethodBase> Callees(MethodBase method) => Scan(method).Select(x => x.Method).OfType<MethodBase>();

    /// <summary>The string literals (<c>ldstr</c>) of the IL body of <paramref name="method"/>.</summary>
    internal static IEnumerable<string> Strings(MethodBase method) => Scan(method).Select(x => x.Text).OfType<string>();

    private static IEnumerable<(MethodBase? Method, string? Text)> Scan(MethodBase method)
    {
        byte[]? il;
        try
        {
            il = method.GetMethodBody()?.GetILAsByteArray();
        }
        catch (Exception e) when (e is InvalidOperationException or NotSupportedException)
        {
            yield break;
        }

        if (il is null)
            yield break;
        Type[]? typeArgs = method.DeclaringType is { IsGenericType: true } dt ? dt.GetGenericArguments() : null;
        Type[]? methodArgs = method.IsGenericMethod ? method.GetGenericArguments() : null;
        int i = 0;
        while (i < il.Length)
        {
            OpCode code;
            if (il[i] == 0xFE)
            {
                code = TwoByte[(short)(0xFE00 | il[i + 1])];
                i += 2;
            }
            else
            {
                code = OneByte[il[i]];
                i++;
            }

            int size = code.OperandType switch
            {
                OperandType.InlineNone => 0,
                OperandType.ShortInlineBrTarget or OperandType.ShortInlineI or OperandType.ShortInlineVar => 1,
                OperandType.InlineVar => 2,
                OperandType.InlineI8 or OperandType.InlineR => 8,
                OperandType.InlineSwitch => 4 + (4 * BitConverter.ToInt32(il, i)),
                _ => 4,
            };
            if (code.OperandType == OperandType.InlineString)
            {
                string? text = null;
                try
                {
                    text = method.Module.ResolveString(BitConverter.ToInt32(il, i));
                }
                catch (ArgumentException)
                {
                    // not a string token
                }

                if (text is not null)
                    yield return (null, text);
            }

            if (code.OperandType is OperandType.InlineMethod or OperandType.InlineTok)
            {
                MemberInfo? member = null;
                try
                {
                    member = method.Module.ResolveMember(BitConverter.ToInt32(il, i), typeArgs, methodArgs);
                }
                catch (Exception e) when (e is ArgumentException or MissingMemberException or NotSupportedException or BadImageFormatException)
                {
                    // a token that names no member (a type or a field) or a generic instantiation that cannot be resolved without its arguments
                }

                if (member is MethodBase callee)
                    yield return (callee, null);
            }

            i += size;
        }
    }

    /// <summary>Every method of another assembly that the code of <paramref name="roots"/> reaches through the methods of the assemblies for which <paramref name="isOwnCode"/> holds, and every string literal of that code.</summary>
    internal static (HashSet<MethodBase> Methods, HashSet<string> Strings) Reach(IEnumerable<MethodBase> roots, Func<Assembly, bool> isOwnCode)
    {
        var seen = new HashSet<MethodBase>();
        var external = new HashSet<MethodBase>();
        var strings = new HashSet<string>(StringComparer.Ordinal);
        var stack = new Stack<MethodBase>(roots);
        while (stack.Count > 0)
        {
            var m = stack.Pop();
            if (!seen.Add(m))
                continue;
            foreach (var text in Strings(m))
                strings.Add(text);
            foreach (var callee in Callees(m))
            {
                var c = callee.IsGenericMethod && callee is MethodInfo mi ? mi.GetGenericMethodDefinition() : callee;
                if (c.DeclaringType is null)
                    continue;
                if (isOwnCode(c.DeclaringType.Assembly))
                    stack.Push(c);
                else
                    external.Add(c);
            }

            // an async / iterator method: the body is in the MoveNext of its state machine
            var machine = m.GetCustomAttributes<System.Runtime.CompilerServices.StateMachineAttribute>().FirstOrDefault();
            if (machine?.StateMachineType.GetMethod("MoveNext", BindingFlags.Instance | BindingFlags.NonPublic | BindingFlags.Public) is { } move)
                stack.Push(move);
        }

        return (external, strings);
    }
}
