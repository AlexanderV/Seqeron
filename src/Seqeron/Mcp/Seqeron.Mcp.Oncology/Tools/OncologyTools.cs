using System.Diagnostics.CodeAnalysis;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// MCP tools for cancer-genomics operations. Every tool is a thin binding over a public member of
/// <c>Seqeron.Genomics.Oncology</c> (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology</c>): it shapes the
/// arguments (string to enum, record to record, preset name to preset), validates the documented input
/// domain and delegates. No tool recomputes or re-derives anything the library already computes.
/// <para>
/// The results of this server are <b>research-grade, alpha, not for clinical or diagnostic use</b>; each
/// tool description repeats that statement, because the statement travels with the value.
/// </para>
/// </summary>
[McpServerToolType]
public partial class OncologyTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private OncologyTools() { }

    /// <summary>The research-grade sentence appended to every tool description.</summary>
    private const string ResearchGrade =
        " The result is research-grade, alpha, not for clinical or diagnostic use.";

    // JSON has no NaN / Infinity: an undefined (NaN) or overflowing statistic is returned as null (INV-7).
    private static double? NullIfNotFinite(double value) => double.IsFinite(value) ? value : null;

    // The same rule for a statistic the library already reports as absent (a null stays a JSON null).
    private static double? NullIfNotFinite(double? value) => value is { } number ? NullIfNotFinite(number) : null;

    /// <summary>
    /// Parses an enumeration name case-insensitively, as every enumeration of this server reaches the model
    /// as a string (Evidence D-3). An unknown name lists the allowed names so that the model can
    /// self-correct (MCP specification 2025-11-25: tool execution errors carry actionable feedback).
    /// </summary>
    /// <typeparam name="TEnum">The library enumeration.</typeparam>
    /// <param name="value">The name supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <returns>The parsed enumeration value.</returns>
    /// <exception cref="ArgumentException">The name is empty or not one of the enumeration's names.</exception>
    private static TEnum ParseEnum<TEnum>(string? value, string parameterName)
        where TEnum : struct, Enum
    {
        if (string.IsNullOrWhiteSpace(value))
        {
            throw new ArgumentException(
                $"A value is required; allowed names: {AllowedNames<TEnum>()}.", parameterName);
        }

        if (!Enum.TryParse(value.Trim(), ignoreCase: true, out TEnum parsed) || !Enum.IsDefined(parsed))
        {
            throw new ArgumentException(
                $"Unknown value '{value}'; allowed names: {AllowedNames<TEnum>()}.", parameterName);
        }

        return parsed;
    }

    /// <summary>Parses an optional enumeration name, falling back to the library default.</summary>
    /// <typeparam name="TEnum">The library enumeration.</typeparam>
    /// <param name="value">The name supplied by the caller, or null / empty for the default.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <param name="fallback">The library's documented default.</param>
    /// <returns>The parsed enumeration value, or <paramref name="fallback"/>.</returns>
    /// <exception cref="ArgumentException">The name is not one of the enumeration's names.</exception>
    private static TEnum ParseEnum<TEnum>(string? value, string parameterName, TEnum fallback)
        where TEnum : struct, Enum
        => string.IsNullOrWhiteSpace(value) ? fallback : ParseEnum<TEnum>(value, parameterName);

    private static string AllowedNames<TEnum>()
        where TEnum : struct, Enum
        => string.Join(", ", Enum.GetNames<TEnum>());

    /// <summary>
    /// Validates that a nucleotide argument is exactly one of the four DNA bases and returns it as a
    /// <see cref="char"/>, the form the library records use.
    /// </summary>
    /// <param name="value">The base supplied by the caller (case-insensitive).</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <returns>The upper-case base.</returns>
    /// <exception cref="ArgumentException">The value is not a single A, C, G or T.</exception>
    private static char ParseDnaBase(string? value, string parameterName)
    {
        if (value is not { Length: 1 })
        {
            throw new ArgumentException(
                $"'{value}' is not a single nucleotide; expected one of A, C, G, T.", parameterName);
        }

        char baseLetter = char.ToUpperInvariant(value[0]);
        if (baseLetter is not ('A' or 'C' or 'G' or 'T'))
        {
            throw new ArgumentException(
                $"'{value}' is not a DNA base; expected one of A, C, G, T.", parameterName);
        }

        return baseLetter;
    }

    /// <summary>Validates that a sequence argument contains only the four DNA bases.</summary>
    /// <param name="sequence">The sequence supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">The sequence carries a character other than A, C, G or T.</exception>
    private static void RequireDnaSequence(string sequence, string parameterName)
    {
        RequireNotNull(sequence, parameterName);

        foreach (char symbol in sequence)
        {
            if (char.ToUpperInvariant(symbol) is not ('A' or 'C' or 'G' or 'T'))
            {
                throw new ArgumentException(
                    $"'{sequence}' is not a DNA sequence: '{symbol}' is not one of A, C, G, T.", parameterName);
            }
        }
    }

    /// <summary>
    /// Throws <see cref="ArgumentNullException"/> for the named parameter. Used instead of
    /// <c>ArgumentNullException.ThrowIfNull(value, parameterName)</c>, whose second argument is the caller
    /// expression and must not be supplied explicitly: the name wanted here is the tool's parameter, not the
    /// local the helper happens to receive.
    /// </summary>
    /// <param name="value">The argument to check.</param>
    /// <param name="parameterName">Name of the tool parameter the value came from.</param>
    /// <exception cref="ArgumentNullException"><paramref name="value"/> is null.</exception>
    private static void RequireNotNull([NotNull] object? value, string parameterName)
    {
        if (value is null)
        {
            throw new ArgumentNullException(parameterName);
        }
    }

    /// <summary>Validates that a required gene / identifier argument carries a symbol.</summary>
    /// <param name="value">The symbol supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentException">The symbol is null, empty or whitespace.</exception>
    private static void RequireSymbol(string? value, string parameterName)
    {
        if (string.IsNullOrWhiteSpace(value))
        {
            throw new ArgumentException("A non-empty symbol is required.", parameterName);
        }
    }

    /// <summary>Validates that a count argument is not negative.</summary>
    /// <param name="value">The count supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentException">The count is negative.</exception>
    private static void RequireNonNegative(int value, string parameterName)
    {
        if (value < 0)
        {
            throw new ArgumentException($"A count cannot be negative (got {value}).", parameterName);
        }
    }

    /// <summary>Validates that a floating-point argument is finite.</summary>
    /// <param name="value">The value supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <exception cref="ArgumentException">The value is NaN or infinite.</exception>
    private static void RequireFinite(double value, string parameterName)
    {
        if (!double.IsFinite(value))
        {
            throw new ArgumentException($"A finite value is required (got {value}).", parameterName);
        }
    }

    /// <summary>Validates that every element of a vector argument is finite.</summary>
    /// <param name="values">The vector supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <returns>The same vector, so the check can wrap the argument of the delegated call.</returns>
    /// <exception cref="ArgumentNullException">The vector is null.</exception>
    /// <exception cref="ArgumentException">An element is NaN or infinite.</exception>
    private static double[] RequireFiniteValues(double[] values, string parameterName)
    {
        RequireNotNull(values, parameterName);

        foreach (double value in values)
        {
            RequireFinite(value, parameterName);
        }

        return values;
    }

    /// <summary>Validates that every element of a vector argument is finite and non-negative.</summary>
    /// <param name="values">The vector supplied by the caller.</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <returns>The same vector, so the check can wrap the argument of the delegated call.</returns>
    /// <exception cref="ArgumentNullException">The vector is null.</exception>
    /// <exception cref="ArgumentException">An element is NaN, infinite or negative.</exception>
    private static double[] RequireFiniteNonNegativeValues(double[] values, string parameterName)
    {
        RequireFiniteValues(values, parameterName);

        foreach (double value in values)
        {
            if (value < 0.0)
            {
                throw new ArgumentException(
                    $"A non-negative value is required (got {value}).", parameterName);
            }
        }

        return values;
    }
}
