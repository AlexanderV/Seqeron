using Seqeron.Genomics.Core;

namespace Seqeron.Mcp.Oncology;

/// <summary>
/// Start-up bootstrap of <see cref="LimitationPolicy"/> for the oncology MCP server.
/// <para>
/// The library default is <see cref="LimitationMode.Moderate"/>, which lets the guarded branches of
/// ONCO-MHC-001 (matrix SMM / BIMAS binding prediction) and ONCO-IMMUNE-001 (ABIS deconvolution and the
/// ESTIMATE absolute-purity transform) return a number whose caveats the model cannot see. This server
/// therefore starts in <see cref="LimitationMode.Strict"/>, so a guarded call reaches the model as the
/// structured limitation error of <see cref="ToolErrorMessages"/> instead of a bare value
/// (docs/Evidence/MCP-ONCO-001-Evidence.md, "Limitation-error contract", ASM-1).
/// </para>
/// <para>
/// A human operator - never the model (INV-9) - relaxes the policy at launch with the environment
/// variable <c>SEQERON_LIMITATION_MODE</c> = <c>strict</c> | <c>moderate</c> | <c>permissive</c>
/// (case-insensitive). An unrecognised value is rejected so that the operator cannot believe a mode is
/// in force that is not.
/// </para>
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
internal static class LimitationPolicyBootstrap
{
    /// <summary>Name of the operator-only environment variable that selects the limitation mode.</summary>
    public const string EnvironmentVariableName = "SEQERON_LIMITATION_MODE";

    /// <summary>
    /// Applies the server's limitation policy: <see cref="LimitationMode.Strict"/> unless
    /// <see cref="EnvironmentVariableName"/> names another mode.
    /// </summary>
    /// <param name="value">The raw environment-variable value (null or empty = not set).</param>
    /// <returns>The mode that is now in force.</returns>
    /// <exception cref="ArgumentException"><paramref name="value"/> is not a known mode name.</exception>
    public static LimitationMode Apply(string? value)
    {
        LimitationMode mode = Parse(value);
        LimitationPolicy.DefaultMode = mode;
        return mode;
    }

    /// <summary>Parses the operator override; an unset value selects <see cref="LimitationMode.Strict"/>.</summary>
    /// <param name="value">The raw environment-variable value.</param>
    /// <returns>The requested mode.</returns>
    /// <exception cref="ArgumentException"><paramref name="value"/> is not a known mode name.</exception>
    public static LimitationMode Parse(string? value)
    {
        if (string.IsNullOrWhiteSpace(value))
        {
            return LimitationMode.Strict;
        }

        return value.Trim().ToLowerInvariant() switch
        {
            "strict" => LimitationMode.Strict,
            "moderate" => LimitationMode.Moderate,
            "permissive" => LimitationMode.Permissive,
            _ => throw new ArgumentException(
                $"{EnvironmentVariableName}='{value}' is not a limitation mode: expected strict, moderate or permissive.",
                nameof(value)),
        };
    }
}
