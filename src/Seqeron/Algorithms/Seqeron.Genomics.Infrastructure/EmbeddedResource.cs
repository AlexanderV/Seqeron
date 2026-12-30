using System.IO.Compression;
using System.Reflection;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Opens a resource embedded in the assembly of an anchor type. Replaces the copies of
/// <c>assembly.GetManifestResourceStream(name) ?? throw new InvalidOperationException(...)</c> (R6-A9.3).
/// </summary>
public static class EmbeddedResource
{
    /// <summary>The stream of the resource with the exact manifest name.</summary>
    /// <param name="anchor">A type of the assembly that holds the resource.</param>
    /// <param name="resourceName">The manifest resource name (the <c>LogicalName</c>, or the default namespace-and-path name).</param>
    /// <exception cref="InvalidOperationException">The assembly has no such resource.</exception>
    public static Stream Open(Type anchor, string resourceName)
    {
        ArgumentNullException.ThrowIfNull(anchor);
        ArgumentException.ThrowIfNullOrEmpty(resourceName);
        return anchor.Assembly.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Embedded resource '{resourceName}' was not found in {anchor.Assembly.GetName().Name}.");
    }

    /// <summary>The stream of the only resource whose manifest name ends with <paramref name="suffix"/> (for resources the build names after their folder).</summary>
    /// <exception cref="InvalidOperationException">No resource, or more than one, ends with the suffix.</exception>
    public static Stream OpenBySuffix(Type anchor, string suffix)
    {
        ArgumentNullException.ThrowIfNull(anchor);
        ArgumentException.ThrowIfNullOrEmpty(suffix);
        Assembly assembly = anchor.Assembly;
        string[] names = [.. assembly.GetManifestResourceNames().Where(n => n.EndsWith(suffix, StringComparison.Ordinal))];
        if (names.Length != 1)
            throw new InvalidOperationException($"{names.Length} embedded resources of {assembly.GetName().Name} end with '{suffix}'; exactly one is expected.");
        return Open(anchor, names[0]);
    }

    /// <summary>The decompressed stream of a gzip resource (the data are compiled in, so there is no truncated input to detect).</summary>
    public static Stream OpenGzip(Type anchor, string resourceName) => new GZipStream(Open(anchor, resourceName), CompressionMode.Decompress);
}
