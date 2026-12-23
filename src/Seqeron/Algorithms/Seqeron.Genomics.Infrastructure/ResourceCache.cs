namespace Seqeron.Genomics.Infrastructure;

// DATA-RESOURCES-001 - the on-disk cache of fetched resources.
//
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md; TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md.
// Sources: datacache 2.0.0 bundle_store.py (Apache-2.0), https://pypi.org/project/datacache/ (Evidence S11.5):
//            the new bundle is built "in a hidden staging directory, checks it, then renames it"; "A rename happens
//            completely or not at all"; "Failed downloads ... leave any existing destination unchanged"; "A corrupt
//            cache hit raises FileValidationError; use force=True for an explicit repair".
//          MHCflurry downloads.py --already-downloaded-dir (Evidence S10.4): the manual-supply path.

/// <summary>
/// A directory cache of published resources, laid out as
/// <c>&lt;root&gt;/&lt;id&gt;/&lt;release&gt;/&lt;fileName&gt;</c> beside a resumable <c>&lt;fileName&gt;.partial</c>
/// and a <c>&lt;fileName&gt;.meta.json</c> holding the validators of the last response. The layout names are an
/// implementation choice (TestSpec A1); the guarantee is behavioural: a file only ever appears under its final name
/// once its bytes passed verification, and a failed refresh leaves an existing file byte-identical (Evidence S11.5).
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public sealed class ResourceCache
{
    internal const string PartialSuffix = ".partial";
    internal const string MetadataSuffix = ".meta.json";
    private const string IncomingSuffix = ".incoming";

    /// <summary>Creates a cache rooted at <paramref name="root"/>; the directory is created on first write.</summary>
    /// <param name="root">The cache root directory.</param>
    public ResourceCache(string root)
    {
        ArgumentException.ThrowIfNullOrEmpty(root);
        Root = System.IO.Path.GetFullPath(root);
    }

    /// <summary>The cache root directory.</summary>
    public string Root { get; }

    /// <summary>The directory that holds one descriptor's files.</summary>
    /// <param name="descriptor">The resource.</param>
    /// <returns>An absolute directory path (not created).</returns>
    public string DirectoryFor(ResourceDescriptor descriptor)
    {
        ArgumentNullException.ThrowIfNull(descriptor);
        return System.IO.Path.Combine(Root, SafeSegment(descriptor.Id), SafeSegment(descriptor.Release));
    }

    /// <summary>The path a verified copy of the resource has.</summary>
    /// <param name="descriptor">The resource.</param>
    /// <returns>An absolute file path (which may not exist).</returns>
    public string PathFor(ResourceDescriptor descriptor)
    {
        ArgumentNullException.ThrowIfNull(descriptor);
        return System.IO.Path.Combine(DirectoryFor(descriptor), SafeSegment(descriptor.FileName));
    }

    /// <summary>
    /// Returns the cached file when it exists and matches <paramref name="expected"/>. A cached file whose digest no
    /// longer matches is reported rather than silently replaced or deleted: "A corrupt cache hit raises
    /// FileValidationError; use force=True for an explicit repair" (Evidence S11.5).
    /// </summary>
    /// <param name="descriptor">The resource.</param>
    /// <param name="expected">The digest to check against, or <see langword="null"/> when none is published.</param>
    /// <returns>The cached path, or <see langword="null"/> when nothing is cached.</returns>
    /// <exception cref="ResourceIntegrityException">A file is cached but its digest does not match.</exception>
    public string? TryGetVerified(ResourceDescriptor descriptor, ChecksumPin? expected)
    {
        string path = PathFor(descriptor);
        if (!File.Exists(path)) return null;
        if (expected is null) return path;

        string actual = ChecksumVerifier.ComputeFileHex(path, expected.Algorithm);
        if (!string.Equals(actual, expected.Digest, StringComparison.OrdinalIgnoreCase))
            throw new ResourceIntegrityException(
                $"The cached file '{path}' has {expected.Algorithm} {actual}, not the expected {expected.Digest}. " +
                "Re-fetch with Force=true to repair the cache (datacache bundle_store, Evidence S11.5).");

        return path;
    }

    /// <summary>
    /// Verifies a file the caller obtained elsewhere and copies it into the cache (MHCflurry's
    /// <c>--already-downloaded-dir</c>, Evidence S10.4; the only route for COSMIC, Evidence S8.4). The caller's file is
    /// copied, not moved, and nothing is published under the final name unless the digest matches.
    /// </summary>
    /// <param name="descriptor">The resource the file belongs to.</param>
    /// <param name="localPath">The caller's file.</param>
    /// <param name="expected">The digest to check against, or <see langword="null"/> to register unverified.</param>
    /// <returns>The path of the registered copy inside the cache.</returns>
    /// <exception cref="FileNotFoundException"><paramref name="localPath"/> does not exist.</exception>
    /// <exception cref="ResourceIntegrityException">The file's digest does not match <paramref name="expected"/>.</exception>
    public string Register(ResourceDescriptor descriptor, string localPath, ChecksumPin? expected)
    {
        ArgumentException.ThrowIfNullOrEmpty(localPath);
        if (!File.Exists(localPath))
            throw new FileNotFoundException($"The supplied resource file '{localPath}' does not exist.", localPath);

        if (expected is not null)
        {
            string actual = ChecksumVerifier.ComputeFileHex(localPath, expected.Algorithm);
            if (!string.Equals(actual, expected.Digest, StringComparison.OrdinalIgnoreCase))
                throw new ResourceIntegrityException(
                    $"The supplied file '{localPath}' has {expected.Algorithm} {actual}, not the expected {expected.Digest} " +
                    $"for resource '{descriptor.Id}' (Evidence S10.4, S11.5).");

            if (expected.Size is long size && new FileInfo(localPath).Length != size)
                throw new ResourceIntegrityException(
                    $"The supplied file '{localPath}' is {new FileInfo(localPath).Length} bytes, not the pinned {size} " +
                    "(sha256 and size are pinned together, Evidence S10.3).");
        }

        string finalPath = PathFor(descriptor);
        Directory.CreateDirectory(System.IO.Path.GetDirectoryName(finalPath)!);
        string incoming = finalPath + IncomingSuffix;
        try
        {
            File.Copy(localPath, incoming, overwrite: true);
            File.Move(incoming, finalPath, overwrite: true);   // os.replace: "completely or not at all" (Evidence S11.5)
        }
        finally
        {
            if (File.Exists(incoming)) File.Delete(incoming);
        }

        return finalPath;
    }

    internal string PartialPathFor(ResourceDescriptor descriptor) => PathFor(descriptor) + PartialSuffix;

    internal string MetadataPathFor(ResourceDescriptor descriptor) => PathFor(descriptor) + MetadataSuffix;

    private static readonly char[] InvalidNameChars = System.IO.Path.GetInvalidFileNameChars();

    // Keeps a descriptor id, release or file name usable as one path segment without ever escaping the cache root.
    private static string SafeSegment(string segment)
    {
        ArgumentException.ThrowIfNullOrEmpty(segment);
        char[] cleaned = segment.ToCharArray();
        for (int i = 0; i < cleaned.Length; i++)
            if (Array.IndexOf(InvalidNameChars, cleaned[i]) >= 0) cleaned[i] = '_';

        string result = new string(cleaned).Trim();
        return result.Length == 0 || result.All(c => c == '.') ? "_" : result;
    }
}
