using System.Security.Cryptography;
using System.Text.Json;
using System.Xml.Linq;

namespace Seqeron.Genomics.Infrastructure;

// DATA-RESOURCES-001 - checksum manifests and digests.
//
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md; TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md.
// Sources: GNU coreutils manual, md5sum / cksum output modes (S13) -
//            https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html
//            https://www.gnu.org/software/coreutils/manual/html_node/cksum-output-modes.html
//          GENCODE release 50 MD5SUMS (S1.2); IPD-IMGT/HLA md5checksum.txt (S7.1); NCBI ClinVar .md5 (S4.2) and
//          dbSNP CHECKSUMS (S5.3); UniProt RELEASE.metalink (S3.2); COSMIC checksum JSON (S8.3);
//          gnomAD x-goog-hash (S6.3); RFC 1321 (MD5 known answers).

/// <summary>
/// Parsers for the six checksum-manifest layouts the publishers of <see cref="ResourceCatalog"/> use
/// (Evidence "Documented Corner Cases" 2). Every parser works on text alone: HTTP <c>Content-Type</c> is unreliable
/// (ClinVar serves its <c>.md5</c> as <c>application/x-gzip</c>, Evidence S4.2) and must never select a decoder.
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public static class ChecksumManifest
{
    /// <summary>Parses a manifest in the given layout.</summary>
    /// <param name="format">The publisher's layout.</param>
    /// <param name="text">The manifest text exactly as served.</param>
    /// <param name="manifestName">
    /// The manifest's own file name, when known. An entry with that name is flagged
    /// <see cref="ChecksumEntry.IsSelf"/>: IPD-IMGT/HLA lists <c>md5checksum.txt</c> with the empty-input MD5, a line
    /// that can never verify (Evidence S7.1).
    /// </param>
    /// <returns>One entry per listed file, in the order of the manifest.</returns>
    /// <exception cref="FormatException">A line does not follow the layout.</exception>
    public static IReadOnlyList<ChecksumEntry> Parse(ChecksumFormat format, string text, string? manifestName = null) => format switch
    {
        ChecksumFormat.Untagged => ParseUntagged(text, manifestName),
        ChecksumFormat.Tagged => ParseTagged(text, manifestName),
        ChecksumFormat.Metalink => ParseMetalink(text),
        ChecksumFormat.CosmicJson => [ParseCosmicJson(text)],
        _ => throw new ArgumentOutOfRangeException(nameof(format), format, "Unknown checksum manifest layout."),
    };

    /// <summary>
    /// Parses the GNU <c>md5sum</c>/<c>sha256sum</c> default output: "the checksum, a space, a flag indicating binary
    /// or text input mode, and the file name. Binary mode is indicated with '*', text mode with ' '" (Evidence S13.1).
    /// A name containing a backslash, newline or carriage return makes <c>md5sum</c> start the line with a backslash
    /// and escape those characters (Evidence S13.3); such names are decoded back.
    /// </summary>
    /// <param name="text">The manifest text (GENCODE <c>MD5SUMS</c>, ClinVar <c>.md5</c>, dbSNP <c>CHECKSUMS</c>).</param>
    /// <param name="manifestName">The manifest's own name, for the self-entry flag.</param>
    /// <returns>One entry per line.</returns>
    /// <exception cref="FormatException">A line's digest is not hex of a known width, or its name is empty or badly escaped.</exception>
    public static IReadOnlyList<ChecksumEntry> ParseUntagged(string text, string? manifestName = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        var entries = new List<ChecksumEntry>();
        int lineNumber = 0;
        foreach (string raw in SplitLines(text))
        {
            lineNumber++;
            if (raw.Length == 0) continue;

            string line = raw;
            bool escaped = line[0] == '\\';
            if (escaped) line = line[1..];

            int space = line.IndexOf(' ', StringComparison.Ordinal);
            if (space < 0)
                throw Malformed(lineNumber, "expected '<digest><space><mode flag><name>' (GNU coreutils, Evidence S13.1)");

            string digest = line[..space];
            var algorithm = AlgorithmOfWidth(digest, lineNumber);

            // The flag directly after the single separating space: ' ' (text) or '*' (binary) - Evidence S13.1.
            if (space + 1 >= line.Length)
                throw Malformed(lineNumber, "no mode flag and no file name after the digest (Evidence S13.1)");
            char flag = line[space + 1];
            if (flag is not (' ' or '*'))
                throw Malformed(lineNumber, $"mode flag '{flag}' is neither ' ' (text) nor '*' (binary) (Evidence S13.1)");

            string name = line[(space + 2)..];
            if (name.Length == 0)
                throw Malformed(lineNumber, "the file name column is empty");
            if (escaped) name = Unescape(name, lineNumber);

            entries.Add(new ChecksumEntry(name, algorithm, digest.ToLowerInvariant(), flag == '*',
                IsSelfEntry(name, manifestName)));
        }

        return entries;
    }

    /// <summary>
    /// Parses the BSD / <c>md5sum --tag</c> layout <c>digest_name (file name) = digest</c> (Evidence S13.2), which is
    /// what IPD-IMGT/HLA publishes in <c>md5checksum.txt</c> (Evidence S7.1).
    /// </summary>
    /// <param name="text">The manifest text.</param>
    /// <param name="manifestName">The manifest's own name, for the self-entry flag (Evidence S7.1).</param>
    /// <returns>One entry per line.</returns>
    /// <exception cref="FormatException">A line does not match the tagged layout.</exception>
    public static IReadOnlyList<ChecksumEntry> ParseTagged(string text, string? manifestName = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        var entries = new List<ChecksumEntry>();
        int lineNumber = 0;
        foreach (string raw in SplitLines(text))
        {
            lineNumber++;
            if (raw.Length == 0) continue;

            int open = raw.IndexOf('(', StringComparison.Ordinal);
            int close = raw.LastIndexOf(')');
            int equals = close < 0 ? -1 : raw.IndexOf('=', close);
            if (open <= 0 || close < open || equals < 0)
                throw Malformed(lineNumber, "expected 'ALGORITHM (name) = digest' (Evidence S13.2)");

            string tag = raw[..open].Trim();
            string name = raw[(open + 1)..close];
            string digest = raw[(equals + 1)..].Trim();
            if (name.Length == 0)
                throw Malformed(lineNumber, "the file name between the parentheses is empty");

            var algorithm = AlgorithmOfTag(tag, lineNumber);
            if (!ChecksumVerifier.IsHexOfWidth(digest, ChecksumVerifier.HexWidth(algorithm)))
                throw Malformed(lineNumber, $"'{digest}' is not {ChecksumVerifier.HexWidth(algorithm)} hex digits as {tag} requires");

            entries.Add(new ChecksumEntry(name, algorithm, digest.ToLowerInvariant(), Binary: false,
                IsSelfEntry(name, manifestName)));
        }

        return entries;
    }

    /// <summary>
    /// Parses a Metalink 3.0 document: every <c>&lt;file name="..."&gt;</c> carries a <c>&lt;size&gt;</c> and a
    /// <c>&lt;verification&gt;&lt;hash type="md5"&gt;</c> (UniProt <c>RELEASE.metalink</c>, Evidence S3.2). Element
    /// names are matched without their namespace, because the UniProt document puts everything in the default
    /// Metalink namespace.
    /// </summary>
    /// <param name="xml">The metalink document.</param>
    /// <returns>One entry per <c>file</c> element that carries a hash.</returns>
    /// <exception cref="FormatException">The document is not well-formed XML or a hash is not valid hex.</exception>
    public static IReadOnlyList<ChecksumEntry> ParseMetalink(string xml)
    {
        ArgumentNullException.ThrowIfNull(xml);
        XDocument document;
        try
        {
            document = XDocument.Parse(xml);
        }
        catch (System.Xml.XmlException ex)
        {
            throw new FormatException("The metalink document is not well-formed XML (Evidence S3.2).", ex);
        }

        var entries = new List<ChecksumEntry>();
        foreach (var file in document.Descendants().Where(e => e.Name.LocalName == "file"))
        {
            string? name = file.Attribute("name")?.Value;
            var hash = file.Descendants().FirstOrDefault(e => e.Name.LocalName == "hash");
            if (name is null || hash is null) continue;

            var algorithm = AlgorithmOfTag(hash.Attribute("type")?.Value ?? "md5", entries.Count + 1);
            string digest = hash.Value.Trim();
            if (!ChecksumVerifier.IsHexOfWidth(digest, ChecksumVerifier.HexWidth(algorithm)))
                throw new FormatException($"Metalink entry '{name}' has the non-hex {algorithm} digest '{digest}' (Evidence S3.2).");

            long? size = null;
            var sizeElement = file.Descendants().FirstOrDefault(e => e.Name.LocalName == "size");
            if (sizeElement is not null && long.TryParse(sizeElement.Value.Trim(), out long parsed)) size = parsed;

            entries.Add(new ChecksumEntry(name, algorithm, digest.ToLowerInvariant(), Binary: false, IsSelf: false, size));
        }

        return entries;
    }

    /// <summary>
    /// Reads the COSMIC download page's checksum JSON, <c>{"checksums": [{"algorithm": ..., "hash": ...}]}</c>
    /// (Evidence S8.3). SHA-256 is preferred over SHA-1 and MD5, because MD5 "should not be considered secure against
    /// malicious tampering" (Evidence S13.4).
    /// </summary>
    /// <param name="json">The JSON object carrying the <c>checksums</c> array.</param>
    /// <returns>The strongest published digest.</returns>
    /// <exception cref="FormatException">The JSON holds no usable checksum.</exception>
    public static ChecksumEntry ParseCosmicJson(string json)
    {
        ArgumentNullException.ThrowIfNull(json);
        using var document = ParseJson(json);
        if (!document.RootElement.TryGetProperty("checksums", out var checksums) || checksums.ValueKind != JsonValueKind.Array)
            throw new FormatException("The COSMIC checksum JSON has no 'checksums' array (Evidence S8.3).");

        string? name = document.RootElement.TryGetProperty("file_name", out var fileName) && fileName.ValueKind == JsonValueKind.String
            ? fileName.GetString()
            : null;

        ChecksumEntry? best = null;
        foreach (var checksum in checksums.EnumerateArray())
        {
            string? tag = checksum.TryGetProperty("algorithm", out var a) ? a.GetString() : null;
            string? digest = checksum.TryGetProperty("hash", out var h) ? h.GetString() : null;
            if (tag is null || digest is null) continue;
            if (!TryAlgorithmOfTag(tag, out var algorithm)) continue;
            if (!ChecksumVerifier.IsHexOfWidth(digest, ChecksumVerifier.HexWidth(algorithm))) continue;

            var candidate = new ChecksumEntry(name ?? string.Empty, algorithm, digest.ToLowerInvariant());
            if (best is null || Strength(algorithm) > Strength(best.Algorithm)) best = candidate;
        }

        return best ?? throw new FormatException("The COSMIC checksum JSON holds no usable digest (Evidence S8.3).");
    }

    /// <summary>
    /// Decodes the MD5 member of a Google Cloud Storage <c>x-goog-hash</c> header, which carries the digest
    /// base64-encoded and may list <c>crc32c</c> as well: <c>crc32c=ImkCQA==,md5=hIvk2FyVO8c6jk8MlwJqcg==</c>
    /// decodes to <c>848be4d85c953bc73a8e4f0c97026a72</c>, the value gnomAD also reports as the object's ETag
    /// (Evidence S6.3).
    /// </summary>
    /// <param name="xGoogHashHeader">The header value, possibly several comma-separated members.</param>
    /// <returns>The MD5 as lower-case hex.</returns>
    /// <exception cref="FormatException">The header carries no decodable <c>md5</c> member.</exception>
    public static string ParseGoogHashMd5Hex(string xGoogHashHeader)
    {
        ArgumentNullException.ThrowIfNull(xGoogHashHeader);
        foreach (string member in xGoogHashHeader.Split(','))
        {
            string trimmed = member.Trim();
            if (!trimmed.StartsWith("md5=", StringComparison.OrdinalIgnoreCase)) continue;

            string base64 = trimmed[4..].Trim();
            byte[] digest;
            try
            {
                digest = Convert.FromBase64String(base64);
            }
            catch (FormatException ex)
            {
                throw new FormatException($"The x-goog-hash md5 member '{base64}' is not base64 (Evidence S6.3).", ex);
            }

            if (digest.Length != MD5.HashSizeInBytes)
                throw new FormatException($"The x-goog-hash md5 member decodes to {digest.Length} bytes, not {MD5.HashSizeInBytes} (Evidence S6.3).");

            return Convert.ToHexStringLower(digest);
        }

        throw new FormatException($"No md5 member in the x-goog-hash header '{xGoogHashHeader}' (Evidence S6.3).");
    }

    /// <summary>
    /// Picks the entry that covers <paramref name="fileName"/>. The name column cannot be trusted to be a local name:
    /// ClinVar writes the server-side absolute path there (Evidence S4.2), so the lookup tries the full name, then the
    /// name's last path segment, and finally falls back to the only non-self entry of a single-file manifest.
    /// Self-entries are never usable (Evidence S7.1).
    /// </summary>
    /// <param name="entries">The parsed manifest.</param>
    /// <param name="fileName">The local file name of the resource.</param>
    /// <returns>The matching entry, or <see langword="null"/> when the manifest does not cover the file.</returns>
    public static ChecksumEntry? FindEntry(IReadOnlyList<ChecksumEntry> entries, string fileName)
    {
        ArgumentNullException.ThrowIfNull(entries);
        var usable = entries.Where(e => !e.IsSelf).ToList();
        return usable.FirstOrDefault(e => string.Equals(e.Name, fileName, StringComparison.Ordinal))
            ?? usable.FirstOrDefault(e => string.Equals(LastSegment(e.Name), fileName, StringComparison.Ordinal))
            ?? (usable.Count == 1 ? usable[0] : null);
    }

    /// <summary>The last path segment of a manifest name column (ClinVar's is a server path, Evidence S4.2).</summary>
    internal static string LastSegment(string name)
    {
        int slash = name.LastIndexOfAny(['/', '\\']);
        return slash < 0 ? name : name[(slash + 1)..];
    }

    private static JsonDocument ParseJson(string json)
    {
        try
        {
            return JsonDocument.Parse(json);
        }
        catch (JsonException ex)
        {
            throw new FormatException("The COSMIC checksum JSON is not valid JSON (Evidence S8.3).", ex);
        }
    }

    private static bool IsSelfEntry(string name, string? manifestName) =>
        manifestName is not null && (string.Equals(name, manifestName, StringComparison.Ordinal)
            || string.Equals(LastSegment(name), manifestName, StringComparison.Ordinal));

    private static int Strength(ChecksumAlgorithm algorithm) => algorithm switch
    {
        ChecksumAlgorithm.Sha256 => 3,
        ChecksumAlgorithm.Sha1 => 2,
        _ => 1,
    };

    private static IEnumerable<string> SplitLines(string text)
    {
        foreach (string line in text.Split('\n'))
            yield return line.EndsWith('\r') ? line[..^1] : line;
    }

    private static ChecksumAlgorithm AlgorithmOfWidth(string digest, int lineNumber)
    {
        ChecksumAlgorithm? algorithm = digest.Length switch
        {
            32 => ChecksumAlgorithm.Md5,
            40 => ChecksumAlgorithm.Sha1,
            64 => ChecksumAlgorithm.Sha256,
            _ => null,
        };
        if (algorithm is not ChecksumAlgorithm known)
            throw Malformed(lineNumber, $"a digest of {digest.Length} hex digits belongs to no known algorithm (md5 32, sha1 40, sha256 64)");
        if (!ChecksumVerifier.IsHexOfWidth(digest, digest.Length))
            throw Malformed(lineNumber, $"'{digest}' is not hexadecimal");
        return known;
    }

    private static ChecksumAlgorithm AlgorithmOfTag(string tag, int lineNumber) =>
        TryAlgorithmOfTag(tag, out var algorithm)
            ? algorithm
            : throw Malformed(lineNumber, $"unknown digest name '{tag}' (expected MD5, SHA1 or SHA256)");

    private static bool TryAlgorithmOfTag(string tag, out ChecksumAlgorithm algorithm)
    {
        switch (tag.Trim().Replace("-", string.Empty, StringComparison.Ordinal).ToLowerInvariant())
        {
            case "md5": algorithm = ChecksumAlgorithm.Md5; return true;
            case "sha1": algorithm = ChecksumAlgorithm.Sha1; return true;
            case "sha256": algorithm = ChecksumAlgorithm.Sha256; return true;
            default: algorithm = ChecksumAlgorithm.Md5; return false;
        }
    }

    // GNU coreutils: "each problematic character in the file name is escaped with a backslash" (Evidence S13.3).
    private static string Unescape(string name, int lineNumber)
    {
        var decoded = new System.Text.StringBuilder(name.Length);
        int i = 0;
        while (i < name.Length)
        {
            char current = name[i++];
            if (current != '\\')
            {
                decoded.Append(current);
                continue;
            }

            if (i >= name.Length)
                throw Malformed(lineNumber, "the escaped file name ends with a lone backslash (Evidence S13.3)");

            char next = name[i++];
            decoded.Append(next switch
            {
                '\\' => '\\',
                'n' => '\n',
                'r' => '\r',
                _ => throw Malformed(lineNumber, $"unknown escape '\\{next}' in the file name (Evidence S13.3)"),
            });
        }

        return decoded.ToString();
    }

    private static FormatException Malformed(int lineNumber, string why) =>
        new($"Malformed checksum manifest line {lineNumber}: {why}.");
}

/// <summary>
/// Digest computation and file verification. The streaming overload never holds a whole file in memory, which the
/// multi-gigabyte resources of the catalogue require (gnomAD exome chr1 is 18.8 GB, dbSNP 29.5 GB; Evidence corner
/// case 10).
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
// S4790 (use a stronger hashing algorithm): MD5 and SHA-1 are not a security choice here, they are the digests the
// publishers sign their files with - GENCODE MD5SUMS, NCBI .md5, IPD-IMGT/HLA md5checksum.txt, the UniProt metalink and
// the gnomAD x-goog-hash header publish MD5 only (Evidence S1.2, S4.2, S5.3, S7.1, S3.2, S6.3), and COSMIC lists SHA-1
// beside SHA-256 (Evidence S8.3). Checking a download against a published digest requires that publisher's algorithm;
// SHA-256 is preferred wherever a publisher offers it (ParseCosmicJson; coreutils' own warning, Evidence S13.4).
#pragma warning disable S4790
public static class ChecksumVerifier
{
    private const int BufferSize = 81920;

    /// <summary>Computes the digest of <paramref name="data"/> as lower-case hex.</summary>
    /// <param name="data">The bytes to hash.</param>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <returns>The digest as lower-case hex, as <c>md5sum</c> / <c>sha256sum</c> print it (Evidence S13).</returns>
    public static string ComputeHex(ReadOnlySpan<byte> data, ChecksumAlgorithm algorithm)
    {
        Span<byte> digest = stackalloc byte[SHA256.HashSizeInBytes];
        int written = algorithm switch
        {
            ChecksumAlgorithm.Md5 => MD5.HashData(data, digest),
            ChecksumAlgorithm.Sha1 => SHA1.HashData(data, digest),
            ChecksumAlgorithm.Sha256 => SHA256.HashData(data, digest),
            _ => throw new ArgumentOutOfRangeException(nameof(algorithm), algorithm, "Unknown digest algorithm."),
        };
        return Convert.ToHexStringLower(digest[..written]);
    }

    /// <summary>Computes the digest of a stream, reading it in chunks (never buffering the whole content).</summary>
    /// <param name="stream">The stream, read from its current position to its end.</param>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <param name="ct">Cancellation token.</param>
    /// <returns>The digest as lower-case hex; identical to <see cref="ComputeHex"/> over the same bytes (INV-1).</returns>
    public static async Task<string> ComputeHexAsync(Stream stream, ChecksumAlgorithm algorithm, CancellationToken ct = default)
    {
        ArgumentNullException.ThrowIfNull(stream);
        using var incremental = IncrementalHash.CreateHash(HashName(algorithm));
        byte[] buffer = new byte[BufferSize];
        int read;
        while ((read = await stream.ReadAsync(buffer.AsMemory(0, BufferSize), ct)) > 0)
            incremental.AppendData(buffer, 0, read);

        return Convert.ToHexStringLower(incremental.GetCurrentHash());
    }

    /// <summary>Computes the digest of a file on disk, streaming it.</summary>
    /// <param name="path">The file.</param>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <param name="ct">Cancellation token.</param>
    /// <returns>The digest as lower-case hex.</returns>
    public static async Task<string> ComputeFileHexAsync(string path, ChecksumAlgorithm algorithm, CancellationToken ct = default)
    {
        await using var stream = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, BufferSize, useAsync: true);
        return await ComputeHexAsync(stream, algorithm, ct);
    }

    /// <summary>Computes the digest of a file on disk synchronously, streaming it.</summary>
    /// <param name="path">The file.</param>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <returns>The digest as lower-case hex.</returns>
    public static string ComputeFileHex(string path, ChecksumAlgorithm algorithm)
    {
        using var stream = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, BufferSize);
        using var incremental = IncrementalHash.CreateHash(HashName(algorithm));
        byte[] buffer = new byte[BufferSize];
        int read;
        while ((read = stream.Read(buffer, 0, BufferSize)) > 0)
            incremental.AppendData(buffer, 0, read);

        return Convert.ToHexStringLower(incremental.GetCurrentHash());
    }

    /// <summary>
    /// Checks a file against a published digest. NCBI's own instruction is exactly this: "When you download the file
    /// generate an md5 hash and compare to the value in our md5 checksum file" (Evidence S4.3).
    /// </summary>
    /// <param name="path">The file to check.</param>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <param name="expectedHex">The expected digest as hex (case-insensitive).</param>
    /// <param name="ct">Cancellation token.</param>
    /// <returns><see langword="true"/> when the digests are equal.</returns>
    public static async Task<bool> VerifyFileAsync(string path, ChecksumAlgorithm algorithm, string expectedHex,
        CancellationToken ct = default)
    {
        ArgumentException.ThrowIfNullOrEmpty(expectedHex);
        string actual = await ComputeFileHexAsync(path, algorithm, ct);
        return string.Equals(actual, expectedHex.Trim(), StringComparison.OrdinalIgnoreCase);
    }

    /// <summary>The number of hex digits a digest of <paramref name="algorithm"/> has (md5 32, sha1 40, sha256 64).</summary>
    /// <param name="algorithm">The digest algorithm.</param>
    /// <returns>The width in hex digits.</returns>
    public static int HexWidth(ChecksumAlgorithm algorithm) => algorithm switch
    {
        ChecksumAlgorithm.Md5 => MD5.HashSizeInBytes * 2,
        ChecksumAlgorithm.Sha1 => SHA1.HashSizeInBytes * 2,
        ChecksumAlgorithm.Sha256 => SHA256.HashSizeInBytes * 2,
        _ => throw new ArgumentOutOfRangeException(nameof(algorithm), algorithm, "Unknown digest algorithm."),
    };

    /// <summary>Whether <paramref name="text"/> is exactly <paramref name="width"/> hexadecimal digits.</summary>
    /// <param name="text">The candidate digest.</param>
    /// <param name="width">The required number of hex digits.</param>
    /// <returns><see langword="true"/> when the text is a hex digest of that width.</returns>
    public static bool IsHexOfWidth(string? text, int width)
    {
        if (text is null || text.Length != width) return false;
        foreach (char c in text)
            if (!char.IsAsciiHexDigit(c)) return false;
        return true;
    }

    private static HashAlgorithmName HashName(ChecksumAlgorithm algorithm) => algorithm switch
    {
        ChecksumAlgorithm.Md5 => HashAlgorithmName.MD5,
        ChecksumAlgorithm.Sha1 => HashAlgorithmName.SHA1,
        ChecksumAlgorithm.Sha256 => HashAlgorithmName.SHA256,
        _ => throw new ArgumentOutOfRangeException(nameof(algorithm), algorithm, "Unknown digest algorithm."),
    };
}
#pragma warning restore S4790
