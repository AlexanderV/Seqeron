using System.IO.Compression;
using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Helpers;

/// <summary>
/// The single loader for the embedded oracle corpora (TestData/**/*.jsonl and *.jsonl.gz). A corpus is addressed by its
/// plain file name (for example <c>bowtie2_real_oracle.jsonl</c>); the stored resource may be the raw file or its gzip
/// form (<c>*.jsonl.gz</c>, compressed losslessly by tools/review/oracles/B10/gzip_corpora.py), and the returned stream
/// always yields the decompressed bytes, so test code never depends on how a corpus is stored.
/// </summary>
internal static class OracleData
{
    private static readonly Assembly Asm = typeof(OracleData).Assembly;

    /// <summary>Opens the corpus whose resource name ends with <paramref name="name"/> (or <paramref name="name"/> + ".gz"); decompresses gzip transparently.</summary>
    internal static Stream Open(string name)
    {
        string gz = name + ".gz";
        string resource = Asm.GetManifestResourceNames()
            .Single(n => n.EndsWith(name, StringComparison.Ordinal) || n.EndsWith(gz, StringComparison.Ordinal));
        Stream raw = Asm.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        return resource.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(raw, CompressionMode.Decompress) : raw;
    }

    /// <summary>Reads the whole corpus as UTF-8 text.</summary>
    internal static string ReadAllText(string name)
    {
        using var reader = new StreamReader(Open(name));
        return reader.ReadToEnd();
    }

    /// <summary>Parses every non-empty line as a JSON document and returns its (cloned, document-independent) root element.</summary>
    internal static List<JsonElement> ReadRows(string name)
    {
        var rows = new List<JsonElement>();
        foreach (string line in ReadLines(name))
            rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    /// <summary>Streams the corpus line by line (empty lines skipped).</summary>
    internal static IEnumerable<string> ReadLines(string name)
    {
        using var reader = new StreamReader(Open(name));
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) yield return line;
    }
}
