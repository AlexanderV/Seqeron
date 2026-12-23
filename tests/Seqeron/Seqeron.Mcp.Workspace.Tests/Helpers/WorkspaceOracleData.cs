using System.IO.Compression;
using System.Reflection;
using System.Text.Json;

namespace Seqeron.Mcp.Workspace.Tests.Helpers;

/// <summary>
/// Minimal gzip/JSONL reader for the committed oracle corpora under TestData/Workspace
/// (written by tools/review/oracles/B34/workspace_oracle.py; independent of the C# code under test).
/// </summary>
internal static class WorkspaceOracleData
{
    internal const string Sha256Fixtures = "workspace_sha256_fixtures.jsonl";
    internal const string PathCases = "workspace_path_cases.jsonl";
    internal const string ProvenanceVectors = "workspace_provenance_vectors.jsonl";

    internal static List<JsonElement> ReadRows(string name)
    {
        Assembly asm = typeof(WorkspaceOracleData).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith(name + ".gz", StringComparison.Ordinal));
        using Stream raw = asm.GetManifestResourceStream(resource)!;
        using var gz = new GZipStream(raw, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    /// <summary>Rebuilds the bytes of a hash fixture from its declarative generator (nothing large is committed).</summary>
    internal static byte[] BuildBytes(JsonElement generator)
    {
        string kind = generator.GetProperty("kind").GetString()!;
        switch (kind)
        {
            case "hex": return Convert.FromHexString(generator.GetProperty("hex").GetString()!);
            case "ascii": return System.Text.Encoding.ASCII.GetBytes(generator.GetProperty("text").GetString()!);
            case "repeat":
                {
                    var b = new byte[generator.GetProperty("count").GetInt32()];
                    Array.Fill(b, (byte)generator.GetProperty("byte").GetInt32());
                    return b;
                }
            case "repeat_ramp":
                {
                    var b = new byte[generator.GetProperty("count").GetInt32()];
                    for (int i = 0; i < b.Length; i++) b[i] = (byte)(i % 256);
                    return b;
                }
            case "lcg":
                {
                    var b = new byte[generator.GetProperty("count").GetInt32()];
                    for (int i = 0; i < b.Length; i++) b[i] = (byte)((i * 31 + 7) % 256);
                    return b;
                }
            default: throw new InvalidOperationException("unknown generator kind " + kind);
        }
    }

    internal sealed record HashFixture(string Id, byte[] Bytes, long Size, string Sha256, bool Published);

    internal static List<HashFixture> HashFixtures() =>
        ReadRows(Sha256Fixtures).Select(r => new HashFixture(
            r.GetProperty("id").GetString()!,
            BuildBytes(r.GetProperty("generator")),
            r.GetProperty("size").GetInt64(),
            r.GetProperty("sha256").GetString()!,
            r.GetProperty("published").GetBoolean())).ToList();

    internal static HashFixture Fixture(string id) => HashFixtures().Single(f => f.Id == id);

    internal sealed record PathCase(string Input, string Expected, string Why);

    internal static (JsonElement Tree, List<PathCase> Cases) PathTable()
    {
        var rows = ReadRows(PathCases);
        JsonElement tree = rows[0].GetProperty("tree");
        var cases = rows.Skip(1).Select(r => new PathCase(
            r.GetProperty("input").GetString()!, r.GetProperty("expected").GetString()!, r.GetProperty("why").GetString()!)).ToList();
        return (tree, cases);
    }
}
