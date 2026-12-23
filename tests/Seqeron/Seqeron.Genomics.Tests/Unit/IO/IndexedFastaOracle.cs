// IO-FAIDX-001 — reader of the samtools faidx oracle corpus shared by the IndexedFasta_*_Tests fixtures.
// Oracle: tools/review/oracles/B27/iofaidx_oracle.py (samtools 1.19.2 / htslib 1.19, pysam 0.24.1)
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Unit.IO;

internal static partial class IndexedFastaOracle
{
    // "name" or "name:a-b" with plain digits. (Kept here: a partial [TestFixture] would be extended by the Verify.NUnit
    // source generator, whose Verifier.Throws then hides NUnit's NUnit.Framework.Throws.)
    [GeneratedRegex(@"^(?<name>[^:{}]+)(:(?<start>\d+)-(?<end>\d+))?$")]
    internal static partial Regex PlainRegion();

    internal sealed record OracleFetch(string Region, bool ReverseComplement, string Status, string Seq);

    internal sealed record OracleCase(string Id, string Kind, string Status, string Content, string Fai, IReadOnlyList<OracleFetch> Fetches);

    internal static IReadOnlyList<OracleCase> Cases() =>
        OracleData.ReadRows("samtools_faidx_oracle.jsonl")
            .Where(r => Text(r, "row") == "case")
            .Select(Parse)
            .ToList();

    internal static OracleCase Case(string id) => Cases().Single(c => c.Id == id);

    /// <summary>
    /// Name -> sequence with line breaks removed, read straight from a well-formed FASTA text (the definition used by
    /// invariants INV-1/INV-7). As samtools: empty records are absent and the first of two equal names wins.
    /// </summary>
    internal static Dictionary<string, string> Unwrap(string fasta)
    {
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (string record in fasta.Split('>', StringSplitOptions.RemoveEmptyEntries))
        {
            string[] lines = record.ReplaceLineEndings("\n").Split('\n');
            string sequence = string.Concat(lines.Skip(1));
            if (sequence.Length > 0)
            {
                int nameEnd = lines[0].IndexOfAny([' ', '\t']);
                records.TryAdd(nameEnd < 0 ? lines[0] : lines[0][..nameEnd], sequence);
            }
        }

        return records;
    }

    private static string Text(JsonElement row, string property) =>
        row.TryGetProperty(property, out var value) ? value.GetString()! : string.Empty;

    private static OracleCase Parse(JsonElement row)
    {
        var fetches = row.TryGetProperty("fetches", out var list)
            ? list.EnumerateArray()
                .Select(f => new OracleFetch(Text(f, "region"), f.GetProperty("rc").GetBoolean(), Text(f, "status"), Text(f, "seq")))
                .ToList()
            : [];
        return new OracleCase(Text(row, "id"), Text(row, "kind"), Text(row, "status"), Text(row, "content"), Text(row, "fai"), fetches);
    }
}
