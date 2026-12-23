// MRNA-IMMUNOSTIM-001 - shared reader of the independent oracle corpus (ViennaRNA 2.8.0, Python regex, NCBI OR134577.1 / NC_001604.1).
// Oracle: tools/review/oracles/B32/mrna_immunostim_oracle.py -> TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaImmunostim_OracleRows
{
    internal const string Corpus = "mrna_immunostim_oracle.jsonl";

    internal const string Rna40 = "GCCCGUCUGUUGUGUGACUC";
    internal const string Hornung = "GUCCUUCAA";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static JsonElement Row(string kind, string id) =>
        Rows.Value.Single(r => r.GetProperty("kind").GetString() == kind && r.GetProperty("id").GetString() == id);

    internal static string Rna(string id) => Row("motif", id).GetProperty("rna").GetString()!;

    internal static int Int(JsonElement row, string name) => row.GetProperty(name).GetInt32();

    /// <summary>The oracle hits of a motif row as (Start, Motif) sorted by Start ascending, then Motif length descending.</summary>
    internal static List<(int Start, string Motif)> ExpectedHits(string id)
    {
        var list = new List<(int, string)>();
        foreach (JsonProperty p in Row("motif", id).GetProperty("hits").EnumerateObject())
            foreach (JsonElement s in p.Value.EnumerateArray())
                list.Add((s.GetInt32(), p.Name));
        return list.OrderBy(h => h.Item1).ThenByDescending(h => h.Item2.Length).ToList();
    }

    internal static int Count(string id, string motif) =>
        Row("motif", id).GetProperty("hits").GetProperty(motif).GetArrayLength();

    /// <summary>Longest run of consecutive stacked pairs (i,j),(i+1,j-1),... of a dot-bracket string (definition A4 / INV-6).</summary>
    internal static int LongestStack(string db)
    {
        var partner = new int[db.Length];
        Array.Fill(partner, -1);
        var open = new Stack<int>();
        for (int i = 0; i < db.Length; i++)
        {
            if (db[i] == '(') open.Push(i);
            else if (db[i] == ')') { int j = open.Pop(); partner[i] = j; partner[j] = i; }
        }
        int best = 0;
        for (int i = 0; i < db.Length; i++)
        {
            if (partner[i] <= i) continue;
            if (i > 0 && partner[i - 1] > i - 1 && partner[i - 1] == partner[i] + 1) continue;   // not the start of a stack
            int n = 0;
            while (i + n < db.Length && partner[i + n] > i + n && partner[i + n] == partner[i] - n) n++;
            best = Math.Max(best, n);
        }
        return best;
    }

    internal static string ReverseComplementRna(string rna) =>
        new(rna.Reverse().Select(c => c switch { 'A' => 'U', 'U' => 'A', 'C' => 'G', 'G' => 'C', _ => c }).ToArray());

    /// <summary>Designed stem-n hairpin: the last n nt of the 40-nt arm of the oracle stem-40 row + GAAA + its reverse complement (D4).</summary>
    internal static string StemHairpin(int n)
    {
        string arm = Rna("hairpin-stem40-loopGAAA")[..40];
        string a = arm[^n..];
        return a + "GAAA" + ReverseComplementRna(a);
    }
}
