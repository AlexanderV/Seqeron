// MRNA-CODON-STRUCT-001 - shared reader of the independent oracle corpus (original LinearDesign program built from its published
// sources + exact brute force with ViennaRNA 2.8.0, dangles = 0). Research-grade, alpha, not for clinical or diagnostic use.
// Oracle: tools/review/oracles/B32/mrna_codon_struct_oracle.py -> TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md ; TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md

using System.Text.Json;
using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaCodonStructure_OracleRows
{
    internal const string Corpus = "mrna_codon_struct_oracle.jsonl";

    /// <summary>Tolerance of the objective (the tool stores codon weights as floats; TestSpec section 4).</summary>
    internal const double ObjectiveTolerance = 1e-4;

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static IEnumerable<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind);

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    internal static double Num(JsonElement row, string name) => row.GetProperty(name).GetDouble();

    /// <summary>
    /// Builds a codon table (64 codons, stop codons under "*") from the oracle <c>table</c> row. The two tables of the corpus are the
    /// Kazusa Codon Usage Database entries species=9606 and species=4932 (the same entries <c>CodonOptimizer.Human</c> /
    /// <c>CodonOptimizer.Yeast</c> cite); the oracle runs the reference tool with them, not with the tables inside its own archive.
    /// </summary>
    internal static CodonUsageTable Table(string name)
    {
        JsonElement row = OfKind("table").Single(r => Str(r, "name") == name);
        var freq = new Dictionary<string, double>();
        var aa = new Dictionary<string, string>();
        foreach (JsonElement c in row.GetProperty("codons").EnumerateArray())
        {
            freq[Str(c, "codon")] = Num(c, "freq");
            aa[Str(c, "codon")] = Str(c, "aa");
        }
        return new CodonUsageTable(name, freq, aa);
    }

    /// <summary>The oracle's relative adaptiveness w of every codon of a table (<c>w = f / f_max</c> of the synonymous family).</summary>
    internal static IEnumerable<(string Codon, string Aa, double Freq, double W)> Codons(string name) =>
        OfKind("table").Single(r => Str(r, "name") == name).GetProperty("codons").EnumerateArray()
            .Select(c => (Str(c, "codon"), Str(c, "aa"), Num(c, "freq"), Num(c, "w")));

    internal static IEnumerable<JsonElement> Brute => OfKind("brute");

    internal static IEnumerable<JsonElement> Published => OfKind("published");

    internal static string PublishedSequence(string id) => Str(OfKind("published").Single(r => Str(r, "id") == id), "sequence");

    internal static string[] BruteArgmin(JsonElement row) =>
        row.GetProperty("bruteArgmin").EnumerateArray().Select(e => e.GetString()!).ToArray();

    /// <summary>Standard-code translation of an RNA coding sequence (stop = '*').</summary>
    internal static string Translate(string rna) => Translator.Translate(rna).Sequence;

    /// <summary>The coding that picks the most frequent codon of each residue (the max-CAI / lambda = +infinity coding), from a table's rows.</summary>
    internal static string MaxCaiCoding(string protein, string tableName)
    {
        var best = Codons(tableName).GroupBy(c => c.Aa)
            .ToDictionary(g => g.Key[0], g => g.OrderByDescending(c => c.Freq).First().Codon);
        return string.Concat(protein.Select(p => best[p]));
    }

    /// <summary>
    /// Per amino acid, every codon that attains the maximum frequency of its synonymous family (the "most frequent codon" is not always
    /// unique - in the Kazusa human table Arg has AGA and AGG both at 0.21, so the lambda = +infinity design is determined only up to
    /// that tie, and <see cref="MaxCaiCoding"/> picks the first row of the corpus among equals).
    /// </summary>
    internal static IReadOnlyDictionary<char, string[]> MaxFrequencyCodons(string tableName) =>
        Codons(tableName).GroupBy(c => c.Aa)
            .ToDictionary(g => g.Key[0], g => g.Where(c => c.Freq >= g.Max(x => x.Freq) - 1e-12).Select(c => c.Codon).ToArray());

    /// <summary>
    /// INV-3 (translates back to the protein, length 3|p|, stop iff '*') and INV-4 (balanced dot-bracket, canonical A-U / G-C / G-U pairs,
    /// hairpin loop of at least 3 unpaired nt, no pseudoknot) of a design.
    /// </summary>
    internal static void AssertValidDesign(string protein, string sequence, string structure, string context)
    {
        Assert.That(sequence.Length, Is.EqualTo(3 * protein.Length), $"{context}: INV-3 length 3|p| (Ev-Impl#1)");
        Assert.That(Translate(sequence), Is.EqualTo(protein), $"{context}: INV-3 translates to the input protein (FINAL_CHECK, Ev-Impl#1)");
        Assert.That(structure.Length, Is.EqualTo(sequence.Length), $"{context}: INV-4 structure length n");
        Assert.That(structure.All(ch => ch is '.' or '(' or ')'), Is.True, $"{context}: INV-4 only . ( ) (no pseudoknot brackets)");

        var open = new Stack<int>();
        for (int j = 0; j < structure.Length; j++)
        {
            if (structure[j] == '(') open.Push(j);
            else if (structure[j] == ')')
            {
                Assert.That(open.Count, Is.GreaterThan(0), $"{context}: INV-4 balanced at {j}");
                int i = open.Pop();
                string pair = string.Concat(sequence[i], sequence[j]);
                Assert.That(pair, Is.AnyOf("AU", "UA", "GC", "CG", "GU", "UG"), $"{context}: INV-4 canonical pair ({i},{j})");
                Assert.That(j - i - 1, Is.GreaterThanOrEqualTo(3), $"{context}: INV-4 hairpin loop >= 3 nt at ({i},{j})");
            }
        }
        Assert.That(open.Count, Is.EqualTo(0), $"{context}: INV-4 balanced (all opened pairs closed)");
    }
}
