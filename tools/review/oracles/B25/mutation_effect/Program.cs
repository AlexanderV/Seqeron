// B25 R2-B1: effect on the protein function of BRAF V600E and V600 for all combinations of effects of five curated entries.
// Usage: dotnet run -c Release --project tools/review/oracles/B25/mutation_effect -- <output.tsv>
// Columns: query, states of the entries (- absent, 0 not curated, V unknown significance, else the effect), result.
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

var effects = Enum.GetNames<ProteinFunctionEffect>();
string[] states = ["-", "0", "V", .. effects];
using var output = new StreamWriter(args[0]);
Write("V600E", "V600G", "V600K", "598_602mis", "590_610mis");
Write("V600", "V600G", "V600K", "598_602mut", "590_610mut"); // of the ranges, a residue takes only those of any variant

// The first entry is also the query.
void Write(params string[] names)
{
    var query = ParseProteinAlteration("BRAF", names[0]);
    var entries = names.Select(name => states.Select(state => Entry(ParseProteinAlteration("BRAF", name), state)).ToArray()).ToArray();
    var index = new int[names.Length];
    int total = (int)Math.Pow(states.Length, names.Length);
    for (int i = 0; i < total; i++)
    {
        for (int k = names.Length - 1, rest = i; k >= 0; k--, rest /= states.Length)
        {
            index[k] = rest % states.Length;
        }

        var gene = new CuratedGene("BRAF", index.Select((s, k) => entries[k][s]).OfType<CuratedAlteration>().ToArray());
        output.WriteLine($"{names[0]}\t{string.Join('\t', index.Select(s => states[s]))}\t{MatchAlteration(query, gene).FunctionEffect}");
    }
}

CuratedAlteration? Entry(ProteinAlteration alteration, string state) => state == "-" ? null : new CuratedAlteration(alteration)
{
    IsUnknownSignificance = state == "V",
    FunctionEffect = effects.Contains(state) ? Enum.Parse<ProteinFunctionEffect>(state) : null
};
