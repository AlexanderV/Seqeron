// B25 A12 hand-off: deterministic input cases for the original OncoKB Java, with the results of Seqeron.
// Usage: dotnet run --project tools/review/oracles/B25/a12 -- <output directory>
using System.Text;
using ActionA12Oracle;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

const string Gene = "ZZTEST1"; // no such gene in OncoKB: no curated evidence and no hotspot can interfere
const string Residues = "ACDEFGHIKLMNPQRSTVWY";
var random = new Lcg(20261223);
string directory = args.Length > 0 ? args[0] : throw new ArgumentException("Output directory expected.");
Directory.CreateDirectory(directory);

Write("names.tsv", "id\talteration\tconsequence\tref\tvar\tstart\tend\tnormalized", Names());
Write("matching.tsv", "id\toncogene\tcatalog\tquery\trelevant\tfor_therapy", Matching());
Write("levels.tsv", "id\trows\tkept", Levels());

void Write(string name, string header, IEnumerable<string> rows)
{
    var lines = rows.Select((row, i) => $"{i + 1}\t{row}").Prepend(header).ToArray();
    File.WriteAllText(Path.Combine(directory, name), string.Join('\n', lines) + "\n", new UTF8Encoding(false));
    Console.WriteLine($"{name}: {lines.Length - 1} cases");
}

char Letter() => Residues[random.Next(Residues.Length)];
string Letters(int count) => string.Concat(Enumerable.Range(0, count).Select(_ => Letter()));
T Pick<T>(params T[] items) => items[random.Next(items.Length)];

// Part N: alteration names. "600E" and "600" (no reference residue) are left out: declared deviation of Seqeron.
IEnumerable<string> Names()
{
    var fixedNames = new[]
    {
        "Amplification", "gain", "Loss", "Deletion", "Fusions", "Truncating Mutations", "truncating mutation", "vIII",
        "exon 14 skipping", "M1ext-5", "1ext", "*327Aext*?", "*757ext*36", "M1?", "M1V", "M1*", "*100*", "*100=", "K120?", "V2147483648E",
        "V600 {excluding V600E; V600K}", "BCR::ABL1 Fusion", "p.G12C", "E17[Akt]", "TERT Promoter"
    };
    var names = fixedNames.ToList();
    while (names.Count < 400)
    {
        int start = random.Next(900) + 2, end = start + random.Next(6) + 1;
        string site = $"{Letter()}{start}", range = Pick($"{Letter()}{start}_{Letter()}{end}", $"{start}_{end}");
        names.Add(random.Next(12) switch
        {
            0 => $"{site}{Letter()}",
            1 => $"{Letters(2 + random.Next(2))}{start}{Letters(1 + random.Next(4))}",
            2 => $"{site}{Pick("*", "=", "?", "")}",
            3 => $"{range}{Pick("del", "ins", "dup", "mis", "mut", "trunc", "fs")}",
            4 => $"{range}delins{Letters(1 + random.Next(7))}",
            5 => $"{range}delins{Pick("2", "9", "", "A*", "A3", "ACDEFGHI3")}",
            6 => $"{range}ins{Pick("", "2")}{Letters(random.Next(3))}",
            7 => $"{site}{Pick("", Letters(1))}fs{Pick("", "*", "*?", $"*{random.Next(40) + 1}")}",
            8 => $"{Pick("X", "")}{start}{Pick("_splice", "splice")}",
            9 => $"{range}{Pick("_splice", "splice")}",
            10 => $"{site}{Pick("del", "ins", "dup", "mut", "delins" + Letters(2))}",
            _ => $"{range}del{Letters(end - start + 1)}"
        });
    }

    foreach (string name in names.SelectMany(n => new[] { n, n.ToLowerInvariant() }).Distinct(StringComparer.Ordinal))
    {
        var a = ParseProteinAlteration(Gene, name);
        yield return string.Join('\t', name, a.Consequence, a.ReferenceResidues, a.VariantResidues, a.ProteinStart, a.ProteinEnd, a.Alteration);
    }
}

// Part M: relevant alterations on catalogues without curated effects, so only the positional and name rules decide.
// At most one deletion per catalogue: which of several is taken is a declared choice of Seqeron.
IEnumerable<string> Matching()
{
    for (int i = 0; i < 80; i++)
    {
        string protein = "M" + Letters(39);
        bool isOncogene = random.Next(3) == 0;
        var catalog = new List<string>();
        foreach (string group in new[]
        {
            "Fusions", "Fusions {excluding AAA::ZZTEST1 Fusion}", "Truncating Mutations", "Deletion", "Amplification", "Oncogenic Mutations",
            "Variants of Unknown Significance", "AAA::ZZTEST1 Fusion", "ZZTEST1::BBB Fusion"
        })
        {
            if (random.Next(2) == 0)
            {
                catalog.Add(group);
            }
        }

        if (random.Next(2) == 0)
        {
            catalog.Add(Indel(protein, "del"));
        }

        catalog.AddRange(Enumerable.Range(0, 22).Select(_ => Change(protein)));
        catalog = catalog.Distinct(StringComparer.OrdinalIgnoreCase).ToList();
        var gene = new CuratedGene(Gene, catalog.Select(n => new CuratedAlteration(ParseProteinAlteration(Gene, n))).ToArray())
        {
            IsOncogeneOnly = isOncogene
        };

        var queries = Enumerable.Range(0, 6).Select(_ => Change(protein))
            .Append(Indel(protein, "del"))
            .Append(Pick("Amplification", "Deletion", "Loss", "Fusions", "Truncating Mutations"))
            .Append(Pick("AAA::ZZTEST1 Fusion", "ZZTEST1::AAA Fusion", "ZZTEST1-CCC fusion", "BBB::ZZTEST1 Fusion"))
            .Append(catalog[random.Next(catalog.Count)]);
        foreach (string query in queries.Distinct(StringComparer.Ordinal))
        {
            var match = MatchAlteration(ParseProteinAlteration(Gene, query), gene);
            yield return string.Join(
                '\t', isOncogene ? 1 : 0, string.Join('|', catalog), query, Join(match.Relevant), Join(match.RelevantForTherapy));
        }
    }

    static string Join(IEnumerable<CuratedAlteration> entries) => string.Join('|', entries.Select(c => c.Alteration.Alteration));
}

string Site(string protein, int position) => $"{protein[position - 1]}{position}";

string Indel(string protein, string type)
{
    int start = random.Next(30) + 2, end = start + random.Next(4) + 1;
    return $"{Site(protein, start)}_{Site(protein, end)}{type}";
}

string Change(string protein)
{
    int start = random.Next(12) + 5; // few positions, so that entries meet
    int end = start + random.Next(4) + 1;
    string site = Site(protein, start);
    string both = $"{site}_{Site(protein, end)}";
    return random.Next(16) switch
    {
        0 or 1 or 2 or 3 => $"{site}{Pick('A', 'E', 'K')}",
        4 => site,
        5 => $"{site} {{excluding {site}{Pick('A', 'E', 'K')}}}",
        6 => $"{both}delins{string.Concat(Enumerable.Range(start, end - start + 1).Select(_ => Pick('A', 'E', 'K')))}",
        7 => $"{protein.Substring(start - 1, 2)}{start}{Pick('A', 'E', 'K')}{Pick('A', 'E', 'K')}",
        8 => $"{start}_{end}{Pick("mis", "mut", "trunc", "ins")}",
        9 => $"{both}delins{Letters(1)}",
        10 => $"{Site(protein, start)}_{Site(protein, start + 1)}ins{Letters(2)}",
        11 => $"{site}*",
        12 => $"{site}{Pick("", Letters(1))}fs*{Pick(4, 9)}",
        13 => $"X{start}_splice",
        14 => $"{start}_{end}splice",
        _ => $"{both}dup"
    };
}

// Part L: evidence rows of BRAF V600E for one tumour type; which level each therapy keeps.
IEnumerable<string> Levels()
{
    var levels = new[] { OncoKbLevel.Level1, OncoKbLevel.Level2, OncoKbLevel.Level3A, OncoKbLevel.Level4, OncoKbLevel.R1, OncoKbLevel.R2 };
    var cases = new List<(OncoKbLevel Level, string Drugs)[]>();
    for (int a = 0; a < levels.Length; a++)
    {
        cases.Add(new[] { (levels[a], "A") });
        for (int b = a; b < levels.Length; b++)
        {
            cases.Add(new[] { (levels[a], "A"), (levels[b], "A") });
            for (int c = b; c < levels.Length; c++)
            {
                cases.Add(new[] { (levels[a], "A"), (levels[b], "A"), (levels[c], "A") });
            }
        }
    }

    while (cases.Count < 250)
    {
        cases.Add(Enumerable.Range(0, 3 + random.Next(4)).Select(_ => (Pick(levels), Pick("A", "B", "A+B"))).ToArray());
    }

    var tree = OncoTree.Parse("""[{"code":"SKIN","name":"Skin","mainType":null,"tissue":"Skin","parent":null,"level":1},{"code":"MEL","name":"Melanoma","mainType":"Melanoma","tissue":"Skin","parent":"SKIN","level":2}]""");
    var tumor = tree.FindByName("MEL")!;
    foreach (var rows in cases)
    {
        var evidence = rows.Select(r => new CuratedTherapyEvidence(r.Level, new[] { tumor }, new CuratedTherapy(r.Drugs.Split('+')))
        {
            Alterations = new[] { "V600E" }
        });
        var kept = AssessTumorTypeActionability("BRAF", "V600E", evidence, tumor).Therapies
            .Select(t => $"{string.Join('+', t.Therapy.Drugs)}:{Code(t.Level)}").Distinct().Order(StringComparer.Ordinal);
        yield return $"{string.Join('|', rows.Select(r => $"{r.Drugs}:{Code(r.Level)}"))}\t{string.Join('|', kept)}";
    }

    static string Code(OncoKbLevel level) => level.ToString().Replace("Level", string.Empty, StringComparison.Ordinal);
}

namespace ActionA12Oracle
{
    /// <summary>Park-Miller generator: the cases do not depend on the runtime version.</summary>
    internal sealed class Lcg(long seed)
    {
        private long _state = seed;

        public int Next(int bound)
        {
            _state = _state * 48271 % 2147483647;
            return (int)(_state % bound);
        }
    }
}
