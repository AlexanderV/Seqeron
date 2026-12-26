using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests of the readers and search entry points added in the B17 review (F47, F60-F98). Contract: damaged input
/// either gives a result or raises the documented exception (<see cref="ArgumentException"/> family or
/// <see cref="FormatException"/>), never an index, null-reference, key or overflow failure. Seeds are fixed.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class MetagenomicsB17NewPathsFuzzTests
{
    private const string Junk = "\t\t\n |;:,=#>*-+.0123456789eEACGTNXacgtnZ%\"'[]{}()_/\\\u017F";

    // Deletes, inserts, replaces and duplicates characters, fields and lines of a valid input.
    private static string Damage(Random random, string text)
    {
        var lines = text.Split('\n').ToList();
        for (int edit = 1 + random.Next(4); edit > 0; edit--)
        {
            int i = random.Next(lines.Count);
            string line = lines[i];
            switch (random.Next(7))
            {
                case 0: lines.RemoveAt(i); break;
                case 1: lines.Insert(i, line); break;
                case 2: lines[i] = line[..random.Next(line.Length + 1)]; break;
                case 3:
                    var fields = line.Split('\t').ToList();
                    fields.RemoveAt(random.Next(fields.Count));
                    lines[i] = string.Join('\t', fields);
                    break;
                case 4:
                    var values = line.Split('\t');
                    values[random.Next(values.Length)] = new[] { "", "-1", "0", "99999999999999999999", "NaN", "x" }[random.Next(6)];
                    lines[i] = string.Join('\t', values);
                    break;
                default:
                    lines[i] = line.Insert(random.Next(line.Length + 1), Junk[random.Next(Junk.Length)].ToString());
                    break;
            }

            if (lines.Count == 0)
                lines.Add(string.Empty);
        }

        return string.Join('\n', lines);
    }

    private static void Fuzz(int seed, int trials, string valid, Action<string> read)
    {
        var random = new Random(seed);
        read(valid);
        for (int trial = 0; trial < trials; trial++)
        {
            string input = Damage(random, valid);
            try
            {
                read(input);
            }
            catch (Exception e) when (e is ArgumentException or FormatException)
            {
            }
            catch (Exception e)
            {
                Assert.Fail($"trial {trial}: {e.GetType().Name}: {e.Message}\n{input}\n{e.StackTrace}");
            }
        }
    }

    // ---- table readers ----

    [Test]
    public void BrackenKmerDistribution_Damaged_NeverCrashes()
        => Fuzz(1, 3000, "mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers\n10\t100:20:100 101:40:100 \n0\t100:3:100\n",
            text => ParseBrackenKmerDistribution(new StringReader(text)));

    [Test]
    public void MetaBatDepthTable_Damaged_NeverCrashes()
        => Fuzz(2, 3000, "contigName\tcontigLen\ttotalAvgDepth\ta.bam\ta.bam-var\nc1\t5000\t3.5\t3.5\t1.2\nc2\t3000\t1\t1\t0\n",
            text => ParseMetaBatDepthTable(new StringReader(text)));

    [Test]
    public void HmmsearchDomtblout_Damaged_NeverCrashes()
        => Fuzz(3, 3000,
            "# comment\ng_1_300_+ - 100 PGK PF00162.1 101 1e-30 100.0 0.1 1 1 1e-30 1e-30 100.0 0.1 1 101 1 100 1 100 0.99 -\n",
            text => ParseHmmsearchDomtblout(text));

    [Test]
    public void PfamClansAndCheckMMarkerSets_Damaged_NeverCrash()
    {
        Fuzz(4, 2000, "#=GF ID   A\n#=GF AC   PF00410.25\n#=GF CL   CL0001\n#=GF NE   B\n//\n#=GF ID   B\n#=GF AC   PF99999.1\n//\n",
            text => ParsePfamClans(new StringReader(text)));
        Fuzz(5, 2000,
            "# [Lineage Marker File]\nbin.1\t2\tUID3\tg__A\t5\t[{'PF2', 'PF1'}, set(['TIGR00399'])]\t" +
            "UID1\troot\t900\t[{'PF4'}, set()]\n",
            text => ParseCheckMMarkerSets(new StringReader(text)));
    }

    [Test]
    public void AmrGff_Damaged_NeverCrashes()
        => Fuzz(6, 3000,
            "##gff-version 3\nc1\t.\tgene\t1\t300\t.\t+\t.\tID=p1;Name=p1\nc1\t.\tCDS\t1\t300\t.\t+\t0\tID=p1;Name=p1\n",
            text =>
            {
                // Every annotation format reads the identifiers differently; a rejection by one must not hide another.
                foreach (var format in Enum.GetValues<AmrAnnotationFormat>())
                {
                    try
                    {
                        ReadAmrGff(text, [("p1", "MKV")], [("c1", new string('A', 400))], format);
                    }
                    catch (Exception e) when (format != AmrAnnotationFormat.Genbank && e is ArgumentException or FormatException)
                    {
                    }
                }
            });

    private static string Resource(string name)
    {
        using var stream = typeof(MetagenomicsB17NewPathsFuzzTests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.{name}")!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static string Head(string text, int lines) => string.Join('\n', text.Split('\n').Take(lines));

    [Test]
    public void AmrFinderTables_Damaged_NeverCrash()
    {
        string families = Resource("AmrFinder.fam.tsv"), proteins = Head(Resource("AmrFinder.AMRProt.fa"), 8);
        Fuzz(12, 1000, families, text => AmrFinderDatabase.Parse(text, proteins));
        Fuzz(13, 1000, proteins, text => AmrFinderDatabase.Parse(families, text));

        string taxGroups = Resource("AmrFinderOrganism.taxgroup.tsv"),
            mutations = Head(Resource("AmrFinderOrganism.AMRProt-mutation.tsv"), 12),
            susceptible = Head(Resource("AmrFinderOrganism.AMRProt-susceptible.tsv"), 8),
            suppress = Head(Resource("AmrFinderOrganism.AMRProt-suppress.tsv"), 8);
        Fuzz(14, 1000, mutations, text => AmrOrganismData.Parse(taxGroups, text, susceptible, suppress, null));
        Fuzz(15, 500, susceptible, text => AmrOrganismData.Parse(taxGroups, mutations, text, suppress, null));
        Fuzz(16, 500, taxGroups, text => AmrOrganismData.Parse(text, mutations, susceptible, suppress, null));
    }

    [Test]
    public void ResFinderDatabase_DamagedPhenotypeTable_NeverCrashes()
        => Fuzz(17, 1000,
            "Gene_accession no.\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired_gene\n" +
            "g_1_A\tAminoglycoside\tGentamicin, Tobramycin\t1001\tEnzymatic modification\tnote\t\n",
            text => RunResFinder([("c", "ACGTACGTACGT")], ResFinderDatabase.Parse(
                new Dictionary<string, string> { ["aminoglycoside"] = ">g_1_A\nACGTTGCAACGTTGCAACGTTGCAACGTTGCA\n" },
                text, "Aminoglycoside\tUnknown Aminoglycoside\tGentamicin\tTobramycin\n")));

    [Test]
    public void PointFinderDatabase_DamagedMutationTable_NeverCrashes()
    {
        const string gene = "ATGGCTAAACCCGGGTTTGCTAAACCCGGGTTTTAA";
        string contig = "GCGC" + gene.Remove(8, 1) + "GCGC";
        Fuzz(7, 600,
            "#Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired mutation\t% abundance mutation required\n" +
            "g_1_A.1\tAA\tALA-2\t2\tGCT\tA\tV\tQuinolone\tCiprofloxacin\t1\tTarget modification\t\t\t\n# Indels\n" +
            "g_1_A.1\tAA\t\t3\t-\tdel\tAAA\tQuinolone\tCiprofloxacin\t1\tTarget modification\t\t\t\n",
            table => FindPointMutations([("c", contig)],
                PointFinderDatabase.Parse("g\n", table, new Dictionary<string, string> { ["g"] = $">g_1_A.1\n{gene}\n" }),
                new PointFinderOptions { IncludeUnknownMutations = true }));
    }

    [Test]
    public void RgiBwtReport_DamagedSam_NeverCrashes()
    {
        using var stream = typeof(MetagenomicsB17NewPathsFuzzTests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.RgiBwt.bwa_mem_cases.json.gz")!;
        using var zip = new GZipStream(stream, CompressionMode.Decompress);
        using var document = JsonDocument.Parse(zip);
        var test = document.RootElement.GetProperty("rgi")[0];
        static List<KmaRead> Reads(JsonElement list) => list.EnumerateArray()
            .Select(r => new KmaRead(r[1].GetString()!, r[2].GetString()) { Name = r[0].GetString() }).ToList();
        var mates = test.GetProperty("mates");
        string sam = BwaMapReadsToSam(
            test.GetProperty("database").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)),
            Reads(test.GetProperty("reads")), mates.ValueKind == JsonValueKind.Null ? null : Reads(mates));
        // A short SAM keeps each trial fast.
        var lines = sam.Split('\n');
        string head = string.Join('\n', lines.Where(l => l.StartsWith('@')).Concat(lines.Where(l => !l.StartsWith('@')).Take(12)));
        string card = test.GetProperty("card").GetString()!;
        var options = new RgiBwtOptions { Aligner = RgiBwtAligner.Bwa };

        Fuzz(8, 500, head, text => RgiBwtReport(text, card, options: options));
    }

    // ---- reads and sequences ----

    [Test]
    public void KmaMapReads_RandomAndDirtyReads_GiveHitsOrArgumentException()
    {
        var random = new Random(9);
        const string alphabet = "ACGTACGTACGTNRYacgtn?-\u017F";
        var templates = new[] { ("t", new string([.. Enumerable.Range(0, 200).Select(_ => "ACGT"[random.Next(4)])])) };
        for (int trial = 0; trial < 300; trial++)
        {
            var reads = Enumerable.Range(0, 1 + random.Next(5)).Select(_ => new KmaRead(random.Next(2) == 0
                ? templates[0].Item2.Substring(random.Next(100), random.Next(100))
                : new string([.. Enumerable.Range(0, random.Next(60)).Select(_ => alphabet[random.Next(alphabet.Length)])]))).ToList();
            try
            {
                foreach (var hit in KmaMapReads(templates, reads))
                {
                    Assert.That(hit.TemplateIdentity, Is.InRange(0.0, 100.0));
                    Assert.That(hit.TemplateCoverage, Is.GreaterThanOrEqualTo(0.0));
                }
            }
            catch (ArgumentException)
            {
            }
        }
    }

    [Test]
    public void BlastProteinSearch_ArbitraryCharacters_NeverCrashes()
    {
        var random = new Random(10);
        const string alphabet = "ACDEFGHIKLMNPQRSTVWYBZXUOJ*-?acd 1\u017F";
        string Sequence() => new([.. Enumerable.Range(0, random.Next(80)).Select(_ => alphabet[random.Next(alphabet.Length)])]);
        for (int trial = 0; trial < 200; trial++)
        {
            string query = Sequence();
            string[] database = [Sequence(), query, Sequence(), string.Empty];
            var options = new BlastProteinSearch.Options
            {
                SegFilterQuery = trial % 2 == 0, SoftMasking = trial % 4 == 0, SmithWatermanTraceback = trial % 3 == 0,
            };
            foreach (var hit in BlastProteinSearch.Search(query, database, options))
            {
                Assert.That(double.IsFinite(hit.EValue) && double.IsFinite(hit.BitScore), Is.True);
                Assert.That(hit.QueryStart, Is.InRange(0, hit.QueryEnd));
                Assert.That(hit.QueryEnd, Is.LessThan(query.Length));
                Assert.That(hit.SubjectEnd, Is.LessThan(database[hit.SubjectIndex].Length));
            }
        }
    }

    [Test]
    public void CutUpAndMerge_ArbitraryIdsAndParameters_HonourTheContract()
    {
        var random = new Random(11);
        for (int trial = 0; trial < 500; trial++)
        {
            int chunk = random.Next(-2, 20), overlap = random.Next(-5, 25);
            string sequence = new('A', random.Next(60));
            if (chunk < 1 || overlap >= chunk)
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => CutUpContigs([("c", sequence)], chunk, overlap));
                continue;
            }

            var parts = CutUpContigs([("c", sequence)], chunk, overlap, trial % 2 == 0).ToList();
            Assert.That(parts, Is.Not.Empty);
            Assert.That(parts.All(p => p.Start >= 0 && p.Start + p.Sequence.Length <= sequence.Length), Is.True);

            var ids = parts.Select(p => new ConcoctAssignment(
                new[] { p.ContigId, ".concoct_part_", "", p.ContigId + ".concoct_part_x" }[random.Next(4)], random.Next(3)));
            Assert.DoesNotThrow(() => MergeCutupClustering(ids.ToList()));
        }
    }
}
