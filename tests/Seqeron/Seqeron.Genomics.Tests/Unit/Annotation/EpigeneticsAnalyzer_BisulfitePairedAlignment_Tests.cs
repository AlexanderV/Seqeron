// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R2-A5.1/A5.2) — the paired-end Bismark aligner (bismark -1/-2): Bowtie 2 pair mode on the converted genomes with
// --no-mixed --no-discordant --dovetail --maxins 500, the pair decision rule over the four instances and the pair MAPQ, then the paired caller (gapped mates included).
// Oracles (TestData/Epigenetics):
//   bismark_pairs_oracle.tsv       — `bismark --bowtie2 -1 -2` v0.24.2 + bowtie2 2.5.2 on the 21.9 kb genome of bismark_aligner_genome.fa and 359 simulated read pairs (all four
//                                    strands, indels in either mate, overlapping / contained / dovetailing mates, fragments around -X 500, repeats, chromosome ends, random,
//                                    half-random, discordant and short mates, and a grid of fragments 0-3 bases from either chromosome end for every strand); directional, --non_directional and --pbat runs; per pair status, chromosome, both positions,
//                                    strand, both CIGARs, AS of both mates, second-best sum, MAPQ.
//   bismark_pairs_calls_oracle.tsv — bismark_methylation_extractor -p v0.24.2 on those SAM files: default (--no_overlap), --ignore 3 --ignore_3prime 2 --ignore_r2 2
//                                    --ignore_3prime_r2 1, and --include_overlap; per-cytosine counts.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); Langmead & Salzberg (2012) Nat Methods 9:357 (Bowtie 2).

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteAlignmentStatus = EpigeneticsAnalyzer.BisulfiteAlignmentStatus;
using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfitePairAlignment = EpigeneticsAnalyzer.BisulfitePairAlignment;
using BisulfitePairInput = EpigeneticsAnalyzer.BisulfitePairInput;
using BisulfiteStrand = EpigeneticsAnalyzer.BisulfiteStrand;

[TestFixture]
public class EpigeneticsAnalyzer_BisulfitePairedAlignment_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BisulfitePairedAlignment_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static List<string[]> Rows(string name) =>
        Resource(name).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToList();


    private static readonly Lazy<BisulfiteGenome> _genomeLazy = new(BuildGenome, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static BisulfiteGenome Genome() => _genomeLazy.Value;

    private static BisulfiteGenome BuildGenome()
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = line[1..].Trim();
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }
        chromosomes.Add(new(name!, sb.ToString()));
        return new BisulfiteGenome(chromosomes);
    }

    private static readonly Lazy<IReadOnlyList<BisulfitePairInput>> _pairsLazy = new(BuildPairs, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static IReadOnlyList<BisulfitePairInput> Pairs() => _pairsLazy.Value;

    private static IReadOnlyList<BisulfitePairInput> BuildPairs()
    {
        var l1 = Resource("bismark_pairs_reads_1.fq").Split('\n');
        var l2 = Resource("bismark_pairs_reads_2.fq").Split('\n');
        var pairs = new List<BisulfitePairInput>();
        for (int i = 0; i + 3 < l1.Length; i += 4)
            pairs.Add(new BisulfitePairInput(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
        return pairs;
    }

    private static BisulfiteLibrary Library(string mode) => mode switch
    {
        "nd" => BisulfiteLibrary.NonDirectional,
        "pb" => BisulfiteLibrary.Pbat,
        _ => BisulfiteLibrary.Directional,
    };

    private static readonly Dictionary<string, IReadOnlyList<BisulfitePairAlignment>> Cache = [];

    private static IReadOnlyList<BisulfitePairAlignment> Align(string mode)
    {
        lock (Cache)
        {
            if (!Cache.TryGetValue(mode, out var result))
                Cache[mode] = result = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = Library(mode) });
            return result;
        }
    }

    private static string StatusName(BisulfiteAlignmentStatus s) => s switch
    {
        BisulfiteAlignmentStatus.Unique => "unique",
        BisulfiteAlignmentStatus.Ambiguous => "ambiguous",
        BisulfiteAlignmentStatus.Unaligned => "unaligned",
        _ => "nocontext",
    };

    // --- Bismark oracle: alignment ---------------------------------------------------------------------------------------------------

    [TestCase("nd", 236, 29, 84, 10)]
    [TestCase("d", 166, 21, 167, 5)]
    [TestCase("pb", 70, 8, 276, 5)]
    public void Alignment_AllPairs_EqualsBismarkDecisions(string mode, int unique, int ambiguous, int unaligned, int noContext)
    {
        var alignments = Align(mode);
        var rows = Rows("bismark_pairs_oracle.tsv").Where(r => r[0] == mode).ToList();
        Assert.That(rows, Has.Count.EqualTo(359));
        Assert.That(alignments, Has.Count.EqualTo(359));

        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            Assert.That(a.PairName, Is.EqualTo(o[1]));
            if (o[2] == "nocontext")
            {
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable) mismatches.Add($"{o[1]}: expected nocontext, got {StatusName(a.Status)}");
                continue;
            }

            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position1 + 1}|{a.Position2 + 1}|{a.Strand}|{a.Cigar1}|{a.Cigar2}|{a.Score1}|{a.Score2}|{a.SecondBestScoreSum?.ToString() ?? "NA"}|{a.Mapq}"
                : StatusName(a.Status);
            string expected = o[2] == "unique" ? $"unique|{o[3]}|{o[4]}|{o[5]}|{o[6]}|{o[7]}|{o[8]}|{o[9]}|{o[10]}|{o[12]}|{o[13]}" : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }

        Assert.That(mismatches, Is.Empty, mismatches.Count + " differences:\n" + string.Join("\n", mismatches.Take(12)));

        var report = EpigeneticsAnalyzer.SummarizeBisulfitePairAlignments(alignments);
        Assert.That(report.Sequences, Is.EqualTo(359));
        Assert.That(report.UniqueBest, Is.EqualTo(unique + noContext), "Bismark: 'unique best hit' includes the pairs later dropped for the context");
        Assert.That(report.Ambiguous, Is.EqualTo(ambiguous));
        Assert.That(report.Unaligned, Is.EqualTo(unaligned));
        Assert.That(report.ContextUnavailable, Is.EqualTo(noContext));
    }

    [Test]
    public void Alignment_NonDirectional_StrandCountsEqualBismarkReport()
    {
        // Bismark PE report: unique best hits per strand (CT/GA/CT = OT, GA/CT/CT = CTOT, GA/CT/GA = CTOB, CT/GA/GA = OB).
        var report = EpigeneticsAnalyzer.SummarizeBisulfitePairAlignments(Align("nd"));
        var expected = Rows("bismark_pairs_oracle.tsv").Where(r => r[0] == "nd" && r[2] == "unique").GroupBy(r => r[6]).ToDictionary(g => g.Key, g => g.Count());
        Assert.Multiple(() =>
        {
            Assert.That(report.PerStrand[(int)BisulfiteStrand.OT], Is.EqualTo(expected["OT"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.OB], Is.EqualTo(expected["OB"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.CTOT], Is.EqualTo(expected["CTOT"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.CTOB], Is.EqualTo(expected["CTOB"]));
            Assert.That(expected.Values.Sum(), Is.EqualTo(236));
        });
    }

    [Test]
    public void Alignment_OracleCorpus_ContainsGapsDovetailsAmbiguityAndAllStrands()
    {
        // Guards the corpus: gapped mates in both mates, every strand, second-best pairs, several MAPQ tiers and mates that overlap or dovetail.
        var unique = Rows("bismark_pairs_oracle.tsv").Where(r => r[0] == "nd" && r[2] == "unique").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(unique.Count(r => r[7].Contains('I') || r[7].Contains('D')), Is.GreaterThanOrEqualTo(8), "gapped mate 1");
            Assert.That(unique.Count(r => r[8].Contains('I') || r[8].Contains('D')), Is.GreaterThanOrEqualTo(8), "gapped mate 2");
            Assert.That(unique.Select(r => r[6]).Distinct().Count(), Is.EqualTo(4));
            Assert.That(unique.Count(r => r[12] != "NA"), Is.GreaterThanOrEqualTo(10), "pairs with a second-best score");
            Assert.That(unique.Select(r => r[13]).Distinct().Count(), Is.GreaterThanOrEqualTo(7), "distinct MAPQ values");
            Assert.That(unique.Count(r => r[1].Contains("DOVE")), Is.GreaterThanOrEqualTo(20), "dovetailing pairs align (--dovetail)");
        });
    }

    [Test]
    public void Alignment_ChromosomeEndGrid_ReproducesBismarkContextRule()
    {
        // The grid places fragments 0-3 bases from either end of chr2 for every strand. Bismark extracts two context bases beyond the alignment and drops the pair when it cannot;
        // for mate 1 of a bottom-strand fragment its script tests pos-2 > 0 (strictly) where mate 2 uses pos-2 >= 0, so a mate 1 starting at 0-based position 2 is dropped
        // although the bases exist (GRIDL_CTOB_2) while mate 2 at the same position is kept (GRIDL_OB_2).
        var status = Align("nd").Where(a => a.PairName.Contains("GRID")).ToDictionary(a => a.PairName.Split('_', 2)[1], a => a.Status);
        Assert.Multiple(() =>
        {
            Assert.That(status["GRIDL_CTOB_2"], Is.EqualTo(BisulfiteAlignmentStatus.ContextUnavailable));
            Assert.That(status["GRIDL_OB_2"], Is.EqualTo(BisulfiteAlignmentStatus.Unique));
            Assert.That(status["GRIDL_OB_1"], Is.EqualTo(BisulfiteAlignmentStatus.ContextUnavailable));
            Assert.That(status["GRIDL_CTOB_3"], Is.EqualTo(BisulfiteAlignmentStatus.Unique));
            Assert.That(status["GRIDR_OT_1"], Is.EqualTo(BisulfiteAlignmentStatus.ContextUnavailable));
            Assert.That(status["GRIDR_OT_2"], Is.EqualTo(BisulfiteAlignmentStatus.Unique));
        });
    }

    // --- Bismark oracle: methylation calls ---------------------------------------------------------------------------------------------

    private static Dictionary<(string, int, string), string> ExpectedCalls(string mode) =>
        Rows("bismark_pairs_calls_oracle.tsv").Where(r => r[0] == mode)
            .ToDictionary(r => (r[1], int.Parse(r[2], CultureInfo.InvariantCulture), r[3]), r => $"{r[4]}:{r[5]}");

    [TestCase("nd", "nd", 0)]
    [TestCase("d", "d", 0)]
    [TestCase("pb", "pb", 0)]
    [TestCase("nd", "nd_trim", 1)]
    [TestCase("nd", "nd_incl", 2)]
    public void Calling_AfterAlignment_EqualsBismarkMethylationExtractor(string alignMode, string callMode, int variant)
    {
        var options = variant switch
        {
            1 => new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2, IgnoreFivePrimeRead2 = 2, IgnoreThreePrimeRead2 = 1 },
            2 => new BisulfiteCallingOptions { IncludeOverlap = true },
            _ => null,
        };
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairAlignments(Genome(), Align(alignMode), options: options);

        var expected = ExpectedCalls(callMode);
        var actual = new Dictionary<(string, int, string), string>();
        foreach (var (chromosome, list) in sites)
        {
            foreach (var s in list)
                actual[(chromosome, s.Position + 1, s.Type.ToString())] = $"{(int)Math.Round(s.MethylationLevel * s.Coverage)}:{s.Coverage}";
        }

        var wrong = expected.Where(kv => !actual.TryGetValue(kv.Key, out var v) || v != kv.Value).Select(kv => $"{kv.Key}: expected {kv.Value}, got {(actual.TryGetValue(kv.Key, out var v2) ? v2 : "none")}").ToList();
        var extra = actual.Keys.Where(k => !expected.ContainsKey(k)).Select(k => $"{k}: unexpected {actual[k]}").ToList();
        Assert.That(wrong.Concat(extra), Is.Empty, $"{wrong.Count} wrong, {extra.Count} extra:\n" + string.Join("\n", wrong.Concat(extra).Take(12)));
        Assert.That(expected.Values.Sum(v => int.Parse(v.Split(':')[1], CultureInfo.InvariantCulture)), Is.GreaterThan(500), "calls compared");
    }
}
