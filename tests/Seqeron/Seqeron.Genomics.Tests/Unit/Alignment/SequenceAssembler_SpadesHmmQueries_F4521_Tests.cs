// ASSEMBLY-DBG-001 F4521- - query sequences and nucleotide profiles of spades.py --custom-hmms, bgc_in_gfa, the never re-seeded generator.
// Sources (read as text): ablab/spades v3.15.5 projects/spades/{domain_matcher,domain_graph}.cpp, common/hmm/{hmmmatcher,hmmfile}.cpp,
//   common/io/graph/gfa_writer.cpp, spades_pipeline/options_parser.py, and the HMMER / Easel sources SPAdes bundles (p7_builder.c, seqmodel.c,
//   evalues.c, p7_domaindef.c, esl_scorematrix.c, esl_gumbel.c, esl_alphabet.c).
// Oracles: apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_hmm_real.py with SPADES_QUERY=aa|fa|dna|mix|tandem|rng ->
//   TestData/Assembly/spades_f4521_hmm_query_real.jsonl.gz; HMMER 3.4 hmmbuild --singlemx: hmm_single_builder_real.py -> hmm_single_builder_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F4520-); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesHmmQueries_F4521_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f4521_hmm_query_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealHmmQuery_{n}"));

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static List<string> Canon(IEnumerable<string> contigs)
        => contigs.Select(s => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> DotLines(string dot)
        => Regex.Replace(dot, "\\b\\d+_([012]_\\d+)", "P_$1").Split('\n').OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static bool Ends(string name, params string[] endings)
        => endings.Any(e => name.EndsWith(e, StringComparison.Ordinal) || name.EndsWith(e + ".gz", StringComparison.Ordinal));

    // the files of the --custom-hmms directory in the order the reference read them
    private static Plan7SpadesDomainMatcher Matcher(JsonElement row)
    {
        var profiles = new List<Plan7ProfileHmm>();
        foreach (var file in row.GetProperty("files").EnumerateArray())
        {
            string name = file[0].GetString()!, text = file[1].GetString()!;
            if (Ends(name, ".aa")) profiles.AddRange(Plan7SpadesDomainMatcher.BuildQueryProfiles(text, nucleotide: false));
            else if (Ends(name, ".fa", ".fna")) profiles.AddRange(Plan7SpadesDomainMatcher.BuildQueryProfiles(text, nucleotide: true));
            else profiles.AddRange(Plan7ProfileHmm.ParseAll(new StringReader(text), allowNucleotide: true));
        }

        return new Plan7SpadesDomainMatcher(profiles);
    }

    [TestCaseSource(nameof(Cases))]
    public void Outputs_EqualRealSpades(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = r1.SelectMany((s, i) => new[] { s, r2[i] }).ToList();
        var libraries = new List<SpadesPairedLibrary> { new(300, 25) { Pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList() } };

        var result = AssembleDeBruijnSpadesHmm(reads, libraries, Matcher(row));

        var clusters = row.GetProperty("clusters").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToList();
        var gfa = row.GetProperty("gfa").EnumerateObject().Select(p => (p.Name, p.Value.GetString()!)).OrderBy(p => p.Name, StringComparer.Ordinal).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(Canon(result.Assembly.Contigs.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "contigs"))), "raw_contigs.fasta");
            Assert.That(Canon(result.Assembly.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Canon(Strings(row, "scaffolds"))), "raw_scaffolds.fasta");
            Assert.That(result.Domains.HmmStatistics, Is.EqualTo(row.GetProperty("statistics").GetString()), "hmm_statistics.txt");
            Assert.That(result.Domains.GeneClusters.Select(c => (c.Name, c.Sequence)).ToList(), Is.EqualTo(clusters), "gene_clusters.fasta");
            Assert.That(DotLines(result.Domains.DomainGraphDot), Is.EqualTo(DotLines(row.GetProperty("dot").GetString()!)), "domain_graph.dot");
            Assert.That(result.Domains.GeneClusters.Select(c => ($"{c.Cluster}_{c.Candidate}.gfa", c.Gfa)).OrderBy(p => p.Item1, StringComparer.Ordinal).ToList(),
                Is.EqualTo(gfa), "bgc_in_gfa");
        });
    }

    // The match emissions, transitions and STATS lines of HMMER 3.4 hmmbuild --singlemx. lambda alone may differ by one or two float ulps: 3.4 sums the
    // relative entropy with log2, the Easel that SPAdes bundles (ported here) sums ln and converts once.
    [Test]
    public void BuildFromSequence_EqualsHmmbuildSingleMx()
    {
        int rows = 0, ulp = 0;
        var mismatches = new List<string>();
        foreach (var row in OracleData.ReadRows("hmm_single_builder_real.jsonl"))
        {
            rows++;
            string name = row.GetProperty("name").GetString()!;
            var hmm = Plan7ProfileHmm.BuildFromSequence(name, row.GetProperty("sequence").GetString()!, row.GetProperty("nucleotide").GetBoolean(),
                row.GetProperty("popen").GetDouble(), row.GetProperty("pextend").GetDouble());
            var model = hmm.DebugLocalForwardBackward("A", multihit: true);
            bool Rows(string property, double[][] ln, int first)
                => row.GetProperty(property).EnumerateArray().Select((line, i) => line.EnumerateArray().Select((t, x) =>
                {
                    string text = t.GetString()!;
                    double p = Math.Exp(ln[i + first][x]);
                    return text == "*" ? p == 0 : p > 0 && Math.Abs(-Math.Log(p) - double.Parse(text, CultureInfo.InvariantCulture)) <= 6e-6;
                }).All(b => b)).All(b => b);

            string Stat(string property, int index) => row.GetProperty(property)[index].GetString()!;
            static string F4(double v) => double.IsNegativeInfinity(v) ? "-inf" : ((float)v).ToString("F4", CultureInfo.InvariantCulture);
            var st = hmm.Statistics!.Value;
            float lambda = (float)st.ForwardLambda;
            static string F5(float v) => v.ToString("F5", CultureInfo.InvariantCulture);
            string printed = Stat("forward", 1);
            if (F5(lambda) != printed) ulp++;
            bool lambdaOk = new[] { lambda, MathF.BitIncrement(lambda), MathF.BitDecrement(lambda), MathF.BitIncrement(MathF.BitIncrement(lambda)),
                MathF.BitDecrement(MathF.BitDecrement(lambda)) }.Any(v => F5(v) == printed);
            bool ok = Rows("match", model.MatchEmissionLn, 1) && Rows("transitions", model.TransitionLn, 0) && lambdaOk
                && F4(st.MsvMu) == Stat("msv", 0) && F4(st.ViterbiMu) == Stat("viterbi", 0) && F4(st.ForwardTau) == Stat("forward", 0);
            if (!ok) mismatches.Add(name);
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Is.EqualTo(150));
            Assert.That(mismatches, Is.Empty);
            Assert.That(ulp, Is.LessThanOrEqualTo(2), "queries whose printed lambda differs");
        });
    }

    [Test]
    public void BuildFromSequence_RefusesWhatHmmerCannotBuild()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", ""), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", "ACD-EF"), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", "ACD*"), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", "ACGE", nucleotide: true), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", "ACD", gapOpen: 0.5), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => Plan7ProfileHmm.BuildFromSequence("q", "ACD", gapExtend: 1), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(Plan7ProfileHmm.BuildFromSequence("q", "acgu", nucleotide: true).Alphabet, Is.EqualTo("DNA"));
        });
    }

    [Test]
    public void QueryFasta_IsReadAsEaselReadsIt()
    {
        var profiles = Plan7SpadesDomainMatcher.BuildQueryProfiles("\n>first some description\r\nACD EF\r\nGHIK\n>second\nMNPQ", nucleotide: false);
        Assert.Multiple(() =>
        {
            Assert.That(profiles.Select(p => (p.Name, p.Length, p.Description)).ToList(), Is.EqualTo(new[] { ("first", 9, ""), ("second", 4, "") }));
            Assert.That(Plan7SpadesDomainMatcher.BuildQueryProfiles("  ", nucleotide: false), Is.Empty);
            Assert.That(() => Plan7SpadesDomainMatcher.BuildQueryProfiles("ACD", nucleotide: false), NUnit.Framework.Throws.InstanceOf<FormatException>());
            Assert.That(() => Plan7SpadesDomainMatcher.BuildQueryProfiles(">\nACD", nucleotide: false), NUnit.Framework.Throws.InstanceOf<FormatException>());
            Assert.That(() => Plan7SpadesDomainMatcher.BuildQueryProfiles(">a\n>b\nACD", nucleotide: false), NUnit.Framework.Throws.InstanceOf<FormatException>());
            Assert.That(() => Plan7SpadesDomainMatcher.BuildQueryProfiles(">a\nAC1D", nucleotide: false), NUnit.Framework.Throws.InstanceOf<FormatException>());
        });
    }

    [Test]
    public void FromPath_ChoosesByExtensionAsDomainMatcher()
    {
        string dir = Directory.CreateTempSubdirectory().FullName;
        try
        {
            File.WriteAllText(Path.Combine(dir, "a.aa"), ">prot\nACDEFGHIKLMNPQ\n");
            using (var gz = new GZipStream(File.Create(Path.Combine(dir, "b.fna.gz")), CompressionLevel.Fastest))
            using (var writer = new StreamWriter(gz))
                writer.Write(">dna\nACGTACGTACGTAA\n");
            File.WriteAllText(Path.Combine(dir, "c.fa"), ">dna2\nTTGACCGTAGGA\n");
            File.WriteAllText(Path.Combine(dir, "d.fasta"), ">ignored\nACGT\n");          // options_parser does not list it

            var models = Plan7SpadesDomainMatcher.FromPath(dir).Models;

            Assert.That(models.Select(m => (m.Name, m.Length, m.Nucleotide)).ToList(),
                Is.EqualTo(new[] { ("prot", 14, false), ("dna", 14, true), ("dna2", 12, true) }));
            // ends in "aa" but not in ".aa": listed by the pipeline, then read as a HMM file
            File.WriteAllText(Path.Combine(dir, "eaa"), ">x\nACD\n");
            Assert.That(() => Plan7SpadesDomainMatcher.FromPath(dir), NUnit.Framework.Throws.InstanceOf<FormatException>());
        }
        finally
        {
            Directory.Delete(dir, true);
        }
    }

    [Test]
    public void NucleotideProfiles_NeedTheOptIn_AndTakeOneCutoffValue()
    {
        var row = Rows.First(r => r.GetProperty("files").EnumerateArray().Any(f => f[1].GetString()!.Contains("ALPH  DNA", StringComparison.Ordinal)));
        string text = row.GetProperty("files").EnumerateArray().Select(f => f[1].GetString()!).First(t => t.Contains("ALPH  DNA", StringComparison.Ordinal));
        string withCutoff = Regex.Replace(text.Replace("GA    12.00;\n", "", StringComparison.Ordinal), "(?m)^STATS LOCAL MSV", "GA    12.5;\nSTATS LOCAL MSV");

        var parsed = Plan7ProfileHmm.ParseAll(new StringReader(withCutoff), allowNucleotide: true).Single();

        Assert.Multiple(() =>
        {
            Assert.That(parsed.Alphabet, Is.EqualTo("DNA"));
            Assert.That(parsed.GatheringCutoff, Is.EqualTo(new Plan7ProfileHmm.BitCutoff(12.5, 12.5)));
            Assert.That(() => Plan7ProfileHmm.ParseAll(new StringReader(text)).ToList(), NUnit.Framework.Throws.InstanceOf<FormatException>());
            Assert.That(() => Plan7ProfileHmm.Parse(text), NUnit.Framework.Throws.InstanceOf<FormatException>());
        });
    }
}
