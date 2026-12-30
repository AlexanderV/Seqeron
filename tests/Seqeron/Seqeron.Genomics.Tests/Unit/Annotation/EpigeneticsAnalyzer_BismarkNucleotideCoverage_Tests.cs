// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R5-A2.3) — bam2nuc: *.nucleotide_stats.txt and genomic_nucleotide_frequencies.txt.
// Oracle (TestData/Epigenetics/bismark_bam2nuc_oracle.tsv.gz, tools/review/oracles/B15/bismark_bam2nuc_oracle.py): the unmodified perl `bam2nuc` v0.24.2 on the BAM (samtools view -b) of eight
// bismark v0.24.2 runs of bismark_main_oracle.tsv.gz (single-end and paired-end; directional, non-directional, PBAT, --local — the soft-clipped local alignments are skipped by the script).
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); bam2nuc v0.24.2.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Main = EpigeneticsAnalyzer_BismarkMainOutputs_Tests;
using Files = EpigeneticsAnalyzer_BismarkExtractorFiles_Tests;

[TestFixture]
public class EpigeneticsAnalyzer_BismarkNucleotideCoverage_Tests
{
    private static Dictionary<(string Run, string Kind), List<string>>? _oracle;

    private static Dictionary<(string Run, string Kind), List<string>> Oracle()
    {
        if (_oracle is not null) return _oracle;
        var map = new Dictionary<(string, string), List<string>>();
        foreach (var line in Main.GzipResource("bismark_bam2nuc_oracle.tsv.gz").Split('\n'))
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t', 4);
            if (!map.TryGetValue((f[0], f[1]), out var list)) map[(f[0], f[1])] = list = [];
            list.Add(f[3]);
        }
        return _oracle = map;
    }

    public static IEnumerable<string> Runs() => ["se_d", "se_nd", "se_pb", "se_nd_local", "pe_d", "pe_nd", "pe_pb", "pe_nd_local"];

    private static IReadOnlyList<EpigeneticsAnalyzer.NucleotideCoverageRow> Coverage(string run) =>
        Files.AlignmentsOf(run) is IReadOnlyList<EpigeneticsAnalyzer.BisulfitePairAlignment> pairs
            ? EpigeneticsAnalyzer.NucleotideCoverage(Main.Genome(), pairs)
            : EpigeneticsAnalyzer.NucleotideCoverage(Main.Genome(), (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)Files.AlignmentsOf(run));

    [TestCaseSource(nameof(Runs))]
    public void NucleotideStats_EqualBam2nuc_LineByLine(string run)
    {
        string actual = EpigeneticsAnalyzer.FormatNucleotideCoverage(Coverage(run));
        Assert.That(actual.Split('\n').SkipLast(1).ToList(), Is.EqualTo(Oracle()[(run, "stats")]));
    }

    [Test]
    public void GenomicFrequencies_EqualBam2nuc_LineByLine()
    {
        Assert.That(EpigeneticsAnalyzer.FormatGenomicNucleotideFrequencies(Main.Genome()).Split('\n').SkipLast(1).ToList(), Is.EqualTo(Oracle()[("se_d", "genome")]));
    }

    [Test]
    public void Rows_AreTheFourMonoAndSixteenDiNucleotides_AndPercentagesSumTo100()
    {
        var rows = Coverage("se_nd");
        Assert.Multiple(() =>
        {
            Assert.That(rows.Select(r => r.Word), Is.EqualTo(new[] { "A", "C", "G", "T", "AA", "AC", "AG", "AT", "CA", "CC", "CG", "CT", "GA", "GC", "GG", "GT", "TA", "TC", "TG", "TT" }));
            Assert.That(rows.Take(4).Sum(r => r.SamplePercent), Is.EqualTo(100).Within(1e-9));
            Assert.That(rows.Skip(4).Sum(r => r.GenomicPercent), Is.EqualTo(100).Within(1e-9));
        });
    }

    [Test]
    public void LocalAlignmentsWithSoftClips_AreSkipped_AsTheScriptDoes()
    {
        // the local run has fewer covered bases than the end-to-end one although it has more alignments
        long Mono(string run) => Coverage(run).Take(4).Sum(r => r.SampleCount);
        Assert.That(Mono("se_nd_local"), Is.Not.EqualTo(Mono("se_nd")));
    }

    [Test]
    public void Validation_And_EmptyRun()
    {
        var genome = Main.Genome();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatGenomicNucleotideFrequencies(null!));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.NucleotideCoverage(genome, (IReadOnlyList<EpigeneticsAnalyzer.BisulfiteReadAlignment>)null!));
            Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.NucleotideCoverage(genome, new List<EpigeneticsAnalyzer.BisulfiteReadAlignment>()), "no covered base: Illegal division by zero");
        });
    }
}
