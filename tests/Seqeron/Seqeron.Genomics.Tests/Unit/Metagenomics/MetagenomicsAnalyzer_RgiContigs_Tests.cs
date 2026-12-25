using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

// CARD RGI on contigs (B17 WP21). Expected rows are the output of RGI 6.0.8 (app/RGI.py, rgi main -t contig, Prodigal
// 2.6.3 + BLAST+ 2.12.0) and of the Prodigal binary, written by tools/review/oracles/B17/rgi_contig_fixture.py.
[TestFixture]
public class MetagenomicsAnalyzer_RgiContigs_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Rgi.rgi_contig_cases.json.gz";

    private static readonly Lazy<JsonDocument> Fixture = new(() =>
    {
        using Stream raw = typeof(MetagenomicsAnalyzer_RgiContigs_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var zipped = new GZipStream(raw, CompressionMode.Decompress);
        return JsonDocument.Parse(zipped);
    });

    [Test]
    public void FindResistanceGenesInContigs_ReproducesRgiRows()
    {
        int rows = 0, nudgedPerfect = 0, rrnaRows = 0;
        foreach (var entry in Fixture.Value.RootElement.GetProperty("rgi").EnumerateArray())
        {
            var input = entry.GetProperty("case");
            var result = MetagenomicsAnalyzer.FindResistanceGenesInContigs(
                Contigs(input), Models(input), new MetagenomicsAnalyzer.RgiContigOptions
                {
                    IncludeLoose = input.GetProperty("loose").GetBoolean(),
                    IncludeNudge = input.GetProperty("nudge").GetBoolean(),
                });
            var expected = entry.GetProperty("expected");

            var want = expected.GetProperty("protein").EnumerateArray()
                .Select(r => (Key: string.Join('|', r.EnumerateArray().Take(21).Select(Text)), Bits: r[21].GetDouble(), E: r[22].GetDouble()))
                .OrderBy(r => r.Key, StringComparer.Ordinal).ToList();
            var got = result.ProteinHits
                .Select(h => (Key: string.Join('|', Row(h)), Bits: h.Hit.BitScore, E: h.Hit.EValue))
                .OrderBy(r => r.Key, StringComparer.Ordinal).ToList();

            Assert.That(result.Metagenomic, Is.False);
            Assert.That(got.Select(r => r.Key), Is.EqualTo(want.Select(r => r.Key)));
            for (int i = 0; i < want.Count; i++)
            {
                Assert.That(got[i].Bits, Is.EqualTo(want[i].Bits).Within(1e-5 * want[i].Bits));
                if (want[i].E > 1e-180) // smaller values are written as 0 in the BLAST XML RGI reads
                    Assert.That(got[i].E, Is.EqualTo(want[i].E).Within(1e-2 * want[i].E));
            }

            Assert.That(result.RrnaHits.Select(h => $"{h.ModelId}|{h.Category}").Order(),
                Is.EqualTo(expected.GetProperty("rrna").EnumerateArray().Select(r => $"{r[1].GetString()}|{r[2].GetString()}").Order()));
            rows += want.Count;
            rrnaRows += result.RrnaHits.Count;
            nudgedPerfect += result.ProteinHits.Count(h => h.Hit.Nudged && h.Hit.Category == MetagenomicsAnalyzer.RgiCategory.Perfect);
        }

        Assert.That((rows > 50, nudgedPerfect > 0, rrnaRows > 0), Is.EqualTo((true, true, true)));
    }

    [Test]
    public void PredictGenesProdigal_ReproducesProdigalBinary_WithMaskedNRunsAmbiguityCodesAndPartialGenes()
    {
        var data = Fixture.Value.RootElement.GetProperty("prodigal");
        var records = data.GetProperty("records").EnumerateArray().Select(r => r.GetString()!).ToList();
        var model = GenomeAnnotator.TrainRbsModel(records, forceNonShineDalgarno: true, maskNRuns: true);

        for (int i = 0; i < records.Count; i++)
        {
            var want = data.GetProperty("genes")[i].EnumerateArray()
                .Select(g => $"{g[0].GetInt32()}|{g[1].GetInt32()}|{g[2].GetInt32()}|{g[3].GetString()}|{g[4].GetString()}");
            var got = GenomeAnnotator.PredictGenesProdigal(records[i], model, maskNRuns: true)
                .Select(g => $"{g.Start + 1}|{g.End}|{(g.Strand == '+' ? 1 : -1)}|{g.Attributes["partial"]}|{g.Attributes["translation"]}");
            Assert.That(got, Is.EqualTo(want), $"record {i}");
        }
    }

    [Test]
    public void FindResistanceGenesInContigs_ShortContigOrLowQuality_UsesMetagenomicMode()
    {
        var input = Fixture.Value.RootElement.GetProperty("rgi")[0].GetProperty("case");
        var contigs = Contigs(input);
        var models = Models(input);

        var low = MetagenomicsAnalyzer.FindResistanceGenesInContigs(
            contigs, models, new MetagenomicsAnalyzer.RgiContigOptions { LowQuality = true });
        var shortContig = MetagenomicsAnalyzer.FindResistanceGenesInContigs(
            [.. contigs, ("tail", contigs[0].Item2[..19999])], models);
        var limit = MetagenomicsAnalyzer.FindResistanceGenesInContigs([("c", contigs[0].Item2[..20000])], models);

        Assert.That((low.Metagenomic, shortContig.Metagenomic, limit.Metagenomic), Is.EqualTo((true, true, false)));
        Assert.That(low.Orfs.Select(o => o.OrfId).First(), Is.EqualTo(contigs[0].Item1 + "_1"));
    }

    [Test]
    public void FindResistanceGenesInContigs_NoOpenReadingFrame_ReportsNothingAsRgi()
    {
        var rrna = new MetagenomicsAnalyzer.RgiModel(MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant, "900",
            "ACGTTGCAGGTCAAC", "rrs", "aminoglycoside", 1) { Snps = ["C2T"] };

        var result = MetagenomicsAnalyzer.FindResistanceGenesInContigs([("c", "ACGTTGCAGGTCAAC")], [rrna]);

        Assert.That((result.Orfs.Count, result.ProteinHits.Count, result.RrnaHits.Count), Is.EqualTo((0, 0, 0)));
    }

    [Test]
    public void FindResistanceGenesInContigs_InvalidInput_Throws()
    {
        MetagenomicsAnalyzer.RgiModel[] models = [];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs([], models));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs([("c", "")], models));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs([("c", "ACGT!")], models));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs([(" ", "ACGT")], models));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs([("c a", "ACGT"), ("c b", "ACGT")], models));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.FindResistanceGenesInContigs(
                [("c", "ACGT")], models, new MetagenomicsAnalyzer.RgiContigOptions { MaxEValue = 0 }));
        });
    }

    // blastp (BLAST+ 2.12.0) of a 90-residue query against its 120-residue subject: the stop '*' Prodigal writes, and B / Z,
    // are part of the query composition (only X is ambiguous), which changes the E-value.
    [TestCase("", "", 9.95e-45, 127)]
    [TestCase("", "*", 1.04e-44, 127)]
    [TestCase("BZ", "*", 5.79e-44, 125)]
    public void BlastProteinSearch_StopAndAmbiguityResidues_MatchBlastp(string head, string tail, double eValue, int bits)
    {
        const string subject =
            "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAYMDLNLSMGSSGCKANPAVQNPWARCGYHEIRNTNTKREWNLCQDHMTYNFMKVDLMLGDF";
        const string query = "NSIPVEGIAHQGGQFDFYLNFFAAHHMGLMCVHGSPLKNQGFKSYLYWAYMSLCLGMGKSGMRCNPGVPNPWFRCGDHERGCTNTKREWN";

        var hit = new BlastProteinSearch.Database([subject])
            .Search(head + query[head.Length..] + tail, new BlastProteinSearch.Options())[0];

        Assert.That((hit.QueryStart + 1, hit.QueryEnd + 1, hit.SubjectStart + 1, hit.SubjectEnd + 1), Is.EqualTo((1, 90, 11, 100)));
        Assert.That(hit.EValue, Is.EqualTo(eValue).Within(0.006 * eValue));
        Assert.That((int)hit.BitScore, Is.EqualTo(bits));
    }

    private static List<(string, string)> Contigs(JsonElement input) =>
        input.GetProperty("contigs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();

    private static List<MetagenomicsAnalyzer.RgiModel> Models(JsonElement input) =>
        input.GetProperty("models").EnumerateArray().Select(m => new MetagenomicsAnalyzer.RgiModel(
            (MetagenomicsAnalyzer.RgiModelType)m.GetProperty("type").GetInt32(), m.GetProperty("id").GetString()!,
            m.GetProperty("seq").GetString()!, "g", "a", m.GetProperty("cutoff").GetDouble())
        {
            Snps = m.GetProperty("snps").EnumerateArray().Select(s => s.GetString()!).ToList(),
            DnaSequence = m.GetProperty("dna").GetString(),
            IsPartial = m.GetProperty("partial").GetString() != "0",
        }).ToList();

    private static string Text(JsonElement e) => e.ValueKind == JsonValueKind.Null ? "" : e.ToString();

    private static string[] Row(MetagenomicsAnalyzer.RgiContigHit h) =>
        new object?[]
        {
            h.Orf.OrfId, h.Hit.ModelId, (int)h.Hit.ModelType, h.Hit.Category, h.Hit.Nudged,
            h.Hit.Mutation is { } m ? $"{m.Original}{m.ReferencePosition}{m.Change}" : "",
            h.ContigQueryStart, h.ContigQueryEnd, h.Orf.Start, h.Orf.End, h.Orf.Strand, h.HitStart, h.HitEnd,
            h.Orf.DnaSequence, h.OrfProteinSequence, h.Note, h.PossibleStart, h.PossibleEnd,
            h.PossibleDnaSequence, h.PossibleProteinSequence, h.MissedBases,
        }.Select(v => v?.ToString() ?? "").ToArray();
}
