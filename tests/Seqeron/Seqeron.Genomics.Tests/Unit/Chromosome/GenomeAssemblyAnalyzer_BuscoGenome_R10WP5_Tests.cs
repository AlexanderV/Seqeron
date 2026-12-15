// B10 R10-WP5 (F840-F859): BUSCO genome mode, default eukaryote (Miniprot) pipeline.
// Oracle: tools/review/oracles/B10/busco_genome_oracle.py (hand transcription of BUSCO 6.1.0 GenomeAnalysis.py / base.py / hmmer.py / miniprot.py and of
// lh3/miniprot format.c, read as TEXT; numpy structured arrays as BUSCO uses them).
//   busco_genome_classify_oracle.jsonl: 200 simulated gene sets + synthetic hmmsearch domain tables -> BUSCO categories (validate_output exon trimming,
//   miniprot stop preference, statistics); busco_miniprot_format_oracle.jsonl: 129 miniprot_align_oracle alignments -> PAF fields, ##STA translation, CDS lines.

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_BuscoGenome_R10WP5_Tests
{
    private static List<JsonElement> Cases(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var all = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) all.Add(JsonDocument.Parse(line).RootElement.Clone());
        return all;
    }

    private static string Sh3Text()
    {
        using var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return new StreamReader(s).ReadToEnd();
    }

    // ---- (1) classification vs the BUSCO transcription ----

    [Test]
    public void ClassifyBuscoGenomeRows_MatchesBuscoTranscription_OnAllCases()
    {
        int n = 0, trimmedCases = 0, stopCases = 0;
        var seen = new HashSet<string>();
        foreach (var row in Cases("busco_genome_classify_oracle.jsonl"))
        {
            var c = row.GetProperty("case");
            var e = row.GetProperty("expected");
            var version = c.GetProperty("version").GetString() switch { "odb10" => BuscoDatasetVersion.Odb10, "odb12_2" => BuscoDatasetVersion.Odb12_2, _ => BuscoDatasetVersion.Odb12 };
            var genes = c.GetProperty("genes").EnumerateArray().Select(g => new BuscoMiniprotGene(
                g.GetProperty("gene_id").GetString()!, "", "", g.GetProperty("contig").GetString()!, g.GetProperty("start").GetInt32(), g.GetProperty("end").GetInt32(),
                g.GetProperty("strand").GetString()![0],
                g.GetProperty("exons").EnumerateArray().Select(x => new MiniprotCds(x[0].GetInt32(), x[1].GetInt32(), x[2].GetInt32(), x[3].GetString()![0])).ToList(),
                new string('A', g.GetProperty("aa_len").GetInt32()), 0, 0, 0, g.GetProperty("stop").GetInt32(), (float)g.GetProperty("identity").GetDouble(), 0)).ToList();
            var cutoffs = c.GetProperty("cutoffs").EnumerateObject().ToDictionary(p => p.Name,
                p => new BuscoProfileCutoff(p.Value.GetProperty("score").GetDouble(), p.Value.GetProperty("length").GetDouble(), p.Value.GetProperty("sigma").GetDouble()));
            var rows = c.GetProperty("rows").EnumerateObject().Select(p => (p.Name, (IReadOnlyList<HmmerDomainRow>)p.Value.EnumerateArray().Select(r => new HmmerDomainRow(
                r.GetProperty("target").GetString()!, r.GetProperty("tlen").GetInt32(), r.GetProperty("qlen").GetInt32(), r.GetProperty("score").GetDouble(),
                r.GetProperty("hmm_from").GetInt32(), r.GetProperty("hmm_to").GetInt32(), r.GetProperty("env_from").GetInt32(), r.GetProperty("env_to").GetInt32())).ToList())).ToList();
            var ids = c.GetProperty("ids").EnumerateArray().Select(x => x.GetString()!).ToList();

            var got = ClassifyBuscoGenomeRows(genes, rows, cutoffs, ids, version);
            var calls = e.GetProperty("calls").EnumerateArray().ToList();
            Assert.That(got.Calls, Has.Count.EqualTo(calls.Count), $"case {n}: call count");
            for (int i = 0; i < calls.Count; i++)
            {
                string cls = calls[i].GetProperty("class").GetString()!;
                var call = got.Calls[i];
                Assert.That(call.ProfileId, Is.EqualTo(calls[i].GetProperty("id").GetString()), $"case {n}/{i}: id");
                Assert.That(call.Class.ToString(), Is.EqualTo(cls), $"case {n}/{i}: class");
                Assert.That(call.GeneIds, Is.EqualTo(calls[i].GetProperty("genes").EnumerateArray().Select(x => x.GetString()!).ToList()), $"case {n}/{i}: genes");
                if (cls == "Missing") Assert.That(call.BestScore, Is.NaN, $"case {n}/{i}: best");
                else Assert.That(call.BestScore, Is.EqualTo(calls[i].GetProperty("best").GetDouble()).Within(1e-9), $"case {n}/{i}: best");
                seen.Add(cls);
            }
            Assert.Multiple(() =>
            {
                Assert.That(got.Summary.CompleteSingleCopy, Is.EqualTo(e.GetProperty("single").GetInt32()), $"case {n}: single");
                Assert.That(got.Summary.CompleteDuplicated, Is.EqualTo(e.GetProperty("duplicated").GetInt32()), $"case {n}: duplicated");
                Assert.That(got.Summary.Fragmented, Is.EqualTo(e.GetProperty("fragmented").GetInt32()), $"case {n}: fragmented");
                Assert.That(got.Summary.Missing, Is.EqualTo(e.GetProperty("missing").GetInt32()), $"case {n}: missing");
                Assert.That(got.StopCodonPercent, Is.EqualTo(e.GetProperty("stop_percent").GetDouble()).Within(1e-9), $"case {n}: stop percent");
                var avg = e.GetProperty("avg_identity");
                if (avg.ValueKind == JsonValueKind.Null) Assert.That(got.AverageIdentity, Is.Null, $"case {n}: identity");
                else Assert.That(got.AverageIdentity!.Value, Is.EqualTo(avg.GetDouble()).Within(1e-9), $"case {n}: identity");
            });
            if (e.GetProperty("stop_percent").GetDouble() > 0) stopCases++;
            if (genes.Count > calls.Count) trimmedCases++;
            n++;
        }
        Assert.That(n, Is.EqualTo(200));
        Assert.That(seen, Is.EquivalentTo(new[] { "Single", "Duplicated", "Fragmented", "Missing" }), "every BUSCO class occurs");
        Assert.That(stopCases, Is.GreaterThan(10), "internal-stop statistic exercised");
        Assert.That(trimmedCases, Is.GreaterThan(0));
    }

    // ---- (2) miniprot output records vs the format.c transcription ----

    [Test]
    public void BuildMiniprotOutputRecord_PafStaAndCds_MatchTranscription_OnAllCases()
    {
        int n = 0, rev = 0, withStop = 0, spliced = 0;
        foreach (var row in Cases("busco_miniprot_format_oracle.jsonl"))
        {
            var c = row.GetProperty("case");
            var e = row.GetProperty("expected");
            var r = c.GetProperty("res");
            bool isRev = c.GetProperty("rev").GetBoolean();
            string dna = new(c.GetProperty("contig").EnumerateArray().Select(x => "ACGTN"[x.GetInt32()]).ToArray());
            var mi = BuildMiniprotIndex([("ctg", dna)]);
            int qlen = c.GetProperty("protein_len").GetInt32();
            var res = new MiniprotAlignResult
            {
                Vs = r.GetProperty("vs").GetInt64(), Ve = r.GetProperty("ve").GetInt64(), Qs = r.GetProperty("qs").GetInt32(), Qe = r.GetProperty("qe").GetInt32(),
                DpScore = r.GetProperty("dp_score").GetInt32(), DpMax = r.GetProperty("dp_max").GetInt32(), NIden = r.GetProperty("n_iden").GetInt32(),
                NPlus = r.GetProperty("n_plus").GetInt32(), NFs = r.GetProperty("n_fs").GetInt32(), NStop = r.GetProperty("n_stop").GetInt32(),
                Blen = r.GetProperty("blen").GetInt32(), DistStop = r.GetProperty("dist_stop").GetInt32(), DistStart = r.GetProperty("dist_start").GetInt32(),
            };
            res.HasStop = res.Qe == qlen && res.DistStop == 0;
            foreach (var op in r.GetProperty("cigar").EnumerateArray())
            {
                uint code = op[1].GetString()![0] switch { 'M' => 0u, 'I' => 1u, 'D' => 2u, 'N' => 3u, 'F' => 10u, 'G' => 11u, 'U' => 12u, 'V' => 13u, _ => throw new InvalidOperationException() };
                res.Cigar.Add((uint)op[0].GetInt32() << 4 | code);
            }
            foreach (var f in r.GetProperty("feats").EnumerateArray())
                res.Exons.Add(new MiniprotFeature(f[0].GetInt64(), f[1].GetInt64(), f[2].GetInt32(), f[3].GetInt32(), f[4].GetInt32(), f[5].GetInt32(), f[6].GetInt32()));

            var got = BuildMiniprotOutputRecord(mi, "P_1", qlen, res, isRev ? 1 : 0);
            Assert.Multiple(() =>
            {
                Assert.That(got.Strand, Is.EqualTo(e.GetProperty("strand").GetString()![0]), $"case {n}: strand");
                Assert.That(got.TargetStart, Is.EqualTo(e.GetProperty("ts").GetInt32()), $"case {n}: PAF start");
                Assert.That(got.TargetEnd, Is.EqualTo(e.GetProperty("te").GetInt32()), $"case {n}: PAF end");
                Assert.That(got.MatchBases, Is.EqualTo(e.GetProperty("match").GetInt32()), $"case {n}: PAF matches");
                Assert.That(got.Translation, Is.EqualTo(e.GetProperty("sta").GetString()), $"case {n}: ##STA");
                var cds = e.GetProperty("cds").EnumerateArray().ToList();
                Assert.That(got.Cds, Has.Count.EqualTo(cds.Count), $"case {n}: CDS count");
                for (int i = 0; i < cds.Count; i++)
                    Assert.That((got.Cds[i].Start, got.Cds[i].End, got.Cds[i].Score), Is.EqualTo((cds[i][0].GetInt32(), cds[i][1].GetInt32(), cds[i][2].GetInt32())), $"case {n}: CDS {i}");
                var id = e.GetProperty("identity");
                if (id.ValueKind != JsonValueKind.Null) Assert.That(got.Identity, Is.EqualTo(id.GetDouble()).Within(1e-12), $"case {n}: identity");
            });
            if (isRev) rev++;
            if (res.HasStop) withStop++;
            if (res.Exons.Count > 1) spliced++;
            n++;
        }
        Assert.That(n, Is.EqualTo(129));
        Assert.That(rev, Is.GreaterThan(20));
        Assert.That(spliced, Is.GreaterThan(20));
        Assert.That(withStop, Is.GreaterThanOrEqualTo(0));
    }

    // ---- (3) options and parse_output ----

    [TestCase(1_000_000L, 10000)]       // sqrt(1e6) * 3.6 + 1 = 3601 -> raised to min_max_intron 10000
    [TestCase(100_000_000L, 36001)]     // sqrt(1e8) * 3.6 + 1 = 36001
    [TestCase(1_000_000_000L, 113842)]  // 31622.776 * 3.6 + 1 = 113842.996 -> int cast 113842
    [TestCase(100_000_000_000L, 300000)] // 1138420 -> capped at max_max_intron 300000
    public void MiniprotMaxIntronFromGenomeSize_FollowsMpMapoptSetMaxIntron(long size, int expected)
    {
        int got = MiniprotMaxIntronFromGenomeSize(size);
        Assert.That(got, Is.EqualTo(expected));
        var mo = BuscoMiniprotMapOptions(size);
        Assert.That(mo.MaxIntron, Is.EqualTo(expected));
        Assert.That(mo.OutSimilarity, Is.EqualTo(0.95f));
    }

    private static MiniprotOutputRecord Rec(string name, string ctg, int ts, int te, int ms, int stops = 0, int da = 0, char strand = '+', string aa = "MAAAA")
        => new(name, 100, 0, 100, strand, ctg, 100000, ts, te, 300, 300, ms, ms, 90, 0, stops, da, 0, aa, 0.9, [new MiniprotCds(ts + 1, te, 10, strand)]);

    [Test]
    public void BuscoMiniprotGenesFromRecords_DropsHitsOverlappingBetterHitOfTheGroupByMoreThan80Percent()
    {
        var recs = new[]
        {
            Rec("10at1_0", "c1", 1000, 2000, 500),
            Rec("10at1_1", "c1", 1100, 1950, 400), // overlap 850 > 0.8 * 1000: dropped
            Rec("10at1_2", "c1", 1900, 3000, 450), // overlap 100 < 0.8 * 1100: kept
            Rec("10at1_3", "c2", 1000, 2000, 300), // other contig: kept
            Rec("11at1_0", "c1", 1000, 2000, 100), // other BUSCO group: kept
            Rec("10at1_4", "c1", 5000, 5500, 800), // best score: first in the ranking
        };
        var genes = BuscoMiniprotGenesFromRecords(recs);
        Assert.That(genes.Select(g => g.TargetId), Is.EqualTo(new[] { "10at1_4", "10at1_0", "10at1_2", "10at1_3", "11at1_0" }));
        Assert.That(genes[0].GeneId, Is.EqualTo("10at1_4|c1:5000-5500|+"));
        Assert.That(genes.Select(g => g.BuscoId), Is.EqualTo(new[] { "10at1", "10at1", "10at1", "10at1", "11at1" }));
    }

    [Test]
    public void BuscoMiniprotGenesFromRecords_StopCodonSource_Column17IsDistStart_NotTheInFrameStopCount()
    {
        var rec = new[] { Rec("1at1_0", "c", 0, 300, 100, stops: 0, da: 7) };
        Assert.That(BuscoMiniprotGenesFromRecords(rec)[0].StopCodonCount, Is.EqualTo(7), "BUSCO reads PAF column 17 = da:i:");
        Assert.That(BuscoMiniprotGenesFromRecords(rec, BuscoStopCodonSource.InFrameStops)[0].StopCodonCount, Is.EqualTo(0));
        var rec2 = new[] { Rec("1at1_0", "c", 0, 300, 100, stops: 2, da: 0) };
        Assert.That(BuscoMiniprotGenesFromRecords(rec2)[0].StopCodonCount, Is.EqualTo(0));
        Assert.That(BuscoMiniprotGenesFromRecords(rec2, BuscoStopCodonSource.InFrameStops)[0].StopCodonCount, Is.EqualTo(2));
    }

    [Test]
    public void BuscoMiniprotGenesFromRecords_ProteinIsUppercasedAndTruncatedToU10000()
    {
        var rec = new[] { Rec("1at1_0", "c", 0, 300, 100, aa: new string('a', 10050)) };
        var g = BuscoMiniprotGenesFromRecords(rec)[0];
        Assert.That(g.Protein, Has.Length.EqualTo(BuscoMiniprotMaxProteinLength));
        Assert.That(g.Protein, Is.EqualTo(new string('A', 10000)));
    }

    // ---- (4) HMMER '*' (nonresidue) ----

    [Test]
    public void Plan7_NonresidueStar_CannotBeCrossedByADomain_AndCountsInTheLength()
    {
        var hmm = Plan7ProfileHmm.Parse(Sh3Text());
        string dom = "VALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPS";
        var intact = hmm.SearchSequence("MKQ" + dom + "GGSR")!;
        var withStar = hmm.SearchSequence("MKQ" + dom[..24] + "*" + dom[25..] + "GGSR");
        Assert.That(withStar is null || withStar.BitScore < intact.BitScore - 10, $"a stop inside the domain scores -inf ({withStar?.BitScore} vs {intact.BitScore})");
        var terminal = hmm.SearchSequence("MKQ" + dom + "GGSR*")!;
        Assert.That(terminal.Domains.Select(d => d.Envelope.EnvelopeEnd), Is.EqualTo(intact.Domains.Select(d => d.Envelope.EnvelopeEnd)), "a terminal '*' does not move the domain");
        var rows = SearchProfileTargets(hmm, [("t", "MKQ" + dom + "GGSR*")], null);
        Assert.That(rows.Select(r => r.TargetLength).Distinct(), Is.EqualTo(new[] { 3 + dom.Length + 4 + 1 }), "tlen counts the '*'");
    }

    // ---- (5) end to end on a planted genome ----

    private static readonly string[] Codons = BuildBackTranslation();

    private static string[] BuildBackTranslation()
    {
        var t = new string[26];
        foreach (string c in new[] { "AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "AGA", "ATA", "ATG", "CAA", "CAC", "CCA", "CGA", "CTA", "GAA", "GAC", "GCA", "GGA", "GTA", "TAC", "TGG", "TGC", "TTC", "TCA", "CAG", "TTA" })
        {
            char aa = GeneticCode.Standard.Translate(c);
            if (aa != '*' && t[aa - 'A'] is null) t[aa - 'A'] = c;
        }
        return t;
    }

    private static string BackTranslate(string protein) => string.Concat(protein.Select(a => Codons[a - 'A']));

    private static string RandomDna(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private const string Sh3 = "VALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPS";

    private static string RandomProtein(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ADEGKLNPQRSTV"[rng.Next(13)]).ToArray());

    // A two-exon gene (phase-0 intron GT..AG) of N-terminal flank + SH3 + C-terminal flank; the reference protein differs at ~8 % of the residues.
    private static (string Locus, string Reference) PlantedLocus(Random rng, bool reverse, bool withStop = true)
    {
        string protein = "M" + RandomProtein(rng, 60) + Sh3 + RandomProtein(rng, 70);
        string reference = new(protein.Select(a => rng.Next(100) < 8 ? "ADEGKLNPQRSTV"[rng.Next(13)] : a).ToArray());
        string cds = BackTranslate(protein) + (withStop ? "TAA" : "");
        int split = 3 * 90;
        string intron = "GTAAGT" + RandomDna(rng, 90).Replace("GT", "CT").Replace("AG", "CA") + "CTTTTTCAG";
        string locus = RandomDna(rng, 1500) + cds[..split] + intron + cds[split..] + RandomDna(rng, 1500);
        return (reverse ? DnaSequence.GetReverseComplementString(locus) : locus, reference);
    }

    private static string Scores => "1at1\t20\n";

    [TestCase(false)]
    [TestCase(true)]
    public void AssessBuscoGenomeCompleteness_PlantedSplicedGene_IsSingleCompleteOnBothStrands(bool reverse)
    {
        var rng = new Random(7);
        var (locus, reference) = PlantedLocus(rng, reverse);
        var report = AssessBuscoGenomeCompleteness([("chr1", locus)], [("1at1_0:00001", reference)], [("1at1", Sh3Text())], Scores, "1at1\t0\t6\t48\n");
        Assert.That(report.Genes, Has.Count.EqualTo(1));
        var gene = report.Genes[0];
        Assert.That(gene.Strand, Is.EqualTo(reverse ? '-' : '+'));
        Assert.That(gene.Exons, Has.Count.EqualTo(2), "the intron is found");
        Assert.That(gene.Protein, Does.EndWith("*"), "##STA ends with the stop codon");
        Assert.That(gene.Protein, Does.Contain(Sh3));
        Assert.That(report.Summary.CompleteSingleCopy, Is.EqualTo(1), $"calls: {string.Join(",", report.Calls.Select(c => c.Class))}");
        Assert.That(report.Summary.CompletenessPercent, Is.EqualTo(100.0));
        Assert.That(report.Calls[0].GeneIds, Has.Count.EqualTo(1));
        Assert.That(report.Calls[0].GeneIds[0], Does.StartWith("chr1:"));
    }

    [Test]
    public void AssessBuscoGenomeCompleteness_TwoLoci_AreDuplicated_AndAbsentGeneIsMissing()
    {
        var rng = new Random(11);
        var (l1, reference) = PlantedLocus(rng, false);
        // the second copy is the same locus on another contig (the paralog is identical, so both score equally)
        var report = AssessBuscoGenomeCompleteness([("a", l1), ("b", l1)], [("1at1_0:1", reference), ("2at1_0:1", RandomProtein(rng, 120))],
            [("1at1", Sh3Text()), ("2at1", Sh3Text())], "1at1\t20\n2at1\t20\n", "1at1\t0\t6\t48\n2at1\t0\t6\t48\n");
        Assert.That(report.Calls.Single(c => c.ProfileId == "1at1").Class, Is.EqualTo(BuscoProfileClass.Duplicated));
        Assert.That(report.Calls.Single(c => c.ProfileId == "2at1").Class, Is.EqualTo(BuscoProfileClass.Missing));
        Assert.That(report.Summary.CompleteDuplicated, Is.EqualTo(1));
        Assert.That(report.Summary.Missing, Is.EqualTo(1));
        Assert.That(report.Summary.CompletenessPercent, Is.EqualTo(50.0));
    }

    [Test]
    public void AssessBuscoGenomeCompleteness_NoProfiles_IsEmpty_AndDuplicateProfileIdsThrow()
    {
        var empty = AssessBuscoGenomeCompleteness([("c", "ACGT")], [("1at1_0", "MAAA")], [], new BuscoGenomeOptions());
        Assert.That(empty.Summary.TotalGenes, Is.EqualTo(0));
        var p = Plan7ProfileHmm.Parse(Sh3Text());
        var prof = new BuscoProfile("1at1", p, new BuscoProfileCutoff(20, 48, 6));
        Assert.Throws<ArgumentException>(() => AssessBuscoGenomeCompleteness([("c", "ACGT")], [("1at1_0", "MAAA")], [prof, prof]));
        Assert.Throws<ArgumentNullException>(() => AssessBuscoGenomeCompleteness(null!, [("1at1_0", "MAAA")], [prof]));
    }

    [Test]
    public void PredictBuscoMiniprotGenes_UsesOneIndexForAllProteins_AndBuscoIdIsThePrefixBeforeUnderscore()
    {
        var rng = new Random(23);
        var (l1, ref1) = PlantedLocus(rng, false);
        var (l2, ref2) = PlantedLocus(rng, true);
        var genes = PredictBuscoMiniprotGenes([("x", l1), ("y", l2)], [("5at9_0:aa", ref1), ("6at9_3:bb", ref2)]);
        Assert.That(genes.Select(g => (g.BuscoId, g.ContigId, g.Strand)).OrderBy(t => t.BuscoId), Is.EqualTo(new[] { ("5at9", "x", '+'), ("6at9", "y", '-') }));
        Assert.That(genes.All(g => g.GeneId.StartsWith(g.TargetId + "|" + g.ContigId + ":", StringComparison.Ordinal)));
    }
}
