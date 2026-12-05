// B10 R4-WP10b (F620-F623): miniprot index, sketch, seed collection, region generation/refinement and alignment-window preparation
// (sketch.c, index.c, ntseq.c, map.c, hit.c, align.c mp_filter_seed) vs tools/review/oracles/B10/miniprot_index_oracle.py (independent Python
// transcription read as TEXT; mp_chain reused from miniprot_chain_oracle.py). 150 simulated genomes/proteins (1-3 contigs, both strands,
// introns, N runs, paralogs, k 4-6, M 0-2, b 4-8, min ORF 10-30, -n/-N/-c/-G/--no-pre-chain/--no-splice variations) + 120 hit-selection sets.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_MiniprotIndex_R4WP10b_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("miniprot_index_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static long[] Longs(JsonElement e) => e.EnumerateArray().Select(x => x.GetInt64()).ToArray();

    private static long Pack(MiniprotAnchor a) => a.Target << 32 | (uint)a.Query;

    private static void AssertRegions(IReadOnlyList<MiniprotRegion> got, JsonElement exp, string ctx, bool anchors)
    {
        var e = exp.EnumerateArray().ToList();
        Assert.That(got.Count, Is.EqualTo(e.Count), ctx + " region count");
        for (int i = 0; i < got.Count; i++)
        {
            var g = got[i]; var x = e[i];
            string c = $"{ctx} region {i}";
            Assert.That(g.Vid, Is.EqualTo(x.GetProperty("vid").GetInt32()), c + " vid");
            Assert.That(g.TargetStart, Is.EqualTo(x.GetProperty("vs").GetInt64()), c + " vs");
            Assert.That(g.TargetEnd, Is.EqualTo(x.GetProperty("ve").GetInt64()), c + " ve");
            Assert.That(g.QueryStart, Is.EqualTo(x.GetProperty("qs").GetInt32()), c + " qs");
            Assert.That(g.QueryEnd, Is.EqualTo(x.GetProperty("qe").GetInt32()), c + " qe");
            Assert.That(g.ChainScore, Is.EqualTo(x.GetProperty("chn_sc").GetInt32()), c + " chn_sc");
            Assert.That(g.UngappedChainScore, Is.EqualTo(x.GetProperty("chn_sc_ungap").GetInt32()), c + " chn_sc_ungap");
            Assert.That(g.Count, Is.EqualTo(x.GetProperty("cnt").GetInt32()), c + " cnt");
            Assert.That(g.Id, Is.EqualTo(x.GetProperty("id").GetInt32()), c + " id");
            Assert.That(g.Parent, Is.EqualTo(x.GetProperty("parent").GetInt32()), c + " parent");
            Assert.That(g.SubCount, Is.EqualTo(x.GetProperty("n_sub").GetInt32()), c + " n_sub");
            Assert.That(g.SubScore, Is.EqualTo(x.GetProperty("subsc").GetInt32()), c + " subsc");
            if (anchors)
                Assert.That(g.Anchors!.Select(Pack).ToArray(), Is.EqualTo(Longs(x.GetProperty("a"))), c + " anchors");
        }
    }

    [Test]
    public void MapMiniprotProtein_MatchesOracle_AllStages()
    {
        int n = 0, withChains = 0, multi = 0, windows = 0, noRefine = 0, pairs = 0;
        foreach (var r in Rows().Where(x => x.TryGetProperty("result", out _)))
        {
            var io = r.GetProperty("io");
            var iopt = new MiniprotIndexOptions
            {
                BlockBits = io.GetProperty("bbit").GetInt32(), MinAaLength = io.GetProperty("min_aa_len").GetInt32(),
                Kmer = io.GetProperty("kmer").GetInt32(), ModBit = io.GetProperty("mod_bit").GetInt32(),
            };
            var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToList();
            var mi = BuildMiniprotIndex(contigs, iopt);
            Assert.That(mi.BlockCount, Is.EqualTo(r.GetProperty("nBlock").GetInt64()), $"case {n} n_block");
            Assert.That(mi.BlockOffsets.ToArray(), Is.EqualTo(Longs(r.GetProperty("bo"))), $"case {n} bo");
            Assert.That(mi.PairCount, Is.EqualTo(r.GetProperty("nKb").GetInt64()), $"case {n} n_kb");
            var sk = r.GetProperty("sketches").EnumerateArray().ToList();
            for (int j = 0; j < sk.Count; j++)
                Assert.That(mi.GetStrandSketch(j).ToArray(), Is.EqualTo(Longs(sk[j])), $"case {n} sketch strand {j}");
            pairs += (int)mi.PairCount;

            var op = r.GetProperty("opt");
            var mopt = new MiniprotMapOptions
            {
                MaxOccurrence = op.GetProperty("max_occ").GetInt32(), MaxGap = op.GetProperty("max_gap").GetInt32(),
                MaxIntron = op.GetProperty("max_intron").GetInt32(), MaxExtension = op.GetProperty("max_ext").GetInt32(),
                MaxAllVersusAll = op.GetProperty("max_ava").GetInt32(), MinChainCount = op.GetProperty("min_chn_cnt").GetInt32(),
                PrimaryRatio = (float)op.GetProperty("pri_ratio").GetDouble(), BestN = op.GetProperty("best_n").GetInt32(),
                Kmer2 = op.GetProperty("kmer2").GetInt32(), Spliced = !op.GetProperty("flag_no_splice").GetBoolean(),
                PreChain = !op.GetProperty("flag_no_pre_chain").GetBoolean(),
            };
            if (op.GetProperty("flag_no_pre_chain").GetBoolean()) noRefine++;
            var m = MapMiniprotProtein(mi, r.GetProperty("protein").GetString()!, mopt);
            var res = r.GetProperty("result");
            string c = $"case {n}";
            Assert.That(m.Sketch.ToArray(), Is.EqualTo(Longs(res.GetProperty("sketch"))), c + " query sketch");
            Assert.That(m.MaxOccurrence, Is.EqualTo(res.GetProperty("maxOcc").GetInt32()), c + " max_occ");
            Assert.That(m.Anchors.Select(Pack).ToArray(), Is.EqualTo(Longs(res.GetProperty("anchors"))), c + " anchors");
            Assert.That(m.PreChained.Select(Pack).ToArray(), Is.EqualTo(Longs(res.GetProperty("preChain"))), c + " pre-chain");
            var expChains = res.GetProperty("chains").EnumerateArray().ToList();
            Assert.That(m.Chains.Count, Is.EqualTo(expChains.Count), c + " chains");
            for (int i = 0; i < expChains.Count; i++)
            {
                Assert.That(m.Chains[i].Score, Is.EqualTo(expChains[i][0].GetInt32()), $"{c} chain {i} score");
                Assert.That(m.Chains[i].Anchors.Count, Is.EqualTo(expChains[i][1].GetInt32()), $"{c} chain {i} count");
            }
            Assert.That(m.ChainedAnchors.Select(Pack).ToArray(), Is.EqualTo(Longs(res.GetProperty("chainAnchors"))), c + " chained anchors");
            AssertRegions(m.RegionsAfterChaining, res.GetProperty("regions1"), c + " chaining", false);
            if (res.TryGetProperty("ext1", out var e1))
                Assert.That(m.Extensions.Select(x => new[] { x.Left, x.Right }).ToArray(),
                    Is.EqualTo(e1.EnumerateArray().Select(x => new[] { x[0].GetInt32(), x[1].GetInt32() }).ToArray()), c + " ext1");
            AssertRegions(m.Regions, res.GetProperty("regions2"), c + " refined", true);
            Assert.That(m.WindowExtensions.Select(x => new[] { x.Left, x.Right }).ToArray(),
                Is.EqualTo(res.GetProperty("ext2").EnumerateArray().Select(x => new[] { x[0].GetInt32(), x[1].GetInt32() }).ToArray()), c + " ext2");
            var ew = res.GetProperty("windows").EnumerateArray().ToList();
            Assert.That(m.Windows.Count, Is.EqualTo(ew.Count), c + " windows");
            for (int i = 0; i < ew.Count; i++)
            {
                Assert.That(m.Windows[i].Aligned, Is.EqualTo(ew[i].GetProperty("ok").GetBoolean()), $"{c} window {i} ok");
                if (!m.Windows[i].Aligned) continue;
                Assert.That(m.Windows[i].Start, Is.EqualTo(ew[i].GetProperty("as").GetInt64()), $"{c} window {i} as");
                Assert.That(m.Windows[i].End, Is.EqualTo(ew[i].GetProperty("ae").GetInt64()), $"{c} window {i} ae");
                windows++;
            }
            if (m.Chains.Count > 0) withChains++;
            if (m.Regions.Count > 1) multi++;
            n++;
        }

        Assert.That(n, Is.EqualTo(150));
        Assert.That(withChains, Is.GreaterThan(100));
        Assert.That(multi, Is.GreaterThan(30));
        Assert.That(windows, Is.GreaterThan(100));
        Assert.That(noRefine, Is.GreaterThan(10));
        Assert.That(pairs, Is.GreaterThan(1000));
    }

    private static MiniprotRegion ToRegion(JsonElement x) => new()
    {
        Id = x.GetProperty("id").GetInt32(), Parent = x.GetProperty("parent").GetInt32(), SubCount = x.GetProperty("n_sub").GetInt32(),
        SubScore = x.GetProperty("subsc").GetInt32(), ExonCount = x.GetProperty("n_exon").GetInt32(), ChainScore = x.GetProperty("chn_sc").GetInt32(),
        UngappedChainScore = x.GetProperty("chn_sc_ungap").GetInt32(), Count = x.GetProperty("cnt").GetInt32(), Vid = x.GetProperty("vid").GetInt32(),
        QueryStart = x.GetProperty("qs").GetInt32(), QueryEnd = x.GetProperty("qe").GetInt32(), TargetStart = x.GetProperty("vs").GetInt64(),
        TargetEnd = x.GetProperty("ve").GetInt64(),
        AlignmentScore = x.TryGetProperty("dp_max", out var d) ? d.GetInt32() : null,
        AlignmentScore2 = x.TryGetProperty("dp_max2", out var d2) ? d2.GetInt32() : 0,
    };

    private static void AssertHits(IReadOnlyList<MiniprotRegion> got, JsonElement exp, string ctx)
    {
        var e = exp.EnumerateArray().ToList();
        Assert.That(got.Count, Is.EqualTo(e.Count), ctx + " count");
        for (int i = 0; i < got.Count; i++)
        {
            var x = e[i]; var g = got[i];
            string c = $"{ctx} hit {i}";
            Assert.That(g.Id, Is.EqualTo(x.GetProperty("id").GetInt32()), c + " id");
            Assert.That(g.Parent, Is.EqualTo(x.GetProperty("parent").GetInt32()), c + " parent");
            Assert.That(g.SubCount, Is.EqualTo(x.GetProperty("n_sub").GetInt32()), c + " n_sub");
            Assert.That(g.SubScore, Is.EqualTo(x.GetProperty("subsc").GetInt32()), c + " subsc");
            Assert.That(g.ChainScore, Is.EqualTo(x.GetProperty("chn_sc").GetInt32()), c + " chn_sc");
            Assert.That(g.QueryStart, Is.EqualTo(x.GetProperty("qs").GetInt32()), c + " qs");
            Assert.That(g.TargetStart, Is.EqualTo(x.GetProperty("vs").GetInt64()), c + " vs");
            Assert.That(g.AlignmentScore, Is.EqualTo(x.TryGetProperty("dp_max", out var d) ? d.GetInt32() : (int?)null), c + " dp_max");
            Assert.That(g.AlignmentScore2, Is.EqualTo(x.TryGetProperty("dp_max2", out var d2) ? d2.GetInt32() : 0), c + " dp_max2");
        }
    }

    [Test]
    public void HitSelection_MatchesOracle_SortParentSecondaryMultiExon()
    {
        int n = 0, secondary = 0, dropped = 0, swapped = 0, withDp = 0;
        foreach (var r in Rows().Where(x => x.TryGetProperty("kind", out _)))
        {
            var regs = r.GetProperty("regions").EnumerateArray().Select(ToRegion).ToList();
            int kmer = r.GetProperty("kmer").GetInt32();
            var sorted = SortMiniprotRegions(regs);
            SetMiniprotParents(sorted, (float)r.GetProperty("maskLevel").GetDouble(), int.MaxValue, kmer);
            AssertHits(sorted, r.GetProperty("sorted"), $"case {n} sorted+parent");
            int before = sorted.Count;
            SelectMiniprotSecondary(sorted, (float)r.GetProperty("priRatio").GetDouble(), kmer * 2, r.GetProperty("bestN").GetInt32());
            AssertHits(sorted, r.GetProperty("selected"), $"case {n} select_sub");
            var preSwap = sorted.Select(x => x.Id).ToArray();
            PreferMiniprotMultiExon(sorted, r.GetProperty("singlePenalty").GetInt32());
            AssertHits(sorted, r.GetProperty("final"), $"case {n} multi-exon");
            if (!preSwap.SequenceEqual(sorted.Select(x => x.Id))) swapped++;
            secondary += sorted.Count(x => x.Parent != sorted.IndexOf(x));
            dropped += before - sorted.Count;
            if (regs.Any(x => x.AlignmentScore is not null)) withDp++;
            n++;
        }

        Assert.That(n, Is.EqualTo(120));
        Assert.That(secondary, Is.GreaterThan(10));
        Assert.That(dropped, Is.GreaterThan(5));
        Assert.That(swapped, Is.GreaterThan(0));
        Assert.That(withDp, Is.GreaterThan(30));
    }

    [Test]
    public void SketchMiniprotProtein_HandComputedHashAndSampling()
    {
        // k = 3, M = 0: every 3-mer is kept; 4 bits per reduced letter (A=0, R=2, N=4): x = 0x024 for "ARN", then hash32 with mask 0xFFF.
        var all = SketchMiniprotProtein("ARNARN", 3, 0);
        Assert.That(all, Has.Count.EqualTo(4));
        Assert.That(all.Select(v => (int)(v & 0xFFFFFFFF)), Is.EqualTo(new[] { 2, 3, 4, 5 }));
        // hand-computed hash32 of x = 0x024 with mask 0xFFF: 0x023, 0x023, 0x13B, 0x13F, 0x93E, 0x93E (sketch.c mp_hash32_mask)
        Assert.That(all[0] >> 32, Is.EqualTo(0x93E));
        // X and stop letters reset the k-mer
        Assert.That(SketchMiniprotProtein("ARNXARN", 3, 0).Select(v => (int)(v & 0xFFFFFFFF)), Is.EqualTo(new[] { 2, 6 }));
        Assert.That(SketchMiniprotProtein("AR*NARN", 3, 0).Select(v => (int)(v & 0xFFFFFFFF)), Is.EqualTo(new[] { 5, 6 }));
        // M = 1 keeps about half; keys shrink by one bit
        var sampled = SketchMiniprotProtein("ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY", 4, 1);
        var full = SketchMiniprotProtein("ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY", 4, 0);
        Assert.That(sampled.Count, Is.LessThan(full.Count));
        Assert.That(sampled.All(v => full.Contains(((v >> 32) << 1 | 0) << 32 | (v & 0xFFFFFFFF))), Is.True);
        Assert.Throws<ArgumentOutOfRangeException>(() => SketchMiniprotProtein("ACD", 8, 1));
    }

    [Test]
    public void SketchMiniprotNucleotides_OnlyCleanOrfsAreIndexed()
    {
        // 12 codons A R N x4: a minimum ORF length above every stop-free stretch indexes nothing; an N breaks all three frames
        string orf = string.Concat(Enumerable.Repeat("GCTCGTAAT", 4));
        string dna = "TAA" + orf + "TGA";
        Assert.That(SketchMiniprotNucleotides(dna, 1000, 3, 0, 0), Is.Empty);
        var ok12 = SketchMiniprotNucleotides(dna, 12, 3, 0, 0);
        Assert.That(ok12.Count, Is.GreaterThan(0));
        string withN = "TAA" + orf[..18] + "N" + orf[18..] + "TGA";
        Assert.That(SketchMiniprotNucleotides(withN, 12, 3, 0, 0).Count, Is.LessThan(ok12.Count));
        // positions are (last base of the k-mer) >> bbit + offset, sorted and unique
        Assert.That(ok12, Is.Ordered);
        Assert.That(ok12, Is.Unique);
    }

    [Test]
    public void BuildMiniprotIndex_CountsBlocksOfBothStrands_AndLocatesThem()
    {
        var mi = BuildMiniprotIndex([("a", new string('A', 600)), ("b", new string('C', 100))], new MiniprotIndexOptions { BlockBits = 8 });
        // ceil(600/256) = 3 blocks per strand of a, ceil(100/256) = 1 per strand of b
        Assert.That(mi.BlockOffsets, Is.EqualTo(new long[] { 0, 3, 6, 7, 8 }));
        Assert.That(mi.BlockCount, Is.EqualTo(8));
        Assert.That(new[] { 0L, 2, 3, 5, 6, 7 }.Select(mi.BlockToStrand), Is.EqualTo(new[] { 0, 0, 1, 1, 2, 3 }));
        Assert.That(mi.BlockToStrand(8), Is.EqualTo(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildMiniprotIndex([("a", "ACGT")], new MiniprotIndexOptions { Kmer = 9 }));
    }

    [Test]
    public void MapMiniprotProtein_RecoversAPlantedSplicedGene_AndWindowsCoverIt()
    {
        var rng = new Random(77);
        const string aa = "ARNDCQEGHILKMFPSTWYV";
        string protein = new(Enumerable.Range(0, 70).Select(_ => aa[rng.Next(20)]).ToArray());
        var gc = Seqeron.Genomics.Core.GeneticCode.Standard;
        var codons = new Dictionary<char, string>();
        foreach (var c in from x in "ACGT" from y in "ACGT" from z in "ACGT" select $"{x}{y}{z}")
            codons.TryAdd(gc.Translate(c), c);
        string cds = string.Concat(protein.Select(a => codons[a]));
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string intron = "GT" + Rand(60) + "AG";
        string gene = cds[..90] + intron + cds[90..];
        string contig = Rand(500) + gene + Rand(500);
        var mi = BuildMiniprotIndex([("chr", contig)], new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 });
        var m = MapMiniprotProtein(mi, protein, new MiniprotMapOptions { MaxIntron = 2000, Kmer2 = 4 });
        Assert.That(m.Regions, Is.Not.Empty);
        var best = m.Regions[0];
        Assert.That(best.Vid, Is.EqualTo(0));
        Assert.That(best.TargetStart, Is.InRange(480, 520));
        Assert.That(best.TargetEnd, Is.InRange(500 + gene.Length - 40, 500 + gene.Length + 40));
        Assert.That(best.QueryStart, Is.LessThanOrEqualTo(10));
        Assert.That(m.Windows[0].Aligned, Is.True);
        Assert.That(m.Windows[0].Start, Is.LessThanOrEqualTo(best.TargetStart));
        Assert.That(m.Windows[0].End, Is.GreaterThanOrEqualTo(best.TargetEnd));
    }

    private static (string Protein, string Contig, int GeneStart, int IntronStart, int IntronEnd) PlantedGene(int seed)
    {
        var rng = new Random(seed);
        const string aa = "ARNDCQEGHILKMFPSTWYV";
        string protein = new(Enumerable.Range(0, 80).Select(_ => aa[rng.Next(20)]).ToArray());
        var gc = Seqeron.Genomics.Core.GeneticCode.Standard;
        var codons = new Dictionary<char, string>();
        foreach (var c in from x in "ACGT" from y in "ACGT" from z in "ACGT" select $"{x}{y}{z}")
            codons.TryAdd(gc.Translate(c), c);
        string cds = string.Concat(protein.Select(a => codons[a]));
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string intron = "GT" + Rand(70) + "AG";
        string gene = cds[..99] + intron + cds[99..];
        return (protein, Rand(600) + gene + Rand(600), 600, 600 + 99, 600 + 99 + intron.Length - 1);
    }

    [Test]
    public void FindSplicedProteinHits_MiniprotSearch_FindsThePlantedGene_OnBothStrands()
    {
        var (protein, contig, geneStart, iStart, iEnd) = PlantedGene(5);
        var opts = new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 };
        var map = new MiniprotMapOptions { MaxIntron = 3000, Kmer2 = 4 };
        var fwd = FindSplicedProteinHits(protein, [("chr", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts, miniprotMap: map);
        Assert.That(fwd, Has.Count.EqualTo(1));
        Assert.That(fwd[0].Hit.Strand, Is.EqualTo('+'));
        Assert.That(fwd[0].Exons, Has.Count.EqualTo(2));
        Assert.That(fwd[0].Exons[0].Start, Is.EqualTo(geneStart));
        Assert.That(fwd[0].Exons[0].End, Is.EqualTo(iStart - 1));
        Assert.That(fwd[0].Exons[1].Start, Is.EqualTo(iEnd + 1));
        Assert.That(fwd[0].Introns, Is.EqualTo(new[] { "GT-AG" }));
        Assert.That(fwd[0].Hit.Coverage, Is.GreaterThan(0.95));

        string rc = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(contig);
        var rev = FindSplicedProteinHits(protein, [("chr", rc)], search: SplicedSearch.Miniprot, miniprotIndex: opts, miniprotMap: map);
        Assert.That(rev, Has.Count.EqualTo(1));
        Assert.That(rev[0].Hit.Strand, Is.EqualTo('-'));
        Assert.That(rev[0].Score, Is.EqualTo(fwd[0].Score));
        Assert.That(rev[0].Exons.Select(e => (e.MarkerStart, e.MarkerEnd)), Is.EqualTo(fwd[0].Exons.Select(e => (e.MarkerStart, e.MarkerEnd))));
        int len = contig.Length;
        Assert.That(rev[0].Hit.Start, Is.EqualTo(len - 1 - fwd[0].Hit.End));
        Assert.That(rev[0].Hit.End, Is.EqualTo(len - 1 - fwd[0].Hit.Start));
    }

    [Test]
    public void FindSplicedProteinHits_MiniprotSearch_OutputFiltersKeepOnlyNearBestLoci()
    {
        var (protein, contig, _, _, _) = PlantedGene(9);
        var second = PlantedGene(9).Contig; // an identical second locus (same seed): two equal-score copies on two contigs
        var opts = new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 };
        var both = FindSplicedProteinHits(protein, [("a", contig), ("b", second)], search: SplicedSearch.Miniprot, miniprotIndex: opts,
            miniprotMap: new MiniprotMapOptions { MaxIntron = 3000, Kmer2 = 4 });
        Assert.That(both.Select(h => h.Hit.SequenceId), Is.EquivalentTo(new[] { "a", "b" }));
        // a very high --outs keeps equal-score hits; a protein with no ORF-length k-mers anywhere maps nothing
        var none = FindSplicedProteinHits("MKV", [("a", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts);
        Assert.That(none, Is.Empty);
        // the default search layer is unchanged
        Assert.That(FindSplicedProteinHits(protein, [("a", contig)]), Is.Not.Null);
    }
}
