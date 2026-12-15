// B10 R4-WP14 (F650-F653): miniprot alignment kernel (nasw-sse.c ns_global_gs16b: anchor-gap global DP with traceback bits and X-drop
// end extension) and mp_align (align.c) vs tools/review/oracles/B10/miniprot_align_oracle.py (independent numpy int16-lane transcription of the
// SSE2 code, read as TEXT). 140 kernel cases (global / 5' extension / 3' extension, splice-score tracks, random parameters) and 140 mp_align
// cases (forward and reverse strand, introns of phase 0/1/2, frameshifts, N, --spsc, io_end re-extension, window limits).

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_MiniprotAlign_R4WP14_Tests
{
    private static IEnumerable<JsonElement> Cases(string name)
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

    private static byte[] Bytes(JsonElement a) => a.EnumerateArray().Select(x => (byte)x.GetInt32()).ToArray();

    private static string CigarText(IEnumerable<uint> c) => string.Concat(c.Select(x => $"{x >> 4}{"MIDNSHP=XBFGUVE"[(int)(x & 0xf)]}"));

    private static string CigarText(JsonElement a) => string.Concat(a.EnumerateArray().Select(x => $"{x[0].GetInt32()}{x[1].GetString()}"));

    [Test]
    public void NsGlobalGs16b_MatchesOracle_OnAllCases()
    {
        int n = 0, cigars = 0, exts = 0, asserts = 0, withSs = 0, introns = 0;
        foreach (var r in Cases("miniprot_nasw_oracle.jsonl"))
        {
            var c = r.GetProperty("case");
            var e = r.GetProperty("expected");
            var o = c.GetProperty("opt");
            var sp = NsSpliceModel(o.GetProperty("sp_model").GetInt32());
            var opt = new NsOptions
            {
                Flag = c.GetProperty("flag").GetInt32(), Go = o.GetProperty("go").GetInt32(), Ge = o.GetProperty("ge").GetInt32(),
                Io = o.GetProperty("io").GetInt32(), Fs = o.GetProperty("fs").GetInt32(), XDrop = o.GetProperty("xdrop").GetInt32(),
                EndBonus = o.GetProperty("end_bonus").GetInt32(), IeCoef = (float)o.GetProperty("ie_coef").GetDouble(),
                SpNullBonus = o.GetProperty("null_bonus").GetInt32(), Sc = NsScoringMatrix(o.GetProperty("fs").GetInt32()),
                Codon = StandardCodonTable(),
            };
            for (int i = 0; i < 6; i++) opt.Sp[i] = (int)(sp[i] * 1.0f + .499f);
            var ns = Bytes(c.GetProperty("ns"));
            var aa = Bytes(c.GetProperty("aa"));
            byte[]? ss = c.GetProperty("ss").ValueKind == JsonValueKind.Null ? null : Bytes(c.GetProperty("ss"));
            if (ss is not null) withSs++;
            if (e.GetProperty("status").GetString() == "assert")
            {
                Assert.Throws<MiniprotAssertException>(() => NsGlobalGs16b(ns, ns.Length, aa, aa.Length, opt, ss ?? default, ss is not null), $"case {n}");
                asserts++; n++;
                continue;
            }
            var got = NsGlobalGs16b(ns, ns.Length, aa, aa.Length, opt, ss ?? default, ss is not null);
            Assert.That(got.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"case {n}: score");
            Assert.That(got.NtLen, Is.EqualTo(e.GetProperty("nt_len").GetInt32()), $"case {n}: nt_len");
            Assert.That(got.AaLen, Is.EqualTo(e.GetProperty("aa_len").GetInt32()), $"case {n}: aa_len");
            if (e.TryGetProperty("cigar", out var cg))
            {
                string text = CigarText(cg);
                Assert.That(CigarText(got.Cigar), Is.EqualTo(text), $"case {n}: cigar");
                cigars++;
                introns += text.Count(ch => ch is 'N' or 'U' or 'V');
            }
            else exts++;
            n++;
        }
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(cigars, Is.GreaterThan(30));
        Assert.That(exts, Is.GreaterThan(30));
        Assert.That(withSs, Is.GreaterThan(10));
        Assert.That(introns, Is.GreaterThan(5));
    }

    private static byte[] StandardCodonTable()
    {
        const string t = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLFX";
        return t.Select(ch => (byte)"ARNDCQEGHILKMFPSTWYV*X".IndexOf(ch)).ToArray();
    }

    [Test]
    public void MiniprotAlignRegion_MatchesOracle_OnAllCases() => CheckAlignOracle("miniprot_align_oracle.jsonl", false);

    /// <summary>R7-WP3 (F727): <c>--dbg-aflt</c> (<c>MP_DBG_MORE_DP</c>: no seed filter, one global DP over the region) against the same oracle with <c>more_dp</c>; 140 cases.</summary>
    [Test]
    public void MiniprotAlignRegion_DbgAflt_MatchesOracle_OnAllCases() => CheckAlignOracle("miniprot_aflt_oracle.jsonl", true);

    /// <summary>R7-WP3 (F727): the kernel and window values of <c>-S</c> (io = io_end = 10000, max_ext = max_intron = 1000) on the <c>mp_align</c> oracle; 140 cases.</summary>
    [Test]
    public void MiniprotAlignRegion_NoSplicingValues_MatchOracle_OnAllCases() => CheckAlignOracle("miniprot_nosplice_oracle.jsonl", false);

    private static void CheckAlignOracle(string file, bool moreDp)
    {
        int n = 0, ok = 0, none = 0, asserts = 0, spliced = 0, rev = 0, fs = 0, spsc = 0;
        foreach (var r in Cases(file))
        {
            var c = r.GetProperty("case");
            var e = r.GetProperty("expected");
            var o = c.GetProperty("opts");
            var contig = Bytes(c.GetProperty("contig"));
            bool isRev = c.GetProperty("rev").GetBoolean();
            string dna = new(contig.Select(x => "ACGTN"[x]).ToArray());
            var mi = BuildMiniprotIndex([("ctg", dna)]);
            IReadOnlyList<MiniprotSpliceScore>? sps = null;
            if (c.GetProperty("spsc").ValueKind != JsonValueKind.Null)
            {
                sps = c.GetProperty("spsc").EnumerateArray()
                    .Select(x => new MiniprotSpliceScore("ctg", x[0].GetInt64(), x[1].GetString()![0], x[2].GetString()![0], x[3].GetInt32())).ToList();
                spsc++;
            }
            var mo = new MiniprotMapOptions
            {
                MaxExtension = o.GetProperty("max_ext").GetInt32(), MaxIntron = o.GetProperty("max_intron").GetInt32(), IntronOpen = o.GetProperty("io").GetInt32(),
                IntronOpenEnd = o.GetProperty("io_end").GetInt32(), GapOpen = o.GetProperty("go").GetInt32(), GapExtend = o.GetProperty("ge").GetInt32(),
                FrameShift = o.GetProperty("fs").GetInt32(), XDrop = o.GetProperty("xdrop").GetInt32(), EndBonus = o.GetProperty("end_bonus").GetInt32(),
                IntronExtensionCoefficient = (float)o.GetProperty("ie_coef").GetDouble(), SpliceModel = o.GetProperty("sp_model").GetInt32(),
                Kmer2 = o.GetProperty("kmer2").GetInt32(), SpliceScores = sps, DebugAlignFilterOff = moreDp,
            };
            var settings = MiniprotAlignSettings.Create(mi, mo);
            var protein = Bytes(c.GetProperty("protein"));
            var anchors = c.GetProperty("anchors").EnumerateArray().Select(x => new MiniprotAnchor(x[0].GetInt64(), x[1].GetInt32())).ToList();
            string status = e.GetProperty("status").GetString()!;
            MiniprotAlignResult? got = null;
            bool threw = false;
            try
            {
                got = MiniprotAlignRegion(mi, settings, protein, isRev ? 1 : 0, c.GetProperty("vs").GetInt64(), c.GetProperty("ve").GetInt64(),
                    c.GetProperty("qs").GetInt32(), c.GetProperty("qe").GetInt32(), anchors, c.GetProperty("extl0").GetInt32(), c.GetProperty("extr0").GetInt32());
            }
            catch (MiniprotAssertException) { threw = true; }
            if (status == "assert") { Assert.That(threw, $"case {n}: assert"); asserts++; n++; continue; }
            Assert.That(threw, Is.False, $"case {n}: unexpected assert");
            if (status == "none") { Assert.That(got, Is.Null, $"case {n}: none"); none++; n++; continue; }
            Assert.That(got, Is.Not.Null, $"case {n}: result");
            Assert.That(got!.Vs, Is.EqualTo(e.GetProperty("vs").GetInt64()), $"case {n}: vs");
            Assert.That(got.Ve, Is.EqualTo(e.GetProperty("ve").GetInt64()), $"case {n}: ve");
            Assert.That(got.Qs, Is.EqualTo(e.GetProperty("qs").GetInt32()), $"case {n}: qs");
            Assert.That(got.Qe, Is.EqualTo(e.GetProperty("qe").GetInt32()), $"case {n}: qe");
            Assert.That(got.DpScore, Is.EqualTo(e.GetProperty("dp_score").GetInt32()), $"case {n}: dp_score");
            Assert.That(got.DpMax, Is.EqualTo(e.GetProperty("dp_max").GetInt32()), $"case {n}: dp_max");
            Assert.That(got.NIden, Is.EqualTo(e.GetProperty("n_iden").GetInt32()), $"case {n}: n_iden");
            Assert.That(got.NPlus, Is.EqualTo(e.GetProperty("n_plus").GetInt32()), $"case {n}: n_plus");
            Assert.That(got.NFs, Is.EqualTo(e.GetProperty("n_fs").GetInt32()), $"case {n}: n_fs");
            Assert.That(got.NStop, Is.EqualTo(e.GetProperty("n_stop").GetInt32()), $"case {n}: n_stop");
            Assert.That(got.Blen, Is.EqualTo(e.GetProperty("blen").GetInt32()), $"case {n}: blen");
            Assert.That(got.DistStop, Is.EqualTo(e.GetProperty("dist_stop").GetInt32()), $"case {n}: dist_stop");
            Assert.That(got.DistStart, Is.EqualTo(e.GetProperty("dist_start").GetInt32()), $"case {n}: dist_start");
            Assert.That(got.NExon, Is.EqualTo(e.GetProperty("n_exon").GetInt32()), $"case {n}: n_exon");
            Assert.That(CigarText(got.Cigar), Is.EqualTo(CigarText(e.GetProperty("cigar"))), $"case {n}: cigar");
            var feats = e.GetProperty("feats").EnumerateArray().ToList();
            Assert.That(got.Exons, Has.Count.EqualTo(feats.Count), $"case {n}: features");
            for (int i = 0; i < feats.Count; i++)
            {
                var f = feats[i];
                Assert.That(new[] { got.Exons[i].Vs, got.Exons[i].Ve, got.Exons[i].Qs, got.Exons[i].Qe, got.Exons[i].NStop, got.Exons[i].NIden, got.Exons[i].Score },
                    Is.EqualTo(f.EnumerateArray().Select(x => x.GetInt64()).ToArray()), $"case {n}: feature {i}");
            }
            // the intron lies between the end of an exon and the start of the next one (oracle feature coordinates)
            Assert.That(got.Introns, Has.Count.EqualTo(feats.Count - 1), $"case {n}: introns");
            for (int i = 0; i + 1 < feats.Count; i++)
                Assert.That((got.Introns[i].Start, got.Introns[i].End), Is.EqualTo((feats[i][1].GetInt64(), feats[i + 1][0].GetInt64() - 1)), $"case {n}: intron {i}");
            ok++; n++;
            if (got.NExon > 1) spliced++;
            if (isRev) rev++;
            if (got.NFs > 0) fs++;
        }
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(ok, Is.GreaterThan(80));
        Assert.That(spliced, Is.GreaterThan(file.Contains("nosplice") ? -1 : 10));
        Assert.That(rev, Is.GreaterThan(15));
        Assert.That(fs, Is.GreaterThan(5));
        Assert.That(spsc, Is.GreaterThan(15));
        Assert.That(none + asserts, Is.LessThan(n / 3));
        if (moreDp) Assert.That(none, Is.Zero, "--dbg-aflt never filters every seed");
    }

    /// <summary>R7-WP3 (F727): <c>-S</c> of main.c: <c>flag |= MP_F_NO_SPLICE, bw = max_intron = max_ext = 1000, io = io_end = 10000</c>; later options win.</summary>
    [Test]
    public void MiniprotMapOptions_NoSplicing_AppliesTheValuesOfDashS()
    {
        var o = MiniprotMapOptions.NoSplicing();
        Assert.That((o.Spliced, o.MaxIntron, o.MaxExtension, o.IntronOpen, o.IntronOpenEnd), Is.EqualTo((false, 1000, 1000, 10000, 10000)));
        Assert.That(o.KeepIntronOpen, Is.True);
        Assert.That(MiniprotMapOptions.NoSplicing(new MiniprotMapOptions { Kmer2 = 4, MinChainCount = 5 }) with { MaxIntron = 5000 },
            Is.EqualTo(o with { Kmer2 = 4, MinChainCount = 5, MaxIntron = 5000 }));
        Assert.That(new MiniprotMapOptions().Spliced, Is.True);
    }

    [Test]
    public void NsFixTinyUV_ConvertsShortPhaseIntronsToFrameshiftMatches()
    {
        // ns_fix_tiny_UV: "3828V1U" (a phase-2 intron of 1 and a phase-1 intron of ... < 3 nt) would overlap the exons
        var c = new List<uint> { 3828u << 4 | NsCigarM, 1u << 4 | NsCigarV, 2u << 4 | NsCigarU, 40u << 4 | NsCigarV, 5u << 4 | NsCigarN };
        NsFixTinyUV(c);
        Assert.That(CigarText(c), Is.EqualTo("3828M1G2G40V5N"));
    }

    [Test]
    public void MiniprotFilterSeedFlags_KeepsTightBlocksTrimmed()
    {
        // 12 anchors every 3 nt / 1 residue (query 10..21), kmer2 5, trim_back 6 (hand-computed from mp_filter_seed): the tail trim stops at the anchor
        // whose query is 6 before the last (index 5, query 15); the head trim skips anchors until query + 1 - (10 + 1 - 5) >= 6, i.e. query >= 11 (index 1)
        var a = Enumerable.Range(0, 12).Select(i => new MiniprotAnchor(100 + 3 * i, 10 + i)).ToList();
        var f = MiniprotFilterSeedFlags(a, 6, 3, 5, 6);
        Assert.That(Enumerable.Range(0, 12).Where(i => f[i]).ToArray(), Is.EqualTo(new[] { 1, 2, 3, 4, 5 }));
        // a single far-away anchor is not a block (min_cnt 3)
        var g = MiniprotFilterSeedFlags([new(100, 10), new(5000, 400), new(9000, 800)], 6, 3, 5, 6);
        Assert.That(g, Has.None.True);
    }

    [Test]
    public void NsGlobalGs16b_UndefinedInputs_ReportTheBinarysAbort()
    {
        // al = 0 divides by slen = 0 in the C code, nl < 3 gives an extension without a best row (assert(j < al)): both are aborts of the binary
        var opt = new NsOptions { Flag = NsFlagExtLeft, Sc = NsScoringMatrix(23), Codon = StandardCodonTable() };
        Assert.Throws<MiniprotAssertException>(() => NsGlobalGs16b(new byte[] { 0, 1, 2, 3 }, 4, [], 0, opt, default, false));
        Assert.Throws<MiniprotAssertException>(() => NsGlobalGs16b(new byte[] { 0, 1 }, 2, new byte[] { 3, 4, 5 }, 3, opt, default, false));
    }

    [Test]
    public void NsScoringMatrix_StopRowAndColumnScoreMinusFrameshift()
    {
        var m = NsScoringMatrix(23);
        Assert.That(m[20 * 22 + 0], Is.EqualTo(-23));
        Assert.That(m[5 * 22 + 20], Is.EqualTo(-23));
        Assert.That(m[20 * 22 + 20], Is.EqualTo(1)); // BLOSUM62 */* kept
        Assert.That(m[0], Is.EqualTo(4));
    }

    [Test]
    public void NsGlobalGs16b_PerfectGene_GivesUngappedMatchScore()
    {
        // 12 residues, exact codons: global score = sum of BLOSUM62 diagonal (M..) and one M run
        string prot = "MKTAYIAKQRQI";
        string codons = "ATGAAAACCGCCTACATCGCCAAACAGCGCCAGATC";
        byte[] aa = prot.Select(ch => (byte)"ARNDCQEGHILKMFPSTWYV*X".IndexOf(ch)).ToArray();
        byte[] nt = codons.Select(ch => (byte)"ACGT".IndexOf(ch)).ToArray();
        var opt = new NsOptions { Flag = NsFlagCigar, Sc = NsScoringMatrix(23), Codon = StandardCodonTable() };
        var sp = NsSpliceModel(1);
        for (int i = 0; i < 6; i++) opt.Sp[i] = sp[i];
        var r = NsGlobalGs16b(nt, nt.Length, aa, aa.Length, opt, default, false);
        int diag = prot.Sum(ch => NsScoringMatrix(23)["ARNDCQEGHILKMFPSTWYV*X".IndexOf(ch) * 23]);
        Assert.That(CigarText(r.Cigar), Is.EqualTo("12M"));
        Assert.That(r.Score, Is.EqualTo(diag));
    }

    private static (string Protein, string Contig) PlantedGene(int seed)
    {
        var rng = new Random(seed);
        string aaLetters = "ACDEFGHIKLMNPQRSTVWY";
        string protein = "M" + new string(Enumerable.Range(0, 119).Select(_ => aaLetters[rng.Next(20)]).ToArray());
        var table = new Dictionary<char, string>();
        foreach (string c in Enumerable.Range(0, 64).Select(i => new string(["ACGT"[i >> 4], "ACGT"[(i >> 2) & 3], "ACGT"[i & 3]])))
            table.TryAdd(GeneticCode.Standard.Translate(c), c);
        string cds = string.Concat(protein.Select(a => table[a]));
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string intron1 = "GT" + Rand(60) + "AG", intron2 = "GT" + Rand(80) + "AG";
        // phase-0 intron after codon 40 and phase-1 intron inside codon 85 (after its first base)
        string gene = cds[..120] + intron1 + cds[120..256] + intron2 + cds[256..];
        return (protein, Rand(500) + gene + Rand(500));
    }

    [Test]
    public void FindMiniprotSplicedHits_ThreeExonGene_UsesMpAlign_AndReportsDpMax()
    {
        var (protein, contig) = PlantedGene(11);
        var opts = new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 };
        var map = new MiniprotMapOptions { MaxIntron = 3000, Kmer2 = 4 };
        var hits = FindSplicedProteinHits(protein, [("chr", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts, miniprotMap: map);
        Assert.That(hits, Has.Count.EqualTo(1));
        var h = hits[0];
        Assert.That(h.Exons, Has.Count.EqualTo(3));
        Assert.That(h.Introns, Is.EqualTo(new[] { "GT-AG", "GT-AG" }));
        Assert.That(h.Hit.MarkerStart, Is.EqualTo(0));
        Assert.That(h.Hit.MarkerEnd, Is.EqualTo(protein.Length - 1));
        // dp_max carries no intron or splice terms, dp_score pays two intron opens (29 each) plus the splice-signal penalties
        Assert.That(h.DpMax, Is.GreaterThan(h.Score));
        Assert.That(h.DpMax - h.Score, Is.InRange(2 * 29, 2 * 29 + 2 * 40));
        Assert.That(h.StopCodons, Is.EqualTo(0));
        // external splice scores (--spsc) raise the intron open by 10 (mp_set_spsc) unless -J / --J2 are given
        var withScores = new MiniprotMapOptions
        {
            MaxIntron = 3000, Kmer2 = 4,
            SpliceScores = [new MiniprotSpliceScore("chr", 5, '+', 'D', 3)],
        };
        var h2 = FindSplicedProteinHits(protein, [("chr", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts, miniprotMap: withScores);
        Assert.That(h2, Has.Count.EqualTo(1));
        Assert.That(h2[0].Exons.Select(e => (e.Start, e.End)), Is.EqualTo(h.Exons.Select(e => (e.Start, e.End))));
        Assert.That(h2[0].DpMax, Is.EqualTo(h.DpMax));
    }

    [Test]
    public void MiniprotMapOptions_InvalidKernelOptions_AreRejected()
    {
        var (protein, contig) = PlantedGene(3);
        var opts = new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 };
        Assert.Throws<ArgumentException>(() => FindSplicedProteinHits(protein, [("c", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts,
            miniprotMap: new MiniprotMapOptions { FrameShift = 200 }));
        Assert.Throws<ArgumentException>(() => FindSplicedProteinHits(protein, [("c", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts,
            miniprotMap: new MiniprotMapOptions { SpliceModel = 3 }));
        Assert.Throws<ArgumentException>(() => FindSplicedProteinHits(protein, [("c", contig)], search: SplicedSearch.Miniprot, miniprotIndex: opts,
            miniprotMap: new MiniprotMapOptions { GapOpen = -1 }));
    }
}
