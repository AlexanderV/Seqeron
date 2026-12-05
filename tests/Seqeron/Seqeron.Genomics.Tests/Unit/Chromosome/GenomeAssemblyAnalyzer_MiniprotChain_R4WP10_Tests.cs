// B10 R4-WP10 (F575): miniprot anchor chaining mp_chain (chain.c) vs tools/review/oracles/B10/miniprot_chain_oracle.py (independent Python
// transcription of chain.c / mppriv.h read as TEXT; float32 arithmetic reproduced per operation). 140 simulated multi-exon anchor sets
// with noise anchors, spliced / unspliced, block mode (bbit 8) and nucleotide mode (bbit 0).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_MiniprotChain_R4WP10_Tests
{
    [Test]
    public void ChainMiniprotAnchors_MatchesOracle_OnAllCases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("miniprot_chain_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        int n = 0, chains = 0;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var pr = r.GetProperty("params");
            var opt = new GenomeAssemblyAnalyzer.MiniprotChainOptions
            {
                MaxDistanceX = pr.GetProperty("max_dist_x").GetInt32(), MaxDistanceY = pr.GetProperty("max_dist_y").GetInt32(),
                Bandwidth = pr.GetProperty("bw").GetInt32(), MaxSkip = pr.GetProperty("max_skip").GetInt32(),
                MaxIterations = pr.GetProperty("max_iter").GetInt32(), MinCount = pr.GetProperty("min_cnt").GetInt32(),
                MinScore = pr.GetProperty("min_sc").GetInt32(), LogCoefficient = (float)pr.GetProperty("coef").GetDouble(),
                Spliced = pr.GetProperty("is_spliced").GetBoolean(), Kmer = pr.GetProperty("kmer").GetInt32(), BlockBits = pr.GetProperty("bbit").GetInt32(),
            };
            var anchors = r.GetProperty("anchors").EnumerateArray()
                .Select(x => new GenomeAssemblyAnalyzer.MiniprotAnchor(x[0].GetInt64(), x[1].GetInt32())).ToList();
            var got = GenomeAssemblyAnalyzer.ChainMiniprotAnchors(anchors, opt);
            var expChains = r.GetProperty("chains").EnumerateArray().ToList();
            var expAnchors = r.GetProperty("chain_anchors").EnumerateArray()
                .Select(x => new GenomeAssemblyAnalyzer.MiniprotAnchor(x[0].GetInt64(), x[1].GetInt32())).ToList();
            Assert.That(got.Count, Is.EqualTo(expChains.Count), $"case {n}: chain count");
            for (int i = 0; i < got.Count; i++)
            {
                Assert.That(got[i].Score, Is.EqualTo(expChains[i].GetProperty("score").GetInt32()), $"case {n} chain {i} score");
                Assert.That(got[i].Anchors.Count, Is.EqualTo(expChains[i].GetProperty("count").GetInt32()), $"case {n} chain {i} count");
            }

            Assert.That(got.SelectMany(c => c.Anchors).ToList(), Is.EqualTo(expAnchors), $"case {n}: anchors");
            chains += got.Count;
            n++;
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(100));
        Assert.That(chains, Is.GreaterThan(n));
    }

    [Test]
    public void ChainMiniprotAnchors_ColinearAnchors_FormOneChain_AndValidatesInput()
    {
        // 6 anchors on the diagonal of a 5-mer index: each step adds 3 nt per residue, score kmer then +1 per step (dq = 1)
        var a = Enumerable.Range(0, 6).Select(i => new GenomeAssemblyAnalyzer.MiniprotAnchor(100 + 3 * i, 4 + i)).ToList();
        var chains = GenomeAssemblyAnalyzer.ChainMiniprotAnchors(a);
        Assert.That(chains, Has.Count.EqualTo(1));
        Assert.That(chains[0].Anchors, Is.EqualTo(a));
        Assert.That(chains[0].Score, Is.EqualTo(5 + 5 * 1));
        Assert.Throws<ArgumentException>(() => GenomeAssemblyAnalyzer.ChainMiniprotAnchors([a[1], a[0]]));
        Assert.That(GenomeAssemblyAnalyzer.ChainMiniprotAnchors([]), Is.Empty);
    }
}
