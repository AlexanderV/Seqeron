// ASSEMBLY-SCAFFOLD-001 R16-WP8 (A23-8) — SSPACE-Basic 2.1.1 real-binary parity of the link counting and scaffolding.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R16-WP8); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/sspace_real_oracle.py (apt sspace 2.1.1+dfsg-7 with apt bowtie 1.3.1; TestData/Assembly/sspace_real_oracle.jsonl.gz).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SspaceReal_Tests
{
    private static string Rc(string s)
    {
        const string from = "ACGTNacgtn", to = "TGCANtgcan";
        return new string(s.Reverse().Select(c => to[from.IndexOf(c)]).ToArray());
    }

    private static string Canonical(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private sealed record Case(List<string> Contigs, List<(string, string)> Pairs, double Insert, double Error, LibraryOrientation Orientation, int ReadLength, JsonElement Row);

    private static Case Load(JsonElement row)
    {
        string g = row.GetProperty("genome").GetString()!;
        int rl = row.GetProperty("readLength").GetInt32();
        var orientation = Enum.Parse<LibraryOrientation>(row.GetProperty("orientation").GetString()!);
        var contigs = row.GetProperty("contigs").EnumerateArray()
            .Select(c => { string s = g[c[0].GetInt32()..c[1].GetInt32()]; return c[2].GetInt32() == 1 ? Rc(s) : s; }).ToList();
        var pairs = new List<(string, string)>();
        foreach (var p in row.GetProperty("pairs").EnumerateArray())
        {
            string frag = g.Substring(p[0].GetInt32(), p[1].GetInt32());
            string a, b;
            if (orientation == LibraryOrientation.RF) { a = Rc(frag[..rl]); b = frag[^rl..]; }
            else { a = frag[..rl]; b = Rc(frag)[..rl]; }
            pairs.Add(p[2].GetInt32() == 1 ? (b, a) : (a, b));
        }
        return new Case(contigs, pairs, row.GetProperty("insert").GetDouble(), row.GetProperty("error").GetDouble(), orientation, rl, row);
    }

    /// <summary>Scaffold chains of a <c>.final.evidence</c>: per scaffold the (contig, reversed, links, gap) of every contig (links / gap refer to the join to the next contig).</summary>
    private static List<List<(int Contig, bool Reversed, int Links, int Gap)>> Evidence(string text)
    {
        var scaffolds = new List<List<(int, bool, int, int)>>();
        foreach (string line in text.Split('\n'))
        {
            if (line.StartsWith('>')) { scaffolds.Add(new()); continue; }
            if (line.Length == 0) continue;
            var f = line.Split('|');
            bool rev = f[0].StartsWith("r_", StringComparison.Ordinal);
            int tig = int.Parse(f[0][(f[0].IndexOf("tig", StringComparison.Ordinal) + 3)..]) - 1;
            int links = f.Length > 2 ? int.Parse(f[2][5..]) : 0, gap = f.Length > 3 ? int.Parse(f[3][4..]) : 0;
            scaffolds[^1].Add((tig, rev, links, gap));
        }
        return scaffolds;
    }

    private static ((int, bool), (int, bool), int, int) Canon(ScaffoldLink l)
    {
        var u = (l.Contig1, l.Contig1Reversed);
        var v = (l.Contig2, l.Contig2Reversed);
        var mu = (l.Contig2, !l.Contig2Reversed);
        var mv = (l.Contig1, !l.Contig1Reversed);
        return u.CompareTo(mu) <= 0 ? (u, v, l.Weight, l.GapSize) : (mu, mv, l.Weight, l.GapSize);
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_MatchesRealSspaceEvidence()
    {
        var rows = OracleData.ReadRows("sspace_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(15));
        var mismatches = new List<string>();
        int runs = 0, linksChecked = 0;
        foreach (var row in rows)
        {
            var c = Load(row);
            var placements = PlaceReadPairs(c.Contigs, c.Pairs, ReadPlacementOptions.Bowtie1Exact);
            var lengths = c.Contigs.Select(x => x.Length).ToList();
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = run.GetProperty("options");
                string? ev = run.GetProperty("evidence").GetString();
                int k = o.GetProperty("k").GetInt32(), z = o.GetProperty("z").GetInt32();
                double a = o.GetProperty("a").GetDouble();
                var links = BuildScaffoldLinks(lengths, placements, c.Insert, 0, k, a, c.Orientation, z, c.Error);
                var got = links.Select(Canon).OrderBy(x => x).ToList();
                var exp = new List<((int, bool), (int, bool), int, int)>();
                // -z drops the short contigs and SSPACE renumbers the remaining ones (tig1, tig2, ...) in input order.
                var kept = Enumerable.Range(0, c.Contigs.Count).Where(i => c.Contigs[i].Length >= z).ToList();
                if (ev is not null)
                    foreach (var sc in Evidence(ev))
                        for (int i = 0; i + 1 < sc.Count; i++)
                        {
                            var l = new ScaffoldLink(kept[sc[i].Contig], kept[sc[i + 1].Contig], sc[i].Gap, sc[i].Reversed, sc[i + 1].Reversed, sc[i].Links);
                            exp.Add(Canon(l));
                        }
                exp.Sort();
                runs++;
                linksChecked += exp.Count;
                if (!got.SequenceEqual(exp))
                    mismatches.Add($"case {row.GetProperty("case")} {o}\n  exp {string.Join(' ', exp)}\n  got {string.Join(' ', got)}");
            }
        }
        Assert.That(mismatches, Is.Empty, $"{mismatches.Count}/{runs} differ:\n" + string.Join("\n", mismatches.Take(6)));
        Assert.That(linksChecked, Is.GreaterThan(40));
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_ThenScaffold_MatchesRealSspaceScaffolds()
    {
        var rows = OracleData.ReadRows("sspace_real_oracle.jsonl");
        var mismatches = new List<string>();
        int runs = 0;
        foreach (var row in rows)
        {
            var c = Load(row);
            var placements = PlaceReadPairs(c.Contigs, c.Pairs, ReadPlacementOptions.Bowtie1Exact);
            var lengths = c.Contigs.Select(x => x.Length).ToList();
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = run.GetProperty("options");
                if (run.GetProperty("scaffolds").ValueKind == JsonValueKind.Null) continue;
                var links = BuildScaffoldLinks(lengths, placements, c.Insert, 0, o.GetProperty("k").GetInt32(), o.GetProperty("a").GetDouble(), c.Orientation, o.GetProperty("z").GetInt32(), c.Error);
                // -z removes the short contigs from the output altogether (the port reports every contig, a short one as a singleton scaffold).
                int z = o.GetProperty("z").GetInt32();
                var got = Scaffold(c.Contigs, links, sspaceMinOverlap: 15).Where(x => x.Length >= z).Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();
                var exp = run.GetProperty("scaffolds").EnumerateArray().Select(s => Canonical(s[1].GetString()!)).OrderBy(x => x, StringComparer.Ordinal).ToList();
                runs++;
                if (!got.SequenceEqual(exp))
                    mismatches.Add($"case {row.GetProperty("case")} {o}: scaffolds got {got.Count} [{string.Join(',', got.Select(x => x.Length))}] exp {exp.Count} [{string.Join(',', exp.Select(x => x.Length))}]");
            }
        }
        Assert.That(mismatches, Is.Empty, $"{mismatches.Count}/{runs} differ:\n" + string.Join("\n", mismatches.Take(10)));
    }

    /// <summary>F2260: the default of BuildScaffoldLinksFromPairs is the SSPACE mapping step; its links and gaps equal the real .final.evidence on every run.</summary>
    [Test]
    public void BuildScaffoldLinksFromPairs_Default_MatchesRealSspaceEvidence()
    {
        var mismatches = new List<string>();
        int runs = 0, linksChecked = 0;
        foreach (var row in OracleData.ReadRows("sspace_real_oracle.jsonl"))
        {
            var c = Load(row);
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = run.GetProperty("options");
                string? ev = run.GetProperty("evidence").GetString();
                int k = o.GetProperty("k").GetInt32(), z = o.GetProperty("z").GetInt32();
                double a = o.GetProperty("a").GetDouble();
                var got = BuildScaffoldLinksFromPairs(c.Contigs, c.Pairs, c.Insert, 0, k, a, c.Orientation, z, c.Error)
                    .Select(Canon).OrderBy(x => x).ToList();
                var exp = new List<((int, bool), (int, bool), int, int)>();
                var kept = Enumerable.Range(0, c.Contigs.Count).Where(i => c.Contigs[i].Length >= z).ToList();
                if (ev is not null)
                    foreach (var sc in Evidence(ev))
                        for (int i = 0; i + 1 < sc.Count; i++)
                            exp.Add(Canon(new ScaffoldLink(kept[sc[i].Contig], kept[sc[i + 1].Contig], sc[i].Gap, sc[i].Reversed, sc[i + 1].Reversed, sc[i].Links)));
                exp.Sort();
                runs++;
                linksChecked += exp.Count;
                if (!got.SequenceEqual(exp))
                    mismatches.Add($"case {row.GetProperty("case")} {o}\n  exp {string.Join(' ', exp)}\n  got {string.Join(' ', got)}");
            }
        }

        Assert.That(mismatches, Is.Empty, $"{mismatches.Count}/{runs} differ:\n" + string.Join("\n", mismatches.Take(6)));
        Assert.That(linksChecked, Is.GreaterThan(40));
    }

    /// <summary>
    /// The explicit Bowtie 2 mode (the default until F2260) counts pairs whose reads match with mismatches, SSPACE (Bowtie 1 <c>-v 0 -m 1</c>) does not.
    /// Measured on the first case of the corpus (real: 42 links, gap 128; Bowtie 2 model: 44 links, gap 129).
    /// </summary>
    [Test]
    public void BuildScaffoldLinksFromPairs_Bowtie2Mode_CountsMorePairsThanSspace_OnCase0()
    {
        var row = OracleData.ReadRows("sspace_real_oracle.jsonl")[0];
        var c = Load(row);
        var viaBowtie2 = BuildScaffoldLinksFromPairs(c.Contigs, c.Pairs, c.Insert, 0, 5, 0.7, c.Orientation, 0, c.Error, placement: ReadPlacementOptions.EndToEnd);
        var viaDefault = BuildScaffoldLinksFromPairs(c.Contigs, c.Pairs, c.Insert, 0, 5, 0.7, c.Orientation, 0, c.Error);
        Assert.That(viaDefault.Single().Weight, Is.EqualTo(42));
        Assert.That(viaBowtie2.Single().Weight, Is.GreaterThan(42));
    }

    /// <summary>F2260: real sspace 2.1.1 with -g 0-2, -z (a short contig copying part of a long contig's edge is removed before mapping), reads with N.</summary>
    [Test]
    public void BuildScaffoldLinksFromPairs_Default_WithZAndMismatches_MatchesRealSspaceEvidence()
    {
        var mismatches = new List<string>();
        int runs = 0, linksChecked = 0, prefilterMatters = 0;
        foreach (var row in OracleData.ReadRows("sspace_default_links_real_oracle.jsonl"))
        {
            var contigs = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var pairs = row.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
            double insert = row.GetProperty("insert").GetDouble(), error = row.GetProperty("error").GetDouble();
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                int g = run.GetProperty("g").GetInt32(), z = run.GetProperty("z").GetInt32(), k = run.GetProperty("k").GetInt32();
                double a = run.GetProperty("a").GetDouble();
                var got = BuildScaffoldLinksFromPairs(contigs, pairs, insert, 0, k, a, LibraryOrientation.FR, z, error, maxMismatches: g)
                    .Select(Canon).OrderBy(x => x).ToList();
                var kept = Enumerable.Range(0, contigs.Count).Where(i => contigs[i].Length >= z).ToList();
                var exp = new List<((int, bool), (int, bool), int, int)>();
                foreach (var sc in Evidence(run.GetProperty("evidence").GetString()!))
                    for (int i = 0; i + 1 < sc.Count; i++)
                        exp.Add(Canon(new ScaffoldLink(kept[sc[i].Contig], kept[sc[i + 1].Contig], sc[i].Gap, sc[i].Reversed, sc[i + 1].Reversed, sc[i].Links)));
                exp.Sort();
                runs++;
                linksChecked += exp.Count;
                if (!got.SequenceEqual(exp))
                    mismatches.Add($"case {row.GetProperty("case")} g={g} z={z} k={k} a={a}\n  exp {string.Join(' ', exp)}\n  got {string.Join(' ', got)}");
                // the same placements without removing the short contigs first give other links: the order of -z and mapping is observable
                if (z > 0)
                {
                    var late = BuildScaffoldLinks(contigs.Select(x => x.Length).ToList(),
                        PlaceReadPairsSspace(contigs, pairs, insert, error, g).Placements, insert, 0, k, a, LibraryOrientation.FR, z, error)
                        .Select(Canon).OrderBy(x => x).ToList();
                    if (!late.SequenceEqual(exp)) prefilterMatters++;
                }
            }
        }

        Assert.That(mismatches, Is.Empty, $"{mismatches.Count}/{runs} differ:\n" + string.Join("\n", mismatches.Take(6)));
        Assert.That(runs, Is.EqualTo(64));
        Assert.That(linksChecked, Is.GreaterThan(40));
        Assert.That(prefilterMatters, Is.GreaterThan(0));
    }
}
