// ONCO-FUSION-001 — Arriba coverage-dependent stages, recover stages, blacklist, viral-contig filters (review campaign 2026-09, B23, WP10 / A1-35, A1-36).
// The expected values come from EXECUTING the original Arriba v2.5.1 code (suhrig/arriba 02bfd7d, source/): read_stats.cpp (coverage_t), filter_no_coverage.cpp,
// recover_internal_tandem_duplication.cpp, recover_known_fusions.cpp, filter_blacklisted_ranges.cpp, filter_viral_contigs.cpp, filter_top_expressed_viral_contigs.cpp,
// filter_low_coverage_viral_contigs.cpp, compiled with g++ -O1 against a stub of htslib's sam.h (bam_cigar_type macro as in htslib) and run on random cases.
// Data: TestData/Oncology/arriba_coverage_stages_oracle.tsv.gz (generator gen10.py, harness harness10.cpp, merge combine10.py next to it). Every stage runs on fresh state.
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.Globalization;
using System.IO.Compression;
using Gene = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaGene;
using Fev = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaFusionEvent;
using Flt = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaFilter;
using Dir = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointDirection;
using Aln = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaAlignment;
using Frag = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaFragment;
using Exon = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaExon;
using ExonIndex = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaExonIndex;
using Cov = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaCoverage;
using Bam = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaBamRecord;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaCoverageStages_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Oncology.arriba_coverage_stages_oracle.tsv.gz";

    private sealed class Case
    {
        public string Kind = "";
        public Dictionary<string, string> Par = new();
        public Dictionary<int, (string Name, int Len)> Contigs = new();
        public List<string[]> Genes = new(), Exons = new(), Reads = new(), Fus = new(), Frags = new(), VFrags = new(), AFrags = new();
        public List<string> Bl = new(), Kf = new(), Queries = new();
        public Dictionary<int, string> VSeq = new();
        public List<int> Viral = new(), Interesting = new();
        public List<ulong> VReads = new();
        public HashSet<string> Windows = new();
        public Dictionary<string, string> Qr = new();
        public List<(string Stage, int Remaining, List<string[]> S, List<string[]> F)> Stages = new();
        public List<int[]> Orders = new();
    }

    private static List<Case> _cases = null!;

    private static List<Case> LoadCases()
    {
        if (_cases != null)
        {
            return _cases;
        }

        using Stream raw = typeof(OncologyAnalyzer_ArribaCoverageStages_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var cases = new List<Case>();
        Case? c = null;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string tag = line.Split(' ', 2)[0];
            string[] t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            switch (tag)
            {
                case "CASE": c = new Case { Kind = t[1] }; cases.Add(c); break;
                case "PAR": c!.Par[t[1]] = t[2]; break;
                case "CONTIG": c!.Contigs[I(t[1])] = (t[2], I(t[3])); break;
                case "VSEQ": c!.VSeq[I(t[1])] = t[2]; break;
                case "VIRAL": c!.Viral.AddRange(t.Skip(1).Select(I)); break;
                case "INTERESTING": c!.Interesting.AddRange(t.Skip(1).Select(I)); break;
                case "VREADS": c!.VReads.AddRange(t.Skip(1).Select(x => ulong.Parse(x, CultureInfo.InvariantCulture))); break;
                case "GENE": c!.Genes.Add(t); break;
                case "EXON": c!.Exons.Add(t); break;
                case "READ": c!.Reads.Add(t); break;
                case "FUS": c!.Fus.Add(t); break;
                case "FRAG": c!.Frags.Add(t); break;
                case "VFRAG": c!.VFrags.Add(t); break;
                case "AFRAG": c!.AFrags.Add(t); break;
                case "BL": c!.Bl.Add(line[3..]); break;
                case "KF": c!.Kf.Add(line[3..]); break;
                case "Q": c!.Queries.Add(line[2..]); break;
                case "W": c!.Windows.Add(string.Join(' ', t.Skip(1))); break;
                case "QR": { int eq = line.IndexOf(" = ", StringComparison.Ordinal); c!.Qr[line[3..eq]] = line[(eq + 3)..]; break; }
                case "STAGE": c!.Stages.Add((t[1], I(t[2]), new(), new())); break;
                case "ORDER": c!.Orders.Add(t.Skip(1).Select(I).ToArray()); break;
                case "S": c!.Stages[^1].S.Add(t); break;
                case "F": c!.Stages[^1].F.Add(t); break;
                case "ENDCASE": break;
                default: throw new InvalidDataException(line);
            }
        }

        return _cases = cases;
    }

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static Flt F(string name) => name == "-" ? Flt.None : Enum.Parse<Flt>(name.Replace("_", "", StringComparison.Ordinal), true);

    private static string FName(Flt f) => f == Flt.None ? "-" : ToSnake(f.ToString());

    private static string ToSnake(string pascal)
    {
        var sb = new System.Text.StringBuilder();
        for (int i = 0; i < pascal.Length; i++)
        {
            if (i > 0 && char.IsUpper(pascal[i]))
            {
                sb.Append('_');
            }

            sb.Append(char.ToLowerInvariant(pascal[i]));
        }

        return sb.ToString();
    }

    private static Cov BuildCoverage(Case c)
    {
        int n = c.Contigs.Keys.Max() + 1;
        var lens = new int[n];
        foreach (var (id, (_, len)) in c.Contigs)
        {
            lens[id] = len;
        }

        foreach (var (id, seq) in c.VSeq)
        {
            lens[id] = seq.Length;
        }

        var cov = new Cov(lens);
        foreach (string[] r in c.Reads)
        {
            var m1 = new Bam { Contig = I(r[1]), Position = I(r[2]), IsPaired = (I(r[3]) & 1) != 0, IsProperPair = (I(r[3]) & 2) != 0, IsReverse = (I(r[3]) & 16) != 0, Cigar = Aln.ParseCigar(r[4]) };
            Bam? m2 = null;
            if (I(r[5]) >= 0)
            {
                m2 = new Bam { Contig = I(r[5]), Position = I(r[6]), IsPaired = (I(r[7]) & 1) != 0, IsProperPair = (I(r[7]) & 2) != 0, IsReverse = (I(r[7]) & 16) != 0, Cigar = Aln.ParseCigar(r[8]) };
            }

            cov.AddFragment(m1, m2, r[9] == "1");
        }

        return cov;
    }

    [Test]
    [Category("Oracle")]
    public void Coverage_MatchesExecutedCoverageT()
    {
        int windows = 0, queries = 0;
        foreach (Case c in LoadCases().Where(x => x.Kind == "COV"))
        {
            Cov cov = BuildCoverage(c);
            var actual = new HashSet<string>();
            for (int ct = 0; ct < cov.Coverage.Length; ct++)
            {
                for (int w = 0; w < cov.Coverage[ct].Length; w++)
                {
                    if (cov.FragmentStarts[ct][w] || cov.FragmentEnds[ct][w] || cov.Coverage[ct][w] != 0)
                    {
                        actual.Add($"{ct} {w} {(cov.FragmentStarts[ct][w] ? 1 : 0)} {(cov.FragmentEnds[ct][w] ? 1 : 0)} {cov.Coverage[ct][w]}");
                    }
                }
            }

            Assert.That(actual, Is.EquivalentTo(c.Windows), "window arrays");
            windows += actual.Count;
            foreach (string q in c.Queries)
            {
                string[] t = q.Split(' ');
                string got = t[0] switch
                {
                    "S" => cov.FragmentStartsHere(I(t[1]), I(t[2]), I(t[3])) ? "1" : "0",
                    "E" => cov.FragmentEndsHere(I(t[1]), I(t[2]), I(t[3])) ? "1" : "0",
                    _ => cov.GetCoverage(I(t[1]), I(t[2]), t[3] == "1" ? Dir.Upstream : Dir.Downstream).ToString(CultureInfo.InvariantCulture)
                };
                Assert.That(got, Is.EqualTo(c.Qr[q]), q);
                queries++;
            }
        }

        Assert.That(windows, Is.GreaterThan(1000));
        Assert.That(queries, Is.GreaterThan(1000));
    }

    private sealed class EvState
    {
        public List<Fev> Events = new();
        public Dictionary<string, Frag> Frags = new();
        public ExonIndex Index = null!;
        public Dictionary<string, int> Contigs = new();
        public Dictionary<string, Gene> GeneNames = new();
        public List<Frag> FragList = new();
    }

    private static EvState BuildEv(Case c)
    {
        var st = new EvState();
        var genes = new Dictionary<int, Gene>();
        foreach (string[] g in c.Genes)
        {
            string name = g[8] == "-" ? "" : g[8];
            var gene = new Gene { Id = I(g[1]), Contig = I(g[2]), Start = I(g[3]), End = I(g[4]), ForwardStrand = g[5] == "1", IsProteinCoding = g[6] == "1", IsDummy = g[7] == "1", Name = name };
            genes[gene.Id] = gene;
            if (name.Length > 0)
            {
                st.GeneNames[name] = gene;
            }
        }

        st.Index = new ExonIndex(c.Exons.Select(e => new Exon
        {
            Gene = genes[I(e[1])], Start = I(e[2]), End = I(e[3]), HasPreviousExon = e[4] == "1", HasNextExon = e[5] == "1", CodingRegionStart = I(e[6]), CodingRegionEnd = I(e[7])
        }).ToList());
        foreach (var (id, (name, _)) in c.Contigs)
        {
            st.Contigs[name] = id;
        }

        foreach (string[] f in c.Frags)
        {
            var frag = new Frag { Name = f[1], Alignments = Array.Empty<Aln>(), Filter = F(f[2]), IsDuplicate = f[3] == "1" };
            st.Frags[frag.Name] = frag;
            st.FragList.Add(frag);
        }

        foreach (string[] f in c.Fus)
        {
            int l1 = Array.IndexOf(f, "L1"), l2 = Array.IndexOf(f, "L2");
            var e = new Fev
            {
                Gene1 = genes[I(f[2])], Gene2 = genes[I(f[3])], Contig1 = I(f[4]), Contig2 = I(f[5]), Breakpoint1 = I(f[6]), Breakpoint2 = I(f[7]),
                Direction1 = f[8] == "1" ? Dir.Upstream : Dir.Downstream, Direction2 = f[9] == "1" ? Dir.Upstream : Dir.Downstream,
                SplitReads1 = I(f[10]), SplitReads2 = I(f[11]), DiscordantMates = I(f[12]), Spliced1 = f[13] == "1", Spliced2 = f[14] == "1", Exonic1 = f[15] == "1", Exonic2 = f[16] == "1",
                AnchorStart1 = I(f[17]), AnchorStart2 = I(f[18]), Filter = F(f[19]),
                TranscriptStartsInGene1 = f[20] == "1", TranscriptStartAmbiguous = f[21] == "1", PredictedStrand1Forward = f[22] == "1", PredictedStrand2Forward = f[23] == "1",
                PredictedStrandsAmbiguous = f[24] == "1", EValue = float.Parse(f[25], CultureInfo.InvariantCulture), ClosestGenomicBreakpoint1 = I(f[26]), ClosestGenomicBreakpoint2 = I(f[27])
            };
            e.SplitReadList1.AddRange(f.Skip(l1 + 1).Take(l2 - l1 - 1).Select(n => st.Frags[n]));
            e.SplitReadList2.AddRange(f.Skip(l2 + 1).Select(n => st.Frags[n]));
            st.Events.Add(e);
        }

        return st;
    }

    private static int RunEv(string stage, Case c, EvState st, Cov cov)
    {
        float P(string k, float d) => c.Par.TryGetValue(k, out string? v) ? float.Parse(v, CultureInfo.InvariantCulture) : d;
        int gap = (int)P("gap", 200);
        return stage switch
        {
            "no_coverage" => OncologyAnalyzer.FilterArribaNoCoverage(st.Events, cov, st.Index),
            "itd" => OncologyAnalyzer.RecoverArribaInternalTandemDuplication(st.Events, st.FragList, cov, st.Index, (int)P("maxitd", 100), (int)P("minsup", 10), P("minfrac", 0.07f), (int)P("subs", 300)),
            "known_fusions" => OncologyAnalyzer.RecoverArribaKnownFusions(st.Events, c.Kf, st.Contigs, st.GeneNames, cov, gap),
            "blacklist" => OncologyAnalyzer.FilterArribaBlacklistedRanges(st.Events, c.Bl, st.Contigs, st.GeneNames, P("evcut", 0.3f), gap),
            _ => throw new InvalidOperationException(stage)
        };
    }

    [TestCase("no_coverage")]
    [TestCase("itd")]
    [TestCase("known_fusions")]
    [TestCase("blacklist")]
    [Category("Oracle")]
    public void EventStages_MatchExecutedArriba(string stage)
    {
        int events = 0, changed = 0;
        foreach (Case c in LoadCases().Where(x => x.Kind == "EV"))
        {
            Cov cov = BuildCoverage(c);
            EvState st = BuildEv(c);
            var before = st.Events.Select(e => e.Filter).ToList();
            int stageIndex = c.Stages.FindIndex(s => s.Stage == stage);
            var expected = c.Stages[stageIndex];
            // events are handed over in the iteration order of Arriba's fusions_t (unordered_map) as printed by the oracle
            var inOrder = c.Orders[stageIndex].Select(id => st.Events[id]).ToList();
            var all = st.Events;
            st.Events = inOrder;
            int remaining = RunEv(stage, c, st, cov);
            st.Events = all;
            foreach (int i in c.Orders[stageIndex])
            {
                string[] s = expected.S[i];
                Assert.That(FName(st.Events[i].Filter), Is.EqualTo(s[2]), $"{stage} event {s[1]} filter");
                Assert.That(st.Events[i].SplitReads1, Is.EqualTo(I(s[3])), $"{stage} event {s[1]} split1");
                Assert.That(st.Events[i].SplitReads2, Is.EqualTo(I(s[4])), $"{stage} event {s[1]} split2");
                events++;
                if (st.Events[i].Filter != before[i])
                {
                    changed++;
                }
            }

            foreach (string[] f in expected.F)
            {
                Assert.That(FName(st.Frags[f[1]].Filter), Is.EqualTo(f[2]), $"{stage} fragment {f[1]}");
            }

            Assert.That(remaining, Is.EqualTo(expected.Remaining), stage + " remaining");
        }

        Assert.That(events, Is.GreaterThan(1000));
        Assert.That(changed, Is.GreaterThan(5), "the oracle must exercise the stage (state changes)");
    }

    private static (List<Frag> Frags, bool[] Viral, bool[] Interesting, Dictionary<int, string> Assembly, Cov Cov) BuildVi(Case c)
    {
        int n = c.Contigs.Keys.Max() + 1;
        var genes = c.Genes.ToDictionary(g => I(g[1]), g => new Gene { Id = I(g[1]), Contig = I(g[2]), Start = I(g[3]), End = I(g[4]), ForwardStrand = true, IsProteinCoding = g[6] == "1", IsDummy = g[7] == "1" });
        var frags = new List<Frag>();
        foreach (string[] f in c.VFrags)
        {
            int na = I(f[3]), p = 4;
            var alns = new List<Aln>();
            for (int a = 0; a < na; a++)
            {
                int contig = I(f[p++]), ng = I(f[p++]);
                var gs = new List<Gene>();
                for (int k = 0; k < ng; k++)
                {
                    gs.Add(genes[I(f[p++])]);
                }

                alns.Add(new Aln { Contig = contig, Start = 0, End = 10, ForwardStrand = true, Cigar = Aln.ParseCigar("10M"), Genes = gs });
            }

            frags.Add(new Frag { Name = f[1], Alignments = alns, Filter = F(f[2]) });
        }

        var viral = new bool[n];
        var interesting = new bool[n];
        c.Viral.ForEach(v => viral[v] = true);
        c.Interesting.ForEach(v => interesting[v] = true);
        var assembly = new Dictionary<int, string>();
        foreach (var (id, (_, len)) in c.Contigs)
        {
            if (len > 0)
            {
                assembly[id] = new string('N', len);
            }
        }

        foreach (var (id, seq) in c.VSeq)
        {
            assembly[id] = seq;
        }

        return (frags, viral, interesting, assembly, BuildCoverage(c));
    }

    [TestCase("viral")]
    [TestCase("top_expressed")]
    [TestCase("low_coverage")]
    [Category("Oracle")]
    public void ViralStages_MatchExecutedArriba(string stage)
    {
        int fragments = 0, changed = 0;
        foreach (Case c in LoadCases().Where(x => x.Kind == "VI"))
        {
            var (frags, viral, interesting, assembly, cov) = BuildVi(c);
            float P(string k) => float.Parse(c.Par[k], CultureInfo.InvariantCulture);
            int remaining = stage switch
            {
                "viral" => OncologyAnalyzer.FilterArribaViralContigs(frags, viral),
                "top_expressed" => OncologyAnalyzer.FilterArribaTopExpressedViralContigs(frags, (int)P("top"), viral, interesting, c.VReads, assembly),
                _ => OncologyAnalyzer.FilterArribaLowCoverageViralContigs(frags, cov, viral, P("minfrac"), P("minbases"))
            };
            var expected = c.Stages.Single(s => s.Stage == stage);
            Assert.That(remaining, Is.EqualTo(expected.Remaining), stage + " remaining");
            foreach (string[] f in expected.F)
            {
                Frag fr = frags.Single(x => x.Name == f[1]);
                Assert.That(FName(fr.Filter), Is.EqualTo(f[2]), $"{stage} fragment {f[1]}");
                fragments++;
                if (fr.Filter != Flt.None)
                {
                    changed++;
                }
            }
        }

        Assert.That(fragments, Is.GreaterThan(500));
        Assert.That(changed, Is.GreaterThan(100));
    }

    [TestCase("in_vitro")]
    [TestCase("spliced")]
    [Category("Oracle")]
    public void InVitroAndSplicedStages_MatchExecutedArriba(string stage)
    {
        int total = 0, changed = 0;
        foreach (Case c in LoadCases().Where(x => x.Kind == "IV"))
        {
            var genes = c.Genes.ToDictionary(g => I(g[1]), g => new Gene { Id = I(g[1]), Contig = I(g[2]), Start = I(g[3]), End = I(g[4]), ForwardStrand = g[5] == "1", IsProteinCoding = g[6] == "1", IsDummy = g[7] == "1" });
            var exonIndex = new ExonIndex(c.Exons.Select(e => new Exon
            {
                Gene = genes[I(e[1])], Start = I(e[2]), End = I(e[3]), HasPreviousExon = e[4] == "1", HasNextExon = e[5] == "1", CodingRegionStart = I(e[6]), CodingRegionEnd = I(e[7])
            }).ToList());
            var frags = new Dictionary<string, Frag>();
            var fragList = new List<Frag>();
            foreach (string[] f in c.AFrags)
            {
                int n = I(f[4]), p = 5;
                var alns = new List<Aln>();
                for (int a = 0; a < n; a++)
                {
                    int contig = I(f[p]), start = I(f[p + 1]), end = I(f[p + 2]);
                    bool fwd = f[p + 3] == "1";
                    string cigar = f[p + 4];
                    int ng = I(f[p + 5]);
                    var gs = Enumerable.Range(0, ng).Select(k => genes[I(f[p + 6 + k])]).ToList();
                    p += 6 + ng;
                    alns.Add(new Aln { Contig = contig, Start = start, End = end, ForwardStrand = fwd, Cigar = Aln.ParseCigar(cigar), Genes = gs });
                }

                var frag = new Frag { Name = f[1], Alignments = alns, Filter = F(f[2]), IsMultimapper = f[3] == "1" };
                frags[frag.Name] = frag;
                fragList.Add(frag);
            }

            var events = new List<Fev>();
            foreach (string[] f in c.Fus)
            {
                int l1 = Array.IndexOf(f, "L1"), l2 = Array.IndexOf(f, "L2"), ld = Array.IndexOf(f, "LD");
                var e = new Fev
                {
                    Gene1 = genes[I(f[2])], Gene2 = genes[I(f[3])], Contig1 = I(f[4]), Contig2 = I(f[5]), Breakpoint1 = I(f[6]), Breakpoint2 = I(f[7]),
                    Direction1 = f[8] == "1" ? Dir.Upstream : Dir.Downstream, Direction2 = f[9] == "1" ? Dir.Upstream : Dir.Downstream,
                    SplitReads1 = I(f[10]), SplitReads2 = I(f[11]), DiscordantMates = I(f[12]), Spliced1 = f[13] == "1", Spliced2 = f[14] == "1", Exonic1 = f[15] == "1", Exonic2 = f[16] == "1",
                    AnchorStart1 = I(f[17]), AnchorStart2 = I(f[18]), Filter = F(f[19])
                };
                e.SplitReadList1.AddRange(f.Skip(l1 + 1).Take(l2 - l1 - 1).Select(n => frags[n]));
                e.SplitReadList2.AddRange(f.Skip(l2 + 1).Take(ld - l2 - 1).Select(n => frags[n]));
                e.DiscordantMateList.AddRange(f.Skip(ld + 1).Select(n => frags[n]));
                events.Add(e);
            }

            var before = events.Select(e => e.Filter).ToList();
            Cov cov = BuildCoverage(c);
            float P(string k) => float.Parse(c.Par[k], CultureInfo.InvariantCulture);
            var geneList = genes.Values.ToList();
            int remaining = stage == "in_vitro"
                ? OncologyAnalyzer.FilterArribaInVitro(events, fragList, P("quantile"), (contig, pos) => geneList.Where(g => g.Contig == contig && g.Start <= pos && pos <= g.End).ToList(), cov)
                : OncologyAnalyzer.RecoverArribaBothSpliced(events, fragList, exonIndex, cov, (int)P("maxrec"), P("quantile"), (int)P("maxexon"), (uint)P("maxcov"));
            var expected = c.Stages.Single(s => s.Stage == stage);
            for (int i = 0; i < events.Count; i++)
            {
                Assert.That(FName(events[i].Filter), Is.EqualTo(expected.S[i][2]), $"{stage} event {expected.S[i][1]} filter");
                total++;
                if (events[i].Filter != before[i])
                {
                    changed++;
                }
            }

            Assert.That(remaining, Is.EqualTo(expected.Remaining), stage + " remaining");
        }

        Assert.That(total, Is.GreaterThan(500));
        Assert.That(changed, Is.GreaterThan(30), "the oracle must exercise the stage (state changes)");
    }

    // ---------------------------------------------------------------------------------------------------------------
    // Hand-derived tests (each expected value was derived from the C++ source and then confirmed by running the real code with the oracle harness)
    // ---------------------------------------------------------------------------------------------------------------

    [Test]
    public void Coverage_SingleReadAtZero_CoversThreeWindows_AndGetCoverageHasArribaSemantics()
    {
        // read 50M at 0: the window loop runs for windows 0..(50/20=2); a window counts when position - window*20 >= 10: 50, 30, 10 -> all three
        var cov = new Cov(new[] { 1000 });
        cov.AddFragment(new Bam { Contig = 0, Position = 0, Cigar = Aln.ParseCigar("50M") }, null, false);
        Assert.That(cov.Coverage[0].Take(4), Is.EqualTo(new ushort[] { 1, 1, 1, 0 }));
        Assert.That(cov.FragmentStarts[0][0], Is.True);
        Assert.That(cov.FragmentEnds[0][2], Is.True); // (position1 - 1) / 20 = 49 / 20
        Assert.That(cov.GetCoverage(0, 5, Dir.Upstream), Is.EqualTo(0), "position < 20: no upstream window");
        Assert.That(cov.GetCoverage(0, 25, Dir.Upstream), Is.EqualTo(1), "window 25/20 - 1 = 0");
        Assert.That(cov.GetCoverage(0, 25, Dir.Downstream), Is.EqualTo(1), "window 25/20 + 1 = 2");
        Assert.That(cov.GetCoverage(3, 25, Dir.Upstream), Is.EqualTo(-1), "contig without coverage");
        Assert.That(cov.FragmentStartsHere(0, 0, 40), Is.False, "start window 0 is not searched: windows start/20+1 .. end/20");
        Assert.That(cov.FragmentEndsHere(0, 0, 60), Is.True, "windows start/20 .. end/20-1 = 0..2");
    }

    [Test]
    public void Coverage_SoftClippedProperPair_IsNotChimeric_BecauseBamCigarTypeIsComparedWithSoftClipCode()
    {
        // Arriba compares bam_cigar_type(op) (soft clip -> 1) with BAM_CSOFT_CLIP (4): never equal, so only an improper pair is chimeric (executed: starts recorded)
        var proper = new Cov(new[] { 1000 });
        proper.AddFragment(
            new Bam { Contig = 0, Position = 100, IsPaired = true, IsProperPair = true, Cigar = Aln.ParseCigar("10S40M") },
            new Bam { Contig = 0, Position = 300, IsPaired = true, IsProperPair = true, IsReverse = true, Cigar = Aln.ParseCigar("40M10S") }, false);
        Assert.That(proper.FragmentStartsHere(0, 80, 120), Is.True);
        Assert.That(proper.FragmentEndsHere(0, 330, 360), Is.True);
        var improper = new Cov(new[] { 1000 });
        improper.AddFragment(
            new Bam { Contig = 0, Position = 100, IsPaired = true, Cigar = Aln.ParseCigar("40M") },
            new Bam { Contig = 0, Position = 300, IsPaired = true, IsReverse = true, Cigar = Aln.ParseCigar("40M") }, false);
        Assert.That(improper.FragmentStartsHere(0, 80, 120), Is.False, "discordant mates (not BAM_FPROPER_PAIR) are chimeric and leave no fragment start");
    }

    [Test]
    public void ParseBlacklistItem_RealKnownFusionLines_AndRangeSyntax()
    {
        var contigs = new Dictionary<string, int> { ["14"] = 13, ["15"] = 14, ["MT"] = 3, ["GL000.1"] = 5, ["GL000.2"] = 6 };
        var genes = new Dictionary<string, Gene>();
        // ranges of database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz (ACIN1 / NUTM1, Mitelman): 1-based inclusive ranges become 0-based
        var a = OncologyAnalyzer.ParseArribaBlacklistItem("-14:23058564-23095614", contigs, genes, false)!;
        Assert.That((a.Type, a.StrandDefined, a.ForwardStrand, a.Contig, a.Start, a.End), Is.EqualTo((OncologyAnalyzer.ArribaBlacklistItemType.Range, true, false, 13, 23058563, 23095613)));
        var b = OncologyAnalyzer.ParseArribaBlacklistItem("+chr15:34343315-34357737", contigs, genes, false)!;
        Assert.That((b.StrandDefined, b.ForwardStrand, b.Contig, b.Start, b.End), Is.EqualTo((true, true, 14, 34343314, 34357736)));
        var m = OncologyAnalyzer.ParseArribaBlacklistItem("chrM:100", contigs, genes, false)!;
        Assert.That((m.Type, m.Contig, m.Start, m.End, m.StrandDefined), Is.EqualTo((OncologyAnalyzer.ArribaBlacklistItemType.Position, 3, 99, 99, false)), "chrM -> MT, single base = position");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("GL*:10", contigs, genes, false)!.Contig, Is.EqualTo(5), "asterisk selects the first contig of the ordered map with that prefix");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("15:5-", contigs, genes, false), Is.Null, "missing end");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("99:5", contigs, genes, false), Is.Null, "unknown contig");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("15:12x", contigs, genes, false), Is.Null, "strtol must consume the whole text");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("any", contigs, genes, false), Is.Null, "keywords only in the second column");
        Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem("any", contigs, genes, true)!.Type, Is.EqualTo(OncologyAnalyzer.ArribaBlacklistItemType.Any));
        var gene = new Gene { Id = 1, Contig = 14, Start = 100, End = 900, Name = "NUTM1" };
        var g = OncologyAnalyzer.ParseArribaBlacklistItem("NUTM1", contigs, new Dictionary<string, Gene> { ["NUTM1"] = gene }, false)!;
        Assert.That((g.Type, ReferenceEquals(g.Gene, gene), g.Start, g.End), Is.EqualTo((OncologyAnalyzer.ArribaBlacklistItemType.Gene, true, 100, 900)));
    }

    private static Fev Event(Gene g1, Gene g2, int bp1, int bp2, int s1 = 0, int disc = 0, Flt filter = Flt.None, bool tstartGene1 = true) => new()
    {
        Gene1 = g1, Gene2 = g2, Contig1 = g1.Contig, Contig2 = g2.Contig, Breakpoint1 = bp1, Breakpoint2 = bp2, Direction1 = Dir.Downstream, Direction2 = Dir.Upstream,
        SplitReads1 = s1, DiscordantMates = disc, Filter = filter, TranscriptStartsInGene1 = tstartGene1, TranscriptStartAmbiguous = false
    };

    [Test]
    public void KnownFusions_RecoversOnlyWithTwoReads_AndHonoursTheFiveToThreePrimeOrder()
    {
        var a = new Gene { Id = 0, Contig = 0, Start = 1000, End = 5000, Name = "GENEA", ForwardStrand = true };
        var b = new Gene { Id = 1, Contig = 1, Start = 2000, End = 6000, Name = "GENEB", ForwardStrand = true };
        var genes = new Dictionary<string, Gene> { ["GENEA"] = a, ["GENEB"] = b };
        var contigs = new Dictionary<string, int> { ["1"] = 0, ["2"] = 1 };
        string[] list = { "#comment", "GENEA\tGENEB\tMitelman" };
        var cov = new Cov(new[] { 10000, 10000 });
        var two = Event(a, b, 3000, 4000, s1: 1, disc: 1, filter: Flt.MinSupport);                      // 2 supporting reads
        var one = Event(a, b, 3001, 4001, s1: 1, filter: Flt.MinSupport);                                // 1 read, not spliced
        var swapped = Event(b, a, 4002, 3002, s1: 2, filter: Flt.RelativeSupport, tstartGene1: false); // 5' gene is gene2 = GENEA: matches
        var wrongOrder = Event(b, a, 4003, 3003, s1: 2, filter: Flt.RelativeSupport);                   // 5' gene is gene1 = GENEB: no match (strand/order not ambiguous)
        var wrongReason = Event(a, b, 3004, 4004, s1: 2, filter: Flt.EndToEnd);                          // only min_support / relative_support are recovered
        var events = new List<Fev> { two, one, swapped, wrongOrder, wrongReason };
        int remaining = OncologyAnalyzer.RecoverArribaKnownFusions(events, list, contigs, genes, cov, 200);
        Assert.That(events.Select(e => e.Filter), Is.EqualTo(new[] { Flt.None, Flt.MinSupport, Flt.None, Flt.RelativeSupport, Flt.EndToEnd }));
        Assert.That(remaining, Is.EqualTo(2));
    }

    // Printed by the original matches_blacklist_item for the same random numbers ("harness18 blacklist"): the matches among 2000 events of every type at breakpoint 1 and 2, and the checksum of all answers.
    private static readonly int[] BlacklistMatches = [187, 211, 182, 121, 976, 999, 2000, 2000, 482, 510, 527, 498, 1023, 1040, 501, 488, 214, 217, 665, 666, 161, 165, 1486, 1498];

    [Test]
    public void MatchesArribaBlacklistItem_EveryTypeAtBothBreakpoints_EqualsArriba()
    {
        uint x = 1;
        int R(uint n)
        {
            x = unchecked(x * 1103515245 + 12345);
            return (int)((x >> 16 & 0x7FFF) % n);
        }

        int[] distances = [-201, -200, -1, 0, 1, 200, 201];
        Gene RandomGene(int id)
        {
            int start = 1000 - R(200);
            return new Gene { Id = id, Start = start, End = start + R(300) };
        }

        Dir RandomDirection() => R(2) == 1 ? Dir.Upstream : Dir.Downstream;
        var matches = new List<int>();
        ulong hash = 14695981039346656037;
        foreach (OncologyAnalyzer.ArribaBlacklistItemType type in Enum.GetValues<OncologyAnalyzer.ArribaBlacklistItemType>())
        {
            for (int which = 1; which <= 2; which++)
            {
                int hits = 0;
                for (int i = 0; i < 2000; i++)
                {
                    Gene[] genes = [RandomGene(0), RandomGene(1)];
                    var item = new OncologyAnalyzer.ArribaBlacklistItem { Type = type, Contig = R(2), Start = 1000, End = 1000 + R(300), StrandDefined = R(2) == 1, ForwardStrand = R(2) == 1, Gene = genes[R(2)] };
                    var f = new Fev
                    {
                        Gene1 = genes[R(2)], Gene2 = genes[R(2)], Contig1 = R(2), Contig2 = R(2), Breakpoint1 = 1000 + distances[R(7)], Breakpoint2 = 1000 + distances[R(7)] + (R(4) == 0 ? 400000 : 0),
                        Direction1 = RandomDirection(), Direction2 = RandomDirection(), PredictedStrand1Forward = R(2) == 1, PredictedStrand2Forward = R(2) == 1, PredictedStrandsAmbiguous = R(4) == 0,
                        SplitReads1 = R(2), SplitReads2 = R(2), DiscordantMates = R(2), Spliced1 = R(2) == 1, Spliced2 = R(2) == 1, EValue = R(3) * 0.5f
                    };
                    bool match = OncologyAnalyzer.MatchesArribaBlacklistItem(item, f, which, 200, 0.5f);
                    hits += match ? 1 : 0;
                    hash = unchecked((hash ^ (match ? '1' : '0')) * 1099511628211);
                }

                matches.Add(hits);
            }
        }

        Assert.That(matches, Is.EqualTo(BlacklistMatches));
        Assert.That(hash, Is.EqualTo(18405157729835736374UL));
    }

    [Test]
    public void MatchesArribaBlacklistItem_InvalidArguments_Throw()
    {
        var gene = new Gene { Id = 0, Start = 1, End = 9 };
        var item = new OncologyAnalyzer.ArribaBlacklistItem { Type = OncologyAnalyzer.ArribaBlacklistItemType.Any };
        var fusion = new Fev { Gene1 = gene, Gene2 = gene };
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MatchesArribaBlacklistItem(null!, fusion, 1, 200));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MatchesArribaBlacklistItem(item, null!, 1, 200));
        foreach (int which in new[] { 0, 3, -1 })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.MatchesArribaBlacklistItem(item, fusion, which, 200));
        }

        item.Type = (OncologyAnalyzer.ArribaBlacklistItemType)12;
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.MatchesArribaBlacklistItem(item, fusion, 1, 200));
    }

    [Test]
    public void ViralContigs_FragmentWithEveryAlignmentOnViralContigsIsDiscarded()
    {
        static Frag Fr(string n, params int[] contigs) => new()
        {
            Name = n, Alignments = contigs.Select(c => new Aln { Contig = c, Start = 0, End = 10, ForwardStrand = true, Cigar = Aln.ParseCigar("10M") }).ToList()
        };
        var frags = new List<Frag> { Fr("a", 1, 1), Fr("b", 0, 1), Fr("c", 1, 0, 1), Fr("d", 0, 0) };
        Assert.That(OncologyAnalyzer.FilterArribaViralContigs(frags, new[] { false, true }), Is.EqualTo(3));
        Assert.That(frags.Select(f => f.Filter), Is.EqualTo(new[] { Flt.ViralContigs, Flt.None, Flt.None, Flt.None }));
    }
}
