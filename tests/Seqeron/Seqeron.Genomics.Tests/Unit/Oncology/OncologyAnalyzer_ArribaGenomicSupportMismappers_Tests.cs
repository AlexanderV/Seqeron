// ONCO-FUSION-001 — Arriba genomic support, confidence and mismappers (review campaign 2026-09, B23, WP12 / A1-35).
// The expected values come from EXECUTING the original Arriba v2.5.1 code (suhrig/arriba 02bfd7d, source/): filter_genomic_support.cpp (mark_genomic_support with its file parser, assign_confidence,
// filter_no_genomic_support, recover_genomic_support; one added line prints the parsed adjacencies) and the unmodified filter_mismappers.cpp (make_kmer_index, filter_mismappers),
// compiled with g++ -O1 against a stub of htslib's sam.h and run on 165 random cases (gen12.py 2027 90 75) and 53 boundary cases (hand12.py).
// Data: TestData/Oncology/arriba_genomic_support_mismappers_oracle.tsv.gz (generators gen12.py and hand12.py, harness harness12.cpp, instr12.py, merge combine12.py next to it).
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
using KmerIndex = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaKmerIndex;
using Cov = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaCoverage;
using Conf = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaConfidence;
using Sv = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaGenomicBreakpoint;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaGenomicSupportMismappers_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Oncology.arriba_genomic_support_mismappers_oracle.tsv.gz";

    private sealed class Case
    {
        public string Kind = "";
        public Dictionary<string, string> Par = new();
        public Dictionary<int, (string Name, int Length)> Contigs = new();
        public Dictionary<int, string> Assembly = new();
        public HashSet<int> Viral = new();
        public List<string[]> Genes = new(), Exons = new(), Frags = new(), Fus = new(), Coverage = new();
        public List<string> Lines = new(), Parsed = new(), Bad = new();
        public int[] Order = Array.Empty<int>();
        public Dictionary<string, (int Value, List<string[]> Rows)> Stages = new();
        public List<string[]> KmerRows = new();
    }

    private static readonly Lazy<List<Case>> Cases = new(LoadCases);

    private static List<Case> LoadCases()
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaGenomicSupportMismappers_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var cases = new List<Case>();
        var c = new Case();
        List<string[]> rows = new();
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line[0] == '#')
            {
                continue;
            }

            string tag = line.Split(' ', 2)[0];
            string[] t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            switch (tag)
            {
                case "CASE": c = new Case { Kind = t[1] }; cases.Add(c); break;
                case "PAR": c.Par[t[1]] = t[2]; break;
                case "CONTIG": c.Contigs[I(t[1])] = (t[2], I(t[3])); break;
                case "SEQ": c.Assembly[I(t[1])] = t[2]; break;
                case "VIRAL": c.Viral.UnionWith(t.Skip(1).Select(I)); break;
                case "CV": c.Coverage.Add(t); break;
                case "GENE": c.Genes.Add(t); break;
                case "EXON": c.Exons.Add(t); break;
                case "FRAG": c.Frags.Add(t); break;
                case "FUS": c.Fus.Add(t); break;
                case "BP": c.Lines.Add(line[3..].Replace("<CR>", "\r", StringComparison.Ordinal)); break;
                case "PARSED": c.Parsed.Add(line[7..]); break;
                case "BAD": c.Bad.Add(line[4..]); break;
                case "ORDER": c.Order = t.Skip(1).Select(I).ToArray(); break;
                case "KR": c.KmerRows.Add(t); break;
                case "STAGE": rows = new(); c.Stages[t[1]] = (I(t[2]), rows); break;
                case "G" or "C" or "S" or "M" or "F": rows.Add(t); break;
                case "KQ" or "ENDCASE": break;
                default: throw new InvalidDataException(line);
            }
        }

        return cases;
    }

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static float R(string s) => float.Parse(s, CultureInfo.InvariantCulture);

    private static Flt F(string name) => name == "-" ? Flt.None : Enum.Parse<Flt>(name.Replace("_", "", StringComparison.Ordinal), true);

    private static Dir D(string s) => s == "1" ? Dir.Upstream : Dir.Downstream;

    private static Dictionary<int, Gene> BuildGenes(Case c) => c.Genes.ToDictionary(g => I(g[1]), g => new Gene
    {
        Id = I(g[1]), Contig = I(g[2]), Start = I(g[3]), End = I(g[4]), ForwardStrand = g[5] == "1", IsProteinCoding = g[6] == "1", IsDummy = g[7] == "1"
    });

    private static Dictionary<int, Fev> BuildEvents(Case c, Dictionary<int, Gene> genes, Dictionary<string, Frag> fragments)
    {
        var events = new Dictionary<int, Fev>();
        foreach (string[] f in c.Fus)
        {
            int l1 = Array.IndexOf(f, "L1"), l2 = Array.IndexOf(f, "L2"), ld = Array.IndexOf(f, "LD");
            var e = new Fev
            {
                Gene1 = genes[I(f[2])], Gene2 = genes[I(f[3])], Contig1 = I(f[4]), Contig2 = I(f[5]), Breakpoint1 = I(f[6]), Breakpoint2 = I(f[7]), Direction1 = D(f[8]), Direction2 = D(f[9]),
                SplitReads1 = I(f[10]), SplitReads2 = I(f[11]), DiscordantMates = I(f[12]), Spliced1 = f[13] == "1", Spliced2 = f[14] == "1", Exonic1 = f[15] == "1", Exonic2 = f[16] == "1",
                Filter = F(f[17]), EValue = R(f[18]), ClosestGenomicBreakpoint1 = I(f[19]), ClosestGenomicBreakpoint2 = I(f[20]),
                SplitReadList1Count = I(f[21]), SplitReadList2Count = I(f[22]), DiscordantMateListCount = I(f[23])
            };
            if (l1 > 0)
            {
                e.SplitReadList1.AddRange(f[(l1 + 1)..l2].Select(n => fragments[n]));
                e.SplitReadList2.AddRange(f[(l2 + 1)..ld].Select(n => fragments[n]));
                e.DiscordantMateList.AddRange(f[(ld + 1)..].Select(n => fragments[n]));
            }

            events[I(f[1])] = e;
        }

        return events;
    }

    private static Dictionary<string, int> ContigIds(Case c) => c.Contigs.ToDictionary(kv => kv.Value.Name, kv => kv.Key);

    // ---------------------------------------------------------------------------------------------------------------
    // filter_genomic_support.cpp
    // ---------------------------------------------------------------------------------------------------------------

    [Test]
    [Category("Oracle")]
    public void ParseArribaGenomicBreakpoints_MatchesExecutedArriba()
    {
        int parsed = 0, malformed = 0, lines = 0;
        foreach (Case c in Cases.Value.Where(x => x.Kind == "GS"))
        {
            var bad = new List<string>();
            IReadOnlyList<Sv> actual = OncologyAnalyzer.ParseArribaGenomicBreakpoints(c.Lines, ContigIds(c), bad);
            var expected = new List<string>();
            foreach (string p in c.Parsed)
            {
                expected.Add(p.Replace(" INV", "", StringComparison.Ordinal));
                if (p.EndsWith(" INV", StringComparison.Ordinal))
                {
                    string[] t = p.Split(' ');
                    expected.Add($"{t[0]} {t[1]} 1 {t[3]} {t[4]} 1"); // the second adjacency of SVTYPE=INV (added to the index after the instrumented line)
                }
            }

            static int Code(Dir d) => d == Dir.Upstream ? 1 : 0;
            Assert.That(actual.Select(a => $"{a.Contig1} {a.Position1} {Code(a.Direction1)} {a.Contig2} {a.Position2} {Code(a.Direction2)}"), Is.EqualTo(expected));
            Assert.That(bad, Is.EqualTo(c.Bad));
            lines += c.Lines.Count;
            parsed += actual.Count;
            malformed += bad.Count;
        }

        Assert.That(lines, Is.GreaterThan(2000));
        Assert.That(parsed, Is.GreaterThan(1500));
        Assert.That(malformed, Is.GreaterThan(200));
    }

    [Test]
    [Category("Oracle")]
    public void GenomicSupportAndConfidenceStages_MatchExecutedArriba()
    {
        int events = 0, marked = 0, discarded = 0, recovered = 0;
        var confidences = new int[3];
        foreach (Case c in Cases.Value.Where(x => x.Kind == "GS"))
        {
            Dictionary<int, Fev> byId = BuildEvents(c, BuildGenes(c), new());
            List<Fev> all = c.Order.Select(id => byId[id]).ToList();
            var cov = new Cov(Enumerable.Range(0, c.Contigs.Count).Select(i => c.Contigs[i].Length).ToArray());
            foreach (string[] v in c.Coverage)
            {
                Array.Fill(cov.Coverage[I(v[1])], (ushort)I(v[4]), I(v[2]), I(v[3]) - I(v[2]) + 1);
            }

            void CheckConfidence(string stage)
            {
                OncologyAnalyzer.AssignArribaConfidence(all, cov);
                foreach (string[] r in c.Stages[stage].Rows)
                {
                    Assert.That((int)byId[I(r[1])].Confidence, Is.EqualTo(I(r[2])), $"{stage} event {r[1]}");
                    confidences[I(r[2])]++;
                }
            }

            void CheckFilters(string stage, int remaining)
            {
                Assert.That(remaining, Is.EqualTo(c.Stages[stage].Value), stage + " remaining");
                foreach (string[] r in c.Stages[stage].Rows)
                {
                    Assert.That(byId[I(r[1])].Filter, Is.EqualTo(F(r[2])), $"{stage} event {r[1]}");
                }
            }

            var breakpoints = OncologyAnalyzer.ParseArribaGenomicBreakpoints(c.Lines, ContigIds(c));
            int n = OncologyAnalyzer.MarkArribaGenomicSupport(all, breakpoints, I(c.Par["maxdist"]), I(c.Par["maxitd"]));
            Assert.That(n, Is.EqualTo(c.Stages["mark"].Value));
            foreach (string[] r in c.Stages["mark"].Rows)
            {
                Fev e = byId[I(r[1])];
                Assert.That((e.ClosestGenomicBreakpoint1, e.ClosestGenomicBreakpoint2), Is.EqualTo((I(r[2]), I(r[3]))), $"mark event {r[1]}");
            }

            CheckConfidence("confidence1");
            int before = all.Count(e => e.Filter == Flt.None);
            CheckFilters("no_genomic_support", OncologyAnalyzer.FilterArribaNoGenomicSupport(all, c.Viral));
            int afterFilter = all.Count(e => e.Filter == Flt.None);
            CheckFilters("genomic_support", OncologyAnalyzer.RecoverArribaGenomicSupport(all));
            CheckConfidence("confidence2");
            events += all.Count;
            marked += n;
            discarded += before - afterFilter;
            recovered += all.Count(e => e.Filter == Flt.None) - afterFilter;
        }

        Assert.That(events, Is.GreaterThan(2000));
        Assert.That(marked, Is.InRange(500, events - 500));
        Assert.That(discarded, Is.GreaterThan(100));
        Assert.That(recovered, Is.GreaterThan(100));
        Assert.That(confidences, Is.All.GreaterThan(500), "every confidence level must be reached");
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_mismappers.cpp
    // ---------------------------------------------------------------------------------------------------------------

    [Test]
    [Category("Oracle")]
    public void Mismappers_MatchExecutedArriba()
    {
        int splitReads = 0, pairs = 0, mismapped = 0, discarded = 0, kept = 0;
        foreach (Case c in Cases.Value.Where(x => x.Kind == "MM"))
        {
            Dictionary<int, Gene> genes = BuildGenes(c);
            var exonIndex = new ExonIndex(c.Exons.Select(e => new Exon
            {
                Gene = genes[I(e[1])], Start = I(e[2]), End = I(e[3]), HasPreviousExon = e[4] == "1", HasNextExon = e[5] == "1", CodingRegionStart = I(e[6]), CodingRegionEnd = I(e[7])
            }));
            var fragments = new Dictionary<string, Frag>();
            foreach (string[] f in c.Frags)
            {
                var alignments = new List<Aln>();
                int p = 4;
                for (int a = 0; a < I(f[3]); a++)
                {
                    int ng = I(f[p + 6]);
                    alignments.Add(new Aln
                    {
                        Contig = I(f[p]), Start = I(f[p + 1]), End = I(f[p + 2]), ForwardStrand = f[p + 3] == "1", Cigar = Aln.ParseCigar(f[p + 4]), Sequence = f[p + 5] == "*" ? "" : f[p + 5],
                        Genes = f[(p + 7)..(p + 7 + ng)].Select(g => genes[I(g)]).ToList()
                    });
                    p += 7 + ng;
                }

                fragments[f[1]] = new Frag { Name = f[1], Alignments = alignments, Filter = F(f[2]) };
            }

            Dictionary<int, Fev> byId = BuildEvents(c, genes, fragments);
            List<Fev> events = c.Order.Select(id => byId[id]).ToList();
            var before = fragments.ToDictionary(kv => kv.Key, kv => kv.Value.Filter);
            var index = new KmerIndex(events, c.Assembly, I(c.Par["padding"]), I(c.Par["k"]));
            foreach (string[] r in c.KmerRows)
            {
                Assert.That(index.GetPositions(I(r[1]), r[2]), Is.EqualTo(r.Skip(4).Select(I)), $"k-mer {r[2]} on contig {r[1]}");
            }

            int remaining = OncologyAnalyzer.FilterArribaMismappers(events, index, c.Assembly, exonIndex, I(c.Par["gap"]), R(c.Par["frac"]));
            Assert.That(remaining, Is.EqualTo(c.Stages["mismappers"].Value));
            foreach (string[] r in c.Stages["mismappers"].Rows)
            {
                if (r[0] == "F")
                {
                    Assert.That(fragments[r[1]].Filter, Is.EqualTo(F(r[2])), $"fragment {r[1]}");
                    if (before[r[1]] == Flt.None)
                    {
                        _ = fragments[r[1]].IsSplitRead ? splitReads++ : pairs++;
                        mismapped += fragments[r[1]].Filter == Flt.Mismappers ? 1 : 0;
                    }
                }
                else
                {
                    Fev e = byId[I(r[1])];
                    Assert.That((e.Filter, e.SplitReads1, e.SplitReads2, e.DiscordantMates), Is.EqualTo((F(r[2]), I(r[3]), I(r[4]), I(r[5]))), $"event {r[1]}");
                    _ = e.Filter == Flt.Mismappers ? discarded++ : kept++;
                }
            }
        }

        Assert.That(splitReads, Is.GreaterThan(1000));
        Assert.That(pairs, Is.GreaterThan(500));
        Assert.That(mismapped, Is.InRange(500, splitReads + pairs - 500));
        Assert.That(discarded, Is.GreaterThan(100));
        Assert.That(kept, Is.GreaterThan(100));
    }

    // ---------------------------------------------------------------------------------------------------------------
    // Hand-derived tests (each expected value was derived from the C++ source and confirmed by running the real code: hand12.py)
    // ---------------------------------------------------------------------------------------------------------------

    private static readonly Dictionary<string, int> NumberedContigs = Enumerable.Range(1, 20).ToDictionary(i => i.ToString(CultureInfo.InvariantCulture), i => i - 1);

    [Test]
    public void Parse_DocumentationExample_FourColumnFormat()
    {
        // documentation/04-Input-files.md of Arriba; 1-based -> 0-based, '+' = downstream, '-' = upstream
        string[] lines = { "1:54420491\t6:9248349\t+\t-", "20:46703288\t20:46734546\t-\t+", "17:61499820\t20:45133874\t+\t+", "3:190967119\t7:77868317\t-\t-" };
        Assert.That(OncologyAnalyzer.ParseArribaGenomicBreakpoints(lines, NumberedContigs), Is.EqualTo(new[]
        {
            new Sv(0, 54420490, Dir.Downstream, 5, 9248348, Dir.Upstream), new Sv(19, 46703287, Dir.Upstream, 19, 46734545, Dir.Downstream),
            new Sv(16, 61499819, Dir.Downstream, 19, 45133873, Dir.Downstream), new Sv(2, 190967118, Dir.Upstream, 6, 77868316, Dir.Upstream)
        }));
    }

    [Test]
    public void Parse_VcfSpecificationBreakends_MatesDescribeTheSameAdjacency()
    {
        // VCF 4.2 specification, section 5.4: W/Y, V/U and X/Z are mates
        Sv Single(string line) => OncologyAnalyzer.ParseArribaGenomicBreakpoints(new[] { line }, NumberedContigs).Single();
        Sv w = Single("2\t321681\tbnd_W\tG\tG]17:198982]\t6\tPASS\tSVTYPE=BND"), y = Single("17\t198982\tbnd_Y\tA\tA]2:321681]\t6\tPASS\tSVTYPE=BND");
        Sv v = Single("2\t321682\tbnd_V\tT\t]13:123456]T\t6\tPASS\tSVTYPE=BND"), u = Single("13\t123456\tbnd_U\tC\tC[2:321682[\t6\tPASS\tSVTYPE=BND");
        Sv x = Single("13\t123457\tbnd_X\tA\t[17:198983[A\t6\tPASS\tSVTYPE=BND"), z = Single("17\t198983\tbnd_Z\tC\t[13:123457[C\t6\tPASS\tSVTYPE=BND");
        Assert.That(w, Is.EqualTo(new Sv(1, 321680, Dir.Downstream, 16, 198981, Dir.Downstream)));
        Assert.That(v, Is.EqualTo(new Sv(1, 321681, Dir.Upstream, 12, 123455, Dir.Downstream)));
        Assert.That(x, Is.EqualTo(new Sv(12, 123456, Dir.Upstream, 16, 198982, Dir.Upstream)));
        Assert.That((y, u, z), Is.EqualTo((w, v, x)));
    }

    [Test]
    public void Parse_VcfSymbolicAlleles_FilterAndSingleBreakends()
    {
        var bad = new List<string>();
        var svs = OncologyAnalyzer.ParseArribaGenomicBreakpoints(new[]
        {
            "##fileformat=VCFv4.2", "", "chr2\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\r", "2\t100\t.\tN\t<DUP>\t.\tPASS\tEND=200;SVTYPE=DUP", "2\t100\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=200",
            "2\t100\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=300",     // FILTER '.' is not PASS: dropped without a warning
            "2\t100\t.\tN\tN.\t.\tPASS\tSVTYPE=BND",             // single breakend: dropped without a warning
            "2\t100\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100"  // not one of BND, DEL, DUP, INV: warning
        }, NumberedContigs, bad);
        Assert.That(svs, Is.EqualTo(new[]
        {
            new Sv(1, 99, Dir.Downstream, 1, 199, Dir.Upstream), new Sv(1, 99, Dir.Upstream, 1, 199, Dir.Downstream),
            new Sv(1, 99, Dir.Downstream, 1, 199, Dir.Downstream), new Sv(1, 99, Dir.Upstream, 1, 199, Dir.Upstream)
        }));
        Assert.That(bad, Is.EqualTo(new[] { "2\t100\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100" }));
    }

    private static Gene G(int id, int contig, int start) => new() { Id = id, Contig = contig, Start = start, End = start + 4000, ForwardStrand = true, IsProteinCoding = true };

    private static Fev Ev(Gene g1, Gene g2, Dir d1, Dir d2, int b1, int b2, int s1 = 5, int s2 = 5, int disc = 5, bool spliced1 = true, float evalue = 0, Flt filter = Flt.None) => new()
    {
        Gene1 = g1, Gene2 = g2, Contig1 = g1.Contig, Contig2 = g2.Contig, Breakpoint1 = b1, Breakpoint2 = b2, Direction1 = d1, Direction2 = d2, SplitReads1 = s1, SplitReads2 = s2,
        DiscordantMates = disc, Spliced1 = spliced1, Exonic1 = true, Exonic2 = true, EValue = evalue, Filter = filter, SplitReadList1Count = s1, SplitReadList2Count = s2, DiscordantMateListCount = disc
    };

    [TestCase(Dir.Upstream, 3004, 3100, true)]
    [TestCase(Dir.Upstream, 3005, 3100, false)] // the tolerance of an upstream breakpoint 1 is 4 bases
    [TestCase(Dir.Upstream, 2900, 2995, true)]
    [TestCase(Dir.Upstream, 2900, 2994, false)] // breakpoint 2: 5 bases
    [TestCase(Dir.Downstream, 2995, 3100, true)]
    [TestCase(Dir.Downstream, 2994, 3100, false)]
    [TestCase(Dir.Downstream, 6000, 3100, true)] // gene end 5000 + max distance 1000
    [TestCase(Dir.Downstream, 6001, 3100, false)]
    public void Mark_DistanceRule_Limits(Dir direction1, int genomic1, int genomic2, bool supported)
    {
        Fev e = Ev(G(0, 0, 1000), G(1, 1, 1000), direction1, Dir.Downstream, 3000, 3000);
        int marked = OncologyAnalyzer.MarkArribaGenomicSupport(new[] { e }, new[] { new Sv(0, genomic1, direction1, 1, genomic2, Dir.Downstream) }, maxDistance: 1000);
        Assert.That((marked, e.ClosestGenomicBreakpoint1, e.ClosestGenomicBreakpoint2), Is.EqualTo(supported ? (1, genomic1, genomic2) : (0, -1, -1)));
    }

    [Test]
    public void Mark_DownstreamBreakpoint1_ExaminesOnlyTheNearestGenomicPosition_AsTheReferenceDoes()
    {
        Gene g1 = G(0, 0, 1000), g2 = G(1, 1, 1000);
        Fev down = Ev(g1, g2, Dir.Downstream, Dir.Downstream, 3000, 3000), up = Ev(g1, g2, Dir.Upstream, Dir.Downstream, 3000, 3000);
        var svs = new[]
        {
            new Sv(0, 3100, Dir.Downstream, 1, 899999, Dir.Downstream), new Sv(0, 3200, Dir.Downstream, 1, 3100, Dir.Downstream), // the nearest does not fit breakpoint 2, the next one does
            new Sv(0, 2900, Dir.Upstream, 1, 899999, Dir.Downstream), new Sv(0, 2800, Dir.Upstream, 1, 3100, Dir.Downstream)       // mirror image
        };
        Assert.That(OncologyAnalyzer.MarkArribaGenomicSupport(new[] { down, up }, svs), Is.EqualTo(1));
        Assert.That(down.ClosestGenomicBreakpoint1, Is.EqualTo(-1), "the search loop steps upstream for both directions");
        Assert.That((up.ClosestGenomicBreakpoint1, up.ClosestGenomicBreakpoint2), Is.EqualTo((2800, 3100)));
    }

    [Test]
    public void Mark_AcceptsStructuralVariantsInEitherOrder()
    {
        Fev e = Ev(G(0, 0, 1000), G(1, 1, 1000), Dir.Upstream, Dir.Downstream, 3000, 3000);
        Assert.That(OncologyAnalyzer.MarkArribaGenomicSupport(new[] { e }, new[] { new Sv(1, 3100, Dir.Downstream, 0, 2900, Dir.Upstream) }), Is.EqualTo(1));
        Assert.That((e.ClosestGenomicBreakpoint1, e.ClosestGenomicBreakpoint2), Is.EqualTo((2900, 3100)));
    }

    [Test]
    public void Confidence_Ladder_FollowsTheReference()
    {
        Gene a = G(0, 0, 1000), b = G(1, 1, 11000);
        Fev H(int i, int s1 = 5, int s2 = 5, int disc = 5, bool spliced1 = true, float evalue = 0, Flt filter = Flt.None) =>
            Ev(a, b, Dir.Downstream, Dir.Upstream, 3000 + 10 * i, 12000, s1, s2, disc, spliced1, evalue, filter);
        Fev withSv = H(2, spliced1: false);
        (withSv.ClosestGenomicBreakpoint1, withSv.ClosestGenomicBreakpoint2) = (2900, 12100);
        var expected = new (Fev Event, Conf Confidence)[]
        {
            (H(0), Conf.High),
            (H(1, spliced1: false), Conf.Medium),          // no spliced breakpoint
            (withSv, Conf.High),                           // ... lifted by a structural variant
            (H(3, evalue: 0.31f), Conf.Low),               // e-value above 0.3
            (H(4, 1, 0, 0), Conf.Low),                     // a single read
            (H(5, 5, 0, 0), Conf.Medium),                  // reads from one end only
            (H(6, 1, 1, 41), Conf.Medium),                 // 2 split reads * 20 < 41 discordant mates
            (H(7, 1, 1, 40), Conf.High),
            (H(8, evalue: 0.21f), Conf.Medium),            // e-value above 0.2
            (H(9, filter: Flt.Blacklist), Conf.Low)        // discarded
        };
        var coverage = new Cov(new[] { 20000, 20000 });
        Array.Fill(coverage.Coverage[0], (ushort)100, 145, 16);
        Array.Fill(coverage.Coverage[1], (ushort)100, 599, 3);
        OncologyAnalyzer.AssignArribaConfidence(expected.Select(x => x.Event).ToList(), coverage);
        Assert.That(expected.Select(x => x.Event.Confidence), Is.EqualTo(expected.Select(x => x.Confidence)));
    }

    [Test]
    public void Confidence_GenesOnDifferentContigsWithOverlappingCoordinates_AreScoredAsIntragenic_AsTheReferenceDoes()
    {
        // fusion_t::breakpoint_overlaps_both_genes compares coordinates without looking at the contigs
        Fev e = Ev(G(0, 0, 1000), G(1, 1, 1000), Dir.Downstream, Dir.Upstream, 3000, 3000);
        OncologyAnalyzer.AssignArribaConfidence(new[] { e }, new Cov(new[] { 20000, 20000 }));
        Assert.That(e.Confidence, Is.EqualTo(Conf.Low));
    }

    [Test]
    public void NoGenomicSupport_And_Recovery()
    {
        Gene a = G(0, 0, 1000), b = G(1, 1, 11000);
        Fev Weak(Flt filter, int closest)
        {
            Fev e = Ev(a, b, Dir.Downstream, Dir.Upstream, 3000, 12000, 1, 0, 0, filter: filter);
            (e.ClosestGenomicBreakpoint1, e.ClosestGenomicBreakpoint2) = (closest, closest);
            return e;
        }

        var events = new[] { Weak(Flt.None, -1), Weak(Flt.None, 3000), Weak(Flt.EndToEnd, 3000), Weak(Flt.EndToEnd, -1), Weak(Flt.MinSupport, 3000), Weak(Flt.Mismappers, 3000) };
        Assert.That(OncologyAnalyzer.FilterArribaNoGenomicSupport(events), Is.EqualTo(1));
        Assert.That(OncologyAnalyzer.RecoverArribaGenomicSupport(events), Is.EqualTo(3));
        Assert.That(events.Select(e => e.Filter), Is.EqualTo(new[] { Flt.NoGenomicSupport, Flt.None, Flt.None, Flt.EndToEnd, Flt.MinSupport, Flt.None }), "min_support is not undone by genomic support");

        Fev viral = Weak(Flt.None, -1);
        Assert.That(OncologyAnalyzer.FilterArribaNoGenomicSupport(new[] { viral }, new HashSet<int> { 1 }), Is.EqualTo(1), "viral integration sites are kept");
    }

    // the pseudo-random sequences of hand12.py
    private static string Dna(int length, uint seed)
    {
        var s = new char[length];
        for (int i = 0; i < length; i++)
        {
            seed = unchecked(seed * 1103515245u + 12345u) & 0x7fffffff;
            s[i] = "ACGT"[(int)(seed >> 16) & 3];
        }

        return new string(s);
    }

    private static readonly string ContigA = Dna(1000, 1), ContigB = Dna(1000, 2);

    // split reads with 50 bases aligned at A:500-549 and the clipped segment as given (C# value = clipped segment; supplementary alignment in gene B)
    private static (int Remaining, Fev Event) RunMismappers(params string[] clippedSegments)
    {
        var a = new Gene { Id = 0, Contig = 0, Start = 100, End = 900, ForwardStrand = true };
        var b = new Gene { Id = 1, Contig = 1, Start = 100, End = 900, ForwardStrand = true };
        var e = new Fev { Gene1 = a, Gene2 = b, Contig1 = 0, Contig2 = 1, Breakpoint1 = 500, Breakpoint2 = 300, Direction1 = Dir.Upstream, Direction2 = Dir.Downstream, SplitReads1 = clippedSegments.Length };
        foreach (string clip in clippedSegments)
        {
            int n = clip.Length;
            e.SplitReadList1.Add(new Frag
            {
                Name = $"r{e.SplitReadList1.Count}",
                Alignments = new[]
                {
                    new Aln { Contig = 0, Start = 560, End = 609, ForwardStrand = false, Cigar = Aln.ParseCigar("50M"), Sequence = ContigA[560..610], Genes = new[] { a } },
                    new Aln { Contig = 0, Start = 500, End = 549, ForwardStrand = true, Cigar = Aln.ParseCigar($"{n}S50M"), Sequence = clip + ContigA[500..550], Genes = new[] { a } },
                    new Aln { Contig = 1, Start = 300, End = 300 + n - 1, ForwardStrand = true, Cigar = Aln.ParseCigar($"{n}M50H"), Genes = new[] { b } }
                }
            });
        }

        var assembly = new Dictionary<int, string> { [0] = ContigA, [1] = ContigB };
        var exons = new ExonIndex(new[] { new Exon { Gene = a, Start = 100, End = 900 }, new Exon { Gene = b, Start = 100, End = 900 } });
        return (OncologyAnalyzer.FilterArribaMismappers(new[] { e }, new KmerIndex(new[] { e }, assembly, 200), assembly, exons, 0), e);
    }

    [Test]
    public void Mismappers_SplitReads_ByOriginOfTheClippedSegment()
    {
        Assert.That(RunMismappers(ContigB[300..330]).Remaining, Is.EqualTo(1), "clipped segment stems from the partner gene");
        Assert.That(RunMismappers(ContigA[700..730]).Remaining, Is.EqualTo(0), "clipped segment aligns to the gene of origin");
        char[] twoMismatches = ContigA[700..730].ToCharArray();
        foreach (int i in new[] { 10, 20 })
        {
            twoMismatches[i] = twoMismatches[i] == 'A' ? 'C' : 'A';
        }

        Assert.That(RunMismappers(new string(twoMismatches)).Remaining, Is.EqualTo(0), "2 mismatches in 30 bases: score 28 - 2 = 26 >= int(0.8 * 30 + 0.5) = 24");
        foreach (int i in new[] { 6, 12, 18, 24 })
        {
            twoMismatches[i] = twoMismatches[i] == ContigA[700 + i] ? (twoMismatches[i] == 'A' ? 'C' : 'A') : twoMismatches[i];
        }

        Assert.That(RunMismappers(new string(twoMismatches)).Remaining, Is.EqualTo(1), "no 8-mer of the segment is left intact");
        Assert.That(RunMismappers(ContigA[470..500]).Remaining, Is.EqualTo(0), "the clipped bases match the reference next to the alignment");
    }

    // 100 bases need 80. Two isolated mismatches before the run keep the jump and the other seeds from helping. Run of 3: 100 - 2*2 - 2*3 = 90; run of 4: 88 would suffice, but the extension stops there.
    [TestCase(3, 0)]
    [TestCase(4, 1)]
    public void Mismappers_RunOfFourMismatches_EndsTheExtension(int run, int remaining)
    {
        char[] segment = ContigA[600..700].ToCharArray();
        foreach (int i in new[] { 20, 40 }.Concat(Enumerable.Range(60, run)))
        {
            segment[i] = segment[i] == 'A' ? 'C' : 'A';
        }

        Assert.That(RunMismappers(new string(segment)).Remaining, Is.EqualTo(remaining));
    }

    // window end = gene end 900 + read length 72 = 972; 22 bases need 18 matches, which the last seed (read position 10) reaches: it starts at 971 (inside) or 972 (outside)
    [TestCase(961, 0)]
    [TestCase(962, 1)]
    public void Mismappers_SeedsStartBeforeTheEndOfTheWindow(int start, int remaining) =>
        Assert.That(RunMismappers(ContigA[start..(start + 22)]).Remaining, Is.EqualTo(remaining));

    // floor(0.8 * reads): 1 of 1 -> 0 (at least one), 2 -> 1, 3 -> 2, 4 -> 3, 5 -> 4
    [TestCase(1, 1, false)]
    [TestCase(2, 1, false)]
    [TestCase(3, 1, true)]
    [TestCase(3, 2, false)]
    [TestCase(4, 3, false)]
    [TestCase(5, 3, true)]
    [TestCase(5, 4, false)]
    public void Mismappers_EventThreshold_IsRoundedDown(int reads, int mismapped, bool kept)
    {
        var (remaining, e) = RunMismappers(Enumerable.Range(0, reads).Select(i => i < reads - mismapped ? ContigB[300..330] : ContigA[700..730]).ToArray());
        Assert.That(remaining, Is.EqualTo(kept ? 1 : 0));
        Assert.That(e.Filter, Is.EqualTo(kept ? Flt.None : Flt.Mismappers));
        Assert.That(e.SplitReads1, Is.EqualTo(reads - mismapped), "mis-mapped reads no longer count as support");
    }

    [Test]
    public void Mismappers_ClippedSegmentOfOneBase_AlwaysCountsAsMismapped()
    {
        foreach (string b in new[] { "A", "C", "G", "T" })
        {
            Assert.That(RunMismappers(b).Remaining, Is.EqualTo(0), "floor(0.7 * 1) = 0 matching bases are required: " + b);
        }
    }

    [Test]
    public void KmerIndex_SkipsDiscardedAndIntragenicEvents_AndMaskedStarts()
    {
        Gene a = new() { Contig = 0, Start = 5, End = 25 }, b = new() { Contig = 1, Start = 0, End = 10 };
        var assembly = new Dictionary<int, string> { [0] = "ACGTACGTNCGTACGTACGTACGTACGTACGT", [1] = "ACGTACGTACGTACGT" };
        Fev E(Gene g1, Gene g2, Flt filter = Flt.None) => new() { Gene1 = g1, Gene2 = g2, Filter = filter };
        var index = new KmerIndex(new[] { E(a, b), E(a, a) }, assembly, -3, 4);
        Assert.That(index.KmerLength, Is.EqualTo(4));
        Assert.That(index.GetPositions(0, "ACGT"), Is.EqualTo(new[] { 12, 16, 20 }), "positions 5 .. 20 (position + 4 < 25); N codes like A, but position 8 starts with N and is not indexed");
        Gene shorter = new() { Contig = 0, Start = 5, End = 24 };
        Assert.That(new KmerIndex(new[] { E(shorter, b) }, assembly, 0, 4).GetPositions(0, "ACGT"), Is.EqualTo(new[] { 12, 16 }), "20 + 4 < 24 does not hold");
        Assert.That(index.GetPositions(7, "ACGT"), Is.Empty);
        Assert.That(new KmerIndex(new[] { E(a, b, Flt.Blacklist), E(a, a) }, assembly, 0, 4).GetPositions(0, "ACGT"), Is.Empty);
        Assert.Throws<ArgumentException>(() => index.GetPositions(0, "ACG"));
    }

    [Test]
    public void GenomicSupportAndMismappers_ValidateArguments()
    {
        var events = Array.Empty<Fev>();
        var svs = Array.Empty<Sv>();
        var assembly = new Dictionary<int, string>();
        var exons = new ExonIndex(Array.Empty<Exon>());
        var index = new KmerIndex(events, assembly, 0);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ParseArribaGenomicBreakpoints(null!, NumberedContigs));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ParseArribaGenomicBreakpoints(Array.Empty<string>(), null!));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MarkArribaGenomicSupport(null!, svs));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MarkArribaGenomicSupport(events, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.MarkArribaGenomicSupport(events, svs, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.MarkArribaGenomicSupport(events, svs, 0, 0));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.AssignArribaConfidence(null!, new Cov(new[] { 1 })));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.AssignArribaConfidence(events, null!));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArribaNoGenomicSupport(null!));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.RecoverArribaGenomicSupport(null!));
            Assert.Throws<ArgumentNullException>(() => _ = new KmerIndex(null!, assembly, 0));
            Assert.Throws<ArgumentNullException>(() => _ = new KmerIndex(events, null!, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => _ = new KmerIndex(events, assembly, 0, 17));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArribaMismappers(null!, index, assembly, exons, 0));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArribaMismappers(events, null!, assembly, exons, 0));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArribaMismappers(events, index, null!, exons, 0));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArribaMismappers(events, index, assembly, null!, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FilterArribaMismappers(events, index, assembly, exons, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FilterArribaMismappers(events, index, assembly, exons, 0, 1.1f));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FilterArribaMismappers(events, index, assembly, exons, 0, float.NaN));
        });
    }
}
