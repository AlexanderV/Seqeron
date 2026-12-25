// ONCO-FUSION-001 — Arriba record-level filters (review campaign 2026-09, B23, WP9 / A1-34).
// The expected values come from EXECUTING the original Arriba v2.5.1 code (suhrig/arriba 02bfd7d, source/): filter_duplicates.cpp, filter_uninteresting_contigs.cpp,
// filter_inconsistently_clipped.cpp, filter_homopolymer.cpp, filter_small_insert_size.cpp, filter_long_gap.cpp, filter_same_gene.cpp, filter_hairpin.cpp,
// filter_mismatches.cpp, filter_multimappers.cpp and annotation.cpp (make_annotation_index + is_breakpoint_spliced), compiled with g++ -O1 against a stub of htslib's sam.h
// and run on random cases (70 cases, 3 900+ fragments: discordant mates and split reads with substitutions/N, homopolymers at the breakpoint, spliced alignments with
// reference skips at exon boundaries, tiny inserts, hairpins, duplicates, multi-mapping clusters with ',HI' suffixes, huge reference skips). Data:
// TestData/Oncology/arriba_read_filters_oracle.tsv.gz (generator gen9.py, harness harness9.cpp, merge combine9.py next to it). Every filter is executed on its own on fresh
// state and all nine read filters in Arriba's main() order; the exon index is compared on a grid of breakpoints; multimappers on events with read lists.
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

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaReadFilters_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Oncology.arriba_read_filters_oracle.tsv.gz";

    private sealed record AlnRec(int Contig, int Start, int End, bool Forward, string Cigar, string Seq, int[] Genes);
    private sealed record FragRec(string Name, bool Multi, bool Dup, List<AlnRec> Alns);
    private sealed record FusRec(int G1, int G2, int C1, int C2, int Bp1, int Bp2, int D1, int D2, int S1, int S2, int Disc, int[] L1, int[] L2, int[] Ld);
    private sealed class Case
    {
        public int Hp, MaxOverhang; public float Mmp, Pcut; public bool NoMm;
        public Dictionary<int, string> Contigs = new();
        public List<bool> Interesting = new(), Viral = new();
        public List<(int Id, int Contig, int Start, int End, bool Coding)> Genes = new();
        public List<(int Gene, int Start, int End, bool Prev, bool Next, int Cs, int Ce)> Exons = new();
        public List<FragRec> Frags = new();
        public List<FusRec> Fus = new();
        public List<(string Stage, int Remaining, int[] Fs)> Stages = new();
        public List<(int Gene, string Grid)> Spl = new();
        public List<(int Idx, int Filter, int S1, int S2, int Disc)> Fu = new();
    }

    private static List<Case> LoadCases()
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaReadFilters_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var cases = new List<Case>();
        Case? c = null;
        string? pendingStage = null; int pendingRemaining = 0;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            switch (t[0])
            {
                case "CASE":
                    c = new Case
                    {
                        Hp = int.Parse(t[1], CultureInfo.InvariantCulture), MaxOverhang = int.Parse(t[2], CultureInfo.InvariantCulture),
                        Mmp = float.Parse(t[3], CultureInfo.InvariantCulture), Pcut = float.Parse(t[4], CultureInfo.InvariantCulture), NoMm = t[5] == "1"
                    };
                    break;
                case "CONTIG": c!.Contigs[I(t[1])] = t[2]; break;
                case "INTERESTING": c!.Interesting = t.Skip(1).Select(x => x == "1").ToList(); break;
                case "VIRAL": c!.Viral = t.Skip(1).Select(x => x == "1").ToList(); break;
                case "GENE": c!.Genes.Add((I(t[1]), I(t[2]), I(t[3]), I(t[4]), t[6] == "1")); break;
                case "EXON": c!.Exons.Add((I(t[1]), I(t[2]), I(t[3]), t[4] == "1", t[5] == "1", I(t[6]), I(t[7]))); break;
                case "FRAG": c!.Frags.Add(new FragRec(t[1], t[2] == "1", t[3] == "1", new())); break;
                case "ALN":
                    c!.Frags[^1].Alns.Add(new AlnRec(I(t[1]), I(t[2]), I(t[3]), t[4] == "1", t[5], t[6] == "N" ? "" : t[6], t.Skip(8).Take(I(t[7])).Select(I).ToArray()));
                    break;
                case "FUS":
                {
                    int n1 = I(t[12]), n2 = I(t[13]), nd = I(t[14]);
                    int[] idx = t.Skip(15).Select(I).ToArray();
                    c!.Fus.Add(new FusRec(I(t[1]), I(t[2]), I(t[3]), I(t[4]), I(t[5]), I(t[6]), I(t[7]), I(t[8]), I(t[9]), I(t[10]), I(t[11]),
                        idx[..n1], idx[n1..(n1 + n2)], idx[(n1 + n2)..(n1 + n2 + nd)]));
                    break;
                }
                case "STAGE": pendingStage = t[1]; pendingRemaining = I(t[2]); break;
                case "FS": c!.Stages.Add((pendingStage!, pendingRemaining, t.Skip(1).Select(I).ToArray())); break;
                case "SPL": c!.Spl.Add((I(t[1]), string.Join(' ', t.Skip(2)))); break;
                case "FU": c!.Fu.Add((I(t[1]), I(t[2]), I(t[3]), I(t[4]), I(t[5]))); break;
                case "ENDCASE": cases.Add(c!); c = null; break;
            }
        }

        return cases;
    }

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private sealed class Built
    {
        public Dictionary<int, Gene> Genes = new();
        public ExonIndex Index = null!;
        public Dictionary<int, string> Assembly = new();
        public ISet<int> Viral = new HashSet<int>();
        public List<Frag> Fragments = new();
    }

    private static Built Build(Case c)
    {
        var b = new Built();
        foreach (var g in c.Genes)
        {
            b.Genes[g.Id] = new Gene { Id = g.Id, Contig = g.Contig, Start = g.Start, End = g.End, ForwardStrand = true, IsProteinCoding = g.Coding };
        }

        b.Index = new ExonIndex(c.Exons.Select(e => new Exon
        {
            Gene = b.Genes[e.Gene], Start = e.Start, End = e.End, HasPreviousExon = e.Prev, HasNextExon = e.Next, CodingRegionStart = e.Cs, CodingRegionEnd = e.Ce
        }));
        b.Assembly = new Dictionary<int, string>(c.Contigs);
        for (int i = 0; i < c.Viral.Count; i++)
        {
            if (c.Viral[i])
            {
                b.Viral.Add(i);
            }
        }

        return b;
    }

    private static List<Frag> Fragments(Case c, Built b) => c.Frags.Select(f => new Frag
    {
        Name = f.Name, IsMultimapper = f.Multi, IsDuplicate = f.Dup,
        Alignments = f.Alns.Select(a => new Aln
        {
            Contig = a.Contig, Start = a.Start, End = a.End, ForwardStrand = a.Forward, Cigar = Aln.ParseCigar(a.Cigar), Sequence = a.Seq,
            Genes = a.Genes.Select(g => b.Genes[g]).ToList()
        }).ToList()
    }).ToList();

    private static int Run(string stage, Case c, Built b, List<Frag> f) => stage switch
    {
        "duplicates" or "chain_duplicates" => OncologyAnalyzer.FilterArribaDuplicates(f, false),
        "duplicates_external" => OncologyAnalyzer.FilterArribaDuplicates(f, true),
        "uninteresting_contigs" or "chain_uninteresting_contigs" => OncologyAnalyzer.FilterArribaUninterestingContigs(f, c.Interesting),
        "inconsistently_clipped" or "chain_inconsistently_clipped" => OncologyAnalyzer.FilterArribaInconsistentlyClipped(f),
        "homopolymer" or "chain_homopolymer" => OncologyAnalyzer.FilterArribaHomopolymer(f, b.Index, c.Hp),
        "small_insert_size" or "chain_small_insert_size" => OncologyAnalyzer.FilterArribaSmallInsertSize(f, c.MaxOverhang),
        "long_gap" or "chain_long_gap" => OncologyAnalyzer.FilterArribaLongGap(f),
        "same_gene" or "chain_same_gene" => OncologyAnalyzer.FilterArribaSameGene(f),
        "hairpin" or "chain_hairpin" => OncologyAnalyzer.FilterArribaHairpin(f),
        "mismatches" or "chain_mismatches" => OncologyAnalyzer.FilterArribaMismatches(f, b.Assembly, c.Interesting, b.Viral, c.Mmp, c.Pcut),
        _ => throw new ArgumentException(stage)
    };

    [Test]
    public void ReadFilters_MatchExecutedArriba_OnEveryFilter_AndOnTheChain()
    {
        var cases = LoadCases();
        Assert.That(cases, Has.Count.EqualTo(70));
        int fragments = 0, stagesChecked = 0;
        var discarded = new Dictionary<string, int>();
        for (int ci = 0; ci < cases.Count; ci++)
        {
            Case c = cases[ci];
            Built b = Build(c);
            List<Frag> chain = Fragments(c, b);
            Assert.That(chain.Select(f => f.Name), Is.EqualTo(chain.Select(f => f.Name).OrderBy(x => x, StringComparer.Ordinal)), "map order = ordinal name order");
            foreach (var (stage, remaining, fs) in c.Stages.Where(s => s.Stage != "multimappers"))
            {
                List<Frag> f = stage.StartsWith("chain_", StringComparison.Ordinal) ? chain : Fragments(c, b);
                int actual = Run(stage, c, b, f);
                Assert.That(actual, Is.EqualTo(remaining), $"case {ci} {stage}: remaining");
                Assert.That(f.Select(x => (int)x.Filter), Is.EqualTo(fs), $"case {ci} {stage}: per-fragment filter");
                stagesChecked++;
                discarded[stage] = discarded.GetValueOrDefault(stage) + fs.Count(x => x != 0);
                if (!stage.StartsWith("chain_", StringComparison.Ordinal))
                {
                    fragments += fs.Length;
                }
            }
        }

        Assert.That(fragments, Is.GreaterThan(3000));
        Assert.That(stagesChecked, Is.GreaterThan(1000));
        // every filter must have discarded and kept fragments in the oracle (both outcomes exercised)
        foreach (string s in new[] { "duplicates", "duplicates_external", "uninteresting_contigs", "inconsistently_clipped", "homopolymer", "small_insert_size", "long_gap", "same_gene", "hairpin", "mismatches" })
        {
            Assert.That(discarded[s], Is.GreaterThan(20), s);
        }
    }

    [Test]
    public void ExonIndex_IsBreakpointSpliced_MatchesExecutedArriba()
    {
        int checkedPositions = 0, spliced = 0;
        foreach (Case c in LoadCases())
        {
            Built b = Build(c);
            foreach (var (geneId, grid) in c.Spl)
            {
                Gene g = b.Genes[geneId];
                string[] cells = grid.Split(' ');
                int pos = g.Start - 4, k = 0;
                for (; pos <= g.End + 4; pos += 3, k++)
                {
                    Assert.That(b.Index.IsBreakpointSpliced(g, Dir.Upstream, pos), Is.EqualTo(cells[k][0] == '1'), $"gene {geneId} pos {pos} upstream");
                    Assert.That(b.Index.IsBreakpointSpliced(g, Dir.Downstream, pos), Is.EqualTo(cells[k][1] == '1'), $"gene {geneId} pos {pos} downstream");
                    checkedPositions += 2;
                    spliced += (cells[k][0] == '1' ? 1 : 0) + (cells[k][1] == '1' ? 1 : 0);
                }

                Assert.That(k, Is.EqualTo(cells.Length));
            }
        }

        Assert.That(checkedPositions, Is.GreaterThan(5000));
        Assert.That(spliced, Is.GreaterThan(10));
    }

    [Test]
    public void FilterArribaMultimappers_MatchesExecutedArriba()
    {
        int cases = 0, discardedFragments = 0, discardedEvents = 0, events = 0;
        foreach (Case c in LoadCases().Where(x => x.Stages.Any(s => s.Stage == "multimappers")))
        {
            Built b = Build(c);
            List<Frag> frags = Fragments(c, b);
            var evs = new List<Fev>();
            foreach (FusRec f in c.Fus)
            {
                var e = new Fev
                {
                    Gene1 = b.Genes[f.G1], Gene2 = b.Genes[f.G2], Contig1 = f.C1, Contig2 = f.C2, Breakpoint1 = f.Bp1, Breakpoint2 = f.Bp2,
                    Direction1 = f.D1 == 1 ? Dir.Upstream : Dir.Downstream, Direction2 = f.D2 == 1 ? Dir.Upstream : Dir.Downstream,
                    SplitReads1 = f.S1, SplitReads2 = f.S2, DiscordantMates = f.Disc
                };
                e.SplitReadList1.AddRange(f.L1.Select(i => frags[i]));
                e.SplitReadList2.AddRange(f.L2.Select(i => frags[i]));
                e.DiscordantMateList.AddRange(f.Ld.Select(i => frags[i]));
                evs.Add(e);
            }

            var (_, remaining, fs) = c.Stages.Single(s => s.Stage == "multimappers");
            int actual = OncologyAnalyzer.FilterArribaMultimappers(frags, evs, b.Index, b.Assembly);
            Assert.That(actual, Is.EqualTo(remaining), $"case {cases}: remaining events");
            Assert.That(frags.Select(f => (int)f.Filter), Is.EqualTo(fs), $"case {cases}: per-fragment filter");
            Assert.That(c.Fu, Has.Count.EqualTo(evs.Count));
            foreach (var (idx, filter, s1, s2, disc) in c.Fu)
            {
                Assert.That(((int)evs[idx].Filter, evs[idx].SplitReads1, evs[idx].SplitReads2, evs[idx].DiscordantMates), Is.EqualTo((filter, s1, s2, disc)), $"case {cases} event {idx}");
            }

            cases++;
            discardedFragments += fs.Count(x => x != 0);
            discardedEvents += c.Fu.Count(x => x.Filter != 0);
            events += evs.Count;
        }

        Assert.That(cases, Is.EqualTo(60), "all non-LG cases");
        Assert.That(discardedFragments, Is.GreaterThan(300));
        Assert.That(discardedEvents, Is.GreaterThan(10), "events that lose all reads are exercised");
        Assert.That(events - discardedEvents, Is.GreaterThan(50), "and events that survive");
    }

    // ----- hand-derived cases (the expected values follow from reading the Arriba source; reasons stated per test) --------------------------------

    private static readonly Gene G1 = new() { Id = 0, Contig = 0, Start = 100, End = 5000, ForwardStrand = true, IsProteinCoding = true };
    private static readonly Gene G2 = new() { Id = 1, Contig = 0, Start = 9000, End = 12000, ForwardStrand = true, IsProteinCoding = true };

    private static Aln A(int contig, int start, int end, bool fwd, string cigar, string seq = "", params Gene[] genes) =>
        new() { Contig = contig, Start = start, End = end, ForwardStrand = fwd, Cigar = Aln.ParseCigar(cigar), Sequence = seq, Genes = genes };

    private static Frag F(string name, params Aln[] alns) => new() { Name = name, Alignments = alns };

    [Test]
    public void Duplicates_SecondFragmentWithSameFivePrimeCoordinates_IsDiscarded_ClipsAndMateOrderCounted()
    {
        // filter_duplicates.cpp: key = (contig1, contig2, start - preclipping | end + postclipping of both mates), lower coordinate first.
        var a = F("a", A(0, 100, 149, true, "50M"), A(0, 400, 449, false, "50M"));
        var swapped = F("b", A(0, 400, 449, false, "50M"), A(0, 100, 149, true, "50M"));   // mates in the other order: same key after the swap
        var clipped = F("c", A(0, 105, 149, true, "5S45M"), A(0, 400, 444, false, "45M5S")); // 105-5 = 100 and 444+5 = 449: same 5' coordinates once the soft clips are added back
        var other = F("d", A(0, 101, 150, true, "50M"), A(0, 400, 449, false, "50M"));
        var list = new[] { a, swapped, clipped, other };
        Assert.That(OncologyAnalyzer.FilterArribaDuplicates(list), Is.EqualTo(2));
        Assert.That(list.Select(x => x.Filter), Is.EqualTo(new[] { Flt.None, Flt.Duplicates, Flt.Duplicates, Flt.None }));
        // external marking relies on the flag only
        var f1 = new Frag { Name = "x", Alignments = a.Alignments, IsDuplicate = true };
        var f2 = new Frag { Name = "y", Alignments = a.Alignments };
        Assert.That(OncologyAnalyzer.FilterArribaDuplicates(new[] { f1, f2 }, true), Is.EqualTo(1));
        Assert.That(f1.Filter, Is.EqualTo(Flt.Duplicates));
    }

    [Test]
    public void UninterestingContigs_AnyAlignmentOnUninterestingContig_Discards()
    {
        var mates = F("a", A(0, 100, 149, true, "50M"), A(1, 100, 149, false, "50M"));
        var ok = F("b", A(0, 100, 149, true, "50M"), A(0, 300, 349, false, "50M"));
        Assert.That(OncologyAnalyzer.FilterArribaUninterestingContigs(new[] { mates, ok }, new[] { true, false }), Is.EqualTo(1));
        Assert.That(mates.Filter, Is.EqualTo(Flt.UninterestingContigs));
    }

    [Test]
    public void InconsistentlyClipped_Mate1MayExtendThreeBasesBeyondSplitRead_NotFour()
    {
        // filter_inconsistently_clipped.cpp: forward MATE1.end > SPLIT_READ.end + 3 is inconsistent.
        Frag Make(int mate1End) => F("r", A(0, 100, mate1End, true, "50M"), A(0, 200, 249, true, "30M20S"), A(0, 900, 919, true, "30S20M"));
        Frag three = Make(252), four = Make(253);
        Assert.That(OncologyAnalyzer.FilterArribaInconsistentlyClipped(new[] { three, four }), Is.EqualTo(1));
        Assert.That(three.Filter, Is.EqualTo(Flt.None));
        Assert.That(four.Filter, Is.EqualTo(Flt.InconsistentlyClipped));
    }

    [Test]
    public void SmallInsertSize_StartsWithinMaxOverhangOnOppositeStrands_Discards()
    {
        // filter_small_insert_size.cpp: opposite strands, same contig, |start1-start2| <= 5 or |end1-end2| <= 5.
        var five = F("a", A(0, 100, 149, true, "50M"), A(0, 105, 160, false, "56M"));
        var six = F("b", A(0, 100, 149, true, "50M"), A(0, 106, 160, false, "55M"));
        var sameStrand = F("c", A(0, 100, 149, true, "50M"), A(0, 102, 151, true, "50M"));
        Assert.That(OncologyAnalyzer.FilterArribaSmallInsertSize(new[] { five, six, sameStrand }), Is.EqualTo(2));
        Assert.That(five.Filter, Is.EqualTo(Flt.SmallInsertSize));
        Assert.That(six.Filter, Is.EqualTo(Flt.None));
    }

    [Test]
    public void LongGap_ReferenceSkipOf700000WithShortFlanks_Discards_ButNotWithLongFlankOrShorterGap()
    {
        // filter_long_gap.cpp: N >= 700000 with matching segments <= 15 on BOTH sides (indels ignored in the sums).
        Frag Make(string cigar) => F("r", A(0, 100, 149, true, "50M"), A(0, 100, 100 + 20 + 800000, false, cigar));
        Frag shortFlanks = Make("10M700000N10M"), longLeft = Make("20M700000N10M"), shorterGap = Make("10M699999N10M"), insertionCounts = Make("5M5I5M700000N15M");
        Assert.That(OncologyAnalyzer.FilterArribaLongGap(new[] { shortFlanks, longLeft, shorterGap, insertionCounts }), Is.EqualTo(2));
        Assert.That(shortFlanks.Filter, Is.EqualTo(Flt.LongGap));
        Assert.That(insertionCounts.Filter, Is.EqualTo(Flt.LongGap), "insertions do not add to the matching segment (5+5 = 10 <= 15; 15 <= 15)");
        Assert.That(longLeft.Filter, Is.EqualTo(Flt.None));
        Assert.That(shorterGap.Filter, Is.EqualTo(Flt.None));
    }

    [Test]
    public void SameGene_NormalOrientationInOneGene_Discards_ReverseOrderKept()
    {
        // filter_same_gene.cpp: common gene and forward mate1 starting before the end of the reverse mate2 = normal alignment => discard.
        var normal = F("a", A(0, 200, 249, true, "50M", "", G1), A(0, 800, 849, false, "50M", "", G1));
        var outward = F("b", A(0, 800, 849, true, "50M", "", G1), A(0, 200, 249, false, "50M", "", G1)); // forward mate downstream of the reverse mate
        var otherGenes = F("c", A(0, 200, 249, true, "50M", "", G1), A(0, 9100, 9149, false, "50M", "", G2));
        Assert.That(OncologyAnalyzer.FilterArribaSameGene(new[] { normal, outward, otherGenes }), Is.EqualTo(2));
        Assert.That(normal.Filter, Is.EqualTo(Flt.SameGene));
        Assert.That(outward.Filter, Is.EqualTo(Flt.None));
    }

    [Test]
    public void Hairpin_BreakpointInsideTheOtherAlignment_Discards()
    {
        // filter_hairpin.cpp: breakpoint1 = end of the forward mate1 (149) lies in the aligned segment 100..160 of mate2.
        var hairpin = F("a", A(0, 100, 149, true, "50M", "", G1), A(0, 100, 160, false, "61M", "", G1));
        var fine = F("b", A(0, 100, 149, true, "50M", "", G1), A(0, 300, 360, false, "61M", "", G1));
        Assert.That(OncologyAnalyzer.FilterArribaHairpin(new[] { hairpin, fine }), Is.EqualTo(1));
        Assert.That(hairpin.Filter, Is.EqualTo(Flt.Hairpin));
    }

    [Test]
    public void Homopolymer_SixIdenticalBasesAtTheBreakpoint_Discards_UnlessSpliced()
    {
        // filter_homopolymer.cpp: forward split read, preclipping 10: bases [4,10) and [10,16) are inspected; AAAAAA at [4,10) is a run of 6.
        string seq = "CGCGAAAAAACGTCGA" + new string('C', 24);
        Frag Make(string name, int start) => F(name, A(0, 100, 149, true, "50M"), A(0, start, start + 29, true, "10S30M", seq, G1), A(0, 900, 909, true, "30S10M"));
        var plain = Make("a", 2000);
        var index = new ExonIndex(new[] { new Exon { Gene = G1, Start = 100, End = 300, HasPreviousExon = true, HasNextExon = true }, new Exon { Gene = G1, Start = 2000, End = 2300, HasPreviousExon = true, HasNextExon = true } });
        var emptyIndex = new ExonIndex(Array.Empty<Exon>());
        var withoutExons = Make("a", 2000);
        Assert.That(OncologyAnalyzer.FilterArribaHomopolymer(new[] { withoutExons }, emptyIndex, 6), Is.EqualTo(0));
        Assert.That(withoutExons.Filter, Is.EqualTo(Flt.Homopolymer));
        // the split read starts at an exon start of its gene (a non-terminal exon): the breakpoint is a splice site => kept
        Assert.That(OncologyAnalyzer.FilterArribaHomopolymer(new[] { plain }, index, 6), Is.EqualTo(1));
        Assert.That(plain.Filter, Is.EqualTo(Flt.None));
        // homopolymer length 7 is not reached by a run of 6
        var seven = Make("b", 2000);
        Assert.That(OncologyAnalyzer.FilterArribaHomopolymer(new[] { seven }, emptyIndex, 7), Is.EqualTo(1));
    }

    [Test]
    public void Mismatches_FiveMismatchesIn100Bases_Discarded_FourKept_BinomialThreshold()
    {
        // filter_mismatches.cpp: P(k; n=100, p=0.01): k=4 -> 0.0149 (>= 0.01, kept), k=5 -> 0.0029 (< 0.01, discarded). Genome of 20 000 bases is far below 4^95.
        string reference = string.Concat(Enumerable.Range(0, 5000).Select(i => "ACGT"[(i * 7 + i / 3) % 4]));
        string Read(int mismatches)
        {
            char[] r = reference.Substring(1000, 100).ToCharArray();
            for (int i = 0; i < mismatches; i++)
            {
                r[10 + 15 * i] = r[10 + 15 * i] == 'A' ? 'C' : 'A';
            }

            return new string(r);
        }

        Frag Pair(string name, int mismatches) => F(name, A(0, 1000, 1099, true, "100M", Read(mismatches)), A(0, 3000, 3099, false, "100M", reference.Substring(3000, 100)));
        var assembly = new Dictionary<int, string> { [0] = reference };
        var four = Pair("a", 4);
        var five = Pair("b", 5);
        var zero = Pair("c", 0);
        Assert.That(OncologyAnalyzer.FilterArribaMismatches(new[] { four, five, zero }, assembly, new[] { true }), Is.EqualTo(2));
        Assert.That(five.Filter, Is.EqualTo(Flt.Mismatches));
        Assert.That(four.Filter, Is.EqualTo(Flt.None));
        Assert.That(zero.Filter, Is.EqualTo(Flt.None));
    }

    // The smallest genome at which test_mismatch_probability (filter_mismatches.cpp, x86-64 with 80-bit long double, executed for every size around the limit) discards an alignment with the P-value cut-off 0, i.e. by its last term,
    // 1 - pow(1 - genome / 4^matches, binomial coefficient) > 0.01. Double precision gave 1 for the first five (the original keeps these reads in smaller genomes) and 3108, 48475 and 532 for the next three (it discards them in smaller ones).
    [TestCase(77, 37, 32769)]
    [TestCase(77, 43, 9)]
    [TestCase(100, 60, 32769)]
    [TestCase(150, 110, 32769)]
    [TestCase(300, 260, 32769)]
    [TestCase(63, 25, 2049)]
    [TestCase(64, 24, 32769)]
    [TestCase(63, 26, 513)]
    public void Mismatches_RandomSequence_IsDiscardedFromTheGenomeSizeOfTheOriginalOn(int length, int mismatches, int genome)
    {
        Assert.That(Discards(length, mismatches, genome - 1), Is.False, "one base less");
        Assert.That(Discards(length, mismatches, genome), Is.True);
    }

    // From 131 mismatches in 300 bases on the product in calculate_binomial_coefficient is infinite, so that the binomial probability is infinite or NaN and below no cut-off, and 1 - genome / 4^169 is 1 in the original: it keeps such
    // reads with the default cut-off (executed). Double precision discarded them in a genome of any size.
    [TestCase(300, 130, true)]
    [TestCase(300, 131, false)]
    [TestCase(300, 200, false)]
    [TestCase(250, 138, false)]
    public void Mismatches_CoefficientOverflows_KeepsTheRead(int length, int mismatches, bool discarded) =>
        Assert.That(Discards(length, mismatches, 100_000, OncologyAnalyzer.DefaultArribaMismatchPvalueCutoff), Is.EqualTo(discarded));

    private static bool Discards(int length, int mismatches, int genome, float cutoff = 0)
    {
        string reference = new('A', length);
        Frag read = F("r", A(0, 0, length - 1, true, length + "M", new string('C', mismatches) + new string('A', length - mismatches)), A(0, 0, length - 1, false, length + "M", reference));
        return OncologyAnalyzer.FilterArribaMismatches([read], new Dictionary<int, string> { [0] = reference, [1] = new string('A', genome) }, [false, true], pvalueCutoff: cutoff) == 0;
    }

    [Test]
    public void Multimappers_BestScoringAlignmentSurvives_EventLosingAllReadsIsDiscarded()
    {
        // filter_multimappers.cpp: of read ,1 and ,2 the alignment with the higher score (matching bases) stays; the event that only had the loser loses its reads.
        string reference = string.Concat(Enumerable.Range(0, 2000).Select(i => "ACGT"[(i * 5 + i / 7) % 4]));
        var assembly = new Dictionary<int, string> { [0] = reference };
        string good = reference.Substring(100, 50);
        char[] bad = good.ToCharArray();
        for (int i = 0; i < 10; i++)
        {
            bad[i * 5] = bad[i * 5] == 'A' ? 'C' : 'A';
        }

        Frag Mk(string name, string seq, int start) => new()
        {
            Name = name, IsMultimapper = true,
            Alignments = new[] { A(0, start, start + 49, true, "50M", seq), A(0, 1000, 1049, false, "50M", reference.Substring(1000, 50)) }
        };
        var winner = Mk("r1,1", good, 100);
        var loser = Mk("r1,2", new string(bad), 100);
        var unique = Mk("r2", good, 100);
        var evWin = new Fev { Gene1 = G1, Gene2 = G2, DiscordantMates = 1, Breakpoint1 = 1, Breakpoint2 = 2 };
        evWin.DiscordantMateList.Add(winner);
        var evLose = new Fev { Gene1 = G2, Gene2 = G1, DiscordantMates = 1, Breakpoint1 = 3, Breakpoint2 = 4 };
        evLose.DiscordantMateList.Add(loser);
        int remaining = OncologyAnalyzer.FilterArribaMultimappers(new[] { winner, loser, unique }, new[] { evWin, evLose }, new ExonIndex(Array.Empty<Exon>()), assembly);
        Assert.That(remaining, Is.EqualTo(1));
        Assert.That(winner.Filter, Is.EqualTo(Flt.None));
        Assert.That(loser.Filter, Is.EqualTo(Flt.Multimappers));
        Assert.That(unique.Filter, Is.EqualTo(Flt.None), "a uniquely mapping read is never scored");
        Assert.That(evLose.Filter, Is.EqualTo(Flt.Multimappers));
        Assert.That(evLose.DiscordantMates, Is.EqualTo(0));
        Assert.That(evWin.DiscordantMates, Is.EqualTo(1));
    }

    [Test]
    public void ExonIndex_SpliceSite_NonTerminalExonBoundariesWithinTwoBases()
    {
        // annotation.cpp filter_exons_near_splice_site: the START of a non-first exon (UPSTREAM) / END of a non-last exon (DOWNSTREAM) within 2 bases is a splice site;
        // the start of the first and the end of the last exon of a non-coding transcript are not.
        var exons = new[]
        {
            new Exon { Gene = G1, Start = 200, End = 300, HasPreviousExon = false, HasNextExon = true },
            new Exon { Gene = G1, Start = 1000, End = 1100, HasPreviousExon = true, HasNextExon = false }
        };
        var index = new ExonIndex(exons);
        Assert.That(index.IsBreakpointSpliced(G1, Dir.Downstream, 302), Is.True);
        Assert.That(index.IsBreakpointSpliced(G1, Dir.Downstream, 303), Is.False);
        Assert.That(index.IsBreakpointSpliced(G1, Dir.Upstream, 998), Is.True);
        Assert.That(index.IsBreakpointSpliced(G1, Dir.Upstream, 202), Is.False, "first exon start is a transcript start, not a splice site");
        Assert.That(index.IsBreakpointSpliced(G1, Dir.Downstream, 1100), Is.False, "last exon end is a transcript end");
        Assert.That(index.IsBreakpointSpliced(G2, Dir.Downstream, 300), Is.False, "other gene");
    }

    [Test]
    public void ParseCigar_RoundTripsBamOperations()
    {
        var cigar = Aln.ParseCigar("5S10M2I3D100N4M6H");
        Assert.That(cigar.Select(e => (e.Operation, e.Length)), Is.EqualTo(new[]
        {
            (OncologyAnalyzer.ArribaCigarOperation.SoftClip, 5), (OncologyAnalyzer.ArribaCigarOperation.Match, 10), (OncologyAnalyzer.ArribaCigarOperation.Insertion, 2),
            (OncologyAnalyzer.ArribaCigarOperation.Deletion, 3), (OncologyAnalyzer.ArribaCigarOperation.ReferenceSkip, 100), (OncologyAnalyzer.ArribaCigarOperation.Match, 4),
            (OncologyAnalyzer.ArribaCigarOperation.HardClip, 6)
        }));
        Assert.Throws<FormatException>(() => Aln.ParseCigar("5Q"));
        Assert.That(A(0, 0, 0, true, "5S10M6H").PreClipping, Is.EqualTo(5));
        Assert.That(A(0, 0, 0, true, "5S10M6H").PostClipping, Is.EqualTo(6));
    }
}
