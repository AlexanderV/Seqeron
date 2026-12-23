// ONCO-FUSION-001 — Arriba event-level filters (review campaign 2026-09, B23, WP8 / A1-9, A1-11).
// The expected values come from EXECUTING the original Arriba v2.5.1 code (suhrig/arriba 02bfd7d, source/): filter_homologs.cpp (is_homolog and the
// second stage), select_best.cpp, merge_adjacent_fusions.cpp, filter_relative_support.cpp (estimate_expected_fusions + filter), filter_non_coding_neighbors.cpp,
// filter_intragenic_both_exonic.cpp (+ annotation.cpp get_spliced_distance), filter_min_support.cpp, filter_both_intronic.cpp, filter_short_anchor.cpp,
// recover_many_spliced.cpp, recover_isoforms.cpp, compiled with g++ -O1 against a stub of htslib's sam.h and run in Arriba's order on random gene sets
// (planted homologous copies on both strands with 0-10 % substitutions and N masking, clusters of adjacent breakpoints, internal tandem duplications,
// large cases that reach the empirical e-value branches). Data: TestData/Oncology/arriba_event_filters_oracle.tsv.gz (generator gen8.py, harness
// harness8.cpp, merge combine.py next to it). Each case lists the events in the iteration order of Arriba's unordered_map and the state after every stage.
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.Globalization;
using System.IO.Compression;
using Gene = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaGene;
using Fev = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaFusionEvent;
using Flt = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArribaFilter;
using Dir = Seqeron.Genomics.Oncology.OncologyAnalyzer.BreakpointDirection;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaEventFilters_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Oncology.arriba_event_filters_oracle.tsv.gz";
    private static readonly string[] Stages =
    {
        "merge_adjacent", "evalue", "non_coding_neighbors", "intragenic_exonic", "min_support", "relative_support", "intronic",
        "select_best", "many_spliced", "short_anchor", "end_to_end", "homologs", "select_best2", "isoforms"
    };

    private sealed class Case
    {
        public int Number;
        public float MappedReads, Identity, EvalueCutoff, ExonicFraction;
        public int Padding, MinSupport, MinSplicedEvents, MinAnchor, MaxItd;
        public Dictionary<int, Gene> Genes = new();
        public Dictionary<int, string> Sequences = new();
        public List<Fev> Input = new();
        public List<int> Order = new();
        public Dictionary<int, int> SplicedDistance = new();
        public Dictionary<int, float> IntronicFraction = new();
        public List<(int A, int B, bool Homolog)> Homologs = new();
        public List<(string Stage, int Remaining, List<(int Idx, string Filter, int S1, int S2, float EValue)> Rows)> Snapshots = new();
    }

    private static float ParseFloat(string t) => t switch
    {
        "inf" => float.PositiveInfinity,
        "-inf" => float.NegativeInfinity,
        "nan" or "-nan" => float.NaN,
        _ => float.Parse(t, CultureInfo.InvariantCulture)
    };

    private static List<Case> Load()
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaEventFilters_Tests).Assembly.GetManifestResourceStream(Resource)
            ?? throw new InvalidOperationException($"Embedded resource '{Resource}' not found.");
        using var gz = new GZipStream(raw, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var cases = new List<Case>();
        Case? cur = null;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] t = line.Split('\t');
            switch (t[0])
            {
                case "CASE":
                    cur = new Case
                    {
                        Number = cases.Count,
                        MappedReads = ParseFloat(t[1]),
                        Padding = I(t[2]),
                        Identity = ParseFloat(t[3]),
                        EvalueCutoff = ParseFloat(t[4]),
                        ExonicFraction = ParseFloat(t[5]),
                        MinSupport = int.Parse(t[6], CultureInfo.InvariantCulture),
                        MinSplicedEvents = int.Parse(t[7], CultureInfo.InvariantCulture),
                        MinAnchor = int.Parse(t[8], CultureInfo.InvariantCulture),
                        MaxItd = int.Parse(t[9], CultureInfo.InvariantCulture)
                    };
                    break;
                case "GENE":
                    cur!.Genes[I(t[1])] = new Gene
                    {
                        Contig = I(t[2]), Start = I(t[3]), End = I(t[4]), ForwardStrand = t[5] == "1",
                        IsProteinCoding = t[6] == "1", IsDummy = t[7] == "1", ExonicLength = I(t[8]), Name = "G" + t[1]
                    };
                    break;
                case "GSEQ":
                    cur!.Sequences[I(t[1])] = t[2];
                    break;
                case "FUS":
                    cur!.Input.Add(new Fev
                    {
                        Gene1 = cur.Genes[I(t[1])], Gene2 = cur.Genes[I(t[2])], Contig1 = I(t[3]), Contig2 = I(t[4]),
                        Breakpoint1 = I(t[5]), Breakpoint2 = I(t[6]),
                        Direction1 = t[7] == "1" ? Dir.Upstream : Dir.Downstream, Direction2 = t[8] == "1" ? Dir.Upstream : Dir.Downstream,
                        SplitReads1 = I(t[9]), SplitReads2 = I(t[10]), DiscordantMates = I(t[11]),
                        Spliced1 = t[12] == "1", Spliced2 = t[13] == "1", Exonic1 = t[14] == "1", Exonic2 = t[15] == "1",
                        AnchorStart1 = I(t[16]), AnchorStart2 = I(t[17]), SplitReadList1Count = I(t[18]), SplitReadList2Count = I(t[19]),
                        HasExonicSplitRead = t[20] == "1" && I(t[18]) + I(t[19]) > 0,
                        HasExonicDiscordantRead = t[20] == "1"
                    });
                    break;
                case "ORDER":
                    cur!.Order = t.Skip(1).Select(I).ToList();
                    break;
                case "SD":
                    cur!.SplicedDistance[I(t[1])] = I(t[2]);
                    break;
                case "IF":
                    cur!.IntronicFraction[I(t[1])] = ParseFloat(t[2]);
                    break;
                case "H":
                    cur!.Homologs.Add((I(t[1]), I(t[2]), t[3] == "1"));
                    break;
                case "STAGE":
                    cur!.Snapshots.Add((t[1], I(t[2]), new()));
                    break;
                case "S":
                    cur!.Snapshots[^1].Rows.Add((I(t[1]), t[2], I(t[3]), I(t[4]), ParseFloat(t[5])));
                    break;
                case "ENDCASE":
                    cases.Add(cur!);
                    cur = null;
                    break;
            }
        }

        return cases;

        static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);
    }

    private static readonly Lazy<List<Case>> Cases = new(Load);

    private static Flt ParseFilter(string name) => name == "-" ? Flt.None : Enum.Parse<Flt>(name.Replace("_", ""), ignoreCase: true);

    private static void AssertSnapshot(Case c, (string Stage, int Remaining, List<(int Idx, string Filter, int S1, int S2, float EValue)> Rows) snap, int remaining, bool checkRemaining)
    {
        if (checkRemaining)
        {
            Assert.That(remaining, Is.EqualTo(snap.Remaining), $"case {c.Number} stage {snap.Stage}: remaining");
        }

        foreach (var (idx, filter, s1, s2, ev) in snap.Rows)
        {
            Fev e = c.Input[idx];
            string where = $"case {c.Number} stage {snap.Stage} event {idx}";
            Assert.That(e.Filter, Is.EqualTo(ParseFilter(filter)), where + " filter");
            Assert.That(e.SplitReads1, Is.EqualTo(s1), where + " split_reads1");
            Assert.That(e.SplitReads2, Is.EqualTo(s2), where + " split_reads2");
            if (float.IsNaN(ev))
            {
                Assert.That(float.IsNaN(e.EValue), Is.True, where + " e-value NaN");
            }
            else
            {
                Assert.That(BitConverter.SingleToInt32Bits(e.EValue), Is.EqualTo(BitConverter.SingleToInt32Bits(ev)), where + $" e-value {e.EValue:R} vs {ev:R}");
            }
        }
    }

    [Test]
    public void Dataset_HasExpectedShape()
    {
        Assert.That(Cases.Value, Has.Count.EqualTo(43));
        int homologPairs = Cases.Value.Sum(c => c.Homologs.Count(h => h.Homolog));
        int homologFiltered = Cases.Value.Sum(c => c.Snapshots.Single(s => s.Stage == "homologs").Rows.Count(r => r.Filter == "homologs"));
        Assert.That(homologPairs, Is.GreaterThan(80), "homologous gene pairs executed");
        Assert.That(homologFiltered, Is.GreaterThan(50), "events removed by the homolog stage");
    }

    [Test]
    public void IsArribaHomolog_MatchesExecutedArriba_ForEveryGenePair()
    {
        foreach (Case c in Cases.Value)
        {
            foreach (var (a, b, expected) in c.Homologs)
            {
                bool actual = OncologyAnalyzer.IsArribaHomolog(c.Genes[a], c.Genes[b], g => c.Sequences[int.Parse(g.Name![1..], CultureInfo.InvariantCulture)], c.Identity);
                Assert.That(actual, Is.EqualTo(expected), $"case {c.Number} genes {a}/{b}");
            }
        }
    }

    // Arriba builds ONE k-mer index (arriba.cpp L548-552, make_kmer_index) and passes it to filter_homologs and filter_mismappers. The oracle did the same, so the overloads that take
    // the index of the run must give the values of the executed original too: the genes are put back at their positions on their contigs (everything else is N).
    private static (OncologyAnalyzer.ArribaKmerIndex Index, Dictionary<int, string> Assembly) SharedIndex(Case c)
    {
        var assembly = new Dictionary<int, string>();
        foreach (var contig in c.Genes.GroupBy(g => g.Value.Contig))
        {
            char[] bases = Enumerable.Repeat('N', contig.Max(g => g.Value.Start + c.Sequences[g.Key].Length)).ToArray();
            foreach (var (id, gene) in contig)
            {
                c.Sequences[id].CopyTo(0, bases, gene.Start, c.Sequences[id].Length);
            }

            assembly[contig.Key] = new string(bases);
        }

        return (new OncologyAnalyzer.ArribaKmerIndex(c.Input, assembly, c.Padding), assembly);
    }

    [Test]
    public void IsArribaHomolog_WithTheIndexOfTheRun_MatchesExecutedArriba_ForEveryGenePair()
    {
        int pairs = 0;
        foreach (Case c in Load())
        {
            var (kmerIndex, assembly) = SharedIndex(c);
            foreach (var (a, b, expected) in c.Homologs)
            {
                Assert.That(OncologyAnalyzer.IsArribaHomolog(c.Genes[a], c.Genes[b], kmerIndex, assembly, c.Identity), Is.EqualTo(expected), $"case {c.Number} genes {a}/{b}");
                pairs++;
            }
        }

        Assert.That(pairs, Is.EqualTo(1952));
    }

    [Test]
    public void Pipeline_MatchesExecutedArriba_AfterEveryStage([Values] bool indexOfTheRun)
    {
        foreach (Case c in Load())
        {
            var ordered = c.Order.Select(i => c.Input[i]).ToList();
            var index = c.Input.Select((e, i) => (e, i)).ToDictionary(x => x.e, x => x.i, ReferenceEqualityComparer.Instance as IEqualityComparer<Fev>);
            Func<Gene, string> seq = g => c.Sequences[int.Parse(g.Name![1..], CultureInfo.InvariantCulture)];
            Func<Fev, int> sd = e => c.SplicedDistance[index[e]];

            AssertSnapshot(c, c.Snapshots[0], 0, false);
            foreach (string stage in Stages)
            {
                var snap = c.Snapshots.Single(s => s.Stage == stage);
                int remaining = 0;
                bool check = true;
                switch (stage)
                {
                    case "merge_adjacent": remaining = OncologyAnalyzer.MergeAdjacentFusions(ordered, 5, c.MaxItd); break;
                    case "evalue": OncologyAnalyzer.EstimateExpectedFusions(ordered, (ulong)c.MappedReads, sd); check = false; break;
                    case "non_coding_neighbors": remaining = OncologyAnalyzer.FilterArribaNonCodingNeighbors(ordered); break;
                    case "intragenic_exonic": remaining = OncologyAnalyzer.FilterArribaIntragenicBothExonic(ordered, sd, c.ExonicFraction); break;
                    case "min_support": remaining = OncologyAnalyzer.FilterArribaMinSupport(ordered, c.MinSupport); break;
                    case "relative_support": remaining = OncologyAnalyzer.FilterArribaRelativeSupport(ordered, c.EvalueCutoff); break;
                    case "intronic": remaining = OncologyAnalyzer.FilterArribaBothIntronic(ordered); break;
                    case "select_best": remaining = OncologyAnalyzer.SelectMostSupportedBreakpoints(ordered); break;
                    case "many_spliced": remaining = OncologyAnalyzer.RecoverManySpliced(ordered, c.MinSplicedEvents); break;
                    case "short_anchor": remaining = OncologyAnalyzer.FilterArribaShortAnchor(ordered, c.MinAnchor); break;
                    case "end_to_end": remaining = OncologyAnalyzer.FilterArribaEndToEnd(ordered, g => c.IntronicFraction[int.Parse(g.Name![1..], CultureInfo.InvariantCulture)]); break;
                    case "homologs" when indexOfTheRun:
                        var (kmerIndex, assembly) = SharedIndex(c); // built from the events that are left, just before this filter
                        remaining = OncologyAnalyzer.FilterArribaHomologs(ordered, kmerIndex, assembly, c.Identity);
                        break;
                    case "homologs": remaining = OncologyAnalyzer.FilterArribaHomologs(ordered, seq, c.Identity); break;
                    case "select_best2": remaining = OncologyAnalyzer.SelectMostSupportedBreakpoints(ordered); break;
                    case "isoforms": remaining = OncologyAnalyzer.RecoverIsoforms(ordered); break;
                }

                AssertSnapshot(c, snap, remaining, check);
            }
        }
    }

    // ----- low_entropy (filter_low_entropy.cpp executed on 1 500 random fragments) ------------------------------------------------------

    [Test]
    public void IsLowEntropyFragment_MatchesExecutedArriba()
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaEventFilters_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.arriba_low_entropy_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var mates = new List<OncologyAnalyzer.ArribaAlignedRead>();
        int mateCount = 0, fragments = 0, discarded = 0;
        float content = 0;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] t = line.Split(' ');
            if (t[0] == "R")
            {
                mateCount = int.Parse(t[1], CultureInfo.InvariantCulture);
                content = float.Parse(t[2], CultureInfo.InvariantCulture);
                mates.Clear();
            }
            else if (t[0] == "M")
            {
                mates.Add(new(t[1], int.Parse(t[2], CultureInfo.InvariantCulture), int.Parse(t[3], CultureInfo.InvariantCulture), t[4] == "1"));
            }
            else if (t[0] == "E")
            {
                Assert.That(mates, Has.Count.EqualTo(mateCount));
                bool actual = OncologyAnalyzer.IsLowEntropyFragment(mates[0], mates[1], mateCount == 3 ? mates[2] : null, 3, content);
                Assert.That(actual, Is.EqualTo(t[1] == "1"), $"fragment {fragments}");
                fragments++;
                discarded += t[1] == "1" ? 1 : 0;
            }
        }

        Assert.That(fragments, Is.EqualTo(1500));
        Assert.That(discarded, Is.InRange(300, 1200), "both outcomes are exercised");
    }

    [Test]
    public void IsLowEntropyFragment_PolyA_Discarded_RandomSequence_Kept()
    {
        var polyA = new OncologyAnalyzer.ArribaAlignedRead(new string('A', 60), 0, 0, true);
        var random = new OncologyAnalyzer.ArribaAlignedRead("ACGTTGCAAGCTTCGATCGGATCCATGCAATGCCGTAAGCTAGGCTTAACGGATCGATTCGAGC", 0, 0, true);
        Assert.That(OncologyAnalyzer.IsLowEntropyFragment(random, polyA), Is.True);
        Assert.That(OncologyAnalyzer.IsLowEntropyFragment(random, random), Is.False);
    }

    // ----- DetectFusions wiring (opt-in Arriba homologs stage) ---------------------------------------------------------------------------

    private static string RandomDna(int seed, int length)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static OncologyAnalyzer.FusionCandidate Candidate(string a, string b, (long s, long e) ga, (long s, long e) gb, int split, int disc) => new(
        a, b, split, 0, disc,
        Geometry: new OncologyAnalyzer.FusionBreakpointGeometry(
            "c1", ga.s + 50, Dir.Downstream, ga.s, ga.e, true,
            "c1", gb.s + 50, Dir.Upstream, gb.s, gb.e, true, Gene1Name: a, Gene2Name: b));

    [Test]
    public void DetectFusions_ArribaHomologs_OptIn_RemovesWeakerEventOfHomologousPartner()
    {
        // B and C carry the same 300 bp sequence (homologs); A is unrelated. A--B (5 reads) and A--C (2 reads) share gene A.
        string shared = RandomDna(1, 300);
        var seqs = new Dictionary<string, string>
        {
            ["A"] = RandomDna(2, 300) + RandomDna(3, 40),
            ["B"] = shared + RandomDna(4, 40),
            ["C"] = shared + RandomDna(5, 40),
        };
        var ab = Candidate("A", "B", (1000, 1300), (5000, 5300), 5, 2);
        var ac = Candidate("A", "C", (1000, 1300), (9000, 9300), 2, 1);
        var thresholds = new OncologyAnalyzer.FusionDetectionThresholds(1, 2, 5);

        var off = OncologyAnalyzer.DetectFusions(new[] { ab, ac }, thresholds, new OncologyAnalyzer.FusionFilterOptions(ApplyRtArtifactFilter: false));
        Assert.That(off.Select(c => c.Gene3Prime), Is.EquivalentTo(new[] { "B", "C" }), "stage is off by default");

        var on = OncologyAnalyzer.DetectFusions(new[] { ab, ac }, thresholds,
            new OncologyAnalyzer.FusionFilterOptions(ApplyRtArtifactFilter: false, ArribaGeneSequence: g => seqs.GetValueOrDefault(g)));
        Assert.That(on.Select(c => c.Gene3Prime), Is.EqualTo(new[] { "B" }), "the weaker event of the homologous partner is discarded");
    }

    [Test]
    public void DetectFusions_ArribaHomologs_DirectHomologPair_Removed_UnknownSequence_Kept()
    {
        string shared = RandomDna(7, 300);
        var seqs = new Dictionary<string, string> { ["X"] = shared + RandomDna(8, 40), ["Y"] = shared + RandomDna(9, 40) };
        var xy = Candidate("X", "Y", (1000, 1300), (5000, 5300), 4, 2);
        var thresholds = new OncologyAnalyzer.FusionDetectionThresholds(1, 2, 5);
        var opts = new OncologyAnalyzer.FusionFilterOptions(ApplyRtArtifactFilter: false, ArribaGeneSequence: g => seqs.GetValueOrDefault(g));
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { xy }, thresholds, opts), Is.Empty);

        var unknown = new OncologyAnalyzer.FusionFilterOptions(ApplyRtArtifactFilter: false, ArribaGeneSequence: _ => null);
        Assert.That(OncologyAnalyzer.DetectFusions(new[] { xy }, thresholds, unknown), Has.Count.EqualTo(1));
    }
}
