// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit A17) — Bismark aligner stage: in-silico C->T / G->A converted genome, the four
// strands (OT, OB, CTOT, CTOB), Bowtie 2 as the engine (the library's port) and Bismark's unique-best-hit rule, handing over to the caller.
// Oracles (TestData/Epigenetics):
//   bismark_aligner_oracle.tsv       — `bismark --bowtie2` v0.24.2 + bowtie2 2.5.2 on a 21.9 kb two-chromosome synthetic genome and 300 simulated
//                                      bisulfite reads (all four strands, mismatches, indels, N, repeats, chromosome ends, random and short reads);
//                                      directional, --non_directional and --pbat runs; per read status, chromosome, position, strand, CIGAR, AS, XS, MAPQ.
//   bismark_aligner_calls_oracle.tsv — bismark_methylation_extractor v0.24.2 on those SAM files (also --ignore 3 --ignore_3prime 2): per-cytosine counts.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); Langmead & Salzberg (2012) Nat Methods 9:357 (Bowtie 2).

using System.Globalization;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteAlignmentStatus = EpigeneticsAnalyzer.BisulfiteAlignmentStatus;
using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfiteRead = EpigeneticsAnalyzer.BisulfiteRead;
using BisulfiteReadAlignment = EpigeneticsAnalyzer.BisulfiteReadAlignment;
using BisulfiteReadInput = EpigeneticsAnalyzer.BisulfiteReadInput;
using BisulfiteStrand = EpigeneticsAnalyzer.BisulfiteStrand;
using MethylationSite = EpigeneticsAnalyzer.MethylationSite;
using MethylationType = EpigeneticsAnalyzer.MethylationType;

[TestFixture]
public class EpigeneticsAnalyzer_BisulfiteAlignment_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BisulfiteAlignment_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static List<string[]> Rows(string name) =>
        Resource(name).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToList();


    private static readonly Lazy<BisulfiteGenome> _genomeLazy = new(BuildGenome, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static BisulfiteGenome Genome() => _genomeLazy.Value;

    private static BisulfiteGenome BuildGenome()
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = line[1..].Trim();
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }
        chromosomes.Add(new(name!, sb.ToString()));
        return new BisulfiteGenome(chromosomes);
    }

    private static readonly Lazy<IReadOnlyList<BisulfiteReadInput>> _readsLazy = new(BuildReads, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static IReadOnlyList<BisulfiteReadInput> Reads() => _readsLazy.Value;

    private static IReadOnlyList<BisulfiteReadInput> BuildReads()
    {
        var lines = Resource("bismark_aligner_reads.fq").Split('\n');
        var reads = new List<BisulfiteReadInput>();
        for (int i = 0; i + 3 < lines.Length; i += 4)
            reads.Add(new BisulfiteReadInput(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static BisulfiteLibrary Library(string mode) => mode switch
    {
        "nd" => BisulfiteLibrary.NonDirectional,
        "pb" => BisulfiteLibrary.Pbat,
        _ => BisulfiteLibrary.Directional,
    };

    private static readonly Dictionary<string, IReadOnlyList<BisulfiteReadAlignment>> Cache = [];

    private static IReadOnlyList<BisulfiteReadAlignment> Align(string mode)
    {
        lock (Cache)
        {
            if (!Cache.TryGetValue(mode, out var result))
                Cache[mode] = result = EpigeneticsAnalyzer.AlignBisulfiteReads(
                    Genome(), Reads(), new BisulfiteAlignmentOptions { Library = Library(mode) });
            return result;
        }
    }

    private static string StatusName(BisulfiteAlignmentStatus s) => s switch
    {
        BisulfiteAlignmentStatus.Unique => "unique",
        BisulfiteAlignmentStatus.Ambiguous => "ambiguous",
        BisulfiteAlignmentStatus.Unaligned => "unaligned",
        _ => "nocontext",
    };

    // --- Bismark oracle -----------------------------------------------------------------------------------------------------------

    [TestCase("nd", 181, 42, 73, 4)]
    [TestCase("d", 125, 27, 145, 3)]
    [TestCase("pb", 58, 15, 226, 1)]
    public void Alignment_AllReads_EqualsBismarkDecisions(string mode, int unique, int ambiguous, int unaligned, int noContext)
    {
        var alignments = Align(mode);
        var rows = Rows("bismark_aligner_oracle.tsv").Where(r => r[0] == mode).ToList();
        Assert.That(rows, Has.Count.EqualTo(300));
        Assert.That(alignments, Has.Count.EqualTo(300));

        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            Assert.That(a.ReadName, Is.EqualTo(o[1]));
            if (o[2] == "nocontext")
            {
                // Bismark drops these reads silently (no SAM record, not in the unmapped/ambiguous files); the library keeps the alignment and the status.
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable) mismatches.Add($"{o[1]}: expected nocontext, got {StatusName(a.Status)}");
                continue;
            }

            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position + 1}|{a.Strand}|{a.Cigar}|{a.Score}|{a.SecondBestScore?.ToString() ?? "NA"}|{a.Mapq}"
                : StatusName(a.Status);
            string expected = o[2] == "unique" ? $"unique|{o[3]}|{o[4]}|{o[5]}|{o[6]}|{o[7]}|{o[8]}|{o[9]}" : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }

        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(10)));

        var report = EpigeneticsAnalyzer.SummarizeBisulfiteAlignments(alignments);
        Assert.That(report.Sequences, Is.EqualTo(300));
        Assert.That(report.UniqueBest, Is.EqualTo(unique + noContext), "Bismark: 'unique best hit' includes the reads later dropped for the context");
        Assert.That(report.Ambiguous, Is.EqualTo(ambiguous));
        Assert.That(report.Unaligned, Is.EqualTo(unaligned));
        Assert.That(report.ContextUnavailable, Is.EqualTo(noContext));
    }

    [Test]
    public void Alignment_NonDirectional_StrandCountsEqualBismarkReport()
    {
        // The Bismark report lists the unique reads per strand (CT/CT = OT, CT/GA = OB, GA/CT = CTOT, GA/GA = CTOB).
        var expected = Rows("bismark_aligner_oracle.tsv").Where(r => r[0] == "nd" && r[2] == "unique").GroupBy(r => r[5]).ToDictionary(g => g.Key, g => g.Count());
        var report = EpigeneticsAnalyzer.SummarizeBisulfiteAlignments(Align("nd"));
        Assert.Multiple(() =>
        {
            Assert.That(report.PerStrand[(int)BisulfiteStrand.OT], Is.EqualTo(expected["OT"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.OB], Is.EqualTo(expected["OB"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.CTOT], Is.EqualTo(expected["CTOT"]));
            Assert.That(report.PerStrand[(int)BisulfiteStrand.CTOB], Is.EqualTo(expected["CTOB"]));
            Assert.That(expected.Values.Sum(), Is.EqualTo(181));
        });
    }

    [Test]
    public void Alignment_OracleCorpus_ContainsGapsAmbiguityAndAllStrands()
    {
        // Guards the corpus: the oracle must exercise gapped reads (I and D), every strand, ties and the MAPQ tiers with and without a second-best hit.
        var unique = Rows("bismark_aligner_oracle.tsv").Where(r => r[0] == "nd" && r[2] == "unique").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(unique.Count(r => r[6].Contains('I')), Is.GreaterThanOrEqualTo(5));
            Assert.That(unique.Count(r => r[6].Contains('D')), Is.GreaterThanOrEqualTo(5));
            Assert.That(unique.Select(r => r[5]).Distinct().Count(), Is.EqualTo(4));
            Assert.That(unique.Count(r => r[8] != "NA"), Is.GreaterThanOrEqualTo(10), "reads with a second-best alignment");
            Assert.That(unique.Select(r => r[9]).Distinct().Count(), Is.GreaterThanOrEqualTo(8), "distinct MAPQ values");
        });
    }

    [TestCase("nd", false)]
    [TestCase("d", false)]
    [TestCase("pb", false)]
    [TestCase("nd_trim", true)]
    public void Calling_AfterAlignment_EqualsBismarkMethylationExtractor(string mode, bool trim)
    {
        var alignments = Align(mode == "nd_trim" ? "nd" : mode);
        var options = trim ? new BisulfiteCallingOptions { IgnoreFivePrime = 3, IgnoreThreePrime = 2 } : null;
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(Genome(), alignments, options: options);

        var expected = Rows("bismark_aligner_calls_oracle.tsv").Where(r => r[0] == mode)
            .ToDictionary(r => (r[1], int.Parse(r[2], CultureInfo.InvariantCulture), r[3]), r => $"{r[4]}:{r[5]}");
        var actual = new Dictionary<(string, int, string), string>();
        foreach (var (chromosome, list) in sites)
        {
            foreach (var s in list)
                actual[(chromosome, s.Position + 1, s.Type.ToString())] = $"{(int)Math.Round(s.MethylationLevel * s.Coverage)}:{s.Coverage}";
        }

        Assert.That(actual.Count, Is.EqualTo(expected.Count));
        var wrong = expected.Where(kv => !actual.TryGetValue(kv.Key, out var v) || v != kv.Value).Select(kv => $"{kv.Key}: expected {kv.Value}, got {(actual.TryGetValue(kv.Key, out var v2) ? v2 : "none")}").ToList();
        Assert.That(wrong, Is.Empty, string.Join("\n", wrong.Take(10)));
        Assert.That(expected.Values.Sum(v => int.Parse(v.Split(':')[1], CultureInfo.InvariantCulture)), Is.GreaterThan(500), "calls compared");
    }

    [Test]
    public void Calling_GappedReadsClassifyACytosineByTheirOwnContext_AsBismarkContextFilesDo()
    {
        // In the oracle, one cytosine (chr2:7611) receives calls in two contexts (a gapped read's read-aligned context differs from the true one); the caller reports one site per context.
        var expected = Rows("bismark_aligner_calls_oracle.tsv").Where(r => r[0] == "nd").GroupBy(r => (r[1], r[2])).Where(g => g.Count() > 1).ToList();
        Assert.That(expected, Has.Count.EqualTo(1));
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(Genome(), Align("nd"));
        foreach (var g in expected)
        {
            var found = sites[g.Key.Item1].Where(s => s.Position + 1 == int.Parse(g.Key.Item2, CultureInfo.InvariantCulture)).Select(s => s.Type.ToString()).OrderBy(x => x);
            Assert.That(found, Is.EqualTo(g.Select(r => r[3]).OrderBy(x => x)));
        }
    }

    [Test]
    public void Calling_EndToEndHelper_EqualsAlignThenCall()
    {
        var reads = Reads().Take(40).ToList();
        var viaHelper = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads(Genome(), reads, new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var viaSteps = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(
            Genome(), EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), reads, new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional }));
        Assert.That(viaHelper.Keys, Is.EquivalentTo(viaSteps.Keys));
        foreach (var key in viaSteps.Keys)
            Assert.That(viaHelper[key], Is.EqualTo(viaSteps[key]));
    }

    // --- Hand-built cases ---------------------------------------------------------------------------------------------------------

    private const string Chr =
        "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATC" +
        "AGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG";

    private static string TopStrandRead(string reference, int start, int length, IReadOnlySet<int> methylated) =>
        EpigeneticsAnalyzer.SimulateBisulfiteConversion(reference.Substring(start, length), methylated.Select(p => p - start).ToHashSet());

    [Test]
    public void Align_TopStrandRead_IsOtAtItsPosition()
    {
        var genome = new BisulfiteGenome("c", Chr);
        string read = TopStrandRead(Chr, 20, 50, new HashSet<int>());
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", read)]).Single();
        Assert.Multiple(() =>
        {
            Assert.That(a.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
            Assert.That(a.Strand, Is.EqualTo(BisulfiteStrand.OT));
            Assert.That((a.Chromosome, a.Position, a.ReferenceEnd, a.Cigar, a.Score), Is.EqualTo(("c", 20, 70, "50M", 0)));
            Assert.That(a.SecondBestScore, Is.Null);
            Assert.That(a.Mapq, Is.EqualTo(42));
            Assert.That(a.Read!.Value.ReverseStrand, Is.False);
            Assert.That(a.Read!.Value.ComplementaryStrand, Is.False);
        });
    }

    [Test]
    public void Align_BottomStrandRead_IsObInForwardOrientation()
    {
        var genome = new BisulfiteGenome("c", Chr);
        string forward = EpigeneticsAnalyzer.SimulateBisulfiteConversion(Chr.Substring(30, 50), new HashSet<int>(), reverseStrand: true);
        string read = SequenceExtensions.ReverseComplementAcgt(forward);
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", read)]).Single();
        Assert.Multiple(() =>
        {
            Assert.That(a.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
            Assert.That(a.Strand, Is.EqualTo(BisulfiteStrand.OB));
            Assert.That(a.Position, Is.EqualTo(30));
            Assert.That(a.Read!.Value.Sequence, Is.EqualTo(forward));
            Assert.That(a.Read!.Value.ReverseStrand, Is.True);
            Assert.That(a.Read!.Value.ComplementaryStrand, Is.False);
        });
    }

    [Test]
    public void Align_ComplementaryStrandReads_NeedNonDirectionalLibrary()
    {
        var genome = new BisulfiteGenome("c", Chr);
        // CTOT = reverse complement of a C->T converted top-strand fragment; CTOB = a G->A converted bottom-strand fragment read as is.
        string ctot = SequenceExtensions.ReverseComplementAcgt(TopStrandRead(Chr, 20, 50, new HashSet<int>()));
        string ctob = EpigeneticsAnalyzer.SimulateBisulfiteConversion(Chr.Substring(30, 50), new HashSet<int>(), reverseStrand: true);

        var directional = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("a", ctot), new BisulfiteReadInput("b", ctob)]);
        Assert.That(directional.Select(x => x.Status), Is.All.EqualTo(BisulfiteAlignmentStatus.Unaligned));

        var nd = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("a", ctot), new BisulfiteReadInput("b", ctob)],
            new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var pbat = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("a", ctot), new BisulfiteReadInput("b", ctob)],
            new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.Pbat });
        Assert.Multiple(() =>
        {
            foreach (var set in new[] { nd, pbat })
            {
                Assert.That(set[0].Strand, Is.EqualTo(BisulfiteStrand.CTOT));
                Assert.That(set[0].Position, Is.EqualTo(20));
                Assert.That(set[0].Read!.Value.ReverseStrand, Is.False);
                Assert.That(set[0].Read!.Value.ComplementaryStrand, Is.True);
                Assert.That(set[1].Strand, Is.EqualTo(BisulfiteStrand.CTOB));
                Assert.That(set[1].Position, Is.EqualTo(30));
                Assert.That(set[1].Read!.Value.ReverseStrand, Is.True);
                Assert.That(set[1].Read!.Value.ComplementaryStrand, Is.True);
            }
        });
    }

    [Test]
    public void Align_RepeatCopies_AreAmbiguousUnlessOneIsBetter()
    {
        string unit = "GACCTTAGGCAATTCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTC";
        var genome = new BisulfiteGenome("c", "TTGACTCAGTTAGGCATCCAGTACGTTAA" + unit + "ATGCCGTAAGTCCATGATTGCAACGTGGAATCCTGA" + unit + "GGATCTCATGCAAGTCCAGTT");
        var identical = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", unit.Substring(5, 45))]).Single();
        Assert.That(identical.Status, Is.EqualTo(BisulfiteAlignmentStatus.Ambiguous));
        Assert.That(identical.Read, Is.Null);

        // One copy carries a mismatch: the read of the other copy aligns uniquely, with the mismatching copy as second best (-6).
        var mutated = new BisulfiteGenome("c", "TTGACTCAGTTAGGCATCCAGTACGTTAA" + unit + "ATGCCGTAAGTCCATGATTGCAACGTGGAATCCTGA" + unit.Remove(20, 1).Insert(20, "T") + "GGATCTCATGCAAGTCCAGTT");
        string read = unit.Substring(5, 45);
        var unique = EpigeneticsAnalyzer.AlignBisulfiteReads(mutated, [new BisulfiteReadInput("r", read)]).Single();
        Assert.That(unique.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
        Assert.That(unique.Position, Is.EqualTo(29 + 5));
        Assert.That(unique.Score, Is.EqualTo(0));
        Assert.That(unique.SecondBestScore, Is.EqualTo(-6));
    }

    [Test]
    public void Align_ReadWithinTwoBasesOfChromosomeEnd_IsContextUnavailable()
    {
        var genome = new BisulfiteGenome("c", Chr);
        string last = TopStrandRead(Chr, Chr.Length - 40, 40, new HashSet<int>());
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", last)]).Single();
        Assert.That(a.Status, Is.EqualTo(BisulfiteAlignmentStatus.ContextUnavailable));
        Assert.That(a.Position, Is.EqualTo(Chr.Length - 40));
        // The discarded read contributes no call.
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(genome, [a]);
        Assert.That(sites["c"], Is.Empty);

        var inside = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", TopStrandRead(Chr, Chr.Length - 42, 40, new HashSet<int>()))]).Single();
        Assert.That(inside.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
    }

    [Test]
    public void Align_ReadsOnTwoChromosomes_ReportTheirChromosome()
    {
        var genome = new BisulfiteGenome([new("one", Chr[..120]), new("two", Chr[60..])]);
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(genome,
            [new BisulfiteReadInput("a", TopStrandRead(Chr, 0, 40, new HashSet<int>())), new BisulfiteReadInput("b", TopStrandRead(Chr, 130, 40, new HashSet<int>()))]);
        Assert.Multiple(() =>
        {
            Assert.That((a[0].Chromosome, a[0].Position), Is.EqualTo(("one", 0)));
            Assert.That((a[1].Chromosome, a[1].Position), Is.EqualTo(("two", 70)));
        });

        // A read spanning the junction of two chromosomes does not align: no alignment may straddle two chromosomes.
        var junction = new BisulfiteGenome([new("one", Chr[..100]), new("two", Chr[100..])]);
        string spanning = TopStrandRead(Chr, 80, 40, new HashSet<int>());
        Assert.That(EpigeneticsAnalyzer.AlignBisulfiteReads(junction, [new BisulfiteReadInput("s", spanning)]).Single().Status, Is.EqualTo(BisulfiteAlignmentStatus.Unaligned));
        Assert.That(EpigeneticsAnalyzer.AlignBisulfiteReads(new BisulfiteGenome("c", Chr), [new BisulfiteReadInput("s", spanning)]).Single().Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
    }

    [Test]
    public void Align_MethylatedAndConvertedCytosines_AreCalledAfterAlignment()
    {
        var genome = new BisulfiteGenome("c", Chr);
        var methylated = new HashSet<int> { 27, 38 };
        string read = TopStrandRead(Chr, 20, 50, methylated);
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads(genome, [new BisulfiteReadInput("r", read)])["c"];
        var direct = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(Chr, [new BisulfiteRead(read, 20)]).ToList();
        Assert.That(sites, Is.EqualTo(direct));
        Assert.That(sites.Single(s => s.Position == 27).MethylationLevel, Is.EqualTo(1.0));
        Assert.That(sites.Single(s => s.Position == 38).MethylationLevel, Is.EqualTo(1.0));
        Assert.That(sites.Where(s => s.Position is not (27 or 38)).Select(s => s.MethylationLevel), Is.All.EqualTo(0.0));
    }

    [Test]
    public void Align_LowerCaseAndSpacedNames_AreAccepted()
    {
        var genome = new BisulfiteGenome("c", Chr.ToLowerInvariant());
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("name with  spaces", TopStrandRead(Chr, 10, 40, new HashSet<int>()).ToLowerInvariant())]).Single();
        Assert.That(a.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
        Assert.That(a.ReadName, Is.EqualTo("name with  spaces"));
    }

    [Test]
    public void Align_ScoreMinOption_ChangesWhichReadsAlign()
    {
        var genome = new BisulfiteGenome("c", Chr);
        char[] read = TopStrandRead(Chr, 20, 50, new HashSet<int>()).ToCharArray();
        // Two substitutions (6 each) = score -12, below -10 (L,0,-0.2 over 50 nt); the seed [27,49) stays clean, so Bowtie 2's multiseed step finds the read.
        foreach (int i in new[] { 2, 24 })
            read[i] = read[i] == 'A' ? 'G' : 'A';
        var strict = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", new string(read))]).Single();
        var relaxed = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", new string(read))],
            new BisulfiteAlignmentOptions { ScoreMin = new SequenceAssembler.BowtieFunction('L', 0, -0.6) }).Single();
        Assert.That(strict.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unaligned));
        Assert.That(relaxed.Status, Is.EqualTo(BisulfiteAlignmentStatus.Unique));
        Assert.That(relaxed.Score, Is.EqualTo(-12));
    }

    [Test]
    public void Align_InvalidArguments_Throw()
    {
        var genome = new BisulfiteGenome("c", Chr);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(null!, []));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(genome, null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", "ACGT", "II")]));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(genome, [new BisulfiteReadInput("r", "ACGT")],
                new BisulfiteAlignmentOptions { ScoreMin = new SequenceAssembler.BowtieFunction('G', 20, 8) }));
            Assert.Throws<ArgumentException>(() => new BisulfiteGenome([new("a", "ACGT"), new("a", "ACGT")]));
            Assert.Throws<ArgumentException>(() => new BisulfiteGenome([new("a", "")]));
            Assert.Throws<KeyNotFoundException>(() => genome.GetChromosome("zz"));
            Assert.That(EpigeneticsAnalyzer.AlignBisulfiteReads(genome, []), Is.Empty);
        });
    }

    // --- Gapped reads handed to the caller (CIGAR) --------------------------------------------------------------------------------

    [Test]
    public void GappedRead_ContextIsReadFromTheReadAlignedGenome_AsBismarkDoes()
    {
        // Perl oracle (Bismark methylation_call run unmodified on the pseudo-genome Bismark builds for 3M1D5M): read ATCACTTT, genomic ATCACTTT+GG
        // gives "..H.H..." — the C before the deleted G of the CpG ATCGAC... is called CHH, not CpG (the deleted base is not in the read-aligned string).
        const string reference = "ATCGACTTTGG";
        var read = new BisulfiteRead("ATCACTTT", 0) { Cigar = "3M1D5M" };
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(reference, [read]).ToList();
        Assert.That(sites.Select(s => (s.Position, s.Type, s.MethylationLevel, s.Coverage)),
            Is.EqualTo(new[] { (2, MethylationType.CHH, 1.0, 1), (5, MethylationType.CHH, 1.0, 1) }));

        // The same read without the deletion (ungapped) sees the true reference context.
        var ungapped = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(reference, [new BisulfiteRead("ATCGACTT", 0)]).ToList();
        Assert.That(ungapped.Select(s => (s.Position, s.Type)), Is.EqualTo(new[] { (2, MethylationType.CpG), (5, MethylationType.CHH) }));
    }

    [Test]
    public void GappedRead_InsertedBasesMakeNoCallAndMarkTheContextUnknown()
    {
        // Read A T C X A C T T with the inserted X (2M... CIGAR 3M1I4M): the C at 2 is followed by the inserted base, Bismark's pad X => unknown context, no call.
        var read = new BisulfiteRead("ATCCACTT", 0) { Cigar = "3M1I4M" };
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ATCACTTTGG", [read]).ToList();
        Assert.That(sites.Select(s => s.Position), Is.EqualTo(new[] { 4 }));
    }

    [Test]
    public void GappedRead_TrimmingCountsCyclesOfTheWholeRead()
    {
        var read = new BisulfiteRead("ATCACTTT", 0) { Cigar = "3M1D5M" };
        var trimmed = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ATCGACTTTGG", [read], null, new BisulfiteCallingOptions { IgnoreFivePrime = 3 }).ToList();
        Assert.That(trimmed.Select(s => s.Position), Is.EqualTo(new[] { 5 }));
    }

    [TestCase("")]
    [TestCase("8")]
    [TestCase("8X")]
    [TestCase("3M1D4M")]
    [TestCase("0M8M")]
    [TestCase("4S4I")]
    [TestCase("M8")]
    public void GappedRead_InvalidCigar_Throws(string cigar)
    {
        var read = new BisulfiteRead("ATCACTTT", 0) { Cigar = cigar };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ATCGACTTTGG", [read]).ToList());
    }

    // R2-A5 (F82): gapped mates are called like Bismark's extractor does (equal to `bismark_methylation_extractor -p` in the paired oracle tests);
    // an all-match CIGAR is the ungapped read, and a malformed CIGAR still throws.
    [Test]
    public void GappedRead_InPairedEndCalling_AllMatchCigarEqualsTheUngappedPair()
    {
        var plain = new EpigeneticsAnalyzer.BisulfiteReadPair(new BisulfiteRead("ATCACTTT", 0), new BisulfiteRead("ATCACTTT", 0, ReverseStrand: false));
        var cigar = new EpigeneticsAnalyzer.BisulfiteReadPair(new BisulfiteRead("ATCACTTT", 0) { Cigar = "8M" }, new BisulfiteRead("ATCACTTT", 0, ReverseStrand: false) { Cigar = "8M" });
        var expected = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs("ATCGACTTTGG", [plain]).ToList();
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs("ATCGACTTTGG", [cigar]).ToList(), Is.EqualTo(expected));
        var bad = new EpigeneticsAnalyzer.BisulfiteReadPair(new BisulfiteRead("ATCACTTT", 0) { Cigar = "3M1D4M" }, new BisulfiteRead("ATCACTTT", 0, ReverseStrand: false));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs("ATCGACTTTGG", [bad]).ToList());
    }
    // R4-A2 (F152): the converted genomes are indexed once (Bowtie2ReferenceIndex), not per read. A 5 Mb genome with 2,000 reads used to rebuild a 5 Mb index per read and
    // instance (hours); with the shared index it completes in seconds. Reads are exact 50-mers of the top strand, so each must map uniquely to its origin.
    [Test, CancelAfter(300000)]
    public void LargeGenome_ManyReads_IndexBuiltOnce_ReadsMapToTheirOrigin()
    {
        var rng = new Random(20261229);
        var chars = new char[5_000_000];
        for (int i = 0; i < chars.Length; i++) chars[i] = "ACGT"[rng.Next(4)];
        string chromosome = new(chars);
        var genome = new BisulfiteGenome("chrBig", chromosome);
        var starts = Enumerable.Range(0, 2000).Select(_ => rng.Next(100, chars.Length - 200)).ToArray();
        var reads = starts.Select((p, i) => new BisulfiteReadInput($"r{i}", chromosome.Substring(p, 50).Replace('C', 'T'))).ToList();

        var sw = System.Diagnostics.Stopwatch.StartNew();
        var result = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, reads);
        sw.Stop();

        Assert.That(sw.Elapsed.TotalSeconds, Is.LessThan(240));
        int unique = 0;
        for (int i = 0; i < result.Count; i++)
        {
            if (result[i].Status != BisulfiteAlignmentStatus.Unique) continue;
            unique++;
            Assert.That(result[i].Position, Is.EqualTo(starts[i]), $"read {i}");
        }
        Assert.That(unique, Is.GreaterThan(1900));
    }
}
