using System.Globalization;
using System.Text.RegularExpressions;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Tests.Properties;
using Seqeron.Genomics.Tests.Unit.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations of the fusion functions that were ported from Arriba v2.5.1, AGFusion and STAR-Fusion (ONCO-FUSION-001 to 003). Every relation follows from the source of the original or from the documentation of the function:
/// <list type="bullet">
/// <item><see cref="RunArriba(IEnumerable{ValueTuple{string, string}}, FusionGeneAnnotation, ValueTuple{SequenceIO.SamHeader, IEnumerable{SequenceIO.SamRecord}}, ValueTuple{SequenceIO.SamHeader, IEnumerable{SequenceIO.SamRecord}}?, ArribaOptions?)"/>:
/// contig names count without <c>chr</c> (<c>removeChr</c>); the fragments are kept in a <c>std::map</c> by read name, so the order of the reads in the file has no effect; a blacklist or a list of known fusions is a set of rules; a further contig without reads changes nothing.</item>
/// <item>Filters that look at one event at a time (<c>filter_min_support.cpp</c>, <c>filter_short_anchor.cpp</c>, ...) do not depend on the order of the events, and no filter depends on the origin of the coordinates.</item>
/// <item><c>mark_genomic_support</c>: a structural variant has no first and second side, and the list of variants has no order.</item>
/// <item>Fusion transcripts are read from the transcribed strand: the same genes on the other strand of the contigs, or further along them, give the same transcripts. GTF and GFF3 describe the same genes.</item>
/// <item>STAR-Fusion: the evidence of the reads is added up, so without the removal of duplicates the order of the reads has no effect.</item>
/// </list>
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Oncology")]
public class OncologyArribaMetamorphicTests
{
    // ------------------------------------------------------------------------------------------------ whole runs

    private static (SequenceIO.SamHeader, IEnumerable<SequenceIO.SamRecord>) Sam(string text) => SequenceIO.ReadSam(new StringReader(text));

    private static (string[] Rows, string[] Discarded) Run(IEnumerable<(string, string)> assembly, string gtf, string alignments, string chimeric, ArribaOptions options)
    {
        ArribaRun run = RunArriba(assembly, GffParser.Parse(gtf, GffParser.GffFormat.GTF), Sam(alignments), chimeric.Length == 0 ? null : Sam(chimeric), options);
        return ([.. GetArribaOutputLines(run)], [.. GetArribaOutputLines(run, discarded: true).Order(StringComparer.Ordinal)]); // the discarded events are in the order of a hash table with the contig numbers in the key
    }

    /// <summary>Compares the output of every stored input with that of the changed input.</summary>
    private static void AssertSameRows(Func<ArribaPipelineOracle.Input, Random, (string[] Rows, string[] Discarded)> changed, Func<string, string>? normalize = null)
    {
        normalize ??= line => line;
        int rows = 0;
        Assert.Multiple(() =>
        {
            foreach ((string name, ArribaPipelineOracle.Input input) in ArribaPipelineOracle.StoredInputs.Value)
            {
                (string[] expected, string[] expectedDiscarded) = Run(input.Assembly, input.Gtf, input.Alignments, input.ChimericAlignments, input.Options);
                (string[] actual, string[] actualDiscarded) = changed(input, new Random(StableSeed(name)));
                Assert.That(actual.Select(normalize), Is.EqualTo(expected.Select(normalize)), name);
                Assert.That(actualDiscarded.Select(normalize), Is.EqualTo(expectedDiscarded.Select(normalize)), name + " discarded");
                rows += expected.Length + expectedDiscarded.Length - 2;
            }
        });
        Assert.That((ArribaPipelineOracle.StoredInputs.Value.Count, rows), Is.EqualTo((56, 2796)), "inputs and lines compared");
    }

    private static int StableSeed(string text) => text.Aggregate(17, (hash, c) => unchecked((hash * 31) + c));

    private static readonly Regex Numbered = new("^(chr)?([0-9]+|X|Y)$", RegexOptions.CultureInvariant);

    private static string Rename(string contig) => Numbered.Match(contig) is { Success: true } m ? (m.Groups[1].Success ? "" : "chr") + m.Groups[2].Value : contig;

    private static string RenameField(string line, char separator, params int[] columns)
    {
        string[] fields = line.Split(separator);
        foreach (int column in columns.Where(c => c < fields.Length))
        {
            fields[column] = Rename(fields[column]);
        }

        return string.Join(separator, fields);
    }

    private static string RenameSam(string line)
    {
        if (line.StartsWith("@SQ", StringComparison.Ordinal))
        {
            return string.Join('\t', line.Split('\t').Select(f => f.StartsWith("SN:", StringComparison.Ordinal) ? "SN:" + Rename(f[3..]) : f));
        }

        return line.StartsWith('@') ? line : string.Join('\t', RenameField(line, '\t', 2, 6).Split('\t')
            .Select(f => f.StartsWith("SA:Z:", StringComparison.Ordinal) ? "SA:Z:" + string.Join(';', f[5..].Split(';').Select(a => RenameField(a, ',', 0))) : f));
    }

    /// <summary><c>removeChr</c>: contigs called 1 in one file and chr1 in another are the same; the names of the output are those of the alignments.</summary>
    [Test]
    public void RunArriba_ContigsWithAndWithoutChr_GiveTheSameRows()
    {
        static string Lines(string text, Func<string, string> change) => string.Join('\n', text.Split('\n').Select(change));
        AssertSameRows((input, _) => Run(input.Assembly.Select(c => (Rename(c.Name), c.Sequence)), Lines(input.Gtf, l => RenameField(l, '\t', 0)), Lines(input.Alignments, RenameSam), Lines(input.ChimericAlignments, RenameSam), input.Options),
            line => string.Join('\t', line.Split('\t').Select(f => Regex.Replace(f, "^chr([^:]+:[0-9]+([(][0-9]+[)])?)$", "$1", RegexOptions.CultureInvariant))));
    }

    /// <summary>The records of one read stay together and in order; everything else is mixed.</summary>
    [Test]
    public void RunArriba_ReadsInAnotherOrder_GiveTheSameRows()
    {
        static string Mix(string sam, Random random)
        {
            string[] lines = sam.Length == 0 ? [] : sam.Split('\n');
            string[][] reads = [.. lines.Where(l => l[0] != '@').GroupBy(l => l.Split('\t')[0]).Select(g => g.ToArray())];
            random.Shuffle(reads);
            return string.Join('\n', lines.Where(l => l[0] == '@').Concat(reads.SelectMany(r => r)));
        }

        AssertSameRows((input, random) => Run(input.Assembly, input.Gtf, Mix(input.Alignments, random), Mix(input.ChimericAlignments, random), input.Options));
    }

    [Test]
    public void RunArriba_RulesInAnotherOrderAndMoreThanOnce_GiveTheSameRows()
    {
        static IEnumerable<string>? Mix(IEnumerable<string>? lines, Random random) => lines?.Concat(lines).OrderBy(_ => random.Next()).ToArray();
        AssertSameRows((input, random) => Run(input.Assembly, input.Gtf, input.Alignments, input.ChimericAlignments,
            input.Options with { Blacklist = Mix(input.Options.Blacklist, random), KnownFusions = Mix(input.Options.KnownFusions, random) }));
    }

    [Test]
    public void RunArriba_FurtherContigWithoutReads_ChangesNothing() =>
        AssertSameRows((input, random) => Run([.. input.Assembly, ("unused", new string(random.GetItems("ACGT".AsSpan(), 500)))], input.Gtf, input.Alignments, input.ChimericAlignments, input.Options));

    // ------------------------------------------------------------------------------------------------ genomic support

    private static ArribaFusionEvent RandomEvent(Random random, IReadOnlyList<ArribaGene> genes, int offset = 0)
    {
        ArribaGene a = genes[random.Next(genes.Count)], b = genes[random.Next(genes.Count)];
        (int Contig, int Position, ArribaGene Gene)[] sides = [.. new[] { a, b }.Select(g => (g.Contig, random.Next(g.Start - offset, g.End - offset + 1), g)).OrderBy(s => (s.Contig, s.Item2))];
        return new ArribaFusionEvent
        {
            Gene1 = sides[0].Gene, Gene2 = sides[1].Gene, Contig1 = sides[0].Contig, Contig2 = sides[1].Contig, Breakpoint1 = sides[0].Position + offset, Breakpoint2 = sides[1].Position + offset,
            Direction1 = (BreakpointDirection)random.Next(2), Direction2 = (BreakpointDirection)random.Next(2), SplitReads1 = random.Next(4), SplitReads2 = random.Next(4), DiscordantMates = random.Next(4),
            Exonic1 = random.Next(2) == 0, Exonic2 = random.Next(2) == 0, Spliced1 = random.Next(3) == 0, Spliced2 = random.Next(3) == 0
        };
    }

    private static IReadOnlyList<ArribaGene> RandomGenes(Random random, int offset = 0) =>
        [.. Enumerable.Range(0, 5).Select(i => (Contig: random.Next(2), Start: 20000 + random.Next(20000), Length: random.Next(200, 4000), Forward: random.Next(2) == 0, IsDummy: random.Next(6) == 0, IsCoding: random.Next(2) == 0))
            .Select((g, i) => new ArribaGene { Id = i, Contig = g.Contig, Start = g.Start + offset, End = g.Start + g.Length + offset, ForwardStrand = g.Forward, IsDummy = g.IsDummy, IsProteinCoding = g.IsCoding && !g.IsDummy, ExonicLength = g.Length / 2 })];

    private static string Side(int contig, int position, BreakpointDirection direction, bool withChr, bool words, out string directionText)
    {
        directionText = direction == BreakpointDirection.Upstream ? words ? "upstream" : "-" : words ? "downstream" : "+";
        return string.Create(CultureInfo.InvariantCulture, $"{(withChr ? "chr" : "")}{contig + 1}:{position + 1}");
    }

    private static readonly Dictionary<string, int> ContigIds = new(StringComparer.Ordinal) { ["1"] = 0, ["2"] = 1 };

    private static (int, int, BreakpointDirection, BreakpointDirection)[] Mark(IReadOnlyList<ArribaFusionEvent> events, IEnumerable<ArribaGenomicBreakpoint> variants, int maxDistance, int offset = 0)
    {
        foreach (ArribaFusionEvent e in events)
        {
            (e.ClosestGenomicBreakpoint1, e.ClosestGenomicBreakpoint2) = (-1, -1);
        }

        Assert.That(MarkArribaGenomicSupport(events, variants, maxDistance), Is.EqualTo(events.Count(e => e.ClosestGenomicBreakpoint1 >= 0)));
        return [.. events.Select(e => (Relative(e.ClosestGenomicBreakpoint1), Relative(e.ClosestGenomicBreakpoint2), e.Direction1, e.Direction2))];

        int Relative(int position) => position < 0 ? -1 : position - offset;
    }

    /// <summary>A line of the file of structural variants names the two sides in any order, contigs with or without <c>chr</c>, and directions as words or signs.</summary>
    [FsCheck.NUnit.Property(MaxTest = 300)]
    public FsCheck.Property ParseArribaGenomicBreakpoints_SidesExchanged_GiveTheSameVariantAndSupport() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        IReadOnlyList<ArribaGene> genes = RandomGenes(random);
        ArribaFusionEvent[] events = [.. Enumerable.Range(0, 12).Select(_ => RandomEvent(random, genes))];
        List<string> lines = [], exchanged = [], records = [], mates = [];
        foreach (ArribaFusionEvent e in events.Where(_ => random.Next(4) > 0))
        {
            int p1 = e.Breakpoint1 + random.Next(-40, 41), p2 = e.Breakpoint2 + random.Next(-40, 41);
            bool words = random.Next(2) == 0;
            string a = Side(e.Contig1, p1, e.Direction1, random.Next(2) == 0, words, out string da), b = Side(e.Contig2, p2, e.Direction2, random.Next(2) == 0, !words, out string db);
            lines.Add($"{a}\t{b}\t{da}\t{db}");
            exchanged.Add($"{Side(e.Contig2, p2, e.Direction2, true, true, out db)}\t{Side(e.Contig1, p1, e.Direction1, false, true, out da)}\t{db}\t{da}");
            records.Add(Record(a, b, e.Direction1, e.Direction2));
            mates.Add(Record(b, a, e.Direction2, e.Direction1));
        }

        IReadOnlyList<ArribaGenomicBreakpoint> variants = ParseArribaGenomicBreakpoints(lines, ContigIds);
        Assert.Multiple(() =>
        {
            Assert.That(variants, Has.Count.EqualTo(lines.Count));
            // Two sides at one position have no order; Arriba keeps the directions as they are written.
            foreach (IEnumerable<string> other in new[] { exchanged, records, mates })
            {
                Assert.That(ParseArribaGenomicBreakpoints(other, ContigIds).Zip(variants).Where(v => (v.Second.Contig1, v.Second.Position1) != (v.Second.Contig2, v.Second.Position2)).Select(v => v.First),
                    Is.EqualTo(variants.Where(v => (v.Contig1, v.Position1) != (v.Contig2, v.Position2))));
            }

            // Same support, whichever side comes first and in any order of the variants, as long as no two variants are equally close.
            ArribaGenomicBreakpoint[] mixed = [.. variants.Select(v => new ArribaGenomicBreakpoint(v.Contig2, v.Position2, v.Direction2, v.Contig1, v.Position1, v.Direction1))];
            Assert.That(Mark(events, mixed.Where(v => (v.Contig1, v.Position1) != (v.Contig2, v.Position2)), 1000), Is.EqualTo(Mark(events, variants.Where(v => (v.Contig1, v.Position1) != (v.Contig2, v.Position2)), 1000)));
        });

        // VCF, SVTYPE=BND: t[p[ t]p] ]p]t [p[t
        static string Record(string at, string mate, BreakpointDirection direction, BreakpointDirection mateDirection)
        {
            string bracket = mateDirection == BreakpointDirection.Upstream ? "[" : "]", partner = bracket + mate + bracket;
            return $"{at.Split(':')[0]}\t{at.Split(':')[1]}\t.\tA\t{(direction == BreakpointDirection.Downstream ? "A" + partner : partner + "A")}\t.\tPASS\tSVTYPE=BND";
        }
    });

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public FsCheck.Property MarkArribaGenomicSupport_VariantsInAnotherOrderAndCoordinatesShifted_GiveTheSameSupport() => RandomSeeds.ForAll(seed =>
    {
        const int Shift = 123456;
        int maxDistance = new Random(seed).Next(0, 3000);
        (ArribaFusionEvent[] events, List<ArribaGenomicBreakpoint> variants) = Create(0);
        (ArribaFusionEvent[] shiftedEvents, List<ArribaGenomicBreakpoint> shiftedVariants) = Create(Shift);
        (int, int, BreakpointDirection, BreakpointDirection)[] expected = Mark(events, variants, maxDistance);
        long[] distances = [.. Distances(events)];
        Assert.That(Mark(shiftedEvents, shiftedVariants, maxDistance, Shift), Is.EqualTo(expected));

        // Of equally distant variants with the same first position the first in the list counts: the distance is the same in any order, the second position need not be.
        ArribaGenomicBreakpoint[] mixed = [.. variants];
        new Random(seed).Shuffle(mixed);
        Mark(events, mixed, maxDistance);
        Assert.That(Distances(events), Is.EqualTo(distances));

        IEnumerable<long> Distances(IEnumerable<ArribaFusionEvent> marked) =>
            marked.Select(e => e.ClosestGenomicBreakpoint1 < 0 ? -1L : Math.Abs((long)e.Breakpoint1 - e.ClosestGenomicBreakpoint1) + Math.Abs((long)e.Breakpoint2 - e.ClosestGenomicBreakpoint2));

        (ArribaFusionEvent[], List<ArribaGenomicBreakpoint>) Create(int offset)
        {
            var random = new Random(seed);
            IReadOnlyList<ArribaGene> genes = RandomGenes(random, offset);
            ArribaFusionEvent[] created = [.. Enumerable.Range(0, 12).Select(_ => RandomEvent(random, genes, offset))];
            return (created, [.. Enumerable.Range(0, 40).Select(_ => created[random.Next(created.Length)]).Select(e =>
                new ArribaGenomicBreakpoint(e.Contig1, e.Breakpoint1 + random.Next(-30, 31), e.Direction1, e.Contig2, e.Breakpoint2 + random.Next(-30, 31), e.Direction2))]);
        }
    });

    // ------------------------------------------------------------------------------------------------ filters of single events

    private static readonly (string Name, Func<IReadOnlyList<ArribaFusionEvent>, int> Apply)[] SingleEventFilters =
    [
        ("min_support", e => FilterArribaMinSupport(e, 3)), ("non_coding_neighbors", FilterArribaNonCodingNeighbors), ("short_anchor", e => FilterArribaShortAnchor(e, 23)),
        ("intragenic_exonic", e => FilterArribaIntragenicBothExonic(e, f => (f.Breakpoint2 - f.Breakpoint1) / 5)), ("end_to_end", e => FilterArribaEndToEnd(e, g => g.Length % 2 == 0 ? 0.9f : 0.1f)),
        ("relative_support", e => FilterArribaRelativeSupport(e, 0.3f)), ("no_genomic_support", e => FilterArribaNoGenomicSupport(e)), ("genomic_support", RecoverArribaGenomicSupport)
    ];

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public FsCheck.Property ArribaFiltersOfSingleEvents_OtherOrderAndCoordinates_DecideTheSame() => RandomSeeds.ForAll(seed =>
    {
        foreach ((string name, Func<IReadOnlyList<ArribaFusionEvent>, int> apply) in SingleEventFilters)
        {
            ArribaFusionEvent[] events = Create(0), mixed = Create(0), shifted = Create(5_000_000);
            int remaining = apply(events);
            int[] order = [.. Enumerable.Range(0, events.Length)];
            new Random(seed).Shuffle(order);
            Assert.That(apply([.. order.Select(i => mixed[i])]), Is.EqualTo(remaining), name);
            Assert.That(apply(shifted), Is.EqualTo(remaining), name + " shifted");
            Assert.That(mixed.Select(e => e.Filter), Is.EqualTo(events.Select(e => e.Filter)), name);
            Assert.That(shifted.Select(e => e.Filter), Is.EqualTo(events.Select(e => e.Filter)), name + " shifted");
        }

        ArribaFusionEvent[] Create(int offset)
        {
            var random = new Random(seed);
            IReadOnlyList<ArribaGene> genes = RandomGenes(random, offset);
            ArribaFilter[] states = [ArribaFilter.None, ArribaFilter.None, ArribaFilter.None, ArribaFilter.Intronic, ArribaFilter.EndToEnd, ArribaFilter.Homologs];
            return [.. Enumerable.Range(0, 30).Select(_ =>
            {
                ArribaFusionEvent e = RandomEvent(random, genes, offset);
                bool supported = random.Next(3) == 0;
                return new ArribaFusionEvent
                {
                    Gene1 = e.Gene1, Gene2 = e.Gene2, Contig1 = e.Contig1, Contig2 = e.Contig2, Breakpoint1 = e.Breakpoint1, Breakpoint2 = e.Breakpoint2, Direction1 = e.Direction1, Direction2 = e.Direction2, SplitReads1 = e.SplitReads1,
                    SplitReads2 = e.SplitReads2, DiscordantMates = e.DiscordantMates, Exonic1 = e.Exonic1, Exonic2 = e.Exonic2, Spliced1 = e.Spliced1, Spliced2 = e.Spliced2, AnchorStart1 = e.Breakpoint1 - random.Next(60),
                    AnchorStart2 = e.Breakpoint2 + random.Next(60), EValue = random.NextSingle(), Confidence = (ArribaConfidence)random.Next(3), Filter = states[random.Next(states.Length)],
                    ClosestGenomicBreakpoint1 = supported ? e.Breakpoint1 : -1, ClosestGenomicBreakpoint2 = supported ? e.Breakpoint2 : -1
                };
            })];
        }
    });

    // ------------------------------------------------------------------------------------------------ fusion transcripts

    private sealed record Fusion(RandomFusionGenes Genes, (long Position, bool ReadsLower) Five, (long Position, bool ReadsLower) Three, string NonTemplate, (long Start, long End)? Segment5, (long Start, long End)? Segment3)
    {
        public static Fusion Create(Random random)
        {
            RandomFusionGenes genes = RandomFusionGenes.Create(random);
            (long, bool) Breakpoint(int gene, bool isFivePrime)
            {
                RandomFusionGenes.Gene g = genes.Genes[gene];
                RandomFusionGenes.Transcript t = g.Transcripts[random.Next(g.Transcripts.Count)];
                (long start, long end) = t.Exons[random.Next(t.Exons.Count)];
                long position = random.Next(4) switch { 0 => start, 1 => end, 2 => random.Next((int)start, (int)end + 1), _ => random.Next((int)t.Exons[0].Start, (int)t.Exons[^1].End + 1) };
                bool sense = random.Next(12) > 0;
                return (position, (g.Forward == isFivePrime) == sense);
            }

            var (five, three) = (Breakpoint(0, true), Breakpoint(1, false));
            (long, long)? Segment((long Position, bool ReadsLower) at) => random.Next(2) == 0 ? null : at.ReadsLower ? (Math.Max(1, at.Position - random.Next(40)), at.Position) : (at.Position, Math.Min(360, at.Position + random.Next(40)));
            return new Fusion(genes, five, three, random.Next(3) == 0 ? new string(random.GetItems("ACGT".AsSpan(), random.Next(1, 6))) : "", Segment(five), Segment(three));
        }

        public Fusion Mirror()
        {
            (long, long)? Mirrored((long, long)? segment, string contig) => segment is { } s ? Genes.MirrorRange(contig, s) : null;
            return new Fusion(Genes.Mirror(), (Genes.MirrorRange("chr1", (Five.Position, Five.Position)).Start, !Five.ReadsLower), (Genes.MirrorRange("chr2", (Three.Position, Three.Position)).Start, !Three.ReadsLower), NonTemplate,
                Mirrored(Segment5, "chr1"), Mirrored(Segment3, "chr2"));
        }

        public Fusion Shift(int offset)
        {
            (long, long)? Shifted((long Start, long End)? segment) => segment is { } s ? (s.Start + offset, s.End + offset) : null;
            return this with { Genes = Genes.Shift(offset), Five = (Five.Position + offset, Five.ReadsLower), Three = (Three.Position + offset, Three.ReadsLower), Segment5 = Shifted(Segment5), Segment3 = Shifted(Segment3) };
        }

        /// <param name="annotation">The genes.</param>
        /// <param name="ignoreStrandRule">
        /// <c>predict_effect</c> of AGFusion looks for an intron between coding segments with a condition that differs between the strands, and only such an intron leaves the fusion its coding potential. The class of an intron and what follows from it are left out.
        /// </param>
        public string Resolve(FusionGeneAnnotation annotation, bool ignoreStrandRule = false)
        {
            static FusionGenomicBreakpoint At(string contig, (long Position, bool ReadsLower) b) => new(contig, b.Position, b.ReadsLower ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
            FusionTranscriptResolution r = ResolveFusionTranscripts(annotation, annotation.FindGene("ID_G0")!, At("chr1", Five), annotation.FindGene("ID_G1")!, At("chr2", Three),
                new FusionTranscriptOptions(Genes.Bases, Segment5 is { } s5 ? [s5] : null, Segment3 is { } s3 ? [s3] : null, NonTemplate));
            return string.Join('\n', new[] { $"{r.Site5Prime} {r.Site3Prime} {r.FivePrimeSense} {r.ThreePrimeSense} {r.FrameStatus} {r.IsJunctionExact} {Pair(r.Selected)} 3' {r.ThreePrimeTranscript?.TranscriptId}" }.Concat(r.Pairs.Select(Pair)));

            string Pair(FusionTranscriptPair? p)
            {
                if (p is null)
                {
                    return "none";
                }

                bool isStrandRule = ignoreStrandRule && new[] { p.FivePrimeLocation, p.ThreePrimeLocation }.Any(l => l is FusionJunctionLocation.Intron or FusionJunctionLocation.IntronCds);
                string effect = isStrandRule ? "intron" : $"{p.FivePrimeLocation} {p.ThreePrimeLocation} {p.HasCodingPotential} {p.Protein}";
                return string.Join('|', p.FivePrime.TranscriptId, p.ThreePrime?.TranscriptId, p.FrameStatus, p.FusionPeptide, effect, p.FivePrimeCdsLength, p.ThreePrimeCdsOffset, p.FivePrimeCds, p.ThreePrimeCds, p.RetainedFivePrimeCdna,
                    p.RetainedThreePrimeCdna, p.Breakpoint);
            }
        }
    }

    [FsCheck.NUnit.Property(MaxTest = 400)]
    public FsCheck.Property ResolveFusionTranscripts_OppositeStrandOfTheContigs_GivesTheSameTranscripts() => RandomSeeds.ForAll(seed =>
    {
        Fusion fusion = Fusion.Create(new Random(seed)), mirrored = fusion.Mirror();
        Assert.That(mirrored.Resolve(mirrored.Genes.BuildAnnotation(), ignoreStrandRule: true), Is.EqualTo(fusion.Resolve(fusion.Genes.BuildAnnotation(), ignoreStrandRule: true)));
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public FsCheck.Property ResolveFusionTranscripts_ShiftedCoordinates_GiveTheSameTranscripts() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        Fusion fusion = Fusion.Create(random), shifted = fusion.Shift(random.Next(1, 5000));
        Assert.That(shifted.Resolve(shifted.Genes.BuildAnnotation()), Is.EqualTo(fusion.Resolve(fusion.Genes.BuildAnnotation())));
    });

    /// <summary>
    /// The CDS of GTF ends before the stop codon, that of GFF3 includes it. A GFF3 file without records of start codons does not say that a coding sequence is incomplete, so that it counts as complete.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public FsCheck.Property ResolveFusionTranscripts_GenesFromGtfAndGff3_GiveTheSameTranscripts() => RandomSeeds.ForAll(seed =>
    {
        Fusion fusion = Fusion.Create(new Random(seed));
        FusionGeneAnnotation gtf = Build(fusion.Genes.ToGtf(), GffParser.GffFormat.GTF), gff3 = Build(fusion.Genes.ToGff3(), GffParser.GffFormat.GFF3);
        Assert.That(gff3.Genes.Select(Describe), Is.EqualTo(gtf.Genes.Select(Describe)));
        Assert.That(fusion.Resolve(gff3), Is.EqualTo(fusion.Resolve(gtf)));

        static FusionGeneAnnotation Build(IEnumerable<string> lines, GffParser.GffFormat format) => BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', lines), format));
        static string Describe(FusionGene g) => $"{g.GeneName} {g.Chromosome} {g.OnForwardStrand} {g.Start}-{g.End} " + string.Join(' ', g.Transcripts.Select(t => $"{t.TranscriptId} {string.Join(',', t.Exons)} {string.Join(',', t.StopCodon)} {t.CodingLength}"));
    });

    /// <summary>
    /// Protein domains lie on the genome like the gene: at the mirrored place they are retained to the same percentage. This holds for domains within their gene; of one that reaches beyond it <c>annotate_retained_protein_domains</c> counts
    /// the interval at the end of the gene only if it ends there, but the one at the start always.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public FsCheck.Property GetRetainedProteinDomains_OppositeStrandOfTheContigs_GivesTheSamePercentages() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        Fusion fusion = Fusion.Create(random), mirrored = fusion.Mirror();
        (int Gene, string Name, (long Start, long End) Range)[] domains = [.. Enumerable.Range(0, random.Next(1, 8)).Select(i => random.Next(2)).Select(g => (g, "D" + random.Next(4), Range(random, fusion.Genes.Genes[g])))];
        Assert.That(Retained(mirrored, d => mirrored.Genes.MirrorRange("chr1", d)), Is.EqualTo(Retained(fusion, d => d)));

        string Retained(Fusion f, Func<(long, long), (long Start, long End)> place)
        {
            FusionGeneAnnotation annotation = f.Genes.BuildAnnotation();
            FusionProteinDomainAnnotation loaded = LoadProteinDomains(domains.Select(d => (d.Gene, d.Name, Range: place(d.Range)))
                .Select(d => string.Create(CultureInfo.InvariantCulture, $"chr{d.Gene + 1}\ttest\tprotein_domain\t{d.Range.Start}\t{d.Range.End}\t.\t+\t.\tName={d.Name};gene_id=ID_G{d.Gene};gene_name=G{d.Gene}")), annotation);
            return AnnotateRetainedProteinDomains(loaded, annotation.FindGene("ID_G0")!, At("chr1", f.Five), annotation.FindGene("ID_G1")!, At("chr2", f.Three));
        }

        static FusionGenomicBreakpoint At(string contig, (long Position, bool ReadsLower) b) => new(contig, b.Position, b.ReadsLower ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
        static (long, long) Range(Random random, RandomFusionGenes.Gene gene)
        {
            int first = (int)gene.Transcripts.Min(t => t.Exons[0].Start), last = (int)gene.Transcripts.Max(t => t.Exons[^1].End), start = random.Next(first, last);
            return (start, random.Next(start, last + 1));
        }
    });

    // ------------------------------------------------------------------------------------------------ STAR-Fusion

    /// <summary>
    /// Every alignment of a read that passes the filter for multiple alignments adds its evidence. With all alignments counted (<see cref="StarFusionPredictOptions.RemoveDuplicates"/> off) the reads may come in any order. Only the positions of a fusion with
    /// spanning fragments alone are those of its last fragment in the file.
    /// </summary>
    [Test]
    public void PredictStarFusionCandidates_ReadsInAnotherOrder_GiveTheSameCandidates()
    {
        int candidates = 0;
        foreach (string file in new[] { "starfusion_predict_oracle.txt.gz", "starfusion_chain_oracle.txt.gz" })
        {
            foreach (StarFusionPredictOracle stored in StarFusionPredictOracle.Load(ArribaPipelineOracle.Resource(file)))
            {
                FusionGeneAnnotation annotation = stored.BuildAnnotation();
                StarFusionPredictOptions options = stored.Options with { RemoveDuplicates = false };
                StarChimericJunction[][] reads = [.. ReadStarChimericJunctions(stored.JunctionLines).Junctions.GroupBy(j => j.ReadName).Select(g => g.ToArray())];
                string[] expected = Describe(PredictStarFusionCandidates(reads.SelectMany(r => r), annotation, options));
                new Random(StableSeed(stored.Name)).Shuffle(reads);
                Assert.That(Describe(PredictStarFusionCandidates(reads.SelectMany(r => r), annotation, options)), Is.EqualTo(expected), stored.Name);
                candidates += expected.Length;
            }
        }

        Assert.That(candidates, Is.GreaterThan(300));

        static string[] Describe(StarFusionPrediction p) => [.. p.RemovedReads.Select(r => $"{r.ReadName} {r.Reason}").Order(StringComparer.Ordinal), .. p.Candidates.Select(c => string.Join(' ', c.LeftGene, c.RightGene,
            c.NoJunctionReadsIdentified ? "" : c.LeftBreakpoint + " " + c.RightBreakpoint, c.SplitReads5Prime, c.DiscordantMates, c.NonReferenceSplice, c.LargeAnchorSupport, c.LeftBreakDinuc, c.RightBreakDinuc, c.LeftBreakEntropy, c.RightBreakEntropy,
            string.Join(',', c.JunctionReadIds!.Order(StringComparer.Ordinal)), string.Join(',', c.SpanningFragmentIds!.Order(StringComparer.Ordinal)))).Order(StringComparer.Ordinal)];
    }
}
