using System.Globalization;
using Seqeron.Genomics.Tests.Unit.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Damaged input files for the functions that were ported from Arriba v2.5.1 (ONCO-FUSION-001 and 003): annotation, alignments, the four lists, the table for the scripts, and the
/// positions of blacklist and structural variants. The undamaged files are those of the runs that are compared with the original. A result or a documented exception is allowed, and
/// what a run returns must be a complete table: 30 columns, positions within the contigs, reads that are not negative, no event twice.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Oncology")]
public class OncologyArribaFuzzTests
{
    private static ArribaPipelineOracle.Input Input(Random random)
    {
        IReadOnlyList<(string Name, ArribaPipelineOracle.Input Input)> stored = ArribaPipelineOracle.StoredInputs.Value;
        return stored[random.Next(stored.Count)].Input;
    }

    private static void AssertComplete(ArribaRun run)
    {
        Dictionary<string, int> lengths = [];
        foreach ((string name, int length) in run.Reads.ContigNames.Select((name, id) => (name, run.Assembly.TryGetValue(id, out string? sequence) ? sequence.Length : int.MaxValue)))
        {
            lengths.TryAdd(name, length);
        }

        Assert.That(run.Remaining.Concat(run.Discarded), Is.Unique);
        Assert.That(run.Remaining.Count + run.Discarded.Count, Is.EqualTo(run.Events.Count));
        foreach (string line in GetArribaOutputLines(run).Skip(1).Concat(GetArribaOutputLines(run, discarded: true).Skip(1)))
        {
            string[] fields = line.Split('\t');
            Assert.That(fields, Has.Length.EqualTo(30), line);
            foreach (string breakpoint in fields[4..6])
            {
                int colon = breakpoint.LastIndexOf(':');
                Assert.That(int.Parse(breakpoint[(colon + 1)..], CultureInfo.InvariantCulture), Is.InRange(1, lengths[breakpoint[..colon]]), line);
            }

            Assert.That(fields[9..14].Select(f => f == "." ? 0 : int.Parse(f, CultureInfo.InvariantCulture)), Is.All.GreaterThanOrEqualTo(0), line);
            Assert.That(fields[14], Is.AnyOf("low", "medium", "high"), line);
        }
    }

    [Test]
    public void RunArriba_DamagedAnnotation_GivesACompleteTableOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(150, (random, mutator) =>
        {
            ArribaPipelineOracle.Input input = Input(random);
            GffParser.GffRecord[] records;
            try
            {
                records = [.. GffParser.Parse(string.Join('\n', mutator.Lines(input.Gtf.Split('\n'), 0.2)), GffParser.GffFormat.GTF)];
            }
            catch (FormatException)
            {
                return;
            }

            AssertComplete(RunArriba(input.Assembly, records, input.Records, input.ChimericRecords, input.Options with { FillSequenceGaps = true, PrintExtraInfoForDiscardedFusions = true }));
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.GreaterThan(75));
    }

    [Test]
    public void RunArriba_DamagedAlignments_GivesACompleteTableOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(150, (random, mutator) =>
        {
            ArribaPipelineOracle.Input input = Input(random);
            (SequenceIO.SamHeader, SequenceIO.SamRecord[]) alignments = Read(input.Alignments, random, mutator);
            (SequenceIO.SamHeader, IEnumerable<SequenceIO.SamRecord>)? chimeric = input.ChimericAlignments.Length == 0 ? null : Read(input.ChimericAlignments, random, mutator);
            AssertComplete(RunArriba(input.Assembly, input.AnnotationRecords, alignments, chimeric, input.Options with { PrintExtraInfoForDiscardedFusions = true }));
        }, typeof(ArgumentException), typeof(FormatException), typeof(InvalidDataException));
        Assert.That(accepted, Is.GreaterThan(30));
    }

    /// <summary>
    /// In one of four attempts the damaged file as it is, which the reader mostly refuses. In the others only changes of single records that the reader accepts, so that the damage gets further.
    /// </summary>
    private static (SequenceIO.SamHeader Header, SequenceIO.SamRecord[] Records) Read(string text, Random random, TextLineMutator mutator)
    {
        string[] lines = text.TrimEnd('\n').Split('\n'), header = [.. lines.TakeWhile(l => l.StartsWith('@'))];
        if (random.Next(4) == 0)
        {
            return Parse(mutator.Lines(lines, 0.05));
        }

        for (int i = random.Next(1, 40); i > 0 && lines.Length > header.Length; i--)
        {
            int at = random.Next(header.Length, lines.Length);
            string damaged = mutator.Line(lines[at]);
            try
            {
                lines[at] = Parse([.. header, damaged]).Item2.Length == 1 ? damaged : lines[at];
            }
            catch (Exception e) when (e is ArgumentException or FormatException or InvalidDataException)
            {
                // The line stays as it is.
            }
        }

        return Parse(lines);

        static (SequenceIO.SamHeader, SequenceIO.SamRecord[]) Parse(IEnumerable<string> lines)
        {
            (SequenceIO.SamHeader header, IEnumerable<SequenceIO.SamRecord> records) = SequenceIO.ReadSam(new StringReader(string.Join('\n', lines)));
            return (header, [.. records]);
        }
    }

    [Test]
    public void RunArriba_DamagedLists_GivesACompleteTable()
    {
        string[] known = [.. GetBundledArribaKnownFusionLines().Take(60)];
        int accepted = TextFuzzing.CountAccepted(150, (random, mutator) =>
        {
            ArribaPipelineOracle.Input input = Input(random);
            string[] genes = [.. input.AnnotationRecords.Select(r => r.Attributes.GetValueOrDefault("gene_name")).OfType<string>().Append("G").Distinct()];
            string contig = input.Assembly[0].Name, other = input.Assembly[^1].Name;
            string[] own = [$"{genes[0]}\t{genes[^1]}\ttag", $"{contig}:1200\t{other}:2201\ty", $"+{contig}:1-3000\t{genes[^1]}\tz"];
            AssertComplete(RunArriba(input.Assembly, input.AnnotationRecords, input.Records, input.ChimericRecords, input.Options with
            {
                Blacklist = mutator.Lines([.. own, $"{genes[0]}\tany", $"{contig}:1-500\tlow_support", $"{genes[^1]}\tread_through", $"{genes[0]}\tsplit_read_donor"], 0.6),
                KnownFusions = mutator.Lines([.. own, .. known], 0.1),
                Tags = mutator.Lines([.. own, .. known], 0.1),
                StructuralVariants = mutator.Lines([$"{contig}:1250\t{other}:2100\t+\t-", $"{contig}\t1250\tx\tN\tN]{other}:2100]\t.\tPASS\tSVTYPE=BND", $"{contig}\t100\tx\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900", $"{contig}\t100\tx\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=900"], 0.6),
                ProteinDomains = mutator.Lines([$"{contig}\tpfam\tprotein_domain\t501\t700\t.\t+\t.\tName=K;gene_id={genes[0]};gene_name={genes[0]}", $"{other}\tpfam\tprotein_domain\t2201\t2400\t.\t+\t.\tName=SH2%20a;gene_id={genes[^1]};gene_name={genes[^1]}"], 0.9),
                PrintExtraInfoForDiscardedFusions = true,
            }));
        }, typeof(ArgumentException));

        // Arriba skips what it cannot read in these lists; it stops when no domain is left.
        Assert.That(accepted, Is.GreaterThan(70));
    }

    // The runs of the stored inputs with a table of at least two events.
    private static readonly Lazy<(ArribaRun Run, GffParser.GffRecord[] Annotation, IReadOnlyList<string> Table)[]> Tables = new(() =>
        [.. ArribaPipelineOracle.StoredInputs.Value.Select(c => RunArriba(c.Input.Assembly, c.Input.AnnotationRecords, c.Input.Records, c.Input.ChimericRecords, c.Input.Options) is var run ? (run, c.Input.AnnotationRecords.ToArray(), GetArribaOutputLines(run)) : default).Where(c => c.Item3.Count > 2)]);

    [Test]
    public void AnnotateArribaExonNumbers_DamagedTable_KeepsTheLinesOrThrowsAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(400, (random, mutator) =>
        {
            (_, GffParser.GffRecord[] annotation, IReadOnlyList<string> table) = Tables.Value[random.Next(Tables.Value.Length)];
            IReadOnlyList<string> damaged = mutator.Lines(table, 0.5), result = AnnotateArribaExonNumbers(damaged, annotation);
            Assert.That(result, Has.Count.LessThanOrEqualTo(damaged.Count));
            Assert.That(result[0], Does.EndWith("\texon_number1\texon_number2"));
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.GreaterThan(100));
    }

    [Test]
    public void WriteArribaVcf_DamagedTable_WritesPairsOfRecordsOrThrowsAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(400, (random, mutator) =>
        {
            (ArribaRun run, _, IReadOnlyList<string> table) = Tables.Value[random.Next(Tables.Value.Length)];
            using var writer = new StringWriter(CultureInfo.InvariantCulture);
            WriteArribaVcf(writer, mutator.Lines(table, 0.2), run.Assembly.Select(c => (run.Reads.ContigNames[c.Key], c.Value)), "assembly.fa");
            string[] lines = writer.ToString().TrimEnd('\n').Split('\n');
            Assert.That(lines[0], Does.StartWith("##fileformat="));
            Assert.That(lines.Count(l => !l.StartsWith('#')) % 2, Is.Zero);
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.GreaterThan(100));
    }

    [Test]
    public void QuantifyArribaVirusExpression_DamagedAlignments_StaysWithinTheGenome()
    {
        int accepted = TextFuzzing.CountAccepted(300, (random, mutator) =>
        {
            ArribaPipelineOracle.Input input = Input(random);
            foreach (ArribaVirusExpression e in QuantifyArribaVirusExpression(Read(input.Alignments, random, mutator), new ArribaVirusExpressionOptions(ViralContigs: "[0-9]", MinCoveredGenomeBases: 1, MinCoveredGenomePercent: 0, KmerLength: random.Next(1, 60))))
            {
                Assert.That(e.CoveredBases, Is.InRange(1, e.GenomeSize));
                Assert.That(e.HighQualityAlignments, Is.GreaterThanOrEqualTo(0));
                Assert.That(e.Rpkm, Is.GreaterThanOrEqualTo(0.0).And.LessThan(double.PositiveInfinity));
            }
        }, typeof(ArgumentException), typeof(FormatException), typeof(InvalidDataException));
        Assert.That(accepted, Is.GreaterThan(60));
    }

    [Test]
    public void ParseArribaPositions_DamagedText_GiveKnownContigsOrNothing()
    {
        var contigs = new Dictionary<string, int> { ["1"] = 0, ["2"] = 1, ["X"] = 2, ["MT"] = 3 };
        string[] structuralVariants = ["chr1:1250\tchr2:2100\t+\t-", "chr1:1250\tchrM:2100\tupstream\tdownstream", "chr1\t1250\tx\tN\tN]chr2:2100]\t.\tPASS\tSVTYPE=BND", "chr1\t100\tx\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900", "X\t100\tx\tN\t<INV>\t.\tPASS\tEND=900;SVTYPE=INV", "2\t5\tx\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=5"];
        string[] items = ["chr1:1-500", "+chr1:1200", "-X:5-7", "MT*:9", "any", "low_support", "G", ""];
        int found = 0, malformed = 0, parsed = 0;
        int accepted = TextFuzzing.CountAccepted(3000, (_, mutator) =>
        {
            IReadOnlyList<string> lines = mutator.Lines(structuralVariants, 0.9);
            var skipped = new List<string>();
            IReadOnlyList<ArribaGenomicBreakpoint> breakpoints = ParseArribaGenomicBreakpoints(lines, contigs, skipped);
            Assert.That(breakpoints.Count, Is.LessThanOrEqualTo(2 * (lines.Count - skipped.Count)), "an inversion has two");
            Assert.That(breakpoints, Is.All.Matches<ArribaGenomicBreakpoint>(b => b.Contig1 is >= 0 and < 4 && b.Contig2 is >= 0 and < 4 && (b.Contig1, b.Position1).CompareTo((b.Contig2, b.Position2)) <= 0));
            found += breakpoints.Count;
            malformed += skipped.Count;
            foreach (ArribaBlacklistItem item in items.Select(i => ParseArribaBlacklistItem(mutator.Line(i), contigs, new Dictionary<string, ArribaGene>(), allowKeyword: true)).OfType<ArribaBlacklistItem>())
            {
                parsed++;
                Assert.That(item.Type is not (ArribaBlacklistItemType.Position or ArribaBlacklistItemType.Range) || item.Contig is >= 0 and < 4);
            }
        });
        Assert.That(accepted, Is.EqualTo(3000), "these files have no line that stops Arriba");
        Assert.That(new[] { found, malformed, parsed }, Is.All.GreaterThan(1000));
    }
}
