using System.Globalization;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Two genes with random isoforms on two random contigs, as GTF and as GFF3 lines, for the tests of the functions that resolve fusion transcripts. The same genes can be written as they are on the opposite strand of the
/// contigs (<see cref="Mirror"/>) and at other positions (<see cref="Shift"/>).
/// </summary>
/// <param name="Contigs">Sequences by contig name.</param>
/// <param name="Genes">The genes.</param>
internal sealed record RandomFusionGenes(IReadOnlyDictionary<string, string> Contigs, IReadOnlyList<RandomFusionGenes.Gene> Genes)
{
    /// <summary>Length of each of the two contigs.</summary>
    public const int ContigLength = 360;

    private const int CodonLength = 3;

    /// <param name="Id">Identifier.</param>
    /// <param name="Exons">1-based exons in ascending order.</param>
    /// <param name="Coding">First and last coding base in ascending order, the stop codon included; <see langword="null"/>: not coding.</param>
    public sealed record Transcript(string Id, IReadOnlyList<(long Start, long End)> Exons, (long Start, long End)? Coding);

    /// <summary>A gene.</summary>
    public sealed record Gene(string Name, string Contig, bool Forward, IReadOnlyList<Transcript> Transcripts);

    /// <summary>Two genes, the first on <c>chr1</c> and the second on <c>chr2</c>; the coding sequences are whole numbers of codons.</summary>
    public static RandomFusionGenes Create(Random random)
    {
        Dictionary<string, string> contigs = new[] { "chr1", "chr2" }.ToDictionary(c => c, _ => new string(random.GetItems("ACGT".AsSpan(), ContigLength)), StringComparer.Ordinal);
        return new RandomFusionGenes(contigs, [.. contigs.Keys.Select((contig, i) => new Gene("G" + i, contig, random.Next(2) == 0,
            [.. Enumerable.Range(0, random.Next(1, 4)).Select(t => CreateTranscript(random, $"T{i}{t}", ContigLength))]))]);
    }

    private static Transcript CreateTranscript(Random random, string id, int contigLength)
    {
        // Between two exons there is at least one intron base.
        int exonCount = random.Next(1, 6);
        int[] ends = [.. Enumerable.Range(21, contigLength - 40).Where(p => p % 2 == 1).OrderBy(_ => random.Next()).Take(2 * exonCount).Order()];
        (long Start, long End)[] exons = [.. Enumerable.Range(0, exonCount).Select(e => ((long)ends[2 * e], (long)ends[(2 * e) + 1]))];
        long[] bases = [.. exons.SelectMany(e => Enumerable.Range((int)e.Start, (int)(e.End - e.Start + 1))).Select(p => (long)p)];
        int codons = random.Next(0, (bases.Length / CodonLength) + 1);
        if (codons < 3 || random.Next(5) == 0)
        {
            return new Transcript(id, exons, null);
        }

        int first = random.Next(0, bases.Length - (codons * CodonLength) + 1);
        return new Transcript(id, exons, (bases[first], bases[first + (codons * CodonLength) - 1]));
    }

    /// <summary>Reference bases for the options of the library.</summary>
    public string? Bases(string contig, long start, long end) => Contigs.TryGetValue(contig, out string? bases) ? bases[((int)start - 1)..(int)end] : null;

    /// <summary>The coding intervals of a transcript, split into those of the coding sequence and those of the stop codon, and the intervals of the first codon.</summary>
    private static (IReadOnlyList<(long Start, long End)> Cds, IReadOnlyList<(long Start, long End)> Stop, IReadOnlyList<(long Start, long End)> First) CodingIntervals(Transcript transcript, bool forward)
    {
        if (transcript.Coding is not { } coding)
        {
            return ([], [], []);
        }

        long[] bases = [.. transcript.Exons.SelectMany(e => Enumerable.Range((int)e.Start, (int)(e.End - e.Start + 1))).Select(p => (long)p).Where(p => p >= coding.Start && p <= coding.End)];
        long[] stop = forward ? bases[^CodonLength..] : bases[..CodonLength];
        return (Intervals(bases.Except(stop)), Intervals(stop), Intervals(forward ? bases[..CodonLength] : bases[^CodonLength..]));

        IReadOnlyList<(long Start, long End)> Intervals(IEnumerable<long> positions) =>
            [.. transcript.Exons.Select(e => positions.Where(p => p >= e.Start && p <= e.End).ToArray()).Where(p => p.Length > 0).Select(p => (p[0], p[^1]))];
    }

    /// <summary>GTF: the CDS ends before the stop codon. The first codon and the stop codon have records of their own.</summary>
    public IReadOnlyList<string> ToGtf() => [.. Genes.SelectMany(g => g.Transcripts.SelectMany(t =>
    {
        var (cds, stop, first) = CodingIntervals(t, g.Forward);
        string Line(string feature, (long Start, long End) range) => string.Create(CultureInfo.InvariantCulture,
            $"{g.Contig}\ttest\t{feature}\t{range.Start}\t{range.End}\t.\t{(g.Forward ? '+' : '-')}\t.\tgene_id \"ID_{g.Name}\"; transcript_id \"{t.Id}\"; gene_name \"{g.Name}\";");
        return t.Exons.Select(e => Line("exon", e)).Concat(cds.Select(c => Line("CDS", c))).Concat(first.Select(s => Line("start_codon", s))).Concat(stop.Select(s => Line("stop_codon", s)));
    }))];

    /// <summary>GFF3: the CDS includes the stop codon.</summary>
    public IReadOnlyList<string> ToGff3() => ["##gff-version 3", .. Genes.SelectMany(g =>
    {
        string Line(string feature, long start, long end, string attributes) => string.Create(CultureInfo.InvariantCulture, $"{g.Contig}\ttest\t{feature}\t{start}\t{end}\t.\t{(g.Forward ? '+' : '-')}\t.\t{attributes}");
        return g.Transcripts.SelectMany(t =>
        {
            var (cds, stop, _) = CodingIntervals(t, g.Forward);
            IEnumerable<(long Start, long End)> coding = t.Exons.Select(e => cds.Concat(stop).Where(c => c.Start >= e.Start && c.End <= e.End).ToArray()).Where(c => c.Length > 0).Select(c => (c.Min(x => x.Start), c.Max(x => x.End)));
            return coding.Select(c => Line("CDS", c.Start, c.End, $"Parent={t.Id}")).Prepend(Line("mRNA", t.Exons[0].Start, t.Exons[^1].End, $"ID={t.Id};Parent=ID_{g.Name}")).Concat(t.Exons.Select(e => Line("exon", e.Start, e.End, $"Parent={t.Id}")));
        }).Prepend(Line("gene", g.Transcripts.Min(t => t.Exons[0].Start), g.Transcripts.Max(t => t.Exons[^1].End), $"ID=ID_{g.Name};Name={g.Name}"));
    })];

    public FusionGeneAnnotation BuildAnnotation() => BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', ToGtf()), GffParser.GffFormat.GTF));

    /// <summary>The same genes read from the other strand: position p becomes length + 1 - p.</summary>
    public RandomFusionGenes Mirror()
    {
        return new RandomFusionGenes(Contigs.ToDictionary(c => c.Key, c => ReverseComplement(c.Value), StringComparer.Ordinal), [.. Genes.Select(g => g with
        {
            Forward = !g.Forward,
            Transcripts = [.. g.Transcripts.Select(t => new Transcript(t.Id, [.. t.Exons.Reverse().Select(e => MirrorRange(g.Contig, e))], t.Coding is { } c ? MirrorRange(g.Contig, c) : null))]
        })]);
    }

    /// <summary>A range at the mirrored place.</summary>
    public (long Start, long End) MirrorRange(string contig, (long Start, long End) range) => (Contigs[contig].Length + 1 - range.End, Contigs[contig].Length + 1 - range.Start);

    /// <summary>The same genes behind <paramref name="offset"/> further bases.</summary>
    public RandomFusionGenes Shift(int offset) => new(Contigs.ToDictionary(c => c.Key, c => new string('N', offset) + c.Value, StringComparer.Ordinal), [.. Genes.Select(g => g with
    {
        Transcripts = [.. g.Transcripts.Select(t => new Transcript(t.Id, [.. t.Exons.Select(e => (e.Start + offset, e.End + offset))], t.Coding is { } c ? (c.Start + offset, c.End + offset) : null))]
    })]);

    private static string ReverseComplement(string bases) => string.Concat(bases.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => b }));
}
