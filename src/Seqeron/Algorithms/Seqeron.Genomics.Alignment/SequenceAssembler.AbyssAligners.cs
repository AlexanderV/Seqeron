namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R29a: the aligner wrappers of ABySS 2.3.7 `abyss-pe aligner=` (abyss-bwa, abyss-bwamem, abyss-bwasw, abyss-bowtie2, read as text),
// which read the reads through `abyss-tofastq`. Verified against the real wrappers and binaries by tools/review/oracles/B10/abyss_aligners_real_oracle.py.

public static partial class SequenceAssembler
{
    /// <summary>A read as <c>abyss-tofastq</c> writes it: the name (up to the first blank), bases, quality (null = FASTA) and the comment of the header line.</summary>
    private readonly record struct AbyssFastqRead(string Name, string Sequence, string? Quality, string? Comment = null);

    /// <summary><c>abyss-tofastq -i</c> (or without <c>-i</c>: the files one after the other) of the two read files: unchaste reads are discarded (its default),
    /// so one file can hold more reads than the other; interleaving then continues with the longer one.</summary>
    private static List<AbyssFastqRead> AbyssToFastq(IReadOnlyList<(string Id, string Sequence)> interleaved, IReadOnlyList<(string? Quality, bool Unchaste, string? Comment)> extra, bool interleave)
    {
        var files = new[] { new List<AbyssFastqRead>(), new List<AbyssFastqRead>() };
        for (int i = 0; i < interleaved.Count; i++)
            if (!extra[i].Unchaste) files[i % 2].Add(new AbyssFastqRead(interleaved[i].Id, interleaved[i].Sequence, extra[i].Quality, extra[i].Comment));
        if (!interleave) return [.. files[0], .. files[1]];
        var result = new List<AbyssFastqRead>(files[0].Count + files[1].Count);
        for (int i = 0; i < Math.Max(files[0].Count, files[1].Count); i++)
        {
            if (i < files[0].Count) result.Add(files[0][i]);
            if (i < files[1].Count) result.Add(files[1][i]);
        }

        return result;
    }

    /// <summary><c>abyss-bwasw</c>: <c>bwa bwasw</c> of the interleaved reads (single-end), then the wrapper's <c>awk</c> filter, which keeps only the first of consecutive
    /// records of one name (<c>bwa</c> has already removed <c>/1</c> and <c>/2</c>), so both mates of a pair survive only where discarded unchaste reads shifted the interleaving.</summary>
    private static IReadOnlyList<string> AbyssBwaSw(IReadOnlyList<AbyssFastqRead> reads, string targetFasta)
    {
        var bwa = new BwaMemIndex(IndexAbyssFasta(targetFasta).Select(t => t.Id).ToList(), ReadAbyssFasta(targetFasta).Select(r => r.Sequence).ToList());
        var sam = new List<string>(bwa.BwaSwHeader());
        string previous = "";
        foreach (var record in bwa.AlignBwaSw(reads.Select(r => new BwaMemRead(r.Name, r.Sequence, r.Quality)).ToList()).SelectMany(r => r))
        {
            if (record.ReadName == previous) continue;
            previous = record.ReadName;
            var (name, flag) = (record.ReadName, record.Flag);
            if (name.EndsWith("/1", StringComparison.Ordinal)) (name, flag) = (name[..^2], flag | 0x41);
            else if (name.EndsWith("/2", StringComparison.Ordinal) || name.EndsWith("/3", StringComparison.Ordinal)) (name, flag) = (name[..^2], flag | 0x81);
            sam.Add((record with { ReadName = name, Flag = flag }).ToSamLine());
        }

        return sam;
    }

    /// <summary><c>abyss-bwa</c>: <c>bwa index</c>, <c>bwa aln</c> and <c>bwa samse</c> of the interleaved reads (single-end, no pair flags).</summary>
    private static IReadOnlyList<string> AbyssBwaAln(IReadOnlyList<AbyssFastqRead> reads, string targetFasta)
    {
        var bwa = new BwaMemIndex(IndexAbyssFasta(targetFasta).Select(t => t.Id).ToList(), ReadAbyssFasta(targetFasta).Select(r => r.Sequence).ToList());
        return [.. bwa.SamHeader(), .. bwa.AlignAlnSamse(reads.Select(r => (r.Name, r.Sequence, r.Quality)).ToList())];
    }

    /// <summary>
    /// <c>abyss-bowtie2</c>: <c>bowtie2 --local</c> (default local preset, one alignment per read) of unpaired FASTQ reads against several sequences, as SAM lines
    /// (<c>@SQ</c> header lines, then <c>QNAME FLAG RNAME POS MAPQ CIGAR * 0 0 SEQ QUAL</c> without optional fields). The shipped wrapper passes the index and the reads as
    /// positional arguments to <c>bowtie2-align</c>, which Bowtie 2 2.5 refuses; this is the command it means, <c>bowtie2 --local -x TARGET -U -</c>.
    /// </summary>
    /// <param name="reads">The header line of each read (name, then optionally a blank and a comment: Bowtie 2 seeds its choice among equal hits from the whole line), bases and Phred+33 quality.</param>
    /// <param name="targetFasta">The sequences to align to.</param>
    public static IReadOnlyList<string> AbyssBowtie2(IReadOnlyList<(string Header, string Sequence, string Quality)> reads, string targetFasta)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(targetFasta);
        if (reads.Any(r => string.IsNullOrEmpty(r.Header) || string.IsNullOrEmpty(r.Sequence) || r.Quality?.Length != r.Sequence.Length))
            throw new ArgumentException("reads: every read needs a header, bases and one quality per base.", nameof(reads));
        return AbyssBowtie2(reads.Select(r =>
        {
            int blank = r.Header.IndexOfAny([' ', '\t']);
            return blank < 0 ? new AbyssFastqRead(r.Header, r.Sequence, r.Quality) : new AbyssFastqRead(r.Header[..blank], r.Sequence, r.Quality, r.Header[(blank + 1)..]);
        }).ToList(), targetFasta);
    }

    private static IReadOnlyList<string> AbyssBowtie2(IReadOnlyList<AbyssFastqRead> reads, string targetFasta)
    {
        if (reads.Any(r => r.Quality == null)) throw new InvalidOperationException("abyss-bowtie2: Bowtie 2 reads standard input as FASTQ; the reads need qualities.");
        var names = IndexAbyssFasta(targetFasta).Select(t => t.Id).ToList();
        var contigs = ReadAbyssFasta(targetFasta).Select(r => r.Sequence.ToUpperInvariant()).ToList();
        // bowtie2-build indexes the joined unambiguous stretches of all sequences, so an N between the contigs gives the same index; the placement context knows
        // the contig bounds, on which the dynamic-programming windows are framed
        var offsets = new int[contigs.Count];
        var joined = new System.Text.StringBuilder();
        for (int c = 0; c < contigs.Count; c++)
        {
            offsets[c] = joined.Length;
            joined.Append(contigs[c]).Append('N');
        }

        var options = ReadPlacementOptions.Local;
        var context = new PlacementContext(joined.ToString(), useSeedIndex: false) { Sequences = (offsets, contigs.Select(c => c.Length).ToArray()) };
        var lines = names.Select((n, c) => $"@SQ\tSN:{n}\tLN:{contigs[c].Length}").ToList();
        foreach (var read in reads)
        {
            var phred = new QualitySequence(read.Sequence, read.Quality!, PhredAsciiOffset).Qualities;
            string header = string.IsNullOrEmpty(read.Comment) ? read.Name : read.Name + " " + read.Comment; // the read seed hashes the whole header line
            var outcome = PlaceReadHeuristicAll(context, read.Sequence, phred, Bowtie2ReadName(header, lines.Count - contigs.Count), true, options);
            if (outcome is null || outcome.Selected.Count == 0)
            {
                lines.Add($"{read.Name}\t4\t*\t0\t0\t*\t*\t0\t0\t{read.Sequence}\t{read.Quality}");
                continue;
            }

            var hit = outcome.Selected[0];
            int contig = Array.BinarySearch(offsets, hit.RefStart);
            if (contig < 0) contig = ~contig - 1;
            lines.Add($"{read.Name}\t{(hit.Reverse ? 16 : 0)}\t{names[contig]}\t{hit.RefStart - offsets[contig] + 1}\t{outcome.Mapq}\t{hit.Cigar}\t*\t0\t0\t{(hit.Reverse ? outcome.Rc : outcome.Read)}\t{(hit.Reverse ? new string(read.Quality!.Reverse().ToArray()) : read.Quality)}");
        }

        return lines;
    }
}
