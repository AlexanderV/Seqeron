using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R6-A3.2) — NOMe_filtering of Bismark v0.24.2: the per-read NOMe-seq (nucleosome occupancy and methylome sequencing) filter of the single 'any_C_context' file of
// `bismark_methylation_extractor --yacht`. Every rule below is the script's, including its edge behaviour (the right end of a reverse read decides whether the read is suitable, Perl's negative
// substr offsets near the chromosome start); the oracle is the unmodified script (TestData/Epigenetics/bismark_yacht_nome_oracle.tsv.gz).
public static partial class EpigeneticsAnalyzer
{
    /// <summary>The NOMe-seq counts of one read (a line of <c>*.manOwar.txt.gz</c>).</summary>
    /// <param name="ReadId">Read identifier.</param>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Start">1-based left-most genomic position of the read (the right-most column of the extractor line for a <c>-</c> read).</param>
    /// <param name="End">1-based right-most genomic position of the read.</param>
    /// <param name="MethylatedCpG">Methylated cytosines in A-CG or T-CG context.</param>
    /// <param name="UnmethylatedCpG">Unmethylated cytosines in A-CG or T-CG context.</param>
    /// <param name="MethylatedGpC">Methylated cytosines of GC context that are not in CpG context (G-C-A, G-C-C, G-C-T).</param>
    /// <param name="UnmethylatedGpC">Unmethylated cytosines of GC context that are not in CpG context.</param>
    public sealed record NomeReadCounts(
        string ReadId, string Chromosome, int Start, int End, int MethylatedCpG, int UnmethylatedCpG, int MethylatedGpC, int UnmethylatedGpC);

    /// <summary>
    /// <c>NOMe_filtering</c>: reads the <c>any_C_context_*.txt</c> file written by <see cref="GenerateExtractorFiles(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkExtractorOptions?)"/> with
    /// <see cref="BismarkExtractorOptions.Yacht"/> (<c>id, +/-, chromosome, position, call, read start, read end, orientation</c>), groups the lines of consecutive identical read ids into reads and counts,
    /// for every read, the calls at NOMe-seq positions of the genome: a CpG call counts only when the cytosine is in A-CG or T-CG context, a call in CHG or CHH context only when the cytosine is in GC context
    /// (G-C-A, G-C-C, G-C-T), and only when the context of the call agrees with the context of the genome. A read is suitable only when it has two more bases upstream and downstream on the
    /// chromosome, judged as the script does (<c>start - 2 &gt; 1</c> and <c>chromosome length &gt;= start - 2 + read length + 4</c>, with <c>start</c> the first column of the read, i.e. the right end of a
    /// reverse read); unsuitable reads (and reads of unknown chromosomes) produce no row.
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to (the script reads its FastA files; chromosome names are the first word of the header).</param>
    /// <param name="extractorText">Text of the <c>any_C_context_*</c> file; lines starting with <c>Bismark</c> (the version header) are skipped.</param>
    /// <returns>One entry per suitable read, in the order of the file.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The text has no read ("No last read was defined"), a line has fewer than eight columns (not a <c>--yacht</c> file), a position is not an integer, or a call state is neither <c>+</c> nor <c>-</c>.</exception>
    public static IReadOnlyList<NomeReadCounts> FilterNomeSeq(BisulfiteGenome genome, string extractorText)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(extractorText);
        var result = new List<NomeReadCounts>();
        var known = new HashSet<string>(genome.ChromosomeNames, StringComparer.Ordinal);
        string? lastRead = null, lastChr = null;
        int lastStart = 0, lastEnd = 0;
        var calls = new Dictionary<int, (char State, char Call)>();

        void Flush()
        {
            if (lastChr is null || !known.Contains(lastChr))
                return; // the script does not know the chromosome: length(undef) >= n is false, the read is not suitable
            string chromosome = genome.GetChromosome(lastChr);
            int length = lastEnd >= lastStart ? lastEnd - lastStart + 1 : lastStart - lastEnd + 1;
            if (!(lastStart - 2 > 1 && chromosome.Length >= (long)lastStart - 2 + length + 4))
                return;
            int offset = Math.Min(lastStart, lastEnd);
            string seq = PerlSubstr(chromosome, offset - 1, length);
            string ext = PerlSubstr(chromosome, offset - 3, length + 4);
            result.Add(NomeCounts(lastRead!, lastChr, seq, offset, Math.Max(lastStart, lastEnd), ext, calls));
        }

        foreach (var line in extractorText.Split('\n'))
        {
            if (line.Length == 0 || line.StartsWith("Bismark", StringComparison.Ordinal))
                continue;
            var f = line.TrimEnd('\r').Split('\t');
            if (f.Length < 8)
                throw new ArgumentException($"The line '{line}' has fewer than eight columns; the input must come from the extractor with --yacht.", nameof(extractorText));
            if (!int.TryParse(f[3], NumberStyles.Integer, CultureInfo.InvariantCulture, out int pos)
                || !int.TryParse(f[5], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start)
                || !int.TryParse(f[6], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end))
                throw new ArgumentException($"The line '{line}' has a non-integer position.", nameof(extractorText));
            if (f[1] is not ("+" or "-") || f[4].Length != 1)
                throw new ArgumentException($"The line '{line}' has no +/- methylation state and single-letter call.", nameof(extractorText));

            if (lastRead is null)
                (lastRead, lastStart, lastEnd, lastChr) = (f[0], start, end, f[2]);
            if (f[0] == lastRead)
            {
                calls[pos] = (f[1][0], f[4][0]);
                continue;
            }

            Flush();
            (lastRead, lastStart, lastEnd, lastChr) = (f[0], start, end, f[2]);
            calls.Clear();
            calls[pos] = (f[1][0], f[4][0]);
        }

        if (lastRead is null)
            throw new ArgumentException("No last read was defined; was the input file empty?", nameof(extractorText));
        Flush();
        return result;
    }

    /// <summary>The <c>*.manOwar.txt.gz</c> file of <see cref="FilterNomeSeq"/>: the header <c>ReadID Chr Start End meth_CG unmeth_CG meth_GC unmeth_GC</c> and one tab-separated line per read; always gzip compressed.</summary>
    /// <param name="reads">The result of <see cref="FilterNomeSeq"/>.</param>
    /// <param name="inputName">Name of the extractor file given to the script (<c>any_C_context_sample.txt</c>); the output name is this with a trailing <c>.gz</c> and <c>.txt</c> removed and <c>.manOwar.txt.gz</c> appended.</param>
    public static BismarkOutputFile FormatNomeFiltering(IReadOnlyList<NomeReadCounts> reads, string inputName = "any_C_context_reads_bismark_bt2.txt")
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentException.ThrowIfNullOrEmpty(inputName);
        string stem = inputName.Replace('\\', '/').Split('/')[^1];
        if (stem.EndsWith(".gz", StringComparison.Ordinal))
            stem = stem[..^3];
        if (stem.EndsWith(".txt", StringComparison.Ordinal))
            stem = stem[..^4];
        var text = new StringBuilder("ReadID\tChr\tStart\tEnd\tmeth_CG\tunmeth_CG\tmeth_GC\tunmeth_GC\n");
        foreach (var r in reads)
        {
            text.Append(r.ReadId).Append('\t').Append(r.Chromosome).Append('\t')
                .Append(r.Start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.End.ToString(CultureInfo.InvariantCulture)).Append('\t')
                .Append(r.MethylatedCpG.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.UnmethylatedCpG.ToString(CultureInfo.InvariantCulture)).Append('\t')
                .Append(r.MethylatedGpC.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.UnmethylatedGpC.ToString(CultureInfo.InvariantCulture)).Append('\n');
        }

        return new BismarkOutputFile(stem + ".manOwar.txt.gz", text.ToString(), Gzip: true);
    }

    // cytosine_lookup of NOMe_filtering. seq is the read's genomic sequence, ext the same with two more bases on either side, offset the 1-based genomic position of seq[0].
    private static NomeReadCounts NomeCounts(string id, string chromosome, string seq, int offset, int end, string ext, Dictionary<int, (char State, char Call)> calls)
    {
        int methylatedCpG = 0, unmethylatedCpG = 0, methylatedGpC = 0, unmethylatedGpC = 0;
        for (int index = 0; index < seq.Length; index++)
        {
            char b = seq[index];
            if (b is not ('C' or 'G'))
                continue;
            int pos = index + 1; // Perl pos($seq) after the match
            string triNt, upstream;
            if (b == 'C')
            {
                triNt = PerlSubstr(ext, pos + 1, 3);
                upstream = PerlSubstr(ext, pos, 3);
            }
            else
            {
                triNt = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(ext, pos - 1, 3));
                upstream = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(ext, pos, 3));
            }

            if (triNt.Length < 3)
                continue;
            string context = NomeContext(triNt);
            if (context.Length == 0 || !calls.TryGetValue(pos + offset - 1, out var call))
                continue;
            bool methylated = call.State == '+';
            switch (context)
            {
                case "CG" when call.Call is 'z' or 'Z':
                    if (upstream is "ACG" or "TCG")
                    {
                        if (methylated) methylatedCpG++; else unmethylatedCpG++;
                    }

                    break;
                case "CHG" when call.Call is 'x' or 'X':
                case "CHH" when call.Call is 'h' or 'H':
                    if (upstream.StartsWith("GC", StringComparison.Ordinal))
                    {
                        if (methylated) methylatedGpC++; else unmethylatedGpC++;
                    }

                    break;
            }
        }

        return new NomeReadCounts(id, chromosome, offset, end, methylatedCpG, unmethylatedCpG, methylatedGpC, unmethylatedGpC);
    }

    // `^CG` is CG, `^C.{1}G$` is CHG, `^C.{2}$` is CHH; anything else has no context (the script warns and skips the position).
    private static string NomeContext(string triNt)
    {
        if (triNt[0] != 'C')
            return string.Empty;
        if (triNt[1] == 'G')
            return "CG";
        return triNt[2] == 'G' ? "CHG" : "CHH";
    }
}
