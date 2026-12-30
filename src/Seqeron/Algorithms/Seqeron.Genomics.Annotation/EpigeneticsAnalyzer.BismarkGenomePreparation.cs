using System.Text;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A2.4) — step II of bismark_genome_preparation v0.24.2: the C->T and G->A converted genome FASTA files (Bisulfite_Genome/CT_conversion, GA_conversion).
public static partial class EpigeneticsAnalyzer
{
    /// <summary>A FASTA file of the genome folder.</summary>
    /// <param name="Name">File name (kept for messages only; the converted names derive from the chromosome names).</param>
    /// <param name="Text">The file text, exactly as read (the script keeps the line structure of each file).</param>
    public sealed record GenomeFastaFile(string Name, string Text);

    /// <summary>The converted genome of <see cref="ConvertGenomeFiles"/>.</summary>
    /// <param name="Files">The converted FASTA files with their folder (<c>CT_conversion/genome_mfa.CT_conversion.fa</c>, <c>GA_conversion/genome_mfa.GA_conversion.fa</c>, or per chromosome <c>CT_conversion/chr1.CT_conversion.fa</c> ... with <c>SingleFasta</c>).</param>
    /// <param name="TotalCT">Total number of C->T (or T->C with <c>Slam</c>) conversions.</param>
    /// <param name="TotalGA">Total number of G->A (or A->G) conversions.</param>
    /// <param name="PerChromosome">The conversions per chromosome, in file order (the script's verbose table).</param>
    public sealed record BismarkGenomeConversion(IReadOnlyList<BismarkOutputFile> Files, long TotalCT, long TotalGA, IReadOnlyList<(string Chromosome, long CT, long GA)> PerChromosome);

    /// <summary>
    /// The bisulfite conversion of a genome as <c>bismark_genome_preparation</c> writes it: each chromosome becomes <c>&gt;name_CT_converted</c> / <c>&gt;name_GA_converted</c> (name = the first word of the header),
    /// followed by its sequence lines upper-cased, every character other than <c>A C G T N</c> (and line ends) turned into <c>N</c>, then all <c>C</c> into <c>T</c> (CT file) or all <c>G</c> into <c>A</c> (GA file).
    /// The input lines are written as they are read (no re-wrapping); by default all chromosomes go into one multi-FASTA file per conversion, with <paramref name="singleFasta"/> into one file per chromosome.
    /// With <paramref name="slam"/> the SLAM-seq conversions T->C and A->G are applied instead.
    /// </summary>
    /// <param name="files">The FASTA files of the genome folder, in the order the script reads them (its glob order).</param>
    /// <param name="singleFasta"><c>--single_fasta</c>.</param>
    /// <param name="slam"><c>--slam</c>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="files"/> is null.</exception>
    /// <exception cref="ArgumentException">A file is not in FASTA format, a chromosome name is empty or occurs twice, or there are no files.</exception>
    public static BismarkGenomeConversion ConvertGenomeFiles(IReadOnlyList<GenomeFastaFile> files, bool singleFasta = false, bool slam = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        if (files.Count == 0)
            throw new ArgumentException("The genome folder does not contain any sequence files in FastA format.", nameof(files));

        var outputs = new List<BismarkOutputFile>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var perChromosome = new List<(string, long, long)>();
        StringBuilder? ct = null, ga = null;
        string? chromosome = null;
        long chromosomeCt = 0, chromosomeGa = 0, totalCt = 0, totalGa = 0;
        char ctFrom = slam ? 'T' : 'C', ctTo = slam ? 'C' : 'T', gaFrom = slam ? 'A' : 'G', gaTo = slam ? 'G' : 'A';

        if (!singleFasta)
        {
            ct = new StringBuilder();
            ga = new StringBuilder();
        }

        void Flush()
        {
            if (chromosome is null)
                return;
            perChromosome.Add((chromosome, chromosomeCt, chromosomeGa));
            if (singleFasta)
            {
                outputs.Add(new BismarkOutputFile($"CT_conversion/{chromosome}.CT_conversion.fa", ct!.ToString()));
                outputs.Add(new BismarkOutputFile($"GA_conversion/{chromosome}.GA_conversion.fa", ga!.ToString()));
            }

            chromosomeCt = chromosomeGa = 0;
        }

        void Start(string header, string fileName)
        {
            Flush();
            if (!header.StartsWith('>'))
                throw new ArgumentException($"The specified chromosome ({header}) file '{fileName}' doesn't seem to be in FASTA format as required.");
            var words = header[1..].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            // Perl: split(/\s+/, $header) — a header without a word has no name.
            if (words.Length == 0)
                throw new ArgumentException($"A FASTA header in '{fileName}' has no chromosome name.");
            chromosome = words[0];
            if (!seen.Add(chromosome))
                throw new ArgumentException($"Chromosome name '{chromosome}' already exists. Please make sure all chromosomes have a unique name.");
            if (singleFasta)
            {
                ct = new StringBuilder();
                ga = new StringBuilder();
            }

            ct!.Append('>').Append(chromosome).Append("_CT_converted\n");
            ga!.Append('>').Append(chromosome).Append("_GA_converted\n");
        }

        foreach (var file in files)
        {
            ArgumentNullException.ThrowIfNull(file);
            int pos = 0;
            bool first = true;
            while (pos < file.Text.Length)
            {
                int eol = file.Text.IndexOf('\n', pos);
                int end = eol < 0 ? file.Text.Length : eol + 1;
                string line = file.Text[pos..end];
                pos = end;
                if (first || line[0] == '>')
                {
                    Start(line.TrimEnd('\n'), file.Name);
                    first = false;
                    continue;
                }

                var sequence = new StringBuilder(line.Length);
                foreach (char c0 in line)
                {
                    char c = SequenceCase.ToUpperAscii(c0);
                    sequence.Append(c is 'A' or 'C' or 'G' or 'T' or 'N' or '\n' or '\r' ? c : 'N');
                }

                string s = sequence.ToString();
                int ctCount = s.Count(c => c == ctFrom), gaCount = s.Count(c => c == gaFrom);
                chromosomeCt += ctCount;
                totalCt += ctCount;
                chromosomeGa += gaCount;
                totalGa += gaCount;
                ct!.Append(s.Replace(ctFrom, ctTo));
                ga!.Append(s.Replace(gaFrom, gaTo));
            }

            if (first)
                throw new ArgumentException($"The file '{file.Name}' is empty and not in FASTA format.", nameof(files));
        }

        Flush();
        if (!singleFasta)
        {
            outputs.Add(new BismarkOutputFile("CT_conversion/genome_mfa.CT_conversion.fa", ct!.ToString()));
            outputs.Add(new BismarkOutputFile("GA_conversion/genome_mfa.GA_conversion.fa", ga!.ToString()));
        }

        return new BismarkGenomeConversion(outputs, totalCt, totalGa, perChromosome);
    }
}
