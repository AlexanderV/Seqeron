using System.Globalization;
using System.Text;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — coverage2cytosine of Bismark v0.24.2: the genome-wide cytosine report (CpG or all contexts, zero-coverage positions included), the NOMe-seq filter,
// the GpC report, the CpG strand merge with the discordance filter, the context summary, the tetra/penta-nucleotide contexts and the DRACH (m6A) report. A statement-by-statement
// port of the script: its coordinate conventions and edge behaviour (cytosines within two bases of a chromosome end, the last base, Perl's negative substr offsets) are kept.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>The options of <c>coverage2cytosine</c> (<see cref="SplitByChromosome"/> and <see cref="Gzip"/> decide into which files the rows go: they act in <see cref="GenerateCytosineReportFiles"/> and <see cref="GenerateDrachReportFiles"/>; the row API <see cref="GenerateCytosineReport"/> returns the same rows with or without them).</summary>
    public sealed record CytosineReportOptions
    {
        /// <summary><c>--CX</c>: report every cytosine of the genome (CHG and CHH too); default is CpG only.</summary>
        public bool CxContext { get; init; }

        /// <summary><c>--zero_based</c>: 0-based coordinates in the report (and the 0-based half-open merged coverage).</summary>
        public bool ZeroBased { get; init; }

        /// <summary><c>--coverage_threshold</c>: positions need at least this many calls to be reported; 0 (default) reports every position of the genome, also chromosomes without coverage. Not combinable with <see cref="MergeCpG"/>.</summary>
        public int Threshold { get; init; }

        /// <summary><c>--ff</c>: add the tetra- and penta-nucleotide context columns (empty at a chromosome edge).</summary>
        public bool TetraContext { get; init; }

        /// <summary><c>--nome-seq</c>: CpG report restricted to ACG and TCG, GpC report restricted to GCA, GCC, GCT; sets <see cref="GcContext"/> and, if <see cref="Threshold"/> is 0, a threshold of 1. Needs coverage data from a <c>--CX</c> run.</summary>
        public bool NomeSeq { get; init; }

        /// <summary><c>--gc</c>: also write the GpC-context report and coverage.</summary>
        public bool GcContext { get; init; }

        /// <summary><c>--merge_CpG</c>: also pool the top and bottom strand of every CpG (<c>merged_CpG_evidence.cov</c>). CpG context only.</summary>
        public bool MergeCpG { get; init; }

        /// <summary><c>--discordance</c> (1-100): with <see cref="MergeCpG"/>, CpGs whose strands differ by more than this many percentage points go to <c>discordant_CpG_evidence.cov</c> instead.</summary>
        public int? Discordance { get; init; }

        /// <summary><c>--split_by_chromosome</c>: one report (and one NOMe coverage, GpC report and coverage) per coverage block of a chromosome, named <c>&lt;output&gt;.chr&lt;chromosome&gt;.…</c>; not combinable with <see cref="MergeCpG"/>.</summary>
        public bool SplitByChromosome { get; init; }

        /// <summary><c>--gzip</c>: the report, NOMe/GpC/merged/discordant coverage files are gzip compressed (<c>.gz</c> appended to their names; the context summary stays plain text, as in the script).</summary>
        public bool Gzip { get; init; }
    }

    /// <summary>One output file of <c>coverage2cytosine</c>: its name as the script derives it and its text (a name ending in <c>.gz</c> is written gzip compressed by <see cref="ToBytes"/>).</summary>
    /// <param name="Name">File name (without directory).</param>
    /// <param name="Text">Uncompressed file text.</param>
    public sealed record CytosineReportFile(string Name, string Text)
    {
        /// <summary>Whether the file is gzip compressed (<c>--gzip</c>).</summary>
        public bool IsGzip => Name.EndsWith(".gz", StringComparison.Ordinal);

        /// <summary>The bytes of the file: UTF-8 text, or its gzip stream (RFC 1952; no timestamp or name, so the bytes are reproducible) for a <c>.gz</c> file.</summary>
        public byte[] ToBytes() => ChromHmmGzip.Encode(Text, IsGzip);
    }

    /// <summary>A line of the genome-wide cytosine report (also of the GpC and DRACH reports).</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Position">1-based position of the cytosine (0-based with <see cref="CytosineReportOptions.ZeroBased"/>).</param>
    /// <param name="Strand"><c>+</c> for a C of the top strand, <c>-</c> for the G of a bottom strand cytosine.</param>
    /// <param name="Methylated">Methylated calls.</param>
    /// <param name="Unmethylated">Unmethylated calls.</param>
    /// <param name="Context"><c>CG</c>, <c>CHG</c> or <c>CHH</c> (the DRACH report: the five-nucleotide motif).</param>
    /// <param name="Trinucleotide">Trinucleotide context on the strand of the cytosine.</param>
    /// <param name="Tetranucleotide">Tetranucleotide context (<c>--ff</c>), empty when too close to the end; <c>null</c> without <c>--ff</c>.</param>
    /// <param name="Pentanucleotide">Pentanucleotide context (<c>--ff</c>); <c>null</c> without <c>--ff</c>.</param>
    public readonly record struct CytosineReportRow(
        string Chromosome, int Position, char Strand, int Methylated, int Unmethylated, string Context, string Trinucleotide, string? Tetranucleotide = null, string? Pentanucleotide = null);

    /// <summary>A row of <c>*.cytosine_context_summary.txt</c>: methylated and unmethylated calls of one trinucleotide context and upstream base.</summary>
    /// <param name="UpstreamBase">Base 5' of the cytosine.</param>
    /// <param name="Context">The C-context (<c>CAA</c> … <c>CTT</c>).</param>
    /// <param name="Methylated">Methylated calls.</param>
    /// <param name="Unmethylated">Unmethylated calls.</param>
    public readonly record struct CytosineContextSummaryRow(string UpstreamBase, string Context, long Methylated, long Unmethylated)
    {
        /// <summary>Percent methylation with two decimals, or <c>N/A</c> without calls.</summary>
        public string PercentMethylation => Methylated + Unmethylated > 0 ? PerlNumberFormat.Fixed((double)Methylated / (Methylated + Unmethylated) * 100, 2) : "N/A";
    }

    /// <summary>The outputs of <c>coverage2cytosine</c>.</summary>
    /// <param name="Rows">The cytosine report (<c>*.CpG_report.txt</c> / <c>*.CX_report.txt</c> / <c>*.NOMe.CpG_report.txt</c>), in the script's order: the chromosomes of the coverage file in file order, then (threshold 0) the chromosomes without coverage in ordinal order of name; within a chromosome ascending by position, both strands interleaved.</param>
    /// <param name="NomeCoverage">The <c>*.NOMe.CpG.cov</c> lines (<c>--nome-seq</c>), one per report row.</param>
    /// <param name="ContextSummary">The context summary file: every trinucleotide context × upstream base in the script's order.</param>
    /// <param name="GpCRows">The GpC report (<c>--gc</c> / <c>--nome-seq</c>).</param>
    /// <param name="GpCCoverage">The <c>*.GpC.cov</c> lines.</param>
    /// <param name="MergedCpG">The <c>*.merged_CpG_evidence.cov</c> lines (<c>--merge_CpG</c>).</param>
    /// <param name="DiscordantCpG">The <c>*.discordant_CpG_evidence.cov</c> lines (two per discordant CpG: top, bottom).</param>
    public sealed record CytosineReport(
        IReadOnlyList<CytosineReportRow> Rows,
        IReadOnlyList<BismarkCoverageRecord> NomeCoverage,
        IReadOnlyList<CytosineContextSummaryRow> ContextSummary,
        IReadOnlyList<CytosineReportRow> GpCRows,
        IReadOnlyList<BismarkCoverageRecord> GpCCoverage,
        IReadOnlyList<BismarkCoverageRecord> MergedCpG,
        IReadOnlyList<BismarkCoverageRecord> DiscordantCpG)
    {
        /// <summary>The report text, tab separated (<c>chr, position, strand, methylated, unmethylated, context, trinucleotide[, tetra, penta]</c>).</summary>
        public string FormatReport() => FormatCytosineRows(Rows);

        /// <summary>The context summary text including its header line.</summary>
        public string FormatContextSummary()
        {
            var sb = new StringBuilder("upstream\tC-context\tfull context\tcount methylated\tcount unmethylated\tpercent methylation\n");
            foreach (var r in ContextSummary)
                sb.Append(r.UpstreamBase).Append('\t').Append(r.Context).Append('\t').Append(r.UpstreamBase).Append(r.Context).Append('\t')
                  .Append(r.Methylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Unmethylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.PercentMethylation).Append('\n');
            return sb.ToString();
        }
    }

    /// <summary>The outputs of <c>coverage2cytosine --drach</c>.</summary>
    /// <param name="Rows">The DRACH-filtered report (<c>*_DRACH_report.txt</c>), per covered chromosome the top strand first, then the bottom strand; <see cref="CytosineReportRow.Context"/> is the DRACH motif.</param>
    /// <param name="Coverage">The <c>*_DRACH.cov</c> lines.</param>
    public sealed record DrachReport(IReadOnlyList<CytosineReportRow> Rows, IReadOnlyList<BismarkCoverageRecord> Coverage)
    {
        /// <summary>The report text.</summary>
        public string FormatReport() => FormatCytosineRows(Rows);

        /// <summary>The coverage text (<c>chr, pos, pos, %.6f, methylated, unmethylated</c>).</summary>
        public string FormatCoverage() => FormatSixDecimalCoverage(Coverage);
    }

    /// <summary>Formats report rows as the script prints them.</summary>
    public static string FormatCytosineRows(IEnumerable<CytosineReportRow> rows)
    {
        ArgumentNullException.ThrowIfNull(rows);
        var sb = new StringBuilder();
        foreach (var r in rows)
        {
            sb.Append(r.Chromosome).Append('\t').Append(r.Position.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Strand).Append('\t')
              .Append(r.Methylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Unmethylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Context).Append('\t').Append(r.Trinucleotide);
            if (r.Tetranucleotide is not null)
                sb.Append('\t').Append(r.Tetranucleotide).Append('\t').Append(r.Pentanucleotide);
            sb.Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>Formats coverage lines whose percentage the script prints with <c>%.6f</c> (NOMe, GpC, DRACH and merged CpG files).</summary>
    public static string FormatSixDecimalCoverage(IEnumerable<BismarkCoverageRecord> records)
    {
        ArgumentNullException.ThrowIfNull(records);
        var sb = new StringBuilder();
        foreach (var r in records)
            sb.Append(r.Chromosome).Append('\t').Append(r.Start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.End.ToString(CultureInfo.InvariantCulture)).Append('\t')
              .Append(PerlNumberFormat.Fixed(r.Percentage, 6)).Append('\t').Append(r.Methylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Unmethylated.ToString(CultureInfo.InvariantCulture)).Append('\n');
        return sb.ToString();
    }

    /// <summary>Reads a Bismark coverage file (<c>chr, start, end, percentage, methylated, unmethylated</c>, 1-based; <c>bismark2bedGraph</c> or the extractor's <c>--bedGraph</c> output).</summary>
    /// <param name="lines">Lines of the file.</param>
    public static IReadOnlyList<BismarkCoverageRecord> ParseBismarkCoverage(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var records = new List<BismarkCoverageRecord>();
        foreach (var line in lines)
        {
            if (line.Length == 0)
                continue;
            var f = line.TrimEnd('\r', '\n').Split('\t');
            if (f.Length < 6)
                throw new FormatException($"A Bismark coverage line needs six tab-separated fields: '{line}'.");
            records.Add(new BismarkCoverageRecord(
                f[0], int.Parse(f[1], CultureInfo.InvariantCulture), int.Parse(f[2], CultureInfo.InvariantCulture),
                double.Parse(f[3], CultureInfo.InvariantCulture), int.Parse(f[4], CultureInfo.InvariantCulture), int.Parse(f[5], CultureInfo.InvariantCulture)));
        }

        return records;
    }

    #endregion

    #region Genome-wide cytosine report

    /// <summary>
    /// <c>coverage2cytosine</c>: the genome-wide cytosine report. Every C of the top strand and every G (the cytosine of the bottom strand) of each chromosome is listed with its
    /// methylated and unmethylated call counts from the coverage records (0/0 where uncovered) and its trinucleotide context, unless it has fewer than
    /// <see cref="CytosineReportOptions.Threshold"/> calls. Cytosines whose trinucleotide cannot be read (a top-strand C in the last two bases, a G in the first two) and the last base
    /// of a chromosome are not reported, as in the script.
    /// </summary>
    /// <param name="genome">Chromosome name and sequence (case-insensitive; the script upper-cases).</param>
    /// <param name="coverage">The coverage records (<see cref="BismarkBedGraphResult.Coverage"/> or <see cref="ParseBismarkCoverage"/>), sorted by chromosome blocks as <c>bismark2bedGraph</c> writes them; the position is the 1-based <see cref="BismarkCoverageRecord.Start"/>, a later record of the same start replaces an earlier one, and a chromosome that reappears after another is processed again (the script does so).</param>
    /// <param name="options">The options; <c>null</c> = defaults (CpG, 1-based, threshold 0).</param>
    /// <returns>The report and the optional extra files.</returns>
    /// <exception cref="ArgumentException">The option combination is rejected by the script (CX with merge or nome-seq, merge with nome-seq or a threshold, discordance without merge or outside 1-100, a negative threshold) or the chromosome names are not unique.</exception>
    public static CytosineReport GenerateCytosineReport(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, CytosineReportOptions? options = null) =>
        GenerateCytosineReportCore(genome, coverage, options, null);

    // The rows per coverage block of one chromosome (the unit of --split_by_chromosome files).
    private sealed class ReportSegment(string chromosome, bool covered)
    {
        public string Chromosome { get; } = chromosome;
        public bool Covered { get; } = covered;
        public int Rows { get; set; }
        public int Nome { get; set; }
        public int GpC { get; set; }
        public int GpCCoverage { get; set; }
    }

    private static CytosineReport GenerateCytosineReportCore(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, CytosineReportOptions? options, List<ReportSegment>? segments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(coverage);
        options ??= new CytosineReportOptions();
        int threshold = ValidateCytosineReportOptions(options);
        bool gc = options.GcContext || options.NomeSeq;
        var chromosomes = ToGenomeMap(genome);

        var rows = new List<CytosineReportRow>();
        var nomeCoverage = new List<BismarkCoverageRecord>();
        var summary = NewContextSummary();
        var processed = chromosomes.Keys.ToDictionary(k => k, _ => false, StringComparer.Ordinal);

        // The script keeps the coverage of one chromosome block at a time and writes the report when the chromosome changes.
        var blocks = new List<(string Chromosome, Dictionary<int, (int Methylated, int Unmethylated)> Positions)>();
        foreach (var record in coverage)
        {
            if (blocks.Count == 0 || blocks[^1].Chromosome != record.Chromosome)
                blocks.Add((record.Chromosome, new Dictionary<int, (int, int)>()));
            blocks[^1].Positions[record.Start] = (record.Methylated, record.Unmethylated);
        }

        foreach (var (chromosome, positions) in blocks)
        {
            var segment = new ReportSegment(chromosome, true);
            segments?.Add(segment);
            if (!chromosomes.TryGetValue(chromosome, out var sequence))
                continue;
            processed[chromosome] = true;
            int rowsBefore = rows.Count, nomeBefore = nomeCoverage.Count;
            WriteChromosomeReport(chromosome, sequence, positions, options, threshold, rows, nomeCoverage, summary);
            segment.Rows = rows.Count - rowsBefore;
            segment.Nome = nomeCoverage.Count - nomeBefore;
        }

        // Chromosomes without any coverage: only reported without a coverage threshold (the script prints their zero-count rows).
        if (threshold == 0)
        {
            foreach (var chromosome in processed.Where(kv => !kv.Value).Select(kv => kv.Key).Order(StringComparer.Ordinal))
            {
                int rowsBefore = rows.Count;
                WriteChromosomeReport(chromosome, chromosomes[chromosome], new Dictionary<int, (int, int)>(), options, threshold, rows, nomeCoverage, summary, countContexts: false);
                segments?.Add(new ReportSegment(chromosome, false) { Rows = rows.Count - rowsBefore });
            }
        }

        var gpcRows = new List<CytosineReportRow>();
        var gpcCoverage = new List<BismarkCoverageRecord>();
        if (gc)
        {
            int gcThreshold = Math.Max(threshold, 1);
            for (int b = 0; b < blocks.Count; b++)
            {
                var (chromosome, positions) = blocks[b];
                if (!chromosomes.TryGetValue(chromosome, out var sequence))
                    continue;
                int gpcBefore = gpcRows.Count, covBefore = gpcCoverage.Count;
                WriteGpCReport(chromosome, sequence, positions, gcThreshold, options.NomeSeq, gpcRows, gpcCoverage);
                if (segments is not null)
                {
                    segments[b].GpC = gpcRows.Count - gpcBefore;
                    segments[b].GpCCoverage = gpcCoverage.Count - covBefore;
                }
            }
        }

        var merged = new List<BismarkCoverageRecord>();
        var discordant = new List<BismarkCoverageRecord>();
        if (options.MergeCpG)
            MergeCpGReportRows(rows, options.ZeroBased, options.Discordance, merged, discordant);

        return new CytosineReport(rows, nomeCoverage, SummaryRows(summary), gpcRows, gpcCoverage, merged, discordant);
    }

    /// <summary>
    /// <c>coverage2cytosine</c> with its file layout: the output files of the script, named and filled as the script writes them (<c>-o</c> = <paramref name="outputName"/>):
    /// the report (<c>.CpG_report.txt</c>, <c>.CX_report.txt</c>, <c>.NOMe.CpG_report.txt</c>) with the NOMe coverage, the context summary, the GpC report and coverage, the merged and discordant coverage;
    /// with <see cref="CytosineReportOptions.SplitByChromosome"/> one set per coverage block of a chromosome (<c>&lt;output&gt;.chr&lt;chromosome&gt;</c>, a chromosome that returns later in the coverage
    /// overwrites its earlier file, a chromosome absent from the genome gives an empty file, the chromosomes without coverage follow in sorted order when the threshold is 0), and with
    /// <see cref="CytosineReportOptions.Gzip"/> the <c>.gz</c> names (the context summary is never compressed). In split mode the script prints the whole-genome context summary into the file of
    /// the last chromosome it opened and leaves the other summary files empty; this is kept.
    /// </summary>
    /// <param name="genome">Chromosome name and sequence.</param>
    /// <param name="coverage">Coverage records as for <see cref="GenerateCytosineReport"/>; at least one is required (the script stops without a covered chromosome).</param>
    /// <param name="options">The options; <c>null</c> = defaults.</param>
    /// <param name="outputName">The <c>-o/--output</c> name (default <c>x</c>); a trailing <c>.CpG_report.txt</c> (<c>.CX_report.txt</c> with <c>--CX</c>) is dropped as the script does.</param>
    /// <exception cref="ArgumentException">As <see cref="GenerateCytosineReport"/>, or no coverage record, or an empty output name.</exception>
    public static IReadOnlyList<CytosineReportFile> GenerateCytosineReportFiles(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, CytosineReportOptions? options = null, string outputName = "x")
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentException.ThrowIfNullOrEmpty(outputName);
        options ??= new CytosineReportOptions();
        var records = coverage as IReadOnlyList<BismarkCoverageRecord> ?? coverage.ToList();
        if (records.Count == 0)
            throw new ArgumentException("No coverage record: the script stops without a covered chromosome.", nameof(coverage));

        var segments = new List<ReportSegment>();
        var report = GenerateCytosineReportCore(genome, records, options, segments);
        bool nome = options.NomeSeq;
        string gz = options.Gzip ? ".gz" : string.Empty;
        var files = new LayoutFiles();
        string lastSummaryName = string.Empty;

        // handle_filehandles: once for the genome, or for every coverage block / uncovered chromosome with --split_by_chromosome
        string reportSuffix = CytosineReportSuffix(options) + gz;
        if (options.SplitByChromosome)
        {
            int row = 0, nomeRow = 0;
            foreach (var segment in segments)
            {
                string coverageName = $"{outputName}.chr{segment.Chromosome}";
                string reportName = coverageName[..^StrippedSuffixLength(coverageName, options.CxContext)];
                lastSummaryName = reportName + ".cytosine_context_summary.txt";
                files.Set(lastSummaryName, string.Empty);
                files.Set(reportName + reportSuffix, FormatCytosineRows(report.Rows.Skip(row).Take(segment.Rows)));
                if (nome)
                    files.Set(coverageName + ".NOMe.CpG.cov" + gz, FormatSixDecimalCoverage(report.NomeCoverage.Skip(nomeRow).Take(segment.Nome)));
                row += segment.Rows;
                nomeRow += segment.Nome;
            }
        }
        else
        {
            string reportName = outputName[..^StrippedSuffixLength(outputName, options.CxContext)];
            lastSummaryName = reportName + ".cytosine_context_summary.txt";
            files.Set(reportName + reportSuffix, report.FormatReport());
            if (nome)
                files.Set(outputName + ".NOMe.CpG.cov" + gz, FormatSixDecimalCoverage(report.NomeCoverage));
        }

        files.Set(lastSummaryName, report.FormatContextSummary());

        if (options.GcContext || nome)
        {
            // generate_GC_context_report: the file names derive from -o only (the CpG/CX suffix is not removed)
            string tag = nome ? ".NOMe" : string.Empty;
            if (options.SplitByChromosome)
            {
                int gpc = 0, gpcCov = 0;
                foreach (var segment in segments.Where(s => s.Covered))
                {
                    string partial = $"{outputName}.chr{segment.Chromosome}{tag}";
                    files.Set(partial + ".GpC_report.txt" + gz, FormatCytosineRows(report.GpCRows.Skip(gpc).Take(segment.GpC)));
                    files.Set(partial + ".GpC.cov" + gz, FormatSixDecimalCoverage(report.GpCCoverage.Skip(gpcCov).Take(segment.GpCCoverage)));
                    gpc += segment.GpC;
                    gpcCov += segment.GpCCoverage;
                }
            }
            else
            {
                files.Set(outputName + tag + ".GpC_report.txt" + gz, FormatCytosineRows(report.GpCRows));
                files.Set(outputName + tag + ".GpC.cov" + gz, FormatSixDecimalCoverage(report.GpCCoverage));
            }
        }

        if (options.MergeCpG)
        {
            // combine_CpGs_to_single_CG_entity: named after the report file, whose .gz and .txt are dropped
            string reportFile = outputName[..^StrippedSuffixLength(outputName, options.CxContext)] + ".CpG_report.txt";
            string baseName = reportFile[..^".txt".Length];
            files.Set(baseName + ".merged_CpG_evidence.cov" + gz, FormatSixDecimalCoverage(report.MergedCpG));
            if (options.Discordance is not null)
                files.Set(baseName + ".discordant_CpG_evidence.cov" + gz, FormatSixDecimalCoverage(report.DiscordantCpG));
        }

        return files.ToList();
    }

    private static string CytosineReportSuffix(CytosineReportOptions options)
    {
        if (options.NomeSeq)
            return ".NOMe.CpG_report.txt";
        return options.CxContext ? ".CX_report.txt" : ".CpG_report.txt";
    }

    // $cytosine_report_file =~ s/\.CX_report.txt$// (--CX) or s/\.CpG_report.txt$// : the length of the removed suffix.
    private static int StrippedSuffixLength(string name, bool cx)
    {
        string suffix = cx ? ".CX_report.txt" : ".CpG_report.txt";
        return name.EndsWith(suffix, StringComparison.Ordinal) ? suffix.Length : 0;
    }

    // Output files in order of creation; opening an existing name again truncates it, as the script's '>' open does.
    private sealed class LayoutFiles
    {
        private readonly List<string> _order = [];
        private readonly Dictionary<string, string> _text = new(StringComparer.Ordinal);

        public void Set(string name, string text)
        {
            if (_text.TryAdd(name, text))
                _order.Add(name);
            else
                _text[name] = text;
        }

        public IReadOnlyList<CytosineReportFile> ToList() => _order.Select(n => new CytosineReportFile(n, _text[n])).ToList();
    }

    private static int ValidateCytosineReportOptions(CytosineReportOptions options)
    {
        if (options.MergeCpG && options.CxContext)
            throw new ArgumentException("Merging individual CpG calls into a single CpG dinucleotide entity is only supported for CpG context (not CxContext).", nameof(options));
        if (options.NomeSeq && options.CxContext)
            throw new ArgumentException("NOMe-seq filtering only works for CpG context, not CxContext.", nameof(options));
        if (options.NomeSeq && options.MergeCpG)
            throw new ArgumentException("NOMe-seq filtering does not work in conjunction with MergeCpG (some positions may be filtered out).", nameof(options));
        if (options.Discordance is { } d)
        {
            if (!options.MergeCpG)
                throw new ArgumentException("Top/bottom strand CpG discordance filtering requires MergeCpG.", nameof(options));
            if (d < 1 || d > 100)
                throw new ArgumentException("The discordance has to be a methylation percentage difference between 1 and 100.", nameof(options));
        }

        if (options.SplitByChromosome && options.MergeCpG)
            throw new ArgumentException("Merging individual CpG calls into a single CpG dinucleotide entity is only supported if a single CpG report is written out (not SplitByChromosome).", nameof(options));
        if (options.Threshold < 0)
            throw new ArgumentException("The coverage threshold must not be negative.", nameof(options));
        if (options.Threshold > 0 && options.MergeCpG)
            throw new ArgumentException("A coverage threshold cannot be specified together with MergeCpG.", nameof(options));
        return options.NomeSeq && options.Threshold == 0 ? 1 : options.Threshold;
    }

    private static Dictionary<string, string> ToGenomeMap(IEnumerable<KeyValuePair<string, string>> genome)
    {
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (name, sequence) in genome)
        {
            if (string.IsNullOrEmpty(name) || !map.TryAdd(name, SequenceExtensions.ToUpperAscii(sequence ?? string.Empty)))
                throw new ArgumentException("Chromosome names must be non-empty and unique.", nameof(genome));
        }

        return map;
    }

    // One pass over a chromosome (the script's loop over /([CG])/g).
    private static void WriteChromosomeReport(
        string chromosome, string sequence, Dictionary<int, (int Methylated, int Unmethylated)> coverage, CytosineReportOptions options, int threshold,
        List<CytosineReportRow> rows, List<BismarkCoverageRecord> nomeCoverage, Dictionary<(string Context, char Upstream), (long Methylated, long Unmethylated)> summary, bool countContexts = true)
    {
        int length = sequence.Length;
        for (int index = 0; index < length; index++)
        {
            char c = sequence[index];
            if (c != 'C' && c != 'G')
                continue;

            int pos = index + 1;
            string tri;
            string upstream;
            string? tetra = null, penta = null;
            char strand;
            if (c == 'C')
            {
                tri = PerlSubstr(sequence, pos - 1, 3);
                upstream = PerlSubstr(sequence, pos - 2, 3);
                strand = '+';
                if (options.TetraContext)
                {
                    tetra = length >= pos - 1 + 4 ? PerlSubstr(sequence, pos - 1, 4) : string.Empty;
                    penta = length >= pos - 1 + 5 ? PerlSubstr(sequence, pos - 1, 5) : string.Empty;
                }
            }
            else
            {
                tri = pos - 3 < 0 ? PerlSubstr(sequence, 0, pos) : PerlSubstr(sequence, pos - 3, 3);
                tri = SequenceExtensions.ReverseComplementAcgt(tri);
                upstream = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 2, 3));
                strand = '-';
                if (options.TetraContext)
                {
                    tetra = pos - 4 >= 0 ? SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 4, 4)) : string.Empty;
                    penta = pos - 5 >= 0 ? SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 5, 5)) : string.Empty;
                }
            }

            if (tri.Length < 3 || length - pos == 0)
                continue;

            coverage.TryGetValue(pos, out var counts);
            if (counts.Methylated + counts.Unmethylated < threshold)
                continue;

            string? context = CytosineContextOf(tri);
            if (context is null)
                continue;

            if (countContexts)
                RecordContext(summary, tri, upstream, counts.Methylated, counts.Unmethylated);

            if (!options.CxContext)
            {
                if (context != "CG")
                    continue;
                if (options.NomeSeq && upstream != "ACG" && upstream != "TCG")
                    continue;
            }

            int printed = options.ZeroBased ? pos - 1 : pos;
            rows.Add(new CytosineReportRow(chromosome, printed, strand, counts.Methylated, counts.Unmethylated, context, tri, tetra, penta));
            if (options.NomeSeq && !options.CxContext)
            {
                double percent = (double)counts.Methylated / (counts.Methylated + counts.Unmethylated) * 100;
                nomeCoverage.Add(new BismarkCoverageRecord(chromosome, printed, printed, double.Parse(PerlNumberFormat.Fixed(percent, 6), CultureInfo.InvariantCulture), counts.Methylated, counts.Unmethylated));
            }
        }
    }

    // /^CG/ -> CG, /^C.{1}G$/ -> CHG, /^C.{2}$/ -> CHH (any base for H, as in the script); anything else has no context.
    private static string? CytosineContextOf(string trinucleotide)
    {
        if (trinucleotide.Length != 3 || trinucleotide[0] != 'C')
            return null;
        if (trinucleotide[1] == 'G')
            return "CG";
        return trinucleotide[2] == 'G' ? "CHG" : "CHH";
    }

    #endregion

    #region Context summary

    private static Dictionary<(string Context, char Upstream), (long Methylated, long Unmethylated)> NewContextSummary()
    {
        var summary = new Dictionary<(string, char), (long, long)>();
        foreach (char b1 in "ACGT")
        {
            foreach (char b2 in "ACGT")
            {
                foreach (char up in "ACGT")
                    summary[("C" + b1 + b2, up)] = (0, 0);
            }
        }

        return summary;
    }

    // context_reporting: only trinucleotides and upstream bases of A, C, G, T count.
    private static void RecordContext(Dictionary<(string Context, char Upstream), (long Methylated, long Unmethylated)> summary, string trinucleotide, string upstream, int methylated, int unmethylated)
    {
        char upstreamBase = upstream.Length > 0 ? upstream[0] : '\0';
        if (trinucleotide.Any(b => "ACTG".IndexOf(b) < 0) || "ACTG".IndexOf(upstreamBase) < 0)
            return;
        var key = (trinucleotide, upstreamBase);
        var (m, u) = summary[key];
        summary[key] = (m + methylated, u + unmethylated);
    }

    private static List<CytosineContextSummaryRow> SummaryRows(Dictionary<(string Context, char Upstream), (long Methylated, long Unmethylated)> summary) =>
        summary.OrderBy(kv => kv.Key.Context, StringComparer.Ordinal).ThenBy(kv => kv.Key.Upstream)
            .Select(kv => new CytosineContextSummaryRow(kv.Key.Upstream.ToString(), kv.Key.Context, kv.Value.Methylated, kv.Value.Unmethylated)).ToList();

    #endregion

    #region GpC report

    private static void WriteGpCReport(
        string chromosome, string sequence, Dictionary<int, (int Methylated, int Unmethylated)> coverage, int threshold, bool nome,
        List<CytosineReportRow> rows, List<BismarkCoverageRecord> coverageRows)
    {
        int at = 0;
        while ((at = sequence.IndexOf("GC", at, StringComparison.Ordinal)) >= 0)
        {
            int pos = at + 2; // pos of the regex match end: the 1-based position of the C
            at += 2;
            string topTri = PerlSubstr(sequence, pos - 1, 3);
            string bottomTri = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 4, 3));
            if (topTri.Length < 3 || bottomTri.Length < 3)
                continue;

            coverage.TryGetValue(pos, out var top);
            coverage.TryGetValue(pos - 1, out var bottom);
            string? topContext = CytosineContextOf(topTri);
            if (topContext is null)
                continue;
            string? bottomContext = CytosineContextOf(bottomTri);
            if (bottomContext is null)
                continue;

            if (bottom.Methylated + bottom.Unmethylated >= threshold && !(nome && bottomContext == "CG"))
                AddGpC(chromosome, pos - 1, '-', bottom, bottomContext, bottomTri, rows, coverageRows);
            if (top.Methylated + top.Unmethylated >= threshold && !(nome && topContext == "CG"))
                AddGpC(chromosome, pos, '+', top, topContext, topTri, rows, coverageRows);
        }
    }

    private static void AddGpC(
        string chromosome, int position, char strand, (int Methylated, int Unmethylated) counts, string context, string trinucleotide,
        List<CytosineReportRow> rows, List<BismarkCoverageRecord> coverageRows)
    {
        double percent = (double)counts.Methylated / (counts.Methylated + counts.Unmethylated) * 100;
        coverageRows.Add(new BismarkCoverageRecord(chromosome, position, position, double.Parse(PerlNumberFormat.Fixed(percent, 6), CultureInfo.InvariantCulture), counts.Methylated, counts.Unmethylated));
        rows.Add(new CytosineReportRow(chromosome, position, strand, counts.Methylated, counts.Unmethylated, context, trinucleotide));
    }

    #endregion

    #region --merge_CpG and --discordance

    // combine_CpGs_to_single_CG_entity: reads the report two lines at a time (top, bottom) and handles the shift at a chromosome start as the script does.
    private static void MergeCpGReportRows(
        List<CytosineReportRow> report, bool zero, int? discordance, List<BismarkCoverageRecord> merged, List<BismarkCoverageRecord> discordant)
    {
        int next = 0;
        CytosineReportRow? Read() => next < report.Count ? report[next++] : null;
        int minimumPosition = zero ? 1 : 2;

        while (true)
        {
            var line1 = Read();
            var line2 = Read();
            if (line1 is null || line2 is null)
                break;

            if (line1.Value.Position < minimumPosition)
            {
                if (line1.Value.Chromosome != line2.Value.Chromosome)
                {
                    CytosineReportRow? candidate;
                    while ((candidate = Read()) is not null)
                    {
                        line1 = line2;
                        line2 = candidate;
                        if (line1.Value.Chromosome == line2.Value.Chromosome)
                            break;
                    }

                    if (line1.Value.Position < minimumPosition)
                    {
                        line1 = line2;
                        line2 = Read();
                    }
                }
                else
                {
                    line1 = line2;
                    line2 = Read();
                }
            }

            if (line2 is null || line1.Value.Context != "CG")
                throw new InvalidOperationException("The context of a line of the CpG report was not CG.");
            if (line2.Value.Context != "CG")
                throw new InvalidOperationException("The context of the second line of a CpG pair was not CG.");
            var top = line1.Value;
            var bottom = line2.Value;
            if (top.Strand != '+' || bottom.Strand != '-')
                throw new InvalidOperationException("The strands of two consecutive CpG report lines were not + and -.");
            if (bottom.Position != top.Position + 1)
                throw new InvalidOperationException("The reported positions of a CpG pair were not spaced 1 bp apart.");
            if (top.Chromosome != bottom.Chromosome)
                throw new InvalidOperationException("The chromosomes of a CpG pair did not match.");

            if (discordance is { } cutoff && top.Methylated + top.Unmethylated != 0 && bottom.Methylated + bottom.Unmethylated != 0)
            {
                double percentTop = RoundedSixDecimals((double)top.Methylated / (top.Methylated + top.Unmethylated) * 100);
                double percentBottom = RoundedSixDecimals((double)bottom.Methylated / (bottom.Methylated + bottom.Unmethylated) * 100);
                if (Math.Abs(percentTop - percentBottom) > cutoff)
                {
                    int end1 = zero ? top.Position + 1 : top.Position;
                    int end2 = zero ? bottom.Position + 1 : bottom.Position;
                    discordant.Add(new BismarkCoverageRecord(top.Chromosome, top.Position, end1, percentTop, top.Methylated, top.Unmethylated));
                    discordant.Add(new BismarkCoverageRecord(bottom.Chromosome, bottom.Position, end2, percentBottom, bottom.Methylated, bottom.Unmethylated));
                    continue;
                }
            }

            int pooledMethylated = top.Methylated + bottom.Methylated;
            int pooledUnmethylated = top.Unmethylated + bottom.Unmethylated;
            if (pooledMethylated + pooledUnmethylated == 0)
                continue;
            double pooled = RoundedSixDecimals((double)pooledMethylated / (pooledMethylated + pooledUnmethylated) * 100);
            merged.Add(new BismarkCoverageRecord(top.Chromosome, top.Position, zero ? bottom.Position + 1 : bottom.Position, pooled, pooledMethylated, pooledUnmethylated));
        }
    }

    // sprintf("%.6f", x) read back as a number.
    private static double RoundedSixDecimals(double percent) => double.Parse(PerlNumberFormat.Fixed(percent, 6), CultureInfo.InvariantCulture);

    #endregion

    #region --drach

    /// <summary>
    /// <c>coverage2cytosine --drach</c> (m6A): the cytosines that follow an A in the DRACH motif (D = A/G/T, R = A/G, H = A/C/T) on either strand, with the coverage of
    /// the covered chromosomes. The top strand is searched for <c>AC</c> (the C at the motif's position 4 of 5), the bottom strand for <c>GT</c>; a motif is kept when its first base is not C,
    /// the second is A or G and the last is not G. Only covered chromosomes are reported, and the coverage threshold is at least 1.
    /// </summary>
    /// <param name="genome">Chromosome name and sequence.</param>
    /// <param name="coverage">Coverage records as for <see cref="GenerateCytosineReport"/>.</param>
    /// <param name="threshold">Minimum calls; values below 1 are raised to 1 (the script does so).</param>
    public static DrachReport GenerateDrachReport(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, int threshold = 1) =>
        GenerateDrachReportCore(genome, coverage, threshold, null);

    /// <summary>
    /// <c>coverage2cytosine --drach</c> with its file layout: <c>&lt;output&gt;_DRACH_report.txt</c> and <c>&lt;output&gt;_DRACH.cov</c>, with <paramref name="splitByChromosome"/> one pair per coverage block
    /// (<c>&lt;output&gt;.chr&lt;chromosome&gt;_DRACH_report.txt</c>; a returning chromosome overwrites its earlier file, a chromosome absent from the genome gives empty files) and with
    /// <paramref name="gzip"/> the <c>.gz</c> names.
    /// </summary>
    /// <param name="genome">Chromosome name and sequence.</param>
    /// <param name="coverage">Coverage records (at least one, as the script stops otherwise).</param>
    /// <param name="threshold">Minimum calls; values below 1 are raised to 1.</param>
    /// <param name="splitByChromosome"><c>--split_by_chromosome</c>.</param>
    /// <param name="gzip"><c>--gzip</c>.</param>
    /// <param name="outputName">The <c>-o/--output</c> name (default <c>x</c>; unlike the cytosine report, no suffix is dropped).</param>
    public static IReadOnlyList<CytosineReportFile> GenerateDrachReportFiles(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, int threshold = 1, bool splitByChromosome = false, bool gzip = false, string outputName = "x")
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentException.ThrowIfNullOrEmpty(outputName);
        var records = coverage as IReadOnlyList<BismarkCoverageRecord> ?? coverage.ToList();
        if (records.Count == 0)
            throw new ArgumentException("No coverage record: the script stops without a covered chromosome.", nameof(coverage));
        var segments = new List<ReportSegment>();
        var report = GenerateDrachReportCore(genome, records, threshold, segments);
        string gz = gzip ? ".gz" : string.Empty;
        var files = new LayoutFiles();
        if (!splitByChromosome)
        {
            files.Set(outputName + "_DRACH_report.txt" + gz, report.FormatReport());
            files.Set(outputName + "_DRACH.cov" + gz, report.FormatCoverage());
            return files.ToList();
        }

        int at = 0;
        foreach (var segment in segments)
        {
            string partial = $"{outputName}.chr{segment.Chromosome}";
            files.Set(partial + "_DRACH_report.txt" + gz, FormatCytosineRows(report.Rows.Skip(at).Take(segment.Rows)));
            files.Set(partial + "_DRACH.cov" + gz, FormatSixDecimalCoverage(report.Coverage.Skip(at).Take(segment.Rows)));
            at += segment.Rows;
        }

        return files.ToList();
    }

    private static DrachReport GenerateDrachReportCore(
        IEnumerable<KeyValuePair<string, string>> genome, IEnumerable<BismarkCoverageRecord> coverage, int threshold, List<ReportSegment>? segments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentOutOfRangeException.ThrowIfNegative(threshold);
        threshold = Math.Max(threshold, 1);
        var chromosomes = ToGenomeMap(genome);

        var blocks = new List<(string Chromosome, Dictionary<int, (int Methylated, int Unmethylated)> Positions)>();
        foreach (var record in coverage)
        {
            if (blocks.Count == 0 || blocks[^1].Chromosome != record.Chromosome)
                blocks.Add((record.Chromosome, new Dictionary<int, (int, int)>()));
            blocks[^1].Positions[record.Start] = (record.Methylated, record.Unmethylated);
        }

        var rows = new List<CytosineReportRow>();
        var coverageRows = new List<BismarkCoverageRecord>();
        foreach (var (chromosome, positions) in blocks)
        {
            var segment = new ReportSegment(chromosome, true);
            segments?.Add(segment);
            if (!chromosomes.TryGetValue(chromosome, out var sequence))
                continue;
            int before = rows.Count;

            for (int at = 0; (at = sequence.IndexOf("AC", at, StringComparison.Ordinal)) >= 0; at += 2)
            {
                int pos = at + 2;
                string tri = PerlSubstr(sequence, pos - 1, 3);
                string motif = PerlSubstr(sequence, pos - 4, 5);
                if (!IsDrachMotif(motif) || tri.Length < 3)
                    continue;
                positions.TryGetValue(pos, out var counts);
                AddDrachRow(chromosome, pos, '+', counts, motif, tri, threshold, rows, coverageRows);
            }

            for (int at = 0; (at = sequence.IndexOf("GT", at, StringComparison.Ordinal)) >= 0; at += 2)
            {
                int pos = at + 2;
                string tri = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 4, 3));
                string motif = SequenceExtensions.ReverseComplementAcgt(PerlSubstr(sequence, pos - 3, 5));
                if (!IsDrachMotif(motif) || tri.Length < 3)
                    continue;
                positions.TryGetValue(pos - 1, out var counts);
                AddDrachRow(chromosome, pos - 1, '-', counts, motif, tri, threshold, rows, coverageRows);
            }

            segment.Rows = rows.Count - before;
        }

        return new DrachReport(rows, coverageRows);
    }

    // substr(motif,0,1) ne 'C' and substr(motif,1,1) in A/G and substr(motif,4,1) ne 'G'
    private static bool IsDrachMotif(string motif)
    {
        string first = PerlSubstr(motif, 0, 1);
        string second = PerlSubstr(motif, 1, 1);
        string last = PerlSubstr(motif, 4, 1);
        return first != "C" && (second == "A" || second == "G") && last != "G";
    }

    private static void AddDrachRow(
        string chromosome, int position, char strand, (int Methylated, int Unmethylated) counts, string motif, string trinucleotide, int threshold,
        List<CytosineReportRow> rows, List<BismarkCoverageRecord> coverageRows)
    {
        if (counts.Methylated + counts.Unmethylated < threshold)
            return;
        double percent = (double)counts.Methylated / (counts.Methylated + counts.Unmethylated) * 100;
        coverageRows.Add(new BismarkCoverageRecord(chromosome, position, position, double.Parse(PerlNumberFormat.Fixed(percent, 6), CultureInfo.InvariantCulture), counts.Methylated, counts.Unmethylated));
        rows.Add(new CytosineReportRow(chromosome, position, strand, counts.Methylated, counts.Unmethylated, motif, trinucleotide));
    }

    #endregion
}
