using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// The pre-processing commands of ChromHMM v1.28 (Ernst &amp; Kellis 2012; 2017 Nat Protoc 12:2478) — <c>BinarizeBed</c>,
/// <c>BinarizeBam</c> (SAM text), <c>MergeBinary</c> and <c>ConvertGeneTable</c> (EPIGEN-CHROM-001, audit R2-A4). Counting,
/// threshold and file-layout rules follow <c>Preprocessing.java</c> / <c>ConvertGeneTable.java</c> and are checked
/// byte-for-byte against <c>ChromHMM.jar</c> v1.28.
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region ChromHMM read binarization (BinarizeBed / BinarizeBam)

    /// <summary>One row of the ChromHMM chromosome-length table.</summary>
    public readonly record struct ChromHmmChromosomeLength(string Chromosome, int Length);

    /// <summary>A named text file (the in-memory counterpart of a ChromHMM output file).</summary>
    public readonly record struct ChromHmmTextFile(string Name, string Text)
    {
        /// <summary>The name of the file written with the jar's <c>-gzip</c>: <c>.gz</c> appended.</summary>
        public string GzipName => Name + ".gz";

        /// <summary>The bytes of the file: UTF-8 text, or (<paramref name="gzip"/>) its gzip stream as <c>-gzip</c> writes it (named <see cref="GzipName"/>).</summary>
        public byte[] ToBytes(bool gzip = false) => ChromHmmGzip.Encode(Text, gzip);
    }

    /// <summary>Input read format of <see cref="BinarizeReads"/>.</summary>
    public enum ChromHmmReadFormat
    {
        /// <summary>BED-like text (<c>BinarizeBed</c>).</summary>
        Bed,

        /// <summary>SAM text with an optional header (<c>BinarizeBam</c>; the BAM binary container is read by the BAM reader).</summary>
        Sam
    }

    /// <summary>Options of ChromHMM <c>BinarizeBed</c> / <c>BinarizeBam</c> (the flag in brackets).</summary>
    public sealed record ChromHmmBinarizeReadsOptions
    {
        /// <summary>Bin size in bp (<c>-b</c>).</summary>
        public int BinSize { get; init; } = 200;

        /// <summary>Shift of a read towards its 3' end in bp (<c>-n</c>); <c>null</c> = 100. Not valid with <see cref="Paired"/>.</summary>
        public int? Shift { get; init; }

        /// <summary>Use the centre of the interval instead of the shifted 5' end (<c>-center</c>).</summary>
        public bool Center { get; init; }

        /// <summary>Subtracted from the start coordinate (<c>-s</c>; 0 = BED 0-based start).</summary>
        public int OffsetStart { get; init; }

        /// <summary>Subtracted from the end coordinate (<c>-e</c>; 1 = BED exclusive end).</summary>
        public int OffsetEnd { get; init; } = 1;

        /// <summary>Tail probability of the Poisson threshold (<c>-p</c>).</summary>
        public double PoissonThreshold { get; init; } = 0.0001;

        /// <summary>Additionally require count ≥ fold · λ (<c>-f</c>; 0 = off).</summary>
        public double FoldThreshold { get; init; }

        /// <summary>Additionally require count ≥ this value (<c>-g</c>; 0 = off).</summary>
        public double SignalThreshold { get; init; }

        /// <summary>Require P(X ≥ count) &lt; <see cref="PoissonThreshold"/> strictly (<c>-strictthresh</c>).</summary>
        public bool StrictThreshold { get; init; }

        /// <summary>Pseudocount added to every control bin (<c>-u</c>).</summary>
        public int ControlPseudocount { get; init; } = 1;

        /// <summary>Half-width in bins of the control smoothing window (<c>-w</c>).</summary>
        public int ControlFlankWidth { get; init; } = 5;

        /// <summary>Mark = every interval as a peak: every bin overlapped by a read/interval is present (<c>-peaks</c>).</summary>
        public bool Peaks { get; init; }

        /// <summary>Prefix every chromosome name of the read files with "chr" (<c>-addchr</c>).</summary>
        public bool AddChr { get; init; }

        /// <summary>Merge all cell types into one cell "genome" with marks named cell_mark (<c>-stacked</c>).</summary>
        public bool Stacked { get; init; }

        /// <summary>BED only: 0-based columns "chrom,start,end[,strand]" (<c>-colfields</c>); default 0,1,2 with the strand in column 6 or the last.</summary>
        public string? ColumnFields { get; init; }

        /// <summary>SAM only: paired-end reads, the first mate of a proper pair is placed at its fragment centre (<c>-paired</c>).</summary>
        public bool Paired { get; init; }

        /// <summary>SAM only: single-end and paired-end reads mixed (<c>-mixed</c>).</summary>
        public bool Mixed { get; init; }

        /// <summary>With <see cref="SplitColumnsIndex"/>: marks (table rows) per column split (<c>-m</c>).</summary>
        public int SplitColumnsSize { get; init; } = 10;

        /// <summary>Process only the table rows [k·size, (k+1)·size) (<c>-splitcols -k</c>); <c>null</c> = all rows.</summary>
        public int? SplitColumnsIndex { get; init; }

        /// <summary>Peaks only (<c>-peaks -i</c>): produce only the row split with this index of <see cref="SplitRowsBins"/> bins per chromosome (<c>makeBinaryDataFromPeaksSplit</c>).</summary>
        public int? PeaksRowSplitIndex { get; init; }

        /// <summary>Bins per row split (<c>-j</c>; ChromHMM default 1000000).</summary>
        public int SplitRowsBins { get; init; } = 1_000_000;
    }

    /// <summary>
    /// The result of <see cref="BinarizeReads"/> for one cell type and chromosome.
    /// </summary>
    /// <param name="Cell">Cell-type name (or "genome" with <c>-stacked</c>).</param>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Marks">Mark names (ordinal order).</param>
    /// <param name="Binary">0/1/2 per bin and mark (2 = no data file for the mark); <c>null</c> when the chromosome has reads but no control reads (ChromHMM writes no binary file then).</param>
    /// <param name="Signal">Read count per bin and mark (-1 for a mark without data), <c>-t</c> output; <c>null</c> for a peak row split.</param>
    /// <param name="ControlSignal">Control count per bin (without the pseudocount) and control column (one column for a single control, else one per mark); <c>null</c> without control, <c>-o</c> output.</param>
    public sealed record ChromHmmBinarizedChromosome(
        string Cell, string Chromosome, IReadOnlyList<string> Marks,
        int[][]? Binary, int[][]? Signal, int[][]? ControlSignal)
    {
        /// <summary>The <c>*_binary.txt</c> file(s); <paramref name="rowsPerFile"/> &gt; 0 = <c>-splitrows -j</c>.</summary>
        public IReadOnlyList<ChromHmmTextFile> ToBinaryFiles(int rowsPerFile = 0) =>
            Binary == null ? [] : RowFiles("binary", Marks, Binary, rowsPerFile);

        /// <summary>The <c>*_signal.txt</c> file(s) (<c>-t</c>).</summary>
        public IReadOnlyList<ChromHmmTextFile> ToSignalFiles(int rowsPerFile = 0) =>
            Signal == null ? [] : RowFiles("signal", Marks, Signal, rowsPerFile);

        /// <summary>The <c>*_controlsignal.txt</c> file(s) (<c>-o</c>); empty without control.</summary>
        public IReadOnlyList<ChromHmmTextFile> ToControlFiles(int rowsPerFile = 0) =>
            ControlSignal == null ? [] : RowFiles("controlsignal", ControlHeader(), ControlSignal, rowsPerFile);

        private IReadOnlyList<string> ControlHeader()
        {
            bool single = ControlSignal != null && ControlSignal.Length > 0 && ControlSignal[0].Length == 1;
            return single ? ["Control"] : Marks;
        }

        private IReadOnlyList<ChromHmmTextFile> RowFiles(string kind, IReadOnlyList<string> header, int[][] rows, int perFile)
        {
            if (perFile <= 0)
                return [new ChromHmmTextFile($"{Cell}_{Chromosome}_{kind}.txt", Layout($"{Cell}\t{Chromosome}", header, rows, 0, rows.Length))];
            var files = new List<ChromHmmTextFile>();
            for (int part = 0, start = 0; start < rows.Length; part++, start += perFile)
                files.Add(new ChromHmmTextFile($"{Cell}_{Chromosome}.{part}_{kind}.txt",
                    Layout($"{Cell}\t{Chromosome}.{part}", header, rows, start, Math.Min(rows.Length, start + perFile))));
            return files;
        }

        private static string Layout(string first, IReadOnlyList<string> header, int[][] rows, int from, int to)
        {
            var sb = new StringBuilder();
            sb.Append(first).Append('\n').Append(string.Join('\t', header)).Append('\n');
            for (int i = from; i < to; i++)
                sb.Append(string.Join('\t', rows[i].Select(v => v.ToString(CultureInfo.InvariantCulture)))).Append('\n');
            return sb.ToString();
        }
    }

    /// <summary>ChromHMM <c>BinarizeBed</c> (reads in BED-like text). See <see cref="BinarizeReads"/>.</summary>
    public static IReadOnlyList<ChromHmmBinarizedChromosome> BinarizeBed(
        IReadOnlyList<ChromHmmChromosomeLength> chromosomeLengths, string cellMarkTable,
        IReadOnlyDictionary<string, string> files, ChromHmmBinarizeReadsOptions? options = null)
        => BinarizeReads(ChromHmmReadFormat.Bed, chromosomeLengths, cellMarkTable, files, options);

    /// <summary>ChromHMM <c>BinarizeBam</c> over SAM text (<c>-paired</c>, <c>-mixed</c> supported). See <see cref="BinarizeReads"/>.</summary>
    public static IReadOnlyList<ChromHmmBinarizedChromosome> BinarizeBam(
        IReadOnlyList<ChromHmmChromosomeLength> chromosomeLengths, string cellMarkTable,
        IReadOnlyDictionary<string, string> files, ChromHmmBinarizeReadsOptions? options = null)
        => BinarizeReads(ChromHmmReadFormat.Sam, chromosomeLengths, cellMarkTable, files, options);

    /// <summary>
    /// ChromHMM <c>BinarizeBam</c> over binary BAM files: each file is decoded by <see cref="BamReader"/> and processed as the SAM text <c>samtools view -h</c> prints
    /// for it (<see cref="BamFile.ToSamText"/>), so the result equals <see cref="BinarizeBam(IReadOnlyList{ChromHmmChromosomeLength}, string, IReadOnlyDictionary{string, string}, ChromHmmBinarizeReadsOptions?)"/>
    /// on the SAM text of the same files. See <see cref="BinarizeReads"/>.
    /// </summary>
    /// <param name="chromosomeLengths">The chromosome-length table.</param>
    /// <param name="cellMarkTable">The cell-mark-file table.</param>
    /// <param name="bamFiles">The read and control files: file name → BAM bytes.</param>
    /// <param name="options">Options (defaults = ChromHMM's).</param>
    /// <exception cref="InvalidDataException">A file is not a BAM file.</exception>
    public static IReadOnlyList<ChromHmmBinarizedChromosome> BinarizeBam(
        IReadOnlyList<ChromHmmChromosomeLength> chromosomeLengths, string cellMarkTable,
        IReadOnlyDictionary<string, byte[]> bamFiles, ChromHmmBinarizeReadsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(bamFiles);
        return BinarizeBam(chromosomeLengths, cellMarkTable,
            bamFiles.ToDictionary(f => f.Key, f => BamReader.Read(f.Value).ToSamText(), StringComparer.Ordinal), options);
    }

    /// <summary>
    /// Converts read-level data into ChromHMM's binarized data (<c>BinarizeBed</c> / <c>BinarizeBam</c>, ChromHMM v1.28
    /// <c>Preprocessing.makeBinaryDataFromBed</c>): every read is assigned to one bin (its 5' end shifted by
    /// <c>-n</c>, its centre, its fragment centre for paired reads, or every overlapped bin with <c>-peaks</c>), a mark is
    /// present in a bin when the read count reaches the Poisson threshold of the mark (the largest t with P(X ≥ t) ≥ p,
    /// X ~ Poisson(λ), λ the mean count per bin of the cell's chromosomes with reads, or — with a control — the control
    /// window sum of the bin times the global read/control ratio), also subject to <c>-f</c> and <c>-g</c>. The bin count of
    /// a chromosome is ⌊length / binSize⌋ (the last partial bin is dropped). Where ChromHMM's Java <c>int</c> division of a
    /// negative coordinate truncates towards zero, so does this method.
    /// </summary>
    /// <param name="format">BED or SAM text.</param>
    /// <param name="chromosomeLengths">The chromosome-length table (<c>chromosomelengthfile</c>).</param>
    /// <param name="cellMarkTable">The cell-mark-file table: rows <c>cell TAB mark TAB file [TAB controlfile]</c>.</param>
    /// <param name="files">The read and control files: file name → text.</param>
    /// <param name="options">Options (defaults = ChromHMM's).</param>
    /// <returns>One entry per cell type (ordinal order) and chromosome (table order) with reads.</returns>
    /// <remarks>
    /// <c>-gzip</c> (compression of the output files) is <c>ChromHmmTextFile.ToBytes(gzip: true)</c> /
    /// <see cref="WriteChromHmmFiles"/> (<c>gzip: true</c>); row splitting (<c>-splitrows -j</c>) is
    /// <see cref="ChromHmmBinarizedChromosome.ToBinaryFiles"/>. ChromHMM keeps the "control present" flag of a chromosome
    /// across cell types; here it is per cell type (identical unless a later cell has reads but no control reads on a
    /// chromosome an earlier cell had control reads on).
    /// </remarks>
    public static IReadOnlyList<ChromHmmBinarizedChromosome> BinarizeReads(
        ChromHmmReadFormat format, IReadOnlyList<ChromHmmChromosomeLength> chromosomeLengths, string cellMarkTable,
        IReadOnlyDictionary<string, string> files, ChromHmmBinarizeReadsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(chromosomeLengths);
        ArgumentNullException.ThrowIfNull(cellMarkTable);
        ArgumentNullException.ThrowIfNull(files);
        options ??= new ChromHmmBinarizeReadsOptions();
        ValidateBinarizeReadsOptions(format, options);

        int binSize = options.BinSize;
        var chromIndex = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < chromosomeLengths.Count; i++)
        {
            if (chromosomeLengths[i].Length < 0)
                throw new ArgumentOutOfRangeException(nameof(chromosomeLengths), "A chromosome length must be >= 0.");
            chromIndex[chromosomeLengths[i].Chromosome] = i;   // a repeated name keeps the last, as ChromHMM's hash map
        }

        var table = ParseCellMarkTable(cellMarkTable, options);
        if (options.Peaks && options.PeaksRowSplitIndex.HasValue)
            return BinarizePeaksSplit(chromosomeLengths, table, files, options);

        var result = new List<ChromHmmBinarizedChromosome>();
        string[] marks = table.Marks;
        int nm = marks.Length;
        var reader = new ReadCounter(format, options, chromIndex, files, chromosomeLengths.Select(c => c.Length / binSize).ToArray());

        foreach (string cell in table.Cells)
        {
            int chromCount = chromosomeLengths.Count;
            var grid = NewGrid(reader.Bins, nm, 0);
            var present = new bool[chromCount];
            var markPresent = new bool[nm];
            reader.Load(grid, nm, present, markPresent, marks, table.DataFiles, cell, isControl: false);

            bool hasControl = table.ControlsByCell.TryGetValue(cell, out HashSet<string>? cellControls);
            int controlMarks = 0;
            int[][][]? gridControl = null, sumControl = null;
            bool[]? controlPresent = null;
            if (hasControl)
            {
                controlMarks = cellControls!.Count == 1 && !table.CellsWithoutControl.Contains(cell) ? 1 : nm;
                gridControl = NewGrid(reader.Bins, controlMarks, options.ControlPseudocount);
                controlPresent = new bool[chromCount];
                reader.Load(gridControl, controlMarks, controlPresent, new bool[nm], marks, table.ControlFiles, cell, isControl: true);
                sumControl = WindowSum(gridControl, options.ControlFlankWidth);
            }

            int[][][] binary = hasControl
                ? BinarizeAgainstControl(grid, sumControl!, present, controlPresent!, markPresent, options)
                : BinarizeUniform(grid, present, markPresent, options);

            for (int c = 0; c < chromCount; c++)
            {
                if (!present[c]) continue;
                bool binarized = !hasControl || controlPresent![c];
                int[][]? control = null;
                if (hasControl)
                    control = gridControl![c].Select(r => r.Select(v => v - options.ControlPseudocount).ToArray()).ToArray();
                result.Add(new ChromHmmBinarizedChromosome(cell, chromosomeLengths[c].Chromosome, marks,
                    binarized ? binary[c] : null, grid[c], control));
            }
        }

        return result;
    }

    private static void ValidateBinarizeReadsOptions(ChromHmmReadFormat format, ChromHmmBinarizeReadsOptions o)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(o.BinSize, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.ControlPseudocount, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.ControlFlankWidth, 0);
        if (!(o.PoissonThreshold > 0 && o.PoissonThreshold < 1))
            throw new ArgumentOutOfRangeException(nameof(o), o.PoissonThreshold, "The Poisson tail probability must lie in (0, 1).");
        if (!(o.FoldThreshold >= 0 && double.IsFinite(o.FoldThreshold)) || !(o.SignalThreshold >= 0 && double.IsFinite(o.SignalThreshold)))
            throw new ArgumentOutOfRangeException(nameof(o), "Fold and signal thresholds must be non-negative.");
        if (format == ChromHmmReadFormat.Sam && o.ColumnFields != null)
            throw new ArgumentException("ColumnFields (-colfields) applies to BED input only.", nameof(o));
        if (format == ChromHmmReadFormat.Bed && (o.Paired || o.Mixed))
            throw new ArgumentException("Paired (-paired) and Mixed (-mixed) apply to SAM input only.", nameof(o));
        if (o.Paired && (o.Mixed || o.Center || o.Shift.HasValue || o.Peaks))
            throw new ArgumentException("-paired cannot be combined with -mixed, -center, -n or -peaks.", nameof(o));
        if (o.SplitColumnsIndex.HasValue)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(o.SplitColumnsSize, 1);
            ArgumentOutOfRangeException.ThrowIfLessThan(o.SplitColumnsIndex.Value, 0);
        }

        if (o.PeaksRowSplitIndex.HasValue)
        {
            if (!o.Peaks)
                throw new ArgumentException("PeaksRowSplitIndex (-peaks -i) requires Peaks.", nameof(o));
            ArgumentOutOfRangeException.ThrowIfLessThan(o.PeaksRowSplitIndex.Value, 0);
            ArgumentOutOfRangeException.ThrowIfLessThan(o.SplitRowsBins, 1);
        }
    }

    private sealed record CellMarkTable(
        string[] Cells, string[] Marks,
        Dictionary<string, List<string>> DataFiles, Dictionary<string, List<string>> ControlFiles,
        Dictionary<string, HashSet<string>> ControlsByCell, HashSet<string> CellsWithoutControl);

    private static CellMarkTable ParseCellMarkTable(string text, ChromHmmBinarizeReadsOptions o)
    {
        var cells = new HashSet<string>(StringComparer.Ordinal);
        var marks = new HashSet<string>(StringComparer.Ordinal);
        var data = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        var control = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        var controlsByCell = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        var withoutControl = new HashSet<string>(StringComparer.Ordinal);
        int first = o.SplitColumnsIndex.HasValue ? o.SplitColumnsSize * o.SplitColumnsIndex.Value : 0;
        int end = o.SplitColumnsIndex.HasValue ? o.SplitColumnsSize * (o.SplitColumnsIndex.Value + 1) : int.MaxValue;
        var combos = new HashSet<string>(StringComparer.Ordinal);
        int entry = 0;
        using var reader = new StringReader(text);
        while (reader.ReadLine() is { } line)
        {
            if (line.Trim().Length == 0) continue;
            if (o.SplitColumnsIndex.HasValue)
            {
                string[] head = line.Split('\t', StringSplitOptions.RemoveEmptyEntries);
                if (head.Length < 3)
                    throw new FormatException($"The cell-mark table row '{line}' has fewer than 3 columns.");
                if (!combos.Add(head[0].Trim() + "\t" + head[1].Trim()))
                    throw new FormatException($"The cell-mark pair '{head[0].Trim()}\t{head[1].Trim()}' occurs twice, but a column split was requested.");
            }

            if (entry >= first && entry < end)
            {
                string[] t = line.Split('\t', StringSplitOptions.RemoveEmptyEntries);
                if (t.Length < 3)
                    throw new FormatException($"The cell-mark table row '{line}' has fewer than 3 columns.");
                string cell = t[0].Trim(), mark = t[1].Trim();
                if (o.Stacked) { mark = cell + "_" + mark; cell = "genome"; }
                string key = cell + "\t" + mark;
                if (t.Length >= 4)
                {
                    string ctl = t[3].Trim();
                    if (!control.TryGetValue(key, out var cl)) control[key] = cl = [];
                    if (!cl.Contains(ctl)) cl.Add(ctl);
                    if (!controlsByCell.TryGetValue(cell, out var set)) controlsByCell[cell] = set = new HashSet<string>(StringComparer.Ordinal);
                    set.Add(ctl);
                }
                else
                {
                    withoutControl.Add(cell);
                }

                cells.Add(cell);
                marks.Add(mark);
                if (!data.TryGetValue(key, out var dl)) data[key] = dl = [];
                string file = t[2].Trim();
                if (!dl.Contains(file)) dl.Add(file);
            }

            entry++;
        }

        string[] markArray = marks.ToArray();
        Array.Sort(markArray, StringComparer.Ordinal);
        string[] cellArray = cells.ToArray();
        Array.Sort(cellArray, StringComparer.Ordinal);
        if (markArray.Length == 0)
            throw new FormatException("The cell-mark table has no rows.");
        return new CellMarkTable(cellArray, markArray, data, control, controlsByCell, withoutControl);
    }

    private static int[][][] NewGrid(int[] bins, int marks, int init)
    {
        var grid = new int[bins.Length][][];
        for (int c = 0; c < grid.Length; c++)
        {
            grid[c] = new int[bins[c]][];
            for (int b = 0; b < bins[c]; b++)
            {
                grid[c][b] = new int[marks];
                if (init != 0) Array.Fill(grid[c][b], init);
            }
        }

        return grid;
    }

    /// <summary>Σ of the control over the bins within the flank width (ChromHMM <c>windowSumGrid</c>).</summary>
    private static int[][][] WindowSum(int[][][] control, int flank)
    {
        var sum = new int[control.Length][][];
        for (int c = 0; c < control.Length; c++)
        {
            int n = control[c].Length;
            sum[c] = new int[n][];
            for (int b = 0; b < n; b++)
            {
                int lo = Math.Max(0, b - flank), hi = Math.Min(b + flank, n - 1);
                int cols = n == 0 ? 0 : control[c][b].Length;
                sum[c][b] = new int[cols];
                for (int m = 0; m < cols; m++)
                {
                    int s = 0;
                    for (int r = lo; r <= hi; r++)
                        if (control[c][r][m] > 0) s += control[c][r][m];
                    sum[c][b][m] = s;
                }
            }
        }

        return sum;
    }

    /// <summary>
    /// The count a bin must reach: max(⌈fold·λ⌉, Poisson threshold, 1, ⌈signal⌉)
    /// (ChromHMM <c>determineMarkThresholdsFromBinnedDataArray</c>).
    /// </summary>
    private static int ReadCountThreshold(double lambda, ChromHmmBinarizeReadsOptions o)
    {
        int poisson = PoissonPresenceCount(lambda, o.PoissonThreshold, o.StrictThreshold);
        return Math.Max(Math.Max(Math.Max((int)Math.Ceiling(o.FoldThreshold * lambda), poisson), 1), (int)Math.Ceiling(o.SignalThreshold));
    }

    /// <summary>1 when the count reaches the threshold (any read at all for a peak call), else 0.</summary>
    private static int CallPresent(int count, int threshold, bool peaks)
    {
        int needed = peaks ? 1 : threshold;
        return count >= needed ? 1 : 0;
    }

    private static int MarkCall(bool markPresent, int count, Func<int> threshold, bool peaks)
    {
        if (!markPresent) return ChromHmmModel.MissingObservation;
        int needed = peaks ? 1 : threshold();
        return CallPresent(count, needed, peaks);
    }

    private static int[][][] BinarizeUniform(int[][][] grid, bool[] present, bool[] markPresent, ChromHmmBinarizeReadsOptions o)
    {
        int nm = markPresent.Length;
        var sum = new double[nm];
        long total = 0;
        for (int c = 0; c < grid.Length; c++)
        {
            if (!present[c]) continue;
            foreach (int[] row in grid[c])
                for (int m = 0; m < nm; m++) sum[m] += row[m];
            total += grid[c].Length;
        }

        var result = new int[grid.Length][][];
        if (total == 0)
            return result;
        var threshold = new int[nm];
        for (int m = 0; m < nm; m++)
            threshold[m] = ReadCountThreshold(sum[m] / total, o);

        for (int c = 0; c < grid.Length; c++)
        {
            if (!present[c]) continue;
            result[c] = grid[c].Select(row => Enumerable.Range(0, nm)
                .Select(m => MarkCall(markPresent[m], row[m], () => threshold[m], o.Peaks)).ToArray()).ToArray();
        }

        return result;
    }

    private static int[][][] BinarizeAgainstControl(
        int[][][] grid, int[][][] controlSum, bool[] present, bool[] controlPresent, bool[] markPresent, ChromHmmBinarizeReadsOptions o)
    {
        int nm = markPresent.Length;
        var tags = new long[nm];
        var controlTags = new long[nm];
        for (int c = 0; c < grid.Length; c++)
        {
            if (!present[c] || !controlPresent[c]) continue;
            for (int b = 0; b < grid[c].Length; b++)
                for (int m = 0; m < nm; m++)
                {
                    tags[m] += grid[c][b][m];
                    controlTags[m] += controlSum[c][b][controlSum[c][b].Length == 1 ? 0 : m];
                }
        }

        var thresholds = new Dictionary<int, int>[nm];
        for (int m = 0; m < nm; m++) thresholds[m] = [];
        int Threshold(int m, int background)
        {
            if (thresholds[m].TryGetValue(background, out int cached)) return cached;
            int t = background == 0
                ? Math.Max((int)Math.Ceiling(o.SignalThreshold), 1)
                : ReadCountThreshold(tags[m] / (double)controlTags[m] * background, o);
            thresholds[m][background] = t;
            return t;
        }

        var result = new int[grid.Length][][];
        for (int c = 0; c < grid.Length; c++)
        {
            if (!present[c] || !controlPresent[c]) continue;
            result[c] = new int[grid[c].Length][];
            for (int b = 0; b < grid[c].Length; b++)
            {
                result[c][b] = new int[nm];
                for (int m = 0; m < nm; m++)
                {
                    int background = controlSum[c][b][controlSum[c][b].Length == 1 ? 0 : m];
                    int mark = m;
                    result[c][b][m] = MarkCall(markPresent[m], grid[c][b][m], () => Threshold(mark, background), o.Peaks);
                }
            }
        }

        return result;
    }

    /// <summary><c>makeBinaryDataFromPeaksSplit</c>: one row split of a peak binarization, every chromosome of the table.</summary>
    private static IReadOnlyList<ChromHmmBinarizedChromosome> BinarizePeaksSplit(
        IReadOnlyList<ChromHmmChromosomeLength> lengths, CellMarkTable table,
        IReadOnlyDictionary<string, string> files, ChromHmmBinarizeReadsOptions o)
    {
        int split = o.PeaksRowSplitIndex!.Value, perSplit = o.SplitRowsBins;
        var result = new List<ChromHmmBinarizedChromosome>();
        foreach (string cell in table.Cells)
            for (int c = 0; c < lengths.Count; c++)
            {
                int bins = lengths[c].Length / o.BinSize;
                int segments = bins / perSplit + (bins % perSplit != 0 ? 1 : 0);
                if (split >= segments) continue;
                int start = perSplit * split, end = start + perSplit;
                int rows = split == segments - 1 && bins % perSplit > 0 ? bins % perSplit : perSplit;
                var grid = new bool[table.Marks.Length][];
                for (int m = 0; m < grid.Length; m++)
                {
                    grid[m] = new bool[perSplit];
                    if (!table.DataFiles.TryGetValue(cell + "\t" + table.Marks[m], out var list))
                        throw new ArgumentException($"The peak split needs a file for every (cell, mark) pair; missing: {cell} {table.Marks[m]}.");
                    foreach (string name in list)
                        foreach (string line in Lines(files, name))
                        {
                            string[] t = line.Split('\t', StringSplitOptions.RemoveEmptyEntries);
                            if (t.Length == 0) continue;
                            string chrom = (o.AddChr ? "chr" : "") + t[0].Trim();
                            if (chrom != lengths[c].Chromosome) continue;
                            int from = (ParseJavaInt(t[1].Trim()) - o.OffsetStart) / o.BinSize;
                            int to = (ParseJavaInt(t[2].Trim()) - o.OffsetEnd) / o.BinSize;
                            from = Math.Max(from, start);
                            to = Math.Min(to, end - 1);
                            for (int k = from - start; k <= to - start; k++) grid[m][k] = true;
                        }
                }

                var binary = new int[rows][];
                for (int r = 0; r < rows; r++)
                    binary[r] = Enumerable.Range(0, grid.Length).Select(m => grid[m][r] ? 1 : 0).ToArray();
                result.Add(new ChromHmmBinarizedChromosome(cell, $"{lengths[c].Chromosome}.{split}", table.Marks, binary, null, null));
            }

        return result;
    }

    private static IEnumerable<string> Lines(IReadOnlyDictionary<string, string> files, string name)
    {
        if (!files.TryGetValue(name, out string? text))
            throw new ArgumentException($"The file '{name}' named in the cell-mark table was not supplied.", nameof(files));
        return ReadLines(text);
    }

    private static IEnumerable<string> ReadLines(string text)
    {
        using var reader = new StringReader(text);
        while (reader.ReadLine() is { } line)
            yield return line;
    }

    /// <summary><c>Integer.parseInt</c>: optional sign and digits only.</summary>
    private static int ParseJavaInt(string s)
    {
        if (!int.TryParse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v))
            throw new FormatException($"'{s}' is not an integer.");
        return v;
    }

    private static readonly Regex JavaWhitespace = new(@"\s+", RegexOptions.Compiled);

    /// <summary>Assigns the reads of a BED/SAM file to the bins of a grid (ChromHMM <c>loadGrid</c>).</summary>
    private sealed class ReadCounter(
        ChromHmmReadFormat format, ChromHmmBinarizeReadsOptions o, Dictionary<string, int> chromIndex,
        IReadOnlyDictionary<string, string> files, int[] bins)
    {
        private readonly bool _hasColumns = o.ColumnFields != null;

        public int[] Bins { get; } = bins;

        private (int Chrom, int Begin, int End, int Strand, int Max) Columns()
        {
            string[] t = o.ColumnFields!.Split(',', StringSplitOptions.RemoveEmptyEntries);
            if (t.Length < 3 || (t.Length < 4 && !o.Center))
                throw new FormatException($"Invalid number of column fields in '{o.ColumnFields}': expecting 3 or 4 integers.");
            int chrom = ParseJavaInt(t[0].Trim()), begin = ParseJavaInt(t[1].Trim()), end = ParseJavaInt(t[2].Trim());
            int strand = o.Center ? -1 : ParseJavaInt(t[3].Trim());
            return (chrom, begin, end, strand, Math.Max(chrom, Math.Max(begin, Math.Max(end, strand))));
        }

        public void Load(
            int[][][] grid, int columns, bool[] present, bool[] markPresent, string[] marks,
            Dictionary<string, List<string>> fileTable, string cell, bool isControl)
        {
            var cols = _hasColumns ? Columns() : default;
            for (int m = 0; m < columns; m++)
            {
                fileTable.TryGetValue(cell + "\t" + marks[m], out List<string>? list);
                if (columns == 1 && isControl)
                {
                    // a single control for all marks may be listed under any mark of the cell
                    for (int k = 1; list == null && k < marks.Length; k++)
                        fileTable.TryGetValue(cell + "\t" + marks[k], out list);
                }

                if (list == null)
                {
                    markPresent[m] = false;
                    if (!isControl)
                        foreach (int[][] chrom in grid)
                            foreach (int[] row in chrom) row[m] = -1;
                    continue;
                }

                markPresent[m] = true;
                foreach (string name in list)
                {
                    if (format == ChromHmmReadFormat.Sam)
                        LoadSam(grid, present, m, name);
                    else if (_hasColumns)
                        LoadBedColumns(grid, present, m, name, cols);
                    else
                        LoadBed(grid, present, m, name);
                }
            }
        }

        private static void Count(int[][][] grid, bool[] present, int chrom, int mark, int bin)
        {
            if (bin >= 0 && bin < grid[chrom].Length)
            {
                grid[chrom][bin][mark]++;
                present[chrom] = true;
            }
        }

        private void CountPeak(int[][][] grid, bool[] present, int chrom, int mark, int begin, int end)
        {
            int from = Math.Max(0, (begin - o.OffsetStart) / o.BinSize);
            int to = Math.Min(grid[chrom].Length - 1, (end - o.OffsetEnd) / o.BinSize);
            for (int b = from; b <= to; b++)
            {
                grid[chrom][b][mark]++;
                present[chrom] = true;
            }
        }

        private int ShiftValue => o.Shift ?? 100;

        private bool TryChrom(string name, out int chrom) => chromIndex.TryGetValue(o.AddChr ? "chr" + name : name, out chrom);

        private void LoadBed(int[][][] grid, bool[] present, int mark, string file)
        {
            foreach (string line in Lines(files, file))
            {
                string[] t = line.Split(['\t', ' '], StringSplitOptions.RemoveEmptyEntries);
                if (t.Length == 0)
                    throw new FormatException($"Empty line found in {file}.");
                if (!TryChrom(t[0], out int chrom)) continue;
                if (t.Length < 2) throw new FormatException($"Missing begin coordinate in {file}.");
                if (t.Length < 3) throw new FormatException($"Missing end coordinate in {file}.");
                int begin = ParseJavaInt(t[1]), end = ParseJavaInt(t[2]);
                if (o.Peaks) { CountPeak(grid, present, chrom, mark, begin, end); continue; }
                int bin;
                if (o.Center)
                {
                    bin = (begin - o.OffsetStart + end - o.OffsetEnd) / (2 * o.BinSize);
                }
                else
                {
                    if (t.Length < 4) throw new FormatException($"A strand column was expected but not found in {file}.");
                    string strand = t[Math.Min(5, t.Length - 1)];   // the sixth column, or the last if fewer
                    bin = StrandBin(strand, begin, end);
                }

                Count(grid, present, chrom, mark, bin);
            }
        }

        private int ShiftedBin(bool reverse, int start, int end) => reverse
            ? (end - o.OffsetEnd - ShiftValue) / o.BinSize
            : (start - o.OffsetStart + ShiftValue) / o.BinSize;

        private int StrandBin(string strand, int begin, int end) => strand switch
        {
            "+" => (begin - o.OffsetStart + ShiftValue) / o.BinSize,
            "-" => (end - o.OffsetEnd - ShiftValue) / o.BinSize,
            _ => throw new FormatException($"{strand} is an invalid strand!")
        };

        private void LoadBedColumns(
            int[][][] grid, bool[] present, int mark, string file, (int Chrom, int Begin, int End, int Strand, int Max) c)
        {
            foreach (string line in Lines(files, file))
            {
                string[] t = JavaSplit(line);
                if (c.Chrom >= t.Length) throw new FormatException($"Column index {c.Chrom} exceeds maximum index {t.Length - 1} (indices are 0 based).");
                bool known = TryChrom(t[c.Chrom], out int chrom);
                if (c.Max >= t.Length) throw new FormatException($"Column index {c.Max} exceeds maximum index {t.Length - 1} (indices are 0 based).");
                if (!known) continue;
                if (o.Peaks) { CountPeak(grid, present, chrom, mark, ParseJavaInt(t[c.Begin]), ParseJavaInt(t[c.End])); continue; }
                int bin = o.Center
                    ? (ParseJavaInt(t[c.Begin]) - o.OffsetStart + ParseJavaInt(t[c.End]) - o.OffsetEnd) / (2 * o.BinSize)
                    : StrandBin(t[c.Strand], ParseJavaInt(t[c.Begin]), ParseJavaInt(t[c.End]));
                Count(grid, present, chrom, mark, bin);
            }
        }

        /// <summary>Java <c>String.split("\\s+")</c>: a leading empty field is kept, trailing empty fields are dropped.</summary>
        private static string[] JavaSplit(string line)
        {
            var parts = JavaWhitespace.Split(line).ToList();
            while (parts.Count > 0 && parts[^1].Length == 0) parts.RemoveAt(parts.Count - 1);
            return parts.ToArray();
        }

        /// <summary>Reference length of a CIGAR (<see cref="Cigar.ReferenceLength"/>); "*" is 0.</summary>
        private static int CigarReferenceLength(string cigar) =>
            Cigar.TryParse(cigar, out var operations, out _)
                ? checked((int)Cigar.ReferenceLength(operations))
                : throw new FormatException($"A SAM record has an invalid CIGAR '{cigar}'.");

        // Fields are read with a plain TAB split rather than SequenceIO.ParseSam: ChromHMM's SAM reader (Java) takes the 11 mandatory fields and
        // uses FLAG, POS, RNAME, CIGAR and TLEN only, so records whose SEQ/QUAL the strict SAMv1 reader refuses (e.g. a 1-base SEQ under a 36M
        // CIGAR, as in the jar test fixtures) must still be binarized; the CIGAR itself goes through Core.Cigar.
        private void LoadSam(int[][][] grid, bool[] present, int mark, string file)
        {
            foreach (string line in Lines(files, file))
            {
                if (line.Length == 0 || line[0] == '@') continue;
                string[] f = line.Split('\t');
                if (f.Length < 11) throw new FormatException($"A SAM record needs 11 mandatory fields: '{line}'.");
                int flag = ParseJavaInt(f[1]);
                bool paired = (flag & 0x1) != 0, proper = (flag & 0x2) != 0, unmapped = (flag & 0x4) != 0;
                bool reverse = (flag & 0x10) != 0, first = (flag & 0x40) != 0;
                int start = ParseJavaInt(f[3]) - 1;
                int end = unmapped ? 0 : ParseJavaInt(f[3]) + CigarReferenceLength(f[5]) - 1;
                string name = f[2];
                if (o.Paired && !paired)
                    throw new ArgumentException($"-paired was specified, but a read that is not paired was found in {file}.");

                if (o.Paired || (o.Mixed && paired))
                {
                    if (!(proper && first && !unmapped)) continue;
                    if (!TryChrom(name, out int pc)) continue;
                    int insert = ParseJavaInt(f[8]);
                    int bin = reverse
                        ? (end - o.OffsetEnd + insert / 2) / o.BinSize
                        : (start - o.OffsetStart + insert / 2) / o.BinSize;
                    Count(grid, present, pc, mark, bin);
                    continue;
                }

                if (unmapped || !TryChrom(name, out int chrom)) continue;
                if (o.Peaks) { CountPeak(grid, present, chrom, mark, start, end); continue; }
                int single = o.Center
                    ? (start - o.OffsetStart + end - o.OffsetEnd) / (2 * o.BinSize)
                    : ShiftedBin(reverse, start, end);
                Count(grid, present, chrom, mark, single);
            }
        }
    }

    #endregion

    #region ChromHMM MergeBinary

    /// <summary>One sub-directory of the <c>MergeBinary</c> input: its name and its files (name → text).</summary>
    public sealed record ChromHmmFileSet(string Name, IReadOnlyDictionary<string, string> Files);

    /// <summary>
    /// ChromHMM <c>MergeBinary</c> (v1.28 <c>Preprocessing.mergeBinarizedFiles</c>): column-wise merge of binarized (or signal)
    /// files of different mark subsets held in several sub-directories. Files with the same first header line (cell, chromosome)
    /// are merged; a set without that file contributes 0 for its marks. The sets are processed in ordinal name order, the
    /// merged marks follow that order, a mark occurring in two sets is an error, and the merge stops at the shortest file.
    /// </summary>
    /// <param name="sets">The sub-directories.</param>
    /// <param name="fileType">Only files whose name contains <c>_</c> + this are read (<c>-t</c>, default "binary").</param>
    /// <param name="rowsPerFile">&gt; 0: split into files of this many rows (<c>-splitrows -j</c>); ChromHMM's plain-text
    /// <c>-splitrows</c> writes only the first row of every split (a defect of v1.28), this method writes all rows as the
    /// <c>-gzip</c> branch does.</param>
    /// <returns>The merged files <c>cell_chrom_type.txt</c> (<c>cell_chrom.n_type.txt</c> when split), in ordinal order of the cell/chromosome header.</returns>
    public static IReadOnlyList<ChromHmmTextFile> MergeBinary(
        IReadOnlyList<ChromHmmFileSet> sets, string fileType = "binary", int rowsPerFile = 0)
    {
        ArgumentNullException.ThrowIfNull(sets);
        ArgumentException.ThrowIfNullOrEmpty(fileType);
        if (sets.Count == 0)
            throw new ArgumentException("No sub-directories to merge.", nameof(sets));
        ChromHmmFileSet[] ordered = sets.OrderBy(s => s.Name, StringComparer.Ordinal).ToArray();
        var byHeader = new Dictionary<string, string[]>[ordered.Length];
        var markHeader = new string[ordered.Length];
        var all = new HashSet<string>(StringComparer.Ordinal);
        for (int d = 0; d < ordered.Length; d++)
        {
            byHeader[d] = new Dictionary<string, string[]>(StringComparer.Ordinal);
            foreach (var (name, text) in ordered[d].Files)
            {
                if (!name.Contains("_" + fileType, StringComparison.Ordinal)) continue;
                string[] lines = text.Replace("\r\n", "\n").Replace('\r', '\n').Split('\n');
                if (lines.Length == 0 || lines[0].Length == 0 && lines.Length == 1)
                    throw new FormatException($"File {ordered[d].Name}/{name} is empty.");
                if (lines[0].Split('\t', StringSplitOptions.RemoveEmptyEntries).Length != 2)
                    throw new FormatException($"Invalid first line '{lines[0]}' in {ordered[d].Name}/{name}.");
                string marks = lines.Length > 1 ? lines[1] : throw new FormatException($"File {ordered[d].Name}/{name} has no mark header.");
                if (markHeader[d] == null) markHeader[d] = marks;
                else if (markHeader[d] != marks)
                    throw new FormatException($"Inconsistent header lines in {ordered[d].Name}: '{marks}' and '{markHeader[d]}'.");
                int rows = lines.Length - 2;
                if (rows > 0 && lines[^1].Length == 0) rows--;
                byHeader[d][lines[0]] = lines.Skip(2).Take(rows).ToArray();
                all.Add(lines[0]);
            }

            if (byHeader[d].Count == 0)
                throw new FormatException($"No files containing '_{fileType}' found in {ordered[d].Name}.");
        }

        var seen = new HashSet<string>(StringComparer.Ordinal);
        var notPresent = new string[ordered.Length];
        for (int d = 0; d < ordered.Length; d++)
        {
            string[] marks = markHeader[d].Split('\t', StringSplitOptions.RemoveEmptyEntries);
            foreach (string mark in marks)
                if (!seen.Add(mark.Trim()))
                    throw new FormatException($"Feature {mark.Trim()} is not unique. Found in multiple files being merged.");
            notPresent[d] = string.Join('\t', Enumerable.Repeat("0", marks.Length));
        }

        string mergedHeader = string.Join('\t', markHeader);
        var output = new List<ChromHmmTextFile>();
        foreach (string header in all.OrderBy(h => h, StringComparer.Ordinal))
        {
            string[] id = header.Split('\t', StringSplitOptions.RemoveEmptyEntries);
            string cell = id[0].Trim(), chrom = id[1].Trim();
            var rows = new List<string>();
            bool exhausted = false;
            int r = 0;
            while (!exhausted)
            {
                var sb = new StringBuilder();
                bool end = false;
                for (int d = 0; d < ordered.Length && !end; d++)
                {
                    if (d > 0) sb.Append('\t');
                    if (byHeader[d].TryGetValue(header, out string[]? lines))
                    {
                        if (r >= lines.Length) end = true;
                        else sb.Append(lines[r]);
                    }
                    else
                    {
                        sb.Append(notPresent[d]);
                    }
                }

                exhausted = end;
                if (!end) rows.Add(sb.ToString());
                r++;
            }

            if (rowsPerFile <= 0)
            {
                output.Add(new ChromHmmTextFile($"{cell}_{chrom}_{fileType}.txt",
                    $"{cell}\t{chrom}\n{mergedHeader}\n" + string.Concat(rows.Select(r => r + "\n"))));
                continue;
            }

            for (int part = 0, start = 0; start < rows.Count; part++, start += rowsPerFile)
                output.Add(new ChromHmmTextFile($"{cell}_{chrom}.{part}_{fileType}.txt",
                    $"{cell}\t{chrom}.{part}\n{mergedHeader}\n"
                    + string.Concat(rows.Skip(start).Take(rowsPerFile).Select(r => r + "\n"))));
        }

        return output;
    }

    #endregion

    #region ChromHMM ConvertGeneTable

    /// <summary>Options of ChromHMM <c>ConvertGeneTable</c>.</summary>
    public sealed record ChromHmmGeneTableOptions
    {
        /// <summary>Promoter half-window around the TSS in bp (<c>-w</c>).</summary>
        public int PromoterWindow { get; init; } = 2000;

        /// <summary>The table has no leading <c>bin</c> column (<c>-nobin</c>).</summary>
        public bool NoBin { get; init; }

        /// <summary>The table has no header line (<c>-noheader</c>).</summary>
        public bool NoHeader { get; init; }

        /// <summary>The table is in bigGenePred format (<c>-biggenepred</c>; exclusive with <see cref="NoBin"/>).</summary>
        public bool BigGenePred { get; init; }
    }

    /// <summary>The annotation files <c>ConvertGeneTable</c> derives from a gene table (unique lines, in order of first occurrence).</summary>
    public sealed record ChromHmmGeneAnnotations(
        IReadOnlyList<string> Tss, IReadOnlyList<string> Tes, IReadOnlyList<string> Gene, IReadOnlyList<string> Exon,
        IReadOnlyList<string> TssWindow, IReadOnlyList<string> AnchorTss, IReadOnlyList<string> AnchorTes)
    {
        /// <summary>The files under their ChromHMM names: coordinate BED files and anchor files.</summary>
        /// <param name="prefix">Output prefix.</param>
        /// <param name="assembly">Assembly name (e.g. hg19).</param>
        /// <param name="promoterWindow">The <c>-w</c> value used (names the promoter file TSS2kb / TSS500bp).</param>
        public IReadOnlyList<ChromHmmTextFile> ToFiles(string prefix, string assembly, int promoterWindow = 2000)
        {
            string window = promoterWindow % 1000 == 0 ? $"TSS{promoterWindow / 1000}kb" : $"TSS{promoterWindow}bp";
            static string Join(IReadOnlyList<string> lines) => string.Concat(lines.Select(l => l + "\n"));
            return
            [
                new($"{prefix}TSS.{assembly}.bed", Join(Tss)), new($"{prefix}TES.{assembly}.bed", Join(Tes)),
                new($"{prefix}Gene.{assembly}.bed", Join(Gene)), new($"{prefix}Exon.{assembly}.bed", Join(Exon)),
                new($"{prefix}{window}.{assembly}.bed", Join(TssWindow)),
                new($"{prefix}TSS.{assembly}.txt", Join(AnchorTss)), new($"{prefix}TES.{assembly}.txt", Join(AnchorTes))
            ];
        }
    }

    /// <summary>
    /// ChromHMM <c>ConvertGeneTable</c> (v1.28 <c>ConvertGeneTable.java</c>): converts a UCSC RefSeq-style gene table
    /// (<c>bin name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds …</c>) or a bigGenePred table
    /// into TSS / TES / gene / exon / promoter-window BED coordinates and TSS / TES anchor files for
    /// <c>OverlapEnrichment</c> and <c>NeighborhoodEnrichment</c>. TSS = txStart on <c>+</c>, txEnd − 1 on <c>−</c>; TES the other
    /// end; the promoter window is [TSS − w, TSS + w + 1) clipped to [0, chromosome length].
    /// </summary>
    /// <param name="geneTable">The table text.</param>
    /// <param name="chromosomeLengths">The chromosome lengths (the jar's bundled <c>CHROMSIZES</c> / <c>-l</c> file).</param>
    /// <param name="options">Options.</param>
    /// <exception cref="FormatException">A row is too short, has an empty required field, an invalid strand or an unknown chromosome.</exception>
    public static ChromHmmGeneAnnotations ConvertGeneTable(
        string geneTable, IReadOnlyList<ChromHmmChromosomeLength> chromosomeLengths, ChromHmmGeneTableOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(geneTable);
        ArgumentNullException.ThrowIfNull(chromosomeLengths);
        options ??= new ChromHmmGeneTableOptions();
        if (options.BigGenePred && options.NoBin)
            throw new ArgumentException("BigGenePred and NoBin are mutually exclusive.", nameof(options));
        var lengths = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var c in chromosomeLengths) lengths[c.Chromosome] = c.Length;

        var tss = new UniqueLines(); var tes = new UniqueLines(); var gene = new UniqueLines(); var exon = new UniqueLines();
        var window = new UniqueLines(); var anchorTss = new UniqueLines(); var anchorTes = new UniqueLines();
        using var reader = new StringReader(geneTable);
        if (!options.NoHeader) reader.ReadLine();
        while (reader.ReadLine() is { } line)
        {
            string[] f = line.Split('\t').Select(x => x.Trim()).ToArray();
            string chrom, strand, txStart, txEnd;
            string[] starts, ends = [], sizes = [];
            if (options.BigGenePred)
            {
                Need(f, 12, line);
                (chrom, txStart, txEnd, strand) = (f[0], f[1], f[2], f[5]);
                sizes = Tokens(f[10]);
                starts = Tokens(f[11]);
            }
            else
            {
                int b = options.NoBin ? 0 : 1;
                Need(f, b + 10, line);
                (strand, chrom) = (f[b + 2], f[b + 1]);
                (txStart, txEnd) = (f[b + 3], f[b + 4]);
                starts = Tokens(f[b + 8]);
                ends = Tokens(f[b + 9]);
            }

            int tssPos, tesPos;
            if (strand == "+") { tssPos = ParseJavaInt(txStart); tesPos = ParseJavaInt(txEnd) - 1; }
            else if (strand == "-") { tssPos = ParseJavaInt(txEnd) - 1; tesPos = ParseJavaInt(txStart); }
            else throw new FormatException($"Invalid strand '{strand}'.");

            if (!lengths.TryGetValue(chrom, out int chromLength))
                throw new FormatException($"No length for chromosome '{chrom}' in the chromosome-length table.");

            tss.Add($"{chrom}\t{tssPos}\t{tssPos + 1}");
            anchorTss.Add($"{chrom}\t{tssPos}\t{strand}");
            anchorTes.Add($"{chrom}\t{tesPos}\t{strand}");
            tes.Add($"{chrom}\t{tesPos}\t{tesPos + 1}");
            window.Add($"{chrom}\t{Math.Max(tssPos - options.PromoterWindow, 0)}\t{Math.Min(tssPos + options.PromoterWindow + 1, chromLength)}");
            gene.Add($"{chrom}\t{txStart}\t{txEnd}");
            for (int i = 0; i < starts.Length; i++)
            {
                if (options.BigGenePred)
                {
                    int s = ParseJavaInt(txStart) + ParseJavaInt(starts[i]);
                    exon.Add($"{chrom}\t{s}\t{s + ParseJavaInt(sizes[i])}");
                }
                else
                {
                    exon.Add($"{chrom}\t{starts[i].Trim()}\t{ends[i].Trim()}");
                }
            }
        }

        return new ChromHmmGeneAnnotations(tss.Lines, tes.Lines, gene.Lines, exon.Lines, window.Lines, anchorTss.Lines, anchorTes.Lines);

        static string[] Tokens(string s) => s.Split([',', '"'], StringSplitOptions.RemoveEmptyEntries);

        static void Need(string[] fields, int count, string line)
        {
            if (fields.Length < count || fields.Take(count - 1).Any(x => x.Length == 0))
                throw new FormatException($"The gene-table row has fewer than {count} non-empty leading fields: '{line}'.");
        }
    }

    private sealed class UniqueLines
    {
        private readonly HashSet<string> _seen = new(StringComparer.Ordinal);
        private readonly List<string> _lines = [];

        public IReadOnlyList<string> Lines => _lines;

        public void Add(string line)
        {
            if (_seen.Add(line)) _lines.Add(line);
        }
    }

    #endregion
}
