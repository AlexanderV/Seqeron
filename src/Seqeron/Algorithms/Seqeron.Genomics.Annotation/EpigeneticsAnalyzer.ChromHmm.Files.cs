using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the file-system layer of ChromHMM v1.28 that the in-memory API leaves out: gzip input and output (Util.getBufferedReader: a name ending in ".gz" is read
// through GZIPInputStream; the -gzip option writes "<name>.gz"), the directory walks of LearnModel (the files of the input directory whose name contains "_binary", not hidden, sorted)
// and MergeBinary (the sub-directories, not hidden, sorted; in each the files whose name contains "_<type>"), and the loader of the binarized files (ChromHMM.loadDataFileStubs and
// the data-row reader). The algorithms stay those of the in-memory methods; this layer only chooses and decodes the files, as the jar does.

/// <summary>Gzip text encoding shared by the file layouts of coverage2cytosine and ChromHMM.</summary>
internal static class ChromHmmGzip
{
    /// <summary>UTF-8 bytes of <paramref name="text"/>, gzip compressed when <paramref name="gzip"/> (no timestamp or file name, so the output is reproducible).</summary>
    public static byte[] Encode(string text, bool gzip)
    {
        byte[] raw = new UTF8Encoding(false).GetBytes(text);
        if (!gzip)
            return raw;
        using var buffer = new MemoryStream();
        using (var stream = new GZipStream(buffer, CompressionLevel.Optimal, leaveOpen: true))
            stream.Write(raw, 0, raw.Length);
        return buffer.ToArray();
    }
}

public static partial class EpigeneticsAnalyzer
{
    #region gzip and file reading

    /// <summary>
    /// Text of a ChromHMM input file as <c>Util.getBufferedReader</c> reads it: a name ending in <c>.gz</c> is gzip compressed (anything else raises <see cref="InvalidDataException"/>, as the jar's
    /// <c>ZipException</c>), any other name is plain text.
    /// </summary>
    /// <param name="fileName">The file name (decides compression, as in the jar).</param>
    /// <param name="content">The bytes of the file.</param>
    public static string ReadChromHmmText(string fileName, ReadOnlySpan<byte> content)
    {
        ArgumentNullException.ThrowIfNull(fileName);
        if (!fileName.EndsWith(".gz", StringComparison.Ordinal))
            return new UTF8Encoding(false).GetString(content);
        if (content.Length < 2 || content[0] != 0x1f || content[1] != 0x8b)
            throw new InvalidDataException($"{fileName}: not in GZIP format");
        // the canonical decompressing reader of the IO layer works on files; the bytes pass through a private temporary file
        string temporary = Path.Combine(Path.GetTempPath(), "seqeron-chromhmm-" + Guid.NewGuid().ToString("N") + ".gz");
        try
        {
            File.WriteAllBytes(temporary, content.ToArray());
            return ReadChromHmmFile(temporary, fileName);
        }
        finally
        {
            File.Delete(temporary);
        }
    }

    /// <summary>Text of a ChromHMM input file on disk (<see cref="ReadChromHmmText"/> for the <c>.gz</c> rule).</summary>
    public static string ReadChromHmmFile(string path) => ReadChromHmmFile(path, path);

    private static string ReadChromHmmFile(string path, string nameForRule)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        if (!nameForRule.EndsWith(".gz", StringComparison.Ordinal))
            return new UTF8Encoding(false).GetString(File.ReadAllBytes(path));
        using var stream = CompressedTextInput.OpenDetected(path);
        using var reader = new StreamReader(stream, new UTF8Encoding(false));
        return reader.ReadToEnd();
    }

    // File.isHidden() of the jar on Unix: the name starts with a dot.
    private static bool IsHiddenName(string name) => name.StartsWith('.');

    /// <summary>
    /// The files of a directory as the in-memory methods take them (<see cref="BinarizeBed"/> input directory: file name → text, <c>.gz</c> names decompressed). Only the named files are read when
    /// <paramref name="names"/> is given (the jar opens exactly the files of the cell-mark table), otherwise every regular file; no recursion.
    /// </summary>
    /// <param name="directory">The directory.</param>
    /// <param name="names">File names to read, or <c>null</c> for all files.</param>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    public static IReadOnlyDictionary<string, string> ReadChromHmmDirectory(string directory, IEnumerable<string>? names = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(directory);
        if (!Directory.Exists(directory))
            throw new DirectoryNotFoundException($"{directory} was not found!");
        var files = new SortedDictionary<string, string>(StringComparer.Ordinal);
        IEnumerable<string> wanted = names ?? Directory.EnumerateFiles(directory).Select(f => Path.GetFileName(f));
        foreach (string name in wanted)
            files[name] = ReadChromHmmFile(Path.Combine(directory, name));
        return files;
    }

    /// <summary>
    /// The sub-directories of a <c>MergeBinary</c> input directory: every sub-directory that is not hidden, sorted by name, each with its files whose name contains <c>_</c> + <paramref name="fileType"/>
    /// that are not hidden (<c>.gz</c> files decompressed). The same names, in the same order, as the jar visits.
    /// </summary>
    /// <param name="directory">The input directory.</param>
    /// <param name="fileType"><c>binary</c> (default) or <c>signal</c> / <c>controlsignal</c> (<c>-t</c>).</param>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    /// <exception cref="ArgumentException">No sub-directory (the jar's "No sub-directories found").</exception>
    public static IReadOnlyList<ChromHmmFileSet> ReadChromHmmFileSets(string directory, string fileType = "binary")
    {
        ArgumentException.ThrowIfNullOrEmpty(directory);
        ArgumentException.ThrowIfNullOrEmpty(fileType);
        if (!Directory.Exists(directory))
            throw new DirectoryNotFoundException($"{directory} is not a valid directory!");
        var sets = new List<ChromHmmFileSet>();
        foreach (string name in Directory.EnumerateDirectories(directory).Select(d => Path.GetFileName(d)).Where(n => !IsHiddenName(n)).OrderBy(n => n, StringComparer.Ordinal))
        {
            var files = new SortedDictionary<string, string>(StringComparer.Ordinal);
            foreach (string file in Directory.EnumerateFiles(Path.Combine(directory, name)).Select(f => Path.GetFileName(f)))
            {
                if (file.Contains("_" + fileType, StringComparison.Ordinal) && !IsHiddenName(file))
                    files[file] = ReadChromHmmFile(Path.Combine(directory, name, file));
            }

            sets.Add(new ChromHmmFileSet(name, files));
        }

        if (sets.Count == 0)
            throw new ArgumentException($"No sub-directories found in {directory} that are not Hidden", nameof(directory));
        return sets;
    }

    /// <summary>
    /// Writes ChromHMM output files into a directory (created if missing); with <paramref name="gzip"/> every file is gzip compressed and named <c>.gz</c> as the jar's <c>-gzip</c> does.
    /// </summary>
    /// <returns>The paths written.</returns>
    public static IReadOnlyList<string> WriteChromHmmFiles(IEnumerable<ChromHmmTextFile> files, string directory, bool gzip = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentException.ThrowIfNullOrEmpty(directory);
        Directory.CreateDirectory(directory);
        var written = new List<string>();
        foreach (var file in files)
        {
            string path = Path.Combine(directory, gzip ? file.GzipName : file.Name);
            File.WriteAllBytes(path, file.ToBytes(gzip));
            written.Add(path);
        }

        return written;
    }

    #endregion

    #region Binarized data files (LearnModel input)

    /// <summary>The binarized files of <see cref="LoadChromHmmBinaryData"/>, in ChromHMM's sorted file order.</summary>
    /// <param name="FileNames">The input file names (sorted ordinally, as <c>Arrays.sort</c>).</param>
    /// <param name="Cells">The cell type of every file (first header line).</param>
    /// <param name="Chromosomes">The chromosome of every file.</param>
    /// <param name="Marks">The mark names (header of the first file).</param>
    /// <param name="Sequences">Per file, per bin, one 0/1/2 observation per mark: the input of <see cref="LearnChromHmmModel"/> in the jar's file order.</param>
    /// <param name="Warnings">The jar's "WARNING headers do not match" lines (a header that differs by name from the first file's).</param>
    public sealed record ChromHmmBinaryData(
        IReadOnlyList<string> FileNames, IReadOnlyList<string> Cells, IReadOnlyList<string> Chromosomes, IReadOnlyList<string> Marks,
        IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> Sequences, IReadOnlyList<string> Warnings);

    /// <summary>
    /// Loads the binarized files of a <c>LearnModel</c> input directory (ChromHMM <c>loadDataFileStubs</c>): of <paramref name="files"/> only those whose name contains <c>_binary</c> and does not start with a dot
    /// are used, sorted by name; each file is <c>cell TAB chromosome</c>, the mark header and one 0/1/2 value per mark in every following line (separated by tab or space; further columns are ignored).
    /// Feed the result to <see cref="LearnChromHmmModel"/>: <c>LearnChromHmmModel(data.Sequences, data.Marks, states)</c>.
    /// </summary>
    /// <param name="files">File name → text (<see cref="ReadChromHmmDirectory"/>; <c>.gz</c> names already decompressed).</param>
    /// <exception cref="ArgumentException">No <c>_binary</c> file.</exception>
    /// <exception cref="FormatException">A malformed file, as the jar rejects it.</exception>
    public static ChromHmmBinaryData LoadChromHmmBinaryData(IReadOnlyDictionary<string, string> files)
    {
        ArgumentNullException.ThrowIfNull(files);
        string[] names = files.Keys.Where(n => n.Contains("_binary", StringComparison.Ordinal) && !IsHiddenName(n)).OrderBy(n => n, StringComparer.Ordinal).ToArray();
        if (names.Length == 0)
            throw new ArgumentException("No files found containing '_binary' that are not Hidden", nameof(files));

        var cells = new List<string>();
        var chromosomes = new List<string>();
        var sequences = new List<IReadOnlyList<IReadOnlyList<int>>>();
        var warnings = new List<string>();
        string[]? marks = null;
        foreach (string name in names)
        {
            // BufferedReader.readLine: a trailing line terminator does not start a further (empty) line
            var lineList = files[name].Replace("\r\n", "\n").Replace('\r', '\n').Split('\n').ToList();
            if (lineList[^1].Length == 0)
                lineList.RemoveAt(lineList.Count - 1);
            string[] lines = [.. lineList];
            if (lines.Length == 0)
                throw new FormatException($"{name} is empty!");
            string[] first = lines[0].Split('\t', StringSplitOptions.RemoveEmptyEntries);
            if (first.Length == 0)
                throw new FormatException("First line must contain cell type and chromosome. No entries found.");
            if (first.Length == 1)
                throw new FormatException("First line must contain cell type and chromosome. Only one entry found.");
            if (first.Length > 2)
                throw new FormatException("First line should only contain cell type and chromosome");
            if (lines.Length < 2)
                throw new FormatException($"{name} only has one line!");
            string[] header = lines[1].Split('\t', StringSplitOptions.RemoveEmptyEntries).Select(t => t.Trim()).ToArray();
            if (marks is null)
                marks = header;
            else
            {
                if (header.Length != marks.Length)
                    throw new FormatException($" found a file with header with {header.Length} entries, which does not match another with {marks.Length}");
                if (!header.SequenceEqual(marks, StringComparer.Ordinal))
                    warnings.Add($"WARNING headers do not match between {name} and {names[0]}");
            }

            cells.Add(first[0].Trim());
            chromosomes.Add(first[1].Trim());
            var bins = new List<IReadOnlyList<int>>();
            for (int i = 2; i < lines.Length; i++)
            {
                string[] tokens = lines[i].Split(['\t', ' '], StringSplitOptions.RemoveEmptyEntries);
                if (tokens.Length < marks.Length)
                    throw new FormatException($"Found line without {marks.Length} values in file {name}");
                var bin = new int[marks.Length];
                for (int m = 0; m < bin.Length; m++)
                {
                    bin[m] = tokens[m] switch
                    {
                        "0" => 0,
                        "1" => 1,
                        "2" => 2,
                        _ => throw new FormatException($"Unrecognized value {tokens[m]} found in {name}")
                    };
                }

                bins.Add(bin);
            }

            sequences.Add(bins);
        }

        return new ChromHmmBinaryData(names, cells, chromosomes, marks!, sequences, warnings);
    }

    /// <summary>
    /// <see cref="LoadChromHmmBinaryData"/> for a <c>LearnModel</c> input directory on disk: every file of the directory is a candidate (the <c>_binary</c> and hidden rules select), <c>.gz</c> files are read compressed.
    /// </summary>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    public static ChromHmmBinaryData LoadChromHmmBinaryDirectory(string directory)
    {
        ArgumentException.ThrowIfNullOrEmpty(directory);
        if (!Directory.Exists(directory))
            throw new DirectoryNotFoundException($"{directory} is not a valid directory!");
        var wanted = Directory.EnumerateFiles(directory).Select(f => Path.GetFileName(f)).Where(n => n.Contains("_binary", StringComparison.Ordinal) && !IsHiddenName(n));
        return LoadChromHmmBinaryData(ReadChromHmmDirectory(directory, wanted));
    }

    #endregion
}
