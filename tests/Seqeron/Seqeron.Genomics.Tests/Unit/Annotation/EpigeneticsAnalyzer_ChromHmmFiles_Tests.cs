// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R4-A9) — the file layer of ChromHMM v1.28: gzip input (Util.getBufferedReader), -gzip output names and bytes, the directory walks of
// MergeBinary and LearnModel (names containing "_binary" / "_<type>", hidden entries skipped, sorted) and the loader of the binarized files.
// Oracle: TestData/Epigenetics/ChromHmmPrep/jar_layout_oracle.txt, built by tools/review/oracles/B15/chromhmm_layout_oracle.py from the ChromHMM v1.28 Java source (jernst98/ChromHMM,
// compiled; the jar's own file layer reads .gz inputs and writes .gz outputs). Every file name and every byte of the decompressed text is compared; the run directories contain gzip
// files, a hidden file, a hidden directory and unrelated files that the jar ignores.

using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Analyzer = EpigeneticsAnalyzer;
using Length = EpigeneticsAnalyzer.ChromHmmChromosomeLength;

[TestFixture]
public class EpigeneticsAnalyzer_ChromHmmFiles_Tests
{
    private const string PrepResource = "Seqeron.Genomics.Tests.TestData.Epigenetics.ChromHmmPrep.";
    private const string LearnResource = "Seqeron.Genomics.Tests.TestData.Epigenetics.ChromHmmLearn.";

    /// <summary>A private temporary directory (tests run in parallel).</summary>
    private sealed class TempRoot : IDisposable
    {
        public string Path { get; } = System.IO.Path.Combine(System.IO.Path.GetTempPath(), "seqeron-chromhmm-files-" + Guid.NewGuid().ToString("N"));

        public static implicit operator string(TempRoot root) => root.Path;

        public void Dispose()
        {
            if (Directory.Exists(Path))
                Directory.Delete(Path, recursive: true);
        }
    }

    private static string Resource(string prefix, string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_ChromHmmFiles_Tests).Assembly.GetManifestResourceStream(prefix + name) ?? throw new FileNotFoundException(name);
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Replace("\r", "");
    }

    private static readonly Lazy<Dictionary<string, string>> Oracle = new(() =>
        Resource(PrepResource, "jar_layout_oracle.txt").Split("##### ", StringSplitOptions.RemoveEmptyEntries)
            .Where(b => !b.StartsWith('#')).ToDictionary(b => b[..b.IndexOf('\n')], b => b[(b.IndexOf('\n') + 1)..], StringComparer.Ordinal));

    private static Dictionary<string, string> Under(string prefix) =>
        Oracle.Value.Where(kv => kv.Key.StartsWith(prefix + "/", StringComparison.Ordinal)).ToDictionary(kv => kv.Key[(prefix.Length + 1)..], kv => kv.Value, StringComparer.Ordinal);

    private static byte[] Gzip(string text) => new Analyzer.ChromHmmTextFile("x.gz", text).ToBytes(gzip: true);

    private static void WriteGz(string path, string text)
    {
        Directory.CreateDirectory(Path.GetDirectoryName(path)!);
        File.WriteAllBytes(path, Gzip(text));
    }

    private static string ReadGz(string path)
    {
        using var input = new GZipStream(File.OpenRead(path), CompressionMode.Decompress);
        using var reader = new StreamReader(input, new UTF8Encoding(false));
        return reader.ReadToEnd();
    }

    /// <summary>The files of a directory tree written with -gzip: relative name (with .gz) → decompressed text.</summary>
    private static Dictionary<string, string> Decompressed(string directory) =>
        Directory.EnumerateFiles(directory).ToDictionary(f => Path.GetFileName(f), f => f.EndsWith(".gz", StringComparison.Ordinal) ? ReadGz(f) : File.ReadAllText(f), StringComparer.Ordinal);

    private static void AssertSame(Dictionary<string, string> actual, Dictionary<string, string> expected, string what)
    {
        Assert.That(actual.Keys.OrderBy(k => k, StringComparer.Ordinal), Is.EqualTo(expected.Keys.OrderBy(k => k, StringComparer.Ordinal)), what + ": file names");
        foreach (var (name, text) in expected)
            Assert.That(actual[name], Is.EqualTo(text), $"{what}: {name}");
    }

    // ---- BinarizeBed: gzip read files named in the table, -gzip output --------------------------------------------------------------------------

    private static List<Length> Lengths() => Resource(PrepResource, "chromlengths.txt").Split('\n', StringSplitOptions.RemoveEmptyEntries)
        .Select(l => l.Split('\t')).Select(t => new Length(t[0], int.Parse(t[1], CultureInfo.InvariantCulture))).ToList();

    [TestCase("bin_gz", 0)]
    [TestCase("bin_gz_split7", 7)]
    public void BinarizeBed_ReadsGzipFiles_AndWritesGzipFiles_LikeTheJar(string scenario, int rows)
    {
        using var temp = new TempRoot();
        string _root = temp;
        // the gzip read files and the table that names them
        var table = new StringBuilder();
        foreach (string line in Resource(PrepResource, "table_matched_control.txt").Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            var cells = line.Split('\t');
            foreach (int i in new[] { 2, 3 })
            {
                WriteGz(Path.Combine(_root, "reads", cells[i] + ".gz"), Resource(PrepResource, cells[i]));
                cells[i] += ".gz";
            }

            table.Append(string.Join('\t', cells)).Append('\n');
        }

        var names = table.ToString().Split('\n', StringSplitOptions.RemoveEmptyEntries).SelectMany(l => l.Split('\t').Skip(2)).Distinct();
        var files = Analyzer.ReadChromHmmDirectory(Path.Combine(_root, "reads"), names);
        Assert.That(files["A_k27ac.bed.gz"], Is.EqualTo(Resource(PrepResource, "A_k27ac.bed")), "decompressed by the .gz name");

        var chromosomes = Analyzer.BinarizeBed(Lengths(), table.ToString(), files);
        Analyzer.WriteChromHmmFiles(chromosomes.SelectMany(c => c.ToBinaryFiles(rows)), Path.Combine(_root, "bin"), gzip: true);
        Analyzer.WriteChromHmmFiles(chromosomes.SelectMany(c => c.ToSignalFiles(rows)), Path.Combine(_root, "sig"), gzip: true);
        Analyzer.WriteChromHmmFiles(chromosomes.SelectMany(c => c.ToControlFiles(rows)), Path.Combine(_root, "ctl"), gzip: true);

        AssertSame(Decompressed(Path.Combine(_root, "bin")), Under(scenario + "/bin"), scenario + " binary");
        AssertSame(Decompressed(Path.Combine(_root, "sig")), Under(scenario + "/sig"), scenario + " signal");
        AssertSame(Decompressed(Path.Combine(_root, "ctl")), Under(scenario + "/ctl"), scenario + " control");
        Assert.That(Directory.EnumerateFiles(Path.Combine(_root, "bin")).All(f => f.EndsWith(".txt.gz", StringComparison.Ordinal)), Is.True);
    }

    // ---- MergeBinary over a directory of gzip files (+ decoys) ----------------------------------------------------------------------------------

    [Test]
    public void MergeBinary_OverADirectoryOfGzipFiles_LikeTheJar()
    {
        using var temp = new TempRoot();
        string _root = temp;
        foreach (var block in Resource(PrepResource, "jar_oracle.txt").Split("##### ", StringSplitOptions.RemoveEmptyEntries).Where(b => b.StartsWith("merge/in/", StringComparison.Ordinal)))
        {
            string name = block[..block.IndexOf('\n')];
            WriteGz(Path.Combine(_root, "merge", name["merge/in/".Length..] + ".gz"), block[(block.IndexOf('\n') + 1)..]);
        }

        // decoys the jar ignores: a hidden sub-directory, a hidden file, an unrelated file, a file beside the sub-directories
        Directory.CreateDirectory(Path.Combine(_root, "merge", ".hidden"));
        File.WriteAllText(Path.Combine(_root, "merge", ".hidden", "A_chr1_binary.txt"), "X\tchrX\nBAD\n1\n");
        File.WriteAllText(Path.Combine(_root, "merge", "s1", ".A_chr9_binary.txt.gz"), "not gzip");
        File.WriteAllText(Path.Combine(_root, "merge", "s1", "notes.txt"), "not a data file\n");
        File.WriteAllText(Path.Combine(_root, "merge", "loose_binary.txt"), "beside the sub-directories\n");

        var sets = Analyzer.ReadChromHmmFileSets(Path.Combine(_root, "merge"));
        Assert.That(sets.Select(s => s.Name), Is.EqualTo(new[] { "s1", "s2", "s3" }), "sorted, hidden directory skipped");
        Assert.That(sets[0].Files.Keys, Has.None.EqualTo("notes.txt").And.None.EqualTo(".A_chr9_binary.txt.gz"));

        Analyzer.WriteChromHmmFiles(Analyzer.MergeBinary(sets), Path.Combine(_root, "out"), gzip: true);
        AssertSame(Decompressed(Path.Combine(_root, "out")), Under("merge_gz"), "merge gzip");

        Analyzer.WriteChromHmmFiles(Analyzer.MergeBinary(sets, rowsPerFile: 9), Path.Combine(_root, "out9"), gzip: true);
        AssertSame(Decompressed(Path.Combine(_root, "out9")), Under("merge_gz_split9"), "merge gzip split");
    }

    // ---- LearnModel over a directory of gzip files (+ decoys) -----------------------------------------------------------------------------------

    [Test]
    public void LearnModel_OverADirectoryOfGzipFiles_EqualsTheJarModel()
    {
        using var temp = new TempRoot();
        string _root = temp;
        string dir = Path.Combine(_root, "learn");
        foreach (string name in new[] { "cellA_chr1", "cellA_chr2", "cellB_chr1", "cellB_chr2" })
            WriteGz(Path.Combine(dir, name + "_binary.txt.gz"), Resource(LearnResource, name + "_binary.txt"));
        File.WriteAllText(Path.Combine(dir, ".cellZ_chr9_binary.txt"), "bad file that is hidden\n");
        File.WriteAllText(Path.Combine(dir, "readme.txt"), "not a binary file\n");

        var data = Analyzer.LoadChromHmmBinaryDirectory(dir);
        Assert.That(data.FileNames, Is.EqualTo(new[] { "cellA_chr1_binary.txt.gz", "cellA_chr2_binary.txt.gz", "cellB_chr1_binary.txt.gz", "cellB_chr2_binary.txt.gz" }));
        Assert.That(data.Cells, Is.EqualTo(new[] { "cellA", "cellA", "cellB", "cellB" }));
        Assert.That(data.Chromosomes, Is.EqualTo(new[] { "chr1", "chr2", "chr1", "chr2" }));
        Assert.That(data.Warnings, Is.Empty);

        var result = Analyzer.LearnChromHmmModel(data.Sequences, data.Marks, 5);
        using var reader = new StringReader(Under("learn_gz")["model_5.txt"]);
        var expected = Analyzer.ChromHmmModel.Parse(reader);
        Assert.That(result.Model.StateCount, Is.EqualTo(expected.StateCount));
        Assert.That(result.Model.MarkNames, Is.EqualTo(expected.MarkNames));
        for (int i = 0; i < expected.StateCount; i++)
        {
            Assert.That(result.Model.GetInitialProbability(i), Is.EqualTo(expected.GetInitialProbability(i)).Within(1e-9));
            for (int j = 0; j < expected.StateCount; j++)
                Assert.That(result.Model.GetTransitionProbability(i, j), Is.EqualTo(expected.GetTransitionProbability(i, j)).Within(1e-9), $"transition {i},{j}");
            for (int m = 0; m < expected.MarkNames.Count; m++)
                Assert.That(result.Model.GetEmissionProbability(i, m), Is.EqualTo(expected.GetEmissionProbability(i, m)).Within(1e-9), $"emission {i},{m}");
        }

        // the same data read from the plain files is the same sequences
        var plain = Analyzer.LoadChromHmmBinaryData(new Dictionary<string, string>
        {
            ["cellA_chr1_binary.txt"] = Resource(LearnResource, "cellA_chr1_binary.txt"), ["cellA_chr2_binary.txt"] = Resource(LearnResource, "cellA_chr2_binary.txt"),
            ["cellB_chr1_binary.txt"] = Resource(LearnResource, "cellB_chr1_binary.txt"), ["cellB_chr2_binary.txt"] = Resource(LearnResource, "cellB_chr2_binary.txt")
        });
        Assert.That(plain.Sequences.Select(s => s.Select(b => b.ToArray()).ToArray()), Is.EqualTo(data.Sequences.Select(s => s.Select(b => b.ToArray()).ToArray())));
        Assert.That(plain.Marks, Is.EqualTo(new[] { "H3K4me3", "H3K4me1", "H3K27me3", "H3K36me3" }));
    }

    // ---- gzip rule and loader checks (hand cases from Util.getBufferedReader / ChromHMM.loadDataFileStubs) -----------------------------------

    [Test]
    public void ReadChromHmmText_DecidesByTheName_AsTheJar()
    {
        Assert.That(Analyzer.ReadChromHmmText("a.txt", Encoding.UTF8.GetBytes("x\n")), Is.EqualTo("x\n"));
        Assert.That(Analyzer.ReadChromHmmText("a.txt.gz", Gzip("x\ny\n")), Is.EqualTo("x\ny\n"));
        Assert.Throws<InvalidDataException>(() => Analyzer.ReadChromHmmText("a.txt.gz", Encoding.UTF8.GetBytes("plain text")));
        // a gzip stream under a name without .gz is read as it is: the jar's FileReader does not look at the content
        Assert.That(Analyzer.ReadChromHmmText("a.txt", Gzip("x")), Is.Not.EqualTo("x"));
    }

    [Test]
    public void TextFile_ToBytes_RoundTrips_AndNamesTheGzipFile()
    {
        var file = new Analyzer.ChromHmmTextFile("A_chr1_binary.txt", "A\tchr1\nM\n1\n");
        Assert.That(file.GzipName, Is.EqualTo("A_chr1_binary.txt.gz"));
        Assert.That(file.ToBytes(), Is.EqualTo(Encoding.UTF8.GetBytes(file.Text)));
        var bytes = file.ToBytes(gzip: true);
        Assert.That(new[] { bytes[0], bytes[1] }, Is.EqualTo(new byte[] { 0x1f, 0x8b }));
        Assert.That(Analyzer.ReadChromHmmText(file.GzipName, bytes), Is.EqualTo(file.Text));
        Assert.That(file.ToBytes(true), Is.EqualTo(bytes), "reproducible");
    }

    [Test]
    public void LoadChromHmmBinaryData_FollowsTheJarsChecks()
    {
        const string good = "c\tchr1\nM1\tM2\n0\t1\n1 2\n";
        var data = Analyzer.LoadChromHmmBinaryData(new Dictionary<string, string> { ["b_binary.txt"] = good, ["a_binary.txt"] = "c\tchr0\nM1\tMX\n1\t1\n", [".h_binary.txt"] = "junk", ["other.txt"] = "junk" });
        Assert.That(data.FileNames, Is.EqualTo(new[] { "a_binary.txt", "b_binary.txt" }), "sorted; hidden and non-binary files skipped");
        Assert.That(data.Warnings.Single(), Does.Contain("headers do not match"));
        Assert.That(data.Sequences[1].Select(b => b.ToArray()), Is.EqualTo(new[] { new[] { 0, 1 }, new[] { 1, 2 } }), "tab or space separated");

        void Load(string text) => Analyzer.LoadChromHmmBinaryData(new Dictionary<string, string> { ["x_binary.txt"] = text });
        Assert.Throws<ArgumentException>(() => Analyzer.LoadChromHmmBinaryData(new Dictionary<string, string> { ["x.txt"] = good }));
        Assert.Throws<FormatException>(() => Load("c\nM1\n0\n"));                       // only one entry in the first line
        Assert.Throws<FormatException>(() => Load("c\tchr\textra\nM1\n0\n"));          // more than two entries
        Assert.Throws<FormatException>(() => Load("c\tchr\n"));                        // only one line
        Assert.Throws<FormatException>(() => Load("c\tchr\nM1\tM2\n0\n"));             // fewer values than marks
        Assert.Throws<FormatException>(() => Load("c\tchr\nM1\n3\n"));                 // not 0/1/2
        Assert.Throws<FormatException>(() => Analyzer.LoadChromHmmBinaryData(new Dictionary<string, string> { ["a_binary.txt"] = good, ["b_binary.txt"] = "c\tchr\nM1\n0\n" })); // header sizes differ
    }

    [Test]
    public void Directories_MissingOrEmpty_Throw()
    {
        using var temp = new TempRoot();
        string _root = temp;
        Assert.Throws<DirectoryNotFoundException>(() => Analyzer.ReadChromHmmDirectory(Path.Combine(_root, "none")));
        Assert.Throws<DirectoryNotFoundException>(() => Analyzer.ReadChromHmmFileSets(Path.Combine(_root, "none")));
        Assert.Throws<DirectoryNotFoundException>(() => Analyzer.LoadChromHmmBinaryDirectory(Path.Combine(_root, "none")));
        Directory.CreateDirectory(_root);
        Assert.Throws<ArgumentException>(() => Analyzer.ReadChromHmmFileSets(_root));
        Assert.Throws<ArgumentException>(() => Analyzer.LoadChromHmmBinaryDirectory(_root));
    }
}
