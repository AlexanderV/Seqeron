using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Vectors;

/// <summary>
/// Work package S2.11, the tests that need Python and the benchmark inputs. (1) The corpus of the tests against the independent Python parser (<c>analysis/bench/gen/fasta_oracle.py</c>, written from the grammar and not from the C# code): equal cleaned text, equal
/// table, equal error kind, line and byte offset, for every file and every option set. (2) The FASTA variants of <c>dna_1m</c>, <c>dna_10m</c> and <c>rep_10m</c> (<c>analysis/bench/gen/gen_fasta.py</c>: 60-, 70- and 80-column lines, soft-masked, CRLF, blank lines and an
/// empty record, a record of N) against the container of the text file: without the record table byte for byte, with it by the rule of the package (ruling 8). Category <c>Vectors</c>, <c>[Explicit]</c>:
/// <c>SEQERON_BENCH_DIR=&lt;dir&gt; dotnet test ... --filter FullyQualifiedName~FastaVectorTests</c>, where <c>&lt;dir&gt;</c> holds <c>data/dna_1m.txt, dna_10m.txt, rep_10m.txt</c> (<c>gen_inputs.py</c>); the variants are made here by <c>gen_fasta.py</c> when they are missing.
/// A missing tool or input is a failure, never a skip.
/// </summary>
[TestFixture]
[Category("Vectors")]
[Explicit("Python oracle and 10^6 - 10^7 builds; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~FastaVectorTests (see PROGRESS-S2.md, S2.11)")]
public class FastaVectorTests
{
    private static string GenDir => Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "bench", "gen");

    private static string BenchDir
    {
        get
        {
            string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
            Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the directory that gen_inputs.py filled (a missing input is a failure, never a skip)");
            return dir!;
        }
    }

    private static (int Exit, string Output) Python(params string[] args)
    {
        foreach (string exe in new[] { "python3", "python" })
        {
            try
            {
                var psi = new ProcessStartInfo(exe) { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
                psi.ArgumentList.Add("-I");
                foreach (string a in args) psi.ArgumentList.Add(a);
                using Process p = Process.Start(psi)!;
                string stdout = p.StandardOutput.ReadToEnd();
                string stderr = p.StandardError.ReadToEnd();
                p.WaitForExit();
                return (p.ExitCode, stdout + stderr);
            }
            catch (System.ComponentModel.Win32Exception)
            {
                // try the next name
            }
        }
        throw new AssertionException("Python 3 is needed for the oracle of the FASTA reader (python3 or python on the PATH)");
    }

    private static string[] FlagsOf(FastaOptions o)
    {
        var flags = new List<string>();
        if (!o.CaseFold) flags.Add("--no-case-fold");
        if (o.NPolicy == FastaNPolicy.Reject) flags.AddRange(["--n-policy", "reject"]);
        if (o.Records == FastaRecords.First) flags.AddRange(["--records", "first"]);
        return [.. flags];
    }

    private static FastaError Kind(string s) => s switch
    {
        "lone-cr" => FastaError.LoneCr,
        "comment" => FastaError.Comment,
        "sequence-before-header" => FastaError.SequenceBeforeHeader,
        "control-byte" => FastaError.ControlByte,
        "not-nucleotide" => FastaError.NotNucleotide,
        "name-not-utf8" => FastaError.NameNotUtf8,
        "name-too-long" => FastaError.NameTooLong,
        _ => throw new AssertionException($"the oracle named an error kind that is not in the grammar: {s}"),
    };

    private static FastaParse OracleParse(TempDir dir, byte[] file, FastaOptions options)
    {
        string input = dir.File("o.fa"), text = dir.File("o.txt"), table = dir.File("o.tsv");
        File.WriteAllBytes(input, file);
        File.Delete(text);
        File.Delete(table);
        (int exit, string output) = Python([Path.Combine(GenDir, "fasta_oracle.py"), input, "--text", text, "--table", table, .. FlagsOf(options)]);
        string[] first = output.Trim().Split('\t');
        if (exit == 2)
        {
            Assert.That(first[0], Is.EqualTo("ERROR"), output);
            return new FastaParse([], [], new FastaErrorInfo(Kind(first[1]), long.Parse(first[2], CultureInfo.InvariantCulture), long.Parse(first[3], CultureInfo.InvariantCulture)));
        }
        Assert.That((exit, first[0]), Is.EqualTo((0, "OK")), output);
        var records = new List<FastaRecord>();
        foreach (string line in File.ReadAllLines(table))
        {
            string[] c = line.Split('\t');
            records.Add(new FastaRecord(Convert.FromHexString(c[1]), long.Parse(c[2], CultureInfo.InvariantCulture), long.Parse(c[3], CultureInfo.InvariantCulture)));
        }
        return new FastaParse(File.ReadAllBytes(text), records, null);
    }

    [Test]
    public void ThePythonOracle_AgreesWithTheReader_AndTheReferenceParser_OnTheWholeCorpus()
    {
        using var dir = new TempDir();
        int compared = 0, errors = 0;
        foreach ((string name, byte[] file) in FastaCorpus.Files)
        {
            foreach ((string label, FastaOptions options) in FastaCorpus.OptionSets)
            {
                FastaParse oracle = OracleParse(dir, file, options);
                FastaParse reader = FastaRun.Parse(file, options, 7);
                FastaParse reference = FastaReference.Parse(file, options);
                Assert.That(reader.Difference(oracle), Is.Null, $"{name} / {label}: the reader against the oracle");
                Assert.That(reference.Difference(oracle), Is.Null, $"{name} / {label}: the reference against the oracle");
                compared++;
                if (oracle.Error is not null) errors++;
            }
        }
        Assert.That(compared, Is.GreaterThan(400));
        Assert.That(errors, Is.GreaterThan(100), "the corpus has as many refusals as accepted files, roughly");
    }

    [Test]
    public void TheOracle_ReadsTheVariantsOfTheGenerator_AsTheTextTheyWereMadeFrom()
    {
        string dir = BenchDir;
        Generate(dir, "dna_1m", "fa60,fa70,fa80,lower,crlf,blank,nrec");
        byte[] text = File.ReadAllBytes(Path.Combine(dir, "data", "dna_1m.txt"));
        foreach (string variant in new[] { "fa60", "fa70", "fa80", "lower", "crlf", "blank", "nrec" })
        {
            byte[] fasta = File.ReadAllBytes(Path.Combine(dir, "data", $"dna_1m.{variant}.fa"));
            using var scratch = new TempDir();
            FastaParse oracle = OracleParse(scratch, fasta, new FastaOptions());
            Assert.That(oracle.Error, Is.Null, variant);
            byte[] expected = variant == "nrec" ? File.ReadAllBytes(Path.Combine(dir, "data", "dna_1m.nrec.txt")) : text;
            Assert.That(oracle.Text.AsSpan().SequenceEqual(expected), Is.True, $"{variant}: the cleaned text of the oracle is the text the generator started from");
            Assert.That(oracle.Records.Count, Is.EqualTo(variant is "blank" or "nrec" ? 4 : 3), variant);
            FastaParse reader = FastaRun.Parse(fasta, new FastaOptions(), 1 << 20);
            Assert.That(reader.Difference(oracle), Is.Null, $"{variant}: the C# reader against the oracle on a megabase");
        }
    }

    private static void Generate(string dir, string names, string variants)
    {
        (int exit, string output) = Python(Path.Combine(GenDir, "gen_fasta.py"), dir, "--names", names, "--variants", variants);
        Assert.That(exit, Is.Zero, output);
    }

    private static SesaBuildOptions Options() => new() { Threads = 4, MeasureRss = false, Fsync = false };

    private static void Identity(string name, string variants, string[] extraTables)
    {
        string dir = BenchDir;
        Generate(dir, name, variants);
        using var scratch = new TempDir();
        string textPath = Path.Combine(dir, "data", name + ".txt");
        byte[] text = File.ReadAllBytes(textPath);
        IngestBuild.Built plain = IngestBuild.FromText(scratch, text, Options(), "plain");
        foreach (string variant in variants.Split(','))
        {
            string fa = Path.Combine(dir, "data", $"{name}.{variant}.fa");
            IngestBuild.Built reference = plain;
            if (variant == "nrec") reference = IngestBuild.FromText(scratch, File.ReadAllBytes(Path.Combine(dir, "data", name + ".nrec.txt")), Options(), "nrec");
            foreach (bool table in new[] { false, true })
            {
                if (table && extraTables.Length > 0 && !extraTables.Contains(variant)) continue;
                var fastaOptions = new FastaOptions { RecordTable = table };
                string outDir = scratch.Sub($"o-{variant}-{table}");
                Directory.CreateDirectory(outDir);
                string work = scratch.Sub($"w-{variant}-{table}");
                Directory.CreateDirectory(work);
                string target = Path.Combine(outDir, "x.sesa");
                SesaBuilder.Build(IIndexInput.FromFasta(fa, fastaOptions), target, Options() with { WorkDirectory = work });
                byte[] container = IngestBuild.ReadAll(target);
                IngestBuild.AssertRuling8(reference.Container, container, table, $"{name} {variant} table {table}");
                if (table) Assert.That(IngestBuild.RecordsOf(container).Count, Is.EqualTo(variant is "blank" or "nrec" ? 4 : 3), $"{variant}: the records");
                Directory.Delete(outDir, true);
            }
        }
    }

    [Test]
    public void TheContainerOfTheFasta_IsTheContainerOfTheText_At10To6_EveryVariant() => Identity("dna_1m", "fa60,fa70,fa80,lower,crlf,blank,nrec", []);

    [Test]
    public void TheContainerOfTheFasta_IsTheContainerOfTheText_At10To7_Fa60_LowerCase_AndCrlf() => Identity("dna_10m", "fa60,lower,crlf", ["fa60"]);

    [Test]
    public void TheContainerOfTheFasta_IsTheContainerOfTheText_At10To7_OfTheRepeatText() => Identity("rep_10m", "fa60", []);

    [Test]
    public void TheContainerOfAStreamOfTheFasta_IsTheContainerOfTheFile_At10To6_AndOfAGZipStream()
    {
        string dir = BenchDir;
        Generate(dir, "dna_1m", "fa60");
        string fa = Path.Combine(dir, "data", "dna_1m.fa60.fa");
        using var scratch = new TempDir();
        string work = scratch.Sub("work");
        Directory.CreateDirectory(work);
        string a = scratch.Sub("a"), b = scratch.Sub("b"), c = scratch.Sub("c");
        foreach (string d in new[] { a, b, c }) Directory.CreateDirectory(d);
        SesaBuilder.Build(IIndexInput.FromFasta(fa), Path.Combine(a, "x.sesa"), Options() with { WorkDirectory = work });
        SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(File.ReadAllBytes(fa), 4093), new FastaOptions()), Path.Combine(b, "x.sesa"), Options() with { WorkDirectory = work });
        var gz = new MemoryStream();
        using (var z = new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionLevel.Fastest, leaveOpen: true)) z.Write(File.ReadAllBytes(fa));
        gz.Position = 0;
        using (var inflate = new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionMode.Decompress)) SesaBuilder.Build(IIndexInput.FromStream(inflate, new FastaOptions()), Path.Combine(c, "x.sesa"), Options() with { WorkDirectory = work });
        byte[] file = IngestBuild.ReadAll(Path.Combine(a, "x.sesa"));
        Assert.That(IngestBuild.ReadAll(Path.Combine(b, "x.sesa")), Is.EqualTo(file), "a stream in pieces of 4,093 bytes");
        Assert.That(IngestBuild.ReadAll(Path.Combine(c, "x.sesa")), Is.EqualTo(file), "a GZipStream");
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "no spool is left");
    }
}
