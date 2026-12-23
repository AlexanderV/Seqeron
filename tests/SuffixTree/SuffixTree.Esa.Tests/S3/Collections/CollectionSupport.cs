using System.Buffers.Binary;
using System.Diagnostics;
using System.Globalization;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>What the tests of work package S3.6 share: collections as FASTA, the containers that the head builds from them, the layout that the oracle gives, the paths of the analysis scripts and a Python runner.</summary>
internal static class CollectionSupport
{
    /// <summary>The separator letter of the tests unless a test says otherwise.</summary>
    internal const char Sep = '#';

    /// <summary>The kind of the section that this package adds.</summary>
    internal const int KindCollection = 16;

    /// <summary>The documents as a FASTA file: one record per document (<c>d0</c>, <c>d1</c>, ... unless names are given), <paramref name="width"/> letters per line, an empty document is a header and no line.</summary>
    internal static byte[] Fasta(IReadOnlyList<string> docs, int width = 60, bool crlf = false, IReadOnlyList<string>? names = null)
    {
        string eol = crlf ? "\r\n" : "\n";
        var sb = new StringBuilder();
        for (int k = 0; k < docs.Count; k++)
        {
            sb.Append('>').Append(names is null ? "d" + k.ToString(CultureInfo.InvariantCulture) : names[k]).Append(eol);
            for (int at = 0; at < docs[k].Length; at += width) sb.Append(docs[k], at, Math.Min(width, docs[k].Length - at)).Append(eol);
        }

        return Encoding.UTF8.GetBytes(sb.ToString()); // the letters are ASCII; a name may be any text
    }

    /// <summary>The options of the FASTA ingest with a separator (null: none), the record table on unless told.</summary>
    internal static FastaOptions Options(char? separator, bool table = true, FastaRecords records = FastaRecords.Concatenate, bool fold = true) =>
        new() { Separator = separator, RecordTable = table, Records = records, CaseFold = fold };

    /// <summary>Builds the container of the documents with the internal builder and the tiny parameters of the tests (rotating with <paramref name="v"/>).</summary>
    internal static IngestBuild.Built Build(TempDir dir, IReadOnlyList<string> docs, char? separator = Sep, bool table = true, bool psi = true, int v = 3, int width = 60, string tag = "", bool crlf = false, IReadOnlyList<string>? names = null) =>
        IngestBuild.FromFasta(dir, Fasta(docs, width, crlf, names), Options(separator, table), SesaRun.Tiny(v, 1, psi), tag);

    /// <summary>Opens a container with the product reader.</summary>
    internal static EsaSuffixTree Open(string path, EsaValidationLevel level = EsaValidationLevel.Structure) =>
        SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = level });

    /// <summary>Runs the FASTA reader over the bytes in pieces and lets its error through (the test looks at the exception).</summary>
    internal static void ParseOrThrow(byte[] file, FastaOptions options, int piece)
    {
        var reader = new FastaReader(options, new CountingSink());
        for (int at = 0; at < file.Length; at += piece)
        {
            if (!reader.Feed(file.AsSpan(at, Math.Min(piece, file.Length - at)))) break;
        }

        reader.Finish();
    }

    /// <summary>The oracle layout of the documents (the separator-free form when <paramref name="separator"/> is null).</summary>
    internal static CollectionLayout Layout(IReadOnlyList<string> docs, char? separator = Sep) => CollectionsByDefinition.Build(docs, separator);

    /// <summary>The directory of the analysis files of the package.</summary>
    internal static string AnalysisDirectory() => Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s36");

    /// <summary>The directory of the independent FASTA oracle.</summary>
    internal static string GenDirectory() => Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "bench", "gen");

    /// <summary>Runs Python 3 in isolated mode on a script with arguments and returns the exit code, the standard output and the standard error; a missing interpreter is a failure, never a skip.</summary>
    internal static (int Exit, string Output, string Error) Python(IEnumerable<string> arguments)
    {
        Exception? last = null;
        foreach (string exe in new[] { "python3", "python" })
        {
            var info = new ProcessStartInfo(exe) { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
            info.ArgumentList.Add("-I");
            foreach (string a in arguments) info.ArgumentList.Add(a);
            try
            {
                using Process p = Process.Start(info)!;
                Task<string> err = p.StandardError.ReadToEndAsync();
                string output = p.StandardOutput.ReadToEnd();
                p.WaitForExit();
                return (p.ExitCode, output, err.Result);
            }
            catch (System.ComponentModel.Win32Exception e)
            {
                last = e;
            }
        }

        throw new InvalidOperationException("Python 3 is needed by this test and was not found (python3, python): a missing input is a failure, never a skip", last);
    }

    /// <summary>The 16 bytes of the payload of the COLLECTION section, built here from the layout of ADR-006 6.1 as registered for S3.6: u16 version, u16 flags, u32 separator letter, u64 documents (little endian).</summary>
    internal static byte[] SectionPayload(char separator, long documents, int version = 1, int flags = 0)
    {
        var b = new byte[16];
        BinaryPrimitives.WriteUInt16LittleEndian(b.AsSpan(0), (ushort)version);
        BinaryPrimitives.WriteUInt16LittleEndian(b.AsSpan(2), (ushort)flags);
        BinaryPrimitives.WriteUInt32LittleEndian(b.AsSpan(4), separator);
        BinaryPrimitives.WriteInt64LittleEndian(b.AsSpan(8), documents);
        return b;
    }

    /// <summary>The documents of a generated collection of a stream (the five families of S3.1 in turn).</summary>
    internal static IEnumerable<string[]> Collections(ulong seed, int count, int maxLength = 60)
    {
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, count, maxLength)) yield return c.Documents;
    }

    /// <summary>Counts the occurrences of a pattern in a text by a scan (the oracle of the answers of a container).</summary>
    internal static long Occurrences(string text, string pattern)
    {
        long n = 0;
        for (int i = text.IndexOf(pattern, StringComparison.Ordinal); i >= 0; i = text.IndexOf(pattern, i + 1, StringComparison.Ordinal)) n++;
        return n;
    }
}
