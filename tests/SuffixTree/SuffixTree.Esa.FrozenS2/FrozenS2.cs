// The facade of the frozen copy of the S2 head (commit ff6d7a1e7) that the tests of work package S3.6 call through an extern alias. It is the only file of this project that is not
// a file of that commit: it uses nothing but the public API of the frozen assembly (SuffixIndexFactory, EsaIndexBuilder, IIndexInput, FastaOptions) and returns plain values, so that no type
// of the frozen assembly crosses into the tests (the two assemblies have the same public type names).
using System.Globalization;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.FrozenS2;

/// <summary>What the frozen reader and builder of the S2 head (ff6d7a1e7) do with a container or an input.</summary>
public static class FrozenS2Reader
{
    /// <summary>The validation levels, as numbers: 0 Header, 1 Sections, 2 Structure.</summary>
    private static EsaOpenOptions Options(int level) => new() { Validation = (EsaValidationLevel)level };

    /// <summary>
    /// Opens the container with the frozen reader at the level (0 Header, 1 Sections, 2 Structure), asks for the number of occurrences of each pattern and disposes of it. Returns the text length and the counts.
    /// Throws what the frozen reader throws.
    /// </summary>
    public static (long TextLength, long[] Counts) Open(string path, int level, params string[] patterns)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, Options(level));
        var counts = new long[patterns.Length];
        for (int i = 0; i < patterns.Length; i++) counts[i] = tree.LongCount(patterns[i]);
        return (((ISuffixIndex)tree).TextLength, counts);
    }

    /// <summary>Opens a v6 or SESA file through the frozen <c>SuffixIndexFactory.Open</c> (the 32-bit entry) and returns the length of the text.</summary>
    public static long OpenAny(string path, int level)
    {
        ISuffixTree tree = SuffixIndexFactory.Open(path, Options(level));
        try
        {
            return tree.Text.Length;
        }
        finally
        {
            (tree as IDisposable)?.Dispose();
        }
    }

    /// <summary>The version word of a container, "major.minor", read from its first page.</summary>
    public static string Version(string path)
    {
        Span<byte> head = stackalloc byte[12];
        using FileStream f = File.OpenRead(path);
        f.ReadExactly(head);
        return string.Create(CultureInfo.InvariantCulture, $"{head[8] | (head[9] << 8)}.{head[10] | (head[11] << 8)}");
    }

    /// <summary>
    /// Builds the container of a FASTA file with the S2 builder (the options of the S2 head: case fold, N policy, records, record table), 1 thread unless told, PSI on or off, in <paramref name="scratch"/>.
    /// </summary>
    public static void BuildFasta(string fastaPath, string target, string scratch, bool caseFold, bool rejectN, bool firstOnly, bool recordTable, bool psi, int threads = 1)
    {
        var fasta = new FastaOptions
        {
            CaseFold = caseFold,
            NPolicy = rejectN ? FastaNPolicy.Reject : FastaNPolicy.Keep,
            Records = firstOnly ? FastaRecords.First : FastaRecords.Concatenate,
            RecordTable = recordTable,
        };
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(fastaPath, fasta), target, new EsaBuildOptions { Threads = threads, IncludePsi = psi, ScratchDirectory = scratch });
    }

    /// <summary>Builds the container of a text file (one letter per byte) with the S2 builder.</summary>
    public static void BuildText(string textPath, string target, string scratch, bool psi, int threads = 1) =>
        _ = EsaIndexBuilder.Build(IIndexInput.FromTextFile(textPath), target, new EsaBuildOptions { Threads = threads, IncludePsi = psi, ScratchDirectory = scratch });
}
