using System.Globalization;

namespace SuffixTree.Esa.External;

/// <summary>
/// Which file a resumable FASTA build read (work package S2.17): the size of the file, the SHA-256 of the bytes that pass 1 read and the options of the ingest, written into <c>state.json</c> (the member <c>input</c>) beside what binds the state to the cleaned text.
/// Only a build of a FASTA file with <see cref="SesaBuildOptions.Resume"/> makes one; the state of a text build has none and is byte for byte what it was.
/// </summary>
/// <param name="Kind">Always <see cref="FastaKind"/>.</param>
/// <param name="Bytes">The size of the file when pass 1 opened it.</param>
/// <param name="Sha256">Lower-case hex SHA-256 of the bytes that pass 1 read (the whole file, except that <see cref="FastaRecords.First"/> stops after the block in which the first record ends: the rest is not read, as that option says).</param>
/// <param name="Ingest">The options of the ingest, <c>case_fold=1;n_policy=keep;records=concatenate;record_table=1</c> (see <see cref="IngestOf"/>).</param>
internal sealed record SesaInputBinding(string Kind, long Bytes, string Sha256, string Ingest)
{
    /// <summary>The kind of a FASTA file.</summary>
    internal const string FastaKind = "fasta";

    /// <summary>The options of the ingest as the state writes them: <c>case_fold=1;n_policy=keep;records=concatenate;record_table=1</c>.</summary>
    internal static string IngestOf(FastaOptions options) => string.Create(CultureInfo.InvariantCulture,
        $"case_fold={(options.CaseFold ? 1 : 0)};n_policy={(options.NPolicy == FastaNPolicy.Reject ? "reject" : "keep")};records={(options.Records == FastaRecords.First ? "first" : "concatenate")};record_table={(options.RecordTable ? 1 : 0)}{(options.Separator is { } separator ? $";separator={(int)separator}" : string.Empty)}");

    /// <summary>The name that each option has on the command line of the Bench and in the messages (the key of <see cref="Ingest"/> to the option).</summary>
    private static string OptionName(string key) => key switch
    {
        "case_fold" => "--no-case-fold",
        "n_policy" => "--n-policy",
        "records" => "--records",
        "record_table" => "--no-record-table",
        "separator" => "--separator",
        _ => key,
    };

    private static Dictionary<string, string> Options(string ingest) => ingest.Split(';').Select(p => p.Split('=', 2)).Where(p => p.Length == 2).ToDictionary(p => p[0], p => p[1], StringComparer.Ordinal);

    /// <summary>
    /// What differs between this binding (the one that the interrupted build recorded) and <paramref name="now"/> (this run's), in words, or null when they are the same. The options of the ingest are looked at first, because an option is the cause when a hash or a size follows from it
    /// (<see cref="FastaRecords.First"/> reads a prefix), then the size of the file, then the SHA-256 of what pass 1 read.
    /// </summary>
    internal string? FirstDifference(SesaInputBinding now)
    {
        if (Kind != now.Kind) return $"the state is of a {Kind} input, this input is {now.Kind}";
        if (!string.Equals(Ingest, now.Ingest, StringComparison.Ordinal))
        {
            Dictionary<string, string> before = Options(Ingest), after = Options(now.Ingest);
            foreach (string key in before.Keys.Union(after.Keys).OrderBy(k => k, StringComparer.Ordinal))
            {
                string had = before.GetValueOrDefault(key, "(none)"), has = after.GetValueOrDefault(key, "(none)");
                if (had != has) return $"the option {OptionName(key)} differs: the build that left the state had {key}={had}, this build has {key}={has}";
            }
            return $"the options of the ingest differ (the state: {Ingest}; this build: {now.Ingest})";
        }
        if (Bytes != now.Bytes) return $"its size differs: the file has {now.Bytes} bytes, the file that the build read had {Bytes} bytes";
        if (!string.Equals(Sha256, now.Sha256, StringComparison.Ordinal)) return $"its content differs: the SHA-256 of the bytes that the first pass read is {now.Sha256[..16]}..., the build that left the state read {Sha256[..16]}... (the file has the same number of bytes)";
        return null;
    }
}

/// <summary>
/// A resumable build with <see cref="SesaBuildOptions.RefuseOtherInput"/> found an intact state that is not of this FASTA file with these options (work package S2.17). Thrown before anything is deleted, created or written: the temporary container and the scratch
/// of the earlier build are as they were. The message names the file, the field that differs and the way out.
/// </summary>
internal sealed class SesaResumeRefusedException : InvalidOperationException
{
    internal SesaResumeRefusedException()
    {
    }

    internal SesaResumeRefusedException(string message)
        : base(message)
    {
    }

    internal SesaResumeRefusedException(string message, Exception innerException)
        : base(message, innerException)
    {
    }
}
