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

    /// <summary>The options of the ingest as the state writes them.</summary>
    internal static string IngestOf(FastaOptions options) => throw new NotImplementedException();
}

/// <summary>
/// A resumable build with <see cref="SesaBuildOptions.RefuseOtherInput"/> found an intact state that is not of this FASTA file with these options (work package S2.17). Thrown before anything is deleted, created or written: the temporary container and the scratch
/// of the earlier build are as they were. The message names the file, the field that differs and the way out.
/// </summary>
internal sealed class SesaResumeRefusedException(string message) : Exception(message);
