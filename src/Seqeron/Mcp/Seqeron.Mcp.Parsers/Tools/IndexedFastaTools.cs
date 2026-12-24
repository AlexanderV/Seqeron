using System.ComponentModel;
using System.Globalization;
using System.Text;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Workspace;

namespace Seqeron.Mcp.Parsers.Tools;

// IO-FAIDX-001: indexed FASTA / FASTQ random access over workspace file handles (MCP-WORKSPACE-001).
// Research-grade, alpha, not for clinical or diagnostic use.
public partial class ParsersTools
{
    private const string FaidxToolVersion = "1.0.0";
    private const string FaiSuffix = ".fai";
    private const string GziSuffix = ".gzi";
    private const int DefaultMaxFaiEntries = 100;
    private const int MaxFaiEntriesLimit = 10_000;

    // Same bounds as workspace_read_text: they keep bulk data out of the model context.
    private const int DefaultMaxRegionBases = WorkspaceTools.DefaultMaxReadBytes;
    private const int MaxRegionBasesLimit = WorkspaceTools.MaxReadBytesLimit;

    [McpServerTool(Name = "fasta_build_index", Title = "FASTA — Build .fai Index", ReadOnly = false)]
    [Description("Index a FASTA or FASTQ file of the workspace (plain or BGZF-compressed by bgzip, not plain gzip) like 'samtools faidx' and write the .fai file, plus the .gzi block index of a BGZF file, into the workspace. Returns the handles and the index entries (at most maxEntries). Refuses to replace an existing file unless overwrite is true. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static FastaIndexResult FastaBuildIndex(
        WorkspaceContext workspace,
        [Description("Workspace handle (root-relative path, '/' separators) of the FASTA or FASTQ file, plain or BGZF-compressed")] string fastaHandle,
        [Description("Workspace handle of the .fai file to write; must end in '.fai' (default: fastaHandle + '.fai')")] string? faiHandle = null,
        [Description("Replace the .fai and .gzi files if they exist (default: false)")] bool overwrite = false,
        [Description("Largest number of index entries to list in the result, 0 to 10000 (default: 100); the .fai file always holds all of them")] int maxEntries = DefaultMaxFaiEntries,
        [Description("BGZF input only: workspace handle of the .gzi file to write; must end in '.gzi' (default: fastaHandle + '.gzi')")] string? gziHandle = null)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        ArgumentException.ThrowIfNullOrEmpty(fastaHandle);
        if (maxEntries is < 0 or > MaxFaiEntriesLimit)
            throw new ArgumentException($"maxEntries must be between 0 and {MaxFaiEntriesLimit}.", nameof(maxEntries));
        string target = faiHandle ?? fastaHandle + FaiSuffix;
        if (!target.EndsWith(FaiSuffix, StringComparison.Ordinal) || string.Equals(target, fastaHandle, StringComparison.Ordinal))
            throw new ArgumentException($"faiHandle must end in '{FaiSuffix}' and differ from fastaHandle.", nameof(faiHandle));
        string gziTarget = gziHandle ?? fastaHandle + GziSuffix;
        if (!gziTarget.EndsWith(GziSuffix, StringComparison.Ordinal) || string.Equals(gziTarget, fastaHandle, StringComparison.Ordinal))
            throw new ArgumentException($"gziHandle must end in '{GziSuffix}' and differ from fastaHandle.", nameof(gziHandle));

        return RecordCall(workspace, "fasta_build_index", call =>
        {
            FileHandle fasta = call.Input(fastaHandle);
            call.Param("faiHandle", target)
                .Param("gziHandle", gziTarget)
                .Param("overwrite", overwrite ? "true" : "false")
                .Param("maxEntries", maxEntries.ToString(CultureInfo.InvariantCulture));

            bool compressed = IsGzip(workspace, fastaHandle);
            IReadOnlyList<FaiEntry> index;
            using (Stream stream = workspace.Root.OpenRead(fastaHandle))
                index = IndexedFasta.BuildIndex(stream);

            // A link could make a target name address the FASTA itself; never overwrite the input. An existing .gzi is
            // refused before the .fai is written, so a failed call leaves nothing behind.
            foreach (string output in compressed ? new[] { target, gziTarget } : [target])
            {
                if (FindFile(workspace, output) is not { } existing)
                    continue;
                if (overwrite && existing.Sha256 == fasta.Sha256)
                    throw new ArgumentException($"'{output}' addresses a file with the content of the FASTA file.");
                if (!overwrite && output == gziTarget)
                    throw new WorkspaceException(WorkspaceError.AlreadyExists, $"'{output}' already exists.");
            }

            byte[] text = new UTF8Encoding(encoderShouldEmitUTF8Identifier: false).GetBytes(IndexedFasta.WriteFai(index));
            FileHandle fai = workspace.Root.Write(target, text, overwrite);
            call.Output(fai.Path);

            FileHandle? gzi = null;
            if (compressed)
            {
                using var bytes = new MemoryStream();
                using (Stream stream = workspace.Root.OpenRead(fastaHandle))
                    GziIndex.Build(stream).Write(bytes);
                gzi = workspace.Root.Write(gziTarget, bytes.ToArray(), overwrite);
                call.Output(gzi.Value.Path);
            }

            return new FastaIndexResult(
                fasta,
                fai,
                index[0].QualOffset is null ? "fasta" : "fastq",
                index.Count,
                index.Sum(e => e.Length),
                index.Take(maxEntries).ToList(),
                index.Count > maxEntries,
                gzi);
        });
    }

    [McpServerTool(Name = "fasta_fetch_region", Title = "FASTA — Fetch Region", ReadOnly = true)]
    [Description("Fetch a region of a FASTA or FASTQ file of the workspace (plain or BGZF-compressed) like 'samtools faidx' (1-based, inclusive: name, name:start-end, name:start-, name:-end, {name}:start-end), optionally reverse complemented. Uses the .fai (and for BGZF the .gzi) file if present, otherwise indexes in memory without writing. A region past the end is truncated; one starting past the end is empty. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static FastaRegionResult FastaFetchRegion(
        WorkspaceContext workspace,
        [Description("Workspace handle (root-relative path, '/' separators) of the FASTA or FASTQ file, plain or BGZF-compressed")] string fastaHandle,
        [Description("samtools region string, e.g. 'chr1:1001-2000'; coordinates 1-based and inclusive")] string region,
        [Description("Return the reverse complement, as 'samtools faidx -i' (default: false)")] bool reverseComplement = false,
        [Description("Workspace handle of the .fai file (default: fastaHandle + '.fai' if it exists, else the index is built in memory)")] string? faiHandle = null,
        [Description("Largest number of bases to return, 1 to 1048576 (default: 65536)")] int maxBases = DefaultMaxRegionBases,
        [Description("BGZF input only: workspace handle of the .gzi file (default: fastaHandle + '.gzi' if it exists, else built in memory)")] string? gziHandle = null)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        ArgumentException.ThrowIfNullOrEmpty(fastaHandle);
        ArgumentException.ThrowIfNullOrEmpty(region);
        if (maxBases is < 1 or > MaxRegionBasesLimit)
            throw new ArgumentException($"maxBases must be between 1 and {MaxRegionBasesLimit}.", nameof(maxBases));

        return RecordCall(workspace, "fasta_fetch_region", call =>
        {
            call.Input(fastaHandle);
            call.Param("region", region)
                .Param("reverseComplement", reverseComplement ? "true" : "false")
                .Param("maxBases", maxBases.ToString(CultureInfo.InvariantCulture));

            string? indexHandle = faiHandle
                ?? (FindFile(workspace, fastaHandle + FaiSuffix) is null ? null : fastaHandle + FaiSuffix);

            string? blockIndexHandle = gziHandle
                ?? (IsGzip(workspace, fastaHandle) && FindFile(workspace, fastaHandle + GziSuffix) is not null
                    ? fastaHandle + GziSuffix
                    : null);

            using Stream stream = workspace.Root.OpenRead(fastaHandle);
            IReadOnlyList<FaiEntry> index;
            if (indexHandle is null)
            {
                index = IndexedFasta.BuildIndex(stream);
            }
            else
            {
                call.Input(indexHandle);
                using var reader = new StreamReader(workspace.Root.OpenRead(indexHandle), Encoding.UTF8);
                index = IndexedFasta.ReadFai(reader);
            }

            GziIndex? gzi = null;
            if (blockIndexHandle is not null)
            {
                call.Input(blockIndexHandle);
                using Stream bytes = workspace.Root.OpenRead(blockIndexHandle);
                gzi = GziIndex.Read(bytes);
            }

            // Without a .gzi the constructor builds the block offsets; plain gzip is refused there.
            string sequence = new IndexedFasta(stream, index, gzi).Fetch(region, reverseComplement);
            bool truncated = sequence.Length > maxBases;
            return new FastaRegionResult(
                region,
                truncated ? sequence[..maxBases] : sequence,
                sequence.Length,
                truncated,
                reverseComplement,
                indexHandle,
                blockIndexHandle);
        });
    }

    private static bool IsGzip(WorkspaceContext workspace, string handle)
    {
        using Stream stream = workspace.Root.OpenRead(handle);
        return stream.ReadByte() == 0x1f && stream.ReadByte() == 0x8b;
    }

    private static FileHandle? FindFile(WorkspaceContext workspace, string handle)
    {
        try
        {
            return workspace.Root.Describe(handle);
        }
        catch (WorkspaceException e) when (e.Error == WorkspaceError.NotFound)
        {
            return null;
        }
    }

    // One provenance record per call. An unknown sequence name, an index that does not fit its file or a file that
    // cannot be indexed is an input error of the caller, so it is reported as ArgumentException (whose message reaches the MCP client).
    private static T RecordCall<T>(WorkspaceContext workspace, string tool, Func<ToolCallScope, T> body)
    {
        using ToolCallScope call = workspace.BeginCall(tool, FaidxToolVersion);
        try
        {
            T result = body(call);
            call.Complete();
            return result;
        }
        catch (Exception e)
        {
            call.Fail(e);
            if (e is KeyNotFoundException or InvalidDataException or FormatException)
                throw new ArgumentException(e.Message, e);
            throw;
        }
    }
}

public record FastaIndexResult(
    FileHandle Fasta,
    FileHandle Fai,
    string Format,
    int SequenceCount,
    long TotalLength,
    IReadOnlyList<FaiEntry> Entries,
    bool EntriesTruncated,
    FileHandle? Gzi = null);

public record FastaRegionResult(
    string Region,
    string Sequence,
    int Length,
    bool Truncated,
    bool ReverseComplement,
    string? IndexHandle,
    string? GziHandle = null);
