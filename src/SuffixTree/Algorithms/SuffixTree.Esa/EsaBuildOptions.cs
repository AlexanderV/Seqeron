namespace SuffixTree.Esa;

/// <summary>The codec of the child table (CHILD section) of a container: how the cells that give the children of an interval are stored (ADR-003 section 4, ADR-005 section 3.5). The two codecs hold the same information; a reader opens both.</summary>
public enum EsaChildCodec
{
    /// <summary>The kind of a cell is in its two top bits (the layout of the in-memory tree); a cell holds a rank in 30 bits, so the codec holds texts of up to 2^30 - 1 symbols. A descent reads fewer cache lines with it.</summary>
    Tagged = 0,

    /// <summary>The cell is the raw rank and the kind is told by comparing LCP values; no limit of the length. The builder uses it above 2^30 - 1 symbols.</summary>
    Packed = 1,
}

/// <summary>
/// The options of <see cref="EsaIndexBuilder.Build"/>. Every property has a default that is right for a build on a machine of four cores; none of them changes the container that is built, except <see cref="IncludePsi"/>, <see cref="IncludeRmq"/> and <see cref="ChildCodec"/>,
/// which say what the container holds (the same input and the same three give the same bytes whatever the threads, the resume or the scratch directory).
/// </summary>
public sealed record EsaBuildOptions
{
    /// <summary>The largest value of <see cref="Threads"/>: a thread per core is the useful range, and more than this is taken for a mistake.</summary>
    public const int MaxThreads = 256;

    /// <summary>The worker threads of the phases that sort and scan in parallel (PH1 to PH4); the calling thread is one of them. From 1 to <see cref="MaxThreads"/>; the default is 4. The memory of the build does not grow with it beyond the bound of the builder (RssAnon at most 320 MB at every length with four threads).</summary>
    public int Threads { get; init; } = 4;

    /// <summary>
    /// The default (false): a build that fails or is cancelled removes everything it made. True: the build records what each completed phase wrote (the state file in the scratch directory beside the target, every output forced to storage before its phase is
    /// marked, which costs a little time), and a build that fails or is cancelled <b>keeps</b> its temporary container and that state, so that the next call with <c>Resume</c> true and the same input and options continues after the last phase that is on the disk
    /// instead of starting again; a state that does not match (another input, another options value, damage) is discarded and the build starts clean. The container is the same bytes either way. Not combined with <see cref="IncludeRmq"/> nor with
    /// a stream input (a stream cannot be read again).
    /// </summary>
    public bool Resume { get; init; }

    /// <summary>
    /// The default (true): the container is forced to storage (fsync) after its header is written and again after the magic that makes it a container, before it is renamed over the target, so that a power failure leaves the old target or a complete new one, never a
    /// truncated one (the atomic publication of ADR-003 section 6). False is for tests and scratch targets that nobody needs after a crash: the build is a little faster and the rename may reach the disk before the data does, so that after a power failure the target
    /// can be a container whose pages were never written. A build that fails or is cancelled is not affected.
    /// </summary>
    public bool Fsync { get; init; } = true;

    /// <summary>
    /// The directory of the scratch files of the input (null, the default: beside the target). A stream input is read once into a clean copy there (n bytes, deleted before the next phase begins and on every exit), and the record table of a FASTA input is written there;
    /// a stream input needs it. The directory must exist and be writable. Two builds that run at the same time may share it when their targets have different file names; the scratch of the phases that sort (about 12 bytes per letter at the peak) is made beside the target
    /// as before. The directory should be on a file system with room for the input.
    /// </summary>
    public string? ScratchDirectory { get; init; }

    /// <summary>The default (true): the container holds the PSI array (the optional section kind 12: four bytes per letter in the file, a scratch BWT of one byte per letter while it is built, about a fifth of the build time), which lets a reader serve suffix links and navigation without building the inverse suffix array. False: no PSI section.</summary>
    public bool IncludePsi { get; init; } = true;

    /// <summary>The default (false): no RMQ section. True: the container holds the pyramid of the LCP array (the optional section kind 9, about 0.13 bytes per letter) so that a reader serves <c>Parent</c>, <c>Lcp</c>, <c>Lca</c> and the suffix link without building it. Not combined with <see cref="Resume"/>.</summary>
    public bool IncludeRmq { get; init; }

    /// <summary>The codec of the child table; null (the default) takes <see cref="EsaChildCodec.Tagged"/> up to 2^30 - 1 letters and <see cref="EsaChildCodec.Packed"/> above. <see cref="EsaChildCodec.Tagged"/> for a longer text is refused (<see cref="NotSupportedException"/>).</summary>
    public EsaChildCodec? ChildCodec { get; init; }
}
