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
/// The options of <see cref="EsaIndexBuilder.Build"/>. Every property has a default that is right for a build on a machine of four cores; none of them changes the container that is built, except <see cref="IncludePsi"/>, <see cref="IncludeRmq"/>, <see cref="IncludeDocArray"/>, <see cref="IncludeDocCount"/>, <see cref="IncludeDocBits"/> and <see cref="ChildCodec"/>,
/// which say what the container holds (the same input and the same three give the same bytes whatever the threads, the resume or the scratch directory).
/// </summary>
public sealed record EsaBuildOptions
{
    /// <summary>
    /// The upper bound of the worker threads of the phases that sort and scan in parallel (PH1 to PH4); the calling thread is one of them. At least 1; the default is 4. <b>It is an upper bound, not a promise.</b> The memory of the build is the invariant (RssAnon at most 320 MB at every length)
    /// and the number of threads is a performance parameter: the builder uses, in every parallel phase, the smaller of this value and the number of workers that the memory bound of the phase allows. A worker of the sort phases holds buffers of 24 bytes per record of a bucket out of an arena of
    /// 160 MiB per phase, which at the default sizes is 24 MiB, so that six workers is the most that PH1 and PH2 / PH3 run at the default sizes, however large the value (PH4 runs two, whatever the value above 2; the later phases and the checksums run on the calling thread). The value is not capped otherwise
    /// and no value but one below 1 is refused; a value larger than the machine's cores is no faster. <see cref="EsaBuildResult.ThreadsUsed"/> says how many workers ran in parallel in the busiest phase of the build (what the stages started: neither this value nor the figure of the rule). The container is the same bytes whatever the value.
    /// </summary>
    public int Threads { get; init; } = 4;

    /// <summary>
    /// The default (false): a build that fails or is cancelled removes everything it made. True: the build records what each completed phase wrote (the state file in the scratch directory of the target, <c>&lt;target&gt;.tmp.d</c> beside the target or, with <see cref="ScratchDirectory"/>, in it; every output forced
    /// to storage before its phase is marked, which costs a little time), and a build that fails or is cancelled <b>keeps</b> its temporary container and that state, so that the next call with <c>Resume</c> true and the same input, options and scratch directory continues after the last phase that is on the disk
    /// instead of starting again; a state that does not match (another input, another options value, damage) is discarded and the build starts clean, and a build with another <see cref="ScratchDirectory"/> finds no state at all. The container is the same bytes either way. Not combined with <see cref="IncludeRmq"/> nor with a stream
    /// input (a stream cannot be read again).
    /// <para><b>A cancelled build keeps its state like a failed one</b>: a resumable build that is cancelled at the end of a time slice is a feature, and a process that is killed leaves its state anyway. <b>To discard</b> what a failed or cancelled resumable build left, build the same target (and, with a scratch directory, the same
    /// one) <b>without</b> <c>Resume</c>: that build removes the temporary container and the scratch of the target before it begins and leaves nothing of the old build behind; or delete <c>&lt;target&gt;.tmp</c> and the scratch directory of the target (<c>&lt;target&gt;.tmp.d</c> or <c>&lt;scratch&gt;/&lt;target file name&gt;.tmp.d</c>) by hand.
    /// A build with another scratch directory leaves the leftovers of the old one alone: they are the caller's.</para>
    /// </summary>
    public bool Resume { get; init; }

    /// <summary>
    /// The default (true): the container is forced to storage (fsync) after its header is written and again after the magic that makes it a container, before it is renamed over the target, so that a power failure leaves the old target or a complete new one, never a
    /// truncated one (the atomic publication of ADR-003 section 6). False is for tests and scratch targets that nobody needs after a crash: the build is a little faster and the rename may reach the disk before the data does, so that after a power failure the target
    /// can be a container whose pages were never written. A build that fails or is cancelled is not affected.
    /// </summary>
    public bool Fsync { get; init; } = true;

    /// <summary>
    /// The directory of ALL the scratch of the build (null, the default: beside the target). With it set, the copy of a stream input and the record table of a FASTA input (<c>&lt;scratch&gt;/&lt;target file name&gt;.tmp.in</c>), the scratch of the phases that sort and scan (about 12 bytes per letter at the peak) and, with
    /// <see cref="Resume"/>, the state of the build (<c>&lt;scratch&gt;/&lt;target file name&gt;.tmp.d</c>) are in it; only the temporary container <c>&lt;target&gt;.tmp</c> stays beside the target, because the rename that publishes the container is atomic inside one file system. A caller with a fast local disk for the scratch and a
    /// durable or network disk for the container says so with this. A stream input needs it. The directory must exist and be writable; it needs room for the scratch (12 bytes per letter, and for a stream the text itself), and the free space is checked per volume before the long phases begin: the volume of the container for the
    /// container, the volume of the scratch directory for the scratch, or one sum when they are one volume. It is shared: two builds may use it when their targets have different file names, two targets of one file name in two directories are not built at the same time (the second is refused by the name of the scratch directory),
    /// and a build removes only the names of its own target from it. The container is the same bytes with and without it. With <see cref="Resume"/> the state is in it: a later build finds it only with the same target and the same scratch directory.
    /// </summary>
    public string? ScratchDirectory { get; init; }

    /// <summary>The default (true): the container holds the PSI array (the optional section kind 12: four bytes per letter in the file, a scratch BWT of one byte per letter while it is built, about a fifth of the build time), which lets a reader serve suffix links and navigation without building the inverse suffix array. False: no PSI section.</summary>
    public bool IncludePsi { get; init; } = true;

    /// <summary>The default (false): no RMQ section. True: the container holds the pyramid of the LCP array (the optional section kind 9, about 0.13 bytes per letter) so that a reader serves <c>Parent</c>, <c>Lcp</c>, <c>Lca</c> and the suffix link without building it. Not combined with <see cref="Resume"/>.</summary>
    public bool IncludeRmq { get; init; }

    /// <summary>The default (false): no <c>DOCARRAY</c> section. True: the container of a <i>separated collection</i> (a FASTA input with <see cref="FastaOptions.Separator"/>) holds the document of the suffix at every rank, <c>ceil(log2 r)</c> bits a rank (work package S3.8), written by the build before it publishes the container, so that <see cref="CollectionIndex.ListDocuments"/> reads a slice of it. A legacy input (no separator) and <see cref="Resume"/> are refused by name; the container is the same bytes that <see cref="EsaDerivedSections.AddDocArraySection"/> gives a finished container.</summary>
    public bool IncludeDocArray { get; init; }

    /// <summary>The default (false): no <c>DOCCOUNT</c> section. True: the container of a separated collection holds the number of distinct documents of every lcp-interval (<c>ceil(log2 (r + 1))</c> bits a rank), so that <see cref="CollectionIndex.CountDocuments"/> reads it in place and runs no pass. A collection with more documents than <see cref="EsaDerivedSections.MaxDocCountBuildDocuments"/> allows, a legacy input and <see cref="Resume"/> are refused by name, before the container is created.</summary>
    public bool IncludeDocCount { get; init; }

    /// <summary>The default (false): no <c>DOCBITS</c> section. True: the container of a separated collection holds the rank bit vector of the starts of the documents (0.133 bytes a letter), so that <see cref="DocumentMap.DocumentOf(long)"/> is one rank instead of a binary search. A legacy input and <see cref="Resume"/> are refused by name.</summary>
    public bool IncludeDocBits { get; init; }

    /// <summary>The codec of the child table; null (the default) takes <see cref="EsaChildCodec.Tagged"/> up to 2^30 - 1 letters and <see cref="EsaChildCodec.Packed"/> above. <see cref="EsaChildCodec.Tagged"/> for a longer text is refused (<see cref="NotSupportedException"/>).</summary>
    public EsaChildCodec? ChildCodec { get; init; }
}
