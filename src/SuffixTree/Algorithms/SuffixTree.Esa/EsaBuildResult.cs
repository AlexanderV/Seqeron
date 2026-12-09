namespace SuffixTree.Esa;

/// <summary>
/// The wall-clock seconds of the phases of one build (see <see cref="EsaBuildPhase"/> for what each phase is). The phases of a build that resumes and found a phase done report the time that it spent verifying it, not the time of the original run. A phase that was not run (PSI or RMQ off) is 0.
/// <see cref="Total"/> is the time of the whole build from the moment the lock was taken to the publication; it is a little more than the sum of the phases (the pre-flight of the disk space, the cleanup, the sampling of the memory).
/// </summary>
public sealed class EsaBuildSeconds
{
    internal EsaBuildSeconds(double scan, double create, double pack, double sampleRanks, double suffixArray, double lcpChild, double bwt, double psi, double rmq, double checksums, double seal, double total)
    {
        Scan = scan;
        Create = create;
        Pack = pack;
        SampleRanks = sampleRanks;
        SuffixArray = suffixArray;
        LcpChild = lcpChild;
        Bwt = bwt;
        Psi = psi;
        Rmq = rmq;
        Checksums = checksums;
        Seal = seal;
        Total = total;
    }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Scan"/>.</summary>
    public double Scan { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Create"/>.</summary>
    public double Create { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Pack"/>.</summary>
    public double Pack { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.SampleRanks"/>.</summary>
    public double SampleRanks { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.SuffixArray"/>.</summary>
    public double SuffixArray { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.LcpChild"/>.</summary>
    public double LcpChild { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Bwt"/>.</summary>
    public double Bwt { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Psi"/>.</summary>
    public double Psi { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Rmq"/>.</summary>
    public double Rmq { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Checksums"/>.</summary>
    public double Checksums { get; }

    /// <summary>Seconds of <see cref="EsaBuildPhase.Seal"/>.</summary>
    public double Seal { get; }

    /// <summary>Seconds of the whole build, from the lock to the publication.</summary>
    public double Total { get; }
}

/// <summary>What a finished <see cref="EsaIndexBuilder.Build"/> reports: the container that it published and what the build cost. Read-only data; it holds nothing that needs to be disposed.</summary>
public sealed class EsaBuildResult
{
    internal EsaBuildResult(string targetPath, long textLength, int alphabetSize, long containerBytes, int formatMinor, bool resumed, IReadOnlyList<string> resumedStages, long recordCount, long nodeCount, long longestRepeatLength, bool includesPsi, bool includesRmq, EsaBuildSeconds seconds, double? rssAnonPeakMb, long scratchPeakBytes, int threadsUsed)
    {
        TargetPath = targetPath;
        TextLength = textLength;
        AlphabetSize = alphabetSize;
        ContainerBytes = containerBytes;
        FormatMinor = formatMinor;
        Resumed = resumed;
        ResumedStages = resumedStages;
        RecordCount = recordCount;
        NodeCount = nodeCount;
        LongestRepeatLength = longestRepeatLength;
        IncludesPsi = includesPsi;
        IncludesRmq = includesRmq;
        Seconds = seconds;
        RssAnonPeakMb = rssAnonPeakMb;
        ScratchPeakBytes = scratchPeakBytes;
        ThreadsUsed = threadsUsed;
    }

    /// <summary>The full path of the container that was published.</summary>
    public string TargetPath { get; }

    /// <summary>The number of letters of the text that was indexed (after the FASTA reader took the headers and line ends away).</summary>
    public long TextLength { get; }

    /// <summary>The number of distinct letters of the text.</summary>
    public int AlphabetSize { get; }

    /// <summary>The size of the container file in bytes.</summary>
    public long ContainerBytes { get; }

    /// <summary>The minor version of the container format: 0, or 1 when the container holds a record table (a FASTA input with <see cref="FastaOptions.RecordTable"/>); every reader of format 1 opens both.</summary>
    public int FormatMinor { get; }

    /// <summary>True when this build continued an earlier build of the same target (<see cref="EsaBuildOptions.Resume"/>) and did not run at least its first phase again.</summary>
    public bool Resumed { get; }

    /// <summary>The stages of the earlier build that were found complete and were not run again (empty when <see cref="Resumed"/> is false).</summary>
    public IReadOnlyList<string> ResumedStages { get; }

    /// <summary>The number of records of the record table of the container (0 when it has none).</summary>
    public long RecordCount { get; }

    /// <summary>The number of nodes of the suffix tree that the container represents (the leaves, the internal nodes and the root).</summary>
    public long NodeCount { get; }

    /// <summary>The length of the longest repeated substring of the text (0 when no substring occurs twice).</summary>
    public long LongestRepeatLength { get; }

    /// <summary>The container holds the PSI section.</summary>
    public bool IncludesPsi { get; }

    /// <summary>The container holds the RMQ section.</summary>
    public bool IncludesRmq { get; }

    /// <summary>The seconds of every phase.</summary>
    public EsaBuildSeconds Seconds { get; }

    /// <summary>The peak of the anonymous resident memory of the whole process during the build, in MB (10^6 bytes), or null where the platform does not tell (it reads <c>/proc</c>). The builder keeps it below 320 MB with four threads at every length; the figure includes everything else that the process holds.</summary>
    public double? RssAnonPeakMb { get; }

    /// <summary>The peak of the scratch files that the build had on the disk at one time, in bytes (about 12 per letter for the phases that sort; the spool of a stream input is part of it).</summary>
    public long ScratchPeakBytes { get; }

    /// <summary>
    /// The largest number of workers that ran in parallel in any phase of THIS build (the calling thread is one of them): what the stages started, not what the rule allowed and not the value that <see cref="EsaBuildOptions.Threads"/> asked for (the builder uses the smaller of that value
    /// and what the memory bound of a phase allows, and a phase with few buckets starts fewer still). A stage that a resumed build finds done starts none, so a build whose parallel phases were all found done reports 1, the calling thread.
    /// </summary>
    public int ThreadsUsed { get; }
}
