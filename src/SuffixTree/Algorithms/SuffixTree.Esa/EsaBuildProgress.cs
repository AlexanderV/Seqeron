namespace SuffixTree.Esa;

/// <summary>
/// The phases of a container build, in the order in which <see cref="EsaIndexBuilder.Build"/> goes through them and reports them to its <see cref="IProgress{T}"/> (ADR-004 section 4: the phases PH0 to PH7; ADR-005 section 7.3). A build that resumes
/// (<see cref="EsaBuildOptions.Resume"/>) reports every phase too, also those whose result it found done and does not run again: such a phase begins and ends at once.
/// </summary>
public enum EsaBuildPhase
{
    /// <summary>PH0, pass 1: the input is read, validated and counted (the length, the alphabet, the symbol counts, the SHA-256 of the letters, the record table of a FASTA input); a stream input is copied to the scratch directory here. The fraction is the share of the input that was read, where the input has a known size.</summary>
    Scan = 0,

    /// <summary>The container is created at its final length (the disk space is reserved here: a full disk is an <see cref="System.IO.IOException"/> at this phase).</summary>
    Create = 1,

    /// <summary>PH0, pass 2: the text is packed (b bits per letter), the alphabet, the counts and the record table are written. The fraction is the share of the input that was read, where the input has a known size.</summary>
    Pack = 2,

    /// <summary>PH1: the ranks of the sample of the difference cover (the long phase of the sort that has no share to report: it begins at 0 and ends at 1).</summary>
    SampleRanks = 3,

    /// <summary>PH2 and PH3: the buckets are cut and sorted, the suffix array is written.</summary>
    SuffixArray = 4,

    /// <summary>PH4 and PH5: the LCP array, its overflow list and the child table.</summary>
    LcpChild = 5,

    /// <summary>PH6, first pass: the Burrows-Wheeler transform of the text (scratch). Only with <see cref="EsaBuildOptions.IncludePsi"/>.</summary>
    Bwt = 6,

    /// <summary>PH6, second pass: the PSI array. Only with <see cref="EsaBuildOptions.IncludePsi"/>.</summary>
    Psi = 7,

    /// <summary>The RMQ pyramid over the LCP array. Only with <see cref="EsaBuildOptions.IncludeRmq"/>.</summary>
    Rmq = 8,

    /// <summary>PH7, first part: BUILD_INFO is written and the CRC-32C of every section is computed (one pass over the container).</summary>
    Checksums = 9,

    /// <summary>PH7, second part: the header is written, the container is forced to storage and published (renamed over the target). The last report of a build, <c>(Seal, 1)</c>, is made just before the rename.</summary>
    Seal = 10,
}

/// <summary>
/// One report of <see cref="EsaIndexBuilder.Build"/> to its <see cref="IProgress{T}"/>. The contract: <list type="bullet">
/// <item>Every phase of <see cref="EsaBuildPhase"/> is reported when it begins (<see cref="Fraction"/> 0) and when it ends (<see cref="Fraction"/> 1), in the order of the enumeration; a phase that the build does not run (PSI or RMQ off) is not reported.</item>
/// <item>Inside a phase a report is made where the phase counts its own work, at most four times a second: the two passes over the input (<see cref="EsaBuildPhase.Scan"/>, <see cref="EsaBuildPhase.Pack"/>; for an input of known size). The other phases report their beginning and their end only.</item>
/// <item>The fraction of a phase never decreases; the phases never go back. The last report of a build that succeeds is <c>(<see cref="EsaBuildPhase.Seal"/>, 1)</c>.</item>
/// <item>A report is made on the thread that called <see cref="EsaIndexBuilder.Build"/>, one at a time, and never after <c>Build</c> has returned or thrown: <c>IProgress&lt;T&gt;.Report</c> is called on that thread and has returned before the build goes on. A report that is slow slows the build down.
/// (A <see cref="Progress{T}"/> that was made on a thread with a synchronization context does what it always does: it posts the callback to that context, so that the callback itself may run after <c>Build</c> has returned; an <see cref="IProgress{T}"/> of the caller's own does not.)</item>
/// <item>An exception that the callback throws ends the build: it is rethrown unchanged by <c>Build</c> after the build has cleaned up exactly as for a failure of its own (the temporary files, the scratch directories and the lock are removed, a resumable build keeps what a failed build keeps, an existing container at the target is not touched). A callback that wants to stop the build can throw <see cref="OperationCanceledException"/>.</item>
/// </list>
/// </summary>
/// <param name="Phase">The phase that is running.</param>
/// <param name="Fraction">How much of the phase is done, from 0 to 1.</param>
/// <param name="Elapsed">The time since the call of <see cref="EsaIndexBuilder.Build"/>.</param>
public readonly record struct EsaBuildProgress(EsaBuildPhase Phase, double Fraction, TimeSpan Elapsed);
