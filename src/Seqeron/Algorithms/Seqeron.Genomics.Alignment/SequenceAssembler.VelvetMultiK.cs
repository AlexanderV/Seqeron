namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>Velvet's largest hash length plus one: <c>velveth</c> clips the exclusive end of <c>m,M,s</c> to <c>MAXKMERLENGTH + 1</c> (<c>run.c</c>).</summary>
    private const int VelvetMaxHashEnd = VelvetMaxKmerLength + 1;

    /// <summary>
    /// The hash lengths <c>velveth DIR m,M,s</c> hashes (<c>run.c</c>, real velveth 1.2.10): with only <paramref name="first"/> the single <see cref="VelvethHashLength"/>; with
    /// <paramref name="last"/> every <c>k = m, m + s, ...</c> below <paramref name="last"/> (the end is exclusive): <c>m</c> above 31 is reduced to 31 and an even <c>m</c> decremented,
    /// <paramref name="last"/> above 32 is reduced to 32 and must exceed that <c>m</c>, the step defaults to 2, a non-positive step is replaced by 2 and an odd one incremented.
    /// Velveth writes one directory <c>DIR_k</c> per k; <c>velvetg</c> then assembles each independently.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="first"/> is not positive (velveth: "Invalid hash length"), or <paramref name="last"/> does not exceed the first hash length (velveth: "hashLengthMin &lt; hashLengthMax is required").</exception>
    public static IReadOnlyList<int> VelvethHashLengths(int first, int? last = null, int? step = null)
    {
        if (first <= 0)
            throw new ArgumentOutOfRangeException(nameof(first), first, "Invalid hash length.");
        int hashLength = VelvethHashLength(first);
        if (last is null)
            return [hashLength];

        int hashLengthMax = Math.Min(last.Value, VelvetMaxHashEnd);
        if (hashLengthMax <= hashLength)
            throw new ArgumentOutOfRangeException(nameof(last), last, "hashLengthMin < hashLengthMax is required.");
        long hashLengthStep = step ?? 2;
        if (hashLengthStep <= 0)
            hashLengthStep = 2;
        if (hashLengthStep % 2 == 1)
            hashLengthStep++;

        var lengths = new List<int>();
        for (long h = hashLength; h < hashLengthMax; h += hashLengthStep)
            lengths.Add((int)h);
        return lengths;
    }

    /// <summary>
    /// The multi-k driver <c>velveth DIR m,M,s</c> + <c>velvetg DIR_k</c> for every hash length (<see cref="VelvethHashLengths"/>): each k is assembled on its own by
    /// <see cref="ResolveRepeatsWithLibraries"/> (Velvet node graph, odd k), exactly as the single-k run of that directory; all other arguments are those of that method.
    /// Opt-in driver; the single-k API is unchanged.
    /// </summary>
    /// <returns>The hash lengths in velveth's order with the contigs of each.</returns>
    public static IReadOnlyList<(int K, IReadOnlyList<string> Contigs)> ResolveRepeatsWithLibrariesAtHashLengths(
        IReadOnlyList<string> reads, IReadOnlyList<PebbleLibrary> libraries, int first, int? last, int? step, double? expectedCoverage,
        int minPairCount = 5, double pairedExpFraction = 0.1, int minContigLength = 0, bool singleReadConnections = true,
        bool scaffolding = true, bool cleanGraph = true, double? coverageCutoff = null, bool localCorrection = true,
        bool? autoCoverageCutoff = null, int coverageMask = 1,
        IReadOnlyList<string>? longReads = null, int longMultCutoff = 2, double longCoverageCutoff = -1, IReadOnlyList<string>? references = null,
        PebbleLongReadLibrary? longReadLibrary = null, double? maxCoverage = null, bool conserveLong = false,
        bool emulatePackagedVelvetgUnguardedRead = true, bool strandSpecific = false, IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>?>? readMappings = null,
        int maxBranchLength = VelvetDefaultMaxBranchLength, double maxDivergence = VelvetDefaultMaxDivergence, int maxGapCount = VelvetDefaultMaxGapCount)
    {
        var result = new List<(int, IReadOnlyList<string>)>();
        foreach (int k in VelvethHashLengths(first, last, step))
        {
            result.Add((k, ResolveRepeatsWithLibraries(reads, libraries, k, expectedCoverage, minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding,
                cleanGraph, coverageCutoff, localCorrection, autoCoverageCutoff, coverageMask, velvethHashLength: false, longReads, longMultCutoff,
                longCoverageCutoff, references, longReadLibrary, maxCoverage, conserveLong, null, emulatePackagedVelvetgUnguardedRead, strandSpecific, readMappings,
                maxBranchLength: maxBranchLength, maxDivergence: maxDivergence, maxGapCount: maxGapCount)));
        }

        return result;
    }
}
