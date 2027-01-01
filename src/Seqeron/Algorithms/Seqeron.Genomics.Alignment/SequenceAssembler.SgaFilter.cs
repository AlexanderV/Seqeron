using System.Collections;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>A read given to <see cref="SequenceAssembler.SgaFilterReads"/> (an id, a DNA sequence and, for a FASTQ record, its quality string).</summary>
/// <param name="Id">Read id.</param>
/// <param name="Sequence">Bases.</param>
/// <param name="Quality">FASTQ quality line; null or empty = a FASTA record. It is copied to the output unchanged, as sga does (no length or range check).</param>
public sealed record SgaFilterInput(string Id, string Sequence, string? Quality = null);

/// <summary>
/// Parameters of <c>sga filter</c> (jts/sga master <c>filter.cpp</c> defaults; <c>QCParameters</c> of <c>QCProcess.h</c>).
/// </summary>
/// <param name="KmerLength"><c>-k</c> (default 27).</param>
/// <param name="KmerThreshold"><c>-x</c> (default 3): a read is kept only if every one of its k-mers occurs MORE than this many times in the read set (the source tests <c>count &lt;= threshold</c>, although the help text says "at least N").</param>
/// <param name="CheckKmer"><c>--no-kmer-check</c> turns it off (default on).</param>
/// <param name="KmerBothStrand"><c>--kmer-both-strand</c>: the minimum of the forward and reverse-complement counts instead of their sum.</param>
/// <param name="CheckDuplicates"><c>--no-duplicate-check</c> turns it off (default on).</param>
/// <param name="SubstringOnly"><c>--substring-only</c>: remove only reads that are proper substrings of another read, keep full-length duplicates.</param>
/// <param name="CheckHomopolymer"><c>--homopolymer-check</c> (default off): remove reads whose longest homopolymer run (6-24 bases, covered by a 51-mer with 5 bases of context on both sides) is much rarer than a run of a different length with the same context.</param>
/// <param name="CheckLowComplexity"><c>--low-complexity-check</c> (default off): remove reads in which one base makes up more than 90 %.</param>
public sealed record SgaFilterOptions(
    int KmerLength = 27, int KmerThreshold = 3, bool CheckKmer = true, bool KmerBothStrand = false, bool CheckDuplicates = true, bool SubstringOnly = false,
    bool CheckHomopolymer = false, bool CheckLowComplexity = false);

/// <summary>Why a read was discarded: the first failing check in the order duplicate, k-mer, homopolymer, low complexity (<c>QCPostProcess::process</c> counts them as k-mer, duplicate, homopolymer, degenerate, only one of which can be set).</summary>
public enum SgaFilterFailure { None, Kmer, Duplicate, Homopolymer, LowComplexity }

/// <summary>One read of the filter output.</summary>
/// <param name="Id">Read id.</param>
/// <param name="Sequence">Sequence (upper case).</param>
/// <param name="Rank">0-based position in the input (the <c>seqrank</c> appended to the id of a discarded read).</param>
/// <param name="Passed">Kept.</param>
/// <param name="Failure">The check that discarded it.</param>
public sealed record SgaFilterRead(string Id, string Sequence, int Rank, bool Passed, SgaFilterFailure Failure);

/// <summary>Result of <see cref="SequenceAssembler.SgaFilterReads"/>.</summary>
/// <param name="Reads">All reads in input order with their verdict.</param>
/// <param name="Kept">Reads written to <c>READSFILE.filter.pass.fa</c>.</param>
/// <param name="Discarded">Reads written to <c>.discard.fa</c>.</param>
/// <param name="FailedKmer">Reads failing the k-mer check (SGA: "Reads failed kmer check").</param>
/// <param name="FailedDuplicate">Reads failing the duplicate / substring check.</param>
/// <param name="FailedHomopolymer">Reads failing the homopolymer check.</param>
/// <param name="FailedLowComplexity">Reads failing the low-complexity ("degenerate") check.</param>
/// <param name="PassFasta">Text of <c>.filter.pass.fa</c>: each kept read in its own format, as <c>SeqItem::write</c> — FASTA <c>&gt;id\nSEQ\n</c>, or FASTQ <c>@id\nSEQ\n+\nQUAL\n</c> for a read with a quality (sga keeps the <c>.fa</c> file name).</param>
/// <param name="DiscardFasta">Text of <c>.discard.fa</c>: the discarded reads in the same formats, ids carrying <c>,seqrank=N</c>.</param>
public sealed record SgaFilterResult(
    IReadOnlyList<SgaFilterRead> Reads, int Kept, int Discarded, int FailedKmer, int FailedDuplicate, int FailedHomopolymer, int FailedLowComplexity,
    string PassFasta, string DiscardFasta);

public static partial class SequenceAssembler
{
    #region sga filter (QCProcess: duplicate / k-mer / homopolymer / low-complexity read QC over the FM-index of the read set)

    private enum SgaDuplicateCheck { Unique, Substring, FullLengthDuplicate }

    /// <summary>
    /// <c>sga filter</c> (Simpson &amp; Durbin 2012, "Read filtering"; jts/sga master <c>SGA/filter.cpp</c>, <c>Algorithm/QCProcess.cpp</c>, <c>QCProcess.h</c>): the read set is indexed (<see cref="ReadFmIndex"/>, as <c>sga index</c> does) and every read,
    /// in input order, goes through <c>QCProcess::process</c>: (1) the duplicate check — the read and its reverse complement are located in the FM-index; a read that occurs inside another read (a base to the left or right of any
    /// occurrence of it or its reverse complement) is a substring and is removed; otherwise the canonical suffix-array row of the full-length matches identifies the group of identical (or reverse-complement-identical) reads and only the
    /// first read of each group is kept (<c>--substring-only</c> keeps all of them); (2) the k-mer check (only if the read survived (1)) — all k-mers of the read must occur more than <c>kmerThreshold</c> times in the read set, counting
    /// forward and reverse-complement occurrences (sum, or minimum with <c>--kmer-both-strand</c>); a read shorter than k fails; (3) the homopolymer check (opt-in); (4) the low-complexity check (opt-in). Discarded reads
    /// still count in the index (it is built once over all input reads; SGA rebuilds it without them afterwards, a separate step not done here).
    /// </summary>
    /// <param name="reads">Reads in input order (A, C, G, T only, either case; <c>sga preprocess</c> has removed or permuted ambiguous bases).</param>
    /// <param name="options">Filter parameters (null = <c>filter.cpp</c> defaults: duplicate check and k-mer check with k = 27, x = 3).</param>
    /// <exception cref="ArgumentOutOfRangeException">k or the threshold is not positive (SGA exits with "invalid kmer length / threshold").</exception>
    /// <exception cref="ArgumentException">A read is null, empty or contains a base other than A, C, G, T.</exception>
    public static SgaFilterResult SgaFilterReads(IReadOnlyList<SgaFilterInput> reads, SgaFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? new SgaFilterOptions();
        if (opt.KmerLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), opt.KmerLength, "invalid kmer length, must be greater than zero");
        if (opt.KmerThreshold <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), opt.KmerThreshold, "invalid kmer threshold, must be greater than zero");

        var seqs = new string[reads.Count];
        for (int i = 0; i < reads.Count; i++)
        {
            var r = reads[i] ?? throw new ArgumentException("A read is null.", nameof(reads));
            if (r.Id is null || r.Sequence is null)
                throw new ArgumentException("A read has a null id or sequence.", nameof(reads));
            if (r.Sequence.Length == 0)
                throw new ArgumentException($"Read {i} is empty.", nameof(reads));
            seqs[i] = Infrastructure.SequenceCase.ToUpperAscii(r.Sequence);
            foreach (char c in seqs[i])
                if (c is not ('A' or 'C' or 'G' or 'T'))
                    throw new ArgumentException($"Read {i} contains '{c}': sga filter works on A, C, G, T reads (run sga preprocess first).", nameof(reads));
        }

        var index = new ReadFmIndex(seqs);
        var claimed = opt.CheckDuplicates ? new BitArray(index.Forward.Length) : null;

        var outReads = new List<SgaFilterRead>(reads.Count);
        var pass = new StringBuilder();
        var discard = new StringBuilder();
        int kept = 0, failKmer = 0, failDup = 0, failHp = 0, failDegen = 0;
        for (int i = 0; i < seqs.Length; i++)
        {
            string w = seqs[i];
            bool dupPassed = true, kmerPassed = true, hpPassed = true, degenPassed = true;
            if (opt.CheckDuplicates)
            {
                var d = SgaDuplicateCheckOf(index, w, claimed!);
                dupPassed = opt.SubstringOnly ? d != SgaDuplicateCheck.Substring : d == SgaDuplicateCheck.Unique;
            }

            if (opt.CheckKmer && dupPassed)
                kmerPassed = SgaKmerCheck(index, w, opt);
            if (kmerPassed && dupPassed && opt.CheckHomopolymer)
                hpPassed = SgaHomopolymerCheck(index, w);
            if (opt.CheckLowComplexity && dupPassed && kmerPassed && hpPassed)
                degenPassed = SgaDegenerateCheck(w);

            bool ok = kmerPassed && dupPassed && hpPassed && degenPassed;
            var failure = SgaFilterFailure.None;
            if (!ok)
            {
                // QCPostProcess::process: if kmer failed -> kmer, else dup, else hp, else degenerate
                if (!kmerPassed) { failure = SgaFilterFailure.Kmer; failKmer++; }
                else if (!dupPassed) { failure = SgaFilterFailure.Duplicate; failDup++; }
                else if (!hpPassed) { failure = SgaFilterFailure.Homopolymer; failHp++; }
                else { failure = SgaFilterFailure.LowComplexity; failDegen++; }
            }

            outReads.Add(new SgaFilterRead(reads[i].Id, w, i, ok, failure));
            string? quality = reads[i].Quality;
            if (ok)
            {
                SgaWriteRecord(pass, reads[i].Id, w, quality);
                kept++;
            }
            else
            {
                SgaWriteRecord(discard, reads[i].Id + ",seqrank=" + i.ToString(CultureInfo.InvariantCulture), w, quality);
            }
        }

        return new SgaFilterResult(outReads, kept, seqs.Length - kept, failKmer, failDup, failHp, failDegen, pass.ToString(), discard.ToString());
    }

    /// <summary><c>SeqItem::write</c>: FASTQ when the record carries a quality string, FASTA otherwise.</summary>
    private static void SgaWriteRecord(StringBuilder output, string id, string sequence, string? quality)
    {
        bool fastq = !string.IsNullOrEmpty(quality);
        output.Append(fastq ? '@' : '>').Append(id).Append('\n').Append(sequence).Append('\n');
        if (fastq)
            output.Append("+\n").Append(quality).Append('\n');
    }

    /// <summary><c>QCProcess::performKmerCheck</c> (the two-stage window of the source only avoids recomputing intervals; the verdict is: every k-mer count &gt; threshold).</summary>
    private static bool SgaKmerCheck(ReadFmIndex index, string w, SgaFilterOptions opt)
    {
        int k = opt.KmerLength;
        if (w.Length < k)
            return false;
        for (int i = 0; i + k <= w.Length; i++)
        {
            string kmer = w.Substring(i, k);
            long fwd = index.CountOccurrences(kmer);
            long rc = index.CountOccurrences(ReverseComplement(kmer));
            long count = opt.KmerBothStrand ? Math.Min(fwd, rc) : fwd + rc;
            if (count <= opt.KmerThreshold)
                return false;
        }

        return true;
    }

    /// <summary><c>QCProcess::performDuplicateCheck</c> with <c>BWTAlgorithms::findIntervalPair</c>, <c>getExtCount</c> and <c>updateBothL(…, '$')</c>.</summary>
    private static SgaDuplicateCheck SgaDuplicateCheckOf(ReadFmIndex index, string w, BitArray claimed)
    {
        var fwd = SgaFindIntervalPair(index, w);
        var rc = SgaFindIntervalPair(index, ReverseComplement(w));

        Span<int> ecl = stackalloc int[5], ecr = stackalloc int[5], rcl = stackalloc int[5], rcr = stackalloc int[5];
        index.Forward.ExtCount(fwd.L, ecl);
        index.Reverse.ExtCount(fwd.R, ecr);
        index.Forward.ExtCount(rc.L, rcl);
        index.Reverse.ExtCount(rc.R, rcr);
        if (FmHasDnaChar(ecl) || FmHasDnaChar(ecr) || FmHasDnaChar(rcl) || FmHasDnaChar(rcr))
            return SgaDuplicateCheck.Substring; // substring reads are always removed: the bit vector is not touched

        if (fwd.IsValid) FmUpdateBothL(ref fwd, 0, index.Forward);
        if (rc.IsValid) FmUpdateBothL(ref rc, 0, index.Forward);

        int fi = fwd.L.IsValid ? fwd.L.Lo : int.MaxValue;
        int ri = rc.L.IsValid ? rc.L.Lo : int.MaxValue;
        int canonical = Math.Min(fi, ri);
        if (claimed[canonical])
            return SgaDuplicateCheck.FullLengthDuplicate;
        claimed[canonical] = true;
        return SgaDuplicateCheck.Unique;
    }

    /// <summary><c>BWTAlgorithms::findIntervalPair</c>: initialise with the last base, then extend to the left with <c>updateBothL</c>; stops as soon as the pair is invalid.</summary>
    private static FmPair SgaFindIntervalPair(ReadFmIndex index, string w)
    {
        int j = w.Length - 1;
        var p = FmInitPair(FmCode(w[j]), index.Forward, index.Reverse);
        for (j--; j >= 0; j--)
        {
            if (!p.IsValid)
                break;
            FmUpdateBothL(ref p, FmCode(w[j]), index.Forward);
            if (!p.IsValid)
                return p;
        }

        return p;
    }

    /// <summary><c>QCProcess::performDegenerateCheck</c>: the commonest base must not exceed degenProportion (0.90) of the read.</summary>
    private static bool SgaDegenerateCheck(string w)
    {
        int max = 0;
        foreach (char b in "ACGT")
            max = Math.Max(max, w.Count(c => c == b));
        return !((double)max / w.Length > 0.90);
    }

    /// <summary><c>QCProcess::performHomopolymerCheck</c> (hpKmerLength 51, hpMinLength 6, hpMinContext 5, hpHardAcceptCount 10, hpMinProportion 0.1f).</summary>
    private static bool SgaHomopolymerCheck(ReadFmIndex index, string w)
    {
        const int k = 51, minLength = 6, minContext = 5, hardAccept = 10;
        const double minProportion = (double)0.1f;
        int n = w.Length;
        if (n < k)
            return true;

        int maxRunLength = 0, maxRunStart = 0, currRunStart = 0, currRunLength = 1;
        char prev = w[0], runChar = prev;
        for (int i = 1; i < n; i++)
        {
            if (w[i] == prev)
                currRunLength++;
            if (w[i] != prev || i == n - 1)
            {
                if (currRunLength > maxRunLength)
                {
                    maxRunLength = currRunLength;
                    maxRunStart = currRunStart;
                    runChar = prev;
                }

                currRunLength = 1;
                prev = w[i];
                currRunStart = i;
            }
        }

        if (!(maxRunLength >= minLength && maxRunLength < k / 2))
            return true;

        int middle = maxRunStart + maxRunLength / 2;
        int estimatedStart = middle - k / 2;
        int trueStart = estimatedStart;
        if (estimatedStart < 0)
            trueStart = 0;
        if (estimatedStart + k > n)
            trueStart = n - k;

        // std::string::substr(pos, len) with the unsigned lengths of the source: a "negative" length is the rest of the string
        string Substr(int pos, long len) => len < 0 || pos + len > n ? w[pos..] : w.Substring(pos, (int)len);
        string prefix = Substr(trueStart, (long)maxRunStart - trueStart);
        int runEnd = maxRunStart + maxRunLength;
        string suffix = Substr(runEnd, (long)trueStart + k - runEnd);
        if (prefix.Length < minContext || suffix.Length < minContext)
            return true;

        int highestLength = 0;
        long highestCount = 0, actualCount = 0;
        for (int l = maxRunLength - 2; l <= maxRunLength + 2; l++)
        {
            string composite = prefix + new string(runChar, l) + suffix;
            long count = index.CountOccurrencesBothStrands(composite);
            if (l == maxRunLength)
                actualCount = count;
            if (count > highestCount)
            {
                highestCount = count;
                highestLength = l;
            }
        }

        double proportion = (double)actualCount / highestCount;
        return highestLength == maxRunLength || actualCount >= hardAccept || proportion >= minProportion;
    }

    #endregion
}
